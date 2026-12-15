#include <mpi.h>
#include <cstring>
#include <Kokkos_Core.hpp>
#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../gravity/forcetree.h"
#include "../system/gpu_particles_arena.h"
#include "../mesh/kernel.h"
#include "cbe_rad_packet_loop.h"
#include "../sidm/cbe_integrator_functions.h"
#include "../mesh/ghost_writeback.h"

#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
static CbeRadPacketScratch *s_packet_scratch=nullptr;
static int s_packet_capacity=0;

bool cbe_rad_packet_scratch_ensure(int n)
{
    if(n<=s_packet_capacity) return (s_packet_scratch!=nullptr);
    CbeRadPacketScratch *grown=(CbeRadPacketScratch*)gizmo_gpu_alloc_shared((size_t)n*sizeof(*grown),"cbe_rad_packet_scratch");
    if(!grown) {endrun(81218);return false;}
    memset(grown,0,(size_t)n*sizeof(*grown));
    if(s_packet_scratch) {
        memcpy(grown,s_packet_scratch,(size_t)s_packet_capacity*sizeof(*grown));
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_packet_scratch);
    }
    s_packet_scratch=grown;
    s_packet_capacity=n;
    return true;
}
CbeRadPacketScratch *cbe_rad_packet_scratch_host(void) {return s_packet_scratch;}
int cbe_rad_packet_scratch_capacity(void) {return s_packet_capacity;}
void cbe_rad_packet_scratch_free(void)
{
    if(s_packet_scratch) Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_packet_scratch);
    s_packet_scratch=nullptr;s_packet_capacity=0;
}
static void cbe_rad_scratch_pack(int i,char *dst){CbeRadPacketScratch z{};const CbeRadPacketScratch *s=cbe_rad_packet_scratch_host();memcpy(dst,(s&&i<cbe_rad_packet_scratch_capacity())?&s[i]:&z,sizeof(z));}
static void cbe_rad_scratch_unpack(int i,const char *src)
{
    CbeRadPacketScratch *s=cbe_rad_packet_scratch_host();if(s&&i<s_packet_capacity)memcpy(&s[i],src,sizeof(*s));
}
const struct ghost_compact_record *cbe_rad_scratch_record_ptr(void)
{
    static const struct ghost_compact_record rec={sizeof(CbeRadPacketScratch),cbe_rad_scratch_pack,cbe_rad_scratch_unpack};
    return &rec;
}

#ifdef RT_SOURCE_INJECTION
bool CbeRadSourceNormSpec::is_active(int i){return P[i].Type!=0&&((1<<P[i].Type)&RT_SOURCES)&&P[i].Mass>0&&P[i].KernelRadius>0&&P[i].TimeBin>=0;}
double CbeRadSourceNormSpec::search_radius(const neighbor_loop_args&,int,int i){return P[i].KernelRadius;}
void CbeRadSourceNormSpec::apply_active_writeback(const neighbor_loop_args&a,int,int i,const AccumData&o){a.P[i].KernelSum_Around_RT_Source=o.sum;}
void cbe_rad_source_packet_normalize(void){int *l=nullptr,n=0;if(!nlr_build_active_list(CbeRadSourceNormSpec::is_active,&l,&n,"cbe_rad_source_norm_active"))return;neighbor_loop_args a=nlr_default_args();a.active_list=l;a.num_active=n;run_neighbor_loop<CbeRadSourceNormSpec>(a);nlr_free_active_list(l);}
#endif

bool CbeRadAmbientGatherSpec::is_active(int i) {return CBE_INTEGRATOR_RAD_DOES_TYPE(P[i].Type)&&P[i].TimeBin>=0&&P[i].Mass>0&&P[i].AGS_KernelRadius>0;}
double CbeRadAmbientGatherSpec::search_radius(const neighbor_loop_args&,int,int i) {return P[i].AGS_KernelRadius;}
void CbeRadAmbientGatherSpec::populate_device_context(const neighbor_loop_args&a,DeviceContext&c) {c.scratch=static_cast<const Aux*>(a.aux)->scratch;}
void CbeRadAmbientGatherSpec::apply_active_writeback(const neighbor_loop_args&a,int,int i,const AccumData&o)
{
    CbeRadPacketScratch &s=static_cast<const Aux*>(a.aux)->scratch[i]; s.Z=o.Z;
    s.rho=(o.Z>0)?o.rho_num/o.Z:0; const double im=(o.rho_num>0)?1/o.rho_num:0;
    for(int k=0;k<3;k++) s.v_gas[k]=o.v_num[k]*im;
#ifdef RT_INFRARED
    s.chi_ir_gas_abs=(o.Z>0)?o.chi_ir_gas_abs_num/o.Z:0;
#endif
    s.T_gas=o.Tgas_num*im; s.T_dust=o.Tdust_num*im;
    for(int k=0;k<N_RT_FREQ_BINS;k++) {s.chi_a[k]=(o.Z>0)?o.chi_a_num[k]/o.Z:0;s.chi_s[k]=(o.Z>0)?o.chi_s_num[k]/o.Z:0;}
}

bool CbeRadGasReturnSpec::is_active(int i)
{
    return CbeRadAmbientGatherSpec::is_active(i) && s_packet_scratch &&
        i<s_packet_capacity;
}
double CbeRadGasReturnSpec::search_radius(const neighbor_loop_args&,int,int i) {return P[i].AGS_KernelRadius;}
void CbeRadGasReturnSpec::populate_device_context(const neighbor_loop_args &args,DeviceContext &ctx)
{
    const auto &aux=*static_cast<const Aux*>(args.aux);
    ctx.scratch=aux.scratch;
    ctx.touched=aux.touched;
    ctx.num_local_gas=N_gas;
}

namespace {
struct PacketGasReturn {
    int home_index;
    double energy;
    Vec3<double> momentum;
    double exposure[N_RT_FREQ_BINS][4];
};

void clear_packet_return(gas_cell_data &gas)
{
    gas.CBE_Rad_ReturnTouched=0;
    gas.CBE_Rad_ReturnEnergy=0;
    gas.CBE_Rad_ReturnMomentum={};
    memset(gas.CBE_Rad_PacketExposure,0,sizeof(gas.CBE_Rad_PacketExposure));
}

void packet_return_begin(void *,int num_ghosts,int num_local)
{
    for(int g=0;g<num_ghosts;g++) if(P[num_local+g].Type==0) clear_packet_return(CellP[num_local+g]);
}

int packet_return_has_delta(void *,int g,int num_local)
{
    return P[num_local+g].Type==0 && CellP[num_local+g].CBE_Rad_ReturnTouched;
}

void packet_return_pack(void *,int g,int num_local,void *out)
{
    const auto &gas=CellP[num_local+g];
    PacketGasReturn delta{};
    delta.home_index=ghost_get_home_index()[g];
    delta.energy=gas.CBE_Rad_ReturnEnergy;
    delta.momentum=gas.CBE_Rad_ReturnMomentum;
    memcpy(delta.exposure,gas.CBE_Rad_PacketExposure,sizeof(delta.exposure));
    memcpy(out,&delta,sizeof(delta));
}

void packet_return_apply(void *ctx,const void *in)
{
    PacketGasReturn delta;
    memcpy(&delta,in,sizeof(delta));
    const int j=delta.home_index;
    auto &gas=CellP[j];
    gas.CBE_Rad_ReturnEnergy+=delta.energy;
    gas.CBE_Rad_ReturnMomentum+=delta.momentum;
    for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(int k=0;k<4;k++)
        gas.CBE_Rad_PacketExposure[kf][k]+=delta.exposure[kf][k];
    if(!gas.CBE_Rad_ReturnTouched) {
        int *touched=static_cast<int*>(ctx);
        touched[++touched[0]]=j;
        gas.CBE_Rad_ReturnTouched=1;
    }
}

void packet_return_cleanup(void *) {}

void packet_return_writeback(const neighbor_loop_args &args,bool begin)
{
    const ghost_writeback_callback callback={sizeof(PacketGasReturn),packet_return_begin,
        packet_return_has_delta,packet_return_pack,packet_return_apply,packet_return_cleanup,
        static_cast<const CbeRadGasReturnSpec::Aux*>(args.aux)->touched};
    const ghost_writeback_callback *callbacks[]={&callback};
    const ghost_writeback_bundle bundle={callbacks,1,CbeRadGasReturnSpec::loop_name};
    if(begin) ghost_writeback_begin_bundle(&bundle);
    else ghost_writeback_end_bundle(&bundle);
}
}

void CbeRadGasReturnSpec::ghost_writeback_begin(const neighbor_loop_args &args,const NeighborLoopPlan&)
{
    packet_return_writeback(args,true);
}
void CbeRadGasReturnSpec::ghost_writeback_end(const neighbor_loop_args &args,const NeighborLoopPlan&)
{
    packet_return_writeback(args,false);
}

void cbe_rad_packet_ambient_gather(void)
{
    const int scratch_needed=DMAX(All.MaxPart,NumPart+ghost_get_num_ghosts());
    cbe_rad_packet_scratch_ensure(scratch_needed>0?scratch_needed:1);
    gizmo_exit_bad_stop_if_requested("cbe_rad:ambient_scratch");
    if(!s_packet_scratch) return;
    for(int i:ActiveParticleList) if(i>=0&&i<NumPart&&P[i].TimeBin>=0&&TimeBinActive[P[i].TimeBin]&&CBE_INTEGRATOR_RAD_DOES_TYPE(P[i].Type)) {
        memset(&s_packet_scratch[i],0,sizeof(s_packet_scratch[i]));
    }
    int *list=nullptr,n=0;
    if(nlr_build_active_list(CbeRadAmbientGatherSpec::is_active,&list,&n,"cbe_rad_ambient_active")) {
        CbeRadAmbientGatherSpec::Aux aux{s_packet_scratch}; neighbor_loop_args args=nlr_default_args();args.active_list=list;args.num_active=n;args.aux=&aux;
        run_neighbor_loop<CbeRadAmbientGatherSpec>(args);nlr_free_active_list(list);
    }
}

void cbe_rad_packet_material_update_and_return(void)
{
    int *list=nullptr,n=0;
    if(!nlr_build_active_list(CbeRadGasReturnSpec::is_active,&list,&n,"cbe_rad_return_active")) return;
    int *touched=static_cast<int*>(gizmo_gpu_alloc_shared(((size_t)N_gas+1)*sizeof(int),"cbe_rad_return_touched"));
    if(!touched) endrun(81218);
    gizmo_exit_bad_stop_if_requested("cbe_rad:return_touched");
    touched[0]=0;

    for(int a=0;a<n;a++) {
        const int i=list[a];
        auto &packet=P[i];
        auto &s=s_packet_scratch[i];
        const double dt=DMAX(0.0,get_particle_timestep_in_physical(i,P));
        double donation[N_RT_FREQ_BINS]={0};
        double heat=0, dM[3]={0};
#ifdef RT_INFRARED
        const double tdust=DMAX(s.T_dust,get_min_allowed_dustIRrad_temperature());
#endif
        for(int kf=0;kf<N_RT_FREQ_BINS;kf++) {
            const auto factors=cbe_rad_material_factors(dt,s.chi_a[kf],s.chi_s[kf]);
            const int target=rt_get_donation_target_bin(kf);
            for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
                double row[9],absorbed,dm[3];
                for(int km=0;km<9;km++) row[km]=packet.CBE_Rad_moments[kf][kb][km];
#if !defined(CBE_INTEGRATOR_ON_GAS_MESH) && !defined(RT_INJECT_PHOTONS_DISCRETELY)
                const double emit=(kb==0)?DMAX(0.0,(double)packet.CBE_Rad_Je[kf]*dt):0.0;
#else
                const double emit=0.0;
#endif
                cbe_rad_material_row_operator(row,packet.CBE_Rad_moments_dt[kf][kb],dt,factors,s.v_gas,emit,absorbed,dm);
                for(int k=0;k<3;k++) dM[k]+=dm[k];
#ifdef RT_INFRARED
                if(kf==RT_FREQ_BIN_INFRARED) {
                    const double gas_fraction=(s.chi_a[kf]>0)?DMIN(1.0,s.chi_ir_gas_abs/s.chi_a[kf]):0;
                    const double emit_s=emit/DMAX(All.InitGasTemp,100.0);
                    double new_s;
                    heat+=cbe_rad_ir_reemit(row,packet.CBE_Rad_IR_S[kb],packet.CBE_Rad_IR_S_dt[kb],dt,
                        factors,emit_s,absorbed,gas_fraction,tdust,new_s);
                    packet.CBE_Rad_IR_S[kb]=packet.CBE_Rad_IR_S_pred[kb]=new_s;
                } else
#endif
                if(target>=0) donation[target]+=absorbed;
                else heat+=absorbed;
                for(int km=0;km<9;km++) packet.CBE_Rad_moments[kf][kb][km]=row[km];
            }
        }
        for(int kf=0;kf<N_RT_FREQ_BINS;kf++) {
            double row[9];
            for(int km=0;km<9;km++) row[km]=packet.CBE_Rad_moments[kf][0][km];
            cbe_rad_add_isotropic_energy(row,donation[kf]);
            for(int km=0;km<9;km++) packet.CBE_Rad_moments[kf][0][km]=row[km];
#ifdef RT_INFRARED
            if(kf==RT_FREQ_BIN_INFRARED) {
                packet.CBE_Rad_IR_S[0]+=donation[kf]/tdust;
                packet.CBE_Rad_IR_S_pred[0]=packet.CBE_Rad_IR_S[0];
            }
#endif
            for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
                for(int km=0;km<9;km++) packet.CBE_Rad_moments_pred[kf][kb][km]=packet.CBE_Rad_moments[kf][kb][km];
                s.exposure[kf][0]+=packet.CBE_Rad_moments[kf][kb][0];
                for(int k=1;k<4;k++) s.exposure[kf][k]+=C_LIGHT_CODE_REDUCED*packet.CBE_Rad_moments[kf][kb][k];
            }
        }
        s.return_energy=heat/RT_SPEEDOFLIGHT_REDUCTION;
#if !defined(FREEZE_HYDRO) && !defined(RT_DISABLE_RAD_PRESSURE)
        for(int k=0;k<3;k++) s.return_momentum[k]=-All.cf_atime*dM[k]/C_LIGHT_CODE_REDUCED;
#endif
    }
    CbeRadGasReturnSpec::Aux aux{s_packet_scratch,touched};
    neighbor_loop_args args=nlr_default_args();
    args.active_list=list; args.num_active=n; args.aux=&aux;
    run_neighbor_loop<CbeRadGasReturnSpec>(args);
    nlr_free_active_list(list);

    for(int a=1;a<=touched[0];a++) {
        const int i=touched[a];
        auto &gas=CellP[i];
        if(P[i].Type==0 && P[i].Mass>0) {
            double heat=gas.CBE_Rad_ReturnEnergy;
#if !defined(FREEZE_HYDRO) && !defined(RT_DISABLE_RAD_PRESSURE)
            const Vec3<double> dp=gas.CBE_Rad_ReturnMomentum;
            const double v2=P[i].Vel.norm_sq();
            P[i].Vel+=dp/P[i].Mass; P[i].dp+=dp; gas.VelPred+=dp/P[i].Mass;
            heat-=0.5*P[i].Mass*(P[i].Vel.norm_sq()-v2)/(All.cf_atime*All.cf_atime);
#endif
            if(heat!=0) {
                gas.InternalEnergy=DMAX(All.MinEgySpec,gas.InternalEnergy+heat/P[i].Mass);
                gas.InternalEnergyPred=DMAX(All.MinEgySpec,gas.InternalEnergyPred+heat/P[i].Mass);
            }
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
            memcpy(gas.CBE_Rad_PacketBridge,gas.CBE_Rad_PacketExposure,sizeof(gas.CBE_Rad_PacketBridge));
            cbe_rad_publish_bridge(i,P,CellP);
#else
            for(int kf=0;kf<N_RT_FREQ_BINS;kf++) {
                gas.Rad_E_gamma[kf]=gas.Rad_E_gamma_Pred[kf]=gas.CBE_Rad_PacketExposure[kf][0];
                for(int k=0;k<3;k++) gas.Rad_Flux[kf][k]=gas.Rad_Flux_Pred[kf][k]=gas.CBE_Rad_PacketExposure[kf][k+1];
            }
#endif
        }
        clear_packet_return(gas);
    }
#if !defined(FREEZE_HYDRO) && !defined(RT_DISABLE_RAD_PRESSURE)
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
    host_walk_shadow_update_indices(touched + 1, touched[0]);
#endif
    if(touched[0]>0) gravity_note_motion_bound(touched+1,touched[0]);
#endif
    gpu_particles_arena_invalidate();
    Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(touched);
}
#endif
