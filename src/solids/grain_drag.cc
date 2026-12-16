/* grain_drag.cc — grain drag force evaluation with CPU/GPU adaptive dispatch.
 *
 * GPU translation unit (Kokkos/nvcc_wrapper).
 * Provides grain_drag_evaluate() which runs the per-particle grain drag/Lorentz
 * force computation with an OpenMP tiny-N path and a Kokkos large-N path.
 *
 * Called from apply_grain_dragforce() in grain_physics.cc.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

/* Standard and Kokkos headers BEFORE global_data_all_struct.h */
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <Kokkos_Core.hpp>

/* GPU All mirror: per-TU managed pointer to shared UVM allocation. */
#include "../declarations/gpu_all_mirror.h"

#include "../declarations/allvars.h"
#include "../declarations/multifluid_helpers.h"
#include "../core/proto.h"
#include "../core/timestep_functions.h"
#include "../mesh/kernel.h"
#include "../gravity/ags_functions.h"
#ifdef DO_FLUID_DRAG_CALCULATION_WITHBFIELDS
#include "grain_charge_functions.h"
#endif
#include "grain_helper_functions.h"
#include "grain_physics_functions.h"
#ifdef CBE_INTEGRATOR_DUST
#include "../sidm/cbe_integrator_functions.h"
#endif


#include "../declarations/gpu_numeric_macros.h"
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../system/gpu_particles_arena.h"


#if defined(DO_FLUID_ALTSPECIES_DRAG_CALCULATION)

#ifdef GRAIN_EVOLUTION
#include "grain_evolution_functions.h"
#endif

#if defined(GRAIN_EVOLUTION) && defined(CBE_INTEGRATOR_DUST)
KOKKOS_INLINE_FUNCTION
static void cbe_dust_transfer_mass(double row[CBE_INTEGRATOR_NMOMENTS], double retained_fraction,
                                   double condense_fraction, const double gas_velocity[3])
{
    const double dm=DMAX(0.0,row[0])*condense_fraction;
    for(int m=0;m<CBE_INTEGRATOR_NMOMENTS;m++) row[m]*=retained_fraction;
    row[0]+=dm;
    for(int k=0;k<NUMDIMS;k++) cbe_basis_p_a(row,k,dm*gas_velocity[k]);
    for(int a=0;a<NUMDIMS;a++) for(int b=a;b<NUMDIMS;b++)
        cbe_basis_T_w(row,a,b,cbe_basis_T_r(row,a,b)+dm*gas_velocity[a]*gas_velocity[b]);
#ifdef CBE_INTEGRATOR_HEATFLUX
    double v2=0;
    for(int k=0;k<NUMDIMS;k++) v2+=gas_velocity[k]*gas_velocity[k];
    for(int k=0;k<NUMDIMS;k++) cbe_basis_q_w(row,k,cbe_basis_q_r(row,k)+dm*v2*gas_velocity[k]);
#endif
}
#endif

/* Per-particle grain drag kernel. Operates on compact arrays pp[idx].
 * Modifies pp[idx].GravAccel, pp[idx].Grain_AccelTimeMin, and
 * (if GRAIN_BACKREACTION) pp[idx].Grain_DeltaMomentum in-place.
 * Under GRAIN_EVOLUTION, also runs the per-superparticle local-step
 * operators (sputter; later: COND/SUBL) at the end of the kernel so they
 * share the same Gas_* and dt computation, and the same back-reaction
 * writeback machinery (the generic grainbackrx ghost-writeback bundle in
 * solids/grain_physics_loop.cc) as the drag itself. */
KOKKOS_FUNCTION
static void grain_drag_kernel(int idx, struct particle_data *pp, struct gas_cell_data *cellp)
{
    int k;
    /* Check drag eligibility and set defaults for non-eligible particles */
    const bool drag_eligible_source = IS_PARTICLE_DRAGVALID(pp[idx].Type, pp[idx].FluidType);
    if(!drag_eligible_source) {pp[idx].Grain_AccelTimeMin = MAX_REAL_NUMBER; return;}
#ifdef BOX_BND_PARTICLES
    if(pp[idx].ID <= 0) return;
#endif
    if(!( drag_eligible_source && (pp[idx].Mass > 0) )) return;

#if defined(SINK_PARTICLES) && defined(GRAIN_FLUID)
    /* SwallowID/SwallowTime on Type==0 belong to sink physics; do not reset
     * here for Type==0 dust-fluid sources. */
    if(drag_eligible_source) {
        pp[idx].SwallowID = 0;
#ifdef SINGLE_STAR_SINK_DYNAMICS
        pp[idx].SwallowTime = MAX_REAL_NUMBER;
#endif
    }
#endif
#if defined(GRAIN_BACKREACTION)
    pp[idx].Grain_DeltaMomentum = {};
#ifdef CBE_DUST_PHASE_TRANSFER
    pp[idx].Grain_PhaseMass=0;
    pp[idx].Grain_PhaseMomentum={};
    pp[idx].Grain_PhaseKineticEnergy=0;
#endif
#if defined(CBE_INTEGRATOR_DUST)
    pp[idx].Grain_DeltaInternalEnergyDrag = 0;
#endif
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & (32|64))
    for(int kv = 0; kv < GRAIN_NUM_VOLATILE_SPECIES; kv++) { pp[idx].Grain_DeltaVolatileMass[kv] = 0; }
    pp[idx].Grain_DeltaInternalEnergyHeating = 0;
#endif

    pp[idx].Grain_AccelTimeMin = MAX_REAL_NUMBER; /* safe default: drag not computable yet (e.g. dt==0 at IC) */
    double dt = get_particle_timestep_in_physical(idx, pp);
    double vgas_mag = sqrt((pp[idx].Gas_Velocity - pp[idx].Vel).norm_sq()) / All.cf_atime;
    int grain_subtype = 1;
#if defined(PIC_MHD)
    /* MHD_PIC_SubType is only meaningful for Type=3-style grain particles;
     * Type==0 dust-fluid sources keep the default subtype = 1 (Epstein/Stokes). */
    if(drag_eligible_source) {grain_subtype = pp[idx].MHD_PIC_SubType;}
#endif

#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_OWN_MESH)
    volatile int cbe_dust_source = CBE_INTEGRATOR_MASSIVE_DOES_TYPE(pp[idx].Type)
                                && IS_DUST_GRAIN(pp[idx].Type);
    if(cbe_dust_source)
    {
        const double dust_mass = pp[idx].Mass;
        double absolute[CBE_INTEGRATOR_NBASIS][CBE_INTEGRATOR_NMOMENTS];
        double dust_momentum_before[3]={0,0,0};
        const double old_frame[3]={pp[idx].Vel[0],pp[idx].Vel[1],pp[idx].Vel[2]};
        const double zero_frame[3]={0,0,0};
        for(int b=0;b<CBE_INTEGRATOR_NBASIS;b++) {
            double mass,p[3],T[3][3],Q[3];
            cbe_relative_row_to_absolute(pp[idx].CBE_basis_moments[b],old_frame,&mass,p,T,Q);
            cbe_absolute_to_relative_row(mass,p,T,Q,zero_frame,absolute[b]);
            for(int k=0;k<NUMDIMS;k++) dust_momentum_before[k]+=p[k];
        }
        double gas_velocity[3]={pp[idx].Gas_Velocity[0],pp[idx].Gas_Velocity[1],pp[idx].Gas_Velocity[2]};
        double cbe_rms_slip_phys=0;
        if(dust_mass>0) {
            double trT=0;
            for(int b=0;b<CBE_INTEGRATOR_NBASIS;b++) for(int k=0;k<NUMDIMS;k++) trT+=cbe_basis_T_r(absolute[b],k,k);
            double slip2=trT/dust_mass;
            for(int k=0;k<NUMDIMS;k++) {
                const double mean=dust_momentum_before[k]/dust_mass;
                slip2-=mean*mean;
                const double dv=mean-gas_velocity[k]; slip2+=dv*dv;
            }
            cbe_rms_slip_phys=sqrt(DMAX(0.0,slip2))/All.cf_atime;
        }
        double B_com[3]={0,0,0};
#ifdef DO_FLUID_DRAG_CALCULATION_WITHBFIELDS
        for(int k=0;k<3;k++) B_com[k]=pp[idx].Gas_B[k];
#endif
        const double da_diff[3]={0,0,0};
        const double rho_phys=pp[idx].Gas_Density*All.cf_a3inv;
        const double mu=molecular_weight_estimator_for_gas_around_grain(pp[idx].Gas_Temperature,pp[idx].Gas_fion);
        const double sound_speed=sqrt(GAMMA_DEFAULT*pp[idx].Gas_Temperature/(mu*U_TO_TEMP_UNITS));
        double gas_impulse[3],drag_heat=0,accel_time=pp[idx].Grain_AccelTimeMin;
#ifdef GRAIN_BACKREACTION
        const double gas_mass=pp[idx].Gas_Density*get_particle_volume_ags_P(idx,pp);
        const int couple_gas=gas_mass>0;
#else
        const double gas_mass=0;
        const int couple_gas=0;
#endif
        cbe_dust_drag_lorentz_basis_update(absolute,gas_velocity,rho_phys,sound_speed,
            pp[idx].Gas_Temperature,pp[idx].Gas_fion,B_com,da_diff,pp[idx].Grain_Size,
            dt,gas_mass,couple_gas,gas_impulse,&drag_heat,&accel_time);
        pp[idx].Grain_AccelTimeMin=accel_time;
        double total_mass=0,dust_momentum_after[3]={0,0,0};
        for(int b=0;b<CBE_INTEGRATOR_NBASIS;b++) {
            total_mass+=DMAX(absolute[b][0],0.0);
            for(int k=0;k<NUMDIMS;k++) dust_momentum_after[k]+=cbe_basis_p_r(absolute[b],k);
        }
        double dust_momentum_final[3]={dust_momentum_after[0],dust_momentum_after[1],dust_momentum_after[2]};
#ifdef CBE_DUST_PHASE_TRANSFER
        if(dt>0 && total_mass>0) {
            const double condensed=grain_evolution_local_step(idx,pp,dt,cbe_rms_slip_phys,true);
            const double mass_delta=pp[idx].Mass-dust_mass;
            if(mass_delta!=0 || condensed>0) {
                const double retained=DMAX(0.0,1+(mass_delta-condensed)/total_mass);
                double dtrace=0;
                for(int k=0;k<NUMDIMS;k++) dust_momentum_final[k]=0;
                for(int b=0;b<CBE_INTEGRATOR_NBASIS;b++) {
                    for(int k=0;k<NUMDIMS;k++) dtrace-=cbe_basis_T_r(absolute[b],k,k);
                    cbe_dust_transfer_mass(absolute[b],retained,condensed/total_mass,gas_velocity);
                    for(int k=0;k<NUMDIMS;k++) {
                        dtrace+=cbe_basis_T_r(absolute[b],k,k);
                        dust_momentum_final[k]+=cbe_basis_p_r(absolute[b],k);
                    }
                }
                total_mass+=mass_delta;
                pp[idx].Grain_PhaseMass=mass_delta;
                pp[idx].Grain_PhaseKineticEnergy=0.5*dtrace/(All.cf_atime*All.cf_atime);
                for(int k=0;k<NUMDIMS;k++) pp[idx].Grain_PhaseMomentum[k]=dust_momentum_final[k]-dust_momentum_after[k];
            }
        }
#endif
        double new_frame[3]={old_frame[0],old_frame[1],old_frame[2]};
        if(total_mass>0) for(int k=0;k<NUMDIMS;k++) new_frame[k]=dust_momentum_final[k]/total_mass;
        for(int b=0;b<CBE_INTEGRATOR_NBASIS;b++) {
            double mass,p[3],T[3][3],Q[3];
            cbe_relative_row_to_absolute(absolute[b],zero_frame,&mass,p,T,Q);
            cbe_absolute_to_relative_row(mass,p,T,Q,new_frame,pp[idx].CBE_basis_moments[b]);
            for(int m=0;m<CBE_INTEGRATOR_NMOMENTS;m++)
                pp[idx].CBE_basis_moments_pred[b][m]=pp[idx].CBE_basis_moments[b][m];
        }
        for(int k=0;k<3;k++) {
            pp[idx].dp[k]+=dust_momentum_final[k]-dust_momentum_before[k];
#ifdef GRAIN_BACKREACTION
            pp[idx].Grain_DeltaMomentum[k]=dust_momentum_after[k]-dust_momentum_before[k];
#endif
            pp[idx].Vel[k]=new_frame[k];
            pp[idx].CBE_VelPred[k]=new_frame[k];
        }
#ifdef GRAIN_BACKREACTION
        pp[idx].Grain_DeltaInternalEnergyDrag=drag_heat;
#endif
        return;
    }
#endif



    if((grain_subtype <= 2) && (dt > 0) && (pp[idx].Gas_Density > 0) && (vgas_mag > 0))
    {
        double gamma_eff = GAMMA_DEFAULT;
        double mu_gas = molecular_weight_estimator_for_gas_around_grain(pp[idx].Gas_Temperature, pp[idx].Gas_fion);
        double cs = sqrt(gamma_eff * pp[idx].Gas_Temperature / (mu_gas * U_TO_TEMP_UNITS));
        double rho_gas = pp[idx].Gas_Density * All.cf_a3inv;
        double x0 = 0.469993*sqrt(gamma_eff) * vgas_mag/cs;
        double tstop_inv = MAX_REAL_NUMBER;

#if defined(GRAIN_FLUID) || defined(HYDRO_MULTIFLUID_DUST_DRAG) /* below block calculates grain-gas drag, only makes sense for dust modules specifically */
        double grain_size_cgs = 1.e-5;
        double grain_rho_cgs = 1.;
#if defined(GRAIN_FLUID)
        grain_size_cgs = pp[idx].Grain_Size;
        grain_rho_cgs = All.Grain_Internal_Density;
#endif
        double R_grain_cgs = grain_size_cgs;
        double rho_grain_physical = grain_rho_cgs;
        tstop_inv = grain_stopping_rate(rho_gas, cs, vgas_mag, pp[idx].Gas_Temperature,
                                        pp[idx].Gas_fion, R_grain_cgs,
                                        rho_grain_physical, grain_subtype, gamma_eff);
#elif defined(HYDRO_MULTIFLUID_IONNEUTRAL)
        /* Draine ambipolar drag: tstop_inv = (<sigma v>_in / (m_i + m_n)) * rho_neutral.
         * Hardcoded HI/H+ values; edit two constants for other regimes (HCO+/H2 etc.). */
        double sigmav_in_cgs          = 1.9e-9;                /* HI/H+ momentum-transfer rate coefficient (Draine 1980; ~T^0.5 dep neglected v1) */
        double m_ion_plus_neutral_cgs = 2.0 * PROTONMASS_CGS;  /* H+/HI; replace for other regimes */
        double gamma_AD_cgs  = sigmav_in_cgs / m_ion_plus_neutral_cgs;
        double gamma_AD_code = gamma_AD_cgs * UNIT_DENSITY_IN_CGS * UNIT_TIME_IN_CGS;
        tstop_inv = gamma_AD_code * rho_gas;
#endif /* closes grain-fluid-specific drag calculation block */

        double external_forcing[3]={0}, eps=MIN_REAL_NUMBER;
        pp[idx].Grain_AccelTimeMin = DMAX(1./(eps+tstop_inv), sqrt(pp[idx].Get_Particle_Size()*All.cf_atime/(eps+vgas_mag*tstop_inv)));

#ifdef DO_FLUID_DRAG_CALCULATION_WITHBFIELDS
        if(grain_subtype == 1)
        {
            double grain_charge_cinv = 0;
#if defined(GRAIN_FLUID) || defined(HYDRO_MULTIFLUID_DUST_DRAG) /* below block calculates grain-gas drag, only makes sense for dust modules specifically */
#ifdef GRAIN_FLUID
            grain_charge_cinv = grain_dynamics_charge_to_mass(R_grain_cgs, cs, gamma_eff);
#else
            grain_charge_cinv = grain_charge_to_mass_code(
                grain_charge_dynamics_fit(R_grain_cgs, cs, gamma_eff),
                R_grain_cgs, grain_rho_cgs);
#endif
#endif
            /* this part defines the non-relativistic Boris integrator */
            Vec3<double> bhat, efield={}; double bmag=0, efield_coeff=0;
            bhat = pp[idx].Gas_B * All.cf_a2inv; bmag = bhat.norm_sq();
            Vec3<double> dv = (pp[idx].Vel - pp[idx].Gas_Velocity) / All.cf_atime;
            if(bmag>0) {bmag=sqrt(bmag); bhat /= bmag;} else {bmag=0;}

            double lorentz_coeff = (0.5*dt) * bmag * grain_charge_cinv;
            Vec3<double> v_m = dv + efield * (0.5*efield_coeff);
            Vec3<double> vcrosst = cross(v_m, bhat);
            double tL=1./(eps+0.5*bmag*fabs(grain_charge_cinv)), vgasXB_mag=vcrosst.norm_sq();
            pp[idx].Grain_AccelTimeMin = DMIN(pp[idx].Grain_AccelTimeMin, DMAX(tL, sqrt(pp[idx].Get_Particle_Size()*All.cf_atime/(eps+sqrt(vgasXB_mag)/tL))));
            Vec3<double> v_t = v_m + vcrosst * lorentz_coeff;
            vcrosst = cross(v_t, bhat);
            Vec3<double> v_p = v_m + vcrosst * (2.*lorentz_coeff/(1.+lorentz_coeff*lorentz_coeff));
            v_p += efield * (0.5*efield_coeff);
            Vec3<double> ef_update = (v_p - dv) / dt;
            for(k=0;k<3;k++) {external_forcing[k] += ef_update[k];}
        }
#endif

        /* update conservative variables */
        double delta_egy=0, delta_mom[3]={0};
        double slow_fac = 1 - grain_epstein_supersonic_decay_ratio(x0, tstop_inv, dt);
        for(k=0; k<3; k++)
        {
            double v_init = pp[idx].Vel[k] / All.cf_atime, v_gas_i = pp[idx].Gas_Velocity[k] / All.cf_atime;
            double vel_new = v_init + slow_fac * (v_gas_i - v_init);
            double vdrift = 0, dv_k;
            if(tstop_inv > 0) {vdrift = external_forcing[k] / (tstop_inv * sqrt(1+x0*x0));}
            dv_k = slow_fac * (v_gas_i - v_init + vdrift);
            if(isnan(vdrift)||isnan(slow_fac)) {dv_k = 0;}
            vel_new = v_init + dv_k;
            delta_mom[k] = pp[idx].Mass * (vel_new - v_init);
            delta_egy += 0.5*pp[idx].Mass * (vel_new*vel_new - v_init*v_init);
#ifdef GRAIN_BACKREACTION
            pp[idx].Grain_DeltaMomentum[k] = delta_mom[k] * All.cf_atime;
#endif
            pp[idx].GravAccel[k] += dv_k / (dt * All.cf_a2inv);
        }
    } /* closes check for gas density, dt, vmag > 0, subtype valid */

#ifdef PIC_MHD
    /* PIC_SPEEDOFLIGHT_REDUCTION default is set globally in precompiler_logic.h
     * so this and the PIC timestep limiter (core/timestep.cc) stay consistent. */
    if((grain_subtype >= 3) && (dt > 0) && (pp[idx].Gas_Density>0) && (vgas_mag > 0))
    {
        double reduced_C = PIC_SPEEDOFLIGHT_REDUCTION * C_LIGHT_CODE;
        double charge_to_mass_ratio_dimensionless = All.PIC_Charge_to_Mass_Ratio;
        double dt_cgs = dt * UNIT_TIME_IN_CGS;
        double lorentz_units = 1./C_LIGHT_CGS;
#ifdef PIC_MHD_NEW_RSOL_METHOD
        lorentz_units *= PIC_SPEEDOFLIGHT_REDUCTION;
#endif
        Vec3<double> bhat={}; double Bmag=0;
        bhat = pp[idx].Gas_B * All.cf_a2inv; Bmag = bhat.norm_sq();
        Vec3<double> beta_true_gas = pp[idx].Gas_Velocity / (All.cf_atime*C_LIGHT_CODE);
        if(Bmag>0) {Bmag=sqrt(Bmag); bhat /= Bmag;} else {Bmag=0;}
        double Bmag_cgs = Bmag * UNIT_B_IN_GAUSS;
        double efield_coeff = (0.5*dt_cgs) * (charge_to_mass_ratio_dimensionless * ELECTRONCHARGE_CGS/PROTONMASS_CGS) * Bmag_cgs * lorentz_units;
        Vec3<double> efield = cross(beta_true_gas, bhat) * (-1.0);
        Vec3<double> beta_true_cr_0 = pp[idx].Vel / (All.cf_atime*reduced_C);
        double beta2_true_cr = beta_true_cr_0.norm_sq();
        double gamma_0 = 1/sqrt(1-beta2_true_cr);
        Vec3<double> betagamma_0 = beta_true_cr_0 * gamma_0;

        Vec3<double> betagamma_m = betagamma_0 + efield * efield_coeff;
        double lorentz_coeff_tau = efield_coeff / sqrt(1+betagamma_m.norm_sq());
        Vec3<double> beta_b_crosst = cross(betagamma_m, bhat);
        Vec3<double> betagamma_t = betagamma_m + beta_b_crosst * lorentz_coeff_tau;
        beta_b_crosst = cross(betagamma_t, bhat);
        Vec3<double> betagamma_p = betagamma_m + beta_b_crosst * (2.*lorentz_coeff_tau/(1.+lorentz_coeff_tau*lorentz_coeff_tau));
        betagamma_p += efield * efield_coeff;
        double betagamma2_p = betagamma_p.norm_sq(), gamma_f = sqrt(1+betagamma2_p);
        Vec3<double> beta_true_cr_f = betagamma_p / gamma_f;

        for(k=0;k<3;k++)
        {
#ifdef GRAIN_BACKREACTION
            double delta_momentum = pp[idx].Mass * C_LIGHT_CODE * (beta_true_cr_f[k]*gamma_f - beta_true_cr_0[k]*gamma_0) * All.cf_atime;
#ifdef PIC_MHD_NEW_RSOL_METHOD
            delta_momentum /= PIC_SPEEDOFLIGHT_REDUCTION;
#endif
            pp[idx].Grain_DeltaMomentum[k] += delta_momentum;
#endif
            pp[idx].GravAccel[k] += (beta_true_cr_f[k]-beta_true_cr_0[k]) * reduced_C / (dt * All.cf_a2inv);
        }
    }
#endif

#ifdef GRAIN_EVOLUTION
    /* Per-superparticle local operators. Co-located with the
     * drag kernel because (a) every Gas_* field they need is already in
     * registers here, (b) any back-reaction they generate piggybacks on
     * the existing GRAIN_BACKREACTION writeback infrastructure rather than
     * requiring a parallel pass. Gated on grain_subtype <= 2 so PIC
     * particles (subtype >= 3) -- whose Composition[] would be meaningless
     * -- are skipped. Restricted to GRAIN_PTYPES sources: Type==0 dust-fluid
     * sources will not be compatible in COND/SUBL/sputter */
    if(drag_eligible_source && (grain_subtype <= 2) && (dt > 0)) {
        grain_evolution_local_step(idx, pp, dt, vgas_mag);
#if defined(GRAIN_BACKREACTION) && (GRAIN_EVOLUTION & (32|64))
        double dm_evol = 0;
        for(int kv = 0; kv < GRAIN_NUM_VOLATILE_SPECIES; kv++) dm_evol += (double)pp[idx].Grain_DeltaVolatileMass[kv];
        if(dm_evol != 0) {
            for(int k = 0; k < 3; k++) {
                const double dp_evol = dm_evol * pp[idx].Vel[k];
                pp[idx].Grain_DeltaMomentum[k] += dp_evol;
                pp[idx].dp[k] += dp_evol;
            }
        }
#endif
    }
#endif
}


static int *g_grain_drag_map_buf = NULL;
static size_t g_grain_drag_map_cap = 0;

static int *grain_drag_ensure_map_buf(size_t need)
{
    if(need > g_grain_drag_map_cap) {
        Kokkos::fence();
        if(g_grain_drag_map_buf) {
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_grain_drag_map_buf);
            g_grain_drag_map_buf = NULL;
            g_grain_drag_map_cap = 0;
        }
        int *nb = (int *) gizmo_gpu_alloc_shared(need * sizeof(int), NULL);
        if(nb) {
            g_grain_drag_map_buf = nb;
            g_grain_drag_map_cap = need;
        }
    }
    return g_grain_drag_map_buf;
}

void grain_drag_gpu_buffers_release(void)
{
    if(g_grain_drag_map_buf) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_grain_drag_map_buf);
        g_grain_drag_map_buf = NULL;
        g_grain_drag_map_cap = 0;
    }
}

#if defined(GRAIN_BACKREACTION)
/* Reset receiver gas Grain_AccelTimeMin = MAX_REAL_NUMBER before grain_backrx_calc().
 * Dispatches in-place on GPU when particle storage is device-accessible and active count
 * crosses GPU_OFFLOAD_PARTICLE_LOOP (avoids a full HBM->CPU->HBM C2C sweep over active gas). */
void grain_backrx_reset_gas_accel_time(const int *active_indices, int num_active)
{
    if(!active_indices || num_active <= 0) {return;}
    if(!gizmo_gpu_default_space_is_host() &&
       gizmo_particle_storage_device_reads_in_place() &&
       gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, num_active))
    {
        int *map_buf = grain_drag_ensure_map_buf((size_t) num_active);
        if(map_buf) {
            memcpy(map_buf, active_indices, (size_t) num_active * sizeof(int));
            GIZMO_GPU_ENSURE_ALL_FRESH();
            struct particle_data *kp = P;
            const int *kmap = map_buf;
            gizmo_gpu_kernel_launch("grain_backrx_reset", num_active, KOKKOS_LAMBDA(int k) {
                const int ii = kmap[k];
                if(kp[ii].Type != 0) {return;}
#ifdef HYDRO_MULTIFLUID
                if(kp[ii].FluidType != FLUID_DEFAULT) {return;}
#endif
                kp[ii].Grain_AccelTimeMin = MAX_REAL_NUMBER;
            });
            gpu_particles_arena_invalidate();
            return;
        }
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) num_active))
#endif
    for(int k = 0; k < num_active; k++) {
        const int ii = active_indices[k];
        if(P[ii].Type != 0) {continue;}
#ifdef HYDRO_MULTIFLUID
        if(P[ii].FluidType != FLUID_DEFAULT) {continue;}
#endif
        P[ii].Grain_AccelTimeMin = MAX_REAL_NUMBER;
    }
}
#endif


/* Dispatch function: tiny-N → OMP host path; large-N → GPU in-place or tiled staged path.
 * Caller (apply_grain_dragforce) pre-filters active_indices to GRAIN_PTYPES only,
 * so num_active here is the true active grain count. */
void grain_drag_evaluate(struct particle_data *P_host, struct gas_cell_data *CellP_host,
                         int *active_indices, int num_active)
{
    if(num_active <= 0) return;

    if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, num_active))
    {
        /* Tiny-N CPU/OMP path: dispatch directly on host, no GPU launch, no Kokkos
           allocation, no compact gather/scatter.  Each thread writes only its own grain
           particle (unique indices from caller) so this is thread-safe.
           GIZMO_GPU_ENSURE_ALL_FRESH is NOT called here: host code reads the host All
           extern directly; the device-pass-only #define All AllDeviceMirror is inert. */
        PRINT_STATUS("  grain drag (OMP): %d active grains", num_active);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
        for(int a = 0; a < num_active; a++) {
            grain_drag_kernel(active_indices[a], P_host, CellP_host);
#if defined(GRAIN_EVOLUTION) || (defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_OWN_MESH) && \
    (defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)))
            if(P_host == P) {host_walk_shadow_update_particle(active_indices[a]);}
#endif
        }
        return;
    }

    /* Large-N GPU path: grain_drag_kernel never reads CellP (every gas property
       it needs was interpolated onto the grain in the density loop), so no gas
       cell staging buffer is needed. */
    GIZMO_GPU_ENSURE_ALL_FRESH();
    const int in_place = (P_host == P && gizmo_particle_storage_device_reads_in_place()) ? 1 : 0;

    if(in_place) {
        if(!grain_drag_ensure_map_buf((size_t) num_active)) {
            char msg[256];
            snprintf(msg, sizeof(msg),
                     "grain drag: could not stage index map for %d grains (%.1f MB); no drag is applied",
                     num_active, (double) ((size_t) num_active * sizeof(int)) / (1024.0 * 1024.0));
            gizmo_request_controlled_stop(7718, msg, __FILE__, __LINE__, __FUNCTION__);
            return;
        }
        memcpy(g_grain_drag_map_buf, active_indices, (size_t) num_active * sizeof(int));

        PRINT_STATUS("  grain drag (GPU in-place): %d active grains", num_active);

        struct particle_data *kp = P_host;
        const int *kmap = g_grain_drag_map_buf;
        gizmo_gpu_kernel_launch("grain_drag", num_active, KOKKOS_LAMBDA(int jslot) {
            grain_drag_kernel(kmap[jslot], kp, nullptr);
        });
#if defined(GRAIN_EVOLUTION) || (defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_OWN_MESH) && \
    (defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)))
        host_walk_shadow_update_indices(active_indices, num_active);
#endif
        gpu_particles_arena_invalidate();
        return;
    }

    static const int GPU_GRAIN_STAGED_BATCH_SIZE = 131072;
    const int batch_cap = (num_active < GPU_GRAIN_STAGED_BATCH_SIZE) ? num_active : GPU_GRAIN_STAGED_BATCH_SIZE;
    const size_t grain_stage_bytes = (size_t) batch_cap * sizeof(struct particle_data);
    struct particle_data *compact_P = (struct particle_data *) gizmo_gpu_alloc_shared(grain_stage_bytes, NULL);
    if(!compact_P) {
        char msg[256];
        snprintf(msg, sizeof(msg),
                 "grain drag: could not stage %d grains (%.1f MB); no drag is applied",
                 batch_cap, (double) grain_stage_bytes / (1024.0 * 1024.0));
        gizmo_request_controlled_stop(7718, msg, __FILE__, __LINE__, __FUNCTION__);
        return;
    }

    PRINT_STATUS("  grain drag (GPU staged): %d active grains", num_active);

    for(int batch_start = 0; batch_start < num_active; batch_start += GPU_GRAIN_STAGED_BATCH_SIZE) {
        int batch_n = num_active - batch_start;
        if(batch_n > GPU_GRAIN_STAGED_BATCH_SIZE) batch_n = GPU_GRAIN_STAGED_BATCH_SIZE;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, batch_n))
#endif
        for(int j = 0; j < batch_n; j++)
            compact_P[j] = P_host[active_indices[batch_start + j]];

        {
            struct particle_data *kp = compact_P;
            gizmo_gpu_kernel_launch("grain_drag", batch_n, KOKKOS_LAMBDA(int j) {
                grain_drag_kernel(j, kp, nullptr);
            }, batch_start);
        }

        /* Scatter back only the fields grain_drag_kernel writes. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, batch_n))
#endif
        for(int j = 0; j < batch_n; j++) {
            int ii = active_indices[batch_start + j];
            P_host[ii].GravAccel = compact_P[j].GravAccel;
            P_host[ii].Grain_AccelTimeMin = compact_P[j].Grain_AccelTimeMin;
#if defined(SINK_PARTICLES) && defined(GRAIN_FLUID)
            P_host[ii].SwallowID = compact_P[j].SwallowID;
#ifdef SINGLE_STAR_SINK_DYNAMICS
            P_host[ii].SwallowTime = compact_P[j].SwallowTime;
#endif
#endif
#if defined(GRAIN_BACKREACTION)
            P_host[ii].Grain_DeltaMomentum = compact_P[j].Grain_DeltaMomentum;
#ifdef CBE_DUST_PHASE_TRANSFER
            P_host[ii].Grain_PhaseMass = compact_P[j].Grain_PhaseMass;
            P_host[ii].Grain_PhaseMomentum = compact_P[j].Grain_PhaseMomentum;
            P_host[ii].Grain_PhaseKineticEnergy = compact_P[j].Grain_PhaseKineticEnergy;
#endif
#if defined(CBE_INTEGRATOR_DUST)
            P_host[ii].Grain_DeltaInternalEnergyDrag = compact_P[j].Grain_DeltaInternalEnergyDrag;
#endif
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_OWN_MESH)
            if(CBE_INTEGRATOR_MASSIVE_DOES_TYPE(P_host[ii].Type) && IS_DUST_GRAIN(P_host[ii].Type)) {
                P_host[ii].Vel = compact_P[j].Vel;
                P_host[ii].dp = compact_P[j].dp;
                for(int k=0;k<3;k++) P_host[ii].CBE_VelPred[k]=compact_P[j].CBE_VelPred[k];
                for(int b=0;b<CBE_INTEGRATOR_NBASIS;b++)
                    for(int m=0;m<CBE_INTEGRATOR_NMOMENTS;m++) {
                        P_host[ii].CBE_basis_moments[b][m]=compact_P[j].CBE_basis_moments[b][m];
                        P_host[ii].CBE_basis_moments_pred[b][m]=compact_P[j].CBE_basis_moments_pred[b][m];
                        P_host[ii].CBE_basis_moments_dt[b][m]=compact_P[j].CBE_basis_moments_dt[b][m];
                    }
            }
#endif
#ifdef GRAIN_EVOLUTION
            P_host[ii].Mass       = compact_P[j].Mass;
            P_host[ii].Grain_Size = compact_P[j].Grain_Size;
#if (GRAIN_EVOLUTION & (32|64))
#ifdef GRAIN_BACKREACTION
            P_host[ii].dp = compact_P[j].dp;
#endif
            for(int s = 0; s < GRAIN_NUM_SPECIES; s++) { P_host[ii].Composition[s] = compact_P[j].Composition[s]; }
            for(int kv = 0; kv < GRAIN_NUM_VOLATILE_SPECIES; kv++) { P_host[ii].Grain_DeltaVolatileMass[kv] = compact_P[j].Grain_DeltaVolatileMass[kv]; }
            P_host[ii].Grain_DeltaInternalEnergyHeating = compact_P[j].Grain_DeltaInternalEnergyHeating;
#endif
#endif
#if defined(GRAIN_EVOLUTION) || (defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_OWN_MESH) && \
    (defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)))
            if(P_host == P) {host_walk_shadow_update_particle(ii);}
#endif
        }
    }

    if(P_host == P) { gpu_particles_arena_invalidate(); }
    Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(compact_P);
}

#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
KOKKOS_FUNCTION
static void cbe_dust_gas_drag_cell(int i, struct particle_data *pp, struct gas_cell_data *cellp)
{
    if(pp[i].Type!=0 || !(pp[i].Mass>0) || !(cellp[i].Density>0)) return;
#ifndef GRAIN_BACKREACTION
    pp[i].Grain_AccelTimeMin=MAX_REAL_NUMBER;
#endif
    double cbe_mass=0;
    for(int b=0;b<CBE_INTEGRATOR_NBASIS;b++) cbe_mass+=DMAX(cellp[i].CBE_basis_moments[b][0],0.0);
    if(!(cbe_mass>0)) return;
    const double dt=get_particle_timestep_in_physical(i,pp);
    if(!(dt>0)) return;
    double gas_velocity[3]={pp[i].Vel[0],pp[i].Vel[1],pp[i].Vel[2]};
    double B_com[3]={0,0,0};
#ifdef MAGNETIC
    Vec3<double> B=cellp[i].Bfield();
    for(int k=0;k<3;k++) B_com[k]=B[k];
#endif
    double da_diff[3]={0,0,0};
    double rho_phys=cellp[i].Density*All.cf_a3inv;
    double sound_speed=cellp[i].effective_soundspeed();
    double temperature=cellp[i].temperature();
#ifdef GRAIN_EVOLUTION
    double dust_p_before[3]={0,0,0},dust_trT_before=0;
    for(int b=0;b<CBE_INTEGRATOR_NBASIS;b++) for(int k=0;k<NUMDIMS;k++) {
        dust_p_before[k]+=cbe_basis_p_r(cellp[i].CBE_basis_moments[b],k);
        dust_trT_before+=cbe_basis_T_r(cellp[i].CBE_basis_moments[b],k,k);
    }
    double slip2=dust_trT_before/cbe_mass;
    for(int k=0;k<NUMDIMS;k++) {
        const double mean=dust_p_before[k]/cbe_mass;
        slip2-=mean*mean;
        const double dv=mean-gas_velocity[k]; slip2+=dv*dv;
    }
    GrainLocalEvolState evol={};
    evol.dust_mass=cbe_mass; evol.grain_size=(pp[i].Grain_Size>0)?pp[i].Grain_Size:All.Grain_Size_Min;
    evol.rho_gas_phys=rho_phys; evol.gas_temperature=temperature;
    evol.v_slip_rms_phys=sqrt(DMAX(0.0,slip2))/All.cf_atime;
    evol.cell_volume_code=pp[i].Mass/cellp[i].Density;
    for(int s=0;s<GRAIN_NUM_SPECIES;s++) evol.composition[s]=pp[i].Composition[s];
#if (GRAIN_EVOLUTION & (32|64))
    for(int kv=0;kv<GRAIN_NUM_VOLATILE_SPECIES;kv++) evol.volatile_fraction[kv]=cellp[i].VolatileSpecies[kv];
#endif
    grain_evolution_local_step_state(evol,dt,true);
    const double gas_mass_old=pp[i].Mass;
    double dust_mass_delta=evol.dust_mass-cbe_mass;
    const double gas_mass_new=gas_mass_old-dust_mass_delta;
    if(!(gas_mass_new>0)) {
        dust_mass_delta=0;
        evol.dust_mass=cbe_mass;
        evol.grain_size=(pp[i].Grain_Size>0)?pp[i].Grain_Size:All.Grain_Size_Min;
        for(int s=0;s<GRAIN_NUM_SPECIES;s++) evol.composition[s]=pp[i].Composition[s];
    }
    double condensed=0;
    bool phase_changed=dust_mass_delta!=0;
#if (GRAIN_EVOLUTION & (32|64))
    if(gas_mass_new>0) for(int kv=0;kv<GRAIN_NUM_VOLATILE_SPECIES;kv++) {
        condensed+=DMAX(0.0,evol.dust_mass_delta[kv]);
        phase_changed|=evol.dust_mass_delta[kv]!=0;
    }
#endif
    if(phase_changed) {
        const double retained=DMAX(0.0,1+(dust_mass_delta-condensed)/cbe_mass);
        for(int b=0;b<CBE_INTEGRATOR_NBASIS;b++)
            cbe_dust_transfer_mass(cellp[i].CBE_basis_moments[b],retained,condensed/cbe_mass,gas_velocity);
        double dust_p_after[3]={0,0,0},dust_trT_after=0;
        for(int b=0;b<CBE_INTEGRATOR_NBASIS;b++) for(int k=0;k<NUMDIMS;k++) {
            dust_p_after[k]+=cbe_basis_p_r(cellp[i].CBE_basis_moments[b],k);
            dust_trT_after+=cbe_basis_T_r(cellp[i].CBE_basis_moments[b],k,k);
        }
        if(gas_mass_new>0) {
            double gas_velocity_old[3]={gas_velocity[0],gas_velocity[1],gas_velocity[2]};
            double gas_energy=gas_mass_old*cellp[i].InternalEnergy;
            for(int k=0;k<NUMDIMS;k++) gas_energy+=0.5*gas_mass_old*gas_velocity[k]*gas_velocity[k]/(All.cf_atime*All.cf_atime);
            gas_energy-=0.5*(dust_trT_after-dust_trT_before)/(All.cf_atime*All.cf_atime);
#if (GRAIN_EVOLUTION & (32|64))
            gas_energy+=evol.gas_energy_delta;
            for(int kv=0;kv<GRAIN_NUM_VOLATILE_SPECIES;kv++)
                cellp[i].VolatileSpecies[kv]=(MyFloat)DMAX(0.0,(gas_mass_old*cellp[i].VolatileSpecies[kv]-evol.dust_mass_delta[kv])/gas_mass_new);
#endif
            for(int k=0;k<NUMDIMS;k++) gas_velocity[k]=(gas_mass_old*gas_velocity[k]-(dust_p_after[k]-dust_p_before[k]))/gas_mass_new;
            double kinetic=0; for(int k=0;k<NUMDIMS;k++) kinetic+=0.5*gas_velocity[k]*gas_velocity[k]/(All.cf_atime*All.cf_atime);
            pp[i].Mass=cellp[i].Mass=gas_mass_new;
            pp[i].Vel={gas_velocity[0],gas_velocity[1],gas_velocity[2]};
            cellp[i].VelPred={gas_velocity[0],gas_velocity[1],gas_velocity[2]};
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            cellp[i].MassTrue-=dust_mass_delta;
#endif
            for(int k=0;k<NUMDIMS;k++)
                pp[i].dp[k]+=gas_mass_new*gas_velocity[k]-gas_mass_old*gas_velocity_old[k];
            cellp[i].Density*=gas_mass_new/gas_mass_old;
            cellp[i].InternalEnergy=cellp[i].InternalEnergyPred=DMAX(0.0,gas_energy/gas_mass_new-kinetic);
            rho_phys=cellp[i].Density*All.cf_a3inv;
            sound_speed=cellp[i].effective_soundspeed();
            temperature=cellp[i].temperature();
        }
    }
    pp[i].Grain_Size=(MyFloat)evol.grain_size;
    for(int s=0;s<GRAIN_NUM_SPECIES;s++) {pp[i].Composition[s]=(MyFloat)evol.composition[s]; cellp[i].CBE_DustSpeciesMass[s]=evol.dust_mass*evol.composition[s];}
    cellp[i].CBE_GrainNumber=evol.dust_mass/(evol.grain_size*evol.grain_size*evol.grain_size);
    cbe_mass=evol.dust_mass;
#endif
    double impulse[3],heating=0,accel_time=pp[i].Grain_AccelTimeMin;
#ifdef GRAIN_BACKREACTION
    const int couple_gas=1;
#else
    const int couple_gas=0;
#endif
    cbe_dust_drag_lorentz_basis_update(cellp[i].CBE_basis_moments,gas_velocity,
        rho_phys,sound_speed,temperature,-1,B_com,da_diff,
        (pp[i].Grain_Size>0)?pp[i].Grain_Size:All.Grain_Size_Min,dt,
        pp[i].Mass,couple_gas,impulse,&heating,&accel_time);
    pp[i].Grain_AccelTimeMin=DMIN(pp[i].Grain_AccelTimeMin,accel_time);
#ifdef GRAIN_BACKREACTION
    for(int k=0;k<3;k++) {
        const double dv=gas_velocity[k]-pp[i].Vel[k];
        pp[i].Vel[k]=gas_velocity[k];
        cellp[i].VelPred[k]+=dv;
        pp[i].dp[k]+=impulse[k];
    }
    if(heating!=0 && isfinite(heating)) {
        const double du=heating/pp[i].Mass;
        cellp[i].InternalEnergy+=du;
        cellp[i].InternalEnergyPred+=du;
    }
#endif
    cbe_sync_gas_pred_to_conserved(cellp[i]);
}

void cbe_dust_gas_drag(void)
{
    const int n_act = (int) ActiveParticleList.size();
    if(n_act <= 0) {return;}
    const int *act_ptr = ActiveParticleList.data();
    if(!gizmo_gpu_default_space_is_host() &&
       gizmo_particle_storage_device_reads_in_place() &&
       gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n_act))
    {
        int *map_buf = grain_drag_ensure_map_buf((size_t) n_act);
        if(map_buf) {
            memcpy(map_buf, act_ptr, (size_t) n_act * sizeof(int));
            GIZMO_GPU_ENSURE_ALL_FRESH();
            struct particle_data *kp = P;
            struct gas_cell_data *kc = CellP;
            const int *kmap = map_buf;
            gizmo_gpu_kernel_launch("cbe_dust_gas_drag", n_act, KOKKOS_LAMBDA(int k) {
                cbe_dust_gas_drag_cell(kmap[k], kp, kc);
            });
#if defined(GRAIN_EVOLUTION) || (defined(GRAIN_BACKREACTION) && defined(COMPUTE_JERK_IN_GRAVTREE))
            host_walk_shadow_update_indices(act_ptr, n_act);
#endif
            gpu_particles_arena_invalidate();
            return;
        }
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n_act))
#endif
    for(int k = 0; k < n_act; k++) {
        const int i = act_ptr[k];
        cbe_dust_gas_drag_cell(i, P, CellP);
#if defined(GRAIN_EVOLUTION) || (defined(GRAIN_BACKREACTION) && defined(COMPUTE_JERK_IN_GRAVTREE))
        if(P[i].Type == 0) {host_walk_shadow_update_particle(i);}
#endif
    }
}
#endif


/* Per-TU init function: sets this TU's All_ptr to the shared UVM allocation */

#else /* stubs */

void grain_drag_gpu_buffers_release(void) {}
void grain_drag_evaluate(struct particle_data *, struct gas_cell_data *, int *, int) {}
#if defined(GRAIN_BACKREACTION)
void grain_backrx_reset_gas_accel_time(const int *, int) {}
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
void cbe_dust_gas_drag(void) {}
#endif

#endif /* DO_FLUID_ALTSPECIES_DRAG_CALCULATION */
