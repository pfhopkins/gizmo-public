/* hydro_functions.h — GPU-callable hydro force kernel functions (AthenaK pattern).
 *
 * Contains: struct hydro_evaluate_data_in_, struct hydro_evaluate_data_out_,
 *   hydro_accumulate_neighbor().
 *
 * The per-neighbor-pair flux computation extracted from hydro_evaluate.h.
 * Includes the Riemann solver, face reconstruction, and all physics sub-modules
 * via their existing inline include files.
 *
 * For GPU builds: the GPU TU includes this with KOKKOS_INLINE_FUNCTION as
 * __device__ __host__ inline; all sub-includes (reimann.h, hydro_core_meshless.h,
 * etc.) are compiled into device code.
 *
 * NOTE: Conservation is maintained because the symmetric neighbor list visits
 * each pair from both sides — each particle processes all fluxes as the i-side
 * (the legacy j_is_active_for_fluxes / symmetric-dispatch path has been removed).
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#ifndef HYDRO_FUNCTIONS_H
#define HYDRO_FUNCTIONS_H

#ifdef COSMIC_RAY_FLUID
#include "../eos/cosmic_ray_fluid/cosmic_ray_functions.h"
#endif

#include "../core/wakeup_sidecar.h"
#include "hydro_pair_types.h"
#include "compute_finitevol_faces_functions.h"
/* Pair-core adapters may perform the same wakeup atomics as the outer pair
 * accumulator, so the portable operations must be visible before the core
 * header is parsed. */
#define HYDRO_ATOMIC_ADD(ptr, val) Kokkos::atomic_add(ptr, val)
#define HYDRO_ATOMIC_STORE(ptr, val) Kokkos::atomic_store(ptr, val)
#define HYDRO_ATOMIC_MAX(ptr, val) Kokkos::atomic_max(ptr, val)
#include "hydro_core_meshless_functions.h"
#include "hydro_core_sph_functions.h"
#include "conduction_functions.h"
#include "viscosity_functions.h"
#include "nonideal_mhd_functions.h"
#include "../solids/elastic_stress_tensor_force_functions.h"
#include "../solids/elastic_physics_functions.h"  /* get_negative_pressure_tensilecorrfac (KOKKOS_INLINE) for hydro_accumulate_neighbor device pass */
#include "../turb/turbulent_diffusion_functions.h"
#include "../turb/chimes_turbulent_ion_diffusion_functions.h"
#include "../eos/cosmic_ray_fluid/cosmic_ray_diffusion_functions.h"
#include "../radiation/rt_direct_ray_transport_functions.h"
#include "../radiation/rt_diffusion_explicit_functions.h"

/* Requires: allvars.h, proto.h, kernel.h, reimann.h included before this header.
   Also requires Conserved_var_Riemann, kernel_hydra, and caller-provided
   INPUT_STRUCT_NAME / OUTPUT_STRUCT_NAME aliases to be in scope. */

/* Portable atomic operations: Kokkos atomics on GPU, direct write on CPU.
   On CPU the caller ensures thread safety via OpenMP atomics at a higher level. */
/* Row-invariant precomputation for active particle i (computed once per row,
 * reused across all neighbors j in hydro_accumulate_neighbor). */
KOKKOS_INLINE_FUNCTION
struct hydro_row_precomp hydro_row_precomp_init(const struct INPUT_STRUCT_NAME &local)
{
    struct hydro_row_precomp p = {};
    if(local.Mass > 0 && local.Density > 0) {
        p.V_i = (double)local.Mass / (double)local.Density;
#if (NUMDIMS == 3)
        p.Particle_Size_i = cbrt(p.V_i) * All.cf_atime;
#elif (NUMDIMS == 2)
        p.Particle_Size_i = sqrt(p.V_i) * All.cf_atime;
#else
        p.Particle_Size_i = p.V_i * All.cf_atime;
#endif
    }
    if(local.KernelRadius > 0) {
        kernel_hinv(local.KernelRadius, &p.hinv_i, &p.hinv3_i, &p.hinv4_i);
    }
#if defined(RT_SOLVER_EXPLICIT) && (N_RT_FREQ_BINS > 0) && (!defined(RT_EVOLVE_FLUX) || defined(RT_EVOLVE_INTENSITIES) || !defined(RT_ENHANCED_NUMERICAL_DIFFUSION))
    const double rho_a3inv = p.Particle_Size_i * local.Density * All.cf_a3inv;
    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
        p.tau_c_i[k] = rho_a3inv * local.Rad_Kappa[k];
    }
#endif
#if defined(COSMIC_RAY_FLUID) && defined(CRFLUID_EVOLVE_SPECTRUM)
    for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
        p.cr_inv_gamma_m1[k] = 1.0 / (GAMMA_COSMICRAY(k) - 1.);
    }
#endif
    return p;
}


/* Per-neighbor-pair hydro flux accumulation for particle i: kernel evaluation,
 * face reconstruction, Riemann solve, and flux accumulation into 'out'.
 *
 * substep_mode selects what a transport sub-step (TRANSPORT_SUBCYCLE) needs; the
 * hydro pass uses HYDRO_PAIR_HYDRO_PASS and computes everything. A sub-step keeps
 * only the cosmic-ray and radiation pair fluxes, which need the face geometry and
 * the pair signal speed kernel.vsig (with MFM+GALSF the Riemann solve sets it).
 * Where nothing the Riemann problem feeds changes between sub-steps
 * (HYDRO_PAIR_SUBSTEP_REUSES_RIEMANN), the first sub-step solves it, stores
 * kernel.vsig in *substep_vsig (if given) and raises the neighbours' wake-ups;
 * later sub-steps restore kernel.vsig and compute only the face geometry and the
 * transport fluxes. No sub-step computes the other modules, the hydro fluxes or the
 * MFV mass flux to the neighbour. */
template <bool IsSubstep = false>
KOKKOS_INLINE_FUNCTION
void hydro_accumulate_neighbor(
    struct INPUT_STRUCT_NAME &local,
    struct OUTPUT_STRUCT_NAME &out,
    struct kernel_hydra &kernel,
    struct Conserved_var_Riemann &Fluxes,
    int j, double dt_hydrostep_i,
    struct particle_data *P, struct gas_cell_data *CellP,
    int *TimeBinActive_arr, int *NeedToWakeup_flag,
    const WakeupDirtyDeviceView &WakeupDirty_view, int substep_mode, double *substep_vsig,
    const struct hydro_row_precomp &precomp,
    struct transport_substep_pair_geom *substep_geom = nullptr,
    struct particle_data *P_write = nullptr)
{
    int k;
    if(substep_mode == HYDRO_PAIR_SUBSTEP_WAKEUP_ONLY && (!TimeBinActive_arr || TimeBinActive_arr[P[j].TimeBin])) return;
#ifdef HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE
    const bool cooling_face_replay = IsSubstep && (substep_mode == HYDRO_PAIR_SUBSTEP_COOLING_REPLAY) && (substep_geom != nullptr);
    if constexpr (IsSubstep) {
        if(cooling_face_replay) {
            const double cached_fan = substep_geom->Face_Area_Norm;
            if(cached_fan < 0.0) {return;} /* early-skipped on sub-step 0 (out of radius / Mass<=0 / DelayTime>0) */
            if(cached_fan == 0.0 && (!TimeBinActive_arr || TimeBinActive_arr[P[j].TimeBin])) {return;} /* zero face & active j */
        }
    }
#else
    const bool cooling_face_replay = false;
#endif
    if(!cooling_face_replay) {
        if(P[j].Mass <= 0) return;
        if(CellP[j].Density <= 0) return;
#ifdef GALSF_SUBGRID_WINDS
        if(CellP[j].DelayTime > 0) return;
#endif
    }

    double dt_hydrostep_j = get_particle_timestep_in_physical(j, P);
    double dt_hydrostep = DMAX(dt_hydrostep_i, dt_hydrostep_j);
#ifdef TRANSPORT_SUBCYCLE
    if constexpr (IsSubstep) {
        dt_hydrostep *= All.Transport_Subcycle_dt_fraction; /* transport flux limiters act per sub-step */
    } else if(substep_mode != HYDRO_PAIR_HYDRO_PASS) {
        dt_hydrostep *= All.Transport_Subcycle_dt_fraction;
    }
#endif

    kernel.dp = local.Pos - P[j].Pos;
    nearest_xyz(kernel.dp);
    double r2 = kernel.dp.norm_sq();
    kernel.h_j = P[j].KernelRadius;

    if(!cooling_face_replay) {
        if((r2 >= kernel.h_i * kernel.h_i) && (r2 >= kernel.h_j * kernel.h_j)) return;
        if(r2 <= 0) return;
#if defined(GENERAL_RELATIVITY) && (GR_METRIC>0)
        if(gr_pair_crosses_excised_hole(local.Pos, kernel.h_i, kernel.dp, kernel.h_j)) return; /* a black hole lies between i and j */
#endif
#ifdef HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE
        if constexpr (IsSubstep) {
            if(substep_mode == HYDRO_PAIR_SUBSTEP_FIRST && substep_geom) {
                substep_geom->Face_Area_Norm = 0.0; /* passed early checks: distinguishes zero-face (0.0) from early-skip (-1.0) */
            }
        }
#endif
    }

    kernel.r = sqrt(r2);
    double rinv = 1.0 / kernel.r;

    Vec3<MyDouble> VelPred_j = CellP[j].VelPred;
    NGB_SHEARBOX_BOUNDARY_VELCORR_(local.Pos, P[j].Pos, VelPred_j, -1);
#ifdef GENERAL_RELATIVITY
    /* GR: Eulerian velocity of j, its spatial four-velocity W*v (reconstructed in the core) and the coordinate velocity of its mesh-generating point */
    struct hydro_gr_pair_j grj;
    const struct gr_metric *gr_j = &(CellP[j].gr);
    grj.gr_limiter_j = gr_j->limiter;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    grj.VelCoord_j = CellP[j].ParticleVel;
#else
    grj.VelCoord_j = CellP[j].VelPred;
#endif
    VelPred_j = Vphys(VelPred_j, gr_j);
    {double Wlorentz_j = lorentz_factor(gr_j->gamma, VelPred_j, grj.gr_limiter_j); grj.FourVelocity_j = Wlorentz_j*VelPred_j;} /* (the velocity is limited in place where required) */
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    Vec3<MyDouble> ParticleVel_j = CellP[j].ParticleVel; /* the mesh-generating point of j, as for i */
    NGB_SHEARBOX_BOUNDARY_VELCORR_(local.Pos, P[j].Pos, ParticleVel_j, -1);
#ifdef GENERAL_RELATIVITY
    ParticleVel_j = Vphys(ParticleVel_j, gr_j);
#endif
#endif
    kernel.dv = local.Vel - VelPred_j;
    kernel.rho_ij_inv = 2.0 / (local.Density + CellP[j].Density);
    /* both sides take the cell size from the cell volume, so every pair quantity built from them (face checks, transport speed caps) is the same seen from either cell */
    double Particle_Size_i = precomp.Particle_Size_i;
    double Particle_Size_j;
#ifdef HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE
    if(cooling_face_replay) {
        Particle_Size_j = (substep_geom->Face_Area_Norm > 0.0) ? substep_geom->Particle_Size_j : 0.0;
    } else
#endif
    {
#if (NUMDIMS == 3)
        Particle_Size_j = cbrt(P[j].Mass / CellP[j].Density) * All.cf_atime;
#elif (NUMDIMS == 2)
        Particle_Size_j = sqrt(P[j].Mass / CellP[j].Density) * All.cf_atime;
#else
        Particle_Size_j = (P[j].Mass / CellP[j].Density) * All.cf_atime;
#endif
    }

#ifdef HYDRO_SPH
    const bool substep_first_no_riemann = false;
    const bool skip_vsig_prep = false;
#else
#if defined(HYDRO_PAIR_SUBSTEP_CACHED_GEOM) && !defined(COSMIC_RAY_FLUID)
    /* Under explicit M1 RT without CR, neither rt_diffusion_explicit nor cached
     * substep_geom consumes Riemann_out or kernel.vsig; the Riemann solve on
     * sub-step 0 is only needed for inactive neighbors j that can receive wakeups. */
    const bool substep_first_no_riemann = (substep_mode == HYDRO_PAIR_SUBSTEP_FIRST)
                                          && (substep_vsig == nullptr)
                                          && (!TimeBinActive_arr || TimeBinActive_arr[P[j].TimeBin]);
#else
    const bool substep_first_no_riemann = false;
#endif
    const bool skip_vsig_prep = ((substep_mode == HYDRO_PAIR_SUBSTEP_LATER) && (substep_vsig != nullptr))
                                || substep_first_no_riemann;
#endif
    if(!skip_vsig_prep) {
        kernel.sound_j = CellP[j].effective_soundspeed();
        kernel.vsig = kernel.sound_i + kernel.sound_j;
    } else {
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
        kernel.sound_j = CellP[j].effective_soundspeed();
#else
        kernel.sound_j = 0;
#endif
        kernel.vsig = (substep_mode == HYDRO_PAIR_SUBSTEP_LATER && substep_vsig != nullptr) ? *substep_vsig : 0.0;
    }

#ifdef COSMIC_RAY_FLUID
    double CosmicRayPressure_j[N_CR_PARTICLE_BINS];
    const double cr_inv_vol_j = (CellP[j].Mass > 0 && CellP[j].Density > 0) ? (CellP[j].Density / CellP[j].Mass) : 0.0;
    for(k=0; k<N_CR_PARTICLE_BINS; k++) {
        double ecr_j = CellP[j].CosmicRayEnergyPred[k];
        CosmicRayPressure_j[k] = (ecr_j > 0) ? ((GAMMA_COSMICRAY(k) - 1.) * ecr_j * cr_inv_vol_j) : 0.0;
    }
#endif
    /* BPred_j declared unconditionally so nonideal_mhd can take it as a plain
       arg; zero-init when MAGNETIC is off (function body guards with MHD_NON_IDEAL
       which implies MAGNETIC, so the zero is never actually consumed). */
    Vec3<double> BPred_j = {};
    double PhiPred_j = 0;
#ifdef MAGNETIC
    if(!substep_first_no_riemann) {
        BPred_j = CellP[j].Bfield();
        NGB_SHEARBOX_BOUNDARY_BCORR_(local.Pos, P[j].Pos, BPred_j, -1);
#ifdef DIVBCLEANING_DEDNER
        PhiPred_j = CellP[j].PhiPred / P[j].Mass;
#endif
    }
#endif

    /* kernel evaluation at h_i (precomputed per row) and h_j (skipped when cooling face geometry is replayed) */
    if(!cooling_face_replay) {
        double hinv_j, hinv3_j, hinv4_j, u;
        if(kernel.r < kernel.h_i) {
            u = kernel.r * precomp.hinv_i;
            kernel_main(u, precomp.hinv3_i, precomp.hinv4_i, &kernel.wk_i, &kernel.dwk_i, 0);
        } else { kernel.wk_i = kernel.dwk_i = 0; }
        kernel_hinv(kernel.h_j, &hinv_j, &hinv3_j, &hinv4_j);
        if(kernel.r < kernel.h_j) {
            u = kernel.r * hinv_j;
            kernel_main(u, hinv3_j, hinv4_j, &kernel.wk_j, &kernel.dwk_j, 0);
        } else { kernel.wk_j = kernel.dwk_j = 0; }
        kernel.dwk_ij = 0.5 * (kernel.dwk_i + kernel.dwk_j);
    }

    /* Variables expected by sub-includes that are normally in the enclosing scope */
    double cnumcrit2 = ((double)CONDITION_NUMBER_DANGER)*((double)CONDITION_NUMBER_DANGER) - local.ConditionNumber * local.ConditionNumber;
    double fac_mu = 1.0 / All.cf_atime;
    double fac_vsic_fix = All.cf_hubble_a; /* needed by SPH viscosity limiter */
    /* fac_magnetic_pressure lifted out of #ifdef MAGNETIC so hydro_core functions
       can take it as a plain arg; value is 0 when MAGNETIC is off (unused there). */
    double fac_magnetic_pressure = 0;
    /* magfluxv / resistivity_heatflux lifted out of MAGNETIC+HYDRO_SPH so the
       hydro_core_sph function can take them as output args. Used only under
       that combination; zero-initialised otherwise. */
    Vec3<double> magfluxv = {};
    double resistivity_heatflux = 0;
#ifdef MAGNETIC
    fac_magnetic_pressure = 1.0 / All.cf_atime;
#if defined(HYDRO_SPH)
    kernel.mf_i = local.Mass * fac_magnetic_pressure / (local.Density * local.Density);
    kernel.mf_j = local.Mass * fac_magnetic_pressure;
#endif
#endif
    /* Entropic-energy-equation thresholds: declared unconditionally so the
       hydro_core_meshless function can take them as plain args. Values only
       active under HYDRO_MESHLESS_FINITE_MASS; harmless defaults otherwise. */
    double epsilon_entropic_eos_big = 0.5;
    double epsilon_entropic_eos_small = 1.e-3;
#ifdef HYDRO_MESHLESS_FINITE_MASS
#if defined(FORCE_ENTROPIC_EOS_BELOW)
    epsilon_entropic_eos_small = FORCE_ENTROPIC_EOS_BELOW;
#elif !defined(SELFGRAVITY_OFF)
    epsilon_entropic_eos_small = 1.e-2; epsilon_entropic_eos_big = 0.6;
#endif
#endif

#if defined(HYDRO_SPH)
#ifdef HYDRO_PRESSURE_SPH
    kernel.p_over_rho2_i = local.Pressure / (local.EgyWtRho*local.EgyWtRho);
#else
    kernel.p_over_rho2_i = local.Pressure / (local.Density*local.Density);
#endif
#endif

    /* MHD signal velocity: full fast magnetosonic wave speed computation */
    /* magneticspeed_i/j declared unconditionally so hydro_core_sph can take
       them as plain args; zero under !MAGNETIC (unused on that path). */
    double magneticspeed_i = 0, magneticspeed_j = 0;
#ifdef MAGNETIC
    if(!skip_vsig_prep) {
        kernel.b2_j = BPred_j.norm_sq();
        kernel.alfven2_j = kernel.b2_j * fac_magnetic_pressure / CellP[j].Density;
        kernel.alfven2_j = DMIN(kernel.alfven2_j, 1000. * kernel.sound_j*kernel.sound_j);
        double vcsa2_j = kernel.sound_j*kernel.sound_j + kernel.alfven2_j;
        double vcsa2_i = kernel.sound_i*kernel.sound_i + kernel.alfven2_i;
        double Bpro2_j = dot(BPred_j, kernel.dp) * rinv; Bpro2_j *= Bpro2_j;
        magneticspeed_j = sqrt(0.5 * (vcsa2_j + sqrt(DMAX((vcsa2_j*vcsa2_j -
                4 * kernel.sound_j*kernel.sound_j * Bpro2_j*fac_magnetic_pressure/CellP[j].Density), 0))));
        double Bpro2_i = dot(local.BPred, kernel.dp) * rinv; Bpro2_i *= Bpro2_i;
        magneticspeed_i = sqrt(0.5 * (vcsa2_i + sqrt(DMAX((vcsa2_i*vcsa2_i -
                4 * kernel.sound_i*kernel.sound_i * Bpro2_i*fac_magnetic_pressure/local.Density), 0))));
        kernel.vsig = magneticspeed_i + magneticspeed_j;
        Bpro2_i /= kernel.b2_i; Bpro2_j /= kernel.b2_j;
    } else {
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
        kernel.b2_j = BPred_j.norm_sq();
        kernel.alfven2_j = kernel.b2_j * fac_magnetic_pressure / CellP[j].Density;
        kernel.alfven2_j = DMIN(kernel.alfven2_j, 1000. * kernel.sound_j*kernel.sound_j);
#endif
    }
#endif

    /* relative velocity along separation vector + hubble correction */
    kernel.vdotr2 = dot(kernel.dp, kernel.dv);
#ifdef GENERAL_RELATIVITY
    { /* relativistic composition of the approach velocity */
        double vstar_i = dot(kernel.dp, local.Vel)*rinv, vstar_j = dot(kernel.dp, VelPred_j)*rinv;
        kernel.vdotr2 *= 1./(1. - vstar_i*vstar_j);
    }
#endif
    if(All.ComovingIntegrationOn) {kernel.vdotr2 += All.cf_hubble_a2 * r2;}
#ifdef GENERAL_RELATIVITY
    {
#if defined(HYDRO_MESHLESS_FINITE_VOLUME)
        double fac_appvel = 6;
#else
        double fac_appvel = 2;
#endif
        kernel.vsig += fac_appvel * fac_mu * fabs(kernel.vdotr2) * rinv;
        kernel.vsig /= (1. + 0.25*(kernel.sound_i + kernel.sound_j)*fabs(kernel.vdotr2)*rinv);
    }
#else
    if(kernel.vdotr2 < 0)
    {
#if defined(HYDRO_SPH) || defined(HYDRO_MESHLESS_FINITE_VOLUME)
        kernel.vsig -= 3 * fac_mu * kernel.vdotr2 * rinv;
#else
        kernel.vsig -= fac_mu * kernel.vdotr2 * rinv;
#endif
    }
#endif

#ifdef ENERGY_ENTROPY_SWITCH_IS_ACTIVE
    double KE = kernel.dv.norm_sq();
    if(KE > out.MaxKineticEnergyNgb) {out.MaxKineticEnergyNgb = KE;}
#endif
    /* mdot_estimated is set inside the MFM/MFV Riemann core when TURB_DIFF_METALS
       is enabled; declared unconditionally so turb-diffusion functions can take
       it as a plain argument (value is 0 when not set). */
    double mdot_estimated = 0;
    /* tensile_correction_factor: only non-trivial under Tillotson/elastic/ANEOS;
       declared unconditionally so the elastic function can take it as a plain arg. */
    double tensile_correction_factor = 0;
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)
    tensile_correction_factor = get_negative_pressure_tensilecorrfac(kernel.r, kernel.h_i, kernel.h_j);
#endif

    double V_i = precomp.V_i;
    double V_j = P[j].Mass / CellP[j].Density;
    double Face_Area_Norm = 0;
    Vec3<double> Face_Area_Vec = {};
    double face_vel_i = 0, face_vel_j = 0;
    double v_hll = 0;
    int kernel_mode = 0;
    Vec3<double> face_velocity_jump = {}; /* velocity jump between the reconstructed face states (meshless methods) */

    if(substep_mode == HYDRO_PAIR_SUBSTEP_LATER) {
#ifdef COSMIC_RAY_FLUID
        for(k = 0; k < N_CR_PARTICLE_BINS; k++) {
            Fluxes.CosmicRayPressure[k] = 0;
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
            Fluxes.CosmicRayAlfvenEnergy[k][0] = 0;
            Fluxes.CosmicRayAlfvenEnergy[k][1] = 0;
#endif
        }
#endif
    } else {
        memset(&Fluxes, 0, sizeof(struct Conserved_var_Riemann));
    }

#ifndef HYDRO_SPH
    struct Input_vec_Riemann Riemann_vec;
    struct Riemann_outputs Riemann_out;
    memset(&Riemann_vec, 0, sizeof(struct Input_vec_Riemann));
    memset(&Riemann_out, 0, sizeof(struct Riemann_outputs));
    double face_area_dot_vel = 0;
#endif

    /* ---- Core hydro solver (face reconstruction + Riemann) ---- */
#ifdef HYDRO_SPH
    hydro_core_sph_compute_pair(local, j, P, CellP, VelPred_j, BPred_j, PhiPred_j,
                                kernel, r2, V_j,
                                magneticspeed_i, magneticspeed_j,
                                fac_mu, fac_vsic_fix, tensile_correction_factor,
                                dt_hydrostep, magfluxv, resistivity_heatflux, Fluxes);
#else
    {
        const double *cr_pressure_j_ptr = nullptr;
#ifdef COSMIC_RAY_FLUID
        cr_pressure_j_ptr = CosmicRayPressure_j;
#endif
        Vec3<MyDouble> particle_vel_j_for_core = {};
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        particle_vel_j_for_core = ParticleVel_j;
#endif
        hydro_core_meshless_compute_pair<IsSubstep>(local, j, P, CellP, VelPred_j, particle_vel_j_for_core,
                                         BPred_j, PhiPred_j,
#ifdef GENERAL_RELATIVITY
                                         grj,
#endif
                                         kernel, rinv, r2, V_i, V_j,
                                         Particle_Size_i, Particle_Size_j, cnumcrit2,
                                         fac_magnetic_pressure, tensile_correction_factor,
                                         epsilon_entropic_eos_big, epsilon_entropic_eos_small,
                                         cr_pressure_j_ptr,
                                         Face_Area_Vec, Face_Area_Norm,
                                         face_vel_i, face_vel_j, face_area_dot_vel,
                                         mdot_estimated, face_velocity_jump, Riemann_vec, Riemann_out, Fluxes, out,
                                         substep_first_no_riemann ? HYDRO_PAIR_SUBSTEP_LATER : substep_mode,
                                         TimeBinActive_arr, NeedToWakeup_flag, WakeupDirty_view, P_write,
                                         cooling_face_replay ? substep_geom : nullptr);
    }
    if(substep_mode == HYDRO_PAIR_SUBSTEP_FIRST && substep_vsig) {*substep_vsig = kernel.vsig;}
    if(substep_mode == HYDRO_PAIR_SUBSTEP_FIRST && substep_geom) {
        if(Face_Area_Norm > 0) {
            substep_geom->Face_Area_Vec[0] = Face_Area_Vec[0];
            substep_geom->Face_Area_Vec[1] = Face_Area_Vec[1];
            substep_geom->Face_Area_Vec[2] = Face_Area_Vec[2];
#ifdef HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE
            substep_geom->Particle_Size_j  = Particle_Size_j;
#else
            substep_geom->half_dfvel       = 0.5 * fabs(face_vel_i - face_vel_j);
#if !defined(HYDRO_PAIR_SUBSTEP_GEOM_RT_ONLY) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES)
            substep_geom->vsig             = kernel.vsig;
            substep_geom->r                = kernel.r;
#endif
            substep_geom->Particle_Size_j  = Particle_Size_j;
#endif
            substep_geom->Face_Area_Norm   = Face_Area_Norm;
        }
    }
    if(substep_mode == HYDRO_PAIR_SUBSTEP_LATER && substep_vsig) {kernel.vsig = *substep_vsig;} /* S_M is not solved on later sub-steps: the
       cosmic-ray pair term's Face_DivVel_ForAdOps, its only use, is not kept from a sub-step */
#endif

#ifdef FREEZE_HYDRO
    memset(&Fluxes, 0, sizeof(struct Conserved_var_Riemann));
#endif

    /* SPH face setup (needs to come AFTER core solver for SPH mode) */
#ifdef HYDRO_SPH
    face_vel_i = dot(local.Vel, kernel.dp) / (kernel.r * All.cf_atime);
    face_vel_j = dot(VelPred_j, kernel.dp) / (kernel.r * All.cf_atime);
    Face_Area_Norm = local.Mass * P[j].Mass * fabs(kernel.dwk_i+kernel.dwk_j) / (local.Density * CellP[j].Density) * All.cf_atime*All.cf_atime;
    Face_Area_Vec = kernel.dp * (Face_Area_Norm / kernel.r);
#endif

    /* HLL diffusion setup: bhat, v_hll, B_dot_grad_weights.
       MUST come AFTER core solver because face_vel_i/j are computed there.
       bhat/bhat_mag are declared unconditionally so per-pair physics functions
       can take them as plain arguments without #ifdef MAGNETIC in the signature.
       On transport sub-steps, v_hll is unused and bhat is only read when
       CRFLUID_EVOLVE_SCATTERINGWAVES or shock injection model 1 is active. */
    Vec3<double> bhat = {};
    double bhat_mag = 0;
#ifdef MAGNETIC
#if defined(CRFLUID_EVOLVE_SCATTERINGWAVES) || (defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 1))
    {
        bhat = 0.5 * (local.BPred + BPred_j) * All.cf_a2inv;
        bhat_mag = bhat.norm_sq();
        if(bhat_mag>0) {bhat_mag=sqrt(bhat_mag); bhat /= bhat_mag;}
    }
    if constexpr (!IsSubstep) {
        if(substep_mode == HYDRO_PAIR_HYDRO_PASS) {
            v_hll = 0.5*fabs(face_vel_i-face_vel_j) + DMAX(magneticspeed_i,magneticspeed_j);
        }
    }
#else
    if constexpr (!IsSubstep) {
        if(substep_mode == HYDRO_PAIR_HYDRO_PASS) {
            bhat = 0.5 * (local.BPred + BPred_j) * All.cf_a2inv;
            bhat_mag = bhat.norm_sq();
            if(bhat_mag>0) {bhat_mag=sqrt(bhat_mag); bhat /= bhat_mag;}
            v_hll = 0.5*fabs(face_vel_i-face_vel_j) + DMAX(magneticspeed_i,magneticspeed_j);
        }
    }
#endif
#else
    if constexpr (!IsSubstep) {
        if(substep_mode == HYDRO_PAIR_HYDRO_PASS) {
            v_hll = 0.5*fabs(face_vel_i-face_vel_j) + DMAX(kernel.sound_i,kernel.sound_j);
        }
    }
#endif
#if defined(HYDRO_PAIR_SUBSTEP_CACHED_GEOM) && defined(CRFLUID_EVOLVE_SCATTERINGWAVES)
    if(substep_mode == HYDRO_PAIR_SUBSTEP_FIRST && substep_geom && Face_Area_Norm > 0) {
        substep_geom->A_dot_bhat = Face_Area_Vec[0] * bhat[0] + Face_Area_Vec[1] * bhat[1] + Face_Area_Vec[2] * bhat[2];
#ifdef MAGNETIC
        substep_geom->alfven_i = sqrt(kernel.alfven2_i);
        substep_geom->alfven_j = sqrt(kernel.alfven2_j);
#else
        substep_geom->alfven_i = 0.0;
        substep_geom->alfven_j = 0.0;
#endif
    }
#endif

    /* ---- Physics sub-modules (hydro pass only; compile-time DCE when IsSubstep == true) ---- */
    Vec3<double> bflux_from_nonideal_effects = {};
    if constexpr (!IsSubstep) {
    if(substep_mode == HYDRO_PAIR_HYDRO_PASS) {
    int in_impedance_scope = elastic_stress_tensor_force_compute_pair(local, P[j], CellP[j], VelPred_j, kernel, face_velocity_jump, rinv,
                                             Face_Area_Vec, Face_Area_Norm,
                                             tensile_correction_factor, dt_hydrostep, Fluxes);
#if defined(EOS_ELASTIC) && defined(EOS_TYPES_DEFAULTGAS_AND_SOLIDS)
    if(in_impedance_scope) {out.ElasticImpedanceNeighbour = 1;} /* a gas cell with a solid neighbour: its timestep is capped like a solid's (timestep.cc) */
#else
    (void)in_impedance_scope;
#endif
    /* nonideal_mhd_compute_pair handles classical non-ideal MHD only
       (Ohmic / Hall / ambipolar). Battery sources are now applied as
       cell-centered host source terms in hydro_toplevel.cc. */
    nonideal_mhd_compute_pair(local, P[j], CellP[j], BPred_j, kernel, rinv,
                              Face_Area_Vec, Face_Area_Norm, v_hll, bhat, bhat_mag,
                              dt_hydrostep, Fluxes, bflux_from_nonideal_effects);
    /* Per-pair physics sub-modules. Functions guard their bodies with the
       relevant #ifdef so callers invoke unconditionally (no-op when disabled). */
    double face_density_for_diffusion = 0;
#if defined(TURB_DIFFUSION) && !defined(HYDRO_SPH)
    /* the reconstructed face densities of the two sides, averaged: the same value from either side of the pair. the face states are comoving; the diffusion weight is physical, as in the SPH branch */
    face_density_for_diffusion = 0.5 * (Riemann_vec.L.rho + Riemann_vec.R.rho) * All.cf_a3inv;
#endif
#if defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
    /* 2-T plasma bit 2: capture the conduction-only contribution to Fluxes.p
       so the cooling step can route it to u_e (electron heat) instead of u_total.
       Pre/post difference avoids modifying conduction_compute_pair's signature. */
    const MyDouble Fluxes_p_pre_conduction_2T = Fluxes.p;
#endif
    conduction_compute_pair(local, P[j], CellP[j], kernel, rinv, Face_Area_Vec, Face_Area_Norm,
                            v_hll, bhat, bhat_mag, dt_hydrostep, Fluxes);
#if defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
    out.DtInternalEnergy_FromConduction += (Fluxes.p - Fluxes_p_pre_conduction_2T);
#endif
    viscosity_compute_pair(local, P[j], CellP[j], VelPred_j, kernel, rinv,
                           Face_Area_Vec, Face_Area_Norm, v_hll, bhat, bhat_mag,
                           dt_hydrostep, Fluxes);
    turb_diff_metals_compute_pair(local, P[j], CellP[j], kernel, rinv, Face_Area_Vec, Face_Area_Norm,
                                  face_density_for_diffusion, v_hll, dt_hydrostep, dt_hydrostep_i, mdot_estimated, out);
    chimes_turb_diff_ions_compute_pair(local, P[j], CellP[j], kernel, rinv, Face_Area_Vec, Face_Area_Norm,
                                       face_density_for_diffusion, v_hll, dt_hydrostep, dt_hydrostep_i, mdot_estimated, out);
    }
    }
    if(substep_mode != HYDRO_PAIR_SUBSTEP_WAKEUP_ONLY && (!cooling_face_replay || Face_Area_Norm > 0.0)) {
    {
        /* Riemann_out / face_area_dot_vel exist only under !HYDRO_SPH; local
           shims default to zero so the function signature stays the same. */
        double riemann_S_M_val = 0, face_area_dot_vel_val = 0;
#ifndef HYDRO_SPH
        riemann_S_M_val = Riemann_out.S_M;
        face_area_dot_vel_val = face_area_dot_vel;
#endif
        const double *cr_pressure_j_ptr = nullptr;
        const double *cr_inv_gamma_m1_ptr = nullptr;
#ifdef COSMIC_RAY_FLUID
        cr_pressure_j_ptr = CosmicRayPressure_j;
#ifdef CRFLUID_EVOLVE_SPECTRUM
        cr_inv_gamma_m1_ptr = precomp.cr_inv_gamma_m1;
#endif
#endif
        cosmic_ray_diffusion_compute_pair(local, j, P, CellP, VelPred_j, kernel,
                                          Face_Area_Vec, Face_Area_Norm, V_i, V_j,
                                          Particle_Size_i, Particle_Size_j,
                                          face_vel_i, face_vel_j,
                                          face_area_dot_vel_val, riemann_S_M_val,
                                          cr_pressure_j_ptr, bhat, dt_hydrostep, Fluxes, out,
                                          cr_inv_gamma_m1_ptr);
    }
    {
        const double *tau_c_i_ptr = nullptr;
#if defined(RT_SOLVER_EXPLICIT) && (N_RT_FREQ_BINS > 0) && (!defined(RT_EVOLVE_FLUX) || defined(RT_EVOLVE_INTENSITIES) || !defined(RT_ENHANCED_NUMERICAL_DIFFUSION))
        tau_c_i_ptr = precomp.tau_c_i;
#endif
        Vec3<MyDouble> particle_vel_j_for_rt = {};
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        particle_vel_j_for_rt = ParticleVel_j;
#endif
        rt_direct_ray_transport_compute_pair(local, P[j], CellP[j], VelPred_j, particle_vel_j_for_rt,
                                             Face_Area_Vec, Face_Area_Norm, V_i, V_j, Particle_Size_j,
                                             tau_c_i_ptr, dt_hydrostep, out);
#if !defined(CBE_INTEGRATOR_RADIATION)
        rt_diffusion_explicit_compute_pair(local, j, P, CellP, VelPred_j, particle_vel_j_for_rt,
                                           kernel, rinv, Face_Area_Vec, Face_Area_Norm,
                                           V_i, V_j, Particle_Size_i, Particle_Size_j,
                                           face_vel_i, face_vel_j, tau_c_i_ptr, dt_hydrostep, out);
#endif
    }
    }

    /* ---- Flux assignment to particle i (hydro pass only; compile-time DCE when IsSubstep == true) ---- */
    if constexpr (!IsSubstep) {
    if(substep_mode == HYDRO_PAIR_HYDRO_PASS) {
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    {
        double dmass_holder = Fluxes.rho * dt_hydrostep_i, dmass_limiter;
        if(dmass_holder > 0) {dmass_limiter = P[j].Mass;} else {dmass_limiter = local.Mass;}
        dmass_limiter *= 0.1;
        double mass_flux_accepted = Fluxes.rho; /* the part of this pair's mass flux this side actually transfers (to both cells) */
        if(fabs(dmass_holder) > dmass_limiter) {mass_flux_accepted *= dmass_limiter / fabs(dmass_holder); dmass_holder *= dmass_limiter / fabs(dmass_holder);}
        /* Timestep-conditional mass flux for machine-accurate conservation */
        double dt_hydrostep_j_loc = get_particle_timestep_in_physical(j, P);
        if(local.dt_hydrostep_i < dt_hydrostep_j_loc) {
            out.dMass += dmass_holder;
        } else if(local.dt_hydrostep_i == dt_hydrostep_j_loc) {
            out.dMass += 0.5 * dmass_holder; mass_flux_accepted *= 0.5;
        } else {mass_flux_accepted = 0;}
        out.DtMass += Fluxes.rho;
        /* mass dm moved from x_j to x_i changes the potential energy by -dm g.(x_i-x_j); the thermal energy of the cell
           that transfers it repays that, so the pair's total energy is conserved (normalised per unit mass in hydro_toplevel) */
        out.GravWorkTerm += kernel.dp * mass_flux_accepted;
#ifdef METALS
        if(Fluxes.rho > 0) { for(k=0;k<NUM_METAL_SPECIES;k++) {out.Dyield[k] += (P[j].Metallicity[k] - local.Metallicity[k]) * dmass_holder;} }
#endif
    }
#endif
    out.Acc += Fluxes.v;
    out.DtInternalEnergy += Fluxes.p;
#if defined(GENERAL_RELATIVITY) && !defined(FREEZE_HYDRO)
    {
        /* the volume variation from the Riemann problems: the drift predicts the density and kernel radius of GR cells with it, and the
           kick/predict use it for the volume that multiplies the conserved variables (with an ideal gas the inversion depends only on S/D
           and tau/D, so the volume leaves the kicked primitives unchanged) */
        double wt_face_sum = Face_Area_Norm * (-face_area_dot_vel + face_vel_i);
#ifdef HYDRO_MESHLESS_FINITE_MASS
        wt_face_sum = ((Riemann_out.P_M > 0) && !isnan(Riemann_out.P_M)) ? Face_Area_Norm * (-Riemann_out.S_M + face_vel_i) : 0; /* the face moves with the contact; none on a face without a valid solution */
#endif
        out.DtVolume += wt_face_sum;
    }
#endif
#ifdef MAGNETIC
#ifndef HYDRO_SPH
    out.Face_Area += Face_Area_Vec;
#endif
#ifndef FREEZE_HYDRO
    out.DtB += Fluxes.B;
    out.divB += Fluxes.B_normal_corrected;
#if defined(DIVBCLEANING_DEDNER) && defined(HYDRO_MESHLESS_FINITE_VOLUME)
    out.DtPhi += Fluxes.phi;
#endif
#ifdef HYDRO_SPH
    out.DtInternalEnergy += dot(magfluxv, local.Vel) / All.cf_atime;
    out.DtInternalEnergy += resistivity_heatflux;
#else
    {
        double wt_face_sum = Face_Area_Norm * (-face_area_dot_vel + face_vel_i);
        out.DtInternalEnergy += 0.5 * kernel.b2_i * All.cf_a2inv * All.cf_a2inv * wt_face_sum;
    }
#ifdef DIVBCLEANING_DEDNER
    for(k=0; k<3; k++) {
        out.DtB_PhiCorr[k] += Riemann_out.phi_normal_db * Face_Area_Vec[k];
        out.DtB[k] += Riemann_out.phi_normal_mean * Face_Area_Vec[k];
        out.DtInternalEnergy += Riemann_out.phi_normal_mean * Face_Area_Vec[k] * local.BPred[k] * All.cf_a2inv;
    }
#endif
#if defined(MHD_NON_IDEAL) || defined(MHD_BATTERY_MECHANISMS)
    out.DtInternalEnergy += dot(local.BPred, bflux_from_nonideal_effects) * All.cf_a2inv;
#endif
#endif
#endif
#endif
    }
    }
    if(substep_mode == HYDRO_PAIR_SUBSTEP_LATER || substep_first_no_riemann) {return;} /* signal speed and wake-ups are those of the first sub-step (active-active pairs never wake up) */

    /* Signal velocity for timestepping. This is an i-side accumulation and
     * MUST stay here, updated on every pair, ABOVE the j-side writes below.
     * It was once placed among them behind a gate that could skip them, which
     * left out.MaxSignalVel stuck at the kernel.sound_i seed.
     * With unequal wave speeds (sound speeds, or with MAGNETIC the fast
     * magnetosonic speeds along the pair) the fastest characteristic of the
     * pair is the larger one, so this signal uses 2 max(c_i,c_j) in place of
     * c_i + c_j (approach term unchanged). It sets the timestep, the wakeup
     * test and everything else read from MaxSignalVel (divergence-cleaning
     * and cosmic-ray transport speeds); kernel.vsig, used by the Riemann
     * solver and dissipation, is not changed. MFM with GALSF keeps its
     * contact-wave estimate as is. */
    double vsig_timestep = kernel.vsig;
#if !(defined(HYDRO_MESHLESS_FINITE_MASS) && defined(GALSF))
#ifdef MAGNETIC
    vsig_timestep += fabs(magneticspeed_i - magneticspeed_j);
#else
    vsig_timestep += fabs(kernel.sound_i - kernel.sound_j);
#endif
#endif
    if(vsig_timestep > out.MaxSignalVel) {out.MaxSignalVel = vsig_timestep;}

    /* ---- J-particle writes (Kokkos atomics for thread safety) ---- */
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    /* MFV mass conservation: machine-accurate two-sided mass exchange, using
       timestep-conditional logic to avoid double-counting when both i and j
       evaluate the same pair. Only the hydro pass moves mass: the transport
       sub-steps re-evaluate the same pairs for their transport fluxes. */
    if constexpr (!IsSubstep) {
    if(substep_mode == HYDRO_PAIR_HYDRO_PASS) {
        double dmass_holder = Fluxes.rho * dt_hydrostep_i, dmass_limiter;
        if(dmass_holder > 0) {dmass_limiter = P[j].Mass;} else {dmass_limiter = local.Mass;}
        dmass_limiter *= 0.1;
        if(fabs(dmass_holder) > dmass_limiter) {dmass_holder *= dmass_limiter / fabs(dmass_holder);}
        double dt_hydrostep_j_loc = get_particle_timestep_in_physical(j, P);
        if(local.dt_hydrostep_i < dt_hydrostep_j_loc) {
            /* i has shorter timestep: both sides get full flux */
            HYDRO_ATOMIC_ADD(&CellP[j].dMass, (MyDouble)(-dmass_holder));
        } else if(local.dt_hydrostep_i == dt_hydrostep_j_loc) {
            /* equal timesteps: each side applies half so the pair sums to full */
            HYDRO_ATOMIC_ADD(&CellP[j].dMass, (MyDouble)(-0.5 * dmass_holder));
        }
        /* if dt_i > dt_j: j will handle this pair when it's active */
    }
    }
#endif

    /* Wakeup check: if j is inactive and signal velocity exceeds threshold,
       flag it for wakeup. Uses Kokkos atomics for thread safety. */
    if(TimeBinActive_arr && !(TimeBinActive_arr[P[j].TimeBin]))
    {
        if(vsig_timestep > WAKEUP * CellP[j].MaxSignalVel) {
            int wakeup_val = wakeup_flag_from_timebin(local.TimeBin);
            struct particle_data *P_wakeup = (P_write != nullptr) ? P_write : P;
            HYDRO_ATOMIC_MAX(&P_wakeup[j].wakeup, wakeup_val);
            if(NeedToWakeup_flag) HYDRO_ATOMIC_STORE(NeedToWakeup_flag, 1);
            wakeup_sidecar_mark_device(WakeupDirty_view, j);
        }
    }

}


#ifdef HYDRO_PAIR_SUBSTEP_CACHED_GEOM
/* Narrow per-active input/output PODs for later transport sub-steps (s > 0)
 * replaying cached pair geometry. Every field read by cosmic_ray_diffusion and
 * rt_diffusion_explicit under HYDRO_PAIR_SUBSTEP_CACHED_GEOM is enumerated here
 * so omitted fields cannot compile. */
struct transport_substep_local {
#if defined(RT_SOLVER_EXPLICIT) && (defined(SHEARING_BOX) || !defined(RT_EVOLVE_FLUX))
    Vec3<MyDouble> Pos;
#endif
#ifdef RT_SOLVER_EXPLICIT
    Vec3<MyFloat> Vel;
#endif
    MyFloat Mass;
    double dt_hydrostep_i;
#if defined(RT_SOLVER_EXPLICIT) && !defined(RT_EVOLVE_FLUX)
    MyDouble Density;
    MyDouble Rad_Kappa[N_RT_FREQ_BINS];
    double tau_c_i[N_RT_FREQ_BINS];
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
    struct {
        Vec3<MyDouble> Rad_E_gamma_ET[N_RT_FREQ_BINS];
    } Gradients;
#endif
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(SINK_WIND_SPAWN)
    MyFloat ConditionNumber;
#endif
#ifdef RT_SOLVER_EXPLICIT
    MyDouble Rad_E_gamma[N_RT_FREQ_BINS];
    MyDouble RT_DiffusionCoeff[N_RT_FREQ_BINS];
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
    SymmetricTensor2<MyDouble> ET[N_RT_FREQ_BINS];
#endif
#ifdef RT_EVOLVE_FLUX
    Vec3<MyDouble> Rad_Flux[N_RT_FREQ_BINS];
#endif
#ifdef RT_INFRARED
    MyDouble Radiation_Temperature;
#endif
#endif
#ifdef COSMIC_RAY_FLUID
    double CosmicRayScalar[N_CR_PARTICLE_BINS];
    MyDouble CosmicRayDiffusionCoeff[N_CR_PARTICLE_BINS];
    Vec3<double> CosmicRayFluxPhys[N_CR_PARTICLE_BINS];
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
    MyDouble CosmicRayAlfvenEnergy[N_CR_PARTICLE_BINS][2];
#endif
#ifdef CRFLUID_EVOLVE_SPECTRUM
    double CR_inv_gamma_m1[N_CR_PARTICLE_BINS];
    MyDouble CR_number_to_energy_ratio[N_CR_PARTICLE_BINS];
#endif
#endif
};

/* transport_substep_out and transport_substep_cell_compact are defined in hydro_pair_types.h */

KOKKOS_INLINE_FUNCTION
double transport_substep_cell_dt_phys(int j, struct particle_data *P)
{
    return get_particle_timestep_in_physical(j, P);
}
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
KOKKOS_INLINE_FUNCTION
double transport_substep_cell_dt_phys(int j, struct transport_substep_cell_compact *P)
{
    return P[j].dt_phys;
}
#endif

/* Cached-geometry later transport sub-step pair evaluation: replays the frozen
 * face geometry and Riemann signal speed from sub-step 0 without recomputing
 * separation vectors, kernels, finite-volume faces, or Riemann/HLL setup. */
template <typename ParticleT = struct particle_data, typename CellT = struct gas_cell_data>
KOKKOS_INLINE_FUNCTION
void hydro_accumulate_neighbor_substep_cached(
    const struct transport_substep_local &local,
    struct transport_substep_out &out,
    int j, double V_i, double V_i_phys, double inv_V_i_phys,
    double inv_a3inv, double inv_atime, double Particle_Size_i,
    const struct transport_substep_pair_geom &geom,
    ParticleT *P, CellT *CellP)
{
    if(!(geom.Face_Area_Norm > 0.0)) {return;}
    if(!(P[j].Mass > 0 && CellP[j].Density > 0)) {return;}

    double dt_hydrostep = DMAX((double)local.dt_hydrostep_i, transport_substep_cell_dt_phys(j, P));
#ifdef TRANSPORT_SUBCYCLE
    dt_hydrostep *= All.Transport_Subcycle_dt_fraction;
#endif
    const double V_j = (double)P[j].Mass / (double)CellP[j].Density;
    const double inv_V_j = (double)CellP[j].Density / (double)P[j].Mass;
    const double L_min = DMIN(Particle_Size_i, geom.Particle_Size_j);
    const Vec3<double> Face_Area_Vec = {{geom.Face_Area_Vec[0], geom.Face_Area_Vec[1], geom.Face_Area_Vec[2]}};

    struct transport_pair_reciprocals pre;
    pre.V_i_phys = V_i_phys;
    pre.V_j_phys = V_j * inv_a3inv;
    pre.inv_V_i_phys = inv_V_i_phys;
    pre.inv_V_j_phys = All.cf_a3inv * inv_V_j;
    pre.inv_dt = (dt_hydrostep > 0.0) ? (1.0 / dt_hydrostep) : 0.0;
    pre.L_min = L_min;
    pre.inv_L_min = (L_min > 0.0) ? (1.0 / L_min) : 0.0;
    pre.inv_atime = inv_atime;
#ifdef COSMIC_RAY_FLUID
    pre.cr_inv_vol_j_phys = (CellP[j].Mass == P[j].Mass)
                            ? pre.inv_V_j_phys
                            : ((CellP[j].Mass > 0 && CellP[j].Density > 0)
                               ? (All.cf_a3inv * (double)CellP[j].Density / (double)CellP[j].Mass)
                               : 0.0);
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
    pre.A_dot_bhat = geom.A_dot_bhat;
    pre.alfven_i = geom.alfven_i;
    pre.alfven_j = geom.alfven_j;
#endif
#endif

#ifdef COSMIC_RAY_FLUID
    {
        const Vec3<MyDouble> zero_vel = {};
        const Vec3<double> zero_bhat = {};
#ifdef CRFLUID_EVOLVE_SPECTRUM
        const double *cr_inv_gamma_m1 = local.CR_inv_gamma_m1;
#else
        const double *cr_inv_gamma_m1 = nullptr;
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
        const double geom_r = 0.0, geom_vsig = 0.0;
#else
        const double geom_r = geom.r, geom_vsig = geom.vsig;
#endif
        cosmic_ray_diffusion_compute_pair_impl<true>(
            local, j, P, CellP, zero_vel,
            geom_r, geom_vsig, 0.0, 0.0, 0.0,
            Face_Area_Vec, geom.Face_Area_Norm, V_i, V_j,
            Particle_Size_i, geom.Particle_Size_j,
            geom.half_dfvel, 0.0, 0.0, 0.0,
            nullptr, zero_bhat, dt_hydrostep, nullptr, out,
            cr_inv_gamma_m1, &pre);
    }
#endif
#ifdef RT_SOLVER_EXPLICIT
    {
        Vec3<MyDouble> VelPred_j = CellP[j].VelPred;
#ifdef SHEARING_BOX
        NGB_SHEARBOX_BOUNDARY_VELCORR_(local.Pos, P[j].Pos, VelPred_j, -1);
#endif
        const Vec3<MyDouble> zero_pvel = {};
#if !defined(RT_EVOLVE_FLUX)
        struct kernel_hydra k_fld = {};
        k_fld.dp = local.Pos - P[j].Pos;
        nearest_xyz(k_fld.dp);
        const double r2_fld = k_fld.dp.norm_sq();
        if(!(r2_fld > 0.0)) {return;}
        k_fld.r = sqrt(r2_fld);
        const double rinv_fld = 1.0 / k_fld.r;
        rt_diffusion_explicit_compute_pair_impl(
            local, j, P, CellP, VelPred_j, zero_pvel,
            &k_fld, rinv_fld, Face_Area_Vec, geom.Face_Area_Norm,
            V_i, V_j, Particle_Size_i, geom.Particle_Size_j,
            geom.half_dfvel, local.tau_c_i, dt_hydrostep, out, &pre);
#else
        rt_diffusion_explicit_compute_pair_impl(
            local, j, P, CellP, VelPred_j, zero_pvel,
            nullptr, 0.0, Face_Area_Vec, geom.Face_Area_Norm,
            V_i, V_j, Particle_Size_i, geom.Particle_Size_j,
            geom.half_dfvel, nullptr, dt_hydrostep, out, &pre);
#endif
    }
#endif
    (void)local; (void)out; (void)V_i; (void)Particle_Size_i; (void)dt_hydrostep; (void)V_j; (void)Face_Area_Vec; (void)pre;
}
#endif /* HYDRO_PAIR_SUBSTEP_CACHED_GEOM */

#endif /* HYDRO_FUNCTIONS_H */
