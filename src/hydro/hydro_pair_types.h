/* hydro_pair_types.h -- shared helpers for per-pair hydro physics sub-modules.
 *
 * Provides:
 *   - HLL_DIFFUSION_COMPROMISE_FACTOR / HLL_DIFFUSION_OVERSHOOT_FACTOR macros
 *   - hll_correction_fn(): pure function replacing the old HLL_correction macro
 *
 * These were previously defined inline inside hydro_functions.h / hydro_evaluate.h
 * (and relied on captured locals), which blocked the per-module physics fragments
 * from being extracted into standalone KOKKOS_INLINE_FUNCTIONs. Centralising them
 * here lets conduction/viscosity/CR-diffusion/RT-explicit/turb-diffusion functions
 * take all their inputs as explicit arguments.
 *
 * Requires allvars.h / kernel.h / hydro_structs.h already included.
 */

#ifndef HYDRO_PAIR_TYPES_H
#define HYDRO_PAIR_TYPES_H

#include <type_traits>

/* Canonical default for RT_ENHANCED_NUMERICAL_DIFFUSION (previously defaulted
 * in rt_diffusion_explicit_functions.h) so transport sub-step predicates
 * cannot disagree across translation units. */
#ifndef RT_ENHANCED_NUMERICAL_DIFFUSION
#define RT_ENHANCED_NUMERICAL_DIFFUSION
#endif

/* What one call of the hydro pair function (hydro_accumulate_neighbor) computes:
   the full hydro pass, or the first / a later transport sub-step (TRANSPORT_SUBCYCLE). */
#define HYDRO_PAIR_HYDRO_PASS             0
#define HYDRO_PAIR_SUBSTEP_FIRST          1
#define HYDRO_PAIR_SUBSTEP_LATER          2
#define HYDRO_PAIR_SUBSTEP_WAKEUP_ONLY    3
#define HYDRO_PAIR_SUBSTEP_COOLING_REPLAY 4
/* Later sub-steps may skip the reconstruction and Riemann solve only where nothing they
   feed into the transport fluxes changes between sub-steps: not with MFV (each sub-step's
   mass flux carries cosmic rays across the face), not with cooling inside the sub-steps
   (it changes the pressure and sound speed), not in GR. Elsewhere every sub-step is a
   first sub-step. With MFM+GALSF the solve sets the pair signal speed, which the first
   sub-step then keeps for the later ones. */
#if defined(HYDRO_MESHLESS_FINITE_MASS) && !defined(GENERAL_RELATIVITY) && !(defined(TRANSPORT_SUBCYCLE_COOLING) && defined(COOLING))
#define HYDRO_PAIR_SUBSTEP_REUSES_RIEMANN
#endif

#if defined(TRANSPORT_SUBCYCLE) && (defined(RADTRANSFER) || defined(COSMIC_RAY_FLUID)) \
    && !defined(CBE_INTEGRATOR_ON_GAS_MESH) && !defined(CBE_INTEGRATOR_RAD_OWN_MESH) \
    && !defined(CHIMES) && !defined(COOL_GRACKLE)
#define TRANSPORT_SUBSTEP_KICK_INPLACE_GPU 1
#endif

/* Later transport sub-steps can replay cached pair geometry (written on sub-step 0)
 * when every enabled transport consumer reads only those cached pair scalars plus
 * current per-cell transport fields (or, for !RT_EVOLVE_FLUX diffusion, canonical
 * wrapped dp/r computed directly from P[j].Pos). */
#if defined(TRANSPORT_SUBCYCLE) && defined(HYDRO_PAIR_SUBSTEP_REUSES_RIEMANN) && \
    !defined(CBE_INTEGRATOR_RADIATION) && \
    !(defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 1)) && \
    !defined(RT_EVOLVE_INTENSITIES) && \
    (!defined(RT_SOLVER_EXPLICIT) || (defined(RT_EVOLVE_ENERGY) && !defined(RT_M1_SECONDORDER) && (!defined(RT_EVOLVE_FLUX) || defined(RT_ENHANCED_NUMERICAL_DIFFUSION))))
#define HYDRO_PAIR_SUBSTEP_CACHED_GEOM
#endif

/* Under TRANSPORT_SUBCYCLE_COOLING + MFM (where post-cooling Pressure/SoundSpeed require
 * re-running the Riemann solve on every sub-step), mesh positions, masses, densities,
 * NV_T, and VelPred are still frozen across all sub-steps: cache the 64-byte finite-volume
 * face geometry on sub-step 0 and replay it on s > 0 (0-ULP exact, skipping kernel_main,
 * cbrt(V_j), CellP[j].NV_T loads, compute_finitevol_faces, and zero-area/out-of-radius pairs). */
#if defined(TRANSPORT_SUBCYCLE) && defined(TRANSPORT_SUBCYCLE_COOLING) && defined(COOLING) && \
    defined(HYDRO_MESHLESS_FINITE_MASS) && !defined(GENERAL_RELATIVITY) && \
    !defined(CBE_INTEGRATOR_RADIATION) && !defined(HYDRO_FACE_VOLUME_RECONSTRUCTION_CORRECTION)
#define HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE 1
#endif

#if defined(HYDRO_PAIR_SUBSTEP_CACHED_GEOM) && defined(HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE)
static_assert(false, "HYDRO_PAIR_SUBSTEP_CACHED_GEOM and HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE must be mutually exclusive");
#endif

/* Compact POD caching frozen pair geometry from transport sub-step 0
 * for the prefix of CSR pairs that execute on later sub-steps (s > 0).
 * Without COSMIC_RAY_FLUID, r and vsig are never read by the cached RT evaluator,
 * so the struct shrinks from 64 B -> 48 B (25% less HBM footprint & pair bandwidth).
 * Under CRFLUID_EVOLVE_SCATTERINGWAVES, vsig/r are unused and replaced by A_dot_bhat
 * + capped Alfven speeds (72 B).
 * Under HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE, caches Face_Area_Vec, Face_Area_Norm
 * (<0 early-skip sentinel, 0 zero-face sentinel, >0 valid face), and Particle_Size_j
 * (48 B; face_vel_i/j are recomputed from live VelPred to stay exact if radiation
 * cooling modifies velocities). */
#if !defined(COSMIC_RAY_FLUID) && !defined(HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE)
#define HYDRO_PAIR_SUBSTEP_GEOM_RT_ONLY 1
#endif
struct transport_substep_pair_geom {
    double Face_Area_Vec[3];
    double Face_Area_Norm;   /* 0.0 (or <0.0 cooling early-skip) sentinel */
#ifdef HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE
    double Particle_Size_j;
    double pad_;             /* 48-byte alignment */
#else
    double half_dfvel;       /* 0.5 * fabs(face_vel_i - face_vel_j) */
#if defined(CRFLUID_EVOLVE_SCATTERINGWAVES)
    double A_dot_bhat;       /* Face_Area_Vec . bhat from sub-step 0 */
    double alfven_i;         /* sqrt(kernel.alfven2_i) (capped) from sub-step 0 */
    double alfven_j;         /* sqrt(kernel.alfven2_j) (capped) from sub-step 0 */
#elif !defined(HYDRO_PAIR_SUBSTEP_GEOM_RT_ONLY)
    double vsig;             /* kernel.vsig from sub-step 0 Riemann solve */
    double r;                /* kernel.r */
#endif
    double Particle_Size_j;  /* cell size of neighbor j */
#endif
};
#ifdef HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE
static_assert(sizeof(struct transport_substep_pair_geom) == 48,
              "Cooling-substep transport_substep_pair_geom must be 48 bytes");
#elif defined(HYDRO_PAIR_SUBSTEP_GEOM_RT_ONLY)
static_assert(sizeof(struct transport_substep_pair_geom) == 48,
              "RT-only transport_substep_pair_geom must be 48 bytes");
#elif defined(CRFLUID_EVOLVE_SCATTERINGWAVES)
static_assert(sizeof(struct transport_substep_pair_geom) == 72,
              "Scattering-wave transport_substep_pair_geom must be 72 bytes");
#else
static_assert(sizeof(struct transport_substep_pair_geom) == 64,
              "transport_substep_pair_geom must be 64 bytes");
#endif
static_assert(std::is_trivially_copyable<struct transport_substep_pair_geom>::value,
              "transport_substep_pair_geom must be trivially copyable");
static_assert(std::is_standard_layout<struct transport_substep_pair_geom>::value,
              "transport_substep_pair_geom must be standard layout");

/* The radiation gradients a slope limiter acts on (FLD/OTVET energy, second-order M1);
 * the cosmic-ray pressure gradient and first-order M1 energy gradient are not limited.
 * Canonical definition here so gradient_functions.h, gradients_loop.{h,cc}, density_gpu.cc,
 * and transport_subcycle.cc all agree. */
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0) && (!defined(RT_EVOLVE_FLUX) || defined(RT_M1_SECONDORDER))
#define GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
#endif

/* Direct fused Kokkos kernel + cached 24-byte pair weight vector (plus 1-byte
 * pair mask & MyFloat MaxDistance under GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED)
 * for the transported-fields-only gradient refresh across MFM/MFV CR, first-order
 * M1 RT, FLD, and OTVET builds. */
#if defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS) && \
    !(defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX))
#define TRANSPORT_GRADIENTS_DIRECT_FASTPATH
#endif

/* Fuse rt_update_kappas_for_cell() directly into transport_gradients_evaluate_gpu()
 * whenever every opacity branch is device-callable (eliminates a full-array host C2C
 * sweep on every RADTRANSFER transport sub-step). */
#if defined(TRANSPORT_GRADIENTS_DIRECT_FASTPATH) && defined(RADTRANSFER) && \
    !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) && !defined(COOL_GRACKLE) && !defined(CHIMES) && \
    !(defined(RT_INFRARED) && defined(COOLING) && !defined(RT_CHEM_PHOTOION))
#define TRANSPORT_GRADIENTS_FUSE_RT_KAPPAS_GPU 1
#endif

/* Frozen 24-byte pair gradient weight vector (-wk_for_grad * dp) cached on
 * sub-step 0 for the prefix of CSR pairs active on later sub-steps (s > 0).
 * Zero vector {0,0,0} is the sentinel for skipped / out-of-kernel (r >= h_i) pairs. */
struct transport_grad_pair_weight {
    double w[3];
};
static_assert(sizeof(struct transport_grad_pair_weight) == 24,
              "transport_grad_pair_weight must be 24 bytes");
static_assert(std::is_trivially_copyable<struct transport_grad_pair_weight>::value,
              "transport_grad_pair_weight must be trivially copyable");
static_assert(std::is_standard_layout<struct transport_grad_pair_weight>::value,
              "transport_grad_pair_weight must be standard layout");

/* Per-active row invariants precomputed once per active particle rather than
 * recomputed for every neighbor j in hydro_accumulate_neighbor. */
struct hydro_row_precomp {
    double V_i;
    double Particle_Size_i;
    double hinv_i;
    double hinv3_i;
    double hinv4_i;
#if defined(RT_SOLVER_EXPLICIT) && (N_RT_FREQ_BINS > 0) && (!defined(RT_EVOLVE_FLUX) || defined(RT_EVOLVE_INTENSITIES) || !defined(RT_ENHANCED_NUMERICAL_DIFFUSION))
    double tau_c_i[N_RT_FREQ_BINS];
#endif
#if defined(COSMIC_RAY_FLUID) && defined(CRFLUID_EVOLVE_SPECTRUM)
    double cr_inv_gamma_m1[N_CR_PARTICLE_BINS];
#endif
};

/* Stack-only pair reciprocals precomputed once per neighbor pair on the cached
 * transport sub-step path so CR and RT pair kernels share them without
 * repeating FP64 divisions. */
struct transport_pair_reciprocals {
    double V_i_phys;
    double V_j_phys;
    double inv_V_i_phys;
    double inv_V_j_phys;
    double inv_dt;
    double L_min;
    double inv_L_min;
    double inv_atime;
#ifdef COSMIC_RAY_FLUID
    double cr_inv_vol_j_phys;
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
    double A_dot_bhat;
    double alfven_i;
    double alfven_j;
#endif
#endif
};

/* With per-cell transport sub-step levels the rows of the sub-steps' shared list are sorted by how often each cell
   updates: the rows from row_end[c-1] (0 for c = 0) up to row_end[c] update once every 2^c sub-steps, each update
   covering min(2^c, sub_steps_left) sub-steps of the cell's own step. n_classes = 0: every row updates on every sub-step. */
#define TRANSPORT_LEVEL_MAX_CLASSES 31
struct transport_level_rows {int n_classes; int sub_steps_left; int row_end[TRANSPORT_LEVEL_MAX_CLASSES];};
KOKKOS_INLINE_FUNCTION int transport_level_span_of_row(const struct transport_level_rows &rows, int aa)
{
    if(rows.n_classes <= 0) {return 1;}
    int c = 0; while(c < rows.n_classes - 1 && aa >= rows.row_end[c]) {c++;}
    const int stride = 1 << c;
    return (stride < rows.sub_steps_left) ? stride : rows.sub_steps_left;
}

#ifndef HLL_DIFFUSION_COMPROMISE_FACTOR
#ifdef MAGNETIC
#define HLL_DIFFUSION_COMPROMISE_FACTOR 1.1
#else
#define HLL_DIFFUSION_COMPROMISE_FACTOR 1.5
#endif
#endif

#ifndef HLL_DIFFUSION_OVERSHOOT_FACTOR
#if !defined(MAGNETIC) || defined(GALSF) || defined(COOLING) || defined(SINK_PARTICLES)
#define HLL_DIFFUSION_OVERSHOOT_FACTOR  0.005
#else
#define HLL_DIFFUSION_OVERSHOOT_FACTOR  1.0
#endif
#endif

KOKKOS_INLINE_FUNCTION
double hll_correction_fn(double ui, double uj, double wt, double kappa,
                         double v_hll, double Face_Area_Norm, double r, double cf_atime)
{
    double k_hll = v_hll * wt * r * cf_atime / fabs(kappa);
    k_hll = (0.2 + k_hll) / (0.2 + k_hll + k_hll * k_hll);
    return -1.0 * k_hll * Face_Area_Norm * v_hll * (ui - uj);
}

/* ownership of a pair exchange (METALS_EXACT_PAIRWISE_EXCHANGE): the endpoint in the lower time bin (always active when the other is)
   applies it to both cells; in equal bins each side applies half; otherwise the other side does it */
#define PAIR_EXCHANGE_I_OWNS(bin_i, bin_j) ((bin_i) < (bin_j))
#define PAIR_EXCHANGE_SPLIT(bin_i, bin_j)  ((bin_i) == (bin_j))

#ifdef HYDRO_PAIR_SUBSTEP_CACHED_GEOM
struct transport_substep_out {
#if defined(RT_SOLVER_EXPLICIT)
#if defined(RT_EVOLVE_ENERGY)
    MyFloat Dt_Rad_E_gamma[N_RT_FREQ_BINS];
#endif
#if defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
    Vec3<MyFloat> Dt_Rad_Flux[N_RT_FREQ_BINS];
#endif
#if defined(RT_INFRARED)
    MyFloat Dt_Rad_E_gamma_T_weighted_IR;
#endif
#endif
#ifdef COSMIC_RAY_FLUID
    MyDouble DtCosmicRayEnergy[N_CR_PARTICLE_BINS];
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
    MyDouble DtCosmicRayAlfvenEnergy[N_CR_PARTICLE_BINS][2];
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
    MyDouble DtCosmicRay_Number_in_Bin[N_CR_PARTICLE_BINS];
#endif
#endif
#if !defined(RT_SOLVER_EXPLICIT) && !defined(COSMIC_RAY_FLUID)
    int _unused_pad;
#endif
};

#if defined(TRANSPORT_SUBCYCLE) && defined(HYDRO_PAIR_SUBSTEP_CACHED_GEOM) && defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(COSMIC_RAY_FLUID) && !defined(CBE_INTEGRATOR_RADIATION)
#define TRANSPORT_SUBSTEP_COMPACT_HBM
/* Compact device-resident cell snapshot (~312 B/cell vs ~3,336 B/cell for P+CellP)
 * holding every per-cell field read by hydro_substep_cached_kernel on later sub-steps.
 * Reuses rt_diffusion_explicit_compute_pair_impl verbatim via template parameters,
 * eliminating per-substep XNACK host<->GPU paging of full CellP on discrete GPUs. */
struct transport_substep_cell_compact {
    MyDouble Mass;
    MyDouble Density;
    double dt_phys;
    Vec3<MyDouble> VelPred;
#ifdef SHEARING_BOX
    Vec3<MyDouble> Pos;
#endif
#ifdef SINK_WIND_SPAWN
    MyIDType ID;
    MyDouble ConditionNumber; /* already sign-flipped when FlagForConstrainedGradients == 0 */
#endif
    MyDouble Rad_E_gamma_Pred[N_RT_FREQ_BINS];
    Vec3<MyDouble> Rad_Flux_Pred[N_RT_FREQ_BINS];
    MyDouble Rad_Kappa[N_RT_FREQ_BINS];
#ifdef RT_FLUXLIMITER
    MyFloat Rad_Flux_Limiter[N_RT_FREQ_BINS];
#endif
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
    SymmetricTensor2<MyDouble> ET[N_RT_FREQ_BINS];
#endif
#ifdef RT_INFRARED
    MyDouble Radiation_Temperature;
#endif
    KOKKOS_INLINE_FUNCTION double flux_limiter(int k_freq) const {
#ifdef RT_FLUXLIMITER
        return Rad_Flux_Limiter[k_freq];
#else
        (void)k_freq;
        return 1.0;
#endif
    }
};

#if !defined(KERNEL_CRK_FACES) && !defined(EOS_ELASTIC) && !defined(HYDRO_REGULAR_GRID)
#define TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
/* Substep-0-only geometry companion (~96 B/cell): active only for sub-step 0 and
 * retained in the idle device HBM pool across non-decomp steps up to the 1024 MiB
 * combined pool cap (freed on domain decomposition, full gravity tree builds,
 * transport-acquire trim, or teardown). Supplies the exact inputs needed by
 * compute_finitevol_faces() and inactive-neighbor wakeup detection without
 * reading full 3.4 KB CellP over XNACK or bloating transport_substep_cell_compact. */
struct transport_substep_cell_geom {
    Vec3<MyDouble> Pos;
    MyDouble KernelRadius;
    SymmetricTensor2<MyDouble> NV_T;
    MyDouble ConditionNumber;
#ifdef GALSF_SUBGRID_WINDS
    MyFloat DelayTime;
#endif
#ifdef HYDRO_MULTIFLUID
    unsigned char FluidType;
#endif
    signed char TimeBin;
};

#if !defined(TRANSPORT_SUBCYCLE_COOLING) && \
    !defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS) && \
    !defined(GENERAL_RELATIVITY) && \
    !defined(HYDRO_MESHLESS_FINITE_VOLUME) && \
    !defined(HYDRO_SPH) && \
    !defined(EOS_ANEOS) && \
    !defined(EOS_TILLOTSON) && \
    !defined(EOS_HELMHOLTZ) && \
    !defined(MHD_MODIFIED_GRADIENT) && \
    !defined(KERNEL_CRK_FACES) && \
    !defined(COSMIC_RAY_FLUID) && \
    !defined(CBE_INTEGRATOR_RADIATION) && \
    !defined(SHEARING_BOX) && \
    !defined(TURB_DIFF_DYNAMIC)
#define TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE 1

/* SSOT POD payloads & KOKKOS_INLINE_FUNCTION pack/unpack for two-tier compact ghost restore
 * (shared verbatim between host transport_subcycle.cc and GPU-direct density_gpu.cc). */
struct transport_restore_tier1_payload {
    decltype(particle_data::Pos) Pos;
    decltype(particle_data::Mass) Mass;
    decltype(particle_data::KernelRadius) KernelRadius;
    decltype(particle_data::dt_step) dt_step;
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    decltype(particle_data::TimestepDilationFactor) TimestepDilationFactor;
#endif
#ifdef SINK_WIND_SPAWN
    decltype(particle_data::ID) ID;
#endif
    decltype(gas_cell_data::Density) Density;
    decltype(gas_cell_data::VelPred) VelPred;
    decltype(gas_cell_data::NV_T) NV_T;
    decltype(gas_cell_data::ConditionNumber) ConditionNumber;
#ifdef MHD_NON_IDEAL
    decltype(gas_cell_data::Eta_MHD_OhmicResistivity_Coeff) Eta_MHD_OhmicResistivity_Coeff;
    decltype(gas_cell_data::Eta_MHD_HallEffect_Coeff) Eta_MHD_HallEffect_Coeff;
    decltype(gas_cell_data::Eta_MHD_AmbiPolarDiffusion_Coeff) Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    decltype(gas_cell_data::NonIdealMHDFluxPred) NonIdealMHDFluxPred;
#endif
    decltype(gas_cell_data::Rad_E_gamma_Pred) Rad_E_gamma_Pred;
    decltype(gas_cell_data::Rad_Flux_Pred) Rad_Flux_Pred;
    decltype(gas_cell_data::Rad_Kappa) Rad_Kappa;
#ifdef RT_FLUXLIMITER
    decltype(gas_cell_data::Rad_Flux_Limiter) Rad_Flux_Limiter;
#endif
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
    decltype(gas_cell_data::ET) ET;
#endif
#ifdef RT_INFRARED
    decltype(gas_cell_data::Radiation_Temperature) Radiation_Temperature;
#endif
#ifdef GALSF_SUBGRID_WINDS
    decltype(gas_cell_data::DelayTime) DelayTime;
#endif
    decltype(particle_data::Type) Type;
#ifdef MHD_CONSTRAINED_GRADIENT
    decltype(gas_cell_data::FlagForConstrainedGradients) FlagForConstrainedGradients;
#endif
    decltype(particle_data::TimeBin) TimeBin;
#ifdef HYDRO_MULTIFLUID
    decltype(particle_data::FluidType) FluidType;
#endif
};

static KOKKOS_INLINE_FUNCTION void transport_restore_tier1_pack_one(
    const struct particle_data *P_arr, const struct gas_cell_data *C_arr,
    int n_gas, int index, struct transport_restore_tier1_payload &dst)
{
    memset(&dst, 0, sizeof(dst));
    const struct particle_data &p = P_arr[index];
    dst.Type         = p.Type;
    dst.Mass         = p.Mass;
    dst.TimeBin      = p.TimeBin;
    dst.Pos          = p.Pos;
    dst.KernelRadius = p.KernelRadius;
    dst.dt_step      = p.dt_step;
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    dst.TimestepDilationFactor = p.TimestepDilationFactor;
#endif
#ifdef SINK_WIND_SPAWN
    dst.ID = p.ID;
#endif
#ifdef HYDRO_MULTIFLUID
    dst.FluidType = p.FluidType;
#endif
    if(p.Type != 0 || index >= n_gas) {return;}
    const struct gas_cell_data &c = C_arr[index];
    dst.Density         = c.Density;
    dst.VelPred         = c.VelPred;
    dst.NV_T            = c.NV_T;
    dst.ConditionNumber = c.ConditionNumber;
#ifdef MHD_NON_IDEAL
    dst.Eta_MHD_OhmicResistivity_Coeff = c.Eta_MHD_OhmicResistivity_Coeff;
    dst.Eta_MHD_HallEffect_Coeff = c.Eta_MHD_HallEffect_Coeff;
    dst.Eta_MHD_AmbiPolarDiffusion_Coeff = c.Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    dst.NonIdealMHDFluxPred = c.NonIdealMHDFluxPred;
#endif
#ifdef MHD_CONSTRAINED_GRADIENT
    dst.FlagForConstrainedGradients = c.FlagForConstrainedGradients;
#endif
#ifdef GALSF_SUBGRID_WINDS
    dst.DelayTime = c.DelayTime;
#endif
    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
        dst.Rad_E_gamma_Pred[kf] = c.Rad_E_gamma_Pred[kf];
        dst.Rad_Flux_Pred[kf]    = c.Rad_Flux_Pred[kf];
        dst.Rad_Kappa[kf]        = c.Rad_Kappa[kf];
#ifdef RT_FLUXLIMITER
        dst.Rad_Flux_Limiter[kf] = c.Rad_Flux_Limiter[kf];
#endif
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        dst.ET[kf]               = c.ET[kf];
#endif
    }
#ifdef RT_INFRARED
    dst.Radiation_Temperature = c.Radiation_Temperature;
#endif
}

static KOKKOS_INLINE_FUNCTION void transport_restore_tier1_unpack_one(
    struct particle_data *P_arr, struct gas_cell_data *C_arr,
    integertime ti_current, int index, const struct transport_restore_tier1_payload &src)
{
    struct particle_data &p = P_arr[index];
    p.Type         = src.Type;
    p.Mass         = src.Mass;
    p.TimeBin      = src.TimeBin;
    p.Pos          = src.Pos;
    p.KernelRadius = src.KernelRadius;
    p.dt_step      = src.dt_step;
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    p.TimestepDilationFactor = src.TimestepDilationFactor;
#endif
#ifdef SINK_WIND_SPAWN
    p.ID = src.ID;
#endif
#ifdef HYDRO_MULTIFLUID
    p.FluidType = src.FluidType;
#endif
    p.Ti_current = ti_current;
    if(p.Type != 0) {return;}
    struct gas_cell_data &c = C_arr[index];
    c.Density         = src.Density;
    c.VelPred         = src.VelPred;
    c.NV_T            = src.NV_T;
    c.ConditionNumber = src.ConditionNumber;
#ifdef MHD_NON_IDEAL
    c.Eta_MHD_OhmicResistivity_Coeff = src.Eta_MHD_OhmicResistivity_Coeff;
    c.Eta_MHD_HallEffect_Coeff = src.Eta_MHD_HallEffect_Coeff;
    c.Eta_MHD_AmbiPolarDiffusion_Coeff = src.Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    c.NonIdealMHDFluxPred = src.NonIdealMHDFluxPred;
#endif
#ifdef MHD_CONSTRAINED_GRADIENT
    c.FlagForConstrainedGradients = src.FlagForConstrainedGradients;
#endif
#ifdef GALSF_SUBGRID_WINDS
    c.DelayTime = src.DelayTime;
#endif
    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
        c.Rad_E_gamma_Pred[kf] = src.Rad_E_gamma_Pred[kf];
        c.Rad_Flux_Pred[kf]    = src.Rad_Flux_Pred[kf];
        c.Rad_Kappa[kf]        = src.Rad_Kappa[kf];
#ifdef RT_FLUXLIMITER
        c.Rad_Flux_Limiter[kf] = src.Rad_Flux_Limiter[kf];
#endif
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        c.ET[kf]               = src.ET[kf];
#endif
    }
#ifdef RT_INFRARED
    c.Radiation_Temperature = src.Radiation_Temperature;
#endif
}

struct transport_restore_tier2_payload {
    decltype(particle_data::NumNgb) NumNgb;
    decltype(gas_cell_data::Mass) Mass;
    decltype(gas_cell_data::Pressure) Pressure;
    decltype(gas_cell_data::InternalEnergyPred) InternalEnergyPred;
    decltype(gas_cell_data::MaxSignalVel) MaxSignalVel;
    decltype(gas_cell_data::FaceClosureError) FaceClosureError;
    decltype(gas_cell_data::Temperature) Temperature;
    decltype(gas_cell_data::Gamma) Gamma;
    decltype(gas_cell_data::MeanMolecularWeight) MeanMolecularWeight;
#ifdef EOS_ANCHOR_INTERNALENERGY_IN_DRIFTS
    decltype(gas_cell_data::u_anchor) u_anchor;
#endif
#ifdef EOS_GENERAL
    decltype(gas_cell_data::SoundSpeed) SoundSpeed;
#endif
#ifdef COOL_MOLECFRAC_NONEQM
    decltype(gas_cell_data::MolecularMassFraction) MolecularMassFraction;
    decltype(gas_cell_data::Ne) Ne;
#endif
    Vec3<MyDouble> Grad_Density;
    Vec3<MyDouble> Grad_Pressure;
    Mat3<MyDouble> Grad_Velocity;
#ifdef DOGRAD_SOUNDSPEED
    Vec3<MyDouble> Grad_SoundSpeed;
#endif
#ifdef DOGRAD_INTERNAL_ENERGY
    Vec3<MyDouble> Grad_InternalEnergy;
#endif
#ifdef MAGNETIC
    decltype(gas_cell_data::BPred) BPred;
    Mat3<MyDouble> Grad_B;
#ifdef DIVBCLEANING_DEDNER
    decltype(gas_cell_data::PhiPred) PhiPred;
    Vec3<MyDouble> Grad_Phi;
#endif
#endif
};

static KOKKOS_INLINE_FUNCTION void transport_restore_tier2_pack_one(
    const struct particle_data *P_arr, const struct gas_cell_data *C_arr,
    int n_gas, int index, struct transport_restore_tier2_payload &dst)
{
    memset(&dst, 0, sizeof(dst));
    if(P_arr[index].Type != 0 || index >= n_gas) {return;}
    const struct particle_data &p = P_arr[index];
    const struct gas_cell_data &c = C_arr[index];
    dst.NumNgb              = p.NumNgb;
    dst.Mass                = c.Mass;
    dst.Pressure            = c.Pressure;
    dst.InternalEnergyPred  = c.InternalEnergyPred;
    dst.MaxSignalVel        = c.MaxSignalVel;
    dst.FaceClosureError    = c.FaceClosureError;
    dst.Temperature         = c.Temperature;
    dst.Gamma               = c.Gamma;
    dst.MeanMolecularWeight = c.MeanMolecularWeight;
#ifdef EOS_ANCHOR_INTERNALENERGY_IN_DRIFTS
    dst.u_anchor = c.u_anchor;
#endif
#ifdef EOS_GENERAL
    dst.SoundSpeed = c.SoundSpeed;
#endif
#ifdef COOL_MOLECFRAC_NONEQM
    dst.MolecularMassFraction = c.MolecularMassFraction;
    dst.Ne                    = c.Ne;
#endif
    dst.Grad_Density  = c.Gradients.Density;
    dst.Grad_Pressure = c.Gradients.Pressure;
    dst.Grad_Velocity = c.Gradients.Velocity;
#ifdef DOGRAD_SOUNDSPEED
    dst.Grad_SoundSpeed = c.Gradients.SoundSpeed;
#endif
#ifdef DOGRAD_INTERNAL_ENERGY
    dst.Grad_InternalEnergy = c.Gradients.InternalEnergy;
#endif
#ifdef MAGNETIC
    dst.BPred  = c.BPred;
    dst.Grad_B = c.Gradients.B;
#ifdef DIVBCLEANING_DEDNER
    dst.PhiPred  = c.PhiPred;
    dst.Grad_Phi = c.Gradients.Phi;
#endif
#endif
}

static KOKKOS_INLINE_FUNCTION void transport_restore_tier2_unpack_one(
    struct particle_data *P_arr, struct gas_cell_data *C_arr,
    int index, const struct transport_restore_tier2_payload &src)
{
    if(P_arr[index].Type != 0) {return;}
    struct particle_data &p = P_arr[index];
    struct gas_cell_data &c = C_arr[index];
    p.NumNgb              = src.NumNgb;
    c.Mass                = src.Mass;
    c.Pressure            = src.Pressure;
    c.InternalEnergyPred  = src.InternalEnergyPred;
    c.MaxSignalVel        = src.MaxSignalVel;
    c.FaceClosureError    = src.FaceClosureError;
    c.Temperature         = src.Temperature;
    c.Gamma               = src.Gamma;
    c.MeanMolecularWeight = src.MeanMolecularWeight;
#ifdef EOS_ANCHOR_INTERNALENERGY_IN_DRIFTS
    c.u_anchor = src.u_anchor;
#endif
#ifdef EOS_GENERAL
    c.SoundSpeed = src.SoundSpeed;
#endif
#ifdef COOL_MOLECFRAC_NONEQM
    c.MolecularMassFraction = src.MolecularMassFraction;
    c.Ne                    = src.Ne;
#endif
    c.Gradients.Density  = src.Grad_Density;
    c.Gradients.Pressure = src.Grad_Pressure;
    c.Gradients.Velocity = src.Grad_Velocity;
#ifdef DOGRAD_SOUNDSPEED
    c.Gradients.SoundSpeed = src.Grad_SoundSpeed;
#endif
#ifdef DOGRAD_INTERNAL_ENERGY
    c.Gradients.InternalEnergy = src.Grad_InternalEnergy;
#endif
#ifdef MAGNETIC
    c.BPred       = src.BPred;
    c.Gradients.B = src.Grad_B;
#ifdef DIVBCLEANING_DEDNER
    c.PhiPred       = src.PhiPred;
    c.Gradients.Phi = src.Grad_Phi;
#endif
#endif
}
#endif /* TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE */
#endif /* !KERNEL_CRK_FACES && !EOS_ELASTIC && !HYDRO_REGULAR_GRID */

#if defined(RADTRANSFER) && defined(RT_INFRARED) && \
    defined(RT_EVOLVE_FLUX) && defined(RT_COMPGRAD_EDDINGTON_TENSOR) && \
    !defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS) && \
    !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) && !defined(GALSF_ISMDUSTCHEM_MODEL) && \
    !defined(GALSF_FB_FIRE_RT_LONGRANGE) && !defined(NUCLEAR_NETWORK_NEUTRINOS) && \
    !defined(RT_FREEFREE) && !defined(CHIMES) && \
    !defined(GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION) && \
    !defined(HYDRO_MULTIFLUID_DM) && !defined(COOLING_OPERATOR_SPLIT)
#define TRANSPORT_SUBSTEP_KICK_COMPACT_HBM
#if !defined(TRANSPORT_SUBCYCLE_COOLING) && !defined(RT_EVOLVE_INTENSITIES)
#define TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE 1
/* Single-source-of-truth wire layout shared by transport_subcycle.cc, cooling.cc (kick export),
 * and density_gpu.cc (direct GPU ghost unpack). Field order matches transport_substep_ghost_fields. */
static constexpr size_t TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE_BYTES =
      sizeof(MyFloat) * N_RT_FREQ_BINS
    + sizeof(MyFloat)
    + sizeof(MyFloat)
    + sizeof(Vec3<MyFloat>) * N_RT_FREQ_BINS;

/* Packed POD wire record matching transport_substep_direct_ghost_pack_wire/unpack_wire byte-for-byte
 * for coalesced GPU-direct pack/unpack kernels (no padding because every field has MyFloat alignment). */
struct transport_substep_direct_ghost_wire_rec {
    MyFloat Rad_E_gamma_Pred[N_RT_FREQ_BINS];
    MyFloat Rad_Kappa_IR;
    MyFloat Radiation_Temperature;
    Vec3<MyFloat> Rad_Flux_Pred[N_RT_FREQ_BINS];
};
static_assert(sizeof(struct transport_substep_direct_ghost_wire_rec) == TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE_BYTES,
              "transport_substep_direct_ghost_wire_rec must match wire byte layout with zero padding");

static inline void transport_substep_direct_ghost_pack_wire(
    char *dst,
    const MyFloat rad_e[N_RT_FREQ_BINS],
    MyFloat kappa_ir,
    MyFloat rad_temp,
    const Vec3<MyFloat> rad_flux[N_RT_FREQ_BINS])
{
    memcpy(dst, rad_e, sizeof(MyFloat) * N_RT_FREQ_BINS); dst += sizeof(MyFloat) * N_RT_FREQ_BINS;
    memcpy(dst, &kappa_ir, sizeof(MyFloat));               dst += sizeof(MyFloat);
    memcpy(dst, &rad_temp, sizeof(MyFloat));               dst += sizeof(MyFloat);
    memcpy(dst, rad_flux, sizeof(Vec3<MyFloat>) * N_RT_FREQ_BINS);
}

static inline void transport_substep_direct_ghost_unpack_wire(
    const char *src,
    MyFloat rad_e[N_RT_FREQ_BINS],
    MyFloat *kappa_ir,
    MyFloat *rad_temp,
    Vec3<MyFloat> rad_flux[N_RT_FREQ_BINS])
{
    memcpy(rad_e, src, sizeof(MyFloat) * N_RT_FREQ_BINS); src += sizeof(MyFloat) * N_RT_FREQ_BINS;
    memcpy(kappa_ir, src, sizeof(MyFloat));               src += sizeof(MyFloat);
    memcpy(rad_temp, src, sizeof(MyFloat));               src += sizeof(MyFloat);
    memcpy(rad_flux, src, sizeof(Vec3<MyFloat>) * N_RT_FREQ_BINS);
}
#endif
#endif
#endif /* TRANSPORT_SUBSTEP_COMPACT_HBM */
#endif /* HYDRO_PAIR_SUBSTEP_CACHED_GEOM */

#ifdef TRANSPORT_SUBCYCLE
/* Single-source-of-truth sub-step ghost field visitors shared between host packing
 * (transport_subcycle.cc) and device HBM packing/unpacking (density_gpu.cc).
 * Every field visited is trivially copyable; functors carry KOKKOS_INLINE_FUNCTION
 * so nvcc/hipcc emit zero host/device call warnings. */
struct transport_field_byte_counter {
    size_t bytes;
    template <typename T>
    KOKKOS_INLINE_FUNCTION void operator()(const T &field) { bytes += sizeof(field); }
};
struct transport_field_byte_packer {
    char *dst;
    template <typename T>
    KOKKOS_INLINE_FUNCTION void operator()(const T &field) { memcpy(dst, &field, sizeof(field)); dst += sizeof(field); }
};
struct transport_field_byte_unpacker {
    const char *src;
    template <typename T>
    KOKKOS_INLINE_FUNCTION void operator()(T &field) { memcpy(&field, src, sizeof(field)); src += sizeof(field); }
};

template <typename Visit>
static KOKKOS_INLINE_FUNCTION void transport_substep_ghost_fields(struct particle_data &p, struct gas_cell_data &c, Visit &&visit)
{
#if defined(TRANSPORT_SUBCYCLE_COOLING) && defined(COOLING)
    visit(c.InternalEnergy); visit(c.InternalEnergyPred);
    visit(c.Pressure); visit(c.Temperature); visit(c.Gamma); visit(c.MeanMolecularWeight);
    visit(c.Ne); visit(c.HI);
#if defined(RT_SOLVER_EXPLICIT)
    /* Mixed-frame radiative cooling back-reaction updates both Vel and VelPred. */
    visit(p.Vel); visit(c.VelPred);
#endif
#if defined(EXTERNAL_CHEMISTRY_REPORTS_SPECIES) && !defined(RT_CHEM_PHOTOION)
    visit(c.HII);
#endif
#ifdef EOS_ANCHOR_INTERNALENERGY_IN_DRIFTS
    visit(c.u_anchor);
#endif
#ifdef EOS_GENERAL
    visit(c.SoundSpeed);
#ifdef EOS_CARRIES_YE
    visit(c.Ye);
#endif
#ifdef EOS_CARRIES_ABAR
    visit(c.Abar);
#endif
#endif
#if defined(OUTPUT_MOLECULAR_FRACTION) || defined(COOL_MOLECFRAC_NONEQM) || defined(EXTERNAL_CHEMISTRY_REPORTS_H2)
    visit(c.MolecularMassFraction);
#if defined(COOL_MOLECFRAC_NONEQM)
    visit(c.MolecularMassFraction_perNeutralH);
#endif
#endif
#ifdef GIZMO_TRACK_ELECTRON_STATE
    visit(c.n_e_cell); visit(c.T_e_cell);
#ifdef TWO_TEMPERATURE_PLASMA
    visit(c.u_e_cell);
#endif
#endif
#ifdef RT_CHEM_PHOTOION
    visit(c.HII);
#ifdef RT_CHEM_PHOTOION_HE
    visit(c.HeI); visit(c.HeII); visit(c.HeIII);
#endif
#endif
#ifdef RT_INFRARED
    visit(c.Radiation_Temperature_CoolingWeighted);
#endif
#endif
#ifdef COSMIC_RAY_FLUID
    visit(c.CosmicRayEnergyPred); visit(c.CosmicRayFluxPred); visit(c.CosmicRayEnergy);
#ifdef CRFLUID_EVOLVE_SPECTRUM
    visit(c.CosmicRay_Number_in_Bin); visit(c.Flux_Number_to_Energy_Correction_Factor);
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
    visit(c.CosmicRayAlfvenEnergyPred); visit(c.CosmicRayDiffusionCoeff);
#endif
#endif
#ifdef RT_SOLVER_EXPLICIT
    visit(c.Rad_E_gamma_Pred);
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
    visit(c.CBE_Rad_moments_pred);
#ifdef RT_INFRARED
    visit(c.CBE_Rad_IR_S_pred);
#endif
#endif
#ifndef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
#if !defined(TRANSPORT_SUBCYCLE_COOLING) && !defined(CBE_INTEGRATOR_RADIATION) && defined(RT_INFRARED)
    visit(c.Rad_Kappa[RT_FREQ_BIN_INFRARED]);
    visit(c.Radiation_Temperature);
#else
    visit(c.Rad_Kappa);
#ifdef RT_INFRARED
    visit(c.Radiation_Temperature); visit(c.Dust_Temperature);
#endif
#endif
#endif
#ifdef RT_EVOLVE_FLUX
    visit(c.Rad_Flux_Pred);
#endif
#ifdef RT_EVOLVE_INTENSITIES
    visit(c.Rad_Intensity_Pred);
#endif
#if defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS) && defined(RT_COMPGRAD_ET_IN_NGB_LOOP)
    visit(c.ET);
#endif
#endif
    (void)p; (void)c; (void)visit;
}

static inline size_t transport_substep_ghost_record_bytes_ssot(void)
{
    static struct particle_data p_probe;
    static struct gas_cell_data probe;
    transport_field_byte_counter counter{0};
    transport_substep_ghost_fields(p_probe, probe, counter);
    return counter.bytes;
}

#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
template <typename Visit>
static KOKKOS_INLINE_FUNCTION void transport_gradient_ghost_fields(struct gas_cell_data &c, Visit &&visit)
{
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH) && defined(CBE_INTEGRATOR_WITHGRADIENTS)
    visit(c.CBE_Rad_gradients);
#ifdef RT_INFRARED
    visit(c.CBE_Rad_IR_S_gradients);
#endif
#endif
#if defined(COSMIC_RAY_FLUID) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES)
    visit(c.CosmicRayDiffusionCoeff);
#endif
#ifdef RT_SOLVER_EXPLICIT
    visit(c.Rad_Kappa);
#ifdef RT_INFRARED
    visit(c.Radiation_Temperature); visit(c.Dust_Temperature);
#endif
#endif
#if defined(RT_FLUXLIMITER) && defined(RT_COMPGRAD_EDDINGTON_TENSOR)
    visit(c.Rad_Flux_Limiter);
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && !defined(RT_EVOLVE_FLUX)
    visit(c.Gradients.Rad_E_gamma_ET);
#endif
#if defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX)
    visit(c.Gradients.Rad_E_gamma_Grad); visit(c.Gradients.Rad_Flux_Grad);
#endif
    (void)c; (void)visit;
}

static inline size_t transport_gradient_ghost_record_bytes_ssot(void)
{
    static struct gas_cell_data probe;
    transport_field_byte_counter counter{0};
    transport_gradient_ghost_fields(probe, counter);
    return counter.bytes;
}
#endif /* TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS */
#endif /* TRANSPORT_SUBCYCLE */

#endif /* HYDRO_PAIR_TYPES_H */
