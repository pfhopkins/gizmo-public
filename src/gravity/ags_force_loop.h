/* gravity/ags_force_loop.h — AGS-force neighbor loop module.
 *
 * Defines AgsForceSpec for the iterative-shaped runner-template contract
 * (mesh/neighbor_loop_runner.h). Replaces gravity/ags_force_gpu.cc (bespoke
 * GPU evaluator) and mesh/ghost_writeback.cc::ghost_writeback_{zero_,}agsforce
 * (hand-written snapshot-diff).
 *
 * Single-pass physics (max_iters=1, after_iter always Converged) but routed
 * through the iterative runner so the multi-subgroup contract works (one
 * subgroup per j_type_bitmask returned by ags_gravity_kernel_shared_BITFLAG).
 * Same iterative-shaped pattern used by mechfb / radfb_rp / dm_dispersion.
 *
 * Two deliberate corrections vs the retired GPU file:
 *   1. SIDM RNG gets a per-loop salt (AGS_FORCE_RNG_SALT = FNV-1a("ags_force"))
 *      mixed into the counter. Was unsalted in legacy — could correlate with
 *      any other loop sharing (Ti_Current, ID_i^ID_j, tag).
 *   2. Ghost wakeup zeroed BEFORE the bundle snapshot (matches legacy
 *      ghost_writeback_zero_agsforce event semantics that generic PARTICLE_MAX
 *      alone wouldn't preserve when the imported ghost wakeup is already
 *      nonzero).
 *
 * Pair-body physics: verbatim port of gravity/ags_force_gpu.cc:222-360 with
 * the runner's NeighborData adapter. The per-pair flux templates in
 * sidm/{cbe_integrator,dm_fuzzy,sidm_core}_flux_functions.h remain the SSOT
 * for CBE/DM_FUZZY/SIDM scatter physics.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */
#ifndef AGS_FORCE_LOOP_H
#define AGS_FORCE_LOOP_H

/* Kokkos_Core must precede allvars.h (its macros may conflict with stdlib
 * names). */
#include <Kokkos_Core.hpp>

#include "../declarations/allvars.h"

#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE

#include "../declarations/gpu_rng.h"
#include "../mesh/neighbor_loop_runner.h"
#include "../core/wakeup_sidecar.h"
#include "../mesh/mode_b_local_walker.h"   /* MODE_B_SEARCH_*, MODE_B_RADIUS_* */
/* NOTE: caller TUs must include "../mesh/kernel.h" before this header
 * (kernel_main / kernel_hinv used by the inline pair body; no include guard). */
#include "../core/timestep_functions.h"     /* get_particle_timestep_in_physical
                                              * (KOKKOS_INLINE — must be visible in
                                              * neighbor_loop_runner.cc at instantiation) */
#include "ags_functions.h"                  /* get_particle_volume_ags_P,
                                              return_grain_cross_section_per_unit_mass_P */
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
#include "../radiation/cbe_rad_packet_loop.h"
#endif

/* Per-pair flux helper templates the inline pair body calls. The Spec
 * header must own these includes (NOT push them onto caller TUs): the
 * runner.cc explicit instantiation of run_neighbor_loop_iterative<AgsForceSpec>
 * transitively instantiates Spec::pair_kernel → ags_force_pair_kernel_body
 * → cbe/dm_fuzzy/sidm_core_flux_compute_pair, so those template definitions
 * MUST be visible everywhere this header is included, not just in the .cc. */
#include "../sidm/cbe_integrator_flux_functions.h"
#include "../sidm/dm_fuzzy_flux_functions.h"
#include "../sidm/sidm_core_flux_functions.h"

/* No KOKKOS_INLINE_FUNCTION fallback here — Kokkos_Core.hpp is included
 * unconditionally above. This Spec carries device-callable pair-kernel
 * accessors; misordered includes must compile-fail loudly, not silently
 * resolve to host-only `inline`. Same convention as neighbor_loop_runner.h. */

/* Forward decls — defined in gravity/ags_rkern.cc (host SSOT). */
int AGSForce_isactive(int i);
int ags_gravity_kernel_shared_BITFLAG(short int particle_type_primary);

/* Toplevel entry point — implemented in gravity/ags_force_loop.cc. Replaces
 * the legacy body that lived in gravity/ags_rkern.cc. */
void AGSForce_calc(void);

/* The AGSForce actives of this step, by neighbour-type subgroup: an active i
 * belongs to subgroup ags_gravity_kernel_shared_BITFLAG(P[i].Type) (types with
 * no shared kernel are not searched).  `masks` lists every subgroup present on
 * ANY rank, ascending, so it is the same on every rank and the per-subgroup
 * loops stay collective; `actives[s]` holds this rank's members of masks[s] in
 * ActiveParticleList order, possibly none. */
struct AgsForcePartition {
    std::vector<unsigned int>     masks;
    std::vector<std::vector<int>> actives;
};
/* Fills `part` (collective: one Allreduce). */
void ags_force_partition_actives(AgsForcePartition &part);

#ifdef CBE_NEIGHBOUR_CORRIDOR
/* The CBE neighbour corridor's view, for its consumers (CBEGrad, AGSForce):
 * the step's partition (from cbe_corridor_begin; a consumer reached without it
 * builds the partition itself); whether the corridor serves the calls (false
 * without a begin, or when a subgroup mask holds gas -- CBE neighbours are never
 * gas -- and the loops then search as they do alone); then the
 * shared A/B decision and, in Mode A, subgroup s's list.  Re-fetch the list
 * after every cbe_corridor_refresh: a refresh may rebuild it. */
AgsForcePartition       &cbe_corridor_partition(void);
bool                     cbe_corridor_serves(void);
NlrForceMode             cbe_corridor_mode(void);
const nlr_external_csr  *cbe_corridor_list(int subgroup);
#endif


/* ============================================================================
 * Per-loop RNG salt — XOR-mixed into the SIDM scatter counter so this loop's
 * pair RNG stream is independent of any other counter-based RNG site in the
 * codebase. Compile-time FNV-1a hash; see declarations/gpu_rng.h.
 * ========================================================================== */
static constexpr uint64_t AGS_FORCE_RNG_SALT = gizmo_loop_rng_salt("ags_force");


/* ============================================================================
 * Per-pair physics types. PascalCase Spec-level typedefs re-export them.
 * Kept compatible with the (LocalT, KernelT, OutT) templates in
 * the sidm flux_functions headers so the SSOT flux bodies plug in unchanged.
 * ========================================================================== */

/* Per-active local fill, mirrors the legacy ags_force_local_t in
 * gravity/ags_force_gpu.cc:69-106 verbatim. The flux templates index into
 * `local.X` directly. */
struct AgsForceLocalIn {
    double Mass;
    double AGS_KernelRadius;       /* the kernel radius the pair terms use */
    Vec3<double> Pos;
    Vec3<double> Vel;
    int Type;
    double dtime;
#if defined(AGS_FACE_CALCULATION_IS_ACTIVE)
    MyDouble NV_T[3][3];
    double V_i;
#endif
#if defined(DM_FUZZY)
    Vec3<double> AGS_Gradients_Density;
    double AGS_Gradients2_Density[3][3];
    double AGS_Numerical_QuantumPotential;
#if (DM_FUZZY > 0)
    double AGS_Psi_Re; Vec3<double> AGS_Gradients_Psi_Re; Mat3<double> AGS_Gradients2_Psi_Re;
    double AGS_Psi_Im; Vec3<double> AGS_Gradients_Psi_Im; Mat3<double> AGS_Gradients2_Psi_Im;
#endif
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH)
    double CBE_basis_moments[CBE_INTEGRATOR_NBASIS][CBE_INTEGRATOR_NMOMENTS];
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    double CBE_Rad_moments_pred[N_RT_FREQ_BINS][CBE_INTEGRATOR_NBASIS][9];
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    float CBE_Rad_gradients[N_RT_FREQ_BINS][CBE_INTEGRATOR_NBASIS][9][3];
#endif
    double CBE_Rad_rho,CBE_Rad_v_gas[3],CBE_Rad_chi_a[N_RT_FREQ_BINS],CBE_Rad_chi_s[N_RT_FREQ_BINS];
#ifdef RT_INFRARED
    double CBE_Rad_IR_S_pred[CBE_INTEGRATOR_NBASIS];
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    float CBE_Rad_IR_S_gradients[CBE_INTEGRATOR_NBASIS][3];
#endif
#endif
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH) && defined(CBE_INTEGRATOR_WITHGRADIENTS)
    /* By-value snapshot of P[i].Gradients_CBE_basis_moments — populated by
     * load_active so the flux body's face reconstruction (read of i's
     * gradient row) is Mode-B-safe envelope-transit per design invariant
     * I2. The j-side gradient is read directly from P[j] (natural ghost
     * import). Refreshed each step by CBEGrad_gradient_calc(); inactive
     * particles retain prior-step values (hydro semantics). */
    double Gradients_CBE_basis_moments[CBE_INTEGRATOR_NBASIS]
                                      [CBE_INTEGRATOR_NMOMENTS][3];
    /* Prev-step (stale) gradient snapshot, same load path; consumed by the
     * flux body's density-continuity matching cost. */
    double Gradients_CBE_basis_moments_prev[CBE_INTEGRATOR_NBASIS]
                                           [CBE_INTEGRATOR_NMOMENTS][3];
#endif
#if defined(DM_SIDM)
    double dtime_sidm;
    MyIDType ID;
#endif
/* Grain radius: the collision rate needs it for the pair cross-section and for
   how many grains a particle stands for, and grain evolution tracks it. */
#if defined(GRAIN_COLLISIONS) || (defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_COLLISIONS)) || (defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7))
    double Grain_Size;
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7)
    double Composition[GRAIN_NUM_SPECIES];
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    MyIDType coag_token;     /* this grain's claim token (gizmo_claim_token), formed on its owner */
    int      coag_blocked;   /* consume pass: this grain is itself claimed, so it absorbs nothing */
#endif
};

/* Per-pair kernel-scratch struct (same shape as legacy ags_force_kernel_t in
 * gravity/ags_force_gpu.cc:111-116). The flux templates read kernel.h_i,
 * kernel.h_j, kernel.r, kernel.dp, kernel.dv, kernel.wk_*, kernel.dwk_*. */
struct AgsForceKernel {
    Vec3<double> dp, dv;
    double r, wk_i, wk_j, dwk_i, dwk_j;
    double h_i, hinv_i, hinv3_i, hinv4_i;
    double h_j, hinv_j, hinv3_j, hinv4_j;
};

/* Per-active accumulator. Field set is the legacy ags_force_gpu_out (in the
 * retired gravity/ags_gpu_decls.h) ported here as the SSOT. */
struct AgsForceOut {
#ifdef AGS_ZETA_IN_FORCE
    double AGS_zeta;              /* pair sum of the adaptive-softening correction (ags_zeta_pair_term) */
#endif
#if defined(DM_SIDM)
    double sidm_kick[3];
    double dtime_sidm;            /* MIN-reduced; sentinel = MAX_REAL_NUMBER in zero_accum */
    int    si_count;
#endif
#ifdef DM_FUZZY
    double acc[3];
    double AGS_Dt_Numerical_QuantumPotential;
#if (DM_FUZZY > 0)
    double AGS_Dt_Psi_Re, AGS_Dt_Psi_Im, AGS_Dt_Psi_Mass;
#endif
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    double AGS_vsig;              /* MAX-reduced */
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH)
    double CBE_basis_moments_dt[CBE_INTEGRATOR_NBASIS][CBE_INTEGRATOR_NMOMENTS];
    double CBE_basis_out_rate_dt[CBE_INTEGRATOR_NBASIS][CBE_INTEGRATOR_NMOMENTS];   /* outgoing-only piece (commit 1 infra; SUM-reduced) */
#if defined(OUTPUT_ADDITIONAL_RUNINFO) || defined(CBE_INTEGRATOR_OUTPUT_MOREINFO)
    /* root-found v_F diagnostic counters. Per-pair
     * updates in sidm/cbe_integrator_flux_functions.h; merged in
     * AgsForceSpec::merge_accum; ingested into the host-side CbeStepAccum
     * via cbe_step_diagnostics_observe() from apply_active_writeback. */
    double    cbe_face_residual_max;       /* MAX over faces of |sum_basis F_m*A| */
    double    cbe_face_residual_sum;       /* SUM over faces of |sum_basis F_m*A| */
    long long cbe_bracket_fail_count;      /* SUM over faces of root-find bracket fails */
    /* Face-reconstruction clamp counters, populated by cbe_clamp_face_Q.
     * Density-only clamp zeroes the basis row when Q_face[m][0] <=
     * MIN_REAL_NUMBER; stress SPD repair projects [Sxx..Syz] to the
     * nearest SPD tensor with eigenvalue floor when NMOMENTS >= 10. */
    long long cbe_recon_rho_clamp_count;   /* SUM over faces+sides of density clamps */
    long long cbe_recon_S_clamp_count;     /* SUM over faces+sides of S SPD repairs */
    /* SUM over directional basis rows for which the
     * free-slot fallback transformed a cost-matrix row during flux
     * pairing. Each flux face evaluation builds TWO cost matrices (a->b
     * and b->a); each can fire on up to NBASIS rows, so per-face
     * increment is bounded by 2*NBASIS. Gradient and BJ-limiter matching
     * share the SSOT pair-builder but pass NULL for the counter (pre-pass
     * matching is not a flux-pairing decision). 0 in builds that disable
     * the free-slot transform via CBE_PAIRING_USE_FREE_SLOT=0. */
    long long cbe_pairing_free_slot_count;
#if defined(CBE_INTEGRATOR_WITHGRADIENTS)
    /* Per-pair non-finite grad·dp event count (defense-in-depth). The flux
     * body sanitises gi_dp/gj_dp to 0 if non-finite; this counter surfaces
     * the event so we know if Tikhonov regularisation failed for some
     * (m,k) on degenerate inputs. Nested WITHGRADIENTS gate keeps the
     * field absent (and cbe_diagnostics.txt at 8 columns) when the
     * reconstruction path is compiled out — bit-identical baseline. */
    long long cbe_grad_nonfinite_count;
#endif
#endif
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    double CBE_Rad_moments_dt[N_RT_FREQ_BINS][CBE_INTEGRATOR_NBASIS][9];
#ifdef RT_INFRARED
    double CBE_Rad_IR_S_dt[CBE_INTEGRATOR_NBASIS];
#endif
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7)
    /* Pairwise outcomes; multiplicative erosion sentinel = 1.0
     * in zero_accum (multiplicative identity). */
    double Grain_DeltaCoagMass;
    double Grain_DeltaCoag_CompositionMass[GRAIN_NUM_SPECIES];
    double Grain_DeltaErosionFrac;
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    int    Grain_CoagClaims;      /* claims this grain made; nonzero puts it in the consume pass */
#endif
};

/* Per-call cosmology / globals captured once from All.* on the host by
 * populate_call_scalars. Passed to the inline pair body as its own argument,
 * once per call, so the body never reads All.* directly. */
struct AgsForceCallScalars {
    NlrCommonScalars common;                 /* cf_atime, cf_a2inv, cf_hubble_a, ... */
    int              TimeBinActive[TIMEBINS];/* SIDM/CBE wakeup tests */
    uint64_t         rng_salt;               /* = AGS_FORCE_RNG_SALT (compile-time) */
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    int              this_task;              /* owner rank, for the claim token */
    int              coag_consume;           /* 1 = the coagulation consume pass: no other pair physics */
#endif
};

/* Active-particle state. `h_search` is the search radius handed in by the
 * runner walker (AgsForceSpec::search_radius: the particle's own
 * AGS_KernelRadius); `local.AGS_KernelRadius` is the radius the per-pair
 * filter and the pair terms use.
 *
 * `pos` is top-level (Mode B walker reads it directly); `local` carries the
 * full host-fill struct for the flux templates. */
struct AgsForceActiveState {
    Vec3<double>        pos;
    double              h_search;          /* the runner's search radius */
    AgsForceLocalIn     local;
    short int           TimeBin;           /* for the wakeup write */
    int                 origin_local_idx;
    int                 origin_rank;
};

/* DeviceContext extension. need_wakeup_uvm is sticky across all subgroups of
 * one toplevel call (same lifecycle as ags_density's).
 * lookup. */
struct AgsForceDeviceContext : NeighborLoopDeviceContextBase {
    int               *need_wakeup_uvm;    /* UVM, single int; sticky across iters/subgroups */
    WakeupDirtyDeviceView wakeup_dirty;        /* 2-level + queue wakeup dirty sidecar (global UVM) */
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
    CbeRadPacketScratch *cbe_rad_scratch;
    int                  cbe_rad_scratch_capacity;
#endif
#if defined(DM_SIDM)
#endif
};

/* IterScratch is unused (max_iters=1, after_iter always Converged) but the
 * iterative-runner contract requires the typedef. */
struct AgsForceIterScratch { };


/* ============================================================================
 * Inline pair body — verbatim translation of the kernel at
 * gravity/ags_force_gpu.cc:222-357, with two corrections noted in the
 * file docblock: (a) SIDM RNG salt threaded; (b) wakeup pre-zero handled
 * host-side in ghost_writeback_begin.
 * ========================================================================== */
template <typename NeighborT>
KOKKOS_INLINE_FUNCTION
static void ags_force_pair_kernel_body(const AgsForceActiveState& active,
                                        const AgsForceCallScalars& scalars,
                                        const NeighborT&           neighbor,
                                        AgsForceOut&               accum)
{
    struct particle_data *P_base       = neighbor.P_base;
    const int             j            = neighbor.j;
    struct particle_data &Pj           = *neighbor.neighbor_particle;
    int                  *need_wakeup  = neighbor.need_wakeup;
    const WakeupDirtyDeviceView wakeup_dirty = neighbor.wakeup_dirty;
    const AgsForceLocalIn& local       = active.local;

    if(!(Pj.Mass > 0) || !(Pj.AGS_KernelRadius > 0)) return;

#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    /* The coagulation consume pass repeats no pair physics: it only resolves claims. */
    if(scalars.coag_consume) {
        volatile int cbe_dust_neighbor = 0;
#ifdef CBE_INTEGRATOR_DUST
        cbe_dust_neighbor = CBE_INTEGRATOR_MASSIVE_DOES_TYPE(Pj.Type);
#endif
        if(!cbe_dust_neighbor) grain_evolution_consume_claimed(local, Pj, accum);
        return;
    }
#endif

    AgsForceKernel kernel;
    kernel.h_i = local.AGS_KernelRadius;
    kernel_hinv(kernel.h_i, &kernel.hinv_i, &kernel.hinv3_i, &kernel.hinv4_i);

    /* Periodic-wrapped separation (matches legacy line 293). */
    kernel.dp = local.Pos - Pj.Pos;
    nearest_xyz(kernel.dp);
    double r2 = kernel.dp.norm_sq();
    if(r2 <= 0) return;
    kernel.r = sqrt(r2);
    kernel.h_j = Pj.AGS_KernelRadius;

    /* Every pair term vanishes once r reaches both kernel radii -- including the
     * SIDM interaction probability, which sums the two kernels -- so the pair
     * is dropped when r > h_i AND r > h_j (symmetric). */
    if(kernel.r > kernel.h_i && kernel.r > kernel.h_j) return;

    kernel_hinv(kernel.h_j, &kernel.hinv_j, &kernel.hinv3_j, &kernel.hinv4_j);
#ifdef AGS_ZETA_IN_FORCE
    accum.AGS_zeta += ags_zeta_pair_term(kernel.r, kernel.hinv_i, kernel.hinv_j, (double)Pj.Mass);
#endif
    double u_i = kernel.r * kernel.hinv_i;
    double u_j = kernel.r * kernel.hinv_j;
    if(u_i < 1) kernel_main(u_i, kernel.hinv3_i, kernel.hinv4_i, &kernel.wk_i, &kernel.dwk_i, 0);
    else        { kernel.wk_i = 0; kernel.dwk_i = 0; }
    if(u_j < 1) kernel_main(u_j, kernel.hinv3_j, kernel.hinv4_j, &kernel.wk_j, &kernel.dwk_j, 0);
    else        { kernel.wk_j = 0; kernel.dwk_j = 0; }

#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    const volatile int local_is_rad = CBE_INTEGRATOR_RAD_DOES_TYPE(local.Type);
    if(local_is_rad) {
        const volatile int neighbor_is_rad = CBE_INTEGRATOR_RAD_DOES_TYPE(Pj.Type);
        if(!neighbor_is_rad) return;
        const double V_i = local.V_i;
        const double V_j = get_particle_volume_ags_P(j, P_base);
        double wt_i = V_i, wt_j = V_j;
        const double vmin = DMIN(V_i, V_j);
        if((vmin > 0) && ((fabs(V_i - V_j) / vmin) / NUMDIMS > 1.25)) {
            const double wt_denom = V_i * kernel.wk_i + V_j * kernel.wk_j;
            if((wt_denom > 0) && isfinite(wt_denom))
                wt_i = wt_j = V_i * V_j * (kernel.wk_i + kernel.wk_j) / wt_denom;
        }
        double Face_Area_Vec[3], Face_Area_Norm = 0;
        for(int k=0;k<3;k++) {
            Face_Area_Vec[k] =
                -(kernel.wk_i * wt_i
                    * (local.NV_T[k][0]*kernel.dp[0] + local.NV_T[k][1]*kernel.dp[1]
                       + local.NV_T[k][2]*kernel.dp[2])
                  + kernel.wk_j * wt_j
                    * (Pj.NV_T[k][0]*kernel.dp[0] + Pj.NV_T[k][1]*kernel.dp[1]
                       + Pj.NV_T[k][2]*kernel.dp[2]))
                * scalars.common.cf_atime * scalars.common.cf_atime;
            Face_Area_Norm += Face_Area_Vec[k] * Face_Area_Vec[k];
        }
        Face_Area_Norm = sqrt(Face_Area_Norm);
        if(!(Face_Area_Norm > 0)) return;
        const double Lphys_i = pow(V_i, 1.0/NUMDIMS) * scalars.common.cf_atime;
        const double Lphys_j = pow(V_j, 1.0/NUMDIMS) * scalars.common.cf_atime;
        const double Amax = DMIN(Get_Particle_Expected_Area(Lphys_i),
                                 Get_Particle_Expected_Area(Lphys_j));
        if((Amax > 0) && isfinite(Amax) && (Face_Area_Norm > Amax)) {
            const double area_scale = Amax / Face_Area_Norm;
            for(int k=0;k<3;k++) Face_Area_Vec[k] *= area_scale;
            Face_Area_Norm = Amax;
        }
        double N_out[3], dp_hat[3], v_face_phys[3];
        double vdotn = 0;
        for(int k=0;k<3;k++) {
            N_out[k] = Face_Area_Vec[k] / Face_Area_Norm;
            dp_hat[k] = -kernel.dp[k] / kernel.r;
#ifdef FREEZE_HYDRO
            v_face_phys[k] = 0;
#else
            v_face_phys[k] = 0.5 * (local.Vel[k] + Pj.Vel[k]) / scalars.common.cf_atime;
#endif
            vdotn += v_face_phys[k] * N_out[k];
        }
        const double beta_geom = vdotn / C_LIGHT_CODE_REDUCED;
        const double inv_V_i_phys = scalars.common.cf_a3inv / V_i;
        const double inv_V_j_phys = scalars.common.cf_a3inv / V_j;
        const double dt_j = get_particle_timestep_in_physical(j, P_base);
        for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
            double ri[9],rj[9],ff[9], fs=0, S_i=0, S_j=0;
            for(int km=0;km<9;km++){ri[km]=local.CBE_Rad_moments_pred[kf][kb][km];rj[km]=Pj.CBE_Rad_moments_pred[kf][kb][km];}
#ifdef RT_INFRARED
            if(kf == RT_FREQ_BIN_INFRARED) {
                S_i = local.CBE_Rad_IR_S_pred[kb];
                S_j = Pj.CBE_Rad_IR_S_pred[kb];
            }
#endif
            const double ei_center=ri[0]*inv_V_i_phys,ej_center=rj[0]*inv_V_j_phys;
            const bool have_neighbor_cbe_scratch=neighbor.cbe_rad_scratch&&j<neighbor.cbe_rad_scratch_capacity;
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
            const double oi[3]={-0.5*kernel.dp[0],-0.5*kernel.dp[1],-0.5*kernel.dp[2]},oj[3]={0.5*kernel.dp[0],0.5*kernel.dp[1],0.5*kernel.dp[2]};
            const float *gsi=(const float*)0,*gsj=(const float*)0;
#ifdef RT_INFRARED
            if(kf==RT_FREQ_BIN_INFRARED){gsi=&local.CBE_Rad_IR_S_gradients[kb][0];if(have_neighbor_cbe_scratch)gsj=&neighbor.cbe_rad_scratch[j].grad_s[kb][0];}
#endif
            double rif[9],rjf[9],Sif=S_i,Sjf=S_j;cbe_rad_reconstruct_face_row(ri,V_i,&local.CBE_Rad_gradients[kf][kb][0][0],oi,v_face_phys,local.dtime,scalars.common.cf_atime,C_LIGHT_CODE_REDUCED,S_i,gsi,rif,Sif);
            const float *gj=have_neighbor_cbe_scratch?&neighbor.cbe_rad_scratch[j].grad[kf][kb][0][0]:(const float*)0;cbe_rad_reconstruct_face_row(rj,V_j,gj,oj,v_face_phys,dt_j,scalars.common.cf_atime,C_LIGHT_CODE_REDUCED,S_j,gsj,rjf,Sjf);
            for(int km=0;km<9;km++){ri[km]=rif[km];rj[km]=rjf[km];}S_i=Sif;S_j=Sjf;
#endif
            double rhoj=0,vgeq[3]={local.CBE_Rad_v_gas[0],local.CBE_Rad_v_gas[1],local.CBE_Rad_v_gas[2]},chiaj=0,chisj=0;
            if(have_neighbor_cbe_scratch){rhoj=neighbor.cbe_rad_scratch[j].rho;chiaj=neighbor.cbe_rad_scratch[j].chi_a[kf];chisj=neighbor.cbe_rad_scratch[j].chi_s[kf];for(int kd=0;kd<3;kd++)vgeq[kd]=0.5*(vgeq[kd]+neighbor.cbe_rad_scratch[j].v_gas[kd]);}
            double veq=0;for(int kd=0;kd<3;kd++)veq+=(v_face_phys[kd]-vgeq[kd])*N_out[kd];const double beta_eq=veq/C_LIGHT_CODE_REDUCED;
            const double kappai=(local.CBE_Rad_rho>0)?(local.CBE_Rad_chi_a[kf]+local.CBE_Rad_chi_s[kf])/local.CBE_Rad_rho:0;
            const double kappaj=(rhoj>0)?(chiaj+chisj)/rhoj:0;
            cbe_rad_ugks_face_flux(ri,rj, inv_V_i_phys, inv_V_j_phys,
                N_out, dp_hat,
                ei_center,ej_center,
                beta_geom, beta_eq, C_LIGHT_CODE_REDUCED,
                local.CBE_Rad_rho, rhoj, kappai, kappaj, local.dtime, dt_j,
                kernel.r*scalars.common.cf_atime, S_i, S_j, ff, fs);
            for(int km=0;km<9;km++) accum.CBE_Rad_moments_dt[kf][kb][km] -= Face_Area_Norm * ff[km];
#ifdef RT_INFRARED
            if(kf == RT_FREQ_BIN_INFRARED) accum.CBE_Rad_IR_S_dt[kb] -= Face_Area_Norm * fs;
#endif
        }
        if(2.0*C_LIGHT_CODE_REDUCED > accum.AGS_vsig) accum.AGS_vsig = 2.0*C_LIGHT_CODE_REDUCED;
        if(Pj.TimeBin >= 0 && !scalars.TimeBinActive[Pj.TimeBin]
           && (All.Time > All.TimeBegin)
           && (WAKEUP * local.dtime < dt_j)) {
            const int wakeup_val = wakeup_flag_from_timebin(active.TimeBin);
            Kokkos::atomic_max(&Pj.wakeup, wakeup_val);
            if(need_wakeup) Kokkos::atomic_store(need_wakeup, 1);
            wakeup_sidecar_mark_device(wakeup_dirty, j);
        }
        return;
    }
#endif

    /* Atomic read of P[j].Vel before forming dv — SIDM may concurrently
     * mutate it via another thread's atomic_add. Matches legacy line 316. */
    for(int k = 0; k < 3; k++) {
        double Vel_j_k = Kokkos::atomic_load(&Pj.Vel[k]);
        kernel.dv[k] = local.Vel[k] - Vel_j_k;
        if(scalars.common.comoving_integration_on) {
            kernel.dv[k] += scalars.common.cf_hubble_a * kernel.dp[k]
                            / scalars.common.cf_a2inv;
        }
    }

#if defined(CBE_INTEGRATOR_OWN_MESH)
    const volatile int local_is_massive_cbe = CBE_INTEGRATOR_MASSIVE_DOES_TYPE(local.Type);
    const volatile int neighbor_is_massive_cbe = CBE_INTEGRATOR_MASSIVE_DOES_TYPE(Pj.Type);
    if(local_is_massive_cbe && neighbor_is_massive_cbe) {
        CbeFluxResult cbe_r = cbe_integrator_flux_compute_pair(
            local, j, P_base, kernel, accum, scalars.TimeBinActive);
        if(cbe_r.set_wakeup_j) {
            /* Wakeup: wakeup_flag_from_timebin(active.TimeBin) (positive), MAX
             * reverse-comm safe (legacy -1 sentinel silently dropped). */
            int wakeup_val = wakeup_flag_from_timebin(active.TimeBin);
            Kokkos::atomic_max(&Pj.wakeup, wakeup_val);
            if(need_wakeup) { Kokkos::atomic_store(need_wakeup, 1); }
            wakeup_sidecar_mark_device(wakeup_dirty, j);
        }
    }
#endif

#if defined(DM_FUZZY)
    dm_fuzzy_flux_compute_pair(local, j, P_base, kernel, accum);
#endif

#if defined(DM_SIDM)
    {
        SidmScatterResult sidm_r = sidm_core_flux_compute_pair(
            local, j, P_base, kernel, accum,
            scalars.TimeBinActive, scalars.rng_salt);
        if(sidm_r.scattered) {
            if(sidm_r.set_wakeup_j) {
                int wakeup_val = wakeup_flag_from_timebin(active.TimeBin);
                Kokkos::atomic_max(&Pj.wakeup, wakeup_val);
                if(need_wakeup) { Kokkos::atomic_store(need_wakeup, 1); }
                wakeup_sidecar_mark_device(wakeup_dirty, j);
            }
            /* The kick lands on Pj.Vel immediately, mid-loop, so a later pair
             * involving j scatters off the UPDATED velocity. That is required,
             * not incidental: SIDM scatter is a discrete Monte-Carlo collision
             * operator, and evaluating successive collisions against a snapshot
             * of the initial velocities would violate energy and momentum
             * conservation nonlinearly. The read-then-write of Pj.Vel is
             * therefore order-dependent by construction, which the
             * EpsilonAtomic tier below accepts; the read is an atomic load so
             * a concurrent kick from another lane is seen whole or not at all.
             * SIDM is validated by conservation and statistical checks (scatter
             * event count, wakeup activations, momentum/energy, snapshot vs IC),
             * never by per-field agreement against a suppressed-write pass. */
            for(int kv = 0; kv < 3; kv++) {
                Kokkos::atomic_add(&Pj.Vel[kv], (MyDouble)sidm_r.dv_sidm[kv]);
                Kokkos::atomic_add(&Pj.dp[kv],  (MyDouble)(sidm_r.dv_sidm[kv] * Pj.Mass));
            }
            Kokkos::atomic_add(&Pj.NInteractions, (long unsigned int)1);
        }
    }
#endif

    (void)P_base; (void)j; (void)need_wakeup; (void)wakeup_dirty;  /* may be unused under specific physics combos */
}


/* ============================================================================
 * AgsForceSpec — NeighborLoopSpec contract.
 * ========================================================================== */
struct AgsForceSpec {
    /* ====================================================================
     * PHYSICS BLOCK
     * ==================================================================== */

    static constexpr const char *loop_name = "ags_force";
#if (defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)) || (defined(CBE_INTEGRATOR_OWN_MESH) && (defined(OUTPUT_ADDITIONAL_RUNINFO) || defined(CBE_INTEGRATOR_OUTPUT_MOREINFO)))
    static constexpr bool writeback_writes_only_own_particle = false; /* coagulation claimant list and CBE step diagnostics append/observe host state serially */
#else
    static constexpr bool writeback_writes_only_own_particle = true;  /* apply_active_writeback writes only P[i]'s own fields */
#endif
    static constexpr ModeBEvalOMP modeb_eval_omp = ModeBEvalOMP::EpsilonAtomic; /* DM_SIDM reads the live Pj.Vel before its atomic kick, so scatters into one particle depend on their order at the level of the integration error, which is accepted; the RNG is counter-based and order-independent */

    /* The pair filter is r <= max(h_i,h_j), with or without SIDM (its
     * interaction probability sums the two kernels): a symmetric pair
     * predicate, so the neighbour pool must include j with h_j > h_i and
     * r > h_i (the symmetric search semantic). */
    static constexpr int                     search_mode        = MODE_B_SEARCH_SYMMETRIC;
    static constexpr unsigned int            neighbor_type_mask = 0xFFFFFFFFu;  /* per-subgroup override */
    /* AGS-force pair physics: h_j reach is P[j].AGS_KernelRadius for every type
     * (gas and non-gas).  Symmetric filter at ags_force_loop.h:296,304 reads
     * kernel.h_j = Pj.AGS_KernelRadius and rejects only r > max(h_i, h_j). */
    static constexpr mode_b_radius_policy_t  radius_policy      =
        MODE_B_RADIUS_GAS_AGS | MODE_B_RADIUS_NONGAS_AGS;

    static constexpr WritePattern   write_pattern   = WritePattern::ActiveReduceOnly;
    /* Multi-bm subgroups — same rationale as ags_density: a step-persistent
     * SIDX built for one type mask cannot be shared across subgroups with
     * different masks. Build a local SIDX per CSR each call. */
    static constexpr SidxCacheKind  sidx_cache_kind = SidxCacheKind::None;

    static bool is_active(int particle_index) {
        return AGSForce_isactive(particle_index) != 0;
    }

    /* Iterative-shaped wrapper for the multi-subgroup runner contract;
     * physics is single-pass (max_iters=1, after_iter always Converged).
     * Same wrapper pattern as mechfb / radfb_rp / dm_dispersion. */
    using IterControl       = Iterative;
    using IterScratch       = AgsForceIterScratch;
    using SupportsSubgroups = std::true_type;

    static constexpr int    max_iters                     = 1;
    static constexpr double mode_a_csr_buffer_factor      = 1.0;   /* fixed radius: no AdjustRadius, max_iters=1 */
    static constexpr bool   mode_a_rebuild_csr_every_iter = false;
    static constexpr bool   actives_partition_by_subgroup = true;

    using CallScalars   = AgsForceCallScalars;
    using ActiveData    = AgsForceActiveState;
    using AccumData     = AgsForceOut;
    using DeviceContext = AgsForceDeviceContext;

    struct NeighborData {
        struct particle_data *neighbor_particle;
        int                   j;            /* for flux helpers' (j, P) signature */
        struct particle_data *P_base;       /* = dctx.P */
        int                  *need_wakeup;
        WakeupDirtyDeviceView wakeup_dirty;        /* 2-level + queue wakeup dirty sidecar */
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
        CbeRadPacketScratch  *cbe_rad_scratch;
        int                   cbe_rad_scratch_capacity;
#endif
#if defined(DM_SIDM)
#endif
    };

    /* Host-only packet scratch is fetched when the DeviceContext is populated,
     * after any Mode-A ghost import may have grown it. */
    struct Aux {};

    static constexpr bool uses_ghost_write_detector = true;
    static constexpr bool uses_ghost_writeback      = true;
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    static constexpr bool writes_neighbour_mass = true;
#endif
    static constexpr bool writes_neighbour_motion = true;   /* the self-interaction scatter kicks the neighbour */

    /* ghost_write_detector_begin/end: runner default (loop_name = "ags_force"). */
    static void ghost_writeback_begin      (const neighbor_loop_args&,
                                             const NeighborLoopPlan&);
    static void ghost_writeback_end        (const neighbor_loop_args&,
                                             const NeighborLoopPlan&);

    /* Per-active and per-call hooks (host). */
    static double      search_radius(const neighbor_loop_args& args,
                                      int active_slot, int i);
    static CallScalars populate_call_scalars(const neighbor_loop_args& args);

    static void populate_device_context(const neighbor_loop_args& args, DeviceContext& ctx);
    static void cleanup_device_context (const neighbor_loop_args& args, DeviceContext& ctx);

    KOKKOS_INLINE_FUNCTION
    static int active_subgroup_key(const DeviceContext& ctx, int i,
                                    const CallScalars& scalars)
    {
        /* Partition key matches the caller's bitmask_groups partition. Mirror
         * of ags_gravity_kernel_shared_BITFLAG (ags_rkern.cc) inlined here as
         * device-callable logic — the named function is host-only and reading
         * bare P[] / All.* from inside a __host__ __device__ inline triggers
         * #20094-D + #20011-D. Same pattern + branches as
         * AgsDensitySpec::active_subgroup_key (gravity/ags_density_loop.h).
         * Reads Type via ctx.particle_type(i) and ComovingIntegrationOn via
         * scalars.common.comoving_integration_on. */
        const short int t = ctx.particle_type(i);

#ifdef ADAPTIVE_GRAVSOFT_FORALL
        if(!((1 << t) & (ADAPTIVE_GRAVSOFT_FORALL))) { return 0; }
#endif

#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
        const volatile int is_rad_packet = CBE_INTEGRATOR_RAD_DOES_TYPE(t);
        if(is_rad_packet) { return CBE_INTEGRATOR_RADIATION_PARTICLETYPES; }
#endif
#ifdef CBE_INTEGRATOR_OWN_MESH
        const volatile int is_massive_cbe = CBE_INTEGRATOR_MASSIVE_DOES_TYPE(t);
        if(is_massive_cbe) { return (1 << t); }
#endif
#if defined(CBE_INTEGRATOR) && defined(DM_SIDM)
        if((1 << t) & (DM_SIDM)) { return DM_SIDM; }
#endif

#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
        if(!((1 << t) & (ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION))) {
            return ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION;
        }
#endif

        if(t == 0) { return 1; }

#if (ADAPTIVE_GRAVSOFT_FORALL & 32) && defined(SINK_PARTICLES)
        if(t == 5) { return 1; }
#endif

#if defined(GALSF) && ( (ADAPTIVE_GRAVSOFT_FORALL & 16) || (ADAPTIVE_GRAVSOFT_FORALL & 8) || (ADAPTIVE_GRAVSOFT_FORALL & 4) )
        if(scalars.common.comoving_integration_on) {
            if(t == 4) { return 17; }       /* 2^0 + 2^4 */
        } else {
            if((t == 4) || (t == 2) || (t == 3)) { return 29; }  /* 2^0 + 2^2 + 2^3 + 2^4 */
        }
#endif

#if !defined(CBE_INTEGRATOR) && defined(DM_SIDM)
        if((1 << t) & (DM_SIDM)) { return DM_SIDM; }
#endif

#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
        return (1 << t);
#endif

        return 0;
    }

    /* Fill ActiveData[slot] on device. Reads directly from ctx.P[i] — no
     * host-staged per-active local UVM (same simplification ags_density
     * adopted). */
    KOKKOS_INLINE_FUNCTION
    static ActiveData load_active(const DeviceContext& dctx,
                                   int /*active_slot*/, int i,
                                   double h_search,
                                   const CallScalars& scalars)
    {
        ActiveData a;
        a.pos[0] = (double)dctx.P[i].Pos[0];
        a.pos[1] = (double)dctx.P[i].Pos[1];
        a.pos[2] = (double)dctx.P[i].Pos[2];
        a.h_search = h_search;
        a.TimeBin  = dctx.P[i].TimeBin;
        (void)scalars;
        a.origin_local_idx = i;
        a.origin_rank      = -1;

        AgsForceLocalIn& L = a.local;
        L.Mass             = dctx.P[i].Mass;
        L.AGS_KernelRadius = (double)dctx.P[i].AGS_KernelRadius;
        L.Pos              = a.pos;
#if defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
        const volatile int active_is_rad = CBE_INTEGRATOR_RAD_DOES_TYPE(dctx.P[i].Type);
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH)
        /* In a CBE build local.Vel IS the CBE bulk velocity; load the PREDICTED
         * (drifted) value so the flux reconstructs the cell at the substep time
         * rather than its stale begin-of-step state. DM_SIDM — the only other
         * consumer of local.Vel in this loop (kernel.dv, which the CBE flux does
         * not use) — is mutually exclusive with CBE_INTEGRATOR. */
        for(int k=0;k<3;k++)
            L.Vel[k] = active_is_rad ? (double)dctx.P[i].Vel[k] : (double)dctx.P[i].CBE_VelPred[k];
#elif defined(CBE_INTEGRATOR_RAD_OWN_MESH)
        L.Vel[0] = (double)dctx.P[i].Vel[0];
        L.Vel[1] = (double)dctx.P[i].Vel[1];
        L.Vel[2] = (double)dctx.P[i].Vel[2];
#else
        L.Vel[0] = (double)dctx.P[i].Vel[0];
        L.Vel[1] = (double)dctx.P[i].Vel[1];
        L.Vel[2] = (double)dctx.P[i].Vel[2];
#endif
        L.Type   = dctx.P[i].Type;
        L.dtime  = get_particle_timestep_in_physical(i, dctx.P);
#if defined(AGS_FACE_CALCULATION_IS_ACTIVE)
        L.V_i = get_particle_volume_ags_P(i, dctx.P);
        for(int a1 = 0; a1 < 3; a1++) for(int b = 0; b < 3; b++) L.NV_T[a1][b] = dctx.P[i].NV_T[a1][b];
#endif
#if defined(DM_FUZZY)
        L.AGS_Gradients_Density = dctx.P[i].AGS_Gradients_Density;
        for(int a1 = 0; a1 < 3; a1++) for(int b = 0; b < 3; b++)
            L.AGS_Gradients2_Density[a1][b] = dctx.P[i].AGS_Gradients2_Density[a1][b];
        L.AGS_Numerical_QuantumPotential = dctx.P[i].AGS_Numerical_QuantumPotential;
#if (DM_FUZZY > 0)
        L.AGS_Psi_Re = dctx.P[i].AGS_Psi_Re_Pred * dctx.P[i].AGS_Density / dctx.P[i].Mass;
        L.AGS_Gradients_Psi_Re = dctx.P[i].AGS_Gradients_Psi_Re;
        for(int a1 = 0; a1 < 3; a1++) for(int b = 0; b < 3; b++)
            L.AGS_Gradients2_Psi_Re[a1][b] = dctx.P[i].AGS_Gradients2_Psi_Re[a1][b];
        L.AGS_Psi_Im = dctx.P[i].AGS_Psi_Im_Pred * dctx.P[i].AGS_Density / dctx.P[i].Mass;
        L.AGS_Gradients_Psi_Im = dctx.P[i].AGS_Gradients_Psi_Im;
        for(int a1 = 0; a1 < 3; a1++) for(int b = 0; b < 3; b++)
            L.AGS_Gradients2_Psi_Im[a1][b] = dctx.P[i].AGS_Gradients2_Psi_Im[a1][b];
#endif
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH)
        /* Load PREDICTED moments (drifted to the substep time); the flux
         * reconstructs i's cell from these instead of the stale conserved row. */
        for(int m = 0; m < CBE_INTEGRATOR_NBASIS; m++)
            for(int k = 0; k < CBE_INTEGRATOR_NMOMENTS; k++)
                L.CBE_basis_moments[m][k] = active_is_rad ? 0 : dctx.P[i].CBE_basis_moments_pred[m][k];
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
        const bool have_active_cbe_scratch=active_is_rad&&dctx.cbe_rad_scratch&&i<dctx.cbe_rad_scratch_capacity;
        L.CBE_Rad_rho=0;for(int kd=0;kd<3;kd++)L.CBE_Rad_v_gas[kd]=0;for(int kf=0;kf<N_RT_FREQ_BINS;kf++){L.CBE_Rad_chi_a[kf]=0;L.CBE_Rad_chi_s[kf]=0;}
        for(int kf=0;kf<N_RT_FREQ_BINS;kf++)
            for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++)
                for(int km=0;km<9;km++)
                    L.CBE_Rad_moments_pred[kf][kb][km] = active_is_rad ? dctx.P[i].CBE_Rad_moments_pred[kf][kb][km] : 0;
        if(have_active_cbe_scratch) {
            L.CBE_Rad_rho=dctx.cbe_rad_scratch[i].rho;
            for(int kd=0;kd<3;kd++) L.CBE_Rad_v_gas[kd]=dctx.cbe_rad_scratch[i].v_gas[kd];
            for(int kf=0;kf<N_RT_FREQ_BINS;kf++) {L.CBE_Rad_chi_a[kf]=dctx.cbe_rad_scratch[i].chi_a[kf];L.CBE_Rad_chi_s[kf]=dctx.cbe_rad_scratch[i].chi_s[kf];}
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
            for(int kf=0;kf<N_RT_FREQ_BINS;kf++)for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++)for(int km=0;km<9;km++)for(int kd=0;kd<3;kd++)L.CBE_Rad_gradients[kf][kb][km][kd]=dctx.cbe_rad_scratch[i].grad[kf][kb][km][kd];
#endif
        }
#ifdef RT_INFRARED
        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) L.CBE_Rad_IR_S_pred[kb] = active_is_rad ? dctx.P[i].CBE_Rad_IR_S_pred[kb] : 0;
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
        if(have_active_cbe_scratch) for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++)for(int kd=0;kd<3;kd++)L.CBE_Rad_IR_S_gradients[kb][kd]=dctx.cbe_rad_scratch[i].grad_s[kb][kd];
#endif
#endif
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH) && defined(CBE_INTEGRATOR_WITHGRADIENTS)
        /* By-value snapshot of the persistent gradient row for Mode-B-safe
         * envelope transit (invariant I2). The flux body reads
         * local.Gradients_CBE_basis_moments for i's contribution to
         * Q_face; for j it reads P[j].Gradients_CBE_basis_moments directly
         * (natural P[] ghost import). */
        for(int m = 0; m < CBE_INTEGRATOR_NBASIS; m++)
            for(int k = 0; k < CBE_INTEGRATOR_NMOMENTS; k++)
                for(int d = 0; d < 3; d++) {
                    L.Gradients_CBE_basis_moments[m][k][d] =
                        active_is_rad ? 0 : dctx.P[i].Gradients_CBE_basis_moments[m][k][d];
                    L.Gradients_CBE_basis_moments_prev[m][k][d] =
                        active_is_rad ? 0 : dctx.P[i].Gradients_CBE_basis_moments_prev[m][k][d];
                }
#endif
#if defined(DM_SIDM)
        L.dtime_sidm = dctx.P[i].dtime_sidm;
        L.ID         = dctx.P[i].ID;
#endif
#if defined(GRAIN_COLLISIONS) || (defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_COLLISIONS)) || (defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7))
        L.Grain_Size = (double)dctx.P[i].Grain_Size;
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7)
        for(int gs = 0; gs < GRAIN_NUM_SPECIES; gs++)
            L.Composition[gs] = (double)dctx.P[i].Composition[gs];
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
        /* Read once per pass, before any pair of it runs (Mode A stages every active before its kernel; Mode B
           builds its own actives before the drift and receives peers' frozen; this symmetric loop never runs Mode D), so
           an absorber that loses its own claim mid-pass still counts as claimed. */
        L.coag_token   = gizmo_claim_token(scalars.this_task, i);
        L.coag_blocked = (dctx.P[i].Grain_CoagClaim != 0) ? 1 : 0;
#endif
        return a;
    }

    KOKKOS_INLINE_FUNCTION
    static void zero_accum(AccumData& accum) {
        for(size_t b = 0; b < sizeof(accum); b++) ((char*)&accum)[b] = 0;
#if defined(DM_SIDM)
        /* MIN-merge sentinel: any neighbor producing dtime_sidm < this will
         * pull it down; apply_active_writeback then MIN-applies against the
         * preamble-seeded P[i].dtime_sidm = 10*dtime. */
        accum.dtime_sidm = MAX_REAL_NUMBER;
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7)
        /* Multiplicative identity for erosion-fraction accumulation. */
        accum.Grain_DeltaErosionFrac = 1.0;
#endif
    }

    KOKKOS_INLINE_FUNCTION
    static NeighborData load_neighbor(const DeviceContext& dctx,
                                       int j,
                                       const IdentitySidecar& /*id*/,
                                       const ActiveData& /*active*/)
    {
        NeighborData n;
        n.neighbor_particle = &dctx.P[j];
        n.j                 = j;
        n.P_base            = dctx.P;
        n.need_wakeup       = dctx.need_wakeup_uvm;
        n.wakeup_dirty      = dctx.wakeup_dirty;
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
        n.cbe_rad_scratch   = dctx.cbe_rad_scratch;
        n.cbe_rad_scratch_capacity = dctx.cbe_rad_scratch_capacity;
#endif
#if defined(DM_SIDM)
#endif
        return n;
    }

    KOKKOS_INLINE_FUNCTION
    static void pair_kernel(const ActiveData& active,
                             const NeighborData& neighbor,
                             AccumData& accum,
                             NoScatter& /*scatter*/,
                            const CallScalars& cs)
    {
        ags_force_pair_kernel_body(active, cs, neighbor, accum);
    }

    /* after_iter — single-pass shape: always Converged at iter 0. */
    static IterResult after_iter(const AfterIterContext<AgsForceSpec>& ctx,
                                  const AccumData& /*accum*/) {
        return IterResult{IterStatus::Converged, ctx.h_search_current};
    }

    static void apply_active_writeback(const neighbor_loop_args& args,
                                        int active_slot, int i,
                                        const AccumData& accum);

    /* merge_accum — per-field op MUST match pair_kernel writes. Nothing checks
     * the two against each other at runtime, so drift between them is silent.
     * Adding a new accumulator field = ONE LINE under its physics flag's #ifdef. */
    KOKKOS_INLINE_FUNCTION
    static void merge_accum(AccumData& local_accum, const AccumData& peer_accum)
    {
#define ACCUM_ADD(field)         local_accum.field += peer_accum.field;
#define ACCUM_ADD_ARRAY(field, N) for(int k = 0; k < (N); k++) local_accum.field[k] += peer_accum.field[k];
#define ACCUM_MIN(field)         if(peer_accum.field < local_accum.field) local_accum.field = peer_accum.field;
#define ACCUM_MAX(field)         if(peer_accum.field > local_accum.field) local_accum.field = peer_accum.field;
#define ACCUM_MUL(field)         local_accum.field *= peer_accum.field;

#ifdef AGS_ZETA_IN_FORCE
        ACCUM_ADD(AGS_zeta)
#endif
#if defined(DM_SIDM)
        ACCUM_ADD_ARRAY(sidm_kick, 3)
        ACCUM_MIN(dtime_sidm)
        ACCUM_ADD(si_count)
#endif
#ifdef DM_FUZZY
        ACCUM_ADD_ARRAY(acc, 3)
        ACCUM_ADD(AGS_Dt_Numerical_QuantumPotential)
#if (DM_FUZZY > 0)
        ACCUM_ADD(AGS_Dt_Psi_Re)
        ACCUM_ADD(AGS_Dt_Psi_Im)
        ACCUM_ADD(AGS_Dt_Psi_Mass)
#endif
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
        ACCUM_MAX(AGS_vsig)
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH)
        for(int k1 = 0; k1 < CBE_INTEGRATOR_NBASIS; k1++) {
            for(int k2 = 0; k2 < CBE_INTEGRATOR_NMOMENTS; k2++) {
                local_accum.CBE_basis_moments_dt[k1][k2]  += peer_accum.CBE_basis_moments_dt[k1][k2];
                local_accum.CBE_basis_out_rate_dt[k1][k2] += peer_accum.CBE_basis_out_rate_dt[k1][k2];
            }
        }
#if defined(OUTPUT_ADDITIONAL_RUNINFO) || defined(CBE_INTEGRATOR_OUTPUT_MOREINFO)
        ACCUM_MAX(cbe_face_residual_max)
        ACCUM_ADD(cbe_face_residual_sum)
        ACCUM_ADD(cbe_bracket_fail_count)
        ACCUM_ADD(cbe_recon_rho_clamp_count)
        ACCUM_ADD(cbe_recon_S_clamp_count)
        ACCUM_ADD(cbe_pairing_free_slot_count)
#if defined(CBE_INTEGRATOR_WITHGRADIENTS)
        ACCUM_ADD(cbe_grad_nonfinite_count)
#endif
#endif
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
        for(int kf=0;kf<N_RT_FREQ_BINS;kf++)
            for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++)
                for(int km=0;km<9;km++)
                    local_accum.CBE_Rad_moments_dt[kf][kb][km] += peer_accum.CBE_Rad_moments_dt[kf][kb][km];
#ifdef RT_INFRARED
        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) local_accum.CBE_Rad_IR_S_dt[kb] += peer_accum.CBE_Rad_IR_S_dt[kb];
#endif
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7)
        ACCUM_ADD(Grain_DeltaCoagMass)
        ACCUM_ADD_ARRAY(Grain_DeltaCoag_CompositionMass, GRAIN_NUM_SPECIES)
        /* Multiplicative — peer factor composes with local factor. */
        ACCUM_MUL(Grain_DeltaErosionFrac)
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
        ACCUM_ADD(Grain_CoagClaims)
#endif

#undef ACCUM_ADD
#undef ACCUM_ADD_ARRAY
#undef ACCUM_MIN
#undef ACCUM_MAX
#undef ACCUM_MUL
        (void)local_accum; (void)peer_accum;
    }

    /* ====================================================================
     * ENGINE APPARATUS
     * ==================================================================== */
    using ScatterData    = NoScatter;
    using IdentityFields = NoIdentity;

};

/* `extern template` declaration so call sites bind to the explicit instantiation
 * in mesh/neighbor_loop_runner.cc rather than triggering implicit instantiation
 * (which fails because the runner template body is not visible in this header).
 * Same pattern other Specs rely on — paired with the matching
 * `template void run_neighbor_loop_iterative<AgsForceSpec>(...)` in
 * mesh/neighbor_loop_runner.cc. */
extern template void run_neighbor_loop_iterative<AgsForceSpec>(
    const neighbor_loop_args_iterative&);

#endif /* AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE */
#endif /* AGS_FORCE_LOOP_H */
