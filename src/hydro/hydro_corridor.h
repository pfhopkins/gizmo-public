/* hydro/hydro_corridor.h — hydro corridor mode-decision + lifecycle.
 *
 * The hydro corridor is the block of neighbor-loop work spanning density()
 * through hydro_force() whose downstream consumers share the symmetric
 * gas-gas neighbor topology: cellcorrections, gradients and hydro_force
 * always, plus dynamic_diff_vel_calc and dynamic_diff_calc under
 * TURB_DIFF_DYNAMIC.
 * Across this span, positions, KernelRadius, active membership, and the
 * ghost set are invariant: no drift/kick occurs inside the span,
 * KernelRadius is frozen by force_update_hmax() before the first consumer,
 * ActiveParticleList is frozen at step entry, and the ghost set is a
 * function of the former. The one exception is gas cells driven to
 * Mass<=0 mid-span (sink swallow, full SF conversion); consumers guard on
 * Mass>0 and merge_split removes eliminated elements. What DOES change mid-span is ghost FIELD VALUES
 * (cellcorrections writes owner-side Volume_1 that gradients consume;
 * gradients produce CellP.Gradients that hydro_force needs on ghost copies).
 * Sequence in core/accel.cc::compute_hydro_densities_and_forces:
 *
 *   ---- MODE-DECISION ENTRY: gizmo_hydro_corridor_decide_mode() ----
 *       (BEFORE density(). density/ags_density run through the iterative
 *        runner with their own per-call dispatch; the corridor mode does
 *        not steer them.)
 *   density() / ags_density()                  [iterative runner, owns its
 *                                               own iterative CSR — NOT the
 *                                               corridor's shared symmetric
 *                                               gas CSR]
 *   force_update_hmax()                        [tree update; freezes
 *                                               KernelRadius for the rest
 *                                               of the corridor]
 *   rt_source_injection / opacity_interp /
 *     compute_stellar_feedback                 [each runs its own neighbor
 *                                               loop and so its own ghost
 *                                               import, which tears down the
 *                                               single global ghost pool;
 *                                               kept ABOVE the corridor so
 *                                               they cannot tear its pool]
 *   ---- TOPOLOGY BEGIN: gizmo_hydro_corridor_begin() ----
 *       (AFTER density()+force_update_hmax() and after the loops above,
 *        BEFORE cellcorrections: the one place the corridor's shared
 *        symmetric gas CSR is built)
 *   cellcorrections_calc()                     [corridor consumer]
 *   dynamic_diff_vel_calc()                    [TURB_DIFF_DYNAMIC; corridor
 *                                               consumer. Refreshes ghost
 *                                               values first under
 *                                               HYDRO_VOLUME_CORRECTIONS,
 *                                               which dirties Density above]
 *   hydro_gradient_calc()                      [corridor consumer]
 *   mg_gradient_correction_calc()              [MHD_MODIFIED_GRADIENT]
 *   selfshield_local_incident_uv_flux()        [local-only; no ghost reads]
 *   special_rt_feedback_injection()            [local-only; corridor-aware]
 *   dynamic_diff_calc()                        [TURB_DIFF_DYNAMIC; corridor
 *                                               consumer. Refreshes ghost
 *                                               values first: gradients
 *                                               rewrites Velocity_hat, which
 *                                               its pair kernel reads]
 *   hydro_force()                              [corridor consumer —
 *                                               closes the corridor]
 *   ---- CORRIDOR EXIT: gizmo_hydro_corridor_end() ----
 *
 * This file owns the step-scoped mode state, the mode decision logic, and
 * the shared CSR lifecycle + topology guardrails.
 *
 * Written by Philip F. Hopkins (phopkins@caltech.edu) for GIZMO. */

#ifndef HYDRO_CORRIDOR_H
#define HYDRO_CORRIDOR_H

#include <stdint.h>
#include <string.h>
#include <vector>

enum class GizmoHydroCorridorMode : int {
    UNSET  = 0,   /* outside the corridor; never observed by a consumer */
    MODE_A = 1,   /* large-N adaptive: corridor consumers should pick Mode A */
    MODE_B = 2,   /* tiny-N adaptive: corridor consumers should pick Mode B */
};

/* Decide the corridor mode for the current step. Called once per step from
 * core/accel.cc::compute_hydro_densities_and_forces just before density().
 *
 * Decision priority (highest first):
 *   1. TRANSPORT_SUBCYCLE builds require the shared CSR every step -> Mode A.
 *   2. adaptive: Mode B iff sum>0 && sum<=TS && max<=TM, where the summed and
 *      per-rank-max active-gas counts are compared against the optional
 *      NeighborLoopModeBThreshold{Sum,Max} parameters if set (<= 0 forces
 *      Mode A), otherwise the built-in corridor defaults. */
void gizmo_hydro_corridor_decide_mode(void);

/* MHD_MODIFIED_GRADIENT: whether this step runs the global MG solve, decided once
 * per step by gizmo_hydro_corridor_decide_mode (which also sets All.Flag_SkipMGSolve,
 * so the gradients and hydro passes of the step read one consistent choice). An MG
 * step always runs Mode A. The MG graph spans every gas cell, so on an MG step where
 * not all gas is active, the local gas is drifted to the current time and every
 * corridor ghost import uses every local gas cell as a query (mg_needs_all_gas).
 * Both are false outside the corridor span and in builds without MG. */
bool gizmo_hydro_corridor_mg_step(void);
bool gizmo_hydro_corridor_mg_needs_all_gas(void);

/* Import the corridor's gas ghost pool: the neighbourhood of the active gas, or of
 * every local gas cell when gizmo_hydro_corridor_mg_needs_all_gas(). Every corridor
 * import goes through here, the fail-closed re-import included, so a re-import can
 * never shrink the MG graph. Requires no ghosts materialized (callers clean up first). */
void gizmo_hydro_corridor_import_gas_ghosts(double safety, int allow_compact = 0);

/* Read the current corridor mode. Returns UNSET when called outside the
 * corridor span (before decide_mode or after end). */
GizmoHydroCorridorMode gizmo_hydro_corridor_get_mode(void);

/* Begin the corridor's shared topology for this step.
 *
 * Called from core/accel.cc::compute_hydro_densities_and_forces AFTER the
 * pre-corridor loops that own their own ghost imports (RT source injection,
 * gas-grain opacity interpolation, stellar feedback) and BEFORE the first
 * corridor consumer. Placing it after those loops is what stops them tearing
 * the pool this call builds.
 *   MODE_A (any rank count): imports the gas ghost pool (NTask>1) and builds
 *     the shared active-index list + symmetric gas CSR once; consumers
 *     (see the list at the top of this file) consume the CSR via
 *     gizmo_hydro_corridor_external_csr() under the runner's
 *     caller-owned-pool contract (the runner skips its own ghost
 *     import/cleanup — see neighbor_loop_runner.h GHOST-POOL OWNERSHIP).
 *     Mid-span ghost staleness is handled by
 *     gizmo_hydro_corridor_refresh_ghost_values() below, which with
 *     gizmo_hydro_corridor_revalidate_ghost_pool() are the ONLY functions
 *     that may rebuild + republish the corridor CSR view.
 *   MODE_B: builds ONLY the shared active-index list (the request-driven
 *     walkers' row source) and dematerializes leftover ghosts — no import,
 *     no CSR, no arena work.
 *   UNSET: no-op (decide_mode wasn't called — defensive).
 *
 * Publish gating (Mode A): the CSR view is published only when the runner's
 * ownership contract can be satisfied — at NTask>1 that requires a LIVE
 * ghost pool (ghost_pool_is_live()); when no import ran (zero active gas
 * globally), nothing is published and consumers take their nothing-to-do
 * paths.
 * Lifetime: the underlying gizmo_sym_* globals are freed by
 * gizmo_hydro_cleanup_symlist_and_ghosts() after hydro_force();
 * gizmo_hydro_corridor_end() only clears the corridor's file-static
 * pointer view (no extra free). */
void gizmo_hydro_corridor_begin(void);

/* Refresh ghost field values mid-corridor. A refresh is a temporal
 * checkpoint, not a field-selective update: it re-packs whole owner structs
 * along fixed provenance, so the question at each call site is only "has an
 * owner field that a LATER neighbour-side reader consumes been written since
 * the last pack?". The stages, and what each protects:
 *   "pre_diff_vel"     — cellcorrections rewrote Density, which the turbulent
 *                        velocity filter reads on neighbours. HYDRO_VOLUME_
 *                        CORRECTIONS only; nothing else dirties it there.
 *   "pre_gradients"    — cellcorrections' Volume_1/Density, and under
 *                        TURB_DIFF_DYNAMIC the velocity filter's Norm_hat and
 *                        Velocity_bar.
 *   "mhd_cg_iter"      — slope-limited fields between gradient iterations.
 *   "pre_mg"           — CellP.Gradients.B, which the MG matrix right-hand side
 *                        reads on neighbours. MG steps only.
 *   "pre_dyndiff"      — gradients rewrote Velocity_hat, which the dynamic
 *                        diffusion pair kernel reads on neighbours.
 *                        TURB_DIFF_DYNAMIC only, first iteration only.
 *   "pre_hydro_force"  — CellP.Gradients.
 * No-op unless the corridor published a
 * Mode-A CSR view. With gizmo_hydro_corridor_revalidate_ghost_pool (below,
 * which shares its full path), THE ONLY function that may rebuild and
 * republish the corridor CSR. Two paths:
 *   FAST — when the live ghost pool is the very import the CSR was built
 *   from (import-epoch match): value-only in-place refresh via
 *   ghost_refresh_values(); slot identity preserved by construction, CSR
 *   and provenance untouched.
 *   FULL (fail-closed fallback) — pool torn down by an intervening loop's
 *   own ghost lifecycle, epoch mismatch, or any refresh-guard failure:
 *   full teardown + re-import + CSR rebuild + REPUBLISH with new
 *   offsets/neighbors pointers.
 * Because a refresh MAY republish, consumers must RE-FETCH
 * gizmo_hydro_corridor_external_csr() after every refresh (gradients: once
 * per MHD-CG iteration), never cache the view across a refresh.
 * `stage` is a short diagnostic label ("pre_gradients", "mhd_cg_iter",
 * "pre_hydro_force"). */
struct ghost_compact_record;
void gizmo_hydro_corridor_refresh_ghost_values(const char *stage);
/* Compact variant of gizmo_hydro_corridor_refresh_ghost_values: on the in-place
 * fast path (live pool matches corridor epoch), ships only the fields packed by
 * `rec` via ghost_refresh_values_compact(rec). Any guard failure or epoch
 * mismatch still fails closed to the full rebuild + republish path. */
void gizmo_hydro_corridor_refresh_ghost_values_compact(const char *stage, const struct ghost_compact_record *rec);
/* Active-gas-filtered compact variant for stages where only active gas cells were
 * written since the last corridor sync (e.g. gradients / pre_hydro_force / mhd_cg_iter).
 * On partial steps (All.HighestActiveTimeBin < All.HighestOccupiedTimeBin), exchanges
 * only active gas slots (P[slot].Type == 0 && TimeBinActive[P[slot].TimeBin]), whose
 * Type and TimeBin are invariant across the corridor span and identical on sender and
 * receiver; on full steps, runs the unfiltered compact refresh with zero filter scan. */
void gizmo_hydro_corridor_refresh_ghost_values_compact_active_gas(const char *stage, const struct ghost_compact_record *rec);

/* For a call site where no owner field a later neighbour-side reader consumes
 * can have been written since the pool was packed: re-import (the FULL path
 * above) only if the live pool is no longer the corridor's own import, and
 * otherwise ship nothing. Collective, like the refresh. */
void gizmo_hydro_corridor_revalidate_ghost_pool(const char *stage);

/* Accessor for downstream corridor consumers. Returns a non-null pointer
 * iff gizmo_hydro_corridor_begin populated a usable Mode-A CSR for this
 * corridor span. nullptr otherwise: Mode B consumers use the corridor-built
 * active list (request-driven, no CSR); Mode A with active gas and no view
 * is a sequencing bug the consumers abort on (the quiet rebuild-your-own
 * fallback is retired). */
struct nlr_external_csr;
const nlr_external_csr * gizmo_hydro_corridor_external_csr(void);

/* The shared symmetric gas list (gizmo_sym_*) as a caller-built list for the runner; the corridor
 * publishes one, the transport sub-steps build their own. query_radii is resized and filled here. */
struct gpu_neighbor_list_t;
void gizmo_sym_external_csr_view(nlr_external_csr *csr, std::vector<double> &query_radii, const char *owner_name,
                                 const struct gpu_neighbor_list_t *device, int n_rows);

/* The same published view as plain arrays, for consumers that do not include the
 * runner header (the MG solve), with the device copy built with it (*device has no
 * neighbours when none was kept). Returns false when no view is published. The
 * arrays are the corridor's; re-fetch after every refresh. */
struct gpu_neighbor_list_t;
bool gizmo_hydro_corridor_csr_arrays(const int **rows, int *n_rows, const int64_t **offsets, const int **neighbors,
                                     const struct gpu_neighbor_list_t **device);

/* Tear down the corridor at the end of hydro work for this step. Resets
 * the mode to UNSET so any unexpected read between steps is detectable.
 * Also clears the corridor's file-static external_csr view (does NOT
 * free gizmo_sym_*; that stays with gizmo_hydro_cleanup_symlist_and_ghosts). */
void gizmo_hydro_corridor_end(void);

/* GPU-resident active gas counter for device-in-place particle storage.
 * Implemented in hydro_force_loop.cc (a GPU TU); returns 1 if computed on GPU. */
int hydro_corridor_count_active_gas_gpu(const int *active_list, int n_act,
                                        long long *out_gas_with_mass,
                                        long long *out_gas_all);

/* Query-radius gather (gsl_safety * P[active[aa]].KernelRadius) on GPU in HBM. */
int hydro_corridor_gather_query_radii_gpu(const int *active_list, const int *dev_active,
                                          int n_rows, double safety, double *out_radii);

/* Byte size of pre_hydro_force_ghost_payload (0 when compact pre-hydro refresh is disabled). */
size_t hydro_corridor_pre_hydro_force_payload_bytes(void);

#if !defined(HYDRO_SPH) && \
    !defined(HYDRO_VOLUME_CORRECTIONS) && \
    !defined(MHD_MODIFIED_GRADIENT) && \
    !defined(KERNEL_CRK_FACES) && \
    !defined(CBE_INTEGRATOR_ON_GAS_MESH) && \
    !defined(SOLID_OWN_VELOCITY_GRADIENT) && \
    !defined(CHIMES) && \
    !defined(CHIMES_TURB_DIFF_IONS) && \
    !defined(SHEARING_BOX) && \
    !defined(BOX_SHEARING) && \
    !defined(RT_EVOLVE_INTENSITIES) && \
    !(defined(RT_SOLVER_EXPLICIT) && !defined(RT_EVOLVE_FLUX) && defined(RT_RADPRESSURE_IN_HYDRO)) && \
    !(defined(GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION) && defined(RADTRANSFER)) && \
    !(defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES) && (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4))
#define HYDRO_CORRIDOR_COMPACT_IMPORT 1

/* SSOT POD wire payload for compact hydro-corridor initial ghost import (~984 B vs 3,008 B
 * full P+CellP on caar). Shared verbatim by host hydro_corridor.cc and GPU-direct
 * hydro_force_loop.cc so host-staged and GPU-direct peers exchange bit-identical bytes. */
struct corridor_import_payload {
    decltype(particle_data::Pos) Pos;
    decltype(particle_data::Mass) Mass;
    decltype(particle_data::KernelRadius) KernelRadius;
    decltype(particle_data::Ti_current) Ti_current;
    decltype(particle_data::dt_step) dt_step;
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    decltype(particle_data::TimestepDilationFactor) TimestepDilationFactor;
#endif
#ifdef HYDRO_MESHLESS_FINITE_MASS
    decltype(particle_data::DrkernNgbFactor) DrkernNgbFactor;
#endif
#if defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME))
    decltype(particle_data::Metallicity) Metallicity;
#endif
#if defined(SINK_WIND_SPAWN) || defined(BOX_BND_PARTICLES)
    decltype(particle_data::ID) ID;
#endif
    decltype(gas_cell_data::Density) Density;
    decltype(gas_cell_data::Pressure) Pressure;
    decltype(gas_cell_data::VelPred) VelPred;
    decltype(gas_cell_data::NV_T) NV_T;
    decltype(gas_cell_data::ConditionNumber) ConditionNumber;
    decltype(gas_cell_data::MaxSignalVel) MaxSignalVel;
    decltype(gas_cell_data::Gradients) Gradients;
#ifdef GENERAL_RELATIVITY
    decltype(gas_cell_data::gr) gr;
#endif
#if !defined(HYDRO_KERNEL_SURFACE_VOLCORR) && !defined(EOS_ELASTIC)
    decltype(gas_cell_data::FaceClosureError) FaceClosureError;
#endif
    decltype(gas_cell_data::InternalEnergyPred) InternalEnergyPred;
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)
    decltype(gas_cell_data::CompositionType) CompositionType;
#endif
#ifdef EOS_CARRIES_YE
    decltype(gas_cell_data::Ye) Ye;
#endif
#ifdef EOS_CARRIES_ABAR
    decltype(gas_cell_data::Abar) Abar;
#endif
#ifdef EOS_ANEOS
    decltype(gas_cell_data::PhaseID) PhaseID;
#endif
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS) || defined(EOS_HELMHOLTZ)
    decltype(gas_cell_data::Temperature) Temperature;
#endif
#ifdef EOS_ELASTIC
    decltype(gas_cell_data::Elastic_Stress_Tensor_Pred) Elastic_Stress_Tensor_Pred;
    decltype(gas_cell_data::RecentYieldMemory) RecentYieldMemory;
#ifdef EOS_ELASTIC_MELT
    decltype(gas_cell_data::StrengthFractionPred) StrengthFractionPred;
#endif
#ifdef EOS_DAMAGE_POROSITY
    decltype(gas_cell_data::Damage) Damage;
    decltype(gas_cell_data::Distention) Distention;
    decltype(gas_cell_data::ActiveCracks) ActiveCracks;
#if ((EOS_DAMAGE_POROSITY) & 1)
    decltype(gas_cell_data::TensileFlawsPerMass) TensileFlawsPerMass;
#endif
#endif
#endif
#if defined(MAGNETIC) || defined(HYDRO_MESHLESS_FINITE_VOLUME) || defined(COSMIC_RAY_FLUID)
    decltype(gas_cell_data::Mass) CellMass;
#endif
#ifdef EOS_GENERAL
    decltype(gas_cell_data::SoundSpeed) SoundSpeed;
#endif
#if defined(EOS_CHEMISTRY_PROVIDES_GAMMA)
    decltype(gas_cell_data::Gamma) Gamma;
#endif
#ifdef COOL_MOLECFRAC_NONEQM
    decltype(gas_cell_data::MolecularMassFraction) MolecularMassFraction;
    decltype(gas_cell_data::Ne) Ne;
#ifdef EOS_SUBSTELLAR_ISM
    decltype(gas_cell_data::Temperature) Temperature;
#endif
#ifdef EOS_ANCHOR_INTERNALENERGY_IN_DRIFTS
    decltype(gas_cell_data::MeanMolecularWeight) MeanMolecularWeight;
#endif
#endif
#ifdef MAGNETIC
    decltype(gas_cell_data::BPred) BPred;
#ifdef DIVBCLEANING_DEDNER
    decltype(gas_cell_data::PhiPred) PhiPred;
#endif
#endif
#ifdef MHD_NON_IDEAL
    decltype(gas_cell_data::Eta_MHD_OhmicResistivity_Coeff) Eta_MHD_OhmicResistivity_Coeff;
    decltype(gas_cell_data::Eta_MHD_HallEffect_Coeff) Eta_MHD_HallEffect_Coeff;
    decltype(gas_cell_data::Eta_MHD_AmbiPolarDiffusion_Coeff) Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    decltype(gas_cell_data::NonIdealMHDFluxPred) NonIdealMHDFluxPred;
#endif
#ifdef TURB_DIFFUSION
    decltype(gas_cell_data::TD_DiffCoeff) TD_DiffCoeff;
#endif
#ifdef TURB_DIFF_DYNAMIC
    decltype(gas_cell_data::Norm_hat) Norm_hat;
    decltype(gas_cell_data::Velocity_bar) Velocity_bar;
    decltype(gas_cell_data::Velocity_hat) Velocity_hat;
    decltype(gas_cell_data::Dynamic_numerator) Dynamic_numerator;
    decltype(gas_cell_data::Dynamic_denominator) Dynamic_denominator;
    decltype(gas_cell_data::FilterWidth_bar) FilterWidth_bar;
    decltype(gas_cell_data::TD_DynDiffCoeff) TD_DynDiffCoeff;
    decltype(gas_cell_data::MagShear_bar) MagShear_bar;
    decltype(gas_cell_data::VelShear_bar) VelShear_bar;
#endif
#if defined(CONDUCTION) || defined(TURB_DIFF_ENERGY)
    decltype(gas_cell_data::Kappa_Conduction) Kappa_Conduction;
#endif
#if defined(VISCOSITY) || defined(TURB_DIFF_VELOCITY)
    decltype(gas_cell_data::Eta_ShearViscosity) Eta_ShearViscosity;
    decltype(gas_cell_data::Zeta_BulkViscosity) Zeta_BulkViscosity;
#endif
#if defined(RT_SOLVER_EXPLICIT) || (defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0))
    decltype(gas_cell_data::Rad_E_gamma_Pred) Rad_E_gamma_Pred;
#endif
#if (defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0) && defined(RT_COMPGRAD_ET_IN_NGB_LOOP)) || \
    (defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR))
    decltype(gas_cell_data::ET) ET;
#endif
#if defined(RT_EVOLVE_FLUX) && (defined(RT_SOLVER_EXPLICIT) || (defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0) && defined(RT_M1_SECONDORDER)))
    decltype(gas_cell_data::Rad_Flux_Pred) Rad_Flux_Pred;
#endif
#ifdef RT_SOLVER_EXPLICIT
    decltype(gas_cell_data::Rad_Kappa) Rad_Kappa;
#ifdef RT_FLUXLIMITER
    decltype(gas_cell_data::Rad_Flux_Limiter) Rad_Flux_Limiter;
#endif
#ifdef RT_INFRARED
    decltype(gas_cell_data::Radiation_Temperature) Radiation_Temperature;
#endif
#endif
#ifdef GALSF_SUBGRID_WINDS
    decltype(gas_cell_data::DelayTime) DelayTime;
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    decltype(gas_cell_data::ParticleVel) ParticleVel;
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & 1)
    decltype(gas_cell_data::n_e_cell) n_e_cell;
    decltype(gas_cell_data::T_e_cell) T_e_cell;
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & (2|4|8))
    decltype(gas_cell_data::E_battery_T2_cell) E_battery_T2_cell;
#endif
#ifdef COSMIC_RAY_FLUID
    decltype(gas_cell_data::CosmicRayEnergy) CosmicRayEnergy;
    decltype(gas_cell_data::CosmicRayEnergyPred) CosmicRayEnergyPred;
    decltype(gas_cell_data::CosmicRayDiffusionCoeff) CosmicRayDiffusionCoeff;
    decltype(gas_cell_data::CosmicRayFluxPred) CosmicRayFluxPred;
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
    decltype(gas_cell_data::CosmicRayAlfvenEnergyPred) CosmicRayAlfvenEnergyPred;
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
    decltype(gas_cell_data::CosmicRay_Number_in_Bin) CosmicRay_Number_in_Bin;
    decltype(gas_cell_data::Flux_Number_to_Energy_Correction_Factor) Flux_Number_to_Energy_Correction_Factor;
#endif
#endif
    decltype(particle_data::Type) Type;
#if defined(MAGNETIC) && defined(MHD_CONSTRAINED_GRADIENT)
    decltype(gas_cell_data::FlagForConstrainedGradients) FlagForConstrainedGradients;
#endif
    decltype(particle_data::TimeBin) TimeBin;
#ifdef HYDRO_MULTIFLUID
    decltype(particle_data::FluidType) FluidType;
#endif
};

static KOKKOS_INLINE_FUNCTION void corridor_import_pack_one(
    const struct particle_data *P_arr, const struct gas_cell_data *C_arr,
    int n_gas, int index, struct corridor_import_payload &dst)
{
    memset(&dst, 0, sizeof(dst));
    const struct particle_data &p = P_arr[index];
    dst.Type         = p.Type;
    dst.TimeBin      = p.TimeBin;
    dst.Ti_current   = p.Ti_current;
    dst.Pos          = p.Pos;
    dst.Mass         = p.Mass;
    dst.KernelRadius = p.KernelRadius;
    dst.dt_step      = p.dt_step;
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    dst.TimestepDilationFactor = p.TimestepDilationFactor;
#endif
#ifdef HYDRO_MESHLESS_FINITE_MASS
    dst.DrkernNgbFactor = p.DrkernNgbFactor;
#endif
#if defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME))
    memcpy(dst.Metallicity, p.Metallicity, sizeof(dst.Metallicity));
#endif
#if defined(SINK_WIND_SPAWN) || defined(BOX_BND_PARTICLES)
    dst.ID = p.ID;
#endif
#ifdef HYDRO_MULTIFLUID
    dst.FluidType = p.FluidType;
#endif
    if(p.Type != 0 || index >= n_gas) {return;}
    const struct gas_cell_data &c = C_arr[index];
    dst.Density         = c.Density;
    dst.Pressure        = c.Pressure;
    dst.VelPred         = c.VelPred;
    dst.NV_T            = c.NV_T;
    dst.ConditionNumber = c.ConditionNumber;
    dst.MaxSignalVel    = c.MaxSignalVel;
    memcpy(&dst.Gradients, &c.Gradients, sizeof(dst.Gradients));
#ifdef GENERAL_RELATIVITY
    dst.gr = c.gr;
#endif
#if !defined(HYDRO_KERNEL_SURFACE_VOLCORR) && !defined(EOS_ELASTIC)
    dst.FaceClosureError = c.FaceClosureError;
#endif
    dst.InternalEnergyPred = c.InternalEnergyPred;
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)
    dst.CompositionType = c.CompositionType;
#endif
#ifdef EOS_CARRIES_YE
    dst.Ye = c.Ye;
#endif
#ifdef EOS_CARRIES_ABAR
    dst.Abar = c.Abar;
#endif
#ifdef EOS_ANEOS
    dst.PhaseID = c.PhaseID;
#endif
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS) || defined(EOS_HELMHOLTZ)
    dst.Temperature = c.Temperature;
#endif
#ifdef EOS_ELASTIC
    dst.Elastic_Stress_Tensor_Pred = c.Elastic_Stress_Tensor_Pred;
    dst.RecentYieldMemory = c.RecentYieldMemory;
#ifdef EOS_ELASTIC_MELT
    dst.StrengthFractionPred = c.StrengthFractionPred;
#endif
#ifdef EOS_DAMAGE_POROSITY
    dst.Damage = c.Damage; dst.Distention = c.Distention; dst.ActiveCracks = c.ActiveCracks;
#if ((EOS_DAMAGE_POROSITY) & 1)
    dst.TensileFlawsPerMass = c.TensileFlawsPerMass;
#endif
#endif
#endif
#if defined(MAGNETIC) || defined(HYDRO_MESHLESS_FINITE_VOLUME) || defined(COSMIC_RAY_FLUID)
    dst.CellMass = c.Mass;
#endif
#ifdef EOS_GENERAL
    dst.SoundSpeed = c.SoundSpeed;
#endif
#if defined(EOS_CHEMISTRY_PROVIDES_GAMMA)
    dst.Gamma = c.Gamma;
#endif
#ifdef COOL_MOLECFRAC_NONEQM
    dst.MolecularMassFraction = c.MolecularMassFraction;
    dst.Ne                    = c.Ne;
#ifdef EOS_SUBSTELLAR_ISM
    dst.Temperature = c.Temperature;
#endif
#ifdef EOS_ANCHOR_INTERNALENERGY_IN_DRIFTS
    dst.MeanMolecularWeight = c.MeanMolecularWeight;
#endif
#endif
#ifdef MAGNETIC
    dst.BPred = c.BPred;
#ifdef MHD_CONSTRAINED_GRADIENT
    dst.FlagForConstrainedGradients = c.FlagForConstrainedGradients;
#endif
#ifdef DIVBCLEANING_DEDNER
    dst.PhiPred = c.PhiPred;
#endif
#endif
#ifdef MHD_NON_IDEAL
    dst.Eta_MHD_OhmicResistivity_Coeff = c.Eta_MHD_OhmicResistivity_Coeff;
    dst.Eta_MHD_HallEffect_Coeff = c.Eta_MHD_HallEffect_Coeff;
    dst.Eta_MHD_AmbiPolarDiffusion_Coeff = c.Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    dst.NonIdealMHDFluxPred = c.NonIdealMHDFluxPred;
#endif
#ifdef TURB_DIFFUSION
    dst.TD_DiffCoeff = c.TD_DiffCoeff;
#endif
#ifdef TURB_DIFF_DYNAMIC
    dst.Norm_hat            = c.Norm_hat;
    dst.Velocity_bar        = c.Velocity_bar;
    dst.Velocity_hat        = c.Velocity_hat;
    dst.Dynamic_numerator   = c.Dynamic_numerator;
    dst.Dynamic_denominator = c.Dynamic_denominator;
    dst.FilterWidth_bar     = c.FilterWidth_bar;
    dst.TD_DynDiffCoeff     = c.TD_DynDiffCoeff;
    dst.MagShear_bar        = c.MagShear_bar;
    dst.VelShear_bar        = c.VelShear_bar;
#endif
#if defined(CONDUCTION) || defined(TURB_DIFF_ENERGY)
    dst.Kappa_Conduction = c.Kappa_Conduction;
#endif
#if defined(VISCOSITY) || defined(TURB_DIFF_VELOCITY)
    dst.Eta_ShearViscosity = c.Eta_ShearViscosity;
    dst.Zeta_BulkViscosity = c.Zeta_BulkViscosity;
#endif
#if defined(RT_SOLVER_EXPLICIT) || (defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0))
    memcpy(dst.Rad_E_gamma_Pred, c.Rad_E_gamma_Pred, sizeof(dst.Rad_E_gamma_Pred));
#endif
#if (defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0) && defined(RT_COMPGRAD_ET_IN_NGB_LOOP)) || \
    (defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR))
    memcpy(dst.ET, c.ET, sizeof(dst.ET));
#endif
#if defined(RT_EVOLVE_FLUX) && (defined(RT_SOLVER_EXPLICIT) || (defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0) && defined(RT_M1_SECONDORDER)))
    memcpy(dst.Rad_Flux_Pred, c.Rad_Flux_Pred, sizeof(dst.Rad_Flux_Pred));
#endif
#ifdef RT_SOLVER_EXPLICIT
    memcpy(dst.Rad_Kappa, c.Rad_Kappa, sizeof(dst.Rad_Kappa));
#ifdef RT_FLUXLIMITER
    memcpy(dst.Rad_Flux_Limiter, c.Rad_Flux_Limiter, sizeof(dst.Rad_Flux_Limiter));
#endif
#ifdef RT_INFRARED
    dst.Radiation_Temperature = c.Radiation_Temperature;
#endif
#endif
#ifdef GALSF_SUBGRID_WINDS
    dst.DelayTime = c.DelayTime;
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    dst.ParticleVel = c.ParticleVel;
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & 1)
    dst.n_e_cell = c.n_e_cell;
    dst.T_e_cell = c.T_e_cell;
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & (2|4|8))
    dst.E_battery_T2_cell = c.E_battery_T2_cell;
#endif
#ifdef COSMIC_RAY_FLUID
    memcpy(dst.CosmicRayEnergy, c.CosmicRayEnergy, sizeof(dst.CosmicRayEnergy));
    memcpy(dst.CosmicRayEnergyPred, c.CosmicRayEnergyPred, sizeof(dst.CosmicRayEnergyPred));
    memcpy(dst.CosmicRayDiffusionCoeff, c.CosmicRayDiffusionCoeff, sizeof(dst.CosmicRayDiffusionCoeff));
    memcpy(dst.CosmicRayFluxPred, c.CosmicRayFluxPred, sizeof(dst.CosmicRayFluxPred));
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
    memcpy(dst.CosmicRayAlfvenEnergyPred, c.CosmicRayAlfvenEnergyPred, sizeof(dst.CosmicRayAlfvenEnergyPred));
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
    memcpy(dst.CosmicRay_Number_in_Bin, c.CosmicRay_Number_in_Bin, sizeof(dst.CosmicRay_Number_in_Bin));
    memcpy(dst.Flux_Number_to_Energy_Correction_Factor, c.Flux_Number_to_Energy_Correction_Factor, sizeof(dst.Flux_Number_to_Energy_Correction_Factor));
#endif
#endif
}

static KOKKOS_INLINE_FUNCTION void corridor_import_unpack_one(
    struct particle_data *P_arr, struct gas_cell_data *C_arr,
    int max_gas_slots, int index, const struct corridor_import_payload &src)
{
    struct particle_data &p = P_arr[index];
    p.Type         = src.Type;
    p.TimeBin      = src.TimeBin;
    p.Ti_current   = src.Ti_current;
    p.Pos          = src.Pos;
    p.Mass         = src.Mass;
    p.KernelRadius = src.KernelRadius;
    p.dt_step      = src.dt_step;
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    p.TimestepDilationFactor = src.TimestepDilationFactor;
#endif
#ifdef HYDRO_MESHLESS_FINITE_MASS
    p.DrkernNgbFactor = src.DrkernNgbFactor;
#endif
#if defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME))
    memcpy(p.Metallicity, src.Metallicity, sizeof(p.Metallicity));
#endif
#if defined(SINK_WIND_SPAWN) || defined(BOX_BND_PARTICLES)
    p.ID = src.ID;
#endif
#ifdef HYDRO_MULTIFLUID
    p.FluidType = src.FluidType;
#endif
    memset(&p.Vel, 0, sizeof(p.Vel));
    p.ForceSoftening = 0;
#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
    p.AGS_KernelRadius = 0;
#endif
#ifdef DILATION_FOR_STELLAR_KINEMATICS_ONLY
    memset(&p.vel_of_nearest_special, 0, sizeof(p.vel_of_nearest_special));
#endif
    p.wakeup = 0;
    if(p.Type != 0 || index >= max_gas_slots) {return;}
    struct gas_cell_data &c = C_arr[index];
    c.Density         = src.Density;
    c.Pressure        = src.Pressure;
    c.VelPred         = src.VelPred;
    c.NV_T            = src.NV_T;
    c.ConditionNumber = src.ConditionNumber;
    c.MaxSignalVel    = src.MaxSignalVel;
    memcpy(&c.Gradients, &src.Gradients, sizeof(c.Gradients));
#ifdef GENERAL_RELATIVITY
    c.gr = src.gr;
#endif
#if !defined(HYDRO_KERNEL_SURFACE_VOLCORR) && !defined(EOS_ELASTIC)
    c.FaceClosureError = src.FaceClosureError;
#endif
    c.InternalEnergyPred = src.InternalEnergyPred;
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)
    c.CompositionType = src.CompositionType;
#endif
#ifdef EOS_CARRIES_YE
    c.Ye = src.Ye;
#endif
#ifdef EOS_CARRIES_ABAR
    c.Abar = src.Abar;
#endif
#ifdef EOS_ANEOS
    c.PhaseID = src.PhaseID;
#endif
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS) || defined(EOS_HELMHOLTZ)
    c.Temperature = src.Temperature;
#endif
#ifdef EOS_ELASTIC
    c.Elastic_Stress_Tensor_Pred = src.Elastic_Stress_Tensor_Pred;
    c.RecentYieldMemory = src.RecentYieldMemory;
#ifdef EOS_ELASTIC_MELT
    c.StrengthFractionPred = src.StrengthFractionPred;
#endif
#ifdef EOS_DAMAGE_POROSITY
    c.Damage = src.Damage; c.Distention = src.Distention; c.ActiveCracks = src.ActiveCracks;
#if ((EOS_DAMAGE_POROSITY) & 1)
    c.TensileFlawsPerMass = src.TensileFlawsPerMass;
#endif
#endif
#endif
#if defined(MAGNETIC) || defined(HYDRO_MESHLESS_FINITE_VOLUME) || defined(COSMIC_RAY_FLUID)
    c.Mass = src.CellMass;
#endif
#ifdef EOS_GENERAL
    c.SoundSpeed = src.SoundSpeed;
#endif
#if defined(EOS_CHEMISTRY_PROVIDES_GAMMA)
    c.Gamma = src.Gamma;
#endif
#ifdef COOL_MOLECFRAC_NONEQM
    c.MolecularMassFraction = src.MolecularMassFraction;
    c.Ne                    = src.Ne;
#ifdef EOS_SUBSTELLAR_ISM
    c.Temperature = src.Temperature;
#endif
#ifdef EOS_ANCHOR_INTERNALENERGY_IN_DRIFTS
    c.MeanMolecularWeight = src.MeanMolecularWeight;
#endif
#endif
#ifdef MAGNETIC
    c.BPred = src.BPred;
#ifdef MHD_CONSTRAINED_GRADIENT
    c.FlagForConstrainedGradients = src.FlagForConstrainedGradients;
#endif
#ifdef DIVBCLEANING_DEDNER
    c.PhiPred = src.PhiPred;
#endif
#endif
#ifdef MHD_NON_IDEAL
    c.Eta_MHD_OhmicResistivity_Coeff = src.Eta_MHD_OhmicResistivity_Coeff;
    c.Eta_MHD_HallEffect_Coeff = src.Eta_MHD_HallEffect_Coeff;
    c.Eta_MHD_AmbiPolarDiffusion_Coeff = src.Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    c.NonIdealMHDFluxPred = src.NonIdealMHDFluxPred;
#endif
#ifdef TURB_DIFFUSION
    c.TD_DiffCoeff = src.TD_DiffCoeff;
#endif
#ifdef TURB_DIFF_DYNAMIC
    c.Norm_hat            = src.Norm_hat;
    c.Velocity_bar        = src.Velocity_bar;
    c.Velocity_hat        = src.Velocity_hat;
    c.Dynamic_numerator   = src.Dynamic_numerator;
    c.Dynamic_denominator = src.Dynamic_denominator;
    c.FilterWidth_bar     = src.FilterWidth_bar;
    c.TD_DynDiffCoeff     = src.TD_DynDiffCoeff;
    c.MagShear_bar        = src.MagShear_bar;
    c.VelShear_bar        = src.VelShear_bar;
#endif
#if defined(CONDUCTION) || defined(TURB_DIFF_ENERGY)
    c.Kappa_Conduction = src.Kappa_Conduction;
#endif
#if defined(VISCOSITY) || defined(TURB_DIFF_VELOCITY)
    c.Eta_ShearViscosity = src.Eta_ShearViscosity;
    c.Zeta_BulkViscosity = src.Zeta_BulkViscosity;
#endif
#if defined(RT_SOLVER_EXPLICIT) || (defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0))
    memcpy(c.Rad_E_gamma_Pred, src.Rad_E_gamma_Pred, sizeof(c.Rad_E_gamma_Pred));
#endif
#if (defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0) && defined(RT_COMPGRAD_ET_IN_NGB_LOOP)) || \
    (defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR))
    memcpy(c.ET, src.ET, sizeof(c.ET));
#endif
#if defined(RT_EVOLVE_FLUX) && (defined(RT_SOLVER_EXPLICIT) || (defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0) && defined(RT_M1_SECONDORDER)))
    memcpy(c.Rad_Flux_Pred, src.Rad_Flux_Pred, sizeof(c.Rad_Flux_Pred));
#endif
#ifdef RT_SOLVER_EXPLICIT
    memcpy(c.Rad_Kappa, src.Rad_Kappa, sizeof(c.Rad_Kappa));
#ifdef RT_FLUXLIMITER
    memcpy(c.Rad_Flux_Limiter, src.Rad_Flux_Limiter, sizeof(c.Rad_Flux_Limiter));
#endif
#ifdef RT_INFRARED
    c.Radiation_Temperature = src.Radiation_Temperature;
#endif
#endif
#ifdef GALSF_SUBGRID_WINDS
    c.DelayTime = src.DelayTime;
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    c.ParticleVel = src.ParticleVel;
    c.dMass       = 0;
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & 1)
    c.n_e_cell = src.n_e_cell;
    c.T_e_cell = src.T_e_cell;
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & (2|4|8))
    c.E_battery_T2_cell = src.E_battery_T2_cell;
#endif
#ifdef COSMIC_RAY_FLUID
    memcpy(c.CosmicRayEnergy, src.CosmicRayEnergy, sizeof(c.CosmicRayEnergy));
    memcpy(c.CosmicRayEnergyPred, src.CosmicRayEnergyPred, sizeof(c.CosmicRayEnergyPred));
    memcpy(c.CosmicRayDiffusionCoeff, src.CosmicRayDiffusionCoeff, sizeof(c.CosmicRayDiffusionCoeff));
    memcpy(c.CosmicRayFluxPred, src.CosmicRayFluxPred, sizeof(c.CosmicRayFluxPred));
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
    memcpy(c.CosmicRayAlfvenEnergyPred, src.CosmicRayAlfvenEnergyPred, sizeof(c.CosmicRayAlfvenEnergyPred));
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
    memcpy(c.CosmicRay_Number_in_Bin, src.CosmicRay_Number_in_Bin, sizeof(c.CosmicRay_Number_in_Bin));
    memcpy(c.Flux_Number_to_Energy_Correction_Factor, src.Flux_Number_to_Energy_Correction_Factor, sizeof(c.Flux_Number_to_Energy_Correction_Factor));
#endif
#endif
}

int corridor_import_pack_device(const int *d_slots, char *d_buf, int n, size_t rb);
int corridor_import_unpack_device(const int *d_slots, const char *d_buf, int n, size_t rb,
                                  const int *h_slots, int class_id);
#endif /* HYDRO_CORRIDOR_COMPACT_IMPORT */

#endif /* HYDRO_CORRIDOR_H */
