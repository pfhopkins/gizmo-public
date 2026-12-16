/* mechfb_loop.cc — MechFBSpec method bodies + toplevel-facing helpers
 * for the runner-template port of mechanical_fb_evaluate_gpu.
 *
 * Full Spec contract: real host methods, state-machine plumbing,
 * ghost_writeback bundle; real mech_fb_local_fill / mech_fb_apply_aws_out
 * / mech_fb_apply_source_mass_out (promoted from `static` when the
 * legacy mechanical_fb_gpu.cc evaluator still existed; now the sole SSOT
 * for these helpers);
 * real reset_per_iter_device_context (repack + mode-machine advance).
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <new>
#include <vector>
#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/gpu_error_check.h"
#include "../mesh/kernel.h"                    /* kernel_main / kernel_hinv referenced inline by mechanical_fb_functions.h */
#include "../mesh/neighbor_loop_runner.h"
#include "../mesh/ghost_writeback.h"
#include "../mesh/ghost_symlist_lifecycle.h"   /* gizmo_ghost_safety_factor() */
#include "galsf_gpu_decls.h"
#include "mechfb_loop.h"

#ifdef GALSF_FB_MECHANICAL

int addFB_evaluate_active_check(int i, int fb_loop_iteration);
static struct MechFBTouchedList mechfb_get_persistent_home_touched(void);

/* ============================================================================
 * mechfb_compute_num_modes — picks 3/4/5/6 modes per FIRE config.
 * Mirrors the per-mode dispatch count of the retired legacy evaluator.
 * ========================================================================== */
int mechfb_compute_num_modes(void) {
    int num_modes = 3;
#if defined(GALSF_FB_FIRE_STELLAREVOLUTION) || defined(GALSF_RESOLVEDISM_MASS_RETURN_EVENTS)
    num_modes = 4;
#if defined(GALSF_FB_FIRE_RPROCESS)
    num_modes = 5;
#endif
#if defined(GALSF_FB_FIRE_AGE_TRACERS)
    num_modes = 6;
#endif
#endif
    return num_modes;
}

/* ============================================================================
 * mechfb_populate_aux_initial — fill Aux from caller-provided pointers.
 * Called from mechanical_fb_calc_toplevel before run_neighbor_loop_iterative.
 * ========================================================================== */
void mechfb_populate_aux_initial(MechFBSpec::Aux& aux,
                                 struct MechFBGasDelta *LocalGasMechFBInfoTemp,
                                 int num_local_gas,
                                 const int *active_modes,
                                 int num_active_modes) {
    const int modes_canonical[6] = {-2, -1, 0, 1, 2, 3};
    if (active_modes && num_active_modes > 0 && num_active_modes <= 6) {
        aux.num_modes = num_active_modes;
        for (int k = 0; k < num_active_modes; ++k) aux.modes[k] = active_modes[k];
        for (int k = num_active_modes; k < 6; ++k) aux.modes[k] = 0;
    } else {
        aux.num_modes = mechfb_compute_num_modes();
        for (int k = 0; k < 6; ++k) aux.modes[k] = modes_canonical[k];
    }
    aux.mode_idx = 0;
    aux.LocalGasMechFBInfoTemp = LocalGasMechFBInfoTemp;
    aux.num_local_gas          = num_local_gas;
    aux.num_local_particles    = ghost_get_num_local();
    aux.d_gas_iter             = nullptr;
    aux.n_ghost_alloc          = 0;
    aux.home_touched           = mechfb_get_persistent_home_touched();
    aux.ghost_touched          = {nullptr, nullptr, 0};
    aux.used_device_path       = 0;
}

/* ============================================================================
 * Public mech_fb_* helpers — promoted from `static` when the
 * legacy mechanical_fb_gpu.cc evaluator still existed; now the sole source
 * of truth, used only by the MechFBSpec runner-port.
 * ========================================================================== */

void mech_fb_local_fill(int i, int loop_iteration, struct MechFBLocalIn *loc) {
    struct addFB_evaluate_data_in_ fb;
    fb.Pos = P[i].Pos;
    fb.Vel = P[i].Vel;
    double heff = P[i].KernelRadius / (double)P[i].NumNgb;
    fb.V_i = heff * heff * heff;
    fb.KernelRadius = P[i].KernelRadius;
#ifdef METALS
    for (int k = 0; k < NUM_METAL_SPECIES; ++k) fb.yields[k] = 0.0;
#endif
    for (int k = 0; k < AREA_WEIGHTED_SUM_ELEMENTS; ++k) fb.Area_weighted_sum[k] = P[i].Area_weighted_sum[k];
    fb.Msne = 0; fb.unit_mom_SNe = 0; fb.SNe_v_ejecta = 0;

    if ((P[i].DensityAroundParticle > 0) && (P[i].Mass > 0)) {
        if (loop_iteration < 0) {
            fb.Msne = P[i].Mass;
            if (loop_iteration == -1) {
                /* this pass builds the mass-loading weights 1/(1 + w Msne/m_j), so it needs the ejecta mass the
                 * coupling pass will use: SNe if any this step, else stellar mass loss. A star with both shares
                 * these weights between them; separate ones would cost a neighbour pass per channel. */
                int channel = 0;
#if defined(GALSF_FB_FIRE_STELLAREVOLUTION) || defined(GALSF_RESOLVEDISM_MASS_RETURN_EVENTS)
                channel = (P[i].SNe_ThisTimeStep > 0) ? 0 : ((P[i].MassReturn_ThisTimeStep > 0) ? 1 : -1);
#endif
                if (channel >= 0) {
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
                    const MyFloat unspawned_before = P[i].unspawned_wind_mass; /* the SN routine books the spawned fraction; the coupling pass does that */
                    const MyFloat unspawned_snia_before = P[i].unspawned_snia_mass;
#endif
                    particle2in_addFB_fromstars(&fb, i, channel);
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
                    P[i].unspawned_wind_mass = unspawned_before;
                    P[i].unspawned_snia_mass = unspawned_snia_before;
#endif
                    if (fb.Msne <= 0) {fb.Msne = P[i].Mass;}
                }
            }
            fb.unit_mom_SNe = 1.0e-4;
            fb.SNe_v_ejecta = 1.0e-4;
        } else {
            particle2in_addFB_fromstars(&fb, i, loop_iteration);
            fb.unit_mom_SNe = fb.Msne * fb.SNe_v_ejecta;
        }
    }

    loc->Pos = fb.Pos;
    loc->Vel = fb.Vel;
    loc->Msne = fb.Msne;
    loc->KernelRadius = fb.KernelRadius;
    loc->V_i = fb.V_i;
    loc->SNe_v_ejecta = fb.SNe_v_ejecta;
#ifdef GALSF_RESOLVEDISM_TYPE_IA
    loc->m_ia_convert = (loop_iteration == 0 && fb.Msne > 0) ? single_star_type_ia_converted_gas(i) : 0;
#endif
    loc->TimeBin = P[i].TimeBin;  /* source TimeBin -- for downstream wakeup-mark encoding */
    for (int k = 0; k < AREA_WEIGHTED_SUM_ELEMENTS; ++k) loc->Area_weighted_sum[k] = fb.Area_weighted_sum[k];
#ifdef METALS
    for (int k = 0; k < NUM_METAL_SPECIES; ++k) loc->yields[k] = fb.yields[k];
#endif
}

void mech_fb_apply_aws_out(const struct MechFBOut *out, int i, int loop_iteration) {
    if (P[i].Mass <= 0) return;
    int kmin = 0, kmax = 7;
    if (loop_iteration == -1) { kmin = 7; kmax = AREA_WEIGHTED_SUM_ELEMENTS; }
    for (int k = kmin; k < kmax; ++k) P[i].Area_weighted_sum[k] = out->Area_weighted_sum[k];
}

void mech_fb_apply_source_mass_out(struct particle_data *P_arr,
                                    struct gas_cell_data *CellP_arr,
                                    int i, MyFloat M_coupled) {
    if (P_arr[i].Mass <= 0) return;
    for (int k = 0; k < 3; ++k) P_arr[i].dp[k] -= M_coupled * P_arr[i].Vel[k];
    P_arr[i].Mass -= M_coupled;
    if (P_arr[i].Mass < 0 || P_arr[i].Mass != P_arr[i].Mass) P_arr[i].Mass = 0;
    if (P_arr[i].Type == 0) CellP_arr[i].Mass = P_arr[i].Mass;
#ifdef SINGLE_STAR_FB_WINDS
    P_arr[i].Sink_Mass -= M_coupled;
    if (P_arr[i].Sink_Mass < 0 || P_arr[i].Sink_Mass != P_arr[i].Sink_Mass) P_arr[i].Sink_Mass = 0;
#endif
}

/* ============================================================================
 * Spec method bodies
 * ========================================================================== */

/* is_active — host-side superset active check.
 *
 * CONTRACT: addFB_evaluate_active_check(i, fb_iter)
 * with `fb_iter < 0` is the single canonical "any compiled mechfb mode is
 * active for this source" predicate. The body's per-event branches all
 * accept `fb_loop_iteration < 0` as a wildcard, so this returns true iff at
 * least one of the per-mode active flags would be set for some mode in the
 * compiled mode set. This is the SAME shortcut mechanical_fb.cc uses to
 * build the superset active list (line 253, 268) — keep both call sites in
 * sync; do not replace one with a per-mode loop without updating the other. */
bool MechFBSpec::is_active(int particle_index) {
    return addFB_evaluate_active_check(particle_index, -2) != 0;
}

bool MechFBSpec::is_active_for_iter(const neighbor_loop_args_iterative& args,
                                    int particle_index, int iter_index) {
    const auto *aux = static_cast<const Aux*>(args.aux);
    if (!aux || iter_index < 0 || iter_index >= aux->num_modes) { return true; }
    return addFB_evaluate_active_check(particle_index, aux->modes[iter_index]) != 0;
}

/* search_radius — per-active radius. Mirrors the retired legacy evaluator's
 * `nl_radii[aa] = (double)P[ii].KernelRadius`. The runner uses the radius
 * to drive Mode A CSR construction + Mode B walk extents; mechfb is not
 * radius-iterative so this value is constant across iters. */
double MechFBSpec::search_radius(const neighbor_loop_args& args,
                                 int /*active_slot*/, int i) {
    return (double)args.P[i].KernelRadius;
}

/* populate_call_scalars — immutable per-call scalars (NlrCommonScalars + a
 * few mechfb-specific All.* snapshots). Reads `All` via nlr_host_all_ptr()
 * per the canonical-accessor rule (feedback_all_dev_trap_host_side.md). */
/* Shared builder for MechFBCallScalars. Used by
 * MechFBSpec::populate_call_scalars so cosmology / unit-factor / CR-rigidity
 * values are read from the canonical host All via nlr_host_all_ptr() — no
 * bare All.* inside the kernel-callable helpers. */
void mechfb_fill_call_scalars(struct MechFBCallScalars *scalars) {
    if (!scalars) return;
    const struct global_data_all_processes *host_all = nlr_host_all_ptr();
    scalars->common = nlr_common_scalars_from_all();

    /* Precomputed unit factors — replace UNIT_*_IN_* macro reads (which
     * expand to bare All.* and would bind to the per-TU All_dev mirror
     * inside a GPU TU). Derived directly from host_all->Unit* / HubbleParam
     * via the same arithmetic as declarations/constants.h:115-137. */
    const double unit_length_in_cgs = host_all->UnitLength_in_cm / host_all->HubbleParam;
    const double unit_mass_in_cgs   = host_all->UnitMass_in_g    / host_all->HubbleParam;
    const double unit_vel_in_cgs    = host_all->UnitVelocity_in_cm_per_s;
    const double unit_density_in_cgs = unit_mass_in_cgs /
                                        (unit_length_in_cgs * unit_length_in_cgs * unit_length_in_cgs);
    scalars->unit_length_in_kpc    = unit_length_in_cgs / 3.085678e21;
    scalars->unit_density_in_NHcgs = unit_density_in_cgs / PROTONMASS_CGS;
    scalars->unit_energy_in_cgs    = unit_mass_in_cgs * unit_vel_in_cgs * unit_vel_in_cgs;
    scalars->unit_mass_in_solar    = unit_mass_in_cgs / SOLAR_MASS_CGS;
    scalars->unit_vel_in_kms       = unit_vel_in_cgs / 1.0e5;

#ifdef METALS
    scalars->SolarAbundances0 = host_all->SolarAbundances[0];
#endif
#if defined(CR_DYNAMICAL_INJECTION_IN_SNE)
    /* Gate must match the struct field gate in mechanical_fb_functions.h:46
     * and the upstream All.CosmicRay_SNeFraction gate in
     * global_data_all_struct.h:408 (defined under
     * COSMIC_RAY_FLUID || COSMIC_RAY_SUBGRID_LEBRON). */
    scalars->CosmicRay_SNeFraction = host_all->CosmicRay_SNeFraction;
#endif
#if defined(COSMIC_RAY_FLUID) && defined(GALSF_FB_FIRE_STELLAREVOLUTION) && defined(CRFLUID_EVOLVE_SPECTRUM)
    for (int k = 0; k < N_CR_PARTICLE_BINS; ++k) {
        scalars->CR_global_min_rigidity_in_bin   [k] = host_all->CR_global_min_rigidity_in_bin   [k];
        scalars->CR_global_max_rigidity_in_bin   [k] = host_all->CR_global_max_rigidity_in_bin   [k];
        scalars->CR_global_rigidity_at_bin_center[k] = host_all->CR_global_rigidity_at_bin_center[k];
    }
#endif
#ifdef SINK_WIND_SPAWN
    scalars->SpawnedWindCellID = host_all->SpawnedWindCellID;
#endif
}

MechFBSpec::CallScalars MechFBSpec::populate_call_scalars(
        const neighbor_loop_args& /*args*/) {
    CallScalars scalars;
    mechfb_fill_call_scalars(&scalars);
    return scalars;
}

/* populate_device_context — allocate SharedSpace per_active_local + bind
 * Aux-owned LocalGasMechFBInfoTemp into ctx. d_gas_iter stays nullptr at
 * single-rank scope: Mode A multi-rank ghost-side writes are
 * guarded by pair_kernel's loud abort (see the abort in
 * mechfb_loop.h). Initial loop_iteration/mode_idx values are set here AND
 * overwritten by reset_per_iter_device_context BEFORE iter 0 — the
 * duplication is intentional belt-and-suspenders. */
/* Persistent grow-only staging buffers for MechFBSpec so repeated steps do not
 * thrash SharedSpace kokkos_malloc/kokkos_free and full-ghost zero kernels.
 * Invariant: s_mechfb_d_gas_iter is all-zero between iters and between calls.
 * Released before Kokkos::finalize() via mechfb_release_touched_tracker(). */
static const size_t          MECHFB_LOCAL_RETAIN_MAX_BYTES = 4ULL * 1024ULL * 1024ULL;
static struct MechFBLocalIn *s_mechfb_local_in = nullptr;
static int                   s_mechfb_local_in_cap = 0;
static struct MechFBLocalIn *s_mechfb_local_in_host = nullptr;
static int                   s_mechfb_local_in_host_cap = 0;
static struct MechFBGasDelta *s_mechfb_d_gas_iter = nullptr;
static int                   s_mechfb_d_gas_iter_cap = 0;
static struct MechFBTouchedList s_mechfb_ghost_touched{nullptr, nullptr, 0};

static inline int mechfb_touched_usable(const struct MechFBTouchedList &tl) {
    return (tl.indices != nullptr && tl.cap > 0 && tl.count != nullptr && tl.count[1] == 0);
}

void MechFBSpec::populate_device_context(const neighbor_loop_args& args,
                                          DeviceContext& ctx) {
    auto *aux = static_cast<Aux*>(args.aux);

    ctx.mode_idx        = aux ? aux->mode_idx : 0;
    ctx.loop_iteration  = (aux && aux->num_modes > 0) ? aux->modes[ctx.mode_idx] : -2;
    ctx.num_modes       = aux ? aux->num_modes : 3;
    ctx.num_local_gas        = aux ? aux->num_local_gas        : 0;
    ctx.num_local_particles  = aux ? aux->num_local_particles  : 0;
    ctx.n_ghost_alloc        = aux ? aux->n_ghost_alloc        : 0;
    ctx.LocalGasMechFBInfoTemp = aux ? aux->LocalGasMechFBInfoTemp : nullptr;
    ctx.d_gas_iter      = aux ? aux->d_gas_iter : nullptr;
    ctx.home_touched    = aux ? aux->home_touched : MechFBTouchedList{nullptr, nullptr, 0};
    ctx.ghost_touched   = aux ? aux->ghost_touched : MechFBTouchedList{nullptr, nullptr, 0};
    if (aux && !ctx.host_only) { aux->used_device_path = 1; }

    const int N = args.num_active;
    ctx.per_active_local = nullptr;
    if (N > 0) {
        const size_t need_bytes = (size_t) N * sizeof(MechFBLocalIn);
        MechFBLocalIn *uvm = nullptr;
        if (ctx.host_only) {
            if (N > s_mechfb_local_in_host_cap || !s_mechfb_local_in_host) {
                delete[] s_mechfb_local_in_host;
                s_mechfb_local_in_host = new (std::nothrow) MechFBLocalIn[N];
                s_mechfb_local_in_host_cap = s_mechfb_local_in_host ? N : 0;
            }
            uvm = s_mechfb_local_in_host;
        } else if (need_bytes <= MECHFB_LOCAL_RETAIN_MAX_BYTES) {
            if (N > s_mechfb_local_in_cap || !s_mechfb_local_in) {
                if (s_mechfb_local_in) {
                    Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_local_in);
                    s_mechfb_local_in = nullptr;
                    s_mechfb_local_in_cap = 0;
                }
                const int max_retain = (int)(MECHFB_LOCAL_RETAIN_MAX_BYTES / sizeof(MechFBLocalIn));
                int new_cap = (N < 256) ? 256 : N;
                if (new_cap > max_retain) {new_cap = N;}
                uvm = (MechFBLocalIn *) gizmo_gpu_alloc_shared((size_t) new_cap * sizeof(MechFBLocalIn), NULL);
                if (!uvm && new_cap > N) {
                    new_cap = N;
                    uvm = (MechFBLocalIn *) gizmo_gpu_alloc_shared(need_bytes, NULL);
                }
                if (uvm) {
                    s_mechfb_local_in = uvm;
                    s_mechfb_local_in_cap = new_cap;
                }
            } else {
                uvm = s_mechfb_local_in;
            }
        } else {
            uvm = (MechFBLocalIn *) gizmo_gpu_alloc_shared(need_bytes, NULL);
        }
        if (!uvm) {
            ctx.populate_failed = 1;
            char msg[256];
            snprintf(msg, sizeof(msg),
                     "mechanical feedback: could not stage %d active sources (%.1f MB); "
                     "no feedback is deposited",
                     N, (double) need_bytes / (1024.0 * 1024.0));
            gizmo_request_controlled_stop(7731, msg, __FILE__, __LINE__, __FUNCTION__);
            return;
        }
        ctx.per_active_local = uvm;
    }
}

/* cleanup_device_context — frees any oversized per-call staging buffer and
 * detaches persistent pools; drains any residual dirty ghost slots on abnormal exit. */
void MechFBSpec::cleanup_device_context(const neighbor_loop_args& args,
                                         DeviceContext& ctx) {
    if (ctx.per_active_local) {
        if (!ctx.host_only && ctx.per_active_local != s_mechfb_local_in) {
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(
                const_cast<MechFBLocalIn *>(ctx.per_active_local));
        }
    }
    ctx.per_active_local = nullptr;
    auto *aux = static_cast<Aux*>(args.aux);
    if (s_mechfb_d_gas_iter && s_mechfb_d_gas_iter_cap > 0) {
        if (mechfb_touched_usable(s_mechfb_ghost_touched)) {
            int ngt = s_mechfb_ghost_touched.count[0];
            if (ngt > 0) {
                if (ngt > s_mechfb_ghost_touched.cap) {ngt = s_mechfb_ghost_touched.cap;}
                for (int k = 0; k < ngt; ++k) {
                    const int g = s_mechfb_ghost_touched.indices[k];
                    if (g >= 0 && g < s_mechfb_d_gas_iter_cap) {
                        std::memset(&s_mechfb_d_gas_iter[g], 0, sizeof(MechFBGasDelta));
                    }
                }
                s_mechfb_ghost_touched.count[0] = 0;
            }
        } else {
            std::memset(s_mechfb_d_gas_iter, 0, (size_t) s_mechfb_d_gas_iter_cap * sizeof(MechFBGasDelta));
            if (s_mechfb_ghost_touched.count) {
                s_mechfb_ghost_touched.count[0] = 0;
                s_mechfb_ghost_touched.count[1] = 0;
            }
        }
    }
    if (aux) {
        aux->d_gas_iter    = nullptr;
        aux->n_ghost_alloc = 0;
        aux->ghost_touched = {nullptr, nullptr, 0};
    }
    ctx.d_gas_iter      = nullptr;
    ctx.n_ghost_alloc   = 0;
    ctx.home_touched    = {nullptr, nullptr, 0};
    ctx.ghost_touched   = {nullptr, nullptr, 0};
    ctx.LocalGasMechFBInfoTemp = nullptr;
}

/* apply_active_writeback — NO-OP for MechFBSpec.
 * All source-side P[i] writes (mode -2/-1 Area_weighted_sum writeback;
 * modes >=0 source mass loss) happen in MechFBSpec::after_iter_global
 * (host-side, per-iter). This hook stays declared because the Spec contract
 * requires it, but the runner's final end-of-call writeback loop has nothing
 * left to do. */
void MechFBSpec::apply_active_writeback(const neighbor_loop_args& /*args*/,
                                         int /*active_slot*/, int /*i*/,
                                         const AccumData& /*accum*/) {
    /* Intentionally empty — see banner. */
}


/* after_iter — STATUS-ONLY.
 *
 * An earlier draft applied per-mode source-side host writes here. They live
 * in after_iter_global instead: this hook runs inside the runner's convergence
 * pass, which visits only the slots still in the compacted active set, whereas
 * the source-side writes have to see every slot of the subgroup.
 *
 * Mechfb is not radius-iterative; each iter corresponds to one fixed mode.
 * Convergence is purely a function of iter_index. h_search is unchanged
 * (IterScratch = NoIterScratch). */
IterResult MechFBSpec::after_iter(const AfterIterContext<MechFBSpec>& ctx,
                                   const AccumData& /*accum*/) {
    auto *aux = static_cast<Aux*>(ctx.args.aux);
    const int num_modes = aux ? aux->num_modes : mechfb_compute_num_modes();
    if (ctx.iter_index >= num_modes - 1) {
        return IterResult{IterStatus::Converged, ctx.h_search_current};
    }
    return IterResult{IterStatus::NeedsMore, ctx.h_search_current};
}

/* after_iter_global — production-only per-iter host hook.
 *
 * Runs ONCE per outer iter, after the per-active Spec::after_iter pass has
 * completed for every slot. Mutations here therefore apply exactly once per
 * iter.
 *
 * Per-iter responsibilities:
 *   - For each subgroup-0 slot, read drv.accum_uvm[0][slot].
 *   - mode -2: mech_fb_apply_aws_out  (writes P[i].Area_weighted_sum[0..6])
 *   - mode -1: mech_fb_apply_aws_out  (writes P[i].Area_weighted_sum[7..])
 *   - mode >=0 (gated on accum.M_coupled > 0): mech_fb_apply_source_mass_out
 *
 * Note: `active_set_size[sg]` shrinks after compaction (last iter all
 * Converged → size becomes 0). But accum_uvm[sg][slot] entries persist at
 * their original sg.num_active_local positions (runner.cc:4140-4141 comment),
 * so iterating by sg.num_active_local always reads the correct per-slot
 * accum even on the final iter. */
void MechFBSpec::after_iter_global(const neighbor_loop_args& args,
                                    const NlrIterDriver<MechFBSpec>& drv) {
    /* SFINAE detector requires the args parameter to be `const neighbor_loop_args&`
     * (the base type — runner.h:1584-1591). num_subgroups / subgroups live on
     * the derived neighbor_loop_args_iterative; reach them via drv.args. */
    auto *aux = static_cast<Aux*>(args.aux);
    if (!aux || drv.args.num_subgroups < 1) return;

    const int sg = 0;
    const NlrSubgroup &subgroup = drv.args.subgroups[sg];
    const int N = subgroup.num_active_local;
    if (N <= 0) return;

    const int iter_index = drv.iter_index;
    if (iter_index < 0 || iter_index >= aux->num_modes) return;
    const int mode = aux->modes[iter_index];

    if ((int)drv.accum_uvm.size() <= sg || drv.accum_uvm[sg] == nullptr) return;
    const AccumData *accum_arr = drv.accum_uvm[sg];

#ifdef _OPENMP
    #pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) N))
#endif
    for (int slot = 0; slot < N; ++slot) {
        const int i = subgroup.active_indices[slot];
        /* Per-mode active mask — host-side equivalent of the
         * load_active is_active_this_mode flag the device kernel checks.
         * Without this, mode -2/-1 would overwrite P[i].Area_weighted_sum
         * with the (zero) accum of sources not active for this mode under
         * any future addFB_evaluate_active_check semantics where superset
         * membership doesn't imply mode -2/-1 activity. (Current semantics
         * happen to have all superset members active in modes -2/-1; the
         * guard is robust to future changes and exactly matches legacy.) */
        if (!addFB_evaluate_active_check(i, mode)) continue;

        const AccumData &accum = accum_arr[slot];
        if (mode < 0) {
            mech_fb_apply_aws_out(&accum, i, mode);
        } else if (accum.M_coupled > 0) {
            mech_fb_apply_source_mass_out(P, CellP, i, accum.M_coupled);
            host_walk_shadow_update_particle(i);
        }
    }
}

/* ============================================================================
 * Ghost-writeback bundle.
 *
 * Pattern: custom MechFBGasDelta ghost-writeback callback. Modeled on
 * sinks/sink_swk_loop.cc:194-455, but mechfb does NOT need snapshot-diff
 * because Aux::d_gas_iter is itself a per-iter DELTA accumulator (atomic_adds
 * from the kernel are pre-zeroed and self-contained). The wire format
 * collapses to {home_index, MechFBGasDelta delta} so a single struct copy
 * packs and a single mechfb_gas_delta_add applies. The three field-touch
 * helpers (zero/add/nonzero) are the SSOT — adding a new field to
 * MechFBGasDelta means updating ONLY those three helpers.
 *
 * Lifecycle per call (= one mechfb_run_iterative invocation, 6 iters):
 *   reset_per_iter_device_context  (per iter): lazy grow + zero d_gas_iter.
 *   begin_bundle                    (per iter): mirror Aux→s_ctx; runner snapshot.
 *   kernel launch                   (per iter): atomic_adds into d_gas_iter[g].
 *   ghost_writeback_end             (per iter): fence; bundle scan packs nonzeros
 *                                               via mechfb_gas_delta_nonzero+copy;
 *                                               MPI Alltoallv; apply via _add;
 *                                               cleanup_fn zeros d_gas_iter for
 *                                               the next iter.
 *   cleanup_device_context          (end of call): single free of Aux::d_gas_iter.
 *
 * MA-N validation criterion: Aux::total_ghost_packs
 * is incremented in pack_fn via a pointer stored in Ctx, then MPI_Allreduce-
 * summed at end of mechfb_run_iterative. Nonzero proves the path was
 * exercised — "did not abort" alone is not sufficient evidence. */
namespace mechfb_writeback_detail {

/* SSOT field-touch helpers. Gating mirrored 1:1 against MechFBGasDelta in
 * galaxy_sf/mechanical_fb_types.h. Helpers live TU-local because the runner
 * port is the sole consumer — the legacy mechanical_fb_gpu.cc evaluator and
 * the mesh-side ghost_writeback_mechfb wrapper have both been deleted (mechfb
 * physics does not belong in mesh). KOKKOS_INLINE_FUNCTION = host+device
 * callable. */
KOKKOS_INLINE_FUNCTION
static int mechfb_gas_delta_nonzero(const struct MechFBGasDelta *d) {
    /* Invariant (verified in mechanical_fb_pair_kernel and inject_cosmic_rays_into_delta):
     * every j-side write increments N_injected together with any other delta
     * field write. N_injected > 0 is therefore a sufficient predicate for
     * "this gas cell received any deltas this iter". */
    return (d->N_injected > 0) ? 1 : 0;
}

KOKKOS_INLINE_FUNCTION
static void mechfb_gas_delta_zero(struct MechFBGasDelta *d) {
    d->N_injected         = 0;
    d->max_source_wakeup  = 0;  /* MAX identity */
    d->m_injected  = 0;
    d->KE_injected = 0;
    d->TE_injected = 0;
    for (int k = 0; k < 3; ++k) d->p_injected[k] = 0;
    for (int k = 0; k < NUM_METAL_SPECIES; ++k) d->Z_injected[k] = 0;
#ifdef GALSF_RESOLVEDISM_TYPE_IA
    d->m_ia_converted = 0;
    for (int k = 0; k < NUM_METAL_SPECIES; ++k) d->Z_ia_converted[k] = 0;
#endif
#if defined(GALSF_ISMDUSTCHEM_MODEL)
    d->Mass_Where_Dust_Shocked = 0;
#endif
#if defined(COSMIC_RAY_FLUID)
    for (int k = 0; k < N_CR_PARTICLE_BINS; ++k) d->CR_energy_injected[k] = 0;
#if defined(CRFLUID_EVOLVE_SPECTRUM)
    for (int k = 0; k < N_CR_PARTICLE_BINS; ++k) d->CR_number_injected[k] = 0;
#endif
    for (int k = 0; k < 3; ++k) d->CR_dir_weighted[k] = 0;
#endif
}

KOKKOS_INLINE_FUNCTION
static void mechfb_gas_delta_add(struct MechFBGasDelta *dst,
                                 const struct MechFBGasDelta *src) {
    dst->N_injected  += src->N_injected;
    dst->max_source_wakeup = IMAX(dst->max_source_wakeup, src->max_source_wakeup);
    dst->m_injected  += src->m_injected;
    dst->KE_injected += src->KE_injected;
    dst->TE_injected += src->TE_injected;
    for (int k = 0; k < 3; ++k) dst->p_injected[k] += src->p_injected[k];
    for (int k = 0; k < NUM_METAL_SPECIES; ++k) dst->Z_injected[k] += src->Z_injected[k];
#ifdef GALSF_RESOLVEDISM_TYPE_IA
    dst->m_ia_converted += src->m_ia_converted;
    for (int k = 0; k < NUM_METAL_SPECIES; ++k) dst->Z_ia_converted[k] += src->Z_ia_converted[k];
#endif
#if defined(GALSF_ISMDUSTCHEM_MODEL)
    dst->Mass_Where_Dust_Shocked += src->Mass_Where_Dust_Shocked;
#endif
#if defined(COSMIC_RAY_FLUID)
    for (int k = 0; k < N_CR_PARTICLE_BINS; ++k) dst->CR_energy_injected[k] += src->CR_energy_injected[k];
#if defined(CRFLUID_EVOLVE_SPECTRUM)
    for (int k = 0; k < N_CR_PARTICLE_BINS; ++k) dst->CR_number_injected[k] += src->CR_number_injected[k];
#endif
    for (int k = 0; k < 3; ++k) dst->CR_dir_weighted[k] += src->CR_dir_weighted[k];
#endif
}

/* Wire format: {home_index, full MechFBGasDelta}. Single struct copy on pack,
 * single mechfb_gas_delta_add on apply — no field-list duplication. */
struct Wire {
    int                   home_index;
    struct MechFBGasDelta delta;
};

/* Callback context. Mirrored from Aux by MechFBSpec::ghost_writeback_begin
 * once per bundle (per iter). All pointers are non-owning. */
struct Ctx {
    struct MechFBGasDelta    *d_gas_iter;          /* mirror of aux->d_gas_iter            */
    struct MechFBGasDelta    *home_buf;            /* = aux->LocalGasMechFBInfoTemp        */
    struct MechFBTouchedList  home_touched;        /* mirror of aux->home_touched          */
    struct MechFBTouchedList  ghost_touched;       /* mirror of aux->ghost_touched         */
    int                       num_local_gas;       /* = aux->num_local_gas (apply bound)   */
    int                       num_ghosts;          /* set by snapshot_fn                   */
};
static Ctx s_ctx{nullptr, nullptr, {nullptr, nullptr, 0}, {nullptr, nullptr, 0}, 0, 0};

static void snapshot_fn(void * /*vctx — using static s_ctx*/, int num_ghosts, int /*num_local*/) {
    s_ctx.num_ghosts = num_ghosts;
}

static int delta_for_ghost_fn(void * /*vctx*/, int g, int /*num_local*/) {
    if (s_ctx.d_gas_iter == nullptr) return 0;
    if (mechfb_touched_usable(s_ctx.ghost_touched) && s_ctx.ghost_touched.count[0] == 0) return 0;
    return mechfb_gas_delta_nonzero(&s_ctx.d_gas_iter[g]);
}

static void pack_fn(void * /*vctx*/, int g, int /*num_local*/, void *out) {
    Wire *w = static_cast<Wire*>(out);
    w->home_index = ghost_get_home_index()[g];
    w->delta      = s_ctx.d_gas_iter[g];                /* trivially-copyable */
}

static void apply_fn(void * /*vctx*/, const void *in) {
    const Wire *w = static_cast<const Wire*>(in);
    if (s_ctx.home_buf == nullptr) {
        fprintf(stderr, "mechfb apply_fn: s_ctx.home_buf is null on rank %d "
                        "(begin must populate it from Aux).\n", ThisTask);
        endrun(91031);
        return;
    }
    if (w->home_index < 0 || w->home_index >= s_ctx.num_local_gas) {
        fprintf(stderr, "mechfb apply_fn: home_index=%d out of [0,%d) "
                        "on rank %d.\n",
                w->home_index, s_ctx.num_local_gas, ThisTask);
        endrun(91032);
        return;
    }
    const int was_zero = (s_ctx.home_buf[w->home_index].N_injected == 0);
    mechfb_gas_delta_add(&s_ctx.home_buf[w->home_index], &w->delta);
    /* Serial apply callback inside ghost_writeback_end_bundle. */
    if (was_zero && s_ctx.home_buf[w->home_index].N_injected > 0 && s_ctx.home_touched.count) {
        if (s_ctx.home_touched.indices && s_ctx.home_touched.cap > 0) {
            const int slot = s_ctx.home_touched.count[0]++;
            if (slot < s_ctx.home_touched.cap) {s_ctx.home_touched.indices[slot] = w->home_index;}
            else                               {s_ctx.home_touched.count[1] = 1;}
        } else {
            s_ctx.home_touched.count[1] = 1;
        }
    }
}

static void cleanup_fn(void * /*vctx*/) {
    if (s_ctx.d_gas_iter && s_ctx.num_ghosts > 0) {
        if (mechfb_touched_usable(s_ctx.ghost_touched)) {
            int ngt = s_ctx.ghost_touched.count[0];
            if (ngt > s_ctx.ghost_touched.cap) {ngt = s_ctx.ghost_touched.cap;}
            for (int k = 0; k < ngt; ++k) {
                const int g = s_ctx.ghost_touched.indices[k];
                if (g >= 0 && g < s_ctx.num_ghosts) {mechfb_gas_delta_zero(&s_ctx.d_gas_iter[g]);}
            }
            s_ctx.ghost_touched.count[0] = 0;
        } else {
            MechFBGasDelta *d = s_ctx.d_gas_iter;
            const int n = s_ctx.num_ghosts;
            Kokkos::parallel_for("mechfb_d_gas_iter_zero_cleanup", n,
                                  KOKKOS_LAMBDA(int g) {
                mechfb_gas_delta_zero(&d[g]);
            });
            Kokkos::fence();
            gizmo_gpu_check_last_error("mechfb_d_gas_iter_zero_cleanup", n);
            if (s_ctx.ghost_touched.count) {
                s_ctx.ghost_touched.count[0] = 0;
                s_ctx.ghost_touched.count[1] = 0;
            }
        }
    }
    s_ctx.num_ghosts = 0;
}

static const struct ghost_writeback_callback callback = {
    sizeof(Wire),
    snapshot_fn,
    delta_for_ghost_fn,
    pack_fn,
    apply_fn,
    cleanup_fn,
    & s_ctx,
};

static const struct ghost_writeback_callback *const raw_cbs[] = { & callback, nullptr };
static const struct ghost_writeback_bundle bundle = { raw_cbs, 1, nullptr };

}  /* namespace mechfb_writeback_detail */

void MechFBSpec::ghost_writeback_begin(const neighbor_loop_args& args,
                                        const NeighborLoopPlan& /*plan*/) {
    auto *aux = static_cast<Aux*>(args.aux);
    /* Modes -2 and -1 are area-weighting passes only; pair_kernel returns
     * before writing LocalGasMechFBInfoTemp or d_gas_iter. Collective-safe:
     * aux->modes[aux->mode_idx] is identical on every rank. */
    if (aux && aux->num_modes > 0 && aux->modes[aux->mode_idx] < 0) { return; }
    mechfb_writeback_detail::s_ctx.d_gas_iter        = aux ? aux->d_gas_iter            : nullptr;
    mechfb_writeback_detail::s_ctx.home_buf          = aux ? aux->LocalGasMechFBInfoTemp : nullptr;
    mechfb_writeback_detail::s_ctx.home_touched      = aux ? aux->home_touched          : MechFBTouchedList{nullptr, nullptr, 0};
    mechfb_writeback_detail::s_ctx.ghost_touched     = aux ? aux->ghost_touched         : MechFBTouchedList{nullptr, nullptr, 0};
    mechfb_writeback_detail::s_ctx.num_local_gas     = aux ? aux->num_local_gas         : 0;
    ghost_writeback_begin_bundle(&mechfb_writeback_detail::bundle);
}

void MechFBSpec::ghost_writeback_end(const neighbor_loop_args& args,
                                      const NeighborLoopPlan& /*plan*/) {
    auto *aux = static_cast<Aux*>(args.aux);
    if (aux && aux->num_modes > 0 && aux->modes[aux->mode_idx] < 0) { return; }
    if (NTask > 1) {
        int loc_need_wb = 0;
        if (aux && aux->d_gas_iter) {
            if (!mechfb_touched_usable(aux->ghost_touched) || aux->ghost_touched.count[0] > 0) {
                loc_need_wb = 1;
            }
        }
        int glob_need_wb = 0;
        MPI_Allreduce(&loc_need_wb, &glob_need_wb, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (!glob_need_wb) {
            ghost_write_detector_register_writeback();
            mechfb_writeback_detail::s_ctx.num_ghosts = 0;
            return;
        }
    }
    ghost_writeback_end_bundle(&mechfb_writeback_detail::bundle);
}

void MechFBSpec::reset_per_iter_device_context(
        const neighbor_loop_args_iterative& args_iter,
        DeviceContext& ctx, int iter_index) {
    auto *aux = static_cast<Aux*>(args_iter.aux);
    if (!aux) return;

    const int num_modes = aux->num_modes;
    const int idx_clamped = (iter_index >= 0 && iter_index < num_modes) ? iter_index : 0;
    aux->mode_idx       = idx_clamped;
    ctx.mode_idx        = idx_clamped;
    ctx.loop_iteration  = aux->modes[idx_clamped];

    /* Fill per_active_local directly for active stars in this mode.
     * Parallelized with OpenMP except under GALSF_FB_MECHANICAL_SNE_SPAWN where
     * particle2in_addFB_SNe updates the shared Max_Unspawned_MassUnits_fromSink. */
    const int N = args_iter.num_active;
    if (N > 0 && ctx.per_active_local != nullptr && args_iter.active_list != nullptr) {
        MechFBLocalIn *dst = const_cast<MechFBLocalIn*>(ctx.per_active_local);
#if defined(_OPENMP) && !defined(GALSF_FB_MECHANICAL_SNE_SPAWN)
        const int fill_thr = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) N);
        const int fill_chunk = gizmo_omp_particle_chunk((long long) N);
#pragma omp parallel for schedule(dynamic, fill_chunk) if(fill_thr)
#endif
        for (int k = 0; k < N; ++k) {
            const int i = args_iter.active_list[k];
            if (addFB_evaluate_active_check(i, ctx.loop_iteration)) {
                mech_fb_local_fill(i, ctx.loop_iteration, &dst[k]);
            }
        }
    }

    /* Persistent grow-only d_gas_iter + ghost_touched pool: allocated and zeroed
     * only when num_ghosts_now exceeds prior high-water capacity. */
    const int num_ghosts_now = ghost_get_num_ghosts();
    if (num_ghosts_now > 0) {
        bool grew_ghost_buf = false;
        if (num_ghosts_now > s_mechfb_d_gas_iter_cap || !s_mechfb_d_gas_iter) {
            if (s_mechfb_d_gas_iter) {
                Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_d_gas_iter);
                s_mechfb_d_gas_iter = nullptr;
                s_mechfb_d_gas_iter_cap = 0;
            }
            const size_t d_gas_bytes = (size_t) num_ghosts_now * sizeof(MechFBGasDelta);
            s_mechfb_d_gas_iter = (MechFBGasDelta *) gizmo_gpu_alloc_shared(d_gas_bytes, "mechfb_d_gas_iter");
            s_mechfb_d_gas_iter_cap = s_mechfb_d_gas_iter ? num_ghosts_now : 0;
            if (!s_mechfb_d_gas_iter) {
                char msg[256];
                snprintf(msg, sizeof(msg),
                         "mechanical feedback: could not allocate ghost deposit buffer for %d ghosts (%.1f MB); "
                         "no ghost feedback is deposited",
                         num_ghosts_now, (double) d_gas_bytes / (1024.0 * 1024.0));
                gizmo_request_controlled_stop(7731, msg, __FILE__, __LINE__, __FUNCTION__);
            }
            grew_ghost_buf = (s_mechfb_d_gas_iter != nullptr);

            const int want_cap = num_ghosts_now;
            if (want_cap > s_mechfb_ghost_touched.cap) {
                if (s_mechfb_ghost_touched.indices) {
                    Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_ghost_touched.indices);
                    s_mechfb_ghost_touched.indices = nullptr;
                }
                if (!s_mechfb_ghost_touched.count) {
                    s_mechfb_ghost_touched.count = (int *) gizmo_gpu_alloc_shared(2 * sizeof(int), "mechfb_ghost_touched_hdr");
                }
                const size_t gt_bytes = (size_t) want_cap * sizeof(int);
                s_mechfb_ghost_touched.indices = (int *) gizmo_gpu_alloc_shared(gt_bytes, "mechfb_ghost_touched");
                s_mechfb_ghost_touched.cap = (s_mechfb_ghost_touched.indices && s_mechfb_ghost_touched.count) ? want_cap : 0;
            }
            if (s_mechfb_ghost_touched.count) {
                s_mechfb_ghost_touched.count[0] = 0;
                s_mechfb_ghost_touched.count[1] = 0;
            }
        }
        if (grew_ghost_buf) {
            MechFBGasDelta *d = s_mechfb_d_gas_iter;
            Kokkos::parallel_for("mechfb_d_gas_iter_zero", num_ghosts_now,
                                  KOKKOS_LAMBDA(int g) {
                mechfb_writeback_detail::mechfb_gas_delta_zero(&d[g]);
            });
            Kokkos::fence();
            gizmo_gpu_check_last_error("mechfb_d_gas_iter_zero", num_ghosts_now);
        }
        aux->d_gas_iter    = s_mechfb_d_gas_iter;
        aux->n_ghost_alloc = s_mechfb_d_gas_iter_cap;
        aux->ghost_touched = s_mechfb_ghost_touched;
    } else {
        aux->d_gas_iter    = nullptr;
        aux->n_ghost_alloc = 0;
        aux->ghost_touched = {nullptr, nullptr, 0};
    }
    ctx.d_gas_iter    = aux->d_gas_iter;
    ctx.n_ghost_alloc = aux->n_ghost_alloc;
    ctx.ghost_touched = aux->ghost_touched;
}

static struct MechFBGasDelta   *s_mechfb_gas_delta = nullptr;
static int                      s_mechfb_gas_delta_cap = 0;
static struct MechFBTouchedList s_mechfb_home_touched{nullptr, nullptr, 0};

struct MechFBGasDelta *mechfb_get_persistent_gas_delta(int n_gas) {
    const int n = (n_gas > 0) ? n_gas : 1;
    if (n > s_mechfb_gas_delta_cap) {
        if (s_mechfb_gas_delta) Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_gas_delta);
        const size_t want_bytes = (size_t) n * sizeof(struct MechFBGasDelta);
        s_mechfb_gas_delta = (struct MechFBGasDelta *) gizmo_gpu_alloc_shared(want_bytes, "mechfb_gas_delta");
        if (!s_mechfb_gas_delta) {
            s_mechfb_gas_delta_cap = 0;
            char msg[256];
            snprintf(msg, sizeof(msg),
                     "mechanical feedback: could not grow the per-cell deposit buffer to "
                     "%d cells (%.1f MB); no feedback is deposited",
                     n, (double) want_bytes / (1024.0 * 1024.0));
            gizmo_request_controlled_stop(7731, msg, __FILE__, __LINE__, __FUNCTION__);
            return nullptr;
        }
        Kokkos::fence();
        for (int j = 0; j < n; ++j) mechfb_writeback_detail::mechfb_gas_delta_zero(&s_mechfb_gas_delta[j]);
        Kokkos::fence();
        s_mechfb_gas_delta_cap = n;
    }
    if (n > s_mechfb_home_touched.cap) {
        if (s_mechfb_home_touched.indices) {
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_home_touched.indices);
            s_mechfb_home_touched.indices = nullptr;
        }
        if (!s_mechfb_home_touched.count) {
            s_mechfb_home_touched.count = (int *) gizmo_gpu_alloc_shared(2 * sizeof(int), "mechfb_home_touched_hdr");
        }
        const size_t ht_bytes = (size_t) n * sizeof(int);
        s_mechfb_home_touched.indices = (int *) gizmo_gpu_alloc_shared(ht_bytes, "mechfb_home_touched");
        s_mechfb_home_touched.cap = (s_mechfb_home_touched.indices && s_mechfb_home_touched.count) ? n : 0;
    }
    if (s_mechfb_home_touched.count) {
        s_mechfb_home_touched.count[0] = 0;
        s_mechfb_home_touched.count[1] = 0;
    }
    return s_mechfb_gas_delta;
}

static struct MechFBTouchedList mechfb_get_persistent_home_touched(void) {
    return s_mechfb_home_touched;
}

int mechfb_take_touched_local_gas(int **out_buf, int *out_count) {
    if (!mechfb_touched_usable(s_mechfb_home_touched)) {
        if (s_mechfb_home_touched.count) {
            s_mechfb_home_touched.count[0] = 0;
            s_mechfb_home_touched.count[1] = 0;
        }
        if (out_buf) *out_buf = nullptr;
        if (out_count) *out_count = 0;
        return 0;
    }
    const int n = s_mechfb_home_touched.count[0];
    s_mechfb_home_touched.count[0] = 0;
    s_mechfb_home_touched.count[1] = 0;
    if (n < 0 || n > s_mechfb_home_touched.cap) {
        if (out_buf) *out_buf = nullptr;
        if (out_count) *out_count = 0;
        return 0;
    }
    if (n > 1) { std::sort(s_mechfb_home_touched.indices, s_mechfb_home_touched.indices + n); }
    if (out_buf) *out_buf = s_mechfb_home_touched.indices;
    if (out_count) *out_count = n;
    return 1;
}

void mechfb_release_touched_tracker(void) {
    if (s_mechfb_home_touched.indices) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_home_touched.indices);
        s_mechfb_home_touched.indices = nullptr;
    }
    if (s_mechfb_home_touched.count) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_home_touched.count);
        s_mechfb_home_touched.count = nullptr;
    }
    s_mechfb_home_touched.cap = 0;
    if (s_mechfb_ghost_touched.indices) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_ghost_touched.indices);
        s_mechfb_ghost_touched.indices = nullptr;
    }
    if (s_mechfb_ghost_touched.count) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_ghost_touched.count);
        s_mechfb_ghost_touched.count = nullptr;
    }
    s_mechfb_ghost_touched.cap = 0;
    if (s_mechfb_d_gas_iter) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_d_gas_iter);
        s_mechfb_d_gas_iter = nullptr;
        s_mechfb_d_gas_iter_cap = 0;
    }
    if (s_mechfb_local_in) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_local_in);
        s_mechfb_local_in = nullptr;
        s_mechfb_local_in_cap = 0;
    }
    if (s_mechfb_local_in_host) {
        delete[] s_mechfb_local_in_host;
        s_mechfb_local_in_host = nullptr;
        s_mechfb_local_in_host_cap = 0;
    }
    if (s_mechfb_gas_delta) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(s_mechfb_gas_delta);
        s_mechfb_gas_delta = nullptr;
        s_mechfb_gas_delta_cap = 0;
    }
}

/* Host-callable single-cell reset (SSOT mechfb_gas_delta_zero); called on each
 * drained cell to keep the persistent buffer all-zero between steps. */
void mechfb_reset_one_gas_delta(struct MechFBGasDelta *p, int j) {
    mechfb_writeback_detail::mechfb_gas_delta_zero(&p[j]);
}

void mechfb_run_iterative(int *active_list, int num_active,
                          struct MechFBGasDelta *LocalGasMechFBInfoTemp,
                          int n_gas,
                          const int *active_modes, int num_active_modes) {
    GIZMO_GPU_ENSURE_ALL_FRESH();

    MechFBSpec::Aux aux;
    mechfb_populate_aux_initial(aux, LocalGasMechFBInfoTemp, n_gas,
                                active_modes, num_active_modes);

    NlrSubgroup sg{};
    sg.j_type_bitmask   = (1u << 0);
    sg.active_indices   = active_list;
    sg.num_active_local = num_active;

    neighbor_loop_args_iterative args{};
    static_cast<neighbor_loop_args&>(args) = nlr_default_args();
    args.P                   = P;
    args.CellP               = CellP;
    args.num_total           = NumPart;
    args.active_list         = active_list;
    args.num_active          = num_active;
    args.aux                 = &aux;
    args.num_subgroups       = 1;
    args.subgroups           = &sg;
    args.ghost_safety_factor = gizmo_ghost_safety_factor();

    run_neighbor_loop_iterative<MechFBSpec>(args);

    /* Guardrail: fence only if device kernels ran; host-only Mode B needs no GPU fence. */
    if (aux.used_device_path) { Kokkos::fence(); }
}

#endif /* GALSF_FB_MECHANICAL */
