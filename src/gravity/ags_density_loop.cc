/* gravity/ags_density_loop.cc — host-only hooks + ghost-writeback manifest
 * for AgsDensitySpec.
 *
 * KOKKOS_INLINE_FUNCTION hooks (load_active, load_neighbor, pair_kernel,
 * zero_accum, active_subgroup_key) and the inline pair body
 * (ags_density_pair_kernel_body) live in gravity/ags_density_loop.h. This
 * TU holds:
 *   - host-side per-active radius + per-call scalar capture
 *   - populate / cleanup of the device context (single sticky-call-scope
 *     need_wakeup_uvm scratch — no per-iter reset, since it accumulates
 *     across all iters of the call)
 *   - apply_active_writeback (no-op for AgsDensitySpec — after_iter writes
 *     post-processed values to P[i] directly on host)
 *   - merge_accum (Mode B remote peer merge — manifest pattern)
 *   - after_iter (legacy convergence test + bisection; also syncs
 *     P[i].AGS_KernelRadius every iter)
 *   - ghost-writeback bundle manifest (PARTICLE_MAX wakeup) + lifecycle
 *
 * Replaces the now-deleted gravity/ags_density_gpu.cc (retired in the
 * cleanup after two-binary parity passed).
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"  /* MUST precede allvars.h: installs device-pass `#define All AllDeviceMirror` redirect before cell_data.h is parsed */
#include "../declarations/allvars.h"
#include "../declarations/gpu_numeric_macros.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"               /* MUST precede ags_density_loop.h */
#include "../mesh/ghost_writeback.h"
#include "../mesh/ghost_writeback_ops.h"
#include "../mesh/ghost_symlist_lifecycle.h"  /* gizmo_ghost_safety_factor */
#include "ags_density_loop.h"

#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE

/* AGS_DSOFT_TOL (softening growth tolerance per step) is defined globally in
 * precompiler_logic.h so after_iter's minsoft/maxsoft clamp matches the AGS
 * radius solver in gravity/ags_rkern.cc. */

/* ============================================================================
 * PHYSICS HOOKS
 * ========================================================================== */

double AgsDensitySpec::search_radius(const neighbor_loop_args& args,
                                      int /*active_slot*/, int i)
{
    return (double)args.P[i].AGS_KernelRadius;
}

/* Per-call scalars — snapshot TimeBinActive[] + AGS limits + cosmology
 * factors once per outer call. The kernel reads scalars.TimeBinActive[]
 * by value (captured into the device lambda via the runner's
 * trivially-copyable CallScalars staging).
 *
 * Uses nlr_host_all_ptr() for explicit host-snapshot intent — the underlying
 * macro redirect is now device-pass-only, but the accessor convention
 * documents which side of host/device this read lives on. A bug here
 * originally surfaced via debug-trace instrumentation (AGS_DesNumNgb=0
 * → bisection inversion → radius collapse → endrun(888)). */
AgsDensitySpec::CallScalars
AgsDensitySpec::populate_call_scalars(const neighbor_loop_args& /*args*/)
{
    const struct global_data_all_processes *h = nlr_host_all_ptr();
    CallScalars scalars;
    scalars.common = nlr_common_scalars_from_all();
    for(int k = 0; k < TIMEBINS; k++) scalars.TimeBinActive[k] = TimeBinActive[k];
    scalars.Time                   = h->Time;
    scalars.TimeBegin              = h->TimeBegin;
    scalars.AGS_DesNumNgb          = h->AGS_DesNumNgb;
    scalars.AGS_MaxNumNgbDeviation = h->AGS_MaxNumNgbDeviation;
    scalars.fac_mu                 = -3.0 / h->cf_atime;
    return scalars;
}

/* ============================================================================
 * DEVICE CONTEXT LIFECYCLE
 *
 * populate allocates + zeros ctx.need_wakeup_uvm (single UVM int).
 * cleanup propagates ctx.need_wakeup_uvm into NeedToWakeupParticles_local
 * (legacy ags_density_gpu.cc:210 path) and frees the UVM.
 *
 * STICKY ACROSS ITERS — a per-iter reset would lose non-final-iter
 * wakeups (iter 1 writes, iter N doesn't, cleanup sees 0). The flag
 * accumulates across all iters of the iterative call;
 * legacy ran one evaluator-call per outer iter so the legacy
 * *d_need_wakeup was per-call too. There is NO reset_per_iter_device_context
 * hook for AgsDensitySpec.
 *
 * Runs unconditionally via NlrDeviceContextCleanupGuard at runner exit on
 * every dispatch path.
 * ========================================================================== */

void AgsDensitySpec::populate_device_context(const neighbor_loop_args& /*args*/,
                                              DeviceContext& ctx)
{

    /* Single-int UVM scratch — pair_kernel atomic_or-s a 1 here on any
     * wakeup write. Accumulates across all iters; cleanup_device_context
     * propagates to NeedToWakeupParticles_local once at runner exit. */
    ctx.need_wakeup_uvm = NULL;
    ctx.wakeup_dirty = wakeup_sidecar_device_view();   /* global UVM sidecar; kernel marks on wakeup */
    int *nw = (int *) gizmo_gpu_alloc_shared(sizeof(int), NULL);
    if(!nw) {
        ctx.populate_failed = 1;
        gizmo_request_controlled_stop(7724,
            "adaptive-softening density: could not stage the wakeup flag; "
            "the kernel radii are not updated",
            __FILE__, __LINE__, __FUNCTION__);
        return;
    }
    *nw = 0;
    ctx.need_wakeup_uvm = nw;
}

void AgsDensitySpec::cleanup_device_context(const neighbor_loop_args& /*args*/,
                                             DeviceContext& ctx)
{
    if(ctx.need_wakeup_uvm) {
        if(*ctx.need_wakeup_uvm) {
            /* Path 1 of design v0.4.2 §6: active rank's local-side wakeup
             * write raises the global flag. Path 2 (home rank receiving
             * cross-rank delta) is handled inside ghost_writeback.cc when
             * wakeups_applied > 0. */
            NeedToWakeupParticles_local = 1;
        }
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(ctx.need_wakeup_uvm);
        ctx.need_wakeup_uvm = nullptr;
    }
}

/* ============================================================================
 * APPLY_ACTIVE_WRITEBACK — NO-OP for AgsDensitySpec.
 *
 * The original per_active_accum[active_slot] write was multi-subgroup-
 * collision-prone (active_slot is subgroup-local). The cleaner design is:
 * after_iter writes the post-processed values
 * directly to P[i] on host (legacy semantics — rkern.cc:179-196 does the
 * same). The caller's post-runner finalize pass reads P[i] for the
 * final-final operations (rkern.cc:431-453). No host aux buffer needed.
 *
 * This hook stays declared (Spec contract requirement) but does nothing.
 * Runner invokes it but the call collapses to no work.
 * ========================================================================== */
void AgsDensitySpec::apply_active_writeback(const neighbor_loop_args& /*args*/,
                                             int                       /*active_slot*/,
                                             int                       /*i*/,
                                             const AccumData&          /*accum*/)
{
    /* Intentionally empty — see banner. */
}


/* ============================================================================
 * AFTER_ITER — per-active per-iter post-process + convergence test.
 *
 * Legacy equivalent: gravity/ags_rkern.cc:174-405 (the inner block of the
 * outer do-while loop). Verbatim port with these changes:
 *
 *   - Per-iter accumulator is the runner's AccumData `accum` (zero_accum
 *     resets per iter) — replaces direct P[ii].NumNgb mutation that legacy
 *     uses as cross-bm-subgroup scratch. Each active belongs to exactly
 *     one bm subgroup (actives_partition_by_subgroup=true), so no cross-
 *     subgroup merge is needed; accum is the single source.
 *
 *   - Iterative state (Left, Right, AGS_Prev, set_to_max/minrkern flags)
 *     lives in IterScratch (ctx.scratch), not in standalone arrays as in
 *     legacy.
 *
 *   - Radius mutation is via IterResult::AdjustRadius (runner-owned); we
 *     never write to P[i].AGS_KernelRadius directly in the loop. The
 *     final converged radius lands in P[i].AGS_KernelRadius via the
 *     post-runner caller scatter.
 *
 *   - Post-processed per-iter values (normalized NumNgb, inverted
 *     DrkernNgbFactor, Particle_DivVel correction, etc.) are written to
 *     P[i] here on the host as a side-effect — matches legacy lines
 *     183-196 which do the same. These values are read by the runner's
 *     next iter's pair_kernel ONLY via the runner accum path (kernel does
 *     not read P[i].NumNgb on subsequent iters), so the side-effect is
 *     contained.
 *
 *   - TimeBin negation (legacy line 279 / 403) is NOT done here — design
 *     v0.4.2 §10.5 lock: TimeBin marker stays caller-side post-runner.
 *
 *   - AGS_FACE_CALCULATION_IS_ACTIVE NV_T inversion IS done here (below):
 *     the accumulated raw moment matrix is inverted into the symmetric face
 *     operator P[i].NV_T via ags_invert_nvt_for_faces, and its condition
 *     number drives the neighbor-count expansion in the convergence block.
 * ========================================================================== */
IterResult AgsDensitySpec::after_iter(const AfterIterContext<AgsDensitySpec>& ctx,
                                       const AccumData&                       accum)
{
    int stop_code = 0;
    const IterResult r = after_iter_body(P, ctx.i, ctx.iter_index, ctx.h_search_current,
                                         ctx.scalars, ctx.scratch, accum, ThisTask, stop_code);
    if(stop_code) {endrun(stop_code);}
    return r;
}

/* ============================================================================
 * GHOST WRITEBACK MANIFEST (first iterative ghost-writeback user).
 *
 * Single op: PARTICLE_MAX(wakeup). Operates on positive-int wakeup values
 * (wakeup_flag_from_timebin encoding) after the writer fix —
 * cross-rank propagation now correctly delivers the shortest-step request to
 * the home rank's P[j].wakeup.
 *
 * The bundle only applies P[j].wakeup on the home rank (PARTICLE_MAX merge);
 * it does NOT raise NeedToWakeupParticles_local. The global wakeup flag is
 * raised from the sticky need_wakeup_uvm counter on any rank that generated
 * a wakeup inside the pair body (see cleanup_device_context), and
 * timestep.cc's MPI_Allreduce then makes all ranks process the reverse-comm'd
 * P[j].wakeup. (Previously the now-deleted ghost_writeback_wakeup helper set
 * the global flag itself; the runner's bundle does not have that side
 * effect.)
 * ========================================================================== */
GHOST_WRITEBACK_BUNDLE_BEGIN(ags_density)
    GHOST_WRITEBACK_PARTICLE_MAX(wakeup)
GHOST_WRITEBACK_BUNDLE_END(ags_density)

/* ghost_write_detector_begin/end: runner default (loop_name = "ags_density"). */

void AgsDensitySpec::ghost_writeback_begin(const neighbor_loop_args& /*args*/,
                                            const NeighborLoopPlan& /*plan*/)
{
    ghost_writeback_begin_bundle(ags_density_ghost_writeback_bundle_ptr());
}

void AgsDensitySpec::ghost_writeback_end(const neighbor_loop_args& /*args*/,
                                          const NeighborLoopPlan& /*plan*/)
{
    ghost_writeback_end_bundle(ags_density_ghost_writeback_bundle_ptr());
}

/* AGS field parity was validated by the retired two-binary route: the runner
 * build against a post-fix legacy build. */

/* ============================================================================
 * ags_density() — runner-driven caller surface.
 *
 * Replaces the legacy ags_density() body that used to live in
 * gravity/ags_rkern.cc; the legacy body and its GIZMO_NLR_AGSDENSITY_USE_LEGACY
 * two-binary-parity compile gate were retired after parity passed on Vista.
 *
 *   1. Per-active pre-loop init (legacy rkern.cc:94-98): for each
 *      ags-active i, capture entry-time AGS_KernelRadius into the
 *      AGS_Prev[] array for the final-final pass's minsoft/maxsoft
 *      clamp; reset P[i].wakeup=0 and P[i].AGS_vsig=0.
 *
 *   2. Build per-bm subgroup partition (legacy rkern.cc:112-128):
 *      ags_gravity_kernel_shared_BITFLAG(P[i].Type) is a pure function of
 *      Type, so each active belongs to exactly one bm group (the runner's
 *      partition assertion checks this every iter under DEBUG). Allreduce the bm-presence mask so all
 *      ranks see the same subgroup ordering (empty-on-this-rank subgroups
 *      get nullptr active_indices + num_active_local=0).
 *
 *   3. Ghost lifecycle is the runner's: its Mode A import is request-driven
 *      for this loop's own sources and types, with per-iter regrow inside
 *      `rebuild_mode_a_arena_and_ctx_for_current_active_union`; Mode B and
 *      Mode D import nothing.
 *
 *   4. run_neighbor_loop_iterative<AgsDensitySpec>(args) — owns the iter
 *      loop, per-iter pair_kernel dispatch, per-iter after_iter call which
 *      writes post-processed values + new AGS_KernelRadius to P[i].
 *
 *   5. Final-final pass (legacy rkern.cc:431-453, verbatim): AGS_zeta
 *      normalization + NumNgb cube-root. Uses AGS_Prev[i] for the
 *      minsoft/maxsoft clamp; reads/writes P[i] directly.
 *
 *   6. Timing accounting (legacy rkern.cc:456-458).
 *
 * No outer do-while, no per-iter ghost_writeback_zero_wakeup /
 * ghost_writeback_wakeup ladder (the runner's bundle + Spec ghost_writeback
 * hooks subsume it; the legacy wakeup helpers were retired in the cleanup).
 * ========================================================================== */

void ags_density(void)
{
    cpu_charge(CPU_MISC, measure_time());
    double t00_truestart = my_second(); double child0_span = CPU_ChildCharged;

    /* Canonical host All accessor — stylistic intent-tag for host-snapshot
     * reads in this scope. The redirect is device-pass-only,
     * so bare All.* would also be correct here; the accessor documents that
     * these reads run on the host pass. Used at three sites below outside
     * Spec::populate_call_scalars. */
    const struct global_data_all_processes *host_all = nlr_host_all_ptr();

    /* (1) & (2) Single pass over ActiveParticleList: apply ags_density_isactive()
     * side effects, record previous softening only for active AGS particles
     * (O(N_active) instead of O(NumPart)), initialize per-active fields, and
     * build deterministic per-bm subgroup partitions. */
    struct AgsActivePrev {
        int     idx;
        MyFloat prev_h;
    };
    std::vector<AgsActivePrev> ags_all_active;
    std::map<int, std::vector<int>> bm_groups_host;
    uint64_t local_bm_presence = 0;
    const size_t n_act_all = ActiveParticleList.size();
#ifdef _OPENMP
    if(n_act_all >= 8192) {
        const int nthr = omp_get_max_threads();
        struct AgsActiveItem {
            int     idx;
            int     bm;
            MyFloat prev_h;
        };
        std::vector<std::vector<AgsActiveItem>> thr_items((size_t) nthr);
        std::vector<uint64_t> thr_bm_mask((size_t) nthr, 0);
        const int *act_ptr = ActiveParticleList.data();
#pragma omp parallel for schedule(static, 1) num_threads(nthr)
        for(int t = 0; t < nthr; t++) {
            const size_t b0 = (n_act_all * (size_t) t) / (size_t) nthr;
            const size_t b1 = (n_act_all * (size_t) (t + 1)) / (size_t) nthr;
            auto &vec = thr_items[(size_t) t];
            uint64_t mask = 0;
            for(size_t k = b0; k < b1; k++) {
                const int i = act_ptr[k];
                const int solves = ags_density_isactive(i);
                host_walk_shadow_update_particle(i);
                if(solves) {
                    const MyFloat prev_h = P[i].AGS_KernelRadius;
                    P[i].AGS_vsig   = 0;
                    P[i].wakeup     = 0;
                    const int bm = ags_gravity_kernel_shared_BITFLAG(P[i].Type);
                    vec.push_back({i, bm, prev_h});
                    if(bm > 0 && bm < 64) { mask |= (1ULL << bm); }
                }
            }
            thr_bm_mask[(size_t) t] = mask;
        }
        size_t total_ags_active = 0;
        for(int t = 0; t < nthr; t++) {
            total_ags_active += thr_items[(size_t) t].size();
            local_bm_presence |= thr_bm_mask[(size_t) t];
        }
        ags_all_active.reserve(total_ags_active);
        for(int t = 0; t < nthr; t++) {
            for(const auto &it : thr_items[(size_t) t]) {
                ags_all_active.push_back({it.idx, it.prev_h});
                if(it.bm > 0 && it.bm < 64) {
                    bm_groups_host[it.bm].push_back(it.idx);
                }
            }
        }
    } else
#endif
    {
        for (int i : ActiveParticleList) {
            const int solves = ags_density_isactive(i);
            host_walk_shadow_update_particle(i);
            if(solves) {
                ags_all_active.push_back({i, P[i].AGS_KernelRadius});
                P[i].AGS_vsig   = 0;
                P[i].wakeup     = 0;
                int bm = ags_gravity_kernel_shared_BITFLAG(P[i].Type);
                if(bm > 0 && bm < 64) {
                    bm_groups_host[bm].push_back(i);
                    local_bm_presence |= (1ULL << bm);
                }
            }
        }
    }
    uint64_t global_bm_presence = local_bm_presence;
    if(NTask > 1) {
        MPI_Allreduce(&local_bm_presence, &global_bm_presence, 1,
                      MPI_UINT64_T, MPI_BOR, MPI_COMM_WORLD);
    }

    /* Build NlrSubgroup array. ALL ranks enter with the same subgroup
     * ordering (per global_bm_presence); ranks with no actives for a
     * particular bm contribute num_active_local=0 + null active_indices. */
    std::vector<NlrSubgroup> subgroups;
    std::vector<std::vector<int>> subgroup_actives_storage;
    int total_active_local = 0;
    for(int bm = 1; bm < 64; bm++) {
        if(!(global_bm_presence & (1ULL << bm))) continue;
        std::vector<int> actives_for_bm;
        auto it = bm_groups_host.find(bm);
        if(it != bm_groups_host.end()) actives_for_bm = std::move(it->second);
        subgroup_actives_storage.push_back(std::move(actives_for_bm));
        NlrSubgroup sg{};
        sg.j_type_bitmask   = (unsigned int)bm;
        sg.num_active_local = (int)subgroup_actives_storage.back().size();
        sg.active_indices   = (sg.num_active_local > 0)
                              ? subgroup_actives_storage.back().data()
                              : nullptr;
        subgroups.push_back(sg);
        total_active_local += sg.num_active_local;
    }

    if(subgroups.empty()) {
        /* No globally-active AGS particles. Skip the runner call entirely
         * (runner asserts num_subgroups >= 1 at entry). */
        double t1 = my_second(); cpu_chain_sync(t1);
        cpu_charge(CPU_AGSDENSMISC, cpu_minus_children(timediff(t00_truestart, t1), child0_span));
        return;
    }

    /* Concatenated active list across subgroups (runner's args.active_list).
     * Each active particle appears in exactly one subgroup, so the
     * concatenation has no duplicates. */
    std::vector<int> active_list_concat;
    active_list_concat.reserve(total_active_local);
    for(const auto& sg_actives : subgroup_actives_storage) {
        for(int i : sg_actives) active_list_concat.push_back(i);
    }

    /* (3) The runner owns the ghost lifecycle: on a path that imports, it imports
       exactly this loop's neighbours for exactly these sources, and the other paths
       import nothing.  An all-types import here would only be torn down again. */
    double ags_ghost_safety = gizmo_ghost_safety_factor();

    /* (4) Build iterative args + drive the runner. */
    AgsDensitySpec::Aux aux{};                    /* empty per design v0.4.3 */

    neighbor_loop_args_iterative args{};
    static_cast<neighbor_loop_args&>(args) = nlr_default_args();
    args.P                   = P;
    args.CellP               = (host_all->TotN_gas > 0) ? CellP : nullptr;
    args.num_total           = NumPart;
    args.active_list         = (total_active_local > 0)
                               ? active_list_concat.data() : nullptr;
    args.num_active          = total_active_local;
    args.aux                 = &aux;
    args.num_subgroups       = (int)subgroups.size();
    args.subgroups           = subgroups.data();
    args.ghost_safety_factor = ags_ghost_safety;

    /* The runner span is the loop's compute; everything around it is the
     * caller's own work and stays in the misc bucket. Same split density()
     * reports. */
    const double t_runner_start = my_second(); const double child0_runner = CPU_ChildCharged;
    run_neighbor_loop_iterative<AgsDensitySpec>(args);
    const double t_runner = cpu_minus_children(timediff(t_runner_start, my_second()), child0_runner);
    cpu_charge(CPU_AGSDENSCOMPUTE, t_runner);

    /* Post-runner cleanup. */
    if(NTask > 1) ghost_exchange_cleanup();

    /* (5) Final-final pass — AGS_zeta normalization + NumNgb cube-root.
     * Verbatim from legacy rkern.cc:431-453, operating over the dense active
     * AGS list in parallel without rescanning inactive particles. */
    {
        const size_t n_ags_act = ags_all_active.size();
        const AgsActivePrev *ags_ptr = ags_all_active.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n_ags_act))
#endif
        for(size_t slot = 0; slot < n_ags_act; slot++) {
            const int i = ags_ptr[slot].idx;
            const MyFloat prev_h = ags_ptr[slot].prev_h;
            if((P[i].Mass > 0) && (P[i].AGS_KernelRadius > 0) && (P[i].NumNgb > 0)) {
                double minsoft = ags_return_minsoft(i);
                double maxsoft = ags_return_maxsoft(i);
                minsoft = DMAX(minsoft, prev_h * AGS_DSOFT_TOL);
                maxsoft = DMIN(maxsoft, prev_h / AGS_DSOFT_TOL);
#ifdef AGS_ZETA_IN_FORCE
                P[i].AGS_zeta = 1;   /* the pair sum is taken by AGSForce_calc, which multiplies it into what this pass stores */
#endif
                if((P[i].AGS_KernelRadius >= maxsoft) || (P[i].AGS_KernelRadius <= minsoft)) { P[i].AGS_zeta = 0; } /* radius held at a limit: it does not vary with the density, so no correction term */

                double z0 = P[i].AGS_zeta * P[i].AGS_KernelRadius /   /* the pair sum carries its symmetrization factor */
                            (NUMDIMS * P[i].Mass * P[i].NumNgb /
                             (VOLUME_NORM_COEFF_FOR_NDIMS *
                              pow(P[i].AGS_KernelRadius, NUMDIMS)));
                double h_eff = 2.0 * (KERNEL_CORE_SIZE *
                                      host_all->ForceSoftening[P[i].Type]);
                double Prho = 0 * h_eff * h_eff / 2.0;
                if(P[i].Particle_DivVel > 0) Prho = -Prho;
                P[i].AGS_zeta = P[i].Mass * P[i].Mass * P[i].DrkernNgbFactor *
                                (z0 + Prho);
                P[i].NumNgb = pow(P[i].NumNgb, 1.0 / NUMDIMS);
            } else {
                P[i].AGS_zeta         = 0;
                P[i].NumNgb           = 0;
                P[i].AGS_KernelRadius = host_all->ForceSoftening[P[i].Type];
            }
        }
    }

    host_walk_shadow_update_indices(active_list_concat.data(), (int)active_list_concat.size());

    /* (6) Timing accounting. */
    double t1 = my_second(); cpu_chain_sync(t1);
    double timeall = cpu_minus_children(timediff(t00_truestart, t1), child0_span);
    /* The caller's own share: the whole call less the runner span charged above. */
    cpu_charge(CPU_AGSDENSMISC, timeall - t_runner);
}

#endif /* AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE */
