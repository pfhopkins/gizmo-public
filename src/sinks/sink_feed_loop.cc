/* sinks/sink_feed_loop.cc — host-only hooks for SinkFeedSpec.
 *
 * KOKKOS_INLINE_FUNCTION hooks (load_active, load_neighbor, pair_kernel,
 * zero_accum) and the inline pair body (sink_feed_pair_kernel) live in
 * sink_feed_loop.h so they inline from device kernels (Mode A) and host
 * walkers (Mode B). This translation unit holds host-only hooks: per-active
 * radius, per-call scalars capture (with sink_feed-unique RNG shift),
 * populate/cleanup_device_context (UVM staging for per-active
 * SinkFeedLocalIn), apply_active_writeback, merge_accum, and the
 * ghost-writeback manifest + lifecycle hooks.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"  /* MUST precede allvars.h: installs device-pass `#define All AllDeviceMirror` redirect before cell_data.h is parsed */
#include "../declarations/allvars.h"
#include "../declarations/gpu_numeric_macros.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"               /* MUST precede sink_feed_loop.h */
#include "../mesh/ghost_writeback.h"      /* scaffold + detector */
#include "../mesh/ghost_writeback_ops.h"  /* manifest macros */
#include "sink_feed_loop.h"

#ifdef SINK_PARTICLES

/* ============================================================================
 * ACTIVE PREDICATE
 * sink_isactive plus a TimeBin guard.
 * ========================================================================== */

int sink_feed_is_active(int i)
{
    /* The same predicate sink_start() used to assign P[i].IndexMapToTempStruc and size
       SinkTempInfo (sink_isactive: Type 5, mass, kernel, and under SINK_INTERACT_ON_GAS_TIMESTEP
       a density pass this step). A sink active here but skipped there carries a stale index
       and reads/writes SinkTempInfo out of bounds. */
    if(!sink_isactive(i)) return 0;
    if(P[i].TimeBin < 0) return 0;
    return 1;
}

/* ============================================================================
 * PHYSICS HOOKS
 * ========================================================================== */

double SinkFeedSpec::search_radius(const neighbor_loop_args& args,
                                    int /*active_slot*/, int i)
{
    return (double)args.P[i].KernelRadius;
}

/* Per-call scalars, including the event time of the stochastic draws. */
SinkFeedSpec::CallScalars
SinkFeedSpec::populate_call_scalars(const neighbor_loop_args& /*args*/)
{
    /* Uses nlr_host_all_ptr() for explicit host-snapshot intent. The
     * redirect is device-pass-only, so bare All.* in this host
     * hook would also be correct; the accessor documents that these reads
     * run on the host pass. */
    const struct global_data_all_processes *h = nlr_host_all_ptr();
    CallScalars scalars;
    scalars.common                 = nlr_common_scalars_from_all();
    scalars.sink_radius_grav       = SinkParticle_GravityKernelRadius;
#if defined(SINK_WIND_KICK) || defined(SINK_WIND_SPAWN)
    scalars.sink_accreted_fraction = h->Sink_accreted_fraction;
#else
    scalars.sink_accreted_fraction = 0.0;  /* All.Sink_accreted_fraction only exists under
                                              SINK_WIND_KICK || SINK_WIND_SPAWN; pair-body
                                              readers are all under matching #ifdefs, so the
                                              fallback value is never observed. */
#endif
#if defined(SINK_RIAF_SUBEDDINGTON_MODEL) && defined(SINK_WIND_SPAWN) && defined(SINK_SWALLOWGAS) && !defined(SINK_GRAVCAPTURE_GAS) && !defined(SINGLE_STAR_SINK_DYNAMICS)
    scalars.spawned_wind_cell_id = h->SpawnedWindCellID;
#endif
    scalars.rng_ti                 = (uint64_t)h->Ti_Current;
    return scalars;
}

/* Copy AccumData into args.aux->per_active_accum[active_slot]. The caller
 * (sinks/sink_feed.cc::sink_feed_loop) reads per_active_accum after the
 * runner returns and applies physics-specific reductions (SinkTempInfo
 * additive scatter, P[i] potential-min pair) via the caller-side scatter
 * manifest. */
void SinkFeedSpec::apply_active_writeback(const neighbor_loop_args& args,
                                           int active_slot, int /*i*/,
                                           const AccumData& accum)
{
    Aux *aux = nlr_aux<SinkFeedSpec>(args);
    aux->per_active_accum[active_slot] = accum;
}


/* ============================================================================
 * DEVICE CONTEXT LIFECYCLE
 *
 * populate_device_context allocates a UVM array of SinkFeedLocalIn[N] and
 * copies in from args.aux->host_locals (which the caller fills on host
 * before run_neighbor_loop using sink_feed_local_fill semantics). Device-
 * side load_active reads dctx.per_active_local[aa].
 *
 * cleanup_device_context frees the UVM. Runs unconditionally via
 * NlrDeviceContextCleanupGuard at runner exit (any path — Mode A,
 * Mode B local, Mode B remote).
 * ========================================================================== */

void SinkFeedSpec::populate_device_context(const neighbor_loop_args& args,
                                            DeviceContext& ctx)
{
    /* Null all UVM pointers BEFORE any early-return so cleanup is safe on
     * every path. */
    ctx.per_active_local  = nullptr;
#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
    ctx.binary_merge_eligible = nullptr;
#endif

    Aux *aux = nlr_aux<SinkFeedSpec>(args);
    const int N = args.num_active;
    if(N > 0) {
        if(ctx.host_only) {
            /* Mode B host path: read host_locals directly with zero UVM alloc/cudaFree. */
            ctx.per_active_local = aux->host_locals;
        } else {
            SinkFeedLocalIn *uvm = (SinkFeedLocalIn *)
                gizmo_gpu_alloc_shared((size_t) N * sizeof(SinkFeedLocalIn), NULL);
            if(!uvm) {
                ctx.populate_failed = 1;
                char msg[256];
                snprintf(msg, sizeof(msg),
                         "sink feedback: could not stage %d active sinks (%.1f MB); "
                         "no accretion or feedback is applied",
                         N, (double)((size_t) N * sizeof(SinkFeedLocalIn)) / (1024.0 * 1024.0));
                gizmo_request_controlled_stop(7730, msg, __FILE__, __LINE__, __FUNCTION__);
                return;
            }
            std::memcpy(uvm, aux->host_locals, N * sizeof(SinkFeedLocalIn));
            ctx.per_active_local = uvm;
        }
    }

#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
    /* Host-only Mode B evaluates is_star_eligible_for_binary_merge_away(j) inline
     * in load_neighbor for Type==5 candidates (O(N_sink_cands) instead of O(NumPart)).
     * Device paths stage the eligibility byte array in parallel. */
    if(!ctx.host_only) {
        const int n_total = ctx.num_total;
        if(n_total > 0) {
            unsigned char *elig = (unsigned char *)
                gizmo_gpu_alloc_shared((size_t) n_total * sizeof(unsigned char), NULL);
            if(!elig) {
                ctx.populate_failed = 1;
                char msg[256];
                snprintf(msg, sizeof(msg),
                         "sink feedback: could not stage the binary-merge eligibility "
                         "flags for %d particles (%.1f MB)",
                         n_total, (double) n_total / (1024.0 * 1024.0));
                gizmo_request_controlled_stop(7730, msg, __FILE__, __LINE__, __FUNCTION__);
                return;
            }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n_total))
#endif
            for(int j = 0; j < n_total; j++) {
                elig[j] = (P[j].Type == 5
                           && is_star_eligible_for_binary_merge_away(j)) ? 1 : 0;
            }
            ctx.binary_merge_eligible = elig;
        }
    }
#endif
}

void SinkFeedSpec::cleanup_device_context(const neighbor_loop_args& /*args*/,
                                           DeviceContext& ctx)
{
    /* Free only device-staged allocations; host_only aliases aux->host_locals. */
    if(ctx.per_active_local) {
        if(!ctx.host_only) {
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(
                const_cast<SinkFeedLocalIn *>(ctx.per_active_local));
        }
        ctx.per_active_local = nullptr;
    }
#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
    if(ctx.binary_merge_eligible) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(
            const_cast<unsigned char *>(ctx.binary_merge_eligible));
        ctx.binary_merge_eligible = nullptr;
    }
#endif
}

/* ============================================================================
 * IMPORTED-GHOST LIFECYCLE
 *
 * Two channels: write detector + ghost writeback. Runner gates each pair
 * on (a) the corresponding `uses_*` trait being true AND (b)
 * nlr_path_uses_imported_ghosts(plan.path) being true.
 *
 *   - Mode A: detector_begin -> writeback_begin -> kernel ->
 *             writeback_end -> detector_end.  bundle end performs
 *             the snapshot-diff reverse-comm of j-side writes.
 *   - Mode B local + remote: skipped (j-side writes are local on the
 *             rank that owns j; no reverse-comm needed).
 *
 * GHOST WRITEBACK MANIFEST (first port with non-empty bundle).
 * Adding a new ghost-written field for this loop = ADDING ONE LINE under
 * its physics flag's #ifdef. The scaffold (mesh/ghost_writeback.cc)
 * generates snapshot/changed/pack/exchange/apply/cleanup machinery from
 * each manifest line.
 *
 * Operations available: see mesh/ghost_writeback_ops.h.
 * ========================================================================== */

GHOST_WRITEBACK_BUNDLE_BEGIN(sink_feed)
    /* PARTICLE_MAX(SwallowID) — D1/S-SYNC max-ID-wins tiebreak across ranks.
     * Legacy: ghost_writeback.cc:1012. */
    GHOST_WRITEBACK_PARTICLE_MAX(SwallowID)
#ifdef SINK_THERMALFEEDBACK
    /* GAS_ADD(Injected_Sink_Energy) — additive merge over per-rank deltas.
     * Legacy: ghost_writeback.cc:1016. */
    GHOST_WRITEBACK_GAS_ADD(Injected_Sink_Energy)
#endif
GHOST_WRITEBACK_BUNDLE_END(sink_feed)

/* ghost_write_detector_begin/end: runner default (loop_name = "sink_feed"). */

void SinkFeedSpec::ghost_writeback_begin(const neighbor_loop_args& /*args*/,
                                          const NeighborLoopPlan& /*plan*/)
{
    ghost_writeback_begin_bundle(sink_feed_ghost_writeback_bundle_ptr());
}

void SinkFeedSpec::ghost_writeback_end(const neighbor_loop_args& /*args*/,
                                        const NeighborLoopPlan& /*plan*/)
{
    ghost_writeback_end_bundle(sink_feed_ghost_writeback_bundle_ptr());
}

#else  /* !SINK_PARTICLES */


#endif /* SINK_PARTICLES */
