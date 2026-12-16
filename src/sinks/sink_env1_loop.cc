/* sinks/sink_env1_loop.cc — host-only hooks for SinkEnv1Spec.
 *
 * KOKKOS_INLINE_FUNCTION hooks (load_active, load_neighbor, pair_kernel,
 * zero_accum) and the single source of truth for the pair body live in
 * sink_env1_loop.h so they inline from both device kernels (Mode A) and
 * host walkers (Mode B). This translation unit holds the host-only hooks:
 * per-active radius, per-call scalars capture, host writebacks
 * (apply_active_writeback, merge_accum) and the imported-ghost lifecycle
 * hooks.
 *
 * File layout (matches sink_env1_loop.h conventions):
 *   PHYSICS HOOKS                — search_radius, populate_call_scalars,
 *                                   apply_active_writeback, merge_accum
 *   IMPORTED-GHOST LIFECYCLE     — write detector + writeback wrappers
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>

/* Kokkos_Core.hpp must precede allvars.h (its macros may conflict with stdlib
 * names); sink_env1_loop.h emits inline Kokkos here. */
#include <Kokkos_Core.hpp>
#include "../declarations/gpu_all_mirror.h"  /* MUST precede allvars.h: installs device-pass `#define All AllDeviceMirror` redirect before cell_data.h is parsed */
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"               /* MUST precede sink_env1_loop.h */
#include "../mesh/ghost_writeback.h"      /* scaffold + detector */
#include "../mesh/ghost_writeback_ops.h"  /* manifest macros (B.iv) */
#include "sink_env1_loop.h"

#ifdef SINK_PARTICLES

/* ============================================================================
 * PHYSICS HOOKS
 * ========================================================================== */

/* Per-active search radius from external state (P[i].KernelRadius).
 * Pre-arena, pre-drift. The runner stages a radii_uvm[num_active] array
 * from this hook and passes it to gpu_ngb_list_build (Mode A) and Mode
 * B's per-query walker. */
double SinkEnv1Spec::search_radius(const neighbor_loop_args& args,
                                    int /*active_slot*/, int i)
{
    return (double)args.P[i].KernelRadius;
}

/* Capture per-call cosmology + gravity scalars into a typed POD. The
 * common cosmology factors come from nlr_common_scalars_from_all() so
 * a Spec author cannot forget them; only loop-specific scalars need
 * explicit assignment here. */
SinkEnv1Spec::CallScalars
SinkEnv1Spec::populate_call_scalars(const neighbor_loop_args& /*args*/)
{
    CallScalars scalars;
    scalars.common           = nlr_common_scalars_from_all();
    scalars.sink_radius_grav = SinkParticle_GravityKernelRadius;
    scalars.owner_task       = ThisTask;
#if defined(SINK_RIAF_SUBEDDINGTON_MODEL) && defined(SINK_WIND_SPAWN) && !defined(SINGLE_STAR_SINK_DYNAMICS)
    scalars.spawned_wind_cell_id = nlr_host_all_ptr()->SpawnedWindCellID;
#endif
    return scalars;
}

/* Device-context lifecycle. sink_env1 has no UVM-allocated per-active state
 * (unlike sink_feed/sink_swk), so both bodies are empty. populate stays
 * because the extended DeviceContext makes the runner call it; cleanup stays
 * for symmetric runner-contract pairing. */
void SinkEnv1Spec::populate_device_context(const neighbor_loop_args& /*args*/,
                                            DeviceContext& ctx)
{
}

void SinkEnv1Spec::cleanup_device_context(const neighbor_loop_args& /*args*/,
                                           DeviceContext& /*ctx*/)
{
}

/* Copy AccumData into args.aux->per_active_accum[active_slot]. The caller
 * (sinks/sink_environment.cc) reads per_active_accum in its scatter loop
 * and applies physics-specific reductions into SinkTempInfo. AccumData is
 * POD; the runner already zero-initialized in zero_accum, so this is a
 * straight assignment. */
void SinkEnv1Spec::apply_active_writeback(const neighbor_loop_args& args,
                                           int active_slot, int /*i*/,
                                           const AccumData& accum)
{
    Aux *aux = nlr_aux<SinkEnv1Spec>(args);
    aux->per_active_accum[active_slot] = accum;
}


/* ============================================================================
 * IMPORTED-GHOST LIFECYCLE
 *
 * Two channels: write detector + ghost writeback. The runner gates each
 * pair on (a) the corresponding `uses_*` trait being true AND (b)
 * nlr_path_uses_imported_ghosts(plan.path) being true.
 *
 *   - Mode A (imported-ghost lifecycle): the runner preserves the order
 *     detector_begin -> writeback_begin -> kernel -> writeback_end ->
 *     detector_end. Behavior is byte-identical to the prior caller-side
 *     sequence under all relevant compile configs.
 *   - Mode B paths: the runner skips both pairs. There is no imported-
 *     ghost lifecycle for them to attend to (lazy-drift corridor).
 *
 * GHOST WRITEBACK MANIFEST (Pass B.iv).
 *
 * Below is the entire manifest of ghost-written fields for sink_env1.
 * Adding a new ghost-written field for this loop = ADDING ONE LINE under
 * its physics flag's #ifdef. The scaffold (mesh/ghost_writeback.cc)
 * generates the snapshot, change-predicate, pack, exchange, apply, and
 * cleanup machinery from each manifest line.
 *
 * Operations available: see mesh/ghost_writeback_ops.h.
 *
 * Empty bundle (no flags active): scaffold short-circuits at line 1 of
 * begin_bundle and end_bundle — strict no-op, identical to "writeback
 * absent." Default builds without SINGLE_STAR_SINK_DYNAMICS pay no cost.
 * ========================================================================== */

GHOST_WRITEBACK_BUNDLE_BEGIN(sink_env1)
#ifdef SINGLE_STAR_SINK_DYNAMICS
    GHOST_WRITEBACK_PARTICLE_MIN(SwallowTime)
#endif
#if (SINGLE_STAR_SINK_FORMATION & 8)
    GHOST_WRITEBACK_PARTICLE_MAX(Sink_Ngb_Flag)
#endif
    /* future ghost-written fields: add one line per (op, field) under the
     * appropriate physics flag #ifdef. */
GHOST_WRITEBACK_BUNDLE_END(sink_env1)

/* ghost_write_detector_begin/end: runner default (see sink_env1_loop.h
 * ghost_write_detector_name override). */

void SinkEnv1Spec::ghost_writeback_begin(const neighbor_loop_args& /*args*/,
                                          const NeighborLoopPlan& /*plan*/)
{
    ghost_writeback_begin_bundle(sink_env1_ghost_writeback_bundle_ptr());
}

void SinkEnv1Spec::ghost_writeback_end(const neighbor_loop_args& /*args*/,
                                        const NeighborLoopPlan& /*plan*/)
{
    ghost_writeback_end_bundle(sink_env1_ghost_writeback_bundle_ptr());
}

#else  /* !SINK_PARTICLES */


#endif /* SINK_PARTICLES */
