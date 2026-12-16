/* sinks/sink_feed_loop.h — sink "feed" (mark-for-accretion) neighbor loop module.
 *
 * Defines SinkFeedSpec for the neighbor-loop runner (mesh/neighbor_loop_runner.h).
 * Per the standard 2-file convention (see sink_env1_loop.h), this header
 * carries the Spec contract + inline (host+device) physics that the runner
 * must inline into the device kernel; sinks/sink_feed_loop.cc carries the
 * host-only hooks.
 *
 * Replaces sinks/sink_feed_gpu.cc + sinks/sink_feed_functions.h. The latter's
 * structs (SinkFeedLocalIn, SinkFeedOut) and inline pair body
 * (sink_feed_pair_kernel) are absorbed below — the pair body's per-call
 * scalars now travel through SinkFeedCallScalars instead of direct All.*
 * reads (TRAP 1 compliance), and per-active host-staged inputs travel
 * through the SinkFeedDeviceContext extension (see mesh/neighbor_loop_runner.h's
 * DeviceContext extension trait).
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */
#ifndef SINK_FEED_LOOP_H
#define SINK_FEED_LOOP_H

/* Kokkos_Core must precede allvars.h (its macros may conflict with stdlib
 * names). */
#include <Kokkos_Core.hpp>

#include "../declarations/allvars.h"

#ifdef SINK_PARTICLES

/* (Kokkos_Core.hpp pulled in above the SINK_PARTICLES guard for stdlib-
 * header ordering — see comment at top of file.) */

#include "../declarations/gpu_rng.h"
#include "../mesh/neighbor_loop_runner.h"
#include "../mesh/mode_b_local_walker.h"   /* MODE_B_SEARCH_*, MODE_B_RADIUS_* */
#include "sink_functions.h"                /* sink_vesc_gpu, sink_lum_bol, ... */
/* NOTE: caller TUs must include "../mesh/kernel.h" BEFORE this header.
 * kernel.h has no include guards; defines static inline kernel_main used
 * by the inline pair body below. The runner and this loop's .cc both
 * include kernel.h first; new callers must do the same. */

/* No KOKKOS_INLINE_FUNCTION fallback here — Kokkos_Core.hpp is included
 * unconditionally above. This Spec carries device-callable pair-kernel
 * accessors; misordered includes must compile-fail loudly, not silently
 * resolve to host-only `inline`. Same convention as neighbor_loop_runner.h. */

/* Stochastic capture/swallow draws: key = the sink's event key combined with the neighbour's, counter =
 * the site's salt and the current time. Keyed on particles, never on the owning rank or slot, so a draw does
 * not depend on the decomposition; the neighbour's position (in its event key) separates a sink's own
 * neighbours that share an ID (every wind-spawned cell carries one). One-sided: only the sink evaluates it. */
static constexpr uint64_t SINK_CAPTURE_RNG_SALT = gizmo_loop_rng_salt("sink_eddington_limited_capture");
static constexpr uint64_t SINK_SWALLOW_RNG_SALT = gizmo_loop_rng_salt("sink_stochastic_swallow");

/* Forward decls. */
int  sink_isactive(int i);
int  sink_feed_is_active(int i);

/* ============================================================================
 * Per-pair physics types (file scope; PascalCase). SinkFeedSpec re-exports
 * via `using CallScalars = ...; using ActiveData = ...; using AccumData = ...`.
 * ========================================================================== */

/* Per-call cosmology + sink globals captured once from All.* on the host
 * by populate_call_scalars. Passed to the inline pair body as its own
 * argument, once per call, so the body never reads All.* directly (TRAP 1). */
struct SinkFeedCallScalars {
    NlrCommonScalars common;             /* cf_atime, cf_a2inv, newton_G, ... */
    double           sink_radius_grav;   /* SinkParticle_GravityKernelRadius */
    double           sink_accreted_fraction;  /* All.Sink_accreted_fraction; populated
                                                 only under SINK_WIND_KICK||SINK_WIND_SPAWN
                                                 (zero otherwise) — pair-body readers are
                                                 themselves under matching #ifdefs, so the
                                                 fallback zero is never observed */
#if defined(SINK_RIAF_SUBEDDINGTON_MODEL) && defined(SINK_WIND_SPAWN) && defined(SINK_SWALLOWGAS) && !defined(SINK_GRAVCAPTURE_GAS) && !defined(SINGLE_STAR_SINK_DYNAMICS)
    MyIDType         spawned_wind_cell_id;
#endif
    uint64_t         rng_ti;             /* (uint64_t)All.Ti_Current, the event time of the draws */
};

/* Per-active host-fill struct, populated by populate_device_context() on
 * the host (allocates UVM, populates each slot from
 * P_host/CellP_host/SinkTempInfo + sink_eddington_mdot/sink_lum_bol etc.,
 * all host-only). Read on the device by Spec::load_active via
 * SinkFeedDeviceContext::per_active_local. Trivially copyable for byte-
 * level MPI transfer in the Mode B remote path. Conditional fields mirror
 * the pair body's #ifdefs. */
struct SinkFeedLocalIn {
    Vec3<MyDouble> Pos;
    Vec3<MyFloat>  Vel;
    MyFloat KernelRadius;
    MyFloat Mass;
    MyFloat Sink_Mass;
    MyFloat Density;
    MyFloat Mdot;
    MyFloat Dt;
    MyIDType ID;
    MyIDType claim_token;   /* sink ownership for the claim protocol; see gizmo_claim_token */
    uint64_t rng_key;       /* the sink's event key (gizmo_rng_particle_event_key), for the stochastic draws */
#ifdef SINK_GRAVCAPTURE_GAS
    MyFloat mass_to_swallow_edd;
#endif
#if defined(SINK_GRAVCAPTURE_GAS) && defined(SINK_ENFORCE_EDDINGTON_LIMIT) && !defined(SINK_ALPHADISK_ACCRETION)
    MyFloat edd_p;
#endif
#if defined(SINK_SWALLOWGAS) && !defined(SINK_GRAVCAPTURE_GAS)
    MyFloat Sink_AccretionDeficit;
#if defined(SINK_RIAF_SUBEDDINGTON_MODEL) && defined(SINK_WIND_SPAWN) && !defined(SINGLE_STAR_SINK_DYNAMICS)
    MyDouble Density_available_for_riaf_inflow;
#endif
#endif
#ifdef SINK_GRAVCAPTURE_FIXEDSINKRADIUS
    MyFloat SinkRadius;
#endif
#if (ADAPTIVE_GRAVSOFT_FORALL & 32)
    MyFloat AGS_KernelRadius;
#endif
#ifdef SINK_ALPHADISK_ACCRETION
    MyFloat Sink_Mass_Reservoir;
#endif
#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
    /* Per-source eligibility for binary-merge-away. Filled host-side in
     * sink_feed_fill_local via is_star_eligible_for_binary_merge_away(i). */
    int Sink_eligible_for_binary_merge_away;
#endif
#ifdef SINK_CALC_LOCAL_ANGLEWEIGHTS
    Vec3<MyFloat> Jgas_in_Kernel;
#endif
#ifdef SINK_THERMALFEEDBACK
    MyFloat thermal_energy;     /* precomputed: sink_lum_bol(Mdot, Sink_Mass, i) * Dt */
#endif
};

/* AccumData. Same fields as the legacy SinkFeedOut; adds a per-i scratch
 * field `mass_markedswallow_scratch` that the pair body uses as a running
 * total within one i's neighbor loop (gates further accretion in
 * SINK_SWALLOWGAS && !SINK_GRAVCAPTURE_GAS). Marked "scratch" because it
 * is NOT aggregated across peers in merge_accum — within one i, it is a
 * cumulative per-i quantity; across peers it has no well-defined combine
 * semantics. */
struct SinkFeedOut {
#ifdef SINK_CALC_LOCAL_ANGLEWEIGHTS
    double Sink_angle_weighted_kernel_sum;
#endif
#ifdef SINK_REPOSITION_ON_POTMIN
    double       Sink_PotentialMinimumOfNeighbors;
    Vec3<double> Sink_PotentialMinimumOfNeighborsPos;
#endif
    double mass_markedswallow_scratch;   /* per-i scratch; see comment above */
};

/* Active-particle state passed into the pair body. Same shape as
 * SinkEnv1ActiveState — `pos` and `h_search` are top-level (the runner's
 * Mode B walker reads them directly: see neighbor_loop_runner.cc:748,753).
 * `local` carries the host-fill struct for the rest of the per-active
 * physics; origin_* fields carry the requester identity for Mode B remote
 * replies. Per-call scalars are NOT here -- they are one value for the whole
 * call and are passed alongside this record. Trivially
 * copyable for byte-level MPI transfer. */
struct SinkFeedActiveState {
    Vec3<double>         pos;             /* P[i].Pos — runner reads directly */
    double               h_search;        /* runner-supplied search radius */
    SinkFeedLocalIn      local;
    int                  origin_local_idx;
    int                  origin_rank;
};

/* DeviceContext extension. Carries a UVM-resident pointer
 * to the per-active host-fill array so device-side load_active can read
 * it. Allocated + populated by populate_device_context (on host, before
 * the runner's stage_active kernel); freed by cleanup_device_context
 * (runs unconditionally via NlrDeviceContextCleanupGuard at runner exit
 * on every dispatch path).
 *
 * Trivially copyable: the runner captures DeviceContext by value into
 * the Kokkos device lambda. Static_assert in runner.cc enforces this. */
struct SinkFeedDeviceContext : NeighborLoopDeviceContextBase {
    const SinkFeedLocalIn *per_active_local;   /* UVM, [num_active] */
#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
    /* UVM, length ctx.num_total. Same index space as ctx.P[j] — covers
     * local + imported-ghost slots after the Mode-A ghost-import step
     * (which appends ghosts to global P[] and grows NumPart BEFORE
     * populate_device_context fires; see runner.cc Mode-A entry ordering).
     * 1 iff P[j].Type==5 && is_star_eligible_for_binary_merge_away(j).
     * Allocated INDEPENDENTLY of num_active: Mode B remote responder ranks
     * with N==0 still walk this rank's local pool for peer queries (per
     * runner.cc "Every rank participates even if N == 0") and load_neighbor
     * reads dctx.binary_merge_eligible[j] regardless of N. */
    const unsigned char *binary_merge_eligible;
#endif
};

/* ============================================================================
 * Inline pair body — single source of truth for sink_feed per-pair physics.
 * Called from SinkFeedSpec::pair_kernel; used by all three runner paths
 * (Mode A GPU lambda, Mode B local host walker, Mode B remote peer-to-peer).
 *
 * SwallowID semantics (D1/S-SYNC):
 *   - kernel-local (this body): atomic_max writes the active sink's ID into
 *     neighbor_particle.SwallowID under predicate, so contending writers on
 *     the same rank resolve to the largest ID in any order.
 *   - cross-rank: the home-rank merge in the ghost-writeback bundle uses
 *     PARTICLE_MAX (largest ID wins), making the cross-rank outcome
 *     deterministic. See ghost_writeback_ops.h::ParticleMaxOp.
 *   - SINK_THERMALFEEDBACK only: neighbor_cell->Injected_Sink_Energy uses
 *     atomic_add at kernel time, GAS_ADD snapshot-diff additive merge at
 *     home rank.
 *
 * Order-dependence note: in the SINK_SWALLOWGAS && !SINK_GRAVCAPTURE_GAS
 * path, the running scratch `accum.mass_markedswallow_scratch` gates
 * further accretion within one i's neighbor loop. Within a single rank
 * the j-loop order is tree-walk-driven (Mode A CSR + Mode B local walker
 * agree). Across Mode B remote splits, each peer accumulates its own
 * scratch independently — Mode B remote can therefore swallow a different
 * total mass than Mode A would on the same step.
 *
 * **This divergence is ACCEPTED PHYSICS.** The sink-swallow draw in this
 * branch is fundamentally stochastic (Poisson-style sampling of which gas
 * particles to consume per step). Per-rank scratch budgets cause the
 * sink to over- or under-shoot its accretion target by O(few × the
 * local stochastic rate) on any one step, and the accretion-deficit
 * book-keeping corrects on subsequent timesteps via P[i].Sink_AccretionDeficit
 * — the same way the legacy CPU export-loop semantics already worked.
 * Phil-confirmed 2026-05-09: not a bug, no Mode-A fallback, no distributed-
 * budget protocol required. Future reviewer encountering this comment:
 * do not attempt to "fix" the divergence; it is the documented model.
 *
 * Validation note: the JSIDE_HASH harness will show small ie_sum / sw_max
 * divergence between Mode A and Mode B remote on this branch — these are
 * stochastic-allowed and do NOT constitute a regression. The scratch field is
 * deliberately absent from the merge_accum manifest — see that manifest.
 *
 * RNG: per-pair draws are keyed on the sink and the neighbour (see the
 * salts above).
 * ========================================================================== */

/* Which of two sinks swallows the other, decided the same way from either side, so a pair has exactly one candidate unless
 * the two mass measures disagree: the larger Sink_Mass, or the larger total Mass where the Sink_Mass ties; with sink dynamics
 * a sink larger in Sink_Mass but smaller in total Mass swallows nothing, and neither does its partner (as in legacy). Both
 * measures equal -- e.g. two sinks born from cells of one glass IC that have not yet accreted -- the wrapped separation
 * j - i decides: it is antisymmetric, so the first axis on which it is nonzero is negative for exactly one of the pair. All
 * three zero is r2 == 0, which the caller excludes. A NaN mass never merges. */
KOKKOS_INLINE_FUNCTION
static int sink_swallows_sink_neighbor(double sink_mass_i, double mass_i, double sink_mass_j, double mass_j, const Vec3<double>& dpos)
{
    if(!(sink_mass_i == sink_mass_i) || !(sink_mass_j == sink_mass_j) || !(mass_i == mass_i) || !(mass_j == mass_j)) {return 0;}
    if(sink_mass_j != sink_mass_i)
    {
#ifdef SINGLE_STAR_SINK_DYNAMICS
        if((mass_j != mass_i) && ((mass_j < mass_i) != (sink_mass_j < sink_mass_i))) {return 0;}
#endif
        return sink_mass_j < sink_mass_i;
    }
    if(mass_j != mass_i) {return mass_j < mass_i;}
    if(dpos[0] != 0) {return dpos[0] < 0;}
    if(dpos[1] != 0) {return dpos[1] < 0;}
    return dpos[2] < 0;
}

KOKKOS_INLINE_FUNCTION
static void sink_feed_pair_kernel(const SinkFeedActiveState& active,
                                  const SinkFeedCallScalars& scalars,
                                  struct particle_data& neighbor_particle,
                                  struct gas_cell_data* neighbor_cell,
                                  SinkFeedOut& out
#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
                                  , unsigned char neighbor_binary_merge_eligible
#endif
                                  )
{
    const SinkFeedLocalIn& local       = active.local;

    if(neighbor_particle.Mass <= 0) return;

    const double h_i  = (double)local.KernelRadius;
    const double h_i2 = h_i * h_i;
    /* j-side softening: SSOT is P[j].ForceSoftening (compute_all_force_softening
     * keeps it in sync; gravity/gpu_gravtree.cc::gpu_force_softening_kernel_radius
     * is the device-side accessor). Falls back to sink_radius_grav if zero. */
    double soft_j = neighbor_particle.ForceSoftening;
    if(soft_j <= 0) soft_j = scalars.sink_radius_grav;
    double heff_j = DMAX((double)neighbor_particle.KernelRadius, soft_j);

    /* dpos / dvel with periodic wrap + shearbox velocity correction. Sign:
     * j - i. Computed inline (sink_env1 pattern), not received as args. */
    Vec3<double> dpos;
    dpos[0] = (double)neighbor_particle.Pos[0] - (double)local.Pos[0];
    dpos[1] = (double)neighbor_particle.Pos[1] - (double)local.Pos[1];
    dpos[2] = (double)neighbor_particle.Pos[2] - (double)local.Pos[2];
    Vec3<double> dvel;
    dvel[0] = (double)neighbor_particle.Vel[0] - (double)local.Vel[0];
    dvel[1] = (double)neighbor_particle.Vel[1] - (double)local.Vel[1];
    dvel[2] = (double)neighbor_particle.Vel[2] - (double)local.Vel[2];
    nearest_xyz(dpos, -1);
    NGB_SHEARBOX_BOUNDARY_VELCORR_(local.Pos, neighbor_particle.Pos, dvel, -1);

    double r2 = dpos.norm_sq();
    if(r2 <= 0) return;
    if(r2 >= h_i2 && r2 >= heff_j * heff_j) return;
    double r = sqrt(r2);
    if(r <= 0) return;

    double vrel_sq = dvel.norm_sq();
    double vrel = sqrt(vrel_sq) / scalars.common.cf_atime;

    double ags_h_i = scalars.sink_radius_grav;
#if (ADAPTIVE_GRAVSOFT_FORALL & 32)
    ags_h_i = (double)local.AGS_KernelRadius;
#endif

    double sink_radius = scalars.sink_radius_grav;
#ifdef SINK_GRAVCAPTURE_FIXEDSINKRADIUS
    sink_radius = (double)local.SinkRadius;
#endif

    const struct gas_cell_data *kc_ptr = (neighbor_particle.Type == 0) ? neighbor_cell : nullptr;
    double vesc = sink_vesc_gpu(neighbor_particle, kc_ptr,
                                (double)local.Mass, r, ags_h_i);

    MyIDType SwallowID_j = Kokkos::atomic_load(&neighbor_particle.SwallowID);

#ifdef SINK_REPOSITION_ON_POTMIN
    {
        double boundedness_function = neighbor_particle.Potential
                                      + 0.5 * vrel * vrel * scalars.common.cf_atime;
        if(boundedness_function < 0) {
            double wt_rsoft = r / (3. * scalars.sink_radius_grav);
            boundedness_function *= 1. / (1. + wt_rsoft * wt_rsoft);
        }
        double potential_function = boundedness_function;
        if(potential_function < out.Sink_PotentialMinimumOfNeighbors &&
           neighbor_particle.Type != 0 && neighbor_particle.Type != 5) {
            out.Sink_PotentialMinimumOfNeighbors    = potential_function;
            out.Sink_PotentialMinimumOfNeighborsPos = neighbor_particle.Pos;
        }
    }
#endif

    /* ---- sink-sink merger check ---- */
#ifndef DISABLE_SINK_MERGERS
    if(neighbor_particle.Type == 5) {
        /* Identity is a separation of zero: IDs are not unique, so the identifier half of this test
         * did nothing the distance does not already do, and could only mis-fire. */
        if((r2 > 0) && (SwallowID_j == 0) &&
           sink_swallows_sink_neighbor((double)local.Sink_Mass, (double)local.Mass,
                                       (double)neighbor_particle.Sink_Mass, (double)neighbor_particle.Mass, dpos)) {
#ifdef SINGLE_STAR_SINK_DYNAMICS
            /* volatile per [[feedback_gpu]] §D.3 (nvc++ device-lambda
             * const-prop bug on int gate vars assigned conditionally —
             * "allow_sink_merger" is a named known-vulnerable case). */
            volatile int allow_sink_merger = 1;
            if(r >= 1.0001 * neighbor_particle.Min_Distance_to_Sink)  allow_sink_merger = 0;
            if(r >= heff_j)                                            allow_sink_merger = 0;
            double max_rmerge = 1.0 * sink_radius;
            double max_mmerge = 10. * neighbor_particle.Sink_Formation_Mass;
#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
            /* MERGE_AWAY: helper folds the eligibility checks + extends
             * max_rmerge by softening / kernel-radius / orbital-period
             * floors, and overrides max_mmerge to 10 * neighbor.Mass.
             * Replaces the unconditional sink_check_boundedness_gpu gate
             * (the legacy CPU path also drops the boundedness check
             * when MERGE_AWAY is on — see legacy sink_feed.cc:216-227). */
            sink_apply_binary_merge_away_limits(local.Sink_eligible_for_binary_merge_away,
                                                (int)neighbor_binary_merge_eligible,
                                                soft_j,
                                                (double)local.KernelRadius,
                                                (double)neighbor_particle.KernelRadius,
                                                (double)local.Mass,
                                                (double)neighbor_particle.Mass,
                                                sink_radius,
                                                &allow_sink_merger,
                                                &max_rmerge, &max_mmerge,
                                                scalars.common.cf_atime);
#else
            if(!sink_check_boundedness_gpu(neighbor_particle, kc_ptr,
                                           vrel, vesc, r, sink_radius)) allow_sink_merger = 0;
#endif
            if(r >= max_rmerge)                  allow_sink_merger = 0;
            if(!(neighbor_particle.Mass <= max_mmerge)) allow_sink_merger = 0; /* negated so a NaN ceiling blocks rather than permits; an infinite one still permits */
            if(allow_sink_merger == 1)
#endif
            {
                if(vrel < vesc) { SwallowID_j = local.claim_token; }
            }
        }
    }
#endif /* DISABLE_SINK_MERGERS */

    /* ---- grav-capture check (non-Type5) ---- */
#if defined(SINK_GRAVCAPTURE_GAS) || defined(SINK_GRAVCAPTURE_NONGAS)
    if(neighbor_particle.Type != 5 && SwallowID_j < local.claim_token) {
        volatile int do_gravcap = 1;
#ifdef SINGLE_STAR_SINK_DYNAMICS
        {
            if(sink_capture_freefall_time(neighbor_particle, r, ags_h_i, (double)local.Mass, scalars.sink_radius_grav)
               > neighbor_particle.SwallowTime * (1. + 1.e-9)) do_gravcap = 0; /* the environment pass stored this same quantity from its own evaluation, which can round differently: an exact comparison drops the capture whenever this one comes out an ulp larger */
        }
#endif
#ifdef SINK_ALPHADISK_ACCRETION
        if((double)local.Sink_Mass_Reservoir
           >= SINK_ALPHADISK_ACCRETION * (double)local.Sink_Mass) do_gravcap = 0;
#endif
        if(do_gravcap && vrel < vesc) {
#ifdef SINK_GRAVCAPTURE_FIXEDSINKRADIUS
            {
                double spec_mom = dot(dvel, dpos);
                spec_mom = r2 * vrel * vrel - spec_mom * spec_mom * scalars.common.cf_a2inv;
                if(spec_mom >= scalars.common.newton_G
                              * ((double)local.Mass + neighbor_particle.Mass) * sink_radius)
                    do_gravcap = 0;
            }
#endif
            if(do_gravcap && sink_check_boundedness_gpu(neighbor_particle, kc_ptr,
                                                        vrel, vesc, r, sink_radius)) {
#ifdef SINK_GRAVCAPTURE_NONGAS
                if(neighbor_particle.Type != 0) { SwallowID_j = local.claim_token; }
#endif
#ifdef SINK_GRAVCAPTURE_GAS
                if(neighbor_particle.Type == 0) {
#if defined(SINK_ENFORCE_EDDINGTON_LIMIT) && !defined(SINK_ALPHADISK_ACCRETION)
                    double p = (double)local.edd_p;
#ifdef SINK_WIND_KICK
                    if(scalars.sink_accreted_fraction > 0)
                        p /= scalars.sink_accreted_fraction;
#endif
                    double w = gizmo_gpu_rand_double(gizmo_rng_combine(local.rng_key, gizmo_rng_particle_event_key(neighbor_particle)),
                                                     gizmo_rng_event_counter(SINK_CAPTURE_RNG_SALT, scalars.rng_ti, 0));
                    if(w < p) { SwallowID_j = local.claim_token; }
#else
                    SwallowID_j = local.claim_token;
#endif
                }
#endif
            }
        }
    }
#endif /* SINK_GRAVCAPTURE_GAS || SINK_GRAVCAPTURE_NONGAS */

    /* ---- kernel quantities for gas pairs ---- */
    if(neighbor_particle.Type == 0) {
        double hinv  = 1. / h_i, hinv3 = hinv * hinv * hinv;
        double u = r * hinv, wk = 0, dwk = 0;
        if(u < 1) { kernel_main(u, hinv3, hinv * hinv3, &wk, &dwk, -1); }

#if defined(SINK_SWALLOWGAS) && !defined(SINK_GRAVCAPTURE_GAS)
        bool outward_own_wind = false;
        double density_for_accretion = local.Density;
#if defined(SINK_RIAF_SUBEDDINGTON_MODEL) && defined(SINK_WIND_SPAWN) && !defined(SINGLE_STAR_SINK_DYNAMICS)
        /* Stochastic disk supply represents inflow. Outward-moving wind
         * from this sink cannot serve as new supply. Winds that fall back
         * toward the sink remain eligible for the ordinary capture draw. */
        outward_own_wind = sink_own_wind_is_outward(neighbor_particle, local.ID, scalars.spawned_wind_cell_id, dpos, dvel);
        density_for_accretion = local.Density_available_for_riaf_inflow;
#endif
        if(SwallowID_j < local.claim_token && !outward_own_wind) {
            double dm_toacc = (double)local.Sink_AccretionDeficit
                              - out.mass_markedswallow_scratch;
            double f_accreted = 1.;
#ifdef SINK_WIND_KICK
            if(scalars.sink_accreted_fraction > 0) f_accreted = scalars.sink_accreted_fraction;
#endif
            double p = 0;
            if(dm_toacc > 0 && density_for_accretion > 0) {
                p = dm_toacc * wk / density_for_accretion;
            }
#ifdef SINK_WIND_KICK
            if(f_accreted > 0) {
                p /= f_accreted;
                double sink_mass_withdisk = (double)local.Sink_Mass;
#ifdef SINK_ALPHADISK_ACCRETION
                sink_mass_withdisk += (double)local.Sink_Mass_Reservoir;
#endif
                if(sink_mass_withdisk < (double)local.Mass && density_for_accretion > 0) {
                    p = ((1. - f_accreted) / f_accreted) * (double)local.Mdot
                        * (double)local.Dt * wk / density_for_accretion;
                }
            }
#endif
            double w = gizmo_gpu_rand_double(gizmo_rng_combine(local.rng_key, gizmo_rng_particle_event_key(neighbor_particle)),
                                             gizmo_rng_event_counter(SINK_SWALLOW_RNG_SALT, scalars.rng_ti, 0));
            if(w < p) {
                SwallowID_j = local.claim_token;
                out.mass_markedswallow_scratch += (double)neighbor_particle.Mass * f_accreted;
            }
        }
#endif /* SINK_SWALLOWGAS && !SINK_GRAVCAPTURE_GAS */

#ifdef SINK_CALC_LOCAL_ANGLEWEIGHTS
        if((double)local.Dt > 0 && r > 0 && SwallowID_j == 0 && neighbor_particle.Mass > 0 && neighbor_cell) {
            Vec3<double> J_dir = (Vec3<double>)local.Jgas_in_Kernel;
            double norm_j2 = J_dir.norm_sq();
            if(norm_j2 > 0) { J_dir *= 1. / sqrt(norm_j2); } else { J_dir = {0, 0, 1}; }
            double cos_theta = dot(dpos / r, J_dir);
            out.Sink_angle_weighted_kernel_sum +=
                sink_fb_angleweight_localcoupling_gpu(neighbor_particle, *neighbor_cell,
                                                       cos_theta, r, h_i);
        }
#endif

#ifdef SINK_THERMALFEEDBACK
        if((double)local.Density > 0 && wk > 0 && neighbor_cell) {
            double dE = (wk / (double)local.Density)
                        * (double)local.thermal_energy
                        * (double)neighbor_particle.Mass;
            Kokkos::atomic_add(&neighbor_cell->Injected_Sink_Energy, dE);
        }
#endif
    }

    /* ---- commit SwallowID if set: the largest claiming sink wins, whatever the
       order the claims arrive in, which is the same rule the cross-rank merge applies ---- */
    if(SwallowID_j > 0) {
        Kokkos::atomic_max(&neighbor_particle.SwallowID, SwallowID_j);
    }
}

/* ============================================================================
 * SinkFeedSpec — the NeighborLoopSpec contract for sink_feed.
 * NeighborData lifetime: same as sink_env1.
 * ========================================================================== */

struct SinkFeedSpec {
    /* ====================================================================
     * PHYSICS BLOCK
     * ==================================================================== */

    static constexpr const char *loop_name = "sink_feed";
    static constexpr int          modeb_omp_work_per_active = 64; /* symmetric all-types sink walks touch ~10^3-10^4 candidates/sink */
    static constexpr ModeBEvalOMP modeb_eval_omp = ModeBEvalOMP::EpsilonAtomic; /* the claim commits by atomic_max, so contending claims resolve to the largest sink ID whatever order they arrive in; the sink-sink branch still tests the SwallowID it read at entry, so a claim already committed by a smaller sink can cause a larger one to decline -- accepted, at the level of which of two eligible sinks wins a merger this step; the other j-writes are order-independent atomics */
#if defined(SINK_SWALLOWGAS) && !defined(SINK_GRAVCAPTURE_GAS)
    /* One lane walks a sink's whole row: in this configuration the pair body
       keeps a running swallow budget in the accumulator
       (mass_markedswallow_scratch), and each decision depends on the sum so far.
       Lanes sharing a row would each own a copy of that budget and could together
       claim the deficit once per lane. Splitting the row needs the budget turned
       into a single atomically drained quantity first. */
    static constexpr ModeAPairAssignment mode_a_pair_assignment = ModeAPairAssignment::RowSerial;
#endif

    static constexpr int                     search_mode        = MODE_B_SEARCH_SYMMETRIC;
    static constexpr unsigned int            neighbor_type_mask = (unsigned int)SINK_NEIGHBOR_BITFLAG;
    /* sink_feed pair physics: explicit symmetric filter uses
     * heff_j = DMAX(P[j].KernelRadius, P[j].ForceSoftening) and rejects only
     * r2 >= h_i2 && r2 >= heff_j^2 (sink_feed_loop.h:22-25, 42).  Policy must
     * include NONGAS_KERNEL **and** FORCE_SOFTENING for the cached compact_xyzh
     * h_j to dominate that effective reach. */
    static constexpr mode_b_radius_policy_t  radius_policy      =
        MODE_B_RADIUS_GAS_KERNEL | MODE_B_RADIUS_NONGAS_KERNEL | MODE_B_RADIUS_FORCE_SOFTENING;
    static constexpr bool                    mode_b_sym_step_cache_producer           = true;
    static constexpr bool                    mode_b_sym_step_cache_consumer           = true;
    static constexpr bool                    mode_b_sym_step_cache_topology_invariant = true;
    static constexpr mode_b_radius_policy_t  mode_b_sym_step_cache_policy =
        MODE_B_RADIUS_GAS_KERNEL | MODE_B_RADIUS_NONGAS_KERNEL | MODE_B_RADIUS_FORCE_SOFTENING;

    /* WritePattern describes runner-managed AccumData reduction;
     * uses_ghost_writeback is the orthogonal axis governing direct j-side
     * writes to P[j]/CellP[j]. See runner.h. */
    static constexpr WritePattern   write_pattern   = WritePattern::ActiveReduceOnly;
    /* SidxCacheKind::None: sink_feed's radius_policy includes FORCE_SOFTENING,
     * and P[j].ForceSoftening is recomputed each step by
     * compute_all_force_softening() without registering dirty indices in the
     * existing KernelRadius dirty tracker.  Reusing a cached AllTypes SIDX
     * across calls would read stale compact_xyzh[j*4+3] values → silent
     * neighbor-set drift.  Forcing a per-call rebuild is bounded (sink_feed
     * fires a handful of times per step) and keeps cache correctness aligned
     * with physics.  If perf data later motivates caching, add
     * gizmo_mark_force_softening_dirty_* plumbing at the softening-recompute
     * site — do NOT broaden the policy to fit a cache. */
    static constexpr SidxCacheKind  sidx_cache_kind = SidxCacheKind::None;

    static bool is_active(int particle_index) { return sink_feed_is_active(particle_index) != 0; }

    using CallScalars   = SinkFeedCallScalars;
    using ActiveData    = SinkFeedActiveState;
    using AccumData     = SinkFeedOut;
    using DeviceContext = SinkFeedDeviceContext;

    /* NeighborData carries NON-CONST pointers — sink_feed's pair_kernel
     * does atomic_max on neighbor_particle.SwallowID and atomic_add into
     * neighbor_cell->Injected_Sink_Energy. sink_env1's NeighborData
     * uses const pointers because its pair body is read-only. */
    struct NeighborData {
        struct particle_data *neighbor_particle;
        struct gas_cell_data *neighbor_cell;     /* nullptr for non-gas / when no CellP */
#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
        unsigned char binary_merge_eligible;    /* propagated from ctx.binary_merge_eligible[j]
                                                   by load_neighbor; passed through to the
                                                   merge-away helper in the pair body. */
#endif
    };

    /* Per-active aux passed by caller through args.aux. The Aux struct
     * stays host-only (apply_active_writeback uses it on host, post-kernel).
     * For device-visible per-active inputs use SinkFeedDeviceContext above. */
    struct Aux {
        SinkFeedOut *per_active_accum;      /* [num_active] — host buffer */
        const SinkFeedLocalIn *host_locals; /* [num_active] — host-side mirror,
                                              used by populate_device_context to
                                              fill the UVM ctx.per_active_local */
    };

    static constexpr bool uses_ghost_write_detector = true;
    static constexpr bool uses_ghost_writeback      = true;

    /* ghost_write_detector_begin/end: runner default (calls
     * ::ghost_write_detector_begin(loop_name) / ::ghost_write_detector_end()). */
    static void ghost_writeback_begin      (const struct neighbor_loop_args&,
                                             const struct NeighborLoopPlan&);
    static void ghost_writeback_end        (const struct neighbor_loop_args&,
                                             const struct NeighborLoopPlan&);

    /* Per-active host hooks. */
    static double      search_radius(const neighbor_loop_args& args,
                                      int active_slot, int i);
    static CallScalars populate_call_scalars(const neighbor_loop_args& args);

    /* Device-context lifecycle. populate allocates the
     * ctx.per_active_local UVM array and copies in from args.aux->host_locals.
     * cleanup frees the UVM. Both run on host (pre/post device dispatch). */
    static void populate_device_context(const neighbor_loop_args& args, DeviceContext& ctx);
    static void cleanup_device_context (const neighbor_loop_args& args, DeviceContext& ctx);

    /* Build ActiveData[slot] on device. Reads the host-staged per-active
     * SinkFeedLocalIn from the UVM array attached to dctx in
     * populate_device_context. */
    KOKKOS_INLINE_FUNCTION
    static ActiveData load_active(const DeviceContext& dctx,
                                   int active_slot, int /*i*/,
                                   double h_search,
                                   const CallScalars& scalars)
    {
        ActiveData active{};
        if(dctx.per_active_local) { active.local = dctx.per_active_local[active_slot]; }
        /* Runner-facing top-level fields (Mode B walker reads pos/h_search
         * directly). Copy from the host-staged local so post-drift Mode B
         * walks use the same per-active position the host-fill captured. */
        active.pos[0] = (double)active.local.Pos[0];
        active.pos[1] = (double)active.local.Pos[1];
        active.pos[2] = (double)active.local.Pos[2];
        active.h_search         = h_search;
        (void)scalars;
        active.origin_local_idx = active_slot;
        active.origin_rank      = -1;
        return active;
    }

    /* Zero accumulator. Byte-zero of the POD AccumData, plus the
     * SINK_REPOSITION_ON_POTMIN sentinel matching the legacy
     * (sink_feed_gpu.cc:217). */
    KOKKOS_INLINE_FUNCTION
    static void zero_accum(AccumData& accum)
    {
        for(size_t b = 0; b < sizeof(accum); b++) ((char*)&accum)[b] = 0;
#ifdef SINK_REPOSITION_ON_POTMIN
        accum.Sink_PotentialMinimumOfNeighbors = (double)SINK_MINPOTVALUE_INIT;
#endif
        accum.mass_markedswallow_scratch = 0.;
    }

    /* Build NeighborData for j. Uses the base ctx fields (P, CellP) which
     * are present in DeviceContext-derived structs via inheritance. */
    KOKKOS_INLINE_FUNCTION
    static NeighborData load_neighbor(const DeviceContext& dctx,
                                       int j,
                                       const IdentitySidecar& /*id*/,
                                       const ActiveData& /*active*/)
    {
        NeighborData neighbor;
        neighbor.neighbor_particle = &dctx.P[j];
        neighbor.neighbor_cell     = (dctx.CellP && dctx.P[j].Type == 0) ? &dctx.CellP[j] : nullptr;
#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
        /* On host-only Mode B, avoid O(NumPart) UVM allocation + scan: evaluate
         * the predicate directly on the rare Type==5 candidates. On device paths,
         * read the pre-staged UVM table. */
#if !defined(__CUDA_ARCH__) && !defined(__HIP_DEVICE_COMPILE__)
        if(dctx.host_only) {
            neighbor.binary_merge_eligible = (dctx.P[j].Type == 5 && is_star_eligible_for_binary_merge_away(j)) ? (unsigned char)1 : (unsigned char)0;
        } else {
            neighbor.binary_merge_eligible = dctx.binary_merge_eligible ? dctx.binary_merge_eligible[j] : (unsigned char)0;
        }
#else
        neighbor.binary_merge_eligible = dctx.binary_merge_eligible ? dctx.binary_merge_eligible[j] : (unsigned char)0;
#endif
#endif
        return neighbor;
    }

    /* The physics — forwards to the inline pair body above. The pair body
     * does direct j-side atomic writes through neighbor.neighbor_particle
     * and neighbor.neighbor_cell (non-const). Ghost writeback bundle
     * handles reverse-comm. */
    KOKKOS_INLINE_FUNCTION
    static void pair_kernel(const ActiveData& active,
                             const NeighborData& neighbor,
                             AccumData& accum,
                             NoScatter& /*scatter*/,
                             const CallScalars& cs)
    {
        sink_feed_pair_kernel(active, cs, *neighbor.neighbor_particle,
                              neighbor.neighbor_cell, accum
#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
                              , neighbor.binary_merge_eligible
#endif
                              );
    }

    static void apply_active_writeback(const neighbor_loop_args& args,
                                        int active_slot, int i,
                                        const AccumData& accum);

    /* Per-field merge — manifest in sink_feed_loop.cc. mass_markedswallow_scratch
     * is intentionally NOT in the manifest (per-i scratch, not aggregable). */
    /* Per-field merge of a peer's contribution (Mode B remote). Per-field op
     * MUST match the pair_kernel writes. mass_markedswallow_scratch is
     * intentionally NOT in the manifest — per-i scratch, not aggregable
     * across peers. Nothing checks this manifest against pair_kernel at runtime,
     * so drift between them is silent.
     *
     * Adding a new accumulator field for this loop = ONE LINE under the
     * appropriate physics flag's #ifdef. */
    KOKKOS_INLINE_FUNCTION
    static void merge_accum(AccumData& local_accum, const AccumData& peer_accum)
    {
#define ACCUM_ADD(field)                local_accum.field += peer_accum.field;
#define ACCUM_ADD_VEC3(field)           for(int k = 0; k < 3; k++) local_accum.field[k] += peer_accum.field[k];
#define ACCUM_MIN_PAIR(value, pos)                                              \
        do {                                                                        \
            if(peer_accum.value < local_accum.value) {                              \
                local_accum.value = peer_accum.value;                               \
                for(int k = 0; k < 3; k++) local_accum.pos[k] = peer_accum.pos[k];  \
            }                                                                       \
        } while(0);

#ifdef SINK_CALC_LOCAL_ANGLEWEIGHTS
        ACCUM_ADD(Sink_angle_weighted_kernel_sum)
#endif
#ifdef SINK_REPOSITION_ON_POTMIN
        ACCUM_MIN_PAIR(Sink_PotentialMinimumOfNeighbors,
                       Sink_PotentialMinimumOfNeighborsPos)
#endif

#undef ACCUM_ADD
#undef ACCUM_ADD_VEC3
#undef ACCUM_MIN_PAIR
    }

    /* ====================================================================
     * ENGINE APPARATUS
     * ==================================================================== */
    using ScatterData    = NoScatter;
    using IdentityFields = NoIdentity;
    using IterControl    = NotIterative;

};

#endif /* SINK_PARTICLES */

#endif /* SINK_FEED_LOOP_H */
