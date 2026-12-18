/*! \file ghost_exchange.cc
 *  \brief Ghost particle exchange for GPU-ready neighbor finding.
 *
 *  Replaces the pseudo-particle export mechanism with an upfront "import-the-neighbors"
 *  pattern: before any neighbor loop, exchange boundary particles between MPI ranks so
 *  that all neighbors are local. Subsequent kernels iterate over local + ghost particles
 *  without secondary MPI phases.
 *
 *  Ghost particles are appended to P[] and CellP[] arrays at indices >= NumPart_before_ghost.
 *  After all neighbor operations complete, ghost_exchange_cleanup() resets NumPart/N_gas.
 *
 *  This file was written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 *
 *  KNOWN LIMITATIONS (to be optimized):
 *  - Sends full P[i]/CellP[i] structs per ghost (~2-5 KB/particle). Should use compact
 *    struct with only fields needed by the active kernel set (~200 bytes).
 *  - O(NTopleaves^2) overlap check between local and remote leaves. Should use spatial
 *    sorting or tree-based pruning for simulations with many top-level leaves.
 *  - Global MPI_Allreduce on need_leaf (NTopleaves ints). Could use point-to-point for
 *    sparse communication patterns.
 *  - Per-task routing is approximate: uses MPI_Allreduce(MPI_MAX) on need_leaf, so a leaf
 *    requested by ANY task is sent to ALL requesting tasks. Per-task leaf request lists
 *    would reduce traffic.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include <stdint.h>
#include <vector>
#include <algorithm>
#include <chrono>
#include "../declarations/allvars.h"
#include "../declarations/lifecycle_counters.h"
#include "../core/proto.h"
#include "../system/gpu_particles_arena.h"
#include "../system/mpi_alltoallv_typed.h"
#include "gpu_neighbor_list.h" /* gpu_sidx_ghost_pool_cleanup */
#include "sfc_tiles.h"           /* build_sfc_supply_pool, sfc_tile_t, tile_bvh_node_t */
#include "neighbor_list.h"       /* NGB_SEARCH_ONEWAY, NGB_SEARCH_SYMMETRIC */
#include "ghost_exchange_functions.h" /* gx_pair_accept_wrap_and_test: shared accept, wraps via the canonical macros */
#include "ghost_writeback.h"     /* ghost_get_num_local (bounded fine-tree walk) */
#include "ghost_exchange_spec.h"
#include "mode_b_local_walker.h"
#include "source_reach_map.h"   /* demand gate: a flood seen here requests the map */
#ifdef _OPENMP
#include <omp.h>                 /* threaded sender export + receiver walk below */
#endif

/*
 * ============================================================================
 * COMPACT GHOST STRUCT FIELD REQUIREMENTS (for future optimization)
 *
 * Currently sends full P[i] + CellP[i] structs. When optimizing, the minimum
 * fields needed per kernel are:
 *
 * ALL kernels need from P: Pos[3], Mass, Type, KernelRadius, NumNgb, TimeBin
 *
 * density_evaluate additionally needs:
 *   P: Vel[3]
 *   CellP: VelPred[3], InternalEnergyPred, Density
 *   + #ifdef MAGNETIC: CellP.BPred[3]
 *   + #ifdef COSMIC_RAY_FLUID: CellP.CosmicRayEnergyPred[N_CR_PARTICLE_BINS]
 *   + #ifdef RADTRANSFER: CellP.Rad_E_gamma[N_RT_FREQ_BINS], Rad_E_gamma_Pred
 *
 * hydro_gradient_calc additionally needs:
 *   All of density fields, plus:
 *   CellP: Pressure, MaxSignalVel
 *
 * hydro_force_evaluate additionally needs:
 *   All of gradient fields, plus:
 *   CellP: DtInternalEnergy, HydroAccel[3], SoundSpeed, Gradients
 *   P: GravAccel[3]
 *   + #ifdef DIVBCLEANING_DEDNER: CellP.PhiPred
 *   + all MHD/RT/CR evolved quantities
 * ============================================================================
 */

/* saved state for cleanup */
static int NumPart_before_ghost = -1;
static int N_gas_before_ghost = -1;
static int NumGhostParticles = 0;
/* The largest ghost import this rank has completed, over the epoch running now and the one before
 * it.  The capacity a rank needs is set by its worst import, not its most recent one, and ghost
 * demand is strongly uneven between ranks, so this is kept per rank and is the measured term the
 * epoch sizing asks for.  Two epochs rather than one because a single quiet epoch would otherwise
 * be enough to justify releasing storage that the next one immediately asks for again, and paying
 * two migrations to save memory for one epoch is a poor trade.  Neither value is carried across a
 * restart: a restored capacity is already whatever the run had grown to, and the sizing refuses to
 * lower it until it has observed an import. */
static int GhostEpochHighWater = 0;
static int GhostPreviousEpochHighWater = 0;

/* Ghost provenance map: for each ghost particle, the home MPI rank and index.
   Used by ghost_writeback to reverse-communicate j-particle modifications.
   Allocated with malloc (not mymalloc) to avoid stack ordering issues. */
static int *ghost_home_rank_map = NULL;     /* [NumGhostParticles] home MPI rank */
static int *ghost_home_index_map = NULL;    /* [NumGhostParticles] home P[]/CellP[] index */
static int *ghost_wb_recv_count = NULL;     /* [NTask] ghosts received from each rank */
static int *ghost_wb_recv_disp = NULL;      /* [NTask] displacement by source rank */
static int *ghost_wb_send_count = NULL;     /* [NTask] ghosts we sent to each rank */
static int *ghost_wb_send_disp = NULL;      /* [NTask] displacement for what each rank got from us */

/* Send-side provenance for ghost_refresh_values(): the ordered list of LOCAL
   indices this rank exported at the last import (grouped by ghost_wb_send_*),
   so a value-only refresh can re-pack current owner P/CellP without re-running
   discovery. Preserved unconditionally at import (ownership taken from the
   per-import send_home_idx buffer), freed in ghost_exchange_cleanup(). The actual
   refresh guard is (non-NULL ghost_send_home_idx) + (send/recv totals match the
   live pool): a non-NULL pointer implies "an import happened and no cleanup since"
   (cleanup NULLs it). The monotonic epoch below counts completed imports; it has
   two consumers: (a) the refresh diagnostic harness asserts a value-refresh does
   NO reimport (epoch unchanged) while a full cleanup+reimport bumps it; (b) the
   hydro corridor records the epoch its published CSR was built from and permits
   the value-refresh fast path ONLY on an epoch match — a live pool from some
   OTHER import could pass the count checks by coincidence while the CSR still
   indexes the old slot layout. */
typedef struct {
    int *ht;
    uint32_t ht_mask;
    int *sorted;
    int n_sorted;
    int built;
    int failed;
} ghost_send_set_t;

static constexpr int GHOST_SEND_HT_MAX_PROBE = 64;
static constexpr size_t GHOST_SEND_SET_MAX_BYTES = 32ULL * 1024ULL * 1024ULL;

static void ghost_send_set_free(ghost_send_set_t *s)
{
    if(s->ht)     { free(s->ht);     s->ht = NULL; }
    if(s->sorted) { free(s->sorted); s->sorted = NULL; }
    s->ht_mask = 0u;
    s->n_sorted = 0;
    s->built = 0;
    s->failed = 0;
}

static void ghost_send_set_build(ghost_send_set_t *s, const int *send_idx, int n_send)
{
    ghost_send_set_free(s);
    s->built = 1;
    if(!send_idx || n_send <= 0) {return;}
    size_t ht_sz = 16;
    int ht_fits = 1;
    while(ht_sz < (size_t) n_send * 2ULL) {
        if(ht_sz > (GHOST_SEND_SET_MAX_BYTES / sizeof(int)) / 2ULL) {
            ht_fits = 0;
            break;
        }
        ht_sz <<= 1;
    }
    if(ht_fits && ht_sz * sizeof(int) <= GHOST_SEND_SET_MAX_BYTES) {
        int *ht = (int *) malloc(ht_sz * sizeof(int));
        if(ht) {
            for(size_t k = 0; k < ht_sz; k++) {ht[k] = -1;}
            const uint32_t mask = (uint32_t) (ht_sz - 1);
            int probe_exceeded = 0;
            for(int q = 0; q < n_send; q++) {
                const int v = send_idx[q];
                if(v < 0) {continue;}
                uint32_t h = gizmo_hash_slot_u32(v) & mask;
                int probes = 0;
                while(ht[h] != -1) {
                    if(ht[h] == v) {break;}
                    if(++probes >= GHOST_SEND_HT_MAX_PROBE) {probe_exceeded = 1; break;}
                    h = (h + 1u) & mask;
                }
                if(probe_exceeded) {break;}
                ht[h] = v;
            }
            if(!probe_exceeded) {
                s->ht = ht;
                s->ht_mask = mask;
                return;
            }
            free(ht);
        }
    }
    /* Hash exceeded cap, failed allocation, or exceeded probe limit: fall back to
     * an independently capped sorted unique array (handles up to GHOST_SEND_SET_MAX_BYTES / 4 entries). */
    if((size_t) n_send * sizeof(int) > GHOST_SEND_SET_MAX_BYTES) {
        s->failed = 1;
        return;
    }
    int *sorted = (int *) malloc((size_t) n_send * sizeof(int));
    if(!sorted) {
        s->failed = 1;
        return;
    }
    int n_u = 0;
    for(int q = 0; q < n_send; q++) {
        if(send_idx[q] >= 0) {sorted[n_u++] = send_idx[q];}
    }
    std::sort(sorted, sorted + n_u);
    n_u = (int) (std::unique(sorted, sorted + n_u) - sorted);
    s->sorted = sorted;
    s->n_sorted = n_u;
}

static int *ghost_send_home_idx = NULL;     /* [ghost_send_home_count] exported local indices, send order */
static int  ghost_send_home_count = 0;      /* == total_send at last import */
static ghost_send_set_t ghost_send_home_set = {NULL, 0u, NULL, 0, 0, 0}; /* lazy O(n_exported) membership set for compact HBM transport */
static unsigned long long g_ghost_provenance_epoch = 0; /* import counter (see above) */
static void ghost_active_peers_clear(void);
static void ghost_active_peers_rebuild_from_counts(void);

/* Persistent supply-pool cache for the request-driven ghost exchange.  Within
 * a step the local pool [0..NumPart_local) is stable across the several
 * ghost_exchange calls a step makes, so deriving membership once and reusing it
 * saves N-1 scans of P[] per step.
 *
 * Membership only: which particles are eligible supply, and the reverse map
 * from a particle to its pool slot.  Nothing position-dependent is cached --
 * the routed producer reads live positions -- so the entry stays valid as the
 * particles move, and is keyed on the supply-identity epoch that every event
 * changing pool membership already bumps.  NumPart and the eligible type mask
 * are checked at use time as a defensive cross-check.
 *
 * Allocated with plain malloc/free: the entry outlives the function frame, which
 * would violate the mymalloc stack's LIFO ordering. */

/* Membership/order epoch for the supply pool.  Rank-local and compared only for
 * equality: it answers "is the pool I cached still the same set, in the same
 * order?", nothing more.  Bumped ONLY where particles are created, eliminated,
 * or moved between slots (rearrange_particle_sequence); NEVER by drift, h, or a
 * radius policy, none of which can change membership.  64-bit so wraparound is
 * not a case anyone has to reason about. */
static long long g_supply_identity_epoch = 0;

extern "C" void ghost_exchange_supply_identity_changed(const char *reason)
{
    (void)reason;   /* named at the call site so the reason is greppable there */
    g_supply_identity_epoch++;
}

/* Gas cells leaving the gas set without leaving their slots (a sink swallowing them zeroes
 * their mass; they are compacted away later).  Rank-local, bumped by the rank that knows. */
static long long g_gas_eligibility_epoch = 0;
extern "C" void ghost_exchange_gas_eligibility_changed(const char *reason)
{
    (void)reason;
    g_gas_eligibility_epoch++;
}
extern "C" void ghost_exchange_topology_stamp(long long *identity_epoch, long long *eligibility_epoch)
{
    *identity_epoch = g_supply_identity_epoch;
    *eligibility_epoch = g_gas_eligibility_epoch;
}

struct ghost_local_tree_cache_t {
    int valid;
    int NumPart_when_built;
    /* Identity generation this entry's pool/j_to_pool were built against. */
    long long identity_epoch_when_built;
    unsigned int eligible_type_mask_when_built;
    int num_pool;
    int *pool;                     /* [num_pool] malloc */
    int *j_to_pool;                /* [NumPart_when_built] malloc, j -> pool_pos or -1 */
    unsigned char *mark;           /* [num_pool] calloc, the send set's per-peer dedup marker;
                                      all zero between calls */
};
/* Membership only: type mask + positive mass, so an entry stays valid as the
 * particles move.  The routed producer reads live positions for everything
 * position-dependent, which is why no geometry is cached beside this. */
static struct ghost_local_tree_cache_t g_glt_cache = {
    .valid = 0,
    .NumPart_when_built = -1,
    .identity_epoch_when_built = -1,
    .eligible_type_mask_when_built = GHOST_TYPE_ALL,
    .num_pool = 0,
    .pool = NULL,
    .j_to_pool = NULL,
    .mark = NULL,
};

/* gx_policy_scaled_h — SSOT supply-side reach inside ghost_exchange.cc.
 *
 * The j-side reach this call searches with, for one particle, under the spec's
 * radius policy and scale.  Used by the routed producer on both sides of the
 * exchange, so sender and receiver agree on how far a supply particle reaches.
 *
 * Compile-flag gating on AGS_KernelRadius lives in nlr_radius_policy.h's
 * wrapper; never replicate the `#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE`
 * here. */
static inline double gx_policy_scaled_h(int j,
                                        const HostWalkShadowParticle *leaf,
                                        mode_b_radius_policy_t radius_policy,
                                        double j_radius_scale,
                                        double safety_factor)
{
    return (leaf ? host_walk_shadow_symmetric_radius(*leaf, radius_policy)
                 : nlr_particle_symmetric_radius(P[j], radius_policy)) * j_radius_scale * safety_factor;
}

/* Diagnostic counters. */
static long g_glt_cache_hits = 0;
static long g_glt_cache_misses = 0;

static void glt_cache_free(void)
{
    if(g_glt_cache.pool)      { free(g_glt_cache.pool);      g_glt_cache.pool = NULL; }
    if(g_glt_cache.j_to_pool) { free(g_glt_cache.j_to_pool); g_glt_cache.j_to_pool = NULL; }
    if(g_glt_cache.mark)      { free(g_glt_cache.mark);      g_glt_cache.mark = NULL; }
    g_glt_cache.valid = 0;
    g_glt_cache.NumPart_when_built = -1;
    g_glt_cache.identity_epoch_when_built = -1;
    g_glt_cache.eligible_type_mask_when_built = GHOST_TYPE_ALL;
    g_glt_cache.num_pool = 0;
}

/* The send set: which local pool slots this rank sends to which peer.
 *
 * The receiver walks hand it the slots they accept, peer by peer in ascending
 * order, a peer possibly over several calls.  It keeps each (peer, slot) once,
 * and when a peer is finished sorts that peer's slots, so the set reads out in
 * send order -- destination rank ascending, then pool index ascending -- with
 * no pass over the pool.  Work and memory are proportional to what is sent, not
 * to NTask x num_pool, which on a step sending a handful of particles is the
 * difference between reading a few slots and reading hundreds of millions.
 *
 * Duplicates are caught by a marker over the pool that is set for the peer being
 * filled and cleared again when that peer is finished, so it only ever holds one
 * peer's slots and is all zero between calls.  It is kept with the pool cache and
 * never cleared wholesale: clearing it per call would touch the whole pool on
 * every call, however little is sent.
 *
 * Emission never communicates, so ranks may emit in different numbers of calls
 * and from different receiver backends.  A failure is rank-local until the caller
 * agrees it across ranks. */
struct ghost_send_set {
    int  *slots;              /* unique matches, each peer's run contiguous */
    long  capacity, used;
    long *start;              /* [NTask] where peer t's run begins in slots */
    int  *count;              /* [NTask] how many slots peer t is sent */
    int   ntask_allocated;
    unsigned char *mark;      /* [num_pool] owned by the pool cache */
    int   num_pool;
    long  marks_outstanding;  /* marks set and not yet cleared; zero between calls */
    int   peer;               /* peer being filled, -1 when none is */
    int   last_peer;          /* highest peer begun this call, -1 before the first */
    int   failed;
    const int *j_to_pool;     /* [npart_bound] local particle -> pool slot, negative when not in the pool */
    int   npart_bound;
};
static struct ghost_send_set g_send_set = {NULL, 0, 0, NULL, NULL, 0, NULL, 0, 0, -1, -1, 0, NULL, 0};

bool gx_send_set_can_decline(const struct ghost_send_set *send_set)
{
    return send_set->used == 0 && send_set->peer < 0;
}

/* Sort the finished peer's run into pool order and clear its marks.
 * When a peer exports a dense fraction of the supply pool (>= 1/16 of num_pool)
 * and host threading is worthwhile, scan the live marker in parallel via
 * GizmoOrderedSelection to materialize the exact same ascending pool-index run
 * in O(num_pool / nthreads) without a serial O(n log n) sort, then clear the
 * marker in parallel. Sparse and tiny-N peers stay strictly O(n log n) + O(n)
 * so we never touch the full marker array on small steps. */
static void gx_send_set_finish_peer(struct ghost_send_set *s)
{
    if(s->peer < 0) {return;}
    int *run = s->slots + s->start[s->peer];
    const int n = s->count[s->peer];
    if(n <= 0) {
        s->peer = -1;
        return;
    }
    int used_dense_scan = 0;
    if(s->num_pool > 0 && n >= s->num_pool / 16 &&
       gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)s->num_pool)) {
        try {
            const unsigned char *mark = s->mark;
            auto is_marked = [mark](long p) { return mark[p] != 0; };
            GizmoOrderedSelection sel;
            const long n_marked = sel.count((long)s->num_pool, HOST_THREAD_BOOKKEEPING, is_marked);
            if(n_marked == (long)n) {
                sel.fill(is_marked, [run](long p, long out) {
                    run[out] = (int)p;
                    return false;
                });
                unsigned char *mark_mut = s->mark;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                for(int p = 0; p < s->num_pool; p++) {mark_mut[p] = 0;}
                used_dense_scan = 1;
            }
        } catch(const std::bad_alloc &) {
            used_dense_scan = 0;
        }
    }
    if(!used_dense_scan) {
        std::sort(run, run + n);
        unsigned char *mark_mut = s->mark;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)n))
#endif
        for(int k = 0; k < n; k++) {mark_mut[run[k]] = 0;}
    }
    s->marks_outstanding -= n;
    s->peer = -1;
}

/* Clear whatever marks the unfinished peer holds and drop the output.  Finished
 * peers have cleared their own marks already, so this restores the all-zero
 * marker whenever it is called. */
static void gx_send_set_abandon(struct ghost_send_set *s)
{
    if(s->peer >= 0) {
        for(long k = s->start[s->peer]; k < s->used; k++) {s->mark[s->slots[k]] = 0;}
        s->marks_outstanding -= s->count[s->peer];
        s->peer = -1;
    }
    free(s->slots);
    s->slots = NULL;
    s->capacity = s->used = 0;
    s->failed = 1;
}

/* Returns 0, or nonzero with the set failed and nothing to abandon but its output. */
static int gx_send_set_begin(struct ghost_send_set *s, unsigned char *mark, int num_pool,
                             const int *j_to_pool, int npart_bound)
{
    s->failed = 1;
    s->peer = -1;
    s->last_peer = -1;
    s->used = 0;
    if(s->marks_outstanding != 0 || s->slots != NULL) {
        printf("ERROR: ghost send set on task %d was not left clean by the previous call: %ld marks "
               "still set, output buffer %s\n", ThisTask, s->marks_outstanding,
               s->slots ? "never taken or dropped" : "released");
        fflush(stdout);
        gizmo_request_controlled_stop(7735, "ghost_exchange: send set not clear at the start of a call",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    if(!mark) {return 1;}
    if(s->ntask_allocated < NTask) {
        free(s->start); free(s->count);
        s->start = (long *) malloc((size_t)NTask * sizeof(long));
        s->count = (int *)  malloc((size_t)NTask * sizeof(int));
        if(!s->start || !s->count) {
            free(s->start); free(s->count);
            s->start = NULL; s->count = NULL; s->ntask_allocated = 0;
            return 1;
        }
        s->ntask_allocated = NTask;
    }
    for(int t = 0; t < NTask; t++) {s->start[t] = 0; s->count[t] = 0;}
    s->capacity = 256;
    s->slots = (int *) malloc((size_t)s->capacity * sizeof(int));
    if(!s->slots) {s->capacity = 0; return 1;}
    s->mark = mark;
    s->num_pool = num_pool;
    s->j_to_pool = j_to_pool;
    s->npart_bound = (j_to_pool != NULL) ? npart_bound : 0;
    s->failed = 0;
    return 0;
}

static int gx_send_set_grow(struct ghost_send_set *s)
{
    if(s->capacity > LONG_MAX / 2) {return 1;}
    const long new_capacity = 2 * s->capacity;
    if((unsigned long)new_capacity > (unsigned long)(SIZE_MAX / sizeof(int))) {return 1;}
    int *grown = (int *) realloc(s->slots, (size_t)new_capacity * sizeof(int));
    if(!grown) {return 1;}
    s->slots = grown;
    s->capacity = new_capacity;
    return 0;
}

int gx_send_set_emit(struct ghost_send_set *s, int peer, const int *slots, int n)
{
    if(s->failed) {return 1;}
    /* A peer out of range, arriving out of order or a second time, or a slot
     * outside the pool, can only come from a broken receiver: its slots would be
     * sent out of order or split, or written outside the marker, which outlives
     * the call.  Stop rather than build on it. */
    int bad = (peer < 0 || peer >= NTask || n < 0 || (peer != s->peer && peer <= s->last_peer));
    for(int k = 0; k < n && !bad; k++) {bad = ((unsigned)slots[k] >= (unsigned)s->num_pool);}
    if(bad) {
        printf("ERROR: ghost send set on task %d was handed %d slots for peer %d after peer %d (pool %d); "
               "peers must arrive in ascending order, each in one run, with slots inside the pool\n",
               ThisTask, n, peer, s->last_peer, s->num_pool);
        fflush(stdout);
        gizmo_request_controlled_stop(7734, "ghost_exchange: send set handed an invalid emission",
                                      __FILE__, __LINE__, __FUNCTION__);
        s->failed = 1;
        return 1;
    }
    if(peer != s->peer) {
        gx_send_set_finish_peer(s);
        s->peer = peer;
        s->last_peer = peer;
        s->start[peer] = s->used;
    }
    for(int k = 0; k < n; k++) {
        const int p = slots[k];
        if(s->mark[p]) {continue;}
        if(s->used == s->capacity && gx_send_set_grow(s) != 0) {s->failed = 1; return 1;}
        s->mark[p] = 1;
        s->marks_outstanding++;
        s->slots[s->used++] = p;
        s->count[peer]++;
    }
    return 0;
}

/* ---- Utility: walk TopNodes to find which leaf a particle belongs to ---- */
static inline int ghost_toptree_leaf(peanokey key) {return domain_topleaf_of_key(key);}


/*!
 * \brief Main ghost exchange routine. Call before neighbor operations.
 *
 * For each remote top-level leaf whose bounding region overlaps any local
 * particle's search sphere, imports all particles from that leaf.
 * Ghost particles are appended to P[]/CellP[] starting at NumPart.
 *
 * After all neighbor operations, call ghost_exchange_cleanup() to remove ghosts.
 *
 * safety_factor: multiplier on search_radius for the overlap criterion.
 *   1.0 = normal (previous-step hmax is accurate).
 *   >1.0 = inflate search radius to account for h-growth during density iteration
 *          (e.g. 2.0 on first timestep when densities are just guesses).
 */
static inline int ghost_type_passes(int ptype, unsigned int mask)
{
    return (ptype >= 0 && ptype < 6 && (mask & (1u << (unsigned)ptype)) != 0u) ? 1 : 0;
}

/* Forward decls. */
/* Result of a single-backend ghost-exchange discovery attempt. The dispatcher
 * (ghost_exchange_impl) owns admission policy: a tile attempt that cannot fit
 * particle slots, or whose counts overflow the int MPI transport representation,
 * returns WITHOUT materialising ghosts (clean rollback), and the dispatcher
 * falls back to exact request-driven discovery. */
enum ghost_exchange_result {
    GHOST_EXCHANGE_COMPLETED = 0,
    GHOST_EXCHANGE_PARTICLE_CAPACITY_EXCEEDED,
    GHOST_EXCHANGE_COUNT_RANGE_EXCEEDED
};

static ghost_exchange_result ghost_exchange_request_driven_impl(const struct ghost_exchange_spec_t *spec,
                                                                const struct ghost_compact_record *import_rec = NULL);

/* Every spec uses the walk-export routed producer (sender fine-tree export +
 * bounded receiver walk).  Kept as a named predicate because the two search
 * modes reach that conclusion for different reasons, recorded here.
 *
 * ONEWAY: its reach is the query's own radius, which the sender knows exactly,
 * so routing needs nothing from the supply side.  The traversal AND export
 * opener are both R_open = h_q (mode_b_local_walker.cc, the R_open branch and
 * the topleaf export re-test), and the accept ignores h_j entirely
 * (ghost_exchange_functions.h gx_pair_accept_wrap_and_test, ONEWAY branch).
 * Query h already carries the spec safety factor, so a widened query cannot
 * outgrow the opener.  KEEP THOSE THREE IN STEP: if ONEWAY accept ever gains an
 * h_j term, or the opener stops using h_q, this must be re-derived.
 *
 * SYMMETRIC: the supply-side reach is bounded by the per-type node band the
 * sender opener walks against.  The band is seeded from the conservative union
 * of every radius source a leaf policy can select
 * (force_hmax_per_type_particle_radius, MODE_B_RADIUS_ALL_SOURCES), so it
 * dominates any radius_policy a spec can declare -- which is why this is a
 * property of the BAND, not of the loop.  A new radius-policy bit therefore
 * extends that union; it never needs a per-loop claim here.  A safety factor
 * above 1 (TURB_DIFF_DYNAMIC) is not a disqualifier either: both walks scale
 * the j-side reach they search with by the spec's safety factor, so their reach
 * equals the accept's at any safety.
 * Rank-uniform -- search_mode is a spec constant, identical on every rank, so
 * this never splits ranks across a collective. */
static inline int gx_walk_export_eligible(const struct ghost_exchange_spec_t *spec)
{
    return spec != NULL;
}

static void ghost_exchange_impl(const struct ghost_exchange_spec_t *spec,
                                const struct ghost_compact_record *import_rec = NULL)
{
    /* Tiny-N corridor counter: increments on API entry, before any
     * dispatch. Mode B paths in run_neighbor_loop must NOT enter this
     * function. Counts even single-rank early-out cases by design. See
     * declarations/lifecycle_counters.h. */
    g_ghost_import_counter++;

    /* Every request is answered by request-driven discovery, whatever its search
     * mode: ONEWAY opens on the query's own radius, SYMMETRIC on the per-type
     * node band that bounds any radius policy.  Neither is a property of a
     * specific loop, so there is nothing here to key on. */
    ghost_exchange_request_driven_impl(spec, import_rec);
}

/* Public entry for new-style callers that build their own spec literal at
 * the call site (mech_fb_v1 onward). The literal IS the single source of
 * truth for that loop's physics — to flip mode / supply_mask / query list,
 * edit the literal at the caller. Dispatch keys only on spec fields
 * (explicit query list, or search_mode == NGB_SEARCH_ONEWAY). */
extern "C" void ghost_exchange_run(const struct ghost_exchange_spec_t *spec)
{
    ghost_exchange_impl(spec);
}

static inline int ghost_particle_slots_fit(long long required)
{
    if(required > (long long)All.MaxPart) {return 0;}
    if(All.TotN_gas > 0 && required > (long long)All.MaxPartGas) {return 0;}
    return 1;
}

/* SSOT for "what a send slot contains": one exported particle's P (+ gas CellP,
   zeroed for non-gas). Used by BOTH import pack loops and ghost_refresh_values()
   so the refresh cannot drift from import. src_P/src_CellP are the value source
   (production import + refresh pass P/CellP; the refresh harness passes a copy). */
static inline void gx_pack_send_slot(const struct particle_data *src_P,
                                     const struct gas_cell_data *src_CellP,
                                     int j,
                                     struct particle_data *dst_P,
                                     struct gas_cell_data *dst_CellP)
{
    *dst_P = src_P[j];
    if(src_P[j].Type == 0 && j < N_gas) *dst_CellP = src_CellP[j];
    else                                memset(dst_CellP, 0, sizeof(struct gas_cell_data));
}

/* Time every particle in the live ghost pool is current to, or -1 when there is
 * no live certified pool. Set once per import/refresh, after every exported slot
 * has been advanced to that time, and cleared wherever the pool it describes
 * stops existing.
 *
 * Consumers compare it against the time they need rather than trusting it
 * outright, so a stale or cleared stamp costs a per-particle check and never a
 * wrong answer. Nothing can corrupt it in the other direction, because no path
 * moves a particle backwards -- drift_particle refuses that outright. */
static integertime g_ghost_pool_current_ti = -1;
integertime ghost_pool_current_ti(void) { return g_ghost_pool_current_ti; }

/* Advance every particle about to be exported to the current time, so nothing
 * goes on the wire behind the time its receiver will read it at.
 *
 * A ghost shipped behind the current time has to be advanced again by every rank
 * that receives it, in neighbour-list order, inside the barrier-sensitive part of
 * the dispatch -- work the owner can do once, in pool order, here. It also lets a
 * receiver rely on the pool's currency instead of re-deriving it per particle,
 * and it is a prerequisite for ever shipping a compact ghost record: the fields
 * the drift needs are exactly the ones a compaction would drop.
 *
 * Threaded, because the drift is real per-particle work -- it runs the implicit
 * thermochemistry solve through set_eos_pressure. That requires each particle be
 * visited exactly once: a particle exported to several ranks appears once per
 * destination, and two threads testing its Ti_current before either writes would
 * advance it twice. Establishing the distinct set first is what keeps the
 * parallel pass safe, at one stamp compare per slot; the stamp is
 * generation-counted so it never needs clearing between calls. */
/* Returns 0 when every exported slot stands at t_now, nonzero when the drift that
 * would have advanced them did not complete -- see drift_particles_batch. The pool
 * stamp the callers publish rests on this having succeeded on EVERY rank, so a
 * caller that stamps regardless would assert a currency the pool does not have,
 * and the scan that would notice is the one the stamp suppresses. */
/* The distinct particles behind a time, gathered from one or more index lists and
 * then drifted together: begin, add each list, drift.  The batch drift threads over
 * the particles it is handed, so each must appear once -- two threads advancing the
 * same particle would drift it twice.  The stamp is generation-counted, so it never
 * needs clearing between calls, and it is sized once to the particle count.
 *
 * The work list holds only the particles actually behind, so it is both the drift
 * list and the h-dirty list.  drift_particle rescales KernelRadius, so a mark is owed
 * for a particle that moved -- but marking every listed particle would drive the
 * dirty tracker toward a full-pool refresh on the many steps where nothing was
 * behind.
 *
 * begin and add return nonzero when their storage cannot grow; nothing has been
 * drifted then, and a controlled stop is requested, because the particles these
 * lists hold would otherwise be used behind the current time. */
static std::vector<unsigned int> gx_behind_seen;
static unsigned int gx_behind_seen_gen = 0;
static std::vector<int> gx_behind_list;

static int gx_drift_distinct_storage_failed(void)
{
    printf("ghost_exchange: task %d could not grow the list of particles to drift\n", ThisTask);
    fflush(stdout);
    gizmo_request_controlled_stop(7739, "ghost_exchange: could not allocate the drift work list",
                                  __FILE__, __LINE__, __FUNCTION__);
    return 1;
}

static int gx_drift_distinct_begin(void)
{
    try {
        if(gx_behind_seen.size() < (size_t)NumPart) {gx_behind_seen.assign((size_t)NumPart, 0u);}
    } catch(const std::bad_alloc &) {return gx_drift_distinct_storage_failed();}
    if(++gx_behind_seen_gen == 0u) {std::fill(gx_behind_seen.begin(), gx_behind_seen.end(), 0u); gx_behind_seen_gen = 1u;}
    gx_behind_list.clear();
    return 0;
}

static int gx_drift_distinct_add(const int *idx, int n, integertime t_now)
{
    int shadow_n = 0;
    const auto *walk_shadow = host_walk_shadow_ptr(&shadow_n);
    try {
        for(int k = 0; k < n; k++) {
            const int j = idx[k];
            if(j < 0 || j >= NumPart) {continue;}
            const auto *leaf = host_walk_shadow_mode_b_leaf(walk_shadow, shadow_n, j);
            if((leaf ? leaf->Ti_current : P[j].Ti_current) == t_now) {continue;}
            if(gx_behind_seen[(size_t)j] == gx_behind_seen_gen) {continue;}
            gx_behind_seen[(size_t)j] = gx_behind_seen_gen;
            gx_behind_list.push_back(j);
        }
    } catch(const std::bad_alloc &) {return gx_drift_distinct_storage_failed();}
    return 0;
}

/* Returns 0 when every gathered particle stands at t_now, nonzero when the drift that
 * would have advanced them did not complete -- see drift_particles_batch. */
static int gx_drift_distinct_to_time(integertime t_now)
{
    if(gx_behind_list.empty()) {return 0;}
    const int n_behind = (int)gx_behind_list.size();
    const int *behind_idx = gx_behind_list.data();
    const int drift_status = drift_particles_batch(behind_idx, n_behind, t_now);
    gizmo_mark_kernel_radius_dirty_indices(behind_idx, n_behind);
    return drift_status;
}

static int gx_certify_send_list_current(const int *home_idx, int n_slots, integertime t_now)
{
    if(!home_idx || n_slots <= 0) {return 0;}
    if(gizmo_full_drift_ti() == t_now) {return 0;}
    int any_behind = 1;
    if(gizmo_gpu_send_list_any_behind(home_idx, n_slots, t_now, &any_behind) && any_behind == 0) {return 0;}
    if(gx_drift_distinct_begin() != 0 || gx_drift_distinct_add(home_idx, n_slots, t_now) != 0) {return 1;}
    return gx_drift_distinct_to_time(t_now);
}

/* The receiver's half of discovery, shared by both backends.  A backend walks its
 * envelopes and records, per envelope, the local particles that may be neighbours
 * once drifted to the current time -- a superset, because a particle it did not
 * drift may have moved since its position was stored.  This settles each row:
 * drift the distinct candidates of the whole batch to the current time, keep
 * exactly those the query accepts at their current position and radius, and hand
 * their pool slots to the send set.  Accepting on stored positions instead would
 * both miss particles that moved into reach and send ones that moved out of it.
 *
 * Nothing is emitted unless every candidate was drifted: storage that cannot grow,
 * or a drift that did not complete, fails the batch before its first emission.
 * Rows must arrive with peers in ascending order (the send set's contract), each with
 * candidate storage of its own: a row's candidates are compacted in place, so no second
 * buffer is needed, and rows are compacted at the same time on different threads.  The accept
 * pass runs on all threads; the emission pass after it stays in row order. */
int gx_send_set_accept_rows(struct ghost_send_set *s, struct gx_candidate_row *rows, long n_rows,
                            int search_mode, mode_b_radius_policy_t radius_policy,
                            double j_radius_scale, double safety_factor)
{
    if(s->failed) {return 1;}
    const integertime t_now = All.Ti_Current;
    /* The pool is reused only while it was built over exactly this particle set, and holds every
       particle of positive mass; a candidate the walks could return is therefore always in it.  One
       that is not, or a map of another size, means the cache is stale or the walk is malformed, and
       dropping the candidate would silently narrow the answer -- so the run stops instead. */
    if(!s->j_to_pool || s->npart_bound != NumPart) {
        printf("ghost_exchange: task %d supply map covers %d particles, the rank holds %d\n", ThisTask, s->npart_bound, NumPart);
        fflush(stdout);
        gizmo_request_controlled_stop(7738, "ghost_exchange: receiver supply map does not match the particle set",
                                      __FILE__, __LINE__, __FUNCTION__);
        s->failed = 1;
        return 1;
    }

    int shadow_n = 0;
    const auto *walk_shadow = host_walk_shadow_ptr(&shadow_n);

    /* Every candidate must be a particle of this set with a supply-pool slot (above).  The rows are tested on all
       threads; only a failure rescans them in order, so the message names the first bad candidate. */
    const int rows_threaded = gizmo_host_threads_take(HOST_THREAD_NEIGHBOUR_WORK, n_rows);
    int any_outside = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) reduction(|:any_outside) if(rows_threaded)
#endif
    for(long r = 0; r < n_rows; r++) {
        const struct gx_candidate_row *row = &rows[r];
        for(int c = 0; c < row->count; c++) {
            const int j = row->local_index[c];
            const int pp = (j >= 0 && j < NumPart) ? s->j_to_pool[j] : -1;
            if(pp < 0 || pp >= s->num_pool) {any_outside = 1;}
        }
    }
    for(long r = 0; any_outside && r < n_rows; r++) {
        const struct gx_candidate_row *row = &rows[r];
        for(int c = 0; c < row->count; c++) {
            const int j = row->local_index[c];
            const int pp = (j >= 0 && j < NumPart) ? s->j_to_pool[j] : -1;
            if(pp < 0 || pp >= s->num_pool) {
                printf("ghost_exchange: task %d receiver candidate %d (of 0..%d) has no supply-pool slot\n", ThisTask, j, NumPart - 1);
                fflush(stdout);
                gizmo_request_controlled_stop(7738, "ghost_exchange: receiver candidate outside the supply pool",
                                              __FILE__, __LINE__, __FUNCTION__);
                s->failed = 1;
                return 1;
            }
        }
    }

    if(gizmo_full_drift_ti() != t_now) {
        if(gx_drift_distinct_begin() != 0) {s->failed = 1; return 1;}
#ifdef _OPENMP
        int par_drift_done = 0;
        if(rows_threaded && n_rows >= 256) {
            const int nthr_d = omp_get_max_threads();
            std::vector<std::vector<int>> tbehind;
            int tb_ok = 1;
            try {tbehind.resize((size_t)(nthr_d > 0 ? nthr_d : 1));}
            catch(const std::bad_alloc &) {tb_ok = 0;}
            if(tb_ok) {
                unsigned int *seen = gx_behind_seen.data();
                const unsigned int gen = gx_behind_seen_gen;
                int alloc_fail = 0;
#pragma omp parallel for schedule(dynamic, 64)
                for(long r = 0; r < n_rows; r++) {
                    if(__atomic_load_n(&alloc_fail, __ATOMIC_RELAXED)) {continue;}
                    const int tid = omp_get_thread_num();
                    std::vector<int> &mine = tbehind[(size_t)tid];
                    const int *idx = rows[r].local_index;
                    const int cnt = rows[r].count;
                    for(int k = 0; k < cnt; k++) {
                        const int j = idx[k];
                        if(j < 0 || j >= NumPart) {continue;}
                        const auto *leaf = host_walk_shadow_mode_b_leaf(walk_shadow, shadow_n, j);
                        if((leaf ? leaf->Ti_current : P[j].Ti_current) == t_now) {continue;}
                        if(__atomic_load_n(&seen[(size_t)j], __ATOMIC_RELAXED) == gen) {continue;}
                        if(__atomic_exchange_n(&seen[(size_t)j], gen, __ATOMIC_RELAXED) != gen) {
                            try {mine.push_back(j);} catch(const std::bad_alloc &) {__atomic_store_n(&alloc_fail, 1, __ATOMIC_RELAXED); break;}
                        }
                    }
                }
                if(alloc_fail) {gx_drift_distinct_storage_failed(); s->failed = 1; return 1;}
                try {
                    size_t total_b = 0;
                    for(const auto &v : tbehind) {total_b += v.size();}
                    gx_behind_list.reserve(total_b);
                    for(const auto &v : tbehind) {gx_behind_list.insert(gx_behind_list.end(), v.begin(), v.end());}
                } catch(const std::bad_alloc &) {gx_drift_distinct_storage_failed(); s->failed = 1; return 1;}
                par_drift_done = 1;
            }
        }
        if(!par_drift_done)
#endif
        {
            for(long r = 0; r < n_rows; r++) {
                if(gx_drift_distinct_add(rows[r].local_index, rows[r].count, t_now) != 0) {s->failed = 1; return 1;}
            }
        }
        if(gx_drift_distinct_to_time(t_now) != 0) {s->failed = 1; return 1;}
        walk_shadow = host_walk_shadow_ptr(&shadow_n);
    }

    /* Exact acceptance at current positions; accepted pool slots replace the
     * candidates at the front of each row.  Mass is tested again because the drift
     * can remove a particle (an outflow boundary zeroes it).  Reach comes from THIS caller's spec, not
     * from whatever policy the cached pool happened to be built under: pool
     * membership is reused across differing radius policies, and only the tile/BVH/
     * compact geometry may use the build-time policy, because its leaf h was baked
     * with it.  Each row compacts only its own list, so the rows are accepted on all threads. */
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) if(rows_threaded)
#endif
    for(long r = 0; r < n_rows; r++) {
        struct gx_candidate_row *row = &rows[r];
        const struct gx_export_envelope_t *e = row->envelope;
        int n_accepted = 0;
        for(int c = 0; c < row->count; c++) {
            const int j = row->local_index[c];
            const auto *leaf = host_walk_shadow_mode_b_leaf(walk_shadow, shadow_n, j, radius_policy);
            if(leaf && leaf->Ti_current != t_now) {leaf = nullptr;}
            if(!((leaf ? leaf->Mass : P[j].Mass) > 0)) {continue;}
            const double hj = gx_policy_scaled_h(j, leaf, radius_policy, j_radius_scale, safety_factor);
            if(gx_pair_accept_wrap_and_test(e->pos[0] - (leaf ? leaf->Pos[0] : (double)P[j].Pos[0]),
                                            e->pos[1] - (leaf ? leaf->Pos[1] : (double)P[j].Pos[1]),
                                            e->pos[2] - (leaf ? leaf->Pos[2] : (double)P[j].Pos[2]),
                                            e->h, hj, search_mode)) {
                row->local_index[n_accepted++] = s->j_to_pool[j];
            }
        }
        row->count = n_accepted;
    }

    /* Emit accepted slots per peer. When threaded with clean initial send_set state (s->peer < 0),
     * deduplicate each peer's rows across ALL OpenMP threads using atomic byte-marking into
     * s->mark[] plus per-thread unique touched lists (O(unique <= num_pool) scratch, no raw-hit cap,
     * parallel even for 1-3 peers on fat ranks). Closed peers clear their own marks immediately;
     * the final peer keeps its marks set with s->peer open and s->marks_outstanding exact so a
     * batched caller continuing that peer via serial gx_send_set_emit sees the identical invariant.
     * Any out-of-range slot or allocation failure rolls back the current peer's marks cleanly and
     * delegates from that peer onward to serial gx_send_set_emit (exact error reporting/fallback). */
    long serial_from = 0;
#ifdef _OPENMP
    if(rows_threaded && n_rows >= 256 && s->peer < 0 && s->num_pool > 0) {
        struct PeerRun { int peer; long r0, r1; };
        std::vector<PeerRun> pruns;
        int order_ok = 1;
        int prev_peer = s->last_peer;
        try {
            for(long r = 0; r < n_rows; r++) {
                if(rows[r].count < 0) {order_ok = 0; break;}
                if(rows[r].count == 0) {continue;}
                const int p = rows[r].peer;
                if(p < 0 || p >= NTask) {order_ok = 0; break;}
                if(!pruns.empty() && pruns.back().peer == p) {
                    pruns.back().r1 = r + 1;
                } else {
                    if(p <= prev_peer) {order_ok = 0; break;}
                    prev_peer = p;
                    pruns.push_back({p, r, r + 1});
                }
            }
        } catch(const std::bad_alloc &) {order_ok = 0;}
        const int n_peers = (int)pruns.size();
        if(order_ok && n_peers >= 1) {
            const int n_workers = omp_get_max_threads() > 0 ? omp_get_max_threads() : 1;
            std::vector<std::vector<int>> t_touched;
            std::vector<long> t_off;
            int prep_ok = 1;
            try {
                t_touched.resize((size_t)n_workers);
                t_off.assign((size_t)n_workers + 1, 0);
            } catch(const std::bad_alloc &) {prep_ok = 0;}
            if(prep_ok) {
                unsigned char *const mark = s->mark;
                const unsigned int pool_u = (unsigned int)s->num_pool;
                int all_done = 1;
                for(int pi = 0; pi < n_peers; pi++) {
                    const int peer = pruns[(size_t)pi].peer;
                    const long r0 = pruns[(size_t)pi].r0;
                    const long r1 = pruns[(size_t)pi].r1;
                    const int is_last_peer = (pi == n_peers - 1) ? 1 : 0;
                    for(int t = 0; t < n_workers; t++) {t_touched[(size_t)t].clear();}
                    int any_err = 0;
#pragma omp parallel for schedule(dynamic, 64) num_threads(n_workers)
                    for(long r = r0; r < r1; r++) {
                        if(__atomic_load_n(&any_err, __ATOMIC_RELAXED)) {continue;}
                        const int cnt = rows[r].count;
                        if(cnt <= 0) {continue;}
                        const int *sl = rows[r].local_index;
                        const int tid = omp_get_thread_num();
                        std::vector<int> &mine = t_touched[(size_t)tid];
                        for(int k = 0; k < cnt; k++) {
                            const int slot = sl[k];
                            if((unsigned int)slot >= pool_u) {
                                __atomic_store_n(&any_err, 1, __ATOMIC_RELAXED);
                                break;
                            }
                            if(__atomic_load_n(&mark[slot], __ATOMIC_RELAXED) == 0) {
                                if(__atomic_exchange_n(&mark[slot], (unsigned char)1, __ATOMIC_RELAXED) == 0) {
                                    try {mine.push_back(slot);}
                                    catch(const std::bad_alloc &) {
                                        __atomic_store_n(&mark[slot], (unsigned char)0, __ATOMIC_RELAXED);
                                        __atomic_store_n(&any_err, 2, __ATOMIC_RELAXED);
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    long peer_total = 0;
                    for(int t = 0; t < n_workers; t++) {
                        t_off[(size_t)t] = peer_total;
                        peer_total += (long)t_touched[(size_t)t].size();
                    }
                    t_off[(size_t)n_workers] = peer_total;

                    auto clear_peer_marks = [&]() {
#pragma omp parallel for schedule(static) num_threads(n_workers) if(peer_total >= 4096)
                        for(int t = 0; t < n_workers; t++) {
                            const std::vector<int> &v = t_touched[(size_t)t];
                            const size_t vn = v.size();
                            for(size_t q = 0; q < vn; q++) {mark[v[q]] = 0;}
                        }
                    };

                    if(any_err) {
                        clear_peer_marks();
                        serial_from = r0;
                        all_done = 0;
                        break;
                    }
                    int cap_ok = 1;
                    while(s->used + peer_total > s->capacity) {
                        if(gx_send_set_grow(s) != 0) {cap_ok = 0; break;}
                    }
                    if(!cap_ok) {
                        clear_peer_marks();
                        s->failed = 1;
                        return 1;
                    }
                    const long base_used = s->used;
                    if(peer_total > 0) {
#pragma omp parallel for schedule(static) num_threads(n_workers) if(peer_total >= 4096)
                        for(int t = 0; t < n_workers; t++) {
                            const std::vector<int> &v = t_touched[(size_t)t];
                            if(!v.empty()) {
                                memcpy(s->slots + base_used + t_off[(size_t)t], v.data(), v.size() * sizeof(int));
                            }
                        }
                        if(peer_total > 1) {
                            std::sort(s->slots + base_used, s->slots + base_used + peer_total);
                        }
                    }
                    s->start[peer] = base_used;
                    s->count[peer] = (int)peer_total;
                    s->used = base_used + peer_total;
                    s->last_peer = peer;
                    if(is_last_peer) {
                        s->peer = peer;
                        s->marks_outstanding = peer_total;
                    } else {
                        clear_peer_marks();
                    }
                }
                if(all_done) {serial_from = n_rows;}
            }
        }
    }
#endif
    for(long r = serial_from; r < n_rows; r++) {
        if(rows[r].count > 0 &&
           gx_send_set_emit(s, rows[r].peer, rows[r].local_index, rows[r].count) != 0) {return 1;}
    }
    return 0;
}

/* Forward import owns this wire pool. Unfiltered refresh can also use it when
 * the stride pool is occupied or its capacity limit is too small. */
struct GxMpiBuffers {
    char *d_send_buf = nullptr;
    size_t d_send_cap = 0;
    char *d_recv_buf = nullptr;
    size_t d_recv_cap = 0;
    int *d_send_slots = nullptr;
    size_t d_send_slots_cap = 0;
    int *d_recv_slots = nullptr;
    size_t d_recv_slots_cap = 0;
};
static GxMpiBuffers g_forward_mpi_bufs;
static GxMpiBuffers g_forward_coherent_bufs;
static int g_ghost_mpi_buffers_in_use = 0;

static int gx_coherent_grow(char *&buf, size_t &cap, size_t need, const char *label)
{
    if(need == 0 || (buf && cap >= need)) {return 1;}
    if(!gizmo_device_has_room(need, 0.5)) {return 0;}
    if(buf) {try {gizmo_gpu_fence_device();} catch(...) {return 0;} gizmo_gpu_free_device_unfenced(buf); buf = nullptr; cap = 0;}
    buf = (char *)gizmo_gpu_alloc_device(need, label); cap = buf ? need : 0;
    return buf != nullptr;
}

static int gx_slot_grow(int *&buf, size_t &cap, size_t need, const char *label)
{
    if(need == 0 || (buf && cap >= need)) {return 1;}
    if(!gizmo_device_has_room(need, 0.5)) {return 0;}
    if(buf) {
        try {gizmo_gpu_fence_device();} catch(...) {return 0;}
        gizmo_gpu_free_device_unfenced(buf);
        buf = nullptr; cap = 0;
    }
    buf = (int *)gizmo_gpu_alloc_device(need, label);
    cap = buf ? need : 0;
    return buf != nullptr;
}

struct GxMpiBufferUse {
    GxMpiBufferUse() {++g_ghost_mpi_buffers_in_use;}
    ~GxMpiBufferUse() {--g_ghost_mpi_buffers_in_use;}
};

/* SSOT for the forward particle+cell transport: pack the exported slots and carry
   them with two typed Alltoallv calls (P always; CellP only when gas exists
   globally) with element-unit counts. Used by BOTH import impls (materialising
   ghosts at &P[NumPart]) and ghost_refresh_values() (overwriting existing ghost
   slots at &P[NumPart_before_ghost]). ghost_refresh_values_compact() passes a
   compact record instead: one Alltoallv of rec->bytes per slot, always received into
   staging and unpacked by the record into the existing ghost slots. Verbose per-impl
   diagnostics stay at the call sites; only the pack and the transport are factored here.

   The payload is carried in rounds rather than staged whole. A crowded step exports
   a large multiple of a rank's own particles -- a near-all-active FIF step asked for
   1110 MB of particle_data + gas_cell_data at once, more than the whole working pool
   -- and staging that in one piece made this transport something that has to fit,
   which is exactly what the pool is not sized for: it counts only what cannot be
   broken up, and expects everything else to take more rounds when there is less room
   (see arena_megabytes_from_tenants). Rounds put this transport back under that rule,
   so a bigger pool buys fewer rounds and never decides whether the step works.

   A round carries, for every peer, the next slice of that peer's run. Both ends
   apply the same rule to the same per-peer counts, which were exchanged before this
   is called, so each rank already knows what it will receive in each round and no
   further count exchange is needed. Slices land at their final offsets, so the
   delivered pool is identical to what a single round produced. */
static int gx_pack_and_forward_particle_exchange(const int *send_home_idx,
                                                 const int *send_count, const int *send_disp,
                                                 struct particle_data *dst_P,
                                                 struct gas_cell_data *dst_CellP,
                                                 const int *recv_count, const int *recv_disp,
                                                 const struct ghost_compact_record *rec,
                                                 const int *recv_target_slots = NULL,
                                                 int agreed_one_round = 0,
                                                 int host_pack_prepared = 0,
                                                 int *recv_home_idx_out = NULL,
                                                 int *unpacked_on_device_out = NULL)
{
    if(unpacked_on_device_out) {*unpacked_on_device_out = 0;}
    /* rec, when given, carries only a compact record per slot (a value refresh or compact
       corridor import). When recv_home_idx_out is also provided, each wire slot prefixes
       the sender's int home_idx so particles, cells, and home indices travel in a single
       collective. */
    const int piggyback_home = (rec != NULL && recv_home_idx_out != NULL) ? 1 : 0;
    const size_t rec_wire_bytes = rec ? (rec->bytes + (piggyback_home ? sizeof(int) : 0)) : 0;
    const size_t slot_bytes = rec ? rec_wire_bytes : sizeof(struct particle_data) + sizeof(struct gas_cell_data);
    bool all_rounds_unpacked_on_device = (rec != NULL);
    bool local_exchange_ok = true;
    if(!host_pack_prepared && rec && rec->prepare_host_pack) {
        if(gizmo_controlled_stop_local_reason() == NULL) {rec->prepare_host_pack();}
        int stop_local = (gizmo_controlled_stop_local_reason() != NULL) ? 1 : 0;
        int stop_any = 0;
        MPI_Allreduce(&stop_local, &stop_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(stop_any) {
            if(!stop_local) {
                gizmo_request_controlled_stop(90009004, "gx_pack_and_forward_particle_exchange: peer aborted host pack prep",
                                              __FILE__, __LINE__, __FUNCTION__);
            }
            return 0;
        }
    }
    /* Where the particle storage is CUDA managed memory, MPI does not write it directly: each round is received
       into host staging and copied in (gizmo_particle_storage_needs_staged_mpi_receive).  Elsewhere the round is
       received in place, as it always was. */
    const int recv_staged = rec ? 1 : gizmo_particle_storage_needs_staged_mpi_receive();
    const int recv_cellp = !rec && recv_staged && (All.TotN_gas > 0);
    const int staging_blocks = (rec ? 1 : 2) + (recv_staged ? 1 : 0) + (recv_cellp ? 1 : 0) + 4 + (recv_staged ? 1 : 0);

    int slots_per_peer = INT_MAX;
    long long tightest_free = 0;
    int rounds = 1;
    long long heaviest_rank_bytes = 0;
    size_t staging_bytes = 0;
    int short_local = 0, short_any = 0;
    if(!(agreed_one_round && rec != NULL)) {
    /* Fast-path exact 1-round check using each rank's actual sparse neighbor counts
       (send_count/recv_count), rather than assuming every rank talks to all NTask peers
       simultaneously.  Only when at least one rank cannot fit 1 round with headroom do
       we fall back to the multi-round per-peer slice calculation (sized by actual active
       peer count, not NTask).  This drops sparse exchanges on large NTask from O(NTask)
       rounds to 1 round and saves an extra MPI_Allreduce on the common 1-round path. */
    long long longest_run = 0, carried_send = 0, carried_recv = 0;
    int active_send_peers = 0, active_recv_peers = 0;
    for(int t = 0; t < NTask; t++) {
        if(send_count[t] > longest_run) {longest_run = send_count[t];}
        if(recv_count[t] > longest_run) {longest_run = recv_count[t];}
        if(send_count[t] > 0) {carried_send += send_count[t]; active_send_peers++;}
        if(recv_count[t] > 0) {carried_recv += recv_count[t]; active_recv_peers++;}
    }
    auto compute_staging_bytes = [&](long long s_slots_raw, long long r_slots_raw) -> size_t {
        const size_t s_slots = (size_t) (s_slots_raw > 0 ? s_slots_raw : 1);
        size_t bytes = rec ? gizmo_mymalloc_rounded_size(s_slots * rec_wire_bytes)
                           : gizmo_mymalloc_rounded_size(s_slots * sizeof(struct particle_data))
                             + gizmo_mymalloc_rounded_size(s_slots * sizeof(struct gas_cell_data));
        /* the per-peer count and offset arrays (four, five when staged) are taken before the round's buffers */
        bytes += (size_t) (4 + (recv_staged ? 1 : 0)) * gizmo_mymalloc_rounded_size((size_t) NTask * sizeof(int));
        if(recv_staged) {
            const size_t r_slots = (size_t) (r_slots_raw > 0 ? r_slots_raw : 1);
            if(rec) {bytes += gizmo_mymalloc_rounded_size(r_slots * rec_wire_bytes);}
            else {bytes += gizmo_mymalloc_rounded_size(r_slots * sizeof(struct particle_data));}
            if(recv_cellp) {bytes += gizmo_mymalloc_rounded_size(r_slots * sizeof(struct gas_cell_data));}
        }
        return bytes;
    };

    const size_t one_round_bytes = compute_staging_bytes(carried_send, carried_recv);
    /* Require 50% headroom against FreeBytes so callers still holding working arrays never
       exhaust the pool on a 1-round attempt; tight ranks fall back cleanly to multi-round. */
    const long long one_round_tight = (gizmo_alloc_fits_this_rank(one_round_bytes, staging_blocks)
                                       && (long long) one_round_bytes <= (long long) FreeBytes / 2) ? 0 : 1;
    long long probe_mine[4] = {longest_run, carried_send * (long long) slot_bytes, one_round_tight, -((long long) FreeBytes)};
    long long probe_most[4] = {0, 0, 0, 0};
    MPI_Allreduce(probe_mine, probe_most, 4, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
    if(probe_most[0] == 0) {return 1;}   /* nothing to send or receive on any rank */
    heaviest_rank_bytes = probe_most[1];
    tightest_free       = -probe_most[3];

    if(probe_most[2] == 0) {
        /* Every rank fits the entire exchange in a single round with headroom. */
        slots_per_peer = INT_MAX;
        rounds         = 1;
        staging_bytes  = one_round_bytes;
        short_local    = 0;
        short_any      = 0;
    } else {
        /* Multi-round fallback: budget slots_per_peer against actual active peers (not NTask),
           then verify the resulting first round fits on every rank. */
        const int active_peers = (active_send_peers > active_recv_peers) ? active_send_peers : active_recv_peers;
        const size_t per_peer = slot_bytes * (size_t) ((active_peers > 0) ? active_peers : 1);
        long long affordable = (per_peer > 0) ? (long long) (((size_t) FreeBytes / (recv_staged ? 4 : 2)) / per_peer) : 1;
        if(affordable < 1) {affordable = 1;}
        if(affordable > INT_MAX) {affordable = INT_MAX;}
        long long least_affordable = 1;
        MPI_Allreduce(&affordable, &least_affordable, 1, MPI_LONG_LONG, MPI_MIN, MPI_COMM_WORLD);
        slots_per_peer = (least_affordable > 0) ? (int) least_affordable : 1;

        long long first_round = 0, first_recv_round = 0;
        for(int t = 0; t < NTask; t++) {
            first_round += (send_count[t] < slots_per_peer) ? send_count[t] : slots_per_peer;
            first_recv_round += (recv_count[t] < slots_per_peer) ? recv_count[t] : slots_per_peer;
        }
        staging_bytes = compute_staging_bytes(first_round, first_recv_round);
        short_local = gizmo_alloc_fits_this_rank(staging_bytes, staging_blocks) ? 0 : 1;
        int short_max = 0;
        MPI_Allreduce(&short_local, &short_max, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        short_any = (short_max != 0);
        rounds = (int) ((probe_most[0] + slots_per_peer - 1) / slots_per_peer);
        if(rounds < 1) {rounds = 1;}
    }

    if(short_any)
    {
        if(short_local) {
            /* Two different shortages reach here: not enough bytes free, or no room
               left in the arena's table of live blocks. Say which, because raising
               the pool answers the first and does nothing at all for the second. */
            if((long long) staging_bytes > (long long) FreeBytes) {
                printf("Ghost exchange: rank %d needs %g MB to carry one round of exported particles but "
                       "has %g MB of working memory left. Raise Working_Mem_Pool_Per_Task_in_MB, or spread "
                       "the run over more ranks. Stopping.\n",
                       ThisTask, (double) staging_bytes / (1024.0 * 1024.0),
                       (double) FreeBytes / (1024.0 * 1024.0));
            } else {
                printf("Ghost exchange: rank %d cannot take the %d staging buffers for one round: the "
                       "working memory has %g MB free, so this is not a shortage of memory but of its "
                       "table of live blocks. Something above is holding an unusual number of "
                       "allocations. Stopping.\n",
                       ThisTask, staging_blocks, (double) FreeBytes / (1024.0 * 1024.0));
            }
            fflush(stdout);
        }
        gizmo_request_controlled_stop(7727,
            "ghost_exchange: not enough working memory to carry one round of the exported particles",
            __FILE__, __LINE__, __FUNCTION__);
        gizmo_exit_bad_stop_if_requested("ghost_exchange:forward_round");
        return 0;
    }
    }

    /* Say how the exchange was split, on a change of round count or once the load
       has grown by a quarter since the last word -- the same gating the tree's own
       transport report uses, so a run that never needs a second round says this once
       and a run growing toward one shows it coming. */
    if(ThisTask == 0 && !rec)   /* compact refreshes are a small fraction of an import's load: not reported */
    {
        static int last_rounds_reported = -1;
        static long long last_heaviest_reported = 0;
        if(rounds != last_rounds_reported ||
           heaviest_rank_bytes > last_heaviest_reported + last_heaviest_reported / 4)
        {
            last_rounds_reported    = rounds;
            last_heaviest_reported  = heaviest_rank_bytes;
            printf("Ghost exchange: %d round(s); heaviest rank carries %g MB, working memory free on the "
                   "tightest rank %g MB\n",
                   rounds, (double) heaviest_rank_bytes / (1024.0 * 1024.0),
                   (double) tightest_free / (1024.0 * 1024.0));
            fflush(stdout);
        }
    }

    int *round_send_count = (int *) mymalloc("gx_fwd_sc", NTask * sizeof(int));
    int *round_send_disp  = (int *) mymalloc("gx_fwd_sd", NTask * sizeof(int));
    int *round_recv_count = (int *) mymalloc("gx_fwd_rc", NTask * sizeof(int));
    int *round_recv_disp  = (int *) mymalloc("gx_fwd_rd", NTask * sizeof(int));
    int *staged_disp      = recv_staged ? (int *) mymalloc("gx_fwd_rsd", NTask * sizeof(int)) : NULL;

    for(int r = 0; r < rounds; r++)
    {
        const int taken = r * slots_per_peer;
        int staged = 0;
        for(int t = 0; t < NTask; t++)
        {
            int s = send_count[t] - taken; if(s < 0) {s = 0;} if(s > slots_per_peer) {s = slots_per_peer;}
            int v = recv_count[t] - taken; if(v < 0) {v = 0;} if(v > slots_per_peer) {v = slots_per_peer;}
            round_send_count[t] = s;
            round_send_disp[t]  = staged;
            staged += s;
            round_recv_count[t] = v;
            /* Straight into the slot this peer's run occupies in the delivered pool,
               so nothing has to be moved afterwards and the result does not depend
               on which round carried it. A peer whose run is already finished keeps
               its run's own start, which is always a real offset: an empty slice must
               still name somewhere inside the buffer, because the transport may form
               the address before it notices the count is zero. */
            round_recv_disp[t]  = (v > 0) ? (recv_disp[t] + taken) : recv_disp[t];
        }

        const size_t staging_slots = (size_t) (staged > 0 ? staged : 1);
        if(rec) {
            const size_t rb = rec_wire_bytes;
            const size_t payload_off = piggyback_home ? sizeof(int) : 0;
            const int slot_base = (int) (dst_P - P);   /* the delivered pool's first slot in P/CellP */
            int staged_total = 0;
            for(int t = 0; t < NTask; t++) {staged_disp[t] = staged_total; staged_total += round_recv_count[t];}

            /* Optional per-rank GPU-direct compact forward exchange (zero host-IF round-trip):
             * wire stride is exact rec->bytes (!piggyback_home), so GPU-direct and host-staged
             * peers interoperate transparently over gizmo_mpi_alltoallv_p2p. */
            const bool gpu_direct_elig = (!piggyback_home
                && rec->pack_device != nullptr && rec->unpack_device != nullptr
                && rec->unpack_batch == nullptr && rec->prepare_host_pack == nullptr
                && gizmo_particle_storage_device_reads_in_place() != 0
                && gizmo_gpu_is_host_backend() == 0
                && gizmo_gpu_memory_is_host_coherent() == 0
                && gizmo_mpi_gpu_direct_enabled() != 0
                && round_send_count[ThisTask] == 0 && round_recv_count[ThisTask] == 0
                && gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long)staged + (long long)staged_total));

            /* Coherent host-staged GPU pack/unpack: supports piggyback_home too because
             * send_rec/recv_rec stay host-staged for MPI and recv_home_idx_out extraction,
             * and pack_device/unpack_device probes below verify exact rb compatibility. */
            const bool gpu_host_stage_elig = (!gpu_direct_elig
                && rec->pack_device != nullptr && rec->unpack_device != nullptr
                && rec->unpack_batch == nullptr && rec->prepare_host_pack == nullptr
                && gizmo_particle_storage_is_device_resident() != 0
                && gizmo_gpu_is_host_backend() == 0
                && gizmo_gpu_memory_is_host_coherent() != 0
                && round_send_count[ThisTask] == 0 && round_recv_count[ThisTask] == 0
                && ((long long)staged + (long long)staged_total) >= 512);

            bool use_dev_send = ((gpu_direct_elig || gpu_host_stage_elig) && staged > 0
                                 && rec->pack_device(nullptr, nullptr, 0, rb) != 0);
            bool use_dev_recv = ((gpu_direct_elig || gpu_host_stage_elig) && staged_total > 0
                                 && rec->unpack_device(nullptr, nullptr, 0, rb, nullptr, -1) != 0);
            bool pack_aborted = false;
            const GxMpiBufferUse wire_use;
            GxMpiBuffers *const wire_bufs = gpu_host_stage_elig ? &g_forward_coherent_bufs : &g_forward_mpi_bufs;

            char *d_sbuf = nullptr, *d_rbuf = nullptr;
            int *d_send_slots = nullptr, *d_recv_slots = nullptr;

            if(use_dev_send) {
                const size_t sbytes = (size_t)staged * rb;
                const size_t sidx_b = (size_t)staged * sizeof(int);
                const size_t rbytes = (size_t)staged_total * rb;
                const size_t ridx_b = (size_t)staged_total * sizeof(int);
                const size_t fresh_s = sbytes > wire_bufs->d_send_cap ? sbytes : 0;
                const size_t fresh_r = rbytes > wire_bufs->d_recv_cap ? rbytes : 0;
                const size_t fresh_sidx = sidx_b > wire_bufs->d_send_slots_cap ? sidx_b : 0;
                const size_t fresh_ridx = ridx_b > wire_bufs->d_recv_slots_cap ? ridx_b : 0;
                const size_t need_r_est = use_dev_recv ? fresh_r + fresh_ridx : 0;
                if(gizmo_device_has_room(fresh_s + fresh_sidx + need_r_est, 0.5)
                   && (gpu_host_stage_elig ? gx_coherent_grow(wire_bufs->d_send_buf, wire_bufs->d_send_cap, sbytes, "gx_fwd_coherent_sbuf")
                                           : gizmo_gpu_grow_mpi_direct(wire_bufs->d_send_buf, wire_bufs->d_send_cap, sbytes, "gx_fwd_dev_sbuf"))) {
                    d_sbuf       = wire_bufs->d_send_buf;
                    if(gx_slot_grow(wire_bufs->d_send_slots, wire_bufs->d_send_slots_cap, sidx_b, "gx_fwd_dev_sidx")) {
                        d_send_slots = wire_bufs->d_send_slots;
                    }
                }
                if(!d_sbuf || !d_send_slots) {
                    use_dev_send = false;
                } else {
                    std::vector<int> h_send_slots;
                    bool flat_ok = true;
                    try { h_send_slots.resize((size_t)staged); }
                    catch(const std::bad_alloc &) { flat_ok = false; }
                    if(flat_ok) {
                        for(int t = 0; t < NTask; t++) {
                            if(round_send_count[t] <= 0) {continue;}
                            memcpy(h_send_slots.data() + round_send_disp[t],
                                   send_home_idx + send_disp[t] + taken,
                                   (size_t)round_send_count[t] * sizeof(int));
                        }
                        if(!gizmo_gpu_copy_to_device_staged(d_send_slots, h_send_slots.data(), sidx_b)) {
                            flat_ok = false;
                        }
                    }
                    if(!flat_ok) {
                        use_dev_send = false;
                    } else {
                        const int pack_rc = rec->pack_device(d_send_slots, d_sbuf, staged, rb);
                        if(pack_rc < 0) {
                            use_dev_send = false;
                            pack_aborted = true;
                            local_exchange_ok = false;
                            if(gizmo_controlled_stop_local_reason() == NULL) {
                                gizmo_request_controlled_stop(90009001,
                                    "gx_pack_and_forward_particle_exchange: device pack failed",
                                    __FILE__, __LINE__, __FUNCTION__);
                            }
                        } else if(pack_rc == 0) {
                            use_dev_send = false;
                        }
                    }
                }
            }

            if(use_dev_recv) {
                const size_t rbytes = (size_t)staged_total * rb;
                const size_t ridx_b = (size_t)staged_total * sizeof(int);
                const size_t fresh_r = rbytes > wire_bufs->d_recv_cap ? rbytes : 0;
                const size_t fresh_ridx = ridx_b > wire_bufs->d_recv_slots_cap ? ridx_b : 0;
                if(gizmo_device_has_room(fresh_r + fresh_ridx, 0.5)
                   && (gpu_host_stage_elig ? gx_coherent_grow(wire_bufs->d_recv_buf, wire_bufs->d_recv_cap, rbytes, "gx_fwd_coherent_rbuf")
                                           : gizmo_gpu_grow_mpi_direct(wire_bufs->d_recv_buf, wire_bufs->d_recv_cap, rbytes, "gx_fwd_dev_rbuf"))) {
                    d_rbuf       = wire_bufs->d_recv_buf;
                    if(gx_slot_grow(wire_bufs->d_recv_slots, wire_bufs->d_recv_slots_cap, ridx_b, "gx_fwd_dev_ridx")) {
                        d_recv_slots = wire_bufs->d_recv_slots;
                    }
                }
                if(!d_rbuf || !d_recv_slots) {
                    use_dev_recv = false;
                } else {
                    bool contig_ok = (recv_target_slots == NULL);
                    if(contig_ok) {
                        for(int t = 0; t < NTask; t++) {
                            if(round_recv_count[t] > 0 && staged_disp[t] != round_recv_disp[t]) {
                                contig_ok = false;
                                break;
                            }
                        }
                    }
                    bool rslots_ok = false;
                    if(contig_ok) {
                        rslots_ok = (gizmo_gpu_fill_iota(d_recv_slots, staged_total, slot_base) != 0);
                    } else {
                        std::vector<int> h_recv_slots;
                        bool alloc_r = true;
                        try { h_recv_slots.resize((size_t)staged_total); }
                        catch(const std::bad_alloc &) { alloc_r = false; }
                        if(alloc_r) {
                            for(int t = 0; t < NTask; t++) {
                                if(round_recv_count[t] <= 0) {continue;}
                                int *dst_s = h_recv_slots.data() + staged_disp[t];
                                if(recv_target_slots) {
                                    memcpy(dst_s, recv_target_slots + round_recv_disp[t],
                                           (size_t)round_recv_count[t] * sizeof(int));
                                } else {
                                    const int b = slot_base + round_recv_disp[t];
                                    for(int k = 0; k < round_recv_count[t]; k++) {dst_s[k] = b + k;}
                                }
                            }
                            rslots_ok = (gizmo_gpu_copy_to_device_staged(d_recv_slots, h_recv_slots.data(), ridx_b) != 0);
                        }
                    }
                    if(!rslots_ok) {
                        use_dev_recv = false;
                    } else {
                        (void)rec->unpack_device(nullptr, nullptr, -2, rb, nullptr, -1);
                        if(gizmo_controlled_stop_local_reason() != NULL) {
                            use_dev_recv = false;
                            local_exchange_ok = false;
                        }
                    }
                }
            }

            char *send_rec = nullptr;
            char *recv_rec = nullptr;
            if(!use_dev_send || gpu_host_stage_elig) {
                send_rec = (char *) mymalloc("gx_fwd_sR", staging_slots * rb);
                if(gpu_host_stage_elig && use_dev_send) {
                    if(!gizmo_gpu_copy_from_device_staged(send_rec, d_sbuf, (size_t)staged * rb)) {
                        use_dev_send = false; pack_aborted = true; local_exchange_ok = false;
                        memset(send_rec, 0, staging_slots * rb);
                        if(gizmo_controlled_stop_local_reason() == NULL) {gizmo_request_controlled_stop(90009001, "gx_pack_and_forward_particle_exchange: coherent staging copy failed", __FILE__, __LINE__, __FUNCTION__);}
                    }
                } else if(pack_aborted) {
                    memset(send_rec, 0, staging_slots * rb);
                } else if(staged > 0) {
#ifdef _OPENMP
#pragma omp parallel if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, staged))
#endif
                    for(int t = 0; t < NTask; t++)
                    {
                        if(round_send_count[t] <= 0) {continue;}
                        const int *home = send_home_idx + send_disp[t] + taken;
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
                        for(int k = 0; k < round_send_count[t]; k++)
                        {
                            const int j = home[k];
                            char *dst = send_rec + (size_t) (round_send_disp[t] + k) * rb;
                            if(piggyback_home) {memcpy(dst, &j, sizeof(int));}
                            if(j < 0) {memset(dst + payload_off, 0, rec->bytes); continue;}
                            rec->pack(j, dst + payload_off);
                        }
                    }
                }
            }
            if(!use_dev_recv || gpu_host_stage_elig) {
                recv_rec = (char *) mymalloc("gx_fwd_rR", (size_t) (staged_total > 0 ? staged_total : 1) * rb);
            }

            gizmo_mpi_alltoallv_p2p((gpu_direct_elig && use_dev_send) ? (const void *)d_sbuf : (const void *)send_rec,
                                    round_send_count, round_send_disp,
                                    (gpu_direct_elig && use_dev_recv) ? (void *)d_rbuf : (void *)recv_rec,
                                    round_recv_count, staged_disp, rb, MPI_COMM_WORLD);

            if(piggyback_home && recv_rec && staged_total > 0) {
#ifdef _OPENMP
#pragma omp parallel if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, staged_total))
#endif
                for(int t = 0; t < NTask; t++)
                {
                    if(round_recv_count[t] <= 0) {continue;}
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
                    for(int k = 0; k < round_recv_count[t]; k++) {
                        const char *src = recv_rec + (size_t) (staged_disp[t] + k) * rb;
                        memcpy(&recv_home_idx_out[round_recv_disp[t] + k], src, sizeof(int));
                    }
                }
            }

            if(use_dev_recv) {
                if(staged_total > 0) {
                    if(gpu_host_stage_elig && !gizmo_gpu_copy_to_device_staged(d_rbuf, recv_rec, (size_t)staged_total * rb)) {
                        use_dev_recv = false; all_rounds_unpacked_on_device = false; local_exchange_ok = false;
                        if(gizmo_controlled_stop_local_reason() == NULL) {gizmo_request_controlled_stop(90009001, "gx_pack_and_forward_particle_exchange: coherent receive staging copy failed", __FILE__, __LINE__, __FUNCTION__);}
                    }
                }
                if(use_dev_recv && staged_total > 0) {
                    /* First-touch bulk prefetch of newly-reached ghost tail slots prevents
                     * 4-KiB demand XNACK page-fault storms on Step 0 after host tail zeroing. */
                    if(!recv_target_slots && slot_base >= 0) {
                        static const void *s_pref_p = nullptr;
                        static const void *s_pref_c = nullptr;
                        static int s_pref_hw = 0;
                        if(s_pref_p != (const void *)P || s_pref_c != (const void *)CellP) {
                            s_pref_p = (const void *)P;
                            s_pref_c = (const void *)CellP;
                            s_pref_hw = 0;
                        }
                        int max_end = slot_base;
                        for(int t = 0; t < NTask; t++) {
                            if(round_recv_count[t] <= 0) {continue;}
                            const int e = slot_base + round_recv_disp[t] + round_recv_count[t];
                            if(e > max_end) {max_end = e;}
                        }
                        if(max_end > s_pref_hw) {
                            const int pref_lo = (s_pref_hw > slot_base) ? s_pref_hw : slot_base;
                            if(max_end > pref_lo) {
                                gpu_particles_arena_prefetch_range_to_device(pref_lo, max_end - pref_lo, 1);
                            }
                            s_pref_hw = max_end;
                        }
                    }
                    const int unp_rc = rec->unpack_device(d_recv_slots, d_rbuf, staged_total, rb, nullptr, -1);
                    if(unp_rc < 0) {
                        all_rounds_unpacked_on_device = false;
                        local_exchange_ok = false;
                        if(gizmo_controlled_stop_local_reason() == NULL) {
                            gizmo_request_controlled_stop(90009001,
                                "gx_pack_and_forward_particle_exchange: device unpack failed",
                                __FILE__, __LINE__, __FUNCTION__);
                        }
                    } else if(unp_rc == 0) {
                        all_rounds_unpacked_on_device = false;
                        bool fb_ready = (recv_rec != nullptr);
                        if(!fb_ready) {
                            recv_rec = (char *) mymalloc("gx_fwd_rR_fb", (size_t)staged_total * rb);
                            fb_ready = (gizmo_gpu_copy_from_device_staged(recv_rec, d_rbuf, (size_t)staged_total * rb) != 0);
                        }
                        if(fb_ready) {
#ifdef _OPENMP
#pragma omp parallel if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, staged_total))
#endif
                            for(int t = 0; t < NTask; t++)
                            {
                                if(round_recv_count[t] <= 0) {continue;}
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
                                for(int k = 0; k < round_recv_count[t]; k++)
                                {
                                    const char *src = recv_rec + (size_t) (staged_disp[t] + k) * rb;
                                    const int dst_slot = recv_target_slots ? recv_target_slots[round_recv_disp[t] + k]
                                                                           : (slot_base + round_recv_disp[t] + k);
                                    rec->unpack(dst_slot, src + payload_off);
                                }
                            }
                        } else {
                            local_exchange_ok = false;
                            gizmo_request_controlled_stop(90009001,
                                "gx_pack_and_forward_particle_exchange: D2H fallback failed",
                                __FILE__, __LINE__, __FUNCTION__);
                        }
                    } else if(gizmo_controlled_stop_local_reason() != NULL) {
                        all_rounds_unpacked_on_device = false;
                        local_exchange_ok = false;
                    }
                }
            } else {
                if(staged_total > 0) {all_rounds_unpacked_on_device = false;}
#ifdef _OPENMP
#pragma omp parallel if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, staged_total))
#endif
                for(int t = 0; t < NTask; t++)
                {
                    if(round_recv_count[t] <= 0) {continue;}
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
                    for(int k = 0; k < round_recv_count[t]; k++)
                    {
                        const char *src = recv_rec + (size_t) (staged_disp[t] + k) * rb;
                        const int dst_slot = recv_target_slots ? recv_target_slots[round_recv_disp[t] + k]
                                                               : (slot_base + round_recv_disp[t] + k);
                        rec->unpack(dst_slot, src + payload_off);
                    }
                }
            }

            if(recv_rec) {myfree(recv_rec);}
            if(send_rec) {myfree(send_rec);}
            if(d_recv_slots || d_send_slots || d_rbuf || d_sbuf) {
                try { gizmo_gpu_fence_device(); }
                catch(...) {
                    try { gizmo_gpu_fence_device(); }
                    catch(...) {
                        gizmo_fatal_hard_exit_reviewed(90009003,
                            "gx_pack_and_forward_particle_exchange: device cleanup fence failed",
                            __FILE__, __LINE__, __FUNCTION__);
                    }
                    gizmo_request_controlled_stop(90009001,
                        "gx_pack_and_forward_particle_exchange: device cleanup fence failed",
                        __FILE__, __LINE__, __FUNCTION__);
                    all_rounds_unpacked_on_device = false;
                    local_exchange_ok = false;
                }
            }
            continue;
        }
        struct particle_data *send_P = (struct particle_data *) mymalloc("gx_fwd_sP",
            staging_slots * sizeof(struct particle_data));
        struct gas_cell_data *send_CellP = (struct gas_cell_data *) mymalloc("gx_fwd_sC",
            staging_slots * sizeof(struct gas_cell_data));

        /* Each slot is an independent copy into its own staging row, so every peer's run is shared out over the threads. */
#ifdef _OPENMP
#pragma omp parallel if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, staged))
#endif
        for(int t = 0; t < NTask; t++)
        {
            /* Only step into the list for a peer this round still has slots for:
               a run that finished in an earlier round would address past its end. */
            if(round_send_count[t] <= 0) {continue;}
            const int *home = send_home_idx + send_disp[t] + taken;
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
            for(int k = 0; k < round_send_count[t]; k++)
            {
                const int j = home[k];
                const int off = round_send_disp[t] + k;
                /* A run that stopped early on its own guard leaves its remaining slots
                   unclaimed. Send them as zeros: the receiver counts them but no home
                   particle stands behind them, and staging is reused between rounds,
                   so carrying them as they lie would put stale bytes on the wire. */
                if(j < 0) {
                    memset(&send_P[off], 0, sizeof(struct particle_data));
                    memset(&send_CellP[off], 0, sizeof(struct gas_cell_data));
                    continue;
                }
                gx_pack_send_slot(P, CellP, j, &send_P[off], &send_CellP[off]);
            }
        }

        /* CellP is only exchanged when the simulation has any gas particles globally. With
           TotN_gas==0 (N-body / DM-only runs) CellP is allocated to size 0, so writing
           to dst_CellP would dereference out of bounds -- and no gas ghost can exist
           if no gas exists anywhere. */
        if(!recv_staged) {
            gizmo_mpi_alltoallv_p2p(send_P, round_send_count, round_send_disp,
                                    dst_P, round_recv_count, round_recv_disp,
                                    sizeof(struct particle_data), MPI_COMM_WORLD);
            if(All.TotN_gas > 0) {
                gizmo_mpi_alltoallv_p2p(send_CellP, round_send_count, round_send_disp,
                                        dst_CellP, round_recv_count, round_recv_disp,
                                        sizeof(struct gas_cell_data), MPI_COMM_WORLD);
            }
        } else {
            /* The round lands packed in host staging, one run per peer, and each run is copied to the slots
               its peer's run occupies in the delivered pool. */
            int staged_total = 0;
            for(int t = 0; t < NTask; t++) {staged_disp[t] = staged_total; staged_total += round_recv_count[t];}
            const size_t staged_slots = (size_t) (staged_total > 0 ? staged_total : 1);
            struct particle_data *recv_P = (struct particle_data *) mymalloc("gx_fwd_rP",
                staged_slots * sizeof(struct particle_data));
            struct gas_cell_data *recv_CellP = recv_cellp ? (struct gas_cell_data *) mymalloc("gx_fwd_rC",
                staged_slots * sizeof(struct gas_cell_data)) : NULL;
            gizmo_mpi_alltoallv_p2p(send_P, round_send_count, round_send_disp,
                                    recv_P, round_recv_count, staged_disp,
                                    sizeof(struct particle_data), MPI_COMM_WORLD);
            if(recv_cellp) {
                gizmo_mpi_alltoallv_p2p(send_CellP, round_send_count, round_send_disp,
                                        recv_CellP, round_recv_count, staged_disp,
                                        sizeof(struct gas_cell_data), MPI_COMM_WORLD);
            }
            /* Each thread copies its own contiguous share of every peer's run. */
#ifdef _OPENMP
#pragma omp parallel if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, staged_total))
#endif
            {
#ifdef _OPENMP
                const long n_shares = omp_get_num_threads(), share = omp_get_thread_num();
#else
                const long n_shares = 1, share = 0;
#endif
                for(int t = 0; t < NTask; t++) {
                    if(round_recv_count[t] <= 0) {continue;}
                    const long first = (round_recv_count[t] * share) / n_shares, last = (round_recv_count[t] * (share + 1)) / n_shares;
                    if(last <= first) {continue;}
                    memcpy(&dst_P[round_recv_disp[t] + first], &recv_P[staged_disp[t] + first], (size_t) (last - first) * sizeof(struct particle_data));
                    if(recv_cellp) {
                        memcpy(&dst_CellP[round_recv_disp[t] + first], &recv_CellP[staged_disp[t] + first], (size_t) (last - first) * sizeof(struct gas_cell_data));
                    }
                }
            }
            if(recv_CellP) {myfree(recv_CellP);}
            myfree(recv_P);
        }

        myfree(send_CellP);
        myfree(send_P);
    }

    if(staged_disp) {myfree(staged_disp);}
    myfree(round_recv_disp);
    myfree(round_recv_count);
    myfree(round_send_disp);
    myfree(round_send_count);
    if(unpacked_on_device_out) {*unpacked_on_device_out = (all_rounds_unpacked_on_device && local_exchange_ok) ? 1 : 0;}
    return local_exchange_ok ? 1 : 0;
}

/* struct gx_query_t is declared in core/proto.h (shared with GPU query builder in hydro/density_gpu.cc). */

/* gx_export_envelope_t (the sender->supply wire record) is declared in
 * mesh/neighbor_list.h: the device receiver traversal compiles in another
 * translation unit and consumes the same records. */

/* Walk-export routed producer — the discovery path for every spec that passes
 * gx_walk_export_eligible().  Sender: per local query mode_b_walk_and_export -> per-peer
 * NodeList -> fixed-size envelopes -> Alltoallv.  Receiver: mode_b_walk_from_start_nodes
 * (resume from the exported NodeList) -> gx_pair_accept_wrap_and_test (the ghost-exchange SSOT predicate)
 * -> the send set (which local pool slots go to which peer), which Steps 4-6 install from.
 * MODE-GENERIC (search_mode is passed through): this is the install target for both search
 * modes, so ONEWAY and SYMMETRIC discover on ONE substrate rather than two.
 *
 * COLLECTIVE-SAFE (C MPI buffers): every C allocation preceding a collective — the index
 * arrays before the Alltoall, the envelope buffers before the Alltoallv, the send set's growth
 * — is Allreduce-checked, so a NULL on ANY rank makes ALL ranks return the same status and
 * ranks never diverge across a collective.  NOT covered: the C++ containers
 * (ModeBExportSink, the per-peer envelope vectors) throw std::bad_alloc rank-locally rather
 * than returning NULL, so an allocation failure there aborts that rank instead of returning
 * a uniform status.  On GX_WALK_EXPORT_OK the send set is finished and holds the result; on
 * any other status it holds nothing and its marker is clear.
 *
 * THREADING (host): the sender-query loop and the received-envelope walk are both
 * `omp parallel for` — per-thread export sink and per-thread send buffers on the sender,
 * pre-sized per-envelope candidate slots on the receiver, so each thread writes only its own
 * index.  The walker's lazy node drift is the one shared mutation, each node drifted under its own lock
 * (tree_node_bring_current).  The candidates' drift is threaded over distinct particles
 * (gx_send_set_accept_rows), and so is the accept, each row compacting only its own list;
 * merge and send-set emission run serially, which keeps the resulting SET order-independent
 * and therefore deterministic across thread counts.
 *
 * MEMORY SHAPE: the threaded receiver materializes one candidate list per received envelope
 * before the accept pass.  That is bounded by the exported envelope volume, which is
 * measured sparse; a pathologically clustered geometry with very large tot_r would grow it,
 * so it is a known scaling watch-point rather than a fixed bound. */
/* RECEIVER_FAIL: some rank's receiver could not build its send set -- it could not
 * grow, or it met a state that has already requested its own stop, printed by the
 * rank that met it. */
enum { GX_WALK_EXPORT_OK = 0, GX_WALK_EXPORT_UNAVAILABLE = 1, GX_WALK_EXPORT_ALLOC_FAIL = 2,
       GX_WALK_EXPORT_RECEIVER_FAIL = 3 };
struct gx_walk_export_result {
    int status;   /* a GX_WALK_EXPORT_* value, uniform across ranks */
};

static void gx_walk_export_discover(
    const struct ghost_exchange_spec_t *spec,
    const struct gx_query_t *local_queries, int n_local_queries,
    int num_pool, unsigned int supply_mask, int search_mode,
    struct ghost_send_set *send_set,
    struct gx_walk_export_result *res,
    int allow_cold_probe = 1)
{
    if(res) memset(res, 0, sizeof(*res));
    /* The walk searches with the SAME j-side reach the accept admits with.
     * The accept uses gx_policy_scaled_h = radius(j,policy) * j_radius_scale *
     * safety_factor, so both factors are folded here; the query side already
     * carries safety (queries are built as h*safety). Were the walk to search
     * with a smaller reach than the accept admits, it would silently discover
     * fewer pairs than the caller asked for -- which is why a safety factor
     * above 1 previously had to fall back to broadcast. */
    const double walker_j_reach_scale = spec->j_radius_scale * spec->safety_factor;
    /* (a) tree availability — collective all-or-none (a rank-local skip would deadlock the
     * envelope Alltoallv below / the caller's compare Allreduce). */
    int ok_local = (All.TreeNodeIndexBase > 0 && Nodes != NULL && Nextnode != NULL) ? 1 : 0;
    int ok_all = 0;
    MPI_Allreduce(&ok_local, &ok_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!ok_all) { if(res) res->status = GX_WALK_EXPORT_UNAVAILABLE; return; }
    if(search_mode != NGB_SEARCH_ONEWAY) {source_reach_map_build_if_due();}   /* collective; rank-uniform condition */
    const double gate_t0 = MPI_Wtime();   /* this discovery's own time, from the common start the vote above gives */
    /* Cold-call probe: with no map yet and one buildable now, bound BOTH the sender walk
     * (before payload alloc/Alltoallv) and the receiver walk by the map's estimated cost.
     * Any rank exceeding probe_budget stops its walk and votes through the collective gate
     * below so every rank builds the map and retries once with allow_cold_probe=0. */
    const double probe_budget = (allow_cold_probe > 0 && search_mode != NGB_SEARCH_ONEWAY) ? source_reach_map_cold_budget() : -1.0;
    const auto probe_tp0 = std::chrono::steady_clock::now();
    auto gx_probe_elapsed = [probe_tp0]() -> double {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - probe_tp0).count();
    };
    int probe_stopped = 0;

    /* (b) SENDER: build per-peer envelope lists (export is a byproduct of the walk).
     * THREADED, following the same shape the runner uses: the topleaf map is built once
     * and READ-ONLY during the walk (shared); each thread uses its own ModeBExportSink + its own
     * per-peer send buffers; the walker's node lazy-drift is race-safe (omp
     * per-node locks + release/acquire).  Each thread's per-peer buffers are copied directly
     * into sendbuf below (no intermediate merged vector).  The routed SET is unchanged
     * (order-independent bitmap); only per-peer envelope ORDER differs (D6: FP-reorder only).
     * Persistent thread-local scratch avoids 2*nthr*NTask (~14,336 at 1024 ranks) std::vector
     * heap alloc/free churn on every corridor call (including zero-query calls). */
    int walk_alloc_ok = 1;
    const ModeBTopleafMap *map_ptr = nullptr;
    const SourceReachSplitPrep *split_prep_ptr = nullptr;
    try {
        map_ptr = &mode_b_topleaf_map_current();
        /* Gate O(NTopleaves) split prep on both an absolute floor and O(n_local_queries) scaling
         * so small-active steps never scan the global top-leaf table; reuse epoch-cached prep when
         * already built at the current tree/time/bound epoch. */
        if(search_mode != NGB_SEARCH_ONEWAY &&
           (source_reach_map_split_prep_is_cached(supply_mask, walker_j_reach_scale) ||
            (n_local_queries >= 4096 && (long long) n_local_queries * 2LL >= (long long) NTopleaves))) {
            const SourceReachSplitPrep &cached = source_reach_map_get_split_prep(supply_mask, walker_j_reach_scale);
            if(cached.valid) {split_prep_ptr = &cached;}
        }
    } catch(const std::bad_alloc &) {
        walk_alloc_ok = 0;
    }
#ifdef _OPENMP
    int nthr = omp_get_max_threads();
#else
    int nthr = 1;
#endif
    if(nthr < 1) nthr = 1;
    static std::vector<std::vector<std::vector<struct gx_export_envelope_t>>> s_tsend;
    static std::vector<ModeBExportSink> s_tsink;
    static std::vector<std::vector<int>> s_tleaves;
    static int s_tsend_ntask = 0;
    auto gx_clear_and_trim_sender_scratch = [&]() {
        size_t cap_bytes = 0;
        for(size_t th = 0; th < s_tsend.size(); th++) {
            for(size_t t = 0; t < s_tsend[th].size(); t++) {
                cap_bytes += s_tsend[th][t].capacity() * sizeof(struct gx_export_envelope_t);
                s_tsend[th][t].clear();
            }
        }
        for(size_t th = 0; th < s_tsink.size(); th++) {
            for(size_t t = 0; t < s_tsink[th].nodes_per_peer.size(); t++) {
                cap_bytes += s_tsink[th].nodes_per_peer[t].capacity() * sizeof(int);
            }
            s_tsink[th].clear_all();
            cap_bytes += s_tsink[th].touched_peers.capacity() * sizeof(int);
        }
        for(size_t th = 0; th < s_tleaves.size(); th++) {
            cap_bytes += s_tleaves[th].capacity() * sizeof(int);
            s_tleaves[th].clear();
        }
        if(cap_bytes > 64ULL * 1024ULL * 1024ULL) {
            for(size_t th = 0; th < s_tsend.size(); th++) {
                for(size_t t = 0; t < s_tsend[th].size(); t++) {
                    std::vector<struct gx_export_envelope_t>().swap(s_tsend[th][t]);
                }
            }
            for(size_t th = 0; th < s_tsink.size(); th++) {
                for(size_t t = 0; t < s_tsink[th].nodes_per_peer.size(); t++) {
                    std::vector<int>().swap(s_tsink[th].nodes_per_peer[t]);
                }
                std::vector<int>().swap(s_tsink[th].touched_peers);
            }
            for(size_t th = 0; th < s_tleaves.size(); th++) {
                std::vector<int>().swap(s_tleaves[th]);
            }
        }
    };
    if(walk_alloc_ok && ((int)s_tsend.size() != nthr || s_tsend_ntask != NTask)) {
        try {
            s_tsend.assign((size_t)nthr, std::vector<std::vector<struct gx_export_envelope_t>>((size_t)NTask));
            s_tsink.resize((size_t)nthr);
            s_tleaves.resize((size_t)nthr);
            for(int th = 0; th < nthr; th++) {s_tsink[(size_t)th].ensure_size(NTask);}
            s_tsend_ntask = NTask;
        } catch(const std::bad_alloc &) {
            s_tsend_ntask = -1;
            walk_alloc_ok = 0;
        }
    }
    auto &tsend = s_tsend;
    if(walk_alloc_ok && map_ptr && n_local_queries > 0) {
        const ModeBTopleafMap &map = *map_ptr;
        auto &tsink = s_tsink;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
        for(int qi = 0; qi < n_local_queries; qi++) {
            if(!__atomic_load_n(&walk_alloc_ok, __ATOMIC_RELAXED)) {continue;}
            if(probe_budget > 0) {
                if(__atomic_load_n(&probe_stopped, __ATOMIC_RELAXED)) {continue;}
                if((qi & 63) == 0 && gx_probe_elapsed() > probe_budget) {
                    __atomic_store_n(&probe_stopped, 1, __ATOMIC_RELAXED);
                    continue;
                }
            }
            try {
#ifdef _OPENMP
                const int tid = omp_get_thread_num();
#else
                const int tid = 0;
#endif
                ModeBExportSink &sink = tsink[(size_t)tid];
                sink.clear_all();
                if(split_prep_ptr && split_prep_ptr->valid) {
                    mode_b_walk_and_export_split(local_queries[qi].pos, local_queries[qi].h,
                                                 supply_mask, search_mode, spec->radius_policy,
                                                 map, *split_prep_ptr, s_tleaves[(size_t)tid], sink, walker_j_reach_scale);
                } else {
                    mode_b_walk_and_export(local_queries[qi].pos, local_queries[qi].h,
                                           supply_mask, search_mode, spec->radius_policy,
                                           /*cand_out=*/NULL, map, sink, walker_j_reach_scale);
                }
                for(int t : sink.sorted_touched_peers()) {
                    if(t == ThisTask) continue;
                    long nn = (long)sink.nodes_per_peer[t].size();
                    const std::vector<int> &nl = sink.nodes_per_peer[t];
                    for(long base = 0; base < nn; base += NODELISTLENGTH) {
                        struct gx_export_envelope_t e;
                        e.pos[0] = local_queries[qi].pos[0];
                        e.pos[1] = local_queries[qi].pos[1];
                        e.pos[2] = local_queries[qi].pos[2];
                        e.h = local_queries[qi].h;
                        e.n_nodes = (int)((nn - base < NODELISTLENGTH) ? (nn - base) : NODELISTLENGTH);
                        for(int k = 0; k < e.n_nodes; k++) e.nodes[k] = nl[base + k];
                        e._pad = 0;
                        tsend[(size_t)tid][(size_t)t].push_back(e);
                    }
                }
            } catch(const std::bad_alloc &) {
                __atomic_store_n(&walk_alloc_ok, 0, __ATOMIC_RELAXED);
            }
        }
    }

    /* (c) EXCHANGE: counts Alltoall + typed Alltoallv of fixed-size envelopes. */
    int *sc = (int *) calloc(NTask, sizeof(int));
    int *sd = (int *) calloc(NTask, sizeof(int));
    int *rc = (int *) calloc(NTask, sizeof(int));
    int *rd = (int *) calloc(NTask, sizeof(int));
    {
        /* Sender-scratch or index-array alloc failure is per-rank; agree collectively before the Alltoall. */
        int a_ok_local = (walk_alloc_ok && sc && sd && rc && rd) ? 1 : 0, a_ok_all = 0;
        MPI_Allreduce(&a_ok_local, &a_ok_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if(!a_ok_all) {
            gx_clear_and_trim_sender_scratch();
            free(sc); free(sd); free(rc); free(rd);
            if(res) res->status = GX_WALK_EXPORT_ALLOC_FAIL;
            return;
        }
    }
    /* Per-peer counts are bounded by this rank's query set, but the prefix sums and
     * totals are not: the typed Alltoallv below consumes int displacements, so a value
     * past INT_MAX cannot be represented and would wrap into a NEGATIVE displacement,
     * making the memcpy that fills sendbuf an out-of-bounds write before MPI is ever
     * reached.  Same failure mode, and the same collective treatment, as the Step-4
     * transport guard: detect before mutating anything, agree across ranks, and report
     * a uniform status rather than truncating. */
    long tot_s = 0, tot_r = 0;
    int env_range_ok = 1;
    for(int t = 0; t < NTask; t++) {
        long n = 0;
        for(int th = 0; th < nthr; th++) n += (long)tsend[th][t].size();
        if(n > INT_MAX) { env_range_ok = 0; n = 0; }
        sc[t] = (int)n;
    }
    MPI_Alltoall(sc, 1, MPI_INT, rc, 1, MPI_INT, MPI_COMM_WORLD);
    for(int t = 0; t < NTask; t++) {
        if(tot_s <= INT_MAX) sd[t] = (int)tot_s; else { sd[t] = 0; env_range_ok = 0; }
        if(tot_r <= INT_MAX) rd[t] = (int)tot_r; else { rd[t] = 0; env_range_ok = 0; }
        tot_s += sc[t];
        tot_r += rc[t];
    }
    if(tot_s > INT_MAX || tot_r > INT_MAX) env_range_ok = 0;
    /* Cold-probe envelope-flood abort BEFORE payload malloc and MPI_Alltoallv: on Step 0 (or any
     * unmapped symmetric call with cold probe armed), the sender walk can finish within the time
     * budget while queueing tens/hundreds of millions of unmapped false-positive envelopes. Stop
     * collectively here, build the source-reach map, and retry once with allow_cold_probe=0.
     * Encode probe_stopped=2 for volume-triggered stops so source_reach_map never treats the
     * truncated duration as an uncensored off-rate. */
    const long long envelope_count = (long long) tot_s + tot_r;
    const long long envelope_size = sizeof(struct gx_export_envelope_t);
    const long long env_bytes = env_range_ok ? envelope_count * envelope_size : 0;
    const bool can_retry_with_srm = (allow_cold_probe > 0) && search_mode != NGB_SEARCH_ONEWAY && source_reach_map_can_build_now();
    if(!probe_stopped) {
        const long long query_floor = (n_local_queries > 65536LL) ? (long long) n_local_queries : 65536LL;
        const bool high_fanout = envelope_count > 4LL * query_floor;
        if(can_retry_with_srm && !env_range_ok) {
            probe_stopped = 2;
        } else if(can_retry_with_srm && probe_budget >= 0.0 &&
                  (env_bytes > (1024LL << 20) || (env_bytes > (256LL << 20) && high_fanout))) {
            /* Cap speculative envelope floods while the cold probe is armed (budget == 0.0 on
             * Step 0 keeps the volume guard armed while the time probe stays off). */
            probe_stopped = 2;
        }
    }
    {
        /* The headroom probe is collective, including ranks with no local envelopes. */
        const long long alloc_bytes = env_range_ok ? (env_bytes + ((tot_s == 0) + (tot_r == 0)) * envelope_size) : 0;
        const long long headroom_bytes = (search_mode != NGB_SEARCH_ONEWAY) ? (2LL * alloc_bytes) : alloc_bytes;
        long long node_headroom_bytes = headroom_bytes;
        if(GizmoNodeComm != MPI_COMM_NULL) {
            MPI_Allreduce(&headroom_bytes, &node_headroom_bytes, 1, MPI_LONG_LONG, MPI_SUM, GizmoNodeComm);
        }
        int range_probe_loc[4] = {env_range_ok, probe_stopped ? 0 : 1, can_retry_with_srm, node_headroom_bytes <= (256LL << 20)};
        int range_probe_all[4] = {};
        MPI_Allreduce(range_probe_loc, range_probe_all, 4, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if(range_probe_all[0] && range_probe_all[1] && !range_probe_all[3]) {
            if(!gizmo_node_headroom_admits(headroom_bytes)) {
                if(range_probe_all[2]) {
                    probe_stopped = 2;
                } else {
                    gx_clear_and_trim_sender_scratch();
                    free(sc); free(sd); free(rc); free(rd);
                    if(res) res->status = GX_WALK_EXPORT_ALLOC_FAIL;
                    return;
                }
            }
        }
        if(range_probe_all[1] == 0 || probe_stopped == 2) {
            /* A cold-probe limit or the headroom check triggered an SRM retry.
             * Abort collectively BEFORE payload allocation and MPI_Alltoallv, publish
             * the stopped-probe vote through the existing source-reach gate, build the map now,
             * and retry once with allow_cold_probe=0. */
            gx_clear_and_trim_sender_scratch();
            free(sc); free(sd); free(rc); free(rd);
            long long gate_vote[1 + SOURCE_REACH_GATE_NVOTE], gate_all[1 + SOURCE_REACH_GATE_NVOTE];
            gate_vote[0] = 0;
            source_reach_map_gate_fill(gate_vote + 1, MPI_Wtime() - gate_t0, probe_stopped, (long long) n_local_queries);
            MPI_Allreduce(gate_vote, gate_all, 1 + SOURCE_REACH_GATE_NVOTE, MPI_LONG_LONG, MPI_MIN, MPI_COMM_WORLD);
            source_reach_map_gate_apply(gate_all + 1, search_mode != NGB_SEARCH_ONEWAY);
            source_reach_map_build_if_due();
            gx_walk_export_discover(spec, local_queries, n_local_queries, num_pool, supply_mask, search_mode, send_set, res, /*allow_cold_probe=*/0);
            return;
        }
        if(!range_probe_all[0]) {
            if(ThisTask == 0) {
                printf("ERROR: walk-export envelope counts exceed int MPI transport range (caller=%s)\n",
                       spec->caller_name ? spec->caller_name : "?");
                fflush(stdout);
            }
            gx_clear_and_trim_sender_scratch();
            free(sc); free(sd); free(rc); free(rd);
            if(res) res->status = GX_WALK_EXPORT_UNAVAILABLE;
            return;
        }
    }
    struct gx_export_envelope_t *sendbuf = (struct gx_export_envelope_t *) malloc((size_t)(tot_s > 0 ? tot_s : 1) * sizeof(struct gx_export_envelope_t));
    struct gx_export_envelope_t *recv    = (struct gx_export_envelope_t *) malloc((size_t)(tot_r > 0 ? tot_r : 1) * sizeof(struct gx_export_envelope_t));
    /* buffer alloc — collective before the Alltoallv (a NULL recv would fault the collective). */
    int buf_ok_local = (sendbuf && recv) ? 1 : 0, buf_ok_all = 0;
    MPI_Allreduce(&buf_ok_local, &buf_ok_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!buf_ok_all) { gx_clear_and_trim_sender_scratch(); free(sendbuf); free(recv); free(sc); free(sd); free(rc); free(rd);
                      if(res) res->status = GX_WALK_EXPORT_ALLOC_FAIL; return; }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if(tot_s > 4096)
#endif
    for(int t = 0; t < NTask; t++) {
        if(sc[t] <= 0) continue;
        size_t pos = (size_t)sd[t];
        for(int th = 0; th < nthr; th++) {
            const size_t cnt = tsend[th][t].size();
            if(cnt > 0) {
                memcpy(sendbuf + pos, tsend[th][t].data(), cnt * sizeof(struct gx_export_envelope_t));
                pos += cnt;
            }
        }
    }
    gx_clear_and_trim_sender_scratch();
    gizmo_mpi_alltoallv_p2p(sendbuf, sc, sd, recv, rc, rd,
                            sizeof(struct gx_export_envelope_t), MPI_COMM_WORLD);
    free(sendbuf); free(sc); free(sd);

    /* (d) RECEIVER: bounded resume-walk from the exported NodeList -> SSOT accept -> send set.
     * Two interchangeable backends feed the same send set, which keeps each (peer, slot)
     * once and reads out in send order, so which one ran is not observable downstream.
     *
     * The device traversal is tried first and answers whenever the tree mirror
     * is current.  It declines rank-locally otherwise, and this window holds no
     * collectives, so a rank that declines simply does the work itself and no
     * other rank needs to agree.  Declining is for an unusable device tree state
     * or an allocation failure -- never for a disagreement, which would be a bug
     * to fix rather than to route around.  A decline happens before the device has
     * emitted anything; a failure after it has emitted is not a decline, because the
     * host walk cannot run over a half-filled set, so it fails this rank instead. */
    int receiver_ok = (gx_send_set_begin(send_set, g_glt_cache.mark, num_pool,
                                         g_glt_cache.j_to_pool, g_glt_cache.NumPart_when_built) == 0);
    int receiver_done_on_device = 0;
    const bool device_receiver_allowed = (search_mode == NGB_SEARCH_ONEWAY);
    if(receiver_ok && tot_r > 0 && device_receiver_allowed) {
        std::vector<int> envelope_peer;
        int ep_ok = 1;
        try {
            envelope_peer.assign((size_t)tot_r, -1);
        } catch(const std::bad_alloc &) {
            ep_ok = 0;   /* decline device walk cleanly before emission; host walk answers */
        }
        if(ep_ok) {
            for(int t = 0; t < NTask; t++) {
                for(int r = 0; r < rc[t]; r++) {envelope_peer[(size_t)rd[t] + r] = t;}
            }
            const int device_outcome =
                gx_device_receiver_walk(recv, tot_r, envelope_peer.data(),
                                        supply_mask, search_mode,
                                        spec->radius_policy, spec->j_radius_scale, spec->safety_factor,
                                        g_glt_cache.j_to_pool, g_glt_cache.NumPart_when_built,
                                        num_pool, send_set);
            if(device_outcome == GX_RECEIVER_COMPLETED) {
                receiver_done_on_device = 1;
            } else if(device_outcome != GX_RECEIVER_DECLINED || !gx_send_set_can_decline(send_set)) {
                receiver_ok = 0;
            }
        }
    }
    /* Host backend.  THREADED: the WALK (dominant cost) runs per received envelope, appending
     * into each thread's flat candidate buffer and recording a (tid, off, len) span per envelope.
     * Row pointers into those thread buffers are formed after the OpenMP barrier, once
     * buffer growth has finished, in ascending peer order; the shared accept then drifts and
     * accepts candidates (threaded) and emits serially. */
    if(receiver_ok && !receiver_done_on_device) {
        if(tot_r >= 4096 && gizmo_particle_storage_is_device_resident() != 0 && gizmo_gpu_memory_is_host_coherent() != 0) {
            host_walk_shadow_ensure_built();
        }
        struct gx_cand_span { int tid; size_t off; int len; };
        std::vector<std::vector<int>> tcands;
        std::vector<struct gx_cand_span> cand_spans;
        try {
            tcands.resize((size_t)nthr);
            cand_spans.resize((size_t)(tot_r > 0 ? tot_r : 0));
        } catch(const std::bad_alloc &) {
            receiver_ok = 0;
        }
        int walk_oom = 0;
        if(receiver_ok) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
        for(long k = 0; k < tot_r; k++) {
            if(__atomic_load_n(&walk_oom, __ATOMIC_RELAXED)) {continue;}
            if(probe_budget > 0) {
                if(__atomic_load_n(&probe_stopped, __ATOMIC_RELAXED)) {continue;}
                if((k & 63) == 0 && gx_probe_elapsed() > probe_budget) {__atomic_store_n(&probe_stopped, 1, __ATOMIC_RELAXED); continue;}
            }
#ifdef _OPENMP
            const int tid = omp_get_thread_num();
#else
            const int tid = 0;
#endif
            const struct gx_export_envelope_t *e = &recv[k];
            std::vector<int> &buf = tcands[(size_t)tid];
            const size_t off = buf.size();
            try {
                mode_b_walk_from_start_nodes(e->pos, e->h, supply_mask, search_mode,
                                             spec->radius_policy, e->nodes, e->n_nodes,
                                             buf, walker_j_reach_scale);
            } catch(const std::bad_alloc &) {
                __atomic_store_n(&walk_oom, 1, __ATOMIC_RELAXED);
                continue;
            }
            const size_t nfound = buf.size() - off;
            if(nfound > (size_t)INT_MAX) {
                __atomic_store_n(&walk_oom, 1, __ATOMIC_RELAXED);
                continue;
            }
            cand_spans[(size_t)k] = {tid, off, (int)nfound};
        }
        }
        /* One row per envelope that found candidates, pointing into its thread's flat candidate
         * buffer, in ascending peer order.  The shared accept drifts the distinct candidates
         * of every row together, then accepts at current positions. */
        if(probe_stopped || walk_oom) {receiver_ok = 0;}   /* abandoned below; the vote tells every rank to redo/abort */
        std::vector<struct gx_candidate_row> rows;
        if(receiver_ok) try {
            std::vector<size_t> peer_row_off((size_t)NTask + 1, 0);
            if(tot_r >= 4096) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4)
#endif
                for(int t = 0; t < NTask; t++) {
                    if(t == ThisTask || rc[t] <= 0) continue;
                    size_t cnt = 0;
                    const long base = (long)rd[t];
                    for(int r = 0; r < rc[t]; r++) {
                        if(cand_spans[(size_t)(base + r)].len > 0) cnt++;
                    }
                    peer_row_off[(size_t)t + 1] = cnt;
                }
                for(int t = 0; t < NTask; t++) {peer_row_off[(size_t)t + 1] += peer_row_off[(size_t)t];}
                rows.resize(peer_row_off[(size_t)NTask]);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4)
#endif
                for(int t = 0; t < NTask; t++) {
                    if(t == ThisTask || rc[t] <= 0) continue;
                    size_t out = peer_row_off[(size_t)t];
                    const long base = (long)rd[t];
                    for(int r = 0; r < rc[t]; r++) {
                        const long k = base + r;
                        const struct gx_cand_span &sp = cand_spans[(size_t)k];
                        if(sp.len <= 0) continue;
                        rows[out++] = {&recv[k], t, tcands[(size_t)sp.tid].data() + sp.off, sp.len};
                    }
                }
            } else {
                for(int t = 0; t < NTask; t++) {
                    if(t == ThisTask) continue;
                    for(int r = 0; r < rc[t]; r++) {
                        const long k = (long)rd[t] + r;
                        const struct gx_cand_span &sp = cand_spans[(size_t)k];
                        if(sp.len <= 0) continue;
                        struct gx_candidate_row row = {&recv[k], t, tcands[(size_t)sp.tid].data() + sp.off, sp.len};
                        rows.push_back(row);
                    }
                }
            }
        } catch(const std::bad_alloc &) {receiver_ok = 0;}
        if(receiver_ok) {
            if(gx_send_set_accept_rows(send_set, rows.data(), (long)rows.size(), search_mode,
                                       spec->radius_policy, spec->j_radius_scale, spec->safety_factor) != 0) {receiver_ok = 0;}
        }
    }
    free(recv); free(rc); free(rd);
    if(receiver_ok) {
        gx_send_set_finish_peer(send_set);
        /* Every peer is finished, so every mark must be cleared again; one left set
         * would silently drop that slot for some peer on a later call. */
        if(send_set->marks_outstanding != 0) {
            printf("ERROR: ghost send set on task %d finished with %ld marks still set\n",
                   ThisTask, send_set->marks_outstanding);
            fflush(stdout);
            gizmo_request_controlled_stop(7735, "ghost_exchange: send set finished with its marker not clear",
                                          __FILE__, __LINE__, __FUNCTION__);
            receiver_ok = 0;
        }
    }
    if(!receiver_ok) {gx_send_set_abandon(send_set);}

    /* The send set grows as it is filled, so whether it could be built is known only
     * now.  Agree it here, where every rank arrives whichever backend it used, before
     * the count and payload exchanges that follow. */
    /* the same vote carries the source-reach map gate's timings (its decision is taken from the result, on every rank) */
    long long gate_vote[1 + SOURCE_REACH_GATE_NVOTE], gate_all[1 + SOURCE_REACH_GATE_NVOTE];
    gate_vote[0] = (long long) receiver_ok;
    source_reach_map_gate_fill(gate_vote + 1, MPI_Wtime() - gate_t0, probe_stopped, (long long) n_local_queries);
    int receiver_ok_all = 0;
    MPI_Allreduce(gate_vote, gate_all, 1 + SOURCE_REACH_GATE_NVOTE, MPI_LONG_LONG, MPI_MIN, MPI_COMM_WORLD);
    receiver_ok_all = (int) gate_all[0];
    source_reach_map_gate_apply(gate_all + 1, search_mode != NGB_SEARCH_ONEWAY);
    if(gate_all[1 + SOURCE_REACH_GATE_STOPPED] < 0) {
        /* some rank stopped its cold walk (only possible while g_wanted==0 && g_E_nogain<0):
           every rank drops its partial send set, the map is built now, and the discovery is
           redone once (the probe is off on the retry: g_valid is now 1, or build_failed cleared g_tree_ti) */
        if(receiver_ok) {gx_send_set_abandon(send_set);}
        source_reach_map_build_if_due();
        gx_walk_export_discover(spec, local_queries, n_local_queries, num_pool, supply_mask, search_mode, send_set, res, /*allow_cold_probe=*/0);
        return;
    }
    if(!receiver_ok_all) {
        if(receiver_ok) {gx_send_set_abandon(send_set);}
        if(res) res->status = GX_WALK_EXPORT_RECEIVER_FAIL;
        return;
    }
    if(res) res->status = GX_WALK_EXPORT_OK;
}

/* Non-finite test that survives fast-math (isnan/isfinite may fold to false under
 * -ffinite-math-only): exponent all-ones => Inf or NaN. A non-finite query position
 * or radius makes every distance test "match" and would import the whole domain, so
 * the request-driven build below fails closed on it. */
static inline int gx_query_nonfinite(double v) {
    unsigned long long b; memcpy(&b, &v, sizeof(b));
    return (((b >> 52) & 0x7ffULL) == 0x7ffULL);
}

static ghost_exchange_result ghost_exchange_request_driven_impl(const struct ghost_exchange_spec_t *spec,
                                                                const struct ghost_compact_record *import_rec)
{
    if(NTask <= 1) return GHOST_EXCHANGE_COMPLETED;
    const double safety_factor = spec->safety_factor;
    const unsigned int request_mask = spec->request_type_mask;
    const unsigned int supply_mask  = spec->supply_type_mask;
    const int  search_mode = spec->search_mode;
    double t_ghost_start = my_second();
    NumPart_before_ghost = NumPart;
    N_gas_before_ghost = N_gas;
    NumGhostParticles = 0;
    g_ghost_pool_current_ti = -1;   /* see the tile impl's note */

    static int gx_call_seq_rd = 0;
    gx_call_seq_rd++;
    int this_call = gx_call_seq_rd;

    /* === Step 1: build local query list === */
    /* Two paths into the wire-format queries:
     *   (a) Caller-explicit (mech_fb migration): spec->n_queries >= 0 — caller
     *       supplied the source list (positions+h). We just copy into
     *       gx_query_t with safety_factor applied. No request_type_mask
     *       filtering — caller did that already in their isactive scan.
     *   (b) Legacy back-compat: spec->n_queries < 0 — scan ActiveParticleList,
     *       filter by spec->request_type_mask, build queries from
     *       P[i].Pos/KernelRadius. Used by ghost_exchange / ghost_exchange_hydro
     *       / ghost_exchange_hydro_oneway wrappers. */
    int n_local_queries = 0;
    struct gx_query_t *local_queries = NULL;
    int q_bad = -1;   /* first query index with a non-finite pos/h; -1 = all finite */
    if(spec->n_queries >= 0) {
        n_local_queries = spec->n_queries;
        local_queries = (struct gx_query_t *)
            malloc((size_t)(n_local_queries > 0 ? n_local_queries : 1) * sizeof(struct gx_query_t));
        if(!local_queries) {
            n_local_queries = 0;
            gizmo_request_controlled_stop(7709, "ghost_exchange (request-driven): local_queries allocation failed",
                                          __FILE__, __LINE__, __FUNCTION__);
        } else {
            for(int q = 0; q < n_local_queries; q++) {
                local_queries[q].pos[0] = spec->query_pos[q][0];
                local_queries[q].pos[1] = spec->query_pos[q][1];
                local_queries[q].pos[2] = spec->query_pos[q][2];
                local_queries[q].h    = spec->query_h[q] * safety_factor;
                local_queries[q].type = -1;   /* unspecified for caller-explicit */
                local_queries[q]._pad = 0;
                if(q_bad < 0 &&
                   (gx_query_nonfinite(local_queries[q].pos[0]) || gx_query_nonfinite(local_queries[q].pos[1]) ||
                    gx_query_nonfinite(local_queries[q].pos[2]) || gx_query_nonfinite(local_queries[q].h))) q_bad = q;
            }
        }
    } else {
        int gpu_q_ok = 0;
        if(ActiveParticleList.size() <= (size_t)INT_MAX) {
            std::vector<struct GxTopFilterNode> top_filter;
            int n_top_filter = 0;
            double srm_root_half = 0.0;
            if(gizmo_particle_storage_is_device_resident() != 0 && ActiveParticleList.size() >= 4096u) {
                const double filter_j_scale = spec->j_radius_scale * safety_factor;
                const int nf = mode_b_build_remote_top_filter(search_mode, supply_mask, filter_j_scale, top_filter, &srm_root_half);
                if(nf > 0) {n_top_filter = nf;}
            }
            gpu_q_ok = gizmo_gpu_build_queries_from_active(
                ActiveParticleList.data(), (int)ActiveParticleList.size(),
                request_mask, safety_factor,
                &local_queries, &n_local_queries, &q_bad,
                (n_top_filter > 0) ? top_filter.data() : NULL, n_top_filter,
                (n_top_filter > 0) ? srm_root_half : 0.0);
        }
        if(!gpu_q_ok) {
            int shadow_n = 0;
            const HostWalkShadowParticle *shadow = host_walk_shadow_ptr(&shadow_n);
            auto requests = [&](long kk) {
                const int i = ActiveParticleList[kk];
                if(i < 0 || i >= NumPart) {return false;}
                const HostWalkShadowParticle *sh = host_walk_shadow_mode_b_leaf(shadow, shadow_n, i);
                if(sh) {return sh->Mass > 0 && ghost_type_passes((int)sh->Type, request_mask);}
                return P[i].Mass > 0 && ghost_type_passes((int)P[i].Type, request_mask);
            };
            GizmoOrderedSelection selection;
            n_local_queries = (int) selection.count((long) ActiveParticleList.size(), HOST_THREAD_BOOKKEEPING, requests);
            local_queries = (struct gx_query_t *)
                malloc((size_t)(n_local_queries > 0 ? n_local_queries : 1) * sizeof(struct gx_query_t));
            if(!local_queries) {
                n_local_queries = 0;
                q_bad = -1;
                gizmo_request_controlled_stop(7709, "ghost_exchange (request-driven): local_queries allocation failed",
                                              __FILE__, __LINE__, __FUNCTION__);
            } else {
                q_bad = (int) selection.fill(requests, [&](long kk, long q) {
                    const int i = ActiveParticleList[kk];
                    const HostWalkShadowParticle *sh = host_walk_shadow_mode_b_leaf(shadow, shadow_n, i);
                    if(sh) {
                        local_queries[q].pos[0] = sh->Pos[0];
                        local_queries[q].pos[1] = sh->Pos[1];
                        local_queries[q].pos[2] = sh->Pos[2];
                        local_queries[q].h      = sh->KernelRadius * safety_factor;
                        local_queries[q].type   = (int)sh->Type;
                    } else {
                        local_queries[q].pos[0] = P[i].Pos[0];
                        local_queries[q].pos[1] = P[i].Pos[1];
                        local_queries[q].pos[2] = P[i].Pos[2];
                        double h = (double)P[i].KernelRadius;
                        local_queries[q].h    = h * safety_factor;
                        local_queries[q].type = (int)P[i].Type;
                    }
                    local_queries[q]._pad = 0;
                    return gx_query_nonfinite(local_queries[q].pos[0]) || gx_query_nonfinite(local_queries[q].pos[1]) ||
                           gx_query_nonfinite(local_queries[q].pos[2]) || gx_query_nonfinite(local_queries[q].h);
                });
            }
        }
    }

    /* Fail-closed: a non-finite query position or radius makes every distance test
     * "match" and would import the entire domain (a corrupt query must never turn
     * into "ship everything"). Stop loudly instead; drains collectively at the poll. */
    if(q_bad >= 0) {
        printf("ERROR: non-finite request-driven query on task %d (caller=%s q=%d pos=(%g,%g,%g) h=%g)\n",
               ThisTask, (spec->caller_name ? spec->caller_name : "?"), q_bad,
               local_queries[q_bad].pos[0], local_queries[q_bad].pos[1], local_queries[q_bad].pos[2], local_queries[q_bad].h);
        gizmo_request_controlled_stop(7708, "ghost_exchange (request-driven): non-finite query position or radius", __FILE__, __LINE__, __FUNCTION__);
    }
    gizmo_exit_bad_stop_if_requested("ghost_exchange:query_finite");

        /* === Step 3: per-rank, walk local BVH against each remote rank's queries ===
     *
     * Build a host-side SFC tile + BVH index over the supply-mask-filtered pool.
     * For each remote query, walk the BVH (O(log N + matches) per query, vs the
     * O(N) brute-force scan that had been a tiny-N proof-of-concept). Per-particle
     * acceptance at leaves uses the EXACT predicate (ONEWAY: r²<h_q²; SYMMETRIC:
     * r²<max(h_q,h_j)²) — same predicate the kernel applies later. */

    /* SHARED-TREE build: build over GHOST_TYPE_ALL (all types with mass>0), not
     * just the caller's supply_mask. The walker's per-type hmax filter +
     * per-particle leaf Type-vs-supply_mask check delivers the same imports
     * as the old per-supply-mask build.
     *
     * Bucket 3 (SIDX overlay): the local tree (tiles, pool, bvh,
     * compact_xyzh, pool_types) is cached across calls within a step.
     * Membership is keyed on the supply-identity epoch, which every event that
     * changes who is in the pool already bumps, so within a step the pool is
     * stable and 2nd..Nth calls skip this whole stanza. */

    int *h_pool = NULL;
    int num_pool = 0;
    int from_cache = 0;
    /* All particle types are eligible as ghost sources. */
    unsigned int desired_pool_mask = GHOST_TYPE_ALL;
    /* Mask is compared for EXACT equality, not coverage. Reuse across a narrowed
     * mask is unproven here — a narrower request would also make in-place Type
     * changes membership-relevant, which the epoch does not track — so anything
     * other than the all-types pool falls through to a full rebuild. */
    const int mask_reusable = (desired_pool_mask == GHOST_TYPE_ALL);
    const int identity_valid = (g_glt_cache.valid
                       && g_glt_cache.pool && g_glt_cache.j_to_pool && g_glt_cache.mark
                       && mask_reusable
                       && g_glt_cache.eligible_type_mask_when_built == desired_pool_mask
                       && g_glt_cache.NumPart_when_built == NumPart
                       && g_glt_cache.identity_epoch_when_built == g_supply_identity_epoch);
    int cache_match = identity_valid;

    if(cache_match) {
        h_pool         = g_glt_cache.pool;
        num_pool       = g_glt_cache.num_pool;
        from_cache = 1;
        g_glt_cache_hits++;
    } else {
        /* RANK-LOCAL BRANCH — NO MPI CALLS IN HERE.  cache_match keys on rank-local
         * NumPart, so ranks enter this independently; any collective placed here
         * deadlocks as soon as one rank rebuilds and another does not. */
        g_glt_cache_misses++;
        /* Call-local on purpose: a file-static would latch across calls, and every
         * later rebuild would then skip fill+install while still publishing the
         * pool pointers below -- a NULL walk. */
        int cache_alloc_failed = 0;
        /* Free any stale entry before rebuild (cache key changed). */
        if(g_glt_cache.valid) glt_cache_free();

        /* Reverse map j -> pool_pos (-1 if j is not in this build's pool). */
        size_t sz_jtop = (size_t)(NumPart > 0 ? NumPart : 1) * sizeof(int);
        int   *c_jtop  = (int *) malloc(sz_jtop);
        /* Where P[] lives in discrete device memory, the pool and the map are selected there: the host
         * selection reads Type and Mass of every particle record across the host-device link, twice,
         * and runs on every step whose decomposition changed the supply identity -- the large steps.
         * Same pool, same order, same map (gizmo_gpu_build_supply_pool); a decline builds on the host. */
        int   *c_pool  = NULL;
        int tmp_num_pool = (c_jtop && NumPart > 0)
            ? gizmo_gpu_build_supply_pool(NumPart, (int)desired_pool_mask, &c_pool, c_jtop) : -1;
        const int pool_built_on_device = (tmp_num_pool >= 0);
        /* Host route: the mymalloc selection, copied into malloc-backed cache buffers so it can
         * outlive this function frame without violating mymalloc LIFO ordering. Skip when c_jtop
         * already failed to allocate so we route cleanly to the all-rank stop poll below. */
        int *tmp_pool = NULL;
        if(!pool_built_on_device && c_jtop) {
            tmp_num_pool = build_sfc_supply_pool(P, NumPart, (int)desired_pool_mask, &tmp_pool);
            c_pool = (int *) malloc((size_t)(tmp_num_pool > 0 ? tmp_num_pool : 1) * sizeof(int));
        }
        /* The send set's dedup marker, one byte per pool slot.  Zeroed here, once per
         * pool, and kept zero between calls by the send set itself. */
        unsigned char *c_mark = (unsigned char *) calloc((size_t)(tmp_num_pool > 0 ? tmp_num_pool : 1), 1);
        /* An allocation failure here would otherwise be a segfault: the buffers are
         * written unconditionally just below, and this producer is now the only
         * supplier, so there is nothing to fall back to.  The request is RANK-LOCAL
         * on purpose -- this branch is entered per-rank (cache_match keys on
         * rank-local NumPart), so a collective here would deadlock whenever ranks
         * disagree about rebuilding.  The matching drain runs just past the branch,
         * where every rank converges and before anything reads the pool. */
        if(!c_pool || !c_jtop || !c_mark) {
            printf("ERROR: supply-cache allocation failed on task %d (num_pool=%d NumPart=%d)\n",
                   ThisTask, tmp_num_pool, NumPart);
            fflush(stdout);
            free(c_pool); free(c_jtop); free(c_mark);
            c_pool = NULL; c_jtop = NULL; c_mark = NULL;
            if(tmp_pool) myfree(tmp_pool);
            gizmo_request_controlled_stop(7724, "ghost_exchange: supply-cache allocation failed",
                                          __FILE__, __LINE__, __FUNCTION__);
            cache_alloc_failed = 1;
        }
        if(!cache_alloc_failed) {
        if(!pool_built_on_device) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NumPart))
#endif
        for(int j = 0; j < NumPart; j++) c_jtop[j] = -1;
        if(tmp_num_pool > 0) memcpy(c_pool, tmp_pool, (size_t)tmp_num_pool * sizeof(int));
        /* The pool lists distinct particles, so each slot of the map is written by at most one entry. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, tmp_num_pool))
#endif
        for(int p = 0; p < tmp_num_pool; p++) {
            int j = tmp_pool[p];
            if(j >= 0 && j < NumPart) c_jtop[j] = p;
        }

        /* Free the mymalloc temp. */
        if(tmp_pool) myfree(tmp_pool);
        }

        g_glt_cache.pool = c_pool;
        g_glt_cache.j_to_pool = c_jtop;
        g_glt_cache.mark = c_mark;
        g_glt_cache.num_pool = tmp_num_pool;
        g_glt_cache.NumPart_when_built = NumPart;
        g_glt_cache.identity_epoch_when_built = g_supply_identity_epoch;
        g_glt_cache.eligible_type_mask_when_built = desired_pool_mask;
        g_glt_cache.valid = 1;
        }   /* end fill+install (skipped when the cache allocation failed) */

        h_pool = c_pool; num_pool = tmp_num_pool;
    }
    /* Both branches converge here, so this poll is reached by every rank: it drains a
     * rank-local supply-cache allocation failure into an all-rank controlled stop
     * BEFORE anything below dereferences the pool. */
    gizmo_exit_bad_stop_if_requested("ghost_exchange:supply_cache_alloc");


    /* The routed walk-export producer (sender export + bounded receiver walk,
     * collective-safe) fills the send set, reading the same g_glt_cache snapshot as
     * the rest of this call.  Membership comes from the SSOT accept
     * (gx_pair_accept_wrap_and_test), so the only way the set can differ from a full
     * walk is routing COVERAGE, which the per-type node band establishes for every
     * radius policy.
     *
     * It is the only producer.  If it could not build the set there is no substrate
     * left that is known to be correct: the walks that once served as fallbacks read
     * cached geometry which has been measured producing wrong densities where that
     * geometry went stale, so reviving one would trade a visible failure for a silent
     * one.  Stop instead.  The producer status is rank-uniform, so all ranks stop
     * together.  The dominant failure mode is allocation under memory pressure; the
     * recovery that fits it is a retry at reduced import padding inside this
     * producer, which does not exist yet -- until it does, the honest outcome is this
     * stop. */
    struct ghost_send_set *send_set = &g_send_set;
    struct gx_walk_export_result walk_export_res;
    gx_walk_export_discover(spec, local_queries, n_local_queries,
                            num_pool, supply_mask, search_mode,
                            send_set, &walk_export_res);
    if(walk_export_res.status != GX_WALK_EXPORT_OK) {
        if(ThisTask == 0) {
            printf("[ghost_exchange call=%d caller=%s: walk-export producer status %d, no send set built]\n",
                   this_call, (spec->caller_name ? spec->caller_name : "?"), walk_export_res.status);
            fflush(stdout);
        }
        gizmo_request_controlled_stop(7723,
            "ghost_exchange: walk-export producer unavailable and no correctness-proven fallback exists",
            __FILE__, __LINE__, __FUNCTION__);
        gizmo_exit_bad_stop_if_requested("ghost_exchange:walk_export_unavailable");
    }

    /* === Step 4: per-peer counts === */
    int *send_count = (int *) mymalloc("gx_rd_sc", NTask * sizeof(int));
    int *recv_count = (int *) mymalloc("gx_rd_rc", NTask * sizeof(int));
    int *send_disp  = (int *) mymalloc("gx_rd_sd", NTask * sizeof(int));
    int *recv_disp  = (int *) mymalloc("gx_rd_rd", NTask * sizeof(int));
    for(int t = 0; t < NTask; t++) { send_count[t] = send_set->count[t]; recv_count[t] = 0; }
    MPI_Alltoall(send_count, 1, MPI_INT, recv_count, 1, MPI_INT, MPI_COMM_WORLD);
    /* CHECKED int64 totals + prefix displacements (same rationale as the tile
     * impl). Request-driven is the last-resort Mode-A discovery — there is NO
     * further fallback — so both a representation overflow and a particle-slot
     * overflow fail HONESTLY via the collective controlled-stop poll, never a
     * silent int wrap or OOB append. */
    long long total_send_ll = 0, total_recv_ll = 0;
    int count_range_ok = 1;
    {
        long long sdisp = 0, rdisp = 0;
        for(int t = 0; t < NTask; t++) {
            if(sdisp <= INT_MAX) send_disp[t] = (int)sdisp; else { send_disp[t] = 0; count_range_ok = 0; }
            if(rdisp <= INT_MAX) recv_disp[t] = (int)rdisp; else { recv_disp[t] = 0; count_range_ok = 0; }
            sdisp += send_count[t];
            rdisp += recv_count[t];
        }
        total_send_ll = sdisp; total_recv_ll = rdisp;
        if(total_send_ll > INT_MAX || total_recv_ll > INT_MAX) count_range_ok = 0;
    }
    int total_send = count_range_ok ? (int)total_send_ll : 0;
    int total_recv = count_range_ok ? (int)total_recv_ll : 0;

    /* Ghosts cannot be refused: this is the last-resort Mode-A discovery and there is nothing
     * further to fall back to, so an import that does not fit the current capacity raises it.
     * The capacity is the size of one memory block, and growing it is legal here with the gravity
     * tree standing and no ghost yet written -- that is what makes it movable mid-step. The need is
     * EXACT, since request-driven discovery already counted it, so nothing is added on top: a
     * capacity only ever rises, and a margin would raise the run's footprint permanently on the
     * strength of one crowded step. Whether the memory exists is the allocator's answer rather than
     * a prediction of it; on failure the resize requests a controlled stop and leaves every array at
     * a capacity the advertised one is backed by. Purely local -- no communication, and nothing on
     * the common path but one comparison. Runs BEFORE the pack so the capacity is settled before
     * anything is written at &P[NumPart]; the guard below still decides whether the append happens. */
    {
        const long long required = (long long) NumPart + total_recv_ll;
        if(count_range_ok && required > (long long) All.MaxPart && required <= (long long) INT_MAX) {
            (void) resize_particle_storage((int) required);
        }
    }

    /* Check space (mirrors legacy guard).  Request-driven is the last-resort
     * Mode-A discovery — there is NO further fallback — so a count/displacement
     * overflow of the int MPI transport range, or ghosts that would not fit
     * P[]/CellP[], fail HONESTLY via the collective controlled-stop poll below.
     * This stays the ONE predicate that decides whether the append may happen: if
     * the growth above was refused or failed, it is this guard that stops the run. */
    if(send_set->used != total_send_ll) {
        /* Step 5 hands the send set's slots over as the send list, one per send
         * position; a different length would pack past it or leave positions unset. */
        printf("ERROR: request-driven ghost exchange on task %d: the send set holds %ld slots but the per-peer "
               "counts send %lld.\n", ThisTask, send_set->used, total_send_ll);
        gizmo_request_controlled_stop(7736, "ghost_exchange (request-driven): send set length disagrees with its counts",
                                      __FILE__, __LINE__, __FUNCTION__);
    } else if(!count_range_ok) {
        printf("ERROR: request-driven ghost exchange counts exceed int MPI transport range on task %d.\n", ThisTask);
        gizmo_request_controlled_stop(7703, "ghost_exchange (request-driven): ghost count/displacement exceeds int MPI transport range", __FILE__, __LINE__, __FUNCTION__);
    } else if(!ghost_particle_slots_fit((long long)NumPart + total_recv_ll)) {
        printf("ERROR: request-driven ghost exchange needs %d ghosts on task %d, only %d free.\n",
               total_recv, ThisTask, All.MaxPart - NumPart);
        gizmo_request_controlled_stop(7702, "ghost_exchange (request-driven): ghost append would exceed the particle capacity and the capacity could not be raised to hold it (add ranks/nodes, or reduce ghost-import demand)", __FILE__, __LINE__, __FUNCTION__);
    }
    /* Per-rank capacity check above is asymmetric; drain it at this all-rank poll
     * BEFORE Step 5, so no rank appends ghosts past MaxPart (OOB) or desyncs the
     * collective pack/exchange. Every rank reaches this unconditionally. */
    gizmo_exit_bad_stop_if_requested("ghost_exchange:capacity_rd");

    /* === Step 5: work out which local particle fills each send position ===
     * The send set already lists each peer's pool slots in send order -- destination
     * rank ascending, then pool index ascending -- in one contiguous run per peer,
     * starting where send_disp[t] says, so mapping it through the pool in place IS
     * the send list.  It is trimmed to its length first: it outlives this call as
     * the refresh provenance, and growth by doubling can leave it up to twice that. */
    int *send_home_idx = send_set->slots;
    if(send_set->capacity > (long)total_send) {
        int *fitted = (int *) realloc(send_home_idx, (size_t)(total_send > 0 ? total_send : 1) * sizeof(int));
        if(fitted) {send_home_idx = fitted;}
    }
    send_set->slots = NULL;
    send_set->capacity = send_set->used = 0;
    const integertime ti_now_cert = All.Ti_Current;
    int any_behind = 0;
    const bool skip_ti_cert = (gizmo_full_drift_ti() == ti_now_cert);
    const bool try_gpu_ti_cert = (!skip_ti_cert
        && gizmo_particle_storage_is_device_resident() != 0
        && gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long)total_send));
    if(skip_ti_cert || try_gpu_ti_cert) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)total_send))
#endif
        for(int off = 0; off < total_send; off++) {
            send_home_idx[off] = h_pool[send_home_idx[off]];
        }
        if(try_gpu_ti_cert && !gizmo_gpu_send_list_any_behind(send_home_idx, total_send, ti_now_cert, &any_behind)) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:any_behind) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)total_send))
#endif
            for(int off = 0; off < total_send; off++) {
                const int j = send_home_idx[off];
                if(j >= 0 && j < NumPart && P[j].Ti_current != ti_now_cert) {any_behind = 1;}
            }
        }
    } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:any_behind) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)total_send))
#endif
        for(int off = 0; off < total_send; off++) {
            const int j = h_pool[send_home_idx[off]];
            send_home_idx[off] = j;
            if(j >= 0 && j < NumPart && P[j].Ti_current != ti_now_cert) {any_behind = 1;}
        }
    }
    /* Advance the exported particles before copying them, so nothing goes on the
     * wire behind the time its receiver will read it at. */
    const int send_list_current = any_behind ? gx_certify_send_list_current(send_home_idx, total_send, ti_now_cert) : 0;

    /* === Step 6: pack and Alltoallv particles + cells (+ piggybacked home_idx when host-only compact) === */
    /* Keep single-exchange piggyback_home when all ranks are host-only (CPU OpenMP, GTL=0, or
     * host-coherent unified memory like GB200); disable inline int prefix only when at least one
     * rank can run GPU-direct so wire stride is exact rec->bytes for direct/staged interop. */
    bool piggyback_import_home = (import_rec != NULL);
    if(import_rec != NULL && import_rec->pack_device != NULL && import_rec->unpack_device != NULL) {
        int gpu_direct_local = (gizmo_particle_storage_device_reads_in_place() != 0
            && gizmo_gpu_is_host_backend() == 0
            && gizmo_gpu_memory_is_host_coherent() == 0
            && gizmo_mpi_gpu_direct_enabled() != 0) ? 1 : 0;
        int gpu_direct_any = 0;
        MPI_Allreduce(&gpu_direct_local, &gpu_direct_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(gpu_direct_any) {piggyback_import_home = false;}
    }
    int unpacked_on_device = 0;
    int *recv_home_idx = (int *) malloc((total_recv > 0 ? total_recv : 1) * sizeof(int));
    const int fwd_exch_ok = gx_pack_and_forward_particle_exchange(
        send_home_idx, send_count, send_disp,
        &P[NumPart], &CellP[NumPart], recv_count, recv_disp,
        import_rec, NULL, 0, 0,
        piggyback_import_home ? recv_home_idx : NULL,
        &unpacked_on_device);
    if(!fwd_exch_ok && gizmo_controlled_stop_local_reason() == NULL) {
        gizmo_request_controlled_stop(90009001,
            "ghost_exchange (request-driven): forward particle exchange failed",
            __FILE__, __LINE__, __FUNCTION__);
    }
    /* Drain any rank-local GPU pack/unpack/D2H/fence failure collectively BEFORE publishing
     * NumPart or stamping g_ghost_pool_current_ti so zero-filled/stale ghost slots never go live. */
    if(import_rec != NULL && import_rec->pack_device != NULL && import_rec->unpack_device != NULL) {
        gizmo_exit_bad_stop_if_requested("ghost_exchange:forward_exchange");
    }

    /* Update counts now so home_idx receive can land at &P[NumPart_before_ghost+...] */
    NumGhostParticles = total_recv;
    NumPart += total_recv;

    /* Every rank advanced its outgoing slots to this same All.Ti_Current above,
       and the exchange is collective, so the pool just installed is current at
       that time -- but only if that advance actually happened. */
    if(send_list_current == 0) {g_ghost_pool_current_ti = All.Ti_Current;}

    /* Home-index exchange (skipped when already piggybacked on host-only compact import) + provenance maps. */
    if(!piggyback_import_home) {
        gizmo_mpi_alltoallv_p2p(send_home_idx, send_count, send_disp,
                                recv_home_idx, recv_count, recv_disp,
                                sizeof(int), MPI_COMM_WORLD);
    }
    ghost_home_rank_map = (int *) malloc((total_recv > 0 ? total_recv : 1) * sizeof(int));
    ghost_home_index_map = recv_home_idx;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)total_recv))
#endif
    for(int t = 0; t < NTask; t++) {
        for(int g = 0; g < recv_count[t]; g++) {
            ghost_home_rank_map[recv_disp[t] + g] = t;
        }
    }
    /* Preserve comm maps for reverse Alltoallv (ghost writeback). */
    ghost_wb_recv_count = (int *) malloc(NTask * sizeof(int));
    ghost_wb_recv_disp  = (int *) malloc(NTask * sizeof(int));
    ghost_wb_send_count = (int *) malloc(NTask * sizeof(int));
    ghost_wb_send_disp  = (int *) malloc(NTask * sizeof(int));
    memcpy(ghost_wb_recv_count, recv_count, NTask * sizeof(int));
    memcpy(ghost_wb_recv_disp,  recv_disp,  NTask * sizeof(int));
    memcpy(ghost_wb_send_count, send_count, NTask * sizeof(int));
    memcpy(ghost_wb_send_disp,  send_disp,  NTask * sizeof(int));
    ghost_active_peers_rebuild_from_counts();

    /* Preserve send-side provenance for ghost_refresh_values() (take ownership
       of send_home_idx; the free() below then no-ops on NULL). */
    if(ghost_send_home_idx) free(ghost_send_home_idx);
    ghost_send_set_free(&ghost_send_home_set);
    ghost_send_home_idx   = send_home_idx;
    ghost_send_home_count = total_send;
    send_home_idx         = NULL;
    g_ghost_provenance_epoch++;
    ghost_corridor_plan_clear();

    double t_ghost_total = timediff(t_ghost_start, my_second());


    if(ThisTask == 0) {
        /* Every count below belongs to rank 0 alone. There is no global total to hand at this
           point and reducing one for a log line would cost a collective on a hot path, so the
           line says whose numbers these are: a quiet line means rank 0 asked for nothing, NOT
           that the exchange did no work. The discovery walk and its per-peer bookkeeping run
           over the supply pool whatever any one rank asked for.
           The all-rank query total exists only on the broadcast path, where the queries are
           gathered; it is reported when it is real and omitted when it is not, rather than
           printed as a placeholder. */
        PRINT_STATUS("Ghost exchange (request-driven, %s, %s): rank 0 holds %d local + %d ghost "
                     "from %d queries; supply pool %d  [%.4f s]",
                     (spec->caller_name ? spec->caller_name : "?"),
                     (search_mode == NGB_SEARCH_ONEWAY ? "ONEWAY" : "SYMMETRIC"),
                     NumPart_before_ghost, NumGhostParticles,
                     n_local_queries, num_pool, t_ghost_total);
    }

    /* Diagnostic: ghost composition + import-waste ratio (should be ~0% for
     * the request-driven path by construction since per-particle accept ran
     * before pack — provides direct A/B vs the legacy tile-overlap waste). */

    /* Cleanup local. mymalloc requires LIFO free order. Tile/BVH/pool/
     * compact_xyzh/pool_types are now owned by g_glt_cache (malloc-backed)
     * and outlive this frame; do NOT free them here. They're freed at
     * cache invalidation (drift / domain_decomp hooks) via glt_cache_free. */
    myfree(recv_disp);
    myfree(send_disp);
    myfree(recv_count);
    myfree(send_count);
    free(send_home_idx);
    free(local_queries);
    (void)from_cache;
    bool need_ghost_prefetch = (NumGhostParticles > 0 && !unpacked_on_device);
    if(NumGhostParticles > 0 && unpacked_on_device) {
        /* When device HBM is heavily occupied (free < 50% or canonical P+CellP >= 1/3 of HBM,
         * e.g., ~95-100 GB particle arrays on 180 GB HBM3e), UVM ghost-tail pages can be evicted
         * between steps; bulk-prefetch the active ghost range so downstream hydro_force/gradients
         * kernels do not hit 4-KiB demand page-fault storms on non-compact ghost fields. */
        size_t dev_free = 0, dev_total = 0;
        const size_t part_bytes = (size_t)(All.MaxPart > 0 ? All.MaxPart : 0) * sizeof(struct particle_data)
                                + (size_t)(All.MaxPartGas > 0 ? All.MaxPartGas : 0) * sizeof(struct gas_cell_data);
        if(gizmo_gpu_device_memory(&dev_free, &dev_total) && dev_total > 0
           && (dev_free * 2 < dev_total || part_bytes * 3 >= dev_total)) {
            need_ghost_prefetch = true;
        }
    }
    if(need_ghost_prefetch) {
        gpu_particles_arena_prefetch_range_to_device(NumPart_before_ghost, NumGhostParticles,
                                                     (supply_mask & GHOST_TYPE_0) != 0);
    }
    return GHOST_EXCHANGE_COMPLETED;
}

/* Public wrappers — each fills a spec, calls the single _impl. New callers
 * add a wrapper line; do not duplicate logic.
 *
 * radius_policy + j_radius_scale on the spec are part of the SSOT supply-side
 * contract.  Legacy non-runner wrappers explicitly pass
 * MODE_B_RADIUS_LEGACY_KERNEL_ALLTYPES + 1.0 to preserve their pre-policy
 * behavior byte-for-byte (raw P[j].KernelRadius * safety_factor as the
 * supply-side reach).  Runner Mode A passes Spec::radius_policy +
 * nlr_spec_symmetric_j_radius_scale<Spec>() via gizmo_request_filtered_ghost_import_fresh
 * — see ghost_symlist_lifecycle.h. */
void ghost_exchange(double safety_factor)
{
    /* Reach is P[j].KernelRadius (the legacy all-types policy) for every type,
     * times safety_factor. The per-type opener band is seeded from the
     * conservative source union (force_hmax_per_type_particle_radius) and
     * exchanged cross-rank on the nodes the export walk descends, so it bounds
     * this reach per type. */
    struct ghost_exchange_spec_t sp = {GHOST_TYPE_ALL, GHOST_TYPE_ALL, NGB_SEARCH_SYMMETRIC, safety_factor, "all_types", -1, NULL, NULL,
                                       MODE_B_RADIUS_LEGACY_KERNEL_ALLTYPES, 1.0};
    ghost_exchange_impl(&sp);
}
void ghost_exchange_hydro(double safety_factor)
{
    /* Gas-only supply at the legacy all-types kernel radius, which the per-type
     * node band is built from, so the band bounds this spec's reach. */
    struct ghost_exchange_spec_t sp = {GHOST_TYPE_0, GHOST_TYPE_0, NGB_SEARCH_SYMMETRIC, safety_factor, "hydro_symmetric", -1, NULL, NULL,
                                       MODE_B_RADIUS_LEGACY_KERNEL_ALLTYPES, 1.0};
    ghost_exchange_impl(&sp);
}
void ghost_exchange_hydro_compact(double safety_factor, const struct ghost_compact_record *import_rec)
{
    struct ghost_exchange_spec_t sp = {GHOST_TYPE_0, GHOST_TYPE_0, NGB_SEARCH_SYMMETRIC, safety_factor, "hydro_symmetric_compact", -1, NULL, NULL,
                                       MODE_B_RADIUS_LEGACY_KERNEL_ALLTYPES, 1.0};
    ghost_exchange_impl(&sp, import_rec);
}
void ghost_exchange_hydro_oneway(double safety_factor)
{
    /* ONEWAY opens on the query's own radius; the supply side bounds nothing here. */
    struct ghost_exchange_spec_t sp = {GHOST_TYPE_0, GHOST_TYPE_0, NGB_SEARCH_ONEWAY, safety_factor, "hydro_oneway", -1, NULL, NULL,
                                       MODE_B_RADIUS_LEGACY_KERNEL_ALLTYPES, 1.0};
    ghost_exchange_impl(&sp);
}


/*!
 * \brief Remove ghost particles after neighbor operations complete.
 *
 * Resets NumPart and N_gas to pre-exchange values. Must be called after
 * all neighbor loops (density, gradients, hydro force) that use ghosts.
 */
void ghost_exchange_cleanup(void)
{
    if(NumPart_before_ghost < 0) return;
    /* Ghost slots are about to leave scope (NumPart shrinks back to local): the
     * neighbour indexes built over them go first (gpu_sidx_ghost_pool_cleanup). */
    gpu_sidx_ghost_pool_cleanup();
    ghost_refresh_stride_plan_clear();
    ghost_corridor_plan_clear();
    if(NumGhostParticles > GhostEpochHighWater) {GhostEpochHighWater = NumGhostParticles;}
    NumPart = NumPart_before_ghost;
    N_gas = N_gas_before_ghost;
    NumGhostParticles = 0;
    NumPart_before_ghost = -1;
    g_ghost_pool_current_ti = -1;   /* the pool the stamp described is gone */
    /* Free ghost provenance map */
    if(ghost_home_rank_map)  { free(ghost_home_rank_map);  ghost_home_rank_map = NULL; }
    if(ghost_home_index_map) { free(ghost_home_index_map); ghost_home_index_map = NULL; }
    if(ghost_wb_recv_count)  { free(ghost_wb_recv_count);  ghost_wb_recv_count = NULL; }
    if(ghost_wb_recv_disp)   { free(ghost_wb_recv_disp);   ghost_wb_recv_disp = NULL; }
    if(ghost_wb_send_count)  { free(ghost_wb_send_count);  ghost_wb_send_count = NULL; }
    if(ghost_wb_send_disp)   { free(ghost_wb_send_disp);   ghost_wb_send_disp = NULL; }
    if(ghost_send_home_idx)  { free(ghost_send_home_idx);  ghost_send_home_idx = NULL; }
    ghost_send_set_free(&ghost_send_home_set);
    ghost_send_home_count = 0;
    ghost_active_peers_clear();
    /* g_ghost_provenance_epoch is a monotonic stamp — NOT reset here. */
}

/* A ghost pool set aside between two uses of the same topology (the shared gas list kept for
 * the transport sub-steps).  Parking returns NumPart to the local count, exactly as a cleanup
 * does, so everything that runs in between sees no ghosts and may import and clean up pools of
 * its own; the parked provenance is held here, out of their reach.  Restoring puts the slot
 * layout back under a NEW provenance epoch with the values unspecified: the caller refreshes
 * them (ghost_refresh_values) before anything reads a ghost. */
static std::vector<int> g_active_peers;
static std::vector<int> g_parked_active_peers;
static int g_active_peers_valid = 0;
static int g_parked_active_peers_valid = 0;

static void ghost_active_peers_clear(void) { g_active_peers.clear(); g_active_peers_valid = 0; }

static void ghost_active_peers_rebuild_from_counts(void)
{
    g_active_peers.clear();
    g_active_peers_valid = 0;
    if(!ghost_wb_send_count || !ghost_wb_recv_count) {return;}
    try {
        for(int t = 0; t < NTask; t++) {
            if(ghost_wb_send_count[t] > 0 || ghost_wb_recv_count[t] > 0) {g_active_peers.push_back(t);}
        }
        g_active_peers_valid = 1;
    } catch(const std::bad_alloc &) {
        g_active_peers.clear();
        g_active_peers_valid = 0;
    }
}

int ghost_wb_peer_topology(const int **peers_out, int *n_peers_out,
                           const int **fwd_send_cnt_out, const int **fwd_recv_cnt_out)
{
    if(peers_out)        {*peers_out = nullptr;}
    if(n_peers_out)      {*n_peers_out = 0;}
    if(fwd_send_cnt_out) {*fwd_send_cnt_out = nullptr;}
    if(fwd_recv_cnt_out) {*fwd_recv_cnt_out = nullptr;}
    if(NumPart_before_ghost < 0 || !ghost_wb_send_count || !ghost_wb_recv_count || !g_active_peers_valid) {return 0;}
    if(peers_out)        {*peers_out = g_active_peers.empty() ? nullptr : g_active_peers.data();}
    if(n_peers_out)      {*n_peers_out = (int)g_active_peers.size();}
    if(fwd_send_cnt_out) {*fwd_send_cnt_out = ghost_wb_send_count;}
    if(fwd_recv_cnt_out) {*fwd_recv_cnt_out = ghost_wb_recv_count;}
    return 1;
}

static struct {
    int parked, num_local, num_gas_live, num_ghosts, send_home_count;
    int *home_rank, *home_index, *recv_count, *recv_disp, *send_count, *send_disp, *send_home_idx;
    ghost_send_set_t send_home_set;
} g_parked_pool = {0, 0, 0, 0, 0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, {NULL, 0u, NULL, 0, 0, 0}};

int ghost_pool_park(void)
{
    if(NumPart_before_ghost < 0 || g_parked_pool.parked) {return 0;}
    gpu_sidx_ghost_pool_cleanup();
    ghost_refresh_stride_plan_clear();
    ghost_corridor_plan_clear();
    if(NumGhostParticles > GhostEpochHighWater) {GhostEpochHighWater = NumGhostParticles;}
    g_parked_pool.parked = 1;
    g_parked_pool.num_local = NumPart_before_ghost;    g_parked_pool.num_gas_live = N_gas;
    g_parked_pool.num_ghosts = NumGhostParticles;      g_parked_pool.send_home_count = ghost_send_home_count;
    g_parked_pool.home_rank = ghost_home_rank_map;     g_parked_pool.home_index = ghost_home_index_map;
    g_parked_pool.recv_count = ghost_wb_recv_count;    g_parked_pool.recv_disp = ghost_wb_recv_disp;
    g_parked_pool.send_count = ghost_wb_send_count;    g_parked_pool.send_disp = ghost_wb_send_disp;
    g_parked_pool.send_home_idx = ghost_send_home_idx;
    g_parked_pool.send_home_set = ghost_send_home_set;
    g_parked_active_peers.swap(g_active_peers);
    g_active_peers.clear();
    g_parked_active_peers_valid = g_active_peers_valid;
    g_active_peers_valid = 0;
    ghost_home_rank_map = ghost_home_index_map = NULL;
    ghost_wb_recv_count = ghost_wb_recv_disp = ghost_wb_send_count = ghost_wb_send_disp = NULL;
    ghost_send_home_idx = NULL; ghost_send_home_count = 0;
    ghost_send_home_set = {NULL, 0u, NULL, 0, 0, 0};
    NumPart = NumPart_before_ghost; N_gas = N_gas_before_ghost;
    NumGhostParticles = 0; NumPart_before_ghost = -1; g_ghost_pool_current_ti = -1;
    return 1;
}

int ghost_pool_restore(void)
{
    if(!g_parked_pool.parked || NumPart_before_ghost >= 0 || NumPart != g_parked_pool.num_local) {return 0;}
    if(!ghost_particle_slots_fit((long long)g_parked_pool.num_local + g_parked_pool.num_ghosts)) {return 0;}
    NumPart_before_ghost = g_parked_pool.num_local; N_gas_before_ghost = N_gas;
    NumGhostParticles = g_parked_pool.num_ghosts;
    NumPart = g_parked_pool.num_local + g_parked_pool.num_ghosts; N_gas = g_parked_pool.num_gas_live;
    ghost_home_rank_map = g_parked_pool.home_rank;     ghost_home_index_map = g_parked_pool.home_index;
    ghost_wb_recv_count = g_parked_pool.recv_count;    ghost_wb_recv_disp = g_parked_pool.recv_disp;
    ghost_wb_send_count = g_parked_pool.send_count;    ghost_wb_send_disp = g_parked_pool.send_disp;
    ghost_send_home_idx = g_parked_pool.send_home_idx; ghost_send_home_count = g_parked_pool.send_home_count;
    ghost_send_home_set = g_parked_pool.send_home_set;
    g_parked_pool.send_home_set = {NULL, 0u, NULL, 0, 0, 0};
    g_active_peers.swap(g_parked_active_peers);
    g_parked_active_peers.clear();
    g_active_peers_valid = g_parked_active_peers_valid;
    g_parked_active_peers_valid = 0;
    g_parked_pool.parked = 0;
    g_ghost_provenance_epoch++;   /* a new pool as far as anything keyed on imports is concerned */
    g_ghost_pool_current_ti = -1; /* values unspecified until refreshed */
    ghost_corridor_plan_clear();
    return 1;
}

void ghost_pool_discard_parked(void)
{
    if(!g_parked_pool.parked) {return;}
    free(g_parked_pool.home_rank); free(g_parked_pool.home_index);
    free(g_parked_pool.recv_count); free(g_parked_pool.recv_disp);
    free(g_parked_pool.send_count); free(g_parked_pool.send_disp);
    free(g_parked_pool.send_home_idx);
    ghost_send_set_free(&g_parked_pool.send_home_set);
    g_parked_active_peers.clear();
    g_parked_active_peers_valid = 0;
    g_parked_pool.parked = 0;
}

/* Make refreshed host ghost values visible to the device. With unified-memory
   particles (P/CellP in Kokkos SharedSpace) this is a no-op: a host write to a
   ghost slot is coherent to the next kernel, and compact_xyzh caches Pos+h only
   (unchanged by a value refresh). This helper is ALWAYS in the refresh call path
   (never elided) so a backend with explicit host/device particle buffers (no
   unified-memory coherence) has ONE mandatory place to add an explicit
   host->device ghost copy. Parity with import: an import starts a new ghost
   provenance (which the neighbour index's ghost segment is keyed on); a value
   refresh changes neither Pos/h nor the slot set, so it does not -- but any
   explicit device copy import gains MUST be mirrored here. */
static inline void ghost_refresh_make_device_visible(int ghost_base, int ghost_count)
{
    (void)ghost_base; (void)ghost_count;
}

static int gx_compact_unfiltered_gpu_direct_exchange(const struct ghost_compact_record *rec,
                                                     const std::vector<int> &act_peers,
                                                     std::vector<MPI_Request> &reqs,
                                                     std::vector<MPI_Status> &statuses,
                                                     std::vector<int> &recv_exp_bytes);

static int ghost_refresh_values_with(const struct ghost_compact_record *rec,
                                     ghost_slot_predicate_fn pred = NULL, const void *pred_ctx = NULL,
                                     int restore_mode = 0)
{
    /* Fail-closed guards (production callers fall back to full cleanup+reimport).
       A non-NULL ghost_send_home_idx already implies an import happened with no
       cleanup since (cleanup NULLs it). */
    if(NTask <= 1)               return GHOST_REFRESH_SKIP_SERIAL;
    int rc = GHOST_REFRESH_OK;
    if(NumPart_before_ghost < 0) {rc = GHOST_REFRESH_FAIL_NO_POOL;}
    else if(!ghost_send_home_idx || !ghost_wb_send_count || !ghost_wb_send_disp ||
            !ghost_wb_recv_count || !ghost_wb_recv_disp) {rc = GHOST_REFRESH_FAIL_NO_PROVENANCE;}
    else {
        /* Live-pool consistency: current pool counts must match the preserved
           provenance (topology unchanged; no intervening reimport with different
           totals). */
        long long send_tot = 0, recv_tot = 0;
        for(int t = 0; t < NTask; t++) { send_tot += ghost_wb_send_count[t]; recv_tot += ghost_wb_recv_count[t]; }
        if(NumPart != NumPart_before_ghost + NumGhostParticles ||
           recv_tot != (long long)NumGhostParticles ||
           send_tot != (long long)ghost_send_home_count) {rc = GHOST_REFRESH_FAIL_POOL_MUTATED;}
        /* A compact record normally carries no positions or kernel radii: it may only refresh a
           pool already current to this time, unless the caller explicitly uses restore_mode
           (compact restore of a parked pool, carrying Pos/KernelRadius/Mass/Type/TimeBin/etc.)
           which certifies/drifts send slots to All.Ti_Current below before the status collective. */
        if(rec && !restore_mode && g_ghost_pool_current_ti != All.Ti_Current) {rc = GHOST_REFRESH_FAIL_POOL_MUTATED;}
        if(restore_mode && (!rec || pred != NULL)) {rc = GHOST_REFRESH_FAIL_POOL_MUTATED;}
    }
    if(rc == GHOST_REFRESH_OK && restore_mode) {
        if(gx_certify_send_list_current(ghost_send_home_idx, ghost_send_home_count, All.Ti_Current) != 0) {
            rc = GHOST_REFRESH_FAIL_POOL_MUTATED;
        }
    }
    /* Prepare compact-refresh send/recv metadata locally before the single unconditional
       status/capacity collective so that a single-round compact refresh agrees on validity,
       filtering, capacity, and non-emptiness in one collective. A compact record requires
       g_ghost_pool_current_ti == All.Ti_Current (checked above), so every sent particle is
       already drifted to the current time. */
    static std::vector<int> sub_send_count, sub_send_disp, sub_recv_count, sub_recv_disp;
    static std::vector<int> sub_send_home_idx, sub_recv_target_slots;
    static std::vector<int> unfilt_peers, unfilt_recv_exp_bytes;
    static std::vector<MPI_Request> unfilt_reqs;
    static std::vector<MPI_Status>  unfilt_statuses;
    int send_tot_eff = 0, recv_tot_eff = 0;
    int fits_one_round = 0, has_data = 0;
    int can_unfilt_gpu_direct = 0;
    if(rc == GHOST_REFRESH_OK && rec != NULL) {
        if(pred != NULL) {
            try {
                sub_send_count.assign((size_t)NTask, 0); sub_send_disp.assign((size_t)NTask, 0);
                sub_recv_count.assign((size_t)NTask, 0); sub_recv_disp.assign((size_t)NTask, 0);
                const long long filter_work = (long long)ghost_send_home_count + (long long)NumGhostParticles;
                const int filter_work_i = (filter_work > (long long)INT_MAX) ? INT_MAX : (int)filter_work;
                if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, filter_work_i)) {
                    int *sc_out = sub_send_count.data();
                    int *rc_out = sub_recv_count.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
                    for(int t = 0; t < NTask; t++) {
                        const int sc = ghost_wb_send_count[t], sd = ghost_wb_send_disp[t];
                        int s_cnt = 0;
                        for(int k = 0; k < sc; k++) {
                            const int j = ghost_send_home_idx[sd + k];
                            if(j >= 0 && pred(j, pred_ctx)) {s_cnt++;}
                        }
                        sc_out[t] = s_cnt;
                        const int rc_t = ghost_wb_recv_count[t], rd = ghost_wb_recv_disp[t];
                        int r_cnt = 0;
                        for(int k = 0; k < rc_t; k++) {
                            if(pred(NumPart_before_ghost + rd + k, pred_ctx)) {r_cnt++;}
                        }
                        rc_out[t] = r_cnt;
                    }
                    int send_sub_tot = 0, recv_sub_tot = 0;
                    for(int t = 0; t < NTask; t++) {
                        sub_send_disp[(size_t)t] = send_sub_tot;
                        send_sub_tot += sc_out[t];
                        sub_recv_disp[(size_t)t] = recv_sub_tot;
                        recv_sub_tot += rc_out[t];
                    }
                    sub_send_home_idx.resize((size_t)send_sub_tot);
                    sub_recv_target_slots.resize((size_t)recv_sub_tot);
                    int *s_idx_out = sub_send_home_idx.data();
                    int *r_slot_out = sub_recv_target_slots.data();
                    const int *sd_out = sub_send_disp.data();
                    const int *rd_out = sub_recv_disp.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
                    for(int t = 0; t < NTask; t++) {
                        if(sc_out[t] > 0) {
                            const int sc = ghost_wb_send_count[t], sd = ghost_wb_send_disp[t];
                            int w = sd_out[t];
                            for(int k = 0; k < sc; k++) {
                                const int j = ghost_send_home_idx[sd + k];
                                if(j >= 0 && pred(j, pred_ctx)) {s_idx_out[w++] = j;}
                            }
                        }
                        if(rc_out[t] > 0) {
                            const int rc_t = ghost_wb_recv_count[t], rd = ghost_wb_recv_disp[t];
                            int w = rd_out[t];
                            for(int k = 0; k < rc_t; k++) {
                                const int g_slot = NumPart_before_ghost + rd + k;
                                if(pred(g_slot, pred_ctx)) {r_slot_out[w++] = g_slot;}
                            }
                        }
                    }
                    send_tot_eff = send_sub_tot;
                    recv_tot_eff = recv_sub_tot;
                } else {
                    sub_send_home_idx.clear(); sub_recv_target_slots.clear();
                    int send_sub_tot = 0, recv_sub_tot = 0;
                    for(int t = 0; t < NTask; t++) {
                        sub_send_disp[(size_t)t] = send_sub_tot;
                        const int sc = ghost_wb_send_count[t], sd = ghost_wb_send_disp[t];
                        for(int k = 0; k < sc; k++) {
                            const int j = ghost_send_home_idx[sd + k];
                            if(j >= 0 && pred(j, pred_ctx)) {sub_send_home_idx.push_back(j); sub_send_count[(size_t)t]++; send_sub_tot++;}
                        }
                        sub_recv_disp[(size_t)t] = recv_sub_tot;
                        const int rc_t = ghost_wb_recv_count[t], rd = ghost_wb_recv_disp[t];
                        for(int k = 0; k < rc_t; k++) {
                            const int g_slot = NumPart_before_ghost + rd + k;
                            if(pred(g_slot, pred_ctx)) {sub_recv_target_slots.push_back(g_slot); sub_recv_count[(size_t)t]++; recv_sub_tot++;}
                        }
                    }
                    send_tot_eff = send_sub_tot;
                    recv_tot_eff = recv_sub_tot;
                }
            } catch(const std::bad_alloc &) {
                /* Fold local OOM into the collective status reduction below so all ranks
                   take the fail-closed rebuild fallback together without stranding peers. */
                sub_send_home_idx.clear();
                sub_recv_target_slots.clear();
                rc = GHOST_REFRESH_FAIL_POOL_MUTATED;
            }
        } else {
            send_tot_eff = ghost_send_home_count;
            recv_tot_eff = NumGhostParticles;
        }
        if(rc == GHOST_REFRESH_OK) {
            has_data = (send_tot_eff > 0 || recv_tot_eff > 0) ? 1 : 0;
            const size_t rb = rec->bytes;
            const size_t send_slots = (size_t)(send_tot_eff > 0 ? send_tot_eff : 1);
            const size_t recv_slots = (size_t)(recv_tot_eff > 0 ? recv_tot_eff : 1);
            const size_t max_sz = (size_t)-1;
            /* Match gx_pack_and_forward_particle_exchange's exact staging blocks for rec != NULL:
               5 per-peer int[NTask] arrays + send_rec + recv_rec (7 blocks). */
            const size_t peer_bytes = 5 * gizmo_mymalloc_rounded_size((size_t)NTask * sizeof(int));
            /* Limit unfiltered GPU-direct exchange to synchronous records that do not rely on
             * h_slots/unpack_batch/prepare_host_pack (excludes the substep flux record) and when
             * no async stride exchange owns g_plan_bufs. Pre-allocate host metadata BEFORE the
             * collective vote so no rank can throw std::bad_alloc mid-exchange. */
            const bool allow_unfilt_gpu_direct = (!pred
                && ghost_refresh_stride_plan_has_pending_async() == 0
                && (rec->pack_device != nullptr || rec->unpack_device != nullptr)
                && rec->unpack_batch == nullptr
                && rec->prepare_host_pack == nullptr);
            const size_t slot_lim = (rb > 0) ? ((allow_unfilt_gpu_direct ? (size_t)INT_MAX : max_sz) / rb) : 0;
            if(rb > 0 && send_slots <= slot_lim && recv_slots <= slot_lim) {
                const size_t b_send = gizmo_mymalloc_rounded_size(send_slots * rb);
                const size_t b_recv = gizmo_mymalloc_rounded_size(recv_slots * rb);
                if(b_send <= max_sz - b_recv && b_send + b_recv <= max_sz - peer_bytes) {
                    const size_t need_bytes = b_send + b_recv + peer_bytes;
                    if(need_bytes <= FreeBytes / 2 && gizmo_alloc_fits_this_rank(need_bytes, 7)) {
                        fits_one_round = 1;
                    }
                }
            }
            if(fits_one_round && allow_unfilt_gpu_direct) {
                try {
                    unfilt_peers.clear();
                    if(g_active_peers_valid) {
                        unfilt_peers = g_active_peers;
                    } else {
                        unfilt_peers.reserve((size_t)NTask);
                        for(int t = 0; t < NTask; t++) {
                            if(ghost_wb_send_count[t] > 0 || ghost_wb_recv_count[t] > 0) {
                                unfilt_peers.push_back(t);
                            }
                        }
                    }
                    const size_t np = unfilt_peers.size();
                    unfilt_reqs.resize(2 * np + 1);
                    unfilt_statuses.resize(2 * np + 1);
                    unfilt_recv_exp_bytes.clear();
                    unfilt_recv_exp_bytes.reserve(np);
                    can_unfilt_gpu_direct = 1;
                } catch(const std::bad_alloc &) {
                    unfilt_peers.clear();
                    unfilt_reqs.clear();
                    unfilt_statuses.clear();
                    unfilt_recv_exp_bytes.clear();
                    can_unfilt_gpu_direct = 0;
                }
            }
        }
    }

    /* Prepare any deferred host-export state before the single collective below so a
       stop raised during export rides the existing reduction with zero extra collectives. */
    if(rc == GHOST_REFRESH_OK && rec && rec->prepare_host_pack && gizmo_controlled_stop_local_reason() == NULL) {
        rec->prepare_host_pack();
    }

    /* Every rank enters this single unconditional collective. Its global result
       exclusively selects: error return, aborted-export return, empty return,
       agreed single-round compact transport, or the general multi-round transport path. */
    int flags_local[7] = {
        (rc != GHOST_REFRESH_OK) ? 1 : 0,   /* [0]: any rank failed guard */
        (rec && pred) ? 0 : 1,              /* [1]: any rank unfiltered or non-compact */
        (rec && fits_one_round) ? 0 : 1,    /* [2]: any rank cannot take 1-round compact path */
        has_data,                           /* [3]: any rank has slots to send/recv */
        (rec && pred) ? 1 : 0,              /* [4]: any rank passed pred (detects mixed pred/!pred) */
        (rec && rec->prepare_host_pack && gizmo_controlled_stop_local_reason() != NULL) ? 1 : 0, /* [5]: host pack prep stopped */
        can_unfilt_gpu_direct ? 0 : 1       /* [6]: any rank cannot take pre-allocated unfiltered GPU-direct path */
    };
    int flags_global[7] = {0, 0, 0, 0, 0, 0, 1};
    MPI_Allreduce(flags_local, flags_global, 7, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(flags_global[5]) {
        if(gizmo_controlled_stop_local_reason() == NULL) {
            gizmo_request_controlled_stop(90009004, "ghost_refresh_values_with: peer aborted host pack prep",
                                          __FILE__, __LINE__, __FUNCTION__);
        }
        return GHOST_REFRESH_OK;
    }
    if(flags_global[0]) {return (rc != GHOST_REFRESH_OK) ? rc : GHOST_REFRESH_FAIL_ON_PEER;}

    /* Agreed single-round compact refresh: globally uniform rec != NULL, globally uniform
       pred vs !pred, and every rank fits all staging buffers inside half of FreeBytes. */
    const int uniform_filter = (flags_global[1] == 0) || (flags_global[4] == 0);
    if(flags_global[2] == 0 && uniform_filter) {
        if(flags_global[3] == 0) {
            if(restore_mode) {g_ghost_pool_current_ti = All.Ti_Current;}
            ghost_refresh_make_device_visible(NumPart_before_ghost, NumGhostParticles);
            return GHOST_REFRESH_OK;
        }
        const int use_filtered = (flags_global[1] == 0) ? 1 : 0;
        if(!use_filtered && flags_global[6] == 0) {
            const int local_exch_ok = gx_compact_unfiltered_gpu_direct_exchange(
                rec, unfilt_peers, unfilt_reqs, unfilt_statuses, unfilt_recv_exp_bytes);
            int exch_in[2] = {local_exch_ok ? 0 : 1, (gizmo_controlled_stop_local_reason() != NULL) ? 1 : 0};
            int exch_out[2] = {0, 0};
            MPI_Allreduce(exch_in, exch_out, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
            if(exch_out[0] != 0 || exch_out[1] != 0) {
                if(exch_out[1] != 0 && gizmo_controlled_stop_local_reason() == NULL) {
                    gizmo_request_controlled_stop(90009004,
                        "ghost_refresh_values_with: peer failed compact GPU-direct exchange",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                return local_exch_ok ? GHOST_REFRESH_FAIL_ON_PEER : GHOST_REFRESH_FAIL_POOL_MUTATED;
            }
        } else {
            const int local_exch_ok = gx_pack_and_forward_particle_exchange(
                use_filtered ? (sub_send_home_idx.empty() ? NULL : sub_send_home_idx.data()) : ghost_send_home_idx,
                use_filtered ? sub_send_count.data() : ghost_wb_send_count,
                use_filtered ? sub_send_disp.data()  : ghost_wb_send_disp,
                &P[NumPart_before_ghost], &CellP[NumPart_before_ghost],
                use_filtered ? sub_recv_count.data() : ghost_wb_recv_count,
                use_filtered ? sub_recv_disp.data()  : ghost_wb_recv_disp,
                rec,
                use_filtered ? (sub_recv_target_slots.empty() ? NULL : sub_recv_target_slots.data()) : NULL,
                /*agreed_one_round=*/1,
                /*host_pack_prepared=*/1);
            if(rec && (rec->pack_device != nullptr || rec->unpack_device != nullptr)) {
                int exch_in[2] = {local_exch_ok ? 0 : 1, (gizmo_controlled_stop_local_reason() != NULL) ? 1 : 0};
                int exch_out[2] = {0, 0};
                MPI_Allreduce(exch_in, exch_out, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
                if(exch_out[0] != 0 || exch_out[1] != 0) {
                    if(exch_out[1] != 0 && gizmo_controlled_stop_local_reason() == NULL) {
                        gizmo_request_controlled_stop(90009004,
                            "ghost_refresh_values_with: peer failed compact forward exchange",
                            __FILE__, __LINE__, __FUNCTION__);
                    }
                    return local_exch_ok ? GHOST_REFRESH_FAIL_ON_PEER : GHOST_REFRESH_FAIL_POOL_MUTATED;
                }
            }
        }
        if(restore_mode) {g_ghost_pool_current_ti = All.Ti_Current;}
        ghost_refresh_make_device_visible(NumPart_before_ghost, NumGhostParticles);
        return GHOST_REFRESH_OK;
    }

    if(flags_global[1] == 0) {
        /* Multi-round filtered compact fallback: sub_* is already populated and
           g_ghost_pool_current_ti == All.Ti_Current already holds on every rank. */
        const int local_exch_ok = gx_pack_and_forward_particle_exchange(
            sub_send_home_idx.empty() ? NULL : sub_send_home_idx.data(),
            sub_send_count.data(), sub_send_disp.data(),
            &P[NumPart_before_ghost], &CellP[NumPart_before_ghost],
            sub_recv_count.data(), sub_recv_disp.data(),
            rec, sub_recv_target_slots.empty() ? NULL : sub_recv_target_slots.data(),
            /*agreed_one_round=*/0,
            /*host_pack_prepared=*/1);
        if(rec && (rec->pack_device != nullptr || rec->unpack_device != nullptr)) {
            int exch_in[2] = {local_exch_ok ? 0 : 1, (gizmo_controlled_stop_local_reason() != NULL) ? 1 : 0};
            int exch_out[2] = {0, 0};
            MPI_Allreduce(exch_in, exch_out, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
            if(exch_out[0] != 0 || exch_out[1] != 0) {
                if(exch_out[1] != 0 && gizmo_controlled_stop_local_reason() == NULL) {
                    gizmo_request_controlled_stop(90009004,
                        "ghost_refresh_values_with: peer failed multi-round compact forward exchange",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                return local_exch_ok ? GHOST_REFRESH_FAIL_ON_PEER : GHOST_REFRESH_FAIL_POOL_MUTATED;
            }
        }
        ghost_refresh_make_device_visible(NumPart_before_ghost, NumGhostParticles);
        return GHOST_REFRESH_OK;
    }

    int ns = ghost_send_home_count;
    /* Re-pack current owner values via the SAME transport import uses, in the SAME
       send order (ghost_send_home_idx) that produced this pool.
       A compact record requires g_ghost_pool_current_ti == All.Ti_Current (checked above),
       so every sent particle is already drifted to the current time. */
    const int send_list_current = rec ? 0 : gx_certify_send_list_current(ghost_send_home_idx, ns, All.Ti_Current);
    /* Replay ONLY the forward transport, overwriting the EXISTING ghost slots at
       [NumPart_before_ghost, NumPart). Slots land at identical offsets by
       construction, so ghost_home_rank/index maps + any built CSR stay valid. */
    const int local_exch_ok = gx_pack_and_forward_particle_exchange(
        ghost_send_home_idx,
        ghost_wb_send_count, ghost_wb_send_disp,
        &P[NumPart_before_ghost], &CellP[NumPart_before_ghost],
        ghost_wb_recv_count, ghost_wb_recv_disp, rec,
        NULL, 0, /*host_pack_prepared=*/1);
    if(rec && (rec->pack_device != nullptr || rec->unpack_device != nullptr)) {
        int exch_in[2] = {local_exch_ok ? 0 : 1, (gizmo_controlled_stop_local_reason() != NULL) ? 1 : 0};
        int exch_out[2] = {0, 0};
        MPI_Allreduce(exch_in, exch_out, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(exch_out[0] != 0 || exch_out[1] != 0) {
            if(exch_out[1] != 0 && gizmo_controlled_stop_local_reason() == NULL) {
                gizmo_request_controlled_stop(90009004,
                    "ghost_refresh_values_with: peer failed fallback compact forward exchange",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            return local_exch_ok ? GHOST_REFRESH_FAIL_ON_PEER : GHOST_REFRESH_FAIL_POOL_MUTATED;
        }
    }
    /* The refresh re-packed at the current time, so the pool is current to it --
       re-stamp, or the guarantee would lag the pool it describes. Withheld when the
       advance did not complete, for the same reason the import path withholds it. */
    if(send_list_current == 0) {g_ghost_pool_current_ti = All.Ti_Current;}
    ghost_refresh_make_device_visible(NumPart_before_ghost, NumGhostParticles);
    return GHOST_REFRESH_OK;
}
int ghost_refresh_values(void) {return ghost_refresh_values_with(NULL);}
int ghost_refresh_values_compact(const struct ghost_compact_record *rec) {return ghost_refresh_values_with(rec);}
int ghost_refresh_values_compact_restore(const struct ghost_compact_record *rec)
{
    return ghost_refresh_values_with(rec, NULL, NULL, /*restore_mode=*/1);
}
int ghost_refresh_values_compact_filtered(const struct ghost_compact_record *rec,
                                          ghost_slot_predicate_fn pred, const void *ctx)
{
    return ghost_refresh_values_with(rec, pred, ctx);
}

/* =========================================================================
 * Pre-bucketed power-of-two stride refresh plan (for TRANSPORT_SUBCYCLE):
 * Built once per subcycle step with a single collective validation, sorting
 * each active peer's send/recv slots into contiguous stride-class buckets
 * c = 0..n_classes-1 (preserving exact relative k-order within each class).
 * Subsequent substeps run pure nearest-neighbor P2P with zero per-substep
 * MPI_Allreduce, zero NTask scans, zero mymalloc/myfree, and zero slot
 * re-filtering.
 * ========================================================================= */
namespace {
struct GhostStridePeer {
    int peer;
    int send_base;
    int recv_base;
    int send_end[16];   /* cumulative slot count in classes [0..c] */
    int recv_end[16];
};
struct GhostStridePlan {
    int valid = 0;
    int n_classes = 0;
    unsigned long long epoch = 0;
    integertime built_ti = -1; /* collectively agreed All.Ti_Current at build admission */
    size_t max_rec_bytes = 0;
    unsigned int seq = 0;
    std::vector<GhostStridePeer> peers;
    std::vector<int> send_slots;
    std::vector<int> recv_slots;
    /* Lazily flattened per-class slot arrays & per-peer offsets so pack/unpack run as
     * ONE flat OpenMP parallel loop across all peers instead of serial <256 per-peer loops. */
    int flat_built[16] = {0};
    std::vector<int> send_flat[16];
    std::vector<int> recv_flat[16];
    std::vector<int> send_peer_off[16];
    std::vector<int> recv_peer_off[16];
    int    dev_flat_built[16] = {0};
    int   *d_send_flat[16] = {nullptr};
    size_t d_send_flat_cap[16] = {0};
    int   *d_recv_flat[16] = {nullptr};
    size_t d_recv_flat_cap[16] = {0};
    std::vector<MPI_Request> reqs;
    std::vector<MPI_Status>  statuses;
    /* One round in flight. Receives can be posted before the producer kernels. */
    int    async_prepared = 0;
    int    async_tag = 0;
    char  *async_recv_buf = nullptr;
    int    async_pending = 0;
    int    async_c_idx = 0;
    size_t async_rb = 0;
    int    async_n_req = 0;
    int    async_n_recv_req = 0;
    int    async_tot_recv = 0;
    int    async_local_aborted = 0;
};
/* Shared retained pinned host & device wire staging buffers (capped at 64 MiB each; shared
 * across g_stride_plan and g_corridor_plan so pinned/HBM wire memory is never duplicated). */
struct GhostPlanBufPool : GxMpiBuffers {
    char  *send_buf = nullptr;
    size_t send_cap = 0;
    int    send_pinned = 0;
    char  *recv_buf = nullptr;
    size_t recv_cap = 0;
    int    recv_pinned = 0;
    /* Reusable device-only staging buffers for host-staged MPI (never passed to MPI, so
     * superseded blocks are freed normally instead of retired until shutdown). */
    char  *d_stage_send_buf = nullptr;
    size_t d_stage_send_cap = 0;
    char  *d_stage_recv_buf = nullptr;
    size_t d_stage_recv_cap = 0;
    /* Device unpack can outlive the MPI requests and the plan that posted them. */
    char  *last_device_recv = nullptr;
};
static GhostPlanBufPool g_plan_bufs;
static char *g_stride_recv_alt = nullptr;
static size_t g_stride_recv_alt_cap = 0;
static GhostStridePlan  g_stride_plan;
static GhostStridePlan  g_corridor_plan;
static constexpr size_t GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES = 64ULL * 1024ULL * 1024ULL;
static constexpr size_t GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES   = 32ULL * 1024ULL * 1024ULL;

static void gx_stride_free_buf(char *&buf, size_t &cap, int &pinned)
{
    if(buf) {
        if(pinned) {gizmo_gpu_free_pinned_host(buf);}
        else       {free(buf);}
        buf = nullptr; cap = 0; pinned = 0;
    }
}

static size_t gx_plan_dev_flat_total_cap_bytes(const GhostStridePlan &plan)
{
    size_t tot = 0;
    for(int c = 0; c < 16; c++) {
        tot += (plan.d_send_flat_cap[c] + plan.d_recv_flat_cap[c]) * sizeof(int);
    }
    return tot;
}
static size_t gx_stride_dev_flat_total_cap_bytes(void)
{
    return gx_plan_dev_flat_total_cap_bytes(g_stride_plan) + gx_plan_dev_flat_total_cap_bytes(g_corridor_plan);
}

static int gx_stride_fence_device_safe(int &fenced)
{
    if(fenced) {return 1;}
    try {
        gizmo_gpu_fence_device();
        fenced = 1;
        ghost_plan_device_recv_fenced();
        return 1;
    } catch(...) {
        try { gizmo_gpu_fence_device(); }
        catch(const std::exception &e) {
            char fmsg[256];
            snprintf(fmsg, sizeof(fmsg), "gx_stride_fence_device_safe: recovery fence failed: %s", e.what());
            gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003, "gx_stride_fence_device_safe: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        /* Recovery fence succeeded, so the device is drained and freeing old buffers is safe;
         * still record a controlled stop and return 0 so callers abort any new device allocation. */
        fenced = 1;
        ghost_plan_device_recv_fenced();
        gizmo_request_controlled_stop(90009001, "gx_stride_fence_device_safe: device fence failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 0;
    }
}

static void gx_stride_free_dev_buf(char *&buf, size_t &cap, int &fenced)
{
    if(buf) {
        gx_stride_fence_device_safe(fenced);
        gizmo_gpu_free_mpi_direct(buf);
        buf = nullptr; cap = 0;
    }
}

static int gx_plan_free_dev_flat_class(GhostStridePlan &plan, int c, int &fenced)
{
    int clean = 1;
    plan.dev_flat_built[c] = 0;
    if(plan.d_send_flat[c]) {
        clean &= gx_stride_fence_device_safe(fenced);
        gizmo_gpu_free_device_unfenced(plan.d_send_flat[c]);
        plan.d_send_flat[c] = nullptr;
        plan.d_send_flat_cap[c] = 0;
    }
    if(plan.d_recv_flat[c]) {
        clean &= gx_stride_fence_device_safe(fenced);
        gizmo_gpu_free_device_unfenced(plan.d_recv_flat[c]);
        plan.d_recv_flat[c] = nullptr;
        plan.d_recv_flat_cap[c] = 0;
    }
    return clean;
}

static int gx_stride_ensure_dev_buf(char *&buf, size_t &cap, size_t need, const char *label)
{
    if(need == 0) {return 1;}
    if(need > GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES) {return 0;}
    if(buf && cap >= need) {return 1;}
    if(!gizmo_device_has_room(need, 0.5)) {return 0;}
    return gizmo_gpu_grow_mpi_direct(buf, cap, need, label);
}

static int gx_stride_ensure_stage_dev_buf(char *&buf, size_t &cap, size_t need, const char *label)
{
    if(need == 0) {return 1;}
    if(need > GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES) {return 0;}
    if(buf && cap >= need) {return 1;}
    try {
        size_t want = (cap > 0 && need < cap * 2) ? (cap * 2) : need;
        if(want > GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES) {want = GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES;}
        if(!gizmo_device_has_room(want, 0.5)) {want = need;}
        if(!gizmo_device_has_room(want, 0.5)) {return 0;}
        char *nb = (char *) gizmo_gpu_alloc_device(want, label);
        if(!nb && want > need) {
            want = need;
            nb = (char *) gizmo_gpu_alloc_device(want, label);
        }
        if(!nb) {return 0;}
        if(buf) {
            int fenced = 0;
            if(!gx_stride_fence_device_safe(fenced)) {
                gizmo_gpu_free_device_unfenced(nb);
                return 0;
            }
            gizmo_gpu_free_device_unfenced(buf);
        }
        buf = nb;
        cap = want;
        return 1;
    } catch(...) {
        if(gizmo_controlled_stop_local_reason() == NULL) {
            gizmo_request_controlled_stop(90009001, "gx_stride_ensure_stage_dev_buf: device staging admission failed",
                                          __FILE__, __LINE__, __FUNCTION__);
        }
        return 0;
    }
}

static int gx_plan_ensure_dev_flat(GhostStridePlan &plan, int c_idx, const int *sflat, int tot_send, const int *rflat, int tot_recv)
{
    if(plan.dev_flat_built[c_idx]) {return 1;}
    const size_t ns = (size_t)(tot_send > 0 ? tot_send : 0);
    const size_t nr = (size_t)(tot_recv > 0 ? tot_recv : 0);
    const size_t need_s_bytes = ns * sizeof(int);
    const size_t need_r_bytes = nr * sizeof(int);
    const size_t cur_s_bytes = plan.d_send_flat_cap[c_idx] * sizeof(int);
    const size_t cur_r_bytes = plan.d_recv_flat_cap[c_idx] * sizeof(int);
    const size_t proj_s_bytes = (need_s_bytes > cur_s_bytes) ? need_s_bytes : cur_s_bytes;
    const size_t proj_r_bytes = (need_r_bytes > cur_r_bytes) ? need_r_bytes : cur_r_bytes;
    const size_t cur_c_bytes = cur_s_bytes + cur_r_bytes;
    size_t other_bytes = gx_stride_dev_flat_total_cap_bytes() - cur_c_bytes;
    int fenced = 0;
    if(other_bytes + proj_s_bytes + proj_r_bytes > GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES) {
        for(int c = 0; c < 16; c++) {
            if(&plan == &g_stride_plan && c == c_idx) {continue;}
            if(!g_stride_plan.dev_flat_built[c]) {if(!gx_plan_free_dev_flat_class(g_stride_plan, c, fenced)) {return 0;}}
        }
        for(int c = 0; c < 16; c++) {
            if(&plan == &g_corridor_plan && c == c_idx) {continue;}
            if(!g_corridor_plan.dev_flat_built[c]) {if(!gx_plan_free_dev_flat_class(g_corridor_plan, c, fenced)) {return 0;}}
        }
        other_bytes = gx_stride_dev_flat_total_cap_bytes() - cur_c_bytes;
    }
    if(other_bytes + proj_s_bytes + proj_r_bytes > GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES) {return 0;}
    const size_t add_s = (ns > plan.d_send_flat_cap[c_idx]) ? need_s_bytes : 0;
    const size_t add_r = (nr > plan.d_recv_flat_cap[c_idx]) ? need_r_bytes : 0;
    if(add_s + add_r > 0 && !gizmo_device_has_room(add_s + add_r, 0.5)) {return 0;}
    if(ns > plan.d_send_flat_cap[c_idx]) {
        if(plan.d_send_flat[c_idx]) {
            if(!gx_stride_fence_device_safe(fenced)) {return 0;}
            gizmo_gpu_free_device_unfenced(plan.d_send_flat[c_idx]);
            plan.d_send_flat[c_idx] = nullptr; plan.d_send_flat_cap[c_idx] = 0;
        }
        int *p = (int *) gizmo_gpu_alloc_device(need_s_bytes, "gx_stride_dev_sflat");
        if(!p) {return 0;}
        plan.d_send_flat[c_idx] = p; plan.d_send_flat_cap[c_idx] = ns;
    }
    if(nr > plan.d_recv_flat_cap[c_idx]) {
        if(plan.d_recv_flat[c_idx]) {
            if(!gx_stride_fence_device_safe(fenced)) {return 0;}
            gizmo_gpu_free_device_unfenced(plan.d_recv_flat[c_idx]);
            plan.d_recv_flat[c_idx] = nullptr; plan.d_recv_flat_cap[c_idx] = 0;
        }
        int *p = (int *) gizmo_gpu_alloc_device(need_r_bytes, "gx_stride_dev_rflat");
        if(!p) {return 0;}
        plan.d_recv_flat[c_idx] = p; plan.d_recv_flat_cap[c_idx] = nr;
    }
    struct gizmo_gpu_copy_region regs[2];
    int nreg = 0;
    if(ns > 0) {regs[nreg++] = {plan.d_send_flat[c_idx], sflat, need_s_bytes};}
    if(nr > 0) {regs[nreg++] = {plan.d_recv_flat[c_idx], rflat, need_r_bytes};}
    if(nreg > 0) {
        if(!gizmo_gpu_copy_to_device_staged_batch(regs, nreg)) {return 0;}
        ghost_plan_device_recv_fenced();
    }
    plan.dev_flat_built[c_idx] = 1;
    return 1;
}
static int gx_stride_ensure_dev_flat(int c_idx, const int *sflat, int tot_send, const int *rflat, int tot_recv)
{
    return gx_plan_ensure_dev_flat(g_stride_plan, c_idx, sflat, tot_send, rflat, tot_recv);
}

static int gx_stride_ensure_buf(char *&buf, size_t &cap, int &pinned, size_t need, const char *label)
{
    const size_t req = (need > 0) ? need : 1;
    if(buf && cap >= req) {return 1;}
    gx_stride_free_buf(buf, cap, pinned);
    size_t alloc_sz = req;
    if(alloc_sz <= GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES) {
        char *p = (char *) gizmo_gpu_alloc_pinned_host(alloc_sz, label);
        if(p) {buf = p; cap = alloc_sz; pinned = 1; return 1;}
    }
    char *p = (char *) malloc(alloc_sz);
    if(!p) {return 0;}
    buf = p; cap = alloc_sz; pinned = 0;
    return 1;
}

static inline int gx_floor_log2_pos(int k)
{
    int l = 0;
    while(k > 1) {k >>= 1; l++;}
    return l;
}
} /* anonymous namespace */

void ghost_plan_device_recv_fenced(void)
{
    g_plan_bufs.last_device_recv = nullptr;
}

static size_t gx_plan_flat_class_cap_bytes(const GhostStridePlan &plan, int c)
{
    return (plan.send_flat[c].capacity() + plan.recv_flat[c].capacity()
            + plan.send_peer_off[c].capacity() + plan.recv_peer_off[c].capacity()) * sizeof(int);
}

static size_t gx_stride_flat_total_cap_bytes(void)
{
    size_t tot = 0;
    for(int c = 0; c < 16; c++) {
        tot += gx_plan_flat_class_cap_bytes(g_stride_plan, c) + gx_plan_flat_class_cap_bytes(g_corridor_plan, c);
    }
    return tot;
}

static void gx_plan_flat_release_class(GhostStridePlan &plan, int c)
{
    plan.flat_built[c] = 0;
    std::vector<int>().swap(plan.send_flat[c]);
    std::vector<int>().swap(plan.recv_flat[c]);
    std::vector<int>().swap(plan.send_peer_off[c]);
    std::vector<int>().swap(plan.recv_peer_off[c]);
}

static void gx_plan_clear_single(GhostStridePlan &plan, int &dev_fenced)
{
    if(plan.async_prepared) {
        (void)ghost_refresh_stride_plan_begin_async(plan.async_c_idx, plan.async_rb, 1);
    }
    if(plan.async_pending) {
        if(plan.async_n_req > 0 && !plan.reqs.empty()) {
            MPI_Waitall(plan.async_n_req, plan.reqs.data(), plan.statuses.data());
        }
        plan.async_pending = 0;
        plan.async_n_req = 0;
        plan.async_n_recv_req = 0;
        plan.async_tot_recv = 0;
        plan.async_local_aborted = 0;
    }
    plan.valid = 0;
    plan.n_classes = 0;
    plan.epoch = 0;
    plan.built_ti = -1;
    plan.max_rec_bytes = 0;
    plan.seq = 0;
    plan.peers.clear();
    plan.send_slots.clear();
    plan.recv_slots.clear();
    const size_t flat_cap_bytes = gx_stride_flat_total_cap_bytes();
    for(int c = 0; c < 16; c++) {
        if(flat_cap_bytes > GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES) {
            gx_plan_flat_release_class(plan, c);
        } else {
            plan.flat_built[c] = 0;
            plan.send_flat[c].clear();
            plan.recv_flat[c].clear();
            plan.send_peer_off[c].clear();
            plan.recv_peer_off[c].clear();
        }
    }
    const size_t dev_flat_cap_bytes = gx_stride_dev_flat_total_cap_bytes();
    for(int c = 0; c < 16; c++) {
        if(dev_flat_cap_bytes > GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES) {
            gx_plan_free_dev_flat_class(plan, c, dev_fenced);
        } else {
            plan.dev_flat_built[c] = 0;
        }
    }
}

void ghost_corridor_plan_clear(void)
{
    int dev_fenced = 0;
    gx_plan_clear_single(g_corridor_plan, dev_fenced);
    if(!g_stride_plan.valid) {
        if(g_plan_bufs.send_cap > GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES) {
            gx_stride_free_buf(g_plan_bufs.send_buf, g_plan_bufs.send_cap, g_plan_bufs.send_pinned);
        }
        if(g_plan_bufs.recv_cap > GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES) {
            gx_stride_free_buf(g_plan_bufs.recv_buf, g_plan_bufs.recv_cap, g_plan_bufs.recv_pinned);
        }
    }
}

void ghost_refresh_stride_plan_clear(void)
{
    int dev_fenced = 0;
    gx_plan_clear_single(g_stride_plan, dev_fenced);
    /* Keep host staging while the corridor plan is active across level_assign. */
    if(!g_corridor_plan.valid) {
        if(g_plan_bufs.send_cap > GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES) {
            gx_stride_free_buf(g_plan_bufs.send_buf, g_plan_bufs.send_cap, g_plan_bufs.send_pinned);
        }
        if(g_plan_bufs.recv_cap > GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES) {
            gx_stride_free_buf(g_plan_bufs.recv_buf, g_plan_bufs.recv_cap, g_plan_bufs.recv_pinned);
        }
    }
}

int ghost_refresh_stride_plan_gpu_direct_ready(void)
{
    return (g_stride_plan.valid && gizmo_mpi_gpu_direct_enabled() != 0
            && g_stride_plan.epoch == g_ghost_provenance_epoch
            && g_ghost_pool_current_ti == All.Ti_Current) ? 1 : 0;
}

static void gx_plan_release_single(GhostStridePlan &plan, int &dev_fenced)
{
    for(int c = 0; c < 16; c++) {gx_plan_free_dev_flat_class(plan, c, dev_fenced);}
    std::vector<GhostStridePeer>().swap(plan.peers);
    std::vector<int>().swap(plan.send_slots);
    std::vector<int>().swap(plan.recv_slots);
    for(int c = 0; c < 16; c++) {gx_plan_flat_release_class(plan, c);}
    std::vector<MPI_Request>().swap(plan.reqs);
    std::vector<MPI_Status>().swap(plan.statuses);
}

extern "C" int ghost_device_staging_trim_if_idle(void)
{
    if(g_ghost_mpi_buffers_in_use) {return 0;}
    int dev_fenced = 0, trimmed = 0;
    auto ensure_fenced = [&]() -> bool {
        if(dev_fenced) {return true;}
        try {gizmo_gpu_fence_device();}
        catch(...) {
            gizmo_request_controlled_stop(7711, "ghost_device_staging_trim_if_idle: device fence failed",
                                          __FILE__, __LINE__, __FUNCTION__);
            return false;
        }
        dev_fenced = 1;
        return true;
    };
    /* Only reclaim plain device buffers (never MPI-exposed wire buffers mid-run:
     * Cray GTL caches intra-node IPC mappings by VA). */
    for(GxMpiBuffers *pool : {&g_forward_mpi_bufs, &g_forward_coherent_bufs, static_cast<GxMpiBuffers *>(&g_plan_bufs)}) {
        if(pool == &g_plan_bufs && (g_stride_plan.async_prepared || g_stride_plan.async_pending)) {continue;}
        if(pool == &g_forward_coherent_bufs && (pool->d_send_buf || pool->d_recv_buf)) {
            if(!ensure_fenced()) {return trimmed;}
            trimmed = 1;
            if(pool->d_send_buf) {gizmo_gpu_free_device_unfenced(pool->d_send_buf); pool->d_send_buf = nullptr; pool->d_send_cap = 0;}
            if(pool->d_recv_buf) {gizmo_gpu_free_device_unfenced(pool->d_recv_buf); pool->d_recv_buf = nullptr; pool->d_recv_cap = 0;}
        }
        if(pool->d_send_slots || pool->d_recv_slots) {
            if(!ensure_fenced()) {return trimmed;}
            trimmed = 1;
            if(pool->d_send_slots) {gizmo_gpu_free_device_unfenced(pool->d_send_slots); pool->d_send_slots = nullptr; pool->d_send_slots_cap = 0;}
            if(pool->d_recv_slots) {gizmo_gpu_free_device_unfenced(pool->d_recv_slots); pool->d_recv_slots = nullptr; pool->d_recv_slots_cap = 0;}
        }
        if(pool == &g_plan_bufs && (g_plan_bufs.d_stage_send_buf || g_plan_bufs.d_stage_recv_buf)) {
            if(!ensure_fenced()) {return trimmed;}
            trimmed = 1;
            if(g_plan_bufs.d_stage_send_buf) {gizmo_gpu_free_device_unfenced(g_plan_bufs.d_stage_send_buf); g_plan_bufs.d_stage_send_buf = nullptr; g_plan_bufs.d_stage_send_cap = 0;}
            if(g_plan_bufs.d_stage_recv_buf) {gizmo_gpu_free_device_unfenced(g_plan_bufs.d_stage_recv_buf); g_plan_bufs.d_stage_recv_buf = nullptr; g_plan_bufs.d_stage_recv_cap = 0;}
        }
    }
    return trimmed;
}

int ghost_mpi_buffers_trim_if_idle(void)
{
    if(g_ghost_mpi_buffers_in_use) {return 0;}
    int dev_fenced = 0, trimmed = ghost_device_staging_trim_if_idle();
    for(GxMpiBuffers *pool : {&g_forward_mpi_bufs, static_cast<GxMpiBuffers *>(&g_plan_bufs)}) {
        if(pool == &g_plan_bufs && (g_stride_plan.async_prepared || g_stride_plan.async_pending)) {continue;}
        trimmed |= (pool->d_send_buf || pool->d_recv_buf) ? 1 : 0;
        gx_stride_free_dev_buf(pool->d_send_buf, pool->d_send_cap, dev_fenced);
        gx_stride_free_dev_buf(pool->d_recv_buf, pool->d_recv_cap, dev_fenced);
    }
    return trimmed;
}

void ghost_refresh_stride_plan_release_all(void)
{
    ghost_refresh_stride_plan_clear();
    ghost_corridor_plan_clear();
    gx_stride_free_buf(g_plan_bufs.send_buf, g_plan_bufs.send_cap, g_plan_bufs.send_pinned);
    gx_stride_free_buf(g_plan_bufs.recv_buf, g_plan_bufs.recv_cap, g_plan_bufs.recv_pinned);
    int dev_fenced = 0;
    ghost_mpi_buffers_trim_if_idle();
    gx_stride_free_dev_buf(g_stride_recv_alt, g_stride_recv_alt_cap, dev_fenced);
    gx_plan_release_single(g_stride_plan, dev_fenced);
    gx_plan_release_single(g_corridor_plan, dev_fenced);
}

static int gx_plan_build_host_flat_range(GhostStridePlan &plan, int flat_idx, int lo, int hi)
{
    if(plan.flat_built[flat_idx]) {return 1;}
    const int n_peers = (int)plan.peers.size();
    const int *sslots = plan.send_slots.data();
    const int *rslots = plan.recv_slots.data();
    int ts = 0, tr = 0;
    for(int p = 0; p < n_peers; p++) {
        const GhostStridePeer &pe = plan.peers[(size_t)p];
        const int sb = (lo > 0) ? pe.send_end[lo - 1] : 0;
        const int rb_i = (lo > 0) ? pe.recv_end[lo - 1] : 0;
        ts += pe.send_end[hi] - sb;
        tr += pe.recv_end[hi] - rb_i;
    }
    const size_t need_flat_bytes = ((size_t)ts + (size_t)tr + 2 * ((size_t)n_peers + 1)) * sizeof(int);
    size_t other_cap_bytes = gx_stride_flat_total_cap_bytes() - gx_plan_flat_class_cap_bytes(plan, flat_idx);
    if(other_cap_bytes + need_flat_bytes > GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES) {
        for(int c = 0; c < 16; c++) {
            if(&plan == &g_stride_plan && c == flat_idx) {continue;}
            if(!g_stride_plan.flat_built[c]) {gx_plan_flat_release_class(g_stride_plan, c);}
        }
        for(int c = 0; c < 16; c++) {
            if(&plan == &g_corridor_plan && c == flat_idx) {continue;}
            if(!g_corridor_plan.flat_built[c]) {gx_plan_flat_release_class(g_corridor_plan, c);}
        }
        other_cap_bytes = gx_stride_flat_total_cap_bytes() - gx_plan_flat_class_cap_bytes(plan, flat_idx);
    }
    if(other_cap_bytes + need_flat_bytes > GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES) {return 0;}
    try {
        auto &soff = plan.send_peer_off[flat_idx];
        auto &roff = plan.recv_peer_off[flat_idx];
        soff.resize((size_t)n_peers + 1);
        roff.resize((size_t)n_peers + 1);
        int run_s = 0, run_r = 0;
        for(int p = 0; p < n_peers; p++) {
            const GhostStridePeer &pe = plan.peers[(size_t)p];
            const int sb = (lo > 0) ? pe.send_end[lo - 1] : 0;
            const int rb_i = (lo > 0) ? pe.recv_end[lo - 1] : 0;
            soff[(size_t)p] = run_s; run_s += (pe.send_end[hi] - sb);
            roff[(size_t)p] = run_r; run_r += (pe.recv_end[hi] - rb_i);
        }
        soff[(size_t)n_peers] = run_s;
        roff[(size_t)n_peers] = run_r;
        auto &sflat = plan.send_flat[flat_idx];
        auto &rflat = plan.recv_flat[flat_idx];
        sflat.resize((size_t)ts);
        rflat.resize((size_t)tr);
        if(gx_stride_flat_total_cap_bytes() > GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES) {
            soff.shrink_to_fit(); roff.shrink_to_fit(); sflat.shrink_to_fit(); rflat.shrink_to_fit();
        }
        if(gx_stride_flat_total_cap_bytes() <= GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n_peers >= 4 && (ts + tr) >= 2048)
#endif
            for(int p = 0; p < n_peers; p++) {
                const GhostStridePeer &pe = plan.peers[(size_t)p];
                const int sb = (lo > 0) ? pe.send_end[lo - 1] : 0;
                const int rb_i = (lo > 0) ? pe.recv_end[lo - 1] : 0;
                const int ns = pe.send_end[hi] - sb;
                if(ns > 0) {memcpy(sflat.data() + soff[(size_t)p], sslots + pe.send_base + sb, (size_t)ns * sizeof(int));}
                const int nr = pe.recv_end[hi] - rb_i;
                if(nr > 0) {memcpy(rflat.data() + roff[(size_t)p], rslots + pe.recv_base + rb_i, (size_t)nr * sizeof(int));}
            }
            plan.flat_built[flat_idx] = 1;
            return 1;
        }
        gx_plan_flat_release_class(plan, flat_idx);
    } catch(const std::bad_alloc &) {
        gx_plan_flat_release_class(plan, flat_idx);
    }
    return 0;
}

static int gx_stride_build_host_flat_class(int c_idx)
{
    return gx_plan_build_host_flat_range(g_stride_plan, c_idx, 0, c_idx);
}

void ghost_refresh_stride_plan_preupload_device(void)
{
    if(!g_stride_plan.valid || g_stride_plan.peers.empty() || gizmo_mpi_gpu_direct_enabled() == 0
       || g_stride_plan.async_prepared || g_stride_plan.async_pending) {return;}
    if(gizmo_controlled_stop_local_reason() != NULL) {return;}
    const int n_cls = g_stride_plan.n_classes;
    const int n_peers = (int)g_stride_plan.peers.size();
    if(n_cls <= 0 || n_cls > 16) {return;}
    const GxMpiBufferUse wire_use;

    /* Eagerly flatten all stride classes on host and batch-upload their device slot maps
     * in ONE gizmo_gpu_copy_to_device_staged_batch() call, eliminating per-class lazy upload
     * fences during mid-substep ghost exchanges. Invoked only after compact GPU-direct
     * transport admission so host-only/non-compact steps pay zero device allocation or H2D sync.
     * Strictly accounts all 16 classes against GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES and
     * gizmo_device_has_room; any overflow falls back cleanly to lazy gx_stride_ensure_dev_flat(). */
    for(int c = 0; c < n_cls; c++) {
        (void)gx_stride_build_host_flat_class(c);
    }
    auto compute_budget = [&](size_t &proj_total_out, size_t &add_dev_out, int &n_ready_out) {
        size_t proj = gx_stride_dev_flat_total_cap_bytes();
        size_t add  = 0;
        int n_ready = 0;
        for(int c = 0; c < n_cls; c++) {
            if(!g_stride_plan.flat_built[c] || g_stride_plan.dev_flat_built[c]) {continue;}
            const size_t ns = (size_t)g_stride_plan.send_peer_off[c][(size_t)n_peers];
            const size_t nr = (size_t)g_stride_plan.recv_peer_off[c][(size_t)n_peers];
            const size_t sb = ns * sizeof(int), rb = nr * sizeof(int);
            const size_t cur_sb = g_stride_plan.d_send_flat_cap[c] * sizeof(int);
            const size_t cur_rb = g_stride_plan.d_recv_flat_cap[c] * sizeof(int);
            if(ns > g_stride_plan.d_send_flat_cap[c]) {proj = proj - cur_sb + sb; add += sb;}
            if(nr > g_stride_plan.d_recv_flat_cap[c]) {proj = proj - cur_rb + rb; add += rb;}
            n_ready++;
        }
        proj_total_out = proj;
        add_dev_out    = add;
        n_ready_out    = n_ready;
    };
    size_t proj_tot_bytes = 0, add_dev_bytes = 0;
    int n_ready_cls = 0;
    compute_budget(proj_tot_bytes, add_dev_bytes, n_ready_cls);
    if(n_ready_cls == 0) {return;}
    int fenced = 0;
    if(proj_tot_bytes > GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES) {
        /* Reclaim retained device maps from any out-of-range or unbuilt class before declining. */
        for(int c = 0; c < 16; c++) {
            if(c >= n_cls || !g_stride_plan.flat_built[c]) {
                if(!gx_plan_free_dev_flat_class(g_stride_plan, c, fenced)) {return;}
            }
        }
        compute_budget(proj_tot_bytes, add_dev_bytes, n_ready_cls);
    }
    if(proj_tot_bytes > GIZMO_STRIDE_PLAN_FLAT_CAP_BYTES) {return;}
    if(add_dev_bytes > 0 && !gizmo_device_has_room(add_dev_bytes, 0.5)) {return;}

    struct gizmo_gpu_copy_region regs[32];
    int nreg = 0;
    int uploaded_cls[16] = {0};
    for(int c = 0; c < n_cls; c++) {
        if(!g_stride_plan.flat_built[c] || g_stride_plan.dev_flat_built[c]) {continue;}
        const size_t ns = (size_t)g_stride_plan.send_peer_off[c][(size_t)n_peers];
        const size_t nr = (size_t)g_stride_plan.recv_peer_off[c][(size_t)n_peers];
        if(ns > g_stride_plan.d_send_flat_cap[c]) {
            if(g_stride_plan.d_send_flat[c]) {
                if(!gx_stride_fence_device_safe(fenced)) {return;}
                gizmo_gpu_free_device_unfenced(g_stride_plan.d_send_flat[c]);
                g_stride_plan.d_send_flat[c] = nullptr; g_stride_plan.d_send_flat_cap[c] = 0;
            }
            int *p = (int *)gizmo_gpu_alloc_device(ns * sizeof(int), "gx_stride_dev_sflat");
            if(!p) {return;}
            g_stride_plan.d_send_flat[c] = p; g_stride_plan.d_send_flat_cap[c] = ns;
        }
        if(nr > g_stride_plan.d_recv_flat_cap[c]) {
            if(g_stride_plan.d_recv_flat[c]) {
                if(!gx_stride_fence_device_safe(fenced)) {return;}
                gizmo_gpu_free_device_unfenced(g_stride_plan.d_recv_flat[c]);
                g_stride_plan.d_recv_flat[c] = nullptr; g_stride_plan.d_recv_flat_cap[c] = 0;
            }
            int *p = (int *)gizmo_gpu_alloc_device(nr * sizeof(int), "gx_stride_dev_rflat");
            if(!p) {return;}
            g_stride_plan.d_recv_flat[c] = p; g_stride_plan.d_recv_flat_cap[c] = nr;
        }
        if(ns > 0) {regs[nreg++] = {g_stride_plan.d_send_flat[c], g_stride_plan.send_flat[c].data(), ns * sizeof(int)};}
        if(nr > 0) {regs[nreg++] = {g_stride_plan.d_recv_flat[c], g_stride_plan.recv_flat[c].data(), nr * sizeof(int)};}
        uploaded_cls[c] = 1;
    }
    if(nreg > 0 && !gizmo_gpu_copy_to_device_staged_batch(regs, nreg)) {return;}
    for(int c = 0; c < n_cls; c++) {
        if(uploaded_cls[c]) {g_stride_plan.dev_flat_built[c] = 1;}
    }
    /* Also pre-allocate GPU-direct wire buffers up to the largest built class so
     * mid-substep overlapped exchanges never call hipMalloc/cudaMalloc while kernels run. */
    if(g_stride_plan.max_rec_bytes > 0) {
        int max_send = 0, max_recv = 0;
        for(int c = 0; c < n_cls; c++) {
            if(!g_stride_plan.dev_flat_built[c]) {continue;}
            const int ns = g_stride_plan.send_peer_off[c][(size_t)n_peers];
            const int nr = g_stride_plan.recv_peer_off[c][(size_t)n_peers];
            if(ns > max_send) {max_send = ns;}
            if(nr > max_recv) {max_recv = nr;}
        }
        if(max_send > 0) {
            (void)gx_stride_ensure_dev_buf(g_plan_bufs.d_send_buf, g_plan_bufs.d_send_cap,
                                           (size_t)max_send * g_stride_plan.max_rec_bytes, "gx_stride_dev_sbuf");
        }
        if(max_recv > 0 && gizmo_controlled_stop_local_reason() == NULL) {
            (void)gx_stride_ensure_dev_buf(g_plan_bufs.d_recv_buf, g_plan_bufs.d_recv_cap,
                                           (size_t)max_recv * g_stride_plan.max_rec_bytes, "gx_stride_dev_rbuf");
#if defined(TRANSPORT_SUBCYCLE_CELL_LEVELS) && !defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS)
            (void)gx_stride_ensure_dev_buf(g_stride_recv_alt, g_stride_recv_alt_cap,
                                           (size_t)max_recv * g_stride_plan.max_rec_bytes, "gx_stride_dev_rbuf_alt");
#endif
        }
    }
}

int ghost_refresh_stride_plan_build(const int *slot_stride, int slot_stride_len,
                                    int n_classes, size_t max_rec_bytes)
{
    ghost_refresh_stride_plan_clear();
    if(NTask <= 1) {return 0;}
    int local_ok = 1;
    if(n_classes <= 0 || n_classes > 16 || max_rec_bytes == 0 || !slot_stride || slot_stride_len <= 0) {
        local_ok = 0;
    } else if(NumPart_before_ghost < 0 || !ghost_send_home_idx || !ghost_wb_send_count || !ghost_wb_send_disp
              || !ghost_wb_recv_count || !ghost_wb_recv_disp || g_ghost_pool_current_ti != All.Ti_Current) {
        local_ok = 0;
    } else {
        long long send_tot = 0, recv_tot = 0;
        for(int t = 0; t < NTask; t++) {send_tot += ghost_wb_send_count[t]; recv_tot += ghost_wb_recv_count[t];}
        if(NumPart != NumPart_before_ghost + NumGhostParticles
           || recv_tot != (long long)NumGhostParticles
           || send_tot != (long long)ghost_send_home_count) {
            local_ok = 0;
        }
    }

    std::vector<GhostStridePeer> peers;
    std::vector<int> send_slots, recv_slots;
    if(local_ok) {
        try {
            /* Phase 1: reuse cached g_active_peers (zero O(NTask) scan), then count histograms in parallel. */
            std::vector<int> cand_peers;
            if(g_active_peers_valid) {
                cand_peers = g_active_peers;
            } else {
                cand_peers.reserve((size_t)NTask);
                for(int t = 0; t < NTask; t++) {
                    if(ghost_wb_send_count[t] > 0 || ghost_wb_recv_count[t] > 0) {cand_peers.push_back(t);}
                }
            }
            const int n_cand = (int)cand_peers.size();
            struct PeerCounts { int s_cnt[16]; int r_cnt[16]; int s_tot; int r_tot; int active; };
            std::vector<PeerCounts> pc((size_t)n_cand);
            int overflow_flag = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) reduction(|:overflow_flag) if(n_cand >= 4 && (ghost_send_home_count + NumGhostParticles) >= 2048)
#endif
            for(int pi = 0; pi < n_cand; pi++) {
                const int t = cand_peers[(size_t)pi];
                const int sc = ghost_wb_send_count[t], rc_t = ghost_wb_recv_count[t];
                const int sd = ghost_wb_send_disp[t],  rd   = ghost_wb_recv_disp[t];
                PeerCounts &out = pc[(size_t)pi];
                for(int c = 0; c < 16; c++) {out.s_cnt[c] = 0; out.r_cnt[c] = 0;}
                int s_tot_p = 0, r_tot_p = 0;
                for(int k = 0; k < sc; k++) {
                    const int j = ghost_send_home_idx[sd + k];
                    const int st = (j >= 0 && j < slot_stride_len) ? slot_stride[j] : 0;
                    if(st > 0) {
                        int c = gx_floor_log2_pos(st);
                        if(c >= n_classes) {c = n_classes - 1;}
                        out.s_cnt[c]++; s_tot_p++;
                    }
                }
                for(int k = 0; k < rc_t; k++) {
                    const int g = NumPart_before_ghost + rd + k;
                    const int st = (g >= 0 && g < slot_stride_len) ? slot_stride[g] : 0;
                    if(st > 0) {
                        int c = gx_floor_log2_pos(st);
                        if(c >= n_classes) {c = n_classes - 1;}
                        out.r_cnt[c]++; r_tot_p++;
                    }
                }
                out.s_tot = s_tot_p; out.r_tot = r_tot_p;
                out.active = (s_tot_p > 0 || r_tot_p > 0) ? 1 : 0;
                if((size_t)s_tot_p > (size_t)INT_MAX / max_rec_bytes
                   || (size_t)r_tot_p > (size_t)INT_MAX / max_rec_bytes) {
                    overflow_flag |= 1;
                }
            }
            if(overflow_flag) {local_ok = 0;}
            int tot_s = 0, tot_r = 0;
            if(local_ok) {
                peers.reserve((size_t)n_cand);
                for(int pi = 0; pi < n_cand; pi++) {
                    if(!pc[(size_t)pi].active) {continue;}
                    GhostStridePeer P_ent;
                    P_ent.peer = cand_peers[(size_t)pi];
                    P_ent.send_base = tot_s;
                    P_ent.recv_base = tot_r;
                    int s_run = 0, r_run = 0;
                    for(int c = 0; c < n_classes; c++) {
                        s_run += pc[(size_t)pi].s_cnt[c]; P_ent.send_end[c] = s_run;
                        r_run += pc[(size_t)pi].r_cnt[c]; P_ent.recv_end[c] = r_run;
                    }
                    for(int c = n_classes; c < 16; c++) {P_ent.send_end[c] = s_run; P_ent.recv_end[c] = r_run;}
                    tot_s += pc[(size_t)pi].s_tot;
                    tot_r += pc[(size_t)pi].r_tot;
                    peers.push_back(P_ent);
                }
                send_slots.resize((size_t)tot_s);
                recv_slots.resize((size_t)tot_r);
                const int n_act_peers = (int)peers.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) if(n_act_peers >= 4 && (tot_s + tot_r) >= 2048)
#endif
                for(int p = 0; p < n_act_peers; p++) {
                    const GhostStridePeer &P_ent = peers[(size_t)p];
                    const int t = P_ent.peer;
                    const int sc = ghost_wb_send_count[t], rc_t = ghost_wb_recv_count[t];
                    const int sd = ghost_wb_send_disp[t],  rd   = ghost_wb_recv_disp[t];
                    int s_off[16], r_off[16];
                    for(int c = 0; c < n_classes; c++) {
                        s_off[c] = P_ent.send_base + ((c > 0) ? P_ent.send_end[c - 1] : 0);
                        r_off[c] = P_ent.recv_base + ((c > 0) ? P_ent.recv_end[c - 1] : 0);
                    }
                    for(int k = 0; k < sc; k++) {
                        const int j = ghost_send_home_idx[sd + k];
                        const int st = (j >= 0 && j < slot_stride_len) ? slot_stride[j] : 0;
                        if(st > 0) {
                            int c = gx_floor_log2_pos(st);
                            if(c >= n_classes) {c = n_classes - 1;}
                            send_slots[(size_t)s_off[c]++] = j;
                        }
                    }
                    for(int k = 0; k < rc_t; k++) {
                        const int g = NumPart_before_ghost + rd + k;
                        const int st = (g >= 0 && g < slot_stride_len) ? slot_stride[g] : 0;
                        if(st > 0) {
                            int c = gx_floor_log2_pos(st);
                            if(c >= n_classes) {c = n_classes - 1;}
                            recv_slots[(size_t)r_off[c]++] = g;
                        }
                    }
                }
                const size_t sb = (size_t)tot_s * max_rec_bytes;
                const size_t rb = (size_t)tot_r * max_rec_bytes;
                const size_t cap_lim = (FreeBytes > 0) ? (size_t)(FreeBytes / 2) : (size_t)(256ULL << 20);
                if(sb + rb > cap_lim) {
                    local_ok = 0;
                } else {
                    if(!gx_stride_ensure_buf(g_plan_bufs.send_buf, g_plan_bufs.send_cap, g_plan_bufs.send_pinned, sb, "gx_stride_send_buf")
                       || !gx_stride_ensure_buf(g_plan_bufs.recv_buf, g_plan_bufs.recv_cap, g_plan_bufs.recv_pinned, rb, "gx_stride_recv_buf")) {
                        local_ok = 0;
                    } else {
                        g_stride_plan.reqs.resize(2 * peers.size() + 1);
                        g_stride_plan.statuses.resize(2 * peers.size() + 1);
                    }
                }
            }
        } catch(const std::bad_alloc &) {
            local_ok = 0;
        }
    }

    int all_ok = 0;
    MPI_Allreduce(&local_ok, &all_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!all_ok) {
        ghost_refresh_stride_plan_clear();
        return 0;
    }
    g_stride_plan.peers.swap(peers);
    g_stride_plan.send_slots.swap(send_slots);
    g_stride_plan.recv_slots.swap(recv_slots);
    g_stride_plan.valid = 1;
    g_stride_plan.n_classes = n_classes;
    g_stride_plan.epoch = g_ghost_provenance_epoch;
    g_stride_plan.built_ti = All.Ti_Current;
    g_stride_plan.max_rec_bytes = max_rec_bytes;
    g_stride_plan.seq = 0;
    return 1;
}

static int gx_plan_run_impl(GhostStridePlan &plan, const struct ghost_compact_record *rec,
                            int lo, int hi, int flat_idx, int tag_base)
{
    if(!plan.valid || g_stride_plan.async_prepared || g_stride_plan.async_pending || !rec || rec->bytes == 0
       || rec->bytes > plan.max_rec_bytes
       || plan.epoch != g_ghost_provenance_epoch
       || plan.built_ti != All.Ti_Current) {
        return 0;
    }
    const int n_peers = (int)plan.peers.size();
    const int tag = tag_base + (int)(plan.seq++ & 63u);
    if(n_peers == 0) {
        if(rec->unpack_batch && rec->unpack_batch(NULL, NULL, 0, rec->bytes)) {return 1;}
        ghost_refresh_make_device_visible(NumPart_before_ghost, NumGhostParticles);
        return 1;
    }
    const size_t rb = rec->bytes;
    const int *sslots = plan.send_slots.data();
    const int *rslots = plan.recv_slots.data();
    MPI_Request *reqs = plan.reqs.data();
    MPI_Status *statuses = plan.statuses.data();
    int n_req = 0;
    int n_recv_req = 0;
    bool local_aborted = (gizmo_controlled_stop_local_reason() != NULL);

    /* Lazily flatten slot indices for [lo..hi] into slot flat_idx. */
    if(!plan.flat_built[flat_idx]) {
        (void)gx_plan_build_host_flat_range(plan, flat_idx, lo, hi);
    }

    if(plan.flat_built[flat_idx]) {
        const GxMpiBufferUse wire_use;
        const auto &soff = plan.send_peer_off[flat_idx];
        const auto &roff = plan.recv_peer_off[flat_idx];
        const int tot_send = soff[(size_t)n_peers];
        const int tot_recv = roff[(size_t)n_peers];
        const int *sflat = plan.send_flat[flat_idx].data();
        const int *rflat = plan.recv_flat[flat_idx].data();

        /* Optional portable GPU-direct MPI path, plus host-staged GPU pack/unpack when
         * GPU-direct MPI is disabled (e.g. coherent-memory GB200 where host MPI avoids
         * GPU-direct NIC registration overhead while GPU pack/unpack avoids CPU HBM C2C
         * random scatter/gather of 4+ KB CellP structs). Send and recv are independently
         * negotiable per rank because wire bytes are bit-identical across paths. */
        const bool gpu_mpi_on = (gizmo_mpi_gpu_direct_enabled() != 0);
        const bool host_stage_gpu_pack = (!gpu_mpi_on
                                          && gizmo_particle_storage_is_device_resident() != 0);
        bool use_dev_send = (!local_aborted && rec->pack_device != nullptr && tot_send > 0
                             && (gpu_mpi_on || (host_stage_gpu_pack && tot_send >= 256 && g_plan_bufs.send_buf != nullptr))
                             && rec->pack_device(nullptr, nullptr, 0, rb) != 0);
        bool use_dev_recv = (!local_aborted && rec->unpack_device != nullptr && tot_recv > 0
                             && (gpu_mpi_on || (host_stage_gpu_pack && tot_recv >= 256 && g_plan_bufs.recv_buf != nullptr))
                             && rec->unpack_device(nullptr, nullptr, 0, rb, nullptr, -1) != 0);
        if((use_dev_send || use_dev_recv)
           && !gx_plan_ensure_dev_flat(plan, flat_idx, sflat, tot_send, rflat, tot_recv)) {
            use_dev_send = false;
            use_dev_recv = false;
        }
        char *dev_send_buf = nullptr;
        char *dev_recv_buf = nullptr;
        int send_chunk_n = tot_send;
        int recv_chunk_n = tot_recv;
        if(use_dev_send) {
            if(!gpu_mpi_on) {
                const size_t max_rec = (rb > 0 && rb <= GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES)
                    ? (GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES / rb) : 0;
                if(max_rec == 0) {
                    use_dev_send = false;
                } else if((size_t)tot_send > max_rec) {
                    send_chunk_n = (max_rec > (size_t)INT_MAX) ? INT_MAX : (int)max_rec;
                }
            }
        }
        if(use_dev_send) {
            const int ok = gpu_mpi_on
                ? gx_stride_ensure_dev_buf(g_plan_bufs.d_send_buf, g_plan_bufs.d_send_cap,
                                           (size_t)tot_send * rb, "gx_stride_dev_sbuf")
                : gx_stride_ensure_stage_dev_buf(g_plan_bufs.d_stage_send_buf, g_plan_bufs.d_stage_send_cap,
                                                 (size_t)send_chunk_n * rb, "gx_stride_stage_sbuf");
            if(ok) {dev_send_buf = gpu_mpi_on ? g_plan_bufs.d_send_buf : g_plan_bufs.d_stage_send_buf;}
            else   {use_dev_send = false;}
        }
        if(gizmo_controlled_stop_local_reason() != NULL) {
            local_aborted = true;
            use_dev_send = false;
            use_dev_recv = false;
        }
        if(use_dev_recv) {
            if(!gpu_mpi_on) {
                const size_t max_rec = (rb > 0 && rb <= GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES)
                    ? (GIZMO_STRIDE_PLAN_PINNED_CAP_BYTES / rb) : 0;
                if(max_rec == 0) {
                    use_dev_recv = false;
                } else if((size_t)tot_recv > max_rec) {
                    recv_chunk_n = (max_rec > (size_t)INT_MAX) ? INT_MAX : (int)max_rec;
                }
            }
        }
        if(use_dev_recv) {
            const int ok = gpu_mpi_on
                ? gx_stride_ensure_dev_buf(g_plan_bufs.d_recv_buf, g_plan_bufs.d_recv_cap,
                                           (size_t)tot_recv * rb, "gx_stride_dev_rbuf")
                : gx_stride_ensure_stage_dev_buf(g_plan_bufs.d_stage_recv_buf, g_plan_bufs.d_stage_recv_cap,
                                                 (size_t)recv_chunk_n * rb, "gx_stride_stage_rbuf");
            if(ok) {dev_recv_buf = gpu_mpi_on ? g_plan_bufs.d_recv_buf : g_plan_bufs.d_stage_recv_buf;}
            else   {use_dev_recv = false;}
        }
        if(gizmo_controlled_stop_local_reason() != NULL) {
            local_aborted = true;
            use_dev_send = false;
            use_dev_recv = false;
        }
        /* Host staging buffers were pre-reserved at collective build admission for
         * tot_send * max_rec_bytes and tot_recv * max_rec_bytes, so they are always valid
         * and sized for rb <= plan.max_rec_bytes even if a rank aborts locally. */
        char *sbuf = g_plan_bufs.send_buf;
        char *rbuf = g_plan_bufs.recv_buf;

        /* On discrete GPUs, small per-substep MPI transfers pay higher GPU-direct NIC
         * registration/handshake latency than a single batched pinned-host DMA + host MPI.
         * Independently stage small send/recv directions through the pre-reserved pinned host
         * buffers while keeping pack_device/unpack_device on GPU (zero host HBM faults). */
        static constexpr size_t GX_PLAN_HOST_STAGE_MAX_BYTES = 128ULL * 1024ULL;
        const bool discrete_gpu = !gizmo_gpu_memory_is_host_coherent();
        const bool stage_send_host = use_dev_send && (sbuf != nullptr)
                                     && (!gpu_mpi_on
                                         || (discrete_gpu && (g_plan_bufs.send_pinned != 0)
                                             && ((size_t)tot_send * rb <= GX_PLAN_HOST_STAGE_MAX_BYTES)));
        const bool stage_recv_host = use_dev_recv && (rbuf != nullptr)
                                     && (!gpu_mpi_on
                                         || (discrete_gpu && (g_plan_bufs.recv_pinned != 0)
                                             && ((size_t)tot_recv * rb <= GX_PLAN_HOST_STAGE_MAX_BYTES)));

        char *const recv_mpi_buf = (use_dev_recv && !stage_recv_host) ? dev_recv_buf : rbuf;
        const auto post_receives = [&]() {
            for(int p = 0; p < n_peers; p++) {
                const int nr = roff[(size_t)p + 1] - roff[(size_t)p];
                if(nr > 0) {
                    MPI_Irecv(recv_mpi_buf + (size_t)roff[(size_t)p] * rb, (int)((size_t)nr * rb),
                              MPI_BYTE, plan.peers[(size_t)p].peer, tag, MPI_COMM_WORLD, &reqs[n_req++]);
                }
            }
            n_recv_req = n_req;
        };
        /* Post before the pack so peers can start transfers while this rank's
         * GPU is still producing its sends. Delay only for a live buffer reader. */
        const bool recv_busy = (use_dev_recv && !stage_recv_host) && (g_plan_bufs.last_device_recv == recv_mpi_buf);
        if(!recv_busy) {post_receives();}
        if(use_dev_send) {
            if(stage_send_host && send_chunk_n < tot_send) {
                /* Chunk large host-staged packs through the bounded 64 MiB device staging buffer
                 * so multi-hundred-MB refreshes (e.g. pre_hydro_force on 24M+ cell runs) stay on
                 * GPU without extra HBM or CPU C2C strided reads of CellP[]. */
                for(int off = 0; off < tot_send; ) {
                    const int cnt = (tot_send - off < send_chunk_n) ? (tot_send - off) : send_chunk_n;
                    const int pack_rc = rec->pack_device(plan.d_send_flat[flat_idx] + off, dev_send_buf, cnt, rb);
                    if(pack_rc < 0) {
                        use_dev_send = false;
                        local_aborted = true;
                        break;
                    } else if(pack_rc == 0) {
                        use_dev_send = false;
                        break;
                    } else if(!gizmo_gpu_copy_from_device_staged(sbuf + (size_t)off * rb, dev_send_buf, (size_t)cnt * rb)) {
                        use_dev_send = false;
                        local_aborted = true;
                        break;
                    }
                    off += cnt;
                }
            } else if(send_chunk_n < tot_send) {
                /* Defensive guard: never launch a full-size pack into a chunk-sized device buffer. */
                use_dev_send = false;
            } else {
                const int pack_rc = rec->pack_device(plan.d_send_flat[flat_idx], dev_send_buf, tot_send, rb);
                if(pack_rc < 0) {
                    use_dev_send = false;
                    local_aborted = true;
                } else if(pack_rc == 0) {
                    use_dev_send = false;
                } else if(stage_send_host) {
                    if(!gizmo_gpu_copy_from_device_staged(sbuf, dev_send_buf, (size_t)tot_send * rb)) {
                        use_dev_send = false;
                        local_aborted = true;
                    }
                }
            }
        }
        if(recv_busy) {
            if(g_plan_bufs.last_device_recv == recv_mpi_buf) {
                int fenced = 0;
                if(!gx_stride_fence_device_safe(fenced)) {local_aborted = true;}
            }
            post_receives();
        }
        if(gizmo_controlled_stop_local_reason() != NULL) {local_aborted = true;}

        /* Host-pack fallback if !use_dev_send, then post all sends (0 bytes on local_aborted). */
        if(tot_send > 0) {
            if(!local_aborted && !use_dev_send) {
                if(rec->prepare_host_pack) {
                    rec->prepare_host_pack();
                    if(gizmo_controlled_stop_local_reason() != NULL) {local_aborted = true;}
                }
                if(!local_aborted) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, tot_send))
#endif
                    for(int k = 0; k < tot_send; k++) {rec->pack(sflat[k], sbuf + (size_t)k * rb);}
                    if(gizmo_controlled_stop_local_reason() != NULL) {local_aborted = true;}
                }
            }
            static char abort_dummy = 0;
            char *const send_mpi_buf = (!local_aborted && use_dev_send && !stage_send_host) ? dev_send_buf : sbuf;
            for(int p = 0; p < n_peers; p++) {
                const int ns = soff[(size_t)p + 1] - soff[(size_t)p];
                if(ns > 0) {
                    const int nbytes = local_aborted ? 0 : (int)((size_t)ns * rb);
                    void *const ptr = local_aborted ? (void *)&abort_dummy : (void *)(send_mpi_buf + (size_t)soff[(size_t)p] * rb);
                    MPI_Isend(ptr, nbytes, MPI_BYTE,
                              plan.peers[(size_t)p].peer, tag, MPI_COMM_WORLD, &reqs[n_req++]);
                }
            }
        }
        /* Complete the exchange and require an exact byte count before unpacking. */
        if(n_req > 0) {MPI_Waitall(n_req, reqs, statuses);}
        bool peer_aborted = false;
        for(int p = 0, r = 0; p < n_peers && r < n_recv_req; p++) {
            const int nr = roff[(size_t)p + 1] - roff[(size_t)p];
            if(nr == 0) {continue;}
            int got_bytes = 0;
            MPI_Get_count(&statuses[r++], MPI_BYTE, &got_bytes);
            if(got_bytes != (int)((size_t)nr * rb)) {peer_aborted = true;}
        }
        if(local_aborted || peer_aborted) {
            if(peer_aborted && gizmo_controlled_stop_local_reason() == NULL) {
                gizmo_request_controlled_stop(90009004, "ghost_refresh_plan: peer aborted exchange",
                                              __FILE__, __LINE__, __FUNCTION__);
            }
            return 1;
        }
        int host_unp_start = 0;
        if(use_dev_recv) {
            /* A receive-only exchange (or host-staged receive into dev_recv_buf) can follow
             * an unpack from dev_recv_buf without a producer fence. Retire any prior reader
             * before writing dev_recv_buf or replacing the pool's single reader marker. */
            if(g_plan_bufs.last_device_recv) {
                int fenced = 0;
                if(!gx_stride_fence_device_safe(fenced)) {return 1;}
            }
            if(stage_recv_host && recv_chunk_n < tot_recv) {
                bool chunk_all_ok = true;
                for(int off = 0; off < tot_recv; ) {
                    const int cnt = (tot_recv - off < recv_chunk_n) ? (tot_recv - off) : recv_chunk_n;
                    if(off > 0) {
                        (void)rec->unpack_device(nullptr, nullptr, -2, rb, nullptr, -1);
                        if(gizmo_controlled_stop_local_reason() != NULL) {return 1;}
                        int fenced = 0;
                        if(!gx_stride_fence_device_safe(fenced)) {return 1;}
                    }
                    if(!gizmo_gpu_copy_to_device_staged(dev_recv_buf, rbuf + (size_t)off * rb, (size_t)cnt * rb)) {
                        if(gizmo_controlled_stop_local_reason() != NULL) {return 1;}
                        chunk_all_ok = false;
                        break;
                    }
                    if(!rec->unpack_device(plan.d_recv_flat[flat_idx] + off, dev_recv_buf,
                                           cnt, rb, rflat ? (rflat + off) : nullptr, -1)) {
                        if(gizmo_controlled_stop_local_reason() != NULL) {return 1;}
                        chunk_all_ok = false;
                        break;
                    }
                    off += cnt;
                    host_unp_start = off;
                }
                if(chunk_all_ok) {
                    g_plan_bufs.last_device_recv = dev_recv_buf;
                    return 1;
                }
                if(host_unp_start > 0) {
                    (void)rec->unpack_device(nullptr, nullptr, -2, rb, nullptr, -1);
                    if(gizmo_controlled_stop_local_reason() != NULL) {return 1;}
                    int fenced = 0;
                    if(!gx_stride_fence_device_safe(fenced)) {return 1;}
                }
            } else if(recv_chunk_n < tot_recv) {
                /* Defensive guard: never launch a full-size unpack into a chunk-sized device buffer;
                 * fall through to host unpack over [0, tot_recv). */
            } else {
                if(stage_recv_host) {
                    if(!gizmo_gpu_copy_to_device_staged(dev_recv_buf, rbuf, (size_t)tot_recv * rb)) {
                        return 1;
                    }
                }
                if(rec->unpack_device(plan.d_recv_flat[flat_idx], dev_recv_buf,
                                      tot_recv, rb, rflat, flat_idx)) {
                    g_plan_bufs.last_device_recv = dev_recv_buf;
                    return 1;
                }
                if(!stage_recv_host
                   && !gizmo_gpu_copy_from_device_staged(rbuf, dev_recv_buf, (size_t)tot_recv * rb)) {
                    return 1;
                }
            }
        }
        const int rem_recv = tot_recv - host_unp_start;
        if(rem_recv > 0 && rec->unpack_batch
           && rec->unpack_batch(rflat + host_unp_start, rbuf + (size_t)host_unp_start * rb, rem_recv, rb)) {
            return 1;
        }
        if(rem_recv > 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, rem_recv))
#endif
            for(int k = host_unp_start; k < tot_recv; k++) {rec->unpack(rflat[k], rbuf + (size_t)k * rb);}
        }
    } else {
        /* Fallback if flat_built hit the cap or host OOM: per-peer pack/unpack (pre-reserved buffers) */
        int tot_send = 0, tot_recv_fb = 0;
        for(int p = 0; p < n_peers; p++) {
            const GhostStridePeer &pe = plan.peers[(size_t)p];
            const int sb = (lo > 0) ? pe.send_end[lo - 1] : 0;
            const int rb_i = (lo > 0) ? pe.recv_end[lo - 1] : 0;
            tot_send += (pe.send_end[hi] - sb);
            tot_recv_fb += (pe.recv_end[hi] - rb_i);
        }
        char *sbuf = g_plan_bufs.send_buf;
        char *rbuf = g_plan_bufs.recv_buf;
        size_t r_off_b = 0;
        std::vector<int> recv_exp_bytes_fb;
        recv_exp_bytes_fb.reserve((size_t)n_peers);
        for(int p = 0; p < n_peers; p++) {
            const GhostStridePeer &pe = plan.peers[(size_t)p];
            const int rb_i = (lo > 0) ? pe.recv_end[lo - 1] : 0;
            const int nr = pe.recv_end[hi] - rb_i;
            if(nr > 0) {
                const int nbytes = (int)((size_t)nr * rb);
                recv_exp_bytes_fb.push_back(nbytes);
                MPI_Irecv(rbuf + r_off_b, nbytes, MPI_BYTE, pe.peer, tag, MPI_COMM_WORLD, &reqs[n_req++]);
                r_off_b += (size_t)nbytes;
            }
        }
        n_recv_req = n_req;
        if(tot_send > 0) {
            if(!local_aborted && rec->prepare_host_pack) {
                rec->prepare_host_pack();
                if(gizmo_controlled_stop_local_reason() != NULL) {local_aborted = true;}
            }
            static char abort_dummy = 0;
            size_t s_off_b = 0;
            for(int p = 0; p < n_peers; p++) {
                const GhostStridePeer &pe = plan.peers[(size_t)p];
                const int sb = (lo > 0) ? pe.send_end[lo - 1] : 0;
                const int ns = pe.send_end[hi] - sb;
                if(ns <= 0) {continue;}
                char *dst_p = sbuf + s_off_b;
                const int *src_idx = sslots + pe.send_base + sb;
                if(!local_aborted) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(ns >= 256)
#endif
                    for(int k = 0; k < ns; k++) {rec->pack(src_idx[k], dst_p + (size_t)k * rb);}
                    if(gizmo_controlled_stop_local_reason() != NULL) {local_aborted = true;}
                }
                const int nbytes = local_aborted ? 0 : (int)((size_t)ns * rb);
                MPI_Isend(local_aborted ? (void *)&abort_dummy : (void *)dst_p, nbytes, MPI_BYTE, pe.peer, tag, MPI_COMM_WORLD, &reqs[n_req++]);
                s_off_b += (size_t)ns * rb;
            }
        }
        if(n_req > 0) {MPI_Waitall(n_req, reqs, statuses);}
        bool peer_aborted = false;
        for(int r = 0; r < n_recv_req; r++) {
            int got_bytes = 0;
            MPI_Get_count(&statuses[r], MPI_BYTE, &got_bytes);
            if(got_bytes != recv_exp_bytes_fb[(size_t)r]) {peer_aborted = true;}
        }
        if(local_aborted || peer_aborted) {
            if(peer_aborted && gizmo_controlled_stop_local_reason() == NULL) {
                gizmo_request_controlled_stop(90009004, "ghost_refresh_plan: peer aborted exchange",
                                              __FILE__, __LINE__, __FUNCTION__);
            }
            return 1;
        }
        if(rec->unpack_batch) {
            if(tot_recv_fb == 0) {
                if(rec->unpack_batch(NULL, NULL, 0, rb)) {return 1;}
            } else {
                int direct_fb_ok = 0;
                try {
                    std::vector<int> tmp_rflat((size_t)tot_recv_fb);
                    int w_fb = 0;
                    for(int p = 0; p < n_peers; p++) {
                        const GhostStridePeer &pe = plan.peers[(size_t)p];
                        const int rb_i = (lo > 0) ? pe.recv_end[lo - 1] : 0;
                        const int nr = pe.recv_end[hi] - rb_i;
                        if(nr > 0) {
                            memcpy(tmp_rflat.data() + w_fb, rslots + pe.recv_base + rb_i, (size_t)nr * sizeof(int));
                            w_fb += nr;
                        }
                    }
                    direct_fb_ok = rec->unpack_batch(tmp_rflat.data(), rbuf, tot_recv_fb, rb);
                } catch(const std::bad_alloc &) {
                    direct_fb_ok = rec->unpack_batch(NULL, NULL, -1, rb);
                }
                if(direct_fb_ok) {return 1;}
            }
        }
        if(r_off_b > 0) {
            size_t cur_off_b = 0;
            for(int p = 0; p < n_peers; p++) {
                const GhostStridePeer &pe = plan.peers[(size_t)p];
                const int rb_i = (lo > 0) ? pe.recv_end[lo - 1] : 0;
                const int nr = pe.recv_end[hi] - rb_i;
                if(nr <= 0) {continue;}
                const char *src_p = rbuf + cur_off_b;
                const int *dst_idx = rslots + pe.recv_base + rb_i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(nr >= 256)
#endif
                for(int k = 0; k < nr; k++) {rec->unpack(dst_idx[k], src_p + (size_t)k * rb);}
                cur_off_b += (size_t)nr * rb;
            }
        }
    }
    ghost_refresh_make_device_visible(NumPart_before_ghost, NumGhostParticles);
    return 1;
}

int ghost_refresh_stride_plan_run(const struct ghost_compact_record *rec, int max_class)
{
    if(!g_stride_plan.valid) {return 0;}
    const int c_idx = (max_class < 0) ? 0 : ((max_class >= g_stride_plan.n_classes) ? (g_stride_plan.n_classes - 1) : max_class);
    return gx_plan_run_impl(g_stride_plan, rec, 0, c_idx, c_idx, 27400);
}

int ghost_corridor_plan_is_valid(void)
{
    /* Strictly symmetric across all ranks: valid, epoch, and built_ti are set only after
     * ghost_corridor_plan_build()'s collective vote succeeds and cleared only collectively. */
    return (g_corridor_plan.valid
            && !g_stride_plan.async_pending
            && g_corridor_plan.epoch == g_ghost_provenance_epoch
            && g_corridor_plan.built_ti == All.Ti_Current) ? 1 : 0;
}

int ghost_corridor_plan_build(size_t max_rec_bytes)
{
    ghost_corridor_plan_clear();
    if(NTask <= 1) {return 0;}
    int local_ok = 1;
    if(max_rec_bytes == 0 || g_stride_plan.async_pending || NumPart_before_ghost < 0 || !ghost_send_home_idx
       || !ghost_wb_send_count || !ghost_wb_send_disp
       || !ghost_wb_recv_count || !ghost_wb_recv_disp
       || g_ghost_pool_current_ti != All.Ti_Current) {
        local_ok = 0;
    } else if(NumPart != NumPart_before_ghost + NumGhostParticles) {
        local_ok = 0;
    }

    std::vector<GhostStridePeer> peers;
    std::vector<int> send_slots, recv_slots;
    if(local_ok) {
        try {
            std::vector<int> cand_peers;
            if(g_active_peers_valid) {
                cand_peers = g_active_peers;
            } else {
                cand_peers.reserve((size_t)NTask);
                for(int t = 0; t < NTask; t++) {
                    if(ghost_wb_send_count[t] > 0 || ghost_wb_recv_count[t] > 0) {cand_peers.push_back(t);}
                }
            }
            const int n_cand = (int)cand_peers.size();
            struct PeerCounts { int s_cnt[3]; int r_cnt[3]; int s_tot; int r_tot; int active; };
            std::vector<PeerCounts> pc((size_t)n_cand);
            int bad_slot_or_overflow = 0;

            /* GPU in-HBM 1-byte/slot classification avoids reading 1.1 KB P[] structs twice over IF on host. */
            std::vector<unsigned char> gpu_send_cls, gpu_recv_cls;
            int used_gpu_cls = 0;
            const int64_t tot_cls_slots = (int64_t)(ghost_send_home_count > 0 ? ghost_send_home_count : 0)
                                        + (int64_t)(NumGhostParticles > 0 ? NumGhostParticles : 0);
            if(gizmo_particle_storage_is_device_resident() != 0
               && tot_cls_slots > 0 && tot_cls_slots <= (int64_t)INT_MAX
               && gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (int)tot_cls_slots)) {
                gpu_send_cls.resize((size_t)(ghost_send_home_count > 0 ? ghost_send_home_count : 0));
                gpu_recv_cls.resize((size_t)(NumGhostParticles > 0 ? NumGhostParticles : 0));
                int gpu_bad = 0;
                if(gizmo_gpu_classify_corridor_slots(
                       ghost_send_home_idx, ghost_send_home_count,
                       NumPart_before_ghost, NumGhostParticles,
                       gpu_send_cls.empty() ? nullptr : gpu_send_cls.data(),
                       gpu_recv_cls.empty() ? nullptr : gpu_recv_cls.data(),
                       &gpu_bad)) {
                    used_gpu_cls = 1;
                    if(gpu_bad) {bad_slot_or_overflow = 1;}
                } else {
                    gpu_send_cls.clear();
                    gpu_recv_cls.clear();
                }
            }
            const unsigned char *scls_p = used_gpu_cls ? gpu_send_cls.data() : nullptr;
            const unsigned char *rcls_p = used_gpu_cls ? gpu_recv_cls.data() : nullptr;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) reduction(|:bad_slot_or_overflow) if(n_cand >= 4 && (ghost_send_home_count + NumGhostParticles) >= 2048)
#endif
            for(int pi = 0; pi < n_cand; pi++) {
                const int t = cand_peers[(size_t)pi];
                const int sc = ghost_wb_send_count[t], rc_t = ghost_wb_recv_count[t];
                const int sd = ghost_wb_send_disp[t],  rd   = ghost_wb_recv_disp[t];
                PeerCounts &out = pc[(size_t)pi];
                out.s_cnt[0] = out.s_cnt[1] = out.s_cnt[2] = 0;
                out.r_cnt[0] = out.r_cnt[1] = out.r_cnt[2] = 0;
                if(used_gpu_cls) {
                    if(sd < 0 || sc < 0 || (int64_t)sd + (int64_t)sc > (int64_t)ghost_send_home_count
                       || rd < 0 || rc_t < 0 || (int64_t)rd + (int64_t)rc_t > (int64_t)NumGhostParticles) {
                        bad_slot_or_overflow |= 1;
                    } else {
                        for(int k = 0; k < sc; k++) {
                            const unsigned char c = scls_p[sd + k];
                            if(c > 2u) {bad_slot_or_overflow |= 1; break;}
                            out.s_cnt[c]++;
                        }
                        for(int k = 0; k < rc_t; k++) {
                            const unsigned char c = rcls_p[rd + k];
                            if(c > 2u) {bad_slot_or_overflow |= 1; break;}
                            out.r_cnt[c]++;
                        }
                    }
                } else {
                    for(int k = 0; k < sc; k++) {
                        const int j = ghost_send_home_idx[sd + k];
                        if(j < 0 || j >= NumPart_before_ghost) {bad_slot_or_overflow |= 1; break;}
                        const int tb = P[j].TimeBin;
                        if(P[j].Type == 0 && (tb < 0 || tb >= TIMEBINS)) {bad_slot_or_overflow |= 1; break;}
                        const int c = (P[j].Type != 0) ? 2 : (TimeBinActive[tb] ? 0 : 1);
                        out.s_cnt[c]++;
                    }
                    for(int k = 0; k < rc_t; k++) {
                        const int g = NumPart_before_ghost + rd + k;
                        if(g < 0 || g >= NumPart) {bad_slot_or_overflow |= 1; break;}
                        const int tb = P[g].TimeBin;
                        if(P[g].Type == 0 && (tb < 0 || tb >= TIMEBINS)) {bad_slot_or_overflow |= 1; break;}
                        const int c = (P[g].Type != 0) ? 2 : (TimeBinActive[tb] ? 0 : 1);
                        out.r_cnt[c]++;
                    }
                }
                out.s_tot = sc; out.r_tot = rc_t;
                out.active = (sc > 0 || rc_t > 0) ? 1 : 0;
                if((size_t)sc > (size_t)INT_MAX / max_rec_bytes
                   || (size_t)rc_t > (size_t)INT_MAX / max_rec_bytes) {
                    bad_slot_or_overflow |= 1;
                }
            }
            if(bad_slot_or_overflow) {local_ok = 0;}
            int tot_s = 0, tot_r = 0;
            if(local_ok) {
                peers.reserve((size_t)n_cand);
                for(int pi = 0; pi < n_cand; pi++) {
                    if(!pc[(size_t)pi].active) {continue;}
                    GhostStridePeer P_ent;
                    P_ent.peer = cand_peers[(size_t)pi];
                    P_ent.send_base = tot_s;
                    P_ent.recv_base = tot_r;
                    int s_run = 0, r_run = 0;
                    for(int c = 0; c < 3; c++) {
                        s_run += pc[(size_t)pi].s_cnt[c]; P_ent.send_end[c] = s_run;
                        r_run += pc[(size_t)pi].r_cnt[c]; P_ent.recv_end[c] = r_run;
                    }
                    for(int c = 3; c < 16; c++) {P_ent.send_end[c] = s_run; P_ent.recv_end[c] = r_run;}
                    tot_s += pc[(size_t)pi].s_tot;
                    tot_r += pc[(size_t)pi].r_tot;
                    peers.push_back(P_ent);
                }
                send_slots.resize((size_t)tot_s);
                recv_slots.resize((size_t)tot_r);
                const int n_act_peers = (int)peers.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) if(n_act_peers >= 4 && (tot_s + tot_r) >= 2048)
#endif
                for(int p = 0; p < n_act_peers; p++) {
                    const GhostStridePeer &P_ent = peers[(size_t)p];
                    const int t = P_ent.peer;
                    const int sc = ghost_wb_send_count[t], rc_t = ghost_wb_recv_count[t];
                    const int sd = ghost_wb_send_disp[t],  rd   = ghost_wb_recv_disp[t];
                    int s_off[3], r_off[3];
                    for(int c = 0; c < 3; c++) {
                        s_off[c] = P_ent.send_base + ((c > 0) ? P_ent.send_end[c - 1] : 0);
                        r_off[c] = P_ent.recv_base + ((c > 0) ? P_ent.recv_end[c - 1] : 0);
                    }
                    if(used_gpu_cls) {
                        for(int k = 0; k < sc; k++) {
                            send_slots[(size_t)s_off[scls_p[sd + k]]++] = ghost_send_home_idx[sd + k];
                        }
                        for(int k = 0; k < rc_t; k++) {
                            recv_slots[(size_t)r_off[rcls_p[rd + k]]++] = NumPart_before_ghost + rd + k;
                        }
                    } else {
                        for(int k = 0; k < sc; k++) {
                            const int j = ghost_send_home_idx[sd + k];
                            const int c = (P[j].Type != 0) ? 2 : (TimeBinActive[P[j].TimeBin] ? 0 : 1);
                            send_slots[(size_t)s_off[c]++] = j;
                        }
                        for(int k = 0; k < rc_t; k++) {
                            const int g = NumPart_before_ghost + rd + k;
                            const int c = (P[g].Type != 0) ? 2 : (TimeBinActive[P[g].TimeBin] ? 0 : 1);
                            recv_slots[(size_t)r_off[c]++] = g;
                        }
                    }
                }
                /* Pre-reserve host fallback staging buffers BEFORE the collective vote so MPI_Irecv
                 * can never be posted into NULL/undersized storage if a rank aborts mid-exchange. */
                const size_t sb = (size_t)tot_s * max_rec_bytes;
                const size_t rb_need = (size_t)tot_r * max_rec_bytes;
                const size_t cap_lim = (FreeBytes > 0) ? (size_t)(FreeBytes / 2) : (size_t)(256ULL << 20);
                if(sb + rb_need > cap_lim) {
                    local_ok = 0;
                } else if(!gx_stride_ensure_buf(g_plan_bufs.send_buf, g_plan_bufs.send_cap, g_plan_bufs.send_pinned, sb, "gx_stride_send_buf")
                          || !gx_stride_ensure_buf(g_plan_bufs.recv_buf, g_plan_bufs.recv_cap, g_plan_bufs.recv_pinned, rb_need, "gx_stride_recv_buf")) {
                    local_ok = 0;
                } else {
                    g_corridor_plan.reqs.resize(2 * peers.size() + 1);
                    g_corridor_plan.statuses.resize(2 * peers.size() + 1);
                }
            }
        } catch(const std::bad_alloc &) {
            local_ok = 0;
        }
    }

    int all_ok = 0;
    MPI_Allreduce(&local_ok, &all_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!all_ok) {
        ghost_corridor_plan_clear();
        return 0;
    }
    g_corridor_plan.peers.swap(peers);
    g_corridor_plan.send_slots.swap(send_slots);
    g_corridor_plan.recv_slots.swap(recv_slots);
    g_corridor_plan.valid = 1;
    g_corridor_plan.n_classes = 3;
    g_corridor_plan.epoch = g_ghost_provenance_epoch;
    g_corridor_plan.built_ti = All.Ti_Current;
    g_corridor_plan.max_rec_bytes = max_rec_bytes;
    g_corridor_plan.seq = 0;
    return 1;
}

int ghost_corridor_plan_run(const struct ghost_compact_record *rec, int range_id)
{
    if(!g_corridor_plan.valid) {return 0;}
    int lo = 0, hi = 2;
    if(range_id == GHOST_CORRIDOR_ACTIVE_GAS)        {lo = 0; hi = 0;}
    else if(range_id == GHOST_CORRIDOR_ALL_GAS)      {lo = 0; hi = 1;}
    else if(range_id == GHOST_CORRIDOR_ALL_GHOSTS)   {lo = 0; hi = 2;}
    else if(range_id == GHOST_CORRIDOR_INACTIVE_GAS) {lo = 1; hi = 1;}
    else {return 0;}
    return gx_plan_run_impl(g_corridor_plan, rec, lo, hi, range_id, 27464);
}

/* Pure P2P GPU-direct unfiltered 1-round compact ghost exchange (used by ghost_refresh_values_with
 * for compact restore_t1 and synchronous unfiltered compact refreshes). Host metadata vectors are
 * pre-allocated before the collective admission vote. Returns 1 on complete local success, 0 on abort/error. */
static int gx_compact_unfiltered_gpu_direct_exchange(const struct ghost_compact_record *rec,
                                                     const std::vector<int> &act_peers,
                                                     std::vector<MPI_Request> &reqs,
                                                     std::vector<MPI_Status> &statuses,
                                                     std::vector<int> &recv_exp_bytes)
{
    const size_t rb = rec->bytes;
    const int tot_send = ghost_send_home_count;
    const int tot_recv = NumGhostParticles;
    const bool gpu_mpi_on = (gizmo_mpi_gpu_direct_enabled() != 0);
    const bool pool_busy = (g_stride_plan.async_prepared || g_stride_plan.async_pending);
    bool local_aborted = (gizmo_controlled_stop_local_reason() != NULL);

    const int n_peers = (int)act_peers.size();
    recv_exp_bytes.clear();

    bool use_dev_send = (!local_aborted && gpu_mpi_on && rec->pack_device != nullptr && tot_send > 0
                         && rec->pack_device(nullptr, nullptr, 0, rb) != 0);
    bool use_dev_recv = (!local_aborted && gpu_mpi_on && rec->unpack_device != nullptr && tot_recv > 0
                         && rec->unpack_device(nullptr, nullptr, 0, rb, nullptr, -1) != 0);

    char *d_sbuf = nullptr, *d_rbuf = nullptr;
    int *d_send_slots = nullptr, *d_recv_slots = nullptr;
    const GxMpiBufferUse wire_use;

    if(use_dev_send) {
        const size_t sbytes = (size_t)tot_send * rb;
        const size_t sidx_b = (size_t)tot_send * sizeof(int);
        if(!pool_busy && gx_stride_ensure_dev_buf(g_plan_bufs.d_send_buf, g_plan_bufs.d_send_cap, sbytes, "gx_stride_dev_sbuf")) {
            d_sbuf = g_plan_bufs.d_send_buf;
        } else {
            const size_t fresh_s = sbytes > g_forward_mpi_bufs.d_send_cap ? sbytes : 0;
            const size_t fresh_sidx = sidx_b > g_forward_mpi_bufs.d_send_slots_cap ? sidx_b : 0;
            if(gizmo_device_has_room(fresh_s + fresh_sidx, 0.5)
               && gizmo_gpu_grow_mpi_direct(g_forward_mpi_bufs.d_send_buf, g_forward_mpi_bufs.d_send_cap,
                                             sbytes, "gx_unfilt_dev_sbuf")) {
                d_sbuf = g_forward_mpi_bufs.d_send_buf;
            }
        }
        if(d_sbuf && gx_slot_grow(g_forward_mpi_bufs.d_send_slots, g_forward_mpi_bufs.d_send_slots_cap,
                                  sidx_b, "gx_unfilt_dev_sidx")) {
            d_send_slots = g_forward_mpi_bufs.d_send_slots;
        }
        if(!d_sbuf || !d_send_slots
           || !gizmo_gpu_copy_to_device_staged(d_send_slots, ghost_send_home_idx, sidx_b)) {
            use_dev_send = false;
        }
    }
    if(gizmo_controlled_stop_local_reason() != NULL) {local_aborted = true; use_dev_send = false; use_dev_recv = false;}
    if(use_dev_recv) {
        const size_t rbytes = (size_t)tot_recv * rb;
        const size_t ridx_b = (size_t)tot_recv * sizeof(int);
        if(!pool_busy && gx_stride_ensure_dev_buf(g_plan_bufs.d_recv_buf, g_plan_bufs.d_recv_cap, rbytes, "gx_stride_dev_rbuf")) {
            d_rbuf = g_plan_bufs.d_recv_buf;
        } else {
            const size_t fresh_r = rbytes > g_forward_mpi_bufs.d_recv_cap ? rbytes : 0;
            const size_t fresh_ridx = ridx_b > g_forward_mpi_bufs.d_recv_slots_cap ? ridx_b : 0;
            if(gizmo_device_has_room(fresh_r + fresh_ridx, 0.5)
               && gizmo_gpu_grow_mpi_direct(g_forward_mpi_bufs.d_recv_buf, g_forward_mpi_bufs.d_recv_cap,
                                             rbytes, "gx_unfilt_dev_rbuf")) {
                d_rbuf = g_forward_mpi_bufs.d_recv_buf;
            }
        }
        if(d_rbuf && gx_slot_grow(g_forward_mpi_bufs.d_recv_slots, g_forward_mpi_bufs.d_recv_slots_cap,
                                  ridx_b, "gx_unfilt_dev_ridx")) {
            d_recv_slots = g_forward_mpi_bufs.d_recv_slots;
        }
        if(!d_rbuf || !d_recv_slots
           || !gizmo_gpu_fill_iota(d_recv_slots, tot_recv, NumPart_before_ghost, /*fence=*/false)) {
            use_dev_recv = false;
        }
    }
    if(gizmo_controlled_stop_local_reason() != NULL) {local_aborted = true; use_dev_send = false; use_dev_recv = false;}

    if(use_dev_send) {
        const int pack_rc = rec->pack_device(d_send_slots, d_sbuf, tot_send, rb);
        if(pack_rc < 0) {use_dev_send = false; local_aborted = true;}
        else if(pack_rc == 0) {use_dev_send = false;}
    }
    if(use_dev_recv) {
        (void)rec->unpack_device(nullptr, nullptr, -2, rb, nullptr, -1);
        if(g_plan_bufs.last_device_recv == d_rbuf) {
            int fenced = 0;
            (void)gx_stride_fence_device_safe(fenced);
        }
        if(gizmo_controlled_stop_local_reason() != NULL) {local_aborted = true; use_dev_send = false; use_dev_recv = false;}
    }

    char *h_sbuf = nullptr, *h_rbuf = nullptr;
    if(!use_dev_send && tot_send > 0 && !local_aborted) {
        h_sbuf = (char *) mymalloc("gx_unfilt_hsbuf", (size_t)tot_send * rb);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, tot_send))
#endif
        for(int k = 0; k < tot_send; k++) {
            const int j = ghost_send_home_idx[k];
            char *dst = h_sbuf + (size_t)k * rb;
            if(j < 0) {memset(dst, 0, rb); continue;}
            rec->pack(j, dst);
        }
        if(gizmo_controlled_stop_local_reason() != NULL) {local_aborted = true;}
    }
    if(!use_dev_recv && tot_recv > 0) {
        h_rbuf = (char *) mymalloc("gx_unfilt_hrbuf", (size_t)tot_recv * rb);
    }

    static unsigned int unfilt_seq = 0;
    const int tag = 27490 + (int)(unfilt_seq++ & 31u);
    int n_req = 0;
    char *const recv_mpi_buf = use_dev_recv ? d_rbuf : h_rbuf;
    for(int p = 0; p < n_peers; p++) {
        const int t = act_peers[(size_t)p];
        const int nr = ghost_wb_recv_count[t];
        if(nr > 0) {
            const int nbytes = (int)((size_t)nr * rb);
            recv_exp_bytes.push_back(nbytes);
            MPI_Irecv(recv_mpi_buf + (size_t)ghost_wb_recv_disp[t] * rb, nbytes, MPI_BYTE,
                      t, tag, MPI_COMM_WORLD, &reqs[(size_t)n_req++]);
        }
    }
    const int n_recv_req = n_req;
    if(tot_send > 0) {
        static char abort_dummy = 0;
        char *const send_mpi_buf = (!local_aborted && use_dev_send) ? d_sbuf : h_sbuf;
        for(int p = 0; p < n_peers; p++) {
            const int t = act_peers[(size_t)p];
            const int ns = ghost_wb_send_count[t];
            if(ns > 0) {
                const int nbytes = local_aborted ? 0 : (int)((size_t)ns * rb);
                void *const ptr = local_aborted ? (void *)&abort_dummy
                                                : (void *)(send_mpi_buf + (size_t)ghost_wb_send_disp[t] * rb);
                MPI_Isend(ptr, nbytes, MPI_BYTE, t, tag, MPI_COMM_WORLD, &reqs[(size_t)n_req++]);
            }
        }
    }
    if(n_req > 0) {MPI_Waitall(n_req, reqs.data(), statuses.data());}

    bool peer_aborted = false;
    for(int r = 0; r < n_recv_req; r++) {
        int got_bytes = 0;
        MPI_Get_count(&statuses[(size_t)r], MPI_BYTE, &got_bytes);
        if(got_bytes != recv_exp_bytes[(size_t)r]) {peer_aborted = true;}
    }
    bool exch_ok = true;
    if(local_aborted || peer_aborted) {
        exch_ok = false;
        if(peer_aborted && gizmo_controlled_stop_local_reason() == NULL) {
            gizmo_request_controlled_stop(90009004, "gx_compact_unfiltered_gpu_direct_exchange: peer aborted exchange",
                                          __FILE__, __LINE__, __FUNCTION__);
        }
    } else if(tot_recv > 0) {
        bool unpacked = false;
        if(use_dev_recv) {
            if(rec->unpack_device(d_recv_slots, d_rbuf, tot_recv, rb, nullptr, -1)) {
                unpacked = true;
                if(gizmo_controlled_stop_local_reason() != NULL) {exch_ok = false;}
            } else {
                if(!h_rbuf) {h_rbuf = (char *) mymalloc("gx_unfilt_hrbuf_fb", (size_t)tot_recv * rb);}
                if(!gizmo_gpu_copy_from_device_staged(h_rbuf, d_rbuf, (size_t)tot_recv * rb)) {
                    gizmo_request_controlled_stop(90009001, "gx_compact_unfiltered_gpu_direct_exchange: D2H fallback failed",
                                                  __FILE__, __LINE__, __FUNCTION__);
                    unpacked = true;
                    exch_ok = false;
                }
            }
        }
        if(!unpacked && h_rbuf) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, tot_recv))
#endif
            for(int k = 0; k < tot_recv; k++) {
                rec->unpack(NumPart_before_ghost + k, h_rbuf + (size_t)k * rb);
            }
        }
    }

    if(h_rbuf) {myfree(h_rbuf);}
    if(h_sbuf) {myfree(h_sbuf);}
    if(d_recv_slots || d_send_slots) {
        int dev_fenced = 0;
        if(!gx_stride_fence_device_safe(dev_fenced)) {exch_ok = false;}
    }
    return (exch_ok && gizmo_controlled_stop_local_reason() == NULL) ? 1 : 0;
}

int ghost_refresh_stride_plan_async_prepare_send(int max_class, size_t rb,
                                                 const int **d_send_slots_out, char **d_send_buf_out,
                                                 int *tot_send_out)
{
    if(d_send_slots_out) {*d_send_slots_out = nullptr;}
    if(d_send_buf_out)   {*d_send_buf_out   = nullptr;}
    if(tot_send_out)     {*tot_send_out     = 0;}
    if(!g_stride_plan.valid || g_stride_plan.async_prepared || g_stride_plan.async_pending || rb == 0 || rb > g_stride_plan.max_rec_bytes
       || g_stride_plan.epoch != g_ghost_provenance_epoch
       || g_ghost_pool_current_ti != All.Ti_Current
       || gizmo_mpi_gpu_direct_enabled() == 0
       || gizmo_controlled_stop_local_reason() != NULL) {
        return 0;
    }
    const int n_peers = (int)g_stride_plan.peers.size();
    if(n_peers <= 0) {return 0;}
    const int c_idx = (max_class < 0) ? 0 : ((max_class >= g_stride_plan.n_classes) ? (g_stride_plan.n_classes - 1) : max_class);
    if(!g_stride_plan.flat_built[c_idx] || !g_stride_plan.dev_flat_built[c_idx]) {return 0;}
    const int tot_send = g_stride_plan.send_peer_off[c_idx][(size_t)n_peers];
    const int tot_recv = g_stride_plan.recv_peer_off[c_idx][(size_t)n_peers];
    if(tot_send > 0 && (!g_plan_bufs.d_send_buf || g_plan_bufs.d_send_cap < (size_t)tot_send * rb
                        || !g_stride_plan.d_send_flat[c_idx])) {
        return 0;
    }
    /* The previous receive's unpack can still be queued on the GPU. The
     * earlier round's producer fence has already drained any older unpack. */
    const bool use_alt = g_plan_bufs.last_device_recv && g_plan_bufs.last_device_recv == g_plan_bufs.d_recv_buf;
    char *recv_buf = use_alt ? g_stride_recv_alt : g_plan_bufs.d_recv_buf;
    const size_t recv_cap = use_alt ? g_stride_recv_alt_cap : g_plan_bufs.d_recv_cap;
    if(tot_recv > 0 && (!recv_buf || recv_cap < (size_t)tot_recv * rb
                        || !g_stride_plan.d_recv_flat[c_idx])) {
        return 0;
    }
    if(d_send_slots_out) {*d_send_slots_out = g_stride_plan.d_send_flat[c_idx];}
    if(d_send_buf_out)   {*d_send_buf_out   = g_plan_bufs.d_send_buf;}
    if(tot_send_out)     {*tot_send_out     = tot_send;}

    const auto &roff = g_stride_plan.recv_peer_off[c_idx];
    const int tag = 27400 + (int)(g_stride_plan.seq++ & 63u);
    MPI_Request *reqs = g_stride_plan.reqs.data();
    int n_req = 0;
    for(int p = 0; p < n_peers; p++) {
        const int nr = roff[(size_t)p + 1] - roff[(size_t)p];
        if(nr > 0) {
            MPI_Irecv(recv_buf + (size_t)roff[(size_t)p] * rb, (int)((size_t)nr * rb), MPI_BYTE,
                      g_stride_plan.peers[(size_t)p].peer, tag, MPI_COMM_WORLD, &reqs[n_req++]);
        }
    }
    g_stride_plan.async_c_idx = c_idx;
    g_stride_plan.async_tag = tag;
    g_stride_plan.async_rb = rb;
    g_stride_plan.async_recv_buf = recv_buf;
    g_stride_plan.async_tot_recv = tot_recv;
    g_stride_plan.async_n_recv_req = n_req;
    g_stride_plan.async_prepared = 1;
    return 1;
}

int ghost_refresh_stride_plan_begin_async(int max_class, size_t rb, int local_aborted)
{
    if(!g_stride_plan.async_prepared) {return 0;}
    g_stride_plan.async_prepared = 0;
    const int c_idx = g_stride_plan.async_c_idx;
    const int tag = g_stride_plan.async_tag;
    const size_t record_bytes = g_stride_plan.async_rb;
    const int expected_class = IMAX(0, IMIN(max_class, g_stride_plan.n_classes - 1));
    if(expected_class != c_idx || rb != record_bytes) {
        gizmo_request_controlled_stop(90009004, "transport ghost send did not match preposted receives",
                                      __FILE__, __LINE__, __FUNCTION__);
        local_aborted = 1;
    }
    /* The producer fences its default execution stream before handing the
     * packed sends to MPI. That also retires the previous unpack. */
    if(!local_aborted) {ghost_plan_device_recv_fenced();}
    const int n_peers = (int)g_stride_plan.peers.size();
    const auto &soff = g_stride_plan.send_peer_off[c_idx];
    const int tot_send = soff[(size_t)n_peers];
    MPI_Request *reqs = g_stride_plan.reqs.data();
    int n_req = g_stride_plan.async_n_recv_req;
    if(tot_send > 0) {
        static char abort_dummy_byte = 0;
        for(int p = 0; p < n_peers; p++) {
            const int ns = soff[(size_t)p + 1] - soff[(size_t)p];
            if(ns > 0) {
                const int nbytes = local_aborted ? 0 : (int)((size_t)ns * record_bytes);
                void *const send_ptr = local_aborted
                    ? (void *)&abort_dummy_byte
                    : (void *)(g_plan_bufs.d_send_buf + (size_t)soff[(size_t)p] * record_bytes);
                MPI_Isend(send_ptr, nbytes, MPI_BYTE,
                          g_stride_plan.peers[(size_t)p].peer, tag, MPI_COMM_WORLD, &reqs[n_req++]);
            }
        }
    }
    g_stride_plan.async_pending       = 1;
    g_stride_plan.async_n_req         = n_req;
    g_stride_plan.async_local_aborted = local_aborted ? 1 : 0;
    return 1;
}

int ghost_refresh_stride_plan_has_pending_async(void)
{
    return g_stride_plan.async_prepared || g_stride_plan.async_pending;
}

int ghost_refresh_stride_plan_finish_async(const struct ghost_compact_record *rec)
{
    if(g_stride_plan.async_prepared) {
        (void)ghost_refresh_stride_plan_begin_async(g_stride_plan.async_c_idx, g_stride_plan.async_rb, 1);
    }
    if(!g_stride_plan.async_pending) {return 0;}
    const GxMpiBufferUse wire_use;
    const int c_idx          = g_stride_plan.async_c_idx;
    const size_t rb          = g_stride_plan.async_rb;
    const int n_req          = g_stride_plan.async_n_req;
    const int n_recv_req     = g_stride_plan.async_n_recv_req;
    const int tot_recv       = g_stride_plan.async_tot_recv;
    char *const recv_buf     = g_stride_plan.async_recv_buf;
    const bool local_aborted = (g_stride_plan.async_local_aborted != 0)
                            || (gizmo_controlled_stop_local_reason() != NULL);
    g_stride_plan.async_pending       = 0;
    g_stride_plan.async_n_req         = 0;
    g_stride_plan.async_n_recv_req    = 0;
    g_stride_plan.async_tot_recv      = 0;
    g_stride_plan.async_local_aborted = 0;

    MPI_Request *reqs     = g_stride_plan.reqs.data();
    MPI_Status  *statuses = g_stride_plan.statuses.data();
    if(n_req > 0) {MPI_Waitall(n_req, reqs, statuses);}
    bool peer_aborted = false;
    const auto &roff = g_stride_plan.recv_peer_off[c_idx];
    for(size_t p = 0, r = 0; p + 1 < roff.size() && r < (size_t)n_recv_req; p++) {
        const int nr = roff[p + 1] - roff[p];
        if(nr == 0) {continue;}
        int got_bytes = 0;
        MPI_Get_count(&statuses[r++], MPI_BYTE, &got_bytes);
        if(got_bytes != (int)((size_t)nr * rb)) {peer_aborted = true;}
    }
    if(local_aborted || peer_aborted) {
        if(peer_aborted && gizmo_controlled_stop_local_reason() == NULL) {
            gizmo_request_controlled_stop(90009004, "ghost_refresh_stride_plan_finish_async: peer aborted transport exchange",
                                          __FILE__, __LINE__, __FUNCTION__);
        }
        return 1;
    }
    if(!rec || tot_recv <= 0) {return 1;}
    const int *rflat = g_stride_plan.recv_flat[c_idx].data();
    if(rec->unpack_device
       && rec->unpack_device(g_stride_plan.d_recv_flat[c_idx], recv_buf,
                             tot_recv, rb, rflat, c_idx)) {
        g_plan_bufs.last_device_recv = recv_buf;
        return 1;
    }
    /* Device unpack declined after MPI_Waitall landed into d_recv_buf: stage D2H safely. */
    char *rbuf = g_plan_bufs.recv_buf;
    if(!gizmo_gpu_copy_from_device_staged(rbuf, recv_buf, (size_t)tot_recv * rb)) {
        return 1;
    }
    if(rec->unpack_batch && rec->unpack_batch(rflat, rbuf, tot_recv, rb)) {
        return 1;
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, tot_recv))
#endif
    for(int k = 0; k < tot_recv; k++) {rec->unpack(rflat[k], rbuf + (size_t)k * rb);}
    ghost_refresh_make_device_visible(NumPart_before_ghost, NumGhostParticles);
    return 1;
}

/* Import-epoch accessor (see g_ghost_provenance_epoch): read by the hydro
   corridor, which fast-paths a value-refresh only when the live pool's epoch
   matches the one its published CSR was built from. */
unsigned long long ghost_provenance_epoch(void) { return g_ghost_provenance_epoch; }

/* Accessors for ghost provenance data — used by ghost_writeback.cc */
/* True iff a ghost import is live (pool materialized, between import and cleanup).
   Distinguishes "live pool with zero ghosts" from "no pool" — callers must not
   infer liveness from ghost_get_num_ghosts(), which returns 0 in both states.
   Used by the neighbor-loop runner to enforce the caller-owned-pool contract
   for external-CSR consumers (see neighbor_loop_runner.h). */
int ghost_pool_is_live(void) { return (NumPart_before_ghost >= 0) ? 1 : 0; }

int ghost_require_no_live_pool_for_layout_change(const char *who)
{
    if(NumPart_before_ghost < 0) {return 0;}
    char msg[256];
    snprintf(msg, sizeof(msg), "%s would add, remove or reorder local particles while a ghost pool is live "
             "(local %d, NumPart %d, ghosts %d): imported ghosts occupy the slots past the local particles",
             who ? who : "?", NumPart_before_ghost, NumPart, NumGhostParticles);
    printf("%s (task %d)\n", msg, ThisTask); fflush(stdout);
    gizmo_request_controlled_stop(7314, msg, __FILE__, __LINE__, __FUNCTION__);
    return 1;
}
int ghost_get_num_ghosts(void) { return NumGhostParticles; }
const int *ghost_get_send_home_idx(int *count_out)
{
    if(NumPart_before_ghost < 0 || ghost_send_home_count <= 0 || ghost_send_home_idx == NULL) {
        if(count_out) {*count_out = 0;}
        return NULL;
    }
    if(count_out) {*count_out = ghost_send_home_count;}
    return ghost_send_home_idx;
}
int ghost_send_home_lookup_status(int max_cold_send)
{
    if(NumPart_before_ghost < 0 || ghost_send_home_count <= 0 || ghost_send_home_idx == NULL) {return 0;}
    if(!ghost_send_home_set.built) {
        if(max_cold_send > 0 && ghost_send_home_count > max_cold_send) {return -1;}
        ghost_send_set_build(&ghost_send_home_set, ghost_send_home_idx, ghost_send_home_count);
    }
    if(ghost_send_home_set.failed) {return -1;}
    if(ghost_send_home_set.ht != NULL || ghost_send_home_set.n_sorted > 0) {return 1;}
    return 0;
}
int ghost_send_home_contains(int idx)
{
    if(idx < 0 || NumPart_before_ghost < 0) {return 0;}
    if(ghost_send_home_set.ht != NULL) {
        const int *ht = ghost_send_home_set.ht;
        const uint32_t mask = ghost_send_home_set.ht_mask;
        uint32_t h = gizmo_hash_slot_u32(idx) & mask;
        for(int p = 0; p < GHOST_SEND_HT_MAX_PROBE && ht[h] != -1; p++) {
            if(ht[h] == idx) {return 1;}
            h = (h + 1u) & mask;
        }
        return 0;
    }
    if(ghost_send_home_set.sorted != NULL && ghost_send_home_set.n_sorted > 0) {
        return std::binary_search(ghost_send_home_set.sorted,
                                  ghost_send_home_set.sorted + ghost_send_home_set.n_sorted,
                                  idx) ? 1 : 0;
    }
    return 0;
}
int ghost_get_epoch_high_water(void)
{
    return (GhostPreviousEpochHighWater > GhostEpochHighWater) ? GhostPreviousEpochHighWater
                                                               : GhostEpochHighWater;
}
void ghost_reset_epoch_high_water(void)
{
    GhostPreviousEpochHighWater = GhostEpochHighWater;
    GhostEpochHighWater = 0;
}
int ghost_get_num_local(void)  { return (NumPart_before_ghost >= 0) ? NumPart_before_ghost : NumPart; }
int *ghost_get_home_rank(void)  { return ghost_home_rank_map; }
int *ghost_get_home_index(void) { return ghost_home_index_map; }
int *ghost_get_wb_recv_count(void) { return ghost_wb_recv_count; }
int *ghost_get_wb_recv_disp(void)  { return ghost_wb_recv_disp; }
int *ghost_get_wb_send_count(void) { return ghost_wb_send_count; }
int *ghost_get_wb_send_disp(void)  { return ghost_wb_send_disp; }
