/*! \file let_pack.cc
 *  \brief Locally Essential Tree (LET) pack, exchange,
 *         and unpack.  Replaces the iterative gravity export loop with a
 *         one-shot subtree exchange.
 *
 *  Flow per gravity_tree() invocation (after force_treebuild and
 *  force_exchange_pseudodata):
 *
 *    let_run_exchange()
 *      1. let_compute_local_payload  -- our bbox + worst-case opening bounds
 *      2. let_exchange_payloads       -- MPI_Allgather payloads to all ranks
 *      3. let_pack_for_rank(R) for each remote R
 *           recurse our local tree from each topnode; ship every node
 *           let_node_essential_for_rank() flags as "could be opened by some
 *           particle in R".  At leaves, synthesize single-particle NODEs
 *           covering all #ifdef payloads (mirrors force_update_node_recursive
 *           single-particle accumulation, forcetree.cc:752-861).  After a topleaf
 *           subtree is fully emitted, let_relabel_subtree() resolves every sibling
 *           continuation to a WIRE index or the single LET_WIRE_EXIT sentinel, so
 *           the shipped graph is self-contained (no sender indices in topology).
 *      4. let_exchange_nodes          -- encode each destination's records compactly (the wire codec);
 *                                        MPI_Alltoall counts + MPI_Alltoallv encoded streams
 *      5. let_unpack_and_install      -- decode each record into its NODE+extNODE foreign slot
 *           range [TreeNodeIndexBase+MaxNodes, TreeNodeIndexBase+MaxNodes+Numforeignnodes); rebase each
 *           wire index to slot_base+wire; map LET_WIRE_EXIT to the local topleaf's
 *           continuation; redirect each affected local topleaf's u.d.nextnode at the
 *           foreign subtree root.  No sender-index reconstruction on the receiver.
 *
 *  Buffer-overflow policy: an import that would exceed the foreign-node index
 *  ceiling MaxForeignNodes is reported as retryable; force_treebuild raises the
 *  ceiling to the demand and rebuilds.
 *  A graceful-shrink fallback to the legacy export path is not implemented; add it only if
 *  practical memory limits ever require it.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <limits.h>
#include <new>
#include <atomic>
#include <vector>
#include "../system/mpi_allgatherv_chunked.h"
#include <algorithm>
#include <unordered_map>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../system/gpu_particles_arena.h"  /* gpu_particles_arena_invalidate */
#include "../system/mpi_alltoallv_typed.h"   /* int-overflow-safe MPI_Alltoallv wrapper */
#include "let_data.h"
#include "let_wire_codec.h"   /* the record encoding, shared with the device install */
#include "../core/timestep_functions.h"   /* dilation, for the motion bound */

#include "gravtree_opening.h"   /* shared opening predicate (cell/AABB variant) */
#include "gravtree_moment_kernel.h"  /* shared node-moment CONSTRUCTION SSOT (add_particle/finalize) */
#include "gravtree_moment_sources.h" /* shared per-particle RT/sink/CR source-input gates */

#include "gpu_pseudo_update.h"  /* gpu_mirror_publish_imported_batch, gpu_set_soa_nextnode */
#include "forcetree.h"          /* force_tree_grow_foreign_storage */
#include "gpu_topology_finalize.h"       /* gpu_tree_alloc_bytes / gpu_tree_free_bytes */
#include "gpu_gravity_tree.h"            /* suns_backup: the tree's own direct-child slots; the node mirror's foreign capacity */
#include "gpu_topology_build.h"          /* gpu_topology_build_particle_topleaf_host_ptr, gpu_topology_build_release_leaf_chain */
#include "gpu_let_pack.h"                /* let_octave_ieee754, gpu_let_compute_local_payload */

static void let_collect_owned_topleaves(std::vector<int> &out)
{
    const int n_own = domain_collect_owned_topleaves(NULL, 0);
    out.resize((size_t) n_own);
    if(n_own > 0) {
        const int wrote = domain_collect_owned_topleaves(out.data(), n_own);
        out.resize((size_t) wrote);
    }
}



/* The node size the walk may reach before this tree is rebuilt.  The growth rule is the walk's own
 * (TREE_NODE_WIDENING_DELTA over the undilated drift factor), evaluated over the tree's expected
 * lifetime; vmax already carries each member's own dilation.  Used ONLY to decide essentiality: the
 * node itself ships at its true build-time size, and the receiver widens it the ordinary way. */
static double let_node_len_over_tree_lifetime(int no, double len)
{
    if(tree_lifetime_dti() <= 0) {return len;}
    return len + TREE_NODE_WIDENING_DELTA((double) Extnodes[no].vmax, tree_lifetime_drift());
}


/* Temporary EMIT-time encoding for a "last child of a level" sibling whose continuation index
 * is not yet known (it ships later in walk order).  The last child stores
 * LET_EDGE_SENTINEL_ENCODE(sender_continuation); once the topleaf subtree is fully emitted,
 * let_relabel_subtree() resolves every encoded value to a WIRE index (via the per-subtree
 * sender->wire map, which includes synthesized particle leaves) or LET_WIRE_EXIT.  These encoded
 * values never reach the receiver -- the installed wire graph carries only wire indices and
 * LET_WIRE_EXIT.  Encoding is valid for non-negative sender indices only (negative GADGET
 * terminators map straight to LET_WIRE_EXIT at the encode sites).
 */
#define LET_EDGE_SENTINEL_BASE         (-1000000)
#define LET_EDGE_SENTINEL_ENCODE(orig) (LET_EDGE_SENTINEL_BASE - (orig))
/* `<=` (not `<`): ENCODE(0) == BASE must be detected as encoded.  The encode sites only ever
 * pass a NON-NEGATIVE orig (negative GADGET terminators are mapped straight to LET_WIRE_EXIT),
 * so every real encoded value is <= BASE; LET_WIRE_EXIT (-2) is far above BASE, no collision. */
#define LET_EDGE_SENTINEL_IS_ENCODED(v)  ((v) <= LET_EDGE_SENTINEL_BASE)
#define LET_EDGE_SENTINEL_DECODE(v)      (LET_EDGE_SENTINEL_BASE - (v))

/* Resolved subtree-exit marker on the wire (post pack-side RELABEL): a sibling/
 * nextnode equal to LET_WIRE_EXIT means "leave this foreign subtree", which the
 * receiver maps to the local topleaf's continuation (topleaf_sibling).  Distinct
 * from any valid wire index (>= 0) and from the encoded terminators (< BASE). */


/* ----------------------------------------------------------------------
 * Cluster cover leaves (see struct LETCoverLeaf).  Each rank groups its OWNED-topleaf targets by
 * softening octave and displacement octave into cluster leaves (let_compute_local_payload), and the per-rank cluster lists are
 * Allgatherv'd so every sender holds every receiver's cluster leaves for the cover-tree essentiality test.
 *   g_my_clusters   -- THIS rank's cluster leaves for the current build (producer side).
 *   g_cluster_all   -- every rank's cluster leaves, concatenated by rank (post-Allgatherv).
 *   g_cluster_off   -- prefix-sum offsets: rank R's clusters = g_cluster_all[off[R], off[R+1]).
 * The per-particle scratch the clusters are formed from is described at let_payload_targets.  All grow-only, process-lifetime.
 * UNBUCKETABLE guard: a local particle whose Father chain never reaches an owned topleaf loses its coverage
 * (a real under-import hazard) -> LOUD count + collective controlled stop in let_run_exchange.
 * ---------------------------------------------------------------------- */
/* Malformed singletons found while packing (a one-particle node whose child is not a particle):
 * local tree corruption, reduced and reported collectively at the end of the exchange. */
static long long g_let_malformed_singleton = 0;
static int g_let_malformed_singleton_first = -1;
/* Shipped records found still carrying the kicked bit, summed over this rank's packs (must stay 0). */
static long long g_let_kicked_records = 0;
static int g_let_kicked_records_first = -1;
/* Single-particle leaves this rank sent plain-compact, RT-compact, compact, and in full, this exchange (reported with the exchange). */
static long long g_let_leaves_plain = 0, g_let_leaves_rt = 0, g_let_leaves_compact = 0, g_let_leaves_full = 0;

static struct LETClusterWire *g_my_clusters = NULL;
static int g_my_clusters_n = 0, g_my_clusters_cap = 0;
static struct LETClusterWire *g_cluster_all = NULL;
static int g_cluster_all_cap = 0;
static int *g_cluster_off = NULL;
static int g_cluster_off_cap = 0;
static long long g_let_unbucketable = 0;          /* local count this build */
static long long g_let_unbucketable_first_id = -1;/* first offending P[i].ID (diagnostic) */

/* The octave a softening or a displacement falls in: IEEE-754 exponent extraction (shared
 * bit-identically with gpu_let_pack.cc; zero transcendentals / libm log2 ULP drift). */
static inline int let_octave(double x) {return let_octave_ieee754(x);}

/* ----------------------------------------------------------------------
 * Drift-orphan receiver-cover records (see struct LETOrphanRecord).
 *   g_my_orphans      -- THIS rank's records for the current build (producer side).
 *   g_orphan_all      -- every rank's records, concatenated by rank (post-Allgatherv).
 *   g_orphan_off      -- prefix-sum offsets: rank R's records = g_orphan_all[off[R], off[R+1]).
 * Process-lifetime scratch (like g_topleaf_scalars / the pack context's cover arrays); grow-only. */
static struct LETOrphanRecord *g_my_orphans = NULL;
static int g_my_orphans_n = 0, g_my_orphans_cap = 0;
static struct LETOrphanRecord *g_orphan_all = NULL;
static int g_orphan_all_cap = 0;
static int *g_orphan_off = NULL;
static int g_orphan_off_cap = 0;

/* Merge one local orphan target's opening scalars into an orphan record (same worst-case ops as the
 * per-topleaf table: min OldAcc, max soft-by-type, min soft, OR has_sink).  The OldAcc
 * reduction is a TRUE minimum including zero: the walk forms aold = ErrTolForceAcc*OldAcc with
 * no positivity test, so a target with OldAcc==0 has aold==0 and its relative criterion opens
 * EVERY node with mass.  Excluding zero from this minimum therefore certified nodes as
 * non-essential that such a target does open, and the import lost them. */
static inline void let_orphan_merge(struct LETOrphanRecord *r, double oa, double soft, double disp, int ptype)
{
    if(oa < r->s.min_OldAcc) r->s.min_OldAcc = oa;
    if(disp > r->s.max_displacement) r->s.max_displacement = disp;
    if(soft > r->s.max_soft_by_type[ptype]) r->s.max_soft_by_type[ptype] = soft;
    if(soft < r->s.min_soft) r->s.min_soft = soft;
    if(ptype == 5) r->s.has_sink = 1;
}

/* Find (or append) THIS rank's orphan record for reached foreign topleaf t, initialised empty.
 * Orphans are rare, so a compact list with linear-search dedup keeps the blast radius minimal (no
 * NTopleaves-sized scratch); if orphan counts ever explode that is itself a perf signal to report. */
static struct LETOrphanRecord *let_my_orphan_for_topleaf(int t)
{
    for(int k = 0; k < g_my_orphans_n; k++) if(g_my_orphans[k].topleaf == t) return &g_my_orphans[k];
    if(g_my_orphans_n >= g_my_orphans_cap) {
        int nc = g_my_orphans_cap ? 2 * g_my_orphans_cap : 8;
        struct LETOrphanRecord *nb = (struct LETOrphanRecord *)
            realloc(g_my_orphans, (size_t) nc * sizeof(struct LETOrphanRecord));
        if(!nb) {
            printf("let_my_orphan_for_topleaf: realloc failed (nc=%d, rank=%d). Failing LET pack collectively.\n",
                   nc, ThisTask);
            fflush(stdout);
            return NULL;
        }
        g_my_orphans = nb; g_my_orphans_cap = nc;
    }
    struct LETOrphanRecord *r = &g_my_orphans[g_my_orphans_n++];
    r->topleaf = t; r->_pad = 0;
    r->s.min_OldAcc = DBL_MAX; for(int k = 0; k < 6; k++) r->s.max_soft_by_type[k] = 0.0;
    r->s.min_soft = DBL_MAX; r->s.max_displacement = 0.0; r->s.has_sink = 0; r->s.populated = 1;   /* orphan = a real drifted target -> always covered */
    return r;
}

/* ----------------------------------------------------------------------
 * Step 1: per-rank-payload computation
 * ---------------------------------------------------------------------- */

/* Codes let_target_classify returns for a particle that is not a target in a top-leaf. */
enum {LET_TARGET_NONE = -1, LET_TARGET_UNBUCKETABLE = -2};

/* One local particle as a target of the receiver cover: the top-leaf whose box contains it (owned or not), or
 * LET_TARGET_NONE when it is no target of this tree, or LET_TARGET_UNBUCKETABLE when its Father chain reaches no
 * top-leaf.  For a top-leaf, *oa, *soft and *disp are its opening scalars. */
static inline int let_target_classify(int i, const int *tl_lookup, int pre_tl, double *oa, double *soft, double *disp)
{
    if(P[i].Mass <= 0) {return LET_TARGET_NONE;}
    const int t = P[i].Type;
    if(t < 0 || t > 5) {return LET_TARGET_NONE;}

    /* Particles this tree does not contain carry Father[i] == -1: the finalize pass initialises
     * every particle slot to -1 and writes only the ones that ended up in the tree. They are not
     * targets of this tree's walk, so they take no part in the receiver cover -- including them
     * would over-import on their behalf. Trees built over a particle subset (the halo finder's
     * group and candidate trees) are what produces them; a full tree holds every local particle,
     * so nothing is skipped there. */
    if(Father[i] < 0) {return LET_TARGET_NONE;}

    /* Map particle -> the topleaf whose box contains it. When a full-tree GPU build populated
     * particle_topleaf directly, verify that the finalized Father[] chain reaches
     * DomainNodeIndex[pre_tl] so LET_TARGET_UNBUCKETABLE detection stays exact. */
    int tl = -1;
    if(tl_lookup)
    {
        int no = Father[i], guard = 0;
        while(no >= All.TreeNodeIndexBase && no < All.TreeNodeIndexBase + MaxNodes && guard++ < 1024)
        {
            int cand = tl_lookup[no - All.TreeNodeIndexBase];
            if(cand >= 0) { tl = cand; break; }
            no = Nodes[no].u.d.father;
        }
    }
    else if(pre_tl >= 0 && pre_tl < NTopleaves)
    {
        const int target_node = DomainNodeIndex[pre_tl];
        if(target_node >= All.TreeNodeIndexBase && target_node < All.TreeNodeIndexBase + MaxNodes)
        {
            int no = Father[i], guard = 0;
            while(no >= All.TreeNodeIndexBase && no < All.TreeNodeIndexBase + MaxNodes && guard++ < 1024)
            {
                if(no == target_node) { tl = pre_tl; break; }
                no = Nodes[no].u.d.father;
            }
        }
    }
    /* No topleaf on the Father chain at all -> genuine tree-topology corruption (NOT mere drift): the target has no
     * geometry in ANY cover; the caller counts it for the collective controlled stop in let_run_exchange. */
    if(tl < 0) {return LET_TARGET_UNBUCKETABLE;}

    *oa = (double) P[i].OldAcc;
    *soft = (double) ForceSoftening_KernelRadius(i);
    /* How far this target may move, per axis, before the tree is expected to be rebuilt: the walk evaluates it
       where it is then, not where it is now.  The same bound and the same horizon the pack uses to widen its own
       nodes (TREE_NODE_WIDENING_DELTA widens a node's full width, so one side moves by half of it). */
    double d = 0.5 * TREE_NODE_WIDENING_DELTA(particle_motion_speed_bound(i, P, CellP), tree_lifetime_drift());
    /* A motion bound that is not a number bounds nothing: take it as unbounded, so the cover holds this target
       anywhere rather than nowhere (a NaN would compare false against every maximum and leave its box unwidened). */
    if(!isfinite(d)) {d = DBL_MAX;}
    *disp = d;
    return tl;
}

/* A cluster cover leaf with no members yet, and one member folded into it: tight member bbox, conservative
 * member-max scalars (max soft-by-type, min soft, min OldAcc including zero, max displacement, OR has_sink).
 * Every field is a minimum, maximum or OR, so the result does not depend on the order members arrive in. */
static inline void let_cluster_init(struct LETCoverLeaf *c)
{
    for(int d = 0; d < 3; d++) { c->bmin[d] = DBL_MAX; c->bmax[d] = -DBL_MAX; }
    c->s.min_OldAcc = DBL_MAX; for(int k = 0; k < 6; k++) c->s.max_soft_by_type[k] = 0.0;
    c->s.min_soft = DBL_MAX; c->s.max_displacement = 0.0; c->s.has_sink = 0; c->s.populated = 1;
}
static inline void let_cluster_add(struct LETCoverLeaf *c, const double pos[3], double soft, double oldacc, double disp, int type)
{
    for(int d = 0; d < 3; d++) { if(pos[d] < c->bmin[d]) c->bmin[d] = pos[d]; if(pos[d] > c->bmax[d]) c->bmax[d] = pos[d]; }
    if(type >= 0 && type < 6 && soft > c->s.max_soft_by_type[type]) c->s.max_soft_by_type[type] = soft;
    if(oldacc < c->s.min_OldAcc) c->s.min_OldAcc = oldacc;
    if(soft < c->s.min_soft) c->s.min_soft = soft;
    if(disp > c->s.max_displacement) c->s.max_displacement = disp;
    if(type == 5) c->s.has_sink = 1;
}
static inline void let_cluster_close(struct LETCoverLeaf *c)
{
    if(c->s.min_OldAcc == DBL_MAX) c->s.min_OldAcc = 0.0;   /* conservative-zero (maximally-open relaccel) */
    if(c->s.min_soft   == DBL_MAX) c->s.min_soft   = 0.0;
}
static inline struct LETClusterWire let_cluster_pack_wire(const struct LETCoverLeaf *c)
{
    struct LETClusterWire w;
    const double d = c->s.max_displacement;
    for(int dim = 0; dim < 3; dim++) {
        w.bmin[dim] = let_canon_zero(c->bmin[dim] - d);
        w.bmax[dim] = let_canon_zero(c->bmax[dim] + d);
    }
    w.min_OldAcc = let_canon_zero(c->s.min_OldAcc);
    w.min_soft   = let_canon_zero(c->s.min_soft);
    double ms = 0.0;
    for(int t = 0; t < 6; t++) {if(c->s.max_soft_by_type[t] > ms) ms = c->s.max_soft_by_type[t];}
    if(!(ms > 0.0)) ms = 0.0;
    uint64_t bits = 0;
    memcpy(&bits, &ms, sizeof(bits));
    bits &= ~(1ULL << 63);
    if(c->s.has_sink) {bits |= (1ULL << 63);}
    w.max_soft_and_sink = bits;
    return w;
}
static inline void let_cluster_unpack_wire(const struct LETClusterWire *w, double *max_soft_out, int *has_sink_out)
{
    uint64_t bits = w->max_soft_and_sink;
    *has_sink_out = (int)((bits >> 63) & 1ULL);
    bits &= ~(1ULL << 63);
    double ms = 0.0;
    memcpy(&ms, &bits, sizeof(ms));
    *max_soft_out = ms;
}

/* The receiver cover of the local targets, built on all host threads: the same clusters, in the same order and
 * with the same values, as collecting every target as a member and sorting the members by (top-leaf, softening
 * octave, displacement octave).  Targets are classified in parallel, bucketed by top-leaf with a counting sort,
 * and each top-leaf's few members are ordered by octave pair on their own; every cluster field is a minimum,
 * maximum or OR, so how members are grouped onto threads changes nothing.  Also forms the whole-rank scalars,
 * the unbucketable count and the drift-orphan records, the latter in particle order as the serial loop makes them.
 * Scratch: 36 bytes and one int per local particle, grow-only and kept for the run, plus per build one int per top-leaf
 * and one per owned top-leaf and thread. */
static int    *g_lp_tl = NULL, *g_lp_oct = NULL, *g_lp_doct = NULL, *g_lp_order = NULL;
static double *g_lp_val = NULL;   /* oa, soft, disp per particle */
static int     g_lp_cap = 0;
static int     g_let_cover_oom = 0;

static void let_payload_targets(struct LETPerRankPayload *out)
{
    g_let_cover_oom = 0;
    const int n = NumPart, ntl = NTopleaves;
    if(n > g_lp_cap || !g_lp_tl)   /* at least one slot, so a rank with no particles still holds valid arrays */
    {
        const size_t cap = (n > 0) ? (size_t) n : 1;
        free(g_lp_tl); free(g_lp_oct); free(g_lp_doct); free(g_lp_order); free(g_lp_val);
        g_lp_tl = (int *) malloc(cap * sizeof(int));  g_lp_oct = (int *) malloc(cap * sizeof(int));
        g_lp_doct = (int *) malloc(cap * sizeof(int)); g_lp_order = (int *) malloc(cap * sizeof(int));
        g_lp_val = (double *) malloc(cap * 3 * sizeof(double));
        if(!g_lp_tl || !g_lp_oct || !g_lp_doct || !g_lp_order || !g_lp_val)
        {
            printf("let_compute_local_payload: no memory for the threaded cover scratch (%d particles, rank=%d). Failing LET pack collectively.\n", n, ThisTask);
            fflush(stdout);
            free(g_lp_tl); free(g_lp_oct); free(g_lp_doct); free(g_lp_order); free(g_lp_val);
            g_lp_tl = g_lp_oct = g_lp_doct = g_lp_order = NULL;
            g_lp_val = NULL;
            g_lp_cap = 0;
            g_my_clusters_n = 0;
            g_my_orphans_n = 0;
            g_let_cover_oom = 1;
            return;
        }
        g_lp_cap = (int) cap;
    }
    const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n);
#ifdef _OPENMP
    const int nth = threaded ? omp_get_max_threads() : 1;
#else
    const int nth = 1;
    (void) threaded;
#endif

    /* Fast path: read the topology build's particle->topleaf table directly on CPU Kokkos
     * builds (zero copy); GPU builds use the Father[] -> tl_lookup path directly without a
     * whole-array pageable D2H copy + fence. */
    int *tl_lookup = NULL;
    const int *fast_pt_src = (n > 0) ? gpu_topology_build_particle_topleaf_host_ptr(n) : NULL;
    const int have_fast_pt = (fast_pt_src != NULL) ? 1 : 0;
    if(!have_fast_pt)
    {
        const size_t tl_bytes = gizmo_mymalloc_rounded_size((size_t) MaxNodes * sizeof(int));
        if(!gizmo_alloc_fits_this_rank(tl_bytes, 1))
        {
            printf("let_compute_local_payload: no arena room for tl_lookup (%d nodes, rank=%d). Failing LET pack collectively.\n",
                   MaxNodes, ThisTask);
            fflush(stdout);
            g_my_clusters_n = 0;
            g_my_orphans_n = 0;
            g_let_cover_oom = 2;
            return;
        }
        tl_lookup = (int *) mymalloc("LET_tl_lookup_scalars", (size_t) MaxNodes * sizeof(int));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, MaxNodes))
#endif
        for(int k = 0; k < MaxNodes; k++) {tl_lookup[k] = -1;}
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopleaves))
#endif
        for(int t = 0; t < NTopleaves; t++)
        {
            int no = DomainNodeIndex[t];
            if(no >= All.TreeNodeIndexBase && no < All.TreeNodeIndexBase + MaxNodes) tl_lookup[no - All.TreeNodeIndexBase] = t;
        }
    }

    /* 1. classify every local particle; whole-rank scalars and the unbucketable count by reduction */
    double min_oa = DBL_MAX, min_soft = DBL_MAX, max_soft_t[6] = {0, 0, 0, 0, 0, 0};
    int has_sink = 0, first_unbucketable = INT_MAX, any_orphan = 0;
    long long n_unbucketable = 0;
#pragma omp parallel for schedule(static) if(threaded) reduction(min: min_oa, min_soft, first_unbucketable) reduction(max: max_soft_t[:6], has_sink, any_orphan) reduction(+: n_unbucketable)
    for(int i = 0; i < n; i++)
    {
        double oa = 0, soft = 0, disp = 0;
        const int pre_tl = have_fast_pt ? fast_pt_src[i] : -1;
        const int tl = let_target_classify(i, tl_lookup, pre_tl, &oa, &soft, &disp);
        g_lp_tl[i] = tl;
        if(tl == LET_TARGET_UNBUCKETABLE) {n_unbucketable++; if(i < first_unbucketable) first_unbucketable = i; continue;}
        if(tl < 0) continue;
        if(DomainTask[tl] != ThisTask) {any_orphan = 1;}
        double *v = &g_lp_val[3 * (size_t) i]; v[0] = oa; v[1] = soft; v[2] = disp;
        g_lp_oct[i] = let_octave(soft); g_lp_doct[i] = let_octave(disp);
        const int t = P[i].Type;
        if(oa < min_oa) min_oa = oa;
        if(soft > max_soft_t[t]) max_soft_t[t] = soft;
        if(soft < min_soft) min_soft = soft;
        if(t == 5) has_sink = 1;
    }
    if(tl_lookup) {myfree(tl_lookup); tl_lookup = NULL;}
    out->min_OldAcc = min_oa; out->min_soft = min_soft; out->has_sink = has_sink;
    for(int t = 0; t < 6; t++) out->max_soft_by_type[t] = max_soft_t[t];
    g_let_unbucketable = n_unbucketable;
    g_let_unbucketable_first_id = n_unbucketable ? (long long) P[first_unbucketable].ID : -1;

    /* 2. drift-orphans (targets in a top-leaf another rank owns): rare, merged in particle order */
    if(any_orphan)
    {
        for(int i = 0; i < n; i++)
        {
            const int tl = g_lp_tl[i];
            if(tl >= 0 && DomainTask[tl] != ThisTask)
            {
                struct LETOrphanRecord *orp = let_my_orphan_for_topleaf(tl);
                if(!orp) {
                    g_my_clusters_n = 0;
                    g_my_orphans_n = 0;
                    g_let_cover_oom = 1;
                    return;
                }
                const double *v = &g_lp_val[3 * (size_t) i];
                let_orphan_merge(orp, v[0], v[1], v[2], P[i].Type);
            }
        }
    }

    /* 3. owned targets bucketed by owned top-leaf (in ascending top-leaf order, the order the clusters are listed in):
     *    per-thread counts over static slices, then a stable scatter over the same slices (one parallel region, so both
     *    loops see the same team and the same slicing).  Sized by this rank's top-leaves, not every rank's. */
    std::vector<int> own_of_tl, own_tl, own_start, own_ncl, own_count;
    try {
        own_of_tl.assign((size_t) ntl, -1);
        let_collect_owned_topleaves(own_tl);
        for(size_t o = 0; o < own_tl.size(); o++) {own_of_tl[(size_t) own_tl[o]] = (int) o;}
        const size_t nown = own_tl.size();
        own_start.assign(nown + 1, 0); own_ncl.assign(nown + 1, 0); own_count.assign((size_t) nth * (nown + 1), 0);
    } catch(const std::bad_alloc &) {
        printf("let_compute_local_payload: no memory for the cover's top-leaf counts (%d top-leaves, %d threads, rank=%d). Failing LET pack collectively.\n", ntl, nth, ThisTask);
        fflush(stdout);
        g_my_clusters_n = 0;
        g_my_orphans_n = 0;
        g_let_cover_oom = 1;
        return;
    }
    const int nown = (int) own_tl.size();
    int team = 1;
#pragma omp parallel num_threads(nth) if(threaded)
    {
#ifdef _OPENMP
        const int th = omp_get_thread_num();
#pragma omp single
        team = omp_get_num_threads();
#else
        const int th = 0;
#endif
        int *cnt = &own_count[(size_t) th * (nown + 1)];
#pragma omp for schedule(static)
        for(int i = 0; i < n; i++) {const int tl = g_lp_tl[i]; if(tl >= 0 && own_of_tl[tl] >= 0) cnt[own_of_tl[tl]]++;}
#pragma omp single
        {
            long long run = 0;
            for(int o = 0; o < nown; o++)
            {
                own_start[o] = (int) run;
                for(int t2 = 0; t2 < team; t2++) {int *c = &own_count[(size_t) t2 * (nown + 1) + o]; const int k = *c; *c = (int) run; run += k;}
            }
            own_start[nown] = (int) run;
        }
#pragma omp for schedule(static)
        for(int i = 0; i < n; i++) {const int tl = g_lp_tl[i]; if(tl >= 0 && own_of_tl[tl] >= 0) g_lp_order[cnt[own_of_tl[tl]]++] = i;}
    }

    /* 4. within each owned top-leaf, accumulate one cluster per distinct (softening octave, displacement octave)
     *    in ascending (oct, doct) order without sorting the full particle list.  Every cluster field is a min,
     *    max, or OR, so direct accumulation produces bit-identical clusters to sorting all particles first. */
    struct LETOctKey { int oct, doct; };
    std::vector<std::vector<LETOctKey>> per_tl_keys;
    try {
        per_tl_keys.resize((size_t) nown);
    } catch(const std::bad_alloc &) {
        printf("let_payload_targets: no memory for per-topleaf octave key table (%d owned top-leaves, rank=%d). Failing LET pack collectively.\n", nown, ThisTask);
        fflush(stdout); g_my_clusters_n = 0; g_my_orphans_n = 0; g_let_cover_oom = 1;
        return;
    }
    int omp_oom = 0;
#pragma omp parallel for schedule(dynamic, 16) if(threaded)
    for(int o = 0; o < nown; o++)
    {
        const int *b = g_lp_order + own_start[o], *e = g_lp_order + own_start[o + 1];
        if(b == e) continue;
        try {
            auto &keys = per_tl_keys[(size_t) o];
            std::unordered_map<uint64_t, int> key_map;
            bool use_map = false;
            for(const int *q = b; q < e; q++)
            {
                const int idx_p = *q;
                const int oc = g_lp_oct[idx_p], dc = g_lp_doct[idx_p];
                if(!use_map)
                {
                    int found = 0;
                    for(size_t k = 0; k < keys.size(); k++)
                    {
                        if(keys[k].oct == oc && keys[k].doct == dc) {found = 1; break;}
                    }
                    if(!found)
                    {
                        keys.push_back({oc, dc});
                        if(keys.size() > 16)
                        {
                            key_map.reserve(32);
                            for(size_t k = 0; k < keys.size(); k++)
                            {
                                const uint64_t h = ((uint64_t)(uint32_t) keys[k].oct << 32) | (uint32_t) keys[k].doct;
                                key_map[h] = (int) k;
                            }
                            use_map = true;
                        }
                    }
                }
                else
                {
                    const uint64_t h = ((uint64_t)(uint32_t) oc << 32) | (uint32_t) dc;
                    if(key_map.find(h) == key_map.end())
                    {
                        key_map.emplace(h, (int) keys.size());
                        keys.push_back({oc, dc});
                    }
                }
            }
            std::sort(keys.begin(), keys.end(), [](const LETOctKey &a, const LETOctKey &b) {
                if(a.oct != b.oct) return a.oct < b.oct;
                return a.doct < b.doct;
            });
            own_ncl[o] = (int) keys.size();
        } catch(const std::bad_alloc &) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            omp_oom = 1;
        }
    }
    if(omp_oom)
    {
        printf("let_payload_targets: out of memory building per-topleaf octave keys (%d owned top-leaves, rank=%d). Failing LET pack collectively.\n", nown, ThisTask);
        fflush(stdout); g_my_clusters_n = 0; g_my_orphans_n = 0; g_let_cover_oom = 1;
        return;
    }
    long long ncl_total = 0;
    for(int o = 0; o < nown; o++) {const int c = own_ncl[o]; own_ncl[o] = (int) ncl_total; ncl_total += c;}
    if(ncl_total > g_my_clusters_cap)
    {
        struct LETClusterWire *nb = (struct LETClusterWire *) realloc(g_my_clusters, (size_t) ncl_total * sizeof(struct LETClusterWire));
        if(!nb) {
            printf("let_payload_targets: cluster cover realloc failed (n=%lld, rank=%d). Failing LET pack collectively.\n", ncl_total, ThisTask);
            fflush(stdout);
            g_my_clusters_n = 0;
            g_my_orphans_n = 0;
            g_let_cover_oom = 1;
            return;
        }
        g_my_clusters = nb; g_my_clusters_cap = (int) ncl_total;
    }
    int omp_fold_oom = 0;
#pragma omp parallel for schedule(dynamic, 16) if(threaded)
    for(int o = 0; o < nown; o++)
    {
        const int *b = g_lp_order + own_start[o], *e = g_lp_order + own_start[o + 1];
        if(b == e) continue;
        const auto &keys = per_tl_keys[(size_t) o];
        const int nk = (int) keys.size();
        const int base = own_ncl[o];
        struct LETCoverLeaf stack_cl[16];
        std::vector<struct LETCoverLeaf> heap_cl;
        struct LETCoverLeaf *cl = stack_cl;
        if(nk > 16)
        {
            try { heap_cl.resize((size_t) nk); cl = heap_cl.data(); }
            catch(const std::bad_alloc &) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                omp_fold_oom = 1;
                continue;
            }
        }
        for(int k = 0; k < nk; k++) {let_cluster_init(&cl[k]);}
        for(const int *q = b; q < e; q++)
        {
            const int i = *q;
            const int oc = g_lp_oct[i], dc = g_lp_doct[i];
            int idx = 0;
            if(nk <= 16)
            {
                while(idx < nk && (keys[(size_t) idx].oct != oc || keys[(size_t) idx].doct != dc)) {idx++;}
            }
            else
            {
                auto it = std::lower_bound(keys.begin(), keys.end(), LETOctKey{oc, dc},
                    [](const LETOctKey &a, const LETOctKey &target) {
                        if(a.oct != target.oct) return a.oct < target.oct;
                        return a.doct < target.doct;
                    });
                idx = (int)(it - keys.begin());
            }
            const double pos[3] = {(double) P[i].Pos[0], (double) P[i].Pos[1], (double) P[i].Pos[2]};
            const double *v = &g_lp_val[3 * (size_t) i];
            let_cluster_add(&cl[idx], pos, v[1], v[0], v[2], P[i].Type);
        }
        for(int k = 0; k < nk; k++)
        {
            let_cluster_close(&cl[k]);
            g_my_clusters[base + k] = let_cluster_pack_wire(&cl[k]);
        }
    }
    if(omp_fold_oom)
    {
        printf("let_payload_targets: out of memory folding per-topleaf clusters (rank=%d). Failing LET pack collectively.\n", ThisTask);
        fflush(stdout); g_my_clusters_n = 0; g_my_orphans_n = 0; g_let_cover_oom = 1;
        return;
    }
    g_my_clusters_n = (int) ncl_total;
}

static void let_compute_local_payload_host(struct LETPerRankPayload *out)
{
    memset(out, 0, sizeof(*out));
    /* bbox: union of OUR topleaf bboxes (each topleaf's [center-len/2, center+len/2]).
     * NOTE: as of the per-topleaf cover fix the bbox COORDS no longer feed LET
     * essentiality (the pack walks the receiver's per-topleaf cover TREE, built
     * sender-side from replicated topleaf geometry, not this single union box);
     * only has_cover (>=1 owned topleaf) is still consumed. The coords are kept
     * for wire-format compatibility + debug. min_OldAcc/soft/sink below ARE still
     * used (whole-rank worst-case scalars fed to the same predicate). */
    out->bbox_min[0] = out->bbox_min[1] = out->bbox_min[2] = DBL_MAX;
    out->bbox_max[0] = out->bbox_max[1] = out->bbox_max[2] = -DBL_MAX;
    int found_any = 0;
    auto fold_leaf_bbox = [&](int i) {
        int no = DomainNodeIndex[i];
        if(no < All.TreeNodeIndexBase || no >= All.TreeNodeIndexBase + MaxNodes) return;
        double cx = (double) Nodes[no].center[0];
        double cy = (double) Nodes[no].center[1];
        double cz = (double) Nodes[no].center[2];
        double half = 0.5 * (double) Nodes[no].len;
        if(cx - half < out->bbox_min[0]) out->bbox_min[0] = cx - half;
        if(cy - half < out->bbox_min[1]) out->bbox_min[1] = cy - half;
        if(cz - half < out->bbox_min[2]) out->bbox_min[2] = cz - half;
        if(cx + half > out->bbox_max[0]) out->bbox_max[0] = cx + half;
        if(cy + half > out->bbox_max[1]) out->bbox_max[1] = cy + half;
        if(cz + half > out->bbox_max[2]) out->bbox_max[2] = cz + half;
        found_any = 1;
    };
    std::vector<int> my_leaves_bbox;
    try {let_collect_owned_topleaves(my_leaves_bbox);} catch(const std::bad_alloc &) {my_leaves_bbox.clear();}
    if(!my_leaves_bbox.empty())
    {
        for(int i : my_leaves_bbox) {fold_leaf_bbox(i);}
    }
    else
    {
        for(int i = 0; i < NTopleaves; i++) {if(DomainTask[i] == ThisTask) {fold_leaf_bbox(i);}}
    }
    if(!found_any)
    {
        /* No local topleaves -> no real cover.  Set a degenerate origin bbox; the
         * has_cover flag below marks this rank so senders ship it nothing (the
         * no-real-receiver guard in let_pack_for_rank).  Without that flag the
         * degenerate cover + min_OldAcc==0 would make the relative criterion open
         * every node and over-ship the whole tree to an empty rank. */
        for(int k = 0; k < 3; k++) {out->bbox_min[k] = out->bbox_max[k] = 0.0;}
    }
    else
    {
        for(int k = 0; k < 3; k++) {
            out->bbox_min[k] = let_canon_zero(out->bbox_min[k]);
            out->bbox_max[k] = let_canon_zero(out->bbox_max[k]);
        }
    }
    out->has_cover = found_any;   /* >=1 owned topleaf -> a real cover exists */

    /* Per-particle bounds -> CLUSTERS + WHOLE-RANK reduce (let_payload_targets). Each local target is bucketed to its
     * topleaf via the Father chain; owned targets form clusters by (topleaf, softening octave, displacement octave),
     * drifted ones ride an orphan record. The whole-rank payload scalars below are the reduce over all local targets --
     * a conservative wire-compat fallback (has_cover + empty-rank guard). */
    out->min_OldAcc = DBL_MAX;
    for(int t = 0; t < 6; t++) out->max_soft_by_type[t] = 0.0;
    out->min_soft = DBL_MAX;
    out->has_sink = 0;

    g_let_unbucketable = 0; g_let_unbucketable_first_id = -1;

    g_my_orphans_n = 0;   /* drift-orphan records rebuilt each payload compute */

    let_payload_targets(out);

    /* Resolve orphan-record sentinels to conservative bounds (same convention as the owned slice
     * below): min_OldAcc==DBL_MAX -> 0 (maximally-open relaccel), min_soft==DBL_MAX -> 0. A record
     * exists only if >=1 orphan target set min_soft, so min_soft!=DBL_MAX in practice; guard anyway. */
    for(int k = 0; k < g_my_orphans_n; k++)
    {
        struct LETOrphanRecord *r = &g_my_orphans[k];
        if(r->s.min_OldAcc == DBL_MAX) r->s.min_OldAcc = 0.0;
        if(r->s.min_soft   == DBL_MAX) r->s.min_soft   = 0.0;
        r->s.min_OldAcc       = let_canon_zero(r->s.min_OldAcc);
        r->s.min_soft         = let_canon_zero(r->s.min_soft);
        r->s.max_displacement = let_canon_zero(r->s.max_displacement);
        for(int t = 0; t < 6; t++) {r->s.max_soft_by_type[t] = let_canon_zero(r->s.max_soft_by_type[t]);}
    }
    out->n_orphans = g_my_orphans_n;

    /* Resolve whole-rank sentinels. NOTE: min_OldAcc==0 does NOT disable the relative criterion --
     * it makes t_aold=0, i.e. the relaccel test is MAXIMALLY OPEN (conservative). First-step/BH logic
     * is what actually avoids the branch; here we only preserve the conservative-zero semantics. */
    if(out->min_OldAcc == DBL_MAX) out->min_OldAcc = 0.0;  /* no positive OldAcc; conservative-zero (maximally open) */
    if(out->min_soft   == DBL_MAX) out->min_soft   = 0.0;  /* empty cover; conservative (opens softening) */
    out->min_OldAcc = let_canon_zero(out->min_OldAcc);
    out->min_soft   = let_canon_zero(out->min_soft);
    for(int t = 0; t < 6; t++) {out->max_soft_by_type[t] = let_canon_zero(out->max_soft_by_type[t]);}

    /* MY rule-1 cluster cover leaves, formed by let_payload_targets: one per distinct (topleaf, softening octave,
     * displacement octave) among the owned targets = tight member bbox + conservative member-max scalars. An empty owned
     * topleaf has no members, so it yields no cluster. This is the SSOT for the receiver cover -- exchanged to every
     * sender below; the whole-rank payload scalars are wire-compat only. */
    out->n_clusters = g_my_clusters_n;
    /* The relative-criterion activation is not shipped: the cell predicate recomputes it sender-side
     * from All.ErrTolTheta + the first-step test (both global, identical on every rank). */
}

static int let_resolve_gpu_orphans(const struct GpuLetOrphanRaw *raw, int n_raw)
{
    g_my_orphans_n = 0;
    for(int k = 0; k < n_raw; k++)
    {
        struct LETOrphanRecord *orp = let_my_orphan_for_topleaf(raw[k].topleaf);
        if(!orp) {return 0;}
        let_orphan_merge(orp, raw[k].oa, raw[k].soft, raw[k].disp, raw[k].type);
    }
    for(int k = 0; k < g_my_orphans_n; k++)
    {
        struct LETOrphanRecord *r = &g_my_orphans[k];
        if(r->s.min_OldAcc == DBL_MAX) r->s.min_OldAcc = 0.0;
        if(r->s.min_soft   == DBL_MAX) r->s.min_soft   = 0.0;
        r->s.min_OldAcc       = let_canon_zero(r->s.min_OldAcc);
        r->s.min_soft         = let_canon_zero(r->s.min_soft);
        r->s.max_displacement = let_canon_zero(r->s.max_displacement);
        for(int t = 0; t < 6; t++) {r->s.max_soft_by_type[t] = let_canon_zero(r->s.max_soft_by_type[t]);}
    }
    return 1;
}

#ifdef LET_GPU_VERIFY_BITWISE
static int g_verify_w1_rc = 0;
#endif

extern "C" void let_compute_local_payload(struct LETPerRankPayload *out)
{
#ifdef LET_GPU_VERIFY_BITWISE
    g_verify_w1_rc = -2;
#endif
    if(gizmo_gpu_is_host_backend() == 0)
    {
        struct LETPerRankPayload gpu_pay;
        struct LETClusterWire   *gpu_clus = NULL;
        struct GpuLetOrphanRaw  *gpu_orph = NULL;
        int gpu_clus_n = 0, gpu_orph_n = 0;
        long long gpu_unb = 0, gpu_unb_id = -1;
        const int gpu_rc = gpu_let_compute_local_payload(
            &gpu_pay, &gpu_clus, &gpu_clus_n, &gpu_orph, &gpu_orph_n, &gpu_unb, &gpu_unb_id);
#ifdef LET_GPU_VERIFY_BITWISE
        g_verify_w1_rc = gpu_rc;
#endif
        if(gpu_rc < 0)
        {
            free(gpu_clus);
            free(gpu_orph);
            memset(out, 0, sizeof(*out));
            g_my_clusters_n = 0;
            g_my_orphans_n = 0;
            g_let_unbucketable = 0;
            g_let_unbucketable_first_id = -1;
            g_let_cover_oom = 1;
            return;
        }
        if(gpu_rc > 0)
        {
            g_let_cover_oom = 0;
            if(!let_resolve_gpu_orphans(gpu_orph, gpu_orph_n))
            {
                free(gpu_clus);
                free(gpu_orph);
                memset(out, 0, sizeof(*out));
                g_my_clusters_n = 0;
                g_my_orphans_n = 0;
                g_let_unbucketable = 0;
                g_let_unbucketable_first_id = -1;
                g_let_cover_oom = 1;
                return;
            }
            free(gpu_orph);
            gpu_orph = NULL;
            gpu_pay.n_orphans = g_my_orphans_n;
#ifdef LET_GPU_VERIFY_BITWISE
            /* Dual-run verification: compare GPU outputs byte-for-byte against host reference. */
            std::vector<struct LETOrphanRecord> gpu_orph_snap;
            if(g_my_orphans_n > 0)
            {
                try
                {
                    gpu_orph_snap.assign(g_my_orphans, g_my_orphans + g_my_orphans_n);
                }
                catch(const std::bad_alloc &)
                {
                    free(gpu_clus);
                    memset(out, 0, sizeof(*out));
                    g_my_clusters_n = 0;
                    g_my_orphans_n = 0;
                    g_let_unbucketable = 0;
                    g_let_unbucketable_first_id = -1;
                    g_let_cover_oom = 1;
                    return;
                }
            }
            let_compute_local_payload_host(out);
            if(g_let_cover_oom == 0)
            {
                int mismatch = 0;
                if(memcmp(&gpu_pay, out, sizeof(struct LETPerRankPayload)) != 0)
                {
                    printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 1 payload] rank=%d: "
                           "gpu(has_cover=%d n_cl=%d n_or=%d oa=%.17g soft=%.17g sink=%d) vs "
                           "host(has_cover=%d n_cl=%d n_or=%d oa=%.17g soft=%.17g sink=%d)\n",
                           ThisTask, gpu_pay.has_cover, gpu_pay.n_clusters, gpu_pay.n_orphans,
                           gpu_pay.min_OldAcc, gpu_pay.min_soft, gpu_pay.has_sink,
                           out->has_cover, out->n_clusters, out->n_orphans,
                           out->min_OldAcc, out->min_soft, out->has_sink);
                    mismatch = 1;
                }
                if(gpu_clus_n != g_my_clusters_n ||
                   (gpu_clus_n > 0 && memcmp(gpu_clus, g_my_clusters, (size_t) gpu_clus_n * sizeof(struct LETClusterWire)) != 0))
                {
                    printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 1 clusters] rank=%d: gpu_n=%d host_n=%d\n",
                           ThisTask, gpu_clus_n, g_my_clusters_n);
                    mismatch = 1;
                }
                if((int) gpu_orph_snap.size() != g_my_orphans_n ||
                   (g_my_orphans_n > 0 && memcmp(gpu_orph_snap.data(), g_my_orphans, (size_t) g_my_orphans_n * sizeof(struct LETOrphanRecord)) != 0))
                {
                    printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 1 orphans] rank=%d: gpu_n=%d host_n=%d\n",
                           ThisTask, (int) gpu_orph_snap.size(), g_my_orphans_n);
                    mismatch = 1;
                }
                if(gpu_unb != g_let_unbucketable || gpu_unb_id != g_let_unbucketable_first_id)
                {
                    printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 1 unbucketable] rank=%d: gpu=(%lld,%lld) host=(%lld,%lld)\n",
                           ThisTask, gpu_unb, gpu_unb_id, g_let_unbucketable, g_let_unbucketable_first_id);
                    mismatch = 1;
                }
                if(mismatch) {fflush(stdout); free(gpu_clus); endrun(90001091); return;}
            }
            free(gpu_clus);
            return;
#else
            *out = gpu_pay;
            g_let_unbucketable = gpu_unb;
            g_let_unbucketable_first_id = gpu_unb_id;
            if(gpu_clus_n > 0)
            {
                free(g_my_clusters);
                g_my_clusters = gpu_clus;
                g_my_clusters_cap = gpu_clus_n;
                g_my_clusters_n = gpu_clus_n;
            }
            else
            {
                free(gpu_clus);
                g_my_clusters_n = 0;
            }
            return;
#endif
        }
    }
    let_compute_local_payload_host(out);
}

/* ----------------------------------------------------------------------
 * Step 2: payload exchange (Allgather)
 * ---------------------------------------------------------------------- */
extern "C" int let_exchange_payloads(const struct LETPerRankPayload *local,
                                      struct LETPerRankPayload *all_ranks)
{
    return MPI_Allgather(local, sizeof(struct LETPerRankPayload), MPI_BYTE,
                         all_ranks, sizeof(struct LETPerRankPayload), MPI_BYTE,
                         MPI_COMM_WORLD);
}

/* ============================================================================
 * Per-receiver COVER TREE. Receiver R's owned-topleaf boxes ([center-len/2,
 * center+len/2]) arranged as a balanced binary AABB tree, so essentiality tests
 * each source node against a HIERARCHY of compact per-topleaf covers instead of
 * one whole-rank union box. A single union box spans ~the whole domain for a
 * spatially-spread rank, driving min_dist(node,cover)->0, which defeats the PM
 * cutoff + theta cull and imports ~the whole global tree; per-topleaf covers
 * restore that selectivity. Built sender-side each exchange from R's exchanged
 * cluster and orphan records (each box widened by its record's max_displacement)
 * and the replicated top-tree geometry; the opening
 * predicate itself (gravtree_open_decision_cell) is untouched -- this only
 * refines which cover boxes feed it. Scratch is grown once and reused across
 * receivers/exchanges (no allocation in the pack recursion); the tree for the
 * receiver currently being packed is held in the pack context, set by
 * let_pack_for_rank before its pack loop (or, for a destination packed in runs,
 * lent to each worker by let_pack_destinations_in_runs).
 * ========================================================================== */
/* struct LETCoverNode is defined in gpu_let_pack.h so host cover BVHs and device
 * let_cover_opens_dev() share a single layout. */
/* Opening-criterion terms that do not vary within a build: the mesh cutoff and whether this is the
 * first step, both read from run-wide state. They were being recomputed for every source node the
 * pack visited, for every destination rank; let_refresh_open_constants() sets them once per pack.
 * They are WRITTEN ONLY by that refresh, before the pack begins, and are read-only for the whole of
 * it -- so a pack that is later divided among threads shares them safely, but anything that would
 * write them from inside the pack has to become part of a per-pack context instead. */
static double g_let_rcut = 0.0, g_let_rcut2 = 0.0;
static int    g_let_is_first_step = 0;

static void let_refresh_open_constants(void)
{
    g_let_rcut = 0.0;
#ifdef PMGRID
    g_let_rcut = (double) All.Rcut[0];
#ifdef PM_PLACEHIGHRESREGION
    if((double) All.Rcut[1] > g_let_rcut) g_let_rcut = (double) All.Rcut[1];
#endif
#endif
    g_let_rcut2 = g_let_rcut * g_let_rcut;
    /* Same first-step value the walk uses (hybrid opening: relative suppressed on step 0). */
    g_let_is_first_step = (All.Ti_Current == 0 && RestartFlag != 1) ? 1 : 0;
}

/* Everything one pack of one destination rank mutates, held together rather than spread across
 * file scope.  With a single pack running this only names the state; it is what lets a later pack
 * give each worker its own, since the cover is rebuilt per destination and its leaf array is
 * partitioned in place.  The buffers persist between packs so a destination reuses the previous
 * one's storage instead of reallocating. */
struct let_kw { int key; int wire; };

struct LETPackContext {
    struct LETCoverNode *cover;          /* AABB-tree nodes, root at index 0 */
    int                  cover_cap;
    int                  cover_n;        /* nodes used by the current build */
    int                  cover_max_depth;/* maximum root-to-leaf depth of the current cover tree */
    int                  cover_balanced_off; /* optional median tree, after the wire decision tree */
    bool                 cover_build_balanced; /* materialize the median tree with the lazy cover */
    int                  last_open_leaf; /* hint: most recent cover leaf that opened a node (-1 if none) */
    int                  cover_lazy_rank;/* >= 0 when cover_root_stub holds rank R's root aggregate only (BVH deferred) */
    struct LETCoverNode  cover_root_stub;/* precomputed root aggregate for lazy BVH materialization */
    struct LETCoverLeaf *cover_leaves;   /* this destination's cover leaves (clusters + orphans),
                                          * each an arbitrary AABB plus its opening scalars by value;
                                          * partitioned in place by cover_build */
    int                  cover_leaf_cap;
    /* what the pack has to report once it is finished */
    long long malformed_singleton;
    int       malformed_singleton_first;   /* lowest malformed node index this pack saw */
    long      realloc_fail_msgs;         /* rate-limits the realloc-failure message */
    int       pack_oom;
    /* Wire-buffer accounting for this worker: live tracks currently allocated bytes owned by this
     * worker (scratch + finalized streams it produced), peak tracks the high-water mark so repeated
     * per-destination realloc/shrink cycles never sum past the real peak. */
    long long wire_live_bytes;
    long long wire_peak_bytes;
    long long wire_failed_bytes;
    /* One destination's full records, packed and relabelled here and then encoded; reused by every
     * destination this worker takes, grown as the largest needs, and released after the packs. */
    struct LETNodeWire *scratch;
    int                 scratch_cap;
    /* Parallel to scratch[0..scratch_cap) during streaming mode (stream_compact_cache != 0):
     * >= 0 holds the particle index of a pre-encoded compact LEAF in g_let_leaf_cache.wire_bytes,
     * -1 marks a full record stored in scratch[]. */
    int                *scratch_cached_p;
    int                 scratch_cached_p_cap;
    int                 stream_compact_cache;
    int                 compact_cache_oom;
    /* Reusable per-worker sender->wire map for let_relabel_subtree; grown on demand and released after packs. */
    struct let_kw      *relabel_map;
    int                 relabel_map_cap;
    /* the kind byte and encoded payload stream of the destination being encoded */
    unsigned char *wire_kinds;   size_t wire_kinds_cap;
    unsigned char *wire_payload; size_t wire_payload_cap;
    /* single-particle leaves this pack sent plain-compact, RT-compact, compact, and in full */
    long long leaves_plain, leaves_rt, leaves_compact, leaves_full;
    /* shipped records found carrying the kicked bit (must stay 0), and the lowest such node */
    long long kicked_records;
    int       kicked_records_first;
    /* opening-predicate evaluations this pack made against receiver covers (per-build LET phase report) */
    long long open_evals;
#if TREE_LEAF_BUCKET_SIZE > 1
    /* One multi-particle leaf's members, gathered once and then used EITHER to accumulate that
     * leaf's aggregate OR to emit the members' own wires -- never gathered twice.  Grown once to
     * the leaf size and reused by every leaf this worker packs, for every destination, because the
     * leaf size is a user parameter that may run to thousands. */
    moment_particle_src<MyFloat> *member_src;
    int                          *member_idx;
    int                           member_cap;
#endif
};

/* One packing context per worker.  Sized once for the thread count and kept, so the cover
 * buffers a destination grows are reused by the next destination that worker takes. */
static struct LETPackContext *g_pack_ctx = NULL;
static int                    g_pack_ctx_n = 0;

static int let_pack_workers(void)
{
#ifdef _OPENMP
    int n = omp_get_max_threads();
    return (n > 0) ? n : 1;
#else
    return 1;
#endif
}

static inline void let_wire_note_delta(struct LETPackContext *pk, long long delta)
{
    pk->wire_live_bytes += delta;
    if(pk->wire_live_bytes > pk->wire_peak_bytes) {pk->wire_peak_bytes = pk->wire_live_bytes;}
}

/* Grow the pool to the requested worker count and clear what each pack reports; the buffers are
 * left alone so they carry over between exchanges. */
static int let_pack_contexts_prepare(int want)
{
    if(want < 1) {want = 1;}
    if(want > g_pack_ctx_n)
    {
        struct LETPackContext *np = (struct LETPackContext *) realloc(g_pack_ctx, (size_t) want * sizeof(struct LETPackContext));
        /* Refused: keep the pool we already have.  The pack then runs on that many workers --
         * never more, because a worker without its own scratch would share another's. */
        if(!np) {return g_pack_ctx_n;}
        memset(np + g_pack_ctx_n, 0, (size_t)(want - g_pack_ctx_n) * sizeof(struct LETPackContext));
        g_pack_ctx = np; g_pack_ctx_n = want;
    }
    for(int t = 0; t < g_pack_ctx_n; t++)
    {
        g_pack_ctx[t].cover_n = 0;
        g_pack_ctx[t].cover_max_depth = 0;
        g_pack_ctx[t].last_open_leaf = -1;
        g_pack_ctx[t].cover_lazy_rank = -1;
        g_pack_ctx[t].malformed_singleton = 0; g_pack_ctx[t].malformed_singleton_first = -1;
        g_pack_ctx[t].realloc_fail_msgs = 0;   g_pack_ctx[t].pack_oom = 0;
        g_pack_ctx[t].compact_cache_oom = 0;
        g_pack_ctx[t].wire_live_bytes = 0;     g_pack_ctx[t].wire_peak_bytes = 0;
        g_pack_ctx[t].wire_failed_bytes = 0;
        g_pack_ctx[t].kicked_records = 0;      g_pack_ctx[t].kicked_records_first = -1;
        g_pack_ctx[t].open_evals = 0;
        g_pack_ctx[t].leaves_plain = 0;        g_pack_ctx[t].leaves_rt = 0;
        g_pack_ctx[t].leaves_compact = 0;      g_pack_ctx[t].leaves_full = 0;
    }
    return g_pack_ctx_n;
}

/* Union box of the leaf range [lo,hi) into out[bmin/bmax] (cover leaves carry their own AABB). */
static void cover_union_box(struct LETPackContext *pk, int lo, int hi, double bmin[3], double bmax[3])
{
    bmin[0]=bmin[1]=bmin[2]= DBL_MAX;
    bmax[0]=bmax[1]=bmax[2]=-DBL_MAX;
    for(int k = lo; k < hi; k++) {
        const struct LETCoverLeaf *L = &pk->cover_leaves[k];
        for(int d = 0; d < 3; d++) {
            if(L->bmin[d] < bmin[d]) bmin[d] = L->bmin[d];
            if(L->bmax[d] > bmax[d]) bmax[d] = L->bmax[d];
        }
    }
}

/* The object median bounds depth by ceil(log2(nleaf)), even for coincident centers
 * and sink outliers. Retain the spatial partition for exact wire decisions: rounded
 * aggregate distances at a strict opening threshold can depend on the partition. */
static int cover_build(struct LETPackContext *pk, int lo, int hi, int depth, bool spatial)
{
    if(depth > pk->cover_max_depth) {pk->cover_max_depth = depth;}
    int idx = pk->cover_n++;
    double bmin[3], bmax[3];
    cover_union_box(pk, lo, hi, bmin, bmax);
    for(int d = 0; d < 3; d++) {
        pk->cover[idx].cen[d]  = 0.5 * (bmin[d] + bmax[d]);
        pk->cover[idx].half[d] = 0.5 * (bmax[d] - bmin[d]);
    }
    if(hi - lo <= 1) {
        pk->cover[idx].c0 = -1; pk->cover[idx].c1 = -1;
        /* leaf: this cover leaf's opening scalars (a rule-1 cluster, or an orphan record) */
        const struct LETTopleafScalars *s = &pk->cover_leaves[lo].s;
        {double m = 0.0; for(int t = 0; t < 6; t++) if(s->max_soft_by_type[t] > m) m = s->max_soft_by_type[t];
         pk->cover[idx].max_soft = m;}
        pk->cover[idx].aold_min = s->min_OldAcc * All.ErrTolForceAcc;
        pk->cover[idx].min_soft = s->min_soft;
        pk->cover[idx].has_sink = s->has_sink;
        return idx;
    }

    int ax = 0; double ext = bmax[0] - bmin[0];
    if(bmax[1] - bmin[1] > ext) { ax = 1; ext = bmax[1] - bmin[1]; }
    if(bmax[2] - bmin[2] > ext) { ax = 2; ext = bmax[2] - bmin[2]; }
    int mid = lo + (hi - lo) / 2;
    if(spatial) {
        const double split = 0.5 * (bmin[ax] + bmax[ax]);
        int i = lo, j = hi - 1;
        while(i <= j) {
            while(i <= j && 0.5 * (pk->cover_leaves[i].bmin[ax] + pk->cover_leaves[i].bmax[ax]) < split) {i++;}
            while(i <= j && 0.5 * (pk->cover_leaves[j].bmin[ax] + pk->cover_leaves[j].bmax[ax]) >= split) {j--;}
            if(i < j) {std::swap(pk->cover_leaves[i++], pk->cover_leaves[j--]);}
        }
        if(i > lo && i < hi) {mid = i;}
    } else {
        std::nth_element(pk->cover_leaves + lo, pk->cover_leaves + mid, pk->cover_leaves + hi,
                         [ax](const LETCoverLeaf &a, const LETCoverLeaf &b) {
                             return a.bmin[ax] + a.bmax[ax] < b.bmin[ax] + b.bmax[ax];
                         });
    }

    int l = cover_build(pk, lo, mid, depth + 1, spatial);
    int r = cover_build(pk, mid, hi, depth + 1, spatial);
    pk->cover[idx].c0 = l; pk->cover[idx].c1 = r;
    /* internal node: combine children conservatively (easiest-to-open per field) */
    pk->cover[idx].max_soft = (pk->cover[l].max_soft > pk->cover[r].max_soft) ? pk->cover[l].max_soft : pk->cover[r].max_soft;
    pk->cover[idx].aold_min = (pk->cover[l].aold_min < pk->cover[r].aold_min) ? pk->cover[l].aold_min : pk->cover[r].aold_min;
    pk->cover[idx].min_soft = (pk->cover[l].min_soft < pk->cover[r].min_soft) ? pk->cover[l].min_soft : pk->cover[r].min_soft;
    pk->cover[idx].has_sink = pk->cover[l].has_sink | pk->cover[r].has_sink;
    return idx;
}

/* Build receiver R's cover tree into the pack context's scratch (root = index 0).
 * Leaves cover_n = 0 if R owns no topleaves (caller's has_cover guard already
 * excludes that case). realloc failure -> loud controlled stop, never a segfault. */
static void let_build_cover_tree(struct LETPackContext *pk, int R, bool build_balanced = false)
{
    pk->cover_n = 0;
    pk->cover_max_depth = 0;
    pk->cover_balanced_off = 0;
    pk->last_open_leaf = -1;
    pk->cover_lazy_rank = -1;
    /* Cover leaves = R's rule-1 clusters (bbox + scalars, straight from the exchange) + R's drift-orphan
     * records (extra leaves at foreign-topleaf boxes). An empty owned topleaf produced no clusters, so it
     * contributes nothing -- the old populated=0 exclusion is now structural. */
    int ncl    = (g_cluster_off ? g_cluster_off[R + 1] - g_cluster_off[R] : 0);
    int n_orph = (g_orphan_off  ? g_orphan_off[R + 1]  - g_orphan_off[R]  : 0);
    int cap_need = ncl + n_orph;
    if(cap_need == 0) return;
    if(pk->cover_leaf_cap < cap_need) {
        struct LETCoverLeaf *nl = (struct LETCoverLeaf *) realloc(pk->cover_leaves, (size_t) cap_need * sizeof(struct LETCoverLeaf));
        if(!nl) {
            printf("let_build_cover_tree: cover-leaf realloc failed (cap_need=%d, rank=%d). Stopping.\n",
                   cap_need, ThisTask); fflush(stdout);
            pk->pack_oom = 1;
            return;
        }
        pk->cover_leaves = nl; pk->cover_leaf_cap = cap_need;
    }
    int nleaf = 0;
    /* R's clusters: bbox (already widened by max_displacement at producer) + packed scalars. */
    for(int k = (g_cluster_off ? g_cluster_off[R] : 0); k < (g_cluster_off ? g_cluster_off[R + 1] : 0); k++) {
        const struct LETClusterWire *w = &g_cluster_all[k];
        struct LETCoverLeaf *L = &pk->cover_leaves[nleaf++];
        for(int d = 0; d < 3; d++) { L->bmin[d] = w->bmin[d]; L->bmax[d] = w->bmax[d]; }
        double ms = 0.0; int hs = 0;
        let_cluster_unpack_wire(w, &ms, &hs);
        L->s.min_OldAcc = w->min_OldAcc;
        L->s.max_soft_by_type[0] = ms;
        for(int t = 1; t < 6; t++) { L->s.max_soft_by_type[t] = 0.0; }
        L->s.min_soft = w->min_soft;
        L->s.max_displacement = 0.0;   /* already widened in LETClusterWire */
        L->s.has_sink = hs;
        L->s.populated = 1;
    }
    const int n_cluster_leaves = nleaf;
    /* R's drift-orphans: geometry = the reached foreign topleaf's box (replicated top-tree geometry, valid on
     * every rank), scalars = the merged orphan record. Conservative completeness extension -- never drops coverage. */
    for(int k = (g_orphan_off ? g_orphan_off[R] : 0); k < (g_orphan_off ? g_orphan_off[R + 1] : 0); k++) {
        int t  = g_orphan_all[k].topleaf;
        int no = (t >= 0 && t < NTopleaves) ? DomainNodeIndex[t] : -1;
        if(no < All.TreeNodeIndexBase || no >= All.TreeNodeIndexBase + MaxNodes) continue;
        double h = 0.5 * (double) Nodes[no].len;
        struct LETCoverLeaf *L = &pk->cover_leaves[nleaf++];
        for(int d = 0; d < 3; d++) { L->bmin[d] = (double) Nodes[no].center[d] - h; L->bmax[d] = (double) Nodes[no].center[d] + h; }
        L->s = g_orphan_all[k].s;
    }
    /* Widen drift-orphan leaves by their max_displacement (cluster leaves were already widened at producer). */
    for(int k = n_cluster_leaves; k < nleaf; k++) {
        const double d = pk->cover_leaves[k].s.max_displacement;
        for(int dim = 0; dim < 3; dim++) {pk->cover_leaves[k].bmin[dim] -= d; pk->cover_leaves[k].bmax[dim] += d;}
    }
    if(nleaf == 0) return;
    int need = 2 * nleaf;                  /* balanced tree over nleaf leaves has <= 2*nleaf-1 nodes */
    if(pk->cover_cap < need) {
        struct LETCoverNode *nc = (struct LETCoverNode *) realloc(pk->cover, (size_t) need * sizeof(struct LETCoverNode));
        if(!nc) {
            printf("let_build_cover_tree: cover-node realloc failed (need=%d, rank=%d). Stopping.\n",
                   need, ThisTask); fflush(stdout);
            pk->pack_oom = 1;
            return;
        }
        pk->cover = nc; pk->cover_cap = need;
    }
    cover_build(pk, 0, nleaf, 0, true);         /* wire decision root = node 0 */
    if(build_balanced && nleaf > 1 && nleaf <= (1 << 20) && pk->cover_max_depth < 62) {
        const int both = 2 * pk->cover_n;
        if(pk->cover_cap < both) {
            auto *nc = (LETCoverNode *) realloc(pk->cover, (size_t) both * sizeof(LETCoverNode));
            if(!nc) {return;}                  /* the wire decision tree is already usable */
            pk->cover = nc;
            pk->cover_cap = both;
        }
        const int spatial_depth = pk->cover_max_depth;
        pk->cover_balanced_off = pk->cover_n;
        cover_build(pk, 0, nleaf, 0, false);
        pk->cover_n = pk->cover_balanced_off;
        pk->cover_max_depth = spatial_depth;
    }
}

/* Compute rank R's root cover aggregate node in O(ncl + n_orph) without allocating or partitioning
 * a BVH. Returns the number of cover leaves (>0 iff R has a non-empty cover). Exact match to node 0
 * of let_build_cover_tree(pk, R). */
static int let_compute_rank_root_agg(int R, struct LETCoverNode *out)
{
    double rmin[3] = { DBL_MAX,  DBL_MAX,  DBL_MAX};
    double rmax[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    out->cen[0] = out->cen[1] = out->cen[2] = 0.0;
    out->half[0] = out->half[1] = out->half[2] = 0.0;
    out->max_soft = 0.0;
    out->aold_min = DBL_MAX;
    out->min_soft = DBL_MAX;
    out->has_sink = 0;
    out->c0 = -1;
    out->c1 = -1;
    int nleaf = 0;
    auto merge_leaf = [&](const double bmin[3], const double bmax[3], const struct LETTopleafScalars &s) {
        const double d = s.max_displacement;
        for(int dim = 0; dim < 3; dim++) {
            const double lo = bmin[dim] - d, hi = bmax[dim] + d;
            if(lo < rmin[dim]) {rmin[dim] = lo;}
            if(hi > rmax[dim]) {rmax[dim] = hi;}
        }
        double m = 0.0;
        for(int t = 0; t < 6; t++) {if(s.max_soft_by_type[t] > m) {m = s.max_soft_by_type[t];}}
        if(m > out->max_soft) {out->max_soft = m;}
        const double ao = s.min_OldAcc * All.ErrTolForceAcc;
        if(ao < out->aold_min) {out->aold_min = ao;}
        if(s.min_soft < out->min_soft) {out->min_soft = s.min_soft;}
        out->has_sink |= s.has_sink;
        nleaf++;
    };
    const int c0 = g_cluster_off ? g_cluster_off[R] : 0;
    const int c1 = g_cluster_off ? g_cluster_off[R + 1] : 0;
    for(int k = c0; k < c1; k++) {
        const struct LETClusterWire *w = &g_cluster_all[k];
        for(int dim = 0; dim < 3; dim++) {
            if(w->bmin[dim] < rmin[dim]) {rmin[dim] = w->bmin[dim];}
            if(w->bmax[dim] > rmax[dim]) {rmax[dim] = w->bmax[dim];}
        }
        double ms = 0.0; int hs = 0;
        let_cluster_unpack_wire(w, &ms, &hs);
        if(ms > out->max_soft) {out->max_soft = ms;}
        const double ao = w->min_OldAcc * All.ErrTolForceAcc;
        if(ao < out->aold_min) {out->aold_min = ao;}
        if(w->min_soft < out->min_soft) {out->min_soft = w->min_soft;}
        out->has_sink |= hs;
        nleaf++;
    }
    const int o0 = g_orphan_off ? g_orphan_off[R] : 0;
    const int o1 = g_orphan_off ? g_orphan_off[R + 1] : 0;
    for(int k = o0; k < o1; k++) {
        const int t = g_orphan_all[k].topleaf;
        const int no = (t >= 0 && t < NTopleaves) ? DomainNodeIndex[t] : -1;
        if(no < All.TreeNodeIndexBase || no >= All.TreeNodeIndexBase + MaxNodes) {continue;}
        const double h = 0.5 * (double) Nodes[no].len;
        const double bmin[3] = {(double) Nodes[no].center[0] - h, (double) Nodes[no].center[1] - h, (double) Nodes[no].center[2] - h};
        const double bmax[3] = {(double) Nodes[no].center[0] + h, (double) Nodes[no].center[1] + h, (double) Nodes[no].center[2] + h};
        merge_leaf(bmin, bmax, g_orphan_all[k].s);
    }
    if(nleaf > 0) {
        for(int dim = 0; dim < 3; dim++) {
            out->cen[dim]  = 0.5 * (rmin[dim] + rmax[dim]);
            out->half[dim] = 0.5 * (rmax[dim] - rmin[dim]);
        }
    }
    if(nleaf > 1) {out->c0 = -2;}   /* >1 leaf: materialize full BVH only if root opens */
    return nleaf;
}

static inline void let_init_cover_root_only(struct LETPackContext *pk, int R,
                                            const struct LETCoverNode *root_agg, int nleaf, bool build_balanced)
{
    pk->cover_n = 0;
    pk->cover_max_depth = 0;
    pk->cover_balanced_off = 0;
    pk->cover_build_balanced = build_balanced;
    pk->last_open_leaf = -1;
    if(nleaf <= 0) {
        pk->cover_lazy_rank = -1;
        return;
    }
    pk->cover_root_stub = *root_agg;
    pk->cover_lazy_rank = R;
    pk->cover_n = 1;
}

struct LETSourceQuery {
    double cen[3], com[3], len, mass, soft;
    int n_sink;
};

static LETSourceQuery let_source_node_query(int no)
{
    const auto &node = Nodes[no];
    LETSourceQuery q = {{(double) node.center[0], (double) node.center[1], (double) node.center[2]},
                        {(double) node.u.d.s[0], (double) node.u.d.s[1], (double) node.u.d.s[2]},
                        let_node_len_over_tree_lifetime(no, (double) node.len),
                        (double) node.u.d.mass, (double) node.maxsoft, 0};
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
    q.n_sink = node.N_SINK;
#endif
    return q;
}

struct LETSourceBounds {
    double cen[3], half;
    double min_len, max_len, max_mass, max_soft;
    bool has_sink;
};

struct LETCoverFrontier {
    LETSourceBounds source;
    int nodes[64];   /* -2 closed, -1 exact test, otherwise index of the two children */
    int n;
};

/* The bucket emitter uses the same essentiality entry point as source nodes. A
 * scoped worker-local frontier lets both its cached and fresh candidates use their
 * actual COM, geometry and lifetime-widened length in the same containment test. */
static thread_local LETCoverFrontier *let_active_frontier = NULL;

struct LETCoverFrontierScope {
    LETCoverFrontier *previous;
    explicit LETCoverFrontierScope(LETCoverFrontier *frontier) : previous(let_active_frontier)
    {
        let_active_frontier = frontier;
    }
    ~LETCoverFrontierScope() {let_active_frontier = previous;}
};

static bool let_source_query_in_bounds(const LETSourceQuery &q, const LETSourceBounds &b)
{
    if(!(q.len >= b.min_len && q.len <= b.max_len && q.mass >= 0 && q.mass <= b.max_mass &&
         q.soft >= 0 && q.soft <= b.max_soft && (q.n_sink <= 0 || b.has_sink))) {return false;}
    for(int d = 0; d < 3; d++) {
        if(!(fabs(q.cen[d] - b.cen[d]) <= b.half && fabs(q.com[d] - b.cen[d]) <= b.half)) {return false;}
    }
    return true;
}

static bool let_cover_bounds_enabled(double len)
{
#if defined(BOX_PERIODIC) && !defined(GRAVITY_NOT_PERIODIC)
#if (BOX_SHEARING > 1) && !defined(BOX_REFLECT_Y) && !defined(BOX_OUTFLOW_Y)
    return false;                    /* the coupled y wrap is discontinuous in x */
#else
    return len < 0.5 * std::min({boxHalf_X, boxHalf_Y, boxHalf_Z});
#endif
#else
    (void) len;
    return true;
#endif
}

/* The unsigned single-image distance is 1-Lipschitz in each orthogonal axis.
 * Both the source COM and its geometric center lie in b's cube. Expand the
 * distance interval by the cube's radius and roundoff before squaring. On a
 * wrapped axis also require the actual range to stay within the region where
 * the core's second wrap of the reduced distances is idempotent. */
static bool let_source_cover_distances(const LETSourceBounds &b, const LETCoverNode &c,
                                       double lower[3], double upper[3], bool bound_cover_descendants = false)
{
    /* Leave room for the relative test's distance^4 times acceleration. */
    if(!let_cover_bounds_enabled(b.max_len) || !(b.half >= 0 && b.half < 1e50 &&
       b.max_len >= 0 && b.max_len < 1e50 && b.max_mass >= 0 && b.max_mass < 1e50 &&
       b.max_soft >= 0 && b.max_soft < 1e50 && c.aold_min >= 0 && c.aold_min < 1e50 &&
       c.min_soft >= 0 && c.max_soft >= c.min_soft && c.max_soft < 1e50)) {return false;}

    const double periodic_half[3] = {
#if defined(BOX_PERIODIC) && !defined(GRAVITY_NOT_PERIODIC) && !defined(BOX_REFLECT_X) && !defined(BOX_OUTFLOW_X)
        boxHalf_X,
#else
        DBL_MAX,
#endif
#if defined(BOX_PERIODIC) && !defined(GRAVITY_NOT_PERIODIC) && !defined(BOX_REFLECT_Y) && !defined(BOX_OUTFLOW_Y)
        boxHalf_Y,
#else
        DBL_MAX,
#endif
#if defined(BOX_PERIODIC) && !defined(GRAVITY_NOT_PERIODIC) && !defined(BOX_REFLECT_Z) && !defined(BOX_OUTFLOW_Z)
        boxHalf_Z
#else
        DBL_MAX
#endif
    };
    double delta[3] = {b.cen[0] - c.cen[0], b.cen[1] - c.cen[1], b.cen[2] - c.cen[2]};
    gravity_box_nearest_image(delta[0], delta[1], delta[2], -1);
    for(int d = 0; d < 3; d++) {
        const double scale = fabs(b.cen[d]) + fabs(c.cen[d]) + c.half[d] + b.half;
        if(!(scale < 1e50 && c.half[d] >= 0)) {return false;}
        const double wrap_scale = (periodic_half[d] == DBL_MAX) ? 0.0 : periodic_half[d];
        const double radius = b.half + 32 * DBL_EPSILON * (scale + wrap_scale) + DBL_MIN;
        const double dist = fabs(delta[d]) - c.half[d];
        const double cover_radius = bound_cover_descendants ? c.half[d] : 0.0;
        if(!(fabs(b.cen[d] - c.cen[d]) + radius + cover_radius <= 3 * periodic_half[d])) {return false;}
        lower[d] = std::max(0.0, dist - radius);
        upper[d] = std::min(periodic_half[d], std::max(0.0, dist + radius));
    }
    return true;
}

static bool let_source_bound_opens(LETPackContext *pk, const LETCoverNode &c, const double dist[3],
                                   double len, double mass, double soft, int n_sink)
{
    pk->open_evals++;
    return gravtree_open_decision_from_distances(dist[0]*dist[0] + dist[1]*dist[1] + dist[2]*dist[2],
        dist[0], dist[1], dist[2], c.max_soft, c.min_soft, c.aold_min, c.has_sink ? 5 : 0,
        len, mass, soft, g_let_rcut, g_let_rcut2, n_sink, g_let_is_first_step) == GRAV_OPEN_NODE;
}

/* Open the cover branch for every possible child before dropping its ancestor
 * test, and drop a closed branch only if even the closest, heaviest, longest
 * and softest allowed source cannot open it. PM's veto uses the same distances
 * and size extremum. A mixed result stays in the frontier for the exact query. */
static void let_init_cover_frontier(LETCoverFrontier &frontier, const LETSourceQuery &parent)
{
    frontier.source = {{parent.cen[0], parent.cen[1], parent.cen[2]},
                       0.5 * parent.len * (1.0 + 1e-12), parent.len / 16.0, parent.len,
                       parent.mass, parent.soft, parent.n_sink > 0};
    frontier.n = -1;   /* build only after a contained query misses its exact opener hint */
}

static bool let_refine_cover_frontier(LETPackContext *pk, LETCoverFrontier &frontier, int fi, int ci)
{
    frontier.nodes[fi] = -1;
    const LETCoverNode &c = pk->cover[ci];
    const LETSourceBounds &b = frontier.source;
    double lower[3], upper[3];
    if(!let_source_cover_distances(b, c, lower, upper)) {return true;}
    if(c.c0 >= 0 && let_source_bound_opens(pk, c, upper, b.min_len, 0, 0, 0)) {
        const int children = frontier.n;
        if(children + 2 > 64) {return false;}
        frontier.nodes[fi] = children;
        frontier.n += 2;
        return let_refine_cover_frontier(pk, frontier, children, c.c0) &&
               let_refine_cover_frontier(pk, frontier, children + 1, c.c1);
    }
    if(!let_source_bound_opens(pk, c, lower, b.max_len, b.max_mass, b.max_soft, b.has_sink)) {frontier.nodes[fi] = -2;}
    return true;
}

static void let_build_cover_frontier(LETPackContext *pk, LETCoverFrontier &frontier)
{
    frontier.nodes[0] = -1;
    frontier.n = 1;
    if(pk->cover_n <= 1 || pk->cover_lazy_rank >= 0 || pk->cover_max_depth >= 62 ||
       !let_cover_bounds_enabled(frontier.source.max_len)) {return;}

    if(!let_refine_cover_frontier(pk, frontier, 0, 0)) {
        frontier.nodes[0] = -1;
        frontier.n = 1;
    }
}

/* The wire walk prunes a subtree whose aggregate does not open, and stops as
 * soon as a leaf opens. Keep its original traversal order and stack guard. */
static int let_cover_opens(struct LETPackContext *pk, double cx, double cy, double cz,
                           double sx, double sy, double sz,
                           double len, double mass, double maxsoft, int node_nsink,
                           double rcut, double rcut2, int is_first_step,
                           int hint_leaf, int *opener_out)
{
    if(opener_out) {*opener_out = -1;}
    if(pk->cover_n <= 0) return 0;
    if(pk->cover_lazy_rank >= 0) {
        const struct LETCoverNode *cn = &pk->cover_root_stub;
        pk->open_evals++;
        gravtree_open_t d = gravtree_open_decision_cell_ch(cx, cy, cz, sx, sy, sz, len, mass, maxsoft,
            node_nsink, cn->cen, cn->half,
            cn->max_soft, cn->min_soft, cn->aold_min, cn->has_sink, rcut, rcut2, is_first_step);
        if(d != GRAV_OPEN_NODE) return 0;           /* root aggregate does not open -> skip BVH build entirely */
        if(cn->c0 == -1) {pk->last_open_leaf = 0; if(opener_out) {*opener_out = 0;} return 1;} /* single-leaf cover opened */
        const int R = pk->cover_lazy_rank;
        let_build_cover_tree(pk, R, pk->cover_build_balanced);
        if(pk->pack_oom || pk->cover_n <= 0) return 0;
    }
    /* O(1) parent-opener fast test: if the cover leaf that opened the parent source node also
     * opens this child, short-circuit immediately (conservative superset, never under-ships). */
    if(hint_leaf >= 0 && hint_leaf < pk->cover_n && pk->cover[hint_leaf].c0 < 0)
    {
        const struct LETCoverNode *hn = &pk->cover[hint_leaf];
        pk->open_evals++;
        if(gravtree_open_decision_cell_ch(cx, cy, cz, sx, sy, sz, len, mass, maxsoft,
               node_nsink, hn->cen, hn->half,
               hn->max_soft, hn->min_soft, hn->aold_min, hn->has_sink,
               rcut, rcut2, is_first_step) == GRAV_OPEN_NODE)
        {
            pk->last_open_leaf = hint_leaf;
            if(opener_out) {*opener_out = hint_leaf;}
            return 1;
        }
    }
    /* Branch-priority hint: cover_build assigns preorder DFS indices so left subtree = [c0, c1)
     * and right subtree = [c1, ...).  Pushing the branch containing last_open_leaf second on the
     * LIFO stack pops it first, preserving every ancestor test while reaching the opening leaf in
     * O(log N).  Restricted to covers whose max depth cannot reach the 64-slot stack guard so
     * branch ordering can never alter whether the depth guard fires. */
    const int hint = (pk->cover_max_depth < 62) ? pk->last_open_leaf : -1;
    struct CoverVisit {int ci, fi;};
    CoverVisit stack[64];
    int sp = 1;
    LETCoverFrontier *frontier = let_active_frontier;
    const LETSourceQuery q = {{cx, cy, cz}, {sx, sy, sz}, len, mass, maxsoft, node_nsink};
    stack[0] = {0, -1};
    if(frontier && (frontier->n != 1 || frontier->nodes[0] != -1) &&
       let_source_query_in_bounds(q, frontier->source)) {
        if(frontier->n < 0) {let_build_cover_frontier(pk, *frontier);}
        if(frontier->nodes[0] != -1) {stack[0].fi = 0;}
    }
    /* Substitute certified decisions in the original DFS. The same first opener
     * matters: the next query may test that leaf before visiting any aggregate. */
    while(sp > 0) {
        const CoverVisit task = stack[--sp];
        const int ci = task.ci;
        const struct LETCoverNode *cn = &pk->cover[ci];
        const int children = (task.fi < 0) ? -1 : frontier->nodes[task.fi];
        if(children == -2) {continue;}
        if(children == -1) {
            pk->open_evals++;
            if(gravtree_open_decision_cell_ch(cx, cy, cz, sx, sy, sz, len, mass, maxsoft,
                 node_nsink, cn->cen, cn->half, cn->max_soft, cn->min_soft, cn->aold_min,
                 cn->has_sink, rcut, rcut2, is_first_step) != GRAV_OPEN_NODE) {continue;}
        }
        if(cn->c0 < 0) { pk->last_open_leaf = ci; if(opener_out) {*opener_out = ci;} return 1; } /* a real topleaf opens -> essential */
        if(sp + 2 <= 64) {
            const CoverVisit left = {cn->c0, children};
            const CoverVisit right = {cn->c1, children < 0 ? -1 : children + 1};
            if(hint >= cn->c0 && hint < cn->c1) {stack[sp++] = right; stack[sp++] = left;}
            else {stack[sp++] = left; stack[sp++] = right;}
        }
        else return 1;                            /* preserve the original, conservative depth guard */
    }
    return 0;
}

static int let_node_essential_for_rank(struct LETPackContext *pk, double cx, double cy, double cz,
                                       double sx, double sy, double sz,
                                       double len, double mass, double maxsoft,
                                       int n_sink, int hint_leaf = -1, int *opener_out = NULL)
{
    /* Essential iff ANY of R's per-topleaf covers opens this node.  Cover geometry AND
     * per-cover scalar bounds refine the whole-rank worst case (which spanned ~the whole
     * domain / rank-wide scalar extrema and so never let the PM/theta/relative cull prune);
     * the opening predicate itself is untouched. */
    return let_cover_opens(pk, cx, cy, cz, sx, sy, sz, len, mass, maxsoft, n_sink,
                           g_let_rcut, g_let_rcut2, g_let_is_first_step, hint_leaf, opener_out);
}

/* ----------------------------------------------------------------------
 * Single-particle leaf NODE/extNODE synthesis.
 *
 * Builds a LET wire node for ONE particle by routing it through the shared
 * node-moment construction kernel (gravtree_moment_kernel.h) -- the SAME
 * physics body the live GPU node-moment venues use -- instead of a hand-
 * inlined finalized copy.  A moment_node_ref points at the wire's payload
 * storage; the zeroed wire (memset below) is the fresh accumulator, one
 * particle is added, and moment_finalize normalizes in place.  RT/sink/CR
 * source-input gates come from the shared host helper
 * gravtree_fill_particle_source_inputs (gravtree_moment_sources.h).
 *
 * Sets BITFLAG_MULTIPLEPARTICLES (forced after finalize) so the receiver's
 * walk uses the synthesized multipole directly (exact for a single particle)
 * instead of skipping to a non-existent source-side particle, and tags the wire
 * LET_LEAF_TAG_REAL_LEAF so the receiver consumes it with leaf semantics.
 *
 * Two payloads differ from the previous hand-inlined form, both for a
 * single-particle leaf and both matching the live GPU venues + the CPU
 * anchor (so this is a correctness alignment, not dead-field noise):
 *  - rt_source_lum_s: a sink leaf with sink_lum>0 but no stellar luminosity
 *    now gets the geometric-center (== particle position) fallback from
 *    moment_finalize, not 0.  This feeds grav_sink_fb_angleweight under
 *    RT_SEPARATELY_TRACK_LUMPOS + SINK_PHOTONMOMENTUM at np>=2 -- a real
 *    single-particle correctness fix.
 *  - sink_lum_grad: a gated-in sink whose sink_lum_bol returns exactly 0 now
 *    gets finalize's {0,0,1} fallback rather than the raw angle vector.  The
 *    walk filters on sink_lum>0, so this field is never read in that case.
 *
 * Edge pointers (sibling/nextnode) start as the terminator sentinel; the
 * surrounding pack_recurse caller updates them based on the position of
 * this leaf in the iteration chain.
 * ---------------------------------------------------------------------- */
/* Point a moment_node_ref at a wire's own payload storage.  Shared by the single-particle leaf
 * and by the multi-particle leaf's aggregate so both accumulate through the same field wiring;
 * the zeroed wire is the fresh accumulator in either case. */
static void let_wire_moment_ref(struct LETNodeWire *w, moment_node_ref<MyFloat> *ref_out)
{
    moment_node_ref<MyFloat> &ref = *ref_out;
    ref = moment_node_ref<MyFloat>();
    ref.mass     = &w->node.u.d.mass;
    ref.s        = &w->node.u.d.s;
    ref.vs       = &w->extnode.vs;
    ref.Npart    = &w->node.N_part;
    ref.hmax     = &w->extnode.hmax;
    ref.vmax     = &w->extnode.vmax;
    ref.divVmax  = &w->extnode.divVmax;
    ref.maxsoft  = &w->node.maxsoft;
    ref.bitflags = NULL;   /* multiple-particles bit forced below, after finalize */
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    ref.gasmass  = &w->node.gasmass;
#endif
#ifdef RT_USE_GRAVTREE
    ref.stellar_lum = &w->node.stellar_lum[0];
#ifdef CHIMES_STELLAR_FLUXES
    ref.chimes_G0  = &w->node.chimes_stellar_lum_G0[0];
    ref.chimes_ion = &w->node.chimes_stellar_lum_ion[0];
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    ref.rt_s  = &w->node.rt_source_lum_s;
    ref.rt_vs = &w->extnode.rt_source_lum_vs;
#endif
#ifdef SINK_PHOTONMOMENTUM
    ref.sink_lum      = &w->node.sink_lum;
    ref.sink_lum_grad = &w->node.sink_lum_grad;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    ref.cr_inject = &w->node.cr_injection;
#endif
#ifdef SINK_CALC_DISTANCES
    ref.sink_mass = &w->node.sink_mass;
    ref.sink_pos  = &w->node.sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
    ref.N_SINK   = &w->node.N_SINK;
    ref.sink_vel = &w->node.sink_vel;
#endif
#if defined(SPECIAL_POINT_MOTION)
    ref.sink_acc = &w->node.sink_acc;
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    ref.max_fbvel = &w->node.MaxFeedbackVel;
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    ref.tidal = &w->node.tidal_tensorps_prevstep.data[0];
#endif
#ifdef DM_SCALARFIELD_SCREENING
    ref.mass_dm = &w->node.mass_dm;
    ref.s_dm    = &w->node.s_dm;
    ref.vs_dm   = &w->extnode.vs_dm;
#endif

}

/* Gather ONE particle's source POD.  Split from the emit half below so a multi-particle leaf can
 * gather each member once and then either accumulate the leaf's aggregate or emit that member's
 * own wire from the same gathered copy.  What the two halves together produce for a single
 * particle is what the one function produced before. */
static void let_fill_particle_src(int p_idx, moment_particle_src<MyFloat> *src_out)
{
    struct particle_data *pa = &P[p_idx];

    /* Build the per-particle source POD for the moment kernel.  Geometry/bounds
     * are venue-owned; RT/sink/CR source inputs come from the shared host gate
     * helper (the same gates the GPU precompute venues apply). */
    memset(src_out, 0, sizeof(*src_out));
    moment_particle_src<MyFloat> &src = *src_out;
    src.mass              = pa->GravitatingMass();
    src.pos[0] = (double) pa->Pos[0]; src.pos[1] = (double) pa->Pos[1]; src.pos[2] = (double) pa->Pos[2];
    src.vel[0] = (double) pa->Vel[0]; src.vel[1] = (double) pa->Vel[1]; src.vel[2] = (double) pa->Vel[2];
    src.motion_bound      = particle_motion_speed_bound(p_idx, P, CellP);
    src.type              = pa->Type;
    /* hmax and divVmax are not sent on the LET wire (let_wire_codec.h), so only sink maxsoft
     * under SINGLE_STAR_SINK_DYNAMICS reads kernel_radius; particle_divvel and radius_drifts stay 0. */
#ifdef SINGLE_STAR_SINK_DYNAMICS
    if(pa->Type == 5) {src.kernel_radius = (double) pa->KernelRadius;}
#endif
    src.force_softening   = ForceSoftening_KernelRadius(p_idx);
#if defined(SINK_ALPHADISK_ACCRETION) && defined(RT_USE_TREECOL_FOR_NH)
    src.sink_mass_reservoir = (double) pa->Sink_Mass_Reservoir;
#endif
#if defined(SPECIAL_POINT_MOTION)
    src.acc_prevstep[0] = (double) pa->Acc_Total_PrevStep[0];
    src.acc_prevstep[1] = (double) pa->Acc_Total_PrevStep[1];
    src.acc_prevstep[2] = (double) pa->Acc_Total_PrevStep[2];
#endif
#if defined(SINK_CALC_DISTANCES) && defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    src.max_feedback_vel = (double) pa->MaxFeedbackVel;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    for(int k = 0; k < 6; k++) { src.tidal_prevstep[k] = (double) pa->tidal_tensorps_prevstep.data[k]; }
#endif
    {
        struct gravtree_source_inputs_t in;
        gravtree_fill_particle_source_inputs(p_idx, P, CellP, &in);
#ifdef RT_USE_GRAVTREE
        if(in.rt_active) {
            for(int k = 0; k < N_RT_FREQ_BINS; k++) { src.src_lum[k] = (double) in.src_lum[k]; }
#ifdef CHIMES_STELLAR_FLUXES
            for(int k = 0; k < CHIMES_LOCAL_UV_NBINS; k++) {
                src.src_lum_G0[k]  = in.src_lum_G0[k];
                src.src_lum_ion[k] = in.src_lum_ion[k];
            }
#endif
        }
#endif
#ifdef SINK_PHOTONMOMENTUM
        if(in.bh_active) {
            src.bh_lum      = (double) in.bh_lum;
            src.bh_angle[0] = (double) in.bh_angle[0];
            src.bh_angle[1] = (double) in.bh_angle[1];
            src.bh_angle[2] = (double) in.bh_angle[2];
        }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
        src.cr_inject = (double) in.cr_inject;
#endif
    }

}


/* Emit ONE particle's leaf wire from an already-gathered source POD. */
static void let_emit_particle_leaf_from_src(int p_idx, const moment_particle_src<MyFloat> *src_in,
                                            int sib_terminator_sentinel, struct LETNodeWire *w)
{
    const moment_particle_src<MyFloat> &src = *src_in;
    struct particle_data *pa = &P[p_idx];
    Vec3<MyFloat> pos = {(MyFloat) src.pos[0], (MyFloat) src.pos[1], (MyFloat) src.pos[2]};

    memset(w, 0, sizeof(struct LETNodeWire));

    w->remote_id = -1 - p_idx;  /* Negative encoding: this wire stands for a PARTICLE, so RELABEL
                                  * keys it by that particle's index (-1 - rid) and a sibling
                                  * continuation naming the particle resolves to this wire.  Real
                                  * internal nodes carry their own index instead.  What the wire IS
                                  * -- leaf, aggregate, truncated -- is carried by leaf_tag alone;
                                  * the receiver does not reconstruct sender indices and never
                                  * branches on this sign. */

    /* Point a moment_node_ref at the wire's payload storage and run the shared
     * add_particle + finalize (zero == the memset above for a fresh leaf). */
    moment_node_ref<MyFloat> ref;
    let_wire_moment_ref(w, &ref);
    moment_accum_add_particle<moment_plain_ops, MyFloat>(ref, src);
    moment_finalize<MyFloat>(ref, pos);

    /* wire topology + the forced multiple-particles bit (finalize left bitflags
     * untouched since ref.bitflags was null). */
    w->node.center       = pos;
    w->node.u.d.sibling  = sib_terminator_sentinel;
    w->node.u.d.nextnode = sib_terminator_sentinel;
    w->node.u.d.father   = -1;  /* foreign nodes have no father in OUR tree */
    let_leaf_assign set;
    let_leaf_constant_fields(set, *w, (integertime) All.Ti_Current);   /* tag, size, flags, count, build time */
    w->extnode.Ti_lastkicked = All.Ti_Current;
    w->extnode.Flag = 0;

    /* Foreign-leaf identity sidecar: this singleton ships as a synthesized terminal multipole,
     * but the receiver must consume it with particle-leaf secondary-source semantics.  The node
     * moment already carries every other source field (and for a singleton equals the particle
     * value); the two it cannot carry are Type and AGS_zeta.  Mirror the local-leaf AGS guards
     * EXACTLY: Type always, zeta only when the adaptive-softening field exists, else 0. */
    w->leaf_type     = pa->Type;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    w->leaf_id       = pa->ID;
#endif
    w->leaf_force_softening = (MyFloat) src.force_softening;  /* pure ForceSoftening, NOT the node's
                                                              * conflated maxsoft=max(soft,kernel) */
    w->leaf_ags_zeta = 0;
#if defined(ADAPTIVE_GRAVSOFT_FORGAS)
    if(pa->Type == 0) { w->leaf_ags_zeta = (MyFloat) pa->AGS_zeta; }
#elif defined(ADAPTIVE_GRAVSOFT_FORALL)
    w->leaf_ags_zeta = (MyFloat) pa->AGS_zeta;
#endif
}

static inline int let_wire_classify_leaf(const struct LETNodeWire *w);
static inline void let_wire_write_record(let_wire_writer &wr, const struct LETNodeWire &rec, int kind);

/* Wait-free per-exchange lazy cache of pre-encoded compact single-particle leaf wire records
 * (supports LET_WIRE_KIND_LEAF, LET_WIRE_KIND_LEAF_PLAIN, and LET_WIRE_KIND_LEAF_RT).
 * Active only during the destination pack loop in let_run_exchange() when ample arena room is free;
 * avoids re-evaluating particle_motion_speed_bound / ForceSoftening / RT luminosity across destinations,
 * and lets streaming encoding memcpy compact leaves directly into the wire payload with links patched. */
struct LETLeafCache {
    unsigned char *state;      /* [n]: 0=empty, 1=filling, 2=ready LEAF, 3=non-compact, 4=ready LEAF_PLAIN, 5=ready LEAF_RT */
    unsigned char *wire_bytes; /* [n * slot_stride]: pre-encoded compact leaf wire bytes (sibling/nextnode = LET_WIRE_EXIT) */
    size_t         slot_stride;
    size_t         kind_bytes[LET_WIRE_KIND_COUNT];
    size_t         sib_off[LET_WIRE_KIND_COUNT];
    size_t         next_off[LET_WIRE_KIND_COUNT];
    int            n;
};
static struct LETLeafCache g_let_leaf_cache = {NULL, NULL, 0, {0,0,0,0,0}, {0,0,0,0,0}, {0,0,0,0,0}, 0};

static inline int let_leaf_cache_state_to_kind(unsigned char st)
{
    if(st == 4) {return LET_WIRE_KIND_LEAF_PLAIN;}
    if(st == 5) {return LET_WIRE_KIND_LEAF_RT;}
    if(st == 2) {return LET_WIRE_KIND_LEAF;}
    return 0;
}

static inline unsigned char let_leaf_cache_kind_to_state(int kind)
{
    if(kind == LET_WIRE_KIND_LEAF_PLAIN) {return 4;}
    if(kind == LET_WIRE_KIND_LEAF_RT)    {return 5;}
    if(kind == LET_WIRE_KIND_LEAF)       {return 2;}
    return 3;
}

static inline int let_leaf_cache_store_compact(int p_idx, const struct LETNodeWire *w)
{
    const int kind = let_wire_classify_leaf(w);
    if(kind != LET_WIRE_KIND_FULL && g_let_leaf_cache.kind_bytes[kind] > 0 &&
       g_let_leaf_cache.kind_bytes[kind] <= g_let_leaf_cache.slot_stride)
    {
        unsigned char *dst = g_let_leaf_cache.wire_bytes + (size_t) p_idx * g_let_leaf_cache.slot_stride;
        let_wire_writer wr = {dst};
        let_wire_write_record(wr, *w, kind);
        const int exit_val = LET_WIRE_EXIT;
        memcpy(dst + g_let_leaf_cache.sib_off[kind], &exit_val, sizeof(int));
        if(g_let_leaf_cache.next_off[kind] != (size_t) -1)
        {
            memcpy(dst + g_let_leaf_cache.next_off[kind], &exit_val, sizeof(int));
        }
        __atomic_store_n(&g_let_leaf_cache.state[p_idx], let_leaf_cache_kind_to_state(kind), __ATOMIC_RELEASE);
        return 1;
    }
    __atomic_store_n(&g_let_leaf_cache.state[p_idx], (unsigned char) 3, __ATOMIC_RELEASE);
    return 0;
}

static inline void let_leaf_cache_publish(int p_idx, const struct LETNodeWire *w)
{
    if(!g_let_leaf_cache.wire_bytes || p_idx < 0 || p_idx >= g_let_leaf_cache.n) {return;}
    unsigned char expected = 0;
    if(__atomic_compare_exchange_n(&g_let_leaf_cache.state[p_idx], &expected, (unsigned char) 1,
                                   false, __ATOMIC_ACQ_REL, __ATOMIC_RELAXED))
    {
        (void) let_leaf_cache_store_compact(p_idx, w);
    }
}

/* The single-particle leaf, composed from the two halves above (with wait-free lazy compact cache). */
static void let_synthesize_particle_leaf(int p_idx, int sib_terminator_sentinel,
                                          struct LETNodeWire *w)
{
    if(g_let_leaf_cache.wire_bytes && p_idx >= 0 && p_idx < g_let_leaf_cache.n)
    {
        const unsigned char st = __atomic_load_n(&g_let_leaf_cache.state[p_idx], __ATOMIC_ACQUIRE);
        const int ck = let_leaf_cache_state_to_kind(st);
        if(ck > 0)
        {
            const unsigned char *src_bytes = g_let_leaf_cache.wire_bytes + (size_t) p_idx * g_let_leaf_cache.slot_stride;
            let_wire_reader rd = {src_bytes, src_bytes + g_let_leaf_cache.kind_bytes[ck], 0};
            if(let_wire_decode(ck, rd, w, (integertime) All.Ti_Current))
            {
                w->remote_id         = -1 - p_idx;
                w->node.u.d.sibling  = sib_terminator_sentinel;
                w->node.u.d.nextnode = sib_terminator_sentinel;
                return;
            }
        }
        if(st == 0)
        {
            unsigned char expected = 0;
            if(__atomic_compare_exchange_n(&g_let_leaf_cache.state[p_idx], &expected, (unsigned char) 1,
                                           false, __ATOMIC_ACQ_REL, __ATOMIC_RELAXED))
            {
                moment_particle_src<MyFloat> src;
                let_fill_particle_src(p_idx, &src);
                let_emit_particle_leaf_from_src(p_idx, &src, LET_WIRE_EXIT, w);
                (void) let_leaf_cache_store_compact(p_idx, w);
                w->node.u.d.sibling  = sib_terminator_sentinel;
                w->node.u.d.nextnode = sib_terminator_sentinel;
                return;
            }
        }
    }
    moment_particle_src<MyFloat> src;
    let_fill_particle_src(p_idx, &src);
    let_emit_particle_leaf_from_src(p_idx, &src, sib_terminator_sentinel, w);
}

/* Emit a single-particle leaf into scratch slot `slot_idx`.  In streaming mode when the pre-encoded
 * compact leaf cache hits (or fills with any compact leaf kind), only the topology fields (remote_id,
 * sibling, nextnode) are written into *w and pk->scratch_cached_p[slot_idx] records p_idx so
 * let_stream_encode_subtree() can memcpy the compact wire bytes directly without copying a full
 * struct LETNodeWire or re-running eligibility checks / let_wire_fields(). */
static inline void let_emit_leaf_to_slot(struct LETPackContext *pk, int p_idx, int sib_terminator_sentinel,
                                         struct LETNodeWire *w, int slot_idx)
{
    if(pk->stream_compact_cache && g_let_leaf_cache.wire_bytes && p_idx >= 0 && p_idx < g_let_leaf_cache.n)
    {
        const unsigned char st = __atomic_load_n(&g_let_leaf_cache.state[p_idx], __ATOMIC_ACQUIRE);
        if(let_leaf_cache_state_to_kind(st) > 0)
        {
            w->remote_id         = -1 - p_idx;
            w->node.u.d.sibling  = sib_terminator_sentinel;
            w->node.u.d.nextnode = sib_terminator_sentinel;
            pk->scratch_cached_p[slot_idx] = p_idx;
            return;
        }
        if(st == 0)
        {
            unsigned char expected = 0;
            if(__atomic_compare_exchange_n(&g_let_leaf_cache.state[p_idx], &expected, (unsigned char) 1,
                                           false, __ATOMIC_ACQ_REL, __ATOMIC_RELAXED))
            {
                struct LETNodeWire tmp;
                moment_particle_src<MyFloat> src;
                let_fill_particle_src(p_idx, &src);
                let_emit_particle_leaf_from_src(p_idx, &src, LET_WIRE_EXIT, &tmp);
                if(let_leaf_cache_store_compact(p_idx, &tmp))
                {
                    w->remote_id         = -1 - p_idx;
                    w->node.u.d.sibling  = sib_terminator_sentinel;
                    w->node.u.d.nextnode = sib_terminator_sentinel;
                    pk->scratch_cached_p[slot_idx] = p_idx;
                    return;
                }
                *w = tmp;
                w->node.u.d.sibling  = sib_terminator_sentinel;
                w->node.u.d.nextnode = sib_terminator_sentinel;
                pk->scratch_cached_p[slot_idx] = -1;
                return;
            }
        }
    }
    let_synthesize_particle_leaf(p_idx, sib_terminator_sentinel, w);
    if(pk->stream_compact_cache) {pk->scratch_cached_p[slot_idx] = -1;}
}

#if TREE_LEAF_BUCKET_SIZE > 1
/* Wait-free per-exchange lazy cache of multi-particle leaf bucket aggregates (keyed by head particle).
 * Capped at LET_BUCKET_CACHE_MAX_MEMBERS so arbitrary compile-time TREE_LEAF_BUCKET_SIZE values never
 * bloat cache entries; larger buckets fall through cleanly to on-the-fly emission. */
enum { LET_BUCKET_CACHE_MAX_MEMBERS = 16 };
struct LETBucketCacheEntry {
    int                parent_no;
    int                sib_terminator;
    int                n;
    int                boundary;
    int                members[LET_BUCKET_CACHE_MAX_MEMBERS];
    double             cen[3];
    double             len;
    struct LETNodeWire cand;
};
struct LETBucketCache {
    int                        *slot;      /* [n_part]: -1=empty, -2=filling, >=0=pool index */
    struct LETBucketCacheEntry *pool;      /* [pool_cap] */
    int                         n_part;
    int                         pool_cap;
    int                         pool_used;
};
static struct LETBucketCache g_let_bucket_cache = {NULL, NULL, 0, 0, 0};
#endif

#if TREE_LEAF_BUCKET_SIZE > 1
/* ----------------------------------------------------------------------
 * Multi-particle leaf export.
 *
 * A leaf holding several particles has no node of its own: the parent's child slot names the first
 * particle and the rest are chained behind it.  Enumerated as it stands, such a leaf therefore
 * ships one wire per member, and the import a receiver must hold grows with the leaf size.  Below,
 * the leaf is offered as ONE aggregate whenever no target on the receiving rank can open it; when
 * one can, its members ship exactly as they always have.
 * ---------------------------------------------------------------------- */

/* Grow this worker's member scratch to the leaf size, once.  Returns 0 if it cannot be had, in
 * which case the caller simply ships the members one at a time as before. */
static int let_bucket_scratch_ready(struct LETPackContext *pk)
{
    if(pk->member_cap >= TREE_LEAF_BUCKET_SIZE) {return 1;}
    moment_particle_src<MyFloat> *ns = (moment_particle_src<MyFloat> *) realloc(
        pk->member_src, (size_t) TREE_LEAF_BUCKET_SIZE * sizeof(moment_particle_src<MyFloat>));
    if(!ns) {return 0;}
    pk->member_src = ns;
    int *ni = (int *) realloc(pk->member_idx, (size_t) TREE_LEAF_BUCKET_SIZE * sizeof(int));
    if(!ni) {return 0;}
    pk->member_idx = ni;
    pk->member_cap = TREE_LEAF_BUCKET_SIZE;
    return 1;
}

/* The members of the leaf that starts at `head`, as the tree itself defines them: the run of
 * particles from one of the parent's child slots up to the next occupied slot, or -- for the last
 * occupied slot -- up to the parent's own continuation.  The slot array is the build's, not an
 * inference from the walk chain, so the boundary is exact even where two leaves sit side by side.
 *
 * Returns the member count and fills `slot_out`/`boundary_out`/`members_out`; 0 if this particle
 * is not a child slot of `no` (nothing to aggregate); -1 if the chain does not close on the
 * boundary within a leaf's worth of members, which is a malformed local tree. */
static int let_bucket_members(int no, int head, int sib_terminator,
                              int *slot_out, int *boundary_out, int *members_out)
{
    const int psoa = no - All.TreeNodeIndexBase;
    if(psoa < 0 || psoa >= Numnodestree) {return 0;}
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->suns_backup) {return 0;}
    const int *suns = soa->suns_backup + (long) psoa * 8;

    int slot = -1;
    for(int k = 0; k < 8; k++) {if(suns[k] == head) {slot = k; break;}}
    if(slot < 0) {return 0;}   /* not a direct child of this node */

    int boundary = sib_terminator;
    for(int k = slot + 1; k < 8; k++) {if(suns[k] >= 0) {boundary = suns[k]; break;}}

    int n = 0, p = head;
    while(p != boundary)
    {
        if(p < 0 || p >= All.TreeParticleSlots) {return -1;}  /* a member has to be a particle */
        if(n >= TREE_LEAF_BUCKET_SIZE) {return -1;}           /* longer than a leaf can be */
        members_out[n++] = p;
        p = Nextnode[p];
    }
    if(n < 1) {return -1;}
    *slot_out = slot; *boundary_out = boundary;
    return n;
}

/* A CANDIDATE cube for this leaf, derived from the parent's CURRENT geometry: the octant offset and
 * half-length the build's own expression uses, but evaluated on Nodes[no].len as it stands at pack
 * time.
 *
 * That is NOT necessarily the cube the build emitted.  Growing the retained paths widens every
 * ancestor of a particle kept under a top-leaf it no longer falls in, and that runs before this
 * export, so after any retention the parent is longer than it was when its children were placed --
 * and the octant of a longer parent is a different cube.
 *
 * The candidate is therefore validated rather than trusted: every member is tested against it,
 * wrapping the separation first, and if any falls outside, the parent's own cube is used instead.
 * That one does bound every child, precisely because the growth walked the whole ancestor chain.
 * Either way the caller tests and ships the SAME cube, which is what keeps this decision consistent
 * with the one the receiver will make.  The fallback is containment, not compression: a
 * parent-sized candidate will usually be opened, and then the members ship as before. */
static void let_bucket_cube(int no, int slot, const int *members, int n,
                            double *cen_out, double *len_out)
{
    const double plen = (double) Nodes[no].len;
    const double off  = 0.25 * plen;
    double cen[3];
    cen[0] = (double) Nodes[no].center[0] + ((slot & 1) ? off : -off);
    cen[1] = (double) Nodes[no].center[1] + ((slot & 2) ? off : -off);
    cen[2] = (double) Nodes[no].center[2] + ((slot & 4) ? off : -off);

    int inside = 1;
    for(int m = 0; m < n && inside; m++)
    {
        Vec3<double> sep = {(double) P[members[m]].Pos[0] - cen[0],
                            (double) P[members[m]].Pos[1] - cen[1],
                            (double) P[members[m]].Pos[2] - cen[2]};
        nearest_xyz(sep, -1);
        if(fabs(sep[0]) > off || fabs(sep[1]) > off || fabs(sep[2]) > off) {inside = 0;}
    }
    if(inside) {cen_out[0] = cen[0]; cen_out[1] = cen[1]; cen_out[2] = cen[2]; *len_out = 0.5 * plen;}
    else
    {
        cen_out[0] = (double) Nodes[no].center[0];
        cen_out[1] = (double) Nodes[no].center[1];
        cen_out[2] = (double) Nodes[no].center[2];
        *len_out   = plen;
    }
}

/* The leaf aggregate's own drift allowance over the tree's life -- the widening a real node gets
 * from let_node_len_over_tree_lifetime, for the same reason (the tree stands while its particles
 * move).  The aggregate's vmax was accumulated from its members' own motion bounds, so it already
 * carries each member's dilation, and the interval is the undilated one, as for a real node. */
static double let_aggregate_len_over_tree_lifetime(const struct LETNodeWire *w, double len)
{
    if(tree_lifetime_dti() <= 0) {return len;}
    return len + TREE_NODE_WIDENING_DELTA((double) w->extnode.vmax, tree_lifetime_drift());
}

/* Build the leaf's aggregate wire from the members already gathered in the worker's scratch.
 * Keyed by the head particle, which is the only member any sibling continuation can name, so the
 * relabel map resolves a continuation to this wire with no special case. */
static void let_build_bucket_aggregate(struct LETPackContext *pk, int n, int head,
                                       const double *cen, double len, struct LETNodeWire *w)
{
    memset(w, 0, sizeof(struct LETNodeWire));
    /* Keyed by the HEAD particle.  A sibling continuation can only ever name a direct child slot of
     * the parent, and for a leaf that slot holds the head, so keying the aggregate this way lets
     * RELABEL resolve such a continuation to this wire with no special case -- and the members it
     * replaces emit no wires of their own, so the key stays unique within the subtree. */
    w->remote_id = -1 - head;

    moment_node_ref<MyFloat> ref;
    let_wire_moment_ref(w, &ref);
#ifdef STELLAR_DILATION_LOCAL_FRAME
    bool all_type4 = (n > 0);
#endif
    for(int m = 0; m < n; m++) {
        moment_accum_add_particle<moment_plain_ops, MyFloat>(ref, pk->member_src[m]);
#ifdef STELLAR_DILATION_LOCAL_FRAME
        if(P[pk->member_idx[m]].Type != 4) {all_type4 = false;}
#endif
    }
    Vec3<MyFloat> c = {(MyFloat) cen[0], (MyFloat) cen[1], (MyFloat) cen[2]};
    moment_finalize<MyFloat>(ref, c);

    w->node.center       = c;
    w->node.len          = (MyFloat) len;
    w->node.u.d.bitflags = (1u << BITFLAG_MULTIPLEPARTICLES);
#ifdef STELLAR_DILATION_LOCAL_FRAME
    if(all_type4) {w->node.u.d.bitflags |= (1u << BITFLAG_PURE_TYPE4_NODE);}
#endif
    w->node.u.d.sibling  = LET_WIRE_EXIT;
    w->node.u.d.nextnode = LET_WIRE_EXIT;
    w->node.u.d.father   = -1;
    w->node.Ti_current   = All.Ti_Current;
    w->extnode.Ti_lastkicked = All.Ti_Current;
    w->extnode.Flag      = 0;

    /* Terminal and not descendable: its members were not shipped.  Tagged the same way as a node
     * the sender's cover closed on, and for the same reason -- a walk that later opens it is
     * asking for a tree that has gone stale, which a rebuild repairs. */
    w->leaf_tag = LET_LEAF_TAG_TRUNCATED_AGGREGATE;
    w->leaf_type = 0; w->leaf_ags_zeta = 0; w->leaf_force_softening = 0; w->_pad1 = 0;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    w->leaf_id = 0;
#endif
}

#endif

/* ----------------------------------------------------------------------
 * Step 3: pack -- recursive walk producing LETNodeWire array for one rank
 *
 * Buffer growth: amortized doubling.  Caller passes (buf, count, capacity);
 * pack functions grow buf in place via realloc.
 * ---------------------------------------------------------------------- */
/* Set when a LET pack-buffer realloc fails. Reset at the top of
 * let_run_exchange. On failure the packer bails (zeroing the failed rank's
 * payload, no partial subtrees) and let_run_exchange returns nonzero so the
 * caller soft-stops; the Alltoallv still runs (zero counts for failed ranks)
 * before the drain, keeping the MPI choreography intact. */
static int g_let_pack_oom = 0;
/* Rate-limit the realloc-failure message: under real OOM this fires thousands of
   times per step and buries the log. The failed bytes are tallied in the memory
   ledger; a few messages plus that total are enough. */
static long g_let_realloc_fail_msgs = 0;
#define LET_REALLOC_FAIL_MSG_CAP 5
static int let_realloc_fail_should_print(struct LETPackContext *pk)
{
    if(pk->realloc_fail_msgs < LET_REALLOC_FAIL_MSG_CAP) {
        if(++pk->realloc_fail_msgs == LET_REALLOC_FAIL_MSG_CAP) {
            printf("LET pack: further realloc-failure messages suppressed; see the memory ledger LET-wire 'failed' bytes.\n");
        }
        return 1;
    }
    return 0;
}

/* Foreign-leaf identity sidecar arrays (declared in let_data.h).  Allocated and zeroed with the
 * foreign-node storage -- in force_treeallocate for the storage it reserves, in
 * force_tree_grow_foreign_storage for an import larger than that -- and freed in force_treefree.
 * NULL whenever no foreign storage exists. */
int     *ForeignLeafTag  = NULL;
int     *ForeignLeafType = NULL;
MyFloat *ForeignLeafZeta = NULL;
MyFloat *ForeignLeafSoft = NULL;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
/* Kept apart from the sidecars above, with its own capacity, so the tree's allocate/grow/free paths are
 * untouched: reserved before every install to cover the foreign storage, and never shrunk. */
MyIDType *ForeignLeafID = NULL;
static int ForeignLeafIDCap = 0;
static int let_foreign_leaf_id_reserve(int n)
{
    if(n > ForeignLeafIDCap)
    {
        MyIDType *p = (MyIDType *) gpu_tree_alloc_host_built_bytes((size_t) n * sizeof(MyIDType), "tree_foreign_id");
        if(!p) {return 1;}
        if(ForeignLeafID) {gpu_tree_free_bytes(ForeignLeafID);}
        ForeignLeafID = p; ForeignLeafIDCap = n;
    }
    if(n > 0) {memset(ForeignLeafID, 0, (size_t) n * sizeof(MyIDType));}
    return 0;
}
/* At shutdown, before Kokkos is finalized. */
void let_foreign_leaf_id_release(void)
{
    if(ForeignLeafID) {gpu_tree_free_bytes(ForeignLeafID);}
    ForeignLeafID = NULL; ForeignLeafIDCap = 0;
}
#endif

static void grow_wire_buf(struct LETPackContext *pk, struct LETNodeWire **buf, int needed, int *capacity)
{
    if(needed > *capacity)
    {
        int new_cap = (*capacity == 0) ? 1024 : *capacity;
        while(new_cap < needed)
        {
            if(new_cap > INT_MAX / 2) {new_cap = needed; break;}
            new_cap *= 2;
        }
        struct LETNodeWire *nb = (struct LETNodeWire *) realloc(*buf, (size_t)new_cap * sizeof(struct LETNodeWire));
        if(!nb)
        {
            if(let_realloc_fail_should_print(pk))
                printf("LET pack: realloc failed (cap=%d, sizeof=%zu, total=%g MB)\n",
                       new_cap, sizeof(struct LETNodeWire),
                       (double)new_cap * sizeof(struct LETNodeWire) / (1024.0*1024.0));
            pk->wire_failed_bytes += (long long)(new_cap - *capacity) * (long long) sizeof(struct LETNodeWire);
            pk->pack_oom = 1;   /* leave the buffer and capacity unchanged; caller bails before any OOB write */
            return;
        }
        *buf = nb;
        let_wire_note_delta(pk, (long long)(new_cap - *capacity) * (long long) sizeof(struct LETNodeWire));
        *capacity = new_cap;
    }
    if(pk->stream_compact_cache && buf == &pk->scratch && needed > pk->scratch_cached_p_cap)
    {
        int new_cap = (pk->scratch_cached_p_cap == 0) ? 1024 : pk->scratch_cached_p_cap;
        const int want = (*capacity > needed) ? *capacity : needed;
        while(new_cap < want)
        {
            if(new_cap > INT_MAX / 2) {new_cap = want; break;}
            new_cap *= 2;
        }
        int *nc = (int *) realloc(pk->scratch_cached_p, (size_t) new_cap * sizeof(int));
        if(!nc)
        {
            /* Optional compact-cache tag array failed to grow while full-record scratch succeeded:
             * do not raise pack_oom; let let_pack_topleaves disable compact-cache tagging and
             * repack the current subtree cleanly through the ordinary full-record path. */
            pk->compact_cache_oom = 1;
            return;
        }
        let_wire_note_delta(pk, (long long)(new_cap - pk->scratch_cached_p_cap) * (long long) sizeof(int));
        pk->scratch_cached_p = nc;
        pk->scratch_cached_p_cap = new_cap;
    }
}

#if TREE_LEAF_BUCKET_SIZE > 1

/* Ship the multi-particle leaf beginning at `child` under `no`, if that is what `child` begins.
 * Both places that enumerate a node's children use this, so a leaf is treated the same whether it
 * hangs under an interior node or directly under a top leaf.
 *
 * Returns 1 when wires were emitted (and sets first/last wire and the next walk target), 0 when
 * `child` is not the head of a multi-particle leaf and the caller should take its own
 * single-particle path, and -1 when the caller must bail (a malformed chain, or a failed wire
 * reservation; `pack_oom` is set in both cases). */
static int let_emit_leaf_group(struct LETPackContext *pk, int no, int child, int sib_terminator,
                               struct LETNodeWire **buf, int *count, int *capacity,
                               int *first_wire, int *last_wire, int *next_child, int hint_leaf)
{
    int bidx = -1;
    if(g_let_bucket_cache.slot && child >= 0 && child < g_let_bucket_cache.n_part)
    {
        bidx = __atomic_load_n(&g_let_bucket_cache.slot[child], __ATOMIC_ACQUIRE);
        if(bidx >= 0)
        {
            const struct LETBucketCacheEntry *e = &g_let_bucket_cache.pool[bidx];
            if(e->parent_no == no && e->sib_terminator == sib_terminator)
            {
                int cand_nsink = 0;
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
                cand_nsink = e->cand.node.N_SINK;
#endif
                const double cand_len_decide = let_aggregate_len_over_tree_lifetime(&e->cand, e->len);
                const int cand_essential = let_node_essential_for_rank(pk, e->cen[0], e->cen[1], e->cen[2],
                        (double) e->cand.node.u.d.s[0], (double) e->cand.node.u.d.s[1], (double) e->cand.node.u.d.s[2],
                        cand_len_decide, (double) e->cand.node.u.d.mass, (double) e->cand.node.maxsoft, cand_nsink,
                        hint_leaf, NULL);
                if(!cand_essential)
                {
                    grow_wire_buf(pk, buf, *count + 1, capacity);
                    if(pk->pack_oom || pk->compact_cache_oom) return -1;
                    *first_wire = *last_wire = (*count)++;
                    (*buf)[*first_wire] = e->cand;
                    if(pk->stream_compact_cache) {pk->scratch_cached_p[*first_wire] = -1;}
                }
                else
                {
                    grow_wire_buf(pk, buf, *count + e->n, capacity);
                    if(pk->pack_oom || pk->compact_cache_oom) return -1;
                    *first_wire = *count;
                    for(int m = 0; m < e->n; m++)
                    {
                        const int wi = (*count)++;
                        let_emit_leaf_to_slot(pk, e->members[m], LET_WIRE_EXIT, &(*buf)[wi], wi);
                        if(m > 0) {(*buf)[wi - 1].node.u.d.sibling = wi;}
                        *last_wire = wi;
                    }
                }
                *next_child = e->boundary;
                return 1;
            }
        }
    }

    int slot = -1, boundary = -1, n = 0;
    if(let_bucket_scratch_ready(pk))
    {
        n = let_bucket_members(no, child, sib_terminator, &slot, &boundary, pk->member_idx);
    }
    if(n < 0)
    {
        printf("LET pack FATAL: the leaf under node %d beginning at particle %d does not close on the "
               "parent's next child (rank %d); the local tree is malformed.\n", no, child, ThisTask);
        fflush(stdout); endrun(90001025);
        pk->pack_oom = 1;   /* endrun is a soft stop that returns: raise the flag the callers test,
                               so no truncated subtree is shipped */
        return -1;
    }
    if(n < 2) {return 0;}   /* a single particle, or nothing this node owns: caller's own path */

    /* Gather each member ONCE.  The same copies serve whichever way the decision goes, so no
     * member is ever gathered twice. */
    for(int m = 0; m < n; m++) {let_fill_particle_src(pk->member_idx[m], &pk->member_src[m]);}

    double cen[3], len;
    let_bucket_cube(no, slot, pk->member_idx, n, cen, &len);

    struct LETNodeWire cand;
    let_build_bucket_aggregate(pk, n, child, cen, len, &cand);

    /* Publish into the wait-free bucket cache so later destinations skip member gathering & aggregation. */
    if(g_let_bucket_cache.slot && bidx == -1 && child >= 0 && child < g_let_bucket_cache.n_part
       && n <= LET_BUCKET_CACHE_MAX_MEMBERS
       && __atomic_load_n(&g_let_bucket_cache.pool_used, __ATOMIC_RELAXED) < g_let_bucket_cache.pool_cap)
    {
        int expected = -1;
        if(__atomic_compare_exchange_n(&g_let_bucket_cache.slot[child], &expected, -2,
                                       false, __ATOMIC_ACQ_REL, __ATOMIC_RELAXED))
        {
            int pidx = __atomic_load_n(&g_let_bucket_cache.pool_used, __ATOMIC_RELAXED);
            int reserved = 0;
            while(pidx >= 0 && pidx < g_let_bucket_cache.pool_cap)
            {
                if(__atomic_compare_exchange_n(&g_let_bucket_cache.pool_used, &pidx, pidx + 1,
                                               true, __ATOMIC_RELAXED, __ATOMIC_RELAXED))
                {
                    reserved = 1;
                    break;
                }
            }
            if(reserved)
            {
                struct LETBucketCacheEntry *e = &g_let_bucket_cache.pool[pidx];
                e->parent_no = no; e->sib_terminator = sib_terminator;
                e->n = n; e->boundary = boundary;
                for(int m = 0; m < n; m++) {e->members[m] = pk->member_idx[m];}
                e->cen[0] = cen[0]; e->cen[1] = cen[1]; e->cen[2] = cen[2];
                e->len = len;
                e->cand = cand;
                __atomic_store_n(&g_let_bucket_cache.slot[child], pidx, __ATOMIC_RELEASE);
            }
            else
            {
                __atomic_store_n(&g_let_bucket_cache.slot[child], -1, __ATOMIC_RELEASE);
            }
        }
    }

    int cand_nsink = 0;
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
    cand_nsink = cand.node.N_SINK;
#endif
    /* Decided on exactly the geometry the wire carries, so a receiver applying this same predicate
     * to what it was sent cannot open, within this exchange, what was closed here.  Later motion
     * still can, which is what the truncated-aggregate tag and its repair path are for. */
    const double cand_len_decide = let_aggregate_len_over_tree_lifetime(&cand, len);
    const int cand_essential = let_node_essential_for_rank(pk, cen[0], cen[1], cen[2],
            (double) cand.node.u.d.s[0], (double) cand.node.u.d.s[1], (double) cand.node.u.d.s[2],
            cand_len_decide, (double) cand.node.u.d.mass, (double) cand.node.maxsoft, cand_nsink,
            hint_leaf, NULL);

    if(!cand_essential)
    {
        /* No target on the receiving rank opens this leaf: it ships whole, as one multipole. */
        grow_wire_buf(pk, buf, *count + 1, capacity);
        if(pk->pack_oom || pk->compact_cache_oom) return -1;
        *first_wire = *last_wire = (*count)++;
        (*buf)[*first_wire] = cand;
        if(pk->stream_compact_cache) {pk->scratch_cached_p[*first_wire] = -1;}
    }
    else
    {
        /* Some target opens it: the members ship individually, exactly as they always have,
         * emitted from the copies already gathered. */
        grow_wire_buf(pk, buf, *count + n, capacity);
        if(pk->pack_oom || pk->compact_cache_oom) return -1;
        *first_wire = *count;
        for(int m = 0; m < n; m++)
        {
            const int wi = (*count)++;
            let_emit_particle_leaf_from_src(pk->member_idx[m], &pk->member_src[m],
                                            LET_WIRE_EXIT, &(*buf)[wi]);
            let_leaf_cache_publish(pk->member_idx[m], &(*buf)[wi]);
            if(pk->stream_compact_cache) {pk->scratch_cached_p[wi] = -1;}
            if(m > 0) {(*buf)[wi - 1].node.u.d.sibling = wi;}
            *last_wire = wi;
        }
    }
    *next_child = boundary;
    return 1;
}
#endif

static void grow_hdr_buf(struct LETPackContext *pk, struct LETSubtreeHeader **buf, int needed, int *capacity)
{
    if(needed <= *capacity) return;
    int new_cap = (*capacity == 0) ? 16 : *capacity;
    while(new_cap < needed)
    {
        if(new_cap > INT_MAX / 2) {new_cap = needed; break;}
        new_cap *= 2;
    }
    struct LETSubtreeHeader *nb = (struct LETSubtreeHeader *) realloc(*buf, (size_t)new_cap * sizeof(struct LETSubtreeHeader));
    if(!nb)
    {
        if(let_realloc_fail_should_print(pk))
            printf("LET pack: hdr realloc failed (cap=%d)\n", new_cap);
        pk->wire_failed_bytes += (long long)(new_cap - *capacity) * (long long) sizeof(struct LETSubtreeHeader);
        pk->pack_oom = 1;   /* leave the buffer and capacity unchanged; caller bails before any OOB write */
        return;
    }
    *buf = nb;
    let_wire_note_delta(pk, (long long)(new_cap - *capacity) * (long long) sizeof(struct LETSubtreeHeader));
    *capacity = new_cap;
}

static void pack_recurse(struct LETPackContext *pk, int no, int sib_terminator,
                          int subtree_root_topleaf_no,  /* unused; kept for future per-subtree edge encoding */
                          struct LETNodeWire **buf, int *count, int *capacity, int hint_leaf)
{
    /* Bounds: must be a local internal node */
    if(no < All.TreeNodeIndexBase || no >= All.TreeNodeIndexBase + MaxNodes) return;

    /* Always ship the node (parent expects it).  Single-particle source-tree nodes have nothing
     * underneath to open and are always emitted as real leaves, so evaluate essentiality only
     * for multi-particle internal nodes below. */
    grow_wire_buf(pk, buf, *count + 1, capacity);
    if(pk->pack_oom || pk->compact_cache_oom) return;   /* realloc failed: bail before the OOB write */
    int my_idx = (*count)++;
    if(pk->stream_compact_cache) {pk->scratch_cached_p[my_idx] = -1;}
    struct LETNodeWire *w = &(*buf)[my_idx];
    w->remote_id = no;
    w->leaf_tag = LET_LEAF_TAG_NODE; w->leaf_type = 0; w->leaf_ags_zeta = 0; w->leaf_force_softening = 0; w->_pad1 = 0;  /* default: node */
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    w->leaf_id = 0;
#endif
    w->node = Nodes[no];     /* full struct copy including all #ifdef payloads */
#ifdef STELLAR_DILATION_LOCAL_FRAME
    if(!(w->node.u.d.bitflags & (1u << BITFLAG_INTERNAL_TOPLEVEL)) &&
       NODE_TYPE_PRESENCE(w->node.u.d.bitflags) == (1u << 4)) {
        w->node.u.d.bitflags |= (1u << BITFLAG_PURE_TYPE4_NODE);
    }
#endif
    /* The per-node type-presence bits mean "present and owned by the rank that holds this node",
     * so they must not travel: on the receiver this node describes somebody else's particles, and
     * the receiver's walks only ever look for its own.  Cleared here rather than on arrival so a
     * foreign node can never be seen carrying them.  (The synthesized-leaf builders below assign
     * their bitflags outright and so carry none already.) */
    w->node.u.d.bitflags &= ~BITFLAG_TYPEPRESENT_MASK;
    w->extnode = Extnodes[no];
    /* Edge pointers default to the subtree-exit marker; EMIT overwrites sibling with a
     * wire index (or an encoded terminator resolved by RELABEL) and nextnode with the
     * first shipped child's wire index when this node is opened-into. */
    w->node.u.d.sibling = LET_WIRE_EXIT;
    w->node.u.d.nextnode = LET_WIRE_EXIT;
    w->node.u.d.father = -1;  /* foreign nodes have no local father */

    /* Single-particle leaf in source tree: bitflag=0 means walk would skip
     * to nextnode (a particle).  We can't ship the particle, so override
     * bitflag to MULTIPLEPARTICLES so receiver uses our multipole.  Exact
     * for single particle.
     *
     * Decided BEFORE the essentiality prune below, because what the tag records is whether the
     * node can be descended, which is a property of the node, not of whether the sender expected
     * anyone to descend it.  A node holding one particle has nothing underneath to resolve and its
     * multipole IS that particle, so it is a real leaf whether or not it was found essential.
     * Tagging a pruned one TRUNCATED instead would put an exactly-representable node in the class
     * that means "the import is short", and would ship it without the leaf identity the receiver
     * restores -- so the same particle would be softened and AGS-symmetrized differently depending
     * on which side of the prune it fell. */
    if(!(Nodes[no].u.d.bitflags & (1u << BITFLAG_MULTIPLEPARTICLES)))
    {
        /* This single-particle source-tree node is shipped as a multipole, so the receiver
         * must consume it as a real foreign leaf.  Recover the underlying particle from the
         * ORIGINAL Nodes[no] (its nextnode is that particle; w->node is a copy whose nextnode was
         * already overwritten to LET_WIRE_EXIT) and tag the wire with the same leaf identity as the
         * synthesized-leaf path.  Hard-check the child is a real particle (p < TreeParticleSlots); if not, the
         * tree is malformed -- ship it as a truncated aggregate so the receiver treats it as
         * terminal and surfaces it, rather than mis-routing a non-particle as a leaf. */
        int p = Nodes[no].u.d.nextnode;
        if(p >= 0 && p < All.TreeParticleSlots)
        {
            struct particle_data *pa = &P[p];
            w->leaf_tag      = LET_LEAF_TAG_REAL_LEAF;
            w->leaf_type     = pa->Type;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
            w->leaf_id       = pa->ID;
#endif
            w->leaf_force_softening = (MyFloat) ForceSoftening_KernelRadius(p);
            w->leaf_ags_zeta = 0;
#if defined(ADAPTIVE_GRAVSOFT_FORGAS)
            if(pa->Type == 0) { w->leaf_ags_zeta = (MyFloat) pa->AGS_zeta; }
#elif defined(ADAPTIVE_GRAVSOFT_FORALL)
            w->leaf_ags_zeta = (MyFloat) pa->AGS_zeta;
#endif
        }
        else
        {
            /* A one-particle node whose child is not a particle is a malformed local tree, not an
             * import question: no tag the receiver could carry would render it meaningful, and the
             * receiver would only be re-deriving what the sender already knows.  Count it and let
             * the collective check at the end of the exchange stop every rank together, which is
             * how this file already handles the other tree-corruption case. */
            printf("LET pack: single-particle node %d has non-particle nextnode %d (rank %d); the local tree "
                   "is malformed -- the exchange stops once every rank has packed.\n", no, p, ThisTask);
            fflush(stdout);
            pk->malformed_singleton++;
            if(pk->malformed_singleton_first < 0) {pk->malformed_singleton_first = no;}
            w->leaf_tag = LET_LEAF_TAG_UNSHIPPABLE_SUBTREE;   /* not a real leaf, and not descendable */
        }
        w->node.u.d.bitflags |= (1u << BITFLAG_MULTIPLEPARTICLES);
        return;  /* no children to recurse into */
    }

    /* Multi-particle node: check essential-for-R to decide whether to recurse into children or
     * stop here as a truncated multipole. */
    const LETSourceQuery q = let_source_node_query(no);
    int my_opener = -1;
    const int is_essential = let_node_essential_for_rank(pk, q.cen[0], q.cen[1], q.cen[2], q.com[0], q.com[1], q.com[2],
                                                         q.len, q.mass, q.soft, q.n_sink, hint_leaf, &my_opener);

    if(!is_essential)
    {
        /* Multipole-only: no target in the receiver's cover opens this node under the predicate we
         * evaluated, so its children are not shipped.  Tag it TRUNCATED so the receiver can tell a
         * node it may descend from one it may not -- if a later walk there does open it, the import
         * is incomplete and the walk must say so rather than quietly accept the multipole. */
        w->leaf_tag = LET_LEAF_TAG_TRUNCATED_AGGREGATE;
        return;
    }

    LETCoverFrontier child_frontier;
    LETCoverFrontier *active = let_active_frontier;
    if(!active || !let_source_query_in_bounds(q, active->source)) {
        let_init_cover_frontier(child_frontier, q);
        active = &child_frontier;
    }
    const LETCoverFrontierScope frontier_scope(active);

    /* Multi-particle internal node: enumerate children via nextnode/sibling chain.
     * For each child:
     *   - particle (< TreeParticleSlots): synthesize a leaf wire
     *   - internal node: recurse
     *   - pseudo (>= TreeNodeIndexBase+MaxNodes+MaxForeignNodes): skip (R has its own access via S->R LET pack)
     *   - foreign (in [TreeNodeIndexBase+MaxNodes, +MaxForeignNodes)): shouldn't appear during pack (we run before unpack)
     *
     * After processing all children, link them into a sibling chain in the WIRE buffer
     * by setting our nextnode to first-child wire-idx, and each child's sibling to
     * next-child wire-idx (last child's sibling = sentinel = "exit subtree"). */
    int first_child_wire_idx = -1;
    int last_child_wire_idx = -1;
    int child = Nodes[no].u.d.nextnode;
    while(child != sib_terminator && child >= 0)
    {
        int next_child;
        int child_wire_idx = -1;
#if TREE_LEAF_BUCKET_SIZE > 1
        /* A multi-particle leaf emits several wires at once; the level then continues from the
         * last of them rather than the first. */
        int batch_last_wire_idx = -1;
#endif

        if(child < All.TreeParticleSlots)
        {
#if TREE_LEAF_BUCKET_SIZE > 1
            int grp_first = -1, grp_last = -1;
            const int grp = let_emit_leaf_group(pk, no, child, sib_terminator, buf, count, capacity,
                                                &grp_first, &grp_last, &next_child, my_opener);
            if(grp < 0) {return;}
            if(grp > 0) {child_wire_idx = grp_first; batch_last_wire_idx = grp_last;}
            else
#endif
            {
                /* Particle leaf -- synthesize */
                grow_wire_buf(pk, buf, *count + 1, capacity);
                if(pk->pack_oom || pk->compact_cache_oom) return;   /* realloc failed: bail before the OOB write */
                child_wire_idx = (*count)++;
                let_emit_leaf_to_slot(pk, child, LET_WIRE_EXIT, &(*buf)[child_wire_idx], child_wire_idx);
                next_child = Nextnode[child];  /* particle's next walk target */
            }
        }
        else if(child < All.TreeNodeIndexBase)
        {
            /* Between the particle slots and the node index base lies no valid object: the tree is
             * malformed.  Stop before Nodes[child] is read at a negative offset. */
            printf("LET pack FATAL: child index %d falls between the particle slots (%d) and the node index base (%d) (rank %d).\n",
                   child, All.TreeParticleSlots, All.TreeNodeIndexBase, ThisTask); fflush(stdout); endrun(90001024);
            pk->pack_oom = 1;   /* endrun is a soft stop that returns: raise the pack-failure flag
                                   * the callers already test, so no truncated subtree is shipped */
            return;
        }
        else if(child < All.TreeNodeIndexBase + MaxNodes)
        {
            /* Local internal node -- recurse */
            int child_sib = Nodes[child].u.d.sibling;
            child_wire_idx = *count;
            pack_recurse(pk, child, child_sib, subtree_root_topleaf_no, buf, count, capacity, my_opener);
            if(pk->pack_oom || pk->compact_cache_oom) return;   /* recursion hit a realloc OOM: bail */
            /* If pack_recurse added zero entries (skipped), child_wire_idx == old count;
             * we need to detect that and not link. */
            if(*count == child_wire_idx) child_wire_idx = -1;  /* nothing added */
            next_child = child_sib;
        }
        else if(child < All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes)
        {
            /* Foreign node -- shouldn't happen during pack */
            next_child = Nodes[child].u.d.sibling;
            child_wire_idx = -1;
        }
        else
        {
            /* Pseudo-particle -- skip */
            next_child = Nextnode[All.TreeParticleSlots + (child - All.TreeNodeIndexBase - MaxNodes - MaxForeignNodes)];
            child_wire_idx = -1;
        }

        /* Link this child into the sibling chain */
        if(child_wire_idx >= 0)
        {
            if(first_child_wire_idx < 0) first_child_wire_idx = child_wire_idx;
            if(last_child_wire_idx >= 0)
            {
                /* Update prior-last child's sibling to point to this child's wire idx
                 * (we'll convert wire idx -> remote_id in a moment) */
                (*buf)[last_child_wire_idx].node.u.d.sibling = child_wire_idx;
            }
            last_child_wire_idx = child_wire_idx;
#if TREE_LEAF_BUCKET_SIZE > 1
            if(batch_last_wire_idx >= 0) {last_child_wire_idx = batch_last_wire_idx;}
#endif
        }

        child = next_child;
    }

    /* Set our nextnode to first child (or sentinel if no children shipped) */
    /* (re-fetch &(*buf)[my_idx] -- realloc inside grow_wire_buf may have moved) */
    if(first_child_wire_idx >= 0)
    {
        (*buf)[my_idx].node.u.d.nextnode = first_child_wire_idx;
        if(last_child_wire_idx >= 0)
        {
            /* Preorder exit resolution: when the child loop reached sib_terminator (or a negative
             * GADGET terminator), this level's continuation in the emitted preorder wire graph is
             * *count (the next shipped wire index after this subtree, mapped to LET_WIRE_EXIT by
             * let_relabel_subtree if *count == hi_w).  Only on a premature negative break when
             * sib_terminator >= 0 do we emit the encoded sentinel so let_relabel_subtree's full map
             * preserves exact malformed-tree diagnostics (endrun 90000071/72/73/76). */
            if(child == sib_terminator || sib_terminator < 0)
                (*buf)[last_child_wire_idx].node.u.d.sibling =
                    (sib_terminator < 0) ? LET_WIRE_EXIT : (*count);
            else
                (*buf)[last_child_wire_idx].node.u.d.sibling = LET_EDGE_SENTINEL_ENCODE(sib_terminator);
        }
    }
    else
    {
        /* No children shipped (every child was a pseudo/foreign slot this pack skips), so nextnode
         * stays LET_WIRE_EXIT and there is nothing to descend into.  Same terminal status as the
         * pruned case above, reached by a different route -- tag it the same way.  Re-fetch by index:
         * grow_wire_buf may have moved the buffer during the child recursion. */
        (*buf)[my_idx].leaf_tag = LET_LEAF_TAG_UNSHIPPABLE_SUBTREE;
    }
}

/* ----------------------------------------------------------------------
 * Wire-space terminator resolution (pack side).
 *
 * EMIT links consecutive shipped children by their wire index directly; the
 * only deferred links are the "last child of a level" sibling terminators,
 * emitted as LET_EDGE_SENTINEL_ENCODE(sender_continuation) because the
 * continuation's wire index is not known yet.  Once a topleaf subtree is fully
 * emitted, RELABEL resolves every encoded terminator to a WIRE index (via a
 * per-subtree sender->wire map that INCLUDES synthesized particle leaves, keyed
 * by particle index) or the single LET_WIRE_EXIT sentinel.  The receiver then
 * never reconstructs sender topology: install rebases wire -> slot_base+wire and
 * maps LET_WIRE_EXIT -> the local topleaf's continuation.
 * ---------------------------------------------------------------------- */
static inline bool let_kw_less(const struct let_kw &a, const struct let_kw &b) {return a.key < b.key;}

/* Resolve a sender continuation index `x` to a subtree-local wire index or
 * LET_WIRE_EXIT, mirroring the pack walk's skip of unshipped pseudo/foreign
 * nodes.  A missing in-subtree internal/particle continuation is a hard error
 * (loud + graceful stop): silently skipping it is exactly the class of graph
 * truncation this rewrite removes.  map is sorted by key over [lo_w,hi_w). */
static int let_resolve_continuation(int x, int topleaf_term,
                                    const struct let_kw *map, int map_n, int lo_w, int hi_w)
{
    int bound = (hi_w - lo_w) + NTopleaves + 16, guard = 0;
    while(++guard < bound)
    {
        if(x < 0 || x == topleaf_term) return LET_WIRE_EXIT;          /* the true subtree exit */
        struct let_kw probe; probe.key = x; probe.wire = 0;
        const struct let_kw *hit = std::lower_bound(map, map + map_n, probe, let_kw_less);
        if(hit != map + map_n && hit->key == x) return hit->wire;     /* shipped -> wire (incl synth leaf) */
        /* x is a non-shipped continuation; classify by EXPLICIT range (this is topology-repair
         * code -- an unclassifiable positive index must abort, never index Nodes[] blindly). */
        if(x >= 0 && x < All.TreeParticleSlots)
        {
            printf("LET pack FATAL: particle %d referenced as a sibling continuation but not shipped "
                   "and not the subtree terminator (rank %d).\n", x, ThisTask); fflush(stdout); endrun(90000072);
            return LET_WIRE_EXIT;
        }
        else if(x >= All.TreeNodeIndexBase && x < All.TreeNodeIndexBase + MaxNodes)
        {
            printf("LET pack FATAL: in-subtree internal node %d not shipped but referenced as a "
                   "sibling continuation (rank %d).\n", x, ThisTask); fflush(stdout); endrun(90000071);
            return LET_WIRE_EXIT;
        }
        else if(x >= All.TreeNodeIndexBase + MaxNodes && x < All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes)
            x = Nodes[x].u.d.sibling;                                 /* foreign: skip as the walk does */
        else if(x >= All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes)
            x = Nextnode[All.TreeParticleSlots + (x - All.TreeNodeIndexBase - MaxNodes - MaxForeignNodes)];             /* pseudo: skip as the walk does */
        else
        {
            printf("LET pack FATAL: unclassifiable continuation index %d (rank %d).\n",
                   x, ThisTask); fflush(stdout); endrun(90000076);
            return LET_WIRE_EXIT;
        }
    }
    printf("LET pack FATAL: resolve_continuation guard exceeded (rank %d).\n", ThisTask);
    fflush(stdout); endrun(90000073);
    return LET_WIRE_EXIT;
}

/* RELABEL a just-emitted topleaf subtree [lo_w,hi_w): convert preorder rightmost-spine
 * exits (sibling == hi_w) to LET_WIRE_EXIT in one O(n) pass.  Only if a malformed-tree
 * encoded sentinel is present do we allocate and sort the fallback key->wire map. */
static int let_relabel_subtree(struct LETPackContext *pk, struct LETNodeWire *buf, int lo_w, int hi_w,
                               int topleaf_term)
{
    int has_encoded = 0;
    for(int w = lo_w; w < hi_w; w++)
    {
        const int sib = buf[w].node.u.d.sibling;
        if(sib == hi_w) {buf[w].node.u.d.sibling = LET_WIRE_EXIT;}
        else if(LET_EDGE_SENTINEL_IS_ENCODED(sib)) {has_encoded = 1;}
    }
    if(!has_encoded) {return 0;}
    const int n = hi_w - lo_w;
    if(pk->relabel_map_cap < n)
    {
        int new_cap = (pk->relabel_map_cap > 0) ? pk->relabel_map_cap : 1024;
        while(new_cap < n) {new_cap = (new_cap <= INT_MAX / 2) ? (new_cap * 2) : n;}
        struct let_kw *nm = (struct let_kw *) realloc(pk->relabel_map, (size_t) new_cap * sizeof(struct let_kw));
        if(!nm)
        {
            pk->wire_failed_bytes += (long long)(new_cap - pk->relabel_map_cap) * (long long) sizeof(struct let_kw);
            pk->pack_oom = 1;
            return -1;
        }
        let_wire_note_delta(pk, (long long)(new_cap - pk->relabel_map_cap) * (long long) sizeof(struct let_kw));
        pk->relabel_map = nm;
        pk->relabel_map_cap = new_cap;
    }
    struct let_kw *map_scratch = pk->relabel_map;
    for(int i = 0; i < n; i++)
    {
        int rid = buf[lo_w + i].remote_id;
        map_scratch[i].key  = (rid < 0) ? (-1 - rid) : rid;   /* synth leaf -> particle index; node -> node index */
        map_scratch[i].wire = lo_w + i;
    }
    std::sort(map_scratch, map_scratch + n, let_kw_less);
    for(int w = lo_w; w < hi_w; w++)
    {
        int sib = buf[w].node.u.d.sibling;
        if(LET_EDGE_SENTINEL_IS_ENCODED(sib))
            buf[w].node.u.d.sibling =
                let_resolve_continuation(LET_EDGE_SENTINEL_DECODE(sib), topleaf_term, map_scratch, n, lo_w, hi_w);
        /* nextnode is never encoded: it is either a plain first-child wire index or LET_WIRE_EXIT. */
    }
    return 0;
}

/* ----------------------------------------------------------------------
 * The wire codec.
 *
 * A destination's import is packed and relabelled into full records as above; each record is then
 * encoded into a compact byte stream -- one kind byte per record, then the records back to back --
 * and the receiver decodes it into the same full record before installing.  Two kinds:
 *   FULL -- every field some reader of an imported node uses.  The fields no reader of an imported
 *           node ever touches are not sent, and are installed as fixed values (let_wire_decode).
 *   LEAF -- a single-particle leaf, without what such a leaf's own values determine: its centre of
 *           mass (from its position and mass), its zero size, count, flags and build time, and the
 *           sink fields of a particle that is not a sink.
 * A leaf is sent as LEAF only when decoding the LEAF form gives exactly what decoding the FULL form
 * gives, bit for bit, so the receiver installs the same node either way.  Encoder and decoder share
 * one field list.  Records are read and written with memcpy only: a record's place in the stream
 * carries no alignment.
 *
 * Every field below is listed under the same #if as its declaration in struct NODE / extNODE.  A
 * new NODE or extNODE field that a walk, the drift or the GPU prediction reads on an imported node
 * must be added here, or it arrives as zero.
 * ---------------------------------------------------------------------- */
/* Wire field list, record sizer, decoder, and link resolver live in let_wire_codec.h so the host
 * and device LET installers share one single source of truth. */



/* The encoded streams travel in whole units of this many bytes: large enough that an int count of them
 * spans any one exchange, small enough that the zero padding at the end of a stream does not matter. */
#ifndef LET_WIRE_UNIT_BYTES
#define LET_WIRE_UNIT_BYTES 64
#endif

/* A shipped record travels as LEAF / LEAF_PLAIN / LEAF_RT when it is a single-particle leaf
 * whose left-out fields hold exactly the values its receiver will restore -- routed through
 * let_wire_classify_leaf_ex() in let_wire_codec.h (shared SSOT with gpu_let_pack.cc). */
static inline int let_wire_classify_leaf(const struct LETNodeWire *w)
{
    Vec3<MyFloat> raw_v = {(MyFloat) 0, (MyFloat) 0, (MyFloat) 0};
    int has_raw_v = 0;
#ifdef RT_USE_GRAVTREE
    if(w->remote_id < 0)
    {
        const int p = -1 - w->remote_id;
        if(p >= 0 && p < NumPart)
        {
            raw_v = Vec3<MyFloat>{(MyFloat) P[p].Vel[0], (MyFloat) P[p].Vel[1], (MyFloat) P[p].Vel[2]};
            has_raw_v = 1;
        }
    }
#endif
    return let_wire_classify_leaf_ex(w, (integertime) All.Ti_Current, raw_v, has_raw_v);
}

static inline void let_wire_write_record(let_wire_writer &wr, const struct LETNodeWire &rec, int kind)
{
#ifdef RT_USE_GRAVTREE
    if(kind == LET_WIRE_KIND_LEAF_RT)
    {
        struct LETNodeWire tmp = rec;
        const int p = -1 - rec.remote_id;
        tmp.extnode.vs = Vec3<MyFloat>{(MyFloat) P[p].Vel[0], (MyFloat) P[p].Vel[1], (MyFloat) P[p].Vel[2]};
        let_wire_fields(wr, tmp, kind);
        return;
    }
#endif
    let_wire_fields(wr, rec, kind);
}

static inline void let_wire_tally_leaf(struct LETPackContext *pk, int kind)
{
    if(kind == LET_WIRE_KIND_LEAF_PLAIN) {pk->leaves_plain++;}
    else if(kind == LET_WIRE_KIND_LEAF_RT) {pk->leaves_rt++;}
    else if(kind == LET_WIRE_KIND_LEAF) {pk->leaves_compact++;}
    else {pk->leaves_full++;}
}

static inline struct let_wire_kind_sizes let_wire_build_kind_sizes(void)
{
    struct let_wire_kind_sizes ks = {{0, 0, 0, 0, 0}};
    ks.bytes[LET_WIRE_KIND_FULL]       = (int) let_wire_record_bytes(LET_WIRE_KIND_FULL);
    ks.bytes[LET_WIRE_KIND_LEAF]       = (int) let_wire_record_bytes(LET_WIRE_KIND_LEAF);
    ks.bytes[LET_WIRE_KIND_LEAF_PLAIN] = (int) let_wire_record_bytes(LET_WIRE_KIND_LEAF_PLAIN);
    ks.bytes[LET_WIRE_KIND_LEAF_RT]    = (int) let_wire_record_bytes(LET_WIRE_KIND_LEAF_RT);
    return ks;
}

/* Encode the n full records of one destination into a newly allocated stream: n kind bytes, then the
 * records, zero-padded to whole units.  The kinds are decided first, so the stream is allocated once at
 * its exact size and written in place.  Returns the number of units, or -1 if the stream could not be
 * had (the pack is then flagged as failed and nothing is shipped). */
static long long let_wire_encode_destination(struct LETPackContext *pk, const struct LETNodeWire *full, int n,
                                             unsigned char **out)
{
    *out = NULL;
    if(n <= 0) {return 0;}
    if(pk->wire_kinds_cap < (size_t) n)
    {
        unsigned char *nk = (unsigned char *) realloc(pk->wire_kinds, (size_t) n);
        if(!nk)
        {
            if(let_realloc_fail_should_print(pk)) {printf("LET pack: wire kind buffer realloc failed (%d records)\n", n);}
            pk->wire_failed_bytes += (long long)(n - (long long) pk->wire_kinds_cap);
            pk->pack_oom = 1;
            return -1;
        }
        let_wire_note_delta(pk, (long long)(n - (long long) pk->wire_kinds_cap));
        pk->wire_kinds = nk; pk->wire_kinds_cap = (size_t) n;
    }
    const struct let_wire_kind_sizes ks = let_wire_build_kind_sizes();
    size_t bytes = (size_t) n;
    for(int j = 0; j < n; j++)
    {
        const struct LETNodeWire *w = &full[j];
        /* The fields left out are read only behind the kicked bit; a shipped record carrying it would make
         * that omission wrong, so it is refused, every time, not assumed. */
        if(w->node.u.d.bitflags & (1u << BITFLAG_NODEHASBEENKICKED))
        {
            pk->kicked_records++;
            if(pk->kicked_records_first < 0 || w->remote_id < pk->kicked_records_first) {pk->kicked_records_first = w->remote_id;}
        }
        const int kind = let_wire_classify_leaf(w);
        if(w->leaf_tag == LET_LEAF_TAG_REAL_LEAF) {let_wire_tally_leaf(pk, kind);}
        pk->wire_kinds[j] = (unsigned char) kind;
        bytes += (size_t) ks.bytes[kind];
    }

    const size_t units = (bytes + LET_WIRE_UNIT_BYTES - 1) / LET_WIRE_UNIT_BYTES;
    if(units > (size_t) INT_MAX)
    {
        printf("LET pack: rank %d's import for one destination encodes to %g GB, beyond what one exchange can carry.\n",
               ThisTask, (double) bytes / 1e9);
        pk->pack_oom = 1;
        return -1;
    }
    unsigned char *buf = (unsigned char *) malloc(units * LET_WIRE_UNIT_BYTES);
    if(!buf)
    {
        if(let_realloc_fail_should_print(pk)) {printf("LET pack: wire stream malloc failed (%g MB)\n", (double)(units * LET_WIRE_UNIT_BYTES) / (1024.0 * 1024.0));}
        pk->wire_failed_bytes += (long long)(units * LET_WIRE_UNIT_BYTES);
        pk->pack_oom = 1;
        return -1;
    }
    memcpy(buf, pk->wire_kinds, (size_t) n);
    let_wire_writer wr = {buf + n};
    for(int j = 0; j < n; j++) {let_wire_write_record(wr, full[j], (int) pk->wire_kinds[j]);}
    memset(wr.p, 0, (size_t)(buf + units * LET_WIRE_UNIT_BYTES - wr.p));
    let_wire_note_delta(pk, (long long)(units * LET_WIRE_UNIT_BYTES));
    *out = buf;
    return (long long) units;
}

/* Streaming per-topleaf wire encoder: encodes each relabeled topleaf subtree immediately while its
 * full records are hot in L2/L3 cache into per-worker kind and payload buffers, keeping pk->scratch
 * sized to a single topleaf instead of an entire destination.  Produces the exact same wire format
 * as let_wire_encode_destination(). */
struct let_stream_encoder {
    int    total_records;
    size_t payload_bytes;
    size_t kind_bytes[LET_WIRE_KIND_COUNT];
    size_t sib_off[LET_WIRE_KIND_COUNT];
    size_t next_off[LET_WIRE_KIND_COUNT];
};

static inline void let_stream_encoder_init(struct let_stream_encoder *enc)
{
    enc->total_records = 0;
    enc->payload_bytes = 0;
    for(int k = 0; k < LET_WIRE_KIND_COUNT; k++)
    {
        enc->kind_bytes[k] = 0;
        enc->sib_off[k]    = (size_t) -1;
        enc->next_off[k]   = (size_t) -1;
    }
    for(int k = LET_WIRE_KIND_FULL; k < LET_WIRE_KIND_COUNT; k++)
    {
        enc->kind_bytes[k] = let_wire_record_bytes(k);
        let_wire_kind_link_offsets(k, &enc->sib_off[k], &enc->next_off[k]);
    }
}

static int let_stream_encode_subtree(struct LETPackContext *pk, struct let_stream_encoder *enc,
                                     struct LETNodeWire *sub, int sub_n)
{
    if(sub_n <= 0) {return 0;}
    if((long long) enc->total_records + (long long) sub_n > (long long) INT_MAX)
    {
        pk->pack_oom = 1;
        return -1;
    }
    const int base = enc->total_records;
    const size_t need_kinds = (size_t) base + (size_t) sub_n;
    if(pk->wire_kinds_cap < need_kinds)
    {
        size_t new_cap = pk->wire_kinds_cap ? pk->wire_kinds_cap : 4096;
        while(new_cap < need_kinds) {new_cap = (new_cap <= SIZE_MAX / 2) ? (new_cap * 2) : need_kinds;}
        unsigned char *nk = (unsigned char *) realloc(pk->wire_kinds, new_cap);
        if(!nk)
        {
            if(let_realloc_fail_should_print(pk)) {printf("LET pack: wire kind buffer realloc failed (%zu records)\n", need_kinds);}
            pk->wire_failed_bytes += (long long)(new_cap - pk->wire_kinds_cap);
            pk->pack_oom = 1;
            return -1;
        }
        let_wire_note_delta(pk, (long long)(new_cap - pk->wire_kinds_cap));
        pk->wire_kinds = nk; pk->wire_kinds_cap = new_cap;
    }
    const int *cached_p_arr = (pk->stream_compact_cache && pk->scratch_cached_p) ? pk->scratch_cached_p : NULL;
    /* Pass 1 (L2-hot): rebase wire links, classify kinds, and compute exact payload byte count. */
    size_t sub_pay_bytes = 0;
    for(int j = 0; j < sub_n; j++)
    {
        struct LETNodeWire *w = &sub[j];
        if(w->node.u.d.sibling  >= 0) {w->node.u.d.sibling  += base;}
        if(w->node.u.d.nextnode >= 0) {w->node.u.d.nextnode += base;}
        if(cached_p_arr && cached_p_arr[j] >= 0)
        {
            const int ck = let_leaf_cache_state_to_kind(
                __atomic_load_n(&g_let_leaf_cache.state[cached_p_arr[j]], __ATOMIC_ACQUIRE));
            let_wire_tally_leaf(pk, ck);
            pk->wire_kinds[(size_t) base + (size_t) j] = (unsigned char) ck;
            sub_pay_bytes += enc->kind_bytes[ck];
            continue;
        }
        if(w->node.u.d.bitflags & (1u << BITFLAG_NODEHASBEENKICKED))
        {
            pk->kicked_records++;
            if(pk->kicked_records_first < 0 || w->remote_id < pk->kicked_records_first) {pk->kicked_records_first = w->remote_id;}
        }
        const int kind = let_wire_classify_leaf(w);
        if(w->leaf_tag == LET_LEAF_TAG_REAL_LEAF) {let_wire_tally_leaf(pk, kind);}
        pk->wire_kinds[(size_t) base + (size_t) j] = (unsigned char) kind;
        sub_pay_bytes += enc->kind_bytes[kind];
    }
    if(enc->payload_bytes > SIZE_MAX - sub_pay_bytes) {pk->pack_oom = 1; return -1;}
    const size_t new_pay_bytes = enc->payload_bytes + sub_pay_bytes;
    if(need_kinds > SIZE_MAX - new_pay_bytes || need_kinds + new_pay_bytes > SIZE_MAX - LET_WIRE_UNIT_BYTES)
        {pk->pack_oom = 1; return -1;}
    if(pk->wire_payload_cap < new_pay_bytes)
    {
        size_t new_cap = pk->wire_payload_cap ? pk->wire_payload_cap : 65536;
        while(new_cap < new_pay_bytes) {new_cap = (new_cap <= SIZE_MAX / 2) ? (new_cap * 2) : new_pay_bytes;}
        unsigned char *np = (unsigned char *) realloc(pk->wire_payload, new_cap);
        if(!np)
        {
            if(let_realloc_fail_should_print(pk)) {printf("LET pack: wire payload buffer realloc failed (%g MB)\n", (double) new_cap / (1024.0 * 1024.0));}
            pk->wire_failed_bytes += (long long)(new_cap - pk->wire_payload_cap);
            pk->pack_oom = 1;
            return -1;
        }
        let_wire_note_delta(pk, (long long)(new_cap - pk->wire_payload_cap));
        pk->wire_payload = np; pk->wire_payload_cap = new_cap;
    }
    let_wire_writer wr = {pk->wire_payload + enc->payload_bytes};
    const unsigned char *leaf_cache_bytes = cached_p_arr ? g_let_leaf_cache.wire_bytes : NULL;
    const size_t cache_stride = g_let_leaf_cache.slot_stride;
    for(int j = 0; j < sub_n; j++)
    {
        const int kind = (int) pk->wire_kinds[(size_t) base + (size_t) j];
        if(cached_p_arr && cached_p_arr[j] >= 0)
        {
            const size_t rbytes = enc->kind_bytes[kind];
            memcpy(wr.p, leaf_cache_bytes + (size_t) cached_p_arr[j] * cache_stride, rbytes);
            memcpy(wr.p + enc->sib_off[kind], &sub[j].node.u.d.sibling, sizeof(int));
            if(enc->next_off[kind] != (size_t) -1)
            {
                memcpy(wr.p + enc->next_off[kind], &sub[j].node.u.d.nextnode, sizeof(int));
            }
            wr.p += rbytes;
        }
        else
        {
            let_wire_write_record(wr, sub[j], kind);
        }
    }
    enc->total_records = base + sub_n;
    enc->payload_bytes = (size_t)(wr.p - pk->wire_payload);
    return 0;
}

static long long let_stream_encoder_finish(struct LETPackContext *pk, const struct let_stream_encoder *enc,
                                           unsigned char **out_kinds, unsigned char **out_payload,
                                           size_t *out_payload_bytes, size_t *retain_kcap, size_t *retain_pcap)
{
    *out_kinds = NULL;
    *out_payload = NULL;
    *out_payload_bytes = 0;
    if(enc->total_records <= 0) {return 0;}
    const size_t n = (size_t) enc->total_records;
    if(n > SIZE_MAX - enc->payload_bytes) {pk->pack_oom = 1; return -1;}
    const size_t bytes = n + enc->payload_bytes;
    const size_t units = (bytes + LET_WIRE_UNIT_BYTES - 1) / LET_WIRE_UNIT_BYTES;
    if(units > (size_t) INT_MAX)
    {
        printf("LET pack: rank %d's import for one destination encodes to %g GB, beyond what one exchange can carry.\n",
               ThisTask, (double) bytes / 1e9);
        pk->pack_oom = 1;
        return -1;
    }
    const size_t pad_bytes = units * LET_WIRE_UNIT_BYTES - bytes;
    const size_t pay_padded = enc->payload_bytes + pad_bytes;
    size_t pay_stored = pay_padded;
    if(pk->wire_payload_cap < pay_padded)
    {
        unsigned char *np = (unsigned char *) realloc(pk->wire_payload, pay_padded);
        if(!np)
        {
            /* Do not raise pack_oom for <=63 bytes of P2P zero-padding: preserve the already-encoded
             * unpadded payload and report its unpadded length so let_exchange_nodes_impl's collective
             * P2P eligibility check cleanly selects the flat_send fallback, which adds the zero pad. */
            if(let_realloc_fail_should_print(pk)) {printf("LET pack: wire payload pad realloc failed (%g MB); falling back to flat_send\n", (double) pay_padded / (1024.0 * 1024.0));}
            pay_stored = enc->payload_bytes;
        }
        else
        {
            let_wire_note_delta(pk, (long long)(pay_padded - pk->wire_payload_cap));
            pk->wire_payload = np; pk->wire_payload_cap = pay_padded;
        }
    }
    if(pay_stored == pay_padded && pad_bytes > 0) {memset(pk->wire_payload + enc->payload_bytes, 0, pad_bytes);}
    /* Keep kinds and (normally zero-padded) payload separate for direct P2P. Retained
     * buffers grow across builds and are trimmed against the aggregate cap after MPI. */
    unsigned char *kbuf = pk->wire_kinds;
    const size_t k_slack = (n / 8 > 65536) ? (n / 8) : 65536;
    if(!retain_kcap && kbuf && pk->wire_kinds_cap > n + k_slack)
    {
        unsigned char *shrunk = (unsigned char *) realloc(kbuf, n);
        if(shrunk)
        {
            kbuf = shrunk;
            let_wire_note_delta(pk, -((long long)(pk->wire_kinds_cap - n)));
        }
    }
    unsigned char *pbuf = pk->wire_payload;
    const size_t pay_keep = (pay_stored > 0) ? pay_stored : 1;
    const size_t p_slack = (pay_keep / 8 > 65536) ? (pay_keep / 8) : 65536;
    if(!retain_pcap && pbuf && pk->wire_payload_cap > pay_keep + p_slack)
    {
        unsigned char *shrunk = (unsigned char *) realloc(pbuf, pay_keep);
        if(shrunk)
        {
            pbuf = shrunk;
            let_wire_note_delta(pk, -((long long)(pk->wire_payload_cap - pay_keep)));
        }
    }
    if(retain_kcap) {*retain_kcap = pk->wire_kinds_cap;}
    if(retain_pcap) {*retain_pcap = pk->wire_payload_cap;}
    pk->wire_kinds = NULL;
    pk->wire_kinds_cap = 0;
    pk->wire_payload = NULL;
    pk->wire_payload_cap = 0;
    *out_kinds = kbuf;
    *out_payload = pbuf;
    *out_payload_bytes = pay_stored;
    return (long long) units;
}

#ifndef SUBFIND   /* see the top-leaf branch in let_pack_topleaves */
/* The essentiality pack_recurse decides for a node, decided for a top leaf before any of it ships. */
static int let_topleaf_essential(struct LETPackContext *pk, int no, int *opener_out)
{
    const LETSourceQuery q = let_source_node_query(no);
    return let_node_essential_for_rank(pk, q.cen[0], q.cen[1], q.cen[2], q.com[0], q.com[1], q.com[2],
                                       q.len, q.mass, q.soft, q.n_sink, -1, opener_out);
}
#endif

/* Only the CPU streaming path borrows these buffers. The MPI send arrays own
 * their live pointers until exchange completes. Slots left idle by a split
 * destination or a GPU pack are still subject to the same aggregate cap. */
struct LETSendBuffers {
    unsigned char *kinds, *payload;
    size_t kinds_cap, payload_cap;
    LETSubtreeHeader *headers;
    int header_cap;
    bool leased;

    size_t bytes() const {return kinds_cap + payload_cap + (size_t) header_cap * sizeof(LETSubtreeHeader);}

    void release()
    {
        free(kinds);
        free(payload);
        free(headers);
        *this = {};
    }
};

static std::vector<LETSendBuffers> let_send_pool;
static size_t let_send_pool_bytes = 0;
extern "C" int gizmo_gpu_register_let_pool_cleanup(void (*release)());

static void let_pack_release_all()
{
    for(auto &slot : let_send_pool) {slot.release();}
    std::vector<LETSendBuffers>().swap(let_send_pool);
    let_send_pool_bytes = 0;
}

struct LETSourceRange {
    LETSourceBounds bounds;
    int end;
    bool can_prune;
};

#ifndef SUBFIND
/* Preorder over the original index range: left child follows its parent and a
 * subtree with m leaves spans 2*m-1 entries. No sorting or reordering of wires. */
static void let_build_source_ranges(LETSourceRange *ranges, const int *leaves, int lo, int hi)
{
    LETSourceRange &r = ranges[0];
    r.end = hi;
    if(hi - lo == 1) {
        const int no = DomainNodeIndex[leaves[lo]];
        const auto &node = Nodes[no];
        r.can_prune = (node.u.d.bitflags & (1u << BITFLAG_MULTIPLEPARTICLES)) && node.u.d.mass > 0;
        if(!r.can_prune) {return;}
        const LETSourceQuery q = let_source_node_query(no);
        auto &b = r.bounds;
        b.max_len = q.len;
        b.max_mass = q.mass;
        b.max_soft = q.soft;
        b.has_sink = q.n_sink > 0;
        for(int d = 0; d < 3; d++) {
            b.cen[d] = q.cen[d];
            const double offset = fabs(q.com[d] - b.cen[d]);
            if(!std::isfinite(offset)) {r.can_prune = false; return;}
            b.half = std::max(b.half, offset);
        }
        r.can_prune = b.max_len >= 0 && b.max_soft >= 0;
        return;
    }
    const int mid = lo + (hi - lo) / 2;
    LETSourceRange *left = ranges + 1, *right = ranges + 2 * (mid - lo);
    let_build_source_ranges(left, leaves, lo, mid);
    let_build_source_ranges(right, leaves, mid, hi);
    r.can_prune = left->can_prune && right->can_prune;
    if(!r.can_prune) {return;}
    const auto &a = left->bounds, &b = right->bounds;
    auto &out = r.bounds;
    out.max_len = std::max(a.max_len, b.max_len);
    out.max_mass = std::max(a.max_mass, b.max_mass);
    out.max_soft = std::max(a.max_soft, b.max_soft);
    out.has_sink = a.has_sink || b.has_sink;
    for(int d = 0; d < 3; d++) {
        const double low = std::min(a.cen[d] - a.half, b.cen[d] - b.half);
        const double high = std::max(a.cen[d] + a.half, b.cen[d] + b.half);
        out.cen[d] = 0.5 * (low + high);
        out.half = std::max(out.half, std::max(fabs(a.cen[d] - out.cen[d]) + a.half,
                                              fabs(b.cen[d] - out.cen[d]) + b.half));
    }
    out.half = std::nextafter(out.half, DBL_MAX);
}

static bool let_source_range_closed(LETPackContext *pk, const LETSourceBounds &b)
{
    if(pk->cover_n <= 0) {return true;}
    if(pk->cover_max_depth >= 62 || !let_cover_bounds_enabled(b.max_len)) {return false;}
    int stack[64] = {pk->cover_balanced_off};
    int sp = 1;
    /* The median tree can reject a range only if every exact cover leaf is
     * closed. The wire walk's deep-stack guard can open even without a leaf,
     * so ranges are never rejected here when that guard is reachable. */
    for(int budget = 16; sp > 0 && budget > 0; budget--) {
        const LETCoverNode &c = pk->cover_lazy_rank >= 0 ? pk->cover_root_stub : pk->cover[stack[--sp]];
        double lower[3], upper[3];
        if(!let_source_cover_distances(b, c, lower, upper, pk->cover_balanced_off > 0)) {return false;}
        if(!let_source_bound_opens(pk, c, lower, b.max_len, b.max_mass, b.max_soft, b.has_sink)) {
            if(pk->cover_lazy_rank >= 0) {return true;}
            continue;
        }
        if(c.c0 < 0 || sp + 2 > 64) {return false;}   /* a leaf or an unmaterialized root */
        stack[sp++] = c.c1;
        stack[sp++] = c.c0;
    }
    return sp == 0;
}
#endif

/* Pack own top leaves own_topleaves[k0, k1) against the cover already in pk, into out_buf / out_hdr_buf from index 0:
 * every link a record carries is a wire index in [0, count) or LET_WIRE_EXIT, and each subtree header gives the offset of its
 * top leaf's records, so the packs of consecutive ranges concatenate into the pack of their union by adding each range's start
 * to its links and offsets.  Returns the record count; 0 with *out_hdr_count = 0 when a buffer could not grow or the local
 * tree is malformed (pk->pack_oom is raised either way). */
static int let_pack_topleaves(struct LETPackContext *pk, const int *own_topleaves, int k0, int k1,
                              struct LETNodeWire **out_buf, int *out_capacity,
                              struct LETSubtreeHeader **out_hdr_buf, int *out_hdr_capacity, int *out_hdr_count,
                              struct let_stream_encoder *enc = NULL, const LETSourceRange *source_ranges = NULL)
{
    int count = 0;
    int hdr_count = 0;
    pk->stream_compact_cache = (enc != NULL && out_buf == &pk->scratch && g_let_leaf_cache.wire_bytes != NULL) ? 1 : 0;
    pk->compact_cache_oom = 0;
    /* Pack each of OUR topleaves' subtrees independently, entering pack_recurse from the
     * topleaf with sib_terminator = topleaf.sibling (topleaves already in R's domain are R's
     * own data and are skipped -- shipping them would be a self-reference).  R sees each
     * shipped subtree as the foreign content for that topleaf: the unpack step rewrites
     * Nodes[topleaf_in_R].u.d.nextnode = subtree_root. */
#ifndef SUBFIND
    size_t range_idx = 0;
    int range_start = 0;
#else
    (void) source_ranges;
#endif
    for(int k = k0; k < k1; )
    {
#ifndef SUBFIND
        if(source_ranges) {
            const LETSourceRange &r = source_ranges[range_idx++];
            const int span = r.end - range_start;
            if(r.end <= k || (span > 1 && r.can_prune && let_source_range_closed(pk, r.bounds))) {
                range_idx += 2 * (size_t) span - 2;
                range_start = r.end;
                k = std::max(k, r.end);
                continue;
            }
            if(span > 1) {continue;}   /* descend to the left child */
            range_start++;
        }
#endif
        if(enc) {count = 0;}   /* streaming mode reuses out_buf[0..) per topleaf while L2/L3 hot */
        const int i = own_topleaves[k++];
        int topleaf_no = DomainNodeIndex[i];
        int subtree_root = Nodes[topleaf_no].u.d.nextnode;
        int sib_term = Nodes[topleaf_no].u.d.sibling;

        /* Record wire offset BEFORE this topleaf's pack, so we can emit a
         * subtree header covering [wire_offset, *count) on the way out. */
        int wire_offset_before = count;

        /* Walk the topleaf's children via the sibling chain starting from subtree_root.
         * Track first/last wire indices so we can link consecutive children's sibling
         * pointers — without this, the receiver's walk would follow child1.sibling =
         * LET_EDGE_SENTINEL_BASE and exit after child1, missing child2..childN. */
        int first_child_wire_idx = -1;
        int last_child_wire_idx  = -1;
        int child = subtree_root;
        int topleaf_opener = -1;
#ifndef SUBFIND
        /* A multi-particle top leaf that no target in R's cover would open needs none of its children on R, and R
           already holds the top leaf itself, with this rank's moments, from the top-leaf moment exchange: ship nothing.
           R's copy keeps its pseudo-particle as first child and is marked at install (BITFLAG_SUBTREE_NOT_IMPORTED), which every
           gravity walk on R reads as a truncated aggregate (grav_classify_node): the copy is used where it stands, exactly as it would be with the children
           present, and a walk that opens it -- the copy having gone stale since this build -- records the import as
           short and is repaired, as at any other truncated node.  Not done with SUBFIND, whose potential walk opens by
           its own test and uses a truncated node as it finds it, so there every top leaf keeps its children. */
        if((Nodes[topleaf_no].u.d.bitflags & (1u << BITFLAG_MULTIPLEPARTICLES)) && Nodes[topleaf_no].u.d.mass > 0
           && !let_topleaf_essential(pk, topleaf_no, &topleaf_opener)) {if(pk->pack_oom) goto pack_oom_bail; continue;}   /* a massless top leaf with particles still ships, so R's check at install sees it redirected, as before */
        if(pk->pack_oom) goto pack_oom_bail;
#endif
        LETCoverFrontier topleaf_frontier;
        if(topleaf_opener >= 0) {
            let_init_cover_frontier(topleaf_frontier, let_source_node_query(topleaf_no));
        }
        const LETCoverFrontierScope frontier_scope(topleaf_opener >= 0 ? &topleaf_frontier : NULL);
        while(child != sib_term && child >= 0)
        {
            int next_child;
            int child_wire_idx = -1;
#if TREE_LEAF_BUCKET_SIZE > 1
            /* A multi-particle leaf emits several wires at once; the level then continues from the
             * last of them rather than the first. */
            int batch_last_wire_idx = -1;
#endif
            if(child < All.TreeParticleSlots)
            {
#if TREE_LEAF_BUCKET_SIZE > 1
                int grp_first = -1, grp_last = -1;
                const int grp = let_emit_leaf_group(pk, topleaf_no, child, sib_term, out_buf, &count,
                                                    out_capacity, &grp_first, &grp_last, &next_child, topleaf_opener);
                if(grp < 0)
                {
                    if(pk->compact_cache_oom && !pk->pack_oom) {break;}
                    goto pack_oom_bail;
                }
                if(grp > 0) {child_wire_idx = grp_first; batch_last_wire_idx = grp_last;}
                else
#endif
                {
                    /* Particle directly under topleaf -- synthesize leaf */
                    grow_wire_buf(pk, out_buf, count + 1, out_capacity);
                    if(pk->pack_oom) goto pack_oom_bail;   /* realloc failed: ship nothing for R */
                    if(pk->compact_cache_oom) {break;}
                    child_wire_idx = count;
                    let_emit_leaf_to_slot(pk, child, LET_WIRE_EXIT, &(*out_buf)[count], count);
                    count++;
                    next_child = Nextnode[child];
                }
            }
            else if(child < All.TreeNodeIndexBase)
            {
                /* Malformed: no valid object lives between the particle slots and the node index
                 * base.  Stop before Nodes[child] is read at a negative offset; ship nothing. */
                printf("LET pack FATAL: child index %d falls between the particle slots (%d) and the node index base (%d) (rank %d).\n",
                       child, All.TreeParticleSlots, All.TreeNodeIndexBase, ThisTask); fflush(stdout); endrun(90001024);
                pk->pack_oom = 1;   /* endrun is a soft stop that returns: raise the pack-failure flag
                                       * the callers already test, so the empty payload below is not
                                       * mistaken for a successfully packed LET */
                goto pack_oom_bail;
            }
            else if(child < All.TreeNodeIndexBase + MaxNodes)
            {
                int child_sib = Nodes[child].u.d.sibling;
                child_wire_idx = count;
                pack_recurse(pk, child, child_sib, topleaf_no, out_buf, &count, out_capacity, topleaf_opener);
                if(pk->pack_oom) goto pack_oom_bail;   /* recursion hit a realloc OOM: ship nothing for R */
                if(pk->compact_cache_oom) {break;}
                if(count == child_wire_idx) child_wire_idx = -1;  /* pack_recurse added nothing */
                next_child = child_sib;
            }
            else
            {
                next_child = Nextnode[All.TreeParticleSlots + (child - All.TreeNodeIndexBase - MaxNodes - MaxForeignNodes)];
            }
            /* Link this child into the top-level sibling chain */
            if(child_wire_idx >= 0)
            {
                if(first_child_wire_idx < 0) first_child_wire_idx = child_wire_idx;
                if(last_child_wire_idx >= 0)
                    (*out_buf)[last_child_wire_idx].node.u.d.sibling = child_wire_idx;
                last_child_wire_idx = child_wire_idx;
#if TREE_LEAF_BUCKET_SIZE > 1
                if(batch_last_wire_idx >= 0) {last_child_wire_idx = batch_last_wire_idx;}
#endif
            }
            child = next_child;
        }
        if(pk->compact_cache_oom)
        {
            /* Optional cached-leaf tag array could not grow: release it, disable compact-cache
             * tagging for the rest of this destination, and repack this topleaf via the normal path. */
            if(pk->scratch_cached_p)
            {
                let_wire_note_delta(pk, -((long long) pk->scratch_cached_p_cap * (long long) sizeof(int)));
                free(pk->scratch_cached_p); pk->scratch_cached_p = NULL; pk->scratch_cached_p_cap = 0;
            }
            pk->stream_compact_cache = 0;
            pk->compact_cache_oom = 0;
            count = wire_offset_before;
            k--;
#ifndef SUBFIND
            if(source_ranges) {range_idx--; range_start--;}
#endif
            continue;
        }
        /* Last top-level child exits this topleaf directly (sib_term == topleaf_term).  Only on a
         * premature negative break with sib_term >= 0 do we fall back to the encoded sentinel. */
        if(last_child_wire_idx >= 0)
        {
            if(child == sib_term || sib_term < 0)
                (*out_buf)[last_child_wire_idx].node.u.d.sibling = LET_WIRE_EXIT;
            else
                (*out_buf)[last_child_wire_idx].node.u.d.sibling = LET_EDGE_SENTINEL_ENCODE(sib_term);
        }

        /* Emit subtree header if this topleaf shipped any nodes */
        int subtree_count = count - wire_offset_before;
        if(subtree_count > 0)
        {
            /* RELABEL: resolve encoded sibling terminators using the worker's reusable map
             * (only allocated/sorted when encoded edges are present). */
            if(let_relabel_subtree(pk, *out_buf, wire_offset_before, count, sib_term) != 0) {goto pack_oom_bail;}

            int header_wire_offset = wire_offset_before;
            if(enc)
            {
                header_wire_offset = enc->total_records;
                if(let_stream_encode_subtree(pk, enc, *out_buf, subtree_count) != 0) {goto pack_oom_bail;}
            }

            grow_hdr_buf(pk, out_hdr_buf, hdr_count + 1, out_hdr_capacity);
            if(pk->pack_oom) goto pack_oom_bail;   /* realloc failed: ship nothing for R */
            (*out_hdr_buf)[hdr_count].topleaf_idx = i;
            (*out_hdr_buf)[hdr_count].wire_offset = header_wire_offset;
            (*out_hdr_buf)[hdr_count].count       = subtree_count;
            (*out_hdr_buf)[hdr_count]._pad0       = 0;
            hdr_count++;
        }
    }
    pk->stream_compact_cache = 0;
    *out_hdr_count = hdr_count;
    return enc ? enc->total_records : count;

pack_oom_bail:
    /* realloc failed mid-pack: ship a zero payload for this rank (not a partial
     * subtree). let_run_exchange returns nonzero and the run drains after the
     * pseudodata exchange completes. */
    pk->stream_compact_cache = 0;
    pk->compact_cache_oom = 0;
    *out_hdr_count = 0;
    return 0;
}

/* One destination's cover, built once and read by every worker that packs a run of top leaves for it. */
static struct LETPackContext *g_pack_dest = NULL;
static int g_pack_dest_n = 0;

/* A run of own top leaves packed for one destination, kept until the destination's runs are joined. */
struct LETPackRun {
    int r, k0, k1, n, cap, hcnt, hcap, failed;
    struct LETNodeWire *buf;
    struct LETSubtreeHeader *hdr;
};

/* Pack a chosen subset of destinations as runs of own top leaves across all workers (used both when fewer
 * destinations than workers exist and when one or more outlier destinations would otherwise dominate a single
 * worker thread in the per-destination loop). Covers are built per destination in parallel, runs are packed in
 * parallel against them, then each destination's runs are joined in top-leaf order -- each run's links and
 * header offsets shifted by the records before it -- and encoded. Returns 1 if run-split setup succeeded and
 * the pack ran (with done_flags[r] set to 1 for each destination that finished cleanly, and 0 for any optional
 * split destination left for the streaming fallback); returns 0 if setup allocations failed before packing began. */
static int let_pack_subset_in_runs(int n_workers, const int *dests_in, int n_dest_in,
                                   const int *own_topleaves, int n_own,
                                   unsigned char **send_per_rank, int *send_count, int *send_units,
                                   struct LETSubtreeHeader **send_hdr_per_rank, int *send_hdr_count,
                                   int optional_split, unsigned char *done_flags, const LETSourceRange *source_ranges)
{
    if(n_dest_in <= 0 || n_own < 2) {return 1;}
    if(g_pack_dest_n < n_dest_in)
    {
        struct LETPackContext *nd = (struct LETPackContext *) realloc(g_pack_dest, (size_t) n_dest_in * sizeof(struct LETPackContext));
        if(!nd)
        {
            if(optional_split) {return 0;}
            printf("LET pack: destination cover table realloc failed (%d destinations)\n", n_dest_in);
            g_let_pack_oom = 1;
            return 0;
        }
        memset(nd + g_pack_dest_n, 0, (size_t)(n_dest_in - g_pack_dest_n) * sizeof(struct LETPackContext));
        g_pack_dest = nd; g_pack_dest_n = n_dest_in;
    }
    /* runs per destination: about four per worker over the subset, never more than the top leaves; split by particle
     * count so the runs carry similar work */
    int per_dest = (4 * n_workers + n_dest_in - 1) / n_dest_in;
    if(per_dest > n_own) {per_dest = n_own;}
    if(per_dest < 1) {per_dest = 1;}
    std::vector<long long> weight_prefix;
    std::vector<int> bounds;
    std::vector<struct LETPackRun> runs;
    std::vector<int> dest_slot;
    try
    {
        weight_prefix.assign((size_t) n_own + 1, 0);
        for(int k = 0; k < n_own; k++)
        {
            const long np = Nodes[DomainNodeIndex[own_topleaves[k]]].N_part;
            weight_prefix[(size_t) k + 1] = weight_prefix[(size_t) k] + ((np > 0) ? np : 1);
        }
        bounds.assign((size_t) per_dest + 1, 0);
        bounds[(size_t) per_dest] = n_own;
        for(int c = 1, k = 0; c < per_dest; c++)
        {
            const long long target = weight_prefix[(size_t) n_own] * c / per_dest;
            while(k < n_own && weight_prefix[(size_t) k + 1] <= target) {k++;}
            bounds[(size_t) c] = (k > bounds[(size_t) c - 1]) ? k : bounds[(size_t) c - 1] + 1;
            if(bounds[(size_t) c] > n_own - (per_dest - c)) {bounds[(size_t) c] = n_own - (per_dest - c);}
        }
        runs.reserve((size_t) n_dest_in * (size_t) per_dest);
        for(int d = 0; d < n_dest_in; d++)
            for(int c = 0; c < per_dest; c++)
                {if(bounds[(size_t) c + 1] > bounds[(size_t) c]) {struct LETPackRun x = {}; x.r = dests_in[d]; x.k0 = bounds[(size_t) c]; x.k1 = bounds[(size_t) c + 1]; runs.push_back(x);}}
        dest_slot.assign((size_t) NTask, -1);
        for(int d = 0; d < n_dest_in; d++) {dest_slot[(size_t) dests_in[d]] = d;}
    }
    catch(const std::bad_alloc &)
    {
        if(optional_split) {return 0;}
        printf("LET pack: run-split setup allocation failed (%d destinations)\n", n_dest_in);
        g_let_pack_oom = 1;
        return 0;
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(n_workers)
#endif
    for(int d = 0; d < n_dest_in; d++) {
        g_pack_dest[d].pack_oom = 0;
        let_build_cover_tree(&g_pack_dest[d], dests_in[d], source_ranges != NULL);
    }
    if(!optional_split)
    {
        for(int d = 0; d < n_dest_in; d++) {if(g_pack_dest[d].pack_oom) {g_let_pack_oom = 1;}}
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(n_workers)
#endif
    for(int u = 0; u < (int) runs.size(); u++)
    {
#ifdef _OPENMP
        struct LETPackContext *pk = &g_pack_ctx[omp_get_thread_num()];
#else
        struct LETPackContext *pk = &g_pack_ctx[0];
#endif
        struct LETPackRun &x = runs[u];
        const struct LETPackContext *dc = &g_pack_dest[dest_slot[(size_t) x.r]];
        if(dc->pack_oom) {x.n = 0; x.hcnt = 0; x.failed = 1; continue;}
        const int oom_before = pk->pack_oom;
        if(optional_split) {pk->pack_oom = 0;}
        /* the worker reads the destination's cover for this run; its own cover buffers are put back afterwards */
        struct LETCoverNode *own_cover = pk->cover; struct LETCoverLeaf *own_leaves = pk->cover_leaves;
        const int own_cover_n = pk->cover_n, own_cover_cap = pk->cover_cap, own_leaf_cap = pk->cover_leaf_cap;
        const int own_max_depth = pk->cover_max_depth, own_hint = pk->last_open_leaf;
        const int own_balanced_off = pk->cover_balanced_off;
        pk->cover = dc->cover; pk->cover_n = dc->cover_n; pk->cover_leaves = dc->cover_leaves;
        pk->cover_cap = dc->cover_cap; pk->cover_leaf_cap = dc->cover_leaf_cap;
        pk->cover_max_depth = dc->cover_max_depth;
        pk->cover_balanced_off = dc->cover_balanced_off;
        pk->last_open_leaf = -1;
        x.n = let_pack_topleaves(pk, own_topleaves, x.k0, x.k1, &x.buf, &x.cap, &x.hdr, &x.hcap, &x.hcnt, NULL, source_ranges);
        x.failed = pk->pack_oom ? 1 : 0;
        if(optional_split) {pk->pack_oom = oom_before;}
        pk->cover = own_cover; pk->cover_n = own_cover_n; pk->cover_leaves = own_leaves;
        pk->cover_cap = own_cover_cap; pk->cover_leaf_cap = own_leaf_cap;
        pk->cover_max_depth = own_max_depth;
        pk->cover_balanced_off = own_balanced_off;
        pk->last_open_leaf = own_hint;
    }

    /* join each destination's runs in top-leaf order (runs are listed destination by destination, in order), then encode */
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(n_workers)
#endif
    for(int d = 0; d < n_dest_in; d++)
    {
#ifdef _OPENMP
        struct LETPackContext *pk = &g_pack_ctx[omp_get_thread_num()];
#else
        struct LETPackContext *pk = &g_pack_ctx[0];
#endif
        const int r = dests_in[d];
        const int oom_before = pk->pack_oom;
        if(optional_split) {pk->pack_oom = 0;}
        int total = 0, htotal = 0, failed = g_pack_dest[d].pack_oom ? 1 : 0;
        for(const struct LETPackRun &x : runs) {if(x.r == r) {total += x.n; htotal += x.hcnt; failed |= x.failed;}}
        int hcap = 0;
        if(!failed && total > 0) {grow_wire_buf(pk, &pk->scratch, total, &pk->scratch_cap); grow_hdr_buf(pk, &send_hdr_per_rank[r], htotal, &hcap);}
        failed |= pk->pack_oom;
        int base = 0, hbase = 0;
        for(const struct LETPackRun &x : runs)
        {
            if(x.r != r || failed) {continue;}
            for(int w = 0; w < x.n; w++)
            {
                struct LETNodeWire &rec = x.buf[w];
                if(rec.node.u.d.nextnode >= 0) {rec.node.u.d.nextnode += base;}
                if(rec.node.u.d.sibling  >= 0) {rec.node.u.d.sibling  += base;}
                pk->scratch[base + w] = rec;
            }
            for(int h = 0; h < x.hcnt; h++) {struct LETSubtreeHeader hd = x.hdr[h]; hd.wire_offset += base; send_hdr_per_rank[r][hbase + h] = hd;}
            base += x.n; hbase += x.hcnt;
        }
        const long long units = (failed || total == 0) ? (failed ? -1 : 0) : let_wire_encode_destination(pk, pk->scratch, total, &send_per_rank[r]);
        if(units < 0)
        {
            if(send_per_rank[r])     {free(send_per_rank[r]);     send_per_rank[r]     = NULL;}
            if(optional_split && send_hdr_per_rank[r])
            {
                let_wire_note_delta(pk, -((long long) hcap * (long long) sizeof(struct LETSubtreeHeader)));
                free(send_hdr_per_rank[r]); send_hdr_per_rank[r] = NULL;
            }
            total = 0; htotal = 0;
        }
        else if(done_flags)
        {
            done_flags[r] = 1;
        }
        send_count[r] = total;
        send_units[r] = (units > 0) ? (int) units : 0;
        send_hdr_count[r] = htotal;
        /* this destination's runs are no longer needed: free them now, so the joined copy and the runs of every destination
         * are not all held at once.  Their growth went on the ledgers of the workers that packed them; the release goes on
         * this worker's, and the ledgers are summed after the pack. */
        for(struct LETPackRun &x : runs)
        {
            if(x.r != r) {continue;}
            let_wire_note_delta(pk, -((long long) x.cap * (long long) sizeof(struct LETNodeWire)
                                    + (long long) x.hcap * (long long) sizeof(struct LETSubtreeHeader)));
            free(x.buf); free(x.hdr); x.buf = NULL; x.hdr = NULL;
        }
        if(optional_split) {pk->pack_oom = oom_before;}
    }
    if(optional_split)
    {
        /* Always release split-only join scratch and destination covers before the
         * whole-destination streaming loop runs (both for any failed retries and so
         * unsplit destinations do not compete with full-destination scratch). */
        for(int t = 0; t < g_pack_ctx_n; t++)
        {
            struct LETPackContext *pk = &g_pack_ctx[t];
            if(pk->scratch)
            {
                let_wire_note_delta(pk, -((long long) pk->scratch_cap * (long long) sizeof(struct LETNodeWire)));
                free(pk->scratch); pk->scratch = NULL; pk->scratch_cap = 0;
            }
            if(pk->scratch_cached_p)
            {
                let_wire_note_delta(pk, -((long long) pk->scratch_cached_p_cap * (long long) sizeof(int)));
                free(pk->scratch_cached_p); pk->scratch_cached_p = NULL; pk->scratch_cached_p_cap = 0;
            }
        }
        for(int d = 0; d < g_pack_dest_n; d++)
        {
            free(g_pack_dest[d].cover);        g_pack_dest[d].cover        = NULL; g_pack_dest[d].cover_cap = 0; g_pack_dest[d].cover_n = 0;
            free(g_pack_dest[d].cover_leaves); g_pack_dest[d].cover_leaves = NULL; g_pack_dest[d].cover_leaf_cap = 0;
            g_pack_dest[d].cover_max_depth = 0; g_pack_dest[d].pack_oom = 0;
        }
    }
    return 1;
}

static void let_pack_destinations_in_runs(int n_workers, const struct LETPerRankPayload *all_payloads, const int *own_topleaves, int n_own,
                                          unsigned char **send_per_rank, int *send_count, int *send_units,
                                          struct LETSubtreeHeader **send_hdr_per_rank, int *send_hdr_count,
                                          const LETSourceRange *source_ranges)
{
    std::vector<int> dests;
    try
    {
        for(int r = 0; r < NTask; r++) {if(r != ThisTask && all_payloads[r].has_cover) {dests.push_back(r);}}
    }
    catch(const std::bad_alloc &)
    {
        printf("LET pack: destination list allocation failed\n");
        g_let_pack_oom = 1;
        return;
    }
    (void) let_pack_subset_in_runs(n_workers, dests.data(), (int) dests.size(), own_topleaves, n_own,
                                   send_per_rank, send_count, send_units, send_hdr_per_rank, send_hdr_count,
                                   /*optional_split=*/0, /*done_flags=*/NULL, source_ranges);
}

extern "C" int let_pack_for_rank(struct LETPackContext *pk, int R,
                                  const struct LETPerRankPayload *all_ranks,
                                  const int *own_topleaves, int n_own_topleaves,
                                  struct LETNodeWire **out_buf,
                                  int *out_capacity,
                                  struct LETSubtreeHeader **out_hdr_buf,
                                  int *out_hdr_capacity,
                                  int *out_hdr_count)
{
    /* No-real-receiver guard: ship nothing to a receiver with no local cover at all (no owned
     * topleaves -> degenerate origin bbox).  Inactive particles still count; only a rank with
     * zero local cover is skipped.  Without this the all-local cover would over-open the whole
     * tree for an empty rank (its min_OldAcc==0 makes the relative criterion open everything). */
    if(!all_ranks[R].has_cover)
    {
        *out_hdr_count = 0;
        return 0;
    }
    /* Build R's cluster cover tree (file-scope pk->cover*, consumed by
     * let_node_essential_for_rank during this receiver's pack). R's clusters span all of
     * R's particles. */
    let_build_cover_tree(pk, R);
    if(pk->pack_oom) {*out_hdr_count = 0; return 0;}
    return let_pack_topleaves(pk, own_topleaves, 0, n_own_topleaves, out_buf, out_capacity, out_hdr_buf, out_hdr_capacity, out_hdr_count);
}

/* ----------------------------------------------------------------------
 * Step 4 + 5: MPI exchange + install in one scope.
 *
 * GIZMO mymalloc is a strict LIFO stack.  An earlier draft returned
 * flat_recv / flat_hdr_recv to the caller while freeing intermediates
 * in this function -- that left the recv buffers mid-stack and
 * triggered "Wrong call of myfree(): not the last allocated block!"
 * the moment any caller tried to free anything below them.  Solution:
 * keep the unpack call inside this scope, so all temporaries can be
 * released in strict reverse-alloc order before returning.
 * ---------------------------------------------------------------------- */
/* Host-side provenance of installed foreign slots for targeted on-demand LET patching:
 * g_foreign_remote_id maps each foreign slot to the sender's local node index (>= TreeNodeIndexBase)
 * or head particle (-1 - head for truncated leaf-bucket aggregates); g_foreign_slot_prefix and
 * g_patch_slot_ranges map each foreign slot back to its owning sender rank. */
static std::vector<int> g_foreign_remote_id;
static std::vector<int> g_foreign_slot_prefix;
struct LETPatchSlotRange { int begin, end, sender; };
static std::vector<struct LETPatchSlotRange> g_patch_slot_ranges;

/* The same device buffers serve GPU MPI and the host-staged Wave 3 path. */
static char *w3_d_send = nullptr, *w3_d_recv = nullptr;
static size_t w3_d_send_cap = 0, w3_d_recv_cap = 0;
static bool w3_buffers_in_use = false;

int let_w3_mpi_buffers_trim_if_idle(void)
{
    if(w3_buffers_in_use || (!w3_d_send && !w3_d_recv)) {return 0;}
    gizmo_gpu_free_mpi_direct(w3_d_send);
    gizmo_gpu_free_mpi_direct(w3_d_recv);
    w3_d_send = w3_d_recv = nullptr;
    w3_d_send_cap = w3_d_recv_cap = 0;
    return 1;
}
static unsigned long long g_let_slot_rearrange_epoch = 0;
static unsigned long long g_let_export_slot_epoch = 0;

extern "C" void let_note_particle_slots_rearranged(void)
{
    g_let_slot_rearrange_epoch++;
}

/* Records one parallel decode task takes at a time. */
#define LET_DECODE_BLOCK_RECORDS 4096

static let_exchange_status_t let_unpack_and_install_peers(
    const unsigned char *recv_buf,
    const int *recv_count_per_rank,
    const int *recv_units_per_rank,
    const int *recv_offsets_per_rank,
    const struct LETSubtreeHeader *recv_hdr_buf,
    const int *recv_hdr_count_per_rank,
    const int *recv_hdr_offsets_per_rank,
    int recv_hdr_count_total,
    const int *foreign_slot_prefix,
    const int *peers,
    int n_peers);

static let_exchange_status_t let_unpack_and_install_peers_device(
    const unsigned char *d_recv_buf,
    size_t recv_bytes,
    const int *recv_count_per_rank,
    const int *recv_units_per_rank,
    const size_t *recv_byte_off_per_rank,
    const struct LETSubtreeHeader *recv_hdr_buf,
    const int *recv_hdr_count_per_rank,
    const int *recv_hdr_offsets_per_rank,
    int recv_hdr_count_total,
    const int *foreign_slot_prefix,
    const int *peers,
    int n_peers,
    std::vector<struct let_install_dev_peer> &dev_peers,
    std::vector<struct let_install_dev_block> &dev_blocks,
    int *used_gpu_install_out,
    long long *verified_nodes_out);

static let_exchange_status_t let_exchange_nodes_impl(unsigned char **send_buf_per_rank,
                                   unsigned char **send_kinds_per_rank,
                                   const size_t *send_payload_bytes_per_rank,
                                   const int *send_count_per_rank,
                                   const int *send_units_per_rank,
                                   struct LETSubtreeHeader **send_hdr_per_rank,
                                   const int *send_hdr_count_per_rank,
                                   long long *foreign_needed_out,
                                   int gpu_w3_all = 0,
                                   int *w3_used_out = NULL,
                                   int *w3_mode_out = NULL,
                                   int *w3_win_count_out = NULL,
                                   long long *w3_verified_nodes_out = NULL)
{
    if(w3_used_out)           {*w3_used_out = 0;}
    if(w3_mode_out)           {*w3_mode_out = 0;}
    if(w3_win_count_out)      {*w3_win_count_out = 0;}
    if(w3_verified_nodes_out) {*w3_verified_nodes_out = 0;}
    /* First exchange the record counts, the encoded sizes and the header counts.  Records decide the
     * foreign slots and capacity; the encoded sizes decide the transport and its rounds. */
    int *send_counts_int = (int *) mymalloc("LET_send_counts",     NTask * sizeof(int));
    int *recv_counts_int = (int *) mymalloc("LET_recv_counts",     NTask * sizeof(int));
    int *send_units_int  = (int *) mymalloc("LET_send_units",      NTask * sizeof(int));
    int *recv_units_int  = (int *) mymalloc("LET_recv_units",      NTask * sizeof(int));
    int *send_hdr_counts = (int *) mymalloc("LET_send_hdr_counts", NTask * sizeof(int));
    int *recv_hdr_counts = (int *) mymalloc("LET_recv_hdr_counts", NTask * sizeof(int));
    {
        /* the three per-peer figures travel together, in one collective */
        int *both = (int *) mymalloc("LET_count_triples", 6 * NTask * sizeof(int));
        for(int r = 0; r < NTask; r++)
        {
            both[3 * r + 0] = send_count_per_rank[r];
            both[3 * r + 1] = send_units_per_rank[r];
            both[3 * r + 2] = send_hdr_count_per_rank[r];
        }
        MPI_Alltoall(both, 3, MPI_INT, both + 3 * NTask, 3, MPI_INT, MPI_COMM_WORLD);
        for(int r = 0; r < NTask; r++)
        {
            send_counts_int[r] = send_count_per_rank[r]; recv_counts_int[r] = both[3 * NTask + 3 * r + 0];
            send_units_int[r]  = send_units_per_rank[r];  recv_units_int[r]  = both[3 * NTask + 3 * r + 1];
            send_hdr_counts[r] = send_hdr_count_per_rank[r]; recv_hdr_counts[r] = both[3 * NTask + 3 * r + 2];
        }
        myfree(both);
    }

    /* Only the receive total is needed here, to settle capacity before any window installs.
     * Accumulate in 64-bit so large imports cannot wrap before the collective overflow check. */
    long long total_recv = 0;
    for(int r = 0; r < NTask; r++) { total_recv += (long long) recv_counts_int[r]; }

    /* The complete receive vector is in hand, so this rank now knows EXACTLY how many foreign
     * nodes it is about to install -- and it knows it before a single one has been installed.
     * That is what makes the foreign arena affordable: it is sized from this rank's own
     * import -- reserved at tree allocation from this rank's past demand, and grown
     * here if this one is larger -- rather than to an index ceiling every rank shares.
     *
     * Two separate questions, in order.  First, does the import fit the INDEX range?  That is the
     * retryable case and only this one: force_treebuild raises the ceiling and rebuilds, which
     * genuinely fixes it.  It is a rank-local question whose answer is reduced before any rank
     * returns, since a rank that left on its own would strand the others in a later collective. */
    long long foreign_needed = (long long) Numforeignnodes + total_recv;
    if(foreign_needed_out) *foreign_needed_out = foreign_needed;
    int foreign_vote_local[2] = {
        (foreign_needed > (long long) MaxForeignNodes) ? 1 : 0,
        force_tree_foreign_needs_physical_grow(foreign_needed)
    };
    int foreign_vote_any[2] = {0, 0};
    MPI_Allreduce(foreign_vote_local, foreign_vote_any, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(foreign_vote_any[0])
    {
        myfree(recv_hdr_counts); myfree(send_hdr_counts);
        myfree(recv_units_int);  myfree(send_units_int);
        myfree(recv_counts_int); myfree(send_counts_int);
        return LET_OVERFLOW_RETRYABLE;
    }

    /* Second, is the memory there?  Every rank asks -- one importing nothing asks for nothing --
     * and the answers are reduced, because what follows is collective and because a rank whose
     * tree cannot hold the import must not begin installing into it.  Unlike the ceiling this is
     * not retryable: the ceiling can be raised, node memory cannot, so it joins the hard-failure
     * statuses the caller already drains. */
    /* force_tree_grow_foreign_storage reserves geometric + patch headroom when it fits,
     * proactively piggybacks tight ranks when foreign_vote_any[1] is set (0 extra barriers),
     * and falls back silently to exact foreign_needed under memory pressure. */
    int grow_failed_local = (force_tree_grow_foreign_storage(foreign_needed, foreign_vote_any[1]) != 0) ? 1 : 0;
    if(!grow_failed_local && AllocatedForeignNodes > 0)
    {
        /* Every foreign slot with storage must have its leaf identity on both sides before anything is installed: the
           install and its mirror copy skip a missing sidecar silently, and the device walk then reads garbage tags. */
        const struct gpu_gravity_tree_soa_t *mirror = gpu_gravity_tree_soa();
        const int host_ok = (ForeignLeafTag && ForeignLeafType && ForeignLeafZeta && ForeignLeafSoft) ? 1 : 0;
        const int mirror_ok = (!mirror || !mirror->center)
                              || (mirror->foreign_leaf_tag && mirror->foreign_leaf_cap >= AllocatedForeignNodes
                                  && gpu_gravity_tree_capacity() >= MaxNodes + AllocatedForeignNodes);
        if(!host_ok || !mirror_ok)
        {
            printf("LET install: rank %d has %d foreign slots of storage but %s "
                   "(host sidecar %d, mirror sidecar %d, mirror nodes %d of %d needed). Stopping.\n", ThisTask, AllocatedForeignNodes,
                   host_ok ? "the GPU node mirror lacks room for them" : "the host lacks their foreign-leaf sidecar", host_ok,
                   mirror ? mirror->foreign_leaf_cap : -1, gpu_gravity_tree_capacity(), MaxNodes + AllocatedForeignNodes);
            fflush(stdout);
            grow_failed_local = 1;
        }
    }
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    if(!grow_failed_local && let_foreign_leaf_id_reserve(AllocatedForeignNodes) != 0)
    {
        if((long long) AllocatedForeignNodes == foreign_needed
           || let_foreign_leaf_id_reserve((int) foreign_needed) != 0)
        {
            printf("LET install: rank %d could not allocate the foreign-leaf ID sidecar for %lld slots. Stopping.\n",
                   ThisTask, foreign_needed);
            fflush(stdout);
            grow_failed_local = 1;
        }
    }
#endif
    /* Wave 3 pre-allocation BEFORE the grow_failed collective (zero extra MPI collectives):
     * allocate bounded DeviceSpace send/recv buffers ONCE (plus host staging if GTL=0) and
     * pre-reserve ALL host window bookkeeping vectors under the collective admission vote so
     * no rank can throw std::bad_alloc or hit HBM OOM mid-exchange while peers post MPI. */
    static constexpr int    W3_MAX_WIN_PEERS = 64;
    static constexpr double W3_HBM_FRACTION  = 0.5;
    const int w3_gpu_direct = (gizmo_mpi_gpu_direct_enabled() != 0) ? 1 : 0;
    unsigned char *w3_h_send = NULL, *w3_h_recv = NULL;
    /* Keep the per-rebuild window bounds, also used to size the GTL=0 host buffers. */
    size_t w3_cap_send = 0, w3_cap_recv = 0;
    std::vector<int>                          w3_send_peers, w3_recv_peers;
    std::vector<size_t>                       w3_send_off, w3_recv_off_by_rank;
    std::vector<int>                          w3_hdr_off_by_rank;
    std::vector<struct LETSubtreeHeader>      w3_hdr_recv;
    std::vector<MPI_Request>                  w3_reqs;
    std::vector<struct let_install_dev_peer>  w3_dev_peers;
    std::vector<struct let_install_dev_block> w3_dev_blocks;
    int w3_ready_local = 0;
    auto w3_release_call_storage = [&]() {
        w3_buffers_in_use = false;
        if(w3_h_recv) {free(w3_h_recv); w3_h_recv = NULL;}
        if(w3_h_send) {free(w3_h_send); w3_h_send = NULL;}
        w3_cap_send = 0; w3_cap_recv = 0;
        std::vector<int>().swap(w3_send_peers);
        std::vector<int>().swap(w3_recv_peers);
        std::vector<size_t>().swap(w3_send_off);
        std::vector<size_t>().swap(w3_recv_off_by_rank);
        std::vector<int>().swap(w3_hdr_off_by_rank);
        std::vector<struct LETSubtreeHeader>().swap(w3_hdr_recv);
        std::vector<MPI_Request>().swap(w3_reqs);
        std::vector<struct let_install_dev_peer>().swap(w3_dev_peers);
        std::vector<struct let_install_dev_block>().swap(w3_dev_blocks);
    };
    if(gpu_w3_all && !grow_failed_local && gizmo_gpu_is_host_backend() == 0 && NTask > 1)
    {
        const size_t unit_sz_w3 = LET_WIRE_UNIT_BYTES;
        const size_t hdr_sz_w3  = sizeof(struct LETSubtreeHeader);
        auto est_chunks_w3 = [](uint64_t nb) -> size_t {
            return (nb == 0) ? 0ULL : (size_t)((nb + GIZMO_ALLTOALLV_P2P_CHUNK_BYTES - 1ULL) / GIZMO_ALLTOALLV_P2P_CHUNK_BYTES);
        };
        size_t tot_s = 0, tot_r = 0, max_ps = 0, max_pr = 0;
        long long tot_recv_hdrs = 0, tot_recv_recs = 0;
        size_t tot_req_est = 0;
        int meta_ok = 1;
        for(int r = 0; r < NTask; r++)
        {
            if(r == ThisTask) {continue;}
            if(send_units_int[r] > 0)
            {
                const uint64_t sb = (uint64_t) send_units_int[r] * (uint64_t) unit_sz_w3;
                const uint64_t sk = (send_counts_int[r] > 0) ? (uint64_t) send_counts_int[r] : 0ULL;
                if(sk == 0 || sk > sb || !gpu_let_pack_plan_active()) {meta_ok = 0; break;}
                tot_s += (size_t) sb;
                if((size_t) sb > max_ps) {max_ps = (size_t) sb;}
                tot_req_est += est_chunks_w3(sb);
            }
            if(recv_units_int[r] > 0)
            {
                const uint64_t rb = (uint64_t) recv_units_int[r] * (uint64_t) unit_sz_w3;
                const uint64_t rk = (recv_counts_int[r] > 0) ? (uint64_t) recv_counts_int[r] : 0ULL;
                if(rk == 0 || rk > rb) {meta_ok = 0; break;}
                tot_r += (size_t) rb;
                if((size_t) rb > max_pr) {max_pr = (size_t) rb;}
                tot_recv_recs += (long long) rk;
                tot_req_est += est_chunks_w3(rb);
            }
            if(send_hdr_counts[r] > 0)
            {
                if(!send_hdr_per_rank[r]) {meta_ok = 0; break;}
                tot_req_est += est_chunks_w3((uint64_t) send_hdr_counts[r] * (uint64_t) hdr_sz_w3);
            }
            if(recv_hdr_counts[r] > 0)
            {
                tot_recv_hdrs += (long long) recv_hdr_counts[r];
                tot_req_est += est_chunks_w3((uint64_t) recv_hdr_counts[r] * (uint64_t) hdr_sz_w3);
            }
        }
        if(meta_ok && tot_recv_hdrs <= (long long) INT_MAX)
        {
            const size_t W3_DIR_BUDGET = 256ULL * 1024ULL * 1024ULL;
            size_t cs = (max_ps > W3_DIR_BUDGET) ? max_ps : W3_DIR_BUDGET;
            if(tot_s < cs) {cs = tot_s;}
            size_t cr = (max_pr > W3_DIR_BUDGET) ? max_pr : W3_DIR_BUDGET;
            if(tot_r < cr) {cr = tot_r;}
            const size_t cs_alloc = (cs > 0) ? cs : 1;
            const size_t cr_alloc = (cr > 0) ? cr : 1;

            /* Exact upper bound on gpu_let_install_device_window() scratch for any window. */
            const size_t max_w_peers  = (size_t)((NTask < W3_MAX_WIN_PEERS) ? NTask : W3_MAX_WIN_PEERS);
            const size_t max_w_recs   = (tot_recv_recs > 0) ? (size_t) tot_recv_recs : 0ULL;
            const size_t max_w_hdrs   = (tot_recv_hdrs > 0) ? (size_t) tot_recv_hdrs : 0ULL;
            const size_t max_w_blocks = (max_w_recs / (size_t) LET_DECODE_BLOCK_RECORDS)
                                      + 2ULL * max_w_hdrs + max_w_peers + 1ULL;
            const size_t inst_scratch =
                  max_w_peers  * (sizeof(struct let_install_dev_peer) + sizeof(int))
                + max_w_blocks * (sizeof(struct let_install_dev_block) + 3ULL * sizeof(long long))
                + 2ULL * sizeof(long long)
                + (g_foreign_remote_id.empty() ? 0ULL : (max_w_recs * sizeof(int)));
            /* Growth retires the previous allocation in quarantine rather than freeing it in place,
             * so admission must budget the full replacement allocation whenever a buffer grows. */
            const size_t dev_need = (cs_alloc > w3_d_send_cap ? cs_alloc : 0)
                                  + (cr_alloc > w3_d_recv_cap ? cr_alloc : 0)
                                  + inst_scratch;

            if(gizmo_device_has_room(dev_need, W3_HBM_FRACTION))
            {
                int host_res_ok = 1;
                try
                {
                    w3_send_peers.reserve(max_w_peers);
                    w3_send_off.reserve(max_w_peers);
                    w3_recv_peers.reserve(max_w_peers);
                    w3_recv_off_by_rank.assign((size_t) NTask, 0);
                    w3_hdr_off_by_rank.assign((size_t) NTask, 0);
                    w3_hdr_recv.resize(max_w_hdrs > 0 ? max_w_hdrs : 1);
                    if(tot_req_est > 0) {w3_reqs.reserve(tot_req_est);}
                    w3_dev_peers.reserve(max_w_peers);
                    w3_dev_blocks.reserve(max_w_blocks);
                }
                catch(const std::bad_alloc &)
                {
                    host_res_ok = 0;
                }
                if(host_res_ok)
                {
                    w3_buffers_in_use = true;
                    if(gizmo_gpu_grow_mpi_direct(w3_d_send, w3_d_send_cap, cs_alloc, "let_w3_dev_send")
                       && gizmo_controlled_stop_local_reason() == NULL
                       && gizmo_gpu_grow_mpi_direct(w3_d_recv, w3_d_recv_cap, cr_alloc, "let_w3_dev_recv")
                       && gizmo_controlled_stop_local_reason() == NULL)
                    {
                        int h_ok = 1;
                        if(!w3_gpu_direct)
                        {
                            if(cs > 0) {w3_h_send = (unsigned char *) malloc(cs); if(!w3_h_send) {h_ok = 0;}}
                            if(h_ok && cr > 0) {w3_h_recv = (unsigned char *) malloc(cr); if(!w3_h_recv) {h_ok = 0;}}
                        }
                        if(h_ok)
                        {
                            w3_cap_send = cs;
                            w3_cap_recv = cr;
                            w3_ready_local = 1;
                        }
                    }
                }
            }
            if(!w3_ready_local) {w3_release_call_storage();}
        }
    }
    int grow_chk_local[2] = {grow_failed_local, (gpu_w3_all && !w3_ready_local) ? 1 : 0};
    int grow_chk_all[2]   = {0, 0};
    MPI_Allreduce(grow_chk_local, grow_chk_all, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    int grow_failed_any = grow_chk_all[0];
    if(grow_failed_any)
    {
        w3_release_call_storage();
        myfree(recv_hdr_counts); myfree(send_hdr_counts);
        myfree(recv_units_int);  myfree(send_units_int);
        myfree(recv_counts_int); myfree(send_counts_int);
        return LET_FOREIGN_STORAGE_SHORT;
    }
    const int use_w3_windowed = (gpu_w3_all && grow_chk_all[1] == 0) ? 1 : 0;
    if(!use_w3_windowed)
    {
        w3_release_call_storage();
        if(gpu_w3_all)
        {
            /* Rare fallback: Wave 3 device pre-allocation declined on some rank after Pass 1.
             * Materialize host send buffers from the live GPU plan so host exchange proceeds cleanly. */
            int mat_fail_local = 0;
            if(gpu_let_pack_plan_active())
            {
                int need_mat = 0;
                for(int r = 0; r < NTask; r++) {
                    if(send_count_per_rank[r] > 0 && !send_buf_per_rank[r]) {need_mat = 1; break;}
                }
                if(need_mat) {
                    if(gpu_let_pack_materialize_host_from_plan(send_buf_per_rank, send_kinds_per_rank,
                                                               send_payload_bytes_per_rank, send_count_per_rank, NULL) != 1) {
                        mat_fail_local = 1;
                    }
                }
                gpu_let_pack_release_plan();
            }
            int mat_fail_any = 0;
            MPI_Allreduce(&mat_fail_local, &mat_fail_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
            if(mat_fail_any)
            {
                myfree(recv_hdr_counts); myfree(send_hdr_counts);
                myfree(recv_units_int);  myfree(send_units_int);
                myfree(recv_counts_int); myfree(send_counts_int);
                return LET_ARENA_SHORT;
            }
        }
    }

    /* Where a sender's nodes land is a prefix sum over the receive counts, so each sender's slots
     * follow from the counts alone rather than from how many senders have been installed already.
     * Senders can therefore arrive in any order -- including the round order below -- and every
     * foreign node still occupies the same slot, which keeps the walk order, and so the order the
     * gravity sum is accumulated in, exactly as it is without rounds. */
    int *slot_prefix = (int *) mymalloc("LET_slot_prefix", NTask * sizeof(int));
    {
        int acc = Numforeignnodes;
        for(int r = 0; r < NTask; r++) { slot_prefix[r] = acc; acc += recv_counts_int[r]; }
        g_patch_slot_ranges.clear();
        try
        {
            g_foreign_slot_prefix.resize((size_t) NTask + 1);
            for(int r = 0; r < NTask; r++) { g_foreign_slot_prefix[(size_t) r] = slot_prefix[r]; }
            g_foreign_slot_prefix[(size_t) NTask] = acc;
            const int n_rid = (AllocatedForeignNodes > 0) ? AllocatedForeignNodes : 0;
            g_foreign_remote_id.resize((size_t) n_rid);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_rid))
#endif
            for(int q = 0; q < n_rid; q++) {g_foreign_remote_id[(size_t) q] = INT_MIN;}
        }
        catch(const std::bad_alloc &)
        {
            /* Patch provenance is purely an optimization; clear it cleanly so MPI continues
             * and any later shortfall falls back to a full tree rebuild. */
            g_foreign_slot_prefix.clear();
            g_foreign_remote_id.clear();
        }
    }

    /* The flattened buffers live in the Base arena, a fixed reservation this exchange cannot grow,
     * so on a large run the whole exchange does not fit at once and has to go out in rounds.
     *
     * Rounds are groups of consecutive steps of the exchange pattern already used elsewhere in the
     * code (pm_periodic, pm_nonperiodic): at step g a rank trades with the rank whose index differs
     * from its own in exactly the bits of g.  Two properties make that the right pattern here.  It
     * is SYMMETRIC -- at each step a rank sends to and receives from the SAME partner -- so a round's
     * receive volume is as predictable to a rank as its send volume, from counts it already has; a
     * rank can therefore size a round against BOTH sides before anything is exchanged.  And it pairs
     * every two ranks exactly once, so walking every step ships everything.
     *
     * A round covers a range of steps that is the SAME on every rank.  How many steps fit differs
     * per rank and differs with position in the walk, so the count is reduced to the smallest any
     * rank can take, each round, and every rank then takes that many.  Partners with nothing to
     * trade contribute zero counts and no copy, but must NOT be stepped over: skipping a step on one
     * rank and not on another would leave the two disagreeing about which partners a round covers.
     *
     * With room the whole walk is one round, which is one exchange over every partner -- what this
     * did before rounds existed.  Under pressure the rounds shorten, in the limit to a single pair,
     * whose cost is one partner's traffic no matter how large the run's total. */
    const size_t unit_sz = LET_WIRE_UNIT_BYTES;   /* the encoded streams travel in whole units */
    const size_t hdr_sz  = sizeof(struct LETSubtreeHeader);

    int pattern_bits = 0;
    while((1 << pattern_bits) < NTask) pattern_bits++;
    const int n_steps = (1 << pattern_bits);   /* steps 1..n_steps-1 cover every pair once */

    if(use_w3_windowed)
    {
        /* =====================================================================
         * Wave 3: Windowed GPU-Direct MPI Exchange + Zero-H2D Device Install
         *
         * Each XOR window [w_s0, w_s1) fits strictly inside pre-allocated
         * (w3_d_send, w3_d_recv) with zero mid-loop HBM growth:
         *   1. gpu_let_pack_encode_window_device() encodes all send peers'
         *      contiguous [kinds | payload | zero-pad] streams directly into
         *      w3_d_send in one kernel launch (ZERO D2H when GTL=1).
         *   2. GPU-direct MPI_Irecv/MPI_Isend (GTL=1) or pinned-staged MPI
         *      (GTL=0) exchanges streams into w3_d_recv + tiny host headers.
         *   3. let_unpack_and_install_peers_device() validates, plans, decodes,
         *      relinks, and installs directly from w3_d_recv into Nodes[],
         *      Extnodes[], ForeignLeaf*, g_foreign_remote_id, and SoA mirror
         *      with ZERO H2D copy and ZERO host touch of received wire bytes.
         * ===================================================================== */
        let_exchange_status_t w3_status = LET_OK;
        int w3_rounds = 0;
        long long w3_largest_round = 0, w3_largest_pair = 0;
        for(int s = 1; s < n_steps; s++)
        {
            const int peer = ThisTask ^ s;
            if(peer >= NTask || peer == ThisTask) {continue;}
            const long long b = (long long)(send_units_int[peer] + recv_units_int[peer]) * (long long) unit_sz
                              + (long long)(send_hdr_counts[peer] + recv_hdr_counts[peer]) * (long long) hdr_sz;
            if(b > w3_largest_pair) {w3_largest_pair = b;}
        }

        /* All w3_* host vectors were pre-allocated/reserved before the grow_chk collective
         * so zero heap allocations or std::bad_alloc exceptions can occur inside the window loop. */
        int w3_all_gpu_installed = 1;
        long long w3_verified_total = 0;

        auto post_chunked_w3 = [&](int is_send, const void *sptr, void *rptr, uint64_t nbytes, int peer, int tag) {
            uint64_t off = 0;
            while(off < nbytes)
            {
                const uint64_t rem = nbytes - off;
                const int chunk = (rem > GIZMO_ALLTOALLV_P2P_CHUNK_BYTES) ? (int) GIZMO_ALLTOALLV_P2P_CHUNK_BYTES : (int) rem;
                MPI_Request req = MPI_REQUEST_NULL;
                const int rc = is_send
                    ? MPI_Isend((const unsigned char *) sptr + off, chunk, MPI_BYTE, peer, tag, MPI_COMM_WORLD, &req)
                    : MPI_Irecv((unsigned char *) rptr + off, chunk, MPI_BYTE, peer, tag, MPI_COMM_WORLD, &req);
                if(rc != MPI_SUCCESS)
                    gizmo_fatal_fast_exit(rc, is_send ? "let_exchange_nodes(W3): MPI_Isend failed" : "let_exchange_nodes(W3): MPI_Irecv failed");
                w3_reqs.push_back(req);
                off += (uint64_t) chunk;
            }
        };

        int w_step = 1;
        while(w_step < n_steps)
        {
            int steps_here = 0;
            size_t acc_s = 0, acc_r = 0;
            long long acc_rh = 0;
            for(int s = w_step; s < n_steps && steps_here < W3_MAX_WIN_PEERS; s++)
            {
                const int peer = ThisTask ^ s;
                const size_t sb = (peer < NTask && peer != ThisTask) ? ((size_t) send_units_int[peer] * unit_sz) : 0;
                const size_t rb = (peer < NTask && peer != ThisTask) ? ((size_t) recv_units_int[peer] * unit_sz) : 0;
                const long long rh = (peer < NTask && peer != ThisTask) ? (long long) recv_hdr_counts[peer] : 0;
                if(steps_here > 0 && (acc_s + sb > w3_cap_send || acc_r + rb > w3_cap_recv || acc_rh + rh > (long long) INT_MAX))
                {
                    break;
                }
                acc_s += sb;
                acc_r += rb;
                acc_rh += rh;
                steps_here++;
            }
            if(steps_here < 1) {steps_here = 1;}
            int steps_win = 0;
            MPI_Allreduce(&steps_here, &steps_win, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
            if(steps_win < 1) {steps_win = 1;}
            if(w_step + steps_win > n_steps) {steps_win = n_steps - w_step;}

            const int s0 = w_step;
            const int s1 = w_step + steps_win;
            w_step = s1;
            w3_rounds++;

            w3_send_peers.clear();
            w3_send_off.clear();
            w3_recv_peers.clear();
            w3_reqs.clear();

            size_t win_send_bytes = 0, win_recv_bytes = 0;
            int win_recv_hdrs = 0;
            for(int s = s0; s < s1; s++)
            {
                const int peer = ThisTask ^ s;
                if(peer >= NTask || peer == ThisTask) {continue;}
                if(send_units_int[peer] > 0)
                {
                    w3_send_peers.push_back(peer);
                    w3_send_off.push_back(win_send_bytes);
                    win_send_bytes += (size_t) send_units_int[peer] * unit_sz;
                }
                if(recv_units_int[peer] > 0 || recv_hdr_counts[peer] > 0 || recv_counts_int[peer] != 0)
                {
                    w3_recv_peers.push_back(peer);
                    w3_recv_off_by_rank[(size_t) peer] = win_recv_bytes;
                    w3_hdr_off_by_rank[(size_t) peer]  = win_recv_hdrs;
                    win_recv_bytes += (size_t) recv_units_int[peer] * unit_sz;
                    win_recv_hdrs  += recv_hdr_counts[peer];
                }
            }
            const long long win_tot = (long long)(win_send_bytes + win_recv_bytes) + (long long) win_recv_hdrs * (long long) hdr_sz;
            if(win_tot > w3_largest_round) {w3_largest_round = win_tot;}

            /* 1. Encode all send peers for this window directly into DeviceSpace w3_d_send. */
            if(!w3_send_peers.empty() && w3_status == LET_OK)
            {
                if(!gpu_let_pack_encode_window_device(w3_send_peers.data(), w3_send_off.data(),
                                                      (int) w3_send_peers.size(), (unsigned char *)w3_d_send, w3_cap_send))
                {
                    gizmo_request_controlled_stop(90001094, "LET Wave 3: gpu_let_pack_encode_window_device failed",
                                                  __FILE__, __LINE__, __FUNCTION__);
                    w3_status = LET_UNPACK_INTERNAL;
                }
            }
            if(!w3_gpu_direct && win_send_bytes > 0 && w3_status == LET_OK)
            {
                if(!gizmo_gpu_copy_from_device_staged(w3_h_send, w3_d_send, win_send_bytes))
                {
                    w3_status = LET_UNPACK_INTERNAL;
                }
            }

            /* Collective pre-post barrier: if ANY rank failed Pass-2 encode or GTL=0 staging
             * for this window, ALL ranks abort cleanly before posting MPI_Isend/MPI_Irecv so
             * stale or partial window bytes are NEVER transmitted to peers. */
            {
                int w3_prep_ok_local = (w3_status == LET_OK) ? 1 : 0;
                int w3_prep_ok_all   = 0;
                MPI_Allreduce(&w3_prep_ok_local, &w3_prep_ok_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
                if(!w3_prep_ok_all)
                {
                    if(w3_status == LET_OK) {w3_status = LET_UNPACK_INTERNAL;}
                    break;
                }
            }

            /* 2. Post window MPI_Irecv + MPI_Isend (GPU-direct when GTL=1, host-staged when GTL=0). */
            unsigned char *mpi_recv_base = w3_gpu_direct ? (unsigned char *)w3_d_recv : w3_h_recv;
            const unsigned char *mpi_send_base = w3_gpu_direct ? (unsigned char *)w3_d_send : w3_h_send;
            for(size_t i = 0; i < w3_recv_peers.size(); i++)
            {
                const int peer = w3_recv_peers[i];
                if(recv_units_int[peer] > 0)
                {
                    const uint64_t rb = (uint64_t) recv_units_int[peer] * (uint64_t) unit_sz;
                    post_chunked_w3(0, NULL, mpi_recv_base + w3_recv_off_by_rank[(size_t) peer], rb, peer, TAG_LET_PAY);
                }
                if(recv_hdr_counts[peer] > 0)
                {
                    const uint64_t hb = (uint64_t) recv_hdr_counts[peer] * (uint64_t) hdr_sz;
                    post_chunked_w3(0, NULL, w3_hdr_recv.data() + w3_hdr_off_by_rank[(size_t) peer], hb, peer, TAG_LET_HDR);
                }
            }
            for(size_t i = 0; i < w3_send_peers.size(); i++)
            {
                const int peer = w3_send_peers[i];
                const uint64_t sb = (uint64_t) send_units_int[peer] * (uint64_t) unit_sz;
                post_chunked_w3(1, mpi_send_base + w3_send_off[i], NULL, sb, peer, TAG_LET_PAY);
            }
            for(int s = s0; s < s1; s++)
            {
                const int peer = ThisTask ^ s;
                if(peer >= NTask || peer == ThisTask) {continue;}
                if(send_hdr_counts[peer] > 0)
                {
                    const uint64_t hb = (uint64_t) send_hdr_counts[peer] * (uint64_t) hdr_sz;
                    post_chunked_w3(1, send_hdr_per_rank[peer], NULL, hb, peer, TAG_LET_HDR);
                }
            }
            if(!w3_reqs.empty())
            {
                const int rc = MPI_Waitall((int) w3_reqs.size(), w3_reqs.data(), MPI_STATUSES_IGNORE);
                if(rc != MPI_SUCCESS)
                    gizmo_fatal_fast_exit(rc, "let_exchange_nodes(W3): MPI_Waitall failed");
                w3_reqs.clear();
            }
            force_exchange_pseudodata_progress();

            if(!w3_gpu_direct && win_recv_bytes > 0 && w3_status == LET_OK)
            {
                if(!gizmo_gpu_copy_to_device_staged(w3_d_recv, w3_h_recv, win_recv_bytes))
                {
                    w3_status = LET_UNPACK_INTERNAL;
                }
            }

            /* 3. Zero-H2D device wire plan + decode + install directly from w3_d_recv. */
            if(w3_status == LET_OK && !w3_recv_peers.empty())
            {
                int win_gpu_inst = 0;
                long long win_ver_nodes = 0;
                let_exchange_status_t st = let_unpack_and_install_peers_device(
                    (const unsigned char *)w3_d_recv, win_recv_bytes,
                    recv_counts_int, recv_units_int, w3_recv_off_by_rank.data(),
                    w3_hdr_recv.data(), recv_hdr_counts, w3_hdr_off_by_rank.data(), win_recv_hdrs,
                    slot_prefix, w3_recv_peers.data(), (int) w3_recv_peers.size(),
                    w3_dev_peers, w3_dev_blocks,
                    &win_gpu_inst, &win_ver_nodes);
                if(st != LET_OK) {w3_status = st;}
                if(!win_gpu_inst && win_recv_bytes > 0) {w3_all_gpu_installed = 0;}
                w3_verified_total += win_ver_nodes;
            }
            force_exchange_pseudodata_progress();
        }

        w3_release_call_storage();
        if(w3_used_out)           {*w3_used_out = (w3_status == LET_OK && w3_all_gpu_installed) ? 1 : 0;}
        if(w3_mode_out)           {*w3_mode_out = w3_gpu_direct ? 1 : 2;}
        if(w3_win_count_out)      {*w3_win_count_out = w3_rounds;}
        if(w3_verified_nodes_out) {*w3_verified_nodes_out = w3_verified_total;}

        if(PRINT_STATUS_THIS_STEP || w3_rounds > 1)
        {
            long long local[3]  = {w3_largest_round, w3_largest_pair, (long long) FreeBytes};
            long long global[3] = {0, 0, 0};
            long long leaves_local[4] = {g_let_leaves_plain, g_let_leaves_rt, g_let_leaves_compact, g_let_leaves_full}, leaves[4] = {0, 0, 0, 0};
            MPI_Reduce(local, global, 2, MPI_LONG_LONG, MPI_MAX, 0, MPI_COMM_WORLD);
            MPI_Reduce(&local[2], &global[2], 1, MPI_LONG_LONG, MPI_MIN, 0, MPI_COMM_WORLD);
            MPI_Reduce(leaves_local, leaves, 4, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
            if(ThisTask == 0)
            {
                static int last_w3_rounds = -1;
                static long long last_w3_largest = 0;
                if(w3_rounds != last_w3_rounds || global[0] > last_w3_largest + last_w3_largest / 4)
                {
                    last_w3_rounds  = w3_rounds;
                    last_w3_largest = global[0];
                    printf("LET exchange (GPU Wave3 %s): %d window(s) over %d step(s); largest window %g MB, "
                           "largest single pair %g MB, arena free %g MB; single-particle leaves plain %lld, "
                           "rt %lld, compact %lld, full %lld\n",
                           w3_gpu_direct ? "GPU-direct" : "staged-GTL0",
                           w3_rounds, n_steps - 1,
                           (double) global[0] / (1024.0 * 1024.0),
                           (double) global[1] / (1024.0 * 1024.0),
                           (double) global[2] / (1024.0 * 1024.0),
                           leaves[0], leaves[1], leaves[2], leaves[3]);
                    fflush(stdout);
                }
            }
        }

        myfree(slot_prefix);
        myfree(recv_hdr_counts);
        myfree(send_hdr_counts);
        myfree(recv_units_int);
        myfree(send_units_int);
        myfree(recv_counts_int);
        myfree(send_counts_int);
        return w3_status;
    }

    /* Spend at most half of what is free on one round, so the round buffers cannot crowd out the
     * scratch the install path still needs while they are held -- and no more units than an int offset
     * can count in either direction. */
    long long round_budget = (long long) FreeBytes / 2;
    if(round_budget > (long long) INT_MAX * (long long) unit_sz) round_budget = (long long) INT_MAX * (long long) unit_sz;
    if(round_budget < 1) round_budget = 1;

    /* Bytes this rank allocates for one step: full 4-buffer fallback vs 2-buffer direct P2P
     * (direct P2P sends directly from per-rank buffers without flat_send or flat_hdr_send). */
    auto step_bytes_fb = [&](int step) -> long long {
        int peer = ThisTask ^ step;
        if(peer >= NTask || peer == ThisTask) return 0;
        return (long long) send_units_int[peer] * (long long) unit_sz
             + (long long) recv_units_int[peer] * (long long) unit_sz
             + (long long) send_hdr_counts[peer] * (long long) hdr_sz
             + (long long) recv_hdr_counts[peer] * (long long) hdr_sz;
    };
    auto step_bytes_p2p = [&](int step) -> long long {
        int peer = ThisTask ^ step;
        if(peer >= NTask || peer == ThisTask) return 0;
        return (long long) recv_units_int[peer] * (long long) unit_sz
             + (long long) recv_hdr_counts[peer] * (long long) hdr_sz;
    };

    /* Pre-check direct-P2P metadata eligibility once across all peers so round sizing uses
     * the true 2-buffer P2P footprint instead of spuriously splitting into 2 rounds on the
     * 4-buffer fallback estimate (with automatic unposted-round fallback retry if a round
     * ever drops out of P2P due to MPI_Request reserve failure). */
    int p2p_meta_ok_local = 1;
    for(int s = 1; s < n_steps && p2p_meta_ok_local; s++)
    {
        const int peer = ThisTask ^ s;
        if(peer >= NTask || peer == ThisTask) continue;
        if(recv_units_int[peer] > 0)
        {
            const uint64_t rstream = (uint64_t) recv_units_int[peer] * (uint64_t) unit_sz;
            const uint64_t rk = (recv_counts_int[peer] > 0) ? (uint64_t) recv_counts_int[peer] : 0ULL;
            if(rk == 0 || rk > rstream) {p2p_meta_ok_local = 0; break;}
        }
        if(send_units_int[peer] > 0)
        {
            const uint64_t sstream = (uint64_t) send_units_int[peer] * (uint64_t) unit_sz;
            const uint64_t sk = (send_count_per_rank[peer] > 0) ? (uint64_t) send_count_per_rank[peer] : 0ULL;
            if(sk == 0 || sk > sstream || !send_buf_per_rank[peer]) {p2p_meta_ok_local = 0; break;}
            if(send_kinds_per_rank && send_kinds_per_rank[peer])
            {
                if(!send_payload_bytes_per_rank || send_payload_bytes_per_rank[peer] != (size_t)(sstream - sk))
                    {p2p_meta_ok_local = 0; break;}
            }
        }
        if(send_hdr_counts[peer] > 0 && !send_hdr_per_rank[peer]) {p2p_meta_ok_local = 0; break;}
    }
    int p2p_meta_ok_all = 0;
    MPI_Allreduce(&p2p_meta_ok_local, &p2p_meta_ok_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    int force_fb_sizing = p2p_meta_ok_all ? 0 : 1;

    /* The heaviest single pair, over the WHOLE walk rather than however far the rounds got.  It is
     * the floor on how short a round can be made, so it is what says whether pairing can still keep
     * this inside the arena -- and it is wanted most precisely in the run that stops early, which is
     * exactly the run that would not have scanned every step. */
    long long largest_pair_bytes = 0;
    for(int s = 1; s < n_steps; s++)
    {
        long long b = p2p_meta_ok_all ? step_bytes_p2p(s) : step_bytes_fb(s);
        if(b > largest_pair_bytes) largest_pair_bytes = b;
    }

    /* Allocate offsets for both exchanges (in stream units for the encoded streams and in headers
     * for the headers, NOT bytes), then flat_send / flat_recv for both data streams. All
     * temporaries are freed in strict reverse order at the end of this function.
     *
     * Element units (instead of MPI_BYTE) are required for scaling: MPI_Alltoallv's count/displ
     * arguments are int*, so byte-based counts overflow once a round's payload exceeds 2.1 GB
     * (fire_m11i at 12.4M particles on 2 ranks already passed that).  Counting in LET_WIRE_UNIT_BYTES
     * units moves the limit to ~137 GB per round and direction, and the round budget above keeps
     * every round inside it. */
    int *send_offsets     = (int *) mymalloc("LET_send_offsets",     NTask * sizeof(int));
    int *recv_offsets     = (int *) mymalloc("LET_recv_offsets",     NTask * sizeof(int));
    int *send_hdr_offsets = (int *) mymalloc("LET_send_hdr_offsets", NTask * sizeof(int));
    int *recv_hdr_offsets = (int *) mymalloc("LET_recv_hdr_offsets", NTask * sizeof(int));
    int *round_send_units     = (int *) mymalloc("LET_round_send_units",     NTask * sizeof(int));
    int *round_recv_units     = (int *) mymalloc("LET_round_recv_units",     NTask * sizeof(int));
    int *round_send_hdr_counts = (int *) mymalloc("LET_round_send_hdr_counts", NTask * sizeof(int));
    int *round_recv_hdr_counts = (int *) mymalloc("LET_round_recv_hdr_counts", NTask * sizeof(int));
    int *round_recv_records    = (int *) mymalloc("LET_round_recv_records",    NTask * sizeof(int));

    let_exchange_status_t unpack_status = LET_OK;
    int step = 1;   /* next step of the exchange pattern; the same on every rank */
    int rounds_done = 0;
    long long largest_round_bytes = 0;

    while(step < n_steps)
    {
        /* How many further steps THIS rank could take within its budget and int offset limits.
         * At least one, always: a step that does not fit on its own is reported by the check
         * below rather than skipped, and the walk has to keep moving or it would never finish. */
        const int p2p_sizing = (!force_fb_sizing) ? 1 : 0;
        int steps_here = 0;
        long long acc = 0, acc_su = 0, acc_ru = 0, acc_sh = 0, acc_rh = 0;
        for(int s = step; s < n_steps; s++)
        {
            const int peer = ThisTask ^ s;
            const long long add = p2p_sizing ? step_bytes_p2p(s) : step_bytes_fb(s);
            const long long su = (peer < NTask && peer != ThisTask) ? (long long) send_units_int[peer] : 0;
            const long long ru = (peer < NTask && peer != ThisTask) ? (long long) recv_units_int[peer] : 0;
            const long long sh = (peer < NTask && peer != ThisTask) ? (long long) send_hdr_counts[peer] : 0;
            const long long rh = (peer < NTask && peer != ThisTask) ? (long long) recv_hdr_counts[peer] : 0;
            if(steps_here > 0
               && (acc + add > round_budget
                   || acc_su + su > (long long) INT_MAX || acc_ru + ru > (long long) INT_MAX
                   || acc_sh + sh > (long long) INT_MAX || acc_rh + rh > (long long) INT_MAX))
                break;
            acc += add;
            acc_su += su; acc_ru += ru; acc_sh += sh; acc_rh += rh;
            steps_here++;
        }
        if(steps_here < 1) steps_here = 1;

        /* Every rank has to cover the same steps this round, so the round is as short as the
         * shortest any rank can manage.  Reducing it costs one small collective that replaces the
         * two count exchanges a round needed when the receive side was not predictable. */
        int steps_this_round = 0;
        MPI_Allreduce(&steps_here, &steps_this_round, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if(steps_this_round < 1) steps_this_round = 1;
        if(step + steps_this_round > n_steps) steps_this_round = n_steps - step;

        for(int r = 0; r < NTask; r++)
        {
            round_send_units[r]     = 0; round_recv_units[r]     = 0; round_recv_records[r] = 0;
            round_send_hdr_counts[r] = 0; round_recv_hdr_counts[r] = 0;
        }
        /* Both directions of a step are the same partner, so this rank already knows what it will
         * receive as well as what it will send -- no exchange is needed to find out.  A step whose
         * partner does not exist, or has nothing to trade, simply contributes nothing. */
        const int round_s0 = step;
        const int round_s1 = step + steps_this_round;
        for(int s = round_s0; s < round_s1; s++)
        {
            int peer = ThisTask ^ s;
            if(peer >= NTask || peer == ThisTask) continue;
            round_send_units[peer]     = send_units_int[peer];
            round_send_hdr_counts[peer] = send_hdr_counts[peer];
            round_recv_units[peer]     = recv_units_int[peer];
            round_recv_records[peer]    = recv_counts_int[peer];
            round_recv_hdr_counts[peer] = recv_hdr_counts[peer];
        }

        int s_off = 0, r_off = 0, hs_off = 0, hr_off = 0;
        for(int r = 0; r < NTask; r++)
        {
            send_offsets[r]     = s_off;
            recv_offsets[r]     = r_off;
            send_hdr_offsets[r] = hs_off;
            recv_hdr_offsets[r] = hr_off;
            s_off  += round_send_units[r];
            r_off  += round_recv_units[r];
            hs_off += round_send_hdr_counts[r];
            hr_off += round_recv_hdr_counts[r];
        }

        /* Prefer zero-flat_send / zero-flat_hdr_send direct P2P exchange (three tags:
         * TAG_LET_KINDS + TAG_LET_PAY + TAG_LET_HDR) directly from per-rank send buffers into
         * flat_recv and flat_hdr_recv with one MPI_Waitall per window, avoiding both flat_send
         * buffers, O(total_send) memcpy, and a separate blocking header Alltoallv. */
        auto chunk_reqs = [](uint64_t nbytes) -> uint64_t {
            return (nbytes == 0) ? 0ULL : ((nbytes + GIZMO_ALLTOALLV_P2P_CHUNK_BYTES - 1ULL) / GIZMO_ALLTOALLV_P2P_CHUNK_BYTES);
        };
        int p2p_ok_local = p2p_meta_ok_all ? 1 : 0;
        uint64_t req_count = 0;
        for(int s = round_s0; s < round_s1 && p2p_ok_local; s++)
        {
            const int peer = ThisTask ^ s;
            if(peer >= NTask || peer == ThisTask) continue;
            if(round_recv_units[peer] > 0)
            {
                const uint64_t rstream = (uint64_t) round_recv_units[peer] * (uint64_t) unit_sz;
                const uint64_t rk = (round_recv_records[peer] > 0) ? (uint64_t) round_recv_records[peer] : 0ULL;
                if(rk == 0 || rk > rstream) {p2p_ok_local = 0; break;}
                const uint64_t add = chunk_reqs(rk) + chunk_reqs(rstream - rk);
                if(req_count > (uint64_t) INT_MAX - add) {p2p_ok_local = 0; break;}
                req_count += add;
            }
            if(round_recv_hdr_counts[peer] > 0)
            {
                const uint64_t rhb = (uint64_t) round_recv_hdr_counts[peer] * (uint64_t) hdr_sz;
                const uint64_t add = chunk_reqs(rhb);
                if(req_count > (uint64_t) INT_MAX - add) {p2p_ok_local = 0; break;}
                req_count += add;
            }
            if(round_send_units[peer] > 0)
            {
                const uint64_t sstream = (uint64_t) round_send_units[peer] * (uint64_t) unit_sz;
                const uint64_t sk = (send_count_per_rank[peer] > 0) ? (uint64_t) send_count_per_rank[peer] : 0ULL;
                if(sk == 0 || sk > sstream || !send_buf_per_rank[peer]) {p2p_ok_local = 0; break;}
                if(send_kinds_per_rank && send_kinds_per_rank[peer])
                {
                    if(!send_payload_bytes_per_rank || send_payload_bytes_per_rank[peer] != (size_t)(sstream - sk))
                        {p2p_ok_local = 0; break;}
                }
                const uint64_t add = chunk_reqs(sk) + chunk_reqs(sstream - sk);
                if(req_count > (uint64_t) INT_MAX - add) {p2p_ok_local = 0; break;}
                req_count += add;
            }
            if(round_send_hdr_counts[peer] > 0)
            {
                if(!send_hdr_per_rank[peer]) {p2p_ok_local = 0; break;}
                const uint64_t shb = (uint64_t) round_send_hdr_counts[peer] * (uint64_t) hdr_sz;
                const uint64_t add = chunk_reqs(shb);
                if(req_count > (uint64_t) INT_MAX - add) {p2p_ok_local = 0; break;}
                req_count += add;
            }
        }
        const int n_steps_win = round_s1 - round_s0;
        const int win_step = (n_steps_win >= 16) ? IMIN(64, IMAX(16, n_steps_win / 8)) : (n_steps_win > 0 ? n_steps_win : 1);
        const int n_win = (n_steps_win + win_step - 1) / win_step;
        std::vector<MPI_Request> win_reqs[2];
        std::vector<int> win_peers[2];
        if(p2p_ok_local && n_win > 0)
        {
            /* Pre-reserve both double-buffered window vectors BEFORE the p2p_ok_all
             * collective so posting MPI_Irecv/MPI_Isend cannot throw std::bad_alloc. */
            const size_t per_win_req_cap = (size_t) req_count;
            try {
                if(per_win_req_cap > 0) {
                    win_reqs[0].reserve(per_win_req_cap);
                    win_reqs[1].reserve(per_win_req_cap);
                }
                win_peers[0].reserve((size_t) win_step);
                win_peers[1].reserve((size_t) win_step);
            } catch(const std::bad_alloc &) {p2p_ok_local = 0;}
        }
        /* Fuse P2P admission and arena-fit checks into a single MPI_MAX collective per round:
         * direct P2P omits flat_send + flat_hdr_send (2 blocks), while fallback takes all 4 blocks. */
        const long long base_round_bytes = (long long) gizmo_mymalloc_rounded_size((size_t) r_off  * unit_sz + 1)
                                         + (long long) gizmo_mymalloc_rounded_size((size_t) hr_off * hdr_sz + 1);
        const long long fb_round_bytes   = base_round_bytes
                                         + (long long) gizmo_mymalloc_rounded_size((size_t) s_off  * unit_sz + 1)
                                         + (long long) gizmo_mymalloc_rounded_size((size_t) hs_off * hdr_sz + 1);
        const int short_p2p_local = gizmo_alloc_fits_this_rank((size_t) base_round_bytes, 2) ? 0 : 1;
        const int short_fb_local  = gizmo_alloc_fits_this_rank((size_t) fb_round_bytes,   4) ? 0 : 1;
        int rd_chk_local[3] = { p2p_ok_local ? 0 : 1, short_p2p_local, short_fb_local };
        int rd_chk_all[3]   = { 0, 0, 0 };
        MPI_Allreduce(rd_chk_local, rd_chk_all, 3, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        const int p2p_ok_all = (rd_chk_all[0] == 0) ? 1 : 0;
        if(!p2p_ok_all) {
            std::vector<MPI_Request>().swap(win_reqs[0]);
            std::vector<MPI_Request>().swap(win_reqs[1]);
            std::vector<int>().swap(win_peers[0]);
            std::vector<int>().swap(win_peers[1]);
        }

        /* If a round sized under 2-buffer P2P had to fall back to 4-buffer Alltoallv and
         * exceeded arena room on any rank, nothing is posted yet: switch collectively to
         * 4-buffer sizing and retry the same step window cleanly. */
        if(!p2p_ok_all && rd_chk_all[2] != 0 && p2p_sizing && steps_this_round > 1)
        {
            force_fb_sizing = 1;
            continue;
        }
        step = round_s1;

        const int n_arena_blocks = p2p_ok_all ? 2 : 4;
        const long long round_bytes = p2p_ok_all ? base_round_bytes : fb_round_bytes;
        const long long arena_room  = (long long) FreeBytes;
        rounds_done++;
        if(round_bytes > largest_round_bytes) largest_round_bytes = round_bytes;
        const int short_local = p2p_ok_all ? short_p2p_local : short_fb_local;
        const int short_any   = p2p_ok_all ? rd_chk_all[1] : rd_chk_all[2];
        if(short_any)
        {
            if(short_local)
            {
                if(round_bytes > arena_room)
                {
                    printf("LET exchange: rank %d needs %g MB for one round of transport buffers but has "
                           "%g MB of arena left. Raise Working_Mem_Pool_Per_Task_in_MB, or spread the run "
                           "over more ranks. Stopping.\n",
                           ThisTask, (double) round_bytes / (1024.0 * 1024.0),
                           (double) arena_room / (1024.0 * 1024.0));
                }
                else
                {
                    printf("LET exchange: rank %d cannot take the %d transport buffers for one round: the "
                           "arena has %g MB free, so this is not a shortage of memory but of its table of "
                           "live blocks. Something above is holding an unusual number of allocations. "
                           "Stopping.\n",
                           ThisTask, n_arena_blocks, (double) arena_room / (1024.0 * 1024.0));
                }
                fflush(stdout);
            }
            unpack_status = LET_ARENA_SHORT;
            break;
        }

        if(p2p_ok_all)
        {
            unsigned char *flat_recv = (unsigned char *) mymalloc("LET_flat_recv", (size_t) r_off * unit_sz + 1);
            struct LETSubtreeHeader *flat_hdr_recv = (struct LETSubtreeHeader *) mymalloc("LET_flat_hdr_recv",
                (size_t) hr_off * hdr_sz + 1);

            /* On the windowed P2P path, lay out recv_offsets and recv_hdr_offsets in XOR
             * step order (s = round_s0 .. round_s1 - 1) so every window w occupies ONE
             * contiguous byte slice of flat_recv completely disjoint from window w+1's
             * in-flight MPI_Irecv destinations, and GPU install uploads each byte once. */
            int p2p_r_off = 0, p2p_hr_off = 0;
            for(int s = round_s0; s < round_s1; s++)
            {
                const int peer = ThisTask ^ s;
                if(peer >= NTask || peer == ThisTask) continue;
                recv_offsets[peer]     = p2p_r_off;
                recv_hdr_offsets[peer] = p2p_hr_off;
                p2p_r_off  += round_recv_units[peer];
                p2p_hr_off += round_recv_hdr_counts[peer];
            }

            /* Windowed double-buffered XOR direct-P2P exchange: up to 2 windows are live
             * concurrently (<= 128 peers -> <= 768 unchunked requests/rank, plus any extra
             * chunked requests for payloads > GIZMO_ALLTOALLV_P2P_CHUNK_BYTES, down from
             * ~6,138 at 1024 ranks), overlapping host/GPU decode of window w with NIC
             * transfers of window w+1 into disjoint XOR-ordered slices of flat_recv. */
            auto post_chunked_vec = [&](std::vector<MPI_Request> &reqs, int is_send, const void *sptr, void *rptr, uint64_t nbytes, int peer, int tag) {
                uint64_t off = 0;
                while(off < nbytes)
                {
                    const uint64_t rem = nbytes - off;
                    const int chunk = (rem > GIZMO_ALLTOALLV_P2P_CHUNK_BYTES) ? (int) GIZMO_ALLTOALLV_P2P_CHUNK_BYTES : (int) rem;
                    MPI_Request req = MPI_REQUEST_NULL;
                    int rc = MPI_SUCCESS;
                    if(is_send)
                        rc = MPI_Isend((const unsigned char *) sptr + off, chunk, MPI_BYTE, peer, tag, MPI_COMM_WORLD, &req);
                    else
                        rc = MPI_Irecv((unsigned char *) rptr + off, chunk, MPI_BYTE, peer, tag, MPI_COMM_WORLD, &req);
                    if(rc != MPI_SUCCESS)
                        gizmo_fatal_fast_exit(rc, is_send ? "let_exchange_nodes: MPI_Isend failed" : "let_exchange_nodes: MPI_Irecv failed");
                    reqs.push_back(req);
                    off += (uint64_t) chunk;
                }
            };
            auto post_window = [&](int w, std::vector<MPI_Request> &reqs, std::vector<int> &peers) {
                reqs.clear();
                peers.clear();
                const int s0 = round_s0 + w * win_step;
                const int s1 = IMIN(round_s1, s0 + win_step);
                for(int s = s0; s < s1; s++)
                {
                    const int peer = ThisTask ^ s;
                    if(peer >= NTask || peer == ThisTask) continue;
                    if(round_recv_units[peer] > 0 || round_recv_hdr_counts[peer] > 0 || round_recv_records[peer] != 0)
                    {
                        peers.push_back(peer);
                    }
                    if(round_recv_units[peer] > 0)
                    {
                        unsigned char *dst = flat_recv + (size_t) recv_offsets[peer] * unit_sz;
                        const uint64_t rstream = (uint64_t) round_recv_units[peer] * (uint64_t) unit_sz;
                        const uint64_t rk = (uint64_t) round_recv_records[peer];
                        post_chunked_vec(reqs, 0, NULL, dst, rk, peer, TAG_LET_KINDS);
                        if(rstream > rk) {post_chunked_vec(reqs, 0, NULL, dst + rk, rstream - rk, peer, TAG_LET_PAY);}
                    }
                    if(round_recv_hdr_counts[peer] > 0)
                    {
                        post_chunked_vec(reqs, 0, NULL, flat_hdr_recv + recv_hdr_offsets[peer],
                                         (uint64_t) round_recv_hdr_counts[peer] * (uint64_t) hdr_sz, peer, TAG_LET_HDR);
                    }
                }
                for(int s = s0; s < s1; s++)
                {
                    const int peer = ThisTask ^ s;
                    if(peer >= NTask || peer == ThisTask) continue;
                    if(round_send_units[peer] > 0)
                    {
                        const uint64_t sstream = (uint64_t) round_send_units[peer] * (uint64_t) unit_sz;
                        const uint64_t sk = (uint64_t) send_count_per_rank[peer];
                        const int split = (send_kinds_per_rank && send_kinds_per_rank[peer]) ? 1 : 0;
                        const unsigned char *kptr = split ? send_kinds_per_rank[peer] : send_buf_per_rank[peer];
                        const unsigned char *pptr = split ? send_buf_per_rank[peer] : (send_buf_per_rank[peer] + sk);
                        post_chunked_vec(reqs, 1, kptr, NULL, sk, peer, TAG_LET_KINDS);
                        if(sstream > sk) {post_chunked_vec(reqs, 1, pptr, NULL, sstream - sk, peer, TAG_LET_PAY);}
                    }
                    if(round_send_hdr_counts[peer] > 0)
                    {
                        post_chunked_vec(reqs, 1, send_hdr_per_rank[peer], NULL,
                                         (uint64_t) round_send_hdr_counts[peer] * (uint64_t) hdr_sz, peer, TAG_LET_HDR);
                    }
                }
            };

            if(n_win > 0)
            {
                post_window(0, win_reqs[0], win_peers[0]);
            }
            for(int w = 0; w < n_win; w++)
            {
                const int cur = w & 1;
                const int nxt = (w + 1) & 1;
                if(w + 1 < n_win)
                {
                    post_window(w + 1, win_reqs[nxt], win_peers[nxt]);
                }
                if(!win_reqs[cur].empty())
                {
                    const int rc = MPI_Waitall((int) win_reqs[cur].size(), win_reqs[cur].data(), MPI_STATUSES_IGNORE);
                    if(rc != MPI_SUCCESS)
                        gizmo_fatal_fast_exit(rc, "let_exchange_nodes: MPI_Waitall failed");
                    win_reqs[cur].clear();
                }
                force_exchange_pseudodata_progress();
                if(unpack_status == LET_OK && !win_peers[cur].empty())
                {
                    let_exchange_status_t st = let_unpack_and_install_peers(
                        flat_recv, round_recv_records, round_recv_units, recv_offsets,
                        flat_hdr_recv, round_recv_hdr_counts, recv_hdr_offsets, hr_off,
                        slot_prefix, win_peers[cur].data(), (int) win_peers[cur].size());
                    if(st != LET_OK) {unpack_status = st;}
                }
                force_exchange_pseudodata_progress();
            }

            myfree(flat_hdr_recv);
            myfree(flat_recv);
        }
        else
        {
            unsigned char *flat_send = (unsigned char *) mymalloc("LET_flat_send", (size_t) s_off * unit_sz + 1);
            unsigned char *flat_recv = (unsigned char *) mymalloc("LET_flat_recv", (size_t) r_off * unit_sz + 1);
            struct LETSubtreeHeader *flat_hdr_send = (struct LETSubtreeHeader *) mymalloc("LET_flat_hdr_send",
                (size_t) hs_off * hdr_sz + 1);
            struct LETSubtreeHeader *flat_hdr_recv = (struct LETSubtreeHeader *) mymalloc("LET_flat_hdr_recv",
                (size_t) hr_off * hdr_sz + 1);

            /* Concatenate this window's per-rank send buffers */
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if(s_off > 65536)
#endif
            for(int r = 0; r < NTask; r++)
            {
                if(round_send_units[r] > 0 && send_buf_per_rank[r])
                {
                    unsigned char *dst = flat_send + (size_t) send_offsets[r] * unit_sz;
                    const size_t stream_bytes = (size_t) round_send_units[r] * unit_sz;
                    if(send_kinds_per_rank && send_kinds_per_rank[r])
                    {
                        const size_t nk = (size_t) send_count_per_rank[r];
                        const size_t np = send_payload_bytes_per_rank[r];
                        if(nk > 0) {memcpy(dst, send_kinds_per_rank[r], nk);}
                        if(np > 0) {memcpy(dst + nk, send_buf_per_rank[r], np);}
                        if(nk + np < stream_bytes) {memset(dst + nk + np, 0, stream_bytes - (nk + np));}
                    }
                    else
                    {
                        memcpy(dst, send_buf_per_rank[r], stream_bytes);
                    }
                }
                if(round_send_hdr_counts[r] > 0 && send_hdr_per_rank[r])
                {
                    memcpy(flat_hdr_send + send_hdr_offsets[r], send_hdr_per_rank[r],
                           (size_t) round_send_hdr_counts[r] * hdr_sz);
                }
            }

            /* MPI exchanges (parallel for nodes + headers). Counts and displacements
             * are in element units, not bytes -- see system/mpi_alltoallv_typed.h. */
            gizmo_mpi_alltoallv_typed(flat_send,     round_send_units,     send_offsets,
                                      flat_recv,     round_recv_units,     recv_offsets,
                                      unit_sz, MPI_COMM_WORLD);
            gizmo_mpi_alltoallv_typed(flat_hdr_send, round_send_hdr_counts, send_hdr_offsets,
                                      flat_hdr_recv, round_recv_hdr_counts, recv_hdr_offsets,
                                      hdr_sz, MPI_COMM_WORLD);

            /* Install this window's senders while their buffers are still alive on the mymalloc stack.
             * Each lands at its prefix slot, so the result does not depend on which window carried it.
             * Retain the first unpack failure while still finishing the remaining collective exchanges. */
            if(unpack_status == LET_OK)
            {
                let_exchange_status_t st = let_unpack_and_install_peers(
                    flat_recv, round_recv_records, round_recv_units, NULL,
                    flat_hdr_recv, round_recv_hdr_counts, NULL, hr_off,
                    slot_prefix, NULL, 0);
                if(st != LET_OK) unpack_status = st;
            }

            myfree(flat_hdr_recv);
            myfree(flat_hdr_send);
            myfree(flat_recv);
            myfree(flat_send);
        }
    }

    /* Report how the exchange was split, once per distinct round count. Gate the diagnostic
     * reductions on PRINT_STATUS_THIS_STEP (or multi-round pressure, which is rank-uniform) so
     * single-round non-full steps do not pay three extra MPI_Reduce collectives just for logging. */
    if(PRINT_STATUS_THIS_STEP || rounds_done > 1)
    {
        long long local[3]  = {largest_round_bytes, largest_pair_bytes, (long long) FreeBytes};
        long long global[3] = {0, 0, 0};
        long long leaves_local[4] = {g_let_leaves_plain, g_let_leaves_rt, g_let_leaves_compact, g_let_leaves_full}, leaves[4] = {0, 0, 0, 0};
        MPI_Reduce(local, global, 2, MPI_LONG_LONG, MPI_MAX, 0, MPI_COMM_WORLD);
        MPI_Reduce(&local[2], &global[2], 1, MPI_LONG_LONG, MPI_MIN, 0, MPI_COMM_WORLD);
        MPI_Reduce(leaves_local, leaves, 4, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        if(ThisTask == 0)
        {
            /* Report a changed round count, and also whenever the largest round has grown by a
             * quarter since the last report -- the same growth gating the memory ledger uses.  A run
             * that fits in one round the whole way would otherwise say this once, at its smallest,
             * and never show the exchange growing toward the limit it eventually stops at.  Also
             * whenever the share of single-particle leaves sent stripped (plain+RT) or compact moves by more
             * than five points: a leaf whose left-out fields stop matching what its receiver restores
             * still arrives exactly, but in a larger form, so this is the only place that loss would show. */
            static int last_rounds_reported = -1;
            static long long last_largest_reported = 0;
            static double last_compact_share = -1;
            static double last_stripped_share = -1;
            const long long leaves_tot = leaves[0] + leaves[1] + leaves[2] + leaves[3];
            const double compact_share  = (leaves_tot > 0) ? (double)(leaves[0] + leaves[1] + leaves[2]) / (double) leaves_tot : 1.0;
            const double stripped_share = (leaves_tot > 0) ? (double)(leaves[0] + leaves[1]) / (double) leaves_tot : 1.0;
            if(rounds_done != last_rounds_reported ||
               global[0] > last_largest_reported + last_largest_reported / 4 ||
               fabs(compact_share - last_compact_share) > 0.05 ||
               fabs(stripped_share - last_stripped_share) > 0.05)
            {
                last_rounds_reported  = rounds_done;
                last_largest_reported = global[0];
                last_compact_share    = compact_share;
                last_stripped_share   = stripped_share;
                printf("LET exchange: %d round(s) over %d step(s); largest round %g MB, largest single "
                       "pair %g MB, arena free on the tightest rank %g MB; single-particle leaves sent "
                       "plain %lld, rt %lld, compact %lld, in full %lld\n",
                       rounds_done, n_steps - 1,
                       (double) global[0] / (1024.0 * 1024.0),
                       (double) global[1] / (1024.0 * 1024.0),
                       (double) global[2] / (1024.0 * 1024.0), leaves[0], leaves[1], leaves[2], leaves[3]);
                fflush(stdout);
            }
        }
    }

    /* Free everything in strict reverse-alloc order */
    myfree(round_recv_records);
    myfree(round_recv_hdr_counts);
    myfree(round_send_hdr_counts);
    myfree(round_recv_units);
    myfree(round_send_units);
    myfree(recv_hdr_offsets);
    myfree(send_hdr_offsets);
    myfree(recv_offsets);
    myfree(send_offsets);
    myfree(slot_prefix);
    myfree(recv_hdr_counts);
    myfree(send_hdr_counts);
    myfree(recv_units_int);
    myfree(send_units_int);
    myfree(recv_counts_int);
    myfree(send_counts_int);
    return unpack_status;
}

extern "C" let_exchange_status_t let_exchange_nodes(unsigned char **send_buf_per_rank,
                                   const int *send_count_per_rank,
                                   const int *send_units_per_rank,
                                   struct LETSubtreeHeader **send_hdr_per_rank,
                                   const int *send_hdr_count_per_rank,
                                   long long *foreign_needed_out)
{
    return let_exchange_nodes_impl(send_buf_per_rank, NULL, NULL,
                                   send_count_per_rank, send_units_per_rank,
                                   send_hdr_per_rank, send_hdr_count_per_rank,
                                   foreign_needed_out);
}

/* ----------------------------------------------------------------------
 * Step 5: install received nodes into the Nodes_base[] foreign slot range and
 *         splice them into the local walk.  The wire graph is self-contained
 *         (pack's let_relabel_subtree() resolved all topology to wire indices /
 *         LET_WIRE_EXIT), so the receiver does NOT reconstruct sender topology.
 *
 * Per sender r (recv_count_per_rank[r] records, encoded in recv_units_per_rank[r] stream units):
 *   - decode each record (the wire codec) into a consecutive foreign slot;
 *   - rebase each u.d.{sibling,nextnode} value V of a record in subtree h: V in h's wire
 *     records -> slot_base+V, V == LET_WIRE_EXIT -> the owning local topleaf's
 *     continuation; anything else is a malformed graph, and every rank stops;
 *   - mirror the record into the GPU tree SoA (and its leaf identity);
 *   - each subtree header h (topleaf_idx in the SHARED DomainNodeIndex[]/
 *     DomainTask[] partition) redirects Nodes[DomainNodeIndex[h.topleaf_idx]]
 *     .u.d.nextnode -> slot_base + h.wire_offset (the subtree root).
 *
 * Buffer-overflow policy: if a sender's slots would run past the foreign storage
 * allocated for this import, return LET_OVERFLOW_RETRYABLE without installing; the
 * force_treebuild loop raises the index ceiling and retries.
 * ---------------------------------------------------------------------- */
/* LET_DECODE_BLOCK_RECORDS is defined above let_exchange_nodes_impl(). */

/* A run of one sender's records and where its payload starts, so that decoding it needs nothing from any
 * other block. */
struct let_decode_block {
    const unsigned char *kinds;     /* the sender's kind bytes, indexed by record */
    const unsigned char *payload;   /* this block's first record */
    const unsigned char *end;       /* exclusive end of this block's payload (set by let_wire_plan_stream) */
    int sender, rcount, j0, j1, slot_base;   /* rcount: the sender's record count */
    /* The subtree this block's records belong to: their links must stay in wire records [lo, hi), and an exit link
     * becomes exit_to, the subtree's local topleaf continuation.  A block no usable header covers has lo = 0,
     * hi = rcount and exit_to = LET_WIRE_EXIT: its exits are left as they arrive. */
    int lo, hi, exit_to;
};

/* Where a subtree header lands on this rank: its local topleaf, and that topleaf's continuation, to which the
 * subtree's exit links resolve.  Returns 0 for a header that does not describe a usable subtree: its records are
 * then left with their exits unresolved and no topleaf is redirected to them. */
static int let_header_target(const struct LETSubtreeHeader *h, int rcount, int *local_topleaf_no, int *exit_to)
{
    if(h->topleaf_idx < 0 || h->topleaf_idx >= NTopleaves) {return 0;}
    if(h->wire_offset < 0 || h->count <= 0 || h->wire_offset > rcount - h->count) {return 0;}
    const int no = DomainNodeIndex[h->topleaf_idx];
    if(no < All.TreeNodeIndexBase || no >= All.TreeNodeIndexBase + MaxNodes) {return 0;}
    *local_topleaf_no = no;
    *exit_to = Nodes[no].u.d.sibling;
    return 1;
}

/* Check one sender's stream and cut it into blocks: every kind known, the records fitting the stream, and
 * what follows them fewer than one unit of zeros.  A block never spans two subtrees: blocks end at every
 * usable header's boundary as well as every LET_DECODE_BLOCK_RECORDS records, and carry their subtree.  The
 * usable headers must come in increasing, non-overlapping order, as pack writes them.  Returns 0 on a
 * malformed stream or contradictory headers. */
static int let_wire_plan_stream(const unsigned char *stream, int rcount, int runits, int slot_base, int sender,
                                const struct LETSubtreeHeader *hdrs, int hcount, std::vector<struct let_decode_block> &blocks)
{
    const size_t span = (size_t) runits * LET_WIRE_UNIT_BYTES;
    if(rcount <= 0 || runits < 0 || (size_t) rcount > span) {return 0;}
    const struct let_wire_kind_sizes ks = let_wire_build_kind_sizes();
    size_t off = (size_t) rcount;   /* the records follow the kind bytes; off <= span throughout */
    int pos = 0;                    /* first record not yet cut into a block */
    /* cut records [pos, end) into blocks of one context */
    auto cut = [&](int end, int lo, int hi, int exit_to) -> int {
        for(int j0 = pos; j0 < end; j0 += LET_DECODE_BLOCK_RECORDS)
        {
            const int j1 = (end - j0 > LET_DECODE_BLOCK_RECORDS) ? j0 + LET_DECODE_BLOCK_RECORDS : end;
            const size_t blk_start = off;
            for(int j = j0; j < j1; j++)
            {
                const int k = (int) stream[j];
                const size_t sz = (k >= LET_WIRE_KIND_FULL && k < LET_WIRE_KIND_COUNT) ? (size_t) ks.bytes[k] : 0;
                if(sz == 0 || sz > span - off) {return 0;}
                off += sz;
            }
            blocks.push_back({stream, stream + blk_start, stream + off, sender, rcount, j0, j1, slot_base, lo, hi, exit_to});
        }
        pos = end;
        return 1;
    };
    for(int hh = 0; hh < hcount; hh++)
    {
        int topleaf_no, exit_to;
        if(!let_header_target(&hdrs[hh], rcount, &topleaf_no, &exit_to)) {continue;}
        if(hdrs[hh].wire_offset < pos) {return 0;}
        if(!cut(hdrs[hh].wire_offset, 0, rcount, LET_WIRE_EXIT)) {return 0;}
        if(!cut(hdrs[hh].wire_offset + hdrs[hh].count, hdrs[hh].wire_offset, hdrs[hh].wire_offset + hdrs[hh].count, exit_to)) {return 0;}
    }
    if(!cut(rcount, 0, rcount, LET_WIRE_EXIT)) {return 0;}
    if(span - off >= LET_WIRE_UNIT_BYTES) {return 0;}
    for(size_t q = off; q < span; q++) {if(stream[q]) {return 0;}}
    return 1;
}

/* Decode one block, turn each record's wire links into node slots, and hand the record to the destination with
 * its slot.  A link inside the block's subtree becomes that record's slot, and LET_WIRE_EXIT becomes the subtree's
 * local topleaf continuation (left as it is in a block no header covers).  Returns 0 on a record that cannot be
 * decoded or holds a link that is neither; the failing record and its raw links go to *bad_j, *bad_sib, *bad_next
 * when asked for (the caller's report, after the parallel pass). */
enum { LET_DECODE_SOA_BATCH = 64 };

template <class Sink>
static int let_wire_decode_block(const struct let_decode_block &b, Sink &sink,
                                 int *bad_j = NULL, int *bad_sib = NULL, int *bad_next = NULL)
{
    const integertime ti_build = (integertime) All.Ti_Current;   /* an imported leaf's build time: now */
    let_wire_reader rd = {b.payload, b.end, 0};
    struct LETNodeWire batch[LET_DECODE_SOA_BATCH];
    for(int j0 = b.j0; j0 < b.j1; j0 += LET_DECODE_SOA_BATCH)
    {
        const int bn = ((b.j1 - j0) < LET_DECODE_SOA_BATCH) ? (b.j1 - j0) : LET_DECODE_SOA_BATCH;
        for(int q = 0; q < bn; q++)
        {
            const int j = j0 + q;
            struct LETNodeWire &rec = batch[q];
            if(bad_j) {*bad_j = j;}
            if(!let_wire_decode(b.kinds[j], rd, &rec, ti_build)) {return 0;}
            if(!let_wire_link_record(rec, b.lo, b.hi, b.exit_to, b.slot_base))
            {
                if(bad_sib) {*bad_sib = rec.node.u.d.sibling;}
                if(bad_next) {*bad_next = rec.node.u.d.nextnode;}
                return 0;
            }
        }
        sink.put_batch(b.slot_base + j0, batch, bn);
    }
    return 1;
}

/* A destination that keeps nothing: re-decoding the failed block through it names the failing record. */
struct let_discard_sink {
    void put_batch(int, const struct LETNodeWire *, int) const {}
};

/* Decode every per-sender block vector directly in parallel without flattening into a duplicate array.
 * Returns the lowest failing global block index (in ascending sender order), or -1. */
template <class Sink>
static long long let_wire_decode_blocks_sharded(const std::vector<std::vector<struct let_decode_block>> &sender_blocks,
                                                const std::vector<long long> &sender_block_off,
                                                long long total_blocks, Sink &sink)
{
    long long first_bad = LLONG_MAX;
    const int n_senders = (int) sender_blocks.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for(long long k = 0; k < total_blocks; k++)
    {
        auto it = std::upper_bound(sender_block_off.begin(), sender_block_off.begin() + n_senders + 1, k);
        const int r = (int)(it - sender_block_off.begin()) - 1;
        const size_t loc = (size_t)(k - sender_block_off[(size_t) r]);
        if(!let_wire_decode_block(sender_blocks[(size_t) r][loc], sink))
        {
#ifdef _OPENMP
#pragma omp critical(let_wire_decode_fail)
#endif
            {if(k < first_bad) {first_bad = k;}}
        }
    }
    return (first_bad == LLONG_MAX) ? -1 : first_bad;
}

/* The install destination: a decoded batch into AoS node slots, the foreign-leaf identity sidecar,
 * and field-by-field SoA mirror publication so host->HBM writes coalesce into cache-line bursts. */
struct let_install_sink {
    struct gpu_gravity_tree_soa_t *mirror;
    void put(int abs_idx, const struct LETNodeWire &rec) const {put_batch(abs_idx, &rec, 1);}
    void put_batch(int abs_first, const struct LETNodeWire *recs, int n) const
    {
        const int foreign_base = All.TreeNodeIndexBase + MaxNodes;
        const int g_rid_n = (int) g_foreign_remote_id.size();
        for(int q = 0; q < n; q++)
        {
            const int abs_idx = abs_first + q;
            const struct LETNodeWire &rec = recs[q];
            Nodes[abs_idx]    = rec.node;
            Extnodes[abs_idx] = rec.extnode;
            const int foreign_slot = abs_idx - foreign_base;
            if(ForeignLeafTag && foreign_slot >= 0 && foreign_slot < AllocatedForeignNodes)
            {
                ForeignLeafTag[foreign_slot]  = rec.leaf_tag;
                ForeignLeafType[foreign_slot] = rec.leaf_type;
                ForeignLeafZeta[foreign_slot] = rec.leaf_ags_zeta;
                ForeignLeafSoft[foreign_slot] = rec.leaf_force_softening;
                if(foreign_slot < g_rid_n) {g_foreign_remote_id[(size_t) foreign_slot] = rec.remote_id;}
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                if(ForeignLeafID && foreign_slot < ForeignLeafIDCap) {ForeignLeafID[foreign_slot] = rec.leaf_id;}
#endif
            }
        }
        if(mirror) {gpu_mirror_publish_imported_batch(mirror, abs_first, recs, n);}
    }
};


static let_exchange_status_t let_unpack_and_install_peers(
    const unsigned char *recv_buf,
    const int *recv_count_per_rank,
    const int *recv_units_per_rank,
    const int *recv_offsets_per_rank,
    const struct LETSubtreeHeader *recv_hdr_buf,
    const int *recv_hdr_count_per_rank,
    const int *recv_hdr_offsets_per_rank,
    int recv_hdr_count_total,
    const int *foreign_slot_prefix,
    const int *peers,
    int n_peers)
{
    /* Pass 1: validate sender metadata for this peer subset (or all ranks when peers==NULL),
     * plan each nonempty sender's stream into blocks in parallel, and install into disjoint
     * foreign slots (AoS + SoA mirror). */
    size_t recv_units_min = SIZE_MAX, recv_units_max = 0;
    const int count_iter = peers ? n_peers : NTask;
    {
        struct let_active_sender {
            int r, rcount, runits, hcount, slot_base, bad;
            const unsigned char *stream;
            const struct LETSubtreeHeader *hdrs;
        };
        std::vector<struct let_active_sender> active_senders;
        size_t unit_off = 0;  /* running offset when recv_offsets_per_rank == NULL */
        int hdr_scan = 0;     /* running offset when recv_hdr_offsets_per_rank == NULL */
        try
        {
            for(int idx = 0; idx < count_iter; idx++)
            {
                const int r = peers ? peers[idx] : idx;
                const int rcount = recv_count_per_rank[r], runits = recv_units_per_rank[r], hcount = recv_hdr_count_per_rank[r];
                const size_t my_uoff = recv_offsets_per_rank ? (size_t) recv_offsets_per_rank[r] : unit_off;
                const int my_hoff = recv_hdr_offsets_per_rank ? recv_hdr_offsets_per_rank[r] : hdr_scan;
                if(hcount < 0 || my_hoff < 0 || hcount > recv_hdr_count_total - my_hoff)
                {
                    printf("LET install: rank %d sent %d subtree headers at offset %d exceeding %d received, on rank %d; stopping.\n",
                           r, hcount, my_hoff, recv_hdr_count_total, ThisTask);
                    fflush(stdout);
                    return LET_UNPACK_INTERNAL;
                }
                const unsigned char *stream = recv_buf + my_uoff * LET_WIRE_UNIT_BYTES;
                const struct LETSubtreeHeader *hdrs = recv_hdr_buf + my_hoff;
                unit_off += (size_t) runits;
                hdr_scan += hcount;
                if(runits > 0) {
                    if(my_uoff < recv_units_min) {recv_units_min = my_uoff;}
                    if(my_uoff + (size_t) runits > recv_units_max) {recv_units_max = my_uoff + (size_t) runits;}
                }
                if(rcount == 0)
                {
                    if(runits != 0 || hcount != 0)
                    {
                        printf("LET install: rank %d sent no records but %d units and %d headers to rank %d; stopping.\n",
                               r, runits, hcount, ThisTask);
                        fflush(stdout);
                        return LET_UNPACK_INTERNAL;
                    }
                    continue;
                }
                if((long long) foreign_slot_prefix[r] + (long long) rcount > (long long) AllocatedForeignNodes)
                {
                    printf("LET install FATAL: sender %d needs foreign slots up to %lld but only %d are allocated (rank %d).\n",
                           r, (long long) foreign_slot_prefix[r] + (long long) rcount, AllocatedForeignNodes, ThisTask);
                    fflush(stdout);
                    return LET_UNPACK_INTERNAL;
                }
                active_senders.push_back({r, rcount, runits, hcount,
                                          All.TreeNodeIndexBase + MaxNodes + foreign_slot_prefix[r],
                                          0, stream, hdrs});
            }
        }
        catch(const std::bad_alloc &)
        {
            printf("LET install: rank %d out of host memory listing nonempty senders; stopping.\n", ThisTask);
            fflush(stdout);
            return LET_UNPACK_INTERNAL;
        }
        if(!peers && hdr_scan != recv_hdr_count_total)
        {
            printf("LET install: %d subtree headers received but the senders' counts add to %d, on rank %d; stopping.\n",
                   recv_hdr_count_total, hdr_scan, ThisTask);
            fflush(stdout);
            return LET_UNPACK_INTERNAL;
        }

        const int n_active = (int) active_senders.size();
        if(n_active > 0)
        {
            std::vector<std::vector<struct let_decode_block>> sender_blocks;
            std::vector<long long> sender_block_off;
            try
            {
                sender_blocks.resize((size_t) n_active);
                sender_block_off.assign((size_t) n_active + 1, 0);
            }
            catch(const std::bad_alloc &)
            {
                printf("LET install: rank %d out of host memory planning decode blocks (%d active senders); stopping.\n",
                       ThisTask, n_active);
                fflush(stdout);
                return LET_UNPACK_INTERNAL;
            }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if(n_active > 1)
#endif
            for(int a = 0; a < n_active; a++)
            {
                struct let_active_sender &s = active_senders[(size_t) a];
                try
                {
                    if(!let_wire_plan_stream(s.stream, s.rcount, s.runits, s.slot_base, s.r,
                                             s.hdrs, s.hcount, sender_blocks[(size_t) a]))
                    {
                        s.bad = 1;
                    }
                }
                catch(const std::bad_alloc &)
                {
                    s.bad = 2;
                }
            }
            for(int a = 0; a < n_active; a++)
            {
                const struct let_active_sender &s = active_senders[(size_t) a];
                if(s.bad == 1)
                {
                    printf("LET install: the stream from rank %d (%d records in %d units, %d subtree headers) is malformed or "
                           "its headers overlap, on rank %d; stopping.\n", s.r, s.rcount,
                           s.runits, s.hcount, ThisTask);
                    fflush(stdout);
                    return LET_UNPACK_INTERNAL;
                }
                if(s.bad == 2)
                {
                    printf("LET install: rank %d out of host memory planning decode blocks from sender %d; stopping.\n",
                           ThisTask, s.r);
                    fflush(stdout);
                    return LET_UNPACK_INTERNAL;
                }
            }

            long long total_blocks = 0;
            for(int a = 0; a < n_active; a++)
            {
                sender_block_off[(size_t) a] = total_blocks;
                total_blocks += (long long) sender_blocks[(size_t) a].size();
            }
            sender_block_off[(size_t) n_active] = total_blocks;

            if(total_blocks > 0)
            {
                /* Every record is mirrored as it is decoded, so the mirror must hold every slot of the import: the build
                 * acquired it and the exchange grew it to the foreign storage, so a shortfall here is internal. */
                struct gpu_gravity_tree_soa_t *mirror = gpu_gravity_tree_soa();
                if(!mirror || !mirror->center || !mirror->foreign_leaf_tag
                   || (long long) gpu_gravity_tree_capacity() < (long long) MaxNodes + AllocatedForeignNodes
                   || mirror->foreign_leaf_cap < AllocatedForeignNodes)
                {
                    printf("LET install: rank %d has no device mirror for its %d foreign slots (mirror %s, %d slots for %d local + foreign, "
                           "identity mirror %d); stopping.\n", ThisTask, AllocatedForeignNodes, (mirror && mirror->center) ? "present" : "absent",
                           gpu_gravity_tree_capacity(), MaxNodes + AllocatedForeignNodes, (mirror && mirror->foreign_leaf_tag) ? mirror->foreign_leaf_cap : 0);
                    fflush(stdout);
                    return LET_UNPACK_INTERNAL;
                }
                long long bad = -2;
#if defined(GPU_TREE_PASSES_ON_DEVICE) && GPU_TREE_PASSES_ON_DEVICE
                /* On the device where the tree passes run there: flatten planned blocks as offsets into the
                 * receive buffer, which the device copies once for the pass and frees after it. */
                if(total_blocks <= (long long) INT_MAX && recv_units_min < recv_units_max)
                {
                    try
                    {
                        /* On the windowed P2P path, recv_offsets is laid out in XOR step order so
                         * [recv_units_min, recv_units_max) is the exact contiguous slice owned by
                         * this completed window — never touching any in-flight next-window MPI_Irecv
                         * region and uploading each received byte exactly once. */
                        const unsigned char *win_buf = recv_buf + recv_units_min * LET_WIRE_UNIT_BYTES;
                        const size_t win_bytes = (recv_units_max - recv_units_min) * LET_WIRE_UNIT_BYTES;
                        std::vector<struct let_install_block> dev_blocks;
                        dev_blocks.reserve((size_t) total_blocks);
                        for(int a = 0; a < n_active; a++)
                        {
                            for(const struct let_decode_block &b : sender_blocks[(size_t) a])
                            {
                                dev_blocks.push_back({(long long)(b.kinds - win_buf), (long long)(b.payload - win_buf), (long long)(b.end - win_buf),
                                                      b.sender, b.rcount, b.j0, b.j1, b.slot_base, b.lo, b.hi, b.exit_to});
                            }
                        }
                        const struct let_wire_kind_sizes kind_sizes = let_wire_build_kind_sizes();
                        bad = gpu_let_install_blocks(win_buf, win_bytes, dev_blocks.data(), (int) dev_blocks.size(),
                                                     (integertime) All.Ti_Current, kind_sizes,
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                                                     ForeignLeafIDCap,
#else
                                                     0,
#endif
                                                     g_foreign_remote_id.empty() ? NULL : g_foreign_remote_id.data(),
                                                     (int) g_foreign_remote_id.size());
                    }
                    catch(const std::bad_alloc &)
                    {
                        bad = -2;   /* fall back to host install */
                    }
                    catch(...)
                    {
                        return LET_UNPACK_INTERNAL;
                    }
                }
                if(bad == -3) {return LET_UNPACK_INTERNAL;}
#endif
                if(bad == -2)   /* the host install: no device pass asked for, or none could be had */
                {
                    let_install_sink sink = {mirror};
                    bad = let_wire_decode_blocks_sharded(sender_blocks, sender_block_off, total_blocks, sink);
                }
                if(bad >= 0)
                {
                    auto it = std::upper_bound(sender_block_off.begin(), sender_block_off.end(), bad);
                    const int bad_a = (int)(it - sender_block_off.begin()) - 1;
                    const size_t bad_loc = (size_t)(bad - sender_block_off[(size_t) bad_a]);
                    const struct let_decode_block &b = sender_blocks[(size_t) bad_a][bad_loc];
                    let_discard_sink discard;
                    int j = -1, sib = LET_WIRE_EXIT, next = LET_WIRE_EXIT;
                    let_wire_decode_block(b, discard, &j, &sib, &next);
                    if(sib == LET_WIRE_EXIT && next == LET_WIRE_EXIT)
                        printf("LET install: record %d from rank %d could not be decoded on rank %d; stopping.\n", j, b.sender, ThisTask);
                    else
                        printf("LET install: record %d from rank %d links outside its subtree's records %d..%d of %d (sibling %d, "
                               "nextnode %d; %d marks an exit) on rank %d; stopping.\n", j, b.sender, b.lo, b.hi - 1, b.rcount, sib, next,
                               LET_WIRE_EXIT, ThisTask);
                    fflush(stdout);
                    return LET_UNPACK_INTERNAL;
                }
            }
        }
    }

    /* Pass 2, sender by sender, now that every record is in, linked and mirrored: point each subtree's local
     * topleaf at the subtree's root (AoS + SoA). Precompute per-sender header offsets and parallelize over
     * total headers when large (distinct local topleaves per header -> race-free). */
    std::vector<int> hdr_off_per_idx;
    int hdr_off = 0;
    try {
        hdr_off_per_idx.assign((size_t) count_iter, 0);
        for(int idx = 0; idx < count_iter; idx++) {
            const int r = peers ? peers[idx] : idx;
            const int my_hoff = recv_hdr_offsets_per_rank ? recv_hdr_offsets_per_rank[r] : hdr_off;
            hdr_off_per_idx[(size_t) idx] = my_hoff;
            if(recv_count_per_rank[r] == 0) {continue;}
            Numforeignnodes += recv_count_per_rank[r];
            if((long long) Numforeignnodes > Numforeignnodes_highwater) {Numforeignnodes_highwater = Numforeignnodes;}
            hdr_off += recv_hdr_count_per_rank[r];
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) if(hdr_off >= 2048 && count_iter > 1)
#endif
        for(int idx = 0; idx < count_iter; idx++) {
            const int r = peers ? peers[idx] : idx;
            const int rcount = recv_count_per_rank[r];
            const int hcount = recv_hdr_count_per_rank[r];
            if(rcount == 0 || hcount == 0) {continue;}
            const int slot_base = All.TreeNodeIndexBase + MaxNodes + foreign_slot_prefix[r];
            const int base_h = hdr_off_per_idx[(size_t) idx];
            for(int hh = 0; hh < hcount; hh++) {
                const struct LETSubtreeHeader *h = &recv_hdr_buf[base_h + hh];
                int local_topleaf_no, exit_to;
                if(!let_header_target(h, rcount, &local_topleaf_no, &exit_to)) {continue;}
                Nodes[local_topleaf_no].u.d.nextnode = slot_base + h->wire_offset;
                gpu_set_soa_nextnode(local_topleaf_no, slot_base + h->wire_offset);
            }
        }
    } catch(const std::bad_alloc &) {
        hdr_off = 0;
        for(int idx = 0; idx < count_iter; idx++) {
            const int r = peers ? peers[idx] : idx;
            const int rcount = recv_count_per_rank[r];
            const int hcount = recv_hdr_count_per_rank[r];
            const int base_h = recv_hdr_offsets_per_rank ? recv_hdr_offsets_per_rank[r] : hdr_off;
            if(rcount == 0) {continue;}
            const int slot_base = All.TreeNodeIndexBase + MaxNodes + foreign_slot_prefix[r];
            for(int hh = 0; hh < hcount; hh++) {
                const struct LETSubtreeHeader *h = &recv_hdr_buf[base_h + hh];
                int local_topleaf_no, exit_to;
                if(!let_header_target(h, rcount, &local_topleaf_no, &exit_to)) {continue;}
                Nodes[local_topleaf_no].u.d.nextnode = slot_base + h->wire_offset;
                gpu_set_soa_nextnode(local_topleaf_no, slot_base + h->wire_offset);
            }
            Numforeignnodes += rcount;
            if((long long) Numforeignnodes > Numforeignnodes_highwater) {Numforeignnodes_highwater = Numforeignnodes;}
            hdr_off += hcount;
        }
    }

    return LET_OK;
}

#ifdef LET_GPU_VERIFY_BITWISE
/* Verification sink for Wave 3 zero-H2D device install: compares every active field of the
 * installed foreign slot (Nodes[], Extnodes[], ForeignLeaf*, g_foreign_remote_id, ForeignLeafID)
 * byte-for-byte against host let_wire_decode via FULL wire serialization (immune to C++ struct
 * padding bytes while testing 100% of active multi-physics fields). */
struct let_verify_installed_sink {
    int sender;
    size_t full_bytes;
    int mismatch;
    long long verified;
    void put_batch(int abs_first, const struct LETNodeWire *recs, int n)
    {
        if(mismatch) {return;}
        const int foreign_base = All.TreeNodeIndexBase + MaxNodes;
        const int g_rid_n = (int) g_foreign_remote_id.size();
        std::vector<unsigned char> b_exp(full_bytes), b_inst(full_bytes);
        for(int q = 0; q < n; q++)
        {
            const int abs_idx = abs_first + q;
            const int foreign_slot = abs_idx - foreign_base;
            struct LETNodeWire inst;
            memset(&inst, 0, sizeof(inst));
            inst.node    = Nodes[abs_idx];
            inst.extnode = Extnodes[abs_idx];
            if(ForeignLeafTag && foreign_slot >= 0 && foreign_slot < AllocatedForeignNodes)
            {
                inst.leaf_tag             = ForeignLeafTag[foreign_slot];
                inst.leaf_type            = ForeignLeafType[foreign_slot];
                inst.leaf_ags_zeta        = ForeignLeafZeta[foreign_slot];
                inst.leaf_force_softening = ForeignLeafSoft[foreign_slot];
                if(foreign_slot < g_rid_n) {inst.remote_id = g_foreign_remote_id[(size_t) foreign_slot];}
                else if(g_rid_n == 0)      {inst.remote_id = recs[q].remote_id;}
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                if(ForeignLeafID && foreign_slot < ForeignLeafIDCap) {inst.leaf_id = ForeignLeafID[foreign_slot];}
#endif
            }
            let_wire_writer w_exp = {b_exp.data()};
            let_wire_writer w_ins = {b_inst.data()};
            let_wire_fields(w_exp, recs[q], LET_WIRE_KIND_FULL);
            let_wire_fields(w_ins, inst,    LET_WIRE_KIND_FULL);
            if(memcmp(b_exp.data(), b_inst.data(), full_bytes) != 0)
            {
                size_t fd = 0;
                while(fd < full_bytes && b_exp[fd] == b_inst[fd]) {fd++;}
                printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 3 install AoS] rank=%d sender=%d abs_idx=%d "
                       "fslot=%d byte=%zu/%zu gpu=0x%02x host=0x%02x\n",
                       ThisTask, sender, abs_idx, foreign_slot, fd, full_bytes,
                       (unsigned) b_inst[fd], (unsigned) b_exp[fd]);
                fflush(stdout);
                mismatch = 1;
                return;
            }
            /* Also verify GPU tree SoA mirror fields (moments, links, geometry, foreign sidecars). */
            const struct gpu_gravity_tree_soa_t *m = gpu_gravity_tree_soa();
            if(m && m->center && foreign_slot >= 0 && foreign_slot < AllocatedForeignNodes)
            {
                const long k = (long)(abs_idx - All.TreeNodeIndexBase);
                const struct NODE    &en = recs[q].node;
                const struct extNODE &ee = recs[q].extnode;
                const MyGravFloat emass   = (MyGravFloat) en.u.d.mass;
                const MyGravFloat emsoft  = (MyGravFloat) en.maxsoft;
                const MyGravFloat evmax   = (MyGravFloat) ee.vmax;
                const Vec3<MyGravFloat> es  = {(MyGravFloat) en.u.d.s[0], (MyGravFloat) en.u.d.s[1], (MyGravFloat) en.u.d.s[2]};
                const Vec3<MyGravFloat> evs = {(MyGravFloat) ee.vs[0],    (MyGravFloat) ee.vs[1],    (MyGravFloat) ee.vs[2]};
                const int soa_bad =
                    (m->sibling[k] != en.u.d.sibling) ||
                    (m->nextnode[k] != en.u.d.nextnode) ||
                    (m->bitflags[k] != en.u.d.bitflags) ||
                    (m->N_part[k] != en.N_part) ||
                    (m->node_ti && m->node_ti[k] != en.Ti_current) ||
                    (memcmp(&m->len[k], &en.len, sizeof(MyFloat)) != 0) ||
                    (memcmp(&m->center[k], &en.center, sizeof(Vec3<MyFloat>)) != 0) ||
                    (memcmp(&m->mass[k], &emass, sizeof(MyGravFloat)) != 0) ||
                    (memcmp(&m->s[k], &es, sizeof(Vec3<MyGravFloat>)) != 0) ||
                    (memcmp(&m->maxsoft[k], &emsoft, sizeof(MyGravFloat)) != 0) ||
                    (memcmp(&m->node_vs[k], &evs, sizeof(Vec3<MyGravFloat>)) != 0) ||
                    (memcmp(&m->vmax[k], &evmax, sizeof(MyGravFloat)) != 0) ||
                    (m->foreign_leaf_tag[foreign_slot] != recs[q].leaf_tag) ||
                    (m->foreign_leaf_type[foreign_slot] != recs[q].leaf_type) ||
                    (memcmp(&m->foreign_leaf_zeta[foreign_slot], &recs[q].leaf_ags_zeta, sizeof(MyFloat)) != 0) ||
                    (memcmp(&m->foreign_leaf_soft[foreign_slot], &recs[q].leaf_force_softening, sizeof(MyFloat)) != 0);
                if(soa_bad)
                {
                    printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 3 install SoA] rank=%d sender=%d abs_idx=%d fslot=%d\n",
                           ThisTask, sender, abs_idx, foreign_slot);
                    fflush(stdout);
                    mismatch = 1;
                    return;
                }
            }
            verified++;
        }
    }
};
#endif

static let_exchange_status_t let_unpack_and_install_peers_device(
    const unsigned char *d_recv_buf,
    size_t recv_bytes,
    const int *recv_count_per_rank,
    const int *recv_units_per_rank,
    const size_t *recv_byte_off_per_rank,
    const struct LETSubtreeHeader *recv_hdr_buf,
    const int *recv_hdr_count_per_rank,
    const int *recv_hdr_offsets_per_rank,
    int recv_hdr_count_total,
    const int *foreign_slot_prefix,
    const int *peers,
    int n_peers,
    std::vector<struct let_install_dev_peer> &dev_peers,
    std::vector<struct let_install_dev_block> &dev_blocks,
    int *used_gpu_install_out,
    long long *verified_nodes_out)
{
    if(used_gpu_install_out) {*used_gpu_install_out = 0;}
    if(verified_nodes_out)   {*verified_nodes_out = 0;}
    if(n_peers <= 0) {return LET_OK;}

    dev_peers.clear();
    dev_blocks.clear();
    size_t rid_cursor = 0;
    try
    {
        for(int idx = 0; idx < n_peers; idx++)
        {
            const int r      = peers[idx];
            const int rcount = recv_count_per_rank[r];
            const int runits = recv_units_per_rank[r];
            const int hcount = recv_hdr_count_per_rank[r];
            const int my_hoff = recv_hdr_offsets_per_rank[r];
            if(hcount < 0 || my_hoff < 0 || hcount > recv_hdr_count_total - my_hoff)
            {
                printf("LET install (W3): rank %d sent %d subtree headers at offset %d exceeding %d received, on rank %d; stopping.\n",
                       r, hcount, my_hoff, recv_hdr_count_total, ThisTask);
                fflush(stdout);
                return LET_UNPACK_INTERNAL;
            }
            if(rcount == 0)
            {
                if(runits != 0 || hcount != 0)
                {
                    printf("LET install (W3): rank %d sent no records but %d units and %d headers to rank %d; stopping.\n",
                           r, runits, hcount, ThisTask);
                    fflush(stdout);
                    return LET_UNPACK_INTERNAL;
                }
                continue;
            }
            if((long long) foreign_slot_prefix[r] + (long long) rcount > (long long) AllocatedForeignNodes)
            {
                printf("LET install (W3) FATAL: sender %d needs foreign slots up to %lld but only %d are allocated (rank %d).\n",
                       r, (long long) foreign_slot_prefix[r] + (long long) rcount, AllocatedForeignNodes, ThisTask);
                fflush(stdout);
                return LET_UNPACK_INTERNAL;
            }
            const size_t span = (size_t) runits * LET_WIRE_UNIT_BYTES;
            if(runits < 0 || (size_t) rcount > span ||
               recv_byte_off_per_rank[r] > recv_bytes || span > recv_bytes - recv_byte_off_per_rank[r])
            {
                printf("LET install (W3): stream from rank %d (%d records in %d units) out of window bounds on rank %d; stopping.\n",
                       r, rcount, runits, ThisTask);
                fflush(stdout);
                return LET_UNPACK_INTERNAL;
            }

            const int peer_idx = (int) dev_peers.size();
            const int slot_base = All.TreeNodeIndexBase + MaxNodes + foreign_slot_prefix[r];
            const struct LETSubtreeHeader *hdrs = recv_hdr_buf + my_hoff;
            const int blk_begin = (int) dev_blocks.size();
            int pos = 0;
            auto cut_dev = [&](int end, int lo, int hi, int exit_to) {
                for(int j0 = pos; j0 < end; j0 += LET_DECODE_BLOCK_RECORDS)
                {
                    const int j1 = (end - j0 > LET_DECODE_BLOCK_RECORDS) ? (j0 + LET_DECODE_BLOCK_RECORDS) : end;
                    dev_blocks.push_back({peer_idx, j0, j1, slot_base, lo, hi, exit_to, rid_cursor});
                    rid_cursor += (size_t)(j1 - j0);
                }
                pos = end;
            };
            for(int hh = 0; hh < hcount; hh++)
            {
                int topleaf_no, exit_to;
                if(!let_header_target(&hdrs[hh], rcount, &topleaf_no, &exit_to)) {continue;}
                if(hdrs[hh].wire_offset < pos)
                {
                    printf("LET install (W3): stream from rank %d (%d records in %d units, %d subtree headers) has overlapping headers on rank %d; stopping.\n",
                           r, rcount, runits, hcount, ThisTask);
                    fflush(stdout);
                    return LET_UNPACK_INTERNAL;
                }
                cut_dev(hdrs[hh].wire_offset, 0, rcount, LET_WIRE_EXIT);
                cut_dev(hdrs[hh].wire_offset + hdrs[hh].count, hdrs[hh].wire_offset, hdrs[hh].wire_offset + hdrs[hh].count, exit_to);
            }
            cut_dev(rcount, 0, rcount, LET_WIRE_EXIT);
            const int blk_end = (int) dev_blocks.size();
            dev_peers.push_back({(long long) recv_byte_off_per_rank[r], (long long) span, r, rcount, blk_begin, blk_end});
        }
    }
    catch(const std::bad_alloc &)
    {
        printf("LET install (W3): rank %d out of host memory building device install plan; stopping.\n", ThisTask);
        fflush(stdout);
        return LET_UNPACK_INTERNAL;
    }

    if(!dev_blocks.empty())
    {
        struct gpu_gravity_tree_soa_t *mirror = gpu_gravity_tree_soa();
        if(!mirror || !mirror->center || !mirror->foreign_leaf_tag
           || (long long) gpu_gravity_tree_capacity() < (long long) MaxNodes + AllocatedForeignNodes
           || mirror->foreign_leaf_cap < AllocatedForeignNodes)
        {
            printf("LET install (W3): rank %d lacks GPU device mirror for %d foreign slots; stopping.\n",
                   ThisTask, AllocatedForeignNodes);
            fflush(stdout);
            return LET_UNPACK_INTERNAL;
        }
        if(dev_blocks.size() > (size_t) INT_MAX) {return LET_UNPACK_INTERNAL;}
        const struct let_wire_kind_sizes kind_sizes = let_wire_build_kind_sizes();
        int bad_peer = -1;
        const long long bad = gpu_let_install_device_window(
            d_recv_buf, recv_bytes,
            dev_peers.data(), (int) dev_peers.size(),
            dev_blocks.data(), (int) dev_blocks.size(),
            (integertime) All.Ti_Current, kind_sizes,
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
            ForeignLeafIDCap,
#else
            0,
#endif
            g_foreign_remote_id.empty() ? NULL : g_foreign_remote_id.data(),
            (int) g_foreign_remote_id.size(), &bad_peer);

        if(bad == -3) {return LET_UNPACK_INTERNAL;}
        if(bad == -2)
        {
            /* Rare fallback: device install scratch declined -> stage window D2H and install on host. */
            std::vector<unsigned char> h_fb;
            std::vector<int> uoff((size_t) NTask, 0);
            try { h_fb.resize(recv_bytes > 0 ? recv_bytes : 1); }
            catch(const std::bad_alloc &) {return LET_UNPACK_INTERNAL;}
            if(recv_bytes > 0 && !gizmo_gpu_copy_from_device_staged(h_fb.data(), d_recv_buf, recv_bytes))
            {
                return LET_UNPACK_INTERNAL;
            }
            for(int idx = 0; idx < n_peers; idx++)
            {
                const int r = peers[idx];
                uoff[(size_t) r] = (int)(recv_byte_off_per_rank[r] / LET_WIRE_UNIT_BYTES);
            }
            return let_unpack_and_install_peers(h_fb.data(), recv_count_per_rank, recv_units_per_rank, uoff.data(),
                                                recv_hdr_buf, recv_hdr_count_per_rank, recv_hdr_offsets_per_rank,
                                                recv_hdr_count_total, foreign_slot_prefix, peers, n_peers);
        }
        if(bad == -4)
        {
            if(bad_peer >= 0 && bad_peer < (int) dev_peers.size())
            {
                const struct let_install_dev_peer &p = dev_peers[(size_t) bad_peer];
                printf("LET install (W3): stream from rank %d (%d records, %lld bytes) failed GPU kind/span/pad validation on rank %d; stopping.\n",
                       p.sender, p.rcount, p.span, ThisTask);
            }
            else
            {
                printf("LET install (W3): malformed peer/block descriptor on rank %d; stopping.\n", ThisTask);
            }
            fflush(stdout);
            return LET_UNPACK_INTERNAL;
        }
        if(bad >= 0)
        {
            if(bad < (long long) dev_blocks.size())
            {
                const struct let_install_dev_block &b = dev_blocks[(size_t) bad];
                const struct let_install_dev_peer  &p = dev_peers[(size_t) b.peer_idx];
                printf("LET install (W3): record in block [%d..%d) from rank %d failed GPU decode/link on rank %d; stopping.\n",
                       b.j0, b.j1, p.sender, ThisTask);
            }
            fflush(stdout);
            return LET_UNPACK_INTERNAL;
        }
        if(used_gpu_install_out) {*used_gpu_install_out = 1;}

#ifdef LET_GPU_VERIFY_BITWISE
        /* Shadow host decode & byte-for-byte verification of EVERY GPU-installed foreign slot. */
        {
            std::vector<unsigned char> h_ver;
            try { h_ver.resize(recv_bytes > 0 ? recv_bytes : 1); }
            catch(const std::bad_alloc &) {return LET_UNPACK_INTERNAL;}
            if(recv_bytes > 0 && !gizmo_gpu_copy_from_device_staged(h_ver.data(), d_recv_buf, recv_bytes))
            {
                return LET_UNPACK_INTERNAL;
            }
            const size_t full_bytes = let_wire_record_bytes(LET_WIRE_KIND_FULL);
            long long ver_cnt = 0;
            for(size_t a = 0; a < dev_peers.size(); a++)
            {
                const struct let_install_dev_peer &p = dev_peers[a];
                const int r = p.sender;
                const int my_hoff = recv_hdr_offsets_per_rank[r];
                std::vector<struct let_decode_block> h_blks;
                if(!let_wire_plan_stream(h_ver.data() + p.stream_off, p.rcount, recv_units_per_rank[r],
                                         All.TreeNodeIndexBase + MaxNodes + foreign_slot_prefix[r],
                                         r, recv_hdr_buf + my_hoff, recv_hdr_count_per_rank[r], h_blks))
                {
                    printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 3 plan] rank=%d sender=%d\n", ThisTask, r);
                    fflush(stdout);
                    endrun(90001093);
                    return LET_UNPACK_INTERNAL;
                }
                let_verify_installed_sink vsink = {r, full_bytes, 0, 0};
                for(size_t bi = 0; bi < h_blks.size() && !vsink.mismatch; bi++)
                {
                    if(!let_wire_decode_block(h_blks[bi], vsink))
                    {
                        printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 3 decode] rank=%d sender=%d blk=%zu\n", ThisTask, r, bi);
                        fflush(stdout);
                        endrun(90001093);
                        return LET_UNPACK_INTERNAL;
                    }
                }
                if(vsink.mismatch) {endrun(90001093); return LET_UNPACK_INTERNAL;}
                ver_cnt += vsink.verified;
            }
            if(verified_nodes_out) {*verified_nodes_out = ver_cnt;}
        }
#endif
    }

    /* Pass 2: point each received subtree's local topleaf at its foreign root (AoS + SoA). */
    for(int idx = 0; idx < n_peers; idx++)
    {
        const int r      = peers[idx];
        const int rcount = recv_count_per_rank[r];
        const int hcount = recv_hdr_count_per_rank[r];
        if(rcount == 0) {continue;}
        Numforeignnodes += rcount;
        if((long long) Numforeignnodes > Numforeignnodes_highwater) {Numforeignnodes_highwater = Numforeignnodes;}
        if(hcount == 0) {continue;}
        const int slot_base = All.TreeNodeIndexBase + MaxNodes + foreign_slot_prefix[r];
        const int base_h    = recv_hdr_offsets_per_rank[r];
        for(int hh = 0; hh < hcount; hh++)
        {
            const struct LETSubtreeHeader *h = &recv_hdr_buf[base_h + hh];
            int local_topleaf_no, exit_to;
            if(!let_header_target(h, rcount, &local_topleaf_no, &exit_to)) {continue;}
            Nodes[local_topleaf_no].u.d.nextnode = slot_base + h->wire_offset;
            gpu_set_soa_nextnode(local_topleaf_no, slot_base + h->wire_offset);
        }
    }
    return LET_OK;
}

extern "C" let_exchange_status_t let_unpack_and_install(const unsigned char *recv_buf,
                                       const int *recv_count_per_rank,
                                       const int *recv_units_per_rank,
                                       const struct LETSubtreeHeader *recv_hdr_buf,
                                       const int *recv_hdr_count_per_rank,
                                       int recv_hdr_count_total,
                                       const int *foreign_slot_prefix)
{
    return let_unpack_and_install_peers(recv_buf, recv_count_per_rank, recv_units_per_rank, NULL,
                                        recv_hdr_buf, recv_hdr_count_per_rank, NULL, recv_hdr_count_total,
                                        foreign_slot_prefix, NULL, 0);
}

/* ----------------------------------------------------------------------
 * Top-level orchestrator
 * ---------------------------------------------------------------------- */
/* Where this rank's latest let_run_exchange spent its wall-clock, and how many opening tests its host pack evaluated,
 * for the per-build LET phase report force_treebuild prints (reduced over ranks in a collective the build already makes).
 * Plain my_second() brackets: no fence, no collective of its own.  Zero for a build that imports nothing. */
static double    g_let_phase_t[3] = {0, 0, 0};   /* payload + cover exchange, pack, node exchange + install */
static long long g_let_open_evals = 0;

void let_phase_report_local(long long out[4])
{
    for(int k = 0; k < 3; k++) {out[k] = (long long) (1.0e6 * g_let_phase_t[k]);}
    out[3] = g_let_open_evals;
}

extern "C" let_exchange_status_t let_run_exchange(long long *foreign_needed_out)
{
    struct LetLeafChainReleaseGuard {
        ~LetLeafChainReleaseGuard() {
            gpu_let_pack_release_plan();
            gpu_topology_build_release_leaf_chain();
        }
    } leaf_chain_release_guard;
    (void) leaf_chain_release_guard;

    g_let_phase_t[0] = g_let_phase_t[1] = g_let_phase_t[2] = 0;
    g_let_open_evals = 0;
    if(foreign_needed_out) *foreign_needed_out = 0;
    /* Defensive no-op if no foreign-node index range has been established yet -- before the
     * first tree allocation, or from a restart file that carries none. */
    if(MaxForeignNodes <= 0) return LET_OK;
    const double t_phase_start = my_second();

    g_let_pack_oom = 0;   /* fresh status for this exchange */
    g_let_export_slot_epoch = g_let_slot_rearrange_epoch;

    /* Reset foreign count -- fresh LET each tree-build cycle */
    Numforeignnodes = 0;
    g_let_malformed_singleton = 0; g_let_malformed_singleton_first = -1;
    g_let_kicked_records = 0;      g_let_kicked_records_first = -1;
    g_let_leaves_plain = 0; g_let_leaves_rt = 0; g_let_leaves_compact = 0; g_let_leaves_full = 0;

    /* The horizon the import is pruned against: tree_lifetime_compute, once per build in force_treebuild. */

    /* The foreign-leaf identity sidecar needs no reset here: it is zeroed when it is allocated
     * (with the tree, or by force_tree_grow_foreign_storage below for a larger import), the install
     * writes every slot of this exchange's import, and a slot past the import is reachable from
     * no node. */

    /* All-local receiver cover (WHICH particles): the payload worst-case scalars
     * (min_OldAcc/soft/sink) still cover ALL of R's particles, not just active ones,
     * so inactive / TREECOL / RT consumers stay complete (an active-only cover would
     * silently drop them).
     * Note this is ORTHOGONAL to the per-topleaf cover GEOMETRY (how the boxes are
     * grouped) that the pack now uses: per-topleaf refines min_dist selectivity while
     * this all-local scalar cover keeps completeness. The shared cell predicate
     * (conservative + walk-consistent) + the self-sizing foreign arena keep it safe. */
    struct LETPerRankPayload my_payload;
    let_compute_local_payload(&my_payload);

    /* Collectively verify local cover construction and LET_payloads arena room before
     * allocating or entering let_exchange_payloads so no rank hard-exits while peers wait.
     * Distinguish host heap OOM (g_let_cover_oom == 1 -> LET_COVER_OOM) from Base arena
     * refusal (g_let_cover_oom == 2 or !pay_arena_ok -> LET_ARENA_SHORT). */
    const size_t pay_bytes = gizmo_mymalloc_rounded_size((size_t) NTask * sizeof(struct LETPerRankPayload));
    const int pay_arena_ok = gizmo_alloc_fits_this_rank(pay_bytes, 1) ? 1 : 0;
    int pay_fail_local[2] = {
        (g_let_cover_oom == 1) ? 1 : 0,
        (g_let_cover_oom == 2 || !pay_arena_ok) ? 1 : 0
    };
    int pay_fail_all[2] = {0, 0};
    MPI_Allreduce(pay_fail_local, pay_fail_all, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(pay_fail_all[0] || pay_fail_all[1])
    {
        if(g_let_cover_oom == 0 && !pay_arena_ok)
        {
            if(pay_bytes > FreeBytes)
            {
                printf("LET pack: rank %d cannot allocate LET_payloads (%g MB requested, %g MB arena free).\n",
                       ThisTask, (double) pay_bytes / (1024.0 * 1024.0), (double) FreeBytes / (1024.0 * 1024.0));
            }
            else
            {
                printf("LET pack: rank %d lacks a free arena block-table slot for LET_payloads (%g MB requested, %g MB arena free).\n",
                       ThisTask, (double) pay_bytes / (1024.0 * 1024.0), (double) FreeBytes / (1024.0 * 1024.0));
            }
            fflush(stdout);
        }
        return pay_fail_all[0] ? LET_COVER_OOM : LET_ARENA_SHORT;
    }

    struct LETPerRankPayload *all_payloads =
        (struct LETPerRankPayload *) mymalloc("LET_payloads", NTask * sizeof(struct LETPerRankPayload));
    let_exchange_payloads(&my_payload, all_payloads);

    /* Prepare cluster-cover and drift-orphan receive tables + unbucketable-particle check +
     * send-metadata arena preflight, and validate all four in ONE collective MPI_Allreduce before
     * running the cluster/orphan Allgatherv collectives. */
    int total_clusters = 0, total_orphans = 0;
    {
        int clus_fail_local = 0, orph_fail_local = 0;
        if(g_cluster_off_cap < NTask + 1) {
            int *nof = (int *) realloc(g_cluster_off, (size_t)(NTask + 1) * sizeof(int));
            if(!nof) { printf("let cluster exchange: g_cluster_off realloc failed (NTask=%d, rank=%d). Stopping.\n",
                             NTask, ThisTask); fflush(stdout); clus_fail_local = 1; }
            else { g_cluster_off = nof; g_cluster_off_cap = NTask + 1; }
        }
        if(!clus_fail_local) {
            long long off_ll = 0;
            g_cluster_off[0] = 0;
            for(int r = 0; r < NTask; r++) {
                int c = all_payloads[r].n_clusters; if(c < 0) c = 0;
                off_ll += (long long) c;
                if(off_ll > (long long) INT_MAX) {
                    printf("let cluster exchange: total clusters (%lld) exceeds INT_MAX (rank=%d). Stopping.\n",
                           off_ll, ThisTask); fflush(stdout); clus_fail_local = 2; break;
                }
                g_cluster_off[r + 1] = (int) off_ll;
            }
            if(!clus_fail_local) {
                total_clusters = g_cluster_off[NTask];
                if(total_clusters > 0 && g_cluster_all_cap < total_clusters) {
                    struct LETClusterWire *na = (struct LETClusterWire *) realloc(g_cluster_all,
                        (size_t) total_clusters * sizeof(struct LETClusterWire));
                    if(!na) { printf("let cluster exchange: g_cluster_all realloc failed (total=%d, rank=%d). Stopping.\n",
                                     total_clusters, ThisTask); fflush(stdout); clus_fail_local = 1; }
                    else { g_cluster_all = na; g_cluster_all_cap = total_clusters; }
                }
            }
        }

        if(g_orphan_off_cap < NTask + 1) {
            int *nof = (int *) realloc(g_orphan_off, (size_t)(NTask + 1) * sizeof(int));
            if(!nof) { printf("let orphan exchange: g_orphan_off realloc failed (NTask=%d, rank=%d). Stopping.\n",
                             NTask, ThisTask); fflush(stdout); orph_fail_local = 1; }
            else { g_orphan_off = nof; g_orphan_off_cap = NTask + 1; }
        }
        if(!orph_fail_local) {
            long long off_ll = 0;
            g_orphan_off[0] = 0;
            for(int r = 0; r < NTask; r++) {
                int c = all_payloads[r].n_orphans; if(c < 0) c = 0;
                off_ll += (long long) c;
                if(off_ll > (long long) INT_MAX) {
                    printf("let orphan exchange: total orphans (%lld) exceeds INT_MAX (rank=%d). Stopping.\n",
                           off_ll, ThisTask); fflush(stdout); orph_fail_local = 2; break;
                }
                g_orphan_off[r + 1] = (int) off_ll;
            }
            if(!orph_fail_local) {
                total_orphans = g_orphan_off[NTask];
                if(total_orphans > 0 && g_orphan_all_cap < total_orphans) {
                    struct LETOrphanRecord *na = (struct LETOrphanRecord *) realloc(g_orphan_all,
                        (size_t) total_orphans * sizeof(struct LETOrphanRecord));
                    if(!na) { printf("let orphan exchange: g_orphan_all realloc failed (total=%d, rank=%d). Stopping.\n",
                                     total_orphans, ThisTask); fflush(stdout); orph_fail_local = 1; }
                    else { g_orphan_all = na; g_orphan_all_cap = total_orphans; }
                }
            }
        }

        const size_t meta_bytes =
              gizmo_mymalloc_rounded_size((size_t) NTask * sizeof(unsigned char *))
            + gizmo_mymalloc_rounded_size((size_t) NTask * sizeof(unsigned char *))
            + gizmo_mymalloc_rounded_size((size_t) NTask * sizeof(size_t))
            + gizmo_mymalloc_rounded_size((size_t) NTask * sizeof(struct LETSubtreeHeader *))
            + gizmo_mymalloc_rounded_size((size_t) NTask * sizeof(int))
            + gizmo_mymalloc_rounded_size((size_t) NTask * sizeof(int))
            + gizmo_mymalloc_rounded_size((size_t) NTask * sizeof(int));
        const int meta_ok = gizmo_alloc_fits_this_rank(meta_bytes, 7) ? 1 : 0;

        long long prep_local[4] = {
            (long long) clus_fail_local,
            (long long) orph_fail_local,
            g_let_unbucketable,
            meta_ok ? 0LL : 1LL
        };
        long long prep_all[4] = {0, 0, 0, 0};
        MPI_Allreduce(prep_local, prep_all, 4, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
        if(prep_all[0] == 2 || prep_all[1] == 2) { myfree(all_payloads); return LET_UNPACK_INTERNAL; }
        if(prep_all[0] > 0 || prep_all[1] > 0) { myfree(all_payloads); return LET_COVER_OOM; }
        if(prep_all[2] > 0)
        {
            if(g_let_unbucketable > 0)
                printf("LET cover: rank=%d had %lld local particle(s) (first ID=%lld) whose Father chain "
                       "reached NO topleaf -- tree-topology corruption. Stopping.\n",
                       ThisTask, g_let_unbucketable, g_let_unbucketable_first_id);
            fflush(stdout);
            endrun(90000094);
            myfree(all_payloads);
            return LET_UNPACK_INTERNAL;
        }
        if(prep_all[3] > 0)
        {
            if(!meta_ok)
            {
                if(meta_bytes > FreeBytes)
                {
                    printf("LET pack: rank %d cannot allocate 7 send-metadata arrays (%g MB requested, %g MB arena free).\n",
                           ThisTask, (double) meta_bytes / (1024.0 * 1024.0), (double) FreeBytes / (1024.0 * 1024.0));
                }
                else
                {
                    printf("LET pack: rank %d lacks 7 free arena block-table slots for send-metadata arrays (%g MB requested, %g MB arena free).\n",
                           ThisTask, (double) meta_bytes / (1024.0 * 1024.0), (double) FreeBytes / (1024.0 * 1024.0));
                }
                fflush(stdout);
            }
            myfree(all_payloads);
            return LET_ARENA_SHORT;
        }
    }
    if(total_clusters > 0) {
        int *rc = (int *) mymalloc("LET_clus_rc", NTask * sizeof(int));
        for(int r = 0; r < NTask; r++) {
            rc[r] = g_cluster_off[r + 1] - g_cluster_off[r];
        }
        if(g_my_clusters_n > 0)
            memcpy(g_cluster_all + g_cluster_off[ThisTask], g_my_clusters,
                   (size_t) g_my_clusters_n * sizeof(struct LETClusterWire));
        gizmo_mpi_allgatherv_typed(MPI_IN_PLACE, 0,
                                   g_cluster_all, rc, g_cluster_off,
                                   sizeof(struct LETClusterWire), MPI_COMM_WORLD);
        myfree(rc);
    }
    if(total_orphans > 0) {
        int *rc = (int *) mymalloc("LET_orph_rc", NTask * sizeof(int));
        for(int r = 0; r < NTask; r++) {
            rc[r] = g_orphan_off[r + 1] - g_orphan_off[r];
        }
        if(g_my_orphans_n > 0)
            memcpy(g_orphan_all + g_orphan_off[ThisTask], g_my_orphans,
                   (size_t) g_my_orphans_n * sizeof(struct LETOrphanRecord));
        gizmo_mpi_allgatherv_typed(MPI_IN_PLACE, 0,
                                   g_orphan_all, rc, g_orphan_off,
                                   sizeof(struct LETOrphanRecord), MPI_COMM_WORLD);
        myfree(rc);
    }
    const double t_phase_pack = my_second();
    g_let_phase_t[0] = timediff(t_phase_start, t_phase_pack);
    unsigned char **send_per_rank = (unsigned char **) mymalloc("LET_send_perrank", NTask * sizeof(unsigned char *));
    unsigned char **send_kinds_per_rank = (unsigned char **) mymalloc("LET_send_kinds", NTask * sizeof(unsigned char *));
    size_t *send_payload_bytes = (size_t *) mymalloc("LET_send_paybytes", NTask * sizeof(size_t));
    struct LETSubtreeHeader **send_hdr_per_rank = (struct LETSubtreeHeader **) mymalloc("LET_send_hdr_perrank",
        NTask * sizeof(struct LETSubtreeHeader *));
    int *send_count     = (int *) mymalloc("LET_send_count",     NTask * sizeof(int));
    int *send_units     = (int *) mymalloc("LET_send_units",     NTask * sizeof(int));
    int *send_hdr_count = (int *) mymalloc("LET_send_hdr_count", NTask * sizeof(int));
    for(int r = 0; r < NTask; r++) {
        send_per_rank[r] = NULL; send_kinds_per_rank[r] = NULL; send_payload_bytes[r] = 0;
        send_count[r] = 0; send_units[r] = 0;
        send_hdr_per_rank[r] = NULL; send_hdr_count[r] = 0;
    }

    let_refresh_open_constants();
    /* This rank's top leaves with a subtree to pack, in ascending order.  Which ones qualify does not
     * depend on the destination, so they are found once here rather than by every destination's pack. */
    std::vector<int> own_topleaves;
    try {
        std::vector<int> cand_leaves;
        let_collect_owned_topleaves(cand_leaves);
        own_topleaves.reserve(cand_leaves.size());
        for(int i : cand_leaves)
        {
            const int topleaf_no = DomainNodeIndex[i];
            if(topleaf_no < All.TreeNodeIndexBase || topleaf_no >= All.TreeNodeIndexBase + MaxNodes) continue;
            const int subtree_root = Nodes[topleaf_no].u.d.nextnode;
            if(subtree_root < 0) continue;                                   /* empty topleaf */
            if(subtree_root == Nodes[topleaf_no].u.d.sibling) continue;      /* topleaf has no descendants */
            own_topleaves.push_back(i);
        }
    } catch(const std::bad_alloc &) {
        own_topleaves.clear();
        g_let_pack_oom = 1;
    }
    /* Workers for the pack: one destination per worker, or with fewer destinations than workers (two ranks included) each
     * destination split into runs over all of them. */
    const int n_workers = let_pack_contexts_prepare(let_pack_workers());
    /* Destinations are packed independently: each builds its own cover, walks the local topleaves
     * against it, and fills the buffer belonging to that destination alone.  Nothing is shared but
     * the tree being read, so the only thing a worker needs of its own is the scratch it packs
     * into.  Dynamic, because how much a destination opens varies several-fold between the nearest
     * and the farthest and a fixed split would leave workers idle.  With fewer destinations than workers
     * each destination is split into runs of top leaves instead (let_pack_destinations_in_runs).  The
     * per-destination reports are combined after the loop, not from inside it. */
    /* Set up temporary pack-lifetime wait-free caches from the already-mapped Base arena when
     * at least two remote ranks have active covers (so leaves/buckets can be reused across
     * destinations) and the caches fit well within remaining FreeBytes.
     * Released in strict LIFO order immediately after the pack loop before let_exchange_nodes(). */
    int n_cover_dest = 0;
    for(int r = 0; r < NTask; r++) {if(r != ThisTask && all_payloads[r].has_cover) {n_cover_dest++;}}

    /* Wave 2 + Wave 3: Split Pass 1 (gpu_let_pack_pass1_prepare) builds compact device plan
     * and exact per-destination counts/headers with ZERO host payload allocation and ZERO D2H
     * payload copy; Pass 2 runs on demand per XOR window directly into DeviceSpace send buffers. */
    int gpu_pack_used = 0;
    int gpu_pack_ready_local = 0;
    struct GpuLetPackStats gpu_pack_stats;
    memset(&gpu_pack_stats, 0, sizeof(gpu_pack_stats));
    gpu_pack_stats.malformed_singleton_first = -1;
    gpu_pack_stats.kicked_records_first      = -1;
#if defined(LET_ENABLE_GPU_PACK) || defined(LET_GPU_VERIFY_BITWISE)
    gpu_pack_ready_local = (own_topleaves.empty() || n_cover_dest == 0) ? 1 : 0;
#ifdef LET_GPU_VERIFY_BITWISE
    std::vector<unsigned char *>           gpu_v_pay, gpu_v_kinds;
    std::vector<size_t>                    gpu_v_paybytes;
    std::vector<int>                       gpu_v_cnt, gpu_v_units, gpu_v_hcnt;
    std::vector<struct LETSubtreeHeader *> gpu_v_hdr;
    int gpu_v_ran = 0;
    int gpu_v_rc  = (own_topleaves.empty() || n_cover_dest == 0) ? 1 : 0;
    const char *gpu_v_decline_reason = (own_topleaves.empty() || n_cover_dest == 0) ? NULL : "not_attempted";
#endif
    if(gizmo_gpu_is_host_backend() == 0 && !g_let_pack_oom && n_workers > 0 &&
       !own_topleaves.empty() && n_cover_dest > 0)
    {
        int cov_ok = 1;
        std::vector<struct LETCoverNode> flat_cover_nodes;
        std::vector<int> flat_cover_off, flat_cover_maxdepth;
        std::vector<unsigned char> flat_dest_has_cover;
        try
        {
            std::vector<std::vector<struct LETCoverNode>> per_rank_cov((size_t) NTask);
            flat_cover_off.assign((size_t) NTask + 1, 0);
            flat_cover_maxdepth.assign((size_t) NTask, 0);
            flat_dest_has_cover.assign((size_t) NTask, 0);
            for(int r = 0; r < NTask; r++)
            {
                if(r != ThisTask && all_payloads[r].has_cover) {flat_dest_has_cover[(size_t) r] = 1;}
            }
#ifndef SUBFIND
            /* Host root-stub pre-filter before building & uploading cover BVHs:
             * for destinations whose root cover aggregate opens ZERO mass>0 multi-particle
             * owned topleaves (and when no owned topleaf is unconditionally cover-dependent),
             * skip building and H2D-uploading that destination's cover BVH completely.
             * flat_dest_has_cover[r] stays 1 so single-particle owned topleaves still ship
             * identically. Matches host lazy-cover semantics 1-for-1 (exact root node 0 test). */
            struct GpuOwnTlStub {
                double cx, cy, cz, sx, sy, sz, len_decide, mass, maxsoft;
                int nsink;
            };
            std::vector<GpuOwnTlStub> mp_own_stubs;
            int any_uncond_mp_own_tl = 0;
            mp_own_stubs.reserve(own_topleaves.size());
            for(size_t k = 0; k < own_topleaves.size(); k++)
            {
                const int no = DomainNodeIndex[own_topleaves[k]];
                const int is_mp = (Nodes[no].u.d.bitflags & (1u << BITFLAG_MULTIPLEPARTICLES)) ? 1 : 0;
                if(is_mp)
                {
                    if(Nodes[no].u.d.mass > 0)
                    {
                        GpuOwnTlStub st;
                        st.cx = (double) Nodes[no].center[0];
                        st.cy = (double) Nodes[no].center[1];
                        st.cz = (double) Nodes[no].center[2];
                        st.sx = (double) Nodes[no].u.d.s[0];
                        st.sy = (double) Nodes[no].u.d.s[1];
                        st.sz = (double) Nodes[no].u.d.s[2];
                        st.len_decide = let_node_len_over_tree_lifetime(no, (double) Nodes[no].len);
                        st.mass = (double) Nodes[no].u.d.mass;
                        st.maxsoft = (double) Nodes[no].maxsoft;
                        st.nsink = 0;
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
                        st.nsink = Nodes[no].N_SINK;
#endif
                        mp_own_stubs.push_back(st);
                    }
                    else
                    {
                        any_uncond_mp_own_tl = 1;
                    }
                }
                else if(Nodes[no].N_part > 1 ||
                        (Nodes[no].u.d.nextnode >= All.TreeParticleSlots &&
                         Nodes[no].u.d.nextnode != Nodes[no].u.d.sibling))
                {
                    any_uncond_mp_own_tl = 1;
                }
            }
#endif
            int cov_oom_any = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) num_threads(n_workers) if(n_workers > 1 && NTask > 2)
#endif
            for(int r = 0; r < NTask; r++)
            {
                if(!flat_dest_has_cover[(size_t) r]) {continue;}
                struct LETCoverNode root_agg;
                const int nleaf = let_compute_rank_root_agg(r, &root_agg);
                if(nleaf <= 0) {continue;}
#ifndef SUBFIND
                if(!any_uncond_mp_own_tl)
                {
                    int root_opened_any = 0;
                    for(size_t k = 0; k < mp_own_stubs.size(); k++)
                    {
                        const GpuOwnTlStub &st = mp_own_stubs[k];
                        if(gravtree_open_decision_cell_ch(
                               st.cx, st.cy, st.cz, st.sx, st.sy, st.sz,
                               st.len_decide, st.mass, st.maxsoft, st.nsink,
                               root_agg.cen, root_agg.half,
                               root_agg.max_soft, root_agg.min_soft, root_agg.aold_min,
                               root_agg.has_sink, g_let_rcut, g_let_rcut2,
                               g_let_is_first_step) == GRAV_OPEN_NODE)
                        {
                            root_opened_any = 1;
                            break;
                        }
                    }
                    if(!root_opened_any) {continue;}
                }
#endif
#ifdef _OPENMP
                struct LETPackContext *pk = &g_pack_ctx[omp_get_thread_num()];
#else
                struct LETPackContext *pk = &g_pack_ctx[0];
#endif
                pk->pack_oom = 0;
                let_build_cover_tree(pk, r);
                if(pk->pack_oom)
                {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                    cov_oom_any = 1;
                    continue;
                }
                if(pk->cover_n > 0)
                {
                    try
                    {
                        per_rank_cov[(size_t) r].assign(pk->cover, pk->cover + pk->cover_n);
                        flat_cover_maxdepth[(size_t) r] = pk->cover_max_depth;
                    }
                    catch(const std::bad_alloc &)
                    {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                        cov_oom_any = 1;
                    }
                }
            }
            if(cov_oom_any)
            {
                cov_ok = 0;
            }
            else
            {
                long long tot_cov = 0;
                for(int r = 0; r < NTask; r++)
                {
                    flat_cover_off[(size_t) r] = (int) tot_cov;
                    tot_cov += (long long) per_rank_cov[(size_t) r].size();
                    if(tot_cov > (long long) INT_MAX) {cov_ok = 0; break;}
                }
                if(cov_ok)
                {
                    flat_cover_off[(size_t) NTask] = (int) tot_cov;
                    flat_cover_nodes.resize((size_t) tot_cov);
                    for(int r = 0; r < NTask; r++)
                    {
                        const auto &v = per_rank_cov[(size_t) r];
                        if(!v.empty())
                        {
                            memcpy(&flat_cover_nodes[(size_t) flat_cover_off[(size_t) r]],
                                   v.data(), v.size() * sizeof(struct LETCoverNode));
                        }
                    }
                }
            }
        }
        catch(const std::bad_alloc &)
        {
            cov_ok = 0;
        }
        for(int t = 0; t < g_pack_ctx_n; t++) {g_pack_ctx[t].pack_oom = 0;}

        if(cov_ok)
        {
            force_exchange_pseudodata_progress();
#ifdef LET_GPU_VERIFY_BITWISE
            try
            {
                gpu_v_pay.assign((size_t) NTask, NULL);
                gpu_v_kinds.assign((size_t) NTask, NULL);
                gpu_v_paybytes.assign((size_t) NTask, 0);
                gpu_v_cnt.assign((size_t) NTask, 0);
                gpu_v_units.assign((size_t) NTask, 0);
                gpu_v_hdr.assign((size_t) NTask, NULL);
                gpu_v_hcnt.assign((size_t) NTask, 0);
                const int p1_rc = gpu_let_pack_pass1_prepare(
                    flat_cover_nodes.empty() ? NULL : flat_cover_nodes.data(),
                    flat_cover_off.data(), flat_cover_maxdepth.data(), flat_dest_has_cover.data(),
                    own_topleaves.data(), (int) own_topleaves.size(),
                    g_let_rcut, g_let_rcut2, g_let_is_first_step,
                    gpu_v_paybytes.data(), gpu_v_cnt.data(), gpu_v_units.data(),
                    gpu_v_hdr.data(), gpu_v_hcnt.data(), &gpu_pack_stats, &gpu_v_decline_reason);
                if(p1_rc == 1)
                {
                    const int mat_rc = gpu_let_pack_materialize_host_from_plan(
                        gpu_v_pay.data(), gpu_v_kinds.data(), gpu_v_paybytes.data(),
                        gpu_v_cnt.data(), &gpu_pack_stats);
                    if(mat_rc == 1)
                    {
                        gpu_v_ran = 1;
                        gpu_v_rc  = 1;
                        gpu_v_decline_reason = NULL;
                        gpu_pack_ready_local = 1;
                    }
                    else
                    {
                        gpu_v_rc = mat_rc;
                        gpu_v_decline_reason = "materialize_failed";
                        gpu_let_pack_release_plan();
                        for(int r = 0; r < NTask; r++) {
                            if(gpu_v_hdr[(size_t) r]) {free(gpu_v_hdr[(size_t) r]); gpu_v_hdr[(size_t) r] = NULL;}
                        }
                    }
                }
                else
                {
                    gpu_v_rc = p1_rc;
                    if(!gpu_v_decline_reason) {gpu_v_decline_reason = (p1_rc < 0) ? "pass1_oom" : "pass1_declined";}
                }
            }
            catch(const std::bad_alloc &)
            {
                gpu_v_ran = 0;
                gpu_v_rc  = 0;
                gpu_v_decline_reason = "verify_host_bad_alloc";
                gpu_let_pack_release_plan();
            }
#else
            const int p1_rc = gpu_let_pack_pass1_prepare(
                flat_cover_nodes.empty() ? NULL : flat_cover_nodes.data(),
                flat_cover_off.data(), flat_cover_maxdepth.data(), flat_dest_has_cover.data(),
                own_topleaves.data(), (int) own_topleaves.size(),
                g_let_rcut, g_let_rcut2, g_let_is_first_step,
                send_payload_bytes, send_count, send_units,
                send_hdr_per_rank, send_hdr_count, &gpu_pack_stats, NULL);
            if(p1_rc == 1)
            {
                gpu_pack_used        = 1;
                gpu_pack_ready_local = 1;
            }
            else if(p1_rc < 0)
            {
                g_let_pack_oom = 1;
                gpu_pack_used  = 1;
            }
#endif
            force_exchange_pseudodata_progress();
        }
#ifdef LET_GPU_VERIFY_BITWISE
        else
        {
            gpu_v_decline_reason = "cover_build_oom";
        }
#endif
    }
#endif /* LET_ENABLE_GPU_PACK || LET_GPU_VERIFY_BITWISE */

    if(!gpu_pack_used)
    {
    /* Host let_synthesize_particle_leaf may transitively invoke RT/sink/CR helpers that mutate
     * cached fields in CellP.  Invalidate the GPU particles arena only when host packing runs. */
    if(!own_topleaves.empty() && n_cover_dest > 0) {gpu_particles_arena_invalidate();}
    int leaf_cache_alloc = 0;
#if TREE_LEAF_BUCKET_SIZE > 1
    int bucket_cache_alloc = 0;
#endif
    const int cache_npart = (NumPart < All.TreeParticleSlots) ? NumPart : All.TreeParticleSlots;
    if(n_workers > 0 && n_cover_dest >= 2 && !own_topleaves.empty() && cache_npart > 0)
    {
        size_t lc_kind_bytes[LET_WIRE_KIND_COUNT] = {0, 0, 0, 0, 0};
        size_t lc_sib_off[LET_WIRE_KIND_COUNT]    = {(size_t)-1, (size_t)-1, (size_t)-1, (size_t)-1, (size_t)-1};
        size_t lc_next_off[LET_WIRE_KIND_COUNT]   = {(size_t)-1, (size_t)-1, (size_t)-1, (size_t)-1, (size_t)-1};
        size_t max_leaf_rec_bytes = 0;
        int lc_ok = 1;
        for(int k = LET_WIRE_KIND_LEAF; k < LET_WIRE_KIND_COUNT; k++)
        {
            lc_kind_bytes[k] = let_wire_record_bytes(k);
            let_wire_kind_link_offsets(k, &lc_sib_off[k], &lc_next_off[k]);
            if(lc_kind_bytes[k] == 0 || lc_sib_off[k] + sizeof(int) > lc_kind_bytes[k] ||
               (lc_next_off[k] != (size_t)-1 && lc_next_off[k] + sizeof(int) > lc_kind_bytes[k]))
                {lc_ok = 0;}
            if(lc_kind_bytes[k] > max_leaf_rec_bytes) {max_leaf_rec_bytes = lc_kind_bytes[k];}
        }
        if(lc_ok && max_leaf_rec_bytes > 0)
        {
            const size_t leaf_bytes = gizmo_mymalloc_rounded_size((size_t) cache_npart * sizeof(unsigned char))
                                    + gizmo_mymalloc_rounded_size((size_t) cache_npart * max_leaf_rec_bytes);
            if(leaf_bytes <= FreeBytes / 8 && gizmo_alloc_fits_this_rank(leaf_bytes, 2))
            {
                g_let_leaf_cache.state       = (unsigned char *) mymalloc("LET_leaf_cstate", (size_t) cache_npart * sizeof(unsigned char));
                g_let_leaf_cache.wire_bytes  = (unsigned char *) mymalloc("LET_leaf_cwire",  (size_t) cache_npart * max_leaf_rec_bytes);
                g_let_leaf_cache.slot_stride = max_leaf_rec_bytes;
                for(int k = 0; k < LET_WIRE_KIND_COUNT; k++)
                {
                    g_let_leaf_cache.kind_bytes[k] = lc_kind_bytes[k];
                    g_let_leaf_cache.sib_off[k]    = lc_sib_off[k];
                    g_let_leaf_cache.next_off[k]   = lc_next_off[k];
                }
                g_let_leaf_cache.n           = cache_npart;
                const int use_omp_lc = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, cache_npart);
                const size_t lc_chunk = 65536;
                const size_t lc_nchunks = ((size_t) cache_npart + lc_chunk - 1) / lc_chunk;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(use_omp_lc)
#endif
                for(size_t ci = 0; ci < lc_nchunks; ci++)
                {
                    const size_t lo = ci * lc_chunk;
                    const size_t hi = (lo + lc_chunk < (size_t) cache_npart) ? (lo + lc_chunk) : (size_t) cache_npart;
                    memset(g_let_leaf_cache.state + lo, 0, hi - lo);
                }
                (void) use_omp_lc;
                leaf_cache_alloc = 1;
            }
        }
#if TREE_LEAF_BUCKET_SIZE > 1
        const int max_buckets = (cache_npart / 2 > 0) ? (cache_npart / 2) : 1;
        int bpool_cap = max_buckets;
        size_t b_bytes = gizmo_mymalloc_rounded_size((size_t) cache_npart * sizeof(int))
                       + gizmo_mymalloc_rounded_size((size_t) bpool_cap * sizeof(struct LETBucketCacheEntry));
        if(b_bytes > FreeBytes / 8)
        {
            bpool_cap = (max_buckets / 2 > 0) ? (max_buckets / 2) : 1;
            b_bytes = gizmo_mymalloc_rounded_size((size_t) cache_npart * sizeof(int))
                    + gizmo_mymalloc_rounded_size((size_t) bpool_cap * sizeof(struct LETBucketCacheEntry));
        }
        if(b_bytes <= FreeBytes / 8 && gizmo_alloc_fits_this_rank(b_bytes, 2))
        {
            g_let_bucket_cache.slot = (int *) mymalloc("LET_bkt_cslot", (size_t) cache_npart * sizeof(int));
            g_let_bucket_cache.pool = (struct LETBucketCacheEntry *) mymalloc("LET_bkt_cpool", (size_t) bpool_cap * sizeof(struct LETBucketCacheEntry));
            g_let_bucket_cache.n_part    = cache_npart;
            g_let_bucket_cache.pool_cap  = bpool_cap;
            g_let_bucket_cache.pool_used = 0;
            const int use_omp_bc = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, cache_npart);
            const size_t bc_chunk = 16384;
            const size_t bc_nchunks = ((size_t) cache_npart + bc_chunk - 1) / bc_chunk;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(use_omp_bc)
#endif
            for(size_t ci = 0; ci < bc_nchunks; ci++)
            {
                const size_t lo = ci * bc_chunk;
                const size_t hi = (lo + bc_chunk < (size_t) cache_npart) ? (lo + bc_chunk) : (size_t) cache_npart;
                memset(g_let_bucket_cache.slot + lo, 0xFF, (hi - lo) * sizeof(int));
            }
            (void) use_omp_bc;
            bucket_cache_alloc = 1;
        }
#endif
    }
    if(g_let_pack_oom || n_workers <= 0)
    {
        /* Leaf-list OOM or no scratch to pack into.  The send counts are already zero, so this rank ships nothing
         * and reports the failure the same way a refused wire buffer does. */
        g_let_pack_oom = 1;
    }
    else
    {
    /* Fewer destinations than workers (fat ranks: a few ranks per node, each with many threads): one destination per worker
     * would leave most of them idle while the slowest destination is packed alone.  Each destination is then packed as runs of
     * own top leaves on all workers, against that destination's cover built once, and the runs are joined in top-leaf order --
     * the same records, links and headers as one pack of all the top leaves. */
    const int n_dest = NTask - 1, n_own = (int) own_topleaves.size();
    std::vector<LETSourceRange> source_ranges;
#ifndef SUBFIND
    if(n_own > 1 && n_cover_dest > 0 && let_cover_bounds_enabled(0)) {
        try {
            source_ranges.resize(2 * (size_t) n_own - 1);
            let_build_source_ranges(source_ranges.data(), own_topleaves.data(), 0, n_own);
        } catch(const std::bad_alloc &) {source_ranges.clear();}
    }
#endif
    const LETSourceRange *source_root = source_ranges.empty() ? NULL : source_ranges.data();
    if(n_workers > 1 && n_dest >= 1 && n_dest < n_workers && n_own >= 2)
    {
        let_pack_destinations_in_runs(n_workers, all_payloads, own_topleaves.data(), n_own,
                                      send_per_rank, send_count, send_units, send_hdr_per_rank, send_hdr_count, source_root);
    }
    else
    {
    const int par_dest = (n_workers > 1 && NTask > 2) ? 1 : 0;
#ifdef _OPENMP
    static std::vector<int> g_last_send_count;
    static std::vector<size_t> g_last_send_payload_bytes;
    std::vector<int> dest_order;
    std::vector<unsigned char> heavy_done;
    const int have_pay_hist = (par_dest && (int) g_last_send_count.size() == NTask && (int) g_last_send_payload_bytes.size() == NTask) ? 1 : 0;
    if(par_dest)
    {
        const int have_hist = ((int) g_last_send_count.size() == NTask) ? 1 : 0;
        try
        {
            dest_order.resize((size_t) NTask);
            for(int idx = 0; idx < NTask; idx++) {dest_order[(size_t) idx] = idx;}
            double my_c[3];
            for(int d = 0; d < 3; d++) {my_c[d] = 0.5 * (all_payloads[ThisTask].bbox_min[d] + all_payloads[ThisTask].bbox_max[d]);}
            auto dist2_to = [&](int r) -> double {
                double s = 0.0;
                for(int d = 0; d < 3; d++)
                {
                    const double c = 0.5 * (all_payloads[r].bbox_min[d] + all_payloads[r].bbox_max[d]) - my_c[d];
                    s += c * c;
                }
                return s;
            };
            std::sort(dest_order.begin(), dest_order.end(), [&](int a, int b) {
                if(have_hist && g_last_send_count[(size_t) a] != g_last_send_count[(size_t) b])
                    {return g_last_send_count[(size_t) a] > g_last_send_count[(size_t) b];}
                const double da = dist2_to(a), db = dist2_to(b);
                if(da != db) {return da < db;}
                return a < b;
            });
            /* If any outlier destination exceeds a full worker's share of this rank's prior LET record
             * volume (ordered by prior volume, with center distance breaking ties), split up to n_workers
             * such destinations across all workers in top-leaf runs first so no single thread stalls the
             * rank (and downstream Alltoallv) on a giant pack. */
            if(have_hist && n_own >= 2)
            {
                long long total_prev = 0;
                for(int r = 0; r < NTask; r++)
                {
                    if(r != ThisTask && all_payloads[r].has_cover && g_last_send_count[(size_t) r] > 0)
                        {total_prev += g_last_send_count[(size_t) r];}
                }
                if(total_prev > 0)
                {
                    std::vector<int> heavy_dests;
                    for(int ord = 0; ord < NTask && (int) heavy_dests.size() < n_workers; ord++)
                    {
                        const int r = dest_order[(size_t) ord];
                        if(r == ThisTask || !all_payloads[r].has_cover) {continue;}
                        const long long cnt = g_last_send_count[(size_t) r];
                        if(cnt >= 8192 && cnt * (long long) n_workers > total_prev)
                            {heavy_dests.push_back(r);}
                    }
                    if(!heavy_dests.empty())
                    {
                        heavy_done.assign((size_t) NTask, 0);
                        if(!let_pack_subset_in_runs(n_workers, heavy_dests.data(), (int) heavy_dests.size(),
                                                    own_topleaves.data(), n_own,
                                                    send_per_rank, send_count, send_units, send_hdr_per_rank, send_hdr_count,
                                                    /*optional_split=*/1, heavy_done.data(), source_root))
                        {
                            heavy_done.clear();
                        }
                    }
                }
            }
        }
        catch(const std::bad_alloc &)
        {
            dest_order.clear();
            heavy_done.clear();
        }
    }
#else
    (void) par_dest;
#endif
    /* Precompute each rank's root cover aggregate once in parallel so remote ranks whose root box
     * never opens any of our topleaves skip let_build_cover_tree() completely (exact same wire output). */
    std::vector<struct LETCoverNode> rank_root_agg;
    std::vector<int> rank_root_nleaf;
    int have_rank_roots = 0;
    if(own_topleaves.size() > 1 && NTask > 1) {
        try {
            rank_root_agg.resize((size_t) NTask);
            rank_root_nleaf.assign((size_t) NTask, 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) num_threads(n_workers) if(par_dest)
#endif
            for(int r = 0; r < NTask; r++) {
                if(r == ThisTask || !all_payloads[r].has_cover) {continue;}
                rank_root_nleaf[(size_t) r] = let_compute_rank_root_agg(r, &rank_root_agg[(size_t) r]);
            }
            have_rank_roots = 1;
        } catch(const std::bad_alloc &) {
            rank_root_agg.clear();
            rank_root_nleaf.clear();
            have_rank_roots = 0;
        }
    }
    if(n_own > 1 && n_cover_dest > 0 && gizmo_gpu_register_let_pool_cleanup(let_pack_release_all)) {
        if(let_send_pool.size() != (size_t) NTask || (let_send_pool_bytes &&
           !gizmo_tree_speculative_grow_fits(let_send_pool_bytes, 0))) {
            let_pack_release_all();
        }
        try {let_send_pool.resize((size_t) NTask);}
        catch(const std::bad_alloc &) {let_pack_release_all();}
    }

    auto pack_destination = [&](int r, LETPackContext *pk) {
        if(r == ThisTask) {send_count[r] = 0; send_hdr_count[r] = 0; return;}
        int hcap = 0, hcnt = 0, n = 0;
        if(!all_payloads[r].has_cover)
        {
            send_count[r] = 0; send_units[r] = 0; send_hdr_count[r] = 0;
            return;
        }
        long long units = 0;
        if(own_topleaves.size() <= 1)
        {
            n = let_pack_for_rank(pk, r, all_payloads, own_topleaves.data(), (int) own_topleaves.size(),
                                  &pk->scratch, &pk->scratch_cap,
                                  &send_hdr_per_rank[r], &hcap, &hcnt);
            units = pk->pack_oom ? -1 : let_wire_encode_destination(pk, pk->scratch, n, &send_per_rank[r]);
        }
        else
        {
            if(have_rank_roots) {
                let_init_cover_root_only(pk, r, &rank_root_agg[(size_t) r], rank_root_nleaf[(size_t) r], source_root != NULL);
            } else {
                let_build_cover_tree(pk, r, source_root != NULL);
            }
            if(pk->pack_oom)
            {
                n = 0; hcnt = 0; units = -1;
            }
            else
            {
                struct let_stream_encoder enc;
                let_stream_encoder_init(&enc);
                LETSendBuffers *slot = let_send_pool.empty() ? NULL : &let_send_pool[(size_t) r];
                if(slot) {
                    slot->leased = true;
                    if(slot->kinds) {
                        free(pk->wire_kinds);
                        let_wire_note_delta(pk, (long long) slot->kinds_cap - (long long) pk->wire_kinds_cap);
                        pk->wire_kinds = slot->kinds; pk->wire_kinds_cap = slot->kinds_cap;
                        slot->kinds = NULL; slot->kinds_cap = 0;
                    }
                    if(slot->payload) {
                        free(pk->wire_payload);
                        let_wire_note_delta(pk, (long long) slot->payload_cap - (long long) pk->wire_payload_cap);
                        pk->wire_payload = slot->payload; pk->wire_payload_cap = slot->payload_cap;
                        slot->payload = NULL; slot->payload_cap = 0;
                    }
                    hcap = slot->header_cap;
                    let_wire_note_delta(pk, (long long) hcap * sizeof(LETSubtreeHeader));
                    send_hdr_per_rank[r] = slot->headers;
                    slot->headers = NULL;
                }
#ifdef _OPENMP
                /* Best-effort history pre-reservation from prior build to eliminate ~9x geometric
                 * realloc doublings per destination; a failed pre-reserve falls back silently. */
                if(have_pay_hist && g_last_send_count[(size_t) r] > 0)
                {
                    const size_t prev_k = (size_t) g_last_send_count[(size_t) r];
                    const size_t want_k = prev_k + (prev_k >> 3) + 64;
                    if(pk->wire_kinds_cap < want_k)
                    {
                        unsigned char *nk = (unsigned char *) realloc(pk->wire_kinds, want_k);
                        if(nk) {let_wire_note_delta(pk, (long long)(want_k - pk->wire_kinds_cap)); pk->wire_kinds = nk; pk->wire_kinds_cap = want_k;}
                    }
                    const size_t prev_p = g_last_send_payload_bytes[(size_t) r];
                    if(prev_p > 0)
                    {
                        const size_t want_p = prev_p + (prev_p >> 3) + 4096;
                        if(pk->wire_payload_cap < want_p)
                        {
                            unsigned char *np = (unsigned char *) realloc(pk->wire_payload, want_p);
                            if(np) {let_wire_note_delta(pk, (long long)(want_p - pk->wire_payload_cap)); pk->wire_payload = np; pk->wire_payload_cap = want_p;}
                        }
                    }
                }
#endif
                n = let_pack_topleaves(pk, own_topleaves.data(), 0, (int) own_topleaves.size(),
                                       &pk->scratch, &pk->scratch_cap,
                                       &send_hdr_per_rank[r], &hcap, &hcnt, &enc, source_root);
                /* Finalize this destination's encoded stream; on any failure it ships nothing, like a failed pack. */
                units = pk->pack_oom ? -1 : let_stream_encoder_finish(pk, &enc, &send_kinds_per_rank[r], &send_per_rank[r],
                    &send_payload_bytes[r], slot ? &slot->kinds_cap : NULL, slot ? &slot->payload_cap : NULL);
                if(slot) {
                    slot->header_cap = hcap;
                    if(units <= 0) {
                        slot->kinds = pk->wire_kinds; slot->kinds_cap = pk->wire_kinds_cap;
                        slot->payload = pk->wire_payload; slot->payload_cap = pk->wire_payload_cap;
                        let_wire_note_delta(pk, -((long long) slot->kinds_cap + (long long) slot->payload_cap));
                        pk->wire_kinds = NULL; pk->wire_kinds_cap = 0;
                        pk->wire_payload = NULL; pk->wire_payload_cap = 0;
                    }
                }
            }
        }
        if(units < 0)
        {
            if(send_kinds_per_rank[r]) {free(send_kinds_per_rank[r]); send_kinds_per_rank[r] = NULL;}
            if(send_per_rank[r]) {free(send_per_rank[r]); send_per_rank[r] = NULL;}
            send_payload_bytes[r] = 0;
            n = 0; hcnt = 0;
        }
        send_count[r] = n;
        send_units[r] = (units > 0) ? (int) units : 0;
        send_hdr_count[r] = hcnt;
    };

    /* Only the thread that entered this team can call MPI (MPI_THREAD_FUNNELED).
     * Workers claim the next destination as soon as they have finished packing. */
    std::atomic<int> next_ord{0};
#ifdef _OPENMP
#pragma omp parallel num_threads(n_workers) if(par_dest)
#endif
    {
#ifdef _OPENMP
        const int worker = omp_get_thread_num();
#else
        const int worker = 0;
#endif
        struct LETPackContext *pk = &g_pack_ctx[worker];
        for(;;)
        {
            if(worker == 0) {force_exchange_pseudodata_progress();}
            const int ord = next_ord.fetch_add(1, std::memory_order_relaxed);
            if(ord >= NTask) {break;}
#ifdef _OPENMP
            const int r = dest_order.empty() ? ord : dest_order[(size_t) ord];
            if(!heavy_done.empty() && heavy_done[(size_t) r]) {continue;}
#else
            const int r = ord;
#endif
            pack_destination(r, pk);
        }
    }
    force_exchange_pseudodata_progress();
#ifdef _OPENMP
    if(par_dest)
    {
        try
        {
            g_last_send_count.assign(send_count, send_count + NTask);
            g_last_send_payload_bytes.assign(send_payload_bytes, send_payload_bytes + NTask);
        }
        catch(const std::bad_alloc &) {g_last_send_count.clear(); g_last_send_payload_bytes.clear();}
    }
#endif
    }
    }

    /* Release temporary pack-lifetime caches in strict LIFO order before let_exchange_nodes(). */
#if TREE_LEAF_BUCKET_SIZE > 1
    if(bucket_cache_alloc)
    {
        myfree(g_let_bucket_cache.pool);
        myfree(g_let_bucket_cache.slot);
        g_let_bucket_cache = {NULL, NULL, 0, 0, 0};
    }
#endif
    if(leaf_cache_alloc)
    {
        myfree(g_let_leaf_cache.wire_bytes);
        myfree(g_let_leaf_cache.state);
        g_let_leaf_cache = {NULL, NULL, 0, {0,0,0,0,0}, {0,0,0,0,0}, {0,0,0,0,0}, 0};
    }

    /* The full records and the encoder's buffers are needed only while packing. */
    for(int t = 0; t < g_pack_ctx_n; t++)
    {
        struct LETPackContext *pk = &g_pack_ctx[t];
        let_wire_note_delta(pk, -((long long) pk->scratch_cap * (long long) sizeof(struct LETNodeWire)
                                + (long long) pk->scratch_cached_p_cap * (long long) sizeof(int)
                                + (long long) pk->relabel_map_cap * (long long) sizeof(struct let_kw)
                                + (long long) pk->wire_kinds_cap
                                + (long long) pk->wire_payload_cap));
        free(pk->scratch);          pk->scratch = NULL;          pk->scratch_cap = 0;
        free(pk->scratch_cached_p); pk->scratch_cached_p = NULL; pk->scratch_cached_p_cap = 0;
        free(pk->relabel_map);      pk->relabel_map = NULL;      pk->relabel_map_cap = 0;
        free(pk->wire_kinds);       pk->wire_kinds = NULL;       pk->wire_kinds_cap = 0;
        free(pk->wire_payload);     pk->wire_payload = NULL;     pk->wire_payload_cap = 0;
    }

    /* Combine what the packs reported.  The count is a total; the reported malformed node is the
     * LOWEST INDEX any pack saw rather than the first one reached, so the message does not depend
     * on which worker took which destination; the failure flag is a disjunction; the wire upper-bound
     * peak and remaining live bytes go to the ledger once, now that no pack is running. */
    long long total_wire_peak = 0, total_wire_live = 0;
    for(int t = 0; t < g_pack_ctx_n; t++)
    {
        g_let_malformed_singleton += g_pack_ctx[t].malformed_singleton;
        if(g_pack_ctx[t].malformed_singleton_first >= 0 &&
           (g_let_malformed_singleton_first < 0 ||
            g_pack_ctx[t].malformed_singleton_first < g_let_malformed_singleton_first))
            {g_let_malformed_singleton_first = g_pack_ctx[t].malformed_singleton_first;}
        if(g_pack_ctx[t].pack_oom) {g_let_pack_oom = 1;}
        g_let_kicked_records += g_pack_ctx[t].kicked_records;
        if(g_pack_ctx[t].kicked_records_first >= 0 &&
           (g_let_kicked_records_first < 0 || g_pack_ctx[t].kicked_records_first < g_let_kicked_records_first))
            {g_let_kicked_records_first = g_pack_ctx[t].kicked_records_first;}
        total_wire_peak += g_pack_ctx[t].wire_peak_bytes;
        total_wire_live += g_pack_ctx[t].wire_live_bytes;
        g_let_leaves_plain   += g_pack_ctx[t].leaves_plain;
        g_let_leaves_rt      += g_pack_ctx[t].leaves_rt;
        g_let_leaves_compact += g_pack_ctx[t].leaves_compact;
        g_let_leaves_full    += g_pack_ctx[t].leaves_full;
        g_let_open_evals     += g_pack_ctx[t].open_evals;
        if(g_pack_ctx[t].wire_failed_bytes > 0) {gizmo_let_wire_note_failed(g_pack_ctx[t].wire_failed_bytes);}
    }
    if(total_wire_peak > 0) {gizmo_let_wire_grow(total_wire_peak);}
    if(total_wire_live < total_wire_peak) {gizmo_let_wire_grow(total_wire_live - total_wire_peak);}

#ifdef LET_GPU_VERIFY_BITWISE
    if(gpu_v_ran)
    {
        int mismatch = 0;
        if(!g_let_pack_oom)
        {
        for(int r = 0; r < NTask && !mismatch; r++)
        {
            if(gpu_v_cnt[(size_t) r] != send_count[r] ||
               gpu_v_units[(size_t) r] != send_units[r] ||
               gpu_v_hcnt[(size_t) r] != send_hdr_count[r])
            {
                printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 2 meta] rank=%d dest=%d: "
                       "gpu=(cnt=%d units=%d hcnt=%d) vs host=(cnt=%d units=%d hcnt=%d)\n",
                       ThisTask, r, gpu_v_cnt[(size_t) r], gpu_v_units[(size_t) r], gpu_v_hcnt[(size_t) r],
                       send_count[r], send_units[r], send_hdr_count[r]);
                mismatch = 1;
                break;
            }
            const int hc = send_hdr_count[r];
            if(hc > 0 && memcmp(gpu_v_hdr[(size_t) r], send_hdr_per_rank[r],
                                (size_t) hc * sizeof(struct LETSubtreeHeader)) != 0)
            {
                printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 2 hdrs] rank=%d dest=%d hcnt=%d\n",
                       ThisTask, r, hc);
                mismatch = 1;
                break;
            }
            const int cnt = send_count[r];
            if(cnt > 0)
            {
                const int host_split = (send_kinds_per_rank[r] != NULL) ? 1 : 0;
                const unsigned char *hk = host_split ? send_kinds_per_rank[r] : send_per_rank[r];
                const unsigned char *hp = host_split ? send_per_rank[r] : (send_per_rank[r] + cnt);
                const size_t stream_bytes = (size_t) send_units[r] * (size_t) LET_WIRE_UNIT_BYTES;
                const size_t pay_bytes_cmp = host_split ? send_payload_bytes[r] : (stream_bytes - (size_t) cnt);
                if(memcmp(gpu_v_kinds[(size_t) r], hk, (size_t) cnt) != 0)
                {
                    size_t first_diff = 0;
                    while(first_diff < (size_t) cnt && gpu_v_kinds[(size_t) r][first_diff] == hk[first_diff]) {first_diff++;}
                    printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 2 kinds] rank=%d dest=%d idx=%zu/%d gpu=%u host=%u\n",
                           ThisTask, r, first_diff, cnt,
                           (unsigned) gpu_v_kinds[(size_t) r][first_diff], (unsigned) hk[first_diff]);
                    mismatch = 1;
                    break;
                }
                if(gpu_v_paybytes[(size_t) r] != pay_bytes_cmp ||
                   (pay_bytes_cmp > 0 && memcmp(gpu_v_pay[(size_t) r], hp, pay_bytes_cmp) != 0))
                {
                    size_t first_diff = 0;
                    while(first_diff < pay_bytes_cmp && gpu_v_pay[(size_t) r][first_diff] == hp[first_diff]) {first_diff++;}
                    printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 2 payload] rank=%d dest=%d byte=%zu/%zu gpu=0x%02x host=0x%02x\n",
                           ThisTask, r, first_diff, pay_bytes_cmp,
                           (unsigned) gpu_v_pay[(size_t) r][first_diff], (unsigned) hp[first_diff]);
                    mismatch = 1;
                    break;
                }
            }
        }
        if(!mismatch &&
           (gpu_pack_stats.leaves_plain        != g_let_leaves_plain ||
            gpu_pack_stats.leaves_rt           != g_let_leaves_rt ||
            gpu_pack_stats.leaves_compact      != g_let_leaves_compact ||
            gpu_pack_stats.leaves_full         != g_let_leaves_full ||
            gpu_pack_stats.malformed_singleton != g_let_malformed_singleton ||
            gpu_pack_stats.kicked_records      != g_let_kicked_records))
        {
            printf("LET_GPU_VERIFY_BITWISE MISMATCH [Wave 2 tallies] rank=%d: "
                   "gpu=(plain=%lld rt=%lld comp=%lld full=%lld mal=%lld kick=%lld) vs "
                   "host=(plain=%lld rt=%lld comp=%lld full=%lld mal=%lld kick=%lld)\n",
                   ThisTask,
                   gpu_pack_stats.leaves_plain, gpu_pack_stats.leaves_rt,
                   gpu_pack_stats.leaves_compact, gpu_pack_stats.leaves_full,
                   gpu_pack_stats.malformed_singleton, gpu_pack_stats.kicked_records,
                   g_let_leaves_plain, g_let_leaves_rt,
                   g_let_leaves_compact, g_let_leaves_full,
                   g_let_malformed_singleton, g_let_kicked_records);
            mismatch = 1;
        }
        }
        for(int r = 0; r < NTask; r++)
        {
            free(gpu_v_kinds[(size_t) r]);
            free(gpu_v_pay[(size_t) r]);
            free(gpu_v_hdr[(size_t) r]);
        }
        if(mismatch) {fflush(stdout); endrun(90001092);}
    }
#endif
    }
    else
    {
        g_let_malformed_singleton += gpu_pack_stats.malformed_singleton;
        if(gpu_pack_stats.malformed_singleton_first >= 0 &&
           (g_let_malformed_singleton_first < 0 ||
            gpu_pack_stats.malformed_singleton_first < g_let_malformed_singleton_first))
            {g_let_malformed_singleton_first = gpu_pack_stats.malformed_singleton_first;}
        g_let_kicked_records += gpu_pack_stats.kicked_records;
        if(gpu_pack_stats.kicked_records_first >= 0 &&
           (g_let_kicked_records_first < 0 || gpu_pack_stats.kicked_records_first < g_let_kicked_records_first))
            {g_let_kicked_records_first = gpu_pack_stats.kicked_records_first;}
        g_let_leaves_plain   += gpu_pack_stats.leaves_plain;
        g_let_leaves_rt      += gpu_pack_stats.leaves_rt;
        g_let_leaves_compact += gpu_pack_stats.leaves_compact;
        g_let_leaves_full    += gpu_pack_stats.leaves_full;
        if(gpu_pack_stats.wire_failed_bytes > 0) {gizmo_let_wire_note_failed(gpu_pack_stats.wire_failed_bytes);}
        if(gpu_pack_stats.wire_peak_bytes > 0) {gizmo_let_wire_grow(gpu_pack_stats.wire_peak_bytes);}
        if(gpu_pack_stats.wire_live_bytes < gpu_pack_stats.wire_peak_bytes)
            {gizmo_let_wire_grow(gpu_pack_stats.wire_live_bytes - gpu_pack_stats.wire_peak_bytes);}
    }
    const double t_phase_xchg = my_second();
    g_let_phase_t[1] = timediff(t_phase_pack, t_phase_xchg);

    /* Exchange + install (let_exchange_nodes inlines let_unpack_and_install
     * to keep mymalloc LIFO discipline correct). Runs on ALL ranks even after a
     * local pack OOM (failed ranks carry zero send counts) so the Alltoallv stays
     * matched; the nonzero status drains via the caller after this returns. */
    /* Every rank has now packed, so the malformed-singleton counts are final.  Reduced here rather
     * than earlier: the only writer is pack_recurse, which runs in the loop above, and a check that
     * precedes its writer reads zero forever. */
    /* Fuse Wave 3 collective admission into the existing malformed/kicked MPI_Allreduce (0 extra collectives). */
    const int gpu_w3_can_run_local = (gizmo_gpu_is_host_backend() == 0 && !g_let_pack_oom && NTask > 1 && gpu_pack_ready_local) ? 1 : 0;
    int gpu_w3_all = 0;
    {
        long long local[3] = {g_let_malformed_singleton, g_let_kicked_records, gpu_w3_can_run_local ? 0 : 1};
        long long any[3]   = {0, 0, 0};
        MPI_Allreduce(local, any, 3, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
        if(any[0] > 0 || any[1] > 0)
        {
            if(g_let_malformed_singleton > 0)
                printf("LET pack: rank=%d found %lld single-particle node(s) (lowest node index %d) whose "
                       "child is not a particle -- the local tree is malformed. Stopping.\n",
                       ThisTask, g_let_malformed_singleton, g_let_malformed_singleton_first);
            /* The wire leaves out the momentum a node gathers between kicks, because no node is
               exported while it carries one; finding one means that assumption no longer holds. */
            if(g_let_kicked_records > 0)
                printf("LET pack: rank=%d was about to export %lld node(s) (lowest index %d) still marked as kicked "
                       "since the tree was built; the wire does not carry what such a node needs. Stopping.\n",
                       ThisTask, g_let_kicked_records, g_let_kicked_records_first);
            fflush(stdout);
            endrun(any[1] > 0 ? 90001028 : 90000093);
        }
        gpu_w3_all = (any[2] == 0) ? 1 : 0;
    }

    /* If another rank declined Wave 3 while this rank deferred Pass 2 on GPU, materialize host send
     * buffers from our live GPU plan cleanly BEFORE let_exchange_nodes_impl's count Alltoall. */
    if(!gpu_w3_all && gpu_let_pack_plan_active())
    {
        int need_mat = 0;
        for(int r = 0; r < NTask; r++) {
            if(send_count[r] > 0 && !send_per_rank[r]) {need_mat = 1; break;}
        }
        if(need_mat)
        {
            const int mat_rc = gpu_let_pack_materialize_host_from_plan(
                send_per_rank, send_kinds_per_rank, send_payload_bytes, send_count, &gpu_pack_stats);
            if(mat_rc != 1)
            {
                for(int r = 0; r < NTask; r++) {
                    if(send_kinds_per_rank[r]) {free(send_kinds_per_rank[r]); send_kinds_per_rank[r] = NULL;}
                    if(send_per_rank[r])       {free(send_per_rank[r]);       send_per_rank[r]       = NULL;}
                    if(send_hdr_per_rank[r])   {free(send_hdr_per_rank[r]);   send_hdr_per_rank[r]   = NULL;}
                    send_payload_bytes[r] = 0;
                    send_count[r]         = 0;
                    send_units[r]         = 0;
                    send_hdr_count[r]     = 0;
                }
                g_let_pack_oom = 1;
            }
            else if(gpu_pack_stats.wire_peak_bytes > 0)
            {
                gizmo_let_wire_grow(gpu_pack_stats.wire_peak_bytes);
                if(gpu_pack_stats.wire_live_bytes < gpu_pack_stats.wire_peak_bytes)
                    {gizmo_let_wire_grow(gpu_pack_stats.wire_live_bytes - gpu_pack_stats.wire_peak_bytes);}
            }
        }
        gpu_let_pack_release_plan();
    }

    int w3_used_gpu_install = 0, w3_mode = 0, w3_wins = 0;
    long long w3_verified_nodes = 0;
    let_exchange_status_t exch_status = let_exchange_nodes_impl(send_per_rank, send_kinds_per_rank, send_payload_bytes,
                       send_count, send_units,
                       send_hdr_per_rank, send_hdr_count, foreign_needed_out,
                       gpu_w3_all, &w3_used_gpu_install, &w3_mode, &w3_wins, &w3_verified_nodes);

    /* Release retained Pass-2 plan immediately after exchange finishes (also RAII-guarded). */
    gpu_let_pack_release_plan();

#ifdef LET_GPU_VERIFY_BITWISE
    /* Unconditional collective verification summary: runs on EVERY rank even if one rank
     * hit LET_UNPACK_INTERNAL so verification reductions can never strand peers in deadlock. */
    {
        int n_dest_loc = 0;
        long long pay_loc = 0;
        for(int r = 0; r < NTask; r++) {
            if(send_count[r] > 0) {
                n_dest_loc++;
                pay_loc += (long long) send_payload_bytes[r];
            }
        }
        const int exch_ok = (exch_status == LET_OK) ? 1 : 0;
        const int w1_ok   = (g_verify_w1_rc == 1) ? 1 : 0;
        const int w2_ok   = (gpu_v_rc == 1) ? 1 : 0;
        const int w3_ok   = (exch_ok && (w3_used_gpu_install == 1 || NTask <= 1)) ? 1 : 0;
        if(exch_ok && (!w1_ok || !w2_ok || !w3_ok))
        {
            printf("LET_GPU_VERIFY_BITWISE FALLBACK rank=%d: w1_rc=%d w2_rc=%d(reason=%s) w3_used=%d(w3_all=%d,mode=%d)\n",
                   ThisTask, g_verify_w1_rc, gpu_v_rc, gpu_v_decline_reason ? gpu_v_decline_reason : "none",
                   w3_used_gpu_install, gpu_w3_all, w3_mode);
            fflush(stdout);
        }
        int min_loc[4] = {g_verify_w1_rc, gpu_v_rc, w3_ok, exch_ok};
        int min_all[4] = {0, 0, 0, 0};
        int status_max = 0, status_loc = (int) exch_status;
        long long sum_loc[3] = {(long long) n_dest_loc, pay_loc, w3_verified_nodes};
        long long sum_all[3] = {0, 0, 0};
        MPI_Reduce(min_loc, min_all, 4, MPI_INT, MPI_MIN, 0, MPI_COMM_WORLD);
        MPI_Reduce(&status_loc, &status_max, 1, MPI_INT, MPI_MAX, 0, MPI_COMM_WORLD);
        MPI_Reduce(sum_loc, sum_all, 3, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        if(ThisTask == 0)
        {
            const char *mstr = (w3_mode == 1) ? "GPU-direct" : ((w3_mode == 2) ? "staged-GTL0" : "host-fallback");
            const char *w3_str = (min_all[3] == 0)
                ? ((status_max == (int) LET_OVERFLOW_RETRYABLE) ? "RETRY_OVERFLOW" : "EXCH_ERR")
                : ((min_all[2] == 1) ? "PASS" : "FALLBACK");
            printf("LET_GPU_VERIFY_BITWISE: Wave1=%s(min_rc=%d) Wave2=%s(min_rc=%d, n_dest=%lld, total_pay=%lld) "
                   "Wave3=%s(min_ok=%d, mode=%s, wins=%d, verified_nodes=%lld)\n",
                   (min_all[0] == 1) ? "PASS" : "FALLBACK", min_all[0],
                   (min_all[1] == 1) ? "PASS" : "FALLBACK", min_all[1], sum_all[0], sum_all[1],
                   w3_str, min_all[2], mstr, w3_wins, sum_all[2]);
            fflush(stdout);
        }
    }
#endif

    /* Reclaim streaming buffers only after every MPI operation has completed.
     * Bound idle memory per rank and drop the cache on an allocation failure. */
    const size_t send_pool_cap = 512ULL * 1024 * 1024;
    let_send_pool_bytes = 0;
    for(int r = 0; r < NTask; r++) {
        if(!let_send_pool.empty()) {
            auto &slot = let_send_pool[(size_t) r];
            if(slot.leased) {
                if(send_kinds_per_rank[r]) {slot.kinds = send_kinds_per_rank[r]; send_kinds_per_rank[r] = NULL;}
                if(send_per_rank[r]) {slot.payload = send_per_rank[r]; send_per_rank[r] = NULL;}
                slot.headers = send_hdr_per_rank[r]; send_hdr_per_rank[r] = NULL;
                slot.leased = false;
            }
            const size_t bytes = slot.bytes();
            if(g_let_pack_oom || (exch_status != LET_OK && exch_status != LET_OVERFLOW_RETRYABLE) ||
               bytes > send_pool_cap - let_send_pool_bytes) {slot.release();}
            else {let_send_pool_bytes += bytes;}
        }
        if(send_kinds_per_rank[r]) free(send_kinds_per_rank[r]);
        if(send_per_rank[r]) free(send_per_rank[r]);
        if(send_hdr_per_rank[r]) free(send_hdr_per_rank[r]);
    }
    gizmo_let_wire_reset();   /* end transient wire accounting (high-water kept) */

    /* Cleanup (strict LIFO myfree order) */
    myfree(send_hdr_count);
    myfree(send_units);
    myfree(send_count);
    myfree(send_hdr_per_rank);
    myfree(send_payload_bytes);
    myfree(send_kinds_per_rank);
    myfree(send_per_rank);
    myfree(all_payloads);
    /* Worst-status wins: a send-buffer malloc failure (g_let_pack_oom) is not
     * fixable by a larger foreign arena, so it outranks a retryable overflow. */
    g_let_phase_t[2] = timediff(t_phase_xchg, my_second());
    if(g_let_pack_oom) return LET_PACK_OOM;
#if !(defined(GPU_TREE_PASSES_ON_DEVICE) && GPU_TREE_PASSES_ON_DEVICE)
    /* Wave 3 zero-H2D device install supersedes host-staged decode on GPU builds (both
     * GPU_TREE_PASSES_ON_DEVICE=0 and 1), writing foreign SoA directly on GPU.  Only when
     * falling back to host OpenMP decode do we prefetch foreign SoA pages to HBM. */
    if(!w3_used_gpu_install && exch_status == LET_OK && Numforeignnodes > 0) {
        gpu_gravity_tree_prefetch_foreign_soa(0, Numforeignnodes);
        if(gizmo_controlled_stop_local_reason() != NULL) {exch_status = LET_UNPACK_INTERNAL;}
    }
#endif
    g_let_phase_t[2] = timediff(t_phase_xchg, my_second());   /* the foreign prefetch belongs to the install */
    return exch_status;
}

/* ----------------------------------------------------------------------
 * let_finalize_unredirected_foreign_topleaves
 *
 * LET completeness invariant. After let_run_exchange() (foreign subtrees
 * installed + topleaf redirects done) AND force_exchange_pseudodata_complete()
 * (foreign topleaf moments + N_part populated in the AoS NODE), every foreign
 * topleaf reachable by the GPU gravity walk must be in exactly one of:
 *
 *   (1) redirected -- Nodes[DomainNodeIndex[t]].u.d.nextnode points into the
 *       foreign-node range: an installed LET subtree.  Left untouched.
 *   (2) provably empty -- still pointing into the pseudo range, AND the
 *       foreign topleaf has BOTH zero mass moment AND zero N_part.  Such a
 *       topleaf carries no gravitational moment and no structural payload
 *       (RT/CR/sink/etc. ride on real particles, of which there are none),
 *       so opening it contributes exactly nothing: rewrite nextnode := sibling
 *       (AoS + SoA) so the walk skips it instead of hitting the pseudo.
 *   (3) not shipped because no target here would open it (not in SUBFIND
 *       builds) -- still pointing into the pseudo range, a multi-particle
 *       topleaf with consistent moments (mass > 0 AND N_part > 0).  Left on the
 *       pseudo and marked BITFLAG_SUBTREE_NOT_IMPORTED: the gravity walks read
 *       it as a truncated aggregate (grav_classify_node), and one that opens it records a repairable
 *       import shortfall.  A subtree the walk needed and the owner failed to
 *       ship is therefore caught there, by the repair and, if it persists,
 *       the "still needed after the rebuild" stop.
 *
 * Anything else -- a topleaf still pointing into the pseudo range that fits
 * none of these (a single-particle topleaf, inconsistent moments, or any
 * non-empty one in a SUBFIND build) -- is a LET correctness failure: the CPU
 * gravity export path has been retired.  Abort loudly with full context.
 *
 * mass is the physics criterion; N_part is the structural-invariant guard --
 * a topleaf with N_part>0 must never be silently skipped even if its gravity
 * mass moment is zero, and mass>0 with N_part==0 is an inconsistent moment.
 * Both are transmitted to foreign nodes by force_exchange_pseudodata
 * (forcetree.cc: pack line ~1071, unpack line ~1185).
 *
 * Must be called from force_treebuild() AFTER gpu_scatter_pseudo_to_soa(),
 * before any GPU gravity walk reads the SoA.
 * ---------------------------------------------------------------------- */
extern "C" void let_finalize_unredirected_foreign_topleaves(void)
{
    if(MaxForeignNodes <= 0) return;   /* no foreign-node index range: nothing was imported */

    const long long pseudo_lo = (long long)All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes;
    const long long pseudo_hi = pseudo_lo + NTopleaves;
    int n_patched = 0;
    int first_bad_oor = INT_MAX, first_bad_unred = INT_MAX;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:n_patched) reduction(min:first_bad_oor,first_bad_unred) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopleaves))
#endif
    for(int t = 0; t < NTopleaves; t++)
    {
        if(DomainTask[t] == ThisTask) continue;          /* local topleaf */
        int no = DomainNodeIndex[t];
        if(no < All.TreeNodeIndexBase || no >= All.TreeNodeIndexBase + MaxNodes)
        {
            if(t < first_bad_oor) {first_bad_oor = t;}
            continue;
        }
        /* The not-imported mark is this build's decision alone: cleared here on every foreign top leaf, set below only where
         * the owner deliberately shipped nothing. */
        if(Nodes[no].u.d.bitflags & (1u << BITFLAG_SUBTREE_NOT_IMPORTED))
        {
            Nodes[no].u.d.bitflags &= ~(1u << BITFLAG_SUBTREE_NOT_IMPORTED);
            gpu_set_soa_bitflags(no, Nodes[no].u.d.bitflags);
        }
        const long long nn = Nodes[no].u.d.nextnode;
        if(nn < pseudo_lo || nn >= pseudo_hi) continue;  /* already redirected */

        /* Still pointing at a pseudo. Skip ONLY if provably empty by BOTH
         * the gravity moment and the structural particle count. */
        const double mass  = (double) Nodes[no].u.d.mass;
        const long   npart = Nodes[no].N_part;
        if(mass <= 0.0 && npart == 0)
        {
            Nodes[no].u.d.nextnode = Nodes[no].u.d.sibling;
            gpu_set_soa_nextnode(no, Nodes[no].u.d.sibling);
            n_patched++;
        }
#ifndef SUBFIND
        else if(mass > 0.0 && npart > 0 && (Nodes[no].u.d.bitflags & (1u << BITFLAG_MULTIPLEPARTICLES)))   /* case (3) */
        {
            Nodes[no].u.d.bitflags |= (1u << BITFLAG_SUBTREE_NOT_IMPORTED);
            gpu_set_soa_bitflags(no, Nodes[no].u.d.bitflags);
        }
#endif
        else
        {
            if(t < first_bad_unred) {first_bad_unred = t;}
        }
    }
    if(first_bad_oor < INT_MAX)
    {
        const int t = first_bad_oor;
        printf("LET finalize FATAL: foreign topleaf t=%d owner=%d has out-of-range "
               "DomainNodeIndex=%d (local node range [%d,%d)).\n",
               t, DomainTask[t], DomainNodeIndex[t], All.TreeNodeIndexBase, All.TreeNodeIndexBase + MaxNodes);
        fflush(stdout); endrun(90000063);
    }
    if(first_bad_unred < INT_MAX)
    {
        const int t = first_bad_unred;
        const int no = DomainNodeIndex[t];
        const long long nn = Nodes[no].u.d.nextnode;
        printf("LET finalize FATAL: foreign topleaf t=%d owner_rank=%d node=%d still "
               "unredirected (nextnode=%d in pseudo range) and NOT provably empty: "
               "mass=%g N_part=%ld len=%g sibling=%d. The Locally Essential Tree failed "
               "to ship this subtree (rank=%d)\n",
               t, DomainTask[t], no, (int)nn, (double)Nodes[no].u.d.mass, Nodes[no].N_part,
               (double)Nodes[no].len, Nodes[no].u.d.sibling, ThisTask);
        fflush(stdout); endrun(90000064);
    }
    (void) n_patched;
}

/* ----------------------------------------------------------------------
 * Targeted on-demand LET patch for small shortfalls between rebuilds
 * ---------------------------------------------------------------------- */
static int let_foreign_sender_rank(int abs_idx)
{
    const int off = abs_idx - (All.TreeNodeIndexBase + MaxNodes);
    if(off < 0 || off >= Numforeignnodes) {return -1;}
    for(size_t k = 0; k < g_patch_slot_ranges.size(); k++)
    {
        if(off >= g_patch_slot_ranges[k].begin && off < g_patch_slot_ranges[k].end)
        {
            return g_patch_slot_ranges[k].sender;
        }
    }
    if(g_foreign_slot_prefix.size() == (size_t) NTask + 1 && off < g_foreign_slot_prefix[(size_t) NTask])
    {
        auto it = std::upper_bound(g_foreign_slot_prefix.begin(), g_foreign_slot_prefix.end(), off);
        if(it != g_foreign_slot_prefix.begin())
        {
            int r = (int)((it - g_foreign_slot_prefix.begin()) - 1);
            if(r >= 0 && r < NTask) {return r;}
        }
    }
    return -1;
}

struct LETPatchRequest {
    int foreign_no;
    int remote_id;
    int is_topleaf;
    int _pad;
};

struct LETPatchHeader {
    int foreign_no;
    int wire_offset;
    int count;
    int is_topleaf;
};

static int let_patch_emit_particle_wire(int p_idx, const struct DriftKickTableView &tables, std::vector<struct LETNodeWire> &out)
{
    if(P[p_idx].Ti_current > All.Ti_Current) {return 0;}
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
    const int pa_gravitates = (P[p_idx].GravitatingMass() > 0);
#endif
    moment_particle_src<MyFloat> src;
    let_fill_particle_src(p_idx, &src);
    if(P[p_idx].Ti_current < All.Ti_Current)
    {
        /* Predict particle position, velocity, and (for MFV/boundaries) mass at the walk
         * time using the exact read-only particle motion predictor without mutating P[]/CellP[]. */
        struct particle_motion_prediction motion(P, CellP, p_idx);
        predict_particle_motion(motion, All.Ti_Current, &tables);
        for(int k = 0; k < 3; k++) {src.pos[k] = motion.pos_[k]; src.vel[k] = motion.vel_[k];}
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
        src.mass = pa_gravitates ? motion.mass_ : 0.0;
#else
        src.mass = motion.mass_;
#endif
    }
    struct LETNodeWire w;
    let_emit_particle_leaf_from_src(p_idx, &src, LET_WIRE_EXIT, &w);
    w.node.Ti_current = All.Ti_Current;
    out.push_back(w);
    return 1;
}

static int let_patch_emit_internal_child(int c, const struct DriftKickTableView &tables, std::vector<struct LETNodeWire> &out)
{
    if(c < All.TreeNodeIndexBase || c >= All.TreeNodeIndexBase + MaxNodes) {return 0;}
    if(!(Nodes[c].u.d.bitflags & (1u << BITFLAG_MULTIPLEPARTICLES)))
    {
        const int p = Nodes[c].u.d.nextnode;
        if(p >= 0 && p < All.TreeParticleSlots) {return let_patch_emit_particle_wire(p, tables, out);}
        return 0;
    }
    struct LETNodeWire w;
    memset(&w, 0, sizeof(w));
    w.remote_id = c;
    w.leaf_tag = LET_LEAF_TAG_TRUNCATED_AGGREGATE;
    w.node = Nodes[c];
#ifdef STELLAR_DILATION_LOCAL_FRAME
    if(!(w.node.u.d.bitflags & (1u << BITFLAG_INTERNAL_TOPLEVEL)) &&
       NODE_TYPE_PRESENCE(w.node.u.d.bitflags) == (1u << 4)) {
        w.node.u.d.bitflags |= (1u << BITFLAG_PURE_TYPE4_NODE);
    }
#endif
    w.node.u.d.bitflags &= ~BITFLAG_TYPEPRESENT_MASK;
    w.extnode = Extnodes[c];
    if(w.node.u.d.bitflags & (1u << BITFLAG_NODEHASBEENKICKED))
    {
        /* Fold a pending kick only when the node is strictly behind the walk time;
         * at node_ti == All.Ti_Current, walks keep the pre-kick velocity for jerk
         * and sink dynamical friction, so fall back to full rebuild. */
        if(w.extnode.Ti_lastkicked != w.node.Ti_current || w.node.Ti_current == All.Ti_Current) {return 0;}
        const node_motion_in_arrays mnode = {&w.node, &w.extnode, 0};
        node_motion_fold_kick(mnode);
        w.node.u.d.bitflags &= ~(1u << BITFLAG_NODEHASBEENKICKED);
    }
    w.extnode.dp = Vec3<MyFloat>{0, 0, 0};
    w.extnode.Flag = 0;
    w.node.u.d.sibling = LET_WIRE_EXIT;
    w.node.u.d.nextnode = LET_WIRE_EXIT;
    w.node.u.d.father = -1;
    out.push_back(w);
    return 1;
}

extern "C" int let_patch_shortfalls(long long *nodes_added_global_out, long long *roots_patched_global_out)
{
    if(nodes_added_global_out) {*nodes_added_global_out = 0;}
    if(roots_patched_global_out) {*roots_patched_global_out = 0;}
    if(NTask <= 1) {return 0;}

    struct gpu_gravity_tree_soa_t *mirror = gpu_gravity_tree_soa();
    int local_ok = (MaxForeignNodes > 0 && mirror && mirror->center) ? 1 : 0;

    int local_nodes[512];
    int overflow = 0;
    const int n_local = gravity_get_incomplete_import_nodes(local_nodes, 512, &overflow);
    if(overflow || (gravity_incomplete_import_count() > 0 && n_local == 0)) {local_ok = 0;}

    std::vector<std::vector<struct LETPatchRequest>> req_by_sender;
    std::vector<int> req_scnt, req_rcnt, req_sdis, req_rdis;
    try
    {
        req_by_sender.resize((size_t) NTask);
        req_scnt.assign((size_t) NTask, 0);
        req_rcnt.assign((size_t) NTask, 0);
        req_sdis.assign((size_t) NTask, 0);
        req_rdis.assign((size_t) NTask, 0);
        if(local_ok)
        {
            for(int k = 0; k < n_local; k++)
            {
                const int no = local_nodes[k];
                if(no >= All.TreeNodeIndexBase + MaxNodes && no < All.TreeNodeIndexBase + MaxNodes + Numforeignnodes)
                {
                    const int foff = no - (All.TreeNodeIndexBase + MaxNodes);
                    if(!ForeignLeafTag || ForeignLeafTag[foff] != LET_LEAF_TAG_TRUNCATED_AGGREGATE) {local_ok = 0; break;}
                    const int sender = let_foreign_sender_rank(no);
                    const int rid = (foff < (int) g_foreign_remote_id.size()) ? g_foreign_remote_id[(size_t) foff] : INT_MIN;
                    if(sender < 0 || sender >= NTask || sender == ThisTask || rid == INT_MIN) {local_ok = 0; break;}
                    /* rid belongs to the sender's tree arena; the owning rank validates its upper bound
                     * against its own MaxNodes when fulfilling the request below. */
                    if(rid >= 0 && rid < All.TreeNodeIndexBase) {local_ok = 0; break;}
                    struct LETPatchRequest req = {no, rid, 0, 0};
                    req_by_sender[(size_t) sender].push_back(req);
                }
                else if(no >= All.TreeNodeIndexBase && no < All.TreeNodeIndexBase + MaxNodes
                        && (Nodes[no].u.d.bitflags & (1u << BITFLAG_SUBTREE_NOT_IMPORTED)))
                {
                    /* O(1) node-to-topleaf lookup cached per treebuild generation (built lazily on first
                     * top-leaf shortfall so normal steps pay zero overhead). */
                    static long g_tl_lookup_gen = -1;
                    static std::vector<int> g_node_to_topleaf;
                    const long cur_gen = force_treebuild_generation();
                    if(g_tl_lookup_gen != cur_gen || (int) g_node_to_topleaf.size() < NTopnodes)
                    {
                        g_node_to_topleaf.assign((size_t)(NTopnodes > 0 ? NTopnodes : 1), -1);
                        for(int t = 0; t < NTopleaves; t++)
                        {
                            const int off = DomainNodeIndex[t] - All.TreeNodeIndexBase;
                            if(off >= 0 && off < NTopnodes) {g_node_to_topleaf[(size_t) off] = t;}
                        }
                        g_tl_lookup_gen = cur_gen;
                    }
                    const int off = no - All.TreeNodeIndexBase;
                    const int found_tl = (off >= 0 && off < (int) g_node_to_topleaf.size()) ? g_node_to_topleaf[(size_t) off] : -1;
                    if(found_tl < 0 || DomainTask[found_tl] < 0 || DomainTask[found_tl] >= NTask || DomainTask[found_tl] == ThisTask)
                    {
                        local_ok = 0; break;
                    }
                    struct LETPatchRequest req = {no, found_tl, 1, 0};
                    req_by_sender[(size_t) DomainTask[found_tl]].push_back(req);
                }
                else
                {
                    local_ok = 0; break;
                }
            }
        }
    }
    catch(const std::bad_alloc &)
    {
        local_ok = 0;
    }

    int global_ok = 0;
    MPI_Allreduce(&local_ok, &global_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!global_ok) {return 0;}

    /* Exchange patch request counts */
    int req_stot = 0, req_rtot = 0;
    for(int r = 0; r < NTask; r++) {req_scnt[(size_t) r] = (int) req_by_sender[(size_t) r].size(); req_sdis[(size_t) r] = req_stot; req_stot += req_scnt[(size_t) r];}
    MPI_Alltoall(req_scnt.data(), 1, MPI_INT, req_rcnt.data(), 1, MPI_INT, MPI_COMM_WORLD);
    for(int r = 0; r < NTask; r++) {req_rdis[(size_t) r] = req_rtot; req_rtot += req_rcnt[(size_t) r];}

    /* Pre-allocate request exchange buffers and reply containers before collective Alltoallv. */
    std::vector<struct LETPatchRequest> req_sbuf, req_rbuf;
    std::vector<std::vector<struct LETNodeWire>> reply_wires;
    std::vector<std::vector<struct LETPatchHeader>> reply_hdrs;
    std::vector<int> w_scnt, w_rcnt, w_sdis, w_rdis;
    std::vector<int> h_scnt, h_rcnt, h_sdis, h_rdis;
    std::vector<MPI_Request> req_p2p_reqs;
    int req_buf_ok = 1;
    const uint64_t req_nreqs = gizmo_mpi_alltoallv_p2p_req_count(
        req_scnt.data(), req_rcnt.data(), sizeof(struct LETPatchRequest), MPI_COMM_WORLD);
    if(req_nreqs > (uint64_t) INT_MAX) {req_buf_ok = 0;}
    if(req_buf_ok)
    {
        try
        {
            req_sbuf.resize((size_t)(req_stot > 0 ? req_stot : 1));
            req_rbuf.resize((size_t)(req_rtot > 0 ? req_rtot : 1));
            req_p2p_reqs.resize((size_t) req_nreqs);
            reply_wires.resize((size_t) NTask);
            reply_hdrs.resize((size_t) NTask);
            w_scnt.assign((size_t) NTask, 0); w_rcnt.assign((size_t) NTask, 0);
            w_sdis.assign((size_t) NTask, 0); w_rdis.assign((size_t) NTask, 0);
            h_scnt.assign((size_t) NTask, 0); h_rcnt.assign((size_t) NTask, 0);
            h_sdis.assign((size_t) NTask, 0); h_rdis.assign((size_t) NTask, 0);
        }
        catch(const std::bad_alloc &)
        {
            req_buf_ok = 0;
        }
    }
    MPI_Allreduce(&req_buf_ok, &global_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!global_ok) {return 0;}

    for(int r = 0; r < NTask; r++)
    {
        if(req_scnt[(size_t) r] > 0)
        {
            memcpy(&req_sbuf[(size_t) req_sdis[(size_t) r]], req_by_sender[(size_t) r].data(),
                   (size_t) req_scnt[(size_t) r] * sizeof(struct LETPatchRequest));
        }
    }
    gizmo_mpi_alltoallv_p2p_with_reqs(req_sbuf.data(), req_scnt.data(), req_sdis.data(),
                                      req_rbuf.data(), req_rcnt.data(), req_rdis.data(),
                                      sizeof(struct LETPatchRequest), MPI_COMM_WORLD,
                                      req_p2p_reqs.data(), req_p2p_reqs.size());

    /* Fulfill each incoming request on the owning rank */
    const struct DriftKickTableView patch_tables = drift_kick_table_view_host();
    const int max_wires_per_sender = 8192;
    int sender_ok = 1;
    int sender_total_wires = 0;
    try
    {
        for(int r = 0; r < NTask && sender_ok; r++)
        {
            for(int q = 0; q < req_rcnt[(size_t) r] && sender_ok; q++)
            {
                const struct LETPatchRequest &req = req_rbuf[(size_t)(req_rdis[(size_t) r] + q)];
                auto &wvec = reply_wires[(size_t) r];
                const int base_off = (int) wvec.size();
                std::vector<struct LETNodeWire> sub;

                if(!req.is_topleaf && req.remote_id < 0)
                {
#if TREE_LEAF_BUCKET_SIZE > 1
                    /* Reject cached particle-head bucket ids if particle slots were rearranged
                     * in place (MAINTAIN_TREE_IN_REARRANGE) after this LET was exported. */
                    if(g_let_slot_rearrange_epoch != g_let_export_slot_epoch) {sender_ok = 0; break;}
                    const int head = -1 - req.remote_id;
                    if(head < 0 || head >= All.TreeParticleSlots) {sender_ok = 0; break;}
                    const int parent = Father[head];
                    if(parent < All.TreeNodeIndexBase || parent >= All.TreeNodeIndexBase + MaxNodes) {sender_ok = 0; break;}
                    int slot = -1, boundary = -1;
                    int member_idx[TREE_LEAF_BUCKET_SIZE];
                    const int nm = let_bucket_members(parent, head, Nodes[parent].u.d.sibling, &slot, &boundary, member_idx);
                    if(nm < 1 || sender_total_wires + nm > max_wires_per_sender) {sender_ok = 0; break;}
                    for(int m = 0; m < nm; m++) {if(!let_patch_emit_particle_wire(member_idx[m], patch_tables, sub)) {sender_ok = 0; break;}}
#else
                    sender_ok = 0; break;
#endif
                }
                else
                {
                    const int no = req.is_topleaf
                        ? ((req.remote_id >= 0 && req.remote_id < NTopleaves) ? DomainNodeIndex[req.remote_id] : -1)
                        : req.remote_id;
                    if(no < All.TreeNodeIndexBase || no >= All.TreeNodeIndexBase + MaxNodes) {sender_ok = 0; break;}
                    const int sib_term = Nodes[no].u.d.sibling;
                    int child = Nodes[no].u.d.nextnode;
                    if(child < 0 || child == sib_term) {sender_ok = 0; break;}
                    while(child != sib_term && child >= 0)
                    {
                        if(child < All.TreeParticleSlots)
                        {
#if TREE_LEAF_BUCKET_SIZE > 1
                            int slot = -1, boundary = -1;
                            int member_idx[TREE_LEAF_BUCKET_SIZE];
                            const int nm = let_bucket_members(no, child, sib_term, &slot, &boundary, member_idx);
                            if(nm < 0) {sender_ok = 0; break;}
                            if(nm >= 2)
                            {
                                if(sender_total_wires + (int) sub.size() + nm > max_wires_per_sender) {sender_ok = 0; break;}
                                for(int m = 0; m < nm; m++) {if(!let_patch_emit_particle_wire(member_idx[m], patch_tables, sub)) {sender_ok = 0; break;}}
                                if(!sender_ok) {break;}
                                child = boundary;
                                continue;
                            }
#endif
                            if(!let_patch_emit_particle_wire(child, patch_tables, sub)) {sender_ok = 0; break;}
                            child = Nextnode[child];
                        }
                        else if(child >= All.TreeNodeIndexBase && child < All.TreeNodeIndexBase + MaxNodes)
                        {
                            if(!let_patch_emit_internal_child(child, patch_tables, sub)) {sender_ok = 0; break;}
                            child = Nodes[child].u.d.sibling;
                        }
                        else
                        {
                            /* Pseudo or foreign child: cannot patch cleanly; fall back to full rebuild */
                            sender_ok = 0; break;
                        }
                        if(sender_total_wires + (int) sub.size() > max_wires_per_sender) {sender_ok = 0; break;}
                    }
                }

                if(!sender_ok || sub.empty()) {sender_ok = 0; break;}
                /* Chain direct children in relative wire indices [0 .. count-1], last exits with LET_WIRE_EXIT */
                const int nsub = (int) sub.size();
                for(int k = 0; k < nsub; k++)
                {
                    const int next_sib = (k + 1 < nsub) ? (k + 1) : LET_WIRE_EXIT;
                    sub[(size_t) k].node.u.d.sibling = next_sib;
                    sub[(size_t) k].node.u.d.nextnode = next_sib;
                    wvec.push_back(sub[(size_t) k]);
                }
                sender_total_wires += nsub;
                struct LETPatchHeader hdr = {req.foreign_no, base_off, nsub, req.is_topleaf};
                reply_hdrs[(size_t) r].push_back(hdr);
            }
        }
    }
    catch(const std::bad_alloc &)
    {
        sender_ok = 0;
    }

    MPI_Allreduce(&sender_ok, &global_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!global_ok) {return 0;}
    if(sender_total_wires > 0) {gpu_particles_arena_invalidate();}

    /* Exchange reply counts (wires + headers), verify foreign headroom and pre-allocate all
     * transport + install-time storage collectively before mutating any tree link. */
    int w_stot = 0, w_rtot = 0, h_stot = 0, h_rtot = 0;
    for(int r = 0; r < NTask; r++)
    {
        w_scnt[(size_t) r] = (int) reply_wires[(size_t) r].size(); w_sdis[(size_t) r] = w_stot; w_stot += w_scnt[(size_t) r];
        h_scnt[(size_t) r] = (int) reply_hdrs[(size_t) r].size();  h_sdis[(size_t) r] = h_stot; h_stot += h_scnt[(size_t) r];
    }
    MPI_Alltoall(w_scnt.data(), 1, MPI_INT, w_rcnt.data(), 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Alltoall(h_scnt.data(), 1, MPI_INT, h_rcnt.data(), 1, MPI_INT, MPI_COMM_WORLD);
    int recv_nonempty_senders = 0;
    for(int r = 0; r < NTask; r++)
    {
        w_rdis[(size_t) r] = w_rtot; w_rtot += w_rcnt[(size_t) r];
        h_rdis[(size_t) r] = h_rtot; h_rtot += h_rcnt[(size_t) r];
        if(w_rcnt[(size_t) r] > 0 && h_rcnt[(size_t) r] > 0) {recv_nonempty_senders++;}
    }

    int room_ok = 1;
    if(w_rtot > 0)
    {
        room_ok = (ForeignLeafTag && mirror->foreign_leaf_tag
                   && (long long) Numforeignnodes + (long long) w_rtot <= (long long) AllocatedForeignNodes
                   && (long long) MaxNodes + (long long) Numforeignnodes + (long long) w_rtot <= (long long) gpu_gravity_tree_capacity()
                   && (long long) Numforeignnodes + (long long) w_rtot <= (long long) mirror->foreign_leaf_cap) ? 1 : 0;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
        if(Numforeignnodes + w_rtot > ForeignLeafIDCap) {room_ok = 0;}
#endif
    }
    std::vector<struct LETNodeWire> w_sbuf, w_rbuf;
    std::vector<struct LETPatchHeader> h_sbuf, h_rbuf;
    std::vector<MPI_Request> reply_p2p_reqs;
    if(room_ok)
    {
        const uint64_t w_nreqs = gizmo_mpi_alltoallv_p2p_req_count(
            w_scnt.data(), w_rcnt.data(), sizeof(struct LETNodeWire), MPI_COMM_WORLD);
        const uint64_t h_nreqs = gizmo_mpi_alltoallv_p2p_req_count(
            h_scnt.data(), h_rcnt.data(), sizeof(struct LETPatchHeader), MPI_COMM_WORLD);
        const uint64_t max_nreqs = (w_nreqs > h_nreqs) ? w_nreqs : h_nreqs;
        if(max_nreqs > (uint64_t) INT_MAX)
        {
            room_ok = 0;
        }
        else
        {
            try
            {
                w_sbuf.resize((size_t)(w_stot > 0 ? w_stot : 1));
                w_rbuf.resize((size_t)(w_rtot > 0 ? w_rtot : 1));
                h_sbuf.resize((size_t)(h_stot > 0 ? h_stot : 1));
                h_rbuf.resize((size_t)(h_rtot > 0 ? h_rtot : 1));
                reply_p2p_reqs.resize((size_t) max_nreqs);
                g_patch_slot_ranges.reserve(g_patch_slot_ranges.size() + (size_t) recv_nonempty_senders);
            }
            catch(const std::bad_alloc &)
            {
                room_ok = 0;
            }
        }
    }
    MPI_Allreduce(&room_ok, &global_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!global_ok) {return 0;}

    /* Exchange reply headers and wire payloads (no allocations below this line). */
    for(int r = 0; r < NTask; r++)
    {
        if(w_scnt[(size_t) r] > 0)
        {
            memcpy(&w_sbuf[(size_t) w_sdis[(size_t) r]], reply_wires[(size_t) r].data(),
                   (size_t) w_scnt[(size_t) r] * sizeof(struct LETNodeWire));
        }
        if(h_scnt[(size_t) r] > 0)
        {
            memcpy(&h_sbuf[(size_t) h_sdis[(size_t) r]], reply_hdrs[(size_t) r].data(),
                   (size_t) h_scnt[(size_t) r] * sizeof(struct LETPatchHeader));
        }
    }
    gizmo_mpi_alltoallv_p2p_with_reqs(w_sbuf.data(), w_scnt.data(), w_sdis.data(),
                                      w_rbuf.data(), w_rcnt.data(), w_rdis.data(),
                                      sizeof(struct LETNodeWire), MPI_COMM_WORLD,
                                      reply_p2p_reqs.data(), reply_p2p_reqs.size());
    gizmo_mpi_alltoallv_p2p_with_reqs(h_sbuf.data(), h_scnt.data(), h_sdis.data(),
                                      h_rbuf.data(), h_rcnt.data(), h_rdis.data(),
                                      sizeof(struct LETPatchHeader), MPI_COMM_WORLD,
                                      reply_p2p_reqs.data(), reply_p2p_reqs.size());

    /* Install patched children in place into existing foreign headroom */
    let_install_sink sink = {mirror};
    for(int r = 0; r < NTask; r++)
    {
        const int rwc = w_rcnt[(size_t) r];
        const int rhc = h_rcnt[(size_t) r];
        if(rwc == 0 || rhc == 0) {continue;}
        const int slot_start_off = Numforeignnodes;
        const int sender_slot_base = All.TreeNodeIndexBase + MaxNodes + slot_start_off;
        for(int hh = 0; hh < rhc; hh++)
        {
            const struct LETPatchHeader &h = h_rbuf[(size_t)(h_rdis[(size_t) r] + hh)];
            const int exit_to = Nodes[h.foreign_no].u.d.sibling;
            const int sub_base = sender_slot_base + h.wire_offset;
            for(int k = 0; k < h.count; k++)
            {
                struct LETNodeWire rec = w_rbuf[(size_t)(w_rdis[(size_t) r] + h.wire_offset + k)];
                rec.node.u.d.sibling  = (rec.node.u.d.sibling  == LET_WIRE_EXIT) ? exit_to : (sub_base + rec.node.u.d.sibling);
                rec.node.u.d.nextnode = (rec.node.u.d.nextnode == LET_WIRE_EXIT) ? exit_to : (sub_base + rec.node.u.d.nextnode);
                sink.put(sub_base + k, rec);
            }
            Nodes[h.foreign_no].u.d.nextnode = sub_base;
            gpu_set_soa_nextnode(h.foreign_no, sub_base);
            if(h.is_topleaf)
            {
                Nodes[h.foreign_no].u.d.bitflags &= ~(1u << BITFLAG_SUBTREE_NOT_IMPORTED);
                gpu_set_soa_bitflags(h.foreign_no, Nodes[h.foreign_no].u.d.bitflags);
            }
            else
            {
                const int foff = h.foreign_no - (All.TreeNodeIndexBase + MaxNodes);
                ForeignLeafTag[foff] = LET_LEAF_TAG_NODE;
                gpu_set_soa_foreign_leaf_tag(h.foreign_no, LET_LEAF_TAG_NODE);
            }
        }
        struct LETPatchSlotRange range = {slot_start_off, slot_start_off + rwc, r};
        g_patch_slot_ranges.push_back(range);
        Numforeignnodes += rwc;
        if((long long) Numforeignnodes > Numforeignnodes_highwater) {Numforeignnodes_highwater = Numforeignnodes;}
    }
#if !(defined(GPU_TREE_PASSES_ON_DEVICE) && GPU_TREE_PASSES_ON_DEVICE)
    if(w_rtot > 0 && Numforeignnodes >= w_rtot) {
        gpu_gravity_tree_prefetch_foreign_soa(Numforeignnodes - w_rtot, w_rtot);
    }
#endif

    long long patch_local[2] = {(long long) w_rtot, (long long) h_rtot};
    long long patch_global[2] = {0, 0};
    MPI_Allreduce(patch_local, patch_global, 2, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    if(nodes_added_global_out) {*nodes_added_global_out = patch_global[0];}
    if(roots_patched_global_out) {*roots_patched_global_out = patch_global[1];}
#if !(defined(GPU_TREE_PASSES_ON_DEVICE) && GPU_TREE_PASSES_ON_DEVICE)
    gizmo_exit_bad_stop_if_requested("let_patch_shortfalls:prefetch");
#endif
    return 1;
}

