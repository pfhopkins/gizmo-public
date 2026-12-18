/* Source-reach map: exact routing of SYMMETRIC queries to remote top leaves (see source_reach_map.h). */

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <climits>
#include <cmath>
#include <chrono>
#include <vector>
#include <new>
#include <algorithm>
#include <atomic>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../core/timestep_functions.h"   /* aggregate_radius_bound */
#include "../gravity/forcetree.h"         /* force_hmax_per_type_particle_radius, tree_lifetime_drift */
#include "../system/mpi_alltoallv_typed.h" /* gizmo_mpi_alltoallv_p2p */
#include "ghost_exchange_functions.h"     /* gx_extended_overlap_wrap_and_test, gx_extended_wrapped_separation */
#include "ghost_symlist_lifecycle.h"      /* gizmo_ghost_safety_factor */
#include "mode_b_local_walker.h"          /* ModeBTopleafMap */
#include "source_reach_map.h"

namespace {

/* What the owner of top leaf T tells the owner of top leaf U: the members of T that may reach U's cube before the tree
 * is rebuilt -- a box of their positions at the build, as offsets from T's (fixed) centre rounded outward, and their
 * largest radius per type at the build, rounded up (-1 = no such member). */
struct SourceReachEntry {
    int t_leaf, u_leaf;
    float lo[3], hi[3];
    float reach[6];
};

/* One of this rank's top leaves, as a query's leaf U: its cube at the build and the lists other ranks sent for it. */
struct OwnLeaf {
    int leaf;
    float half_len;
    long long recv_first, recv_end;
};

int g_valid = 0;
/* Demand gate.  Every decision is rank-uniform (taken from vote results); only the local timings differ per rank. */
int g_wanted = 0;                 /* the map is to be built */
integertime g_tree_ti = -1;       /* armed at a tree build or moment refresh; -1 after a failed build, invalidate, or stale check */
int g_tree_usable = 0;            /* that build's usable flag */
double g_t_tree0 = -1;                           /* local wall clock: start of the current tree build */
long g_last_tree_gen = -1;                       /* force_treebuild_generation() of the tree whose account is open (rank-uniform) */
double g_tb_local = 0, g_b_local = -1;           /* local: last tree build time; map build time summed over the last mapped tree (-1: never built) */
double g_tb_all = 0;                             /* the slowest rank's tree build time, from the last discovery vote */
double g_E_tree = 0;              /* corridor imbalance (slowest - fastest rank) summed over the current tree so far */
int g_n_tree = 0;                 /* the symmetric discoveries in that sum */
int g_map_this_tree = 0;          /* the current tree has a map */
double g_E_off_last = 0;          /* that sum over the last tree, or tree part, without a map */
int g_n_off_last = 0;             /* its discoveries */
double g_E_nogain = -1;           /* the unmapped imbalance at which the map last proved not worth its cost */
double g_B_all = -1;              /* the map's build cost, slowest rank (-1: never built) */
double g_e_fresh = -1;            /* corridor imbalance of the first discovery on the current map (-1: none yet) */
double g_q_fresh = 0;             /* that discovery's largest per-rank query count */
int g_cur_censored = 0;           /* the current tree's no-map imbalance includes a stopped cold call (a lower bound) */
int g_off_censored = 0;           /* the no-map baseline in g_E_off_last is such a lower bound */
int g_cur_vol_censored = 0;       /* the current tree's cold call aborted early on envelope volume before Alltoallv */
int g_off_vol_censored = 0;       /* g_E_off_last came from a volume-aborted probe (never use as measured off-rate) */
int g_vol_censored_nogain_trees = 0; /* consecutive mapped trees with !(saved > g_B_all) under a volume-censored baseline */
int g_vol_censored_release_backoff = 2; /* mapped trees before releasing a volume-censored latch; doubles up to 16 on repeat flood */
double g_E_decay = 0;             /* imbalance above that, summed since: the map's decay, to set against a rebuild */
integertime g_build_ti = 0;
double g_lifetime_drift = 0.0;    /* undilated drift factor over the tree's expected lifetime, from the build */
double g_scale_max = 1.0;         /* the largest j-side reach scale the lists cover */
std::vector<float> g_widen_allowed, g_growth_allowed;   /* per top leaf: motion and growth (divVmax x drift) the build allowed for */
std::vector<unsigned char> g_stale;                      /* per top leaf */
int g_stale_count = 0;                                   /* count of stale leaves on this rank (atomic) */
long g_build_hmax_gen = -1;                              /* force_hmax_refresh_generation() when current map was built */
int g_b_dirty = 0;                                       /* 1 if g_b_local changed since last g_B_all sync (rank-uniform) */
int g_unused_mapped_trees = 0;                           /* consecutive mapped trees with zero symmetric discoveries (rank-uniform) */
constexpr long long SRM_STALE_REFRESH_INV_FRAC = 20;     /* defensive refresh at >= 5% stale top leaves (if built pre-density) */
constexpr long long SRM_STALE_REFRESH_ACTIVE_INV_FRAC = 20; /* ...and >= 5% of All.TotNumPart active globally */
/* Build guards (engineering limits, not bounds): a leaf whose lists would go to more leaves than this is left on the node
 * bound on every rank; a rank listing more entries than this in total, or still listing after a multiple of the tree build
 * time when the map was turned on by a volume-stopped probe, fails the build (the map is then off until it is shown to pay). */
constexpr long long SRM_BUILD_MAX_DESTS_PER_LEAF = 8192;
constexpr long long SRM_MAX_ENTRIES_PER_RANK = 1LL << 25;
constexpr long long SRM_MAX_BATCH_WORK = 1LL << 23;       /* cap staged candidate pairs per batch (~320 MB) before collective fail */
constexpr size_t SRM_WORK_CHUNK = 1u << 20;               /* flatten/evaluate <= 1M work items per chunk (~40 MB) to avoid 2x peak */
struct TopTreeWalkNode {
    double center[3];
    double half_len;
    float  half_enclose;
    int    leaf;
    int    next_rel;
    int    sib_rel;
};
std::vector<float> g_top_enclose;                        /* per top-level node: half side of a cube on its centre holding every leaf below at the build */
std::vector<TopTreeWalkNode> g_top_walk;                 /* host-RAM snapshot of replicated top-level tree for build_own_lists() */
double g_root_build_half_len = 0.0;                      /* build-time root half-length retained after g_top_walk is released */
std::vector<SourceReachEntry> g_recv;                   /* lists for this rank's leaves U, sorted by (U, T) */
std::vector<float> g_covered;                            /* per particle slot: its radius at the build, rounded down; -1 = not a member then */
std::vector<OwnLeaf> g_own;                              /* sorted by leaf */
std::vector<int> g_leaf_to_own_slot;                     /* O(1) map leaf -> index in g_own (-1 if not owned) */
const ModeBTopleafMap *g_map = nullptr;
integertime g_now_ti = -1;
double g_now_drift = 0.0;
uint64_t g_build_gen = 1;
uint64_t g_stale_epoch = 1;

struct SplitPrepCache {
    SourceReachSplitPrep prep;
    uint64_t build_gen = 0;
    uint64_t stale_epoch = 0;
    uint64_t bound_epoch = 0;
    integertime ti_now = -1;
    unsigned int type_mask = 0;
    double j_reach_scale = -1.0;
    int valid = 0;
};
SplitPrepCache g_split_prep_cache;

/* Room the lists leave for a member's radius to rise other than by drift (the density update sets a new one at the time of the
 * build): a member is listed as if its radius were this factor larger, so a rise within it keeps the map valid.  Larger lists
 * cost envelopes; a rise beyond it turns the member's leaf to the node bound until the next build.  The value is a measured
 * performance choice, not a bound: on the fire and nuclear-zoom test problems all but ~1 in 50,000 post-density radii stay
 * within 10% of their value at the build (most within 1%), and 1.25 bought fewer stale leaves at more envelopes. */
const double SOURCE_REACH_RADIUS_MARGIN = 1.1;

/* Per-leaf drift allowance caps (measured performance choices, not correctness bounds): on long-lived
 * trees with high-divVmax nuclear leaves, uncapped divVmax * g_lifetime_drift clips grown_radius() to
 * All.MaxKernelRadius, causing O(NTopleaves) full-box scans in build_own_lists() (7-8 s on 64-1024 GPUs
 * in caar_x8 / caar_x128). Capping widen at 4x the leaf side and growth at 2.0 keeps build_own_lists()
 * O(0.1-0.5 s) while covering >99% of normal top-leaf drift; any fast leaf that later exceeds its cap
 * automatically falls back to the exact node bound in source_reach_map_verdict(). */
const double SOURCE_REACH_MAX_WIDEN_LEAF_MULT = 4.0;
const double SOURCE_REACH_MAX_GROWTH_ALLOWANCE = 2.0;

/* A separation brought to its nearest periodic image on every periodic axis, however many box lengths it spans.  The wrap
 * macros shift by one box length, which is enough between two points of the box; a top-level cube's centre can lie further
 * out (the tree's cube spans the longest side of a long box, and twice the box under RANDOMIZE_GRAVTREE), so every
 * separation the map tests comes through here before the shared overlap predicates wrap it.  The map is off in a shearing
 * box.  Inside the box (every separation of a cubic periodic box) this is the single wrap the predicates make anyway. */
inline void nearest_image(double &dx, double &dy, double &dz)
{
#if !(defined(BOX_SHEARING) && (BOX_SHEARING > 1))
    NEAREST_XYZ(dx, dy, dz, 1);
    double wx = dx, wy = dy, wz = dz;
    NEAREST_XYZ(wx, wy, wz, 1);   /* zero divisions/nearbyint inside [-1.5*L, 1.5*L]; exact for multi-box spans */
    if(__builtin_expect(wx != dx, 0)) {dx -= boxSize_X * nearbyint(dx / boxSize_X);}
    if(__builtin_expect(wy != dy, 0)) {dy -= boxSize_Y * nearbyint(dy / boxSize_Y);}
    if(__builtin_expect(wz != dz, 0)) {dz -= boxSize_Z * nearbyint(dz / boxSize_Z);}
#else
    (void) dx; (void) dy; (void) dz;
#endif
}

/* Thread-local bounded chunk reservation over a shared atomic hard cap: reduces cross-core
 * atomic contention by 256x while strictly preserving `total <= limit` with zero overshoot
 * and refunding unused remainder on scope exit. */
struct SrmAtomicBudgetPool {
    std::atomic<long long> &used;
    long long limit;
    long long local_rem = 0;
    static constexpr long long CHUNK = 256;
    SrmAtomicBudgetPool(std::atomic<long long> &u, long long lim) : used(u), limit(lim) {}
    inline bool take_one(void)
    {
        if(__builtin_expect(local_rem > 0, 1)) { local_rem--; return true; }
        long long cur = used.load(std::memory_order_relaxed);
        while(cur < limit) {
            const long long avail = limit - cur;
            const long long grab = (avail < CHUNK) ? avail : CHUNK;
            if(used.compare_exchange_weak(cur, cur + grab, std::memory_order_relaxed, std::memory_order_relaxed)) {
                local_rem = grab - 1;
                return true;
            }
        }
        return false;
    }
    ~SrmAtomicBudgetPool()
    {
        if(local_rem > 0) { used.fetch_sub(local_rem, std::memory_order_relaxed); }
    }
};

struct alignas(64) SrmLeafDestState {
    long long dests;
    int aborted;
};
inline int map_overlap(double dx, double dy, double dz, double hwx, double hwy, double hwz, double R)
{
    /* gx_extended_overlap_wrap_and_test wraps any separation in [-1.5*L, 1.5*L] via NEAREST_XYZ;
     * only call multi-box nearest_image() when a separation exceeds one full box length. */
#if !(defined(BOX_SHEARING) && (BOX_SHEARING > 1))
    if(__builtin_expect(fabs(dx) > boxSize_X || fabs(dy) > boxSize_Y || fabs(dz) > boxSize_Z, 0)) {
        nearest_image(dx, dy, dz);
    }
#endif
    return gx_extended_overlap_wrap_and_test(dx, dy, dz, hwx, hwy, hwz, R);
}
inline void map_separation(double dx, double dy, double dz, double hwx, double *ax, double *ay, double *az)
{
#if !(defined(BOX_SHEARING) && (BOX_SHEARING > 1))
    if(__builtin_expect(fabs(dx) > boxSize_X || fabs(dy) > boxSize_Y || fabs(dz) > boxSize_Z, 0)) {
        nearest_image(dx, dy, dz);
    }
#endif
    gx_extended_wrapped_separation(dx, dy, dz, hwx, ax, ay, az);
}
inline double wall_seconds(void) {return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}

inline float float_at_or_above(double x) {float f = (float) x; return ((double) f >= x) ? f : nextafterf(f, INFINITY);}
inline float float_at_or_below(double x) {float f = (float) x; return ((double) f <= x) ? f : nextafterf(f, -INFINITY);}
/* A node bound another thread of the post-density update may be raising. */
template <class T> inline double load_relaxed(const T *p) {T v; __atomic_load(p, &v, __ATOMIC_RELAXED); return (double) v;}

/* The radius a member of radius h may reach after growth `growth` (divVmax times drift), or -1 if it cannot be bounded. */
inline double grown_radius(double h, double growth)
{
    int invalid = 0;
    const double r = aggregate_radius_bound(h, growth, 1.0, (double) All.MaxKernelRadius, &invalid);
    return invalid ? -1.0 : r;
}

/* Shared member-box overlap test for a received SourceReachEntry (SSOT between source_reach_map_verdict
 * and source_reach_map_collect_j_side): returns 1 if the entry's widened member box overlaps (pos, j_reach_scale*grown),
 * 0 if disjoint or no requested type is present, or -1 if grown_radius failed (caller falls back to node bound). */
inline int source_reach_entry_overlaps(const SourceReachEntry &e, const double center[3],
                                       double widen, double growth, const double pos[3],
                                       unsigned int type_mask, double j_reach_scale)
{
    double reach = -1.0;
    for(int t = 0; t < 6; t++) {if((type_mask & (1u << t)) && (double) e.reach[t] > reach) {reach = (double) e.reach[t];}}
    if(reach < 0.0) {return 0;}
    const double grown = grown_radius(reach, growth);
    if(!(grown >= 0.0)) {return -1;}
    double cc[3], hw[3];
    for(int k = 0; k < 3; k++) {
        cc[k] = center[k] + 0.5 * ((double) e.lo[k] + (double) e.hi[k]) - pos[k];
        hw[k] = 0.5 * ((double) e.hi[k] - (double) e.lo[k]) + widen;
        hw[k] += 1.0e-12 * (fabs(center[k]) + hw[k]);   /* the box is re-formed in double from float offsets: round outward */
    }
    return map_overlap(cc[0], cc[1], cc[2], hw[0], hw[1], hw[2], j_reach_scale * grown) ? 1 : 0;
}

inline int own_slot(int leaf)
{
    if(leaf >= 0 && leaf < (int) g_leaf_to_own_slot.size()) {return g_leaf_to_own_slot[(size_t) leaf];}
    int a = 0, b = (int) g_own.size();
    while(a < b) {const int m = (a + b) / 2; if(g_own[m].leaf < leaf) {a = m + 1;} else {b = m;}}
    return (a < (int) g_own.size() && g_own[a].leaf == leaf) ? a : -1;
}

/* The entry (t, u) in a range sorted by the key `first` then `second`, or nullptr. */
inline const SourceReachEntry *find_entry(const std::vector<SourceReachEntry> &v, long long first, long long end, int key1, int key2, int by_u)
{
    while(first < end) {
        const long long m = (first + end) / 2;
        const int k1 = by_u ? v[m].u_leaf : v[m].t_leaf, k2 = by_u ? v[m].t_leaf : v[m].u_leaf;
        if(k1 < key1 || (k1 == key1 && k2 < key2)) {first = m + 1;} else {end = m;}
    }
    if(first < (long long) v.size()) {
        const SourceReachEntry &e = v[first];
        if((by_u ? e.u_leaf : e.t_leaf) == key1 && (by_u ? e.t_leaf : e.u_leaf) == key2) {return &e;}
    }
    return nullptr;
}

/* Every other rank's top leaf whose cube meets the box (centre c, half widths hw) widened by R: f(leaf, uc, uh), which
 * returns 0 to stop the walk. Returns false on budget cancellation. Walks the host-RAM snapshot of the
 * replicated top-level tree only, never below a top leaf. */
template <bool check_budget = false, class F>
bool for_remote_leaves_near(const double c[3], const double hw[3], double R, F &&f,
                           double deadline = -1.0, int *stop_all = nullptr)
{
    const int n_top = (int) g_top_walk.size();
    int idx = (n_top > 0) ? 0 : -1;
    unsigned int steps = 0;
    while(idx >= 0 && idx < n_top) {
        if constexpr (check_budget) {
            if(__atomic_load_n(stop_all, __ATOMIC_RELAXED)) {return false;}
            if(deadline > 0 && (steps++ & 255) == 0 && wall_seconds() > deadline) {
                __atomic_store_n(stop_all, 1, __ATOMIC_RELAXED);
                return false;
            }
        }
        const TopTreeWalkNode &tw = g_top_walk[(size_t) idx];
        const double h = (double) tw.half_enclose;
        const int near = map_overlap(tw.center[0] - c[0], tw.center[1] - c[1],
                                     tw.center[2] - c[2], h + hw[0], h + hw[1], h + hw[2], R);
        if(tw.leaf >= 0) {
            if(near && DomainTask[tw.leaf] != ThisTask) {if(!f(tw.leaf, tw.center, tw.half_len)) {break;}}
            idx = tw.sib_rel;
        } else {
            idx = near ? tw.next_rel : tw.sib_rel;
        }
    }
    return true;
}

struct SourceReachMember {
    double pos[3];
    double off[3];
    double reach;
    double test;
    int    type;
};

struct SourceReachLeafBatch {
    int t_leaf = -1;
    std::vector<SourceReachMember> oct[8];
    double bc[8][3];
    double bhw[8][3];
    double max_test[8];
};

struct SourceReachWorkItem {
    int    batch_leaf;
    int    u_leaf;
    double uc[3];
    double uh;
};

/* The widest member alone can prove that the union exceeds the leaf budget.
 * Use the true leaf half-length for hits, even though the walk prunes with enclosing bounds. */
bool widest_member_exceeds_dest_budget(const SourceReachLeafBatch &ld, double deadline, int &stop_all, int &over_time)
{
    const SourceReachMember *widest = nullptr;
    for(const auto &oct : ld.oct) {
        if(!oct.empty() && (!widest || oct.front().test > widest->test)) {widest = &oct.front();}
    }
    if(!widest) {return false;}
    const double hw[3] = {0, 0, 0};
    long long hits = 0;
    over_time = !for_remote_leaves_near<true>(widest->pos, hw, widest->test, [&](int, const double uc[3], double uh) -> int {
        if(map_overlap(uc[0] - widest->pos[0], uc[1] - widest->pos[1], uc[2] - widest->pos[2],
                       uh, uh, uh, widest->test)) {hits++;}
        return hits <= SRM_BUILD_MAX_DESTS_PER_LEAF;
    }, deadline, &stop_all);
    return hits > SRM_BUILD_MAX_DESTS_PER_LEAF;
}

struct SourceReachDoubleAccum {
    int    u_leaf = -1;
    double lo[3]  = {INFINITY, INFINITY, INFINITY};
    double hi[3]  = {-INFINITY, -INFINITY, -INFINITY};
    double rr[6]  = {-1, -1, -1, -1, -1, -1};
};

/* Evaluate all 8 octants of `ld` against candidate remote leaf `wi`, updating (lo, hi, rr).
 * Returns 1 if any member overlapped, 0 otherwise. */
inline int eval_leaf_octants_against_remote(const SourceReachLeafBatch &ld, const SourceReachWorkItem &wi,
                                            double lo[3], double hi[3], double rr[6])
{
    int any = 0;
    for(int o = 0; o < 8; o++) {
        const std::vector<SourceReachMember> &om = ld.oct[o];
        if(om.empty()) {continue;}
        /* Combined x half-extent (ld.bhw[o][0] + wi.uh) is required for BOX_SHEARING > 1 straddle
         * detection in gx_extended_wrapped_separation(), while the gap subtracts ld.bhw[o][k] and wi.uh. */
        double gs[3];
        map_separation(wi.uc[0] - ld.bc[o][0], wi.uc[1] - ld.bc[o][1], wi.uc[2] - ld.bc[o][2],
                       ld.bhw[o][0] + wi.uh, &gs[0], &gs[1], &gs[2]);
        double gmax = 0;
        for(int k = 0; k < 3; k++) {gmax = DMAX(gmax, gs[k] - ld.bhw[o][k]);}
        const double glim = gmax * (1.0 - 1.0e-9) - wi.uh;
        if(ld.max_test[o] < glim) {continue;}
        const size_t n_oct = om.size();
        for(size_t ii = 0; ii < n_oct; ii++) {
            const SourceReachMember &m = om[ii];
            if(m.test < glim) {break;}
            if(!map_overlap(wi.uc[0] - m.pos[0], wi.uc[1] - m.pos[1], wi.uc[2] - m.pos[2],
                            wi.uh, wi.uh, wi.uh, m.test)) {continue;}
            any = 1;
            for(int k = 0; k < 3; k++) {lo[k] = DMIN(lo[k], m.off[k]); hi[k] = DMAX(hi[k], m.off[k]);}
            if(m.reach > rr[m.type]) {rr[m.type] = m.reach;}
        }
    }
    return any;
}

inline SourceReachEntry finalize_source_reach_entry(int t_leaf, int u_leaf,
                                                    double lo[3], double hi[3], const double rr[6])
{
    SourceReachEntry e;
    e.t_leaf = t_leaf; e.u_leaf = u_leaf;
    for(int k = 0; k < 3; k++) {
        if(lo[k] == 0.0) {lo[k] = 0.0;}   /* canonicalize signed zero for order-independent bounds */
        if(hi[k] == 0.0) {hi[k] = 0.0;}
        e.lo[k] = float_at_or_below(lo[k]);
        e.hi[k] = float_at_or_above(hi[k]);
    }
    for(int k = 0; k < 6; k++) {e.reach[k] = (rr[k] >= 0) ? float_at_or_above(rr[k]) : -1.0f;}
    return e;
}

/* Build this rank's lists for its own leaves T.  Returns 0 on success; 1 if a member's reach cannot be bounded, an
 * allocation failed or a build guard tripped; 2 if a member is not at the current time (a moment refresh mid-step: the
 * next tree build can succeed).  A leaf whose lists would go to more than SRM_BUILD_MAX_DESTS_PER_LEAF leaves is flagged
 * in `aborted` and lists nothing (the node bound applies to it on every rank).  The deadline (only while the no-map
 * baseline is a volume-stopped probe) and rank entry budget abort early before unbounded work accumulates. */
int build_own_lists(std::vector<std::vector<SourceReachEntry>> &per_thread, const ModeBHostTreeView *hv,
                    std::vector<unsigned char> &aborted, double t_start)
{
    const int tree_slots = All.TreeParticleSlots, base = All.TreeNodeIndexBase, local_end = base + MaxNodes;
    const int use_hv = (hv && hv->nodes && hv->nextnode && hv->father &&
                        hv->tree_base == base && hv->tree_slots >= tree_slots) ? 1 : 0;
    const int hv_nnodes = use_hv ? hv->num_nodes : 0;
    const ModeBHostNode *hv_nodes = use_hv ? hv->nodes : nullptr;
    const int *hv_nextnode = use_hv ? hv->nextnode : nullptr;
    const int *hv_father = use_hv ? hv->father : nullptr;
    const int n_own = (int) g_own.size();
    /* Strict per-batch member budget (~1M SourceReachMember entries ~ 72 MB peak temp storage). */
    const size_t kMaxBatchMembers = 1u << 20;

    int failed = 0, behind = 0, stop_all = 0;
    std::atomic<long long> n_entries(0);
    const double deadline = g_off_vol_censored ? t_start + DMAX(4.0 * g_tb_local, 5.0) : -1.0;
    std::vector<size_t> leaf_nm;
    try {
        leaf_nm.assign((size_t) n_own, 0);
    } catch(...) {
        return 1;
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for(int s = 0; s < n_own; s++) {
        const int t_node = DomainNodeIndex[g_own[s].leaf];
        const int t_off = t_node - base;
        const int t_in_hv = (use_hv && t_off >= 0 && t_off < hv_nnodes);
        const int stop = t_in_hv ? hv_nodes[t_off].sibling : Nodes[t_node].u.d.sibling;
        int p = t_in_hv ? hv_nodes[t_off].nextnode : Nodes[t_node].u.d.nextnode;
        size_t cnt = 0;
        while(p >= 0 && p != stop) {
            if(p < tree_slots) {
                const int father_p = use_hv ? hv_father[p] : Father[p];
                if(father_p >= 0 && P[p].Mass > 0) {cnt++;}
                p = use_hv ? hv_nextnode[p] : Nextnode[p];
            } else if(p >= base && p < local_end) {
                const int p_off = p - base;
                p = (use_hv && p_off >= 0 && p_off < hv_nnodes) ? hv_nodes[p_off].nextnode : Nodes[p].u.d.nextnode;
            } else {
                break;
            }
        }
        leaf_nm[(size_t) s] = cnt;
    }

    int s_cursor = 0;
    while(s_cursor < n_own && !failed && !behind && !__atomic_load_n(&stop_all, __ATOMIC_RELAXED)) {
        if(deadline > 0 && wall_seconds() > deadline) {failed = 1; __atomic_store_n(&stop_all, 1, __ATOMIC_RELAXED); break;}
        if(leaf_nm[(size_t) s_cursor] == 0) {s_cursor++; continue;}

        /* Oversized single leaf: stream in <= kMaxBatchMembers chunks and merge bounds per u_leaf
         * in double precision so each (t, u) pair is emitted at most once. */
        if(leaf_nm[(size_t) s_cursor] > kMaxBatchMembers) {
            const int s = s_cursor++;
            const int t = g_own[s].leaf, t_node = DomainNodeIndex[t];
            const double widen = (double) g_widen_allowed[t], growth = (double) g_growth_allowed[t];
            const int t_off = t_node - base;
            const int t_in_hv = (use_hv && t_off >= 0 && t_off < hv_nnodes);
            const double tc[3] = {
                t_in_hv ? hv_nodes[t_off].center[0] : (double) Nodes[t_node].center[0],
                t_in_hv ? hv_nodes[t_off].center[1] : (double) Nodes[t_node].center[1],
                t_in_hv ? hv_nodes[t_off].center[2] : (double) Nodes[t_node].center[2]
            };
            const double th = 0.5 * (t_in_hv ? hv_nodes[t_off].len : (double) Nodes[t_node].len), thw[3] = {th, th, th};
            const int stop = t_in_hv ? hv_nodes[t_off].sibling : Nodes[t_node].u.d.sibling;
            int p = t_in_hv ? hv_nodes[t_off].nextnode : Nodes[t_node].u.d.nextnode;

            std::vector<int> u_slot;
            std::vector<SourceReachDoubleAccum> merged;
            try {
                u_slot.assign((size_t) (NTopleaves > 0 ? NTopleaves : 1), -1);
            } catch(...) {
                failed = 1;
                break;
            }

            int nonfinite = 0, leaf_aborted = 0;
            while(p >= 0 && p != stop && !failed && !behind && !leaf_aborted) {
                if(deadline > 0 && wall_seconds() > deadline) {failed = 1; __atomic_store_n(&stop_all, 1, __ATOMIC_RELAXED); break;}
                SourceReachLeafBatch ld;
                ld.t_leaf = t;
                double blo[8][3], bhi[8][3];
                for(int o = 0; o < 8; o++) {
                    ld.max_test[o] = -1.0;
                    for(int k = 0; k < 3; k++) {blo[o][k] = INFINITY; bhi[o][k] = -INFINITY;}
                }
                double chunk_reach_max = 0;
                size_t chunk_nm = 0;
                try {
                    while(p >= 0 && p != stop && chunk_nm < kMaxBatchMembers) {
                        if(p < tree_slots) {
                            const int father_p = use_hv ? hv_father[p] : Father[p];
                            if(father_p >= 0 && P[p].Mass > 0) {
                                if(P[p].Ti_current != All.Ti_Current) {behind = 1;}
                                const double h = SOURCE_REACH_RADIUS_MARGIN * force_hmax_per_type_particle_radius(p);
                                g_covered[p] = float_at_or_below(h);
                                const double g = grown_radius(h, growth);
                                const double test = g_scale_max * g + widen;
                                if(!(g >= 0) || !std::isfinite(test)) {failed = 1; nonfinite = 1;}
                                SourceReachMember mem;
                                mem.pos[0] = (double) P[p].Pos[0];
                                mem.pos[1] = (double) P[p].Pos[1];
                                mem.pos[2] = (double) P[p].Pos[2];
                                mem.off[0] = mem.pos[0] - tc[0];
                                mem.off[1] = mem.pos[1] - tc[1];
                                mem.off[2] = mem.pos[2] - tc[2];
                                nearest_image(mem.off[0], mem.off[1], mem.off[2]);
                                mem.reach = h;
                                mem.test  = test;
                                mem.type  = (int) P[p].Type;
                                const int o = (mem.off[0] >= 0.0 ? 1 : 0) |
                                              (mem.off[1] >= 0.0 ? 2 : 0) |
                                              (mem.off[2] >= 0.0 ? 4 : 0);
                                for(int k = 0; k < 3; k++) {
                                    blo[o][k] = DMIN(blo[o][k], mem.off[k]);
                                    bhi[o][k] = DMAX(bhi[o][k], mem.off[k]);
                                }
                                if(test > ld.max_test[o]) {ld.max_test[o] = test;}
                                if(test > chunk_reach_max) {chunk_reach_max = test;}
                                ld.oct[o].push_back(mem);
                                chunk_nm++;
                            }
                            p = use_hv ? hv_nextnode[p] : Nextnode[p];
                        } else if(p >= base && p < local_end) {
                            const int p_off = p - base;
                            p = (use_hv && p_off >= 0 && p_off < hv_nnodes) ? hv_nodes[p_off].nextnode : Nodes[p].u.d.nextnode;
                        } else {
                            p = -1;
                            break;
                        }
                    }
                } catch(...) {
                    failed = 1;
                    break;
                }
                if(failed || behind || nonfinite || chunk_nm == 0) {break;}

                std::vector<SourceReachWorkItem> chunk_work;
                int over_time = 0;
                long long walk_visits = 0;
                try {
                    for(int o = 0; o < 8; o++) {
                        if(ld.oct[o].empty()) {continue;}
                        for(int k = 0; k < 3; k++) {
                            ld.bc[o][k]  = tc[k] + 0.5 * (blo[o][k] + bhi[o][k]);
                            ld.bhw[o][k] = 0.5 * (bhi[o][k] - blo[o][k]);
                        }
                        std::sort(ld.oct[o].begin(), ld.oct[o].end(),
                                  [](const SourceReachMember &a, const SourceReachMember &b) {return a.test > b.test;});
                    }
                    for_remote_leaves_near(tc, thw, chunk_reach_max, [&](int u, const double uc[3], double uh) -> int {
                        if(deadline > 0 && (++walk_visits & 255) == 0 && wall_seconds() > deadline) {over_time = 1; return 0;}
                        if((long long) chunk_work.size() == SRM_BUILD_MAX_DESTS_PER_LEAF &&
                           widest_member_exceeds_dest_budget(ld, deadline, stop_all, over_time)) {
                            leaf_aborted = 1; return 0;
                        }
                        if(over_time) {return 0;}
                        if((long long) chunk_work.size() >= SRM_MAX_BATCH_WORK) {over_time = 1; return 0;}
                        SourceReachWorkItem wi;
                        wi.batch_leaf = 0;
                        wi.u_leaf     = u;
                        wi.uc[0] = uc[0]; wi.uc[1] = uc[1]; wi.uc[2] = uc[2];
                        wi.uh = uh;
                        chunk_work.push_back(wi);
                        return 1;
                    });
                } catch(...) {
                    failed = 1;
                    break;
                }
                if(over_time) {failed = 1; __atomic_store_n(&stop_all, 1, __ATOMIC_RELAXED); break;}
                if(leaf_aborted) {break;}
                const long long n_work = (long long) chunk_work.size();
                if(n_work == 0) {continue;}

                std::vector<std::vector<SourceReachDoubleAccum>> chunk_thr;
                try {
                    chunk_thr.resize(per_thread.size());
                } catch(...) {
                    failed = 1;
                    break;
                }
                std::atomic<long long> chunk_hits(0);
                int chunk_leaf_aborted = 0;
#ifdef _OPENMP
#pragma omp parallel reduction(|:failed)
#endif
                {
                SrmAtomicBudgetPool hit_pool(chunk_hits, SRM_BUILD_MAX_DESTS_PER_LEAF);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
                for(long long wi_idx = 0; wi_idx < n_work; wi_idx++) {
                    if(__atomic_load_n(&stop_all, __ATOMIC_RELAXED) ||
                       __atomic_load_n(&chunk_leaf_aborted, __ATOMIC_RELAXED)) {continue;}
                    if(deadline > 0 && (wi_idx & 255) == 0 && wall_seconds() > deadline) {
                        failed = 1; __atomic_store_n(&stop_all, 1, __ATOMIC_RELAXED); continue;
                    }
                    try {
#ifdef _OPENMP
                        std::vector<SourceReachDoubleAccum> &cout = chunk_thr[omp_get_thread_num()];
#else
                        std::vector<SourceReachDoubleAccum> &cout = chunk_thr[0];
#endif
                        const SourceReachWorkItem &wi = chunk_work[(size_t) wi_idx];
                        SourceReachDoubleAccum acc;
                        acc.u_leaf = wi.u_leaf;
                        if(eval_leaf_octants_against_remote(ld, wi, acc.lo, acc.hi, acc.rr)) {
                            /* Each wi_idx in chunk_work has a unique u_leaf, so exceeding the leaf limit
                             * within one chunk guarantees merged.size() > SRM_BUILD_MAX_DESTS_PER_LEAF. */
                            if(!hit_pool.take_one()) {
                                __atomic_store_n(&chunk_leaf_aborted, 1, __ATOMIC_RELAXED);
                                continue;
                            }
                            cout.push_back(acc);
                        }
                    } catch(...) {failed = 1;}
                }
                }
                if(failed) {break;}
                if(chunk_leaf_aborted) {leaf_aborted = 1; break;}
                try {
                    for(const auto &ct : chunk_thr) {
                        for(const auto &acc : ct) {
                            int slot = u_slot[(size_t) acc.u_leaf];
                            if(slot < 0) {
                                if((long long) merged.size() >= SRM_BUILD_MAX_DESTS_PER_LEAF) {
                                    leaf_aborted = 1;
                                    break;
                                }
                                slot = (int) merged.size();
                                u_slot[(size_t) acc.u_leaf] = slot;
                                merged.push_back(acc);
                            } else {
                                SourceReachDoubleAccum &dst = merged[(size_t) slot];
                                for(int k = 0; k < 3; k++) {
                                    dst.lo[k] = DMIN(dst.lo[k], acc.lo[k]);
                                    dst.hi[k] = DMAX(dst.hi[k], acc.hi[k]);
                                }
                                for(int k = 0; k < 6; k++) {
                                    if(acc.rr[k] > dst.rr[k]) {dst.rr[k] = acc.rr[k];}
                                }
                            }
                        }
                        if(leaf_aborted) {break;}
                    }
                } catch(...) {
                    failed = 1;
                    break;
                }
            }
            if(!failed && !behind && !nonfinite) {
                if(leaf_aborted) {
                    aborted[(size_t) s] = 1;
                } else {
                    const long long add_n = (long long) merged.size();
                    if(n_entries.fetch_add(add_n, std::memory_order_relaxed) + add_n > SRM_MAX_ENTRIES_PER_RANK) {
                        failed = 1; __atomic_store_n(&stop_all, 1, __ATOMIC_RELAXED);
                    } else {
                        try {
                            for(auto &acc : merged) {
                                per_thread[0].push_back(finalize_source_reach_entry(t, acc.u_leaf, acc.lo, acc.hi, acc.rr));
                            }
                        } catch(...) {
                            failed = 1;
                        }
                    }
                }
            }
            continue;
        }

        /* Normal batch: pack exact own leaves whose cumulative member count <= kMaxBatchMembers. */
        const int s_start = s_cursor;
        size_t batch_members = 0;
        while(s_cursor < n_own && (s_cursor - s_start) < 256) {
            const size_t nm_s = leaf_nm[(size_t) s_cursor];
            if(nm_s > kMaxBatchMembers) {break;}
            if(batch_members > 0 && batch_members + nm_s > kMaxBatchMembers) {break;}
            batch_members += nm_s;
            s_cursor++;
        }
        const int nb = s_cursor - s_start;
        std::vector<SourceReachLeafBatch> batch_leaves;
        std::vector<std::vector<SourceReachWorkItem>> leaf_work;
        try {
            batch_leaves.resize((size_t) nb);
            leaf_work.resize((size_t) nb);
        } catch(...) {
            failed = 1;
            break;
        }

        /* Gather members into 8 octants per leaf and collect candidate remote leaves. */
        std::atomic<long long> batch_candidates(0);
#ifdef _OPENMP
#pragma omp parallel reduction(|:failed, behind)
#endif
        {
        SrmAtomicBudgetPool cand_pool(batch_candidates, SRM_MAX_BATCH_WORK);
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
        for(int b = 0; b < nb; b++) {
            if(__atomic_load_n(&stop_all, __ATOMIC_RELAXED)) {continue;}
            if(deadline > 0 && wall_seconds() > deadline) {failed = 1; __atomic_store_n(&stop_all, 1, __ATOMIC_RELAXED); continue;}
            try {
                const int s = s_start + b;
                if(leaf_nm[(size_t) s] == 0) {continue;}
                OwnLeaf &own = g_own[s];
                SourceReachLeafBatch &ld = batch_leaves[(size_t) b];
                const int t = own.leaf, t_node = DomainNodeIndex[t];
                ld.t_leaf = t;
                const double widen = (double) g_widen_allowed[t], growth = (double) g_growth_allowed[t];
                const int t_off = t_node - base;
                const int t_in_hv = (use_hv && t_off >= 0 && t_off < hv_nnodes);
                const double tc[3] = {
                    t_in_hv ? hv_nodes[t_off].center[0] : (double) Nodes[t_node].center[0],
                    t_in_hv ? hv_nodes[t_off].center[1] : (double) Nodes[t_node].center[1],
                    t_in_hv ? hv_nodes[t_off].center[2] : (double) Nodes[t_node].center[2]
                };
                const double th = 0.5 * (t_in_hv ? hv_nodes[t_off].len : (double) Nodes[t_node].len), thw[3] = {th, th, th};
                double blo[8][3], bhi[8][3];
                for(int o = 0; o < 8; o++) {
                    ld.max_test[o] = -1.0;
                    for(int k = 0; k < 3; k++) {blo[o][k] = INFINITY; bhi[o][k] = -INFINITY;}
                }
                double t_reach_max = 0;
                int nm = 0, nonfinite = 0;
                const int stop = t_in_hv ? hv_nodes[t_off].sibling : Nodes[t_node].u.d.sibling;
                int p = t_in_hv ? hv_nodes[t_off].nextnode : Nodes[t_node].u.d.nextnode;
                while(p >= 0 && p != stop) {
                    if(p < tree_slots) {
                        const int father_p = use_hv ? hv_father[p] : Father[p];
                        if(father_p >= 0 && P[p].Mass > 0) {
                            if(P[p].Ti_current != All.Ti_Current) {behind = 1;}
                            const double h = SOURCE_REACH_RADIUS_MARGIN * force_hmax_per_type_particle_radius(p);
                            g_covered[p] = float_at_or_below(h);
                            const double g = grown_radius(h, growth);
                            const double test = g_scale_max * g + widen;
                            if(!(g >= 0) || !std::isfinite(test)) {failed = 1; nonfinite = 1;}
                            SourceReachMember mem;
                            mem.pos[0] = (double) P[p].Pos[0];
                            mem.pos[1] = (double) P[p].Pos[1];
                            mem.pos[2] = (double) P[p].Pos[2];
                            mem.off[0] = mem.pos[0] - tc[0];
                            mem.off[1] = mem.pos[1] - tc[1];
                            mem.off[2] = mem.pos[2] - tc[2];
                            nearest_image(mem.off[0], mem.off[1], mem.off[2]);
                            mem.reach = h;
                            mem.test  = test;
                            mem.type  = (int) P[p].Type;
                            const int o = (mem.off[0] >= 0.0 ? 1 : 0) |
                                          (mem.off[1] >= 0.0 ? 2 : 0) |
                                          (mem.off[2] >= 0.0 ? 4 : 0);
                            for(int k = 0; k < 3; k++) {
                                blo[o][k] = DMIN(blo[o][k], mem.off[k]);
                                bhi[o][k] = DMAX(bhi[o][k], mem.off[k]);
                            }
                            if(test > ld.max_test[o]) {ld.max_test[o] = test;}
                            if(test > t_reach_max) {t_reach_max = test;}
                            ld.oct[o].push_back(mem);
                            nm++;
                        }
                        p = use_hv ? hv_nextnode[p] : Nextnode[p];
                    } else if(p >= base && p < local_end) {
                        const int p_off = p - base;
                        p = (use_hv && p_off >= 0 && p_off < hv_nnodes) ? hv_nodes[p_off].nextnode : Nodes[p].u.d.nextnode;
                    } else {
                        break;
                    }
                }
                if(nm == 0 || nonfinite) {
                    for(int o = 0; o < 8; o++) {std::vector<SourceReachMember>().swap(ld.oct[o]);}
                    continue;
                }
                for(int o = 0; o < 8; o++) {
                    if(ld.oct[o].empty()) {continue;}
                    for(int k = 0; k < 3; k++) {
                        ld.bc[o][k]  = tc[k] + 0.5 * (blo[o][k] + bhi[o][k]);
                        ld.bhw[o][k] = 0.5 * (bhi[o][k] - blo[o][k]);
                    }
                    std::sort(ld.oct[o].begin(), ld.oct[o].end(),
                              [](const SourceReachMember &a, const SourceReachMember &b) {return a.test > b.test;});
                }
                std::vector<SourceReachWorkItem> &lw = leaf_work[(size_t) b];
                long long walk_visits = 0;
                int over_time = 0;
                for_remote_leaves_near(tc, thw, t_reach_max, [&](int u, const double uc[3], double uh) -> int {
                    if(deadline > 0 && (++walk_visits & 255) == 0 && wall_seconds() > deadline) {
                        failed = 1; __atomic_store_n(&stop_all, 1, __ATOMIC_RELAXED); return 0;
                    }
                    if((long long) lw.size() == SRM_BUILD_MAX_DESTS_PER_LEAF &&
                       widest_member_exceeds_dest_budget(ld, deadline, stop_all, over_time)) {
                        aborted[(size_t) s] = 1; return 0;
                    }
                    if(over_time || !cand_pool.take_one()) {
                        failed = 1; __atomic_store_n(&stop_all, 1, __ATOMIC_RELAXED); return 0;
                    }
                    SourceReachWorkItem wi;
                    wi.batch_leaf = b;
                    wi.u_leaf     = u;
                    wi.uc[0] = uc[0]; wi.uc[1] = uc[1]; wi.uc[2] = uc[2];
                    wi.uh = uh;
                    lw.push_back(wi);
                    return 1;
                });
                if(aborted[(size_t) s]) {
                    const long long discarded = (long long) lw.size();
                    std::vector<SourceReachWorkItem>().swap(lw);
                    batch_candidates.fetch_sub(discarded, std::memory_order_relaxed);
                    for(auto &oct : ld.oct) {std::vector<SourceReachMember>().swap(oct);}
                }
            } catch(...) {failed = 1;}
        }
        }

        if(failed || behind || __atomic_load_n(&stop_all, __ATOMIC_RELAXED)) {break;}

        /* Flatten and evaluate candidate (leaf, remote_leaf) pairs in bounded chunks so flattening
         * does not duplicate the entire batch's candidate staging in memory. */
        std::vector<size_t> batch_first(per_thread.size(), 0);
        std::vector<SrmLeafDestState> leaf_state;
        try {
            for(size_t tid = 0; tid < per_thread.size(); tid++) {batch_first[tid] = per_thread[tid].size();}
            leaf_state.assign((size_t) nb, SrmLeafDestState{0, 0});
        } catch(...) {
            failed = 1;
            break;
        }
        int any_leaf_aborted = 0;
        int b_cur = 0;
        while(b_cur < nb && !failed && !__atomic_load_n(&stop_all, __ATOMIC_RELAXED)) {
            std::vector<SourceReachWorkItem> batch_work;
            try {
                size_t chunk_sz = 0;
                int b_end = b_cur;
                while(b_end < nb) {
                    const size_t lw_sz = leaf_work[(size_t) b_end].size();
                    if(chunk_sz > 0 && chunk_sz + lw_sz > SRM_WORK_CHUNK) {break;}
                    chunk_sz += lw_sz;
                    b_end++;
                }
                batch_work.reserve(chunk_sz);
                for(int b = b_cur; b < b_end; b++) {
                    batch_work.insert(batch_work.end(), leaf_work[(size_t) b].begin(), leaf_work[(size_t) b].end());
                    std::vector<SourceReachWorkItem>().swap(leaf_work[(size_t) b]);
                }
                b_cur = b_end;
            } catch(...) {
                failed = 1;
                break;
            }

            /* Evaluate this chunk's (t, u) pairs across threads with O(1) 8-octant culling. */
            const long long n_work = (long long) batch_work.size();
            if(n_work == 0) {continue;}
#ifdef _OPENMP
#pragma omp parallel reduction(|:failed)
#endif
            {
            SrmAtomicBudgetPool entry_pool(n_entries, SRM_MAX_ENTRIES_PER_RANK);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
            for(long long wi_idx = 0; wi_idx < n_work; wi_idx++) {
                if(__atomic_load_n(&stop_all, __ATOMIC_RELAXED)) {continue;}
                if(deadline > 0 && (wi_idx & 255) == 0 && wall_seconds() > deadline) {
                    failed = 1; __atomic_store_n(&stop_all, 1, __ATOMIC_RELAXED); continue;
                }
                try {
#ifdef _OPENMP
                    std::vector<SourceReachEntry> &out = per_thread[omp_get_thread_num()];
#else
                    std::vector<SourceReachEntry> &out = per_thread[0];
#endif
                    const SourceReachWorkItem &wi = batch_work[(size_t) wi_idx];
                    SrmLeafDestState &ls = leaf_state[(size_t) wi.batch_leaf];
                    if(__atomic_load_n(&ls.aborted, __ATOMIC_RELAXED)) {continue;}
                    const SourceReachLeafBatch &ld = batch_leaves[(size_t) wi.batch_leaf];
                    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY};
                    double rr[6] = {-1, -1, -1, -1, -1, -1};
                    if(!eval_leaf_octants_against_remote(ld, wi, lo, hi, rr)) {continue;}
                    const long long nd = __atomic_add_fetch(&ls.dests, 1LL, __ATOMIC_RELAXED);
                    if(nd > SRM_BUILD_MAX_DESTS_PER_LEAF) {
                        __atomic_store_n(&ls.aborted, 1, __ATOMIC_RELAXED);
                        __atomic_store_n(&any_leaf_aborted, 1, __ATOMIC_RELAXED);
                        continue;
                    }
                    if(!entry_pool.take_one()) {
                        failed = 1; __atomic_store_n(&stop_all, 1, __ATOMIC_RELAXED);
                        continue;
                    }
                    out.push_back(finalize_source_reach_entry(ld.t_leaf, wi.u_leaf, lo, hi, rr));
                } catch(...) {failed = 1;}
            }
            }
        }
        std::vector<std::vector<SourceReachWorkItem>>().swap(leaf_work);
        if(!failed && !behind && any_leaf_aborted) {
            for(int b = 0; b < nb; b++) {
                if(leaf_state[(size_t) b].aborted) {aborted[(size_t) (s_start + b)] = 1;}
            }
            long long removed = 0;
            for(size_t tid = 0; tid < per_thread.size(); tid++) {
                auto &vec = per_thread[tid];
                size_t w = batch_first[tid];
                for(size_t r = w; r < vec.size(); r++) {
                    const int slot = own_slot(vec[r].t_leaf);
                    if(slot >= 0 && aborted[(size_t) slot]) {removed++; continue;}
                    if(w != r) {vec[w] = vec[r];}
                    w++;
                }
                vec.resize(w);
            }
            if(removed > 0) {n_entries.fetch_sub(removed, std::memory_order_relaxed);}
        }
    }
    return failed ? 1 : (behind ? 2 : 0);
}

inline bool by_u_then_t(const SourceReachEntry &a, const SourceReachEntry &b) {return a.u_leaf < b.u_leaf || (a.u_leaf == b.u_leaf && a.t_leaf < b.t_leaf);}

void release_all(void)
{
    g_valid = 0;
    g_build_hmax_gen = -1;
    __atomic_store_n(&g_stale_count, 0, __ATOMIC_RELAXED);
    std::vector<SourceReachEntry>().swap(g_recv);
    std::vector<OwnLeaf>().swap(g_own);
    std::vector<int>().swap(g_leaf_to_own_slot);
    std::vector<float>().swap(g_covered);
    std::vector<float>().swap(g_widen_allowed);
    std::vector<float>().swap(g_growth_allowed);
    std::vector<unsigned char>().swap(g_stale);
    std::vector<float>().swap(g_top_enclose);
    std::vector<TopTreeWalkNode>().swap(g_top_walk);
    g_map = nullptr;
}

/* A build that did not complete, from the vote all ranks agree on: 1 = not possible on this tree (a partial tree, members
 * behind the current time), retried at the next tree; 0 = it failed doing the work (allocation, a reach that cannot be
 * bounded, an exchange too large, or a configuration where it can never work): its time is charged as the map's cost and
 * the map is off until the corridor imbalance again exceeds both that cost and the imbalance it was wanted at. */
void build_failed(int vote, double t_call)
{
    g_tree_ti = -1;   /* not repeated before the next tree */
    if(vote == 0 && g_wanted) {
        const double t_failed = MPI_Wtime() - t_call;
        g_b_local = g_map_this_tree ? g_b_local + t_failed : t_failed;   /* every attempt of this tree, as for a successful build */
        g_b_dirty = 1;
        g_wanted = 0; g_E_nogain = (!g_map_this_tree && g_n_tree > 0) ? DMAX(g_E_off_last, g_E_tree) : g_E_off_last;
        if(ThisTask == 0) {printf("source-reach map: off (its build failed)\n"); fflush(stdout);}
    }
    release_all();
}

/* A time in microseconds for the gate's 64-bit vote. */
inline long long vote_us(double t) {return (t > 0) ? (long long) (t * 1.0e6) : 0;}

/* Build the map now at All.Ti_Current (collective; caller already verified g_wanted). */
void build_now(int usable)
{
    g_valid = 0;
    g_now_ti = -1;
    const double t_call = MPI_Wtime();
    const double t_wall0 = wall_seconds();
    /* each vote: 2 = go on, 1 = not possible on this tree, 0 = failed (build_failed); MPI_MIN takes the worst */
    int ok = (usable && NTopleaves > 0 && All.TreeNodeIndexBase > 0 && Nodes != NULL && Nextnode != NULL) ? 2 : 1;
    if(NTask <= 1) {ok = 0;}   /* no other rank to route to */
#if defined(BOX_SHEARING) && (BOX_SHEARING > 1)
    ok = 0;   /* the shear offset moves the radial wrap over the tree's lifetime, which no particle motion bound covers: node bound */
#endif
    int ok_all = 0;
    MPI_Allreduce(&ok, &ok_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(ok_all < 2) {build_failed(ok_all, t_call); return;}

    tree_lifetime_ensure();   /* collective, rank-uniform here: run before any fallible local setup */
    g_build_ti = All.Ti_Current;
    g_lifetime_drift = tree_lifetime_drift();
    g_scale_max = gizmo_ghost_safety_factor() * gizmo_ghost_safety_factor();
    std::vector<int> send_counts, recv_counts, send_offsets, recv_offsets, ab_counts, ab_offsets, ab_all;
    std::vector<SourceReachEntry> outgoing;
    std::vector<int> aborted_ids;   /* own leaves whose lists would go to too many leaves */
    try {
        /* every buffer a collective below writes into is allocated here, before the first vote */
        g_map = &mode_b_topleaf_map_current();
        send_counts.assign(NTask, 0);
        recv_counts.assign(NTask, 0);
        send_offsets.assign(NTask, 0);
        recv_offsets.assign(NTask, 0);
        ab_counts.assign(NTask, 0);
        ab_offsets.assign(NTask, 0);
        g_widen_allowed.assign(NTopleaves, 0.0f);
        g_growth_allowed.assign(NTopleaves, 0.0f);
        g_stale.assign(NTopleaves, 0);
        __atomic_store_n(&g_stale_count, 0, __ATOMIC_RELAXED);
        const int n_cov = (All.TreeParticleSlots > 0) ? All.TreeParticleSlots : 0;
        g_covered.resize((size_t) n_cov);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n_cov >= 8192)
#endif
        for(int i = 0; i < n_cov; i++) {g_covered[(size_t) i] = -1.0f;}
        const ModeBHostTreeView *hv = mode_b_host_tree_view_if_ready();
        const ModeBHostNode *hnodes = (hv && hv->nodes) ? hv->nodes : nullptr;
        const int base = All.TreeNodeIndexBase;
        const int hnum = hnodes ? hv->num_nodes : 0;
        g_own.clear();
        g_leaf_to_own_slot.resize((size_t) NTopleaves);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(NTopleaves >= 4096)
#endif
        for(int t = 0; t < NTopleaves; t++) {
            g_leaf_to_own_slot[(size_t) t] = -1;
            const int no = DomainNodeIndex[t];
            const int off = no - base;
            double vmax_l, divvmax_l, len_l;
            if(hnodes && off >= 0 && off < hnum) {
                vmax_l = hnodes[off].vmax;
                divvmax_l = hnodes[off].divVmax;
                len_l = hnodes[off].len;
            } else {
                vmax_l = (double) Extnodes[no].vmax;
                divvmax_l = (double) Extnodes[no].divVmax;
                len_l = (double) Nodes[no].len;
            }
            /* top-leaf moment exchange syncs vmax/divVmax at build/refresh, force_update_hmax
               exchanges raised top-leaf divVmax before hydro, and vmax is not raised until
               post-hydro kicks; every rank rounds each leaf's bounds down to the same allowance
               the owner's lists were tested with (or less) */
            /* Cap per-leaf drift allowances to a local multiple of each leaf's own scale.
             * Nodes[no].len, Extnodes[no].vmax/divVmax, and g_lifetime_drift are replicated at
             * top-leaf flush (any local excess before flush only makes the owner's cap slightly
             * more conservative in source_reach_map_verdict(), which already marks the leaf stale). */
            const double raw_widen  = TREE_NODE_WIDENING_DELTA(vmax_l, g_lifetime_drift);
            const double raw_growth = divvmax_l * g_lifetime_drift;
            const double max_widen  = SOURCE_REACH_MAX_WIDEN_LEAF_MULT * len_l;
            g_widen_allowed[t]  = float_at_or_below(DMIN(raw_widen, max_widen));
            g_growth_allowed[t] = float_at_or_below(DMIN(raw_growth, SOURCE_REACH_MAX_GROWTH_ALLOWANCE));
        }
        {
            const int n_own = domain_collect_owned_topleaves(NULL, 0);
            std::vector<int> own_ids((size_t) n_own);
            const int wrote = (n_own > 0) ? domain_collect_owned_topleaves(own_ids.data(), n_own) : 0;
            g_own.reserve((size_t) wrote);
            for(int s = 0; s < wrote; s++) {
                const int t = own_ids[(size_t) s];
                const int no = DomainNodeIndex[t];
                const int off = no - base;
                const double len_l = (hnodes && off >= 0 && off < hnum) ? hnodes[off].len : (double) Nodes[no].len;
                OwnLeaf own; own.leaf = t; own.half_len = float_at_or_below(0.5 * len_l);
                own.recv_first = own.recv_end = 0;
                g_own.push_back(own);
                g_leaf_to_own_slot[(size_t) t] = s;
            }
        }
        /* pruning sizes of the replicated top-level tree, from the leaves up (children sit above their father in Nodes) */
        g_top_enclose.assign(NTopnodes, 0.0f);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(NTopnodes >= 8192)
#endif
        for(int k = 0; k < NTopnodes; k++) {
            const double len_k = (hnodes && k < hnum) ? hnodes[k].len : (double) Nodes[base + k].len;
            g_top_enclose[k] = float_at_or_above(0.5 * len_k);
        }
        for(int k = NTopnodes - 1; k >= 1; k--) {
            const int f = ((hnodes && k < hnum) ? hnodes[k].father : Nodes[base + k].u.d.father) - base;
            if(f < 0 || f >= NTopnodes) {continue;}
            double d = 0;
            if(hnodes && k < hnum && f < hnum) {
                for(int c = 0; c < 3; c++) {d = DMAX(d, fabs(hnodes[k].center[c] - hnodes[f].center[c]));}
            } else {
                for(int c = 0; c < 3; c++) {d = DMAX(d, fabs((double) Nodes[base + k].center[c] - (double) Nodes[base + f].center[c]));}
            }
            const double need = d + (double) g_top_enclose[k];
            if(need > (double) g_top_enclose[f]) {g_top_enclose[f] = float_at_or_above(need);}
        }
        /* Build compact host-RAM snapshot of replicated top-level tree for fast remote-leaf walks. */
        g_top_walk.resize((size_t) NTopnodes);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(NTopnodes >= 8192)
#endif
        for(int k = 0; k < NTopnodes; k++) {
            TopTreeWalkNode &tw = g_top_walk[(size_t) k];
            int nxt, sib;
            if(hnodes && k < hnum) {
                const ModeBHostNode &hn = hnodes[k];
                tw.center[0] = hn.center[0]; tw.center[1] = hn.center[1]; tw.center[2] = hn.center[2];
                tw.half_len = 0.5 * hn.len;
                nxt = hn.nextnode; sib = hn.sibling;
            } else {
                const struct NODE &nd = Nodes[base + k];
                tw.center[0] = (double) nd.center[0]; tw.center[1] = (double) nd.center[1]; tw.center[2] = (double) nd.center[2];
                tw.half_len = 0.5 * (double) nd.len;
                nxt = nd.u.d.nextnode; sib = nd.u.d.sibling;
            }
            tw.half_enclose = g_top_enclose[(size_t) k];
            tw.leaf = g_map->topleaf_of(base + k, base);
            tw.next_rel = (nxt >= base && nxt < base + NTopnodes) ? (nxt - base) : -1;
            tw.sib_rel  = (sib >= base && sib < base + NTopnodes) ? (sib - base) : -1;
        }
#ifdef _OPENMP
        std::vector<std::vector<SourceReachEntry>> per_thread(omp_get_max_threads());
#else
        std::vector<std::vector<SourceReachEntry>> per_thread(1);
#endif
        std::vector<unsigned char> aborted(g_own.size(), 0);
        const int lists = build_own_lists(per_thread, hv, aborted, t_wall0);
        g_root_build_half_len = !g_top_walk.empty() ? g_top_walk[0].half_len : 0.0;
        std::vector<TopTreeWalkNode>().swap(g_top_walk);
        if(lists == 1) {ok = 0;} else if(lists == 2 && ok > 1) {ok = 1;}
        if(ok >= 2) {
            for(size_t s = 0; s < g_own.size(); s++) {if(aborted[s]) {aborted_ids.push_back(g_own[s].leaf);}}
            const int nthr = (int) per_thread.size();
            size_t total = 0;
            for(int tid = 0; tid < nthr; tid++) {total += per_thread[tid].size();}
            /* Count destination buckets per thread in parallel and scatter directly into outgoing
             * (avoids both the intermediate `sent` copy and single-threaded destination packing). */
            std::vector<long long> per_thr_dest((size_t) nthr * (size_t) NTask, 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(total >= 4096 && nthr > 1)
#endif
            for(int tid = 0; tid < nthr; tid++) {
                long long *cnt = &per_thr_dest[(size_t) tid * (size_t) NTask];
                for(const auto &e : per_thread[tid]) {cnt[DomainTask[e.u_leaf]]++;}
            }
            std::vector<long long> per_dest(NTask, 0);
            for(int r = 0; r < NTask; r++) {
                long long s = 0;
                for(int tid = 0; tid < nthr; tid++) {s += per_thr_dest[(size_t) tid * (size_t) NTask + (size_t) r];}
                per_dest[r] = s;
            }
            long long off = 0;
            for(int r = 0; r < NTask; r++) {
                if(per_dest[r] * (long long) sizeof(SourceReachEntry) > (long long) INT_MAX || off * (long long) sizeof(SourceReachEntry) > (long long) INT_MAX) {ok = 0;}
                send_counts[r] = (int) (per_dest[r] * (long long) sizeof(SourceReachEntry));
                send_offsets[r] = (int) (off * (long long) sizeof(SourceReachEntry));
                off += per_dest[r];
            }
            if(ok >= 2) {
                outgoing.resize(total);
                std::vector<long long> thr_cursor((size_t) nthr * (size_t) NTask, 0);
                long long run_off = 0;
                for(int r = 0; r < NTask; r++) {
                    for(int tid = 0; tid < nthr; tid++) {
                        thr_cursor[(size_t) tid * (size_t) NTask + (size_t) r] = run_off;
                        run_off += per_thr_dest[(size_t) tid * (size_t) NTask + (size_t) r];
                    }
                }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(total >= 4096 && nthr > 1)
#endif
                for(int tid = 0; tid < nthr; tid++) {
                    long long *cur = &thr_cursor[(size_t) tid * (size_t) NTask];
                    for(const auto &e : per_thread[tid]) {outgoing[cur[DomainTask[e.u_leaf]]++] = e;}
                    std::vector<SourceReachEntry>().swap(per_thread[tid]);
                }
            }
        }
    } catch(const std::bad_alloc &) {ok = 0;}

    /* every rank agrees before any data moves: one rank that could not build its lists turns the map off everywhere; the
       same vote carries the largest count of leaves a rank left on the node bound for their fan-out */
    const int n_aborted = (int) aborted_ids.size();
    {
        int vote[2] = {ok, -n_aborted}, vote_all[2] = {0, 0};
        MPI_Allreduce(vote, vote_all, 2, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        ok_all = vote_all[0];
        if(ok_all < 2) {build_failed(ok_all, t_call); return;}
        if(vote_all[1] < 0) {MPI_Allgather(&n_aborted, 1, MPI_INT, ab_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);}
    }
    long long ab_total = 0;
    for(int r = 0; r < NTask; r++) {ab_offsets[r] = (ab_total < (long long) INT_MAX) ? (int) ab_total : INT_MAX; ab_total += ab_counts[r];}
    MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    long long recv_bytes = 0;
    for(int r = 0; r < NTask; r++) {
        recv_offsets[r] = (int) recv_bytes;
        recv_bytes += recv_counts[r];
        if(recv_bytes > (long long) INT_MAX) {ok = 0; break;}
    }
    int local_active_peers = 0;
    for(int r = 0; r < NTask; r++) {
        if(r != ThisTask && (send_counts[r] > 0 || recv_counts[r] > 0)) {local_active_peers++;}
    }
    std::vector<MPI_Request> p2p_reqs;
    try {
        if(ok) {
            g_recv.resize((size_t) (recv_bytes / (long long) sizeof(SourceReachEntry)));
            if(NTask > 128) {
                const uint64_t n_reqs = gizmo_mpi_alltoallv_p2p_req_count(send_counts.data(), recv_counts.data(), 1, MPI_COMM_WORLD);
                if(n_reqs > (uint64_t) INT_MAX) {ok = 0;}
                else if(n_reqs > 0) {p2p_reqs.resize((size_t) n_reqs);}
            }
            if(ab_total > (long long) INT_MAX) {ok = 0;} else if(ab_total > 0) {ab_all.resize((size_t) ab_total);}
        }
    } catch(const std::bad_alloc &) {ok = 0;}
    /* Rank-uniform vote on both build status (min ok) and exchange density (max active peers)
     * so every rank selects the exact same transport (collective vs sparse P2P). */
    int vote_in[2] = {ok, -local_active_peers}, vote_out[2] = {0, 0};
    MPI_Allreduce(vote_in, vote_out, 2, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    ok_all = vote_out[0];
    const int max_active_peers = -vote_out[1];
    if(ok_all < 2) {build_failed(ok_all, t_call); return;}
    if(ab_total > 0) {   /* rank-uniform: every rank holds the same ab_counts */
        MPI_Allgatherv(aborted_ids.data(), n_aborted, MPI_INT, ab_all.data(), ab_counts.data(), ab_offsets.data(), MPI_INT, MPI_COMM_WORLD);
        for(int t : ab_all) {
            if(t < 0 || t >= NTopleaves || g_stale[(size_t) t]) {continue;}
            /* Mark permanent fan-out exclusion on node bound without inflating g_stale_count
             * (which drives the post-density 5% refresh trigger for newly drifted/widened leaves). */
            g_stale[(size_t) t] = 1;
        }
        if(ThisTask == 0) {printf("source-reach map: %lld top leaves left on the node bound (lists to more than %lld leaves)\n", ab_total, SRM_BUILD_MAX_DESTS_PER_LEAF); fflush(stdout);}
    }
    const bool use_collective = (NTask <= 128) || (max_active_peers * 4 >= NTask);
    if(use_collective) {
        std::vector<MPI_Request>().swap(p2p_reqs);
        MPI_Alltoallv(outgoing.data(), send_counts.data(), send_offsets.data(), MPI_BYTE,
                      g_recv.data(), recv_counts.data(), recv_offsets.data(), MPI_BYTE, MPI_COMM_WORLD);
    } else {
        gizmo_mpi_alltoallv_p2p_with_reqs(outgoing.data(), send_counts.data(), send_offsets.data(),
                                          g_recv.data(), recv_counts.data(), recv_offsets.data(),
                                          1, MPI_COMM_WORLD,
                                          p2p_reqs.empty() ? NULL : p2p_reqs.data(), (int) p2p_reqs.size());
        std::vector<MPI_Request>().swap(p2p_reqs);
    }
    std::vector<SourceReachEntry>().swap(outgoing);
    {
        const size_t n_recv = g_recv.size();
        const int n_own = (int) g_own.size();
        bool bucketed = false;
        if(n_recv >= 4096 && n_own > 0 && NTopleaves > 0) {
            try {
                /* O(N) bucket scatter by own-leaf slot (reusing g_leaf_to_own_slot) + parallel per-leaf sort by t_leaf. */
                const std::vector<int> &leaf_slot = g_leaf_to_own_slot;
                std::vector<long long> bcnt((size_t) n_own, 0);
                long long acc = 0;
                std::vector<SourceReachEntry> sorted_recv;
#ifdef _OPENMP
                const int nthr_b = omp_get_max_threads();
                if(n_recv >= 16384 && nthr_b > 1 && (size_t) nthr_b * (size_t) n_own <= (1ULL << 20)) {
                    /* Fixed logical chunk partition (nchunks == nthr_b): pass 1 counts per chunk, the
                     * serial prefix sum assigns disjoint per-(chunk, slot) write cursors outside the
                     * parallel region, and pass 2 scatters with identical chunk boundaries (immune to
                     * OpenMP team-size variation and outer-accumulator miscompilation in omp single). */
                    const int nchunks = nthr_b;
                    std::vector<long long> thr_cnt((size_t) nchunks * (size_t) n_own, 0);
                    std::vector<long long> thr_cur((size_t) nchunks * (size_t) n_own, 0);
#pragma omp parallel for schedule(static, 1) num_threads(nchunks)
                    for(int c = 0; c < nchunks; c++) {
                        const size_t i0 = (n_recv * (size_t) c) / (size_t) nchunks;
                        const size_t i1 = (n_recv * (size_t) (c + 1)) / (size_t) nchunks;
                        long long *lc = &thr_cnt[(size_t) c * (size_t) n_own];
                        for(size_t i = i0; i < i1; i++) {
                            const int ul = g_recv[i].u_leaf;
                            if(ul >= 0 && ul < NTopleaves) {
                                const int s = leaf_slot[ul];
                                if(s >= 0) {lc[s]++;}
                            }
                        }
                    }
                    for(int s = 0; s < n_own; s++) {
                        g_own[s].recv_first = acc;
                        for(int c = 0; c < nchunks; c++) {
                            thr_cur[(size_t) c * (size_t) n_own + (size_t) s] = acc;
                            acc += thr_cnt[(size_t) c * (size_t) n_own + (size_t) s];
                        }
                        g_own[s].recv_end = acc;
                    }
                    sorted_recv.resize((size_t) acc);
#pragma omp parallel for schedule(static, 1) num_threads(nchunks)
                    for(int c = 0; c < nchunks; c++) {
                        const size_t i0 = (n_recv * (size_t) c) / (size_t) nchunks;
                        const size_t i1 = (n_recv * (size_t) (c + 1)) / (size_t) nchunks;
                        long long *lcur = &thr_cur[(size_t) c * (size_t) n_own];
                        for(size_t i = i0; i < i1; i++) {
                            const int ul = g_recv[i].u_leaf;
                            if(ul >= 0 && ul < NTopleaves) {
                                const int s = leaf_slot[ul];
                                if(s >= 0) {sorted_recv[(size_t) (lcur[s]++)] = g_recv[i];}
                            }
                        }
                    }
                } else
#endif
                {
                    const int threaded_atomic = (n_recv >= 16384) ? 1 : 0;
                    (void) threaded_atomic;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded_atomic)
#endif
                    for(long long i = 0; i < (long long) n_recv; i++) {
                        const int ul = g_recv[(size_t) i].u_leaf;
                        if(ul >= 0 && ul < NTopleaves) {
                            const int s = leaf_slot[(size_t) ul];
                            if(s >= 0) {__atomic_fetch_add(&bcnt[(size_t) s], 1LL, __ATOMIC_RELAXED);}
                        }
                    }
                    for(int s = 0; s < n_own; s++) {
                        g_own[s].recv_first = acc;
                        acc += bcnt[(size_t) s];
                        bcnt[(size_t) s] = g_own[s].recv_first;   /* now the slot's cursor */
                        g_own[s].recv_end = acc;
                    }
                    sorted_recv.resize((size_t) acc);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded_atomic)
#endif
                    for(long long i = 0; i < (long long) n_recv; i++) {
                        const int ul = g_recv[(size_t) i].u_leaf;
                        if(ul >= 0 && ul < NTopleaves) {
                            const int s = leaf_slot[(size_t) ul];
                            if(s >= 0) {sorted_recv[(size_t) __atomic_fetch_add(&bcnt[(size_t) s], 1LL, __ATOMIC_RELAXED)] = g_recv[(size_t) i];}
                        }
                    }
                }
                g_recv.swap(sorted_recv);
                std::vector<SourceReachEntry>().swap(sorted_recv);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
                for(int s = 0; s < n_own; s++) {
                    const long long f = g_own[s].recv_first, e = g_own[s].recv_end;
                    if(e - f > 1) {
                        std::sort(g_recv.begin() + f, g_recv.begin() + e,
                                  [](const SourceReachEntry &a, const SourceReachEntry &b) {return a.t_leaf < b.t_leaf;});
                    }
                }
                bucketed = true;
            } catch(const std::bad_alloc &) {
                bucketed = false;
            }
        }
        if(!bucketed) {
            std::sort(g_recv.begin(), g_recv.end(), by_u_then_t);
            long long a = 0;
            for(auto &own : g_own) {
                while(a < (long long) g_recv.size() && g_recv[a].u_leaf < own.leaf) {a++;}
                own.recv_first = a;
                while(a < (long long) g_recv.size() && g_recv[a].u_leaf == own.leaf) {a++;}
                own.recv_end = a;
            }
        }
    }
    if(!g_map_this_tree && g_n_tree > 0) {
        /* This tree ran unmapped up to its first successful map build: commit its
         * unmapped rate to the baseline now (never on a moment refresh or failed build). */
        g_E_off_last = g_E_tree; g_n_off_last = g_n_tree; g_E_tree = 0; g_n_tree = 0;
        g_off_censored = g_cur_censored; g_cur_censored = 0;
        g_off_vol_censored = g_cur_vol_censored; g_cur_vol_censored = 0;
    }
    g_valid = 1;
    g_build_gen++;
    g_split_prep_cache.valid = 0;
    g_build_hmax_gen = force_hmax_refresh_generation();
    g_e_fresh = -1; g_E_decay = 0;
    const double t_build = MPI_Wtime() - t_call;
    g_b_local = g_map_this_tree ? g_b_local + t_build : t_build;   /* every map build of this tree (moment refreshes too) */
    double b_all = g_b_local;
    MPI_Allreduce(&g_b_local, &b_all, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    g_B_all = b_all;
    g_b_dirty = 0;
    g_map_this_tree = 1;
}

} /* namespace */

/* a tree build starts here, or the tree is freed: only a completed build or moment refresh re-arms the deferred build */
void source_reach_map_invalidate(void) {g_valid = 0; g_build_gen++; g_split_prep_cache.valid = 0; g_tree_ti = -1; g_t_tree0 = MPI_Wtime();}


void source_reach_map_build(int usable)
{
    g_valid = 0;
    g_now_ti = -1;
    const double t_call = MPI_Wtime();
    const long tree_gen = force_treebuild_generation();
    if(tree_gen != g_last_tree_gen) {   /* rank-uniform: new tree topology (not a moment refresh); close the last tree's account */
        g_tb_local = (g_t_tree0 >= 0.0 && t_call > g_t_tree0) ? (t_call - g_t_tree0) : 0.0;
        if(g_b_dirty) {
            /* Publish cumulative build/attempt cost if a build or failed attempt ran after the last discovery vote. */
            double b_all = g_b_local;
            MPI_Allreduce(&g_b_local, &b_all, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            g_B_all = b_all;
            g_b_dirty = 0;
        }
        if(g_map_this_tree) {
            if(g_n_tree > 0) {
                const int skip_once = g_off_censored; g_off_censored = 0;
                g_unused_mapped_trees = 0;
                /* saved = the imbalance the same discoveries had without the map, at the unmapped rate, minus what they had with it */
                const double saved = ((g_n_off_last > 0) ? g_E_off_last / g_n_off_last : 0.0) * g_n_tree - g_E_tree;
                /* the map did not save more than it cost: drop it.
                   A no-map rate that is only a lower bound (a time-stopped cold call) skips this decision once -- the first
                   mapped tree with measured discoveries -- and is then used as it stands. If the prior baseline came from a
                   volume-aborted cold call, require g_vol_censored_release_backoff consecutive mapped trees with
                   !(saved > g_B_all) before releasing the latch, then clear g_E_nogain to 0.0 (not the truncated
                   g_E_off_last) so the next unmapped tree runs without the time-budget cold probe and re-enables the map
                   whenever real unmapped imbalance exceeds g_B_all. Hard memory-safety envelope aborts stay armed
                   independently in ghost_exchange.cc and back off the next release. */
                if(g_off_vol_censored && g_B_all > DMAX(2.0 * g_tb_all, 4.0)) {
                    /* the map's own cost per tree is beyond twice the tree build and several seconds, which no unmeasured
                       baseline can justify (`saved` is extrapolated from that baseline, so it has no say): release on the
                       first expensive tree (backoff <= 2), and honor the exponential backoff (4..16) if repeat
                       floods prove unmapped trees still abort so persistent flooding runs cannot oscillate */
                    const int cost_thresh = (g_vol_censored_release_backoff <= 2) ? 1 : g_vol_censored_release_backoff;
                    g_vol_censored_nogain_trees++;
                    if(g_vol_censored_nogain_trees >= cost_thresh) {
                        g_wanted = 0;
                        g_off_vol_censored = 0;
                        g_vol_censored_nogain_trees = 0;
                        g_E_nogain = 0.0;
                        if(ThisTask == 0) {printf("source-reach map: off (cost %g s per tree > twice the tree build %g s, unmeasured baseline)\n", g_B_all, g_tb_all); fflush(stdout);}
                    }
                } else if(!(saved > g_B_all) && !skip_once) {
                    if(g_off_vol_censored) {
                        g_vol_censored_nogain_trees++;
                        if(g_vol_censored_nogain_trees >= g_vol_censored_release_backoff) {
                            g_wanted = 0;
                            g_off_vol_censored = 0;
                            g_vol_censored_nogain_trees = 0;
                            g_E_nogain = 0.0;
                            if(ThisTask == 0) {printf("source-reach map: off (saved %g s, cost %g s per tree; measuring unmapped baseline)\n", saved, g_B_all); fflush(stdout);}
                        }
                    } else {
                        g_wanted = 0;
                        g_E_nogain = g_E_off_last;
                        if(ThisTask == 0) {printf("source-reach map: off (saved %g s, cost %g s per tree)\n", saved, g_B_all); fflush(stdout);}
                    }
                } else if(saved > g_B_all) {
                    g_vol_censored_nogain_trees = 0;
                }
            } else {
                /* Zero symmetric discoveries ran on this tree: no evidence that the map failed to save
                 * time, and do not consume g_off_censored without a measured discovery sample. Only turn
                 * off g_wanted after two consecutive unused mapped trees, leaving g_E_nogain untouched
                 * so the cold probe stays armed if symmetric discoveries resume. */
                g_unused_mapped_trees++;
                if(g_unused_mapped_trees >= 2) {
                    g_wanted = 0;
                    g_unused_mapped_trees = 0;
                    if(ThisTask == 0) {printf("source-reach map: off (2 consecutive trees with zero symmetric discoveries)\n"); fflush(stdout);}
                }
            }
        } else if(g_n_tree > 0) {
            g_unused_mapped_trees = 0;
            g_E_off_last = g_E_tree; g_n_off_last = g_n_tree;
            g_off_censored = g_cur_censored; g_off_vol_censored = g_cur_vol_censored;
            if(!g_cur_vol_censored) {g_vol_censored_release_backoff = 2;}
        }
        g_cur_censored = 0;
        g_cur_vol_censored = 0;
        g_E_tree = 0; g_n_tree = 0; g_map_this_tree = 0;
        g_last_tree_gen = tree_gen;
    }
    g_tree_ti = All.Ti_Current; g_tree_usable = usable;
    /* Defer the map build until the first SYMMETRIC discovery (or end of hydro at this
     * All.Ti_Current): density() is ONEWAY and force_update_hmax() updates KernelRadius
     * and divVmax right after, so building pre-density would both waste a build and
     * leave most leaves marked stale before the very first SYMMETRIC corridor walk. */
    release_all();
}

void source_reach_map_build_if_due(void)
{
    if(!g_wanted || g_tree_ti != All.Ti_Current) {return;}   /* rank-uniform */
    if(!g_valid) {
        const double t_srm = my_second();
        const double child0_srm = CPU_ChildCharged;
        build_now(g_tree_usable);
        cpu_charge_child(CPU_TREEBUILD, cpu_minus_children(timediff(t_srm, my_second()), child0_srm));
        return;
    }
    /* Already built at this All.Ti_Current (e.g. an earlier SYMMETRIC loop ran before density()):
     * only check for stale leaves after force_update_hmax() advances the hmax generation, so an
     * immediate cold-probe retry or repeated pre-density call neither adds a reduction nor consumes
     * the post-density refresh opportunity. Gate the second full build on >= 5% stale top leaves so
     * a tiny-N step with a few stale leaves stays on the conservative node bound instead of rescanning. */
    if(force_hmax_refresh_generation() == g_build_hmax_gen) {return;}
    if(All.TotNumPart <= 0 ||
       (long long) GlobNumForceUpdate * SRM_STALE_REFRESH_ACTIVE_INV_FRAC < (long long) All.TotNumPart) {
        g_tree_ti = -1;
        return;
    }
    const double t_srm = my_second();
    const double child0_srm = CPU_ChildCharged;
    int stale_local = __atomic_load_n(&g_stale_count, __ATOMIC_RELAXED);
    int stale_any = 0;
    MPI_Allreduce(&stale_local, &stale_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    g_tree_ti = -1;   /* at most one stale-refresh per treebuild timestamp */
    /* Every rank normally holds the full stale set after the hmax exchange; MPI_MAX guarantees a
     * rank-uniform decision in the device-cap corner case (defensive path if built pre-density). */
    if(NTopleaves > 0 && (long long) stale_any * SRM_STALE_REFRESH_INV_FRAC >= (long long) NTopleaves) {
        build_now(g_tree_usable);
    }
    cpu_charge_child(CPU_TREEBUILD, cpu_minus_children(timediff(t_srm, my_second()), child0_srm));
}

void source_reach_map_drop(void)
{
    /* Drop any cached map and disarm deferred builds at All.Ti_Current without altering
     * the open tree's timing/gate account (e.g. after Hermite corrector rewrites P[i].Pos). */
    release_all();
    g_build_gen++;
    g_split_prep_cache.valid = 0;
    g_tree_ti = -1;
}

void source_reach_map_build_if_due_no_discovery(void)
{
    /* End-of-hydro fallback: skip when an unmapped tree already ran discoveries (which may have
     * just turned g_wanted on) so we do not build right before tree close with zero mapped
     * discoveries; a mapped tree that just refreshed moments still rebuilds. */
    if(!g_map_this_tree && g_n_tree > 0) {return;}
    source_reach_map_build_if_due();
}

double source_reach_map_cold_budget(void)
{
    if(g_valid || g_tree_ti != All.Ti_Current || g_E_nogain >= 0) {return -1.0;}
    return (g_b_local >= 0) ? g_b_local : g_tb_local;   /* what the map would cost: its last build, or the tree build it is part of */
}

int source_reach_map_can_build_now(void)
{
    return (!g_valid && g_tree_ti == All.Ti_Current) ? 1 : 0;
}

void source_reach_map_gate_fill(long long *v, double t_discovery, int stopped, long long n_queries)
{
    v[0] = -vote_us(t_discovery);                            /* -> slowest rank */
    v[1] = vote_us(t_discovery);                             /* -> fastest rank */
    v[2] = -vote_us(g_tb_local);                             /* -> slowest tree build */
    v[3] = (g_b_local < 0) ? 1 : -vote_us(g_b_local);        /* -> slowest map build; 1 = never built */
    v[4] = (stopped > 0) ? -(long long)stopped : 0;          /* -1 = time-stopped cold walk; -2 = volume-stopped before Alltoallv */
    v[5] = -(n_queries > 0 ? n_queries : 0);                 /* -> the largest per-rank query count */
}

void source_reach_map_gate_apply(const long long *a, int symmetric)
{
    if(!symmetric) {return;}
    const double tmax = -a[0] * 1.0e-6, tmin = a[1] * 1.0e-6, tb = -a[2] * 1.0e-6;
    g_tb_all = tb;
    g_B_all = (a[3] > 0) ? -1.0 : -a[3] * 1.0e-6;
    g_b_dirty = 0;
    /* Do not mix unmapped discoveries (e.g. after a failed stale refresh cleared g_valid) into mapped savings. */
    if(!g_map_this_tree || g_valid) {g_E_tree += DMAX(tmax - tmin, 0.0); g_n_tree++;}
    if(g_map_this_tree && g_valid) {
        /* a map decays on a long-lived tree (members past what it allowed for fall back to the node bound); once the imbalance it has
           let back exceeds what a tree build and a map build cost, the tree is rebuilt, and the map with it (rank-uniform) */
        const double e = DMAX(tmax - tmin, 0.0);
        const double q = (double) (-a[5]);
        if(g_e_fresh < 0) {g_e_fresh = e; g_q_fresh = q;}
        /* what a fresh map lets through at this call's size: the first call's imbalance, scaled up with the query count */
        const double allowed = g_e_fresh * DMAX(1.0, q / DMAX(1.0, g_q_fresh));
        g_E_decay += DMAX(e - allowed, 0.0);
        const double rebuild_cost = tb + DMAX(g_B_all, 0.0);
        if(g_E_decay > rebuild_cost && !TreeReconstructFlag) {
            TreeReconstructFlag = 1;
            if(ThisTask == 0) {printf("source-reach map: tree rebuild requested (map decay %g s > tree + map build %g s)\n", g_E_decay, rebuild_cost); fflush(stdout);}
            g_E_decay = 0;
        }
    }
    if(a[SOURCE_REACH_GATE_STOPPED] < 0) {
        g_cur_censored = 1;
        if(a[SOURCE_REACH_GATE_STOPPED] <= -2) {
            g_cur_vol_censored = 1;
            /* When a cold volume-abort fires, build_if_due() immediately builds the map on this
             * same tree (setting g_map_this_tree = 1), bypassing the unmapped tree-close path.
             * Set g_off_vol_censored here so subsequent mapped trees never drop g_wanted using
             * this truncated (or zero) unmapped baseline until an uncensored off-rate exists.
             * If a volume abort re-triggers after an earlier release (g_E_nogain >= 0), double
             * the release backoff (up to 16 trees) so persistent flooding runs do not oscillate. */
            if(g_E_nogain >= 0.0 && g_vol_censored_release_backoff < 16) {
                g_vol_censored_release_backoff *= 2;
            }
            g_off_vol_censored = 1;
            g_vol_censored_nogain_trees = 0;
        }
    }
    if(a[SOURCE_REACH_GATE_STOPPED] < 0 && !g_wanted && !g_map_this_tree) {
        g_wanted = 1;
        if(ThisTask == 0) {
            printf("source-reach map: on (%s)\n",
                   (a[SOURCE_REACH_GATE_STOPPED] <= -2)
                       ? "cold envelope flood stopped before Alltoallv"
                       : "cold receiver walk stopped after the map's cost");
            fflush(stdout);
        }
    }
    if(g_wanted || g_map_this_tree) {return;}
    /* the map's measured cost per tree, or before it was ever built the tree build it is part of */
    const double cost = (g_B_all >= 0) ? g_B_all : tb;
    if(g_E_tree > cost && g_E_tree > g_E_nogain) {
        g_wanted = 1;
        if(ThisTask == 0) {printf("source-reach map: on (corridor imbalance %g s this tree > cost %g s)\n", g_E_tree, cost); fflush(stdout);}
    }
}

void source_reach_map_prepare(void)
{
    if(!g_valid || g_now_ti == All.Ti_Current) {return;}
    g_now_drift = (All.Ti_Current > g_build_ti) ? get_drift_factor_undilated(g_build_ti, All.Ti_Current) : 0.0;
    g_now_ti = All.Ti_Current;
}

int source_reach_map_query_leaf(const double pos[3])
{
    if(!g_valid) {return -1;}
    const int leaf = domain_topleaf_of_position(pos);
    if(leaf < 0 || leaf >= NTopleaves || DomainTask[leaf] != ThisTask) {return -1;}
    const int slot = own_slot(leaf);
    if(slot < 0) {return -1;}
    /* the lists were tested against the cube at the build; the key clamps a position outside the extent to a boundary
       leaf, so the position is checked against that cube */
    const int leaf_node = DomainNodeIndex[leaf];
    const ModeBHostTreeView *hv = mode_b_host_tree_view_if_ready();
    double cx, cy, cz;
    if(hv && hv->nodes) {
        const int off = leaf_node - hv->tree_base;
        if(off >= 0 && off < hv->num_nodes) {
            cx = hv->nodes[off].center[0]; cy = hv->nodes[off].center[1]; cz = hv->nodes[off].center[2];
        } else {
            const struct NODE *nop = &Nodes[leaf_node];
            cx = (double) nop->center[0]; cy = (double) nop->center[1]; cz = (double) nop->center[2];
        }
    } else {
        const struct NODE *nop = &Nodes[leaf_node];
        cx = (double) nop->center[0]; cy = (double) nop->center[1]; cz = (double) nop->center[2];
    }
    const double hw = (double) g_own[slot].half_len;
    double s[3];
    map_separation(cx - pos[0], cy - pos[1], cz - pos[2], hw, &s[0], &s[1], &s[2]);
    if(!(s[0] <= hw && s[1] <= hw && s[2] <= hw)) {return -1;}
    return slot;
}

int source_reach_map_verdict(int query_leaf, int leaf, int leaf_node, const double pos[3], double h_q,
                             unsigned int type_mask, double j_reach_scale)
{
    if(!g_valid || g_now_ti != All.Ti_Current || query_leaf < 0 || leaf < 0 || leaf >= NTopleaves) {return -1;}
    if(!(j_reach_scale <= g_scale_max) || g_stale[leaf]) {return -1;}
    const ModeBHostTreeView *hv = mode_b_host_tree_view_if_ready();
    double center[3], hn, vmax_l, divvmax_l;
    if(hv && hv->nodes && (leaf_node - hv->tree_base) >= 0 && (leaf_node - hv->tree_base) < hv->num_nodes) {
        const ModeBHostNode &hnode = hv->nodes[leaf_node - hv->tree_base];
        center[0] = hnode.center[0]; center[1] = hnode.center[1]; center[2] = hnode.center[2];
        hn = 0.5 * hnode.len;
        vmax_l = hnode.vmax;
        divvmax_l = hnode.divVmax;
    } else {
        const struct NODE *nop = &Nodes[leaf_node];
        center[0] = (double) nop->center[0]; center[1] = (double) nop->center[1]; center[2] = (double) nop->center[2];
        hn = 0.5 * (double) nop->len;
        vmax_l = (double) Extnodes[leaf_node].vmax;
        divvmax_l = (double) Extnodes[leaf_node].divVmax;
    }
    /* r < h_q: the query's own radius against the leaf's box */
    if(map_overlap(center[0] - pos[0], center[1] - pos[1], center[2] - pos[2], hn, hn, hn, h_q)) {return 1;}
    /* r < s h_j: only while the leaf has moved and grown no more than its lists allowed for */
    const double widen = TREE_NODE_WIDENING_DELTA(vmax_l, g_now_drift);
    const double growth = divvmax_l * g_now_drift;
    if(!(widen <= (double) g_widen_allowed[leaf]) || !(growth <= (double) g_growth_allowed[leaf])) {return -1;}
    const OwnLeaf &own = g_own[query_leaf];
    const SourceReachEntry *e = find_entry(g_recv, own.recv_first, own.recv_end, own.leaf, leaf, 1);
    if(!e) {return 0;}
    return source_reach_entry_overlaps(*e, center, widen, growth, pos, type_mask, j_reach_scale);
}

void source_reach_map_build_split_prep(SourceReachSplitPrep &prep, unsigned int type_mask, double j_reach_scale)
{
    prep.valid = 0;
    prep.fallback_leaves.clear();
    source_reach_map_prepare();
    if(!g_valid || g_now_ti != All.Ti_Current || !(j_reach_scale <= g_scale_max) || NTopleaves <= 0) {return;}
    if((int) g_stale.size() < NTopleaves || (int) g_widen_allowed.size() < NTopleaves || (int) g_growth_allowed.size() < NTopleaves) {return;}
    try {
        prep.remote.resize((size_t) NTopleaves);
    } catch(const std::bad_alloc &) {
        prep.remote.clear();
        return;
    }
    prep.type_mask = type_mask;
    prep.j_reach_scale = j_reach_scale;
    const ModeBHostTreeView *hv = mode_b_host_tree_view_if_ready();
    const integertime ti_now = All.Ti_Current;
    /* Single-source-of-truth per-leaf read-only bound prediction and fallback eligibility predicate. */
    auto eval_leaf = [&](int leaf, integertime &last_ti, double &last_dt_widen) -> unsigned char {
        SourceReachRemoteLeafPrep &rp = prep.remote[(size_t) leaf];
        if(DomainTask[leaf] == ThisTask) {
            rp.node_h = 0.0;
            rp.fallback = 0;
            return (unsigned char) 0;
        }
        const int leaf_node = DomainNodeIndex[leaf];
        double leaf_len = 0.0, leaf_vmax = 0.0, leaf_divvmax = 0.0;
        mode_b_predict_topleaf_bounds(leaf_node, hv, ti_now, type_mask, j_reach_scale,
                                      &last_ti, &last_dt_widen,
                                      rp.center, &leaf_len, &rp.node_h, &leaf_vmax, &leaf_divvmax);
        rp.half_len = 0.5 * leaf_len;
        rp.widen = TREE_NODE_WIDENING_DELTA(leaf_vmax, g_now_drift);
        rp.growth = leaf_divvmax * g_now_drift;
        const unsigned char fb = (g_stale[leaf] || !(rp.widen <= (double) g_widen_allowed[leaf]) ||
                                  !(rp.growth <= (double) g_growth_allowed[leaf])) ? (unsigned char) 1 : (unsigned char) 0;
        rp.fallback = fb;
        return fb;
    };
#ifdef _OPENMP
    const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) NTopleaves);
    int nblk = threaded ? omp_get_max_threads() : 1;
    if(nblk < 1) {nblk = 1;}
    if(nblk > 128) {nblk = 128;}
    if(threaded && nblk > 1) {
        std::atomic<long long> fb_total(0);
        int blk_fb_cnt[128] = {0};
        int blk_fb[128][SOURCE_REACH_SPLIT_MAX_LINEAR_WORK];
        #pragma omp parallel for schedule(static, 1) num_threads(nblk)
        for(int blk = 0; blk < nblk; blk++) {
            const int lo = (int)((long long) NTopleaves * blk / nblk);
            const int hi = (int)((long long) NTopleaves * (blk + 1) / nblk);
            integertime last_ti = -1;
            double last_dt_widen = 0.0;
            int local_cnt = 0;
            for(int leaf = lo; leaf < hi; leaf++) {
                if(fb_total.load(std::memory_order_relaxed) > SOURCE_REACH_SPLIT_MAX_LINEAR_WORK) {break;}
                if(eval_leaf(leaf, last_ti, last_dt_widen)) {
                    const long long tot = fb_total.fetch_add(1, std::memory_order_relaxed) + 1;
                    if(tot > SOURCE_REACH_SPLIT_MAX_LINEAR_WORK) {break;}
                    if(local_cnt < SOURCE_REACH_SPLIT_MAX_LINEAR_WORK) {blk_fb[blk][local_cnt++] = leaf;}
                }
            }
            blk_fb_cnt[blk] = local_cnt;
        }
        const long long final_fb = fb_total.load(std::memory_order_relaxed);
        if(final_fb > SOURCE_REACH_SPLIT_MAX_LINEAR_WORK) {
            prep.remote.clear();
            prep.fallback_leaves.clear();
            return;
        }
        try {
            prep.fallback_leaves.reserve((size_t) final_fb);
            for(int blk = 0; blk < nblk; blk++) {
                for(int j = 0; j < blk_fb_cnt[blk]; j++) {
                    prep.fallback_leaves.push_back(blk_fb[blk][j]);
                }
            }
        } catch(const std::bad_alloc &) {
            prep.remote.clear();
            prep.fallback_leaves.clear();
            prep.valid = 0;
            return;
        }
        prep.valid = 1;
        return;
    }
#endif
    {
        integertime last_ti = -1;
        double last_dt_widen = 0.0;
        for(int leaf = 0; leaf < NTopleaves; leaf++) {
            if(eval_leaf(leaf, last_ti, last_dt_widen)) {
                if((long long) prep.fallback_leaves.size() >= SOURCE_REACH_SPLIT_MAX_LINEAR_WORK) {
                    prep.remote.clear();
                    prep.fallback_leaves.clear();
                    return;
                }
                try {prep.fallback_leaves.push_back(leaf);} catch(const std::bad_alloc &) {prep.remote.clear(); prep.fallback_leaves.clear(); prep.valid = 0; return;}
            }
        }
    }
    prep.valid = 1;
}

int source_reach_map_split_prep_is_cached(unsigned int type_mask, double j_reach_scale)
{
    if(!g_valid || !g_split_prep_cache.valid) {return 0;}
    return (g_split_prep_cache.build_gen == g_build_gen &&
            g_split_prep_cache.stale_epoch == __atomic_load_n(&g_stale_epoch, __ATOMIC_ACQUIRE) &&
            g_split_prep_cache.bound_epoch == mode_b_tree_bound_epoch() &&
            g_split_prep_cache.ti_now == All.Ti_Current &&
            g_split_prep_cache.type_mask == type_mask &&
            g_split_prep_cache.j_reach_scale == j_reach_scale) ? 1 : 0;
}

const SourceReachSplitPrep &source_reach_map_get_split_prep(unsigned int type_mask, double j_reach_scale)
{
    const uint64_t se = __atomic_load_n(&g_stale_epoch, __ATOMIC_ACQUIRE);
    const uint64_t be = mode_b_tree_bound_epoch();
    if(g_valid && g_split_prep_cache.valid &&
       g_split_prep_cache.build_gen == g_build_gen &&
       g_split_prep_cache.stale_epoch == se &&
       g_split_prep_cache.bound_epoch == be &&
       g_split_prep_cache.ti_now == All.Ti_Current &&
       g_split_prep_cache.type_mask == type_mask &&
       g_split_prep_cache.j_reach_scale == j_reach_scale)
    {
        return g_split_prep_cache.prep;
    }
    source_reach_map_build_split_prep(g_split_prep_cache.prep, type_mask, j_reach_scale);
    g_split_prep_cache.build_gen     = g_build_gen;
    g_split_prep_cache.stale_epoch   = __atomic_load_n(&g_stale_epoch, __ATOMIC_ACQUIRE);
    g_split_prep_cache.bound_epoch   = mode_b_tree_bound_epoch();
    g_split_prep_cache.ti_now        = All.Ti_Current;
    g_split_prep_cache.type_mask     = type_mask;
    g_split_prep_cache.j_reach_scale = j_reach_scale;
    g_split_prep_cache.valid         = g_split_prep_cache.prep.valid;
    return g_split_prep_cache.prep;
}

long long source_reach_map_own_recv_count(int query_leaf)
{
    if(query_leaf < 0 || query_leaf >= (int) g_own.size()) {return 0;}
    const OwnLeaf &own = g_own[(size_t) query_leaf];
    return own.recv_end - own.recv_first;
}

int source_reach_map_own_leaf_has_active_recv(int leaf, unsigned int type_mask, const SourceReachSplitPrep &prep)
{
    if(!g_valid || !prep.valid || g_now_ti != All.Ti_Current || leaf < 0 || leaf >= NTopleaves) {return 1;}
    const int slot = own_slot(leaf);
    if(slot < 0 || slot >= (int) g_own.size()) {return 1;}
    const OwnLeaf &own = g_own[(size_t) slot];
    for(long long idx = own.recv_first; idx < own.recv_end; idx++) {
        const SourceReachEntry &e = g_recv[(size_t) idx];
        const int t_leaf = e.t_leaf;
        if(t_leaf < 0 || t_leaf >= (int) prep.remote.size()) {return 1;}
        const SourceReachRemoteLeafPrep &rp = prep.remote[(size_t) t_leaf];
        if(rp.fallback || !(rp.node_h > 0.0)) {continue;}
        for(int t = 0; t < 6; t++) {
            if((type_mask & (1u << t)) && (double) e.reach[t] >= 0.0) {return 1;}
        }
    }
    return 0;
}

double source_reach_map_root_build_half_len(void)
{
    return g_valid ? g_root_build_half_len : 0.0;
}

void source_reach_map_collect_j_side(const SourceReachSplitPrep &prep, int query_leaf, const double pos[3],
                                     std::vector<int> &out_leaves)
{
    if(!prep.valid || query_leaf < 0 || query_leaf >= (int) g_own.size()) {return;}
    const OwnLeaf &own = g_own[(size_t) query_leaf];
    for(long long idx = own.recv_first; idx < own.recv_end; idx++) {
        const SourceReachEntry &e = g_recv[(size_t) idx];
        const int leaf = e.t_leaf;
        const SourceReachRemoteLeafPrep &rp = prep.remote[(size_t) leaf];
        if(rp.fallback || !(rp.node_h > 0.0)) {continue;}
        const int hit = source_reach_entry_overlaps(e, rp.center, rp.widen, rp.growth, pos,
                                                    prep.type_mask, prep.j_reach_scale);
        if(hit == 0) {continue;}
        if(map_overlap(rp.center[0] - pos[0], rp.center[1] - pos[1], rp.center[2] - pos[2],
                       rp.half_len, rp.half_len, rp.half_len, rp.node_h)) {
            out_leaves.push_back(leaf);
        }
    }
    for(int leaf : prep.fallback_leaves) {
        const SourceReachRemoteLeafPrep &rp = prep.remote[(size_t) leaf];
        if(!(rp.node_h > 0.0)) {continue;}
        if(map_overlap(rp.center[0] - pos[0], rp.center[1] - pos[1], rp.center[2] - pos[2],
                       rp.half_len, rp.half_len, rp.half_len, rp.node_h)) {
            out_leaves.push_back(leaf);
        }
    }
}

int source_reach_map_mark_stale(int leaf)
{
    if(leaf < 0 || leaf >= (int) g_stale.size()) {return 0;}
    if(__atomic_exchange_n(&g_stale[leaf], (unsigned char) 1, __ATOMIC_RELAXED) == 0) {
        __atomic_fetch_add(&g_stale_count, 1, __ATOMIC_RELAXED);
        __atomic_add_fetch(&g_stale_epoch, (uint64_t) 1, __ATOMIC_RELEASE);
        return 1;
    }
    return 0;
}

int source_reach_map_is_stale(int leaf)
{
    return (leaf >= 0 && leaf < (int) g_stale.size()) ? (int) __atomic_load_n(&g_stale[leaf], __ATOMIC_RELAXED) : 0;
}

int source_reach_map_tests_members(void)
{
    return (g_valid && g_now_ti == All.Ti_Current) ? 1 : 0;
}

int source_reach_map_member_covered(int i, double reach, double growth_rate)
{
    if(!source_reach_map_tests_members()) {return 1;}   /* nothing will rely on the map before it is rebuilt */
    if(i < 0 || i >= (int) g_covered.size()) {return 0;}
    const double covered = (double) g_covered[i];
    if(!(covered >= 0)) {return 0;}   /* not a member at the build */
    if(reach <= covered) {return 1;}
    /* Grown by drift alone it may reach covered grown at its own rate, which the leaf's divVmax bounds; the map already allows
       for that, both where the member is listed and in the test that left it out. */
    const double grown = grown_radius(covered, growth_rate * g_now_drift);
    return (grown >= 0 && reach <= grown) ? 1 : 0;
}

void source_reach_map_swap_slots(int i, int j)
{
    if(i < 0 || j < 0 || i >= (int) g_covered.size() || j >= (int) g_covered.size()) {return;}
    const float c = g_covered[i]; g_covered[i] = g_covered[j]; g_covered[j] = c;
}

void source_reach_map_clear_slot(int i)
{
    if(i >= 0 && i < (int) g_covered.size()) {g_covered[i] = -1.0f;}
}
