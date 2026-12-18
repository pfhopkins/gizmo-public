/* Mode B local neighbor walker — host-side range-walk over the existing
 * gravity tree (Nodes[]/Nextnode[]/sibling). Designed to answer remote
 * Mode B queries from a peer rank's local particle set without touching
 * GPU SIDX state.
 *
 * Design constraints:
 *   - Walk uses Nodes[]/Nextnode[] for pruning. Nodes are drifted to the current
 *     time when the walk reaches them (force_drift_node), so their bounds hold
 *     every member's current position.
 *   - Returned candidates are LOCAL real P[] indices in [0, num_local)
 *     where num_local = ghost_get_num_local(). Never LET pseudo nodes,
 *     never ghost imports.
 *   - A particle's own stored position may be behind the current time, so the
 *     leaf records every particle that may be a neighbour once drifted: one
 *     already current is tested exactly, one behind by the box its motion since
 *     its last drift can reach and the radius a drift can grow it to.  The result
 *     is a SUPERSET of the neighbours.  The caller drifts it and applies the exact test with
 *     mode_b_drift_and_filter_candidates (a consumer of the raw list must test
 *     each candidate against current positions itself).
 *   - Not thread-safe with concurrent particle drift / tree mutation.
 */

#ifndef MODE_B_LOCAL_WALKER_H
#define MODE_B_LOCAL_WALKER_H

#include <stddef.h>
#include <stdint.h>
#include <vector>
#include <algorithm>

/* search_mode constants — match NGB_SEARCH_ONEWAY/SYMMETRIC in
 * mesh/ghost_exchange_spec.h to keep the existing NGL contract. */
#ifndef MODE_B_SEARCH_ONEWAY
#define MODE_B_SEARCH_ONEWAY    0
#define MODE_B_SEARCH_SYMMETRIC 1
#endif

/* Type-aware "symmetric radius" policy bitmask + SSOT helper live in
 * mesh/nlr_radius_policy.h; included here so existing Specs that include
 * mode_b_local_walker.h transitively pick up the policy types.  See the
 * docstring there for the full audit table + per-Spec policy assignments. */
#include "nlr_radius_policy.h"

enum : uint16_t {
    HOST_WALK_SHADOW_FLAG_GRAV_FALLBACK       = 1u << 0,
    HOST_WALK_SHADOW_FLAG_MODEB_FALLBACK      = 1u << 1,
    HOST_WALK_SHADOW_FLAG_FORCE_SOFT_MISMATCH = 1u << 2,
    HOST_WALK_SHADOW_FLAG_RT_SOURCE           = 1u << 3
};

struct HostWalkShadowParticle {
    double Pos[3];
    double Mass;
    double Softening;
    double KernelRadius;
    integertime Ti_current;
    MyFloat AgsZeta;
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
    MyFloat Vel[3];
#endif
    int16_t Type;
    uint16_t Flags;
#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
    double AgsKernelRadius;  /* Mode B radius policies can read this independently of Softening. */
#endif
};
static_assert(sizeof(HostWalkShadowParticle) <= 96
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
              + 3 * sizeof(MyFloat)
#endif
              , "Host walk shadow must remain compact");

#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
/* The stored velocity is the whole position step only in these configurations. */
inline bool host_walk_shadow_has_straight_drift(const HostWalkShadowParticle &p)
{
#if defined(FREEZE_HYDRO) || defined(USE_TIMESTEP_DILATION_FOR_ZOOMS) || \
    defined(DILATION_FOR_STELLAR_KINEMATICS_ONLY) || defined(STELLAR_DILATION_LOCAL_FRAME) || \
    defined(BOX_BND_PARTICLES) || BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE || \
    defined(GENERAL_RELATIVITY)
    (void)p;
    return false;
#else
    if(p.Flags & HOST_WALK_SHADOW_FLAG_GRAV_FALLBACK) {return false;}
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    if(p.Type == 0) {return false;}
#endif
#ifdef SINGLE_STAR_TIMESTEPPING
    if(p.Type == 5) {return false;}
#endif
    return true;
#endif
}

inline Vec3<double> host_walk_shadow_drift_position(const HostWalkShadowParticle &p, double dt)
{
    Vec3<double> pos{p.Pos[0], p.Pos[1], p.Pos[2]};
    pos += Vec3<double>{p.Vel[0], p.Vel[1], p.Vel[2]} * dt;
    for(int k = NUMDIMS; k < 3; k++) {pos[k] = 0;}
    return pos;
}
#endif

const HostWalkShadowParticle *host_walk_shadow_ptr(int *n_out);
/* Scatter can leave Mass/Vel stale until writeback. Geometry and the drift clock stay current. */
const HostWalkShadowParticle *host_walk_shadow_geometry_ptr(int *n_out);
/* Compacts and sorts the caller's scratch list of move destinations. */
void host_walk_shadow_update_after_rearrange(int *touched, int n_touched, int new_n_local);
void host_walk_shadow_validate_count(int expected_n_local);
HostWalkShadowParticle *host_walk_shadow_writable_ptr(int *n_out);
int host_walk_shadow_is_populated(void);
void host_walk_shadow_rebuild_all(void);
void host_walk_shadow_ensure_built(void);
void host_walk_shadow_update_device_indices(const int *idx, int n);
/* At a quiescent layout change, new_n_local includes the entire initialized tail. */
void host_walk_shadow_update_or_grow_indices(const int *idx, int n, int new_n_local);

inline double host_walk_shadow_symmetric_radius(const HostWalkShadowParticle &p,
                                                 mode_b_radius_policy_t policy)
{
    double ags = 0;
#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
    ags = p.AgsKernelRadius;
#endif
    return nlr_symmetric_radius_from_fields(p.Type, p.KernelRadius, ags, p.Softening, policy);
}

inline const HostWalkShadowParticle *host_walk_shadow_mode_b_leaf(
    const HostWalkShadowParticle *shadow, int n, int j, mode_b_radius_policy_t policy = 0)
{
    if(!shadow || j < 0 || j >= n) {return nullptr;}
    const uint16_t f = shadow[j].Flags;
    if(f & HOST_WALK_SHADOW_FLAG_MODEB_FALLBACK) {return nullptr;}
    if((policy & MODE_B_RADIUS_FORCE_SOFTENING) && (f & HOST_WALK_SHADOW_FLAG_FORCE_SOFT_MISMATCH)) {return nullptr;}
    return &shadow[j];
}

/* Returns the per-j symmetric radius to use under the given policy.
 * Returns 0 when SYMMETRIC should degenerate to ONEWAY for this j's type. */
double mode_b_neighbor_symmetric_radius(int j, mode_b_radius_policy_t policy);

/* Tree-walk path. Fast for spatially-localized queries. APPENDS local-
 * real-particle candidates (P[] indices, a superset -- see above) onto `out` via push_back; the
 * caller passes a (typically `clear()`'d) vector and the walker grows it
 * geometrically as needed. Does NOT clear `out` itself (so callers may
 * accumulate across queries if desired). Does NOT sort.
 *
 * radius_policy controls how SYMMETRIC search uses h_j for non-gas types.
 * Most callers want MODE_B_RADIUS_DEFAULT (gas KR only).
 *
 * Contract: previous int*+capacity signature replaced by
 * std::vector<int>& to remove the per-query num_local-sized allocation
 * the runner used to make ahead of each call (~24 MB × N_active on
 * fire_m11i — a dominant tiny-N cost). Geometric growth
 * via push_back handles correctness for any-size match set without
 * imposing full-pool memory traffic on tiny-N. */
/* j_reach_scale: SYMMETRIC-mode multiplier on the j-side kernel radius
 * (1.0 = legacy). TURB_DIFF_DYNAMIC wide-filter loops pass
 * All.TurbDynamicDiffFac so the Mode B reach matches the Mode A scaled-
 * symmetric NGL. It is the TOTAL j-side scale, not one named factor: a caller
 * whose acceptance test applies further multipliers (ghost exchange folds its
 * safety factor in here) must include them, or the walk searches a smaller
 * neighbourhood than the caller then accepts from.
 */
void mode_b_local_neighbor_walk(const double pos[3],
                                double h_q,
                                unsigned int type_mask,
                                int search_mode,
                                mode_b_radius_policy_t radius_policy,
                                std::vector<int>& out,
                                double j_reach_scale = 1.0);

/* Cross-rank targeted-export support (restores the legacy source-tree export
 * the port dropped). The three
 * public walks below (mode_b_local_neighbor_walk above + the two here) are thin
 * wrappers over ONE shared traversal body, mirroring legacy's 8 ngb_treefind_*
 * wrappers over one codeblock. Legacy templates: system/ngb_codeblock_
 * after_condition_unthreaded.h + hydro/density.cc mode==0/mode==1. */

/* Topleaf reverse map — the READ-ONLY, walk-invariant half of the export
 * machinery. Identifies remote-owned TOP-LEAVES during the walk: post-LET, a
 * shipped remote topleaf's pseudo child is replaced by the imported foreign
 * subtree (let_pack.cc install), so the export event is the OPEN DECISION ON
 * THE TOPLEAF itself — exactly legacy's pseudo-hit set (a pseudo child is
 * reached iff its parent topleaf is opened). SSOT = the DomainNodeIndex[]/
 * DomainTask[] arrays (the same arrays legacy ngb.cc and the modern Ewald
 * export detector use); the map is derived from them, never assumed from slot
 * layout. Those arrays change only in a tree build, so one map is kept and
 * rebuilt only after a build (mode_b_topleaf_map_current); it is read-only
 * during the walk, so ONE instance is safely shared across all walking threads. */
struct ModeBTopleafMap {
    std::vector<int> leaf_of_topnode;               /* [no - All.TreeNodeIndexBase] -> topleaf id, -1 = not a topleaf */
    int topnode_map_size = 0;                       /* valid offsets: [0, topnode_map_size) */
    void build(void);                               /* fill from DomainNodeIndex[0..NTopleaves) */
    /* Returns the topleaf id for internal node `no`, or -1 if not a topleaf. */
    inline int topleaf_of(int no, int tree_base) const {
        const int off = no - tree_base;
        if(off < 0 || off >= topnode_map_size) return -1;
        return leaf_of_topnode[off];
    }
};

/* The map for the current tree, rebuilt only when a tree build has happened since it was last built.
 * Call outside parallel regions; the reference is valid until the next tree build. */
const ModeBTopleafMap &mode_b_topleaf_map_current(void);

/* Build a compact, remote-only pre-order top-level tree for GPU boundary-query pre-filtering
 * in gizmo_gpu_build_queries_from_active(). Uses the exact same predicted node bounds as
 * mode_b_walk_and_export(), pruning pure-local subtrees. Returns >0 node count when valid,
 * or -1 when unavailable/disabled/empty (caller skips filter). */
int mode_b_build_remote_top_filter(int search_mode, unsigned int supply_mask, double j_reach_scale,
                                   std::vector<struct GxTopFilterNode> &out,
                                   double *srm_root_half_out = nullptr);

/* Compact read-only host-DRAM mirror of local tree nodes, Nextnode[], and Father[] for
 * Mode-B host tree walks and host hmaxupdate when GPU_TREE_NODE_ARRAYS_PLACEMENT == 2 places
 * canonical Nodes[]/Extnodes[] in device HBM. Zero mirror allocation on CPU-only or
 * host-placed GPU builds (coherency hooks execute as O(1) no-ops).
 *
 * Retained-memory bound (pure host DRAM, 0 B device HBM):
 *   sizeof(ModeBHostNode) * Numnodestree + sizeof(int) * (2 * TreeParticleSlots + NTopleaves)
 * Vector capacity is retained across tree rebuilds (mode_b_host_tree_invalidate) to avoid
 * page-fault churn and released on full tree teardown (mode_b_host_tree_free).
 *
 * Layout: 128 B (two 64 B cache lines) per local node so ONEWAY walks touch only line 0
 * (center, len, vmax, ti_current, nextnode, sibling, bitflags, father) and SYMMETRIC walks
 * add line 1 (divVmax, hmax_per_type[6], hmax). Kept coherent via full rebuild on
 * force_treebuild / force_refresh_node_moments / restart load, invalidation on teardown /
 * domain decomposition / non-repaired rearrange, and incremental pointer/Father sync on
 * rearrange_particle_sequence (TreeRearrangeBatch), hmax, kick, motion-bound,
 * position-set, and particle-insertion updates. */
struct alignas(64) ModeBHostNode {
    double center[3];
    double len;
    double vmax;
    long long ti_current;
    int nextnode;
    int sibling;
    unsigned int bitflags;
    int father;
    double divVmax;
    double hmax_per_type[6];
    double hmax;
};
static_assert(sizeof(ModeBHostNode) == 128, "ModeBHostNode must span exactly two 64-byte cache lines");
static_assert(offsetof(ModeBHostNode, divVmax) == 64, "ModeBHostNode symmetric fields must start on cache line 1");

struct ModeBHostTreeView {
    const ModeBHostNode *nodes;
    const int *nextnode;
    const int *father;
    int tree_base;
    int num_nodes;
    int tree_slots;
    int ntopleaves;
};

/* Compact query description shared by the host raw walk and the GPU leaf
 * filter.  It deliberately contains no particle pointers: the canonical P /
 * CellP storage is acquired by the GPU TU that consumes it. */
struct ModeBDeviceQuery {
    double pos[3];
    double h_search;
};

struct ModeBHostTreeMutableView {
    ModeBHostNode *nodes;
    int *nextnode;
    int *father;
    int tree_base;
    int num_nodes;
    int tree_slots;
    int ntopleaves;
};

/* Build/refresh the host-DRAM view during an already-global tree-build, moment-refresh,
 * or restart-load phase (never from per-step Mode-B walks, so tiny-N steps never pay
 * O(Numnodestree + NumPart) work). Safe no-op on CPU/host builds or on host OOM. */
void mode_b_host_tree_build(void);
/* Returns non-NULL iff the host-DRAM view is active and valid for the standing tree. */
const ModeBHostTreeView *mode_b_host_tree_view_if_ready(void);
/* Populates *out and returns 1 iff the host-DRAM view is active and valid for in-place
 * standing-tree pointer maintenance (TreeRearrangeBatch); otherwise returns 0. */
int mode_b_host_tree_mutable_view_if_ready(ModeBHostTreeMutableView *out);
/* Lifecycle & incremental coherency hooks (all O(1) no-ops when the view is not active). */
void mode_b_host_tree_invalidate(bool invalidate_particles = true);
void mode_b_host_tree_free(void);
void mode_b_host_tree_sync_node(int no);
void mode_b_host_tree_sync_nodes(const int *nodes, int n, bool include_grav = true);
void mode_b_host_tree_sync_nodes_from_device(const int *node_list_dev, int n, const int *node_list_host = nullptr, bool include_grav = true);
void mode_b_host_tree_refresh_nodes_from_device(void);
void mode_b_host_tree_swap_father(int a, int b);
void mode_b_host_tree_on_insert(int iparent, int ichild, int next_after_parent,
                                int father, int ptype, double htmp, double new_hmax);
/* Monotonic epoch advanced whenever any standing-tree bound (len, vmax, divVmax,
 * hmax_per_type, ti_current, or topology) mutates — regardless of whether the host
 * tree mirror is active — so split-prep caches never serve stale live node bounds. */
uint64_t mode_b_host_tree_bound_epoch(void);
void     mode_b_host_tree_note_bound_change(void);
static inline uint64_t mode_b_tree_bound_epoch(void) { return mode_b_host_tree_bound_epoch(); }
static inline void     mode_b_tree_note_bound_change(void) { mode_b_host_tree_note_bound_change(); }

/* Read-only top-leaf geometry and canonical symmetric node-bound prediction at `ti_now`.
 * Uses the host tree snapshot `hv` when available and falls back to live Nodes[]/Extnodes[],
 * sharing the exact drift-widening, radius-growth, and MODE_B_NODE_H_SLACK logic of the walker. */
void mode_b_predict_topleaf_bounds(int leaf_node,
                                   const ModeBHostTreeView *hv,
                                   integertime ti_now,
                                   unsigned int type_mask,
                                   double j_reach_scale,
                                   integertime *last_ti,
                                   double *last_dt_widen,
                                   double center_out[3],
                                   double *len_out,
                                   double *node_h_out,
                                   double *vmax_out,
                                   double *divvmax_out);

/* Per-query export sink — the WRITE half. add() records, for the CURRENT
 * query, the DomainNodeIndex start-nodes to export to each owning peer task
 * (legacy pseudo-node export: after_condition_unthreaded.h:19-67). Reused
 * across queries: ensure_size() once per call, clear_all() per query (retains
 * capacity). Write-only during the walk, so each thread owns its OWN instance
 * (no shared export counter). The peers a query reached are kept in
 * touched_peers, so clearing and reading a query's exports cost what the query
 * touched, never a pass over every rank. */
struct ModeBExportSink {
    std::vector<std::vector<int>> nodes_per_peer;   /* [owner_task] -> DomainNodeIndex list */
    std::vector<int> touched_peers;                 /* peers with exports for the current query */
    void ensure_size(int ntask) {
        if((int)nodes_per_peer.size() != ntask) {nodes_per_peer.assign(ntask, std::vector<int>{}); touched_peers.clear();}
    }
    void clear_all() { for(int p : touched_peers) {nodes_per_peer[p].clear();} touched_peers.clear(); }
    void add(int owner_task, int domain_node_index) {
        std::vector<int> &nodes = nodes_per_peer[owner_task];
        if(nodes.empty()) {touched_peers.push_back(owner_task);}
        nodes.push_back(domain_node_index);
    }
    /* The touched peers in ascending rank order: the order a scan over every rank gives. */
    const std::vector<int> &sorted_touched_peers() { std::sort(touched_peers.begin(), touched_peers.end()); return touched_peers; }
};

/* SENDER walk (legacy mode==0): walk the local tree from the root; at every
 * remote pseudo-node the query reaches, record a targeted export into
 * `exporter` (the owner peer + that node's DomainNodeIndex). Optionally also
 * append local real-particle candidates to `cand_out` in the SAME traversal
 * (pass nullptr to skip: the walk then records exports only, and does not descend
 * -- or drift -- the local topleaves it opens). Passing cand_out != nullptr is the FUSED legacy
 * mode==0 walk: one traversal, two sinks, each gated by its own predicate
 * (candidates by the per-type leaf test, exports by the scalar reach) — see
 * the ModeBWalkReach table in mode_b_local_walker.cc. */
struct SourceReachSplitPrep;

void mode_b_walk_and_export(const double pos[3],
                            double h_q,
                            unsigned int type_mask,
                            int search_mode,
                            mode_b_radius_policy_t radius_policy,
                            std::vector<int>* cand_out,
                            const ModeBTopleafMap& topleaf_map,
                            ModeBExportSink& sink,
                            double j_reach_scale = 1.0);

/* Raw-leaf variant for device-resident particles.  It has the same tree and
 * export traversal as mode_b_walk_and_export(), but every local leaf is
 * appended (in walk order) without reading P[]/CellP[] or applying the stale
 * particle envelope predicate. */
void mode_b_walk_and_export_raw(const double pos[3],
                                double h_q,
                                unsigned int type_mask,
                                int search_mode,
                                mode_b_radius_policy_t radius_policy,
                                std::vector<int>* cand_out,
                                const ModeBTopleafMap& topleaf_map,
                                ModeBExportSink& sink,
                                double j_reach_scale = 1.0);

void mode_b_local_neighbor_walk_raw(const double pos[3], double h_q,
                                    unsigned int type_mask, int search_mode,
                                    mode_b_radius_policy_t radius_policy,
                                    std::vector<int>& out,
                                    double j_reach_scale = 1.0);

/* Split symmetric pure-export walk: when `split_prep` is valid and the query lies inside an
 * owned top-leaf cube, splits r < max(h_q, s*h_j) into a narrow ONEWAY h_q top-tree walk plus a
 * direct scan of the query's SourceReachEntry list (gated by live node bounds), falling back to
 * mode_b_walk_and_export() otherwise.  `leaf_scratch` is a per-thread reused buffer. */
void mode_b_walk_and_export_split(const double pos[3],
                                  double h_q,
                                  unsigned int type_mask,
                                  int search_mode,
                                  mode_b_radius_policy_t radius_policy,
                                  const ModeBTopleafMap& topleaf_map,
                                  const SourceReachSplitPrep& split_prep,
                                  std::vector<int>& leaf_scratch,
                                  ModeBExportSink& sink,
                                  double j_reach_scale = 1.0);

/* RECEIVER walk (legacy mode==1): for each exported start-node in
 * node_list[0..n_nodes) (a DomainNodeIndex, -1 terminates early), resume the
 * walk from that node's children and stop when the walk re-enters the
 * top-level tree (BITFLAG_TOPLEVEL) — the bounded subtree resume from
 * hydro/density.cc:272,351 + codeblock:74-81. Appends local candidates to
 * `out`. No export. */
void mode_b_walk_from_start_nodes(const double pos[3],
                                  double h_q,
                                  unsigned int type_mask,
                                  int search_mode,
                                  mode_b_radius_policy_t radius_policy,
                                  const int *node_list,
                                  int n_nodes,
                                  std::vector<int>& out,
                                  double j_reach_scale = 1.0);

void mode_b_walk_from_start_nodes_raw(const double pos[3],
                                      double h_q,
                                      unsigned int type_mask,
                                      int search_mode,
                                      mode_b_radius_policy_t radius_policy,
                                      const int *node_list,
                                      int n_nodes,
                                      std::vector<int>& out,
                                      double j_reach_scale = 1.0);

/* GPU leaf filtering for a raw CSR.  Returns 1 and fills host CSR on success;
 * returns 0 without mutating the output when the device path is unavailable,
 * too small, or cannot reserve its bounded workspace. */
int mode_b_gpu_filter_drift_filter(const ModeBDeviceQuery *queries_host,
                                   int n_queries,
                                   const int *raw_row_off_host,
                                   const int *raw_leaves_host,
                                   size_t n_raw,
                                   unsigned int type_mask,
                                   int search_mode,
                                   mode_b_radius_policy_t radius_policy,
                                   double j_reach_scale,
                                   std::vector<int>& out_row_off,
                                   std::vector<int>& out_cands);

/* Exact one-way overlap test between query sphere (pos, h_q) and a single tree
 * node's widened AABB at All.Ti_Current. Used to prune cached export start-nodes
 * when an iterative one-way search shrinks h_q below its cached envelope radius. */
int mode_b_oneway_node_overlaps_query(const double pos[3], double h_q, int node_no);

/* Targeted-export eligibility gate RETIRED. Every Mode-B loop now
 * routes via targeted export: the sender's SYMMETRIC node prune uses the cross-rank
 * PER-TYPE band (mode_b_node_symmetric_radius), which dominates every radius_policy
 * (allvars.h invariant; seed capped at MaxKernelRadius, kernel/AGS radii <=
 * MaxKernelRadius by construction, FS seeded uncapped) and is cross-rank-fresh (S2
 * DomainNODE exchange + force_update_hmax post-density exchange). The historical
 * gas-kernel-only restriction (gas-biased scalar hmax under-covered non-gas / AGS /
 * ForceSoftening loops: sink_env1/2/feed/swk, ags_force, grain) is gone. The
 * broadcast source path in neighbor_loop_runner.cc is now compile-time-dead cleanup
 * debt (targeted_export_ok hard-coded true), pending physical deletion. */

/* Lazy-drift contract for Mode B: the walk records candidates without reading their positions,
 * this drifts each of them to the current time (drift_particle, which returns at once for one
 * already current), marks their kernel radii dirty for the spatial index, and then keeps, in place
 * and in walk order, exactly those satisfying the query (pos, h_q) at their current position and
 * radius -- the same query, mask, mode, policy and reach scale the walk was given.  The pair kernel
 * then reads drifted P[j] for an exact neighbour set.
 *
 * NOT thread-safe with concurrent drift / tree mutation. Caller serializes.
 */
void mode_b_drift_and_filter_candidates(const double pos[3],
                                        double h_q,
                                        unsigned int type_mask,
                                        int search_mode,
                                        mode_b_radius_policy_t radius_policy,
                                        double j_reach_scale,
                                        std::vector<int>& cands);

/* Batched Mode-B lazy drift: collects distinct stale local candidates across all queries
 * using strictly O(N_stale_touched) memory (no O(num_local) allocation), drifts them in
 * parallel on host threads via drift_particle() (never invoking Kokkos/arena/move_particles),
 * and issues one bulk gizmo_mark_kernel_radius_dirty_indices() call. Returns 0 on success,
 * nonzero on allocation failure BEFORE mutating any particle (caller falls back to per-query
 * mode_b_drift_and_filter_candidates). */
int mode_b_drift_distinct_candidates(const std::vector<std::vector<int>>& per_active_cands);

/* Read-only post-drift candidate filter: compacts cands in place (preserving walk order)
 * keeping exactly those satisfying (pos, h_q, type_mask, search_mode, radius_policy, j_reach_scale).
 * Thread-safe across distinct cands vectors once all candidates are drifted to All.Ti_Current. */
void mode_b_filter_candidates_post_drift(const double pos[3],
                                         double h_q,
                                         unsigned int type_mask,
                                         int search_mode,
                                         mode_b_radius_policy_t radius_policy,
                                         double j_reach_scale,
                                         std::vector<int>& cands);

size_t mode_b_filter_candidates_post_drift_slice(const double pos[3],
                                                 double h_q,
                                                 unsigned int type_mask,
                                                 int search_mode,
                                                 mode_b_radius_policy_t radius_policy,
                                                 double j_reach_scale,
                                                 int *cands,
                                                 size_t n);

/* Batched parallel variant of mode_b_drift_and_filter_candidates() across a query batch:
 * processes queries in bounded chunks, deduplicating undrifted local candidates per chunk
 * (drifting them in OpenMP and marking kernel-radius dirty once per chunk), then filters
 * every query's candidate vector in parallel in exact walk order. Below tiny-N cutoff or on
 * allocation failure before drift, falls back to the non-allocating serial per-query helper. */
void mode_b_drift_and_filter_candidates_batch(const double *queries_4xN,
                                              size_t n_queries,
                                              unsigned int type_mask,
                                              int search_mode,
                                              mode_b_radius_policy_t radius_policy,
                                              double j_reach_scale,
                                              std::vector<std::vector<int>>& per_active_cands);

#endif /* MODE_B_LOCAL_WALKER_H */
