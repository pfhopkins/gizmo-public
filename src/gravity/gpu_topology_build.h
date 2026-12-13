/* gpu_topology_build.h
 *
 * GPU tree-build orchestration: assigns local particles to topleaves via
 * device-side Peano walk, computes 128-bit Morton keys, sorts particles
 * within each topleaf range, and emits internal-node topology directly
 * into the SoA `Nodes_dev` mirror.
 *
 * Internal scratch lives in static SharedSpace buffers, reused across
 * tree builds.  Lifecycle: data path allocates / grows on first call;
 * gpu_topology_build_release() frees at shutdown.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#ifndef GIZMO_GPU_TOPOLOGY_BUILD_H
#define GIZMO_GPU_TOPOLOGY_BUILD_H


#ifdef __cplusplus
extern "C" {
#endif

/* 6.5c2 data path: for each particle in [0..npart) (= NumPart for the
 * caller), compute its (Peano, Morton) keys, walk TopNodes to find its
 * topleaf, bucket the particle into that topleaf's range in sorted_idx,
 * and Morton-sort within each range.  After this returns, the scratch
 * accessors below provide:
 *
 *   sorted_idx[topleaf_start[t] .. topleaf_start[t] + topleaf_count[t])
 *       -- particle indices in topleaf t, sorted by Morton key
 *   topleaf_start[NTopleaves] = npart   (end-of-buckets sentinel)
 *
 * Pre-conditions:
 *   - gpu_particles_arena_acquire() has been called (P_dev populated).
 *   - TopNodes / DomainNodeIndex are populated on host (i.e.
 *     force_create_empty_nodes has run).
 *
 * mp (optional): when non-NULL, build the tree over the subset P[mp[i].index]
 * for i in 0..npart-1 (e.g. SUBFIND per-species / collective unbinding). When
 * NULL, build over P[0..npart-1] (full/identity). The pipeline is slot-indexed;
 * the slot->particle map is owned by this TU's scratch and consumed through
 * gpu_topology_emit_bfs (freed by gpu_topology_build_release).
 *
 * Returns 0 on success. */
struct unbind_data;
int gpu_topology_build_data_path(int npart, const struct unbind_data *mp);

/* Read-only accessors.  Return NULL / 0 before data_path has run.
 * Buffers live in SharedSpace -- safe for both host and device reads. */
const int *gpu_topology_build_sorted_idx(void);
const int *gpu_topology_build_topleaf_start(void);   /* [NTopleaves + 1] */
const int *gpu_topology_build_topleaf_count(void);   /* [NTopleaves]     */
/* [npart] -- the top-leaf each particle was bucketed under.  That is the leaf its position falls in,
 * except for a particle kept under the leaf it hung from in the standing tree (see below). */
const int *gpu_topology_build_particle_topleaf(void);
/* Zero-copy host pointer to particle_topleaf[0..npart) on CPU-only Kokkos builds; NULL on GPU builds. */
const int *gpu_topology_build_particle_topleaf_host_ptr(int npart);
/* Returns npart if the most recent full-tree (mp==NULL) GPU build populated particle_topleaf[0..npart)
 * and BFS topology cleanly; returns -1 otherwise (subset builds, stale/failed builds). */
int gpu_topology_build_particle_topleaf_full_npart(void);
/* Returns 1 if the most recent GPU build used a subset slot->particle map (mp != NULL). */
int gpu_topology_build_slot_map_active(void);

/* One record per multi-particle tree leaf (TREE_LEAF_BUCKET_SIZE > 1), emitted by
 * gpu_topology_emit_bfs() and kept alive through let_run_exchange() until released by
 * gpu_topology_build_release_leaf_chain() or gpu_topology_build_release(). */
struct LeafChainRecord {
    int range_first;   /* first member, as an index into the build's sorted order */
    int count;         /* members, always >= 2 */
    int parent_abs;    /* the node they hang from, as an absolute tree index */
    int successor;     /* where the walk goes after this leaf; filled in after threading */
};

/* BFS topology emission: take the Morton-sorted-per-topleaf
 * data laid out by gpu_topology_build_data_path and emit internal-node
 * topology (center, len, father, suns_backup) directly into the
 * gpu_gravity_tree SoA mirror.
 *
 * Pre-conditions:
 *   - gpu_topology_build_data_path has populated sorted_idx / topleaf_*.
 *   - gpu_gravity_tree_acquire has seeded SoA from CPU AoS for the topnode
 *     range (topleaves' geometry already there from force_create_empty_nodes
 *     + seed_from_aos).
 *   - Numnodestree (host) holds the post-topnode-skeleton end of the SoA;
 *     new GPU-built nodes start at this offset.
 *
 * On success: SoA holds the full inside-topleaf topology.  *new_node_count
 * is set to the new value of Numnodestree (= old value + #nodes emitted).
 *
 * Return codes:
 *    0   success
 *    1   MaxNodes overflow during emission (retry path not yet implemented)
 *    2   collocation detected: a sub-range of >1 particles share full LCP
 *        (= 126 bits).  RNG-fallback branch not yet implemented.
 *    >=3 other failure (allocation, missing dependencies, etc.).
 *
 * `start_node_index` -- the SoA index at which the BFS may begin allocating
 * new internal nodes (= Numnodestree at call time). */
int gpu_topology_emit_bfs(int start_node_index, int *new_node_count_out);

/* Node-index boundaries [bounds[L], bounds[L+1]) for each BFS level L in [0, nlevels)
 * emitted by the most recent successful gpu_topology_emit_bfs(). Every node in level L
 * has its father strictly below bounds[L], so nodes within one level can reduce into
 * their fathers concurrently in reverse level order. Returns nlevels (0 if unavailable). */
int gpu_topology_bfs_level_bounds(const int **bounds_out);
void gpu_topology_invalidate_bfs_levels(void);

/* Device kernel: copy GPU-built geometry (center, len) from SoA back into
 * the SharedSpace AoS Nodes_base[] array for [first_soa_idx, last_soa_idx).
 * Called on [topnode_end, numnodes) after gpu_topology_emit_bfs() so that
 * gpu_moment_refresh (whose mr_writeback_node_ reads Nodes_base[k].len) sees
 * valid geometry for BFS-emitted internal nodes; u.suns is omitted because
 * gpu_nextnode_thread consumes SoA suns_backup directly and
 * gpu_topology_writeback_d_to_aos overwrites AoS u.d afterwards.
 *
 * Returns 0 on success. */
int gpu_topology_writeback_to_aos(int first_soa_idx, int last_soa_idx);

/* Retained attachment, for a whole-tree rebuild that happens without a domain decomposition on the
 * same step.  Particles drift across top-leaf boundaries between decompositions, so by the time such a
 * build runs some of this rank's particles fall geometrically in top-leaves another rank owns.  They
 * cannot be bucketed there -- the pseudo-particle exchange overwrites that node afterwards and the
 * subtree holding them is left unreachable from the root, absent from every rank's multipole moments.
 *
 * gpu_topology_prepare_retained_attachment() runs BEFORE the build, while the standing tree is still
 * intact, and keeps each such particle under the top-leaf it hung from there.  It also computes the
 * keys and leaves the following gpu_topology_build_data_path() would otherwise compute, so the
 * classification costs no extra pass over the particles.
 *
 * topology_valid: whether the standing tree's Father[] links still describe these particles.  When it
 * is false they are not consulted; the caller is told how many crossers there are so it can restore
 * geometric ownership (a repartition) before building.
 *
 * *n_crossed_out     -- particles whose current top-leaf belongs to another rank.
 * *n_unrecovered_out -- of those, how many no owned top-leaf could be recovered for.  Nonzero with a
 *                       valid standing tree means the tree and the particles disagree; it is a stop,
 *                       not a recoverable state.
 * *n_outside_extent_out -- particles outside the extent the domain was built on.  Their keys would be
 *                       wrong, so none is computed for them; nonzero asks for a full decomposition.
 *
 * Returns 0 on success. */
int gpu_topology_prepare_retained_attachment(int npart, int topology_valid,
                                             long *n_crossed_out, long *n_unrecovered_out,
                                             long *n_outside_extent_out);

/* Drop a prepared plan, so a build the stage above does not cover cannot consume keys and attachments
 * computed for a different set of particles. */
void gpu_topology_forget_prepared(void);

/* Grow the nodes holding a retained particle so their cubes cover where it actually is.  Call after
 * gpu_topology_finalize_father (which establishes the particle Father[] links) and before the moments
 * and the pseudo-particle exchange (which carries the grown top-leaf length to the other ranks).
 * Returns 0 on success; a no-op when nothing was retained. */
int gpu_topology_grow_retained_paths(void);

/* Free internal SharedSpace scratch.  Idempotent. */
/* Finish the leaves that hold more than one particle.  Both are no-ops at a leaf size of one.
 * _assign_fathers runs after Father[] is cleared and before the moments; _materialize runs after the
 * successor threading and before the tree is written back or exported. */
int gpu_leaf_chain_assign_fathers(void);
int gpu_leaf_chain_materialize(void);
/* Returns 1 if the most recently completed GPU tree build emitted any multi-particle leaf records. */
int gpu_topology_build_had_multi_particle_leaves(void);
/* Read-only accessor for the retained multi-particle leaf chain records (full-tree builds with
 * TREE_LEAF_BUCKET_SIZE > 1 only; returns NULL and *count_out = 0 otherwise). */
const struct LeafChainRecord *gpu_topology_build_leaf_chain(int *count_out, int *sorted_npart_out);
/* Release the retained multi-particle leaf chain records once let_run_exchange() finishes. Idempotent. */
void gpu_topology_build_release_leaf_chain(void);

void gpu_topology_build_release(void);

/* Device memory the one-pass top-leaf sort takes for a build over npart particles (0 where it is not used): the keys and
 * values it allocates, and an estimate of the working space the GPU library allocates for the sort outside GIZMO's
 * accounting.  Taken only when the device has room at the time, and freed after the sort, so it is optional memory,
 * outside the reserve a run must fit. */
void gpu_topology_build_optional_device_bytes(long long npart, long long *sort_buffers, long long *workspace_estimate);

#ifdef __cplusplus
}
#endif


#endif /* GIZMO_GPU_TOPOLOGY_BUILD_H */
