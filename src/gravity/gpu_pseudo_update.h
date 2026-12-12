/* gpu_pseudo_update.h
 *
 * GPU/SoA-native replacements for the three CPU end-game stages that run
 * after gpu_topology_writeback_d_to_aos in force_treebuild (and in
 * force_refresh_node_moments):
 *
 *   6.7a  gpu_force_flag_localnodes()    replaces force_flag_localnodes()
 *   6.7b  gpu_scatter_pseudo_to_soa()    post-exchange AoS→SoA scatter
 *   6.7c  gpu_topnode_moment_resum()     replaces force_treeupdate_pseudos()
 *
 * The trailing gpu_gravity_tree_mark_all_dirty() call and the entire
 * mark_dirty/dirty_/seed_dirty_ machinery have been removed.
 * The SoA stays authoritative throughout: build kernels populate it, the
 * GPU drift kernel updates it in-place per stale-Ti_current node.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#ifndef GIZMO_GPU_PSEUDO_UPDATE_H
#define GIZMO_GPU_PSEUDO_UPDATE_H


#ifdef __cplusplus
extern "C" {
#endif

/* Bitflag pass.  Three GPU parallel_for waves up father_soa:
 *   1. BITFLAG_TOPLEVEL              from each DomainNodeIndex[i]
 *   2. BITFLAG_INTERNAL_TOPLEVEL     from parent of each DomainNodeIndex[i]
 *   3. BITFLAG_DEPENDS_ON_LOCAL_ELEMENT  from each ThisTask-owned topleaf
 * Then mirrors bitflags_soa[0..NTopnodes) → Nodes[].u.d.bitflags (AoS) so
 * that force_exchange_pseudodata (still CPU) can read correct
 * bitflags from AoS.  Replaces force_flag_localnodes().  Returns 0 on
 * success. */
int gpu_force_flag_localnodes(void);

/* After force_exchange_pseudodata() has scattered foreign-rank
 * pseudo moments into AoS Nodes[], copy them into the corresponding SoA
 * slots so the SoA is authoritative for all topleaf nodes.  O(NTopleaves)
 * CPU loop.  Returns 0 on success. */
int gpu_scatter_pseudo_to_soa(void);

/* Mirror a contiguous batch of `n` imported decoded records starting at absolute node index
 * `no_first` into the SoA `m`, streaming one field array at a time. */
struct gpu_gravity_tree_soa_t;
struct LETNodeWire;
void gpu_mirror_publish_imported_batch(struct gpu_gravity_tree_soa_t *m, int no_first,
                                       const struct LETNodeWire *recs, int n);
void gpu_mirror_publish_imported_node(struct gpu_gravity_tree_soa_t *m, int no, const struct LETNodeWire *rec);
/* The LET install's decode-and-store pass on the device (GPU_TREE_PASSES_ON_DEVICE): -1 = every block installed, >= 0 = the lowest
   failing block, -2 = not taken (no device copy; nothing written), -3 = device failure (controlled stop requested; slots may be
   partially written, caller must not fall back to host install). */
struct let_install_block;
struct let_wire_kind_sizes;
long long gpu_let_install_blocks(const unsigned char *recv_buf, size_t recv_bytes, const struct let_install_block *blocks, int nblocks,
                                 integertime ti_build, struct let_wire_kind_sizes kind_sizes, int foreign_id_cap,
                                 int *foreign_remote_id_host, int foreign_remote_id_cap);

/* Synchronous SoA-only LET install for discrete-HBM builds (!GPU_TREE_PASSES_ON_DEVICE):
 * uploads <= 64 MiB windows (>= 1 MiB via GIZMO's pinned staging ring; < 1 MiB via
 * single-stream direct copies behind one fence; > 64 MiB chunked along block boundaries)
 * into a persistent HBM slot and decodes foreign SoA fields directly in HBM before
 * returning, avoiding CPU->HBM xGMI page faults during treewalk and avoiding concurrent
 * HMM/SVM lock contention with host AoS decode.
 * Contract:
 *   - Unlike gpu_let_install_blocks() (where blocks[i].kinds_off is the sender's kind-array
 *     base), gpu_let_install_soa_enqueue() expects blocks[i].kinds_off to already include j0
 *     (i.e. offset of this block's first kind byte within win_buf).
 * Returns 0 = installed cleanly, -2 = declined (nothing written; caller runs host SoA publish),
 * -3 = device/decode failure (controlled stop requested; caller must not fall back). */
int gpu_let_install_soa_enqueue(const unsigned char *win_buf, size_t win_bytes,
                                const struct let_install_block *blocks, int nblocks,
                                integertime ti_build, struct let_wire_kind_sizes kind_sizes);
/* Drain any in-flight async SoA-only LET install slots (O(1) flag check when idle).
 * Returns 0 on success, -3 on device/decode failure (controlled stop requested). */
int gpu_let_install_soa_finish(void);
/* Release persistent LET install ring buffers and Kokkos execution spaces before Kokkos::finalize(). */
void gpu_let_install_ring_release(void);
/* OOM reclaim hook: frees persistent ring buffers only when no slot is in flight, acquiring,
 * or synchronously borrowed by gpu_let_install_blocks(). */
int gpu_let_install_ring_trim_if_idle(void);

/* Mirror a single AoS field write into the corresponding SoA
 * slot.  Used by let_unpack_and_install to redirect a local topleaf's
 * nextnode at the foreign subtree root inside SoA, since the topleaf's SoA
 * entry was last populated by the GPU build pipeline (which knew nothing
 * about LET).  abs_idx is the full Node index. */
int gpu_set_soa_nextnode(int abs_idx, int new_nextnode);

/* Sibling twin of gpu_set_soa_nextnode (same role for u.d.sibling).  Used by the
 * MAINTAIN_TREE_IN_REARRANGE pointer fixups to keep the SoA node thread coherent
 * with their AoS edits between full tree builds. */
int gpu_set_soa_sibling(int abs_idx, int new_sibling);

/* Bitflags twin of gpu_set_soa_nextnode: mirror one node's AoS bitflags word into its SoA slot. */
int gpu_set_soa_bitflags(int abs_idx, unsigned int new_bitflags);

/* Mirror one foreign node's leaf_tag update into the SoA foreign-leaf sidecar (used when
 * an on-demand LET patch attaches children to a previously truncated foreign node). */
int gpu_set_soa_foreign_leaf_tag(int abs_idx, int new_tag);

/* Re-sum ancestor topnode moments directly in SoA after the
 * foreign pseudo data is in place (i.e. after gpu_scatter_pseudo_to_soa).
 * Recursive CPU walk of the topnode tree (all NTopnodes nodes; typically
 * O(100-1000) so CPU is fine).  Reads/writes SoA bitflags, s, mass,
 * node_vs, hmax, vmax, divVmax, N_part, maxsoft + all conditional payloads.
 * Replaces force_treeupdate_pseudos().  Returns 0 on success. */
int gpu_topnode_moment_resum(void);

#ifdef __cplusplus
}
#endif


#endif /* GIZMO_GPU_PSEUDO_UPDATE_H */
