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

/* Wave 3 zero-H2D device LET install directly from a DeviceSpace receive buffer (d_recv_buf).
 * Host cuts blocks from tiny headers only (never touches received wire payload); GPU validates
 * all kind bytes, span alignment, and trailing zero padding, plans exact per-block byte offsets,
 * and decodes/relinks/installs into Nodes[], Extnodes[], ForeignLeaf*, g_foreign_remote_id,
 * and the GPU tree SoA mirror in one fenced sequence.
 *
 * Returns:
 *   -1 : all peers and blocks installed cleanly.
 *   >=0: lowest failing decode/link block index (*bad_peer_out == -1).
 *   -2 : device scratch allocation declined (nothing written; caller may fall back to host).
 *   -3 : device fault / controlled stop requested (slots may be partially written).
 *   -4 : malformed peer stream or invalid host peer/block descriptor (zero slots written;
 *        *bad_peer_out receives the lowest failing peer index if non-NULL). */
struct let_install_dev_peer {
    long long stream_off;
    long long span;
    int       sender;
    int       rcount;
    int       blk_begin;
    int       blk_end;
};
struct let_install_dev_block {
    int    peer_idx;
    int    j0, j1;
    int    slot_base;
    int    lo, hi, exit_to;
    size_t rid_off;
};
long long gpu_let_install_device_window(const unsigned char *d_recv_buf, size_t recv_bytes,
                                        const struct let_install_dev_peer *peers_host, int n_peers,
                                        const struct let_install_dev_block *blocks_host, int n_blocks,
                                        integertime ti_build, struct let_wire_kind_sizes kind_sizes,
                                        int foreign_id_cap, int *foreign_remote_id_host,
                                        int foreign_remote_id_cap, int *bad_peer_out);

/* Release persistent LET install slot buffers (used by gpu_let_install_blocks()) before Kokkos::finalize(). */
void gpu_let_install_ring_release(void);
/* OOM reclaim hook: frees persistent LET install slot buffers only when idle (not acquiring
 * or synchronously borrowed by gpu_let_install_blocks()). */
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
