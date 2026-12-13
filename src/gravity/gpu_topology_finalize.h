/* gpu_topology_finalize.h
 *
 * Final stage of GPU tree-build: replaces the sibling / father / Father[]
 * outputs of force_update_node_recursive with three GPU passes.
 *
 *   gpu_topology_finalize_father()    Writes soa->father[k] for every
 *                                     internal node and Father[i] for every
 *                                     particle child in one kernel that
 *                                     scans soa->suns_backup.
 *
 *   gpu_topology_finalize_sibling()   Writes soa->sibling[k] for every
 *                                     internal node by walking up the father
 *                                     chain to find the next occupied
 *                                     sibling-or-aunt slot.  Pre-condition:
 *                                     finalize_father has run.
 *
 *   gpu_topology_writeback_d_to_aos() Pushes soa->sibling and soa->father
 *                                     back into Nodes_base[k].u.d.{sibling,
 *                                     father} for legacy CPU walks.  Clobbers
 *                                     u.suns via the union — safe because
 *                                     soa->suns_backup is the SoA truth.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#ifndef GIZMO_GPU_TOPOLOGY_FINALIZE_H
#define GIZMO_GPU_TOPOLOGY_FINALIZE_H


#ifdef __cplusplus
extern "C" {
#endif

/* Father pass.  Writes:
 *   - soa->father[k] for k in [0, n) (n = Numnodestree).  Index k=0 (root)
 *     gets -1.
 *   - Father[i] for i in [0, TreeParticleSlots) (UVM-mirrored host array).
 * Pre-condition: soa->suns_backup populated for [0, n).  Returns 0 on
 * success. */
int gpu_topology_finalize_father(int n);

/* Sibling pass.  Writes soa->sibling[k] for k in [0, n).
 * Pre-condition: finalize_father has run (reads soa->father).  Returns 0
 * on success. */
int gpu_topology_finalize_sibling(int n);

/* AoS writeback for d.sibling/d.father.  Host loop over
 * [0, n).  Idempotent.  Returns 0 on success. */
int gpu_topology_writeback_d_to_aos(int n);

/* GPU kernel that resets per-node ephemeral fields (Ti_current, dp, Ti_lastkicked, Flag, optional payloads) after topology
 * finalize and before moment_refresh accumulates fresh moments.  Operates
 * on the absolute Nodes[] index range [TreeNodeIndexBase .. TreeNodeIndexBase+n).  On the CPU
 * path FUNR does this work inline; on the GPU path FUNR is retired
 * so this kernel takes its place.  Returns 0 on success. */
int gpu_node_reset_ephemeral(int n);

/* Father[] is UVM (SharedSpace) on GPU build so the GPU father
 * kernel can write into it directly and host readers page-fault on touch.
 * These wrappers keep the kokkos_malloc/free out of forcetree.cc (non-GPU TU
 * has no Kokkos include). */
int  *gpu_father_alloc(int tree_particle_slots);   /* returns NULL on failure */
void  gpu_father_free(int *p);
int   gpu_father_is_shared_ptr(const int *p);      /* 1 iff p is the single currently active main-tree Father[] block owned by gpu_father_alloc (host-serial tree lifecycle; excludes host mymalloc Father in Subfind) */

/* Extend the same UVM-allocator pattern to Nodes_base, Extnodes_base
 * and Nextnode: all four tree-storage arrays live in SharedSpace,
 * so GPU kernels can read/write them directly and the host writeback
 * loops over node-count are replaced with single-pass GPU kernels.
 *
 * NODE / extNODE struct definitions live in forcetree.h (which this TU
 * includes); the helpers take byte counts so callers stay struct-agnostic. */
void *gpu_tree_alloc_bytes(size_t bytes, const char *label);  /* generic SharedSpace alloc; label names the buffer */
void *gpu_tree_alloc_host_built_bytes(size_t bytes, const char *label);  /* as above, for Nodes / Extnodes / imported-leaf sidecars (placed per GPU_TREE_NODE_ARRAYS_PLACEMENT) */
void  gpu_tree_free_bytes(void *p);        /* matching free */
void  gpu_tree_free_bytes_batch(void *const *ptrs, int count); /* batch async host-prefetch + single sync + free */
int   gpu_tree_node_arrays_on_device(void); /* 1 iff GPU_TREE_NODE_ARRAYS_PLACEMENT == 2 on a non-host default Kokkos space */
int   gpu_tree_storage_on_device(void);     /* 1 iff GPU_TREE_STORAGE_PLACEMENT == 2 on a non-host default Kokkos space */
void  gpu_tree_fill_int(int *ptr, size_t count, int value); /* initialize a SharedSpace int array on the default space */
void  gpu_tree_copy_to_host_bytes(void *dst_host, const void *src_shared, size_t bytes); /* bulk staged DMA copy from SharedSpace to HostSpace */
void  gpu_tree_copy_device_bytes(void *dst_shared, const void *src_shared, size_t bytes); /* device-side copy between SharedSpace tree allocations */

/*! Put a shared-space block into the state its release is cheapest from; call it
 *  immediately before releasing one.  gpu_tree_free_bytes and the gravity-tree mirror
 *  already do; gpu_father_free does NOT, because the measurement that justifies this
 *  covered the node arrays and the mirror and did not cover Father[].  Blocks whose
 *  length was never recorded are left alone. */
void  gizmo_gpu_prepare_shared_for_free(void *ptr);
/* Batched version: enqueue async host prefetches for N blocks, then wait once before freeing all N. */
int   gizmo_gpu_prepare_shared_for_free_async(void *ptr);
void  gizmo_gpu_prepare_shared_for_free_sync(void);
/*! Move `n` ranges of recorded shared blocks to the device and wait, before a kernel that touches
 *  all of them; a no-op except on HIP.  See the definition for the measurement behind it. */
void  gizmo_gpu_prefetch_shared_to_device(int n, void *const *ptrs, const size_t *bytes, const char *what);
/*! Tell the driver which side a shared block belongs to: 0 none / 1 host / 2 device, the
 *  three values the particle-storage knob already uses.  An unhinted managed block settles
 *  where it is FIRST TOUCHED, so one the host fills and the device reads stays host-resident
 *  and is fetched a page at a time for the whole of every device read of it. */
void  gizmo_gpu_place_shared(void *p, size_t nbytes, int placement, const char *what);

/* GPU-packed host-DRAM mirror for Mode-B walks when tree node/storage arrays are device-placed:
 * streams compact 128 B ModeBHostNode + (Nextnode, Father) directly from HBM into grow-only
 * host-preferred SharedSpace buffers. Returns 0 on success, -1 on non-GPU / OOM fallback. */
struct ModeBHostNode;
int   gpu_mode_b_host_tree_pack(struct ModeBHostNode **nodes_out, int **nextnode_out, int **father_out,
                                int num_nodes, int tree_slots, int ntopleaves, int n_part_copy);
int   gpu_mode_b_host_tree_sync_nodes_device(struct ModeBHostNode *dst_nodes, const int *node_list_dev,
                                             int n, int tree_base, int num_nodes);
int   gpu_mode_b_host_tree_refresh_all_nodes(struct ModeBHostNode *dst_nodes, int num_nodes);
void  gpu_mode_b_host_tree_free(void);

#ifdef __cplusplus
}
#endif


#endif /* GIZMO_GPU_TOPOLOGY_FINALIZE_H */
