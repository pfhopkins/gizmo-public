/* gpu_topology_build.cc
 *
 * GPU tree-build data path: per-particle Peano-walk to topleaf, 128-bit
 * Morton key, parallel histogram + scan + scatter to bucket particles
 * by topleaf, per-topleaf Morton sort.  See gpu_topology_build.h for the
 * API.
 *
 * Topology emission, collocation handling, and overflow retry are
 * handled elsewhere.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <string>
#include <type_traits>

#include <Kokkos_Core.hpp>
#include <Kokkos_Sort.hpp>

#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../system/gpu_particles_arena.h"
#include "../core/gizmo_fatal.h"
#include "../domain/domain_key_functions.h"
#include "gpu_morton.h"
#include "gpu_morton_functions.h"
#include "gpu_peano_walk.h"
#include "gpu_peano_walk_functions.h"
#include "gpu_gravity_tree.h"
#include "gpu_topology_build.h"


namespace {

/* SharedSpace scratch -- reused across tree builds, grown on demand. */
static int *g_sorted_idx          = NULL;  /* [npart]              */
static int *g_particle_topleaf    = NULL;  /* [npart]              */
static int *g_topleaf_start       = NULL;  /* [NTopleaves + 1]     */
static int *g_topleaf_count       = NULL;  /* [NTopleaves]         */
static int  g_npart_cap           = 0;
static int  g_topleaf_cap         = 0;

/* The build's counters and cursors that device threads update with atomics live in DEVICE memory.
 * In SharedSpace they lost increments on PCIe H100s running several ranks per GPU under MPS
 * (pfhopkins/gizmo#83): these are small buffers on pages the host also reads and writes during every
 * build, and the bucket scatter handed two particles one slot, leaving one in two top-leaf ranges and
 * one in none.  Prefetching the cursors to the device removed the loss, but a prefetch is only a hint
 * the driver may undo; why the driver left those pages off the device was not established.
 * Arrays that are only written or read stay in SharedSpace, as do the error flags (a lost increment
 * only under-counts a reported error) and the node-length maximum in
 * gpu_topology_grow_retained_paths, where a check against a device-memory copy of every update found
 * none lost. */
static int *g_topleaf_count_dev   = NULL;  /* [NTopleaves] bucket counts, accumulated here, then copied */
static int *g_topleaf_cursor_dev  = NULL;  /* [NTopleaves] scatter cursors */
static int  g_topleaf_dev_cap     = 0;
enum {TOPO_CTR_BFS_A = 0, TOPO_CTR_BFS_B, TOPO_CTR_BFS_NODES, TOPO_CTR_BFS_FAIL, TOPO_CTR_LEAF_CHAIN,
      TOPO_CTR_PREP_CROSSED, TOPO_CTR_PREP_UNRECOVERED, TOPO_CTR_PREP_OUTSIDE, TOPO_CTR_UNREACHED,
      TOPO_CTR_LEAF_BAD, TOPO_NCOUNTERS};
static int *g_counters_dev        = NULL;  /* [TOPO_NCOUNTERS] */
static int *g_counters_host_pin   = NULL;  /* [TOPO_NCOUNTERS] pinned host staging for truly async D2H counter readback */
static int  g_counters_host_fb[TOPO_NCOUNTERS]; /* fallback if pinned alloc fails */

static int *topo_counters_dev(void)
{
    if(!g_counters_dev) {g_counters_dev = (int *) gizmo_gpu_alloc_device(TOPO_NCOUNTERS * sizeof(int), "treescratch_build_counters");}
    if(g_counters_dev && !g_counters_host_pin) {
        g_counters_host_pin = (int *) gizmo_gpu_alloc_pinned_host(TOPO_NCOUNTERS * sizeof(int), "treescratch_build_counters_host");
    }
    return g_counters_dev;
}
static int topo_counters_zero(Kokkos::DefaultExecutionSpace &ex, int first, int n)
{
    try {
        Kokkos::deep_copy(ex, Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged> >(g_counters_dev + first, n), 0);
        return 0;
    } catch(...) {
        return 1;
    }
}
static void topo_drain_or_abort(Kokkos::DefaultExecutionSpace &ex, const std::string &fence_label, const char *op)
{
    try {
        ex.fence(fence_label);
    } catch(const std::exception &e) {
        char msg[256];
        snprintf(msg, sizeof(msg), "%s fence failed: %s", op ? op : "topo", e.what());
        gizmo_fatal_hard_exit_reviewed(90009004, msg, __FILE__, __LINE__, __FUNCTION__);
    } catch(...) {
        gizmo_fatal_hard_exit_reviewed(90009004, op ? op : "topo fence failed", __FILE__, __LINE__, __FUNCTION__);
    }
}
static const std::string g_topo_counters_recover_lbl("topo_counters_recover");

static int topo_counters_get(Kokkos::DefaultExecutionSpace &ex, int first, int *vals, int n,
                             const std::string &fence_label,
                             const std::string *recover_label = nullptr)
{
    int *dst = g_counters_host_pin ? g_counters_host_pin : g_counters_host_fb;
    int copy_ok = 1;
    try {
        if(g_counters_host_pin) {
            Kokkos::deep_copy(ex,
                              Kokkos::View<int*, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged> >(dst, n),
                              Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged> >(g_counters_dev + first, n));
        } else {
            Kokkos::deep_copy(ex,
                              Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged> >(dst, n),
                              Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged> >(g_counters_dev + first, n));
        }
    } catch(const std::exception &e) {
        printf("topo_counters_get: copy failed: %s\n", e.what());
        copy_ok = 0;
    } catch(...) {
        printf("topo_counters_get: copy failed (unknown exception)\n");
        copy_ok = 0;
    }
    /* Always drain the execution space before callers inspect the error sentinel or free worklists.
     * On a recoverable first-fence exception, attempt the recovery fence and return failure so
     * callers route into the collective stop poll; hard-exit only if recovery itself fails. */
    int fence_ok = 1;
    try {
        ex.fence(fence_label);
    } catch(const std::exception &e) {
        printf("topo_counters_get: fence failed: %s\n", e.what());
        fence_ok = 0;
    } catch(...) {
        printf("topo_counters_get: fence failed (unknown exception)\n");
        fence_ok = 0;
    }
    if(!fence_ok) {
        const std::string &rlbl = recover_label ? *recover_label : g_topo_counters_recover_lbl;
        topo_drain_or_abort(ex, rlbl, "topo_counters_get_recover");
        return 1;
    }
    if(!copy_ok) {return 1;}
    memcpy(vals, dst, (size_t) n * sizeof(int));
    return 0;
}

/* Subset-build slot->particle map. force_treebuild(npart, mp) may request a
 * tree over an arbitrary subset of P[] (mp[i].index, e.g. SUBFIND per-species
 * density or collective unbinding). The build pipeline is slot-indexed (slot i
 * in 0..npart-1); g_slot_to_particle[slot] gives the real P[] index. Identity
 * (mp==NULL, full-tree builds) leaves g_slot_map_active=0 and the map unused.
 * Scratch-owned + reset per build: set definitively in gpu_topology_build_data_path
 * before it can be consumed, stays valid through gpu_topology_emit_bfs (incl.
 * overflow/retry), freed in gpu_topology_build_release. */
/* One record per tree leaf holding more than one particle, produced while the tree is emitted and
 * consumed by the three passes that finish the build: the members' Father[] entries, the capture of
 * the leaf's traversal successor, and the write of the member chain itself.  Holding the leaf's
 * range rather than its particles keeps this to four integers per leaf, and the head and tail are
 * recovered from the range when they are needed.
 *
 * Scratch, not tree state: it is reset at the start of every emit (a build that is retried must not
 * see the previous attempt's records) and kept alive across let_run_exchange() so the GPU LET packer
 * can pre-aggregate multi-particle leaves directly, then released by
 * gpu_topology_build_release_leaf_chain() at the end of let_run_exchange()/force_treebuild() before
 * anything can insert into the tree.  A leaf's membership is therefore never described anywhere that
 * could go stale, which is the same reason no member count is kept on the node.
 *
 * A leaf recorded here holds at least two particles, so there can be no more than half as many
 * records as there are particle slots. */
#if TREE_LEAF_BUCKET_SIZE > 1
static struct LeafChainRecord *g_leaf_chain = NULL;
static int   g_leaf_chain_count = 0;    /* records written by the last emit; counted on the device (TOPO_CTR_LEAF_CHAIN) */
static int   g_last_build_leaf_chain_count = 0; /* persists across gpu_leaf_chain_materialize() for LET pack gating */
static int   g_leaf_chain_cap = 0;
#endif

#if TREE_LEAF_BUCKET_SIZE > 1
static inline bool leaf_members_run_flat(void)
{
    /* Below this many members a team per leaf costs more in idle lanes than the division saves. */
    const int lanes_worth_dividing = 16;
    return gizmo_gpu_default_space_is_host() || (TREE_LEAF_BUCKET_SIZE < lanes_worth_dividing);
}
#endif

static int *g_slot_to_particle    = NULL;  /* [npart]; real index per build slot */
static int  g_slot_cap            = 0;     /* own capacity: lazily grown only for subset builds */
static int  g_slot_map_active     = 0;     /* 1 iff this build is a non-identity subset */

/* Retained attachment.  A particle whose CURRENT geometric topleaf belongs to another rank cannot be
 * bucketed there: the pseudo-particle exchange overwrites that node afterwards, and the subtree
 * holding the particle is left unreachable from the root, so its mass enters no rank's multipole
 * moments.  Such a particle is instead kept under the topleaf it hung from in the standing tree,
 * which this rank does own.  These record which slots needed that, so the two later stages -- clamping
 * the key into the retained leaf, and growing that leaf's path to cover the true position -- touch
 * only those particles rather than rescanning every particle. */
static int *g_retained_slots      = NULL;  /* [g_retained_n] re-attached particle slots */
static int  g_retained_cap        = 0;
static int  g_retained_n          = 0;
/* npart whose keys and leaves are already computed and whose retained attachments are already
 * applied, or -1.  Positions, TopNodes and the retained attachment do not change while a build
 * retries for a larger arena, so the work is done once and every attempt reuses it. */
static int  g_prepared_npart      = -1;
static int  g_topleaf_data_full_npart = -1;
#if TREE_LEAF_BUCKET_SIZE > 1
/* How many particles the sorted order above currently describes.  A build may cover an arbitrary
 * subset of the particles, so this is not the tree's capacity and not the scratch's capacity: it is
 * the extent that leaf records are checked against.  Only leaves holding several particles are
 * described by range, so this is not kept when they cannot occur. */
static int  g_sorted_npart        = 0;
#endif

/* Allocate/grow a SharedSpace int buffer. `label` is a stable string literal
   (the memory ledger classifies allocations by label; a stack buffer must not be
   relied on to survive into the free callback). */
static int *grow_int_buffer(int *buf, int old_cap, int new_cap, const char *label) {
    if(old_cap >= new_cap) {return buf;}
    if(buf) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(buf);}
    buf = (int *) gizmo_gpu_alloc_shared((long)new_cap * sizeof(int), label);
    if(!buf) {
        printf("gpu_topology_build: %s alloc failed (n=%d)\n", label, new_cap);
    }
    return buf;
}

/* The device's route from a position to a (Peano, Morton) key pair.  The position -> integer
 * coordinate mapping is the shared one in domain_key_functions.h, the same source the host
 * decomposition keys with; the bucketing kernel, the retained-attachment recovery and the clamp
 * all come through here. */
KOKKOS_INLINE_FUNCTION peanokey topo_key_of_position_(double x, double y, double z,
                                                      double dc0, double dc1, double dc2,
                                                      double dlen, int bits, Morton128 *morton_out)
{
    uint64_t c[3];
    domain_key_integer_coordinates(x, y, z, dc0, dc1, dc2, dlen, bits, c);
    Morton128 m;
    peanokey pkey = gpu_peano_and_morton_key(c[0], c[1], c[2], bits, &m);
    *morton_out = m;
    return pkey;
}

/* Everything the bucketing and the pre-build retained-attachment stage both need: the device mirrors,
 * the particle arena, the Morton key buffer, and the scratch sized to this build.  Factored out so the
 * two entry points acquire identically rather than by two copies of the same sequence. */
struct topo_build_ctx {
    Morton128                 *keys;
    struct particle_data      *P_dev;
    const struct topnode_data *tn;
    const int                 *dni;
};

static int topo_acquire_(int npart, const struct unbind_data *mp, const char *site, struct topo_build_ctx *ctx, int peano_already_acquired)
{
    /* Reset the subset map state first: any early-return failure below then
     * leaves an identity (safe) build, never a stale subset map from a prior
     * build that gpu_topology_emit_bfs could consume. */
    g_slot_map_active = 0;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
    } catch(const std::exception &e) {
        printf("gpu_topology_build: All-mirror sync failed in topo_acquire_: %s\n", e.what());
        Kokkos::DefaultExecutionSpace ex;
        topo_drain_or_abort(ex, g_topo_counters_recover_lbl, "topo_acquire_all_sync");
        return 2;
    } catch(...) {
        printf("gpu_topology_build: All-mirror sync failed in topo_acquire_\n");
        Kokkos::DefaultExecutionSpace ex;
        topo_drain_or_abort(ex, g_topo_counters_recover_lbl, "topo_acquire_all_sync");
        return 2;
    }

    /* Acquire dependencies. When called from gpu_topology_build_data_path(),
     * force_treebuild_single() just acquired the peano-walk mirrors 24 lines earlier
     * with no intervening mutation to TopNodes/DomainNodeIndex/DomainTask. */
    if(!peano_already_acquired || !gpu_peano_walk_topnodes() || !gpu_peano_walk_domain_node_index()) {
        int rc = gpu_peano_walk_acquire();
        if(rc) {printf("gpu_topology_build: gpu_peano_walk_acquire failed\n"); return rc;}
    }
    ctx->keys = gpu_morton_keys_acquire(npart);
    if(!ctx->keys) {return 1;}

    gpu_particles_arena_set_site(site);
    gpu_particles_arena_acquire(NumPart, P, CellP);
    ctx->P_dev = gpu_particles_arena_P();
    if(!ctx->P_dev) {printf("gpu_topology_build: P_dev null\n"); return 1;}

    ctx->tn  = gpu_peano_walk_topnodes();
    ctx->dni = gpu_peano_walk_domain_node_index();
    if(!ctx->tn || !ctx->dni) {printf("gpu_topology_build: peano-walk mirrors null\n"); return 1;}

    /* Grow per-particle scratch (at least one slot, so a rank holding no particles has storage). */
    const int npart_cap_needed = (npart > 1) ? npart : 1;
    if(g_npart_cap < npart_cap_needed) {
        g_sorted_idx       = grow_int_buffer(g_sorted_idx,       g_npart_cap, npart_cap_needed, "treescratch_build_sorted_idx");
        g_particle_topleaf = grow_int_buffer(g_particle_topleaf, g_npart_cap, npart_cap_needed, "treescratch_build_particle_topleaf");
        if(!g_sorted_idx || !g_particle_topleaf) {g_npart_cap = 0; return 1;}
        g_npart_cap = npart_cap_needed;
    }
#if TREE_LEAF_BUCKET_SIZE > 1
    /* The particle count THIS build sorts.  Set here, where the sorted order is established, so it
     * is right for a subset build too: the retained-attachment prepass runs only for a whole-tree
     * build, so a bound taken from there is absent exactly when a group or subset tree is built. */
    g_sorted_npart = npart;
#endif

    /* Subset build ONLY: lazily allocate (own capacity) + stage the real-particle
     * index per slot. Identity/full builds (mp==NULL) keep g_slot_to_particle NULL
     * and g_slot_map_active=0 (set at function entry) -> slot==real, zero extra cost.
     * SharedSpace is host-writable; consumed on device by Kernel 1 + emit_bfs. */
    if(mp) {
        if(g_slot_cap < npart) {
            g_slot_to_particle = grow_int_buffer(g_slot_to_particle, g_slot_cap, npart, "treescratch_build_slot_to_particle");
            if(!g_slot_to_particle) {g_slot_cap = 0; return 1;}
            g_slot_cap = npart;
        }
        for(int s = 0; s < npart; s++) {g_slot_to_particle[s] = mp[s].index;}
        g_slot_map_active = 1;
    }
    /* Grow per-topleaf scratch. */
    if(g_topleaf_cap < NTopleaves + 1) {
        int newcap = NTopleaves + 1;
        g_topleaf_start  = grow_int_buffer(g_topleaf_start,  g_topleaf_cap, newcap, "treescratch_build_topleaf_start");
        g_topleaf_count  = grow_int_buffer(g_topleaf_count,  g_topleaf_cap, newcap, "treescratch_build_topleaf_count");
        if(!g_topleaf_start || !g_topleaf_count) {g_topleaf_cap = 0; return 1;}
        g_topleaf_cap = newcap;
    }
    if(g_topleaf_dev_cap < NTopleaves + 1) {
        const int newcap = NTopleaves + 1;
        gizmo_gpu_free_device(g_topleaf_count_dev);
        gizmo_gpu_free_device(g_topleaf_cursor_dev);
        g_topleaf_count_dev  = (int *) gizmo_gpu_alloc_device((size_t) newcap * sizeof(int), "treescratch_build_topleaf_count_dev");
        g_topleaf_cursor_dev = (int *) gizmo_gpu_alloc_device((size_t) newcap * sizeof(int), "treescratch_build_topleaf_cursor_dev");
        if(!g_topleaf_count_dev || !g_topleaf_cursor_dev) {printf("gpu_topology_build: device bucket counters alloc failed (n=%d)\n", newcap); g_topleaf_dev_cap = 0; return 1;}
        g_topleaf_dev_cap = newcap;
    }
    if(!topo_counters_dev()) {printf("gpu_topology_build: device counter block alloc failed\n"); return 1;}
    return 0;
}

/* Morton order within each top-leaf range, one sort per range. */
static int topo_sort_ranges_one_by_one(int ntl)
{
    for(int t = 0; t < ntl; t++) {
        int start = g_topleaf_start[t];
        int count = g_topleaf_count[t];
        if(count > 1) {
            int rc2 = gpu_morton_sort_indices(count, g_sorted_idx + start);
            if(rc2) {return rc2;}
        }
    }
    return 0;
}

/* On a GPU each per-range sort is a handful of launches and synchronizations, ~170 ranges per rank per build, so all
 * ranges are sorted in one pass there.  On host execution spaces there is nothing of that kind to save, and the ranges
 * keep being sorted one by one. */
constexpr bool topo_sort_ranges_in_one_pass = !std::is_same<Kokkos::DefaultExecutionSpace, Kokkos::DefaultHostExecutionSpace>::value;

/* Key of the one-pass sort: the range, then the Morton key, then the position in the bucketed order. */
struct TopoRangeKey {
    Morton128 m;
    int range;
    int pos;
};
struct TopoRangeKeyLess {
    KOKKOS_INLINE_FUNCTION bool operator()(const TopoRangeKey &a, const TopoRangeKey &b) const {
        if(a.range != b.range) {return a.range < b.range;}
        if(a.m < b.m) {return true;}
        if(b.m < a.m) {return false;}
        return a.pos < b.pos;
    }
};
/* Device bytes per sorted element: the keys and values, and an equal allowance for the sort's own working space, which
 * Thrust / rocThrust allocate outside the Kokkos ledger.  All of it is taken for the one sort and given back after it. */
static constexpr size_t TOPO_RANGESORT_BYTES_PER_ELEMENT = 2 * (sizeof(TopoRangeKey) + sizeof(int));
/* Fraction of the device's free memory the one-pass sort may take; otherwise the ranges are sorted one by one. */
static constexpr double TOPO_RANGESORT_DEVICE_FREE_FRACTION = 0.8;

/* All top-leaf ranges sorted at once.  The ranges are contiguous and in increasing leaf order, so sorting the whole
 * bucketed order by (range, key, position) leaves every particle in its own range, makes the Morton keys nondecreasing
 * within each range, and keeps particles with equal keys in the order this build's bucketing gave them -- the order a
 * stable per-range sort would keep, which can itself differ between runs, since the bucketing takes its slots with
 * atomics.
 * Returns 0 when sorted, 1 when the sort could not be had (no room, an allocation or the sort's working space refused)
 * before anything was written back, so the ranges can be sorted one by one instead, and 2 when the sort failed for any
 * other reason. */
static const std::string g_lbl_topo_dp_fence("topo_data_path_fence");
static const std::string g_lbl_topo_dp_recover("topo_data_path_recover");
static const std::string g_lbl_topo_rs_gather("topo_rangesort_gather");
static const std::string g_lbl_topo_rs_scatter("topo_rangesort_scatter");
static const std::string g_lbl_topo_keys_assign("topo_keys_and_assign");
static const std::string g_lbl_topo_retained_clamp("topo_retained_clamp");
static const std::string g_lbl_topo_zero_counts("topo_zero_counts");
static const std::string g_lbl_topo_count_buckets("topo_count_buckets");
static const std::string g_lbl_topo_publish_counts("topo_publish_counts");
static const std::string g_lbl_topo_scan("topo_scan");
static const std::string g_lbl_topo_scan_sentinel("topo_scan_sentinel");
static const std::string g_lbl_topo_scatter("topo_scatter");

static int topo_sort_ranges_one_pass(int ntl, int total)
{
    if(total <= 1 || ntl <= 0) {return 0;}
    if(!gizmo_device_has_room((size_t) total * TOPO_RANGESORT_BYTES_PER_ELEMENT, TOPO_RANGESORT_DEVICE_FREE_FRACTION)) {return 1;}
    TopoRangeKey *key_buf = (TopoRangeKey *) gizmo_gpu_alloc_device((size_t) total * sizeof(TopoRangeKey), "treescratch_build_rangesort_keys");
    int *val_buf = (int *) gizmo_gpu_alloc_device((size_t) total * sizeof(int), "treescratch_build_rangesort_vals");
    if(!key_buf || !val_buf) {gizmo_gpu_free_device_unfenced(key_buf); gizmo_gpu_free_device_unfenced(val_buf); return 1;}
    using ExSpace  = Kokkos::DefaultExecutionSpace;
    using MemSpace = ExSpace::memory_space;
    using UM = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
    ExSpace ex;
    Kokkos::View<TopoRangeKey*, MemSpace, UM> keys(key_buf, total);
    Kokkos::View<int*, MemSpace, UM> vals(val_buf, total);
    /* Every position holds one of this build's slots: the scatter above writes each position exactly once, with an
     * index below npart, and both the Morton keys and the leaf of each slot are held for npart slots. */
    const Morton128 *mk = gpu_morton_keys();
    const int *pt = g_particle_topleaf;
    int *sidx = g_sorted_idx;
    try {
        Kokkos::parallel_for(g_lbl_topo_rs_gather, Kokkos::RangePolicy<ExSpace>(ex, 0, total), KOKKOS_LAMBDA(int j) {
            const int idx = sidx[j];
            TopoRangeKey k;
            k.m = mk[idx];
            k.range = pt[idx];   /* the leaf the bucketing placed it under */
            k.pos = j;
            keys(j) = k;
            vals(j) = idx;
        });
        ex.fence(g_lbl_topo_dp_fence);
    } catch(const std::exception &e) {
        printf("gpu_topology_build: topo_rangesort_gather failed: %s\n", e.what());
        topo_drain_or_abort(ex, g_lbl_topo_dp_recover, "topo_rangesort_gather");
        (void) gizmo_gpu_check_last_error("topo_rangesort_gather", total);
        gizmo_gpu_free_device_unfenced(key_buf);
        gizmo_gpu_free_device_unfenced(val_buf);
        return 2;
    } catch(...) {
        printf("gpu_topology_build: topo_rangesort_gather failed\n");
        topo_drain_or_abort(ex, g_lbl_topo_dp_recover, "topo_rangesort_gather");
        (void) gizmo_gpu_check_last_error("topo_rangesort_gather", total);
        gizmo_gpu_free_device_unfenced(key_buf);
        gizmo_gpu_free_device_unfenced(val_buf);
        return 2;
    }
    if(gizmo_gpu_check_last_error("topo_rangesort_gather", total) != 0) {
        gizmo_gpu_free_device_unfenced(key_buf);
        gizmo_gpu_free_device_unfenced(val_buf);
        return 2;
    }
    int rc = 0;
    try {
        Kokkos::Experimental::sort_by_key(ex, keys, vals, TopoRangeKeyLess{});
    } catch(const std::bad_alloc &e) {   /* an allocation refused in Thrust, rocThrust or Kokkos: g_sorted_idx is untouched */
        printf("gpu_topology_build: task %d had no room to sort %d particles in one pass (%s); sorting the top-leaf ranges one by one\n",
               ThisTask, total, e.what());
        fflush(stdout);
        rc = 1;
    } catch(const std::exception &e) {
        printf("gpu_topology_build: task %d failed to sort %d particles in one pass (%s)\n", ThisTask, total, e.what());
        fflush(stdout);
        rc = 2;
    } catch(...) {
        printf("gpu_topology_build: task %d failed to sort %d particles in one pass\n", ThisTask, total);
        fflush(stdout);
        rc = 2;
    }
    if(rc == 0) {
        try {
            Kokkos::parallel_for(g_lbl_topo_rs_scatter, Kokkos::RangePolicy<ExSpace>(ex, 0, total), KOKKOS_LAMBDA(int j) {
                sidx[j] = vals(j);
            });
            ex.fence(g_lbl_topo_dp_fence);
        } catch(const std::exception &e) {
            printf("gpu_topology_build: topo_rangesort_scatter failed: %s\n", e.what());
            topo_drain_or_abort(ex, g_lbl_topo_dp_recover, "topo_rangesort_scatter");
            (void) gizmo_gpu_check_last_error("topo_rangesort_scatter", total);
            gizmo_gpu_free_device_unfenced(key_buf);
            gizmo_gpu_free_device_unfenced(val_buf);
            return 2;
        } catch(...) {
            printf("gpu_topology_build: topo_rangesort_scatter failed\n");
            topo_drain_or_abort(ex, g_lbl_topo_dp_recover, "topo_rangesort_scatter");
            (void) gizmo_gpu_check_last_error("topo_rangesort_scatter", total);
            gizmo_gpu_free_device_unfenced(key_buf);
            gizmo_gpu_free_device_unfenced(val_buf);
            return 2;
        }
        if(gizmo_gpu_check_last_error("topo_rangesort_scatter", total) != 0) {rc = 2;}
        gizmo_gpu_free_device_unfenced(key_buf);
        gizmo_gpu_free_device_unfenced(val_buf);
    } else {
        topo_drain_or_abort(ex, g_lbl_topo_dp_recover, "topo_rangesort_sort");
        gizmo_gpu_free_device_unfenced(key_buf);
        gizmo_gpu_free_device_unfenced(val_buf);
    }
    return rc;
}

}  /* anonymous namespace */

/* Device memory the one-pass top-leaf sort takes for a build over npart particles (both 0 where it is not used): the keys
 * and values it allocates, and the allowance it reserves for the sort's own working space, an estimate of memory the GPU
 * library allocates outside GIZMO's accounting. */
extern "C" void gpu_topology_build_optional_device_bytes(long long npart, long long *sort_buffers, long long *workspace_estimate)
{
    const long long buffers = topo_sort_ranges_in_one_pass ? npart * (long long) (TOPO_RANGESORT_BYTES_PER_ELEMENT / 2) : 0;
    *sort_buffers = buffers;
    *workspace_estimate = buffers;
}

extern "C" int gpu_topology_build_data_path(int npart, const struct unbind_data *mp)
{
    /* A rank holding no particles runs this too, over zero particles: that leaves zero counts for the emit
     * instead of the previous build's. */
    struct topo_build_ctx ctx;
    int rc = topo_acquire_(npart, mp, "gpu_topology_build_data_path", &ctx, /*peano_already_acquired=*/1);
    if(rc) {return rc;}
    Morton128                 *keys  = ctx.keys;
    struct particle_data      *P_dev = ctx.P_dev;
    const struct topnode_data *tn    = ctx.tn;

    int  ntl  = NTopleaves;
    int *pt   = g_particle_topleaf;
    int *tcnt = g_topleaf_count;
    int *dcnt = g_topleaf_count_dev;
    int *tcur = g_topleaf_cursor_dev;
    int *tsta = g_topleaf_start;
    int *sidx = g_sorted_idx;

    /* Capture domain bounds for the encode kernel. */
    const double dc0 = DomainCorner[0];
    const double dc1 = DomainCorner[1];
    const double dc2 = DomainCorner[2];
    const double dlen = DomainLen;
    const int    bits = BITS_PER_DIMENSION;

    /* Kernel 1: per-particle Peano + Morton key compute, TopNodes walk to
     * topleaf id, write Morton key + topleaf id.  Geometry is read from the real
     * particle (slot->particle map for subset builds); keys[]/pt[] stay slot-indexed.
     * Skipped when the pre-build stage already computed these for the same particles:
     * it also applied the retained attachments, which cannot be recomputed here because
     * the standing tree they were recovered from no longer exists. */
    const int *stp = g_slot_map_active ? g_slot_to_particle : NULL;
    Kokkos::DefaultExecutionSpace dp_ex;
    if(!(mp == NULL && g_prepared_npart == npart)) {
        try {
            Kokkos::parallel_for(g_lbl_topo_keys_assign, Kokkos::RangePolicy<>(dp_ex, 0, npart), KOKKOS_LAMBDA(int i) {
                int real = stp ? stp[i] : i;
                Morton128 m;
                peanokey pkey = topo_key_of_position_(P_dev[real].Pos[0], P_dev[real].Pos[1], P_dev[real].Pos[2],
                                                      dc0, dc1, dc2, dlen, bits, &m);
                keys[i] = m;
                pt[i] = gpu_topleaf_for_key(tn, pkey);
            });
            dp_ex.fence(g_lbl_topo_dp_fence);
        } catch(const std::exception &e) {
            printf("gpu_topology_build: topo_keys_and_assign failed: %s\n", e.what());
            topo_drain_or_abort(dp_ex, g_lbl_topo_dp_recover, "topo_keys_and_assign");
            (void) gizmo_gpu_check_last_error("topo_keys_and_assign", npart);
            return 2;
        } catch(...) {
            printf("gpu_topology_build: topo_keys_and_assign failed\n");
            topo_drain_or_abort(dp_ex, g_lbl_topo_dp_recover, "topo_keys_and_assign");
            (void) gizmo_gpu_check_last_error("topo_keys_and_assign", npart);
            return 2;
        }
        if(gizmo_gpu_check_last_error("topo_keys_and_assign", npart) != 0) {return 2;}
    }

    /* Retained attachment: a particle kept under the topleaf it hung from in the standing tree takes
     * its key from the point where its true position is clamped into that leaf's cube.  The cube is
     * the nominal one here -- force_create_empty_nodes has just rebuilt the top tree and nothing has
     * grown it yet -- and clamping rather than regenerating keeps the whole Morton/BFS path untouched:
     * the particle sorts and descends exactly as one that really sat at that point would.  The true
     * position is what the moments and the node bounds use; only the key is taken from the clamped
     * point.  Idempotent, so a build that retries for a larger arena simply redoes it. */
    if(mp == NULL && g_prepared_npart == npart && g_retained_n > 0) {
        const int *dni = ctx.dni;
        const int *ret = g_retained_slots;
        const int  nret = g_retained_n;
        struct NODE *Nodes_uvm = Nodes;
        /* How far inside the face the clamped point has to land.  A key keeps the top 42 bits of the
         * mantissa (domain_key_functions.h), so one cell of key space is DomainLen * 2^-42 of
         * position, and a point merely a rounding step below the upper face still encodes into the
         * NEXT cell -- i.e. into the neighbouring top-leaf.  Two cells of margin puts it clear of that
         * and of the rounding in forming the fraction, while being geometrically nothing: a top-leaf
         * is many orders of magnitude wider than a key cell. */
        const double clamp_backoff = 2.0 * dlen / 4398046511104.0;   /* 2^42 */
        /* Bounds for the leaf's node in THIS tree.  The attachment was checked against the standing
         * tree's DomainNodeIndex before the build; that array has since been refilled by
         * force_create_empty_nodes, and TreeNodeIndexBase and MaxNodes can both have moved with it,
         * so the earlier check says nothing about the index dereferenced here. */
        const int tbase = All.TreeNodeIndexBase, maxn = MaxNodes;
        /* [0] clamped outside their leaf, [1] leaf with no usable node here, [2]/[3] the first such
         * leaf and index, so the report names a case instead of only counting them. */
        int *bad = (int *) gizmo_gpu_alloc_shared(4 * sizeof(int), "treescratch_build_ctr");
        if(!bad) {printf("gpu_topology_build: retained clamp counter alloc failed\n"); return 1;}
        bad[0] = 0; bad[1] = 0; bad[2] = -1; bad[3] = -1;
        try {
            Kokkos::parallel_for(g_lbl_topo_retained_clamp, Kokkos::RangePolicy<>(dp_ex, 0, nret), KOKKOS_LAMBDA(int j) {
            int i = ret[j];
            int leaf = pt[i];
            int nd = (leaf >= 0 && leaf < ntl) ? dni[leaf] : -1;
            if(nd < tbase || nd >= tbase + maxn) {
                if(Kokkos::atomic_fetch_add(&bad[1], 1) == 0) {bad[2] = leaf; bad[3] = nd;}
                return;
            }
            Vec3<double> sep = {(double)P_dev[i].Pos[0] - (double)Nodes_uvm[nd].center[0],
                                (double)P_dev[i].Pos[1] - (double)Nodes_uvm[nd].center[1],
                                (double)P_dev[i].Pos[2] - (double)Nodes_uvm[nd].center[2]};
            nearest_xyz(sep, -1);
            double inner = 0.5 * (double)Nodes_uvm[nd].len - clamp_backoff;
            if(!(inner > 0.0)) {inner = 0.0;}   /* a leaf narrower than the margin: the centre is inside */
            /* Clamping each axis on its own sends every particle that lies outside ALL THREE faces
             * to the same interior corner (+-inner, +-inner, +-inner), so an arbitrary number of
             * them collapse onto one point and take an IDENTICAL key.  The range then looks
             * perfectly collocated to the builder when the particles are nowhere near each other:
             * the split finds one occupied child, the node cannot subdivide, and the chain descends
             * a level at a time burning a node per level until the softening floor hands it to the
             * randomized path.  Scaling the whole separation instead keeps the direction, so those
             * particles land on distinct points of the face and sort apart as they should.
             *
             * Two saturated axes collapse the same way whenever the third coordinate is shared --
             * the pair goes to (+-inner, +-inner) and only the unshared axis could have told them
             * apart.  So the projection runs whenever at least two axes saturate, over just those
             * axes: the saturated components are scaled by the largest of themselves, which lands
             * that one on the face and the rest inside, while every unsaturated component is left
             * exactly as it was.  With three saturated axes this is the same arithmetic as before.
             *
             * One saturated axis is NOT covered and cannot be by this means: with a single
             * component to scale, every particle on that side of the face still maps to +-inner,
             * and a population sharing the other two coordinates -- a line -- still collapses.
             * That case needs the other two coordinates to differ, which is what the common
             * crossing has. */
            const double ax = fabs(sep[0]), ay = fabs(sep[1]), az = fabs(sep[2]);
            const int sat0 = (ax > inner), sat1 = (ay > inner), sat2 = (az > inner);
            if(sat0 + sat1 + sat2 >= 2) {
                double mx = 0.0;
                if(sat0 && ax > mx) {mx = ax;}
                if(sat1 && ay > mx) {mx = ay;}
                if(sat2 && az > mx) {mx = az;}
                const double scale = (mx > 0.0) ? (inner / mx) : 0.0;
                if(sat0) {sep[0] *= scale;}
                if(sat1) {sep[1] *= scale;}
                if(sat2) {sep[2] *= scale;}
            } else {
                for(int d = 0; d < 3; d++) {
                    if(sep[d] >  inner) {sep[d] =  inner;}
                    if(sep[d] < -inner) {sep[d] = -inner;}
                }
            }
            Morton128 m;
            peanokey pkey = topo_key_of_position_((double)Nodes_uvm[nd].center[0] + sep[0],
                                                  (double)Nodes_uvm[nd].center[1] + sep[1],
                                                  (double)Nodes_uvm[nd].center[2] + sep[2],
                                                  dc0, dc1, dc2, dlen, bits, &m);
            keys[i] = m;
                if(gpu_topleaf_for_key(tn, pkey) != leaf) {Kokkos::atomic_fetch_add(&bad[0], 1);}
            });
            dp_ex.fence(g_lbl_topo_dp_fence);
        } catch(const std::exception &e) {
            printf("gpu_topology_build: topo_retained_clamp failed: %s\n", e.what());
            topo_drain_or_abort(dp_ex, g_lbl_topo_dp_recover, "topo_retained_clamp");
            (void) gizmo_gpu_check_last_error("topo_retained_clamp", nret);
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(bad);
            return 2;
        } catch(...) {
            printf("gpu_topology_build: topo_retained_clamp failed\n");
            topo_drain_or_abort(dp_ex, g_lbl_topo_dp_recover, "topo_retained_clamp");
            (void) gizmo_gpu_check_last_error("topo_retained_clamp", nret);
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(bad);
            return 2;
        }
        if(gizmo_gpu_check_last_error("topo_retained_clamp", nret) != 0) {
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(bad);
            return 2;
        }
        int nbad = bad[0], nbadnode = bad[1], badleaf = bad[2], badnode = bad[3];
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(bad);
        if(nbadnode) {
            printf("gpu_topology_build: task %d holds %d of %d retained particles whose top-leaf has no "
                   "node in the tree just built (first: leaf %d -> node %d, valid range [%d,%d)); the "
                   "attachment was checked against the standing tree, whose DomainNodeIndex this build "
                   "has already replaced.\n",
                   ThisTask, nbadnode, nret, badleaf, badnode, tbase, tbase + maxn);
            endrun(91570);
            return 1;
        }
        if(nbad) {
            printf("gpu_topology_build: task %d clamped %d of %d retained particles outside the top-leaf "
                   "they were clamped into; the key and the top-tree geometry disagree.\n",
                   ThisTask, nbad, nret);
            endrun(91563);
            return 1;
        }
    }

    /* Bucket counts, taken from the final topleaf assignment rather than fused into the
     * kernel above: a retained attachment changes which bucket a particle belongs to
     * after its key has been computed.  All six passes below run in-order on the default
     * execution space, so one fence after topo_scatter suffices before host reads tsta[ntl]. */
    try {
        Kokkos::parallel_for(g_lbl_topo_zero_counts, Kokkos::RangePolicy<>(dp_ex, 0, ntl), KOKKOS_LAMBDA(int t) {
            dcnt[t] = 0;
            tcur[t] = 0;
        });
        Kokkos::parallel_for(g_lbl_topo_count_buckets, Kokkos::RangePolicy<>(dp_ex, 0, npart), KOKKOS_LAMBDA(int i) {
            Kokkos::atomic_fetch_add(&dcnt[pt[i]], 1);
        });
        /* The counts are read on the host (the range-by-range sort below) and by later device passes, so they are
         * published to the shared array with plain stores once accumulated. */
        Kokkos::parallel_for(g_lbl_topo_publish_counts, Kokkos::RangePolicy<>(dp_ex, 0, ntl), KOKKOS_LAMBDA(int t) {
            tcnt[t] = dcnt[t];
        });
        /* Kernel 2: exclusive prefix scan to compute topleaf_start[]. */
        Kokkos::parallel_scan(g_lbl_topo_scan, Kokkos::RangePolicy<>(dp_ex, 0, ntl),
            KOKKOS_LAMBDA(int t, int &acc, bool final_pass) {
                int c = tcnt[t];
                if(final_pass) {tsta[t] = acc;}
                acc += c;
            });
        /* Sentinel: tsta[NTopleaves] = total particle count (O(1) from last exclusive-scan element). */
        Kokkos::parallel_for(g_lbl_topo_scan_sentinel, Kokkos::RangePolicy<>(dp_ex, 0, 1), KOKKOS_LAMBDA(int /*unused*/) {
            tsta[ntl] = (ntl > 0) ? (tsta[ntl - 1] + tcnt[ntl - 1]) : 0;
        });
        /* Kernel 3: scatter -- each particle takes its slot in its topleaf's
         * range via atomic_fetch_add into tcur[]. */
        Kokkos::parallel_for(g_lbl_topo_scatter, Kokkos::RangePolicy<>(dp_ex, 0, npart), KOKKOS_LAMBDA(int i) {
            int leaf = pt[i];
            int slot = Kokkos::atomic_fetch_add(&tcur[leaf], 1);
            sidx[tsta[leaf] + slot] = i;
        });
        dp_ex.fence(g_lbl_topo_dp_fence);
    } catch(const std::exception &e) {
        printf("gpu_topology_build: topo_scatter pipeline failed: %s\n", e.what());
        topo_drain_or_abort(dp_ex, g_lbl_topo_dp_recover, "topo_scatter");
        (void) gizmo_gpu_check_last_error("topo_scatter", npart);
        return 2;
    } catch(...) {
        printf("gpu_topology_build: topo_scatter pipeline failed\n");
        topo_drain_or_abort(dp_ex, g_lbl_topo_dp_recover, "topo_scatter");
        (void) gizmo_gpu_check_last_error("topo_scatter", npart);
        return 2;
    }
    if(gizmo_gpu_check_last_error("topo_scatter", npart) != 0) {return 2;}

    /* Kernel 4: Morton order within each top-leaf range -- in one pass on a GPU, else (or when the one pass
     * cannot be set up) one sort per range. */
    int sort_rc = 0;
    if(topo_sort_ranges_in_one_pass) {
        const int one_pass = topo_sort_ranges_one_pass(ntl, tsta[ntl]);
        sort_rc = (one_pass != 1) ? one_pass : topo_sort_ranges_one_by_one(ntl);
    } else {
        sort_rc = topo_sort_ranges_one_by_one(ntl);
    }
    if(sort_rc == 0) {
        g_topleaf_data_full_npart = (mp == NULL) ? npart : -1;
    } else {
        g_topleaf_data_full_npart = -1;
    }
    return sort_rc;
}

/* Pre-build stage, run while the standing tree is still intact.  For every particle it computes the
 * key and the topleaf its CURRENT position falls in; for those whose topleaf belongs to another rank
 * it recovers the topleaf they hung from in the standing tree and records them, so the rest of the
 * build keeps them local.
 *
 * topology_valid says whether the standing tree's Father[] links still describe these particles.  When
 * it is false the links are not consulted at all and the caller is told how many crossers there are, so
 * it can restore geometric ownership before building.
 *
 * The recovery needs no chain walk and no reverse map: node centres are fixed by the octree
 * subdivision and never move (only node lengths grow), so the node a particle hung under lies inside
 * its top leaf, and that leaf is simply the one the node's own centre keys into.
 *
 * Leaves the keys and leaves prepared for the following gpu_topology_build_data_path().  Returns 0 on
 * success; *n_crossed_out and *n_unrecovered_out are this rank's counts. */
extern "C" int gpu_topology_prepare_retained_attachment(int npart, int topology_valid,
                                                        long *n_crossed_out, long *n_unrecovered_out,
                                                        long *n_outside_extent_out)
{
    if(n_crossed_out)     {*n_crossed_out = 0;}
    if(n_unrecovered_out) {*n_unrecovered_out = 0;}
    if(n_outside_extent_out) {*n_outside_extent_out = 0;}
    g_prepared_npart = -1;
    g_retained_n     = 0;
    if(npart <= 0) {return 0;}

    struct topo_build_ctx ctx;
    int rc = topo_acquire_(npart, NULL, "gpu_topology_prepare_retained_attachment", &ctx, /*peano_already_acquired=*/0);
    if(rc) {return rc;}

    const int *dtask = gpu_peano_walk_domain_task();
    if(!dtask) {printf("gpu_topology_build: DomainTask mirror null\n"); return 1;}

    Morton128                 *keys  = ctx.keys;
    struct particle_data      *P_dev = ctx.P_dev;
    const struct topnode_data *tn    = ctx.tn;
    int *pt    = g_particle_topleaf;
    const int *dni = ctx.dni;
    int *stage = g_sorted_idx;   /* free until the bucket scatter runs, and large enough by construction */

    const double dc0 = DomainCorner[0], dc1 = DomainCorner[1], dc2 = DomainCorner[2];
    const double dlen = DomainLen;
    const int    bits = BITS_PER_DIMENSION;
    const int    ntl  = NTopleaves;
    const int    me   = ThisTask;
    const int    tbase = All.TreeNodeIndexBase, maxn = MaxNodes;
    const int    use_standing_tree = (topology_valid && Father && Nodes_base) ? 1 : 0;
    struct NODE *Nodes_uvm = Nodes;
    const int   *father    = Father;

    using ExSpace = Kokkos::DefaultExecutionSpace;
    ExSpace ex;
    std::string prep_fence_label;
    try { prep_fence_label = "topo_keys_and_assign"; }
    catch(...) { printf("gpu_topology_build: fence label alloc failed\n"); return 1; }
    int *ctr = g_counters_dev + TOPO_CTR_PREP_CROSSED;   /* device memory: see g_counters_dev */
    if(topo_counters_zero(ex, TOPO_CTR_PREP_CROSSED, 3) != 0) {
        topo_drain_or_abort(ex, prep_fence_label, "topo_keys_and_assign_zero");
        (void) gizmo_gpu_check_last_error("topo_keys_and_assign_zero", 3);
        return 1;
    }

    int prep_launch_ok = 1;
    try {
    Kokkos::parallel_for("topo_keys_and_assign", Kokkos::RangePolicy<ExSpace>(ex, 0, npart), KOKKOS_LAMBDA(int i) {
        /* Tested before the key is formed: outside the extent the key would name another cell. */
        if(position_outside_domain_extent(P_dev[i].Pos[0], P_dev[i].Pos[1], P_dev[i].Pos[2], dc0, dc1, dc2, dlen))
            {Kokkos::atomic_fetch_add(&ctr[2], 1); return;}
        Morton128 m;
        peanokey pkey = topo_key_of_position_(P_dev[i].Pos[0], P_dev[i].Pos[1], P_dev[i].Pos[2],
                                              dc0, dc1, dc2, dlen, bits, &m);
        keys[i] = m;
        int leaf = gpu_topleaf_for_key(tn, pkey);
        pt[i] = leaf;
        if(leaf < 0 || leaf >= ntl || dtask[leaf] == me) {return;}   /* the fast path: this rank owns it */
        stage[Kokkos::atomic_fetch_add(&ctr[0], 1)] = i;
        if(!use_standing_tree) {return;}
        int f = father[i];
        if(f < tbase || f >= tbase + maxn) {Kokkos::atomic_fetch_add(&ctr[1], 1); return;}
        Morton128 mf;
        peanokey fkey = topo_key_of_position_((double)Nodes_uvm[f].center[0],
                                              (double)Nodes_uvm[f].center[1],
                                              (double)Nodes_uvm[f].center[2],
                                              dc0, dc1, dc2, dlen, bits, &mf);
        int retained = gpu_topleaf_for_key(tn, fkey);
        if(retained < 0 || retained >= ntl || dtask[retained] != me) {Kokkos::atomic_fetch_add(&ctr[1], 1); return;}
        /* The leaf has to have a node in this tree before anything is attached to it: the clamp that
         * follows, and the growth pass after the build, both index Nodes[] with exactly this value.
         * An attachment naming a leaf whose node lies outside the tree is not usable, so it is
         * reported with the others that cannot be recovered rather than retained. */
        const int retained_node = dni[retained];
        if(retained_node < tbase || retained_node >= tbase + maxn) {Kokkos::atomic_fetch_add(&ctr[1], 1); return;}
        pt[i] = retained;
    });
    } catch(const std::exception &e) {
        printf("gpu_topology_build: topo_keys_and_assign launch failed: %s\n", e.what());
        prep_launch_ok = 0;
    } catch(...) {
        printf("gpu_topology_build: topo_keys_and_assign launch failed (unknown exception)\n");
        prep_launch_ok = 0;
    }
    if(!prep_launch_ok) {
        topo_drain_or_abort(ex, prep_fence_label, "topo_keys_and_assign");
        (void) gizmo_gpu_check_last_error("topo_keys_and_assign", npart);
        return 1;
    }
    int prep[3];
    if(topo_counters_get(ex, TOPO_CTR_PREP_CROSSED, prep, 3, prep_fence_label) != 0) {
        (void) gizmo_gpu_check_last_error("topo_keys_and_assign", npart);
        return 1;
    }
    if(gizmo_gpu_check_last_error("topo_keys_and_assign", npart) != 0) {return 1;}
    int n_crossed = prep[0], n_unrecovered = prep[1], n_outside_extent = prep[2];
    if(n_crossed_out)     {*n_crossed_out = (long) n_crossed;}
    if(n_unrecovered_out) {*n_unrecovered_out = (long) n_unrecovered;}
    if(n_outside_extent_out) {*n_outside_extent_out = (long) n_outside_extent;}

    if(n_crossed > 0 && use_standing_tree && n_unrecovered == 0) {
        if(g_retained_cap < n_crossed) {
            g_retained_slots = grow_int_buffer(g_retained_slots, g_retained_cap, n_crossed, "treescratch_build_retained_slots");
            if(!g_retained_slots) {g_retained_cap = 0; return 1;}
            g_retained_cap = n_crossed;
        }
        memcpy(g_retained_slots, stage, (size_t) n_crossed * sizeof(int));
        g_retained_n = n_crossed;
    }
    g_prepared_npart = npart;
    return 0;
}

/* Drop a prepared plan.  Called for any build the pre-build stage does not cover, so a later build
 * cannot consume keys and attachments computed for a different particle set. */
extern "C" void gpu_topology_forget_prepared(void)
{
    g_prepared_npart = -1;
    g_retained_n     = 0;
}

/* Grow the nodes holding a retained particle so their cubes cover where it actually is.  A retained
 * particle sits outside the nominal cube of the leaf it was kept in, and a node whose stated length
 * does not bound its contents can be accepted by an opening test that should have opened it.  This is
 * the same tolerance the tree already carries between rebuilds, where force_drift_node grows len by
 * the distance the node's contents can have moved.
 *
 * Runs after gpu_topology_finalize_father, which is what establishes the particle Father[] links, and
 * before the moments and the pseudo-particle exchange, which is what carries the grown top-leaf length
 * to the other ranks.  Walks the node's own SoA father links, because the AoS union still holds the
 * build-time suns layout at this point. */
static const std::string g_lbl_topo_retained_grow("topo_retained_grow");
static const std::string g_lbl_topo_retained_grow_recover("topo_retained_grow_recover");

extern "C" int gpu_topology_grow_retained_paths(void)
{
    if(g_retained_n <= 0) {return 0;}

    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->center || !soa->len || !soa->father) {printf("gpu_topology_grow_retained_paths: SoA not ready\n"); return 1;}
    const int *dni = gpu_peano_walk_domain_node_index();
    if(!dni) {printf("gpu_topology_grow_retained_paths: peano-walk mirror null\n"); return 1;}

    gpu_particles_arena_set_site("gpu_topology_grow_retained_paths");
    gpu_particles_arena_acquire(NumPart, P, CellP);
    struct particle_data *P_dev = gpu_particles_arena_P();
    if(!P_dev) {printf("gpu_topology_grow_retained_paths: P_dev null\n"); return 1;}

    const int *ret = g_retained_slots;
    const int  nret = g_retained_n;
    const int  tbase = All.TreeNodeIndexBase, maxn = MaxNodes;
    const int  ntl = NTopleaves;
    struct NODE *Nodes_uvm  = Nodes;
    const int   *father     = Father;
    int         *pt         = g_particle_topleaf;
    const Vec3<MyFloat> *soa_center = soa->center;
    MyFloat     *soa_len    = soa->len;
    const int   *soa_father = soa->father;

    int *ctr_dev = topo_counters_dev();
    if(!ctr_dev) {printf("gpu_topology_grow_retained_paths: counter alloc failed\n"); return 1;}
    Kokkos::DefaultExecutionSpace ex;
    if(topo_counters_zero(ex, TOPO_CTR_UNREACHED, 1) != 0) {
        printf("gpu_topology_grow_retained_paths: counter zero failed\n");
        return 1;
    }

    int launch_ok = 1;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        Kokkos::parallel_for(g_lbl_topo_retained_grow, Kokkos::RangePolicy<>(ex, 0, nret), KOKKOS_LAMBDA(int j) {
            int i = ret[j];
            /* Same index, same reason as the clamp: bound the leaf before reading the map. */
            const int lf = pt[i];
            int leaf_node = (lf >= 0 && lf < ntl) ? dni[lf] : -1;
            int no = father[i];
            volatile int reached_leaf = 0;
            for(int guard = 0; guard < GIZMO_GPU_MORTON_MAX_DEPTH + 8; guard++) {
                if(no < tbase || no >= tbase + maxn) {break;}
                const int k = no - tbase;
                Vec3<double> sep = {(double)P_dev[i].Pos[0] - (double)soa_center[k][0],
                                    (double)P_dev[i].Pos[1] - (double)soa_center[k][1],
                                    (double)P_dev[i].Pos[2] - (double)soa_center[k][2]};
                nearest_xyz(sep, -1);
                double reach = fabs(sep[0]);
                if(fabs(sep[1]) > reach) {reach = fabs(sep[1]);}
                if(fabs(sep[2]) > reach) {reach = fabs(sep[2]);}
                /* Unconditional: several retained particles can share a node, so reading the length
                 * first to decide whether to raise it would be a plain load racing with their atomic
                 * writes.  The maximum is already a no-op when the node is wide enough, and this path
                 * only runs for particles that crossed a top-leaf boundary. */
                const MyFloat need = (MyFloat)(2.0 * reach);
                Kokkos::atomic_max(&Nodes_uvm[no].len, need);
                Kokkos::atomic_max(&soa_len[k], need);
                if(no == leaf_node) {reached_leaf = 1; break;}
                no = soa_father[k];
            }
            /* The retained top-leaf is an ancestor of this particle's node by construction, so failing to
             * arrive at it means the node chain is not what the build just emitted.  It matters because
             * that leaf is the one whose length is exchanged: left ungrown, every other rank would bound
             * it by its nominal cube while it holds a particle outside. */
            if(!reached_leaf) {Kokkos::atomic_fetch_add(&ctr_dev[TOPO_CTR_UNREACHED], 1);}
        });
    } catch(const std::exception &e) {
        printf("gpu_topology_grow_retained_paths: launch failed: %s\n", e.what());
        launch_ok = 0;
    } catch(...) {
        printf("gpu_topology_grow_retained_paths: launch failed\n");
        launch_ok = 0;
    }
    if(!launch_ok) {
        topo_drain_or_abort(ex, g_lbl_topo_retained_grow_recover, "topo_retained_grow");
        (void) gizmo_gpu_check_last_error("topo_retained_grow", nret);
        return 1;
    }
    int n_unreached = 0;
    if(topo_counters_get(ex, TOPO_CTR_UNREACHED, &n_unreached, 1, g_lbl_topo_retained_grow, &g_lbl_topo_retained_grow_recover) != 0) {
        (void) gizmo_gpu_check_last_error("topo_retained_grow", nret);
        return 1;
    }
    if(gizmo_gpu_check_last_error("topo_retained_grow", nret) != 0) {return 1;}
    if(n_unreached) {
        printf("gpu_topology_grow_retained_paths: task %d failed to reach the retained top-leaf for %d of "
               "%d particles; their leaves would be published at a length that does not bound them.\n",
               ThisTask, n_unreached, nret);
        return 1;
    }
    return 0;
}

/* ---------------- 6.5c3 BFS topology emission ---------------------- */

namespace {

/* Per-internal-node BFS unit. */
struct BfsItem {
    int parent_soa;   /* parent's SoA index (= Nodes[] absolute - tree_base) */
    int range_first;  /* particle range [range_first, range_last) in sorted_idx */
    int range_last;
    int parent_depth; /* octree depth of parent (root = 0); split bits read at this level */
};

}  /* anonymous namespace */


/* BFS level boundaries [g_bfs_level_bounds[L], g_bfs_level_bounds[L+1]) in SoA node indices
 * for the most recent successful gpu_topology_emit_bfs() call. Every node emitted during level L
 * has its father strictly below g_bfs_level_bounds[L]. */
static int g_bfs_level_bounds[GIZMO_GPU_MORTON_MAX_DEPTH + 6];
static int g_bfs_num_levels = 0;

extern "C" int gpu_topology_bfs_level_bounds(const int **bounds_out)
{
    if(bounds_out) {*bounds_out = (g_bfs_num_levels > 0) ? g_bfs_level_bounds : NULL;}
    return g_bfs_num_levels;
}

extern "C" void gpu_topology_invalidate_bfs_levels(void)
{
    g_bfs_num_levels = 0;
    g_topleaf_data_full_npart = -1;
}

extern "C" int gpu_topology_emit_bfs(int start_node_index, int *new_node_count_out)
{
    g_bfs_num_levels = 0;
    if(new_node_count_out) {*new_node_count_out = start_node_index;}
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
    } catch(const std::exception &e) {
        printf("gpu_topology_emit_bfs: All-mirror sync failed: %s\n", e.what());
        Kokkos::DefaultExecutionSpace ex;
        topo_drain_or_abort(ex, g_topo_counters_recover_lbl, "topo_bfs_all_sync");
        return 3;
    } catch(...) {
        printf("gpu_topology_emit_bfs: All-mirror sync failed\n");
        Kokkos::DefaultExecutionSpace ex;
        topo_drain_or_abort(ex, g_topo_counters_recover_lbl, "topo_bfs_all_sync");
        return 3;
    }

    /* Dependencies. */
    int             *sidx = (int *) gpu_topology_build_sorted_idx();  /* writable for collocation reshuffle */
    const int       *tsta = gpu_topology_build_topleaf_start();
    const int       *tcnt = gpu_topology_build_topleaf_count();
    const Morton128 *keys = gpu_morton_keys();
    const int       *dni  = gpu_peano_walk_domain_node_index();
    if(!sidx || !tsta || !tcnt || !keys || !dni) {
        printf("gpu_topology_emit_bfs: data-path / peano-walk scratch null\n");
        return 3;
    }

    /* For collocation RNG: need P_dev[].ID lookup inside the kernel. */
    gpu_particles_arena_set_site("gpu_topology_emit_bfs");
    gpu_particles_arena_acquire(NumPart, P, CellP);
    struct particle_data *P_dev = gpu_particles_arena_P();
    if(!P_dev) {printf("gpu_topology_emit_bfs: P_dev null\n"); return 3;}

    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa) {printf("gpu_topology_emit_bfs: SoA null\n"); return 3;}

    /* Subset slot->particle map (set by gpu_topology_build_data_path; NULL for
     * identity/full builds). Used to translate sidx slots to real P[] indices
     * at the two real-particle boundaries below: the collocation ID read and
     * the leaf emission into suns. keys[sidx[*]] + the split helpers stay slot-
     * indexed. Father[]/Nextnode[] inherit real indices via the leaf slots. */
    const int *stp = g_slot_map_active ? g_slot_to_particle : NULL;

    /* Capture SoA pointers for kernel use. */
    Vec3<MyFloat> *soa_center  = soa->center;
    integertime   *soa_ti      = soa->node_ti;
    const integertime ti_build = All.Ti_Current;   /* the build stamps every node here */
    MyFloat       *soa_len     = soa->len;
    int           *soa_father  = soa->father;
    int           *soa_suns    = soa->suns_backup;
    if(!soa_center || !soa_len || !soa_father || !soa_suns) {
        printf("gpu_topology_emit_bfs: SoA core fields not allocated\n");
        return 3;
    }
#if TREE_LEAF_BUCKET_SIZE > 1
    /* Records for the leaves that hold more than one particle.  A recorded leaf has at least two
     * members, so half the particle slots is an exact bound and the allocation never has to grow
     * mid-build.  The count is reset here rather than where the memory is taken, so that a build
     * which is retried after an overflow starts from an empty list instead of appending to the
     * abandoned attempt's records. */
    {
        /* Sized to the particles THIS build covers, which for a subset build is far fewer than the
         * tree's capacity; a recorded leaf holds at least two of them, so half is an exact bound. */
        const int cap_needed = g_sorted_npart / 2 + 1;
        if(g_leaf_chain_cap < cap_needed) {
            if(g_leaf_chain) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_leaf_chain);}
            g_leaf_chain = (struct LeafChainRecord *) gizmo_gpu_alloc_shared(
                (long) cap_needed * sizeof(struct LeafChainRecord), "treescratch_build_leaf_chain");
            g_leaf_chain_cap = g_leaf_chain ? cap_needed : 0;
        }
        if(!g_leaf_chain) {
            printf("gpu_topology_emit_bfs: rank %d could not reserve %d leaf records; the tree is not\n"
                   "built rather than retried, because this is an allocation failure and not a shortage\n"
                   "of tree nodes.\n", ThisTask, cap_needed);
            fflush(stdout);
            return 3;
        }
        g_leaf_chain_count = 0;
        g_last_build_leaf_chain_count = 0;
    }
    struct LeafChainRecord *chain_out = g_leaf_chain;
    int *chain_n   = g_counters_dev + TOPO_CTR_LEAF_CHAIN;   /* device memory: see g_counters_dev */
    int  chain_cap = g_leaf_chain_cap;
#endif

    int ntl       = NTopleaves;
    int max_nodes = MaxNodes;
    int tree_base  = All.TreeNodeIndexBase;

    /* The worklist sizes, the node counter and the failure flag are taken by device atomics, so they
     * live in device memory (see g_counters_dev); the host reads them with an explicit copy, h[] below,
     * once per level.  Slots BFS_A and BFS_B alternate as the current and the next worklist size. */
    if(!topo_counters_dev()) {printf("gpu_topology_emit_bfs: counter alloc failed\n"); return 3;}
    using ExSpace = Kokkos::DefaultExecutionSpace;

    /* Device-local BFS worklists allocated via non-throwing allocator and explicitly freed
     * right after the final confirmed BFS fence (zero HBM retained past BFS, and no throwing
     * scope-exit destructor if a device fault triggers an early return). */
    const size_t wl_bytes = (size_t) max_nodes * sizeof(BfsItem);
    BfsItem *wl_a = (BfsItem *) gizmo_gpu_alloc_device(wl_bytes, "treescratch_build_bfs_wl_a");
    BfsItem *wl_b = wl_a ? (BfsItem *) gizmo_gpu_alloc_device(wl_bytes, "treescratch_build_bfs_wl_b") : NULL;
    if(!wl_a || !wl_b) {
        gizmo_gpu_free_device_unfenced(wl_a);
        gizmo_gpu_free_device_unfenced(wl_b);
        printf("gpu_topology_emit_bfs: worklist alloc failed (max_nodes=%d)\n", max_nodes);
        return 3;
    }

    ExSpace ex;
    std::string bfs_fence_label;
    try { bfs_fence_label = "topo_bfs"; }
    catch(...) {
        gizmo_gpu_free_device_unfenced(wl_a);
        gizmo_gpu_free_device_unfenced(wl_b);
        printf("gpu_topology_emit_bfs: fence label alloc failed\n");
        return 3;
    }
    int h[TOPO_CTR_LEAF_CHAIN + 1] = {0, 0, start_node_index, 0, 0};
    int *ctr_dev = g_counters_dev;
    int init_ok = 1;
    try {
        Kokkos::parallel_for("topo_bfs_ctr_init", Kokkos::RangePolicy<ExSpace>(ex, 0, 1), KOKKOS_LAMBDA(int) {
            ctr_dev[TOPO_CTR_BFS_A]      = 0;
            ctr_dev[TOPO_CTR_BFS_B]      = 0;
            ctr_dev[TOPO_CTR_BFS_NODES]  = start_node_index;
            ctr_dev[TOPO_CTR_BFS_FAIL]   = 0;
            ctr_dev[TOPO_CTR_LEAF_CHAIN] = 0;
        });
    } catch(const std::exception &e) {
        printf("gpu_topology_emit_bfs: topo_bfs_ctr_init launch failed: %s\n", e.what());
        init_ok = 0;
    } catch(...) {
        printf("gpu_topology_emit_bfs: topo_bfs_ctr_init launch failed\n");
        init_ok = 0;
    }
    if(!init_ok) {
        topo_drain_or_abort(ex, bfs_fence_label, "topo_bfs_ctr_init");
        (void) gizmo_gpu_check_last_error("topo_bfs_ctr_init", 1);
        gizmo_gpu_free_device_unfenced(wl_a);
        gizmo_gpu_free_device_unfenced(wl_b);
        return 3;
    }
    int cur = TOPO_CTR_BFS_A;   /* which slot holds the current worklist's size */
    int *sz_curr = g_counters_dev + TOPO_CTR_BFS_A;
    int *sz_next = g_counters_dev + TOPO_CTR_BFS_B;
    int *ncount  = g_counters_dev + TOPO_CTR_BFS_NODES;
    int *fail    = g_counters_dev + TOPO_CTR_BFS_FAIL;

    /* Initial population: for each topleaf with >= 1 particle, push a
     * BfsItem.  Compute parent_depth from the topleaf's len. */
    const double dlen = DomainLen;
    try {
        Kokkos::parallel_for("topo_bfs_init", Kokkos::RangePolicy<ExSpace>(ex, 0, ntl), KOKKOS_LAMBDA(int t) {
            int count = tcnt[t];
            if(count < 1) {return;}
            int parent_abs = dni[t];
            int parent_soa = parent_abs - tree_base;
            if(parent_soa < 0 || parent_soa >= max_nodes) {return;}

            /* Topleaf depth = log2(DomainLen / topleaf_len), exact integer. */
            double len_d = (double)soa_len[parent_soa];
            int depth = 0;
            if(len_d > 0.0) {
                double r = dlen / len_d;
                while(r > 1.5 && depth < 64) {depth++; r *= 0.5;}
            }

            BfsItem w;
            w.parent_soa   = parent_soa;
            w.range_first  = tsta[t];
            w.range_last   = tsta[t] + count;
            w.parent_depth = depth;
            int slot = Kokkos::atomic_fetch_add(sz_curr, 1);
            if(slot < max_nodes) {wl_a[slot] = w;}
            else {Kokkos::atomic_fetch_max(fail, 1);}
        });
    } catch(const std::exception &e) {
        printf("gpu_topology_emit_bfs: topo_bfs_init launch failed: %s\n", e.what());
        init_ok = 0;
    } catch(...) {
        printf("gpu_topology_emit_bfs: topo_bfs_init launch failed\n");
        init_ok = 0;
    }
    if(!init_ok) {
        topo_drain_or_abort(ex, bfs_fence_label, "topo_bfs_init");
        (void) gizmo_gpu_check_last_error("topo_bfs_init", ntl);
        gizmo_gpu_free_device_unfenced(wl_a);
        gizmo_gpu_free_device_unfenced(wl_b);
        return 3;
    }
    if(topo_counters_get(ex, TOPO_CTR_BFS_A, h, TOPO_CTR_LEAF_CHAIN + 1, bfs_fence_label) != 0) {
        (void) gizmo_gpu_check_last_error("topo_bfs_init", ntl);
        gizmo_gpu_free_device_unfenced(wl_a);
        gizmo_gpu_free_device_unfenced(wl_b);
        return 3;
    }
    if(gizmo_gpu_check_last_error("topo_bfs_init", ntl) != 0) {
        gizmo_gpu_free_device_unfenced(wl_a);
        gizmo_gpu_free_device_unfenced(wl_b);
        return 3;
    }

    if(h[TOPO_CTR_BFS_FAIL]) {
        gizmo_gpu_free_device_unfenced(wl_a);
        gizmo_gpu_free_device_unfenced(wl_b);
        printf("gpu_topology_emit_bfs: worklist overflow at init\n");
        return h[TOPO_CTR_BFS_FAIL];
    }


    /* BFS loop: each iteration processes wl_curr, populates wl_next. */
    BfsItem *wl_curr = wl_a;
    BfsItem *wl_next = wl_b;
    int bfs_bounds_tmp[GIZMO_GPU_MORTON_MAX_DEPTH + 6];
    int bfs_nlevels_tmp = 0;
    bfs_bounds_tmp[0] = h[TOPO_CTR_BFS_NODES];
    int level_guard = 0;
    while(h[cur] > 0 && h[TOPO_CTR_BFS_FAIL] == 0 && level_guard < GIZMO_GPU_MORTON_MAX_DEPTH + 4) {
        int curr_size = h[cur];
        if(topo_counters_zero(ex, TOPO_CTR_BFS_A + TOPO_CTR_BFS_B - cur, 1) != 0) {
            topo_drain_or_abort(ex, bfs_fence_label, "topo_bfs_level_zero");
            (void) gizmo_gpu_check_last_error("topo_bfs_level_zero", 1);
            gizmo_gpu_free_device_unfenced(wl_a);
            gizmo_gpu_free_device_unfenced(wl_b);
            return 3;
        }

        int level_ok = 1;
        try {
        Kokkos::parallel_for("topo_bfs_level", Kokkos::RangePolicy<ExSpace>(ex, 0, curr_size), KOKKOS_LAMBDA(int i) {
            BfsItem w = wl_curr[i];

            /* Read parent geometry from SoA. */
            Vec3<MyFloat> pc = soa_center[w.parent_soa];
            MyFloat       pl = soa_len[w.parent_soa];
            MyFloat       lh = (MyFloat)(0.25 * (double)pl);  /* offset of child center from parent center */
            MyFloat       cl = (MyFloat)(0.5  * (double)pl);  /* child len */

            /* 8-way split.  Default: Morton bits at split level = parent_depth.
             * Collocation: if the range is fully collocated (LCP >= 126),
             * Morton-bit split would put everything in one octant -> infinite
             * recursion.  Reshuffle by random per-particle octant instead,
             * matching CPU forcetree.cc:267-273 semantics.  Each BFS level
             * uses parent_depth as the RNG counter, so re-rolls every level. */
            int child_starts[9];
            int range_count = w.range_last - w.range_first;
            int do_random = 0;
            if(range_count > 1) {
                int lo_idx = sidx[w.range_first];
                int hi_idx = sidx[w.range_last - 1];
                int lcp = gpu_morton_lcp_bits(keys[lo_idx], keys[hi_idx]);
                if(lcp >= 126) {
                    /* Collocated range (keys identical). Randomizing octants HERE —
                     * at the isolation depth, node len ~ the local interparticle
                     * separation — detaches the descendants' cubes from the true
                     * particle positions by up to ~len, which silently breaks every
                     * geometric cube-prune walk (neighbor export, gravity opening).
                     * The CPU build (forcetree.cc:223) randomizes ONLY once
                     * len < EPSILON_FOR_TREERND_SUBNODE_SPLITTING * softening, so
                     * the mislocation is bounded by a scale no physics query can
                     * resolve. Mirror that floor: ABOVE it, keep the deterministic
                     * key split (identical keys -> one occupied child; the chain
                     * descends, len halves, depth advances — no infinite recursion).
                     * Randomize only below the floor, or when the key bits are
                     * exhausted (mislocation then <= box/2^42, negligible).
                     * ForceSoftening not yet cached (first build) reads as 0 ->
                     * floor 0 -> falls through to the bit-exhaustion arm: safe. */
                    double split_scale = 0;
                    for(int j = w.range_first; j < w.range_last; j++) {
                        int sj = sidx[j];
                        double fs = (double)P_dev[stp ? stp[sj] : sj].ForceSoftening;
                        if(j == w.range_first || fs < split_scale) {split_scale = fs;}
                    }
                    if((double)cl < EPSILON_FOR_TREERND_SUBNODE_SPLITTING * split_scale
                       || w.parent_depth >= GIZMO_GPU_MORTON_MAX_DEPTH) {do_random = 1;}
                }
            }
            if(do_random) {
                /* Inner lambda must NOT use KOKKOS_FUNCTION (extended __host__ __device__
                 * lambda) -- nvcc forbids nesting extended lambdas inside each other.
                 * Plain capture is implicitly __device__ inside the outer KOKKOS_LAMBDA. */
                auto id_of = [P_dev, stp] (int idx) -> uint64_t {
                    return (uint64_t) P_dev[stp ? stp[idx] : idx].ID;
                };
                gpu_morton_split_8way_random_inplace(
                    sidx + w.range_first, range_count, id_of,
                    (uint64_t) w.parent_depth, child_starts);
            } else {
                gpu_morton_split_8way(sidx, keys, w.range_first, w.range_last,
                                      w.parent_depth, child_starts);
            }

            for(int k = 0; k < 8; k++) {
                int rf = w.range_first + child_starts[k];
                int rl = w.range_first + child_starts[k+1];
                int cnt = rl - rf;
                int slot_value = -1;

#if TREE_LEAF_BUCKET_SIZE == 1
                if(cnt == 1) {
#else
                if(cnt >= 1 && cnt <= TREE_LEAF_BUCKET_SIZE) {
#endif
                    /* Terminal leaf: this child holds few enough particles that subdividing it
                     * further costs more tree than it saves work, so it is not split at all.  The
                     * slot carries the FIRST particle; at a leaf size above one the rest are
                     * linked behind it once the leaf's successor is known, so a walk reaches them
                     * exactly as it reaches any run of particles and no walker learns a new node
                     * kind.  The member count is NOT stored on the tree, because particles are
                     * inserted into a live tree without a rebuild and any cached count would go
                     * stale; the record written below describes this build only and is retired
                     * before anything can insert.
                     *
                     * At TREE_LEAF_BUCKET_SIZE == 1 the test above is `cnt == 1` and nothing but
                     * the slot is written: the historical single-particle leaf, exactly. */
                    slot_value = stp ? stp[sidx[rf]] : sidx[rf];
#if TREE_LEAF_BUCKET_SIZE > 1
                    if(cnt > 1) {
                        /* Record the leaf and move on.  Linking the members here would make one
                         * thread walk the whole leaf while its neighbours handle one particle each,
                         * which is the imbalance this tree is being changed to avoid; the links are
                         * written later, one thread per member. */
                        const int slot = Kokkos::atomic_fetch_add(chain_n, 1);
                        if(slot < chain_cap) {
                            chain_out[slot].range_first = rf;
                            chain_out[slot].count       = cnt;
                            chain_out[slot].parent_abs  = tree_base + w.parent_soa;
                            chain_out[slot].successor   = -1;
                        }
                    }
#endif
                } else if(cnt > 1) {
                    /* Allocate a new internal node from the device counter.
                     * Collocation in the sub-range is OK -- the next BFS
                     * level on this child will trigger the random reshuffle
                     * at its parent boundary check. */
                    int new_soa = Kokkos::atomic_fetch_add(ncount, 1);
                    if(new_soa >= max_nodes) {
                        Kokkos::atomic_fetch_max(fail, 1);
                        continue;
                    }
                    /* Initialize child node geometry + suns + father. */
                    Vec3<MyFloat> cc;
                    cc[0] = pc[0] + ((k & 1) ? lh : -lh);
                    cc[1] = pc[1] + ((k & 2) ? lh : -lh);
                    cc[2] = pc[2] + ((k & 4) ? lh : -lh);
                    soa_center[new_soa] = cc;
                    soa_len[new_soa]    = cl;
                    if(soa_ti) {soa_ti[new_soa] = ti_build;}   /* pairs with the length */
                    soa_father[new_soa] = w.parent_soa + tree_base;
                    long sb = (long)new_soa * 8;
                    for(int s = 0; s < 8; s++) {soa_suns[sb + s] = -1;}

                    slot_value = tree_base + new_soa;

                    /* Push child BFS entry. */
                    BfsItem nw;
                    nw.parent_soa   = new_soa;
                    nw.range_first  = rf;
                    nw.range_last   = rl;
                    nw.parent_depth = w.parent_depth + 1;
                    int slot = Kokkos::atomic_fetch_add(sz_next, 1);
                    if(slot < max_nodes) {wl_next[slot] = nw;}
                    else {Kokkos::atomic_fetch_max(fail, 1);}
                }
                /* Write parent.suns[k]. */
                long pb = (long)w.parent_soa * 8;
                soa_suns[pb + k] = slot_value;
            }
        });
        } catch(const std::exception &e) {
            printf("gpu_topology_emit_bfs: topo_bfs_level launch failed: %s\n", e.what());
            level_ok = 0;
        } catch(...) {
            printf("gpu_topology_emit_bfs: topo_bfs_level launch failed\n");
            level_ok = 0;
        }
        if(!level_ok) {
            topo_drain_or_abort(ex, bfs_fence_label, "topo_bfs_level");
            (void) gizmo_gpu_check_last_error("topo_bfs_level", curr_size);
            gizmo_gpu_free_device_unfenced(wl_a);
            gizmo_gpu_free_device_unfenced(wl_b);
            return 3;
        }
        /* Swap worklists. */
        BfsItem *tmp = wl_curr; wl_curr = wl_next; wl_next = tmp;
        int *tmpp = sz_curr; sz_curr = sz_next; sz_next = tmpp;
        cur = TOPO_CTR_BFS_A + TOPO_CTR_BFS_B - cur;
        level_guard++;
        if(topo_counters_get(ex, TOPO_CTR_BFS_A, h, TOPO_CTR_LEAF_CHAIN + 1, bfs_fence_label) != 0) {
            (void) gizmo_gpu_check_last_error("topo_bfs_level", curr_size);
            gizmo_gpu_free_device_unfenced(wl_a);
            gizmo_gpu_free_device_unfenced(wl_b);
            return 3;
        }
        if(gizmo_gpu_check_last_error("topo_bfs_level", curr_size) != 0) {
            gizmo_gpu_free_device_unfenced(wl_a);
            gizmo_gpu_free_device_unfenced(wl_b);
            return 3;
        }
        bfs_bounds_tmp[++bfs_nlevels_tmp] = h[TOPO_CTR_BFS_NODES];
    }
    gizmo_gpu_free_device_unfenced(wl_a);
    gizmo_gpu_free_device_unfenced(wl_b);
#if TREE_LEAF_BUCKET_SIZE > 1
    g_leaf_chain_count = h[TOPO_CTR_LEAF_CHAIN];
    g_last_build_leaf_chain_count = g_leaf_chain_count;
#endif


#if TREE_LEAF_BUCKET_SIZE > 1
    /* Early diagnostic check of every leaf-chain record before father assignment and link
     * materialization run (both consumers also retain range/index guards at dereference sites).
     * Reports the first offending record and specific failure reason rather than just a count. */
    if(g_leaf_chain_count >= 0 && g_leaf_chain_count <= g_leaf_chain_cap) {
        const int nrec_chk = g_leaf_chain_count;
        const struct LeafChainRecord *chk = g_leaf_chain;
        const int *sidx_chk  = g_sorted_idx;
        const int *stp_chk   = g_slot_map_active ? g_slot_to_particle : NULL;
        const int  np_chk    = g_sorted_npart;
        const int  slots_chk = All.TreeParticleSlots;
        const int  node_lo   = tree_base, node_hi = tree_base + max_nodes;
        int *badrec = (int *) gizmo_gpu_alloc_shared(2 * sizeof(int), "treescratch_build_ctr");
        if(!badrec) {
            printf("gpu_topology_emit_bfs: could not allocate the record check\n");
            return 3;
        }
        badrec[0] = -1; badrec[1] = 0;
        int chk_ok = 1;
        try {
            Kokkos::parallel_for("leaf_chain_check", Kokkos::RangePolicy<ExSpace>(ex, 0, nrec_chk), KOKKOS_LAMBDA(int r) {
                const struct LeafChainRecord d = chk[r];
                int why = 0;
                if(d.count < 2)                                   {why = 1;}
                else if(d.count > np_chk || d.range_first < 0 || d.range_first > np_chk - d.count) {why = 2;}
                else if(d.parent_abs < node_lo || d.parent_abs >= node_hi)     {why = 3;}
                else {
                    for(int m = 0; m < d.count && !why; m++) {
                        const int s = sidx_chk[d.range_first + m];
                        if(s < 0 || s >= np_chk) {why = 4; break;}
                        const int pp = stp_chk ? stp_chk[s] : s;
                        if(pp < 0 || pp >= slots_chk) {why = 5; break;}
                    }
                }
                if(why) {if(Kokkos::atomic_fetch_add(&badrec[1], 1) == 0) {badrec[0] = r * 8 + why;}}
            });
        } catch(const std::exception &e) {
            printf("gpu_topology_emit_bfs: leaf_chain_check launch failed: %s\n", e.what());
            chk_ok = 0;
        } catch(...) {
            printf("gpu_topology_emit_bfs: leaf_chain_check launch failed\n");
            chk_ok = 0;
        }
        int chk_fence_ok = 1;
        try {
            ex.fence(bfs_fence_label);
        } catch(const std::exception &e) {
            printf("gpu_topology_emit_bfs: leaf_chain_check fence failed: %s\n", e.what());
            chk_fence_ok = 0;
        } catch(...) {
            printf("gpu_topology_emit_bfs: leaf_chain_check fence failed\n");
            chk_fence_ok = 0;
        }
        if(!chk_fence_ok) {
            topo_drain_or_abort(ex, g_topo_counters_recover_lbl, "leaf_chain_check_recover");
            (void) gizmo_gpu_check_last_error("leaf_chain_check", nrec_chk);
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(badrec);
            return 3;
        }
        if(!chk_ok || gizmo_gpu_check_last_error("leaf_chain_check", nrec_chk) != 0) {
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(badrec);
            return 3;
        }
        const int nbad = badrec[1];
        /* Whichever thread won the counter writes this, so a nonzero count should always carry a
         * record; clamp anyway, because the alternative is indexing the reason table at -1. */
        const int first = (badrec[0] >= 0) ? badrec[0] : 0;
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(badrec);
        if(nbad > 0) {
            static const char *why_text[6] = {"", "fewer than two members", "a range outside the particles this build covers",
                                              "a parent outside the local nodes", "a sorted-order entry out of range",
                                              "a member outside the tree's particle slots"};
            printf("gpu_topology_emit_bfs: rank %d wrote %d unusable leaf record(s); the first is record %d,\n"
                   "which has %s. Nothing is indexed through these, so the tree is not built.\n",
                   ThisTask, nbad, first / 8, why_text[first % 8]);
            fflush(stdout);
            return 3;
        }
    }
    if(g_leaf_chain_count > g_leaf_chain_cap) {
        printf("gpu_topology_emit_bfs: rank %d found %d multi-particle leaves but reserved room for %d.\n"
               "Each holds at least two particles, so this cannot happen for a well-formed tree; the\n"
               "build stops rather than leaving part of the tree unthreaded.\n",
               ThisTask, g_leaf_chain_count, g_leaf_chain_cap);
        fflush(stdout);
        return 3;
    }
#endif
    int rc = (h[TOPO_CTR_BFS_FAIL] == 0) ? 0 : h[TOPO_CTR_BFS_FAIL];
    int new_total = h[TOPO_CTR_BFS_NODES];
    int work_left = h[cur];
    if(new_node_count_out) {*new_node_count_out = new_total;}

    /* Ask whether work was LEFT, not whether the last allowed level was used: a breadth-first walk
     * that finishes exactly on that level leaves an empty worklist and has not exceeded anything.
     * Testing the level alone reported a completed build as a failure, which the caller now treats
     * as fatal rather than retrying, so the distinction has to be right. */
    if(work_left > 0 && level_guard >= GIZMO_GPU_MORTON_MAX_DEPTH + 4 && rc == 0) {
        printf("gpu_topology_emit_bfs: BFS exceeded depth guard (level=%d) with work still pending -- a node is not subdividing\n", level_guard);
        return 4;
    }
    if(rc == 0) {
        g_bfs_num_levels = bfs_nlevels_tmp;
        for(int L = 0; L <= bfs_nlevels_tmp; L++) {g_bfs_level_bounds[L] = bfs_bounds_tmp[L];}
    }
    return rc;
}
static const std::string g_lbl_topo_writeback_to_aos("topo_writeback_to_aos");
static const std::string g_lbl_topo_writeback_fence("topo_writeback_to_aos_fence");
static const std::string g_lbl_topo_writeback_recover("topo_writeback_to_aos_recover");

extern "C" int gpu_topology_writeback_to_aos(int first_soa_idx, int last_soa_idx)
{
    if(last_soa_idx <= first_soa_idx) {return 0;}

    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa) {return 1;}
    Vec3<MyFloat> *soa_center  = soa->center;
    MyFloat       *soa_len     = soa->len;
    if(!soa_center || !soa_len) {return 1;}

    /* GPU kernel writeback of geometry (len/center) for BFS-emitted nodes.
     * u.suns is no longer written because force_update_node_recursive is retired
     * and all finalize passes read soa->suns_backup directly. */
    struct NODE *Nodes_uvm = Nodes_base;
    int range = last_soa_idx - first_soa_idx;
    int base_k = first_soa_idx;
    Kokkos::DefaultExecutionSpace ex;
    try {
        Kokkos::parallel_for(g_lbl_topo_writeback_to_aos, Kokkos::RangePolicy<>(ex, 0, range), KOKKOS_LAMBDA(int j) {
            int k = base_k + j;
            Nodes_uvm[k].len       = soa_len[k];
            Nodes_uvm[k].center    = soa_center[k];
        });
        ex.fence(g_lbl_topo_writeback_fence);
    } catch(const std::exception &e) {
        printf("gpu_topology_writeback_to_aos: launch/fence failed: %s\n", e.what());
        topo_drain_or_abort(ex, g_lbl_topo_writeback_recover, "topo_writeback_to_aos");
        (void) gizmo_gpu_check_last_error("topo_writeback_to_aos", range);
        return 1;
    } catch(...) {
        printf("gpu_topology_writeback_to_aos: launch/fence failed\n");
        topo_drain_or_abort(ex, g_lbl_topo_writeback_recover, "topo_writeback_to_aos");
        (void) gizmo_gpu_check_last_error("topo_writeback_to_aos", range);
        return 1;
    }
    if(gizmo_gpu_check_last_error("topo_writeback_to_aos", range) != 0) {return 1;}
    return 0;
}

extern "C" const int *gpu_topology_build_sorted_idx(void)        { return g_sorted_idx;       }
extern "C" const int *gpu_topology_build_topleaf_start(void)     { return g_topleaf_start;    }
extern "C" const int *gpu_topology_build_topleaf_count(void)     { return g_topleaf_count;    }
extern "C" const int *gpu_topology_build_particle_topleaf(void)  { return g_particle_topleaf; }

extern "C" const int *gpu_topology_build_particle_topleaf_host_ptr(int npart)
{
    if(!gizmo_gpu_default_space_is_host() || npart <= 0) {return NULL;}
    if(g_bfs_num_levels <= 0 || g_topleaf_data_full_npart != npart || !g_particle_topleaf) {return NULL;}
    return g_particle_topleaf;
}

extern "C" int gpu_topology_build_particle_topleaf_full_npart(void)
{
    if(g_bfs_num_levels <= 0 || !g_particle_topleaf) {return -1;}
    return g_topleaf_data_full_npart;
}

extern "C" int gpu_topology_build_slot_map_active(void)
{
    return g_slot_map_active ? 1 : 0;
}

/* The two passes below finish a multi-particle leaf, and both divide a leaf across threads rather
 * than giving one thread the whole leaf.  That division is the point: a leaf may hold anything from
 * two particles to several thousand, and walking a long one in a single thread while its neighbours
 * handle one particle each reproduces, inside the build, the same imbalance the leaves exist to
 * remove.
 *
 * Whether that division is worth making depends on how long a leaf can be, which the leaf size fixes
 * at compile time.  At a small cap a leaf holds a handful of particles and a flat loop over the
 * leaves is both simpler and faster than giving each one a team of idle lanes; past that the team is
 * what keeps a long leaf off a single thread.  A host backend always takes the flat form: its leaves
 * are already spread across threads and there are no lanes to divide them among.
 *
 * Neither pass may run at a leaf size of one: there is nothing to divide, and the ordinary passes
 * already do the work. */

/* Give every particle in a multi-particle leaf the node it hangs from.  The moment pass reads
 * Father[] per particle, so a member left pointing at an older node would contribute its mass to the
 * wrong node with nothing visible in the output.  Runs after Father[] is cleared and before the
 * moments are accumulated. */
extern "C" int gpu_leaf_chain_assign_fathers(void)
{
#if TREE_LEAF_BUCKET_SIZE == 1
    return 0;
#else
    if(Numnodestree <= 0) {return 0;}
    if(!g_leaf_chain) {return 0;}
    const int nrec = g_leaf_chain_count;
    if(nrec <= 0) {return 0;}
    if(!Father)     {printf("gpu_leaf_chain_assign_fathers: Father[] null\n");     return 1;}
    if(!g_sorted_idx) {printf("gpu_leaf_chain_assign_fathers: sorted order gone\n"); return 1;}

    const struct LeafChainRecord *rec = g_leaf_chain;
    const int *sidx  = g_sorted_idx;
    const int *stp   = g_slot_map_active ? g_slot_to_particle : NULL;
    const int  n_sorted = (g_sorted_npart >= 0 && g_sorted_npart <= g_npart_cap) ? g_sorted_npart : 0;
    const int  slot_lim = stp ? ((g_slot_cap < n_sorted) ? g_slot_cap : n_sorted) : n_sorted;
    const int  slots = All.TreeParticleSlots;
    int *Father_uvm  = Father;
    int *ctr_dev = topo_counters_dev();
    if(!ctr_dev) {printf("gpu_leaf_chain_assign_fathers: counter alloc failed\n"); return 1;}
    /* Pre-construct fence labels before submitting work so no std::string allocation can throw
     * after a kernel is enqueued. */
    std::string fence_label, rollback_label;
    try {
        fence_label.assign("leaf_chain_fathers");
        rollback_label.assign("leaf_chain_fathers_rollback");
    } catch(...) {
        printf("gpu_leaf_chain_assign_fathers: fence label allocation failed\n");
        return 1;
    }
    Kokkos::DefaultExecutionSpace ex;
    if(topo_counters_zero(ex, TOPO_CTR_LEAF_BAD, 1) != 0) {
        topo_drain_or_abort(ex, rollback_label, "gpu_leaf_chain_assign_fathers");
        printf("gpu_leaf_chain_assign_fathers: counter zero failed\n");
        return 1;
    }
    int *bad = ctr_dev + TOPO_CTR_LEAF_BAD;

    try {
        if(leaf_members_run_flat()) {
            Kokkos::parallel_for("leaf_chain_fathers", Kokkos::RangePolicy<>(ex, 0, nrec), KOKKOS_LAMBDA(int r) {
                const struct LeafChainRecord d = rec[r];
                if(d.count <= 0 || d.count > n_sorted || d.range_first < 0 || d.range_first > n_sorted - d.count) {
                    Kokkos::atomic_fetch_max(bad, 1);
                    return;
                }
                for(int m = 0; m < d.count; m++) {
                    const int s = sidx[d.range_first + m];
                    if(s < 0 || s >= slot_lim) {Kokkos::atomic_fetch_max(bad, 1); continue;}
                    const int p = stp ? stp[s] : s;
                    if(p < 0 || p >= slots) {Kokkos::atomic_fetch_max(bad, 1);}
                    else {Father_uvm[p] = d.parent_abs;}
                }
            });
        } else {
            Kokkos::TeamPolicy<> policy(ex, nrec, Kokkos::AUTO, 1);
            Kokkos::parallel_for("leaf_chain_fathers", policy,
                KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &team) {
                    const struct LeafChainRecord d = rec[team.league_rank()];
                    if(d.count <= 0 || d.count > n_sorted || d.range_first < 0 || d.range_first > n_sorted - d.count) {
                        Kokkos::single(Kokkos::PerTeam(team), [&]() {Kokkos::atomic_fetch_max(bad, 1);});
                        return;
                    }
                    Kokkos::parallel_for(Kokkos::TeamThreadRange(team, d.count), [&](const int m) {
                        const int s = sidx[d.range_first + m];
                        if(s < 0 || s >= slot_lim) {Kokkos::atomic_fetch_max(bad, 1); return;}
                        const int p = stp ? stp[s] : s;
                        if(p < 0 || p >= slots) {Kokkos::atomic_fetch_max(bad, 1);}
                        else {Father_uvm[p] = d.parent_abs;}
                    });
                });
        }
    } catch(...) {
        topo_drain_or_abort(ex, rollback_label, "gpu_leaf_chain_assign_fathers");
        return 1;
    }
    int fault = 0;
    if(topo_counters_get(ex, TOPO_CTR_LEAF_BAD, &fault, 1, fence_label, &rollback_label) != 0) {return 1;}
    if(gizmo_gpu_check_last_error("leaf_chain_fathers", nrec) != 0) {return 1;}

    if(fault) {
        printf("gpu_leaf_chain_assign_fathers: rank %d recorded a leaf member outside the tree's\n"
               "particle slots (0..%d), so the range written for that leaf does not describe\n"
               "particles and the tree is not built.\n", ThisTask, slots - 1);
        fflush(stdout);
        return 1;
    }
    return 0;
#endif
}

/* Link the members of every multi-particle leaf, once each leaf's traversal successor is known.
 *
 * The threading pass treats a leaf as the single particle its slot names, and writes that leaf's
 * successor onto it, exactly as it did before leaves could hold more than one particle.  So the
 * successor is read back off the head here BEFORE any link is written, and only then are the members
 * joined and the successor moved to the last of them.  Doing both in one pass would race: the thread
 * writing the head's link destroys the value the thread handling the tail still has to read.
 *
 * This must run before the tree is exported.  The export routine enumerates a leaf by following
 * these same links, so exporting an unlinked leaf would ship its first particle and silently leave
 * out the rest. */
extern "C" int gpu_leaf_chain_materialize(void)
{
#if TREE_LEAF_BUCKET_SIZE == 1
    return 0;
#else
    if(Numnodestree <= 0) {return 0;}
    if(!g_leaf_chain) {return 0;}
    const int nrec = g_leaf_chain_count;
    if(nrec <= 0) {return 0;}
    if(!g_sorted_idx) {printf("gpu_leaf_chain_materialize: sorted order gone\n"); return 1;}

    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    const int slots = All.TreeParticleSlots;
    if(!soa || !soa->nextnode_aux || soa->nextnode_aux_size < slots) {
        printf("gpu_leaf_chain_materialize: the particle successor array is missing or too small\n");
        return 1;
    }
    struct LeafChainRecord *rec = g_leaf_chain;
    int *aux = soa->nextnode_aux;
    const int *sidx = g_sorted_idx;
    const int *stp  = g_slot_map_active ? g_slot_to_particle : NULL;
    const int  n_sorted = (g_sorted_npart >= 0 && g_sorted_npart <= g_npart_cap) ? g_sorted_npart : 0;
    const int  slot_lim = stp ? ((g_slot_cap < n_sorted) ? g_slot_cap : n_sorted) : n_sorted;

    int *ctr_dev = topo_counters_dev();
    if(!ctr_dev) {printf("gpu_leaf_chain_materialize: counter alloc failed\n"); return 1;}
    /* Pre-construct fence labels before submitting work so no std::string allocation can throw
     * after a kernel is enqueued. */
    std::string fence_label, rollback_label;
    try {
        fence_label.assign("leaf_chain_link");
        rollback_label.assign("leaf_chain_link_rollback");
    } catch(...) {
        printf("gpu_leaf_chain_materialize: fence label allocation failed\n");
        return 1;
    }
    Kokkos::DefaultExecutionSpace ex;
    if(topo_counters_zero(ex, TOPO_CTR_LEAF_BAD, 1) != 0) {
        topo_drain_or_abort(ex, rollback_label, "gpu_leaf_chain_materialize");
        printf("gpu_leaf_chain_materialize: counter zero failed\n");
        return 1;
    }
    int *bad = ctr_dev + TOPO_CTR_LEAF_BAD;

    try {
        /* 1. take each leaf's successor off its head, before anything overwrites it (in-order on ex);
         *    error sentinel is checked after topo_counters_get()'s fence below for the combined batch. */
        Kokkos::parallel_for("leaf_chain_capture", Kokkos::RangePolicy<>(ex, 0, nrec), KOKKOS_LAMBDA(int r) {
            const struct LeafChainRecord d = rec[r];
            if(d.count <= 0 || d.count > n_sorted || d.range_first < 0 || d.range_first > n_sorted - d.count) {
                Kokkos::atomic_fetch_max(bad, 1);
                return;
            }
            const int s = sidx[d.range_first];
            if(s < 0 || s >= slot_lim) {Kokkos::atomic_fetch_max(bad, 1); return;}
            const int p = stp ? stp[s] : s;
            if(p < 0 || p >= slots) {Kokkos::atomic_fetch_max(bad, 1); return;}
            rec[r].successor = aux[p];
        });

        /* 2. join the members, successor onto the last */
        if(leaf_members_run_flat()) {
            Kokkos::parallel_for("leaf_chain_link", Kokkos::RangePolicy<>(ex, 0, nrec), KOKKOS_LAMBDA(int r) {
                const struct LeafChainRecord d = rec[r];
                if(d.count <= 0 || d.count > n_sorted || d.range_first < 0 || d.range_first > n_sorted - d.count) {
                    Kokkos::atomic_fetch_max(bad, 1);
                    return;
                }
                for(int m = 0; m < d.count; m++) {
                    const int s = sidx[d.range_first + m];
                    if(s < 0 || s >= slot_lim) {Kokkos::atomic_fetch_max(bad, 1); continue;}
                    const int p = stp ? stp[s] : s;
                    if(p < 0 || p >= slots) {Kokkos::atomic_fetch_max(bad, 1); continue;}
                    if(m + 1 < d.count) {
                        const int sn = sidx[d.range_first + m + 1];
                        if(sn < 0 || sn >= slot_lim) {Kokkos::atomic_fetch_max(bad, 1); continue;}
                        const int pn = stp ? stp[sn] : sn;
                        if(pn < 0 || pn >= slots) {Kokkos::atomic_fetch_max(bad, 1); continue;}
                        aux[p] = pn;
                    } else {
                        aux[p] = d.successor;
                    }
                }
            });
        } else {
            Kokkos::TeamPolicy<> policy(ex, nrec, Kokkos::AUTO, 1);
            Kokkos::parallel_for("leaf_chain_link", policy,
                KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &team) {
                    const struct LeafChainRecord d = rec[team.league_rank()];
                    if(d.count <= 0 || d.count > n_sorted || d.range_first < 0 || d.range_first > n_sorted - d.count) {
                        Kokkos::single(Kokkos::PerTeam(team), [&]() {Kokkos::atomic_fetch_max(bad, 1);});
                        return;
                    }
                    Kokkos::parallel_for(Kokkos::TeamThreadRange(team, d.count), [&](const int m) {
                        const int s = sidx[d.range_first + m];
                        if(s < 0 || s >= slot_lim) {Kokkos::atomic_fetch_max(bad, 1); return;}
                        const int p = stp ? stp[s] : s;
                        if(p < 0 || p >= slots) {Kokkos::atomic_fetch_max(bad, 1); return;}
                        if(m + 1 < d.count) {
                            const int sn = sidx[d.range_first + m + 1];
                            if(sn < 0 || sn >= slot_lim) {Kokkos::atomic_fetch_max(bad, 1); return;}
                            const int pn = stp ? stp[sn] : sn;
                            if(pn < 0 || pn >= slots) {Kokkos::atomic_fetch_max(bad, 1); return;}
                            aux[p] = pn;
                        } else {
                            aux[p] = d.successor;
                        }
                    });
                });
        }
    } catch(...) {
        topo_drain_or_abort(ex, rollback_label, "gpu_leaf_chain_materialize");
        return 1;
    }
    int fault = 0;
    if(topo_counters_get(ex, TOPO_CTR_LEAF_BAD, &fault, 1, fence_label, &rollback_label) != 0) {return 1;}
    if(gizmo_gpu_check_last_error("leaf_chain_link", nrec) != 0) {return 1;}

    if(fault) {
        printf("gpu_leaf_chain_materialize: rank %d recorded a leaf member outside the tree's particle\n"
               "slots (0..%d); the tree is not built.\n", ThisTask, slots - 1);
        fflush(stdout);
        return 1;
    }

    /* Keep g_leaf_chain alive through let_run_exchange() so the GPU LET packer can pre-aggregate
     * multi-particle leaf buckets directly from g_leaf_chain + g_sorted_idx without walking Nextnode[]
     * chains; released at the end of let_run_exchange() / force_treebuild() via
     * gpu_topology_build_release_leaf_chain() (and on teardown via gpu_topology_build_release()). */
    return 0;
#endif
}

extern "C" const struct LeafChainRecord *gpu_topology_build_leaf_chain(int *count_out, int *sorted_npart_out)
{
#if TREE_LEAF_BUCKET_SIZE > 1
    if(!g_leaf_chain || g_leaf_chain_count <= 0 || g_slot_map_active || !g_sorted_idx) {
        if(count_out) {*count_out = 0;}
        if(sorted_npart_out) {*sorted_npart_out = 0;}
        return NULL;
    }
    if(count_out) {*count_out = g_leaf_chain_count;}
    if(sorted_npart_out) {*sorted_npart_out = g_sorted_npart;}
    return g_leaf_chain;
#else
    if(count_out) {*count_out = 0;}
    if(sorted_npart_out) {*sorted_npart_out = 0;}
    return NULL;
#endif
}

extern "C" void gpu_topology_build_release_leaf_chain(void)
{
#if TREE_LEAF_BUCKET_SIZE > 1
    if(g_leaf_chain) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_leaf_chain);
        g_leaf_chain = NULL;
    }
    g_leaf_chain_cap   = 0;
    g_leaf_chain_count = 0;
#endif
}

extern "C" int gpu_topology_build_had_multi_particle_leaves(void)
{
#if TREE_LEAF_BUCKET_SIZE > 1
    return (g_last_build_leaf_chain_count > 0) ? 1 : 0;
#else
    return 0;
#endif
}

extern "C" void gpu_topology_build_release(void)
{
    if(g_sorted_idx)       {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_sorted_idx);       g_sorted_idx       = NULL;}
    if(g_particle_topleaf) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_particle_topleaf); g_particle_topleaf = NULL;}
    if(g_topleaf_start)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_topleaf_start);    g_topleaf_start    = NULL;}
    if(g_topleaf_count)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_topleaf_count);    g_topleaf_count    = NULL;}
    gizmo_gpu_free_device(g_topleaf_count_dev);  g_topleaf_count_dev  = NULL;
    gizmo_gpu_free_device(g_topleaf_cursor_dev); g_topleaf_cursor_dev = NULL;
    g_topleaf_dev_cap = 0;
    gizmo_gpu_free_device(g_counters_dev);       g_counters_dev       = NULL;
    gizmo_gpu_free_pinned_host(g_counters_host_pin); g_counters_host_pin = NULL;
    if(g_slot_to_particle) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_slot_to_particle); g_slot_to_particle = NULL;}
    if(g_retained_slots)   {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_retained_slots);   g_retained_slots   = NULL;}
#if TREE_LEAF_BUCKET_SIZE > 1
    if(g_leaf_chain)       {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_leaf_chain);       g_leaf_chain       = NULL;}
    g_leaf_chain_count = 0;
    g_last_build_leaf_chain_count = 0;
    g_leaf_chain_cap = 0;
#endif
    g_slot_map_active = 0;
    g_slot_cap = 0;
    g_retained_cap = 0;
    g_retained_n = 0;
    g_prepared_npart = -1;
    g_topleaf_data_full_npart = -1;
    g_npart_cap = 0;
    g_topleaf_cap = 0;
    g_bfs_num_levels = 0;
}


