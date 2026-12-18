/* gpu_topology_finalize.cc
 *
 * Replaces the sibling / father / Father[] outputs of
 * force_update_node_recursive with three GPU passes.  See
 * gpu_topology_finalize.h for the contract.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>

#include <Kokkos_Core.hpp>
#if defined(KOKKOS_ENABLE_HIP)
#include <hip/hip_runtime.h>   /* hipMemPrefetchAsync, for the release path below */
#endif
#include <exception>
#include <new>
#include <string>
#include <type_traits>

#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"   /* gizmo_gpu_default_space_is_host */
#include "gpu_gravity_tree.h"
#include "let_data.h"
#include "../mesh/mode_b_local_walker.h"
#include "../system/gpu_particles_arena.h"

/* Two of the passes that finish a tree build write only the canonical node arrays and do no
 * arithmetic at all -- one clears a handful of ephemeral fields on every node, the other fills the
 * particle-level Father[] array with -1.  They are memsets with a stride.  Running them on the
 * accelerator is the wrong side of the machine for that: measured on Frontier at 64 ranks against
 * the identical Kokkos code on the OpenMP backend, the node reset costs 974 microseconds per call
 * on the device and 84 on the host, and the Father fill 1263 against 157.  Both numbers are set by
 * how much memory the pass walks, not by how much it computes -- the moment kernel, which does the
 * real arithmetic over the same arrays, costs about the same 950 microseconds on the device while
 * doing eight times the work of the reset.
 *
 * So they run on the host.  Doing that removed 12.09 seconds of wall from a 15-minute run and took
 * the tree build from 1.45 to 1.32 times the cost of the same run with no GPU at all, with the work
 * matched exactly and every other phase unmoved.  Nearly a third of that saving was not the passes
 * themselves but the collective that follows them: it had been absorbing the imbalance they left
 * behind, and it fell with them.
 *
 * ⚠ MEASURED ON AMD ONLY.  On a CPU-only build this is what already happened -- the host execution
 * space IS the default one -- so nothing changes there.  On NVIDIA it has never been run.  The
 * argument for it is not AMD-specific (a memset has no use for an accelerator), but the arrays are
 * managed memory, and on hardware where the host and device caches are coherent the balance between
 * "run it where the data is" and "run it where the parallelism is" may land differently.  If you are
 * tuning on NVIDIA, this is a fair thing to measure and change; it is not a setting anyone has
 * proven right there.
 *
 * Fence the handoff only when the reset policy runs on the host and the other
 * passes use a device. Device passes on the same stream are ordered, and each
 * finalize entry point still fences before returning to host callers.
 *
 * GPU_TREE_PASSES_ON_DEVICE=1 (a machine choice, set in a SYSTYPE block) runs both on the default
 * execution space instead: where the node pages live on the device (GPU_TREE_NODE_ARRAYS_PLACEMENT=2), a
 * host pass between two device passes moves every page of the arrays across and back,
 * which costs more than the pass. */
#if defined(GPU_TREE_PASSES_ON_DEVICE) && GPU_TREE_PASSES_ON_DEVICE
using GxTreeResetRange = Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>;
#else
using GxTreeResetRange = Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>;
#endif
static constexpr bool topo_reset_needs_handoff()
{
    return !gizmo_gpu_default_space_is_host() &&
           !std::is_same_v<GxTreeResetRange::execution_space, Kokkos::DefaultExecutionSpace>;
}

#include "gpu_topology_finalize.h"
#include "forcetree.h"

/* Pre-allocated labels for Kokkos launches/fences in tree finalization so host OOM
 * cannot throw while constructing a temporary std::string and unwind past forcetree.cc's
 * collective stop poll. */
static const std::string g_lbl_topo_father_init_nodes("topo_father_init_nodes");
static const std::string g_lbl_topo_father_init_parts("topo_father_init_parts");
static const std::string g_lbl_topo_father_main("topo_father_main");
static const std::string g_lbl_topo_sibling_walk("topo_sibling_walk");
static const std::string g_lbl_topo_writeback_d_to_aos("topo_writeback_d_to_aos");
static const std::string g_lbl_node_reset_ephemeral("node_reset_ephemeral");
static const std::string g_lbl_topo_finalize_fence("topo_finalize_fence");
static const std::string g_lbl_topo_finalize_recover("topo_finalize_recover");

static int topo_finalize_handle_exception(const char *stage, const char *detail)
{
    try {
        Kokkos::fence(g_lbl_topo_finalize_recover);
    } catch(...) {
        gizmo_fatal_hard_exit_reviewed(90000074, "gpu_topology_finalize: recovery fence failed",
                                       __FILE__, __LINE__, __FUNCTION__);
    }
    fprintf(stderr, "[gpu_topology_finalize] %s exception on rank %d: %s\n",
            stage ? stage : "unknown", ThisTask, detail ? detail : "unknown");
    fflush(stderr);
    return 1;
}


extern "C" int gpu_topology_finalize_father(int n)
{
    if(n <= 0) {return 0;}

    int tree_base = All.TreeNodeIndexBase;
    int tree_slots = All.TreeParticleSlots;

    int min_nodes = MaxNodes + 1;
    gpu_gravity_tree_acquire(min_nodes, Nodes_base, Extnodes_base);
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa) {printf("gpu_topology_finalize_father: SoA null\n"); return 1;}
    if(!soa->suns_backup) {printf("gpu_topology_finalize_father: suns_backup null\n"); return 1;}
    if(!soa->father)      {printf("gpu_topology_finalize_father: father null\n");      return 1;}
    if(!soa->bitflags)    {printf("gpu_topology_finalize_father: bitflags null\n");    return 1;}
    if(!Father)           {printf("gpu_topology_finalize_father: Father[] null\n");    return 1;}

    int          *suns_backup = soa->suns_backup;
    int          *father_soa  = soa->father;
    unsigned int *bitflags_soa = soa->bitflags;
    int          *Father_uvm  = Father;          /* UVM-resident on GPU build */

    /* Init pass: father[k] = -1 for all internal-node slots; Father[i] = -1
     * for all particle slots.  Root (k=0) keeps -1 since it has no parent;
     * unused internal-node slots beyond actual topology also stay -1.  This
     * matches the FUNR contract that any node not visited via DFS keeps
     * its prior (effectively undefined) value — using -1 is strictly safer
     * than uninitialized memory.
     *
     * ALSO clear soa->bitflags[k] = 0 for k in [0, n).  Reason: Nodes_base[]
     * and the SoA bitflags array come from fresh or reused node storage,
     * gpu_topology_writeback_to_aos writes only len and center, and FUNR
     * (which previously reset Nodes[no].u.d.bitflags = multiple_flag) is
     * retired on the GPU path.  Clearing bitflags here ensures
     * moment_refresh's acquire-then-mask sees clean state.  Without that
     * reset, garbage TOPLEVEL/INTERNAL_TOPLEVEL bits bleed into
     * inside-topleaf nodes via moment_refresh's mask ((u.d.bitflags &
     * (TOPLEVEL|DEPENDS|INTERNAL_TOPLEVEL))) and break force_treeupdate_pseudos.
     * force_flag_localnodes runs later and ORs the correct flags onto the
     * right nodes from this clean baseline. */
    int MaxNodes_ = MaxNodes;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        Kokkos::parallel_for(g_lbl_topo_father_init_nodes, n, KOKKOS_LAMBDA(int k) {
            father_soa[k]   = -1;
            bitflags_soa[k] = 0u;
        });
        if(topo_reset_needs_handoff()) {Kokkos::fence(g_lbl_topo_finalize_fence);}
        Kokkos::parallel_for(g_lbl_topo_father_init_parts, GxTreeResetRange(0, tree_slots), KOKKOS_LAMBDA(int i) {
            Father_uvm[i] = -1;
        });
        if(topo_reset_needs_handoff()) {
            Kokkos::fence(g_lbl_topo_finalize_fence);   /* the device passes below must see these writes */
            if(gizmo_gpu_check_last_error("topo_father_init", n) != 0) {return 1;}
        }

        /* Main pass: one thread per internal node.  For each occupied child slot,
         * write that child's father back to this node (absolute index = tree_base + k).
         * Internal child  -> father_soa[child - tree_base] = parent_abs.
         * Particle child  -> Father_uvm[child]           = parent_abs.
         * Pseudo-particle children (>= tree_base + MaxNodes) carry no per-particle
         * Father[] entry; Father[] is written only for real particle slots (no < tree_slots). */
        Kokkos::parallel_for(g_lbl_topo_father_main, n, KOKKOS_LAMBDA(int k) {
            int parent_abs = tree_base + k;
            long base = (long)k * 8;
            for(int s = 0; s < 8; s++) {
                int c = suns_backup[base + s];
                if(c < 0) {continue;}
                if(c < tree_slots) {
                    /* particle: the head of its leaf.  Any further members of a multi-particle leaf are
                     * given the same father by gpu_leaf_chain_assign_fathers, which divides each leaf
                     * across threads rather than walking it here in one. */
                    Father_uvm[c] = parent_abs;
                } else if(c >= tree_base && c < tree_base + MaxNodes_) {
                    /* internal node */
                    father_soa[c - tree_base] = parent_abs;
                }
                /* else: pseudo-particle — no Father[] entry */
            }
        });
        Kokkos::fence(g_lbl_topo_finalize_fence);
    } catch(const std::exception &e) {
        return topo_finalize_handle_exception("gpu_topology_finalize_father", e.what());
    } catch(...) {
        return topo_finalize_handle_exception("gpu_topology_finalize_father", "unknown");
    }
    if(gizmo_gpu_check_last_error("topo_father_main", n) != 0) {return 1;}


    return 0;
}

extern "C" int gpu_topology_finalize_sibling(int n)
{
    if(n <= 0) {return 0;}

    int tree_base = All.TreeNodeIndexBase;

    int min_nodes = MaxNodes + 1;
    gpu_gravity_tree_acquire(min_nodes, Nodes_base, Extnodes_base);
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa) {printf("gpu_topology_finalize_sibling: SoA null\n"); return 1;}
    if(!soa->suns_backup) {printf("gpu_topology_finalize_sibling: suns_backup null\n"); return 1;}
    if(!soa->father)      {printf("gpu_topology_finalize_sibling: father null\n");      return 1;}
    if(!soa->sibling)     {printf("gpu_topology_finalize_sibling: sibling null\n");     return 1;}

    int *suns_backup = soa->suns_backup;
    int *father_soa  = soa->father;
    int *sibling_soa = soa->sibling;

    /* One thread per internal node k (absolute id = tree_base + k).
     * Walk up via father chain until we find a parent slot whose later
     * positions contain an occupied entry — that's the sibling.  Reaching
     * a parent_abs < tree_base (i.e. -1 for root) means no sibling -> -1.
     *
     * Cost is O(depth * 8) per thread.  For Phil's clustered FIRE/STARFORGE
     * runs depth maxes around 30-50; per-thread work is bounded and uniform
     * enough for good GPU occupancy.  All reads are from suns_backup and
     * father_soa, both SharedSpace UVM. */
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        Kokkos::parallel_for(g_lbl_topo_sibling_walk, n, KOKKOS_LAMBDA(int k) {
            int cur_abs = tree_base + k;
            int found = -1;
            for(int safety = 0; safety < 64; safety++) {
                int parent_abs = father_soa[cur_abs - tree_base];
                if(parent_abs < tree_base) {
                    /* Reached root or hit an unset father (defensive). */
                    break;
                }
                long pb = (long)(parent_abs - tree_base) * 8;
                /* Locate cur_abs in parent's suns. */
                int slot = -1;
                for(int s = 0; s < 8; s++) {
                    if(suns_backup[pb + s] == cur_abs) {slot = s; break;}
                }
                if(slot < 0) {
                    /* Topology corruption — bail. */
                    break;
                }
                /* Scan for next occupied slot. */
                for(int j = slot + 1; j < 8; j++) {
                    int v = suns_backup[pb + j];
                    if(v >= 0) {found = v; break;}
                }
                if(found >= 0) {break;}
                /* Ascend. */
                cur_abs = parent_abs;
            }
            sibling_soa[k] = found;
        });
        Kokkos::fence(g_lbl_topo_finalize_fence);
    } catch(const std::exception &e) {
        return topo_finalize_handle_exception("gpu_topology_finalize_sibling", e.what());
    } catch(...) {
        return topo_finalize_handle_exception("gpu_topology_finalize_sibling", "unknown");
    }
    if(gizmo_gpu_check_last_error("topo_sibling_walk", n) != 0) {return 1;}

    return 0;
}

extern "C" int gpu_topology_writeback_d_to_aos(int n)
{
    if(n <= 0) {return 0;}

    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa)             {printf("gpu_topology_writeback_d_to_aos: SoA null\n");     return 1;}
    if(!soa->sibling)    {printf("gpu_topology_writeback_d_to_aos: sibling null\n"); return 1;}
    if(!soa->father)     {printf("gpu_topology_writeback_d_to_aos: father null\n");  return 1;}

    int          *sibling_soa = soa->sibling;
    int          *father_soa  = soa->father;
    struct NODE  *Nodes_uvm   = Nodes_base;   /* UVM on the Kokkos path */

    /* GPU kernel writeback (was host OMP loop).  With Nodes_base
     * UVM-resident, the same parallel writes happen device-side without an
     * extra page-touch on host.  Independent stores per node slot — no
     * synchronization needed.  The legacy CPU tree-walks (gravtree.cc) read
     * Nodes[].u.d.sibling/.father; they pull pages back to host on first
     * post-build touch. */
    try {
        Kokkos::parallel_for(g_lbl_topo_writeback_d_to_aos, n, KOKKOS_LAMBDA(int k) {
            Nodes_uvm[k].u.d.sibling = sibling_soa[k];
            Nodes_uvm[k].u.d.father  = father_soa[k];
        });
        Kokkos::fence(g_lbl_topo_finalize_fence);
    } catch(const std::exception &e) {
        return topo_finalize_handle_exception("gpu_topology_writeback_d_to_aos", e.what());
    } catch(...) {
        return topo_finalize_handle_exception("gpu_topology_writeback_d_to_aos", "unknown");
    }
    if(gizmo_gpu_check_last_error("topo_writeback_d_to_aos", n) != 0) {return 1;}
    return 0;
}

extern "C" int gpu_node_reset_ephemeral(int n)
{
    if(n <= 0) {return 0;}

    /* Host-side scalar capture from `All.*` in a GPU TU MUST use the
     * canonical out-of-line accessor, not bare All.* (which resolves to
     * All_dev here and can be stale). Capture once to locals so the
     * Kokkos lambda [=] captures the correct host values. */
    const struct global_data_all_processes *host_all = gizmo_host_all_ptr();
    integertime ti_current = host_all->Ti_Current;
    int         glob_flag  = GlobFlag;

    struct NODE    *Nodes_uvm    = Nodes_base;     /* UVM */
    struct extNODE *Extnodes_uvm = Extnodes_base;

    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        if(topo_reset_needs_handoff()) {Kokkos::fence(g_lbl_topo_finalize_fence);}
        Kokkos::parallel_for(g_lbl_node_reset_ephemeral, GxTreeResetRange(0, n), KOKKOS_LAMBDA(int k) {
            /* k is the SoA index; absolute Nodes[] index is All.TreeNodeIndexBase + k.
             * Nodes_base/Extnodes_base are the unshifted arrays (Nodes ==
             * Nodes_base - All.TreeNodeIndexBase), so we index directly with k. */
            Nodes_uvm[k].Ti_current        = ti_current;
            Extnodes_uvm[k].dp             = {};
            Extnodes_uvm[k].Ti_lastkicked  = ti_current;
            Extnodes_uvm[k].Flag           = glob_flag;
#ifdef RT_SEPARATELY_TRACK_LUMPOS
            Extnodes_uvm[k].rt_source_lum_dp = {};
#endif
#ifdef DM_SCALARFIELD_SCREENING
            Extnodes_uvm[k].dp_dm          = {};
#endif
#ifdef SINK_NODE_MOTION_TRACKED
            /* the UVM arena is not zeroed at allocation, so without this the first fold divides
               garbage into sink_vel and from there into the sink timestep criteria */
            Extnodes_uvm[k].sink_dp        = {};
#endif
        });
        Kokkos::fence(g_lbl_topo_finalize_fence);
    } catch(const std::exception &e) {
        return topo_finalize_handle_exception("gpu_node_reset_ephemeral", e.what());
    } catch(...) {
        return topo_finalize_handle_exception("gpu_node_reset_ephemeral", "unknown");
    }
    if(gizmo_gpu_check_last_error("node_reset_ephemeral", n) != 0) {return 1;}
    return 0;
}

static int *g_gpu_father_live_ptr = NULL;

#ifndef GPU_TREE_STORAGE_PLACEMENT
#define GPU_TREE_STORAGE_PLACEMENT 0
#endif

extern "C" int *gpu_father_alloc(int tree_particle_slots)
{
    size_t bytes = (size_t)tree_particle_slots * sizeof(int);
    if(bytes == 0) {return NULL;}
    /* NULL on exhaustion, so the caller's controlled-stop path (force_treeallocate)
       fires instead of a hard terminate. */
    int *p = (int *) gizmo_gpu_alloc_shared(bytes, "tree_father");
    if(p) {
        g_gpu_father_live_ptr = p;
        gizmo_gpu_place_shared(p, bytes, GPU_TREE_STORAGE_PLACEMENT, "tree_father");
    }
    return p;
}

extern "C" void gpu_father_free(int *p)
{
    if(p) {
        if(p == g_gpu_father_live_ptr) {g_gpu_father_live_ptr = NULL;}
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(p);
    }
}

extern "C" int gpu_father_is_shared_ptr(const int *p)
{
    return (p != NULL && p == g_gpu_father_live_ptr) ? 1 : 0;
}

/* Generic SharedSpace alloc/free for Nodes_base, Extnodes_base,
 * Nextnode (and any future tree-storage array that needs to be GPU-addressable).
 * Pattern matches gpu_father_alloc/free; struct sizes are computed at call site
 * in forcetree.cc which has the NODE/extNODE definitions in scope. */
/* Releasing one of these SharedSpace blocks costs far more than allocating it did:
 * on a GPU build the block is managed memory whose pages are spread across host and
 * device when the tree is torn down, and the unmap has to reconcile that.  Measured on
 * one FIRE zoom, releasing the node arrays and the mirror ran at 0.149 GB/s against
 * 2.26 GB/s to copy the same bytes, and cost about half of every tree build.  Migrating
 * a block back to the host in one bulk call immediately before releasing it removes
 * that: the migration runs at ~7 GB/s and the release then costs essentially nothing.
 *
 * Touching the pages by hand does NOT work -- a strided host read changes nothing and a
 * strided host write costs more than it saves.  It is the single bulk migration that
 * matters, which is why this is one call and not a loop.
 *
 * The block's length is recorded when it is allocated rather than passed in at the
 * release: every release site would otherwise have to repeat the size, and a length
 * that is too long would read past the allocation.  A block this table has no room for
 * is simply not recorded, and is then released the way it always was.
 */
#define GIZMO_SHARED_TRACKED_SLOTS 256
static struct {void *ptr; size_t bytes;} shared_tracked[GIZMO_SHARED_TRACKED_SLOTS];
static int shared_tracked_count = 0;

static void shared_tracked_record(void *ptr, size_t bytes)
{
    if(!ptr) {return;}
    /* An address already present is updated rather than added again, so a block that
     * ever escaped through some other release path cannot leave an entry behind that a
     * later allocation at the same address would inherit. */
    for(int i = 0; i < shared_tracked_count; i++) {
        if(shared_tracked[i].ptr == ptr) {shared_tracked[i].bytes = bytes; return;}
    }
    if(shared_tracked_count >= GIZMO_SHARED_TRACKED_SLOTS) {return;}   /* untracked, still correct */
    shared_tracked[shared_tracked_count].ptr = ptr;
    shared_tracked[shared_tracked_count].bytes = bytes;
    shared_tracked_count++;
}

static size_t shared_tracked_take(void *ptr)
{
    for(int i = 0; i < shared_tracked_count; i++) {
        if(shared_tracked[i].ptr == ptr) {
            size_t bytes = shared_tracked[i].bytes;
            shared_tracked[i] = shared_tracked[--shared_tracked_count];
            return bytes;
        }
    }
    return 0;
}

#if defined(KOKKOS_ENABLE_HIP)
/* Whether [ptr, ptr + bytes) lies inside one recorded block, so a migration can never reach
 * past the allocation it was asked about.  The entry is left in place.  Compared as integer
 * addresses: ordering pointers into unrelated allocations is not defined. */
static int shared_tracked_covers(const void *ptr, size_t bytes)
{
    const uintptr_t p = (uintptr_t) ptr;
    for(int i = 0; i < shared_tracked_count; i++) {
        const uintptr_t b = (uintptr_t) shared_tracked[i].ptr;
        const size_t block = shared_tracked[i].bytes;
        if(p >= b && p - b < block && bytes <= block - (p - b)) {return 1;}
    }
    return 0;
}

/* The one driver call that moves part of a shared-space block, in either direction.  It returns
 * the driver's answer with the error already cleared: a refusal only costs speed, and a sticky
 * error left set would be handed to the next routine that checks, which would stop the run and
 * name a kernel that did nothing wrong.  An error that has broken the device is not hidden by
 * this -- it stays with the device and the next kernel's own check reports it. */
static hipError_t shared_prefetch_async(void *ptr, size_t bytes, int destination, hipStream_t stream)
{
    const hipError_t rc = hipMemPrefetchAsync(ptr, bytes, destination, stream);
    if(rc != hipSuccess) {(void) hipGetLastError();}
    return rc;
}

static void shared_prefetch_sync(hipStream_t stream, const char *what)
{
    const hipError_t rc = hipStreamSynchronize(stream);
    if(rc != hipSuccess && !gizmo_gpu_check_last_error(what, 0)) {
        char reason[512];
        snprintf(reason, sizeof(reason), "%s: %s", what, hipGetErrorString(rc));
        gizmo_request_controlled_stop(90009001, reason, __FILE__, __LINE__, __func__);
    }
}
#endif

/*! Put a shared-space block into the state its release is cheapest from.  Call
 *  immediately before releasing it; safe on any pointer, and does nothing for a block
 *  whose length was never recorded.  Whether there is anything to do is a property of
 *  the backend: where shared space is ordinary host memory there is no migration and
 *  the release was never expensive. */
extern "C" int gizmo_gpu_prepare_shared_for_free_async(void *ptr)
{
    if(!ptr) {return 0;}
    size_t bytes = shared_tracked_take(ptr);
    if(bytes == 0) {return 0;}
#if defined(KOKKOS_ENABLE_HIP)
    if(shared_prefetch_async(ptr, bytes, hipCpuDeviceId, Kokkos::DefaultExecutionSpace().hip_stream()) != hipSuccess)
    {
        /* Failing to migrate only costs speed: the block is released either way and the
         * answer does not change. */
#ifdef OUTPUT_ADDITIONAL_RUNINFO
        /* Once per run: the release still happens and the answer is unaffected, but the
         * run is paying the slow release this exists to avoid, and nothing else would
         * say so. */
        static int reported = 0;
        if(!reported && ThisTask == 0)
        {
            reported = 1;
            printf("Note: could not migrate a tree block to host memory before releasing it; "
                   "tree builds will be slower than they need to be.\n");
            fflush(stdout);
        }
#endif
    }
    return 1;
#else
    return 0;
#endif
}

extern "C" void gizmo_gpu_prepare_shared_for_free_sync(void)
{
#if defined(KOKKOS_ENABLE_HIP)
    /* Wait for the whole batch, including earlier work on the Kokkos stream when a migration was refused. */
    shared_prefetch_sync(Kokkos::DefaultExecutionSpace().hip_stream(),
                         "earlier asynchronous device work (reported while releasing a tree block)");
#endif
}

extern "C" void gizmo_gpu_prepare_shared_for_free(void *ptr)
{
    if(gizmo_gpu_prepare_shared_for_free_async(ptr)) {gizmo_gpu_prepare_shared_for_free_sync();}
}

extern "C" int gizmo_gpu_register_let_pool_cleanup(void (*release)())
{
    static bool registered = false;
    if(!registered) {
        try {Kokkos::push_finalize_hook(release);}
        catch(const std::bad_alloc &) {return 0;}
        registered = true;
    }
    return 1;
}

/*! Move `n` ranges of shared-space blocks to the device in one bulk migration each, and wait for
 *  them, before a kernel that reads and writes all of them.  A managed page the host touched last
 *  stays on the host until the device faults it across, one page at a time: measured on Frontier, a
 *  device sweep of every tree node after a tree build cost 6.6-12.6 s that way, against 0.8 s to
 *  migrate the same pages in bulk and 0.2 s for the sweep after it.  Pages already on the device
 *  are left where they are.  Each range must lie inside one block whose length was recorded at
 *  allocation; any other range is not moved.  Moving costs only time, so a range that cannot be
 *  moved is said once and the caller carries on.
 *  On HIP only: the stall was measured there, and on a GPU whose host access does not migrate
 *  pages there is no measurement to say a prefetch would help rather than cost. */
extern "C" void gizmo_gpu_prefetch_shared_to_device(int n, void *const *ptrs, const size_t *bytes, const char *what)
{
#if defined(KOKKOS_ENABLE_HIP)
    int dev = 0;
    const hipStream_t stream = Kokkos::DefaultExecutionSpace().hip_stream();
    hipError_t refusal = hipGetDevice(&dev);
    int attempted = 0, outside_record = 0;
    if(refusal != hipSuccess) {(void) hipGetLastError();}
    else {
        for(int i = 0; i < n; i++) {
            if(!ptrs[i] || bytes[i] == 0) {continue;}
            if(!shared_tracked_covers(ptrs[i], bytes[i])) {outside_record = 1; continue;}
            const hipError_t rc = shared_prefetch_async(ptrs[i], bytes[i], dev, stream);
            attempted = 1;
            if(rc != hipSuccess) {refusal = rc;}
        }
    }
    if(refusal != hipSuccess || outside_record) {
        static int reported = 0;
        if(!reported && ThisTask == 0) {
            reported = 1;
            printf("Note: could not move part of the %s to the device before the kernel that reads it (%s); "
                   "the answer is unchanged but slower than it needs to be (reported once).\n", what ? what : "shared memory",
                   (refusal != hipSuccess) ? hipGetErrorString(refusal) : "a range lies outside every recorded allocation");
            fflush(stdout);
        }
    }
    /* Waits for the migration, and after any call at all -- a refused one included, whose error was
       cleared -- reports an earlier asynchronous device error through the check every kernel launch
       uses, rather than leaving it to surface later against an innocent kernel. */
    if(attempted) {shared_prefetch_sync(stream, "earlier asynchronous device work (reported while moving shared memory to the device)");}
#else
    (void) n; (void) ptrs; (void) bytes; (void) what;
#endif
}

extern "C" void *gpu_tree_alloc_bytes(size_t bytes, const char *label)
{
    if(bytes == 0) {return NULL;}
    /* NULL on exhaustion, so the caller's controlled-stop path fires instead of a
       hard terminate. The label names the buffer in the allocation stream.
       Nextnode is read by every device gravity walk alongside the SoA mirror, so it
       takes GPU_TREE_STORAGE_PLACEMENT (0 = no hint by default, 2 = device-preferred on
       Horizon_GPU), matching the contract documented at gpu_tree_alloc_host_built_bytes(). */
    void *ptr = gizmo_gpu_alloc_shared(bytes, label ? label : "tree_alloc");
    shared_tracked_record(ptr, bytes);
    if(ptr && label && strcmp(label, "tree_nextnode") == 0) {
        gizmo_gpu_place_shared(ptr, bytes, GPU_TREE_STORAGE_PLACEMENT, "tree_nextnode");
    }
    return ptr;
}

/* The tree's node arrays (Nodes, Extnodes and the imported-leaf sidecars), which the tree build, the import install, the drift and
   moment passes and the host walks all write or read: GPU_TREE_NODE_ARRAYS_PLACEMENT says where their pages prefer to live on a GPU
   with managed memory -- 0 no hint, 1 host (device mapped in), 2 device (host mapped in); a machine choice, set in a SYSTYPE block.
   The arrays the device walk reads (Nextnode and the tree's device mirror) are allocated elsewhere (GPU_TREE_STORAGE_PLACEMENT). */
#ifndef GPU_TREE_NODE_ARRAYS_PLACEMENT
#define GPU_TREE_NODE_ARRAYS_PLACEMENT 0
#endif
extern "C" void *gpu_tree_alloc_host_built_bytes(size_t bytes, const char *label)
{
    void *ptr = gpu_tree_alloc_bytes(bytes, label);
    if(ptr) {gizmo_gpu_place_shared(ptr, bytes, GPU_TREE_NODE_ARRAYS_PLACEMENT, label ? label : "tree node arrays");}
    return ptr;
}

extern "C" void gpu_tree_free_bytes(void *p)
{
    if(p) {gizmo_gpu_prepare_shared_for_free(p); Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(p);}
}

extern "C" void gpu_tree_free_bytes_batch(void *const *ptrs, int count)
{
    if(!ptrs || count <= 0) {return;}
    int any_prefetched = 0;
    for(int k = 0; k < count; k++) {
        if(ptrs[k]) {any_prefetched |= gizmo_gpu_prepare_shared_for_free_async(ptrs[k]);}
    }
    if(any_prefetched) {gizmo_gpu_prepare_shared_for_free_sync();}
    for(int k = 0; k < count; k++) {
        if(ptrs[k]) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(ptrs[k]);}
    }
}

extern "C" int gpu_tree_node_arrays_on_device(void)
{
#if defined(GPU_TREE_NODE_ARRAYS_PLACEMENT) && (GPU_TREE_NODE_ARRAYS_PLACEMENT == 2)
    return gizmo_gpu_default_space_is_host() ? 0 : 1;
#else
    return 0;
#endif
}

extern "C" int gpu_tree_storage_on_device(void)
{
#if defined(GPU_TREE_STORAGE_PLACEMENT) && (GPU_TREE_STORAGE_PLACEMENT == 2)
    return gizmo_gpu_default_space_is_host() ? 0 : 1;
#else
    return 0;
#endif
}

extern "C" void gpu_tree_fill_int(int *ptr, size_t count, int value)
{
    if(!ptr || count == 0) {return;}
    Kokkos::parallel_for("gpu_tree_fill_int", Kokkos::RangePolicy<Kokkos::IndexType<size_t>>(0, count),
                         KOKKOS_LAMBDA(const size_t i) { ptr[i] = value; });
    Kokkos::fence();
    gizmo_gpu_check_last_error("gpu_tree_fill_int", (int) (count > (size_t) INT_MAX ? INT_MAX : count));
}

extern "C" void gpu_tree_copy_to_host_bytes(void *dst_host, const void *src_shared, size_t bytes)
{
    if(!dst_host || !src_shared || bytes == 0) {return;}
    if(gizmo_gpu_default_space_is_host()) {
        memcpy(dst_host, src_shared, bytes);
        return;
    }
    Kokkos::View<char *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
        dst_v((char *) dst_host, bytes);
    Kokkos::View<const char *, GIZMO_KOKKOS_SHARED_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
        src_v((const char *) src_shared, bytes);
    Kokkos::deep_copy(dst_v, src_v);
}

extern "C" void gpu_tree_copy_device_bytes(void *dst_shared, const void *src_shared, size_t bytes)
{
    if(!dst_shared || !src_shared || bytes == 0) {return;}
    if(gizmo_gpu_default_space_is_host())
    {
        memcpy(dst_shared, src_shared, bytes);
        return;
    }
    const uintptr_t align_mask = ((uintptr_t) dst_shared | (uintptr_t) src_shared) & (uintptr_t) 7u;
    unsigned char *d_b = (unsigned char *) dst_shared;
    const unsigned char *s_b = (const unsigned char *) src_shared;
    if(align_mask == 0u && bytes >= 8u)
    {
        const size_t nwords = bytes / 8u;
        /* Copy via unsigned char* + memcpy into a 64-bit temporary: strict-aliasing compliant
         * for arbitrary object representations (NODE/extNODE) while lowering to 64-bit HBM loads/stores. */
        Kokkos::parallel_for("gpu_tree_copy_u64", Kokkos::RangePolicy<Kokkos::IndexType<size_t>>(0, nwords),
                             KOKKOS_LAMBDA(const size_t i) {
                                 uint64_t tmp;
                                 const size_t off = i * (size_t) 8u;
                                 memcpy(&tmp, s_b + off, sizeof(tmp));
                                 memcpy(d_b + off, &tmp, sizeof(tmp));
                             });
        const size_t tail_off = nwords * 8u;
        if(tail_off < bytes)
        {
            const size_t ntail = bytes - tail_off;
            Kokkos::parallel_for("gpu_tree_copy_tail", Kokkos::RangePolicy<Kokkos::IndexType<size_t>>(0, ntail),
                                 KOKKOS_LAMBDA(const size_t i) { d_b[tail_off + i] = s_b[tail_off + i]; });
        }
    }
    else
    {
        Kokkos::parallel_for("gpu_tree_copy_u8", Kokkos::RangePolicy<Kokkos::IndexType<size_t>>(0, bytes),
                             KOKKOS_LAMBDA(const size_t i) { d_b[i] = s_b[i]; });
    }
    Kokkos::fence();
    gizmo_gpu_check_last_error("gpu_tree_copy_device_bytes", (int) (bytes > (size_t) INT_MAX ? INT_MAX : bytes));
}

/* Grow-only pinned host-DRAM backing for ModeBHostTreeView.
 * Uses GIZMO_KOKKOS_PINNED_HOST_SPACE (Kokkos::SharedHostPinnedSpace) rather than
 * SharedSpace + host-preferred cudaMemAdvise: guarantees true host-DRAM residency with
 * direct GPU streaming writes, and never pollutes neighboring SharedSpace suballocations
 * (where host-preferred cudaMemAdvise breaks .gpu-scope atomics on sm_100).
 * Freed via gpu_mode_b_host_tree_free() from mode_b_host_tree_free() and gizmo_kokkos_finalize(). */
static ModeBHostNode *s_mbht_nodes    = NULL;
static int           *s_mbht_nextnode = NULL;
static int           *s_mbht_father   = NULL;
static size_t         s_mbht_nodes_cap = 0;
static size_t         s_mbht_next_cap  = 0;
static size_t         s_mbht_fath_cap  = 0;

static void *mbht_alloc_pinned(size_t bytes, const char *label)
{
    if(bytes == 0) {return NULL;}
    try {
        return label ? Kokkos::kokkos_malloc<GIZMO_KOKKOS_PINNED_HOST_SPACE>(label, bytes)
                     : Kokkos::kokkos_malloc<GIZMO_KOKKOS_PINNED_HOST_SPACE>(bytes);
    } catch(const std::exception &) {
        return NULL;
    } catch(...) {
        return NULL;
    }
}

static void mbht_free_pinned(void *ptr)
{
    if(ptr) {Kokkos::kokkos_free<GIZMO_KOKKOS_PINNED_HOST_SPACE>(ptr);}
}

extern "C" void gpu_mode_b_host_tree_free(void)
{
    if(!s_mbht_nodes && !s_mbht_nextnode && !s_mbht_father) {return;}
    Kokkos::fence();
    if(s_mbht_nodes)    {mbht_free_pinned(s_mbht_nodes);    s_mbht_nodes    = NULL; s_mbht_nodes_cap = 0;}
    if(s_mbht_nextnode) {mbht_free_pinned(s_mbht_nextnode); s_mbht_nextnode = NULL; s_mbht_next_cap  = 0;}
    if(s_mbht_father)   {mbht_free_pinned(s_mbht_father);   s_mbht_father   = NULL; s_mbht_fath_cap  = 0;}
}

static KOKKOS_INLINE_FUNCTION void gpu_mode_b_pack_one_node(struct ModeBHostNode &dst,
                                                            const struct NODE &nd,
                                                            const struct extNODE &ex)
{
    dst.center[0]  = (double) nd.center[0];
    dst.center[1]  = (double) nd.center[1];
    dst.center[2]  = (double) nd.center[2];
    dst.len        = (double) nd.len;
    dst.vmax       = (double) ex.vmax;
    dst.ti_current = (long long) nd.Ti_current;
    dst.nextnode   = nd.u.d.nextnode;
    dst.sibling    = nd.u.d.sibling;
    dst.bitflags   = nd.u.d.bitflags;
    dst.father     = nd.u.d.father;
    dst.divVmax    = (double) ex.divVmax;
    for(int t = 0; t < 6; t++) {dst.hmax_per_type[t] = (double) ex.hmax_per_type[t];}
    dst.hmax       = (double) ex.hmax;
}

extern "C" int gpu_mode_b_host_tree_pack(struct ModeBHostNode **nodes_out, int **nextnode_out, int **father_out,
                                         int num_nodes, int tree_slots, int ntopleaves, int n_part_copy)
{
    if constexpr (!Kokkos::SpaceAccessibility<Kokkos::DefaultExecutionSpace, GIZMO_KOKKOS_PINNED_HOST_SPACE>::accessible) {
        return -1;
    }
    if(!nodes_out || !nextnode_out || !father_out) {return -1;}
    if(!gpu_tree_node_arrays_on_device() && !gpu_tree_storage_on_device()) {return -1;}
    if(!Nodes_base || !Extnodes_base || !Nextnode || !Father || num_nodes <= 0 || tree_slots <= 0 || ntopleaves < 0) {return -1;}

    const size_t need_nodes = (size_t) num_nodes;
    const size_t need_next  = (size_t) tree_slots + (size_t) ntopleaves;
    const size_t need_fath  = (size_t) tree_slots;

    if(need_nodes > s_mbht_nodes_cap || !s_mbht_nodes) {
        if(s_mbht_nodes) {Kokkos::fence(); mbht_free_pinned(s_mbht_nodes); s_mbht_nodes = NULL; s_mbht_nodes_cap = 0;}
        const size_t nb = need_nodes * sizeof(ModeBHostNode);
        s_mbht_nodes = (ModeBHostNode *) mbht_alloc_pinned(nb, "mode_b_host_nodes");
        if(!s_mbht_nodes) {gpu_mode_b_host_tree_free(); return -1;}
        s_mbht_nodes_cap = need_nodes;
    }
    if(need_next > s_mbht_next_cap || !s_mbht_nextnode) {
        if(s_mbht_nextnode) {Kokkos::fence(); mbht_free_pinned(s_mbht_nextnode); s_mbht_nextnode = NULL; s_mbht_next_cap = 0;}
        const size_t nb = need_next * sizeof(int);
        s_mbht_nextnode = (int *) mbht_alloc_pinned(nb, "mode_b_host_nextnode");
        if(!s_mbht_nextnode) {gpu_mode_b_host_tree_free(); return -1;}
        s_mbht_next_cap = need_next;
    }
    if(need_fath > s_mbht_fath_cap || !s_mbht_father) {
        if(s_mbht_father) {Kokkos::fence(); mbht_free_pinned(s_mbht_father); s_mbht_father = NULL; s_mbht_fath_cap = 0;}
        const size_t nb = need_fath * sizeof(int);
        s_mbht_father = (int *) mbht_alloc_pinned(nb, "mode_b_host_father");
        if(!s_mbht_father) {gpu_mode_b_host_tree_free(); return -1;}
        s_mbht_fath_cap = need_fath;
    }

    ModeBHostNode *dst_nodes = s_mbht_nodes;
    int *dst_next = s_mbht_nextnode;
    int *dst_fath = s_mbht_father;
    const struct NODE *src_nodes = Nodes_base;
    const struct extNODE *src_ext = Extnodes_base;
    const int *src_next = Nextnode;
    const int *src_fath = Father;
    const int n_copy = (n_part_copy < 0) ? 0 : ((n_part_copy > tree_slots) ? tree_slots : n_part_copy);

    try {
        Kokkos::DefaultExecutionSpace exec_space;
        Kokkos::parallel_for("gpu_mode_b_pack_nodes",
                             Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec_space, 0, num_nodes),
                             KOKKOS_LAMBDA(const int k) {
            ModeBHostNode dst;
            gpu_mode_b_pack_one_node(dst, src_nodes[k], src_ext[k]);
            dst_nodes[k] = dst;
        });

        Kokkos::parallel_for("gpu_mode_b_pack_links",
                             Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::IndexType<size_t>>(exec_space, 0, need_next),
                             KOKKOS_LAMBDA(const size_t i) {
            if(i < (size_t) n_copy) {
                dst_next[i] = src_next[i];
                dst_fath[i] = src_fath[i];
            } else if(i < (size_t) tree_slots) {
                dst_next[i] = -1;
                dst_fath[i] = -1;
            } else {
                dst_next[i] = src_next[i];
            }
        });
        exec_space.fence();
    } catch(const std::exception &e) {
        (void) topo_finalize_handle_exception("gpu_mode_b_host_tree_pack", e.what());
        return -1;
    } catch(...) {
        (void) topo_finalize_handle_exception("gpu_mode_b_host_tree_pack", "unknown");
        return -1;
    }
    if(gizmo_gpu_check_last_error("gpu_mode_b_host_tree_pack", num_nodes) != 0) {return -1;}

    *nodes_out    = s_mbht_nodes;
    *nextnode_out = s_mbht_nextnode;
    *father_out   = s_mbht_father;
    return 0;
}

extern "C" int gpu_mode_b_host_tree_sync_nodes_device(struct ModeBHostNode *dst_nodes, const int *node_list_dev,
                                                      int n, int tree_base, int num_nodes)
{
    if(!gpu_tree_node_arrays_on_device() && !gpu_tree_storage_on_device()) {return -1;}
    if(!dst_nodes || dst_nodes != s_mbht_nodes || (size_t) num_nodes > s_mbht_nodes_cap) {return -1;}
    if(!Nodes_base || !Extnodes_base || !node_list_dev || n <= 0 || num_nodes <= 0) {return -1;}

    /* Caller lists (vmax_raised_dev, g_hmax_raised_list, d_uniq) may contain duplicate node indices
     * when multiple particles raise the same ancestor. Stamp Extnodes_base[off].Flag with a fresh
     * GlobFlag via atomic_exchange so exactly one device lane packs each distinct node (race-free). */
    GlobFlag++;
    const int sync_stamp = GlobFlag;
    const struct NODE *src_nodes = Nodes_base;
    struct extNODE *src_ext = Extnodes_base;

    try {
        Kokkos::DefaultExecutionSpace exec_space;
        Kokkos::parallel_for("gpu_mode_b_sync_nodes",
                             Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec_space, 0, n),
                             KOKKOS_LAMBDA(const int k) {
            const int off = node_list_dev[k] - tree_base;
            if(off < 0 || off >= num_nodes) {return;}
            if(Kokkos::atomic_exchange(&src_ext[off].Flag, sync_stamp) == sync_stamp) {return;}
            ModeBHostNode dst;
            gpu_mode_b_pack_one_node(dst, src_nodes[off], src_ext[off]);
            dst_nodes[off] = dst;
        });
        exec_space.fence();
    } catch(const std::exception &e) {
        (void) topo_finalize_handle_exception("gpu_mode_b_sync_nodes", e.what());
        return -1;
    } catch(...) {
        (void) topo_finalize_handle_exception("gpu_mode_b_sync_nodes", "unknown");
        return -1;
    }
    if(gizmo_gpu_check_last_error("gpu_mode_b_sync_nodes", n) != 0) {return -1;}
    return 0;
}

extern "C" int gpu_mode_b_host_tree_refresh_all_nodes(struct ModeBHostNode *dst_nodes, int num_nodes)
{
    if(!gpu_tree_node_arrays_on_device() && !gpu_tree_storage_on_device()) {return -1;}
    if(!dst_nodes || dst_nodes != s_mbht_nodes || (size_t) num_nodes > s_mbht_nodes_cap) {return -1;}
    if(!Nodes_base || !Extnodes_base || num_nodes <= 0) {return -1;}

    const struct NODE *src_nodes = Nodes_base;
    const struct extNODE *src_ext = Extnodes_base;

    try {
        Kokkos::DefaultExecutionSpace exec_space;
        Kokkos::parallel_for("gpu_mode_b_refresh_nodes",
                             Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec_space, 0, num_nodes),
                             KOKKOS_LAMBDA(const int k) {
            ModeBHostNode dst;
            gpu_mode_b_pack_one_node(dst, src_nodes[k], src_ext[k]);
            dst_nodes[k] = dst;
        });
        exec_space.fence();
    } catch(const std::exception &e) {
        (void) topo_finalize_handle_exception("gpu_mode_b_refresh_nodes", e.what());
        return -1;
    } catch(...) {
        (void) topo_finalize_handle_exception("gpu_mode_b_refresh_nodes", "unknown");
        return -1;
    }
    if(gizmo_gpu_check_last_error("gpu_mode_b_refresh_nodes", num_nodes) != 0) {return -1;}
    return 0;
}

/* ============================================================================
 * Compact read-only host-DRAM mirror of local + foreign LET gravity nodes
 * (GravHostNode / GravHostTreeView). Allocated lazily in pinned host DRAM
 * (GIZMO_KOKKOS_PINNED_HOST_SPACE, 0 B device HBM, rank-local allocation with
 * zero MPI_Allreduce) when GPU_TREE_NODE_ARRAYS_PLACEMENT == 2 places canonical
 * Nodes[]/Extnodes[] in device HBM and a rank executes host gravity walks.
 * ========================================================================== */
static GravHostNode *s_ght_nodes         = NULL;
static size_t        s_ght_nodes_cap     = 0;
static int           s_ght_valid         = 0;
static long          s_ght_gen           = -1;
static struct NODE    *s_ght_nodes_base  = NULL;
static struct extNODE *s_ght_ext_base    = NULL;
static GravHostTreeView s_ght_view       = {NULL, 0, 0, 0, 0};
static long          s_ght_epoch_gen     = -1;
static int           s_ght_epoch_walks   = 0;
static long long     s_ght_epoch_cands   = 0;

static KOKKOS_INLINE_FUNCTION void gpu_grav_host_pack_one_node(struct GravHostNode &dst,
                                                               const struct NODE &nd,
                                                               const struct extNODE &ex,
                                                               int is_foreign,
                                                               int foreign_slot,
                                                               const int *f_tag,
                                                               const int *f_type,
                                                               const MyFloat *f_soft,
                                                               const MyFloat *f_zeta,
                                                               int f_cap
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                                                               , const MyIDType *f_id
#endif
                                                               )
{
    dst.center[0]     = (double) nd.center[0];
    dst.center[1]     = (double) nd.center[1];
    dst.center[2]     = (double) nd.center[2];
    dst.len           = (double) nd.len;
    dst.s[0]          = (double) nd.u.d.s[0];
    dst.s[1]          = (double) nd.u.d.s[1];
    dst.s[2]          = (double) nd.u.d.s[2];
    dst.mass          = (double) nd.u.d.mass;
    dst.maxsoft       = (double) nd.maxsoft;
    dst.vmax          = (double) ex.vmax;
    dst.ti_current    = nd.Ti_current;
    dst.ti_lastkicked = ex.Ti_lastkicked;
    dst.nextnode      = nd.u.d.nextnode;
    dst.sibling       = nd.u.d.sibling;
    dst.bitflags      = nd.u.d.bitflags;
    if(is_foreign && f_tag && foreign_slot >= 0 && foreign_slot < f_cap) {
        dst.fl_tag  = f_tag[foreign_slot];
        dst.fl_type = f_type[foreign_slot];
        dst.fl_soft = (double) f_soft[foreign_slot];
        dst.fl_zeta = (double) f_zeta[foreign_slot];
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
        dst.fl_id   = f_id ? f_id[foreign_slot] : (MyIDType) 0;
#endif
    } else {
        dst.fl_tag  = 0;
        dst.fl_type = -1;
        dst.fl_soft = 0.0;
        dst.fl_zeta = 0.0;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
        dst.fl_id   = (MyIDType) 0;
#endif
    }
    dst.pad_    = 0;
    dst.vs[0]   = (double) ex.vs[0];
    dst.vs[1]   = (double) ex.vs[1];
    dst.vs[2]   = (double) ex.vs[2];
    dst.dp[0]   = (double) ex.dp[0];
    dst.dp[1]   = (double) ex.dp[1];
    dst.dp[2]   = (double) ex.dp[2];
    dst.N_part  = nd.N_part;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    dst.gasmass = nd.gasmass;
#endif
#ifdef RT_USE_GRAVTREE
    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {dst.stellar_lum[kf] = nd.stellar_lum[kf];}
#ifdef CHIMES_STELLAR_FLUXES
    for(int kf = 0; kf < CHIMES_LOCAL_UV_NBINS; kf++) {
        dst.chimes_stellar_lum_G0[kf]  = nd.chimes_stellar_lum_G0[kf];
        dst.chimes_stellar_lum_ion[kf] = nd.chimes_stellar_lum_ion[kf];
    }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    dst.rt_source_lum_s  = nd.rt_source_lum_s;
    dst.rt_source_lum_vs = ex.rt_source_lum_vs;
    dst.rt_source_lum_dp = ex.rt_source_lum_dp;
#endif
#ifdef SINK_PHOTONMOMENTUM
    dst.sink_lum      = nd.sink_lum;
    dst.sink_lum_grad = nd.sink_lum_grad;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    dst.cr_injection = nd.cr_injection;
#endif
#ifdef SINK_CALC_DISTANCES
    dst.sink_mass = nd.sink_mass;
    dst.sink_pos  = nd.sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
    dst.sink_vel  = nd.sink_vel;
    dst.sink_dp   = ex.sink_dp;
    dst.N_SINK    = nd.N_SINK;
#endif
#if defined(SPECIAL_POINT_MOTION)
    dst.sink_acc  = nd.sink_acc;
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    dst.MaxFeedbackVel = nd.MaxFeedbackVel;
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    dst.tidal_tensorps_prevstep = nd.tidal_tensorps_prevstep;
#endif
#ifdef DM_SCALARFIELD_SCREENING
    dst.mass_dm = nd.mass_dm;
    dst.s_dm    = nd.s_dm;
    dst.vs_dm   = ex.vs_dm;
    dst.dp_dm   = ex.dp_dm;
#endif
}

extern "C" void grav_host_tree_invalidate(void)
{
    s_ght_valid = 0;
    s_ght_gen   = -1;
    s_ght_epoch_walks = 0;
    s_ght_epoch_cands = 0;
    s_ght_nodes_base = NULL;
    s_ght_ext_base   = NULL;
    s_ght_view  = {NULL, 0, 0, 0, 0};
}

extern "C" void grav_host_tree_free(void)
{
    grav_host_tree_invalidate();
    s_ght_epoch_gen   = -1;
    s_ght_epoch_walks = 0;
    s_ght_epoch_cands = 0;
    if(s_ght_nodes) {
        bool drained = false;
        try {
            Kokkos::fence();
            drained = true;
        } catch(const std::exception &e) {
            (void) topo_finalize_handle_exception("grav_host_tree_free_fence", e.what());
        } catch(...) {
            (void) topo_finalize_handle_exception("grav_host_tree_free_fence", "unknown");
        }
        if(drained) {
            mbht_free_pinned(s_ght_nodes);
            s_ght_nodes     = NULL;
            s_ght_nodes_cap = 0;
        }
    }
}

extern "C" const struct GravHostTreeView *grav_host_tree_view_if_ready(void)
{
    if(!s_ght_valid || !s_ght_nodes || !Nodes_base || !Extnodes_base) {return NULL;}
    if(s_ght_nodes_base != Nodes_base || s_ght_ext_base != Extnodes_base ||
       s_ght_gen != force_treebuild_generation() ||
       s_ght_view.tree_base != All.TreeNodeIndexBase ||
       s_ght_view.max_nodes != MaxNodes ||
       s_ght_view.num_local != Numnodestree ||
       s_ght_view.num_foreign != Numforeignnodes)
    {
        return NULL;
    }
    return &s_ght_view;
}

extern "C" int grav_host_tree_is_active(void)
{
    return grav_host_tree_view_if_ready() != NULL ? 1 : 0;
}

extern "C" int grav_host_tree_has_allocated_buffer(void)
{
    return (s_ght_nodes != NULL) ? 1 : 0;
}

extern "C" void grav_host_tree_ensure_built(int host_candidates)
{
    if constexpr (!Kokkos::SpaceAccessibility<Kokkos::DefaultExecutionSpace, GIZMO_KOKKOS_PINNED_HOST_SPACE>::accessible) {
        return;
    }
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    /* Position-dependent timestep dilation evaluates dilation at each incremental drift
     * interval's node center of mass; keep nuclear zooms on the canonical incremental path. */
    (void) host_candidates;
    return;
#endif
    if(host_candidates < 32) {return;}
    if(!gpu_tree_node_arrays_on_device() && !gpu_tree_storage_on_device()) {return;}
    if(grav_host_tree_view_if_ready() != NULL) {return;}
    if(!Nodes_base || !Extnodes_base || Numnodestree <= 0 || MaxNodes <= 0 || Numforeignnodes < 0) {return;}

    const long gen = force_treebuild_generation();
    if(s_ght_epoch_gen != gen) {
        s_ght_epoch_gen   = gen;
        s_ght_epoch_walks = 0;
        s_ght_epoch_cands = 0;
    }
    s_ght_epoch_walks++;
    s_ght_epoch_cands += (long long) host_candidates;

    /* On host-resident ATS storage (firebig/fire2ics post-ATS), build once per treebuild
     * generation on any non-tiny host walk (>= 32 candidates; 1-target walks returned above).
     * On device-resident HBM3e storage, only build when host-walk mode is explicitly forced
     * (GravityHostWalkBelowActive > 200000, e.g. validation hostwalk runs) so default HBM3e
     * suites (FIF/STARFORGE/m13) pay zero C2C pack overhead. */
    if(gizmo_particle_storage_is_device_resident()) {
        if(All.GravityHostWalkBelowActive <= 200000 || s_ght_epoch_walks < 2) {
            return;
        }
    }

    const int num_local   = Numnodestree;
    const int num_foreign = Numforeignnodes;
    const int max_nodes   = MaxNodes;
    const int f_cap       = (AllocatedForeignNodes > 0) ? AllocatedForeignNodes : 0;
    const size_t total_nodes = (size_t) num_local + (size_t) num_foreign;
    if(total_nodes == 0) {return;}

    if(total_nodes > s_ght_nodes_cap || !s_ght_nodes) {
        if(s_ght_nodes) {
            try {
                Kokkos::fence();
            } catch(const std::exception &e) {
                (void) topo_finalize_handle_exception("gpu_grav_host_tree_grow_fence", e.what());
                grav_host_tree_invalidate();
                return;
            } catch(...) {
                (void) topo_finalize_handle_exception("gpu_grav_host_tree_grow_fence", "unknown");
                grav_host_tree_invalidate();
                return;
            }
            mbht_free_pinned(s_ght_nodes);
            s_ght_nodes     = NULL;
            s_ght_nodes_cap = 0;
        }
        const size_t alloc_nodes = total_nodes + (total_nodes / 16);
        const size_t nb = alloc_nodes * sizeof(GravHostNode);
        s_ght_nodes = (GravHostNode *) mbht_alloc_pinned(nb, "grav_host_nodes");
        if(!s_ght_nodes) {
            s_ght_nodes = (GravHostNode *) mbht_alloc_pinned(total_nodes * sizeof(GravHostNode), "grav_host_nodes");
            if(!s_ght_nodes) {return;}
            s_ght_nodes_cap = total_nodes;
        } else {
            s_ght_nodes_cap = alloc_nodes;
        }
    }

    GravHostNode *dst_nodes      = s_ght_nodes;
    const struct NODE *src_nodes = Nodes_base;
    const struct extNODE *src_ext = Extnodes_base;
    const int *f_tag             = ForeignLeafTag;
    const int *f_type            = ForeignLeafType;
    const MyFloat *f_soft        = ForeignLeafSoft;
    const MyFloat *f_zeta        = ForeignLeafZeta;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    const MyIDType *f_id         = ForeignLeafID;
#endif

    try {
        Kokkos::DefaultExecutionSpace exec_space;
        Kokkos::parallel_for("gpu_grav_host_pack_nodes",
                             Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec_space, 0, (int) total_nodes),
                             KOKKOS_LAMBDA(const int slot) {
            GravHostNode dst;
            if(slot < num_local) {
                gpu_grav_host_pack_one_node(dst, src_nodes[slot], src_ext[slot], 0, -1,
                                            f_tag, f_type, f_soft, f_zeta, f_cap
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                                            , f_id
#endif
                                            );
            } else {
                const int foff = slot - num_local;
                const int idx  = max_nodes + foff;
                gpu_grav_host_pack_one_node(dst, src_nodes[idx], src_ext[idx], 1, foff,
                                            f_tag, f_type, f_soft, f_zeta, f_cap
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                                            , f_id
#endif
                                            );
            }
            dst_nodes[slot] = dst;
        });
        exec_space.fence();
    } catch(const std::exception &e) {
        (void) topo_finalize_handle_exception("gpu_grav_host_tree_pack", e.what());
        grav_host_tree_invalidate();
        return;
    } catch(...) {
        (void) topo_finalize_handle_exception("gpu_grav_host_tree_pack", "unknown");
        grav_host_tree_invalidate();
        return;
    }
    if(gizmo_gpu_check_last_error("gpu_grav_host_tree_pack", (int) total_nodes) != 0) {
        grav_host_tree_invalidate();
        return;
    }

    s_ght_nodes_base        = Nodes_base;
    s_ght_ext_base          = Extnodes_base;
    s_ght_gen               = gen;
    s_ght_view.nodes        = s_ght_nodes;
    s_ght_view.tree_base    = All.TreeNodeIndexBase;
    s_ght_view.max_nodes    = max_nodes;
    s_ght_view.num_local    = num_local;
    s_ght_view.num_foreign  = num_foreign;
    s_ght_valid             = 1;
}

static inline int grav_host_slot_for_node(int no)
{
    const int off = no - s_ght_view.tree_base;
    if(off >= 0 && off < s_ght_view.num_local) {return off;}
    const int foff = off - s_ght_view.max_nodes;
    if(foff >= 0 && foff < s_ght_view.num_foreign) {return s_ght_view.num_local + foff;}
    return -1;
}

extern "C" void grav_host_tree_set_nextnode(int no, int new_nextnode)
{
    if(grav_host_tree_view_if_ready() == NULL) {return;}
    const int slot = grav_host_slot_for_node(no);
    if(slot >= 0) {s_ght_nodes[slot].nextnode = new_nextnode;}
}

extern "C" void grav_host_tree_set_sibling(int no, int new_sibling)
{
    if(grav_host_tree_view_if_ready() == NULL) {return;}
    const int slot = grav_host_slot_for_node(no);
    if(slot >= 0) {s_ght_nodes[slot].sibling = new_sibling;}
}

extern "C" void grav_host_tree_set_bitflags(int no, unsigned int new_bitflags)
{
    if(grav_host_tree_view_if_ready() == NULL) {return;}
    const int slot = grav_host_slot_for_node(no);
    if(slot >= 0) {s_ght_nodes[slot].bitflags = new_bitflags;}
}

extern "C" void grav_host_tree_set_foreign_leaf_tag(int no, int new_tag)
{
    if(grav_host_tree_view_if_ready() == NULL) {return;}
    const int slot = grav_host_slot_for_node(no);
    if(slot >= 0) {s_ght_nodes[slot].fl_tag = new_tag;}
}

extern "C" void grav_host_tree_sync_node(int no)
{
    if(grav_host_tree_view_if_ready() == NULL || !Nodes || !Extnodes) {return;}
    const int slot = grav_host_slot_for_node(no);
    if(slot < 0) {return;}
    const int is_foreign = (slot >= s_ght_view.num_local) ? 1 : 0;
    const int foff       = is_foreign ? (slot - s_ght_view.num_local) : -1;
    const int f_cap      = (AllocatedForeignNodes > 0) ? AllocatedForeignNodes : 0;
    GravHostNode dst;
    gpu_grav_host_pack_one_node(dst, Nodes[no], Extnodes[no], is_foreign, foff,
                                ForeignLeafTag, ForeignLeafType, ForeignLeafSoft, ForeignLeafZeta, f_cap
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                                , ForeignLeafID
#endif
                                );
    s_ght_nodes[slot] = dst;
}

extern "C" void grav_host_tree_sync_nodes(const int *nodes, int n)
{
    if(grav_host_tree_view_if_ready() == NULL || !nodes || n <= 0 || !Nodes || !Extnodes) {return;}
    const int f_cap = (AllocatedForeignNodes > 0) ? AllocatedForeignNodes : 0;
    for(int k = 0; k < n; k++) {
        const int no = nodes[k];
        const int slot = grav_host_slot_for_node(no);
        if(slot < 0) {continue;}
        const int is_foreign = (slot >= s_ght_view.num_local) ? 1 : 0;
        const int foff       = is_foreign ? (slot - s_ght_view.num_local) : -1;
        GravHostNode dst;
        gpu_grav_host_pack_one_node(dst, Nodes[no], Extnodes[no], is_foreign, foff,
                                    ForeignLeafTag, ForeignLeafType, ForeignLeafSoft, ForeignLeafZeta, f_cap
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                                    , ForeignLeafID
#endif
                                    );
        s_ght_nodes[slot] = dst;
    }
}

extern "C" void grav_host_tree_sync_nodes_from_device(const int *node_list_dev, int n, const int *node_list_host)
{
    if(grav_host_tree_view_if_ready() == NULL || !node_list_dev || n <= 0) {return;}
    if constexpr (!Kokkos::SpaceAccessibility<Kokkos::DefaultExecutionSpace, GIZMO_KOKKOS_PINNED_HOST_SPACE>::accessible) {
        if(node_list_host) {grav_host_tree_sync_nodes(node_list_host, n);}
        else {grav_host_tree_invalidate();}
        return;
    }

    GlobFlag++;
    const int sync_stamp         = GlobFlag;
    const int tree_base          = s_ght_view.tree_base;
    const int max_nodes          = s_ght_view.max_nodes;
    const int num_local          = s_ght_view.num_local;
    const int num_foreign        = s_ght_view.num_foreign;
    const int f_cap              = (AllocatedForeignNodes > 0) ? AllocatedForeignNodes : 0;
    GravHostNode *dst_nodes      = s_ght_nodes;
    const struct NODE *src_nodes = Nodes_base;
    struct extNODE *src_ext      = Extnodes_base;
    const int *f_tag             = ForeignLeafTag;
    const int *f_type            = ForeignLeafType;
    const MyFloat *f_soft        = ForeignLeafSoft;
    const MyFloat *f_zeta        = ForeignLeafZeta;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    const MyIDType *f_id         = ForeignLeafID;
#endif

    try {
        Kokkos::DefaultExecutionSpace exec_space;
        Kokkos::parallel_for("gpu_grav_host_sync_nodes",
                             Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec_space, 0, n),
                             KOKKOS_LAMBDA(const int k) {
            const int off = node_list_dev[k] - tree_base;
            int slot = -1, idx = -1, is_foreign = 0, foff = -1;
            if(off >= 0 && off < num_local) {
                slot = off; idx = off;
            } else {
                const int f = off - max_nodes;
                if(f >= 0 && f < num_foreign) {
                    slot = num_local + f; idx = off; is_foreign = 1; foff = f;
                }
            }
            if(slot < 0) {return;}
            if(Kokkos::atomic_exchange(&src_ext[idx].Flag, sync_stamp) == sync_stamp) {return;}
            GravHostNode dst;
            gpu_grav_host_pack_one_node(dst, src_nodes[idx], src_ext[idx], is_foreign, foff,
                                        f_tag, f_type, f_soft, f_zeta, f_cap
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                                        , f_id
#endif
                                        );
            dst_nodes[slot] = dst;
        });
        exec_space.fence();
    } catch(const std::exception &e) {
        (void) topo_finalize_handle_exception("gpu_grav_host_sync_nodes", e.what());
        if(node_list_host) {grav_host_tree_sync_nodes(node_list_host, n);}
        else {grav_host_tree_invalidate();}
        return;
    } catch(...) {
        (void) topo_finalize_handle_exception("gpu_grav_host_sync_nodes", "unknown");
        if(node_list_host) {grav_host_tree_sync_nodes(node_list_host, n);}
        else {grav_host_tree_invalidate();}
        return;
    }
    if(gizmo_gpu_check_last_error("gpu_grav_host_sync_nodes", n) != 0) {
        if(node_list_host) {grav_host_tree_sync_nodes(node_list_host, n);}
        else {grav_host_tree_invalidate();}
    }
}


