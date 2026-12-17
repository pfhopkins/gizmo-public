#include <mpi.h>
#include <memory>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <cstring>
#include <cstdint>
#include <algorithm>
#include <new>
#include <vector>
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../core/timestep_functions.h"   /* dilation, for the motion bound */
#include "force_node_drift_sync.h"
#include "gpu_gravity_tree.h"        /* SoA mirror: vmax coherence for widen-on-open */
#include "gravtree_moment_kernel.h"   /* the shared node-motion arithmetic */
#include "gravity_box_distance.h"     /* gravity's periodicity, for the box a relocated particle needs */
#include "../mesh/mode_b_local_walker.h" /* top-leaf map */
#include "../mesh/source_reach_map.h"   /* its members re-tested where the bands are raised */
#include "../system/mpi_allgatherv_chunked.h"

/* GPU replacement for force_update_tree. */
extern "C" void gpu_force_update_tree(void);



/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * substantially (condensed, new feedback routines added, many different
 * types of walk and calculations added, structures in memory changed,
 * switched options for nodes, optimizations, new physics modules and
 * calcutions, and new variable/memory conventions added)
 * by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 * Mike Grudic has also made major revisions to code the Hermitian calculations and binary timestepping.
 */


/* Time of the last host lazy node drift on this rank; see force_host_lazy_drift_ti(). */
static integertime host_lazy_drift_ti = -1;

integertime force_host_lazy_drift_ti(void)
{
    return __atomic_load_n(&host_lazy_drift_ti, __ATOMIC_RELAXED);
}


/*! Propagate the momentum kicks accumulated in P[i].dp since the last tree update up
 *  each active element's chain of parent nodes, so the existing tree can be reused for
 *  another step instead of rebuilt. Two paths compute the same thing:
 *
 *  host: walk the chain and drift each parent node at the moment it is touched, so the
 *        cost is set by how many nodes the active set actually reaches.
 *  device: bring current, in parallel, exactly the nodes on those chains (and the top-level
 *        tree), then walk the chains in a kernel; when the update is a large fraction of the
 *        rank (TreeUpdateFullSweep_ActiveFraction) it instead drifts every node in one sweep,
 *        which also certifies the whole tree current for the walks that follow. Bringing the
 *        nodes current first is what makes the parallel walk race-free (force_drift_node is
 *        serial by construction). Each device call still carries fixed launch costs, which is
 *        why the smallest steps take the host path.
 *
 *  This runs before the active list is rebuilt for the coming step, so the list it walks
 *  is the one whose kicks have just been closed out — the correct set for this point in
 *  the KDK sequence, and the quantity that sizes the work here.
 *
 *  Whenever the active Kokkos backend is a device (gpu_force_update_backend_is_device()),
 *  the route keys on the larger of the kicks being propagated (the step just closed,
 *  ActiveParticleList.size()) and the coming step's count (NumForceUpdateAtSyncPoint),
 *  keeping large->tiny step transitions parallel on the device instead of falling back to
 *  single-threaded host kicks over XNACK. Pure-host builds keep keying on
 *  NumForceUpdateAtSyncPoint. */
/* Host-side lock-free floating-point atomic add and max helpers (supporting both float and double)
 * used by force_update_tree_local_host_omp() on host-resident AoS trees. */
template <typename T>
static inline void host_atomic_add_fp(T *addr, T val)
{
    if(val == (T) 0) {return;}
    if constexpr (sizeof(T) == sizeof(uint64_t))
    {
        uint64_t old_bits = __atomic_load_n(reinterpret_cast<uint64_t *>(addr), __ATOMIC_RELAXED);
        for(;;)
        {
            T old_val; memcpy(&old_val, &old_bits, sizeof(T));
            T new_val = old_val + val;
            uint64_t new_bits; memcpy(&new_bits, &new_val, sizeof(T));
            if(__atomic_compare_exchange_n(reinterpret_cast<uint64_t *>(addr), &old_bits, new_bits,
                                           true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {return;}
        }
    }
    else
    {
        uint32_t old_bits = __atomic_load_n(reinterpret_cast<uint32_t *>(addr), __ATOMIC_RELAXED);
        for(;;)
        {
            T old_val; memcpy(&old_val, &old_bits, sizeof(T));
            T new_val = old_val + val;
            uint32_t new_bits; memcpy(&new_bits, &new_val, sizeof(T));
            if(__atomic_compare_exchange_n(reinterpret_cast<uint32_t *>(addr), &old_bits, new_bits,
                                           true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {return;}
        }
    }
}

template <typename T>
static inline T host_atomic_max_fp(T *addr, T val)
{
    if constexpr (sizeof(T) == sizeof(uint64_t))
    {
        uint64_t val_bits; memcpy(&val_bits, &val, sizeof(T));
        uint64_t old_bits = __atomic_load_n(reinterpret_cast<uint64_t *>(addr), __ATOMIC_RELAXED);
        T old_val; memcpy(&old_val, &old_bits, sizeof(T));
        while(val > old_val)
        {
            if(__atomic_compare_exchange_n(reinterpret_cast<uint64_t *>(addr), &old_bits, val_bits,
                                           true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {return val;}
            memcpy(&old_val, &old_bits, sizeof(T));
        }
        return old_val;
    }
    else
    {
        uint32_t val_bits; memcpy(&val_bits, &val, sizeof(T));
        uint32_t old_bits = __atomic_load_n(reinterpret_cast<uint32_t *>(addr), __ATOMIC_RELAXED);
        T old_val; memcpy(&old_val, &old_bits, sizeof(T));
        while(val > old_val)
        {
            if(__atomic_compare_exchange_n(reinterpret_cast<uint32_t *>(addr), &old_bits, val_bits,
                                           true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {return val;}
            memcpy(&old_val, &old_bits, sizeof(T));
        }
        return old_val;
    }
}

static inline void force_soa_mark_kick_atomic(int no, MyFloat vmax_aos)
{
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa) {return;}
    const int k = gpu_gravity_tree_mirror_slot(no);
    if(k < 0) {return;}
    if(soa->vmax) {host_atomic_max_fp(&soa->vmax[k], (MyGravFloat) vmax_aos);}
    if(soa->bitflags)
    {
        const unsigned int bit = (1u << BITFLAG_NODEHASBEENKICKED);
        if((__atomic_load_n(&soa->bitflags[k], __ATOMIC_RELAXED) & bit) == 0u)
        {
            __atomic_fetch_or(&soa->bitflags[k], bit, __ATOMIC_RELAXED);
        }
    }
}

static void force_update_tree_local_host_omp(int domain_list_cap)
{
    const int n_act = (int) ActiveParticleList.size();
    const integertime ti_now = All.Ti_Current;
    const int gflag = GlobFlag;
    const ModeBHostTreeView *hv = mode_b_host_tree_view_if_ready();
    const int *father_host = (hv && hv->father) ? hv->father : Father;
    const ModeBHostNode *hnodes = (hv && hv->nodes) ? hv->nodes : nullptr;
    const int hbase = hv ? hv->tree_base : 0;
    const int hnum  = hnodes ? hv->num_nodes : 0;
#ifdef _OPENMP
    const int chunk = gizmo_omp_particle_chunk((long long) n_act);
    const int threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n_act);
#endif
    /* Phase 1: bring every ancestor up through (and including) the first BITFLAG_TOPLEVEL node
     * current at ti_now using striped per-node locks, matching force_kick_node() before any kick
     * is added. Do not break early on an already-current child, because a lazily drifted child
     * does not guarantee every ancestor up to BITFLAG_TOPLEVEL is already at ti_now. */
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, chunk) if(threaded)
#endif
    for(int idx = 0; idx < n_act; idx++)
    {
        const int i = ActiveParticleList[idx];
        int pno = father_host[i];
        while(pno >= 0)
        {
            const int off = pno - hbase;
            if(hnodes && off >= 0 && off < hnum)
            {
                if(hnodes[off].ti_current != (long long) ti_now && tree_node_ti_current_acquire(pno) != ti_now)
                {
                    tree_node_bring_current_locked(pno, ti_now);
                }
                if(hnodes[off].bitflags & (1u << BITFLAG_TOPLEVEL)) {break;}
                pno = hnodes[off].father;
            }
            else
            {
                if(tree_node_ti_current_acquire(pno) != ti_now)
                {
                    tree_node_bring_current_locked(pno, ti_now);
                }
                if(Nodes[pno].u.d.bitflags & (1 << BITFLAG_TOPLEVEL)) {break;}
                pno = Nodes[pno].u.d.father;
            }
        }
    }
    /* Phase 2: accumulate particle momentum kicks upward in parallel with lock-free atomics,
     * mirroring gpu_force_update.cc and force_kick_node() field for field. Track touched nodes
     * per thread when ModeBHostTreeView is active so post-barrier sync stays race-free. */
    int max_t = 1;
#ifdef _OPENMP
    if(threaded) {max_t = omp_get_max_threads(); if(max_t < 1) {max_t = 1;}}
#endif
    const int grav_host_active = grav_host_tree_is_active();
    std::vector<std::vector<int>> thr_sync;
    int sync_oom = 0;
    if(hv || grav_host_active) {
        try { thr_sync.resize((size_t) max_t); } catch(const std::bad_alloc &) { sync_oom = 1; }
    }
    const int init_sync_oom = sync_oom;
#ifdef _OPENMP
#pragma omp parallel if(threaded) num_threads(max_t)
#endif
    {
        int tid = 0;
#ifdef _OPENMP
        if(threaded) {tid = omp_get_thread_num();}
#endif
        std::vector<int> *loc_sync = ((hv || grav_host_active) && !init_sync_oom && tid < (int) thr_sync.size()) ? &thr_sync[(size_t) tid] : nullptr;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, chunk)
#endif
        for(int idx = 0; idx < n_act; idx++)
        {
            const int i = ActiveParticleList[idx];
            Vec3<MyDouble> dp = P[i].dp;
            P[i].dp = {};
#ifdef RT_SEPARATELY_TRACK_LUMPOS
            double lum[N_RT_FREQ_BINS];
            Vec3<MyDouble> rt_source_lum_dp = rt_get_source_luminosity(i, -1, lum, P, CellP) ? dp : Vec3<MyDouble>{};
#endif
#ifdef DM_SCALARFIELD_SCREENING
            Vec3<MyDouble> dp_dm = (P[i].Type != 0) ? dp : Vec3<MyDouble>{};
#endif
#ifdef SINK_NODE_MOTION_TRACKED
            Vec3<MyDouble> sink_dp = (P[i].Type == SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES) ? dp : Vec3<MyDouble>{};
#endif
            const MyFloat vmax = (MyFloat) particle_motion_speed_bound(i, P, CellP);
            int no = father_host[i];
            while(no >= 0)
            {
                for(int k = 0; k < 3; k++) {host_atomic_add_fp(&Extnodes[no].dp[k], dp[k]);}
#ifdef RT_SEPARATELY_TRACK_LUMPOS
                for(int k = 0; k < 3; k++) {host_atomic_add_fp(&Extnodes[no].rt_source_lum_dp[k], rt_source_lum_dp[k]);}
#endif
#ifdef DM_SCALARFIELD_SCREENING
                for(int k = 0; k < 3; k++) {host_atomic_add_fp(&Extnodes[no].dp_dm[k], dp_dm[k]);}
#endif
#ifdef SINK_NODE_MOTION_TRACKED
                for(int k = 0; k < 3; k++) {host_atomic_add_fp(&Extnodes[no].sink_dp[k], sink_dp[k]);}
#endif
                const MyFloat node_vmax = host_atomic_max_fp(&Extnodes[no].vmax, vmax);
                force_soa_mark_kick_atomic(no, node_vmax);
                unsigned int bf = __atomic_load_n(&Nodes[no].u.d.bitflags, __ATOMIC_RELAXED);
                if((bf & (1u << BITFLAG_NODEHASBEENKICKED)) == 0u)
                {
                    bf = __atomic_fetch_or(&Nodes[no].u.d.bitflags, (1u << BITFLAG_NODEHASBEENKICKED), __ATOMIC_RELAXED);
                }
                __atomic_store_n(&Extnodes[no].Ti_lastkicked, ti_now, __ATOMIC_RELAXED);
                if(loc_sync && !__atomic_load_n(&sync_oom, __ATOMIC_RELAXED)) {
                    const int off = no - hbase;
                    const bool need_mb = (hnodes && off >= 0 && off < hnum &&
                        ((double) node_vmax > hnodes[off].vmax || (hnodes[off].bitflags & (1u << BITFLAG_NODEHASBEENKICKED)) == 0u));
                    if(grav_host_active || need_mb) {
                        try { loc_sync->push_back(no); }
                        catch(const std::bad_alloc &) { __atomic_store_n(&sync_oom, 1, __ATOMIC_RELAXED); }
                    }
                }

                if(bf & (1u << BITFLAG_TOPLEVEL))
                {
                    if(__atomic_exchange_n(&Extnodes[no].Flag, gflag, __ATOMIC_ACQ_REL) != gflag)
                    {
                        const int slot = __atomic_fetch_add(&DomainNumChanged, 1, __ATOMIC_RELAXED);
                        if(slot < domain_list_cap) {DomainList[slot] = no;}
                    }
                    break;
                }
                const int off = no - hbase;
                no = (hnodes && off >= 0 && off < hnum) ? hnodes[off].father : Nodes[no].u.d.father;
            }
        }
    }
    if(DomainNumChanged > domain_list_cap) {DomainNumChanged = domain_list_cap;}
    if(hv || grav_host_active) {
        if(sync_oom) {
            mode_b_host_tree_invalidate(false);
        } else {
            for(size_t t = 0; t < thr_sync.size(); t++) {
                if(!thr_sync[t].empty()) {
                    mode_b_host_tree_sync_nodes(thr_sync[t].data(), (int) thr_sync[t].size());
                }
            }
        }
    }
}

static constexpr long long FORCE_UPDATE_HOST_OMP_MIN_KICKS = 256;

void force_update_tree(void)
{
    /* Two tests.  The count: small updates stay on the host to avoid device launch overhead,
     * while updates above TreeUpdateHostBelowActive (using the placement-dependent count below)
     * run on the device using chain-only drift or a full sweep.  And once any node has been drifted lazily at this time the update
     * stays on the host whatever the count says: the device path's full-tree sweep skips nodes
     * already at its target time, so it cannot bring their mirror up to date and refuses to run
     * (gpu_force_drift_nodes). A tree built after that drift is exempt: the build rewrote every
     * node and every mirror.
     * On GPU builds with host-resident AoS trees (GPU_TREE_NODE_ARRAYS_PLACEMENT != 2) and
     * GPU_TREE_PASSES_ON_DEVICE off (e.g. Frontier MI250X), TreeUpdateHostBelowActive defaults
     * to INT_MAX in begrun.cc so default runs use host OpenMP while honoring any explicit user
     * TreeUpdateHostBelowActive value (0 or positive). */
    const int host_drifted_nodes_now = !gpu_gravity_tree_nodes_current_at(All.Ti_Current)
                                       && (force_host_lazy_drift_ti() == All.Ti_Current);
    const long long n_kicks = (long long) ActiveParticleList.size();
    const long long n_update = (gpu_force_update_backend_is_device() && n_kicks > (long long) NumForceUpdateAtSyncPoint)
                               ? n_kicks : (long long) NumForceUpdateAtSyncPoint;
    const int few_updates = All.TreeUpdateHostBelowActive > 0 && n_update < All.TreeUpdateHostBelowActive;
    const int to_host = host_drifted_nodes_now || few_updates;

    if(!to_host) {gpu_force_update_tree();}
    else
    {
        PRINT_STATUS("Kick-subroutine will prepare for dynamic update of tree");
        GlobFlag++;
        DomainNumChanged = 0;
        const int domain_list_cap = (NTopnodes > NTopleaves) ? NTopnodes : NTopleaves;
        DomainList = (int *) mymalloc("DomainList", (size_t)(domain_list_cap > 0 ? domain_list_cap : 1) * sizeof(int));
        if(n_kicks >= FORCE_UPDATE_HOST_OMP_MIN_KICKS)
        {
            force_update_tree_local_host_omp(domain_list_cap);
        }
        else
        {
            for(int i : ActiveParticleList)
            {
                force_kick_node(i, P[i].dp);
                P[i].dp = {};
            }
        }
        force_finish_kick_nodes();
        myfree(DomainList);
        DomainList = NULL;
        PRINT_STATUS(" ..Tree has been updated dynamically");
    }
    mode_b_tree_note_bound_change();

}


/*! Add element i's momentum kick to every parent node above it, drifting each node as it
 *  is reached. Serial by construction: force_drift_node is not thread-safe. Mirrors the
 *  device kick kernel in gpu_force_update.cc field for field; the difference is that the
 *  device version relies on the preceding all-node drift sweep and therefore uses atomics
 *  where this accumulates directly. */

/* Raise the SoA mirror of a node's vmax to match the AoS.
 *
 * vmax is a RUNNING MAX, and the ONEWAY device walk widens its opening bound by
 * TREE_NODE_WIDENING_DELTA(vmax, dt).  A mirror left behind the AoS is therefore SMALLER, the
 * bound is UNDER-widened, and the walk silently under-includes neighbours -- the
 * one failure this contract exists to prevent.  Raising (never lowering) keeps the
 * mirror conservative even if a writer is missed: too large only over-widens, and
 * the pair kernel re-gates.
 *
 * Indexing follows forcetree.cc:1441: slot k = no - All.TreeNodeIndexBase, valid
 * for local nodes (k < MaxNodes) and installed foreign ones, bounded by the mirror
 * that exists rather than by the index range it sits in. */
static inline int force_soa_raise_vmax(int no, MyFloat vmax_aos)   /* returns the mirror slot, or -1 when there is none */
{
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->vmax) {return -1;}
    /* ⛔ Bound by the mirror that EXISTS. MaxNodes + AllocatedForeignNodes is the
       INDEX range; the allocation can be smaller (gpu_neighbor_list.cc declines a
       walk precisely when capacity < that sum), and writing past it corrupts the
       neighbouring SoA arrays -- which surfaces as the LET walk resolving
       structure the import does not carry, nowhere near this line. */
    const int k = gpu_gravity_tree_mirror_slot(no);
    if(k < 0) {return -1;}
    const MyGravFloat v = (MyGravFloat) vmax_aos;
    if(soa->vmax[k] < v) {soa->vmax[k] = v;}
    return k;
}

/* Raise the SoA mirror of a node's box length to the AoS value, as for vmax above: a longer length on the mirror's own (equal or older)
 * node time can only over-widen the walk, so this needs neither a drift nor the mirror's time, and it holds on a tree already
 * certified current, whose mirror no later repair would revisit. */
static inline void force_soa_raise_len(int no, MyFloat len_aos)
{
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->len) {return;}
    const int k = gpu_gravity_tree_mirror_slot(no);
    if(k >= 0 && soa->len[k] < len_aos) {soa->len[k] = len_aos;}
}

/* The same raise for a node that has just been kicked, which also marks the mirror as holding a
 * pending kick, so a walk predicting the node knows to read the impulse from the canonical node.
 * A raise that is not a kick (gravity_note_motion_bound) leaves the mark alone: there is no
 * impulse to read, and the node's kick time was not stamped. */
static inline void force_soa_mark_kick(int no, MyFloat vmax_aos)
{
    const int k = force_soa_raise_vmax(no, vmax_aos);
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(k < 0 || !soa->bitflags) {return;}
    const unsigned int bit = (1u << BITFLAG_NODEHASBEENKICKED);
    if((soa->bitflags[k] & bit) == 0u) {soa->bitflags[k] |= bit;}
}

void force_kick_node(int i, Vec3<MyDouble>& dp)
{
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    double lum[N_RT_FREQ_BINS];
    Vec3<MyDouble> rt_source_lum_dp = rt_get_source_luminosity(i, -1, lum, P, CellP) ? dp : Vec3<MyDouble>{};
#endif
#ifdef DM_SCALARFIELD_SCREENING
    Vec3<MyDouble> dp_dm = (P[i].Type != 0) ? dp : Vec3<MyDouble>{};
#endif
#ifdef SINK_NODE_MOTION_TRACKED
    /* Same particle type the moment builders sum sink_mass/sink_pos over, so the momentum and the
       mass it is divided by describe the same set. The type is configurable, hence the macro. */
    Vec3<MyDouble> sink_dp = (P[i].Type == SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES) ? dp : Vec3<MyDouble>{};
#endif

    const MyFloat vmax = (MyFloat) particle_motion_speed_bound(i, P, CellP);

    int no = Father[i];
    while(no >= 0)
    {
        force_drift_node(no, All.Ti_Current);

        Extnodes[no].dp += dp;
#ifdef RT_SEPARATELY_TRACK_LUMPOS
        Extnodes[no].rt_source_lum_dp += rt_source_lum_dp;
#endif
#ifdef DM_SCALARFIELD_SCREENING
        Extnodes[no].dp_dm += dp_dm;
#endif
#ifdef SINK_NODE_MOTION_TRACKED
        Extnodes[no].sink_dp += sink_dp;
#endif
        if(Extnodes[no].vmax < vmax) {Extnodes[no].vmax = vmax;}
        force_soa_mark_kick(no, Extnodes[no].vmax);   /* keep the walk's mirror conservative */
        Nodes[no].u.d.bitflags |= (1 << BITFLAG_NODEHASBEENKICKED);
        Extnodes[no].Ti_lastkicked = All.Ti_Current;
        mode_b_host_tree_sync_node(no);

        if(Nodes[no].u.d.bitflags & (1 << BITFLAG_TOPLEVEL))    /* top-level node reached: the rest of the chain is shared with other ranks and is handled by the exchange in force_finish_kick_nodes */
        {
            if(Extnodes[no].Flag != GlobFlag)
            {
                Extnodes[no].Flag = GlobFlag;
                DomainList[DomainNumChanged++] = no;
            }
            break;
        }

        no = Nodes[no].u.d.father;
    }
}








/* The kick a top-level node receives: summed momentum, maximum speed. Neither
 * depends on the order its contributions arrive in, which is what lets the apply
 * below total a node's whole subtree once instead of once per contributing node.
 * The sum is therefore reassociated relative to a per-record walk, so it rounds
 * differently in the last bits while describing the same momentum. TU-local. */
/* TopNodeKick is declared in forcetree.h so gpu_force_finish_kick_apply() shares the layout. */
namespace {
/* Host-DRAM shadow of top-tree topology (father, BITFLAG_DEPENDS_ON_LOCAL_ELEMENT) plus
 * local monotonic validity/dedup stamps. Populated eagerly in parallel on treebuild while
 * Nodes[] are hot in host DRAM (with lazy per-node fallback if a call arrives without the
 * treebuild hook), so force_finish_kick_nodes() serves topology directly from CPU cache
 * without re-reading Nodes[] pages over XNACK. */
static std::vector<int> g_kick_top_father;
static std::vector<unsigned char> g_kick_top_depends;
static std::vector<unsigned int> g_kick_top_valid;
static std::vector<unsigned int> g_kick_top_flag;
static long g_kick_top_shadow_gen = -1;
static int  g_kick_top_shadow_n = 0;
static int  g_kick_top_shadow_base = -1;
static unsigned int g_kick_top_valid_gen = 0;
static unsigned int g_kick_top_flag_gen = 0;

static int kick_top_shadow_prepare_for_gen(long gen)
{
    const int base = All.TreeNodeIndexBase;
    if(g_kick_top_shadow_gen == gen && g_kick_top_shadow_n == NTopnodes && g_kick_top_shadow_base == base) {return 1;}
    const size_t need = (size_t)(NTopnodes > 0 ? NTopnodes : 0);
    const size_t have = std::min(std::min(g_kick_top_father.size(), g_kick_top_depends.size()),
                                 std::min(g_kick_top_valid.size(), g_kick_top_flag.size()));
    if(need > have) {
        try {
            g_kick_top_father.resize(need);
            g_kick_top_depends.resize(need);
            g_kick_top_valid.resize(need, 0u);
            g_kick_top_flag.resize(need, 0u);
        } catch(const std::bad_alloc &) {
            g_kick_top_shadow_gen  = -1;
            g_kick_top_shadow_n    = 0;
            g_kick_top_shadow_base = -1;
            gizmo_request_controlled_stop(7717,
                "force_kick_top_shadow: host allocation failed for top-tree topology shadow",
                __FILE__, __LINE__, __FUNCTION__);
            return 0;
        }
    }
    g_kick_top_valid_gen++;
    if(g_kick_top_valid_gen == 0u) {
        std::fill(g_kick_top_valid.begin(), g_kick_top_valid.end(), 0u);
        g_kick_top_valid_gen = 1u;
    }
    g_kick_top_shadow_gen  = gen;
    g_kick_top_shadow_n    = NTopnodes;
    g_kick_top_shadow_base = base;
    return 1;
}

static int kick_top_shadow_prepare(void)
{
    return kick_top_shadow_prepare_for_gen(force_treebuild_generation());
}

}  /* temporarily close anonymous namespace for external treebuild hook */
void force_kick_top_shadow_on_treebuild(void)
{
    /* Called immediately BEFORE treebuild's collective pre-publish stop poll and
     * g_force_treebuild_generation++ so any host OOM here drains before publishing
     * the new generation or topology validity. */
    if(!kick_top_shadow_prepare_for_gen(force_treebuild_generation() + 1L)) {return;}
    /* Populate the top-tree topology shadow in parallel while Nodes[] are hot in host DRAM at
     * treebuild time so the first force_finish_kick_nodes() does not pay cold per-node fetches. */
    const int ntop = g_kick_top_shadow_n;
    const int base = g_kick_top_shadow_base;
    const unsigned int vgen = g_kick_top_valid_gen;
    if(ntop > 0 && Nodes)
    {
        int *top_father = g_kick_top_father.data();
        unsigned char *top_depends = g_kick_top_depends.data();
        unsigned int *top_valid = g_kick_top_valid.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) ntop))
#endif
        for(int idx = 0; idx < ntop; idx++)
        {
            const struct NODE &nd = Nodes[base + idx];
            top_father[idx]  = nd.u.d.father;
            top_depends[idx] = (nd.u.d.bitflags & (1u << BITFLAG_DEPENDS_ON_LOCAL_ELEMENT)) ? (unsigned char)1 : (unsigned char)0;
            top_valid[idx]   = vgen;
        }
    }
}
namespace {

static inline void kick_top_shadow_fetch(int idx, int base, unsigned int vgen,
                                         int *top_father, unsigned char *top_depends,
                                         unsigned int *top_valid)
{
    if(top_valid[idx] != vgen) {
        const struct NODE &nd = Nodes[base + idx];
        top_father[idx]  = nd.u.d.father;
        top_depends[idx] = (nd.u.d.bitflags & (1u << BITFLAG_DEPENDS_ON_LOCAL_ELEMENT)) ? (unsigned char)1 : (unsigned char)0;
        top_valid[idx]   = vgen;
    }
}

inline void kick_accumulate(struct TopNodeKick& into, const struct TopNodeKick& from)
{
  for(int k = 0; k < 3; k++) {into.dp[k] += from.dp[k];}
#ifdef RT_SEPARATELY_TRACK_LUMPOS
  for(int k = 0; k < 3; k++) {into.rt_dp[k] += from.rt_dp[k];}
#endif
#ifdef DM_SCALARFIELD_SCREENING
  for(int k = 0; k < 3; k++) {into.dp_dm[k] += from.dp_dm[k];}
#endif
#ifdef SINK_NODE_MOTION_TRACKED
  for(int k = 0; k < 3; k++) {into.sink_dp[k] += from.sink_dp[k];}
#endif
  if(into.vmax < from.vmax) {into.vmax = from.vmax;}
}

/* One changed top-level node as it crosses the fused Allgatherv. Fixed layout is
 * identical on every rank, so an MPI_BYTE exchange is field-equivalent (any
 * padding bytes are transmitted but ignored). */
struct DomainKickPacked
{
  int node;
  struct TopNodeKick kick;
};

/* The apply below keeps per-node scratch indexed by a node's offset within the
 * replicated top-level tree, so every node it handles must lie in that range:
 * the records arrive from other ranks, and the chain above each one is followed
 * through father links. Both of the two questions asked about a node -- is it in
 * range, and has this call already seen it -- are asked here, because the mark
 * alone does not bound the offset. */
inline int top_level_node_in_range(int no)
{
  return (no >= All.TreeNodeIndexBase) && (no - All.TreeNodeIndexBase < NTopnodes);
}

inline void report_node_out_of_top_level_range(int no)
{
  printf("Task=%d force_finish_kick_nodes: node %d outside the top-level range [%d,%d)\n",
         ThisTask, no, All.TreeNodeIndexBase, All.TreeNodeIndexBase + NTopnodes);
  fflush(stdout);
  endrun(91562);
}

/* Scratch slot of an already-seen top-level node, or -1 if it is neither. */
inline int marked_top_level_slot(const int *node_slot, int no)
{
  if(!top_level_node_in_range(no)) {return -1;}
  const int idx = no - All.TreeNodeIndexBase;
  if(g_kick_top_flag[idx] != g_kick_top_flag_gen) {return -1;}
  return node_slot[idx];
}
}  /* anonymous namespace */

/* ---- Motion bounds raised outside the kick --------------------------------
 * The pending set is the top-level nodes reached by such raises since the last
 * flush, deduplicated by a per-node stamp.  Both live for the tree's lifetime
 * and are re-sized when the top-level tree changes size. */
static int  *g_pending_topnode_list  = NULL;   /* [NTopnodes] */
static int  *g_pending_topnode_stamp = NULL;   /* [NTopnodes]: == g_pending_stamp when listed */
static MyFloat *g_pending_topnode_cover = NULL; /* [NTopnodes]: side length a listed node must reach to hold a placed particle, 0 if none */
static unsigned char *g_pending_topnode_placed = NULL; /* [NTopnodes]: 1 if a particle was placed in this top leaf (source-reach map) */
static int   g_pending_topnode_n     = 0;
static int   g_pending_topnode_cap   = 0;
static int   g_pending_stamp         = 1;
static constexpr int MB_INLINE_NTASK_MAX = 8192;
static int   g_mb_gather_inline[2 * MB_INLINE_NTASK_MAX];
static int   g_mb_counts_inline[MB_INLINE_NTASK_MAX];
static int   g_mb_offsets_inline[MB_INLINE_NTASK_MAX];
static int  *g_mb_gather_heap  = NULL;
static int  *g_mb_counts_heap  = NULL;
static int  *g_mb_offsets_heap = NULL;
static int   g_mb_heap_cap     = 0;
static int   g_mb_heap_ready_all = 0;

static int pending_mb_buffers_ensure(int **gather_out, int **counts_out, int **offsets_out)
{
    if(NTask <= MB_INLINE_NTASK_MAX) {
        *gather_out = g_mb_gather_inline;
        *counts_out = g_mb_counts_inline;
        *offsets_out = g_mb_offsets_inline;
        return 1;
    }
    if(g_mb_heap_cap >= NTask && g_mb_gather_heap && g_mb_counts_heap && g_mb_offsets_heap) {
        *gather_out = g_mb_gather_heap;
        *counts_out = g_mb_counts_heap;
        *offsets_out = g_mb_offsets_heap;
        return 1;
    }
    int *ng = (int *) calloc((size_t)NTask * 2ULL, sizeof(int));
    int *nc = (int *) calloc((size_t)NTask, sizeof(int));
    int *no = (int *) calloc((size_t)NTask, sizeof(int));
    if(!ng || !nc || !no) {
        free(ng); free(nc); free(no);
        return 0;
    }
    free(g_mb_gather_heap); free(g_mb_counts_heap); free(g_mb_offsets_heap);
    g_mb_gather_heap = ng;
    g_mb_counts_heap = nc;
    g_mb_offsets_heap = no;
    g_mb_heap_cap = NTask;
    *gather_out = g_mb_gather_heap;
    *counts_out = g_mb_counts_heap;
    *offsets_out = g_mb_offsets_heap;
    return 1;
}

static void pending_topnodes_ensure(void)
{
    if(g_pending_topnode_cap == NTopnodes &&
       g_pending_topnode_list && g_pending_topnode_stamp &&
       g_pending_topnode_cover && g_pending_topnode_placed) {return;}
    free(g_pending_topnode_list); free(g_pending_topnode_stamp); free(g_pending_topnode_cover); free(g_pending_topnode_placed);
    g_pending_topnode_list   = NULL;
    g_pending_topnode_stamp  = NULL;
    g_pending_topnode_cover  = NULL;
    g_pending_topnode_placed = NULL;
    g_pending_topnode_cap    = 0;
    g_pending_topnode_n      = 0;
    g_pending_stamp          = 1;
    const size_t n_alloc = (size_t)(NTopnodes > 0 ? NTopnodes : 1);
    int *n_list = (int *) calloc(n_alloc, sizeof(int));
    int *n_stamp = (int *) calloc(n_alloc, sizeof(int));
    MyFloat *n_cover = (MyFloat *) calloc(n_alloc, sizeof(MyFloat));
    unsigned char *n_placed = (unsigned char *) calloc(n_alloc, sizeof(unsigned char));
    if(!n_list || !n_stamp || !n_cover || !n_placed) {
        free(n_list); free(n_stamp); free(n_cover); free(n_placed);
        gizmo_request_controlled_stop(7717, "pending_topnodes_ensure: host allocation failed", __FILE__, __LINE__, __FUNCTION__);
        return;
    }
    g_pending_topnode_cap    = NTopnodes;
    g_pending_topnode_list   = n_list;
    g_pending_topnode_stamp  = n_stamp;
    g_pending_topnode_cover  = n_cover;
    g_pending_topnode_placed = n_placed;
}

void gravity_clear_pending_motion_bounds(void)
{
    g_pending_topnode_n = 0;
    g_pending_stamp++;
    if(g_pending_stamp == 0) {g_pending_stamp = 1; if(g_pending_topnode_stamp) {memset(g_pending_topnode_stamp, 0, (size_t)g_pending_topnode_cap * sizeof(int));}}
}

/* Raise one node's bound, in the node and in the walk's mirror. */
static inline void raise_node_motion_bound(int no, MyFloat vmax)
{
    if(Extnodes[no].vmax < vmax) {
        Extnodes[no].vmax = vmax;
        mode_b_host_tree_sync_node(no);
    }
    (void) force_soa_raise_vmax(no, Extnodes[no].vmax);
}

/* Raise every node above particle i to its speed bound.  With stop_at_bounded, a node already holding
 * the bound ends the walk, since its ancestors hold it too; an insertion walks the whole chain instead,
 * because the node it joins may bound a speed its ancestors were never told of. */
/* A top-level node is shared with every rank: listed once for the flush.  The rest of a chain is raised
 * locally as well, so this rank's own walks see it before the exchange. */
static inline void list_pending_topnode(int no)
{
    if(!g_pending_topnode_list || !g_pending_topnode_stamp || !g_pending_topnode_cover || !g_pending_topnode_placed) {return;}
    const int t = no - All.TreeNodeIndexBase;
    if(t >= 0 && t < g_pending_topnode_cap && g_pending_topnode_stamp[t] != g_pending_stamp)
    {
        g_pending_topnode_stamp[t] = g_pending_stamp;
        g_pending_topnode_cover[t] = 0;
        g_pending_topnode_placed[t] = 0;
        g_pending_topnode_list[g_pending_topnode_n++] = no;
    }
}

static int raise_chain_motion_bound(int i, int stop_at_bounded)
{
    const MyFloat vmax = (MyFloat) particle_motion_speed_bound(i, P, CellP);
    int raised = 0;
    for(int no = Father[i]; no >= 0; no = Nodes[no].u.d.father)
    {
        const int bounded = (Extnodes[no].vmax >= vmax);
        if(bounded && stop_at_bounded) {break;}
        if(!bounded) {raise_node_motion_bound(no, vmax); raised = 1;}
        /* An insertion lists its top-level nodes whether or not they were raised here, so other ranks'
         * copies never depend on how an earlier local raise was published. */
        if(Nodes[no].u.d.bitflags & (1 << BITFLAG_TOPLEVEL)) {list_pending_topnode(no);}
    }
    return raised;
}

void gravity_note_motion_bound(const int *idx, int n)
{
    if(n <= 0 || !idx || !Father || !Nodes || !Extnodes) {return;}
    pending_topnodes_ensure();
    const ModeBHostTreeView *hv = mode_b_host_tree_view_if_ready();
    int any_changed = 0;
    if(hv && hv->father && hv->nodes) {
        const int *hfath = hv->father;
        const ModeBHostNode *hnodes = hv->nodes;
        const int hbase = hv->tree_base;
        const int hnum  = hv->num_nodes;
        const int max_slot = (NumPart < All.TreeParticleSlots) ? NumPart : All.TreeParticleSlots;
        /* Fast host-DRAM pre-filter: particles already bounded by their immediate parent
         * never touch HBM-placed Father[] or Extnodes[]. */
        std::vector<int> needs_raise;
        bool filter_ok = true;
        try {
#ifdef _OPENMP
            if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n)) {
                const int max_t = omp_get_max_threads();
                std::vector<std::vector<int>> thr_need((size_t) max_t);
                int oom = 0;
                #pragma omp parallel num_threads(max_t)
                {
                    const int tid = omp_get_thread_num();
                    std::vector<int> &loc = thr_need[(size_t) tid];
                    #pragma omp for schedule(static)
                    for(int k = 0; k < n; k++) {
                        if(__atomic_load_n(&oom, __ATOMIC_RELAXED)) {continue;}
                        const int i = idx[k];
                        if(i < 0 || i >= max_slot) {continue;}
                        const int no = hfath[i];
                        if(no < 0) {continue;}
                        const int off = no - hbase;
                        const double vmax = particle_motion_speed_bound(i, P, CellP);
                        if(off < 0 || off >= hnum || hnodes[off].vmax < vmax) {
                            try { loc.push_back(i); }
                            catch(const std::bad_alloc &) { __atomic_store_n(&oom, 1, __ATOMIC_RELAXED); }
                        }
                    }
                }
                if(oom) { filter_ok = false; }
                else {
                    size_t tot = 0;
                    for(int t = 0; t < max_t; t++) {tot += thr_need[(size_t) t].size();}
                    needs_raise.reserve(tot);
                    for(int t = 0; t < max_t; t++) {
                        needs_raise.insert(needs_raise.end(), thr_need[(size_t) t].begin(), thr_need[(size_t) t].end());
                    }
                }
            } else
#endif
            {
                for(int k = 0; k < n; k++) {
                    const int i = idx[k];
                    if(i < 0 || i >= max_slot) {continue;}
                    const int no = hfath[i];
                    if(no < 0) {continue;}
                    const int off = no - hbase;
                    const double vmax = particle_motion_speed_bound(i, P, CellP);
                    if(off < 0 || off >= hnum || hnodes[off].vmax < vmax) {needs_raise.push_back(i);}
                }
            }
        } catch(const std::bad_alloc &) {
            filter_ok = false;
        }
        if(filter_ok) {
            for(size_t k = 0; k < needs_raise.size(); k++) {
                if(raise_chain_motion_bound(needs_raise[k], 1)) {any_changed = 1;}
            }
            if(any_changed) {mode_b_tree_note_bound_change();}
            return;
        }
    }
    for(int k = 0; k < n; k++)
    {
        const int i = idx[k];
        /* Father[] covers the slots the standing tree was built for.  A particle inserted since then
         * was raised at its insertion and is reachable here once its creator re-sequences it under
         * NumPart; nothing changes its velocity in between. */
        if(i < 0 || i >= NumPart || i >= All.TreeParticleSlots) {continue;}
        if(raise_chain_motion_bound(i, 1)) {any_changed = 1;}
    }
    if(any_changed) {mode_b_tree_note_bound_change();}
}

/* A particle force_add_element_to_tree has just linked into the standing tree.  Its slot may lie past
 * NumPart until the creating routine re-sequences the particles, so it is admitted up to the tree's
 * particle slots.  Other ranks' copies of its top-level node receive the bound at the next flush. */
void gravity_note_inserted_motion_bound(int i)
{
    if(i < 0 || i >= All.TreeParticleSlots || !Father || !Nodes || !Extnodes) {return;}
    /* A gas-typed copy past the gas cells is a provisional type (star formation copies the gas element
     * and settles the type afterwards): its speed cannot be read yet, and its creator calls this again
     * once the type is final. */
    if(P[i].Type == 0 && i >= All.MaxPartGas) {return;}
    pending_topnodes_ensure();
    if(raise_chain_motion_bound(i, 0)) {mode_b_tree_note_bound_change();}
}

/* A particle relocated discontinuously in a standing tree -- spawned beside its parent, or a sink re-centred on its accreted mass or
 * moved toward its potential minimum -- can sit outside node boxes, which otherwise grow only with their members' motion. Widen every
 * box above each to hold it: the whole chain, since a widened box need not lie inside its father's. A node's centre is fixed between
 * builds and its length only grows, so a length that holds the particle now still holds it after any later drift, on this rank or on
 * another rank's copy of a top-level node. Continuous motion (drifts, the Hermite predictor and corrector) belongs to the speed bound,
 * not here. A new site that relocates a particle in a standing tree calls this too. Serial. */
/* Side length node `no` needs to hold particle i. The box serves both the neighbour walks and gravity, whose periodicity can differ
 * (GRAVITY_NOT_PERIODIC in a periodic box), so each axis takes the larger of the two distances. */
static double node_length_to_hold(int no, int i)
{
    double xtmp, ytmp, ztmp; (void) xtmp; (void) ytmp; (void) ztmp; /* scratch for the periodic macros */
    const double dx = P[i].Pos[0] - Nodes[no].center[0], dy = P[i].Pos[1] - Nodes[no].center[1], dz = P[i].Pos[2] - Nodes[no].center[2];
    const double ngb_x = NGB_PERIODIC_BOX_LONG_X(dx,dy,dz,-1);
    const double ngb_y = NGB_PERIODIC_BOX_LONG_Y(dx,dy,dz,-1);
    const double ngb_z = NGB_PERIODIC_BOX_LONG_Z(dx,dy,dz,-1);
    const double ax = DMAX(ngb_x, gravity_box_long_abs_x(dx,dy,dz,-1));
    const double ay = DMAX(ngb_y, gravity_box_long_abs_y(dx,dy,dz,-1));
    const double az = DMAX(ngb_z, gravity_box_long_abs_z(dx,dy,dz,-1));
    return 2. * DMAX(ax, DMAX(ay, az));
}

/* Top leaf `no` takes the node bound on every rank's copy from the next flush to the next build (the source-reach map). */
static inline void list_pending_placed_topnode(int no)
{
    pending_topnodes_ensure(); list_pending_topnode(no);
    const int t = no - All.TreeNodeIndexBase;
    if(g_pending_topnode_placed && t >= 0 && t < g_pending_topnode_cap) {g_pending_topnode_placed[t] = 1;}
}

void gravity_note_retyped(int i)
{
    if(i < 0 || i >= All.TreeParticleSlots || !force_tree_is_allocated() || !Father || !Nodes || !Extnodes) {return;}
    const int type = (int) P[i].Type;
    if(type < 0 || type >= 6) {return;}
    const MyFloat rad = (P[i].Mass > 0) ? (MyFloat) force_hmax_per_type_particle_radius(i) : (MyFloat) 0;
#if defined(ADAPTIVE_GRAVSOFT_FORALL)
    const int scalar_eligible = (P[i].Mass > 0);
    const MyFloat scalar_rad = scalar_eligible ? (MyFloat) DMIN(type == 0 ? P[i].KernelRadius : P[i].AGS_KernelRadius, All.MaxKernelRadius) : (MyFloat) 0;
#else
    const int scalar_eligible = (P[i].Mass > 0 && type == 0);
    const MyFloat scalar_rad = scalar_eligible ? (MyFloat) DMIN(P[i].KernelRadius, All.MaxKernelRadius) : (MyFloat) 0;
#endif
    int any_changed = 0, top_leaf_listed = 0;
    for(int no = Father[i]; no >= 0; no = Nodes[no].u.d.father)
    {
        int node_changed = 0;
        if(Extnodes[no].hmax_per_type[type] < rad) {Extnodes[no].hmax_per_type[type] = rad; node_changed = 1;}
        if(scalar_eligible && Extnodes[no].hmax < scalar_rad) {Extnodes[no].hmax = scalar_rad; node_changed = 1;}
        if(node_changed) {mode_b_host_tree_sync_node(no); any_changed = 1;}
        if(!top_leaf_listed && (Nodes[no].u.d.bitflags & (1 << BITFLAG_TOPLEVEL)))
        {
            top_leaf_listed = 1;
            list_pending_placed_topnode(no);
        }
    }
    if(any_changed) {mode_b_tree_note_bound_change();}
}

void gravity_note_set_positions(const int *idx, int n)
{
    if(n <= 0 || !idx || !force_tree_is_allocated() || !Father || !Nodes) {return;}
    int any_changed = 0;
    for(int k = 0; k < n; k++)
    {
        const int i = idx[k];
        if(i < 0 || i >= All.TreeParticleSlots) {continue;}
        int top_leaf_listed = 0;
        for(int no = Father[i]; no >= 0; no = Nodes[no].u.d.father)
        {
            /* Its top leaf is listed even if its box already holds it: the source-reach map's box of the leaf's members
               may not, so every rank's copy of that leaf takes the node bound from the flush to the next build.  Particles are
               placed only at the end of a step (sink_final_operations, the wind spawn), and no symmetric export runs between
               there and the flush at the next step's kick. */
            if(!top_leaf_listed && (Nodes[no].u.d.bitflags & (1 << BITFLAG_TOPLEVEL)))
            {
                top_leaf_listed = 1;
                list_pending_placed_topnode(no);
            }
            const double need = node_length_to_hold(no, i);
            if(Nodes[no].len >= need) {continue;}
            Nodes[no].len = (MyFloat) (need * (1. + 1.e-6)); /* slack for roundoff */
            force_soa_raise_len(no, Nodes[no].len);
            mode_b_host_tree_sync_node(no);
            any_changed = 1;
            if(Nodes[no].u.d.bitflags & (1 << BITFLAG_TOPLEVEL))
            {
                pending_topnodes_ensure(); list_pending_topnode(no);
                const int t = no - All.TreeNodeIndexBase;
                if(g_pending_topnode_cover && t >= 0 && t < g_pending_topnode_cap && g_pending_topnode_cover[t] < Nodes[no].len) {g_pending_topnode_cover[t] = Nodes[no].len;}
            }
        }
    }
    if(any_changed) {mode_b_tree_note_bound_change();}
}

/* A member's kernel length grows at particle_radius_growth_rate, which carries its dilation factor. That factor
 * is frozen anew when the particle is given a step (or woken), after force_update_hmax has folded the rate with
 * the old factor, and the particle drifts at the new rate from now on. So its nodes take the new rate now, before
 * anything drifts; other ranks' copies of the top-level tree receive it at the flush that follows, still before the drift, as raised speeds do. */
void gravity_note_radius_growth_rates(const int *idx, int n)
{
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    if(n <= 0 || !idx || !Father || !Nodes || !Extnodes) {return;}
    pending_topnodes_ensure();
#ifdef _OPENMP
    if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)n)) {
        const ModeBHostTreeView *hv = mode_b_host_tree_view_if_ready();
        const int *hfath = (hv && hv->father) ? hv->father : Father;
        const ModeBHostNode *hnodes = (hv && hv->nodes) ? hv->nodes : nullptr;
        const int hbase = hv ? hv->tree_base : 0;
        const int hnum  = hnodes ? hv->num_nodes : 0;
        const int max_t = omp_get_max_threads();
        std::vector<std::vector<int>> thr_sync;
        int sync_oom = 0;
        if(hv) {
            try { thr_sync.resize((size_t) max_t); } catch(const std::bad_alloc &) { sync_oom = 1; }
        }
        const int init_sync_oom = sync_oom;
        int bad_rate = 0, any_changed = 0;
        #pragma omp parallel num_threads(max_t) reduction(|:bad_rate,any_changed)
        {
            const int tid = omp_get_thread_num();
            std::vector<int> *loc_sync = (hv && !init_sync_oom && tid < (int) thr_sync.size()) ? &thr_sync[(size_t) tid] : nullptr;
            #pragma omp for schedule(static)
            for(int k = 0; k < n; k++)
            {
                const int i = idx[k];
                if(i < 0 || i >= NumPart || i >= All.TreeParticleSlots) {continue;}
                if(P[i].Mass <= 0 || !particle_radius_drifts_with_divergence_P(i, P)) {continue;}
                const double rate = particle_radius_growth_rate(i, P);
                if(!std::isfinite(rate)) {bad_rate |= 1; continue;}
                int no = hfath[i];
                if(no < 0) {continue;}
                if(hnodes) {
                    const int off0 = no - hbase;
                    if(off0 >= 0 && off0 < hnum && hnodes[off0].divVmax >= rate) {continue;}
                }
                for(; no >= 0; )
                {
                    /* Any thread that raises a node continues up its ancestor chain before the OMP barrier,
                     * so a thread observing divVmax >= rate can break safely and still preserve the ancestor invariant. */
                    if(!atomic_max_double(&Extnodes[no].divVmax, rate)) {break;}
                    any_changed |= 1;
                    if(loc_sync && !__atomic_load_n(&sync_oom, __ATOMIC_RELAXED)) {
                        try { loc_sync->push_back(no); }
                        catch(const std::bad_alloc &) { __atomic_store_n(&sync_oom, 1, __ATOMIC_RELAXED); }
                    }
                    const int off = no - hbase;
                    const unsigned int bf = (hnodes && off >= 0 && off < hnum) ? hnodes[off].bitflags : Nodes[no].u.d.bitflags;
                    if(bf & (1u << BITFLAG_TOPLEVEL))
                    {
                        #pragma omp critical(PendingTopnodeRadiusGrowth)
                        {
                            list_pending_topnode(no);
                        }
                    }
                    no = (hnodes && off >= 0 && off < hnum) ? hnodes[off].father : Nodes[no].u.d.father;
                }
            }
        }
        if(hv && any_changed) {
            if(sync_oom) {
                mode_b_host_tree_invalidate(false);
            } else {
                for(size_t t = 0; t < thr_sync.size(); t++) {
                    if(!thr_sync[t].empty()) {
                        mode_b_host_tree_sync_nodes(thr_sync[t].data(), (int) thr_sync[t].size());
                    }
                }
            }
        }
        if(any_changed) {mode_b_tree_note_bound_change();}
        if(bad_rate) {
            gizmo_request_controlled_stop(7741, "a particle has a non-finite radius growth rate, so its tree node bound cannot be updated",
                                          __FILE__, __LINE__, __FUNCTION__);
        }
        return;
    }
#endif
    int bad_rate = 0, any_changed = 0;
    for(int k = 0; k < n; k++)
    {
        const int i = idx[k];
        if(i < 0 || i >= NumPart || i >= All.TreeParticleSlots) {continue;}
        if(P[i].Mass <= 0 || !particle_radius_drifts_with_divergence_P(i, P)) {continue;}
        const MyFloat rate = (MyFloat) particle_radius_growth_rate(i, P);
        if(!std::isfinite((double) rate)) {bad_rate |= 1; continue;}
        for(int no = Father[i]; no >= 0; no = Nodes[no].u.d.father)
        {
            /* A node already bounding the rate has ancestors that do too. */
            if(Extnodes[no].divVmax >= rate) {break;}
            Extnodes[no].divVmax = rate;
            mode_b_host_tree_sync_node(no);
            any_changed = 1;
            if(Nodes[no].u.d.bitflags & (1 << BITFLAG_TOPLEVEL)) {list_pending_topnode(no);}
        }
    }
    if(any_changed) {mode_b_tree_note_bound_change();}
    if(bad_rate) {
        gizmo_request_controlled_stop(7741, "a particle has a non-finite radius growth rate, so its tree node bound cannot be updated",
                                      __FILE__, __LINE__, __FUNCTION__);
    }
#else
    (void) idx; (void) n;   /* without dilation the rate changes only with the divergence, which force_update_hmax folds */
#endif
}

void gravity_flush_pending_motion_bounds(void)
{
    /* Every rank enters, with or without pending nodes of its own. */
    if(!gizmo_controlled_stop_local_reason()) {pending_topnodes_ensure();}
    int *gathered = NULL, *counts = NULL, *offsets = NULL;
    if(NTask <= MB_INLINE_NTASK_MAX) {
        gathered = g_mb_gather_inline;
        counts = g_mb_counts_inline;
        offsets = g_mb_offsets_inline;
    } else if(g_mb_heap_ready_all) {
        gathered = g_mb_gather_heap;
        counts = g_mb_counts_heap;
        offsets = g_mb_offsets_heap;
    } else {
        /* Above MB_INLINE_NTASK_MAX ranks, reserve per-rank gather/count/offset buffers once collectively
         * so any host allocation failure drains cleanly through controlled stop before MPI_Allgather. */
        int buf_fail_local = (!pending_mb_buffers_ensure(&gathered, &counts, &offsets)) ? 1 : 0;
        int buf_fail_any = 0;
        MPI_Allreduce(&buf_fail_local, &buf_fail_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(buf_fail_any) {
            if(buf_fail_local) {
                gizmo_request_controlled_stop(7717,
                    "gravity_flush_pending_motion_bounds: host count-buffer allocation failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            gravity_clear_pending_motion_bounds();
            gizmo_exit_bad_stop_if_requested("kicks:after_motion_bounds");
            return;
        }
        g_mb_heap_ready_all = 1;
    }
    struct NodeBound {int node; int placed; MyFloat vmax; MyFloat cover; /* gravity_note_set_positions */
        MyFloat hmax; MyFloat hmax_per_type[6]; /* gravity_note_retyped */
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
        MyFloat divVmax;   /* gravity_note_radius_growth_rates */
#endif
    };
    int n_local = g_pending_topnode_n;
    const int local_stop = (gizmo_controlled_stop_local_reason() != NULL) ? 1 : 0;
    /* Compute this rank's Base-arena receive capacity (in NodeBound records) after reserving
     * mb_loc and 2 block slots, and piggyback both the controlled-stop bit and receive capacity
     * into the single existing MPI_Allgather so non-empty flushes pay zero extra collectives. */
    const size_t min_blk = gizmo_mymalloc_rounded_size(1);
    const size_t loc_bytes = gizmo_mymalloc_rounded_size((size_t)(n_local > 0 ? n_local : 1) * sizeof(struct NodeBound));
    int my_all_cap = 0;
    if(gizmo_alloc_fits_this_rank(loc_bytes, 2) && FreeBytes > loc_bytes) {
        const size_t rem = FreeBytes - loc_bytes;
        const size_t rem_aligned = rem - (rem % min_blk);
        if(rem_aligned >= min_blk) {
            const size_t max_rec = rem_aligned / sizeof(struct NodeBound);
            my_all_cap = (max_rec > (size_t)INT_MAX) ? INT_MAX : (int)max_rec;
        }
    }
    int msg[2] = { local_stop ? -(n_local + 1) : n_local, my_all_cap };
    MPI_Allgather(msg, 2, MPI_INT, gathered, 2, MPI_INT, MPI_COMM_WORLD);
    long long total_ll = 0;
    int any_stop = 0;
    int min_all_cap = INT_MAX;
    for(int ta = 0; ta < NTask; ta++) {
        int c = gathered[2 * ta];
        const int cap = gathered[2 * ta + 1];
        if(c < 0) {any_stop = 1; c = -c - 1;}
        counts[ta] = c;
        total_ll += (long long) c;
        if(cap < min_all_cap) {min_all_cap = cap;}
    }
    if(any_stop) {
        gravity_clear_pending_motion_bounds();
        gizmo_exit_bad_stop_if_requested("kicks:after_motion_bounds");
        return;
    }
    if(total_ll > 0)
    {
        if(total_ll > (long long)min_all_cap) {
            if(total_ll > (long long)my_all_cap) {
                gizmo_request_controlled_stop(7717,
                    "gravity_flush_pending_motion_bounds: insufficient Base arena for motion-bounds exchange",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            gravity_clear_pending_motion_bounds();
            gizmo_exit_bad_stop_if_requested("kicks:after_motion_bounds");
            return;
        }
        const int total = (int)total_ll;
        struct NodeBound *loc = (struct NodeBound *) mymalloc("mb_loc", (size_t)(n_local > 0 ? n_local : 1) * sizeof(struct NodeBound));
        struct NodeBound *all = (struct NodeBound *) mymalloc("mb_all", (size_t)total * sizeof(struct NodeBound));
        for(int k = 0; k < n_local; k++)
        {
            const int lno = g_pending_topnode_list[k];
            loc[k].node = lno; loc[k].placed = (int) g_pending_topnode_placed[lno - All.TreeNodeIndexBase]; loc[k].vmax = Extnodes[lno].vmax;
            loc[k].cover = g_pending_topnode_cover[lno - All.TreeNodeIndexBase];
            loc[k].hmax = Extnodes[lno].hmax;
            for(int b = 0; b < 6; b++) {loc[k].hmax_per_type[b] = Extnodes[lno].hmax_per_type[b];}
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
            loc[k].divVmax = Extnodes[lno].divVmax;
#endif
        }
        offsets[0] = 0;
        for(int ta = 1; ta < NTask; ta++) {offsets[ta] = offsets[ta - 1] + counts[ta - 1];}
        gizmo_mpi_allgatherv_typed(loc, n_local, all, counts, offsets, sizeof(struct NodeBound), MPI_COMM_WORLD);
        const ModeBTopleafMap &topleaf_map = mode_b_topleaf_map_current();
        int any_changed = 0;
        for(int r = 0; r < total; r++)
        {
            int no = all[r].node;
            /* The record names a top-level node, which every rank holds at the
             * same index; validated rather than trusted, as the kick exchange does. */
            if(!(no >= All.TreeNodeIndexBase && no - All.TreeNodeIndexBase < NTopnodes)) {continue;}
            /* a particle was placed in this top leaf (gravity_note_set_positions) */
            if(all[r].placed) {source_reach_map_mark_stale(topleaf_map.topleaf_of(no, All.TreeNodeIndexBase));}
            /* the same centre on every rank, so the length that holds the placed particle holds it in this copy too */
            if(Nodes[no].len < all[r].cover) {Nodes[no].len = all[r].cover; force_soa_raise_len(no, Nodes[no].len); mode_b_host_tree_sync_node(no); any_changed = 1;}
            const MyFloat vmax = all[r].vmax;
            const int check_hmax = all[r].placed;
            while(no >= 0)
            {
                int raised_hmax = 0;
                if(check_hmax)
                {
                    if(Extnodes[no].hmax < all[r].hmax) {Extnodes[no].hmax = all[r].hmax; raised_hmax = 1;}
                    for(int b = 0; b < 6; b++)
                    {
                        if(Extnodes[no].hmax_per_type[b] < all[r].hmax_per_type[b]) {Extnodes[no].hmax_per_type[b] = all[r].hmax_per_type[b]; raised_hmax = 1;}
                    }
                    if(raised_hmax) {mode_b_host_tree_sync_node(no); any_changed = 1;}
                }
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
                const int vmax_bounded = (Extnodes[no].vmax >= vmax), divv_bounded = (Extnodes[no].divVmax >= all[r].divVmax);
                if(vmax_bounded && divv_bounded && !raised_hmax) {break;}
                if(!vmax_bounded) {raise_node_motion_bound(no, vmax); any_changed = 1;}
                if(!divv_bounded) {Extnodes[no].divVmax = all[r].divVmax; mode_b_host_tree_sync_node(no); any_changed = 1;}
#else
                if(Extnodes[no].vmax >= vmax && !raised_hmax) {break;}
                if(Extnodes[no].vmax < vmax) {raise_node_motion_bound(no, vmax); any_changed = 1;}
#endif
                no = Nodes[no].u.d.father;
            }
        }
        if(any_changed) {mode_b_tree_note_bound_change();}
        myfree(all); myfree(loc);
    }
    gravity_clear_pending_motion_bounds();
}

void force_finish_kick_nodes(void)
{
  int i, no, ta, totDomainNumChanged;
  int *counts, *offset_dp;

  /* share the momentum-data of the pseudo-particles accross CPUs */

  counts = (int *) mymalloc("counts", sizeof(int) * NTask);
  offset_dp = (int *) mymalloc("offset_dp", sizeof(int) * NTask);

  /* Exchange per-rank changed-node counts FIRST (all ranks participate in this
   * collective), so a globally-empty update can early-out BEFORE any local
   * payload malloc/pack, the packed Allgatherv, and the apply loop. When
   * totDomainNumChanged==0 every rank's payload is empty, so all that work is
   * mathematically a no-op; the early-out is exact, and symmetric across ranks
   * (totDomainNumChanged is the same global sum on every rank). */
  MPI_Allgather(&DomainNumChanged, 1, MPI_INT, counts, 1, MPI_INT, MPI_COMM_WORLD);

  for(ta = 0, totDomainNumChanged = 0; ta < NTask; ta++)
    totDomainNumChanged += counts[ta];


  if(totDomainNumChanged == 0)
    {   /* no rank changed a top-level node: nothing to pack/exchange/apply */
      myfree(offset_dp);
      myfree(counts);
      return;
    }

  /* Packed single-Allgatherv path: pack each changed node's fields into one
   * contiguous record and exchange in ONE collective instead of 2-5 separate
   * field Allgathervs (fewer collective latencies / skew-absorption points).
   * Field-equivalent apply. */
  {
    struct DomainKickPacked *rec_loc = (struct DomainKickPacked *)
        mymalloc("fut_rec_loc", DomainNumChanged * sizeof(struct DomainKickPacked));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(DomainNumChanged >= 1024)
#endif
    for(i = 0; i < DomainNumChanged; i++)
      {
        const int no_i = DomainList[i];
        rec_loc[i].node = no_i;
        rec_loc[i].kick.dp[0] = Extnodes[no_i].dp[0];
        rec_loc[i].kick.dp[1] = Extnodes[no_i].dp[1];
        rec_loc[i].kick.dp[2] = Extnodes[no_i].dp[2];
#ifdef RT_SEPARATELY_TRACK_LUMPOS
        rec_loc[i].kick.rt_dp[0] = Extnodes[no_i].rt_source_lum_dp[0];
        rec_loc[i].kick.rt_dp[1] = Extnodes[no_i].rt_source_lum_dp[1];
        rec_loc[i].kick.rt_dp[2] = Extnodes[no_i].rt_source_lum_dp[2];
#endif
#ifdef DM_SCALARFIELD_SCREENING
        rec_loc[i].kick.dp_dm[0] = Extnodes[no_i].dp_dm[0];
        rec_loc[i].kick.dp_dm[1] = Extnodes[no_i].dp_dm[1];
        rec_loc[i].kick.dp_dm[2] = Extnodes[no_i].dp_dm[2];
#endif
#ifdef SINK_NODE_MOTION_TRACKED
        for(int k = 0; k < 3; k++) {rec_loc[i].kick.sink_dp[k] = Extnodes[no_i].sink_dp[k];}
#endif
        rec_loc[i].kick.vmax = Extnodes[no_i].vmax;
      }
    /* element offsets for the fixed-size records */
    offset_dp[0] = 0;
    for(ta = 1; ta < NTask; ta++)
      offset_dp[ta] = offset_dp[ta - 1] + counts[ta - 1];
    PRINT_STATUS(" ..exchanged kick momenta for %d top-level nodes out of %d", totDomainNumChanged, NTopleaves);
    struct DomainKickPacked *rec_all = (struct DomainKickPacked *)
        mymalloc("fut_rec_all", (size_t) totDomainNumChanged * sizeof(struct DomainKickPacked));
    gizmo_mpi_allgatherv_typed(rec_loc, DomainNumChanged,
                               rec_all, counts, offset_dp,
                               sizeof(struct DomainKickPacked), MPI_COMM_WORLD);
    /* Apply every rank's records to this rank's copy of the top-level tree. A
     * node's total is its own records plus everything its children received, so
     * each record is added once at its own node and the sums are carried upward
     * in a single sweep -- rather than each record walking its whole chain to
     * the root, which repeats the shared upper part of the chain once per
     * record. Every node reached here is top-level (force_flag_localnodes marks
     * the entire ancestor chain of each top leaf), and the top-level tree is
     * built parent-first from the tree's node index base, so descending node
     * index orders children before their parents. */
    int *uniq = (int *) mymalloc("fut_uniq", (NTopnodes > 0 ? NTopnodes : 1) * sizeof(int));
    /* Slot of a node in uniq[], indexed by the node's offset within the
     * top-level tree. Entries for nodes this call did not reach are never read
     * -- marked_top_level_slot() is the only reader and it range-checks first --
     * so the array needs no initialization. */
    int *node_slot = (int *) mymalloc("fut_node_slot", (NTopnodes > 0 ? NTopnodes : 1) * sizeof(int));
    int nuniq = 0;

    if(!kick_top_shadow_prepare())
      {
        /* Controlled stop already requested above; clean up mymalloc LIFO and return safely. */
        myfree(node_slot);
        myfree(uniq);
        myfree(rec_all);
        myfree(rec_loc);
        myfree(offset_dp);
        myfree(counts);
        return;
      }
    const int base = All.TreeNodeIndexBase;
    g_kick_top_flag_gen++;
    if(g_kick_top_flag_gen == 0u)
      {
        std::fill(g_kick_top_flag.begin(), g_kick_top_flag.end(), 0u);
        g_kick_top_flag_gen = 1u;
      }
    const unsigned int flag_gen  = g_kick_top_flag_gen;
    const unsigned int valid_gen = g_kick_top_valid_gen;
    int *top_father            = g_kick_top_father.data();
    unsigned char *top_depends = g_kick_top_depends.data();
    unsigned int *top_valid    = g_kick_top_valid.data();
    unsigned int *top_flag     = g_kick_top_flag.data();

    for(i = 0; i < totDomainNumChanged; i++)
      {
        /* every node is range-checked BEFORE it is used to read anything: the
         * record comes from another rank, and the chain above it is followed
         * through father links */
        no = rec_all[i].node;
        if(!top_level_node_in_range(no)) {report_node_out_of_top_level_range(no); rec_all[i].node = -1; continue;}
        kick_top_shadow_fetch(no - base, base, valid_gen, top_father, top_depends, top_valid);
        if(top_depends[no - base])
          no = top_father[no - base];   /* already applied to this node by the local kick */
        rec_all[i].node = no;          /* resolved once here; the scatter below reuses it */
        while(no >= 0)
          {
            if(!top_level_node_in_range(no))
              {   /* the chain left the top-level tree: stop walking it, and stop the run */
                report_node_out_of_top_level_range(no);
                break;
              }
            const int idx = no - base;
            if(top_flag[idx] == flag_gen) {break;}   /* this call already took the rest of the chain */
            kick_top_shadow_fetch(idx, base, valid_gen, top_father, top_depends, top_valid);
            top_flag[idx] = flag_gen;
            uniq[nuniq++] = no;
            no = top_father[idx];
          }
      }

    /* Top-level node indices lie densely in [TreeNodeIndexBase, TreeNodeIndexBase + NTopnodes).
     * When a substantial fraction of the top tree was touched, a linear reverse scan over Flag
     * produces uniq[] in exact descending order in O(NTopnodes) instead of O(nuniq log nuniq)
     * comparison sorting; tiny-N steps keep std::sort so work stays O(N_active). */
    if(NTopnodes > 0 && (long long) nuniq * 8 >= (long long) NTopnodes)
      {
        int out = 0;
        for(int idx = NTopnodes - 1; idx >= 0; idx--)
          {
            if(top_flag[idx] == flag_gen) {uniq[out++] = base + idx;}
          }
        nuniq = out;
      }
    else
      {
        std::sort(uniq, uniq + nuniq, [](int a, int b) {return a > b;});
      }

    struct TopNodeKick *acc = (struct TopNodeKick *)
        mymalloc("fut_acc", (nuniq > 0 ? nuniq : 1) * sizeof(struct TopNodeKick));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(nuniq >= 2048)
#endif
    for(int k = 0; k < nuniq; k++) {node_slot[uniq[k] - base] = k; acc[k] = {};}

    for(i = 0; i < totDomainNumChanged; i++)
      {
        const int slot = marked_top_level_slot(node_slot, rec_all[i].node);
        if(slot >= 0) {kick_accumulate(acc[slot], rec_all[i].kick);}
      }

    /* Propagate child sums into ancestor accumulators in descending node-index
     * (children-before-parent) order first, so the subsequent per-node drift,
     * Extnodes/Nodes update, and SoA mirror update touch completely distinct
     * nodes and can run in parallel (on GPU when large, or host threads when small). */
    for(int k = 0; k < nuniq; k++)
      {
        const int father_slot = marked_top_level_slot(node_slot, top_father[uniq[k] - base]);
        if(father_slot >= 0) {kick_accumulate(acc[father_slot], acc[k]);}
      }

    if(!gpu_force_finish_kick_apply(uniq, acc, nuniq, All.Ti_Current))
      {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(nuniq >= 256)
#endif
        for(int k = 0; k < nuniq; k++)
          {
            const int nk = uniq[k];
            force_drift_node(nk, All.Ti_Current);
            Extnodes[nk].dp[0] += acc[k].dp[0];
            Extnodes[nk].dp[1] += acc[k].dp[1];
            Extnodes[nk].dp[2] += acc[k].dp[2];
#ifdef RT_SEPARATELY_TRACK_LUMPOS
            Extnodes[nk].rt_source_lum_dp[0] += acc[k].rt_dp[0];
            Extnodes[nk].rt_source_lum_dp[1] += acc[k].rt_dp[1];
            Extnodes[nk].rt_source_lum_dp[2] += acc[k].rt_dp[2];
#endif
#ifdef DM_SCALARFIELD_SCREENING
            Extnodes[nk].dp_dm[0] += acc[k].dp_dm[0];
            Extnodes[nk].dp_dm[1] += acc[k].dp_dm[1];
            Extnodes[nk].dp_dm[2] += acc[k].dp_dm[2];
#endif
#ifdef SINK_NODE_MOTION_TRACKED
            for(int d = 0; d < 3; d++) {Extnodes[nk].sink_dp[d] += acc[k].sink_dp[d];}
#endif
            if(Extnodes[nk].vmax < acc[k].vmax)
              Extnodes[nk].vmax = acc[k].vmax;
            /* The MERGED cross-rank value, not this rank's contribution: this site runs on
               BOTH kick routes (gpu_force_update.cc:279 calls it too), so it is where the
               top-level set gets its final answer. */
            force_soa_mark_kick(nk, Extnodes[nk].vmax);
            Nodes[nk].u.d.bitflags |= (1 << BITFLAG_NODEHASBEENKICKED);
            Extnodes[nk].Ti_lastkicked = All.Ti_Current;
          }
        mode_b_host_tree_sync_nodes(uniq, nuniq);
      }

    myfree(acc);
    myfree(node_slot);
    myfree(uniq);
    myfree(rec_all);
    myfree(rec_loc);
  }
  myfree(offset_dp);
  myfree(counts);
}



void force_drift_node(int no, integertime time1)
{
  /* Acquire-load: if another thread already drifted this node to time1, we both
   * skip AND observe its published geometry (paired with the release store below). */
  if(time1 == tree_node_ti_current_acquire(no))
    return;

  /* A kicked node was brought current when its kick was added, so its pending momentum
     describes motion from exactly its own time onward. */
  const int kicked = (Nodes[no].u.d.bitflags & (1 << BITFLAG_NODEHASBEENKICKED)) ? 1 : 0;
  if(kicked && Extnodes[no].Ti_lastkicked != Nodes[no].Ti_current)
    {
      printf("Task=%d Extnodes[no].Ti_lastkicked=%lld  Nodes[no].Ti_current=%lld\n",ThisTask, (long long)Extnodes[no].Ti_lastkicked, (long long)Nodes[no].Ti_current);
      printf("inconsistency in drift node\n"); fflush(stdout); endrun(90001007); return;   /* graceful: skip node drift; bad-stop drains at the next gravity-walk poll */
    }

  /* The arithmetic is the shared node-motion unit (gravtree_moment_kernel.h), the same one the
     device sweep runs. */
  const node_motion_in_arrays node = {Nodes, Extnodes, no};
  if(kicked)
    {
      node_motion_fold_kick(node);
      Nodes[no].u.d.bitflags &= (~(1 << BITFLAG_NODEHASBEENKICKED));
    }

    const double dt_drift = get_drift_factor(Nodes[no].Ti_current, time1, no, 1);
    /* The widening and the kernel-length growth run on the undilated clock: vmax bounds each
       member's motion per unit undilated interval, carrying that member's own dilation, and each
       member's kernel length grows over its own dilated interval, so the node's dilated clock
       (right for its centre of mass) would under-grow both for a member less dilated than the
       node.  The same interval when no dilation is active. */
    const double dt_widen = get_drift_factor_undilated(Nodes[no].Ti_current, time1);

    node_motion_advance(node, dt_drift, dt_widen);
    if(node_hmax_drift(Extnodes[no], dt_widen, (double)All.MaxKernelRadius))
      {
        printf("Task=%d node %d: its kernel-length bounds could not be grown (divVmax=%g over dt=%g); set to the ceiling\n", ThisTask, no, (double)Extnodes[no].divVmax, dt_widen);
        fflush(stdout); endrun(90000103);
      }

    /* Record that this rank has now drifted at least one node to time1 without
     * updating that node's device SoA mirror. Relaxed: every caller passes
     * All.Ti_Current, so concurrent writers store the same value, and the only reader
     * is the device sweep's invariant check, which runs between phases. Written only
     * when it changes: threads drifting at once would otherwise keep taking this one
     * cache line from each other to store the value it already holds. */
    if(__atomic_load_n(&host_lazy_drift_ti, __ATOMIC_RELAXED) != time1) {__atomic_store_n(&host_lazy_drift_ti, time1, __ATOMIC_RELAXED);}

    /* Release store: publishes Ti_current after all geometry/Extnodes writes so a
     * threaded walk's acquire-load fast path sees fresh Ti => fresh geometry. */
    force_drift_node_publish_current(no, time1);

    /* This call ADVANCED this node without writing its device mirror -- reaching
     * here means exactly that, because the acquire-load at the top returns early
     * for a node already at time1. Record it so the mirror can be repaired for the
     * O(Ndirty) set instead of by sweeping the whole tree.
     *
     * Claimed AFTER the release publish above, so the geometry this claim refers
     * to is already published when a repair observes it. One site, not seven: all
     * seven callers funnel through here, and a future eighth is covered without
     * anyone remembering. */
    gpu_node_dirty_claim(no);
    mode_b_host_tree_sync_node(no);

}


/* The locks of tree_node_bring_current (force_node_drift_sync.h): one per group of nodes, chosen by the node's
 * index, each on its own cache line.  Consecutive indices -- a parent and its first child, neighbouring subtrees --
 * fall on different locks.  A lock is held only for one node's drift, never two at once, and force_drift_node
 * takes no other lock, so they cannot deadlock. */
enum { TREE_NODE_DRIFT_LOCKS = 1024 };   /* a power of two */
struct alignas(64) tree_node_drift_lock { int held; };
static struct tree_node_drift_lock tree_node_drift_locks[TREE_NODE_DRIFT_LOCKS];

void tree_node_bring_current_locked(int no, integertime time1)
{
  int *held = &tree_node_drift_locks[(unsigned int) no & (TREE_NODE_DRIFT_LOCKS - 1)].held;
  while(__atomic_exchange_n(held, 1, __ATOMIC_ACQUIRE)) {while(__atomic_load_n(held, __ATOMIC_RELAXED)) {}}
  /* Re-check under the lock: another thread may have drifted this node since the caller looked. */
  if(tree_node_ti_current_acquire(no) != time1) {force_drift_node(no, time1);}
  __atomic_store_n(held, 0, __ATOMIC_RELEASE);
}





/* The local part of force_update_hmax on the host: drift the active chains, raise their bands, and list in DomainList the
 * changed top-level nodes and the top leaves of members the source-reach map no longer covers. */
static void force_update_hmax_local_host(const ModeBTopleafMap **topleaf_map_out)
{
  DomainList = (int *) mymalloc("DomainList", NTopleaves * sizeof(int));

  /* Phase 1: drift all ancestor nodes in parallel using the striped per-node lock
   * helper (tree_node_ti_current_acquire + tree_node_bring_current_locked).
   * Mode B per-type bands now cover every type's leaf-policy-selectable radius
   * (gas via KernelRadius+ForceSoftening; non-gas adds AGS_KernelRadius when defined),
   * so non-gas particles must reach this update path in every build, not only
   * ADAPTIVE_GRAVSOFT_FORALL ones. Scalar Extnodes[no].hmax retains its legacy
   * semantics; it is only grown for the AGS-tracked path below. */
  const int n_act_hmax = (int) ActiveParticleList.size();
  if(n_act_hmax == 0) {
      *topleaf_map_out = &mode_b_topleaf_map_current();
      return;
  }
  /* With a lazy host tree, keep the two ancestor walks on the host and fetch
   * the radii + divVel in one pass over the HBM particles (down to n >= 64 on
   * device-resident storage so tiny/medium steps avoid C2C reads of Particle_DivVel). */
  std::unique_ptr<GpuHmaxParticle[]> staged_particles;
  const GpuHmaxParticle *particles = nullptr;
  const bool hbm_default_hmax =
      (All.GPUParticleLoopOffloadMinCount < 0 && All.GPUElementOffloadMinCount < 0 && n_act_hmax >= 1024);
  const bool want_hmax_gather =
      gpu_domain_takes(n_act_hmax) ||
      (gizmo_particle_storage_is_device_resident() && !gizmo_gpu_is_host_backend() && hbm_default_hmax);
  if(want_hmax_gather)
    {
      staged_particles.reset(new(std::nothrow) GpuHmaxParticle[n_act_hmax]);
      if(staged_particles && gpu_hmax_gather_particles(staged_particles.get(), n_act_hmax))
        {particles = staged_particles.get();}
    }
  int shadow_n = 0;
  const auto *walk_shadow = particles ? nullptr : host_walk_shadow_ptr(&shadow_n);
  const ModeBHostTreeView *hv = mode_b_host_tree_view_if_ready();
  const int *hfath = (hv && hv->father) ? hv->father : Father;
  const ModeBHostNode *hnodes = (hv && hv->nodes) ? hv->nodes : nullptr;
  const int hbase = hv ? hv->tree_base : 0;
  const int hnum  = hnodes ? hv->num_nodes : 0;
#ifdef _OPENMP
  const int hmax_chunk = gizmo_omp_particle_chunk((long long) n_act_hmax);
  const int hmax_thr = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n_act_hmax);
#pragma omp parallel for schedule(dynamic, hmax_chunk) if(hmax_thr)
#endif
  for (int idx = 0; idx < n_act_hmax; idx++)
  {
    const int i = ActiveParticleList[idx];
    const auto *leaf = host_walk_shadow_mode_b_leaf(walk_shadow, shadow_n, i);
    if(particles ? particles[idx].type >= 0 : (leaf ? leaf->Mass : P[i].Mass) > 0)
      {
        int pno = hfath[i];
        while(pno >= 0)
        {
            const int off = pno - hbase;
            if(hnodes && off >= 0 && off < hnum) {
                if(hnodes[off].ti_current == (long long) All.Ti_Current) {break;}
                if(tree_node_ti_current_acquire(pno) == All.Ti_Current) {break;}
                tree_node_bring_current_locked(pno, All.Ti_Current);
                pno = hnodes[off].father;
            } else {
                if(tree_node_ti_current_acquire(pno) == All.Ti_Current) {break;}
                tree_node_bring_current_locked(pno, All.Ti_Current);
                pno = Nodes[pno].u.d.father;
            }
        }
      }
  }
  /* Phase 2: update hmax/divVmax/per-type bands with atomics (parallel). */
  const ModeBTopleafMap &topleaf_map = mode_b_topleaf_map_current();   /* also brings the source-reach map to now */
  *topleaf_map_out = &topleaf_map;
  int hmax_max_t = 1;
#ifdef _OPENMP
  if(hmax_thr) {hmax_max_t = omp_get_max_threads(); if(hmax_max_t < 1) {hmax_max_t = 1;}}
#endif
  std::vector<std::vector<int>> hmax_thr_sync;
  int hmax_sync_oom = 0;
  if(hv) {
      try { hmax_thr_sync.resize((size_t) hmax_max_t); } catch(const std::bad_alloc &) { hmax_sync_oom = 1; }
  }
  const int init_hmax_oom = hmax_sync_oom;
#ifdef _OPENMP
#pragma omp parallel if(hmax_thr) num_threads(hmax_max_t)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    if(hmax_thr) {tid = omp_get_thread_num();}
#endif
    std::vector<int> *loc_sync = (hv && !init_hmax_oom && tid < (int) hmax_thr_sync.size()) ? &hmax_thr_sync[(size_t) tid] : nullptr;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, hmax_chunk)
#endif
    for (int idx = 0; idx < n_act_hmax; idx++)
    {
      int i = ActiveParticleList[idx];
      const auto *leaf = host_walk_shadow_mode_b_leaf(walk_shadow, shadow_n, i, MODE_B_RADIUS_ALL_SOURCES);
      if(particles ? particles[idx].type >= 0 : (leaf ? leaf->Mass : P[i].Mass) > 0)
        {
          int no = hfath[i];

          /* Mode B per-type band: conservative across every leaf-policy-selectable
           * source. Helper covers KernelRadius / ForceSoftening / AGS_KernelRadius
           * (when defined) uniformly per type. */
          const int per_type_band = particles ? particles[idx].type : (leaf ? leaf->Type : (int)P[i].Type);
          const double max_radius = All.MaxKernelRadius;
          double per_type_htmp;
          if(particles) {per_type_htmp = particles[idx].radius;}
          else if(leaf) {
              double kr = leaf->KernelRadius;
              if(kr > max_radius) {kr = max_radius;}
              double ags = 0;
#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
              ags = leaf->AgsKernelRadius;
              if(ags > max_radius) {ags = max_radius;}
#endif
              per_type_htmp = nlr_symmetric_radius_from_fields(per_type_band, kr, ags, leaf->Softening,
                                                              MODE_B_RADIUS_ALL_SOURCES);
          } else {per_type_htmp = force_hmax_per_type_particle_radius(i);}

          /* Scalar `hmax` eligibility (legacy semantics): non-AGS-FORALL builds -> gas only;
           * AGS-FORALL builds -> any Mass>0 type. */
#if defined(ADAPTIVE_GRAVSOFT_FORALL)
          const int scalar_eligible = 1;
#else
          const int scalar_eligible = (per_type_band == 0);
#endif
          bool divv_eligible;
          if(particles) {divv_eligible = particles[idx].growth_eligible;}
          else if(leaf) {
              /* The AGS softening flag records ags_density_solves_for_P. Gas and grains
               * also drift their kernel radii, independently of the AGS solve. */
              divv_eligible = per_type_band == 0 || (leaf->Flags & HOST_WALK_SHADOW_FLAG_FORCE_SOFT_MISMATCH);
#ifdef GRAIN_FLUID
              divv_eligible = divv_eligible || ((1u << per_type_band) & GRAIN_PTYPES);
#endif
          } else {divv_eligible = particle_radius_drifts_with_divergence_P(i, P);}
          const double divVel = divv_eligible
              ? (particles ? particles[idx].growth : particle_radius_growth_rate(i, P)) : 0.;

          double htmp = 0;
          if(particles) {htmp = particles[idx].scalar_radius;}
          else if(scalar_eligible)
            {
#if defined(ADAPTIVE_GRAVSOFT_FORALL)
              const double radius = per_type_band == 0
                  ? (leaf ? leaf->KernelRadius : (double)P[i].KernelRadius)
                  : (leaf ? leaf->AgsKernelRadius : P[i].AGS_KernelRadius);
#else
              const double radius = leaf ? leaf->KernelRadius : (double)P[i].KernelRadius;
#endif
              htmp = DMIN(radius, max_radius);
            }
          if(hnodes && no >= 0) {
              const int off0 = no - hbase;
              if(off0 >= 0 && off0 < hnum) {
                  const ModeBHostNode &hn0 = hnodes[off0];
                  if(hn0.hmax_per_type[per_type_band] >= per_type_htmp &&
                     (!scalar_eligible || hn0.hmax >= htmp) &&
                     (!divv_eligible || hn0.divVmax >= divVel)) {
                      no = -1;
                  }
              }
          }
          while(no >= 0)
          {
              /* A walk climbs only while it raises something; one that stops here found a value at least its own,
                 and the thread that put it there carries it up the same chain. */
              const int per_type_grew = atomic_max_double(&Extnodes[no].hmax_per_type[per_type_band], per_type_htmp);
              int scalar_grew = scalar_eligible ? atomic_max_double(&Extnodes[no].hmax, htmp) : 0;
              if(divv_eligible && atomic_max_double(&Extnodes[no].divVmax, divVel))
              {
                  scalar_grew = 1;   /* a divVmax rise alone joins the cross-rank exchange like any other */
              }
              if(scalar_grew || per_type_grew)
              {
                  gpu_node_dirty_claim(no);   /* its mirror is repaired like a drifted node's, also when it was already current */
                  if(loc_sync && !__atomic_load_n(&hmax_sync_oom, __ATOMIC_RELAXED)) {
                      try { loc_sync->push_back(no); }
                      catch(const std::bad_alloc &) { __atomic_store_n(&hmax_sync_oom, 1, __ATOMIC_RELAXED); }
                  }
                  const int off = no - hbase;
                  const unsigned int bf = (hnodes && off >= 0 && off < hnum) ? hnodes[off].bitflags : Nodes[no].u.d.bitflags;
                  if(bf & (1u << BITFLAG_TOPLEVEL))
                  {
                      #pragma omp critical(DomainListAppendHmax)
                      {
                          if(Extnodes[no].Flag != GlobFlag)
                          {
                              Extnodes[no].Flag = GlobFlag;
                              DomainList[DomainNumChanged++] = no;
                          }
                      }
                      break;
                  }
              }
              else
                  break;

              const int off = no - hbase;
              no = (hnodes && off >= 0 && off < hnum) ? hnodes[off].father : Nodes[no].u.d.father;
          }
          /* The source-reach map compares the new radius with the one it was built with (O(1)); a leaf whose member outgrew it is
             shipped stale like a band that grew. */
          if(!source_reach_map_member_covered(i, per_type_htmp, divv_eligible ? divVel : 0.0))
          {
          int leaf_node = hfath[i];
          while(leaf_node >= 0) {
              const int loff = leaf_node - hbase;
              if(hnodes && loff >= 0 && loff < hnum) {
                  if(hnodes[loff].bitflags & (1u << BITFLAG_TOPLEVEL)) {break;}
                  leaf_node = hnodes[loff].father;
              } else {
                  if(Nodes[leaf_node].u.d.bitflags & (1 << BITFLAG_TOPLEVEL)) {break;}
                  leaf_node = Nodes[leaf_node].u.d.father;
              }
          }
          if(leaf_node >= 0 && source_reach_map_mark_stale(topleaf_map.topleaf_of(leaf_node, All.TreeNodeIndexBase)))
          {
              #pragma omp critical(DomainListAppendHmax)
              {
                  if(Extnodes[leaf_node].Flag != GlobFlag)
                  {
                      Extnodes[leaf_node].Flag = GlobFlag;
                      DomainList[DomainNumChanged++] = leaf_node;
                  }
              }
          }
          }
        }
    }
  }
  if(hv) {
      if(hmax_sync_oom) {
          mode_b_host_tree_invalidate(false);
      } else {
          for(size_t t = 0; t < hmax_thr_sync.size(); t++) {
              if(!hmax_thr_sync[t].empty()) {
                  mode_b_host_tree_sync_nodes(hmax_thr_sync[t].data(), (int) hmax_thr_sync[t].size(), false);
              }
          }
      }
  }
}

/* The local part of force_update_hmax on the device (gpu_force_update_hmax_local), with the source-reach-map test on
 * the host over the records the device wrote: the test reads only the map and the record (never P[] or a node), and it
 * runs for every member, since a member can outgrow the map's radius for it without raising any node's band (another
 * member already holds a larger one).  0 = done; 1 = not taken, nothing changed. */
static int force_update_hmax_local_device(const ModeBTopleafMap **topleaf_map_out)
{
  const ModeBTopleafMap &topleaf_map = mode_b_topleaf_map_current();   /* also brings the source-reach map to now */
  *topleaf_map_out = &topleaf_map;
  const int test_members = source_reach_map_tests_members();
  std::vector<struct gpu_hmax_reach_record> records;
  if(test_members)
  {
    try {records.resize(ActiveParticleList.size());}
    catch(const std::bad_alloc &) {return 1;}
  }
  if(gpu_force_update_hmax_local(test_members ? records.data() : NULL) != 0) {return 1;}
  const long long n_records = (long long) records.size();
  const int record_chunk = gizmo_omp_particle_chunk(n_records);
  if(n_records == 0) {return 0;}
  #pragma omp parallel for schedule(dynamic, record_chunk) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_records))
  for(long long idx = 0; idx < n_records; idx++)
  {
    const struct gpu_hmax_reach_record &r = records[idx];
    if(!r.valid || source_reach_map_member_covered(ActiveParticleList[idx], r.reach, r.growth)) {continue;}
    if(r.leaf_node >= 0 && source_reach_map_mark_stale(topleaf_map.topleaf_of(r.leaf_node, All.TreeNodeIndexBase)))
    {
      #pragma omp critical(DomainListAppendHmax)
      {
        if(Extnodes[r.leaf_node].Flag != GlobFlag && DomainNumChanged < NTopleaves)
        {
          Extnodes[r.leaf_node].Flag = GlobFlag;
          DomainList[DomainNumChanged++] = r.leaf_node;
        }
      }
    }
  }
  return 0;
}

/* Where the local part runs: on the device unless the build has none or the coming step is below the size the device
 * update is worth (TreeUpdateHostBelowActive, or GPU_OFFLOAD_PARTICLE_LOOP when HBM-in-place particles decouple
 * hmaxupdate from the host-tree INT_MAX default). */
static int force_update_hmax_on_device(void)
{
  if(!gpu_force_update_hmax_available()) {return 0;}
  const long long n_act = (long long) ActiveParticleList.size();
  if(n_act == 0) {return 0;}
#if !(defined(GPU_TREE_PASSES_ON_DEVICE) && GPU_TREE_PASSES_ON_DEVICE)
  /* Avoid preparing the device reach records for a lazy tree the device path cannot raise. */
  if(!gpu_gravity_tree_nodes_current_at(All.Ti_Current)) {return 0;}
  if(gizmo_particle_storage_device_reads_in_place() && g_tree_update_host_below_default_intmax && All.TreeUpdateHostBelowActive == INT_MAX)
  {
    return gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n_act) ? 1 : 0;
  }
#endif
  return !(All.TreeUpdateHostBelowActive > 0 && n_act < All.TreeUpdateHostBelowActive);
}

/*! This function updates the hmax-values in tree nodes that hold gas cells. These values are needed to find all neighbors in the
 *  hydro-force computation.  Since the KernelRadius-values are potentially changed in the fluid-density computation, force_update_hmax() should be carried
 *  out just before the hydrodynamical forces are computed, i.e. after density(). */
void force_update_hmax(void)
{
  int i, no, ta, totDomainNumChanged;
  int *counts, *offset_list;
  /* Per-changed-topleaf packed exchange record: node index + reach-map-stale
   * flag + scalar hmax + divVmax + the 6 Mode-B per-type bands. Packing the
   * node index alongside the fields turns two MPI_Allgatherv collectives into
   * one and keeps natural 8-byte alignment (72 bytes/record). */
  struct DomainHmaxPacked
  {
    int node;
    int reach_map_stale;
    MyFloat hmax;
    MyFloat divVmax;
    MyFloat hmax_per_type[6];
  };

  GlobFlag++;

  DomainNumChanged = 0;

  const ModeBTopleafMap *topleaf_map_p = NULL;
  const int try_device = force_update_hmax_on_device();
  const int on_device = try_device && (force_update_hmax_local_device(&topleaf_map_p) == 0);
  if(!on_device)
  {
    if(try_device) {GlobFlag++;}   /* the device attempt that was not taken may have stamped nodes with the value in force */
    DomainNumChanged = 0;
    force_update_hmax_local_host(&topleaf_map_p);
  }
  const ModeBTopleafMap &topleaf_map = *topleaf_map_p;

  /* share the hmax-data of the pseudo-particles accross CPUs */

  counts = (int *) mymalloc("counts", sizeof(int) * NTask);
  offset_list = (int *) mymalloc("offset_list", sizeof(int) * NTask);

  MPI_Allgather(&DomainNumChanged, 1, MPI_INT, counts, 1, MPI_INT, MPI_COMM_WORLD);

  for(ta = 0, totDomainNumChanged = 0, offset_list[0] = 0; ta < NTask; ta++)
    {
      totDomainNumChanged += counts[ta];
      if(ta > 0)
        offset_list[ta] = offset_list[ta - 1] + counts[ta - 1];
    }

  PRINT_STATUS(" ..Hmax exchange: %d topleaves out of %d", totDomainNumChanged, NTopleaves);
  if(totDomainNumChanged > 0)
    {
      struct DomainHmaxPacked *rec_loc = (struct DomainHmaxPacked *)
          mymalloc("domainHmax_loc", (size_t)(DomainNumChanged > 0 ? DomainNumChanged : 1) * sizeof(struct DomainHmaxPacked));
      for(i = 0; i < DomainNumChanged; i++)
        {
          no = DomainList[i];
          rec_loc[i].node            = no;
          rec_loc[i].reach_map_stale = source_reach_map_is_stale(topleaf_map.topleaf_of(no, All.TreeNodeIndexBase)) ? 1 : 0;
          rec_loc[i].hmax            = Extnodes[no].hmax;
          rec_loc[i].divVmax         = Extnodes[no].divVmax;
          for(int t = 0; t < 6; t++)
            rec_loc[i].hmax_per_type[t] = Extnodes[no].hmax_per_type[t];
        }

      struct DomainHmaxPacked *rec_all = (struct DomainHmaxPacked *)
          mymalloc("domainHmax_all", (size_t) totDomainNumChanged * sizeof(struct DomainHmaxPacked));

      gizmo_mpi_allgatherv_typed(rec_loc, DomainNumChanged,
                                 rec_all, counts, offset_list,
                                 sizeof(struct DomainHmaxPacked), MPI_COMM_WORLD);

      /* Two-phase OpenMP remote top-tree climb (mirrors force_update_hmax_local_host):
       * Phase 1 brings every ancestor along changed topleaf chains to All.Ti_Current
       * via tree_node_bring_current_locked; Phase 2 propagates hmax/divVmax/per-type
       * bands upward via atomic_max_double + gpu_node_dirty_claim, collecting raised
       * nodes per thread for post-barrier ModeBHostTreeView sync. */
      const ModeBHostTreeView *hv_rem = mode_b_host_tree_view_if_ready();
      int rem_max_t = 1;
#ifdef _OPENMP
      const int rem_thr = (totDomainNumChanged >= 256) ? 1 : 0;
      if(rem_thr) {rem_max_t = omp_get_max_threads(); if(rem_max_t < 1) {rem_max_t = 1;}}
#pragma omp parallel for schedule(dynamic, 64) if(rem_thr)
#endif
      for(int idx = 0; idx < totDomainNumChanged; idx++)
        {
          int pno = rec_all[idx].node;
          if(rec_all[idx].reach_map_stale) {source_reach_map_mark_stale(topleaf_map.topleaf_of(pno, All.TreeNodeIndexBase));}
          if(Nodes[pno].u.d.bitflags & (1 << BITFLAG_DEPENDS_ON_LOCAL_ELEMENT)) {pno = Nodes[pno].u.d.father;}
          while(pno >= 0)
            {
              if(tree_node_ti_current_acquire(pno) == All.Ti_Current) {break;}
              tree_node_bring_current_locked(pno, All.Ti_Current);
              pno = Nodes[pno].u.d.father;
            }
        }
      std::vector<std::vector<int>> rem_thr_sync;
      int rem_sync_oom = 0;
      if(hv_rem) {
          try { rem_thr_sync.resize((size_t) rem_max_t); } catch(const std::bad_alloc &) { rem_sync_oom = 1; }
      }
      const int init_rem_oom = rem_sync_oom;
#ifdef _OPENMP
#pragma omp parallel if(rem_thr) num_threads(rem_max_t)
#endif
      {
        int tid = 0;
#ifdef _OPENMP
        if(rem_thr) {tid = omp_get_thread_num();}
#endif
        std::vector<int> *loc_sync = (hv_rem && !init_rem_oom && tid < (int) rem_thr_sync.size()) ? &rem_thr_sync[(size_t) tid] : nullptr;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
        for(int idx = 0; idx < totDomainNumChanged; idx++)
          {
            int pno = rec_all[idx].node;
            if(Nodes[pno].u.d.bitflags & (1 << BITFLAG_DEPENDS_ON_LOCAL_ELEMENT)) {pno = Nodes[pno].u.d.father;} /* to avoid that the hmax is updated twice */

            while(pno >= 0)
              {
                /* Grow scalar hmax/divVmax + every per-type band; keep walking ancestors
                 * while ANY of the 8 fields grew (a remote update that only grows one
                 * per-type band must still propagate up the tree, just like scalar hmax). */
                int any_grew = 0;
                if(atomic_max_double(&Extnodes[pno].hmax, rec_all[idx].hmax))       {any_grew = 1;}
                if(atomic_max_double(&Extnodes[pno].divVmax, rec_all[idx].divVmax)) {any_grew = 1;}
                for(int t = 0; t < 6; t++)
                  {
                    if(atomic_max_double(&Extnodes[pno].hmax_per_type[t], rec_all[idx].hmax_per_type[t])) {any_grew = 1;}
                  }
                if(!any_grew) {break;}
                gpu_node_dirty_claim(pno);   /* its mirror is repaired like a drifted node's, also when it was already current */
                if(loc_sync && !__atomic_load_n(&rem_sync_oom, __ATOMIC_RELAXED)) {
                    try { loc_sync->push_back(pno); }
                    catch(const std::bad_alloc &) { __atomic_store_n(&rem_sync_oom, 1, __ATOMIC_RELAXED); }
                }

                pno = Nodes[pno].u.d.father;
              }
          }
      }
      if(hv_rem) {
          if(rem_sync_oom) {
              mode_b_host_tree_invalidate(false);
          } else {
              for(size_t t = 0; t < rem_thr_sync.size(); t++) {
                  if(!rem_thr_sync[t].empty()) {
                      mode_b_host_tree_sync_nodes(rem_thr_sync[t].data(), (int) rem_thr_sync[t].size(), false);
                  }
              }
          }
      }

      myfree(rec_all);
      myfree(rec_loc);
    }
  myfree(offset_list);
  myfree(counts);
  if(on_device) {gpu_force_update_hmax_release();} else {myfree(DomainList);}

  mode_b_tree_note_bound_change();
  force_bump_hmax_refresh_generation();   /* ancestor boxes re-drifted + per-type bands re-seeded */
  cpu_charge(CPU_TREEHMAXUPDATE, measure_time());
}
