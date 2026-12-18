/* gpu_force_update.cc
 *
 * GPU replacement for force_update_tree().
 * Propagates per-particle momentum kicks (P[i].dp) through the tree via three
 * GPU-accelerated stages + host-side MPI:
 *
 *   Stage 1  bring current the nodes the kick will touch: the chains above the
 *            kicked elements (claim pass + gpu_device_node_list_bring_current), or every
 *            node (gpu_force_drift_nodes) when the update is a large fraction of
 *            the rank (TreeUpdateFullSweep_ActiveFraction).
 *   Stage 2  gpu_force_kick_kernel      — per-active-particle Father-chain walk;
 *                                         atomic-accumulates dp into Extnodes[no].dp,
 *                                         atomic-maxes vmax, sets NODEHASBEENKICKED,
 *                                         fills UVM DomainList buffer.
 *   Stage 3  force_finish_kick_nodes()  — unchanged CPU code; does MPI Allgatherv
 *                                         of changed domain nodes and applies received
 *                                         kicks to ancestor chain (all UVM, CPU-safe).
 *
 * RT_SEPARATELY_TRACK_LUMPOS: rt_get_source_luminosity() is not GPU-callable;
 * rt_source_lum_dp is pre-computed on host into a UVM buffer before kernel launch.
 * DM_SCALARFIELD_SCREENING: dp_dm is computed in-kernel (Type != 0 check).
 *
 * DomainList is allocated as SharedSpace (UVM) so the GPU kernel writes and
 * force_finish_kick_nodes reads without copies.  The global DomainList pointer
 * is temporarily redirected to the UVM buffer for the duration of the call.
 *
 * P[i].dp zeroing: the kick kernel zeros Pp[i].dp for every active particle
 * it walks.  The arena is P itself on every build, so no host pass follows.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
#include <string.h>
#include <cstring>
#include <math.h>
#include <algorithm>
#include <memory>
#include <vector>

#include <Kokkos_Core.hpp>
#include <Kokkos_Sort.hpp>

#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/gpu_error_check.h"
#include "../mesh/mode_b_local_walker.h"
#include "../system/gpu_particles_arena.h"
#include "gpu_gravity_tree.h"
#include "gpu_topology_finalize.h"      /* gizmo_gpu_place_shared */
#include "../mesh/ghost_writeback.h"   /* ghost_get_num_local: the rank's own element count */
#include "forcetree.h"
#include "pm_highres_region.h"          /* pmforce_is_particle_high_res + compute_force_softening_kernel_radius_P SSOT */
#include "../core/timestep_functions.h"   /* dilation, for the motion bound; particle_radius_growth_rate */
#include "../domain/domain_cost_functions.h" /* domain_gas_work_weight_core for fused GPU timestep work record */
#include "ags_functions.h"                /* particle_radius_drifts_with_divergence_P */
#include "../mesh/nlr_radius_policy.h"    /* force_hmax_per_type_radius */
#include "../declarations/gpu_dispatch_templates.h"   /* gizmo_gpu_default_space_is_host */


/* Atomic max for MyFloat via 64-bit CAS (MyFloat = double in GIZMO typedefs). */
static_assert(sizeof(MyFloat) == sizeof(uint64_t),
              "gpu_atomic_max_float: MyFloat must be 64-bit");
/* Atomic max for MyGravFloat, the SoA mirror's type.
 *
 * ⛔ gpu_atomic_max_myfloat below CANNOT be reused on soa->vmax: it static_asserts
 * MyFloat is 64-bit and does a 64-bit CAS, while MyGravFloat is `float` under
 * GRAVITY_MIXED_PRECISION (typedefs.h:46) and `double` otherwise. The
 * mismatch is invisible in the default build and breaks only in that config, which
 * is exactly the kind of trap a single-config test never finds.
 *
 * Kokkos::atomic_max is used where it exists for the type; the CAS loop is the
 * portable fallback and is correct for both widths because it compares in the
 * VALUE domain, not the bit domain (vmax >= 0 always -- it is a running max of
 * |velocity| -- so no negative-float ordering hazard arises). */
KOKKOS_INLINE_FUNCTION static void
gpu_atomic_max_gravfloat(MyGravFloat* addr, MyGravFloat val)
{
    MyGravFloat old = *addr;
    while(val > old) {
        const MyGravFloat prev = Kokkos::atomic_compare_exchange(addr, old, val);
        if(prev == old) {break;}
        old = prev;
    }
}

KOKKOS_INLINE_FUNCTION static void
gpu_atomic_max_myfloat(MyFloat* addr, MyFloat val)
{
    uint64_t val_bits, old_bits;
    memcpy(&val_bits, &val, sizeof(MyFloat));
    MyFloat old = *addr;
    while(val > old) {
        memcpy(&old_bits, &old, sizeof(MyFloat));
        uint64_t prev = Kokkos::atomic_compare_exchange(
            reinterpret_cast<uint64_t*>(addr), old_bits, val_bits);
        if(prev == old_bits) break;
        memcpy(&old, &prev, sizeof(MyFloat));
    }
}

/* Persistent grow-only SharedSpace scratch for gpu_force_update_tree(), avoiding
 * per-call hipMallocManaged/hipFree stream syncs across hundreds of kick steps.
 * Released before Kokkos::finalize() via gpu_force_update_release(). */
static char  *g_force_update_scratch     = NULL;
static size_t g_force_update_scratch_cap = 0;
static char  *g_finish_kick_dev_buf      = NULL;
static size_t g_finish_kick_dev_cap      = 0;
static constexpr size_t GIZMO_FORCE_UPDATE_RETAIN_CAP = 32ULL * 1024ULL * 1024ULL;

extern "C" void gpu_force_update_hmax_scratch_release(void);
extern "C" void gpu_hmax_gather_release(void);
extern "C" int  gpu_pm_pool_trim_if_idle(void);

extern "C" int gpu_force_update_backend_is_device(void)
{
    return gizmo_gpu_default_space_is_host() ? 0 : 1;
}

void gpu_force_update_release(void)
{
    if(g_force_update_scratch) {
        Kokkos::fence();
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_force_update_scratch);
        g_force_update_scratch = NULL;
        g_force_update_scratch_cap = 0;
    }
    if(g_finish_kick_dev_buf) {
        Kokkos::fence();
        gizmo_gpu_free_device(g_finish_kick_dev_buf);
        g_finish_kick_dev_buf = NULL;
        g_finish_kick_dev_cap = 0;
    }
    gpu_force_update_hmax_scratch_release();
    gpu_hmax_gather_release();
    (void) gpu_pm_pool_trim_if_idle();
}

extern "C" int gpu_force_finish_kick_apply(const int *uniq_host, const struct TopNodeKick *acc_host,
                                           int nuniq, integertime ti_now)
{
    /* Respect the host-only default (INT_MAX on GPU builds with host-resident AoS trees);
     * finite user thresholds still compare unique top-level node count against 2048 below. */
    if(All.TreeUpdateHostBelowActive == INT_MAX) {return 0;}
    if(gizmo_gpu_default_space_is_host() || nuniq < 2048 || !uniq_host || !acc_host
       || !Nodes || !Extnodes || !gpu_gravity_tree_valid()) {
        return 0;
    }
    /* Stay coherent with the host lazy-drift contract: if host already drifted nodes
     * lazily at ti_now on a non-certified tree, keep this apply on the host path. */
    if(!gpu_gravity_tree_nodes_current_at(ti_now) && (force_host_lazy_drift_ti() == ti_now)) {
        return 0;
    }
    GIZMO_GPU_ENSURE_ALL_FRESH();

    const size_t uniq_bytes = (size_t) nuniq * sizeof(int);
    const size_t acc_off    = (uniq_bytes + 15ULL) & ~15ULL;
    const size_t acc_bytes  = (size_t) nuniq * sizeof(struct TopNodeKick);
    const size_t need_bytes = acc_off + acc_bytes;

    char *dev_buf = NULL;
    bool transient = false;
    if(need_bytes <= g_finish_kick_dev_cap && g_finish_kick_dev_buf) {
        dev_buf = g_finish_kick_dev_buf;
    } else {
        if(g_finish_kick_dev_buf) {
            gizmo_gpu_free_device(g_finish_kick_dev_buf);
            g_finish_kick_dev_buf = NULL;
            g_finish_kick_dev_cap = 0;
        }
        if(need_bytes <= GIZMO_FORCE_UPDATE_RETAIN_CAP) {
            dev_buf = (char *) gizmo_gpu_alloc_device(need_bytes, "finish_kick_apply_dev");
            if(dev_buf) {
                g_finish_kick_dev_buf = dev_buf;
                g_finish_kick_dev_cap = need_bytes;
            }
        } else {
            dev_buf = (char *) gizmo_gpu_alloc_device(need_bytes, "finish_kick_apply_dev");
            transient = (dev_buf != NULL);
        }
    }
    if(!dev_buf) {return 0;}

    int *d_uniq = (int *) dev_buf;
    struct TopNodeKick *d_acc = (struct TopNodeKick *) (dev_buf + acc_off);
    if(!gizmo_gpu_copy_to_device_staged(d_uniq, uniq_host, uniq_bytes)
       || !gizmo_gpu_copy_to_device_staged(d_acc, acc_host, acc_bytes)) {
        if(transient) {gizmo_gpu_free_device(dev_buf);}
        return 0;
    }

    if(!gpu_gravity_tree_nodes_current_at(ti_now)) {
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
        /* gpu_device_node_list_bring_current() reads list[i] on host when zoom dilation is enabled. */
        int *shared_uniq = (int *) gizmo_gpu_alloc_shared(uniq_bytes, "finish_kick_uniq_shared");
        if(!shared_uniq) {
            if(transient) {gizmo_gpu_free_device(dev_buf);}
            return 0;
        }
        memcpy(shared_uniq, uniq_host, uniq_bytes);
        const int bring_rc = gpu_device_node_list_bring_current(shared_uniq, nuniq, All.TreeNodeIndexBase,
                                                                gpu_gravity_tree_capacity(), ti_now);
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(shared_uniq);
        if(bring_rc != 0) {
            if(transient) {gizmo_gpu_free_device(dev_buf);}
            return 0;
        }
#else
        if(gpu_device_node_list_bring_current(d_uniq, nuniq, All.TreeNodeIndexBase,
                                              gpu_gravity_tree_capacity(), ti_now) != 0) {
            if(transient) {gizmo_gpu_free_device(dev_buf);}
            return 0;
        }
#endif
    }

    struct NODE *No = Nodes;
    struct extNODE *Ex = Extnodes;
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    MyGravFloat *soa_vmax = (soa && soa->vmax) ? soa->vmax : NULL;
    unsigned int *soa_bitflags = (soa && soa->bitflags) ? soa->bitflags : NULL;
    const int tree_base = All.TreeNodeIndexBase;
    const int soa_cap = gpu_gravity_tree_capacity();
    const unsigned int kick_bit = (1u << BITFLAG_NODEHASBEENKICKED);

    Kokkos::parallel_for("gpu_force_finish_kick_apply", nuniq, KOKKOS_LAMBDA(int k) {
        const int nk = d_uniq[k];
        const struct TopNodeKick ak = d_acc[k];
        Ex[nk].dp[0] += ak.dp[0];
        Ex[nk].dp[1] += ak.dp[1];
        Ex[nk].dp[2] += ak.dp[2];
#ifdef RT_SEPARATELY_TRACK_LUMPOS
        Ex[nk].rt_source_lum_dp[0] += ak.rt_dp[0];
        Ex[nk].rt_source_lum_dp[1] += ak.rt_dp[1];
        Ex[nk].rt_source_lum_dp[2] += ak.rt_dp[2];
#endif
#ifdef DM_SCALARFIELD_SCREENING
        Ex[nk].dp_dm[0] += ak.dp_dm[0];
        Ex[nk].dp_dm[1] += ak.dp_dm[1];
        Ex[nk].dp_dm[2] += ak.dp_dm[2];
#endif
#ifdef SINK_NODE_MOTION_TRACKED
        for(int d = 0; d < 3; d++) {Ex[nk].sink_dp[d] += ak.sink_dp[d];}
#endif
        MyFloat vmax_new = Ex[nk].vmax;
        if(vmax_new < ak.vmax) {
            vmax_new = ak.vmax;
            Ex[nk].vmax = vmax_new;
        }
        const int slot = nk - tree_base;
        if(slot >= 0 && slot < soa_cap) {
            if(soa_vmax && soa_vmax[slot] < (MyGravFloat) vmax_new) {soa_vmax[slot] = (MyGravFloat) vmax_new;}
            if(soa_bitflags && (soa_bitflags[slot] & kick_bit) == 0u) {soa_bitflags[slot] |= kick_bit;}
        }
        No[nk].u.d.bitflags |= (int) kick_bit;
        Ex[nk].Ti_lastkicked = ti_now;
    });
    Kokkos::fence("gpu_force_finish_kick_apply");
    gizmo_gpu_check_last_error("gpu_force_finish_kick_apply", nuniq);
    mode_b_host_tree_sync_nodes_from_device(d_uniq, nuniq, uniq_host);
    if(transient) {gizmo_gpu_free_device(dev_buf);}
    return 1;
}

/* Raise *addr to val if val is larger; 1 if it did.  The host's atomic_max_double, on the device. */
KOKKOS_INLINE_FUNCTION static int
gpu_atomic_raise_myfloat(MyFloat* addr, MyFloat val)
{
    uint64_t val_bits, old_bits;
    memcpy(&val_bits, &val, sizeof(MyFloat));
    MyFloat old = *addr;
    while(val > old) {
        memcpy(&old_bits, &old, sizeof(MyFloat));
        const uint64_t prev = Kokkos::atomic_compare_exchange(reinterpret_cast<uint64_t*>(addr), old_bits, val_bits);
        if(prev == old_bits) {return 1;}
        memcpy(&old, &prev, sizeof(MyFloat));
    }
    return 0;
}

/* =========================================================================
 * gpu_force_update_tree — drop-in GPU replacement for force_update_tree().
 * ========================================================================= */
extern "C" void gpu_force_update_tree(void)
{
    GIZMO_GPU_ENSURE_ALL_FRESH();

    PRINT_STATUS("Kick-subroutine will prepare for dynamic update of tree (GPU)");

    GlobFlag++;
    DomainNumChanged = 0;

    /* One shared-space allocation carved into every buffer this call needs, rather
     * than one allocation per buffer: on a unified-memory device each allocation
     * carries page-registration cost, so the count matters more than the size.
     * Sized from the active list before the drift, since the drift only ever
     * shrinks how much of it is used. The widest type is placed first so the
     * following integer regions stay naturally aligned. */
    const int ntop = (NTopleaves > 0) ? NTopleaves : 1;
    const int n_active_cap = (int) ActiveParticleList.size();
    const int n_active_alloc = (n_active_cap > 0) ? n_active_cap : 1;
    const integertime ti_now = gizmo_host_ti_current();

    /* Stage 1 has two forms.  The kick below touches only the chains of parent nodes above the
     * elements whose kicks it propagates, so only those nodes have to be current before it runs:
     * bringing exactly them current costs O(chains), where sweeping every node costs O(tree) on
     * every call however few elements are active.  The full sweep is still taken when this rank's
     * update is a large fraction of its elements: then the chains reach much of the tree anyway,
     * and a full sweep also certifies the whole tree current for the walks that follow, which
     * otherwise each bring current whatever they open.  The fraction takes the larger of the
     * kicks propagated here (the step just closed) and the coming step's count, because the first
     * sizes this call's work and the second the work of the walks that would use the certificate.
     * A tree already current at this time (built at it, or swept) needs neither.
     *
     * The chain form also brings every top-level node current.  The top tree is shared with the
     * other ranks: after the kick, force_finish_kick_nodes adds their changes to it and drifts
     * each node it touches on the host.  A host drift at this time would mark the step as one in
     * which the host has advanced nodes, which turns the device sweep and the device receiver walk
     * away for the rest of it; with the whole top tree already current, those drifts do nothing. */
    const int tree_current = gpu_gravity_tree_nodes_current_at(ti_now) ? 1 : 0;
    const int n_local_elements = ghost_get_num_local();
    const long long n_update = (n_active_cap > NumForceUpdateAtSyncPoint) ? (long long) n_active_cap : (long long) NumForceUpdateAtSyncPoint;
    const double update_fraction = (double) n_update / (double) ((n_local_elements > 0) ? n_local_elements : 1);
    const int bring_chains_only = (!tree_current && update_fraction < All.TreeUpdateFullSweep_ActiveFraction) ? 1 : 0;
    /* The claim list: each node is claimed at most once, so it can never need more than the
     * local node count; below that it is sized from the active count times a depth that ordinary
     * trees stay under.  That depth is not a bound -- a longer chain overflows the list, which is
     * detected and answered by the full sweep -- so it decides only how often the cheap form is
     * used, never whether the result is right. */
    const size_t claim_depth = 48;
    const int n_top = bring_chains_only ? NTopnodes : 0;
    size_t claim_cap = 0;
    if(bring_chains_only) {
        const size_t by_chains = (size_t) n_active_cap * claim_depth + (size_t) n_top;
        claim_cap = (by_chains < (size_t) Numnodestree) ? by_chains : (size_t) Numnodestree;
    }
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    const size_t rt_bytes = (size_t) n_active_alloc * 3 * sizeof(MyDouble);
#else
    const size_t rt_bytes = 0;
#endif
    /* flags: claim cursor, claim overflow, a kicked node found not current,
     * vmax-raised cursor, vmax-raised overflow; then the claim list, vmax list,
     * and the top-level node indices it starts from. Size vmax_cap independently
     * of bring_chains_only so full-sweep and already-current kicks still record
     * every raised Extnodes[].vmax into ModeBHostTreeView. */
    size_t vmax_cap = 0;
    if(mode_b_host_tree_view_if_ready() != nullptr && Numnodestree > 0) {
        const size_t by_chains = (size_t) n_active_cap * claim_depth + (size_t) NTopnodes;
        vmax_cap = (by_chains < (size_t) Numnodestree) ? by_chains : (size_t) Numnodestree;
        if(vmax_cap == 0) { vmax_cap = 1; }
    }
    const size_t int_bytes = ((size_t) ntop + 1 + (size_t) n_active_alloc + 5 + claim_cap + vmax_cap + (size_t) n_top) * sizeof(int);
    const size_t want_bytes = rt_bytes + int_bytes;
    char *scratch_dev = NULL;
    bool scratch_transient = false;
    if(want_bytes <= g_force_update_scratch_cap && g_force_update_scratch != NULL) {
        scratch_dev = g_force_update_scratch;
    } else {
        /* Release any undersized cached buffer before allocating its replacement or an
         * oversized transient buffer so peak HBM never holds both simultaneously. */
        const size_t prev_cap = g_force_update_scratch_cap;
        if(g_force_update_scratch != NULL) {
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_force_update_scratch);
            g_force_update_scratch = NULL;
            g_force_update_scratch_cap = 0;
        }
        if(want_bytes <= GIZMO_FORCE_UPDATE_RETAIN_CAP) {
            size_t grow = prev_cap;
            while(grow < want_bytes) { grow = (grow > 0) ? (grow * 2) : want_bytes; }
            if(grow > GIZMO_FORCE_UPDATE_RETAIN_CAP) { grow = GIZMO_FORCE_UPDATE_RETAIN_CAP; }
            char *nb = (char *) gizmo_gpu_alloc_shared(grow, "force_update_scratch");
            if(!nb && grow > want_bytes) {
                grow = want_bytes;
                nb = (char *) gizmo_gpu_alloc_shared(grow, "force_update_scratch");
            }
            if(nb) {
                g_force_update_scratch = nb;
                g_force_update_scratch_cap = grow;
                scratch_dev = nb;
            }
        } else {
            /* Large one-off step above the retain cap: allocate transiently so HBM is not pinned. */
            scratch_dev = (char *) gizmo_gpu_alloc_shared(want_bytes, "force_update_scratch");
            scratch_transient = (scratch_dev != NULL);
        }
    }
    /* Refused scratch is handled the way a failed node drift already is below:
     * this rank reports zero changed nodes and still enters the all-rank
     * exchange, which is legal -- force_finish_kick_nodes only reads
     * DomainList on ranks whose own count is nonzero. */
    const bool scratch_ok = (scratch_dev != NULL);
    if(!scratch_ok) {
        char msg[256];
        snprintf(msg, sizeof(msg),
                 "tree-force update: could not stage %d active particles and %d domain "
                 "slots (%.1f MB); the tree forces are not refreshed",
                 n_active_cap, ntop, (double)(rt_bytes + int_bytes) / (1024.0 * 1024.0));
        gizmo_request_controlled_stop(7732, msg, __FILE__, __LINE__, __FUNCTION__);
    }
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    MyDouble *rt_lum_dp_dev = (MyDouble *) scratch_dev;
#endif
    /* Offset only a base that exists: advancing a refused (NULL) base is undefined,
     * and a compiler may read it as proof the base is non-NULL and drop the
     * scratch_ok guards below. Refused scratch leaves these NULL, which no path
     * reads -- !scratch_ok forces num_active to 0 and exits through finish_mpi.
     * They are still declared here, ahead of that goto, which may not jump over
     * an initialization. */
    int *domain_list_dev  = scratch_ok ? (int *) (scratch_dev + rt_bytes) : NULL;
    int *domain_count_dev = scratch_ok ? domain_list_dev + ntop : NULL;
    int *active_dev       = scratch_ok ? domain_count_dev + 1 : NULL;
    int *flags_dev        = scratch_ok ? active_dev + n_active_alloc : NULL;
    int *claim_list_dev   = scratch_ok ? flags_dev + 5 : NULL;
    int *vmax_raised_dev  = (scratch_ok && vmax_cap > 0) ? (claim_list_dev + claim_cap) : NULL;
    int *top_nodes_dev    = scratch_ok ? (claim_list_dev + claim_cap + vmax_cap) : NULL;

    if(scratch_ok) {
        domain_count_dev[0] = 0;
        flags_dev[0] = flags_dev[1] = flags_dev[2] = flags_dev[3] = flags_dev[4] = 0;
        DomainList = domain_list_dev;   /* redirect global ptr to UVM buffer */
        /* Copy active-particle index list into its slice of the scratch buffer. */
        if(n_active_cap > 0) {memcpy(active_dev, ActiveParticleList.data(), n_active_cap * sizeof(int));}
        if(n_top > 0) {memcpy(top_nodes_dev, TopNodeNodeIndex, n_top * sizeof(int));}
    }

    /* Re-acquire particles arena (invalidated at end of gpu_gravtree_walk_primary).
     * On UVM systems this is a same-pointer re-registration (cheap). */
    gpu_particles_arena_set_site("gpu_force_update_domainlist");
    gpu_particles_arena_acquire(NumPart, P, CellP);

    /* Stage 1: bring the nodes the kick will touch current at Ti_Current -- the kick chains alone,
     * or every node (see the choice above).  Uses an out-of-line host accessor for the host-side
     * Ti_Current read. */
    /* Soft bad-stop on node-drift failure: flag it, then route through the
     * existing num_active<=0 -> finish_mpi path. This keeps the failing rank on
     * the SAME all-rank force_finish_kick_nodes() Allgatherv as its peers
     * (collective-symmetric, no deadlock), skips the update kernel on stale/
     * un-drifted node state, and drains at the next phase-boundary poll -- with
     * NO MPI_Abort. (A direct `goto finish_mpi` from here is ill-formed: it would
     * jump over the t_fut_drift_nodes initialization, which finish_mpi uses.) */
    int drift_rc = 0;
    if(scratch_ok && !tree_current) {
        if(bring_chains_only) {
            /* Claim each chain node once.  The lane that stamps a node first lists it and goes on
             * upward; a lane reaching a node already stamped stops, since the node and everything
             * above it is the stamper's.  The lanes past the active elements each claim one
             * top-level node the same way, so the top tree joins the list without duplicates.  A
             * fresh stamp value, so no earlier use of the flag can read as a claim, and the kick
             * below takes another for its own top-level claims. */
            GlobFlag++;
            const int gclaim = GlobFlag;
            const int claim_cap_i = (int) claim_cap;
            int            *Fa = Father;
            struct NODE    *No = Nodes;
            struct extNODE *Ex = Extnodes;
            int *claim_cursor = flags_dev, *claim_overflow = flags_dev + 1, *claim_list = claim_list_dev;
            const int *act = active_dev, *top = top_nodes_dev;
            const int n_chains = n_active_cap;
            Kokkos::parallel_for("gpu_force_claim_kick_chains", n_active_cap + n_top, KOKKOS_LAMBDA(const int idx) {
                if(idx >= n_chains) {
                    const int no = top[idx - n_chains];
                    if(no < 0 || Kokkos::atomic_exchange(&Ex[no].Flag, gclaim) == gclaim) {return;}
                    const int slot = Kokkos::atomic_fetch_add(claim_cursor, 1);
                    if(slot < claim_cap_i) {claim_list[slot] = no;}
                    else {Kokkos::atomic_store(claim_overflow, 1);}
                    return;
                }
                int no = Fa[act[idx]];
                while(no >= 0) {
                    if(Kokkos::atomic_exchange(&Ex[no].Flag, gclaim) == gclaim) {break;}
                    const int slot = Kokkos::atomic_fetch_add(claim_cursor, 1);
                    if(slot < claim_cap_i) {claim_list[slot] = no;}
                    else {Kokkos::atomic_store(claim_overflow, 1);}
                    if(No[no].u.d.bitflags & (1 << BITFLAG_TOPLEVEL)) {break;}
                    no = No[no].u.d.father;
                }
            });
            Kokkos::fence();
            gizmo_gpu_check_last_error("gpu_force_claim_kick_chains", n_active_cap + n_top);
            /* A chain that outran the list, or a list the drift could not take, is answered by the
               full sweep, which brings every node the list would have and more. */
            if(flags_dev[1] || gpu_device_node_list_bring_current(claim_list_dev, flags_dev[0], All.TreeNodeIndexBase,
                                                           gpu_gravity_tree_capacity(), ti_now) != 0) {
                drift_rc = gpu_force_drift_nodes(ti_now);
            } else if(flags_dev[0] > 0) {
                mode_b_host_tree_sync_nodes_from_device(claim_list_dev, flags_dev[0], claim_list_dev);
            }
        } else {
            drift_rc = gpu_force_drift_nodes(ti_now);
        }
    }
    const bool drift_ok = scratch_ok && (drift_rc == 0);
    if(scratch_ok && !drift_ok) { endrun(929703); }
    double t_fut_drift_nodes = my_second();

    /* same count the scratch was sized from, not a second read of the list */
    const int num_active = drift_ok ? n_active_cap : 0;
    if(num_active <= 0) {
        DomainNumChanged = 0;
        goto finish_mpi;
    }

    {
        struct particle_data *Pp   = gpu_particles_arena_P();
        struct gas_cell_data *Cp   = gpu_particles_arena_CellP();
        int                  *Fa   = Father;    /* UVM pointer */
        struct NODE          *No   = Nodes;     /* UVM shifted pointer */
        struct extNODE       *Ex   = Extnodes;  /* UVM pointer */
        /* The walk's vmax mirror, captured by value for the kernel. Bounded by the
           mirror that EXISTS (MaxNodes + this rank's installed foreign range), not
           by the run-wide index ceiling. */
        struct gpu_gravity_tree_soa_t *soa_u = gpu_gravity_tree_soa();
        MyGravFloat          *soa_vmax   = (soa_u ? soa_u->vmax : NULL);
        const int             tree_base_soa = All.TreeNodeIndexBase;
        const int             soa_vmax_n    = gpu_gravity_tree_capacity();   /* the ALLOCATION, not the index range */
        unsigned int         *soa_bitflags  = (soa_u ? soa_u->bitflags : NULL);
        integertime          *soa_node_ti   = (soa_u ? soa_u->node_ti : NULL);
        int                  *kick_not_current = flags_dev + 2;
        int                  *vmax_raised_cursor = flags_dev + 3;
        int                  *vmax_raised_overflow = flags_dev + 4;
        int                  *vmax_raised_list = vmax_raised_dev;
        const int             vmax_raised_cap_i = (int) vmax_cap;
        const unsigned int    kicked_bit    = (1u << BITFLAG_NODEHASBEENKICKED);
        if(bring_chains_only) {GlobFlag++;}   /* the claim pass used the previous value */
        int                   gflag = GlobFlag;
        integertime           ti_cur = ti_now;   /* captured by value into the device lambda */

#ifdef RT_SEPARATELY_TRACK_LUMPOS
        /* Pre-compute rt_source_lum_dp per active particle on CPU (thread-safe read-only). */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(num_active >= 1024)
#endif
        for(int idx = 0; idx < num_active; idx++) {
            int i = ActiveParticleList[idx];
            double lum[N_RT_FREQ_BINS];
            int active_check = rt_get_source_luminosity(i, -1, lum, P, CellP);
            Vec3<MyDouble> dp_i = P[i].dp;
            Vec3<MyDouble> rt_dp = active_check ? dp_i : Vec3<MyDouble>{};
            rt_lum_dp_dev[idx*3+0] = rt_dp[0];
            rt_lum_dp_dev[idx*3+1] = rt_dp[1];
            rt_lum_dp_dev[idx*3+2] = rt_dp[2];
        }
#endif

        /* Stage 2: GPU kick kernel — per-active-particle Father-chain walk. */
        Kokkos::parallel_for("gpu_force_kick", num_active,
            KOKKOS_LAMBDA(const int idx) {
                const int i = active_dev[idx];

                /* Read and zero P[i].dp (the arena is P itself on every build). */
                Vec3<MyDouble> dp = Pp[i].dp;
                Pp[i].dp = Vec3<MyDouble>{};

                /* How fast this particle can now move, for the ancestors' widening bound. */
                const MyFloat vmax = (MyFloat) particle_motion_speed_bound(i, Pp, Cp);

#ifdef RT_SEPARATELY_TRACK_LUMPOS
                Vec3<MyDouble> rt_dp = { rt_lum_dp_dev[idx*3+0],
                                          rt_lum_dp_dev[idx*3+1],
                                          rt_lum_dp_dev[idx*3+2] };
#endif
#ifdef DM_SCALARFIELD_SCREENING
                Vec3<MyDouble> dp_dm = (Pp[i].Type != 0) ? dp : Vec3<MyDouble>{};
#endif
#ifdef SINK_NODE_MOTION_TRACKED
                /* same predicate as the host mirror in force_kick_node, and the same one the
                   moment builders use to decide what sink_mass/sink_pos sum over */
                Vec3<MyDouble> sink_dp = (Pp[i].Type == SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES) ? dp : Vec3<MyDouble>{};
#endif

                /* Walk Father chain, accumulating kicks. */
                int no = Fa[i];
                while(no >= 0) {
                    /* Every node this walk kicks must stand at the kick time, in its canonical copy
                       and in the mirror the device walks read: a kick added to a node behind it
                       would later be folded in over the wrong interval. Stage 1 guarantees it;
                       this is the check that it did. */
                    {
                        const int kk_now = no - tree_base_soa;
                        if(No[no].Ti_current != ti_cur ||
                           !soa_node_ti || kk_now < 0 || kk_now >= soa_vmax_n || soa_node_ti[kk_now] != ti_cur) {
                            Kokkos::atomic_store(kick_not_current, 1);
                            break;
                        }
                    }
                    /* dp accumulation (atomic since multiple particles share ancestors). */
                    for(int k = 0; k < 3; k++) {
                        Kokkos::atomic_add(&Ex[no].dp[k], dp[k]);
                    }
#ifdef RT_SEPARATELY_TRACK_LUMPOS
                    for(int k = 0; k < 3; k++) {
                        Kokkos::atomic_add(&Ex[no].rt_source_lum_dp[k], rt_dp[k]);
                    }
#endif
#ifdef DM_SCALARFIELD_SCREENING
                    for(int k = 0; k < 3; k++) {
                        Kokkos::atomic_add(&Ex[no].dp_dm[k], dp_dm[k]);
                    }
#endif
#ifdef SINK_NODE_MOTION_TRACKED
                    for(int k = 0; k < 3; k++) {
                        Kokkos::atomic_add(&Ex[no].sink_dp[k], sink_dp[k]);
                    }
#endif
                    const int vmax_grew = gpu_atomic_raise_myfloat(&Ex[no].vmax, vmax);
                    if(vmax_grew) {
                        if(vmax_raised_list) {
                            const int vslot = Kokkos::atomic_fetch_add(vmax_raised_cursor, 1);
                            if(vslot < vmax_raised_cap_i) {vmax_raised_list[vslot] = no;}
                            else {Kokkos::atomic_store(vmax_raised_overflow, 1);}
                        } else {
                            Kokkos::atomic_store(vmax_raised_overflow, 1);
                        }
                    }
                    /* The walk's mirror, raised with the AoS. This is the DEVICE kick
                       route; the host route raises it in force_kick_node. Both then
                       reach force_finish_kick_nodes, which raises the merged
                       top-level value. */
                    if(soa_vmax) {
                        const int kk_soa = no - tree_base_soa;
                        if(kk_soa >= 0 && kk_soa < soa_vmax_n) {
                            gpu_atomic_max_gravfloat(&soa_vmax[kk_soa], (MyGravFloat) vmax);
                            /* and that the node holds a pending kick; the bit only rises in this
                               phase, so a node already marked needs no atomic */
                            if(soa_bitflags && !(soa_bitflags[kk_soa] & kicked_bit)) {
                                Kokkos::atomic_fetch_or(&soa_bitflags[kk_soa], kicked_bit);
                            }
                        }
                    }
                    Kokkos::atomic_fetch_or(&No[no].u.d.bitflags,
                                            (unsigned int)(1 << BITFLAG_NODEHASBEENKICKED));
                    Ex[no].Ti_lastkicked = ti_cur;

                    if(No[no].u.d.bitflags & (1 << BITFLAG_TOPLEVEL)) {
                        /* Deduplicate: claim with atomic_exchange on Flag. */
                        int old_flag = Kokkos::atomic_exchange(&Ex[no].Flag, gflag);
                        if(old_flag != gflag) {
                            int slot = Kokkos::atomic_fetch_add(domain_count_dev, 1);
                            if(slot < ntop) { domain_list_dev[slot] = no; }
                        }
                        break;
                    }
                    no = No[no].u.d.father;
                }
            });
        Kokkos::fence();
        gizmo_gpu_check_last_error("gpu_force_kick", num_active);
        if(flags_dev[2]) {
            printf("Task=%d gpu_force_update_tree: a node on a kick chain was not current at the kick time; its kick would be folded over the wrong interval\n", ThisTask);
            fflush(stdout);
            endrun(929705);
        }
        if(mode_b_host_tree_view_if_ready() != nullptr) {
            if(flags_dev[4] || !vmax_raised_dev) {
                mode_b_host_tree_refresh_nodes_from_device();
            } else if(flags_dev[3] > 0) {
                /* vmax_raised_dev is a subset of the kicked chains handled immediately below for GravHostTreeView. */
                mode_b_host_tree_sync_nodes_from_device(vmax_raised_dev, flags_dev[3], vmax_raised_dev, false);
            }
        }
        /* GravHostTreeView carries dp[] and bitflags for every kicked node (not only vmax raises). */
        if(grav_host_tree_is_active() && num_active > 0) {
            if(bring_chains_only && !flags_dev[1] && claim_list_dev && flags_dev[0] > 0) {
                grav_host_tree_sync_nodes_from_device(claim_list_dev, flags_dev[0], claim_list_dev);
            } else {
                grav_host_tree_invalidate();
            }
        }

        /* The kernel clamps its writes to the DomainList slice, so a count past
         * that slice would hand the exchange indices it never wrote. One claim
         * per distinct top-level node makes this unreachable; say so loudly
         * rather than pass on a count the buffer does not back. */
        DomainNumChanged = domain_count_dev[0];
        if(DomainNumChanged > ntop) {
            printf("Task=%d gpu_force_update_tree: %d changed top-level nodes exceeds the %d-entry list\n",
                   ThisTask, DomainNumChanged, ntop);
            fflush(stdout);
            DomainNumChanged = ntop;
            endrun(929704);
        }
    }

finish_mpi:
    /* Stage 3: host-side MPI Allgatherv + ancestor apply.
     * force_finish_kick_nodes reads DomainList (now UVM), DomainNumChanged, and
     * writes to Extnodes/Nodes (UVM) — all coherent after Kokkos::fence() above. */
    force_finish_kick_nodes();

    /* Restore global DomainList to NULL; keep retained scratch, free oversized transient ones. */
    DomainList = NULL;
    if(scratch_transient && scratch_dev) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(scratch_dev);}

    PRINT_STATUS(" ..Tree has been updated dynamically (GPU)");

}




/* =========================================================================
 * gpu_force_update_hmax_local -- the local part of force_update_hmax on the device.
 *
 * The host form drifts each active element's chain of parent nodes up to the first node already current, then
 * raises the chain's kernel-length bands (scalar hmax, divVmax, the six per-type bands) while they grow, listing
 * each top-level node reached.  Here the same three steps run on the device, so the host writes none of those
 * node pages between device updates:
 *   1. claim: each chain, up to its first node current at this time, is listed once (a node stamped by another
 *      lane is that lane's from there up) -- the set the host's serial drift visits;
 *   2. the listed nodes brought current by the device drift (gpu_device_node_list_bring_current), the same
 *      per-node arithmetic as the host's force_drift_node;
 *   3. the band raise with atomics, and the changed top-level nodes listed once (an atomic stamp).
 * After the exchange, gpu_force_update_hmax_release publishes the claimed nodes' mirrors again, so they carry the
 * raised bands (local and remote) as the host route's later publication of the nodes it drifted would.
 * The bands are maxima, so the result does not depend on the order the lanes run in; the changed-node list is a
 * set, and every reader of it (the pack, the exchange, the apply) is order-independent.
 * ========================================================================= */
namespace {

void gpu_force_update_safe_free_device(void *ptr)
{
    if(!ptr) {return;}
    try {
        gizmo_gpu_free_device(ptr);
    } catch(...) {
        gizmo_fatal_hard_exit_reviewed(90001020, "gpu_force_update: DeviceBuffer free fence failed",
                                       __FILE__, __LINE__, __FUNCTION__);
    }
}

using DeviceBuffer = std::unique_ptr<void, decltype(&gpu_force_update_safe_free_device)>;

/* Rank-local scratch failures may fall back. Drain the default execution space
 * before unwinding allocations that a submitted kernel could still reference. */
void scan_recover(const char *site)
{
    try {Kokkos::fence(site);}
    catch(...) {
        gizmo_fatal_hard_exit_reviewed(90009001, site, __FILE__, __LINE__, __FUNCTION__);
    }
}

/* Take a snapshot of the active index list for a rank-local device pass. Callers
 * preflight the combined index and output allocation, and synchronize before releasing it. */
DeviceBuffer scan_active_indices(int count, const char *label)
{
    const size_t bytes = (size_t) count * sizeof(int);
    DeviceBuffer active(gizmo_gpu_alloc_device(bytes, label), gpu_force_update_safe_free_device);
    if(active && !gizmo_gpu_copy_to_device_staged(active.get(), ActiveParticleList.data(), bytes)) {active.reset();}
    return active;
}

KOKKOS_INLINE_FUNCTION GpuHmaxParticle hmax_particle(int i, const particle_data *pp, double max_kernel_radius)
{
    if(!(pp[i].Mass > 0)) {return {0., 0., 0., -1, 0};}
    const int type = pp[i].Type;
#if defined(ADAPTIVE_GRAVSOFT_FORALL)
    const int scalar_eligible = 1;
    const double radius = type == 0 ? pp[i].KernelRadius : pp[i].AGS_KernelRadius;
#else
    const int scalar_eligible = type == 0;
    const double radius = type == 0 ? pp[i].KernelRadius : 0.;
#endif
    return {force_hmax_per_type_radius(pp[i], max_kernel_radius),
            scalar_eligible ? DMIN(radius, max_kernel_radius) : 0.,
            particle_radius_growth_rate(i, pp), type,
            particle_radius_drifts_with_divergence_P(i, pp)};
}

struct ActiveBins {
    uint64_t mask;
    KOKKOS_INLINE_FUNCTION bool operator[](int bin) const {return (mask >> bin) & 1u;}
};

} // namespace

#define GIZMO_TIMESTEP_ASSIGN_DEVICE
#include "../core/timestep_functions.h"
#undef GIZMO_TIMESTEP_ASSIGN_DEVICE

bool gpu_timestep_assignment_takes(long count)
{
#ifdef GIZMO_TIMESTEP_DEVICE_SUPPORTED
#ifdef IO_GRADUAL_SNAPSHOT_RESTART
    if(RestartFlag == 2 && All.Ti_Current == 0) {return false;}
#endif
    return gpu_domain_takes(count);
#else
    (void) count;
    return false;
#endif
}

bool gpu_timestep_assign(TimestepBinEntry *steps, int count, double dt_displacement, double dt_turb_driving)
{
#if defined(GIZMO_TIMESTEP_DEVICE_SUPPORTED) && !defined(SUPER_TIMESTEP_DIFFUSION)
    const size_t bytes = (size_t) count * sizeof(TimestepBinEntry);
    if(!gizmo_device_has_room(bytes + (size_t) count * sizeof(int), 0.5)) {return false;}
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
    } catch(const std::exception &) {
        return false;
    }
    auto active = scan_active_indices(count, "timestep_active_indices");
    if(!active) {return false;}
    DeviceBuffer output(gizmo_gpu_alloc_device(bytes, "timestep_bins"), gpu_force_update_safe_free_device);
    if(!output) {return false;}
    const int *indices = static_cast<const int *>(active.get());
    auto *bins_out = static_cast<TimestepBinEntry *>(output.get());
    static_assert(TIMEBINS <= 64, "active time bins must fit the device mask");
    ActiveBins active_bins{0};
    for(int bin = 0; bin < TIMEBINS; ++bin) {
        if(TimeBinActive[bin]) {active_bins.mask |= uint64_t(1) << bin;}
    }
    particle_data *pp = P;
    gas_cell_data *cell = CellP;
    const integertime now = All.Ti_Current;
    bool assigned = false;
    try {
        Kokkos::parallel_for("gpu_timestep_assign", count, KOKKOS_LAMBDA(int j) {
            const int i = indices[j];
            /* These particles need the host-only anchor or sink limits. */
            bool uses_host_physics = false;
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
            uses_host_physics |= (pp[i].Type == 3);
#endif
#ifdef SINK_PARTICLES
            uses_host_physics |= (pp[i].Type == 5);
#endif
#if defined(GIZMO_TIMESTEP_STELLAR_AGE) && !defined(GIZMO_TIMESTEP_STELLAR_AGE_DEVICE)
            uses_host_physics |= is_galsf_stellar_candidate_type(pp[i].Type, All.ComovingIntegrationOn) && pp[i].Mass > 0;
#endif
            if(uses_host_physics) {bins_out[j] = {-1, 0, 0}; return;}
            double aphys;
            const integertime raw = timestep_raw_step(i, &aphys, 0, dt_displacement, dt_turb_driving, pp, cell, active_bins.mask);
            bins_out[j] = raw < 0 ? TimestepBinEntry{-1, 0, 0}
                                  : timestep_resolve_bin(raw, pp[i].TimeBin, now, active_bins);
        });
        Kokkos::fence("gpu_timestep_assign");
        assigned = !gizmo_gpu_check_last_error("gpu_timestep_assign", count)
                   && gizmo_gpu_copy_from_device_staged(steps, bins_out, bytes);
    } catch(...) {
        scan_recover("gpu_timestep_assign");
    }
    if(!assigned) {
        /* The kernel has already updated particle fields in place. Request a
         * controlled stop and do not reassign successful particles on the host. */
        gizmo_request_controlled_stop(90001005, "GPU timestep assignment result transfer failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        for(int j = 0; j < count; ++j) {
            const particle_data &p = P[ActiveParticleList[j]];
            steps[j] = {p.dt_step, p.TimeBin, 0};
        }
    }
    return true;
#else
    (void) steps; (void) count; (void) dt_displacement; (void) dt_turb_driving;
    return false;
#endif
}

/* Fused in-place GPU timestep assignment for device-resident HBM storage:
 * records gas HydroWorkEstimate, computes new bin/dt_step, updates P[i].{TimeBin,Ti_begstep,dt_step}
 * directly in HBM, and stably compacts ONLY particles that changed TimeBin or require host-only
 * physics (sinks, young stars, nuclear-zoom targets), avoiding O(N_active) host-fabric sweeps. */
bool gpu_timestep_assign_inplace(int count, double dt_displacement, double dt_turb_driving,
                                 TimestepChangeEvent **events_out, int *n_events_out,
                                 int *flags_out)
{
    if(events_out)   {*events_out = nullptr;}
    if(n_events_out) {*n_events_out = 0;}
    if(flags_out)    {*flags_out = 0;}
#ifdef GIZMO_TIMESTEP_DEVICE_SUPPORTED
    if(count <= 0) {return true;}
    if(!events_out || !n_events_out || !flags_out || !P) {return false;}
    const size_t idx_b = (size_t) count * sizeof(int);
    const size_t ev_b  = (size_t) count * sizeof(TimestepChangeEvent);
    const size_t flg_b = (size_t) count * sizeof(unsigned char);
    if(!gizmo_device_has_room(idx_b + 2u * ev_b + flg_b + 64u, 0.5)) {return false;}

    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
    } catch(const std::exception &) {
        return false;
    }
    auto active = scan_active_indices(count, "timestep_inplace_act");
    if(!active) {return false;}
    DeviceBuffer d_tmp_buf(gizmo_gpu_alloc_device(ev_b, "timestep_ev_tmp"), gpu_force_update_safe_free_device);
    DeviceBuffer d_out_buf(d_tmp_buf ? gizmo_gpu_alloc_device(ev_b, "timestep_ev_out") : nullptr, gpu_force_update_safe_free_device);
    DeviceBuffer d_need_buf(d_out_buf ? gizmo_gpu_alloc_device(flg_b, "timestep_ev_need") : nullptr, gpu_force_update_safe_free_device);
    DeviceBuffer d_meta_buf(d_need_buf ? gizmo_gpu_alloc_device(2u * sizeof(int), "timestep_ev_meta") : nullptr, gpu_force_update_safe_free_device);
    if(!d_meta_buf) {return false;}

    static_assert(TIMEBINS <= 64, "active time bins must fit the device mask");
    ActiveBins active_bins{0};
    for(int bin = 0; bin < TIMEBINS; ++bin) {
        if(TimeBinActive[bin]) {active_bins.mask |= uint64_t(1) << bin;}
    }

    const int *indices = static_cast<const int *>(active.get());
    TimestepChangeEvent *d_tmp = static_cast<TimestepChangeEvent *>(d_tmp_buf.get());
    TimestepChangeEvent *d_out = static_cast<TimestepChangeEvent *>(d_out_buf.get());
    unsigned char *d_need      = static_cast<unsigned char *>(d_need_buf.get());
    int *d_meta                = static_cast<int *>(d_meta_buf.get());
    particle_data *pp = P;
    gas_cell_data *cell = CellP;
    const integertime now = All.Ti_Current;
    const Kokkos::DefaultExecutionSpace exec;
    int h_meta[2] = {0, 0}; /* [0]=n_events, [1]=flags */
    bool launched = false;
    bool ok = false;
    TimestepChangeEvent *h_events = nullptr;

#ifdef SUPER_TIMESTEP_DIFFUSION
    const SuperTimestepDenoms super_denoms = make_super_timestep_denoms();
#endif
    try {
        Kokkos::deep_copy(exec,
                          Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_meta, 2),
                          0);
        launched = true;
        Kokkos::parallel_for("gpu_timestep_assign_inplace", Kokkos::RangePolicy<>(exec, 0, count),
                             KOKKOS_LAMBDA(const int j) {
            const int i = indices[j];
            bool uses_host_physics = false;
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
            uses_host_physics |= (pp[i].Type == 3);
#endif
#ifdef SINK_PARTICLES
            uses_host_physics |= (pp[i].Type == 5);
#endif
#if (defined(GIZMO_TIMESTEP_STELLAR_AGE) || (defined(GALSF) && !defined(CHIMES))) && !defined(GIZMO_TIMESTEP_STELLAR_AGE_DEVICE)
            uses_host_physics |= is_galsf_stellar_candidate_type(pp[i].Type, All.ComovingIntegrationOn) && pp[i].Mass > 0;
#endif
            if(uses_host_physics) {
                d_need[j] = 1;
                d_tmp[j] = {i, -1, -1, 0, 1, 0.0};
                return;
            }
            if(pp[i].Type == 0) {
                cell[i].HydroWorkEstimate += (float) domain_gas_work_weight_core(i, pp, cell);
                cell[i].MinHydroWorkBin = min_work_bin(cell[i].MinHydroWorkBin, (signed char) pp[i].TimeBin);
            }
#if defined(GALSF) && !defined(CHIMES) && defined(GIZMO_TIMESTEP_STELLAR_AGE_DEVICE)
            else if(is_galsf_stellar_candidate_type(pp[i].Type, All.ComovingIntegrationOn) && pp[i].Mass > 0) {
                const double star_age = evaluate_stellar_age_Gyr_core(i, pp);
                const double weight = (star_age > 0.1) ? 3.125 : ((star_age > 0.035) ? 5.0 : 10.0);
                pp[i].ExtraWorkEstimate += (float) weight;
                pp[i].MinExtraWorkBin = min_work_bin(pp[i].MinExtraWorkBin, (signed char) pp[i].TimeBin);
            }
#endif
            double aphys;
            const integertime raw = timestep_raw_step(i, &aphys, 0, dt_displacement, dt_turb_driving, pp, cell, active_bins.mask
#ifdef SUPER_TIMESTEP_DIFFUSION
                                                      , super_denoms
#endif
                                                      );
            if(raw < 0) {
                d_need[j] = 1;
                d_tmp[j] = {i, -1, -1, 0, 2, 0.0};
                return;
            }
            const int binold = (int) pp[i].TimeBin;
            const TimestepBinEntry e = timestep_resolve_bin(raw, binold, now, active_bins);
            if(e.flags != 0) {
                Kokkos::atomic_fetch_or(&d_meta[1], e.flags);
            }
            if(e.bin != binold) {
                pp[i].TimeBin = (short int) e.bin;
                double sfr_val = 0.0;
#ifdef GALSF
                if(pp[i].Type == 0) {sfr_val = (double) cell[i].Sfr;}
#endif
                d_need[j] = 1;
                d_tmp[j] = {i, binold, e.bin, (int) pp[i].Type, 0, sfr_val};
            } else {
                d_need[j] = 0;
            }
            pp[i].Ti_begstep += pp[i].dt_step;
            pp[i].dt_step = e.ti;
        });
        Kokkos::parallel_scan("gpu_timestep_compact_events", Kokkos::RangePolicy<>(exec, 0, count),
                              KOKKOS_LAMBDA(const int j, int &before, const bool final_pass) {
            const int f = (int) d_need[j];
            if(final_pass) {
                if(f) {d_out[before] = d_tmp[j];}
                if(j == count - 1) {d_meta[0] = before + f;}
            }
            before += f;
        });
        Kokkos::deep_copy(exec,
                          Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_meta, 2),
                          Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_meta, 2));
        exec.fence("gpu_timestep_assign_inplace");
        if(!gizmo_gpu_check_last_error("gpu_timestep_assign_inplace", count) && h_meta[0] >= 0 && h_meta[0] <= count) {
            if(h_meta[0] > 0) {
                h_events = (TimestepChangeEvent *) malloc((size_t) h_meta[0] * sizeof(TimestepChangeEvent));
                if(h_events && gizmo_gpu_copy_from_device_staged(h_events, d_out, (size_t) h_meta[0] * sizeof(TimestepChangeEvent))) {
                    ok = true;
                }
            } else {
                ok = true;
            }
        }
    } catch(...) {
        scan_recover("gpu_timestep_assign_inplace");
        ok = false;
    }

    if(!ok) {
        free(h_events);
        if(launched) {
            gizmo_request_controlled_stop(90001005, "GPU in-place timestep assignment failed after launch",
                                          __FILE__, __LINE__, __FUNCTION__);
            return true;
        }
        return false;
    }
    *events_out   = h_events;
    *n_events_out = h_meta[0];
    *flags_out    = h_meta[1];
    return true;
#else
    (void) count; (void) dt_displacement; (void) dt_turb_driving;
    return false;
#endif
}

bool gpu_timestep_zoom_minmax(int count, integertime *ti_min_out, integertime *ti_max_out)
{
#if !defined(FORCE_EQUAL_TIMESTEPS) && defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
    if(count <= 0 || !ti_min_out || !ti_max_out || !P) {return false;}
    if(!gpu_domain_takes(count)) {return false;}
    auto active = scan_active_indices(count, "timestep_zoom_act");
    if(!active) {return false;}
    const int *indices = static_cast<const int *>(active.get());
    const particle_data *pp = P;
    integertime lo = TIMEBASE, hi = 0;
    bool ok = false;
    try {
        Kokkos::parallel_reduce("gpu_timestep_zoom_minmax", count,
            KOKKOS_LAMBDA(const int k, integertime &lmin, integertime &lmax) {
                const int iz = indices[k];
                const integertime ts = (pp[iz].Type != 3) ? pp[iz].dt_step : TIMEBASE;
                if(ts < lmin) {lmin = ts;}
                if(ts > lmax) {lmax = ts;}
            }, Kokkos::Min<integertime>(lo), Kokkos::Max<integertime>(hi));
        if(!gizmo_gpu_check_last_error("gpu_timestep_zoom_minmax", count)) {
            ok = true;
        }
    } catch(...) {
        scan_recover("gpu_timestep_zoom_minmax");
        ok = false;
    }
    if(ok) {
        *ti_min_out = lo;
        *ti_max_out = hi;
        return true;
    }
    return false;
#else
    (void) count; (void) ti_min_out; (void) ti_max_out;
    return false;
#endif
}

static int             *g_hmax_gather_idx_dev = NULL;
static int              g_hmax_gather_idx_cap = 0;
static GpuHmaxParticle *g_hmax_gather_out_dev = NULL;
static int              g_hmax_gather_out_cap = 0;
static GpuHmaxParticle *g_hmax_gather_out_pin = NULL;
static int              g_hmax_gather_pin_cap = 0;
static bool             g_hmax_gather_in_use  = false;
static constexpr int    GIZMO_HMAX_GATHER_RETAIN_MAX = 262144;

extern "C" int gpu_hmax_gather_trim_if_idle(void)
{
    if(g_hmax_gather_in_use) {return 0;}
    if(!g_hmax_gather_idx_dev && !g_hmax_gather_out_dev && !g_hmax_gather_out_pin) {return 0;}
    Kokkos::fence("gpu_hmax_gather_trim");
    if(g_hmax_gather_idx_dev) { gizmo_gpu_free_device(g_hmax_gather_idx_dev); g_hmax_gather_idx_dev = NULL; }
    g_hmax_gather_idx_cap = 0;
    if(g_hmax_gather_out_dev) { gizmo_gpu_free_device(g_hmax_gather_out_dev); g_hmax_gather_out_dev = NULL; }
    g_hmax_gather_out_cap = 0;
    if(g_hmax_gather_out_pin) { Kokkos::kokkos_free<GIZMO_KOKKOS_PINNED_HOST_SPACE>(g_hmax_gather_out_pin); g_hmax_gather_out_pin = NULL; }
    g_hmax_gather_pin_cap = 0;
    return 1;
}

extern "C" void gpu_hmax_gather_release(void)
{
    g_hmax_gather_in_use = false;
    (void) gpu_hmax_gather_trim_if_idle();
}

bool gpu_hmax_gather_particles(GpuHmaxParticle *result, int count)
{
    if(!result || count <= 0 || (size_t) count > ActiveParticleList.size() || gizmo_gpu_default_space_is_host()) {return false;}
    const struct global_data_all_processes *host_all = gizmo_host_all_ptr();
    const bool hbm_default_hmax =
        (host_all->GPUParticleLoopOffloadMinCount < 0 && host_all->GPUElementOffloadMinCount < 0 && count >= 1024);
    const bool allow = gpu_domain_takes(count) ||
        (gizmo_particle_storage_is_device_resident() && hbm_default_hmax);
    if(!allow) {return false;}
    const size_t idx_bytes = (size_t) count * sizeof(int);
    const size_t out_bytes = (size_t) count * sizeof(GpuHmaxParticle);
    const bool retain = (!g_hmax_gather_in_use && count <= GIZMO_HMAX_GATHER_RETAIN_MAX);
    const size_t grow_bytes =
        ((!retain || count > g_hmax_gather_idx_cap) ? idx_bytes : 0u) +
        ((!retain || count > g_hmax_gather_out_cap) ? out_bytes : 0u);
    if(grow_bytes > 0 && !gizmo_device_has_room(grow_bytes, 0.5)) {return false;}
    GIZMO_GPU_ENSURE_ALL_FRESH();

    int *d_idx = NULL;
    GpuHmaxParticle *d_out = NULL;
    DeviceBuffer tmp_idx(NULL, gpu_force_update_safe_free_device);
    DeviceBuffer tmp_out(NULL, gpu_force_update_safe_free_device);
    struct HmaxGatherGuard {
        bool &flag;
        bool active;
        explicit HmaxGatherGuard(bool &f) : flag(f), active(false) {}
        void engage() { flag = true; active = true; }
        ~HmaxGatherGuard() { if(active) { flag = false; } }
    } gather_guard(g_hmax_gather_in_use);
    if(retain) {
        gather_guard.engage();
        if(count > g_hmax_gather_idx_cap || !g_hmax_gather_idx_dev) {
            if(g_hmax_gather_idx_dev) {
                Kokkos::fence();
                gizmo_gpu_free_device(g_hmax_gather_idx_dev);
                g_hmax_gather_idx_dev = NULL;
                g_hmax_gather_idx_cap = 0;
            }
            const int cap = (count < 1024) ? 1024 : std::min(GIZMO_HMAX_GATHER_RETAIN_MAX, count + (count >> 1));
            g_hmax_gather_idx_dev = (int *) gizmo_gpu_alloc_device((size_t) cap * sizeof(int), "hmax_active_indices");
            if(!g_hmax_gather_idx_dev) {return false;}
            g_hmax_gather_idx_cap = cap;
        }
        if(count > g_hmax_gather_out_cap || !g_hmax_gather_out_dev) {
            if(g_hmax_gather_out_dev) {
                Kokkos::fence();
                gizmo_gpu_free_device(g_hmax_gather_out_dev);
                g_hmax_gather_out_dev = NULL;
                g_hmax_gather_out_cap = 0;
            }
            const int cap = (count < 1024) ? 1024 : std::min(GIZMO_HMAX_GATHER_RETAIN_MAX, count + (count >> 1));
            g_hmax_gather_out_dev = (GpuHmaxParticle *) gizmo_gpu_alloc_device((size_t) cap * sizeof(GpuHmaxParticle), "hmax_particle_inputs");
            if(!g_hmax_gather_out_dev) {return false;}
            g_hmax_gather_out_cap = cap;
        }
        if(count > g_hmax_gather_pin_cap || !g_hmax_gather_out_pin) {
            if(g_hmax_gather_out_pin) {
                Kokkos::fence();
                Kokkos::kokkos_free<GIZMO_KOKKOS_PINNED_HOST_SPACE>(g_hmax_gather_out_pin);
                g_hmax_gather_out_pin = NULL;
                g_hmax_gather_pin_cap = 0;
            }
            const int cap = (count < 1024) ? 1024 : std::min(GIZMO_HMAX_GATHER_RETAIN_MAX, count + (count >> 1));
            try {
                g_hmax_gather_out_pin = (GpuHmaxParticle *) Kokkos::kokkos_malloc<GIZMO_KOKKOS_PINNED_HOST_SPACE>("hmax_particle_pin", (size_t) cap * sizeof(GpuHmaxParticle));
                if(g_hmax_gather_out_pin) {g_hmax_gather_pin_cap = cap;}
            } catch(...) {
                g_hmax_gather_out_pin = NULL;
                g_hmax_gather_pin_cap = 0;
            }
        }
        d_idx = g_hmax_gather_idx_dev;
        d_out = g_hmax_gather_out_dev;
    } else {
        tmp_idx.reset(gizmo_gpu_alloc_device(idx_bytes, "hmax_active_indices"));
        if(!tmp_idx) {return false;}
        tmp_out.reset(gizmo_gpu_alloc_device(out_bytes, "hmax_particle_inputs"));
        if(!tmp_out) {return false;}
        d_idx = static_cast<int *>(tmp_idx.get());
        d_out = static_cast<GpuHmaxParticle *>(tmp_out.get());
    }

    const int *indices = d_idx;
    GpuHmaxParticle *records = d_out;
    const particle_data *pp = P;
    const double radius = All.MaxKernelRadius;
    const Kokkos::DefaultExecutionSpace exec;
    using Mem = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
    try {
        Kokkos::deep_copy(exec,
                          Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Mem>(d_idx, (size_t) count),
                          Kokkos::View<const int *, Kokkos::HostSpace, Mem>(ActiveParticleList.data(), (size_t) count));
        Kokkos::parallel_for("gpu_hmax_pack_inputs", Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::IndexType<int>>(exec, 0, count),
            KOKKOS_LAMBDA(int j) {
                records[j] = hmax_particle(indices[j], pp, radius);
            });
        if(retain && g_hmax_gather_out_pin && g_hmax_gather_pin_cap >= count) {
            Kokkos::deep_copy(exec,
                              Kokkos::View<GpuHmaxParticle *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Mem>(g_hmax_gather_out_pin, (size_t) count),
                              Kokkos::View<const GpuHmaxParticle *, GIZMO_KOKKOS_DEVICE_SPACE, Mem>(d_out, (size_t) count));
            exec.fence("gpu_hmax_pack_inputs");
            if(gizmo_gpu_check_last_error("gpu_hmax_pack_inputs", count)) {return false;}
            std::memcpy(result, g_hmax_gather_out_pin, out_bytes);
            return true;
        }
        exec.fence("gpu_hmax_pack_inputs");
    } catch(...) {
        scan_recover("gpu_hmax_pack_inputs");
        return false;
    }
    return !gizmo_gpu_check_last_error("gpu_hmax_pack_inputs", count)
           && gizmo_gpu_copy_from_device_staged(result, records, out_bytes);
}

#ifdef RT_SOURCE_INJECTION
bool gpu_rt_source_candidates(std::vector<int> &candidates)
{
    const int count = (int) ActiveParticleList.size();
    const size_t bytes = (size_t) count * sizeof(int);
    if(!gpu_domain_takes(count) || !gizmo_device_has_room(2 * bytes, 0.5)) {return false;}
    auto active = scan_active_indices(count, "rt_source_active_indices");
    if(!active) {return false;}
    DeviceBuffer output(gizmo_gpu_alloc_device(bytes, "rt_source_candidates"), gpu_force_update_safe_free_device);
    if(!output) {return false;}
    const int *indices = static_cast<const int *>(active.get());
    int *selected = static_cast<int *>(output.get());
    const particle_data *pp = P;
    int size = 0;
    /* Stable compaction preserves the order of the host pack, including its stateful sink reinjection. */
    try {
        Kokkos::parallel_scan("gpu_rt_source_candidates", Kokkos::RangePolicy<>(0, count),
            KOKKOS_LAMBDA(int j, int &offset, bool final) {
                const int i = indices[j];
                if(pp[i].Type == 0 || !((RT_SOURCES) & (1 << pp[i].Type))) {return;}
                if(pp[i].NumNgb <= 0 || pp[i].KernelRadius <= 0 || pp[i].Mass <= 0 ||
                   pp[i].KernelSum_Around_RT_Source <= 0 || !isfinite(pp[i].Mass)) {return;}
#ifdef SINK_INTERACT_ON_GAS_TIMESTEP
                if(pp[i].Type == 5 && !pp[i].do_gas_search_this_timestep) {return;}
#endif
                if(final) {selected[offset] = i;}
                ++offset;
            }, size);
    } catch(...) {
        scan_recover("gpu_rt_source_candidates");
        return false;
    }
    if(gizmo_gpu_check_last_error("gpu_rt_source_candidates", count)) {return false;}
    try {candidates.resize(size);}
    catch(const std::bad_alloc &) {return false;}
    return size == 0 || gizmo_gpu_copy_from_device_staged(candidates.data(), selected, (size_t) size * sizeof(int));
}
#endif

static char  *g_hmax_update_scratch     = NULL;
static size_t g_hmax_update_scratch_cap = 0;

/* Available on GPU backends when GPU_TREE_PASSES_ON_DEVICE is enabled OR when particle storage
 * is device-resident in place (avoiding host Infinity Fabric reads of P[] during force_update_hmax).
 * Both Nodes[]/Extnodes[]/Father (SharedSpace) and the tree SoA + Mode-B host mirror are kept
 * coherent by gpu_force_update_hmax_local(). Never enabled on a host backend. */
extern "C" int gpu_force_update_hmax_available(void)
{
    if(gizmo_gpu_default_space_is_host()) {return 0;}
#if defined(GPU_TREE_PASSES_ON_DEVICE) && GPU_TREE_PASSES_ON_DEVICE
    return 1;
#else
    return gizmo_particle_storage_device_reads_in_place();
#endif
}

/* Free the persistent hmax scratch buffer (called from gpu_force_update_release at shutdown). */
extern "C" void gpu_force_update_hmax_scratch_release(void)
{
    if(g_hmax_update_scratch) {
        Kokkos::fence();
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_hmax_update_scratch);
        g_hmax_update_scratch = NULL;
    }
    g_hmax_update_scratch_cap = 0;
}

/* After the exchange: claimed (drifted) nodes were already published by
   gpu_device_node_list_bring_current(), and raised-band nodes (local and remote)
   were added to the node dirty set. Keep the scratch buffer for reuse only up to
   GIZMO_FORCE_UPDATE_RETAIN_CAP so peak full-step buffers are not pinned permanently. */
extern "C" void gpu_force_update_hmax_release(void)
{
    DomainList = NULL;
    if(g_hmax_update_scratch_cap > GIZMO_FORCE_UPDATE_RETAIN_CAP)
    {
        gpu_force_update_hmax_scratch_release();
    }
}

extern "C" int gpu_force_update_hmax_local(struct gpu_hmax_reach_record *reach_records)
{
    if(!P || !Father || !Nodes || !Extnodes || !gpu_father_is_shared_ptr(Father)) {return 1;}
    const integertime ti_now = gizmo_host_ti_current();
#if !(defined(GPU_TREE_PASSES_ON_DEVICE) && GPU_TREE_PASSES_ON_DEVICE)
    /* Decoupled mode (GPU_TREE_PASSES_ON_DEVICE=0): only run on GPU when the tree is already
     * certified current at ti_now; otherwise fall back cleanly to host before allocating scratch
     * or mutating state (avoids gpu_force_drift_nodes -> endrun(929711) after host lazy drift). */
    if(!gpu_gravity_tree_nodes_current_at(ti_now)) {return 1;}
#endif

    GIZMO_GPU_ENSURE_ALL_FRESH();

    /* the device drift and the mirror it publishes need the walk's mirror of the tree */
    const struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->len || !soa->node_ti || !soa->s || !soa->node_vs || !soa->bitflags || !soa->hmax || !soa->vmax) {return 1;}
    const int n_active = (int) ActiveParticleList.size();
    const int ntop = (NTopleaves > 0) ? NTopleaves : 1;
    const int n_alloc = (n_active > 0) ? n_active : 1;
    /* The claim list never needs more than the local node count; below it, the active count times a depth ordinary
       trees stay under.  A longer chain overflows it, and the update then takes the host form, before any node has
       changed. */
    const size_t claim_depth = 48;
    size_t claim_cap = (size_t) n_alloc * claim_depth;
    if(claim_cap > (size_t) Numnodestree) {claim_cap = (size_t) Numnodestree;}
    if(claim_cap < 1) {claim_cap = 1;}
    const size_t rec_bytes = reach_records ? (size_t) n_alloc * sizeof(struct gpu_hmax_reach_record) : 0;
    /* Every node the raise grows goes on a second list (repeats allowed), so its mirror is repaired like a node the host drifted
       (the node dirty set).  Same bound as the claim list; a longer one marks the set unsafe and the next repair sweeps. */
    const size_t raised_cap = claim_cap;
    /* changed-node list, its count, the active list, claim cursor + overflow flag, the claim list, raised cursor + overflow flag,
       the raised list */
    const size_t int_bytes = ((size_t) ntop + 1 + (size_t) n_alloc + 2 + claim_cap + 2 + raised_cap) * sizeof(int);
    const size_t need_bytes = rec_bytes + int_bytes;
    if(need_bytes > g_hmax_update_scratch_cap || !g_hmax_update_scratch)
    {
        gpu_force_update_hmax_scratch_release();
        if(!gizmo_gpu_memory_is_host_coherent() && !gizmo_device_has_room(need_bytes, 0.5)) {return 1;}
        g_hmax_update_scratch = (char *) gizmo_gpu_alloc_shared(need_bytes, "hmax_update_scratch");
        if(!g_hmax_update_scratch) {return 1;}
        if(gizmo_particle_storage_is_host_resident()) {
            gizmo_gpu_place_shared(g_hmax_update_scratch, need_bytes, /*host*/ 1, "hmax_update_scratch");
        }
        g_hmax_update_scratch_cap = need_bytes;
    }
    char *scratch = g_hmax_update_scratch;
    struct gpu_hmax_reach_record *records_dev = (struct gpu_hmax_reach_record *) scratch;
    int *domain_list_dev  = (int *) (scratch + rec_bytes);
    int *domain_count_dev = domain_list_dev + ntop;
    int *active_dev       = domain_count_dev + 1;
    int *flags_dev        = active_dev + n_alloc;
    int *claim_list_dev   = flags_dev + 2;
    int *raised_flags_dev = claim_list_dev + claim_cap;
    int *raised_list_dev  = raised_flags_dev + 2;
    domain_count_dev[0] = 0;
    flags_dev[0] = flags_dev[1] = 0;
    raised_flags_dev[0] = raised_flags_dev[1] = 0;
    if(n_active > 0) {memcpy(active_dev, ActiveParticleList.data(), (size_t) n_active * sizeof(int));}

    gpu_particles_arena_set_site("gpu_force_update_hmax");
    gpu_particles_arena_acquire(NumPart, P, CellP);
    struct particle_data *Pp = gpu_particles_arena_P();
    int            *Fa = Father;
    struct NODE    *No = Nodes;
    struct extNODE *Ex = Extnodes;
    if(!Pp) {return 1;}

    /* 1-2. claim and bring current any stale ancestor chains (skipped when the tree is already
     * certified current at ti_now, where every node's Ti_current == ti_now and mirror is fresh). */
    DomainList = domain_list_dev;
    DomainNumChanged = 0;
    if(!gpu_gravity_tree_nodes_current_at(ti_now) && n_active > 0)
    {
        GlobFlag++;
        const int gclaim = GlobFlag;
        const int claim_cap_i = (int) claim_cap;
        {
            int *claim_cursor = flags_dev, *claim_overflow = flags_dev + 1, *claim_list = claim_list_dev;
            const int *act = active_dev;
            const integertime ti = ti_now;
            Kokkos::parallel_for("gpu_hmax_claim_chains", n_active, KOKKOS_LAMBDA(const int idx) {
                const int i = act[idx];
                if(!(Pp[i].Mass > 0)) {return;}
                int no = Fa[i];
                while(no >= 0) {
                    if(No[no].Ti_current == ti) {break;}
                    if(Kokkos::atomic_exchange(&Ex[no].Flag, gclaim) == gclaim) {break;}
                    const int slot = Kokkos::atomic_fetch_add(claim_cursor, 1);
                    if(slot < claim_cap_i) {claim_list[slot] = no;}
                    else {Kokkos::atomic_store(claim_overflow, 1);}
                    no = No[no].u.d.father;
                }
            });
            Kokkos::fence();
            gizmo_gpu_check_last_error("gpu_hmax_claim_chains", n_active);
        }
        if(flags_dev[1]) {DomainList = NULL; return 1;}   /* nothing has changed yet; keep persistent scratch */
        const int n_claimed = flags_dev[0];

        if(n_claimed > 0) {
            if(gpu_device_node_list_bring_current(claim_list_dev, n_claimed, All.TreeNodeIndexBase, gpu_gravity_tree_capacity(), ti_now) == 0) {
                mode_b_host_tree_sync_nodes_from_device(claim_list_dev, n_claimed, claim_list_dev);
            } else if(gpu_force_drift_nodes(ti_now) != 0) {
                printf("Task=%d force_update_hmax (device): the active chains could not be brought current\n", ThisTask); fflush(stdout);
                endrun(929711);
                return 0;
            }
        }
    }

    /* 3. raise the bands */
    GlobFlag++;
    const int gband = GlobFlag;
    {
        const int *act = active_dev;
        int *dlist = domain_list_dev, *dcount = domain_count_dev;
        int *raised_cursor = raised_flags_dev, *raised_overflow = raised_flags_dev + 1, *raised = raised_list_dev;
        const int raised_cap_i = (int) raised_cap;
        struct gpu_hmax_reach_record *rec = reach_records ? records_dev : NULL;
        const double max_kernel_radius = (double) All.MaxKernelRadius;
        Kokkos::parallel_for("gpu_hmax_raise_bands", Kokkos::RangePolicy<>(0, n_active),
                             KOKKOS_LAMBDA(const int idx) {
            const int i = act[idx];
            const GpuHmaxParticle p = hmax_particle(i, Pp, max_kernel_radius);
            if(p.type < 0) {if(rec) {rec[idx].valid = 0;} return;}
#if defined(ADAPTIVE_GRAVSOFT_FORALL)
            const int scalar_eligible = 1;
#else
            const volatile int scalar_eligible = (p.type == 0);
#endif
            const volatile int divv_eligible = p.growth_eligible;
            int no = Fa[i];
            while(no >= 0) {
                /* as the host form: climb only while something grows */
                const int per_type_grew = gpu_atomic_raise_myfloat(&Ex[no].hmax_per_type[p.type], (MyFloat) p.radius);
                int scalar_grew = scalar_eligible ? gpu_atomic_raise_myfloat(&Ex[no].hmax, (MyFloat) p.scalar_radius) : 0;
                if(divv_eligible && gpu_atomic_raise_myfloat(&Ex[no].divVmax, (MyFloat) p.growth)) {scalar_grew = 1;}
                if(!(scalar_grew || per_type_grew)) {break;}
                {
                    const int slot = Kokkos::atomic_fetch_add(raised_cursor, 1);
                    if(slot < raised_cap_i) {raised[slot] = no;}
                    else {Kokkos::atomic_store(raised_overflow, 1);}
                }
                if(No[no].u.d.bitflags & (1 << BITFLAG_TOPLEVEL)) {
                    if(Kokkos::atomic_exchange(&Ex[no].Flag, gband) != gband) {
                        const int slot = Kokkos::atomic_fetch_add(dcount, 1);
                        if(slot < ntop) {dlist[slot] = no;}
                    }
                    break;
                }
                no = No[no].u.d.father;
            }
            if(rec) {
                int leaf = Fa[i];
                while(leaf >= 0 && !(No[leaf].u.d.bitflags & (1 << BITFLAG_TOPLEVEL))) {leaf = No[leaf].u.d.father;}
                rec[idx].reach = p.radius;
                rec[idx].growth = divv_eligible ? p.growth : 0.0;
                rec[idx].leaf_node = leaf;
                rec[idx].valid = 1;
            }
        });
        Kokkos::fence();
        gizmo_gpu_check_last_error("gpu_hmax_raise_bands", n_active);
    }
    /* the raised nodes join the node dirty set (one claim per node), whose repair republishes their mirrors from the canonical
       nodes; a list that overflowed leaves the set unsafe, which the repair answers with a whole-tree sweep */
    {
        const int n_raised = (raised_flags_dev[0] < (int) raised_cap) ? raised_flags_dev[0] : (int) raised_cap;
        if(raised_flags_dev[1]) {
            gpu_node_dirty_mark_unsafe();
            mode_b_host_tree_refresh_nodes_from_device();
        } else if(n_raised > 0) {
            if(gpu_device_node_list_publish(raised_list_dev, n_raised, All.TreeNodeIndexBase, gpu_gravity_tree_capacity()) != 0) {
                for(int k = 0; k < n_raised; k++) {gpu_node_dirty_claim(raised_list_dev[k]);}
            }
            mode_b_host_tree_sync_nodes_from_device(raised_list_dev, n_raised, raised_list_dev, false);
        }
    }
    DomainNumChanged = domain_count_dev[0];
    if(DomainNumChanged > ntop)
    {
        printf("Task=%d force_update_hmax (device): %d changed top-level nodes exceeds the %d-entry list\n", ThisTask, DomainNumChanged, ntop);
        fflush(stdout);
        DomainNumChanged = ntop;
        endrun(929713);
    }
    /* the records, one contiguous copy to the host */
    if(reach_records && n_active > 0)
    {
        Kokkos::View<struct gpu_hmax_reach_record *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> to(reach_records, (size_t) n_active);
        Kokkos::View<const struct gpu_hmax_reach_record *, GIZMO_KOKKOS_SHARED_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> from(records_dev, (size_t) n_active);
        Kokkos::deep_copy(to, from);
    }
    return 0;
}


/* =========================================================================
 * gpu_refresh_hmax_per_type -- the per-type bands of a fresh tree (or a moment refresh) on the device.
 *
 * The host form (force_refresh_hmax_per_type_host) zeroes every local node's six bands, seeds each local element's
 * radius into its parent and takes the maximum bottom-up.  Here: zero, then each element raises its band up its chain
 * of local nodes while it grows -- an element that stops at a node finds a value at least its own there, and the lane
 * that put it there carries it on up -- which gives every node the same maximum over the elements below it (a
 * maximum is exact, whatever the order).  The radius is the shared one, force_hmax_per_type_radius.
 * 0 = done; 1 = not taken (the caller runs the host form; nothing has changed).
 * ========================================================================= */
extern "C" int gpu_refresh_hmax_per_type(int numnodestree)
{
    if(gizmo_gpu_default_space_is_host() || numnodestree <= 0) {return 1;}
    GIZMO_GPU_ENSURE_ALL_FRESH();
    gpu_particles_arena_set_site("gpu_refresh_hmax_per_type");
    gpu_particles_arena_acquire(NumPart, P, CellP);
    struct particle_data *Pp = gpu_particles_arena_P();
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    const int *father_soa = (soa && soa->father && gpu_gravity_tree_capacity() >= numnodestree) ? soa->father : NULL;
    if(!Pp || !Father || !Extnodes_base || (!father_soa && !Nodes_base)) {return 1;}
    struct NODE    *No = Nodes;
    struct extNODE *Ex = Extnodes;
    struct extNODE *Ex_base = Extnodes_base;
    const int *Fa = Father;
    const int base = All.TreeNodeIndexBase, n_nodes = numnodestree;
    const int nseed = (NumPart < All.TreeParticleSlots) ? NumPart : All.TreeParticleSlots;
    const double max_kernel_radius = (double) All.MaxKernelRadius;
    Kokkos::parallel_for("gpu_hmax_per_type_zero", n_nodes, KOKKOS_LAMBDA(const int k) {
        for(int t = 0; t < 6; t++) {Ex_base[k].hmax_per_type[t] = 0;}
    });
    Kokkos::fence();
    Kokkos::parallel_for("gpu_hmax_per_type_raise", Kokkos::RangePolicy<Kokkos::Schedule<Kokkos::Dynamic>>(0, nseed, Kokkos::ChunkSize(1)),
                         KOKKOS_LAMBDA(const int i) {
        int no = Fa[i];
        if(no < 0 || !(Pp[i].Mass > 0)) {return;}   /* a slot the tree does not hold, or a massless one */
        volatile int t = (int) Pp[i].Type;          /* a gate read from a particle field (nvc++ constant propagation) */
        if(t < 0 || t >= 6) {return;}
        const MyFloat h = (MyFloat) force_hmax_per_type_radius(Pp[i], max_kernel_radius);
        while(no >= base && no < base + n_nodes) {
            if(!gpu_atomic_raise_myfloat(&Ex[no].hmax_per_type[t], h)) {break;}
            no = father_soa ? father_soa[no - base] : No[no].u.d.father;
        }
    });
    Kokkos::fence();
    gizmo_gpu_check_last_error("gpu_hmax_per_type_raise", nseed);
    return 0;
}

int gpu_compute_all_force_softening(int mode)
{
    const int n = (mode == 1) ? NumPart : (int) ActiveParticleList.size();
    if(n <= 0) {return 1;}
    if(!gpu_domain_takes(n)) {return 0;}
    try {GIZMO_GPU_ENSURE_ALL_FRESH();} catch(...) {return 0;}

    struct particle_data *pp = P;
    if(mode == 1) {
        try {
            Kokkos::parallel_for("gpu_compute_all_force_softening_all",
                                 Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(0, n),
                                 KOKKOS_LAMBDA(const int i) {
                                     pp[i].ForceSoftening = compute_force_softening_kernel_radius_P(pp[i]);
                                 });
            Kokkos::fence("gpu_compute_all_force_softening_all");
        } catch(...) {
            try {Kokkos::fence();} catch(...) {}
            return 0;
        }
        if(gizmo_gpu_check_last_error("gpu_compute_all_force_softening_all", n) != 0) {return 0;}
        host_walk_shadow_update_device_indices(nullptr, n);
        return 1;
    }

    const size_t bytes = (size_t) n * sizeof(int);
    char *dev_buf = NULL;
    bool transient = false;
    if(bytes <= GIZMO_FORCE_UPDATE_RETAIN_CAP) {
        if(!g_finish_kick_dev_buf || g_finish_kick_dev_cap < bytes) {
            if(g_finish_kick_dev_buf) {
                Kokkos::fence();
                gizmo_gpu_free_device(g_finish_kick_dev_buf);
                g_finish_kick_dev_buf = NULL;
                g_finish_kick_dev_cap = 0;
            }
            if(!gizmo_device_has_room(bytes, 0.5)) {return 0;}
            g_finish_kick_dev_buf = (char *) gizmo_gpu_alloc_device(bytes, "gpu_force_softening_idx");
            if(!g_finish_kick_dev_buf) {return 0;}
            g_finish_kick_dev_cap = bytes;
        }
        dev_buf = g_finish_kick_dev_buf;
    } else {
        if(!gizmo_device_has_room(bytes, 0.5)) {return 0;}
        dev_buf = (char *) gizmo_gpu_alloc_device(bytes, "gpu_force_softening_idx");
        if(!dev_buf) {return 0;}
        transient = true;
    }

    auto cleanup = [&]() {
        if(transient && dev_buf) {
            try {Kokkos::fence();} catch(...) {}
            gizmo_gpu_free_device(dev_buf);
            dev_buf = NULL;
        }
    };

    int *d_idx = (int *) dev_buf;
    if(!gizmo_gpu_copy_to_device_staged(d_idx, ActiveParticleList.data(), bytes)) {
        cleanup();
        return 0;
    }
    try {
        Kokkos::parallel_for("gpu_compute_all_force_softening_active",
                             Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(0, n),
                             KOKKOS_LAMBDA(const int ii) {
                                 const int i = d_idx[ii];
                                 pp[i].ForceSoftening = compute_force_softening_kernel_radius_P(pp[i]);
                             });
        Kokkos::fence("gpu_compute_all_force_softening_active");
    } catch(...) {
        cleanup();
        return 0;
    }
    const bool ok = gizmo_gpu_check_last_error("gpu_compute_all_force_softening_active", n) == 0;
    if(ok) {host_walk_shadow_update_device_indices(d_idx, n);}
    cleanup();
    return ok;
}

#if defined(PMGRID)
/* Avoid pulling <fftw3-mpi.h> into device-compiled TUs (hipcc/nvcc lack FFTW_INCL);
 * match gravity/myfftw3.h's fftw_real type definition directly. */
#ifdef DOUBLEPRECISION_FFTW
using pm_fftw_real = double;
#else
using pm_fftw_real = float;
#endif
#ifndef fftw_real
#define fftw_real pm_fftw_real
#endif

namespace {

struct PmMeshGeometry {
    int grid, grnr;
    double scale, boxsize, lower[3], upper[3];
    int low[3], width[3], wrap[3];

    KOKKOS_INLINE_FUNCTION bool particle(const particle_data &p, int cell[3], double frac[3], bool deposit) const
    {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        for(int d = 0; d < 3; ++d) {
            MyDouble x = p.Pos[d];
            double scaled;
            if(grnr < 0) {
                /* WRAP_POSITION_UNIFORM_BOX with the same MyDouble assignment as periodic PM. */
                double wrapped = x;
                while(wrapped >= boxsize) {wrapped -= boxsize;}
                while(wrapped < 0) {wrapped += boxsize;}
                x = wrapped;
                /* Periodic to_slab_fac is MyFloat, so preserve the original multiply's type. */
                scaled = (MyFloat) scale * x;
            } else {
                if(x < lower[d] || x >= upper[d]) {return false;}
                scaled = scale * (x - lower[d]);
            }
            if(!(scaled >= 0 && scaled <= grid)) {return false;}
            const int raw = (int) scaled;
            cell[d] = (grnr < 0 && raw == grid) ? 0 : raw;
            /* The periodic deposit subtracts the wrapped index; readout subtracts the raw one. */
            frac[d] = scaled - (deposit ? cell[d] : raw);
        }
        return true;
    }

    KOKKOS_INLINE_FUNCTION int corner(const int cell[3], int c) const
    {
        int offset = 0;
        for(int d = 0; d < 3; ++d) {
            const int x = cell[d] + ((c >> (2 - d)) & 1);
            const int j = (wrap[d] && x == grid) ? 0 : x - low[d] + wrap[d];
            offset = offset * width[d] + j;
        }
        return offset;
    }
};

struct PmCellExtent {
    using value_type = int[];
    const unsigned int value_count = 8;
    PmMeshGeometry geom;
    const particle_data *pp;

    KOKKOS_INLINE_FUNCTION void init(value_type v) const
    {
        for(int d = 0; d < 6; ++d) {v[d] = INT_MAX;}
        v[6] = v[7] = 0;
    }
    KOKKOS_INLINE_FUNCTION void join(value_type a, const value_type b) const
    {
        for(int d = 0; d < 6; ++d) {if(b[d] < a[d]) {a[d] = b[d];}}
        a[6] += b[6];
        a[7] |= b[7];
    }
    KOKKOS_INLINE_FUNCTION void operator()(int i, value_type v) const
    {
        int cell[3];
        double frac[3];
        if(!geom.particle(pp[i], cell, frac, true)) {
            if(geom.grnr < 0) {v[7] = 1;}
            return;
        }
        for(int d = 0; d < 3; ++d) {
            if(cell[d] < v[d]) {v[d] = cell[d];}
            if(-cell[d] < v[d + 3]) {v[d + 3] = -cell[d];}
        }
        ++v[6];
    }
};

struct PmRegionExtent {
    using value_type = double[];
    const unsigned int value_count = 12;
    const particle_data *pp;

    KOKKOS_INLINE_FUNCTION void init(value_type v) const
    {
        for(int j = 0; j < 12; ++j) {v[j] = 1.e36;}
    }
    KOKKOS_INLINE_FUNCTION void join(value_type a, const value_type b) const
    {
        for(int j = 0; j < 12; ++j) {if(b[j] < a[j]) {a[j] = b[j];}}
    }
    KOKKOS_INLINE_FUNCTION void operator()(int i, value_type v) const
    {
        int nreg = 1;
#ifdef PM_PLACEHIGHRESREGION
        if((1 << pp[i].Type) & PM_PLACEHIGHRESREGION) {nreg = 2;}
#endif
        for(int r = 0; r < nreg; ++r) {
            for(int d = 0; d < 3; ++d) {
                const double x = pp[i].Pos[d];
                if(x < v[6*r + d]) {v[6*r + d] = x;}
                if(-x < v[6*r + d + 3]) {v[6*r + d + 3] = -x;}
            }
        }
    }
};

using PmExec = Kokkos::DefaultExecutionSpace;
using PmSpace = PmExec::memory_space;

template<class T>
using PmDeviceView = Kokkos::View<T *, PmSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

template<class T>
using PmHostView = Kokkos::View<T *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

template <class T>
KOKKOS_INLINE_FUNCTION void pm_add_readout(T &particle_value, double field_value)
{
#if defined(__CUDA_ARCH__)
    particle_value = __dadd_rn(particle_value, field_value);
#else
    particle_value += field_value;
#endif
}

/* Note: CIC density deposit accumulates in double (native hardware FP64 atomicAdd on both
 * AMD gfx90a and NVIDIA sm_100, eliminating software float CAS livelock on dense zoom cores)
 * and narrows to fftw_real at compaction time. */

struct GpuPmPool {
    void  *workspace = nullptr;
    size_t workspace_cap = 0;
    void  *field = nullptr;
    size_t field_cap = 0;
    void  *host_idx = nullptr;
    size_t host_idx_cap = 0;
    bool   host_idx_pinned = false;
    void  *host_rho = nullptr;
    size_t host_rho_cap = 0;
    bool   host_rho_pinned = false;
    bool   in_use = false;
};

static GpuPmPool g_pm_pool;
static constexpr size_t GIZMO_PM_DEV_WORK_RETAIN_CAP  = 256ULL * 1024ULL * 1024ULL;
static constexpr size_t GIZMO_PM_DEV_FIELD_RETAIN_CAP = 64ULL  * 1024ULL * 1024ULL;
static constexpr size_t GIZMO_PM_HOST_RETAIN_CAP      = 64ULL  * 1024ULL * 1024ULL;

static inline size_t pm_align16(size_t n) {return (n + 15ULL) & ~15ULL;}

static inline bool pm_checked_mul(size_t a, size_t b, size_t *out)
{
    if(a != 0 && b > SIZE_MAX / a) {return false;}
    *out = a * b;
    return true;
}

static inline bool pm_checked_add(size_t a, size_t b, size_t *out)
{
    if(b > SIZE_MAX - a) {return false;}
    *out = a + b;
    return true;
}

static void pm_free_host_buf(void *ptr, bool pinned)
{
    if(!ptr) {return;}
    if(pinned) {gizmo_gpu_free_pinned_host(ptr);}
    else {free(ptr);}
}

static void *pm_acquire_dev_buf(bool use_pool, void *&pool_ptr, size_t &pool_cap, size_t retain_cap,
                                size_t need, const char *label, bool &owns_out)
{
    owns_out = false;
    if(need == 0) {return nullptr;}
    if(use_pool && pool_ptr && pool_cap >= need) {return pool_ptr;}
    if(use_pool && need <= retain_cap) {
        if(pool_ptr) {
            gizmo_gpu_free_device(pool_ptr);
            pool_ptr = nullptr;
            pool_cap = 0;
        }
        void *p = gizmo_gpu_alloc_device(need, label);
        if(p) {
            pool_ptr = p;
            pool_cap = need;
            return p;
        }
        return nullptr;
    }
    void *p = gizmo_gpu_alloc_device(need, label);
    if(p) {owns_out = true;}
    return p;
}

static void *pm_acquire_host_buf(bool use_pool, void *&pool_ptr, size_t &pool_cap, bool &pool_pinned,
                                 size_t need, const char *label, bool &owns_out, bool &pinned_out)
{
    owns_out = false;
    pinned_out = false;
    if(need == 0) {return nullptr;}
    if(use_pool && pool_ptr && pool_cap >= need) {
        pinned_out = pool_pinned;
        return pool_ptr;
    }
    const bool allow_pin = !gizmo_gpu_default_space_is_host() && (need <= GIZMO_PM_HOST_RETAIN_CAP);
    if(use_pool && need <= GIZMO_PM_HOST_RETAIN_CAP) {
        if(pool_ptr) {
            pm_free_host_buf(pool_ptr, pool_pinned);
            pool_ptr = nullptr;
            pool_cap = 0;
            pool_pinned = false;
        }
        void *p = allow_pin ? gizmo_gpu_alloc_pinned_host(need, label) : nullptr;
        bool pin = (p != nullptr);
        if(!p) {p = malloc(need);}
        if(p) {
            pool_ptr = p;
            pool_cap = need;
            pool_pinned = pin;
            pinned_out = pin;
            return p;
        }
        return nullptr;
    }
    void *p = allow_pin ? gizmo_gpu_alloc_pinned_host(need, label) : nullptr;
    bool pin = (p != nullptr);
    if(!p) {p = malloc(need);}
    if(p) {
        owns_out = true;
        pinned_out = pin;
    }
    return p;
}

template <class KeyT>
struct PmSparsePair {
    KeyT key;
    int  corner;
};

template <class KeyT>
static PmSparsePair<KeyT> *pm_sparse_radix_sort(PmSparsePair<KeyT> *a, PmSparsePair<KeyT> *b,
                                                int *hist, int n, int key_bits)
{
    constexpr int kTile = 256;
    const int n_tiles = (n + kTile - 1) / kTile;
    const int n_hist = 16 * n_tiles;
    PmSparsePair<KeyT> *src = a;
    PmSparsePair<KeyT> *dst = b;
    for(int shift = 0; shift < key_bits; shift += 4) {
        Kokkos::parallel_for("gpu_pm_radix_hist", Kokkos::RangePolicy<PmExec>(0, n_tiles),
            KOKKOS_LAMBDA(int t) {
                int c[16];
                for(int d = 0; d < 16; ++d) {c[d] = 0;}
                const int lo = t * kTile;
                const int hi = (lo + kTile < n) ? (lo + kTile) : n;
                for(int k = lo; k < hi; ++k) {
                    const int dig = (int)((src[k].key >> shift) & (KeyT) 15u);
                    ++c[dig];
                }
                for(int d = 0; d < 16; ++d) {hist[d * n_tiles + t] = c[d];}
            });
        Kokkos::parallel_scan("gpu_pm_radix_scan", Kokkos::RangePolicy<PmExec>(0, n_hist),
            KOKKOS_LAMBDA(int idx, int &sum, bool final) {
                const int v = hist[idx];
                if(final) {hist[idx] = sum;}
                sum += v;
            });
        Kokkos::parallel_for("gpu_pm_radix_place", Kokkos::RangePolicy<PmExec>(0, n_tiles),
            KOKKOS_LAMBDA(int t) {
                int off[16];
                for(int d = 0; d < 16; ++d) {off[d] = hist[d * n_tiles + t];}
                const int lo = t * kTile;
                const int hi = (lo + kTile < n) ? (lo + kTile) : n;
                for(int k = lo; k < hi; ++k) {
                    const PmSparsePair<KeyT> item = src[k];
                    const int dig = (int)((item.key >> shift) & (KeyT) 15u);
                    dst[off[dig]++] = item;
                }
            });
        PmSparsePair<KeyT> *tmp = src;
        src = dst;
        dst = tmp;
    }
    return src;
}

static void pm_sparse_deposit_team(const PmMeshGeometry &geom, const particle_data *pp, int n_valid,
                                   const int *valid_pid, const int *sparse_corner_map, double *rho, int count)
{
    Kokkos::parallel_for("gpu_pm_sparse_zero", Kokkos::RangePolicy<PmExec>(0, count),
        KOKKOS_LAMBDA(int j) {rho[j] = 0.0;});
    constexpr int kTeamSize = 256;
    const int nteams = (n_valid + kTeamSize - 1) / kTeamSize;
    using PmTeamPolicy = Kokkos::TeamPolicy<PmExec>;
    using PmMember = PmTeamPolicy::member_type;
    const size_t team_scratch_bytes =
        Kokkos::View<double *, PmExec::scratch_memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>::shmem_size(8)
      + Kokkos::View<int *, PmExec::scratch_memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>::shmem_size(10);
    PmTeamPolicy team_pol(nteams, kTeamSize);
    team_pol.set_scratch_size(0, Kokkos::PerTeam(team_scratch_bytes));
    Kokkos::parallel_for("gpu_pm_sparse_deposit", team_pol, KOKKOS_LAMBDA(const PmMember &team) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
        Kokkos::View<double *, PmExec::scratch_memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
            s_sum(team.team_scratch(0), 8);
        Kokkos::View<int *, PmExec::scratch_memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
            s_meta(team.team_scratch(0), 10); /* [0]=base_cid, [1]=has_base, [2..9]=cids */
        const int r = team.team_rank();
        const int p = team.league_rank() * kTeamSize + r;
        if(r < 8) {s_sum(r) = 0.0;}
        if(r == 0) {s_meta(0) = -1; s_meta(1) = 0;}
        team.team_barrier();

        const bool valid = (p < n_valid);
        const int i = valid ? (valid_pid ? valid_pid[p] : p) : 0;
        const size_t base = (size_t) p * 8u;
        const int base_cid = valid ? sparse_corner_map[base] : -1;

        if(r == 0 && valid) {
            s_meta(0) = base_cid;
            s_meta(1) = 1;
            for(int c = 0; c < 8; ++c) {s_meta(2 + c) = sparse_corner_map[base + (size_t) c];}
        }
        team.team_barrier();

        const int team_base = s_meta(0);
        if(valid) {
            const double mass = pp[i].GravitatingMass();
            if(mass > 0.0) {
                int cell[3];
                double f[3];
                geom.particle(pp[i], cell, f, true);
                if(team_base >= 0 && base_cid == team_base) {
                    for(int c = 0; c < 8; ++c) {
                        const double term = mass * ((c & 4) ? f[0] : 1.0 - f[0])
                                                 * ((c & 2) ? f[1] : 1.0 - f[1])
                                                 * ((c & 1) ? f[2] : 1.0 - f[2]);
                        Kokkos::atomic_add(&s_sum(c), term);
                    }
                } else {
                    for(int c = 0; c < 8; ++c) {
                        const int cid = sparse_corner_map[base + (size_t) c];
                        const double term = mass * ((c & 4) ? f[0] : 1.0 - f[0])
                                                 * ((c & 2) ? f[1] : 1.0 - f[1])
                                                 * ((c & 1) ? f[2] : 1.0 - f[2]);
                        Kokkos::atomic_add(rho + cid, term);
                    }
                }
            }
        }
        team.team_barrier();

        if(r < 8 && s_meta(1)) {
            const double val = s_sum(r);
            if(val != 0.0) {Kokkos::atomic_add(rho + s_meta(2 + r), val);}
        }
    });
}

/* Fast sparse builder for grid <= 1625 (30-bit cell key packed with 32-bit corner id into uint64_t,
 * sorted via Kokkos::sort / rocPRIM / Thrust hardware radix sort). */
static int pm_sparse_build_mesh_packed64(const PmMeshGeometry &geom, const particle_data *pp,
                                         int n_valid, int *valid_pid, int *sparse_corner_map,
                                         uint64_t *packed, uint64_t *gidx_dev,
                                         uint64_t **gidx_dev_out, double **rho_dev_out)
{
    const int M = n_valid * 8;
    const uint64_t grid_u = (uint64_t) geom.grid;
    const uint64_t pitch  = 2ULL * (grid_u / 2ULL + 1ULL);

    Kokkos::parallel_for("gpu_pm_sparse_emit64", Kokkos::RangePolicy<PmExec>(0, n_valid),
        KOKKOS_LAMBDA(int p) {
            const int i = valid_pid ? valid_pid[p] : p;
            int cell[3];
            double f[3];
            geom.particle(pp[i], cell, f, true);
            for(int c = 0; c < 8; ++c) {
                int ax = cell[0] + ((c >> 2) & 1);
                int ay = cell[1] + ((c >> 1) & 1);
                int az = cell[2] + (c & 1);
                if(geom.grnr < 0) {
                    if(ax == geom.grid) {ax = 0;}
                    if(ay == geom.grid) {ay = 0;}
                    if(az == geom.grid) {az = 0;}
                }
                const uint64_t key = ((uint64_t) ax * grid_u + (uint64_t) ay) * grid_u + (uint64_t) az;
                const uint32_t corner_id = (uint32_t)((p << 3) | c);
                packed[corner_id] = (key << 32) | (uint64_t) corner_id;
            }
        });

    Kokkos::sort(PmExec(), PmDeviceView<uint64_t>(packed, (size_t) M));

    int count = 0;
    Kokkos::parallel_scan("gpu_pm_sparse_dedup64", Kokkos::RangePolicy<PmExec>(0, M),
        KOKKOS_LAMBDA(int k, int &sum, bool final) {
            const uint64_t pk = packed[k];
            const uint64_t key = pk >> 32;
            const bool is_head = (k == 0) || (key != (packed[k - 1] >> 32));
            if(is_head) {++sum;}
            if(final) {
                const int cid = sum - 1;
                sparse_corner_map[(int)(pk & 0xFFFFFFFFull)] = cid;
                if(is_head) {
                    const uint64_t az  = key % grid_u;
                    const uint64_t tmp = key / grid_u;
                    const uint64_t ay  = tmp % grid_u;
                    const uint64_t ax  = tmp / grid_u;
                    gidx_dev[cid] = pitch * (grid_u * ax + ay) + az;
                }
            }
        }, count);

    double *rho = reinterpret_cast<double *>(packed);
    pm_sparse_deposit_team(geom, pp, n_valid, valid_pid, sparse_corner_map, rho, count);

    *gidx_dev_out = gidx_dev;
    *rho_dev_out  = rho;
    return count;
}

template <class KeyT>
static int pm_sparse_build_mesh(const PmMeshGeometry &geom, const particle_data *pp, int npart_local,
                                int n_valid, int *valid_pid, int *sparse_corner_map,
                                PmSparsePair<KeyT> *pairs_a, PmSparsePair<KeyT> *pairs_b, int *hist,
                                uint64_t **gidx_dev_out, double **rho_dev_out)
{
    const int M = n_valid * 8;
    const uint64_t grid_u = (uint64_t) geom.grid;
    const uint64_t pitch  = 2ULL * (grid_u / 2ULL + 1ULL);
    const uint64_t max_key = grid_u * grid_u * grid_u - 1ULL;
    int key_bits = 1;
    while(key_bits < 64 && (max_key >> key_bits) != 0ULL) {++key_bits;}

    Kokkos::parallel_for("gpu_pm_sparse_emit", Kokkos::RangePolicy<PmExec>(0, n_valid),
        KOKKOS_LAMBDA(int p) {
            const int i = valid_pid ? valid_pid[p] : p;
            int cell[3];
            double f[3];
            geom.particle(pp[i], cell, f, true);
            for(int c = 0; c < 8; ++c) {
                int ax = cell[0] + ((c >> 2) & 1);
                int ay = cell[1] + ((c >> 1) & 1);
                int az = cell[2] + (c & 1);
                if(geom.grnr < 0) {
                    if(ax == geom.grid) {ax = 0;}
                    if(ay == geom.grid) {ay = 0;}
                    if(az == geom.grid) {az = 0;}
                }
                const KeyT key = (KeyT)(((uint64_t) ax * grid_u + (uint64_t) ay) * grid_u + (uint64_t) az);
                const int corner_id = (p << 3) | c;
                pairs_a[corner_id] = {key, corner_id};
            }
        });
    (void) npart_local;

    PmSparsePair<KeyT> *sorted = pm_sparse_radix_sort<KeyT>(pairs_a, pairs_b, hist, M, key_bits);
    PmSparsePair<KeyT> *other  = (sorted == pairs_a) ? pairs_b : pairs_a;
    uint64_t *gidx_dev = reinterpret_cast<uint64_t *>(other);

    int count = 0;
    Kokkos::parallel_scan("gpu_pm_sparse_dedup", Kokkos::RangePolicy<PmExec>(0, M),
        KOKKOS_LAMBDA(int k, int &sum, bool final) {
            const bool is_head = (k == 0) || (sorted[k].key != sorted[k - 1].key);
            if(is_head) {++sum;}
            if(final) {
                const int cid = sum - 1;
                sparse_corner_map[sorted[k].corner] = cid;
                if(is_head) {
                    const uint64_t key = (uint64_t) sorted[k].key;
                    const uint64_t az  = key % grid_u;
                    const uint64_t tmp = key / grid_u;
                    const uint64_t ay  = tmp % grid_u;
                    const uint64_t ax  = tmp / grid_u;
                    gidx_dev[cid] = pitch * (grid_u * ax + ay) + az;
                }
            }
        }, count);

    double *rho = reinterpret_cast<double *>(sorted);
    pm_sparse_deposit_team(geom, pp, n_valid, valid_pid, sparse_corner_map, rho, count);

    *gidx_dev_out = gidx_dev;
    *rho_dev_out  = rho;
    return count;
}

} // namespace

extern "C" int gpu_pm_pool_trim_if_idle(void)
{
    if(g_pm_pool.in_use) {return 0;}
    int trimmed = 0;
    if(g_pm_pool.workspace || g_pm_pool.field) {
        Kokkos::fence("gpu_pm_pool_trim");
        if(g_pm_pool.workspace) {gizmo_gpu_free_device(g_pm_pool.workspace); g_pm_pool.workspace = nullptr; g_pm_pool.workspace_cap = 0; trimmed = 1;}
        if(g_pm_pool.field)     {gizmo_gpu_free_device(g_pm_pool.field);     g_pm_pool.field     = nullptr; g_pm_pool.field_cap     = 0; trimmed = 1;}
    }
    if(g_pm_pool.host_idx) {
        pm_free_host_buf(g_pm_pool.host_idx, g_pm_pool.host_idx_pinned);
        g_pm_pool.host_idx = nullptr; g_pm_pool.host_idx_cap = 0; g_pm_pool.host_idx_pinned = false;
        trimmed = 1;
    }
    if(g_pm_pool.host_rho) {
        pm_free_host_buf(g_pm_pool.host_rho, g_pm_pool.host_rho_pinned);
        g_pm_pool.host_rho = nullptr; g_pm_pool.host_rho_cap = 0; g_pm_pool.host_rho_pinned = false;
        trimmed = 1;
    }
    return trimmed;
}

struct GpuPmMesh {
    PmMeshGeometry geom{};
    bool uses_pool = false;
    bool sparse_mode = false;
    void *workspace = nullptr;
    bool owns_workspace = false;
    void *field = nullptr;
    bool owns_field = false;
    uint64_t *host_idx = nullptr;
    bool owns_host_idx = false;
    bool host_idx_pinned = false;
    fftw_real *host_rho = nullptr;
    bool owns_host_rho = false;
    bool host_rho_pinned = false;
    int *map = nullptr;                 /* dense: cell -> 1-based compact id */
    int *sparse_corner_map = nullptr;   /* sparse: (p<<3)|c -> 0-based compact id */
    int *valid_pid = nullptr;           /* sparse: compact valid particle indices when n_valid < NumPart */
    int n_valid = 0;
    int count = 0;

    ~GpuPmMesh()
    {
        if(owns_workspace || owns_field) {
            try {Kokkos::fence("gpu_pm_mesh_release");} catch(...) {}
        }
        if(owns_field && field)         {gizmo_gpu_free_device(field);}
        if(owns_workspace && workspace) {gizmo_gpu_free_device(workspace);}
        if(owns_host_idx && host_idx)   {pm_free_host_buf(host_idx, host_idx_pinned);}
        if(owns_host_rho && host_rho)   {pm_free_host_buf(host_rho, host_rho_pinned);}
        if(uses_pool)                   {g_pm_pool.in_use = false;}
    }
};

int gpu_pm_region_extent(double xmin[2][3], double xmax[2][3])
{
    if(!gpu_domain_takes(NumPart)) {return 0;}
    double v[12];
    try {
        Kokkos::parallel_reduce("gpu_pm_region_extent", Kokkos::RangePolicy<PmExec>(0, NumPart),
                                PmRegionExtent{12, P}, PmHostView<double>(v, 12));
    } catch(...) {
        scan_recover("gpu_pm_region_extent");
        return 0;
    }
    if(gizmo_gpu_check_last_error("gpu_pm_region_extent", NumPart)) {return 0;}
    for(int r = 0; r < 2; ++r) {
        for(int d = 0; d < 3; ++d) {xmin[r][d] = v[6*r+d]; xmax[r][d] = -v[6*r+d+3];}
    }
    return 1;
}

int gpu_pm_check_bounds(int grnr, long *count, int *first)
{
    if(!gpu_domain_takes(NumPart)) {return 0;}
    GIZMO_GPU_ENSURE_ALL_FRESH();
    particle_data *pp = P;
    try {
        Kokkos::parallel_reduce("gpu_pm_bounds", Kokkos::RangePolicy<PmExec>(0, NumPart),
            KOKKOS_LAMBDA(int i, long &bad, int &index) {
#ifdef PM_PLACEHIGHRESREGION
                if(grnr == 1 && !pmforce_is_particle_high_res(pp[i].Type, pp[i].Pos)) {return;}
#endif
                for(int d = 0; d < 3; ++d) {
                    const double x = pp[i].Pos[d];
                    if(x < All.Xmintot[grnr][d] || x > All.Xmaxtot[grnr][d]) {
                        ++bad;
                        if(i < index) {index = i;}
                        break;
                    }
                }
            }, Kokkos::Sum<long>(*count), Kokkos::Min<int>(*first));
    } catch(...) {
        scan_recover("gpu_pm_bounds");
        return 0;
    }
    return !gizmo_gpu_check_last_error("gpu_pm_bounds", NumPart);
}

/* The mesh cell map stays in HBM (dense bbox for compact ranks, sparse radix-sorted corner map
 * for wide outer-halo ranks). Only touched cell global indices and densities cross to the host.
 * Host FFTW/MPI returns the same compact cell order for each readout field. */
GpuPmMesh *gpu_pm_mesh_prepare(int grid, int grnr, double scale, int components)
{
    if(!gpu_domain_takes(NumPart) || NumPart <= 0 || NumPart > INT_MAX / 8 || grid <= 0 || components <= 0) {return nullptr;}
    PmMeshGeometry geom{};
    geom.grid = grid;
    geom.grnr = grnr;
    geom.scale = scale;
    geom.boxsize = All.BoxSize;
    if(grnr >= 0) {
        for(int d = 0; d < 3; ++d) {
            geom.lower[d] = All.Corner[grnr][d];
            geom.upper[d] = All.UpperCorner[grnr][d];
        }
    }
    std::unique_ptr<GpuPmMesh> mesh(new(std::nothrow) GpuPmMesh);
    if(!mesh) {return nullptr;}
    /* Acquire persistent pool lease BEFORE any device allocation so OOM retry hooks cannot trim
     * the buffers currently leased by this call. RAII ~GpuPmMesh always releases the lease. */
    if(!g_pm_pool.in_use) {
        g_pm_pool.in_use = true;
        mesh->uses_pool = true;
    }
    const particle_data *pp = P;
    try {
        int extent[8];
        Kokkos::parallel_reduce("gpu_pm_cell_extent", Kokkos::RangePolicy<PmExec>(0, NumPart),
                                PmCellExtent{8, geom, pp}, PmHostView<int>(extent, 8));
        if(gizmo_gpu_check_last_error("gpu_pm_cell_extent", NumPart) || extent[7] || extent[6] <= 0) {return nullptr;}
        /* The host's serial CIC deposit has a fixed particle order. */
        if(!gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, extent[6])) {return nullptr;}

        const int n_valid = extent[6];
        constexpr long long max_dense_cells = 8388608;
        long long volume = 1;
        bool dense_fits = true;
        for(int d = 0; d < 3; ++d) {
            const int high = -extent[d + 3];
            geom.low[d] = extent[d];
            if(grnr >= 0 && high + 1 >= grid) {return nullptr;}
            geom.wrap[d] = (grnr < 0 && high + 1 == grid);
            /* On a wrap, put cell zero first so compact indices are in FFT slab order.
             * If the interval already starts at zero, represent each cell only once. */
            if(geom.wrap[d] && geom.low[d] == 0) {geom.low[d] = 1;}
            geom.width[d] = high + 2 - geom.low[d];
            if(geom.width[d] <= 0 || volume > max_dense_cells / geom.width[d]) {dense_fits = false;}
            else {volume *= geom.width[d];}
        }
        /* Keep normal ranks in fast dense mode up to 8M cells, but route tiny-N wide-bbox ranks to sparse mode. */
        if(dense_fits && volume > 262144LL && volume > 64LL * (long long) n_valid) {dense_fits = false;}

        int count = 0;
        uint64_t *gidx_dev = nullptr;
        fftw_real *compact = nullptr;

        if(dense_fits) {
            const int nmesh = (int) volume;
            size_t work_bytes = 0, field_bound = 0, need_new = 0;
            if(!pm_checked_mul((size_t) nmesh, sizeof(double) + 2 * sizeof(int), &work_bytes) ||
               !pm_checked_mul((size_t) nmesh, (size_t) components * sizeof(fftw_real), &field_bound)) {return nullptr;}
            const size_t work_add  = (mesh->uses_pool && g_pm_pool.workspace && g_pm_pool.workspace_cap >= work_bytes) ? 0 : work_bytes;
            const size_t field_add = (mesh->uses_pool && g_pm_pool.field && g_pm_pool.field_cap >= field_bound) ? 0 : field_bound;
            if(!pm_checked_add(work_add, field_add, &need_new)) {return nullptr;}
            if(need_new > 0 && !gizmo_device_has_room(need_new, 0.5)) {return nullptr;}
            mesh->workspace = pm_acquire_dev_buf(mesh->uses_pool, g_pm_pool.workspace, g_pm_pool.workspace_cap,
                                                 GIZMO_PM_DEV_WORK_RETAIN_CAP, work_bytes, "pm_cic_mesh", mesh->owns_workspace);
            if(!mesh->workspace) {return nullptr;}
            auto *rho = static_cast<double *>(mesh->workspace);
            int *map = reinterpret_cast<int *>(rho + nmesh);
            int *slots = map + nmesh;
            Kokkos::parallel_for("gpu_pm_zero", Kokkos::RangePolicy<PmExec>(0, nmesh),
                                 KOKKOS_LAMBDA(int j) {rho[j] = 0.0; map[j] = 0;});
            /* Team-coalesced CIC deposit: Peano-ordered zoom particles cluster heavily into a few
             * central PM cells. Combine matching-cell particles in team scratch (256x atomic reduction)
             * and flush once per team via native FP64 atomic_add; straddling particles use direct FP64
             * atomic_add without software CAS livelock. */
            constexpr int kTeamSize = 256;
            const int nteams = (NumPart + kTeamSize - 1) / kTeamSize;
            using PmTeamPolicy = Kokkos::TeamPolicy<PmExec>;
            using PmMember = PmTeamPolicy::member_type;
            const size_t team_scratch_bytes =
                Kokkos::View<double *, PmExec::scratch_memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>::shmem_size(8)
              + Kokkos::View<int *, PmExec::scratch_memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>::shmem_size(10);
            PmTeamPolicy team_pol(nteams, kTeamSize);
            team_pol.set_scratch_size(0, Kokkos::PerTeam(team_scratch_bytes));
            const int npart_local = NumPart;
            Kokkos::parallel_for("gpu_pm_deposit", team_pol, KOKKOS_LAMBDA(const PmMember &team) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
                Kokkos::View<double *, PmExec::scratch_memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
                    s_sum(team.team_scratch(0), 8);
                Kokkos::View<int *, PmExec::scratch_memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
                    s_meta(team.team_scratch(0), 10); /* [0]=base_slot, [1]=any_fast, [2..9]=corners */
                const int r = team.team_rank();
                const int i = team.league_rank() * kTeamSize + r;
                if(r < 8) {s_sum(r) = 0.0;}
                if(r == 0) {s_meta(0) = -1; s_meta(1) = 0;}
                team.team_barrier();

                int cell[3] = {0, 0, 0};
                double f[3] = {0.0, 0.0, 0.0};
                const bool valid = (i < npart_local) && geom.particle(pp[i], cell, f, true);
                const int base_slot = valid ? geom.corner(cell, 0) : -1;
                const double mass = valid ? pp[i].GravitatingMass() : 0.0;

                if(r == 0 && valid) {
                    s_meta(0) = base_slot;
                    for(int c = 0; c < 8; ++c) {s_meta(2 + c) = geom.corner(cell, c);}
                }
                team.team_barrier();

                const int team_base = s_meta(0);
                if(valid) {
                    if(team_base >= 0 && base_slot == team_base) {
                        if(r == 0) {s_meta(1) = 1;}
                        if(mass > 0.0) {
                            for(int c = 0; c < 8; ++c) {
                                const double term = mass * ((c & 4) ? f[0] : 1.0 - f[0])
                                                         * ((c & 2) ? f[1] : 1.0 - f[1])
                                                         * ((c & 1) ? f[2] : 1.0 - f[2]);
                                Kokkos::atomic_add(&s_sum(c), term);
                            }
                        }
                    } else {
                        for(int c = 0; c < 8; ++c) {
                            const int j = geom.corner(cell, c);
                            if(!Kokkos::atomic_load(map + j)) {Kokkos::atomic_store(map + j, 1);}
                            if(mass <= 0.0) {continue;}
                            const double term = mass * ((c & 4) ? f[0] : 1.0 - f[0])
                                                     * ((c & 2) ? f[1] : 1.0 - f[1])
                                                     * ((c & 1) ? f[2] : 1.0 - f[2]);
                            Kokkos::atomic_add(rho + j, term);
                        }
                    }
                }
                team.team_barrier();

                if(r < 8 && s_meta(1)) {
                    const int j = s_meta(2 + r);
                    if(!Kokkos::atomic_load(map + j)) {Kokkos::atomic_store(map + j, 1);}
                    const double val = s_sum(r);
                    if(val != 0.0) {Kokkos::atomic_add(rho + j, val);}
                }
            });
            Kokkos::parallel_scan("gpu_pm_compact_cells", Kokkos::RangePolicy<PmExec>(0, nmesh),
                KOKKOS_LAMBDA(int j, int &sum, bool final) {
                    if(map[j]) {
                        if(final) {map[j] = sum + 1; slots[sum] = j;}
                        ++sum;
                    }
                }, count);
            if(gizmo_gpu_check_last_error("gpu_pm_deposit", NumPart) || count <= 0) {return nullptr;}
            size_t field_bytes = 0;
            if(!pm_checked_mul((size_t) count, (size_t) components * sizeof(fftw_real), &field_bytes)) {return nullptr;}
            mesh->field = pm_acquire_dev_buf(mesh->uses_pool, g_pm_pool.field, g_pm_pool.field_cap,
                                             GIZMO_PM_DEV_FIELD_RETAIN_CAP, field_bytes, "pm_cic_field", mesh->owns_field);
            if(!mesh->field) {return nullptr;}
            compact = static_cast<fftw_real *>(mesh->field);
            Kokkos::parallel_for("gpu_pm_compact_density", Kokkos::RangePolicy<PmExec>(0, count),
                                 KOKKOS_LAMBDA(int j) {compact[j] = (fftw_real) rho[slots[j]];});
            /* rho[] is dead once compact[] is populated; reuse its 8-byte slots for GPU globalindex encode. */
            gidx_dev = reinterpret_cast<uint64_t *>(rho);
            const uint64_t pitch = 2ULL * ((uint64_t) geom.grid / 2ULL + 1ULL);
            Kokkos::parallel_for("gpu_pm_encode_gidx", Kokkos::RangePolicy<PmExec>(0, count),
                KOKKOS_LAMBDA(int j) {
                    int slot = slots[j];
                    int axis[3];
                    for(int d = 2; d >= 0; --d) {
                        const int rel = slot % geom.width[d];
                        slot /= geom.width[d];
                        axis[d] = (geom.wrap[d] && rel == 0) ? 0 : geom.low[d] + rel - geom.wrap[d];
                    }
                    gidx_dev[j] = pitch * ((uint64_t) geom.grid * (uint64_t) axis[0] + (uint64_t) axis[1]) + (uint64_t) axis[2];
                });
            mesh->map = map;
            mesh->sparse_mode = false;
        } else {
            /* Sparse GPU mode for wide outer-halo ranks whose 3D bounding box exceeds max_dense_cells.
             * Uses packed uint64 Kokkos::sort (rocPRIM/Thrust radix sort) for grid <= 1625 and
             * team-coalesced LDS scratch deposit so outer-halo ranks stay on GPU in O(ms). */
            if(n_valid > INT_MAX / 8 || (uint64_t) grid > 65535ULL) {return nullptr;}
            const size_t M = (size_t) n_valid * 8u;
            const bool use_u32_key = ((uint64_t) grid * (uint64_t) grid * (uint64_t) grid <= (uint64_t) UINT32_MAX);
            size_t cmap_bytes = 0, pid_bytes = 0, pair_bytes = 0, hist_bytes = 0, sort_extra = 0;
            size_t off_pid = 0, off_pa = 0, off_pb = 0, off_hist = 0, work_bytes = 0, field_bound = 0, need_new = 0;
            if(!pm_checked_mul(M, sizeof(int), &cmap_bytes)) {return nullptr;}
            if(n_valid < NumPart && !pm_checked_mul((size_t) n_valid, sizeof(int), &pid_bytes)) {return nullptr;}
            if(use_u32_key) {
                if(!pm_checked_mul(M, sizeof(uint64_t), &pair_bytes)) {return nullptr;}
                if(!pm_checked_mul(2u, pair_bytes, &sort_extra)) {return nullptr;} /* Kokkos::sort internal temp */
            } else {
                const size_t n_tiles = (M + 255u) / 256u;
                size_t n_hist = 0;
                if(!pm_checked_mul(16u, n_tiles, &n_hist) || n_hist > (size_t) INT_MAX) {return nullptr;}
                if(!pm_checked_mul(M, sizeof(PmSparsePair<uint64_t>), &pair_bytes) ||
                   !pm_checked_mul(n_hist, sizeof(int), &hist_bytes)) {return nullptr;}
            }
            off_pid = pm_align16(cmap_bytes);
            if(!pm_checked_add(off_pid, pm_align16(pid_bytes), &off_pa)) {return nullptr;}
            if(!pm_checked_add(off_pa, pm_align16(pair_bytes), &off_pb)) {return nullptr;}
            if(!pm_checked_add(off_pb, pm_align16(pair_bytes), &off_hist)) {return nullptr;}
            if(!pm_checked_add(off_hist, pm_align16(hist_bytes), &work_bytes)) {return nullptr;}
            if(!pm_checked_mul(M, (size_t) components * sizeof(fftw_real), &field_bound)) {return nullptr;}
            const size_t work_add  = (mesh->uses_pool && g_pm_pool.workspace && g_pm_pool.workspace_cap >= work_bytes) ? 0 : work_bytes;
            const size_t field_add = (mesh->uses_pool && g_pm_pool.field && g_pm_pool.field_cap >= field_bound) ? 0 : field_bound;
            if(!pm_checked_add(work_add, field_add, &need_new)) {return nullptr;}
            if(!pm_checked_add(need_new, sort_extra, &need_new)) {return nullptr;}
            if(need_new > 0 && !gizmo_device_has_room(need_new, 0.5)) {return nullptr;}
            mesh->workspace = pm_acquire_dev_buf(mesh->uses_pool, g_pm_pool.workspace, g_pm_pool.workspace_cap,
                                                 GIZMO_PM_DEV_WORK_RETAIN_CAP, work_bytes, "pm_cic_sparse", mesh->owns_workspace);
            if(!mesh->workspace) {return nullptr;}
            char *base = static_cast<char *>(mesh->workspace);
            int *sparse_cmap = reinterpret_cast<int *>(base);
            int *valid_pid = (n_valid < NumPart) ? reinterpret_cast<int *>(base + off_pid) : nullptr;
            int *hist = reinterpret_cast<int *>(base + off_hist);

            if(valid_pid) {
                int chk_valid = 0;
                Kokkos::parallel_scan("gpu_pm_sparse_valid_pid", Kokkos::RangePolicy<PmExec>(0, NumPart),
                    KOKKOS_LAMBDA(int i, int &sum, bool final) {
                        int cell[3];
                        double f[3];
                        if(geom.particle(pp[i], cell, f, true)) {
                            if(final) {valid_pid[sum] = i;}
                            ++sum;
                        }
                    }, chk_valid);
                if(gizmo_gpu_check_last_error("gpu_pm_sparse_valid_pid", NumPart) || chk_valid != n_valid) {return nullptr;}
            }

            double *rho = nullptr;
            if(use_u32_key) {
                count = pm_sparse_build_mesh_packed64(
                    geom, pp, n_valid, valid_pid, sparse_cmap,
                    reinterpret_cast<uint64_t *>(base + off_pa),
                    reinterpret_cast<uint64_t *>(base + off_pb),
                    &gidx_dev, &rho);
            } else {
                count = pm_sparse_build_mesh<uint64_t>(
                    geom, pp, NumPart, n_valid, valid_pid, sparse_cmap,
                    reinterpret_cast<PmSparsePair<uint64_t> *>(base + off_pa),
                    reinterpret_cast<PmSparsePair<uint64_t> *>(base + off_pb),
                    hist, &gidx_dev, &rho);
            }
            if(gizmo_gpu_check_last_error("gpu_pm_sparse_deposit", n_valid) || count <= 0) {return nullptr;}
            size_t field_bytes = 0;
            if(!pm_checked_mul((size_t) count, (size_t) components * sizeof(fftw_real), &field_bytes)) {return nullptr;}
            mesh->field = pm_acquire_dev_buf(mesh->uses_pool, g_pm_pool.field, g_pm_pool.field_cap,
                                             GIZMO_PM_DEV_FIELD_RETAIN_CAP, field_bytes, "pm_cic_field", mesh->owns_field);
            if(!mesh->field) {return nullptr;}
            compact = static_cast<fftw_real *>(mesh->field);
            Kokkos::parallel_for("gpu_pm_sparse_compact_density", Kokkos::RangePolicy<PmExec>(0, count),
                                 KOKKOS_LAMBDA(int j) {compact[j] = (fftw_real) rho[j];});
            mesh->sparse_corner_map = sparse_cmap;
            mesh->valid_pid = valid_pid;
            mesh->n_valid = n_valid;
            mesh->sparse_mode = true;
        }

        const size_t idx_bytes = (size_t) count * sizeof(uint64_t);
        const size_t rho_bytes = (size_t) count * sizeof(fftw_real);
        mesh->host_idx = static_cast<uint64_t *>(
            pm_acquire_host_buf(mesh->uses_pool, g_pm_pool.host_idx, g_pm_pool.host_idx_cap, g_pm_pool.host_idx_pinned,
                                idx_bytes, "pm_cic_hidx", mesh->owns_host_idx, mesh->host_idx_pinned));
        mesh->host_rho = static_cast<fftw_real *>(
            pm_acquire_host_buf(mesh->uses_pool, g_pm_pool.host_rho, g_pm_pool.host_rho_cap, g_pm_pool.host_rho_pinned,
                                rho_bytes, "pm_cic_hrho", mesh->owns_host_rho, mesh->host_rho_pinned));
        if(!mesh->host_idx || !mesh->host_rho) {
            scan_recover("gpu_pm_host_alloc_fail");
            return nullptr;
        }

        if(mesh->host_idx_pinned && mesh->host_rho_pinned) {
            const PmExec exec;
            Kokkos::deep_copy(exec, PmHostView<uint64_t>(mesh->host_idx, (size_t) count),
                              PmDeviceView<uint64_t>(gidx_dev, (size_t) count));
            Kokkos::deep_copy(exec, PmHostView<fftw_real>(mesh->host_rho, (size_t) count),
                              PmDeviceView<fftw_real>(compact, (size_t) count));
            exec.fence("gpu_pm_prepare_d2h");
            if(gizmo_gpu_check_last_error("gpu_pm_prepare_d2h", count)) {return nullptr;}
        } else {
            Kokkos::fence("gpu_pm_compact_density");
            if(gizmo_gpu_check_last_error("gpu_pm_compact_density", count)) {return nullptr;}
            if(!gizmo_gpu_copy_from_device_staged(mesh->host_idx, gidx_dev, idx_bytes) ||
               !gizmo_gpu_copy_from_device_staged(mesh->host_rho, compact, rho_bytes)) {return nullptr;}
        }
        mesh->geom = geom;
        mesh->count = count;
    } catch(...) {
        scan_recover("gpu_pm_prepare_fallback");
        return nullptr;
    }
    return mesh.release();
}

int gpu_pm_mesh_count(const GpuPmMesh *mesh) {return mesh->count;}

void gpu_pm_mesh_export(const GpuPmMesh *mesh, void *indices, size_t index_bytes, void *density,
                        const int *slab_to_task, int *first, int *count)
{
    const PmMeshGeometry &g = mesh->geom;
    const int n = mesh->count;
    const uint64_t *hidx = mesh->host_idx;
    const fftw_real *hrho = mesh->host_rho;
    memset(first, 0, (size_t) NTask * sizeof(int));
    memset(count, 0, (size_t) NTask * sizeof(int));
    if(n <= 0) {return;}

    const bool threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n) != 0;
    if(index_bytes == sizeof(unsigned int)) {
        auto *out = static_cast<unsigned int *>(indices);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
        for(int j = 0; j < n; ++j) {out[j] = (unsigned int) hidx[j];}
    } else {
        auto *out = static_cast<long long *>(indices);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
        for(int j = 0; j < n; ++j) {out[j] = (long long) hidx[j];}
    }
    {
        auto *dout = static_cast<fftw_real *>(density);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
        for(int j = 0; j < n; ++j) {dout[j] = hrho[j];}
    }

    /* hidx[] is strictly ascending in FFT globalindex = pitch * (grid * slab + y) + z, so
     * finding each slab's range via binary search takes O(grid * log(n)) (~20k comparisons). */
    const uint64_t pitch = 2ULL * ((uint64_t) g.grid / 2ULL + 1ULL);
    const uint64_t slab_stride = (uint64_t) g.grid * pitch;
    int lo = 0;
    while(lo < n) {
        const int s = (int)(hidx[lo] / slab_stride);
        const uint64_t next_slab_key = (uint64_t)(s + 1) * slab_stride;
        const int hi = (int)(std::lower_bound(hidx + lo, hidx + n, next_slab_key) - hidx);
        const int task = slab_to_task[s];
        if(count[task] == 0) {first[task] = lo;}
        count[task] += (hi - lo);
        lo = hi;
    }
}

void gpu_pm_mesh_readout(const GpuPmMesh *mesh, const void *field, int ncomp, int first_component,
                         double factor, double periodic_potential_factor)
{
    auto *values = static_cast<fftw_real *>(mesh->field);
    if(!gizmo_gpu_copy_to_device_staged(values, field, (size_t) mesh->count * (size_t) ncomp * sizeof(fftw_real))) {return;}
    GIZMO_GPU_ENSURE_ALL_FRESH();
    const PmMeshGeometry geom = mesh->geom;
    const int *map = mesh->map;
    const int *sparse_cmap = mesh->sparse_corner_map;
    const int *valid_pid = mesh->valid_pid;
    const bool sparse_mode = mesh->sparse_mode;
    const int n_iter = sparse_mode ? mesh->n_valid : NumPart;
    particle_data *pp = P;
    try {
        Kokkos::parallel_for("gpu_pm_readout", Kokkos::RangePolicy<PmExec>(0, n_iter), KOKKOS_LAMBDA(int idx) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
            const int i = (sparse_mode && valid_pid) ? valid_pid[idx] : idx;
            int cell[3];
            double f[3];
            if(!geom.particle(pp[i], cell, f, false)) {return;}
#ifdef PM_PLACEHIGHRESREGION
            if(geom.grnr == 1 && !pmforce_is_particle_high_res(pp[i].Type, pp[i].Pos)) {return;}
#endif
            const size_t sparse_base = (size_t) idx * 8u;
            for(int d = 0; d < ncomp; ++d) {
                double v = 0;
                for(int c = 0; c < 8; ++c) {
                    const int cid = sparse_mode ? sparse_cmap[sparse_base + (size_t) c]
                                                : (map[geom.corner(cell, c)] - 1);
                    const double term = values[(size_t) cid * (size_t) ncomp + (size_t) d]
                        * ((c & 4) ? f[0] : 1.0 - f[0])
                        * ((c & 2) ? f[1] : 1.0 - f[1])
                        * ((c & 1) ? f[2] : 1.0 - f[2]);
#if defined(__CUDA_ARCH__)
                    v = c == 0 ? term : __dadd_rn(v, term);
#else
                    v = c == 0 ? term : v + term;
#endif
                }
                const int comp = first_component + d;
#ifdef EVALPOTENTIAL
                if(comp < 0) {
                    double pot = v * factor;
                    if(geom.grnr < 0) {pot *= periodic_potential_factor;}
                    pm_add_readout(pp[i].PM_Potential, pot);
                    continue;
                }
#endif
                if(comp < 3) {
                    pm_add_readout(pp[i].GravPM[comp], v);
                }
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
                else {
                    const double tidal = geom.grnr < 0 ? factor * v : v;
                    switch(comp) {
                      case 3: pm_add_readout(pp[i].tidal_tensorpsPM[0][0], tidal); break;
                      case 4: pm_add_readout(pp[i].tidal_tensorpsPM[0][1], tidal); break;
                      case 5: pm_add_readout(pp[i].tidal_tensorpsPM[0][2], tidal); break;
                      case 6: pm_add_readout(pp[i].tidal_tensorpsPM[1][1], tidal); break;
                      case 7: pm_add_readout(pp[i].tidal_tensorpsPM[1][2], tidal); break;
                      case 8: pm_add_readout(pp[i].tidal_tensorpsPM[2][2], tidal); break;
                    }
                }
#endif
            }
        });
        Kokkos::fence("gpu_pm_readout");
        gizmo_gpu_check_last_error("gpu_pm_readout", n_iter);
    } catch(...) {
        scan_recover("gpu_pm_readout");
        gizmo_request_controlled_stop(90009001, "GPU PM field readout failed",
                                      __FILE__, __LINE__, __FUNCTION__);
    }
}

void gpu_pm_mesh_release(GpuPmMesh *mesh) {delete mesh;}

int gpu_pm_reset_fields(void)
{
    if(!gpu_domain_takes(NumPart)) {return 0;}
    particle_data *pp = P;
    try {
        Kokkos::parallel_for("gpu_pm_reset_fields", Kokkos::RangePolicy<PmExec>(0, NumPart),
            KOKKOS_LAMBDA(int i) {
                pp[i].GravPM = {};
#ifdef EVALPOTENTIAL
                pp[i].PM_Potential = 0;
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
                for(int k1 = 0; k1 < 3; ++k1) {
                    for(int k2 = 0; k2 < 3; ++k2) {pp[i].tidal_tensorpsPM[k1][k2] = 0;}
                }
#endif
            });
        Kokkos::fence("gpu_pm_reset_fields");
    } catch(...) {
        scan_recover("gpu_pm_reset_fields");
        return 0;
    }
    return !gizmo_gpu_check_last_error("gpu_pm_reset_fields", NumPart);
}

int gpu_pm_add_background_accel(double fac)
{
    if(fac == 0.0) {return 1;}
    if(!gpu_domain_takes(NumPart)) {return 0;}
    particle_data *pp = P;
    try {
        Kokkos::parallel_for("gpu_pm_bg_accel", Kokkos::RangePolicy<PmExec>(0, NumPart),
            KOKKOS_LAMBDA(int i) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
                for(int d = 0; d < 3; ++d) {
                    const double add = fac * pp[i].Pos[d];
#if defined(__CUDA_ARCH__)
                    pp[i].GravPM[d] = __dadd_rn(pp[i].GravPM[d], add);
#else
                    pp[i].GravPM[d] = pp[i].GravPM[d] + add;
#endif
                }
            });
        Kokkos::fence("gpu_pm_bg_accel");
    } catch(...) {
        scan_recover("gpu_pm_bg_accel");
        return 0;
    }
    return !gizmo_gpu_check_last_error("gpu_pm_bg_accel", NumPart);
}
#else
extern "C" int gpu_pm_pool_trim_if_idle(void) {return 0;}
#endif

int gpu_gravaccel_set_zeros(const int *active_list, int n_active)
{
#if defined(SELFGRAVITY_OFF) || defined(RT_SELFGRAVITY_OFF)
    if(n_active <= 0) {return 1;}
    if(!active_list || !P) {return 0;}
    if(!gizmo_particle_storage_is_device_resident()
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_active)) {
        return 0;
    }
    const size_t idx_bytes = (size_t) n_active * sizeof(int);
    int *d_act = (int *) gizmo_gpu_alloc_device(idx_bytes, "gravaccel_zero_act");
    if(!d_act) {return 0;}
    const Kokkos::DefaultExecutionSpace exec;
    struct particle_data *kp = P;
    bool ok = false;
    try {
        Kokkos::deep_copy(exec,
                          Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_act, (size_t) n_active),
                          Kokkos::View<const int *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(active_list, (size_t) n_active));
        Kokkos::parallel_for("gpu_gravaccel_set_zeros", Kokkos::RangePolicy<>(exec, 0, n_active),
                             KOKKOS_LAMBDA(const int k) {
            const int i = d_act[k];
            kp[i].GravAccel = {};
#if defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE)
            for(int t = 0; t < 6; t++) {kp[i].tidal_tensorps.data[t] = 0;}
#endif
#if defined(SELFGRAVITY_OFF)
#ifdef COMPUTE_JERK_IN_GRAVTREE
            kp[i].GravJerk = {};
#endif
#if defined(EVALPOTENTIAL) || defined(COMPUTE_POTENTIAL_ENERGY) || defined(OUTPUT_POTENTIAL)
            kp[i].Potential = 0;
#endif
#endif
        });
        exec.fence("gpu_gravaccel_set_zeros");
        if(!gizmo_gpu_check_last_error("gpu_gravaccel_set_zeros", n_active, 0)) {
            ok = true;
        }
    } catch(const std::exception &) {
        try { exec.fence("gpu_gravaccel_set_zeros_err"); }
        catch(const std::exception &) {}
        ok = false;
    }
    gizmo_gpu_free_device(d_act);
    return ok ? 1 : 0;
#else
    (void)active_list; (void)n_active;
    return 0;
#endif
}

int gpu_gravaccel_special_nuclear_zoom(const int *active_list, int n_active)
{
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES
    if(n_active <= 0) {return 1;}
    if(!active_list || !P) {return 0;}
    if(!gizmo_particle_storage_is_device_resident()
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_active)) {
        return 0;
    }
#if !defined(SELFGRAVITY_OFF) && !defined(RT_SELFGRAVITY_OFF)
#ifdef HERMITE_INTEGRATION
    if(HermiteOnlyFlag) {return 0;}
#endif
#if !defined(GRAVACCEL_RETAINED_ON_SKIPPED_WALK) && defined(ADAPTIVE_TREEFORCE_UPDATE)
    return 0;
#endif
#endif
    double mspecial_tot = 0.0;
    for(int k = 0; k < SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM; k++) {
        mspecial_tot += All.Mass_of_SpecialParticle[k];
    }
    if(mspecial_tot <= 0.0) {return 1;}

    const size_t idx_bytes = (size_t) n_active * sizeof(int);
    int *d_act = (int *) gizmo_gpu_alloc_device(idx_bytes, "gravaccel_nzoom_act");
    if(!d_act) {return 0;}
    const Kokkos::DefaultExecutionSpace exec;
    GIZMO_GPU_ENSURE_ALL_FRESH();
    struct particle_data *kp = P;
    bool launched = false;
    bool ok = false;
    try {
        Kokkos::deep_copy(exec,
                          Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_act, (size_t) n_active),
                          Kokkos::View<const int *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(active_list, (size_t) n_active));
        launched = true;
        Kokkos::parallel_for("gpu_gravaccel_special_nuclear_zoom", Kokkos::RangePolicy<>(exec, 0, n_active),
                             KOKKOS_LAMBDA(const int ii) {
            const int i = d_act[ii];
            for(int j = 0; j < SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM; j++) {
                const Vec3<double> dp = (kp[i].Pos - All.SpecialParticle_Position_ForRefinement[j]) * All.cf_atime;
                const double r2 = dp.norm_sq();
                const double r  = sqrt(r2);
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES <= 1)
                const double r_cut = 0.2 * All.HubbleParam;
                if(r > r_cut) {
                    const double x = r / r_cut;
                    const double tau = pow(All.cf_atime / 0.18437477681344028, -3.);
                    const double m0 = 0.19 * (pow(x, 1.15) - 1.) / (1. + pow(x / 300., 0.8)) + (1.4e-8 * tau) * (pow(x, 3.) - 1.);
#if defined(SELFGRAVITY_OFF) || defined(RT_SELFGRAVITY_OFF)
                    const int adds_to = 1;
#else
                    const int adds_to = (kp[i].Mass > 0) ? 1 : 0;
#endif
                    if(adds_to) {kp[i].GravAccel += dp * (-All.G * m0 / (r2 * r * All.cf_a2inv));}
                    if(r > 2. * r_cut) {kp[i].Mass = 0;}
                }
#else
                double r_cut = 0.1 / UNIT_LENGTH_IN_PC;
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 3)
                r_cut = 2.e16 / UNIT_LENGTH_IN_PC;
#endif
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4)
                r_cut = 20. / UNIT_LENGTH_IN_PC;
#endif
                if(r > r_cut) {kp[i].Mass = 0;}
                if((kp[i].Type != 3) && kp[i].Mass > 0 && r > 0) {
                    const double rG = 2. * All.G * All.Mass_of_SpecialParticle[j] / (C_LIGHT_CODE * C_LIGHT_CODE);
                    const double fac_0 = -All.G * All.Mass_of_SpecialParticle[j] / (r2 * r * All.cf_a2inv);
                    const double x = r / rG - 1.;
                    const double fac = fac_0 * (1. + 2. * x) / (x * x);
                    if(x > 0) {kp[i].GravAccel += dp * fac;}
                }
#endif
            }
        });
        exec.fence("gpu_gravaccel_special_nuclear_zoom");
        if(!gizmo_gpu_check_last_error("gpu_gravaccel_special_nuclear_zoom", n_active, 0)) {
            ok = true;
        }
    } catch(const std::exception &) {
        try { exec.fence("gpu_gravaccel_special_nuclear_zoom_err"); }
        catch(const std::exception &) {}
        ok = false;
    }
    if(ok) {host_walk_shadow_update_device_indices(d_act, n_active);}
    gizmo_gpu_free_device(d_act);
    if(!ok && launched) {
        gizmo_request_controlled_stop(90009001, "gpu_gravaccel_special_nuclear_zoom: kernel failed after launch",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    return ok ? 1 : 0;
#else
    (void)active_list; (void)n_active;
    return 0;
#endif
}
