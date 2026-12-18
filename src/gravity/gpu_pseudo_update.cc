/* gpu_pseudo_update.cc
 *
 * GPU/SoA-native replacements for the three CPU end-game stages in
 * force_treebuild and force_refresh_node_moments.  See
 * gpu_pseudo_update.h for the per-function contract.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <new>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"   /* gizmo_gpu_default_space_is_host */
#include "../core/gizmo_fatal.h"
#include "gpu_gravity_tree.h"
#include "gpu_peano_walk.h"
#include "let_data.h"   /* ForeignLeaf{Tag,Type,Zeta}[] host sidecar (copied into the SoA below) */
#include "let_wire_codec.h"   /* the record decoder the device install shares with the host install */
#include "gpu_pseudo_update.h"
#include "forcetree.h"
#include "gravtree_moment_kernel.h"


/* ===================================================================== */
/* gpu_force_flag_localnodes                                             */
/* ===================================================================== */

extern "C" int gpu_force_flag_localnodes(void)
{
    if(NTopleaves <= 0) {return 0;}

    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->bitflags || !soa->father || !Nodes_base) {
        printf("gpu_force_flag_localnodes: SoA not ready\n");
        return 1;
    }

    const int *dni   = gpu_peano_walk_domain_node_index();
    const int *dtask = gpu_peano_walk_domain_task();
    if(!dni || !dtask) {
        if(gpu_peano_walk_acquire() != 0) {return 1;}
        dni   = gpu_peano_walk_domain_node_index();
        dtask = gpu_peano_walk_domain_task();
        if(!dni || !dtask) {
            printf("gpu_force_flag_localnodes: domain mirrors not ready\n");
            return 1;
        }
    }

    const int tree_base        = All.TreeNodeIndexBase;
    const int me               = ThisTask;
    const int n_leaves         = NTopleaves;
    unsigned int *bitflags_soa = soa->bitflags;
    const int    *father_soa   = soa->father;
    struct NODE  *nodes        = Nodes_base;

    using ExSp = Kokkos::DefaultExecutionSpace;
    ExSp ex;

    constexpr unsigned int TOPLEVEL_BIT  = (1u << BITFLAG_TOPLEVEL);
    constexpr unsigned int INTERNAL_BIT  = (1u << BITFLAG_INTERNAL_TOPLEVEL);
    constexpr unsigned int ANCESTOR_BITS = TOPLEVEL_BIT | INTERNAL_BIT;
    constexpr unsigned int DEPENDS_BIT   = (1u << BITFLAG_DEPENDS_ON_LOCAL_ELEMENT);

    /* Single fused pass over existing SharedSpace mirrors (DomainNodeIndex / DomainTask):
     * marks BITFLAG_TOPLEVEL on every topleaf, TOPLEVEL|INTERNAL_TOPLEVEL on every strict
     * ancestor, and BITFLAG_DEPENDS_ON_LOCAL_ELEMENT on local topleaves and their ancestors,
     * with zero temporary staging allocations or host-to-device index copies. */
    std::string fence_label, recover_label;
    try {
        fence_label = "gpu_force_flag_localnodes";
        recover_label = "gpu_force_flag_localnodes_recover";
    } catch(...) {
        printf("gpu_force_flag_localnodes: fence label alloc failed\n");
        return 1;
    }
    int launch_ok = 1;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        Kokkos::parallel_for("flag_localnodes",
                             Kokkos::RangePolicy<ExSp>(ex, 0, n_leaves),
                             KOKKOS_LAMBDA(int i) {
            const int k_abs = dni[i];
            if(k_abs < tree_base) {return;}
            const int is_local = (dtask[i] == me);
            const unsigned int leaf_bits = TOPLEVEL_BIT  | (is_local ? DEPENDS_BIT : 0u);
            const unsigned int anc_bits  = ANCESTOR_BITS | (is_local ? DEPENDS_BIT : 0u);
            const int k0 = k_abs - tree_base;
            Kokkos::atomic_fetch_or(&bitflags_soa[k0], leaf_bits);
            int p_abs = father_soa[k0];
            while(p_abs >= tree_base) {
                const int k = p_abs - tree_base;
                const unsigned int old = Kokkos::atomic_fetch_or(&bitflags_soa[k], anc_bits);
                if((old & anc_bits) == anc_bits) {break;}
                p_abs = father_soa[k];
            }
        });
    } catch(const std::exception &e) {
        printf("gpu_force_flag_localnodes: launch failed: %s\n", e.what());
        launch_ok = 0;
    } catch(...) {
        printf("gpu_force_flag_localnodes: launch failed\n");
        launch_ok = 0;
    }
    /* Always drain before inspecting the error sentinel or reading bitflags_soa on the host;
     * on a recoverable first-fence exception, attempt the pre-allocated recovery fence and return 1
     * so forcetree.cc drains at the collective stop poll; hard-exit only if recovery itself fails. */
    int fence_ok = 1;
    try {
        ex.fence(fence_label);
    } catch(const std::exception &e) {
        printf("gpu_force_flag_localnodes: fence failed: %s\n", e.what());
        fence_ok = 0;
    } catch(...) {
        printf("gpu_force_flag_localnodes: fence failed\n");
        fence_ok = 0;
    }
    if(!fence_ok) {
        try {
            ex.fence(recover_label);
        } catch(const std::exception &re) {
            char msg[256];
            snprintf(msg, sizeof(msg), "gpu_force_flag_localnodes recovery fence failed: %s", re.what());
            gizmo_fatal_hard_exit_reviewed(90009005, msg, __FILE__, __LINE__, __FUNCTION__);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009005, "gpu_force_flag_localnodes recovery fence failed", __FILE__, __LINE__, __FUNCTION__);
        }
        return 1;
    }
    if(!launch_ok) {
        (void) gizmo_gpu_check_last_error("gpu_force_flag_localnodes", n_leaves);
        return 1;
    }
    if(gizmo_gpu_check_last_error("gpu_force_flag_localnodes", n_leaves) != 0) {return 1;}

    /* AoS writeback on host OpenMP: keep Nodes_base host-resident under XNACK
     * (GPU writes to unplaced Nodes_base migrate top-tree pages into HBM and
     * force host LET/treebuild consumers to page-fault them back). */
    if(NTopnodes > 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopnodes))
#endif
        for(int k = 0; k < NTopnodes; k++) {
            nodes[k].u.d.bitflags = bitflags_soa[k];
        }
    }

    return 0;
}

/* The moment fields a node's mirror slot takes from its node record: mass, count, softening, the
 * kernel-length and velocity bounds, the centre of mass and its velocity, and every optional payload.
 * The same for an exchanged pseudo node and an imported node; geometry, time, flags and links differ
 * between those two writers and stay with each. */
/* Single source of truth for copying moment fields into the SoA mirror.
 * Scalar callers pass a single-index wrapper; batched callers pass a field-major loop
 * `for(int q = 0; q < n; q++)` so host->HBM writes coalesce per array without duplicating
 * any configuration-dependent field list. */
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_WITH(LOOP_HDR, K_EXPR, N_EXPR, E_EXPR) \
    do { \
        LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->mass[_k]    = (MyGravFloat) _n.u.d.mass; } \
        LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->N_part[_k]  = _n.N_part; } \
        LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->maxsoft[_k] = (MyGravFloat) _n.maxsoft; } \
        LOOP_HDR { const long _k = (K_EXPR); const struct extNODE &_e = (E_EXPR); m->hmax[_k]    = (MyGravFloat) _e.hmax; } \
        LOOP_HDR { const long _k = (K_EXPR); const struct extNODE &_e = (E_EXPR); m->vmax[_k]    = (MyGravFloat) _e.vmax; } \
        LOOP_HDR { const long _k = (K_EXPR); const struct extNODE &_e = (E_EXPR); m->divVmax[_k] = (MyGravFloat) _e.divVmax; } \
        LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->s[_k]       = {(MyGravFloat) _n.u.d.s[0], (MyGravFloat) _n.u.d.s[1], (MyGravFloat) _n.u.d.s[2]}; } \
        LOOP_HDR { const long _k = (K_EXPR); const struct extNODE &_e = (E_EXPR); m->node_vs[_k] = {(MyGravFloat) _e.vs[0], (MyGravFloat) _e.vs[1], (MyGravFloat) _e.vs[2]}; } \
        GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_GAS(LOOP_HDR, K_EXPR, N_EXPR) \
        GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_DUST(LOOP_HDR, K_EXPR, N_EXPR) \
        GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT(LOOP_HDR, K_EXPR, N_EXPR, E_EXPR) \
        GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK(LOOP_HDR, K_EXPR, N_EXPR) \
        GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_CR(LOOP_HDR, K_EXPR, N_EXPR) \
        GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_DM(LOOP_HDR, K_EXPR, N_EXPR, E_EXPR) \
        GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_TIDAL(LOOP_HDR, K_EXPR, N_EXPR) \
    } while(0)

#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_GAS(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->gasmass[_k] = (MyGravFloat) _n.gasmass; }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_GAS(LOOP_HDR, K_EXPR, N_EXPR)
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_DUST(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->dustmass[_k] = (MyGravFloat) _n.dustmass; }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_DUST(LOOP_HDR, K_EXPR, N_EXPR)
#endif

#if defined(RT_USE_GRAVTREE) && defined(CHIMES_STELLAR_FLUXES)
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT_CHIMES(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { \
        const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); \
        for(int _b = 0; _b < CHIMES_LOCAL_UV_NBINS; _b++) { \
            m->chimes_stellar_lum_G0 [_k * CHIMES_LOCAL_UV_NBINS + _b] = _n.chimes_stellar_lum_G0[_b]; \
            m->chimes_stellar_lum_ion[_k * CHIMES_LOCAL_UV_NBINS + _b] = _n.chimes_stellar_lum_ion[_b]; \
        } \
    }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT_CHIMES(LOOP_HDR, K_EXPR, N_EXPR)
#endif

#ifdef RT_USE_GRAVTREE
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT_LUM(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { \
        const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); \
        for(int _b = 0; _b < N_RT_FREQ_BINS; _b++) {m->stellar_lum[_k * N_RT_FREQ_BINS + _b] = (MyGravFloat) _n.stellar_lum[_b];} \
    } \
    GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT_CHIMES(LOOP_HDR, K_EXPR, N_EXPR)
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT_LUM(LOOP_HDR, K_EXPR, N_EXPR)
#endif

#ifdef RT_SEPARATELY_TRACK_LUMPOS
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT_POS(LOOP_HDR, K_EXPR, N_EXPR, E_EXPR) \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->rt_source_lum_s[_k]  = {(MyGravFloat) _n.rt_source_lum_s[0], (MyGravFloat) _n.rt_source_lum_s[1], (MyGravFloat) _n.rt_source_lum_s[2]}; } \
    LOOP_HDR { const long _k = (K_EXPR); const struct extNODE &_e = (E_EXPR); m->rt_source_lum_vs[_k] = {(MyGravFloat) _e.rt_source_lum_vs[0], (MyGravFloat) _e.rt_source_lum_vs[1], (MyGravFloat) _e.rt_source_lum_vs[2]}; }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT_POS(LOOP_HDR, K_EXPR, N_EXPR, E_EXPR)
#endif

#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT(LOOP_HDR, K_EXPR, N_EXPR, E_EXPR) \
    GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT_LUM(LOOP_HDR, K_EXPR, N_EXPR) \
    GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_RT_POS(LOOP_HDR, K_EXPR, N_EXPR, E_EXPR)

#ifdef SINK_PHOTONMOMENTUM
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_PM(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->sink_lum[_k]      = (MyGravFloat) _n.sink_lum; } \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->sink_lum_grad[_k] = {(MyGravFloat) _n.sink_lum_grad[0], (MyGravFloat) _n.sink_lum_grad[1], (MyGravFloat) _n.sink_lum_grad[2]}; }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_PM(LOOP_HDR, K_EXPR, N_EXPR)
#endif

#if defined(SINK_CALC_DISTANCES) && defined(SINK_NODE_MOTION_TRACKED)
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_MOT(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->N_SINK[_k]   = _n.N_SINK; } \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->sink_vel[_k] = {(MyGravFloat) _n.sink_vel[0], (MyGravFloat) _n.sink_vel[1], (MyGravFloat) _n.sink_vel[2]}; }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_MOT(LOOP_HDR, K_EXPR, N_EXPR)
#endif

#if defined(SINK_CALC_DISTANCES) && defined(SPECIAL_POINT_MOTION)
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_ACC(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->sink_acc[_k] = {(MyGravFloat) _n.sink_acc[0], (MyGravFloat) _n.sink_acc[1], (MyGravFloat) _n.sink_acc[2]}; }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_ACC(LOOP_HDR, K_EXPR, N_EXPR)
#endif

#if defined(SINK_CALC_DISTANCES) && defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_FB(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->MaxFeedbackVel[_k] = (MyGravFloat) _n.MaxFeedbackVel; }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_FB(LOOP_HDR, K_EXPR, N_EXPR)
#endif

#ifdef SINK_CALC_DISTANCES
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_DIST(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->sink_mass[_k] = (MyGravFloat) _n.sink_mass; } \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->sink_pos[_k]  = {(MyGravFloat) _n.sink_pos[0], (MyGravFloat) _n.sink_pos[1], (MyGravFloat) _n.sink_pos[2]}; } \
    GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_MOT(LOOP_HDR, K_EXPR, N_EXPR) \
    GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_ACC(LOOP_HDR, K_EXPR, N_EXPR) \
    GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_FB(LOOP_HDR, K_EXPR, N_EXPR)
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_DIST(LOOP_HDR, K_EXPR, N_EXPR)
#endif

#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK(LOOP_HDR, K_EXPR, N_EXPR) \
    GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_PM(LOOP_HDR, K_EXPR, N_EXPR) \
    GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_SINK_DIST(LOOP_HDR, K_EXPR, N_EXPR)

#ifdef COSMIC_RAY_SUBGRID_LEBRON
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_CR(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->cr_injection[_k] = (MyGravFloat) _n.cr_injection; }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_CR(LOOP_HDR, K_EXPR, N_EXPR)
#endif

#ifdef DM_SCALARFIELD_SCREENING
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_DM(LOOP_HDR, K_EXPR, N_EXPR, E_EXPR) \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->mass_dm[_k] = (MyGravFloat) _n.mass_dm; } \
    LOOP_HDR { const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); m->s_dm[_k]    = {(MyGravFloat) _n.s_dm[0], (MyGravFloat) _n.s_dm[1], (MyGravFloat) _n.s_dm[2]}; } \
    LOOP_HDR { const long _k = (K_EXPR); const struct extNODE &_e = (E_EXPR); m->vs_dm[_k]   = {(MyGravFloat) _e.vs_dm[0], (MyGravFloat) _e.vs_dm[1], (MyGravFloat) _e.vs_dm[2]}; }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_DM(LOOP_HDR, K_EXPR, N_EXPR, E_EXPR)
#endif

#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_TIDAL(LOOP_HDR, K_EXPR, N_EXPR) \
    LOOP_HDR { \
        const long _k = (K_EXPR); const struct NODE &_n = (N_EXPR); \
        for(int _t = 0; _t < 6; _t++) {m->tidal_tensorps[_k * 6 + _t] = (MyGravFloat) _n.tidal_tensorps_prevstep.data[_t];} \
    }
#else
#define GIZMO_TREE_MIRROR_PUT_MOMENTS_OPT_TIDAL(LOOP_HDR, K_EXPR, N_EXPR)
#endif

static KOKKOS_INLINE_FUNCTION void tree_mirror_put_moments(const struct gpu_gravity_tree_soa_t *m, long k,
                                           const struct NODE &n, const struct extNODE &e)
{
    GIZMO_TREE_MIRROR_PUT_MOMENTS_WITH(/* single */, k, n, e);
}

/* ===================================================================== */
/* gpu_scatter_pseudo_to_soa                                             */
/* ===================================================================== */

extern "C" int gpu_scatter_pseudo_to_soa(void)
{
    if(NTopleaves <= 0 || NTask <= 1) {return 0;}

    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !Nodes_base || !Extnodes_base) {printf("gpu_scatter_pseudo_to_soa: SoA null\n"); return 1;}

    const int tree_base = All.TreeNodeIndexBase;
    const int me        = ThisTask;
    const int n_leaves  = NTopleaves;
    struct gpu_gravity_tree_soa_t *m = soa;

    /* Parallel field-batched host->HBM streaming scatter over foreign topleaves:
     * keeps Nodes_base/Extnodes_base host-resident under XNACK (avoiding HBM page
     * migration ping-pong with let_pack/source_reach_map_build) while issuing pure
     * write-only field-major bursts with zero HBM reads (Nodes[].u.d.bitflags already
     * holds the exact merged topology + MULTIPLEPARTICLES flags). */
    constexpr int SCATTER_BATCH = 32;
#ifdef _OPENMP
#pragma omp parallel if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_leaves))
#endif
    {
        int bk[SCATTER_BATCH];
        int nb = 0;
        auto flush_batch = [&]() {
            if(nb <= 0) {return;}
            for(int q = 0; q < nb; q++) {m->len[bk[q]] = Nodes_base[bk[q]].len;}
            if(m->node_ti) {for(int q = 0; q < nb; q++) {m->node_ti[bk[q]] = Nodes_base[bk[q]].Ti_current;}}
            for(int q = 0; q < nb; q++) {m->bitflags[bk[q]] = Nodes_base[bk[q]].u.d.bitflags;}
            GIZMO_TREE_MIRROR_PUT_MOMENTS_WITH(for(int q = 0; q < nb; q++), bk[q], Nodes_base[bk[q]], Extnodes_base[bk[q]]);
            nb = 0;
        };
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(int i = 0; i < n_leaves; i++) {
            if(DomainTask[i] == me) {continue;}
            bk[nb++] = DomainNodeIndex[i] - tree_base;
            if(nb == SCATTER_BATCH) {flush_batch();}
        }
        flush_batch();
    }
    return 0;
}

/* ===================================================================== */
/* gpu_topnode_moment_resum                                              */
/* ===================================================================== */

/* Read one (already finalized, i.e. normalized) child topnode's moments from CPU-resident AoS
 * Nodes[]/Extnodes[] into the shared moment kernel's by-value accumulator.  Casting through
 * MyGravFloat matches the SoA precision bit-for-bit even under mixed precision while avoiding
 * single-threaded host reads of 25+ device-preferred HBM SoA arrays. */
static moment_node_accum<MyFloat> topnode_child_accum_aos_(int p)
{
    const struct NODE    &n = Nodes[p];
    const struct extNODE &e = Extnodes[p];
    moment_node_accum<MyFloat> c = {};
    c.mass    = (MyFloat)(MyGravFloat) n.u.d.mass;
    c.s       = Vec3<MyFloat>{(MyFloat)(MyGravFloat) n.u.d.s[0],
                              (MyFloat)(MyGravFloat) n.u.d.s[1],
                              (MyFloat)(MyGravFloat) n.u.d.s[2]};
    c.vs      = Vec3<MyFloat>{(MyFloat)(MyGravFloat) e.vs[0],
                              (MyFloat)(MyGravFloat) e.vs[1],
                              (MyFloat)(MyGravFloat) e.vs[2]};
    c.Npart   = n.N_part;
    c.hmax    = (MyFloat)(MyGravFloat) e.hmax;
    c.vmax    = (MyFloat)(MyGravFloat) e.vmax;
    c.divVmax = (MyFloat)(MyGravFloat) e.divVmax;
    c.maxsoft = (MyFloat)(MyGravFloat) n.maxsoft;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    c.gasmass = (MyFloat)(MyGravFloat) n.gasmass;
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    c.dustmass = (MyFloat)(MyGravFloat) n.dustmass;
#endif
#ifdef RT_USE_GRAVTREE
    for(int b = 0; b < N_RT_FREQ_BINS; b++) {c.stellar_lum[b] = (MyFloat)(MyGravFloat) n.stellar_lum[b];}
#ifdef CHIMES_STELLAR_FLUXES
    for(int b = 0; b < CHIMES_LOCAL_UV_NBINS; b++) {
        c.chimes_G0 [b] = n.chimes_stellar_lum_G0 [b];
        c.chimes_ion[b] = n.chimes_stellar_lum_ion[b];
    }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    c.rt_s  = Vec3<MyFloat>{(MyFloat)(MyGravFloat) n.rt_source_lum_s[0],
                            (MyFloat)(MyGravFloat) n.rt_source_lum_s[1],
                            (MyFloat)(MyGravFloat) n.rt_source_lum_s[2]};
    c.rt_vs = Vec3<MyFloat>{(MyFloat)(MyGravFloat) e.rt_source_lum_vs[0],
                            (MyFloat)(MyGravFloat) e.rt_source_lum_vs[1],
                            (MyFloat)(MyGravFloat) e.rt_source_lum_vs[2]};
#endif
#ifdef SINK_PHOTONMOMENTUM
    c.sink_lum      = (MyFloat)(MyGravFloat) n.sink_lum;
    c.sink_lum_grad = Vec3<MyFloat>{(MyFloat)(MyGravFloat) n.sink_lum_grad[0],
                                    (MyFloat)(MyGravFloat) n.sink_lum_grad[1],
                                    (MyFloat)(MyGravFloat) n.sink_lum_grad[2]};
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    c.cr_inject = (double)(MyGravFloat) n.cr_injection;
#endif
#ifdef SINK_CALC_DISTANCES
    c.sink_mass = (MyFloat)(MyGravFloat) n.sink_mass;
    c.sink_pos  = Vec3<MyFloat>{(MyFloat)(MyGravFloat) n.sink_pos[0],
                                (MyFloat)(MyGravFloat) n.sink_pos[1],
                                (MyFloat)(MyGravFloat) n.sink_pos[2]};
#if defined(SINK_NODE_MOTION_TRACKED)
    c.N_SINK   = n.N_SINK;
    c.sink_vel = Vec3<MyFloat>{(MyFloat)(MyGravFloat) n.sink_vel[0],
                               (MyFloat)(MyGravFloat) n.sink_vel[1],
                               (MyFloat)(MyGravFloat) n.sink_vel[2]};
#endif
#if defined(SPECIAL_POINT_MOTION)
    c.sink_acc = Vec3<MyFloat>{(MyFloat)(MyGravFloat) n.sink_acc[0],
                               (MyFloat)(MyGravFloat) n.sink_acc[1],
                               (MyFloat)(MyGravFloat) n.sink_acc[2]};
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    c.max_fbvel = (MyFloat)(MyGravFloat) n.MaxFeedbackVel;
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    for(int t = 0; t < 6; t++) {c.tidal[t] = (MyFloat)(MyGravFloat) n.tidal_tensorps_prevstep.data[t];}
#endif
#ifdef DM_SCALARFIELD_SCREENING
    c.mass_dm = (MyFloat)(MyGravFloat) n.mass_dm;
    c.s_dm    = Vec3<MyFloat>{(MyFloat)(MyGravFloat) n.s_dm[0],
                              (MyFloat)(MyGravFloat) n.s_dm[1],
                              (MyFloat)(MyGravFloat) n.s_dm[2]};
    c.vs_dm   = Vec3<MyFloat>{(MyFloat)(MyGravFloat) e.vs_dm[0],
                              (MyFloat)(MyGravFloat) e.vs_dm[1],
                              (MyFloat)(MyGravFloat) e.vs_dm[2]};
#endif
    return c;
}

struct ResumSubtreeJob {
    int    no_abs;
    double nominal_len;
    double excess;
    int    bad_child;
};

static void collect_resum_frontier_(int no_abs, int tree_base, int MaxNodes_,
                                    double nominal_len, int depth, int frontier_depth,
                                    struct ResumSubtreeJob *jobs, int *n_jobs, int max_jobs,
                                    int *bad_child)
{
    if(depth == frontier_depth) {
        if(*n_jobs < max_jobs) {
            jobs[*n_jobs].no_abs      = no_abs;
            jobs[*n_jobs].nominal_len = nominal_len;
            jobs[*n_jobs].excess      = 0.0;
            jobs[*n_jobs].bad_child   = 0;
            (*n_jobs)++;
        } else {
            *bad_child = 1;
        }
        return;
    }
    const double child_nominal_len = 0.5 * nominal_len;
    int p = Nodes[no_abs].u.d.nextnode;
    for(int j = 0; j < 8; j++) {
        if(p < tree_base || p >= tree_base + MaxNodes_) {*bad_child = 1; return;}
        if(Nodes[p].u.d.bitflags & (1u << BITFLAG_INTERNAL_TOPLEVEL)) {
            collect_resum_frontier_(p, tree_base, MaxNodes_, child_nominal_len,
                                    depth + 1, frontier_depth, jobs, n_jobs, max_jobs, bad_child);
            if(*bad_child) {return;}
        }
        p = Nodes[p].u.d.sibling;
    }
}

/* Recursive AoS-resident topnode moment resum (parallelized across disjoint depth-2/3
 * subtrees with OpenMP).  Reads ONLY host-resident AoS Nodes[]/Extnodes[] (zero HBM reads)
 * and streams pure write-only updates to both AoS and SoA so Nodes_base/Extnodes_base stay
 * host-resident under XNACK.
 *
 * Called only for INTERNAL_TOPLEVEL nodes.  When frontier_depth > 0 and depth == frontier_depth,
 * the subtree was already resummed in the parallel phase and we return its precomputed excess.
 * Never calls endrun() directly so it is safe inside OpenMP regions; bad child indices set
 * *bad_child = 1 and the caller invokes endrun(6767) on the main thread. */
static double topnode_resum_node_aos_(int no_abs,
                                      struct gpu_gravity_tree_soa_t *soa,
                                      int tree_base, int MaxNodes_, double nominal_len,
                                      int *bad_child, int depth, int frontier_depth,
                                      const double *frontier_excess, int *frontier_cursor)
{
    if(frontier_depth > 0 && depth == frontier_depth) {
        return frontier_excess[(*frontier_cursor)++];
    }

    /* --- accumulate from 8 topnode children ------------------------- */
    MyFloat mass = 0;
    Vec3<MyFloat> s = {}, vs = {};
    MyFloat hmax = 0, vmax = 0, divVmax = 0, maxsoft = 0;
    MyFloat hmax_per_type[6] = {};   /* per-type band, max over children (not in the shared moment kernel) */
    long count_particles = 0;
    int multiple_flag = 0;
    unsigned int child_types = 0;   /* union of the types present below the children, rebuilt each pass */

#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    MyFloat gasmass = 0;
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    MyFloat dustmass = 0;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    double cr_injection = 0;
#endif
#ifdef RT_USE_GRAVTREE
    MyFloat stellar_lum[N_RT_FREQ_BINS] = {};
#ifdef CHIMES_STELLAR_FLUXES
    double chimes_G0[CHIMES_LOCAL_UV_NBINS] = {}, chimes_ion[CHIMES_LOCAL_UV_NBINS] = {};
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    Vec3<MyFloat> rt_s = {}, rt_vs = {};
#endif
#ifdef SINK_PHOTONMOMENTUM
    MyFloat sink_lum = 0;
    Vec3<MyFloat> sink_lum_grad = {};
#endif
#ifdef SINK_CALC_DISTANCES
    MyFloat sink_mass = 0;
    Vec3<MyFloat> sink_pos = {};
#if defined(SINK_NODE_MOTION_TRACKED)
    Vec3<MyFloat> sink_vel = {};
    int N_SINK = 0;
#ifdef SPECIAL_POINT_MOTION
    Vec3<MyFloat> sink_acc = {};
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
    MyFloat max_fbvel = 0;
#endif
#endif
#endif
#ifdef DM_SCALARFIELD_SCREENING
    MyFloat mass_dm = 0;
    Vec3<MyFloat> s_dm = {}, vs_dm = {};
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    SymmetricTensor2<MyFloat> tidal_tensorps_prevstep = {};
#endif

    moment_node_ref<MyFloat> acc_ref = {};
    acc_ref.mass     = &mass;
    acc_ref.s        = &s;
    acc_ref.vs       = &vs;
    acc_ref.Npart    = &count_particles;
    acc_ref.hmax     = &hmax;
    acc_ref.vmax     = &vmax;
    acc_ref.divVmax  = &divVmax;
    acc_ref.maxsoft  = &maxsoft;
    acc_ref.bitflags = NULL;   /* multiple-particles bit handled at store, not accumulate */
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    acc_ref.gasmass  = &gasmass;
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    acc_ref.dustmass  = &dustmass;
#endif
#ifdef RT_USE_GRAVTREE
    acc_ref.stellar_lum = &stellar_lum[0];
#ifdef CHIMES_STELLAR_FLUXES
    acc_ref.chimes_G0  = &chimes_G0[0];
    acc_ref.chimes_ion = &chimes_ion[0];
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    acc_ref.rt_s  = &rt_s;
    acc_ref.rt_vs = &rt_vs;
#endif
#ifdef SINK_PHOTONMOMENTUM
    acc_ref.sink_lum      = &sink_lum;
    acc_ref.sink_lum_grad = &sink_lum_grad;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    acc_ref.cr_inject = &cr_injection;
#endif
#ifdef SINK_CALC_DISTANCES
    acc_ref.sink_mass = &sink_mass;
    acc_ref.sink_pos  = &sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
    acc_ref.N_SINK   = &N_SINK;
    acc_ref.sink_vel = &sink_vel;
#endif
#if defined(SPECIAL_POINT_MOTION)
    acc_ref.sink_acc = &sink_acc;
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    acc_ref.max_fbvel = &max_fbvel;
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    acc_ref.tidal = &tidal_tensorps_prevstep.data[0];
#endif
#ifdef DM_SCALARFIELD_SCREENING
    acc_ref.mass_dm = &mass_dm;
    acc_ref.s_dm    = &s_dm;
    acc_ref.vs_dm   = &vs_dm;
#endif

    const double child_nominal_len = 0.5 * nominal_len;
    double excess = 0;

    int p = Nodes[no_abs].u.d.nextnode;   /* first child (absolute index) */
    for(int j = 0; j < 8; j++) {
        if(p < tree_base || p >= tree_base + MaxNodes_) {*bad_child = 1; return excess;}

        /* Recurse if this child is also an internal topnode. */
        double child_excess;
        if(Nodes[p].u.d.bitflags & (1u << BITFLAG_INTERNAL_TOPLEVEL)) {
            child_excess = topnode_resum_node_aos_(p, soa, tree_base, MaxNodes_, child_nominal_len,
                                                   bad_child, depth + 1, frontier_depth,
                                                   frontier_excess, frontier_cursor);
            if(*bad_child) {return excess;}
        } else {
            child_excess = (double) Nodes[p].len - child_nominal_len;
        }
        if(child_excess > excess) {excess = child_excess;}

        /* Accumulate this (now-finalized) child's re-weighted moments. */
        moment_node_accum<MyFloat> child = topnode_child_accum_aos_(p);
        moment_accum_add_child_normalized<moment_plain_ops, MyFloat>(acc_ref, child);

        /* Types present below this child, rebuilt each pass. */
        child_types |= NODE_TYPE_PRESENCE(Nodes[p].u.d.bitflags);

        for(int t = 0; t < 6; t++) {
            if(Extnodes[p].hmax_per_type[t] > hmax_per_type[t]) {hmax_per_type[t] = Extnodes[p].hmax_per_type[t];}
        }

        p = Nodes[p].u.d.sibling;   /* advance to next sibling */
    }

    moment_finalize<MyFloat>(acc_ref, Vec3<MyFloat>{(MyFloat)Nodes[no_abs].center[0],
                                                    (MyFloat)Nodes[no_abs].center[1],
                                                    (MyFloat)Nodes[no_abs].center[2]});

    {   /* Carry this node's own length into what it reports upward: on a reused tree it may already
           exceed nominal, and a parent that did not hear about it would bound less than its contents. */
        const double own_excess = (double) Nodes[no_abs].len - nominal_len;
        if(own_excess > excess) {excess = own_excess;}
    }

    if(count_particles > 1) {multiple_flag = (1 << BITFLAG_MULTIPLEPARTICLES);}

    const unsigned int child_types_field =
        (child_types << BITFLAG_TYPEPRESENT_SHIFT) & BITFLAG_TYPEPRESENT_MASK;

    /* --- AoS write (write-only SoA publish follows immediately below) */
    const MyFloat wanted = (MyFloat)(nominal_len + excess);
    if(wanted > Nodes[no_abs].len) {Nodes[no_abs].len = wanted;}
    Nodes[no_abs].u.d.mass     = mass;
    Nodes[no_abs].u.d.s        = s;
    Nodes[no_abs].N_part       = count_particles;
    Nodes[no_abs].maxsoft      = maxsoft;
    Nodes[no_abs].u.d.bitflags = (Nodes[no_abs].u.d.bitflags
                                   & ~((1u << BITFLAG_MULTIPLEPARTICLES) | BITFLAG_TYPEPRESENT_MASK))
                                | (unsigned int) multiple_flag | child_types_field;
    Extnodes[no_abs].vs        = vs;
    Extnodes[no_abs].hmax      = hmax;
    for(int t = 0; t < 6; t++) Extnodes[no_abs].hmax_per_type[t] = hmax_per_type[t];
    Extnodes[no_abs].vmax      = vmax;
    Extnodes[no_abs].divVmax   = divVmax;
    Extnodes[no_abs].Flag      = GlobFlag;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    Nodes[no_abs].gasmass      = gasmass;
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    Nodes[no_abs].dustmass      = dustmass;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    Nodes[no_abs].cr_injection = (MyFloat) cr_injection;
#endif
#ifdef RT_USE_GRAVTREE
    for(int b = 0; b < N_RT_FREQ_BINS; b++) {
        Nodes[no_abs].stellar_lum[b] = stellar_lum[b];
    }
#ifdef CHIMES_STELLAR_FLUXES
    for(int b = 0; b < CHIMES_LOCAL_UV_NBINS; b++) {
        Nodes[no_abs].chimes_stellar_lum_G0[b]  = chimes_G0[b];
        Nodes[no_abs].chimes_stellar_lum_ion[b] = chimes_ion[b];
    }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    Nodes[no_abs].rt_source_lum_s       = rt_s;
    Extnodes[no_abs].rt_source_lum_vs   = rt_vs;
#endif
#ifdef SINK_PHOTONMOMENTUM
    Nodes[no_abs].sink_lum      = sink_lum;
    Nodes[no_abs].sink_lum_grad = sink_lum_grad;
#endif
#ifdef SINK_CALC_DISTANCES
    Nodes[no_abs].sink_mass = sink_mass;
    if(sink_mass > 0) {
        Nodes[no_abs].sink_pos = sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
        Nodes[no_abs].N_SINK   = N_SINK;
        Nodes[no_abs].sink_vel = sink_vel;
#ifdef SPECIAL_POINT_MOTION
        Nodes[no_abs].sink_acc = sink_acc;
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
        Nodes[no_abs].MaxFeedbackVel = max_fbvel;
#endif
#endif
    }
#endif
#ifdef DM_SCALARFIELD_SCREENING
    Nodes[no_abs].mass_dm     = mass_dm;
    Nodes[no_abs].s_dm        = s_dm;
    Extnodes[no_abs].vs_dm    = vs_dm;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    Nodes[no_abs].tidal_tensorps_prevstep = tidal_tensorps_prevstep;
#endif
    /* Write-only SoA publish from the just-written L1-hot AoS node (zero HBM reads,
     * zero GPU touches of Nodes_base/Extnodes_base). */
    const int no_k = no_abs - tree_base;
    soa->len[no_k]      = Nodes[no_abs].len;
    soa->bitflags[no_k] = Nodes[no_abs].u.d.bitflags;
    tree_mirror_put_moments(soa, no_k, Nodes[no_abs], Extnodes[no_abs]);
    return excess;
}

extern "C" int gpu_topnode_moment_resum(void)
{
    if(NTopnodes <= 0) {return 0;}

    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->bitflags || !soa->nextnode || !soa->sibling || !Nodes_base || !Extnodes_base) {
        printf("gpu_topnode_moment_resum: SoA not ready\n");
        return 1;
    }

    int tree_base = All.TreeNodeIndexBase;
    int MaxNodes_ = MaxNodes;
    int root_abs  = All.TreeNodeIndexBase;

    /* Start the recursive resum from the tree root (absolute index tree_base,
     * SoA index 0).  The root is always INTERNAL_TOPLEVEL when NTask > 1.
     * With NTask == 1 the root is the single topleaf — no resum needed. */
    if(!(Nodes_base[0].u.d.bitflags & (1u << BITFLAG_INTERNAL_TOPLEVEL))) {
        return 0;
    }

    /* Parallelize disjoint depth-2 (up to 64) or depth-3 (up to 512) subtrees
     * across OpenMP threads over host-resident AoS Nodes[]/Extnodes[], streaming
     * write-only SoA updates in parallel with exact deterministic child order. */
    constexpr int MAX_RESUM_JOBS = 512;
    const int frontier_depth = (NTopnodes >= 4096) ? 3 : 2;
    struct ResumSubtreeJob jobs[MAX_RESUM_JOBS];
    int n_jobs = 0;
    int bad_child = 0;

    collect_resum_frontier_(root_abs, tree_base, MaxNodes_, DomainLen,
                            0, frontier_depth, jobs, &n_jobs, MAX_RESUM_JOBS, &bad_child);
    if(bad_child) {endrun(6767); return 1;}

    if(n_jobs > 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if(n_jobs > 1 && gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopnodes))
#endif
        for(int j = 0; j < n_jobs; j++) {
            jobs[j].excess = topnode_resum_node_aos_(jobs[j].no_abs, soa, tree_base, MaxNodes_,
                                                     jobs[j].nominal_len, &jobs[j].bad_child,
                                                     frontier_depth, 0, NULL, NULL);
        }
        for(int j = 0; j < n_jobs; j++) {
            if(jobs[j].bad_child) {endrun(6767); return 1;}
        }
        double frontier_excess[MAX_RESUM_JOBS];
        for(int j = 0; j < n_jobs; j++) {frontier_excess[j] = jobs[j].excess;}
        int cursor = 0;
        topnode_resum_node_aos_(root_abs, soa, tree_base, MaxNodes_, DomainLen,
                                &bad_child, 0, frontier_depth, frontier_excess, &cursor);
        if(bad_child) {endrun(6767); return 1;}
    } else {
        topnode_resum_node_aos_(root_abs, soa, tree_base, MaxNodes_, DomainLen,
                                &bad_child, 0, 0, NULL, NULL);
        if(bad_child) {endrun(6767); return 1;}
    }

    return 0;
}

/* ===================================================================== */
/* gpu_mirror_publish_imported_batch                                     */
/*                                                                       */
/* Publish a contiguous L1-resident batch of `n` decoded imported        */
/* records starting at absolute node index `no_first`, streaming one SoA */
/* array at a time so host->HBM writes coalesce into full cache-line     */
/* write-combining bursts instead of interleaving 20+ disjoint streams   */
/* per node.                                                             */
/* ===================================================================== */
extern "C" void gpu_mirror_publish_imported_batch(struct gpu_gravity_tree_soa_t *m, int no_first,
                                                  const struct LETNodeWire *recs, int n)
{
    if(!m || !recs || n <= 0) {return;}
    const long k0 = (long)(no_first - All.TreeNodeIndexBase);
    const int fs0 = no_first - (All.TreeNodeIndexBase + MaxNodes);

    for(int q = 0; q < n; q++) {m->center[k0 + q] = recs[q].node.center;}
    for(int q = 0; q < n; q++) {m->len[k0 + q]    = recs[q].node.len;}
    GIZMO_TREE_MIRROR_PUT_MOMENTS_WITH(for(int q = 0; q < n; q++), k0 + q, recs[q].node, recs[q].extnode);
    if(m->node_ti) {for(int q = 0; q < n; q++) {m->node_ti[k0 + q] = recs[q].node.Ti_current;}}
    for(int q = 0; q < n; q++) {m->bitflags[k0 + q] = recs[q].node.u.d.bitflags;}
    for(int q = 0; q < n; q++) {m->sibling[k0 + q]  = recs[q].node.u.d.sibling;}
    for(int q = 0; q < n; q++) {m->nextnode[k0 + q] = recs[q].node.u.d.nextnode;}
    for(int q = 0; q < n; q++) {m->father[k0 + q]   = recs[q].node.u.d.father;}
    for(int q = 0; q < n; q++) {m->foreign_leaf_tag[fs0 + q]  = recs[q].leaf_tag;}
    for(int q = 0; q < n; q++) {m->foreign_leaf_type[fs0 + q] = recs[q].leaf_type;}
    for(int q = 0; q < n; q++) {m->foreign_leaf_zeta[fs0 + q] = recs[q].leaf_ags_zeta;}
    for(int q = 0; q < n; q++) {m->foreign_leaf_soft[fs0 + q] = recs[q].leaf_force_softening;}
}

/* One imported node into its mirror slot (k = no - tree_base) and identity slot (no - (tree_base + max_nodes)); the host install
   (gpu_mirror_publish_imported_node) and the device install (gpu_let_install_blocks) both write through this. */
static KOKKOS_INLINE_FUNCTION void mirror_put_imported_parts(const struct gpu_gravity_tree_soa_t *m, int no,
                                                            const struct NODE &n, const struct extNODE &e,
                                                            int leaf_tag, int leaf_type, MyFloat leaf_zeta, MyFloat leaf_soft,
                                                            int tree_base, int max_nodes)
{
    const long k = no - tree_base;   /* SoA index = MaxNodes + foreign slot */
    m->center[k] = n.center;
    m->len[k]    = n.len;
    tree_mirror_put_moments(m, k, n, e);
    if(m->node_ti) {m->node_ti[k] = n.Ti_current;}
    m->bitflags[k] = n.u.d.bitflags;
    m->sibling[k]  = n.u.d.sibling;
    m->nextnode[k] = n.u.d.nextnode;
    m->father[k]   = n.u.d.father;
    /* the identity mirror is indexed by the foreign slot, not by the SoA index */
    const int foreign_slot = no - (tree_base + max_nodes);
    m->foreign_leaf_tag[foreign_slot]  = leaf_tag;
    m->foreign_leaf_type[foreign_slot] = leaf_type;
    m->foreign_leaf_zeta[foreign_slot] = leaf_zeta;
    m->foreign_leaf_soft[foreign_slot] = leaf_soft;
}

static KOKKOS_INLINE_FUNCTION void mirror_put_imported_node(const struct gpu_gravity_tree_soa_t *m, int no, const struct LETNodeWire *rec,
                                                           int tree_base, int max_nodes)
{
    mirror_put_imported_parts(m, no, rec->node, rec->extnode, rec->leaf_tag, rec->leaf_type,
                              rec->leaf_ags_zeta, rec->leaf_force_softening, tree_base, max_nodes);
}

/* In-place view of one record being installed: the same member names let_wire_fields() / let_leaf_*_fields() address on
 * struct LETNodeWire, but node/extnode alias the destination AoS slot (Nodes[abs]/Extnodes[abs]) and the leaf-identity
 * sidecar stays in registers.  Decoding through it writes every field straight from the wire bytes into the installed
 * slot, so no full LETNodeWire temporary (~376 B/lane private scratch on gfx90a) is ever materialized. */
struct let_install_rec_view {
    int             remote_id;
    int             leaf_tag;
    struct NODE    &node;
    struct extNODE &extnode;
    MyFloat         leaf_ags_zeta;
    MyFloat         leaf_force_softening;
    int             leaf_type;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    MyIDType        leaf_id;
#endif
};

/* let_wire_decode() into an in-place view: byte-identical install image (the slot is zeroed, padding included, then the sent
 * fields read, then the unsent ones restored by the same shared field lists).  Returns 0 on an unknown kind or overrun. */
static KOKKOS_INLINE_FUNCTION int let_wire_decode_in_place(int kind, let_wire_reader &rd, let_install_rec_view &w,
                                                           integertime ti_build)
{
    if(kind != LET_WIRE_KIND_FULL && kind != LET_WIRE_KIND_LEAF &&
       kind != LET_WIRE_KIND_LEAF_PLAIN && kind != LET_WIRE_KIND_LEAF_RT) {return 0;}
    memset(&w.node,    0, sizeof(struct NODE));
    memset(&w.extnode, 0, sizeof(struct extNODE));
    w.remote_id            = 0;
    w.leaf_tag             = 0;
    w.leaf_ags_zeta        = (MyFloat) 0;
    w.leaf_force_softening = (MyFloat) 0;
    w.leaf_type            = 0;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    w.leaf_id              = (MyIDType) 0;
#endif
    let_wire_fields(rd, w, kind);
    if(rd.bad) {return 0;}
    w.node.u.d.father = -1;
    if(kind != LET_WIRE_KIND_FULL)
    {
        w.remote_id = -1;
        let_leaf_assign set;
        let_leaf_derived_fields(set, w, ti_build);
        if(kind == LET_WIRE_KIND_LEAF_PLAIN) {let_leaf_plain_extra_fields(set, w);}
        else if(kind == LET_WIRE_KIND_LEAF_RT)
        {
            const Vec3<MyFloat> raw_v = w.extnode.vs;
            let_leaf_rt_derived_fields(set, w, raw_v);
        }
    }
    return 1;
}

/* let_wire_link_record() applied to an installed slot's links (same rule: in-subtree wire index -> slot_base + index,
 * LET_WIRE_EXIT -> exit_to; anything else rejects the record). */
static KOKKOS_INLINE_FUNCTION int let_wire_link_in_place(struct NODE &n, int lo, int hi, int exit_to, int slot_base)
{
    const int sib  = n.u.d.sibling;
    const int next = n.u.d.nextnode;
    const int sib_ok  = (sib == LET_WIRE_EXIT)  || (sib >= lo && sib < hi);
    const int next_ok = (next == LET_WIRE_EXIT) || (next >= lo && next < hi);
    if(!sib_ok || !next_ok) {return 0;}
    n.u.d.sibling  = (sib == LET_WIRE_EXIT)  ? exit_to : slot_base + sib;
    n.u.d.nextnode = (next == LET_WIRE_EXIT) ? exit_to : slot_base + next;
    return 1;
}

extern "C" void gpu_mirror_publish_imported_node(struct gpu_gravity_tree_soa_t *m, int no, const struct LETNodeWire *rec)
{
    mirror_put_imported_node(m, no, rec, All.TreeNodeIndexBase, MaxNodes);
}

extern "C" int gpu_set_soa_nextnode(int abs_idx, int new_nextnode)
{
    grav_host_tree_set_nextnode(abs_idx, new_nextnode);
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->nextnode) {return 1;}
    const int k = gpu_gravity_tree_mirror_slot(abs_idx);
    if(k < 0) {return 1;}
    soa->nextnode[k] = new_nextnode;
    return 0;
}

/* Sibling twin of gpu_set_soa_nextnode: mirror a single AoS sibling write into
 * the SoA node slot.  The walk reads node sibling/nextnode from the SoA, so any
 * host-side node-pointer fixup between tree builds (MAINTAIN_TREE_IN_REARRANGE)
 * must update both. */
extern "C" int gpu_set_soa_sibling(int abs_idx, int new_sibling)
{
    grav_host_tree_set_sibling(abs_idx, new_sibling);
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->sibling) {return 1;}
    const int k = gpu_gravity_tree_mirror_slot(abs_idx);
    if(k < 0) {return 1;}
    soa->sibling[k] = new_sibling;
    return 0;
}

/* Bitflags twin of gpu_set_soa_nextnode: the gravity walks classify a node from its SoA bitflags, so a host-side change to a
 * node's flags after the mirror was filled must reach both. */
extern "C" int gpu_set_soa_bitflags(int abs_idx, unsigned int new_bitflags)
{
    grav_host_tree_set_bitflags(abs_idx, new_bitflags);
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->bitflags) {return 1;}
    const int k = gpu_gravity_tree_mirror_slot(abs_idx);
    if(k < 0) {return 1;}
    soa->bitflags[k] = new_bitflags;
    return 0;
}

extern "C" int gpu_set_soa_foreign_leaf_tag(int abs_idx, int new_tag)
{
    grav_host_tree_set_foreign_leaf_tag(abs_idx, new_tag);
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->foreign_leaf_tag) {return 1;}
    const int fs = abs_idx - (All.TreeNodeIndexBase + MaxNodes);
    if(fs < 0 || fs >= soa->foreign_leaf_cap) {return 1;}
    soa->foreign_leaf_tag[fs] = new_tag;
    return 0;
}

/* =========================================================================
 * gpu_let_install_blocks -- the LET install's decode-and-store pass on the device.
 *
 * The host plans the received streams into blocks (let_wire_plan_stream: kinds checked, records fitted to their stream, a
 * block never across a subtree) and hands them here as offsets into the receive buffer.  The buffer is copied to device
 * memory once, sized from the received total and freed before this returns.  One team per block: a team prefix sum over the
 * record sizes (from the kind bytes) gives each record's offset, and each lane decodes its records with the shared decoder,
 * resolves their links with the shared rule and stores them -- node, extnode, foreign-leaf identity, mirror -- exactly as
 * the host install's sink does.  Every record has its own slot, so the result does not depend on the order.
 * Returns -1 when every block installed, else the lowest failing block (the host then re-decodes it to name the record),
 * -2 when the device copy could not be had (nothing has been written; the caller installs on the host), or
 * -3 on device failure (controlled stop requested; slots may be partially written, caller must not fall back to host install).
 * ========================================================================= */
static const std::string g_let_install_recover_lbl("let_install_err_recover");

/* =========================================================================
 * Persistent device staging slot for gpu_let_install_blocks() (GPU_TREE_PASSES_ON_DEVICE=1).
 *
 * Reuses a single persistent <= 64 MiB device slot across XOR windows to avoid
 * per-window device malloc/free churn. Released explicitly by
 * gpu_let_install_ring_release() BEFORE Kokkos::finalize(), and trimmable by
 * gpu_let_install_ring_trim_if_idle() under OOM pressure when idle.
 * ========================================================================= */
namespace {

static constexpr size_t GIZMO_LET_RING_SLOT_WIRE_CAP = 512ULL * 1024ULL * 1024ULL;
static constexpr size_t GIZMO_LET_RING_SLOT_WIRE_CAP_LARGE = 1536ULL * 1024ULL * 1024ULL;
static size_t let_ring_slot_wire_cap(void)
{
    size_t free_b = 0, total_b = 0;
    if(gizmo_gpu_device_memory(&free_b, &total_b) && total_b >= (64ULL << 30)) {
        return GIZMO_LET_RING_SLOT_WIRE_CAP_LARGE;
    }
    return GIZMO_LET_RING_SLOT_WIRE_CAP;
}
static const std::string g_let_ring_fence_lbl("let_install_slot_trim");

struct LetDevRingSlot {
    unsigned char            *dev_wire        = nullptr;
    size_t                    dev_wire_cap    = 0;
    struct let_install_block *dev_blk         = nullptr;
    size_t                    dev_blk_cap     = 0;
    long long                *dev_bad         = nullptr;
    int                      *dev_rid         = nullptr;
    size_t                    dev_rid_cap     = 0;
    size_t                   *dev_rid_off     = nullptr;
    size_t                    dev_rid_off_cap = 0;
    int                       sync_borrowed   = 0;
};

struct LetDevRingState {
    LetDevRingSlot slot[1];
    int            acquiring = 0;
    int            closed = 0;
};

static LetDevRingState g_let_ring;

static void let_ring_free_slot_bufs_unfenced(LetDevRingSlot &s)
{
    if(s.dev_wire)    {gizmo_gpu_free_device_unfenced(s.dev_wire);    s.dev_wire    = nullptr; s.dev_wire_cap    = 0;}
    if(s.dev_blk)     {gizmo_gpu_free_device_unfenced(s.dev_blk);     s.dev_blk     = nullptr; s.dev_blk_cap     = 0;}
    if(s.dev_bad)     {gizmo_gpu_free_device_unfenced(s.dev_bad);     s.dev_bad     = nullptr;}
    if(s.dev_rid)     {gizmo_gpu_free_device_unfenced(s.dev_rid);     s.dev_rid     = nullptr; s.dev_rid_cap     = 0;}
    if(s.dev_rid_off) {gizmo_gpu_free_device_unfenced(s.dev_rid_off); s.dev_rid_off = nullptr; s.dev_rid_off_cap = 0;}
    s.sync_borrowed = 0;
}

/* Ensure slot `idx` holds at least wire_bytes, nblocks, dev_bad, and optional rid staging.
 * Checks actual rounded peak growth bytes against gizmo_device_has_room(..., 0.45).
 * Returns 1 on success, 0 on decline (allocation unavailable), -3 if controlled stop requested. */
static int let_ring_ensure_slot(int idx, size_t wire_bytes, size_t nblocks, int stage_rid, size_t rid_nodes)
{
    if(g_let_ring.closed) {return 0;}
    LetDevRingSlot &s = g_let_ring.slot[idx];
    const size_t wire_cap  = let_ring_slot_wire_cap();
    const size_t want_wire = (wire_bytes > 0) ? wire_bytes : 1;
    const size_t want_blk  = (nblocks > 0) ? nblocks : 1;
    if(want_wire > wire_cap) {return 0;}

    struct AcqGuard {
        int &flag;
        AcqGuard(int &f) : flag(f) {flag = 1;}
        ~AcqGuard() {flag = 0;}
    } acq(g_let_ring.acquiring);

    size_t grow_w = want_wire;
    if(want_wire > s.dev_wire_cap && s.dev_wire_cap > 0 && grow_w < s.dev_wire_cap * 2) {
        grow_w = (s.dev_wire_cap * 2 <= wire_cap) ? (s.dev_wire_cap * 2) : wire_cap;
    }
    size_t grow_b = want_blk;
    if(want_blk > s.dev_blk_cap && s.dev_blk_cap > 0 && grow_b < s.dev_blk_cap * 2) {grow_b = s.dev_blk_cap * 2;}
    size_t grow_rid = rid_nodes;
    if(stage_rid && rid_nodes > s.dev_rid_cap && s.dev_rid_cap > 0 && grow_rid < s.dev_rid_cap * 2) {grow_rid = s.dev_rid_cap * 2;}
    size_t grow_roff = want_blk;
    if(stage_rid && want_blk > s.dev_rid_off_cap && s.dev_rid_off_cap > 0 && grow_roff < s.dev_rid_off_cap * 2) {grow_roff = s.dev_rid_off_cap * 2;}

    size_t peak_add = 0;
    if(want_wire > s.dev_wire_cap)             {peak_add += grow_w;}
    if(want_blk  > s.dev_blk_cap)              {peak_add += grow_b * sizeof(struct let_install_block);}
    if(!s.dev_bad)                             {peak_add += sizeof(long long);}
    if(stage_rid && rid_nodes > s.dev_rid_cap) {peak_add += grow_rid * sizeof(int);}
    if(stage_rid && want_blk > s.dev_rid_off_cap) {peak_add += grow_roff * sizeof(size_t);}
    if(peak_add > 0 && !gizmo_device_has_room(peak_add, 0.45)) {return 0;}

    if(want_wire > s.dev_wire_cap) {
        unsigned char *nd = (unsigned char *) gizmo_gpu_alloc_device(grow_w, "let_ring_dev_wire");
        if(gizmo_controlled_stop_local_reason() != NULL) {if(nd) {gizmo_gpu_free_device_unfenced(nd);} return -3;}
        if(!nd && grow_w > want_wire) {
            grow_w = want_wire;
            nd = (unsigned char *) gizmo_gpu_alloc_device(grow_w, "let_ring_dev_wire");
            if(gizmo_controlled_stop_local_reason() != NULL) {if(nd) {gizmo_gpu_free_device_unfenced(nd);} return -3;}
        }
        if(!nd) {return 0;}
        if(s.dev_wire) {gizmo_gpu_free_device_unfenced(s.dev_wire);}
        s.dev_wire = nd;
        s.dev_wire_cap = grow_w;
    }
    if(want_blk > s.dev_blk_cap) {
        struct let_install_block *nb = (struct let_install_block *) gizmo_gpu_alloc_device(grow_b * sizeof(struct let_install_block), "let_ring_dev_blk");
        if(gizmo_controlled_stop_local_reason() != NULL) {if(nb) {gizmo_gpu_free_device_unfenced(nb);} return -3;}
        if(!nb && grow_b > want_blk) {
            grow_b = want_blk;
            nb = (struct let_install_block *) gizmo_gpu_alloc_device(grow_b * sizeof(struct let_install_block), "let_ring_dev_blk");
            if(gizmo_controlled_stop_local_reason() != NULL) {if(nb) {gizmo_gpu_free_device_unfenced(nb);} return -3;}
        }
        if(!nb) {return 0;}
        if(s.dev_blk) {gizmo_gpu_free_device_unfenced(s.dev_blk);}
        s.dev_blk = nb;
        s.dev_blk_cap = grow_b;
    }
    if(!s.dev_bad) {
        s.dev_bad = (long long *) gizmo_gpu_alloc_device(sizeof(long long), "let_ring_dev_bad");
        if(gizmo_controlled_stop_local_reason() != NULL) {if(s.dev_bad) {gizmo_gpu_free_device_unfenced(s.dev_bad); s.dev_bad = nullptr;} return -3;}
        if(!s.dev_bad) {return 0;}
    }
    if(stage_rid && rid_nodes > s.dev_rid_cap) {
        int *nr = (int *) gizmo_gpu_alloc_device(grow_rid * sizeof(int), "let_ring_dev_rid");
        if(gizmo_controlled_stop_local_reason() != NULL) {if(nr) {gizmo_gpu_free_device_unfenced(nr);} return -3;}
        if(!nr && grow_rid > rid_nodes) {
            grow_rid = rid_nodes;
            nr = (int *) gizmo_gpu_alloc_device(grow_rid * sizeof(int), "let_ring_dev_rid");
            if(gizmo_controlled_stop_local_reason() != NULL) {if(nr) {gizmo_gpu_free_device_unfenced(nr);} return -3;}
        }
        if(!nr) {return 0;}
        if(s.dev_rid) {gizmo_gpu_free_device_unfenced(s.dev_rid);}
        s.dev_rid = nr;
        s.dev_rid_cap = grow_rid;
    }
    if(stage_rid && want_blk > s.dev_rid_off_cap) {
        size_t *no = (size_t *) gizmo_gpu_alloc_device(grow_roff * sizeof(size_t), "let_ring_dev_rid_off");
        if(gizmo_controlled_stop_local_reason() != NULL) {if(no) {gizmo_gpu_free_device_unfenced(no);} return -3;}
        if(!no && grow_roff > want_blk) {
            grow_roff = want_blk;
            no = (size_t *) gizmo_gpu_alloc_device(grow_roff * sizeof(size_t), "let_ring_dev_rid_off");
            if(gizmo_controlled_stop_local_reason() != NULL) {if(no) {gizmo_gpu_free_device_unfenced(no);} return -3;}
        }
        if(!no) {return 0;}
        if(s.dev_rid_off) {gizmo_gpu_free_device_unfenced(s.dev_rid_off);}
        s.dev_rid_off = no;
        s.dev_rid_off_cap = grow_roff;
    }
    return 1;
}

static std::vector<size_t> g_let_rid_off_host;
static std::vector<int>    g_let_rid_stage_host;

} /* anonymous namespace */

extern "C" int gpu_let_install_ring_trim_if_idle(void)
{
    if(g_let_ring.acquiring || g_let_ring.slot[0].sync_borrowed) {
        return 0;
    }
    const bool any_alloc =
        (g_let_ring.slot[0].dev_wire || g_let_ring.slot[0].dev_blk || g_let_ring.slot[0].dev_bad ||
         g_let_ring.slot[0].dev_rid  || g_let_ring.slot[0].dev_rid_off);
    if(!any_alloc) {return 0;}
    try {
        Kokkos::DefaultExecutionSpace().fence(g_let_ring_fence_lbl);
    } catch(...) {
        return 0;
    }
    let_ring_free_slot_bufs_unfenced(g_let_ring.slot[0]);
    return 1;
}

extern "C" void gpu_let_install_ring_release(void)
{
    g_let_ring.closed = 1;
    let_ring_free_slot_bufs_unfenced(g_let_ring.slot[0]);
    std::vector<size_t>().swap(g_let_rid_off_host);
    std::vector<int>().swap(g_let_rid_stage_host);
}

extern "C" long long gpu_let_install_blocks(const unsigned char *recv_buf, size_t recv_bytes,
                                           const struct let_install_block *blocks_host, int nblocks, integertime ti_build,
                                           struct let_wire_kind_sizes kind_sizes, int foreign_id_cap,
                                           int *foreign_remote_id_host, int foreign_remote_id_cap)
{
    if(nblocks <= 0) {return -1;}
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
    } catch(...) {
        gizmo_request_controlled_stop(7712, "gpu_let_install_blocks: All-mirror sync failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -3;
    }
    /* A build without a device installs on the host: the pass would only copy the receive buffer once more. */
    if(gizmo_gpu_default_space_is_host()) {return -2;}
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa) {return -2;}
    const int track_rid = (foreign_remote_id_host != NULL && foreign_remote_id_cap > 0);
    /* Stage only this round's installed nodes' remote_ids (O(round_nodes) D2H, zero H2D upload of
     * foreign_remote_id_host) and scatter into foreign_remote_id_host after a clean fence so earlier
     * rounds' entries stay untouched on the host. Reuse persistent host staging vectors across rounds. */
    std::vector<size_t> &rid_off_host = g_let_rid_off_host;
    std::vector<int>    &rid_stage_host = g_let_rid_stage_host;
    size_t rid_total_nodes = 0;
    if(track_rid)
    {
        try
        {
            if(rid_off_host.size() < (size_t) nblocks) {rid_off_host.resize((size_t) nblocks);}
            for(int b = 0; b < nblocks; b++)
            {
                rid_off_host[(size_t) b] = rid_total_nodes;
                const int cnt = blocks_host[b].j1 - blocks_host[b].j0;
                if(cnt > 0) {rid_total_nodes += (size_t) cnt;}
            }
            if(rid_total_nodes > 0 && rid_stage_host.size() < rid_total_nodes) {rid_stage_host.resize(rid_total_nodes);}
        }
        catch(const std::bad_alloc &)
        {
            return -2;
        }
    }
    const int stage_rid = (track_rid && rid_total_nodes > 0) ? 1 : 0;
    unsigned char *buf_dev = NULL;
    struct let_install_block *blk_dev = NULL;
    long long *bad_dev = NULL;
    int    *f_rid_dev   = NULL;
    size_t *rid_off_dev = NULL;
    int using_ring_slot0 = 0;
    struct SyncBorrowGuard {
        int &flag;
        int active;
        explicit SyncBorrowGuard(int &f) : flag(f), active(0) {}
        void engage(void) {flag = 1; active = 1;}
        void release(void) {if(active) {flag = 0; active = 0;}}
        ~SyncBorrowGuard() {release();}
    } slot0_borrow_guard(g_let_ring.slot[0].sync_borrowed);
    auto free_dev_bufs_unfenced = [&]() {
        auto take_free = [](auto *&p) {
            if(p) { auto *q = p; p = NULL; gizmo_gpu_free_device_unfenced(q); }
        };
        if(!using_ring_slot0) {
            take_free(rid_off_dev);
            take_free(f_rid_dev);
            take_free(buf_dev);
            take_free(blk_dev);
            take_free(bad_dev);
        } else {
            rid_off_dev = NULL; f_rid_dev = NULL;
            buf_dev = NULL; blk_dev = NULL; bad_dev = NULL;
            slot0_borrow_guard.release();
            using_ring_slot0 = 0;
        }
    };
    long long bad_host = 0;
    const long long none = (long long) nblocks;
    try
    {
        /* Reuse persistent ring slot 0 for synchronous device installs up to the HBM-sized cap
         * to eliminate per-window device malloc/free churn across XOR windows on GPU_TREE_PASSES_ON_DEVICE=1.
         * Hold slot0_borrow_guard across all subsequent staging allocations, copies, kernel, fence,
         * and cleanup so an OOM retry cannot trim slot 0 out from under live pointers. */
        if(!g_let_ring.slot[0].sync_borrowed && recv_bytes <= let_ring_slot_wire_cap()) {
            const int rc_r0 = let_ring_ensure_slot(0, recv_bytes > 0 ? recv_bytes : 1, (size_t) nblocks, stage_rid, rid_total_nodes);
            if(rc_r0 == -3) {return -3;}
            if(rc_r0 == 1) {
                slot0_borrow_guard.engage();
                buf_dev = g_let_ring.slot[0].dev_wire;
                blk_dev = g_let_ring.slot[0].dev_blk;
                bad_dev = g_let_ring.slot[0].dev_bad;
                if(stage_rid) {
                    f_rid_dev   = g_let_ring.slot[0].dev_rid;
                    rid_off_dev = g_let_ring.slot[0].dev_rid_off;
                }
                using_ring_slot0 = 1;
            }
        }
        /* Non-throwing decline: a device that cannot hold one more receive-buffer-sized block sends the install to the host.
         * If an internal pool trim recorded a controlled stop during allocation, abort with -3 instead of falling back. */
        if(!using_ring_slot0) {
            buf_dev = (unsigned char *) gizmo_gpu_alloc_device(recv_bytes > 0 ? recv_bytes : 1, "let_install_recv");
            if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_bufs_unfenced(); return -3;}
            blk_dev = (struct let_install_block *) gizmo_gpu_alloc_device((size_t) nblocks * sizeof(struct let_install_block), "let_install_blocks");
            if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_bufs_unfenced(); return -3;}
            bad_dev = (long long *) gizmo_gpu_alloc_device(sizeof(long long), "let_install_bad");
            if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_bufs_unfenced(); return -3;}
            if(stage_rid)
            {
                f_rid_dev = (int *) gizmo_gpu_alloc_device(rid_total_nodes * sizeof(int), "let_install_rid");
                if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_bufs_unfenced(); return -3;}
                rid_off_dev = (size_t *) gizmo_gpu_alloc_device((size_t) nblocks * sizeof(size_t), "let_install_rid_off");
                if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_bufs_unfenced(); return -3;}
            }
        }
        if(!buf_dev || !blk_dev || !bad_dev || (stage_rid && (!f_rid_dev || !rid_off_dev)))
        {
            free_dev_bufs_unfenced();
            return -2;
        }
        if(!gizmo_gpu_copy_to_device_staged(buf_dev, recv_buf, recv_bytes))   /* the receive buffer is pageable and 1-2 GB: staged */
        {
            free_dev_bufs_unfenced();
            return -3; /* fail_staged already requested a controlled stop */
        }
        const Kokkos::DefaultExecutionSpace exec;
        Kokkos::View<struct let_install_block *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> bto(blk_dev, (size_t) nblocks);
        Kokkos::View<const struct let_install_block *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> bfrom(blocks_host, (size_t) nblocks);
        Kokkos::deep_copy(exec, bto, bfrom);
        Kokkos::View<long long, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> bad_v(bad_dev);
        Kokkos::View<const long long, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> bad_init(&none);
        Kokkos::deep_copy(exec, bad_v, bad_init);
        if(stage_rid)
        {
            Kokkos::View<size_t *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> odev(rid_off_dev, (size_t) nblocks);
            Kokkos::View<const size_t *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> ohost(rid_off_host.data(), (size_t) nblocks);
            Kokkos::deep_copy(exec, odev, ohost);
        }
        struct NODE    *No = Nodes;
        struct extNODE *Ex = Extnodes;
        int     *f_tag  = ForeignLeafTag;
        int     *f_type = ForeignLeafType;
        MyFloat *f_zeta = ForeignLeafZeta;
        MyFloat *f_soft = ForeignLeafSoft;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
        MyIDType *f_id = ForeignLeafID;
        const int f_id_cap = foreign_id_cap;
#else
        (void) foreign_id_cap;
#endif
        int *f_rid = f_rid_dev;
        const size_t *rid_off_d = rid_off_dev;
        const struct global_data_all_processes *host_all = gizmo_host_all_ptr();
        const int tree_base = host_all->TreeNodeIndexBase, max_nodes = MaxNodes, n_foreign = AllocatedForeignNodes;
        struct gpu_gravity_tree_soa_t mirror = *soa;   /* the mirror's arrays, captured by value */
        const unsigned char *buf = buf_dev;
        const struct let_install_block *blk = blk_dev;
        long long *bad = bad_dev;
        using InstallPolicy = Kokkos::TeamPolicy<Kokkos::DefaultExecutionSpace>;
        Kokkos::parallel_for("let_install_blocks", InstallPolicy(exec, nblocks, Kokkos::AUTO), KOKKOS_LAMBDA(const InstallPolicy::member_type &team) {
            const struct let_install_block b = blk[team.league_rank()];
            const size_t r_base = rid_off_d ? rid_off_d[team.league_rank()] : (size_t) 0;
            const unsigned char *kinds = buf + b.kinds_off;
            const unsigned char *payload = buf + b.payload_off, *end = buf + b.end_off;
            int failed = 0;
            Kokkos::parallel_scan(Kokkos::TeamThreadRange(team, b.j1 - b.j0), [&](const int q, long long &off, const bool final) {
                const int j = b.j0 + q;
                const int kind = (int) kinds[j];
                if(final)
                {
                    struct LETNodeWire rec;
                    let_wire_reader rd = {payload + off, end, 0};
                    if(!let_wire_decode(kind, rd, &rec, ti_build) || !let_wire_link_record(rec, b.lo, b.hi, b.exit_to, b.slot_base)) {failed = 1;}
                    else
                    {
                        const int abs_idx = b.slot_base + j;
                        No[abs_idx] = rec.node;
                        Ex[abs_idx] = rec.extnode;
                        const int foreign_slot = abs_idx - (tree_base + max_nodes);
                        if(f_tag && foreign_slot >= 0 && foreign_slot < n_foreign)
                        {
                            f_tag[foreign_slot]  = rec.leaf_tag;
                            f_type[foreign_slot] = rec.leaf_type;
                            f_zeta[foreign_slot] = rec.leaf_ags_zeta;
                            f_soft[foreign_slot] = rec.leaf_force_softening;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                            if(f_id && foreign_slot < f_id_cap) {f_id[foreign_slot] = rec.leaf_id;}
#endif
                        }
                        if(f_rid) {f_rid[r_base + (size_t) q] = rec.remote_id;}
                        struct gpu_gravity_tree_soa_t m = mirror;
                        mirror_put_imported_node(&m, abs_idx, &rec, tree_base, max_nodes);
                    }
                }
                off += (kind >= 0 && kind < LET_WIRE_KIND_COUNT) ? kind_sizes.bytes[kind] : 0;   /* planner validated kind in [1, LET_WIRE_KIND_COUNT) */
            });
            if(failed) {Kokkos::atomic_min(bad, (long long) team.league_rank());}
        });
        exec.fence("let_install_blocks");
        if(gizmo_gpu_check_last_error("let_install_blocks", nblocks) != 0)
        {
            free_dev_bufs_unfenced();
            return -3;
        }
        {
            Kokkos::View<long long, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h(&bad_host);
            Kokkos::deep_copy(exec, h, bad_v);
            exec.fence("let_install_readback");
            if(stage_rid && bad_host >= (long long) nblocks)
            {
                Kokkos::View<int *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> rhost(rid_stage_host.data(), rid_total_nodes);
                Kokkos::View<const int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> rdev(f_rid_dev, rid_total_nodes);
                Kokkos::deep_copy(exec, rhost, rdev);
                exec.fence("let_install_rid_readback");
                if(f_tag)
                {
                    const int slot_lim = (n_foreign < foreign_remote_id_cap) ? n_foreign : foreign_remote_id_cap;
#ifdef _OPENMP
                    #pragma omp parallel for schedule(static) if(nblocks > 1 && rid_total_nodes >= 4096)
#endif
                    for(int b = 0; b < nblocks; b++)
                    {
                        const int cnt = blocks_host[b].j1 - blocks_host[b].j0;
                        if(cnt <= 0) {continue;}
                        const size_t r_base = rid_off_host[(size_t) b];
                        const int slot_start = blocks_host[b].slot_base + blocks_host[b].j0 - (tree_base + max_nodes);
                        const int q0 = (slot_start < 0) ? -slot_start : 0;
                        const int q1 = (slot_start + cnt > slot_lim) ? (slot_lim - slot_start) : cnt;
                        if(q1 > q0)
                        {
                            memcpy(foreign_remote_id_host + (slot_start + q0),
                                   rid_stage_host.data() + (r_base + (size_t) q0),
                                   (size_t)(q1 - q0) * sizeof(int));
                        }
                    }
                }
            }
        }
    }
    catch(...)
    {
        try { Kokkos::fence(g_let_install_recover_lbl); }
        catch(const std::exception &e) {
            char fmsg[256];
            snprintf(fmsg, sizeof(fmsg), "gpu_let_install_blocks: recovery fence failed: %s", e.what());
            gizmo_fatal_hard_exit_reviewed(7712, fmsg, __FILE__, __LINE__, __FUNCTION__);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(7712, "gpu_let_install_blocks: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        free_dev_bufs_unfenced();
        gizmo_request_controlled_stop(7712, "gpu_let_install_blocks: device copy/launch/fence failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -3;
    }
    free_dev_bufs_unfenced();
    return (bad_host < (long long) nblocks) ? bad_host : -1;
}

extern "C" long long gpu_let_install_device_window(const unsigned char *d_recv_buf, size_t recv_bytes,
                                                   const struct let_install_dev_peer *peers_host, int n_peers,
                                                   const struct let_install_dev_block *blocks_host, int n_blocks,
                                                   integertime ti_build, struct let_wire_kind_sizes kind_sizes,
                                                   int foreign_id_cap, int *foreign_remote_id_host,
                                                   int foreign_remote_id_cap, int *bad_peer_out)
{
    if(bad_peer_out) {*bad_peer_out = -1;}
    if(n_peers <= 0 || n_blocks <= 0) {return -1;}
    if(!d_recv_buf || !peers_host || !blocks_host) {return -2;}
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
    } catch(...) {
        gizmo_request_controlled_stop(7713, "gpu_let_install_device_window: All-mirror sync failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -3;
    }
    if(gizmo_gpu_default_space_is_host()) {return -2;}
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa) {return -2;}

    /* O(n_peers + n_blocks) host descriptor bounds validation before launching any GPU kernel.  Every installed slot
     * [slot_base + j0, slot_base + j1) must lie inside the allocated foreign range of the AoS tree, inside the device
     * mirror's node capacity, and inside its foreign-leaf sidecar, since the decode kernel writes them unchecked. */
    const long long tree_base_ll = (long long) gizmo_host_all_ptr()->TreeNodeIndexBase;
    const long long foreign_lo   = tree_base_ll + (long long) MaxNodes;
    const long long foreign_hi   = foreign_lo + (long long) AllocatedForeignNodes;
    const long long mirror_hi    = tree_base_ll + (long long) gpu_gravity_tree_capacity();
    const long long sidecar_hi   = foreign_lo + (long long) soa->foreign_leaf_cap;
    for(int a = 0; a < n_peers; a++) {
        const struct let_install_dev_peer &p = peers_host[a];
        if(p.stream_off < 0 || p.span < 0 || p.rcount < 0 ||
           (size_t) p.stream_off > recv_bytes ||
           (size_t) p.span > recv_bytes - (size_t) p.stream_off ||
           (long long) p.rcount > p.span ||
           p.blk_begin < 0 || p.blk_begin > p.blk_end || p.blk_end > n_blocks) {
            if(bad_peer_out) {*bad_peer_out = a;}
            return -4;
        }
    }
    for(int b = 0; b < n_blocks; b++) {
        const struct let_install_dev_block &blk = blocks_host[b];
        if(blk.peer_idx < 0 || blk.peer_idx >= n_peers) {
            if(bad_peer_out) {*bad_peer_out = 0;}
            return -4;
        }
        const struct let_install_dev_peer &p = peers_host[blk.peer_idx];
        if(b < p.blk_begin || b >= p.blk_end ||
           blk.j0 < 0 || blk.j0 > blk.j1 || blk.j1 > p.rcount) {
            if(bad_peer_out) {*bad_peer_out = blk.peer_idx;}
            return -4;
        }
        if(blk.j1 > blk.j0) {
            const long long s_lo = (long long) blk.slot_base + (long long) blk.j0;
            const long long s_hi = (long long) blk.slot_base + (long long) blk.j1;
            if(s_lo < foreign_lo || s_hi > foreign_hi || s_hi > mirror_hi || s_hi > sidecar_hi) {
                if(bad_peer_out) {*bad_peer_out = blk.peer_idx;}
                return -4;
            }
        }
    }

    const int track_rid = (foreign_remote_id_host != NULL && foreign_remote_id_cap > 0);
    size_t rid_total_nodes = 0;
    for(int b = 0; b < n_blocks; b++) {
        const int cnt = blocks_host[b].j1 - blocks_host[b].j0;
        if(cnt > 0) {
            const size_t end_r = blocks_host[b].rid_off + (size_t) cnt;
            if(end_r > rid_total_nodes) {rid_total_nodes = end_r;}
        }
    }
    const int stage_rid = (track_rid && rid_total_nodes > 0) ? 1 : 0;

    /* Host staging declared OUTSIDE try so catch fences before any destructor runs. */
    std::vector<int> rid_stage_host;
    long long bad_pair_host[2] = {(long long) n_peers, (long long) n_blocks};
    if(stage_rid) {
        try {
            rid_stage_host.resize(rid_total_nodes);
        } catch(const std::bad_alloc &) {
            return -2;
        }
    }

    const size_t need_dev =
          (size_t) n_peers  * (sizeof(struct let_install_dev_peer) + sizeof(int))
        + (size_t) n_blocks * (sizeof(struct let_install_dev_block) + 3ULL * sizeof(long long))
        + 2ULL * sizeof(long long)
        + (stage_rid ? (rid_total_nodes * sizeof(int)) : 0ULL);
    if(!gizmo_device_has_room(need_dev, 0.5)) {return -2;}

    struct let_install_dev_peer  *d_peers    = NULL;
    struct let_install_dev_block *d_blocks   = NULL;
    long long                    *d_blk_sz   = NULL;
    long long                    *d_pay_off  = NULL;
    long long                    *d_pay_end  = NULL;
    int                          *d_bad_peer = NULL;
    long long                    *d_bad_pair = NULL;
    int                          *d_rid      = NULL;

    auto free_dev_unfenced = [&]() {
        auto tf = [](auto *&p) {
            if(p) { auto *q = p; p = NULL; gizmo_gpu_free_device_unfenced(q); }
        };
        tf(d_rid);
        tf(d_bad_pair);
        tf(d_bad_peer);
        tf(d_pay_end);
        tf(d_pay_off);
        tf(d_blk_sz);
        tf(d_blocks);
        tf(d_peers);
    };

    Kokkos::DefaultExecutionSpace ex;
    try
    {
        d_peers    = (struct let_install_dev_peer *)  gizmo_gpu_alloc_device((size_t) n_peers  * sizeof(struct let_install_dev_peer),  "let_dev_inst_peers");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_unfenced(); return -3;}
        d_blocks   = (struct let_install_dev_block *) gizmo_gpu_alloc_device((size_t) n_blocks * sizeof(struct let_install_dev_block), "let_dev_inst_blks");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_unfenced(); return -3;}
        d_blk_sz   = (long long *) gizmo_gpu_alloc_device((size_t) n_blocks * sizeof(long long), "let_dev_inst_bsz");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_unfenced(); return -3;}
        d_pay_off  = (long long *) gizmo_gpu_alloc_device((size_t) n_blocks * sizeof(long long), "let_dev_inst_poff");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_unfenced(); return -3;}
        d_pay_end  = (long long *) gizmo_gpu_alloc_device((size_t) n_blocks * sizeof(long long), "let_dev_inst_pend");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_unfenced(); return -3;}
        d_bad_peer = (int *)       gizmo_gpu_alloc_device((size_t) n_peers  * sizeof(int),       "let_dev_inst_bpeer");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_unfenced(); return -3;}
        d_bad_pair = (long long *) gizmo_gpu_alloc_device(2ULL * sizeof(long long),              "let_dev_inst_bpair");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_unfenced(); return -3;}
        if(stage_rid) {
            d_rid = (int *) gizmo_gpu_alloc_device(rid_total_nodes * sizeof(int), "let_dev_inst_rid");
            if(gizmo_controlled_stop_local_reason() != NULL) {free_dev_unfenced(); return -3;}
        }
        if(!d_peers || !d_blocks || !d_blk_sz || !d_pay_off || !d_pay_end ||
           !d_bad_peer || !d_bad_pair || (stage_rid && !d_rid)) {
            free_dev_unfenced();
            return -2;
        }

        using DevSpace = GIZMO_KOKKOS_DEVICE_SPACE;
        using Unm      = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
        Kokkos::deep_copy(ex,
                          Kokkos::View<struct let_install_dev_peer *, DevSpace, Unm>(d_peers, (size_t) n_peers),
                          Kokkos::View<const struct let_install_dev_peer *, Kokkos::HostSpace, Unm>(peers_host, (size_t) n_peers));
        Kokkos::deep_copy(ex,
                          Kokkos::View<struct let_install_dev_block *, DevSpace, Unm>(d_blocks, (size_t) n_blocks),
                          Kokkos::View<const struct let_install_dev_block *, Kokkos::HostSpace, Unm>(blocks_host, (size_t) n_blocks));
        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, DevSpace, Unm>(d_bad_peer, (size_t) n_peers), 0);
        Kokkos::deep_copy(ex,
                          Kokkos::View<long long *, DevSpace, Unm>(d_bad_pair, 2),
                          Kokkos::View<const long long *, Kokkos::HostSpace, Unm>(bad_pair_host, 2));

        const unsigned char *buf = d_recv_buf;
        const long long recv_bytes_ll = (long long) recv_bytes;

        /* Kernel 1a: validate kind bytes and sum payload bytes per block directly in d_recv_buf. */
        Kokkos::parallel_for("let_install_dev_blk_bytes",
                             Kokkos::TeamPolicy<>(ex, n_blocks, Kokkos::AUTO),
                             KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &team) {
            const int b = team.league_rank();
            const struct let_install_dev_block blk = d_blocks[b];
            const struct let_install_dev_peer  pr  = d_peers[blk.peer_idx];
            const unsigned char *kinds = buf + pr.stream_off;
            const int cnt = blk.j1 - blk.j0;
            long long blk_bytes = 0;
            Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team, cnt), [&](const int q, long long &acc) {
                const int k = (int) kinds[blk.j0 + q];
                const int sz = (k >= LET_WIRE_KIND_FULL && k < LET_WIRE_KIND_COUNT) ? kind_sizes.bytes[k] : 0;
                if(sz <= 0) {
                    Kokkos::atomic_max(&d_bad_peer[blk.peer_idx], 1);
                } else {
                    acc += (long long) sz;
                }
            }, blk_bytes);
            Kokkos::single(Kokkos::PerTeam(team), [&]() {
                d_blk_sz[b] = blk_bytes;
            });
        });

        /* Kernel 1b: per-peer prefix scan of block payload offsets, exact span fit, and zero-pad check. */
        Kokkos::parallel_for("let_install_dev_peer_plan",
                             Kokkos::TeamPolicy<>(ex, n_peers, Kokkos::AUTO),
                             KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &team) {
            const int a = team.league_rank();
            const struct let_install_dev_peer pr = d_peers[a];
            const int nb = pr.blk_end - pr.blk_begin;
            const long long pay_base = pr.stream_off + (long long) pr.rcount;
            Kokkos::parallel_scan(Kokkos::TeamThreadRange(team, nb), [&](const int bi, long long &acc, const bool is_final) {
                const int b = pr.blk_begin + bi;
                const long long sz = d_blk_sz[b];
                if(is_final) {
                    d_pay_off[b] = pay_base + acc;
                    d_pay_end[b] = pay_base + acc + sz;
                }
                acc += sz;
            });
            team.team_barrier();
            Kokkos::single(Kokkos::PerTeam(team), [&]() {
                int bad_p = d_bad_peer[a];
                if(!bad_p) {
                    const long long total_end = (nb > 0) ? d_pay_end[pr.blk_end - 1] : pay_base;
                    const long long used = total_end - pr.stream_off;
                    if(pr.stream_off < 0 || pr.span < 0 || pr.stream_off + pr.span > recv_bytes_ll ||
                       used < (long long) pr.rcount || used > pr.span ||
                       (pr.span - used) >= (long long) LET_WIRE_UNIT_BYTES) {
                        bad_p = 1;
                    } else {
                        for(long long q = used; q < pr.span; q++) {
                            if(buf[pr.stream_off + q] != 0) {
                                bad_p = 1;
                                break;
                            }
                        }
                    }
                }
                if(bad_p) {
                    Kokkos::atomic_min(&d_bad_pair[0], (long long) a);
                }
            });
        });

        /* Kernel 2: decode, relink, and install directly from d_recv_buf into AoS + sidecars + SoA mirror.
         * Skips completely if any peer stream failed planning in Kernel 1a/1b (zero partial writes). */
        struct NODE    *No = Nodes;
        struct extNODE *Ex = Extnodes;
        int     *f_tag  = ForeignLeafTag;
        int     *f_type = ForeignLeafType;
        MyFloat *f_zeta = ForeignLeafZeta;
        MyFloat *f_soft = ForeignLeafSoft;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
        MyIDType *f_id = ForeignLeafID;
        const int f_id_cap = foreign_id_cap;
#else
        (void) foreign_id_cap;
#endif
        int *f_rid = d_rid;
        const struct global_data_all_processes *host_all = gizmo_host_all_ptr();
        const int tree_base = host_all->TreeNodeIndexBase, max_nodes = MaxNodes, n_foreign = AllocatedForeignNodes;
        struct gpu_gravity_tree_soa_t mirror = *soa;
        Kokkos::parallel_for("let_install_dev_decode",
                             Kokkos::TeamPolicy<>(ex, n_blocks, Kokkos::AUTO),
                             KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &team) {
            if(d_bad_pair[0] < (long long) n_peers) {return;}
            const int b_idx = team.league_rank();
            const struct let_install_dev_block b = d_blocks[b_idx];
            const struct let_install_dev_peer pr = d_peers[b.peer_idx];
            const unsigned char *kinds   = buf + pr.stream_off;
            const unsigned char *payload = buf + d_pay_off[b_idx];
            const unsigned char *end     = buf + d_pay_end[b_idx];
            int failed = 0;
            Kokkos::parallel_scan(Kokkos::TeamThreadRange(team, b.j1 - b.j0), [&](const int q, long long &off, const bool is_final) {
                const int j = b.j0 + q;
                const int kind = (int) kinds[j];
                if(is_final) {
                    /* Decode straight from the wire bytes into the installed slot (host-validated in-bounds above);
                     * a failed record stops the run (caller treats any bad block as fatal), so no staging copy. */
                    const int abs_idx = b.slot_base + j;
                    let_install_rec_view rec = {0, 0, No[abs_idx], Ex[abs_idx]};
                    let_wire_reader rd = {payload + off, end, 0};
                    if(!let_wire_decode_in_place(kind, rd, rec, ti_build) ||
                       !let_wire_link_in_place(rec.node, b.lo, b.hi, b.exit_to, b.slot_base)) {
                        failed = 1;
                    } else {
                        const int foreign_slot = abs_idx - (tree_base + max_nodes);
                        if(f_tag && foreign_slot >= 0 && foreign_slot < n_foreign) {
                            f_tag[foreign_slot]  = rec.leaf_tag;
                            f_type[foreign_slot] = rec.leaf_type;
                            f_zeta[foreign_slot] = rec.leaf_ags_zeta;
                            f_soft[foreign_slot] = rec.leaf_force_softening;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                            if(f_id && foreign_slot < f_id_cap) {f_id[foreign_slot] = rec.leaf_id;}
#endif
                        }
                        if(f_rid) {f_rid[b.rid_off + (size_t) q] = rec.remote_id;}
                        mirror_put_imported_parts(&mirror, abs_idx, rec.node, rec.extnode, rec.leaf_tag, rec.leaf_type,
                                                  rec.leaf_ags_zeta, rec.leaf_force_softening, tree_base, max_nodes);
                    }
                }
                off += (kind >= 0 && kind < LET_WIRE_KIND_COUNT) ? (long long) kind_sizes.bytes[kind] : 0LL;
            });
            if(failed) {Kokkos::atomic_min(&d_bad_pair[1], (long long) b_idx);}
        });

        Kokkos::deep_copy(ex,
                          Kokkos::View<long long *, Kokkos::HostSpace, Unm>(bad_pair_host, 2),
                          Kokkos::View<const long long *, DevSpace, Unm>(d_bad_pair, 2));
        ex.fence();
        if(gizmo_gpu_check_last_error("let_install_dev_decode", n_blocks) != 0) {
            free_dev_unfenced();
            return -3;
        }

        if(bad_pair_host[0] < (long long) n_peers) {
            if(bad_peer_out) {*bad_peer_out = (int) bad_pair_host[0];}
            free_dev_unfenced();
            return -4;
        }
        if(bad_pair_host[1] < (long long) n_blocks) {
            free_dev_unfenced();
            return bad_pair_host[1];
        }

        if(stage_rid) {
            Kokkos::deep_copy(ex,
                              Kokkos::View<int *, Kokkos::HostSpace, Unm>(rid_stage_host.data(), rid_total_nodes),
                              Kokkos::View<const int *, DevSpace, Unm>(d_rid, rid_total_nodes));
            ex.fence();
            for(int b = 0; b < n_blocks; b++) {
                const int cnt = blocks_host[b].j1 - blocks_host[b].j0;
                const size_t r_base = blocks_host[b].rid_off;
                const int slot_start = blocks_host[b].slot_base + blocks_host[b].j0 - (tree_base + max_nodes);
                for(int q = 0; q < cnt; q++) {
                    const int foreign_slot = slot_start + q;
                    if(f_tag && foreign_slot >= 0 && foreign_slot < n_foreign && foreign_slot < foreign_remote_id_cap) {
                        foreign_remote_id_host[foreign_slot] = rid_stage_host[r_base + (size_t) q];
                    }
                }
            }
        }
    }
    catch(...)
    {
        try { ex.fence(g_let_install_recover_lbl); }
        catch(const std::exception &e) {
            char fmsg[256];
            snprintf(fmsg, sizeof(fmsg), "gpu_let_install_device_window: recovery fence failed: %s", e.what());
            gizmo_fatal_hard_exit_reviewed(7713, fmsg, __FILE__, __LINE__, __FUNCTION__);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(7713, "gpu_let_install_device_window: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        free_dev_unfenced();
        gizmo_request_controlled_stop(7713, "gpu_let_install_device_window: device copy/launch/fence failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -3;
    }
    free_dev_unfenced();
    return -1;
}
