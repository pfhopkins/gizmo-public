/* gpu_let_pack.cc
 *
 * GPU-native Locally Essential Tree (LET) cover classification.
 *
 * Compiled as a GPU_OBJS translation unit (hipcc / nvcc_wrapper / OpenMP host).
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <algorithm>
#include <exception>
#include <string>
#include <type_traits>
#include <vector>

#include <Kokkos_Core.hpp>
#include <Kokkos_Sort.hpp>

#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../core/gizmo_fatal.h"
#include "../system/gpu_particles_arena.h"
#include "../core/timestep_functions.h"
#include "forcetree.h"
#include "gravtree_opening.h"
#include "gravtree_moment_kernel.h"
#include "gpu_gravity_tree.h"
#include "gpu_peano_walk.h"
#include "gpu_topology_build.h"
#include "gpu_topology_finalize.h"
#include "let_data.h"
#include "let_wire_codec.h"
#include "gpu_let_pack.h"

namespace {

using LetExSpace   = Kokkos::DefaultExecutionSpace;
using LetDevSpace  = GIZMO_KOKKOS_DEVICE_SPACE;
using LetUnmanaged = Kokkos::MemoryTraits<Kokkos::Unmanaged>;

/* Pre-allocated fence labels so exception recovery never allocates std::string. */
static const std::string g_lbl_let_cover_fence("gpu_let_cover_fence");
static const std::string g_lbl_let_cover_recover("gpu_let_cover_recover");

static void let_dev_fence_recover(LetExSpace &ex, const std::string &lbl)
{
    try {
        ex.fence(lbl);
    } catch(const std::exception &e) {
        char msg[256];
        snprintf(msg, sizeof(msg), "gpu_let_pack: recovery fence failed: %s", e.what());
        gizmo_fatal_hard_exit_reviewed(90009011, msg, __FILE__, __LINE__, __FUNCTION__);
    } catch(...) {
        gizmo_fatal_hard_exit_reviewed(90009011, "gpu_let_pack: recovery fence failed",
                                       __FILE__, __LINE__, __FUNCTION__);
    }
}

/* ===================================================================== */
/* Wave 1: Cover classification reducers & key helpers                   */
/* ===================================================================== */

enum : uint64_t {
    LET_KEY_ORPHAN = UINT64_MAX - 1ULL,
    LET_KEY_NONE   = UINT64_MAX
};

KOKKOS_INLINE_FUNCTION uint64_t let_encode_octave_12b(int oct)
{
    if(oct <= -2000000000) {return 0ULL;}
    if(oct >=  2000000000) {return 2047ULL;}
    const int shifted = oct + 1023;
    if(shifted < 1) {return 1ULL;}
    if(shifted > 2046) {return 2046ULL;}
    return (uint64_t) shifted;
}

KOKKOS_INLINE_FUNCTION uint64_t let_pack_cluster_key(int tl, int oct, int doct)
{
    return ((uint64_t)(uint32_t) tl << 24)
         | (let_encode_octave_12b(oct) << 12)
         |  let_encode_octave_12b(doct);
}

struct LetBboxAccum {
    double bmin[3];
    double bmax[3];
    int    found_any;
    int    _pad;
};
static_assert(sizeof(LetBboxAccum) % 8 == 0, "LetBboxAccum must be a multiple of 8 bytes");

struct LetBboxReducer {
    using reducer          = LetBboxReducer;
    using value_type       = LetBboxAccum;
    using result_view_type = Kokkos::View<value_type, Kokkos::AnonymousSpace, LetUnmanaged>;
    value_type &value;

    KOKKOS_INLINE_FUNCTION explicit LetBboxReducer(value_type &v) : value(v) {}
    KOKKOS_INLINE_FUNCTION void init(value_type &v) const
    {
        v.bmin[0] = v.bmin[1] = v.bmin[2] =  DBL_MAX;
        v.bmax[0] = v.bmax[1] = v.bmax[2] = -DBL_MAX;
        v.found_any = 0;
        v._pad = 0;
    }
    KOKKOS_INLINE_FUNCTION void join(value_type &dst, const value_type &src) const
    {
        if(!src.found_any) {return;}
        for(int d = 0; d < 3; d++) {
            if(src.bmin[d] < dst.bmin[d]) {dst.bmin[d] = src.bmin[d];}
            if(src.bmax[d] > dst.bmax[d]) {dst.bmax[d] = src.bmax[d];}
        }
        dst.found_any = 1;
    }
    KOKKOS_INLINE_FUNCTION value_type &reference() const {return value;}
    KOKKOS_INLINE_FUNCTION result_view_type view() const {return result_view_type(&value);}
    KOKKOS_INLINE_FUNCTION bool references_scalar() const {return true;}
};

struct LetRankScalarAccum {
    double    min_oa;
    double    min_soft;
    double    max_soft_t[6];
    long long n_unbucketable;
    int       first_unbucketable;
    int       has_sink;
    int       n_owned_targets;
    int       n_orphans;
};
static_assert(sizeof(LetRankScalarAccum) % 8 == 0, "LetRankScalarAccum must be a multiple of 8 bytes");

struct LetRankScalarReducer {
    using reducer          = LetRankScalarReducer;
    using value_type       = LetRankScalarAccum;
    using result_view_type = Kokkos::View<value_type, Kokkos::AnonymousSpace, LetUnmanaged>;
    value_type &value;

    KOKKOS_INLINE_FUNCTION explicit LetRankScalarReducer(value_type &v) : value(v) {}
    KOKKOS_INLINE_FUNCTION void init(value_type &v) const
    {
        v.min_oa   = DBL_MAX;
        v.min_soft = DBL_MAX;
        for(int t = 0; t < 6; t++) {v.max_soft_t[t] = 0.0;}
        v.n_unbucketable     = 0;
        v.first_unbucketable = INT_MAX;
        v.has_sink           = 0;
        v.n_owned_targets    = 0;
        v.n_orphans          = 0;
    }
    KOKKOS_INLINE_FUNCTION void join(value_type &dst, const value_type &src) const
    {
        if(src.min_oa < dst.min_oa) {dst.min_oa = src.min_oa;}
        if(src.min_soft < dst.min_soft) {dst.min_soft = src.min_soft;}
        for(int t = 0; t < 6; t++) {
            if(src.max_soft_t[t] > dst.max_soft_t[t]) {dst.max_soft_t[t] = src.max_soft_t[t];}
        }
        dst.n_unbucketable += src.n_unbucketable;
        if(src.first_unbucketable < dst.first_unbucketable) {dst.first_unbucketable = src.first_unbucketable;}
        if(src.has_sink) {dst.has_sink = 1;}
        dst.n_owned_targets += src.n_owned_targets;
        dst.n_orphans       += src.n_orphans;
    }
    KOKKOS_INLINE_FUNCTION value_type &reference() const {return value;}
    KOKKOS_INLINE_FUNCTION result_view_type view() const {return result_view_type(&value);}
    KOKKOS_INLINE_FUNCTION bool references_scalar() const {return true;}
};

struct LetClusterAccum {
    double bmin[3];
    double bmax[3];
    double min_oa;
    double min_soft;
    double max_soft;
    double max_disp;
    int    has_sink;
    int    _pad;
};
static_assert(sizeof(LetClusterAccum) % 8 == 0, "LetClusterAccum must be a multiple of 8 bytes");

struct LetClusterReducer {
    using reducer          = LetClusterReducer;
    using value_type       = LetClusterAccum;
    using result_view_type = Kokkos::View<value_type, Kokkos::AnonymousSpace, LetUnmanaged>;
    value_type &value;

    KOKKOS_INLINE_FUNCTION explicit LetClusterReducer(value_type &v) : value(v) {}
    KOKKOS_INLINE_FUNCTION void init(value_type &v) const
    {
        v.bmin[0] = v.bmin[1] = v.bmin[2] =  DBL_MAX;
        v.bmax[0] = v.bmax[1] = v.bmax[2] = -DBL_MAX;
        v.min_oa   = DBL_MAX;
        v.min_soft = DBL_MAX;
        v.max_soft = 0.0;
        v.max_disp = 0.0;
        v.has_sink = 0;
        v._pad     = 0;
    }
    KOKKOS_INLINE_FUNCTION void join(value_type &dst, const value_type &src) const
    {
        for(int d = 0; d < 3; d++) {
            if(src.bmin[d] < dst.bmin[d]) {dst.bmin[d] = src.bmin[d];}
            if(src.bmax[d] > dst.bmax[d]) {dst.bmax[d] = src.bmax[d];}
        }
        if(src.min_oa   < dst.min_oa)   {dst.min_oa   = src.min_oa;}
        if(src.min_soft < dst.min_soft) {dst.min_soft = src.min_soft;}
        if(src.max_soft > dst.max_soft) {dst.max_soft = src.max_soft;}
        if(src.max_disp > dst.max_disp) {dst.max_disp = src.max_disp;}
        if(src.has_sink) {dst.has_sink = 1;}
    }
    KOKKOS_INLINE_FUNCTION value_type &reference() const {return value;}
    KOKKOS_INLINE_FUNCTION result_view_type view() const {return result_view_type(&value);}
    KOKKOS_INLINE_FUNCTION bool references_scalar() const {return true;}
};

KOKKOS_INLINE_FUNCTION struct LETClusterWire let_cluster_pack_wire_dev(const LetClusterAccum &c)
{
    struct LETClusterWire w;
    const double d = let_canon_zero(c.max_disp);
    for(int dim = 0; dim < 3; dim++) {
        w.bmin[dim] = let_canon_zero(let_canon_zero(c.bmin[dim]) - d);
        w.bmax[dim] = let_canon_zero(let_canon_zero(c.bmax[dim]) + d);
    }
    w.min_OldAcc = (c.min_oa   == DBL_MAX) ? 0.0 : let_canon_zero(c.min_oa);
    w.min_soft   = (c.min_soft == DBL_MAX) ? 0.0 : let_canon_zero(c.min_soft);
    double ms = c.max_soft;
    if(!(ms > 0.0)) {ms = 0.0;}
    uint64_t bits = 0;
    memcpy(&bits, &ms, sizeof(bits));
    bits &= ~(1ULL << 63);
    if(c.has_sink) {bits |= (1ULL << 63);}
    w.max_soft_and_sink = bits;
    return w;
}

KOKKOS_INLINE_FUNCTION double let_particle_disp_dev(int i, const struct particle_data *Pp,
                                                    const struct gas_cell_data *Cp,
                                                    double lifetime_drift)
{
    double d = 0.5 * TREE_NODE_WIDENING_DELTA(particle_motion_speed_bound(i, Pp, Cp), lifetime_drift);
    if(!let_isfinite_ieee754(d)) {d = DBL_MAX;}
    return let_canon_zero(d);
}

static constexpr double LET_GPU_HBM_FRACTION = 0.5;

} /* anonymous namespace */

extern "C" int gpu_let_compute_local_payload(struct LETPerRankPayload *out,
                                             struct LETClusterWire **clusters_out,
                                             int *clusters_n_out,
                                             struct GpuLetOrphanRaw **orphans_out,
                                             int *orphans_n_out,
                                             long long *unbucketable_out,
                                             long long *unbucketable_first_id_out)
{
    if(clusters_out) {*clusters_out = NULL;}
    if(clusters_n_out) {*clusters_n_out = 0;}
    if(orphans_out) {*orphans_out = NULL;}
    if(orphans_n_out) {*orphans_n_out = 0;}
    if(unbucketable_out) {*unbucketable_out = 0;}
    if(unbucketable_first_id_out) {*unbucketable_first_id_out = -1;}

    /* Run on GPU device backends only; host OpenMP builds use host let_compute_local_payload(). */
    if(gizmo_gpu_default_space_is_host()) {return 0;}
    if(!out) {return 0;}

    const int n   = NumPart;
    const int ntl = NTopleaves;
    if(n <= 0 || ntl <= 0) {return 0;}
#ifndef LET_GPU_VERIFY_BITWISE
    /* Tiny-N guard: avoid GPU launch + radix-sort overhead on very small ranks (under
     * LET_GPU_VERIFY_BITWISE we always run GPU so small test problems are verified too). */
    if(n < 4096) {return 0;}
#endif

    /* Require a full-tree (mp == NULL, !g_slot_map_active) GPU topology build matching NumPart. */
    if(gpu_topology_build_slot_map_active() || gpu_topology_build_particle_topleaf_full_npart() != n) {return 0;}
    const int *part_tl = gpu_topology_build_particle_topleaf();
    if(!part_tl) {return 0;}

    /* Father[] must be device-accessible SharedSpace (excludes host mymalloc Subfind Father[]). */
    if(!Father || !gpu_father_is_shared_ptr(Father) || n > All.TreeParticleSlots) {return 0;}

    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->center || !soa->len || !soa->father ||
       Numnodestree <= 0 || gpu_gravity_tree_capacity() < Numnodestree) {return 0;}

    if(gpu_peano_walk_acquire() != 0) {return 0;}
    const int *dni   = gpu_peano_walk_domain_node_index();
    const int *dtask = gpu_peano_walk_domain_task();
    if(!dni || !dtask) {return 0;}

    /* Preflight HBM room for local payload scratch + sort workspace before launching. */
    const size_t est_cover_hbm = (size_t) n * (sizeof(uint64_t) + sizeof(int))
                               + (size_t) n * (sizeof(uint64_t) + sizeof(int)) * 3ULL;
    if(!gizmo_device_has_room(est_cover_hbm, LET_GPU_HBM_FRACTION)) {return 0;}

    gpu_particles_arena_set_site("gpu_let_compute_local_payload");
    gpu_particles_arena_acquire(n, P, CellP);
    struct particle_data *Pp = gpu_particles_arena_P();
    struct gas_cell_data *Cp = gpu_particles_arena_CellP();
    if(!Pp) {return 0;}

    const int me         = ThisTask;
    const int tree_base  = All.TreeNodeIndexBase;
    const int max_nodes  = MaxNodes;
    const int n_nodes    = Numnodestree;
    const double lifetime_drift = tree_lifetime_drift();

    const Vec3<MyFloat> *soa_center = soa->center;
    const MyFloat       *soa_len    = soa->len;
    const int           *soa_father = soa->father;
    const int           *Fa         = Father;

    uint64_t *d_part_key = NULL;
    int      *d_part_tl  = NULL;
    uint64_t *d_keys     = NULL;
    int      *d_pidx     = NULL;
    int      *d_seg_id   = NULL;
    int      *d_seg_start= NULL;
    int      *d_cnt      = NULL;
    struct LETClusterWire  *d_clusters = NULL;
    struct GpuLetOrphanRaw *d_orphans  = NULL;

    struct LETClusterWire  *h_clusters = NULL;
    struct GpuLetOrphanRaw *h_orphans  = NULL;

    auto free_dev_all = [&]() {
        auto rel = [](auto *&p) {
            if(p) { auto *q = p; p = NULL; gizmo_gpu_free_device_unfenced(q); }
        };
        rel(d_orphans);
        rel(d_clusters);
        rel(d_seg_start);
        rel(d_seg_id);
        rel(d_pidx);
        rel(d_keys);
        rel(d_cnt);
        rel(d_part_tl);
        rel(d_part_key);
    };

    LetExSpace ex;
    int rc = 0;

    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();

        /* 1. Owned topleaf union AABB reduction. */
        LetBboxAccum bbox_res;
        Kokkos::parallel_reduce("gpu_let_cover_bbox",
                                Kokkos::RangePolicy<LetExSpace>(ex, 0, ntl),
                                KOKKOS_LAMBDA(const int t, LetBboxAccum &acc) {
            if(dtask[t] != me) {return;}
            const int no = dni[t];
            if(no < tree_base || no >= tree_base + max_nodes) {return;}
            const int k = no - tree_base;
            if(k < 0 || k >= n_nodes) {return;}
            const double cx   = (double) soa_center[k][0];
            const double cy   = (double) soa_center[k][1];
            const double cz   = (double) soa_center[k][2];
            const double half = 0.5 * (double) soa_len[k];
            if(cx - half < acc.bmin[0]) {acc.bmin[0] = cx - half;}
            if(cy - half < acc.bmin[1]) {acc.bmin[1] = cy - half;}
            if(cz - half < acc.bmin[2]) {acc.bmin[2] = cz - half;}
            if(cx + half > acc.bmax[0]) {acc.bmax[0] = cx + half;}
            if(cy + half > acc.bmax[1]) {acc.bmax[1] = cy + half;}
            if(cz + half > acc.bmax[2]) {acc.bmax[2] = cz + half;}
            acc.found_any = 1;
        }, LetBboxReducer(bbox_res));

        d_part_key = (uint64_t *) gizmo_gpu_alloc_device((size_t) n * sizeof(uint64_t), "let_cover_part_key");
        if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_cover_fence); free_dev_all(); return 0;}
        d_part_tl  = (int *) gizmo_gpu_alloc_device((size_t) n * sizeof(int), "let_cover_part_tl");
        if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_cover_fence); free_dev_all(); return 0;}
        d_cnt      = (int *) gizmo_gpu_alloc_device(sizeof(int), "let_cover_cnt");
        if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_cover_fence); free_dev_all(); return 0;}
        if(!d_part_key || !d_part_tl || !d_cnt) {
            ex.fence(g_lbl_let_cover_fence);
            free_dev_all();
            return 0;
        }

        /* 2. Fused particle classification + whole-rank scalar reduction. */
        LetRankScalarAccum rsc;
        Kokkos::parallel_reduce("gpu_let_cover_classify",
                                Kokkos::RangePolicy<LetExSpace>(ex, 0, n),
                                KOKKOS_LAMBDA(const int i, LetRankScalarAccum &acc) {
            if(Pp[i].Mass <= 0) {
                d_part_key[i] = LET_KEY_NONE;
                d_part_tl[i]  = -1;
                return;
            }
            const int ptype = (int) Pp[i].Type;
            if(ptype < 0 || ptype > 5) {
                d_part_key[i] = LET_KEY_NONE;
                d_part_tl[i]  = -1;
                return;
            }
            const int fa0 = Fa[i];
            if(fa0 < 0) {
                d_part_key[i] = LET_KEY_NONE;
                d_part_tl[i]  = -1;
                return;
            }
            int tl = -1;
            const int pre_tl = part_tl[i];
            if(pre_tl >= 0 && pre_tl < ntl) {
                const int target_node = dni[pre_tl];
                if(target_node >= tree_base && target_node < tree_base + max_nodes) {
                    int no = fa0;
                    int guard = 0;
                    while(no >= tree_base && no < tree_base + n_nodes && guard++ < 1024) {
                        if(no == target_node) {tl = pre_tl; break;}
                        no = soa_father[no - tree_base];
                    }
                }
            }
            if(tl < 0) {
                d_part_key[i] = LET_KEY_NONE;
                d_part_tl[i]  = -2;
                acc.n_unbucketable++;
                if(i < acc.first_unbucketable) {acc.first_unbucketable = i;}
                return;
            }

            const double oa   = let_canon_zero((double) Pp[i].OldAcc);
            const double soft = let_canon_zero((double) ForceSoftening_KernelRadius_P(i, Pp));
            const double disp = let_particle_disp_dev(i, Pp, Cp, lifetime_drift);

            if(oa   < acc.min_oa)             {acc.min_oa             = oa;}
            if(soft > acc.max_soft_t[ptype])  {acc.max_soft_t[ptype]  = soft;}
            if(soft < acc.min_soft)           {acc.min_soft           = soft;}
            if(ptype == 5)                    {acc.has_sink           = 1;}

            d_part_tl[i] = tl;
            if(dtask[tl] == me) {
                acc.n_owned_targets++;
                d_part_key[i] = let_pack_cluster_key(tl, let_octave_ieee754(soft), let_octave_ieee754(disp));
            } else {
                acc.n_orphans++;
                d_part_key[i] = LET_KEY_ORPHAN;
            }
        }, LetRankScalarReducer(rsc));
        ex.fence(g_lbl_let_cover_fence);
        if(gizmo_gpu_check_last_error("gpu_let_cover_classify", n) != 0) {
            free_dev_all();
            return 0;
        }

        /* 3. Compact rare drift orphans (if any) and copy D2H in ascending particle_idx order. */
        const int n_orphans = rsc.n_orphans;
        if(n_orphans > 0) {
            d_orphans = (struct GpuLetOrphanRaw *) gizmo_gpu_alloc_device(
                (size_t) n_orphans * sizeof(struct GpuLetOrphanRaw), "let_cover_orphans");
            if(!d_orphans || gizmo_controlled_stop_local_reason() != NULL) {
                free_dev_all();
                return 0;
            }
            Kokkos::deep_copy(ex, Kokkos::View<int *, LetDevSpace, LetUnmanaged>(d_cnt, 1), 0);
            Kokkos::parallel_for("gpu_let_cover_compact_orphans",
                                 Kokkos::RangePolicy<LetExSpace>(ex, 0, n),
                                 KOKKOS_LAMBDA(const int i) {
                if(d_part_key[i] != LET_KEY_ORPHAN) {return;}
                const int slot = Kokkos::atomic_fetch_add(d_cnt, 1);
                if(slot >= 0 && slot < n_orphans) {
                    struct GpuLetOrphanRaw r;
                    r.particle_idx = i;
                    r.topleaf      = d_part_tl[i];
                    r.type         = (int) Pp[i].Type;
                    r._pad         = 0;
                    r.oa           = let_canon_zero((double) Pp[i].OldAcc);
                    r.soft         = let_canon_zero((double) ForceSoftening_KernelRadius_P(i, Pp));
                    r.disp         = let_particle_disp_dev(i, Pp, Cp, lifetime_drift);
                    d_orphans[slot] = r;
                }
            });
            h_orphans = (struct GpuLetOrphanRaw *) malloc((size_t) n_orphans * sizeof(struct GpuLetOrphanRaw));
            if(!h_orphans) {
                ex.fence(g_lbl_let_cover_fence);
                free_dev_all();
                return -1;
            }
            Kokkos::deep_copy(ex,
                              Kokkos::View<struct GpuLetOrphanRaw *, Kokkos::HostSpace, LetUnmanaged>(h_orphans, (size_t) n_orphans),
                              Kokkos::View<const struct GpuLetOrphanRaw *, LetDevSpace, LetUnmanaged>(d_orphans, (size_t) n_orphans));
            ex.fence(g_lbl_let_cover_fence);
            if(gizmo_gpu_check_last_error("gpu_let_cover_compact_orphans", n) != 0) {
                free(h_orphans); h_orphans = NULL;
                free_dev_all();
                return 0;
            }
            gizmo_gpu_free_device_unfenced(d_orphans);
            d_orphans = NULL;
            std::sort(h_orphans, h_orphans + n_orphans,
                      [](const struct GpuLetOrphanRaw &a, const struct GpuLetOrphanRaw &b) {
                          return a.particle_idx < b.particle_idx;
                      });
        }

        /* 4. Compact owned targets -> 64-bit radix sort -> segmented run fold into LETClusterWire. */
        const int n_owned = rsc.n_owned_targets;
        int n_clusters = 0;
        if(n_owned > 0) {
            d_keys = (uint64_t *) gizmo_gpu_alloc_device((size_t) n_owned * sizeof(uint64_t), "let_cover_keys");
            if(gizmo_controlled_stop_local_reason() != NULL) {free(h_orphans); free_dev_all(); return 0;}
            d_pidx = (int *) gizmo_gpu_alloc_device((size_t) n_owned * sizeof(int), "let_cover_pidx");
            if(gizmo_controlled_stop_local_reason() != NULL) {free(h_orphans); free_dev_all(); return 0;}
            if(!d_keys || !d_pidx) {
                free(h_orphans);
                free_dev_all();
                return 0;
            }
            Kokkos::deep_copy(ex, Kokkos::View<int *, LetDevSpace, LetUnmanaged>(d_cnt, 1), 0);
            Kokkos::parallel_for("gpu_let_cover_compact_owned",
                                 Kokkos::RangePolicy<LetExSpace>(ex, 0, n),
                                 KOKKOS_LAMBDA(const int i) {
                const uint64_t k = d_part_key[i];
                if(k >= LET_KEY_ORPHAN) {return;}
                const int slot = Kokkos::atomic_fetch_add(d_cnt, 1);
                if(slot >= 0 && slot < n_owned) {
                    d_keys[slot] = k;
                    d_pidx[slot] = i;
                }
            });
            ex.fence(g_lbl_let_cover_fence);
            if(gizmo_gpu_check_last_error("gpu_let_cover_compact_owned", n) != 0) {
                free(h_orphans);
                free_dev_all();
                return 0;
            }

            gizmo_gpu_free_device_unfenced(d_part_key); d_part_key = NULL;
            gizmo_gpu_free_device_unfenced(d_part_tl);  d_part_tl  = NULL;
            gizmo_gpu_free_device_unfenced(d_cnt);      d_cnt      = NULL;

            Kokkos::View<uint64_t *, LetDevSpace, LetUnmanaged> keys_v(d_keys, (size_t) n_owned);
            Kokkos::View<int *,      LetDevSpace, LetUnmanaged> pidx_v(d_pidx, (size_t) n_owned);
            Kokkos::Experimental::sort_by_key(ex, keys_v, pidx_v);

            d_seg_id = (int *) gizmo_gpu_alloc_device((size_t) n_owned * sizeof(int), "let_cover_seg_id");
            if(!d_seg_id || gizmo_controlled_stop_local_reason() != NULL) {
                ex.fence(g_lbl_let_cover_fence);
                free(h_orphans);
                free_dev_all();
                return 0;
            }

            Kokkos::parallel_scan("gpu_let_cover_seg_scan",
                                  Kokkos::RangePolicy<LetExSpace>(ex, 0, n_owned),
                                  KOKKOS_LAMBDA(const int j, int &running, const bool is_final) {
                const int is_head = (j == 0 || d_keys[j] != d_keys[j - 1]) ? 1 : 0;
                running += is_head;
                if(is_final) {
                    d_seg_id[j] = running - 1;
                }
            }, n_clusters);
            ex.fence(g_lbl_let_cover_fence);
            const int scan_err = gizmo_gpu_check_last_error("gpu_let_cover_seg_scan", n_owned);
            if(scan_err != 0 || n_clusters <= 0) {
                free(h_orphans);
                free_dev_all();
                return 0;
            }

            d_seg_start = (int *) gizmo_gpu_alloc_device((size_t)(n_clusters + 1) * sizeof(int), "let_cover_seg_start");
            if(gizmo_controlled_stop_local_reason() != NULL) {free(h_orphans); free_dev_all(); return 0;}
            d_clusters  = (struct LETClusterWire *) gizmo_gpu_alloc_device(
                (size_t) n_clusters * sizeof(struct LETClusterWire), "let_cover_clusters");
            if(gizmo_controlled_stop_local_reason() != NULL) {free(h_orphans); free_dev_all(); return 0;}
            if(!d_seg_start || !d_clusters) {
                free(h_orphans);
                free_dev_all();
                return 0;
            }

            Kokkos::parallel_for("gpu_let_cover_seg_starts",
                                 Kokkos::RangePolicy<LetExSpace>(ex, 0, n_owned),
                                 KOKKOS_LAMBDA(const int j) {
                if(j == 0 || d_keys[j] != d_keys[j - 1]) {
                    d_seg_start[d_seg_id[j]] = j;
                }
                if(j == n_owned - 1) {
                    d_seg_start[n_clusters] = n_owned;
                }
            });

            Kokkos::parallel_for("gpu_let_cover_fold",
                                 Kokkos::TeamPolicy<LetExSpace>(ex, n_clusters, Kokkos::AUTO),
                                 KOKKOS_LAMBDA(const Kokkos::TeamPolicy<LetExSpace>::member_type &team) {
                const int c  = team.league_rank();
                const int j0 = d_seg_start[c];
                const int j1 = d_seg_start[c + 1];
                LetClusterAccum cl;
                Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team, j0, (j1 > j0) ? j1 : j0),
                                        [&](const int j, LetClusterAccum &a) {
                    const int i     = d_pidx[j];
                    const int ptype = (int) Pp[i].Type;
                    const double x  = let_canon_zero((double) Pp[i].Pos[0]);
                    const double y  = let_canon_zero((double) Pp[i].Pos[1]);
                    const double z  = let_canon_zero((double) Pp[i].Pos[2]);
                    const double oa   = let_canon_zero((double) Pp[i].OldAcc);
                    const double soft = let_canon_zero((double) ForceSoftening_KernelRadius_P(i, Pp));
                    const double disp = let_particle_disp_dev(i, Pp, Cp, lifetime_drift);
                    if(x < a.bmin[0]) {a.bmin[0] = x;}
                    if(y < a.bmin[1]) {a.bmin[1] = y;}
                    if(z < a.bmin[2]) {a.bmin[2] = z;}
                    if(x > a.bmax[0]) {a.bmax[0] = x;}
                    if(y > a.bmax[1]) {a.bmax[1] = y;}
                    if(z > a.bmax[2]) {a.bmax[2] = z;}
                    if(oa   < a.min_oa)   {a.min_oa   = oa;}
                    if(soft < a.min_soft) {a.min_soft = soft;}
                    if(soft > a.max_soft) {a.max_soft = soft;}
                    if(disp > a.max_disp) {a.max_disp = disp;}
                    if(ptype == 5)        {a.has_sink = 1;}
                }, LetClusterReducer(cl));
                Kokkos::single(Kokkos::PerTeam(team), [&]() {
                    d_clusters[c] = let_cluster_pack_wire_dev(cl);
                });
            });

            h_clusters = (struct LETClusterWire *) malloc((size_t) n_clusters * sizeof(struct LETClusterWire));
            if(!h_clusters) {
                ex.fence(g_lbl_let_cover_fence);
                free(h_orphans); h_orphans = NULL;
                free_dev_all();
                return -1;
            }
            Kokkos::deep_copy(ex,
                              Kokkos::View<struct LETClusterWire *, Kokkos::HostSpace, LetUnmanaged>(h_clusters, (size_t) n_clusters),
                              Kokkos::View<const struct LETClusterWire *, LetDevSpace, LetUnmanaged>(d_clusters, (size_t) n_clusters));
            ex.fence(g_lbl_let_cover_fence);
            if(gizmo_gpu_check_last_error("gpu_let_cover_fold", n_clusters) != 0) {
                free(h_clusters); h_clusters = NULL;
                free(h_orphans);  h_orphans  = NULL;
                free_dev_all();
                return 0;
            }
        }

        free_dev_all();

        memset(out, 0, sizeof(*out));
        if(bbox_res.found_any) {
            for(int d = 0; d < 3; d++) {
                out->bbox_min[d] = let_canon_zero(bbox_res.bmin[d]);
                out->bbox_max[d] = let_canon_zero(bbox_res.bmax[d]);
            }
        }
        out->has_cover  = bbox_res.found_any;
        out->min_OldAcc = (rsc.min_oa   == DBL_MAX) ? 0.0 : let_canon_zero(rsc.min_oa);
        out->min_soft   = (rsc.min_soft == DBL_MAX) ? 0.0 : let_canon_zero(rsc.min_soft);
        for(int t = 0; t < 6; t++) {out->max_soft_by_type[t] = let_canon_zero(rsc.max_soft_t[t]);}
        out->has_sink   = rsc.has_sink;
        out->n_clusters = n_clusters;
        out->n_orphans  = 0;

        if(clusters_out) {*clusters_out = h_clusters;} else {free(h_clusters);}
        if(clusters_n_out) {*clusters_n_out = n_clusters;}
        if(orphans_out) {*orphans_out = h_orphans;} else {free(h_orphans);}
        if(orphans_n_out) {*orphans_n_out = n_orphans;}
        if(unbucketable_out) {*unbucketable_out = rsc.n_unbucketable;}
        if(unbucketable_first_id_out) {
            *unbucketable_first_id_out = (rsc.n_unbucketable > 0 && rsc.first_unbucketable < n)
                ? (long long) P[rsc.first_unbucketable].ID : -1LL;
        }
        rc = 1;
    } catch(...) {
        let_dev_fence_recover(ex, g_lbl_let_cover_recover);
        free(h_clusters); h_clusters = NULL;
        free(h_orphans);  h_orphans  = NULL;
        free_dev_all();
        rc = 0;
    }
    return rc;
}
