/* gpu_let_pack.cc
 *
 * GPU-native Locally Essential Tree (LET) cover classification (Wave 1) and
 * 2-pass deterministic pack / closed-form relabel / direct wire encode (Wave 2).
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
static const std::string g_lbl_let_pack_fence("gpu_let_pack_fence");
static const std::string g_lbl_let_pack_recover("gpu_let_pack_recover");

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

/* ===================================================================== */
/* Wave 2 / Wave 4: Device-side leaf synthesis, zero-scratch direct wire */
/*         writers, LDS walk/BVH stacks, recursive heavy-subtree split   */
/* ===================================================================== */

#if defined(__HIPCC__) || defined(__CUDACC__)
#define LET_GPU_NOINLINE __noinline__
#else
#define LET_GPU_NOINLINE
#endif

static constexpr int let_gpu_walk_team_size_fn()
{
#if defined(KOKKOS_ENABLE_HIP)
    if constexpr (std::is_same<LetExSpace, Kokkos::HIP>::value) {return 64;}
#endif
#if defined(KOKKOS_ENABLE_CUDA)
    if constexpr (std::is_same<LetExSpace, Kokkos::Cuda>::value) {return 32;}
#endif
    return 1;
}
static constexpr int LET_GPU_WALK_TEAM_SIZE = let_gpu_walk_team_size_fn();

enum : int {
    LET_GPU_HEAVY_SPLIT_NPART    = 256,
    LET_GPU_MAX_SPLIT_ROUNDS     = 3,
    LET_GPU_MAX_SPLIT_TASKS      = 1048576,
    LET_GPU_PACK_STACK_DEPTH     = 24,
    LET_GPU_BVH_STACK_DEPTH      = 64,
    LET_GPU_MAX_RANK_COVER_NODES = 65535 /* per-rank cover fits in uint16_t LDS BVH stack */
};
static_assert(LET_GPU_BVH_STACK_DEPTH % 2 == 0, "LET_GPU_BVH_STACK_DEPTH must be even for u32 LDS packing");

static constexpr size_t LET_GPU_BATCH_TOTAL_CAP = 64ULL * 1024ULL * 1024ULL;
static constexpr double LET_GPU_HBM_FRACTION    = 0.5;

/* Compact 32-bit frame metadata stored in LDS:
 *   bits  0..23: opener + 1 (0 => opener == -1)
 *   bits 24..27: next_slot  (0..8)
 *   bits 28..31: end_slot   (0..8) */
KOKKOS_INLINE_FUNCTION uint32_t let_pack_frame_meta(int opener, int next_slot, int end_slot)
{
    return ((uint32_t)(opener + 1) & 0xFFFFFFu)
         | (((uint32_t) next_slot & 0xFu) << 24)
         | (((uint32_t) end_slot  & 0xFu) << 28);
}
KOKKOS_INLINE_FUNCTION int let_frame_meta_opener(uint32_t m) {return (int)(m & 0xFFFFFFu) - 1;}
KOKKOS_INLINE_FUNCTION int let_frame_meta_next(uint32_t m)   {return (int)((m >> 24) & 0xFu);}
KOKKOS_INLINE_FUNCTION int let_frame_meta_end(uint32_t m)    {return (int)((m >> 28) & 0xFu);}
KOKKOS_INLINE_FUNCTION uint32_t let_frame_meta_set_next(uint32_t m, int next_slot)
{
    return (m & 0xF0FFFFFFu) | (((uint32_t) next_slot & 0xFu) << 24);
}

/* Find the first occupied sun slot (0..7) of a node, or -1 if none. */
KOKKOS_INLINE_FUNCTION int let_node_first_sun(const int *suns)
{
    for(int s = 0; s < 8; s++) {if(suns[s] >= 0) {return suns[s];}}
    return -1;
}

/* Expected threaded successor boundary after sun slot (slot_after - 1): the next
 * occupied sun in [slot_after, 8), or the parent node's own sibling if last. */
KOKKOS_INLINE_FUNCTION int let_sun_expected_boundary(const int *suns, int slot_after, int parent_sib)
{
    for(int s = slot_after; s < 8; s++) {if(suns[s] >= 0) {return suns[s];}}
    return parent_sib;
}

KOKKOS_INLINE_FUNCTION void let_gpu_wire_moment_ref(struct LETNodeWire *w, moment_node_ref<MyFloat> *ref_out)
{
    moment_node_ref<MyFloat> &ref = *ref_out;
    ref = moment_node_ref<MyFloat>();
    ref.mass     = &w->node.u.d.mass;
    ref.s        = &w->node.u.d.s;
    ref.vs       = &w->extnode.vs;
    ref.Npart    = &w->node.N_part;
    ref.hmax     = &w->extnode.hmax;
    ref.vmax     = &w->extnode.vmax;
    ref.divVmax  = &w->extnode.divVmax;
    ref.maxsoft  = &w->node.maxsoft;
    ref.bitflags = NULL;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    ref.gasmass  = &w->node.gasmass;
#endif
#ifdef RT_USE_GRAVTREE
    ref.stellar_lum = &w->node.stellar_lum[0];
#ifdef CHIMES_STELLAR_FLUXES
    ref.chimes_G0  = &w->node.chimes_stellar_lum_G0[0];
    ref.chimes_ion = &w->node.chimes_stellar_lum_ion[0];
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    ref.rt_s  = &w->node.rt_source_lum_s;
    ref.rt_vs = &w->extnode.rt_source_lum_vs;
#endif
#ifdef SINK_PHOTONMOMENTUM
    ref.sink_lum      = &w->node.sink_lum;
    ref.sink_lum_grad = &w->node.sink_lum_grad;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    ref.cr_inject = &w->node.cr_injection;
#endif
#ifdef SINK_CALC_DISTANCES
    ref.sink_mass = &w->node.sink_mass;
    ref.sink_pos  = &w->node.sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
    ref.N_SINK   = &w->node.N_SINK;
    ref.sink_vel = &w->node.sink_vel;
#endif
#if defined(SPECIAL_POINT_MOTION)
    ref.sink_acc = &w->node.sink_acc;
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    ref.max_fbvel = &w->node.MaxFeedbackVel;
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    ref.tidal = &w->node.tidal_tensorps_prevstep.data[0];
#endif
#ifdef DM_SCALARFIELD_SCREENING
    ref.mass_dm = &w->node.mass_dm;
    ref.s_dm    = &w->node.s_dm;
    ref.vs_dm   = &w->extnode.vs_dm;
#endif
}

KOKKOS_INLINE_FUNCTION void let_gpu_fill_particle_src(
    int p_idx,
    struct particle_data *Pp,
    const struct gas_cell_data *Cp,
    const struct gpu_moment_refresh_precomputed_view_t &pre,
    moment_particle_src<MyFloat> *src_out)
{
    (void) pre;
    struct particle_data *pa = &Pp[p_idx];
    memset(src_out, 0, sizeof(*src_out));
    moment_particle_src<MyFloat> &src = *src_out;
    src.mass            = pa->GravitatingMass();
    src.pos[0]          = (double) pa->Pos[0];
    src.pos[1]          = (double) pa->Pos[1];
    src.pos[2]          = (double) pa->Pos[2];
    src.vel[0]          = (double) pa->Vel[0];
    src.vel[1]          = (double) pa->Vel[1];
    src.vel[2]          = (double) pa->Vel[2];
    src.motion_bound    = particle_motion_speed_bound(p_idx, Pp, Cp);
    src.type            = (int) pa->Type;
#ifdef SINGLE_STAR_SINK_DYNAMICS
    if(pa->Type == 5) {src.kernel_radius = (double) pa->KernelRadius;}
#endif
    src.force_softening = ForceSoftening_KernelRadius_P(p_idx, Pp);
#if defined(SINK_ALPHADISK_ACCRETION) && defined(RT_USE_TREECOL_FOR_NH)
    src.sink_mass_reservoir = (double) pa->Sink_Mass_Reservoir;
#endif
#if defined(SPECIAL_POINT_MOTION)
    src.acc_prevstep[0] = (double) pa->Acc_Total_PrevStep[0];
    src.acc_prevstep[1] = (double) pa->Acc_Total_PrevStep[1];
    src.acc_prevstep[2] = (double) pa->Acc_Total_PrevStep[2];
#endif
#if defined(SINK_CALC_DISTANCES) && defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    src.max_feedback_vel = (double) pa->MaxFeedbackVel;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    for(int k = 0; k < 6; k++) {src.tidal_prevstep[k] = (double) pa->tidal_tensorps_prevstep.data[k];}
#endif
#ifdef RT_USE_GRAVTREE
    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
        src.src_lum[k] = (double) pre.src_lum[(long) p_idx * N_RT_FREQ_BINS + k];
    }
#ifdef CHIMES_STELLAR_FLUXES
    for(int k = 0; k < CHIMES_LOCAL_UV_NBINS; k++) {
        src.src_lum_G0[k]  = pre.src_lum_G0[(long) p_idx * CHIMES_LOCAL_UV_NBINS + k];
        src.src_lum_ion[k] = pre.src_lum_ion[(long) p_idx * CHIMES_LOCAL_UV_NBINS + k];
    }
#endif
#endif
#ifdef SINK_PHOTONMOMENTUM
    src.bh_lum      = (double) pre.bh_lum[p_idx];
    src.bh_angle[0] = (double) pre.bh_angle[p_idx][0];
    src.bh_angle[1] = (double) pre.bh_angle[p_idx][1];
    src.bh_angle[2] = (double) pre.bh_angle[p_idx][2];
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    src.cr_inject   = (double) pre.cr_inject[p_idx];
#endif
}

KOKKOS_INLINE_FUNCTION void let_gpu_emit_particle_leaf(
    int p_idx,
    struct particle_data *Pp,
    const struct gas_cell_data *Cp,
    const struct gpu_moment_refresh_precomputed_view_t &pre,
    integertime ti_build,
    int sib_wire,
    struct LETNodeWire *w)
{
    moment_particle_src<MyFloat> src;
    let_gpu_fill_particle_src(p_idx, Pp, Cp, pre, &src);
    const struct particle_data *pa = &Pp[p_idx];
    const Vec3<MyFloat> pos = {(MyFloat) src.pos[0], (MyFloat) src.pos[1], (MyFloat) src.pos[2]};

    memset(w, 0, sizeof(struct LETNodeWire));
    w->remote_id = -1 - p_idx;

    moment_node_ref<MyFloat> ref;
    let_gpu_wire_moment_ref(w, &ref);
    moment_accum_add_particle<moment_plain_ops, MyFloat>(ref, src);
    moment_finalize<MyFloat>(ref, pos);

    w->node.center       = pos;
    w->node.u.d.sibling  = sib_wire;
    w->node.u.d.nextnode = LET_WIRE_EXIT;
    w->node.u.d.father   = -1;
    let_leaf_assign set;
    let_leaf_constant_fields(set, *w, ti_build);
    w->extnode.Ti_lastkicked = ti_build;
    w->extnode.Flag = 0;

    w->leaf_type            = (int) pa->Type;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    w->leaf_id              = pa->ID;
#endif
    w->leaf_force_softening = (MyFloat) src.force_softening;
    w->leaf_ags_zeta        = (MyFloat) 0;
#if defined(ADAPTIVE_GRAVSOFT_FORGAS)
    if(pa->Type == 0) {w->leaf_ags_zeta = (MyFloat) pa->AGS_zeta;}
#elif defined(ADAPTIVE_GRAVSOFT_FORALL)
    w->leaf_ags_zeta = (MyFloat) pa->AGS_zeta;
#endif
}

#if TREE_LEAF_BUCKET_SIZE > 1
/* Build the full LETNodeWire aggregate for a multi-particle leaf bucket given its
 * validated (cen, len) and sorted member range.  Used in Stage 2 (to extract compact
 * 88 B essentiality scalars) and in Pass 2 only when a closed aggregate is actually emitted. */
KOKKOS_INLINE_FUNCTION void let_gpu_build_bucket_wire(
    int head,
    int range_first,
    int count,
    const int *sorted_idx,
    const double cen[3],
    double blen,
    struct particle_data *Pp,
    const struct gas_cell_data *Cp,
    const struct gpu_moment_refresh_precomputed_view_t &pre,
    integertime ti_build,
    int sib_wire,
    struct LETNodeWire *w)
{
    memset(w, 0, sizeof(struct LETNodeWire));
    w->remote_id = -1 - head;
    moment_node_ref<MyFloat> ref;
    let_gpu_wire_moment_ref(w, &ref);
#ifdef STELLAR_DILATION_LOCAL_FRAME
    bool all_type4 = (count > 0);
#endif
    for(int m = 0; m < count; m++) {
        const int pm = sorted_idx[range_first + m];
        moment_particle_src<MyFloat> psrc;
        let_gpu_fill_particle_src(pm, Pp, Cp, pre, &psrc);
        moment_accum_add_particle<moment_plain_ops, MyFloat>(ref, psrc);
#ifdef STELLAR_DILATION_LOCAL_FRAME
        if(Pp[pm].Type != 4) {all_type4 = false;}
#endif
    }
    const Vec3<MyFloat> cvec = {(MyFloat) cen[0], (MyFloat) cen[1], (MyFloat) cen[2]};
    moment_finalize<MyFloat>(ref, cvec);

    w->node.center             = cvec;
    w->node.len                = (MyFloat) blen;
    w->node.u.d.bitflags       = (1u << BITFLAG_MULTIPLEPARTICLES);
#ifdef STELLAR_DILATION_LOCAL_FRAME
    if(all_type4) {w->node.u.d.bitflags |= (1u << BITFLAG_PURE_TYPE4_NODE);}
#endif
    w->node.u.d.sibling        = sib_wire;
    w->node.u.d.nextnode       = LET_WIRE_EXIT;
    w->node.u.d.father         = -1;
    w->node.Ti_current         = ti_build;
    w->extnode.Ti_lastkicked   = ti_build;
    w->extnode.Flag            = 0;
    w->leaf_tag                = LET_LEAF_TAG_TRUNCATED_AGGREGATE;
    w->leaf_type               = 0;
    w->leaf_ags_zeta           = (MyFloat) 0;
    w->leaf_force_softening    = (MyFloat) 0;
    w->_pad1                   = 0;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    w->leaf_id                 = 0;
#endif
}
#endif

KOKKOS_INLINE_FUNCTION void let_gpu_wire_write_record(
    let_wire_writer &wr,
    struct LETNodeWire &rec,
    int kind,
    const Vec3<MyFloat> &raw_v)
{
    (void) raw_v;
#ifdef RT_USE_GRAVTREE
    if(kind == LET_WIRE_KIND_LEAF_RT) {
        /* LEAF_RT ships the raw velocity in the extnode.vs slot: swap it in place rather than
         * copying the whole record (a second ~376 B LETNodeWire on the Pass-2 stack). */
        const Vec3<MyFloat> vs_keep = rec.extnode.vs;
        rec.extnode.vs = raw_v;
        let_wire_fields(wr, rec, kind);
        rec.extnode.vs = vs_keep;
        return;
    }
#endif
    let_wire_fields(wr, rec, kind);
}

KOKKOS_INLINE_FUNCTION void let_gpu_fill_internal_node_wire(
    int no,
    int k,
    const struct gpu_gravity_tree_soa_t &soa,
    struct particle_data *Pp,
    int tree_particle_slots,
    int leaf_tag,
    int is_single_part,
    int sib_wire,
    int next_wire,
    struct LETNodeWire *w)
{
    memset(w, 0, sizeof(struct LETNodeWire));
    w->remote_id = no;
    w->leaf_tag  = leaf_tag;

    w->node.center   = soa.center[k];
    w->node.len      = soa.len[k];
    w->node.u.d.s    = Vec3<MyFloat>{(MyFloat) soa.s[k][0], (MyFloat) soa.s[k][1], (MyFloat) soa.s[k][2]};
    w->node.u.d.mass = (MyFloat) soa.mass[k];

    unsigned int bf = soa.bitflags[k];
#ifdef STELLAR_DILATION_LOCAL_FRAME
    if(!(bf & (1u << BITFLAG_INTERNAL_TOPLEVEL)) &&
       NODE_TYPE_PRESENCE(bf) == (1u << 4)) {
        bf |= (1u << BITFLAG_PURE_TYPE4_NODE);
    }
#endif
    bf &= ~BITFLAG_TYPEPRESENT_MASK;
    if(is_single_part) {bf |= (1u << BITFLAG_MULTIPLEPARTICLES);}
    w->node.u.d.bitflags = bf;

    w->node.u.d.sibling  = sib_wire;
    w->node.u.d.nextnode = next_wire;
    w->node.u.d.father   = -1;
    w->node.Ti_current   = soa.node_ti[k];
    w->node.N_part       = soa.N_part[k];
    w->node.maxsoft      = (MyFloat) soa.maxsoft[k];

    w->extnode.vs   = Vec3<MyFloat>{(MyFloat) soa.node_vs[k][0], (MyFloat) soa.node_vs[k][1], (MyFloat) soa.node_vs[k][2]};
    w->extnode.vmax = (MyFloat) soa.vmax[k];

#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    w->node.gasmass = (MyFloat) soa.gasmass[k];
#endif
#ifdef RT_USE_GRAVTREE
    for(int b = 0; b < N_RT_FREQ_BINS; b++) {
        w->node.stellar_lum[b] = (MyFloat) soa.stellar_lum[(long) k * N_RT_FREQ_BINS + b];
    }
#ifdef CHIMES_STELLAR_FLUXES
    for(int b = 0; b < CHIMES_LOCAL_UV_NBINS; b++) {
        w->node.chimes_stellar_lum_G0[b]  = soa.chimes_stellar_lum_G0[(long) k * CHIMES_LOCAL_UV_NBINS + b];
        w->node.chimes_stellar_lum_ion[b] = soa.chimes_stellar_lum_ion[(long) k * CHIMES_LOCAL_UV_NBINS + b];
    }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    w->node.rt_source_lum_s     = Vec3<MyFloat>{(MyFloat) soa.rt_source_lum_s[k][0],
                                                (MyFloat) soa.rt_source_lum_s[k][1],
                                                (MyFloat) soa.rt_source_lum_s[k][2]};
    w->extnode.rt_source_lum_vs = Vec3<MyFloat>{(MyFloat) soa.rt_source_lum_vs[k][0],
                                                (MyFloat) soa.rt_source_lum_vs[k][1],
                                                (MyFloat) soa.rt_source_lum_vs[k][2]};
#endif
#ifdef SINK_PHOTONMOMENTUM
    w->node.sink_lum      = (MyFloat) soa.sink_lum[k];
    w->node.sink_lum_grad = Vec3<MyFloat>{(MyFloat) soa.sink_lum_grad[k][0],
                                          (MyFloat) soa.sink_lum_grad[k][1],
                                          (MyFloat) soa.sink_lum_grad[k][2]};
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    w->node.cr_injection  = (MyFloat) soa.cr_injection[k];
#endif
#ifdef SINK_CALC_DISTANCES
    w->node.sink_mass = (MyFloat) soa.sink_mass[k];
    w->node.sink_pos  = Vec3<MyFloat>{(MyFloat) soa.sink_pos[k][0],
                                      (MyFloat) soa.sink_pos[k][1],
                                      (MyFloat) soa.sink_pos[k][2]};
#if defined(SINK_NODE_MOTION_TRACKED)
    w->node.sink_vel  = Vec3<MyFloat>{(MyFloat) soa.sink_vel[k][0],
                                      (MyFloat) soa.sink_vel[k][1],
                                      (MyFloat) soa.sink_vel[k][2]};
    w->node.N_SINK    = soa.N_SINK[k];
#endif
#if defined(SPECIAL_POINT_MOTION)
    w->node.sink_acc  = Vec3<MyFloat>{(MyFloat) soa.sink_acc[k][0],
                                      (MyFloat) soa.sink_acc[k][1],
                                      (MyFloat) soa.sink_acc[k][2]};
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    w->node.MaxFeedbackVel = (MyFloat) soa.MaxFeedbackVel[k];
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    for(int kk = 0; kk < 6; kk++) {
        w->node.tidal_tensorps_prevstep.data[kk] = (MyFloat) soa.tidal_tensorps[(long) k * 6 + kk];
    }
#endif
#ifdef DM_SCALARFIELD_SCREENING
    w->node.mass_dm   = (MyFloat) soa.mass_dm[k];
    w->node.s_dm      = Vec3<MyFloat>{(MyFloat) soa.s_dm[k][0],
                                      (MyFloat) soa.s_dm[k][1],
                                      (MyFloat) soa.s_dm[k][2]};
    w->extnode.vs_dm  = Vec3<MyFloat>{(MyFloat) soa.vs_dm[k][0],
                                      (MyFloat) soa.vs_dm[k][1],
                                      (MyFloat) soa.vs_dm[k][2]};
#endif

    if(is_single_part && leaf_tag == LET_LEAF_TAG_REAL_LEAF) {
        const int p = soa.nextnode[k];
        if(p >= 0 && p < tree_particle_slots) {
            const struct particle_data *pa = &Pp[p];
            w->leaf_type            = (int) pa->Type;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
            w->leaf_id              = pa->ID;
#endif
            w->leaf_force_softening = (MyFloat) ForceSoftening_KernelRadius_P(p, Pp);
            w->leaf_ags_zeta        = (MyFloat) 0;
#if defined(ADAPTIVE_GRAVSOFT_FORGAS)
            if(pa->Type == 0) {w->leaf_ags_zeta = (MyFloat) pa->AGS_zeta;}
#elif defined(ADAPTIVE_GRAVSOFT_FORALL)
            w->leaf_ags_zeta = (MyFloat) pa->AGS_zeta;
#endif
        }
    }
}

/* Zero-stack direct wire writer for LET_WIRE_KIND_LEAF_PLAIN (95-100% of all emitted leaves).
 * Writes fields straight from scalar registers into wr.p in exact let_wire_fields() order,
 * matching moment_source_from_particle + moment_finalize arithmetic bit-for-bit. */
KOKKOS_INLINE_FUNCTION void let_gpu_write_plain_leaf_direct(
    int p_idx,
    struct particle_data *Pp,
    const struct gas_cell_data *Cp,
    int sib_wire,
    let_wire_writer &wr)
{
    struct particle_data *pa = &Pp[p_idx];
    const double mass_d = pa->GravitatingMass();
    MyFloat mass_f = (MyFloat) 0;
    mass_f += (MyFloat) mass_d; /* canonicalize -0.0 -> +0.0 matching moment_accum_apply */
    const Vec3<MyFloat> pos = {(MyFloat)(double) pa->Pos[0],
                               (MyFloat)(double) pa->Pos[1],
                               (MyFloat)(double) pa->Pos[2]};
    wr.field(pos);
    wr.field(mass_f);
    wr.field(sib_wire);
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    {
        SymmetricTensor2<MyFloat> tidal;
        const MyFloat inv_m = (mass_f > (MyFloat) 0)
            ? (MyFloat)(1.0 / ((double) mass_f + MIN_REAL_NUMBER))
            : (MyFloat) 0;
        for(int kk = 0; kk < 6; kk++) {
            MyFloat tv = (MyFloat) 0;
            tv += (MyFloat)(mass_d * (double) pa->tidal_tensorps_prevstep.data[kk]);
            if(mass_f > (MyFloat) 0) {tv *= inv_m;}
            tidal.data[kk] = tv;
        }
        wr.field(tidal);
    }
#endif
    Vec3<MyFloat> vs = Vec3<MyFloat>{};
    if(mass_f > (MyFloat) 0) {
        Vec3<MyFloat> s0 = Vec3<MyFloat>{};
        s0 += Vec3<MyFloat>{(MyFloat)(mass_d * (double) pa->Vel[0]),
                            (MyFloat)(mass_d * (double) pa->Vel[1]),
                            (MyFloat)(mass_d * (double) pa->Vel[2])};
        vs = s0 / mass_f;
    }
    wr.field(vs);
    const MyFloat mb   = (MyFloat) particle_motion_speed_bound(p_idx, Pp, Cp);
    const MyFloat vmax = (mb > (MyFloat) 0) ? mb : (MyFloat) 0;
    wr.field(vmax);
    const int leaf_type = (int) pa->Type;
    wr.field(leaf_type);
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || defined(ADAPTIVE_GRAVSOFT_FORALL)
    MyFloat ags_zeta = (MyFloat) 0;
#if defined(ADAPTIVE_GRAVSOFT_FORGAS)
    if(pa->Type == 0) {ags_zeta = (MyFloat) pa->AGS_zeta;}
#elif defined(ADAPTIVE_GRAVSOFT_FORALL)
    ags_zeta = (MyFloat) pa->AGS_zeta;
#endif
    wr.field(ags_zeta);
#endif
    const MyFloat soft = (MyFloat) ForceSoftening_KernelRadius_P(p_idx, Pp);
    wr.field(soft);
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    const MyIDType lid = pa->ID;
    wr.field(lid);
#endif
}

/* Zero-stack direct wire writer for internal tree nodes, streaming fields straight from soa.*
 * into wr.p in exact let_wire_fields(Kind) order with the values let_gpu_fill_internal_node_wire()
 * would place in the record.  Kind = FULL serves multi-particle truncated aggregates, opened
 * LET_LEAF_TAG_NODEs and malformed singletons (leaf_p < 0: zero leaf-identity tail); Kind = FULL /
 * LEAF / LEAF_PLAIN with leaf_p >= 0 serves valid single-particle internal nodes (identity tail from
 * particle leaf_p), replacing the LETNodeWire-on-stack cold path. */
template <int Kind>
KOKKOS_INLINE_FUNCTION void let_gpu_write_internal_direct(
    int no,
    int k,
    const struct gpu_gravity_tree_soa_t &soa,
    int leaf_tag,
    int is_single_part,
    int sib_wire,
    int next_wire,
    struct particle_data *Pp,
    int leaf_p,
    let_wire_writer &wr)
{
    static_assert(Kind == LET_WIRE_KIND_FULL || Kind == LET_WIRE_KIND_LEAF || Kind == LET_WIRE_KIND_LEAF_PLAIN,
                  "internal nodes never ship as LEAF_RT");
    constexpr bool full    = (Kind == LET_WIRE_KIND_FULL);
    constexpr bool compact = (Kind == LET_WIRE_KIND_LEAF_PLAIN);
    constexpr bool plain   = (Kind == LET_WIRE_KIND_LEAF_PLAIN);
    (void) compact; (void) plain;

    const Vec3<MyFloat> center = soa.center[k];
    const MyFloat       mass   = (MyFloat) soa.mass[k];
    wr.field(center);
    if constexpr (full) {
        const MyFloat       len = soa.len[k];
        const Vec3<MyFloat> s   = {(MyFloat) soa.s[k][0], (MyFloat) soa.s[k][1], (MyFloat) soa.s[k][2]};
        wr.field(len);
        wr.field(s);
    }
    wr.field(mass);
    if constexpr (full) {
        unsigned int bf = soa.bitflags[k];
#ifdef STELLAR_DILATION_LOCAL_FRAME
        if(!(bf & (1u << BITFLAG_INTERNAL_TOPLEVEL)) &&
           NODE_TYPE_PRESENCE(bf) == (1u << 4)) {
            bf |= (1u << BITFLAG_PURE_TYPE4_NODE);
        }
#endif
        bf &= ~BITFLAG_TYPEPRESENT_MASK;
        if(is_single_part) {bf |= (1u << BITFLAG_MULTIPLEPARTICLES);}
        wr.field(bf);
    }
    (void) is_single_part;
    wr.field(sib_wire);
    if constexpr (!compact) {wr.field(next_wire);}
    (void) next_wire;
    if constexpr (full) {
        const integertime ti_cur = soa.node_ti[k];
        const long        n_part = soa.N_part[k];
        wr.field(ti_cur);
        wr.field(n_part);
    }
    if constexpr (!compact) {
        const MyFloat maxsoft = (MyFloat) soa.maxsoft[k];
        wr.field(maxsoft);
#if defined(GRAVTREE_CALCULATE_GAS_MASS_IN_NODE)
        { const MyFloat v = (MyFloat) soa.gasmass[k]; wr.field(v); }
#endif
    }
#ifdef RT_USE_GRAVTREE
    if constexpr (!plain) {
        for(int b = 0; b < N_RT_FREQ_BINS; b++) {
            const MyFloat v = (MyFloat) soa.stellar_lum[(long) k * N_RT_FREQ_BINS + b];
            wr.field(v);
        }
#ifdef CHIMES_STELLAR_FLUXES
        for(int b = 0; b < CHIMES_LOCAL_UV_NBINS; b++) {
            const double v = soa.chimes_stellar_lum_G0[(long) k * CHIMES_LOCAL_UV_NBINS + b];
            wr.field(v);
        }
        for(int b = 0; b < CHIMES_LOCAL_UV_NBINS; b++) {
            const double v = soa.chimes_stellar_lum_ion[(long) k * CHIMES_LOCAL_UV_NBINS + b];
            wr.field(v);
        }
#endif
    }
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    if constexpr (!compact) {
        const Vec3<MyFloat> rs  = {(MyFloat) soa.rt_source_lum_s[k][0],
                                   (MyFloat) soa.rt_source_lum_s[k][1],
                                   (MyFloat) soa.rt_source_lum_s[k][2]};
        const Vec3<MyFloat> rvs = {(MyFloat) soa.rt_source_lum_vs[k][0],
                                   (MyFloat) soa.rt_source_lum_vs[k][1],
                                   (MyFloat) soa.rt_source_lum_vs[k][2]};
        wr.field(rs);
        wr.field(rvs);
    }
#endif
#ifdef SINK_PHOTONMOMENTUM
    if constexpr (full) {
        const MyFloat       sl = (MyFloat) soa.sink_lum[k];
        const Vec3<MyFloat> sg = {(MyFloat) soa.sink_lum_grad[k][0],
                                  (MyFloat) soa.sink_lum_grad[k][1],
                                  (MyFloat) soa.sink_lum_grad[k][2]};
        wr.field(sl);
        wr.field(sg);
    }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    if constexpr (!compact) { const MyFloat v = (MyFloat) soa.cr_injection[k]; wr.field(v); }
#endif
#ifdef SINK_CALC_DISTANCES
    if constexpr (full) {
        const MyFloat       sm = (MyFloat) soa.sink_mass[k];
        const Vec3<MyFloat> sp = {(MyFloat) soa.sink_pos[k][0],
                                  (MyFloat) soa.sink_pos[k][1],
                                  (MyFloat) soa.sink_pos[k][2]};
        wr.field(sm);
        wr.field(sp);
#if defined(SINK_NODE_MOTION_TRACKED)
        {
            const Vec3<MyFloat> sv = {(MyFloat) soa.sink_vel[k][0],
                                      (MyFloat) soa.sink_vel[k][1],
                                      (MyFloat) soa.sink_vel[k][2]};
            wr.field(sv);
        }
#endif
#if defined(SPECIAL_POINT_MOTION)
        {
            const Vec3<MyFloat> sa = {(MyFloat) soa.sink_acc[k][0],
                                      (MyFloat) soa.sink_acc[k][1],
                                      (MyFloat) soa.sink_acc[k][2]};
            wr.field(sa);
        }
#endif
#if defined(SINK_NODE_MOTION_TRACKED)
        { const int ns = soa.N_SINK[k]; wr.field(ns); }
#endif
    }
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    if constexpr (!compact) { const MyFloat fv = (MyFloat) soa.MaxFeedbackVel[k]; wr.field(fv); }
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    for(int kk = 0; kk < 6; kk++) {
        const MyFloat v = (MyFloat) soa.tidal_tensorps[(long) k * 6 + kk];
        wr.field(v);
    }
#endif
#ifdef DM_SCALARFIELD_SCREENING
    if constexpr (!compact) {
        const Vec3<MyFloat> sd  = {(MyFloat) soa.s_dm[k][0],
                                   (MyFloat) soa.s_dm[k][1],
                                   (MyFloat) soa.s_dm[k][2]};
        const MyFloat       md  = (MyFloat) soa.mass_dm[k];
        const Vec3<MyFloat> vsd = {(MyFloat) soa.vs_dm[k][0],
                                   (MyFloat) soa.vs_dm[k][1],
                                   (MyFloat) soa.vs_dm[k][2]};
        wr.field(sd);
        wr.field(md);
        wr.field(vsd);
    }
#endif
    const Vec3<MyFloat> vs   = {(MyFloat) soa.node_vs[k][0], (MyFloat) soa.node_vs[k][1], (MyFloat) soa.node_vs[k][2]};
    const MyFloat       vmax = (MyFloat) soa.vmax[k];
    wr.field(vs);
    wr.field(vmax);
    if constexpr (full) {
        wr.field(leaf_tag);
        wr.field(no);
    }
    (void) leaf_tag; (void) no;
    /* Leaf-identity tail (leaf_type, leaf_ags_zeta, leaf_force_softening[, leaf_id]). */
    int      leaf_type = 0;
    MyFloat  leaf_zeta = (MyFloat) 0;
    MyFloat  leaf_soft = (MyFloat) 0;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    MyIDType leaf_id   = (MyIDType) 0;
#endif
    if(leaf_p >= 0) {
        const struct particle_data *pa = &Pp[leaf_p];
        leaf_type = (int) pa->Type;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
        leaf_id   = pa->ID;
#endif
        leaf_soft = (MyFloat) ForceSoftening_KernelRadius_P(leaf_p, Pp);
#if defined(ADAPTIVE_GRAVSOFT_FORGAS)
        if(pa->Type == 0) {leaf_zeta = (MyFloat) pa->AGS_zeta;}
#elif defined(ADAPTIVE_GRAVSOFT_FORALL)
        leaf_zeta = (MyFloat) pa->AGS_zeta;
#endif
    }
    wr.field(leaf_type);
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || defined(ADAPTIVE_GRAVSOFT_FORALL)
    wr.field(leaf_zeta);
#else
    if constexpr (!compact) {wr.field(leaf_zeta);}
#endif
    wr.field(leaf_soft);
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    wr.field(leaf_id);
#endif
}

KOKKOS_INLINE_FUNCTION void let_gpu_write_internal_full_direct(
    int no,
    int k,
    const struct gpu_gravity_tree_soa_t &soa,
    int leaf_tag,
    int is_single_part,
    int sib_wire,
    int next_wire,
    let_wire_writer &wr)
{
    let_gpu_write_internal_direct<LET_WIRE_KIND_FULL>(no, k, soa, leaf_tag, is_single_part, sib_wire, next_wire,
                                                      NULL, -1, wr);
}

/* Register-only bitwise equality helpers (avoid taking addresses of locals so LLVM never
 * emits stack allocas into private_segment_fixed_size in Pass 1). */
KOKKOS_INLINE_FUNCTION int let_myfloat_bits_eq(MyFloat a, MyFloat b)
{
    if constexpr (sizeof(MyFloat) == 8) {
        uint64_t ua = 0, ub = 0;
        memcpy(&ua, &a, 8);
        memcpy(&ub, &b, 8);
        return ua == ub;
    } else {
        uint32_t ua = 0, ub = 0;
        memcpy(&ua, &a, 4);
        memcpy(&ub, &b, 4);
        return ua == ub;
    }
}
KOKKOS_INLINE_FUNCTION int let_double_bits_eq(double a, double b)
{
    uint64_t ua = 0, ub = 0;
    memcpy(&ua, &a, 8);
    memcpy(&ub, &b, 8);
    return ua == ub;
}
KOKKOS_INLINE_FUNCTION int let_vec3_bits_eq(const Vec3<MyFloat> &a, const Vec3<MyFloat> &b)
{
    return let_myfloat_bits_eq(a[0], b[0])
        && let_myfloat_bits_eq(a[1], b[1])
        && let_myfloat_bits_eq(a[2], b[2]);
}

/* Zero-stack scalar classifier for rare single-particle internal nodes in Pass 1.
 * Bit-identical to let_gpu_fill_internal_node_wire + let_wire_classify_leaf_ex(has_raw_v=0). */
KOKKOS_INLINE_FUNCTION int let_gpu_classify_singleton_internal_scalar(
    int ck,
    int p,
    const struct gpu_gravity_tree_soa_t &soa,
    struct particle_data *Pp,
    integertime ti_build)
{
    const MyFloat zero_f = (MyFloat) 0;
    const MyFloat len_v  = soa.len[ck];
    if(!let_myfloat_bits_eq(len_v, zero_f)) {return LET_WIRE_KIND_FULL;}

    unsigned int bf = soa.bitflags[ck];
#ifdef STELLAR_DILATION_LOCAL_FRAME
    if(!(bf & (1u << BITFLAG_INTERNAL_TOPLEVEL)) &&
       NODE_TYPE_PRESENCE(bf) == (1u << 4)) {
        bf |= (1u << BITFLAG_PURE_TYPE4_NODE);
    }
#endif
    bf &= ~BITFLAG_TYPEPRESENT_MASK;
    bf |= (1u << BITFLAG_MULTIPLEPARTICLES);
    if(bf != (1u << BITFLAG_MULTIPLEPARTICLES)) {return LET_WIRE_KIND_FULL;}
    if(soa.N_part[ck] != (long) 1) {return LET_WIRE_KIND_FULL;}
    if(soa.node_ti[ck] != ti_build) {return LET_WIRE_KIND_FULL;}

    const MyFloat       m = (MyFloat) soa.mass[ck];
    const Vec3<MyFloat> c = soa.center[ck];
    const Vec3<MyFloat> s = {(MyFloat) soa.s[ck][0], (MyFloat) soa.s[ck][1], (MyFloat) soa.s[ck][2]};
    const Vec3<MyFloat> s_exp = (m > (MyFloat) 0) ? (Vec3<MyFloat>)((m * c) / m) : c;
    if(!let_vec3_bits_eq(s, s_exp)) {return LET_WIRE_KIND_FULL;}

#ifdef SINK_PHOTONMOMENTUM
    {
        const MyFloat       sl = (MyFloat) soa.sink_lum[ck];
        const Vec3<MyFloat> sg = {(MyFloat) soa.sink_lum_grad[ck][0],
                                  (MyFloat) soa.sink_lum_grad[ck][1],
                                  (MyFloat) soa.sink_lum_grad[ck][2]};
        const Vec3<MyFloat> sg_exp = {(MyFloat) 0, (MyFloat) 0, (MyFloat) 1};
        if(!let_myfloat_bits_eq(sl, zero_f) || !let_vec3_bits_eq(sg, sg_exp)) {return LET_WIRE_KIND_FULL;}
    }
#endif
#ifdef SINK_CALC_DISTANCES
    {
        const Vec3<MyFloat> zvec = {(MyFloat) 0, (MyFloat) 0, (MyFloat) 0};
        const MyFloat       sm   = (MyFloat) soa.sink_mass[ck];
        const Vec3<MyFloat> sp   = {(MyFloat) soa.sink_pos[ck][0],
                                    (MyFloat) soa.sink_pos[ck][1],
                                    (MyFloat) soa.sink_pos[ck][2]};
        if(!let_myfloat_bits_eq(sm, zero_f) || !let_vec3_bits_eq(sp, zvec)) {return LET_WIRE_KIND_FULL;}
#if defined(SINK_NODE_MOTION_TRACKED)
        const Vec3<MyFloat> sv = {(MyFloat) soa.sink_vel[ck][0],
                                  (MyFloat) soa.sink_vel[ck][1],
                                  (MyFloat) soa.sink_vel[ck][2]};
        if(soa.N_SINK[ck] != 0 || !let_vec3_bits_eq(sv, zvec)) {return LET_WIRE_KIND_FULL;}
#endif
#if defined(SPECIAL_POINT_MOTION)
        const Vec3<MyFloat> sa = {(MyFloat) soa.sink_acc[ck][0],
                                  (MyFloat) soa.sink_acc[ck][1],
                                  (MyFloat) soa.sink_acc[ck][2]};
        if(!let_vec3_bits_eq(sa, zvec)) {return LET_WIRE_KIND_FULL;}
#endif
    }
#endif

    /* Passed let_leaf_derived_fields; now check let_leaf_plain_extra_fields. */
    const MyFloat soft_exp = (MyFloat) ForceSoftening_KernelRadius_P(p, Pp);
    const MyFloat msoft    = (MyFloat) soa.maxsoft[ck];
    if(!let_myfloat_bits_eq(msoft, soft_exp)) {return LET_WIRE_KIND_LEAF;}

    const int leaf_type = (int) Pp[p].Type;
    (void) leaf_type;
#if defined(GRAVTREE_CALCULATE_GAS_MASS_IN_NODE)
    {
        const MyFloat gm     = (MyFloat) soa.gasmass[ck];
        const MyFloat gm_exp = (leaf_type == 0) ? m : zero_f;
        if(!let_myfloat_bits_eq(gm, gm_exp)) {return LET_WIRE_KIND_LEAF;}
    }
#endif
#ifdef RT_USE_GRAVTREE
    for(int b = 0; b < N_RT_FREQ_BINS; b++) {
        const MyFloat v = (MyFloat) soa.stellar_lum[(long) ck * N_RT_FREQ_BINS + b];
        if(!let_myfloat_bits_eq(v, zero_f)) {return LET_WIRE_KIND_LEAF;}
    }
#ifdef CHIMES_STELLAR_FLUXES
    {
        for(int b = 0; b < CHIMES_LOCAL_UV_NBINS; b++) {
            const double g0 = soa.chimes_stellar_lum_G0[(long) ck * CHIMES_LOCAL_UV_NBINS + b];
            const double gi = soa.chimes_stellar_lum_ion[(long) ck * CHIMES_LOCAL_UV_NBINS + b];
            if(!let_double_bits_eq(g0, 0.0) || !let_double_bits_eq(gi, 0.0)) {return LET_WIRE_KIND_LEAF;}
        }
    }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    {
        const Vec3<MyFloat> zvec = {(MyFloat) 0, (MyFloat) 0, (MyFloat) 0};
        const Vec3<MyFloat> rs   = {(MyFloat) soa.rt_source_lum_s[ck][0],
                                    (MyFloat) soa.rt_source_lum_s[ck][1],
                                    (MyFloat) soa.rt_source_lum_s[ck][2]};
        const Vec3<MyFloat> rvs  = {(MyFloat) soa.rt_source_lum_vs[ck][0],
                                    (MyFloat) soa.rt_source_lum_vs[ck][1],
                                    (MyFloat) soa.rt_source_lum_vs[ck][2]};
        if(!let_vec3_bits_eq(rs, c) || !let_vec3_bits_eq(rvs, zvec)) {return LET_WIRE_KIND_LEAF;}
    }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    {
        const MyFloat cr = (MyFloat) soa.cr_injection[ck];
        if(!let_myfloat_bits_eq(cr, zero_f)) {return LET_WIRE_KIND_LEAF;}
    }
#endif
#if defined(SINK_CALC_DISTANCES) && defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    {
        const MyFloat fv = (MyFloat) soa.MaxFeedbackVel[ck];
        if(!let_myfloat_bits_eq(fv, zero_f)) {return LET_WIRE_KIND_LEAF;}
    }
#endif
#ifdef DM_SCALARFIELD_SCREENING
    {
        const Vec3<MyFloat> zvec  = {(MyFloat) 0, (MyFloat) 0, (MyFloat) 0};
        const Vec3<MyFloat> vs    = {(MyFloat) soa.node_vs[ck][0], (MyFloat) soa.node_vs[ck][1], (MyFloat) soa.node_vs[ck][2]};
        const MyFloat       md    = (MyFloat) soa.mass_dm[ck];
        const Vec3<MyFloat> sd    = {(MyFloat) soa.s_dm[ck][0],  (MyFloat) soa.s_dm[ck][1],  (MyFloat) soa.s_dm[ck][2]};
        const Vec3<MyFloat> vsd   = {(MyFloat) soa.vs_dm[ck][0], (MyFloat) soa.vs_dm[ck][1], (MyFloat) soa.vs_dm[ck][2]};
        const MyFloat       md_e  = (leaf_type != 0) ? m  : zero_f;
        const Vec3<MyFloat> sd_e  = (leaf_type != 0) ? s  : c;
        const Vec3<MyFloat> vsd_e = (leaf_type != 0) ? vs : zvec;
        if(!let_myfloat_bits_eq(md, md_e) || !let_vec3_bits_eq(sd, sd_e) || !let_vec3_bits_eq(vsd, vsd_e)) {
            return LET_WIRE_KIND_LEAF;
        }
    }
#endif
    return LET_WIRE_KIND_LEAF_PLAIN;
}

/* Zero-stack scalar classifier for synthesized single-particle leaves (Stage 1 leaf-kind pre-pass).
 * Bit-identical to let_gpu_emit_particle_leaf + let_wire_classify_leaf_ex(has_raw_v=1) whenever no
 * RT / sink / CR / DM-screening payload is compiled (those configurations keep the LETNodeWire path):
 * the record's constants always match; the remaining tests replay moment_source_from_particle ->
 * moment_accum_apply<moment_plain_ops> (from zeroed accumulators) -> moment_finalize exactly for the
 * only fields let_leaf_derived_fields / let_leaf_plain_extra_fields compare (s, maxsoft, gasmass). */
#if !defined(RT_USE_GRAVTREE) && !defined(RT_SEPARATELY_TRACK_LUMPOS) && !defined(SINK_PHOTONMOMENTUM) && \
    !defined(SINK_CALC_DISTANCES) && !defined(COSMIC_RAY_SUBGRID_LEBRON) && !defined(DM_SCALARFIELD_SCREENING)
#define LET_GPU_SCALAR_LEAF_KIND 1
KOKKOS_INLINE_FUNCTION int let_gpu_classify_particle_leaf_scalar(int p_idx, struct particle_data *Pp)
{
    const struct particle_data *pa = &Pp[p_idx];
    const int    ptype  = (int) pa->Type;
    const double mass_d = pa->GravitatingMass();
    const double px = (double) pa->Pos[0], py = (double) pa->Pos[1], pz = (double) pa->Pos[2];
    MyFloat m = (MyFloat) 0;
    m += (MyFloat) mass_d;
    const Vec3<MyFloat> c = {(MyFloat) px, (MyFloat) py, (MyFloat) pz};

    /* let_leaf_derived_fields: s against the finalized moment. */
    Vec3<MyFloat> s = c;
    if(m > 0) {
        Vec3<MyFloat> s_acc = Vec3<MyFloat>{};
        s_acc += moment_weighted_vec3<MyFloat>(mass_d, px, py, pz);
        s = s_acc / m;
    }
    const Vec3<MyFloat> s_exp = (m > 0) ? (Vec3<MyFloat>)((m * c) / m) : c;
    if(!let_vec3_bits_eq(s, s_exp)) {return LET_WIRE_KIND_FULL;}

    /* let_leaf_plain_extra_fields: maxsoft (fmax from +0) against the pure softening. */
    const double  fs   = ForceSoftening_KernelRadius_P(p_idx, Pp);
    const MyFloat soft = (MyFloat) fs;
    MyFloat ms_src = (MyFloat) fs;
#ifdef SINGLE_STAR_SINK_DYNAMICS
    if(ptype == 5 && (MyFloat)(double) pa->KernelRadius > ms_src) {ms_src = (MyFloat)(double) pa->KernelRadius;}
#endif
    MyFloat ms = (MyFloat) 0;
    if(ms_src > ms) {ms = ms_src;}
    if(!let_myfloat_bits_eq(ms, soft)) {return LET_WIRE_KIND_LEAF;}
#if defined(GRAVTREE_CALCULATE_GAS_MASS_IN_NODE)
    {
        MyFloat g_src = (MyFloat) 0;
        if(ptype == 0) {g_src = (MyFloat) mass_d;}
#if defined(SINK_ALPHADISK_ACCRETION) && defined(RT_USE_TREECOL_FOR_NH)
        if(ptype == 5) {g_src = (MyFloat)(double) pa->Sink_Mass_Reservoir;}
#endif
        MyFloat gm = (MyFloat) 0;
        gm += g_src;
        const MyFloat gm_exp = (ptype == 0) ? m : (MyFloat) 0;
        if(!let_myfloat_bits_eq(gm, gm_exp)) {return LET_WIRE_KIND_LEAF;}
    }
#endif
    return LET_WIRE_KIND_LEAF_PLAIN;
}
#endif

/* Outlined cold helpers so rare non-PLAIN leaves, valid singletons, and closed buckets
 * never place struct LETNodeWire onto the hot Pass-2 kernel stack. */
LET_GPU_NOINLINE KOKKOS_FUNCTION void let_gpu_emit_nonplain_particle_cold(
    int p_idx, int lk,
    struct particle_data *Pp,
    const struct gas_cell_data *Cp,
    const struct gpu_moment_refresh_precomputed_view_t &pre,
    integertime ti_build,
    int sib_wire,
    unsigned char **wr_p_inout)
{
    struct LETNodeWire lw;
    let_gpu_emit_particle_leaf(p_idx, Pp, Cp, pre, ti_build, sib_wire, &lw);
    const Vec3<MyFloat> raw_v = {(MyFloat) Pp[p_idx].Vel[0], (MyFloat) Pp[p_idx].Vel[1], (MyFloat) Pp[p_idx].Vel[2]};
    let_wire_writer wr = {*wr_p_inout};
    let_gpu_wire_write_record(wr, lw, lk, raw_v);
    *wr_p_inout = wr.p;
}

/* Valid single-particle internal node (caller guarantees 0 <= p < tree_particle_slots): classify with
 * the same zero-stack scalar test Pass 1 sized it with, then stream the record directly from soa.*
 * (bit-identical to let_gpu_fill_internal_node_wire + let_wire_classify_leaf_ex + let_wire_fields). */
LET_GPU_NOINLINE KOKKOS_FUNCTION int let_gpu_emit_singleton_internal_cold(
    int child, int ck, int p,
    const struct gpu_gravity_tree_soa_t &soa,
    struct particle_data *Pp,
    integertime ti_build,
    int sib_wire,
    unsigned char **wr_p_inout)
{
    const int lk = let_gpu_classify_singleton_internal_scalar(ck, p, soa, Pp, ti_build);
    let_wire_writer wr = {*wr_p_inout};
    if(lk == LET_WIRE_KIND_LEAF_PLAIN) {
        let_gpu_write_internal_direct<LET_WIRE_KIND_LEAF_PLAIN>(child, ck, soa, LET_LEAF_TAG_REAL_LEAF, 1,
                                                                sib_wire, LET_WIRE_EXIT, Pp, p, wr);
    } else if(lk == LET_WIRE_KIND_LEAF) {
        let_gpu_write_internal_direct<LET_WIRE_KIND_LEAF>(child, ck, soa, LET_LEAF_TAG_REAL_LEAF, 1,
                                                          sib_wire, LET_WIRE_EXIT, Pp, p, wr);
    } else {
        let_gpu_write_internal_direct<LET_WIRE_KIND_FULL>(child, ck, soa, LET_LEAF_TAG_REAL_LEAF, 1,
                                                          sib_wire, LET_WIRE_EXIT, Pp, p, wr);
    }
    *wr_p_inout = wr.p;
    return lk;
}

#if TREE_LEAF_BUCKET_SIZE > 1
LET_GPU_NOINLINE KOKKOS_FUNCTION void let_gpu_emit_bucket_closed_cold(
    int head, int range_first, int count,
    const int *sorted_idx,
    double c0, double c1, double c2, double blen,
    struct particle_data *Pp,
    const struct gas_cell_data *Cp,
    const struct gpu_moment_refresh_precomputed_view_t &pre,
    integertime ti_build,
    int sib_wire,
    unsigned char **wr_p_inout)
{
    const double cen[3] = {c0, c1, c2};
    struct LETNodeWire cand;
    let_gpu_build_bucket_wire(head, range_first, count, sorted_idx,
                              cen, blen, Pp, Cp, pre, ti_build, sib_wire, &cand);
    let_wire_writer wr = {*wr_p_inout};
    let_wire_fields(wr, cand, LET_WIRE_KIND_FULL);
    *wr_p_inout = wr.p;
}
#endif

/* Bank-conflict-free uint16 LDS-stack cover BVH opening test (ZERO private stack allocation).
 * Caller supplies bvh_stk_lane pointing to slot 0 for this lane with stride bvh_stride
 * and capacity bvh_cap (preflighted per-rank cover_n < 65535 and cover_max_depth < 62). */
KOKKOS_INLINE_FUNCTION int let_cover_opens_dev_strided(
    const struct LETCoverNode *cover, int cover_n, int cover_max_depth,
    double cx, double cy, double cz,
    double sx, double sy, double sz,
    double len, double mass, double maxsoft, int node_nsink,
    double rcut, double rcut2, int is_first_step,
    int hint_leaf, int *opener_out,
    uint16_t *bvh_stk_lane, int bvh_stride, int bvh_cap)
{
    if(opener_out) {*opener_out = -1;}
    if(cover_n <= 0) {return 0;}
    if(hint_leaf >= 0 && hint_leaf < cover_n && cover[hint_leaf].c0 < 0) {
        const struct LETCoverNode &hn = cover[hint_leaf];
        if(gravtree_open_decision_cell_ch(cx, cy, cz, sx, sy, sz, len, mass, maxsoft,
               node_nsink, hn.cen, hn.half,
               hn.max_soft, hn.min_soft, hn.aold_min, hn.has_sink,
               rcut, rcut2, is_first_step) == GRAV_OPEN_NODE) {
            if(opener_out) {*opener_out = hint_leaf;}
            return 1;
        }
    }
    const int hint = (cover_max_depth < bvh_cap - 2) ? hint_leaf : -1;
    int sp = 0;
    bvh_stk_lane[0] = (uint16_t) 0;
    sp = 1;
    while(sp > 0) {
        const int ci = (int) bvh_stk_lane[(--sp) * bvh_stride];
        const struct LETCoverNode &cn = cover[ci];
        const gravtree_open_t d = gravtree_open_decision_cell_ch(
            cx, cy, cz, sx, sy, sz, len, mass, maxsoft,
            node_nsink, cn.cen, cn.half,
            cn.max_soft, cn.min_soft, cn.aold_min, cn.has_sink,
            rcut, rcut2, is_first_step);
        if(d != GRAV_OPEN_NODE) {continue;}
        if(cn.c0 < 0) {
            if(opener_out) {*opener_out = ci;}
            return 1;
        }
        if(sp + 2 <= bvh_cap) {
            if(hint >= cn.c0 && hint < cn.c1) {
                bvh_stk_lane[(sp++) * bvh_stride] = (uint16_t) cn.c1;
                bvh_stk_lane[(sp++) * bvh_stride] = (uint16_t) cn.c0;
            } else {
                bvh_stk_lane[(sp++) * bvh_stride] = (uint16_t) cn.c0;
                bvh_stk_lane[(sp++) * bvh_stride] = (uint16_t) cn.c1;
            }
        } else {
            return 1;
        }
    }
    return 0;
}

struct GpuLetEssPair {
    int dest_rank;
    int own_k;
    int topleaf_no;
    int opener_leaf;
};

struct GpuLetPackTask {
    int     dest_rank;
    int     ess_idx;
    int     node_abs;
    int     opener_leaf;
    int     est_npart;   /* estimated subtree work weight for descending dispatch order */
    uint8_t slot_begin;
    uint8_t slot_end;
    uint8_t task_kind;   /* 0 = walk slots [slot_begin, slot_end) of node_abs; 1 = emit split internal node_abs */
    uint8_t split_depth; /* 0 = topleaf level; d = depth of split internal node */
};
static_assert(sizeof(GpuLetPackTask) == 24, "GpuLetPackTask must remain compact (24 B)");

struct GpuLetPackTally {
    long long leaves_plain;
    long long leaves_rt;
    long long leaves_compact;
    long long leaves_full;
    long long malformed_singleton;
    long long kicked_records;
    int       malformed_singleton_first;
    int       kicked_records_first;
    int       abort_flag;
    int       special_flags; /* bit0: non-plain leaf; bit1: valid singleton internal; bit2: closed bucket */
};
static_assert(sizeof(GpuLetPackTally) % 8 == 0, "GpuLetPackTally must be a multiple of 8 bytes");

#if TREE_LEAF_BUCKET_SIZE > 1
/* Compact 88-byte essentiality summary per multi-particle bucket (5-9x smaller than
 * storing full struct LETNodeWire in HBM across RT/CHIMES/SINK builds). */
struct GpuLetBucketEss {
    double cen[3];
    double s[3];
    double len;
    double mass;
    double maxsoft;
    double vmax;
    int    nsink;
    int    _pad;
};
static_assert(sizeof(GpuLetBucketEss) == 88, "GpuLetBucketEss must remain compact (88 B)");

struct GpuLetBucketMeta {
    int parent_abs;
    int range_first;
    int count;
    int head_particle;
    int tail_particle;
    int open_bytes;
    int open_plain;
    int open_rt;
    int open_compact;
    int open_full;
};

/* Zero-stack Stage-2 bucket essentiality summary: the moment fields let_gpu_build_bucket_wire()
 * produces that GpuLetBucketEss keeps (mass, s, maxsoft, vmax, N_SINK), replayed scalar-by-scalar
 * with the same source formulas (moment_source_from_particle), plain-ops accumulation order
 * (moment_accum_apply<moment_plain_ops> from zeroed accumulators) and moment_finalize normalization. */
KOKKOS_INLINE_FUNCTION void let_gpu_bucket_ess_scalar(
    int range_first, int count, const int *sorted_idx,
    double c0, double c1, double c2, double blen,
    struct particle_data *Pp, const struct gas_cell_data *Cp,
    struct GpuLetBucketEss *ess_out)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    MyFloat       mass    = (MyFloat) 0;
    Vec3<MyFloat> s_acc   = Vec3<MyFloat>{};
    MyFloat       maxsoft = (MyFloat) 0;
    MyFloat       vmax    = (MyFloat) 0;
    int           nsink   = 0;
    for(int m = 0; m < count; m++) {
        const int pm = sorted_idx[range_first + m];
        const struct particle_data *pa = &Pp[pm];
        const double mass_d = pa->GravitatingMass();
        mass  += (MyFloat) mass_d;
        s_acc += moment_weighted_vec3<MyFloat>(mass_d, (double) pa->Pos[0], (double) pa->Pos[1], (double) pa->Pos[2]);
        const MyFloat mb = (MyFloat)(double) particle_motion_speed_bound(pm, Pp, Cp);
        if(mb > vmax) {vmax = mb;}
        MyFloat ms = (MyFloat)(double) ForceSoftening_KernelRadius_P(pm, Pp);
#ifdef SINGLE_STAR_SINK_DYNAMICS
        if(pa->Type == 5 && (MyFloat)(double) pa->KernelRadius > ms) {ms = (MyFloat)(double) pa->KernelRadius;}
#endif
        if(ms > maxsoft) {maxsoft = ms;}
#if defined(SINK_CALC_DISTANCES) && defined(SINK_NODE_MOTION_TRACKED)
        if((int) pa->Type == SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES) {nsink += 1;}
#endif
    }
    const Vec3<MyFloat> cvec = {(MyFloat) c0, (MyFloat) c1, (MyFloat) c2};
    const Vec3<MyFloat> s = (mass > 0) ? (Vec3<MyFloat>)(s_acc / mass) : cvec;
    ess_out->cen[0]  = c0;
    ess_out->cen[1]  = c1;
    ess_out->cen[2]  = c2;
    ess_out->s[0]    = (double) s[0];
    ess_out->s[1]    = (double) s[1];
    ess_out->s[2]    = (double) s[2];
    ess_out->len     = blen;
    ess_out->mass    = (double) mass;
    ess_out->maxsoft = (double) maxsoft;
    ess_out->vmax    = (double) vmax;
    ess_out->nsink   = 0;
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
    ess_out->nsink   = nsink;
#endif
    (void) nsink;
    ess_out->_pad    = 0;
}
#endif

KOKKOS_INLINE_FUNCTION int let_gpu_est_child_npart(
    int child,
    const struct gpu_gravity_tree_soa_t &soa,
    int tree_base, int max_nodes, int n_nodes, int tree_particle_slots
#if TREE_LEAF_BUCKET_SIZE > 1
    , const int *d_head_to_bucket
    , const struct GpuLetBucketMeta *d_bucket_meta
    , int parent_abs
#endif
    )
{
    if(child >= tree_base && child < tree_base + max_nodes) {
        const int ck = child - tree_base;
        if(ck >= 0 && ck < n_nodes) {
            const long np = soa.N_part[ck];
            return (np > (long) INT_MAX) ? INT_MAX : ((np > 1) ? (int) np : 1);
        }
    }
#if TREE_LEAF_BUCKET_SIZE > 1
    if(child >= 0 && child < tree_particle_slots && d_head_to_bucket) {
        const int b = d_head_to_bucket[child];
        if(b >= 0 && d_bucket_meta[b].parent_abs == parent_abs) {
            return (d_bucket_meta[b].count > 1) ? d_bucket_meta[b].count : 1;
        }
    }
#else
    (void) tree_particle_slots;
#endif
    return 1;
}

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

    /* Preflight HBM room for Wave 1 scratch + Thrust sort workspace before launching. */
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

/* =========================================================================
 * Wave 3 Split Pass 1 / Pass 2 Plan State & Helpers
 *
 * Pass 1 (gpu_let_pack_pass1_prepare) builds the compact device plan (~30-50 MB)
 * and populates per-destination send_count / send_units / send_payload_bytes /
 * send_hdr_count / send_hdr_per_rank with ZERO host payload allocation and ZERO
 * D2H payload copy.  Pass 2 runs on demand per XOR exchange window directly into
 * a caller-provided DeviceSpace send buffer (gpu_let_pack_encode_window_device)
 * or stages to host on demand (gpu_let_pack_materialize_host_from_plan).
 *
 * IMPORTANT: force_tree_grow_foreign_storage() may run between Pass 1 and Pass 2
 * and reallocate Tree SoA slabs, so Pass 2 ALWAYS re-fetches gpu_gravity_tree_soa(),
 * P_dev, CellP_dev, pre_view, and sorted_idx fresh at launch time.
 * ========================================================================= */
/* Single device-resident parameter block passed by 1 pointer (2 SGPRs) to Pass 1 & Pass 2
 * kernels so Kokkos lambdas stay tiny (zero SGPR spills, local_memory launch). */
struct GpuLetPackDevArgs {
    struct gpu_gravity_tree_soa_t                soa;
    struct gpu_moment_refresh_precomputed_view_t pre_view;
    struct let_wire_kind_sizes                   ks;
    struct particle_data                        *Pp;
    const struct gas_cell_data                  *Cp;
    const unsigned char                         *d_leaf_kind;
    const struct LETCoverNode                   *d_cover_nodes;
    const int                                   *d_cover_off;
    const int                                   *d_cover_maxdepth;
    const struct GpuLetPackTask                 *d_tasks;
    const int                                   *d_task_order;
    int                                         *d_task_wcnt;
    long long                                   *d_task_pbytes;
    unsigned char                               *d_task_spec;   /* Pass 1 only: per-task special_flags bits */
    const int                                   *d_task_woff;
    const long long                             *d_task_poff;
    const int                                   *d_task_sub_end;
    const int                                   *d_task_self_end;
    const long long                             *d_batch_koff;
    const long long                             *d_batch_poff;
    const int                                   *d_win_tids;
    unsigned char                               *batch_kinds;
    unsigned char                               *batch_pay;
    struct GpuLetPackTally                      *d_p1_tally;
    int                                         *d_pass2_err;
#if TREE_LEAF_BUCKET_SIZE > 1
    const int                                   *sorted_idx;
    const int                                   *d_head_to_bucket;
    const struct GpuLetBucketMeta               *d_bucket_meta;
    const struct GpuLetBucketEss                *d_bucket_ess;
#endif
    int         n_work;
    int         t_begin;
    int         npart;
    int         n_nodes;
    int         tree_base;
    int         max_nodes;
    int         max_foreign_nodes;
    int         tree_particle_slots;
    int         is_first_step;
    integertime ti_build;
    integertime lifetime_dti;
    double      lifetime_drift;
    double      rcut;
    double      rcut2;
    size_t      full_sib_off;
    size_t      full_next_off;
    size_t      full_tag_off;
};

struct GpuLetPackPlan {
    int active              = 0;
    int fast_plain_only     = 0;
    int ntask               = 0;
    int npart               = 0;
    int n_tasks             = 0;
    int tree_base           = 0;
    int max_nodes           = 0;
    int tree_particle_slots = 0;
    integertime ti_build       = 0;
    integertime lifetime_dti   = 0;
    double      lifetime_drift = 0.0;
    double      rcut           = 0.0;
    double      rcut2          = 0.0;
    int         is_first_step  = 0;
    size_t      full_sib_off   = (size_t) -1;
    size_t      full_next_off  = (size_t) -1;
    size_t      full_tag_off   = (size_t) -1;

    unsigned char             *d_leaf_kind         = NULL;
    struct LETCoverNode       *d_cover_nodes       = NULL;
    int                       *d_cover_off         = NULL;
    int                       *d_cover_maxdepth    = NULL;
    struct GpuLetPackTask     *d_tasks             = NULL;
    int                       *d_task_wcnt         = NULL;
    long long                 *d_task_pbytes       = NULL;
    int                       *d_task_woff         = NULL;
    long long                 *d_task_poff         = NULL;
    int                       *d_task_sub_end      = NULL;
    int                       *d_task_self_end     = NULL;
    long long                 *d_batch_koff        = NULL;
    long long                 *d_batch_poff        = NULL;
    long long                 *d_batch_raw_pad_pay = NULL;
    int                       *d_batch_pad_bytes   = NULL;
    int                       *d_win_tids          = NULL;
    int                        d_win_tids_cap      = 0;
    int                       *d_pass2_err         = NULL;
    struct GpuLetPackDevArgs  *d_dev_args          = NULL;
#if TREE_LEAF_BUCKET_SIZE > 1
    int                        n_buckets           = 0;
    int                       *d_head_to_bucket    = NULL;
    struct GpuLetBucketMeta   *d_bucket_meta       = NULL;
    struct GpuLetBucketEss    *d_bucket_ess        = NULL;
#endif

    std::vector<int>       send_count;
    std::vector<int>       send_units;
    std::vector<size_t>    send_payload_bytes;
    std::vector<long long> dest_raw_pay;
    std::vector<int>       dest_task_begin;
    std::vector<int>       dest_task_end;
    std::vector<int>       h_task_wcnt;
    std::vector<long long> h_task_pbytes;
    std::vector<int>       h_task_woff;
    std::vector<long long> h_task_poff;
    std::vector<unsigned char> h_task_spec;     /* per-task Pass-1 special_flags: 0 = Fast-Pass-2 eligible */
    std::vector<int>           h_win_tids;      /* pre-reserved to n_tasks: zero alloc per window */
    std::vector<int>           h_win_tids_tmp;  /* pre-reserved to n_tasks: O(N) bucket-sort scratch */
    std::vector<long long>     h_win_koff;      /* pre-sized to ntask: zero alloc per window */
    std::vector<long long>     h_win_poff;      /* pre-sized to ntask: zero alloc per window */
    std::vector<long long>     h_win_pad_pay;   /* pre-reserved to ntask: zero alloc per window */
    std::vector<int>           h_win_pad_n;     /* pre-reserved to ntask: zero alloc per window */
    std::vector<unsigned char> h_win_seen_peer; /* pre-sized to ntask: zero alloc per window */
};

static GpuLetPackPlan g_pack_plan;

static void let_pack_plan_free_dev_unfenced(GpuLetPackPlan &pl)
{
    auto rel = [](auto *&p) {
        if(p) { auto *q = p; p = NULL; gizmo_gpu_free_device_unfenced(q); }
    };
    rel(pl.d_dev_args);
    rel(pl.d_pass2_err);
    rel(pl.d_win_tids); pl.d_win_tids_cap = 0;
    rel(pl.d_batch_pad_bytes);
    rel(pl.d_batch_raw_pad_pay);
    rel(pl.d_batch_poff);
    rel(pl.d_batch_koff);
    rel(pl.d_task_self_end);
    rel(pl.d_task_sub_end);
    rel(pl.d_task_poff);
    rel(pl.d_task_woff);
    rel(pl.d_task_pbytes);
    rel(pl.d_task_wcnt);
    rel(pl.d_tasks);
    rel(pl.d_cover_maxdepth);
    rel(pl.d_cover_off);
    rel(pl.d_cover_nodes);
#if TREE_LEAF_BUCKET_SIZE > 1
    rel(pl.d_bucket_ess);
    rel(pl.d_bucket_meta);
    rel(pl.d_head_to_bucket);
    pl.n_buckets = 0;
#endif
    rel(pl.d_leaf_kind);
}

extern "C" void gpu_let_pack_release_plan(void)
{
    GpuLetPackPlan &pl = g_pack_plan;
    const bool any_dev = (pl.d_leaf_kind || pl.d_cover_nodes || pl.d_cover_off || pl.d_cover_maxdepth ||
                          pl.d_tasks || pl.d_task_wcnt || pl.d_task_pbytes ||
                          pl.d_task_woff || pl.d_task_poff || pl.d_task_sub_end || pl.d_task_self_end ||
                          pl.d_batch_koff || pl.d_batch_poff || pl.d_batch_raw_pad_pay ||
                          pl.d_batch_pad_bytes || pl.d_win_tids || pl.d_pass2_err || pl.d_dev_args
#if TREE_LEAF_BUCKET_SIZE > 1
                          || pl.d_head_to_bucket || pl.d_bucket_meta || pl.d_bucket_ess
#endif
                         );
    if(any_dev) {
        try {
            LetExSpace ex;
            ex.fence(g_lbl_let_pack_fence);
        } catch(...) {
            LetExSpace ex;
            let_dev_fence_recover(ex, g_lbl_let_pack_recover);
        }
        let_pack_plan_free_dev_unfenced(pl);
    }
    pl.active          = 0;
    pl.fast_plain_only = 0;
    pl.ntask           = 0;
    pl.npart           = 0;
    pl.n_tasks         = 0;
    pl.send_count.clear();
    pl.send_units.clear();
    pl.send_payload_bytes.clear();
    pl.dest_raw_pay.clear();
    pl.dest_task_begin.clear();
    pl.dest_task_end.clear();
    pl.h_task_wcnt.clear();
    pl.h_task_pbytes.clear();
    pl.h_task_woff.clear();
    pl.h_task_poff.clear();
    pl.h_task_spec.clear();
    pl.h_win_tids.clear();
    pl.h_win_tids_tmp.clear();
    pl.h_win_koff.clear();
    pl.h_win_poff.clear();
    pl.h_win_pad_pay.clear();
    pl.h_win_pad_n.clear();
    pl.h_win_seen_peer.clear();
}

extern "C" int gpu_let_pack_plan_active(void)
{
    return g_pack_plan.active ? 1 : 0;
}

/* Encodes work items [w_begin, w_end) of the launch's task list (d_win_tids or t_begin + wi).
 * FastPlainOnly=true is only ever handed tasks whose Pass-1 special_flags were 0, so its
 * error branches are unreachable for well-formed plans (kept as a hard consistency guard). */
template <bool FastPlainOnly>
static void let_gpu_dispatch_pass2_team(LetExSpace &ex, int w_begin, int w_end,
                                        const struct GpuLetPackDevArgs *da)
{
    using TeamPolicy     = Kokkos::TeamPolicy<LetExSpace>;
    using TeamMember     = typename TeamPolicy::member_type;
    using ScratchU32View = Kokkos::View<uint32_t *, typename LetExSpace::scratch_memory_space, LetUnmanaged>;

    if(w_end <= w_begin) {return;}
    const int n_teams = (w_end - w_begin - 1) / LET_GPU_WALK_TEAM_SIZE + 1;
    /* Single packed LDS allocation: 4 * 24 * 4 B (walk) + 64 * 2 B (uint16 BVH) = 512 B/lane
     * = 32,768 B exact per 64-lane team (fits 2 teams/CU on MI250X with zero alignment bloat). */
    constexpr size_t p2_u32_elems =
        (size_t)(4 * LET_GPU_PACK_STACK_DEPTH + LET_GPU_BVH_STACK_DEPTH / 2) * (size_t) LET_GPU_WALK_TEAM_SIZE;
    const size_t p2_scratch_bytes = ScratchU32View::shmem_size(p2_u32_elems);

    Kokkos::parallel_for(FastPlainOnly ? "gpu_let_pack_pass2_encode_fast" : "gpu_let_pack_pass2_encode_gen",
                         TeamPolicy(ex, n_teams, LET_GPU_WALK_TEAM_SIZE)
                             .set_scratch_size(0, Kokkos::PerTeam(p2_scratch_bytes)),
                         KOKKOS_LAMBDA(const TeamMember &team) {
        ScratchU32View s_all(team.team_scratch(0), p2_u32_elems);
        constexpr int walk_stride = LET_GPU_PACK_STACK_DEPTH * LET_GPU_WALK_TEAM_SIZE;
        int      * const s_node = (int *)      (s_all.data() + 0 * walk_stride);
        int      * const s_widx = (int *)      (s_all.data() + 1 * walk_stride);
        uint32_t * const s_prel =              (s_all.data() + 2 * walk_stride);
        uint32_t * const s_meta =              (s_all.data() + 3 * walk_stride);
        uint16_t * const s_bvh  = (uint16_t *) (s_all.data() + 4 * walk_stride);

        const int team_base = w_begin + team.league_rank() * LET_GPU_WALK_TEAM_SIZE;
        Kokkos::parallel_for(Kokkos::TeamThreadRange(team, LET_GPU_WALK_TEAM_SIZE), [&](const int lane) {
            const int wi = team_base + lane;
            if(wi >= w_end) {return;}
            const int tid = (da->d_win_tids != NULL) ? da->d_win_tids[wi] : (da->t_begin + wi);
            const struct GpuLetPackTask tk = da->d_tasks[tid];
            const int r = tk.dest_rank;

            const int sub_end = da->d_task_sub_end[tid];
            int cur_w = da->d_task_woff[tid];
            const int expect_w_end = cur_w + da->d_task_wcnt[tid];
            long long k_off = da->d_batch_koff[r] + (long long) cur_w;
            unsigned char * const pay_start = da->batch_pay + da->d_batch_poff[r] + da->d_task_poff[tid];
            const unsigned char * const expect_pay_end = pay_start + da->d_task_pbytes[tid];
            let_wire_writer wr = {pay_start};

            if(tk.task_kind == 1) {
                const int ck       = tk.node_abs - da->tree_base;
                const int self_end = da->d_task_self_end[tid];
                const int sib_wire = (self_end < sub_end) ? self_end : LET_WIRE_EXIT;
                const int has_desc = (self_end > cur_w + 1);
                const int next_w   = has_desc ? (cur_w + 1) : LET_WIRE_EXIT;
                const int ltag     = has_desc ? LET_LEAF_TAG_NODE : LET_LEAF_TAG_UNSHIPPABLE_SUBTREE;
                da->batch_kinds[k_off++] = (unsigned char) LET_WIRE_KIND_FULL;
                let_gpu_write_internal_full_direct(tk.node_abs, ck, da->soa, ltag, 0, sib_wire, next_w, wr);
                cur_w += 1;
                if(cur_w != expect_w_end || wr.p != expect_pay_end) {
                    Kokkos::atomic_max(da->d_pass2_err, 1);
                }
                return;
            }

            const int cov_begin = da->d_cover_off[r];
            const int cov_n     = da->d_cover_off[r + 1] - cov_begin;
            const int cov_depth = da->d_cover_maxdepth[r];
            const struct LETCoverNode *cov = da->d_cover_nodes + cov_begin;
            uint16_t * const bvh_lane = s_bvh + lane;

            s_node[lane] = tk.node_abs;
            s_widx[lane] = -1;
            s_prel[lane] = 0u;
            s_meta[lane] = let_pack_frame_meta(tk.opener_leaf, (int) tk.slot_begin, (int) tk.slot_end);
            int sp = 1;

            while(sp > 0) {
                const int top_idx = (sp - 1) * LET_GPU_WALK_TEAM_SIZE + lane;
                const int f_node  = s_node[top_idx];
                uint32_t  f_meta  = s_meta[top_idx];
                int       f_next  = let_frame_meta_next(f_meta);
                const int f_end   = let_frame_meta_end(f_meta);
                const int f_op    = let_frame_meta_opener(f_meta);

                const int *suns = da->soa.suns_backup + (long)(f_node - da->tree_base) * 8;
                int child = -1;
                while(f_next < f_end) {
                    const int s_val = suns[f_next++];
                    if(s_val >= 0) {child = s_val; break;}
                }
                s_meta[top_idx] = let_frame_meta_set_next(f_meta, f_next);

                if(child < 0) {
                    const int f_widx = s_widx[top_idx];
                    if(f_widx >= 0) {
                        unsigned char * const node_pay = pay_start + (size_t) s_prel[top_idx];
                        const int final_sib = (cur_w < sub_end) ? cur_w : LET_WIRE_EXIT;
                        memcpy(node_pay + da->full_sib_off, &final_sib, sizeof(int));
                        if(cur_w > f_widx + 1) {
                            const int final_next = f_widx + 1;
                            memcpy(node_pay + da->full_next_off, &final_next, sizeof(int));
                        } else {
                            const int tag = LET_LEAF_TAG_UNSHIPPABLE_SUBTREE;
                            memcpy(node_pay + da->full_tag_off, &tag, sizeof(int));
                        }
                    }
                    sp--;
                    continue;
                }

                if(child < da->tree_particle_slots) {
#if TREE_LEAF_BUCKET_SIZE > 1
                    if(da->d_head_to_bucket) {
                        const int b = da->d_head_to_bucket[child];
                        if(b >= 0 && da->d_bucket_meta[b].parent_abs == f_node) {
                            const struct GpuLetBucketEss be = da->d_bucket_ess[b];
                            const struct GpuLetBucketMeta bm = da->d_bucket_meta[b];
                            const double clen_d = (da->lifetime_dti > 0)
                                ? (be.len + TREE_NODE_WIDENING_DELTA(be.vmax, da->lifetime_drift))
                                : be.len;
                            const int cand_ess = let_cover_opens_dev_strided(
                                cov, cov_n, cov_depth,
                                be.cen[0], be.cen[1], be.cen[2],
                                be.s[0], be.s[1], be.s[2],
                                clen_d, be.mass, be.maxsoft, be.nsink,
                                da->rcut, da->rcut2, da->is_first_step, f_op, NULL,
                                bvh_lane, LET_GPU_WALK_TEAM_SIZE, LET_GPU_BVH_STACK_DEPTH);
                            if(!cand_ess) {
                                if constexpr (FastPlainOnly) {
                                    Kokkos::atomic_max(da->d_pass2_err, 1);
                                    return;
                                } else {
                                    const int sib = (cur_w + 1 < sub_end) ? (cur_w + 1) : LET_WIRE_EXIT;
                                    da->batch_kinds[k_off++] = (unsigned char) LET_WIRE_KIND_FULL;
                                    let_gpu_emit_bucket_closed_cold(
                                        bm.head_particle, bm.range_first, bm.count, da->sorted_idx,
                                        be.cen[0], be.cen[1], be.cen[2], be.len,
                                        da->Pp, da->Cp, da->pre_view, da->ti_build, sib, &wr.p);
                                    cur_w += 1;
                                }
                            } else {
                                for(int m = 0; m < bm.count; m++) {
                                    const int pm  = da->sorted_idx[bm.range_first + m];
                                    const int sib = (cur_w + 1 < sub_end) ? (cur_w + 1) : LET_WIRE_EXIT;
                                    const int lk  = (int) da->d_leaf_kind[pm];
                                    da->batch_kinds[k_off++] = (unsigned char) lk;
                                    if(lk == LET_WIRE_KIND_LEAF_PLAIN) {
                                        let_gpu_write_plain_leaf_direct(pm, da->Pp, da->Cp, sib, wr);
                                    } else {
                                        if constexpr (FastPlainOnly) {
                                            Kokkos::atomic_max(da->d_pass2_err, 1);
                                            return;
                                        } else {
                                            let_gpu_emit_nonplain_particle_cold(
                                                pm, lk, da->Pp, da->Cp, da->pre_view, da->ti_build, sib, &wr.p);
                                        }
                                    }
                                    cur_w += 1;
                                }
                            }
                            continue;
                        }
                    }
#endif
                    const int sib = (cur_w + 1 < sub_end) ? (cur_w + 1) : LET_WIRE_EXIT;
                    const int lk  = (int) da->d_leaf_kind[child];
                    da->batch_kinds[k_off++] = (unsigned char) lk;
                    if(lk == LET_WIRE_KIND_LEAF_PLAIN) {
                        let_gpu_write_plain_leaf_direct(child, da->Pp, da->Cp, sib, wr);
                    } else {
                        if constexpr (FastPlainOnly) {
                            Kokkos::atomic_max(da->d_pass2_err, 1);
                            return;
                        } else {
                            let_gpu_emit_nonplain_particle_cold(
                                child, lk, da->Pp, da->Cp, da->pre_view, da->ti_build, sib, &wr.p);
                        }
                    }
                    cur_w += 1;
                } else if(child >= da->tree_base && child < da->tree_base + da->max_nodes) {
                    const int ck = child - da->tree_base;
                    const unsigned int bf_raw = da->soa.bitflags[ck];
                    if(!(bf_raw & (1u << BITFLAG_MULTIPLEPARTICLES))) {
                        const int p   = da->soa.nextnode[ck];
                        const int sib = (cur_w + 1 < sub_end) ? (cur_w + 1) : LET_WIRE_EXIT;
                        if(p >= 0 && p < da->tree_particle_slots) {
                            if constexpr (FastPlainOnly) {
                                Kokkos::atomic_max(da->d_pass2_err, 1);
                                return;
                            } else {
                                const int lk = let_gpu_emit_singleton_internal_cold(
                                    child, ck, p, da->soa, da->Pp, da->ti_build, sib, &wr.p);
                                da->batch_kinds[k_off++] = (unsigned char) lk;
                                cur_w += 1;
                            }
                        } else {
                            da->batch_kinds[k_off++] = (unsigned char) LET_WIRE_KIND_FULL;
                            let_gpu_write_internal_full_direct(
                                child, ck, da->soa, LET_LEAF_TAG_UNSHIPPABLE_SUBTREE, 1, sib, LET_WIRE_EXIT, wr);
                            cur_w += 1;
                        }
                    } else {
                        const double len0  = (double) da->soa.len[ck];
                        const double len_d = (da->lifetime_dti > 0)
                            ? (len0 + TREE_NODE_WIDENING_DELTA((double) da->soa.vmax[ck], da->lifetime_drift))
                            : len0;
                        int nsink = 0;
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
                        nsink = da->soa.N_SINK[ck];
#endif
                        int child_opener = -1;
                        const int ess = let_cover_opens_dev_strided(
                            cov, cov_n, cov_depth,
                            (double) da->soa.center[ck][0], (double) da->soa.center[ck][1], (double) da->soa.center[ck][2],
                            (double) da->soa.s[ck][0], (double) da->soa.s[ck][1], (double) da->soa.s[ck][2],
                            len_d, (double) da->soa.mass[ck], (double) da->soa.maxsoft[ck], nsink,
                            da->rcut, da->rcut2, da->is_first_step, f_op, &child_opener,
                            bvh_lane, LET_GPU_WALK_TEAM_SIZE, LET_GPU_BVH_STACK_DEPTH);
                        if(!ess) {
                            const int sib = (cur_w + 1 < sub_end) ? (cur_w + 1) : LET_WIRE_EXIT;
                            da->batch_kinds[k_off++] = (unsigned char) LET_WIRE_KIND_FULL;
                            let_gpu_write_internal_full_direct(
                                child, ck, da->soa, LET_LEAF_TAG_TRUNCATED_AGGREGATE, 0, sib, LET_WIRE_EXIT, wr);
                            cur_w += 1;
                        } else {
                            const int w_u = cur_w;
                            const uint32_t prel_u = (uint32_t)(wr.p - pay_start);
                            da->batch_kinds[k_off++] = (unsigned char) LET_WIRE_KIND_FULL;
                            let_gpu_write_internal_full_direct(
                                child, ck, da->soa, LET_LEAF_TAG_NODE, 0, LET_WIRE_EXIT, LET_WIRE_EXIT, wr);
                            cur_w += 1;
                            if(sp >= LET_GPU_PACK_STACK_DEPTH) {
                                Kokkos::atomic_max(da->d_pass2_err, 1);
                                return;
                            }
                            const int push_idx = sp * LET_GPU_WALK_TEAM_SIZE + lane;
                            s_node[push_idx] = child;
                            s_widx[push_idx] = w_u;
                            s_prel[push_idx] = prel_u;
                            s_meta[push_idx] = let_pack_frame_meta(child_opener, 0, 8);
                            sp++;
                        }
                    }
                }
            }
            if(cur_w != expect_w_end || wr.p != expect_pay_end) {
                Kokkos::atomic_max(da->d_pass2_err, 1);
            }
        });
    });
}

/* Shared Pass-2 kernel launcher (Wave 4 zero-scratch LDS TeamPolicy + 1-pointer DevArgs +
 * FastPlainOnly specialization).  Always re-fetches live Tree SoA, particle arena, precompute
 * view, and sorted_idx so any intervening force_tree_grow_foreign_storage() is 100% safe. */
static int let_gpu_launch_pass2_kernel(LetExSpace &ex,
                                       const GpuLetPackPlan &pl,
                                       int t_begin, int n_work, int n_fast,
                                       const int *d_win_tids,
                                       unsigned char *batch_kinds,
                                       unsigned char *batch_pay)
{
    if(n_work <= 0) {return 1;}
    if(n_fast < 0 || n_fast > n_work) {return 0;}
    if(!pl.d_pass2_err || !pl.d_task_wcnt || !pl.d_task_pbytes || !pl.d_task_self_end || !pl.d_dev_args) {return 0;}
    GIZMO_GPU_ENSURE_ALL_FRESH();
    struct gpu_gravity_tree_soa_t *soa_ptr = gpu_gravity_tree_soa();
    if(!soa_ptr || !soa_ptr->center || !soa_ptr->len || !soa_ptr->s || !soa_ptr->mass ||
       !soa_ptr->maxsoft || !soa_ptr->bitflags || !soa_ptr->N_part || !soa_ptr->nextnode ||
       !soa_ptr->sibling || !soa_ptr->suns_backup || !soa_ptr->node_vs || !soa_ptr->vmax ||
       !soa_ptr->node_ti) {
        return 0;
    }
    const struct gpu_moment_refresh_precomputed_view_t pre_view = gpu_moment_refresh_precomputed_view();
#if defined(RT_USE_GRAVTREE) || defined(SINK_PHOTONMOMENTUM) || defined(COSMIC_RAY_SUBGRID_LEBRON)
    if(!pre_view.valid || pre_view.npart < pl.npart) {return 0;}
#endif
    gpu_particles_arena_set_site("gpu_let_pack_pass2");
    gpu_particles_arena_acquire(pl.npart, P, CellP);
    struct particle_data *Pp = gpu_particles_arena_P();
    struct gas_cell_data *Cp = gpu_particles_arena_CellP();
    if(pl.npart > 0 && !Pp) {return 0;}

#if TREE_LEAF_BUCKET_SIZE > 1
    const int *sorted_idx = NULL;
    if(pl.n_buckets > 0) {
        sorted_idx = gpu_topology_build_sorted_idx();
        if(!sorted_idx) {return 0;}
    }
#endif

    struct GpuLetPackDevArgs h_args;
    memset(&h_args, 0, sizeof(h_args));
    h_args.soa                 = *soa_ptr;
    h_args.pre_view            = pre_view;
    h_args.Pp                  = Pp;
    h_args.Cp                  = Cp;
    h_args.d_leaf_kind         = pl.d_leaf_kind;
    h_args.d_cover_nodes       = pl.d_cover_nodes;
    h_args.d_cover_off         = pl.d_cover_off;
    h_args.d_cover_maxdepth    = pl.d_cover_maxdepth;
    h_args.d_tasks             = pl.d_tasks;
    h_args.d_task_wcnt         = pl.d_task_wcnt;
    h_args.d_task_pbytes       = pl.d_task_pbytes;
    h_args.d_task_woff         = pl.d_task_woff;
    h_args.d_task_poff         = pl.d_task_poff;
    h_args.d_task_sub_end      = pl.d_task_sub_end;
    h_args.d_task_self_end     = pl.d_task_self_end;
    h_args.d_batch_koff        = pl.d_batch_koff;
    h_args.d_batch_poff        = pl.d_batch_poff;
    h_args.d_win_tids          = d_win_tids;
    h_args.batch_kinds         = batch_kinds;
    h_args.batch_pay           = batch_pay;
    h_args.d_pass2_err         = pl.d_pass2_err;
#if TREE_LEAF_BUCKET_SIZE > 1
    h_args.sorted_idx          = sorted_idx;
    h_args.d_head_to_bucket    = pl.d_head_to_bucket;
    h_args.d_bucket_meta       = pl.d_bucket_meta;
    h_args.d_bucket_ess        = pl.d_bucket_ess;
#endif
    h_args.n_work              = n_work;
    h_args.t_begin             = t_begin;
    h_args.npart               = pl.npart;
    h_args.tree_base           = pl.tree_base;
    h_args.max_nodes           = pl.max_nodes;
    h_args.tree_particle_slots = pl.tree_particle_slots;
    h_args.is_first_step       = pl.is_first_step;
    h_args.ti_build            = pl.ti_build;
    h_args.lifetime_dti        = pl.lifetime_dti;
    h_args.lifetime_drift      = pl.lifetime_drift;
    h_args.rcut                = pl.rcut;
    h_args.rcut2               = pl.rcut2;
    h_args.full_sib_off        = pl.full_sib_off;
    h_args.full_next_off       = pl.full_next_off;
    h_args.full_tag_off        = pl.full_tag_off;

    Kokkos::deep_copy(ex, Kokkos::View<int *, LetDevSpace, LetUnmanaged>(pl.d_pass2_err, 1), 0);
    Kokkos::deep_copy(ex,
                      Kokkos::View<struct GpuLetPackDevArgs *, LetDevSpace, LetUnmanaged>(pl.d_dev_args, 1),
                      Kokkos::View<const struct GpuLetPackDevArgs *, Kokkos::HostSpace, LetUnmanaged>(&h_args, 1));
    /* Fence before h_args goes out of scope so H2D copy finishes before stack unwind! */
    ex.fence(g_lbl_let_pack_fence);

    /* Per-task split: work items [0, n_fast) are Fast-Pass-2 eligible (Pass-1 special_flags == 0,
     * zero-scratch kernel); only [n_fast, n_work) pay for the general kernel.  Each task writes a
     * disjoint, precomputed byte range, so the split never changes wire bytes or order. */
    let_gpu_dispatch_pass2_team<true>(ex, 0, n_fast, pl.d_dev_args);
    let_gpu_dispatch_pass2_team<false>(ex, n_fast, n_work, pl.d_dev_args);
    return 1;
}

extern "C" int gpu_let_pack_pass1_prepare(const struct LETCoverNode *cover_nodes,
                                          const int *cover_off,
                                          const int *cover_max_depth,
                                          const unsigned char *dest_has_cover,
                                          const int *own_topleaves, int n_own,
                                          double rcut, double rcut2, int is_first_step,
                                          size_t *send_payload_bytes,
                                          int *send_count,
                                          int *send_units,
                                          struct LETSubtreeHeader **send_hdr_per_rank,
                                          int *send_hdr_count,
                                          struct GpuLetPackStats *stats_out,
                                          const char **decline_reason_out)
{
    auto set_reason = [&](const char *msg) {
        if(decline_reason_out) {*decline_reason_out = msg;}
    };
    set_reason(NULL);
    gpu_let_pack_release_plan();

    const int ntask = NTask;
    auto clear_host_meta = [&]() {
        for(int r = 0; r < ntask; r++) {
            if(send_hdr_per_rank[r]) {free(send_hdr_per_rank[r]); send_hdr_per_rank[r] = NULL;}
            send_payload_bytes[r] = 0;
            send_count[r]         = 0;
            send_units[r]         = 0;
            send_hdr_count[r]     = 0;
        }
    };

    if(stats_out) {
        memset(stats_out, 0, sizeof(*stats_out));
        stats_out->malformed_singleton_first = -1;
        stats_out->kicked_records_first      = -1;
    }
    if(gizmo_gpu_default_space_is_host()) {set_reason("host_backend"); return 0;}
    if(!cover_off || !cover_max_depth || !dest_has_cover) {set_reason("null_cover_args"); return 0;}
    if(n_own <= 0 || ntask <= 1) {
        clear_host_meta();
        try {
            std::vector<int>       sc((size_t) ntask, 0);
            std::vector<int>       su((size_t) ntask, 0);
            std::vector<size_t>    sp((size_t) ntask, 0);
            std::vector<long long> rp((size_t) ntask, 0);
            std::vector<int>       tb((size_t) ntask, 0);
            std::vector<int>       te((size_t) ntask, 0);
            g_pack_plan.ntask   = ntask;
            g_pack_plan.n_tasks = 0;
            g_pack_plan.send_count.swap(sc);
            g_pack_plan.send_units.swap(su);
            g_pack_plan.send_payload_bytes.swap(sp);
            g_pack_plan.dest_raw_pay.swap(rp);
            g_pack_plan.dest_task_begin.swap(tb);
            g_pack_plan.dest_task_end.swap(te);
            g_pack_plan.active  = 1;
        } catch(const std::bad_alloc &) {
            gpu_let_pack_release_plan();
            set_reason("empty_plan_bad_alloc");
            return 0;
        }
        return 1;
    }

    const int npart = NumPart;
    if(gpu_topology_build_slot_map_active() || gpu_topology_build_particle_topleaf_full_npart() != npart) {
        set_reason("subset_or_no_gpu_topo");
        return 0;
    }

    struct gpu_gravity_tree_soa_t *soa_ptr = gpu_gravity_tree_soa();
    if(!soa_ptr || !soa_ptr->center || !soa_ptr->len || !soa_ptr->s || !soa_ptr->mass ||
       !soa_ptr->maxsoft || !soa_ptr->bitflags || !soa_ptr->N_part || !soa_ptr->nextnode ||
       !soa_ptr->sibling || !soa_ptr->suns_backup || !soa_ptr->node_vs || !soa_ptr->vmax ||
       !soa_ptr->node_ti || !soa_ptr->nextnode_aux ||
       soa_ptr->nextnode_aux_size < All.TreeParticleSlots ||
       Numnodestree <= 0 || gpu_gravity_tree_capacity() < Numnodestree) {
        set_reason("soa_incomplete");
        return 0;
    }

    const struct gpu_moment_refresh_precomputed_view_t pre_view = gpu_moment_refresh_precomputed_view();
#if defined(RT_USE_GRAVTREE) || defined(SINK_PHOTONMOMENTUM) || defined(COSMIC_RAY_SUBGRID_LEBRON)
    if(!pre_view.valid || pre_view.npart < npart) {set_reason("precompute_invalid"); return 0;}
#endif
    (void) pre_view;   /* read only by the non-scalar leaf-kind path */

    if(gpu_peano_walk_acquire() != 0) {set_reason("peano_acquire_fail"); return 0;}
    const int *dni = gpu_peano_walk_domain_node_index();
    if(!dni) {set_reason("dni_null"); return 0;}

    gpu_particles_arena_set_site("gpu_let_pack_pass1_prepare");
    gpu_particles_arena_acquire(npart, P, CellP);
    struct particle_data *Pp = gpu_particles_arena_P();
    struct gas_cell_data *Cp = gpu_particles_arena_CellP();
    if(npart > 0 && !Pp) {set_reason("particles_arena_null"); return 0;}

    const int me                  = ThisTask;
    const int tree_base           = All.TreeNodeIndexBase;
    const int max_nodes           = MaxNodes;
    const int max_foreign_nodes   = MaxForeignNodes;
    const int n_nodes             = Numnodestree;
    const int tree_particle_slots = All.TreeParticleSlots;
    const integertime ti_build    = (integertime) All.Ti_Current;
    const integertime lifetime_dti   = tree_lifetime_dti();
    const double      lifetime_drift = tree_lifetime_drift();
    const int total_cover_nodes   = cover_off[ntask];
    for(int r = 0; r < ntask; r++) {
        if(r != me && dest_has_cover[r]) {
            const int r_cov_n = cover_off[r + 1] - cover_off[r];
            if(r_cov_n >= LET_GPU_MAX_RANK_COVER_NODES) {
                set_reason("rank_cover_nodes_ge_u16");
                return 0;
            }
            if(cover_max_depth[r] >= LET_GPU_BVH_STACK_DEPTH - 2) {
                set_reason("cover_depth_ge_limit");
                return 0;
            }
        }
    }

    const long long n_pairs_ll = (long long) ntask * (long long) n_own;
    if(n_pairs_ll <= 0 || n_pairs_ll > (long long) INT_MAX) {set_reason("n_pairs_overflow"); return 0;}
    const int n_pairs = (int) n_pairs_ll;

    struct let_wire_kind_sizes ks = {{0, 0, 0, 0, 0}};
    ks.bytes[LET_WIRE_KIND_FULL]       = (int) let_wire_record_bytes(LET_WIRE_KIND_FULL);
    ks.bytes[LET_WIRE_KIND_LEAF]       = (int) let_wire_record_bytes(LET_WIRE_KIND_LEAF);
    ks.bytes[LET_WIRE_KIND_LEAF_PLAIN] = (int) let_wire_record_bytes(LET_WIRE_KIND_LEAF_PLAIN);
    ks.bytes[LET_WIRE_KIND_LEAF_RT]    = (int) let_wire_record_bytes(LET_WIRE_KIND_LEAF_RT);
    size_t full_sib_off = (size_t) -1, full_next_off = (size_t) -1, full_tag_off = (size_t) -1;
    let_wire_full_patch_offsets(&full_sib_off, &full_next_off, &full_tag_off);
    if(ks.bytes[LET_WIRE_KIND_FULL] <= 0 ||
       full_sib_off  + sizeof(int) > (size_t) ks.bytes[LET_WIRE_KIND_FULL] ||
       full_next_off + sizeof(int) > (size_t) ks.bytes[LET_WIRE_KIND_FULL] ||
       full_tag_off  + sizeof(int) > (size_t) ks.bytes[LET_WIRE_KIND_FULL]) {
        set_reason("patch_offsets_invalid");
        return 0;
    }

#if TREE_LEAF_BUCKET_SIZE > 1
    int n_buckets = 0, sorted_npart = 0;
    const struct LeafChainRecord *leaf_chain = NULL;
    const int *sorted_idx = NULL;
    if(gpu_topology_build_had_multi_particle_leaves()) {
        leaf_chain = gpu_topology_build_leaf_chain(&n_buckets, &sorted_npart);
        sorted_idx = gpu_topology_build_sorted_idx();
        if(!leaf_chain || !sorted_idx || n_buckets <= 0 || sorted_npart <= 0) {
            set_reason("leaf_chain_missing");
            return 0;
        }
    }
#endif

    {
        size_t est_hbm = (size_t)((npart > 0) ? npart : 1)
                       + (size_t)((total_cover_nodes > 0) ? total_cover_nodes : 1) * sizeof(struct LETCoverNode)
                       + (size_t)(ntask + 1) * sizeof(int) * 2ULL
                       + (size_t) ntask
                       + (size_t) n_own * sizeof(int)
                       + (size_t) n_pairs * (1ULL + sizeof(int));
#if TREE_LEAF_BUCKET_SIZE > 1
        if(n_buckets > 0) {
            est_hbm += (size_t)((tree_particle_slots > 0) ? tree_particle_slots : 1) * sizeof(int)
                     + (size_t) n_buckets * (sizeof(struct GpuLetBucketMeta) + sizeof(struct GpuLetBucketEss));
        }
#endif
        if(!gizmo_device_has_room(est_hbm, LET_GPU_HBM_FRACTION)) {set_reason("hbm_preflight_stage1"); return 0;}
    }

    const struct gpu_gravity_tree_soa_t soa = *soa_ptr;

    /* Pass-1-only temporary device buffers (always freed before returning). */
    unsigned char         *d_dest_has_cover = NULL;
    int                   *d_own_topleaves  = NULL;
    unsigned char         *d_pair_ess       = NULL;
    int                   *d_pair_opener    = NULL;
    struct GpuLetEssPair  *d_ess_pairs      = NULL;
    int64_t               *d_split_off      = NULL;
    int                   *d_split_flag     = NULL;
    int                   *d_split_opener   = NULL;
    int                   *d_split_any      = NULL;
    struct GpuLetPackTask *d_tasks_next     = NULL;
    int                   *d_task_order     = NULL;
    uint32_t              *d_task_skey      = NULL;
    unsigned char         *d_task_spec      = NULL;
    struct GpuLetPackTally *d_p1_tally      = NULL;

    /* Retained Pass-2 device buffers (moved into g_pack_plan on success). */
    unsigned char             *d_leaf_kind         = NULL;
    struct LETCoverNode       *d_cover_nodes       = NULL;
    int                       *d_cover_off         = NULL;
    int                       *d_cover_maxdepth    = NULL;
    struct GpuLetPackTask     *d_tasks             = NULL;
    int                       *d_task_wcnt         = NULL;
    long long                 *d_task_pbytes       = NULL;
    int                       *d_task_woff         = NULL;
    long long                 *d_task_poff         = NULL;
    int                       *d_task_sub_end      = NULL;
    int                       *d_task_self_end     = NULL;
    long long                 *d_batch_koff        = NULL;
    long long                 *d_batch_poff        = NULL;
    long long                 *d_batch_raw_pad_pay = NULL;
    int                       *d_batch_pad_bytes   = NULL;
    int                       *d_win_tids          = NULL;
    int                       *d_pass2_err         = NULL;
    struct GpuLetPackDevArgs  *d_dev_args          = NULL;
#if TREE_LEAF_BUCKET_SIZE > 1
    int                    *d_head_to_bucket    = NULL;
    struct GpuLetBucketMeta *d_bucket_meta      = NULL;
    struct GpuLetBucketEss  *d_bucket_ess       = NULL;
#endif

    /* Host staging vectors declared OUTSIDE try so catch fences before destruction. */
    std::vector<struct GpuLetEssPair>  h_ess_pairs;
    std::vector<struct GpuLetPackTask> h_tasks;
    std::vector<int>                   h_task_wcnt;
    std::vector<long long>             h_task_pbytes;
    std::vector<unsigned char>         h_task_spec;
    std::vector<int>                   h_task_woff;
    std::vector<long long>             h_task_poff;
    std::vector<int>                   h_task_sub_end;
    std::vector<int>                   h_task_self_end;
    struct GpuLetPackTally             p1_tally;
    struct GpuLetPackDevArgs           h_p1_args;
    int                                h_split_any = 0;

    auto free_pass1_only = [&]() {
        auto rel = [](auto *&p) {
            if(p) { auto *q = p; p = NULL; gizmo_gpu_free_device_unfenced(q); }
        };
        rel(d_p1_tally);
        rel(d_task_skey);
        rel(d_task_spec);
        rel(d_task_order);
        rel(d_tasks_next);
        rel(d_split_any);
        rel(d_split_opener);
        rel(d_split_flag);
        rel(d_split_off);
        rel(d_ess_pairs);
        rel(d_pair_opener);
        rel(d_pair_ess);
        rel(d_own_topleaves);
        rel(d_dest_has_cover);
    };
    auto free_all_dev = [&]() {
        free_pass1_only();
        auto rel = [](auto *&p) {
            if(p) { auto *q = p; p = NULL; gizmo_gpu_free_device_unfenced(q); }
        };
        rel(d_dev_args);
        rel(d_pass2_err);
        rel(d_win_tids);
        rel(d_batch_pad_bytes);
        rel(d_batch_raw_pad_pay);
        rel(d_batch_poff);
        rel(d_batch_koff);
        rel(d_task_self_end);
        rel(d_task_sub_end);
        rel(d_task_poff);
        rel(d_task_woff);
        rel(d_task_pbytes);
        rel(d_task_wcnt);
        rel(d_tasks);
        rel(d_cover_maxdepth);
        rel(d_cover_off);
        rel(d_cover_nodes);
#if TREE_LEAF_BUCKET_SIZE > 1
        rel(d_bucket_ess);
        rel(d_bucket_meta);
        rel(d_head_to_bucket);
#endif
        rel(d_leaf_kind);
    };

    using TeamPolicy     = Kokkos::TeamPolicy<LetExSpace>;
    using TeamMember     = typename TeamPolicy::member_type;
    using ScratchU16View = Kokkos::View<uint16_t *, typename LetExSpace::scratch_memory_space, LetUnmanaged>;
    using ScratchU32View = Kokkos::View<uint32_t *, typename LetExSpace::scratch_memory_space, LetUnmanaged>;

    LetExSpace ex;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();

        /* Stage 1: O(NumPart) particle wire-kind pre-pass (1 B/part). */
        const int n_leaf_alloc = (npart > 0) ? npart : 1;
        d_leaf_kind = (unsigned char *) gizmo_gpu_alloc_device((size_t) n_leaf_alloc, "let_pack_leaf_kind");
        if(!d_leaf_kind || gizmo_controlled_stop_local_reason() != NULL) {
            free_all_dev();
            set_reason("alloc_leaf_kind");
            return 0;
        }
        if(npart > 0) {
            Kokkos::parallel_for("gpu_let_pack_leaf_kinds",
                                 Kokkos::RangePolicy<LetExSpace>(ex, 0, npart),
                                 KOKKOS_LAMBDA(const int p) {
#ifdef LET_GPU_SCALAR_LEAF_KIND
                d_leaf_kind[p] = (unsigned char) let_gpu_classify_particle_leaf_scalar(p, Pp);
#else
                struct LETNodeWire w;
                let_gpu_emit_particle_leaf(p, Pp, Cp, pre_view, ti_build, LET_WIRE_EXIT, &w);
                const Vec3<MyFloat> raw_v = {(MyFloat) Pp[p].Vel[0], (MyFloat) Pp[p].Vel[1], (MyFloat) Pp[p].Vel[2]};
                d_leaf_kind[p] = (unsigned char) let_wire_classify_leaf_ex(&w, ti_build, raw_v, 1);
#endif
            });
        }

        /* Stage 2: TREE_LEAF_BUCKET_SIZE > 1 compact bucket pre-pass. */
#if TREE_LEAF_BUCKET_SIZE > 1
        if(n_buckets > 0) {
            const int h2b_len = (tree_particle_slots > 0) ? tree_particle_slots : 1;
            d_head_to_bucket = (int *) gizmo_gpu_alloc_device((size_t) h2b_len * sizeof(int), "let_pack_h2b");
            if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_pack_fence); free_all_dev(); set_reason("alloc_h2b"); return 0;}
            d_bucket_meta = (struct GpuLetBucketMeta *) gizmo_gpu_alloc_device(
                (size_t) n_buckets * sizeof(struct GpuLetBucketMeta), "let_pack_bmeta");
            if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_pack_fence); free_all_dev(); set_reason("alloc_bmeta"); return 0;}
            d_bucket_ess = (struct GpuLetBucketEss *) gizmo_gpu_alloc_device(
                (size_t) n_buckets * sizeof(struct GpuLetBucketEss), "let_pack_bess");
            if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_pack_fence); free_all_dev(); set_reason("alloc_bess"); return 0;}
            if(!d_head_to_bucket || !d_bucket_meta || !d_bucket_ess) {
                ex.fence(g_lbl_let_pack_fence);
                free_all_dev();
                set_reason("alloc_bucket_null");
                return 0;
            }

            Kokkos::parallel_for("gpu_let_pack_h2b_init",
                                 Kokkos::RangePolicy<LetExSpace>(ex, 0, h2b_len),
                                 KOKKOS_LAMBDA(const int p) { d_head_to_bucket[p] = -1; });

            const int *aux      = soa.nextnode_aux;
            const int  aux_size = soa.nextnode_aux_size;
            int bucket_bad = 0;
            Kokkos::parallel_reduce("gpu_let_pack_bucket_agg",
                                    Kokkos::RangePolicy<LetExSpace>(ex, 0, n_buckets),
                                    KOKKOS_LAMBDA(const int b, int &bad_acc) {
                const struct LeafChainRecord rec = leaf_chain[b];
                if(rec.count < 2 || rec.range_first < 0 || rec.range_first + rec.count > sorted_npart) {
                    bad_acc += 1;
                    return;
                }
                const int psoa = rec.parent_abs - tree_base;
                if(psoa < 0 || psoa >= n_nodes) {bad_acc += 1; return;}
                const int head = sorted_idx[rec.range_first];
                if(head < 0 || head >= tree_particle_slots || head >= npart) {bad_acc += 1; return;}

                const int *suns = soa.suns_backup + (long) psoa * 8;
                int slot = -1;
                for(int s = 0; s < 8; s++) {if(suns[s] == head) {slot = s; break;}}
                if(slot < 0) {bad_acc += 1; return;}

                const int expected_boundary = let_sun_expected_boundary(suns, slot + 1, soa.sibling[psoa]);
                int tail = head;
                for(int m = 0; m < rec.count; m++) {
                    const int pm = sorted_idx[rec.range_first + m];
                    if(pm < 0 || pm >= tree_particle_slots || pm >= npart || pm >= aux_size) {
                        bad_acc += 1;
                        return;
                    }
                    if(m + 1 < rec.count) {
                        const int pm_next = sorted_idx[rec.range_first + m + 1];
                        if(aux[pm] != pm_next) {bad_acc += 1; return;}
                    } else {
                        if(aux[pm] != expected_boundary) {bad_acc += 1; return;}
                        tail = pm;
                    }
                }

                const double plen = (double) soa.len[psoa];
                const double off  = 0.25 * plen;
                double cen[3];
                cen[0] = (double) soa.center[psoa][0] + ((slot & 1) ? off : -off);
                cen[1] = (double) soa.center[psoa][1] + ((slot & 2) ? off : -off);
                cen[2] = (double) soa.center[psoa][2] + ((slot & 4) ? off : -off);
                int inside = 1;
                for(int m = 0; m < rec.count && inside; m++) {
                    const int pm = sorted_idx[rec.range_first + m];
                    Vec3<double> sep = {(double) Pp[pm].Pos[0] - cen[0],
                                        (double) Pp[pm].Pos[1] - cen[1],
                                        (double) Pp[pm].Pos[2] - cen[2]};
                    nearest_xyz(sep, -1);
                    if(fabs(sep[0]) > off || fabs(sep[1]) > off || fabs(sep[2]) > off) {inside = 0;}
                }
                double blen = 0.5 * plen;
                if(!inside) {
                    cen[0] = (double) soa.center[psoa][0];
                    cen[1] = (double) soa.center[psoa][1];
                    cen[2] = (double) soa.center[psoa][2];
                    blen   = plen;
                }

                struct GpuLetBucketEss ess;
                let_gpu_bucket_ess_scalar(rec.range_first, rec.count, sorted_idx,
                                          cen[0], cen[1], cen[2], blen, Pp, Cp, &ess);
                d_bucket_ess[b] = ess;

                int obytes = 0, oplain = 0, ort = 0, ocomp = 0, ofull = 0;
                for(int m = 0; m < rec.count; m++) {
                    const int pm = sorted_idx[rec.range_first + m];
                    const int pk = (int) d_leaf_kind[pm];
                    obytes += ks.bytes[pk];
                    if(pk == LET_WIRE_KIND_LEAF_PLAIN)   {oplain++;}
                    else if(pk == LET_WIRE_KIND_LEAF_RT) {ort++;}
                    else if(pk == LET_WIRE_KIND_LEAF)    {ocomp++;}
                    else                                 {ofull++;}
                }

                struct GpuLetBucketMeta meta;
                meta.parent_abs    = rec.parent_abs;
                meta.range_first   = rec.range_first;
                meta.count         = rec.count;
                meta.head_particle = head;
                meta.tail_particle = tail;
                meta.open_bytes    = obytes;
                meta.open_plain    = oplain;
                meta.open_rt       = ort;
                meta.open_compact  = ocomp;
                meta.open_full     = ofull;
                d_bucket_meta[b]   = meta;
                d_head_to_bucket[head] = b;
            }, Kokkos::Sum<int>(bucket_bad));
            ex.fence(g_lbl_let_pack_fence);
            const int bkt_err = gizmo_gpu_check_last_error("gpu_let_pack_bucket_agg", n_buckets);
            if(bkt_err != 0 || bucket_bad > 0) {
                free_all_dev();
                set_reason(bkt_err != 0 ? "bucket_agg_gpu_err" : "bucket_chain_mismatch");
                return 0;
            }
        }
#endif

        /* Stage 3: Upload cover BVHs + flat (R, own_k) essentiality. */
        const int cov_alloc = (total_cover_nodes > 0) ? total_cover_nodes : 1;
        d_cover_nodes    = (struct LETCoverNode *) gizmo_gpu_alloc_device((size_t) cov_alloc * sizeof(struct LETCoverNode), "let_pack_cov_nodes");
        if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_pack_fence); free_all_dev(); set_reason("alloc_cov"); return 0;}
        d_cover_off      = (int *) gizmo_gpu_alloc_device((size_t)(ntask + 1) * sizeof(int), "let_pack_cov_off");
        if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_pack_fence); free_all_dev(); set_reason("alloc_cov"); return 0;}
        d_cover_maxdepth = (int *) gizmo_gpu_alloc_device((size_t) ntask * sizeof(int), "let_pack_cov_depth");
        if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_pack_fence); free_all_dev(); set_reason("alloc_cov"); return 0;}
        d_dest_has_cover = (unsigned char *) gizmo_gpu_alloc_device((size_t) ntask, "let_pack_has_cov");
        if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_pack_fence); free_all_dev(); set_reason("alloc_cov"); return 0;}
        d_own_topleaves  = (int *) gizmo_gpu_alloc_device((size_t) n_own * sizeof(int), "let_pack_own_tl");
        if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_pack_fence); free_all_dev(); set_reason("alloc_cov"); return 0;}
        d_pair_ess       = (unsigned char *) gizmo_gpu_alloc_device((size_t) n_pairs, "let_pack_pair_ess");
        if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_pack_fence); free_all_dev(); set_reason("alloc_cov"); return 0;}
        d_pair_opener    = (int *) gizmo_gpu_alloc_device((size_t) n_pairs * sizeof(int), "let_pack_pair_op");
        if(gizmo_controlled_stop_local_reason() != NULL) {ex.fence(g_lbl_let_pack_fence); free_all_dev(); set_reason("alloc_cov"); return 0;}
        if(!d_cover_nodes || !d_cover_off || !d_cover_maxdepth || !d_dest_has_cover ||
           !d_own_topleaves || !d_pair_ess || !d_pair_opener) {
            ex.fence(g_lbl_let_pack_fence);
            free_all_dev();
            set_reason("alloc_cov_null");
            return 0;
        }

        if(total_cover_nodes > 0 && cover_nodes) {
            Kokkos::deep_copy(ex,
                              Kokkos::View<struct LETCoverNode *, LetDevSpace, LetUnmanaged>(d_cover_nodes, (size_t) total_cover_nodes),
                              Kokkos::View<const struct LETCoverNode *, Kokkos::HostSpace, LetUnmanaged>(cover_nodes, (size_t) total_cover_nodes));
        }
        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, LetDevSpace, LetUnmanaged>(d_cover_off, (size_t)(ntask + 1)),
                          Kokkos::View<const int *, Kokkos::HostSpace, LetUnmanaged>(cover_off, (size_t)(ntask + 1)));
        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, LetDevSpace, LetUnmanaged>(d_cover_maxdepth, (size_t) ntask),
                          Kokkos::View<const int *, Kokkos::HostSpace, LetUnmanaged>(cover_max_depth, (size_t) ntask));
        Kokkos::deep_copy(ex,
                          Kokkos::View<unsigned char *, LetDevSpace, LetUnmanaged>(d_dest_has_cover, (size_t) ntask),
                          Kokkos::View<const unsigned char *, Kokkos::HostSpace, LetUnmanaged>(dest_has_cover, (size_t) ntask));
        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, LetDevSpace, LetUnmanaged>(d_own_topleaves, (size_t) n_own),
                          Kokkos::View<const int *, Kokkos::HostSpace, LetUnmanaged>(own_topleaves, (size_t) n_own));

        /* Zero-private-scratch essentiality: per-lane uint16 BVH stack lives in team LDS (lane-strided,
         * bank-conflict-free), exactly as in split evaluation / Pass 1 / Pass 2. */
        int n_ess = 0;
        {
            const size_t ess_bvh_bytes = ScratchU16View::shmem_size(LET_GPU_BVH_STACK_DEPTH * LET_GPU_WALK_TEAM_SIZE);
            const int n_ess_teams = (n_pairs - 1) / LET_GPU_WALK_TEAM_SIZE + 1;
            Kokkos::parallel_reduce("gpu_let_pack_ess_pairs",
                                    TeamPolicy(ex, n_ess_teams, LET_GPU_WALK_TEAM_SIZE)
                                        .set_scratch_size(0, Kokkos::PerTeam(ess_bvh_bytes)),
                                    KOKKOS_LAMBDA(const TeamMember &team, int &cnt) {
                ScratchU16View s_bvh(team.team_scratch(0), LET_GPU_BVH_STACK_DEPTH * LET_GPU_WALK_TEAM_SIZE);
                const int team_base = team.league_rank() * LET_GPU_WALK_TEAM_SIZE;
                int team_cnt = 0;
                Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team, LET_GPU_WALK_TEAM_SIZE), [&](const int lane, int &lcnt) {
                    const int idx = team_base + lane;
                    if(idx >= n_pairs) {return;}
                    const int r     = idx / n_own;
                    const int own_k = idx - r * n_own;
                    if(r == me || !d_dest_has_cover[r]) {
                        d_pair_ess[idx]    = 0;
                        d_pair_opener[idx] = -1;
                        return;
                    }
                    const int tl = d_own_topleaves[own_k];
                    const int no = dni[tl];
                    const int k  = no - tree_base;
                    if(no < tree_base || no >= tree_base + max_nodes || k < 0 || k >= n_nodes) {
                        d_pair_ess[idx]    = 0;
                        d_pair_opener[idx] = -1;
                        return;
                    }
                    int opener = -1;
                    int ess = 1;
#ifndef SUBFIND
                    if((soa.bitflags[k] & (1u << BITFLAG_MULTIPLEPARTICLES)) && (double) soa.mass[k] > 0.0) {
                        const int cov_begin = d_cover_off[r];
                        const int cov_n     = d_cover_off[r + 1] - cov_begin;
                        const double len0   = (double) soa.len[k];
                        const double len_d  = (lifetime_dti > 0)
                            ? (len0 + TREE_NODE_WIDENING_DELTA((double) soa.vmax[k], lifetime_drift))
                            : len0;
                        int nsink = 0;
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
                        nsink = soa.N_SINK[k];
#endif
                        ess = let_cover_opens_dev_strided(
                            d_cover_nodes + cov_begin, cov_n, d_cover_maxdepth[r],
                            (double) soa.center[k][0], (double) soa.center[k][1], (double) soa.center[k][2],
                            (double) soa.s[k][0], (double) soa.s[k][1], (double) soa.s[k][2],
                            len_d, (double) soa.mass[k], (double) soa.maxsoft[k], nsink,
                            rcut, rcut2, is_first_step, -1, &opener,
                            s_bvh.data() + lane, LET_GPU_WALK_TEAM_SIZE, LET_GPU_BVH_STACK_DEPTH);
                    }
#endif
                    d_pair_ess[idx]    = (unsigned char) (ess ? 1 : 0);
                    d_pair_opener[idx] = opener;
                    if(ess) {lcnt++;}
                }, team_cnt);
                Kokkos::single(Kokkos::PerTeam(team), [&]() {cnt += team_cnt;});
            }, n_ess);
        }
        ex.fence(g_lbl_let_pack_fence);
        if(gizmo_gpu_check_last_error("gpu_let_pack_ess_pairs", n_pairs) != 0) {
            free_all_dev();
            set_reason("ess_pairs_gpu_err");
            return 0;
        }
        if(n_ess <= 0) {
            clear_host_meta();
            free_all_dev();
            std::vector<int>       sc((size_t) ntask, 0);
            std::vector<int>       su((size_t) ntask, 0);
            std::vector<size_t>    sp((size_t) ntask, 0);
            std::vector<long long> rp((size_t) ntask, 0);
            std::vector<int>       tb((size_t) ntask, 0);
            std::vector<int>       te((size_t) ntask, 0);
            g_pack_plan.ntask   = ntask;
            g_pack_plan.n_tasks = 0;
            g_pack_plan.send_count.swap(sc);
            g_pack_plan.send_units.swap(su);
            g_pack_plan.send_payload_bytes.swap(sp);
            g_pack_plan.dest_raw_pay.swap(rp);
            g_pack_plan.dest_task_begin.swap(tb);
            g_pack_plan.dest_task_end.swap(te);
            g_pack_plan.active  = 1;
            return 1;
        }

        const size_t ess_hbm = (size_t) n_ess * sizeof(struct GpuLetEssPair)
                             + (size_t)(n_ess + 1) * sizeof(int64_t);
        if(!gizmo_device_has_room(ess_hbm, LET_GPU_HBM_FRACTION)) {
            free_all_dev();
            set_reason("hbm_ess_list");
            return 0;
        }
        d_ess_pairs = (struct GpuLetEssPair *) gizmo_gpu_alloc_device((size_t) n_ess * sizeof(struct GpuLetEssPair), "let_pack_ess_list");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_all_dev(); set_reason("alloc_ess_list"); return 0;}
        d_split_off = (int64_t *) gizmo_gpu_alloc_device((size_t)(n_ess + 1) * sizeof(int64_t), "let_pack_ess_toff");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_all_dev(); set_reason("alloc_ess_toff"); return 0;}
        if(!d_ess_pairs || !d_split_off) {
            free_all_dev();
            set_reason("alloc_ess_null");
            return 0;
        }

        Kokkos::parallel_scan("gpu_let_pack_ess_compact",
                              Kokkos::RangePolicy<LetExSpace>(ex, 0, n_pairs),
                              KOKKOS_LAMBDA(const int idx, int &pos, const bool is_final) {
            const int take = (int) d_pair_ess[idx];
            if(is_final && take) {
                const int r     = idx / n_own;
                const int own_k = idx - r * n_own;
                struct GpuLetEssPair ep;
                ep.dest_rank   = r;
                ep.own_k       = own_k;
                ep.topleaf_no  = dni[d_own_topleaves[own_k]];
                ep.opener_leaf = d_pair_opener[idx];
                d_ess_pairs[pos] = ep;
            }
            pos += take;
        });

        /* Stage 3b: Topleaf expansion (N_part > LET_GPU_HEAVY_SPLIT_NPART) + up to 3 levels of
         * recursive internal-node splitting in strict DFS preorder. */
        int64_t n_tasks_ll = 0;
        Kokkos::parallel_scan("gpu_let_pack_task_count",
                              Kokkos::RangePolicy<LetExSpace>(ex, 0, n_ess),
                              KOKKOS_LAMBDA(const int e, int64_t &off, const bool is_final) {
            const int k = d_ess_pairs[e].topleaf_no - tree_base;
            int64_t nt = 1;
            if(soa.N_part[k] > LET_GPU_HEAVY_SPLIT_NPART) {
                const int *suns = soa.suns_backup + (long) k * 8;
                const int tl_first = let_node_first_sun(suns);
                if(tl_first >= 0 && soa.nextnode[k] == tl_first) {
                    int ns = 0;
                    for(int s = 0; s < 8; s++) {if(suns[s] >= 0) {ns++;}}
                    if(ns >= 2) {nt = (int64_t) ns;}
                }
            }
            if(is_final) {
                d_split_off[e] = off;
                if(e == n_ess - 1) {d_split_off[n_ess] = off + nt;}
            }
            off += nt;
        }, n_tasks_ll);
        ex.fence(g_lbl_let_pack_fence);
        const int tcnt_err = gizmo_gpu_check_last_error("gpu_let_pack_task_count", n_ess);
        if(tcnt_err != 0 || n_tasks_ll <= 0 || n_tasks_ll > (int64_t) INT_MAX) {
            free_all_dev();
            set_reason(tcnt_err != 0 ? "task_count_gpu_err" : "n_tasks_overflow");
            return 0;
        }
        int n_tasks = (int) n_tasks_ll;

        gizmo_gpu_free_device_unfenced(d_pair_ess);       d_pair_ess       = NULL;
        gizmo_gpu_free_device_unfenced(d_pair_opener);    d_pair_opener    = NULL;
        gizmo_gpu_free_device_unfenced(d_own_topleaves);  d_own_topleaves  = NULL;
        gizmo_gpu_free_device_unfenced(d_dest_has_cover); d_dest_has_cover = NULL;

        if(!gizmo_device_has_room((size_t) n_tasks * sizeof(struct GpuLetPackTask), LET_GPU_HBM_FRACTION)) {
            free_all_dev();
            set_reason("hbm_tasks_r0");
            return 0;
        }
        d_tasks = (struct GpuLetPackTask *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(struct GpuLetPackTask), "let_pack_tasks");
        if(!d_tasks || gizmo_controlled_stop_local_reason() != NULL) {
            free_all_dev();
            set_reason("alloc_tasks_r0");
            return 0;
        }

        Kokkos::parallel_for("gpu_let_pack_task_expand",
                             Kokkos::RangePolicy<LetExSpace>(ex, 0, n_ess),
                             KOKKOS_LAMBDA(const int e) {
            const struct GpuLetEssPair ep = d_ess_pairs[e];
            const int t0 = (int) d_split_off[e];
            const int nt = (int)(d_split_off[e + 1] - d_split_off[e]);
            const int k  = ep.topleaf_no - tree_base;
            if(nt <= 1) {
                const long np = soa.N_part[k];
                struct GpuLetPackTask tk;
                tk.dest_rank   = ep.dest_rank;
                tk.ess_idx     = e;
                tk.node_abs    = ep.topleaf_no;
                tk.opener_leaf = ep.opener_leaf;
                tk.est_npart   = (np > (long) INT_MAX) ? INT_MAX : ((np > 1) ? (int) np : 1);
                tk.slot_begin  = 0;
                tk.slot_end    = 8;
                tk.task_kind   = 0;
                tk.split_depth = 0;
                d_tasks[t0]    = tk;
            } else {
                const int *suns = soa.suns_backup + (long) k * 8;
                int out_i = t0;
                for(int s = 0; s < 8; s++) {
                    if(suns[s] >= 0) {
                        struct GpuLetPackTask tk;
                        tk.dest_rank   = ep.dest_rank;
                        tk.ess_idx     = e;
                        tk.node_abs    = ep.topleaf_no;
                        tk.opener_leaf = ep.opener_leaf;
                        tk.est_npart   = let_gpu_est_child_npart(
                            suns[s], soa, tree_base, max_nodes, n_nodes, tree_particle_slots
#if TREE_LEAF_BUCKET_SIZE > 1
                            , d_head_to_bucket, d_bucket_meta, ep.topleaf_no
#endif
                        );
                        tk.slot_begin  = (uint8_t) s;
                        tk.slot_end    = (uint8_t)(s + 1);
                        tk.task_kind   = 0;
                        tk.split_depth = 0;
                        d_tasks[out_i++] = tk;
                    }
                }
            }
        });
        ex.fence(g_lbl_let_pack_fence);
        gizmo_gpu_free_device_unfenced(d_split_off); d_split_off = NULL;

        /* Multi-level recursive internal-node splitting (up to LET_GPU_MAX_SPLIT_ROUNDS levels). */
        d_split_any = (int *) gizmo_gpu_alloc_device(sizeof(int), "let_pack_split_any");
        if(gizmo_controlled_stop_local_reason() != NULL) {
            free_all_dev();
            set_reason("split_alloc_stop");
            return 0;
        }
        if(d_split_any) {
            const size_t split_bvh_bytes =
                ScratchU16View::shmem_size(LET_GPU_BVH_STACK_DEPTH * LET_GPU_WALK_TEAM_SIZE);
            for(int sround = 0; sround < LET_GPU_MAX_SPLIT_ROUNDS; sround++) {
                if(n_tasks >= LET_GPU_MAX_SPLIT_TASKS) {break;}
                const size_t split_scratch_hbm = (size_t) n_tasks * (2ULL * sizeof(int))
                                               + (size_t)(n_tasks + 1) * sizeof(int64_t);
                if(!gizmo_device_has_room(split_scratch_hbm, LET_GPU_HBM_FRACTION)) {break;}

                d_split_flag   = (int *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(int), "let_pack_sflag");
                d_split_opener = (int *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(int), "let_pack_sop");
                d_split_off    = (int64_t *) gizmo_gpu_alloc_device((size_t)(n_tasks + 1) * sizeof(int64_t), "let_pack_soff");
                if(gizmo_controlled_stop_local_reason() != NULL) {
                    free_all_dev();
                    set_reason("split_alloc_stop");
                    return 0;
                }
                if(!d_split_flag || !d_split_opener || !d_split_off) {
                    if(d_split_off)    {gizmo_gpu_free_device_unfenced(d_split_off);    d_split_off    = NULL;}
                    if(d_split_opener) {gizmo_gpu_free_device_unfenced(d_split_opener); d_split_opener = NULL;}
                    if(d_split_flag)   {gizmo_gpu_free_device_unfenced(d_split_flag);   d_split_flag   = NULL;}
                    break;
                }

                Kokkos::deep_copy(ex, Kokkos::View<int *, LetDevSpace, LetUnmanaged>(d_split_any, 1), 0);
                const int n_eval_teams = (n_tasks - 1) / LET_GPU_WALK_TEAM_SIZE + 1;
                Kokkos::parallel_for("gpu_let_pack_split_eval",
                                     TeamPolicy(ex, n_eval_teams, LET_GPU_WALK_TEAM_SIZE)
                                         .set_scratch_size(0, Kokkos::PerTeam(split_bvh_bytes)),
                                     KOKKOS_LAMBDA(const TeamMember &team) {
                    ScratchU16View s_bvh(team.team_scratch(0), LET_GPU_BVH_STACK_DEPTH * LET_GPU_WALK_TEAM_SIZE);
                    const int team_base = team.league_rank() * LET_GPU_WALK_TEAM_SIZE;
                    Kokkos::parallel_for(Kokkos::TeamThreadRange(team, LET_GPU_WALK_TEAM_SIZE), [&](const int lane) {
                        const int t = team_base + lane;
                        if(t >= n_tasks) {return;}
                        d_split_flag[t]   = 0;
                        d_split_opener[t] = -1;

                        const struct GpuLetPackTask tk = d_tasks[t];
                        if(tk.task_kind != 0 || (int) tk.slot_end != (int) tk.slot_begin + 1 ||
                           tk.est_npart <= LET_GPU_HEAVY_SPLIT_NPART) {return;}
                        const int p_soa = tk.node_abs - tree_base;
                        const int *p_suns = soa.suns_backup + (long) p_soa * 8;
                        const int child = p_suns[(int) tk.slot_begin];
                        if(child < tree_base || child >= tree_base + max_nodes) {return;}
                        const int ck = child - tree_base;
                        if(ck < 0 || ck >= n_nodes) {return;}
                        const int exp_bnd = let_sun_expected_boundary(p_suns, (int) tk.slot_begin + 1, soa.sibling[p_soa]);
                        if(soa.sibling[ck] != exp_bnd) {return;}
                        if(!(soa.bitflags[ck] & (1u << BITFLAG_MULTIPLEPARTICLES))) {return;}
                        if(soa.N_part[ck] <= LET_GPU_HEAVY_SPLIT_NPART) {return;}

                        const int *c_suns = soa.suns_backup + (long) ck * 8;
                        const int c_first = let_node_first_sun(c_suns);
                        if(c_first < 0 || soa.nextnode[ck] != c_first) {return;}
                        int ns = 0;
                        for(int s = 0; s < 8; s++) {if(c_suns[s] >= 0) {ns++;}}
                        if(ns < 2) {return;}

                        const int r         = tk.dest_rank;
                        const int cov_begin = d_cover_off[r];
                        const int cov_n     = d_cover_off[r + 1] - cov_begin;
                        const int cov_depth = d_cover_maxdepth[r];
                        const double len0   = (double) soa.len[ck];
                        const double len_d  = (lifetime_dti > 0)
                            ? (len0 + TREE_NODE_WIDENING_DELTA((double) soa.vmax[ck], lifetime_drift))
                            : len0;
                        int nsink = 0;
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
                        nsink = soa.N_SINK[ck];
#endif
                        int child_opener = -1;
                        const int ess = let_cover_opens_dev_strided(
                            d_cover_nodes + cov_begin, cov_n, cov_depth,
                            (double) soa.center[ck][0], (double) soa.center[ck][1], (double) soa.center[ck][2],
                            (double) soa.s[ck][0], (double) soa.s[ck][1], (double) soa.s[ck][2],
                            len_d, (double) soa.mass[ck], (double) soa.maxsoft[ck], nsink,
                            rcut, rcut2, is_first_step, tk.opener_leaf, &child_opener,
                            s_bvh.data() + lane, LET_GPU_WALK_TEAM_SIZE, LET_GPU_BVH_STACK_DEPTH);
                        if(ess) {
                            d_split_flag[t]   = ns;
                            d_split_opener[t] = child_opener;
                            Kokkos::atomic_max(d_split_any, 1);
                        }
                    });
                });

                h_split_any = 0;
                Kokkos::deep_copy(ex,
                                  Kokkos::View<int *, Kokkos::HostSpace, LetUnmanaged>(&h_split_any, 1),
                                  Kokkos::View<const int *, LetDevSpace, LetUnmanaged>(d_split_any, 1));
                ex.fence(g_lbl_let_pack_fence);
                if(gizmo_gpu_check_last_error("gpu_let_pack_split_eval", n_tasks) != 0) {
                    free_all_dev();
                    set_reason("split_eval_gpu_err");
                    return 0;
                }
                if(h_split_any == 0) {
                    gizmo_gpu_free_device_unfenced(d_split_off);    d_split_off    = NULL;
                    gizmo_gpu_free_device_unfenced(d_split_opener); d_split_opener = NULL;
                    gizmo_gpu_free_device_unfenced(d_split_flag);   d_split_flag   = NULL;
                    break;
                }

                int64_t next_n_tasks_ll = 0;
                Kokkos::parallel_scan("gpu_let_pack_split_scan",
                                      Kokkos::RangePolicy<LetExSpace>(ex, 0, n_tasks),
                                      KOKKOS_LAMBDA(const int t, int64_t &off, const bool is_final) {
                    const int sf = d_split_flag[t];
                    const int64_t nt = (sf > 0) ? (int64_t)(1 + sf) : 1LL;
                    if(is_final) {
                        d_split_off[t] = off;
                        if(t == n_tasks - 1) {d_split_off[n_tasks] = off + nt;}
                    }
                    off += nt;
                }, next_n_tasks_ll);
                ex.fence(g_lbl_let_pack_fence);
                if(gizmo_gpu_check_last_error("gpu_let_pack_split_scan", n_tasks) != 0) {
                    free_all_dev();
                    set_reason("split_scan_gpu_err");
                    return 0;
                }
                if(next_n_tasks_ll <= (int64_t) n_tasks ||
                   next_n_tasks_ll > (int64_t) LET_GPU_MAX_SPLIT_TASKS ||
                   !gizmo_device_has_room((size_t) next_n_tasks_ll * sizeof(struct GpuLetPackTask), LET_GPU_HBM_FRACTION)) {
                    gizmo_gpu_free_device_unfenced(d_split_off);    d_split_off    = NULL;
                    gizmo_gpu_free_device_unfenced(d_split_opener); d_split_opener = NULL;
                    gizmo_gpu_free_device_unfenced(d_split_flag);   d_split_flag   = NULL;
                    break;
                }

                const int next_n_tasks = (int) next_n_tasks_ll;
                d_tasks_next = (struct GpuLetPackTask *) gizmo_gpu_alloc_device(
                    (size_t) next_n_tasks * sizeof(struct GpuLetPackTask), "let_pack_tasks_next");
                if(gizmo_controlled_stop_local_reason() != NULL) {
                    free_all_dev();
                    set_reason("split_alloc_stop");
                    return 0;
                }
                if(!d_tasks_next) {
                    gizmo_gpu_free_device_unfenced(d_split_off);    d_split_off    = NULL;
                    gizmo_gpu_free_device_unfenced(d_split_opener); d_split_opener = NULL;
                    gizmo_gpu_free_device_unfenced(d_split_flag);   d_split_flag   = NULL;
                    break;
                }

                Kokkos::parallel_for("gpu_let_pack_split_expand",
                                     Kokkos::RangePolicy<LetExSpace>(ex, 0, n_tasks),
                                     KOKKOS_LAMBDA(const int t) {
                    const struct GpuLetPackTask tk = d_tasks[t];
                    const int o0 = (int) d_split_off[t];
                    const int sf = d_split_flag[t];
                    if(sf <= 0) {
                        d_tasks_next[o0] = tk;
                    } else {
                        const int *p_suns = soa.suns_backup + (long)(tk.node_abs - tree_base) * 8;
                        const int child   = p_suns[(int) tk.slot_begin];
                        const int ck      = child - tree_base;
                        const int cop     = d_split_opener[t];

                        struct GpuLetPackTask hdr;
                        hdr.dest_rank   = tk.dest_rank;
                        hdr.ess_idx     = tk.ess_idx;
                        hdr.node_abs    = child;
                        hdr.opener_leaf = cop;
                        hdr.est_npart   = 1;
                        hdr.slot_begin  = 0;
                        hdr.slot_end    = 0;
                        hdr.task_kind   = 1;
                        hdr.split_depth = tk.split_depth;
                        d_tasks_next[o0] = hdr;

                        const int *c_suns = soa.suns_backup + (long) ck * 8;
                        int out_i = o0 + 1;
                        for(int cs = 0; cs < 8; cs++) {
                            if(c_suns[cs] >= 0) {
                                struct GpuLetPackTask ct;
                                ct.dest_rank   = tk.dest_rank;
                                ct.ess_idx     = tk.ess_idx;
                                ct.node_abs    = child;
                                ct.opener_leaf = cop;
                                ct.est_npart   = let_gpu_est_child_npart(
                                    c_suns[cs], soa, tree_base, max_nodes, n_nodes, tree_particle_slots
#if TREE_LEAF_BUCKET_SIZE > 1
                                    , d_head_to_bucket, d_bucket_meta, child
#endif
                                );
                                ct.slot_begin  = (uint8_t) cs;
                                ct.slot_end    = (uint8_t)(cs + 1);
                                ct.task_kind   = 0;
                                ct.split_depth = (uint8_t)(tk.split_depth + 1);
                                d_tasks_next[out_i++] = ct;
                            }
                        }
                    }
                });
                ex.fence(g_lbl_let_pack_fence);
                if(gizmo_gpu_check_last_error("gpu_let_pack_split_expand", n_tasks) != 0) {
                    free_all_dev();
                    set_reason("split_expand_gpu_err");
                    return 0;
                }

                gizmo_gpu_free_device_unfenced(d_tasks);        d_tasks        = d_tasks_next; d_tasks_next = NULL;
                gizmo_gpu_free_device_unfenced(d_split_off);    d_split_off    = NULL;
                gizmo_gpu_free_device_unfenced(d_split_opener); d_split_opener = NULL;
                gizmo_gpu_free_device_unfenced(d_split_flag);   d_split_flag   = NULL;
                n_tasks = next_n_tasks;
            }
        }
        if(d_split_any) {gizmo_gpu_free_device_unfenced(d_split_any); d_split_any = NULL;}

        /* Allocate Pass-1 outputs + descending-work dispatch order. */
        const size_t p1_work_hbm = (size_t) n_tasks * (2ULL * sizeof(int) + sizeof(long long) + sizeof(uint32_t) + 1ULL)
                                 + sizeof(struct GpuLetPackTally);
        if(!gizmo_device_has_room(p1_work_hbm, LET_GPU_HBM_FRACTION)) {
            free_all_dev();
            set_reason("hbm_tasks");
            return 0;
        }
        d_task_wcnt   = (int *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(int), "let_pack_twcnt");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_all_dev(); set_reason("alloc_twcnt"); return 0;}
        d_task_pbytes = (long long *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(long long), "let_pack_tpbytes");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_all_dev(); set_reason("alloc_tpbytes"); return 0;}
        d_task_order  = (int *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(int), "let_pack_tord");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_all_dev(); set_reason("alloc_tord"); return 0;}
        d_task_skey   = (uint32_t *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(uint32_t), "let_pack_tskey");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_all_dev(); set_reason("alloc_tskey"); return 0;}
        d_task_spec   = (unsigned char *) gizmo_gpu_alloc_device((size_t) n_tasks, "let_pack_tspec");
        if(gizmo_controlled_stop_local_reason() != NULL) {free_all_dev(); set_reason("alloc_tspec"); return 0;}
        d_p1_tally    = (struct GpuLetPackTally *) gizmo_gpu_alloc_device(sizeof(struct GpuLetPackTally), "let_pack_p1tally");
        d_dev_args    = (struct GpuLetPackDevArgs *) gizmo_gpu_alloc_device(sizeof(struct GpuLetPackDevArgs), "let_pack_dargs");
        if(!d_task_wcnt || !d_task_pbytes || !d_task_order || !d_task_skey || !d_task_spec || !d_p1_tally || !d_dev_args ||
           gizmo_controlled_stop_local_reason() != NULL) {
            free_all_dev();
            set_reason("alloc_tasks_null");
            return 0;
        }

        Kokkos::parallel_for("gpu_let_pack_work_order_init",
                             Kokkos::RangePolicy<LetExSpace>(ex, 0, n_tasks),
                             KOKKOS_LAMBDA(const int t) {
            const int np = d_tasks[t].est_npart;
            d_task_order[t] = t;
            d_task_skey[t]  = UINT32_MAX - (uint32_t)((np > 0) ? np : 0);
        });
        {
            Kokkos::View<uint32_t *, LetDevSpace, LetUnmanaged> skey_v(d_task_skey,  (size_t) n_tasks);
            Kokkos::View<int *,      LetDevSpace, LetUnmanaged> ord_v (d_task_order, (size_t) n_tasks);
            Kokkos::Experimental::sort_by_key(ex, skey_v, ord_v);
        }

        /* Stage 4: Pass 1 -- Zero-scratch LDS TeamPolicy count + 1-pointer DevArgs. */
        memset(&p1_tally, 0, sizeof(p1_tally));
        p1_tally.malformed_singleton_first = INT_MAX;
        p1_tally.kicked_records_first      = INT_MAX;
        Kokkos::deep_copy(ex,
                          Kokkos::View<struct GpuLetPackTally *, LetDevSpace, LetUnmanaged>(d_p1_tally, 1),
                          Kokkos::View<const struct GpuLetPackTally *, Kokkos::HostSpace, LetUnmanaged>(&p1_tally, 1));

        memset(&h_p1_args, 0, sizeof(h_p1_args));
        h_p1_args.soa                 = soa;
        h_p1_args.ks                  = ks;
        h_p1_args.Pp                  = Pp;
        h_p1_args.Cp                  = Cp;
        h_p1_args.d_leaf_kind         = d_leaf_kind;
        h_p1_args.d_cover_nodes       = d_cover_nodes;
        h_p1_args.d_cover_off         = d_cover_off;
        h_p1_args.d_cover_maxdepth    = d_cover_maxdepth;
        h_p1_args.d_tasks             = d_tasks;
        h_p1_args.d_task_order        = d_task_order;
        h_p1_args.d_task_wcnt         = d_task_wcnt;
        h_p1_args.d_task_pbytes       = d_task_pbytes;
        h_p1_args.d_task_spec         = d_task_spec;
        h_p1_args.d_p1_tally          = d_p1_tally;
#if TREE_LEAF_BUCKET_SIZE > 1
        h_p1_args.sorted_idx          = sorted_idx;
        h_p1_args.d_head_to_bucket    = d_head_to_bucket;
        h_p1_args.d_bucket_meta       = d_bucket_meta;
        h_p1_args.d_bucket_ess        = d_bucket_ess;
#endif
        h_p1_args.n_work              = n_tasks;
        h_p1_args.npart               = npart;
        h_p1_args.n_nodes             = n_nodes;
        h_p1_args.tree_base           = tree_base;
        h_p1_args.max_nodes           = max_nodes;
        h_p1_args.max_foreign_nodes   = max_foreign_nodes;
        h_p1_args.tree_particle_slots = tree_particle_slots;
        h_p1_args.is_first_step       = is_first_step;
        h_p1_args.ti_build            = ti_build;
        h_p1_args.lifetime_dti        = lifetime_dti;
        h_p1_args.lifetime_drift      = lifetime_drift;
        h_p1_args.rcut                = rcut;
        h_p1_args.rcut2               = rcut2;
        Kokkos::deep_copy(ex,
                          Kokkos::View<struct GpuLetPackDevArgs *, LetDevSpace, LetUnmanaged>(d_dev_args, 1),
                          Kokkos::View<const struct GpuLetPackDevArgs *, Kokkos::HostSpace, LetUnmanaged>(&h_p1_args, 1));

        const struct GpuLetPackDevArgs *da = d_dev_args;
        const int n_p1_teams = (n_tasks - 1) / LET_GPU_WALK_TEAM_SIZE + 1;
        /* Single packed LDS allocation: 2 * 24 * 4 B (walk) + 64 * 2 B (uint16 BVH) = 320 B/lane
         * = 20,480 B exact per 64-lane team (fits 3 teams/CU on MI250X). */
        constexpr size_t p1_u32_elems =
            (size_t)(2 * LET_GPU_PACK_STACK_DEPTH + LET_GPU_BVH_STACK_DEPTH / 2) * (size_t) LET_GPU_WALK_TEAM_SIZE;
        const size_t p1_scratch_bytes = ScratchU32View::shmem_size(p1_u32_elems);

        Kokkos::parallel_for("gpu_let_pack_pass1_count",
                             TeamPolicy(ex, n_p1_teams, LET_GPU_WALK_TEAM_SIZE)
                                 .set_scratch_size(0, Kokkos::PerTeam(p1_scratch_bytes)),
                             KOKKOS_LAMBDA(const TeamMember &team) {
            ScratchU32View s_all(team.team_scratch(0), p1_u32_elems);
            constexpr int walk_stride = LET_GPU_PACK_STACK_DEPTH * LET_GPU_WALK_TEAM_SIZE;
            int      * const s_node = (int *)      (s_all.data() + 0 * walk_stride);
            uint32_t * const s_meta =              (s_all.data() + 1 * walk_stride);
            uint16_t * const s_bvh  = (uint16_t *) (s_all.data() + 2 * walk_stride);

            const int team_base = team.league_rank() * LET_GPU_WALK_TEAM_SIZE;
            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, LET_GPU_WALK_TEAM_SIZE), [&](const int lane) {
                int l_plain = 0, l_rt = 0, l_compact = 0, l_full = 0;
                int l_mal = 0, l_kick = 0;
                int l_mal_first = INT_MAX, l_kick_first = INT_MAX;
                int l_abort = 0, l_spec = 0;

                const int wi = team_base + lane;
                if(wi < da->n_work) {
                    const int tid = da->d_task_order[wi];
                    const struct GpuLetPackTask tk = da->d_tasks[tid];

                    if(tk.task_kind == 1) {
                        const int ck = tk.node_abs - da->tree_base;
                        if(da->soa.bitflags[ck] & (1u << BITFLAG_NODEHASBEENKICKED)) {
                            l_kick++;
                            if(tk.node_abs < l_kick_first) {l_kick_first = tk.node_abs;}
                        }
                        da->d_task_wcnt[tid]   = 1;
                        da->d_task_pbytes[tid] = (long long) da->ks.bytes[LET_WIRE_KIND_FULL];
                        da->d_task_spec[tid]   = 0;
                    } else {
                        const int r         = tk.dest_rank;
                        const int cov_begin = da->d_cover_off[r];
                        const int cov_n     = da->d_cover_off[r + 1] - cov_begin;
                        const int cov_depth = da->d_cover_maxdepth[r];
                        const struct LETCoverNode *cov = da->d_cover_nodes + cov_begin;
                        uint16_t * const bvh_lane = s_bvh + lane;
                        const int *aux      = da->soa.nextnode_aux;
                        const int  aux_size = da->soa.nextnode_aux_size;

                        {
                            const int root_k = tk.node_abs - da->tree_base;
                            const int root_first = let_node_first_sun(da->soa.suns_backup + (long) root_k * 8);
                            if(root_first >= 0) {
                                if(da->soa.nextnode[root_k] != root_first) {l_abort = 1;}
                            } else {
                                if(da->soa.nextnode[root_k] >= 0 && da->soa.nextnode[root_k] != da->soa.sibling[root_k]) {
                                    l_abort = 1;
                                }
                            }
                        }

                        int       wcnt   = 0;
                        long long pbytes = 0;

                        if(!l_abort) {
                            s_node[lane] = tk.node_abs;
                            s_meta[lane] = let_pack_frame_meta(tk.opener_leaf, (int) tk.slot_begin, (int) tk.slot_end);
                            int sp = 1;

                            while(sp > 0) {
                                const int top_idx = (sp - 1) * LET_GPU_WALK_TEAM_SIZE + lane;
                                const int f_node  = s_node[top_idx];
                                uint32_t  f_meta  = s_meta[top_idx];
                                int       f_next  = let_frame_meta_next(f_meta);
                                const int f_end   = let_frame_meta_end(f_meta);
                                const int f_op    = let_frame_meta_opener(f_meta);

                                const int f_soa = f_node - da->tree_base;
                                const int *suns = da->soa.suns_backup + (long) f_soa * 8;
                                int child = -1;
                                int child_slot = -1;
                                while(f_next < f_end) {
                                    const int s_idx = f_next++;
                                    const int s_val = suns[s_idx];
                                    if(s_val >= 0) {child = s_val; child_slot = s_idx; break;}
                                }
                                s_meta[top_idx] = let_frame_meta_set_next(f_meta, f_next);

                                if(child < 0) {
                                    sp--;
                                    continue;
                                }

                                const int expected_boundary = let_sun_expected_boundary(suns, child_slot + 1, da->soa.sibling[f_soa]);

                                if(child < da->tree_particle_slots) {
#if TREE_LEAF_BUCKET_SIZE > 1
                                    if(da->d_head_to_bucket) {
                                        const int b = da->d_head_to_bucket[child];
                                        if(b >= 0 && da->d_bucket_meta[b].parent_abs == f_node) {
                                            const struct GpuLetBucketMeta bm = da->d_bucket_meta[b];
                                            if(bm.tail_particle < 0 || bm.tail_particle >= aux_size ||
                                               aux[bm.tail_particle] != expected_boundary) {
                                                l_abort = 1;
                                                break;
                                            }
                                            const struct GpuLetBucketEss be = da->d_bucket_ess[b];
                                            const double clen_d = (da->lifetime_dti > 0)
                                                ? (be.len + TREE_NODE_WIDENING_DELTA(be.vmax, da->lifetime_drift))
                                                : be.len;
                                            const int cand_ess = let_cover_opens_dev_strided(
                                                cov, cov_n, cov_depth,
                                                be.cen[0], be.cen[1], be.cen[2],
                                                be.s[0], be.s[1], be.s[2],
                                                clen_d, be.mass, be.maxsoft, be.nsink,
                                                da->rcut, da->rcut2, da->is_first_step, f_op, NULL,
                                                bvh_lane, LET_GPU_WALK_TEAM_SIZE, LET_GPU_BVH_STACK_DEPTH);
                                            if(!cand_ess) {
                                                wcnt   += 1;
                                                pbytes += da->ks.bytes[LET_WIRE_KIND_FULL];
                                                l_spec |= 4;
                                            } else {
                                                wcnt      += bm.count;
                                                pbytes    += bm.open_bytes;
                                                l_plain   += bm.open_plain;
                                                l_rt      += bm.open_rt;
                                                l_compact += bm.open_compact;
                                                l_full    += bm.open_full;
                                                if(bm.open_rt || bm.open_compact || bm.open_full) {l_spec |= 1;}
                                            }
                                            continue;
                                        }
                                    }
#endif
                                    if(child >= da->npart || child >= aux_size || aux[child] != expected_boundary) {
                                        l_abort = 1;
                                        break;
                                    }
                                    const int lk = (int) da->d_leaf_kind[child];
                                    wcnt   += 1;
                                    pbytes += da->ks.bytes[lk];
                                    if(lk == LET_WIRE_KIND_LEAF_PLAIN)   {l_plain++;}
                                    else {
                                        l_spec |= 1;
                                        if(lk == LET_WIRE_KIND_LEAF_RT)   {l_rt++;}
                                        else if(lk == LET_WIRE_KIND_LEAF) {l_compact++;}
                                        else                              {l_full++;}
                                    }
                                } else if(child < da->tree_base) {
                                    l_abort = 1;
                                    break;
                                } else if(child < da->tree_base + da->max_nodes) {
                                    const int ck = child - da->tree_base;
                                    if(ck < 0 || ck >= da->n_nodes) {l_abort = 1; break;}
                                    if(da->soa.sibling[ck] != expected_boundary) {l_abort = 1; break;}
                                    const unsigned int bf_raw = da->soa.bitflags[ck];
                                    if(bf_raw & (1u << BITFLAG_NODEHASBEENKICKED)) {
                                        l_kick++;
                                        if(child < l_kick_first) {l_kick_first = child;}
                                    }
                                    if(!(bf_raw & (1u << BITFLAG_MULTIPLEPARTICLES))) {
                                        const int p = da->soa.nextnode[ck];
                                        if(p >= 0 && p < da->tree_particle_slots) {
                                            if(p >= da->npart) {l_abort = 1; break;}
                                            l_spec |= 2;
                                            const int lk = let_gpu_classify_singleton_internal_scalar(
                                                ck, p, da->soa, da->Pp, da->ti_build);
                                            wcnt   += 1;
                                            pbytes += da->ks.bytes[lk];
                                            if(lk == LET_WIRE_KIND_LEAF_PLAIN)   {l_plain++;}
                                            else if(lk == LET_WIRE_KIND_LEAF_RT) {l_rt++;}
                                            else if(lk == LET_WIRE_KIND_LEAF)    {l_compact++;}
                                            else                                 {l_full++;}
                                        } else {
                                            l_mal++;
                                            if(child < l_mal_first) {l_mal_first = child;}
                                            wcnt   += 1;
                                            pbytes += da->ks.bytes[LET_WIRE_KIND_FULL];
                                        }
                                    } else {
                                        const double len0  = (double) da->soa.len[ck];
                                        const double len_d = (da->lifetime_dti > 0)
                                            ? (len0 + TREE_NODE_WIDENING_DELTA((double) da->soa.vmax[ck], da->lifetime_drift))
                                            : len0;
                                        int nsink = 0;
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
                                        nsink = da->soa.N_SINK[ck];
#endif
                                        int child_opener = -1;
                                        const int ess = let_cover_opens_dev_strided(
                                            cov, cov_n, cov_depth,
                                            (double) da->soa.center[ck][0], (double) da->soa.center[ck][1], (double) da->soa.center[ck][2],
                                            (double) da->soa.s[ck][0], (double) da->soa.s[ck][1], (double) da->soa.s[ck][2],
                                            len_d, (double) da->soa.mass[ck], (double) da->soa.maxsoft[ck], nsink,
                                            da->rcut, da->rcut2, da->is_first_step, f_op, &child_opener,
                                            bvh_lane, LET_GPU_WALK_TEAM_SIZE, LET_GPU_BVH_STACK_DEPTH);
                                        wcnt   += 1;
                                        pbytes += da->ks.bytes[LET_WIRE_KIND_FULL];
                                        if(ess) {
                                            const int c_first = let_node_first_sun(da->soa.suns_backup + (long) ck * 8);
                                            if(c_first >= 0) {
                                                if(da->soa.nextnode[ck] != c_first) {l_abort = 1; break;}
                                            } else {
                                                if(da->soa.nextnode[ck] >= 0 && da->soa.nextnode[ck] != da->soa.sibling[ck]) {
                                                    l_abort = 1;
                                                    break;
                                                }
                                            }
                                            if(sp >= LET_GPU_PACK_STACK_DEPTH) {l_abort = 1; break;}
                                            const int push_idx = sp * LET_GPU_WALK_TEAM_SIZE + lane;
                                            s_node[push_idx] = child;
                                            s_meta[push_idx] = let_pack_frame_meta(child_opener, 0, 8);
                                            sp++;
                                        }
                                    }
                                } else if(child < da->tree_base + da->max_nodes + da->max_foreign_nodes) {
                                    l_abort = 1;
                                    break;
                                } else {
                                    const int pslot = da->tree_particle_slots + (child - da->tree_base - da->max_nodes - da->max_foreign_nodes);
                                    if(pslot < da->tree_particle_slots || pslot >= aux_size || aux[pslot] != expected_boundary) {
                                        l_abort = 1;
                                        break;
                                    }
                                }
                            }
                        }

                        if(!l_abort) {
                            da->d_task_wcnt[tid]   = wcnt;
                            da->d_task_pbytes[tid] = pbytes;
                            da->d_task_spec[tid]   = (unsigned char) l_spec;
                        }
                    }
                }

                /* Reuse s_node[0..9*TEAM_SIZE] (after walk finishes) for team tally merge. */
                s_node[0 * LET_GPU_WALK_TEAM_SIZE + lane] = l_plain;
                s_node[1 * LET_GPU_WALK_TEAM_SIZE + lane] = l_rt;
                s_node[2 * LET_GPU_WALK_TEAM_SIZE + lane] = l_compact;
                s_node[3 * LET_GPU_WALK_TEAM_SIZE + lane] = l_full;
                s_node[4 * LET_GPU_WALK_TEAM_SIZE + lane] = l_mal;
                s_node[5 * LET_GPU_WALK_TEAM_SIZE + lane] = l_kick;
                s_node[6 * LET_GPU_WALK_TEAM_SIZE + lane] = l_mal_first;
                s_node[7 * LET_GPU_WALK_TEAM_SIZE + lane] = l_kick_first;
                s_node[8 * LET_GPU_WALK_TEAM_SIZE + lane] = l_abort;
                s_node[9 * LET_GPU_WALK_TEAM_SIZE + lane] = l_spec;
            });

            team.team_barrier();
            Kokkos::single(Kokkos::PerTeam(team), [&]() {
                long long tp = 0, tr = 0, tc = 0, tf = 0, tm = 0, tk_c = 0;
                int tmf = INT_MAX, tkf = INT_MAX, tab = 0, tsp = 0;
                for(int q = 0; q < LET_GPU_WALK_TEAM_SIZE; q++) {
                    tp   += (long long) s_node[0 * LET_GPU_WALK_TEAM_SIZE + q];
                    tr   += (long long) s_node[1 * LET_GPU_WALK_TEAM_SIZE + q];
                    tc   += (long long) s_node[2 * LET_GPU_WALK_TEAM_SIZE + q];
                    tf   += (long long) s_node[3 * LET_GPU_WALK_TEAM_SIZE + q];
                    tm   += (long long) s_node[4 * LET_GPU_WALK_TEAM_SIZE + q];
                    tk_c += (long long) s_node[5 * LET_GPU_WALK_TEAM_SIZE + q];
                    const int mf = s_node[6 * LET_GPU_WALK_TEAM_SIZE + q];
                    const int kf = s_node[7 * LET_GPU_WALK_TEAM_SIZE + q];
                    if(mf < tmf) {tmf = mf;}
                    if(kf < tkf) {tkf = kf;}
                    if(s_node[8 * LET_GPU_WALK_TEAM_SIZE + q]) {tab = 1;}
                    tsp |= s_node[9 * LET_GPU_WALK_TEAM_SIZE + q];
                }
                if(tp)   {Kokkos::atomic_add(&da->d_p1_tally->leaves_plain,        tp);}
                if(tr)   {Kokkos::atomic_add(&da->d_p1_tally->leaves_rt,           tr);}
                if(tc)   {Kokkos::atomic_add(&da->d_p1_tally->leaves_compact,      tc);}
                if(tf)   {Kokkos::atomic_add(&da->d_p1_tally->leaves_full,         tf);}
                if(tm)   {Kokkos::atomic_add(&da->d_p1_tally->malformed_singleton, tm);}
                if(tk_c) {Kokkos::atomic_add(&da->d_p1_tally->kicked_records,      tk_c);}
                if(tmf < INT_MAX) {Kokkos::atomic_min(&da->d_p1_tally->malformed_singleton_first, tmf);}
                if(tkf < INT_MAX) {Kokkos::atomic_min(&da->d_p1_tally->kicked_records_first,      tkf);}
                if(tab)  {Kokkos::atomic_max(&da->d_p1_tally->abort_flag,          1);}
                if(tsp)  {Kokkos::atomic_or (&da->d_p1_tally->special_flags,       tsp);}
            });
        });

        Kokkos::deep_copy(ex,
                          Kokkos::View<struct GpuLetPackTally *, Kokkos::HostSpace, LetUnmanaged>(&p1_tally, 1),
                          Kokkos::View<const struct GpuLetPackTally *, LetDevSpace, LetUnmanaged>(d_p1_tally, 1));
        ex.fence(g_lbl_let_pack_fence);
        const int p1_err = gizmo_gpu_check_last_error("gpu_let_pack_pass1_count", n_tasks);
        if(p1_err != 0 || p1_tally.abort_flag) {
            free_all_dev();
            set_reason(p1_err != 0 ? "pass1_gpu_err" : "pass1_abort_flag");
            return 0;
        }

        /* Stage 5: Exact prefix scan, split-header self_end resolution, headers & per-dest counts. */
        h_ess_pairs.resize((size_t) n_ess);
        h_tasks.resize((size_t) n_tasks);
        h_task_wcnt.resize((size_t) n_tasks);
        h_task_pbytes.resize((size_t) n_tasks);
        h_task_spec.resize((size_t) n_tasks);

        Kokkos::deep_copy(ex,
                          Kokkos::View<unsigned char *, Kokkos::HostSpace, LetUnmanaged>(h_task_spec.data(), (size_t) n_tasks),
                          Kokkos::View<const unsigned char *, LetDevSpace, LetUnmanaged>(d_task_spec, (size_t) n_tasks));
        Kokkos::deep_copy(ex,
                          Kokkos::View<struct GpuLetEssPair *, Kokkos::HostSpace, LetUnmanaged>(h_ess_pairs.data(), (size_t) n_ess),
                          Kokkos::View<const struct GpuLetEssPair *, LetDevSpace, LetUnmanaged>(d_ess_pairs, (size_t) n_ess));
        Kokkos::deep_copy(ex,
                          Kokkos::View<struct GpuLetPackTask *, Kokkos::HostSpace, LetUnmanaged>(h_tasks.data(), (size_t) n_tasks),
                          Kokkos::View<const struct GpuLetPackTask *, LetDevSpace, LetUnmanaged>(d_tasks, (size_t) n_tasks));
        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, Kokkos::HostSpace, LetUnmanaged>(h_task_wcnt.data(), (size_t) n_tasks),
                          Kokkos::View<const int *, LetDevSpace, LetUnmanaged>(d_task_wcnt, (size_t) n_tasks));
        Kokkos::deep_copy(ex,
                          Kokkos::View<long long *, Kokkos::HostSpace, LetUnmanaged>(h_task_pbytes.data(), (size_t) n_tasks),
                          Kokkos::View<const long long *, LetDevSpace, LetUnmanaged>(d_task_pbytes, (size_t) n_tasks));
        ex.fence(g_lbl_let_pack_fence);

        h_task_woff.assign((size_t) n_tasks, 0);
        h_task_poff.assign((size_t) n_tasks, 0);
        h_task_sub_end.assign((size_t) n_tasks, 0);
        h_task_self_end.assign((size_t) n_tasks, 0);

        std::vector<long long> dest_raw_pay((size_t) ntask, 0);
        std::vector<int>       dest_task_begin((size_t) ntask, 0);
        std::vector<int>       dest_task_end((size_t) ntask, 0);
        std::vector<std::vector<struct LETSubtreeHeader>> dest_hdrs((size_t) ntask);
        {
            std::vector<long long> dest_wcur((size_t) ntask, 0);
            std::vector<long long> dest_pcur((size_t) ntask, 0);
            std::vector<int>       dest_seen((size_t) ntask, 0);

            int t_cursor = 0;
            for(int e = 0; e < n_ess; e++) {
                const int r  = h_ess_pairs[(size_t) e].dest_rank;
                const int t0 = t_cursor;
                while(t_cursor < n_tasks && h_tasks[(size_t) t_cursor].ess_idx == e) {t_cursor++;}
                const int t1 = t_cursor;
                if(t1 <= t0) {
                    clear_host_meta();
                    free_all_dev();
                    set_reason("ess_task_range_empty");
                    return 0;
                }
                if(!dest_seen[(size_t) r]) {
                    dest_task_begin[(size_t) r] = t0;
                    dest_seen[(size_t) r] = 1;
                }
                dest_task_end[(size_t) r] = t1;

                const long long sub_base_ll = dest_wcur[(size_t) r];
                long long ess_wcnt_ll = 0;

                /* Monotone stack resolving exact self_end = w_u + W(u) for every split header task. */
                int hdr_stk_tid[LET_GPU_MAX_SPLIT_ROUNDS + 4];
                int hdr_stk_depth[LET_GPU_MAX_SPLIT_ROUNDS + 4];
                int hsp = 0;

                for(int t = t0; t < t1; t++) {
                    if(h_task_wcnt[(size_t) t] < 0 || h_task_pbytes[(size_t) t] < 0 ||
                       h_task_pbytes[(size_t) t] > (long long) UINT32_MAX) {
                        clear_host_meta();
                        free_all_dev();
                        set_reason("task_pbytes_u32_overflow");
                        return 0;
                    }
                    if((uint64_t) h_task_wcnt[(size_t) t] + (uint64_t) h_task_pbytes[(size_t) t] >
                       (uint64_t) LET_GPU_BATCH_TOTAL_CAP) {
                        clear_host_meta();
                        free_all_dev();
                        set_reason("task_exceeds_batch_cap");
                        return 0;
                    }
                    if(dest_wcur[(size_t) r] + (long long) h_task_wcnt[(size_t) t] > (long long) INT_MAX) {
                        clear_host_meta();
                        free_all_dev();
                        return -1;
                    }
                    const int td = (int) h_tasks[(size_t) t].split_depth;
                    while(hsp > 0 && hdr_stk_depth[hsp - 1] >= td) {
                        h_task_self_end[(size_t) hdr_stk_tid[--hsp]] = (int) dest_wcur[(size_t) r];
                    }
                    h_task_woff[(size_t) t] = (int) dest_wcur[(size_t) r];
                    h_task_poff[(size_t) t] = dest_pcur[(size_t) r];
                    dest_wcur[(size_t) r]  += (long long) h_task_wcnt[(size_t) t];
                    dest_pcur[(size_t) r]  += h_task_pbytes[(size_t) t];
                    ess_wcnt_ll            += (long long) h_task_wcnt[(size_t) t];
                    if(h_tasks[(size_t) t].task_kind == 1) {
                        if(hsp >= LET_GPU_MAX_SPLIT_ROUNDS + 4) {
                            clear_host_meta();
                            free_all_dev();
                            set_reason("split_hdr_stack_overflow");
                            return 0;
                        }
                        hdr_stk_tid[hsp]   = t;
                        hdr_stk_depth[hsp] = td;
                        hsp++;
                    }
                }
                while(hsp > 0) {
                    h_task_self_end[(size_t) hdr_stk_tid[--hsp]] = (int) dest_wcur[(size_t) r];
                }
                const int sub_end = (int) dest_wcur[(size_t) r];
                for(int t = t0; t < t1; t++) {
                    h_task_sub_end[(size_t) t] = sub_end;
                }
                if(ess_wcnt_ll > 0) {
                    struct LETSubtreeHeader h;
                    h.topleaf_idx = own_topleaves[h_ess_pairs[(size_t) e].own_k];
                    h.wire_offset = (int) sub_base_ll;
                    h.count       = (int) ess_wcnt_ll;
                    h._pad0       = 0;
                    dest_hdrs[(size_t) r].push_back(h);
                }
            }
            if(t_cursor != n_tasks) {
                clear_host_meta();
                free_all_dev();
                set_reason("ess_task_cursor_mismatch");
                return 0;
            }

            long long total_hdr_bytes = 0;
            for(int r = 0; r < ntask; r++) {
                send_count[r]         = 0;
                send_units[r]         = 0;
                send_payload_bytes[r] = 0;
                send_hdr_count[r]     = 0;
                const long long rc_ll = dest_wcur[(size_t) r];
                const long long rp_ll = dest_pcur[(size_t) r];
                if(rc_ll <= 0) {continue;}
                const uint64_t total_bytes = (uint64_t) rc_ll + (uint64_t) rp_ll;
                const uint64_t units_u64   = (total_bytes + (uint64_t) LET_WIRE_UNIT_BYTES - 1ULL)
                                           / (uint64_t) LET_WIRE_UNIT_BYTES;
                if(units_u64 > (uint64_t) INT_MAX) {
                    printf("LET pack (GPU): rank %d's import for destination %d encodes to %g GB, "
                           "beyond what one exchange can carry.\n", ThisTask, r, (double) total_bytes / 1e9);
                    fflush(stdout);
                    clear_host_meta();
                    free_all_dev();
                    return -1;
                }
                send_count[r]            = (int) rc_ll;
                send_units[r]            = (int) units_u64;
                dest_raw_pay[(size_t) r] = rp_ll;
                send_payload_bytes[r]    = (size_t)(units_u64 * (uint64_t) LET_WIRE_UNIT_BYTES - (uint64_t) rc_ll);
                const int hc = (int) dest_hdrs[(size_t) r].size();
                send_hdr_count[r] = hc;
                if(hc > 0) {
                    const size_t hb = (size_t) hc * sizeof(struct LETSubtreeHeader);
                    send_hdr_per_rank[r] = (struct LETSubtreeHeader *) malloc(hb);
                    if(!send_hdr_per_rank[r]) {
                        if(stats_out) {stats_out->wire_failed_bytes += (long long) hb;}
                        clear_host_meta();
                        free_all_dev();
                        return -1;
                    }
                    memcpy(send_hdr_per_rank[r], dest_hdrs[(size_t) r].data(), hb);
                    total_hdr_bytes += (long long) hb;
                }
            }
            if(stats_out) {
                stats_out->wire_live_bytes = total_hdr_bytes;
                stats_out->wire_peak_bytes = total_hdr_bytes;
            }
        }

        /* Release Pass-1-only arrays before allocating compact Pass-2 metadata. */
        free_pass1_only();

        const size_t p2_meta_hbm = (size_t) n_tasks * (4ULL * sizeof(int) + sizeof(long long))
                                 + (size_t) ntask   * (3ULL * sizeof(long long) + sizeof(int))
                                 + sizeof(int);
        if(!gizmo_device_has_room(p2_meta_hbm, LET_GPU_HBM_FRACTION)) {
            clear_host_meta();
            free_all_dev();
            set_reason("hbm_p2_meta");
            return 0;
        }

        d_task_woff         = (int *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(int), "let_pack_twoff");
        if(gizmo_controlled_stop_local_reason() != NULL) {clear_host_meta(); free_all_dev(); set_reason("alloc_p2_meta"); return 0;}
        d_task_poff         = (long long *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(long long), "let_pack_tpoff");
        if(gizmo_controlled_stop_local_reason() != NULL) {clear_host_meta(); free_all_dev(); set_reason("alloc_p2_meta"); return 0;}
        d_task_sub_end      = (int *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(int), "let_pack_tsubend");
        if(gizmo_controlled_stop_local_reason() != NULL) {clear_host_meta(); free_all_dev(); set_reason("alloc_p2_meta"); return 0;}
        d_task_self_end     = (int *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(int), "let_pack_tselfend");
        if(gizmo_controlled_stop_local_reason() != NULL) {clear_host_meta(); free_all_dev(); set_reason("alloc_p2_meta"); return 0;}
        d_batch_koff        = (long long *) gizmo_gpu_alloc_device((size_t) ntask * sizeof(long long), "let_pack_bkoff");
        if(gizmo_controlled_stop_local_reason() != NULL) {clear_host_meta(); free_all_dev(); set_reason("alloc_p2_meta"); return 0;}
        d_batch_poff        = (long long *) gizmo_gpu_alloc_device((size_t) ntask * sizeof(long long), "let_pack_bpoff");
        if(gizmo_controlled_stop_local_reason() != NULL) {clear_host_meta(); free_all_dev(); set_reason("alloc_p2_meta"); return 0;}
        d_batch_raw_pad_pay = (long long *) gizmo_gpu_alloc_device((size_t) ntask * sizeof(long long), "let_pack_bpadp");
        d_batch_pad_bytes   = (int *) gizmo_gpu_alloc_device((size_t) ntask * sizeof(int), "let_pack_bpadn");
        d_win_tids          = (int *) gizmo_gpu_alloc_device((size_t) n_tasks * sizeof(int), "let_pack_win_tids");
        d_pass2_err         = (int *) gizmo_gpu_alloc_device(sizeof(int), "let_pack_p2_err");
        if(!d_task_woff || !d_task_poff || !d_task_sub_end || !d_task_self_end ||
           !d_batch_koff || !d_batch_poff || !d_batch_raw_pad_pay || !d_batch_pad_bytes ||
           !d_win_tids || !d_pass2_err || gizmo_controlled_stop_local_reason() != NULL) {
            clear_host_meta();
            free_all_dev();
            set_reason("alloc_p2_meta_null");
            return 0;
        }

        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, LetDevSpace, LetUnmanaged>(d_task_woff, (size_t) n_tasks),
                          Kokkos::View<const int *, Kokkos::HostSpace, LetUnmanaged>(h_task_woff.data(), (size_t) n_tasks));
        Kokkos::deep_copy(ex,
                          Kokkos::View<long long *, LetDevSpace, LetUnmanaged>(d_task_poff, (size_t) n_tasks),
                          Kokkos::View<const long long *, Kokkos::HostSpace, LetUnmanaged>(h_task_poff.data(), (size_t) n_tasks));
        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, LetDevSpace, LetUnmanaged>(d_task_sub_end, (size_t) n_tasks),
                          Kokkos::View<const int *, Kokkos::HostSpace, LetUnmanaged>(h_task_sub_end.data(), (size_t) n_tasks));
        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, LetDevSpace, LetUnmanaged>(d_task_self_end, (size_t) n_tasks),
                          Kokkos::View<const int *, Kokkos::HostSpace, LetUnmanaged>(h_task_self_end.data(), (size_t) n_tasks));
        ex.fence(g_lbl_let_pack_fence);

        /* Prepare all host plan & window-staging vectors BEFORE transferring device ownership
         * so any std::bad_alloc cleanly unwinds through catch -> free_all_dev() without leaking. */
        std::vector<int>           send_count_v(send_count, send_count + ntask);
        std::vector<int>           send_units_v(send_units, send_units + ntask);
        std::vector<size_t>        send_payload_bytes_v(send_payload_bytes, send_payload_bytes + ntask);
        std::vector<int>           h_win_tids_res;
        std::vector<int>           h_win_tids_tmp_res;
        std::vector<long long>     h_win_koff_res((size_t) ntask, 0);
        std::vector<long long>     h_win_poff_res((size_t) ntask, 0);
        std::vector<long long>     h_win_pad_pay_res;
        std::vector<int>           h_win_pad_n_res;
        std::vector<unsigned char> h_win_seen_res((size_t) ntask, 0);
        h_win_tids_res.reserve((size_t) n_tasks);
        h_win_tids_tmp_res.resize((size_t) n_tasks);
        h_win_pad_pay_res.reserve((size_t) ntask);
        h_win_pad_n_res.reserve((size_t) ntask);

        /* Publish retained plan into g_pack_plan (noexcept pointer moves & vector swaps; active=1 last). */
        GpuLetPackPlan &pl = g_pack_plan;
        pl.fast_plain_only     = (p1_tally.special_flags == 0) ? 1 : 0;
        pl.ntask               = ntask;
        pl.npart               = npart;
        pl.n_tasks             = n_tasks;
        pl.tree_base           = tree_base;
        pl.max_nodes           = max_nodes;
        pl.tree_particle_slots = tree_particle_slots;
        pl.ti_build            = ti_build;
        pl.lifetime_dti        = lifetime_dti;
        pl.lifetime_drift      = lifetime_drift;
        pl.rcut                = rcut;
        pl.rcut2               = rcut2;
        pl.is_first_step       = is_first_step;
        pl.full_sib_off        = full_sib_off;
        pl.full_next_off       = full_next_off;
        pl.full_tag_off        = full_tag_off;
        pl.d_leaf_kind         = d_leaf_kind;         d_leaf_kind         = NULL;
        pl.d_cover_nodes       = d_cover_nodes;       d_cover_nodes       = NULL;
        pl.d_cover_off         = d_cover_off;         d_cover_off         = NULL;
        pl.d_cover_maxdepth    = d_cover_maxdepth;    d_cover_maxdepth    = NULL;
        pl.d_tasks             = d_tasks;             d_tasks             = NULL;
        pl.d_task_wcnt         = d_task_wcnt;         d_task_wcnt         = NULL;
        pl.d_task_pbytes       = d_task_pbytes;       d_task_pbytes       = NULL;
        pl.d_task_woff         = d_task_woff;         d_task_woff         = NULL;
        pl.d_task_poff         = d_task_poff;         d_task_poff         = NULL;
        pl.d_task_sub_end      = d_task_sub_end;      d_task_sub_end      = NULL;
        pl.d_task_self_end     = d_task_self_end;     d_task_self_end     = NULL;
        pl.d_batch_koff        = d_batch_koff;        d_batch_koff        = NULL;
        pl.d_batch_poff        = d_batch_poff;        d_batch_poff        = NULL;
        pl.d_batch_raw_pad_pay = d_batch_raw_pad_pay; d_batch_raw_pad_pay = NULL;
        pl.d_batch_pad_bytes   = d_batch_pad_bytes;   d_batch_pad_bytes   = NULL;
        pl.d_win_tids          = d_win_tids;          d_win_tids          = NULL;
        pl.d_win_tids_cap      = n_tasks;
        pl.d_pass2_err         = d_pass2_err;         d_pass2_err         = NULL;
        pl.d_dev_args          = d_dev_args;          d_dev_args          = NULL;
#if TREE_LEAF_BUCKET_SIZE > 1
        pl.n_buckets           = n_buckets;
        pl.d_head_to_bucket    = d_head_to_bucket;    d_head_to_bucket    = NULL;
        pl.d_bucket_meta       = d_bucket_meta;       d_bucket_meta       = NULL;
        pl.d_bucket_ess        = d_bucket_ess;        d_bucket_ess        = NULL;
#endif
        pl.send_count.swap(send_count_v);
        pl.send_units.swap(send_units_v);
        pl.send_payload_bytes.swap(send_payload_bytes_v);
        pl.dest_raw_pay.swap(dest_raw_pay);
        pl.dest_task_begin.swap(dest_task_begin);
        pl.dest_task_end.swap(dest_task_end);
        pl.h_task_wcnt.swap(h_task_wcnt);
        pl.h_task_pbytes.swap(h_task_pbytes);
        pl.h_task_woff.swap(h_task_woff);
        pl.h_task_poff.swap(h_task_poff);
        pl.h_task_spec.swap(h_task_spec);
        pl.h_win_tids.swap(h_win_tids_res);
        pl.h_win_tids_tmp.swap(h_win_tids_tmp_res);
        pl.h_win_koff.swap(h_win_koff_res);
        pl.h_win_poff.swap(h_win_poff_res);
        pl.h_win_pad_pay.swap(h_win_pad_pay_res);
        pl.h_win_pad_n.swap(h_win_pad_n_res);
        pl.h_win_seen_peer.swap(h_win_seen_res);
        pl.active              = 1;

        if(stats_out) {
            stats_out->leaves_plain              = p1_tally.leaves_plain;
            stats_out->leaves_rt                 = p1_tally.leaves_rt;
            stats_out->leaves_compact            = p1_tally.leaves_compact;
            stats_out->leaves_full               = p1_tally.leaves_full;
            stats_out->malformed_singleton       = p1_tally.malformed_singleton;
            stats_out->malformed_singleton_first = (p1_tally.malformed_singleton > 0) ? p1_tally.malformed_singleton_first : -1;
            stats_out->kicked_records            = p1_tally.kicked_records;
            stats_out->kicked_records_first      = (p1_tally.kicked_records > 0) ? p1_tally.kicked_records_first : -1;
        }
        return 1;
    } catch(const std::bad_alloc &) {
        let_dev_fence_recover(ex, g_lbl_let_pack_recover);
        clear_host_meta();
        free_all_dev();
        set_reason("host_bad_alloc");
        return 0;
    } catch(...) {
        let_dev_fence_recover(ex, g_lbl_let_pack_recover);
        clear_host_meta();
        free_all_dev();
        set_reason("unknown_exception");
        return 0;
    }
}

static inline int let_wcnt_bucket_desc(int w)
{
    if(w <= 0) {return 31;}
    unsigned int u = (unsigned int) w;
    int b = 0;
    while(u >>= 1) {b++;}
    return 31 - b;
}

extern "C" int gpu_let_pack_encode_window_device(const int *peers,
                                                 const size_t *peer_byte_off,
                                                 int n_peers,
                                                 unsigned char *d_send_buf,
                                                 size_t send_buf_cap)
{
    GpuLetPackPlan &pl = g_pack_plan;
    if(!pl.active) {return 0;}
    if(n_peers <= 0 || pl.n_tasks <= 0) {return 1;}
    if(!peers || !peer_byte_off || !d_send_buf) {return 0;}

    int h_p2_err = 0;

    LetExSpace ex;
    try {
        const int ntask = pl.ntask;
        if(n_peers > ntask || !pl.d_win_tids || pl.d_win_tids_cap < pl.n_tasks || !pl.d_pass2_err ||
           (int) pl.h_win_koff.size() < ntask || (int) pl.h_win_poff.size() < ntask ||
           (int) pl.h_win_seen_peer.size() < ntask) {return 0;}
        /* Reuse pre-allocated host staging vectors: ZERO host or device allocations per window. */
        std::vector<long long>     &h_koff      = pl.h_win_koff;
        std::vector<long long>     &h_poff      = pl.h_win_poff;
        std::vector<long long>     &h_pad_pay   = pl.h_win_pad_pay;
        std::vector<int>           &h_pad_n     = pl.h_win_pad_n;
        std::vector<unsigned char> &h_seen_peer = pl.h_win_seen_peer;
        std::fill(h_koff.begin(),      h_koff.begin()      + ntask, 0LL);
        std::fill(h_poff.begin(),      h_poff.begin()      + ntask, 0LL);
        std::fill(h_seen_peer.begin(), h_seen_peer.begin() + ntask, (unsigned char) 0);
        h_pad_pay.clear();
        h_pad_n.clear();

        if((int) pl.h_task_spec.size() < pl.n_tasks) {return 0;}
        pl.h_win_tids.clear();
        /* Bins [0, 32): Fast-Pass-2 eligible tasks; bins [32, 64): tasks needing the general kernel.
         * Within each half, descending-wcnt order as before. */
        int bin_cnt[64];
        memset(bin_cnt, 0, sizeof(bin_cnt));
        auto task_bin = [&](int t) -> int {
            return let_wcnt_bucket_desc(pl.h_task_wcnt[(size_t) t]) + (pl.h_task_spec[(size_t) t] ? 32 : 0);
        };

        for(int i = 0; i < n_peers; i++) {
            const int r = peers[i];
            if(r < 0 || r >= ntask || h_seen_peer[(size_t) r]) {return 0;}
            h_seen_peer[(size_t) r] = 1;
            const int sk = pl.send_count[(size_t) r];
            const int su = pl.send_units[(size_t) r];
            if(sk <= 0 || su <= 0) {continue;}
            const size_t stream_bytes = (size_t) su * (size_t) LET_WIRE_UNIT_BYTES;
            const size_t base_off     = peer_byte_off[i];
            if(base_off > send_buf_cap || stream_bytes > send_buf_cap - base_off) {return 0;}
            if((size_t) sk > stream_bytes || (size_t) sk + pl.send_payload_bytes[(size_t) r] != stream_bytes) {return 0;}

            /* Contiguous per-peer wire layout: [kinds (sk B) | payload (raw_pay B) | zero-pad (pad_n B)]. */
            const long long k_base = (long long) base_off;
            const long long p_base = (long long)(base_off + (size_t) sk);
            const long long raw_p  = pl.dest_raw_pay[(size_t) r];
            if(raw_p < 0 || (size_t) raw_p > pl.send_payload_bytes[(size_t) r]) {return 0;}
            const int       pad_n  = (int)((long long) pl.send_payload_bytes[(size_t) r] - raw_p);

            h_koff[(size_t) r] = k_base;
            h_poff[(size_t) r] = p_base;
            h_pad_pay.push_back(p_base + raw_p);
            h_pad_n.push_back(pad_n);

            const int t0 = pl.dest_task_begin[(size_t) r];
            const int t1 = pl.dest_task_end[(size_t) r];
            for(int t = t0; t < t1; t++) {
                pl.h_win_tids.push_back(t);
                bin_cnt[task_bin(t)]++;
            }
        }

        const int total_win_tasks = (int) pl.h_win_tids.size();
        const int n_pad           = (int) h_pad_pay.size();
        if(total_win_tasks <= 0) {return 1;}
        if(total_win_tasks > pl.d_win_tids_cap || (int) pl.h_win_tids_tmp.size() < total_win_tasks) {return 0;}

        /* O(N) 64-bin (fast|general) x descending-wcnt bucket sort so adjacent lanes in each 64-lane
         * wavefront encode identically sized subtrees and the Fast-Pass-2 tasks form one prefix
         * (zero heap alloc, zero device alloc). */
        int bin_off[64];
        int run = 0;
        for(int b = 0; b < 64; b++) {bin_off[b] = run; run += bin_cnt[b];}
        int n_fast = 0;
        for(int b = 0; b < 32; b++) {n_fast += bin_cnt[b];}
        for(int i = 0; i < total_win_tasks; i++) {
            const int tid = pl.h_win_tids[(size_t) i];
            pl.h_win_tids_tmp[(size_t)(bin_off[task_bin(tid)]++)] = tid;
        }

        Kokkos::deep_copy(ex,
                          Kokkos::View<long long *, LetDevSpace, LetUnmanaged>(pl.d_batch_koff, (size_t) ntask),
                          Kokkos::View<const long long *, Kokkos::HostSpace, LetUnmanaged>(h_koff.data(), (size_t) ntask));
        Kokkos::deep_copy(ex,
                          Kokkos::View<long long *, LetDevSpace, LetUnmanaged>(pl.d_batch_poff, (size_t) ntask),
                          Kokkos::View<const long long *, Kokkos::HostSpace, LetUnmanaged>(h_poff.data(), (size_t) ntask));
        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, LetDevSpace, LetUnmanaged>(pl.d_win_tids, (size_t) total_win_tasks),
                          Kokkos::View<const int *, Kokkos::HostSpace, LetUnmanaged>(pl.h_win_tids_tmp.data(), (size_t) total_win_tasks));
        Kokkos::deep_copy(ex,
                          Kokkos::View<long long *, LetDevSpace, LetUnmanaged>(pl.d_batch_raw_pad_pay, (size_t) n_pad),
                          Kokkos::View<const long long *, Kokkos::HostSpace, LetUnmanaged>(h_pad_pay.data(), (size_t) n_pad));
        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, LetDevSpace, LetUnmanaged>(pl.d_batch_pad_bytes, (size_t) n_pad),
                          Kokkos::View<const int *, Kokkos::HostSpace, LetUnmanaged>(h_pad_n.data(), (size_t) n_pad));

        if(!let_gpu_launch_pass2_kernel(ex, pl, 0, total_win_tasks, n_fast,
                                        pl.d_win_tids, d_send_buf, d_send_buf)) {
            ex.fence(g_lbl_let_pack_fence);
            return 0;
        }

        const long long *d_pad_pay = pl.d_batch_raw_pad_pay;
        const int       *d_pad_n   = pl.d_batch_pad_bytes;
        Kokkos::parallel_for("gpu_let_pack_zero_pad_win",
                             Kokkos::RangePolicy<LetExSpace>(ex, 0, n_pad),
                             KOKKOS_LAMBDA(const int bi) {
            const int pn = d_pad_n[bi];
            const long long off = d_pad_pay[bi];
            for(int q = 0; q < pn; q++) {
                d_send_buf[off + q] = 0;
            }
        });

        Kokkos::deep_copy(ex,
                          Kokkos::View<int *, Kokkos::HostSpace, LetUnmanaged>(&h_p2_err, 1),
                          Kokkos::View<const int *, LetDevSpace, LetUnmanaged>(pl.d_pass2_err, 1));
        ex.fence(g_lbl_let_pack_fence);
        if(gizmo_gpu_check_last_error("gpu_let_pack_encode_window_device", total_win_tasks) != 0 || h_p2_err != 0) {
            return 0;
        }
        return 1;
    } catch(...) {
        let_dev_fence_recover(ex, g_lbl_let_pack_recover);
        return 0;
    }
}

extern "C" int gpu_let_pack_materialize_host_from_plan(unsigned char **send_per_rank,
                                                       unsigned char **send_kinds_per_rank,
                                                       const size_t *send_payload_bytes,
                                                       const int *send_count,
                                                       struct GpuLetPackStats *stats_out)
{
    GpuLetPackPlan &pl = g_pack_plan;
    if(!pl.active || (int) pl.send_count.size() < pl.ntask || (int) pl.send_payload_bytes.size() < pl.ntask) {return 0;}
    const int ntask = pl.ntask;
    for(int r = 0; r < ntask; r++) {
        send_per_rank[r]       = NULL;
        send_kinds_per_rank[r] = NULL;
    }
    if(pl.n_tasks <= 0) {return 1;}
    if(!pl.d_pass2_err) {return 0;}
    if(send_count && send_payload_bytes) {
        for(int r = 0; r < ntask; r++) {
            if(send_count[r] != pl.send_count[(size_t) r] ||
               send_payload_bytes[r] != pl.send_payload_bytes[(size_t) r]) {return 0;}
        }
    }

    auto clear_host_payloads = [&]() {
        for(int r = 0; r < ntask; r++) {
            if(send_kinds_per_rank[r]) {free(send_kinds_per_rank[r]); send_kinds_per_rank[r] = NULL;}
            if(send_per_rank[r])       {free(send_per_rank[r]);       send_per_rank[r]       = NULL;}
        }
    };

    unsigned char *d_batch_kinds    = NULL;
    size_t         d_batch_kinds_cap = 0;
    unsigned char *d_batch_pay      = NULL;
    size_t         d_batch_pay_cap  = 0;

    auto free_batch_bufs = [&]() {
        if(d_batch_pay)   {gizmo_gpu_free_device_unfenced(d_batch_pay);   d_batch_pay   = NULL; d_batch_pay_cap   = 0;}
        if(d_batch_kinds) {gizmo_gpu_free_device_unfenced(d_batch_kinds); d_batch_kinds = NULL; d_batch_kinds_cap = 0;}
    };
    auto ensure_batch_bufs = [&](size_t need_k, size_t need_p) -> int {
        const size_t k_req = (need_k > 0) ? need_k : 1;
        const size_t p_req = (need_p > 0) ? need_p : 1;
        size_t grow_bytes = 0;
        if(d_batch_kinds_cap < k_req || !d_batch_kinds) {grow_bytes += k_req;}
        if(d_batch_pay_cap   < p_req || !d_batch_pay)   {grow_bytes += p_req;}
        if(grow_bytes > 0 && !gizmo_device_has_room(grow_bytes, LET_GPU_HBM_FRACTION)) {return 0;}
        if(d_batch_kinds_cap < k_req || !d_batch_kinds) {
            if(d_batch_kinds) {gizmo_gpu_free_device_unfenced(d_batch_kinds); d_batch_kinds = NULL; d_batch_kinds_cap = 0;}
            d_batch_kinds = (unsigned char *) gizmo_gpu_alloc_device(k_req, "let_pack_batch_kinds");
            if(!d_batch_kinds || gizmo_controlled_stop_local_reason() != NULL) {return 0;}
            d_batch_kinds_cap = k_req;
        }
        if(d_batch_pay_cap < p_req || !d_batch_pay) {
            if(d_batch_pay) {gizmo_gpu_free_device_unfenced(d_batch_pay); d_batch_pay = NULL; d_batch_pay_cap = 0;}
            d_batch_pay = (unsigned char *) gizmo_gpu_alloc_device(p_req, "let_pack_batch_pay");
            if(!d_batch_pay || gizmo_controlled_stop_local_reason() != NULL) {return 0;}
            d_batch_pay_cap = p_req;
        }
        return 1;
    };

    /* Contiguous task ranges (no tid list here): Fast Pass 2 iff every task in [t0, t1) is eligible. */
    auto range_n_fast = [&](int t0, int t1) -> int {
        if(pl.fast_plain_only) {return t1 - t0;}
        for(int t = t0; t < t1; t++) {
            if((size_t) t >= pl.h_task_spec.size() || pl.h_task_spec[(size_t) t]) {return 0;}
        }
        return t1 - t0;
    };

    /* Host staging declared OUTSIDE try so catch fences before destruction. */
    std::vector<long long> h_batch_koff;
    std::vector<long long> h_batch_poff;
    std::vector<long long> h_batch_pad_pay;
    std::vector<int>       h_batch_pad_n;
    std::vector<int>       h_batch_dests;
    int h_p2_err = 0;

    LetExSpace ex;
    try {
        h_batch_koff.assign((size_t) ntask, 0);
        h_batch_poff.assign((size_t) ntask, 0);
        h_batch_pad_pay.reserve((size_t) ntask);
        h_batch_pad_n.reserve((size_t) ntask);
        h_batch_dests.reserve((size_t) ntask);

        int r_cursor = 0;
        while(r_cursor < ntask) {
            while(r_cursor < ntask && pl.send_count[(size_t) r_cursor] <= 0) {r_cursor++;}
            if(r_cursor >= ntask) {break;}

            {
                const int r0 = r_cursor;
                const size_t rk0 = (size_t) pl.send_count[(size_t) r0];
                const size_t rp0 = pl.send_payload_bytes[(size_t) r0];
                if(rk0 + rp0 > LET_GPU_BATCH_TOTAL_CAP) {
                    const size_t rp0_alloc = (rp0 > 0) ? rp0 : 1;
                    unsigned char *kbuf = (unsigned char *) malloc(rk0);
                    unsigned char *pbuf = (unsigned char *) malloc(rp0_alloc);
                    if(!kbuf || !pbuf) {
                        free(kbuf);
                        free(pbuf);
                        if(stats_out) {stats_out->wire_failed_bytes += (long long)(rk0 + rp0_alloc);}
                        clear_host_payloads();
                        free_batch_bufs();
                        return -1;
                    }
                    send_kinds_per_rank[r0] = kbuf;
                    send_per_rank[r0]       = pbuf;
                    if(stats_out) {
                        stats_out->wire_live_bytes += (long long)(rk0 + rp0_alloc);
                        if(stats_out->wire_live_bytes > stats_out->wire_peak_bytes) {
                            stats_out->wire_peak_bytes = stats_out->wire_live_bytes;
                        }
                    }

                    const int dt0 = pl.dest_task_begin[(size_t) r0];
                    const int dt1 = pl.dest_task_end[(size_t) r0];
                    int tb0 = dt0;
                    while(tb0 < dt1) {
                        size_t sub_k = 0, sub_p = 0;
                        int tb1 = tb0;
                        while(tb1 < dt1) {
                            const size_t tk_k = (size_t) pl.h_task_wcnt[(size_t) tb1];
                            const size_t tk_p = (size_t) pl.h_task_pbytes[(size_t) tb1];
                            if(tb1 > tb0 && sub_k + sub_p + tk_k + tk_p > LET_GPU_BATCH_TOTAL_CAP) {break;}
                            sub_k += tk_k;
                            sub_p += tk_p;
                            tb1++;
                        }
                        if(sub_k == 0 && sub_p == 0) {tb0 = tb1; continue;}
                        if(sub_k + sub_p > LET_GPU_BATCH_TOTAL_CAP || !ensure_batch_bufs(sub_k, sub_p)) {
                            ex.fence(g_lbl_let_pack_fence);
                            clear_host_payloads();
                            free_batch_bufs();
                            return 0;
                        }
                        const long long wbase = (long long) pl.h_task_woff[(size_t) tb0];
                        const long long pbase = pl.h_task_poff[(size_t) tb0];
                        h_batch_koff[(size_t) r0] = -wbase;
                        h_batch_poff[(size_t) r0] = -pbase;
                        Kokkos::deep_copy(ex,
                                          Kokkos::View<long long *, LetDevSpace, LetUnmanaged>(pl.d_batch_koff, (size_t) ntask),
                                          Kokkos::View<const long long *, Kokkos::HostSpace, LetUnmanaged>(h_batch_koff.data(), (size_t) ntask));
                        Kokkos::deep_copy(ex,
                                          Kokkos::View<long long *, LetDevSpace, LetUnmanaged>(pl.d_batch_poff, (size_t) ntask),
                                          Kokkos::View<const long long *, Kokkos::HostSpace, LetUnmanaged>(h_batch_poff.data(), (size_t) ntask));

                        if(!let_gpu_launch_pass2_kernel(ex, pl, tb0, tb1 - tb0, range_n_fast(tb0, tb1),
                                                        NULL, d_batch_kinds, d_batch_pay)) {
                            ex.fence(g_lbl_let_pack_fence);
                            clear_host_payloads();
                            free_batch_bufs();
                            return 0;
                        }

                        if(sub_k > 0) {
                            Kokkos::deep_copy(ex,
                                              Kokkos::View<unsigned char *, Kokkos::HostSpace, LetUnmanaged>(kbuf + wbase, sub_k),
                                              Kokkos::View<const unsigned char *, LetDevSpace, LetUnmanaged>(d_batch_kinds, sub_k));
                        }
                        if(sub_p > 0) {
                            Kokkos::deep_copy(ex,
                                              Kokkos::View<unsigned char *, Kokkos::HostSpace, LetUnmanaged>(pbuf + pbase, sub_p),
                                              Kokkos::View<const unsigned char *, LetDevSpace, LetUnmanaged>(d_batch_pay, sub_p));
                        }
                        Kokkos::deep_copy(ex,
                                          Kokkos::View<int *, Kokkos::HostSpace, LetUnmanaged>(&h_p2_err, 1),
                                          Kokkos::View<const int *, LetDevSpace, LetUnmanaged>(pl.d_pass2_err, 1));
                        ex.fence(g_lbl_let_pack_fence);
                        if(gizmo_gpu_check_last_error("gpu_let_pack_pass2_encode", tb1 - tb0) != 0 || h_p2_err != 0) {
                            clear_host_payloads();
                            free_batch_bufs();
                            return 0;
                        }
                        tb0 = tb1;
                    }
                    const size_t pad_n = rp0 - (size_t) pl.dest_raw_pay[(size_t) r0];
                    if(pad_n > 0) {memset(pbuf + pl.dest_raw_pay[(size_t) r0], 0, pad_n);}
                    r_cursor++;
                    continue;
                }
            }

            h_batch_dests.clear();
            h_batch_pad_pay.clear();
            h_batch_pad_n.clear();

            size_t batch_kinds_bytes = 0;
            size_t batch_pay_bytes   = 0;
            int batch_t0 = INT_MAX, batch_t1 = 0;

            while(r_cursor < ntask) {
                const int r = r_cursor;
                if(pl.send_count[(size_t) r] <= 0) {r_cursor++; continue;}
                const size_t rk = (size_t) pl.send_count[(size_t) r];
                const size_t rp = pl.send_payload_bytes[(size_t) r];
                if(batch_kinds_bytes + batch_pay_bytes + rk + rp > LET_GPU_BATCH_TOTAL_CAP) {break;}
                h_batch_koff[(size_t) r] = (long long) batch_kinds_bytes;
                h_batch_poff[(size_t) r] = (long long) batch_pay_bytes;
                batch_kinds_bytes += rk;
                batch_pay_bytes   += rp;

                if(pl.dest_task_begin[(size_t) r] < batch_t0) {batch_t0 = pl.dest_task_begin[(size_t) r];}
                if(pl.dest_task_end[(size_t) r]   > batch_t1) {batch_t1 = pl.dest_task_end[(size_t) r];}

                const int pad_n = (int)((long long) rp - pl.dest_raw_pay[(size_t) r]);
                h_batch_dests.push_back(r);
                h_batch_pad_pay.push_back(h_batch_poff[(size_t) r] + pl.dest_raw_pay[(size_t) r]);
                h_batch_pad_n.push_back(pad_n);
                r_cursor++;
            }

            if(h_batch_dests.empty() || batch_t0 >= batch_t1) {continue;}
            if(!ensure_batch_bufs(batch_kinds_bytes, batch_pay_bytes)) {
                ex.fence(g_lbl_let_pack_fence);
                clear_host_payloads();
                free_batch_bufs();
                return 0;
            }

            unsigned char *batch_kinds = d_batch_kinds;
            unsigned char *batch_pay   = d_batch_pay;
            const int n_bdest = (int) h_batch_dests.size();

            Kokkos::deep_copy(ex,
                              Kokkos::View<long long *, LetDevSpace, LetUnmanaged>(pl.d_batch_koff, (size_t) ntask),
                              Kokkos::View<const long long *, Kokkos::HostSpace, LetUnmanaged>(h_batch_koff.data(), (size_t) ntask));
            Kokkos::deep_copy(ex,
                              Kokkos::View<long long *, LetDevSpace, LetUnmanaged>(pl.d_batch_poff, (size_t) ntask),
                              Kokkos::View<const long long *, Kokkos::HostSpace, LetUnmanaged>(h_batch_poff.data(), (size_t) ntask));
            Kokkos::deep_copy(ex,
                              Kokkos::View<long long *, LetDevSpace, LetUnmanaged>(pl.d_batch_raw_pad_pay, (size_t) n_bdest),
                              Kokkos::View<const long long *, Kokkos::HostSpace, LetUnmanaged>(h_batch_pad_pay.data(), (size_t) n_bdest));
            Kokkos::deep_copy(ex,
                              Kokkos::View<int *, LetDevSpace, LetUnmanaged>(pl.d_batch_pad_bytes, (size_t) n_bdest),
                              Kokkos::View<const int *, Kokkos::HostSpace, LetUnmanaged>(h_batch_pad_n.data(), (size_t) n_bdest));

            if(!let_gpu_launch_pass2_kernel(ex, pl, batch_t0, batch_t1 - batch_t0, range_n_fast(batch_t0, batch_t1),
                                            NULL, batch_kinds, batch_pay)) {
                ex.fence(g_lbl_let_pack_fence);
                clear_host_payloads();
                free_batch_bufs();
                return 0;
            }

            const long long *d_pad_pay = pl.d_batch_raw_pad_pay;
            const int       *d_pad_n   = pl.d_batch_pad_bytes;
            Kokkos::parallel_for("gpu_let_pack_zero_pad",
                                 Kokkos::RangePolicy<LetExSpace>(ex, 0, n_bdest),
                                 KOKKOS_LAMBDA(const int bi) {
                const int pad_n = d_pad_n[bi];
                const long long off = d_pad_pay[bi];
                for(int q = 0; q < pad_n; q++) {
                    batch_pay[off + q] = 0;
                }
            });

            for(int bi = 0; bi < n_bdest; bi++) {
                const int r = h_batch_dests[(size_t) bi];
                const size_t rk = (size_t) pl.send_count[(size_t) r];
                const size_t rp = pl.send_payload_bytes[(size_t) r];
                const size_t rp_alloc = (rp > 0) ? rp : 1;
                unsigned char *kbuf = (unsigned char *) malloc(rk);
                unsigned char *pbuf = (unsigned char *) malloc(rp_alloc);
                if(!kbuf || !pbuf) {
                    free(kbuf);
                    free(pbuf);
                    ex.fence(g_lbl_let_pack_fence);
                    if(stats_out) {stats_out->wire_failed_bytes += (long long)(rk + rp_alloc);}
                    clear_host_payloads();
                    free_batch_bufs();
                    return -1;
                }
                send_kinds_per_rank[r] = kbuf;
                send_per_rank[r]       = pbuf;
                if(stats_out) {
                    stats_out->wire_live_bytes += (long long)(rk + rp_alloc);
                    if(stats_out->wire_live_bytes > stats_out->wire_peak_bytes) {
                        stats_out->wire_peak_bytes = stats_out->wire_live_bytes;
                    }
                }
                Kokkos::deep_copy(ex,
                                  Kokkos::View<unsigned char *, Kokkos::HostSpace, LetUnmanaged>(kbuf, rk),
                                  Kokkos::View<const unsigned char *, LetDevSpace, LetUnmanaged>(batch_kinds + h_batch_koff[(size_t) r], rk));
                if(rp > 0) {
                    Kokkos::deep_copy(ex,
                                      Kokkos::View<unsigned char *, Kokkos::HostSpace, LetUnmanaged>(pbuf, rp),
                                      Kokkos::View<const unsigned char *, LetDevSpace, LetUnmanaged>(batch_pay + h_batch_poff[(size_t) r], rp));
                }
            }
            Kokkos::deep_copy(ex,
                              Kokkos::View<int *, Kokkos::HostSpace, LetUnmanaged>(&h_p2_err, 1),
                              Kokkos::View<const int *, LetDevSpace, LetUnmanaged>(pl.d_pass2_err, 1));
            ex.fence(g_lbl_let_pack_fence);
            if(gizmo_gpu_check_last_error("gpu_let_pack_pass2_encode", batch_t1 - batch_t0) != 0 || h_p2_err != 0) {
                clear_host_payloads();
                free_batch_bufs();
                return 0;
            }
        }

        free_batch_bufs();
        return 1;
    } catch(...) {
        let_dev_fence_recover(ex, g_lbl_let_pack_recover);
        clear_host_payloads();
        free_batch_bufs();
        return 0;
    }
}

extern "C" int gpu_let_pack_all_destinations(const struct LETCoverNode *cover_nodes,
                                             const int *cover_off,
                                             const int *cover_max_depth,
                                             const unsigned char *dest_has_cover,
                                             const int *own_topleaves, int n_own,
                                             double rcut, double rcut2, int is_first_step,
                                             unsigned char **send_per_rank,
                                             unsigned char **send_kinds_per_rank,
                                             size_t *send_payload_bytes,
                                             int *send_count,
                                             int *send_units,
                                             struct LETSubtreeHeader **send_hdr_per_rank,
                                             int *send_hdr_count,
                                             struct GpuLetPackStats *stats_out)
{
    const int ntask = NTask;
    for(int r = 0; r < ntask; r++) {
        send_per_rank[r]       = NULL;
        send_kinds_per_rank[r] = NULL;
    }
    const int p1_rc = gpu_let_pack_pass1_prepare(cover_nodes, cover_off, cover_max_depth, dest_has_cover,
                                                 own_topleaves, n_own, rcut, rcut2, is_first_step,
                                                 send_payload_bytes, send_count, send_units,
                                                 send_hdr_per_rank, send_hdr_count, stats_out, NULL);
    if(p1_rc != 1) {return p1_rc;}
    const int p2_rc = gpu_let_pack_materialize_host_from_plan(send_per_rank, send_kinds_per_rank,
                                                              send_payload_bytes, send_count, stats_out);
    gpu_let_pack_release_plan();
    if(p2_rc != 1) {
        for(int r = 0; r < ntask; r++) {
            if(send_hdr_per_rank[r]) {free(send_hdr_per_rank[r]); send_hdr_per_rank[r] = NULL;}
            send_payload_bytes[r] = 0;
            send_count[r]         = 0;
            send_units[r]         = 0;
            send_hdr_count[r]     = 0;
        }
    }
    return p2_rc;
}

extern "C" void gpu_let_pack_release(void)
{
    gpu_let_pack_release_plan();
}
