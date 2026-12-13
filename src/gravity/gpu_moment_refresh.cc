/* gpu_moment_refresh.cc
 *
 * GPU implementation of the local-tree moment refresh that mirrors the
 * CPU code in force_refresh_node_moments (gravity/forcetree.cc:3826).
 * The CPU body is a 4-step pass (zero / particle-accumulate / bottom-up
 * propagate / normalize) over Nodes[tree_base .. tree_base+Numnodestree).
 *
 * On the GPU we use 5 device kernels with dependency-counter atomics so
 * the bottom-up walk parallelises:
 *   1) zero  : zero all moment scratch + init pending[]=0.
 *   2) count : each child node atomically increments its parent's
 *              pending counter (counts internal-node children).
 *   3) parts : each particle atomically accumulates into Father[i]'s
 *              scratch slot. Uses precomputed per-particle RT / sink /
 *              CR arrays (mirrors the gpu_gravtree.cc precomputed-input
 *              pattern).
 *   4) walk  : each thread starts at node k. If pending[k] != 0 it
 *              aborts (a descendant will reach this node). Otherwise it
 *              walks up via father, atomic-adding moments to the parent
 *              and atomic-decrementing the parent's pending counter; if
 *              the previous value was 1, this thread now owns the
 *              parent and continues with curr=parent.
 *   5) norm  : divide mass-weighted sums by mass (or fall back to node
 *              centre if mass==0); set/clear BITFLAG_MULTIPLEPARTICLES.
 *
 * After the kernels finish, gpu_moment_writeback_to_aos (one more kernel) copies the SoA
 * back into Nodes[]/Extnodes[] (mechanical inverse of seed_node_), so
 * the CPU pseudo path (force_exchange_pseudodata +
 * force_treeupdate_pseudos) reads identical AoS values.
 *
 * All conditional payloads from force_refresh_node_moments are handled:
 *   GRAVTREE_CALCULATE_GAS_MASS_IN_NODE / RT_USE_GRAVTREE (+CHIMES) /
 *   RT_SEPARATELY_TRACK_LUMPOS / SINK_PHOTONMOMENTUM /
 *   COSMIC_RAY_SUBGRID_LEBRON / SINK_CALC_DISTANCES (with the nested
 *   N_SINK / sink_vel / sink_acc / MaxFeedbackVel) /
 *   ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION / DM_SCALARFIELD_SCREENING.
 *
 * Payload-list expansions are factored into KOKKOS_INLINE_FUNCTION
 * helpers so each payload appears at most a handful of times; the X-style
 * directives `MOMENT_FOR_EACH_*` keep zero / accum / norm / writeback in
 * lock-step.
 *
 * Memory model notes
 *   * Moment accumulators live in `Kokkos::View<...>` allocations on
 *     `Kokkos::DefaultExecutionSpace` (= device-local scratch). This avoids
 *     the MI250X HIPManaged atomic penalty.
 *     `Kokkos::deep_copy` flushes results into the SharedSpace SoA before
 *     the host-side AoS writeback.
 *   * Per-particle precomputed inputs (RT lum, sink lum, CR injection)
 *     live in SharedSpace, mirroring gpu_gravtree.cc:1216+.
 *   * Father[i] is mirrored into a SharedSpace int* once per call.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <exception>
#include <string>

#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/gpu_error_check.h"
#include "../system/gpu_particles_arena.h"
#include "gpu_gravity_tree.h"
#include "gpu_topology_finalize.h"
#include "forcetree.h"
#include "../core/timestep_functions.h"   /* dilation, for the motion bound */
#include "gravtree_moment_kernel.h"
#include "gravtree_moment_sources.h" /* shared host-only per-particle source-input physics gates (SSOT) */

#ifdef RT_USE_GRAVTREE
#include "../radiation/rt_functions.h"
#endif


/* ------------------------------------------------------------------ */
/* Atomic-max helper for floating-point types using a CAS loop.       */
/* Kokkos::atomic_max for floats/doubles is backend-dependent; CAS is */
/* portable across CUDA/HIP/OpenMP-host. Inlined as KOKKOS_INLINE.    */
/* ------------------------------------------------------------------ */
template <typename T>
KOKKOS_INLINE_FUNCTION static void
atomic_max_fp(T *addr, T val)
{
    T old = *addr;
    while(val > old) {
        T prev = Kokkos::atomic_compare_exchange(addr, old, val);
        if(prev == old) {return;}
        old = prev;
    }
}

/* ------------------------------------------------------------------ */
/* Vec3 atomic add (component-wise).                                  */
/* ------------------------------------------------------------------ */
template <typename T, typename U>
KOKKOS_INLINE_FUNCTION static void
atomic_add_vec3(Vec3<T> *addr, const Vec3<U>& val)
{
    Kokkos::atomic_add(&(*addr)[0], (T)val[0]);
    Kokkos::atomic_add(&(*addr)[1], (T)val[1]);
    Kokkos::atomic_add(&(*addr)[2], (T)val[2]);
}

/* Atomic write policy for the shared moment construction kernel (gravtree_moment_kernel.h). Kept in
 * this TU because the header carries no Kokkos dependency; gpu_moment_refresh injects it as the Ops
 * template argument while the topnode re-sum / force_add_element_to_tree use the header's plain policy. */
struct moment_atomic_ops {
    template <class T> KOKKOS_INLINE_FUNCTION static void add(T *dst, T v)  { Kokkos::atomic_add(dst, v); }
    template <class T> KOKKOS_INLINE_FUNCTION static void add_vec3(Vec3<T> *dst, const Vec3<T>& v) { atomic_add_vec3<T, T>(dst, v); }
    template <class T> KOKKOS_INLINE_FUNCTION static void fmax(T *dst, T v) { atomic_max_fp<T>(dst, v); }
    KOKKOS_INLINE_FUNCTION static void add_long(long *dst, long v) { Kokkos::atomic_add(dst, v); }
    KOKKOS_INLINE_FUNCTION static void add_int (int  *dst, int  v) { Kokkos::atomic_add(dst, v); }
    KOKKOS_INLINE_FUNCTION static void or_uint(unsigned int *dst, unsigned int v) { Kokkos::atomic_or(dst, v); }
};

/* ------------------------------------------------------------------ */
/* GPU-callable accessor for the cached force-softening kernel radius. */
/* Single source of truth: compute_force_softening_kernel_radius() in  */
/* forcetree.cc; populated by compute_all_force_softening() at startup */
/* and at the start of every gravity_tree() call.                      */
/* ------------------------------------------------------------------ */
KOKKOS_INLINE_FUNCTION static double
gpu_force_softening_kernelradius(const struct particle_data *Pp, int p)
{
    return Pp[p].ForceSoftening;
}

/* =================================================================== */
/* Per-particle precomputed inputs (RT, sink, CR). Same pattern as     */
/* gpu_gravtree.cc precomputed-input pattern. Allocated in SharedSpace so the device */
/* kernel can read them, but populated on host because the CPU helpers  */
/* (rt_get_source_luminosity, sink_lum_bol, cr_get_source_injection_rate)*/
/* are not GPU-callable.                                                */
/* =================================================================== */
/* Exhaustion is reported by returning NULL, which the pool guards below -- free
 * the pool, hand the caller a soft bad-stop -- are written against. The space is
 * a template parameter here because the raw mirror pool picks its space by
 * config; on builds where the spaces coincide the branches collapse. */
template <class Space>
static void *mr_alloc(const char *label, size_t bytes)
{
    if constexpr (std::is_same<Space, GIZMO_KOKKOS_SHARED_SPACE>::value) {
        return gizmo_gpu_alloc_shared(bytes, label);
    } else if constexpr (std::is_same<Space, Kokkos::HostSpace>::value) {
        return gizmo_gpu_alloc_host(bytes, label);
    } else {
        return gizmo_gpu_alloc_device(bytes, label);
    }
}

namespace {
struct precomputed_t {
#ifdef RT_USE_GRAVTREE
    MyFloat *src_lum;             /* [NumPart * N_RT_FREQ_BINS] */
#ifdef CHIMES_STELLAR_FLUXES
    double  *src_lum_G0;          /* [NumPart * CHIMES_LOCAL_UV_NBINS] */
    double  *src_lum_ion;         /* [NumPart * CHIMES_LOCAL_UV_NBINS] */
#endif
#endif
#ifdef SINK_PHOTONMOMENTUM
    MyFloat       *bh_lum;        /* [NumPart] */
    Vec3<MyFloat> *bh_angle;      /* [NumPart] */
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    MyFloat *cr_inject;           /* [NumPart] */
#endif
};

/* Persistent grow-and-keep pool for the per-particle source-input buffers,
 * mirroring the gpu_gravity_tree.cc SoA idiom: reused across refreshes,
 * reallocated only when NumPart grows, freed when the tree is freed
 * (gpu_moment_refresh_release).  Removes per-refresh allocator churn. */
static precomputed_t pre_persist_ = {};
static int           pre_cap_     = 0;   /* current capacity in particles */
static int           pre_valid_npart_ = 0;
static int           pre_valid_flag_  = 0;
static void precompute_free_(precomputed_t& pre);   /* defined just below */

/* Grow the persistent source-input pool to hold at least N particles (no shrink).
 * On allocation failure frees the whole pool and leaves capacity invalid (0). */
static int precompute_ensure_(int N)
{
    if(pre_cap_ >= N) {return 0;}        /* capacity already sufficient: reuse */
    precompute_free_(pre_persist_);      /* drop the smaller pool before growing */
#if defined(RT_USE_GRAVTREE) || defined(SINK_PHOTONMOMENTUM) || defined(COSMIC_RAY_SUBGRID_LEBRON)
    precomputed_t& pre = pre_persist_;
#ifdef RT_USE_GRAVTREE
    pre.src_lum = (MyFloat *) mr_alloc<GIZMO_KOKKOS_SHARED_SPACE>("treescratch_moment_srclum", (long)N * N_RT_FREQ_BINS * sizeof(MyFloat));
    if(!pre.src_lum) {printf("gpu_moment_refresh: src_lum alloc failed\n"); endrun(913301); precompute_free_(pre); pre_cap_ = 0; return 1;}
#ifdef CHIMES_STELLAR_FLUXES
    pre.src_lum_G0  = (double *) mr_alloc<GIZMO_KOKKOS_SHARED_SPACE>("treescratch_moment_srclum_g0", (long)N * CHIMES_LOCAL_UV_NBINS * sizeof(double));
    pre.src_lum_ion = (double *) mr_alloc<GIZMO_KOKKOS_SHARED_SPACE>("treescratch_moment_srclum_ion", (long)N * CHIMES_LOCAL_UV_NBINS * sizeof(double));
    if(!pre.src_lum_G0 || !pre.src_lum_ion) {printf("gpu_moment_refresh: CHIMES alloc failed\n"); endrun(913302); precompute_free_(pre); pre_cap_ = 0; return 1;}
#endif
#endif
#ifdef SINK_PHOTONMOMENTUM
    pre.bh_lum   = (MyFloat *)       mr_alloc<GIZMO_KOKKOS_SHARED_SPACE>("treescratch_moment_bhlum", (long)N * sizeof(MyFloat));
    pre.bh_angle = (Vec3<MyFloat> *) mr_alloc<GIZMO_KOKKOS_SHARED_SPACE>("treescratch_moment_bhangle", (long)N * sizeof(Vec3<MyFloat>));
    if(!pre.bh_lum || !pre.bh_angle) {printf("gpu_moment_refresh: bh_lum alloc failed\n"); endrun(913303); precompute_free_(pre); pre_cap_ = 0; return 1;}
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    pre.cr_inject = (MyFloat *) mr_alloc<GIZMO_KOKKOS_SHARED_SPACE>("treescratch_moment_crinject", (long)N * sizeof(MyFloat));
    if(!pre.cr_inject) {printf("gpu_moment_refresh: cr_inject alloc failed\n"); endrun(913304); precompute_free_(pre); pre_cap_ = 0; return 1;}
#endif
#endif
    pre_cap_ = N;
    return 0;
}

/* Reinitialize the active [0,N) range every refresh: bulk-zero the buffers (the
 * pool is reused, so prior contents must be cleared), then write the active
 * source payloads via the shared SSOT helper.  The full-NumPart scan is
 * unchanged (source sparsification is a separate, profiling-gated change). */
static void precompute_fill_(int N)
{
#if defined(RT_USE_GRAVTREE) || defined(SINK_PHOTONMOMENTUM) || defined(COSMIC_RAY_SUBGRID_LEBRON)
    precomputed_t& pre = pre_persist_;
    /* Single OpenMP host pass: compute gated physics via the shared SSOT helper and
     * write/zero each particle's slice in one pass (avoids a separate serial memset pass
     * and parallelizes the O(NumPart) scan across host threads). */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(N >= 4096)
#endif
    for(int p = 0; p < N; p++) {
        struct gravtree_source_inputs_t in;
        gravtree_fill_particle_source_inputs(p, P, CellP, &in);
#ifdef RT_USE_GRAVTREE
        if(in.rt_active) {
            for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {pre.src_lum[(long)p * N_RT_FREQ_BINS + kf] = in.src_lum[kf];}
#ifdef CHIMES_STELLAR_FLUXES
            for(int kf = 0; kf < CHIMES_LOCAL_UV_NBINS; kf++) {
                pre.src_lum_G0[(long)p * CHIMES_LOCAL_UV_NBINS + kf]  = in.src_lum_G0[kf];
                pre.src_lum_ion[(long)p * CHIMES_LOCAL_UV_NBINS + kf] = in.src_lum_ion[kf];
            }
#endif
        } else {
            for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {pre.src_lum[(long)p * N_RT_FREQ_BINS + kf] = 0;}
#ifdef CHIMES_STELLAR_FLUXES
            for(int kf = 0; kf < CHIMES_LOCAL_UV_NBINS; kf++) {
                pre.src_lum_G0[(long)p * CHIMES_LOCAL_UV_NBINS + kf]  = 0;
                pre.src_lum_ion[(long)p * CHIMES_LOCAL_UV_NBINS + kf] = 0;
            }
#endif
        }
#endif
#ifdef SINK_PHOTONMOMENTUM
        if(in.bh_active) {
            pre.bh_lum[p]   = in.bh_lum;
            pre.bh_angle[p] = in.bh_angle;
        } else {
            pre.bh_lum[p]   = 0;
            pre.bh_angle[p] = {0, 0, 0};
        }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
        pre.cr_inject[p] = in.cr_inject;
#endif
    }
#else
    (void) N;
#endif
}

static void precompute_free_(precomputed_t& pre)
{
#ifdef RT_USE_GRAVTREE
    if(pre.src_lum) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(pre.src_lum); pre.src_lum = NULL;}
#ifdef CHIMES_STELLAR_FLUXES
    if(pre.src_lum_G0)  {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(pre.src_lum_G0);  pre.src_lum_G0  = NULL;}
    if(pre.src_lum_ion) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(pre.src_lum_ion); pre.src_lum_ion = NULL;}
#endif
#endif
#ifdef SINK_PHOTONMOMENTUM
    if(pre.bh_lum)   {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(pre.bh_lum);   pre.bh_lum   = NULL;}
    if(pre.bh_angle) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(pre.bh_angle); pre.bh_angle = NULL;}
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    if(pre.cr_inject) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(pre.cr_inject); pre.cr_inject = NULL;}
#endif
}
} /* anonymous namespace */

/* ------------------------------------------------------------------ */
/* Father[i] mirror in SharedSpace.  Persistent grow-and-keep pool      */
/* (same idiom as the source-input pool above): grown only when NumPart */
/* grows, refilled from Father[] every refresh, freed when the tree is  */
/* freed (gpu_moment_refresh_release).                                   */
/* ------------------------------------------------------------------ */
static int *fmirror_persist_ = NULL;
static int  fmirror_cap_     = 0;   /* current capacity in particles */

static int *father_mirror_ensure_(int N)
{
    /* At least one entry: a rank holding no particles (a few-body run decomposed over more ranks than it
     * has busy particles) still builds a tree, and NULL is this function's failure signal. */
    if(fmirror_cap_ < N || !fmirror_persist_) {
        const int cap = (N > 1) ? N : 1;
        if(fmirror_persist_) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(fmirror_persist_); fmirror_persist_ = NULL;}
        fmirror_persist_ = (int *) mr_alloc<GIZMO_KOKKOS_SHARED_SPACE>("treescratch_moment_fmirror", (long)cap * sizeof(int));
        if(!fmirror_persist_) {printf("gpu_moment_refresh: Father mirror alloc failed\n"); endrun(913305); fmirror_cap_ = 0; return NULL;}
        fmirror_cap_ = cap;
    }
    /* Father[] only has All.TreeParticleSlots entries, while N counts every particle P[] holds, and
     * that can be the larger of the two once the particle capacity is raised mid-step.  Slots beyond
     * the tree's own are filled with the value the tree already uses for a particle it does not
     * contain, so consumers treat them as absent instead of reading past the array.  Imported ghosts
     * need no special handling here: their slots were not in the tree at its last build, so they
     * already carry that same value. */
    const int ncopy = (N < All.TreeParticleSlots) ? N : All.TreeParticleSlots;
    for(int i = 0; i < ncopy; i++) {fmirror_persist_[i] = Father[i];}
    for(int i = ncopy; i < N; i++) {fmirror_persist_[i] = -1;}
    return fmirror_persist_;
}

/* =================================================================== */
/* Bundle scratch Views + factor per-payload reductions into            */
/* KOKKOS_INLINE_FUNCTION helpers.  gpu_moment_refresh_topnodes()       */
/* reuses the exact same helpers for the topnode-subtree ancestor       */
/* re-sum, avoiding ~250 lines of duplicated #ifdef-guarded payload     */
/* logic.  All behavior here is bit-identical to the prior inline       */
/* implementation; this is purely a refactor.                          */
/* =================================================================== */
namespace {

using MrExSpace   = Kokkos::DefaultExecutionSpace;
using MrMemSpace  = MrExSpace::memory_space;
using MrScrSpace  = Kokkos::AnonymousSpace;
using MrUnmanaged = Kokkos::MemoryTraits<Kokkos::Unmanaged>;

/* Whether moment accumulators bind directly to the SharedSpace SoA, without the device scratch pool and the trailing
 * deep_copy: on HIP builds whose memory is host-coherent (MI300A: SharedSpace atomics in coherent HBM, without the MI250X
 * fabric penalty on HIPManaged atomics). Grace-Hopper could take the same path and CPU builds trivially could, but neither
 * has been timed or checked for it, so both keep the staged scratch. */
static inline bool mr_direct_bind_to_soa_(void)
{
#if defined(KOKKOS_ENABLE_HIP)   /* MI300A: coherent HBM shared by host and device */
    /* assumes XNACK on: gfx942:xnack+ code objects do not load with it off, so a run that gets here has it */
    if constexpr (Kokkos::SpaceAccessibility<MrExSpace, GIZMO_KOKKOS_SHARED_SPACE>::accessible) {return gizmo_gpu_memory_is_host_coherent() != 0;}
#endif
    return false;   /* CUDA (incl. Grace-Hopper) and CPU builds keep the staged scratch until timed and checked there */
}

/* The scratch is held as UNMANAGED Views over either the SharedSpace SoA directly
 * (when mr_direct_bind_to_soa_() is true; only pending[] uses raw_.pending) or a
 * persistent raw kokkos_malloc pool (mr_rawpool_t below) on discrete GPUs: the pool
 * gives grow-and-keep lifetime + finalize safety (raw pointers, freed via explicit
 * release, never a tracked View outliving Kokkos::finalize), while the Views keep
 * the kernel/accessor code unchanged.  The Views own nothing; they are rebound
 * (pointer + extent n) each refresh by mr_scratch_bind_. */
struct mr_scratch_t {
    Kokkos::View<int*,           MrMemSpace, MrUnmanaged> pending;
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> mass;
    Kokkos::View<Vec3<MyGravFloat>*, MrScrSpace, MrUnmanaged> s;
    Kokkos::View<Vec3<MyGravFloat>*, MrScrSpace, MrUnmanaged> vs;
    Kokkos::View<long*,          MrScrSpace, MrUnmanaged> Npart;
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> hmax;
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> vmax;
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> divVmax;
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> maxsoft;
    Kokkos::View<unsigned int*,  MrScrSpace, MrUnmanaged> bitflags;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> gasmass;
#endif
#ifdef RT_USE_GRAVTREE
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> stellar_lum;  /* [n * N_RT_FREQ_BINS] */
#ifdef CHIMES_STELLAR_FLUXES
    Kokkos::View<double*,        MrScrSpace, MrUnmanaged> chimes_G0;    /* [n * CHIMES_LOCAL_UV_NBINS] */
    Kokkos::View<double*,        MrScrSpace, MrUnmanaged> chimes_ion;
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    Kokkos::View<Vec3<MyGravFloat>*, MrScrSpace, MrUnmanaged> rt_s;
    Kokkos::View<Vec3<MyGravFloat>*, MrScrSpace, MrUnmanaged> rt_vs;
#endif
#ifdef SINK_PHOTONMOMENTUM
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> sink_lum;
    Kokkos::View<Vec3<MyGravFloat>*, MrScrSpace, MrUnmanaged> sink_lum_grad;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> cr_inject;
#endif
#ifdef SINK_CALC_DISTANCES
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> sink_mass;
    Kokkos::View<Vec3<MyGravFloat>*, MrScrSpace, MrUnmanaged> sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
    Kokkos::View<int*,           MrScrSpace, MrUnmanaged> N_SINK;
    Kokkos::View<Vec3<MyGravFloat>*, MrScrSpace, MrUnmanaged> sink_vel;
#endif
#if defined(SPECIAL_POINT_MOTION)
    Kokkos::View<Vec3<MyGravFloat>*, MrScrSpace, MrUnmanaged> sink_acc;
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> max_fbvel;
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> tidal;        /* [n * 6] */
#endif
#ifdef DM_SCALARFIELD_SCREENING
    Kokkos::View<MyGravFloat*,   MrScrSpace, MrUnmanaged> mass_dm;
    Kokkos::View<Vec3<MyGravFloat>*, MrScrSpace, MrUnmanaged> s_dm;
    Kokkos::View<Vec3<MyGravFloat>*, MrScrSpace, MrUnmanaged> vs_dm;
#endif
};

/* Persistent raw scratch pool (MrMemSpace) backing the unmanaged scratch Views.
 * Grow-and-keep; freed via gpu_moment_refresh_release().  Raw pointers, not
 * Views, so nothing tracked outlives Kokkos::finalize. */
struct mr_rawpool_t {
    int*               pending;
    MyGravFloat*       mass;
    Vec3<MyGravFloat>* s;
    Vec3<MyGravFloat>* vs;
    long*              Npart;
    MyGravFloat*       hmax;
    MyGravFloat*       vmax;
    MyGravFloat*       divVmax;
    MyGravFloat*       maxsoft;
    unsigned int*      bitflags;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    MyGravFloat*       gasmass;
#endif
#ifdef RT_USE_GRAVTREE
    MyGravFloat*       stellar_lum;
#ifdef CHIMES_STELLAR_FLUXES
    double*            chimes_G0;
    double*            chimes_ion;
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    Vec3<MyGravFloat>* rt_s;
    Vec3<MyGravFloat>* rt_vs;
#endif
#ifdef SINK_PHOTONMOMENTUM
    MyGravFloat*       sink_lum;
    Vec3<MyGravFloat>* sink_lum_grad;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    MyGravFloat*       cr_inject;
#endif
#ifdef SINK_CALC_DISTANCES
    MyGravFloat*       sink_mass;
    Vec3<MyGravFloat>* sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
    int*               N_SINK;
    Vec3<MyGravFloat>* sink_vel;
#endif
#if defined(SPECIAL_POINT_MOTION)
    Vec3<MyGravFloat>* sink_acc;
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    MyGravFloat*       max_fbvel;
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    MyGravFloat*       tidal;
#endif
#ifdef DM_SCALARFIELD_SCREENING
    MyGravFloat*       mass_dm;
    Vec3<MyGravFloat>* s_dm;
    Vec3<MyGravFloat>* vs_dm;
#endif
};

static mr_rawpool_t raw_     = {};
static int          raw_cap_ = 0;   /* capacity in nodes */

/* Free every allocated pool buffer.  Visits the same #ifdef field set as the
 * struct; idempotent (NULL-checked), used both on grow and at teardown. */
static void mr_rawpool_free_(void)
{
#define MRFREE(p) do { if(raw_.p) { Kokkos::kokkos_free<MrMemSpace>(raw_.p); raw_.p = NULL; } } while(0)
    MRFREE(pending); MRFREE(mass);    MRFREE(s);       MRFREE(vs);     MRFREE(Npart);
    MRFREE(hmax);    MRFREE(vmax);    MRFREE(divVmax); MRFREE(maxsoft); MRFREE(bitflags);
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    MRFREE(gasmass);
#endif
#ifdef RT_USE_GRAVTREE
    MRFREE(stellar_lum);
#ifdef CHIMES_STELLAR_FLUXES
    MRFREE(chimes_G0); MRFREE(chimes_ion);
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    MRFREE(rt_s); MRFREE(rt_vs);
#endif
#ifdef SINK_PHOTONMOMENTUM
    MRFREE(sink_lum); MRFREE(sink_lum_grad);
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    MRFREE(cr_inject);
#endif
#ifdef SINK_CALC_DISTANCES
    MRFREE(sink_mass); MRFREE(sink_pos);
#if defined(SINK_NODE_MOTION_TRACKED)
    MRFREE(N_SINK); MRFREE(sink_vel);
#endif
#if defined(SPECIAL_POINT_MOTION)
    MRFREE(sink_acc);
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    MRFREE(max_fbvel);
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    MRFREE(tidal);
#endif
#ifdef DM_SCALARFIELD_SCREENING
    MRFREE(mass_dm); MRFREE(s_dm); MRFREE(vs_dm);
#endif
#undef MRFREE
}

/* Grow the raw pool to hold at least n nodes (no shrink).  When direct_soa is true,
 * only raw_.pending is allocated in MrMemSpace and all moment payloads live directly
 * in the SharedSpace SoA.  On any allocation failure frees the whole pool and leaves
 * capacity invalid (0). */
static int mr_rawpool_ensure_(int n, bool direct_soa)
{
    if(raw_cap_ >= n && (direct_soa || raw_.mass != NULL)) {return 0;}  /* capacity already sufficient: reuse */
    mr_rawpool_free_();                  /* drop the smaller or pending-only pool before growing */
    int fail = 0;
/* Stop asking once one request has failed: the node is out of memory at the size this pool
 * needs, and the remaining fields would only add to the pressure before the caller stops. */
#define MRALLOC(p, count) do { \
        if(!fail) { \
            raw_.p = (decltype(raw_.p)) mr_alloc<MrMemSpace>("treescratch_moment_raw_" #p, (long)(count) * sizeof(*raw_.p)); \
            if(!raw_.p) { fail = 1; } } } while(0)
    MRALLOC(pending, n);
    if(!direct_soa) {
        MRALLOC(mass, n);    MRALLOC(s, n);       MRALLOC(vs, n);     MRALLOC(Npart, n);
        MRALLOC(hmax, n);    MRALLOC(vmax, n);    MRALLOC(divVmax, n); MRALLOC(maxsoft, n); MRALLOC(bitflags, n);
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
        MRALLOC(gasmass, n);
#endif
#ifdef RT_USE_GRAVTREE
        MRALLOC(stellar_lum, (long)n * N_RT_FREQ_BINS);
#ifdef CHIMES_STELLAR_FLUXES
        MRALLOC(chimes_G0, (long)n * CHIMES_LOCAL_UV_NBINS); MRALLOC(chimes_ion, (long)n * CHIMES_LOCAL_UV_NBINS);
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
        MRALLOC(rt_s, n); MRALLOC(rt_vs, n);
#endif
#ifdef SINK_PHOTONMOMENTUM
        MRALLOC(sink_lum, n); MRALLOC(sink_lum_grad, n);
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
        MRALLOC(cr_inject, n);
#endif
#ifdef SINK_CALC_DISTANCES
        MRALLOC(sink_mass, n); MRALLOC(sink_pos, n);
#if defined(SINK_NODE_MOTION_TRACKED)
        MRALLOC(N_SINK, n); MRALLOC(sink_vel, n);
#endif
#if defined(SPECIAL_POINT_MOTION)
        MRALLOC(sink_acc, n);
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
        MRALLOC(max_fbvel, n);
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
        MRALLOC(tidal, (long)n * 6);
#endif
#ifdef DM_SCALARFIELD_SCREENING
        MRALLOC(mass_dm, n); MRALLOC(s_dm, n); MRALLOC(vs_dm, n);
#endif
    }
#undef MRALLOC
    if(fail) {printf("gpu_moment_refresh: scratch pool alloc failed\n"); endrun(913306); mr_rawpool_free_(); raw_cap_ = 0; return 1;}
    raw_cap_ = n;
    return 0;
}

/* Bind the scratch Views (extent n) either directly over the SharedSpace SoA
 * (direct_soa == true) or over the persistent raw pool (direct_soa == false).
 * Returns 1 on allocation failure (pool left freed/invalid). */
static int mr_scratch_bind_(mr_scratch_t& scr, struct gpu_gravity_tree_soa_t *soa, int n, bool direct_soa)
{
    if(mr_rawpool_ensure_(n, direct_soa) != 0) {return 1;}
    scr.pending = decltype(scr.pending)(raw_.pending, n);
#define MRBIND_SEL(scr_f, soa_f, ext) scr.scr_f = decltype(scr.scr_f)((direct_soa ? soa->soa_f : raw_.scr_f), (ext))
    MRBIND_SEL(mass,     mass,     n);
    MRBIND_SEL(s,        s,        n);
    MRBIND_SEL(vs,       node_vs,  n);
    MRBIND_SEL(Npart,    N_part,   n);
    MRBIND_SEL(hmax,     hmax,     n);
    MRBIND_SEL(vmax,     vmax,     n);
    MRBIND_SEL(divVmax,  divVmax,  n);
    MRBIND_SEL(maxsoft,  maxsoft,  n);
    MRBIND_SEL(bitflags, bitflags, n);
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    MRBIND_SEL(gasmass,  gasmass,  n);
#endif
#ifdef RT_USE_GRAVTREE
    MRBIND_SEL(stellar_lum, stellar_lum, (long)n * N_RT_FREQ_BINS);
#ifdef CHIMES_STELLAR_FLUXES
    MRBIND_SEL(chimes_G0,  chimes_stellar_lum_G0,  (long)n * CHIMES_LOCAL_UV_NBINS);
    MRBIND_SEL(chimes_ion, chimes_stellar_lum_ion, (long)n * CHIMES_LOCAL_UV_NBINS);
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    MRBIND_SEL(rt_s,  rt_source_lum_s,  n);
    MRBIND_SEL(rt_vs, rt_source_lum_vs, n);
#endif
#ifdef SINK_PHOTONMOMENTUM
    MRBIND_SEL(sink_lum,      sink_lum,      n);
    MRBIND_SEL(sink_lum_grad, sink_lum_grad, n);
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    MRBIND_SEL(cr_inject, cr_injection, n);
#endif
#ifdef SINK_CALC_DISTANCES
    MRBIND_SEL(sink_mass, sink_mass, n);
    MRBIND_SEL(sink_pos,  sink_pos,  n);
#if defined(SINK_NODE_MOTION_TRACKED)
    MRBIND_SEL(N_SINK,    N_SINK,    n);
    MRBIND_SEL(sink_vel,  sink_vel,  n);
#endif
#if defined(SPECIAL_POINT_MOTION)
    MRBIND_SEL(sink_acc,  sink_acc,  n);
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    MRBIND_SEL(max_fbvel, MaxFeedbackVel, n);
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    MRBIND_SEL(tidal, tidal_tensorps, (long)n * 6);
#endif
#ifdef DM_SCALARFIELD_SCREENING
    MRBIND_SEL(mass_dm, mass_dm, n);
    MRBIND_SEL(s_dm,    s_dm,    n);
    MRBIND_SEL(vs_dm,   vs_dm,   n);
#endif
#undef MRBIND_SEL
    return 0;
}

/* Adapters between this venue's scratch Views and the shared moment kernel's POD interface
 * (gravtree_moment_kernel.h).  mr_ref_ points a moment_node_ref at one node's scratch slots (the
 * array payloads as their per-node base); mr_child_accum_ reads a settled child slot into a by-value
 * accumulator for the bottom-up propagate.  Pure pointer/loads — bit-identical to the prior inline
 * scratch accesses. */
KOKKOS_INLINE_FUNCTION
static moment_node_ref<MyGravFloat> mr_ref_(const mr_scratch_t& scr, int k)
{
    moment_node_ref<MyGravFloat> r;
    r.mass     = &scr.mass(k);
    r.s        = &scr.s(k);
    r.vs       = &scr.vs(k);
    r.Npart    = &scr.Npart(k);
    r.hmax     = &scr.hmax(k);
    r.vmax     = &scr.vmax(k);
    r.divVmax  = &scr.divVmax(k);
    r.maxsoft  = &scr.maxsoft(k);
    r.bitflags = &scr.bitflags(k);
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    r.gasmass  = &scr.gasmass(k);
#endif
#ifdef RT_USE_GRAVTREE
    r.stellar_lum = &scr.stellar_lum((long)k * N_RT_FREQ_BINS);
#ifdef CHIMES_STELLAR_FLUXES
    r.chimes_G0  = &scr.chimes_G0 ((long)k * CHIMES_LOCAL_UV_NBINS);
    r.chimes_ion = &scr.chimes_ion((long)k * CHIMES_LOCAL_UV_NBINS);
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    r.rt_s  = &scr.rt_s(k);
    r.rt_vs = &scr.rt_vs(k);
#endif
#ifdef SINK_PHOTONMOMENTUM
    r.sink_lum      = &scr.sink_lum(k);
    r.sink_lum_grad = &scr.sink_lum_grad(k);
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    r.cr_inject = &scr.cr_inject(k);
#endif
#ifdef SINK_CALC_DISTANCES
    r.sink_mass = &scr.sink_mass(k);
    r.sink_pos  = &scr.sink_pos(k);
#if defined(SINK_NODE_MOTION_TRACKED)
    r.N_SINK   = &scr.N_SINK(k);
    r.sink_vel = &scr.sink_vel(k);
#endif
#if defined(SPECIAL_POINT_MOTION)
    r.sink_acc = &scr.sink_acc(k);
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    r.max_fbvel = &scr.max_fbvel(k);
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    r.tidal = &scr.tidal((long)k * 6);
#endif
#ifdef DM_SCALARFIELD_SCREENING
    r.mass_dm = &scr.mass_dm(k);
    r.s_dm    = &scr.s_dm(k);
    r.vs_dm   = &scr.vs_dm(k);
#endif
    return r;
}

KOKKOS_INLINE_FUNCTION
static moment_node_accum<MyGravFloat> mr_child_accum_(const mr_scratch_t& scr, int curr)
{
    moment_node_accum<MyGravFloat> c = {};
    /* The types this child holds.  They live in its bitflags rather than in a payload of their
     * own, so unlike every other field they have to be read back from there -- without this the
     * union stops one level above the leaves and every node higher up claims to hold nothing. */
    c.type_mask = NODE_TYPE_PRESENCE(scr.bitflags(curr));
    c.mass    = scr.mass(curr);
    c.s       = scr.s(curr);
    c.vs      = scr.vs(curr);
    c.Npart   = scr.Npart(curr);
    c.hmax    = scr.hmax(curr);
    c.vmax    = scr.vmax(curr);
    c.divVmax = scr.divVmax(curr);
    c.maxsoft = scr.maxsoft(curr);
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    c.gasmass = scr.gasmass(curr);
#endif
#ifdef RT_USE_GRAVTREE
    for(int b = 0; b < N_RT_FREQ_BINS; b++) {c.stellar_lum[b] = scr.stellar_lum((long)curr * N_RT_FREQ_BINS + b);}
#ifdef CHIMES_STELLAR_FLUXES
    for(int b = 0; b < CHIMES_LOCAL_UV_NBINS; b++) {
        c.chimes_G0 [b] = scr.chimes_G0 ((long)curr * CHIMES_LOCAL_UV_NBINS + b);
        c.chimes_ion[b] = scr.chimes_ion((long)curr * CHIMES_LOCAL_UV_NBINS + b);
    }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    c.rt_s  = scr.rt_s(curr);
    c.rt_vs = scr.rt_vs(curr);
#endif
#ifdef SINK_PHOTONMOMENTUM
    c.sink_lum      = scr.sink_lum(curr);
    c.sink_lum_grad = scr.sink_lum_grad(curr);
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    c.cr_inject = scr.cr_inject(curr);
#endif
#ifdef SINK_CALC_DISTANCES
    c.sink_mass = scr.sink_mass(curr);
    c.sink_pos  = scr.sink_pos(curr);
#if defined(SINK_NODE_MOTION_TRACKED)
    c.N_SINK   = scr.N_SINK(curr);
    c.sink_vel = scr.sink_vel(curr);
#endif
#if defined(SPECIAL_POINT_MOTION)
    c.sink_acc = scr.sink_acc(curr);
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    c.max_fbvel = scr.max_fbvel(curr);
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    for(int kk = 0; kk < 6; kk++) {c.tidal[kk] = scr.tidal((long)curr * 6 + kk);}
#endif
#ifdef DM_SCALARFIELD_SCREENING
    c.mass_dm = scr.mass_dm(curr);
    c.s_dm    = scr.s_dm(curr);
    c.vs_dm   = scr.vs_dm(curr);
#endif
    return c;
}

/* Helper: zero per-node payload accumulators at slot k.  The shared
 * moment_accum_zero (gravtree_moment_kernel.h) keeps the topology and
 * import-state bits (TOPLEVEL / INTERNAL_TOPLEVEL / DEPENDS_ON_LOCAL_
 * ELEMENT / SUBTREE_NOT_IMPORTED) and clears the rest. */
KOKKOS_INLINE_FUNCTION
static void mr_zero_payloads_(const mr_scratch_t& scr, int k, unsigned int saved_bitflags)
{
    moment_accum_zero<MyGravFloat>(mr_ref_(scr, k), saved_bitflags);
}

/* Helper: bottom-up child→parent propagation.  Atomically adds curr's
 * accumulated moments + max-reduces hmax/vmax/divVmax/maxsoft into kp.
 * Used by Kernel 4 (walk-up); also reused for the topnode-subtree
 * ancestor re-sum after MPI pseudodata exchange. */
KOKKOS_INLINE_FUNCTION
static void mr_propagate_to_parent_(const mr_scratch_t& scr, int curr, int kp)
{
    moment_accum_add_child_raw<moment_atomic_ops, MyGravFloat>(mr_ref_(scr, kp), mr_child_accum_(scr, curr));
}

/* Finalize a node: turn the mass-weighted sums into stored normalized payloads + patch
 * BITFLAG_MULTIPLEPARTICLES.  `center` is the node's geometric center (COM fallback when the weight
 * is zero).  Delegates to the shared moment_finalize (gravtree_moment_kernel.h); the scratch
 * bitflags carry the topology bits, so the multiple-particles bit is patched in place via the ref. */
KOKKOS_INLINE_FUNCTION
static void mr_normalize_payloads_(const mr_scratch_t& scr, int k, const Vec3<MyFloat>& center)
{
    moment_finalize<MyGravFloat>(mr_ref_(scr, k),
                                 Vec3<MyGravFloat>{(MyGravFloat) center[0],
                                                   (MyGravFloat) center[1],
                                                   (MyGravFloat) center[2]});
}

/* Pending-counter init launcher.  For each k in [0..n_iter), atomically
 * increments pending[father(k) - tree_base] when father falls within
 * [range_lo, range_hi).  The topnode-subtree variant passes a
 * restricted iteration range + filter. */
/* Pre-allocated labels for Kokkos launches/fences so host OOM cannot throw while
 * constructing a temporary std::string and unwind past forcetree.cc's collective stop poll. */
static const std::string g_lbl_mr_pending_init("mr_pending_init");
static const std::string g_lbl_mr_zero_payloads("mr_zero_payloads");
static const std::string g_lbl_mr_part_accum("mr_part_accum");
static const std::string g_lbl_mr_walk_up("mr_walk_up");
static const std::string g_lbl_mr_normalize("mr_normalize");
static const std::string g_lbl_mr_writeback_aos("moment_writeback_to_aos");
static const std::string g_lbl_mr_fence("mr_moment_refresh_fence");
static const std::string g_lbl_mr_recover("mr_moment_refresh_recover");

static int mr_handle_exception(const char *stage, const char *detail)
{
    try {
        Kokkos::fence(g_lbl_mr_recover);
    } catch(...) {
        gizmo_fatal_hard_exit_reviewed(90000074, "gpu_moment_refresh: recovery fence failed",
                                       __FILE__, __LINE__, __FUNCTION__);
    }
    fprintf(stderr, "[gpu_moment_refresh] %s exception on rank %d: %s\n",
            stage ? stage : "unknown", ThisTask, detail ? detail : "unknown");
    fflush(stderr);
    return 1;
}

static void mr_pending_init_launch_(Kokkos::View<int*, MrMemSpace, MrUnmanaged> pending,
                                     int *father_soa, int tree_base,
                                     int n_iter, int range_lo, int range_hi)
{
    Kokkos::parallel_for(g_lbl_mr_pending_init, n_iter, KOKKOS_LAMBDA(int k) {
        int f = father_soa[k];
        if(f >= range_lo && f < range_hi) {
            Kokkos::atomic_inc(&pending(f - tree_base));
        }
    });
}

} /* anonymous namespace (moment-refresh helpers) */

/* =================================================================== */
/*  Main entry: gpu_moment_refresh                                      */
/* =================================================================== */
extern "C" int gpu_moment_refresh(int active_root_node)
{
    (void) active_root_node; /* reserved hook, currently unused */
    if(Numnodestree <= 0) {return 0;}

    int n          = Numnodestree;       /* number of internal nodes [0..n) in SoA */
    int tree_base    = All.TreeNodeIndexBase;
    int N          = NumPart;

    /* ---------------- 1. arenas / SoA / per-particle precompute -------- */
    gpu_particles_arena_set_site("gpu_moment_refresh(pre-precompute)");
    gpu_particles_arena_acquire(N, P, CellP);
    struct particle_data *P_dev = gpu_particles_arena_P();
    struct gas_cell_data *CellP_dev = gpu_particles_arena_CellP();
    if(!P_dev) {printf("gpu_moment_refresh: arena P_dev null\n"); return 1;}

    /* Tree SoA storage must already be allocated; the GPU build pipeline
     * (gpu_nextnode_backup_suns + topology emit/finalize kernels) populated
     * topology fields (sibling, nextnode, father, center, len, bitflags)
     * directly in the SoA before this kernel runs.  We overwrite the
     * moments here. */
    int min_nodes = MaxNodes + 1;
    gpu_gravity_tree_acquire(min_nodes, Nodes_base, Extnodes_base);
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa) {printf("gpu_moment_refresh: SoA null\n"); return 1;}

    if(precompute_ensure_(N) != 0) {pre_valid_flag_ = 0; pre_valid_npart_ = 0; return 1;}   /* soft bad-stop: ensure freed the pool on failure; caller (forcetree) drains at next poll */
    pre_valid_flag_ = 0;
    pre_valid_npart_ = 0;
    precompute_fill_(N);
    pre_valid_npart_ = N;
    pre_valid_flag_ = 1;
    /* Father[] is allocated in GIZMO_KOKKOS_SHARED_SPACE by gpu_father_alloc() and freshly
     * populated on device by topo_father_main / leaf_chain_fathers.  Read it directly only when
     * gpu_father_is_shared_ptr(Father) confirms it is that SharedSpace block (excluding host
     * mymalloc Father arrays such as Subfind's) and N <= All.TreeParticleSlots; otherwise fall
     * back to father_mirror_ensure_. */
    int *fmirror = (gpu_father_is_shared_ptr(Father) && N <= All.TreeParticleSlots) ? Father : father_mirror_ensure_(N);
    if(!fmirror) {return 1;}   /* soft bad-stop: persistent pools kept; caller drains at next poll */

    /* ---------------- 2. device-local or direct-SoA scratch ------------ */
    /* Bundled into mr_scratch_t so the per-payload helpers (zero /
     * propagate / normalize / pending_init) above can be reused unchanged
     * by gpu_moment_refresh_topnodes().  Where mr_direct_bind_to_soa_() allows
     * it (HIP builds on host-coherent memory: MI300A), bind scr.* directly to
     * soa->* and skip the duplicate pool + deep_copy pass. */
    const bool direct_soa = mr_direct_bind_to_soa_();
    mr_scratch_t scr;
    if(mr_scratch_bind_(scr, soa, n, direct_soa) != 0) {return 1;}   /* soft bad-stop: pool freed by ensure on failure; caller drains at next poll */

    /* SoA pointers captured into the lambdas (raw pointers; SharedSpace is
     * accessible from device). The SoA `father`/`bitflags` carry topology
     * already seeded by gpu_gravity_tree_acquire above. */
    int          *father_soa   = soa->father;
    unsigned int *bitflags_soa = soa->bitflags;
    Vec3<MyFloat> *center_soa  = soa->center;

    /* ---------------- Kernel 1: zero scratch + pending ----------------- */
    /* pending is initialized to 1 (resident-thread slot); Kernel 2 adds
     * one more for each internal-node child.  In Kernel 4 each thread
     * claims its starting node with atomic_fetch_sub; only the last to
     * arrive (prev==1) proceeds upward.  The +1 prevents the race where
     * a late resident thread and the bottom-up walk both see pending==0
     * and double-count the node. */
    /* Fuse pending=1 initialization into mr_zero_payloads to avoid a separate
     * blocking 2-arg deep_copy launch and its implicit fences. */
    double maxKR = All.MaxKernelRadius;
#ifdef SINK_PHOTONMOMENTUM
    MyFloat       *bh_lum_   = pre_persist_.bh_lum;
    Vec3<MyFloat> *bh_angle_ = pre_persist_.bh_angle;
#endif
#ifdef RT_USE_GRAVTREE
    MyFloat *src_lum_ = pre_persist_.src_lum;
#ifdef CHIMES_STELLAR_FLUXES
    double  *src_lum_G0_  = pre_persist_.src_lum_G0;
    double  *src_lum_ion_ = pre_persist_.src_lum_ion;
#endif
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    MyFloat *cr_inj_ = pre_persist_.cr_inject;
#endif
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        Kokkos::parallel_for(g_lbl_mr_zero_payloads, n, KOKKOS_LAMBDA(int k) {
            scr.pending(k) = 1;
            mr_zero_payloads_(scr, k, bitflags_soa[k]);
        });

        /* ---------------- Kernel 2: pending counter init ------------------- */
        mr_pending_init_launch_(scr.pending, father_soa, tree_base, n,
                                 tree_base, tree_base + n);

        /* ---------------- Kernel 3: particle pass -------------------------- */
        Kokkos::parallel_for(g_lbl_mr_part_accum, N, KOKKOS_LAMBDA(int i) {
        int f = fmirror[i];
        if(f < tree_base || f >= tree_base + n) {return;}
        int k = f - tree_base;
        const struct particle_data *pa = &P_dev[i];

        /* Load this leaf's fields + per-particle precomputes into the shared kernel's POD (native
         * double; weighted products are formed at double precision inside the helper).  The gates and
         * formulas live in moment_source_from_particle. */
        moment_particle_src<MyGravFloat> ps = {};
        ps.mass = pa->GravitatingMass();
        for(int kk = 0; kk < 3; kk++) {ps.pos[kk] = pa->Pos[kk]; ps.vel[kk] = pa->Vel[kk];}
        ps.motion_bound      = particle_motion_speed_bound(i, P_dev, CellP_dev);
        ps.type              = (int) pa->Type;
        ps.kernel_radius     = pa->KernelRadius;
        ps.max_kernel_radius = maxKR;
        ps.force_softening   = gpu_force_softening_kernelradius(P_dev, i);
        ps.particle_divvel   = particle_radius_growth_rate(i, P_dev);
        ps.radius_drifts     = particle_radius_drifts_with_divergence_P(i, P_dev);
#if defined(SINK_ALPHADISK_ACCRETION) && defined(RT_USE_TREECOL_FOR_NH)
        ps.sink_mass_reservoir = pa->Sink_Mass_Reservoir;
#endif
#ifdef RT_USE_GRAVTREE
        for(int b = 0; b < N_RT_FREQ_BINS; b++) {ps.src_lum[b] = src_lum_[(long)i * N_RT_FREQ_BINS + b];}
#ifdef CHIMES_STELLAR_FLUXES
        for(int b = 0; b < CHIMES_LOCAL_UV_NBINS; b++) {
            ps.src_lum_G0 [b] = src_lum_G0_ [(long)i * CHIMES_LOCAL_UV_NBINS + b];
            ps.src_lum_ion[b] = src_lum_ion_[(long)i * CHIMES_LOCAL_UV_NBINS + b];
        }
#endif
#endif
#ifdef SINK_PHOTONMOMENTUM
        ps.bh_lum = bh_lum_[i];
        for(int kk = 0; kk < 3; kk++) {ps.bh_angle[kk] = bh_angle_[i][kk];}
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
        ps.cr_inject = cr_inj_[i];
#endif
#if defined(SPECIAL_POINT_MOTION)
        for(int kk = 0; kk < 3; kk++) {ps.acc_prevstep[kk] = pa->Acc_Total_PrevStep[kk];}
#endif
#if defined(SINK_CALC_DISTANCES) && defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
        ps.max_feedback_vel = pa->MaxFeedbackVel;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
        for(int kk = 0; kk < 6; kk++) {ps.tidal_prevstep[kk] = pa->tidal_tensorps_prevstep.data[kk];}
#endif

        moment_accum_add_particle<moment_atomic_ops, MyGravFloat>(mr_ref_(scr, k), ps);
    });

        /* ---------------- Kernel 4: bottom-up walk via father chain -------- */
        /* The counter hands a node to whichever thread arrives last, and that thread then reads its
         * children's accumulated payloads with plain loads. The payload adds are atomic, but Kokkos
         * atomics are relaxed: the decrement orders nothing, so on a device whose caches are not
         * coherent the winner can read values that predate the losers' contributions. x86 and OpenMP
         * get the ordering for free from the hardware model, which is why only the device backend
         * miscounts. Make it explicit: release before signalling a parent, acquire after winning one. */
        Kokkos::parallel_for(g_lbl_mr_walk_up, n, KOKKOS_LAMBDA(int k0) {
            if(Kokkos::atomic_fetch_sub(&scr.pending(k0), 1) != 1) {return;}
            Kokkos::memory_fence();   /* acquire: this node's children are visible before we read them */
            int curr = k0;
            while(true) {
                int f = father_soa[curr];
                if(f < tree_base || f >= tree_base + n) {return;}
                int kp = f - tree_base;
                mr_propagate_to_parent_(scr, curr, kp);
                Kokkos::memory_fence();   /* release: our contribution lands before the count can hand kp on */
                int prev = Kokkos::atomic_fetch_sub(&scr.pending(kp), 1);
                if(prev != 1) {return;}
                Kokkos::memory_fence();   /* acquire: all of kp's children are visible before the next lap */
                curr = kp;
            }
        });

        /* ---------------- Kernel 5: normalize ------------------------------ */
        Kokkos::parallel_for(g_lbl_mr_normalize, n, KOKKOS_LAMBDA(int k) {
            mr_normalize_payloads_(scr, k, center_soa[k]);
        });

        Kokkos::fence(g_lbl_mr_fence);
    } catch(const std::exception &e) {
        return mr_handle_exception("mr_moment_refresh", e.what());
    } catch(...) {
        return mr_handle_exception("mr_moment_refresh", "unknown");
    }
    if(gizmo_gpu_check_last_error("mr_moment_refresh", n) != 0) {return 1;}

    /* ---------------- Bulk deep-copy scratch → SharedSpace SoA -------- */
    /* Skipped when scr.* is already bound directly over soa->*.
     * On the staged path, enqueue all scratch -> SharedSpace SoA copies
     * asynchronously on the default execution space; gpu_moment_writeback_to_aos(n)
     * immediately below runs in-order on the same default execution space and
     * fences upon completion. */
    if(!direct_soa) {
        try {
            using UV_unmanaged = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
            const Kokkos::DefaultExecutionSpace mr_ex;
            auto cp = [&mr_ex](auto *dst, const auto *src_p, size_t cnt) {
                using ValT = std::remove_const_t<std::remove_pointer_t<decltype(src_p)>>;
                Kokkos::deep_copy(mr_ex,
                                  Kokkos::View<ValT*, GIZMO_KOKKOS_SHARED_SPACE, UV_unmanaged>(dst, cnt),
                                  Kokkos::View<const ValT*, MrMemSpace, UV_unmanaged>(src_p, cnt));
            };

            cp(soa->mass,    raw_.mass,    (size_t)n);
            cp(soa->s,       raw_.s,       (size_t)n);
            cp(soa->node_vs, raw_.vs,      (size_t)n);
            cp(soa->N_part,  raw_.Npart,   (size_t)n);
            cp(soa->hmax,    raw_.hmax,    (size_t)n);
            cp(soa->vmax,    raw_.vmax,    (size_t)n);
            cp(soa->divVmax, raw_.divVmax, (size_t)n);
            cp(soa->maxsoft, raw_.maxsoft, (size_t)n);
            cp(soa->bitflags,raw_.bitflags,(size_t)n);
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
            cp(soa->gasmass, raw_.gasmass, (size_t)n);
#endif
#ifdef RT_USE_GRAVTREE
            cp(soa->stellar_lum, raw_.stellar_lum, (size_t)n * N_RT_FREQ_BINS);
#ifdef CHIMES_STELLAR_FLUXES
            cp(soa->chimes_stellar_lum_G0,  raw_.chimes_G0,  (size_t)n * CHIMES_LOCAL_UV_NBINS);
            cp(soa->chimes_stellar_lum_ion, raw_.chimes_ion, (size_t)n * CHIMES_LOCAL_UV_NBINS);
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
            cp(soa->rt_source_lum_s,  raw_.rt_s,  (size_t)n);
            cp(soa->rt_source_lum_vs, raw_.rt_vs, (size_t)n);
#endif
#ifdef SINK_PHOTONMOMENTUM
            cp(soa->sink_lum,      raw_.sink_lum,      (size_t)n);
            cp(soa->sink_lum_grad, raw_.sink_lum_grad, (size_t)n);
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
            cp(soa->cr_injection, raw_.cr_inject, (size_t)n);
#endif
#ifdef SINK_CALC_DISTANCES
            cp(soa->sink_mass, raw_.sink_mass, (size_t)n);
            cp(soa->sink_pos,  raw_.sink_pos,  (size_t)n);
#if defined(SINK_NODE_MOTION_TRACKED)
            cp(soa->N_SINK,    raw_.N_SINK,    (size_t)n);
            cp(soa->sink_vel,  raw_.sink_vel,  (size_t)n);
#endif
#if defined(SPECIAL_POINT_MOTION)
            cp(soa->sink_acc,  raw_.sink_acc,  (size_t)n);
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
            cp(soa->MaxFeedbackVel, raw_.max_fbvel, (size_t)n);
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
            cp(soa->tidal_tensorps, raw_.tidal, (size_t)n * 6);
#endif
#ifdef DM_SCALARFIELD_SCREENING
            cp(soa->mass_dm, raw_.mass_dm, (size_t)n);
            cp(soa->s_dm,    raw_.s_dm,    (size_t)n);
            cp(soa->vs_dm,   raw_.vs_dm,   (size_t)n);
#endif
        } catch(const std::exception &e) {
            return mr_handle_exception("mr_staged_copy", e.what());
        } catch(...) {
            return mr_handle_exception("mr_staged_copy", "unknown");
        }
    } else {
        /* First direct call: one copy at the staged path's copy point, so the HIP runtime opens its copy-engine queue before
           the staging streams exist, as on the staged path; otherwise it opens one more (~133 MB host memory per rank).
           1 MiB because small copies (4 KiB and below on MI300A) run as a kernel and open no copy-engine queue. */
        static bool queue_warmed = false;
        if(!queue_warmed) {
            constexpr size_t warmup_elems = 262144;
            constexpr size_t warmup_bytes = warmup_elems * sizeof(int);
            int *wsrc = (int *) mr_alloc<MrMemSpace>("mr_queue_warmup_src", warmup_bytes);
            int *wdst = wsrc ? (int *) mr_alloc<GIZMO_KOKKOS_SHARED_SPACE>("mr_queue_warmup_dst", warmup_bytes) : NULL;
            if(!wsrc || !wdst) {
                if(wdst) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(wdst);}
                if(wsrc) {Kokkos::kokkos_free<MrMemSpace>(wsrc);}
                printf("gpu_moment_refresh: queue warmup alloc failed\n");
                endrun(913306);
                return 1;
            }
            int warmup_ok = 1;
            try {
                using UV_unmanaged = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
                Kokkos::deep_copy(Kokkos::View<int*, GIZMO_KOKKOS_SHARED_SPACE, UV_unmanaged>(wdst, warmup_elems),
                                  Kokkos::View<const int*, MrMemSpace, UV_unmanaged>(wsrc, warmup_elems));
                Kokkos::fence(g_lbl_mr_fence);
            } catch(const std::exception &e) {
                (void) mr_handle_exception("mr_queue_warmup", e.what());
                warmup_ok = 0;
            } catch(...) {
                (void) mr_handle_exception("mr_queue_warmup", "unknown");
                warmup_ok = 0;
            }
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(wdst);
            Kokkos::kokkos_free<MrMemSpace>(wsrc);
            if(!warmup_ok) {return 1;}
            queue_warmed = true;
        }
    }

    /* ---------------- AoS write-back ---------------------------------- */
    gpu_moment_writeback_to_aos(n);
    if(gizmo_controlled_stop_local_reason()) {return 1;}

    /* ---------------- cleanup ----------------------------------------- */
    /* The source-input + Father-mirror pools are persistent (grow-and-keep);
     * they are reused next refresh and freed when the tree is freed
     * (gpu_moment_refresh_release).  No per-call free here. */
    (void) fmirror;

    return 0;
}

/* =================================================================== */
/* Free the persistent gpu_moment_refresh scratch pools.  Reached through */
/* gpu_gravity_tree_release() (alongside the SoA + force-drift pools),    */
/* which force_treefree() calls, so these pools are dropped and regrown   */
/* once per tree epoch rather than held for the whole run.                */
/* =================================================================== */
extern "C" void gpu_moment_refresh_release(void)
{
    precompute_free_(pre_persist_);
    pre_cap_ = 0;
    pre_valid_npart_ = 0;
    pre_valid_flag_ = 0;
    if(fmirror_persist_) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(fmirror_persist_); fmirror_persist_ = NULL;}
    fmirror_cap_ = 0;
    mr_rawpool_free_();
    raw_cap_ = 0;
}

extern "C" struct gpu_moment_refresh_precomputed_view_t gpu_moment_refresh_precomputed_view(void)
{
    struct gpu_moment_refresh_precomputed_view_t v = {};
    if(!pre_valid_flag_) {return v;}
    v.npart = pre_valid_npart_;
    v.valid = 1;
#ifdef RT_USE_GRAVTREE
    v.src_lum = pre_persist_.src_lum;
    if(v.npart > 0 && !v.src_lum) {v.valid = 0;}
#ifdef CHIMES_STELLAR_FLUXES
    v.src_lum_G0  = pre_persist_.src_lum_G0;
    v.src_lum_ion = pre_persist_.src_lum_ion;
    if(v.npart > 0 && (!v.src_lum_G0 || !v.src_lum_ion)) {v.valid = 0;}
#endif
#endif
#ifdef SINK_PHOTONMOMENTUM
    v.bh_lum   = pre_persist_.bh_lum;
    v.bh_angle = pre_persist_.bh_angle;
    if(v.npart > 0 && (!v.bh_lum || !v.bh_angle)) {v.valid = 0;}
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    v.cr_inject = pre_persist_.cr_inject;
    if(v.npart > 0 && !v.cr_inject) {v.valid = 0;}
#endif
    return v;
}

/* =================================================================== */
/* Bulk SoA → Nodes[]/Extnodes[] AoS write-back, so the CPU pseudo     */
/* path and the host readers of the node records pick up the new       */
/* moments.  One kernel over the local nodes (threaded on the host in  */
/* builds without a GPU).  Callers fence the SoA writes before this.   */
/* =================================================================== */
/* One node of the SoA -> AoS write-back: copies and casts only.  nodes/extnodes are the unshifted arrays
 * (Nodes_base, Extnodes_base), so k is both the SoA and the array index. */
KOKKOS_INLINE_FUNCTION static void mr_writeback_node_(const struct gpu_gravity_tree_soa_t &soa, struct NODE *nodes,
                                                      struct extNODE *extnodes, int k)
{
    /* The host stamped every node current before this refresh (forcetree.cc, the reset
     * that mirrors the build's moment pass), and the kernel above just recomputed vmax.
     * The device walk widens a node's stored length from the time that length describes,
     * using vmax; so the length and its time go to the mirror together with the new
     * moments, or the mirror is left pairing a fresh vmax and an old time with whatever
     * length it last saw, and a walk on it can open too little. */
    soa.len[k] = nodes[k].len;
    if(soa.node_ti) {soa.node_ti[k] = nodes[k].Ti_current;}
    nodes[k].u.d.mass     = (MyFloat) soa.mass[k];
    nodes[k].u.d.s        = Vec3<MyFloat>{(MyFloat) soa.s[k][0],
                                            (MyFloat) soa.s[k][1],
                                            (MyFloat) soa.s[k][2]};
    nodes[k].u.d.bitflags = soa.bitflags[k];
    nodes[k].N_part       = soa.N_part[k];
    nodes[k].maxsoft      = (MyFloat) soa.maxsoft[k];
    /* Ti_current: matches CPU step-1 reset, but we only
     * touch them in the same way force_refresh_node_moments did
     * before our dispatch was wired in. They are reset on the host
     * before this routine is called (see forcetree.cc step 1). */
    extnodes[k].vs       = Vec3<MyFloat>{(MyFloat) soa.node_vs[k][0],
                                           (MyFloat) soa.node_vs[k][1],
                                           (MyFloat) soa.node_vs[k][2]};
    extnodes[k].hmax     = (MyFloat) soa.hmax[k];
    extnodes[k].vmax     = (MyFloat) soa.vmax[k];
    extnodes[k].divVmax  = (MyFloat) soa.divVmax[k];
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    nodes[k].gasmass     = (MyFloat) soa.gasmass[k];
#endif
#ifdef RT_USE_GRAVTREE
    for(int b = 0; b < N_RT_FREQ_BINS; b++) {
        nodes[k].stellar_lum[b] = (MyFloat) soa.stellar_lum[(long)k * N_RT_FREQ_BINS + b];
    }
#ifdef CHIMES_STELLAR_FLUXES
    for(int b = 0; b < CHIMES_LOCAL_UV_NBINS; b++) {
        nodes[k].chimes_stellar_lum_G0 [b] = soa.chimes_stellar_lum_G0 [(long)k * CHIMES_LOCAL_UV_NBINS + b];
        nodes[k].chimes_stellar_lum_ion[b] = soa.chimes_stellar_lum_ion[(long)k * CHIMES_LOCAL_UV_NBINS + b];
    }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    nodes[k].rt_source_lum_s   = Vec3<MyFloat>{(MyFloat) soa.rt_source_lum_s [k][0],
                                                 (MyFloat) soa.rt_source_lum_s [k][1],
                                                 (MyFloat) soa.rt_source_lum_s [k][2]};
    extnodes[k].rt_source_lum_vs = Vec3<MyFloat>{(MyFloat) soa.rt_source_lum_vs[k][0],
                                                   (MyFloat) soa.rt_source_lum_vs[k][1],
                                                   (MyFloat) soa.rt_source_lum_vs[k][2]};
#endif
#ifdef SINK_PHOTONMOMENTUM
    nodes[k].sink_lum      = (MyFloat) soa.sink_lum[k];
    nodes[k].sink_lum_grad = Vec3<MyFloat>{(MyFloat) soa.sink_lum_grad[k][0],
                                             (MyFloat) soa.sink_lum_grad[k][1],
                                             (MyFloat) soa.sink_lum_grad[k][2]};
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    nodes[k].cr_injection = (MyFloat) soa.cr_injection[k];
#endif
#ifdef SINK_CALC_DISTANCES
    nodes[k].sink_mass = (MyFloat) soa.sink_mass[k];
    nodes[k].sink_pos  = Vec3<MyFloat>{(MyFloat) soa.sink_pos[k][0],
                                         (MyFloat) soa.sink_pos[k][1],
                                         (MyFloat) soa.sink_pos[k][2]};
#if defined(SINK_NODE_MOTION_TRACKED)
    nodes[k].sink_vel  = Vec3<MyFloat>{(MyFloat) soa.sink_vel[k][0],
                                         (MyFloat) soa.sink_vel[k][1],
                                         (MyFloat) soa.sink_vel[k][2]};
#endif
#if defined(SPECIAL_POINT_MOTION)
    nodes[k].sink_acc  = Vec3<MyFloat>{(MyFloat) soa.sink_acc[k][0],
                                         (MyFloat) soa.sink_acc[k][1],
                                         (MyFloat) soa.sink_acc[k][2]};
#endif
#if defined(SINK_NODE_MOTION_TRACKED)
    nodes[k].N_SINK    = soa.N_SINK[k];
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    nodes[k].MaxFeedbackVel = (MyFloat) soa.MaxFeedbackVel[k];
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    for(int kk = 0; kk < 6; kk++) {
        nodes[k].tidal_tensorps_prevstep.data[kk] = (MyFloat) soa.tidal_tensorps[(long)k * 6 + kk];
    }
#endif
#ifdef DM_SCALARFIELD_SCREENING
    nodes[k].mass_dm = (MyFloat) soa.mass_dm[k];
    nodes[k].s_dm    = Vec3<MyFloat>{(MyFloat) soa.s_dm[k][0],
                                        (MyFloat) soa.s_dm[k][1],
                                        (MyFloat) soa.s_dm[k][2]};
    extnodes[k].vs_dm = Vec3<MyFloat>{(MyFloat) soa.vs_dm[k][0],
                                        (MyFloat) soa.vs_dm[k][1],
                                        (MyFloat) soa.vs_dm[k][2]};
#endif
}

extern "C" void gpu_moment_writeback_to_aos(int n)
{
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || n <= 0) {return;}
    const struct gpu_gravity_tree_soa_t soa_v = *soa;
    struct NODE *nodes = Nodes_base;
    struct extNODE *extnodes = Extnodes_base;
    try {
        Kokkos::parallel_for(g_lbl_mr_writeback_aos, n, KOKKOS_LAMBDA(int k) {mr_writeback_node_(soa_v, nodes, extnodes, k);});
        Kokkos::fence(g_lbl_mr_fence);
    } catch(const std::exception &e) {
        (void) mr_handle_exception("moment_writeback_to_aos", e.what());
        gizmo_request_controlled_stop(90000068, "gpu_moment_writeback_to_aos: Kokkos launch/fence exception",
                                      __FILE__, __LINE__, __FUNCTION__);
        return;
    } catch(...) {
        (void) mr_handle_exception("moment_writeback_to_aos", "unknown");
        gizmo_request_controlled_stop(90000068, "gpu_moment_writeback_to_aos: Kokkos launch/fence exception",
                                      __FILE__, __LINE__, __FUNCTION__);
        return;
    }
    (void) gizmo_gpu_check_last_error("moment_writeback_to_aos", n);
}


