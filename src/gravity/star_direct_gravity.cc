#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <vector>
#include <Kokkos_Core.hpp>
#include "../declarations/gpu_all_mirror.h"  /* before allvars.h */
#include "../declarations/allvars.h"
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"
#include "../core/timestep_functions.h"   /* Hermite source eligibility + prediction (shared with both gravity walks) */
#include "../mesh/gpu_neighbor_list.h"      /* gizmo_mark_kernel_radius_dirty_indices */

/*! \file star_direct_gravity.cc
 *  \brief exact direct-summation gravity between star (type-5) particles.
 *
 *  The tree approximates the field of a group of distant stars by its monopole, which is fine for
 *  gas but destroys the few-body dynamics stars have with each other: the error is uncorrelated
 *  between steps, so it does not average out, and it is largest exactly where the orbits are
 *  tightest. With SINGLE_STAR_DIRECT_GRAVITY every star-star pair is instead evaluated exactly.
 *
 *  This is only tractable because the stars are few: the table is O(N_star) on EVERY task, and the
 *  sum is O(N_star^2). Do not enable it for a run whose star count is comparable to its cell count.
 *
 *  Correctness here depends on the tree NOT also supplying star->star forces, or every pair would
 *  be counted twice. force_treeevaluate() drops those contributions when the target is type 5; see
 *  the SINGLE_STAR_DIRECT_GRAVITY blocks there.
 *
 *  The sum runs on GPU via Kokkos shared-memory-tiled TeamPolicy (large active star sets) or
 *  per-target TeamThreadRange reduction (small active star sets with large N_StarDirect), falling
 *  back to OpenMP host evaluation on host backends or tiny pair counts (< 65536 pairs).
 */

#ifdef SINGLE_STAR_DIRECT_GRAVITY

/* same guard forcetree.cc uses: wrap separations only when gravity itself is periodic */
#if defined(BOX_PERIODIC) && !defined(GRAVITY_NOT_PERIODIC)
#define GRAVITY_NEAREST_XYZ(x,y,z,sign) NEAREST_XYZ(x,y,z,sign)
#else
#define GRAVITY_NEAREST_XYZ(x,y,z,sign) /* no box-wrapping needed */
#endif

struct star_direct_data *StarDirect;
int N_StarDirect;

namespace {

struct StarDirectTarget {
    Vec3<double> pos;
    Vec3<double> vel;
    double h_i;
    double mass;
    MyIDType id_i;
    int p_idx;
};

struct StarDirectResult {
    Vec3<double> acc;
#ifdef EVALPOTENTIAL
    double pot;
#endif
#ifdef COMPUTE_JERK_IN_GRAVTREE
    Vec3<double> jerk;
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
    double tidal[6]; /* 00, 01, 02, 11, 12, 22 */
#endif
#ifdef SINK_CALC_DISTANCES
    double min_d2;
    Vec3<double> min_xyz;
    int min_idx;
    double min_t_app;
    double min_t_ff4;
#endif

    KOKKOS_INLINE_FUNCTION void init()
    {
        acc = {};
#ifdef EVALPOTENTIAL
        pot = 0.0;
#endif
#ifdef COMPUTE_JERK_IN_GRAVTREE
        jerk = {};
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
        for(int k = 0; k < 6; k++) {tidal[k] = 0.0;}
#endif
#ifdef SINK_CALC_DISTANCES
        min_d2 = MAX_REAL_NUMBER;
        min_xyz = {MAX_REAL_NUMBER, MAX_REAL_NUMBER, MAX_REAL_NUMBER};
        min_idx = INT_MAX;
        min_t_app = MAX_REAL_NUMBER;
        min_t_ff4 = MAX_REAL_NUMBER;
#endif
    }

    KOKKOS_INLINE_FUNCTION void operator+=(const StarDirectResult &o)
    {
        acc += o.acc;
#ifdef EVALPOTENTIAL
        pot += o.pot;
#endif
#ifdef COMPUTE_JERK_IN_GRAVTREE
        jerk += o.jerk;
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
        for(int k = 0; k < 6; k++) {tidal[k] += o.tidal[k];}
#endif
#ifdef SINK_CALC_DISTANCES
        if(o.min_d2 < min_d2 || (o.min_d2 == min_d2 && o.min_idx < min_idx)) {
            min_d2 = o.min_d2; min_xyz = o.min_xyz; min_idx = o.min_idx;
        }
        if(o.min_t_app < min_t_app) {min_t_app = o.min_t_app;}
        if(o.min_t_ff4 < min_t_ff4) {min_t_ff4 = o.min_t_ff4;}
#endif
    }
};

struct StarDirectReducer {
    using reducer    = StarDirectReducer;
    using value_type = StarDirectResult;
    using result_view_type = Kokkos::View<value_type, Kokkos::AnonymousSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    value_type &val;
    KOKKOS_INLINE_FUNCTION explicit StarDirectReducer(value_type &v) : val(v) {}
    KOKKOS_INLINE_FUNCTION void init(value_type &v) const { v.init(); }
    KOKKOS_INLINE_FUNCTION void join(value_type &dst, const value_type &src) const { dst += src; }
    KOKKOS_INLINE_FUNCTION value_type &reference() const { return val; }
    KOKKOS_INLINE_FUNCTION result_view_type view() const { return result_view_type(&val); }
};

KOKKOS_INLINE_FUNCTION
void star_direct_accum_pair(const StarDirectTarget &tgt, const struct star_direct_data &src,
                            int src_idx, double sink_grav_kr, StarDirectResult &res)
{
    (void)src_idx; (void)sink_grav_kr;
    if(src.ID == tgt.id_i) {return;} /* self */
    const double mass = src.Mass;
    if(mass <= 0.0) {return;}
    Vec3<double> dr = src.Pos - tgt.pos;
    GRAVITY_NEAREST_XYZ(dr[0], dr[1], dr[2], -1);
    const double r2 = dr.norm_sq();
    if(r2 <= 0.0) {return;}
    const double r = sqrt(r2);

    /* symmetrize by taking the larger softening, matching the non-averaged branch the tree
       uses for sink pairs (ADAPTIVE_GRAVSOFT_SYMMETRIZE_FORCE_BY_AVERAGING is explicitly
       disabled for sink interactions in force_treeevaluate) */
    const double h = DMAX(tgt.h_i, src.Soft);
    double fac_accel, fac2_tidal;
#ifdef EVALPOTENTIAL
    double fac_pot;
#endif
    if(r >= h)
    {
        const double inv_r = 1.0 / r;
        const double inv_r2 = 1.0 / r2;
        fac_accel = mass * inv_r2 * inv_r;
        fac2_tidal = 3.0 * fac_accel * inv_r2;
#ifdef EVALPOTENTIAL
        fac_pot = -mass * inv_r;
#endif
    }
    else
    {
        const double h_inv = 1.0 / h;
        const double h3_inv = h_inv * h_inv * h_inv;
        const double u = r * h_inv;
        fac_accel = mass * kernel_gravity(u, h_inv, h3_inv, 1);
        fac2_tidal = mass * kernel_gravity(u, h_inv, h3_inv, 2);
#ifdef EVALPOTENTIAL
        fac_pot = mass * kernel_gravity(u, h_inv, h3_inv, -1);
#endif
    }
    res.acc += fac_accel * dr;
#ifdef EVALPOTENTIAL
    res.pot += fac_pot;
#endif
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_CALC_DISTANCES)
    const Vec3<double> dv = src.Vel - tgt.vel;
#endif
#ifdef COMPUTE_JERK_IN_GRAVTREE
    res.jerk += fac_accel * dv - dot(dv, dr) * fac2_tidal * dr;
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
    const double fac_tidal = fac_accel;
    res.tidal[0] += (-fac_tidal + dr[0] * dr[0] * fac2_tidal);
    res.tidal[1] += (dr[0] * dr[1] * fac2_tidal);
    res.tidal[2] += (dr[0] * dr[2] * fac2_tidal);
    res.tidal[3] += (-fac_tidal + dr[1] * dr[1] * fac2_tidal);
    res.tidal[4] += (dr[1] * dr[2] * fac2_tidal);
    res.tidal[5] += (-fac_tidal + dr[2] * dr[2] * fac2_tidal);
#endif
#ifdef SINK_CALC_DISTANCES
    /* the tree normally supplies these for star targets from the sink nodes it visits; those
       are skipped now, so they have to be reproduced here or the sink timestep criteria
       silently see no other stars at all */
    if(r2 < res.min_d2 || (r2 == res.min_d2 && src_idx < res.min_idx)) {
        res.min_d2 = r2; res.min_xyz = dr; res.min_idx = src_idx;
    }
    double r2soft = DMAX(sink_grav_kr, tgt.h_i) * KERNEL_FAC_FROM_FORCESOFT_TO_PLUMMER;
    r2soft = r2 + r2soft * r2soft;
    const double vSqr = dv.norm_sq();
    const double M_total = mass + tgt.mass;
    const double tSqr = r2soft / (vSqr + MIN_REAL_NUMBER);
    const double tff4 = r2soft * r2soft * r2soft / (M_total * M_total);
    if(tSqr < res.min_t_app) {res.min_t_app = tSqr;}
    if(tff4 < res.min_t_ff4) {res.min_t_ff4 = tff4;}
#endif
}

struct StarDirectGpuPool {
    struct star_direct_data *d_src = nullptr;
    size_t src_cap = 0;
    StarDirectTarget *d_tgt = nullptr;
    StarDirectResult *d_out = nullptr;
    size_t tgt_cap = 0;
    int in_use = 0;
};

static StarDirectGpuPool g_sdg_pool;

struct StarDirectPoolLease {
    bool held = false;
    StarDirectPoolLease() = default;
    void acquire() {
        if(!held) { g_sdg_pool.in_use++; held = true; }
    }
    ~StarDirectPoolLease() {
        if(held) { g_sdg_pool.in_use--; held = false; }
    }
};

static void star_direct_gpu_pool_free_unfenced(void)
{
    if(g_sdg_pool.d_src) {gizmo_gpu_free_device_unfenced(g_sdg_pool.d_src); g_sdg_pool.d_src = nullptr; g_sdg_pool.src_cap = 0;}
    if(g_sdg_pool.d_tgt) {gizmo_gpu_free_device_unfenced(g_sdg_pool.d_tgt); g_sdg_pool.d_tgt = nullptr;}
    if(g_sdg_pool.d_out) {gizmo_gpu_free_device_unfenced(g_sdg_pool.d_out); g_sdg_pool.d_out = nullptr; g_sdg_pool.tgt_cap = 0;}
}

struct ScopedDevFree {
    void *ptr = nullptr;
    ~ScopedDevFree() { if(ptr) { gizmo_gpu_free_device_unfenced(ptr); } }
    void *release() { void *p = ptr; ptr = nullptr; return p; }
};

static bool star_direct_gpu_pool_ensure(size_t n_src, size_t n_tgt)
{
    try {
        const bool need_src = (!g_sdg_pool.d_src || g_sdg_pool.src_cap < n_src);
        const bool need_tgt = (!g_sdg_pool.d_tgt || !g_sdg_pool.d_out || g_sdg_pool.tgt_cap < n_tgt);
        if(!need_src && !need_tgt) {return true;}

        size_t want_src = g_sdg_pool.src_cap;
        size_t want_tgt = g_sdg_pool.tgt_cap;
        size_t need_bytes = 0;
        if(need_src) {
            want_src = (g_sdg_pool.src_cap > 0 && n_src < g_sdg_pool.src_cap * 2) ? (g_sdg_pool.src_cap * 2) : n_src;
            need_bytes += want_src * sizeof(struct star_direct_data);
        }
        const size_t pair_b = sizeof(StarDirectTarget) + sizeof(StarDirectResult);
        if(need_tgt) {
            want_tgt = (g_sdg_pool.tgt_cap > 0 && n_tgt < g_sdg_pool.tgt_cap * 2) ? (g_sdg_pool.tgt_cap * 2) : n_tgt;
            need_bytes += want_tgt * pair_b;
        }
        if(!gizmo_device_has_room(need_bytes, 0.35)) {
            need_bytes = 0;
            if(need_src) {want_src = n_src; need_bytes += want_src * sizeof(struct star_direct_data);}
            if(need_tgt) {want_tgt = n_tgt; need_bytes += want_tgt * pair_b;}
            if(!gizmo_device_has_room(need_bytes, 0.35)) {return false;}
        }

        /* Allocate all required replacements BEFORE committing any buffer so a failed target
         * allocation never leaves a freshly grown source buffer retained in HBM. */
        ScopedDevFree ns_guard, nt_guard, no_guard;
        if(need_src) {
            ns_guard.ptr = gizmo_gpu_alloc_device(want_src * sizeof(struct star_direct_data), "star_direct_src");
            if(!ns_guard.ptr) {return false;}
        }
        if(need_tgt) {
            nt_guard.ptr = gizmo_gpu_alloc_device(want_tgt * sizeof(StarDirectTarget), "star_direct_tgt");
            if(!nt_guard.ptr) {return false;}
            no_guard.ptr = gizmo_gpu_alloc_device(want_tgt * sizeof(StarDirectResult), "star_direct_out");
            if(!no_guard.ptr) {return false;}
        }
        const bool any_old = (need_src && g_sdg_pool.d_src)
                          || (need_tgt && (g_sdg_pool.d_tgt || g_sdg_pool.d_out));
        if(any_old) {
            Kokkos::DefaultExecutionSpace().fence("star_direct_pool_grow");
            if(need_src && g_sdg_pool.d_src) {gizmo_gpu_free_device_unfenced(g_sdg_pool.d_src);}
            if(need_tgt) {
                if(g_sdg_pool.d_tgt) {gizmo_gpu_free_device_unfenced(g_sdg_pool.d_tgt);}
                if(g_sdg_pool.d_out) {gizmo_gpu_free_device_unfenced(g_sdg_pool.d_out);}
            }
        }
        if(need_src) {
            g_sdg_pool.d_src = (struct star_direct_data *) ns_guard.release();
            g_sdg_pool.src_cap = want_src;
        }
        if(need_tgt) {
            g_sdg_pool.d_tgt = (StarDirectTarget *) nt_guard.release();
            g_sdg_pool.d_out = (StarDirectResult *) no_guard.release();
            g_sdg_pool.tgt_cap = want_tgt;
        }
        return true;
    } catch(...) {
        return false;
    }
}

static inline void star_direct_apply_result(int i, const StarDirectResult &res)
{
    P[i].GravAccel += res.acc;
#ifdef EVALPOTENTIAL
    P[i].Potential += res.pot;
#endif
#ifdef COMPUTE_JERK_IN_GRAVTREE
    P[i].GravJerk += res.jerk;
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
    P[i].tidal_tensorps[0][0] += res.tidal[0];
    P[i].tidal_tensorps[0][1] += res.tidal[1];
    P[i].tidal_tensorps[0][2] += res.tidal[2];
    P[i].tidal_tensorps[1][1] += res.tidal[3];
    P[i].tidal_tensorps[1][2] += res.tidal[4];
    P[i].tidal_tensorps[2][2] += res.tidal[5];
#endif
#ifdef SINK_CALC_DISTANCES
    /* min, not sum: take whichever is closer/shorter, the tree's answer (gas, and any star the
       tree still reported) or ours */
    if(sqrt(res.min_d2) < P[i].Min_Distance_to_Sink) {
        P[i].Min_Distance_to_Sink = sqrt(res.min_d2);
        P[i].Min_xyz_to_Sink = res.min_xyz;
    }
#ifdef SINGLE_STAR_TIMESTEPPING
    if(sqrt(res.min_t_app) < P[i].Min_Sink_Approach_Time) {
        P[i].Min_Sink_Approach_Time = sqrt(res.min_t_app);
    }
    {
        const double tff = sqrt(sqrt(res.min_t_ff4) / All.G);
        if(tff < P[i].Min_Sink_Freefall_time) {P[i].Min_Sink_Freefall_time = tff;}
    }
#endif
#endif
}

} /* anonymous namespace */

extern "C" int star_direct_gravity_gpu_trim_if_idle(void)
{
    if(g_sdg_pool.in_use > 0) {return 0;}
    const int had_any = (g_sdg_pool.d_src || g_sdg_pool.d_tgt || g_sdg_pool.d_out) ? 1 : 0;
    if(had_any) {
        try {
            Kokkos::DefaultExecutionSpace().fence("star_direct_gpu_trim");
        } catch(...) {
            if(gizmo_controlled_stop_local_reason() == NULL) {
                gizmo_request_controlled_stop(90009001, "star_direct_gravity_gpu_trim_if_idle: device fence failed",
                                              __FILE__, __LINE__, __FUNCTION__);
            }
            return 0;
        }
        star_direct_gpu_pool_free_unfenced();
    }
    return had_any;
}

void star_direct_gravity_gpu_release(void)
{
    g_sdg_pool.in_use = 0;
    if(g_sdg_pool.d_src || g_sdg_pool.d_tgt || g_sdg_pool.d_out) {
        try { Kokkos::DefaultExecutionSpace().fence("star_direct_gpu_release"); } catch(...) {}
        star_direct_gpu_pool_free_unfenced();
    }
}

/*! Gather every star in the simulation onto every task.
 *
 *  Positions are drifted to All.Ti_Current first: the tree walk drifts the particles it touches
 *  on demand (drift_particle, under a critical section), but a brute-force pass has no tree to
 *  hang that off, and mixing drifted and undrifted positions in a pair sum would break Newton's
 *  third law -- a self-accelerating cluster, not a small error. */
void star_direct_gravity_build_table(void)
{
    int i, n_local = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:n_local) if(NumPart >= 16384)
#endif
    for(i = 0; i < NumPart; i++) {if(P[i].Type == 5 && P[i].Mass > 0) {n_local++;}}

    long long n_local_ll = (long long)n_local;
    long long n_total_ll = 0;
    MPI_Allreduce(&n_local_ll, &n_total_ll, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    if(n_total_ll > (long long)INT_MAX) {
        if(ThisTask == 0) {
            printf("star_direct_gravity_build_table: total star count %lld exceeds INT_MAX\n", n_total_ll);
        }
        N_StarDirect = 0;
        StarDirect = (struct star_direct_data *) mymalloc("StarDirect", sizeof(struct star_direct_data));
        endrun(913290);
        return;
    }
    N_StarDirect = (int)n_total_ll;

    /* mymalloc is a LIFO stack allocator, so StarDirect -- the one buffer that has to outlive this
       function -- must sit at the bottom, underneath every temporary. That means we need the total
       star count BEFORE any array is allocated, hence an Allreduce here and the per-task counts
       gathered further down rather than one combined Allgather. */
    size_t nalloc = (N_StarDirect > 0) ? (size_t)N_StarDirect : 1;
    StarDirect = (struct star_direct_data *) mymalloc("StarDirect", nalloc * sizeof(struct star_direct_data));
    if(N_StarDirect == 0) {return;}

    int *counts = (int *) mymalloc("StarDirectCounts", NTask * sizeof(int));
    int *offsets = (int *) mymalloc("StarDirectOffsets", NTask * sizeof(int));
    MPI_Allgather(&n_local, 1, MPI_INT, counts, 1, MPI_INT, MPI_COMM_WORLD);
    long long running = 0;
    for(i = 0; i < NTask; i++) {offsets[i] = (int)running; running += (long long)counts[i];}

    struct star_direct_data *sendbuf = (struct star_direct_data *) mymalloc("StarDirectSend", ((n_local > 0) ? n_local : 1) * sizeof(struct star_direct_data));
    int k = 0;
    for(i = 0; i < NumPart; i++)
    {
        if(P[i].Type != 5 || !(P[i].Mass > 0)) {continue;}
        if(P[i].Ti_current != All.Ti_Current) {drift_particle(i, All.Ti_Current); gizmo_mark_kernel_radius_dirty_indices(&i, 1);}
        sendbuf[k].Pos = P[i].Pos;
        sendbuf[k].Vel = P[i].Vel;
#ifdef HERMITE_INTEGRATION
        /* The drift above puts an inactive star on its leapfrog trajectory, which is second-order
         * wrong mid-step; on a Hermite pass send the predicted state instead, the same correction
         * both tree walks apply to their single-particle sources. Only the send buffer is written,
         * so P[i] and the leapfrog path are untouched. */
        if(hermite_source_needs_prediction(i, P, HermiteWalk)) {
            hermite_predict_source_state(i, P, HermiteWalk, &HermiteWalkTables, sendbuf[k].Pos, sendbuf[k].Vel);
        }
#endif
        sendbuf[k].Mass = P[i].Mass;
        sendbuf[k].Soft = ForceSoftening_KernelRadius(i);
        sendbuf[k].ID = P[i].ID;
        k++;
    }

    /* Contiguous record datatype avoids 32-bit MPI_BYTE displacement overflow at ~2 GiB while
       still transporting the struct as an opaque blob independent of member layout. */
    MPI_Datatype star_type;
    MPI_Type_contiguous((int)sizeof(struct star_direct_data), MPI_BYTE, &star_type);
    MPI_Type_commit(&star_type);
    MPI_Allgatherv(sendbuf, n_local, star_type, StarDirect, counts, offsets, star_type, MPI_COMM_WORLD);
    MPI_Type_free(&star_type);

    myfree(sendbuf); myfree(offsets); myfree(counts);
}


void star_direct_gravity_free_table(void)
{
    myfree(StarDirect); StarDirect = NULL; N_StarDirect = 0;
}


/*! Add the exact star-star terms to every active local star.
 *
 *  Must run after the tree walk has finished accumulating (including the imported contributions
 *  from other tasks) and before gravtree.cc multiplies by All.G, so the sums here are in the same
 *  G-free units the tree walk uses.
 *
 *  Pairs are identified by ID, not by index: the table is a global concatenation, so a target's own
 *  entry sits at an offset that depends on which task owns it. */
void star_direct_gravity_compute(void)
{
    if(N_StarDirect <= 0) {return;}
    const int n_active = (int) ActiveParticleList.size();
    if(n_active <= 0) {return;}

    const double sink_grav_kr =
#ifdef SINK_CALC_DISTANCES
        (double)SinkParticle_GravityKernelRadius;
#else
        0.0;
#endif
    const int n_src = N_StarDirect;

    bool gpu_done = false;
    if(!gizmo_gpu_default_space_is_host()) {
        static std::vector<StarDirectTarget> h_tgt;
        static std::vector<StarDirectResult> h_out;
        bool staged_ok = false;
        try {
            h_tgt.clear();
            h_tgt.reserve((size_t)((n_active < n_src) ? n_active : n_src));
            for(int ii = 0; ii < n_active; ii++) {
                const int i = ActiveParticleList[ii];
                if(P[i].Type != 5 || !gravity_treewalk_candidate_prewalk(i, ii)) {continue;}
                StarDirectTarget t;
                t.pos   = P[i].Pos;
                t.vel   = P[i].Vel;
                t.h_i   = ForceSoftening_KernelRadius(i);
                t.mass  = P[i].Mass;
                t.id_i  = P[i].ID;
                t.p_idx = i;
                h_tgt.push_back(t);
            }
            staged_ok = true;
        } catch(const std::bad_alloc &) {
            h_tgt.clear();
            staged_ok = false;
        }
        const int n_tgt = staged_ok ? (int)h_tgt.size() : 0;
        if(staged_ok && n_tgt <= 0) {return;}
        const long long n_pairs = (long long)n_tgt * (long long)n_src;
        if(staged_ok && n_pairs >= 65536LL) {
            bool mirror_ok = false;
            try {
                GIZMO_GPU_ENSURE_ALL_FRESH();
                mirror_ok = true;
            } catch(const std::bad_alloc &) {
                mirror_ok = false;
            } catch(...) {
                if(gizmo_controlled_stop_local_reason() == NULL) {
                    gizmo_request_controlled_stop(90009001,
                        "star_direct_gravity_compute: GPU mirror setup failed",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                mirror_ok = false;
            }
            if(mirror_ok) {
            StarDirectPoolLease pool_lease;
            pool_lease.acquire();
            if(star_direct_gpu_pool_ensure((size_t)n_src, (size_t)n_tgt)) {
                using Dev = GIZMO_KOKKOS_DEVICE_SPACE;
                using UV  = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
                bool device_submitted = false;
                try {
                    h_out.resize((size_t)n_tgt);
                    const Kokkos::DefaultExecutionSpace exec;
                    device_submitted = true;
                    Kokkos::deep_copy(exec,
                        Kokkos::View<struct star_direct_data*, Dev, UV>(g_sdg_pool.d_src, (size_t)n_src),
                        Kokkos::View<const struct star_direct_data*, Kokkos::HostSpace, UV>(StarDirect, (size_t)n_src));
                    Kokkos::deep_copy(exec,
                        Kokkos::View<StarDirectTarget*, Dev, UV>(g_sdg_pool.d_tgt, (size_t)n_tgt),
                        Kokkos::View<const StarDirectTarget*, Kokkos::HostSpace, UV>(h_tgt.data(), (size_t)n_tgt));

                    const struct star_direct_data *d_src = g_sdg_pool.d_src;
                    const StarDirectTarget *d_tgt = g_sdg_pool.d_tgt;
                    StarDirectResult *d_out = g_sdg_pool.d_out;
                    using TeamPol = Kokkos::TeamPolicy<Kokkos::DefaultExecutionSpace>;

                    if(n_tgt >= 2048) {
                        /* Large active star set: shared-memory-tiled 128-wide blocks (128x BW amplification). */
                        constexpr int TILE = 128;
                        using ScratchSrc = Kokkos::View<struct star_direct_data*,
                                                        typename TeamPol::execution_space::scratch_memory_space, UV>;
                        const int n_teams = (int)(((long long)n_tgt + TILE - 1) / TILE);
                        const size_t shmem_bytes = ScratchSrc::shmem_size((size_t)TILE);
                        TeamPol pol(exec, n_teams, TILE);
                        pol.set_scratch_size(0, Kokkos::PerTeam(shmem_bytes));
                        Kokkos::parallel_for("star_direct_grav_tiled", pol,
                            KOKKOS_LAMBDA(const TeamPol::member_type &team) {
                                ScratchSrc sh_src(team.team_scratch(0), TILE);
                                const int tid = team.team_rank();
                                const long long idx_ll = (long long)team.league_rank() * TILE + tid;
                                const bool active = (idx_ll < (long long)n_tgt);
                                const int idx = active ? (int)idx_ll : 0;
                                StarDirectTarget tgt{};
                                if(active) {tgt = d_tgt[idx];}
                                StarDirectResult res;
                                res.init();
                                for(long long base = 0; base < (long long)n_src; base += TILE) {
                                    const long long j_load = base + tid;
                                    if(j_load < (long long)n_src) {sh_src(tid) = d_src[(int)j_load];}
                                    team.team_barrier();
                                    if(active) {
                                        const int lim = ((long long)n_src - base < TILE) ? (int)((long long)n_src - base) : TILE;
                                        for(int k = 0; k < lim; k++) {
                                            star_direct_accum_pair(tgt, sh_src(k), (int)(base + k), sink_grav_kr, res);
                                        }
                                    }
                                    team.team_barrier();
                                }
                                if(active) {d_out[idx] = res;}
                            });
                    } else {
                        /* Small active star set (e.g. tight binary sub-step) with large N_StarDirect:
                         * assign one team per active target star to saturate SMs with zero atomics. */
                        TeamPol pol(exec, n_tgt, 128);
                        Kokkos::parallel_for("star_direct_grav_reduce", pol,
                            KOKKOS_LAMBDA(const TeamPol::member_type &team) {
                                const int idx = team.league_rank();
                                const StarDirectTarget tgt = d_tgt[idx];
                                StarDirectResult total;
                                total.init();
                                Kokkos::parallel_reduce(Kokkos::TeamThreadRange<long long>(team, (long long)n_src),
                                    [&](const long long j_ll, StarDirectResult &acc_local) {
                                        const int j = (int)j_ll;
                                        star_direct_accum_pair(tgt, d_src[j], j, sink_grav_kr, acc_local);
                                    },
                                    StarDirectReducer(total));
                                Kokkos::single(Kokkos::PerTeam(team), [&]() {d_out[idx] = total;});
                            });
                    }

                    Kokkos::deep_copy(exec,
                        Kokkos::View<StarDirectResult*, Kokkos::HostSpace, UV>(h_out.data(), (size_t)n_tgt),
                        Kokkos::View<const StarDirectResult*, Dev, UV>(d_out, (size_t)n_tgt));
                    exec.fence("star_direct_grav_done");
                    if(gizmo_gpu_check_last_error("star_direct_grav", n_tgt, 0) == 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n_tgt >= 4096)
#endif
                        for(int k = 0; k < n_tgt; k++) {
                            star_direct_apply_result(h_tgt[(size_t)k].p_idx, h_out[(size_t)k]);
                        }
                        gpu_done = true;
                    }
                } catch(const std::bad_alloc &) {
                    if(device_submitted) {
                        try { Kokkos::fence("star_direct_grav_recover"); }
                        catch(...) {
                            gizmo_fatal_hard_exit_reviewed(90009003,
                                "star_direct_gravity_compute: recovery fence failed",
                                __FILE__, __LINE__, __FUNCTION__);
                        }
                    }
                    gpu_done = false;
                } catch(...) {
                    if(device_submitted) {
                        try { Kokkos::fence("star_direct_grav_recover"); }
                        catch(...) {
                            gizmo_fatal_hard_exit_reviewed(90009003,
                                "star_direct_gravity_compute: recovery fence failed",
                                __FILE__, __LINE__, __FUNCTION__);
                        }
                    } else if(gizmo_controlled_stop_local_reason() == NULL) {
                        gizmo_request_controlled_stop(90009001,
                            "star_direct_gravity_compute: device execution setup failed",
                            __FILE__, __LINE__, __FUNCTION__);
                    }
                    gpu_done = false;
                }
            }
            }
        }
    }

    if(!gpu_done) {
        /* Allocation-free host path (CPU builds, small-N GPU steps, and host-OOM fallback). */
        const long long est_pairs = (long long)n_active * (long long)n_src;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if(est_pairs >= 4096LL && n_active >= 2)
#endif
        for(int ii = 0; ii < n_active; ii++) {
            const int i = ActiveParticleList[ii];
            if(P[i].Type != 5 || !gravity_treewalk_candidate_prewalk(i, ii)) {continue;}
            StarDirectTarget tgt;
            tgt.pos   = P[i].Pos;
            tgt.vel   = P[i].Vel;
            tgt.h_i   = ForceSoftening_KernelRadius(i);
            tgt.mass  = P[i].Mass;
            tgt.id_i  = P[i].ID;
            tgt.p_idx = i;
            StarDirectResult res;
            res.init();
            for(int j = 0; j < n_src; j++) {
                star_direct_accum_pair(tgt, StarDirect[j], j, sink_grav_kr, res);
            }
            star_direct_apply_result(i, res);
        }
    }
}

#else
extern "C" int star_direct_gravity_gpu_trim_if_idle(void) {return 0;}
void star_direct_gravity_gpu_release(void) {}
#endif // SINGLE_STAR_DIRECT_GRAVITY
