/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* Radiation pressure on dust of single stars (GALSF_RESOLVEDISM_RADPRESSURE): the neighbour loop. Each radiating star hands its momentum
   p to the gas cells inside its kernel (r < h) in three passes over one neighbour list: (0) the weights w_j = M_j W(r_j, h) / Sum and their
   mean direction m = Sum w rhat, (1) Sum |q|, q_j = w_j (rhat_j - m), (2) kick dp_j = p |q_j| / Sum|q| along q_j, so Sum dp = 0 and
   Sum |dp| = p. Budget and driver: stella_radpressure.cc. */
#ifndef STELLA_RADPRESSURE_LOOP_H
#define STELLA_RADPRESSURE_LOOP_H

#include <Kokkos_Core.hpp>
#include "../declarations/allvars.h"
#include "../declarations/multifluid_helpers.h"

#ifdef GALSF_RESOLVEDISM_RADPRESSURE

#include "../mesh/neighbor_loop_runner.h"
#include "../core/wakeup_sidecar.h"
#include "../mesh/mode_b_local_walker.h"   /* MODE_B_SEARCH_*, MODE_B_RADIUS_* */

#define STELLA_RADP_QNORM_MIN 1.0e-6 /* Sum|q| below this: the neighbours lie on one ray, no closed split exists; kick along rhat, the star recoils */

struct StellaRadpLocalIn {
    Vec3<MyDouble> Pos;
    MyFloat KernelRadius;  /* the star's kernel: search radius and the weights' h */
    double p;              /* momentum this step [code] */
    double wsum;           /* staged by pass 0: Sum M_j W_j */
    Vec3<double> mdir;     /* staged by pass 0: Sum w_j rhat_j */
    double qsum;           /* staged by pass 1: Sum |q_j| */
    short int TimeBin;     /* the star's bin, for the receiver wakeup */
};

struct StellaRadpAccum {
    double wsum, qsum;
    Vec3<double> wr, dp;   /* pass 0: Sum M W rhat; pass 2: Sum of the kicks given (the star's recoil) */
};

struct StellaRadpDeviceContext : NeighborLoopDeviceContextBase {
    StellaRadpLocalIn *per_active_local;  /* shared memory, [num_active] by call slot; passes 0 and 1 stage into it */
    WakeupDirtyDeviceView wakeup_dirty;
    int iter_index_snapshot;
};

struct StellaRadpActiveState {
    Vec3<double> pos;
    double h_search;
    int iter_index;
    StellaRadpLocalIn local;
};

/* one gas neighbour j of a star in pass iter; dx = x_j - x_star (nearest image), r2 = |dx|^2 < h^2 */
KOKKOS_INLINE_FUNCTION
static void stella_radp_pair(const StellaRadpLocalIn& s, int iter, double cf_atime, struct particle_data& Pj, struct gas_cell_data& Cj,
                             const Vec3<double>& dx, double r2, const WakeupDirtyDeviceView& wakeup_dirty, int j, StellaRadpAccum& out)
{
    const double Mj = (double)Pj.Mass, r = sqrt(r2);
    double hinv, hinv3, hinv4, wk, dwk;
    kernel_hinv((double)s.KernelRadius, &hinv, &hinv3, &hinv4);
    kernel_main(r * hinv, hinv3, hinv4, &wk, &dwk, 0);
    if(!(wk > 0)) {return;}
    Vec3<double> rhat; for(int k = 0; k < 3; k++) {rhat[k] = dx[k] / r;}
    if(iter == 0) {out.wsum += Mj * wk; for(int k = 0; k < 3; k++) {out.wr[k] += Mj * wk * rhat[k];} return;}
    if(!(s.wsum > 0)) {return;}
    const double w = Mj * wk / s.wsum;
    Vec3<double> q; for(int k = 0; k < 3; k++) {q[k] = w * (rhat[k] - s.mdir[k]);}
    const double qn = sqrt(q.norm_sq());
    if(iter == 1) {out.qsum += qn; return;}
    Vec3<double> dp;
    if(s.qsum > STELLA_RADP_QNORM_MIN) {if(!(qn > 0)) {return;} for(int k = 0; k < 3; k++) {dp[k] = s.p * q[k] / s.qsum;}}
    else {for(int k = 0; k < 3; k++) {dp[k] = s.p * w * rhat[k];}}
    for(int k = 0; k < 3; k++) {
        const double dv = dp[k] * cf_atime / Mj;
        Kokkos::atomic_add(&Pj.Vel[k], (MyDouble)dv);
        Kokkos::atomic_add(&Cj.VelPred[k], (MyDouble)dv);
        Kokkos::atomic_add(&Pj.dp[k], (MyDouble)(dp[k] * cf_atime));
        out.dp[k] += dp[k];
    }
    Kokkos::atomic_max(&Pj.wakeup, wakeup_flag_from_timebin(s.TimeBin));
    wakeup_sidecar_mark_device(wakeup_dirty, j);
}

struct StellaRadpSpec {
    static constexpr const char *loop_name = "stellaradp";
    static constexpr bool keeps_neighbour_mass_positive = true;   /* kicks only, no mass */
    static constexpr ModeBEvalOMP modeb_eval_omp = ModeBEvalOMP::EpsilonAtomic; /* several stars may kick one cell: atomic adds, never read back */
    static constexpr bool after_iter_host_parallel_safe = true;   /* after_iter writes only per_active_local[call_slot] */
    static constexpr int search_mode = MODE_B_SEARCH_ONEWAY;
    static constexpr unsigned int neighbor_type_mask = (1u << 0);   /* gas only */
    static constexpr mode_b_radius_policy_t radius_policy = MODE_B_RADIUS_DEFAULT;
    static constexpr WritePattern write_pattern = WritePattern::ActiveReduceOnly;
    static constexpr SidxCacheKind sidx_cache_kind = SidxCacheKind::GasOnly;
    static constexpr bool uses_ghost_writeback = true;
    static constexpr bool uses_ghost_write_detector = true;
    static constexpr bool writes_neighbour_motion = true;
    using IterControl = Iterative;
    using IterScratch = NoIterScratch;
    static constexpr int max_iters = 3;
    static constexpr bool mode_a_rebuild_csr_every_iter = false;
    static constexpr double mode_a_csr_buffer_factor = 1.0;   /* three passes over one fixed list */
    using CallScalars = NlrCommonScalars;
    using ActiveData = StellaRadpActiveState;
    using AccumData = StellaRadpAccum;
    using DeviceContext = StellaRadpDeviceContext;
    using ScatterData = NoScatter;
    using IdentityFields = NoIdentity;
    struct NeighborData {struct particle_data *p; struct gas_cell_data *c; WakeupDirtyDeviceView wakeup_dirty; int j;};
    struct Aux {int iter_index; const StellaRadpLocalIn *host_locals;};

    static bool is_active(int i);
    static double search_radius(const neighbor_loop_args& args, int active_slot, int i);
    static CallScalars populate_call_scalars(const neighbor_loop_args&) {return nlr_common_scalars_from_all();}
    static void populate_device_context(const neighbor_loop_args& args, DeviceContext& ctx);
    static void cleanup_device_context(const neighbor_loop_args& args, DeviceContext& ctx);
    static void reset_per_iter_device_context(const neighbor_loop_args_iterative& args, DeviceContext& ctx, int iter_index);
    static void apply_active_writeback(const neighbor_loop_args& args, int active_slot, int i, const AccumData& accum);
    static void ghost_write_detector_begin(const neighbor_loop_args&, const NeighborLoopPlan&);
    static void ghost_write_detector_end(const neighbor_loop_args&, const NeighborLoopPlan&);
    static void ghost_writeback_begin(const neighbor_loop_args&, const NeighborLoopPlan&);
    static void ghost_writeback_end(const neighbor_loop_args&, const NeighborLoopPlan&);

    KOKKOS_INLINE_FUNCTION static void zero_accum(AccumData& a) {a.wsum = a.qsum = 0; for(int k = 0; k < 3; k++) {a.wr[k] = a.dp[k] = 0;}}
    KOKKOS_INLINE_FUNCTION static void merge_accum(AccumData& a, const AccumData& b)
    {
        a.wsum += b.wsum; a.qsum += b.qsum; for(int k = 0; k < 3; k++) {a.wr[k] += b.wr[k]; a.dp[k] += b.dp[k];}
    }
    static IterResult after_iter(const AfterIterContext<StellaRadpSpec>& c, const AccumData& a)
    {
        return after_iter_body(c.iter_index, c.h_search_current, c.device_ctx.per_active_local, c.call_slot, a);
    }
    KOKKOS_INLINE_FUNCTION static IterResult after_iter_device(const NlrDeviceIterContext<StellaRadpSpec>& c, const AccumData& a)
    {
        return after_iter_body(c.iter_index, c.h_search_current, c.device_ctx.per_active_local, c.call_slot, a);
    }
    /* pass 0 stages the weight sum and the mean direction, pass 1 Sum|q|; no gas in reach ends the star after pass 0 */
    KOKKOS_INLINE_FUNCTION static IterResult after_iter_body(int iter, double h, StellaRadpLocalIn *loc, int slot, const AccumData& a)
    {
        if(iter >= 2) {return IterResult{IterStatus::Converged, h};}
        if(loc != nullptr) {
            if(iter == 0) {loc[slot].wsum = a.wsum; for(int k = 0; k < 3; k++) {loc[slot].mdir[k] = (a.wsum > 0) ? a.wr[k] / a.wsum : 0;}}
            else {loc[slot].qsum = a.qsum;}
        }
        if(!(a.wsum > 0) && iter == 0) {return IterResult{IterStatus::Converged, h};}
        return IterResult{IterStatus::NeedsMore, h};
    }
    KOKKOS_INLINE_FUNCTION
    static ActiveData load_active(const DeviceContext& d, int slot, int i, double h_search, const CallScalars&)
    {
        ActiveData a{};
        if(d.per_active_local != nullptr) {a.local = d.per_active_local[slot]; h_search = (double)a.local.KernelRadius;}
        for(int k = 0; k < 3; k++) {a.pos[k] = (d.per_active_local != nullptr) ? (double)a.local.Pos[k] : (double)d.P[i].Pos[k];}
        a.h_search = h_search; a.iter_index = d.iter_index_snapshot;
        return a;
    }
    KOKKOS_INLINE_FUNCTION
    static NeighborData load_neighbor(const DeviceContext& d, int j, const IdentitySidecar&, const ActiveData&)
    {
        NeighborData n{}; n.p = &d.P[j]; n.c = (d.CellP != nullptr && d.P[j].Type == 0) ? &d.CellP[j] : nullptr;
        n.wakeup_dirty = d.wakeup_dirty; n.j = j; return n;
    }
    KOKKOS_INLINE_FUNCTION
    static void pair_kernel(const ActiveData& a, const NeighborData& n, AccumData& acc, NoScatter&, const CallScalars& cs)
    {
        if(n.p == nullptr || n.c == nullptr || n.p->Type != 0 || !(n.p->Mass > 0)) {return;}
#ifdef HYDRO_MULTIFLUID_DM
        if(n.p->FluidType == FLUID_DM) {return;} /* dark fluid absorbs no light */
#endif
        const double h = (double)a.local.KernelRadius;
        if(!(h > 0) || !(a.local.p > 0)) {return;}
        Vec3<double> dx; for(int k = 0; k < 3; k++) {dx[k] = (double)n.p->Pos[k] - (double)a.local.Pos[k];}
        nearest_xyz(dx);
        const double r2 = dx.norm_sq();
        if(r2 <= 0 || r2 >= h * h) {return;}
        stella_radp_pair(a.local, a.iter_index, cs.cf_atime, *n.p, *n.c, dx, r2, n.wakeup_dirty, n.j, acc);
    }
};

#endif /* GALSF_RESOLVEDISM_RADPRESSURE */
#endif /* STELLA_RADPRESSURE_LOOP_H */
