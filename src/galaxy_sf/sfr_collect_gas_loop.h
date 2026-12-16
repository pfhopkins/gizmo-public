/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* galaxy_sf/sfr_collect_gas_loop.h -- a new single star collects its drawn IMF mass from the gas around it,
 * as three neighbour-loop Specs per pass. Donors shared by several new stars are split in
 * proportion to the stars' requests; all transfers are whole multiples of one mass quantum mu, so every sum is an
 * integer sum (independent of order and thread count) and the donor update is exact.
 *   count   E_s = sum of the available quanta a_j of the donors within R_s; counts the pairs on the donors' rank
 *   request R_j += r_sj = floor(f_s a_j)
 *   grant   g_sj = r_sj, or floor(r_sj A_j / R_j) if the donor is oversubscribed; G'_j += g_sj
 * Between passes R_j = 0, G_j += G'_j, G'_j = 0; after the last pass each donor loses G_j mu once (both plain loops over the
 * donors, sfr_collect_gas.cc). A donor's mass changes only then and G_j only between passes, so every pass reads the same
 * donor state; its available mass is m_j - G_j mu. All three run where the donor lives (needs_live_neighbours).
 * R_j, G'_j, G_j live in a hash table of the donors only, sized by the pairs counted and freed at the end of the call. */
#ifndef SFR_COLLECT_GAS_LOOP_H
#define SFR_COLLECT_GAS_LOOP_H
#include <Kokkos_Core.hpp>
#include "../declarations/allvars.h"
#include "../declarations/multifluid_helpers.h"
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
#include "../mesh/neighbor_loop_runner.h"
#include "../mesh/mode_b_local_walker.h"

typedef __int128 ssc_i128; /* fixed-point metal and momentum sums; sums of quanta over many donors or stars */
#ifdef METALS
#define SSC_NZ NUM_METAL_SPECIES
#else
#define SSC_NZ 1
#endif

/* per new star, staged for the kernels */
struct SscStarIn {
    Vec3<double> Pos;
    double R;            /* collection radius of this pass (comoving) */
    double f;            /* requested fraction of each donor's available quanta */
    double q_Z, q_p;     /* fixed-point quanta of this star's metal and momentum sums */
    int task, index;     /* rank holding the star and its local index: the grant key, unique within the call */
};

/* one grant, kept on the donor's rank so that a failed draw can be returned exactly */
struct SscGrantRecord {int task, index; int j; long long g;};

/* one donor: its local gas index (-1: empty slot), R_j (requested this pass, in two parts), G'_j (granted this pass), G_j (granted in earlier passes) */
struct SscDonorSlot {int j; long long request_lo, request_hi, grant_this_pass, grant;}; /* R_j = request_hi 2^32 + request_lo: one request is below 2^53, so many stars on one donor would overflow 64 bits */

/* open addressing in a table of 2^k slots, at most half full (ssc_scratch::reserve) */
KOKKOS_INLINE_FUNCTION
static int ssc_slot_start(int j, int n_slots) {unsigned int x = (unsigned int)j * 2654435761u; return (int)((x ^ (x >> 16)) & (unsigned int)(n_slots - 1));}
KOKKOS_INLINE_FUNCTION
static SscDonorSlot *ssc_slot_find(SscDonorSlot *t, int n_slots, int j) /* NULL: no request to this cell yet */
{
    if(n_slots <= 0) {return nullptr;}
    for(int k = ssc_slot_start(j, n_slots); ; k = (k + 1) & (n_slots - 1)) {
        const int key = Kokkos::atomic_load(&t[k].j);
        if(key == j) {return &t[k];}
        if(key < 0) {return nullptr;}
    }
}
KOKKOS_INLINE_FUNCTION
static SscDonorSlot *ssc_slot_insert(SscDonorSlot *t, int n_slots, int j)
{
    for(int k = ssc_slot_start(j, n_slots); ; k = (k + 1) & (n_slots - 1)) {
        const int key = Kokkos::atomic_compare_exchange(&t[k].j, -1, j);
        if(key == -1 || key == j) {return &t[k];}
    }
}

struct SscCallScalars {
    NlrCommonScalars common;
    double mu;       /* mass quantum (code units) */
    double m_floor;  /* donors keep more than this */
    double m_cap;    /* 2^53 mu: heavier cells are not donors (their ulp would exceed mu) */
    SscDonorSlot *slots; int n_slots; /* the donors of this rank */
    int n_gas;                   /* local gas cells */
    int task;                    /* this rank, for the count of grants to stars of other ranks */
    long long *n_pairs;          /* this rank: pairs counted (sizes the donor table and the grant records) */
    SscGrantRecord *records;     /* this rank: grants to its donors */
    long long *n_records, capacity;
};

struct SscActiveState {
    Vec3<double> pos;
    double h_search;
    SscStarIn star;
};

struct SscDeviceContext : NeighborLoopDeviceContextBase {
    const SscStarIn *per_active_local;  /* UVM [num_active] */
};

struct SscNeighborData {
    struct particle_data *neighbor_particle;
    struct gas_cell_data *neighbor_cell;
    int j;
};

struct SscCountOut {ssc_i128 E;}; /* sum over any number of donors of up to 2^53 quanta each */
struct SscGrantOut {long long N; ssc_i128 Z[SSC_NZ]; ssc_i128 p[3]; long long n_split, n_remote;};
struct SscNoOut {long long n;};

/* the donor's available quanta (-1 if it does not donate to a star at pos within R) */
KOKKOS_INLINE_FUNCTION
static long long ssc_available_quanta(const SscStarIn& s, const struct particle_data& Pj, const struct gas_cell_data *Cj, int j, const SscCallScalars& cs, double *m_cur_out)
{
    if(Pj.Type != 0 || Cj == nullptr || j >= cs.n_gas) {return -1;}
#ifdef HYDRO_MULTIFLUID_DM
    if(Pj.FluidType == FLUID_DM) {return -1;} /* stars form from baryons */
#endif
    Vec3<double> dp;
    for(int k = 0; k < 3; k++) {dp[k] = s.Pos[k] - (double)Pj.Pos[k];}
    nearest_xyz(dp);
    if(dp.norm_sq() >= s.R * s.R) {return -1;} /* r = 0 allowed: the parent cell */
    const SscDonorSlot *d = ssc_slot_find(cs.slots, cs.n_slots, j);
    double m_cur = (double)Pj.Mass;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    {const double m_true = (double)Cj->MassTrue + ((Cj->dMass < 0) ? (double)Cj->dMass / 0.99 : 0.0); if(m_true < m_cur) {m_cur = m_true;}} /* the neighbours already hold a pending outflow: it must fit under the limiter of the next kick (kicks.cc) */
#endif
    m_cur -= (d ? (double)d->grant * cs.mu : 0.0);
    if(m_cur <= cs.m_floor || (double)Pj.Mass >= cs.m_cap) {return -1;}
    *m_cur_out = m_cur;
    return (long long)floor(m_cur / cs.mu) - (long long)ceil(cs.m_floor / cs.mu);
}

KOKKOS_INLINE_FUNCTION
static long long ssc_request(const SscStarIn& s, long long a) {return (long long)floor(s.f * (double)a);}

struct SscSpecBase {
    static constexpr int                    search_mode        = MODE_B_SEARCH_ONEWAY;
    static constexpr unsigned int           neighbor_type_mask = (1u << 0);
    static constexpr mode_b_radius_policy_t radius_policy      = MODE_B_RADIUS_DEFAULT;
    static constexpr WritePattern  write_pattern   = WritePattern::ActiveReduceOnly;
    static constexpr SidxCacheKind sidx_cache_kind = SidxCacheKind::GasOnly;
    static constexpr bool needs_live_neighbours     = true;  /* every pass reads donor sums the previous pass wrote */
    static constexpr bool uses_ghost_writeback      = false; /* evaluated where the donor lives: its writes are local */
    static constexpr bool uses_ghost_write_detector = false;
    using CallScalars    = SscCallScalars;
    using ActiveData     = SscActiveState;
    using NeighborData   = SscNeighborData;
    using DeviceContext  = SscDeviceContext;
    using ScatterData    = NoScatter;
    using IdentityFields = NoIdentity;
    using IterControl    = NotIterative;
    struct Aux {const SscStarIn *host_stars; void *out; long long *n_pairs; SscGrantRecord *records; long long *n_records; long long capacity;};

    static bool        is_active(int i);
    static double      search_radius(const neighbor_loop_args& args, int active_slot, int i);
    static CallScalars populate_call_scalars(const neighbor_loop_args& args);
    static void populate_device_context(const neighbor_loop_args& args, DeviceContext& ctx);
    static void cleanup_device_context(const neighbor_loop_args& args, DeviceContext& ctx);

    KOKKOS_INLINE_FUNCTION
    static ActiveData load_active(const DeviceContext& dctx, int active_slot, int i, double h_search, const CallScalars&) {
        ActiveData a{};
        if(dctx.per_active_local != nullptr) {a.star = dctx.per_active_local[active_slot];}
        else {for(int k = 0; k < 3; k++) {a.star.Pos[k] = (double)dctx.P[i].Pos[k];} a.star.R = h_search;}
        a.pos = a.star.Pos; a.h_search = a.star.R;
        return a;
    }
    KOKKOS_INLINE_FUNCTION
    static NeighborData load_neighbor(const DeviceContext& dctx, int j, const IdentitySidecar&, const ActiveData&) {
        NeighborData n{};
        n.neighbor_particle = &dctx.P[j];
        n.neighbor_cell = (dctx.CellP != nullptr && dctx.P[j].Type == 0) ? &dctx.CellP[j] : nullptr;
        n.j = j;
        return n;
    }
};

struct SscCountSpec : SscSpecBase {
    static constexpr const char *loop_name = "single_star_collect_count";
    static constexpr ModeBEvalOMP modeb_eval_omp = ModeBEvalOMP::EpsilonAtomic; /* one integer atomic count: bitwise in any order */
    static constexpr bool keeps_neighbour_mass_positive = true; /* writes only the pair count */
    using AccumData = SscCountOut;
    static void apply_active_writeback(const neighbor_loop_args& args, int active_slot, int i, const AccumData& accum);
    KOKKOS_INLINE_FUNCTION static void zero_accum(AccumData& a) {a.E = 0;}
    KOKKOS_INLINE_FUNCTION static void merge_accum(AccumData& l, const AccumData& p) {l.E += p.E;}
    KOKKOS_INLINE_FUNCTION
    static void pair_kernel(const ActiveData& a, const NeighborData& nb, AccumData& out, NoScatter&, const CallScalars& cs) {
        double m; long long q = ssc_available_quanta(a.star, *nb.neighbor_particle, nb.neighbor_cell, nb.j, cs, &m);
        if(q > 0) {out.E += q; Kokkos::atomic_add(cs.n_pairs, 1LL);}
    }
};

struct SscRequestSpec : SscSpecBase {
    static constexpr const char *loop_name = "single_star_collect_request";
    static constexpr ModeBEvalOMP modeb_eval_omp = ModeBEvalOMP::EpsilonAtomic; /* integer atomic adds: bitwise in any order */
    static constexpr bool keeps_neighbour_mass_positive = true; /* writes only the integer request sum */
    using AccumData = SscNoOut;
    static void apply_active_writeback(const neighbor_loop_args& args, int active_slot, int i, const AccumData& accum);
    KOKKOS_INLINE_FUNCTION static void zero_accum(AccumData& a) {a.n = 0;}
    KOKKOS_INLINE_FUNCTION static void merge_accum(AccumData& l, const AccumData& p) {l.n += p.n;}
    KOKKOS_INLINE_FUNCTION
    static void pair_kernel(const ActiveData& a, const NeighborData& nb, AccumData& out, NoScatter&, const CallScalars& cs) {
        double m; long long q = ssc_available_quanta(a.star, *nb.neighbor_particle, nb.neighbor_cell, nb.j, cs, &m);
        if(q <= 0) {return;}
        long long r = ssc_request(a.star, q);
        if(r <= 0) {return;}
        SscDonorSlot *d = ssc_slot_insert(cs.slots, cs.n_slots, nb.j);
        Kokkos::atomic_add(&d->request_lo, r & 0xffffffffLL); Kokkos::atomic_add(&d->request_hi, r >> 32);
        out.n++;
    }
};

struct SscGrantSpec : SscSpecBase {
    static constexpr const char *loop_name = "single_star_collect_grant";
    static constexpr ModeBEvalOMP modeb_eval_omp = ModeBEvalOMP::EpsilonAtomic; /* integer atomic adds: bitwise in any order */
    static constexpr bool keeps_neighbour_mass_positive = true; /* writes only the integer grant sum */
    using AccumData = SscGrantOut;
    static void apply_active_writeback(const neighbor_loop_args& args, int active_slot, int i, const AccumData& accum);
    KOKKOS_INLINE_FUNCTION static void zero_accum(AccumData& a) {
        a.N = 0; a.n_split = 0; a.n_remote = 0; for(int k = 0; k < 3; k++) {a.p[k] = 0;}
        for(int k = 0; k < (SSC_NZ); k++) {a.Z[k] = 0;}
    }
    KOKKOS_INLINE_FUNCTION static void merge_accum(AccumData& l, const AccumData& p) {
        l.N += p.N; l.n_split += p.n_split; l.n_remote += p.n_remote; for(int k = 0; k < 3; k++) {l.p[k] += p.p[k];}
        for(int k = 0; k < (SSC_NZ); k++) {l.Z[k] += p.Z[k];}
    }
    KOKKOS_INLINE_FUNCTION
    static void pair_kernel(const ActiveData& a, const NeighborData& nb, AccumData& out, NoScatter&, const CallScalars& cs) {
        const struct particle_data& Pj = *nb.neighbor_particle;
        double m_cur; long long q = ssc_available_quanta(a.star, Pj, nb.neighbor_cell, nb.j, cs, &m_cur);
        if(q <= 0) {return;}
        long long r = ssc_request(a.star, q);
        if(r <= 0) {return;}
        SscDonorSlot *d = ssc_slot_find(cs.slots, cs.n_slots, nb.j); /* there since the request pass */
        if(d == nullptr) {return;}
        const ssc_i128 R = ((ssc_i128)d->request_hi << 32) + (ssc_i128)d->request_lo;
        long long A = (long long)floor(0.5 * m_cur / cs.mu); if(A > q) {A = q;}  /* half the current mass, above the floor */
        long long g = (R <= A) ? r : (long long)(((ssc_i128)r * (ssc_i128)A) / R); /* r, A < 2^53 */
        if(g <= 0) {return;}
        Kokkos::atomic_add(&d->grant_this_pass, g);
        long long w = Kokkos::atomic_fetch_add(cs.n_records, 1LL);
        if(w < cs.capacity) {SscGrantRecord& rec = cs.records[w]; rec.task = a.star.task; rec.index = a.star.index; rec.j = nb.j; rec.g = g;}
        out.N += g; if(R > A) {out.n_split++;} if(a.star.task != cs.task) {out.n_remote++;}
        double dm = (double)g * cs.mu; /* exact */
        for(int k = 0; k < 3; k++) {out.p[k] += (ssc_i128)nearbyint(dm * (double)Pj.Vel[k] / a.star.q_p);}
#ifdef METALS
        for(int k = 0; k < NUM_METAL_SPECIES; k++) {out.Z[k] += (ssc_i128)nearbyint(dm * (double)Pj.Metallicity[k] / a.star.q_Z);}
#endif
    }
};

#endif /* GALSF_RESOLVEDISM_SAMPLE_IMF */
#endif /* SFR_COLLECT_GAS_LOOP_H */
