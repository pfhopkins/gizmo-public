/* Copyright (c) 2026 Ulrich Steinwandel
 * Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* galaxy_sf/photoion_per_direction.h -- Spec of the per-direction Stromgren fronts of single stars (GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION).
 * Each source splits Q over 12 HEALPix pixels (NSIDE 1); per pixel the front is where the cells' recombination bills, summed outward,
 * use up Q/12. histogram: per pixel and radial bin, the summed bills (integer units, so independent of order, threads and ranks).
 * mark: the cells inside the fronts of a finished source are ionised until the next solve; later sources see them at no cost. */
#ifndef PHOTOION_PER_DIRECTION_H
#define PHOTOION_PER_DIRECTION_H
#include <Kokkos_Core.hpp>
#include "../declarations/allvars.h"
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
#include "../mesh/neighbor_loop_runner.h"
#include "../mesh/mode_b_local_walker.h"
#define PI_NPIX 12
#define PI_NBIN 64
#define PI_BIN_UNIT 1099511627776.0           /* 2^40 histogram units per pixel budget */
#define PI_BIN_MAX  4611686018427387904LL     /* 2^62: saturation of a bin */
struct PiSourceIn {Vec3<double> Pos; double R, S_pix, mark[PI_NPIX];}; /* position, search radius (comoving), Q/12 [1/s], marking fronts */
struct PiCallScalars {NlrCommonScalars common; double bill_fac; integertime ti;}; /* bill [1/s] = bill_fac * rho_code * m_code; time of this solve */
struct PiActiveState {Vec3<double> pos; double h_search; PiSourceIn src;};
struct PiDeviceContext : NeighborLoopDeviceContextBase {const PiSourceIn *per_active_local;};
struct PiNeighborData {struct particle_data *neighbor_particle; struct gas_cell_data *neighbor_cell; int j;};
struct PiHistOut {long long cost[PI_NPIX * PI_NBIN]; double rmin[PI_NPIX * PI_NBIN];}; /* summed bills and innermost cell of each bin */
struct PiLedgerOut {double bill, n, m, mr;};                         /* cells a source marked: recombinations [1/s], number, mass, mass x radius [code] */

/* HEALPix NSIDE 1 ring pixel of direction (x, y, z) (Gorski et al. 2005) */
KOKKOS_INLINE_FUNCTION
static int pi_healpix_pixel(double x, double y, double z)
{
    double r = sqrt(x*x + y*y + z*z);
    if(r <= 0) {return 0;}
    z /= r;
    double phi = atan2(y, x); if(phi < 0) {phi += 2.0 * M_PI;}
    double tt = phi / (0.5 * M_PI), za = fabs(z);
    if(za <= 2.0/3.0) {
        long jp = (long)(0.5 + tt - 0.75 * z), jm = (long)(0.5 + tt + 0.75 * z);
        long ir = 2 + jp - jm, ip = ((jp + jm + (1 - (ir & 1))) / 2) % 4;
        return (int)((ir - 1) * 4 + ip);
    }
    double tp = tt - (long)tt, tmp = sqrt(3.0 * (1.0 - za));
    long ir = (long)(tp * tmp) + (long)((1.0 - tp) * tmp) + 1, ip = ((long)(tt * ir)) % (4 * ir);
    return (z > 0) ? (int)(2 * ir * (ir - 1) + ip) : (int)(12 - 2 * ir * (ir + 1) + ip);
}

/* cell j seen from source s: radius, pixel, bill alpha_B X_H^2 rho m / m_p^2 [1/s] (hydrogen fully ionised at the constant HYDROGEN_MASSFRAC, no helium electrons); 0 outside the search sphere */
KOKKOS_INLINE_FUNCTION
static int pi_cell(const PiSourceIn& s, const struct particle_data& Pj, const struct gas_cell_data *Cj, const PiCallScalars& cs, double *r, int *pix, double *bill)
{
    if(Pj.Type != 0 || Cj == nullptr || Pj.Mass <= 0) {return 0;}
#ifdef HYDRO_MULTIFLUID_DM
    if(Pj.FluidType == FLUID_DM) {return 0;}
#endif
    Vec3<double> d;
    for(int k = 0; k < 3; k++) {d[k] = (double)Pj.Pos[k] - s.Pos[k];}
    nearest_xyz(d);
    double r2 = d.norm_sq();
    if(r2 <= 0 || r2 >= s.R * s.R) {return 0;}
    *r = sqrt(r2);
    *pix = pi_healpix_pixel(d[0], d[1], d[2]);
    *bill = cs.bill_fac * (double)Cj->Density * (double)Pj.Mass;
    return (*bill > 0);
}
KOKKOS_INLINE_FUNCTION static long long pi_sat_add(long long a, long long b) {return (a >= PI_BIN_MAX - b) ? PI_BIN_MAX : a + b;} /* a, b in [0, PI_BIN_MAX]: no overflow */
struct PiHistSpec {
    static constexpr const char *loop_name = "photoion_per_direction_histogram";
    static constexpr ModeBEvalOMP modeb_eval_omp = ModeBEvalOMP::BitwiseReadonly; /* reads the cells, writes only its own sums */
    static constexpr int                    search_mode        = MODE_B_SEARCH_ONEWAY;
    static constexpr unsigned int           neighbor_type_mask = (1u << 0);
    static constexpr mode_b_radius_policy_t radius_policy      = MODE_B_RADIUS_DEFAULT;
    static constexpr WritePattern  write_pattern   = WritePattern::ActiveReduceOnly;
    static constexpr SidxCacheKind sidx_cache_kind = SidxCacheKind::GasOnly;
    static constexpr bool needs_live_neighbours = true; /* only to be evaluated where the cell lives (its current density); the kernel changes no state */
    static constexpr ModeAPairAssignment mode_a_pair_assignment = ModeAPairAssignment::RowSerial; /* live neighbours: never runs in Mode A; a compiled team reduction would hold 4 accumulators in CUDA's 48 kB of static shared memory */
    static constexpr bool uses_ghost_writeback = false, uses_ghost_write_detector = false;
    using CallScalars = PiCallScalars; using ActiveData = PiActiveState; using NeighborData = PiNeighborData; using DeviceContext = PiDeviceContext;
    using AccumData = PiHistOut; using ScatterData = NoScatter; using IdentityFields = NoIdentity; using IterControl = NotIterative;
    struct Aux {const PiSourceIn *host_src; PiHistOut *out; PiLedgerOut *ledger;};
    static bool        is_active(int i);
    static double      search_radius(const neighbor_loop_args& args, int active_slot, int i);
    static CallScalars populate_call_scalars(const neighbor_loop_args& args);
    static void populate_device_context(const neighbor_loop_args& args, DeviceContext& ctx);
    static void cleanup_device_context(const neighbor_loop_args& args, DeviceContext& ctx);
    static void apply_active_writeback(const neighbor_loop_args& args, int active_slot, int i, const AccumData& accum);
    KOKKOS_INLINE_FUNCTION static void zero_accum(AccumData& a) {for(int k = 0; k < PI_NPIX * PI_NBIN; k++) {a.cost[k] = 0; a.rmin[k] = MAX_REAL_NUMBER;}}
    KOKKOS_INLINE_FUNCTION static void merge_accum(AccumData& l, const AccumData& p) {for(int k = 0; k < PI_NPIX * PI_NBIN; k++) {l.cost[k] = pi_sat_add(l.cost[k], p.cost[k]); if(p.rmin[k] < l.rmin[k]) {l.rmin[k] = p.rmin[k];}}}
    KOKKOS_INLINE_FUNCTION
    static ActiveData load_active(const DeviceContext& dctx, int active_slot, int i, double h_search, const CallScalars&) {
        ActiveData a{};
        if(dctx.per_active_local != nullptr) {a.src = dctx.per_active_local[active_slot];} /* not staged: R = 0, no cell is seen */
        a.pos = a.src.Pos; a.h_search = a.src.R;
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
    KOKKOS_INLINE_FUNCTION
    static void pair_kernel(const ActiveData& a, const NeighborData& nb, AccumData& out, NoScatter&, const CallScalars& cs) {
        double r, bill; int pix;
        if(!pi_cell(a.src, *nb.neighbor_particle, nb.neighbor_cell, cs, &r, &pix, &bill)) {return;}
        if(nb.neighbor_cell->PhotoionizedUntil > cs.ti) {return;} /* marked in this solve by a source before this one */
        double u = bill / a.src.S_pix * PI_BIN_UNIT;
        long long iu = (u >= (double)PI_BIN_MAX) ? PI_BIN_MAX : (long long)llround(u);
        int b = (int)(r * PI_NBIN / a.src.R); if(b >= PI_NBIN) {b = PI_NBIN - 1;}
        b += pix * PI_NBIN;
        out.cost[b] = pi_sat_add(out.cost[b], iu); if(r < out.rmin[b]) {out.rmin[b] = r;}
    }
};
static_assert(nlr_mode_a_pair_policy<PiHistSpec>() == ModeAPairAssignment::RowSerial || 4 * sizeof(PiHistOut) + 16 <= 49152, "CUDA team reduction: 4 accumulators and 16 bytes must fit into 48 kB");
struct PiMarkSpec : PiHistSpec {
    static constexpr const char *loop_name = "photoion_per_direction_mark";
    static constexpr ModeBEvalOMP modeb_eval_omp = ModeBEvalOMP::EpsilonAtomic; /* writes the mark by an integer maximum */
    static constexpr bool keeps_neighbour_mass_positive = true; /* its only neighbour write is the mark */
    using AccumData = PiLedgerOut;
    static void apply_active_writeback(const neighbor_loop_args& args, int active_slot, int i, const AccumData& accum);
    KOKKOS_INLINE_FUNCTION static void zero_accum(AccumData& a) {a.bill = a.n = a.m = a.mr = 0;}
    KOKKOS_INLINE_FUNCTION static void merge_accum(AccumData& l, const AccumData& p) {l.bill += p.bill; l.n += p.n; l.m += p.m; l.mr += p.mr;}
    KOKKOS_INLINE_FUNCTION
    static void pair_kernel(const ActiveData& a, const NeighborData& nb, AccumData& out, NoScatter&, const CallScalars& cs) {
        double r, bill; int pix;
        if(!pi_cell(a.src, *nb.neighbor_particle, nb.neighbor_cell, cs, &r, &pix, &bill)) {return;}
        if(r > a.src.mark[pix]) {return;}
        if(Kokkos::atomic_fetch_max(&nb.neighbor_cell->PhotoionizedUntil, cs.ti + 1) > cs.ti) {return;} /* another source's cell */
        const double m = (double)nb.neighbor_particle->Mass;
        out.bill += bill; out.n += 1; out.m += m; out.mr += m * r;
    }
};
#endif /* GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION */
#endif /* PHOTOION_PER_DIRECTION_H */
