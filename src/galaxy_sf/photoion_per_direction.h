/* Copyright (c) 2026 Ulrich Steinwandel
 * Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* galaxy_sf/photoion_per_direction.h -- Spec of the per-direction Stromgren fronts of single stars (GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION).
 * Each source splits Q over 12 HEALPix pixels (NSIDE 1); per pixel the front is where the cells' recombination bills, summed outward,
 * use up Q/12. histogram: per pixel and radial bin, the summed bills (integer units, so independent of order, threads and ranks). */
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
struct PiSourceIn {Vec3<double> Pos; double R, S_pix;};              /* position, search radius (comoving), Q/12 [1/s] */
struct PiCallScalars {NlrCommonScalars common; double bill_fac;};    /* bill [1/s] = bill_fac * rho_code * m_code */
struct PiActiveState {Vec3<double> pos; double h_search; PiSourceIn src;};
struct PiDeviceContext : NeighborLoopDeviceContextBase {const PiSourceIn *per_active_local;};
struct PiNeighborData {struct particle_data *neighbor_particle; struct gas_cell_data *neighbor_cell; int j;};
struct PiHistOut {long long cost[PI_NPIX * PI_NBIN];};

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
    static constexpr bool uses_ghost_writeback = false, uses_ghost_write_detector = false;
    using CallScalars = PiCallScalars; using ActiveData = PiActiveState; using NeighborData = PiNeighborData; using DeviceContext = PiDeviceContext;
    using AccumData = PiHistOut; using ScatterData = NoScatter; using IdentityFields = NoIdentity; using IterControl = NotIterative;
    struct Aux {const PiSourceIn *host_src; PiHistOut *out;};
    static bool        is_active(int i);
    static double      search_radius(const neighbor_loop_args& args, int active_slot, int i);
    static CallScalars populate_call_scalars(const neighbor_loop_args& args);
    static void populate_device_context(const neighbor_loop_args& args, DeviceContext& ctx);
    static void cleanup_device_context(const neighbor_loop_args& args, DeviceContext& ctx);
    static void apply_active_writeback(const neighbor_loop_args& args, int active_slot, int i, const AccumData& accum);
    KOKKOS_INLINE_FUNCTION static void zero_accum(AccumData& a) {for(int k = 0; k < PI_NPIX * PI_NBIN; k++) {a.cost[k] = 0;}}
    KOKKOS_INLINE_FUNCTION static void merge_accum(AccumData& l, const AccumData& p) {for(int k = 0; k < PI_NPIX * PI_NBIN; k++) {l.cost[k] = pi_sat_add(l.cost[k], p.cost[k]);}}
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
        double u = bill / a.src.S_pix * PI_BIN_UNIT;
        long long iu = (u >= (double)PI_BIN_MAX) ? PI_BIN_MAX : (long long)llround(u);
        int b = (int)(r * PI_NBIN / a.src.R); if(b >= PI_NBIN) {b = PI_NBIN - 1;}
        out.cost[pix * PI_NBIN + b] = pi_sat_add(out.cost[pix * PI_NBIN + b], iu);
    }
};
#endif /* GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION */
#endif /* PHOTOION_PER_DIRECTION_H */
