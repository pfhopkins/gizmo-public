/* Copyright (c) 2026 Ulrich Steinwandel
 * Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* galaxy_sf/photoion_per_direction.cc -- host side of the per-direction Stromgren fronts (Spec in photoion_per_direction.h) */
#include <mpi.h>
#include <cstring>
#include <vector>
#include "../declarations/gpu_all_mirror.h"  /* before allvars.h */
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../system/gpu_particles_arena.h"
#include "single_star_record.h"
#include "stellar_evolution_tables.h"
#include "photoion_per_direction.h"
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
#define PI_MAX_PASSES 20
#define PI_ALPHA_B 2.6e-13   /* case B at 1e4 K [cm^3/s] */
#define PI_TOLERANCE 0.01    /* a pixel with less than this fraction of its budget unspent counts as converged */
/* ionising photon rate of single star i [1/s] from the tables: stars of at least 8 Msun, from the end of the pre-main sequence and of
   min(Kelvin-Helmholtz time 1.5e7 yr (M/Msun)^-2.1, free-fall time at the birth density), at most 1 Myr, until their death */
static double photoion_source_rate(int i)
{
    if(P[i].Type != 4 || P[i].StarIdx <= 0 || P[i].Mass <= 0) {return 0;}
    const int s = single_star_slot(P[i].StarIdx);
    if(!(SingleStars.M_drawn[s] >= 8.0)) {return 0;}
    const double logM = log10(SingleStars.M_drawn[s]), logZ = log10(DMAX(SingleStars.Z_birth[s], 1e-10));
    const double age = DMAX(evaluate_time_since_t_initial_in_Gyr(P[i].StellarAge), 0.) * 1.e9, t_pms = stellar_t_PMS(logM, logZ);
    double t_on = t_pms * (1. + 1.e-12);
    if(SingleStars.rho_birth[s] > 0) {
        double t_ff = sqrt(3. * M_PI / (32. * GRAVITY_G_CGS * SingleStars.rho_birth[s] * UNIT_DENSITY_IN_CGS)) / SECONDS_PER_YEAR;
        t_on = DMAX(t_on, DMIN(DMIN(1.5e7 * pow(10., -2.1 * logM), t_ff), 1.e6));
    }
    if(age < t_on || age > t_pms + stellar_lifetime(logM, logZ)) {return 0;}
    return stbl_unlog(stellar_log_Q_ion(logM, logZ, log10(DMAX(age - t_pms, 100.))));
}
bool PiHistSpec::is_active(int i) {return (P[i].Type == 4 && P[i].StarIdx > 0);}
double PiHistSpec::search_radius(const neighbor_loop_args& args, int active_slot, int) {return nlr_aux<PiHistSpec>(args)->host_src[active_slot].R;}
void PiHistSpec::apply_active_writeback(const neighbor_loop_args& args, int slot, int, const AccumData& a) {nlr_aux<PiHistSpec>(args)->out[slot] = a;}
PiCallScalars PiHistSpec::populate_call_scalars(const neighbor_loop_args&)
{
    PiCallScalars s; s.common = nlr_common_scalars_from_all();
    s.bill_fac = PI_ALPHA_B * HYDROGEN_MASSFRAC * HYDROGEN_MASSFRAC / (PROTONMASS_CGS * PROTONMASS_CGS) * All.cf_a3inv * UNIT_DENSITY_IN_CGS * UNIT_MASS_IN_CGS;
    return s;
}
void PiHistSpec::populate_device_context(const neighbor_loop_args& args, DeviceContext& ctx)
{
    Aux *aux = nlr_aux<PiHistSpec>(args); const int N = args.num_active;
    ctx.per_active_local = nullptr;
    if(N <= 0 || aux == nullptr || aux->host_src == nullptr) {return;}
    PiSourceIn *uvm = (PiSourceIn *) gizmo_gpu_alloc_shared((size_t) N * sizeof(PiSourceIn), NULL);
    if(!uvm) {ctx.populate_failed = 1; gizmo_request_controlled_stop(7902, "per-direction photoionisation: could not stage the sources", __FILE__, __LINE__, __FUNCTION__); return;}
    std::memcpy(uvm, aux->host_src, (size_t) N * sizeof(PiSourceIn));
    ctx.per_active_local = uvm;
}
void PiHistSpec::cleanup_device_context(const neighbor_loop_args&, DeviceContext& ctx)
{
    if(ctx.per_active_local) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(const_cast<PiSourceIn *>(ctx.per_active_local)); ctx.per_active_local = nullptr;}
}
struct pi_src {int i; double Q, R; int refine, open; double front[PI_NPIX]; int st[PI_NPIX];}; /* st: 0 closed, 1 empty, 2 not used up */
/* per pixel, where the summed bills cross the budget (interpolated inside the crossing bin). Returns 1 if the source searches
   again (sphere grown or refined), 0 if its fronts are final. */
static int pi_analyse(pi_src& s, const PiHistOut& h, int allow_iter, double max_r)
{
    const long long S = (long long) PI_BIN_UNIT;
    double R = s.R, dr = R / PI_NBIN, front_max = 0, cum_min = MAX_REAL_NUMBER;
    int n_uncrossed = 0;
    for(int k = 0; k < PI_NPIX; k++) {
        long long cum = 0; double f = -1; s.st[k] = 0;
        for(int b = 0; b < PI_NBIN; b++) {
            long long c = h.cost[k * PI_NBIN + b];
            if(c <= 0) {continue;}
            if(cum + c >= S) {f = ((double)b + (double)(S - cum) / (double)c) * dr; break;}
            cum += c;
        }
        if(f < 0) { /* budget not used up inside the sphere */
            if(cum <= 0) {f = 0; s.st[k] = 1; n_uncrossed++; cum_min = 0;}
            else if((double)(S - cum) <= PI_TOLERANCE * (double)S) {f = R;}
            else {f = R; s.st[k] = 2; n_uncrossed++; if((double)cum < cum_min) {cum_min = (double)cum;}}
        }
        s.front[k] = f; if(f > front_max) {front_max = f;}
    }
    if(n_uncrossed > 0 && allow_iter && !(max_r > 0 && R >= 0.999 * max_r)) { /* grow from the worst pixel, [1.25, 2.5] */
        double grow = 2.0;
        if(cum_min > 0 && cum_min < MAX_REAL_NUMBER) {grow = DMIN(DMAX(pow((double)S / cum_min, 1.0/3.0), 1.25), 2.5);}
        R *= grow; if(max_r > 0 && R > max_r) {R = max_r;}
        s.R = R; return 1;
    }
    if(n_uncrossed == 0 && allow_iter && s.refine < 2 && front_max > 0 && front_max < 0.5 * R) {s.R = 1.3 * front_max; s.refine++; return 1;}
    return 0;
}
/* fronts of the ionising stars active on a status step, for the report (nothing else uses them yet). Collectives: none on other steps;
   the source count; with sources, per pass the runner call and one reduction, and two for the report. */
void photoionization_per_direction(void)
{
    if(All.Time <= 0 || !PRINT_STATUS_THIS_STEP) {return;}
    double max_r = All.PhotoionMaxSearchRadius / (UNIT_LENGTH_IN_KPC * All.cf_atime);
#ifdef BOX_PERIODIC /* no cell is farther at its nearest image: half the box along periodic axes, the whole box along the others */
    double l[3] = {0.5 * boxSize_X, 0.5 * boxSize_Y, 0.5 * boxSize_Z};
#if defined(BOX_REFLECT_X) || defined(BOX_OUTFLOW_X)
    l[0] = boxSize_X;
#endif
#if defined(BOX_REFLECT_Y) || defined(BOX_OUTFLOW_Y)
    l[1] = boxSize_Y;
#endif
#if defined(BOX_REFLECT_Z) || defined(BOX_OUTFLOW_Z)
    l[2] = boxSize_Z;
#endif
    double r_box = sqrt(l[0] * l[0] + l[1] * l[1] + l[2] * l[2]); if(!(max_r > 0) || max_r > r_box) {max_r = r_box;}
#endif
    std::vector<pi_src> S;
    for(int i : ActiveParticleList) {
        double Q = photoion_source_rate(i);
        if(Q <= 0) {continue;}
        pi_src s; std::memset(&s, 0, sizeof(s)); s.i = i; s.Q = Q; s.open = 1;
        double nH = (P[i].DensityAroundParticle > 0) ? /* first guess only: the density loop refreshes these for young stars only */
             HYDROGEN_MASSFRAC * P[i].DensityAroundParticle * All.cf_a3inv * UNIT_DENSITY_IN_CGS / PROTONMASS_CGS : 1.0;
        double R = pow(3.0 * Q / (4.0 * M_PI * PI_ALPHA_B * nH * nH), 1.0/3.0) / (UNIT_LENGTH_IN_CGS * All.cf_atime); /* the mean-density guess */
        R = DMAX(R, P[i].KernelRadius); if(R <= 0) {R = All.ForceSoftening[P[i].Type];}
        if(max_r > 0 && R > max_r) {R = max_r;}
        s.R = R; S.push_back(s);
    }
    long long n_loc = (long long) S.size(), n_tot = 0;
    MPI_Allreduce(&n_loc, &n_tot, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    if(n_tot == 0) {return;}
    int passes = 0, any_open = 1;
    for(; passes < PI_MAX_PASSES && any_open; passes++) {
        std::vector<int> list, which; std::vector<PiSourceIn> in;
        for(size_t a = 0; a < S.size(); a++) {
            if(!S[a].open) {continue;}
            PiSourceIn x; std::memset(&x, 0, sizeof(x));
            for(int k = 0; k < 3; k++) {x.Pos[k] = P[S[a].i].Pos[k];}
            x.R = S[a].R; x.S_pix = S[a].Q / PI_NPIX;
            list.push_back(S[a].i); in.push_back(x); which.push_back((int)a);
        }
        std::vector<PiHistOut> H(in.size() + 1);
        PiHistSpec::Aux aux = {in.empty() ? nullptr : in.data(), H.data()};
        neighbor_loop_args args = nlr_default_args();
        args.active_list = list.empty() ? nullptr : list.data(); args.num_active = (int) list.size(); args.aux = &aux;
        run_neighbor_loop<PiHistSpec>(args);
        int n_open = 0;
        for(size_t a = 0; a < which.size(); a++) {pi_src& s = S[which[a]]; s.open = pi_analyse(s, H[a], passes < PI_MAX_PASSES - 1, max_r); n_open += s.open;}
        MPI_Allreduce(&n_open, &any_open, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
    long long cnt[4] = {0, 0, 0, 0}, cnt_tot[4]; double ext[2] = {0, -MAX_REAL_NUMBER}, ext_tot[2]; /* pixels closed, empty, open at the search limit, out of passes */
    for(const pi_src& s : S) {for(int k = 0; k < PI_NPIX; k++) {
        const int c = (s.st[k] < 2) ? s.st[k] : ((max_r > 0 && s.R >= 0.999 * max_r) ? 2 : 3); cnt[c]++;
        if(c == 0) {ext[0] = DMAX(ext[0], s.front[k]); ext[1] = DMAX(ext[1], -s.front[k]);}}}
    MPI_Reduce(cnt, cnt_tot, 4, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD); MPI_Reduce(ext, ext_tot, 2, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    PRINT_STATUS(" ..per-direction photoionisation: %lld single stars, %d passes; pixels closed %lld, empty %lld, open at the search limit %lld, out of passes %lld; closed fronts %g to %g kpc", n_tot, passes, cnt_tot[0], cnt_tot[1], cnt_tot[2], cnt_tot[3], (cnt_tot[0] > 0 ? -ext_tot[1] : 0.) * All.cf_atime * UNIT_LENGTH_IN_KPC, ext_tot[0] * All.cf_atime * UNIT_LENGTH_IN_KPC);
}
#endif /* GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION */
