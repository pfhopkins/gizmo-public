/* Copyright (c) 2026 Ulrich Steinwandel
 * Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* galaxy_sf/photoion_per_direction.cc -- host side of the per-direction Stromgren fronts (Spec in photoion_per_direction.h) */
#include <mpi.h>
#include <algorithm>
#include <cstring>
#include <vector>
#include <Kokkos_Core.hpp>
#include "../declarations/gpu_all_mirror.h"  /* before allvars.h */
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../system/gpu_particles_arena.h"
#include "../mesh/gpu_neighbor_list.h"
#include "single_star_record.h"
#include "stellar_evolution_tables.h"
#include "photoion_per_direction.h"
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
#define PI_MAX_PASSES 300 /* of one star, guard only: each growth is at least x1.25 and ends at the search limit, 50 of them give x7e4; each refinement searches a smaller sphere */
#define PI_ALPHA_B 2.6e-13   /* case B at 1e4 K [cm^3/s] */
#define PI_TOLERANCE 0.01    /* a pixel with less than this fraction of its budget unspent counts as converged */
/* ionising photon rate of single star i [1/s] from the tables: stars of at least 8 Msun, from the end of the pre-main sequence and of
   min(Kelvin-Helmholtz time 1.5e7 yr (M/Msun)^-2.1, free-fall time at the birth density), at most 1 Myr, until their death */
static double photoion_source_rate(int i)
{
    if(P[i].Type != 4 || P[i].StarIdx <= 0 || P[i].Mass <= 0) {return 0;}
    const int s = single_star_slot(P[i].StarIdx);
    if(!(SingleStars.M_drawn[s] >= SINGLE_STAR_MASSIVE)) {return 0;}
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
/* local particles that are stars massive enough to ionise. A record belongs to one local particle, so the list of an earlier step holds as
   long as no record of a massive star was given out or returned and every listed particle still has its record: then the search costs the massive stars
   only. Otherwise (domain decomposition, reordering, births and removals) all local particles are read once. */
static const std::vector<int>& photoion_massive_stars(void)
{
    static std::vector<int> where, record; static unsigned long long version = 0;
    int valid = (version == single_star_records_version());
    for(size_t a = 0; a < where.size() && valid; a++) {const int i = where[a]; valid = (i < NumPart && P[i].Type == 4 && P[i].StarIdx == record[a]);}
    if(valid) {return where;}
    where.clear(); record.clear(); version = single_star_records_version();
    for(int i = 0; i < NumPart; i++) {
        if(P[i].Type != 4 || P[i].StarIdx <= 0 || !(SingleStars.M_drawn[single_star_slot(P[i].StarIdx)] >= SINGLE_STAR_MASSIVE)) {continue;}
        where.push_back(i); record.push_back(P[i].StarIdx);
    }
    return where;
}
bool PiHistSpec::is_active(int i) {return (P[i].Type == 4 && P[i].StarIdx > 0);}
double PiHistSpec::search_radius(const neighbor_loop_args& args, int active_slot, int) {return nlr_aux<PiHistSpec>(args)->host_src[active_slot].R;}
void PiHistSpec::apply_active_writeback(const neighbor_loop_args& args, int slot, int, const AccumData& a) {nlr_aux<PiHistSpec>(args)->out[slot] = a;}
void PiMarkSpec::apply_active_writeback(const neighbor_loop_args& args, int slot, int, const AccumData& a) {nlr_aux<PiMarkSpec>(args)->ledger[slot] = a;}
PiCallScalars PiHistSpec::populate_call_scalars(const neighbor_loop_args&)
{
    PiCallScalars s; s.common = nlr_common_scalars_from_all(); s.ti = All.Ti_Current;
    s.bill_fac = PI_ALPHA_B * HYDROGEN_MASSFRAC * HYDROGEN_MASSFRAC / (PROTONMASS_CGS * PROTONMASS_CGS) * All.cf_a3inv * UNIT_DENSITY_IN_CGS * UNIT_MASS_IN_CGS;
    return s;
}
static PiSourceIn *g_pi_src_uvm = nullptr;
static size_t g_pi_src_uvm_cap = 0;

void photoion_per_direction_gpu_release(void)
{
    if(g_pi_src_uvm) {
        try { Kokkos::DefaultExecutionSpace().fence("photoion_src_release"); } catch(...) {}
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_pi_src_uvm);
        g_pi_src_uvm = nullptr;
        g_pi_src_uvm_cap = 0;
    }
}

void PiHistSpec::populate_device_context(const neighbor_loop_args& args, DeviceContext& ctx)
{
    Aux *aux = nlr_aux<PiHistSpec>(args); const int N = args.num_active;
    ctx.per_active_local = nullptr;
    if(N <= 0 || aux == nullptr || aux->host_src == nullptr) {return;}
    const size_t need = (size_t) N;
    if(!g_pi_src_uvm || g_pi_src_uvm_cap < need) {
        size_t want = (g_pi_src_uvm_cap > 0 && need < g_pi_src_uvm_cap * 2) ? (g_pi_src_uvm_cap * 2) : need;
        PiSourceIn *uvm = (PiSourceIn *) gizmo_gpu_alloc_shared(want * sizeof(PiSourceIn), NULL);
        if(!uvm && want > need) {
            want = need;
            uvm = (PiSourceIn *) gizmo_gpu_alloc_shared(want * sizeof(PiSourceIn), NULL);
        }
        if(!uvm && g_pi_src_uvm) {
            /* Release the idle old block and retry exact size before stopping. */
            try { Kokkos::DefaultExecutionSpace().fence("photoion_src_grow_reclaim"); }
            catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "photoion_per_direction: grow recovery fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_pi_src_uvm);
            g_pi_src_uvm = nullptr;
            g_pi_src_uvm_cap = 0;
            want = need;
            uvm = (PiSourceIn *) gizmo_gpu_alloc_shared(want * sizeof(PiSourceIn), NULL);
        }
        if(!uvm) {ctx.populate_failed = 1; gizmo_request_controlled_stop(7902, "per-direction photoionisation: could not stage the sources", __FILE__, __LINE__, __FUNCTION__); return;}
        if(g_pi_src_uvm) {
            try { Kokkos::DefaultExecutionSpace().fence("photoion_src_grow"); }
            catch(...) {
                Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(uvm);
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "photoion_per_direction: grow fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_pi_src_uvm);
        }
        g_pi_src_uvm = uvm;
        g_pi_src_uvm_cap = want;
    }
    std::memcpy(g_pi_src_uvm, aux->host_src, need * sizeof(PiSourceIn));
    ctx.per_active_local = g_pi_src_uvm;
}
void PiHistSpec::cleanup_device_context(const neighbor_loop_args&, DeviceContext& ctx)
{
    /* Pooled in g_pi_src_uvm across passes; released in photoion_per_direction_gpu_release(). */
    ctx.per_active_local = nullptr;
}
struct pi_src {int i; double Q, R; int open, passes, coarse; double front[PI_NPIX], mark[PI_NPIX], sphere[PI_NPIX]; int st[PI_NPIX]; PiLedgerOut led;}; /* per pixel: fronts and the radius of the sphere they were read from (0: none yet); st: 0 closed, 1 empty, 2 not used up */
static double pi_reach(const pi_src& s) {double r = s.R; for(double m : s.mark) {r = DMAX(r, m);} return r;} /* gas s may claim: its sphere or, while a smaller one is refined, its farthest kept front */
static PiSourceIn pi_source_in(const pi_src& s)
{
    PiSourceIn x; x.R = s.R; x.S_pix = s.Q / PI_NPIX;
    for(int k = 0; k < 3; k++) {x.Pos[k] = P[s.i].Pos[k];}
    for(int k = 0; k < PI_NPIX; k++) {x.mark[k] = s.mark[k];}
    return x;
}
template <typename Spec>
static void pi_run(std::vector<int>& list, const std::vector<PiSourceIn>& in, PiHistOut *hist, PiLedgerOut *ledger)
{
    typename Spec::Aux aux = {in.empty() ? nullptr : in.data(), hist, ledger};
    neighbor_loop_args args = nlr_default_args();
    args.active_list = list.empty() ? nullptr : list.data(); args.num_active = (int) list.size(); args.aux = &aux;
    run_neighbor_loop<Spec>(args);
}
/* per pixel, where the summed bills cross the budget (interpolated inside the crossing bin), and the marking front: the same, or the
   innermost cell of that bin if it lies beyond. A pixel keeps the front of the smallest sphere that closed it. Returns 1 if the source searches
   again: in a larger sphere while a pixel is open, then in smaller ones until every closed front lies beyond a quarter of its sphere, and beyond half of it if it is the farthest mark of all 12 (not so if an open pixel reaches farther); 0 if its fronts are final. */
static int pi_analyse(pi_src& s, const PiHistOut& h, int allow_iter, double max_r)
{
    const long long S = (long long) PI_BIN_UNIT;
    double R = s.R, dr = R / PI_NBIN, refine = 0, cum_min = MAX_REAL_NUMBER;
    int n_open = 0, far = 0;
    auto holds = [&s](int m) {return DMAX(1.3 * s.mark[m], s.front[m] + s.sphere[m] / PI_NBIN);}; /* sphere with the marked cell and the whole crossing bin of pixel m: it closes again */
    for(int k = 0; k < PI_NPIX; k++) {
        long long cum = 0; double f = -1, rm = 0; const int closed = (s.sphere[k] > 0 && s.st[k] == 0);
        for(int b = 0; b < PI_NBIN; b++) {
            long long c = h.cost[k * PI_NBIN + b];
            if(c <= 0) {continue;}
            if(cum + c >= S) {f = ((double)b + (double)(S - cum) / (double)c) * dr; rm = h.rmin[k * PI_NBIN + b] * (1. + 1.e-9); break;}
            cum += c;
        }
        if(f >= 0) {if(!closed || R < s.sphere[k]) {s.front[k] = f; s.mark[k] = DMAX(f, rm); s.sphere[k] = R; s.st[k] = 0;}}
        else if(!closed && R > s.sphere[k]) { /* budget not used up inside the sphere */
            s.sphere[k] = R; s.front[k] = s.mark[k] = (cum > 0) ? R : 0;
            s.st[k] = (cum <= 0) ? 1 : (((double)(S - cum) <= PI_TOLERANCE * (double)S) ? 0 : 2);
            if(s.st[k] && (double)cum < cum_min) {cum_min = (double)cum;}
        }
        if(s.st[k] && !(max_r > 0 && s.sphere[k] >= 0.999 * max_r)) {n_open++;}
        if(!s.st[k] && s.mark[k] < 0.25 * s.sphere[k] && holds(k) < s.R) {refine = DMAX(refine, holds(k));}
        if(s.mark[k] > s.mark[far]) {far = k;}
    }
    if(!s.st[far] && s.mark[far] < 0.5 * s.sphere[far] && holds(far) < s.R) {refine = DMAX(refine, holds(far));}
    if(n_open > 0 && allow_iter) { /* grow from the worst pixel, [1.25, 2.5] */
        double grow = 2.0;
        if(cum_min > 0 && cum_min < MAX_REAL_NUMBER) {grow = DMIN(DMAX(pow((double)S / cum_min, 1.0/3.0), 1.25), 2.5);}
        R *= grow; if(max_r > 0 && R > max_r) {R = max_r;}
        s.R = R; return 1;
    }
    if(refine > 0 && allow_iter) {s.R = refine; return 1;}
    s.coarse = (refine > 0); s.R = pi_reach(s); /* marking reaches every kept front */
    return 0;
}
/* unfinished source, as every rank sees it: full identity, position, reach */
struct pi_sphere {unsigned long long id[3]; double Pos[3], R;};
static bool pi_before(const std::vector<pi_sphere>& u, int a, int b) /* total order: identity, then place in the list (repeated identities) */
{
    for(int k = 0; k < 3; k++) {if(u[a].id[k] != u[b].id[k]) {return u[a].id[k] < u[b].id[k];}}
    return a < b;
}
/* all unfinished sources; returns the place of this rank's first one */
static int pi_gather_unfinished(const std::vector<pi_src>& S, std::vector<pi_sphere>& all)
{
    std::vector<pi_sphere> mine;
    for(const pi_src& s : S) {
        if(!s.open) {continue;}
        pi_sphere m; m.R = pi_reach(s); m.id[0] = P[s.i].ID; m.id[1] = P[s.i].ID_child_number; m.id[2] = P[s.i].ID_generation;
        for(int k = 0; k < 3; k++) {m.Pos[k] = P[s.i].Pos[k];}
        mine.push_back(m);
    }
    std::vector<int> cnt(NTask), off(NTask); int n = (int)(mine.size() * sizeof(pi_sphere)), tot = 0;
    MPI_Allgather(&n, 1, MPI_INT, cnt.data(), 1, MPI_INT, MPI_COMM_WORLD);
    for(int t = 0; t < NTask; t++) {off[t] = tot; tot += cnt[t];}
    all.resize(tot / sizeof(pi_sphere));
    MPI_Allgatherv(mine.data(), n, MPI_BYTE, all.data(), cnt.data(), off.data(), MPI_BYTE, MPI_COMM_WORLD);
    return (int)(off[ThisTask] / sizeof(pi_sphere));
}
/* every ionising star solves at every step, active or not: the marks hold until the next solve. While two unfinished stars have overlapping
   search spheres (or kept fronts beyond them), the later one in the order of their identity waits; cells already marked cost it nothing. Collectives: the source
   count; with sources, per pass the list of unfinished ones, two runner calls and one reduction; the log row; two for the report. */
void photoionization_per_direction(void)
{
    All.Ti_Photoion = All.Ti_Current; /* the marks of earlier solves end here */
    if(All.Time <= 0 || All.HIIRegion_fLum_Coupled <= 0) {return;}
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
    std::vector<pi_src> S; std::vector<int> behind;
    for(int i : photoion_massive_stars()) {
        double Q = All.HIIRegion_fLum_Coupled * photoion_source_rate(i);
        if(Q <= 0) {continue;}
        pi_src s; std::memset(&s, 0, sizeof(s)); s.i = i; s.Q = Q; s.open = 1;
        double nH = (P[i].DensityAroundParticle > 0) ? /* first guess only: the density loop refreshes these for young stars only */
             HYDROGEN_MASSFRAC * P[i].DensityAroundParticle * All.cf_a3inv * UNIT_DENSITY_IN_CGS / PROTONMASS_CGS : 1.0;
        double R = pow(3.0 * Q / (4.0 * M_PI * PI_ALPHA_B * nH * nH), 1.0/3.0) / (UNIT_LENGTH_IN_CGS * All.cf_atime); /* the mean-density guess */
        R = DMAX(R, P[i].KernelRadius); if(R <= 0) {R = All.ForceSoftening[P[i].Type];}
        if(max_r > 0 && R > max_r) {R = max_r;}
        s.R = R; S.push_back(s);
        if(P[i].Ti_current != All.Ti_Current) {behind.push_back(i);}
    }
    long long n_loc = (long long) S.size(), n_tot = 0;
    MPI_Allreduce(&n_loc, &n_tot, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    if(n_tot == 0) {return;}
    if(!behind.empty()) { /* steps without a domain decomposition drift only the active particles */
        drift_particles_batch(behind.data(), (int) behind.size(), All.Ti_Current);
        gizmo_mark_kernel_radius_dirty_indices(behind.data(), (int) behind.size());
    }
    struct PiSrcPoolReleaseGuard {
        ~PiSrcPoolReleaseGuard() { photoion_per_direction_gpu_release(); }
    } pi_src_pool_guard;
    int passes = 0;
    for(int any_open = 1; any_open; passes++) { /* ends: the first unfinished star never waits, its sphere grows to the search limit at most and shrinks to its nearest cells at most */
        std::vector<pi_sphere> all; int me = pi_gather_unfinished(S, all);
        std::vector<int> list, which; std::vector<PiSourceIn> in;
        for(size_t a = 0; a < S.size(); a++) {
            if(!S[a].open) {continue;}
            int wait = 0;
            for(int m = 0; m < (int) all.size() && !wait; m++) {
                if(m == me || !pi_before(all, m, me)) {continue;}
                Vec3<double> d; for(int k = 0; k < 3; k++) {d[k] = all[m].Pos[k] - all[me].Pos[k];}
                nearest_xyz(d);
                wait = (d.norm_sq() < (all[m].R + all[me].R) * (all[m].R + all[me].R));
            }
            me++;
            if(wait) {for(double *x : {S[a].front, S[a].mark, S[a].sphere}) {std::fill(x, x + PI_NPIX, 0.);} S[a].passes = 0; continue;} /* the other source may claim cells inside the kept fronts: they are found again */
            list.push_back(S[a].i); in.push_back(pi_source_in(S[a])); which.push_back((int)a);
        }
        std::vector<PiHistOut> H(in.size() + 1); std::vector<PiLedgerOut> L(in.size() + 1);
        pi_run<PiHistSpec>(list, in, H.data(), L.data());
        std::vector<int> fin; list.clear(); in.clear();
        for(size_t a = 0; a < which.size(); a++) {
            pi_src& s = S[which[a]]; s.open = pi_analyse(s, H[a], ++s.passes < PI_MAX_PASSES, max_r);
            if(!s.open) {fin.push_back(which[a]); list.push_back(s.i); in.push_back(pi_source_in(s));}
        }
        int loc_fin = (int)fin.size();
        int n_open = 0; for(const pi_src& s : S) {n_open += s.open;}
        int pass_loc[2] = {loc_fin, n_open};
        int pass_glb[2] = {0, 0};
        MPI_Allreduce(pass_loc, pass_glb, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(pass_glb[0] > 0) {
            pi_run<PiMarkSpec>(list, in, H.data(), L.data());
            for(size_t a = 0; a < fin.size(); a++) {S[fin[a]].led = L[a];}
        }
        any_open = pass_glb[1];
    }
    double sum[5] = {0, 0, 0, 0, 0}, sum_tot[5], rat[2] = {-MAX_REAL_NUMBER, 0}, rat_tot[2]; /* Q, recombinations, cells, mass, mass x radius; -min and max of recombinations / Q of a star */
    for(const pi_src& s : S) {
        sum[0] += s.Q; sum[1] += s.led.bill; sum[2] += s.led.n; sum[3] += s.led.m; sum[4] += s.led.mr;
        rat[0] = DMAX(rat[0], -s.led.bill / s.Q); rat[1] = DMAX(rat[1], s.led.bill / s.Q);
    }
    MPI_Reduce(sum, sum_tot, 5, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD); MPI_Reduce(rat, rat_tot, 2, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    if(ThisTask == 0) {
        fprintf(FdHIIHeating, "%.16g %lld %g %lld %.8g %g %.6g %.6g %.6g %d\n", All.Time, n_tot, sum_tot[0], (long long) sum_tot[2], sum_tot[3] * UNIT_MASS_IN_SOLAR,
            (sum_tot[3] > 0) ? sum_tot[4] / sum_tot[3] * All.cf_atime * UNIT_LENGTH_IN_KPC : 0., sum_tot[1] / sum_tot[0], -rat_tot[0], rat_tot[1], passes);
        if(PRINT_STATUS_THIS_STEP) {fflush(FdHIIHeating);}
    }
    if(!PRINT_STATUS_THIS_STEP) {return;}
    long long cnt[4] = {0, 0, 0, 0}, cnt_tot[4]; double ext[2] = {0, -MAX_REAL_NUMBER}, ext_tot[2]; /* pixels closed, empty, open at the search limit, out of passes (open ones, and one per star stopped with coarse fronts) */
    for(const pi_src& s : S) {cnt[3] += s.coarse; for(int k = 0; k < PI_NPIX; k++) {
        const int c = (s.st[k] < 2) ? s.st[k] : ((max_r > 0 && s.sphere[k] >= 0.999 * max_r) ? 2 : 3); cnt[c]++;
        if(c == 0) {ext[0] = DMAX(ext[0], s.front[k]); ext[1] = DMAX(ext[1], -s.front[k]);}}}
    MPI_Reduce(cnt, cnt_tot, 4, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD); MPI_Reduce(ext, ext_tot, 2, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    PRINT_STATUS(" ..per-direction photoionisation: %lld single stars, %d passes; pixels closed %lld, empty %lld, open at the search limit %lld, out of passes %lld; closed fronts %g to %g kpc", n_tot, passes, cnt_tot[0], cnt_tot[1], cnt_tot[2], cnt_tot[3], (cnt_tot[0] > 0 ? -ext_tot[1] : 0.) * All.cf_atime * UNIT_LENGTH_IN_KPC, ext_tot[0] * All.cf_atime * UNIT_LENGTH_IN_KPC);
}
#endif /* GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION */
