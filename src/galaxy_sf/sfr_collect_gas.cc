/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* galaxy_sf/sfr_collect_gas.cc -- host side of the single-star gas collection (Specs in sfr_collect_gas_loop.h).
 * New stars are spawned with zero mass (spawn_star_from_gas, single_star_attach_to_new_star) and then collect their drawn IMF mass from the gas
 * around them, in passes with a growing radius: pass 0 uses
 * the parent cell's kernel radius, each later pass 1.5 times the last radius, both widened where needed to hold twice the mass
 * still missing at the formation density. A star is done when it holds its drawn mass to within 1%. A star still
 * short after 10 passes is a failed draw: everything granted to it goes back to its donors (exact integer quanta) and
 * the star is removed. No mass is created. The drawn mass is kept in the star record (single_star_record.h). Every new
 * star is set SSC_BIRTH_OFFSET of the parent's kernel radius away from it, in a random direction (at least the distance the tree resolves). */
#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <new>
#include <algorithm>
#include <Kokkos_Core.hpp>
#include "../declarations/gpu_all_mirror.h"  /* before allvars.h */
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../gravity/forcetree.h"
#include "../system/gpu_particles_arena.h"
#include "../mesh/gpu_neighbor_list.h"
#include "single_star_imf.h"
#include "single_star_record.h"
#include "sfr_collect_gas_loop.h"
#include "../declarations/gpu_rng.h"

#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF

#define SSC_MAX_PASSES 10
#define SSC_TOLERANCE 0.01   /* accepted |M_star - M_drawn| / M_drawn */
#define SSC_BIRTH_OFFSET 0.01 /* distance of a new star from its parent cell, in the cell's kernel radius */

/* stars spawned on this rank since the last collection, waiting for their mass */
struct ssc_birth {int i, parent; double rho_form;};
static std::vector<ssc_birth> ssc_births;

/* per pending star during one collection */
struct ssc_star {
    int i, parent; double M_drawn, rho_form, R; long long N_drawn, N_got, n_split, n_remote;
    ssc_i128 Z[SSC_NZ], p[3];
    int active, passes, sibling; /* sibling: which star of its parent cell in this event, from 0 */
};

/* one row of single_star_births.txt */
struct ssc_birth_row {double time; unsigned long long id, child; int generation, passes, ok; double M_drawn, M_collected, R, rho_form; long long n_split, n_remote;};

static double ssc_mu(void) /* the mass quantum: a power of two, so that ulp(m) <= mu for every star and donor mass */
{
    double M_ref = DMAX(All.IMFSampleMaxMass / UNIT_MASS_IN_SOLAR, 2. * All.MaxMassForParticleSplit);
    return ldexp(1.0, (int)ceil(log2(M_ref)) - 52);
}

static inline double ssc_pow2_at_least(double x) {return ldexp(1.0, (int)ceil(log2(DMAX(x, 1e-300))));}

#define SSC_MAX_GRANTS (1LL << 24) /* most grant records one rank keeps in a call (32 bytes each): a pass that could exceed it is not made, and the stars still short are failed draws */

/* all shared-space memory of one collection: the donors (hash table), the grant records of a pass and the two counters. Sized by the
   pairs counted, nothing without a pair, all of it freed when the call returns, whichever way */
struct ssc_scratch {
    SscDonorSlot *slots = nullptr; int n_slots = 0; long long n_donors = 0;
    SscGrantRecord *rec = nullptr; long long n_rec = 0;
    long long *counters = nullptr; /* pairs counted, grants written */
    long long booked = 0;
    void book(long long bytes) {gizmo_mem_account_add(GIZMO_MEM_SINGLE_STARS, bytes); booked += bytes;}
    template <typename T> static T *get(long long n, const char *label) {return (T *) gizmo_gpu_alloc_shared((size_t) n * sizeof(T), label);}
    template <typename T> static void put(T *&p) {if(p) {gizmo_gpu_free_shared(p); p = nullptr;}}
    ~ssc_scratch() {Kokkos::fence(); put(slots); put(rec); put(counters); book(-booked);}
    ssc_scratch() {}
    ssc_scratch(const ssc_scratch&) = delete; ssc_scratch& operator=(const ssc_scratch&) = delete;

    /* room for n_pairs more donors and as many grant records; 0 without the memory (what is there stays valid) */
    int reserve(long long n_pairs) {
        if(n_pairs <= 0) {return 1;}
        Kokkos::fence();
        const long long most = DMIN(n_donors + n_pairs, (long long) N_gas); /* distinct donors */
        long long want = 64; while(want < 2 * most) {want *= 2;}
        if(want > (1LL << 30)) {return 0;}
        if(want > n_slots) {
            SscDonorSlot *t = get<SscDonorSlot>(want, "ssc_donors"); if(!t) {return 0;}
            for(long long k = 0; k < want; k++) {t[k].j = -1; t[k].request_lo = t[k].request_hi = t[k].grant_this_pass = t[k].grant = 0;}
            for(int k = 0; k < n_slots; k++) {if(slots[k].j >= 0) {*ssc_slot_insert(t, (int) want, slots[k].j) = slots[k];}}
            put(slots); slots = t; book((want - n_slots) * (long long) sizeof(SscDonorSlot)); n_slots = (int) want;
        }
        if(n_pairs > n_rec) {
            SscGrantRecord *r = get<SscGrantRecord>(n_pairs, "ssc_records"); if(!r) {return 0;}
            put(rec); rec = r; book((n_pairs - n_rec) * (long long) sizeof(SscGrantRecord)); n_rec = n_pairs;
        }
        return 1;
    }
    /* a pass is over: its grants join those of the earlier passes */
    void close_pass() {
        Kokkos::fence(); n_donors = 0;
        for(int k = 0; k < n_slots; k++) {if(slots[k].j >= 0) {slots[k].grant += slots[k].grant_this_pass; slots[k].grant_this_pass = slots[k].request_lo = slots[k].request_hi = 0; n_donors++;}}
    }
};
static ssc_scratch *ssc_now = nullptr; /* the collection running, for the Specs' call scalars */

/* a donor gives its granted mass, with the momentum, metals and thermal energy of that mass (its velocity, abundances and specific
   energy do not change). Its volume, set by the neighbour positions, does not change either: the density drops with the mass, and
   what the cell holds per volume stays in the gas (magnetic and cleaning fields, cosmic rays, radiation). The cleaning field is
   stored times the cell's mass, so the stored value follows the mass */
static void ssc_take_from_donor(int j, long long G, double mu)
{
    const double m_old = (double)P[j].Mass, dm = (double)G * mu, m_new = m_old - dm; /* exact */
    P[j].Mass = m_new; CellP[j].Mass = m_new; host_walk_shadow_update_particle(j);
    CellP[j].Density *= m_new / m_old;
#ifdef HYDRO_EXPLICITLY_INTEGRATE_VOLUME
    CellP[j].Density_ExplicitInt *= m_new / m_old;
#endif
#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
    CellP[j].Phi *= m_new / m_old; CellP[j].PhiPred *= m_new / m_old; CellP[j].DtPhi *= m_new / m_old; /* mass-based (Get_Gas_PhiField) */
#endif
#if defined(GALSF_ISMDUSTCHEM_MODEL) && defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
    for(int k = 0; k < NUM_ISMDUSTCHEM_SPECIES; k++) {for(int l = 0; l < NUM_ISMDUSTCHEM_SIZE_BINS; l++) { /* totals per cell: the grains of the gas that leaves go with it */
        CellP[j].ISMDustChem_Dust_NumberInBin[k][l] *= m_new / m_old; CellP[j].ISMDustChem_Dust_SlopeInBin[k][l] *= m_new / m_old;}}
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    CellP[j].MassTrue -= dm;
#endif
    refresh_eos_and_project(j, STATE_COPY_COMMITTED | STATE_COPY_PREDICTED); /* pressure and sound speed at the new density */
}


/* ---- Spec hooks ---- */

static int ssc_is_pending_star(int i) {return (P[i].Type == 4 && P[i].Mass == 0);}
bool SscSpecBase::is_active(int i) {return ssc_is_pending_star(i);}

double SscSpecBase::search_radius(const neighbor_loop_args& args, int active_slot, int)
{
    return nlr_aux<SscCountSpec>(args)->host_stars[active_slot].R;
}

SscCallScalars SscSpecBase::populate_call_scalars(const neighbor_loop_args& args)
{
    SscCallScalars s;
    s.common = nlr_common_scalars_from_all();
    s.mu = ssc_mu();
    s.m_floor = 0.01 * nlr_host_all_ptr()->MinMassForParticleMerger; /* donors stay far from empty */
    s.m_cap = ldexp(s.mu, 53);
    Aux *aux = nlr_aux<SscCountSpec>(args);
    s.n_pairs = aux ? aux->n_pairs : nullptr; s.records = aux ? aux->records : nullptr;
    s.n_records = aux ? aux->n_records : nullptr; s.capacity = aux ? aux->capacity : 0;
    s.slots = ssc_now ? ssc_now->slots : nullptr; s.n_slots = ssc_now ? ssc_now->n_slots : 0; s.n_gas = N_gas; s.task = ThisTask;
    return s;
}

void SscSpecBase::populate_device_context(const neighbor_loop_args& args, DeviceContext& ctx)
{
    Aux *aux = nlr_aux<SscCountSpec>(args);
    const int N = args.num_active;
    ctx.per_active_local = nullptr;
    if(N <= 0 || aux == nullptr || aux->host_stars == nullptr) {return;}
    SscStarIn *uvm = (SscStarIn *) gizmo_gpu_alloc_shared((size_t) N * sizeof(SscStarIn), NULL);
    if(!uvm) {
        ctx.populate_failed = 1;
        gizmo_request_controlled_stop(7811, "single-star gas collection: could not stage the new stars", __FILE__, __LINE__, __FUNCTION__);
        return;
    }
    std::memcpy(uvm, aux->host_stars, (size_t) N * sizeof(SscStarIn));
    ctx.per_active_local = uvm;
}

void SscSpecBase::cleanup_device_context(const neighbor_loop_args&, DeviceContext& ctx)
{
    if(ctx.per_active_local) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(const_cast<SscStarIn *>(ctx.per_active_local)); ctx.per_active_local = nullptr;}
}

void SscCountSpec::apply_active_writeback(const neighbor_loop_args& args, int slot, int, const AccumData& a)
{
    ((ssc_i128 *) nlr_aux<SscCountSpec>(args)->out)[slot] = a.E;
}
void SscRequestSpec::apply_active_writeback(const neighbor_loop_args&, int, int, const AccumData&) {}
void SscGrantSpec::apply_active_writeback(const neighbor_loop_args& args, int slot, int, const AccumData& a)
{
    ((SscGrantOut *) nlr_aux<SscGrantSpec>(args)->out)[slot] = a;
}

/* one runner call over the given stars */
template <typename Spec>
static void ssc_run(std::vector<int>& list, std::vector<SscStarIn>& in, SscSpecBase::Aux& aux)
{
    aux.host_stars = in.data();
    neighbor_loop_args args = nlr_default_args();
    args.active_list = list.empty() ? nullptr : list.data(); args.num_active = (int) list.size(); args.aux = &aux;
    run_neighbor_loop<Spec>(args);
}

#ifdef GALSF_RESOLVEDISM_SF_CRITERION
/* from its next star-formation step on, where its density is new, cell j forms no star for a fraction of its free-fall time (kept if already longer) */
static void single_star_start_cooldown(int j)
{
    CellP[j].SingleStarSpawnBlock = 1;
    CellP[j].SingleStarSFCooldown = DMAX(CellP[j].SingleStarSFCooldown, All.SFCooldownFreeFallFraction * sqrt(3. * M_PI / (32. * All.G * CellP[j].Density * All.cf_a3inv)));
}
#endif

static FILE *FdSingleStarBirths = NULL;

/* collective: every rank calls it after the star-formation step; does nothing unless a star was spawned anywhere.
   Returns the mass this rank's new stars collected (code units). Collectives, only in steps that spawned a star: per
   pass two integer reductions plus the exchanges of three runner calls; two more reductions and a gather of the birth-log rows;
   and, only if a draw failed, a gather of the failed stars' identities and a reduction. Memory that one rank cannot get stops the collection on all of
   them before any donor has lost mass: the new stars are removed and the run stops at the next poll. */
double single_stars_collect_gas(long long tot_spawned, long long tot_awaiting_gas_collection)
{
    if(tot_spawned <= 0) {ssc_births.clear(); return 0;}
    const double mu = ssc_mu();
    int bad[2] = {0, 0}, any_bad[2] = {0, 0}; /* no memory (or another stop requested in here); more grants than SSC_MAX_GRANTS */
    std::vector<ssc_star> S;
    try {S.resize(ssc_births.size());} catch(const std::bad_alloc&) {bad[0] = 1;} /* the stars stay massless and are removed */
    for(size_t s = 0; s < S.size(); s++) {
        ssc_star& t = S[s]; std::memset(&t, 0, sizeof(t));
        t.i = ssc_births[s].i; t.parent = ssc_births[s].parent; t.rho_form = ssc_births[s].rho_form;
        t.M_drawn = SingleStars.M_drawn[single_star_slot(P[t.i].StarIdx)];
        t.N_drawn = llround(t.M_drawn / UNIT_MASS_IN_SOLAR / mu);
        t.R = (P[t.i].KernelRadius > 0) ? P[t.i].KernelRadius : 5.0 * All.ForceSoftening[P[t.i].Type];
        t.active = 1;
        t.sibling = (s > 0 && S[s - 1].parent == t.parent) ? S[s - 1].sibling + 1 : 0; /* the stars of one cell are listed in a row */
    }
    if(bad[0]) {for(const auto& b : ssc_births) {single_star_record_free(P[b.i].StarIdx); P[b.i].StarIdx = 0;}}
    ssc_births.clear();

    ssc_scratch W; ssc_now = &W; /* freed at every return */
    W.counters = ssc_scratch::get<long long>(2, "ssc_counters");
    if(W.counters == nullptr) {bad[0] = 1;}
    MPI_Allreduce(bad, any_bad, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    std::vector<SscGrantRecord> records; /* this rank's grants to its own donors, all passes */
    int any_active = 1;
    for(int pass = 0; pass < SSC_MAX_PASSES && any_active && !any_bad[0]; pass++)
    {
        std::vector<int> list; std::vector<SscStarIn> in; std::vector<int> which;
        std::vector<ssc_i128> E; std::vector<SscGrantOut> G;
        try {
        for(size_t s = 0; s < S.size(); s++) {
            ssc_star& t = S[s];
            if(!t.active) {continue;}
            double need = (double)(t.N_drawn - t.N_got) * mu, h = (pass > 0) ? 1.5 * t.R : t.R;
            double M_kernel = (4.0 / 3.0) * M_PI * h * h * h * DMAX(t.rho_form, 1e-30);
            t.R = (2.0 * need > M_kernel && M_kernel > 0) ? h * pow(2.0 * need / M_kernel, 1.0 / 3.0) : h;
            t.passes = pass + 1;
            SscStarIn x; std::memset(&x, 0, sizeof(x));
            for(int k = 0; k < 3; k++) {x.Pos[k] = P[t.i].Pos[k];}
            x.R = t.R; x.task = ThisTask; x.index = t.i;
            x.q_Z = ssc_pow2_at_least(t.N_drawn * mu) * ldexp(1.0, -100);   /* metal mass <= drawn mass */
            x.q_p = ssc_pow2_at_least(t.N_drawn * mu) * ldexp(1.0, -60);    /* momentum: |v| up to ~2^66 code units */
            list.push_back(t.i); in.push_back(x); which.push_back((int)s);
        }
        E.assign(in.size() + 1, 0); G.resize(in.size() + 1);
        } catch(const std::bad_alloc&) {bad[0] = 1; list.clear(); in.clear(); which.clear();} /* this rank joins the count without stars, then all stop */
        /* count: available quanta within R; f = remaining need / available, at most 1/2 */
        SscSpecBase::Aux aux = {nullptr, E.data(), W.counters, nullptr, W.counters + 1, 0};
        W.counters[0] = W.counters[1] = 0;
        ssc_run<SscCountSpec>(list, in, aux);
        Kokkos::fence();
        const long long n_pairs = W.counters[0];
        bad[1] = ((long long) records.size() + n_pairs > SSC_MAX_GRANTS);
        if(!bad[0] && !bad[1]) {
            bad[0] = !W.reserve(n_pairs);
            try {const size_t had = records.capacity(); records.reserve(records.size() + (size_t) n_pairs); W.book((long long)(records.capacity() - had) * (long long) sizeof(SscGrantRecord));} catch(const std::bad_alloc&) {bad[0] = 1;}
        }
        MPI_Allreduce(bad, any_bad, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(any_bad[0] || any_bad[1]) {break;}
        for(size_t a = 0; a < in.size(); a++) {
            const ssc_star& t = S[which[a]];
            in[a].f = (E[a] > 0) ? DMIN((double)(t.N_drawn - t.N_got) / (double)E[a], 0.5) : 0;
        }
        /* request, then grant (at most one record per pair counted) */
        ssc_run<SscRequestSpec>(list, in, aux);
        aux.out = G.data(); aux.records = W.rec; aux.capacity = W.n_rec;
        ssc_run<SscGrantSpec>(list, in, aux);
        W.close_pass();
        if(W.counters[1] > W.n_rec) {gizmo_request_controlled_stop(7812, "single-star gas collection: more grants than pairs", __FILE__, __LINE__, __FUNCTION__);}
        records.insert(records.end(), W.rec, W.rec + DMIN(W.counters[1], W.n_rec)); /* reserved above */
        /* stars inside the tolerance are done */
        int n_open = 0;
        for(size_t a = 0; a < in.size(); a++) {
            ssc_star& t = S[which[a]];
            t.N_got += G[a].N; t.n_split += G[a].n_split; t.n_remote += G[a].n_remote;
            for(int k = 0; k < 3; k++) {t.p[k] += G[a].p[k];}
            for(int k = 0; k < (SSC_NZ); k++) {t.Z[k] += G[a].Z[k];}
            if((double)(t.N_drawn - t.N_got) <= SSC_TOLERANCE * (double)t.N_drawn) {t.active = 0;} else {n_open++;}
        }
        int loc[2] = {n_open, gizmo_controlled_stop_local_reason() != NULL}, glob[2];
        MPI_Allreduce(loc, glob, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        any_active = glob[0]; any_bad[0] = glob[1];
    }

    if(any_bad[1] && ThisTask == 0) {printf("Single stars: more than %lld grants on a rank; the stars still short of their drawn mass are failed draws\n", (long long) SSC_MAX_GRANTS); fflush(stdout);}
    /* all memory the rest needs, before any donor loses mass */
    struct ssc_key {int task, index; bool operator<(const ssc_key& o) const {return (task != o.task) ? (task < o.task) : (index < o.index);}}; /* (ID, child, generation) repeats after 31 spawns of one cell; (rank, index) does not */
    std::vector<ssc_key> failed_mine, failed_all; std::vector<int> counts, displs, kept; std::vector<ssc_birth_row> rows, all;
    if(!any_bad[0]) {
        try {
            counts.resize(NTask); displs.resize(NTask); kept.reserve(S.size()); rows.reserve(S.size());
            if(ThisTask == 0) {all.resize((size_t) DMAX(tot_awaiting_gas_collection, 1));}
            for(ssc_star& t : S) {if(t.active) {failed_mine.push_back({ThisTask, t.i});}}
        } catch(const std::bad_alloc&) {bad[0] = 1;}
        MPI_Allreduce(bad, any_bad, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
    if(any_active && !any_bad[0]) { /* some star is still short after the last pass, on some rank: hand its grants back, exactly, on the donors' ranks */
        int nb = (int) (failed_mine.size() * sizeof(ssc_key)), tot = 0;
        MPI_Allgather(&nb, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
        for(int t = 0; t < NTask; t++) {displs[t] = tot; tot += counts[t];}
        try {failed_all.resize(tot / sizeof(ssc_key));} catch(const std::bad_alloc&) {bad[0] = 1;}
        MPI_Allreduce(bad, any_bad, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(!any_bad[0]) {
            MPI_Allgatherv(failed_mine.data(), nb, MPI_BYTE, failed_all.data(), counts.data(), displs.data(), MPI_BYTE, MPI_COMM_WORLD);
            std::sort(failed_all.begin(), failed_all.end());
            for(const SscGrantRecord& r : records) {
                if(std::binary_search(failed_all.begin(), failed_all.end(), ssc_key{r.task, r.index})) {ssc_slot_find(W.slots, W.n_slots, r.j)->grant -= r.g;}
            }
        }
    }
    if(any_bad[0]) { /* no donor has lost mass yet: none does, and no star is kept */
        if(bad[0]) {gizmo_request_controlled_stop(7813, "single-star gas collection: no memory for its lists (stars, donors, grants or birth log)", __FILE__, __LINE__, __FUNCTION__);}
        for(ssc_star& t : S) {t.active = 1; t.N_got = 0;}
    }

#ifdef GALSF_RESOLVEDISM_SF_CRITERION /* before the mass leaves: the density follows it. The parent, whether or not its draw got the gas; and every donor (the records are on its rank), also those of a failed draw */
    for(const ssc_star& t : S) {single_star_start_cooldown(t.parent);}
    for(const SscGrantRecord& r : records) {single_star_start_cooldown(r.j);}
#endif

    /* each donor loses its granted quanta once */
    if(!any_bad[0]) {for(int k = 0; k < W.n_slots; k++) {if(W.slots[k].j >= 0 && W.slots[k].grant > 0) {ssc_take_from_donor(W.slots[k].j, W.slots[k].grant, mu);}}}
    ssc_now = nullptr;

    /* the stars: collected mass, its momentum and metals; failed draws keep zero mass and are removed with the next
       rearrangement of the particle list */
    static constexpr uint64_t BIRTH_OFFSET_RNG_SALT = gizmo_loop_rng_salt("single_star_birth_offset");
    double M_collected_here = 0;
    for(ssc_star& t : S) {
        int ok = !t.active;
        if(ok) {
            double M = (double)t.N_got * mu;
            P[t.i].Mass = M;
#ifdef GALSF_RESOLVEDISM_WINDS
            SingleStars.M_birth[single_star_slot(P[t.i].StarIdx)] = M * UNIT_MASS_IN_SOLAR;
#endif
            for(int k = 0; k < 3; k++) {P[t.i].Vel[k] = (double)t.p[k] * ssc_pow2_at_least(t.N_drawn * mu) * ldexp(1.0, -60) / M;}
#ifdef METALS
            for(int k = 0; k < NUM_METAL_SPECIES; k++) {P[t.i].Metallicity[k] = (double)t.Z[k] * ssc_pow2_at_least(t.N_drawn * mu) * ldexp(1.0, -100) / M;}
            SingleStars.Z_birth[single_star_slot(P[t.i].StarIdx)] = P[t.i].Metallicity[0];
#endif
            /* off the parent cell, which survives: on one position with it (or with a star born in the same event) a snapshot restart would stop.
               The draw index holds the sibling number, since the stars' identity repeats after 31 spawns of one cell */
            const double h = DMAX(SSC_BIRTH_OFFSET * P[t.parent].KernelRadius, 2. * EPSILON_FOR_TREERND_SUBNODE_SPLITTING * DMAX(ForceSoftening_KernelRadius(t.parent), ForceSoftening_KernelRadius(t.i))); /* floor as for split cells (merge_split.cc) */
            const double c = 2. * single_star_random_number(t.i, BIRTH_OFFSET_RNG_SALT, (uint64_t)All.Ti_Current, 2 * (uint64_t)t.sibling) - 1., s = sqrt(DMAX(0., 1. - c * c));
            const double phi = 2. * M_PI * single_star_random_number(t.i, BIRTH_OFFSET_RNG_SALT, (uint64_t)All.Ti_Current, 2 * (uint64_t)t.sibling + 1), d[3] = {s * cos(phi), s * sin(phi), c};
            for(int k = 0; k < 3; k++) {P[t.i].Pos[k] += h * d[k];}
            host_walk_shadow_update_particle(t.i); /* mass and position */
            kept.push_back(t.i); M_collected_here += M;
        } else {
            P[t.i].Mass = 0; host_walk_shadow_update_particle(t.i); /* removed with the next rearrangement */
            single_star_record_free(P[t.i].StarIdx); P[t.i].StarIdx = 0;
        }
        if(!any_bad[0]) {
            rows.push_back({All.Time, (unsigned long long)P[t.i].ID, (unsigned long long)P[t.i].ID_child_number, (int)P[t.i].ID_generation, t.passes, ok, t.M_drawn,
                            (double)t.N_got * mu * UNIT_MASS_IN_SOLAR, t.R, t.rho_form, t.n_split, t.n_remote});
        }
    }
    if(!kept.empty()) {
        const int n_kept = (int) kept.size();
        gizmo_mark_position_dirty_indices(kept.data(), n_kept); gravity_note_set_positions(kept.data(), n_kept); /* the standing tree holds them at their new places */
        gizmo_motion_bound_raise(kept.data(), n_kept);
    }
    gpu_particles_arena_invalidate();
    if(any_bad[0]) {return 0;} /* the stop is pending */

    /* birth log on rank 0: one row per star */
    int nb = (int) (rows.size() * sizeof(ssc_birth_row)), tot = 0;
    MPI_Gather(&nb, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
    if(ThisTask == 0) {for(int t = 0; t < NTask; t++) {displs[t] = tot; tot += counts[t];}}
    MPI_Gatherv(rows.data(), nb, MPI_BYTE, all.data(), counts.data(), displs.data(), MPI_BYTE, 0, MPI_COMM_WORLD);
    if(ThisTask == 0 && tot > 0) {
        if(!FdSingleStarBirths) {
            char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];
            snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "single_star_births.txt");
            FdSingleStarBirths = fopen(buf, (RestartFlag == 0) ? "w" : "a");
            if(FdSingleStarBirths && RestartFlag == 0) {fprintf(FdSingleStarBirths, "# time ID child generation M_drawn[Msun] M_collected[Msun] R_last[code] passes ok(1)/failed_draw(0) split_grants remote_grants rho_parent[code]\n");}
        }
        const int n_rows = tot / (int) sizeof(ssc_birth_row); int n_fail = 0; long long n_split_tot = 0;
        for(int r = 0; r < n_rows; r++) {
            const ssc_birth_row& x = all[r];
            if(FdSingleStarBirths) {fprintf(FdSingleStarBirths, "%.16g %llu %llu %d %.17g %.17g %.10g %d %d %lld %lld %.10g\n", x.time, x.id, x.child, x.generation, x.M_drawn, x.M_collected, x.R, x.passes, x.ok, x.n_split, x.n_remote, x.rho_form);}
            if(!x.ok) {n_fail++;}
            n_split_tot += x.n_split;
        }
        if(FdSingleStarBirths) {fflush(FdSingleStarBirths);}
        printf("Single stars: %d new, %d failed draws (drawn mass not reached within %d passes; their gas returned), %lld grants from shared oversubscribed donors\n", n_rows, n_fail, SSC_MAX_PASSES, n_split_tot);
    }
    return M_collected_here;
}

/* make the zero-mass star i_star just spawned from gas cell i (spawn_star_from_gas) a single star of drawn mass M_drawn
   [Msun]: its record, and a place in the next collection */
void single_star_attach_to_new_star(int i_star, int i, double M_drawn)
{
    P[i_star].Type = 4;
    P[i_star].ForceSoftening = compute_force_softening_kernel_radius(i_star); /* the cached softening still holds the gas cell's */
    P[i_star].StellarAge = All.Time;
    P[i_star].dp = {}; /* the copy of the parent's: the tree takes that momentum once, from the parent */
#ifdef DO_DENSITY_AROUND_NONGAS_PARTICLES
    P[i_star].DensityAroundParticle = CellP[i].Density;
#endif
    force_tree_note_type_presence(i_star);
    struct single_star_record r; memset(&r, 0, sizeof(r)); r.M_drawn = M_drawn;
#ifdef METALS
    r.Z_birth = P[i].Metallicity[0]; /* the birth cell's; the collected value replaces it */
#endif
#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
    r.rho_birth = (float)(CellP[i].Density * All.cf_a3inv); /* physical */
#endif
    P[i_star].StarIdx = single_star_record_new(&r);
    if(P[i_star].StarIdx <= 0) {return;} /* no memory for its record: a stop is pending and the massless star is removed */
    try {ssc_births.push_back({i_star, i, CellP[i].Density});}
    catch(const std::bad_alloc&) {
        single_star_record_free(P[i_star].StarIdx); P[i_star].StarIdx = 0;
        gizmo_request_controlled_stop(7813, "single-star gas collection: no memory for the list of new stars", __FILE__, __LINE__, __FUNCTION__);
    }
}


#endif /* GALSF_RESOLVEDISM_SAMPLE_IMF */
