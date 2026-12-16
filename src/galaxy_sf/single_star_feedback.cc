/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
#include <mpi.h>
#include <stdio.h>
#include <math.h>
#include <vector>
#include <algorithm>
#include <new>
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "single_star_record.h"
#include "stellar_evolution_tables.h"

/* Deaths of IMF-sampled single stars (single_star_record.h), timed by the stellar-evolution tables: a star dies at its first
 * step past pre-main-sequence time + table lifetime at its drawn mass and birth metallicity. The table remnant type gives the
 * class: white dwarf = AGB death, every other type = supernova (failed ones included). A supernova is a source of the mechanical
 * feedback loop (mode 0) with the table ejecta of its mass before the loop and a nominal energy (1e51 erg, 0 for failed
 * supernovae and direct collapse; GALSF_RESOLVEDISM_SN_ENERGY_FROM_TABLES: the table's value per class), all of it heat; what
 * the loop leaves is the remnant. An AGB death is a source of mode 1 (mass return) with the table ejecta at 30 km/s: each cell takes
 * its share of mass and radial momentum, and the kinetic energy it does not gain as heat. A death that deposited nothing stays
 * pending and is counted. A star already past its death in the initial conditions is marked at start-up, without an event. Rows of
 * single_star_events.txt are written at the end of the step. */

#if defined(GALSF_RESOLVEDISM_STELLAR_TABLES) && defined(GALSF_RESOLVEDISM) && defined(GALSF_FB_MECHANICAL)

/* one row; the identity as in single_star_births.txt; x = M_ejecta, M_remnant [Msun], E_nominal [erg], M_Z_ejecta, mass residual [Msun], steps without deposit */
struct ssfb_row {double time, M_drawn, M_death, x[6]; unsigned long long id, child; int generation, kind, remnant_type;};
static std::vector<ssfb_row> ssfb_rows;
static std::vector<int> ssfb_pending; /* this step's stars with a supernova that has not deposited yet */
static int ssfb_agb_deaths = 0; /* this step's AGB deaths on this rank, new and pending (not in trunk's count of supernovae) */
static int ssfb_stop = 0; /* this rank asks for a stop: 1 bad table value, 2 no memory for a row, 3 a remnant that is not the table's */
static int ssfb_step_has_events = 0; /* some rank holds rows or a death this step (the same on all ranks) */
static FILE *FdSingleStarEvents = NULL;

/* rank 0, with the other log files */
void single_star_events_open(void)
{
    char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "single_star_events.txt");
    if(!(FdSingleStarEvents = fopen(buf, (RestartFlag == 0) ? "w" : "a"))) {printf("error in opening file '%s'\n", buf); endrun(1);}
    fseek(FdSingleStarEvents, 0, SEEK_END);
    if(ftell(FdSingleStarEvents) == 0) {fprintf(FdSingleStarEvents, "# time ID child generation kind(1=SN,2=AGB,3=past death at start: no event,4=death pending) remnant_type M_drawn[Msun] M_particle_at_death[Msun] M_ejecta[Msun] M_remnant[Msun] E_nominal[erg] M_Z_ejecta[Msun] mass_residual[Msun] no_deposit_steps\n"); fflush(FdSingleStarEvents);}
}

/* stores a row of star i (callers in a threaded loop hold the lock); false, with a stop request, if it could not be stored */
static bool single_star_row(int i, int s, int kind, int remnant_type, double M_death, const double *x)
{
    ssfb_row row = {All.Time, SingleStars.M_drawn[s], M_death, {x[0], x[1], x[2], x[3], x[4], x[5]}, (unsigned long long)P[i].ID, (unsigned long long)P[i].ID_child_number, (int)P[i].ID_generation, kind, remnant_type};
    try {ssfb_rows.push_back(row);} catch(const std::bad_alloc &) {ssfb_stop = 2; return false;}
    return true;
}

/* not dead (a pending death included); i has a record */
int single_star_is_alive(int i) {return SingleStars.event_bits[single_star_slot(P[i].StarIdx)] == 0;}

/* time since birth [yr], without the floor of evaluate_stellar_age_Gyr */
static inline double single_star_age_yr(int i) {return DMAX(evaluate_time_since_t_initial_in_Gyr(P[i].StellarAge), 0.) * 1.e9;}

/* table element of the species slots 1..10 (slot 0 = all metals C..Zn; H implicit) */
static const int single_star_species_slot_elem[11] = {-1, ELEM_He, ELEM_C, ELEM_N, ELEM_O, ELEM_Ne, ELEM_Mg, ELEM_Si, ELEM_S, ELEM_Ca, ELEM_Fe};

struct single_star_event {
    int remnant_type;
    double M_death, M_rem, Mej, E; /* [Msun], [Msun], [Msun], [erg]; E of an AGB death: the kinetic energy of its ejecta */
    double y[STBL_NELEM];          /* element ejecta [Msun], sum = Mej */
};

#define GALSF_RESOLVEDISM_AGB_SPEED_KMS 30. /* ejection speed of the envelope of an AGB star (planetary nebula) */

/* the death of star i, from its record (the mass before the loop) and the tables */
static void single_star_event_of(int i, struct single_star_event *ev)
{
    const int s = single_star_slot(P[i].StarIdx);
    const double logM = log10(SingleStars.M_drawn[s]), logZ = log10(DMAX(SingleStars.Z_birth[s], 1e-10));
    ev->remnant_type = stellar_remnant_type(logM, logZ);
    ev->M_death = SingleStars.M_at_SN_trigger[s] * UNIT_MASS_IN_SOLAR;
#ifdef GALSF_RESOLVEDISM_SN_ENERGY_FROM_TABLES
    ev->E = StellarTbl.sn_energy_erg[ev->remnant_type];
#else
    ev->E = (ev->remnant_type == REM_FSN || ev->remnant_type == REM_DBH) ? 0 : 1.e51;
#endif
    ev->M_rem = stellar_death_ejecta(logM, logZ, ev->M_death, ev->y);
    ev->Mej = 0; for(int k = 0; k < STBL_NELEM; k++) {ev->Mej += ev->y[k];}
    if(ev->remnant_type == REM_WD) {ev->E = 0.5 * (ev->Mej / UNIT_MASS_IN_SOLAR) * pow(GALSF_RESOLVEDISM_AGB_SPEED_KMS / UNIT_VEL_IN_KMS, 2) * UNIT_ENERGY_IN_CGS;}
}

/* single-star branch of particle2in_addFB_fromstars: ejecta mass, the speed that carries the nominal energy, and yields */
void single_star_particle2in(struct addFB_evaluate_data_in_ *in, int i, int fb_loop_iteration)
{
    in->Msne = 0; in->SNe_v_ejecta = 0;
    if(!(fb_loop_iteration == 0 && P[i].SNe_ThisTimeStep > 0) && !(fb_loop_iteration == 1 && P[i].MassReturn_ThisTimeStep > 0)) {return;}
    struct single_star_event ev; single_star_event_of(i, &ev);
    if(ev.Mej <= 0) {return;}
    in->Msne = ev.Mej / UNIT_MASS_IN_SOLAR;
    in->SNe_v_ejecta = sqrt(2. * (ev.E / UNIT_ENERGY_IN_CGS) / in->Msne);
#ifdef METALS
    double z = 0; for(int k = ELEM_C; k < STBL_NELEM; k++) {z += ev.y[k];}
    for(int k = 0; k < NUM_METAL_SPECIES; k++) {in->yields[k] = 0;} /* other slots are only diluted */
    in->yields[0] = z / ev.Mej;
#if (NUM_LIVE_SPECIES_FOR_COOLTABLES >= 10)
    for(int k = 1; k <= 10; k++) {in->yields[k] = ev.y[single_star_species_slot_elem[k]] / ev.Mej;}
#endif
#endif
}

/* age at death [yr] from the tables; false if the table lifetime is not positive and finite */
static inline bool single_star_death_age(int s, double *t_pms, double *t_life)
{
    const double logM = log10(SingleStars.M_drawn[s]), logZ = log10(DMAX(SingleStars.Z_birth[s], 1e-10));
    *t_pms = stellar_t_PMS(logM, logZ); *t_life = stellar_lifetime(logM, logZ);
    return (*t_life > 0) && isfinite(*t_pms + *t_life);
}

/* single-star branch of mechanical_fb_calculate_eventrates (called from a threaded loop): the death of star i, if due.
   Returns the rate that makes one event of this step [1/(Msun Myr)], for the columns of MechFeedbackEvents.txt */
double single_star_eventrates(int i, double dt)
{
    const int s = single_star_slot(P[i].StarIdx);
    if(SingleStars.event_bits[s]) {return 0;} /* dead */
    const double logM = log10(SingleStars.M_drawn[s]), logZ = log10(DMAX(SingleStars.Z_birth[s], 1e-10));
    double t_pms, t_life; const int bad = !single_star_death_age(s, &t_pms, &t_life), pending = (SingleStars.M_at_SN_trigger[s] > 0);
    const double age = single_star_age_yr(i);
    if(!pending && !bad && age <= t_pms + t_life) {return 0;}
    const int remnant_type = stellar_remnant_type(logM, logZ);
    double rate = 0;
#ifdef _OPENMP
#pragma omp critical(single_star_event_rows)
#endif
    {
        if(pending && remnant_type == REM_WD) {P[i].MassReturn_ThisTimeStep = 1; ssfb_agb_deaths++;
        } else if(pending) { /* a source again after trunk's counting: not a new event */
            try {ssfb_pending.push_back(i);} catch(const std::bad_alloc &) {ssfb_stop = 2;}
        } else if(bad) { /* not a death */
            if(!ssfb_stop) {printf("single star ID=%llu child=%llu generation=%d (M_drawn=%g Msun, Z_birth=%g): table lifetime %g yr, pre-main sequence %g yr\n", (unsigned long long)P[i].ID, (unsigned long long)P[i].ID_child_number, (int)P[i].ID_generation, SingleStars.M_drawn[s], SingleStars.Z_birth[s], t_life, t_pms);}
            ssfb_stop = 1;
        } else if(remnant_type != REM_WD) { /* supernova: a source this step */
            SingleStars.M_at_SN_trigger[s] = P[i].Mass; P[i].SNe_ThisTimeStep = 1; rate = 1. / (P[i].Mass * UNIT_MASS_IN_SOLAR * dt * UNIT_TIME_IN_MYR);
        } else {SingleStars.M_at_SN_trigger[s] = P[i].Mass; P[i].MassReturn_ThisTimeStep = 1; ssfb_agb_deaths++;} /* AGB death: a source this step */
    }
    return rate;
}

/* collective, on a step with events: rank 0 writes the step's rows, in order of identity */
static void single_star_events_flush(void)
{
    int n = (int)(ssfb_rows.size() * sizeof(ssfb_row)), tot = 0;
    int *counts = (int *) mymalloc("ssfb_counts", 2 * NTask * sizeof(int)), *displs = counts + NTask;
    MPI_Gather(&n, 1, MPI_INT, counts, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if(ThisTask == 0) {for(int t = 0; t < NTask; t++) {displs[t] = tot; tot += counts[t];}}
    ssfb_row *all = (ssfb_row *) mymalloc("ssfb_all_rows", tot + sizeof(ssfb_row));
    MPI_Gatherv(ssfb_rows.data(), n, MPI_BYTE, all, counts, displs, MPI_BYTE, 0, MPI_COMM_WORLD);
    ssfb_rows.clear();
    if(ThisTask == 0) {
        std::sort(all, all + tot / sizeof(ssfb_row), [](const ssfb_row &a, const ssfb_row &b) {return (a.id != b.id) ? a.id < b.id : (a.child != b.child) ? a.child < b.child : (a.generation != b.generation) ? a.generation < b.generation : a.kind < b.kind;});
        for(const ssfb_row *x = all; x < all + tot / sizeof(ssfb_row); x++) {fprintf(FdSingleStarEvents, "%.16g %llu %llu %d %d %d %.17g %.17g %.17g %.17g %.6e %.17g %.6e %d\n", x->time, x->id, x->child, x->generation, x->kind, x->remnant_type, x->M_drawn, x->M_death, x->x[0], x->x[1], x->x[2], x->x[3], x->x[4], (int)x->x[5]);}
        fflush(FdSingleStarEvents);
    }
    myfree(all); myfree(counts);
}

/* start-up (collective), once ages and tables are set: a star already past its death in the initial conditions is marked, with a row
   and no event (to keep such a star alive instead: no row, no state). Snapshots and restart files hold the mark */
void single_star_feedback_start(void)
{
    if(RestartFlag != 0) {return;}
    for(int i = 0; i < NumPart; i++) {
        if(P[i].Type != 4 || P[i].StarIdx <= 0) {continue;}
        const int s = single_star_slot(P[i].StarIdx); double t_pms, t_life;
        if(SingleStars.event_bits[s] || !single_star_death_age(s, &t_pms, &t_life) || single_star_age_yr(i) <= t_pms + t_life) {continue;} /* a bad lifetime stops the run at the star's first step */
        const double M = P[i].Mass * UNIT_MASS_IN_SOLAR, x[6] = {0, M, 0, 0, 0, 0};
        if(single_star_row(i, s, SINGLE_STAR_EVENT_PAST_DEATH_AT_START, stellar_remnant_type(log10(SingleStars.M_drawn[s]), log10(DMAX(SingleStars.Z_birth[s], 1e-10))), M, x)) {SingleStars.event_bits[s] = SINGLE_STAR_EVENT_PAST_DEATH_AT_START;}
    }
    single_star_events_flush();
    if(ssfb_stop) {gizmo_request_controlled_stop(1, "single star: no memory for a row of single_star_events.txt", __FILE__, __LINE__, __func__);}
}

/* the reduction of determine_where_SNe_occur (six log sums to rank 0), carrying whether the step has single-star events and a stop request */
void single_star_deaths_reduce(const double *loc_diag, double *glob_diag)
{
    double loc[8], glob[8];
    for(int k = 0; k < 6; k++) {loc[k] = loc_diag[k];}
    for(int i : ssfb_pending) {P[i].SNe_ThisTimeStep = 1;}
    loc[6] = (double) (ssfb_rows.size() + ssfb_pending.size() + ssfb_agb_deaths) + loc_diag[4]; loc[7] = (double) ssfb_stop;
    ssfb_pending.clear(); ssfb_agb_deaths = 0;
    MPI_Allreduce(loc, glob, 8, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    for(int k = 0; k < 6; k++) {glob_diag[k] = glob[k];}
    ssfb_step_has_events = (glob[6] > 0);
    if(glob[7] > 0) {
        single_star_events_flush();
        if(ssfb_stop) {gizmo_request_controlled_stop(1, "single star: table lifetime not positive and finite, or no memory for a death row", __FILE__, __LINE__, __func__);}
        gizmo_exit_bad_stop_if_requested("single_star_deaths");
    }
}

/* before the feedback loop: the mass the event is computed from */
void single_star_feedback_prepare(const int *list, int n)
{
    for(int a = 0; a < n; a++) {
        const int i = list[a];
        if(P[i].StarIdx > 0 && (P[i].SNe_ThisTimeStep > 0 || P[i].MassReturn_ThisTimeStep > 0)) {SingleStars.M_at_SN_trigger[single_star_slot(P[i].StarIdx)] = P[i].Mass;}
    }
}

/* end of the step (collective only on a step with events): a death whose ejecta left is done, what the loop left is the
   remnant; one that deposited nothing stays pending; then the step's rows */
void single_star_feedback_finish(void)
{
    if(!ssfb_step_has_events) {return;}
    ssfb_step_has_events = 0;
    for(int i : ActiveParticleList) {
        if(P[i].Type != 4 || P[i].StarIdx <= 0 || (P[i].SNe_ThisTimeStep <= 0 && P[i].MassReturn_ThisTimeStep <= 0)) {continue;}
        const int s = single_star_slot(P[i].StarIdx);
        if(!(SingleStars.M_at_SN_trigger[s] > 0)) {continue;}
        struct single_star_event ev; single_star_event_of(i, &ev);
        const double M_now = P[i].Mass * UNIT_MASS_IN_SOLAR, removed = ev.M_death - M_now;
        double z = 0; for(int k = ELEM_C; k < STBL_NELEM; k++) {z += ev.y[k];}
        if(ev.Mej > 0 && removed <= 0) { /* nothing left the star: again on its next step */
            if(SingleStars.no_deposit_count[s] < UINT16_MAX) {SingleStars.no_deposit_count[s]++;}
            const double x[6] = {ev.Mej, M_now, ev.E, z, 0, 1};
            if(SingleStars.no_deposit_count[s] == 1) {single_star_row(i, s, 4, ev.remnant_type, ev.M_death, x);}
            continue;
        }
        if(fabs(M_now - ev.M_rem) > 1.e-10 * ev.M_death) { /* the loop did not leave the table remnant */
            printf("single star ID=%llu child=%llu generation=%d: mass after its death %.17g Msun, table remnant %.17g Msun (mass before %.17g, table ejecta %.17g)\n", (unsigned long long)P[i].ID, (unsigned long long)P[i].ID_child_number, (int)P[i].ID_generation, M_now, ev.M_rem, ev.M_death, ev.Mej);
            ssfb_stop = 3; continue;
        }
        const int gone = (ev.remnant_type == REM_PISN);
        const double x[6] = {removed, gone ? 0 : M_now, (removed > 0) ? ev.E : 0., z, M_now - ev.M_rem, (double)SingleStars.no_deposit_count[s]};
        const int done = (ev.remnant_type == REM_WD) ? SINGLE_STAR_EVENT_AGB_DONE : SINGLE_STAR_EVENT_SN_DONE;
        if(!single_star_row(i, s, done, ev.remnant_type, ev.M_death, x)) {continue;} /* no row: the state stays, the run stops */
        if(gone) {P[i].Mass = 0; host_walk_shadow_update_particle(i);} /* pair instability: nothing is left */
        SingleStars.event_bits[s] = done; SingleStars.M_at_SN_trigger[s] = 0; SingleStars.no_deposit_count[s] = 0;
        P[i].SNe_ThisTimeStep = 0; P[i].MassReturn_ThisTimeStep = 0;
    }
    single_star_events_flush();
    if(ssfb_stop) {gizmo_request_controlled_stop(1, "single star: a death did not leave the table remnant, or no memory for a death row", __FILE__, __LINE__, __func__);}
    gizmo_exit_bad_stop_if_requested("single_star_feedback_finish");
}

#endif
