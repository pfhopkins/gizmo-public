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
#include "../declarations/gpu_rng.h"
#include "single_star_record.h"
#include "stellar_evolution_tables.h"

/* Deaths of IMF-sampled single stars (single_star_record.h), timed by the stellar-evolution tables: a star dies at its first
 * step past pre-main-sequence time + table lifetime at its drawn mass and birth metallicity. The table remnant type gives the
 * class: white dwarf = AGB death, every other type = supernova (failed ones included). A supernova is a source of the mechanical
 * feedback loop (mode 0) with the table ejecta of its mass before the loop and a nominal energy (1e51 erg, 0 for failed
 * supernovae and direct collapse; GALSF_RESOLVEDISM_SN_ENERGY_FROM_TABLES: the table's value per class), all of it heat; what
 * the loop leaves is the remnant. An AGB death is a source of mode 1 (mass return) with the table ejecta at 30 km/s: each cell takes
 * its share of mass and radial momentum, and the kinetic energy it does not gain as heat. A death that deposited nothing stays
 * pending and is counted. GALSF_RESOLVEDISM_WINDS: a star of 8 Msun and up returns the table's winds on each of its steps through
 * the same mode at the table's wind speed; what it still owes at the end of its life leaves one step before the death.
 * GALSF_RESOLVEDISM_TYPE_IA: a white dwarf explodes with the probability per step of a t^-1 delay-time distribution, as a supernova (mode
 * 0, 1e51 erg of heat) that leaves nothing: the dwarf leaves as Type Ia ejecta, and what the table's ejecta are more than its mass is
 * gas of the kernel that becomes Type Ia ejecta in place.
 * A star already past its death in the initial conditions is marked at start-up, without an event. Rows of single_star_events.txt are
 * written at the end of the step. */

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
    if(ftell(FdSingleStarEvents) == 0) {fprintf(FdSingleStarEvents, "# time ID child generation kind(1=SN,2=AGB,3=past death at start: no event,4=death pending,5=Type Ia) remnant_type M_drawn[Msun] M_particle_at_death[Msun] M_ejecta[Msun] M_remnant[Msun] E_nominal[erg] M_Z_ejecta[Msun] mass_residual[Msun] no_deposit_steps\n"); fflush(FdSingleStarEvents);}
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

#ifdef GALSF_RESOLVEDISM_WINDS
#define GALSF_RESOLVEDISM_WIND_MIN_MASS 8. /* drawn mass [Msun] from which a star returns winds during its life */
static inline double single_star_wind_log_age(double t) {return (t > 0) ? log10(DMAX(t, 100.)) : 0;} /* t [yr] since the pre-main sequence; the tables start at 100 yr; 0 = no wind yet */

/* the table's cumulative wind [Msun] of the star up to log_age */
static double single_star_wind_cumulative(double logM, double logZ, double log_age)
{
    double c = 0; if(log_age > 0) {for(int k = 0; k < STBL_NELEM; k++) {c += stellar_elem_ej_wind_cumulative(logM, logZ, log_age, k);}}
    return c;
}

/* the wind [Msun] star i owes now: the table's cumulative wind less what it has returned (birth mass less mass), so the total
   follows the table whatever was skipped in between. la: its table age, at most that of its death */
static double single_star_wind_owed(int i, int s, double *la)
{
    const double logM = log10(SingleStars.M_drawn[s]), logZ = log10(DMAX(SingleStars.Z_birth[s], 1e-10));
    *la = single_star_wind_log_age(DMIN(single_star_age_yr(i) - stellar_t_PMS(logM, logZ), stellar_lifetime(logM, logZ)));
    return DMAX(single_star_wind_cumulative(logM, logZ, *la) - (SingleStars.M_birth[s] - P[i].Mass * UNIT_MASS_IN_SOLAR), 0);
}

/* the delivery of dM [Msun] of wind by star i: element masses and energy. Composition: the table's wind between the last delivery
   and now (from nothing at the first: the table's first age already holds wind), an element that decreases set to 0 (returns 2);
   where the table does not resolve the interval, the surface composition (returns 1) */
static int single_star_wind_of(int i, double dM, struct single_star_event *ev)
{
    const int s = single_star_slot(P[i].StarIdx); double la, sum = 0, neg = 0; int how = 0;
    const double logM = log10(SingleStars.M_drawn[s]), logZ = log10(DMAX(SingleStars.Z_birth[s], 1e-10)), la_from = SingleStars.last_wind_log_age[s];
    memset(ev, 0, sizeof(*ev)); single_star_wind_owed(i, s, &la);
    for(int k = 0; k < STBL_NELEM; k++) {
        const double d = stellar_elem_ej_wind_cumulative(logM, logZ, la, k) - ((la_from > 0) ? stellar_elem_ej_wind_cumulative(logM, logZ, la_from, k) : 0);
        if(d > 0) {ev->y[k] = d; sum += d;} else {neg -= d;}
    }
    if(!(sum > 1.e-6 * dM)) {
        how = 1; sum = 0; for(int k = 0; k < STBL_NELEM; k++) {ev->y[k] = DMAX(stellar_surface_abundance(logM, logZ, la, k), 0); sum += ev->y[k];}
    } else if(neg > 1.e-10 * sum) {how = 2;}
    for(int k = 0; k < STBL_NELEM; k++) {ev->y[k] *= (sum > 0) ? dM / sum : 0;}
    ev->Mej = dM; ev->E = 0.5 * (dM / UNIT_MASS_IN_SOLAR) * pow(DMAX(stellar_v_wind(logM, logZ, la), 10.) / UNIT_VEL_IN_KMS, 2) * UNIT_ENERGY_IN_CGS;
    return how;
}

/* start-up: wind state of star i as read from initial conditions or a snapshot: kept if it holds a birth mass (and, in initial conditions, a
   wind age if the star has an age); else a star with winds is put on its table track: it has returned the table's wind up to now and
   owes none. A star without winds (low mass or dead) has its mass as birth mass */
static void single_star_wind_state_at_start(int i)
{
    const int s = single_star_slot(P[i].StarIdx), has_winds = (SingleStars.M_drawn[s] >= GALSF_RESOLVEDISM_WIND_MIN_MASS && !SingleStars.event_bits[s]);
    const double M = P[i].Mass * UNIT_MASS_IN_SOLAR; double la;
    if(SingleStars.M_birth[s] > 0 && (!has_winds || SingleStars.last_wind_log_age[s] > 0 || RestartFlag == 2 || single_star_age_yr(i) <= 0)) {SingleStars.M_birth[s] = DMAX(SingleStars.M_birth[s], M); return;} /* at least its mass: rounding in the file */
    SingleStars.M_birth[s] = M;
    if(!has_winds) {return;}
    const double cum = single_star_wind_owed(i, s, &la); /* nothing returned yet: all of it */
    SingleStars.M_birth[s] += cum; SingleStars.last_wind_log_age[s] = la;
}
#endif

#ifdef GALSF_RESOLVEDISM_TYPE_IA
/* delay-time distribution (Maoz & Mannucci 2012, Maoz & Graur 2017): rate proportional to 1/t from 40 Myr on. The number is nominal: dwarfs that
   have exploded no longer contribute, which leaves 1.6e-3 per Msun formed */
static constexpr double IA_T_MIN_GYR = 0.04, IA_T_MAX_GYR = 13.7, IA_N_PER_MSUN = 1.664e-3;
static constexpr uint64_t SINGLE_STAR_IA_RNG_SALT = gizmo_loop_rng_salt("single_star_type_ia");

/* probability that the white dwarf in slot s explodes within dt [Gyr] at age t [Gyr]: the rate per mass formed, given to the progenitors already
   dead (fraction f_dead of the mass formed) by their drawn mass */
static double single_star_type_ia_probability(int s, double t, double dt)
{
    if(!(t >= IA_T_MIN_GYR) || !(dt > 0)) {return 0;}
    const double f_dead = DMAX(stellar_ia_fdead(t * 1.e9, log10(DMAX(SingleStars.Z_birth[s], 1e-10))), 1.e-6);
    return IA_N_PER_MSUN / log(IA_T_MAX_GYR / IA_T_MIN_GYR) * (dt / t) * SingleStars.M_drawn[s] / f_dead;
}

/* the table's Type Ia ejecta [Msun] by element for the star in slot s; returns their sum */
static double single_star_type_ia_ejecta(int s, double *y)
{
    const double logZ = log10(DMAX(SingleStars.Z_birth[s], 1e-10)); double sum = 0;
    for(int k = 0; k < STBL_NELEM; k++) {y[k] = DMAX(stellar_type_ia_yield(logZ, k), 0); sum += y[k];}
    return sum;
}

/* gas [code] that becomes Type Ia ejecta in place at the event of star i: the table's ejecta less the white dwarf; 0 if it has no Type Ia */
double single_star_type_ia_converted_gas(int i)
{
    if(P[i].StarIdx <= 0) {return 0;}
    const int s = single_star_slot(P[i].StarIdx); double y[STBL_NELEM];
    if(SingleStars.event_bits[s] != SINGLE_STAR_EVENT_AGB_DONE) {return 0;}
    return DMAX(single_star_type_ia_ejecta(s, y) / UNIT_MASS_IN_SOLAR - SingleStars.M_at_SN_trigger[s], 0);
}
#endif

/* the death of star i, or the Type Ia of a white dwarf, from its record (the mass before the loop) and the tables */
static void single_star_event_of(int i, struct single_star_event *ev)
{
    const int s = single_star_slot(P[i].StarIdx);
    const double logM = log10(SingleStars.M_drawn[s]), logZ = log10(DMAX(SingleStars.Z_birth[s], 1e-10));
    ev->remnant_type = stellar_remnant_type(logM, logZ);
    ev->M_death = SingleStars.M_at_SN_trigger[s] * UNIT_MASS_IN_SOLAR;
#ifdef GALSF_RESOLVEDISM_TYPE_IA
    if(SingleStars.event_bits[s] == SINGLE_STAR_EVENT_AGB_DONE) { /* all of the dwarf, with the composition of the table's ejecta */
        const double sum = single_star_type_ia_ejecta(s, ev->y);
        for(int k = 0; k < STBL_NELEM; k++) {ev->y[k] *= (sum > 0) ? ev->M_death / sum : 0;}
        ev->M_rem = 0; ev->Mej = ev->M_death; ev->E = 1.e51; return;
    }
#endif
#ifdef GALSF_RESOLVEDISM_SN_ENERGY_FROM_TABLES
    ev->E = StellarTbl.sn_energy_erg[ev->remnant_type];
#else
    ev->E = (ev->remnant_type == REM_FSN || ev->remnant_type == REM_DBH) ? 0 : 1.e51;
#endif
#ifdef GALSF_RESOLVEDISM_WINDS
    ev->M_rem = stellar_death_ejecta(logM, logZ, ev->M_death, ev->y, SingleStars.M_drawn[s] >= GALSF_RESOLVEDISM_WIND_MIN_MASS);
#else
    ev->M_rem = stellar_death_ejecta(logM, logZ, ev->M_death, ev->y);
#endif
    ev->Mej = 0; for(int k = 0; k < STBL_NELEM; k++) {ev->Mej += ev->y[k];}
    if(ev->remnant_type == REM_WD) {ev->E = 0.5 * (ev->Mej / UNIT_MASS_IN_SOLAR) * pow(GALSF_RESOLVEDISM_AGB_SPEED_KMS / UNIT_VEL_IN_KMS, 2) * UNIT_ENERGY_IN_CGS;}
}

/* single-star branch of particle2in_addFB_fromstars: ejecta mass, the speed that carries the nominal energy, and yields */
void single_star_particle2in(struct addFB_evaluate_data_in_ *in, int i, int fb_loop_iteration)
{
    in->Msne = 0; in->SNe_v_ejecta = 0;
    if(!(fb_loop_iteration == 0 && P[i].SNe_ThisTimeStep > 0) && !(fb_loop_iteration == 1 && P[i].MassReturn_ThisTimeStep > 0)) {return;}
    struct single_star_event ev;
#ifdef GALSF_RESOLVEDISM_WINDS
    if(!(SingleStars.M_at_SN_trigger[single_star_slot(P[i].StarIdx)] > 0)) {single_star_wind_of(i, P[i].MassReturn_ThisTimeStep * P[i].Mass * UNIT_MASS_IN_SOLAR, &ev);} else
#endif
    single_star_event_of(i, &ev);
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

/* single-star branch of mechanical_fb_calculate_eventrates (called from a threaded loop): the death of star i, if due, or a Type Ia.
   Returns the rate that makes one event of this step [1/(Msun Myr)], for the columns of MechFeedbackEvents.txt */
double single_star_eventrates(int i, double dt)
{
    const int s = single_star_slot(P[i].StarIdx);
#ifdef GALSF_RESOLVEDISM_TYPE_IA
    if(SingleStars.event_bits[s] == SINGLE_STAR_EVENT_AGB_DONE) {
        if(SingleStars.M_at_SN_trigger[s] > 0) { /* pending: a source again after trunk's counting */
#ifdef _OPENMP
#pragma omp critical(single_star_event_rows)
#endif
            {try {ssfb_pending.push_back(i);} catch(const std::bad_alloc &) {ssfb_stop = 2;}}
            return 0;
        }
        /* the star's own step, not dt: GALSF_LIMIT_FBTIMESTEPS_FROM_BELOW floors dt, and an event drawn between two feedback steps stays pending */
#ifdef DILATION_FOR_STELLAR_KINEMATICS_ONLY
        const double dt_own = P[i].integertime_step() * (All.Timebase_interval / All.cf_hubble_a); /* ages run undilated */
#else
        const double dt_own = get_particle_timestep_in_physical(i, P);
#endif
        if(!(single_star_random_number(i, SINGLE_STAR_IA_RNG_SALT, (uint64_t)All.Ti_Current, 0) < single_star_type_ia_probability(s, single_star_age_yr(i) * 1.e-9, dt_own * UNIT_TIME_IN_GYR))) {return 0;}
        SingleStars.M_at_SN_trigger[s] = P[i].Mass; P[i].SNe_ThisTimeStep = 1; return 1. / (P[i].Mass * UNIT_MASS_IN_SOLAR * dt * UNIT_TIME_IN_MYR);
    }
#endif
    if(SingleStars.event_bits[s]) {return 0;} /* dead */
    const double logM = log10(SingleStars.M_drawn[s]), logZ = log10(DMAX(SingleStars.Z_birth[s], 1e-10));
    double t_pms, t_life; const int bad = !single_star_death_age(s, &t_pms, &t_life), pending = (SingleStars.M_at_SN_trigger[s] > 0);
    const double age = single_star_age_yr(i);
#ifdef GALSF_RESOLVEDISM_WINDS
    if(!pending && !bad && SingleStars.M_drawn[s] >= GALSF_RESOLVEDISM_WIND_MIN_MASS) {
        double la; const double dM = single_star_wind_owed(i, s, &la);
        if(age <= t_pms + t_life ? dM > 1.e-10 : (dM > 1.e-6 && SingleStars.no_deposit_count[s] < 2)) {P[i].MassReturn_ThisTimeStep = DMIN(dM / (P[i].Mass * UNIT_MASS_IN_SOLAR), 1); return 0;}
        SingleStars.no_deposit_count[s] = 0;
    }
#endif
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
    for(int i = 0; RestartFlag == 0 && i < NumPart; i++) {
        if(P[i].Type != 4 || P[i].StarIdx <= 0) {continue;}
        const int s = single_star_slot(P[i].StarIdx); double t_pms, t_life;
        if(SingleStars.event_bits[s] || !single_star_death_age(s, &t_pms, &t_life) || single_star_age_yr(i) <= t_pms + t_life) {continue;} /* a bad lifetime stops the run at the star's first step */
        const double M = P[i].Mass * UNIT_MASS_IN_SOLAR, x[6] = {0, M, 0, 0, 0, 0};
        if(single_star_row(i, s, SINGLE_STAR_EVENT_PAST_DEATH_AT_START, stellar_remnant_type(log10(SingleStars.M_drawn[s]), log10(DMAX(SingleStars.Z_birth[s], 1e-10))), M, x)) {SingleStars.event_bits[s] = SINGLE_STAR_EVENT_PAST_DEATH_AT_START;}
    }
#ifdef GALSF_RESOLVEDISM_WINDS
    for(int i = 0; RestartFlag != 1 && i < NumPart; i++) {if(P[i].Type == 4 && P[i].StarIdx > 0) {single_star_wind_state_at_start(i);}}
#endif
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
        if(P[i].StarIdx > 0 && SingleStars.M_at_SN_trigger[single_star_slot(P[i].StarIdx)] > 0) {SingleStars.M_at_SN_trigger[single_star_slot(P[i].StarIdx)] = P[i].Mass;}
    }
}

#ifdef GALSF_RESOLVEDISM_WINDS
/* end of the step: a wind that left moves the star's wind age to now; past the end of life one that found no gas in a feedback loop is
   counted (after two the star dies) */
static void single_star_winds_finish(int loop_ran)
{
    static long long n_how[3] = {0, 0, 0};
    for(int i : ActiveParticleList) {
        if(P[i].Type != 4 || P[i].StarIdx <= 0 || P[i].MassReturn_ThisTimeStep <= 0) {continue;}
        const int s = single_star_slot(P[i].StarIdx);
        if(SingleStars.M_at_SN_trigger[s] > 0 || SingleStars.event_bits[s]) {continue;}
        const double f = P[i].MassReturn_ThisTimeStep, M = P[i].Mass * UNIT_MASS_IN_SOLAR; double la, t_pms, t_life;
        if(single_star_wind_owed(i, s, &la) > 0.5 * f * M) { /* still owed */
            if(loop_ran && SingleStars.no_deposit_count[s] < UINT16_MAX && single_star_death_age(s, &t_pms, &t_life) && single_star_age_yr(i) > t_pms + t_life) {SingleStars.no_deposit_count[s]++;}
            continue;
        }
        struct single_star_event ev; const int how = single_star_wind_of(i, f * M, &ev); n_how[how]++;
        if(how && (n_how[how] & (n_how[how] - 1)) == 0) {printf("single star winds: task %d: %lld deliveries so far (now ID=%llu, %g Msun) %s\n", ThisTask, n_how[how], (unsigned long long)P[i].ID, f * M, (how == 1) ? "with the surface composition (interval not resolved by the table)" : "with an element that decreases in the table set to 0");}
        SingleStars.last_wind_log_age[s] = la; SingleStars.no_deposit_count[s] = 0;
    }
}
#endif

/* end of the step (collective only on a step with events): a death whose ejecta left is done, what the loop left is the
   remnant; one that deposited nothing stays pending; then the step's rows. loop_ran: the feedback loop was due this step */
void single_star_feedback_finish(int loop_ran)
{
#ifdef GALSF_RESOLVEDISM_WINDS
    single_star_winds_finish(loop_ran);
#endif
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
        const int type_ia = (SingleStars.event_bits[s] == SINGLE_STAR_EVENT_AGB_DONE), gone = (type_ia || ev.remnant_type == REM_PISN);
        const double x[6] = {removed, gone ? 0 : M_now, (removed > 0) ? ev.E : 0., z, M_now - ev.M_rem, (double)SingleStars.no_deposit_count[s]};
        const int done = (ev.remnant_type == REM_WD && !type_ia) ? SINGLE_STAR_EVENT_AGB_DONE : SINGLE_STAR_EVENT_SN_DONE;
        if(!single_star_row(i, s, type_ia ? 5 : done, ev.remnant_type, ev.M_death, x)) {continue;} /* no row: the state stays, the run stops */
        if(gone) {P[i].Mass = 0; host_walk_shadow_update_particle(i);} /* pair instability, Type Ia: nothing is left */
        SingleStars.event_bits[s] = done; SingleStars.M_at_SN_trigger[s] = 0; SingleStars.no_deposit_count[s] = 0;
        P[i].SNe_ThisTimeStep = 0; P[i].MassReturn_ThisTimeStep = 0;
    }
    single_star_events_flush();
    if(ssfb_stop) {gizmo_request_controlled_stop(1, "single star: a death did not leave the table remnant, or no memory for a death row", __FILE__, __LINE__, __func__);}
    gizmo_exit_bad_stop_if_requested("single_star_feedback_finish");
}

#endif
