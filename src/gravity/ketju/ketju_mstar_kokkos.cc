/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* KETJU: the interface to the MSTAR library, the C++/Kokkos version of the regularised integrator of Rantala et al. 2020
   (MNRAS 492, 4131) with the options of KETJU (Mannerkoski et al. 2023, MNRAS 524, 4062).
   Calls the GPLv3 library ketju-integrator (Copyright (C) 2026 Ulrich Steinwandel), which derives from the KETJU integrator library
   (Copyright (C) 2019-2022 Antti Rantala, Matias Mannerkoski, and contributors, GPLv3). */
#include <mpi.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <set>
#include "../../declarations/allvars.h"
#include "../../core/proto.h"
#include "ketju_mstar_kokkos.h"

#ifdef KETJU_REGULARIZATION
#include <mstar/mstar.hpp>

#define KETJU_DEVICE_MIN_BODIES 32 /* GPU builds: smaller groups are integrated on the host, where the launch latency does not dominate */
#define KETJU_TEAM_ROWS_MAX_N_HOST 32   /* up to this many bodies all extrapolation rows run in one team (measured crossover) */
#define KETJU_TEAM_ROWS_MAX_N_DEVICE 96

struct ketju_mstar_side {MPI_Comm comm; mstar::System *sys;}; /* kept in ketju_system::internal_state; sys on the integrating task */
static std::set<ketju_mstar_side *> ketju_live_systems;

static ketju_mstar_side *ketju_side(struct ketju_system *R) {return reinterpret_cast<ketju_mstar_side *>(R->internal_state);}

void kj_mstar_startup(void)
{
    if(ThisTask == 0) {printf("KETJU: MSTAR commit %s on Kokkos %s (host %s)\n", KETJU_MSTAR_COMMIT, mstar::execution_space_name(), mstar::host_execution_space_name()); fflush(stdout);}
    if(!mstar::mpi_enabled()) /* the tasks holding a large chain integrate it together */
    {
        if(ThisTask == 0) {printf("KETJU: the MSTAR install was built without MPI (MSTAR_ENABLE_MPI=OFF): install it with scripts/get_ketju.sh\n");}
        endrun(7813);
    }
}

void kj_mstar_create_system(struct ketju_system *R, int num_pn_particles, int num_other_particles, MPI_Comm comm)
{
    const int n = num_pn_particles + num_other_particles;
    memset(R, 0, sizeof(*R));
    R->num_particles = n; R->num_pn_particles = num_pn_particles;
    struct ketju_system_physical_state *ps = R->physical_state = (struct ketju_system_physical_state *)calloc(1, sizeof(*ps));
    ps->mass = (double *)calloc(n, sizeof(double));
    ps->pos = (double (*)[3])calloc(n, sizeof(double[3]));
    ps->vel = (double (*)[3])calloc(n, sizeof(double[3]));
    ps->spin = (double (*)[3])calloc(n, sizeof(double[3]));
    R->perf = (struct ketju_performance_counters *)calloc(1, sizeof(*R->perf));
    R->options = (struct ketju_integration_options *)malloc(sizeof(*R->options)); *R->options = ketju_default_integration_options;
    R->constants = (struct ketju_natural_constants *)malloc(sizeof(*R->constants)); *R->constants = ketju_default_natural_constants;
    R->options->gbs_relative_tolerance = All.KetjuIntegrationTolerance;
    R->options->max_step_count = All.KetjuMaxStepCount;
    ketju_mstar_side *side = new ketju_mstar_side{comm, nullptr};
    ketju_live_systems.insert(side);
    R->internal_state = reinterpret_cast<struct ketju_system_internal_state *>(side);
}

void kj_mstar_free_system(struct ketju_system *R)
{
    ketju_mstar_side *side = ketju_side(R);
    ketju_live_systems.erase(side); delete side->sys; delete side;
    free(R->physical_state->mass); free(R->physical_state->pos); free(R->physical_state->vel); free(R->physical_state->spin);
    free(R->physical_state); free(R->perf); free(R->options); free(R->constants);
    memset(R, 0, sizeof(*R));
}

/* the MSTAR systems hold Kokkos memory: gizmo_kokkos_finalize destroys those still alive before Kokkos ends */
void kj_mstar_release_device_state(void)
{
    for(ketju_mstar_side *side : ketju_live_systems) {delete side->sys; side->sys = nullptr;}
}

/* integrates the state of R with MSTAR on this task; returns 0, or the code of the stop it requested, with the state unchanged */
static int ketju_integrate_here(struct ketju_system *R, mstar::System &S, double time_interval)
{
    const int n = R->num_particles, npn = R->num_pn_particles;
    struct ketju_system_physical_state *ps = R->physical_state;
    const struct ketju_integration_options *o = R->options; mstar::Options &q = S.options;
    S.constants.G = R->constants->G; S.constants.c = R->constants->c;
    q.gbs_kmax = o->gbs_kmax;
    q.gbs_relative_tolerance = o->gbs_relative_tolerance;
    q.gbs_absolute_tolerance = o->gbs_absolute_tolerance;
    q.output_time_relative_tolerance = o->output_time_relative_tolerance;
    q.output_time_absolute_tolerance = o->output_time_absolute_tolerance;
    q.PN_flags = o->PN_flags; /* same bits in both interfaces */
    q.steps_between_mst_reconstruction = o->steps_between_mst_reconstruction;
    q.max_tree_distance = o->max_tree_distance;
    q.max_step_count = o->max_step_count;
    q.star_star_softening = o->star_star_softening;
    q.softening_kink_landing = o->softening_kink_landing;
    q.softening_kink_eta = o->softening_kink_eta;
    q.softening_kink_error_ratio = o->softening_kink_error_ratio;
    q.no_star_star_gravity = o->no_star_star_gravity;
    q.enable_bh_mergers = o->enable_bh_mergers;
    q.bh_merger_distance_in_Rs = o->bh_merger_distance_in_Rs;
    q.enable_bh_merger_kicks = o->enable_bh_merger_kicks;
    q.enable_external_tide = o->enable_external_tide;
    for(int k = 0; k < 6; k++) {q.external_tidal_tensor[k] = o->external_tidal_tensor[k];}
    q.host_engine = (n < KETJU_DEVICE_MIN_BODIES);
    q.tree_sweep = true; /* same result to the last bit, O(N) */
    q.team_rows_max_n = KETJU_TEAM_ROWS_MAX_N_HOST; q.team_rows_max_n_device = KETJU_TEAM_ROWS_MAX_N_DEVICE;
    q.enable_sdar = false; /* no slow-down of tight pairs: it changes their orbital phase */

    S.time = ps->time; double mtot = 0, size = 0;
    for(int i = 0; i < n; i++)
    {
        S.mass[i] = ps->mass[i]; mtot += ps->mass[i];
        for(int k = 0; k < 3; k++) {S.pos[3*i+k] = ps->pos[i][k]; S.vel[3*i+k] = ps->vel[i][k]; if(i < npn) {S.spin[3*i+k] = ps->spin[i][k];}
            size += fabs(ps->pos[i][k]) + fabs(ps->vel[i][k]);}
    }
    const char *why = NULL;
    if(!(mtot > 0) || !std::isfinite(mtot + size)) {why = "no mass, or a mass, position or velocity that is not finite";} /* MSTAR finds no root of its tree then */
    else if(R->collision_radius) {why = "collisions are not supported";}
    else if(o->mst_algorithm != KETJU_MST_PRIM) {why = "the only mst_algorithm of this MSTAR is KETJU_MST_PRIM";}
    else try {if(!S.run(time_interval)) {why = "more steps than KetjuMaxStepCount";}}
    catch(const std::exception &e) {fprintf(stderr, "KETJU: MSTAR: %s\n", e.what()); why = "MSTAR reported an error";}
    if(!why && S.num_particles != n) {why = "black holes merged, which is not handled";}
    if(why) {fprintf(stderr, "KETJU: integration of %d bodies failed on task %d: %s\n", n, ThisTask, why); fflush(stderr); endrun(7812); return 7812;}

    ps->time = S.time;
    for(int i = 0; i < n; i++)
    {
        ps->mass[i] = S.mass[i];
        for(int k = 0; k < 3; k++) {ps->pos[i][k] = S.pos[3*i+k]; ps->vel[i][k] = S.vel[3*i+k]; if(i < npn) {ps->spin[i][k] = S.spin[3*i+k];}}
    }
    R->perf->successful_steps += (int)S.perf.successful_steps; /* the counters add up over the calls */
    R->perf->failed_steps += (int)S.perf.failed_steps;
    R->perf->kink_landings += (int)S.perf.kink_landings;
    R->perf->total_work += S.perf.total_work;
    R->perf->time_mst += S.perf.t_mst;
    R->perf->time_total += S.perf.t_total;
    R->perf->relative_energy_error = S.perf.relative_energy_error;
    return 0;
}

int kj_mstar_run_integrator(struct ketju_system *R, double time_interval)
{
    ketju_mstar_side *side = ketju_side(R);
    const int n = R->num_particles, npn = R->num_pn_particles;
    int rank, failed = 0; MPI_Comm_rank(side->comm, &rank);
    if(rank == 0)
    {
        if(!side->sys) {side->sys = new mstar::System(npn, n - npn);} else {side->sys->reset(npn, n - npn);}
        failed = ketju_integrate_here(R, *side->sys, time_interval);
    }
    MPI_Bcast(&failed, 1, MPI_INT, 0, side->comm);
    struct ketju_system_physical_state *ps = R->physical_state;
    MPI_Bcast(&ps->time, 1, MPI_DOUBLE, 0, side->comm);
    MPI_Bcast(ps->mass, n, MPI_DOUBLE, 0, side->comm);
    MPI_Bcast(ps->pos, 3 * n, MPI_DOUBLE, 0, side->comm);
    MPI_Bcast(ps->vel, 3 * n, MPI_DOUBLE, 0, side->comm);
    MPI_Bcast(ps->spin, 3 * npn, MPI_DOUBLE, 0, side->comm);
    MPI_Bcast(R->perf, sizeof(*R->perf), MPI_BYTE, 0, side->comm);
    return failed;
}

#endif
