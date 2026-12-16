/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* KETJU: what lies between the particles and the MSTAR interface */
#include <mpi.h>
#include <stdio.h>
#include "../../declarations/allvars.h"
#include "../../core/proto.h"
#include "ketju_mstar_kokkos.h"

#ifdef KETJU_REGULARIZATION

/* MSTAR works in pc, Msun and km/s, where the numbers of a stellar system are of order one; spin: mass x length x velocity */
#define KETJU_TIME_UNIT (UNIT_LENGTH_IN_PC / UNIT_VEL_IN_KMS) /* code time unit in pc / (km/s) */

/* the state of R from physical code units to those of MSTAR (to_mstar = 1) or back (0) */
void ketju_state_change_units(struct ketju_system *R, int to_mstar)
{
    double fL = UNIT_LENGTH_IN_PC, fM = UNIT_MASS_IN_SOLAR, fV = UNIT_VEL_IN_KMS, fT = KETJU_TIME_UNIT;
    if(!to_mstar) {fL = 1 / fL; fM = 1 / fM; fV = 1 / fV; fT = 1 / fT;}
    struct ketju_system_physical_state *ps = R->physical_state;
    ps->time *= fT;
    for(int i = 0; i < R->num_particles; i++)
    {
        ps->mass[i] *= fM;
        for(int k = 0; k < 3; k++) {ps->pos[i][k] *= fL; ps->vel[i][k] *= fV; if(i < R->num_pn_particles) {ps->spin[i][k] *= fM * fL * fV;}}
    }
}

void ketju_set_constants(struct ketju_system *R)
{
    R->constants->G = All.G * UNIT_LENGTH_IN_PC * UNIT_VEL_IN_KMS * UNIT_VEL_IN_KMS / UNIT_MASS_IN_SOLAR;
    R->constants->c = C_LIGHT_CGS / 1.e5;
}

#ifdef TEST_KETJU_MSTAR_PAIR
/* time, then mass, position and velocity of both bodies */
static void ketju_pair_state(const struct ketju_system *R, double out[15])
{
    const struct ketju_system_physical_state *ps = R->physical_state;
    out[0] = ps->time;
    for(int i = 0; i < 2; i++) {out[1+7*i] = ps->mass[i]; for(int k = 0; k < 3; k++) {out[2+7*i+k] = ps->pos[i][k]; out[5+7*i+k] = ps->vel[i][k];}}
}

static void ketju_pair_print(const char *what, int task, const double *x, int n)
{
    printf("KETJU_MSTAR_PAIR %s %d", what, task); for(int j = 0; j < n; j++) {printf(" %.17g", x[j]);} printf("\n");
}

/* test: the particles with IDs 1 and 2 integrated as one group from TimeBegin to TimeMax. Task 0 prints what MSTAR gets and returns, in
   its units, and the final state every task holds, in code units */
void ketju_test_mstar_pair(void)
{
    double in[2][7] = {}; struct ketju_system R;
    for(int i = 0; i < NumPart; i++)
    {
        if(P[i].ID != 1 && P[i].ID != 2) {continue;}
        double *b = in[P[i].ID - 1]; b[0] = P[i].Mass;
        for(int k = 0; k < 3; k++) {b[1+k] = P[i].Pos[k]; b[4+k] = P[i].Vel[k];}
    }
    MPI_Reduce(ThisTask == 0 ? MPI_IN_PLACE : in, in, 14, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD); /* the input is on task 0 only */
    kj_mstar_create_system(&R, 0, 2, MPI_COMM_WORLD);
    ketju_set_constants(&R);
    struct ketju_system_physical_state *ps = R.physical_state;
    for(int i = 0; i < 2; i++) {ps->mass[i] = in[i][0]; for(int k = 0; k < 3; k++) {ps->pos[i][k] = in[i][1+k]; ps->vel[i][k] = in[i][4+k];}}
    ketju_state_change_units(&R, 1);
    double set[3] = {R.constants->G, R.constants->c, (All.TimeMax - All.TimeBegin) * KETJU_TIME_UNIT}, to_mstar[15], from_mstar[15], out[15];
    ketju_pair_state(&R, to_mstar);
    if(kj_mstar_run_integrator(&R, set[2]) != 0) {kj_mstar_free_system(&R); return;}
    ketju_pair_state(&R, from_mstar);
    ketju_state_change_units(&R, 0);
    ketju_pair_state(&R, out);
    double *all = new double[15 * (size_t)NTask];
    MPI_Gather(out, 15, MPI_DOUBLE, all, 15, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    if(ThisTask == 0)
    {
        ketju_pair_print("set", 0, set, 3); ketju_pair_print("to", 0, to_mstar, 15); ketju_pair_print("from", 0, from_mstar, 15);
        for(int t = 0; t < NTask; t++) {ketju_pair_print("task", t, all + 15*t, 15);}
        printf("KETJU_MSTAR_PAIR steps %d failed %d\n", R.perf->successful_steps, R.perf->failed_steps); fflush(stdout);
    }
    delete[] all;
    kj_mstar_free_system(&R);
}
#endif

#endif
