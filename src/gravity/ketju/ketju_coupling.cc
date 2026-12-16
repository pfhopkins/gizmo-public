/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* KETJU: what lies between the particles and the MSTAR interface */
#include <mpi.h>
#include <stdio.h>
#include <algorithm>
#include <cmath>
#include <tuple>
#include <unordered_map>
#include <vector>
#include "../../declarations/allvars.h"
#include "../../core/proto.h"
#include "../gravity_box_distance.h"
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

/* ---- the regions: which stars are integrated together ----
   A centre is a star (Type 4) of at least KetjuMinStarMass whose step starts now. Centres are joined in pairs by their orbits, after the
   subsystems of BIFROST (Rantala et al. 2023, MNRAS 522, 5180), and a region is a connected group of two or more of them. */

#define KETJU_CAPTURE_REACH 16.0 /* in region radii: pairs farther apart are never joined */

struct ketju_center
{
    MyIDType ID, Child, Generation;
    int Task, Index;             /* where the particle is */
    double Mass, Pos[3], Vel[3]; /* as in P */
};

static std::vector<std::vector<struct ketju_center>> KetjuRegions; /* of the steps that start now; the same on all tasks */

/* by identity, not by task: the regions do not depend on where the stars are. Positions decide between equal identities */
static bool ketju_center_before(const struct ketju_center &a, const struct ketju_center &b)
{
    return std::tie(a.ID, a.Child, a.Generation, a.Pos[0], a.Pos[1], a.Pos[2]) < std::tie(b.ID, b.Child, b.Generation, b.Pos[0], b.Pos[1], b.Pos[2]);
}

static std::vector<struct ketju_center> ketju_local_centers(void)
{
    std::vector<struct ketju_center> mine;
    if(All.KetjuMinStarMass <= 0) {return mine;}
    for(int i : ActiveParticleList)
    {
        if(P[i].Type != 4 || P[i].Mass < All.KetjuMinStarMass) {continue;}
        struct ketju_center c = {P[i].ID, P[i].ID_child_number, (MyIDType)P[i].ID_generation, ThisTask, i, P[i].Mass, {}, {}};
        for(int k = 0; k < 3; k++) {c.Pos[k] = P[i].Pos[k]; c.Vel[k] = P[i].Vel[k];}
        mine.push_back(c);
    }
    return mine;
}

/* the centres of all tasks, in the order of their identities */
static std::vector<struct ketju_center> ketju_gather_centers(const std::vector<struct ketju_center> &mine)
{
    int n = (int)mine.size(), ntot = 0; std::vector<int> count(NTask), offset(NTask);
    MPI_Allgather(&n, 1, MPI_INT, count.data(), 1, MPI_INT, MPI_COMM_WORLD);
    for(int t = 0; t < NTask; t++) {offset[t] = ntot; ntot += count[t];}
    std::vector<struct ketju_center> all(ntot);
    MPI_Datatype type; MPI_Type_contiguous((int)sizeof(struct ketju_center), MPI_BYTE, &type); MPI_Type_commit(&type); /* counts in bytes would overflow first */
    MPI_Allgatherv(mine.data(), n, type, all.data(), count.data(), offset.data(), type, MPI_COMM_WORLD);
    MPI_Type_free(&type);
    std::sort(all.begin(), all.end(), ketju_center_before);
    return all;
}

/* cells of at least the given comoving size; in a periodic box they tile the box */
struct ketju_grid
{
    double width[3]; long long n[3]; /* n: cells across the box, 0 without periodic boundaries */
    explicit ketju_grid(double size)
    {
        for(int k = 0; k < 3; k++) {width[k] = size; n[k] = 0;}
#ifdef BOX_PERIODIC
        const double box[3] = {boxSize_X, boxSize_Y, boxSize_Z};
        for(int k = 0; k < 3; k++) {n[k] = (long long)DMAX(floor(box[k] / size), 1); width[k] = box[k] / n[k];}
#endif
    }
    /* key of the cell that holds x, moved by some cells. Distant cells may share a key: their pairs are tested and refused */
    unsigned long long key(const double x[3], int dx, int dy, int dz) const
    {
        const int move[3] = {dx, dy, dz}; unsigned long long key = 0;
        for(int k = 0; k < 3; k++)
        {
            long long c = (long long)floor(x[k] / width[k]) + move[k];
            if(n[k] > 0) {c %= n[k]; if(c < 0) {c += n[k];}}
            key = (key << 21) | (c & 0x1fffff);
        }
        return key;
    }
};

/* Whether two centres belong together, from their physical separation and velocity and the orbit of the two alone: closer than the region
   radius, or bound with a smaller semi-major axis, or on an orbit (bound or not) with its pericentre inside it, before or after the passage
   (no sign of r.v, as in BIFROST). The last holds within the reach, and for r / v below the value it has at the reach on a parabolic orbit:
   a pair with slow or distant partners is left to the tree. */
static bool ketju_pair_is_joined(const struct ketju_center &a, const struct ketju_center &b)
{
    const double radius = All.KetjuRegionRadius, reach = KETJU_CAPTURE_REACH * radius;
    double dr[3], dv[3], r2 = 0, v2 = 0, rv = 0;
    for(int k = 0; k < 3; k++) {dr[k] = a.Pos[k] - b.Pos[k];}
    gravity_box_nearest_image(dr[0], dr[1], dr[2], -1);
    for(int k = 0; k < 3; k++)
    {
        dr[k] *= All.cf_atime; dv[k] = (a.Vel[k] - b.Vel[k]) / All.cf_atime;
        if(All.ComovingIntegrationOn) {dv[k] += All.cf_hubble_a * dr[k];}
        r2 += dr[k] * dr[k]; v2 += dv[k] * dv[k]; rv += dr[k] * dv[k];
    }
    if(r2 < radius * radius) {return true;}
    if(r2 >= reach * reach) {return false;}
    const double GM = All.G * (a.Mass + b.Mass), energy = 0.5 * v2 - GM / sqrt(r2);
    if(GM < -2 * energy * radius) {return true;} /* bound, semi-major axis below the radius */
    const double L2 = DMAX(r2 * v2 - rv * rv, 0), ecc = sqrt(DMAX(1 + 2 * energy * L2 / (GM * GM), 0));
    if(L2 >= GM * (1 + ecc) * radius) {return false;} /* pericentre outside */
    return 2 * GM * r2 < reach * reach * reach * v2;
}

/* for each centre the first one of its group */
static std::vector<int> ketju_join_centers(const std::vector<struct ketju_center> &centers)
{
    std::vector<int> first(centers.size());
    auto root = [&](int i) {while(first[i] != i) {i = first[i] = first[first[i]];} return i;};
    const struct ketju_grid grid(KETJU_CAPTURE_REACH * All.KetjuRegionRadius / All.cf_atime);
    std::unordered_map<unsigned long long, std::vector<int>> cells;
    for(int i = 0; i < (int)centers.size(); i++) /* against the earlier ones in the cell and its neighbours */
    {
        first[i] = i;
        for(int dx = -1; dx <= 1; dx++) {for(int dy = -1; dy <= 1; dy++) {for(int dz = -1; dz <= 1; dz++)
        {
            auto cell = cells.find(grid.key(centers[i].Pos, dx, dy, dz));
            if(cell == cells.end()) {continue;}
            for(int j : cell->second)
            {
                const int p = root(i), q = root(j);
                if(p != q && ketju_pair_is_joined(centers[i], centers[j])) {first[std::max(p, q)] = std::min(p, q);}
            }
        }}}
        cells[grid.key(centers[i].Pos, 0, 0, 0)].push_back(i);
    }
    for(int i = 0; i < (int)first.size(); i++) {first[i] = root(i);}
    return first;
}

#ifdef TEST_KETJU_REGION_LOG
/* test: the centres a search was given and the regions it found */
static void ketju_print_regions(const std::vector<struct ketju_center> &centers)
{
    if(ThisTask != 0) {return;}
    printf("KETJU_SEARCH %lld %.17g %d %d\n", (long long)All.Ti_Current, All.Time, (int)centers.size(), (int)KetjuRegions.size());
    for(const auto &c : centers)
    {
        printf("KETJU_CENTER %llu %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", (unsigned long long)c.ID, c.Task, c.Mass,
               c.Pos[0], c.Pos[1], c.Pos[2], c.Vel[0], c.Vel[1], c.Vel[2]);
    }
    for(size_t r = 0; r < KetjuRegions.size(); r++) {for(const auto &c : KetjuRegions[r]) {printf("KETJU_MEMBER %d %llu\n", (int)r, (unsigned long long)c.ID);}}
    fflush(stdout);
}
#endif

/* Finds the regions of the steps that start now; called on all tasks after find_timesteps has set the steps. It does the controlled-stop
   collective of find_timesteps, which also tells whether any task has a centre: without one the search costs no communication, else two
   collectives. */
void ketju_find_regions(void)
{
    KetjuRegions.clear();
    std::vector<struct ketju_center> centers = ketju_local_centers();
    const int any = gizmo_collect_controlled_stop_and_max(centers.empty() ? 0 : 1);
    if(!any || gizmo_controlled_stop_code() != 0) {return;}
    centers = ketju_gather_centers(centers);
    const std::vector<int> first = ketju_join_centers(centers);
    std::vector<int> size(centers.size(), 0), region(centers.size());
    for(int f : first) {size[f]++;}
    for(size_t i = 0; i < centers.size(); i++)
    {
        const int f = first[i];
        if(size[f] < 2) {continue;} /* alone: stays with the tree */
        if(f == (int)i) {region[f] = (int)KetjuRegions.size(); KetjuRegions.emplace_back();}
        KetjuRegions[region[f]].push_back(centers[i]);
    }
#ifdef TEST_KETJU_REGION_LOG
    ketju_print_regions(centers);
#endif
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
