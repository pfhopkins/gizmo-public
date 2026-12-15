#include <algorithm>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <vector>
#include "../../declarations/allvars.h"
#include "../../core/proto.h"
#include "../../mesh/kernel.h"
/*!
* This file was originally part of the GADGET3 code developed by Volker Springel.
* It has been updated significantly by PFH for basic compatibility with GIZMO,
* as well as code cleanups, and accommodating new GIZMO functionality for various
* other operations. See notes in subfind.c and GIZMO User Guide for details.
*/

#ifdef SUBFIND

#include "../fof.h"
#include "../group_search.h"
#include "subfind.h"

static MyOutputFloat *R200, *M200;
struct Subfind_DensityOtherPropsEval_data_out *Subfind_DensityOtherPropsEval_DataResult, *Subfind_DensityOtherPropsEval_DataOut, *Subfind_DensityOtherPropsEval_GlobalPasser;



/*!
 The following functions are designed to flexibly allow adding/removing additional properties computed in groups of varying defintiions/radii/overdensities, etc.
 To add similar computations, follow their template (e.g. the "SUBFIND_ADDIO_..." options). This first subroutine is the core computation of the relevant properties
 in the group. compute them/add them into the "out" structure and the code here and other two scripts below should take care of the rest
*/

/*! do any final opertations on the data after it comes back from  Subfind_DensityOtherProps_evaluate  */
void Subfind_DensityOtherProps_finaloperations(struct Subfind_DensityOtherPropsEval_data_out *in)
{
    if(in->M200 <= 0) return; /* no members found */
#ifdef SUBFIND_ADDIO_VELDISP
    const double mass = in->M200;
    double variance = in->Disp200 / mass;
    for(int k = 0; k < 3; k++)
      {
        const double velocity = in->V200[k] / mass;
        in->V200[k] = velocity;
        variance -= velocity * velocity;
      }
    in->Disp200 = sqrt(std::max(variance, 0.0) / 3.0); /* convert to 1D velocity dispersion */
#endif
#ifdef SUBFIND_ADDIO_BARYONS
    if(in->gas_mass>0) {in->temp/=in->gas_mass;}
#endif
}

static void subfind_density_other_props_loop_modern(void);

static constexpr bool subfind_so_import_cells =
#ifdef SUBFIND_ADDIO_BARYONS
  true;
#else
  false;
#endif

struct subfind_so_sum
{
  double M200 = 0;
#ifdef SUBFIND_ADDIO_VELDISP
  double V200[3] = {}, M2_vel = 0;
  unsigned char has_vel = 0;
#endif
#ifdef SUBFIND_ADDIO_BARYONS
  double gas_mass = 0, star_mass = 0, temp = 0, xlum = 0;
#endif
};

static void subfind_so_accumulate_properties(int gr, const particle_data &pj, const gas_cell_data *cell,
                                              double prev_m, subfind_so_sum &sum)
{
#ifdef SUBFIND_ADDIO_VELDISP
  if(pj.Mass > 0 && sum.M200 > 0)
    {
      Vec3<double> dr;
      for(int k = 0; k < 3; k++) dr[k] = pj.Pos[k] - Group[gr].Pos[k];
      nearest_xyz(dr, -1);
      if(!sum.has_vel)
        {
          for(int k = 0; k < 3; k++)
            sum.V200[k] = pj.Vel[k] / All.cf_atime + All.cf_hubble_a * All.cf_atime * dr[k];
          sum.has_vel = 1;
        }
      else
        {
          const double w = (double)pj.Mass;
          const double inv_m = 1.0 / sum.M200;
          const double var_weight = (prev_m > 0) ? (w * prev_m * inv_m) : 0.0;
          for(int k = 0; k < 3; k++)
            {
              const double dv = pj.Vel[k] / All.cf_atime + All.cf_hubble_a * All.cf_atime * dr[k];
              const double delta = dv - sum.V200[k];
              sum.M2_vel += var_weight * delta * delta;
              sum.V200[k] += (w * inv_m) * delta;
            }
        }
    }
#else
  (void)prev_m;
#endif
#ifdef SUBFIND_ADDIO_BARYONS
  if(pj.Type == 0)
    {
      if(cell == NULL)
        {
          printf("SUBFIND modern SO missing gas cell payload for group=%d task=%d\n", gr, ThisTask);
          fflush(stdout);
          endrun(13012);
          return;
        }
      double temp_keV = 6.14e-16 * (cell->InternalEnergy / UNIT_SPECEGY_IN_CGS);
      sum.gas_mass += pj.Mass;
      sum.temp += pj.Mass * temp_keV;
      sum.xlum += 1.52e-20 * (pj.Mass * UNIT_MASS_IN_CGS) * (cell->Density * All.cf_a3inv * UNIT_DENSITY_IN_CGS) * sqrt(temp_keV);
    }
  else if(pj.Type == 4)
    sum.star_mass += pj.Mass;
#endif
}

static void subfind_so_compute_modern(std::vector<int> &groups, const MyOutputFloat *radii,
                                      group_search_cached_pool_t &cache, bool properties)
{
  const int nsources = groups.size();
  if(nsources == 0) return;
  std::vector<double> query_radii(nsources), centers(3 * (size_t)nsources);
  for(int a = 0; a < nsources; a++)
    {
      int gr = groups[a];
      query_radii[a] = radii[gr];
      for(int k = 0; k < 3; k++) centers[3 * (size_t)a + k] = Group[gr].Pos[k];
    }

  neighbor_list_t nl;
  auto &pool = cache.pool;
  group_search_build_cross_type_nl(pool.particles, groups.data(), nsources, query_radii.data(), 63,
                                   &nl, &cache.index, -1, NULL, centers.data());
#ifdef _OPENMP
  const int chunk = gizmo_omp_particle_chunk(nsources);
#pragma omp parallel for schedule(dynamic, chunk) if(gizmo_host_threads_take(HOST_THREAD_NEIGHBOUR_WORK, nl.total_pairs))
#endif
  for(int a = 0; a < nsources; a++)
    {
      int gr = groups[a];
      subfind_so_sum sum;
      for(int64_t n = nl.offsets[a]; n < nl.offsets[a + 1]; n++)
        {
          int j = nl.neighbors[n];
          const auto &pj = pool.particles[j];
          const double prev_m = sum.M200;
          sum.M200 += pj.Mass;
          if(properties)
            {
              const gas_cell_data *cell = nullptr;
#ifdef SUBFIND_ADDIO_BARYONS
              if(pj.Type == 0)
                {
                  const int cell_index = j < NumPart ? (j < N_gas ? j : -1) : N_gas + (j - NumPart);
                  if(cell_index >= 0 && (size_t)cell_index < pool.cells.size()) cell = &pool.cells[cell_index];
                }
#endif
              subfind_so_accumulate_properties(gr, pj, cell, prev_m, sum);
            }
        }
      M200[gr] = sum.M200;
      if(properties)
        {
          auto &out = Subfind_DensityOtherPropsEval_GlobalPasser[gr];
          out.M200 = sum.M200;
#ifdef SUBFIND_ADDIO_VELDISP
          if(sum.M200 > 0)
            {
              for(int k = 0; k < 3; k++) out.V200[k] = sum.V200[k];
              out.Disp200 = sqrt(std::max(sum.M2_vel / sum.M200, 0.0) / 3.0);
            }
#endif
#ifdef SUBFIND_ADDIO_BARYONS
          out.gas_mass = sum.gas_mass;
          out.star_mass = sum.star_mass;
          out.temp = (sum.gas_mass > 0) ? (sum.temp / sum.gas_mass) : 0;
          out.xlum = sum.xlum;
#endif
        }
    }
  free_neighbor_list(&nl);
}

static void subfind_density_other_props_loop_modern(void)
{
  long long ntot;
  int i, j, npleft, rep, iter;
  MyFloat *Left, *Right;
  char *Todo;
  double t0, t1, t2, t3, overdensity, Deltas[SUBFIND_ADDIO_NUMOVERDEN], z;

  Left = (MyFloat *) mymalloc("Left", sizeof(MyFloat) * Ngroups);
  Right = (MyFloat *) mymalloc("Right", sizeof(MyFloat) * Ngroups);
  R200 = (MyOutputFloat *) mymalloc("R200", sizeof(MyOutputFloat) * Ngroups);
  M200 = (MyOutputFloat *) mymalloc("M200", sizeof(MyOutputFloat) * Ngroups);
  Subfind_DensityOtherPropsEval_GlobalPasser =
    (struct Subfind_DensityOtherPropsEval_data_out *) mymalloc("Subfind_DensityOtherPropsEval_GlobalPasser",
                                                               Ngroups * sizeof(struct Subfind_DensityOtherPropsEval_data_out));
  Todo = (char *)mymalloc("Todo", sizeof(char) * Ngroups);

  if(All.ComovingIntegrationOn) {z = 1 / All.Time - 1;} else {z = 0;}
  double rhoback = 3 * All.OmegaMatter * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits / (8 * M_PI * All.G), zplusone=1.+z;
  double omegaz = All.OmegaMatter * pow(zplusone,3) / (All.OmegaRadiation * pow(zplusone,4) + All.OmegaMatter * pow(zplusone,3) + (1 - All.OmegaMatter - All.OmegaLambda - All.OmegaRadiation) * pow(zplusone,2) + All.OmegaLambda);
  double x = omegaz - 1, DeltaTopHat = (18 * M_PI * M_PI + 82 * x - 39 * x * x) / omegaz;

  double Delta_ToEvalList[10];
  Delta_ToEvalList[0] = 200;
  Delta_ToEvalList[1] = DeltaTopHat;
  Delta_ToEvalList[2] = 200/omegaz;
  Delta_ToEvalList[3] = 500/omegaz;
  Delta_ToEvalList[4] = 1000/omegaz;
  Delta_ToEvalList[5] = 2500/omegaz;
  Delta_ToEvalList[6] = 500;
  Delta_ToEvalList[7] = 1000;
  Delta_ToEvalList[8] = 2500;
  Delta_ToEvalList[9] = 5000;
  for(j = 0; j < SUBFIND_ADDIO_NUMOVERDEN; j++) Deltas[j] = Delta_ToEvalList[j];

  /* Import ghosts lazily to the largest actually-evaluated SO trial radius per
   * group, starting at the initial 1.5*rguess trial so groups whose overdensity
   * stays below threshold never import beyond evaluated radii. */
  group_search_cached_pool_t cache;
  std::vector<MyFloat> upper;
  std::vector<int> groups, group_slot, active, active_props;
  std::vector<double> centers, horizons;
  try
    {
      upper.assign(Ngroups, 0);
      group_slot.assign(Ngroups, -1);
      for(i = 0; i < Ngroups; i++)
        if(Group[i].Nsubs > 0)
          {
            double rguess = pow(All.G * Group[i].Mass / (100 * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits), 1.0 / 3);
            upper[i] = 3 * rguess;
            group_slot[i] = (int)groups.size();
            horizons.push_back(0.5 * (double)upper[i]);
            groups.push_back(i);
            for(int k = 0; k < 3; k++) centers.push_back(Group[i].Pos[k]);
          }
      active.reserve(groups.size());
      active_props.reserve(groups.size());
    }
  catch(const std::bad_alloc &)
    {
      centers.clear();
      horizons.clear();
      gizmo_request_controlled_stop(990520, "SUBFIND: SO setup allocation failed", __FILE__, __LINE__, __FUNCTION__);
    }
  gizmo_exit_bad_stop_if_requested("subfind:so_setup");
  group_search_import_particles_around_points(63, centers, horizons, cache.pool, subfind_so_import_cells);

  auto ensure_so_horizon = [&](const std::vector<int> &batch, bool use_output_radius) {
    int need_local = 0;
    for(int gr : batch)
      {
        const double req = use_output_radius ? (double)(MyOutputFloat)R200[gr] : (double)R200[gr];
        const int slot = group_slot[gr];
        if(slot >= 0 && req > horizons[slot])
          {
            horizons[slot] = req;
            need_local = 1;
          }
      }
    int need_global = need_local;
    if(NTask > 1) MPI_Allreduce(&need_local, &need_global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(need_global)
      {
        gpu_spatial_index_free(&cache.index);
        group_search_import_particles_around_points(63, centers, horizons, cache.pool, subfind_so_import_cells);
      }
  };
  for(rep = 0; rep < SUBFIND_ADDIO_NUMOVERDEN; rep++)
    {
      t2 = my_second();
      for(i = 0; i < Ngroups; i++)
        {
          R200[i] = M200[i] = 0;
          memset(&Subfind_DensityOtherPropsEval_GlobalPasser[i], 0, sizeof(struct Subfind_DensityOtherPropsEval_data_out));
          Right[i] = upper[i];
          Left[i] = 0;
          Todo[i] = Group[i].Nsubs > 0;
        }
      iter = 0;

      do
        {
          t0 = my_second();
          active.clear();
          for(i = 0; i < Ngroups; i++)
            if(Todo[i])
              {
                R200[i] = 0.5 * (Left[i] + Right[i]);
                active.push_back(i);
              }

          ensure_so_horizon(active, false);
          subfind_so_compute_modern(active, R200, cache, false);

          for(i = 0, npleft = 0; i < Ngroups; i++)
            {
              if(Todo[i])
                {
                  overdensity = M200[i] / (4.0 * M_PI / 3.0 * R200[i] * R200[i] * R200[i]) / rhoback;
                  if((Right[i] - Left[i]) > 1.0e-4 * Left[i])
                    {
                      npleft++;
                      if(overdensity > Deltas[rep]) {Left[i] = R200[i];} else {Right[i] = R200[i];}
                      if(iter >= MAXITER - 10)
                        {
                          printf("gr=%d task=%d  R200=%g Left=%g Right=%g Menclosed=%g Right-Left=%g\n   pos=(%g|%g|%g)\n",
                                 i, ThisTask, R200[i], Left[i], Right[i], M200[i], Right[i] - Left[i],
                                 Group[i].Pos[0], Group[i].Pos[1], Group[i].Pos[2]);
                          fflush(stdout);
                        }
                    }
                  else
                    {
                      Todo[i] = 0;
                    }
                }
            }

          int counts[2] = {npleft, gizmo_controlled_stop_local_reason() != NULL};
          long long totals[2];
          sumup_large_ints(2, counts, totals);
          if(totals[1])
            {
              gpu_spatial_index_free(&cache.index);
              gizmo_exit_bad_stop_if_requested("subfind:so_mass_search");
            }
          ntot = totals[0];
          t1 = my_second();
          if(ntot > 0)
            {
              iter++;
              if(iter > 0 && ThisTask == 0)
                {
                  printf("SO iteration %d: need to repeat for %d%09d groups. (took %g sec)\n", iter,
                         (int) (ntot / 1000000000), (int) (ntot % 1000000000), timediff(t0, t1));
                  fflush(stdout);
                }
              if(iter > MAXITER)
                {
                  printf("failed to converge in modern SUBFIND SO radius iteration\n");
                  fflush(stdout);
                  endrun(1155);
                  gpu_spatial_index_free(&cache.index);
                  gizmo_exit_bad_stop_if_requested("subfind:so_nonconverged");
                }
            }
        }
      while(ntot > 0);

      MPI_Barrier(MPI_COMM_WORLD);
      t3 = my_second();
      if(ThisTask == 0)
        {
          printf("SO Radius calculation took %g sec\n", timediff(t2, t3));
          fflush(stdout);
        }

      t0 = my_second();
      memset(Subfind_DensityOtherPropsEval_GlobalPasser, 0, Ngroups * sizeof(struct Subfind_DensityOtherPropsEval_data_out));
      active_props.clear();
      for(int gr : groups)
        if(R200[gr] > 0) active_props.push_back(gr);
      ensure_so_horizon(active_props, true);
      subfind_so_compute_modern(active_props, R200, cache, true);
      if(gizmo_poll_controlled_stop())
        {
          gpu_spatial_index_free(&cache.index);
          gizmo_exit_bad_stop_if_requested("subfind:so_properties");
        }

      MPI_Barrier(MPI_COMM_WORLD);
      t1 = my_second();
      if(ThisTask == 0)
        {
          printf("secondary subfind loop for additional information took %g sec\n", timediff(t0, t1));
          fflush(stdout);
        }

      t0 = my_second();
      for(i = 0; i < Ngroups; i++)
        {
          if(Group[i].Nsubs > 0)
            {
              M200[i] = Subfind_DensityOtherPropsEval_GlobalPasser[i].M200;
              overdensity = M200[i] / (4.0 * M_PI / 3.0 * R200[i] * R200[i] * R200[i]) / rhoback;

              if((overdensity - Deltas[rep]) > 0.1 * Deltas[rep] || M200[i] < 5 * Group[i].Mass / Group[i].Len)
                {
                  R200[i] = M200[i] = 0;
                  memset(&Subfind_DensityOtherPropsEval_GlobalPasser[i], 0, sizeof(struct Subfind_DensityOtherPropsEval_data_out));
                }
            }
          else
            {
              R200[i] = M200[i] = 0;
              memset(&Subfind_DensityOtherPropsEval_GlobalPasser[i], 0, sizeof(struct Subfind_DensityOtherPropsEval_data_out));
            }

          Subfind_DensityOtherPropsEval_GlobalPasser[i].R200 = R200[i];
          memcpy(&Group[i].SubHaloProps_vsDelta[rep], &Subfind_DensityOtherPropsEval_GlobalPasser[i],
                 sizeof(struct Subfind_DensityOtherPropsEval_data_out));
        }
    }
  t1 = my_second();
  if(ThisTask == 0) {printf("Saving data took %g sec\n", timediff(t0, t1)); fflush(stdout);}

  myfree(Todo);
  myfree(Subfind_DensityOtherPropsEval_GlobalPasser);
  myfree(M200);
  myfree(R200);
  myfree(Right);
  myfree(Left);
}

    
    
    

/*! ok everything below is the 'generic' part of this set of routines */



void Subfind_DensityOtherProps_Loop(void)
{
    subfind_density_other_props_loop_modern();
    return;
}


/*! This function represents the core of the density computation. The
 *  target particle may either be local, or reside in the communication
 *  buffer.
 */

#endif
