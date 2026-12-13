#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "../declarations/allvars.h"
#include "../core/proto.h"


/*! \file longrange.c
 *  \brief Driver routines for computation of long-range gravitational PM force
 */

/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * significantly by Phil Hopkins (phopkins@caltech.edu) for GIZMO, and rewritten for new libraries.
 * Mike Grudic has also made major revisions to code the Hermitian calculations and binary timestepping.
 */

#ifdef PMGRID

#include <fftw3-mpi.h>
#include "myfftw3.h"


#if defined(_OPENMP) && defined(GIZMO_FFTW_THREADS)
/*! Run FFTW's parallel loops on this rank's OpenMP team: threads FFTW spawns itself inherit the
 *  creator's CPU affinity (one core under OMP_PROC_BIND=close / OMP_PLACES=cores). */
static void long_range_fftw_parallel_loop(void *(*work)(char *), char *jobdata, size_t elsize, int njobs, void *data)
{
  (void) data;
#pragma omp parallel for schedule(static)
  for(int i = 0; i < njobs; i++) {work(jobdata + elsize * (size_t) i);}
}
#endif

/*! Driver routine to call initializiation of periodic or/and non-periodic FFT routines. */
void long_range_init(void)
{
#if defined(_OPENMP) && defined(GIZMO_FFTW_THREADS)
  fftw_init_threads();   /* must precede fftw_mpi_init */
  fftw_threads_set_callback(long_range_fftw_parallel_loop, NULL);
#endif
  fftw_mpi_init();
#if defined(_OPENMP) && defined(GIZMO_FFTW_THREADS)
  fftw_plan_with_nthreads(omp_get_max_threads());
#endif
#ifdef BOX_PERIODIC
  pm_init_periodic();
#ifdef PM_PLACEHIGHRESREGION
  pm_init_nonperiodic();
#endif
#else
  pm_init_nonperiodic();
#endif
}


/*! Memory the long-range gravity will want from the arena, asked of whichever mesh routines this
 *  run actually uses, and separated into what is held for the whole run and what a single force
 *  needs. The branches match long_range_init above exactly, so a run that sets up two meshes is
 *  sized for both. */
void long_range_estimated_arena_bytes(long long npart_per_rank, size_t *held_always, size_t *held_per_force)
{
  size_t always = 0, per_force = 0, a = 0, f = 0;
#ifdef BOX_PERIODIC
  pm_periodic_estimated_arena_bytes(npart_per_rank, &a, &f);
  always += a; per_force += f;
#ifdef PM_PLACEHIGHRESREGION
  pm_nonperiodic_estimated_arena_bytes(npart_per_rank, &a, &f);
  always += a; per_force += f;
#endif
#else
  pm_nonperiodic_estimated_arena_bytes(npart_per_rank, &a, &f);
  always += a; per_force += f;
#endif
  *held_always = always; *held_per_force = per_force;
}


void long_range_init_regionsize(void)
{
#ifdef BOX_PERIODIC
#ifdef PM_PLACEHIGHRESREGION
  if(RestartFlag != 1)
    pm_init_regionsize();
  pm_setup_nonperiodic_kernel();
#endif
#else
  if(RestartFlag != 1)
    pm_init_regionsize();
  pm_setup_nonperiodic_kernel();
#endif
}


/*! This function computes the long-range PM force for all particles.
 */
void long_range_force(void)
{
    int i;
#ifndef BOX_PERIODIC
    double fac;
#endif

    if(!gpu_pm_reset_fields())
      {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) NumPart))
#endif
        for(i = 0; i < NumPart; i++)
          {
            P[i].GravPM = {};
#ifdef EVALPOTENTIAL
            P[i].PM_Potential = 0;
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
            {int k1,k2; for(k1=0;k1<3;k1++) {for(k2=0;k2<3;k2++) {P[i].tidal_tensorpsPM[k1][k2]=0;}}}
#endif
          }
      }

#ifdef SELFGRAVITY_OFF
  return;
#endif


#ifdef BOX_PERIODIC
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE   /* choose what kind of tidal field calculation you want (for this step use Fourier method; the direct-difference method is buggy still) */
  pmforce_periodic_with_tidal(); /* fused periodic force + all 6 Fourier tidal components from a single CIC + forward FFT */
  //pmtidaltensor_periodic_diff(); /* finite-difference */
#else
  pmforce_periodic(0, NULL);
#endif
#ifdef PM_PLACEHIGHRESREGION
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE   /* choose what kind of tidal field calculation you want (fourier method is disfavored in current code) */
  i = pmforce_nonperiodic_with_tidal(1); /* fused high-res force + finite-difference tidal tensor reusing cell list & potential */
#else
  i = pmforce_nonperiodic(1);
#endif
  if(i == 1)			/* this is returned if a particle lied outside allowed range */
    {
      pm_init_regionsize();
      pm_setup_nonperiodic_kernel();
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
      i = pmforce_nonperiodic_with_tidal(1);	/* try again */
#else
      i = pmforce_nonperiodic(1);	/* try again */
#endif
    }
  if(i == 1)
    endrun(68686);
#endif
#else
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  i = pmforce_nonperiodic_with_tidal(0);
#else
  i = pmforce_nonperiodic(0);
#endif

  if(i == 1)			/* this is returned if a particle lied outside allowed range */
    {
        pm_init_regionsize();
        pm_setup_nonperiodic_kernel();
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
        i = pmforce_nonperiodic_with_tidal(0);    /* try again */
#else
        i = pmforce_nonperiodic(0);    /* try again */
#endif
    }
  if(i == 1)
    endrun(68687);
#ifdef PM_PLACEHIGHRESREGION
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  i = pmforce_nonperiodic_with_tidal(1);
#else
  i = pmforce_nonperiodic(1);
#endif
  if(i == 1)			/* this is returned if a particle lied outside allowed range */
    {
      pm_init_regionsize();
      pm_setup_nonperiodic_kernel();

        /* try again */

        if(!gpu_pm_reset_fields())
          {
            for(i = 0; i < NumPart; i++) {
                P[i].GravPM = {};
#ifdef EVALPOTENTIAL
                P[i].PM_Potential = 0;
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
                {int k1,k2; for(k1=0;k1<3;k1++) {for(k2=0;k2<3;k2++) {P[i].tidal_tensorpsPM[k1][k2]=0;}}}
#endif
            }
          }
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
        i = pmforce_nonperiodic_with_tidal(0);
        i += pmforce_nonperiodic_with_tidal(1);
#else
        i = pmforce_nonperiodic(0);
        i += pmforce_nonperiodic(1);
#endif
    }
  if(i != 0)
    endrun(68688);
#endif
#endif


#ifndef BOX_PERIODIC
  if(All.ComovingIntegrationOn)
    {
      fac = 0.5 * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits * All.OmegaMatter;
      if(fac != 0.0 && !gpu_pm_add_background_accel(fac))
        {for(i = 0; i < NumPart; i++) {P[i].GravPM += fac * P[i].Pos;}}
    }

  if(All.ComovingIntegrationOn == 0) /* special factor as in gravtree for cases where we want to run a non-cosmological simulation but with dark energy terms */
    {
      fac = All.OmegaLambda * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits;
      if(fac != 0.0 && !gpu_pm_add_background_accel(fac))
        {for(i = 0; i < NumPart; i++) {P[i].GravPM += fac * P[i].Pos;}}
    }
#endif

}


#endif
