#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"
#include "difffilter_loop_api.h"   /* temporary_data_dyndiff, dynamicdiff_gpu_toplevel */



/*! \file dynamic_diffusion.c
 *  \brief calculate the dynamic smagorinsky coefficient for each gas particle
 *
 *  Following Piomelli et al 1994 we calculate the correlation between velocities
 *  at higher and lower resolutions in order to constrain the value of the Smag.
 *  coefficient, hence calculating it dynamically based on the local fluid 
 *  properties at the time.
 *
 *  For the velocity smoothing, the Monaghan 2011 SPH turbulence paper
 *  was used, specifically equation 2.17 in that paper.
 */
/*
 * This file was rewritten by Doug Rennehan (douglas.rennehan@gmail.com) for GIZMO, and was
 * copied with modifications from gradients.c, which was written by Phil Hopkins 
 * (phopkins@caltech.edu) for GIZMO.
 */

#ifdef TURB_DIFF_DYNAMIC

/* Legacy CPU-tree scaffolding (struct kernel_DynamicDiff, DynamicDiffdata_in,
 * DynamicDiffdata_out, DynamicDiffdata_out_iter, particle2in/out2particle
 * forward decls + bodies, and the DynamicDiff_evaluate / _primary / _secondary
 * functions at the bottom of this file) was retired. dynamic_diff_calc() now
 * dispatches one runner-template pass per external iteration via
 * dynamicdiff_gpu_toplevel() (DynDiffSpec). The temporary_data_dyndiff +
 * Quantities_for_Smooth_Gradients struct definitions moved to
 * turb/difffilter_loop_api.h (shared with the GPU TU). */

static struct temporary_data_dyndiff *DynamicDiffDataPasser;

/**
 *  Iterates over particles and calculates the large filtered quantities. Will do this
 *  (All.TurbDynamicDiffIterations + 2) times. Starts off by setting the filtered quantities
 *  to their current bar values times (1 / All.TurbDynamicDiffSmoothing), following Monghan 2011
 *  as later the factor of epsilon (All.TurbDynamicDiffSmoothing) will be multiplied through.
 *
 *  Finally in the subsequent iterations, the dynamic Piomelli 1994 value of Cs is calculated
 *  using the filtered values. ITERATING MORE THAN ONCE HAS NOT BEEN TESTED.
 *      - D. Rennehan
 */
void dynamic_diff_calc(void) {
    PRINT_STATUS("Start dynamic diffusion calculations...");
    cpu_charge(CPU_MISC, measure_time());
    int dynamic_iteration;
    double timeall = 0, timewait3 = 0, tstart, tend, t0, t1;
    int dddp_on_shared = 0;

    /* allocate buffers to arrange communication (SharedSpace device-preferred when device-resident) */
    DynamicDiffDataPasser = dynamicdiff_alloc_passer(N_gas, &dddp_on_shared);
    cpu_charge(CPU_DYNDIFFMISC, measure_time());
    t0 = my_second(); double child0_span = CPU_ChildCharged;
    PRINT_STATUS(" ..begin initializing smoothed quantities.");

    /* Because of smoothing operation, we don't zero these out, they get set to their current value */
    dynamicdiff_init_passer_gpu_or_omp(DynamicDiffDataPasser, dddp_on_shared);
    PRINT_STATUS(" ..entering iteration loop for the first time. # of iterations = %d", (All.TurbDynamicDiffIterations + 2));

    /* prepare to do the requisite number of sweeps over the particle distribution */
    for (dynamic_iteration = 0; dynamic_iteration < (All.TurbDynamicDiffIterations + 1); dynamic_iteration++) {
        PRINT_STATUS(" ..first loop over active particles (iter = %d)", dynamic_iteration);

        /* Runner-template path (DynDiffSpec): one scaled-symmetric gas-gas
           pass for this external iteration. */
        dynamicdiff_gpu_toplevel(dynamic_iteration, DynamicDiffDataPasser, dddp_on_shared);
        PRINT_STATUS(" ..finished communication, beginning secondary calculations (iter = %d)", dynamic_iteration);

        /* Coefficient / Leonard-tensor / Smagorinsky solve (GPU when device-resident, else OpenMP CPU) */
        dynamicdiff_postloop_solve_gpu_or_omp(dynamic_iteration, DynamicDiffDataPasser, dddp_on_shared);

        tstart = my_second();
        PRINT_STATUS(" ..waiting for tasks... (iter = %d)", dynamic_iteration);
        /* Must wait for ALL tasks for finish each iteration in order to converge */
        MPI_Barrier(MPI_COMM_WORLD);

        tend = my_second();
        timewait3 += timediff(tstart, tend);
    } // closes dynamic_iteration

    dynamicdiff_free_passer(DynamicDiffDataPasser, dddp_on_shared);
    DynamicDiffDataPasser = NULL;

    /* collect some timing information */
    t1 = my_second(); cpu_chain_sync(t1);
    timeall = cpu_minus_children(timediff(t0, t1), child0_span);
    cpu_charge(CPU_DYNDIFFCOMPUTE, timeall);
    PRINT_STATUS(" ..dynamic diffusion calculations done.");
}

#endif /* ends TURB_DIFF_DYNAMIC */
