#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "../declarations/allvars.h"
#include "../declarations/multifluid_helpers.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"
#include "../solids/grain_physics_loop_api.h"

/*

 This module contains the self-contained sub-routines needed for
 grain-specific physics in proto-planetary/proto-stellar/planetary cases,
 GMC and ISM/CGM/IGM dust dynamics, dust dynamics in cool-star atmospheres,
 winds, and SNe remnants, as well as terrestrial turbulence and
 particulate-laden turbulence. Anywhere where particles coupled to gas
 via coulomb, aerodynamic, or lorentz forces are interesting.

 This file was written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.

 */



#if defined(DO_FLUID_ALTSPECIES_DRAG_CALCULATION)

extern void grain_drag_evaluate(struct particle_data *, struct gas_cell_data *, int *, int);
#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
extern void cbe_dust_gas_drag(void);
#endif

/* function to apply the drag on the grains from surrounding gas properties */
void apply_grain_dragforce(void)
{
    cpu_charge(CPU_MISC, measure_time());
    PRINT_STATUS("Beginning particulate/grain/PIC force evaluation.");

    /* Gather only true active grains — non-grain actives are never processed by the
       drag kernel, so filtering here makes the grain count honest for the tiny-N
       dispatch decision inside grain_drag_evaluate. */
    {
        auto drag_eligible_caller = [](int ii) {
            return IS_PARTICLE_DRAGVALID(P[ii].Type, P[ii].FluidType) && (P[ii].Mass > 0);
        };
        std::vector<int> grain_indices;
        const size_t n_act_all = ActiveParticleList.size();
#ifdef _OPENMP
        if(n_act_all >= 8192) {
            const int nthr = omp_get_max_threads();
            std::vector<size_t> thr_cnt;
            try {
                grain_indices.resize(n_act_all);
                thr_cnt.assign((size_t) nthr, 0);
            } catch(const std::bad_alloc &) {
                gizmo_request_controlled_stop(7718, "apply_grain_dragforce: failed to allocate grain_indices",
                                              __FILE__, __LINE__, __FUNCTION__);
                return;
            }
            int *gi_ptr = grain_indices.data();
            const int *act_ptr = ActiveParticleList.data();
#pragma omp parallel for schedule(static, 1) num_threads(nthr)
            for(int t = 0; t < nthr; t++) {
                const size_t b0 = (n_act_all * (size_t) t) / (size_t) nthr;
                const size_t b1 = (n_act_all * (size_t) (t + 1)) / (size_t) nthr;
                size_t w = 0;
                for(size_t k = b0; k < b1; k++) {
                    const int ii = act_ptr[k];
                    if(drag_eligible_caller(ii)) gi_ptr[b0 + w++] = ii;
                }
                thr_cnt[(size_t) t] = w;
            }
            size_t tot = 0;
            for(int t = 0; t < nthr; t++) {
                const size_t b0 = (n_act_all * (size_t) t) / (size_t) nthr;
                const size_t w = thr_cnt[(size_t) t];
                if(w > 0 && tot != b0) {
                    memmove(gi_ptr + tot, gi_ptr + b0, w * sizeof(int));
                }
                tot += w;
            }
            grain_indices.resize(tot);
        } else
#endif
        {
            try {
                grain_indices.reserve(n_act_all);
            } catch(const std::bad_alloc &) {
                gizmo_request_controlled_stop(7718, "apply_grain_dragforce: failed to reserve grain_indices",
                                              __FILE__, __LINE__, __FUNCTION__);
                return;
            }
            for(int ii : ActiveParticleList) if(drag_eligible_caller(ii)) grain_indices.push_back(ii);
        }
        int num_grain = (int) grain_indices.size();
        if(num_grain > 0) {
            grain_drag_evaluate(P, CellP, grain_indices.data(), num_grain);
        }
    }
#if defined(GRAIN_BACKREACTION)
    /* Reset receiver gas Grain_AccelTimeMin to MAX_REAL_NUMBER before grain_backrx min-applies
     * grain constraints. grain_backrx only reduces the field, never resets it. Without this,
     * gas particles retain zero from IC struct zero-fill, collapsing their timestep to zero.
     * Under HYDRO_MULTIFLUID the source is itself a Type=0 particle (FLUID_DUST_GRAIN or
     * FLUID_ION) and has already had its own drag timestep constraint written by
     * grain_drag_evaluate above; resetting it here would wipe the source constraint and
     * defeat the receiver min-update (GrainBackrxSpec::load_active would see MAX_REAL_NUMBER).
     * Restrict the reset to receiver-fluid gas, i.e. FLUID_DEFAULT under multifluid,
     * all Type=0 under non-multifluid GRAIN_FLUID. */
    {
        const size_t n_act_all = ActiveParticleList.size();
        const int *act_ptr = ActiveParticleList.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n_act_all))
#endif
        for(size_t k = 0; k < n_act_all; k++) {
            const int ii = act_ptr[k];
            if(P[ii].Type != 0) continue;
#ifdef HYDRO_MULTIFLUID
            if(P[ii].FluidType != FLUID_DEFAULT) continue;
#endif
            P[ii].Grain_AccelTimeMin = MAX_REAL_NUMBER;
        }
    }
    grain_backrx_calc(); /* assign the back-reaction force among neighbors [runner port] */
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
    cbe_dust_gas_drag();
#endif
    PRINT_STATUS(" ..particulate/grain/PIC force evaluation done.");
    cpu_charge(CPU_DRAGFORCE, measure_time());
}




/* this is a template for fully-automated parallel (hybrid MPI+OpenMP/Pthreads) neighbor communication
 written in a completely modular fashion. this works as long as what you are trying to do isn't too
 complicated (from a communication point-of-view). You specify a few key variables, and then
 define the variables that need to be passed, and write the actual sub-routine that does the actual
 'work' between neighbors, but all of the parallelization, looping, communication blocks,
 etc, are all handled for you. */

/* The legacy grain_backrx() host-driver function was retired by the runner
   port; the toplevel now lives as grain_backrx_calc() in
   solids/grain_physics_loop.cc and is invoked from apply_grain_dragforce()
   above. The multifluid IS_PARTICLE_DRAGVALID predicate intent has been
   transposed into GrainBackrxSpec::is_active(). */







#ifdef GRAIN_COLLISIONS
/* return_grain_cross_section_per_unit_mass / prob_of_grain_interaction /
   calculate_interact_kick were host-only functions with implicit global-P
   access and GSL RNG. They now live as:
     - solids/grain_helper_functions.h (return_grain_cross_section_per_unit_mass_P,
       prob_of_grain_interaction_tab)
     - sidm/sidm_helper_functions.h (calculate_interact_kick_rng)
   KOKKOS_INLINE_FUNCTION forms that thread particle_data and the
   explicit args and use the counter-based gpu_rng.
   The AGSForce GPU kernel
   passes a SharedSpace mirror. */
#endif






#if defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)

void interpolate_fluxes_opacities_gasgrains(void)
{
    grain_rt_opacity_calc(); /* runner port: GrainRTGasSpec + GrainRTGrainSpec */
}



double return_grain_extinction_efficiency_Q(int i, int k_freq)
{
    double Q = 1; /* default to geometric opacity */
#if defined(GRAIN_RDI_TESTPROBLEM)
    Q *= All.Grain_Q_at_MaxGrainSize; // this needs to be set by-hand, Q for the maximum sized grains. irrelevant for the scale-free problem (degenerate with flux), but important here */
#if !defined(GRAIN_RDI_TESTPROBLEM_ACCEL_DEPENDS_ON_SIZE)
    Q *= P[i].Grain_Size / All.Grain_Size_Max;
#endif
#else
    /* INSERT PHYSICS HERE -- this is where you want to specify the optical properties of grains relative to the frequency bins being evolved. could code up something for -ALL- the bins we do, but that's a lot, so we'll do these as-needed, for runs with different frequencies */
#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)
    double nu_min_ev=All.RHD_bins_nu_min_ev[k_freq], nu_max_ev=All.RHD_bins_nu_max_ev[k_freq]; // get the radiation frequency range in eV
    double x_min = 5.068e4 * P[i].Grain_Size * nu_min_ev, x_max = 5.068e4 * P[i].Grain_Size * nu_max_ev; // this is the 'x' parameter for Q, defined as 2*pi*a_grain/lambda_light
    /* don't have a detailed model here for dielectric properties of grains, so instead use an extremely simple model as follows */
    double x_eff=sqrt(x_min*x_max); if(x_min<=MIN_REAL_NUMBER) {x_eff=0.5*x_max;} // take geometric mean or linear mean if former not well-defined
    return DMIN(x_eff, 1.); // simple model where Q~x for x<<1, Q=1 for x>>1
#else
    if(ThisTask==0) {PRINT_WARNING("Code does not have entered grain absorption efficiency/optical properties for your specific wavelength being evolved. Please enter that information in the routine 'return_grain_extinction_efficiency_Q'. For now will assume geometric absorption (Q=1). \n");}
#endif
#endif
    return Q;
}



#endif //defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)




#endif
