#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../declarations/allvars.h"
#include "../core/proto.h"
#undef KOKKOS_INLINE_FUNCTION
#include "kick_functions.h" /* do_the_kick_impl, do_kick_for_extra_physics_impl, set_predicted_quantities_for_extra_physics_impl */
#include "../system/gpu_particles_arena.h"
#include "../mesh/gpu_neighbor_list.h" /* gpu_sidx_notify_owned_changed */
#include <vector>
#ifdef CBE_INTEGRATOR
#include "../sidm/sidm_gpu_decls.h"
#endif

/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * substantially by Phil Hopkins (phopkins@caltech.edu) for GIZMO 
 * (added energy/entropy switch, terms for explicit mass conservation in mass fluxes, 
 *  and updates to additional fluid variables, options for different hydro solvers,
 *  libraries and architectures for different grid/cell structures, rewritten
 *  to allow boundary conditions other than periodic and open, etc.)
 */

void apply_long_range_kick(integertime tstart, integertime tend, int mode);

void do_first_halfstep_kick(void)
{
    int i; integertime ti_step, tstart=0, tend=0;
    
#ifdef TURB_DRIVING
    do_turb_driving_step_first_half();
#endif
    
#ifdef PMGRID
    if(All.PM_Ti_begstep == All.Ti_Current)	/* need to do long-range kick */
    {
        ti_step = All.PM_Ti_endstep - All.PM_Ti_begstep;
        tstart = All.PM_Ti_begstep;
        tend = tstart + ti_step / 2;
        apply_long_range_kick(tstart, tend, 0);
    }
#endif
    const double t_kick_adapt0 = my_second();
    int kick_ran_gpu = 0;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    if(gpu_kicks_run(NULL, NumPart, 0)) {kick_ran_gpu = 1;}
#else
    if(gpu_kicks_run(ActiveParticleList.data(), (int)ActiveParticleList.size(), 0)) {kick_ran_gpu = 1;}
#endif
    if(!kick_ran_gpu)
    {
#ifdef _OPENMP
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    const int kick_chunk = gizmo_omp_particle_chunk((long long) NumPart);
#else
    const int kick_chunk = gizmo_omp_particle_chunk((long long) ActiveParticleList.size());
#endif
#pragma omp parallel for schedule(dynamic, kick_chunk) private(ti_step, tstart, tend)
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    /* as currently written with some revisions to MFV methods, should only update on active timesteps */
    for(i = 0; i < NumPart; i++)
    {
        if((TimeBinActive[P[i].TimeBin]) || (P[i].Type==0)) /* active OR gas, need to check each timestep to ensure manifest conservation */
#else
    for (int _apl = 0; _apl < (int)ActiveParticleList.size(); _apl++) /* 'full' kick for active particles */
    { int i = ActiveParticleList[_apl];
#endif
        {
            if(P[i].Mass > 0)
            {
                ti_step = P[i].integertime_step();
                tstart = P[i].Ti_begstep;	/* beginning of step */
                tend = P[i].Ti_begstep + ti_step / 2;	/* midpoint of step */
                do_the_kick(i, tstart, tend, P[i].Ti_current, 0);
            }
        }
    } // for(i = 0; i < NumPart; i++) //
    }
    gizmo_particle_storage_note_consumer_time(kick_ran_gpu, timediff(t_kick_adapt0, my_second()));
#if defined(CBE_INTEGRATOR_OWN_MESH)
    {
        int n = (int)ActiveParticleList.size();
        int    *cbe_active = (int *)   mymalloc("cbe_kick_idx", (n>0?n:1)*sizeof(int));
        double *cbe_dt     = (double *)mymalloc("cbe_kick_dt",  (n>0?n:1)*sizeof(double));
        int k = 0;
        for(int _a = 0; _a < n; _a++) {
            int ii = ActiveParticleList[_a];
            if(P[ii].Mass > 0 && CBE_INTEGRATOR_MASSIVE_DOES_TYPE(P[ii].Type)) {
                cbe_active[k] = ii;
                cbe_dt[k] = (double)(P[ii].integertime_step()/2) * unit_integertime_in_physical(ii, P);
                k++;
            }
        }
        cbe_drift_kick_evaluate_gpu(P, cbe_active, k, cbe_dt);
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
        host_walk_shadow_update_indices(cbe_active, k);
#endif
        myfree(cbe_dt); myfree(cbe_active);
    }
#endif
    gpu_particles_arena_invalidate(); /* host Vel/Entropy kicked; arena stale */
}

void do_second_halfstep_kick(void)
{
    int i; integertime ti_step, tstart=0, tend=0;

#if defined(CBE_INTEGRATOR_OWN_MESH)
    /* Palindromic operator split: kick1 is gravity->CBE; kick2 is CBE->gravity,
     * so the full step is G C | C G — symmetric in the gravity/CBE coupling
     * (2nd-order split instead of 1st). Run the CBE kick BEFORE BOTH gravity
     * half-kicks here (the PM long-range kick is moved below the CBE block too);
     * the predicted state is resynced to conserved AFTER all gravity below (the
     * pre-gravity CBE-kick reset would otherwise leave it stale). */
    {
        int n = (int)ActiveParticleList.size();
        int    *cbe_active = (int *)   mymalloc("cbe_kick_idx", (n>0?n:1)*sizeof(int));
        double *cbe_dt     = (double *)mymalloc("cbe_kick_dt",  (n>0?n:1)*sizeof(double));
        int k = 0;
        for(int _a = 0; _a < n; _a++) {
            int ii = ActiveParticleList[_a];
            if(P[ii].Mass > 0 && CBE_INTEGRATOR_MASSIVE_DOES_TYPE(P[ii].Type)) {
                cbe_active[k] = ii;
                cbe_dt[k] = (double)(P[ii].integertime_step()/2) * unit_integertime_in_physical(ii, P);
                k++;
            }
        }
        cbe_drift_kick_evaluate_gpu(P, cbe_active, k, cbe_dt);
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
        host_walk_shadow_update_indices(cbe_active, k);
#endif
        myfree(cbe_dt); myfree(cbe_active);
    }
#endif
#ifdef PMGRID
    if(All.PM_Ti_endstep == All.Ti_Current)	/* second-half PM long-range kick — AFTER the CBE block so all of gravity (PM long-range + short-range) lands on one side of the CBE kick, keeping kick2 = C->G palindromic with kick1 G->C. */
    {
        ti_step = All.PM_Ti_endstep - All.PM_Ti_begstep;
        tstart = All.PM_Ti_begstep + ti_step / 2;
        tend = tstart + ti_step / 2;
        apply_long_range_kick(tstart, tend, 1);
    }
#endif
    const double t_kick2_adapt0 = my_second();
    int kick2_ran_gpu = 0;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    if(gpu_kicks_run(NULL, NumPart, 1)) {kick2_ran_gpu = 1;}
#else
    if(gpu_kicks_run(ActiveParticleList.data(), (int)ActiveParticleList.size(), 1)) {kick2_ran_gpu = 1;}
#endif
    if(!kick2_ran_gpu)
    {
#ifdef _OPENMP
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    const int kick_chunk = gizmo_omp_particle_chunk((long long) NumPart);
#else
    const int kick_chunk = gizmo_omp_particle_chunk((long long) ActiveParticleList.size());
#endif
#pragma omp parallel for schedule(dynamic, kick_chunk) private(ti_step, tstart, tend)
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    for(i = 0; i < NumPart; i++)
    {
        if((TimeBinActive[P[i].TimeBin]) || (P[i].Type==0)) /* active OR gas, need to check each timestep to ensure manifest conservation */
#else
    for (int _apl = 0; _apl < (int)ActiveParticleList.size(); _apl++) /* 'full' kick for active particles */
    { int i = ActiveParticleList[_apl];
#endif
        {
            if(P[i].Mass > 0)
            {
                ti_step = P[i].integertime_step();
                tstart = P[i].Ti_begstep + ti_step / 2;	/* midpoint of step */
                tend = P[i].Ti_begstep + ti_step;	/* end of step */
                do_the_kick(i, tstart, tend, P[i].Ti_current, 1, true);
                set_predicted_quantities_for_extra_physics(i);
            }
        }
    } // for(i = 0; i < NumPart; i++) //
    }
    gizmo_particle_storage_note_consumer_time(kick2_ran_gpu, timediff(t_kick2_adapt0, my_second()));
#if defined(CBE_INTEGRATOR_OWN_MESH)
    /* Resync predicted CBE state to conserved AFTER the gravity half-kick. The
     * CBE kick (above, before gravity) reset pred=conserved in the pre-gravity
     * frame; gravity has since advanced pi.Vel, so without this the predicted
     * frame velocity would be stale at kick completion. Restores pred==conserved
     * at the end of the step. */
    for(int _apl = 0; _apl < (int)ActiveParticleList.size(); _apl++) {
        int i = ActiveParticleList[_apl];
        if(P[i].Mass > 0 && CBE_INTEGRATOR_MASSIVE_DOES_TYPE(P[i].Type)) cbe_sync_pred_to_conserved(i);
    }
#endif
#ifdef TURB_DRIVING
    do_turb_driving_step_second_half();
#endif
#if defined(EOS_TILLOTSON) || defined(EOS_ANEOS)
    eos_limits_count_cell_updates();
#endif
    gpu_particles_arena_invalidate(); /* host Vel/Entropy kicked; arena stale */
}

#ifdef HERMITE_INTEGRATION
/* The Hermite predictor and corrector write positions outside a drift (in parallel loops); the device leaf
 * mirror is told afterwards, on one thread, about every particle they may have moved. */
static void mark_hermite_positions_written(void)
{
    std::vector<int> moved;
    for(int _apl = 0; _apl < (int)ActiveParticleList.size(); _apl++) {
        const int i = ActiveParticleList[_apl];
        if(eligible_for_hermite(i, P) && P[i].Mass > 0) {moved.push_back(i);}
    }
    gizmo_mark_position_dirty_indices(moved.data(), (int)moved.size());
}

// Initial "prediction" step of Hermite integration, performed after the initial force evaluation 
// Note: the below routines only account for gravitational acceleration - only appropriate for stars or collisionless particles
void do_hermite_prediction(void)
{
    int i; integertime ti_step, tstart=0, tend=0;
#ifdef _OPENMP
    const int hermite_chunk = gizmo_omp_particle_chunk((long long) ActiveParticleList.size());
#pragma omp parallel for schedule(dynamic, hermite_chunk) private(ti_step, tstart, tend)
#endif
    for (int _apl = 0; _apl < (int)ActiveParticleList.size(); _apl++) {
        int i = ActiveParticleList[_apl];
	if(eligible_for_hermite(i, P)) { /* check if we're actually eligible */
	    if(P[i].Mass > 0) { /* skip massless particles scheduled for deletion */
		ti_step = P[i].integertime_step();
		tstart = P[i].Ti_begstep;    /* beginning of step */
		tend = P[i].Ti_begstep + ti_step;    /* end of step */
            double dt_grav = get_gravkick_factor(tstart, tend, i, 0);
#ifdef PMGRID
            //Add the long-range kick from the first half-step, if necessary (since we are overwriting the previous kick operations with the Hermite scheme)
            if(All.PM_Ti_begstep == All.Ti_Current)	/* need to do long-range kick */
            {
                double dt_grav_pm = get_gravkick_factor(All.PM_Ti_begstep, All.PM_Ti_begstep + (All.PM_Ti_endstep - All.PM_Ti_begstep)/2, i, 0);
                P[i].OldVel += P[i].GravPM * dt_grav_pm;
            }
#endif
            P[i].Pos = P[i].OldPos + (P[i].OldVel + (P[i].Hermite_OldAcc + P[i].OldJerk * (dt_grav/3)) * (dt_grav/2)) * dt_grav;
            P[i].Vel = P[i].OldVel + (P[i].Hermite_OldAcc + P[i].OldJerk * (dt_grav/2)) * dt_grav;
            host_walk_shadow_update_particle(i);
		}}} // for (int _apl : ActiveParticleList)
    mark_hermite_positions_written();
}

void do_hermite_correction(void) // corrector step
{
    int i; integertime ti_step, tstart=0, tend=0;
    int gas_corrected = 0; /* the corrector writes positions, which the kept gas neighbour index must see */
#ifdef _OPENMP
    const int hermite_chunk = gizmo_omp_particle_chunk((long long) ActiveParticleList.size());
#pragma omp parallel for schedule(dynamic, hermite_chunk) private(ti_step, tstart, tend) reduction(+:gas_corrected)
#endif
    for (int _apl = 0; _apl < (int)ActiveParticleList.size(); _apl++) {
        int i = ActiveParticleList[_apl];
	if(eligible_for_hermite(i, P)){
                if(P[i].Mass > 0) {
                    if(P[i].Type == 0) {gas_corrected++;}
                    ti_step = P[i].integertime_step();
                    tstart = P[i].Ti_begstep;    /* beginning of step */
                    tend = P[i].Ti_begstep + ti_step;    /* end of step */
                    double dt_grav = get_gravkick_factor(tstart, tend, i, 0);
                    P[i].Vel = P[i].OldVel + (P[i].Hermite_OldAcc + P[i].GravAccel) * (dt_grav * 0.5) + (P[i].OldJerk - P[i].GravJerk) * (dt_grav * dt_grav / 12);
                    P[i].Pos = P[i].OldPos + (P[i].Vel + P[i].OldVel) * (dt_grav * 0.5) + (P[i].Hermite_OldAcc - P[i].GravAccel) * (dt_grav * dt_grav / 12);
#ifdef PMGRID
                    //Add the long-range kick from the second half-step, if necessary (since we are overwriting the previous kick operations with the Hermite scheme)
                    if(All.PM_Ti_endstep == All.Ti_Current)	/* need to do long-range kick */
                    {
                        double dt_grav_pm = get_gravkick_factor(All.PM_Ti_begstep + (All.PM_Ti_endstep - All.PM_Ti_begstep)/2, All.PM_Ti_endstep, i, 0);
                        P[i].Vel += P[i].GravPM * dt_grav_pm;
                    }
#endif
                    host_walk_shadow_update_particle(i);
		}}} //     for (int _apl : ActiveParticleList)
    mark_hermite_positions_written();
    if(gas_corrected > 0) {gpu_sidx_notify_owned_changed();}
}
#endif // HERMITE_INTEGRATION


#ifdef PMGRID
void apply_long_range_kick(integertime tstart, integertime tend, int mode)
{
    int i;
    double dt_gravkick = get_gravkick_factor(tstart, tend, -1, 0);
    if(gpu_pm_kick_run(NumPart, dt_gravkick, mode)) {return;}
#ifdef STELLAR_DILATION_LOCAL_FRAME
    std::vector<int> pm_dilated_stars;
#endif
#ifdef _OPENMP
    const int pm_kick_chunk = gizmo_omp_particle_chunk((long long) NumPart);
#pragma omp parallel
    {
#ifdef STELLAR_DILATION_LOCAL_FRAME
        std::vector<int> local_dilated;
#endif
#pragma omp for schedule(dynamic, pm_kick_chunk) nowait
#endif
    for(i = 0; i < NumPart; i++)
    {
        if(P[i].Mass > 0)
        {
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
            if(CBE_INTEGRATOR_RAD_DOES_TYPE(P[i].Type)) continue;
#endif
            Vec3<double> dvel = P[i].GravPM * dt_gravkick; /* do the kick, only collisionless particles */
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
            if(P[i].Type == 0) {
                const double dw_pm[3] = {dvel[0], dvel[1], dvel[2]};
                cbe_boost_gas_cell_moments(CellP[i], dw_pm);
            }
#endif
            P[i].Vel += dvel;
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
            host_walk_shadow_update_particle(i);
#endif
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) && (HYDRO_FIX_MESH_MOTION >= 5)
            /* On the opening PM half-kick (mode == 0), every gas cell's mesh velocity steps to the PM midpoint;
               on the closing PM half-kick (mode == 1), inactive gas cells also step their mesh velocity across
               the PM boundary, whereas active gas cells refresh ParticleVel from the closed P[i].Vel in
               do_the_kick(..., mode=1) immediately below. */
            if((P[i].Type == 0) && ((mode == 0) || !TimeBinActive[P[i].TimeBin])) {CellP[i].ParticleVel += dvel;}
#else
            (void)mode;
#endif
#ifdef STELLAR_DILATION_LOCAL_FRAME
            if(P[i].Type == 4) {
                P[i].vel_of_nearest_special += dvel;
                if(timestep_dilation_factor(i, P) < 1.) {
#ifdef _OPENMP
                    local_dilated.push_back(i);
#else
                    pm_dilated_stars.push_back(i);
#endif
                }
            }
#endif
            P[i].dp += dvel * P[i].Mass;
        }
    }
#ifdef _OPENMP
#ifdef STELLAR_DILATION_LOCAL_FRAME
        if(!local_dilated.empty()) {
#pragma omp critical(pm_dilated_stars_merge)
            pm_dilated_stars.insert(pm_dilated_stars.end(), local_dilated.begin(), local_dilated.end());
        }
#endif
    }
#endif
#ifdef STELLAR_DILATION_LOCAL_FRAME
    if(!pm_dilated_stars.empty()) {
        gravity_note_motion_bound(pm_dilated_stars.data(), (int)pm_dilated_stars.size());
    }
#endif
}
#endif


void do_the_kick(int i, integertime tstart, integertime tend, integertime tcurrent, int mode, bool regular_closing_kick)
{
    struct DriftKickTableView tables = drift_kick_table_view_host();
    struct EosTableView eos_tables = eos_tables_view();
    do_the_kick_impl(i, tstart, tend, tcurrent, mode, P, CellP, TimeBinActive, &tables, &eos_tables, regular_closing_kick);
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) || defined(GENERAL_RELATIVITY) || defined(DM_FUZZY) || BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE || defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
    host_walk_shadow_update_particle(i);
#endif
}

void set_predicted_quantities_for_extra_physics(int i)
{
    struct EosTableView eos_tables = eos_tables_view();
    set_predicted_quantities_for_extra_physics_impl(i, P, CellP, &eos_tables);
}

void do_kick_for_extra_physics(int i, integertime tstart, integertime tend, double dt_entr)
{
    do_kick_for_extra_physics_impl(i, tstart, tend, dt_entr, P, CellP);
}

void apply_special_boundary_conditions(int i, double mass_for_dp, int mode) { apply_special_boundary_conditions_P(i, mass_for_dp, mode, All.Ti_Current, P, CellP); host_walk_shadow_update_particle(i); }
