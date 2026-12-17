#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <algorithm>
#include <atomic>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "../declarations/allvars.h"
#include "../declarations/multifluid_helpers.h"
#include "../core/proto.h"
#include "../core/wakeup_sidecar.h"
#include "../mesh/kernel.h"
#include "../gravity/ags_functions.h"
#include "predict_functions.h"
#if defined(DM_SIDM)
#include "../sidm/sidm_helper_functions.h"
#ifdef GRAIN_COLLISIONS
#include "../solids/grain_helper_functions.h"
#endif
#endif
#ifdef COSMIC_RAY_FLUID
#include "../eos/cosmic_ray_fluid/cosmic_ray_functions.h"
#endif

/*! \file timestep.c
 *  routines for assigning new timesteps
 */
/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * substantially by Phil Hopkins (phopkins@caltech.edu) for GIZMO; these
 * modifications include the addition of various timestep criteria, the WAKEUP
 * additions, and various changes of units and variable naming conventions throughout,
 * as well as timestep conditions for all physics and alternative solver options
 * and different timestep schemes entirely.
 */

static double dt_displacement = 0;

static inline void resolve_step_and_bin(int ii, integertime raw_step,
                                        integertime *ti_out, int *bin_out,
                                        int *hit_step_one, int *hit_timeline_end);

#ifdef SINK_INTERACT_ON_GAS_TIMESTEP
static inline void update_sink_gas_search_schedule(int idx)
{
    if(P[idx].Type != 5) {return;}
    if(All.Ti_Current == 0) {
        P[idx].dt_since_last_gas_search = get_physical_timestep_from_timebin(P[idx].TimeBin, idx, P);
        P[idx].do_gas_search_this_timestep = 1;
    } else {
        P[idx].dt_since_last_gas_search += get_physical_timestep_from_timebin(P[idx].TimeBin, idx, P);
        if(P[idx].dt_since_last_gas_search > 0.49 * get_physical_timestep_from_timebin(P[idx].Sink_TimeBinGasNeighbor, idx, P)) {
            P[idx].do_gas_search_this_timestep = 1;
        } else {P[idx].do_gas_search_this_timestep = 0;}
    }
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    if(P[idx].ProtoStellarStage == 6) {P[idx].do_gas_search_this_timestep = 1;}
#endif
}
#endif


/*! This function advances the system in momentum space, i.e. it does apply the 'kick' operation after the
 *  forces have been computed. Additionally, it assigns new timesteps to particles. At start-up, a
 *  half-timestep is carried out, as well as at the end of the simulation. In between, the half-step kick that
 *  ends the previous timestep and the half-step kick for the new timestep are combined into one operation.
 */
void find_timesteps(void)
{
    cpu_charge(CPU_MISC, measure_time());

    int i, bin, binold, prev, next;
    integertime ti_step, ti_step_old, ti_min, ti_stepmax, ti_max;
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
    int special_particle_active_with_this_index[SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM], j_specialpartical_counter=0;
    double xyz_local[SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM][3], xyz_global[SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM][3], special_particle_mass_local[SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM]={0}, special_particle_mass_global[SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM]={0};
    for(i=0;i<SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM;i++) {special_particle_active_with_this_index[i] = -1; xyz_local[i][0]=xyz_local[i][1]=xyz_local[i][2] = -MAX_REAL_NUMBER;}
#endif

    if(All.HighestActiveTimeBin == All.HighestOccupiedTimeBin || dt_displacement == 0)
        find_dt_displacement_constraint(All.cf_hubble_a * All.cf_atime * All.cf_atime);

#ifdef DIVBCLEANING_DEDNER
    /* need to calculate the global fastest wave speed to manage the damping terms stably */
    if((All.HighestActiveTimeBin == All.HighestOccupiedTimeBin)||(All.FastestWaveSpeed == 0))
    {
        double fastwavespeed = 0.0;
        double fastwavedecay = 0.0;
        double fac_magnetic_pressure = 1. / All.cf_atime;
#ifdef _OPENMP
        const int wave_chunk = gizmo_omp_particle_chunk((long long) NumPart);
#pragma omp parallel for schedule(dynamic, wave_chunk) reduction(max:fastwavespeed,fastwavedecay)
#endif
        for(i=0;i<NumPart;i++)
        {
            if(P[i].Type==0)
            {
                double vsig2 = 0.5  * fabs(CellP[i].MaxSignalVel); // in v_phys units //
                double vA2_for_vsig = 0; // the magnetic term needs a density to divide by; a cell without one contributes only its sound speed, rather than an infinity that this max-reduction would then spread to every rank
                if(CellP[i].Density > 0) {vA2_for_vsig = fac_magnetic_pressure * CellP[i].Bfield().norm_sq() / CellP[i].Density;}
                double vsig1 = sqrt( CellP[i].effective_soundspeed()*CellP[i].effective_soundspeed() + vA2_for_vsig );
                double vsig0 = DMAX(vsig1,vsig2);

                if(vsig0 > fastwavespeed) fastwavespeed = vsig0; // physical unit
                double hsig0 = P[i].Get_Particle_Size() * All.cf_atime; // physical unit
                if(vsig0/hsig0 > fastwavedecay) fastwavedecay = vsig0 / hsig0; // physical unit
            }
        }
        /* if desired, can just do this by domain; otherwise we use an MPI call over all domains to collect */
        double fastwavespeed_max_glob=fastwavespeed;
        MPI_Allreduce(&fastwavespeed, &fastwavespeed_max_glob, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        double fastwavedecay_max_glob=fastwavedecay;
        MPI_Allreduce(&fastwavedecay, &fastwavedecay_max_glob, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        /* now set the variables */
        All.FastestWaveSpeed = fastwavespeed_max_glob;
        All.FastestWaveDecay = fastwavedecay_max_glob;
    }
#endif

#if defined(FORCE_EQUAL_TIMESTEPS) || defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
    ti_max = 0;
    ti_min = TIMEBASE;
#if !defined(FORCE_EQUAL_TIMESTEPS) && defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
    {
        const long n_zoom = (long) ActiveParticleList.size();
        const int *act_zoom = ActiveParticleList.data();
        if(!(n_zoom > 0 && n_zoom <= (long)INT_MAX && gpu_timestep_zoom_minmax((int)n_zoom, &ti_min, &ti_max)))
        {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(min:ti_min) reduction(max:ti_max) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_zoom))
#endif
        for(long kz = 0; kz < n_zoom; kz++)
        {
            const int iz = act_zoom[kz];
            const integertime ts = (is_particle_a_special_zoom_target(iz) == 0) ? P[iz].dt_step : TIMEBASE;
            if(ts < ti_min) {ti_min = ts;}
            if(ts > ti_max) {ti_max = ts;}
        }
        }
    }
#else
    for (int i : ActiveParticleList)
    {
        /* get_timestep freezes any dilation factor and returns the raw timeline step (already converted by 1/f). */
        double aphys;
        ti_step = get_timestep(i, &aphys, 0);
        if(ti_step < ti_min) {ti_min = ti_step;}
        if(ti_step > ti_max) {ti_max = ti_step;}
    }
#endif
    if(ti_min > (dt_displacement / All.Timebase_interval)) {ti_min = (dt_displacement / All.Timebase_interval);}

    ti_step = TIMEBASE;
    while(ti_step > ti_min) {ti_step >>= 1;}
    ti_stepmax = TIMEBASE;
    while(ti_stepmax > ti_max) {ti_stepmax >>= 1;}
    integertime ti_min_glob, ti_max_glob;
    MPI_Allreduce(&ti_step, &ti_min_glob, 1, MPI_TYPE_TIME, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(&ti_stepmax, &ti_max_glob, 1, MPI_TYPE_TIME, MPI_MAX, MPI_COMM_WORLD);
#if !defined(FORCE_EQUAL_TIMESTEPS) && defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
#if defined(USE_TIMESTEP_DILATION_FOR_ZOOMS)
    ti_min_glob <<= 2; // 2^N times min timestep - shift to N bins higher
#else
    ti_min_glob <<= 4; // 2^N times min timestep - shift to N bins higher
#endif
    if(ti_min_glob > ti_max_glob) {ti_min_glob = ti_max_glob;}
#endif
#endif


    /* Fuse domain_record_step_work + get_timestep + bin computation in a single OpenMP pass
     * over ActiveParticleList, then apply the existing incremental timebin relinking so
     * within-bin encounter order stays identical across thread counts. */
    const long n_steps = (long) ActiveParticleList.size();
    const int steps_threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n_steps);
    const int records_threaded = steps_threaded || gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n_steps);
    const bool try_device = gpu_timestep_assignment_takes(n_steps);
    const double dt_turb_drv =
#if defined(TURB_DRIVING) && !defined(TURB_DRIVING_UPDATE_FORCE_ON_TURBUPDATE)
        1.9 * st_return_dt_between_updates();
#else
        0.0;
#endif
    auto compute_raw_step = [&](int idx) -> integertime {
#ifdef FORCE_EQUAL_TIMESTEPS
        (void)idx;
        return ti_min_glob;  /* note that the dilation factor is already applied to ti_min_glob above - re-applying here would double-count it */
#else
        double aphys_loc;
        integertime ts_loc = get_timestep(idx, &aphys_loc, 0);
#if defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
        if(ts_loc < 0) {ts_loc = ti_min_glob;}
        if(is_particle_a_special_zoom_target(idx)) {
            if(ts_loc > ti_min_glob) {ts_loc = ti_min_glob;}
            if(ts_loc > ti_max_glob) {ts_loc = ti_max_glob;}
        }
#endif
        return ts_loc;
#endif
    };

    TimestepChangeEvent *gpu_events = nullptr;
    int gpu_n_events = 0;
    int gpu_flags = 0;
    const bool assigned_inplace = try_device && (n_steps <= (long)INT_MAX) &&
        gpu_timestep_assign_inplace((int) n_steps, dt_displacement, dt_turb_drv,
                                    &gpu_events, &gpu_n_events, &gpu_flags);

    if(assigned_inplace)
    {
        int any_past_timeline_end = (gpu_flags & 2) ? 1 : 0;
        int any_ti_step_one       = (gpu_flags & 1) ? 1 : 0;
        /* Precompute any host-fallback timesteps in parallel so rare large fallback sets
         * never serialize on the host CPU before the linked-list timebin update. */
        std::vector<int> fb_pos;
        std::vector<integertime> fb_raw;
        for(int ev_k = 0; ev_k < gpu_n_events; ev_k++) {
            if(gpu_events[ev_k].host_fallback != 0) {fb_pos.push_back(ev_k);}
        }
        const int n_fb = (int) fb_pos.size();
        if(n_fb > 0) {
            fb_raw.resize((size_t) n_fb);
            const bool fb_threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n_fb);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) if(fb_threaded)
#endif
            for(int k = 0; k < n_fb; k++) {
                const TimestepChangeEvent &ev = gpu_events[fb_pos[k]];
                if(ev.host_fallback == 1) {domain_record_step_work(ev.idx);}
                fb_raw[k] = compute_raw_step(ev.idx);
            }
        }
        int fb_cursor = 0;
        for(int ev_k = 0; ev_k < gpu_n_events; ev_k++)
        {
            const TimestepChangeEvent &ev = gpu_events[ev_k];
            i = ev.idx;
            if(ev.host_fallback == 0)
            {
                binold = ev.binold;
                bin    = ev.bin;
                TimeBinCount[binold]--;
                if(ev.type == 0)
                {
                    TimeBinCountGas[binold]--;
#ifdef GALSF
                    TimeBinSfr[binold] -= ev.sfr;
                    TimeBinSfr[bin]    += ev.sfr;
#endif
                }
                prev = PrevInTimeBin[i];
                next = NextInTimeBin[i];
                if(FirstInTimeBin[binold] == i) {FirstInTimeBin[binold] = next;}
                if(LastInTimeBin[binold] == i) {LastInTimeBin[binold] = prev;}
                if(prev >= 0) {NextInTimeBin[prev] = next;}
                if(next >= 0) {PrevInTimeBin[next] = prev;}
                if(TimeBinCount[bin] > 0)
                {
                    PrevInTimeBin[i] = LastInTimeBin[bin];
                    NextInTimeBin[LastInTimeBin[bin]] = i;
                    NextInTimeBin[i] = -1;
                    LastInTimeBin[bin] = i;
                }
                else
                {
                    FirstInTimeBin[bin] = LastInTimeBin[bin] = i;
                    PrevInTimeBin[i] = NextInTimeBin[i] = -1;
                }
                TimeBinCount[bin]++;
                if(ev.type == 0) {TimeBinCountGas[bin]++;}
            }
            else
            {
                ti_step = fb_raw[fb_cursor++];
                resolve_step_and_bin(i, ti_step, &ti_step, &bin, &any_ti_step_one, &any_past_timeline_end);
                binold = P[i].TimeBin;
                if(bin != binold)
                {
                    TimeBinCount[binold]--;
                    if(P[i].Type == 0)
                    {
                        TimeBinCountGas[binold]--;
#ifdef GALSF
                        TimeBinSfr[binold] -= CellP[i].Sfr;
                        TimeBinSfr[bin]    += CellP[i].Sfr;
#endif
                    }
#ifdef SINK_PARTICLES
                    if(P[i].Type == 5)
                    {
                        TimeBin_Sink_mass[binold] -= P[i].Sink_Mass;
                        TimeBin_Sink_dynamicalmass[binold] -= P[i].Mass;
                        TimeBin_Sink_Mdot[binold] -= P[i].Sink_Mdot;
                        if(P[i].Sink_Mass > 0) {TimeBin_Sink_Medd[binold] -= P[i].Sink_Mdot / P[i].Sink_Mass;}
                        TimeBin_Sink_mass[bin] += P[i].Sink_Mass;
                        TimeBin_Sink_dynamicalmass[bin] += P[i].Mass;
                        TimeBin_Sink_Mdot[bin] += P[i].Sink_Mdot;
                        if(P[i].Sink_Mass > 0) {TimeBin_Sink_Medd[bin] += P[i].Sink_Mdot / P[i].Sink_Mass;}
                    }
#endif
                    prev = PrevInTimeBin[i];
                    next = NextInTimeBin[i];
                    if(FirstInTimeBin[binold] == i) {FirstInTimeBin[binold] = next;}
                    if(LastInTimeBin[binold] == i) {LastInTimeBin[binold] = prev;}
                    if(prev >= 0) {NextInTimeBin[prev] = next;}
                    if(next >= 0) {PrevInTimeBin[next] = prev;}
                    if(TimeBinCount[bin] > 0)
                    {
                        PrevInTimeBin[i] = LastInTimeBin[bin];
                        NextInTimeBin[LastInTimeBin[bin]] = i;
                        NextInTimeBin[i] = -1;
                        LastInTimeBin[bin] = i;
                    }
                    else
                    {
                        FirstInTimeBin[bin] = LastInTimeBin[bin] = i;
                        PrevInTimeBin[i] = NextInTimeBin[i] = -1;
                    }
                    TimeBinCount[bin]++;
                    if(P[i].Type == 0) {TimeBinCountGas[bin]++;}
                    P[i].TimeBin = bin;
                }
                ti_step_old = P[i].dt_step;
                P[i].Ti_begstep += ti_step_old;
                P[i].dt_step = ti_step;
#ifdef SINK_INTERACT_ON_GAS_TIMESTEP
                update_sink_gas_search_schedule(i);
#endif
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
                if(is_particle_a_special_zoom_target(i) && P[i].Mass > 0) {xyz_local[j_specialpartical_counter][0]=P[i].Pos[0]; xyz_local[j_specialpartical_counter][1]=P[i].Pos[1]; xyz_local[j_specialpartical_counter][2]=P[i].Pos[2]; special_particle_active_with_this_index[j_specialpartical_counter]=i; special_particle_mass_local[j_specialpartical_counter]=P[i].Mass; j_specialpartical_counter++;}
#endif
            }
        }
        free(gpu_events);
        if(any_ti_step_one) {(void)get_timestep_bin(1);}
        if(any_past_timeline_end) {
            printf("we are beyond the end of the timeline (task=%d) -- clamping ti_step and requesting controlled stop\n", ThisTask); fflush(stdout);
            endrun(90001005);
        }
    }
    else
    {
    std::vector<TimestepBinEntry> step_bin_arr;
    int any_past_timeline_end = 0;
    int any_ti_step_one = 0;
    bool use_fused_parallel = steps_threaded || try_device;
    if(use_fused_parallel)
    {
        try {
            step_bin_arr.resize((size_t)n_steps);
        } catch(const std::bad_alloc &) {
            /* Fall back rank-locally to the zero-alloc serial assignment path so MPI peers are never stranded. */
            std::vector<TimestepBinEntry>().swap(step_bin_arr);
            use_fused_parallel = false;
        }
    }
    const bool assigned_on_device = use_fused_parallel && try_device &&
        gpu_timestep_assign(step_bin_arr.data(), (int) n_steps, dt_displacement, dt_turb_drv);
    if(use_fused_parallel)
    {
        const int *act = ActiveParticleList.data();
#ifdef _OPENMP
        const int step_chunk = gizmo_omp_particle_chunk((long long) n_steps);
#pragma omp parallel for schedule(dynamic, step_chunk) if(steps_threaded) reduction(|:any_past_timeline_end,any_ti_step_one)
#endif
        for(long k = 0; k < n_steps; k++)
        {
            const int ii = act[k];
            domain_record_step_work(ii);
            TimestepBinEntry &step = step_bin_arr[(size_t) k];
            if(assigned_on_device && step.ti >= 0)
              {
                any_ti_step_one |= (step.flags & 1) != 0;
                any_past_timeline_end |= (step.flags & 2) != 0;
              }
            else
              {
                const integertime ts_k = compute_raw_step(ii);
                resolve_step_and_bin(ii, ts_k, &step.ti, &step.bin, &any_ti_step_one, &any_past_timeline_end);
              }
        }
        if(any_ti_step_one) {
            (void)get_timestep_bin(1);
        }
        if(any_past_timeline_end) {
            printf("we are beyond the end of the timeline (task=%d) -- clamping ti_step and requesting controlled stop\n", ThisTask); fflush(stdout);
            endrun(90001005);
        }
    }
    else if(records_threaded)
    {
        const int *act = ActiveParticleList.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for(long k = 0; k < n_steps; k++) {domain_record_step_work(act[k]);}
    }

    /* Now assign new timesteps (preserving exact incremental timebin chain order). */
    for(long k_act = 0; k_act < n_steps; k_act++)
    {
        i = ActiveParticleList[k_act];
        if(use_fused_parallel) {
            ti_step = step_bin_arr[(size_t)k_act].ti;
            bin = step_bin_arr[(size_t)k_act].bin;
            binold = P[i].TimeBin;
        } else {
            if(!records_threaded) {domain_record_step_work(i);}   /* this step's work, before the timebin below changes */
            ti_step = compute_raw_step(i);
            int hit_one = 0, hit_end = 0;
            resolve_step_and_bin(i, ti_step, &ti_step, &bin, &hit_one, &hit_end);
            binold = P[i].TimeBin;
            if(hit_one) {(void)get_timestep_bin(1);}
            if(hit_end) {
                printf("we are beyond the end of the timeline (task=%d) -- clamping ti_step and requesting controlled stop\n", ThisTask); fflush(stdout);
                endrun(90001005);
            }
        }

        if(bin != binold)
        {
            TimeBinCount[binold]--;
            if(P[i].Type == 0)
            {
                TimeBinCountGas[binold]--;
#ifdef GALSF
                TimeBinSfr[binold] -= CellP[i].Sfr;
                TimeBinSfr[bin] += CellP[i].Sfr;
#endif
            }

#ifdef SINK_PARTICLES
            if(P[i].Type == 5)
            {
                TimeBin_Sink_mass[binold] -= P[i].Sink_Mass;
                TimeBin_Sink_dynamicalmass[binold] -= P[i].Mass;
                TimeBin_Sink_Mdot[binold] -= P[i].Sink_Mdot;
                if(P[i].Sink_Mass > 0) {TimeBin_Sink_Medd[binold] -= P[i].Sink_Mdot / P[i].Sink_Mass;}
                TimeBin_Sink_mass[bin] += P[i].Sink_Mass;
                TimeBin_Sink_dynamicalmass[bin] += P[i].Mass;
                TimeBin_Sink_Mdot[bin] += P[i].Sink_Mdot;
                if(P[i].Sink_Mass > 0) {TimeBin_Sink_Medd[bin] += P[i].Sink_Mdot / P[i].Sink_Mass;}
            }
#endif
            prev = PrevInTimeBin[i];
            next = NextInTimeBin[i];

            if(FirstInTimeBin[binold] == i) {FirstInTimeBin[binold] = next;}
            if(LastInTimeBin[binold] == i) {LastInTimeBin[binold] = prev;}
            if(prev >= 0) {NextInTimeBin[prev] = next;}
            if(next >= 0) {PrevInTimeBin[next] = prev;}

            if(TimeBinCount[bin] > 0)
            {
                PrevInTimeBin[i] = LastInTimeBin[bin];
                NextInTimeBin[LastInTimeBin[bin]] = i;
                NextInTimeBin[i] = -1;
                LastInTimeBin[bin] = i;
            }
            else
            {
                FirstInTimeBin[bin] = LastInTimeBin[bin] = i;
                PrevInTimeBin[i] = NextInTimeBin[i] = -1;
            }
            TimeBinCount[bin]++;
            if(P[i].Type == 0) {TimeBinCountGas[bin]++;}
            P[i].TimeBin = bin;
        }

        ti_step_old = P[i].dt_step;
        P[i].Ti_begstep += ti_step_old;
        P[i].dt_step = ti_step;
#ifdef SINK_INTERACT_ON_GAS_TIMESTEP
        update_sink_gas_search_schedule(i);
#endif
        
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
        if(is_particle_a_special_zoom_target(i) && P[i].Mass > 0) {xyz_local[j_specialpartical_counter][0]=P[i].Pos[0]; xyz_local[j_specialpartical_counter][1]=P[i].Pos[1]; xyz_local[j_specialpartical_counter][2]=P[i].Pos[2]; special_particle_active_with_this_index[j_specialpartical_counter]=i; special_particle_mass_local[j_specialpartical_counter]=P[i].Mass; j_specialpartical_counter++;} // active on this processor, set
#endif
        
    }
    }

#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
    MPI_Allreduce(xyz_local, xyz_global, 3*SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD); // broadcast the new position of the special particle
    double mass_to_sum_local[SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM],  mass_to_sum_global[SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM]={0}; // define mass variables for passing
    int k; for(k=0;k<SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM;k++) {mass_to_sum_local[k] = All.Mass_Accreted_By_SpecialParticle[k];}
    MPI_Allreduce(mass_to_sum_local, mass_to_sum_global, SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD); // broadcast the mass update of the special particle
    for(k=0;k<SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM;k++)
    {
        if(xyz_global[k][0] > -1.e10) { // this indicates that the special particle was active on one task
            All.SpecialParticle_Position_ForRefinement[k] = {xyz_global[k][0], xyz_global[k][1], xyz_global[k][2]}; // variable was updated, update global variable as needed
            if(special_particle_active_with_this_index[k]>=0) {P[special_particle_active_with_this_index[k]].Mass += mass_to_sum_global[k]; host_walk_shadow_update_particle(special_particle_active_with_this_index[k]); special_particle_mass_local[k] += mass_to_sum_global[k];} // the special particle lives here with this id, so we can update it with this mass
            All.Mass_Accreted_By_SpecialParticle[k] = 0; // reset this variable on all processors because we have added it now to the special particle, to conserve mass properly
        }
    }
    MPI_Allreduce(special_particle_mass_local, special_particle_mass_global, SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD); // broadcast the mass of the special particle
    for(k=0;k<SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM;k++) {if(special_particle_mass_global[k] > 0) {All.Mass_of_SpecialParticle[k] = special_particle_mass_global[k];}} // update the mass of the special particle for everyone to use
    // ???
#endif

#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR
    update_tag_anchor_refinement_center(); // override slot 0 with the tag-derived anchor (COM or densest tagged cell); the Type-3 scan above leaves slot 0 unset in this mode since there are no Type-3 special particles
#endif


#ifdef PMGRID
    if(All.PM_Ti_endstep == All.Ti_Current)	/* need to do long-range kick */
    {
        ti_step = TIMEBASE;
        while(ti_step > (dt_displacement / All.Timebase_interval)) {ti_step >>= 1;}
        if(ti_step > (All.PM_Ti_endstep - All.PM_Ti_begstep))	/* PM-timestep wants to increase */
        {
            bin = get_timestep_bin(ti_step);
            binold = get_timestep_bin(All.PM_Ti_endstep - All.PM_Ti_begstep);
            while(TimeBinActive[bin] == 0 && bin > binold) {bin--;}	/* make sure the new step is synchronized */
            ti_step = GET_INTEGERTIME_FROM_TIMEBIN(bin);
        }
        if(All.Ti_Current == TIMEBASE) {ti_step = 0;} /* we here finish the last timestep. */
        All.PM_Ti_begstep = All.PM_Ti_endstep;
        All.PM_Ti_endstep = All.PM_Ti_begstep + ti_step;
    }
#endif

    process_wake_ups();

    /* Controlled-stop collective. Belongs at the end of find_timesteps
     * because every rank reaches this point exactly once per sync-point,
     * after its full active-particle timestep loop has drained. No MPI
     * inside get_timestep() — ranks complete that loop at different
     * cumulative counts so any per-particle collective would deadlock. */
#ifdef KETJU_REGULARIZATION
    ketju_find_regions(); /* does this collective, with a flag of its own in it */
#else
    gizmo_collect_controlled_stop();
#endif

    cpu_charge(CPU_FIND_TIMESTEPS, measure_time());
}



/*! This function normally (for flag==0) returns the maximum allowed timestep of a particle, expressed in
 *  terms of the integer mapping that is used to represent the total simulated timespan. The physical
 *  acceleration is returned in aphys. The latter is used in conjunction with the PSEUDOSYMMETRIC integration
 *  option, which also makes of the second function of get_timestep. When it is called with a finite timestep
 *  for flag, it returns the physical acceleration that would lead to this timestep, assuming timestep
 *  criterion 0.
 */
#ifdef COSMIC_RAY_FLUID
/* Courant step of a cosmic-ray bin moving at speed cr_speed across a cell of (comoving) size L_particle */
double cosmic_ray_courant_dt(double L_particle, double cr_speed) {return 0.4 * (L_particle*All.cf_atime) / cr_speed;}
#endif
#ifdef COSMIC_RAY_FLUID
/* the transport step of CR bin k_CRegy in gas cell p (comoving size L_particle): the Courant step at the larger of the
   free-streaming speed (capped by the signal speed) and the diffusion speed, both capped by the reduced speed of light */
double cosmic_ray_transport_dt(int p, int k_CRegy, double L_particle)
{
    double kappa_cr_eff = fabs(CellP[p].CosmicRayDiffusionCoeff[k_CRegy]);
    kappa_cr_eff *= cosmicrayfluid_rsol_corrfac(k_CRegy); // account for RSOL factor as it actually appears in the flux eqn in code units with this RSOL form
    double cr_m1_speed = CRFLUID_REDUCED_C_CODE(k_CRegy);
    double cr_speed = cr_m1_speed;
    cr_speed = DMAX( DMIN(cr_m1_speed , CellP[p].MaxSignalVel) , DMIN(cr_m1_speed , kappa_cr_eff/(P[p].Get_Particle_Size()*All.cf_atime))); // default to min of free-streaming/diffusion speed
    return cosmic_ray_courant_dt(L_particle, cr_speed);
}
#endif



/*! This function computes an upper limit ('dt_displacement') to the global timestep of the system based on
 *  the rms velocities of particles. For cosmological simulations, the criterion used is that the rms
 *  displacement should be at most a fraction MaxRMSDisplacementFac of the mean particle separation. Note that
 *  the latter is estimated using the assigned particle masses, separately for each particle type. If comoving
 *  integration is not used, the function imposes no constraint on the timestep.
 */
void find_dt_displacement_constraint(double hfac /*!<  should be  a^2*H(a)  */ )
{
    int i, type;
    int count[6];
    long long count_sum[6];
    double v[6], v_sum[6], mim[6], mnm[6], min_mass[6], mean_mass[6];
    double dt, dmean, asmth = 0;

    dt_displacement = All.MaxSizeTimestep;

    if(All.ComovingIntegrationOn)
    {
        for(type = 0; type < 6; type++)
        {
            count[type] = 0;
            v[type] = 0;
            mim[type] = 1.0e30;
            mnm[type] = 0;
        }

        for(i = 0; i < NumPart; i++)
        {
            if(P[i].Mass > 0)
            {
                double v2 = P[i].Vel.norm_sq();
                if(v2 > 0 && isfinite(v2)) {
                    count[P[i].Type]++;
                    if(P[i].Type == 0) {v[P[i].Type] += P[i].Mass * v2;} else {v[P[i].Type] += v2;} /* for gas use a weighted average to deal with extreme cell-mass difference situations */
                    if(mim[P[i].Type] > P[i].Mass) {mim[P[i].Type] = P[i].Mass;}
                    mnm[P[i].Type] += P[i].Mass;
                }
            }
        }

        MPI_Allreduce(v, v_sum, 6, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(mim, min_mass, 6, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        MPI_Allreduce(mnm, mean_mass, 6, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        sumup_large_ints(6, count, count_sum);
        if(mean_mass[0] > 0) {v_sum[0] /= mean_mass[0];} /* for gas use a weighted average to deal with extreme cell-mass difference situations */

#ifdef GALSF
        /* add star and gas particles together to treat them on equal footing, using the original gas particle spacing. */
        double vsum0_0 = v_sum[0], minmass0_0 = min_mass[0], meanmass0_0 = mean_mass[0]; long long countsum0_0=count_sum[0];
        v_sum[0] += v_sum[4]; count_sum[0] += count_sum[4];
        if(count_sum[0] > 0) {
            if(count_sum[4]<=1 || (v_sum[0]+v_sum[4])*count_sum[4] < v_sum[4]*(count_sum[0]+count_sum[4])) {
                v_sum[4] += vsum0_0; count_sum[4] += countsum0_0; mean_mass[4] += meanmass0_0; min_mass[4] = DMAX(DMAX(min_mass[4],minmass0_0),mean_mass[4]/count_sum[4]);}}
        //v_sum[4] = v_sum[0]; count_sum[4] = count_sum[0]; if(count_sum[0] > 0) {min_mass[0] = min_mass[4] = (mean_mass[0] + mean_mass[4]) / count_sum[0];}
#ifdef SINK_PARTICLES
        vsum0_0 = v_sum[0]; minmass0_0 = min_mass[0]; meanmass0_0 = mean_mass[0]; countsum0_0=count_sum[0];
        v_sum[0] += v_sum[5]; count_sum[0] += count_sum[5];
        if(count_sum[0] > 0) {
            if(count_sum[5]<=1 || (v_sum[0]+v_sum[5])*count_sum[5] < v_sum[5]*(count_sum[0]+count_sum[5])) {
                v_sum[5] += vsum0_0; count_sum[5] += countsum0_0; mean_mass[5] += meanmass0_0; min_mass[5] = DMAX(DMAX(min_mass[5],minmass0_0),mean_mass[5]/count_sum[5]);}}
        //v_sum[5] = v_sum[0]; count_sum[5] = count_sum[0]; min_mass[5] = min_mass[0];
#endif
#ifdef SPECIAL_POINT_MOTION
        v_sum[SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES] = v_sum[0];
        count_sum[SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES] = count_sum[0];
        min_mass[SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES] = min_mass[0];
#endif
#endif

        if(ThisTask == 0) {printf("Global displacement time constraint computation: \n");}
        for(type = 0; type < 6; type++)
        {
            if(count_sum[type] > 0 && v_sum[type] > 0)
            {
#ifdef GALSF
                if(type == 0 || type == 4)
#else
                if(type == 0)
#endif
                    dmean = pow(min_mass[type] / (All.OmegaBaryon * 3 * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits / (8 * M_PI * All.G)), 1.0 / 3);
                else
                    dmean = pow(min_mass[type] / ((All.OmegaMatter - All.OmegaBaryon) * 3 * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits / (8 * M_PI * All.G)), 1.0 / 3);

#ifdef SINK_PARTICLES
                if(type == 5) {dmean = pow(min_mass[type] / (All.OmegaBaryon * 3 * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits / (8 * M_PI * All.G)), 1.0 / 3);}
#endif
                dt = All.MaxRMSDisplacementFac * hfac * dmean / sqrt(v_sum[type] / count_sum[type]);

#ifdef PMGRID
                asmth = All.Asmth[0];
#ifdef PM_PLACEHIGHRESREGION
                if(((1 << type) & (PM_PLACEHIGHRESREGION))) {asmth = All.Asmth[1];}
#endif
                if(asmth < dmean) {dt = All.MaxRMSDisplacementFac * hfac * asmth / sqrt(v_sum[type] / count_sum[type]);}
#endif
                if(ThisTask == 0) {printf(" ..type=%d  dmean=%g asmth=%g minmass=%g a=%g  sqrt(<p^2>)=%g  dlogmax=%g\n",type, dmean, asmth, min_mass[type], All.Time, sqrt(v_sum[type] / count_sum[type]), dt);}
                if(dt < dt_displacement && dt > 0) {dt_displacement = dt;}
            }
        }

        if(ThisTask == 0) {printf(" ..global displacement time constraint: %g  (All.MaxSizeTimestep=%g)\n", dt_displacement, All.MaxSizeTimestep);}
    }
}



int get_timestep_bin(integertime ti_step)
{
    int bin = -1;

    if(ti_step == 0)
        return 0;

    if(ti_step == 1)
    {
        printf("time-step of integer size 1 not allowed (task=%d)\n", ThisTask); fflush(stdout);
        endrun(90001006);
        return 0;   /* graceful: bad-stop set; return bin 0 (the loop below yields 0 for ti_step==1); drains at the find_timesteps poll */
    }

    while(ti_step)
    {
        bin++;
        ti_step >>= 1;
    }

    return bin;
}





/* Authoritative rebuild of the wakeup dirty sidecar from P[]. Runs when the
 * index mapping changed (domain decomp / rearrange / init) or on first use. */
void wakeup_sidecar_rebuild(void)
{
    if(WakeupDirty) {
        const int n_part    = NumPart;
        const int n_blk     = wakeup_sidecar_block_count(n_part);
        const int n_blk_cap = wakeup_sidecar_block_count(All.MaxPart);
        unsigned char *const wd = WakeupDirty;
        unsigned int  *const wb = WakeupDirtyBlock;
        int           *const wq = WakeupDirtyBlockQueue;
        if(wq) {wq[0] = 0; wq[1] = 0;}
#ifdef _OPENMP
        const int use_omp = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n_part);
#pragma omp parallel for schedule(static) if(use_omp)
#endif
        for(int b = 0; b < n_blk; b++) {
            const int lo = b << WAKEUP_DIRTY_BLOCK_SHIFT;
            const int hi = ((n_part - lo) > WAKEUP_DIRTY_BLOCK_SIZE) ? (lo + WAKEUP_DIRTY_BLOCK_SIZE) : n_part;
            unsigned int blk_dirty = 0u;
            for(int i = lo; i < hi; i++) {
                const unsigned char d = (P[i].wakeup != 0) ? 1 : 0;
                wd[i] = d;
                if(d) {blk_dirty = 1u;}
            }
            if(wb) {wb[b] = blk_dirty;}
            if(blk_dirty && wq) {
                const int qpos = __atomic_fetch_add(&wq[0], 1, __ATOMIC_RELAXED);
                if(qpos < WakeupDirtyBlockQueueCap) {wq[2 + qpos] = b;}
                else {__atomic_store_n(&wq[1], 1, __ATOMIC_RELAXED);}
            }
        }
        if(wb) {
            for(int b = n_blk; b < n_blk_cap; b++) {wb[b] = 0u;}
        }
    }
    WakeupDirtyValid = 1;
}

/* The particles the last process_wake_ups moved to a shorter step (particles_woken_last). */
static std::vector<int> WokenParticles;

void process_wake_ups(void)
{
    WokenParticles.clear();
#ifdef FORCE_EQUAL_TIMESTEPS
    return; /* no wakeups if all particles are on the same timestep */
#endif
    int i, n, max_time_bin_active, bin, binold, prev, next; long long ntot;
    integertime dt_bin, ti_next_for_bin, ti_next_kick, ti_next_kick_global;

    /* find the next kick time */
    for(n = 0, ti_next_kick = TIMEBASE; n < TIMEBINS; n++)
    {
        if(TimeBinCount[n])
        {
            if(n > 0)
            {
                dt_bin = GET_INTEGERTIME_FROM_TIMEBIN(n);
                ti_next_for_bin = (All.Ti_Current / dt_bin) * dt_bin + dt_bin;	/* next kick time for this timebin */
            }
            else {dt_bin = 0; ti_next_for_bin = All.Ti_Current;}
            if(ti_next_for_bin < ti_next_kick) {ti_next_kick = ti_next_for_bin;}
        }
    }

    MPI_Allreduce(&ti_next_kick, &ti_next_kick_global, 1, MPI_TYPE_TIME, MPI_MIN, MPI_COMM_WORLD);

    PRINT_STATUS("Predicting next timestep: %g", (ti_next_kick_global - All.Ti_Current) * All.Timebase_interval);
    max_time_bin_active = 0;
    /* get the highest bin, that is active next time */
    for(n = 0; n < TIMEBINS; n++)
    {
        dt_bin = (((integertime) 1) << n);
        if((ti_next_kick_global % dt_bin) == 0) {max_time_bin_active = n;}
    }

    /* move the particle into the highest bin, that is active in the next timestep and that is lower than its last timebin */
    bin = 0; for(n = 0; n < TIMEBINS; n++) {if(TimeBinCount[n] > 0) {bin = n; break;}}
    n = 0;

    MPI_Allreduce(&NeedToWakeupParticles_local, &NeedToWakeupParticles, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD); // if one process processes wakeups then they all should, just in case a woke particle gets swapped to another process before we get here

    int wakeup_bin_offset = 0;
    while(((integertime)1 << wakeup_bin_offset) < (integertime)WAKEUP) wakeup_bin_offset++;

    if(NeedToWakeupParticles){
	/* Floor for positive (relative) wakeup: the lowest currently-OCCUPIED
	 * and ACTIVE bin (global across ranks). Without this floor, repeated
	 * a-wakes-b-wakes-c shells of relative wakeup can drive bins below
	 * anything currently being processed (waker_bin - offset cascades down
	 * each generation). The floor caps relative wakeup at the most-aggressive
	 * bin already in flight, preventing the multiplicative cascade while
	 * preserving legitimate hydro-style subcycle wakeups in [floor, max]. */
	int local_lowest_occupied_active_bin = TIMEBINS;
	for(int nb = 0; nb < TIMEBINS; nb++) {   /* own index: n is the woken-particle counter, zeroed above */
	    if(TimeBinActive[nb] && TimeBinCount[nb] > 0) {
	        local_lowest_occupied_active_bin = nb;
	        break;
	    }
	}
	int lowest_occupied_active_bin = TIMEBINS;
	MPI_Allreduce(&local_lowest_occupied_active_bin, &lowest_occupied_active_bin,
	              1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);

	/* Dirty-sidecar scan: 2-level coarse block bitmap (WakeupDirtyBlock, ~9 KB in L1)
	 * + contiguous WakeupDirty byte array. Tiny-N steps with 0 or few dirty blocks
	 * run in O(N_dirty_blocks) without touching clean particles; large-N steps with
	 * many dirty blocks scan dirty blocks in parallel and process candidates in exact
	 * ascending index order. Rebuild from P[] if the index mapping changed since the
	 * last scan (domain decomp / subfind / init). */
	if(WakeupDirty && !WakeupDirtyValid) { wakeup_sidecar_rebuild(); }

	auto process_one_wakeup_candidate = [&](int idx_p) {
#if !defined(AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE)
	    if(P[idx_p].Type != 0) {return;} // only gas particles can be awakened
#endif
	    if(P[idx_p].Mass <= 0) {return;}
	    binold = P[idx_p].TimeBin;
	    if(TimeBinActive[binold]) {return;}

	    int waker_bin = -1;
	    if(P[idx_p].wakeup > 0) {
		/* hydro wakeup: target timestep = dt_waker / WAKEUP */
		waker_bin = wakeup_timebin_from_flag(P[idx_p].wakeup);
		bin = IMAX(0, waker_bin - wakeup_bin_offset);
		/* Floor at the lowest-currently-occupied-and-active bin (see comment
		 * above the i-loop). Prevents the multiplicative wakeup cascade. */
		if(bin < lowest_occupied_active_bin) bin = lowest_occupied_active_bin;
	    } else {
		/* generic wakeup (sinks, merge, etc.): the highest bin active at the next kick, lowered below to one active now */
		bin = max_time_bin_active;
	    }
#ifndef HYDRO_MESHLESS_FINITE_VOLUME
	    /* a hydro-woken cell that closes its old step and opens the new one now (new_step_starts_now below) needs only a bin
	       that is active now, which its target is (at or below its waker's); a truncated step must still end at the next kick */
	    const int hydro_wake_starts_now = (P[idx_p].wakeup > 0) && TimeBinActive[bin] && (P[idx_p].integertime_step() == GET_INTEGERTIME_FROM_TIMEBIN(binold));
#else
	    const int hydro_wake_starts_now = 0;
#endif
	    if(bin > max_time_bin_active && !hydro_wake_starts_now) {bin = max_time_bin_active;} /* must be active at next kick */
	    if(bin >= binold) {bin = binold;} /* don't increase timestep */
	    else {while(bin > 0 && !TimeBinActive[bin]) {bin--;}} /* and active now: the new step starts now, so it must end on its bin's schedule */
#ifdef STOP_WHEN_BELOW_MINTIMESTEP
	    /* Check the final assigned bin against MinSizeTimestep (after clamping). Without this, the wakeup-application
	     * path could silently floor at bin 0 (dt ~ Timebase_interval) bypassing the get_timestep() warning. */
	    if(bin != binold && P[idx_p].wakeup > 0) {
		double dt_assigned_physical = (double)GET_INTEGERTIME_FROM_TIMEBIN(bin) * All.Timebase_interval;
		if(dt_assigned_physical < All.MinSizeTimestep) {
		    printf("\n[WAKEUP-MINTIMESTEP] ABORT: rank=%d i=%d ID=%llu Type=%d  binold=%d -> bin=%d  waker_bin=%d  wakeup_bin_offset=%d  dt_assigned_physical=%g < MinSizeTimestep=%g  Mass=%g\n",
			ThisTask, idx_p, (unsigned long long)P[idx_p].ID, P[idx_p].Type, binold, bin,
			waker_bin, wakeup_bin_offset,
			dt_assigned_physical, All.MinSizeTimestep, P[idx_p].Mass);
		    if(P[idx_p].Type == 0) {
			printf("[WAKEUP-MINTIMESTEP]   Pressure=%g Density=%g InternalEnergy=%g MaxSignalVel=%g\n",
			    CellP[idx_p].Pressure, CellP[idx_p].Density, CellP[idx_p].InternalEnergy, CellP[idx_p].MaxSignalVel);
		    }
		    fflush(stdout);
		    endrun(889);
		}
	    }
#endif

	    if(bin != binold)
	    {
		/* Only the active set is drifted each step, so a particle woken here can still be behind the current
		   time. Its old step ends now, so it is drifted to now first: moving its clock forward without the
		   drift would drop that interval's motion and every predicted quantity. The neighbour indexes are told
		   right after find_timesteps returns (run.cc). */
		if(P[idx_p].Ti_current < All.Ti_Current) {drift_particle(idx_p, All.Ti_Current);}
		integertime tstart = P[idx_p].Ti_begstep + P[idx_p].integertime_step(); /* the step this particle is actually on, which a previous demotion may have truncated below its bin length */
#ifdef TURB_DRIVING
		const integertime ti_previous_step_start = P[idx_p].Ti_begstep;
#endif
		integertime t_2 = P[idx_p].Ti_current;
		if(t_2 > tstart) {tstart = t_2;}
		integertime tend = All.Ti_Current;
#if !defined(HYDRO_MESHLESS_FINITE_VOLUME)
		const integertime old_midpoint = P[idx_p].Ti_begstep + P[idx_p].integertime_step() / 2;
		const int new_step_starts_now = (P[idx_p].integertime_step() == GET_INTEGERTIME_FROM_TIMEBIN(binold)); /* a truncated step (a spawned element's first step, sink_swallow_and_kick.cc) has no midpoint to continue from */
#elif (HYDRO_FIX_MESH_MOTION >= 5)
		const integertime old_midpoint = P[idx_p].Ti_begstep + P[idx_p].integertime_step() / 2;
		const int new_step_starts_now = (P[idx_p].integertime_step() == GET_INTEGERTIME_FROM_TIMEBIN(binold));
#endif

		TimeBinCount[binold]--;
		if(P[idx_p].Type == 0) {TimeBinCountGas[binold]--;}

		prev = PrevInTimeBin[idx_p];
		next = NextInTimeBin[idx_p];

		if(FirstInTimeBin[binold] == idx_p) {FirstInTimeBin[binold] = next;}
		if(LastInTimeBin[binold] == idx_p) {LastInTimeBin[binold] = prev;}
		if(prev >= 0) {NextInTimeBin[prev] = next;}
		if(next >= 0) {PrevInTimeBin[next] = prev;}

		if(TimeBinCount[bin] > 0)
		{
		    PrevInTimeBin[idx_p] = LastInTimeBin[bin];
		    NextInTimeBin[LastInTimeBin[bin]] = idx_p;
		    NextInTimeBin[idx_p] = -1;
		    LastInTimeBin[bin] = idx_p;
		}
		else
		{
		    FirstInTimeBin[bin] = LastInTimeBin[bin] = idx_p;
		    PrevInTimeBin[idx_p] = NextInTimeBin[idx_p] = -1;
		}
		TimeBinCount[bin]++;
		if(P[idx_p].Type == 0) {TimeBinCountGas[bin]++;}
		P[idx_p].TimeBin = bin;
		NumForceUpdate++;
		n++;
		WokenParticles.push_back(idx_p);

#ifndef HYDRO_MESHLESS_FINITE_VOLUME
		/* The old step kicked this particle only to its midpoint, so that is where its velocity and
		   energy stand, whether the wake-up falls before or after it. The new step starts now, and its
		   first half-kick is only run for particles that were already active when this step began, so
		   this one never gets it. Complete the old step here, carrying the particle from its midpoint
		   to now with the acceleration and energy rate that step used (a particle that is not active
		   only has them from its own last solve), and give it the first half-kick of the new step
		   below. Only the interval the old step really applied is undone, not the second half it
		   never reached. (Finite-volume gas runs its first kick by time bin, so it gets the first
		   half-kick but not this completion of the old step. A particle in the cases excluded above
		   gets no kick.) */
		if(new_step_starts_now) {do_the_kick(idx_p, old_midpoint, All.Ti_Current, P[idx_p].Ti_current, 1);}
#elif (HYDRO_FIX_MESH_MOTION >= 5)
		/* Under HYDRO_MESHLESS_FINITE_VOLUME, do_first_halfstep_kick scans TimeBinActive rather than
		   ActiveParticleList, so the woken cell will receive its new step's opening half-kick there;
		   here we only carry Vel and ParticleVel from the old step's midpoint to now so that opening
		   kick starts from the current time rather than piling onto the old step's half-kick. */
		if(new_step_starts_now) {do_the_kick(idx_p, old_midpoint, All.Ti_Current, P[idx_p].Ti_current, 1);}
#endif
		if(tend < tstart) {set_predicted_quantities_for_extra_physics(idx_p);}
		/* The old step ends at the current system time, so the interval the applied kick already covered is
		   not integrated twice, and the new step starts there. A step is still read from integertime_step(),
		   never derived from the bin. */
		P[idx_p].Ti_begstep = All.Ti_Current; P[idx_p].dt_step = GET_INTEGERTIME_FROM_TIMEBIN(bin);
#if defined(USE_TIMESTEP_DILATION_FOR_ZOOMS)
        /* a wakeup starts a new step for this particle, so freeze its dilation factor at the
           position it now holds, as a normal timestep assignment would. Where the old step was
           completed above, that kick covered time under the old step's factor and so had to come
           first; the interval of the new step is converted with the factor frozen here. */
        P[idx_p].TimestepDilationFactor = return_timestep_dilation_factor(idx_p, P);
#endif
#ifdef TURB_DRIVING
		turb_accel_refresh_for_new_step(idx_p, ti_previous_step_start);
#endif
#ifndef HYDRO_MESHLESS_FINITE_VOLUME
		if(new_step_starts_now) {do_the_kick(idx_p, P[idx_p].Ti_begstep, P[idx_p].Ti_begstep + P[idx_p].integertime_step() / 2, P[idx_p].Ti_current, 0);} /* the first half-kick of the new step, as do_first_halfstep_kick gives an active particle */
		if(new_step_starts_now && P[idx_p].wakeup > 0) {
		    P[idx_p].wakeup = 0; /* served: left set, it would be read again at sync points before the cell is next active, which may now come after the next kick, and demote it a second time */
		    if(WakeupDirty) {WakeupDirty[idx_p] = 0;}
		}
#elif (HYDRO_FIX_MESH_MOTION >= 5)
		if(new_step_starts_now && P[idx_p].wakeup > 0) {
		    P[idx_p].wakeup = 0;
		    if(WakeupDirty) {WakeupDirty[idx_p] = 0;}
		}
#endif
	    }
	};

	if(WakeupDirty && WakeupDirtyBlock) {
	    const int n_part = NumPart;
	    const int n_blk  = wakeup_sidecar_block_count(n_part);
	    unsigned char *const wd = WakeupDirty;
	    unsigned int  *const wb = WakeupDirtyBlock;
	    int           *const wq = WakeupDirtyBlockQueue;

	    const int q_cap = WakeupDirtyBlockQueueCap;
	    const int n_blk_cap = wakeup_sidecar_block_count(All.MaxPart);
	    auto requeue_still_dirty_block = [&](int b) {
		if(!wq) {return;}
		const int qpos = wq[0];
		if(qpos < q_cap) {
		    wq[2 + qpos] = b;
		    wq[0] = qpos + 1;
		} else {
		    wq[1] = 1;
		}
	    };

	    auto scan_dirty_block_direct = [&](int b) {
		const int lo = b << WAKEUP_DIRTY_BLOCK_SHIFT;
		const int hi = ((n_part - lo) > WAKEUP_DIRTY_BLOCK_SIZE) ? (lo + WAKEUP_DIRTY_BLOCK_SIZE) : n_part;
		bool still_dirty = false;
		int idx = lo;
		while(hi - idx >= 8) {
		    uint64_t w;
		    memcpy(&w, wd + idx, sizeof(w));
		    if(w == 0) {idx += 8; continue;}
		    for(int sub = 0; sub < 8; sub++) {
			const int p = idx + sub;
			if(!wd[p]) {continue;}
			if(!P[p].wakeup) {wd[p] = 0; continue;}
			process_one_wakeup_candidate(p);
			if(wd[p]) {still_dirty = true;}
		    }
		    idx += 8;
		}
		for(; idx < hi; idx++) {
		    if(!wd[idx]) {continue;}
		    if(!P[idx].wakeup) {wd[idx] = 0; continue;}
		    process_one_wakeup_candidate(idx);
		    if(wd[idx]) {still_dirty = true;}
		}
		if(!still_dirty) {wb[b] = 0u;}
		else {requeue_still_dirty_block(b);}
	    };

	    /* True O(1) idle-rank fast path and O(N_dirty_blocks) active path via the
	     * bounded dirty-block queue populated on atomic 0->1 bitmap transitions.
	     * Queue overflow (or absent queue) falls back cleanly to scanning wb[0..n_blk). */
	    int stack_blocks[64];
	    std::vector<int> heap_blocks;
	    const int *db_ptr = nullptr;
	    int n_db = 0;
	    bool use_full_bitmap_scan = false;

	    if(wq) {
		const int q_raw = wq[0];
		const int q_ovf = wq[1];
		if(!q_ovf && q_raw <= 0) {
		    /* Zero dirty blocks on this rank: O(1) exit, zero particle/bitmap scans. */
		    n_db = 0;
		} else if(!q_ovf) {
		    const int q_n = (q_raw < q_cap) ? q_raw : q_cap;
		    if(q_n <= 64) {
			for(int k = 0; k < q_n; k++) {
			    const int b = wq[2 + k];
			    if(b >= 0 && b < n_blk) {
				if(wb[b]) {stack_blocks[n_db++] = b;}
			    } else if(b >= n_blk && b < n_blk_cap) {
				wb[b] = 0u;
			    }
			}
			std::sort(stack_blocks, stack_blocks + n_db);
			n_db = (int)(std::unique(stack_blocks, stack_blocks + n_db) - stack_blocks);
			db_ptr = stack_blocks;
		    } else {
			try {
			    heap_blocks.reserve((size_t) q_n);
			    for(int k = 0; k < q_n; k++) {
				const int b = wq[2 + k];
				if(b >= 0 && b < n_blk) {
				    if(wb[b]) {heap_blocks.push_back(b);}
				} else if(b >= n_blk && b < n_blk_cap) {
				    wb[b] = 0u;
				}
			    }
			    std::sort(heap_blocks.begin(), heap_blocks.end());
			    heap_blocks.erase(std::unique(heap_blocks.begin(), heap_blocks.end()), heap_blocks.end());
			    db_ptr = heap_blocks.data();
			    n_db = (int) heap_blocks.size();
			} catch(const std::bad_alloc &) {
			    heap_blocks.clear();
			    use_full_bitmap_scan = true;
			}
		    }
		    /* Drain queue before processing; any block that stays dirty is re-enqueued. */
		    wq[0] = 0; wq[1] = 0;
		} else {
		    use_full_bitmap_scan = true;
		    wq[0] = 0; wq[1] = 0;
		}
	    } else {
		use_full_bitmap_scan = true;
	    }

	    if(use_full_bitmap_scan) {
		for(int b = n_blk; b < n_blk_cap; b++) {wb[b] = 0u;}
		try {
		    for(int b = 0; b < n_blk; b++) {if(wb[b]) {heap_blocks.push_back(b);}}
		    db_ptr = heap_blocks.data();
		    n_db = (int) heap_blocks.size();
		} catch(const std::bad_alloc &) {
		    heap_blocks.clear();
		    db_ptr = nullptr;
		    n_db = 0;
		}
	    }

	    bool parallel_done = false;
#ifdef _OPENMP
	    if(db_ptr && n_db >= 64 &&
	       gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n_db * (long long) WAKEUP_DIRTY_BLOCK_SIZE))
	    {
		std::vector<std::vector<int>> t_cands;
		bool alloc_ok = true;
		const int max_thr = (omp_get_max_threads() > 1) ? omp_get_max_threads() : 1;
		try {
		    t_cands.resize((size_t) max_thr);
		} catch(const std::bad_alloc &) {
		    alloc_ok = false;
		}
		if(alloc_ok) {
		    std::atomic<int> oom_flag{0};
		    int nthr_used = 1;
#pragma omp parallel num_threads(max_thr)
		    {
			const int nt  = omp_get_num_threads();
			const int tid = omp_get_thread_num();
			if(tid == 0) {nthr_used = nt;}
			const int b_lo = (int)(((long long) n_db * tid) / nt);
			const int b_hi = (int)(((long long) n_db * (tid + 1)) / nt);
			auto &mine = t_cands[(size_t) tid];
			try {
			    for(int kb = b_lo; kb < b_hi; kb++) {
				if(oom_flag.load(std::memory_order_relaxed)) {break;}
				const int b = db_ptr[kb];
				const int lo = b << WAKEUP_DIRTY_BLOCK_SHIFT;
				const int hi = ((n_part - lo) > WAKEUP_DIRTY_BLOCK_SIZE) ? (lo + WAKEUP_DIRTY_BLOCK_SIZE) : n_part;
				bool any_true = false;
				int idx = lo;
				while(hi - idx >= 8) {
				    uint64_t w;
				    memcpy(&w, wd + idx, sizeof(w));
				    if(w == 0) {idx += 8; continue;}
				    for(int sub = 0; sub < 8; sub++) {
					const int p = idx + sub;
					if(!wd[p]) {continue;}
					if(!P[p].wakeup) {wd[p] = 0; continue;}
					mine.push_back(p);
					any_true = true;
				    }
				    idx += 8;
				}
				for(; idx < hi; idx++) {
				    if(!wd[idx]) {continue;}
				    if(!P[idx].wakeup) {wd[idx] = 0; continue;}
				    mine.push_back(idx);
				    any_true = true;
				}
				if(!any_true) {wb[b] = 0u;}
			    }
			} catch(const std::bad_alloc &) {
			    oom_flag.store(1, std::memory_order_relaxed);
			}
		    }
		    if(!oom_flag.load(std::memory_order_relaxed)) {
			int cur_blk = -1;
			bool cur_blk_dirty = false;
			for(int t = 0; t < nthr_used; t++) {
			    for(int p : t_cands[(size_t) t]) {
				const int blk = p >> WAKEUP_DIRTY_BLOCK_SHIFT;
				if(blk != cur_blk) {
				    if(cur_blk >= 0) {
					if(!cur_blk_dirty) {wb[cur_blk] = 0u;}
					else {requeue_still_dirty_block(cur_blk);}
				    }
				    cur_blk = blk;
				    cur_blk_dirty = false;
				}
				process_one_wakeup_candidate(p);
				if(wd[p]) {cur_blk_dirty = true;}
			    }
			}
			if(cur_blk >= 0) {
			    if(!cur_blk_dirty) {wb[cur_blk] = 0u;}
			    else {requeue_still_dirty_block(cur_blk);}
			}
			parallel_done = true;
		    }
		}
	    }
#endif
	    if(!parallel_done) {
		if(db_ptr && n_db > 0) {
		    for(int kb = 0; kb < n_db; kb++) {
			const int b = db_ptr[kb];
			if(wb[b]) {scan_dirty_block_direct(b);}
		    }
		} else if(use_full_bitmap_scan) {
		    for(int b = 0; b < n_blk; b++) {
			if(wb[b]) {scan_dirty_block_direct(b);}
		    }
		}
	    }
	} else {
	    for(i = 0; i < NumPart; i++)
	    {
		if(WakeupDirty) {
		    if(!WakeupDirty[i]) {continue;}
		    if(!P[i].wakeup) {WakeupDirty[i] = 0; continue;}   /* superset false positive — self-clear */
		} else {
		    if(!P[i].wakeup) {continue;}
		}
		process_one_wakeup_candidate(i);
	    }
	}
    }

    sumup_large_ints(1, &n, &ntot);
    if(ThisTask == 0) {if(ntot > 0) {printf("%d%09d particles activated (in wakeup check).\n", (int) (ntot / 1000000000), (int) (ntot % 1000000000));}}
    NeedToWakeupParticles = 0;
    NeedToWakeupParticles_local = 0;
}

/* The particles the last process_wake_ups moved to a shorter step, and how many.  A wake-up changes how
   fast a particle moves without kicking it through the active list: it re-freezes the particle's dilation
   factor, and under the finite-volume kick, which runs by active bin, a woken particle (always in a bin
   active now) is kicked with the active set although ActiveParticleList was built before it woke.  So the motion
   bounds that hold these particles are raised over them once the first half-kick has run. */
int particles_woken_last(const int **idx)
{
    *idx = WokenParticles.data();
    return (int)WokenParticles.size();
}




#ifdef BOX_SHEARING
void calc_shearing_box_pos_offset(void) /* function that calculates the shear-offset between the shear-periodic boundaries in a shearing box */
{
    /* Shearing_Box_*_Offset are macros (allvars.h:118-119) that already
       expand to (All.Shearing_Box_*_Offset). Use the bare macro names — the
       `All.` prefix was double-resolving via the macro and yielding
       "expected a member name" under nvc++. */
    Shearing_Box_Pos_Offset = Shearing_Box_Vel_Offset * All.Time;
    while(Shearing_Box_Pos_Offset > boxSize_Y) {Shearing_Box_Pos_Offset -= boxSize_Y;}
}
#endif


/* timestep_dilation_factor, unit_integertime_in_physical, get_physical_timestep_from_timebin,
   get_particle_timestep_in_physical: definitions now in timestep_functions.h (single source of truth).
   Include with non-inline linkage to provide externally-visible symbols. */
#undef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION
#define GIZMO_TIMESTEP_ASSIGN_HOST
#include "timestep_functions.h"
#undef GIZMO_TIMESTEP_ASSIGN_HOST

static inline void resolve_step_and_bin(int ii, integertime raw_step,
                                        integertime *ti_out, int *bin_out,
                                        int *hit_step_one, int *hit_timeline_end)
{
    const TimestepBinEntry step = timestep_resolve_bin(raw_step, P[ii].TimeBin, All.Ti_Current, TimeBinActive);
    *ti_out = step.ti;
    *bin_out = step.bin;
    *hit_step_one |= (step.flags & 1) != 0;
    *hit_timeline_end |= (step.flags & 2) != 0;
}

double gas_courant_dt(int p, double size) {return timestep_gas_courant(p, size, P, CellP);}
double diffusion_timestep_prefactor(void) {return timestep_diffusion_prefactor();}

#ifdef RADTRANSFER
double radiation_courant_dt(int p, double size) {return timestep_radiation_courant(p, size, P, CellP);}
double radiation_transport_dt(int p, double dt, double size, double csnd, double diff, double *courant, double *superstep)
{
    return timestep_radiation_transport(p, dt, size, csnd, diff, courant, superstep, P, CellP);
}
#endif

integertime get_timestep(int p, double *aphys, int flag)
{
    const double dt_turb_drv =
#if defined(TURB_DRIVING) && !defined(TURB_DRIVING_UPDATE_FORCE_ON_TURBUPDATE)
        1.9 * st_return_dt_between_updates();
#else
        0.0;
#endif
    return timestep_raw_step(p, aphys, flag, dt_displacement, dt_turb_drv, P, CellP);
}



/* Timestep dilation for zoom-in runs with extreme dynamic range. The dilation factor f = 1/a <= 1
   is the rate at which a particle's clock advances relative to the global integer timeline: the
   assigned integer step is divided by f, and every conversion of an integer step back to physical
   time multiplies by f, so the physical landing time of the step is unchanged while the local
   dynamics are integrated more finely. f is frozen for each particle when its timestep is assigned
   (see get_timestep) and cached in P[].TimestepDilationFactor; read the cached value with
   timestep_dilation_factor(). The two functions below are the live evaluations, needed only where
   no cache exists: at timestep assignment, and for tree nodes. Both are built on the device-callable
   helpers in timestep_functions.h, so they sit below its inclusion. */

/* live dilation factor for particle i. Called at timestep assignment; all other consumers read the
   frozen value via timestep_dilation_factor(). */
double return_timestep_dilation_factor(int i, struct particle_data *pp)
{
    return timestep_live_dilation(i, pp);
}


/*! Live dilation factor at the center of mass of tree node 'no'. Host callers pass the
 *  global node array; see return_node_timestep_dilation_factor_P for the rationale. */
double return_node_timestep_dilation_factor(int no)
{
    return return_node_timestep_dilation_factor_P(no, Nodes);
}

double get_particle_feedback_timestep_in_physical(int i, struct particle_data *pp)
{
#ifdef DILATION_FOR_STELLAR_KINEMATICS_ONLY
    double dt_fb = pp[i].integertime_step() * (All.Timebase_interval / All.cf_hubble_a); /* no dilation */
#ifdef GALSF_LIMIT_FBTIMESTEPS_FROM_BELOW
    return DMAX(dt_fb, All.Dt_Min_Between_FBCalc_Gyr / UNIT_TIME_IN_GYR);
#else
    return dt_fb;
#endif
#elif defined(GALSF_LIMIT_FBTIMESTEPS_FROM_BELOW)
    return DMAX(get_particle_timestep_in_physical(i, pp), All.Dt_Min_Between_FBCalc_Gyr / UNIT_TIME_IN_GYR);
#else
    return get_particle_timestep_in_physical(i, pp);
#endif
}
