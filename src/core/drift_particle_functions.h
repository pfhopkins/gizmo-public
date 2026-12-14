/* drift_particle_functions.h — the canonical body of the per-particle drift.
 *
 * Single source of truth for both the host drift and, once the drift is offloaded,
 * the device kernel. The body addresses particles through the pointers it is given
 * rather than the P[]/CellP[] globals, so it is correct when it is handed a compacted
 * staging buffer: under staging the index space is the buffer's, and any global reach
 * would silently read a different particle.
 *
 * The drift and gravkick time factors come from a caller-supplied table view for the
 * same reason -- the tables live in host memory and the device sees a mirror of them.
 *
 * Unlike core/predict_functions.h, which is a leaf header included by other physics
 * headers, this one sits at the top of the include order and may pull in the homes of
 * everything the drift calls. That is what lets the body be device-callable here
 * instead of only wherever it happens to be instantiated.
 *
 * Include order: after allvars.h and core/proto.h. */
#pragma once

#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif

#include "timestep_functions.h"      /* DriftKickTableView, get_{drift,gravkick}_factor_impl, dilation, the particle motion step bodies */
#include "../gravity/binary_functions.h" /* odeint_super_timestep */
#include "predict_functions.h"       /* Get_Gas_PhiField_DampingTimeInv_P */
#include "../gravity/ags_functions.h"    /* ags_density_isactive_P, ags_return_{min,max}soft_P, dm_fuzzy */
#include "../eos/eos_functions.h"        /* set_eos_pressure_impl */
#ifdef GENERAL_RELATIVITY
#include "../gr/gr_kick_functions.h"     /* gr_drift_impl, gr_predict_impl */
#endif
#ifdef COSMIC_RAY_FLUID
#include "../eos/cosmic_ray_fluid/cosmic_ray_functions.h"
#endif
#ifdef RADTRANSFER
#include "../radiation/rt_functions.h"
#endif
#ifdef EOS_ELASTIC
#include "../solids/elastic_physics_functions.h"
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
#include "../hydro/nonideal_mhd_functions.h"
#endif


KOKKOS_INLINE_FUNCTION
void drift_extra_physics_P(int i, integertime tstart, integertime tend, double dt_entr,
                           struct particle_data *pp, struct gas_cell_data *cell)
{
#ifdef MAGNETIC
    double BphysVolphys_to_BcodeVolCode = 1 / All.cf_atime;
    cell[i].BPred += cell[i].DtB * (dt_entr * BphysVolphys_to_BcodeVolCode); // fluxes are always physical, convert to code units //
#ifdef DIVBCLEANING_DEDNER
    double PhiphysVolphys_to_PhicodeVolCode = 1 / All.cf_a3inv; // for mass-based phi fluxes (otherwise coefficient is 1)
    double dtphi_code = (PhiphysVolphys_to_PhicodeVolCode) * cell[i].DtPhi;
    cell[i].PhiPred += dtphi_code  * dt_entr;
    double t_damp = Get_Gas_PhiField_DampingTimeInv_P(i, pp, cell);
    if((t_damp>0) && (!isnan(t_damp)))
    {
        cell[i].PhiPred *= exp( -dt_entr * t_damp );
    }
#endif
#ifdef MHD_ALTERNATIVE_LEAPFROG_SCHEME
    cell[i].B = cell[i].BPred;
#ifdef DIVBCLEANING_DEDNER
    cell[i].Phi=cell[i].PhiPred;
#endif
#endif
#endif
#ifdef COSMIC_RAY_FLUID
    CosmicRay_Update_DriftKick(i, dt_entr, 1, pp, cell);
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    nonideal_mhd_flux_update_driftkick(i, dt_entr, 1, pp, cell);
#endif
#ifdef RADTRANSFER
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
    if(All.ComovingIntegrationOn) {
        const double a_beg=All.TimeBegin*exp(tstart*All.Timebase_interval);
        const double a_end=All.TimeBegin*exp(tend*All.Timebase_interval);
        cbe_rad_apply_redshift(i,a_beg,a_end,1,pp,cell);
    }
#endif
    rt_update_driftkick(i, dt_entr, 1, pp, cell);
#endif
#ifdef EOS_ELASTIC
    elastic_body_update_driftkick_P(i,dt_entr,1,pp,cell);
#endif
}


KOKKOS_INLINE_FUNCTION
void drift_particle_impl(int i, integertime time1, struct particle_data *pp,
                         struct gas_cell_data *cell, const struct DriftKickTableView *tables,
                         const struct EosTableView *eos_tables, int diag_idx = -1)
{
    int j __attribute__((unused)); double dt_drift; integertime time0 = pp[i].Ti_current;
    if(time1 < time0)
    {
        PRINT_WARNING("no prediction into past allowed: i=%d time0=%lld time1=%lld", (diag_idx >= 0 ? diag_idx : i), (long long)time0, (long long)time1);
        endrun(90001004);
        return;   /* graceful: skip the drift; bad-stop drains at the next phase poll */
    }
    if(time1 == time0) {return;}
    
    dt_drift = get_drift_factor_impl(time0, time1, timestep_dilation_factor(i, pp), tables);
        
    /* A super-timestepped sink: the position step moves its binary's centre of mass, and the
       internal orbit is advanced on top of that.  The orbit's velocity kick is also consumed by
       the velocity prediction further down.  predict_particle_motion (timestep_functions.h) runs the
       same motion steps in the same order, read-only; a change to the order belongs in both. */
    Vec3<double> fewbody_kick_dv = {};
#if (SINGLE_STAR_TIMESTEPPING > 0)
    volatile int super_timestepped_sink = is_super_timestepped_sink(i, pp);
#endif
    {
        particle_motion_in_arrays motion = {pp, cell, i};
        particle_position_step(motion, dt_drift, fewbody_kick_dv);
    }

    /* Predicted compression over this drift, capped by the rule the tree-node drift also
       uses: divv_fac moves the predicted density, h_drift_fac every predicted radius. */
    const double divv_fac    = kernel_radius_drift_log_change(pp[i].Particle_DivVel * dt_drift);
    const double h_drift_fac = kernel_radius_drift_factor(pp[i].Particle_DivVel * dt_drift);

#ifdef GRAIN_FLUID
    if((1 << pp[i].Type) & (GRAIN_PTYPES))
    {
        pp[i].KernelRadius *= h_drift_fac;
        if(pp[i].KernelRadius < All.MinKernelRadius) {pp[i].KernelRadius = All.MinKernelRadius;}
        if(pp[i].KernelRadius > All.MaxKernelRadius) {pp[i].KernelRadius = All.MaxKernelRadius;}
    }
#endif

#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
    if(ags_density_isactive_P(i, pp) && (dt_drift>0)) /* particle is AGS-active */
    {
        double minsoft = ags_return_minsoft_P(i, pp), maxsoft = ags_return_maxsoft_P(i, pp);
        pp[i].AGS_KernelRadius *= h_drift_fac;
        if(pp[i].AGS_KernelRadius < minsoft) {pp[i].AGS_KernelRadius = minsoft;}
        if(pp[i].AGS_KernelRadius > maxsoft) {pp[i].AGS_KernelRadius = maxsoft;}
    } else {pp[i].AGS_KernelRadius = ForceSoftening_KernelRadius_P(i, pp);} /* non-AGS-active particles use fixed softening */
#endif
    
#ifdef DM_FUZZY
    do_dm_fuzzy_drift_kick_P(i, dt_drift, 1, pp);
#endif

#ifdef CBE_INTEGRATOR
    /* CBE-moment predictor SUPPRESSED: the implemented per-basis CBE-moment
     * drift-prediction degraded accuracy (it damped the harmonic breathing test
     * more than leaving it off), so the do_cbe_predict_drift() call is removed
     * pending a corrected revival (separate future work). The general
     * AGS_KernelRadius / gas VelPred prediction is unaffected; do_cbe_predict_drift()
     * remains defined (currently unused) as a placeholder for that revival. */
#endif

    if((pp[i].Type == 0) && (pp[i].Mass > 0))
        {
            double dt_gravkick, dt_gravkick_pm, dt_hydrokick, dt_entr;
            dt_entr = dt_hydrokick = (time1 - time0) * unit_integertime_in_physical(i, pp);
            dt_gravkick = get_gravkick_factor_impl(time0, time1, timestep_dilation_factor(i, pp), tables);
#ifdef GENERAL_RELATIVITY
#ifdef GR_DRIFT_REINVERTS
            gr_drift_impl(i, dt_drift, pp, cell); /* corrects the position drift and the kicked variables for the metric change along the path */
#endif
            gr_predict_impl(i, dt_hydrokick, pp, cell); /* predicts VelPred/InternalEnergyPred from the conserved variables (and zeroes HydroAccel/DtInternalEnergy) */
#endif
            
#ifdef PMGRID
            dt_gravkick_pm = get_gravkick_factor_impl(time0, time1, timestep_dilation_factor(-1, pp), tables);
            cell[i].VelPred += pp[i].GravAccel*dt_gravkick + pp[i].GravPM*dt_gravkick_pm + cell[i].HydroAccel*(dt_hydrokick*All.cf_atime); /* make sure v is in code units */
#else
            cell[i].VelPred += pp[i].GravAccel * dt_gravkick + cell[i].HydroAccel * (dt_hydrokick*All.cf_atime); /* make sure v is in code units */
#endif
#if (SINGLE_STAR_TIMESTEPPING > 0)
	        if(super_timestepped_sink) {cell[i].VelPred += fewbody_kick_dv;}
#endif	    
            
#if defined(TURB_DRIVING)
            cell[i].VelPred += cell[i].TurbAccel * dt_gravkick;
#endif
#ifdef RT_RAD_PRESSURE_OUTPUT
            cell[i].VelPred += cell[i].Rad_Accel * (All.cf_atime * dt_hydrokick);
#endif
            
#ifdef GENERAL_RELATIVITY
            /* GR: Density is the conserved density D = mass/volume. The volume V = mass/Density advances as V exp(DtVolume dt/V), with DtVolume the
               volume rate of the Riemann problems: the same rule as gr_predict_impl and gr_kick_impl, so the density and the predicted primitives
               describe one volume. The density follows the new volume and the drifted mass */
            const double gr_volume_before_drift = pp[i].Mass / cell[i].Density;
            const double gr_log_volume_change = cell[i].DtVolume * dt_hydrokick / gr_volume_before_drift;
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            pp[i].Mass = mfv_drifted_mass(pp[i].Mass, cell[i].DtMass, cell[i].MassTrue, dt_entr); cell[i].Mass = pp[i].Mass;
#endif
            
#ifdef GENERAL_RELATIVITY
            cell[i].Density = pp[i].Mass / (gr_volume_before_drift * exp(gr_log_volume_change));
#else
            double divv_fac_density = divv_fac; /* the predicted density follows the volume's divergence */
#ifdef SOLID_VOLUME_FROM_SOLID_NEIGHBOURS
            if(cell[i].SolidBesideGas) {divv_fac_density = kernel_radius_drift_log_change(cell[i].SolidVelocityDivergence * dt_drift);} /* a solid beside gas: its own material's (kicks.cc) */
#endif
            cell[i].Density *= exp(-divv_fac_density);
#endif
            double etmp = cell[i].InternalEnergyPred + cell[i].DtInternalEnergy * dt_entr;
            double u_floor = 0; /* the lowest energy the material's equation of state is valid at (0: none), at the predicted density */
#ifdef EOS_ANEOS
            u_floor = lowest_valid_internal_energy(eos_tables ? eos_tables->aneos : NULL, cell[i].CompositionType, cell[i].Density);
#endif
#if defined(RADTRANSFER) && defined(RT_EVOLVE_ENERGY) /* block here to deal with tricky cases where radiation energy density is -much- larger than thermal */ 
            int kfreq; double erad_tot=0,tot_e_min=0,enew=0,int_e_min=0,dErad=0,rsol_fac=C_LIGHT_CODE_REDUCED/C_LIGHT_CODE; for(kfreq=0;kfreq<N_RT_FREQ_BINS;kfreq++) {erad_tot+=cell[i].Rad_E_gamma_Pred[kfreq];}
            if(erad_tot > 0)
            {
                int_e_min=DMAX(0.025*cell[i].InternalEnergyPred, u_floor); tot_e_min=0.025*(erad_tot/rsol_fac+cell[i].InternalEnergyPred*pp[i].Mass);
                enew=DMAX(erad_tot/rsol_fac+etmp*pp[i].Mass,tot_e_min); if(enew > erad_tot/rsol_fac+etmp*pp[i].Mass) {etmp=(enew-erad_tot/rsol_fac)/pp[i].Mass;} /* only where the floor binds, as in the kick */ if(etmp<int_e_min) {dErad=rsol_fac*(etmp-int_e_min)*pp[i].Mass; etmp=int_e_min; /* dErad is a total energy, like erad_tot */ EOS_LIMIT_COUNT(eos_tables, cell[i].CompositionType, EOS_LIMIT_RADIATION_FLOOR);}
                if(dErad<-0.975*erad_tot) {dErad=-0.975*erad_tot;} cell[i].InternalEnergyPred = etmp; for(kfreq=0;kfreq<N_RT_FREQ_BINS;kfreq++) {cell[i].Rad_E_gamma_Pred[kfreq] *= 1 + dErad/erad_tot;}
                for(kfreq=0;kfreq<N_RT_FREQ_BINS;kfreq++) { /* the predicted flux and intensities carry the same radiation: scale them with it */
#if defined(RT_EVOLVE_FLUX)
                    cell[i].Rad_Flux_Pred[kfreq] *= 1 + dErad/erad_tot;
#endif
#if defined(RT_EVOLVE_INTENSITIES)
                    {int k_om; for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {cell[i].Rad_Intensity_Pred[kfreq][k_om] *= 1 + dErad/erad_tot;}}
#endif
                }
            } else {
                EOS_LIMIT_COUNT_CATCH(eos_tables, cell[i].CompositionType, cell[i].InternalEnergyPred, etmp, u_floor, EOS_LIMIT_DRIFT_HALVED, EOS_LIMIT_DRIFT_FLOOR);
                cell[i].InternalEnergyPred = internal_energy_positivity_catch(cell[i].InternalEnergyPred, etmp, u_floor);
            }
#else
            EOS_LIMIT_COUNT_CATCH(eos_tables, cell[i].CompositionType, cell[i].InternalEnergyPred, etmp, u_floor, EOS_LIMIT_DRIFT_HALVED, EOS_LIMIT_DRIFT_FLOOR);
            cell[i].InternalEnergyPred = internal_energy_positivity_catch(cell[i].InternalEnergyPred, etmp, u_floor);
#endif
            if(cell[i].InternalEnergyPred<All.MinEgySpec) {cell[i].InternalEnergyPred=All.MinEgySpec; EOS_LIMIT_COUNT(eos_tables, cell[i].CompositionType, EOS_LIMIT_DRIFT_MIN_ENERGY);}
            
#ifdef HYDRO_PRESSURE_SPH
            cell[i].EgyWtDensity *= exp(-divv_fac);
#endif
            
#if (HYDRO_FIX_MESH_MOTION > 0)
#ifdef GENERAL_RELATIVITY
            pp[i].KernelRadius *= exp(kernel_radius_drift_log_change(gr_log_volume_change)/((double)NUMDIMS)); /* GR: the kernel radius follows the same volume change, with the usual cap on its predicted change (the cap acts on the radius only) */
#else
            pp[i].KernelRadius *= h_drift_fac;
#endif
            if(pp[i].KernelRadius < All.MinKernelRadius) {pp[i].KernelRadius = All.MinKernelRadius;}
            if(pp[i].KernelRadius > All.MaxKernelRadius) {pp[i].KernelRadius = All.MaxKernelRadius;}
#ifdef ADAPTIVE_GRAVSOFT_FORALL
            if(1 & ADAPTIVE_GRAVSOFT_FORALL) {pp[i].AGS_KernelRadius = pp[i].KernelRadius;} /* gas is AGS-active, so needs to be set here to match updated KernelRadius */
#endif
#endif
            drift_extra_physics_P(i, time0, time1, dt_entr, pp, cell);

            set_eos_pressure_impl(i, pp, cell, eos_tables);
#ifdef ELASTIC_STATE_DEPENDENT_STRENGTH
            elastic_project_after_eos_P(i, cell, STATE_COPY_PREDICTED); /* the accepted predicted state: as refresh_eos_and_project on the host */
#endif
        }
    
    /* check for reflecting or outflow or otherwise special boundaries: if so, do the reflection/boundary! */
    apply_special_boundary_conditions_P(i,pp[i].Mass,0,time1,pp,cell);

#if !defined(GIZMO_GPU_COMPILER)
    __atomic_store_n(&pp[i].Ti_current, time1, __ATOMIC_RELEASE);
#else
    pp[i].Ti_current = time1;
#endif
}
