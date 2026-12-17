/* kick_functions.h -- single-source-of-truth per-particle kick bodies.
 *
 * Shared by core/kicks.cc (host entry points) and core/gpu_drift.cc (batched
 * device kicks). Every particle/cell access goes through explicit pp/cell
 * pointers, TimeBinActive via explicit timebin_active pointer, and drift/EOS
 * tables via caller-supplied views so the identical physics executes on host
 * and device without hidden host-global reads.
 *
 * Include order: after allvars.h and core/proto.h. */
#pragma once

#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif

#include "timestep_functions.h"
#include "predict_functions.h"
#include "../gravity/ags_functions.h"
#include "../eos/eos_functions.h"
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
#include "../eos/cosmic_ray_fluid/cosmic_ray_functions.h"
#include "../hydro/cr_shock_finder.h"
#endif
#ifdef GENERAL_RELATIVITY
#include "../gr/gr_kick_functions.h"
#endif
#ifdef COSMIC_RAY_FLUID
#include "../eos/cosmic_ray_fluid/cosmic_ray_functions.h"
#endif
#if defined(CBE_INTEGRATOR_ON_GAS_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
#include "../sidm/cbe_integrator_functions.h"
#endif
#if defined(RADTRANSFER) || defined(CBE_INTEGRATOR_RADIATION)
#include "../radiation/rt_functions.h"
#endif
#ifdef EOS_ELASTIC
#include "../solids/elastic_physics_functions.h"
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
#include "../hydro/nonideal_mhd_functions.h"
#endif


KOKKOS_INLINE_FUNCTION
void do_kick_for_extra_physics_impl(int i, integertime tstart, integertime tend, double dt_entr,
                                    struct particle_data *pp, struct gas_cell_data *cell)
{
    (void)tstart; (void)tend;
    int j __attribute__((unused)) = 0;
#ifdef MAGNETIC
#ifndef MHD_ALTERNATIVE_LEAPFROG_SCHEME
    double BphysVolphys_to_BcodeVolCode = 1 / All.cf_atime;
    cell[i].B += cell[i].DtB * (dt_entr * BphysVolphys_to_BcodeVolCode);
#ifdef DIVBCLEANING_DEDNER
    double PhiphysVolphys_to_PhicodeVolCode = 1 / All.cf_a3inv;
    if(cell[i].Density > 0)
    {
        double cs_phys = cell[i].effective_soundspeed();
        double b_phys = sqrt(cell[i].Bfield().norm_sq()) * All.cf_a2inv;
        double vsig1 = sqrt(cs_phys * cs_phys + b_phys * b_phys / (cell[i].Density * All.cf_a3inv));
        double vsig2 = 0.5 * fabs(cell[i].MaxSignalVel);
        double vsig_max = DMAX(DMAX(vsig1, vsig2), All.FastestWaveSpeed);
        double phi_phys_abs = fabs(Get_Gas_PhiField_P(i, pp, cell)) * All.cf_a3inv;
        double vb_phy_abs = vsig_max * b_phys;

        if((!isnan(cell[i].DtPhi)) && (phi_phys_abs > 0) && (vb_phy_abs > 0) && (!isnan(phi_phys_abs)) && (!isnan(vb_phy_abs)))
        {
            double phi_max_tolerance = 10.0;
            if(phi_phys_abs > 1000. * phi_max_tolerance * vb_phy_abs)
            {
                if(phi_phys_abs > 1.0e6 * phi_max_tolerance * vb_phy_abs) {
                    PRINT_WARNING("significant growth detected in phi-field: phi_phys_abs=%g vb_phy_abs=%g vsig_max=%g b_phys=%g particle_id_i=%d dtphi_code=%g Pressure=%g rho=%g x/y/z=%g/%g/%g vx/vy/vz=%g/%g/%g Bx/By/Bz=%g/%g/%g h=%g u=%g m=%g phi=%g bin=%d SigVel=%g a=%g \n",
                       phi_phys_abs, vb_phy_abs, vsig_max, b_phys, i, cell[i].DtPhi, cell[i].Pressure, cell[i].Density, pp[i].Pos[0], pp[i].Pos[1], pp[i].Pos[2],
                       pp[i].Vel[0], pp[i].Vel[1], pp[i].Vel[2], cell[i].B[0], cell[i].B[1], cell[i].B[2],
                       pp[i].KernelRadius, cell[i].InternalEnergy, pp[i].Mass, cell[i].Phi, pp[i].TimeBin, cell[i].MaxSignalVel, All.cf_atime);
                }
                cell[i].PhiPred = cell[i].Phi = cell[i].DtPhi = 0;
            } else {
                if(phi_phys_abs > phi_max_tolerance * vb_phy_abs)
                {
                    if(cell[i].Phi > 0) {cell[i].DtPhi = DMIN(cell[i].DtPhi, 0);} else {cell[i].DtPhi = DMAX(cell[i].DtPhi, 0);}
                    double dtphi_code = dt_entr * PhiphysVolphys_to_PhicodeVolCode * cell[i].DtPhi;
                    if(cell[i].Phi != 0) {cell[i].Phi *= exp(-fabs(dtphi_code) / fabs(cell[i].Phi));}
                } else {
                    double dtphi_code = dt_entr * PhiphysVolphys_to_PhicodeVolCode * cell[i].DtPhi;
                    cell[i].Phi += dtphi_code;
                }
            }
        }
    } else {
        cell[i].Phi = cell[i].PhiPred = cell[i].DtPhi = 0;
    }
    double t_damp = Get_Gas_PhiField_DampingTimeInv_P(i, pp, cell);
    if((t_damp > 0) && (!isnan(t_damp)) && (dt_entr > 0))
    {
        cell[i].Phi *= exp(-dt_entr * t_damp);
    }
    if(isnan(cell[i].DtPhi)) {cell[i].DtPhi = 0;}
    if(isnan(cell[i].Phi)) {cell[i].Phi = 0;}
    if(isnan(cell[i].PhiPred)) {cell[i].PhiPred = cell[i].Phi;}
#endif
#endif
#endif

#ifdef COSMIC_RAY_FLUID
#ifndef TRANSPORT_SUBCYCLE
    CosmicRay_Update_DriftKick(i, dt_entr, 0, pp, cell);
#endif
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    nonideal_mhd_flux_update_driftkick(i, dt_entr, 0, pp, cell);
#endif

#ifdef RADTRANSFER
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
    Kokkos::abort("kick_functions.h: gas-mesh CBE radiation redshift is host-only");
#else
    if(All.ComovingIntegrationOn) {
        const double a_beg = All.TimeBegin * exp(tstart * All.Timebase_interval);
        const double a_end = All.TimeBegin * exp(tend * All.Timebase_interval);
        cbe_rad_apply_redshift(i, a_beg, a_end, 0, pp, cell);
    }
#endif
#endif
#ifndef TRANSPORT_SUBCYCLE
    rt_update_driftkick(i, dt_entr, 0, pp, cell);
#endif
#ifdef GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION
    if(pp[i].Pos[2] > DMIN(19., DMAX(1.1 * All.Time * C_LIGHT_CODE_REDUCED, DMIN(18. * boxSize_X + (All.Vertical_Grain_Accel * All.Dust_to_Gas_Mass_Ratio - All.Vertical_Gravity_Strength) * All.Time * All.Time / 2., 19.)))) {
        for(j = 0; j < N_RT_FREQ_BINS; j++) {
            cell[i].Rad_E_gamma[j] *= 0.5; cell[i].Rad_E_gamma_Pred[j] *= 0.5;
#ifdef RT_EVOLVE_FLUX
            if(cell[i].Rad_Flux[j][2] < 0) {cell[i].Rad_Flux[j][2] = -cell[i].Rad_Flux[j][2]; cell[i].Rad_Flux_Pred[j][2] = cell[i].Rad_Flux[j][2];}
#endif
        }
    }
#endif
#endif

#ifdef EOS_ELASTIC
    elastic_body_update_driftkick_P(i, dt_entr, 0, pp, cell);
#endif
}


KOKKOS_INLINE_FUNCTION
void set_predicted_quantities_for_extra_physics_impl(int i, struct particle_data *pp,
                                                     struct gas_cell_data *cell,
                                                     const struct EosTableView *eos_tables)
{
    if(pp[i].Type == 0 && pp[i].Mass > 0)
    {
        int k __attribute__((unused)) = 0, kf __attribute__((unused)) = 0;
#if defined(MAGNETIC)
#ifndef MHD_ALTERNATIVE_LEAPFROG_SCHEME
        cell[i].BPred = cell[i].B;
#if defined(DIVBCLEANING_DEDNER)
        cell[i].PhiPred = cell[i].Phi;
#endif
#endif
#endif
#ifdef COSMIC_RAY_FLUID
        for(kf = 0; kf < N_CR_PARTICLE_BINS; kf++)
        {
            cell[i].CosmicRayEnergyPred[kf] = cell[i].CosmicRayEnergy[kf];
            cell[i].CosmicRayFluxPred[kf] = cell[i].CosmicRayFlux[kf];
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
            for(k = 0; k < 2; k++) {cell[i].CosmicRayAlfvenEnergyPred[kf][k] = cell[i].CosmicRayAlfvenEnergy[kf][k];}
#endif
        }
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
        cell[i].NonIdealMHDFluxPred = cell[i].NonIdealMHDFlux;
#endif

#if defined(RT_EVOLVE_ENERGY)
        for(kf = 0; kf < N_RT_FREQ_BINS; kf++)
        {
            cell[i].Rad_E_gamma_Pred[kf] = cell[i].Rad_E_gamma[kf];
#if defined(RT_EVOLVE_FLUX)
            cell[i].Rad_Flux_Pred[kf] = cell[i].Rad_Flux[kf];
#endif
        }
        rt_eddington_update_calculation(i, pp, cell);
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
        Kokkos::abort("kick_functions.h: gas-mesh CBE radiation bridge is host-only");
#else
        for(int kfr = 0; kfr < N_RT_FREQ_BINS; kfr++)
            for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++)
                for(int km = 0; km < 9; km++)
                    cell[i].CBE_Rad_moments_pred[kfr][kb][km] = cell[i].CBE_Rad_moments[kfr][kb][km];
#ifdef RT_INFRARED
        for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) cell[i].CBE_Rad_IR_S_pred[kb] = cell[i].CBE_Rad_IR_S[kb];
#endif
        cbe_rad_publish_bridge(i, pp, cell);
#endif
#endif
#endif
#ifdef RT_EVOLVE_INTENSITIES
        for(kf = 0; kf < N_RT_FREQ_BINS; kf++) {for(k = 0; k < N_RT_INTENSITY_BINS; k++) {cell[i].Rad_Intensity_Pred[kf][k] = cell[i].Rad_Intensity[kf][k];}}
#endif

#ifdef EOS_ELASTIC
        cell[i].Elastic_Stress_Tensor_Pred = cell[i].Elastic_Stress_Tensor;
#ifdef EOS_ELASTIC_MELT
        cell[i].StrengthFractionPred = cell[i].StrengthFraction;
#endif
#endif

        set_eos_pressure_impl(i, pp, cell, eos_tables);
#ifdef ELASTIC_STATE_DEPENDENT_STRENGTH
        elastic_project_after_eos_P(i, cell, STATE_COPY_COMMITTED | STATE_COPY_PREDICTED);
#endif
    }
}


KOKKOS_INLINE_FUNCTION
void do_the_kick_impl(int i, integertime tstart, integertime tend, integertime tcurrent, int mode,
                      struct particle_data *pp, struct gas_cell_data *cell,
                      const int *timebin_active,
                      const struct DriftKickTableView *tables,
                      const struct EosTableView *eos_tables,
                      bool regular_closing_kick = false)
{
    (void)tcurrent;
    (void)regular_closing_kick;
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
    if(CBE_INTEGRATOR_RAD_DOES_TYPE(pp[i].Type)) {
        Kokkos::abort("kick_functions.h: own-mesh CBE radiation packet kick is host-only");
    }
#else
    const volatile int is_rad_packet = CBE_INTEGRATOR_RAD_DOES_TYPE(pp[i].Type);
    if(is_rad_packet) {
        if(timebin_active[pp[i].TimeBin]) {
            double redshift = 1.0;
            if(All.ComovingIntegrationOn) {
                const double a_old = All.TimeBegin * exp(tstart * All.Timebase_interval);
                const double a_new = All.TimeBegin * exp(tend * All.Timebase_interval);
                if(a_old > 0 && a_new > 0) redshift = a_old / a_new;
            }
            double E_tot = 0, M_tot[3] = {0, 0, 0};
            for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) {
                for(int km = 0; km < 9; km++) {
                    pp[i].CBE_Rad_moments[kf][kb][km] *= redshift;
                    pp[i].CBE_Rad_moments_pred[kf][kb][km] = pp[i].CBE_Rad_moments[kf][kb][km];
                }
                E_tot += pp[i].CBE_Rad_moments[kf][kb][0];
                for(int kd = 0; kd < 3; kd++) M_tot[kd] += pp[i].CBE_Rad_moments[kf][kb][1 + kd];
            }
#ifdef FREEZE_HYDRO
            for(int kd = 0; kd < 3; kd++) {
                pp[i].Vel[kd] = 0;
            }
#else
            const double M2 = M_tot[0] * M_tot[0] + M_tot[1] * M_tot[1] + M_tot[2] * M_tot[2];
            if(E_tot > 0 && M2 >= (1.0 - 2.0e-12) * E_tot * E_tot)
                for(int kd = 0; kd < 3; kd++) pp[i].Vel[kd] = C_LIGHT_CODE_REDUCED * All.cf_atime * M_tot[kd] / E_tot;
            else
                for(int kd = 0; kd < 3; kd++) pp[i].Vel[kd] = 0;
#endif
        }
        (void)mode;
        return;
    }
#endif
#endif
    Vec3<double> dp; double dt_entr, dt_gravkick, dt_hydrokick;
    double mass_old, mass_pred, mass_new;
    mass_old = mass_pred = mass_new = pp[i].Mass;

#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    if(pp[i].Type == 0)
    {
        if(cell[i].dMass != 0)
        {
            double dMass = 0;
            if(mode != 0)
            {
                if(regular_closing_kick)
                {
                    dMass = ((tend - tstart) * unit_integertime_in_physical(i, pp)) * cell[i].DtMass;
                    if(dMass * cell[i].dMass < 0) {dMass = 0;}
                    if((fabs(dMass) > fabs(cell[i].dMass))) {dMass = cell[i].dMass;}
                    cell[i].dMass -= dMass;
                }
            } else {dMass = cell[i].dMass;}
            if(dMass < -0.99 * cell[i].MassTrue) {dMass = -0.99 * cell[i].MassTrue;}

            mass_old = cell[i].MassTrue; mass_pred = pp[i].Mass; mass_new = mass_old + dMass; cell[i].MassTrue = mass_new;
#ifdef HYDRO_EXPLICITLY_INTEGRATE_VOLUME
            if(mass_old > 0 && mass_new > 0 && cell[i].Density_ExplicitInt > 0) {cell[i].Density_ExplicitInt *= mass_new / mass_old;}
#endif
            if(mode == 0) {cell[i].dMass = 0;}
        }
    }
#endif

    if(timebin_active[pp[i].TimeBin])
    {
        dt_entr = dt_hydrokick = (tend - tstart) * unit_integertime_in_physical(i, pp);
        dt_gravkick = get_gravkick_factor_impl(tstart, tend, timestep_dilation_factor(i, pp), tables);
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
        double cr_shock_work = 0., cr_shock_floor = 0.;
#endif

        if(pp[i].Type == 0)
        {
#if defined(CBE_INTEGRATOR_ON_GAS_MESH)
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
            Kokkos::abort("kick_functions.h: gas-mesh CBE kick is host-only");
#else
            const double cbe_dt_over_h = (pp[i].KernelRadius > 0) ? (All.cf_a2inv * dt_hydrokick / pp[i].KernelRadius) : 0.0;
            if(mode == 1)
                do_cbe_drift_kick_gas_kernel(cell[i], dt_hydrokick,
#ifdef CBE_INTEGRATOR_DUST
                                              All.CBEMassEffFloor, &pp[i].Grain_Size,
                                              All.Grain_Size_Min,
#ifdef GRAIN_EVOLUTION
                                              pp[i].Composition,
#else
                                              (MyFloat *)0,
#endif
                                              cbe_dt_over_h);
#else
                                              All.CBEMassEffFloor, (MyFloat *)0, 0.0, (MyFloat *)0, cbe_dt_over_h);
#endif
            const double dw[3] = {pp[i].GravAccel[0] * dt_gravkick,
                                  pp[i].GravAccel[1] * dt_gravkick,
                                  pp[i].GravAccel[2] * dt_gravkick};
            cbe_boost_gas_cell_moments(cell[i], dw);
            if(mode == 0)
                do_cbe_drift_kick_gas_kernel(cell[i], dt_hydrokick,
#ifdef CBE_INTEGRATOR_DUST
                                              All.CBEMassEffFloor, &pp[i].Grain_Size,
                                              All.Grain_Size_Min,
#ifdef GRAIN_EVOLUTION
                                              pp[i].Composition,
#else
                                              (MyFloat *)0,
#endif
                                              cbe_dt_over_h);
#else
                                              All.CBEMassEffFloor, (MyFloat *)0, 0.0, (MyFloat *)0, cbe_dt_over_h);
#endif
            else
                cbe_sync_gas_pred_to_conserved(cell[i]);
#endif
#endif
            Vec3<double> grav_acc; double dEnt_Gravity = 0;
            grav_acc = pp[i].GravAccel * All.cf_a2inv;
#ifdef PMGRID
            grav_acc += pp[i].GravPM * All.cf_a2inv;
#endif

#ifdef GENERAL_RELATIVITY
            {
                gr_kick_impl(i, dt_hydrokick, mass_old, mass_new, mode, pp, cell);
            }
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            dEnt_Gravity += dot(cell[i].GravWorkTerm, grav_acc) * All.cf_atime * dt_hydrokick;
#endif
#ifdef GENERAL_RELATIVITY
            /* GR uses mass_pred / mass_new to rescale specific internal energy increment for conserved relativistic energy */
            double du_tot = mass_pred / mass_new * cell[i].DtInternalEnergy * dt_hydrokick + dEnt_Gravity;
#else
            double du_tot = cell[i].DtInternalEnergy * dt_hydrokick + dEnt_Gravity;
#endif
#if defined(COOLING) && !defined(COOLING_OPERATOR_SPLIT)
            if((mode == 1) && (du_tot != 0) && (dt_hydrokick > 0)) {
                cell[i].CoolingIsOperatorSplitThisTimestep = 0;
#ifdef EOS_TYPES_DEFAULTGAS_AND_SOLIDS
                if(eos_branch_of(cell[i].CompositionType) != EOS_BRANCH_NONE) {cell[i].CoolingIsOperatorSplitThisTimestep = 1;}
#endif
            }
            if(cell[i].CoolingIsOperatorSplitThisTimestep == 0) {du_tot = 0;}
#endif
            double dEnt = cell[i].InternalEnergy + du_tot;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
            const double u_before_kick = cell[i].InternalEnergy;
            const bool can_close_cr_shock = regular_closing_kick && dt_hydrokick > 0.;
            bool can_pay_cr_shock = can_close_cr_shock && cell[i].CRShock.available(All.Ti_Current) > 0.;
#endif

#ifdef ENERGY_ENTROPY_SWITCH_IS_ACTIVE
            double e_thermal, e_kinetic, e_potential;
            e_potential = grav_acc.norm_sq();
            e_potential = pp[i].Mass * sqrt(e_potential) * (pp[i].Get_Particle_Size() * All.cf_atime);
            e_kinetic = 0.5 * pp[i].Mass * All.cf_a2inv * cell[i].MaxKineticEnergyNgb;
            e_thermal = DMAX(0.5 * cell[i].InternalEnergy, dEnt) * pp[i].Mass;
#ifdef MAGNETIC
            e_thermal += 0.5 * cell[i].B.norm_sq() * cell[i].Density / (All.cf_atime * pp[i].Mass);
#endif
            int do_entropy = 0;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            if(0.01 * (e_thermal + e_kinetic) > e_thermal) {do_entropy = 1;}
#else
            if(0.005 * (e_thermal + e_kinetic) > e_thermal) {do_entropy = 1;}
#endif
            do_entropy = 0;
            if(0.01 * e_potential > e_thermal) {do_entropy = 1;}
            if(do_entropy)
            {
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
                if(can_close_cr_shock) {cell[i].CRShock.clear_balance(); can_pay_cr_shock = false;}
#endif
                cell[i].DtInternalEnergy = -(cell[i].Pressure / cell[i].Density) * pp[i].Particle_DivVel * All.cf_a2inv;
#ifdef MAGNETIC
                cell[i].DtB = cell[i].B * ((1. / 3.) * All.cf_atime * pp[i].Particle_DivVel * All.cf_a2inv);
#ifdef DIVBCLEANING_DEDNER
                cell[i].DtPhi = (1. / 3.) * (cell[i].Phi * All.cf_a3inv) * pp[i].Particle_DivVel * All.cf_a2inv;
#endif
#endif
                if(All.ComovingIntegrationOn) {cell[i].DtInternalEnergy -= 3 * (cell[i].Gamma - 1) * cell[i].InternalEnergyPred * All.cf_hubble_a;}
                dEnt = cell[i].InternalEnergy + cell[i].DtInternalEnergy * dt_hydrokick;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
                cell[i].dMass = cell[i].DtMass = 0;
#endif
            }
#endif

#ifdef HYDRO_EXPLICITLY_INTEGRATE_VOLUME
            double divergence_for_volume = pp[i].Particle_DivVel;
#ifdef SOLID_VOLUME_FROM_SOLID_NEIGHBOURS
            if(cell[i].SolidBesideGas) {divergence_for_volume = cell[i].SolidVelocityDivergence;}
#endif
            cell[i].Density_ExplicitInt *= exp(-DMIN(1.5, DMAX(-1.5, divergence_for_volume * All.cf_a2inv * dt_hydrokick)));
            int relax_to_kernel_density = (cell[i].KernelDensityForVolumeRelaxation > 0 && isfinite(cell[i].KernelDensityForVolumeRelaxation));
#ifdef SOLID_VOLUME_FROM_SOLID_NEIGHBOURS
            if(cell[i].SolidBesideGas) {relax_to_kernel_density = 0;}
#endif
            if(relax_to_kernel_density) {
                double drho2 = cell[i].Gradients.Density.norm_sq();
                if(drho2 > 0 && cell[i].Density_ExplicitInt > 0 && cell[i].Density > 0) {
                    double Lgrad = cell[i].Density / sqrt(drho2); Lgrad = DMAX(Lgrad, pp[i].KernelRadius);
                    double cs_eff_forrestoringforce = cell[i].effective_soundspeed();
#if defined(EOS_ELASTIC)
                    {
                        double mu_shear = solid_material_is_elastic(cell[i].CompositionType) ? solid_material_of(cell[i].CompositionType).ShearModulus : 0;
                        if(mu_shear > 0) {cs_eff_forrestoringforce = DMIN(cs_eff_forrestoringforce, sqrt(mu_shear / cell[i].Density));}
                    }
#endif
                    double delta = 0.1 * dt_hydrokick * cs_eff_forrestoringforce / Lgrad;
                    double q0 = log(cell[i].Density_ExplicitInt), q1 = log(cell[i].KernelDensityForVolumeRelaxation), qn = 0;
                    if(delta > 0.005) {qn = q0 * exp(-delta) + q1 * (1. - exp(-delta));}
                    else {qn = q0 + (q1 - q0) * delta * (1. - 0.5 * delta);}
                    if(isfinite(qn)) {cell[i].Density_ExplicitInt = exp(qn);}
                }
            }
#endif

            double u_floor = 0;
#ifdef EOS_ANEOS
            {
                double rho_eos = cell[i].Density;
#ifdef HYDRO_EXPLICITLY_INTEGRATE_VOLUME
                if(mode == 1) {rho_eos = cell[i].Density_ExplicitInt;}
#endif
                u_floor = lowest_valid_internal_energy(eos_tables ? eos_tables->aneos : NULL, cell[i].CompositionType, rho_eos);
            }
#endif
#ifdef RADTRANSFER
            int kfreq; double erad_tot = 0, emin = 0, enew = 0, demin = 0, dErad = 0, rsol_fac = C_LIGHT_CODE_REDUCED / C_LIGHT_CODE;
            for(kfreq = 0; kfreq < N_RT_FREQ_BINS; kfreq++) {erad_tot += cell[i].Rad_E_gamma[kfreq];}
            if(erad_tot > 0)
            {
                demin = DMAX(0.025 * cell[i].InternalEnergy, u_floor);
                emin = 0.025 * (erad_tot / rsol_fac + cell[i].InternalEnergy * pp[i].Mass);
                enew = DMAX(erad_tot / rsol_fac + dEnt * pp[i].Mass, emin);
                if(enew > erad_tot / rsol_fac + dEnt * pp[i].Mass) {dEnt = (enew - erad_tot / rsol_fac) / pp[i].Mass;}
                if(dEnt < demin) {
                    dErad = rsol_fac * (dEnt - demin) * pp[i].Mass;
                    dEnt = demin;
                    EOS_LIMIT_RECORD_KICK_RADIATION_FLOOR_VIEW(eos_tables, cell[i].CompositionType);
                }
                if(dErad < -0.975 * erad_tot) {dErad = -0.975 * erad_tot;}
                cell[i].InternalEnergy = dEnt;
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
                Kokkos::abort("kick_functions.h: gas-mesh CBE radiation floor kick is host-only");
#else
                for(kfreq = 0; kfreq < N_RT_FREQ_BINS; kfreq++) {
                    const double dE_k = cell[i].Rad_E_gamma[kfreq] * dErad / erad_tot;
                    cbe_rad_absorb_external_delta(i, kfreq, dE_k, cell[i].temperature(), pp, cell);
                }
#endif
#else
                for(kfreq = 0; kfreq < N_RT_FREQ_BINS; kfreq++) {cell[i].Rad_E_gamma[kfreq] *= 1 + dErad / erad_tot;}
#endif
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
                if(dErad < 0.) {can_pay_cr_shock = false;}
#endif
                for(kfreq = 0; kfreq < N_RT_FREQ_BINS; kfreq++) {
#if defined(RT_EVOLVE_FLUX)
                    cell[i].Rad_Flux[kfreq] *= 1 + dErad / erad_tot;
#endif
#if defined(RT_EVOLVE_INTENSITIES)
                    {int k_om; for(k_om = 0; k_om < N_RT_INTENSITY_BINS; k_om++) {cell[i].Rad_Intensity[kfreq][k_om] *= 1 + dErad / erad_tot;}}
#endif
                }
            } else {
                EOS_LIMIT_RECORD_KICK_CATCH_VIEW(eos_tables, cell[i].CompositionType, cell[i].InternalEnergy, dEnt, u_floor, pp[i].Mass);
                cell[i].InternalEnergy = internal_energy_positivity_catch(cell[i].InternalEnergy, dEnt, u_floor);
            }
#else
            EOS_LIMIT_RECORD_KICK_CATCH_VIEW(eos_tables, cell[i].CompositionType, cell[i].InternalEnergy, dEnt, u_floor, pp[i].Mass);
            cell[i].InternalEnergy = internal_energy_positivity_catch(cell[i].InternalEnergy, dEnt, u_floor);
#endif
            EOS_LIMIT_RECORD_KICK_MIN_ENERGY_VIEW(eos_tables, cell[i].CompositionType, cell[i].InternalEnergy, pp[i].Mass);
            cell[i].enforce_temperature_floor();
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
#if defined(GALSF_FB_FIRE_RT_HIIHEATING) && (GALSF_FB_FIRE_STELLAREVOLUTION <= 2)
            if(cell[i].DelayTimeHII > 0.) {can_pay_cr_shock = false;}
#endif
            if(can_pay_cr_shock && du_tot > 0.) {
                cr_shock_floor = DMAX(All.MinEgySpec, u_floor);
                const double retained_work = cell[i].InternalEnergy - DMAX(u_before_kick, cr_shock_floor);
                const double hydro_work = du_tot - DMAX(dEnt_Gravity, 0.);
                cr_shock_work = DMAX(0., DMIN(hydro_work, retained_work));
            }
#endif
        }

        dp = {};
        if(pp[i].Type == 0)
        {
            dp += pp[i].GravAccel * (mass_pred * dt_gravkick);
            dp += cell[i].HydroAccel * (mass_pred * All.cf_atime * dt_hydrokick);
#ifdef TURB_DRIVING
            dp += cell[i].TurbAccel * (mass_pred * dt_gravkick);
#endif
#ifdef RT_RAD_PRESSURE_OUTPUT
            dp += cell[i].Rad_Accel * (mass_pred * All.cf_atime * dt_hydrokick);
#endif
        } else {
            dp += pp[i].GravAccel * (mass_pred * dt_gravkick);
        }
#if (SINGLE_STAR_TIMESTEPPING > 0)
        if((pp[i].Type == 5) && (pp[i].SuperTimestepFlag >= 2)) {dp += (pp[i].COM_GravAccel - pp[i].GravAccel) * (mass_pred * dt_gravkick);}
#endif
#ifdef HERMITE_INTEGRATION
        if((1 << pp[i].Type) & HERMITE_INTEGRATION)
        {
            if(mode == 0)
            {
                pp[i].OldVel = pp[i].Vel;
                pp[i].OldPos = pp[i].Pos;
                pp[i].OldJerk = pp[i].GravJerk;
                pp[i].Hermite_OldAcc = pp[i].GravAccel;
            }
        }
#endif
        pp[i].Vel += dp * (1.0 / mass_new);
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) && (HYDRO_FIX_MESH_MOTION >= 5)
        /* A mesh-generating point that follows the flow drifts with the mid-step velocity (particle_drift_velocity
           reads ParticleVel for MFV gas cells, as it reads Vel for MFM). The regular closing kick is omitted because
           density() has just refreshed ParticleVel from VelPred at the end of the step. */
        if((pp[i].Type == 0) && !regular_closing_kick) {cell[i].ParticleVel += dp * (1.0 / mass_new);}
#endif

#ifdef DILATION_FOR_STELLAR_KINEMATICS_ONLY
        double dilation = timestep_dilation_factor(i, pp);
#ifdef STELLAR_DILATION_LOCAL_FRAME
        if(pp[i].Type == 4) {
            const Vec3<double> frame_accel = pp[i].GravAccel - pp[i].acc_of_nearest_special;
            if(dilation < 1.) {
                double cfac = dt_gravkick * (1. / dilation - 1.);
                const Vec3<double> frame_dv = frame_accel * cfac;
                pp[i].Vel += frame_dv;
                dp += mass_new * frame_dv;
            }
            pp[i].vel_of_nearest_special += frame_accel * (dt_gravkick / dilation);
        }
#else
        if(dilation < 1.) {
            double cfac = dt_gravkick * (1. / dilation - 1.);
            pp[i].Vel += pp[i].acc_of_nearest_special * cfac;
        }
#endif
#endif

#if defined(HYDRO_MESHLESS_FINITE_VOLUME) && (HYDRO_FIX_MESH_MOTION >= 5)
        if((pp[i].Type == 0) && (mode == 1) && regular_closing_kick)
        {
            /* density() (+ gradients() in mode 6) just populated ParticleVel = VelPred + dv_mesh_smooth, the kernel-smoothing
               / regularization offset of modes 5-6. Anchoring to the post-closing-kick pp[i].Vel before VelPred is overwritten
               includes the closing half-kick on ParticleVel and keeps the mesh velocity at the PM midpoint across sub-steps of
               a longer PM step (and closed across PM_Ti_endstep right after apply_long_range_kick(..., mode=1)). Before the
               boundary conditions, which reflect ParticleVel together with Vel. Fully Lagrangian motion (mode 7) has no offset. */
#if (HYDRO_FIX_MESH_MOTION == 7)
            cell[i].ParticleVel = pp[i].Vel;
#else
            cell[i].ParticleVel = pp[i].Vel + (cell[i].ParticleVel - cell[i].VelPred);
#endif
        }
#endif

        apply_special_boundary_conditions_P(i, mass_new, 1, All.Ti_Current, pp, cell);
        if(pp[i].Mass <= 0 || !isfinite(pp[i].Mass)) {
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
            if(pp[i].Type == 0) {cell[i].CRShock = {};}
#endif
            return;
        }

        if(pp[i].Type == 0)
        {
            do_kick_for_extra_physics_impl(i, tstart, tend, dt_entr, pp, cell);

            if(mode == 1)
            {
                cell[i].VelPred = pp[i].Vel;
#if defined(PMGRID) && defined(HYDRO_MESHLESS_FINITE_VOLUME) && (HYDRO_FIX_MESH_MOTION == 5 || HYDRO_FIX_MESH_MOTION == 6)
                /* On interior sync points of a longer PM step, pp[i].Vel carries the PM midpoint half-kick,
                   whereas VelPred is the instantaneous velocity at All.Ti_Current (which drift_particle_impl
                   advances by GravPM * dt_pm from now). Shifting VelPred from the PM midpoint to Ti_Current
                   keeps VelPred consistent across unequal hydro timebins when mode 5/6 averages neighbor VelPred. */
                if((All.Ti_Current > All.PM_Ti_begstep) && (All.Ti_Current < All.PM_Ti_endstep)) {
                    const integertime pm_mid = All.PM_Ti_begstep + (All.PM_Ti_endstep - All.PM_Ti_begstep) / 2;
                    const double dt_mid_to_now = get_gravkick_factor_impl(pm_mid, All.Ti_Current, timestep_dilation_factor(-1, pp), tables);
                    cell[i].VelPred += pp[i].GravPM * dt_mid_to_now;
                }
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
                pp[i].Mass = cell[i].MassTrue; cell[i].Mass = pp[i].Mass;
#endif
#ifdef HYDRO_EXPLICITLY_INTEGRATE_VOLUME
                cell[i].Density = cell[i].Density_ExplicitInt;
#endif
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
                if(cr_shock_work > 0. && cr_shock_thermal_donor(pp[i], cell[i])) {
                    const double mass = pp[i].Mass, old_u = cell[i].InternalEnergy;
                    const double work = DMIN(cr_shock_work, old_u - cr_shock_floor);
                    const double debit = DMIN(cell[i].CRShock.remaining, 0.5 * mass * work);
                    if(debit > 0.) {
                        double new_u = DMAX(cr_shock_floor, old_u - debit / mass);
                        double paid = (old_u - new_u) * mass;
                        if(paid > debit) {
                            new_u = nextafter(new_u, old_u);
                            paid = (old_u - new_u) * mass;
                        }
                        if(paid > 0. && paid <= debit) {
                            cell[i].InternalEnergy = new_u;
                            cr_shock_deposit_paid_energy(i, paid, pp, cell);
                        }
                    }
                }
#endif
                cell[i].InternalEnergyPred = cell[i].InternalEnergy;
            }
        }

        pp[i].dp += dp;
#ifdef DM_FUZZY
        do_dm_fuzzy_drift_kick_P(i, dt_entr, 0, pp);
#endif
    }
}
