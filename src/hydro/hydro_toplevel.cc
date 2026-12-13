#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/multifluid_helpers.h"
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
#include "nonideal_mhd_functions.h"
#endif
#include "../eos/cosmic_ray_fluid/cosmic_ray_functions.h"
#include "../mesh/kernel.h"
#if defined(GALSF_ISMDUSTCHEM_MODEL) && defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
/* get_ISMDustChemEvo_bin_mass + update_ISMDustChemEvo_bin_number_and_slope are
 * KOKKOS_INLINE_FUNCTION in this header (Chunk 1, 2026-05-26); no plain proto. */
#include "../solids/ism_dust_chemistry_functions.h"
#endif
#include "../mesh/neighbor_list.h"
#include "../mesh/ghost_writeback.h"
#include "../mesh/ghost_symlist_lifecycle.h"

/*! \file hydro_toplevel.c
 *  \brief This contains the "primary" hydro loop, where the hydro fluxes are computed.
 */
/*
 * This file was written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */


/* some very useful notes on the hydro variables in comoving integrations:

 v_code = a * v_peculiar/physical (canonical momentum)
 r_code = r_physical / a (comoving coordinates)
 m_code = m_physical
 rho_code = rho_physical * a^3 (from length/mass scaling)
 InternalEnergy_code = InternalEnergy_physical
 Pressure_code = InternalEnergy_code * rho_code * (gamma-1) = Pressure_physical * a^3
 B_code = a*a * B_physical (comoving magnetic fields)
 Phi_code = B_code*v_code = a^3 * Phi_physical (damping field for Dedner divergence cleaning)
    (note: spec egy of phi field is: phi*phi/(2*mu0*rho*ch*ch); compare Bfield is B*B/(mu0*rho);
    so [phi]~[B]*[ch], where ch is the signal velocity used in the damping equation);
 -- Time derivatives (rate of change from hydro forces) here are all
        assumed to end up in *physical* units ---
 HydroAccel, dMomentum are assumed to end up in *physical* units
    (note, this is different from GADGET's convention, where
     HydroAccel is in units of (Pcode/rhocode)/rcode)
 DtInternalEnergy and dInternalEnergy are assumed to end up in *physical* units
 DtMass and dMass are assumed to end up in *physical* units

 -----------------------------------------

 // All.cf_atime = a = 1/(1+z), the cosmological scale factor //
 All.cf_atime = All.Time;
 // All.cf_a2inv is just handy //
 All.cf_a2inv = 1 / (All.Time * All.Time);
 // All.cf_a3inv * Density_code = Density_physical //
 All.cf_a3inv = 1 / (All.Time * All.Time * All.Time);
 // time units: proper time dt_phys = 1/hubble_function(a) * dz/(1+z) = dlna / hubble_function(a)
 code time unit in comoving is dlna, so dt_phys = dt_code / All.cf_hubble_a   //
 All.cf_hubble_a = hubble_function(All.Time); // hubble_function(a) = H(a) = H(z) //
 // dt_code * v_code/r_code = All.cf_hubble_a2 * dt_phys * v_phys/r_phys //
 All.cf_hubble_a2 = All.Time * All.Time * hubble_function(All.Time);

 -----------------------------------------
 A REMINDER ABOUT GIZMO/GADGET VELOCITY UNITS:: (from Volker)

 The IC file should contain the *peculiar* velocity divided by sqrt(a),
 not the *physical* velocity. Let "x" denote comoving
 coordinates and "r=a*x" physical coordinates. Then I call

 comoving velocity: dx/dt
 physical velocity: dr/dt = H(a)*r + a*dx/dt
 peculiar velocity: v = a * dx/dt

 The physical velocity is hence the peculiar velocity plus the Hubble flow.

 The internal velocity variable is not given by dx/d(ln a). Rather, it is given by
 the canonical momentum p = a^2 * dx/dt.
 The IC-file and snapshot files of gadget/GIZMO don't
 contain the variable "p" directly because of historical reasons.
 Instead, they contain the velocity variable
 u = v/sqrt(a) = sqrt(a) * dx/dt = p / a^(3/2), which is just what the
 manual says. (The conversion between u and p is done on the fly when
 reading or writing snapshot files.)

 Also note that d(ln a)/dt is equal to the
 Hubble rate, i.e.: d(ln a)/dt = H(a) = H_0 * sqrt(omega_m/a^3 + omega_v
 + (1 - omega_m - omega_v)/a^2).

 Best wishes,
 Volker

 -----------------------------------------
*/


static double fac_mu, fac_vsic_fix;
/* fac_magnetic_pressure is lifted out of #ifdef MAGNETIC so per-pair hydro
   functions can take it as a plain argument; zero when MAGNETIC is off. */
static double fac_magnetic_pressure;


/* --------------------------------------------------------------------------------- */
/* define the kernel structure -- purely for handy purposes to clean up notation */
/* Shared struct definitions for hydro force (used by both CPU and GPU paths) */
#include "hydro_structs.h"
#ifndef HYDRO_SPH
#include "reimann.h"
#endif


/* GPU dispatcher consumes hydro_data_in/out directly from hydro_structs.h.
   The legacy export-buffer scaffolding (particle2in_hydra, hydro_force_evaluate,
   and the old code_block_xchange headers) was retired. */

/* --------------------------------------------------------------------------------- */
/* out2particle_hydra retired in hydro corridor commit 8 (HydroForceSpec).
 * The body migrated to hydro/hydro_force_loop.cc::HydroForceSpec::
 * apply_active_writeback, called by the runner per active after the
 * neighbor-loop reduces all per-pair contributions into AccumData. */
/* --------------------------------------------------------------------------------- */


/* --------------------------------------------------------------------------------- */
/* --------------------------------------------------------------------------------- */
/* This will perform final operations and corrections on the output from the
    hydro routines, AFTER the neighbors have all been checked and summed */
/* --------------------------------------------------------------------------------- */
/* --------------------------------------------------------------------------------- */
void hydro_final_operations_and_cleanup(void)
{
    if(!hydro_force_final_gpu()) {
#ifdef _OPENMP
    const int final_chunk = gizmo_omp_particle_chunk((long long) ActiveParticleList.size());
#pragma omp parallel for schedule(dynamic, final_chunk)
#endif
    for (int _apl = 0; _apl < (int)ActiveParticleList.size(); _apl++)
    { int i = ActiveParticleList[_apl]; int k = 0; /* k is declared here (not at function scope) so it is thread-private under OpenMP — a shared k would race between threads and corrupt CR bin index */
        if(P[i].Type == 0 && P[i].Mass > 0)
        {
            double dt; dt = get_particle_timestep_in_physical(i, P);

#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            /* signal velocity needs to include rate of gas flow -over- the resolution element, which can be non-zero here */
#ifdef GENERAL_RELATIVITY
            CellP[i].MaxSignalVel *= CellP[i].gr.alpha; /* GR: convert to dx/dt (accounting for the lapse) */
#endif
            double v2_p = CellP[i].MaxSignalVel*CellP[i].MaxSignalVel + (CellP[i].VelPred - CellP[i].ParticleVel).norm_sq();
            CellP[i].MaxSignalVel = sqrt(v2_p);
#ifdef GENERAL_RELATIVITY
            CellP[i].MaxSignalVel /= CellP[i].gr.alpha; /* and back to v */
#endif
#endif

#if defined(MAGNETIC)
            /* need to subtract out the source terms proportional to the (non-zero) B-field divergence; to stabilize the scheme */
            {
                Vec3<double> Bi = CellP[i].Bfield() * All.cf_a2inv;
#ifndef HYDRO_SPH
                /* this part of the induction equation has to do with advection of div-B, it is not present in SPH */
                CellP[i].DtB -= CellP[i].divB * (CellP[i].VelPred/All.cf_atime);
#endif
                CellP[i].HydroAccel -= CellP[i].divB * Bi;
                CellP[i].DtInternalEnergy -= CellP[i].divB * dot(CellP[i].VelPred/All.cf_atime, Bi);
            }

            double magnorm_closure = Get_DtB_FaceArea_Limiter(i, P, CellP);

#if defined(DIVBCLEANING_DEDNER) && !defined(HYDRO_SPH)
            // ok now deal with the divB correction forces and damping fields //
            double tolerance_for_correction,db_vsig_h_norm;
            tolerance_for_correction = 10.0;
            db_vsig_h_norm = 0.1; // can be as low as 0.03 //
            double DtB_PhiCorr=0,DtB_UnCorr=0,db_vsig_h=0,PhiCorr_Norm=1.0;
            for(k=0; k<3; k++)
            {
                DtB_UnCorr += CellP[i].DtB[k] * CellP[i].DtB[k]; // physical units //
                db_vsig_h = db_vsig_h_norm * (CellP[i].BPred[k]*All.cf_atime) * (0.5*CellP[i].MaxSignalVel) / (P[i].Get_Particle_Size()*All.cf_atime);
                DtB_UnCorr += db_vsig_h * db_vsig_h;
                DtB_PhiCorr += CellP[i].DtB_PhiCorr[k] * CellP[i].DtB_PhiCorr[k];
            }

            /* take a high power of these: here we'll use 4, so it works like a threshold */
            DtB_UnCorr*=DtB_UnCorr; DtB_PhiCorr*=DtB_PhiCorr; tolerance_for_correction *= tolerance_for_correction;
            /* now re-normalize the correction term if its unacceptably large */
            if((DtB_PhiCorr > 0)&&(!isnan(DtB_PhiCorr))&&(DtB_UnCorr>0)&&(!isnan(DtB_UnCorr))&&(tolerance_for_correction>0)&&(!isnan(tolerance_for_correction)))
            {

                if(DtB_PhiCorr > tolerance_for_correction * DtB_UnCorr) {PhiCorr_Norm *= tolerance_for_correction * DtB_UnCorr / DtB_PhiCorr;}
                CellP[i].DtB += PhiCorr_Norm * CellP[i].DtB_PhiCorr;
                CellP[i].DtInternalEnergy += PhiCorr_Norm * dot(CellP[i].DtB_PhiCorr, CellP[i].Bfield() * All.cf_a2inv);
            }

#ifdef HYDRO_MESHLESS_FINITE_VOLUME // mass-based phi-flux
            CellP[i].DtPhi *= magnorm_closure;
#else
            CellP[i].DtPhi = 0;
#endif
            if((!isnan(CellP[i].divB))&&(P[i].KernelRadius>0)&&(CellP[i].divB!=0)&&(CellP[i].Density>0))
            {
                double tmp_ded = 0.5 * CellP[i].MaxSignalVel / (fac_mu*All.cf_atime); // has units of v_physical now
                /* do a check to make sure divB isn't something wildly divergent (owing to particles being too close) */
                Vec3<double> Bfield_i = CellP[i].BPred * (CellP[i].Density / P[i].Mass);
                double b2_max = Bfield_i.norm_sq();
                b2_max = 100.0 * fabs( sqrt(b2_max) * All.cf_a2inv * P[i].Mass / (CellP[i].Density*All.cf_a3inv) * 1.0 / (P[i].KernelRadius*All.cf_atime) );
                if(fabs(CellP[i].divB) > b2_max) {CellP[i].divB *= b2_max / fabs(CellP[i].divB);}
                /* ok now can apply this to get the growth rate of phi */
                // CellP[i].DtPhi -= tmp_ded * tmp_ded * All.DivBcleanHyperbolicSigma * CellP[i].divB;
                CellP[i].DtPhi -= tmp_ded * tmp_ded * All.DivBcleanHyperbolicSigma * CellP[i].divB * CellP[i].Density*All.cf_a3inv; // mass-based phi-flux
            }
#endif
#endif // MAGNETIC


#ifdef GENERAL_RELATIVITY
            /* GR: keep the rates of the conserved variables for the kick (the conversion to primitives is done in the GR kick/predict) */
            CellP[i].DtMomentum = CellP[i].HydroAccel;
            CellP[i].DtEnergy = CellP[i].DtInternalEnergy;
#else
            /* we calculated the flux of conserved variables: these are used in the kick operation. But for
             intermediate drift operations, we need the primive variables, so reduce to those here
             (remembering that v_phys = v_code/All.cf_atime, for the sake of doing the unit conversions to physical) */
            {Vec3<double> vel_phys = CellP[i].VelPred / All.cf_atime;
            CellP[i].DtInternalEnergy -= dot(vel_phys, CellP[i].HydroAccel);
            /* we solved for total energy flux (and remember, HydroAccel is still momentum -- keep units straight here!) */
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            CellP[i].DtInternalEnergy += 0.5 * vel_phys.norm_sq() * CellP[i].DtMass;
            CellP[i].HydroAccel -= vel_phys * CellP[i].DtMass; /* we solved for momentum flux */
#endif
            CellP[i].HydroAccel /= P[i].Mass;} /* we solved for momentum flux */
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            CellP[i].DtInternalEnergy -= CellP[i].InternalEnergyPred * CellP[i].DtMass;
#endif
#ifdef MAGNETIC
#ifndef HYDRO_SPH
            CellP[i].DtInternalEnergy -= dot(CellP[i].Bfield() * All.cf_a2inv, CellP[i].DtB);
#endif
            CellP[i].DtB *= magnorm_closure;
#endif
            CellP[i].DtInternalEnergy /= P[i].Mass;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2) && defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
            CellP[i].DtInternalEnergy_FromConduction /= P[i].Mass;
#endif
            /* ok, now: HydroAccel = dv/dt, DtInternalEnergy = du/dt (energy per unit mass) */
#endif // GENERAL_RELATIVITY
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            CellP[i].GravWorkTerm /= P[i].Mass; /* now GravWorkTerm.g = du/dt from mass moved through the potential */
#endif

            /* zero out hydrodynamic PdV work terms if the particle is at the maximum smoothing, these will be incorrect */
            if(P[i].KernelRadius >= 0.99*All.MaxKernelRadius) {
                CellP[i].DtInternalEnergy = 0;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2) && defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
                CellP[i].DtInternalEnergy_FromConduction = 0;
#endif
            }

            // need to explicitly include adiabatic correction from the hubble-flow (for drifting) here //
            if(All.ComovingIntegrationOn) {CellP[i].DtInternalEnergy -= 3*(CellP[i].Gamma-1) * CellP[i].InternalEnergyPred * All.cf_hubble_a;}
            // = du/dlna -3*(gamma-1)*u ; then dlna/dt = H(z) =  All.cf_hubble_a //


#if defined(RT_RAD_PRESSURE_FORCES) && defined(RT_EVOLVE_FLUX) && !defined(RT_RADPRESSURE_IN_HYDRO) && !defined(CBE_INTEGRATOR_RADIATION) /* // -- moved for OTVET+FLD to drift-kick operation to deal with limiters more accurately -- // */
            /* calculate the radiation pressure force */
            Vec3<double> radacc = {}; int kfreq;
            double dt_rt = dt; /* the interval over which the radiation is updated once: the sub-step when the transport is subcycled */
#ifdef TRANSPORT_SUBCYCLE
            if(All.Transport_Subcycle_dt_fraction > 0) {dt_rt *= All.Transport_Subcycle_dt_fraction;}
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
            dt_rt = DMAX(dt_rt, DMIN(dt, (double)CellP[i].Transport_Dt_Subcycle)); /* per-cell levels: the cell's radiation is updated about once per its own transport step */
#endif
#endif
            for(kfreq=0;kfreq<N_RT_FREQ_BINS;kfreq++)
            {
#ifdef HYDRO_MULTIFLUID_DM
                if(P[i].FluidType == FLUID_DM) {break;} /* the dark fluid has no coupling to baryonic radiation */
#endif
                double vol_inv = CellP[i].Density*All.cf_a3inv/P[i].Mass, f_kappa_abs = rt_absorb_frac_albedo(i,kfreq, P, CellP), flux_mag=0, erad_i=0, flux_corr=0, work_band=0, rmag=0;
                Vec3<double> vel_i = {}, vdot_h = {}, flux_i = {}, radacc_thisband = {};
                erad_i = CellP[i].Rad_E_gamma_Pred[kfreq]*vol_inv; // radiation energy density, needed below
                flux_i = CellP[i].Rad_Flux_Pred[kfreq] * vol_inv; vel_i = CellP[i].VelPred * (RSOL_CORRECTION_FACTOR_FOR_VELOCITY_TERMS/All.cf_atime); /* c_r/c in the mixed frame; zero in the comoving frame, which has no v.F work term (its P:grad(v) term replaces it) */ flux_mag = flux_i.norm_sq();
                vdot_h = (RSOL_CORRECTION_FACTOR_FOR_VELOCITY_TERMS*C_LIGHT_CODE/C_LIGHT_CODE_REDUCED) * erad_i * (vel_i + CellP[i].ET[kfreq].matvec(vel_i)); // P_rad term + eI term //
                double flux_thin = erad_i * C_LIGHT_CODE_REDUCED; if(flux_mag>0) {flux_mag=sqrt(flux_mag);} else {flux_mag=1.e-20*flux_thin;}
                if(flux_mag > 0) {flux_corr = DMIN(1., flux_thin/flux_mag); // restrict flux here (b/c drifted can exceed physical b/c of integration errors
#if defined(RT_ENABLE_R15_GRADIENTFIX)
                    flux_corr = flux_thin/flux_mag; // set to maximum (optically thin limit)
#endif
                }
                double L_particle=P[i].Get_Particle_Size()*All.cf_atime, Sigma_particle=P[i].Mass/(M_PI*L_particle*L_particle), abs_per_kappa_dt=C_LIGHT_CODE_REDUCED*(CellP[i].Density*All.cf_a3inv)*dt_rt; // effective surface density through particle & fractional absorption over timestep
                int checker_int = 0; // normal default: only use the corrections below for bands which dont re-emit to the same band
                checker_int = 1; // actually here and above now changed to use the slabfac corrections for all bands. in the resolved limit this should still be correct because the re-emitted photons should be isotropic: otherwise you run into linear momentum conservation problems. this is only an issue if the source is at the center of the distribution.
                double slabfac_rp=1; if(check_if_absorbed_photons_can_be_reemitted_into_same_band(kfreq)<=checker_int) {slabfac_rp=slab_averaging_function(f_kappa_abs*CellP[i].Rad_Kappa[kfreq]*Sigma_particle) * slab_averaging_function(f_kappa_abs*CellP[i].Rad_Kappa[kfreq]*abs_per_kappa_dt);} // reduction factor for absorption over dt
                radacc_thisband = (slabfac_rp * (CellP[i].Rad_Kappa[kfreq]/C_LIGHT_CODE_REDUCED)) * (flux_corr * flux_i - vdot_h); rmag = radacc_thisband.norm_sq(); // acceleration term before accounting for the 'work' term, which is calculated separately in the absorption/emission loop
                if(check_if_absorbed_photons_can_be_reemitted_into_same_band(kfreq)<=checker_int && f_kappa_abs > MIN_REAL_NUMBER && rmag > MIN_REAL_NUMBER && dt_rt > 0 && P[i].Mass > 0) { // bands that destroy photons upon absorption (e.g. ionization, dust absorption) should limit the imparted momentum to the total photon momentum available - the flux in the solver normally prevents this but this addresses some edge cases with e.g. pathological ICs, rapidly-varying kappa, etc.
                    rmag=sqrt(rmag); double r_from_abs=f_kappa_abs*rmag, abs_dt=rt_absorption_rate(i,kfreq, P, CellP)*dt_rt, dE_abs=erad_i*(1.-exp(-abs_dt)); if(abs_dt<0.01) {dE_abs=erad_i*abs_dt;}
                    double rmag_max_abs=dE_abs/(vol_inv*P[i].Mass*C_LIGHT_CODE_REDUCED*dt_rt); if(rmag_max_abs<r_from_abs) {double cfac=1.+(rmag_max_abs-r_from_abs)/rmag; if(cfac>0 && cfac<1) {radacc_thisband *= cfac;}}
                }
                radacc += radacc_thisband; work_band = dot(radacc_thisband, vel_i) * P[i].Mass; // PdV work done by photons [absorbed ones are fully-destroyed, so their loss of energy and momentum is already accounted for by their deletion in this limit -- note that we have to be careful about the RSOL factors here! //
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES
                f_kappa_abs = 0;
#endif
                CellP[i].Dt_Rad_E_gamma[kfreq] += (2.*f_kappa_abs-1.)*work_band; // loss/gain term for the radiation field itself
#ifdef TRANSPORT_SUBCYCLE
                CellP[i].Dt_Rad_E_gamma_Work[kfreq] += (2.*f_kappa_abs-1.)*work_band; // save work term separately for subcycle restoration
#endif
                double du_radwork = (C_LIGHT_CODE/C_LIGHT_CODE_REDUCED) * 2.*f_kappa_abs*work_band / P[i].Mass;
                CellP[i].DtInternalEnergy -= du_radwork; // correct for rsol factor above which reduced vel_i by rsol; -only- add back this term for gas
            }
            /* now actually set the frequency-integrated cell values as needed */
#ifdef RT_RAD_PRESSURE_OUTPUT
            CellP[i].Rad_Accel = radacc; // physical units, as desired
#else
            CellP[i].HydroAccel += radacc; // physical units, as desired
#endif
#endif
#if defined(RT_RADPRESSURE_IN_HYDRO) && !defined(CBE_INTEGRATOR_RADIATION)
            int kfreq; for(kfreq=0;kfreq<N_RT_FREQ_BINS;kfreq++) {
#ifdef HYDRO_MULTIFLUID_DM
                if(P[i].FluidType == FLUID_DM) {break;} /* the dark fluid has no coupling to baryonic radiation */
#endif
                double fac = (1./3.) * CellP[i].flux_limiter(kfreq) * CellP[i].Rad_E_gamma_Pred[kfreq] * P[i].Particle_DivVel*All.cf_a2inv * (1.-2.*rt_absorb_frac_albedo(i, kfreq, P, CellP));
                CellP[i].Dt_Rad_E_gamma[kfreq] -= (C_LIGHT_CODE_REDUCED/C_LIGHT_CODE) * fac; CellP[i].DtInternalEnergy += fac / P[i].Mass; /* exact energy conservation; for appropriate RSOL definitions - careful of terms here where beta arises */
            }
#endif


#if defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME)) /* update the metal masses from exchange */
            for(k=0;k<NUM_METAL_SPECIES;k++) {P[i].Metallicity[k] = DMAX(P[i].Metallicity[k] + CellP[i].Dyield[k] / P[i].Mass , 0.01*P[i].Metallicity[k]);}
#if defined(GALSF_ISMDUSTCHEM_MODEL) /* update the dust masses from exchange: offsets within Dyield match Metallicity layout */
            {int dc0 = ISMDUSTCHEM_SPECIES_OFFSET_IN_METALLICITY; /* base offset for dustchem in Metallicity/Dyield */
            for(k=0;k<NUM_ISMDUSTCHEM_ELEMENTS;k++) {CellP[i].ISMDustChem_Dust_Metal[k] = DMAX(CellP[i].ISMDustChem_Dust_Metal[k] + CellP[i].Dyield[dc0+k] / P[i].Mass , 0.01*CellP[i].ISMDustChem_Dust_Metal[k]);}
            for(k=0;k<NUM_ISMDUSTCHEM_SOURCES;k++) {CellP[i].ISMDustChem_Dust_Source[k] = DMAX(CellP[i].ISMDustChem_Dust_Source[k] + CellP[i].Dyield[dc0+NUM_ISMDUSTCHEM_ELEMENTS+k] / P[i].Mass , 0.01*CellP[i].ISMDustChem_Dust_Source[k]);}
            for(k=0;k<NUM_ISMDUSTCHEM_SPECIES;k++) {CellP[i].ISMDustChem_Dust_Species[k] = DMAX(CellP[i].ISMDustChem_Dust_Species[k] + CellP[i].Dyield[dc0+NUM_ISMDUSTCHEM_ELEMENTS+NUM_ISMDUSTCHEM_SOURCES+k] / P[i].Mass , 0.01*CellP[i].ISMDustChem_Dust_Species[k]);}
#if defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
            for(k=0;k<NUM_ISMDUSTCHEM_SPECIES;k++) {
                int l;
                double new_bin_mass, new_bin_number, old_bin_mass;
                for(l=0;l<NUM_ISMDUSTCHEM_SIZE_BINS;l++) {
                    new_bin_number = DMAX(CellP[i].ISMDustChem_Dust_NumberInBin[k][l] + CellP[i].Dyield[dc0+NUM_ISMDUSTCHEM_ELEMENTS+NUM_ISMDUSTCHEM_SOURCES+NUM_ISMDUSTCHEM_SPECIES+(k*NUM_ISMDUSTCHEM_SIZE_BINS+l)], 0.01*CellP[i].ISMDustChem_Dust_NumberInBin[k][l]);
                    old_bin_mass = get_ISMDustChemEvo_bin_mass(i,k,l, CellP);
                    new_bin_mass = DMAX(old_bin_mass + CellP[i].Dyield[dc0+NUM_ISMDUSTCHEM_ELEMENTS+NUM_ISMDUSTCHEM_SOURCES+NUM_ISMDUSTCHEM_SPECIES+(NUM_ISMDUSTCHEM_SPECIES*NUM_ISMDUSTCHEM_SIZE_BINS)+(k*NUM_ISMDUSTCHEM_SIZE_BINS+l)] * UNIT_MASS_IN_CGS, 0.01*old_bin_mass);
                    update_ISMDustChemEvo_bin_number_and_slope(i,k,l,new_bin_number,new_bin_mass, CellP);
                }
            }
#endif
            } /* close dc0 scope */
#endif
#endif
            
            
#if (defined(COSMIC_RAY_FLUID) && !defined(COOLING_OPERATOR_SPLIT) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES)) || defined(COSMIC_RAY_SUBGRID_LEBRON)
            /* with the spectrum model, we account here the adiabatic heating/cooling of the 'fluid', here, which was solved in the hydro solver but doesn't resolve which portion goes to CRs and which to internal energy, with gamma=GAMMA_COSMICRAY.
               (Not with explicitly-evolved scattering waves: their solver does the whole gas/CR/wave adiabatic exchange itself.) */
#ifdef COSMIC_RAY_SUBGRID_LEBRON
            double P_cr_spec = (1./3.)*CellP[i].SubGrid_CosmicRayEnergyDensity/CellP[i].Density, P_tot_spec = P_cr_spec + (2./3.)*CellP[i].InternalEnergyPred + (1./2.)*pow(CellP[i].Alfven_speed(),2); // just include CR+thermal+magnetic here
            CellP[i].DtInternalEnergy *= (1.-P_cr_spec/P_tot_spec); /* approximate correction, valid to level here [more sophisticated correction can cause problems since the PdV energy isn't actually being taken -out- of the CR field, as it would be if followed explicitly] */
#else
            double gamma_minus_eCR_tmp=0; for(k=0;k<N_CR_PARTICLE_BINS;k++) {gamma_minus_eCR_tmp+=(GAMMA_COSMICRAY(k)-1.)*CellP[i].CosmicRayEnergyPred[k];} // routine below only depends on the total CR energy, not bin-by-bin energies, when we do it this way here
            double dCR_div = CR_calculate_adiabatic_gasCR_exchange_term(i, dt, gamma_minus_eCR_tmp, 1, P, CellP); // this will handle the update below - separate subroutine b/c we want to allow it to appear in a couple different places
            double u0=DMAX(CellP[i].InternalEnergyPred, All.MinEgySpec) , uf=DMAX(u0 - dCR_div/P[i].Mass , All.MinEgySpec); // final updated value of internal energy per above
            CellP[i].DtInternalEnergy += (uf - u0) / (dt + MIN_REAL_NUMBER); // update gas quantities to be used in cooling function
#if !defined(CRFLUID_EVOLVE_SPECTRUM) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) /* the spectrum and scattering-wave solvers apply the CRs' adiabatic term themselves; otherwise the CRs receive here exactly what the gas gave up, shared between bins by their (gamma-1)*E */
            if(gamma_minus_eCR_tmp > 0) {for(k=0;k<N_CR_PARTICLE_BINS;k++) {CellP[i].DtCosmicRayEnergy[k] += ((GAMMA_COSMICRAY(k)-1.)*CellP[i].CosmicRayEnergyPred[k] / gamma_minus_eCR_tmp) * (u0 - uf) * P[i].Mass / (dt + MIN_REAL_NUMBER);}}
#endif
#endif
#endif
#if defined(COSMIC_RAY_FLUID)
            /* energy transfer from CRs to gas due to the streaming instability (mediated by high-frequency Alfven waves, but they thermalize quickly
                (note this is important; otherwise build up CR 'traps' where the gas piles up and cools but is entirely supported by CRs in outer disks) */
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) // handled in separate solver if explicitly evolving the relevant wave families
            for(k=0;k<N_CR_PARTICLE_BINS;k++) {
                double raw_streamfac = CR_get_streaming_loss_rate_coefficient(i, k, P, CellP);
                if(!isfinite(raw_streamfac)) {raw_streamfac = 0.;}
                /* Only positive streaming losses heat gas; negative values represent CR reacceleration and must not also heat gas.
                   Saturate the linear rate to match exponential CR depletion (-expm1(-rate*dt)/dt) so gas heating never exceeds Ecr. */
                double streamfac = DMAX(0.0, raw_streamfac);
                double heat_rate = streamfac;
                if(dt > 0. && streamfac * dt > 1.e-6) {heat_rate = -expm1(-DMIN(streamfac * dt, 60.)) / dt;}
                CellP[i].DtInternalEnergy += CellP[i].CosmicRayEnergyPred[k] * heat_rate / P[i].Mass; // make sure to divide by mass here to get the correct units since DtInternalEnergy has been converted to specific energy units (while CR energies are absolute)
#if !defined(CRFLUID_EVOLVE_SPECTRUM)
                double cr_loss_rate = cosmicrayfluid_rsol_corrfac(k) * streamfac;
                if(dt > 0. && cr_loss_rate * dt > 1.e-6) {cr_loss_rate = -expm1(-DMIN(cr_loss_rate * dt, 60.)) / dt;}
                CellP[i].DtCosmicRayEnergy[k] -= CellP[i].CosmicRayEnergyPred[k] * cr_loss_rate; // in the multi-bin formalism, save this operation for the CR cooling ops since can involve bin-to-bin transfer of energy
#ifdef TRANSPORT_SUBCYCLE
                CellP[i].DtCosmicRayEnergy_StreamingLoss[k] = -CellP[i].CosmicRayEnergyPred[k] * cr_loss_rate; // the sub-steps recompute the transport part of DtCosmicRayEnergy and add this back
#endif
#endif
            }
#endif
#if defined(MAGNETIC) // only makes sense to include parallel correction below if all these terms enabled //
            /* 'residual' term from parallel scattering of CRs being not-necessarily-in-equilibrium with a two-moment form of the equations */
            double vA_eff=Get_Gas_ion_Alfven_speed_i(i, P, CellP), vol_i=CellP[i].Density*All.cf_a3inv/P[i].Mass, Bmag=0; Vec3<double> bhat = CellP[i].BPred; // define some useful variables
            Bmag = bhat.norm_sq(); // get direction vector for B-field needed below
            if(Bmag>0) {Bmag=sqrt(Bmag); bhat /= Bmag;} // make dimensionless
            if(Bmag>0) {for(k=0;k<N_CR_PARTICLE_BINS;k++) {
                int target_for_cr_betagamma = i; // if this = -1, use the gamma factor at the bin-center for evaluating this, if this = i, use the mean gamma of the bin, weighted by the CR energy -- won't give exactly the same result here
                target_for_cr_betagamma = -1; // the correction terms depend on these being evaluated at their bin-centered locations
                double three_chi = return_cosmic_ray_anisotropic_closure_function_threechi(i,k, CellP);
                double grad_P_dot_B=0, F_dot_B=0, e0_cr=CellP[i].CosmicRayEnergyPred[k]*vol_i, p0_cr=(GAMMA_COSMICRAY(k)-1.)*e0_cr, vA_k=DMIN(DMAX(vA_eff, 0.), CRFLUID_REDUCED_C_CODE(k))*return_CRbin_nuplusminus_asymmetry(i, k, CellP), beta_fac=return_CRbin_beta_factor(target_for_cr_betagamma,k,CellP);
                Vec3<double> gradpcr = CellP[i].Gradients.CosmicRayPressure[k] * (All.cf_a3inv/All.cf_atime);
                grad_P_dot_B = dot(bhat, gradpcr); F_dot_B = dot(bhat, CellP[i].CosmicRayFluxPred[k]) * vol_i;
                if(F_dot_B < 0) {vA_k *= -1;} // needs to have appropriately-matched signage below //
                double gamma_0=return_CRbin_gamma_factor(target_for_cr_betagamma,k,CellP), gamma_fac=gamma_0/(gamma_0-1.); // lorentz factor here, needed in next line, because the loss term here scales with -total- energy, not kinetic energy
                if(beta_fac<0.1) {gamma_fac=2./(beta_fac*beta_fac) -0.5 - 0.125*beta_fac*beta_fac;} // avoid accidental nan
                double scattering_term = 0; // ~1/kappa: zero while no diffusion coefficient exists yet (with CRFLUID_EVOLVE_SCATTERINGWAVES the wave solver sets it, and it has not run before the first force evaluation), i.e. the kappa->infinity limit
                if(CellP[i].CosmicRayDiffusionCoeff[k] > 0) {scattering_term = (gamma_fac*(F_dot_B/cosmicrayfluid_rsol_corrfac(k)) - three_chi*vA_k*(gamma_fac*e0_cr + p0_cr))*(beta_fac*beta_fac)/(3.*CellP[i].CosmicRayDiffusionCoeff[k]);}
                Vec3<double> fcorr = bhat * (grad_P_dot_B + scattering_term) / (CellP[i].Density*All.cf_a3inv); // physical units
                fcorr += (1.-three_chi) * (gradpcr - bhat*grad_P_dot_B) / (CellP[i].Density*All.cf_a3inv); // physical units
                CellP[i].HydroAccel += fcorr; // add correction term back into hydro acceleration terms -- need to check that don't end up with nasty terms for badly-initialized/limited scattering rates above
            }}
#endif
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 1)
            if((CellP[i].DtCREgyNewInjectionFromShocks <= 0) || (CellP[i].DtInternalEnergy <= 0) || (P[i].Mass <= 0)) {CellP[i].DtCREgyNewInjectionFromShocks = 0;} // should never be negative, thats an error from above, or a spurious shock detection if dtinternalenergy summed is negative - don't inject here (additional useful check over kernel)
            if(CellP[i].DtCREgyNewInjectionFromShocks > 0) { // do some checks and adjust the internal energy evolution to ensure total energy conservation now
                double dtThermal = CellP[i].DtInternalEnergy * P[i].Mass; // correct back to total energy units
                CellP[i].DtCREgyNewInjectionFromShocks = DMIN(CellP[i].DtCREgyNewInjectionFromShocks, 0.5*dtThermal); // don't allow more than 1/2 of the total internal energy change to go into CRs (should usually be satisfied but since cr injection pairwise, can be violated if shock not well-resolved and flow is chaotic)
                CellP[i].DtInternalEnergy = (dtThermal - CellP[i].DtCREgyNewInjectionFromShocks) / P[i].Mass; // reset the thermal energy budget appropriately, now total energy will be conserved (just locally shifting from one reservoir to another)
            }
#endif
#endif // COSMIC_RAY_FLUID


#ifdef GALSF_SUBGRID_WINDS
            /* if we have winds, we decouple particles briefly if delaytime>0 */
            if(CellP[i].DelayTime > 0)
            {
                CellP[i].HydroAccel = {};
                CellP[i].DtInternalEnergy = 0; //CellP[i].dInternalEnergy = 0;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2) && defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
                CellP[i].DtInternalEnergy_FromConduction = 0;
#endif
                double windspeed = sqrt(2 * All.WindEnergyFraction * All.FactorSN * All.EgySpecSN / (1 - All.FactorSN) / All.WindEfficiency) * All.Time;
                windspeed *= fac_mu;
                double rkern_c = pow(All.WindFreeTravelDensFac * All.PhysDensThresh / (CellP[i].Density * All.cf_a3inv), (1. / 3.));
                CellP[i].MaxSignalVel = rkern_c * DMAX((2 * windspeed), CellP[i].MaxSignalVel);
            }
#endif


#ifdef BOX_BND_PARTICLES
            /* this flag signals all particles with id=0 are frozen (boundary particles) */
            if(P[i].ID == 0)
            {
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
                CellP[i].DtMass = 0;
                CellP[i].dMass = 0;
                CellP[i].GravWorkTerm = {};
#endif
                CellP[i].DtInternalEnergy = 0;//CellP[i].dInternalEnergy = 0;//manifest-indiv-timestep-debug//
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2) && defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
                CellP[i].DtInternalEnergy_FromConduction = 0;
#endif
                CellP[i].HydroAccel = {};
#ifdef GENERAL_RELATIVITY
                CellP[i].DtEnergy = 0; CellP[i].DtMomentum = {}; CellP[i].DtVolume = 0;
#endif
#ifdef MAGNETIC
                CellP[i].DtB = {};
#ifdef DIVBCLEANING_DEDNER
                CellP[i].DtB_PhiCorr = {};
                CellP[i].DtPhi = 0;
#endif
#endif
#ifdef SPH_BND_BFLD
                CellP[i].B = {};
#endif
            }
#endif

        } // closes P[i].Type==0 check and so closes loop over particles i
    } // for (loop over active particles) //
    } // if (!hydro_force_final_gpu())

    
#ifdef TURB_DRIVING
    add_turb_accel(); // update turbulent driving fields and TurbAccel fields at same time as update HydroAccel, here. With TURB_DRIVING_UPDATE_FORCE_ON_TURBUPDATE a cell's TurbAccel is only recomputed after the driving phases change, as set by TurbDrive_TimeBetweenTurbUpdates; to avoid large errors that must be set by-hand to be << lambda_min / V where V is the typical turbulent velocity and lambda_min is the smallest driven wavelength.
#endif

}




/* this function exists to loop over the hydro variables and do any needed 'pre-processing' before they enter the primary hydro force loop */
void hydro_force_initial_operations_preloop(void)
{
    // Set global factors for comoving integration of hydro //
    fac_mu = 1 / (All.cf_atime); // code_vel * fac_mu = sqrt[code_pressure/code_density] = code_soundspeed //
    fac_vsic_fix = All.cf_hubble_a ; // note also that signal_vel in forms below should be in units of code_soundspeed //
#ifdef MAGNETIC
    fac_magnetic_pressure = 1. / All.cf_atime; // code_Bfield*code_Bfield * fac_magnetic_pressure = code_pressure -- use this to get alfven velocities, etc, as well as comoving units for magnetic integration //
#endif

    if(hydro_force_preloop_gpu()) {return;}

    /* need to zero out all numbers that can be set -EITHER- by an active particle in the domain, or by one of the neighbors we will get sent */
    int i;
#ifdef _OPENMP
    const int preloop_chunk = gizmo_omp_particle_chunk((long long) ActiveParticleList.size());
#pragma omp parallel for schedule(dynamic, preloop_chunk) private(i)
#endif
    for (int _apl = 0; _apl < (int)ActiveParticleList.size(); _apl++)
    {   int i = ActiveParticleList[_apl]; int k = 0; /* thread-private k — same OMP race fix as hydro_final_operations_and_cleanup */
        if(P[i].Type==0)
        {
            CellP[i].MaxSignalVel = MIN_REAL_NUMBER;
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
            CellP[i].CBE_MaxSignalVel = 0;
#ifdef CBE_INTEGRATOR_DUST
            CellP[i].CBE_GrainNumber_dt = 0;
#ifdef GRAIN_EVOLUTION
            for(int s=0;s<GRAIN_NUM_SPECIES;s++) CellP[i].CBE_DustSpeciesMass_dt[s]=0;
#endif
#endif
            for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) {
                CellP[i].CBE_basis_out_mass_dt[kb] = 0;
                for(int km = 0; km < CBE_INTEGRATOR_NMOMENTS; km++)
                    CellP[i].CBE_basis_moments_dt[kb][km] = 0;
            }
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
            for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++) CellP[i].CBE_Rad_moments_dt[kf][kb][km]=0;
#ifdef RT_INFRARED
            for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) CellP[i].CBE_Rad_IR_S_dt[kb]=0;
#endif
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
            {   /* the face fluxes must see the evolved non-ideal field relaxed toward the current from THIS step's gradients, as the
                   standard solver uses them: the drift predicted it with the previous step's gradients, which lags the non-ideal
                   EMF one step behind the ideal one. Re-predict it from the kicked value over the second half-step with the fresh
                   gradients -- the same update the second half-step kick then applies to the kicked value. */
                integertime ti_step = P[i].integertime_step();
                double dt_second_half = (ti_step - ti_step/2) * unit_integertime_in_physical(i, P);
                CellP[i].NonIdealMHDFluxPred = CellP[i].NonIdealMHDFlux;
                nonideal_mhd_flux_update_driftkick(i, dt_second_half, 1, P, CellP);
            }
#endif
#ifdef OUTPUT_SHOCK_MACH_NUMBER
            CellP[i].ShockMachNumber = 0;
#endif
#ifdef ENERGY_ENTROPY_SWITCH_IS_ACTIVE
            CellP[i].MaxKineticEnergyNgb = MIN_REAL_NUMBER;
#endif
            CellP[i].DtInternalEnergy = 0; //CellP[i].dInternalEnergy = 0;//manifest-indiv-timestep-debug//
#if defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
            CellP[i].DtInternalEnergy_FromConduction = 0;
#endif
            CellP[i].HydroAccel = {};
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            CellP[i].DtMass = 0; CellP[i].dMass = 0; CellP[i].GravWorkTerm = {};
#endif
#ifdef GENERAL_RELATIVITY
            CellP[i].DtVolume = 0; CellP[i].DtMomentum = {}; CellP[i].DtEnergy = 0;
#endif
#if defined(EOS_ELASTIC) && defined(EOS_TYPES_DEFAULTGAS_AND_SOLIDS)
            CellP[i].ElasticImpedanceNeighbour = 0; /* set again by this force evaluation; an inactive cell keeps its value */
#endif
#if defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME))
            for(k=0;k<NUM_METAL_SPECIES;k++) {CellP[i].Dyield[k] = 0;}
#endif
#if defined(RT_SOLVER_EXPLICIT)
#if defined(RT_EVOLVE_ENERGY)
            for(k=0;k<N_RT_FREQ_BINS;k++) {CellP[i].Dt_Rad_E_gamma[k] = 0;}
#if defined(TRANSPORT_SUBCYCLE) && defined(RT_RAD_PRESSURE_FORCES) /* the work array exists only with radiation pressure */
            for(k=0;k<N_RT_FREQ_BINS;k++) {CellP[i].Dt_Rad_E_gamma_Work[k] = 0;}
#endif
#endif
#if defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
            for(k=0;k<N_RT_FREQ_BINS;k++) {CellP[i].Dt_Rad_Flux[k] = {};}
#endif
#if defined(RT_INFRARED)
            CellP[i].Dt_Rad_E_gamma_T_weighted_IR = 0;
#endif
#if defined(RT_EVOLVE_INTENSITIES)
            for(k=0;k<N_RT_FREQ_BINS;k++) {int k_dir; for(k_dir=0;k_dir<N_RT_INTENSITY_BINS;k_dir++) {CellP[i].Dt_Rad_Intensity[k][k_dir] = 0;}}
#endif
#endif
#ifdef MAGNETIC
            CellP[i].divB = 0; CellP[i].Face_Area = {};
#ifdef DIVBCLEANING_DEDNER
            CellP[i].DtB_PhiCorr = {};
#endif
#ifndef HYDRO_SPH
            CellP[i].DtB = {};
#ifdef DIVBCLEANING_DEDNER
            CellP[i].DtPhi = 0;
#endif
#endif
#endif // magnetic //
#ifdef COSMIC_RAY_FLUID
            CellP[i].Face_DivVel_ForAdOps = 0;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 1)
            CellP[i].DtCREgyNewInjectionFromShocks = 0;
#endif
            for(k=0;k<N_CR_PARTICLE_BINS;k++)
            {
                CellP[i].DtCosmicRayEnergy[k] = 0;
#if defined(TRANSPORT_SUBCYCLE) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && !defined(CRFLUID_EVOLVE_SPECTRUM)
                CellP[i].DtCosmicRayEnergy_StreamingLoss[k] = 0;
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
                CellP[i].DtCosmicRay_Number_in_Bin[k] = 0;
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                int kAlf; for(kAlf=0;kAlf<2;kAlf++) {CellP[i].DtCosmicRayAlfvenEnergy[k][kAlf] = 0;}
#endif
            }
#endif
            P[i].wakeup = 0;
        }
    } // for (_apl over ActiveParticleList) //
}





/* --------------------------------------------------------------------------------- */
/* hydro_force() retired from this file in hydro corridor commit 8 (closes the
 * corridor — HydroForceSpec). The new toplevel + the host out2particle_hydra
 * scatter both live in hydro/hydro_force_loop.cc. Dispatch goes through
 * run_neighbor_loop<HydroForceSpec>(args). */
/* --------------------------------------------------------------------------------- */
