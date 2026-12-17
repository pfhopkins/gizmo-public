#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <algorithm>
#include <new>
#include <vector>
#include "../declarations/gpu_rng.h"
#include "../system/eigen_symmetric.h"
#include "../declarations/allvars.h"
#include "../declarations/multifluid_helpers.h"
#include "../core/proto.h"
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
#include "single_star_imf.h"
#include "single_star_sf_event.h"
#endif
#if defined(SINK_FOLLOW_ACCRETED_ANGMOM)
static constexpr uint64_t NEW_SINK_SPIN_RNG_SALT = gizmo_loop_rng_salt("new_sink_spin"); /* the spin direction of a sink made here */
#endif
static constexpr uint64_t SINK_SEED_MASS_RNG_SALT = gizmo_loop_rng_salt("sink_seed_mass"); /* also drawn under this name in fof.cc */
#include "../core/wakeup_sidecar.h"
#include "../mesh/kernel.h"
#include "../mesh/mode_b_local_walker.h"
#define GRAVTREE_SOURCE_HOST_OWNER_TU  /* expose the source-helper core bodies (host-inline) for the wrappers below */
#include "stellar_evolution_functions.h"
#undef GRAVTREE_SOURCE_HOST_OWNER_TU

/*!
 *  routines for star formation in cosmological/galaxy/single-star/black hole simulations
 */
/*!
 * This file is largely written by Phil Hopkins for GIZMO.
 *   It was based on a similar file in GADGET3 by Volker Springel,
 *   but the physical modules for star formation and feedback have been
 *   replaced, and the algorithm is almost entirely new to GIZMO. Many additional modules
 *   added since, with major contributions from Mike Grudic.
 */


#ifdef GALSF // top-level switch for compiling the routines below //


#if defined(GALSF_SFR_IMF_VARIATION) || defined(GALSF_SFR_IMF_SAMPLING)
/* function to determine what the IMF of a new star particle will be, based
    on the gas properties of the particle out of which it forms */
void assign_imf_properties_from_starforming_gas(int i, int i_star)
{
#ifdef GALSF_SFR_IMF_VARIATION
    double h = P[i].Get_Particle_Size() * All.cf_atime;
    double cs = CellP[i].effective_soundspeed() ; // actual sound speed in the simulation: might be unphysically high for SF conditions!
    cs = 0.2 / UNIT_VEL_IN_KMS; // set to a minimum cooling temperature, for the actual star-forming conditions. for now, just use a constant //
    double dv2_abs = 0; /* calculate local velocity dispersion (including hubble-flow correction) in physical units */
    // squared norm of the trace-free symmetric [shear] component of the velocity gradient tensor //
    dv2_abs = ((1./2.)*((CellP[i].Gradients.Velocity[1][0]+CellP[i].Gradients.Velocity[0][1])*(CellP[i].Gradients.Velocity[1][0]+CellP[i].Gradients.Velocity[0][1]) +
                        (CellP[i].Gradients.Velocity[2][0]+CellP[i].Gradients.Velocity[0][2])*(CellP[i].Gradients.Velocity[2][0]+CellP[i].Gradients.Velocity[0][2]) +
                        (CellP[i].Gradients.Velocity[2][1]+CellP[i].Gradients.Velocity[1][2])*(CellP[i].Gradients.Velocity[2][1]+CellP[i].Gradients.Velocity[1][2])) +
               (2./3.)*((CellP[i].Gradients.Velocity[0][0]*CellP[i].Gradients.Velocity[0][0] +
                         CellP[i].Gradients.Velocity[1][1]*CellP[i].Gradients.Velocity[1][1] +
                         CellP[i].Gradients.Velocity[2][2]*CellP[i].Gradients.Velocity[2][2]) -
                        (CellP[i].Gradients.Velocity[1][1]*CellP[i].Gradients.Velocity[2][2] +
                         CellP[i].Gradients.Velocity[0][0]*CellP[i].Gradients.Velocity[1][1] +
                         CellP[i].Gradients.Velocity[0][0]*CellP[i].Gradients.Velocity[2][2]))) * All.cf_a2inv*All.cf_a2inv;
    double M_sonic = cs*cs*cs*cs / (All.G * dv2_abs * h) * UNIT_MASS_IN_SOLAR; // sonic mass in solar units //
    P[i_star].IMF_Mturnover = DMAX(0.01,DMIN(M_sonic,100.));
    P[i_star].IMF_Mturnover = 2.0; // 'normal' IMF in our definitions


    /* now we need to record all the properties we care to save about the star-forming gas, for the sake of later use: */
    int j,k;
    double NH = evaluate_NH_from_GradRho(P[i].GradRho,P[i].KernelRadius,CellP[i].Density,P[i].NumNgb,1,i);
    double dv2abs_tot = 0; /* calculate complete velocity dispersion (including hubble-flow correction) in physical units */
    for(j=0;j<3;j++)
    {
        for(k=0;k<3;k++)
        {
            double vt = CellP[i].Gradients.Velocity[j][k]*All.cf_a2inv; /* physical velocity gradient */
            if(All.ComovingIntegrationOn) {if(j==k) {vt += All.cf_hubble_a;}} /* add hubble-flow correction */
            dv2abs_tot += vt*vt;
        }
    }
    Vec3<MyDouble> acc_vec = P[i].GravAccel;
#ifdef PMGRID
    acc_vec += P[i].GravPM;
#endif
    acc_vec *= All.cf_a2inv;
    double acc = acc_vec.norm_sq();
    double vel = CellP[i].VelPred.norm_sq();
    double b_mag = 0;
#ifdef MAGNETIC
    double gizmo2gauss_2 = UNIT_B_IN_GAUSS*UNIT_B_IN_GAUSS;
    b_mag = CellP[i].Bfield().norm_sq() * gizmo2gauss_2;
#endif
    double rad_flux_uv = 1;
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
    rad_flux_uv = CellP[i].Rad_Flux_UV;
#endif
    double cr_energy_density = 0;
#ifdef COSMIC_RAY_FLUID
    int k_CRegy; for(k_CRegy=0;k_CRegy<N_CR_PARTICLE_BINS;k_CRegy++) {cr_energy_density += CellP[i].CosmicRayEnergyPred[k_CRegy] * CellP[i].Density * All.cf_a3inv / P[i].Mass;}
#endif
#ifdef SINGLE_STAR_SINK_DYNAMICS
    P[i_star].IMF_FormProps[0] = P[i].Min_Distance_to_Sink; // min distance to nearest sink particle
#else
    P[i_star].IMF_FormProps[0] = P[i].IMF_Mturnover; // IMF turnover mass as defined above
#endif
    P[i_star].IMF_FormProps[1] = CellP[i].Density * All.cf_a3inv; // density
    P[i_star].IMF_FormProps[2] = CellP[i].InternalEnergyPred; // thermal internal energy (use to calculate temperature)
    P[i_star].IMF_FormProps[3] = CellP[i].effective_soundspeed() ; // sound speed (not trivially related to temperature if CRs, etc included)
    P[i_star].IMF_FormProps[4] = sqrt(dv2_abs); // shear velocity gradient (norm of shear gradient tensor)
    P[i_star].IMF_FormProps[5] = h; // particle length/size (inter-particle spacing)
    P[i_star].IMF_FormProps[6] = NH; // local gas surface density (our usual estimator) in the cloud where the particle formed
    P[i_star].IMF_FormProps[7] = sqrt(dv2abs_tot) * h; // total rms/turbulent velocity dispersion
    P[i_star].IMF_FormProps[8] = sqrt(acc); // gravitational acceleration
    P[i_star].IMF_FormProps[9] = sqrt(vel); // total velocity (use with acceleration to estimate shear omega, etc)
    P[i_star].IMF_FormProps[10] = sqrt(b_mag) * All.cf_a2inv; // magnetic field strength |B|
    P[i_star].IMF_FormProps[11] = rad_flux_uv; // incident UV flux normalized to MW 'canonical' (Habing) field value
    P[i_star].IMF_FormProps[12] = cr_energy_density; // cosmic ray energy density (if CRs are enabled)

#endif

#ifdef GALSF_SFR_IMF_SAMPLING
    double mu = 0.0115 * P[i].Mass * UNIT_MASS_IN_SOLAR; // 1 O-star per 100 Msun [more exactly calculated here as number of stars per solar mass with mass > 8 Msun, from our adopted Kroupa IMF from 0.01-100 Msun]
    static constexpr uint64_t MASSIVE_STAR_COUNT_RNG_SALT = gizmo_loop_rng_salt("massive_star_count_at_formation");
    unsigned int kk = (unsigned int)gizmo_gpu_rand_poisson(particle_event_rng_key(i), gizmo_rng_event_counter(MASSIVE_STAR_COUNT_RNG_SALT, (uint64_t)All.Ti_Current, 0), mu);
    P[i_star].IMF_NumMassiveStars = (double)kk;
#ifdef GALSF_SFR_IMF_SAMPLING_DISTRIBUTE_SF
    P[i_star].IMF_NumMassiveStars = 0; // set to zero, these will increase with time now
    P[i_star].IMF_WeightedMeanStellarFormationTime = All.Time; // set to the code value the same as the normal StellarAge parameter at this time
    P[i_star].TimeDistribOfStarFormation = (GALSF_SFR_IMF_SAMPLING_DISTRIBUTE_SF) * 0.54 / sqrt(All.G * CellP[i].Density * All.cf_a3inv); // distribute over the specified number of free-fall times
#endif
#endif
}
#endif



/* return the stellar age in Gyr for a given labeled age, needed throughout for stellar feedback.
   body in stellar_evolution_functions.h (single source for host + device) */
double evaluate_stellar_age_Gyr(long i)
{
    return evaluate_stellar_age_Gyr_core(i, P);
}



/* simple routine to determine density thresholds and other common units for SF routines */
void set_units_sfr(void)
{
    All.OverDensThresh = All.CritOverDensity * All.OmegaBaryon * 3 * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits / (8 * M_PI * All.G);
    All.PhysDensThresh = All.CritPhysDensity / UNIT_DENSITY_IN_NHCGS;
#ifdef GALSF_EFFECTIVE_EQS
    All.EgySpecCold = All.TempClouds / ((4 / (1 + 3 * HYDROGEN_MASSFRAC)) * (GAMMA_DEFAULT-1) * U_TO_TEMP_UNITS); /* note: assuming fully-neutral atomic H+He primordial mixture */
    All.EgySpecSN = All.TempSupernova / ((4 / (8 - 5 * (1 - HYDROGEN_MASSFRAC))) * (GAMMA_DEFAULT-1) * U_TO_TEMP_UNITS); /* note: assuming fully-ionized H+He primordial mixture */
#endif
}



/* function which takes properties of a gas particle 'i' and returns probability of its turning into a sink seed particle */
double return_probability_of_this_forming_sink_from_seed_model(int i)
{
    double p=0;
#ifdef SINK_SEED_FROM_LOCALGAS
    double Z_threshold_solar = 0.01, surfacedensity_threshold_cgs = 1.0; /* metallicity below which, and density above which, seed BH formation is efficient */
    /* note surface dens in g/cm^2; threshold for bound cluster formation in our experiments is ~0.2-2 g/cm^2 (10^3 - 10^4 M_sun/pc^2) */
    if(All.ComovingIntegrationOn) {if(All.Time > 1/(1+All.SeedSinkMinRedshift)) {return 0;}} /* outside allowed redshift */
    if(CellP[i].Density*All.cf_a3inv < All.PhysDensThresh) {return 0;} /* must be above SF density threshold */
    double Z_in_solar = P[i].Metallicity[0]/All.SolarAbundances[0], surfacedensity = MIN_REAL_NUMBER;
    /* now calculate probability of forming a sink seed particle */
    p = P[i].Mass / All.SeedSinkPerUnitMass; /* probability of forming a seed per unit mass [in code units] */
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
    double Rcrit = ForceSoftening_KernelRadius(i); /* search radius of interest (note for adaptive softenings this will self-consistently take the kernel search radius of interest) */
    Z_threshold_solar = 0.1; /* based on Linhao's paper, we need to allow formation at somewhat higher metallicity or we tail to get BHs in the central density concentrations when they form */
    Rcrit = DMAX( Rcrit , 0.1/(UNIT_LENGTH_IN_KPC*All.cf_atime)); /* set a baseline Rcrit_min, otherwise we get statistics that are very noisy */
#if defined(SINK_CALC_DISTANCES) && !defined(SPECIAL_POINT_MOTION)
    if(P[i].Min_Distance_to_Sink < 10.*Rcrit) {return 0;} /* don't allow formation if there is already a sink nearby, akin to SF sink rules */
#endif
    surfacedensity = P[i].MencInRcrit / (M_PI*Rcrit*Rcrit) * UNIT_SURFDEN_IN_CGS * All.cf_a2inv; /* this is the -total- mass density inside the critical kernel radius Rcrit, evaluated within the tree walk */
    double Z_u = Z_in_solar/Z_threshold_solar, S_u = surfacedensity / surfacedensity_threshold_cgs;
    if(!isfinite(Z_u) || !isfinite(S_u) || (S_u < 0.01)) {return 0;}
    if(S_u < 3.5) {p *= 1 - exp(-S_u*S_u);} // quadratic cutoff at low densities: probability drops as S^(2), saturates at 1
    p /= 1 + Z_u + 0.5*Z_u*Z_u; // quadratic expansion of exponential cutoff: probability drops as Z^(-2) rather than exp(-Z), saturates at 1
#else
    surfacedensity = evaluate_NH_from_GradRho(P[i].GradRho,P[i].KernelRadius,CellP[i].Density,P[i].NumNgb,1,i) * UNIT_SURFDEN_IN_CGS; /* this gives the Sobolev-estimated column density of -gas- alone */
    if(surfacedensity>0.1*surfacedensity_threshold_cgs) {p *= (1-exp(-surfacedensity/surfacedensity_threshold_cgs)) * exp(-Z_in_solar/Z_threshold_solar);} else {p=0;} /* apply threshold metallicity and density cutoff */
#endif
#endif
    if(p > 12.) {p=1;} else {if(p > 1.e-4) {p=1-exp(-p);}}
    return p;
}



#ifdef GALSF_RESOLVEDISM_SF_CRITERION
/* 1 if cell i may form single stars at all: asked by the rate below and by the instant cutoff, which overrides only the Jeans test and the rate */
static int single_star_sf_cell_allowed(int i)
{
#ifdef GALSF_RESOLVEDISM_SF_CONVERGING_FLOW_ONLY
    if(P[i].Particle_DivVel * All.cf_a2inv + (All.ComovingIntegrationOn ? 3 * All.cf_hubble_a : 0) >= 0) {return 0;} /* physical flow (Hubble flow included) diverging or static: no SF */
#endif
    return 1;
}

/* 1 if cell i is above the hydrogen density nHcutoffSF and may form stars: it forms its star(s) in this step, also during a cool-down */
static int single_star_sf_above_cutoff(int i)
{
#ifdef GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF
    return (CellP[i].Density * All.cf_a3inv * UNIT_DENSITY_IN_CGS * HYDROGEN_MASSFRAC / PROTONMASS_CGS > All.nHcutoffSF) && single_star_sf_cell_allowed(i);
#else
    (void)i; return 0;
#endif
}
#endif

/* Routine to actually determine the SFR assigned to an individual gas particle at each time. i is the index. mode is normal [0] or for snapshot output [1], where the latter is included to make sure certain flags dont give misleading outputs */
double get_starformation_rate(int i, int mode)
{
    double rateOfSF,tsfr,y; y=0; int flag=1, j, k; /* flag to proceed to SFR calc */
    if(P[i].Mass <= 0 || CellP[i].Density <= 0) {flag=0;} /* zero-mass elements [for deletion] not eligible for SF */
#ifdef GALSF_SUBGRID_WINDS
    if(CellP[i].DelayTime > 0) {flag=0;} /* 'decoupled' wind elements not eligible for SF */
#endif
#ifdef SINK_WIND_SPAWN
    if(P[i].ID == All.SpawnedWindCellID) {flag=0;} /* spawned hyper-resolution elements not eligible for SF */
#endif
    if(All.ComovingIntegrationOn && CellP[i].Density < All.OverDensThresh) {flag=0;} /* below overdensity threshold required for SF */
    if(CellP[i].Density*All.cf_a3inv < All.PhysDensThresh) {flag=0;} /* below physical density threshold */
#if defined(GALSF_SFR_VIRIAL_CRITERION_TIMEAVERAGED) && (GALSF_SFR_VIRIAL_SCALING <= 0)
    if(flag==0 && mode==0) {CellP[i].AlphaVirial_SF_TimeSmoothed=0;} /* for time-smoothed virial param, reset to nil if fall below threshold (not when only evaluating the rate for output) */
#endif
    tsfr = sqrt(All.PhysDensThresh / (CellP[i].Density * All.cf_a3inv)) * All.MaxSfrTimescale; /* set default SFR timescale to scale appropriately with the gas dynamical time */
    rateOfSF = P[i].Mass / tsfr; /* 'normal' sfr from density law above */
    if(tsfr<=0 || rateOfSF<=0 || flag==0) {return 0;} /* nonsense here, return 0 */
#ifdef GALSF_RESOLVEDISM_SF_CRITERION /* single stars: Jeans mass below FacSfThreshMJ x N_ngb x m */
#ifdef HYDRO_MULTIFLUID_DM
    if(P[i].FluidType != FLUID_DM) /* dark fluid forms no single stars and keeps the ordinary rate */
#endif
    {
        if(!single_star_sf_cell_allowed(i)) {return 0;}
        double rho_phys = CellP[i].Density * All.cf_a3inv, cs = CellP[i].effective_soundspeed(); /* physical, from the cell's total pressure: thermal, plus cosmic rays and radiation where their modules add to it; no magnetic term */
        double MJ = 2.9155697 * cs*cs*cs / (pow(All.G, 1.5) * sqrt(rho_phys)); /* pi^(5/2)/6 c_s^3 / (G^(3/2) rho^(1/2)) */
        if(MJ >= All.FacSfThreshMJ * All.DesNumNgb * P[i].Mass) {return 0;}
        return rateOfSF;
    }
#endif
    
#if defined(SINGLE_STAR_SINK_DYNAMICS) && defined(SINGLE_STAR_SINK_FORMATION)
    int cell_can_be_singlestar = is_particle_single_star_eligible(i); // call function to determine if we're actually eligible to be a true single-star element
#endif

#ifdef GALSF_EFFECTIVE_EQS /* do the SFR calc for the Springel-Hernquist EOS, before any 'fancy' sf criteria, when above-threshold, or else risk incorrect entropies */
    double factorEVP = pow(CellP[i].Density * All.cf_a3inv / All.PhysDensThresh, -0.8) * All.FactorEVP; /* evaporation factor */
    double egyhot = All.EgySpecSN / (1 + factorEVP) + All.EgySpecCold; /* specific energy of hot [volume-filling] phase gas */
    double ne_in = CellP[i].Ne, ne_out = ne_in; /* free electron fraction */
    double tcool = GetCoolingTime(egyhot, CellP[i].Density * All.cf_a3inv, ne_in, &ne_out, i, P, CellP); /* cooling time of two-phase mix */
    y = tsfr / tcool * egyhot / (All.FactorSN * All.EgySpecSN - (1 - All.FactorSN) * All.EgySpecCold); /* parameter */
    double cloudmass_fraction = (1 + 1 / (2 * y) - sqrt(1 / y + 1 / (4 * y * y))); /* quasi-equilibrium mass in cold phase */
    rateOfSF = (1 - All.FactorSN) * cloudmass_fraction * P[i].Mass / tsfr; /* SFR given by cold mass (less SNe-entrainment fraction) divided by tSFR */
    update_internalenergy_for_galsf_effective_eos(i,tcool,tsfr,cloudmass_fraction,rateOfSF); /* updates entropies for the effective equation-of-state */
#endif

    int exceeds_force_softening_threshold; exceeds_force_softening_threshold = 0; /* flag that notes if the density is so high such that gravity is non-Keplerian [inside of smallest force-softening limits] */
#if (SINGLE_STAR_SINK_FORMATION & 1024)
    if(DMIN(P[i].KernelRadius, 2.*P[i].Get_Particle_Size()) <= DMAX(All.MinKernelRadius, 2.*All.ForceSoftening[0])) {exceeds_force_softening_threshold=1;}
    if(mode == 0) {if(exceeds_force_softening_threshold) {return 10. * rateOfSF;}}
#endif

    /* compute various velocity-gradient terms which are potentially used in the various criteria below */
    double dv2abs=0, dv2abs_0=0, divv=0, gradv[9]={0}, cs_eff=0, vA=0, v_fast=0; /* calculate local velocity dispersion (including hubble-flow correction) in physical units */
    cs_eff=CellP[i].thermal_soundspeed(); vA=CellP[i].Alfven_speed(); /* specifically get the -isothermal- soundspeed and Alfven speed  (since we're doing a local Jeans analysis using these terms) [dont include terms like radiation pressure or cosmic ray pressure in the relevant speeds here] */
    v_fast=sqrt(cs_eff*cs_eff + vA*vA); /* calculate fast magnetosonic speed for use below */
    for(j=0;j<3;j++) {
        for(k=0;k<3;k++) {
            double vt = CellP[i].Gradients.Velocity[j][k]*All.cf_a2inv; /* physical velocity gradient */
            if(All.ComovingIntegrationOn) {if(j==k) {vt += All.cf_hubble_a;}} /* add hubble-flow correction */
            gradv[3*j + k]=vt; dv2abs+=vt*vt; if(j==k) {divv+=vt;} // save for possible use below
        }}
    dv2abs_0=dv2abs; // save for possible use below
#if defined(SINGLE_STAR_SINK_DYNAMICS) && defined(SINGLE_STAR_SINK_FORMATION) && defined(SINK_OPACITY_LIMIT_THERMODYNAMICS) // if we have to deal with optically-thick thermo
    double nHcgs = HYDROGEN_MASSFRAC * (CellP[i].Density*All.cf_a3inv*UNIT_DENSITY_IN_NHCGS);
    if(nHcgs > 1e13) {v_fast = DMIN(v_fast, 0.2/UNIT_VEL_IN_KMS);} // limiter to permit sink formation in simulations that really resolve the opacity limit and bog down when an optically-thick core forms. Modify this if you want to follow first collapse more/less - scale as c_s ~ n^(1/5)
#endif

#if defined(GALSF_SFR_VIRIAL_SCALING) /* apply standard virial-parameter criteria here. note that our definition of virial parameter here is ratio of [Kinetic+Internal Energy]/|Gravitational Energy| -- so <1=bound, >1=unbound, 1/2=bound-and-virialized, etc. */
    double v_eff_touse = v_fast;
#if defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
    v_eff_touse = cs_eff;
#endif
    double k_cs = 1. * v_eff_touse / (P[i].Get_Particle_Size()*All.cf_atime), alpha_crit; alpha_crit = 1.0; /* effective wavenumber for thermal+B-field+CR+whatever internal energy support, and threshold virial parameter */
#if defined(SINGLE_STAR_SINK_DYNAMICS) & !defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
    if(cell_can_be_singlestar) {k_cs *= M_PI;} // use a stricter version here, because the relevant pre-factor depends on whether we expect Jeans collapse at the thermal limit to be resolved or un-resolved
#endif
#if (GALSF_SFR_VIRIAL_SCALING >= 0)
    if(divv < 0) {dv2abs -= divv*divv/3.;} // this is mathematically identical to taking the Frobenius norm of the divergence-free (trace-free) part of the shear tensor instead of the whole tensor. when using the stricter criterion, if the gas is in inflow (divv<0), don't want to count the inflow motion itself against the virial criterion, since this could if close to free-fall artificially bias us against recognizing real star formation
#endif
    double Mach_eff_2=0, cs2_contrib=2.*k_cs*k_cs; Mach_eff_2=dv2abs/cs2_contrib; dv2abs+=2.*k_cs*k_cs; // account for thermal+magnetic pressure with standard Jeans criterion (k^2*cs^2 vs 4pi*G*rho) //
    double alpha_vir = dv2abs / (8.*M_PI * All.G * CellP[i].Density * All.cf_a3inv); // coefficient comes from different density profiles, assuming a constant velocity gradient tensor: 22.6=constant-density cube, 8pi[approximate]=constant-density sphere, e.g. rho~exp(-r^n) n={4,8,16,32,64}->{17.1,22.1,24.1,24.9,25.1,25.15} [approaches uniform-density sphere as n->infinity]
#if defined(GALSF_SFR_VIRIAL_CRITERION_TIMEAVERAGED) /* compute and prepare to use our time-rolling average virial criterion */
    double dtime = get_particle_timestep_in_physical(i, P); /* the physical time-step */
    double alpha_0=1./(1.+alpha_vir), dtau=DMIN(1.,DMAX(0.,exp(-(DMIN(DMAX(8.*dtime/tsfr,0.),20.))))); /* dimensionless units for below */
    double alpha_smoothed = DMIN(DMAX(CellP[i].AlphaVirial_SF_TimeSmoothed * dtau + alpha_0 * (1.-dtau) , 1.e-10), 1.); /* rolling time-averaged virial parameter */
    if(mode == 0) {CellP[i].AlphaVirial_SF_TimeSmoothed = alpha_smoothed;} /* the stored average advances once per timestep, not when only evaluating the rate for output */
    alpha_vir = 1./alpha_smoothed - 1.; /* use the rolling average below */
#endif
    if(exceeds_force_softening_threshold) {alpha_vir /= 10.;} /* account for gravitational softening effects here, making this threshold less steep */
#if (GALSF_SFR_VIRIAL_SCALING == -1)
    if((alpha_vir>alpha_crit) && (CellP[i].Density*All.cf_a3inv<100.*All.PhysDensThresh)) {rateOfSF *= 0.0015;} /* PFH: note the 100x threshold limit here is an arbitrary choice currently set -by hand- to prevent runaway densities from this prescription! */
#endif
#if (GALSF_SFR_VIRIAL_SCALING == 0)
    if(alpha_vir>alpha_crit) {rateOfSF=0;} /* simple 'hard' threshold here */
#endif
#if (GALSF_SFR_VIRIAL_SCALING == 1)
    rateOfSF *= exp(-1.4 * DMIN(DMIN(DMAX(sqrt(DMAX(MIN_REAL_NUMBER,alpha_vir)), 1.e-4), 1.e10),22.)); /* continuous cutoff of rateOfSF with increasing virial parameter as ~exp[-1.4*sqrt(alpha_vir)], following fitting function from Padoan 2012 [limit the values of sqrt(alpha_vir) here since we'll take an exponential so don't want a nan] */
#endif
#if (GALSF_SFR_VIRIAL_SCALING == 2)
    Mach_eff_2 = DMIN(DMAX(1.e-5, Mach_eff_2/3.), 1.e4); if(!isfinite(Mach_eff_2)) {Mach_eff_2=1.e4;}
    double S_ln=log(1.+Mach_eff_2/4.), S_crit=log(alpha_vir*(1.+2.*Mach_eff_2*Mach_eff_2/(1.+Mach_eff_2*Mach_eff_2))); // Mach_eff_2 is determined by the ratio of the kinetic to the thermal terms in the virial parameter, corrected to the 1D dispersion here
    rateOfSF *= 0.5 * exp(3.*S_ln/8.) * (1. + erf((S_ln-S_crit)/sqrt(2.*S_ln))); // multi-free-fall model, as in e.g. Federrath+Klessen 2012/2013 ApJ 761,156; 763,51 (similar to that implemented in e.g. Kretschmer+Teyssier 2020), based on the analytic models in Hopkins MNRAS 2013, 430 1653, with correct virial parameter [K+T used a definition which gives the wrong value for thermally-supported clouds]
#endif
#if (GALSF_SFR_VIRIAL_SCALING == 3)
    if(alpha_vir>alpha_crit) {rateOfSF *= 0.01;} /* Krumholz-McKee type model where assumed to be always 1% even above threshold */
#endif
#endif // virial sf criteria/scaling block

#if (SINGLE_STAR_SINK_FORMATION & 256) /* scale SFR to fraction of 'molecular' gas in cell */
    double ne=1, nh0=0, nhp=0, temperature, mu_meanwt=1, rho=CellP[i].Density*All.cf_a3inv, u0=CellP[i].InternalEnergyPred; // pull various known thermal properties, prepare to extract others //
    temperature = ThermalProperties(u0, rho, i, &mu_meanwt, &ne, &nh0, &nhp, P, CellP); // get thermodynamic properties, like neutral fraction, temperature, etc, that we will use below //
    rateOfSF *= Get_Gas_Molecular_Mass_Fraction(i, temperature, nh0, ne, 0., P, CellP);
#endif

#if (SINGLE_STAR_SINK_FORMATION & 2) /* restrict to convergent flows */
#if defined(SINGLE_STAR_SINK_DYNAMICS)
    if(divv >= 0) {rateOfSF=0;} /* diverging flow, no SF [simplest version of this] */
#else
    if(divv < 0) { // here need to more carefully account for the fact that we are not trying to capture laminar collapse, but whether a patch should or should not -fragment-
        /* double t_compression = -1./divv; if(t_compression < tsfr) {rateOfSF *= tsfr/t_compression;} // if you are collapsing or being externally compressed faster than the local dynamical time, allow SF to characteristically follow -that- timescale, to prevent runaway densities from appearing spuriously (will have no effect in single star runs since sf is deterministic and this normalization is set to infinity at the end) */
    } else {
        double dv_turb_est = sqrt(DMAX(dv2abs_0 - divv*divv/3., MIN_REAL_NUMBER)); // magnitude of Frobenius norm of the trace-free shear tensor. if we had perfectly isotropic turbulence, the rms value of this would be ~sqrt(8)*q, where q = <|dvi/dxj|^2>^(1/2). meanwhile the rms value of the divergence would be ~sqrt[3]*x, or ~sqrt[3/8]~0.6 times this value. so this gives us a reasonable guess of when divv is smaller than we would expect of rms fluctuations in an isotropic turbulent random field.
        if(P[i].Particle_DivVel>0 && 1./divv<tsfr && divv > 0.3*dv_turb_est) {rateOfSF=0;} // take a threshold which is ~(1/2) of the rms, corresponding to divergence being ~1% (0.2) or 3% (0.3) of the contribution to the Frobenius norm above: very low threshold to consider this, could easily raise it. also check against noise by confirming that the P[i].Particle_DivVel variable has the same sign. And require that the characteristic timescale for the velocity divergence to influence the density field is actually shorter than the gravitational collapse timescale.
    }
#endif
#endif

#if (SINGLE_STAR_SINK_FORMATION & 128) /* check that the velocity gradient is negative-definite, ie. converging along all principal axes, which is much stricter than div v < 0 */
    for(j=0;j<3;j++){ // symmetrize the velocity gradient
      for(k=0;k<j;k++){double temp = gradv[3*j + k]; gradv[3*j + k] = 0.5*(gradv[3*j + k] + gradv[3*k + j]); gradv[3*k + j] = 0.5*(temp + gradv[3*k + j]);}}
    {double eval1[3]={0}; eigen_symmetric_values(gradv, eval1, 3);
    if(exceeds_force_softening_threshold==0) {for(k=0;k<3;k++) if(eval1[k] >= 0) {rateOfSF=0;}}}
#endif

#if (SINGLE_STAR_SINK_FORMATION & 64) /* check if Jeans mass is low enough for conceivable formation of 'stars' */
    double cs_touse=cs_eff, MJ_crit=DMAX(DMIN(1.e6, 1.*P[i].Mass*UNIT_MASS_IN_SOLAR), 100.); /* for galaxy-scale SF, default to large ~1000 Msun threshold */
    if(exceeds_force_softening_threshold) {MJ_crit = DMAX(1.e6 , 100.*P[i].Mass*UNIT_MASS_IN_SOLAR);}
#if defined(SINGLE_STAR_SINK_DYNAMICS) && defined(SINGLE_STAR_SINK_FORMATION)
    if(cell_can_be_singlestar) {cs_touse=v_fast; MJ_crit=DMIN(1.e4, DMAX(1.e-3 , 100.*P[i].Mass*UNIT_MASS_IN_SOLAR));} /* for single-star formation use un-resolved Jeans mass criterion, with B+thermal pressure */
#endif
    double MJ_solar = 2.*pow(cs_touse*UNIT_VEL_IN_KMS/0.2,3)/sqrt(CellP[i].Density*All.cf_a3inv*UNIT_DENSITY_IN_NHCGS / (HYDROGEN_MASSFRAC*1.0e3));
    if(MJ_solar > MJ_crit) {rateOfSF=0;} /* if too massive Jeans mass, go no further */
#endif

#ifdef SINGLE_STAR_AND_SSP_HYBRID_MODEL
    if(cell_can_be_singlestar==0) {return rateOfSF;} // special call for our hybrid model - it's important that "sink-only" SF criteria fall below this line, otherwise wont be able to form stars in the more diffuse medium as you should
#endif
    
#ifdef GALSF_SFR_TIDAL_HILL_CRITERION /* check that the tidal tensor is negative-definite, ie. converging along all principal axes, indicating that we're dominating our environment gravitationally and are living in our own Hill sphere */
    if(exceeds_force_softening_threshold==0 && rateOfSF>0) {
        if(P[i].tidal_tensorps[0][0]+P[i].tidal_tensorps[1][1]+P[i].tidal_tensorps[2][2] >= 0) {rateOfSF=0;} else { /* first check the trace: if this is positive, overall divergence, one eigenvalue must be positive, so don't need to check individual eigenvalues */
            /* ok, the trace is negative, and SFR non-zero so its possible this could get through, and gravity sufficiently reliable to check individual eigenvalues */
            double h_i=ForceSoftening_KernelRadius(i), fac_self=-All.G*P[i].Mass*kernel_gravity(0.,1.,1.,1)/(h_i*h_i*h_i); /* tidal_tensorps already carries G. add the self-contribution (tree loop currently excludes the self-self force, since not needed normally for gravity */
            double tt[9]; for(j=0;j<3;j++) {for(k=0;k<3;k++) {tt[3*j+k] = P[i].tidal_tensorps[j][k]; if(j==k) {tt[3*j+k] += fac_self;}}} /* copy the tidal tensor to a convenient vector, adding the self-contribution since that is -definitely- potentially important for this self-gravity criterion. note the self-contribution is strictly diagonal for a spherically-symmetric softening */
            double eval_tt[3]={0}; eigen_symmetric_values(tt, eval_tt, 3);
            for(k=0; k<3; k++) {if(eval_tt[k] >= 0) {rateOfSF=0;}} /* check each eigenvalue, if any is >= 0, we set the SFR=0 */
        }
    }
#endif

#if (SINGLE_STAR_SINK_FORMATION & 4) /* restrict to local density/potential maxima */
    if(CellP[i].Density_Relative_Maximum_in_Kernel > 0) {rateOfSF=0;}
#endif

#if (SINGLE_STAR_SINK_FORMATION & 8) /* restrict to cell which neither 'sees' or 'is seen by' a sink too close */
    if(P[i].Sink_Ngb_Flag) {rateOfSF=0;} /* cell cannot be 'seen' by -any- sink as a potential interacting neighbor */
    if(P[i].Min_Distance_to_Sink < DMAX(P[i].KernelRadius, SinkParticle_GravityKernelRadius)) {rateOfSF=0;} /* cell does not overlap with a sink, nor lie within any sink's softening (holds even when that sink is inactive this step) */
#if (defined(COOLING) || defined(EOS_GMC_BAROTROPIC)) // if the simulation has opacity limit physics
    if(P[i].Min_Distance_to_Sink * All.cf_atime * UNIT_LENGTH_IN_AU < 0.1) {rateOfSF=0;} /* distance to nearest sink is much greater than the size of a Larson core (at least a few AU), else the core should be accreted by the pre-existing protostar star */
#endif
#endif

#if (SINGLE_STAR_SINK_FORMATION & 16) /* restrict to cells which have a local SF time or free-fall time shorter than their free-fall time onto the nearest sink */
    if(DMIN(P[i].Min_Sink_Approach_Time, P[i].Min_Sink_Freefall_time) < tsfr) {rateOfSF=0;}
#endif



#if defined(SINGLE_STAR_SINK_DYNAMICS) && defined(SINGLE_STAR_SINK_FORMATION)
    rateOfSF *= 1.0e20; /* make sink formation guaranteed to happen, where it can, by setting rate super-high if non-zero */
#endif
    return rateOfSF; /* finally, we have a SFR! */
}



#ifdef GALSF_EFFECTIVE_EQS
/* compute the 'effective eos' cooling/heating, including thermal feedback sources, here */
void update_internalenergy_for_galsf_effective_eos(int i, double tcool, double tsfr, double cloudmass_fraction, double rateOfSF)
{
    double dtime = get_particle_timestep_in_physical(i, P); /*  the actual time-step */
    double x = cloudmass_fraction, factorEVP = pow(CellP[i].Density * All.cf_a3inv / All.PhysDensThresh, -0.8) * All.FactorEVP, trelax = tsfr * (1 - x) / x / (All.FactorSN * (1 + factorEVP));
    double egyhot = All.EgySpecSN / (1 + factorEVP) + All.EgySpecCold, egyeff = egyhot * (1 - x) + All.EgySpecCold * x, egycurrent = CellP[i].InternalEnergy, ne, ne_out;
    ne=1.0; ne_out=ne;

#if defined(SINK_THERMALFEEDBACK)
    if((CellP[i].Injected_Sink_Energy > 0) && (P[i].Mass>0))
    {
        egycurrent += CellP[i].Injected_Sink_Energy / P[i].Mass;
        if(egycurrent > egyeff)
        {
            tcool = GetCoolingTime(egycurrent, CellP[i].Density * All.cf_a3inv, ne, &ne_out, i, P, CellP);
            if(tcool < trelax && tcool > 0) trelax = tcool;
        }
        CellP[i].Injected_Sink_Energy = 0;
    }
#endif

    /* now update the thermal variables */
    CellP[i].InternalEnergy = (egyeff + (egycurrent - egyeff) * exp(-dtime / trelax));
    CellP[i].InternalEnergyPred = CellP[i].InternalEnergy;
    refresh_eos_and_project(i, STATE_COPY_COMMITTED | STATE_COPY_PREDICTED);
    //CellP[i].dInternalEnergy = 0;
    CellP[i].DtInternalEnergy = 0; /* HERE, it's ok, b/c effective EOS is designed to model new pressure even under compressions,
                                 (since we're zero'ing the second-half-step from the hydro step) */
}
#endif // GALSF_EFFECTIVE_EQS //




/* spawn a new star particle of the given mass from gas cell i (the cell keeps the rest of its mass): a new index after
   the existing particles, linked into i's timebin, with a child ID, inserted into the standing tree. Returns its index,
   or -1 if it cannot be placed now (it can form after the next tree rebuild). stars_spawned = spawns so far this call. */
int spawn_star_from_gas(int i, double mass_of_star, int stars_spawned)
{
    int i_star = NumPart + stars_spawned;
    if(!gizmo_particle_index_fits_live_tree(i_star))
    {
        /* Storage has room, but the tree standing right now cannot index this
         * slot, and a star has to be inserted into it.  Skip this one and let it
         * form after the next rebuild -- the same deferral the code already takes
         * when it declines to spawn. */
        PRINT_WARNING("On Task=%d we skip spawning a star at index %d: the standing tree has only %d particle slots. It can form after the next tree rebuild.",ThisTask, i_star, All.TreeParticleSlots);
        fflush(stdout);
        return -1;
    }
    if(i_star >= All.MaxPart)
    {
        PRINT_WARNING("On Task=%d with NumPart=%d we try to spawn %d particles. Sorry, no space left...(All.MaxPart=%d)",ThisTask, NumPart, stars_spawned, All.MaxPart);
        fflush(stdout);
        endrun(8888);
        return -1; /* no space to spawn: soft-stop and skip this particle's spawn (no OOB P[i_star] write / push_back / timebin mutation). The ActiveParticleList loop has no in-body collective, so skipping can't desync the post-loop Allreduces; drains at the next poll. */
    }
    P[i_star] = P[i]; // copy the entire structure to the new particle, needed to initialize
    wakeup_sidecar_mark(i_star);   /* whole-struct copy inherits P[i].wakeup into the new star slot */
    ActiveParticleList.push_back(i_star);
    NumForceUpdate++;
    TimeBinCount[P[i_star].TimeBin]++;
    PrevInTimeBin[i_star] = i;
    NextInTimeBin[i_star] = NextInTimeBin[i];
    if(NextInTimeBin[i] >= 0) {PrevInTimeBin[NextInTimeBin[i]] = i_star;}
    NextInTimeBin[i] = i_star;
    if(LastInTimeBin[P[i].TimeBin] == i) {LastInTimeBin[P[i].TimeBin] = i_star;}
    assign_child_identity(i, i_star); // particle 'i' retains its child number; the new one gets a number unique within this ID
    P[i_star].Mass = mass_of_star; /* i_star = NumPart+stars_spawned (>= MaxPartGas); no CellP[i_star] write — CellP[] is sized All.MaxPartGas */
    P[i].Mass -= P[i_star].Mass; CellP[i].Mass = P[i].Mass; /* i is still gas here */
    if(P[i].Mass<0) {P[i].Mass=0;} CellP[i].Mass = P[i].Mass;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    CellP[i].MassTrue -= P[i_star].Mass;
    if(CellP[i].MassTrue<0) {CellP[i].MassTrue=0;}
#endif
    force_add_element_to_tree(i, i_star);
    return i_star;
}


/* parent routine for star formation. for 'effective equation of state' models for star-forming gas, this also updates their effective EOS parameters */
void star_formation_parent_routine(void)
{
    if(ghost_require_no_live_pool_for_layout_change("star_formation_parent_routine")) {return;}
    int bin, stars_spawned, stars_converted;
    long long tot_spawned, tot_converted;   /* summed over ranks */
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
    long long stars_awaiting_gas_collection = 0, tot_awaiting_gas_collection = 0; /* spawned single stars that single_stars_collect_gas() keeps or removes again (this task, all tasks) */
#endif
    unsigned int bits; double rate_in_msunperyear, sfrrate, totsfrrate, sum_sm, total_sm, rate, sum_mass_stars, total_sum_mass_stars;
    int num_sink_formed=0, tot_sink_formed=0;   /* zero in builds that cannot form sinks; counted with the stars below */
    for(bin = 0; bin < TIMEBINS; bin++) {if(TimeBinActive[bin]) {TimeBinSfr[bin] = 0;}}
    stars_spawned = stars_converted = 0; sum_sm = sum_mass_stars = 0;
    for(bits = 0; GALSF_GENERATIONS > (1 << bits); bits++);
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
    std::vector<double> sf_event_mass; /* stellar masses [Msun] formed by one SF event */
#endif

    auto execute_star_formation = [&](int i, int number_of_stars_generated, double mass_of_star) -> bool {
#ifdef SINK_SEED_FROM_LOCALGAS
                    /* before making a star, assess whether or not we can instead make a sink seed particle */
                    double p_sink = return_probability_of_this_forming_sink_from_seed_model(i);
                    static constexpr uint64_t SINK_SEED_CHOICE_RNG_SALT = gizmo_loop_rng_salt("sink_seed_instead_of_star");
                    if(particle_random_number(i, SINK_SEED_CHOICE_RNG_SALT, (uint64_t)All.Ti_Current, 0) < p_sink)
                    {
                        /* make a sink particle */
                        P[i].Mass = CellP[i].Mass; /* sync mass before type conversion */
#ifdef HYDRO_MULTIFLUID_DM
                        if(P[i].FluidType == FLUID_DM) { P[i].Type = 3; } else /* dark fluid -> inert collisionless Type=3 */
#endif
                        { P[i].Type = 5; }
                        P[i].ForceSoftening = compute_force_softening_kernel_radius(i); /* the cached softening still holds the gas cell's; the sink radius below must see the new type's */
                        force_tree_note_type_presence(i);  /* the element's type is final here, so tell the standing tree before anything walks it looking for that type */
                        TimeBinCountGas[P[i].TimeBin]--;
                        num_sink_formed++;
                        Stars_converted++;
                        stars_converted++;
                        P[i].StellarAge = All.Time;
                        P[i].Sink_Mass = All.SeedSinkMass;
                        if(All.SeedSinkMassSigma > 0)
                        {
                            P[i].Sink_Mass = pow( 10., log10(All.SeedSinkMass) + gizmo_gpu_rand_gaussian(particle_event_rng_key(i), gizmo_rng_event_counter(SINK_SEED_MASS_RNG_SALT, (uint64_t)All.Ti_Current, 0)) * All.SeedSinkMassSigma );
                        }
                        P[i].Sink_Formation_Mass = P[i].Mass; // save the mass we had at the time of sink formation, because we will use this later to understand how the sink has grown
                        if(p_sink>1) P[i].Sink_Mass *= p_sink; /* assume multiple seeds in particle merge */
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
                        P[i].Mass = CellP[i].MassTrue + CellP[i].dMass;
#endif
#ifdef SINK_INCREASE_DYNAMIC_MASS
                        P[i].Mass *= SINK_INCREASE_DYNAMIC_MASS; /* P[i].Type was just set to 5 above; CellP[] is sized All.MaxPartGas and is not the SSOT for non-gas mass */
#endif
#ifdef SINK_ALPHADISK_ACCRETION
                        P[i].Sink_Mass_Reservoir = All.SeedReservoirMass;
#endif
#if defined(SINK_SWALLOWGAS) && !defined(SINK_GRAVCAPTURE_GAS)
                        P[i].Sink_AccretionDeficit = 0;
#endif
#if defined(SINK_FOLLOW_ACCRETED_ANGMOM)
                        double sink_mu=2.0*particle_random_number(i, NEW_SINK_SPIN_RNG_SALT, (uint64_t)All.Ti_Current, 0)-1.0, sink_phi=2*M_PI*particle_random_number(i, NEW_SINK_SPIN_RNG_SALT, (uint64_t)All.Ti_Current, 1), sink_sin=sqrt(1-sink_mu*sink_mu);
                        double spin_prefac = All.G * P[i].Sink_Mass / C_LIGHT_CODE; // assume initially maximally-spinning BH with random orientation
                        P[i].Sink_Specific_AngMom[0]=spin_prefac * sink_sin*cos(sink_phi); P[i].Sink_Specific_AngMom[1]=spin_prefac * sink_sin*sin(sink_phi); P[i].Sink_Specific_AngMom[2]=spin_prefac * sink_mu;
#endif
#ifdef SINK_WIND_SPAWN
                        P[i].unspawned_wind_mass = 0;
#ifdef SINGLE_STAR_FB_JETS
                        P[i].unspawned_jet_mass = 0; /* slots are reused, so zeroing at allocation is not enough */
#endif
#ifdef SINGLE_STAR_FB_WINDS
                        P[i].wind_mode = 0;                         P[i].wind_mode_time = All.Time; /* the mode is persistent state that the spawning hysteresis reads, so a recycled slot must not inherit the previous star's channel */
#endif
#endif
#ifdef SINK_COUNTPROGS
                        P[i].Sink_CountProgs = 1;
#endif
#ifdef SINK_GRAVCAPTURE_FIXEDSINKRADIUS
                        P[i].SinkRadius = ForceSoftening_KernelRadius(i);
#endif
                        P[i].Sink_Mdot = 0;
                        P[i].DensityAroundParticle = CellP[i].Density;
                        host_walk_shadow_update_particle(i);
                    } else {
#endif /* closes ifdef(SINK_SEED_FROM_LOCALGAS) */

                        
                    int i_star = i;
                    if(number_of_stars_generated == (GALSF_GENERATIONS - 1))
                    {
                        /* here we turn the gas particle itself into a star, so only change attributes, not the number of total particles */
                        Stars_converted++;
                        stars_converted++;
                        TimeBinCountGas[P[i].TimeBin]--;
                        TimeBinSfr[P[i].TimeBin] -= CellP[i].Sfr;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
                        P[i_star].Mass = CellP[i].MassTrue + CellP[i].dMass; CellP[i_star].Mass = P[i_star].Mass;
#endif
                    } else {
                        /* here we spawn a new star particle, so have to do some extra work to note that the total number of particles in the code is modified, and create the new particle */
                        i_star = spawn_star_from_gas(i, mass_of_star, stars_spawned);
                        if(i_star < 0) {return false;}
                        stars_spawned++;
                    }

                        /* ok, we're going to make a star!  -- assign all the properties we need now */
                        sum_mass_stars += P[i_star].Mass;
                        P[i_star].StellarAge = All.Time;
#if defined(GALSF_SFR_IMF_VARIATION) || defined(GALSF_SFR_IMF_SAMPLING)
                        /* if we're allowing for a variable IMF, this is where we will calculate the IMF properties produced from the gas forming stars */
                        assign_imf_properties_from_starforming_gas(i, i_star);
#endif
#ifdef DO_DENSITY_AROUND_NONGAS_PARTICLES
                        P[i_star].DensityAroundParticle = CellP[i].Density;
#endif
#if defined(GALSF_FB_FIRE_RT_LOCALRP)
                        P[i_star].NewStar_Momentum_For_JetFeedback = P[i_star].Mass * 40./UNIT_VEL_IN_KMS;
#endif
#if defined(SINK_FOLLOW_ACCRETED_ANGMOM)
                        double sink_mu=2.0*particle_random_number(i_star, NEW_SINK_SPIN_RNG_SALT, (uint64_t)All.Ti_Current, 0)-1.0, sink_phi=2*M_PI*particle_random_number(i_star, NEW_SINK_SPIN_RNG_SALT, (uint64_t)All.Ti_Current, 1), sink_sin=sqrt(1-sink_mu*sink_mu);
                        P[i_star].Sink_Specific_AngMom[0]=sink_sin*cos(sink_phi); P[i_star].Sink_Specific_AngMom[1]=sink_sin*sin(sink_phi); P[i_star].Sink_Specific_AngMom[2]=sink_mu;
#endif
#ifdef SINK_WIND_SPAWN
                        P[i_star].unspawned_wind_mass = 0;
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
                        P[i_star].unspawned_snia_mass = 0;
#endif
#ifdef SINGLE_STAR_FB_JETS
                        P[i_star].unspawned_jet_mass = 0; /* slots are reused, so zeroing at allocation is not enough */
#endif
#ifdef SINGLE_STAR_FB_WINDS
                        P[i_star].wind_mode = 0;                         P[i_star].wind_mode_time = All.Time; /* the mode is persistent state that the spawning hysteresis reads, so a recycled slot must not inherit the previous star's channel */
#endif
#endif
#ifdef GALSF_MERGER_STARCLUSTER_PARTICLES
                        P[i_star].StarParticleEffectiveSize = DMIN(ForceSoftening_KernelRadius(i) , All.ForceSoftening[4]); // assign an initial effective size here, which corresponds to the minimum of the gas force softening or the stellar constant assignment //
#endif

#ifdef SINGLE_STAR_SINK_DYNAMICS
                        if(is_particle_single_star_eligible(i))
                        {
                            /* P[i_star].Mass already holds the spawned-star mass (set above); CellP[i_star] is OOB for the spawned branch (i_star may be >= MaxPartGas), so do not round-trip through it */
#ifdef HYDRO_MULTIFLUID_DM
                            if(P[i_star].FluidType == FLUID_DM) { P[i_star].Type = 3; } else /* dark fluid -> inert collisionless Type=3 */
#endif
                            { P[i_star].Type = 5; }
                            P[i_star].ForceSoftening = compute_force_softening_kernel_radius(i_star); /* the cached softening still holds the gas cell's; the sink radius below must see the new type's */
                            force_tree_note_type_presence(i_star);  /* the element's type is final here, so tell the standing tree before anything walks it looking for that type */
                            num_sink_formed++;
                            P[i_star].Sink_Mass = DMAX(All.SeedSinkMass, DMIN(0.5*P[i_star].Mass , 0.01/UNIT_MASS_IN_SOLAR)); // if desired to make this appreciable fraction of particle mass, please do so in params file
                            P[i_star].Sink_Formation_Mass = P[i_star].Mass; // save the mass we had at the time of sink formation, because we will use this later to understand how the sink has grown
#ifdef HERMITE_INTEGRATION
                            P[i_star].AccretedThisTimestep = 0;
#endif
#ifdef GRAIN_FLUID
                            P[i_star].Sink_Dust_Mass = 0;
#endif
#ifdef SINK_RETURN_BFLUX
                            P[i_star].B = {};
#endif
                            TreeMomentsStaleFlag = 1; /* particle changed type/mass: tree pointers maintained by MAINTAIN_TREE_IN_REARRANGE, just refresh moments */
#ifdef SINK_GRAVCAPTURE_FIXEDSINKRADIUS
                            P[i_star].SinkRadius = ForceSoftening_KernelRadius(i_star);
                            double cs = 0.2 / UNIT_VEL_IN_KMS;
#if (defined(COOLING) && !defined(COOL_LOWTEMP_THIN_ONLY) && !defined(RT_INFRARED)) || defined(EOS_GMC_BAROTROPIC)
                            double nHcgs = HYDROGEN_MASSFRAC * (CellP[i].Density * All.cf_a3inv * UNIT_DENSITY_IN_NHCGS);
                            if(nHcgs > 1e10) cs *= pow(nHcgs/1e10, 1./5); // if we're getting opacity-limited then we can set a smaller sink radius, since cs ~ n^1/5
#endif
                            P[i_star].SinkRadius = DMAX(0.79 * P[i_star].Mass * All.G / (cs * cs), ForceSoftening_KernelRadius(i_star)); // volume-equivalent particle radius R= (3V/(4PI))^(1/3) at the density where cell length = Jeans length/2
#endif
#ifdef SINGLE_STAR_FIND_BINARIES
                            P[i_star].Min_Sink_OrbitalTime=MAX_REAL_NUMBER; P[i_star].comp_dx = {}; P[i_star].comp_dv = {}; P[i_star].is_in_a_binary = 0;
#endif
#if (SINGLE_STAR_TIMESTEPPING > 0)
                            P[i_star].SuperTimestepFlag=0; P[i_star].COM_GravAccel = {}; P[i_star].comp_Mass=P[i_star].COM_dt_tidal=0;
#endif
#ifdef SINK_ALPHADISK_ACCRETION
                            P[i_star].Sink_Mass_Reservoir = DMAX(DMAX(0, P[i_star].Mass-P[i_star].Sink_Mass), All.SeedReservoirMass);
#endif
#if defined(SINK_FOLLOW_ACCRETED_ANGMOM)
                            double sink_mu=2.0*particle_random_number(i_star, NEW_SINK_SPIN_RNG_SALT, (uint64_t)All.Ti_Current, 0)-1.0, sink_phi=2*M_PI*particle_random_number(i_star, NEW_SINK_SPIN_RNG_SALT, (uint64_t)All.Ti_Current, 1), sink_sin=sqrt(1-sink_mu*sink_mu);
                            double spin_prefac = All.G * P[i_star].Sink_Mass / C_LIGHT_CODE; // assume initially maximally-spinning BH with random orientation
                            P[i_star].Sink_Specific_AngMom[0]=spin_prefac*sink_sin*cos(sink_phi); P[i_star].Sink_Specific_AngMom[1]= spin_prefac * sink_sin*sin(sink_phi); P[i_star].Sink_Specific_AngMom[2]=spin_prefac * sink_mu;
#endif
#ifdef SINK_COUNTPROGS
                            P[i_star].Sink_CountProgs = 1;
#endif
#ifdef SINK_INTERACT_ON_GAS_TIMESTEP
                            P[i_star].dt_since_last_gas_search = 0;
                            P[i_star].do_gas_search_this_timestep = 1;
                            P[i_star].Sink_TimeBinGasNeighbor = P[i].TimeBin;
#endif
                            P[i_star].Sink_Mdot = 0;
                            P[i_star].DensityAroundParticle = CellP[i].Density;
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
                            P[i_star].ProtoStellarAge = All.Time; // record the proto-stellar age instead of age
                            P[i_star].StellarAge = All.Time; // record the time at which point the sink entered the current stage of stellar evolution (will become actual stellar age when reaching MS)
                            P[i_star].ProtoStellarStage = 0;
                            P[i_star].Mass_D = P[i_star].Mass; // initially all the gas has Deuterium
                            P[i_star].ZAMS_Mass = 0; // init as zero, does not mean anything while we are in the protostellar stage
                            P[i_star].StarLuminosity_Solar = 0; // start with zero luminosity
                            if (P[i_star].Mass*UNIT_MASS_IN_SOLAR < 0.012) {P[i_star].ProtoStellarRadius_inSolar =  5.24 * pow(P[i_star].Mass*UNIT_MASS_IN_SOLAR, 1./3);} // constant density
                            else {P[i_star].ProtoStellarRadius_inSolar = 10. * (P[i_star].Mass*UNIT_MASS_IN_SOLAR);} // M propto R above this mass
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
                            P[i_star].MaxFeedbackVel = single_star_feedback_velocity_fortimestep(i_star); // the progenitor cell still holds the start-up placeholder, which would make the new sink's first timestep needlessly short
#endif
#ifdef OUTPUT_SINK_FORMATION_PROPS //save the at-formation properties of sink particles
                            double NH = evaluate_NH_from_GradRho(P[i].GradRho,P[i].KernelRadius,CellP[i].Density,P[i].NumNgb,1,i);
                            double dv2_abs = 0; /* calculate local velocity dispersion (including hubble-flow correction) in physical units */
                            Vec3<MyDouble> tempB={};
#ifdef MAGNETIC
                            tempB = CellP[i].Bfield(); // use particle magnetic field
#endif
                            dv2_abs = ((1./2.)*((CellP[i].Gradients.Velocity[1][0]+CellP[i].Gradients.Velocity[0][1])*(CellP[i].Gradients.Velocity[1][0]+CellP[i].Gradients.Velocity[0][1]) // squared norm of the trace-free symmetric [shear] component of the velocity gradient tensor //
                                                + (CellP[i].Gradients.Velocity[2][0]+CellP[i].Gradients.Velocity[0][2])*(CellP[i].Gradients.Velocity[2][0]+CellP[i].Gradients.Velocity[0][2]) + (CellP[i].Gradients.Velocity[2][1]+CellP[i].Gradients.Velocity[1][2])*(CellP[i].Gradients.Velocity[2][1]+CellP[i].Gradients.Velocity[1][2])) +
                                       (2./3.)*((CellP[i].Gradients.Velocity[0][0]*CellP[i].Gradients.Velocity[0][0] + CellP[i].Gradients.Velocity[1][1]*CellP[i].Gradients.Velocity[1][1] + CellP[i].Gradients.Velocity[2][2]*CellP[i].Gradients.Velocity[2][2]) - (CellP[i].Gradients.Velocity[1][1]*CellP[i].Gradients.Velocity[2][2] + CellP[i].Gradients.Velocity[0][0]*CellP[i].Gradients.Velocity[1][1] + CellP[i].Gradients.Velocity[0][0]*CellP[i].Gradients.Velocity[2][2]))) * All.cf_a2inv*All.cf_a2inv;
                            // saves at formation sink properties in a table: 0:Time 1:ID 2:Mass 3-5:Position 6-8:Velocity 9-11:Magnetic field 12:Internal energy 13:Density 14:cs_effective 15:particle size 16:local surface density 17:local velocity dispersion 18: distance to closest BH
                            Vec3<double> pos_reported = gizmo_reported_position(P[i].Pos);
                            fprintf(FdSinkFormationDetails,"%.16g %llu %g %g %g %g %g %g %g %g %g %g %g %g %g %g %g %g %g \n", All.Time, (unsigned long long)P[i].ID, P[i_star].Mass, pos_reported[0], pos_reported[1], pos_reported[2],  P[i].Vel[0], P[i].Vel[1],P[i].Vel[2], tempB[0], tempB[1], tempB[2], CellP[i].InternalEnergyPred, CellP[i].Density * All.cf_a3inv, CellP[i].effective_soundspeed() , P[i].Get_Particle_Size() * All.cf_atime, NH, dv2_abs, P[i].Min_Distance_to_Sink ); fflush(FdSinkFormationDetails);
#endif
                        }
#endif // SINGLE_STAR_SINK_DYNAMICS
                        /* P[i_star].Mass already holds the intended mass; CellP[i_star] is OOB for the spawned branch (i_star may be >= MaxPartGas), so do not round-trip through it */
#ifdef HYDRO_MULTIFLUID_DM
                        if(P[i_star].FluidType == FLUID_DM) { if(P[i_star].Type != 3) {P[i_star].Type = 3;} } else /* dark fluid -> inert collisionless Type=3 */
#endif
                        {
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
                            if(i_star == i) cbe_on_gas_cell_destroy(i);
#endif
                            if(P[i_star].Type != 5) {P[i_star].Type = 4;}
                        } // if we didn't set to type 5 above, default to type 4
                        /* a new star (type 4; a sink formed above has already asked for a refresh) enters the type-conditioned node
                           moments, its luminosity among them, only at the next build or refresh, deliberately: its luminosity keys off its
                           age, zero at formation (see the moment-refresh note in gravtree.cc) */
                        force_tree_note_type_presence(i_star);  /* the element's type is final here, so tell the standing tree before anything walks it looking for that type */
                        if(i_star != i) {gravity_note_inserted_motion_bound(i_star);}  /* a spawned element's speed is readable only now */

#ifdef SINK_SEED_FROM_LOCALGAS
                    } /* closes else for decision to make a sink particle */
#endif
        return true;
    };

    struct SfEvalResult
    {
        int flag;
        int form_star;
        int n_gen;
        double dtime;
        double sm;
        double pfac;
        double mass_of_star;
        double sfr_added;
        double sm_added;
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
        double M_drawn;   /* [Msun] the mass-weighted draw */
        double prob;      /* (m_cell / M_drawn) pfac */
#ifdef GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF
        int instant_sf;   /* above nHcutoffSF: the cell forms its star(s) in this step */
#endif
#endif
    };
    static constexpr uint64_t STAR_FORMATION_RNG_SALT = gizmo_loop_rng_salt("star_formation");

    /* Single per-particle evaluator shared by both the OpenMP and serial paths. */
    auto evaluate_sf_particle = [&](int idx, double prev_sm) -> SfEvalResult {
        SfEvalResult res{};
        res.flag = 1;
        res.sm = prev_sm;
        if(CellP[idx].Sfr != 0) {CellP[idx].Sfr = 0;}
        res.dtime = get_particle_timestep_in_physical(idx, P);

        if(CellP[idx].Density * All.cf_a3inv >= All.PhysDensThresh) {res.flag = 0;}
        if(All.ComovingIntegrationOn && (CellP[idx].Density < All.OverDensThresh)) {res.flag = 1;}
#ifdef GALSF_SUBGRID_WINDS
        if(CellP[idx].DelayTime > 0) {res.flag = 1; CellP[idx].DelayTime -= res.dtime;}
        if((CellP[idx].DelayTime < 0) || (CellP[idx].Density * All.cf_a3inv < All.WindFreeTravelDensFac * All.PhysDensThresh)) {CellP[idx].DelayTime = 0;}
#endif
#ifdef GALSF_FB_TURNOFF_COOLING
        if(CellP[idx].DelayTimeCoolingSNe > 0) {res.flag = 1; CellP[idx].DelayTimeCoolingSNe -= res.dtime;}
#endif
#ifdef GALSF_RESOLVEDISM_SF_CRITERION
        const int hard_cut = single_star_sf_above_cutoff(idx); /* above nHcutoffSF the cool-down does not hold a cell back */
        if(CellP[idx].SingleStarSpawnBlock) {CellP[idx].SingleStarSpawnBlock = 0; if(CellP[idx].SingleStarSFCooldown > 0 && !hard_cut) {res.flag = 1;}} /* the first step after a birth, with the new density: the cool-down counts from here */
        else if(CellP[idx].SingleStarSFCooldown > 0) {if(!hard_cut) {res.flag = 1;} CellP[idx].SingleStarSFCooldown = DMAX(CellP[idx].SingleStarSFCooldown - res.dtime, 0);} /* free-fall cool-down after a birth */
#endif
        if((res.flag == 0) && (res.dtime > 0))
        {
            res.sm = get_starformation_rate(idx, 0) * res.dtime;
            const double p_i = res.sm / P[idx].Mass;
            res.pfac = (p_i < 0.1) ? (p_i * (1. - 0.5 * p_i * (1. - p_i / 3.))) : (1. - exp(-p_i));
            res.sm_added = P[idx].Mass * res.pfac;

            res.n_gen = (bits == 0) ? 0 : (int)(P[idx].ID >> (sizeof(MyIDType) * 8 - bits));
            res.mass_of_star = (res.n_gen >= GALSF_GENERATIONS - 1) ? P[idx].Mass : (P[idx].Mass / (GALSF_GENERATIONS - res.n_gen));

            CellP[idx].Sfr = res.sm / res.dtime * UNIT_MASS_IN_SOLAR / UNIT_TIME_IN_YR;
            res.sfr_added = CellP[idx].Sfr;

#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF /* draw the star's mass first; P = (m_cell / M_star) pfac keeps the SFR on average (P may exceed 1 when M_star < m_cell) */
            res.M_drawn = single_star_imf_draw_massweighted(All.IMFSampleMinMass, All.IMFSampleMaxMass, gizmo_rng_combine(single_star_draw_rng_key(idx), (uint64_t)All.SingleStarsRNGRealisation), (uint64_t)All.Ti_Current);
#ifdef GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF /* above nHcutoffSF the star forms now, its mass drawn number-weighted */
            res.instant_sf = single_star_sf_above_cutoff(idx);
#endif
            res.prob = (P[idx].Mass / (res.M_drawn / UNIT_MASS_IN_SOLAR)) * res.pfac; /* above nHcutoffSF this X/M0 picks the path */
            res.form_star = 1; /* the event decides how many stars form, none included */
#ifdef HYDRO_MULTIFLUID_DM /* dark fluid forms its inert particles as without single stars */
            if(P[idx].FluidType == FLUID_DM) {res.form_star = (particle_random_number(idx, STAR_FORMATION_RNG_SALT, (uint64_t)All.Ti_Current, 0) < P[idx].Mass / res.mass_of_star * res.pfac);}
#endif
#else
            const double prob_i = P[idx].Mass / res.mass_of_star * res.pfac;
            if(particle_random_number(idx, STAR_FORMATION_RNG_SALT, (uint64_t)All.Ti_Current, 0) < prob_i) {res.form_star = 1;}
#endif
        }
        return res;
    };

#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
    /* one event of expected mass X = m_cell pfac: ceil(X/M_lo) sub-events (single_star_sf_event.h), sub-event k on draw index k;
       the stars are spawned with zero mass and collect their drawn mass after the loop. Returns whether any sub-event was accepted. */
    auto execute_single_star_event = [&](int i, const SfEvalResult &res) -> bool {
#ifdef HYDRO_MULTIFLUID_DM
        if(P[i].FluidType == FLUID_DM) {return execute_star_formation(i, res.n_gen, res.mass_of_star);}
#endif
        const uint64_t imf_key = gizmo_rng_combine(single_star_draw_rng_key(i), (uint64_t)All.SingleStarsRNGRealisation);
        auto draw_k = [&](long k) {return single_star_imf_draw_massweighted(All.IMFSampleMinMass, All.IMFSampleMaxMass, gizmo_rng_combine(imf_key, (uint64_t)k), (uint64_t)All.Ti_Current);};
        auto accept_k = [&](long k) {return single_star_random_number(i, STAR_FORMATION_RNG_SALT, (uint64_t)All.Ti_Current, (uint64_t)k);};
        bool one_star = false; double M_first = res.M_drawn;
#ifdef GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF
        if(res.instant_sf) { /* X/M0 < 2: one star now, drawn by number; else the sub-event split, from a fresh draw (M0 only picks the path) */
            if(res.prob < 2.) {one_star = true; M_first = single_star_imf_draw_numberweighted(All.IMFSampleMinMass, All.IMFSampleMaxMass, gizmo_rng_combine(imf_key, (uint64_t)1 << 62), (uint64_t)All.Ti_Current);}
            else {M_first = draw_k(0);}
        }
#endif
        if(one_star) {sf_event_mass.assign(1, M_first);}
        else {single_star_sf_event(P[i].Mass * res.pfac * UNIT_MASS_IN_SOLAR, All.IMFSampleMinMass, M_first, draw_k, accept_k, sf_event_mass);}
        for(double M_star : sf_event_mass)
        {
            int i_star = spawn_star_from_gas(i, 0, stars_spawned);
            if(i_star >= 0) {single_star_attach_to_new_star(i_star, i, M_star); stars_spawned++; stars_awaiting_gas_collection++;}
        }
        return !sf_event_mass.empty();
    };
#endif

    int *gpu_sf_cands = NULL;
    int gpu_sf_ncands = 0;
    const int *sf_list_data = ActiveParticleList.data();
    size_t sf_list_size = ActiveParticleList.size();
#if !defined(GALSF_SUBGRID_WINDS)
    if(gizmo_gpu_sfr_filter_active(ActiveParticleList.data(), (int) ActiveParticleList.size(), &gpu_sf_cands, &gpu_sf_ncands))
    {
        sf_list_data = gpu_sf_cands;
        sf_list_size = (size_t) gpu_sf_ncands;
    }
#endif

#if defined(_OPENMP) && !defined(GALSF_EFFECTIVE_EQS) && !defined(COOL_GRACKLE) && !defined(GALSF_SUBGRID_WINDS)
    const long n_act_sf = (long) sf_list_size;
    if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act_sf))
    {
        struct SfCandidate { long order; int i; int n_gen; double mass_of_star;
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
            SfEvalResult res;
#endif
        };
        std::vector<SfCandidate> cands;
        int cand_oom = 0;
        const int sf_chunk = gizmo_omp_particle_chunk(n_act_sf);
        const int *act_data = sf_list_data;

        #pragma omp parallel
        {
            double local_sum_sm = 0.0;
            double local_tb_sfr[TIMEBINS] = {0.0};
            std::vector<SfCandidate> local_cands;
            int local_oom = 0;

            #pragma omp for schedule(dynamic, sf_chunk) nowait
            for(long k = 0; k < n_act_sf; k++)
            {
                const int idx = act_data[k];
                if((P[idx].Type == 0) && (P[idx].Mass > 0))
                {
                    const SfEvalResult res = evaluate_sf_particle(idx, 0.0);
                    if((res.flag == 0) && (res.dtime > 0))
                    {
                        local_sum_sm += res.sm_added;
                        local_tb_sfr[P[idx].TimeBin] += res.sfr_added;
                        if(res.form_star)
                        {
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
                            try { local_cands.push_back({k, idx, res.n_gen, res.mass_of_star, res}); }
#else
                            try { local_cands.push_back({k, idx, res.n_gen, res.mass_of_star}); }
#endif
                            catch(const std::bad_alloc &) { local_oom = 1; }
                        }
                    }
                }
            }

            #pragma omp critical(SfrParentMerge)
            {
                sum_sm += local_sum_sm;
                for(int b = 0; b < TIMEBINS; b++) {TimeBinSfr[b] += local_tb_sfr[b];}
                if(local_oom) {cand_oom = 1;}
                else if(!local_cands.empty() && !cand_oom)
                {
                    try { cands.insert(cands.end(), local_cands.begin(), local_cands.end()); }
                    catch(const std::bad_alloc &) { cand_oom = 1; }
                }
            }
        }

        if(cand_oom)
        {
            gizmo_request_controlled_stop(8889, "star_formation_parent_routine: OOM collecting star-formation candidates",
                                          __FILE__, __LINE__, __FUNCTION__);
        }
        else if(!cands.empty())
        {
            std::sort(cands.begin(), cands.end(), [](const SfCandidate &a, const SfCandidate &b) { return a.order < b.order; });
            for(const SfCandidate &cand : cands)
            {
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
                (void) execute_single_star_event(cand.i, cand.res);
#else
                (void) execute_star_formation(cand.i, cand.n_gen, cand.mass_of_star);
#endif
            }
        }
    }
    else
#endif
    {
        double sm_carry = 0.0;
        const size_t n_act_ser = sf_list_size;
        for(size_t k_ser = 0; k_ser < n_act_ser; k_ser++)
        {
            const int i = sf_list_data[k_ser];
            if((P[i].Type == 0) && (P[i].Mass > 0))
            {
                const SfEvalResult res = evaluate_sf_particle(i, sm_carry);
                sm_carry = res.sm;
                if((res.flag == 0) && (res.dtime > 0))
                {
                    sum_sm += res.sm_added;
                    TimeBinSfr[P[i].TimeBin] += res.sfr_added;
#if defined(METALS) && defined(GALSF_EFFECTIVE_EQS)
                    static constexpr uint64_t SF_ENRICHMENT_RNG_SALT = gizmo_loop_rng_salt("star_formation_enrichment");
                    double w = particle_random_number(i, SF_ENRICHMENT_RNG_SALT, (uint64_t)All.Ti_Current, 0);
                    P[i].Metallicity[0] += w * All.SolarAbundances[0] * res.pfac;
                    if(NUM_METAL_SPECIES >= 10) {for(int k = 1; k < NUM_METAL_SPECIES; k++) {P[i].Metallicity[k] += w * All.SolarAbundances[k] * res.pfac;}}
#endif
                    if(res.form_star)
                    {
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
                        if(execute_single_star_event(i, res)) {continue;}
#else
                        if(!execute_star_formation(i, res.n_gen, res.mass_of_star)) {continue;}
#endif
                    }
#if defined(METALS) && defined(GALSF_EFFECTIVE_EQS)
                    if(P[i].Type == 0)
                    {
                        P[i].Metallicity[0] += (1 - w) * All.SolarAbundances[0] * res.pfac;
                        if(NUM_METAL_SPECIES >= 10) {for(int k = 1; k < NUM_METAL_SPECIES; k++) {P[i].Metallicity[k] += (1 - w) * All.SolarAbundances[k] * res.pfac;}}
                    }
#endif
                }
#if defined(GALSF_SUBGRID_WINDS)
                if((res.flag == 0 || All.ComovingIntegrationOn == 0) && (P[i].Mass > 0) && (P[i].Type == 0) && (res.dtime > 0) && (All.Time > 0))
                {
                    double pvtau_return[4];
                    assign_wind_kick_from_sf_routine(i, res.sm, res.dtime, pvtau_return);
                }
#endif
            }
        }
    }
    free(gpu_sf_cands);
    
    
    
    
    report_child_identity_top_bit();
    {   /* every count this pass changed, in one reduction */
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
        long long local[4] = {stars_spawned, stars_converted, num_sink_formed, stars_awaiting_gas_collection}, total[4];
        MPI_Allreduce(local, total, 4, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
        tot_awaiting_gas_collection = total[3];
#else
        long long local[3] = {stars_spawned, stars_converted, num_sink_formed}, total[3];
        MPI_Allreduce(local, total, 3, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
#endif
        tot_spawned = total[0]; tot_converted = total[1]; tot_sink_formed = (int) total[2];
    }
#if defined(SINK_SEED_FROM_LOCALGAS) || defined(SINGLE_STAR_SINK_DYNAMICS)
    if( (ThisTask==0) && (tot_sink_formed > 0) )
    {
        printf("Sink formation: %d gas particles converted into sinks\n",tot_sink_formed);
    } // if(tot_sink_formed > 0)
    All.TotSinks += tot_sink_formed;   /* on every rank, so every rank's copy of the total agrees */
#endif

    if(tot_spawned > 0 || tot_converted > 0)
    {
        if(ThisTask==0) printf("SFR: spawned %lld stars, converted %lld gas particles into stars\n", tot_spawned, tot_converted);
        All.TotNumPart += tot_spawned;
        All.TotN_gas -= tot_converted;
        /* The insertion and type-change hooks already refreshed existing slots. */
        if(stars_spawned) {host_walk_shadow_update_or_grow_indices(nullptr, 0, NumPart + stars_spawned);}
        NumPart += stars_spawned;
        /* Note: N_gas is only reduced once rearrange_particle_sequence is called */
        /* Note: New tree construction can be avoided because of  `force_add_element_to_tree()' */
    } //(tot_spawned > 0 || tot_converted > 0)
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
    sum_mass_stars += single_stars_collect_gas(tot_spawned, tot_awaiting_gas_collection); /* new single stars take their drawn mass from the gas around them */
#endif
    
    for(bin = 0, sfrrate = 0; bin < TIMEBINS; bin++) {if(TimeBinCount[bin]) {sfrrate += TimeBinSfr[bin];}}
    
#ifndef OUTPUT_ADDITIONAL_RUNINFO
    if(All.HighestActiveTimeBin == All.HighestOccupiedTimeBin)
#endif
    {
        double local_log[3] = {sum_sm, sfrrate, sum_mass_stars}, total_log[3] = {0};   /* read only by rank 0's log line */
        MPI_Reduce(local_log, total_log, 3, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        total_sm = total_log[0]; totsfrrate = total_log[1]; total_sum_mass_stars = total_log[2];
        if(ThisTask == 0)
        {
            if(All.TimeStep > 0) {rate = total_sm / (All.TimeStep / (All.cf_atime*All.cf_hubble_a));} else {rate = 0;}
            /* convert to solar masses per yr */
            rate_in_msunperyear = rate * UNIT_MASS_IN_SOLAR / UNIT_TIME_IN_YR;
            fprintf(FdSfr, "%.16g %g %g %g %g\n", All.Time, total_sm, totsfrrate, rate_in_msunperyear, total_sum_mass_stars);
            if(All.HighestActiveTimeBin == All.HighestOccupiedTimeBin) {fflush(FdSfr);} /* avoid Lustre fflush on every tiny sub-step */
        } // thistask==0
    }
    cpu_charge(CPU_COOLINGSFR, measure_time());
} /* end of main sfr_cooling routine */





#if defined(GALSF_SUBGRID_WINDS)
void assign_wind_kick_from_sf_routine(int i, double sm, double dtime, double pvtau_return[4])
{
    int j; double v,p,prob, norm; Vec3<double> dir = {};

#if (GALSF_SUBGRID_WIND_SCALING == 0)
    /* this is the simple, old standard wind model, with constant velocity & loading with SFR */
    p = All.WindEfficiency * sm / P[i].Mass;
    v = sqrt(2 * All.WindEnergyFraction*All.FactorSN*All.EgySpecSN / (1 - All.FactorSN) / All.WindEfficiency);
    prob = 1 - exp(-p);
#endif

#if (GALSF_SUBGRID_WIND_SCALING == 1)
    /* wind model where launching scales with halo/galaxy bulk properties (as in Romeel's simulations) */
    if(CellP[i].HostHaloMass > 0 && sm > 0)
    {
        double HaloConcentrationNorm = 9.;  /* concentration c0 of a halo of unit mass */
        double HaloConcentrationSlope = -0.15;  /* slope n of mass concentration relation, namely c = c0 * M_200,crit^n */

        double r200c, v_esc, c_halo, wind_energy, wind_momentum, wind_mass;
        double rhocrit = 3 * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits / (8 * M_PI * All.G);
        rhocrit *= All.OmegaRadiation*All.cf_a2inv*All.cf_a2inv + All.OmegaMatter*All.cf_a3inv + (1-All.OmegaMatter-All.OmegaLambda-All.OmegaRadiation)*All.cf_a2inv + All.OmegaLambda; /* physical critical density at redshift z */

        r200c = pow(CellP[i].HostHaloMass / (4 * M_PI / 3.0 * 200 * rhocrit), 1.0 / 3.0);	/* physical r_200,crit value, assuming FoF mass = M_200,crit */
        v_esc = sqrt(All.G * CellP[i].HostHaloMass / r200c);	/* physical circular velocity at r_200,crit */
        c_halo = HaloConcentrationNorm * pow(CellP[i].HostHaloMass, HaloConcentrationSlope);
        v_esc *= sqrt(2 * c_halo / (log(1 + c_halo) - c_halo / (1 + c_halo)));	/* physical escape velocity of halo */
        v = All.VariableWindVelFactor * v_esc;	/* physical wind velocity */

        wind_momentum = sm * All.VariableWindSpecMomentum;
        wind_energy = sm * All.WindEnergyFraction * All.FactorSN * All.EgySpecSN / (1 - All.FactorSN);

        wind_mass = (wind_energy + sqrt(wind_energy * wind_energy + v * v * wind_momentum * wind_momentum)) / (v * v);
        /* wind mass for this particle, assuming the wind is first given the energy wind_energy and then the momentum wind_momentum */
        p = wind_mass / P[i].Mass;
    }
    else
    {
        v = 0;
        p = 0;
    }
    prob = 1 - exp(-p);
#endif

#if (GALSF_SUBGRID_WIND_SCALING == 2)
    /* wind model where launching scales with halo/galaxy bulk properties (as in Vogelsberger's simulations) */
    if(CellP[i].DM_VelDisp > 0 && sm > 0)
    {
        double wind_energy, wind_momentum, wind_mass;
        v = All.VariableWindVelFactor * CellP[i].DM_VelDisp;  /* physical wind velocity */
        //      if(v < 50.0) v = 50.0;
        wind_momentum = sm * All.VariableWindSpecMomentum;
        wind_energy = sm * All.WindEnergyFraction * All.FactorSN * All.EgySpecSN / (1 - All.FactorSN);
        wind_mass = (wind_energy + sqrt(wind_energy * wind_energy + v * v * wind_momentum * wind_momentum)) / (v * v);
        /* wind mass for this particle, assuming the wind is first given the energy wind_energy and then the momentum wind_momentum */
        p = wind_mass / P[i].Mass;
    }
    else
    {
        v = 0;
        p = 0;
    }
    prob = 1 - exp(-p);
#endif

    static constexpr uint64_t WIND_RNG_SALT = gizmo_loop_rng_salt("subgrid_wind_launch");
    if(particle_random_number(i, WIND_RNG_SALT, (uint64_t)All.Ti_Current, 0) < prob)	/* ok, make the particle go into the wind */
    {
#if !defined(GALSF_WINDS_ORIENTATION)
#define GALSF_WINDS_ORIENTATION 0   // determine the wind acceleration orientation //
#endif

#if (GALSF_WINDS_ORIENTATION==0) // random wind direction
        double theta = acos(2 * particle_random_number(i, WIND_RNG_SALT, (uint64_t)All.Ti_Current, 1) - 1);
        double phi = 2 * M_PI * particle_random_number(i, WIND_RNG_SALT, (uint64_t)All.Ti_Current, 2);
        dir[0] = sin(theta) * cos(phi); dir[1] = sin(theta) * sin(phi); dir[2] = cos(theta);
        if(particle_random_number(i, WIND_RNG_SALT, (uint64_t)All.Ti_Current, 3) < 0.5) {dir = -dir;}
#endif
#if (GALSF_WINDS_ORIENTATION==1) // polar wind (defined by accel.cross.vel)
        dir = cross(P[i].GravAccel, P[i].Vel);
        if(particle_random_number(i, WIND_RNG_SALT, (uint64_t)All.Ti_Current, 3) < 0.5) {dir = -dir;}
#endif
#if (GALSF_WINDS_ORIENTATION==2) // along density gradient //
        dir = -P[i].GradRho;
#endif

        // now actually do the kick for the wind //
        norm = dir.norm_sq();
        if(norm>0) {norm=sqrt(norm);} else {dir = {0,0,1}; norm=1;}
        dir /= norm;
        {auto dv_kick = v * All.cf_atime * dir; P[i].Vel += dv_kick; P[i].dp += dv_kick * P[i].Mass;}
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
        host_walk_shadow_update_particle(i);
#endif
        for(j = 0; j < 3; j++)
        {
            CellP[i].VelPred[j] += v * All.cf_atime * dir[j];
        }
        CellP[i].DelayTime = All.WindFreeTravelMaxTimeFactor / All.cf_hubble_a;
    } /* if(wind launched) */
}
#endif // defined(GALSF_SUBGRID_WINDS)




#if defined(GALSF_EFFECTIVE_EQS)
/* Routine to initialize quantities needed for the Spingel & Hernquist effective equation of state */
void init_clouds(void)
{
  double A0, dens, tcool, ne, ne_out, coolrate, egyhot, x, u4, meanweight, gamma_minus1_eff;
  double tsfr, y, peff, fac, neff, egyeff, factorEVP, thresholdStarburst;
#ifdef COOL_METAL_LINES_BY_SPECIES
  int k; double Z[NUM_METAL_SPECIES]; for(k=0;k<NUM_METAL_SPECIES;k++) Z[k]=0;
#endif

  if(All.PhysDensThresh == 0)
    {
      A0 = All.FactorEVP;
      egyhot = All.EgySpecSN / A0;
      meanweight = 4 / (8 - 5 * (1 - HYDROGEN_MASSFRAC));	/* note: assuming FULL ionization */
      u4 = 1.0e4 / (meanweight * (GAMMA_DEFAULT-1) * U_TO_TEMP_UNITS);
      dens = 1.0e6 * 3 * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits / (8 * M_PI * All.G);

      if(All.ComovingIntegrationOn)
	{
	  All.Time = 1.0;	/* to be guaranteed to get z=0 rate */
	  set_cosmo_factors_for_current_time();
	  IonizeParams();
	}

      ne = 1.0;
      SetZeroIonization();
      tcool = GetCoolingTime(egyhot, dens, ne, &ne_out, -1, P, CellP);
      coolrate = egyhot / tcool / dens;
      x = (egyhot - u4) / (egyhot - All.EgySpecCold);

      All.PhysDensThresh = x / pow(1 - x, 2) * (All.FactorSN * All.EgySpecSN - (1 -
						      All.FactorSN) * All.EgySpecCold) / (All.MaxSfrTimescale * coolrate);

      if(ThisTask == 0)
	{
      printf("\n Springel-Hernquist EOS model: A0= %g  \n", A0);
	  printf(" ..computed: PhysDensThresh= %g  (int units)         %g cm^-3\n", All.PhysDensThresh, All.PhysDensThresh * UNIT_DENSITY_IN_NHCGS);
	  printf(" ..expected fraction of cold gas at threshold = %g\n", x);
	  printf(" ..tcool=%g dens=%g egyhot=%g\n", tcool, dens, egyhot);
	}

      dens = All.PhysDensThresh * 10;
      do
	{
	  tsfr = sqrt(All.PhysDensThresh / (dens)) * All.MaxSfrTimescale;
	  factorEVP = pow(dens / All.PhysDensThresh, -0.8) * All.FactorEVP;
	  egyhot = All.EgySpecSN / (1 + factorEVP) + All.EgySpecCold;

	  ne = 0.5;
      tcool = GetCoolingTime(egyhot, dens, ne, &ne_out, -1, P, CellP);

	  y = tsfr / tcool * egyhot / (All.FactorSN * All.EgySpecSN - (1 - All.FactorSN) * All.EgySpecCold);
	  x = 1 + 1 / (2 * y) - sqrt(1 / y + 1 / (4 * y * y));
	  egyeff = egyhot * (1 - x) + All.EgySpecCold * x;
      gamma_minus1_eff = (GAMMA_DEFAULT-1);
	  peff = gamma_minus1_eff * dens * egyeff;
	  fac = 1 / (log(dens * 1.025) - log(dens));
	  dens *= 1.025;
	  neff = -log(peff) * fac;
	  tsfr = sqrt(All.PhysDensThresh / (dens)) * All.MaxSfrTimescale;
	  factorEVP = pow(dens / All.PhysDensThresh, -0.8) * All.FactorEVP;
	  egyhot = All.EgySpecSN / (1 + factorEVP) + All.EgySpecCold;

	  ne = 0.5;
      tcool = GetCoolingTime(egyhot, dens, ne, &ne_out, -1, P, CellP);

	  y = tsfr / tcool * egyhot / (All.FactorSN * All.EgySpecSN - (1 - All.FactorSN) * All.EgySpecCold);
	  x = 1 + 1 / (2 * y) - sqrt(1 / y + 1 / (4 * y * y));
	  egyeff = egyhot * (1 - x) + All.EgySpecCold * x;
	  peff = gamma_minus1_eff * dens * egyeff;
	  neff += log(peff) * fac;
	}
      while(neff > 4.0 / 3);

      thresholdStarburst = dens;

      if(ThisTask == 0)
	{
	  printf("Run-away sets in for dens=%g\n", thresholdStarburst);
	  printf("Dynamic range for quiescent star formation= %g\n", thresholdStarburst / All.PhysDensThresh);
	  fflush(stdout);
	}

      if(All.ComovingIntegrationOn)
	{
	  All.Time = All.TimeBegin;
	  set_cosmo_factors_for_current_time();
	  IonizeParams();
	}

#if defined(GALSF_SUBGRID_WINDS)
        if(All.WindEfficiency > 0) {if(ThisTask == 0) {printf("Windspeed: %g\n", sqrt(2 * All.WindEnergyFraction * All.FactorSN * All.EgySpecSN / (1 - All.FactorSN) / All.WindEfficiency));}}
#endif
    }
}
#endif // GALSF_EFFECTIVE_EQS //



#endif // GALSF
