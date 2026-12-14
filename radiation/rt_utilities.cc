#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gsl/gsl_math.h>
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"
#include "../system/bracketed_rootfind_functions.h"

/*! \file rt_utilities.c
 *  \brief useful functions for radiation modules
 *
 *  This file contains a variety of useful functions having to do with radiation in different modules
 *    A number of the radiative transfer subroutines and more general mass-to-light ratio calculations
 *    will refer to these routines.
 */
/*
 * This file was written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */



/***********************************************************************************************************
 *
 * ROUTINES IN THIS BLOCK MUST BE MODIFIED FOR NEW MODULES USING DIFFERENT WAVEBANDS/PHYSICS
 *
 *  (these routines depend on compiler-time choices for which frequencies will be followed, and the 
 *    physics used to determine things like the types of source particles, source luminosities, 
 *    and how opacities are calculated)
 *
 ***********************************************************************************************************/



#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)

#define SET_ACTIVE_RT_CHECK() if(mode<0) {return 1;} else {active_check=1;}


/***********************************************************************************************************/
/* routine which returns the luminosity [total volume/mass integrated] for the desired source particles in physical code units (energy/time),
    as a function of whatever the user desires, in the relevant bands. inpute here:
    'i' = index of target particle/cell for which the luminosity should be computed
    'mode' = flag for special behaviors. if <0 (e.g. -1), just returns whether or not a particle is 'active' (eligible as an RT source). if =0, normal behavior. if =1, then some bands have special behavior, for example self-shielding estimated -at the source-
    'lum' = pointer to vector of length N_RT_FREQ_BINS to hold luminosities for all bands.
    Note that for a number of the bands below where 'sources' are stars or star-like objects,
        there are two default 'versions' implemented: one assuming the sources are -individual- stars/protostars/compact objects, the other
        assuming the sources represent stellar -populations-. Make sure you implement the correct assumptions with appropriate flags for the simulations you wish to run.
 */
/***********************************************************************************************************/
int rt_get_source_luminosity(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell)
{
    {int k; for(k=0;k<N_RT_FREQ_BINS;k++) {lum[k]=0;}} // bands below only set what applies to this source
    if(!((1 << pp[i].Type) & (RT_SOURCES))) {return 0;}; // boolean test of whether i is a source or not - end if not a valid source particle
    if(pp[i].Mass <= 0 || !isfinite(pp[i].Mass)) {return 0;} // reject invalid particles scheduled for deletion; use pp[i].Mass (valid for all types) not cell[i].Mass (only valid for gas)
    int active_check = 0; // default to inactive //
    
#if defined(GALSF)
#if defined(SINGLE_STAR_SINK_DYNAMICS)
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    if(pp[i].Type == 5)
    {   // here we have type=5, treat as a sink particle/single-star
        if(pp[i].ProtoStellarStage != 7) {active_check += rt_get_lum_band_singlestar(i,mode,lum, pp, cell); /* stars and protostars */} else {active_check += rt_get_lum_band_agn(i,mode,lum, pp, cell); /* relics */}
        {int k; for(k=0;k<N_RT_FREQ_BINS;k++) {lum[k] *= All.StellarLuminosityFactor;}} // scales emission only: the source stays active, so accreted-photon reinjection is unaffected
    } else { // otherwise, treat as a stellar population particle
        active_check += rt_get_lum_band_stellarpopulation(i,mode,lum, pp, cell); // get luminosities for star particles assuming they represent IMF-averaged populations
    }
#else
    active_check += rt_get_lum_band_singlestar(i,mode,lum, pp, cell); // get luminosities for individual star/sink particles assuming they are protostars or stars
    {int k; for(k=0;k<N_RT_FREQ_BINS;k++) {lum[k] *= All.StellarLuminosityFactor;}}
#endif
#else
    active_check += rt_get_lum_band_stellarpopulation(i,mode,lum, pp, cell); // get luminosities for star particles assuming they represent IMF-averaged populations
#if defined(SINK_PARTICLES)
    active_check += rt_get_lum_band_agn(i,mode,lum, pp, cell); // get luminosities for BH/sink particles assuming they represent AGN
#endif
#endif
#endif
    if(mode < 0 && active_check) {return 1;} // if got a positive answer already, that's all we are checking here, we are done

    
#if defined(RT_CHEM_PHOTOION) && !defined(GALSF) /* Hydrogen and Helium ionizing bands; this is an idealized test-problem version implementation */
    if(pp[i].Type==4)
    {
        SET_ACTIVE_RT_CHECK(); double l_ion=All.IonizingLuminosityPerSolarMass_cgs * (pp[i].Mass * UNIT_MASS_IN_SOLAR) / UNIT_LUM_IN_CGS; // flux from star particles according to mass
#ifdef RT_ILIEV_TEST1
        l_ion = 5.0e48 * (rt_nu_eff_eV[RT_FREQ_BIN_H0]*ELECTRONVOLT_IN_ERGS) / UNIT_LUM_IN_CGS; // 5e48 ionizing photons per second -- constant for idealized test problem; photons carry rt_nu_eff_eV each, as the chemistry counts them //
#endif
        lum[RT_FREQ_BIN_H0] = l_ion; // default to all flux into single-band
#if defined(RT_PHOTOION_MULTIFREQUENCY)
        int i_vec[4] = {RT_FREQ_BIN_H0, RT_FREQ_BIN_He0, RT_FREQ_BIN_He1, RT_FREQ_BIN_He2}; // these will all be the same if not using multi-frequency module //
        int k; for(k=0;k<4;k++) {lum[i_vec[k]] = l_ion * rt_ion_precalc_stellar_luminosity_fraction[i_vec[k]];} // assign flux appropriately according to pre-tabulated result //
#endif
    }
#endif

    
#if defined(RT_GENERIC_USER_FREQ)   /* example code to be modified as-needed for custom RT problems */
    if(pp[i].Type == 4) // set this to whichever type you want to use for the specific sources in this band
    {
        SET_ACTIVE_RT_CHECK(); // flag that tells the code that indeed this particle should be active!
        lum[RT_FREQ_BIN_GENERIC_USER_FREQ] = 0; // set the actual luminosity here for your test problem!
#ifdef GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION /* assume special units for this problem, and that total mass of 'sources' is 1 */
        double m_total_expected = 1; // assume total mass of sources is 1, and we want to weight such that fractional emission per source is equal to their mass fraction
        double A_base = boxSize_X * boxSize_X; // area of the base of the box used for scaling to get the desired flux
#if (NUMDIMS == 3)
        A_base = boxSize_X * boxSize_Y;
#endif
        lum[RT_FREQ_BIN_GENERIC_USER_FREQ] = (pp[i].Mass/1.) * All.Vertical_Grain_Accel * C_LIGHT_CODE * ((All.Grain_Internal_Density/UNIT_DENSITY_IN_CGS)*(All.Grain_Size_Max/UNIT_LENGTH_IN_CGS)) * A_base / (0.75*All.Grain_Q_at_MaxGrainSize); // special behavior for particular test of stratified boxes compared to explicit dust opacities
#endif
    }
#endif

#if defined(RT_GREY_ABSORBER_TEST) /* test problem: every non-gas source emits L(t) in the grey band, whatever else it emits */
    if(pp[i].Type != 0)
    {
        SET_ACTIVE_RT_CHECK();
        lum[RT_FREQ_BIN_GENERIC_USER_FREQ] = All.GreyTest_Luminosity_Lsun * (SOLAR_LUM_CGS / UNIT_LUM_IN_CGS) * (1. + All.GreyTest_PulseAmplitude * sin(2.*M_PI*All.Time/All.GreyTest_PulsePeriod));
    }
#endif


#ifdef RADTRANSFER
    if(pp[i].Type == 0) /* generic sub routines for gas as a source term, should go at the very end of this routine */
    {
        SET_ACTIVE_RT_CHECK(); rt_get_lum_gas(i,lum, pp, cell); // optionally re-distributes cooling flux as a blackbody; but also where bands like free-free reside //
        int k; for(k=0;k<N_RT_FREQ_BINS;k++) {lum[k] += cell[i].Rad_Je[k];}
    }
#endif
    
    /* need to renormalize ALL sources for reduced speed of light */
    {int k; for(k=0;k<N_RT_FREQ_BINS;k++) {lum[k] *= (C_LIGHT_CODE_REDUCED/C_LIGHT_CODE);}}
    return active_check;
}


/***********************************************************************************************************/
/* calculate the opacity for use in radiation transport operations [in physical code units = Length^2/Mass]. this should
    be a total extinction opacity, i.e. kappa = kappa_scattering + kappa_absorption */
/***********************************************************************************************************/
double rt_kappa(int i, int k_freq, struct particle_data *pp, struct gas_cell_data *cell)
{
#if defined(RT_GREY_ABSORBER_TEST)
    if(k_freq==RT_FREQ_BIN_GENERIC_USER_FREQ) {return All.GreyTest_Kappa_cgs * UNIT_SURFDEN_IN_CGS;} /* constant grey opacity */
#endif
#if defined(RT_LTE_GREY)
    if(k_freq==RT_FREQ_BIN_GENERIC_USER_FREQ) /* absorption + scattering at the cell's density and gas temperature */
    {
        if(i < 0 || pp[i].Type != 0) {return (All.LTE_Kappa_Abs_cgs + All.LTE_Kappa_Scat_cgs) * UNIT_SURFDEN_IN_CGS;}
        double rho = cell[i].Density*All.cf_a3inv, T = rt_lte_gas_temperature(cell[i].InternalEnergyPred, rho);
        return rt_lte_kappa(0, rho, T) + rt_lte_kappa(1, rho, T);
    }
#endif

#if defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
#ifdef GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION /* special test problem implementation */
    return cell[i].Interpolated_Opacity[k_freq] + 1.e-3 * All.Dust_to_Gas_Mass_Ratio*0.75*All.Grain_Q_at_MaxGrainSize/((All.Grain_Internal_Density/UNIT_DENSITY_IN_CGS)*(All.Grain_Size_Max/UNIT_LENGTH_IN_CGS)); /* enforce minimum; note kappa in code units here so need to convert appropriately */
#endif
    return MIN_REAL_NUMBER + cell[i].Interpolated_Opacity[k_freq]; /* this is calculated in a different routine, just return it now */
#endif

#ifdef RT_CHEM_PHOTOION
    /* opacity to ionizing radiation for Petkova & Springel bands. note cooling.c or rt_update_chemistry is where ionization is actually calculated */
    double nH_over_Density = HYDROGEN_MASSFRAC / PROTONMASS_CGS * UNIT_MASS_IN_CGS;
    double kappa = nH_over_Density * (cell[i].HI + MIN_REAL_NUMBER) * rt_ion_sigma_HI[k_freq]; // note this is designed for specific applications: does not include dust, or free-free, or free-electron scattering contributions here, all of which can be important.
#if defined(RT_CHEM_PHOTOION_HE) && defined(RT_PHOTOION_MULTIFREQUENCY)
    kappa += nH_over_Density * ((cell[i].HeI + MIN_REAL_NUMBER) * rt_ion_sigma_HeI[k_freq] + (cell[i].HeII + MIN_REAL_NUMBER) * rt_ion_sigma_HeII[k_freq]);
    if(k_freq==RT_FREQ_BIN_He0)  {return kappa;}
    if(k_freq==RT_FREQ_BIN_He1)  {return kappa;}
    if(k_freq==RT_FREQ_BIN_He2)  {return kappa;}
#endif
    if(k_freq==RT_FREQ_BIN_H0)  {return kappa;}
#endif

#if defined(RT_HARD_XRAY) || defined(RT_SOFT_XRAY) || defined(RT_PHOTOELECTRIC) || defined (GALSF_FB_FIRE_RT_LONGRANGE) || defined(RT_NUV) || defined(RT_OPTICAL_NIR) || defined(RT_LYMAN_WERNER) || defined(RT_INFRARED) || defined(RT_FREEFREE)
    double fac = UNIT_SURFDEN_IN_CGS, Zfac, dust_to_metals_vs_standard, kappa_HHe; /* units */
    Zfac = 1.0; kappa_HHe=0.35; // assume solar metallicity, simple Thompson cross-section limit for various processes below
    dust_to_metals_vs_standard = return_dust_to_metals_ratio_vs_solar(i,0, pp, cell); // many of the dust opacities below will need this as the dimensionless dust-to-metals ratio normalized to the canonical Solar value of ~1/2
#ifdef METALS
    if(i>=0) {Zfac = pp[i].Metallicity[0]/All.SolarAbundances[0];}
#endif
#if defined(COOLING) && !defined(CHIMES)
    if(i>=0 && pp[i].Type==0) {kappa_HHe=0.02 + 0.35*cell[i].Ne;} // gas-cell field: a star (or i<0) keeps the ionized default
#endif

    
#ifdef RT_FREEFREE /* pure (grey, non-relativistic) Thompson scattering opacity + free-free absorption opacity. standard expressions here from Rybicki & Lightman. */
    if(k_freq==RT_FREQ_BIN_FREEFREE)
    {
        double T_eff=0.59*(cell[i].gamma_eos_value()-1.)*U_TO_TEMP_UNITS*cell[i].InternalEnergyPred, rho=cell[i].Density*All.cf_a3inv*UNIT_DENSITY_IN_CGS; // we're assuming fully-ionized gas with a simple equation-of-state here, nothing fancy, to get the temperature //
        double kappa_abs = 1.e30*rho*pow(T_eff,-3.5);
        return (0.35 + kappa_abs) * fac;
    }
#endif
#ifdef RT_HARD_XRAY
    /* opacity comes from H+He (Thompson) + metal ions. expressions here for metal ions come from integrating over the standard Morrison & McCammmon 1983 metal cross-sections for a standard slope gamma in the band */
    if(k_freq==RT_FREQ_BIN_HARD_XRAY) {return (0.53 + 0.27*Zfac) * fac;}
#endif
#ifdef RT_SOFT_XRAY
    /* opacity comes from H+He (Thompson) + metal ions. expressions here for metal ions come from integrating over the standard Morrison & McCammmon 1983 metal cross-sections for a standard slope gamma in the band */
    if(k_freq==RT_FREQ_BIN_SOFT_XRAY) {return (127. + 50.0*Zfac) * fac;}
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
    /* three-band (UV, OPTICAL, IR) approximate spectra for stars as used in the FIRE (Hopkins et al.) models. mean opacities here come from integrating over the Hopkins 2004 (Pei 1992) opacities versus wavelength for the large bands here, using a luminosity-weighted mean stellar spectrum from the same starburst99 models used to compute the stellar feedback */
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
#if defined(GALSF_ISMDUSTCHEM_MODEL)
    // Use either MW (FIRE-3 default) or SMC (FIRE-2 default) opacities depending on the evolved local dust population composition
    // If silicate mass / carbonaceous mass >= 5 use SMC opacities, else MW opacities.
    double sil_to_C = 0;
    if (i>=0 && pp[i].Type==0 && cell[i].ISMDustChem_Dust_Metal[0]>0 && cell[i].ISMDustChem_Dust_Species[1]>0) // gas-cell fields: a star (or i<0) takes the no-dust-information branch
    {sil_to_C = (cell[i].ISMDustChem_Dust_Metal[0] - cell[i].ISMDustChem_Dust_Species[1])/cell[i].ISMDustChem_Dust_Species[1];} // Everything that isn't carbonaceous dust is silicates for our purpose
    else {sil_to_C = 100;}
    if (sil_to_C >= 5)
    {
        if(k_freq==RT_FREQ_BIN_FIRE_UV)  {return DMAX(kappa_HHe, 1800.*(1.e-2 + Zfac*dust_to_metals_vs_standard)) * fac;} // floored at Thomson/neutral H opacities. effective wavelength here is at something like ~0.2 micron, but spans a broad range from ~0.09-0.36 microns.
        if(k_freq==RT_FREQ_BIN_FIRE_OPT) {return DMAX(kappa_HHe, 180.*(1.e-3 + Zfac*dust_to_metals_vs_standard)) * fac;} // floored at Thomson/bound-free/bound-bound H opacities [Kramer's-type law gives the 1e-3 'floor' effective here]. see O-NIR band notes below, effective wavelength here is ~R-band (0.36-3.4 micron is the rough range of the effective band)
        if(k_freq==RT_FREQ_BIN_FIRE_IR)  {return DMAX(kappa_HHe, 10*(1.e-3 + Zfac*dust_to_metals_vs_standard)) * fac;} // floored at Thomson/bound-free/bound-bound H opacities [Kramer's-type law gives the 1e-3 'floor' effective here]. this is updated to integrate through the 2007+ Draine+Li MW-like dust models, for a typical M101-like disk SED. slightly higher for e.g. M82-like with warmer dust. note this is a broad band, from ~3-300 micron, so contributions both from old-star direct IR emission and dust re-emission (warm and cold), which is why this is a bit higher than you would get for pure cold-dust re-emission.  
    }  
#endif
    if(k_freq==RT_FREQ_BIN_FIRE_UV)  {return DMAX(kappa_HHe, 800.*(1.e-2 + Zfac*dust_to_metals_vs_standard)) * fac;} // floored at Thomson/neutral H opacities. effective wavelength here is at something like ~0.2 micron, but spans a broad range from ~0.09-0.36 microns.
    if(k_freq==RT_FREQ_BIN_FIRE_OPT) {return DMAX(kappa_HHe, 180.*(1.e-3 + Zfac*dust_to_metals_vs_standard)) * fac;} // floored at Thomson/bound-free/bound-bound H opacities [Kramer's-type law gives the 1e-3 'floor' effective here]. see O-NIR band notes below, effective wavelength here is ~R-band (0.36-3.4 micron is the rough range of the effective band)
    if(k_freq==RT_FREQ_BIN_FIRE_IR)  {return DMAX(kappa_HHe, 6.5*(1.e-3 + Zfac*dust_to_metals_vs_standard)) * fac;} // floored at Thomson/bound-free/bound-bound H opacities [Kramer's-type law gives the 1e-3 'floor' effective here]. this is updated to integrate through the 2007+ Draine+Li MW-like dust models, for a typical M101-like disk SED. slightly higher for e.g. M82-like with warmer dust. note this is a broad band, from ~3-300 micron, so contributions both from old-star direct IR emission and dust re-emission (warm and cold), which is why this is a bit higher than you would get for pure cold-dust re-emission.
#endif
    if(k_freq==RT_FREQ_BIN_FIRE_UV)  {return (1800.) * fac;}
    if(k_freq==RT_FREQ_BIN_FIRE_OPT) {return (180.)  * fac;} /* note this is roughly equivalent to the specific extinction at R-band [bit higher in UBV, lower in IJHK] */
    if(k_freq==RT_FREQ_BIN_FIRE_IR)  {return (10.) * fac * (0.1 + Zfac);}
#endif
#ifdef RT_PHOTOELECTRIC
    /* opacity comes primarily from dust (ignoring H2 molecular opacities here). band is 8-13.6 eV [0.091-0.155 micron] (note overlap with LW band) */
    if(k_freq==RT_FREQ_BIN_PHOTOELECTRIC) {return DMAX(kappa_HHe, 720.*DMAX(1.e-4,Zfac*dust_to_metals_vs_standard)) * fac;} // depends rather sensitively on assumed input spectrum+dust composition (e.g. MW vs SMC-like), using 2007+ Draine+Li MW-like dust results here, weighted over a flat spectrum with 1/2 of the weight for the portion of the band which overlaps with LW.
#endif
#ifdef RT_LYMAN_WERNER
    /* opacity from molecular H2 and dust (dominant at higher-metallicity) should be included. band is 11.2-13.6 eV [0.111-0.155 micron] */
    if(k_freq==RT_FREQ_BIN_LYMAN_WERNER) {return DMAX(kappa_HHe, 900.*Zfac*dust_to_metals_vs_standard) * fac;} // just dust term for now, depends rather sensitively on assumed input spectrum+dust composition (e.g. MW vs SMC-like). using 2007+ Draine+Li MW-like dust results here, weighted by the LW cross-section and a flat spectrum in the range.
#endif
#ifdef RT_NUV
    /* opacity comes primarily from dust. effective waveband is 0.16-0.36 micron [~3.444-8 eV] */
    if(k_freq==RT_FREQ_BIN_NUV) {return DMAX(kappa_HHe, 480.*Zfac*dust_to_metals_vs_standard) * fac;} // depends rather sensitively on assumed input spectrum+dust composition (e.g. MW vs SMC-like), using 2007+ Draine+Li MW-like dust results here
#endif
#ifdef RT_OPTICAL_NIR
    /* opacity comes primarily from dust. effective waveband is 0.36-3 microns [~0.4133-3.444 eV], e.g. between U-K+ band  */
    if(k_freq==RT_FREQ_BIN_OPTICAL_NIR) {return DMAX(kappa_HHe, 180.*Zfac*dust_to_metals_vs_standard) * fac;} // this is close to the specific opacity at R-band, which you can treat very crudely as a sort of 'effective wavelength' for this
#endif
#ifdef RT_INFRARED
    /* IR with dust opacity */
    double T_min = get_min_allowed_dustIRrad_temperature();
    if(k_freq==RT_FREQ_BIN_INFRARED)
    {
        if(isnan(cell[i].Dust_Temperature)) {PRINT_WARNING("\n NaN dust temperature for cell-ID=%llu  \n", (unsigned long long) (long long)i /* particle index */); cell[i].Dust_Temperature = 1.e4;}
        if(isnan(cell[i].Radiation_Temperature)) {PRINT_WARNING("\n NaN gas temperature for cell-ID=%llu  \n", (unsigned long long) (long long)i /* particle index */);}
        if(cell[i].Dust_Temperature<=T_min) {cell[i].Dust_Temperature=T_min;} // reset baseline
        if(cell[i].Radiation_Temperature<=T_min) {cell[i].Radiation_Temperature=T_min;} // reset baseline
        double T_dust_em = cell[i].Dust_Temperature; // dust temperature in K //
        double Trad = cell[i].Radiation_Temperature; // radiation temperature in K //
        if((Trad <= 0) || (T_dust_em<=0)) {PRINT_WARNING("\n Cell-ID=%llu  has T_rad=%g and T_dust=%g\n", (unsigned long long) (long long)i /* particle index */, Trad, T_dust_em);}
        return rt_kappa_adaptive_IR_band(i,T_dust_em,Trad,0,0, pp, cell); // < 1500 K, dust is present; here first flag 0 uses the radiation temperature because we want to know the Planck-mean *absorption* opacity. Second flag 0 says to include both dust and gas opacities. In the subroutine, divide by fac because the function outputs in code units but we're working in CGS here.
        
    }
#endif
#endif    
    
    
    return 0;
}


/***********************************************************************************************************/
/* calculate absorbed fraction of opacity = 1-albedo = kappa_absorption / (kappa_scattering + kappa_absorption) needed for RT operations */
/***********************************************************************************************************/
double rt_absorb_frac_albedo(int i, int k_freq, struct particle_data *pp, struct gas_cell_data *cell)
{
#if defined(RT_GREY_ABSORBER_TEST)
    if(k_freq==RT_FREQ_BIN_GENERIC_USER_FREQ) {return 1.-1.e-6;} /* pure absorber */
#endif
#if defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) && defined(RT_GENERIC_USER_FREQ)
    if(k_freq==RT_FREQ_BIN_GENERIC_USER_FREQ) {return DMAX(1.e-6, DMIN(1.0 - 1.e-6, All.Grain_Absorbed_Fraction_vs_Total_Extinction));}
#endif

#ifdef RT_CHEM_PHOTOION
    if(k_freq==RT_FREQ_BIN_H0)  {return 1.-1.e-6;} /* negligible scattering for ionizing radiation */
#if defined(RT_CHEM_PHOTOION_HE) && defined(RT_PHOTOION_MULTIFREQUENCY)
    if(k_freq==RT_FREQ_BIN_He0 || k_freq==RT_FREQ_BIN_He1 || k_freq==RT_FREQ_BIN_He2)  {return 1.-1.e-6;}
#endif
#endif

#if defined(RT_HARD_XRAY) || defined(RT_SOFT_XRAY) || defined(RT_INFRARED) /* these have mixed opacities from dust(assume albedo=1/2), ionization(albedo=0), and Thompson (albedo=1) */
    double fac; fac = UNIT_SURFDEN_IN_CGS; /* units */
#ifdef RT_HARD_XRAY /* opacity comes from H+He (Thompson) + metal ions -- assume 0 scattering from ions, 1 from Thompson */
    if(k_freq==RT_FREQ_BIN_HARD_XRAY) {return 1.-0.5*(0. + DMIN(1.,0.35*fac/rt_kappa(i,k_freq, pp, cell)));}
#endif
#ifdef RT_SOFT_XRAY /* opacity comes from H+He (Thompson) + metal ions -- assume 0 scattering from ions, 1 from Thompson */
    if(k_freq==RT_FREQ_BIN_SOFT_XRAY) {return 1.-0.5*(0. + DMIN(1.,0.35*fac/rt_kappa(i,k_freq, pp, cell)));}
#endif
#ifdef RT_INFRARED /* opacity comes from gas + dust -- we have a whole separate set of flags in the subroutine to separate the absorption vs scattering opacity, use those, for consistency and accuracy */
    if(k_freq==RT_FREQ_BIN_INFRARED) {return rt_kappa_adaptive_IR_band(i,cell[i].Dust_Temperature,cell[i].Radiation_Temperature,-1,0, pp, cell) / (MIN_REAL_NUMBER + rt_kappa_adaptive_IR_band(i,cell[i].Dust_Temperature,cell[i].Radiation_Temperature,0,0, pp, cell));}
#endif
#endif
    
#ifdef RT_FREEFREE
    if(k_freq==RT_FREQ_BIN_FREEFREE)
    {
        double T_eff=0.59*(cell[i].gamma_eos_value()-1.)*U_TO_TEMP_UNITS*cell[i].InternalEnergyPred, rho=cell[i].Density*All.cf_a3inv*UNIT_DENSITY_IN_CGS, kappa_abs = 1.e30*rho*pow(T_eff,-3.5);
        return kappa_abs / (0.35 + kappa_abs);
    }
#endif
#if defined(RT_LTE_GREY)
    if(k_freq==RT_FREQ_BIN_GENERIC_USER_FREQ)
    {
        double k_a = All.LTE_Kappa_Abs_cgs, k_s = All.LTE_Kappa_Scat_cgs;
        if(i >= 0 && pp[i].Type == 0) {double rho = cell[i].Density*All.cf_a3inv, T = rt_lte_gas_temperature(cell[i].InternalEnergyPred, rho); k_a = rt_lte_kappa(0, rho, T); k_s = rt_lte_kappa(1, rho, T);}
        return (k_a > 0) ? k_a / (k_a + k_s) : 0;
    }
#endif

    return 0.5; /* default to assuming kappa_scattering = kappa_absorption (pretty reasonable for dust at most wavelengths) */
}




/* subroutine for 'rt_get_source_luminosity', with identical variables, for cases where the radiation
    represents IMF-averaged stellar populations, i.e. the sort of thing which would be used in galaxy simulations.
 */
int rt_get_lum_band_stellarpopulation(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(!((pp[i].Type == 4) || ((All.ComovingIntegrationOn==0)&&((pp[i].Type==2)||(pp[i].Type==3))))) {return 0;} // only star-type particles act in this subroutine //
    if(pp[i].Mass <= 0 || !isfinite(pp[i].Mass)) {return 0;} // use pp[i].Mass: cell[i].Mass is only valid for gas (Type==0)
    int active_check = 0; // default to inactive //
#if defined(GALSF) /* basically none of these modules make sense without the GALSF module active */
    double star_age = evaluate_stellar_age_Gyr(i), m_sol = pp[i].Mass * UNIT_MASS_IN_SOLAR;
    if((star_age<=0) || isnan(star_age)) {return 0;} // calculate stellar age, will be used below, and catch for bad values
#if (GALSF_FB_FIRE_STELLAREVOLUTION <= 2)
    if(star_age > 0.1) {return 0;} // old optimization, not really needed with how we do this now //
#endif

    
#if defined(GALSF_FB_FIRE_RT_LONGRANGE) /* three-band (UV, OPTICAL, IR) approximate spectra for stars as used in the FIRE (Hopkins et al.) models */
    SET_ACTIVE_RT_CHECK();
    double f_uv=All.PhotonMomentum_fUV, f_op=All.PhotonMomentum_fOPT;
    double L = evaluate_light_to_mass_ratio(star_age, i) * m_sol / UNIT_LUM_IN_SOLAR; if(L<=0 || isnan(L)) {L=0;}
    double sigma_eff = evaluate_NH_from_GradRho(pp[i].GradRho,pp[i].KernelRadius,pp[i].DensityAroundParticle,pp[i].NumNgb,0,i,pp); if((sigma_eff <= 0)||(isnan(sigma_eff))) {sigma_eff=0;} // sigma here is in code units
    if(star_age <= 0.0025) {f_op=0.09;} else {if(star_age <= 0.006) {f_op=0.09*(1+((star_age-0.0025)/0.004)*((star_age-0.0025)/0.004));} else {f_op=1-0.8410937/(1+sqrt((star_age-0.006)/0.3));}}
    /* note that the metallicity doing attenuation is the -gas- opacity around the star, while here we only know the stellar metallicity,
        so we use this as a guess, but this could substantially under-estimate opacities for old stars in MW-like galaxies. But for young stars (which dominate) this is generally ok. */
    double tau_uv = sigma_eff*rt_kappa(i,RT_FREQ_BIN_FIRE_UV, pp, cell); double tau_op = sigma_eff*rt_kappa(i,RT_FREQ_BIN_FIRE_OPT, pp, cell); // kappa returned in code units
    f_uv = (1-f_op)*(All.PhotonMomentum_fUV + (1-All.PhotonMomentum_fUV)/(1+0.8*tau_uv+0.85*tau_uv*tau_uv));
    f_op *= All.PhotonMomentum_fOPT + (1-All.PhotonMomentum_fOPT)/(1+0.8*tau_op+0.85*tau_op*tau_op); /* this is a fitting function for tau_disp~0.22 'tail' w. exp(-tau) 'core', removes expensive functions [f_uv = (1-f_op)*(All.PhotonMomentum_fUV + (1-All.PhotonMomentum_fUV)*exp(-tau_uv)); f_op *= All.PhotonMomentum_fOPT + (1-All.PhotonMomentum_fOPT)*exp(-tau_op);]
     :: accounting for leakage for P(tau) ~ exp(-|logtau/tau0|/sig), following Hopkins et al. 2011, we have: [f_uv = (1-f_op)*(All.PhotonMomentum_fUV + (1-All.PhotonMomentum_fUV)/ (1 + pow(tau_uv,1./(4.*tau_disp))/(3.*tau_disp) + pow(2.*tau_disp*tau_uv,1./tau_disp))); f_op *= All.PhotonMomentum_fOPT + (1-All.PhotonMomentum_fOPT)/ (1 + pow(tau_op,1./(4.*tau_disp))/(3.*tau_disp) + pow(2.*tau_disp*tau_op,1./tau_disp));] */
    lum[RT_FREQ_BIN_FIRE_UV]  = L * f_uv;
    lum[RT_FREQ_BIN_FIRE_OPT] = L * f_op;
    lum[RT_FREQ_BIN_FIRE_IR]  = L * (1-f_uv-f_op);
#endif
    
#if defined(RT_INFRARED) /* can add direct infrared sources, but default to no direct IR (just re-emitted light) */
    lum[RT_FREQ_BIN_INFRARED] = 0; //default to no direct IR (just re-emitted light)
#endif

#if defined(RT_OPTICAL_NIR) /* Optical-NIR approximate spectra for stars as used in the FIRE (Hopkins et al.) models */
    SET_ACTIVE_RT_CHECK();
    double f_op=0; if(star_age <= 0.0025) {f_op=0.09;} else {
        if(star_age <= 0.006) {f_op=0.09*(1+((star_age-0.0025)/0.004)*((star_age-0.0025)/0.004));} else {f_op=1-0.8410937/(1+sqrt((star_age-0.006)/0.3));}}
    lum[RT_FREQ_BIN_OPTICAL_NIR] = f_op * evaluate_light_to_mass_ratio(star_age, i) * m_sol / UNIT_LUM_IN_SOLAR;
#endif

#if defined(RT_NUV) /* Near-UV approximate spectra (UV/optical spectra, sub-photo-electric, but high-opacity) for stars as used in the FIRE (Hopkins et al.) models */
    SET_ACTIVE_RT_CHECK();
#if !defined(RT_OPTICAL_NIR)
    double f_op=0; if(star_age <= 0.0025) {f_op=0.09;} else {
        if(star_age <= 0.006) {f_op=0.09*(1+((star_age-0.0025)/0.004)*((star_age-0.0025)/0.004));} else {f_op=1-0.8410937/(1+sqrt((star_age-0.006)/0.3));}}
#endif
    lum[RT_FREQ_BIN_NUV] = (1-f_op) * evaluate_light_to_mass_ratio(star_age, i) * m_sol / UNIT_LUM_IN_SOLAR;
#endif

#if defined(RT_PHOTOELECTRIC) /* photo-electric bands (8-13.6 eV, specifically): below is from integrating the spectra from STARBURST99 with the Geneva40 solar-metallicity + lower tracks */
    SET_ACTIVE_RT_CHECK();
    double l_band_pe, x_age_pe = star_age / 3.4e-3; // converts to code units, and defines age relative to convenient break time
    if(x_age_pe <= 1) {l_band_pe = 1.07e36 * (1.+x_age_pe*x_age_pe) * m_sol / UNIT_LUM_IN_CGS;}
        else {l_band_pe = 2.14e36 / (x_age_pe * sqrt(x_age_pe)) * m_sol / UNIT_LUM_IN_CGS;} // 0.1 solar, with nebular. very weak metallicity dependence, with slightly slower decay in time for lower-metallicity pops; effect smaller than binaries
    lum[RT_FREQ_BIN_PHOTOELECTRIC] = l_band_pe; // band luminosity //
#endif
    
#if defined(RT_LYMAN_WERNER)  /* lyman-werner bands (11.2-13.6 eV, specifically): below is from integrating the spectra from STARBURST99 with the Geneva40 solar-metallicity + lower tracks */
    SET_ACTIVE_RT_CHECK();
    double l_band_lw, x_age_lw = star_age / 3.4e-3; // converts to code units, and defines age relative to convenient break time
    if(x_age_lw <= 1) {l_band_lw = 0.429e36 * (1.+x_age_lw*x_age_lw) * m_sol / UNIT_LUM_IN_CGS;}
        else {l_band_lw = 0.962e36 * pow(x_age_lw,-1.6) * exp(-x_age_lw/117.6) * m_sol / UNIT_LUM_IN_CGS;} // 0.1 solar, with nebular. very weak metallicity dependence, with slightly slower decay in time for lower-metallicity pops; effect smaller than binaries
    lum[RT_FREQ_BIN_LYMAN_WERNER] = l_band_lw; // band luminosity //
#endif

#if defined(RT_CHEM_PHOTOION)   /* Hydrogen and Helium ionizing bands */
    SET_ACTIVE_RT_CHECK();
    double l_ion = particle_ionizing_luminosity_in_cgs(i) / UNIT_LUM_IN_CGS; /* calculate ionizing flux based on actual stellar or BH physics */
    lum[RT_FREQ_BIN_H0] = l_ion; // default to putting everything into a single band //
#if defined(RT_PHOTOION_MULTIFREQUENCY)
    int i_vec[4] = {RT_FREQ_BIN_H0, RT_FREQ_BIN_He0, RT_FREQ_BIN_He1, RT_FREQ_BIN_He2}; // these will all be the same if not using multi-frequency module //
    int k; for(k=0;k<4;k++) {lum[i_vec[k]] = l_ion * rt_ion_precalc_stellar_luminosity_fraction[i_vec[k]];} // assign flux appropriately according to pre-tabulated result //
#endif
#endif

#if defined(RT_HARD_XRAY) || defined(RT_SOFT_XRAY) /* soft and hard X-rays for e.g. Compton heating by X-ray binaries */
    SET_ACTIVE_RT_CHECK();
    double L_HMXBs=0; if(star_age > 0.01) {L_HMXBs = 1.0e29 / (star_age*star_age);}
#if defined(RT_SOFT_XRAY)
    lum[RT_FREQ_BIN_SOFT_XRAY] = (8.2e27 + 0.4*L_HMXBs) * m_sol / UNIT_LUM_IN_CGS; // LMXBs+HMXBs
#endif
#if defined(RT_HARD_XRAY)
    lum[RT_FREQ_BIN_HARD_XRAY] = (6.3e27 + 0.6*L_HMXBs) * m_sol / UNIT_LUM_IN_CGS; // LMXBs+HMXBs
#endif
#endif
    
#endif
    return active_check;
}



/* subroutine for 'rt_get_source_luminosity', with identical variables, for cases where the radiation
   represents flux from sink particles representing AGN, i.e. the sort of thing which would be used in galaxy simulations.
*/
int rt_get_lum_band_agn(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(pp[i].Type != 5) {return 0;} // only go forward for BH-type particles
    if(pp[i].Mass <= 0 || !isfinite(pp[i].Mass)) {return 0;} // use pp[i].Mass: cell[i].Mass is only valid for gas (Type==0)
    int active_check = 0; // default to inactive //
#if defined(SINK_PARTICLES)
    double l_bol = sink_lum_bol(pp[i].Sink_Mdot,pp[i].Mass,i); if(l_bol <= 0) {return 0;} // no accretion luminosity -- no point in going further!
    // corrections below follow  Shen, PFH, et al. 2020 to account for alpha-ox and template spectrum to get AGN set in different bands as a function of bolometric luminosity. functional form very similar to Hopkins, Richards, & Hernquist 2007, but updated values. //
    double lbol_lsun = l_bol * UNIT_LUM_IN_SOLAR, R_opt_xr; // luminosity in physical code units //
    double f_xr_0=0.0461795, R_xr_opt = pow(lbol_lsun/1.e10,0.026) / (0.0455713 + 0.140974*pow(lbol_lsun/1.e10,0.304)), Rfxr=R_xr_opt*f_xr_0; // x-ray to optical ratio normalized to its value at Lbol=1e13 solar
    if(Rfxr > 0.5) {R_xr_opt /= pow(1.+Rfxr*Rfxr*Rfxr*Rfxr, 0.25);} // this just prevents unphysical divergences
    R_opt_xr = (1.-R_xr_opt*f_xr_0) / (1.-f_xr_0); // this corrects the IR/optical/UV portion of the spectrum
    
#if defined(RT_INFRARED) /* special mid-through-far infrared band, which includes IR radiation temperature evolution */
    SET_ACTIVE_RT_CHECK(); lum[RT_FREQ_BIN_INFRARED] = 0.273 * R_opt_xr * l_bol;
#endif
#if defined(RT_OPTICAL_NIR) /* Optical-NIR approximate spectra for stars as used in the FIRE (Hopkins et al.) models; from 0.41-3.4 eV */
    SET_ACTIVE_RT_CHECK(); lum[RT_FREQ_BIN_OPTICAL_NIR] = 0.181 * R_opt_xr * l_bol;
#endif
#if defined(RT_NUV) /* Near-UV approximate spectra (UV/optical spectra, sub-photo-electric, but high-opacity) for stars as used in the FIRE (Hopkins et al.) models; from 3.4-8 eV */
    SET_ACTIVE_RT_CHECK(); lum[RT_FREQ_BIN_NUV] = 0.141 * R_opt_xr * l_bol;
#endif
#ifdef RT_PHOTOELECTRIC /* photo-electric bands (8-13.6 eV, specifically): below is from integrating the spectra from STARBURST99 with the Geneva40 solar-metallicity + lower tracks */
    SET_ACTIVE_RT_CHECK(); lum[RT_FREQ_BIN_PHOTOELECTRIC] = 0.117 * R_opt_xr * l_bol; // broad band here [note can 2x-count with LW because that is a sub-band, but include it b/c need to total for dust PE heating
#endif
#ifdef RT_LYMAN_WERNER  /* lyman-werner bands (11.2-13.6 eV, specifically): below is from integrating the spectra from STARBURST99 with the Geneva40 solar-metallicity + lower tracks */
    SET_ACTIVE_RT_CHECK(); lum[RT_FREQ_BIN_LYMAN_WERNER] = 0.0443 * R_opt_xr * l_bol;
#endif
#if defined(RT_CHEM_PHOTOION)   /* Hydrogen and Helium ionizing bands */
    SET_ACTIVE_RT_CHECK();
#if defined(RT_PHOTOION_MULTIFREQUENCY)
    lum[RT_FREQ_BIN_H0]  = 0.1130 * R_opt_xr * l_bol; // total ionizing flux: 13.6-24.6
    lum[RT_FREQ_BIN_He0] = 0.0820 * R_opt_xr * l_bol; // total ionizing flux: 24.6-54.5
    lum[RT_FREQ_BIN_He1] = 0.0111 * R_opt_xr * l_bol; // total ionizing flux: 54.5-70
    lum[RT_FREQ_BIN_He2] = 0.0243 * R_opt_xr * l_bol; // total ionizing flux: 70-500
#else
    lum[RT_FREQ_BIN_H0] = 0.230 * R_opt_xr * l_bol; // total ionizing flux
#endif
#endif
#if defined(RT_SOFT_XRAY) /* soft x-ray 0.5-2 keV band, for compton heating */
    SET_ACTIVE_RT_CHECK(); lum[RT_FREQ_BIN_SOFT_XRAY] = 0.00803 * R_xr_opt * l_bol;
#endif
#if defined(RT_HARD_XRAY) /* hard x-ray 2-10+ keV band, for compton heating; since used for that we include some higher-frequence radiation as well */
    SET_ACTIVE_RT_CHECK(); lum[RT_FREQ_BIN_HARD_XRAY] = 2.33 * 0.0113 * R_xr_opt * l_bol; // [2.33 factor is extrapolating to include -ultra-hard- X-rays beyond 10keV, useful for some Compton heating estimates]
#endif
    /* note: once account for 2x-counting of LW and PE bands above, this adds up to almost the entire Lbol, but fraction ~ 0.0236 * R_xr_opt * l_bol remains, divided between radio [radio-quiet agn here] and gamma-rays */


#endif
    return active_check;
}



/* subroutine for 'rt_get_source_luminosity', with identical variables, for cases where the radiation
   represents flux from individual sink or star particles representing individual stars or protostars,
   i.e. the sort of thing which would be used in star or planet formation simulations.
*/
int rt_get_lum_band_singlestar(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(pp[i].Type < 4) {return 0;} // only go forward with star or sink-type particles
    if(pp[i].Mass <= 0 || !isfinite(pp[i].Mass)) {return 0;} // use pp[i].Mass: cell[i].Mass is only valid for gas (Type==0)
    int active_check = 0, k; // default to inactive //
    
#if defined(RT_INFRARED) /* special mid-through-far infrared band, which includes IR radiation temperature evolution */
    SET_ACTIVE_RT_CHECK(); k=RT_FREQ_BIN_INFRARED; lum[k]=stellar_lum_in_band(i,All.RHD_bins_nu_min_ev[k],All.RHD_bins_nu_max_ev[k], pp, cell);
#endif
#if defined(RT_OPTICAL_NIR) /* Optical-NIR approximate spectra for stars as used in the FIRE (Hopkins et al.) models; from 0.41-3.4 eV */
    SET_ACTIVE_RT_CHECK(); k=RT_FREQ_BIN_OPTICAL_NIR; lum[k]=stellar_lum_in_band(i,All.RHD_bins_nu_min_ev[k],All.RHD_bins_nu_max_ev[k], pp, cell);
#endif
#if defined(RT_NUV) /* Near-UV approximate spectra (UV/optical spectra, sub-photo-electric, but high-opacity) for stars as used in the FIRE (Hopkins et al.) models; from 3.4-8 eV */
    SET_ACTIVE_RT_CHECK(); k=RT_FREQ_BIN_NUV; lum[k]=stellar_lum_in_band(i,All.RHD_bins_nu_min_ev[k],All.RHD_bins_nu_max_ev[k], pp, cell);
#endif
#ifdef RT_PHOTOELECTRIC /* photo-electric bands (8-13.6 eV, specifically): below is from integrating the spectra from STARBURST99 with the Geneva40 solar-metallicity + lower tracks */
    SET_ACTIVE_RT_CHECK(); k=RT_FREQ_BIN_PHOTOELECTRIC; lum[k]=stellar_lum_in_band(i,All.RHD_bins_nu_min_ev[k],All.RHD_bins_nu_max_ev[k], pp, cell); // broad band here [note can 2x-count with LW because that is a sub-band, but include it b/c need to total for dust PE heating
#endif
#ifdef RT_LYMAN_WERNER  /* lyman-werner bands (11.2-13.6 eV, specifically): below is from integrating the spectra from STARBURST99 with the Geneva40 solar-metallicity + lower tracks */
    SET_ACTIVE_RT_CHECK(); k=RT_FREQ_BIN_LYMAN_WERNER; lum[k]=stellar_lum_in_band(i,All.RHD_bins_nu_min_ev[k],All.RHD_bins_nu_max_ev[k], pp, cell);
#endif
#if defined(GALSF_FB_FIRE_RT_LONGRANGE) && defined(RADTRANSFER) /* set of FIRE default bands, if used here for stars as well, though currently not cross-linked with some of the other physics */
    SET_ACTIVE_RT_CHECK(); k=RT_FREQ_BIN_FIRE_UV; lum[k]=stellar_lum_in_band(i,All.RHD_bins_nu_min_ev[k],All.RHD_bins_nu_max_ev[k], pp, cell);
    k=RT_FREQ_BIN_FIRE_OPT; lum[k]=stellar_lum_in_band(i,All.RHD_bins_nu_min_ev[k],All.RHD_bins_nu_max_ev[k], pp, cell);
    k=RT_FREQ_BIN_FIRE_IR; lum[k]=stellar_lum_in_band(i,All.RHD_bins_nu_min_ev[k],All.RHD_bins_nu_max_ev[k], pp, cell);
#endif
#if defined(RT_CHEM_PHOTOION)   /* Hydrogen and Helium ionizing bands */
    SET_ACTIVE_RT_CHECK();
#if defined(RT_PHOTOION_MULTIFREQUENCY)
    int i_vec[4] = {RT_FREQ_BIN_H0, RT_FREQ_BIN_He0, RT_FREQ_BIN_He1, RT_FREQ_BIN_He2}; // these will all be the same if not using multi-frequency module //
    for(k=0;k<4;k++) {lum[i_vec[k]] = stellar_lum_in_band(i,All.RHD_bins_nu_min_ev[i_vec[k]],All.RHD_bins_nu_max_ev[i_vec[k]], pp, cell);} // integrate between band boundaries, defined in global 'nu' in eV
#else
    SET_ACTIVE_RT_CHECK(); k=RT_FREQ_BIN_H0; lum[k]=stellar_lum_in_band(i,All.RHD_bins_nu_min_ev[k],All.RHD_bins_nu_max_ev[k], pp, cell); // total ionizing flux
#ifdef RT_STARBENCH_TEST
    lum[RT_FREQ_BIN_H0] = 1e49 * (rt_nu_eff_eV[RT_FREQ_BIN_H0]*ELECTRONVOLT_IN_ERGS) / UNIT_LUM_IN_CGS;
#endif
#endif
#endif

#ifdef RT_SOFT_XRAY
    /* currently assume zero here, need to add function here if desired from XRBs or coronal activity, b/c model assumes a thermal spectrum which will give null */
#endif
#ifdef RT_HARD_XRAY
    /* currently assume zero here, need to add function here if desired from XRBs or coronal activity, b/c model assumes a thermal spectrum which will give null */
#endif
#ifdef RT_FREEFREE
    /* negligible free-free emissivity from stars here */
#endif
#ifdef RT_GENERIC_USER_FREQ
    /* code whatever is desired */
#endif

    return active_check;
}




/* this initializes the list of the effective min and max frequencies associated with each waveband, to be used throughout the code */
void rt_define_effective_frequencies_in_bands(void)
{
    /* initialize the table that contains the effective wavelengths of all the different bansd we are actually evolving */
    int k; double rhd_bins_nu_min_ev[N_RT_FREQ_BINS], rhd_bins_nu_max_ev[N_RT_FREQ_BINS]; for(k=0;k<N_RT_FREQ_BINS;k++) {rhd_bins_nu_min_ev[k]=0; rhd_bins_nu_max_ev[k]=MAX_REAL_NUMBER;}
#ifdef RT_CHEM_PHOTOION
#if defined(RT_PHOTOION_MULTIFREQUENCY)
    int i_vec[4] = {RT_FREQ_BIN_H0, RT_FREQ_BIN_He0, RT_FREQ_BIN_He1, RT_FREQ_BIN_He2};
    rhd_bins_nu_min_ev[i_vec[3]]=rt_ion_nu_min[i_vec[3]]; rhd_bins_nu_max_ev[i_vec[3]]=500; for(k=0;k<3;k++) {rhd_bins_nu_min_ev[i_vec[k]]=rt_ion_nu_min[i_vec[k]]; rhd_bins_nu_max_ev[i_vec[k]]=rt_ion_nu_min[i_vec[k+1]];}
#else
    k=RT_FREQ_BIN_H0; rhd_bins_nu_min_ev[k]=13.6; rhd_bins_nu_max_ev[k]=500;
#endif
#endif
#ifdef RT_SOFT_XRAY
    k=RT_FREQ_BIN_SOFT_XRAY; rhd_bins_nu_min_ev[k]=500; rhd_bins_nu_max_ev[k]=2000;
#endif
#ifdef RT_HARD_XRAY
    k=RT_FREQ_BIN_HARD_XRAY; rhd_bins_nu_min_ev[k]=2000; rhd_bins_nu_max_ev[k]=10000;
#endif
#ifdef RT_PHOTOELECTRIC
    k=RT_FREQ_BIN_PHOTOELECTRIC; rhd_bins_nu_min_ev[k]=8; rhd_bins_nu_max_ev[k]=13.6;
#endif
#ifdef RT_LYMAN_WERNER
    k=RT_FREQ_BIN_LYMAN_WERNER; rhd_bins_nu_min_ev[k]=11.2; rhd_bins_nu_max_ev[k]=13.6;
#endif
#ifdef RT_NUV
    k=RT_FREQ_BIN_NUV; rhd_bins_nu_min_ev[k]=3.444; rhd_bins_nu_max_ev[k]=8.;
#endif
#ifdef RT_OPTICAL_NIR
    k=RT_FREQ_BIN_OPTICAL_NIR; rhd_bins_nu_min_ev[k]=0.4133; rhd_bins_nu_max_ev[k]=3.444;
#endif
#ifdef RT_GENERIC_USER_FREQ
    k=RT_FREQ_BIN_GENERIC_USER_FREQ; rhd_bins_nu_min_ev[k]=0; rhd_bins_nu_max_ev[k]=MAX_REAL_NUMBER;
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
    k=RT_FREQ_BIN_FIRE_UV; rhd_bins_nu_min_ev[k]=3.444; rhd_bins_nu_max_ev[k]=13.6;
    k=RT_FREQ_BIN_FIRE_OPT; rhd_bins_nu_min_ev[k]=0.365; rhd_bins_nu_max_ev[k]=3.444;
    k=RT_FREQ_BIN_FIRE_IR; rhd_bins_nu_min_ev[k]=0.01; rhd_bins_nu_max_ev[k]=0.365;
#endif
#ifdef RT_INFRARED
    k=RT_FREQ_BIN_INFRARED; rhd_bins_nu_min_ev[k]=0.001; rhd_bins_nu_max_ev[k]=0.4133;
#endif
#ifdef RT_FREEFREE
    k=RT_FREQ_BIN_FREEFREE; rhd_bins_nu_min_ev[k]=0; rhd_bins_nu_max_ev[k]=MAX_REAL_NUMBER;
#endif
    for(k=0;k<N_RT_FREQ_BINS;k++) {All.RHD_bins_nu_min_ev[k]=rhd_bins_nu_min_ev[k]; All.RHD_bins_nu_max_ev[k]=rhd_bins_nu_max_ev[k];}
}



#endif // #if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)






/***********************************************************************************************************
 *
 * ROUTINES WHICH DO NOT NEED TO BE MODIFIED SHOULD GO BELOW THIS BREAK
 *
 *  (these routines may depend on the RT solver or other numerical choices, but below here, place routines 
 *    which shouldn't needed to be hard-coded for different assumptions about the bands of the RT module, etc)
 *
 ***********************************************************************************************************/



/***********************************************************************************************************/
/* rate of photon absorption [absorptions per unit time per photon]: this, times the timestep dt, times the photon energy density E,
    gives the change in the energy density from absorptions (the sink term) */
/***********************************************************************************************************/
#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)
double rt_absorption_rate(int i, int k_freq, struct particle_data *pp, struct gas_cell_data *cell)
{
    /* should be equal to (c_reduced * Kappa_opacity * rho) */
    return (C_LIGHT_CODE_REDUCED) * rt_absorb_frac_albedo(i,k_freq, pp, cell) * (rt_kappa(i,k_freq, pp, cell) * cell[i].Density*All.cf_a3inv);
}
#endif 




#ifdef RADTRANSFER

/***********************************************************************************************************/
/* returns the photon diffusion coefficient = fluxlimiter * speed_of_light[reduced] / (kappa_opacity * density)  [physical units] */
/***********************************************************************************************************/
double rt_diffusion_coefficient(int i, int k_freq, struct gas_cell_data *cell)
{
    return cell[i].flux_limiter(k_freq) * C_LIGHT_CODE_REDUCED / (1.e-45 + cell[i].Rad_Kappa[k_freq] * cell[i].Density*All.cf_a3inv);
}



/***********************************************************************************************************/
/* calculate the eddington tensor according to the different closure option[s] adopted */
/***********************************************************************************************************/
void rt_eddington_update_calculation(int j, struct gas_cell_data *cell)
{
#ifdef RT_OTVET
    return; /* eddington tensor is calculated elsewhere [in the gravity subroutine]: don't mess with it here! */
#endif
#if defined(RT_M1) && !defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
    /* calculate the eddington tensor with the M1 closure */
    int k_freq, k; double fmag_j, V_j_inv = CellP[j].Density / P[j].Mass; Vec3<double> n_flux_j;
    for(k_freq=0;k_freq<N_RT_FREQ_BINS;k_freq++)
    {
        n_flux_j = {};
        Vec3<double> flux_vol = CellP[j].Rad_Flux[k_freq] * V_j_inv;
        fmag_j = flux_vol.norm_sq();
        if(fmag_j <= 0) {fmag_j=0;} else {fmag_j=sqrt(fmag_j); n_flux_j = flux_vol/fmag_j;}
        double f_chifac = fmag_j / (MIN_REAL_NUMBER + C_LIGHT_CODE_REDUCED * CellP[j].Rad_E_gamma[k_freq] * V_j_inv);
        if(f_chifac < 0) {f_chifac=0;}
        if(fmag_j <= 0) {f_chifac = 0;}
        // restrict values of f_chifac to physical range.
        double f_min = 0.01, f_max = 0.9999;
        if(f_chifac < f_min) {f_chifac = f_min;}
        if(f_chifac > f_max) {f_chifac = f_max;}
        double chi_j = (3.+4.*f_chifac*f_chifac) / (5. + 2.*sqrt(4. - 3.*f_chifac*f_chifac));
        double chifac_iso_j = 0.5 * (1.-chi_j);
        double chifac_n_j = 0.5 * (3.*chi_j-1.);
        for(k=0;k<3;k++) for(int k2=k;k2<3;k2++) {CellP[j].ET[k_freq][k][k2] = chifac_n_j * n_flux_j[k]*n_flux_j[k2];}
        CellP[j].ET[k_freq][0][0] += chifac_iso_j; CellP[j].ET[k_freq][1][1] += chifac_iso_j; CellP[j].ET[k_freq][2][2] += chifac_iso_j;
    }
    return;
#endif
#ifdef RT_FLUXLIMITEDDIFFUSION
    /* always assume the isotropic eddington tensor */
    int k_freq; for(k_freq=0;k_freq<N_RT_FREQ_BINS;k_freq++) {CellP[j].ET[k_freq].set_isotropic(1./3.);}
    return;
#endif

    /* if nothing is set, default to guess the isotropic eddington tensor */
    {int k_freq; for(k_freq=0;k_freq<N_RT_FREQ_BINS;k_freq++) {CellP[j].ET[k_freq].set_isotropic(1./3.);}}
    return;
}


/* eddington_tensor_dot_vector: now replaced by SymmetricTensor2::matvec() */




/***********************************************************************************************************/
/***********************************************************************************************************/
/*
  routine which does the drift/kick operations on radiation quantities. separated here because we use a non-trivial
    update to deal with potentially stiff absorption terms (could be done more rigorously with something fully implicit in this 
    step, in fact). 
    mode = 0 == kick operation (update the conserved quantities)
    mode = 1 == predict/drift operation (update the predicted quantities)
 */
/***********************************************************************************************************/
#if defined(RT_DIAG_IR_DOUBLE_COUNT) && defined(RT_INFRARED)
/* Energy accounting for the IR kick, written by task 0 to <OutputDir>/rt_ir_diag.txt every RT_DIAG_IR_DOUBLE_COUNT
   sync points (every one if no value is given). Per row: energy that reached the IR band through E_abs_tot_toIR,
   injected sink luminosity (c_red/c-scaled) integrated over the interval, gas thermal energy, radiation energy per
   band, then the energy that entered or left each band through each channel since the previous row (rt_diag_add), the
   gas energy change in the cooling step and the cooling radiation offered to the bands before limiters. The kick source
   is the band's (Rad_Je + Dt_Rad_E_gamma) dt: transport, which sums to zero over the box, plus the radiation work
   terms. Inert otherwise. */
static double rt_diag_ir_donated = 0, rt_diag_lum_dt = 0; /* local sums since the last row */
static double rt_diag_chan[RT_DIAG_NCHAN][N_RT_FREQ_BINS], rt_diag_cool_gas = 0, rt_diag_cool_rad_offered = 0;
/* rt_cool_diag.txt: per row, sums since the previous row; columns named in the header. gas_*: gas thermal energy gained (code units, true
   c); the cooling-step terms are those of the converged-u CoolingRate call times nH^2/rho dt M, so gas_dE_cooling - gas_Q_dt is the
   backward-Euler residual and gas_unrouted the net heating exchanged with no band. band_*, deu_*: band energy (code units, reduced-c
   clock); band_clip_*: what each cooling-return limiter withheld. gas_IR_share_K1/K2: IR gas share given to the gas by the
   opening/closing half-kick, in band units (the split is not tracked under TRANSPORT_SUBCYCLE); gas_DtIE_discarded: the
   DtInternalEnergy the hydro pre-loop drops, as energy over a half-step. */
static double rt_diag_sc_sum[RT_DIAG_NSC];
static const char *rt_diag_sc_names[RT_DIAG_NSC] = {"gas_dE_cooling", "gas_Q_dt", "gas_DtIE_term", "gas_DtIE_code_dt", "gas_thick_limiter",
    "gas_mol", "gas_mol_heating_part", "gas_dust_coupling", "gas_metal", "gas_HHe", "gas_compton", "gas_CR", "gas_photoelectric",
    "gas_ion_heating", "gas_heat_total", "gas_lambda_total", "gas_routed", "gas_unrouted", "band_offered_NUV", "band_offered_IR",
    "band_returned_NUV", "band_returned_IR", "band_clip_max_10uM", "band_clip_max_deu", "band_clip_max_zero", "band_clip_min_099E",
    "band_clip_min_deu", "band_clip_min_zero", "deu_work", "deu_radabs", "n_deu_touse_pos", "n_cool", "band_coolstep_dust_abs_IR",
    "band_coolstep_dust_abs_nonIR", "band_coolstep_dust_emit", "band_coolstep_dust_coupling", "band_kick_dust_reemit",
    "band_kick_dust_emit_implied", "band_kick_dust_coupling_implied", "M_cool", "MT_gas", "MT_dust_cool", "MT_rad", "M_kick",
    "MT_dust_kick", "MT_gas_kick", "gas_kick_dE", "band_kick_dE", "gas_DtIE_discarded", "gas_IR_share_K1", "gas_IR_share_K2", "gas_IR_exchange"};
int rt_diag_kick_mode = 0;
thread_local struct rt_diag_cool_terms rt_diag_cr;
static thread_local double rt_diag_dc_last[4]; /* dust_dE_cooling's last absorption (IR, other bands), emission, gas coupling */
void rt_diag_sc(int idx, double v)
{
#ifdef _OPENMP
#pragma omp atomic
#endif
    rt_diag_sc_sum[idx] += v;
}
static void rt_diag_ir_add_donated(double de)
{
#ifdef _OPENMP
#pragma omp atomic
#endif
    rt_diag_ir_donated += de;
}
void rt_diag_add(int channel, int k, double de)
{
    double *x = (channel == RT_DIAG_COOL_GAS) ? &rt_diag_cool_gas : ((channel == RT_DIAG_COOL_OFFERED) ? &rt_diag_cool_rad_offered : &rt_diag_chan[channel][k]);
#ifdef _OPENMP
#pragma omp atomic
#endif
    *x += de;
}
void rt_diag_ir_double_count_report(void)
{
    static double t_last = -1, t_row = -1; static long long n_call = 0; static FILE *fd = NULL;
    int i, k, c, stride = ((RT_DIAG_IR_DOUBLE_COUNT+0) > 1) ? (RT_DIAG_IR_DOUBLE_COUNT+0) : 1;
    double lum_now = 0, lum_fac = 1, dt = (t_last < 0) ? 0 : All.Time - t_last; t_last = All.Time;
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
    for(i=0;i<NumPart;i++) {if((P[i].Type==5) && (P[i].Mass>0)) {lum_now += P[i].StarLuminosity_Solar;}}
    lum_fac = All.StellarLuminosityFactor; // injected, unlike the L_sinks column
#endif
    rt_diag_lum_dt += lum_now * lum_fac / UNIT_LUM_IN_SOLAR * (C_LIGHT_CODE_REDUCED/C_LIGHT_CODE) * dt;
    if((n_call++ % stride) != 0) {return;}
    const int nv = 5 + (1+RT_DIAG_NCHAN)*N_RT_FREQ_BINS + 2, nall = nv + RT_DIAG_NSC;
    double loc[nall], glob[nall]; for(i=0;i<nall;i++) {loc[i] = 0;}
    for(i=0;i<RT_DIAG_NSC;i++) {loc[nv+i] = rt_diag_sc_sum[i]; rt_diag_sc_sum[i] = 0;}
    loc[0] = rt_diag_ir_donated; loc[1] = rt_diag_lum_dt; loc[2] = lum_now;
    for(i=0;i<NumPart;i++) {if((P[i].Type==0) && (P[i].Mass>0)) {loc[3] += P[i].Mass*CellP[i].InternalEnergy; loc[4] += P[i].Mass; for(k=0;k<N_RT_FREQ_BINS;k++) {loc[5+k] += CellP[i].Rad_E_gamma[k];}}}
    for(c=0;c<RT_DIAG_NCHAN;c++) {for(k=0;k<N_RT_FREQ_BINS;k++) {loc[5+(1+c)*N_RT_FREQ_BINS+k] = rt_diag_chan[c][k]; rt_diag_chan[c][k] = 0;}}
    loc[nv-2] = rt_diag_cool_gas; loc[nv-1] = rt_diag_cool_rad_offered;
    rt_diag_ir_donated = rt_diag_lum_dt = rt_diag_cool_gas = rt_diag_cool_rad_offered = 0;
    MPI_Reduce(loc, glob, nall, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    if(ThisTask != 0) {return;}
    static FILE *fd_sc = NULL;
    if(!fd_sc)
    {
        char buf[MAX_PATH_BUFFERSIZE_TOUSE]; snprintf(buf, MAX_PATH_BUFFERSIZE_TOUSE, "%srt_cool_diag.txt", All.OutputDir);
        if((fd_sc = fopen(buf, "a"))) {fprintf(fd_sc, "# time"); for(i=0;i<RT_DIAG_NSC;i++) {fprintf(fd_sc, " %s", rt_diag_sc_names[i]);} fprintf(fd_sc, "\n");}
    }
    if(fd_sc) {fprintf(fd_sc, "%.12g", All.Time); for(i=0;i<RT_DIAG_NSC;i++) {fprintf(fd_sc, " %.12g", glob[nv+i]);} fprintf(fd_sc, "\n"); fflush(fd_sc);}
    if(!fd)
    {
        char buf[MAX_PATH_BUFFERSIZE_TOUSE]; snprintf(buf, MAX_PATH_BUFFERSIZE_TOUSE, "%srt_ir_diag.txt", All.OutputDir);
        if(!(fd = fopen(buf, "a"))) {return;}
        fprintf(fd, "# time dt_row E_donated_toIR L_inj_dt L_sinks_Lsun E_thermal_gas M_gas E_rad[0..%d] absorbed[0..%d] donated_in[0..%d] "
                "IR_gas_share[0..%d] cooling_to_band[0..%d] injected[0..%d] kick_source[0..%d] cooling_gas_dE cooling_rad_offered   (code "
                "units; dt_row = time since the previous row; channel columns are sums over that interval)\n", N_RT_FREQ_BINS-1,
                N_RT_FREQ_BINS-1, N_RT_FREQ_BINS-1, N_RT_FREQ_BINS-1, N_RT_FREQ_BINS-1, N_RT_FREQ_BINS-1, N_RT_FREQ_BINS-1);
    }
    fprintf(fd, "%.12g %.12g", All.Time, (t_row < 0) ? 0 : All.Time - t_row);
    for(i=0;i<nv;i++) {fprintf(fd, " %.12g", glob[i]);}
    fprintf(fd, "\n"); fflush(fd); t_row = All.Time;
}
#endif

#ifdef RT_OPEN_BOX_BOUNDARY
/* energy deleted at and entering through the box faces, summed over the kicks; written to <OutputDir>/rt_open_boundary.txt */
static double rt_open_boundary_sum[2][N_RT_FREQ_BINS];
void rt_open_boundary_tally(int k, double de_out, double de_in)
{
#ifdef _OPENMP
#pragma omp atomic
#endif
    rt_open_boundary_sum[0][k] += de_out;
#ifdef _OPENMP
#pragma omp atomic
#endif
    rt_open_boundary_sum[1][k] += de_in;
}
void rt_open_boundary_report(void)
{
    static FILE *fd = NULL; int i, k; double loc[3*N_RT_FREQ_BINS], glob[3*N_RT_FREQ_BINS];
    for(k=0;k<N_RT_FREQ_BINS;k++) {loc[k] = rt_open_boundary_sum[0][k]; loc[N_RT_FREQ_BINS+k] = rt_open_boundary_sum[1][k]; loc[2*N_RT_FREQ_BINS+k] = 0;}
    for(i=0;i<NumPart;i++) {if(P[i].Type==0 && P[i].Mass>0) {for(k=0;k<N_RT_FREQ_BINS;k++) {loc[2*N_RT_FREQ_BINS+k] += CellP[i].Rad_E_gamma[k];}}}
    MPI_Reduce(loc, glob, 3*N_RT_FREQ_BINS, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    if(ThisTask != 0) {return;}
    if(!fd)
    {
        char buf[MAX_PATH_BUFFERSIZE_TOUSE]; snprintf(buf, MAX_PATH_BUFFERSIZE_TOUSE, "%srt_open_boundary.txt", All.OutputDir);
        if(!(fd = fopen(buf, "a"))) {return;}
        fprintf(fd, "# time deleted[0..%d] entered[0..%d] E_rad[0..%d]  (code units; deleted <= 0 and entered >= 0 are summed since the start of this run)\n", N_RT_FREQ_BINS-1, N_RT_FREQ_BINS-1, N_RT_FREQ_BINS-1);
    }
    fprintf(fd, "%.12g", All.Time); for(k=0;k<3*N_RT_FREQ_BINS;k++) {fprintf(fd, " %.12g", glob[k]);} fprintf(fd, "\n"); fflush(fd);
}
#endif

void rt_update_driftkick(int i, double dt_entr, int mode, struct particle_data *pp, struct gas_cell_data *cell)
{
#if defined(RT_EVOLVE_ENERGY) || defined(RT_EVOLVE_INTENSITIES)
    int kf, k_tmp, vel_changed = 0; double total_erad_emission_minus_absorption = 0;
#if defined(RT_EVOLVE_INTENSITIES)
    for(kf=0;kf<N_RT_FREQ_BINS;kf++) {cell[i].Rad_E_gamma[kf]=0; for(k_tmp=0;k_tmp<N_RT_INTENSITY_BINS;k_tmp++) {cell[i].Rad_E_gamma[kf]+=RT_INTENSITY_BINS_DOMEGA*cell[i].Rad_Intensity[kf][k_tmp];}}
    double de_emission_minus_absorption_saved[N_RT_FREQ_BINS][N_RT_INTENSITY_BINS]; // save this for use below
#endif
#ifdef RT_INFRARED
    double E_abs_tot_toIR = 0;/* energy absorbed in other bands is transfered to IR, by default: track it here */
    double Rad_E_gamma_tot = 0; // dust temperature defined by total radiation energy density //
    {int j; for(j=0;j<N_RT_FREQ_BINS;j++) {Rad_E_gamma_tot += cell[i].Rad_E_gamma[j];}}
    double a_rad_inverse=C_LIGHT_CGS/(4.*5.67e-5), vol_inv_phys=(cell[i].Density*All.cf_a3inv/cell[i].Mass), u_gamma = Rad_E_gamma_tot * vol_inv_phys * UNIT_PRESSURE_IN_CGS; // photon energy density in CGS //
    double Dust_Temperature_4 = u_gamma * a_rad_inverse; // estimated effective temperature of local rad field in equilibrium with dust emission. note that for our definitions, rad energy density has its 'normal' value independent of RSOL, so Tdust should as well; emission -and- absorption are both lower by a factor of RSOL, but these cancel in the Tdust4 here //
#if !defined(COOLING) // if cooling is active, don't reset this here, because it needs to include the gas coupling term which will be self-consistently calculated there
    cell[i].Dust_Temperature = sqrt(sqrt(Dust_Temperature_4)); // just set this to the local radiation equilibrium temperature
#endif
    double T_min = get_min_allowed_dustIRrad_temperature();
    if(cell[i].Dust_Temperature <= T_min) {cell[i].Dust_Temperature = T_min;} // dust temperature shouldn't be below CMB
    double IRBand_opacity_fraction_from_gas_absorption = 0; // needed below to know what fraction is immediately re-radiated or not
    double T_gas = cell[i].Dust_Temperature;
#ifdef COOLING
    T_gas = cell[i].temperature();
#endif
#endif

    for(k_tmp=0; k_tmp<N_RT_FREQ_BINS; k_tmp++)
    {
#ifdef RT_INFRARED
        // need to do IR last after summing absorption from other bands //
        if(RT_FREQ_BIN_INFRARED < N_RT_FREQ_BINS-1) {if(kf == RT_FREQ_BIN_INFRARED) {kf = N_RT_FREQ_BINS-1;} if(kf == N_RT_FREQ_BINS-1) {kf = RT_FREQ_BIN_INFRARED;}}
#endif
#if defined(RT_EVOLVE_INTENSITIES)
        int k_angle; for(k_angle=0;k_angle<N_RT_INTENSITY_BINS;k_angle++)
#endif
        {
            kf = k_tmp; // normal loop
            double e0, dt_e_gamma_band=0, total_de_dt=0, a0_abs = -rt_absorption_rate(i,kf, pp, cell);
#ifdef RT_LTE_GREY
            if(kf == RT_FREQ_BIN_GENERIC_USER_FREQ) {a0_abs = 0;} /* absorption and emission are the gas exchange below */
#endif
#if defined(RT_EVOLVE_INTENSITIES)
            if(mode==0) {e0 = RT_INTENSITY_BINS_DOMEGA*cell[i].Rad_Intensity[kf][k_angle];} else {e0 = RT_INTENSITY_BINS_DOMEGA*cell[i].Rad_Intensity_Pred[kf][k_angle];}
            dt_e_gamma_band = RT_INTENSITY_BINS_DOMEGA*cell[i].Dt_Rad_Intensity[kf][k_angle];
#else
            if(mode==0) {e0 = cell[i].Rad_E_gamma[kf];} else {e0 = cell[i].Rad_E_gamma_Pred[kf];}
            dt_e_gamma_band = cell[i].Dt_Rad_E_gamma[kf];
#if defined(RT_OPEN_BOX_BOUNDARY) && !defined(RT_CONSERVATIVE_EXCHANGE)
            if((mode==0) && (dt_entr>0)) {rt_open_boundary_tally(kf, cell[i].Dt_Rad_E_gamma_Edge[0][kf]*dt_entr, cell[i].Dt_Rad_E_gamma_Edge[1][kf]*dt_entr);}
#endif
#endif
#ifdef RT_CONSERVATIVE_EXCHANGE
#ifdef RT_INFRARED
            double dt_T_weighted_IR_exch = 0;
#endif
            if((mode==0) && (dt_entr!=0)) /* a kick applies the booked exchange, not the exchange rate; what is left is for the next kick */
            {
                dt_e_gamma_band -= cell[i].Dt_Rad_E_gamma_Exch[kf];
#ifdef RT_INFRARED
                if(kf == RT_FREQ_BIN_INFRARED) {dt_T_weighted_IR_exch = -cell[i].Dt_Rad_E_gamma_T_weighted_IR_Exch;}
#endif
                if(dt_entr > 0) /* a reversed kick leaves the booked exchange alone */
                {
                    double dE_kick = cell[i].dRad_E_gamma_Exch[kf] - cell[i].dRad_E_gamma_Exch_Open[kf];
                    cell[i].dRad_E_gamma_Exch[kf] = cell[i].dRad_E_gamma_Exch_Open[kf]; cell[i].dRad_E_gamma_Exch_Open[kf] = 0;
                    dt_e_gamma_band += dE_kick / dt_entr;
#ifdef RT_OPEN_BOX_BOUNDARY
                    { /* the exchange with outside the box, booked and applied as the pair exchanges are, and tallied as it is applied */
                        double dE_edge[2]; int m;
                        for(m=0;m<2;m++) {dE_edge[m] = cell[i].dRad_E_gamma_Edge[m][kf] - cell[i].dRad_E_gamma_Edge_Open[m][kf]; cell[i].dRad_E_gamma_Edge[m][kf] = cell[i].dRad_E_gamma_Edge_Open[m][kf]; cell[i].dRad_E_gamma_Edge_Open[m][kf] = 0;}
                        dt_e_gamma_band += (dE_edge[0] + dE_edge[1]) / dt_entr;
                        rt_open_boundary_tally(kf, dE_edge[0], dE_edge[1]);
                    }
#endif
#ifdef RT_INFRARED
                    if(kf == RT_FREQ_BIN_INFRARED)
                    {
                        double dT_kick = cell[i].dRad_E_gamma_T_weighted_IR_Exch - cell[i].dRad_E_gamma_T_weighted_IR_Exch_Open;
                        cell[i].dRad_E_gamma_T_weighted_IR_Exch = cell[i].dRad_E_gamma_T_weighted_IR_Exch_Open; cell[i].dRad_E_gamma_T_weighted_IR_Exch_Open = 0;
                        dt_T_weighted_IR_exch += dT_kick / dt_entr;
                    }
#endif
                }
            }
#endif
#ifdef RT_COMOVING
            double ET_dotdot_GradVcom = cell[i].ET[kf].double_contract(cell[i].Gradients.Velocity);
            double VolP_dotdot_GradV = e0 * ET_dotdot_GradVcom * All.cf_a2inv; // convert to physical units and multiply by radiation energy density to get into appropriate units
            dt_e_gamma_band += (C_LIGHT_CODE_REDUCED/C_LIGHT_CODE) * (-VolP_dotdot_GradV); // account for RSOL term here as usual
#endif
            total_de_dt = cell[i].Rad_Je[kf] + dt_e_gamma_band;

#ifdef RT_INFRARED
            if(kf == RT_FREQ_BIN_INFRARED)
            {
                if((mode==0) && (dt_e_gamma_band!=0) && (dt_entr>0)) // only update temperatures on kick operations //
                {
                    // advected radiation changes temperature of radiation field, before absorption //
                    double dE_fac = dt_e_gamma_band * dt_entr; // change in energy from advection
                    double dTE_fac = cell[i].Dt_Rad_E_gamma_T_weighted_IR * dt_entr; // T-weighted change from advection
#ifdef RT_CONSERVATIVE_EXCHANGE
                    dTE_fac += dt_T_weighted_IR_exch * dt_entr;
#endif
                    double dE_abs = -e0 * (1. - exp(a0_abs*dt_entr)); // change in energy from absorption
                    /* mixing cannot heat the cell above the hotter of its own and the incoming radiation. The net sums cannot give that bound
                       (inflow at the donors' temperature less outflow at this cell's: for radiation streaming through they nearly cancel) */
                    double T_inflow = 0; if(cell[i].Dt_Rad_E_gamma_T_weighted_IR_inflow > 0) {T_inflow = cell[i].Dt_Rad_E_gamma_IR_inflow / cell[i].Dt_Rad_E_gamma_T_weighted_IR_inflow;}
                    double T_max = DMAX(cell[i].Radiation_Temperature , T_inflow);
                    /* limit a net loss of more than half the content, which could leave the last radiation at a spurious temperature. A net gain
                       is not limited: T_max bounds the result, and scaling the gain down would label all the energy received with a temperature
                       mixed from only part of it */
                    double rfac=1; if(dE_fac < -0.5*(e0+dE_abs)) {rfac=fabs(0.5*(e0+dE_abs))/fabs(dE_fac);}
                    dE_fac*=rfac; dTE_fac*=rfac;
                    
                    cell[i].Radiation_Temperature = (e0 + dE_fac) / (MIN_REAL_NUMBER + DMAX(0., e0 / cell[i].Radiation_Temperature + dTE_fac));
                    cell[i].Radiation_Temperature = DMIN(cell[i].Radiation_Temperature, T_max);
                    cell[i].Radiation_Temperature = DMAX(cell[i].Radiation_Temperature, DMAX(T_min, MIN_REAL_NUMBER)); // numerator above can go non-positive in extreme dynamic-range regimes (e.g. e0 -> 0); floor before use so log10(<=0)=NaN cannot propagate into the opacity table lookup
                    a0_abs = -rt_absorption_rate(i,kf, pp, cell); // update absorption rate using the new radiation temperature //
                }
                double total_absorption_rate = E_abs_tot_toIR + fabs(a0_abs)*e0; // add the summed absorption and equate to dust emission //
#ifdef COOLING
                cell[i].Dust_Temperature = rt_eqm_dust_temp(i, T_gas, total_absorption_rate * vol_inv_phys * C_LIGHT_CODE / C_LIGHT_CODE_REDUCED, pp, cell);
#endif
                if(cell[i].Dust_Temperature < T_min) {cell[i].Dust_Temperature = T_min;}
#if defined(RT_DIAG_IR_DOUBLE_COUNT) && defined(COOLING)
                if((mode==0) && (dt_entr>0)) { /* dust emission and gas coupling at the kick's Tdust, over this kick, in band units */
                    double Td = cell[i].Dust_Temperature, rho_k = cell[i].Density*All.cf_a3inv, f_band = dt_entr * (C_LIGHT_CODE_REDUCED/C_LIGHT_CODE) / vol_inv_phys;
                    double nH_k = HYDROGEN_MASSFRAC * UNIT_DENSITY_IN_CGS * rho_k / PROTONMASS_CGS;
                    double emit_vol = 4.*5.67e-5/(UNIT_PRESSURE_IN_CGS*UNIT_VEL_IN_CGS) * rho_k * rt_kappa_adaptive_IR_band(i, Td, Td, 1, 1, pp, cell) * pow(Td,4);
                    double couple_vol = gas_dust_heating_coeff(i, T_gas, Td, pp, cell) * nH_k * nH_k / (UNIT_PRESSURE_IN_CGS/UNIT_TIME_IN_CGS) * (T_gas - Td);
                    rt_diag_sc(RT_DIAG_SC_DK_EMIT_IMPLIED, emit_vol*f_band); rt_diag_sc(RT_DIAG_SC_DK_COUPLE_IMPLIED, couple_vol*f_band);
                    rt_diag_sc(RT_DIAG_SC_M_KICK, cell[i].Mass); rt_diag_sc(RT_DIAG_SC_MT_DUST_KICK, cell[i].Mass*Td); rt_diag_sc(RT_DIAG_SC_MT_GAS_KICK, cell[i].Mass*T_gas);
                }
#endif
                double Tdust_eff = cell[i].Dust_Temperature, Trad_eff = cell[i].Radiation_Temperature;
                double kappa_gas = rt_kappa_adaptive_IR_band(i,Tdust_eff,Trad_eff,-1,-1, pp, cell), kappa_total = rt_kappa_adaptive_IR_band(i,Tdust_eff,Trad_eff,0,0, pp, cell);
                IRBand_opacity_fraction_from_gas_absorption = kappa_gas / (kappa_total + MIN_REAL_NUMBER); /* gas absorption opacity only, relative to total opacity (all sources+scattering) */
                double total_emission_rate = total_absorption_rate * (1.-IRBand_opacity_fraction_from_gas_absorption) + cell[i].Rad_Je[kf]; /* we will re-radiate this much because the component due to gas-dust coupling is accounted for in the cooling loop */
                total_de_dt = E_abs_tot_toIR + cell[i].Rad_Je[kf] + dt_e_gamma_band;
                if((mode==0) && (Tdust_eff <= MAX_DUST_TEMP)) // only update temperatures on kick operations and Tdust is meaningful //
                {
                    /* dust absorption and re-emission brings T_rad towards T_dust: */
                    double T_max = DMAX(DMAX(Trad_eff , Tdust_eff), T_gas); /* should not exceed either initial temperature */
                    double frac_unabsorbed = exp(-fabs(a0_abs*dt_entr));
                    double e_absorbed = E_abs_tot_toIR*dt_entr + e0*(1.-frac_unabsorbed);
                    double e_unabsorbed = e0*frac_unabsorbed + DMAX(dt_e_gamma_band*dt_entr, 0); /* include incoming radiation, which has already been used to corect Trad, but outgoing doesn't modify T */
                    double etot_em_gas = e_absorbed * IRBand_opacity_fraction_from_gas_absorption + cell[i].Rad_Je[kf]*dt_entr;
                    double etot_em_dust = e_absorbed * (1.-IRBand_opacity_fraction_from_gas_absorption);
                    double Trad_new = (e_unabsorbed + etot_em_gas + etot_em_dust + MIN_REAL_NUMBER) / (MIN_REAL_NUMBER + e_unabsorbed/Trad_eff + etot_em_gas/DMAX(Trad_eff,T_gas) + etot_em_dust/Tdust_eff);
                    cell[i].Radiation_Temperature = DMIN( Trad_new , T_max );
                }
                if(cell[i].Radiation_Temperature < T_min) {cell[i].Radiation_Temperature = T_min;} // radiation temperature shouldn't be below CMB
            }
#endif
            
            /*---------------------------------------------------------------------------------------------------
             the following block is for absorption and special behavior where
             photons absorbed in one band are re-radiated [or up/down-scattered] into another.
             this must be hard-coded to maintain conservation (as opposed to treated as a source term)
             -----------------------------------------------------------------------------------------------------*/
            /* do not cap tau here: that also caps the step-averaging factor (1-e^-tau)/tau, so thick cells keep too many photons; large tau is handled below */
            double abs_0 = DMAX(0,fabs(a0_abs)*dt_entr); double slabfac = slab_averaging_function(abs_0); double e_abs_0=exp(-abs_0); if(abs_0>100.) {e_abs_0=0;}
            /* since we're taking exponentials and inverses of some large numbers here, need to be careful not to let floating point errors cause nan's */
            if((dt_entr <= 0.)||(a0_abs >= 0.)||(abs_0 <= 0.)) {abs_0=0.; slabfac=e_abs_0=1.;} else {if(abs_0 < 1.e-5) {slabfac=1.-0.5*abs_0; e_abs_0 = 1.-abs_0;} else {if(abs_0 > 100.) {slabfac = 1./abs_0; e_abs_0 = 0.;}}}
            double e0_postabs = e0*e_abs_0, de_postabs = total_de_dt * dt_entr * slabfac, f_min = 0.01;
            if(e0_postabs+de_postabs < f_min*e0_postabs) {slabfac *= fabs((1.-f_min)*e0_postabs)/(fabs(de_postabs)+MIN_REAL_NUMBER);}
            
            double ef = e0 * e_abs_0 + total_de_dt * dt_entr * slabfac; // gives exact solution for dE/dt = -E*abs + de , the 'reduction factor' appropriately suppresses the source term //
#ifdef RT_INFRARED
            if(isnan(ef)) {PRINT_WARNING("\n ef energy prediction is NaN for cell-ID=%llu, e0=%g e_abs_0=%g abs_0=%g a0_abs=%g total_de_dt=%g dt_entr=%g slabfac=%g Trad=%g Tdust=%g\n", (unsigned long long) (long long)i /* particle index */,e0, e_abs_0,abs_0, a0_abs, total_de_dt,dt_entr,slabfac,cell[i].Radiation_Temperature,cell[i].Dust_Temperature);}
#else
            if(isnan(ef)) {PRINT_WARNING("\n ef energy prediction is NaN for cell-ID=%llu, e0=%g e_abs_0=%g abs_0=%g a0_abs=%g total_de_dt=%g dt_entr=%g slabfac=%g\n", (unsigned long long) (long long)i /* particle index */,e0, e_abs_0,abs_0, a0_abs, total_de_dt,dt_entr,slabfac);}
#endif
            if(ef < 0) {ef=0;}
#ifdef RT_LTE_GREY
            if((kf == RT_FREQ_BIN_GENERIC_USER_FREQ) && (dt_entr > 0)) {ef = rt_lte_exchange(i, ef, dt_entr, mode, cell);} /* after transport: Lie splitting */
#endif
            double de_abs = e0 + total_de_dt * dt_entr - ef; // energy removed by absorption alone
            double de_emission_minus_absorption = (ef - DMAX(0, (e0 + dt_e_gamma_band * dt_entr * slabfac))); // total change, relative to what we would get with just advection (positive = net energy increase in the gas)
            if((dt_entr <= 0) || (de_abs <= 0)) {de_abs = 0;}
            
#if defined(RT_RAD_PRESSURE_FORCES) && defined(RT_COMPGRAD_EDDINGTON_TENSOR) && !defined(RT_EVOLVE_FLUX) && !defined(RT_RADPRESSURE_IN_HYDRO)
            // for OTVET/FLD methods, need to apply radiation pressure term here so can limit this b/c just based on a gradient which is not flux-limited [as in hydro operators] //
            {
                double radacc[3]={0}, rmag=0, vel_i[3], L_particle = pp[i].Get_Particle_Size()*All.cf_atime; // particle effective size/slab thickness
                double Sigma_particle = cell[i].Mass / (M_PI*L_particle*L_particle), abs_per_kappa_dt = C_LIGHT_CODE_REDUCED * (cell[i].Density*All.cf_a3inv) * dt_entr; // effective surface density through particle & fractional absorption over timestep
                double f_kappa_abs = rt_absorb_frac_albedo(i,kf, pp, cell); // get albedo, we'll need this below
                double slabfac_rp=1; if(check_if_absorbed_photons_can_be_reemitted_into_same_band(kf)==0) {slabfac_rp=slab_averaging_function(f_kappa_abs*cell[i].Rad_Kappa[kf]*Sigma_particle) * slab_averaging_function(f_kappa_abs*cell[i].Rad_Kappa[kf]*abs_per_kappa_dt);} // reduction factor for absorption over dt
                int kx; for(kx=0;kx<3;kx++)
                {
                    radacc[kx] = -dt_entr * slabfac_rp * cell[i].flux_limiter(kf) * (cell[i].Gradients.Rad_E_gamma_ET[kf][kx] / cell[i].Density) / All.cf_atime; // naive radiation-pressure calc for FLD methods [physical units]
                    rmag += radacc[kx]*radacc[kx]; // compute magnitude
                    if(mode==0) {vel_i[kx]=(C_LIGHT_CODE_REDUCED/C_LIGHT_CODE)*pp[i].Vel[kx]/All.cf_atime;} else {vel_i[kx]=(C_LIGHT_CODE_REDUCED/C_LIGHT_CODE)*cell[i].VelPred[kx]/All.cf_atime;} // [for comoving] note this is the 'effective' u appearing in the RHD equations for an RSOL, care needed with these factors!
                }
                if(rmag > 0)
                {
                    rmag = sqrt(rmag); for(kx=0;kx<3;kx++) {radacc[kx] /= rmag;} // normalize
                    double rmag_max = de_abs / (cell[i].Mass * C_LIGHT_CODE_REDUCED * (MIN_REAL_NUMBER + f_kappa_abs)); // limit magnitude to absorbed photon momentum
                    if(check_if_absorbed_photons_can_be_reemitted_into_same_band(kf)==0) {if(rmag > rmag_max) {rmag=rmag_max;}}
#if defined(RT_ENABLE_R15_GRADIENTFIX)
                    rmag = rmag_max; // set to maximum (optically thin limit)
#endif
                    double work_band = 0;
                    for(kx=0;kx<3;kx++)
                    {
                        double radacc_eff = radacc[kx] * rmag; // re-normalize according to the criterion above
                        work_band += vel_i[kx] * radacc_eff * cell[i].Mass; // PdV work done by photons [absorbed ones are fully-destroyed, so their loss of energy and momentum is already accounted for by their deletion in this limit //
                        if(mode==0) {double dv_rt=radacc_eff*All.cf_atime; pp[i].Vel[kx]+=dv_rt; pp[i].dp[kx]+=dv_rt*cell[i].Mass; vel_changed=1;} else {cell[i].VelPred[kx] += radacc_eff * All.cf_atime;}
                    }
                    double d_egy_rad = (2.*f_kappa_abs-1.)*work_band , d_egy_int = -2.*f_kappa_abs*work_band * (C_LIGHT_CODE/C_LIGHT_CODE_REDUCED); // correct for rsol factor above which reduced vel_i by rsol; -only- add back this term for gas
                    if(mode==0) {cell[i].InternalEnergy += d_egy_int;} else {cell[i].InternalEnergyPred += d_egy_int;}
#if defined(RT_EVOLVE_INTENSITIES)
                    {int k_q; for(k_q=0;k_q<N_RT_INTENSITY_BINS;k_q++) {if(mode==0) {cell[i].Rad_Intensity[kf][k_q]+=d_egy_rad/RT_INTENSITY_BINS_DOMEGA;} else {cell[i].Rad_Intensity_Pred[kf][k_q]+=d_egy_rad/RT_INTENSITY_BINS_DOMEGA;}}}
#else
                    if(mode==0) {cell[i].Rad_E_gamma[kf]+=d_egy_rad;} else {cell[i].Rad_E_gamma_Pred[kf]+=d_egy_rad;}
#endif
                }
            }
#endif
            
            int donation_target_bin = rt_get_donation_target_bin(kf); // frequency into which the photons will be deposited, if any //
#ifdef RT_INFRARED
            if((donation_target_bin == RT_FREQ_BIN_INFRARED) && (kf != RT_FREQ_BIN_INFRARED)) {E_abs_tot_toIR += de_abs/(MIN_REAL_NUMBER + dt_entr);} /* donor bin is yourself in the IR - some self-absorption is re-emitted, but this is handled explicitly below, so don't need to include it in sum here */
            if(donation_target_bin == RT_FREQ_BIN_INFRARED) {donation_target_bin = -1;} /* already reaches the IR band as E_abs_tot_toIR, the source term of its update (IR is processed last): donating it too would count it twice */
            if(kf==RT_FREQ_BIN_INFRARED) {
#ifdef COOLING
                ef += de_abs; /* all of it is re-emitted here: the band's exchange with the gas through the gas-phase opacity is integrated
                    over the whole step in the cooling solve (rt_ir_gas_exchange_rate); taken per kick it is capped at the band's content */
#else
                ef = e0 + total_de_dt * dt_entr; // previous version: assumes all self-absorption is re-emitted
#endif
            } /* donor bin is yourself in the IR - just need to decide what to do with the photons */
#endif
            // isotropically re-emit the donated radiation into the target bin[s] //
#if defined(RT_DIAG_IR_DOUBLE_COUNT) && defined(RT_INFRARED)
            if((mode==0) && (dt_entr>0)) {
                rt_diag_add(RT_DIAG_ABSORBED, kf, de_abs); if(donation_target_bin >= 0) {rt_diag_add(RT_DIAG_DONATED_IN, donation_target_bin, de_abs);}
                rt_diag_add(RT_DIAG_KICK_SOURCE, kf, (cell[i].Rad_Je[kf] + dt_e_gamma_band) * dt_entr);
#ifdef COOLING
                if(kf==RT_FREQ_BIN_INFRARED) {rt_diag_sc(RT_DIAG_SC_DK_REEMIT, de_abs);}
#endif
            }
#endif
#if defined(RT_EVOLVE_INTENSITIES)
            // this is the leading-order (isotropic) emission-absorption step, i.e. the psi_a * (j_e - I) term in the intensity equation. solved by the methods above to deal generically with stiff emission-absorption problems, re-used below if needed //
            if(donation_target_bin >= 0) {int k_q; for(k_q=0;k_q<N_RT_INTENSITY_BINS;k_q++) {if(mode==0) {cell[i].Rad_Intensity[donation_target_bin][k_q] += de_abs/RT_INTENSITY_BINS_DOMEGA;} else {cell[i].Rad_Intensity_Pred[donation_target_bin][k_q] += de_abs/RT_INTENSITY_BINS_DOMEGA;}}}
            if(ef < 0) {ef=0;}
            if(mode==0) {cell[i].Rad_Intensity[kf][k_angle] = ef/RT_INTENSITY_BINS_DOMEGA;} else {cell[i].Rad_Intensity_Pred[kf][k_angle] = ef/RT_INTENSITY_BINS_DOMEGA;}
#else
            if(donation_target_bin >= 0) {if(mode==0) {cell[i].Rad_E_gamma[donation_target_bin] += de_abs;} else {cell[i].Rad_E_gamma_Pred[donation_target_bin] += de_abs;}}
            if(ef < 0) {ef=0;}

            if(mode==0) {cell[i].Rad_E_gamma[kf] = ef;} else {cell[i].Rad_E_gamma_Pred[kf] = ef;}
#endif

#if defined(RT_EVOLVE_FLUX)
            int k_dir; double f_mag=0, E_rad_forflux=0, vdot_h[3]={0}, vel_i[3]={0}, DeltaFluxEff[3]={0}, rho=cell[i].Density*All.cf_a3inv; E_rad_forflux=0.5*(e0+ef); // use energy density averaged over this update for the operation below
            for(k_dir=0;k_dir<3;k_dir++) {if(mode==0) {vel_i[k_dir]=RSOL_CORRECTION_FACTOR_FOR_VELOCITY_TERMS*pp[i].Vel[k_dir]/All.cf_atime;} else {vel_i[k_dir]=RSOL_CORRECTION_FACTOR_FOR_VELOCITY_TERMS*cell[i].VelPred[k_dir]/All.cf_atime;}} // need gas velocity at this time [effective v - note RSOL terms]
            double teqm_inv = cell[i].Rad_Kappa[kf] * rho * C_LIGHT_CODE_REDUCED + MIN_REAL_NUMBER; // physical code units of 1/time, defines characteristic timescale for coming to equilibrium flux. see notes for CR second-order module for details. //
            {Vec3<double> v_i{vel_i[0],vel_i[1],vel_i[2]}; Vec3<double> vdh = E_rad_forflux * (v_i + cell[i].ET[kf].matvec(v_i)); vdot_h[0]=vdh[0]; vdot_h[1]=vdh[1]; vdot_h[2]=vdh[2];} // calculate P_rad term and eI term, multiply by radiation energy //
#ifdef RT_COMPGRAD_EDDINGTON_TENSOR // definitely favor this for greater accuracy and reduced noise //
            for(k_dir=0;k_dir<3;k_dir++) {DeltaFluxEff[k_dir] -= (cell[i].Mass/rho) * (C_LIGHT_CODE_REDUCED*C_LIGHT_CODE_REDUCED/teqm_inv) * cell[i].Gradients.Rad_E_gamma_ET[kf][k_dir]*All.cf_a3inv/All.cf_atime;} // here we compute the nabla.pressure_gradient_tensor term from gradients directly, and use this in the next step after multiplying the flux equation by (tilde[c]^2/dt_eqm_inv) and working in dimensionless time units
#else
            for(k_dir=0;k_dir<3;k_dir++) {DeltaFluxEff[k_dir] += (cell[i].Dt_Rad_Flux[kf][k_dir]/teqm_inv);} // the nabla.pressure_gradient_tensor is computed in the finite-volume solver, here
#endif
            for(k_dir=0;k_dir<3;k_dir++) {DeltaFluxEff[k_dir] += vdot_h[k_dir];} // add the 'enthalpy advection' term here, vdot_h = Erad v.(e*I + P_rad)

            double tau=dt_entr*teqm_inv, f00=exp(-tau), f11=1.-f00;
            if(tau > 0 && isfinite(tau))
            {
                if(tau <= 0.04) {f11=tau-0.5*tau*tau+tau*tau*tau/6.; f00=1.-f11;} // some limits to prevent small/large number problems here
                if(!isfinite(f00) || !isfinite(f11)) {f00=1.; f11=0.;} // some limits to prevent small/large number problems here
                if(tau >= 20.) {f00=DMAX(0.,DMIN(1.e-11,f00)); f11=1.-f00;} // some limits to prevent small/large number problems here
                for(k_dir=0;k_dir<3;k_dir++)
                {
                    double flux_0; if(mode==0) {flux_0 = cell[i].Rad_Flux[kf][k_dir];} else {flux_0 = cell[i].Rad_Flux_Pred[kf][k_dir];}
                    flux_0 += vel_i[k_dir] * de_emission_minus_absorption; // add Lorentz term from net energy injected by absorption and re-emission (effectively, we operator-split this term and solve it -BEFORE- going to the next step). note our definitions of vel_i above ensure this is zero when the rhd is comoving-frame
                    double flux_f = flux_0 * f00 + DeltaFluxEff[k_dir] * f11; // exact solution for dE/dt = -E*abs + de , the 'reduction factor' appropriately suppresses the source term //
                    if(mode==0) {cell[i].Rad_Flux[kf][k_dir] = flux_f;} else {cell[i].Rad_Flux_Pred[kf][k_dir] = flux_f;}
                    f_mag += flux_f*flux_f; // magnitude of flux vector
                }
                if(f_mag > 0) // limit the flux according the physical (optically thin) maximum //
                {
                    f_mag=sqrt(f_mag); double fmag_max = C_LIGHT_CODE_REDUCED * ef; // maximum flux should be optically-thin limit: e_gamma*c: here allow some tolerance for numerical leapfrogging in timestepping. should be the RSOL here, although in principle equations can allow exceeding this if we have reached equilibrium, it really violates the M1 closure assumptions. see discussion in Skinner+Ostriker 2013 or Levermore et al. 1984
                    if(f_mag > fmag_max) {for(k_dir=0;k_dir<3;k_dir++) {if(mode==0) {cell[i].Rad_Flux[kf][k_dir] *= fmag_max/f_mag;} else {cell[i].Rad_Flux_Pred[kf][k_dir] *= fmag_max/f_mag;}}}
#if defined(GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION)
                    if(pp[i].Pos[2]<=0.1) {if(mode==0) {cell[i].Rad_Flux[kf][0]=cell[i].Rad_Flux[kf][1]=0; cell[i].Rad_Flux[kf][2]=fmag_max;} else {cell[i].Rad_Flux_Pred[kf][0]=cell[i].Rad_Flux_Pred[kf][1]=0; cell[i].Rad_Flux_Pred[kf][2]=fmag_max;}}
#endif
                }
            }
#endif
            total_erad_emission_minus_absorption += de_emission_minus_absorption; // add to cumulative sum for back-reaction to gas
#if defined(RT_EVOLVE_INTENSITIES)
            de_emission_minus_absorption_saved[k_tmp][k_angle] = de_emission_minus_absorption; // save this for use below
#endif
        } // clause for radiation angle [needed for evolving intensities]	
    } // loop over frequencies
#if defined(RT_DIAG_IR_DOUBLE_COUNT) && defined(RT_INFRARED)
    if((mode==0) && (dt_entr>0)) {rt_diag_ir_add_donated(E_abs_tot_toIR*dt_entr);}
#endif
    
#if defined(RT_EVOLVE_INTENSITIES)
    if(dt_entr > 0) { // none of this is worth doing if we don't have a finite timestep here
    for(kf=0;kf<N_RT_FREQ_BINS;kf++)
    {
        int k,k_om; double rho=cell[i].Density*All.cf_a3inv, ceff=C_LIGHT_CODE_REDUCED, ctrue=C_LIGHT_CODE, teq_inv=cell[i].Rad_Kappa[kf]*rho*ceff, f_a=rt_absorb_frac_albedo(i,kf, pp, cell), f_s=1.-f_a, b_dot_n[N_RT_INTENSITY_BINS]={0}, beta_2=0.; Vec3<double> beta;
        int n_iter = 1 + (int)(DMIN(DMAX(4. , dt_entr/teq_inv), 1000.)); // number of iterations to subcycle everything below //
        double dt=dt_entr/n_iter, tau=dt*teq_inv, i0[N_RT_INTENSITY_BINS]={0}, invfourpi=1./(4.*M_PI), J, b_dot_H, b2_dot_K; int i_iter;
        for(i_iter=0; i_iter<n_iter; i_iter++)
        {
            double egy_0=0, egy_f=0; Vec3<double> flux_0={}, flux_f={}; // compute total change over sub-cycle, to update gas properties
            // load all the gas and intensity properties we need [all can change on the subcycle so some re-computing here]
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {if(mode==0) {i0[k_om] = RT_INTENSITY_BINS_DOMEGA*cell[i].Rad_Intensity[kf][k_om];} else {i0[k_om] = RT_INTENSITY_BINS_DOMEGA*cell[i].Rad_Intensity_Pred[kf][k_om];}}
            if(mode==0) {beta=pp[i].Vel/(All.cf_atime*ctrue);} else {beta=cell[i].VelPred/(All.cf_atime*ctrue);} // need gas velocity at this time; with equations written this way, the 'beta' term is the -true- beta, so we have to use the true SOL
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {b_dot_n[k_om]=0; for(k=0;k<3;k++) {b_dot_n[k_om]+=All.Rad_Intensity_Direction[k_om][k]*beta[k];}}
            beta_2 = beta.norm_sq();
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {egy_0+=i0[k_om]; for(k=0;k<3;k++) {flux_0[k]+=All.Rad_Intensity_Direction[k_om][k]*i0[k_om];}}
            J=0,b_dot_H=0,b2_dot_K=0; for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {J+=i0[k_om]*invfourpi; b_dot_H+=b_dot_n[k_om]*i0[k_om]*invfourpi; b2_dot_K+=b_dot_n[k_om]*b_dot_n[k_om]*i0[k_om]*invfourpi;}

            // isotropic terms that change total energy in bin (part of the 'work term' for the photon momentum): this includes the beta.beta*(J+K) and beta.H terms
            double work = (1. * (f_s-f_a)*(beta_2*J + b2_dot_K) - 2.*f_s*b_dot_H) * tau; // will be shared isotropically.
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {if((work>0) || (i0[k_om]<=0)) {i0[k_om]+=work;} else {i0[k_om]/=(1-work/i0[k_om]);}} // gaurantees linearized sum is still correct, and symmetric with positive changes, but can't get negative energies. shared isotropically.

            // isotropic scattering term [scattering * (J - I) term in the intensity equation] [recall, our general update for the 'energy term' for absorption and emission above already took care of the psi_a*(j_em - I) term in the intensity equation
            J=0; for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {J+=i0[k_om]*invfourpi;} // prepare to calculate isotropic scattering term
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {i0[k_om] = J + (i0[k_om]-J)*exp(-f_s*tau);} // isotropic scattering conserving total energy over step
            
            // flux 'boost' and 'beaming' terms (go as n.beta). note we replace je -> je-I + I, and use the fact that we have solved already for the time-integral of (psi_a*(je-I)*dt) = de_emission_minus_absorption_saved, which can be re-used here, in average form <psi_a*(je-I)> = dE/dt --> just make sure the units are correct! because we're working in dimensionless units below, we should divide by tau, to be working in the same delta-units here: these are the 3 n.beta * [ psi_a*(j_em-J_nu)*(creduced/c)^2 + (psi_a+psi_s)*J_nu) ] in the intensity equation
            double fboost[N_RT_INTENSITY_BINS], fboost_avg=0, fboost_avg_p=0, fboost_avg_m=0; // calculate flux 'boost' terms
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {fboost[k_om] = 3.*b_dot_n[k_om] * ((de_emission_minus_absorption_saved[kf][k_om]/tau) + ((f_a+f_s)*J)); fboost_avg += fboost[k_om]/N_RT_INTENSITY_BINS;} // pre-calculate to get mean value, will divide out
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {work=(fboost[k_om]-fboost_avg)*tau; if((work>0) || (i0[k_om]<=0)) {fboost[k_om]=work; fboost_avg_p+=fboost[k_om];} else {fboost[k_om]=work/(1.-work/i0[k_om]); fboost_avg_m+=fboost[k_om];}} // zero total energy change at linear order ensured by subtracting out sum here; non-linearization ensures i0 cannot be negative, but does allow second-order dt work term to appear, that's ok for now
            if(fboost_avg_p>0 && fboost_avg_m<0) {double fc=-fboost_avg_m/fboost_avg_p; fboost_avg_m=(1.+fc)/(1.+fc*fc); fboost_avg_p=fc*fboost_avg_m;} else {fboost_avg_m=fboost_avg_p=0;} // // these re-weight to gaurantee the non-linear sum is identically zero while preserving positive-definite behavior
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {if(fboost[k_om]>0) {i0[k_om]+=fboost_avg_p*fboost[k_om];} else {i0[k_om]+=fboost_avg_m*fboost[k_om];}} // alright done!
            
            // flux work term, allowed to both do work and be asymmetric so just need to ensure it retains positive-definite intensities: n.beta * (psi_a+psi_s) * I term in intensity equation
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {work=b_dot_n[k_om]*(f_a+f_s)*i0[k_om] * tau; if((work>0) || (i0[k_om]<=0)) {i0[k_om]+=work;} else {i0[k_om]/=(1-work/i0[k_om]);}}

            // ok -now- calculate the net change in momentum and energy, for updating the gas quantities
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {egy_f+=i0[k_om]; for(k=0;k<3;k++) {flux_f[k]+=All.Rad_Intensity_Direction[k_om][k]*i0[k_om];}}
            Vec3<double> dv_gas = -(flux_f-flux_0)/(ceff*cell[i].Mass); double ke_gas_0=0, ke_gas_f=0, v0g=0, u0=0;
            {Vec3<double> v0_gas = ctrue*beta; ke_gas_0 = v0_gas.norm_sq(); ke_gas_f = (v0_gas+dv_gas).norm_sq();} // note everything is volume-integrated, accounted for above, and we defined flux for convience without the c, so just one power of c here.
            double d_ke_gas = 0.5*(ke_gas_f - ke_gas_0)*cell[i].Mass, de_gas=-(ctrue/ceff)*(egy_f-egy_0), de_gas_internal=(de_gas-d_ke_gas)/cell[i].Mass; // note ctrue/ceff factor here, accounting for rsol difference in gas heating/cooling rates vs RHD
            if(mode==0) {u0=cell[i].InternalEnergy;} else {u0=cell[i].InternalEnergyPred;} // for updating gas internal energy (work terms, after subtracting kinetic energy changes)
            if(de_gas_internal<=-0.9*u0) {de_gas_internal = DMIN(de_gas_internal/(1.-de_gas_internal/u0), -0.9*u0);} // just a catch to avoid negative energies (will break energy conservation if you are slamming into it, however!
            
            // assign everything back to the appropriate variables after update
            if(mode==0) {auto dv_kick=dv_gas*All.cf_atime; pp[i].Vel+=dv_kick; pp[i].dp+=dv_kick*cell[i].Mass; vel_changed=1;} else {cell[i].VelPred += dv_gas*All.cf_atime;} // update gas velocities (radiation pressure forces here)
            if(mode==0) {cell[i].InternalEnergy += de_gas_internal;} else {cell[i].InternalEnergyPred += de_gas_internal;} // update gas internal energy (work terms, after subtracting kinetic energy changes)
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {if(mode==0) {cell[i].Rad_Intensity[kf][k_om] = i0[k_om]/RT_INTENSITY_BINS_DOMEGA;} else {cell[i].Rad_Intensity_Pred[kf][k_om] = i0[k_om]/RT_INTENSITY_BINS_DOMEGA;}} // update intensities (all of the above)
            cell[i].Rad_E_gamma[kf]=egy_f; // set this every time this subroutine is called, so it is accessible everywhere else //
        } // loop over iterations
    } // loop over frequencies
    } // finite timestep requirement
#else
    double mom_fac = 1. - RSOL_CORRECTION_FACTOR_FOR_VELOCITY_TERMS * total_erad_emission_minus_absorption / (cell[i].Mass * C_LIGHT_CODE_REDUCED*C_LIGHT_CODE_REDUCED); // back-reaction on gas from emission, which is isotropic in the fluid frame but anisotropic in the lab frame. this effect is only important in actually semi-relativistic problems so we use "real" C here, not a RSOL, and match the corresponding term above in the radiation flux equation (if that is evolved explicitly). careful checking-through gives the single termm here, not both
    if(fabs(mom_fac - 1) > 0.1) {printf("WARNING: Large radiation backreaction for cell %d (mom_fac=%g), check the RT solver stability if this is not a relativistic problem.\n",i,mom_fac);}
    {int k_dir; for(k_dir=0;k_dir<3;k_dir++) {if(mode==0) {pp[i].dp[k_dir]+=pp[i].Vel[k_dir]*(mom_fac-1.)*cell[i].Mass; pp[i].Vel[k_dir]*=mom_fac;} else {cell[i].VelPred[k_dir] *= mom_fac;}}}
    if(mom_fac != 1) {vel_changed = 1;} /* identically 1 in the comoving frame */
#endif

    /* mode 0 can change pp[i].Vel above (radiation pressure, emission back-reaction), outside the sync-point kick.
       Marked, not raised: the callers are the threaded kick loops, and the chain walk is not thread-safe. */
    if(vel_changed && mode == 0 && pp == P) {force_note_motion_change(i);}
    if(mode > 0) {rt_eddington_update_calculation(i, cell);} /* update the eddington tensor (if we calculate it) as well */

#ifdef RT_ISRF_BACKGROUND
    if(mode==0) {rt_apply_boundary_conditions(i, pp, cell);} /* if we have any special boundary conditions (e.g. fixed ISRF at box edge) apply this here */
#endif    
#endif
}



#endif

#if defined(RT_ISRF_BACKGROUND) && defined(RADTRANSFER)
void rt_apply_boundary_conditions(int i, struct particle_data *pp, struct gas_cell_data *cell)
{
    double urad[N_RT_FREQ_BINS]; int k, k_dir;
    get_background_isrf_urad(i, urad);
    // if we are within 10% of the box length of the edge:
#ifdef RT_OPEN_BOX_BOUNDARY
    if(0) /* the background enters through the box faces instead (rt_diffusion_explicit.h) */
#else
    if(DMAX(DMAX(pp[i].Pos[0],pp[i].Pos[1]),pp[i].Pos[2]) > 0.9*All.BoxSize || DMIN(DMIN(pp[i].Pos[0],pp[i].Pos[1]),pp[i].Pos[2]) < 0.1*All.BoxSize)
#endif
    {
        for(k = 0; k < N_RT_FREQ_BINS; k++)
        {
            cell[i].Rad_E_gamma[k] = urad[k] * cell[i].Mass/(cell[i].Density * All.cf_a3inv);
#ifdef RT_EVOLVE_FLUX
            for(k_dir = 0; k_dir < 3; k_dir++){cell[i].Rad_Flux[k][k_dir] = 0;}
#endif
#ifdef RT_INFRARED
            if(k==RT_FREQ_BIN_INFRARED) {
                cell[i].Radiation_Temperature = background_isrf_cmb_Teff();
                cell[i].Dust_Temperature = DMIN(All.InitRadiationTemp,100.);
            }
#endif
        }
    } else {
        for(k = 0; k < N_RT_FREQ_BINS; k++){cell[i].Rad_E_gamma[k] = DMAX(cell[i].Rad_E_gamma[k], MIN_REAL_NUMBER);}
    }
}

// computes the background ISRF energy density in code units for in each band, in code units
void get_background_isrf_urad(int i, double *urad){
    int k;
    for(k = 0; k < N_RT_FREQ_BINS; k++)
    {
        urad[k] = MIN_REAL_NUMBER;
#ifdef RT_INFRARED
	double fac_uCMB = 1.;
	fac_uCMB = pow(1+All.RadiationBackgroundRedshift, 4);
        if(k==RT_FREQ_BIN_INFRARED){urad[k] = (All.InterstellarRadiationFieldStrength * 0.39 + fac_uCMB * 0.26) * ELECTRONVOLT_IN_ERGS / UNIT_PRESSURE_IN_CGS;} // 0.33 eV/cm^3 is dust emission peak, 0.26 is CMB - note how this bin actually lumps the two together
#endif
#ifdef RT_OPTICAL_NIR
        if(k==RT_FREQ_BIN_OPTICAL_NIR){urad[k] = All.InterstellarRadiationFieldStrength * 0.54 * ELECTRONVOLT_IN_ERGS / UNIT_PRESSURE_IN_CGS;} // stellar emission
#endif
#ifdef RT_NUV
        if(k==RT_FREQ_BIN_NUV){urad[k] = All.InterstellarRadiationFieldStrength * 0.024 * ELECTRONVOLT_IN_ERGS / UNIT_PRESSURE_IN_CGS;} // stellar emission
#endif
#ifdef RT_PHOTOELECTRIC
        if(k==RT_FREQ_BIN_PHOTOELECTRIC){urad[k] = All.InterstellarRadiationFieldStrength * 1.7  / UNIT_EGY_DENSITY_IN_HABING;} // Draine 1978 value = 1.7 Habing
#endif
    }
}

#ifdef RT_INFRARED  /* uses All.InitRadiationTemp (declared only under RT_INFRARED); only called from RT_INFRARED code paths */
double background_isrf_cmb_Teff(){
    // Returns the energy-weighted effective temperature of the background ISRF that has equivalent average photon energy to the sum of the ISRF and CMB
    // Necessary because current IR band treatment lumps both radiation fields together
    double urad_ISRF_CGS_eV = All.InterstellarRadiationFieldStrength * 0.39, Trad_ISRF = DMIN(All.InitRadiationTemp,100.);
    double fac_TCMB= 1.+All.RadiationBackgroundRedshift, fac_uCMB = pow(fac_TCMB,4);
    double urad_CMB_CGS_eV = fac_uCMB * 0.262, Trad_CMB = 2.73 * fac_TCMB;
    return (urad_ISRF_CGS_eV * Trad_ISRF + urad_CMB_CGS_eV * Trad_CMB) / (urad_ISRF_CGS_eV + urad_CMB_CGS_eV); // weighting by SED energy
}
#endif

#endif



#ifdef RADTRANSFER
/***********************************************************************************************************/
/* this function initializes some of the variables we need */
/***********************************************************************************************************/
void rt_set_simple_inits(int RestartFlag)
{
    if(RestartFlag==1) return;
    int flag_to_reset_values_on_startup = 0;
    if(RestartFlag==0) {flag_to_reset_values_on_startup = 1;}
#if defined(SINGLE_STAR_AND_SSP_HYBRID_MODEL) && defined(SINGLE_STAR_RESTART_FROM_FIRESIM)
    if(RestartFlag==2) {flag_to_reset_values_on_startup = 1;}
#endif
    
    int i; for(i = 0; i < NumPart; i++)
    {
        if(P[i].Type == 0)
        {
            int k;
#ifdef RT_INFRARED
            if(flag_to_reset_values_on_startup) {CellP[i].Radiation_Temperature = CellP[i].Dust_Temperature = DMIN(All.InitRadiationTemp,100.);} //get_min_allowed_dustIRrad_temperature(); // in K, floor = CMB temperature or 10K
#ifdef RT_ISRF_BACKGROUND
            if(flag_to_reset_values_on_startup) {CellP[i].Radiation_Temperature = background_isrf_cmb_Teff();} //CellP[i].Dust_Temperature;
#endif
            CellP[i].Dt_Rad_E_gamma_T_weighted_IR = 0;
            CellP[i].Dt_Rad_E_gamma_IR_inflow = 0; CellP[i].Dt_Rad_E_gamma_T_weighted_IR_inflow = 0;
#ifdef RT_CONSERVATIVE_EXCHANGE
            CellP[i].Dt_Rad_E_gamma_T_weighted_IR_Exch = 0; CellP[i].dRad_E_gamma_T_weighted_IR_Exch = CellP[i].dRad_E_gamma_T_weighted_IR_Exch_Open = 0;
#endif
#endif
#ifdef RT_CHEM_PHOTOION
            if(flag_to_reset_values_on_startup)
            {
                CellP[i].HII = MIN_REAL_NUMBER;
                CellP[i].HI = 1.0 - CellP[i].HII;
                CellP[i].Ne = CellP[i].HII;
#ifdef RT_CHEM_PHOTOION_HE
                double fac = (1-HYDROGEN_MASSFRAC) / (4.0 * HYDROGEN_MASSFRAC);
                CellP[i].HeIII = MIN_REAL_NUMBER * fac;
                CellP[i].HeII = MIN_REAL_NUMBER * fac;
                CellP[i].HeI = (1.0 - CellP[i].HeII - CellP[i].HeIII) * fac;
                CellP[i].Ne += CellP[i].HeII + 2.0 * CellP[i].HeIII;
#endif
            } else {
#ifdef RT_CHEM_PHOTOION_HE
                CellP[i].HeIII = DMIN(1.0, DMAX(MIN_REAL_NUMBER, 1.0 - CellP[i].HeII - CellP[i].HeI * (4.0 * HYDROGEN_MASSFRAC)/(1-HYDROGEN_MASSFRAC))); // not read in since for this subroutine follows from others
#endif
            }
#endif
#ifdef RT_ISRF_BACKGROUND
            double urad[N_RT_FREQ_BINS];
            get_background_isrf_urad(i, urad);
#endif
            for(k = 0; k < N_RT_FREQ_BINS; k++)
            {
#ifdef RT_LTE_GREY
                double e_lte_ic = CellP[i].Rad_E_gamma[k]; /* PhotonEnergy from the ICs (zero if they have none) */
#endif
                if(flag_to_reset_values_on_startup) {CellP[i].Rad_E_gamma[k] = MIN_REAL_NUMBER;}
                int flag_to_reset_values_on_startup_et = flag_to_reset_values_on_startup;
#if !defined(OUTPUT_EDDINGTON_TENSOR)
                flag_to_reset_values_on_startup_et = 1;
#endif
                if(flag_to_reset_values_on_startup_et) {CellP[i].ET[k].set_isotropic(1./3.);}
                CellP[i].Rad_Je[k] = 0;
#ifdef RT_FLUXLIMITER
                CellP[i].Rad_Flux_Limiter[k] = 1;
#endif

#ifdef RT_INFRARED
                if(flag_to_reset_values_on_startup && k==RT_FREQ_BIN_INFRARED) { // only initialize the IR energy if starting a new run, otherwise use what's in the snapshot
                    CellP[i].Rad_E_gamma[RT_FREQ_BIN_INFRARED] = (4.*5.67e-5 / C_LIGHT_CGS) * pow(DMIN(All.InitRadiationTemp,100.),4.) / UNIT_PRESSURE_IN_CGS * P[i].Mass / (CellP[i].Density*All.cf_a3inv);
                }
#endif
#ifdef RT_ISRF_BACKGROUND
                if(flag_to_reset_values_on_startup) {CellP[i].Rad_E_gamma[k] = urad[k] * P[i].Mass / (CellP[i].Density*All.cf_a3inv);}
#endif
#ifdef RT_LTE_GREY
                if(flag_to_reset_values_on_startup && k==RT_FREQ_BIN_GENERIC_USER_FREQ) /* new run: the ICs' PhotonEnergy, or else the gas's LTE value a T^4 V */
                {
                    double rho = CellP[i].Density*All.cf_a3inv, T = rt_lte_gas_temperature(CellP[i].InternalEnergy, rho);
                    CellP[i].Rad_E_gamma[k] = (e_lte_ic > 0) ? e_lte_ic : (4.*5.670374e-5/C_LIGHT_CGS) / UNIT_PRESSURE_IN_CGS * T*T*T*T * P[i].Mass / rho;
                }
#endif
#ifdef RT_EVOLVE_ENERGY
                CellP[i].Rad_E_gamma_Pred[k] = CellP[i].Rad_E_gamma[k]; 
                CellP[i].Dt_Rad_E_gamma[k] = 0;
#ifdef RT_CONSERVATIVE_EXCHANGE
                CellP[i].Dt_Rad_E_gamma_Exch[k] = 0; CellP[i].dRad_E_gamma_Exch[k] = CellP[i].dRad_E_gamma_Exch_Open[k] = 0;
#ifdef RT_OPEN_BOX_BOUNDARY
                CellP[i].dRad_E_gamma_Edge[0][k] = CellP[i].dRad_E_gamma_Edge[1][k] = CellP[i].dRad_E_gamma_Edge_Open[0][k] = CellP[i].dRad_E_gamma_Edge_Open[1][k] = 0;
#endif
#endif
#endif
#ifdef RT_EVOLVE_FLUX
                int k_dir, flag_to_reset_values_on_startup_flux = flag_to_reset_values_on_startup;
#if !defined(OUTPUT_RT_RAD_FLUX)
                flag_to_reset_values_on_startup_flux = 1;
#endif
                if(flag_to_reset_values_on_startup_flux) {
                    for(k_dir=0;k_dir<3;k_dir++) {CellP[i].Rad_Flux_Pred[k][k_dir] = 0;}
                } else {
                    CellP[i].Rad_Flux_Pred[k] *= P[i].Mass/(CellP[i].Density*All.cf_a3inv); // need to correct the units here before using
                }
                CellP[i].Rad_Flux[k] = CellP[i].Rad_Flux_Pred[k];
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                CellP[i].Dt_Rad_Flux[k] = {};
#endif
#endif
#ifdef RT_EVOLVE_INTENSITIES
                int k_dir; for(k_dir=0;k_dir<N_RT_INTENSITY_BINS;k_dir++) {CellP[i].Rad_Intensity_Pred[k][k_dir] = CellP[i].Rad_Intensity[k][k_dir] = MIN_REAL_NUMBER; CellP[i].Dt_Rad_Intensity[k][k_dir] = 0;}
#endif
                
#ifdef GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION
                double q_a = (0.75*All.Grain_Q_at_MaxGrainSize) / ((All.Grain_Internal_Density/UNIT_DENSITY_IN_CGS)*(All.Grain_Size_Max/UNIT_LENGTH_IN_CGS)), e0 = All.Vertical_Grain_Accel / q_a, kappa_0 = All.Grain_Absorbed_Fraction_vs_Total_Extinction * q_a * All.Dust_to_Gas_Mass_Ratio, cell_vol = (P[i].Mass/CellP[i].Density);
                double rho_base_setup = 1., H_scale_setup = 1.*boxSize_X; // define in code units the -assumed- initial scaling of the base gas density and vertical scale-length (PROBLEM SPECIFIC HERE!)
#ifdef GRAIN_RDI_TESTPROBLEM_ACCEL_DEPENDS_ON_SIZE
                kappa_0 *= sqrt(All.Grain_Size_Max / All.Grain_Size_Min); // opacity must be corrected for dependence of Q on grainsize or lack thereof
#endif
                double E_cell_thin = cell_vol * e0 * exp(-kappa_0*rho_base_setup*H_scale_setup*(1.-exp(-P[i].Pos[2]/H_scale_setup))), E_cell=E_cell_thin; // attenuate according to equilibrium expectation, if we're using single-scattering radiation pressure [otherwise comment this line out] //
                double tau_tot = q_a * All.Dust_to_Gas_Mass_Ratio * rho_base_setup*H_scale_setup; if(tau_tot>1) {E_cell = cell_vol * (3.*All.Vertical_Grain_Accel*All.Dust_to_Gas_Mass_Ratio*rho_base_setup*H_scale_setup) * (exp(-P[i].Pos[2]/H_scale_setup) + 1./tau_tot);} // attenuate according to approximate optically-thick expression with free-streaming from the 'photosphere' when optically thin
                CellP[i].Rad_E_gamma_Pred[k] = CellP[i].Rad_E_gamma[k] = E_cell;
#if defined(RT_EVOLVE_FLUX)
                CellP[i].Rad_Flux_Pred[k][2]=CellP[i].Rad_Flux[k][2] = E_cell_thin*C_LIGHT_CODE_REDUCED;
                CellP[i].Rad_Flux[k][0]=CellP[i].Rad_Flux[k][1]=CellP[i].Rad_Flux_Pred[k][0]=CellP[i].Rad_Flux_Pred[k][1]=0;
#endif
#endif
                CellP[i].Rad_Kappa[k] = rt_kappa(i,k, P, CellP); // let everything else get reset first before calling this //
            }
            if(!flag_to_reset_values_on_startup) {rt_eddington_update_calculation(i, CellP);} /* closure from the energies and fluxes read from the snapshot, as each kick leaves it, in place of the isotropic placeholder */
        }
    }
}
#endif



#if defined(RT_EVOLVE_INTENSITIES)
/***********************************************************************************************************/
/* routine to initialize the distribution of ray angles along which the intensities are explicitly evolved.
    this follows Bruhls et al. 1999 [Appendix B]. the rays uniformly sample the unit sphere, are distributed
    isotropically, and satisfy the numerical quadtratures through second order
    J=SUM[dOmega*I]/4PI=I, F=SUM[dOmega*I*Omega_hat]=0, K=SUM[dOmega*I*Omega_hat.x.Omega_hat]/4PI=(1/3)*Identity*J
    to machine accuracy for an isotropic (I=constant along all discrete directions) radiation field.
    The user specifies the number of independent polar angles Np=RT_LOCALRAYGRID (any integer). The total number of rays
    per octant of the unit sphere is then Np*(Np+1)/2, and the total number of rays
    altogether is 4*Np*(Np+1). The exact numerical quadrature assumption is used throughout.
 */
/***********************************************************************************************************/
void rt_init_intensity_directions(void)
{
    int n_polar = RT_LOCALRAYGRID;
    if(n_polar < 1) {printf("Number of rays is invalid (<1). Terminating.\n"); fflush(stdout); endrun(5346343);}

    double mu[n_polar]; int i,j,k,l,n=0,n_oct=n_polar*(n_polar+1)/2;
    double Rad_Intensity_Direction_tmp[n_oct][3];
    for(j=0;j<n_polar;j++) {mu[j] = sqrt( (j + 1./6.) / (n_polar - 1./2.) );}
    
    for(i=0;i<n_polar;i++)
    {
        for(j=0;j<n_polar-i;j++)
        {
            k=n_polar-1-i-j;
            Rad_Intensity_Direction_tmp[n][0]=mu[i]; Rad_Intensity_Direction_tmp[n][1]=mu[j]; Rad_Intensity_Direction_tmp[n][2]=mu[k];
            n++;
        }
    }
    n=0;
    for(i=0;i<2;i++)
    {
        double sign_x = 1 - 2*i;
        for(j=0;j<2;j++)
        {
            double sign_y = 1 - 2*j;
            for(k=0;k<2;k++)
            {
                double sign_z = 1 - 2*k;
                for(l=0;l<n_oct;l++)
                {
                    All.Rad_Intensity_Direction[n][0] = Rad_Intensity_Direction_tmp[l][0] * sign_x;
                    All.Rad_Intensity_Direction[n][1] = Rad_Intensity_Direction_tmp[l][1] * sign_y;
                    All.Rad_Intensity_Direction[n][2] = Rad_Intensity_Direction_tmp[l][2] * sign_z;
                    n++;
                }
            }
        }
    }
}
#endif


#ifdef RT_LTE_GREY
/***********************************************************************************************************/
/* RT_LTE_GREY: the grey band in local thermodynamic equilibrium with the gas */
/***********************************************************************************************************/
#define RT_LTE_A_RAD_CODE ((4.*5.670374e-5/C_LIGHT_CGS) / UNIT_PRESSURE_IN_CGS) /* radiation constant a = 4 sigma/c [code energy density / K^4] */

double rt_lte_gas_temperature(double u, double rho) /* specific internal energy and density, physical code units */
{
    u = DMAX(u, 0.);
    if(All.LTE_HeatCapacity_Alpha_cgs > 0) {return sqrt(sqrt(rho*u*UNIT_PRESSURE_IN_CGS / All.LTE_HeatCapacity_Alpha_cgs));} /* rho u = alpha T^4 */
    return All.LTE_MeanMolecularWeight * (GAMMA_DEFAULT-1.) * U_TO_TEMP_UNITS * u;
}

double rt_lte_kappa(int which, double rho, double T) /* which = 0: absorption, 1: scattering. kappa0 (rho/rho0)^a (T/T0)^b in code units */
{
    double k0 = which ? All.LTE_Kappa_Scat_cgs : All.LTE_Kappa_Abs_cgs, a = which ? All.LTE_Kappa_Scat_RhoExponent : All.LTE_Kappa_Abs_RhoExponent, b = which ? All.LTE_Kappa_Scat_TExponent : All.LTE_Kappa_Abs_TExponent;
    if(k0 <= 0) {return 0;}
    if(a != 0) {k0 *= pow(rho*UNIT_DENSITY_IN_CGS / All.LTE_Kappa_Rho0_cgs, a);}
    if(b != 0) {k0 *= pow(DMAX(T, 1.e-10*All.LTE_Kappa_T0) / All.LTE_Kappa_T0, b);}
    return k0 * UNIT_SURFDEN_IN_CGS;
}

/* Exchange between gas cell i and its band energy E (physical, code units, after this step's transport) over dt:
     dE/dt = c_r kappa_a rho (a T^4 V - E),   d(M u)/dt = -(c/c_r) dE/dt,
   i.e. the band emits and absorbs at the reduced rate and the gas at the true one, so that M u + (c/c_r) E is conserved and the
   equilibrium a T^4 V = E does not depend on c_r. With eps = c_r/c, w = u + E/(eps M) is fixed and the gas obeys
   d(u - u_eq)/dt = -Lambda(u) (u - u_eq), Lambda > 0, with kappa_a evaluated at T(u) along the solution. This is integrated
   exactly up to quadrature: in s = ln|u - u_eq| the time is the integral of ds/Lambda, taken with 5-point Gauss-Legendre panels
   over which ln Lambda changes by at most 0.25. Sets the gas specific energy (mode 0: conserved, else predicted) and returns
   the band energy. */
double rt_lte_exchange(int i, double E, double dt, int mode, struct gas_cell_data *cell)
{
    double rho = cell[i].Density*All.cf_a3inv, M = cell[i].Mass, eps = C_LIGHT_CODE_REDUCED/C_LIGHT_CODE;
    double u0 = (mode==0) ? cell[i].InternalEnergy : cell[i].InternalEnergyPred;
    if(!(dt > 0) || !(M > 0) || !(rho > 0) || !(E >= 0) || !(u0 >= 0) || !(All.LTE_Kappa_Abs_cgs > 0)) {return E;}
    double w = u0 + E/(eps*M), a_rad = RT_LTE_A_RAD_CODE, alpha = All.LTE_HeatCapacity_Alpha_cgs / UNIT_PRESSURE_IN_CGS, A = 0, u_eq;
    int ideal = (alpha <= 0);
    if(ideal) /* u_eq solves A u^4 + eps u = eps w; both starting values are above the root, where Newton descends monotonically */
    {
        double th = All.LTE_MeanMolecularWeight * (GAMMA_DEFAULT-1.) * U_TO_TEMP_UNITS; A = a_rad*th*th*th*th/rho;
        u_eq = DMIN(w, sqrt(sqrt(eps*w/A)));
        int it; for(it=0; it<200; it++) {double du = (A*u_eq*u_eq*u_eq*u_eq + eps*(u_eq-w)) / (4.*A*u_eq*u_eq*u_eq + eps); u_eq -= du; if(!(fabs(du) > 1.e-15*u_eq)) {break;}}
    } else {u_eq = eps*w / (eps + a_rad/alpha);} /* rho u = alpha T^4: linear */
    double x0 = u0 - u_eq; if(x0 == 0) {return E;}
    double sgn = (x0 > 0) ? 1. : -1., s = log(fabs(x0)), t_rem = dt, b_T = All.LTE_Kappa_Abs_TExponent * (ideal ? 1. : 0.25);
    auto h_of = [&](double u) {return ideal ? eps + A*(u*u*u + u*u*u_eq + u*u_eq*u_eq + u_eq*u_eq*u_eq) : eps + a_rad/alpha;}; /* (eps w - eps u - a T^4/rho) / (u_eq - u) */
    auto Lam = [&](double s_) {double u = u_eq + sgn*exp(s_); return C_LIGHT_CODE * rho * rt_lte_kappa(0, rho, rt_lte_gas_temperature(u, rho)) * h_of(u);};
    auto panel = [&](double s_hi, double width) { /* integral of ds/Lambda over [s_hi - width, s_hi], 5-point Gauss-Legendre */
        const double xg[5] = {-0.9061798459386640, -0.5384693101056831, 0., 0.5384693101056831, 0.9061798459386640};
        const double wg[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
        double sum = 0; int m; for(m=0;m<5;m++) {sum += wg[m] / Lam(s_hi - 0.5*width*(1. + xg[m]));}
        return 0.5*width*sum;};
    {double L_start = Lam(s); if(!(L_start > 0) || !isfinite(L_start)) {return E;}}
    int n; for(n=0; n<100000; n++)
    {
        double xs = exp(s), u = u_eq + sgn*xs, L0 = Lam(s);
        double dh = ideal ? A*(3.*u*u + 2.*u*u_eq + u_eq*u_eq) : 0, slope = xs * fabs(dh/h_of(u) + b_T/DMAX(u, MIN_REAL_NUMBER)); /* |d ln Lambda / ds| */
        if(slope < 1.e-9) {s -= L0 * t_rem; break;} /* Lambda is constant from here on (slope falls as e^s): exponential decay */
        double width = 0.25/slope, I_full = panel(s, width);
        if(I_full < t_rem) {t_rem -= I_full; s -= width; continue;}
        double lo = 0, hi = width, d = DMIN(L0*t_rem, width); int it; /* the remaining time ends inside this panel */
        for(it=0; it<60; it++)
        {
            double F = panel(s, d) - t_rem; if(F > 0) {hi = d;} else {lo = d;}
            if(fabs(F) <= 1.e-13*t_rem || (hi - lo) <= 1.e-15*(1. + fabs(s))) {break;}
            double dn = d - F*Lam(s - d); d = (dn > lo && dn < hi) ? dn : 0.5*(lo + hi);
        }
        s -= d; break;
    }
    double u1 = u_eq + sgn*exp(s), E1 = E - eps*M*(u1 - u0);
    if(E1 < 0) {E1 = 0; u1 = w;}
    if(mode==0) {cell[i].InternalEnergy = u1;} else {cell[i].InternalEnergyPred = u1;}
    return E1;
}

/* the closed-system ledger, written by task 0 to <OutputDir>/rt_lte_ledger.txt at each sync point where every gas cell is active:
   time, sum M u, sum M v^2/2, sum E_band (code units) and E_thermal + E_kinetic + (c/c_r) E_band */
void rt_lte_ledger_report(void)
{
    double loc[5] = {0,0,0,0,0}, glob[5]; int i;
    for(i=0;i<NumPart;i++)
    {
        if(P[i].Type != 0 || P[i].Mass <= 0) {continue;}
        loc[0] += P[i].Mass * CellP[i].InternalEnergy; loc[1] += 0.5 * P[i].Mass * P[i].Vel.norm_sq() * All.cf_a2inv;
        loc[2] += CellP[i].Rad_E_gamma[RT_FREQ_BIN_GENERIC_USER_FREQ]; loc[3] += 1; if(TimeBinActive[P[i].TimeBin]) {loc[4] += 1;}
    }
    MPI_Reduce(loc, glob, 5, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    if(ThisTask != 0 || glob[4] < glob[3]) {return;}
    static FILE *fd = NULL;
    if(!fd)
    {
        char buf[MAX_PATH_BUFFERSIZE_TOUSE]; snprintf(buf, MAX_PATH_BUFFERSIZE_TOUSE, "%srt_lte_ledger.txt", All.OutputDir);
        if(!(fd = fopen(buf, "a"))) {return;}
        fprintf(fd, "# time E_thermal E_kinetic E_band E_thermal+E_kinetic+(c/c_r)E_band   (code units)\n");
    }
    fprintf(fd, "%.17g %.17g %.17g %.17g %.17g\n", All.Time, glob[0], glob[1], glob[2], glob[0] + glob[1] + glob[2]*(C_LIGHT_CODE/C_LIGHT_CODE_REDUCED)); fflush(fd);
}
#endif

/***********************************************************************************************************/
/* optional routine to distribute cooling or other sources from gas: currently empty */
/***********************************************************************************************************/
void rt_get_lum_gas(int target, double *je, struct particle_data *pp, struct gas_cell_data *cell)
{
#ifdef RT_FREEFREE
    int k = RT_FREQ_BIN_FREEFREE;
    double t_eff = 0.59 * (cell[target].gamma_eos_value()-1.) * U_TO_TEMP_UNITS * cell[target].InternalEnergyPred; // we're assuming fully-ionized gas with a simple equation-of-state here, nothing fancy, to get the temperature //
    je[k] = rt_absorb_frac_albedo(target, k, pp, cell) * rt_kappa(target,k, pp, cell) * cell[target].Mass * ((4. * 5.67e-5) * t_eff*t_eff*t_eff*t_eff) / UNIT_FLUX_IN_CGS; // blackbody emissivity (Kirchoff's law): account for albedo [absorption opacity], and units //
#endif
}




/***********************************************************************************************************/
/* subroutine specific to some bands where, rather than modeling absorption and emission explicitly (with some emissivity
    associated with e.g. gas or dust), we assume an instantaneous exact local radiative equilibrium re-emission from
    band A into band B, in the absorption step essentially transferring photon energy instantly between bins */
/***********************************************************************************************************/
int rt_get_donation_target_bin(int bin)
{
    int donation_target_bin = -1; // default here is to assume no 'target bin' -- meaning the absorbed radiation does not get 'transferred' but simply absorbed (emission handled separately)
#if defined(RT_CHEM_PHOTOION) && defined(RT_OPTICAL_NIR)
    /* in these modules, as typically applied to galaxy and star-formation simulations, we will
       assume absorbed ionizing photons are instantly re-emitted via recombination into optical-NIR bins. valid if recombination time is
       fast compared to all our timesteps. more accurately, this should be separately calculated in the cooling rates, and gas treated as a source, but for now we use this module */
    if(bin==RT_FREQ_BIN_H0) {donation_target_bin=RT_FREQ_BIN_OPTICAL_NIR;}
#ifdef RT_PHOTOION_MULTIFREQUENCY
    if(bin==RT_FREQ_BIN_He0) {donation_target_bin=RT_FREQ_BIN_OPTICAL_NIR;}
    if(bin==RT_FREQ_BIN_He1) {donation_target_bin=RT_FREQ_BIN_OPTICAL_NIR;}
    if(bin==RT_FREQ_BIN_He2) {donation_target_bin=RT_FREQ_BIN_OPTICAL_NIR;}
#endif
#endif
#if defined(RT_PHOTOELECTRIC) && defined(RT_INFRARED)
    if(bin==RT_FREQ_BIN_PHOTOELECTRIC) {donation_target_bin=RT_FREQ_BIN_INFRARED;} /* this is direct dust absorption, re-radiated in IR if we aren't explicitly modeling dust thermal physics (module here) */
#endif
#if defined(RT_NUV) && defined(RT_INFRARED)
    if(bin==RT_FREQ_BIN_NUV) {donation_target_bin=RT_FREQ_BIN_INFRARED;} /* this is direct dust absorption, re-radiated in IR if we aren't explicitly modeling dust thermal physics (module here) */
#endif
#if defined(RT_OPTICAL_NIR) && defined(RT_INFRARED)
    if(bin==RT_FREQ_BIN_OPTICAL_NIR) {donation_target_bin=RT_FREQ_BIN_INFRARED;} /* this is direct dust absorption, re-radiated in IR if we aren't explicitly modeling dust thermal physics (module here) */
#endif
    return donation_target_bin;
}




/***********************************************************************************************************/
/* below returns (1-exp(-x))/x , which is needed for averages through slabs and over time for radiative quantities. here for convenience */
/***********************************************************************************************************/
double slab_averaging_function(double x)
{
    /* this fitting function is accurate to ~0.1% at all x, and extrapolates to the correct limits without the pathological behaviors of (1-exp(-x))/x for very small/large x */
    return (1.00000000000 + x*(0.21772719088733913 + x*(0.047076512011644776 + x*0.005068307557496351))) /
           (1.00000000000 + x*(0.71772719088733920 + x*(0.239273440788647680 + x*(0.046750496137263675 + x*0.005068307557496351))));
}



/* simple code to make special exceptions for certain bands to allow radiation pressure forces to exceed absorbed photon momentum as needed */
int check_if_absorbed_photons_can_be_reemitted_into_same_band(int kfreq)
{
    int checker = 0; // default to no, but this isn't always true
#if defined(GALSF_FB_FIRE_RT_LONGRANGE)
    if(kfreq==RT_FREQ_BIN_FIRE_IR) {checker=1;} // skip
#endif
#if defined(RT_FREEFREE)
    if(kfreq==RT_FREQ_BIN_FREEFREE) {checker=1;} // skip
#endif
#if defined(RT_GENERIC_USER_FREQ) && !defined(RT_GREY_ABSORBER_TEST) /* the grey test band is a pure absorber */
    if(kfreq==RT_FREQ_BIN_GENERIC_USER_FREQ) {checker=1;} // skip
#endif
#if defined(RT_INFRARED)
    if(kfreq==RT_FREQ_BIN_INFRARED) {checker=1;} // skip
#endif
    return checker;
}



/*****************************************************************************
Routines specifically for handling thermal and radiative coupling between gas,
dust, and the IR radiation field component (RT_INFRARED)
*****************************************************************************/

#ifdef RT_INFRARED

/* return the minimum user-specified dust temperature. note there is nothing physical about this, just a convenience function since we enforce a minimum -gas- temperature */
double get_min_allowed_dustIRrad_temperature(void)
{
#if defined(GALSF)
    return DMAX(All.MinGasTemp, 2.73/All.cf_atime);
#endif
    return MIN_REAL_NUMBER;
}

#ifdef COOLING
/* Net heating of the gas by the IR band through the gas-phase part of the IR opacity over the cooling step, in CoolingRate's units
   (erg s^-1 cm^3, positive = gas heating), for the gas at T_gas: absorption of the band at c_tilde k_gas rho against the gas's own
   emission through the same opacity (Kirchhoff, the band filled to a T_gas blackbody, E_bb), the band as the reservoir:
       dE/dt = S - k (E - E_bb),  k = w c_tilde k_gas rho,  over dt:  E_to_gas = (E - E_bb)(1 - e^-x) + S dt (1 - (1 - e^-x)/x),  x = k dt,
   with S the band's source rate as the kicks take it, and no more than the band holds. The gas receives E_to_gas c/c_tilde (radiation
   energy at c_tilde stands for c/c_tilde as much gas energy). w is the weight of the gas opacity in the exchange. */
double rt_ir_gas_exchange_rate(int i, double T_gas, double w, struct particle_data *pp, struct gas_cell_data *cell)
{
    double dt = get_particle_timestep_in_physical(i, pp);
#ifdef TRANSPORT_SUBCYCLE_COOLING
    dt *= All.Transport_Subcycle_dt_fraction;
#endif
    if(!(dt > 0) || !(cell[i].Mass > 0) || !(w > 0)) {return 0;}
    double rho = cell[i].Density*All.cf_a3inv, vol = cell[i].Mass / rho;
    double x = w * C_LIGHT_CODE_REDUCED * rt_kappa_adaptive_IR_band(i, cell[i].Dust_Temperature, cell[i].Radiation_Temperature, -1, -1, pp, cell) * rho * dt;
    if(!(x > 0)) {return 0;}
    double f_abs = -expm1(-x), f_src = (x > 1.e-5) ? 1. + expm1(-x)/x : 0.5*x*(1. - x/3.); /* 1-e^-x and 1-(1-e^-x)/x */
    double e0 = DMAX(0, cell[i].Rad_E_gamma[RT_FREQ_BIN_INFRARED]), e_bb = (4.*5.67e-5/C_LIGHT_CGS) * pow(T_gas, 4) / UNIT_PRESSURE_IN_CGS * vol, de_src = 0;
#ifdef RT_EVOLVE_ENERGY
    de_src = (cell[i].Rad_Je[RT_FREQ_BIN_INFRARED] + cell[i].Dt_Rad_E_gamma[RT_FREQ_BIN_INFRARED]) * dt;
#ifdef RT_COMOVING
    de_src -= (C_LIGHT_CODE_REDUCED/C_LIGHT_CODE) * e0 * cell[i].ET[RT_FREQ_BIN_INFRARED].double_contract(cell[i].Gradients.Velocity) * All.cf_a2inv * dt;
#endif
#endif
    double de_to_gas = DMIN((e0 - e_bb) * f_abs + de_src * f_src, e0); /* band units, over dt */
    double nHcgs = HYDROGEN_MASSFRAC * rho * UNIT_DENSITY_IN_CGS / PROTONMASS_CGS;
    return (C_LIGHT_CODE/C_LIGHT_CODE_REDUCED) * (de_to_gas / vol) * UNIT_PRESSURE_IN_CGS / (dt * UNIT_TIME_IN_CGS) / (nHcgs * nHcgs);
}
#endif

/* dust_dE_cooling
Returns the derivative of the dust energy, to be root-solved to 0 to obtain
the equilibrium dust temperature assuming 0 dust heat capacity. Accounts for
dust emission/absorption to obtain a solution consistent with a backward-Euler
implicit cooling solution.

Parameters
----------
i - index of particle in particle list
Tgas - Assumed final gas temperature at the end of the timestep
Tdust - Dust temperature (generally the unknown quantity we need to solve for)
Tdust_fixedpoint_1 - Stores one possible fixed-point iterate for approximating the root (can use as a guess)
Tdust_fixedpoint_2 - Stores another possible fixed-point iterate for approximating the root 

Returns
-------
dE - net dust heating (=0 for dust in equilibrium)
*/
double dust_dE_cooling(int i, double Tgas, double Tdust, double* Tdust_fixedpoint_1, double* Tdust_fixedpoint_2, struct particle_data *pp, struct gas_cell_data *cell){
    COOL_ITER_COUNT(7);
    double dt = get_particle_timestep_in_physical(i, pp);
#ifdef TRANSPORT_SUBCYCLE_COOLING
    dt *= All.Transport_Subcycle_dt_fraction; /* cooling is called N times per hydro step, each with dt/N — projections here must match */
#endif
    double nHcgs = HYDROGEN_MASSFRAC * UNIT_DENSITY_IN_CGS * cell[i].Density * All.cf_a3inv / PROTONMASS_CGS;
    double lambda_to_dErad = (C_LIGHT_CODE_REDUCED/C_LIGHT_CODE) * nHcgs * nHcgs * (dt*UNIT_TIME_IN_CGS) / (cell[i].Density * All.cf_a3inv * UNIT_DENSITY_IN_CGS) / (UNIT_SPECEGY_IN_CGS) * cell[i].Mass; /* need to account for RSOL factors in emission/absorption rates */
    
    double dust_absorption_nonIR = 0;
    double Tdust_cell_saved = cell[i].Dust_Temperature; cell[i].Dust_Temperature = Tdust; /* band opacities below read the cell's dust fraction: make it the trial value, as emission already is */
    for(int k=0; k < N_RT_FREQ_BINS; k++){
#ifdef RT_CHEM_PHOTOION
        if(RT_BAND_IS_IONIZING(k)) {continue;} /* gas-phase absorption */
#endif
        if(k==RT_FREQ_BIN_INFRARED) {continue;} /* this is only counting up non-IR contributions, e.g. nebular NUV */
        double e_final = cell[i].Rad_E_gamma[k] + cell[i].Lambda_RadiativeCooling_toRHDBins[k] * lambda_to_dErad;
        e_final = DMAX(0,e_final); // check against overshoot into negative values
        double absrate_k = rt_absorption_rate(i, k, pp, cell) * dt; // this needs to be positive to sensible behavior here
        if(absrate_k > 0) {dust_absorption_nonIR += e_final * fabs(expm1(-absrate_k));}
    }
    cell[i].Dust_Temperature = Tdust_cell_saved;
    double alpha_gd = gas_dust_heating_coeff(i,Tgas,Tdust, pp, cell);
    double LambdaDust = alpha_gd * (Tgas-Tdust);
    double de_IR_dust = LambdaDust * lambda_to_dErad; // equates to *net* emission of radiation by dust (emission - absorption)
    double LambdaIR_gas = cell[i].Lambda_RadiativeCooling_toRHDBins[RT_FREQ_BIN_INFRARED];
    double de_IR_gas = LambdaIR_gas * lambda_to_dErad; // net emission by gas
    
    double kappa_dust_emission = rt_kappa_adaptive_IR_band(i, Tdust, Tdust, 1,1, pp, cell);
    double fac_emission = 4.*5.67e-5/(UNIT_PRESSURE_IN_CGS*UNIT_VEL_IN_CGS)*cell[i].Mass*(C_LIGHT_CODE_REDUCED/C_LIGHT_CODE)*dt;
    double dust_emission = fac_emission*kappa_dust_emission*pow(Tdust,4); // *total* dust emission
    
    double T_IR_0 = cell[i].Radiation_Temperature;
    double Tmax = DMAX(DMAX(Tgas, Tdust),T_IR_0), Tmin = DMIN(DMIN(Tgas,Tdust), T_IR_0);
    double e_IR_0 = cell[i].Rad_E_gamma[RT_FREQ_BIN_INFRARED];
    double e_IR_final = DMAX(e_IR_0 + de_IR_dust + de_IR_gas, 0);
    /* below we have some approximate scalings for the temperature modification, since the different photon-gas interchange operations can behave differently in terms of photon number changes (N_emitted - N_absorbed); we interpolate between regimes to prevent unphysical behavior in the strong-coupling limit */
    //double T_IR_final = (e_IR_final/e_IR_0) * T_IR_0; /* begin by guessing the value we would have if these operations conserved photon number */
    //if(T_IR_final > Tmax || T_IR_final < Tmin) { /* this gives an unphysical evolution in radiation temperature */
    //if(de_IR_gas + de_IR_dust < 0) {T_IR_final = T_IR_0;} else {  /* only absorption occurs, radiation temperature unmodified */
    double T_IR_final = e_IR_final / (DMAX(e_IR_0/T_IR_0,0) + DMAX(de_IR_gas / Tgas,0) + DMAX(de_IR_dust / Tdust,0) + MIN_REAL_NUMBER); // assume gas-phase IR component emitted at Tgas. /* if new emission occurs, radiation temperature updated assuming all energy gained comes from emission with radiation temperature = gas temperature; if absorption occurs, radiation temperature unmodified  */
    T_IR_final = DMAX(Tmin, DMIN(T_IR_final, Tmax)); // limiters for edge-cases above //
    //}}
#ifdef COOLING
    cell[i].Radiation_Temperature_CoolingWeighted = T_IR_final; // PFH: this had been protected by a Tdust < max, but that will give the wrong radiation temperature when radiation-gas (non dust) interactions like Compton or Kramers are important, needs to be set regardless of whether the dust itself is present
#endif
    double dE_dust = 0; // now count up the energy changes in the dust for us to solve for 0
    double dust_absorption = dust_absorption_nonIR;
    dust_absorption += e_IR_final * C_LIGHT_CODE_REDUCED * rt_kappa_adaptive_IR_band(i, Tdust, T_IR_final,-1,1, pp, cell) * cell[i].Density*All.cf_a3inv * dt;
    double result = LambdaDust * lambda_to_dErad + dust_absorption - dust_emission;
#ifdef RT_DIAG_IR_DOUBLE_COUNT
    rt_diag_dc_last[0] = dust_absorption - dust_absorption_nonIR; rt_diag_dc_last[1] = dust_absorption_nonIR; rt_diag_dc_last[2] = dust_emission; rt_diag_dc_last[3] = LambdaDust * lambda_to_dErad;
#endif

    double Tdust_fixed1_tmp = Tgas + (dust_absorption - dust_emission)/(alpha_gd*lambda_to_dErad + MIN_REAL_NUMBER); // make sure to include term in denominator to protect vs nans
    double Tdust_fixed2_tmp = sqrt(sqrt(DMAX(0,LambdaDust * lambda_to_dErad + dust_absorption)/(fac_emission * kappa_dust_emission + MIN_REAL_NUMBER))); // make sure to include term in denominator and MAX in numerator to protect vs nans
    // PFH: better behavior for 2 above is to bracket with solution for fixed dust absorption, which gives T2 = (T0 == above with Tdust = 0 in LambdaDust, positive-definite) x , where x solves x^4+b*x=1, b=((alpha_gd * lambda_to_dErad)/(fac_emission * kappa_dust_emission * T0^3)), should be dimensionless, for b << 1, x=1, for b >> 1, x->1/b; the above essentially jumps to b->infinity in the latter regime
    
    *Tdust_fixedpoint_1 = DMAX(Tdust_fixed1_tmp, 0); // check against overshoot into negative values
    *Tdust_fixedpoint_2 = DMAX(Tdust_fixed2_tmp, 0); // check against overshoot into negative values
    return result;
}

/* Returns the dust cooling rate LambdaDust in erg s^-1 cm^3, accounting for dust emission */
double rt_ir_lambdadust(int i, double T, struct particle_data *pp, struct gas_cell_data *cell){
    double Tdust, T_lower, T_upper, dE, dE_lower, dE_upper, dE_guess, dTdust_tol=1e-6;
    double Tdust_fixedpoint_1, Tdust_fixedpoint_2, dummy;
    COOL_ITER_COUNT(6);
    auto dE_of_dTdust = [&](double dTdust) {return dust_dE_cooling(i, T, T+dTdust, &Tdust_fixedpoint_1, &Tdust_fixedpoint_2, pp, cell);}; // solved in Tdust-T: LambdaDust ~ (T-Tdust) needs the difference resolved, not just Tdust
    if((All.Time==0 )|| (!isfinite(cell[i].Dust_Temperature))) {Tdust=T;} else {Tdust = DMIN(MAX_DUST_TEMP, cell[i].Dust_Temperature);}
#ifdef RT_DIAG_IR_DOUBLE_COUNT
    rt_diag_cr.dc_abs_ir = rt_diag_cr.dc_abs_nonir = rt_diag_cr.dc_emit = rt_diag_cr.dc_couple = 0;
#endif

    dE = dE_guess = dE_of_dTdust(Tdust-T);
    //if(cell[i].Dust_Temperature >= MAX_DUST_TEMP && dE > 0) {return 0;}
    if(Tdust_fixedpoint_1 <= 0) {Tdust_fixedpoint_1 = T;} // this means overshot to <0 from dust-gas coupling term, so set to equilibrium with gas temp as a guess
    if(Tdust_fixedpoint_1 > MAX_DUST_TEMP) {Tdust_fixedpoint_1 = MAX_DUST_TEMP;} // cap the guess
    if(Tdust_fixedpoint_2 > MAX_DUST_TEMP) {Tdust_fixedpoint_2 = MAX_DUST_TEMP;} // cap the guess
    // distance to the fixed-point estimates: sets the size of the first bracketing step
    double fixedpoint_error = DMIN(fabs(Tdust-Tdust_fixedpoint_2), fabs(Tdust-Tdust_fixedpoint_1))/Tdust;

    /* bracketing the dust temperature, stepping from the entry temperature in the direction of the net heating. The
       equilibrium solve stands in for a dust temperature evolving with finite heat capacity, which reaches the first
       equilibrium in its direction and cannot cross it, so the search must not jump: not to a fixed-point guess, not across
       an opacity-zone boundary (the residual can change sign just short of one and again just past it), and by at most a
       factor 1.25 per step either way (wider steps cross both roots of a narrow pair, e.g. near sublimation).
       Both directions are bounded: unbounded, the cooling-side
       loop underflows Tdust to zero and spins forever when dE never crosses zero -- a hung rank.
       The floor is also physical: dust cannot radiatively cool below the ambient radiation bath. */
    int n_iter = 0;
    double Tdust_floor = get_min_allowed_dustIRrad_temperature();
    if(dE < 0)
    {
        double scalefac = DMAX(0.9, 1-fixedpoint_error);
        T_upper = Tdust;
        dE_upper = dE_guess;
        while(dE < 0 && Tdust > Tdust_floor && n_iter < MAXITER) {
            T_upper = Tdust; dE_upper = dE; /* keep the bracket tight */
            Tdust = dust_opacity_zone_clip(Tdust, DMAX(Tdust*scalefac, Tdust_floor));
            dE = dE_of_dTdust(Tdust-T);
            if(dE==0){break;}
            scalefac = DMAX(0.8, scalefac*0.9);
            n_iter++;
        }
        if(dE < 0) { /* could not bracket downward: equilibrium is at/below the radiation-bath floor, or the cap was hit. Warn only on the cap -- the floor is a physical outcome */
            if(n_iter >= MAXITER) {PRINT_WARNING("Dust temperature bracketing (cooling side) failed to converge: i=%d iter=%d T=%g Tdust=%g Tfloor=%g dE=%g\n",i,n_iter,T,Tdust,Tdust_floor,dE);}
            cell[i].Dust_Temperature = DMAX(Tdust,Tdust_floor); return 0;
        }
        T_lower = Tdust, dE_lower = dE;
    } else {
        T_lower = Tdust, dE_lower = dE_guess;
        double scalefac = DMIN(1.1, 1+fixedpoint_error);
        while(dE > 0 && Tdust < MAX_DUST_TEMP && n_iter < MAXITER) {
            T_lower = Tdust; dE_lower = dE; /* keep the bracket tight */
            Tdust = dust_opacity_zone_clip(Tdust, DMIN(Tdust*scalefac, MAX_DUST_TEMP));
            dE = dE_of_dTdust(Tdust-T);
            if(dE==0){break;}
            scalefac = DMIN(1.25, scalefac*1.1);
            n_iter++;
        }
        if(dE > 0 && n_iter >= MAXITER && Tdust < MAX_DUST_TEMP) {
            PRINT_WARNING("Dust temperature bracketing (heating side) failed to converge: i=%d iter=%d T=%g Tdust=%g dE=%g\n",i,n_iter,T,Tdust,dE);
            cell[i].Dust_Temperature = DMIN(Tdust,MAX_DUST_TEMP); return 0;
        }
        if(dE > 0 && Tdust >= MAX_DUST_TEMP) {cell[i].Dust_Temperature = MAX_DUST_TEMP; return 0;} /* net heating up to the ceiling: the dust is sublimated, and stays so
            until the residual turns negative there. Without this the root solve below ran unbracketed and could land on the unstable root between the branches. */
        T_upper = Tdust, dE_upper = dE;
    }

    if(dE_lower * dE_upper > 0) {PRINT_WARNING("Failed to bracket Tdust solution for ID=%lld T=%g T_lower=%g T_upper=%g dE_lower=%g dE_upper=%g\n", (long long)(long long)i /* particle index */, T, T_lower,T_upper, dE_lower, dE_upper);}

    if(dE!=0){  // root-solve for Tdust
        /* solved in Tdust-T, with the tolerance relative to the smaller of |T-Tdust| and Tdust: in hot gas |T-Tdust| >> Tdust, and a
           tolerance relative to it alone leaves Tdust itself unresolved. The absolute tolerance, on the temperature scale, ends the
           solve when the root is at Tdust = T, where a relative one is zero */
        double rel_tol = dTdust_tol * DMIN(1., T_lower / DMAX(fabs(T_lower-T), fabs(T_upper-T)));
        Tdust = brent_rootfind(dE_of_dTdust, T_lower-T, T_upper-T, dE_lower, dE_upper, rel_tol, 1.e-12*T, MAXITER).x + T;
    }
    double LambdaDust = gas_dust_heating_coeff(i,T,Tdust, pp, cell) * (T-Tdust);
#if defined(RT_DIAG_IR_DOUBLE_COUNT) && defined(COOLING)
    {double Trad_cw = cell[i].Radiation_Temperature_CoolingWeighted; dust_dE_cooling(i, T, Tdust, &dummy, &dummy, pp, cell); cell[i].Radiation_Temperature_CoolingWeighted = Trad_cw;
     rt_diag_cr.dc_abs_ir = rt_diag_dc_last[0]; rt_diag_cr.dc_abs_nonir = rt_diag_dc_last[1]; rt_diag_cr.dc_emit = rt_diag_dc_last[2]; rt_diag_cr.dc_couple = rt_diag_dc_last[3];}
#endif
    cell[i].Lambda_RadiativeCooling_toRHDBins[RT_FREQ_BIN_INFRARED] += LambdaDust;
    cell[i].Dust_Temperature = Tdust;
    return LambdaDust;
}

#endif

/******************************************************************************************************
This returns the volumetric quantity de/dt = heat transfer from gas + photon absorption - emission 
for dust, which we will root-find to determine the dust temperature. 

dust_absorption_rate must be passed as the dust photon absorption rate per unit volume in code units,
correcting for the reduced speed of light if applicable.
******************************************************************************************************/
double dust_dEdt(int i, double T, double Tdust, double dust_absorption_rate, double fdustmet_init, struct particle_data *pp, struct gas_cell_data *cell)
{
    double nHcgs = HYDROGEN_MASSFRAC * UNIT_DENSITY_IN_CGS * cell[i].Density * All.cf_a3inv / PROTONMASS_CGS;    /* hydrogen number dens in cgs units */
    double fac_emission = 4.*5.67e-5/(UNIT_PRESSURE_IN_CGS*UNIT_VEL_IN_CGS)*cell[i].Density*All.cf_a3inv; // in code units
    double LambdaDust_fac = 0;
#ifdef COOLING
    if(T>0) {LambdaDust_fac = gas_dust_heating_coeff(i,T,Tdust, pp, cell) * nHcgs * nHcgs /(UNIT_PRESSURE_IN_CGS/UNIT_TIME_IN_CGS);}
#endif    
    double kappa_emission = rt_kappa_adaptive_IR_band(i, Tdust, Tdust, 1, 1, pp, cell);
    double dust_emission = fac_emission * kappa_emission * pow(Tdust,4);
#if defined(COOLING) && !defined(RT_INFRARED) // if we aren't doing RT self-consistently, approximate outward radiative transport rate in optically-thick regime
    double column = evaluate_NH_from_GradRho(cell[i].Gradients.Density,pp[i].KernelRadius,cell[i].Density,pp[i].NumNgb,1,i,pp);
    double tau = column * kappa_emission;
    dust_emission /= (1 + tau*tau); // e.g. Masunaha & Inutsuka 1999, Rafikov 2007
#endif
    double fac_abs = 1.; /* this will rescale the estimated absorption by the new dust-to-gas ratio */
    if(fdustmet_init > 0.) {fac_abs = return_dust_to_metals_ratio_vs_solar(i,Tdust, pp, cell) / fdustmet_init;}
    return LambdaDust_fac * (T-Tdust) + fac_abs*dust_absorption_rate - dust_emission;
}

#ifdef COOLING
/***********************************************************************************************************
Returns the equilibrium dust temperature as a function of gas temperature and dust absorption rate.
dust_absorption_rate must be passed as the photon energy absorption rate per unit volume in code units,
correcting for the reduced speed of light if applicable. If T=0 then gas-dust coupling is neglected
and we only solve for equilibrium between emission and absorption.
************************************************************************************************************/
double rt_eqm_dust_temp(int i, double T, double dust_absorption_rate, struct particle_data *pp, struct gas_cell_data *cell)
{
    double T_old, T_lower=0, T_upper=MAX_REAL_NUMBER, T_secant, Tdust_guess, Tdust, dEdt, dEdt_upper, dEdt_lower, dEdt_guess, scalefac;
    double Tmax=1e10; // upper-bound dust temperature above which we definitely don't believe our detailed (tiny) dust abundance
    Tmax = MAX_DUST_TEMP; // this is now a global variable
    /* First we come up with a reasonable guess for the dust temp based on available info */
#ifdef RT_INFRARED
    Tdust_guess = DMIN(DMAX(cell[i].Dust_Temperature, 1.), MAX_DUST_TEMP); // previous dust temperature should be a good guess
#else // case where we don't have a pre-computed dust temp, use asymptotic limits to get a good guess
    double Zfac = 1.0;
#ifdef METALS
    if(i>=0) {Zfac = pp[i].Metallicity[0]/All.SolarAbundances[0];}
#endif
    double rho_c_arad_fac = (4.*5.67e-5)/(UNIT_VEL_IN_CGS*UNIT_PRESSURE_IN_CGS)*cell[i].Density*All.cf_a3inv; // a c rho in code units
    Tdust_guess = sqrt(cbrt(100 * dust_absorption_rate/(rho_c_arad_fac * (0.1*UNIT_SURFDEN_IN_CGS) * Zfac)));  // guess neglecting gas-dust coupling term and assuming a beta=2 emission opacity law kappa = 0.1 cm^2/g Z (T/10K)^2
    Tdust_guess = DMAX(Tdust_guess, sqrt(sqrt(dust_absorption_rate / (rho_c_arad_fac * (5.*UNIT_SURFDEN_IN_CGS) * Zfac)))); // account for how opacity tops out around 5 Z cm^2/g
#ifdef COOLING // account for gas-dust coupling
    double nHcgs = HYDROGEN_MASSFRAC * UNIT_DENSITY_IN_CGS * cell[i].Density * All.cf_a3inv / PROTONMASS_CGS;    /* hydrogen number dens in cgs units */
    double LambdaDust_fac = gas_dust_heating_coeff(i,T,Tdust_guess, pp, cell) * nHcgs * nHcgs /(UNIT_PRESSURE_IN_CGS/UNIT_TIME_IN_CGS);
    double Tdust_coupled = T - rho_c_arad_fac * rt_kappa_adaptive_IR_band(i,T,T,1,0, pp, cell) * pow(T,4) / (LambdaDust_fac+MIN_REAL_NUMBER); // bound for the gas-dust coupled regime assuming T ~ Td
    Tdust_guess = DMAX(Tdust_coupled, Tdust_guess);
#endif
#endif // end non-RT case for guess
    /* We now have our initial guess */    
    if(T==0) {return Tdust_guess;} // if just calling for a rough estimate this is good enough

    Tdust = Tdust_guess;
    int n_iter=0;
    double fdustmet_init = return_dust_to_metals_ratio_vs_solar(i, Tdust, pp, cell); /* need this for reference but can't let it change over iterations */
    dEdt_guess = dEdt = dust_dEdt(i,T,Tdust_guess,dust_absorption_rate,fdustmet_init, pp, cell);
    
    if(dEdt==0){return Tdust_guess;}
    /* bracketing the dust temperature */
    if(dEdt < 0)
    {
	scalefac = 0.9;
	double Tdust_floor = 2.73 / All.cf_atime; /* CMB temperature: dust cannot cool below the ambient radiation bath, so the downward bracket stops here */
	T_upper = DMIN(Tmax,Tdust), dEdt_upper = dEdt_guess; 
	while(dEdt<0 && Tdust > Tdust_floor && n_iter < MAXITER) {
	    T_upper = Tdust; dEdt_upper = dEdt; /* keep the bracket tight */
	    Tdust = dust_opacity_zone_clip(Tdust, DMAX(Tdust*scalefac, Tdust_floor)); /* never step across an opacity-zone boundary: a root can sit just short of one */
	    dEdt = dust_dEdt(i,T,Tdust,dust_absorption_rate,fdustmet_init, pp, cell);
        if(dEdt==0){return Tdust;}
	    scalefac *= 0.9; 
	    n_iter++;
	}
	if(dEdt < 0)
	{   /* no downward bracket: the equilibrium sits at or below the floor, or the cap was hit. A negative
	       absorption rate has no root at all, and the unguarded loop then shrank Tdust to zero and spun
	       forever (every rank of a FIRE RT run stuck in its first kick). Return the floored value. */
	    if(n_iter >= MAXITER) {PRINT_WARNING("Dust temperature bracketing (cooling side) failed to converge: ID=%lld iter=%d T=%g Tdust=%g Tfloor=%g dEdt=%g absorption_rate=%g", (long long)pp[i].ID, n_iter, T, Tdust, Tdust_floor, dEdt, dust_absorption_rate);}
	    return DMAX(Tdust,Tdust_floor);
	}
	T_lower = Tdust, dEdt_lower = dEdt;
    } else {
	T_lower = Tdust, dEdt_lower = dEdt_guess;
	scalefac = 1.1;
	while(dEdt>0 && Tdust < Tmax && n_iter < MAXITER) {
	    T_lower = Tdust; dEdt_lower = dEdt; /* keep the bracket tight */
	    Tdust = dust_opacity_zone_clip(Tdust, DMIN(Tdust*scalefac, Tmax));
	    dEdt = dust_dEdt(i,T,Tdust,dust_absorption_rate,fdustmet_init, pp, cell);
        if(dEdt==0){return Tdust;}
	    scalefac *= 1.1; 
	    n_iter++;
	    }
	    if(n_iter >= MAXITER && dEdt > 0) {PRINT_WARNING("Dust temperature bracketing (heating side) failed to converge: ID=%lld iter=%d T=%g Tdust=%g dEdt=%g", (long long)pp[i].ID, n_iter, T, Tdust, dEdt);}
	    T_upper = Tdust, dEdt_upper = dEdt;
    }     
    if(T_upper==Tmax && dEdt_upper > 0) {return Tmax;}
    if(T_lower>=Tmax) {return Tmax;}

    /* A Brent solve used to sit here, disabled (PFH): it struggled in hyper-zoom-in runs with dust near the maximum
       temperature, where this secant iteration proved more robust. */

    /* secant iterations on the bracket tightened above, bisection as the fallback. Convergence is on the bracket
       width: a step-size test cannot tell a converged secant step from one that stalled on a bracket end. The width is
       taken to 1e-12 of Tdust: with a looser stop the answer depends on the path to it, so inputs differing in the last
       bit (as between runs on different numbers of ranks) gave dust temperatures differing by up to the tolerance. A
       secant step shorter than half the tolerance is lengthened to that, toward the root, so the bracket closes from the
       other side instead of creeping in by bisection. */
    T_old = T_lower; double dEdt_old = dEdt_lower; Tdust = T_upper; dEdt = dEdt_upper;
    const double Tdust_reltol = 1.e-12;
    while((T_upper - T_lower) > Tdust_reltol * T_upper)
    {
        T_secant = Tdust - dEdt * (Tdust - T_old) / (dEdt - dEdt_old);
        if(fabs(T_secant - Tdust) < 0.5 * Tdust_reltol * T_upper) {T_secant = Tdust + ((dEdt > 0) ? 0.5 : -0.5) * Tdust_reltol * T_upper;}
        if(T_secant > T_lower && T_secant < T_upper && fabs(T_secant - Tdust) < 0.5*(T_upper - T_lower)) {
            T_old = Tdust; dEdt_old = dEdt; Tdust = T_secant;
        } else { // secant step left the bracket or stopped moving: bisect in log space instead
            T_old = Tdust; dEdt_old = dEdt; Tdust = sqrt(T_lower*T_upper);
        }
        dEdt = dust_dEdt(i,T,Tdust,dust_absorption_rate,fdustmet_init, pp, cell);
        if(dEdt == 0) {break;}
        if(dEdt>0) {T_lower=Tdust; dEdt_lower=dEdt;} else {T_upper=Tdust; dEdt_upper=dEdt;}
        n_iter++;
        if(n_iter > MAXITER-10) {
            PRINT_WARNING("Warning: Dust temperature iteration converging slowly: ID=%lld iter=%d T=%g Tdust=%g Tdust_guess=%g T_upper=%g T_lower=%g dEdt=%g.\n",(long long)(long long)i /* particle index */,n_iter,T,Tdust,Tdust_guess, T_upper, T_lower,dEdt);
            if(n_iter > MAXITER){break;}
        }
    }

    
    return Tdust;
}
#endif

/***********************************************************************************************************/
/* returns the fraction of a blackbody SED in a given photon energy band - accurate to <1% over all wavelengths
   E_lower - lower end of the energy band in eV
   E_upper - upper end of the energy band in eV
   T_eff - effective blackbody temperature of the SED, in K
*/
/***********************************************************************************************************/
double blackbody_lum_frac(double E_lower, double E_upper, double T_eff)
{
    double k_B = 8.617e-5; // Boltzmann constant in eV/K
    double x1 = E_lower / (k_B * T_eff), x2 = E_upper / (k_B * T_eff), f_lower, f_upper;
    if(x1 < 3.40309){
      f_lower = (131.4045728599595*x1*x1*x1)/(2560. + x1*(960. + x1*(232. + 39.*x1))); // approximation of integral of Planck function from 0 to x1, valid for x1 << 1
    } else {
      f_lower = 1 - (0.15398973382026504*(6. + x1*(6. + x1*(3. + x1))))*exp(-DMIN(x1,40.)); // approximation of Planck integral for large x
    }
    if(x2 < 3.40309){
      f_upper = (131.4045728599595*x2*x2*x2)/(2560. + x2*(960. + x2*(232. + 39.*x2))); // approximation of integral of Planck function from 0 to x2, valid for x2 << 1
    } else {
      f_upper = 1 - (0.15398973382026504*(6. + x2*(6. + x2*(3. + x2))))*exp(-DMIN(x2,40.)); // approximation of Planck integral for large x
    }
    double df = f_upper - f_lower;
    if(df<=0) {if(x2<=x1) {return 0;} else {if(x1>4.) {if(x1<120.) {return 0.15398973382026504*(6.+x1*(6.+x1*(3.+x1)))*exp(-DMIN(x1,120.));} else {return 2.e-47;}}}}
    return DMAX(df, 0);
}

/* subroutine to return the photon energy density [in physical code units] in a given band range [i - index of star particle, E_lower - lower end of the energy band in eV, E_upper - upper end of the energy band in eV] */
double rt_irband_egydensity_in_band(int i, double E_lower, double E_upper, struct gas_cell_data *cell)
{
#if defined(RT_INFRARED)
    double u_gamma = cell[i].Rad_E_gamma[RT_FREQ_BIN_INFRARED] * (cell[i].Density*All.cf_a3inv/cell[i].Mass) * blackbody_lum_frac(E_lower, E_upper, cell[i].Radiation_Temperature);
    if(!isfinite(u_gamma) || (u_gamma<0)) {u_gamma = 0;}
    return u_gamma;
#else
    return 0;
#endif
}

/***********************************************************************************************************/
/* returns the fraction of a star's SED (approximated as a blackbody) in a given photon energy band - accurate to <1% over all wavelengths
   i - index of star particle
   E_lower - lower end of the energy band in eV
   E_upper - upper end of the energy band in eV
*/
/***********************************************************************************************************/
double stellar_lum_in_band(int i, double E_lower, double E_upper, struct particle_data *pp, struct gas_cell_data *cell)
{
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION) && (SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION == 2)
    double r_sol = pp[i].ProtoStellarRadius_inSolar, l_sol = pp[i].StarLuminosity_Solar;
#elif defined(SINGLE_STAR_SINK_DYNAMICS) // use generic fits based on mass
    double l_sol=sink_lum_bol(0,pp[i].Mass,i)*UNIT_LUM_IN_SOLAR, m_sol=pp[i].Mass*UNIT_MASS_IN_SOLAR, r_sol=pow(m_sol,0.738); // L/Lsun, M/Msun, R/Rsun
#else
    double l_sol=1., r_sol=1.; // nothing usefully defined for the above - default to solar-type stars //
#endif
    double T_eff = 5780. * pow(l_sol/(r_sol*r_sol), 0.25);
    double f = blackbody_lum_frac(E_lower, E_upper, T_eff);
    return f * l_sol / UNIT_LUM_IN_SOLAR;
}




#if defined(CHIMES_STELLAR_FLUXES) && (defined(RADTRANSFER) || defined(RT_USE_GRAVTREE))
/* The following routines are fitting functions that are used to obtain the luminosities in the 6-13.6 eV energy band (i.e. G0)
 * and the >13.6 eV band (i.e. H-ionising), which will be used by CHIMES. These functions were fit to Starburst99 models
 * that used the Geneva 2012/13 tracks with v=0.4 rotation and Z=0.014 metallicity. These are separated because CHIMES uses its special age-bins isntead of freq-bins */

double chimes_G0_luminosity(double stellar_age, double stellar_mass) // age in Myr, mass in Msol, return value in Habing units * cm^2
{
  double zeta = 6.5006802e29;
  if (stellar_age < 4.07) {return stellar_mass * exp(89.67 + (0.172 * pow(stellar_age, 0.916)));}
    else {return stellar_mass * zeta * pow(1773082.52 / stellar_age, 1.667) * pow(1.0 + pow(stellar_age / 1773082.52, 28.164), 1.64824);}
}

double chimes_ion_luminosity(double stellar_age, double stellar_mass) // age in Myr, mass in Msol, return value in s^-1
{
  double zeta = 3.2758118e21;
  if (stellar_age < 3.71) {return stellar_mass * exp(107.21 + (0.111 * pow(stellar_age, 0.974)));}
    else {return stellar_mass * zeta * pow(688952.27 / stellar_age, 4.788) * pow(1.0 + pow(stellar_age / 688952.27, 1.124), -17017.50356);}
}

int rt_get_source_luminosity_chimes(int i, int mode, double *lum, double *chimes_lum_G0, double *chimes_lum_ion, struct particle_data *pp, struct gas_cell_data *cell)
{
    {int j; for(j=0;j<CHIMES_LOCAL_UV_NBINS;j++) {chimes_lum_G0[j]=0; chimes_lum_ion[j]=0;}} // callers use these for any active source, not only the stars set below
    int value_to_return = 0;
    value_to_return = rt_get_source_luminosity(i, mode, lum, pp, cell); // call routine as normal for all bands, before adding chimes-specific details
    if( ((pp[i].Type == 4)||((All.ComovingIntegrationOn==0)&&((pp[i].Type == 2)||(pp[i].Type==3)))) && (pp[i].Mass>0) && (pp[i].KernelRadius>0) )
    {
        int age_bin; double age_Myr=1000.*evaluate_stellar_age_Gyr(i), log_age_Myr=log10(age_Myr), stellar_mass=pp[i].Mass*UNIT_MASS_IN_SOLAR;
        if(log_age_Myr < CHIMES_LOCAL_UV_AGE_LOW) {age_bin = 0;} else if (log_age_Myr < CHIMES_LOCAL_UV_AGE_MID) {age_bin = (int) floor(((log_age_Myr - CHIMES_LOCAL_UV_AGE_LOW) / CHIMES_LOCAL_UV_DELTA_AGE_LOW) + 1);} else {
            age_bin = (int) floor((((log_age_Myr - CHIMES_LOCAL_UV_AGE_MID) / CHIMES_LOCAL_UV_DELTA_AGE_HI) + ((CHIMES_LOCAL_UV_AGE_MID - CHIMES_LOCAL_UV_AGE_LOW) / CHIMES_LOCAL_UV_DELTA_AGE_LOW)) + 1);
            if (age_bin > CHIMES_LOCAL_UV_NBINS - 1) {age_bin = CHIMES_LOCAL_UV_NBINS - 1;}}

        chimes_lum_G0[age_bin] = chimes_G0_luminosity(age_Myr,stellar_mass) * All.Chimes_f_esc_G0;
        chimes_lum_ion[age_bin] = chimes_ion_luminosity(age_Myr,stellar_mass) * All.Chimes_f_esc_ion;
    }
    return value_to_return;
}
#endif 



/*--------------------------------------------------------------------
  calculate the IR dust opacity [in physical code units = Length^2/Mass].
   NOTE: The flag do_emission_absorption_scattering_opacity toggles special behaviour.
   -1: returns the absorption opacity only, using the radiation temperature
    0: returns the scattering+absorption opacity using the radiation temperature (usually want this)
    1: returns the *emission* opacity, assuming the dust+gas radiates as a blackbody (depends only on T_dust)
   likewise, dust_or_gas_opacity_only_flag toggles different behaviors:
    0: total IR-band opacity,
    1: opacity -only- from dust,
   -1: opacity -only- from non-dust 
--------------------------------------------------------------------*/
double rt_kappa_adaptive_IR_band(int i, double T_dust, double Trad, int do_emission_absorption_scattering_opacity, int dust_or_gas_opacity_only_flag, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(do_emission_absorption_scattering_opacity==1) {Trad = T_dust;} // if we want the emissivity then we assume radiation emitted at T_dust
    Trad = DMAX(Trad, MIN_REAL_NUMBER); // guard against non-positive Trad reaching the log10 below: negative values make it NaN, which propagates into an unguarded table-index cast (rt_dust_opacity.cc) and segfaults
    double fac=UNIT_SURFDEN_IN_CGS, x = 4.*log10(Trad) - 8., kappa=0, T_dust_opacitytable = T_dust; // needed for fitting functions to opacities (may come up with cheaper function later)
    double dx_excess=0; if(x > 7.) {dx_excess=x-7.; x=7.;} // cap for maximum temperatures at which fit-functions should be used //
    //if(x < -4.) {x=-4.;} // cap for minimum temperatures at which fit functions below should be used //
    double Zfac = 1.0, dust_to_metals_vs_standard = return_dust_to_metals_ratio_vs_solar(i, T_dust, pp, cell); // avoid call to return_dust_to_metals_ratio_vs_solar to avert circular dependency
#ifdef METALS
    if(i>=0) {Zfac = pp[i].Metallicity[0]/All.SolarAbundances[0];}
#endif

    if(dust_or_gas_opacity_only_flag >= 0) // dust opacities
    {
        // use fancy detailed fit with composition varying by dust temperature
        /* opacities are from tables of Semenov et al 2003; we use their 'standard'
         model, for each -dust- temperature range (which gives a different dust composition,
         hence different wavelength-dependent specific opacity). We then integrate to
         get the Rosseland-mean opacity for the given dust composition, assuming
         the radiation is a blackbody with the specified -radiation- temperature.
         We adopt their 'porous 5-layered sphere' model for dust composition.
         We use simple fitting functions to the full tabulated data: however, note that
         (because the blackbody assumption smoothes fine structure in the opacities),
         the deviations from the fit functions are much smaller than the deviations owing
         to different grain composition choices (porous/non, composite/non, 5-layer/aggregated/etc)
         in Semenov et al's paper */
        kappa = dust_planck_mean_opacity(Trad, T_dust_opacitytable);
#ifdef RADTRANSFER
        if((do_emission_absorption_scattering_opacity==1) || (do_emission_absorption_scattering_opacity==-1)) {
            kappa *= (1.-0.5/(1.+((725.*725.)/(1.+Trad*Trad)))); /* rough interpolation for dust depending on the radiation temperature: high Trad, this is 1/2, low Trad, gets closer to unity */
        } /* multiply by (1-albedo) because absorption depends only on albedo, and emission cross section depends only on kappa_absorption */
#endif
        kappa *= Zfac*dust_to_metals_vs_standard; // the above are all dust opacities, so they scale with dust content per our usual expressions
    }
    
    if(dust_or_gas_opacity_only_flag <= 0) // non-dust (e.g. gas-phase) IR opacities
    {
        /* this is an approximate result for a wide range of low-to-high-temperature opacities -not- from the dust phase, but provides a pretty good fit from 1.5e3 - 1.0e9 K, and valid at O(1) level down to <10 K, with updates from PFH in Sept 2022 */
        double x_elec = 1., zmetals = 0.014;
#if defined(COOLING) && !defined(CHIMES)
        x_elec = cell[i].Ne; // actual free electron fraction
#endif
#ifdef METALS
        zmetals = pp[i].Metallicity[0];
#endif
        double f_neutral_approx = DMAX(0., 1.-x_elec); /* approximate neutral fraction (good enough for us for what we need below) */
        double f_free_metals_approx = zmetals * DMAX(0, 1.-0.5*dust_to_metals_vs_standard); /* metal mass fraction times the free (not locked in dust abundance), assuming the default solar scaling is 1/2 */
        double Tgas=1. + 0.59*(cell[i].gamma_eos_value()-1.)*U_TO_TEMP_UNITS*cell[i].InternalEnergyPred, rho_cgs = cell[i].Density*All.cf_a3inv*UNIT_DENSITY_IN_CGS; /* crude estimate of gas temperature to use with scalings below, and gas density in cgs */
        double k_electron = 0.4 * HYDROGEN_MASSFRAC * x_elec / ((1. + 2.7e11*rho_cgs/(Tgas*Tgas)) * (1. + pow(Trad/4.5e8, 0.86))); /* Thompson scattering (non-relativistic), scaling with free electron fraction [remembering that in our units, x_elec is n_e/n_H_nuclei, not scaled to total nuclear number]; includes corrections for partial degeneracy at low gas temperatures from Buchler et al. 1976, and Klein-Nishina terms at high radiation temperatures >1e9 */
        double k_molecular = 0.1 * (f_free_metals_approx + 3.e-9) * f_neutral_approx; /* molecular line opacities, which should only dominate at low-temperatures in the fits below, but are not really assumed to extrapolate to the very low densities we apply this to here; this works ok comparing e.g. Lenzuni, Chernoff & Salpeter 1991 ApJS 76 759L [opacities for metal free gases], using the 3e-9 to represent the H2 molecular opacity (really low, only here for completeness) */
#if defined(COOL_MOLECFRAC_NONEQM)
        k_molecular *= cell[i].MolecularMassFraction;
#endif
        double k_Kramers = 4.0e25 * (1.+HYDROGEN_MASSFRAC) * (f_free_metals_approx * exp(-DMIN(1.5e5/Trad,40.)) + 0.001*x_elec) * rho_cgs / (Trad*Trad*Trad*sqrt(Tgas)); /* free-free, bound-free, bound-bound transitions. bound-bound is small except at discrete wavelengths, so in a mean for a broad-band like we have here, is negligible. the 0.001 term is free-free, independent of metallicity, but note the power of the free electron fraction. the bound-free depends on metal ions here by assumption, specifically those not locked in dust, being ionized -- hence the exponential suppression at low radiation temperatures where the bound states cannot be ionized. the overall Tgas dependence here comes from the sound speed, the Trad from the wavelength (1/nu^3) dependence of the opacity */
        double k_effective_Fe = 1.5e20 * f_free_metals_approx * rho_cgs / (Trad*Trad) * exp(-DMIN(pow(0.8e4/Trad,4),40.)) * exp(-DMIN(pow(Trad/0.7e6,2),40.)); /* crude approximation to the iron line-blanketing opacity calculations from Jiang et al. 2015+2016 */
        k_Kramers += k_effective_Fe;
        double k_Rayleigh = f_neutral_approx * DMIN(5.e-19 * pow(Trad,4) , 0.2*(1.+ HYDROGEN_MASSFRAC)); /* rayleigh scattering from atomic gas [caps at thompson, much lower at low-T here] */
#ifdef COOLING
#ifdef RT_CHEM_PHOTOION
        double x_Hp = cell[i].HII, x_H0 = cell[i].HI;
#else
        double u_in=cell[i].InternalEnergy, rho_in=cell[i].Density*All.cf_a3inv, mu=1, ne=1, nHI=0, nHII=0, nHeI=1, nHeII=0, nHeIII=0;
        double temp = ThermalProperties(u_in, rho_in, i, &mu, &ne, &nHI, &nHII, &nHeI, &nHeII, &nHeIII, pp, cell);
        double x_Hp = nHII, x_H0 = nHI;
#endif
        double x_Hminus = 4.e-10 * Tgas * x_elec * x_H0 / ((1. + x_Hp*300. + x_elec*1000.*(Tgas/1.3e4)*(Tgas/1.3e4)/(1.+(Tgas/1.3e4)*(Tgas/1.3e4)) + 4.e-17*1.) * (1. + Tgas/3.e4)); /* H- abundance: see series of equations in our non-equilbrium molecular solver (from e.g. Glover and Jappsen 2007 and other sources), with simple but accurate enough for our purposes replacements to make it quick to compute these to the needed accuracy for our purposes. note we need the free-electron fraction, neutral fraction, and free proton fraction. these denominator terms quantify differences from the idealized scaling assumed here, which assumes an idealized scaling of xH0~1~constant and near-vanishing xHp and x_e, for lower temperatures. last term assumes a constant photon-to-baryon ratio for scaling to different environments */
        double k_Hminus_bf = 4.2e7 * pow(8760./Trad, 1.5) * exp(-DMIN(8760./Trad,40.)); /* bound-free H- opacity, from using the fitting functions in John 1988 [A&A, 193, 189], integrating over the Planck function for a flux-mean opacity (Rosseland mean ill-defined here because need all components since this vanishes outside certain ranges) */
        double phi_hm = DMIN(Tgas/5040.,2.), k_Hminus_ff = 1.9e6 * pow(8760./Trad, 2) * exp(-DMIN(8760./Trad,40.)) * (0.6-2.5*sqrt(phi_hm)+2.5*phi_hm+2.7*phi_hm*sqrt(phi_hm)); /* free-free H- opacity, mixing the fits from John and references in Lenzuni, Chernoff, & Salpeter, but re-calculated for arbitrary radiation vs gas temperature. note this will appear to give differences from their opacities, the main difference comes not from this expression (which is simplified) but from the different x_H- and x_e, which owes to a very different chain of expressions, which give a quite different result in the end. */
        double k_Hminus = x_Hminus * (k_Hminus_bf + k_Hminus_ff); /* add both together */
#else
        double k_Hminus = 1.1e-25 * sqrt((zmetals + 1.e-5) * rho_cgs) * pow(Tgas,7.7) * exp(-DMIN(8760./Trad,40.)); /* negative H- ion opacity (this is a fit for stellar atmospheres, which has a very strong temp dependence because of implicit free-electron and H- scaling with T, but that's not as useful for us since we're tracking the chemistry we need here) */
#endif
        double k_radiative = k_molecular + k_Kramers + k_Hminus + k_electron + k_Rayleigh; /* we don't want a rosseland mean here given our band divisions (already kramers and H- and molecular are rosseleand-mean-ized in fact within themselves), but here different sources should add linearly for a flux-mean */
        if((do_emission_absorption_scattering_opacity==1) || (do_emission_absorption_scattering_opacity==-1)) {k_radiative -= k_electron;} /* here we just want absorption/emission, not scattering opacity, so we do not include the free electron term */
        kappa += k_radiative; /* add this to the dust opacity we have already calculated above */
    }
    
    return kappa * fac;
}
