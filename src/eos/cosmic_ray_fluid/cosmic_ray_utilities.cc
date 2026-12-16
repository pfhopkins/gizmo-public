#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../../declarations/allvars.h"
#include "../../core/proto.h"
/* Function bodies now in cosmic_ray_functions.h (single source of truth).
   Define KOKKOS_INLINE_FUNCTION as empty so functions are non-inline here,
   providing externally-visible symbols for other TUs that link via proto.h.
   Under COSMIC_RAY_SUBGRID_LEBRON the header's source-injection helpers pull in
   the stellar/sink leaf cores; pre-include those leaf headers inline (guard-locked,
   after kernel.h which sink_functions.h needs) before the non-inline re-include so
   their inline helpers are not re-emitted strong here. */
#ifdef COSMIC_RAY_SUBGRID_LEBRON
#define GRAVTREE_SOURCE_HOST_OWNER_TU
#include "../../mesh/kernel.h"
#include "../../galaxy_sf/stellar_evolution_functions.h"
#include "../../sinks/sink_functions.h"
#endif
#undef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION
#include "cosmic_ray_functions.h"
#ifdef COSMIC_RAY_SUBGRID_LEBRON
#undef GRAVTREE_SOURCE_HOST_OWNER_TU
#endif

/*! Routines for cosmic ray 'fluid' modules (as opposed to the explicit CR-PIC methods, which are in the grain+particles section of the code)
 * This file was written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#ifdef COSMIC_RAY_FLUID

/* cosmicrayfluid_rsol_corrfac: definition now in cosmic_ray_functions.h */

/* Get_Gas_CosmicRayPressure: definition now in cosmic_ray_functions.h */


#if defined(CRFLUID_EVOLVE_SPECTRUM)
/* routine which defines the actual bin list for the multi-bin spectral CR models. note the number of entries MUST match the hard-coded N_CR_PARTICLE_BINS defined in allvars.h */
void CR_spectrum_define_bins(void)
{
#if (CRFLUID_EVOLVE_SPECTRUM == 2)
    int species_list[N_CR_PARTICLE_SPECIES]={-2, -1, +1, 2,   6, 4, 5,  7}; // {-2=positrons, -1=electrons, 1=protons, 2=B, 3=C, 4=Be7+9, 5=Be10, 6=CNO, 7=antiprotons}
    double charge_v[N_CR_PARTICLE_SPECIES] ={ 1, -1,  1, 5, 7.4, 4, 4, -1}; // list of charge for each of the species above, matched to their codes
#else
    int species_list[N_CR_PARTICLE_SPECIES]={-1, 1};
    double charge_v[N_CR_PARTICLE_SPECIES] ={-1, 1};
#endif
    
#define CR_NUMBER_OF_R_BINS_FOR_LEPTONIC_SPECIES 11 /* needs to be defined to match below, both hard-coded here */
#define CR_NUMBER_OF_R_BINS_FOR_HADRONIC_SPECIES 8  /* needs to be defined to match below, both hard-coded here; note, we by default don't go to extremely low-energy proton bins since those have incredibly rapid Coulomb loss times, which without continuous injection grind the code down and just give zero energy in the bins */
    int k; double R[N_CR_PARTICLE_BINS], Z[N_CR_PARTICLE_BINS]; int spec[N_CR_PARTICLE_BINS], ispec, n0=0;
    double R_lepton[CR_NUMBER_OF_R_BINS_FOR_LEPTONIC_SPECIES]={3.16227766e-03, 1.00000000e-02, 3.16227766e-02, 1.00000000e-01, 3.16227766e-01, 1.00000000e+00, 3.16227766e+00, 1.00000000e+01, 3.16227766e+01, 1.00000000e+02, 3.16227766e+02};
    double R_nuclei[CR_NUMBER_OF_R_BINS_FOR_HADRONIC_SPECIES]={1.00000000e-01, 3.16227766e-01, 1.00000000e+00, 3.16227766e+00, 1.00000000e+01, 3.16227766e+01, 1.00000000e+02, 3.16227766e+02};
    for(ispec=0;ispec<N_CR_PARTICLE_SPECIES;ispec++)
    {
        int is_lepton=0, nmax=CR_NUMBER_OF_R_BINS_FOR_HADRONIC_SPECIES; if(species_list[ispec] < 0) {is_lepton=1; nmax=CR_NUMBER_OF_R_BINS_FOR_LEPTONIC_SPECIES;}
        for(k=0;k<nmax;k++) {Z[n0]=charge_v[ispec]; spec[n0]=species_list[ispec]; if(is_lepton) {R[n0]=R_lepton[k];} else {R[n0]=R_nuclei[k];} n0++;}
    }
    
    /* for ease-of-use purposes rather than adding a bunch of extra flags, we will use spec = -2 to signify positrons. the code will understand what to do with them and treat them with the correct charge, but its just a special
        flag. otherwise the charge should correspond to -1 for electrons, or to the fully-ionized charge of a given nucleus (e.g. its atomic number, 1=p/H, 2=He, etc. [some can have hard-coded behaviors/cross-sections below for various processes designed for their use as tracers, including e.g. 4=Be, 5=B, 6/7/8=C/N/O, etc.)
     can use some slightly-offset values if desired to hard-code special flags, or code a shared weight here [e.g. weight in amu] to represent different isotopes, if desired (e.g. 10Be vs 7Be) */
    int ibin=0, ilast=-200; for(k=0;k<N_CR_PARTICLE_BINS;k++) {if(ibin>=N_CR_PARTICLE_SPECIES) {continue;} else {if(spec[k] != ilast) {All.CR_species_ID_active_list[ibin]=spec[k]; ilast=spec[k]; ibin++;}}} /* creates list of all species here that are active */
    for(k=0;k<N_CR_PARTICLE_BINS;k++) {All.CR_global_rigidity_at_bin_center[k]=R[k]; All.CR_global_charge_in_bin[k]=Z[k]; All.CR_species_ID_in_bin[k]=spec[k];}

#if 1 // (CRFLUID_EVOLVE_SPECTRUM == 2) // now even the simpler network has secondary e-, important for dense regions synchrotron
    /* note that some of our assumptions here and below are hard-coded to the fact below that the species are -ordered- in the order given by 'species list' at the top */
    int temp_species_map[100]; int min_species_id=99999, id_last=-200, n00=0, j; for(k=0;k<N_CR_PARTICLE_SPECIES;k++) {if(species_list[k]<min_species_id) {min_species_id=species_list[k];}}
    int id_map_offset=0; if(min_species_id<0) {id_map_offset=-min_species_id;}
    for(k=0;k<N_CR_PARTICLE_BINS;k++) {if(All.CR_species_ID_in_bin[k] != id_last) {id_last=All.CR_species_ID_in_bin[k]; temp_species_map[id_last+id_map_offset]=n00; n00++;}}
    /* now species_list[temp_species_map[species_id+id_map_offset]] = species_id, useful as a lookup below */
    for(k=0;k<N_CR_PARTICLE_SPECIES;k++)
    {
        //int species_list={-2, -1, +1, 2, 3, 4, 5}; // {positrons, electrons, protons, B, C, Be7+9, Be10}
        int primary_spec = species_list[k]; /* primary species */
        int secondary_spec[N_CR_PARTICLE_SPECIES]; /* secondary species for this primary -- default to none (-200 key here) */
        for(j=0;j<N_CR_PARTICLE_SPECIES;j++) {secondary_spec[j]=-200;}
        //if(primary_spec == -2) {secondary_spec[0]=-200;} // positrons -> gamma rays [un-tracked]
        //if(primary_spec == -1) {secondary_spec[0]=-200;} // electrons -> ? [un-tracked]
        if(primary_spec == 1) {secondary_spec[0]=-1; secondary_spec[1]=-2; if(N_CR_PARTICLE_SPECIES>2) {secondary_spec[2]=7;}} // protons -> secondary e- and e+ and anti-p
        if(primary_spec == 2) {secondary_spec[0]=4; secondary_spec[1]=5;} // B -> secondary p and e, Be [un-tracked for now, b/c small contributions]
        if(primary_spec == 3 || primary_spec == 6) {secondary_spec[0]=2; secondary_spec[1]=4; if(N_CR_PARTICLE_SPECIES>2) {secondary_spec[2]=5;}} // C or CNO -> secondary B, Be-7+9, and Be-10 [also e, p, but untracked for now b/c small contributions]
        //if(primary_spec == 4) {secondary_spec[0]=-200;} // Be7+9 -> secondary p and e, [un-tracked for now, b/c small contributions]
        if(primary_spec == 5) {secondary_spec[0]=4;} // Be10 -> B10 (radioactive decay, not from fragmentation: separate vector?)
        for(j=0;j<N_CR_PARTICLE_SPECIES;j++) {if(secondary_spec[j] > -100) {All.CR_secondary_species_listref[k][j] = temp_species_map[secondary_spec[j]+id_map_offset];} else {All.CR_secondary_species_listref[k][j]=-200;}}
    }
    /* also need to figure out the 'destination bin' for each type of secondary -- we will assume nucleon-nucleon conserves energy per nucleon, while cascades to positrons and secondary electrons are treated slightly differently */
    double E_GeV[N_CR_PARTICLE_BINS], A_wt[N_CR_PARTICLE_BINS]; for(k=0;k<N_CR_PARTICLE_BINS;k++) {E_GeV[k]=return_CRbin_kinetic_energy_in_GeV_binvalsNRR(k); A_wt[k]=return_CRbin_CRmass_in_mp(-1,k);}
    for(k=0;k<N_CR_PARTICLE_BINS;k++)
    {
        int primary_id = All.CR_species_ID_in_bin[k];
        int primary_listref = temp_species_map[primary_id+id_map_offset];
        for(j=0;j<N_CR_PARTICLE_SPECIES;j++)
        {
            int secondary_listref = All.CR_secondary_species_listref[primary_listref][j];
            if(secondary_listref <= -1) {All.CR_secondary_target_bin[k][j]=-2;}
            else {
                int secondary_id = species_list[secondary_listref];
                int m, target_bin=-1; double diff_min=MAX_REAL_NUMBER, E_target_0=E_GeV[k];
                for(m=0;m<N_CR_PARTICLE_BINS;m++)
                {
                    if(All.CR_species_ID_in_bin[m] != secondary_id) {continue;}
                    double E_target = E_GeV[k] * DMAX(1.,A_wt[m]) / DMAX(1.,A_wt[k]); // fixed energy per nucleon/particle (treating e-/e+ as 1)
                    if(secondary_id < 0) {E_target *= 0.14;} // secondary e+/e- from protons (pion decay) get ~1/8 original p energy, likewise for anti-protons
                    if(secondary_id == 7) {E_target *= 0.08;} // anti-protons similar but get slightly-less energy on average [testing effects right now of this level of hair-splitting!]
                    double diff = log(E_GeV[m]/E_target); diff*=diff; // square of log-diff between energies
                    if(diff < diff_min) {diff_min=diff; target_bin=m; E_target_0=E_target;} // set to this as the 'closest' option
                }
                All.CR_secondary_target_bin[k][j]=-1; // default to no secondary bin (secondary is 'lost')
                if(target_bin >= 0) // check if the bin is valid
                {
                    double E_target=E_target_0, E_bin=E_GeV[target_bin], E_bin_m=E_bin, E_bin_p=E_bin; // if decay to lower energy than we track bins, the products are gone from the spectrum we follow
                    if(target_bin>0) {if(All.CR_species_ID_in_bin[target_bin-1] == secondary_id) {E_bin_m=E_GeV[target_bin-1];}} // define the bin ranges that we will consider for whether the target energy fits
                    if(target_bin<N_CR_PARTICLE_BINS-1) {if(All.CR_species_ID_in_bin[target_bin+1] == secondary_id) {E_bin_p=E_GeV[target_bin+1];}}
                    E_bin_m=sqrt(E_bin_m*E_bin); E_bin_p=sqrt(E_bin_p*E_bin); if(E_bin_m==E_bin) {E_bin_m=E_bin*(E_bin/E_bin_p)*(E_bin/E_bin_p);} else if(E_bin_p==E_bin) {E_bin_p=E_bin*(E_bin/E_bin_m)*(E_bin/E_bin_m);}
                    if(E_target >= 0.9*E_bin_m && E_target <= 1.1*E_bin_p) {All.CR_secondary_target_bin[k][j] = target_bin;} // assign a destination bin
                }
            }
        }
    }
    /* now pre-calculate the fragmentation factors and radioactive factors, all static up to their nH dependence */
    for(k=0;k<N_CR_PARTICLE_BINS;k++)
    {
        All.CR_frag_coeff[k]=0; All.CR_rad_decay_coeff[k]=0; double beta_fac=return_CRbin_beta_factor(-1,k,CellP), cx_mb_to_coeff=3.0e-17*beta_fac; // cx_mb_to_coeff = (millibarn x c_light) * beta in cgs, to convert units to get \dot[f] = sigma*v*n*f, so prefactor is this times n in cgs
        if(All.CR_species_ID_in_bin[k] == -2)
        {
            double gamma_fac=return_CRbin_gamma_factor(-1,k,CellP), gamma_positron=gamma_fac, gamma_minus_1=gamma_positron-1., fac=0; // Dirac expression below considers e- at rest, which is what we're interested in here since it's e+ CRs annihilating (gamma is the gamma of the positron)
            if(gamma_minus_1 > 1.e-2) {fac=((gamma_positron*gamma_positron+4.*gamma_positron+1.)*log(gamma_positron+sqrt(gamma_positron*gamma_positron-1.))/(gamma_positron*gamma_positron-1.) - (gamma_positron+3.)/sqrt(gamma_positron*gamma_positron-1.))/(gamma_positron+1.);} else {fac=1./sqrt(2.*DMAX(gamma_minus_1,1.e-8));} // Dirac expression
            All.CR_frag_coeff[k] = 7.479e-15 * beta_fac * fac; // e+ annihilation with ISM (rest) e- to gamma rays
        }
        if(All.CR_species_ID_in_bin[k] == 1) {if(E_GeV[k] > 0.28) {All.CR_frag_coeff[k] = 6.37e-16;}} // coefficient for hadronic/catastrophic interactions/pionic losses: dEtot/dt = -(coeff) *nnucleoncgs* Etot, or dPtot/dt = -(coeff)*nnucleoncgs* Ptot (since all p effected are in rel limit, and works by deleting N not by lowering individual E. Mannheim & Schlickeiser 1994
        if(All.CR_species_ID_in_bin[k] > 1) /* total fragmentation cross-section/rate, from Mannheim & Schlickeiser 1994: */
        {
            double sigma_frag_tot = 45. * pow(A_wt[k],0.7) * (1.+0.016*sin(1.3-2.63*log(A_wt[k])));
            if(E_GeV[k] < 2.0) {sigma_frag_tot *= (1.-0.62*exp(-E_GeV[k]/0.2)*sin(1.57553/pow(E_GeV[k],0.28)));}
            All.CR_frag_coeff[k] = cx_mb_to_coeff * sigma_frag_tot; // rate depends on 'v', need to include beta here
            if(All.CR_species_ID_in_bin[k] == 7) {double RGV=All.CR_global_rigidity_at_bin_center[k], lnR=log(RGV); All.CR_frag_coeff[k] = cx_mb_to_coeff * 1.5 * (-107.9 + 29.43*lnR - 1.655*lnR*lnR + 189.9/pow(RGV,1./3.));} // larger CX b/c this is anti-proton annihilation; factor ~1.5 accounts for sum of species heavier than H; from summation of cross-sections in Evoli et al. 2017 [arXiv:1711.09616]
        }
        for(j=0;j<N_CR_PARTICLE_SPECIES;j++) {All.CR_frag_secondary_coeff[k][j]=0;} // initialize this to null
        if(All.CR_frag_coeff[k] > 0) {for(j=0;j<N_CR_PARTICLE_SPECIES;j++) {if(All.CR_secondary_target_bin[k][j] >= 0) // desired secondary products exist
            {
                double x=DMAX(-2.,DMIN(2.,log10(E_GeV[k]))); // used in some of the fitting functions below
                int primary_id = All.CR_species_ID_in_bin[k], secondary_id = All.CR_species_ID_in_bin[All.CR_secondary_target_bin[k][j]];
                //if((primary_id == 5) && (secondary_id == 4)) {} // Be10->B10 (radioactive - frag probability is null) //
                if(primary_id==1) { // p; assume some simple branching ratios for pion production in the relevant regime above
                    if(secondary_id==-1) {All.CR_frag_secondary_coeff[k][j] = (1./3.) * All.CR_frag_coeff[k];} // p->e-
                    if(secondary_id==-2) {All.CR_frag_secondary_coeff[k][j] = (1./3.) * All.CR_frag_coeff[k];} // p->e+
                    if(secondary_id== 7) {if(E_GeV[k]>=2.) {double sqrt_s=1.87654*sqrt(1.+E_GeV[k]/1.87654); All.CR_frag_secondary_coeff[k][j]=cx_mb_to_coeff * 1.4*pow(sqrt_s,0.6)*exp(-pow(17./sqrt_s,1.4));}} // p->pbar [anti-proton production; multiplied by 2x here to include anti-neutrons that decay rapidly to anti-p]. fit to integrated-over-pT results from Reinert & Winkler 2017, arXiv:1712.00002
                }
                if(primary_id==2) { // B; fitting function to the results compiled and re-fit in Moskalenko & Mashnik 2003 (used for GALPROP), doing a solar-abundance-ratio weighted average over CNO, and summing over the relevant isotopes
                    if(secondary_id==4) {All.CR_frag_secondary_coeff[k][j] = cx_mb_to_coeff * 12.0 * pow(E_GeV[k],-0.022);} // B->Be9 (declines weakly from ~14 to ~10 over MeV-TeV, approx here)
                    if(secondary_id==5) {All.CR_frag_secondary_coeff[k][j] = cx_mb_to_coeff * 12.5 * pow(E_GeV[k], 0.018);} // B->Be10 (increases weakly from 11 to 14 over MeV-TeV, approx here)
                }
                if(primary_id==3) { // C; fitting function to the results compiled and re-fit in Moskalenko & Mashnik 2003 (used for GALPROP), doing a solar-abundance-ratio weighted average over CNO, and summing over the relevant isotopes
                    if(secondary_id==2) { // C->B
                        All.CR_frag_secondary_coeff[k][j] = cx_mb_to_coeff * pow(10.,1.88490356 -0.05648715*x -0.13108485*x*x +0.11340508*x*x*x +0.08119785*x*x*x*x -0.06574148*x*x*x*x*x -0.01159932*x*x*x*x*x*x +0.00962035*x*x*x*x*x*x*x +0.23395042856711876*exp(-10.8066678706701*(x+1.24740008)*(x+1.24740008)));
                    }
                    if(secondary_id==4) { // C->Be7+9
                        All.CR_frag_secondary_coeff[k][j] = cx_mb_to_coeff * pow(10.,1.18321683 +0.11629153*x +0.01653084*x*x -0.11321897*x*x*x -0.03375688*x*x*x*x +0.05771537*x*x*x*x*x +0.00684962*x*x*x*x*x*x -0.00876353*x*x*x*x*x*x*x +0.40590023164209293*exp(-17.1253106513537*(x+1.28525319)*(x+1.28525319)));
                    }
                    if(secondary_id==5) { // C->Be10
                        All.CR_frag_secondary_coeff[k][j] = cx_mb_to_coeff * (0.10757855 + pow(10., 0.53413363 +0.38478345*x -0.51584177*x*x -0.22611016*x*x*x +0.51009595*x*x*x*x +0.04492848*x*x*x*x*x -0.23828966*x*x*x*x*x*x +0.06889871*x*x*x*x*x*x*x));
                    }
                }
                if(primary_id==6) { // CNO effective bin; fitting function to the results compiled and re-fit in Moskalenko & Mashnik 2003 (used for GALPROP), doing a solar-abundance-ratio weighted average over CNO, and summing over the relevant isotopes
                    if(secondary_id==2) { // CNO->B
                        All.CR_frag_secondary_coeff[k][j] = cx_mb_to_coeff * pow(10., 1.71801936 - 0.03475011*x -0.09856187*x*x +0.12369455*x*x*x +0.02958446*x*x*x*x -0.05273341*x*x*x*x*x -0.00223893*x*x*x*x*x*x +0.00639451*x*x*x*x*x*x*x + 0.464605776*exp(-17.769530*(x+1.23499649)*(x+1.23499649)) );}
                    if(secondary_id==4) { // CNO->Be7+9 // (could also use CNO->Be9 (not really a point here explicitly tracking Be7), but including all here since closer to what is actually observed)
                        All.CR_frag_secondary_coeff[k][j] = cx_mb_to_coeff * pow(10., 1.16648147  +0.09557578*x -0.17970136*x*x +0.06823829*x*x*x +0.04448299*x*x*x*x -0.02883429*x*x*x*x*x -0.00274047*x*x*x*x*x*x +0.00286316*x*x*x*x*x*x*x + 0.476812578*exp(-14.203615*(x+1.21352966)*(x+1.21352966)) );}
                    if(secondary_id==5) { // CNO->Be10
                        All.CR_frag_secondary_coeff[k][j] = cx_mb_to_coeff * (0.073388 + pow(10., 0.454778746 + 0.349074384*x -0.684152925*x*x -0.153016497*x*x*x +0.657169204*x*x*x*x +8.06147155e-04*x*x*x*x*x -0.296932460*x*x*x*x*x*x +0.0918014184*x*x*x*x*x*x*x ));}
                }
            }}}
        
        double r_decay = 0; // default to assume no radioactive decay
        if(All.CR_species_ID_in_bin[k] == 5) {r_decay = 1.455e-14;} // Be10 -> B10
        if(r_decay > 0) {All.CR_rad_decay_coeff[k] = r_decay / return_CRbin_gamma_factor(-1,k,CellP);} // need to account for the fact that relativistic time dilation extends the lifetimes of highly relativistic sources
    }
#endif
}
#endif


/* CR_energy_spectrum_injection_fraction: body moved to
 * eos/cosmic_ray_fluid/cosmic_ray_functions.h as KOKKOS_INLINE_FUNCTION
 * so the GPU mechanical_fb kernel can call it on device. */


/* diffusion_coefficient_constant, diffusion_coefficient_self_confinement,
 * diffusion_coefficient_extrinsic_turbulence, CalculateAndAssign_CosmicRay_DiffusionAndStreamingCoefficients,
 * and Get_CosmicRayGradientLength: definitions now in cosmic_ray_functions.h (single source of truth
 * for host + device, emitted non-inline here via the header include above). */

double Get_AlfvenMachNumber_Local(int i, double vA_idealMHD_codeunits, int use_shear_corrected_vturb_flag, struct gas_cell_data *cell)
{
    return Get_AlfvenMachNumber_Local_pp(i, vA_idealMHD_codeunits, use_shear_corrected_vturb_flag, P, cell);
}



/* return_CRbin_CRmass_in_mp, return_CRbin_beta_factor, return_CRbin_gamma_factor,
   return_CRbin_kinetic_energy_in_GeV: definitions now in cosmic_ray_functions.h */

/* gamma_eos_of_crs_in_bin: definition now in cosmic_ray_functions.h */


/* return pre-factor for CR streaming losses, such that loss rate dE/dt = -E * streamfac */
/* CR_get_streaming_loss_rate_coefficient: definition now in cosmic_ray_functions.h */



/* CosmicRay_Update_DriftKick: both config-selected definitions now in
   cosmic_ray_functions.h */





#if defined(CRFLUID_EVOLVE_SPECTRUM)

/* CR_cooling_and_losses_multibin: definition now in cosmic_ray_functions.h */
/* initialize CR quantities needed specifically for our multi-bin spectral methods */
void CR_initialize_multibin_quantities(void)
{
    if(ThisTask==0) {printf("Initializing global cosmic ray spectral variables:\n"); fflush(stdout);}
    int k; CR_spectrum_define_bins(); // call this to define the actual list of bins, needs to be done before basically anything else!
    for(k=0;k<N_CR_PARTICLE_BINS;k++) {All.CR_gamma_eos_in_bin[k] = gamma_eos_of_crs_in_bin_at_bin_center(k);} // the adiabatic index of each bin depends only on the bin: set it before anything reads it
    double R0[N_CR_PARTICLE_BINS], Z[N_CR_PARTICLE_BINS];
    for(k=0;k<N_CR_PARTICLE_BINS;k++) {R0[k]=All.CR_global_rigidity_at_bin_center[k]; Z[k]=return_CRbin_CR_charge_in_e(-1,k);}
    double R0_bins[N_CR_PARTICLE_BINS], R0_bin_m[N_CR_PARTICLE_BINS], R0_bin_p[N_CR_PARTICLE_BINS];
    int cr_species_key; for(cr_species_key=0;cr_species_key<N_CR_PARTICLE_SPECIES;cr_species_key++) // loop over whether we consider nuclei or electrons, first //
    {
       int n_active=0, bins_sorted[N_CR_PARTICLE_BINS];
       for(k=0;k<N_CR_PARTICLE_BINS;k++) {if(All.CR_species_ID_in_bin[k]==All.CR_species_ID_active_list[cr_species_key]) {bins_sorted[n_active]=k; R0_bins[n_active]=R0[k]; n_active++;}} // bin is valid: charge matches that desired
       if(n_active<=0) {continue;} // nothing to do here
       if(n_active<N_CR_PARTICLE_BINS) {for(k=n_active;k<N_CR_PARTICLE_BINS;k++) {R0_bins[k]=MAX_REAL_NUMBER;}} // set a dummy value here for sorting purposes below
       //qsort(bins_sorted, n_active, sizeof(int), compare_CR_rigidity_for_sort); // sort on energies from smallest-to-largest [this is hard-coded by requiring the list go in monotonic increasing order for e and p, regardless of how the e and p are themselves ordered //
       for(k=0;k<n_active;k++)
       {
           int j = bins_sorted[k], j_m=j, j_p=j; // target bin and bin below/above
           if(k > 0) {j_m = bins_sorted[k-1];} // define previous bin 'down'
           if(k < n_active-1) {j_p = bins_sorted[k+1];} // define next bin 'up'
           R0_bin_m[j] = sqrt(R0[j]*R0[j_m]); R0_bin_p[j] = sqrt(R0[j]*R0[j_p]); // take the bin edges at the geometric means (halfway between midpoints in log-space)
           if(j_m==j) {R0_bin_m[j] = R0[j] * pow(R0[j]/R0_bin_p[j], 2);} // lowest bin gets 'padded' in the small-R direction [extends 2x as far in log-space]
           if(j_p==j) {R0_bin_p[j] = R0[j] * pow(R0[j]/R0_bin_m[j], 2);} // highest bin gets 'padded' in the large-R direction [extends 2x as far in log-space]
       }
    }
    for(k=0;k<N_CR_PARTICLE_BINS;k++) {All.CR_global_min_rigidity_in_bin[k] = R0_bin_m[k]; All.CR_global_max_rigidity_in_bin[k] = R0_bin_p[k];} // set the variables we just defined
    for(k=0;k<N_CR_PARTICLE_BINS;k++) {All.CR_diffusion_coeff_bin_factor[k] = return_CRbin_beta_factor_at_rigidity(-1,k,All.CR_global_rigidity_at_bin_center[k]) * pow( All.CR_global_min_rigidity_in_bin[k]*All.CR_global_max_rigidity_in_bin[k] , 0.5 * 0.6 );} // quasi-empirical scaling of the diffusivity with rigidity, evaluated at the bin center (the geometric mean of the bin edges, hence the 0.5): used by diffusion_coefficient_constant
    for(k=0;k<N_CR_PARTICLE_BINS;k++) {
        All.CR_ion_rate_weight[k] = return_CRbin_ion_rate_weight_at_bin_center(k);
        const double xm_k = All.CR_global_min_rigidity_in_bin[k] / All.CR_global_rigidity_at_bin_center[k];
        const double xp_k = All.CR_global_max_rigidity_in_bin[k] / All.CR_global_rigidity_at_bin_center[k];
        const double xm_ek = CR_check_if_bin_is_nonrelativistic(k) ? (xm_k * xm_k) : xm_k;
        const double xp_ek = CR_check_if_bin_is_nonrelativistic(k) ? (xp_k * xp_k) : xp_k;
        All.CR_xm_e[k] = xm_ek;
        All.CR_xp_e[k] = xp_ek;
        All.CR_inv_log_width_e[k] = 1.0 / log(xp_ek / xm_ek);
        All.CR_ln_xm[k] = log(xm_k);
        All.CR_ln_xp[k] = log(xp_k);
    }

    /* ok, now we need to build the lookup tables */
    double gamma_limit = 120.;
    int n_gamma_sample = 10000, n_table = N_CR_SPECTRUM_LUT-1;
    for(k=0;k<N_CR_PARTICLE_BINS;k++)
    {
        double xm = All.CR_global_min_rigidity_in_bin[k] / All.CR_global_rigidity_at_bin_center[k]; // dimensionless bin minimum
        double xp = All.CR_global_max_rigidity_in_bin[k] / All.CR_global_rigidity_at_bin_center[k]; // dimensionless bin maximum
        double p_power_in_e = 1., xm_e = xm, xp_e = xp; // define variables used below
        if(CR_check_if_bin_is_nonrelativistic(k)) {p_power_in_e = 2.; xm_e = xm*xm; xp_e = xp*xp;} // extra power of p in momentum equation accounted for here, all that's needed
        double gamma_min = -gamma_limit, gamma_max = gamma_limit, d_gamma = (gamma_max-gamma_min) / ((double)n_gamma_sample); int j;

        double gamma = gamma_min, gamma_prev = gamma_min, R_index_prev=0; j=0; int alldone_key=0; // define variables for use in loop below
        while(gamma <= gamma_max)
        {
            double gamma_one = gamma + 1., xm_g = pow(xm, gamma_one), xp_g = pow(xp, gamma_one); // key variables needed
            double R = (gamma_one / (gamma_one + p_power_in_e)) * (xp_g*xp_e - xm_g*xm_e) / (xp_g - xm_g); // ratio of kinetic energy to number times bin-mean energy: this is the key function we need to invert
            double R_index = (log(R / xm_e) / log(xp_e / xm_e)) * n_table; // index one would obtain from this value of R
            if((int)R_index >= j)
            {
                double slope_gamma = gamma + (gamma-gamma_prev) * (((double)j) - R_index) / (R_index - R_index_prev); // linearly interpolate between this and previous step to 'exact' gamma giving desired R
                if(j==1 && slope_gamma < gamma_min) {All.CR_global_slope_lut[k][j-1] = slope_gamma + gamma_min;}
                All.CR_global_slope_lut[k][j] = slope_gamma; // set the look-up-table value for use later
                j++; // move to look for next target bin
            }
            if(j >= n_table) {alldone_key=1; break;} // dont need to continue loop, we've filled in all values desired here //
            R_index_prev = R_index; gamma_prev = gamma; // save for next loop
            gamma += d_gamma; // augment
            // check for bad values of gamma that we wish to avoid because they can cause divergences, and just slightly dodge around them //
            double tol = 0.1*d_gamma, badval; // tolerance around the bad values
            badval=-1; if(fabs(gamma - badval) < tol) {if(gamma<badval) {gamma=badval-tol;} else {gamma=badval+tol;}}
            badval=-2; if(fabs(gamma - badval) < tol) {if(gamma<badval) {gamma=badval-tol;} else {gamma=badval+tol;}}
            badval=-3; if(fabs(gamma - badval) < tol) {if(gamma<badval) {gamma=badval-tol;} else {gamma=badval+tol;}}
        }
        if(alldone_key==0 && j<n_table) {int j0=j-1; for(j=j0+1;j<N_CR_SPECTRUM_LUT;j++) {All.CR_global_slope_lut[k][j]=All.CR_global_slope_lut[k][j0]+(j-j0)*DMIN(gamma_limit,fabs(gamma_limit-All.CR_global_slope_lut[k][j0]));}}
            else {All.CR_global_slope_lut[k][N_CR_SPECTRUM_LUT-1]=gamma_limit;} // set upper end of table value to unity
    }
    
    if(ThisTask==0) {for(k=0;k<N_CR_PARTICLE_BINS;k++) { // print outputs for users
        printf("\n .. bin=%d, charge=%g e, mass=%g mp, rigidity Rmin=%g R0=%g Rmax=%g GV, energy=%g GeV, relativistic?=%d [1=Y/0=N] beta=%g gamma=%g \n",
           k,return_CRbin_CR_charge_in_e(-1,k),return_CRbin_CRmass_in_mp(-1,k),All.CR_global_min_rigidity_in_bin[k],All.CR_global_rigidity_at_bin_center[k],
           All.CR_global_max_rigidity_in_bin[k],return_CRbin_kinetic_energy_in_GeV_binvalsNRR(k),1-CR_check_if_bin_is_nonrelativistic(k),return_CRbin_beta_factor(-1,k,CellP),
           return_CRbin_gamma_factor(-1,k,CellP)); fflush(stdout);
        printf(" .. LUT for CR slopes in this bin: \n"); printf("  .. j  .. R_egy/num .. gamma \n");
        int j; for(j=0;j<N_CR_SPECTRUM_LUT;j++) {printf("  .. %4d  %5.4g %10.3g \n",j,((double)j)/((double)n_table),All.CR_global_slope_lut[k][j]); fflush(stdout);}
    }}
    
    return;
}



/* CR_return_slope_from_number_and_energy_in_bin: definition now in cosmic_ray_functions.h */


/* CR_return_new_bin_edge_from_rate: definition now in cosmic_ray_functions.h */

                                                                                                                              
/* CR_coulomb_energy_integrand: definition now in cosmic_ray_functions.h */


/* CR_reaccel_energy_integrand: definition now in cosmic_ray_functions.h */


/* CR_compton_energy_integrand: definition now in cosmic_ray_functions.h */


/* CR_check_if_bin_is_nonrelativistic: definition now in cosmic_ray_functions.h */


/* CR_return_effective_number_in_bin_in_codeunits,
   CR_return_spectral_slope_target: definitions now in cosmic_ray_functions.h */


/* return true number of CRs in bin, in actual units */
double CR_return_true_number_in_bin(int target, int k_bin, struct gas_cell_data *cell)
{
    return CR_return_effective_number_in_bin_in_codeunits(target,k_bin, cell) * UNIT_ENERGY_IN_CGS / (1.0e9*ELECTRONVOLT_IN_ERGS); // does the unit conversion from Ecode/GeV to dimensionless number
}


/* subroutine to return the effective CR number from the bin slope and energy */
double CR_get_number_in_bin_from_slope(int target, int k_bin, double energy, double slope)
{
    double etot = energy;
    double gamma_one = 1. + slope;
    double E_bin_center = return_CRbin_kinetic_energy_in_GeV_binvalsNRR(k_bin);
    double xm = All.CR_global_min_rigidity_in_bin[k_bin] / All.CR_global_rigidity_at_bin_center[k_bin];
    double xp = All.CR_global_max_rigidity_in_bin[k_bin] / All.CR_global_rigidity_at_bin_center[k_bin];
    double xm_gamma_one = pow(xm, gamma_one), xp_gamma_one = pow(xp, gamma_one);
    int NR_key = CR_check_if_bin_is_nonrelativistic(k_bin);
    double gamma_fac = 0; // factor to get total number in bin. we use the slope we obtain to convert between number and energy, given the bin-centered values
    if(NR_key) {gamma_fac = ((gamma_one + 2.) / (gamma_one)) * (xp_gamma_one - xm_gamma_one) / (xp_gamma_one*xp*xp - xm_gamma_one*xm*xm);} // non-relativistic map between E and N
        else {gamma_fac = ((gamma_one + 1.) / (gamma_one)) * (xp_gamma_one - xm_gamma_one) / (xp_gamma_one*xp - xm_gamma_one*xm);} // relativistic map between E and N
    return (etot / E_bin_center) * gamma_fac; // dimensional normalization. note the units are arbitrary for the E_bin_NtoE term, as long as we are consistent [we can evolve constant x N, instead of N, for convenience]
 }


/* return mean kinetic energy per CR for CRs in bin */
double CR_return_mean_energy_in_bin_in_GeV(int target, int k_bin, struct gas_cell_data *cell)
{
    double etot = cell[target].CosmicRayEnergyPred[k_bin]; // total energy in bin
    double ntot_GeV = CR_return_effective_number_in_bin_in_codeunits(target, k_bin, cell); // total number in units of GeV
    return etot / ntot_GeV; // this returns the mean weighted over the CR spectrum
}


/* CR_return_mean_rigidity_in_bin_in_GV: definition now in cosmic_ray_functions.h */


/* sort function if we need to sort CR bins by rigidity from lowest to highest for future compatibility */
int compare_CR_rigidity_for_sort(const void *a, const void *b)
{
    double x = All.CR_global_rigidity_at_bin_center[ *(int *) a];
    double y = All.CR_global_rigidity_at_bin_center[ *(int *) b];
    if (x < y) {return -1;} else if(x > y) {return 1;}
    return 0;
}


/* return_CRbin_kinetic_energy_in_GeV_binvalsNRR: definition now in cosmic_ray_functions.h */


#endif


/* return_CRbin_M1speed: definition now in cosmic_ray_functions.h */


/* evaluate_cr_transport_reductionfactor: definition now in cosmic_ray_functions.h */


/* return_cosmic_ray_anisotropic_closure_function_threechi: definition now in cosmic_ray_functions.h */


/* return_CRbin_CR_rigidity_in_GV, return_CRbin_CR_charge_in_e,
   return_CRbin_CR_species_ID: definitions now in cosmic_ray_functions.h */



/* Get_Gas_ion_Alfven_speed_i: definition now in cosmic_ray_functions.h */


/* return_CRbin_nuplusminus_asymmetry: definition now in cosmic_ray_functions.h */


#endif // closes block for entire file for COSMIC_RAY_FLUID


#ifdef COSMIC_RAY_SUBGRID_LEBRON // block for simplified sub-grid CR model
/* function to return injection rate of CRs -time-averaged in total energy, extremely boiled-down version */
/* cr_get_source_injection_rate: body now in cosmic_ray_functions.h (single source for host + device). */

/* function to return shielding/loss factor correction */
/* cr_get_source_shieldfac: body now in cosmic_ray_functions.h (single source for host + device). */
#endif // closes block for entire file for COSMIC_RAY_SUBGRID_LEBRON



/* Get_CosmicRayEnergyDensity_cgs, Get_CosmicRayIonizationRate_cgs,
   CR_gas_heating: definitions now in cosmic_ray_functions.h */


/* CR_calculate_adiabatic_gasCR_exchange_term: definition now in cosmic_ray_functions.h */
