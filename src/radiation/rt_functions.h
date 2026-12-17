/* rt_functions.h — Canonical KOKKOS_INLINE_FUNCTION implementations of RT
 * utility functions used by the cooling chain.  Single source of truth:
 * included by both cooling/cooling.cc (GPU kernel) and
 * radiation/rt_utilities.cc (host path).
 *
 * Contains: dust_planck_mean_opacity, blackbody_lum_frac,
 *   rt_kappa_adaptive_IR_band, dust_dEdt, rt_eqm_dust_temp,
 *   rt_irband_egydensity_in_band, rt_ionizing_band_photon_number_density.
 *
 * Include order: after allvars.h and proto.h (for struct types, All, and
 * forward declarations of gas_dust_heating_coeff, ThermalProperties, etc.).
 */
#pragma once

#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif

#include "../system/bracketed_rootfind_functions.h"
/* rt_kappa and other device-callable functions below reference
 * return_dust_to_metals_ratio_vs_solar (defined as KOKKOS_INLINE_FUNCTION in
 * eos/eos_functions.h). Without this include, TUs that pull rt_functions.h
 * but not eos_functions.h see only the core/proto.h __host__-only forward
 * declaration, and nvc++ emits warning #20011-D (silent physics error on the
 * device pass). Self-contained header avoids per-caller pre-include burden. */
#ifndef EOS_FUNCTIONS_HOST_OWNER_TU
#include "../eos/eos_functions.h"
#endif
/* Neutrino opacity / absorbed-fraction / Ye-feedback bodies, called below from
   rt_kappa, rt_absorb_frac_albedo and rt_update_driftkick. Defined inline there
   so the device pass has a definition rather than an unresolvable extern call. */
#include "../nuclear/nuclear_physics_functions.h"
#ifdef CBE_INTEGRATOR_RADIATION
#include "../sidm/cbe_integrator_functions.h"
#endif

/* Forward decl: rt_kappa is defined at ~L522, but called earlier in this
 * file from rt_eqm_dust_temp (under SINGLE_STAR_SINK_DYNAMICS + RADTRANSFER,
 * e.g. SSP_HYBRID Config). cooling.cc includes rt_functions.h BEFORE
 * proto.h (see cooling.cc:15-20 comment on nvcc execution-space attribute
 * precedence), so the proto.h:829 host-only forward decl isn't visible at
 * the call site either. Same gate as the definition. */
#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)
KOKKOS_INLINE_FUNCTION double rt_kappa(int i, int k_freq, struct particle_data *pp, struct gas_cell_data *cell);
#endif

/* ========================================================================
 * dust_planck_mean_opacity — Semenov 2003 table interpolation
 * (moved from radiation/rt_dust_opacity.cc)
 * ======================================================================== */

/* Returns the Planck-mean dust opacity tabulated for the Semenov 2003 5-layered
 porous shell dust model.

 Parameters
 ----------
 Trad: Radiation temperature in K
 Tdust: Dust temperature in K

 Returns
 -------
 kappa_dust: Planck-mean dust opacity in cm^2/g assuming Solar metallicity
 */
KOKKOS_INLINE_FUNCTION
MyFloat dust_planck_mean_opacity(MyFloat Trad, MyFloat Tdust) {
    static constexpr int N_TRAD_loc = 15;
    static constexpr int N_TDUST_loc = 5;
    static constexpr MyFloat Tdust_zones[5] = {160, 275, 425, 680, 1500};
    static constexpr MyFloat logTrad_table[15] = {0.0,
                                     0.2857142857142857,
                                     0.5714285714285714,
                                     0.8571428571428571,
                                     1.1428571428571428,
                                     1.4285714285714284,
                                     1.7142857142857142,
                                     2.0,
                                     2.2857142857142856,
                                     2.571428571428571,
                                     2.8571428571428568,
                                     3.142857142857143,
                                     3.4285714285714284,
                                     3.714285714285714,
                                     4.0};
    static constexpr MyFloat log_kappadust_table[5][15] = {
        {-1.909515215033498, -1.5017616295543856, -1.2610211141587906,
         -1.0643751130254193, -0.7661794028048912, -0.2485164276172981,
         0.3936319485109052, 0.7185651396015793, 1.003536500936941,
         1.0703750048744685, 1.185414318657744, 1.4334392971521788,
         1.6154100043688104, 1.833331149478953, 2.2402919406422592},
        {-2.0584711507666156, -1.639523808954471, -1.3937562378746238,
         -1.217712452271845, -1.0035307263948003, -0.6537979484512214,
         -0.14444336531252724, 0.33781494089162734, 0.6204502553977504,
         0.7073792380378322, 0.817126602196553, 1.1620592165098858,
         1.4775329387335934, 1.7314724407802422, 2.122441393841703},
        {-2.092756656625387, -1.6688435106176933, -1.4197982288972344,
         -1.2491484838263678, -1.0526101054461765, -0.7239962293949143,
         -0.21897626943630635, 0.26791745490238816, 0.5498747399044497,
         0.6380011931553505, 0.7545581854919681, 1.1204828950445178,
         1.447717175478172, 1.6975481925473666, 2.066531977172171},
        {-2.466846959771108, -1.9983094494283768, -1.7094791411944892,
         -1.5454814504892613, -1.4403397374848839, -1.2856048236415571,
         -0.8297121104893529, -0.28151883033918534, 0.004258175582704628,
         0.12669094376131687, 0.31518820522515606, 0.8267768233252955,
         1.2296194436753016, 1.4691152621947785, 1.6952767195239868},
        {-3.7448342907548136, -3.298656729562377, -2.8766563714426696,
         -2.4999445785716605, -2.1658033063307927, -1.8743193706624732,
         -1.5588128589881036, -1.0606192296411485, -0.33965876540303136,
         0.5368140402181846, 1.1915541410857275, 1.4384491935887818,
         1.4792273276721044, 1.5197919949174217, 1.6603749111299055},
    };

    MyFloat logTmax = logTrad_table[N_TRAD_loc - 1], logTmin = logTrad_table[0];
    MyFloat logT = log10(Trad);

    int Tdust_idx;
    for (Tdust_idx = 0; Tdust_idx < N_TDUST_loc; Tdust_idx++) {
        if (Tdust < Tdust_zones[Tdust_idx]) {
            break;
        }
    }
    if (Tdust_idx >= N_TDUST_loc) { // Tdust exceeds table max
#if defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) || defined(GALSF_ISMDUSTCHEM_MODEL) || defined(RT_INFRARED) || (defined(COOL_LOW_TEMPERATURES) && !defined(SINGLE_STAR_SINK_DYNAMICS))
        Tdust_idx = N_TDUST_loc-1; // Tdust is hot but we have explicit grain model and need IR opacity to calculate dust-to-gas ratios, so return max table value
#else
        return MIN_REAL_NUMBER; // Tdust is hot so dust is sublimated; return smol value
#endif
    }

    static constexpr double LN10 = 2.30258509299404568402;
    if (logT >= logTmax) {
        return exp(log_kappadust_table[Tdust_idx][N_TRAD_loc - 1] * LN10);
    }
    if (logT <= logTmin) {
        return exp(log_kappadust_table[Tdust_idx][0] * LN10);
    }

    MyFloat dlogT = logTrad_table[1] - logTrad_table[0];
    int Trad_idx = (int)(N_TRAD_loc - 1) * logT / (logTmax - logTmin);
    MyFloat wt1 = 1 - (logT - logTrad_table[Trad_idx]) / dlogT, wt2 = 1 - wt1;
    MyFloat log_kappa = wt1 * log_kappadust_table[Tdust_idx][Trad_idx] +
                        wt2 * log_kappadust_table[Tdust_idx][Trad_idx + 1];
    return exp(log_kappa * LN10);
}


/* ========================================================================
 * blackbody_lum_frac — fraction of blackbody SED in a photon energy band
 * (moved from radiation/rt_utilities.cc)
 * ======================================================================== */

/* returns the fraction of a blackbody SED in a given photon energy band - accurate to <1% over all wavelengths
   E_lower - lower end of the energy band in eV
   E_upper - upper end of the energy band in eV
   T_eff - effective blackbody temperature of the SED, in K
*/
KOKKOS_INLINE_FUNCTION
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


/* ========================================================================
 * rt_kappa_adaptive_IR_band — full Semenov + gas-phase opacity
 * (moved from radiation/rt_utilities.cc)
 * ======================================================================== */

/* Shared single-pass IR opacity decomposition (dust total/abs and gas total/abs,
 * already scaled by UNIT_SURFDEN_IN_CGS). Split into:
 *   1. rt_ir_gas_cell_state: cell-invariant gas state (Tgas, sqrt(Tgas), x_Hminus,
 *      rho_cgs, Zfac, etc.), invariant across multiple (T_dust, Trad) evaluations
 *      for the same cell inside rt_update_driftkick().
 *   2. rt_ir_trad_gas_cache: Trad-dependent transcendentals (pow, 3x exp, sqrt),
 *      reused verbatim whenever T_dust changes at fixed Trad.
 *   3. rt_kappa_adaptive_IR_from_cache(): evaluates dust + gas total/abs opacities
 *      with identical floating-point operation order to the uncached form. */
struct rt_ir_gas_cell_state {
    double Zfac;
    double zmetals;
    double x_elec;
    double f_neutral_approx;
    double Tgas;
    double sqrt_Tgas;
    double rho_cgs;
    double k_electron_T_denom;
    double k_mol_scale;
#ifdef COOLING
    double x_Hminus;
    double hminus_ff_poly;
#else
    double hminus_prefac;
#endif
};

struct rt_ir_trad_gas_cache {
    double Trad_eval;
    double inv_Trad;
    double Trad2;
    double exp_fe;
    double exp_kr;
    double k_Rayleigh;
    double k_Hminus;
    double k_electron;
    int    have_k_electron;
};

static KOKKOS_INLINE_FUNCTION
void rt_ir_gas_cell_state_init_vals(double Zfac, double zmetals, double x_elec,
                                    double Tgas_pred, double density_code, double k_mol_scale,
                                    double x_H0, double x_Hp,
                                    struct rt_ir_gas_cell_state *st)
{
    const double f_neutral_approx = DMAX(0., 1. - x_elec);
    const double Tgas = 1. + Tgas_pred;
    const double rho_cgs = density_code * All.cf_a3inv * UNIT_DENSITY_IN_CGS;
    st->Zfac = Zfac;
    st->zmetals = zmetals;
    st->x_elec = x_elec;
    st->f_neutral_approx = f_neutral_approx;
    st->Tgas = Tgas;
    st->sqrt_Tgas = sqrt(Tgas);
    st->rho_cgs = rho_cgs;
    st->k_electron_T_denom = 1. + 2.7e11 * rho_cgs / (Tgas * Tgas);
    st->k_mol_scale = k_mol_scale;
#ifdef COOLING
    const double tgas_13k = Tgas * (1.0 / 1.3e4), tgas_13k2 = tgas_13k * tgas_13k;
    st->x_Hminus = 4.e-10 * Tgas * x_elec * x_H0 / ((1. + x_Hp * 300. + x_elec * 1000. * tgas_13k2 / (1. + tgas_13k2) + 4.e-17) * (1. + Tgas * (1.0 / 3.e4)));
    const double phi_hm = DMIN(Tgas * (1.0 / 5040.), 2.), sqrt_phi_hm = sqrt(phi_hm);
    st->hminus_ff_poly = 0.6 - 2.5 * sqrt_phi_hm + 2.5 * phi_hm + 2.7 * phi_hm * sqrt_phi_hm;
#else
    (void)x_H0; (void)x_Hp;
    st->hminus_prefac = 1.1e-25 * sqrt((zmetals + 1.e-5) * rho_cgs) * pow(Tgas, 7.7);
#endif
}

static KOKKOS_INLINE_FUNCTION
void rt_ir_gas_cell_state_init(int i, struct particle_data *pp, struct gas_cell_data *cell,
                               struct rt_ir_gas_cell_state *st)
{
    double Zfac = 1.0, x_elec = 1.0, zmetals = 0.014;
#ifdef METALS
    if(i >= 0) {Zfac = pp[i].Metallicity[0] / All.SolarAbundances[0];}
    zmetals = pp[i].Metallicity[0];
#endif
#if defined(COOLING) && !defined(CHIMES)
    x_elec = cell[i].Ne;
#endif
    const double Tgas_pred = cell[i].gas_temperature_at_u(cell[i].InternalEnergyPred);
    double k_mol_scale = 0.1;
#if defined(COOL_MOLECFRAC_NONEQM)
    k_mol_scale = cell[i].MolecularMassFraction;
#endif
    double x_H0 = 0.0, x_Hp = 0.0;
#ifdef COOLING
#ifdef RT_CHEM_PHOTOION
    x_Hp = cell[i].HII; x_H0 = cell[i].HI;
#else
    double u_in = cell[i].InternalEnergy, rho_in = cell[i].Density * All.cf_a3inv, mu = 1, ne = 1, nHI = 0, nHII = 0;
    (void) ThermalProperties(u_in, rho_in, i, &mu, &ne, &nHI, &nHII, pp, cell);
    x_Hp = nHII; x_H0 = nHI;
#endif
#endif
    rt_ir_gas_cell_state_init_vals(Zfac, zmetals, x_elec, Tgas_pred, cell[i].Density, k_mol_scale, x_H0, x_Hp, st);
}

static KOKKOS_INLINE_FUNCTION
void rt_ir_trad_gas_eval(const struct rt_ir_gas_cell_state &st, double Trad, int want_tot,
                         struct rt_ir_trad_gas_cache *tc)
{
    if(tc->Trad_eval != Trad)
    {
        const double inv_Trad = 1.0 / Trad;
        const double Trad2 = Trad * Trad;
        double r_fe1 = 0.8e4 * inv_Trad; r_fe1 *= r_fe1; r_fe1 *= r_fe1;
        double r_fe2 = Trad * (1.0 / 0.7e6); r_fe2 *= r_fe2;
        const double x_hm = 8760. * inv_Trad;
        const double exp_hm = exp(-DMIN(x_hm, 40.));
        tc->Trad_eval = Trad;
        tc->inv_Trad = inv_Trad;
        tc->Trad2 = Trad2;
        tc->exp_fe = exp(-DMIN(r_fe1, 40.) - DMIN(r_fe2, 40.));
        tc->exp_kr = exp(-DMIN(1.5e5 * inv_Trad, 40.));
        tc->k_Rayleigh = st.f_neutral_approx * DMIN(5.e-19 * (Trad2 * Trad2), 0.2 * (1. + HYDROGEN_MASSFRAC));
#ifdef COOLING
        const double k_Hminus_bf = 4.2e7 * (x_hm * sqrt(x_hm)) * exp_hm;
        const double k_Hminus_ff = 1.9e6 * (x_hm * x_hm) * exp_hm * st.hminus_ff_poly;
        tc->k_Hminus = st.x_Hminus * (k_Hminus_bf + k_Hminus_ff);
#else
        tc->k_Hminus = st.hminus_prefac * exp_hm;
#endif
        tc->k_electron = 0.0;
        tc->have_k_electron = 0;
    }
    if(want_tot && !tc->have_k_electron)
    {
        tc->k_electron = (st.x_elec != 0.0)
            ? (0.4 * HYDROGEN_MASSFRAC * st.x_elec / (st.k_electron_T_denom * (1. + pow(Trad / 4.5e8, 0.86))))
            : 0.0;
        tc->have_k_electron = 1;
    }
}

static KOKKOS_INLINE_FUNCTION
void rt_kappa_adaptive_IR_from_cache(double T_dust, double Trad, double dust_to_metals_vs_standard,
                                     int want_dust, int want_gas,
                                     const struct rt_ir_gas_cell_state &st,
                                     struct rt_ir_trad_gas_cache *tc,
                                     double *kappa_dust_tot_out, double *kappa_dust_abs_out,
                                     double *kappa_gas_tot_out, double *kappa_gas_abs_out)
{
    Trad = DMAX(Trad, MIN_REAL_NUMBER);
    const double fac = UNIT_SURFDEN_IN_CGS;
    const double Trad2 = Trad * Trad;

    double kd_tot = 0, kd_abs = 0;
    if(want_dust)
    {
        double kd = dust_planck_mean_opacity(Trad, T_dust) * st.Zfac * dust_to_metals_vs_standard;
        kd_tot = kd * fac;
#ifdef RADTRANSFER
        kd_abs = kd * (1. - 0.5 / (1. + ((725.*725.) / (1. + Trad2)))) * fac;
#else
        kd_abs = kd_tot;
#endif
    }

    double kg_tot = 0, kg_abs = 0;
    if(want_gas)
    {
        rt_ir_trad_gas_eval(st, Trad, (kappa_gas_tot_out != NULL) ? 1 : 0, tc);
        const double f_free_metals_approx = st.zmetals * DMAX(0., 1. - 0.5 * dust_to_metals_vs_standard);
        double k_molecular = 0.1 * (f_free_metals_approx + 3.e-9) * st.f_neutral_approx;
#if defined(COOL_MOLECFRAC_NONEQM)
        k_molecular *= st.k_mol_scale;
#endif
        const double k_effective_Fe = 1.5e20 * f_free_metals_approx * st.rho_cgs * (tc->inv_Trad * tc->inv_Trad) * tc->exp_fe;
        const double k_Kramers = 4.0e25 * (1. + HYDROGEN_MASSFRAC)
                               * (f_free_metals_approx * tc->exp_kr + 0.001 * st.x_elec)
                               * st.rho_cgs / (tc->Trad2 * Trad * st.sqrt_Tgas)
                               + k_effective_Fe;
        const double k_rad_abs = k_molecular + k_Kramers + tc->k_Hminus + tc->k_Rayleigh;
        kg_abs = k_rad_abs * fac;
        kg_tot = (k_rad_abs + tc->k_electron) * fac;
    }

    if(kappa_dust_tot_out) {*kappa_dust_tot_out = kd_tot;}
    if(kappa_dust_abs_out) {*kappa_dust_abs_out = kd_abs;}
    if(kappa_gas_tot_out)  {*kappa_gas_tot_out  = kg_tot;}
    if(kappa_gas_abs_out)  {*kappa_gas_abs_out  = kg_abs;}
}

static KOKKOS_INLINE_FUNCTION
void rt_kappa_adaptive_IR_components(int i, double T_dust, double Trad, int want_dust, int want_gas,
                                     struct particle_data *pp, struct gas_cell_data *cell,
                                     double *kappa_dust_tot_out, double *kappa_dust_abs_out,
                                     double *kappa_gas_tot_out, double *kappa_gas_abs_out)
{
    Trad = DMAX(Trad, MIN_REAL_NUMBER); // guard against non-positive Trad reaching log10() below: negative values cause log10=NaN, which propagates into an unguarded table-index cast further down (dust_planck_mean_opacity) and segfaults
    const double dust_to_metals_vs_standard = return_dust_to_metals_ratio_vs_solar(i, T_dust, pp, cell);
    struct rt_ir_gas_cell_state st;
    if(want_gas) {
        rt_ir_gas_cell_state_init(i, pp, cell, &st);
    } else {
        st.Zfac = 1.0;
#ifdef METALS
        if(i >= 0) {st.Zfac = pp[i].Metallicity[0] / All.SolarAbundances[0];}
#endif
    }
    struct rt_ir_trad_gas_cache tc;
    tc.Trad_eval = -1.0;
    tc.have_k_electron = 0;
    tc.k_electron = 0.0;
    rt_kappa_adaptive_IR_from_cache(T_dust, Trad, dust_to_metals_vs_standard, want_dust, want_gas,
                                    st, &tc, kappa_dust_tot_out, kappa_dust_abs_out,
                                    kappa_gas_tot_out, kappa_gas_abs_out);
}

KOKKOS_INLINE_FUNCTION
double rt_kappa_adaptive_IR_band(int i, double T_dust, double Trad, int do_emission_absorption_scattering_opacity, int dust_or_gas_opacity_only_flag, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(do_emission_absorption_scattering_opacity == 1) {Trad = T_dust;} // if we want the emissivity then we assume radiation emitted at T_dust
    const bool abs_only = (do_emission_absorption_scattering_opacity == 1) || (do_emission_absorption_scattering_opacity == -1);
    double kd_tot = 0, kd_abs = 0, kg_tot = 0, kg_abs = 0;
    rt_kappa_adaptive_IR_components(i, T_dust, Trad,
                                    (dust_or_gas_opacity_only_flag >= 0) ? 1 : 0,
                                    (dust_or_gas_opacity_only_flag <= 0) ? 1 : 0,
                                    pp, cell,
                                    abs_only ? NULL : &kd_tot, &kd_abs,
                                    abs_only ? NULL : &kg_tot, &kg_abs);
    if(abs_only) {
        return kd_abs + kg_abs;
    }
    return kd_tot + kg_tot;
}


/* ========================================================================
 * dust_dEdt — volumetric de/dt for dust energy balance root-finding
 * (moved from radiation/rt_utilities.cc)
 * ======================================================================== */

/* Dust-only absorption opacity (scaled by UNIT_SURFDEN_IN_CGS) reusing an
 * already-evaluated dust_to_metals_vs_standard and Zfac. Mirrors the want_dust
 * branch of rt_kappa_adaptive_IR_components() bit-for-bit. */
static KOKKOS_INLINE_FUNCTION
double rt_kappa_dust_abs_with_fdust(double T_dust, double Trad, double Zfac, double fdust_ratio)
{
    Trad = DMAX(Trad, MIN_REAL_NUMBER);
    const double fac = UNIT_SURFDEN_IN_CGS;
    const double Trad2 = Trad * Trad;
    const double kd = dust_planck_mean_opacity(Trad, T_dust) * Zfac * fdust_ratio;
#ifdef RADTRANSFER
    return kd * (1. - 0.5 / (1. + ((725.*725.) / (1. + Trad2)))) * fac;
#else
    return kd * fac;
#endif
}

#ifdef COOLING
/* Value-taking SSOT prefactor of gas_dust_heating_coeff() shared by
 * gas_dust_heating_coeff_T_Z() and GPU kick-init kernels. */
static KOKKOS_INLINE_FUNCTION
double gas_dust_heating_coeff_T_Z_vals(double Z_sol, double T, double *sputter_out)
{
    double sputter = 1.0;
#if !defined(GALSF_ISMDUSTCHEM_MODEL)
    if(T > 3.e5) {double dx = (T - 3.e5) / 2.e5; sputter = exp(-DMIN(dx * dx, 40.));}
#endif
    if(sputter_out) {*sputter_out = sputter;}
    return 1.116e-32 * sqrt(T) * (1. - 0.8 * exp(-75. / T)) * Z_sol;
}

/* Temperature- and metallicity-dependent prefactor of gas_dust_heating_coeff()
 * (invariant across Tdust iterations inside rt_eqm_dust_temp / rt_ir_lambdadust).
 * Shared with cooling.cc::gas_dust_heating_coeff() for single source of truth. */
static KOKKOS_INLINE_FUNCTION
double gas_dust_heating_coeff_T_Z(int i, double T, struct particle_data *pp, double *sputter_out)
{
    double Z_sol = 1.0;
#ifdef METALS
    if(i >= 0) {Z_sol = pp[i].Metallicity[0] / All.SolarAbundances[0];}
#endif
    return gas_dust_heating_coeff_T_Z_vals(Z_sol, T, sputter_out);
}
#endif

struct dust_dEdt_context {
    double nHcgs;
    double fac_emission;
    double Zfac;
#ifdef COOLING
    double gdh_base_T_Z;
    double gdh_sputter;
#if !defined(RT_INFRARED)
    double column;
#endif
#endif
};

static KOKKOS_INLINE_FUNCTION
struct dust_dEdt_context dust_dEdt_make_context_vals(double density_code, double Zfac, double T, double column_val = 0.0)
{
    struct dust_dEdt_context ctx;
    ctx.nHcgs = HYDROGEN_MASSFRAC * UNIT_DENSITY_IN_CGS * density_code * All.cf_a3inv / PROTONMASS_CGS;
    ctx.fac_emission = 4.*5.67e-5/(UNIT_PRESSURE_IN_CGS*UNIT_VEL_IN_CGS)*density_code*All.cf_a3inv;
    ctx.Zfac = Zfac;
#ifdef COOLING
    ctx.gdh_base_T_Z = 0.0;
    ctx.gdh_sputter = 1.0;
    if(T > 0) {ctx.gdh_base_T_Z = gas_dust_heating_coeff_T_Z_vals(Zfac, T, &ctx.gdh_sputter);}
#if !defined(RT_INFRARED)
    ctx.column = column_val;
#else
    (void)column_val;
#endif
#else
    (void)T; (void)column_val;
#endif
    return ctx;
}

static KOKKOS_INLINE_FUNCTION
struct dust_dEdt_context dust_dEdt_make_context(int i, double T, struct particle_data *pp, struct gas_cell_data *cell)
{
    double Zfac = 1.0;
#ifdef METALS
    if(i >= 0) {Zfac = pp[i].Metallicity[0]/All.SolarAbundances[0];}
#endif
    double column_val = 0.0;
#if defined(COOLING) && !defined(RT_INFRARED)
    column_val = evaluate_NH_from_GradRho(cell[i].Gradients.Density, pp[i].KernelRadius, cell[i].Density, pp[i].NumNgb, 1, i, pp);
#else
    (void)pp;
#endif
    return dust_dEdt_make_context_vals(cell[i].Density, Zfac, T, column_val);
}

static KOKKOS_INLINE_FUNCTION
double dust_dEdt_with_context(int i, double T, double Tdust, double dust_absorption_rate, double fdustmet_init,
                              struct particle_data *pp, struct gas_cell_data *cell, const struct dust_dEdt_context &ctx)
{
    const double fdust_ratio = return_dust_to_metals_ratio_vs_solar(i, Tdust, pp, cell);
    double LambdaDust_fac = 0;
#ifdef COOLING
    if(T > 0) {
        double fdust = fdust_ratio;
#if !defined(GALSF_ISMDUSTCHEM_MODEL)
        if(T > 3.e5) {fdust *= ctx.gdh_sputter;}
#endif
        LambdaDust_fac = (ctx.gdh_base_T_Z * fdust) * ctx.nHcgs * ctx.nHcgs / (UNIT_PRESSURE_IN_CGS / UNIT_TIME_IN_CGS);
    }
#endif
    double kappa_emission = rt_kappa_dust_abs_with_fdust(Tdust, Tdust, ctx.Zfac, fdust_ratio);
    const double Tdust2 = Tdust * Tdust;
    double dust_emission = ctx.fac_emission * kappa_emission * (Tdust2 * Tdust2);
#if defined(COOLING) && !defined(RT_INFRARED) // if we aren't doing RT self-consistently, approximate outward radiative transport rate in optically-thick regime
    double tau = ctx.column * kappa_emission;
    dust_emission /= (1 + tau*tau); // e.g. Masunaha & Inutsuka 1999, Rafikov 2007
#endif
    double fac_abs = 1.; /* this will rescale the estimated absorption by the new dust-to-gas ratio */
    if(fdustmet_init > 0.) {fac_abs = fdust_ratio / fdustmet_init;}
    double result_dedt = LambdaDust_fac * (T-Tdust) + fac_abs*dust_absorption_rate - dust_emission;
    return result_dedt;
}

#ifdef COOLING
/* Shared bracketed + secant/bisection equilibrium dust temperature solver.
 * Single source of truth for both rt_eqm_dust_temp() (general path) and
 * rt_eqm_dust_temp_from_context_pure() (zero P/CellP reads, compact HBM kick). */
template <typename EvalFn>
static KOKKOS_INLINE_FUNCTION
double rt_eqm_dust_temp_solve_impl(int i_id, double T, double Tdust_guess, double dEdt_guess, EvalFn &&eval_dEdt)
{
    const double Tmax = MAX_DUST_TEMP;
    double T_old, T_lower = 0, T_upper = MAX_REAL_NUMBER, T_secant, Tdust = Tdust_guess;
    double dEdt = dEdt_guess, dEdt_upper = 0, dEdt_lower = 0, fac, scalefac;
    int n_iter = 0;

    if(dEdt == 0) {return Tdust_guess;}
    if(dEdt < 0 && Tdust > Tmax) {
        Tdust = Tmax;
        dEdt = eval_dEdt(Tdust);
        if(dEdt >= 0) {return Tmax;}
    }
    const int bracket_cooling = (dEdt < 0) ? 1 : 0;
    if(bracket_cooling)
    {
        scalefac = 0.9;
        const double Tdust_floor = 2.73 / All.cf_atime; // CMB temperature floor
        T_upper = Tdust; dEdt_upper = dEdt;
        while(dEdt < 0 && Tdust > Tdust_floor && n_iter < MAXITER) {
            T_upper = Tdust; dEdt_upper = dEdt; /* carry previous point along as near end of bracket */
            Tdust *= scalefac; Tdust = DMAX(Tdust, Tdust_floor);
            dEdt = eval_dEdt(Tdust);
            if(dEdt == 0) {return Tdust;}
            scalefac *= 0.9;
            n_iter++;
        }
        if(dEdt < 0) {
            if(n_iter >= MAXITER) {PRINT_WARNING("Dust temperature bracketing (cooling side) failed to converge: ID=%lld iter=%d T=%g Tdust=%g Tfloor=%g dEdt=%g.\n", (long long)i_id, n_iter, T, Tdust, Tdust_floor, dEdt);}
            return DMAX(Tdust, Tdust_floor);
        }
        T_lower = Tdust; dEdt_lower = dEdt;
    } else {
        T_lower = Tdust; dEdt_lower = dEdt_guess;
        scalefac = 1.1;
        while(dEdt > 0 && Tdust < Tmax && n_iter < MAXITER) {
            T_lower = Tdust; dEdt_lower = dEdt; /* carry previous point along as near end of bracket */
            Tdust *= scalefac; Tdust = DMIN(Tdust, Tmax);
            dEdt = eval_dEdt(Tdust);
            if(dEdt == 0) {return Tdust;}
            scalefac *= 1.1;
            n_iter++;
        }
        if(n_iter >= MAXITER && dEdt > 0) {PRINT_WARNING("Dust temperature bracketing (heating side) failed to converge: ID=%lld iter=%d T=%g Tdust=%g dEdt=%g.\n", (long long)i_id, n_iter, T, Tdust, dEdt); return DMIN(Tdust, Tmax);}
        T_upper = Tdust; dEdt_upper = dEdt;
    }
    if(T_upper == Tmax && dEdt_upper > 0) {return Tmax;}
    if(T_lower >= Tmax) {return Tmax;}

    /* secant-method Tdust iteration (a Brent-style bracketed rootfind here was
       tested but became unreliable in hyper-zoom-in runs with dust near max
       temperature; the secant method below is more robust for this case).
       Seed from the tightened bracket endpoints [T_lower, T_upper] (bit-identical
       to (Tdust, Tdust_guess) for 1-step brackets, strictly tighter for multi-step). */
    double dEdt_old;
    if(bracket_cooling) {
        T_old = T_lower; dEdt_old = dEdt_lower;
        Tdust = T_upper; dEdt     = dEdt_upper;
    } else {
        T_old = T_upper; dEdt_old = dEdt_upper;
        Tdust = T_lower; dEdt     = dEdt_lower;
    }
    double dT_dustgas = T - Tdust;
    do
    {
        dT_dustgas = T - Tdust;
        T_secant = Tdust - dEdt * (Tdust - T_old) / (dEdt - dEdt_old);
        T_secant = DMAX(DMIN(T_secant, T_upper), T_lower);
        dEdt_old = dEdt;
        dEdt = eval_dEdt(T_secant);
        fac = fabs(T_secant - Tdust) / (MIN_REAL_NUMBER + fabs(Tdust - T_old));
        if(fac < 0.5) {
            T_old = Tdust;
            Tdust = T_secant;
        } else {
            T_old = Tdust;
            Tdust = sqrt(T_lower * T_upper);
            dEdt = eval_dEdt(Tdust);
            fac = 0.5;
        }
        if(dEdt > 0) {T_lower = Tdust;} else {T_upper = Tdust;}
        n_iter++;
        if(n_iter > MAXITER - 10) {
            PRINT_WARNING("Warning: Dust temperature iteration converging slowly: ID=%lld iter=%d T=%g Tdust=%g Tdust_guess=%g T_upper=%g T_lower=%g dEdt=%g fac=%g.\n", (long long)i_id, n_iter, T, Tdust, Tdust_guess, T_upper, T_lower, dEdt, fac);
            if(n_iter > MAXITER) {break;}
        }
    } while(fabs(dT_dustgas - (T - Tdust)) > 1.e-3 * fabs(T - Tdust));
    (void)dEdt_lower;
    return Tdust;
}
#endif /* COOLING */

#if defined(RT_INFRARED) && !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) && !defined(GALSF_ISMDUSTCHEM_MODEL)
/* Pure dust-to-metals ratio vs solar for RT_INFRARED (zero P/CellP reads; identical to
 * return_dust_to_metals_ratio_vs_solar() lines 313-317). */
static KOKKOS_INLINE_FUNCTION
double rt_ir_fdust_vs_solar_pure(double T_dust)
{
    const double Tdust_Tsub = T_dust / 1500.;
    const double fdust = sigmoid_sqrt(9. * (1. - Tdust_Tsub)) * exp(-DMIN(40., Tdust_Tsub * Tdust_Tsub / 9.));
    return DMAX(fdust, 1.e-25);
}

static KOKKOS_INLINE_FUNCTION
double dust_dEdt_from_context_pure(double T, double Tdust, double dust_absorption_rate,
                                   double fdustmet_init, const struct dust_dEdt_context &ctx)
{
    const double fdust_ratio = rt_ir_fdust_vs_solar_pure(Tdust);
    double LambdaDust_fac = 0;
#ifdef COOLING
    if(T > 0) {
        double fdust = fdust_ratio;
        if(T > 3.e5) {fdust *= ctx.gdh_sputter;}
        LambdaDust_fac = (ctx.gdh_base_T_Z * fdust) * ctx.nHcgs * ctx.nHcgs / (UNIT_PRESSURE_IN_CGS / UNIT_TIME_IN_CGS);
    }
#endif
    const double kappa_emission = rt_kappa_dust_abs_with_fdust(Tdust, Tdust, ctx.Zfac, fdust_ratio);
    const double Tdust2 = Tdust * Tdust;
    const double dust_emission = ctx.fac_emission * kappa_emission * (Tdust2 * Tdust2);
    double fac_abs = 1.;
    if(fdustmet_init > 0.) {fac_abs = fdust_ratio / fdustmet_init;}
    return LambdaDust_fac * (T - Tdust) + fac_abs * dust_absorption_rate - dust_emission;
}

#ifdef COOLING
/* Pure equilibrium dust-temperature solver consuming a precomputed dust_dEdt_context
 * (zero P/CellP reads). Delegates root-finding to rt_eqm_dust_temp_solve_impl(). */
static KOKKOS_INLINE_FUNCTION
double rt_eqm_dust_temp_from_context_pure(int i_id, double T, double dust_absorption_rate,
                                          double Tdust_prev, const struct dust_dEdt_context &dedt_ctx)
{
    const double Tdust_guess = DMIN(DMAX(Tdust_prev, 1.), MAX_DUST_TEMP);
    if(T == 0) {return Tdust_guess;}
    const double fdustmet_init = rt_ir_fdust_vs_solar_pure(Tdust_guess);
    const double dEdt_guess = dust_dEdt_from_context_pure(T, Tdust_guess, dust_absorption_rate, fdustmet_init, dedt_ctx);
    return rt_eqm_dust_temp_solve_impl(i_id, T, Tdust_guess, dEdt_guess, [&](double td) {
        return dust_dEdt_from_context_pure(T, td, dust_absorption_rate, fdustmet_init, dedt_ctx);
    });
}
#endif /* COOLING */
#endif /* RT_INFRARED && !RT_OPACITY_FROM_EXPLICIT_GRAINS && !GALSF_ISMDUSTCHEM_MODEL */

KOKKOS_INLINE_FUNCTION
double dust_dEdt(int i, double T, double Tdust, double dust_absorption_rate, double fdustmet_init, struct particle_data *pp, struct gas_cell_data *cell)
{
    const struct dust_dEdt_context ctx = dust_dEdt_make_context(i, T, pp, cell);
    return dust_dEdt_with_context(i, T, Tdust, dust_absorption_rate, fdustmet_init, pp, cell, ctx);
}


/* ========================================================================
 * rt_eqm_dust_temp — equilibrium dust temperature solver
 * (moved from radiation/rt_utilities.cc, inside #ifdef COOLING)
 * ======================================================================== */

#ifdef COOLING
KOKKOS_INLINE_FUNCTION
double rt_eqm_dust_temp(int i, double T, double dust_absorption_rate, struct particle_data *pp, struct gas_cell_data *cell)
{
#if defined(RT_INFRARED) && !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) && !defined(GALSF_ISMDUSTCHEM_MODEL)
    if(i >= 0 && pp[i].Type == 0) {
        const struct dust_dEdt_context dedt_ctx = dust_dEdt_make_context(i, T, pp, cell);
        return rt_eqm_dust_temp_from_context_pure(i, T, dust_absorption_rate, cell[i].Dust_Temperature, dedt_ctx);
    }
#endif
    double Tdust_guess;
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
    double T2 = T * T;
    double Tdust_coupled = T - rho_c_arad_fac * rt_kappa_adaptive_IR_band(i,T,T,1,0, pp, cell) * (T2 * T2) / (LambdaDust_fac+MIN_REAL_NUMBER); // bound for the gas-dust coupled regime assuming T ~ Td
    Tdust_guess = DMAX(Tdust_coupled, Tdust_guess);
#endif
#endif // end non-RT case for guess
    /* We now have our initial guess */
    if(T==0) {return Tdust_guess;} // if just calling for a rough estimate this is good enough

    const struct dust_dEdt_context dedt_ctx = dust_dEdt_make_context(i, T, pp, cell);
    const double fdustmet_init = return_dust_to_metals_ratio_vs_solar(i, Tdust_guess, pp, cell); /* need this for reference but can't let it change over iterations */
    const double dEdt_guess = dust_dEdt_with_context(i, T, Tdust_guess, dust_absorption_rate, fdustmet_init, pp, cell, dedt_ctx);
    return rt_eqm_dust_temp_solve_impl(i, T, Tdust_guess, dEdt_guess, [&](double td) {
        return dust_dEdt_with_context(i, T, td, dust_absorption_rate, fdustmet_init, pp, cell, dedt_ctx);
    });
}


/* ========================================================================
 * get_equilibrium_dust_temperature_estimate — three-component CMB+ISRF+IR
 * equilibrium dust temperature estimator.
 *
 * Moved here (from cooling/cooling.cc) so eos_functions.h's
 * return_dust_to_metals_ratio_vs_solar can call it from device passes without
 * triggering nvc++ warning #20011-D (silent-physics on GPU). Body identical
 * to the prior cooling.cc copy; rt_kappa / rt_kappa_adaptive_IR_band /
 * rt_eqm_dust_temp are defined ABOVE in this same header so the inline body
 * has them in scope. evaluate_NH_from_GradRho is GIZMO_GPU_FUNCTION via
 * predict_functions.h and remains device-callable across TUs.
 *
 * cooling.cc still calls this function; the forward declarations in
 * cooling.cc need to be retired alongside this move (handled in same commit).
 * rt_utilities.cc remains the owner of the non-inline host external symbol
 * via its existing #undef KOKKOS_INLINE_FUNCTION re-include of rt_functions.h.
 * ======================================================================== */
KOKKOS_INLINE_FUNCTION
double get_equilibrium_dust_temperature_estimate_impl(int i, double shielding_factor_for_exgalbg, double T, struct particle_data *pp, struct gas_cell_data *cell, bool write_dust_temp)
{
#if defined(RT_INFRARED)
    if(i >= 0) {return cell[i].Dust_Temperature;} // this is pre-computed -- simply return it
#endif
    /* simple three-component model [can do fancier] with cmb, dust, high-energy photons */
    double e_CMB=0.262*All.cf_a3inv/All.cf_atime, T_cmb=2.73/All.cf_atime; // CMB [energy in eV/cm^3, T in K]
    double e_IR=0.31, Tdust_ext=DMAX(30.,T_cmb); // Milky way ISRF from Draine (2011), assume peak of dust emission at ~100 microns
    double e_HiEgy=0.66, T_hiegy=5800.; // Milky way ISRF from Draine (2011), assume peak of stellar emission at ~0.6 microns [can still have hot dust, this effect is pretty weak]
#ifdef RT_ISRF_BACKGROUND
    e_IR *= All.InterstellarRadiationFieldStrength; e_HiEgy *= All.InterstellarRadiationFieldStrength; // need to re-scale the assumed ISRF components
    if(!All.ComovingIntegrationOn){
	e_CMB *= pow(1.+All.RadiationBackgroundRedshift,4);
 	T_cmb *= (1.+All.RadiationBackgroundRedshift);
    }
#endif

    if(i >= 0)
    {
#ifdef SINGLE_STAR_SINK_DYNAMICS // treatment using direct dust temperature solver accounting for absorption and gas-dust coupling - want this when capturing the dynamics of dense collapsing cores
	double absorption_rate=0, vol_inv = cell[i].Density * All.cf_a3inv / cell[i].Mass, fac_abs = C_LIGHT_CODE * cell[i].Density * All.cf_a3inv;
#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY) // we have information about individual radiation bands and their opacities; use these to compute dust absorption rate
	for(int k=0;k<N_RT_FREQ_BINS;k++){
	    if(RT_BAND_IS_IONIZING(k)) {continue;} // skip ionizing bands where the dust cross section is not accounted for
	    absorption_rate += fac_abs * rt_kappa(i,k, pp, cell) * cell[i].Rad_E_gamma_Pred[k] * vol_inv;
	}
#endif
	absorption_rate += (e_CMB/UNIT_PRESSURE_IN_EV) * fac_abs * rt_kappa_adaptive_IR_band(i,T_cmb,T_cmb,0,1, pp, cell); // CMB absorption; assume cloud is optically-thin to the CMB
#if defined(RT_ISRF_BACKGROUND) // account for additional optical + IR radiation field with extinction
	double column = evaluate_NH_from_GradRho(pp[i].GradRho,pp[i].KernelRadius,cell[i].Density,pp[i].NumNgb,1,i,pp); // column density in code units
	double kappa_IR = rt_kappa_adaptive_IR_band(i,20.,20.,0,1, pp, cell); // assume Trad=20 for IR dust opacity
	double Zfac = 1.;
#ifdef METALS
	Zfac = pp[i].Metallicity[0]/All.SolarAbundances[0];
#endif
	double kappa_opt = 180. * Zfac * UNIT_SURFDEN_IN_CGS;
	double tau_opt = kappa_opt*column;
	e_HiEgy += 7.8e-3 * pow(All.cf_atime,3.9)/(1.+pow(DMAX(-1.+1./All.cf_atime,0.001)/1.7,4.4)); // extragalactic UV/optical background
	absorption_rate += fac_abs * kappa_opt * (e_HiEgy/UNIT_PRESSURE_IN_EV) * exp(DMAX(-tau_opt,-100));
	absorption_rate += fac_abs * kappa_IR * ((-0.5*expm1(DMAX(-tau_opt,-100)) * e_HiEgy + e_IR)/UNIT_PRESSURE_IN_EV); // this assumes absorbed ONIR photons are reradiated into IR, factor of 0.5 assumes 1/2 of reradiated IR photons do not go deeper into the cloud
#endif
	// OK now we have our dust absorption rate, let's call the solver
	double Tdust = rt_eqm_dust_temp(i, T, absorption_rate, pp, cell);
	return Tdust;
#endif // SINGLE_STAR_SINK_DYNAMICS

#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY) // use actual explicitly-evolved radiation field, if possible
        e_HiEgy=0; e_IR = 0; int k; double E_tot_to_evol_eVcgs = (cell[i].Density*All.cf_a3inv/cell[i].Mass) * UNIT_PRESSURE_IN_EV;
        for(k=0;k<N_RT_FREQ_BINS;k++) {e_HiEgy+=cell[i].Rad_E_gamma_Pred[k];}
#if defined(GALSF_FB_FIRE_RT_LONGRANGE)
        e_IR += cell[i].Rad_E_gamma_Pred[RT_FREQ_BIN_FIRE_IR]; // note IR
#endif
#if defined(RT_INFRARED)
        e_IR += cell[i].Rad_E_gamma_Pred[RT_FREQ_BIN_INFRARED]; Tdust_ext = cell[i].Radiation_Temperature; // note IR [irrelevant b/c of call above, but we'll keep this as a demo]
#endif
        e_HiEgy -= e_IR; // don't double-count the IR component flagged above //
        e_IR *= E_tot_to_evol_eVcgs; e_HiEgy *= E_tot_to_evol_eVcgs;
#endif
    }
    e_HiEgy += shielding_factor_for_exgalbg * 7.8e-3 * pow(All.cf_atime,3.9)/(1.+pow(DMAX(-1.+1./All.cf_atime,0.001)/1.7,4.4)); // this comes from the cosmic optical+UV backgrounds. small correction, so treat simply, and ignore when self-shielded.
    double Tdust_eqm = 10.; // arbitrary initial value //
    if(Tdust_ext*e_IR < 1.e-10 * (T_cmb*e_CMB + T_hiegy*e_HiEgy)) { // IR term is totally negligible [or zero exactly], use simpler expression assuming constant temperature for it to avoid sensitivity to floating-pt errors //
        Tdust_eqm = 2.92 * pow(Tdust_ext*e_IR + T_cmb*e_CMB + T_hiegy*e_HiEgy, 1./5.); // approximate equilibrium temp assuming Q~1/lambda [beta=1 opacity law], assuming background IR temp is a fixed constant [relevant in IR-thin limit, but we don't know T_rad, so this is a guess anyways]
    } else { // IR term is not vanishingly small. we will assume the IR radiation temperature is equal to the local Tdust. lacking any direct evolution of that field, this is a good proxy, and exact in the locally-IR-optically-thick limit. in the locally-IR-thin limit it slightly under-estimates Tdust, but usually in that limit the other terms dominate anyways, so this is pretty safe //
        double T0=2.92, q=pow(T0*e_IR,0.25), y=(T_cmb*e_CMB + T_hiegy*e_HiEgy)/(T0*e_IR*q); if(y<=1) {Tdust_eqm=T0*q*(0.8+sqrt(0.04+0.1*y));} else {double y5=pow(y,0.2), y5_3=y5*y5*y5, y5_4=y5_3*y5; Tdust_eqm=T0*q*(1.+15.*y5_4+sqrt(1.+30.*y5_4+25.*y5_4*y5_4))/(20.*y5_3);} // this gives an extremely accurate and exactly-joined solution to the full quintic equation assuming T_rad_IR=T_dust
    }
    const double Tdust_clamped = DMAX(DMIN(Tdust_eqm , 2000.) , 1.); // limit at sublimation temperature or some very low temp //
#if defined(OUTPUT_DUST_TEMPERATURE) && (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
    if(write_dust_temp && i >= 0) {cell[i].Dust_Temperature = Tdust_clamped;}
#else
    (void)write_dust_temp;
#endif
    return Tdust_clamped;
}

KOKKOS_INLINE_FUNCTION
double get_equilibrium_dust_temperature_estimate(int i, double shielding_factor_for_exgalbg, double T, struct particle_data *pp, struct gas_cell_data *cell)
{
    return get_equilibrium_dust_temperature_estimate_impl(i, shielding_factor_for_exgalbg, T, pp, cell, true);
}

KOKKOS_INLINE_FUNCTION
double get_equilibrium_dust_temperature_estimate_readonly(int i, double shielding_factor_for_exgalbg, double T, struct particle_data *pp, struct gas_cell_data *cell)
{
    return get_equilibrium_dust_temperature_estimate_impl(i, shielding_factor_for_exgalbg, T, pp, cell, false);
}
#endif /* COOLING */


/* ========================================================================
 * rt_irband_egydensity_in_band — photon energy density in a frequency band
 * (moved from radiation/rt_utilities.cc)
 * ======================================================================== */

KOKKOS_INLINE_FUNCTION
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

/* photons in band k available to photo-ionize: the band's own, plus (with RT_INFRARED) the part of the
   adaptive infrared band's blackbody that falls inside band k, counted at that band's mean photon energy.
   every consumer of the ionizing photon density (the chemistry rates, the photo-heating, an external
   chemistry library) reads it here, so they all see the same photons */
KOKKOS_INLINE_FUNCTION
double rt_ionizing_band_photon_number_density(int i, int k, struct gas_cell_data *cell)
{
    double n_gamma = cell[i].rt_photon_number_density(k);
#if defined(RT_INFRARED) && defined(RT_CHEM_PHOTOION)   /* the mean photon energies exist only with the photo-ionization chemistry, which every caller has */
    n_gamma += rt_irband_egydensity_in_band(i,All.RHD_bins_nu_min_ev[k],All.RHD_bins_nu_max_ev[k], cell) / (DMAX(All.rt_nu_eff_eV[k],cell[i].Radiation_Temperature/2959.81)*ELECTRONVOLT_IN_ERGS/UNIT_ENERGY_IN_CGS);
#endif
    return n_gamma;
}


/* ========================================================================
 * get_min_allowed_dustIRrad_temperature — minimum dust/radiation temperature
 * (moved from radiation/rt_utilities.cc)
 * ======================================================================== */

#ifdef RT_INFRARED
KOKKOS_INLINE_FUNCTION
double get_min_allowed_dustIRrad_temperature(void)
{
#if defined(GALSF)
    return DMAX(All.MinGasTemp, 2.73/All.cf_atime);
#endif
    return MIN_REAL_NUMBER;
}
#endif


/* ========================================================================
 * rt_kappa — total opacity for a given RT frequency bin
 * (moved from radiation/rt_utilities.cc)
 * ======================================================================== */

#ifdef RT_INFRARED
/* Clamp cell[i] IR dust/radiation temperatures to T_min and guard NaNs; shared by
 * rt_kappa() and rt_ir_eval_clamped_absorption_rate() so both paths see identical inputs. */
static KOKKOS_INLINE_FUNCTION
void rt_ir_clamp_cell_temps(int i, struct gas_cell_data *cell, double *tdust_out, double *trad_out)
{
    const double T_min = get_min_allowed_dustIRrad_temperature();
    if(isnan(cell[i].Dust_Temperature)) {PRINT_WARNING("\n NaN dust temperature for cell-ID=%llu  \n", (unsigned long long) (long long)i /* particle index */); cell[i].Dust_Temperature = 1.e4;}
    if(isnan(cell[i].Radiation_Temperature)) {PRINT_WARNING("\n NaN gas temperature for cell-ID=%llu  \n", (unsigned long long) (long long)i /* particle index */);}
    if(cell[i].Dust_Temperature <= T_min) {cell[i].Dust_Temperature = T_min;}
    if(cell[i].Radiation_Temperature <= T_min) {cell[i].Radiation_Temperature = T_min;}
    const double T_dust_em = cell[i].Dust_Temperature;
    const double Trad = cell[i].Radiation_Temperature;
    if((Trad <= 0) || (T_dust_em <= 0)) {PRINT_WARNING("\n Cell-ID=%llu  has T_rad=%g and T_dust=%g\n", (unsigned long long) (long long)i /* particle index */, Trad, T_dust_em);}
    *tdust_out = T_dust_em;
    *trad_out  = Trad;
}
#endif

#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)
/* Value-taking SSOT absorption-fraction helper for fixed bands (photoion H0/He0/He1/He2
 * and hard/soft X-ray), shared by rt_absorb_frac_albedo() across all RT configurations
 * and by rt_fixed_band_absorption_rate_vals() for GPU kick-init. */
static KOKKOS_INLINE_FUNCTION
double rt_fixed_band_absorb_frac_vals(int kf, double kappa)
{
#ifdef RT_CHEM_PHOTOION
    if(kf == RT_FREQ_BIN_H0) {return 1. - 1.e-6;} /* negligible scattering for ionizing radiation */
#if defined(RT_CHEM_PHOTOION_HE) && defined(RT_PHOTOION_MULTIFREQUENCY)
    if(kf == RT_FREQ_BIN_He0 || kf == RT_FREQ_BIN_He1 || kf == RT_FREQ_BIN_He2) {return 1. - 1.e-6;}
#endif
#endif
#if defined(RT_HARD_XRAY) || defined(RT_SOFT_XRAY)
    const double fac = UNIT_SURFDEN_IN_CGS;
#ifdef RT_HARD_XRAY
    if(kf == RT_FREQ_BIN_HARD_XRAY) {return 1. - 0.5 * (0. + DMIN(1., 0.35 * fac / kappa));}
#endif
#ifdef RT_SOFT_XRAY
    if(kf == RT_FREQ_BIN_SOFT_XRAY) {return 1. - 0.5 * (0. + DMIN(1., 0.35 * fac / kappa));}
#endif
#endif
    (void)kf; (void)kappa;
    return 0.5;
}

/* Value-taking SSOT kappa and absorption-rate helpers for fixed bands (photoion
 * H0/He0/He1/He2 and hard/soft X-ray), shared by rt_kappa(), rt_update_kappas_vals_impl(),
 * and GPU kick-init when standard analytic opacities are active. */
#if defined(RADTRANSFER) && !(defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) || defined(GALSF_ISMDUSTCHEM_MODEL) || defined(NUCLEAR_NETWORK_NEUTRINOS) || defined(RT_FREEFREE) || defined(GALSF_FB_FIRE_RT_LONGRANGE))
static KOKKOS_INLINE_FUNCTION
double rt_fixed_band_kappa_vals(int kf, double hi_val, double hei_val, double heii_val, double Zfac)
{
#ifdef RT_CHEM_PHOTOION
    const double nH_over_Density = HYDROGEN_MASSFRAC / PROTONMASS_CGS * UNIT_MASS_IN_CGS;
#if defined(RT_CHEM_PHOTOION_HE) && defined(RT_PHOTOION_MULTIFREQUENCY)
    if(kf == RT_FREQ_BIN_H0 || kf == RT_FREQ_BIN_He0 || kf == RT_FREQ_BIN_He1 || kf == RT_FREQ_BIN_He2) {
        double kappa = nH_over_Density * (hi_val + MIN_REAL_NUMBER) * All.rt_ion_sigma_HI[kf];
        kappa += nH_over_Density * ((hei_val + MIN_REAL_NUMBER) * All.rt_ion_sigma_HeI[kf] + (heii_val + MIN_REAL_NUMBER) * All.rt_ion_sigma_HeII[kf]);
        return kappa;
    }
#else
    if(kf == RT_FREQ_BIN_H0) {
        return nH_over_Density * (hi_val + MIN_REAL_NUMBER) * All.rt_ion_sigma_HI[kf];
    }
#endif
#endif
    const double fac = UNIT_SURFDEN_IN_CGS;
#ifdef RT_HARD_XRAY
    if(kf == RT_FREQ_BIN_HARD_XRAY) {return (0.53 + 0.27 * Zfac) * fac;}
#endif
#ifdef RT_SOFT_XRAY
    if(kf == RT_FREQ_BIN_SOFT_XRAY) {return (127. + 50.0 * Zfac) * fac;}
#endif
    (void)kf; (void)hi_val; (void)hei_val; (void)heii_val; (void)Zfac; (void)fac;
    return 0.0;
}

static KOKKOS_INLINE_FUNCTION
double rt_fixed_band_absorption_rate_vals(int kf, double hi_val, double hei_val, double heii_val,
                                          double Zfac, double rho_phys)
{
    const double kappa = rt_fixed_band_kappa_vals(kf, hi_val, hei_val, heii_val, Zfac);
    const double abs_frac = rt_fixed_band_absorb_frac_vals(kf, kappa);
    return (C_LIGHT_CODE_REDUCED) * abs_frac * (kappa * rho_phys);
}
#endif

KOKKOS_INLINE_FUNCTION
double rt_kappa(int i, int k_freq, struct particle_data *pp, struct gas_cell_data *cell)
{

#if defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
#ifdef GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION /* special test problem implementation */
    return cell[i].Interpolated_Opacity[k_freq] + 1.e-3 * All.Dust_to_Gas_Mass_Ratio*0.75*All.Grain_Q_at_MaxGrainSize/((All.Grain_Internal_Density/UNIT_DENSITY_IN_CGS)*(All.Grain_Size_Max/UNIT_LENGTH_IN_CGS)); /* enforce minimum; note kappa in code units here so need to convert appropriately */
#endif
    return MIN_REAL_NUMBER + cell[i].Interpolated_Opacity[k_freq]; /* this is calculated in a different routine, just return it now */
#endif

#ifdef RT_CHEM_PHOTOION
    /* opacity to ionizing radiation for Petkova & Springel bands. note cooling.c or rt_update_chemistry is where ionization is actually calculated */
#if defined(RADTRANSFER) && !(defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) || defined(GALSF_ISMDUSTCHEM_MODEL) || defined(NUCLEAR_NETWORK_NEUTRINOS) || defined(RT_FREEFREE) || defined(GALSF_FB_FIRE_RT_LONGRANGE))
#if defined(RT_CHEM_PHOTOION_HE) && defined(RT_PHOTOION_MULTIFREQUENCY)
    if(k_freq==RT_FREQ_BIN_H0 || k_freq==RT_FREQ_BIN_He0 || k_freq==RT_FREQ_BIN_He1 || k_freq==RT_FREQ_BIN_He2) {
        return rt_fixed_band_kappa_vals(k_freq, cell[i].HI, cell[i].HeI, cell[i].HeII, 1.0);
    }
#else
    if(k_freq==RT_FREQ_BIN_H0) {return rt_fixed_band_kappa_vals(k_freq, cell[i].HI, 0.0, 0.0, 1.0);}
#endif
#else
    double nH_over_Density = HYDROGEN_MASSFRAC / PROTONMASS_CGS * UNIT_MASS_IN_CGS;
    double kappa = nH_over_Density * (cell[i].HI + MIN_REAL_NUMBER) * All.rt_ion_sigma_HI[k_freq]; // note this is designed for specific applications: does not include dust, or free-free, or free-electron scattering contributions here, all of which can be important.
#if defined(RT_CHEM_PHOTOION_HE) && defined(RT_PHOTOION_MULTIFREQUENCY)
    kappa += nH_over_Density * ((cell[i].HeI + MIN_REAL_NUMBER) * All.rt_ion_sigma_HeI[k_freq] + (cell[i].HeII + MIN_REAL_NUMBER) * All.rt_ion_sigma_HeII[k_freq]);
    if(k_freq==RT_FREQ_BIN_He0)  {return kappa;}
    if(k_freq==RT_FREQ_BIN_He1)  {return kappa;}
    if(k_freq==RT_FREQ_BIN_He2)  {return kappa;}
#endif
    if(k_freq==RT_FREQ_BIN_H0)  {return kappa;}
#endif
#endif

#if defined(RT_HARD_XRAY) || defined(RT_SOFT_XRAY) || defined(RT_PHOTOELECTRIC) || defined (GALSF_FB_FIRE_RT_LONGRANGE) || defined(RT_NUV) || defined(RT_OPTICAL_NIR) || defined(RT_LYMAN_WERNER) || defined(RT_INFRARED) || defined(RT_FREEFREE)
    double fac = UNIT_SURFDEN_IN_CGS, Zfac, kappa_HHe; /* units */
#ifdef RT_INFRARED
    /* IR with dust opacity — dispatch before evaluating dust_to_metals_vs_standard, which
     * rt_kappa_adaptive_IR_band evaluates at the clamped T_dust_em itself. */
    if(k_freq==RT_FREQ_BIN_INFRARED)
    {
        double T_dust_em = 0, Trad = 0;
        rt_ir_clamp_cell_temps(i, cell, &T_dust_em, &Trad);
        return rt_kappa_adaptive_IR_band(i,T_dust_em,Trad,0,0, pp, cell);
    }
#endif
    Zfac = 1.0; kappa_HHe=0.35; // assume solar metallicity, simple Thompson cross-section limit for various processes below
    volatile int is_gas_cell = (i >= 0) && (pp[i].Type == 0); // gas-cell fields exist only for gas; a star (or no particle, i<0) takes the defaults set above
    (void) is_gas_cell;
#ifdef METALS
    if(i>=0) {Zfac = pp[i].Metallicity[0]/All.SolarAbundances[0];}
#endif
#if defined(COOLING) && !defined(CHIMES)
    if(is_gas_cell) {kappa_HHe=0.02 + 0.35*cell[i].Ne;}
#endif

#ifdef RT_FREEFREE /* pure (grey, non-relativistic) Thompson scattering opacity + free-free absorption opacity. standard expressions here from Rybicki & Lightman. */
    if(k_freq==RT_FREQ_BIN_FREEFREE)
    {
        double T_eff=cell[i].gas_temperature_at_u(cell[i].InternalEnergyPred), rho=cell[i].Density*All.cf_a3inv*UNIT_DENSITY_IN_CGS; // temperature from the composition the cooling solve stored, or the ionized fallback where none was, nothing fancy, to get the temperature //
        double kappa_abs = 1.e30*rho*pow(T_eff,-3.5);
        return (0.35 + kappa_abs) * fac;
    }
#endif
#ifdef RT_HARD_XRAY
    /* opacity comes from H+He (Thompson) + metal ions. expressions here for metal ions come from integrating over the standard Morrison & McCammmon 1983 metal cross-sections for a standard slope gamma in the band */
#if defined(RADTRANSFER) && !(defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) || defined(GALSF_ISMDUSTCHEM_MODEL) || defined(NUCLEAR_NETWORK_NEUTRINOS) || defined(RT_FREEFREE) || defined(GALSF_FB_FIRE_RT_LONGRANGE))
    if(k_freq==RT_FREQ_BIN_HARD_XRAY) {return rt_fixed_band_kappa_vals(k_freq, 0.0, 0.0, 0.0, Zfac);}
#else
    if(k_freq==RT_FREQ_BIN_HARD_XRAY) {return (0.53 + 0.27*Zfac) * fac;}
#endif
#endif
#ifdef RT_SOFT_XRAY
    /* opacity comes from H+He (Thompson) + metal ions. expressions here for metal ions come from integrating over the standard Morrison & McCammmon 1983 metal cross-sections for a standard slope gamma in the band */
#if defined(RADTRANSFER) && !(defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) || defined(GALSF_ISMDUSTCHEM_MODEL) || defined(NUCLEAR_NETWORK_NEUTRINOS) || defined(RT_FREEFREE) || defined(GALSF_FB_FIRE_RT_LONGRANGE))
    if(k_freq==RT_FREQ_BIN_SOFT_XRAY) {return rt_fixed_band_kappa_vals(k_freq, 0.0, 0.0, 0.0, Zfac);}
#else
    if(k_freq==RT_FREQ_BIN_SOFT_XRAY) {return (127. + 50.0*Zfac) * fac;}
#endif
#endif
#if defined(GALSF_FB_FIRE_RT_LONGRANGE) || defined(RT_PHOTOELECTRIC) || defined(RT_LYMAN_WERNER) || defined(RT_NUV) || defined(RT_OPTICAL_NIR)
    double dust_to_metals_vs_standard = return_dust_to_metals_ratio_vs_solar(i,0, pp, cell); // many of the dust opacities below will need this as the dimensionless dust-to-metals ratio normalized to the canonical Solar value of ~1/2
    (void)dust_to_metals_vs_standard;
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
    /* three-band (UV, OPTICAL, IR) approximate spectra for stars as used in the FIRE (Hopkins et al.) models. mean opacities here come from integrating over the Hopkins 2004 (Pei 1992) opacities versus wavelength for the large bands here, using a luminosity-weighted mean stellar spectrum from the same starburst99 models used to compute the stellar feedback */
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
#if defined(GALSF_ISMDUSTCHEM_MODEL)
    // Use either MW (FIRE-3 default) or SMC (FIRE-2 default) opacities depending on the evolved local dust population composition
    // If silicate mass / carbonaceous mass >= 5 use SMC opacities, else MW opacities.
    double sil_to_C = 0;
    if (is_gas_cell && cell[i].ISMDustChem_Dust_Metal[0]>0 && cell[i].ISMDustChem_Dust_Species[1]>0)
    {sil_to_C = (cell[i].ISMDustChem_Dust_Metal[0] - cell[i].ISMDustChem_Dust_Species[1])/cell[i].ISMDustChem_Dust_Species[1];} // Everything that isn't carbonaceous dust is silicates for our purpose
    else {sil_to_C = 100;}
    if (sil_to_C >= 5)
    {
        if(k_freq==RT_FREQ_BIN_FIRE_UV)  {return DMAX(kappa_HHe, 1800.*(1.e-2 + Zfac*dust_to_metals_vs_standard)) * fac;}
        if(k_freq==RT_FREQ_BIN_FIRE_OPT) {return DMAX(kappa_HHe, 180.*(1.e-3 + Zfac*dust_to_metals_vs_standard)) * fac;}
        if(k_freq==RT_FREQ_BIN_FIRE_IR)  {return DMAX(kappa_HHe, 10*(1.e-3 + Zfac*dust_to_metals_vs_standard)) * fac;}
    }
#endif
    if(k_freq==RT_FREQ_BIN_FIRE_UV)  {return DMAX(kappa_HHe, 800.*(1.e-2 + Zfac*dust_to_metals_vs_standard)) * fac;}
    if(k_freq==RT_FREQ_BIN_FIRE_OPT) {return DMAX(kappa_HHe, 180.*(1.e-3 + Zfac*dust_to_metals_vs_standard)) * fac;}
    if(k_freq==RT_FREQ_BIN_FIRE_IR)  {return DMAX(kappa_HHe, 6.5*(1.e-3 + Zfac*dust_to_metals_vs_standard)) * fac;}
#endif
    if(k_freq==RT_FREQ_BIN_FIRE_UV)  {return (1800.) * fac;}
    if(k_freq==RT_FREQ_BIN_FIRE_OPT) {return (180.)  * fac;}
    if(k_freq==RT_FREQ_BIN_FIRE_IR)  {return (10.) * fac * (0.1 + Zfac);}
#endif
#ifdef RT_PHOTOELECTRIC
    if(k_freq==RT_FREQ_BIN_PHOTOELECTRIC) {return DMAX(kappa_HHe, 720.*DMAX(1.e-4,Zfac*dust_to_metals_vs_standard)) * fac;}
#endif
#ifdef RT_LYMAN_WERNER
    if(k_freq==RT_FREQ_BIN_LYMAN_WERNER) {return DMAX(kappa_HHe, 900.*Zfac*dust_to_metals_vs_standard) * fac;}
#endif
#ifdef RT_NUV
    if(k_freq==RT_FREQ_BIN_NUV) {return DMAX(kappa_HHe, 480.*Zfac*dust_to_metals_vs_standard) * fac;}
#endif
#ifdef RT_OPTICAL_NIR
    if(k_freq==RT_FREQ_BIN_OPTICAL_NIR) {return DMAX(kappa_HHe, 180.*Zfac*dust_to_metals_vs_standard) * fac;}
#endif
#endif

#ifdef NUCLEAR_NETWORK_NEUTRINOS
    if(k_freq==RT_FREQ_BIN_NU_E || k_freq==RT_FREQ_BIN_NU_EBAR || k_freq==RT_FREQ_BIN_NU_X) {
        return nuclear_neutrino_opacity(i, k_freq, pp, cell);
    }
#endif

    return 0;
}

#if defined(RADTRANSFER) && !(defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) || defined(GALSF_ISMDUSTCHEM_MODEL) || defined(NUCLEAR_NETWORK_NEUTRINOS) || defined(RT_FREEFREE) || defined(GALSF_FB_FIRE_RT_LONGRANGE))
static KOKKOS_INLINE_FUNCTION
void rt_update_kappas_vals_impl(int update_gas_and_ir_bands,
                                double hi_val, double hei_val, double heii_val,
                                double Zfac, double kappa_HHe, double fdust_vs_solar,
                                double ir_kappa_val, MyFloat *rad_kappa)
{
    if(update_gas_and_ir_bands) {
#ifdef RT_CHEM_PHOTOION
        rad_kappa[RT_FREQ_BIN_H0]  = rt_fixed_band_kappa_vals(RT_FREQ_BIN_H0, hi_val, hei_val, heii_val, Zfac);
#if defined(RT_CHEM_PHOTOION_HE) && defined(RT_PHOTOION_MULTIFREQUENCY)
        rad_kappa[RT_FREQ_BIN_He0] = rt_fixed_band_kappa_vals(RT_FREQ_BIN_He0, hi_val, hei_val, heii_val, Zfac);
        rad_kappa[RT_FREQ_BIN_He1] = rt_fixed_band_kappa_vals(RT_FREQ_BIN_He1, hi_val, hei_val, heii_val, Zfac);
        rad_kappa[RT_FREQ_BIN_He2] = rt_fixed_band_kappa_vals(RT_FREQ_BIN_He2, hi_val, hei_val, heii_val, Zfac);
#endif
#endif
    }
#if defined(RT_HARD_XRAY) || defined(RT_SOFT_XRAY) || defined(RT_PHOTOELECTRIC) || defined(RT_NUV) || defined(RT_OPTICAL_NIR) || defined(RT_LYMAN_WERNER) || defined(RT_INFRARED)
    const double fac = UNIT_SURFDEN_IN_CGS;
    if(update_gas_and_ir_bands) {
#ifdef RT_HARD_XRAY
        rad_kappa[RT_FREQ_BIN_HARD_XRAY] = rt_fixed_band_kappa_vals(RT_FREQ_BIN_HARD_XRAY, hi_val, hei_val, heii_val, Zfac);
#endif
#ifdef RT_SOFT_XRAY
        rad_kappa[RT_FREQ_BIN_SOFT_XRAY] = rt_fixed_band_kappa_vals(RT_FREQ_BIN_SOFT_XRAY, hi_val, hei_val, heii_val, Zfac);
#endif
#ifdef RT_INFRARED
        rad_kappa[RT_FREQ_BIN_INFRARED]  = ir_kappa_val;
#endif
    }
#if defined(RT_PHOTOELECTRIC) || defined(RT_LYMAN_WERNER) || defined(RT_NUV) || defined(RT_OPTICAL_NIR)
    {
        const double z_dust = Zfac * fdust_vs_solar;
#ifdef RT_PHOTOELECTRIC
        rad_kappa[RT_FREQ_BIN_PHOTOELECTRIC] = DMAX(kappa_HHe, 720. * DMAX(1.e-4, z_dust)) * fac;
#endif
#ifdef RT_LYMAN_WERNER
        rad_kappa[RT_FREQ_BIN_LYMAN_WERNER]  = DMAX(kappa_HHe, 900. * z_dust) * fac;
#endif
#ifdef RT_NUV
        rad_kappa[RT_FREQ_BIN_NUV]           = DMAX(kappa_HHe, 480. * z_dust) * fac;
#endif
#ifdef RT_OPTICAL_NIR
        rad_kappa[RT_FREQ_BIN_OPTICAL_NIR]   = DMAX(kappa_HHe, 180. * z_dust) * fac;
#endif
    }
#else
    (void)kappa_HHe; (void)fac; (void)Zfac; (void)fdust_vs_solar;
#endif
#endif
    (void)hi_val; (void)hei_val; (void)heii_val; (void)Zfac; (void)kappa_HHe; (void)fdust_vs_solar; (void)ir_kappa_val; (void)rad_kappa;
}
#endif

/* Update all Rad_Kappa[0..N_RT_FREQ_BINS-1] for gas cell i in a single pass.
 * Shares Zfac, kappa_HHe, and return_dust_to_metals_ratio_vs_solar() across all
 * dust bands (1 call instead of up to 7), and when update_gas_and_ir_bands == 0
 * (transport sub-steps s > 0 without in-sub-step cooling, where gas ionization/Z
 * are invariant and transport_subcycle_kick already updated RT_FREQ_BIN_INFRARED)
 * refreshes only the dust-temperature-dependent bands. */
KOKKOS_INLINE_FUNCTION
void rt_update_kappas_for_cell(int i, int update_gas_and_ir_bands, struct particle_data *pp, struct gas_cell_data *cell)
{
#ifdef RADTRANSFER
#if defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) || defined(GALSF_ISMDUSTCHEM_MODEL) || defined(NUCLEAR_NETWORK_NEUTRINOS) || defined(RT_FREEFREE) || defined(GALSF_FB_FIRE_RT_LONGRANGE)
    (void)update_gas_and_ir_bands;
    for(int k_freq = 0; k_freq < N_RT_FREQ_BINS; k_freq++) {
        cell[i].Rad_Kappa[k_freq] = rt_kappa(i, k_freq, pp, cell);
    }
#else
    double hi_val = 0.0, hei_val = 0.0, heii_val = 0.0;
#ifdef RT_CHEM_PHOTOION
    hi_val = cell[i].HI;
#if defined(RT_CHEM_PHOTOION_HE) && defined(RT_PHOTOION_MULTIFREQUENCY)
    hei_val = cell[i].HeI;
    heii_val = cell[i].HeII;
#endif
#endif
    double Zfac = 1.0, kappa_HHe = 0.35, fdust_vs_solar = 1.0, ir_kappa_val = 0.0;
#if defined(RT_HARD_XRAY) || defined(RT_SOFT_XRAY) || defined(RT_PHOTOELECTRIC) || defined(RT_NUV) || defined(RT_OPTICAL_NIR) || defined(RT_LYMAN_WERNER) || defined(RT_INFRARED)
    const int is_gas_cell = (i >= 0) && (pp[i].Type == 0);
    (void)is_gas_cell;
#ifdef METALS
    if(i >= 0) {Zfac = pp[i].Metallicity[0] / All.SolarAbundances[0];}
#endif
#if defined(COOLING) && !defined(CHIMES)
    if(is_gas_cell) {kappa_HHe = 0.02 + 0.35 * cell[i].Ne;}
#endif
#ifdef RT_INFRARED
    if(update_gas_and_ir_bands) {
        ir_kappa_val = rt_kappa(i, RT_FREQ_BIN_INFRARED, pp, cell);
    }
#endif
#if defined(RT_PHOTOELECTRIC) || defined(RT_LYMAN_WERNER) || defined(RT_NUV) || defined(RT_OPTICAL_NIR)
    fdust_vs_solar = return_dust_to_metals_ratio_vs_solar(i, 0, pp, cell);
#endif
#endif
    rt_update_kappas_vals_impl(update_gas_and_ir_bands, hi_val, hei_val, heii_val,
                               Zfac, kappa_HHe, fdust_vs_solar, ir_kappa_val,
                               cell[i].Rad_Kappa);
#if defined(RT_GENERIC_USER_FREQ)
    if(update_gas_and_ir_bands) {
        cell[i].Rad_Kappa[RT_FREQ_BIN_GENERIC_USER_FREQ] = rt_kappa(i, RT_FREQ_BIN_GENERIC_USER_FREQ, pp, cell);
    }
#endif
#endif
#else
    (void)i; (void)update_gas_and_ir_bands; (void)pp; (void)cell;
#endif /* RADTRANSFER */
}


/* ========================================================================
 * rt_absorb_frac_albedo — absorbed fraction = 1 - albedo
 * (moved from radiation/rt_utilities.cc)
 * ======================================================================== */

KOKKOS_INLINE_FUNCTION
double rt_absorb_frac_albedo(int i, int k_freq, struct particle_data *pp, struct gas_cell_data *cell)
{
#if defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) && defined(RT_GENERIC_USER_FREQ)
    if(k_freq==RT_FREQ_BIN_GENERIC_USER_FREQ) {return DMAX(1.e-6, DMIN(1.0 - 1.e-6, All.Grain_Absorbed_Fraction_vs_Total_Extinction));}
#endif

#ifdef RT_CHEM_PHOTOION
    if(k_freq==RT_FREQ_BIN_H0) {return rt_fixed_band_absorb_frac_vals(k_freq, 0.0);}
#if defined(RT_CHEM_PHOTOION_HE) && defined(RT_PHOTOION_MULTIFREQUENCY)
    if(k_freq==RT_FREQ_BIN_He0 || k_freq==RT_FREQ_BIN_He1 || k_freq==RT_FREQ_BIN_He2) {return rt_fixed_band_absorb_frac_vals(k_freq, 0.0);}
#endif
#endif

#if defined(RT_HARD_XRAY) || defined(RT_SOFT_XRAY) || defined(RT_INFRARED) /* these have mixed opacities from dust(assume albedo=1/2), ionization(albedo=0), and Thompson (albedo=1) */
#ifdef RT_HARD_XRAY
    if(k_freq==RT_FREQ_BIN_HARD_XRAY) {return rt_fixed_band_absorb_frac_vals(k_freq, rt_kappa(i,k_freq, pp, cell));}
#endif
#ifdef RT_SOFT_XRAY
    if(k_freq==RT_FREQ_BIN_SOFT_XRAY) {return rt_fixed_band_absorb_frac_vals(k_freq, rt_kappa(i,k_freq, pp, cell));}
#endif
#ifdef RT_INFRARED
    if(k_freq==RT_FREQ_BIN_INFRARED) {return rt_kappa_adaptive_IR_band(i,cell[i].Dust_Temperature,cell[i].Radiation_Temperature,-1,0, pp, cell) / (MIN_REAL_NUMBER + rt_kappa_adaptive_IR_band(i,cell[i].Dust_Temperature,cell[i].Radiation_Temperature,0,0, pp, cell));}
#endif
#endif

#ifdef RT_FREEFREE
    if(k_freq==RT_FREQ_BIN_FREEFREE)
    {
        double T_eff=cell[i].gas_temperature_at_u(cell[i].InternalEnergyPred), rho=cell[i].Density*All.cf_a3inv*UNIT_DENSITY_IN_CGS, kappa_abs = 1.e30*rho*pow(T_eff,-3.5);
        return kappa_abs / (0.35 + kappa_abs);
    }
#endif

#ifdef NUCLEAR_NETWORK_NEUTRINOS
    if(k_freq==RT_FREQ_BIN_NU_E || k_freq==RT_FREQ_BIN_NU_EBAR || k_freq==RT_FREQ_BIN_NU_X) {
        return nuclear_neutrino_absorb_frac(i, k_freq, pp, cell);
    }
#endif

    return 0.5; /* default to assuming kappa_scattering = kappa_absorption (pretty reasonable for dust at most wavelengths) */
}


/* ========================================================================
 * rt_absorption_rate — photon absorption rate (absorptions per unit time per photon)
 * (moved from radiation/rt_utilities.cc)
 * ======================================================================== */

#if defined(RT_INFRARED) && !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
/* Clamp cell[i] IR dust/radiation temperatures identically to rt_kappa() and return
 * the single-pass absorption rate plus (kappa_total, kappa_abs_gas) for reuse. */
static KOKKOS_INLINE_FUNCTION
double rt_ir_eval_clamped_absorption_rate(int i, struct particle_data *pp, struct gas_cell_data *cell,
                                          double *kappa_tot_out, double *kappa_abs_gas_out,
                                          double *tdust_used_out, double *trad_used_out)
{
    double T_dust_em = 0, Trad = 0;
    rt_ir_clamp_cell_temps(i, cell, &T_dust_em, &Trad);
    double kd_tot = 0, kd_abs = 0, kg_tot = 0, kg_abs = 0;
    rt_kappa_adaptive_IR_components(i, T_dust_em, Trad, 1, 1, pp, cell, &kd_tot, &kd_abs, &kg_tot, &kg_abs);
    const double k_tot = kd_tot + kg_tot;
    const double k_abs = kd_abs + kg_abs;
    if(kappa_tot_out)     {*kappa_tot_out     = k_tot;}
    if(kappa_abs_gas_out) {*kappa_abs_gas_out = kg_abs;}
    if(tdust_used_out)    {*tdust_used_out    = T_dust_em;}
    if(trad_used_out)     {*trad_used_out     = Trad;}
    return (C_LIGHT_CODE_REDUCED) * (k_abs / (MIN_REAL_NUMBER + k_tot)) * (k_tot * cell[i].Density * All.cf_a3inv);
}
#endif

KOKKOS_INLINE_FUNCTION
double rt_absorption_rate(int i, int k_freq, struct particle_data *pp, struct gas_cell_data *cell)
{
#if defined(RT_INFRARED) && !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
    if(k_freq == RT_FREQ_BIN_INFRARED) {
        return rt_ir_eval_clamped_absorption_rate(i, pp, cell, NULL, NULL, NULL, NULL);
    }
#endif
    /* should be equal to (c_reduced * Kappa_opacity * rho) */
    return (C_LIGHT_CODE_REDUCED) * rt_absorb_frac_albedo(i,k_freq, pp, cell) * (rt_kappa(i,k_freq, pp, cell) * cell[i].Density*All.cf_a3inv);
}

#if defined(RT_INFRARED) && defined(CBE_INTEGRATOR_RAD_OWN_MESH)
KOKKOS_INLINE_FUNCTION
static double cbe_rad_ir_gas_absorption_fraction(int i, struct particle_data *pp, struct gas_cell_data *cell)
{
#ifdef COOLING
    double gas_abs,total_abs;
#ifndef RT_OPACITY_FROM_EXPLICIT_GRAINS
    const double rate=rt_ir_eval_clamped_absorption_rate(i,pp,cell,nullptr,&gas_abs,nullptr,nullptr);
    total_abs=rate/(C_LIGHT_CODE_REDUCED*cell[i].Density*All.cf_a3inv);
#else
    const double Tdust=cell[i].Dust_Temperature, Trad=cell[i].Radiation_Temperature;
    gas_abs=rt_kappa_adaptive_IR_band(i,Tdust,Trad,-1,-1,pp,cell);
    total_abs=cell[i].Rad_Kappa[RT_FREQ_BIN_INFRARED]*rt_absorb_frac_albedo(i,RT_FREQ_BIN_INFRARED,pp,cell);
#endif
    return DMAX(0.0,DMIN(1.0,gas_abs/(total_abs+MIN_REAL_NUMBER)));
#else
    return 0;
#endif
}
#endif

#endif /* RADTRANSFER || RT_USE_GRAVTREE */


/* ========================================================================
 * rt_get_donation_target_bin — which bin absorbed radiation is re-emitted into
 * (moved from radiation/rt_utilities.cc)
 * ======================================================================== */

KOKKOS_INLINE_FUNCTION
int rt_get_donation_target_bin(int bin)
{
    int donation_target_bin = -1;
#if defined(RT_CHEM_PHOTOION) && defined(RT_OPTICAL_NIR)
    if(bin==RT_FREQ_BIN_H0) {donation_target_bin=RT_FREQ_BIN_OPTICAL_NIR;}
#ifdef RT_PHOTOION_MULTIFREQUENCY
    if(bin==RT_FREQ_BIN_He0) {donation_target_bin=RT_FREQ_BIN_OPTICAL_NIR;}
    if(bin==RT_FREQ_BIN_He1) {donation_target_bin=RT_FREQ_BIN_OPTICAL_NIR;}
    if(bin==RT_FREQ_BIN_He2) {donation_target_bin=RT_FREQ_BIN_OPTICAL_NIR;}
#endif
#endif
#if defined(RT_PHOTOELECTRIC) && defined(RT_INFRARED)
    if(bin==RT_FREQ_BIN_PHOTOELECTRIC) {donation_target_bin=RT_FREQ_BIN_INFRARED;}
#endif
#if defined(RT_NUV) && defined(RT_INFRARED)
    if(bin==RT_FREQ_BIN_NUV) {donation_target_bin=RT_FREQ_BIN_INFRARED;}
#endif
#if defined(RT_OPTICAL_NIR) && defined(RT_INFRARED)
    if(bin==RT_FREQ_BIN_OPTICAL_NIR) {donation_target_bin=RT_FREQ_BIN_INFRARED;}
#endif
    return donation_target_bin;
}


/* ========================================================================
 * dust_dE_cooling — dust energy balance for RT_INFRARED solver
 * (moved from radiation/rt_utilities.cc)
 * ======================================================================== */

#ifdef RT_INFRARED
struct dust_dE_cooling_cell_invariants {
    double ir_abs_prefac;
    double lambda_to_dErad;
    double fac_emission;
    double Zfac;
    double T_IR_0;
    double e_IR_0;
    double abs_frac_nonIR[N_RT_FREQ_BINS];
};

static KOKKOS_INLINE_FUNCTION
struct dust_dE_cooling_cell_invariants dust_dE_cooling_make_cell_invariants(int i, struct particle_data *pp, struct gas_cell_data *cell)
{
    struct dust_dE_cooling_cell_invariants inv;
    double dt = get_particle_timestep_in_physical(i, pp);
#ifdef TRANSPORT_SUBCYCLE_COOLING
    dt *= All.Transport_Subcycle_dt_fraction; /* cooling is called N times per hydro step, each with dt/N — projections here must match */
#endif
    inv.ir_abs_prefac = C_LIGHT_CODE_REDUCED * cell[i].Density * All.cf_a3inv * dt;
    double nHcgs = HYDROGEN_MASSFRAC * UNIT_DENSITY_IN_CGS * cell[i].Density * All.cf_a3inv / PROTONMASS_CGS;
    inv.lambda_to_dErad = (C_LIGHT_CODE_REDUCED/C_LIGHT_CODE) * nHcgs * nHcgs * (dt*UNIT_TIME_IN_CGS) / (cell[i].Density * All.cf_a3inv * UNIT_DENSITY_IN_CGS) / (UNIT_SPECEGY_IN_CGS) * cell[i].Mass; /* need to account for RSOL factors in emission/absorption rates */
    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
        inv.abs_frac_nonIR[k] = 0.0;
#ifdef RT_CHEM_PHOTOION
        if(RT_BAND_IS_IONIZING(k)) {continue;} /* gas-phase absorption */
#endif
        if(k == RT_FREQ_BIN_INFRARED) {continue;} /* non-IR contributions only */
        double absrate_k = rt_absorption_rate(i, k, pp, cell) * dt;
        if(absrate_k > 0) {inv.abs_frac_nonIR[k] = fabs(expm1(-absrate_k));}
    }
    inv.fac_emission = 4.*5.67e-5/(UNIT_PRESSURE_IN_CGS*UNIT_VEL_IN_CGS)*cell[i].Mass*(C_LIGHT_CODE_REDUCED/C_LIGHT_CODE)*dt;
    inv.Zfac = 1.0;
#ifdef METALS
    if(i >= 0) {inv.Zfac = pp[i].Metallicity[0]/All.SolarAbundances[0];}
#endif
    inv.T_IR_0 = cell[i].Radiation_Temperature;
    inv.e_IR_0 = cell[i].Rad_E_gamma[RT_FREQ_BIN_INFRARED];
    return inv;
}

struct dust_dE_cooling_context {
    double ir_abs_prefac;
    double lambda_to_dErad;
    double dust_absorption_nonIR;
    double fac_emission;
    double Zfac;
    double de_IR_gas;
    double T_IR_0;
    double e_IR_0;
#ifdef COOLING
    double gdh_base_T_Z;
    double gdh_sputter;
#endif
};

static KOKKOS_INLINE_FUNCTION
struct dust_dE_cooling_context dust_dE_cooling_make_context_from_invariants(int i, double Tgas, struct particle_data *pp, struct gas_cell_data *cell,
                                                                            const struct dust_dE_cooling_cell_invariants &inv)
{
    struct dust_dE_cooling_context ctx;
    ctx.ir_abs_prefac   = inv.ir_abs_prefac;
    ctx.lambda_to_dErad = inv.lambda_to_dErad;
    double dust_absorption_nonIR = 0.0;
    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
        if(inv.abs_frac_nonIR[k] > 0.0) {
            double e_final = cell[i].Rad_E_gamma[k] + cell[i].Lambda_RadiativeCooling_toRHDBins[k] * inv.lambda_to_dErad;
            e_final = DMAX(0, e_final); // check against overshoot into negative values
            dust_absorption_nonIR += e_final * inv.abs_frac_nonIR[k];
        }
    }
    ctx.dust_absorption_nonIR = dust_absorption_nonIR;
    ctx.fac_emission = inv.fac_emission;
    ctx.Zfac         = inv.Zfac;
    ctx.de_IR_gas    = cell[i].Lambda_RadiativeCooling_toRHDBins[RT_FREQ_BIN_INFRARED] * inv.lambda_to_dErad;
    ctx.T_IR_0       = inv.T_IR_0;
    ctx.e_IR_0       = inv.e_IR_0;
#ifdef COOLING
    ctx.gdh_sputter  = 1.0;
    ctx.gdh_base_T_Z = gas_dust_heating_coeff_T_Z(i, Tgas, pp, &ctx.gdh_sputter);
#else
    (void)Tgas; (void)pp;
#endif
    return ctx;
}

static KOKKOS_INLINE_FUNCTION
struct dust_dE_cooling_context dust_dE_cooling_make_context(int i, double Tgas, struct particle_data *pp, struct gas_cell_data *cell)
{
    const struct dust_dE_cooling_cell_invariants inv = dust_dE_cooling_make_cell_invariants(i, pp, cell);
    return dust_dE_cooling_make_context_from_invariants(i, Tgas, pp, cell, inv);
}

static KOKKOS_INLINE_FUNCTION
double dust_dE_cooling_with_context(int i, double Tgas, double Tdust, double* Tdust_fixedpoint_1, double* Tdust_fixedpoint_2,
                                    struct particle_data *pp, struct gas_cell_data *cell, const struct dust_dE_cooling_context &ctx,
                                    double *T_IR_final_out = nullptr)
{
    const double fdust_ratio = return_dust_to_metals_ratio_vs_solar(i, Tdust, pp, cell);
    double alpha_gd = 0;
#ifdef COOLING
    {
        double fdust = fdust_ratio;
#if !defined(GALSF_ISMDUSTCHEM_MODEL)
        if(Tgas > 3.e5) {fdust *= ctx.gdh_sputter;}
#endif
        alpha_gd = ctx.gdh_base_T_Z * fdust;
    }
#endif
    double LambdaDust = alpha_gd * (Tgas-Tdust);
    double de_IR_dust = LambdaDust * ctx.lambda_to_dErad; // equates to *net* emission of radiation by dust (emission - absorption)
    double de_IR_gas = ctx.de_IR_gas; // net emission by gas

    double kappa_dust_emission = rt_kappa_dust_abs_with_fdust(Tdust, Tdust, ctx.Zfac, fdust_ratio);
    const double tdust2 = Tdust * Tdust;
    double dust_emission = ctx.fac_emission * kappa_dust_emission * (tdust2 * tdust2); // *total* dust emission

    double T_IR_0 = ctx.T_IR_0;
    double Tmax = DMAX(DMAX(Tgas, Tdust),T_IR_0), Tmin = DMIN(DMIN(Tgas,Tdust), T_IR_0);
    double e_IR_0 = ctx.e_IR_0;
    double e_IR_final = DMAX(e_IR_0 + de_IR_dust + de_IR_gas, 0);
    /* the photon-gas interchange operations change photon number differently (N_emitted - N_absorbed); the radiation temperature interpolates between regimes to prevent unphysical behavior in the strong-coupling limit */
    double T_IR_final = e_IR_final / (DMAX(e_IR_0/T_IR_0,0) + DMAX(de_IR_gas / Tgas,0) + DMAX(de_IR_dust / Tdust,0) + MIN_REAL_NUMBER); // the gas-phase IR component is emitted at Tgas
    T_IR_final = DMAX(Tmin, DMIN(T_IR_final, Tmax)); // limiters for edge-cases above //
#ifdef COOLING
    if(T_IR_final_out) {
        *T_IR_final_out = T_IR_final;
    } else {
        cell[i].Radiation_Temperature_CoolingWeighted = T_IR_final; // set whether or not dust is present: radiation-gas interactions (Compton, Kramers) also set the radiation temperature
    }
#else
    (void)T_IR_final_out;
#endif
    double dust_absorption = ctx.dust_absorption_nonIR;
    dust_absorption += e_IR_final * rt_kappa_dust_abs_with_fdust(Tdust, T_IR_final, ctx.Zfac, fdust_ratio) * ctx.ir_abs_prefac;
    double result = LambdaDust * ctx.lambda_to_dErad + dust_absorption - dust_emission;

    if(Tdust_fixedpoint_1) {
        double Tdust_fixed1_tmp = Tgas + (dust_absorption - dust_emission)/(alpha_gd*ctx.lambda_to_dErad + MIN_REAL_NUMBER); // the MIN_REAL_NUMBER in the denominator guards against a zero denominator
        *Tdust_fixedpoint_1 = DMAX(Tdust_fixed1_tmp, 0); // check against overshoot into negative values
    }
    if(Tdust_fixedpoint_2) {
        double Tdust_fixed2_tmp = sqrt(sqrt(DMAX(0,LambdaDust * ctx.lambda_to_dErad + dust_absorption)/(ctx.fac_emission * kappa_dust_emission + MIN_REAL_NUMBER)));
        *Tdust_fixedpoint_2 = DMAX(Tdust_fixed2_tmp, 0); // check against overshoot into negative values
    }
    return result;
}

KOKKOS_INLINE_FUNCTION
double dust_dE_cooling(int i, double Tgas, double Tdust, double* Tdust_fixedpoint_1, double* Tdust_fixedpoint_2, struct particle_data *pp, struct gas_cell_data *cell){
    const struct dust_dE_cooling_context ctx = dust_dE_cooling_make_context(i, Tgas, pp, cell);
    return dust_dE_cooling_with_context(i, Tgas, Tdust, Tdust_fixedpoint_1, Tdust_fixedpoint_2, pp, cell, ctx);
}

/* rt_ir_lambdadust — dust cooling rate solver for RT_INFRARED
 * (moved from radiation/rt_utilities.cc); shared SSOT body supporting precomputed
 * T-independent cell invariants hoisted across DoCooling trials. */
static KOKKOS_INLINE_FUNCTION
double rt_ir_lambdadust_impl(int i, double T, struct particle_data *pp, struct gas_cell_data *cell,
                             const struct dust_dE_cooling_cell_invariants *inv_opt)
{
    double Tdust, T_lower, T_upper, dE, dE1, dE2, dE_lower, dE_upper, dE_guess, dTdust_tol=1e-6;
    double Tdust_fixedpoint_1, Tdust_fixedpoint_2;
    double last_T_IR_final = cell[i].Radiation_Temperature;
    const struct dust_dE_cooling_context cool_ctx = inv_opt
        ? dust_dE_cooling_make_context_from_invariants(i, T, pp, cell, *inv_opt)
        : dust_dE_cooling_make_context(i, T, pp, cell);
    auto dust_dE_rootfn = [&](double dTdust) {
        const double Tdust_eval = DMIN(MAX_DUST_TEMP, DMAX(T + dTdust, MIN_REAL_NUMBER));
        return dust_dE_cooling_with_context(i, T, Tdust_eval, nullptr, nullptr, pp, cell, cool_ctx, &last_T_IR_final);
    };
    if((All.Time==0 )|| (!isfinite(cell[i].Dust_Temperature))) {Tdust=T;} else {Tdust = DMIN(MAX_DUST_TEMP, cell[i].Dust_Temperature);}

    {
        const double Tdust_eval0 = DMIN(MAX_DUST_TEMP, DMAX(Tdust, MIN_REAL_NUMBER));
        dE = dE_guess = dust_dE_cooling_with_context(i, T, Tdust_eval0, &Tdust_fixedpoint_1, &Tdust_fixedpoint_2, pp, cell, cool_ctx, &last_T_IR_final);
    }
    if(Tdust_fixedpoint_1 <= 0) {Tdust_fixedpoint_1 = T;} // this means overshot to <0 from dust-gas coupling term, so set to equilibrium with gas temp as a guess
    if(Tdust_fixedpoint_1 > MAX_DUST_TEMP) {Tdust_fixedpoint_1 = MAX_DUST_TEMP;} // cap the guess
    if(Tdust_fixedpoint_2 > MAX_DUST_TEMP) {Tdust_fixedpoint_2 = MAX_DUST_TEMP;} // cap the guess
    /* a guess capped at the ceiling is not a usable start: with no dust there its residual is near zero, and starting from it would sublimate a cell that has its own dusty equilibrium */
    if(Tdust_fixedpoint_1 > 0 && Tdust_fixedpoint_1 < MAX_DUST_TEMP) {dE1 = dust_dE_cooling_with_context(i, T, Tdust_fixedpoint_1, nullptr, nullptr, pp, cell, cool_ctx, &last_T_IR_final);} else {dE1 = MAX_REAL_NUMBER;}
    if(Tdust_fixedpoint_2 > 0 && Tdust_fixedpoint_2 < MAX_DUST_TEMP) {dE2 = dust_dE_cooling_with_context(i, T, Tdust_fixedpoint_2, nullptr, nullptr, pp, cell, cool_ctx, &last_T_IR_final);} else {dE2 = MAX_REAL_NUMBER;}

    double fixedpoint_error = DMIN(fabs(Tdust-Tdust_fixedpoint_2), fabs(Tdust-Tdust_fixedpoint_1))/Tdust; 
    if(fabs(dE1) < fabs(dE)){Tdust = Tdust_fixedpoint_1; dE=dE_guess=dE1;}
    if(fabs(dE2) < fabs(dE)){Tdust = Tdust_fixedpoint_2; dE=dE_guess=dE2;}
    
    int n_iter = 0;
    if(dE < 0) /* bracketing the dust temperature */
    {
        double scalefac = DMAX(0.9, 1-fixedpoint_error);
        T_upper = Tdust;
        dE_upper = dE_guess; 
        while(dE < 0) {
            T_upper = Tdust; dE_upper = dE;
            Tdust *= scalefac; 
            dE = dust_dE_rootfn(Tdust-T);
            if(dE==0){break;}
            scalefac *= 0.9; 
            n_iter++;
        }
        T_lower = Tdust, dE_lower = dE;
    } else {
        T_lower = Tdust, dE_lower = dE_guess;
        double scalefac = DMIN(1.1, 1+fixedpoint_error);
        while(dE > 0 && Tdust < MAX_DUST_TEMP) {
            T_lower = Tdust; dE_lower = dE; /* each step carries the previous point along as the near end of the bracket */
            Tdust *= scalefac; Tdust = DMIN(Tdust,MAX_DUST_TEMP);
            dE = dust_dE_rootfn(Tdust-T); 
            if(dE==0){break;}
            scalefac = DMIN(1.25, scalefac*1.1); /* capped acceleration: an uncapped climb can step across both roots of a two-root residual (sublimation) and land at the ceiling */
            n_iter++;
        }
        T_upper = Tdust, dE_upper = dE;
    }     
    if(T_upper>=MAX_DUST_TEMP && dE_upper > 0) {
#ifdef COOLING
        cell[i].Radiation_Temperature_CoolingWeighted = last_T_IR_final;
#endif
        cell[i].Dust_Temperature = MAX_DUST_TEMP;
        return 0;
    }

    if(dE_lower * dE_upper > 0) {PRINT_WARNING("Failed to bracket Tdust solution for ID=%lld T=%g T_lower=%g T_upper=%g dE_lower=%g dE_upper=%g\n", (long long)(long long)i /* particle index */, T, T_lower,T_upper, dE_lower, dE_upper);}

    if(dE!=0){ // root-solve for Tdust
        double rel_tol = dTdust_tol * DMIN(1., T_lower / DMAX(fabs(T_lower-T), fabs(T_upper-T))); /* solved in Tdust-T: in hot gas |T-Tdust| >> Tdust, and a tolerance relative to it alone leaves Tdust itself unresolved */
        const double dT_min = DMIN(DMIN(T_lower - T, T_upper - T), -T + DMIN(1e-6 * T, 0.5 * T_lower));
        const double dT_max = DMAX(DMAX(T_lower - T, T_upper - T), MAX_DUST_TEMP - T);
        BrentRootfindResult rfr = brent_rootfind(dust_dE_rootfn, T_lower-T, T_upper-T, dE_lower, dE_upper, rel_tol, 1.e-12*T, MAXITER, dT_min, dT_max); /* the absolute tolerance, on the temperature scale, ends the solve when the root is at Tdust = T, where a relative one is zero */
        if(rfr.fatal || gizmo_gpu_device_has_error()) {
#ifdef COOLING
            cell[i].Radiation_Temperature_CoolingWeighted = last_T_IR_final;
#endif
            return 0;
        }
        if(rfr.iter > MAXITER) {
            PRINT_WARNING("rt_ir_lambdadust: Tdust rootfind hit MAXITER=%d for i=%d T=%g T_lower=%g T_upper=%g best_dT=%g",
                          MAXITER, i, T, T_lower, T_upper, rfr.x);
        }
        if(isfinite(rfr.x)) { Tdust = DMIN(MAX_DUST_TEMP, DMAX(rfr.x + T, MIN_REAL_NUMBER)); }
    }
    double LambdaDust = 0;
#ifdef COOLING
    {
        double fdust = return_dust_to_metals_ratio_vs_solar(i, Tdust, pp, cell);
#if !defined(GALSF_ISMDUSTCHEM_MODEL)
        if(T > 3.e5) {fdust *= cool_ctx.gdh_sputter;}
#endif
        LambdaDust = (cool_ctx.gdh_base_T_Z * fdust) * (T - Tdust);
    }
    /* Commit Radiation_Temperature_CoolingWeighted once from the exact accepted
     * (T, Tdust, LambdaDust) rather than writing CellP on every inner Brent trial. */
    {
        const double de_IR_dust_f = LambdaDust * cool_ctx.lambda_to_dErad;
        const double Tmax_f = DMAX(DMAX(T, Tdust), cool_ctx.T_IR_0);
        const double Tmin_f = DMIN(DMIN(T, Tdust), cool_ctx.T_IR_0);
        const double e_IR_final_f = DMAX(cool_ctx.e_IR_0 + de_IR_dust_f + cool_ctx.de_IR_gas, 0.0);
        double T_IR_final_f = e_IR_final_f /
            (DMAX(cool_ctx.e_IR_0 / cool_ctx.T_IR_0, 0.0) + DMAX(cool_ctx.de_IR_gas / T, 0.0) +
             DMAX(de_IR_dust_f / Tdust, 0.0) + MIN_REAL_NUMBER);
        T_IR_final_f = DMAX(Tmin_f, DMIN(T_IR_final_f, Tmax_f));
        cell[i].Radiation_Temperature_CoolingWeighted = T_IR_final_f;
    }
#endif
    cell[i].Lambda_RadiativeCooling_toRHDBins[RT_FREQ_BIN_INFRARED] += LambdaDust;
    cell[i].Dust_Temperature = Tdust;
    return LambdaDust;
}

KOKKOS_INLINE_FUNCTION
double rt_ir_lambdadust(int i, double T, struct particle_data *pp, struct gas_cell_data *cell)
{
    return rt_ir_lambdadust_impl(i, T, pp, cell, nullptr);
}
#endif /* RT_INFRARED */


/* ========================================================================
 * slab_averaging_function — (1 - exp(-x))/x, smooth fit valid all x.
 * Used by hydro_toplevel.cc + rt_update_driftkick + cooling. Pure function.
 * ======================================================================== */
KOKKOS_INLINE_FUNCTION
double slab_averaging_function(double x)
{
    /* this fitting function is accurate to ~0.1% at all x, and extrapolates to the correct limits without the pathological behaviors of (1-exp(-x))/x for very small/large x */
    return (1.00000000000 + x*(0.21772719088733913 + x*(0.047076512011644776 + x*0.005068307557496351))) /
           (1.00000000000 + x*(0.71772719088733920 + x*(0.239273440788647680 + x*(0.046750496137263675 + x*0.005068307557496351))));
}


/* ========================================================================
 * check_if_absorbed_photons_can_be_reemitted_into_same_band — compile-time
 * gate per band controlling whether RP can exceed absorbed photon momentum.
 * Pure function. Independent of RADTRANSFER (called from hydro/cooling
 * paths outside the RADTRANSFER guard).
 * ======================================================================== */
KOKKOS_INLINE_FUNCTION
int check_if_absorbed_photons_can_be_reemitted_into_same_band(int kfreq)
{
    int checker = 0; // default to no, but this isn't always true
#if defined(GALSF_FB_FIRE_RT_LONGRANGE)
    if(kfreq==RT_FREQ_BIN_FIRE_IR) {checker=1;} // skip
#endif
#if defined(RT_FREEFREE)
    if(kfreq==RT_FREQ_BIN_FREEFREE) {checker=1;} // skip
#endif
#if defined(RT_GENERIC_USER_FREQ)
    if(kfreq==RT_FREQ_BIN_GENERIC_USER_FREQ) {checker=1;} // skip
#endif
#if defined(RT_INFRARED)
    if(kfreq==RT_FREQ_BIN_INFRARED) {checker=1;} // skip
#endif
    return checker;
}


#ifdef RADTRANSFER
/* ========================================================================
 * rt_eddington_update_calculation — compute the Eddington tensor under
 * whichever closure is active (M1, FLD, or default isotropic). OTVET path
 * returns immediately because that closure is built elsewhere (gravity).
 * ======================================================================== */
KOKKOS_INLINE_FUNCTION
void rt_eddington_update_calculation(int j, struct particle_data *pp, struct gas_cell_data *cell)
{
#ifdef CBE_INTEGRATOR_RADIATION
    (void)j; (void)pp; (void)cell; return;
#endif
#ifdef RT_OTVET
    return; /* eddington tensor is calculated elsewhere [in the gravity subroutine]: don't mess with it here! */
#endif
#if defined(RT_M1) && !defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
    /* calculate the eddington tensor with the M1 closure */
    int k_freq, k; double fmag_j, V_j_inv = cell[j].Density / pp[j].Mass; Vec3<double> n_flux_j;
    for(k_freq=0;k_freq<N_RT_FREQ_BINS;k_freq++)
    {
        n_flux_j = {};
        Vec3<double> flux_vol = cell[j].Rad_Flux[k_freq] * V_j_inv;
        fmag_j = flux_vol.norm_sq();
        if(fmag_j <= 0) {fmag_j=0;} else {fmag_j=sqrt(fmag_j); n_flux_j = flux_vol/fmag_j;}
        double f_chifac = fmag_j / (MIN_REAL_NUMBER + C_LIGHT_CODE_REDUCED * cell[j].Rad_E_gamma[k_freq] * V_j_inv);
        if(f_chifac < 0) {f_chifac=0;}
        if(fmag_j <= 0) {f_chifac = 0;}
        // restrict values of f_chifac to physical range.
        double f_min = 0.01, f_max = 0.9999;
        if(f_chifac < f_min) {f_chifac = f_min;}
        if(f_chifac > f_max) {f_chifac = f_max;}
        double chi_j = (3.+4.*f_chifac*f_chifac) / (5. + 2.*sqrt(4. - 3.*f_chifac*f_chifac));
        double chifac_iso_j = 0.5 * (1.-chi_j);
        double chifac_n_j = 0.5 * (3.*chi_j-1.);
        for(k=0;k<3;k++) for(int k2=k;k2<3;k2++) {cell[j].ET[k_freq][k][k2] = chifac_n_j * n_flux_j[k]*n_flux_j[k2];}
        cell[j].ET[k_freq][0][0] += chifac_iso_j; cell[j].ET[k_freq][1][1] += chifac_iso_j; cell[j].ET[k_freq][2][2] += chifac_iso_j;
    }
    return;
#endif
#ifdef RT_FLUXLIMITEDDIFFUSION
    /* always assume the isotropic eddington tensor */
    int k_freq; for(k_freq=0;k_freq<N_RT_FREQ_BINS;k_freq++) {cell[j].ET[k_freq].set_isotropic(1./3.);}
    return;
#endif

    /* if nothing is set, default to guess the isotropic eddington tensor */
    {int k_freq; for(k_freq=0;k_freq<N_RT_FREQ_BINS;k_freq++) {cell[j].ET[k_freq].set_isotropic(1./3.);}}
    return;
}
#endif /* RADTRANSFER */


#if defined(RT_ISRF_BACKGROUND) && defined(RADTRANSFER)
/* ========================================================================
 * get_background_isrf_urad — ISRF energy density per band, code units.
 * Reads All.RadiationBackgroundRedshift, All.InterstellarRadiationFieldStrength.
 * ======================================================================== */
KOKKOS_INLINE_FUNCTION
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


/* ========================================================================
 * background_isrf_cmb_Teff — energy-weighted effective temperature of the
 * background ISRF+CMB sum (for the lumped IR band).
 * ======================================================================== */
KOKKOS_INLINE_FUNCTION
double background_isrf_cmb_Teff(void){
    // Returns the energy-weighted effective temperature of the background ISRF that has equivalent average photon energy to the sum of the ISRF and CMB
    // Necessary because current IR band treatment lumps both radiation fields together
    double urad_ISRF_CGS_eV = All.InterstellarRadiationFieldStrength * 0.39, Trad_ISRF = 100.;
#ifdef RT_INFRARED
    Trad_ISRF = DMIN(All.InitRadiationTemp, 100.);
#endif
    double fac_TCMB= 1.+All.RadiationBackgroundRedshift, fac_uCMB = pow(fac_TCMB,4);
    double urad_CMB_CGS_eV = fac_uCMB * 0.262, Trad_CMB = 2.73 * fac_TCMB;
    return (urad_ISRF_CGS_eV * Trad_ISRF + urad_CMB_CGS_eV * Trad_CMB) / (urad_ISRF_CGS_eV + urad_CMB_CGS_eV); // weighting by SED energy
}


/* ========================================================================
 * rt_apply_boundary_conditions — at outer 10% of box, clamp Rad_E_gamma and
 * (IR) Radiation/Dust temperatures to the background ISRF+CMB.
 * Calls get_background_isrf_urad + background_isrf_cmb_Teff above.
 * ======================================================================== */
KOKKOS_INLINE_FUNCTION
void rt_apply_boundary_conditions(int i, struct particle_data *pp, struct gas_cell_data *cell)
{
    double urad[N_RT_FREQ_BINS]; int k, k_dir;
    get_background_isrf_urad(i, urad);
    // if we are within 10% of the box length of the edge:
    if(DMAX(DMAX(pp[i].Pos[0],pp[i].Pos[1]),pp[i].Pos[2]) > 0.9*All.BoxSize || DMIN(DMIN(pp[i].Pos[0],pp[i].Pos[1]),pp[i].Pos[2]) < 0.1*All.BoxSize)
    {
        for(k = 0; k < N_RT_FREQ_BINS; k++)
        {
            cell[i].Rad_E_gamma[k] = urad[k] * cell[i].Mass/(cell[i].Density * All.cf_a3inv);
#ifdef RT_EVOLVE_INTENSITIES
            {int k_q; for(k_q=0;k_q<N_RT_INTENSITY_BINS;k_q++) {cell[i].Rad_Intensity[k][k_q] = cell[i].Rad_Intensity_Pred[k][k_q] = cell[i].Rad_E_gamma[k]/(4.*M_PI);}} // isotropic background field
#endif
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
#endif /* RT_ISRF_BACKGROUND && RADTRANSFER */


#ifdef RADTRANSFER
#if defined(CBE_INTEGRATOR_RADIATION) && defined(RT_INFRARED)
KOKKOS_INLINE_FUNCTION
static double cbe_rad_ir_reemit(double row[9], double old_s, double s_flux, double dt,
                               const CbeRadMaterialFactors &f, double emit_s,
                               double absorbed, double gas_fraction, double tdust, double &new_s)
{
    const double gas_heat=absorbed*gas_fraction, reemit=absorbed-gas_heat;
    cbe_rad_add_isotropic_energy(row,reemit);
    new_s=DMAX(0.0,old_s*f.transmission+(dt*s_flux+emit_s)*f.slab)+reemit/tdust;
    return gas_heat;
}
#endif

#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
KOKKOS_INLINE_FUNCTION
static void cbe_rad_publish_bridge(int i, struct particle_data *pp, struct gas_cell_data *cell)
{
    (void)pp;
    for(int kf=0;kf<N_RT_FREQ_BINS;kf++) {
        double q[9]={0},qp[9]={0};
        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++) {
            q[km]+=cell[i].CBE_Rad_moments[kf][kb][km]; qp[km]+=cell[i].CBE_Rad_moments_pred[kf][kb][km];
        }
        cell[i].Rad_E_gamma[kf]=q[0]; cell[i].Rad_E_gamma_Pred[kf]=qp[0];
        for(int kd=0;kd<3;kd++) { cell[i].Rad_Flux[kf][kd]=C_LIGHT_CODE_REDUCED*q[1+kd]; cell[i].Rad_Flux_Pred[kf][kd]=C_LIGHT_CODE_REDUCED*qp[1+kd]; }
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
        cell[i].Rad_E_gamma[kf]+=cell[i].CBE_Rad_PacketBridge[kf][0];
        cell[i].Rad_E_gamma_Pred[kf]+=cell[i].CBE_Rad_PacketBridge[kf][0];
        for(int kd=0;kd<3;kd++) {
            cell[i].Rad_Flux[kf][kd]+=cell[i].CBE_Rad_PacketBridge[kf][kd+1];
            cell[i].Rad_Flux_Pred[kf][kd]+=cell[i].CBE_Rad_PacketBridge[kf][kd+1];
        }
#endif
        if(q[0]>0) {
            cell[i].ET[kf][0][0]=q[4]/q[0]; cell[i].ET[kf][1][1]=q[5]/q[0]; cell[i].ET[kf][2][2]=1-cell[i].ET[kf][0][0]-cell[i].ET[kf][1][1];
            cell[i].ET[kf][0][1]=cell[i].ET[kf][1][0]=q[6]/q[0]; cell[i].ET[kf][0][2]=cell[i].ET[kf][2][0]=q[7]/q[0]; cell[i].ET[kf][1][2]=cell[i].ET[kf][2][1]=q[8]/q[0];
        } else {
            for(int a=0;a<3;a++) for(int b=0;b<3;b++) cell[i].ET[kf][a][b]=(a==b)/3.0;
        }
    }
#ifdef RT_INFRARED
    double E=0,S=0; for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) { E+=cell[i].CBE_Rad_moments[RT_FREQ_BIN_INFRARED][kb][0]; S+=cell[i].CBE_Rad_IR_S[kb]; }
    if(S>0) cell[i].Radiation_Temperature=E/S;
#endif
}

KOKKOS_INLINE_FUNCTION
static void cbe_rad_apply_redshift(int i, double a_beg, double a_end, int mode,
                                   struct particle_data *pp, struct gas_cell_data *cell)
{
    if(!(a_beg>0) || !(a_end>0) || a_beg==a_end) return;
    const double redshift=a_beg/a_end;
    for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++) {
        if(mode==0) cell[i].CBE_Rad_moments[kf][kb][km]*=redshift;
        else cell[i].CBE_Rad_moments_pred[kf][kb][km]*=redshift;
    }
    cbe_rad_publish_bridge(i,pp,cell);
}

KOKKOS_INLINE_FUNCTION
static void cbe_rad_absorb_external_delta(int i, int kf, double dE, double T_em,
                                          struct particle_data *pp, struct gas_cell_data *cell)
{
    if(dE>=0) {
        int kb=0; double emin=cell[i].CBE_Rad_moments[kf][0][0];
        for(int b=1;b<CBE_INTEGRATOR_NBASIS;b++) if(cell[i].CBE_Rad_moments[kf][b][0]<emin) { emin=cell[i].CBE_Rad_moments[kf][b][0]; kb=b; }
        cell[i].CBE_Rad_moments[kf][kb][0]+=dE; cell[i].CBE_Rad_moments[kf][kb][4]+=dE/3; cell[i].CBE_Rad_moments[kf][kb][5]+=dE/3;
#ifdef RT_INFRARED
        if(kf==RT_FREQ_BIN_INFRARED && T_em>0) cell[i].CBE_Rad_IR_S[kb]+=dE/T_em;
#endif
    } else {
        double E=0; for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) E+=cell[i].CBE_Rad_moments[kf][kb][0];
        const double f=(E>0)?DMAX(0.0,1+dE/E):0;
        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
            for(int km=0;km<9;km++) cell[i].CBE_Rad_moments[kf][kb][km]*=f;
#ifdef RT_INFRARED
            if(kf==RT_FREQ_BIN_INFRARED) cell[i].CBE_Rad_IR_S[kb]*=f;
#endif
        }
    }
    for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
        double row[9]; for(int km=0;km<9;km++) row[km]=cell[i].CBE_Rad_moments[kf][kb][km]; cbe_rad_repair_row(row);
        for(int km=0;km<9;km++) cell[i].CBE_Rad_moments[kf][kb][km]=cell[i].CBE_Rad_moments_pred[kf][kb][km]=row[km];
#ifdef RT_INFRARED
        if(kf==RT_FREQ_BIN_INFRARED) cell[i].CBE_Rad_IR_S_pred[kb]=cell[i].CBE_Rad_IR_S[kb];
#endif
    }
    cbe_rad_publish_bridge(i,pp,cell);
}

KOKKOS_INLINE_FUNCTION
static void cbe_rad_material_update(int i, double dt, int mode, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(!(dt>0) || !(pp[i].Mass>0)) { cbe_rad_publish_bridge(i,pp,cell); return; }
    const double rho=cell[i].Density*All.cf_a3inv;
    double dM_rad[3]={0},vel0[3],vel1[3];
    double donation[N_RT_FREQ_BINS]={0};
    for(int kf=0;kf<N_RT_FREQ_BINS;kf++) {
#ifdef RT_INFRARED
        if(kf==RT_FREQ_BIN_INFRARED) continue;
#endif
        const double fabsorb=rt_absorb_frac_albedo(i,kf,pp,cell);
        const double chi_a=rho*cell[i].Rad_Kappa[kf]*fabsorb;
        const double chi_s=rho*cell[i].Rad_Kappa[kf]*(1-fabsorb);
        const double vmat[3]={cell[i].VelPred[0]/All.cf_atime,cell[i].VelPred[1]/All.cf_atime,cell[i].VelPred[2]/All.cf_atime};
        const auto factors=cbe_rad_material_factors(dt,chi_a,chi_s);
        const int donation_bin=rt_get_donation_target_bin(kf);
        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
            double row[9];
            for(int km=0;km<9;km++) row[km]=(mode==0)?cell[i].CBE_Rad_moments[kf][kb][km]:cell[i].CBE_Rad_moments_pred[kf][kb][km];
            double absorbed,dMrow[3];
            const double emit=(kb==0)?DMAX(0.0,cell[i].Rad_Je[kf]*dt):0;
            cbe_rad_material_row_operator(row,cell[i].CBE_Rad_moments_dt[kf][kb],dt,factors,vmat,emit,absorbed,dMrow);
            if(donation_bin>=0) donation[donation_bin]+=absorbed;
            for(int kd=0;kd<3;kd++) dM_rad[kd]+=dMrow[kd];
            for(int km=0;km<9;km++) { if(mode==0) cell[i].CBE_Rad_moments[kf][kb][km]=row[km]; else cell[i].CBE_Rad_moments_pred[kf][kb][km]=row[km]; }
        }
        double Eband=0; for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) Eband+=(mode==0)?cell[i].CBE_Rad_moments[kf][kb][0]:cell[i].CBE_Rad_moments_pred[kf][kb][0];
        if(mode==0) cell[i].Rad_E_gamma[kf]=Eband; else cell[i].Rad_E_gamma_Pred[kf]=Eband;
    }
#ifdef RT_INFRARED
    {
        const int kf=RT_FREQ_BIN_INFRARED;
        double e_old=0,s_old=0;
        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
            e_old+=(mode==0)?cell[i].CBE_Rad_moments[kf][kb][0]:cell[i].CBE_Rad_moments_pred[kf][kb][0];
            s_old+=(mode==0)?cell[i].CBE_Rad_IR_S[kb]:cell[i].CBE_Rad_IR_S_pred[kb];
        }
        const double tmin=get_min_allowed_dustIRrad_temperature();
        const double trad=DMAX((s_old>0)?e_old/s_old:(double)cell[i].Radiation_Temperature,tmin);
        cell[i].Radiation_Temperature=trad;
#ifdef COOLING
        const double tgas=cell[i].temperature();
        if(mode==0) {
            const double absorbed_rate=donation[kf]/dt+rt_absorption_rate(i,kf,pp,cell)*e_old;
            cell[i].Dust_Temperature=rt_eqm_dust_temp(i,tgas,absorbed_rate*(rho/cell[i].Mass)*C_LIGHT_CODE/C_LIGHT_CODE_REDUCED,pp,cell);
        }
#else
        const double tgas=cell[i].Dust_Temperature;
#endif
        const double tdust=DMAX(tmin,cell[i].Dust_Temperature);
        cell[i].Dust_Temperature=tdust;
        double gas_abs=0,absorption_rate;
#ifndef RT_OPACITY_FROM_EXPLICIT_GRAINS
        absorption_rate=rt_ir_eval_clamped_absorption_rate(i,pp,cell,nullptr,&gas_abs,nullptr,nullptr);
#else
        absorption_rate=rt_absorption_rate(i,kf,pp,cell);
#ifdef COOLING
        gas_abs=rt_kappa_adaptive_IR_band(i,tdust,trad,-1,-1,pp,cell);
#endif
#endif
        const double chi_a=absorption_rate/C_LIGHT_CODE_REDUCED;
        const double chi_s=rho*cell[i].Rad_Kappa[kf]*(1-rt_absorb_frac_albedo(i,kf,pp,cell));
        const auto factors=cbe_rad_material_factors(dt,chi_a,chi_s);
#ifdef COOLING
        const double gas_fraction=DMAX(0.0,DMIN(1.0,rho*gas_abs/(chi_a+MIN_REAL_NUMBER)));
#else
        const double gas_fraction=0;
#endif
        const double source_energy=DMAX(0.0,cell[i].Rad_Je[kf]*dt);
        const double vmat[3]={cell[i].VelPred[0]/All.cf_atime,cell[i].VelPred[1]/All.cf_atime,cell[i].VelPred[2]/All.cf_atime};
        double gas_heat=0;
        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
            auto &moments=(mode==0)?cell[i].CBE_Rad_moments[kf][kb]:cell[i].CBE_Rad_moments_pred[kf][kb];
            auto &s=(mode==0)?cell[i].CBE_Rad_IR_S[kb]:cell[i].CBE_Rad_IR_S_pred[kb];
            const double emit=(kb==0)?source_energy+donation[kf]:0;
            const double emit_s=(kb==0)?source_energy/DMAX(trad,tgas)+donation[kf]/tdust:0;
            double row[9],absorbed,dm[3],new_s;
            for(int km=0;km<9;km++) row[km]=moments[km];
            cbe_rad_material_row_operator(row,cell[i].CBE_Rad_moments_dt[kf][kb],dt,factors,vmat,emit,absorbed,dm);
            gas_heat+=cbe_rad_ir_reemit(row,s,cell[i].CBE_Rad_IR_S_dt[kb],dt,factors,emit_s,absorbed,gas_fraction,tdust,new_s);
            s=new_s;
            for(int km=0;km<9;km++) moments[km]=row[km];
            for(int kd=0;kd<3;kd++) dM_rad[kd]+=dm[kd];
        }
#ifdef COOLING
        if(mode==0 && gas_heat>0) {
#ifdef COOLING_OPERATOR_SPLIT
            cell[i].InternalEnergy+=gas_heat/cell[i].Mass;
#else
            if(cell[i].CoolingIsOperatorSplitThisTimestep) cell[i].InternalEnergy+=gas_heat/cell[i].Mass;
            else cell[i].InternalEnergy_FromIR_Pending+=gas_heat/cell[i].Mass;
#endif
        }
#endif
    }
#endif
    for(int kf=0;kf<N_RT_FREQ_BINS;kf++) if(donation[kf]>0) {
#ifdef RT_INFRARED
        if(kf==RT_FREQ_BIN_INFRARED) continue;
#endif
        if(mode==0) { cell[i].CBE_Rad_moments[kf][0][0]+=donation[kf]; cell[i].CBE_Rad_moments[kf][0][4]+=donation[kf]/3; cell[i].CBE_Rad_moments[kf][0][5]+=donation[kf]/3; }
        else { cell[i].CBE_Rad_moments_pred[kf][0][0]+=donation[kf]; cell[i].CBE_Rad_moments_pred[kf][0][4]+=donation[kf]/3; cell[i].CBE_Rad_moments_pred[kf][0][5]+=donation[kf]/3; }
    }
#if !defined(FREEZE_HYDRO) && !defined(RT_DISABLE_RAD_PRESSURE)
    for(int kd=0;kd<3;kd++) vel0[kd]=(mode==0)?pp[i].Vel[kd]:cell[i].VelPred[kd];
    for(int kd=0;kd<3;kd++) {
        const double impulse_can=-All.cf_atime*dM_rad[kd]/C_LIGHT_CODE_REDUCED;
        vel1[kd]=vel0[kd]+impulse_can/pp[i].Mass;
        if(mode==0) { pp[i].Vel[kd]+=impulse_can/pp[i].Mass; pp[i].dp[kd]+=impulse_can; }
        cell[i].VelPred[kd]=vel1[kd];
    }
#endif
    cbe_rad_publish_bridge(i,pp,cell);
}
#endif
/***********************************************************************************************************/
static KOKKOS_INLINE_FUNCTION
void rt_update_driftkick_impl(int i, double dt_entr, int mode, struct particle_data *pp, struct gas_cell_data *cell, double *ir_kappa_out)
{
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH) && !defined(CBE_INTEGRATOR_ON_GAS_MESH)
    if(pp[i].Type==0) {
#ifdef RT_INFRARED
        if(ir_kappa_out) {*ir_kappa_out = rt_kappa(i, RT_FREQ_BIN_INFRARED, pp, cell);}
#endif
        return; /* packet-only radiation: gas is updated only by the conservative packet return */
    }
#endif
#ifdef HYDRO_MULTIFLUID_DM
    if(pp[i].FluidType == FLUID_DM) {
#ifdef RT_INFRARED
        if(ir_kappa_out) {*ir_kappa_out = rt_kappa(i, RT_FREQ_BIN_INFRARED, pp, cell);}
#endif
        return; /* the dark fluid neither absorbs nor emits baryonic radiation */
    }
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
    cbe_rad_material_update(i,dt_entr,mode,pp,cell);
#ifdef RT_INFRARED
    if(ir_kappa_out) {*ir_kappa_out = rt_kappa(i, RT_FREQ_BIN_INFRARED, pp, cell);}
#endif
    return;
#endif
#if defined(RT_EVOLVE_ENERGY) || defined(RT_EVOLVE_INTENSITIES)
    int kf, k_tmp; double total_erad_emission_minus_absorption = 0;
#if defined(RT_EVOLVE_INTENSITIES) && defined(RT_RAD_PRESSURE_FORCES)
    Vec3<double> p_absorbed = {}; // momentum of the photons absorbed below, summed over bands and angle bins
#endif
#if defined(RT_EVOLVE_INTENSITIES)
    for(kf=0;kf<N_RT_FREQ_BINS;kf++) {cell[i].Rad_E_gamma[kf]=0; for(k_tmp=0;k_tmp<N_RT_INTENSITY_BINS;k_tmp++) {cell[i].Rad_E_gamma[kf]+=RT_INTENSITY_BINS_DOMEGA*cell[i].Rad_Intensity[kf][k_tmp];}}
    double de_emission_minus_absorption_saved[N_RT_FREQ_BINS][N_RT_INTENSITY_BINS]; // save this for use below
#endif
#ifdef RT_INFRARED
    double E_abs_tot_toIR = 0;/* energy absorbed in other bands is transfered to IR, by default: track it here */
    double vol_inv_phys=(cell[i].Density*All.cf_a3inv/cell[i].Mass);
#if !defined(COOLING) // if cooling is active, don't reset this here, because it needs to include the gas coupling term which will be self-consistently calculated there
    double Rad_E_gamma_tot = 0; // dust temperature defined by total radiation energy density //
    {int j; for(j=0;j<N_RT_FREQ_BINS;j++) {Rad_E_gamma_tot += cell[i].Rad_E_gamma[j];}}
    double a_rad_inverse=C_LIGHT_CGS/(4.*5.67e-5), u_gamma = Rad_E_gamma_tot * vol_inv_phys * UNIT_PRESSURE_IN_CGS; // photon energy density in CGS //
    double Dust_Temperature_4 = u_gamma * a_rad_inverse; // estimated effective temperature of local rad field in equilibrium with dust emission. note that for our definitions, rad energy density has its 'normal' value independent of RSOL, so Tdust should as well; emission -and- absorption are both lower by a factor of RSOL, but these cancel in the Tdust4 here //
    cell[i].Dust_Temperature = sqrt(sqrt(Dust_Temperature_4)); // just set this to the local radiation equilibrium temperature
#endif
    double T_min = get_min_allowed_dustIRrad_temperature();
    if(cell[i].Dust_Temperature <= T_min) {cell[i].Dust_Temperature = T_min;} // dust temperature shouldn't be below CMB
    double IRBand_opacity_fraction_from_gas_absorption = 0; // needed below to know what fraction is immediately re-radiated or not
    double T_gas = cell[i].Dust_Temperature;
#ifdef COOLING
    T_gas = cell[i].temperature();
#endif
#if !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
    /* Cell-invariant IR gas opacity state + Trad/fdust caches shared across non-IR dust bands,
     * IR pre/post-advection absorption, post-Tdust opacity fraction, and optional final Rad_Kappa[IR].
     * Snapshot InternalEnergy/InternalEnergyPred at init so any subsequent heating (COOLING_OPERATOR_SPLIT,
     * FLD pressure work, intensity work) invalidates the cached H- ionization state. */
    struct rt_ir_gas_cell_state ir_gas_st;
    int ir_gas_st_ready = 0;
    double ir_gas_u0 = 0.0, ir_gas_up0 = 0.0;
    struct rt_ir_trad_gas_cache ir_trad_tc;
    ir_trad_tc.Trad_eval = -1.0;
    ir_trad_tc.have_k_electron = 0;
    ir_trad_tc.k_electron = 0.0;
    double ir_fdust_T = -1.0, ir_fdust_val = 0.0;
    auto eval_fdust_cached = [&](double td) -> double {
        if(td != ir_fdust_T) {ir_fdust_val = return_dust_to_metals_ratio_vs_solar(i, td, pp, cell); ir_fdust_T = td;}
        return ir_fdust_val;
    };
    double ir_last_ktot = 0.0, ir_last_tdust = -1.0, ir_last_trad = -1.0;
#if defined(COOLING) && !defined(CHIMES)
    double ir_gas_ne0 = 0.0;
#endif
#if defined(COOLING) && defined(RT_CHEM_PHOTOION)
    double ir_gas_hi0 = 0.0, ir_gas_hii0 = 0.0;
#endif
#if defined(COOL_MOLECFRAC_NONEQM)
    double ir_gas_fmol0 = 0.0;
#endif
    auto ensure_ir_gas_state_fresh = [&]() -> bool {
        bool stale = !ir_gas_st_ready
                  || (double)cell[i].InternalEnergy != ir_gas_u0
                  || (double)cell[i].InternalEnergyPred != ir_gas_up0;
#if defined(COOLING) && !defined(CHIMES)
        if(!stale && (double)cell[i].Ne != ir_gas_ne0) {stale = true;}
#endif
#if defined(COOLING) && defined(RT_CHEM_PHOTOION)
        if(!stale && ((double)cell[i].HI != ir_gas_hi0 || (double)cell[i].HII != ir_gas_hii0)) {stale = true;}
#endif
#if defined(COOL_MOLECFRAC_NONEQM)
        if(!stale && (double)cell[i].MolecularMassFraction != ir_gas_fmol0) {stale = true;}
#endif
        if(stale) {
            rt_ir_gas_cell_state_init(i, pp, cell, &ir_gas_st);
            ir_gas_st_ready = 1;
            ir_gas_u0 = (double)cell[i].InternalEnergy;
            ir_gas_up0 = (double)cell[i].InternalEnergyPred;
#if defined(COOLING) && !defined(CHIMES)
            ir_gas_ne0 = (double)cell[i].Ne;
#endif
#if defined(COOLING) && defined(RT_CHEM_PHOTOION)
            ir_gas_hi0 = (double)cell[i].HI;
            ir_gas_hii0 = (double)cell[i].HII;
#endif
#if defined(COOL_MOLECFRAC_NONEQM)
            ir_gas_fmol0 = (double)cell[i].MolecularMassFraction;
#endif
            ir_trad_tc.Trad_eval = -1.0;
            ir_last_tdust = -1.0;
            ir_last_trad = -1.0;
            return true;
        }
        return false;
    };
    const double nonir_Zfac =
#ifdef METALS
        (i >= 0) ? (pp[i].Metallicity[0] / All.SolarAbundances[0]) : 1.0;
#else
        1.0;
#endif
    const double nonir_kappa_HHe =
#if defined(COOLING) && !defined(CHIMES)
        ((i >= 0) && (pp[i].Type == 0)) ? (0.02 + 0.35 * cell[i].Ne) : 0.35;
#else
        0.35;
#endif
    (void)nonir_Zfac; (void)nonir_kappa_HHe;
#endif
#endif

    for(k_tmp=0; k_tmp<N_RT_FREQ_BINS; k_tmp++)
    {
        kf = k_tmp; // band evaluated on this pass; swapped just below if IR is not the final bin
#ifdef RT_INFRARED
        /* IR must be evaluated last, after absorption from the other bands has been summed
           into E_abs_tot_toIR. IR is the final bin in every band layout the code currently
           builds, so this swap does nothing today; it keeps the ordering correct if a future
           layout puts another band after it. Exchange the positions of IR and the last bin. */
        if(RT_FREQ_BIN_INFRARED < N_RT_FREQ_BINS-1) {
            if(kf == RT_FREQ_BIN_INFRARED) {kf = N_RT_FREQ_BINS-1;}
            else if(kf == N_RT_FREQ_BINS-1) {kf = RT_FREQ_BIN_INFRARED;}
        }
#endif
#if defined(RT_EVOLVE_INTENSITIES)
#ifdef RT_INFRARED
        double de_IR_reemit = 0; // IR re-emitted by dust over the angle loop below
#endif
        int k_angle; for(k_angle=0;k_angle<N_RT_INTENSITY_BINS;k_angle++)
#endif
        {
            double e0, dt_e_gamma_band=0, total_de_dt=0, a0_abs = 0;
#if defined(RT_INFRARED) && !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
            double ir_ktot = 0, ir_kgas_abs = 0, ir_tdust_eval = 0, ir_trad_eval = 0;
            if(kf == RT_FREQ_BIN_INFRARED) {
                ensure_ir_gas_state_fresh();
                rt_ir_clamp_cell_temps(i, cell, &ir_tdust_eval, &ir_trad_eval);
                const double fd0 = eval_fdust_cached(ir_tdust_eval);
                double kd_tot = 0, kd_abs = 0, kg_tot = 0, kg_abs = 0;
                rt_kappa_adaptive_IR_from_cache(ir_tdust_eval, ir_trad_eval, fd0, 1, 1,
                                                ir_gas_st, &ir_trad_tc, &kd_tot, &kd_abs, &kg_tot, &kg_abs);
                ir_ktot = kd_tot + kg_tot;
                ir_kgas_abs = kg_abs;
                const double k_abs = kd_abs + kg_abs;
                a0_abs = -((C_LIGHT_CODE_REDUCED) * (k_abs / (MIN_REAL_NUMBER + ir_ktot)) * (ir_ktot * cell[i].Density * All.cf_a3inv));
            } else {
#if !defined(GALSF_ISMDUSTCHEM_MODEL) && !defined(GALSF_FB_FIRE_RT_LONGRANGE)
                bool handled_dust_band = false;
#ifdef RT_PHOTOELECTRIC
                if(kf == RT_FREQ_BIN_PHOTOELECTRIC) {
                    const double z_d = nonir_Zfac * eval_fdust_cached(cell[i].Dust_Temperature);
                    a0_abs = -((C_LIGHT_CODE_REDUCED) * 0.5 * ((DMAX(nonir_kappa_HHe, 720. * DMAX(1.e-4, z_d)) * UNIT_SURFDEN_IN_CGS) * cell[i].Density * All.cf_a3inv));
                    handled_dust_band = true;
                }
#endif
#ifdef RT_LYMAN_WERNER
                if(!handled_dust_band && kf == RT_FREQ_BIN_LYMAN_WERNER) {
                    const double fd = eval_fdust_cached(cell[i].Dust_Temperature);
                    a0_abs = -((C_LIGHT_CODE_REDUCED) * 0.5 * ((DMAX(nonir_kappa_HHe, 900. * nonir_Zfac * fd) * UNIT_SURFDEN_IN_CGS) * cell[i].Density * All.cf_a3inv));
                    handled_dust_band = true;
                }
#endif
#ifdef RT_NUV
                if(!handled_dust_band && kf == RT_FREQ_BIN_NUV) {
                    const double fd = eval_fdust_cached(cell[i].Dust_Temperature);
                    a0_abs = -((C_LIGHT_CODE_REDUCED) * 0.5 * ((DMAX(nonir_kappa_HHe, 480. * nonir_Zfac * fd) * UNIT_SURFDEN_IN_CGS) * cell[i].Density * All.cf_a3inv));
                    handled_dust_band = true;
                }
#endif
#ifdef RT_OPTICAL_NIR
                if(!handled_dust_band && kf == RT_FREQ_BIN_OPTICAL_NIR) {
                    const double fd = eval_fdust_cached(cell[i].Dust_Temperature);
                    a0_abs = -((C_LIGHT_CODE_REDUCED) * 0.5 * ((DMAX(nonir_kappa_HHe, 180. * nonir_Zfac * fd) * UNIT_SURFDEN_IN_CGS) * cell[i].Density * All.cf_a3inv));
                    handled_dust_band = true;
                }
#endif
                if(!handled_dust_band) {a0_abs = -rt_absorption_rate(i, kf, pp, cell);}
#else
                a0_abs = -rt_absorption_rate(i, kf, pp, cell);
#endif
            }
#else
            a0_abs = -rt_absorption_rate(i, kf, pp, cell);
#endif
#if defined(RT_EVOLVE_INTENSITIES)
            if(mode==0) {e0 = RT_INTENSITY_BINS_DOMEGA*cell[i].Rad_Intensity[kf][k_angle];} else {e0 = RT_INTENSITY_BINS_DOMEGA*cell[i].Rad_Intensity_Pred[kf][k_angle];}
            dt_e_gamma_band = RT_INTENSITY_BINS_DOMEGA*cell[i].Dt_Rad_Intensity[kf][k_angle];
            double f_angle = 1./N_RT_INTENSITY_BINS; // share of the band's isotropic (cell-total) sources that goes into this angle bin
#else
            if(mode==0) {e0 = cell[i].Rad_E_gamma[kf];} else {e0 = cell[i].Rad_E_gamma_Pred[kf];}
            dt_e_gamma_band = cell[i].Dt_Rad_E_gamma[kf];
            double f_angle = 1;
#endif
#ifdef RT_COMOVING
            double ET_dotdot_GradVcom = cell[i].ET[kf].double_contract(cell[i].Gradients.Velocity);
            double VolP_dotdot_GradV = e0 * ET_dotdot_GradVcom * All.cf_a2inv; // convert to physical units and multiply by radiation energy density to get into appropriate units
            dt_e_gamma_band += (C_LIGHT_CODE_REDUCED/C_LIGHT_CODE) * (-VolP_dotdot_GradV); // account for RSOL term here as usual
#endif
            total_de_dt = f_angle*cell[i].Rad_Je[kf] + dt_e_gamma_band;

#ifdef RT_INFRARED
            if(kf == RT_FREQ_BIN_INFRARED)
            {
#if !defined(RT_EVOLVE_INTENSITIES) /* needs the temperature-weighted advected flux Dt_Rad_E_gamma_T_weighted_IR, which only the energy-moment transport computes */
                if((mode==0) && (dt_e_gamma_band!=0) && (dt_entr>0)) // only update temperatures on kick operations //
                {
                    // advected radiation changes temperature of radiation field, before absorption //
                    double dE_fac = dt_e_gamma_band * dt_entr; // change in energy from advection
                    double dTE_fac = cell[i].Dt_Rad_E_gamma_T_weighted_IR * dt_entr; // T-weighted change from advection
                    double dE_abs = -e0 * (1. - exp(a0_abs*dt_entr)); // change in energy from absorption
                    double T_max = DMAX(cell[i].Radiation_Temperature , dE_fac / dTE_fac);
                    double rfac=1; if(dE_fac < -0.5*(e0+dE_abs)) {rfac=fabs(0.5*(e0+dE_abs))/fabs(dE_fac);} else {if(dE_fac > 0.5*e0) {rfac=0.5*e0/dE_fac;}}
                    dE_fac*=rfac; dTE_fac*=rfac; // limit temperature change from advection to prevent spurious divergences

                    cell[i].Radiation_Temperature = (e0 + dE_fac) / (MIN_REAL_NUMBER + DMAX(0., e0 / cell[i].Radiation_Temperature + dTE_fac));
                    cell[i].Radiation_Temperature = DMIN(cell[i].Radiation_Temperature, T_max);
                    cell[i].Radiation_Temperature = DMAX(cell[i].Radiation_Temperature, DMAX(T_min, MIN_REAL_NUMBER)); // numerator above can go negative in extreme dynamic-range regimes; floor before use below to avoid log10(negative)=NaN propagating into the opacity table lookup
#if !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
                    const bool st_rebuilt_adv = ensure_ir_gas_state_fresh();
                    if(st_rebuilt_adv || cell[i].Radiation_Temperature != ir_trad_eval || cell[i].Dust_Temperature != ir_tdust_eval) {
                        rt_ir_clamp_cell_temps(i, cell, &ir_tdust_eval, &ir_trad_eval);
                        const double fd1 = eval_fdust_cached(ir_tdust_eval);
                        double kd_tot = 0, kd_abs = 0, kg_tot = 0, kg_abs = 0;
                        rt_kappa_adaptive_IR_from_cache(ir_tdust_eval, ir_trad_eval, fd1, 1, 1,
                                                        ir_gas_st, &ir_trad_tc, &kd_tot, &kd_abs, &kg_tot, &kg_abs);
                        ir_ktot = kd_tot + kg_tot;
                        ir_kgas_abs = kg_abs;
                        const double k_abs = kd_abs + kg_abs;
                        a0_abs = -((C_LIGHT_CODE_REDUCED) * (k_abs / (MIN_REAL_NUMBER + ir_ktot)) * (ir_ktot * cell[i].Density * All.cf_a3inv));
                    }
#else
                    a0_abs = -rt_absorption_rate(i,kf, pp, cell); // update absorption rate using the new radiation temperature //
#endif
                }
#endif
                double e0_band = e0, dt_e_band = dt_e_gamma_band; int update_band_temperatures = 1; // the dust and radiation temperatures belong to the whole band: set them once per band, from its totals
#if defined(RT_EVOLVE_INTENSITIES)
                update_band_temperatures = (k_angle == 0); e0_band = dt_e_band = 0; // on the first angle no IR bin has been updated yet
                {int k_q; for(k_q=0;k_q<N_RT_INTENSITY_BINS;k_q++) {e0_band += RT_INTENSITY_BINS_DOMEGA*((mode==0) ? cell[i].Rad_Intensity[kf][k_q] : cell[i].Rad_Intensity_Pred[kf][k_q]); dt_e_band += RT_INTENSITY_BINS_DOMEGA*cell[i].Dt_Rad_Intensity[kf][k_q];}}
#ifdef RT_COMOVING
                dt_e_band += (C_LIGHT_CODE_REDUCED/C_LIGHT_CODE) * (-e0_band * ET_dotdot_GradVcom * All.cf_a2inv);
#endif
#endif
                double total_absorption_rate = E_abs_tot_toIR + fabs(a0_abs)*e0_band; // add the summed absorption and equate to dust emission //
#ifdef COOLING
                /* the dust temperature is stiffly coupled to the gas and radiation temperatures, so it is advanced
                   with them on kicks; a drift reads the value the last kick left rather than re-solving it from a
                   drifted energy with the other two held fixed. */
                if((mode==0) && (dt_entr>0) && update_band_temperatures) {cell[i].Dust_Temperature = rt_eqm_dust_temp(i, T_gas, total_absorption_rate * vol_inv_phys * C_LIGHT_CODE / C_LIGHT_CODE_REDUCED, pp, cell);}
#endif
                if(cell[i].Dust_Temperature < T_min) {cell[i].Dust_Temperature = T_min;}
                double Tdust_eff = cell[i].Dust_Temperature, Trad_eff = cell[i].Radiation_Temperature;
#if !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
                const bool st_rebuilt_pre = ensure_ir_gas_state_fresh();
                double kappa_gas = ir_kgas_abs, kappa_total = ir_ktot;
                if(st_rebuilt_pre || Tdust_eff != ir_tdust_eval || Trad_eff != ir_trad_eval) {
                    const double fd2 = eval_fdust_cached(Tdust_eff);
                    double kd_tot = 0, kd_abs = 0, kg_tot = 0, kg_abs = 0;
                    rt_kappa_adaptive_IR_from_cache(Tdust_eff, Trad_eff, fd2, 1, 1,
                                                    ir_gas_st, &ir_trad_tc, &kd_tot, &kd_abs, &kg_tot, &kg_abs);
                    kappa_gas = kg_abs;
                    kappa_total = kd_tot + kg_tot;
                }
                ir_last_ktot = kappa_total;
                ir_last_tdust = Tdust_eff;
                ir_last_trad = Trad_eff;
#else
                double kappa_gas = rt_kappa_adaptive_IR_band(i,Tdust_eff,Trad_eff,-1,-1, pp, cell), kappa_total = rt_kappa_adaptive_IR_band(i,Tdust_eff,Trad_eff,0,0, pp, cell);
#endif
                IRBand_opacity_fraction_from_gas_absorption = kappa_gas / (kappa_total + MIN_REAL_NUMBER); /* gas absorption opacity only, relative to total opacity (all sources+scattering) */
                total_de_dt = f_angle*(E_abs_tot_toIR + cell[i].Rad_Je[kf]) + dt_e_gamma_band;
                if((mode==0) && (Tdust_eff <= MAX_DUST_TEMP) && update_band_temperatures) // only update temperatures on kick operations and Tdust is meaningful //
                {
                    /* dust absorption and re-emission brings T_rad towards T_dust: */
                    double T_max = DMAX(DMAX(Trad_eff , Tdust_eff), T_gas); /* should not exceed either initial temperature */
                    double frac_unabsorbed = exp(-fabs(a0_abs*dt_entr));
                    double e_absorbed = E_abs_tot_toIR*dt_entr + e0_band*(1.-frac_unabsorbed);
                    double e_unabsorbed = e0_band*frac_unabsorbed + DMAX(dt_e_band*dt_entr, 0); /* include incoming radiation, which has already been used to corect Trad, but outgoing doesn't modify T */
                    double etot_em_gas = e_absorbed * IRBand_opacity_fraction_from_gas_absorption + cell[i].Rad_Je[kf]*dt_entr;
                    double etot_em_dust = e_absorbed * (1.-IRBand_opacity_fraction_from_gas_absorption);
                    double Trad_new = (e_unabsorbed + etot_em_gas + etot_em_dust + MIN_REAL_NUMBER) / (MIN_REAL_NUMBER + e_unabsorbed/Trad_eff + etot_em_gas/DMAX(Trad_eff,T_gas) + etot_em_dust/Tdust_eff);
                    cell[i].Radiation_Temperature = DMIN( Trad_new , T_max );
                }
                if(cell[i].Radiation_Temperature < T_min) {cell[i].Radiation_Temperature = T_min;} // radiation temperature shouldn't be below CMB
#if defined(RT_EVOLVE_INTENSITIES)
                if(update_band_temperatures) {a0_abs = -rt_absorption_rate(i,kf, pp, cell);} // later angle bins read the updated temperatures, so the first one absorbs at the same opacity
#endif
            }
#endif

            /*---------------------------------------------------------------------------------------------------
             the following block is for absorption and special behavior where
             photons absorbed in one band are re-radiated [or up/down-scattered] into another.
             this must be hard-coded to maintain conservation (as opposed to treated as a source term)
             -----------------------------------------------------------------------------------------------------*/
            if(fabs(a0_abs)*dt_entr > 50.) {a0_abs *= 50./(fabs(a0_abs)*dt_entr);}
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
            double de_abs = e0 + total_de_dt * dt_entr - ef; // energy removed by absorption alone
            double de_emission_minus_absorption = (ef - DMAX(0, (e0 + dt_e_gamma_band * dt_entr * slabfac))); // total change, relative to what we would get with just advection (positive = net energy increase in the gas)
            if((dt_entr <= 0) || (de_abs <= 0)) {de_abs = 0;}
#if !defined(RT_EVOLVE_INTENSITIES)
            double de_work_rad = 0; // radiation energy change from the work done by the radiation force below, kept apart from absorption and re-emission and applied in the final write
#endif

#if defined(RT_RAD_PRESSURE_FORCES) && defined(RT_COMPGRAD_EDDINGTON_TENSOR) && !defined(RT_EVOLVE_FLUX) && !defined(RT_RADPRESSURE_IN_HYDRO) && !defined(RT_EVOLVE_INTENSITIES) /* with intensities the absorbed momentum is taken directly from the angle bins */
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
                    if(mode==0) {vel_i[kx]=RSOL_CORRECTION_FACTOR_FOR_VELOCITY_TERMS*pp[i].Vel[kx]/All.cf_atime;} else {vel_i[kx]=RSOL_CORRECTION_FACTOR_FOR_VELOCITY_TERMS*cell[i].VelPred[kx]/All.cf_atime;} // the 'effective' u appearing in the RHD equations for an RSOL (c_r/c in the mixed frame); zero in the comoving frame, which has no v.F work term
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
                        if(mode==0) {double dv_rt=radacc_eff*All.cf_atime; pp[i].Vel[kx]+=dv_rt; pp[i].dp[kx]+=dv_rt*cell[i].Mass;} else {cell[i].VelPred[kx] += radacc_eff * All.cf_atime;}
                    }
                    double d_egy_rad = (2.*f_kappa_abs-1.)*work_band , d_egy_int = -2.*f_kappa_abs*work_band * (C_LIGHT_CODE/C_LIGHT_CODE_REDUCED); // correct for rsol factor above which reduced vel_i by rsol; -only- add back this term for gas
                    if(mode==0) {cell[i].InternalEnergy += d_egy_int/cell[i].Mass;} else {cell[i].InternalEnergyPred += d_egy_int/cell[i].Mass;} // work_band is a total energy, InternalEnergy is specific
                    de_work_rad = d_egy_rad; // written to the band below: added to the band here it was overwritten by the final write
                }
            }
#endif

            int donation_target_bin = rt_get_donation_target_bin(kf); // frequency into which the photons will be deposited, if any //
#ifdef RT_INFRARED
            if((donation_target_bin == RT_FREQ_BIN_INFRARED) && (kf != RT_FREQ_BIN_INFRARED)) {E_abs_tot_toIR += de_abs/(MIN_REAL_NUMBER + dt_entr); donation_target_bin = -1;} /* the IR solve re-emits this through E_abs_tot_toIR, so it is not also deposited directly below. donor bin is yourself in the IR - some self-absorption is re-emitted, but this is handled explicitly below, so don't need to include it in sum here */
            if(kf==RT_FREQ_BIN_INFRARED) {
                double de_reemit = e0 + total_de_dt * dt_entr - ef; // previous version: assumes all self-absorption is re-emitted
#ifdef COOLING
                de_reemit = de_abs*(1.-IRBand_opacity_fraction_from_gas_absorption); /* update: assume a fraction de_abs * IRBand_opacity_fraction_from_gas_absorption is absorbed by the gas, which will not be instantly re-emitted here, but later in the cooling subroutines */
#ifdef COOLING_OPERATOR_SPLIT
                if(mode==0) {cell[i].InternalEnergy += (de_abs * IRBand_opacity_fraction_from_gas_absorption) / cell[i].Mass;} /* split cooling never consumes DtInternalEnergy, and the thermal kick has already used it, so the gas is heated here directly */
#else
                if(mode==0) {
                    if(cell[i].CoolingIsOperatorSplitThisTimestep) {cell[i].InternalEnergy += (de_abs * IRBand_opacity_fraction_from_gas_absorption) / cell[i].Mass;} /* a cell split this step (e.g. a solid, which takes no cooling) has had its kick: heat it directly, as above */
                    else {cell[i].InternalEnergy_FromIR_Pending += (de_abs * IRBand_opacity_fraction_from_gas_absorption) / cell[i].Mass;} /* held until the cell's next cooling call, which balances it implicitly against cooling */
                }
#endif
#endif
#if defined(RT_EVOLVE_INTENSITIES)
                de_IR_reemit += de_reemit; /* dust re-emission is isotropic, so it goes into every angle bin after the angle loop, not back into this one */
#else
                ef += de_reemit;
#endif
            } /* donor bin is yourself in the IR - just need to decide what to do with the photons */
#endif
#if defined(RT_EVOLVE_INTENSITIES) && defined(RT_RAD_PRESSURE_FORCES)
            if(dt_entr > 0) {double de_left_bin = DMAX(0, e0 + total_de_dt * dt_entr - ef); int kx; for(kx=0;kx<3;kx++) {p_absorbed[kx] += All.Rad_Intensity_Direction[k_angle][kx] * de_left_bin;}} // the energy absorbed out of this bin and not put back into it gives the gas its momentum along the bin direction
#endif
            // isotropically re-emit the donated radiation into the target bin[s] //
#if defined(RT_EVOLVE_INTENSITIES)
            // this is the leading-order (isotropic) emission-absorption step, i.e. the psi_a * (j_e - I) term in the intensity equation. solved by the methods above to deal generically with stiff emission-absorption problems, re-used below if needed //
            if(donation_target_bin >= 0) {int k_q; for(k_q=0;k_q<N_RT_INTENSITY_BINS;k_q++) {if(mode==0) {cell[i].Rad_Intensity[donation_target_bin][k_q] += de_abs/(4.*M_PI);} else {cell[i].Rad_Intensity_Pred[donation_target_bin][k_q] += de_abs/(4.*M_PI);}}} // isotropic: each of the N bins gets de_abs/N of energy
            if(ef < 0) {ef=0;}
            if(mode==0) {cell[i].Rad_Intensity[kf][k_angle] = ef/RT_INTENSITY_BINS_DOMEGA;} else {cell[i].Rad_Intensity_Pred[kf][k_angle] = ef/RT_INTENSITY_BINS_DOMEGA;}
#else
            if(donation_target_bin >= 0) {if(mode==0) {cell[i].Rad_E_gamma[donation_target_bin] += de_abs;} else {cell[i].Rad_E_gamma_Pred[donation_target_bin] += de_abs;}}
            if(ef < 0) {ef=0;}

            if(mode==0) {cell[i].Rad_E_gamma[kf] = DMAX(ef + de_work_rad, 0);} else {cell[i].Rad_E_gamma_Pred[kf] = DMAX(ef + de_work_rad, 0);}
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
            de_emission_minus_absorption_saved[kf][k_angle] = de_emission_minus_absorption; // save this for use below; indexed by BAND (kf), matching the read below
#endif
        } // clause for radiation angle [needed for evolving intensities]
#if defined(RT_EVOLVE_INTENSITIES) && defined(RT_INFRARED)
        if(de_IR_reemit > 0) {int k_q; for(k_q=0;k_q<N_RT_INTENSITY_BINS;k_q++) { // isotropic re-emission: each of the N bins gets de_IR_reemit/N of energy, which is emission in the boost term below
            if(mode==0) {cell[i].Rad_Intensity[kf][k_q] += de_IR_reemit/(4.*M_PI);} else {cell[i].Rad_Intensity_Pred[kf][k_q] += de_IR_reemit/(4.*M_PI);}
            de_emission_minus_absorption_saved[kf][k_q] += de_IR_reemit/N_RT_INTENSITY_BINS;}}
#endif
    } // loop over frequencies

#if defined(RT_EVOLVE_INTENSITIES)
#if defined(RT_RAD_PRESSURE_FORCES)
    if(cell[i].Mass > 0) {Vec3<double> dv_abs = p_absorbed * (All.cf_atime / (C_LIGHT_CODE_REDUCED * cell[i].Mass)); if(mode==0) {pp[i].Vel += dv_abs; pp[i].dp += dv_abs*cell[i].Mass;} else {cell[i].VelPred += dv_abs;}} // absorption momentum [physical -> code velocity]; the scattering, boost and work terms below deliver theirs from the flux change
#endif
    if(dt_entr > 0) { // none of this is worth doing if we don't have a finite timestep here
    for(kf=0;kf<N_RT_FREQ_BINS;kf++)
    {
        int k,k_om; double rho=cell[i].Density*All.cf_a3inv, ceff=C_LIGHT_CODE_REDUCED, ctrue=C_LIGHT_CODE, teq_inv=cell[i].Rad_Kappa[kf]*rho*ceff, f_a=rt_absorb_frac_albedo(i,kf, pp, cell), f_s=1.-f_a, b_dot_n[N_RT_INTENSITY_BINS]={0}, beta_2=0.; Vec3<double> beta;
        if(mode==0) {beta=pp[i].Vel/(All.cf_atime*ctrue);} else {beta=cell[i].VelPred/(All.cf_atime*ctrue);} // gas velocity at the start, to size the subcycle
        int n_iter = 1 + (int)(DMIN(30.*dt_entr*teq_inv*sqrt(beta.norm_sq()), 19.)); // scattering below is integrated exactly; only the work, boost and beaming terms are explicit, each changing the bins by ~3*tau*|beta| per pass (kept ~<10%), and their updates stay positive-definite if that bound is hit //
        double dt=dt_entr/n_iter, tau=dt*teq_inv, i0[N_RT_INTENSITY_BINS]={0}, inv_n_om=1./N_RT_INTENSITY_BINS, J, b_dot_H, b2_dot_K; int i_iter; // i0 = DOMEGA*I is the energy in each angle bin, so angle-means (J, H, K) in these units are sums over bins divided by N
        for(i_iter=0; i_iter<n_iter; i_iter++)
        {
            double egy_0=0, egy_f=0; Vec3<double> flux_0={}, flux_f={}; // compute total change over sub-cycle, to update gas properties
            // load all the gas and intensity properties we need [all can change on the subcycle so some re-computing here]
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {if(mode==0) {i0[k_om] = RT_INTENSITY_BINS_DOMEGA*cell[i].Rad_Intensity[kf][k_om];} else {i0[k_om] = RT_INTENSITY_BINS_DOMEGA*cell[i].Rad_Intensity_Pred[kf][k_om];}}
            if(mode==0) {beta=pp[i].Vel/(All.cf_atime*ctrue);} else {beta=cell[i].VelPred/(All.cf_atime*ctrue);} // need gas velocity at this time; with equations written this way, the 'beta' term is the -true- beta, so we have to use the true SOL
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {b_dot_n[k_om]=0; for(k=0;k<3;k++) {b_dot_n[k_om]+=All.Rad_Intensity_Direction[k_om][k]*beta[k];}}
            beta_2 = beta.norm_sq();
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {egy_0+=i0[k_om]; for(k=0;k<3;k++) {flux_0[k]+=All.Rad_Intensity_Direction[k_om][k]*i0[k_om];}}
            J=0,b_dot_H=0,b2_dot_K=0; for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {J+=i0[k_om]*inv_n_om; b_dot_H+=b_dot_n[k_om]*i0[k_om]*inv_n_om; b2_dot_K+=b_dot_n[k_om]*b_dot_n[k_om]*i0[k_om]*inv_n_om;}

            // isotropic terms that change total energy in bin (part of the 'work term' for the photon momentum): this includes the beta.beta*(J+K) and beta.H terms
            double work = (1. * (f_s-f_a)*(beta_2*J + b2_dot_K) - 2.*f_s*b_dot_H) * tau; // will be shared isotropically.
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {if((work>0) || (i0[k_om]<=0)) {i0[k_om]+=work;} else {i0[k_om]/=(1-work/i0[k_om]);}} // gaurantees linearized sum is still correct, and symmetric with positive changes, but can't get negative energies. shared isotropically.

            // isotropic scattering term [scattering * (J - I) term in the intensity equation] [recall, our general update for the 'energy term' for absorption and emission above already took care of the psi_a*(j_em - I) term in the intensity equation
            J=0; for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {J+=i0[k_om]*inv_n_om;} // prepare to calculate isotropic scattering term
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {i0[k_om] = J + (i0[k_om]-J)*exp(-f_s*tau);} // isotropic scattering conserving total energy over step

            // flux 'boost' and 'beaming' terms (go as n.beta). note we replace je -> je-I + I, and use the fact that we have solved already for the time-integral of (psi_a*(je-I)*dt) = de_emission_minus_absorption_saved, which can be re-used here, in average form <psi_a*(je-I)> = dE/dt --> just make sure the units are correct! because we're working in dimensionless units below, we should divide by tau, to be working in the same delta-units here: these are the 3 n.beta * [ psi_a*(j_em-J_nu)*(creduced/c)^2 + (psi_a+psi_s)*J_nu) ] in the intensity equation
            double fboost[N_RT_INTENSITY_BINS], fboost_avg=0, fboost_avg_p=0, fboost_avg_m=0; // calculate flux 'boost' terms
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {fboost[k_om] = 3.*b_dot_n[k_om] * (((tau > 0) ? de_emission_minus_absorption_saved[kf][k_om]/(n_iter*tau) : 0) + ((f_a+f_s)*J)); fboost_avg += fboost[k_om]/N_RT_INTENSITY_BINS;} // pre-calculate to get mean value, will divide out
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {work=(fboost[k_om]-fboost_avg)*tau; if((work>0) || (i0[k_om]<=0)) {fboost[k_om]=work; fboost_avg_p+=fboost[k_om];} else {fboost[k_om]=work/(1.-work/i0[k_om]); fboost_avg_m+=fboost[k_om];}} // zero total energy change at linear order ensured by subtracting out sum here; non-linearization ensures i0 cannot be negative, but does allow second-order dt work term to appear, that's ok for now
            if(fboost_avg_p>0 && fboost_avg_m<0) {double fc=-fboost_avg_m/fboost_avg_p; fboost_avg_m=(1.+fc)/(1.+fc*fc); fboost_avg_p=fc*fboost_avg_m;} else {fboost_avg_m=fboost_avg_p=0;} // // these re-weight to gaurantee the non-linear sum is identically zero while preserving positive-definite behavior
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {if(fboost[k_om]>0) {i0[k_om]+=fboost_avg_p*fboost[k_om];} else {i0[k_om]+=fboost_avg_m*fboost[k_om];}} // alright done!

            // flux work term, allowed to both do work and be asymmetric so just need to ensure it retains positive-definite intensities: n.beta * (psi_a+psi_s) * I term in intensity equation
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {work=b_dot_n[k_om]*(f_a+f_s)*i0[k_om] * tau; if((work>0) || (i0[k_om]<=0)) {i0[k_om]+=work;} else {i0[k_om]/=(1-work/i0[k_om]);}}

            // ok -now- calculate the net change in momentum and energy, for updating the gas quantities
            for(k_om=0;k_om<N_RT_INTENSITY_BINS;k_om++) {egy_f+=i0[k_om]; for(k=0;k<3;k++) {flux_f[k]+=All.Rad_Intensity_Direction[k_om][k]*i0[k_om];}}
            Vec3<double> dv_gas = -(flux_f-flux_0)/(ceff*cell[i].Mass); double ke_gas_0=0, ke_gas_f=0, v0g=0, u0=0;
#if !defined(RT_RAD_PRESSURE_FORCES)
            dv_gas = {}; // radiation forces off: no kick, so the exchanged energy all goes to the gas internal energy below
#endif
            {Vec3<double> v0_gas = ctrue*beta; ke_gas_0 = v0_gas.norm_sq(); ke_gas_f = (v0_gas+dv_gas).norm_sq();} // note everything is volume-integrated, accounted for above, and we defined flux for convience without the c, so just one power of c here.
            double d_ke_gas = 0.5*(ke_gas_f - ke_gas_0)*cell[i].Mass, de_gas=-(ctrue/ceff)*(egy_f-egy_0), de_gas_internal=(de_gas-d_ke_gas)/cell[i].Mass; // note ctrue/ceff factor here, accounting for rsol difference in gas heating/cooling rates vs RHD
            if(mode==0) {u0=cell[i].InternalEnergy;} else {u0=cell[i].InternalEnergyPred;} // for updating gas internal energy (work terms, after subtracting kinetic energy changes)
            if(de_gas_internal<=-0.9*u0) {de_gas_internal = DMIN(de_gas_internal/(1.-de_gas_internal/u0), -0.9*u0);} // just a catch to avoid negative energies (will break energy conservation if you are slamming into it, however!

            // assign everything back to the appropriate variables after update
            if(mode==0) {auto dv_kick=dv_gas*All.cf_atime; pp[i].Vel+=dv_kick; pp[i].dp+=dv_kick*cell[i].Mass;} else {cell[i].VelPred += dv_gas*All.cf_atime;} // update gas velocities (radiation pressure forces here)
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
#endif

    if(mode > 0) {rt_eddington_update_calculation(i, pp, cell);} /* update the eddington tensor (if we calculate it) as well */

#ifdef RT_ISRF_BACKGROUND
    if(mode==0) {rt_apply_boundary_conditions(i, pp, cell);} /* if we have any special boundary conditions (e.g. fixed ISRF at box edge) apply this here */
#endif
#ifdef NUCLEAR_NETWORK_NEUTRINOS
    if(mode==0) { /* after RT kick, update Ye from neutrino absorption */
        nuclear_neutrino_ye_feedback(i, dt_entr, pp, cell);
    }
#endif
#ifdef RT_INFRARED
    if(ir_kappa_out) {
#if !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
        ensure_ir_gas_state_fresh();
        double T_dust_f = 0, Trad_f = 0;
        rt_ir_clamp_cell_temps(i, cell, &T_dust_f, &Trad_f);
        if(ir_gas_st_ready && T_dust_f == ir_last_tdust && Trad_f == ir_last_trad) {
            *ir_kappa_out = ir_last_ktot;
        } else {
            const double fd_f = eval_fdust_cached(T_dust_f);
            double kd_tot = 0, kd_abs = 0, kg_tot = 0, kg_abs = 0;
            rt_kappa_adaptive_IR_from_cache(T_dust_f, Trad_f, fd_f, 1, 1,
                                            ir_gas_st, &ir_trad_tc, &kd_tot, &kd_abs, &kg_tot, &kg_abs);
            *ir_kappa_out = kd_tot + kg_tot;
        }
#else
        *ir_kappa_out = rt_kappa(i, RT_FREQ_BIN_INFRARED, pp, cell);
#endif
    }
#else
    (void)ir_kappa_out;
#endif
#else
#ifdef RT_INFRARED
    if(ir_kappa_out) {*ir_kappa_out = rt_kappa(i, RT_FREQ_BIN_INFRARED, pp, cell);}
#else
    (void)ir_kappa_out;
#endif
#endif
}

KOKKOS_INLINE_FUNCTION
void rt_update_driftkick(int i, double dt_entr, int mode, struct particle_data *pp, struct gas_cell_data *cell)
{
    rt_update_driftkick_impl(i, dt_entr, mode, pp, cell, NULL);
}

#ifdef RT_INFRARED
KOKKOS_INLINE_FUNCTION
double rt_update_driftkick_and_ir_kappa(int i, double dt_entr, struct particle_data *pp, struct gas_cell_data *cell)
{
    double ir_kappa = 0.0;
    rt_update_driftkick_impl(i, dt_entr, 0, pp, cell, &ir_kappa);
    return ir_kappa;
}
#endif
#endif /* RADTRANSFER */





/* ======================================================================
 * Gravity-tree source-luminosity payload helpers (RT source spectrum,
 * ionizing luminosity, chimes fluxes). Device + host single source of
 * truth; host externals emitted by radiation/rt_utilities.cc.
 * ====================================================================== */
#if defined(GRAVTREE_SOURCE_HOST_OWNER_TU) || (defined(GRAVTREE_SOURCE_DEVICE_TU) && defined(GRAVTREE_SOURCE_LAZY_SUPPORTED))
#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)

#include "../galaxy_sf/stellar_evolution_functions.h"
#include "../sinks/sink_functions.h"
#include "../core/predict_functions.h"
#include "../galaxy_sf/stellar_evolution_tables.h"

#define SET_ACTIVE_RT_CHECK() if(mode<0) {return 1;} else {active_check=1;}

/* forward declarations so the dispatcher can call the band helpers below */
KOKKOS_INLINE_FUNCTION int rt_get_source_luminosity(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell);
KOKKOS_INLINE_FUNCTION int rt_get_lum_band_stellarpopulation(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell);
KOKKOS_INLINE_FUNCTION int rt_get_lum_band_agn(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell);
KOKKOS_INLINE_FUNCTION int rt_get_lum_band_singlestar(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell);
KOKKOS_INLINE_FUNCTION void rt_get_lum_gas(int target, double *je, struct particle_data *pp, struct gas_cell_data *cell);
KOKKOS_INLINE_FUNCTION double stellar_lum_in_band(int i, double E_lower, double E_upper, struct particle_data *pp, struct gas_cell_data *cell);

#if defined(GALSF_FB_FIRE_RT_HIIHEATING) || (defined(RT_CHEM_PHOTOION) && defined(GALSF))
KOKKOS_INLINE_FUNCTION double particle_ionizing_luminosity_in_cgs_core(long i, struct particle_data *pp)
{
    if(pp[i].Mass <= 0 || !isfinite(pp[i].Mass)) {return 0;}
    if(is_particle_single_star_eligible_core(i, pp)) /* SINGLE STAR VERSION: use effective temperature as a function of stellar mass and size to get ionizing photon production */
    {
#ifdef SINGLE_STAR_SINK_DYNAMICS
        double l_sol=sink_lum_bol_core(0,pp[i].Mass,i,pp)*(UNIT_LUM_IN_SOLAR), m_sol=pp[i].Mass*UNIT_MASS_IN_SOLAR, r_sol=pow(m_sol,0.738); // L/Lsun, M/Msun, R/Rsun
        double T_eff=5780.*pow(l_sol/(r_sol*r_sol),0.25), x0=157800./T_eff, fion=0; // ZAMS effective temperature; x0=h*nu/kT for nu>13.6 eV; fion=fraction of blackbody emitted above x0
        if(x0 < 30.) {double q=18./(x0*x0) + 1./(8. + x0 + 20.*exp(-x0/10.)); fion = exp(-1./q);} // accurate to <10% for a Planck spectrum to x0>30, well into vanishing flux //
        return fion * l_sol * SOLAR_LUM_CGS; // return value in cgs, as desired for this routine [l_sol is in L_sun, by definition above] //
#endif
    }
    else /* STELLAR POPULATION VERSION: use updated SB99 tracks: including rotation, new mass-loss tracks, etc. */
    {
        if(pp[i].Type != 5)
        {
            double lm_ssp=0, star_age=evaluate_stellar_age_Gyr_core(i, pp), t0=0.0035, tmax=0.02;
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
            tmax=0.15; lm_ssp=evaluate_light_to_mass_ratio_core(star_age,i,pp); if(star_age<t0) {lm_ssp*=0.5;} else {lm_ssp*=0.5*pow(star_age/t0,-2.9);} /* slightly revised fit scales simply with Lbol [easier to modify]; see same references for stellar wind mass-loss rates; and extends to later ages (though most comes out at <100 Myr) */
#else
            if(star_age < t0) {lm_ssp=500.;} else {double log_age=log10(star_age/t0); lm_ssp=470.*pow(10.,-2.24*log_age-4.2*log_age*log_age) + 60.*pow(10.,-3.6*log_age);}
#endif
            if(star_age < 0.033) {lm_ssp *= 1.e-4 + calculate_relative_light_to_mass_ratio_from_imf_core(star_age,i,1,pp);}
            if(star_age >= tmax) {return 0;} // skip since old stars don't contribute
            return lm_ssp * SOLAR_LUM_CGS * (pp[i].Mass*UNIT_MASS_IN_SOLAR); // converts to cgs luminosity [lm_ssp is in Lsun/Msun, here]
        } // (pp[i].Type != 5)
#ifdef SINK_HII_HEATING /* AGN template: light-to-mass ratio L(>13.6ev)/Mparticle in Lsun/Msun, above is dNion/dt = 5.5e54 s^-1 (Lbol/1e45 erg/s) */
        if(pp[i].Type == 5) {return 0.18 * sink_lum_bol_core(pp[i].Sink_Mdot,pp[i].Mass,i,pp) * UNIT_LUM_IN_CGS;}
#endif
    }
    return 0; // catch
}
#endif /* GALSF_FB_FIRE_RT_HIIHEATING || (RT_CHEM_PHOTOION && GALSF) */

KOKKOS_INLINE_FUNCTION int rt_get_source_luminosity(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell)
{
    {int k; for(k=0;k<N_RT_FREQ_BINS;k++) {lum[k]=0;}} // bands below only set what applies to this source
    if(!((1 << pp[i].Type) & (RT_SOURCES))) {return 0;}; // boolean test of whether i is a source or not - end if not a valid source particle
    if(pp[i].Mass <= 0 || !isfinite(pp[i].Mass)) {return 0;} // reject invalid particles scheduled for deletion (P[].Mass is the SSOT for particle mass; CellP[].Mass is gas-only and is uninitialized for non-gas types, which would silently filter Type 4/5 sources)
    int active_check = 0; // default to inactive //

#if defined(GALSF)
#if defined(SINGLE_STAR_SINK_DYNAMICS)
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    if(pp[i].Type == 5)
    {   // here we have type=5, treat as a sink particle/single-star
        if(pp[i].ProtoStellarStage != 7) {active_check += rt_get_lum_band_singlestar(i,mode,lum, pp, cell); /* stars and protostars */} else {active_check += rt_get_lum_band_agn(i,mode,lum, pp, cell); /* relics */}
    } else { // otherwise, treat as a stellar population particle
        active_check += rt_get_lum_band_stellarpopulation(i,mode,lum, pp, cell); // get luminosities for star particles assuming they represent IMF-averaged populations
    }
#else
    active_check += rt_get_lum_band_singlestar(i,mode,lum, pp, cell); // get luminosities for individual star/sink particles assuming they are protostars or stars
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
        SET_ACTIVE_RT_CHECK(); double l_ion=All.IonizingLuminosityPerSolarMass_cgs * (pp[i].Mass * UNIT_MASS_IN_SOLAR) / UNIT_LUM_IN_CGS; // flux from star particles according to mass (P[].Mass is SSOT for stars; CellP[].Mass is gas-only)
#ifdef RT_ILIEV_TEST1
        l_ion = 5.0e48 * (All.rt_nu_eff_eV[RT_FREQ_BIN_H0]*ELECTRONVOLT_IN_ERGS) / UNIT_LUM_IN_CGS; // 5e48 ionizing photons per second -- constant for idealized test problem; the chemistry counts this band's photons at its mean energy //
#endif
        lum[RT_FREQ_BIN_H0] = l_ion; // default to all flux into single-band
#if defined(RT_PHOTOION_MULTIFREQUENCY)
        int i_vec[4] = {RT_FREQ_BIN_H0, RT_FREQ_BIN_He0, RT_FREQ_BIN_He1, RT_FREQ_BIN_He2}; // these will all be the same if not using multi-frequency module //
        int k; for(k=0;k<4;k++) {lum[i_vec[k]] = l_ion * All.rt_ion_precalc_stellar_luminosity_fraction[i_vec[k]];} // assign flux appropriately according to pre-tabulated result //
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
        lum[RT_FREQ_BIN_GENERIC_USER_FREQ] = (pp[i].Mass/1.) * All.Vertical_Grain_Accel * C_LIGHT_CODE * ((All.Grain_Internal_Density/UNIT_DENSITY_IN_CGS)*(All.Grain_Size_Max/UNIT_LENGTH_IN_CGS)) * A_base / (0.75*All.Grain_Q_at_MaxGrainSize); // special behavior for particular test of stratified boxes compared to explicit dust opacities (P[].Mass is SSOT for non-gas)
#endif
    }
#endif


#ifdef RADTRANSFER
    if(pp[i].Type == 0 /* generic sub routines for gas as a source term, should go at the very end of this routine */
#ifdef HYDRO_MULTIFLUID_DM
       && pp[i].FluidType != FLUID_DM /* the dark fluid emits no baryonic radiation */
#endif
      )
    {
        SET_ACTIVE_RT_CHECK(); rt_get_lum_gas(i,lum, pp, cell); // optionally re-distributes cooling flux as a blackbody; but also where bands like free-free reside //
        int k; for(k=0;k<N_RT_FREQ_BINS;k++) {lum[k] += cell[i].Rad_Je[k];}
    }
#endif

#ifdef NUCLEAR_NETWORK_NEUTRINOS
    /* neutrino emission from nuclear burning (gas cells only) */
    if(pp[i].Type == 0) {
        lum[RT_FREQ_BIN_NU_E]    += cell[i].NeutrinoLuminosity[0];
        lum[RT_FREQ_BIN_NU_EBAR] += cell[i].NeutrinoLuminosity[1];
        lum[RT_FREQ_BIN_NU_X]    += cell[i].NeutrinoLuminosity[2];
        SET_ACTIVE_RT_CHECK();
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
/* rt_kappa, rt_absorb_frac_albedo: definitions now in rt_functions.h */




/* subroutine for 'rt_get_source_luminosity', with identical variables, for cases where the radiation
    represents IMF-averaged stellar populations, i.e. the sort of thing which would be used in galaxy simulations.
 */
KOKKOS_INLINE_FUNCTION int rt_get_lum_band_stellarpopulation(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(!is_galsf_stellar_candidate_type(pp[i].Type, All.ComovingIntegrationOn)) {return 0;} // only star-type particles act in this subroutine //
    if(pp[i].Mass <= 0 || !isfinite(pp[i].Mass)) {return 0;} // (P[].Mass is SSOT for particle mass; CellP[].Mass is gas-only and uninitialized for stars)
#ifdef GALSF_RESOLVEDISM /* single stars: band luminosities from the stellar tables at the drawn mass, birth metallicity and age (pfhopkins/gizmo#69) */
    {
        if(pp[i].StarIdx <= 0) {return 0;} // no record: no source
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
        const StellarTablesView T = All.StellarTablesDev;
#else
        const StellarTablesView T = stellar_tables_host_view();
#endif
        const int s = pp[i].StarIdx - 1; int active_check = 0;
        StblCell c; stbl_idx_ZM(T, log10(All.SingleStarRecDev.M_drawn[s]), log10(All.SingleStarRecDev.Z_birth[s]), &c.iz, &c.fz, &c.im, &c.fm); // one grid search per star, read by every lookup below
        const double t_ms = evaluate_time_since_t_initial_in_Gyr_core(pp[i].StellarAge) * 1.e9 - stbl_interp2d_at(T.t_PMS, c); // table age [yr]: since the start of the main sequence
        if(!(t_ms > 0) || t_ms >= stbl_interp2d_at(T.lifetime_yr, c)) {return 0;} // dark before the main sequence and after death
#if defined(RT_OPTICAL_NIR) || defined(RT_NUV) || defined(RT_PHOTOELECTRIC) || defined(RT_LYMAN_WERNER) || defined(RT_CHEM_PHOTOION)
        SET_ACTIVE_RT_CHECK(); // a table band shines: mode < 0 is answered here, before any band lookup
#endif
        stbl_idx_bsearch(T.log_age, STBL_NAGE, log10(t_ms), &c.ia, &c.fa);
#define STAR_TABLE_LUM(col) (stbl_unlog(stbl_interp3d_at(T.col, c)) / UNIT_LUM_IN_CGS) /* table [erg/s] to code units; the caller applies the reduced speed of light */
#ifdef RT_INFRARED
        lum[RT_FREQ_BIN_INFRARED] = 0; // no direct infrared
#endif
#ifdef RT_OPTICAL_NIR
        lum[RT_FREQ_BIN_OPTICAL_NIR] = STAR_TABLE_LUM(log_L_OPT_NIR); // table: 0.4-3.4 eV
#endif
#ifdef RT_NUV
        lum[RT_FREQ_BIN_NUV] = STAR_TABLE_LUM(log_L_NUV); // table: 3.4-8 eV
#endif
#ifdef RT_PHOTOELECTRIC
        lum[RT_FREQ_BIN_PHOTOELECTRIC] = STAR_TABLE_LUM(log_L_FUV_M1); // 8-13.6 eV
#endif
#ifdef RT_LYMAN_WERNER
        lum[RT_FREQ_BIN_LYMAN_WERNER] = STAR_TABLE_LUM(log_L_LW); // 11.2-13.6 eV, inside the photoelectric band
#endif
#ifdef RT_CHEM_PHOTOION
#ifdef RT_PHOTOION_MULTIFREQUENCY /* each bin: the table's photon rate [1/s] at the bin's mean photon energy, since the chemistry counts photons */
        lum[RT_FREQ_BIN_H0] = STAR_TABLE_LUM(log_Q_ion_H0) * All.rt_nu_eff_eV[RT_FREQ_BIN_H0] * ELECTRONVOLT_IN_ERGS; // 13.6-24.6 eV
        lum[RT_FREQ_BIN_He0] = STAR_TABLE_LUM(log_Q_ion_He0) * All.rt_nu_eff_eV[RT_FREQ_BIN_He0] * ELECTRONVOLT_IN_ERGS; // 24.6-54.4 eV
        {   /* one table rate above 54.4 eV: split into 54.4-70 and > 70 eV as the band energies L_ion_He1 : L_ion_He2, each over its bin's mean photon energy */
            const double q = STAR_TABLE_LUM(log_Q_He1) * ELECTRONVOLT_IN_ERGS, n1 = STAR_TABLE_LUM(log_L_ion_He1) / All.rt_nu_eff_eV[RT_FREQ_BIN_He1], n2 = STAR_TABLE_LUM(log_L_ion_He2) / All.rt_nu_eff_eV[RT_FREQ_BIN_He2];
            const double f1 = (n1 + n2 > 0) ? n1 / (n1 + n2) : 1; // no band energy: all in the lower bin
            lum[RT_FREQ_BIN_He1] = q * f1 * All.rt_nu_eff_eV[RT_FREQ_BIN_He1]; lum[RT_FREQ_BIN_He2] = q * (1 - f1) * All.rt_nu_eff_eV[RT_FREQ_BIN_He2];
        }
#else
        lum[RT_FREQ_BIN_H0] = STAR_TABLE_LUM(log_Q_ion) * All.rt_nu_eff_eV[RT_FREQ_BIN_H0] * ELECTRONVOLT_IN_ERGS; // one band: the table's photon rate [1/s] at the bin's mean photon energy, since the chemistry counts photons
#endif
#endif
#undef STAR_TABLE_LUM
        return active_check;
    }
#endif
    int active_check = 0; // default to inactive //
#if defined(GALSF) /* basically none of these modules make sense without the GALSF module active */
    double star_age = evaluate_stellar_age_Gyr_core(i, pp), m_sol = pp[i].Mass * UNIT_MASS_IN_SOLAR; // (P[].Mass is SSOT for stellar mass; CellP[].Mass is zero for Type 4)
    if((star_age<=0) || isnan(star_age)) {return 0;} // calculate stellar age, will be used below, and catch for bad values
#if (GALSF_FB_FIRE_STELLAREVOLUTION <= 2)
    if(star_age > 0.1) {return 0;} // old optimization, not really needed with how we do this now //
#endif


#if defined(GALSF_FB_FIRE_RT_LONGRANGE) /* three-band (UV, OPTICAL, IR) approximate spectra for stars as used in the FIRE (Hopkins et al.) models */
    SET_ACTIVE_RT_CHECK();
    double f_uv=All.PhotonMomentum_fUV, f_op=All.PhotonMomentum_fOPT;
    double L = evaluate_light_to_mass_ratio_core(star_age, i, pp) * m_sol / UNIT_LUM_IN_SOLAR; if(L<=0 || isnan(L)) {L=0;}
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
    lum[RT_FREQ_BIN_OPTICAL_NIR] = f_op * evaluate_light_to_mass_ratio_core(star_age, i, pp) * m_sol / UNIT_LUM_IN_SOLAR;
#endif

#if defined(RT_NUV) /* Near-UV approximate spectra (UV/optical spectra, sub-photo-electric, but high-opacity) for stars as used in the FIRE (Hopkins et al.) models */
    SET_ACTIVE_RT_CHECK();
#if !defined(RT_OPTICAL_NIR)
    double f_op=0; if(star_age <= 0.0025) {f_op=0.09;} else {
        if(star_age <= 0.006) {f_op=0.09*(1+((star_age-0.0025)/0.004)*((star_age-0.0025)/0.004));} else {f_op=1-0.8410937/(1+sqrt((star_age-0.006)/0.3));}}
#endif
    lum[RT_FREQ_BIN_NUV] = (1-f_op) * evaluate_light_to_mass_ratio_core(star_age, i, pp) * m_sol / UNIT_LUM_IN_SOLAR;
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
    double l_ion = particle_ionizing_luminosity_in_cgs_core(i, pp) / UNIT_LUM_IN_CGS; /* calculate ionizing flux based on actual stellar or BH physics */
    lum[RT_FREQ_BIN_H0] = l_ion; // default to putting everything into a single band //
#if defined(RT_PHOTOION_MULTIFREQUENCY)
    int i_vec[4] = {RT_FREQ_BIN_H0, RT_FREQ_BIN_He0, RT_FREQ_BIN_He1, RT_FREQ_BIN_He2}; // these will all be the same if not using multi-frequency module //
    int k; for(k=0;k<4;k++) {lum[i_vec[k]] = l_ion * All.rt_ion_precalc_stellar_luminosity_fraction[i_vec[k]];} // assign flux appropriately according to pre-tabulated result //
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
KOKKOS_INLINE_FUNCTION int rt_get_lum_band_agn(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(pp[i].Type != 5) {return 0;} // only go forward for BH-type particles
    if(pp[i].Mass <= 0 || !isfinite(pp[i].Mass)) {return 0;} // (P[].Mass is the dynamical-mass SSOT; CellP[].Mass is gas-only and uninitialized for Type 5 sinks)
    int active_check = 0; // default to inactive //
#if defined(SINK_PARTICLES)
    double l_bol = sink_lum_bol_core(pp[i].Sink_Mdot,pp[i].Sink_Mass,i,pp); if(l_bol <= 0) {return 0;} // no accretion luminosity -- no point in going further! (sink_lum_bol takes the accreted sink mass — P[].Sink_Mass — not the dynamical particle mass)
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
KOKKOS_INLINE_FUNCTION int rt_get_lum_band_singlestar(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(pp[i].Type < 4) {return 0;} // only go forward with star or sink-type particles
    if(pp[i].Mass <= 0 || !isfinite(pp[i].Mass)) {return 0;} // (P[].Mass is the dynamical-mass SSOT for stars/sinks; CellP[].Mass is gas-only and uninitialized for non-gas)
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
    lum[RT_FREQ_BIN_H0] = 1e49 * (All.rt_nu_eff_eV[RT_FREQ_BIN_H0]*ELECTRONVOLT_IN_ERGS) / UNIT_LUM_IN_CGS;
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

KOKKOS_INLINE_FUNCTION void rt_get_lum_gas(int target, double *je, struct particle_data *pp, struct gas_cell_data *cell)
{
#ifdef RT_FREEFREE
    int k = RT_FREQ_BIN_FREEFREE;
    double t_eff = cell[target].gas_temperature_at_u(cell[target].InternalEnergyPred); // temperature from the composition the cooling solve stored, or the ionized fallback where none was, nothing fancy, to get the temperature //
    je[k] = rt_absorb_frac_albedo(target, k, pp, cell) * rt_kappa(target,k, pp, cell) * cell[target].Mass * ((4. * 5.67e-5) * t_eff*t_eff*t_eff*t_eff) / UNIT_FLUX_IN_CGS; // blackbody emissivity (Kirchoff's law): account for albedo [absorption opacity], and units //
#endif
}

KOKKOS_INLINE_FUNCTION double stellar_lum_in_band(int i, double E_lower, double E_upper, struct particle_data *pp, struct gas_cell_data *cell)
{
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    double r_sol = pp[i].ProtoStellarRadius_inSolar, l_sol = pp[i].StarLuminosity_Solar; // both protostellar models: cadence-owned luminosity + radius, read stale-by-contract
#elif defined(SINGLE_STAR_SINK_DYNAMICS) // no protostellar-evolution model: generic fits based on mass
    double l_sol=sink_lum_bol_core(0,pp[i].Sink_Mass,i,pp)*UNIT_LUM_IN_SOLAR, m_sol=pp[i].Sink_Mass*UNIT_MASS_IN_SOLAR, r_sol=pow(m_sol,0.738); // L/Lsun, M/Msun, R/Rsun. (Under SINGLE_STAR_SINK_DYNAMICS the relevant mass for the sink luminosity + radius scaling is the accreted sink mass — P[].Sink_Mass — not the dynamical particle mass and definitely not CellP[].Mass which is gas-only.)
#else
    double l_sol=1., r_sol=1.; // nothing usefully defined for the above - default to solar-type stars //
#endif
    double T_eff = 5780. * pow(l_sol/(r_sol*r_sol), 0.25);
    double f = blackbody_lum_frac(E_lower, E_upper, T_eff);
    return f * l_sol / UNIT_LUM_IN_SOLAR;
}

#if defined(CHIMES_STELLAR_FLUXES) && (defined(RADTRANSFER) || defined(RT_USE_GRAVTREE))
KOKKOS_INLINE_FUNCTION double chimes_G0_luminosity(double stellar_age, double stellar_mass) // age in Myr, mass in Msol, return value in Habing units * cm^2
{
  double zeta = 6.5006802e29;
  if (stellar_age < 4.07) {return stellar_mass * exp(89.67 + (0.172 * pow(stellar_age, 0.916)));}
    else {return stellar_mass * zeta * pow(1773082.52 / stellar_age, 1.667) * pow(1.0 + pow(stellar_age / 1773082.52, 28.164), 1.64824);}
}

KOKKOS_INLINE_FUNCTION double chimes_ion_luminosity(double stellar_age, double stellar_mass) // age in Myr, mass in Msol, return value in s^-1
{
  double zeta = 3.2758118e21;
  if (stellar_age < 3.71) {return stellar_mass * exp(107.21 + (0.111 * pow(stellar_age, 0.974)));}
    else {return stellar_mass * zeta * pow(688952.27 / stellar_age, 4.788) * pow(1.0 + pow(stellar_age / 688952.27, 1.124), -17017.50356);}
}

KOKKOS_INLINE_FUNCTION int rt_get_source_luminosity_chimes(int i, int mode, double *lum, double *chimes_lum_G0, double *chimes_lum_ion, struct particle_data *pp, struct gas_cell_data *cell)
{
    {int j; for(j=0;j<CHIMES_LOCAL_UV_NBINS;j++) {chimes_lum_G0[j]=0; chimes_lum_ion[j]=0;}} // callers use these for any active source, not only the stars set below
    int value_to_return = 0;
    value_to_return = rt_get_source_luminosity(i, mode, lum, pp, cell); // call routine as normal for all bands, before adding chimes-specific details
    if( is_galsf_stellar_candidate_type(pp[i].Type, All.ComovingIntegrationOn) && (pp[i].Mass>0) && (pp[i].KernelRadius>0) ) // (P[].Mass is SSOT for stars; CellP[].Mass is gas-only)
    {
        int age_bin, j; double age_Myr=1000.*evaluate_stellar_age_Gyr_core(i, pp), log_age_Myr=log10(age_Myr), stellar_mass=pp[i].Mass*UNIT_MASS_IN_SOLAR;
        if(log_age_Myr < CHIMES_LOCAL_UV_AGE_LOW) {age_bin = 0;} else if (log_age_Myr < CHIMES_LOCAL_UV_AGE_MID) {age_bin = (int) floor(((log_age_Myr - CHIMES_LOCAL_UV_AGE_LOW) / CHIMES_LOCAL_UV_DELTA_AGE_LOW) + 1);} else {
            age_bin = (int) floor((((log_age_Myr - CHIMES_LOCAL_UV_AGE_MID) / CHIMES_LOCAL_UV_DELTA_AGE_HI) + ((CHIMES_LOCAL_UV_AGE_MID - CHIMES_LOCAL_UV_AGE_LOW) / CHIMES_LOCAL_UV_DELTA_AGE_LOW)) + 1);
            if (age_bin > CHIMES_LOCAL_UV_NBINS - 1) {age_bin = CHIMES_LOCAL_UV_NBINS - 1;}}

        for(j=0;j<CHIMES_LOCAL_UV_NBINS;j++) {chimes_lum_G0[j]=0; chimes_lum_ion[j]=0;}
        chimes_lum_G0[age_bin] = chimes_G0_luminosity(age_Myr,stellar_mass) * All.Chimes_f_esc_G0;
        chimes_lum_ion[age_bin] = chimes_ion_luminosity(age_Myr,stellar_mass) * All.Chimes_f_esc_ion;
    }
    return value_to_return;
}
#endif

#undef SET_ACTIVE_RT_CHECK
#endif /* RADTRANSFER || RT_USE_GRAVTREE */
#endif /* GRAVTREE_SOURCE_HOST_OWNER_TU || (GRAVTREE_SOURCE_DEVICE_TU && GRAVTREE_SOURCE_LAZY_SUPPORTED) */
