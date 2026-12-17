/* SGChem chemistry: gas temperature from the energy, dust temperature with the H2 formation on grains. Origin and terms: NOTICE in
   this directory. Host and device code; reads the tables and one ChemCell, nothing else. */
#ifndef CHEM_THERMAL_H
#define CHEM_THERMAL_H

#include "chem_types.h"

/* temperature [K] and adiabatic index of gas with the energy `ekn` per heavy particle over k [K]; linear in the energy and in the share
   of the heavy particles that is H2. An input that is not a number gives NaN, which chem_cooling refuses */
KOKKOS_INLINE_FUNCTION void chem_temperature(const ChemTables &T, double abh2, double abhe, double ekn, double *temp, double *gamma)
{
    double x = abh2 / (1.0 + abhe - abh2);
    if(ekn != ekn || x != x) {*temp = NAN; *gamma = 5.0/3.0; return;} /* no table row for NaN */
    if(ekn < 1 || ekn > 5e4 || abh2 <= 0) {*temp = (2.0/3.0) * ekn; *gamma = 5.0/3.0; return;} /* above 5e4 K no H2 is left */
    if(x < 0) {x = 0;}
    if(x > 1) {x = 1;}
    x *= CHEM_NENERGY_X - 1;
    int i = (int)ekn, j = (int)x;
    if(i > CHEM_NENERGY - 1) {i = CHEM_NENERGY - 1;}
    if(j > CHEM_NENERGY_X - 2) {j = CHEM_NENERGY_X - 2;}
    const double di = ekn - i, dj = x - j;
    const int lo = CHEM_NENERGY * j + i - 1, hi = lo + CHEM_NENERGY;
    const double t1 = T.energy_temp[lo] + (T.energy_temp[lo+1] - T.energy_temp[lo]) * di, t2 = T.energy_temp[hi] + (T.energy_temp[hi+1] - T.energy_temp[hi]) * di;
    const double g1 = T.energy_gamma[lo] + (T.energy_gamma[lo+1] - T.energy_gamma[lo]) * di, g2 = T.energy_gamma[hi] + (T.energy_gamma[hi+1] - T.energy_gamma[hi]) * di;
    *temp = t1 + (t2 - t1) * dj;
    *gamma = g1 + (g2 - g1) * dj;
}

/* share of the internal energy of newly formed H2 that collisions turn into heat before it is radiated; linear in log n, log T and x(H2),
   constant outside the table, but proportional to n below 10 cm^-3 */
KOKKOS_INLINE_FUNCTION double chem_h2_heat_share(const ChemTables &T, double temp, double yn, double abh2)
{
    const double scale = (yn < 10) ? yn / 10 : 1;
    double x[3] = {4 * (std::log10(yn) - 1), 4 * (std::log10(temp) - 1), abh2 / 0.1};
    const int last[3] = {28, 10, 5}, stride[3] = {1, 29, 319};
    int k, place = 0, step[3];
    for(k = 0; k < 3; k++) {
        if(!(x[k] > 0)) {x[k] = 0;}
        if(x[k] > last[k]) {x[k] = last[k];}
        const int i = (int)x[k];
        x[k] -= i; place += i * stride[k]; step[k] = (i < last[k]) ? stride[k] : 0;}
    double f[2];
    for(k = 0; k < 2; k++) {
        const double *a = T.h2_heat + place + k * step[2], *b = a + step[1];
        const double f1 = a[0] + x[0] * (a[step[0]] - a[0]), f2 = b[0] + x[0] * (b[step[0]] - b[0]);
        f[k] = f1 + x[1] * (f2 - f1);}
    return scale * (f[0] + x[2] * (f[1] - f[0]));
}

/* what the energy balance of the grains depends on besides their temperature */
struct ChemDust {
    double yn, temp, abhI, dgr;       /* hydrogen nuclei [cm^-3], gas temperature [K], x(H), dust-to-gas ratio */
    double light;                     /* heating by starlight and CMB [erg cm^-3 s^-1] */
    double gas;                       /* coefficient of the exchange with the gas */
    double h2_rate, h2_heat;          /* H2 formation on grains without sticking and evaporation; energy per H2 left in the grain [erg] */
};

/* heating minus cooling of the grains at the temperature td, its slope, and the H2 formation on them: rate coefficient Rdust [cm^3 s^-1]
   and rate RH2 [cm^-3 s^-1] (Hollenbach & McKee 1979, 1989) */
KOKKOS_INLINE_FUNCTION double chem_dust_balance(const ChemDust &d, double td, double *slope, double *Rdust, double *RH2)
{
    const double td3 = td * td * td, yn2 = d.yn * d.yn, t2 = d.temp * 1e-2;
    const double emission = 4.68e-31 * (td3 * td3) * d.yn * d.dgr, exchange = d.gas * (d.temp - td) * yn2 * d.dgr;
    const double stays = 1 / (1 + 1e4 * std::exp(-6e2 / td)); /* share of the atoms that do not evaporate first */
    const double stick = 1 / (1 + 0.4 * std::sqrt(t2 + td * 1e-2) + 0.2 * t2 + 0.08 * (t2 * t2));
    *Rdust = d.h2_rate * stays * stick;
    *RH2 = *Rdust * d.abhI * yn2;
    const double heat = *RH2 * d.h2_heat;
    *slope = -(6 * emission / td) - d.gas * yn2 * d.dgr - heat * ((1 - stays) * (6e2 / (td * td)) + 2e-2 * stick / std::sqrt(td + d.temp));
    return d.light - emission + exchange + heat;
}

/* dust temperature in thermal balance, from the last one by Newton's method, and the H2 formation at it. Grains do not reach 1500 K:
   they sublimate. Without dust, or in gas hotter than 1e5 K, no H2 forms and min(temp, 1500 K) is stored. */
KOKKOS_INLINE_FUNCTION void chem_dust_temperature(ChemCell &c, double temp, double abhI, double *Rdust, double *RH2)
{
    const ChemTables &T = *c.tab;
    const double highest = 1.5e3, CMB = 2.726 * (1.0 + c.redshift), CMB0 = 2.726;
    *Rdust = *RH2 = 0;
    if(!(c.dust_to_gas_ratio > 1e-8 && temp < 1e5)) {c.tdust = (temp < highest) ? temp : highest; return;}

    const ChemTIdx ti = chem_temp_index(temp, T);
    /* starlight: Mathis et al. 1983 field with the opacities of Ossenkopf & Henning 1994, scaled with the far-UV field; its CMB share at
       z = 0 is taken out and the CMB of the redshift added. 1.7 in single precision as in the Fortran */
    double light = 5.8e-24 * c.chi_isrf - 4.68e-31 * (CMB0*CMB0*CMB0) * (CMB0*CMB0*CMB0);
    if(light < 0) {light = 0;}
    light = light * c.yn * (c.G0_dust / (double)1.7f) + 4.68e-31 * (CMB*CMB*CMB) * (CMB*CMB*CMB) * c.yn;
    const ChemDust d = {c.yn, temp, abhI, c.dust_to_gas_ratio, light * c.dust_to_gas_ratio, chem_CL(T, 14, ti),
        chem_CH(T, 7, ti) * c.dust_to_gas_ratio, (1.0 - c.h2_form_ex - c.h2_form_kin) * 4.48 * CHEM_EV};

    double slope, td = c.tdust; int k;
    if(!(td >= T.tmin)) {td = T.tmin;} /* also NaN */
    for(k = 0; k < 100; k++) {
        const double balance = chem_dust_balance(d, td, &slope, Rdust, RH2); c.st.dust_iterations++;
        double next = td - balance / slope;
        if(!(next >= T.tmin)) {next = T.tmin;}
        if(next > highest) {next = highest;}
        c.tdust = td;
        if(std::fabs(next - td) < 1e-12 * td) {return;}
        td = next;
    }
    /* no convergence: bisection, since the balance falls with the dust temperature */
    c.dust_iter_failed = 1;
    double lo = T.tmin, hi = highest;
    if(chem_dust_balance(d, lo, &slope, Rdust, RH2) <= 0) {hi = lo;}
    else if(chem_dust_balance(d, hi, &slope, Rdust, RH2) >= 0) {lo = hi;}
    for(k = 0; k < 60 && hi - lo > 1e-14 * lo; k++) {
        const double mid = 0.5 * (lo + hi); c.st.dust_iterations++;
        if(chem_dust_balance(d, mid, &slope, Rdust, RH2) > 0) {lo = mid;} else {hi = mid;}
    }
    c.tdust = 0.5 * (lo + hi);
    chem_dust_balance(d, c.tdust, &slope, Rdust, RH2);
}

#endif
