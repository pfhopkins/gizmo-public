/* SGChem chemistry: radiative heating and cooling of networks 5 and 17. Origin and terms: NOTICE in this directory.
   Rates are cooling rates per volume [erg cm^-3 s^-1]: heating is negative. Their numbers, and those of the coefficients chem_CL(k), are
   those of the SGChem Fortran. Terms of the Fortran for species that both networks hold at zero (H2O, OH, C, Si) are left out. */
#ifndef CHEM_COOLING_H
#define CHEM_COOLING_H

#include "chem_types.h"

/* abundances per hydrogen nucleus that cool the gas. Network 5 does not follow helium; its he, hep, hepp are ignored */
struct ChemCoolants {double h2, o, co, cp, sip, e, hp, h, hd, he, hep, hepp;};

/* CO cooling at one column density: low-density rate per H2, rate in LTE, density of half the low-density rate, exponent; vibrational LTE rate */
struct ChemCO {double L0, lte, n05, alpha, vib_lte;};

KOKKOS_INLINE_FUNCTION double chem_co_interpolate(const double *table, const double *step, int width, int row, double dt, int j, double dj)
{
    const double *v = table + (size_t)width * row + j, *s = step + (size_t)width * row + j;
    const double v1 = v[0] + dt * s[0];
    return (j == width - 1) ? v1 : v1 + (v[1] + dt * s[1] - v1) * dj;
}

/* temp >= 5 K; N = log10 of the CO column density per velocity [cm^-2 (km/s)^-1] (Neufeld & Kaufman 1993 form) */
KOKKOS_INLINE_FUNCTION ChemCO chem_co_cooling(const ChemTables &T, double temp, double N)
{
    ChemCO r; int row = 0, j = 0; double dt = 0, dj = 0;
    if(temp >= T.co_temp[CHEM_NTCO-1]) {row = CHEM_NTCO - 1;} else {row = (int)temp - 5; dt = temp - (int)temp;}
    if(N >= T.co_column[CHEM_NCDCO-1]) {j = CHEM_NCDCO - 1;} else if(N > T.co_column[0]) {j = (int)(10 * N - 144) - 1; dj = (N - T.co_column[j]) / 0.1;}
    r.L0 = std::pow(10.0, -(T.co_L0[row] + dt * T.dco_L0[row]));
    r.lte = std::pow(10.0, -chem_co_interpolate(T.co_lte, T.dco_lte, CHEM_NCDCO, row, dt, j, dj));
    r.n05 = std::pow(10.0, chem_co_interpolate(T.co_n05, T.dco_n05, CHEM_NCDCO, row, dt, j, dj));
    r.alpha = chem_co_interpolate(T.co_alpha, T.dco_alpha, CHEM_NCDCO, row, dt, j, dj);

    row = j = 0; dt = dj = 0;
    if(temp >= T.co_vib_temp[CHEM_NTCO_VIB-1]) {row = CHEM_NTCO_VIB - 1;} else if(temp > T.co_vib_temp[0]) {row = (int)temp - 100; dt = temp - (int)temp;}
    if(N >= T.co_vib_column[CHEM_NCDCO_VIB-1]) {j = CHEM_NCDCO_VIB - 1;} else if(N > T.co_vib_column[0]) {j = (int)(10 * N - 129) - 1; dj = (N - T.co_vib_column[j]) / 0.1;}
    r.vib_lte = std::pow(10.0, -chem_co_interpolate(T.co_vib_lte, T.dco_vib_lte, CHEM_NCDCO_VIB, row, dt, j, dj)) * std::exp(-3.08e3 / temp);
    return r;
}

/* rotational cooling per CO and collision partner */
KOKKOS_INLINE_FUNCTION double chem_co_rotation(const ChemCO &r, double n)
{
    return 1 / ((1 / r.L0) + (n / r.lte) + (1 / r.L0) * (1 - r.n05 * r.L0 / r.lte) * std::pow(n / r.n05, r.alpha));
}

/* share of the H2 line cooling that escapes; N: H2 column density per velocity, passed in [cm^-2 (cm/s)^-1] */
KOKKOS_INLINE_FUNCTION double chem_h2_escape(const ChemTables &T, double temp, double N)
{
    const double lgN = std::log10(N), lgT = std::log10(temp); const int last = CHEM_NH2OP - 1;
    if(!(lgN > T.h2_opac_column[0])) {return 1;}
    if(lgN >= T.h2_opac_column[last]) {return 0;}
    int i = 0, j = (int)(10 * (lgN - 17.0)); double dT = 0;
    if(j > last - 1) {j = last - 1;}
    const double dN = (lgN - T.h2_opac_column[j]) / (T.h2_opac_column[j+1] - T.h2_opac_column[j]);
    if(lgT >= T.h2_opac_temp[last]) {i = last;}
    else if(lgT > T.h2_opac_temp[0]) {
        i = (int)((lgT - 1.5) / (double)0.03f);
        if(i >= last) {i = last;} /* the single-precision step gives the last row just below its temperature: no row after it */
        else {dT = (lgT - T.h2_opac_temp[i]) / (T.h2_opac_temp[i+1] - T.h2_opac_temp[i]);}}
    const double *a = T.h2_opac + CHEM_NH2OP * j + i, *b = a + CHEM_NH2OP; const int step = (dT > 0) ? 1 : 0;
    const double o1 = a[0] + dT * (a[step] - a[0]), o2 = b[0] + dT * (b[step] - b[0]);
    return std::pow(10.0, o1 + dN * (o2 - o1));
}

/* metal cooling over n_H^2 in collisional ionization equilibrium (Wiersma et al. 2009), from the mass fractions m[] of C N O Ne Mg Si S Ca Fe.
   The decimals without more digits in the Fortran are single precision there */
KOKKOS_INLINE_FUNCTION double chem_metal_cooling(const ChemTables &T, double temp, const double m[CHEM_NMETAL])
{
    const double solar[CHEM_NMETAL] = {(double)2.07e-3f, (double)8.36e-4f, (double)5.49e-3f, (double)1.41e-3f, (double)5.91e-4f,
                                       (double)6.83e-4f, (double)4.09e-4f, (double)6.44e-5f, (double)1.10e-3f};
    const double at = (CHEM_NTMETAL - 1) * (std::log10(temp) - 2.0) / (double)6.98185f;
    int i = 0, k; double d = 0, sum = 0;
    if(at != at) {return at;} /* NaN stays NaN */
    if(at >= CHEM_NTMETAL - 2) {i = CHEM_NTMETAL - 3; d = 1;} /* as in the Fortran: constant above the row before the last, 1e9 K; also +inf */
    else if(at >= 0) {i = (int)at; d = at - i;}
    for(k = 0; k < CHEM_NMETAL; k++) {const double *t = T.metal_cool + CHEM_NTMETAL * k + i; sum += std::pow(10.0, (1 - d) * t[0] + d * t[1]) * m[k] / solar[k];}
    return sum;
}

/* rate of absorption and stimulated emission of a line (Einstein A, energy) in a black body of temperature T_rad */
KOKKOS_INLINE_FUNCTION double chem_stimulated(double A, double energy, double T_rad)
{
    const double x = energy / (CHEM_KBOLTZ * T_rad);
    return (x < 5) ? A / (std::exp(x) - 1) : 0;
}

/* net emission of a line between two levels with g1/g0 = 2, per atom: collisions up and down, escaping A, CMB */
KOKKOS_INLINE_FUNCTION double chem_two_levels(double c10, double c01, double A, double stim, double energy)
{
    const double down = c10 + A + stim, up = c01 + 2 * stim, n0 = down / (down + up), n1 = up / (down + up);
    return ((A + stim) * n1 - 2 * stim * n0) * energy;
}

/* net emission of the fine-structure lines of neutral oxygen per atom, for the de-excitation rates by collisions c10, c20, c21 */
KOKKOS_INLINE_FUNCTION double chem_oxygen_lines(double temp, double CMB, double c10, double c20, double c21)
{
    const double k = 1.38066e-16; /* double precision here in the Fortran, unlike CHEM_KBOLTZ */
    const double A10 = 8.865e-5, A20 = 1.275e-10, A21 = 1.772e-5, E10 = 2.2771e2 * k, E21 = 9.886e1 * k, E20 = E10 + E21;
    const double s10 = chem_stimulated(A10, E10, CMB), s20 = chem_stimulated(A20, E20, CMB), s21 = chem_stimulated(A21, E21, CMB);
    const double r01 = 0.6 * c10 * std::exp(-E10 / (CHEM_KBOLTZ * temp)) + 0.6 * s10, r02 = 0.2 * c20 * std::exp(-E20 / (CHEM_KBOLTZ * temp)) + 0.2 * s20;
    const double r12 = (1.0/3.0) * c21 * std::exp(-E21 / (CHEM_KBOLTZ * temp)) + (1.0/3.0) * s21;
    const double r10 = c10 + A10 + s10, r20 = c20 + A20 + s20, r21 = c21 + A21 + s21;
    double n0 = 1, n1 = 0, n2 = 0;
    if(r01 >= 1e-40) { /* statistical equilibrium of the three levels */
        const double a1 = r01 + r02, a2 = -r10, a3 = -r20, b1 = r01, b2 = -(r10 + r12), b3 = r21;
        n2 = -a1 * (a1 * b2 - b1 * a2) / ((a1 - a2) * (a1 * b3 - b1 * a3) - (a1 - a3) * (a1 * b2 - b1 * a2));
        n1 = (a1 / (a1 - a2)) - ((a1 - a3) / (a1 - a2)) * n2;
        n0 = 1 - n1 - n2;}
    return ((A10 + s10) * E10 * n1 + ((A20 + s20) * E20 + (A21 + s21) * E21) * n2) - ((0.6 * s10 * E10 + 0.2 * s20 * E20) * n0 + (1.0/3.0) * s21 * E21 * n1);
}

/* all terms at the gas temperature `temp`: fills rates[CHEM_NRATES] and their sum; length: for the column densities within the cell [cm].
   at_cmb: second call at the CMB temperature, whose sum the caller subtracts: without grains, cosmic rays and photoelectric heating.
   Returns 0, or 1 for an unphysical temperature (not positive, NaN or infinite) and 2 for an unphysical H2 abundance, then also in c.cool_func_failed.
   Above 1e8 cm^-3 of dusty gas the grains have the temperature of the gas, and c.tdust is set to it. */
KOKKOS_INLINE_FUNCTION int chem_cooling(ChemCell &c, const ChemCoolants &x, double temp, double length, int at_cmb, double rates[CHEM_NRATES], double *total)
{
    const ChemTables &T = *c.tab; const double yn = c.yn, yn2 = yn * yn, CMB = 2.726 * (1.0 + c.redshift); int k;
    for(k = 0; k < CHEM_NRATES; k++) {rates[k] = 0;}
    *total = 0;
    const ChemTIdx ti = chem_temp_index(temp, T);
    if(ti.flag_bad || temp == HUGE_VAL) {c.cool_func_failed = 1; return 1;}
    if(!(x.h2 >= 0 && x.h2 <= 0.5 + 1e-6)) {c.cool_func_failed = 1; return 2;}
    const auto CL = [&](int number) {return chem_CL(T, number, ti);};

    double he = x.he, hep = x.hep, hepp = x.hepp;
#if (CHEMISTRYNETWORK == 5) /* helium in collisional ionization equilibrium */
    he = c.abhe; hep = hepp = 0;
    if(temp >= 1e7) {he = 0; hepp = c.abhe;}
    else if(temp > 1e4) {
        const double at = 50 * (std::log10(temp) - 4.0) / 3.0; int i = (int)at;
        if(i > CHEM_NTHE - 2) {i = CHEM_NTHE - 2;}
        const double d = at - i;
        he = c.abhe * ((1 - d) * T.he0[i] + d * T.he0[i+1]);
        hep = c.abhe * ((1 - d) * T.he1[i] + d * T.he1[i+1]);
        hepp = c.abhe - he - hep;}
#endif
    const double n_h2 = x.h2 * yn, n_h = x.h * yn, n_e = x.e * yn, n_hp = x.hp * yn, n_he = he * yn;

    /* 1: exchange with the grains */
    if(!at_cmb) {
        if(c.dust_to_gas_ratio > 0 && yn > 1e8 / std::pow(c.dust_to_gas_ratio, 1.5)) {
            c.tdust = (temp < 1.5e3) ? temp : 1.5e3;
            const double td3 = c.tdust * c.tdust * c.tdust;
            rates[1-1] = 4.68e-31 * (td3 * td3) * yn * c.dust_to_gas_ratio;
        } else {rates[1-1] = CL(14) * (temp - c.tdust) * yn2 * c.dust_to_gas_ratio;}}

    /* 2: lines of H2 */
    if(n_h2 > 0) {
        const double lte = CL(1), low = n_h * CL(4) + n_h2 * CL(5) + n_he * CL(64) + n_hp * CL(65) + n_e * CL(66);
        rates[2-1] = (low < 1e-4 * lte) ? low * n_h2 : n_h2 * lte / (1 + lte / low);
        if(yn >= 1e8) { /* column within the length, or within one thermal line width of the velocity gradient */
            const double jeans = n_h2 / (std::sqrt(CHEM_KBOLTZ * temp / CHEM_PROTONMASS) / length), gradient = n_h2 / std::fabs(c.divv);
            rates[2-1] *= chem_h2_escape(T, temp, (gradient < jeans) ? gradient : jeans);}}

    /* 3: metals in collisional ionization equilibrium; 25-27: excitation of H, He, He+; 28: free-free */
    rates[3-1] = chem_metal_cooling(T, temp, c.metals) * yn2;
    rates[25-1] = CL(52) * n_h * n_e;
    rates[26-1] = CL(59) * n_he * n_e + CL(60) * hep * yn * (n_e * n_e);
    rates[27-1] = CL(61) * hep * yn * n_e;
    if(temp >= 100) {rates[28-1] = CL(62) * (x.hp + hep) * yn * n_e + CL(63) * hepp * yn * n_e;}

    /* 7, 21, 22: rotational and 8, 9, 24: vibrational lines of CO, 13CO and C18O */
    if(x.co > 1e-5 * c.abundo) {
        const double share[3] = {1, 1e-2, 2e-3}, lg_share[3] = {0, 2.0, 2.69897}; const int rot[3] = {7, 21, 22}, vib[3] = {8, 9, 24};
        const double largest = T.co_column[CHEM_NCDCO-1], N = (c.divv == 0) ? largest + 3 : std::log10(x.co * yn / (1e-5 * std::fabs(c.divv)));
        const double t = (temp > T.co_temp[0]) ? temp : T.co_temp[0], cold = (temp > T.co_temp[0]) ? 1 : std::exp(-1e1 / temp) / std::exp(-1e1 / 5e0);
        const double n_rot = n_h2 + std::sqrt(2.0) * n_h + 0.5 * n_he, n_vib = n_h2 + n_h, L0_vib = CL(12) * x.h2 + CL(13) * x.h;
        ChemCO r = {0, 0, 0, 0, 0};
        for(k = 0; k < 3; k++) {
            double Nk = N - lg_share[k];
            if(Nk > largest) {Nk = largest;}
            if(k == 0 || N > T.co_column[0]) {r = chem_co_cooling(T, t, Nk);} /* thin: the rates of CO for all three */
            if(n_rot > 0) {rates[rot[k]-1] = share[k] * x.co * n_rot * yn * chem_co_rotation(r, n_rot) * cold;}
            if(n_vib > 0 && temp >= 100) {rates[vib[k]-1] = share[k] * x.co * yn * n_vib / ((1 / L0_vib) + (n_vib / r.vib_lte));}}}

    if(!at_cmb) {
        /* 11: ionization by cosmic rays, 20 eV each */
        rates[11-1] = -3.2e-11 * (n_h2 + n_h) * c.cosmic_ray_ion_rate;
        /* 12: photoelectric heating by small grains, less the cooling by recombination on them (Bakes & Tielens 1994, Wolfire et al. 2003) */
        const double charge = c.G_dust * CL(16);
        if(c.G_dust != 0 && c.dust_to_gas_ratio >= 1e-8 && n_e >= 1e-9 * charge) {
            const double q = charge / n_e, efficiency = 4.9e-2 / (1 + 4e-3 * std::pow(q, (double)0.73f)) + CL(17) / (1 + 2e-4 * q);
            rates[12-1] = -1.3e-24 * efficiency * c.G_dust * yn * c.dust_to_gas_ratio + c.dust_to_gas_ratio * CL(76) * std::pow(q, CL(75)) * x.e * yn2;}}

    /* 13, 16, 17: fine-structure lines of O, C+, Si+ */
    if(x.o > 1e-5 * c.abundo) {
        const double c10 = CL(18) * n_h + CL(21) * n_h2 + CL(24) * n_e + CL(27) * n_hp, c20 = CL(19) * n_h + CL(22) * n_h2 + CL(25) * n_e + CL(28) * n_hp;
        const double c21 = CL(20) * n_h + CL(23) * n_h2 + CL(26) * n_e + CL(29) * n_hp;
        if(c10 != 0 || c20 != 0 || c21 != 0) {rates[13-1] = chem_oxygen_lines(temp, CMB, c10, c20, c21) * x.o * yn;}}
    const double k_line = 1.38066e-16;
    const double c_cp = CL(45) * n_h + CL(46) * n_h2 + CL(47) * n_e, c_sip = CL(49) * n_h + CL(50) * n_e;
    if(c_cp != 0 && x.cp > 1e-5 * c.abundc) {
        const double A = 2.291e-6, E = 9.125e1 * k_line, n = yn * x.cp;
        const double jeans = n / (std::sqrt(CHEM_KBOLTZ * temp / (6.0 * CHEM_PROTONMASS)) / length), gradient = n / std::fabs(c.divv);
        const double escape = 1 / (1 + 3 * (7.2e-13 * ((jeans < gradient) ? jeans : gradient)));
        rates[16-1] = chem_two_levels(c_cp, CL(48) * c_cp, A * escape, chem_stimulated(A, E, CMB), E) * x.cp * yn;}
    if(c_sip != 0 && x.sip > 1e-5 * c.abundsi) {
        const double A = 2.17e-4, E = 4.1224e2 * k_line;
        rates[17-1] = chem_two_levels(c_sip, CL(51) * c_sip, A, chem_stimulated(A, E, CMB), E) * x.sip * yn;}

    /* 18: Compton scattering off the CMB */
    rates[18-1] = 1.017e-37 * ((CMB * CMB) * (CMB * CMB)) * (temp - CMB) * n_e;
    /* 19: HD, excited by H */
    if(x.hd > 0) {
        double lg = 0, scale = 1;
        if(yn >= 1e8) {lg = 8;} else if(n_h < 1) {scale = n_h;} else {lg = std::log10(n_h);}
        rates[19-1] = std::pow(10.0, CL(53) + lg * (CL(54) + lg * (CL(55) + lg * (CL(56) + lg * CL(57))))) * (x.hd * yn) * scale;}
    /* 20: continuum induced by collisions of H2, with an opacity cutoff */
    double tau = std::pow(yn / 1.4e16, 2.8);
    if(tau < 1e-5) {tau = 1e-5;}
    const double escape = (1 - std::exp(-tau)) / tau;
    rates[20-1] = CL(58) * yn * (2.0 * n_h2) * ((escape < 1) ? escape : 1);

    for(k = 0; k < CHEM_NRATES; k++) {*total += rates[k];}
    return 0;
}

#endif
