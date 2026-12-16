/* SGChem chemistry: photochemical rates of a cell in a uniform far-UV field behind the extinction AV_ext. Origin and terms: NOTICE in
   this directory. Columns from the gravity tree and fluxes of transported radiation come with the changes that couple them. */
#ifndef CHEM_PHOTO_H
#define CHEM_PHOTO_H

#include "chem_types.h"

/* dust attenuation of the radiation that heats the grains, linear in A_V; 1 without extinction */
KOKKOS_INLINE_FUNCTION double chem_isrf_attenuation(const ChemTables &T, double AV)
{
    if(!(AV > 0)) {return 1;}
    if(AV >= CHEM_NCHI) {return T.chi[CHEM_NCHI-1];}
    const int i = (int)AV;
    const double lo = (i == 0) ? 1 : T.chi[i-1];
    return lo + (AV - i) * (T.chi[i] - lo);
}

/* place in a column density grid: entry 0 is no column, then steps of 0.2 dex from 10^first to entry `last` */
KOKKOS_INLINE_FUNCTION int chem_shielding_index(const double *grid, int last, double first, double column, double *d)
{
    *d = 0;
    if(!(column > grid[1])) {return 0;}
    if(column >= grid[last]) {return last;}
    const double lg = std::log10(column);
    int i = 1 + (int)((lg - first) / 0.2);
    if(i > last - 1) {i = last - 1;}
    *d = (lg - std::log10(grid[i])) / 0.2;
    return i;
}

/* shielding of CO by itself and by H2 for column densities [cm^-2] (Visser et al. 2009), linear in the logarithms */
KOKKOS_INLINE_FUNCTION double chem_co_shielding(const ChemTables &T, double N_co, double N_h2)
{
    double dc, dh, f[2]; int k;
    const int i = chem_shielding_index(T.vis_co, CHEM_NVIS_CO-1, 10, N_co, &dc), j = chem_shielding_index(T.vis_h2, CHEM_NVIS_H2-1, 15, N_h2, &dh);
    for(k = 0; k < 2; k++) {
        const double *row = T.vis_factor + i + ((k && dc != 0) ? 1 : 0);
        f[k] = std::log10(row[CHEM_NVIS_CO * j]);
        if(dh != 0) {f[k] = (1 - dh) * f[k] + dh * std::log10(row[CHEM_NVIS_CO * (j+1)]);}}
    return std::pow(10.0, (1 - dc) * f[0] + dc * f[1]);
}

/* fills c.phrates (entry k-1 holds rate k of the Fortran), c.G_dust, c.chi_isrf and c.fshield_CO. Rate 1 is without the self-shielding
   of H2. Called once per solve */
KOKKOS_INLINE_FUNCTION void chem_photo_rates(ChemCell &c, double abh2, double abco)
{
    const ChemTables &T = *c.tab; const double AV = c.AV_ext, *p = T.phtab; double *ph = c.phrates; int k;
    for(k = 0; k < CHEM_NPHTAB; k++) {ph[k] = 0;}
    c.G_dust = 0; c.fshield_CO = 1; c.chi_isrf = chem_isrf_attenuation(T, AV);
    if(c.G0 == 0) {return;}

    const double f_lw = std::exp(-3.5 * AV), f25 = std::exp(-2.5 * AV);
    c.fshield_CO = chem_co_shielding(T, abco * (c.dl * c.yn), abh2 * (c.dl * c.yn));
    ph[0] = p[0] * c.G0_LW * f_lw;             /* H2 + photon -> 2 H */
    ph[9] = p[9] * c.G0 * c.fshield_CO * f25;  /* CO */
    for(k = 37; k < 45; k++) {ph[k] = p[k] * c.G0;} /* ionization of H, He, He+, H2 (38-41) and its heat (42-45): no dust within the cell */
#if (CHEMISTRYNETWORK == 17)
    const double f05 = std::exp(-0.5 * AV), f19 = std::exp(-1.9 * AV);
    ph[3] = p[3] * c.G0 * f05; ph[7] = p[7] * c.G0 * f05; /* H-, and its heat */
    ph[4] = p[4] * c.G0 * f19; ph[8] = p[8] * c.G0 * f19; /* H2+, and its heat */
    ph[34] = p[34] * c.G0_LW * f_lw;           /* HD */
#endif
    c.G_dust = c.f_rsc * c.G0 * f25;
}

#endif
