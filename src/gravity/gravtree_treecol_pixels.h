/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* GALSF_RESOLVEDISM_TREECOL_PIXELS: column of dust-weighted gas in each HEALPix direction around a gas cell, summed in the gravity
   walk. Shared by the node moments and the host and device walks. */
#ifndef GRAVTREE_TREECOL_PIXELS_H
#define GRAVTREE_TREECOL_PIXELS_H
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS

#include "../mesh/kernel.h" /* kernel_gravity */
#include "../radiation/rt_functions.h" /* return_dust_to_metals_ratio_vs_solar and the dust temperature it calls, with device bodies */

/* gas mass times the dust-to-gas ratio relative to solar; zero for anything but gas with metals */
KOKKOS_INLINE_FUNCTION double treecol_pixels_dust_mass(int i, double mass, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(pp[i].Type != 0 || !(pp[i].Metallicity[0] > 0)) {return 0;}
    return mass * pp[i].Metallicity[0] / All.SolarAbundances[0] * return_dust_to_metals_ratio_vs_solar(i, 0, pp, cell);
}

/* read-only form for eager leaf-pack fills (never mutates CellP[i].Dust_Temperature) */
KOKKOS_INLINE_FUNCTION double treecol_pixels_dust_mass_readonly(int i, double mass, struct particle_data *pp, struct gas_cell_data *cell)
{
    if(pp[i].Type != 0 || !(pp[i].Metallicity[0] > 0)) {return 0;}
    return mass * pp[i].Metallicity[0] / All.SolarAbundances[0] * return_dust_to_metals_ratio_vs_solar_readonly(i, 0, pp, cell);
}

/* HEALPix RING pixel at nside = 1 (Gorski et al. 2005) from z = cos(theta) and tt = phi/(pi/2) in [0,4]; -1 within margin of an equatorial edge */
KOKKOS_INLINE_FUNCTION int treecol_hpx12_from_angles(double z, double tt, double margin)
{
    if(fabs(z) > 2.0/3.0) {return ((z > 0) ? 0 : 8) + ((int) tt) % 4;}
    double a = 0.5 + tt - z * 0.75, b = 0.5 + tt + z * 0.75, fa = floor(a), fb = floor(b);
    if(margin > 0 && (a - fa < margin || a - fa > 1 - margin || b - fb < margin || b - fb > 1 - margin)) {return -1;}
    int jp = (int) fa, jm = (int) fb;
    return 4 * (1 + jp - jm) + ((jp < jm) ? jp : jm) % 4;
}

/* pixel of the direction d: polynomial atan (error < 1e-8) away from the pixel edges and the x and y axes, atan2 near them */
KOKKOS_INLINE_FUNCTION int treecol_hpx12_pixel(const Vec3<double> &d)
{
    double x = d[0], y = d[1], ax = fabs(x), ay = fabs(y), r = sqrt(x * x + y * y + d[2] * d[2]);
    if(!(r > 0)) {return 0;}
    if(ax > 1e-6 * ay && ay > 1e-6 * ax)
    {
        double t = (ay > ax) ? ax / ay : ay / ax, q = t * t;
        double phi = t * (0.9999999975460201 + q * (-0.3333328229551207 + q * (0.1999823064037613 + q * (-0.14261573680246378 + q * (0.10940198964830647
            + q * (-0.0837206394697871 + q * (0.05746355782881671 + q * (-0.030717508884063723 + q * (0.010680719435017704 + q * (-0.0017437011413061324))))))))));
        if(ay > ax) {phi = 0.5 * M_PI - phi;}
        if(x < 0) {phi = M_PI - phi;}
        if(y < 0) {phi = 2.0 * M_PI - phi;}
        int ip = treecol_hpx12_from_angles(d[2] / r, phi * (2.0 / M_PI), 4e-7);
        if(ip >= 0) {return ip;}
    }
    double phi = atan2(y, x); if(phi < 0) {phi += 2.0 * M_PI;}
    return treecol_hpx12_from_angles(d[2] / r, phi / (0.5 * M_PI), 0);
}

/* one accepted source (leaf or node) at distance r inside TreeColShieldingLength: its dust-weighted mass spread over the pixel of its mass
   centre; 1/r^2 softened with the gravity kernel of size h (the larger of the pair's), without the short-range truncation */
KOKKOS_INLINE_FUNCTION void treecol_pixels_accumulate(double *column, const Vec3<double> &dr, double r, double h, double dustmass)
{
    if(!(dustmass > 0) || !(r > 0)) {return;}
    if(All.TreeColShieldingLength > 0 && r * All.cf_atime >= All.TreeColShieldingLength) {return;}
    const double h_inv = (r < h) ? 1.0 / h : 0;
    const double w = (r < h) ? r * kernel_gravity(r * h_inv, h_inv, h_inv * h_inv * h_inv, 1) : 1.0 / (r * r);
    column[treecol_hpx12_pixel(dr)] += dustmass * w * (TREECOL_PIXELS_N / (4.0 * M_PI));
}

#endif
#endif
