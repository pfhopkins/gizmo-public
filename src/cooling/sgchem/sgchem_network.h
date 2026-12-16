/* SGChem chemistry: what the code around the solver needs to know about the species of a network. Origin and terms: NOTICE in this
   directory. `ab` is the species array of sgchem_consts.h. */
#ifndef SGCHEM_NETWORK_H
#define SGCHEM_NETWORK_H

#include "chem_types.h"

/* molecular weight of species slot k. A function with a local table: device code cannot index a namespace-scope array */
KOKKOS_INLINE_FUNCTION double sgchem_trac_molwt(int k)
{
#if (CHEMISTRYNETWORK == 17)
    constexpr double w[] = {2.0, 1.0, 28.0, 4.0, 4.0, 2.0, 3.0}; /* H2, H+, CO, He+, He++, D+, HD */
#else
    constexpr double w[] = {2.0, 1.0, 28.0};                     /* H2, H+, CO */
#endif
    static_assert(sizeof(w)/sizeof(w[0]) == TRAC_NUM, "sgchem_trac_molwt must list TRAC_NUM species");
    return w[k];
}

/* electrons per hydrogen nucleus as the network counts them: carbon not in CO and silicon are singly ionized */
KOKKOS_INLINE_FUNCTION double sgchem_electrons(const double *ab, const ChemCell &c)
{
    double cplus = c.abundc - ab[ICO];
    if(cplus < 0) {cplus = 0;}
    double x = ab[IHP] + cplus + c.abundsi;
#if (CHEMISTRYNETWORK == 17)
    x += ab[IHEP] + 2.0 * ab[IHEPP];
    if(c.abundD > 0) {x += ab[IDP];}
#endif
    return x;
}

/* scale nk species k[], each with n[] atoms of one element, down so that together they hold at most `pool` of it */
KOKKOS_INLINE_FUNCTION void sgchem_clamp_group(double *ab, const int *k, const double *n, int nk, double pool)
{
    double sum = 0; int i;
    if(pool < 0) {pool = 0;}
    for(i = 0; i < nk; i++) {sum += n[i] * ab[k[i]];}
    if(sum > pool && sum > 0) {const double f = pool / sum; for(i = 0; i < nk; i++) {ab[k[i]] *= f;}}
}

/* the species cannot hold more of an element than the gas phase does: enrichment and mixing change the element abundances
   between two solves. Hydrogen last, because the other clamps only lower the species that hold it. */
KOKKOS_INLINE_FUNCTION void sgchem_clamp_pools(double *ab, const ChemCell &c)
{
    {const int k[] = {ICO}; const double n[] = {1}; sgchem_clamp_group(ab, k, n, 1, (c.abundc < c.abundo) ? c.abundc : c.abundo);}
#if (CHEMISTRYNETWORK == 17)
    {const int k[] = {IHEP, IHEPP}; const double n[] = {1, 1}; sgchem_clamp_group(ab, k, n, 2, c.abhe);}
    {const int k[] = {IDP, IHD}; const double n[] = {1, 1}; sgchem_clamp_group(ab, k, n, 2, c.abundD);}
    {const int k[] = {IH2, IHP, IHD}; const double n[] = {2, 1, 1}; sgchem_clamp_group(ab, k, n, 3, 1.0);}
#else
    {const int k[] = {IH2, IHP}; const double n[] = {2, 1}; sgchem_clamp_group(ab, k, n, 2, 1.0);}
#endif
}

#endif
