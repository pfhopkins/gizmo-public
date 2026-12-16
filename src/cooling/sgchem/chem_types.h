/* SGChem chemistry: types shared by the rate, cooling and solver layers. Origin and terms: NOTICE in this directory.
   Conventions: species slots are the 0-based macros of sgchem_consts.h; the rate and cooling tables keep the 1-based numbers of
   the SGChem Fortran (chem_CH(k), chem_CL(k)), so a rate can be looked up there and in the papers under one number.
   Everything the solver changes sits in ChemCell; the tables are built once and only read, by host and device code alike. */
#ifndef CHEM_TYPES_H
#define CHEM_TYPES_H

#include <cmath>
#include <cstddef>
#ifndef KOKKOS_INLINE_FUNCTION /* standalone tests include this header without Kokkos */
#define KOKKOS_INLINE_FUNCTION inline
#endif
#include "sgchem_consts.h"

/* ---- table dimensions ---- */
#define CHEM_NMD      10000  /* temperatures, uniform in log10 T from 1 to 1e8 K */
#define CHEM_NCHTAB   173    /* temperature-dependent rate coefficients, ch1..ch173 */
#define CHEM_NCLTAB   76     /* temperature-dependent cooling coefficients, cl1..cl76 */
#define CHEM_NCRTAB   13     /* cosmic-ray ionization and dissociation rates relative to the primary rate of H */
#define CHEM_NCRPHOT  12     /* rates of the photons that cosmic rays induce */
#define CHEM_NPHTAB   54     /* photochemical rates */
#define CHEM_NCONST   91     /* constant rate coefficients, cst1..cst91 */
#define CHEM_NRATES   28     /* radiative heating and cooling terms */
#if (CHEMISTRYNETWORK == 17)
#define CHEM_NRATES_CHEM 22  /* chemical heating and cooling terms */
#else
#define CHEM_NRATES_CHEM 6
#endif

/* ---- constants of the SGChem Fortran ----
   The Fortran writes these without a d exponent, so they are single-precision numbers there, up to 5e-8 relative away from the
   decimals. The rate fits are compared with it at 1e-12, so the same rounded values are used, not declarations/constants.h. */
#define CHEM_EV         ((double)1.60219e-12f)
#define CHEM_KBOLTZ     ((double)1.38066e-16f)
#define CHEM_PROTONMASS ((double)1.6726e-24f)

/* ---- the tables: pointers to memory owned by the code that builds them ---- */
struct ChemTables {
    const double *temptab;                    /* [CHEM_NMD] temperatures [K] */
    const double (*chtab)[CHEM_NCHTAB];       /* [CHEM_NMD][CHEM_NCHTAB] rate coefficients */
    const double (*dtchtab)[CHEM_NCHTAB];     /* their slopes to the next temperature */
    const double (*cltab)[CHEM_NCLTAB];       /* [CHEM_NMD][CHEM_NCLTAB] cooling coefficients */
    const double (*dtcltab)[CHEM_NCLTAB];
    const double *crtab, *crphot, *phtab, *cst; /* [CHEM_NCRTAB], [CHEM_NCRPHOT], [CHEM_NPHTAB], [CHEM_NCONST] */
    double dtlog, tmin, tmax;                 /* spacing in log10 T, first and last temperature [K] */
};

/* row of the tables for a temperature */
struct ChemTIdx {
    int itemp;       /* 1-based row, 1..CHEM_NMD */
    double dtemp;    /* distance from the row's temperature [K]; 0 outside the table */
    double temp;     /* temperature used */
    int flag_bad;    /* 1: the temperature was not positive */
};

KOKKOS_INLINE_FUNCTION ChemTIdx chem_temp_index(double temp, const ChemTables &T)
{
    ChemTIdx r; r.flag_bad = 0; r.dtemp = 0; r.temp = temp;
    if(!(temp > 0)) {r.itemp = 1; r.temp = T.tmin; r.flag_bad = 1; return r;} /* also catches NaN */
    if(temp <= T.tmin) {r.itemp = 1; return r;}
    if(temp >= T.tmax) {r.itemp = CHEM_NMD; return r;}
    r.itemp = (int)(std::log10(temp) / T.dtlog) + 1;
    if(r.itemp < 1) {r.itemp = 1;}
    if(r.itemp > CHEM_NMD) {r.itemp = CHEM_NMD;}
    r.dtemp = temp - T.temptab[r.itemp - 1];
    return r;
}

/* rate and cooling coefficient k (1-based) at the indexed temperature, linear between the rows */
KOKKOS_INLINE_FUNCTION double chem_CH(const ChemTables &T, int k, const ChemTIdx &ti)
{
    return T.chtab[ti.itemp-1][k-1] + ti.dtemp * T.dtchtab[ti.itemp-1][k-1];
}
KOKKOS_INLINE_FUNCTION double chem_CL(const ChemTables &T, int k, const ChemTIdx &ti)
{
    return T.cltab[ti.itemp-1][k-1] + ti.dtemp * T.dtcltab[ti.itemp-1][k-1];
}

/* ---- counters of one cell's solve; the caller sums them ---- */
struct ChemStats {
    long substeps, retries, rhs_evals, solver_steps; /* substeps taken and repeated, right-hand sides, solver steps */
    long floor_hits, nan_states;                     /* abundances raised to the floor, states that were not finite */
    long excess_species[NSPEC];                      /* per species: more of an element than the cell holds */
    long failure_retries, dust_iterations;           /* solver failures repeated, iterations for the dust temperature */
};

/* ---- one cell: inputs, options and the state that changes during the solve ---- */
struct ChemCell {
    /* gas */
    double yn;                  /* hydrogen nuclei [cm^-3] */
    double dl;                  /* shielding length [cm] */
    double divv;                /* velocity divergence [s^-1] */
    double redshift;            /* for the CMB temperature */
    /* gas-phase elements per hydrogen nucleus */
    double abhe, abundc, abundo, abundsi, abundD;
    /* radiation, dust, cosmic rays */
    double G0, G0_LW, G0_dust;  /* far-UV field in Habing units: 6-13.6 eV, 11.2-13.6 eV, and the field that heats the grains */
    double AV_ext;              /* extinction outside the cell */
    double dust_to_gas_ratio;   /* relative to the Milky Way value */
    double cosmic_ray_ion_rate; /* primary ionization rate of H [s^-1] */
    /* options, set once at start-up */
    double deff, phi_pah, h2_form_ex, h2_form_kin, f_rsc, AV_conversion_factor;
    /* photochemistry, fixed during the solve */
    double phrates[CHEM_NPHTAB], G_dust, chi_isrf, fshield_CO;
    /* dust temperature [K]: an algebraic unknown solved inside the right-hand side */
    double tdust;
    /* terms of the last evaluation [erg cm^-3 s^-1], and error codes of the cooling and dust solves */
    double lambda[CHEM_NRATES], lambda_chem[CHEM_NRATES_CHEM];
    int dust_iter_failed, cool_func_failed;
    ChemStats st;
    const ChemTables *tab;
};

#endif
