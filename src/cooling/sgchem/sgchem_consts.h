/* SGChem chemistry: species slots and sizes of the networks. Origin and terms: NOTICE in this directory.
   Species arrays hold number abundances relative to hydrogen nuclei, n_X/n_H; the solver appends the internal energy density
   [erg cm^-3] as its last variable. Network 5 follows H2, H+ and CO (Glover & Mac Low 2007 hydrogen chemistry, Nelson & Langer
   1997 CO chemistry); network 17 adds ionized helium, D+ and HD. */
#ifndef SGCHEM_CONSTS_H
#define SGCHEM_CONSTS_H

#if (CHEMISTRYNETWORK == 5)
#define TRAC_NUM 3      /* number of species followed */
#elif (CHEMISTRYNETWORK == 17)
#define TRAC_NUM 7
#else
#error "SGCHEM: no species layout for this CHEMISTRYNETWORK (5 or 17)"
#endif
#define NSPEC (TRAC_NUM + 1) /* solver variables: the species, then the energy */

#define IH2   0         /* H2 */
#define IHP   1         /* H+ */
#define ICO   2         /* CO */
#if (CHEMISTRYNETWORK == 17)
#define IHEP  3         /* He+ */
#define IHEPP 4         /* He++ */
#define IDP   5         /* D+ */
#define IHD   6         /* HD */
#endif
#define ITMP  TRAC_NUM  /* slot of the energy */

/* helium nuclei per hydrogen nucleus; in single precision as in the Fortran, like the constants of chem_types.h */
#ifdef SGCHEM_PRIMORDIAL_HELIUM
#define ABHE ((double)0.079f)   /* primordial: helium mass fraction 0.24 */
#else
#define ABHE ((double)0.1f)     /* evolved interstellar gas: helium mass fraction 0.286 */
#endif

#endif
