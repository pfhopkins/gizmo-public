/* SGChem chemistry: builds the tables that networks 5 and 17 read. Host code, called once at start-up by one rank; no MPI, no Kokkos.
   Origin and terms: NOTICE in this directory.
   The tables are one block of chem_tables_size() doubles (65 MB) that the caller provides, so that he can place it in memory shared by
   a node and copy it to a device; chem_tables_point() sets the pointers into any copy. */
#ifndef CHEM_TABLES_H
#define CHEM_TABLES_H

#include <string>
#include "chem_types.h"

struct ChemTableInput {
    const char *directory;   /* holds energy-table-x.txt, H2-cooling-ratios.dat and wss_z_collis.txt */
    double deff;             /* scales H2 formation on dust */
    double phi_pah;          /* charge parameter of the photoelectric heating */
    double abhe;             /* helium nuclei per hydrogen nucleus */
};

size_t chem_tables_size(void);
void chem_tables_point(ChemTables &T, const double *memory);
/* fills `memory` and points T at it; returns 0, or 1 with the reason in `error` (a file that is missing, short, long or not the expected grid) */
int chem_tables_build(ChemTables &T, const ChemTableInput &in, double *memory, std::string &error);

#endif
