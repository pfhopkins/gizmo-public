/* SGChem chemistry: builds the tables that networks 5 and 17 read (chem_tables.h). Origin and terms: NOTICE in this directory.
   The numbers come from rates_gen.cc and chem_tables_data.h, which are generated from the SGChem Fortran, and from three data files. The
   fits of cl1, cl2 and cl3 outside 100 to 1e4 K are written out here; test/sgchem_tables compares them with the Fortran. */
#ifndef CHEMISTRYNETWORK /* the standalone test sets it on the command line */
#include "../../GIZMO_config.h"
#endif
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <type_traits>
#include <vector>
#include "chem_tables.h"
#include "chem_spline.h"
#include "chem_tables_data.h"
#include "rates_gen.h"

struct RateEntry {const char *name, *table; int number; double (*rate)(double, const ChemGlobals &); int grid_only;};
static const RateEntry rates[] = {
#include "rates_registry.inc"
};

/* the list of tables: f(pointer, number of doubles) for each. Sizes and places are derived from it and nowhere else */
template<class F> static void for_each_table(ChemTables &T, F f)
{
    const size_t nco = (size_t)CHEM_NTCO * CHEM_NCDCO, nvib = (size_t)CHEM_NTCO_VIB * CHEM_NCDCO_VIB, nen = (size_t)CHEM_NENERGY * CHEM_NENERGY_X;
    f(T.temptab, CHEM_NMD);
    f(T.chtab, (size_t)CHEM_NMD * CHEM_NCHTAB); f(T.dtchtab, (size_t)CHEM_NMD * CHEM_NCHTAB);
    f(T.cltab, (size_t)CHEM_NMD * CHEM_NCLTAB); f(T.dtcltab, (size_t)CHEM_NMD * CHEM_NCLTAB);
    f(T.crtab, CHEM_NCRTAB); f(T.crphot, CHEM_NCRPHOT); f(T.phtab, CHEM_NPHTAB); f(T.cst, CHEM_NCONST);
    f(T.co_temp, CHEM_NTCO); f(T.co_column, CHEM_NCDCO); f(T.co_L0, CHEM_NTCO); f(T.dco_L0, CHEM_NTCO);
    f(T.co_lte, nco); f(T.co_n05, nco); f(T.co_alpha, nco); f(T.dco_lte, nco); f(T.dco_n05, nco); f(T.dco_alpha, nco);
    f(T.co_vib_temp, CHEM_NTCO_VIB); f(T.co_vib_column, CHEM_NCDCO_VIB); f(T.co_vib_lte, nvib); f(T.dco_vib_lte, nvib);
    f(T.h2_opac_temp, CHEM_NH2OP); f(T.h2_opac_column, CHEM_NH2OP); f(T.h2_opac, (size_t)CHEM_NH2OP * CHEM_NH2OP);
    f(T.metal_cool, (size_t)CHEM_NTMETAL * CHEM_NMETAL); f(T.he0, CHEM_NTHE); f(T.he1, CHEM_NTHE); f(T.chi, CHEM_NCHI);
    f(T.energy_temp, nen); f(T.energy_gamma, nen); f(T.h2_heat, CHEM_NH2HEAT);
    f(T.vis_co, CHEM_NVIS_CO); f(T.vis_h2, CHEM_NVIS_H2); f(T.vis_factor, (size_t)CHEM_NVIS_CO * CHEM_NVIS_H2);
}

size_t chem_tables_size(void)
{
    ChemTables T = ChemTables(); size_t n = 0;
    for_each_table(T, [&n](auto &, size_t size) {n += size;});
    return n;
}

void chem_tables_point(ChemTables &T, const double *memory)
{
    for_each_table(T, [&memory](auto &table, size_t size) {table = reinterpret_cast<std::remove_reference_t<decltype(table)>>(memory); memory += size;});
    T.tmin = 1; T.tmax = 1e8; T.dtlog = std::log10(T.tmax) / (CHEM_NMD - 1);
}

/* the block is the caller's, and writable while it is built */
static double *fill(const double *table) {return const_cast<double *>(table);}
template<int N> static void copy(const double *table, const double (&data)[N]) {std::copy(data, data + N, fill(table));}

/* slopes between the rows of a table with `width` columns; the last row repeats the one before */
static void row_slopes(const double *temperature, const double *table, const double *slopes, int width)
{
    double *s = fill(slopes);
    for(int i = 0; i < CHEM_NMD - 1; i++)
    {
        const double dt = 1 / (temperature[i+1] - temperature[i]);
        for(int k = 0; k < width; k++) {s[(size_t)i*width + k] = (table[(size_t)(i+1)*width + k] - table[(size_t)i*width + k]) * dt;}
    }
    std::copy(s + (size_t)(CHEM_NMD - 2)*width, s + (size_t)(CHEM_NMD - 1)*width, s + (size_t)(CHEM_NMD - 1)*width);
}

/* differences between the temperatures (1 K apart) of a table with ncol values per temperature; the last one repeats the one before */
static void differences(const double *table, const double *diff, int ncol, int ntemp)
{
    double *d = fill(diff); const size_t n = (size_t)ncol * (ntemp - 1);
    for(size_t i = 0; i < n; i++) {d[i] = table[i + ncol] - table[i];}
    std::copy(d + n - ncol, d + n, d + n);
}

/* table[column, temperature] from data[temperature, column]: splines in temperature for each column density of the data, then splines
   in column density for each temperature of the table */
static void spline_2d(int nt, const double *t, int nc, const double *c, const double *data,
                      int ntemp, const double *temp, int ncol, const double *column, const double *table)
{
    std::vector<double> at_temp((size_t)nc * ntemp), row(nc);
    for(int i = 0; i < nc; i++) {chem_spline(nt, t, data + nt*i, ntemp, temp, &at_temp[(size_t)i*ntemp]);}
    for(int j = 0; j < ntemp; j++)
    {
        for(int i = 0; i < nc; i++) {row[i] = at_temp[(size_t)i*ntemp + j];}
        chem_spline(nc, c, row.data(), ncol, column, fill(table) + (size_t)j*ncol);
    }
}

/* cl1, cl2, cl3: H2 cooling in LTE [erg/s] and at low density by H and by H2 [erg cm^3/s], ortho:para 3:1. Spline through the data of Le Bourlot et al.
   1999 from 100 to 1e4 K, constant above; below 100 K only the lines J = 2-0 and 3-1 */
static void h2_cooling(const double *T, const double (*cltab)[CHEM_NCLTAB])
{
    const double E20 = 508.95, E31 = 852.5, ortho = 2.4 / (1 + 2.4), para = 1 / (1 + 2.4);
    const double *data[3] = {data_h2_lte, data_h2_h_rate, data_h2_h2_rate}, above[3] = {-18.253, -21.943, -22.758};
    double x[41]; static_assert(sizeof(data_h2_lte) == sizeof x, "41 temperatures, 0.05 dex apart");
    for(int i = 0; i < 41; i++) {x[i] = std::pow(10.0, 2 + 5e-2 * i);}
    std::vector<double> y(CHEM_NMD);
    for(int k = 0; k < 3; k++)
    {
        chem_spline(41, x, data[k], CHEM_NMD, T, y.data());
        for(int i = 0; i < CHEM_NMD; i++)
        {
            double &cl = *fill(&cltab[i][k]); const double t = T[i], tau = t * 1e-3 + 1;
            if(t < 5) {cl = 1e-60;}
            else if(t > 1e4) {cl = std::pow(10.0, above[k]);}
            else if(t >= 1e2) {cl = std::pow(10.0, y[i]);}
            else
            {
                const double b20 = 5 * std::exp(-E20 / t), b31 = (7.0 / 3.0) * std::exp(-E31 / t);
                if(k == 0)
                {
                    const double n2 = 0.25 * (b20 / (1 + b20)), n3 = 0.75 * (b31 / (1 + b31));
                    cl = std::max(2.94e-11 * E20 * n2 * CHEM_KBOLTZ + 4.76e-10 * E31 * n3 * CHEM_KBOLTZ, 1e-60);
                }
                else
                {
                    const double q20 = b20 * std::pow(10.0, (k == 1) ? -9.121 - 3.983/tau - 1.844e-1/(tau*tau) : -9.946 - 2.688/tau + 2.020e-1/(tau*tau));
                    const double q31 = b31 * std::pow(10.0, (k == 1) ? -9.493 - 4.435/tau + 2.707e-1/(tau*tau) : -9.785 - 3.024/tau + 2.930e-1/(tau*tau));
                    cl = (para * q20 * E20 + ortho * q31 * E31) * CHEM_KBOLTZ;
                }
            }
        }
    }
}

/* reads nrow rows of ncol numbers; use(row, numbers) returns false if they are not the row that belongs there */
template<class F> static bool read_table(const char *directory, const char *name, int nrow, int ncol, std::string &error, F use)
{
    const std::string path = std::string(directory) + "/" + name;
    FILE *file = std::fopen(path.c_str(), "r");
    if(!file) {error = "cannot open " + path; return false;}
    std::vector<double> v(ncol); char rest[2]; int row = 0;
    for(error.clear(); row < nrow && error.empty(); row++)
    {
        for(int k = 0; k < ncol && error.empty(); k++) {if(std::fscanf(file, "%lf", &v[k]) != 1 || !std::isfinite(v[k])) {error = "no number";}}
        if(error.empty() && !use(row, v.data())) {error = "not the expected grid";}
    }
    if(error.empty() && std::fscanf(file, "%1s", rest) == 1) {error = "more than the expected rows"; row++;}
    std::fclose(file);
    if(!error.empty()) {error = path + ", row " + std::to_string(row) + " of " + std::to_string(nrow) + ": " + error;}
    return error.empty();
}

static bool near(double a, double b, double eps) {return std::fabs(a - b) < eps;}

int chem_tables_build(ChemTables &T, const ChemTableInput &in, double *memory, std::string &error)
{
    chem_tables_point(T, memory);
    std::fill(memory, memory + chem_tables_size(), 0.0);

    ChemGlobals g = ChemGlobals();
    g.deff = in.deff; g.phi_pah = in.phi_pah; g.abhe = in.abhe; g.dtlog = T.dtlog; g.tmin = T.tmin;
    for(int i = 0; i < CHEM_NMD; i++) {fill(T.temptab)[i] = std::pow(10.0, i * T.dtlog);}
    for(const RateEntry &r : rates)
    {
        const int k = r.number - 1;
        if(!std::strcmp(r.table, "ch")) {for(int i = 0; i < CHEM_NMD; i++) {*fill(&T.chtab[i][k]) = r.rate(T.temptab[i], g);}}
        else if(!std::strcmp(r.table, "cl")) {for(int i = 0; i < CHEM_NMD; i++) {*fill(&T.cltab[i][k]) = r.rate(T.temptab[i], g);}}
        else if(!std::strcmp(r.table, "cr")) {fill(T.crtab)[k] = r.rate(0, g);}
        else if(!std::strcmp(r.table, "cst")) {fill(T.cst)[k] = r.rate(0, g);}
        else {error = std::string("rates_registry.inc: no table for ") + r.name; return 1;}
    }
    h2_cooling(T.temptab, T.cltab);
    row_slopes(T.temptab, T.chtab[0], T.dtchtab[0], CHEM_NCHTAB);
    row_slopes(T.temptab, T.cltab[0], T.dtcltab[0], CHEM_NCLTAB);
    for(const auto &p : data_photo_rates) {fill(T.phtab)[p.number - 1] = p.rate;}

    for(int i = 0; i < CHEM_NTCO; i++) {fill(T.co_temp)[i] = 5 + i;}
    for(int i = 0; i < CHEM_NCDCO; i++) {fill(T.co_column)[i] = 14.4 + 0.1 * (i + 1);}
    chem_spline(12, data_co_temp, data_co_data_L0, CHEM_NTCO, T.co_temp, fill(T.co_L0));
    differences(T.co_L0, T.dco_L0, 1, CHEM_NTCO);
    const struct {const double *data, *table, *diff;} co[3] =
        {{data_co_data_LTE, T.co_lte, T.dco_lte}, {data_co_data_n05, T.co_n05, T.dco_n05}, {data_co_data_alp, T.co_alpha, T.dco_alpha}};
    for(const auto &q : co)
    {
        spline_2d(12, data_co_temp, 10, data_co_column, q.data, CHEM_NTCO, T.co_temp, CHEM_NCDCO, T.co_column, q.table);
        differences(q.table, q.diff, CHEM_NCDCO, CHEM_NTCO);
    }
    for(int i = 0; i < CHEM_NTCO_VIB; i++) {fill(T.co_vib_temp)[i] = 100 + i;}
    for(int i = 0; i < CHEM_NCDCO_VIB; i++) {fill(T.co_vib_column)[i] = 12.9 + 0.1 * (i + 1);}
    spline_2d(6, data_co_vib_temp, 8, data_co_vib_column, data_co_vib_LTE, CHEM_NTCO_VIB, T.co_vib_temp, CHEM_NCDCO_VIB, T.co_vib_column, T.co_vib_lte);
    differences(T.co_vib_lte, T.dco_vib_lte, CHEM_NCDCO_VIB, CHEM_NTCO_VIB);

    copy<CHEM_NTHE>(T.he0, data_HeI_tbl); copy<CHEM_NTHE>(T.he1, data_HeII_tbl);
    copy<CHEM_NCHI>(T.chi, data_chi_tab_mathis); copy<CHEM_NH2HEAT>(T.h2_heat, data_h2_rv_heat);
    copy<CHEM_NVIS_CO>(T.vis_co, data_vis_co_columns); copy<CHEM_NVIS_H2>(T.vis_h2, data_vis_h2_columns);
    copy<CHEM_NVIS_CO * CHEM_NVIS_H2>(T.vis_factor, data_vis_co_factors);

    /* row number in the block, temperature, adiabatic index; one block per H2 share */
    if(!read_table(in.directory, "energy-table-x.txt", CHEM_NENERGY * CHEM_NENERGY_X, 3, error, [&T](int row, const double *v) {
        fill(T.energy_temp)[row] = v[1]; fill(T.energy_gamma)[row] = v[2];
        return v[0] == row % CHEM_NENERGY + 1;})) {return 1;}
    /* log10 T, log10 column density, log10 of the escaping share */
    if(!read_table(in.directory, "H2-cooling-ratios.dat", CHEM_NH2OP * CHEM_NH2OP, 3, error, [&T](int row, const double *v) {
        const int i = row / CHEM_NH2OP, j = row % CHEM_NH2OP;
        fill(T.h2_opac_temp)[i] = v[0]; fill(T.h2_opac_column)[j] = v[1]; fill(T.h2_opac)[j * CHEM_NH2OP + i] = v[2];
        return near(v[0], 1.5 + 0.03 * i, 1e-6) && near(v[1], 17 + 0.1 * j, 1e-6);})) {return 1;}
    /* T, 14 numbers for H and He, all metals, then the 9 elements. Below 1e4 K the factor takes out what the network itself computes; its floor is
       a single-precision number in the Fortran */
    if(!read_table(in.directory, "wss_z_collis.txt", CHEM_NTMETAL, 16 + CHEM_NMETAL, error, [&T](int row, const double *v) {
        const double factor = std::max(std::exp(-(1e4 / v[0]) * (1e4 / v[0])), (double)1e-20f);
        for(int k = 0; k < CHEM_NMETAL; k++) {fill(T.metal_cool)[k * CHEM_NTMETAL + row] = std::log10(std::fabs(v[16 + k] * factor));}
        return v[0] > 0 && near(std::log10(v[0]), 2 + row * 6.98185 / (CHEM_NTMETAL - 1), 1e-3);})) {return 1;}
    return 0;
}
