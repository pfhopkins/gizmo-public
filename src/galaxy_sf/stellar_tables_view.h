/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* The stellar-evolution tables as one memory space holds them (plain pointers, captured by value into a kernel); kept apart
   from stellar_evolution_tables.h so global_data_all_struct.h needs only this struct. */
#ifndef STELLAR_TABLES_VIEW_H
#define STELLAR_TABLES_VIEW_H
#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
/* The host view points into StellarTbl (rank copy and node-shared segment); the device view (All.StellarTablesDev, set by
   stellar_evolution_tables_load and kept across a restart) points at device copies, or at the host tables where the default
   execution space reads host memory (host backends, APUs). */
struct StellarTablesView {
    const double *log_Z, *log_M, *log_age, *lifetime_yr, *remnant_mass, *t_PMS, *elem_ej_SN_mass, *elem_ej_AGB_mass, *elem_ej_wind_total, *type_ia_yields;
    const int *remnant_type;
    const float *v_wind, *log_L_LW, *log_L_FUV_total, *log_L_FUV_M1, *log_L_NUV, *log_L_OPT_NIR, *log_L_bol, *log_Q_ion, *log_L_ion_tot, *log_L_ion_H0, *log_L_ion_He0, *log_L_ion_He1, *log_L_ion_He2, *log_Q_ion_H0, *log_Q_ion_He0, *log_Q_He1;
    const float *surface_abundances, *elem_ej_wind_cumulative;
};
/* the star-record columns kernels read (shared space: the same addresses on host and device); set by galaxy_sf/single_star_record.cc */
struct SingleStarRecordView {const double *M_drawn, *Z_birth;};
#endif
#endif
