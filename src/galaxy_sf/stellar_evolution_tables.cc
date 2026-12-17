/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>
#include <new>
#include <string>
#include <vector>
#include <mpi.h>
#include <Kokkos_Core.hpp>
#include "../declarations/gpu_all_mirror.h"  /* before allvars.h (a Kokkos TU: the device copy below) */
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../core/gizmo_fatal.h"
#include "stellar_evolution_tables.h"
#include "single_star_imf.h"

/* Single-star stellar-evolution tables (stella-tables, github.com/Ulli1991/stella-tables): lifetimes, tracks, band
   luminosities, winds, yields, remnants. Installed outside the repository by scripts/get_stella_tables.sh (a pinned stella-tables
   commit by default); the required parameter StellarTablesFile names the main table, the wind table is
   read from the same directory. Both are checked against the hashes their install recorded (stellar_tables_check.cc). */

#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES

/* the wind table sits next to the main table */
static std::string stellar_wind_tables_path(void)
{
    std::string p = All.StellarTablesFile;
    size_t s = p.find_last_of('/');
    return ((s == std::string::npos) ? std::string("") : p.substr(0, s + 1)) + "stellar_wind_cumulative.hdf5";
}

/* rank 0 checks both files; a mismatch is a controlled stop at start-up */
void stellar_evolution_tables_init(void)
{
    if(ThisTask != 0) {return;}
    double t0 = MPI_Wtime();
    int bad = 1;
    try {bad = stellar_tables_verify({All.StellarTablesFile, stellar_wind_tables_path()});}
    catch(...) {printf("STELLAR TABLES: the hash check failed (out of memory?)\n");} /* rank 0 must reach the poll the other ranks wait at */
    printf("STELLAR TABLES: hash check took %.2f s\n", MPI_Wtime() - t0); fflush(stdout);
    if(bad) {
        gizmo_request_controlled_stop(7801, "stellar evolution tables missing, unreadable or not as their install recorded them; install with scripts/get_stella_tables.sh", __FILE__, __LINE__, __FUNCTION__);
    }
}


/* Interpolation and accessors */
struct StellarEvolutionTables StellarTbl;

/* the lookups are KOKKOS_INLINE_FUNCTIONs in stellar_evolution_tables.h, on a StellarTablesView; the host accessors below
   call them with this view of StellarTbl */
struct StellarTablesView stellar_tables_host_view(void)
{
    struct StellarTablesView v; memset(&v, 0, sizeof(v));
    const struct StellarEvolutionTables &T = StellarTbl;
    v.log_Z = T.log_Z; v.log_M = T.log_M; v.log_age = T.log_age; v.lifetime_yr = T.lifetime_yr; v.remnant_mass = T.remnant_mass; v.t_PMS = T.t_PMS;
    v.elem_ej_SN_mass = T.elem_ej_SN_mass; v.elem_ej_AGB_mass = T.elem_ej_AGB_mass; v.elem_ej_wind_total = T.elem_ej_wind_total;
    v.type_ia_yields = T.type_ia_yields; v.remnant_type = T.remnant_type;
    v.v_wind = T.v_wind; v.log_L_LW = T.log_L_LW; v.log_L_FUV_total = T.log_L_FUV_total; v.log_L_FUV_M1 = T.log_L_FUV_M1; v.log_L_NUV = T.log_L_NUV;
    v.log_L_OPT_NIR = T.log_L_OPT_NIR; v.log_L_bol = T.log_L_bol; v.log_Q_ion = T.log_Q_ion; v.log_L_ion_tot = T.log_L_ion_tot; v.log_L_ion_H0 = T.log_L_ion_H0;
    v.log_L_ion_He0 = T.log_L_ion_He0; v.log_L_ion_He1 = T.log_L_ion_He1; v.log_L_ion_He2 = T.log_L_ion_He2; v.log_Q_ion_H0 = T.log_Q_ion_H0; v.log_Q_ion_He0 = T.log_Q_ion_He0; v.log_Q_He1 = T.log_Q_He1;
    v.surface_abundances = T.surface_abundances; v.elem_ej_wind_cumulative = T.elem_ej_wind_cumulative;
    return v;
}
static struct StellarTablesView stbl_host; /* set once the tables are loaded */
#ifdef GALSF_RESOLVEDISM_TYPE_IA
static void stellar_ia_fdead_init(void);
#endif

/* ========================================================================
 *  Loading: world rank 0 reads; 1D/2D tables are broadcast to every rank, the 3D/4D tables to one rank per node,
 *  which holds them in MPI shared memory for the other ranks of its node.
 * ======================================================================== */
static int stbl_read(hid_t file, const char *name, hid_t memtype, void *buf, hsize_t n0, hsize_t n1 = 0, hsize_t n2 = 0, hsize_t n3 = 0)
{
    hid_t ds = H5Dopen(file, name); /* 1.6 API (H5_USE_16_API) */
    if(ds < 0) {printf("ERROR: stellar evolution table: no dataset '%s'\n", name); return 1;}
    const hsize_t want[4] = {n0, n1, n2, n3}; const int nd = 1 + (n1 > 0) + (n2 > 0) + (n3 > 0); /* every extent, not the element count: a transposed table must not pass */
    hsize_t dim[4] = {0, 0, 0, 0};
    hid_t sp = H5Dget_space(ds); const int rank = (sp >= 0) ? H5Sget_simple_extent_ndims(sp) : -1;
    int err = (rank != nd || H5Sget_simple_extent_dims(sp, dim, NULL) != nd);
    for(int k = 0; k < nd; k++) {if(dim[k] != want[k]) {err = 1;}}
    if(sp >= 0) {H5Sclose(sp);}
    if(err) {printf("ERROR: stellar evolution table: dataset '%s' has rank %d, extents %llu %llu %llu %llu, expected rank %d, %llu %llu %llu %llu (grid does not match STBL_*)\n", name, rank,
        (unsigned long long)dim[0], (unsigned long long)dim[1], (unsigned long long)dim[2], (unsigned long long)dim[3], nd, (unsigned long long)n0, (unsigned long long)n1, (unsigned long long)n2, (unsigned long long)n3);}
    else if(H5Dread(ds, memtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) < 0) {printf("ERROR: stellar evolution table: reading '%s' failed\n", name); err = 1;}
    H5Dclose(ds);
    return err;
}

static MPI_Win stbl_win = MPI_WIN_NULL;

/* the two broadcasts below send the plain-data head of the struct and the double arrays after the pointers as blocks */
static_assert(offsetof(struct StellarEvolutionTables, v_wind) < offsetof(struct StellarEvolutionTables, elem_ej_SN_mass), "table struct layout");
static_assert(offsetof(struct StellarEvolutionTables, elem_ej_AGB_mass) == offsetof(struct StellarEvolutionTables, elem_ej_SN_mass) + sizeof(StellarTbl.elem_ej_SN_mass), "table struct layout");
static_assert(offsetof(struct StellarEvolutionTables, elem_ej_wind_total) == offsetof(struct StellarEvolutionTables, elem_ej_AGB_mass) + sizeof(StellarTbl.elem_ej_AGB_mass), "table struct layout");
static_assert(offsetof(struct StellarEvolutionTables, type_ia_yields) == offsetof(struct StellarEvolutionTables, elem_ej_wind_total) + sizeof(StellarTbl.elem_ej_wind_total), "table struct layout");

/* The device view (All.StellarTablesDev): where the default execution space reads host memory (host backends; APUs whose
   Kokkos build says so) it is the host view itself, the node-shared segment included; otherwise each table is copied once into
   device memory (about 340 MB per rank with the full grid), kept until stellar_evolution_tables_free, which runs before Kokkos
   is finalised. The tables do not change after the load, so the copy never goes stale. */
static std::vector<void *> stbl_device_copies;
static long long stbl_device_bytes = 0, stbl_ledger_bytes = 0; /* device copies; all bytes booked in GIZMO_MEM_SINGLE_STARS */
static int stbl_device_failed = 0; /* a device allocation failed: no further copies, the controlled stop follows */
static void stbl_free_device_copies(bool already_fenced = false)
{
    for(void *d : stbl_device_copies) {
        if(already_fenced) {gizmo_gpu_free_device_unfenced(d);} else {gizmo_gpu_free_device(d);}
    } /* before Kokkos is finalised */
    gizmo_mem_account_add(GIZMO_MEM_SINGLE_STARS, -stbl_device_bytes); stbl_ledger_bytes -= stbl_device_bytes;
    stbl_device_copies.clear(); stbl_device_bytes = 0;
}
template<typename T> static const T *stbl_to_device(const T *src, size_t n, const char *label)
{
    if(!src || n == 0 || stbl_device_failed) {return NULL;}
    const size_t bytes = n * sizeof(T);
    void *d = NULL;
    try {stbl_device_copies.reserve(stbl_device_copies.size() + 1); d = gizmo_gpu_alloc_device(bytes, label);} catch(...) {} /* stops below, in step with the other ranks */
    if(!d) {printf("Stellar evolution tables: rank %d has no memory for the device copy of %s (%zu bytes)\n", ThisTask, label, bytes); fflush(stdout);
        stbl_device_failed = 1; endrun(7803); return NULL;} /* host endrun only requests the stop: never copy to NULL */
    stbl_device_copies.push_back(d); stbl_device_bytes += (long long) bytes;
    gizmo_mem_account_add(GIZMO_MEM_SINGLE_STARS, (long long) bytes); stbl_ledger_bytes += (long long) bytes;
    try {gizmo_gpu_copy_to_device(d, src, bytes);}
    catch(...) {printf("Stellar evolution tables: rank %d failed copying %s to device (%zu bytes)\n", ThisTask, label, bytes); fflush(stdout);
        stbl_device_failed = 1; endrun(7803); return NULL;}
    return (const T *) d;
}
static void stellar_tables_device_build(void)
{
    const struct StellarTablesView h = stbl_host;
    if(Kokkos::SpaceAccessibility<Kokkos::DefaultExecutionSpace, Kokkos::HostSpace>::accessible) {All.StellarTablesDev = h; return;}
    const size_t n2d = (size_t)STBL_NZ * STBL_NM, n3d = n2d * STBL_NAGE, n4d = n3d * STBL_NELEM;
    struct StellarTablesView d; memset(&d, 0, sizeof(d));
    d.log_Z = stbl_to_device(h.log_Z, STBL_NZ, "stbl_log_Z"); d.log_M = stbl_to_device(h.log_M, STBL_NM, "stbl_log_M"); d.log_age = stbl_to_device(h.log_age, STBL_NAGE, "stbl_log_age");
    d.lifetime_yr = stbl_to_device(h.lifetime_yr, n2d, "stbl_lifetime"); d.remnant_mass = stbl_to_device(h.remnant_mass, n2d, "stbl_remnant_mass");
    d.t_PMS = stbl_to_device(h.t_PMS, n2d, "stbl_t_PMS"); d.remnant_type = stbl_to_device(h.remnant_type, n2d, "stbl_remnant_type");
    d.elem_ej_SN_mass = stbl_to_device(h.elem_ej_SN_mass, n2d * STBL_NELEM, "stbl_ej_SN"); d.elem_ej_AGB_mass = stbl_to_device(h.elem_ej_AGB_mass, n2d * STBL_NELEM, "stbl_ej_AGB");
    d.elem_ej_wind_total = stbl_to_device(h.elem_ej_wind_total, n2d * STBL_NELEM, "stbl_wind_total");
    d.type_ia_yields = stbl_to_device(h.type_ia_yields, (size_t)STBL_NZ * STBL_NELEM, "stbl_ia_yields");
    const float *const *src3[] = {&h.v_wind, &h.log_L_LW, &h.log_L_FUV_total, &h.log_L_FUV_M1, &h.log_L_NUV, &h.log_L_OPT_NIR, &h.log_L_bol, &h.log_Q_ion, &h.log_L_ion_tot, &h.log_L_ion_H0, &h.log_L_ion_He0, &h.log_L_ion_He1, &h.log_L_ion_He2, &h.log_Q_ion_H0, &h.log_Q_ion_He0, &h.log_Q_He1};
    const float **dst3[] = {&d.v_wind, &d.log_L_LW, &d.log_L_FUV_total, &d.log_L_FUV_M1, &d.log_L_NUV, &d.log_L_OPT_NIR, &d.log_L_bol, &d.log_Q_ion, &d.log_L_ion_tot, &d.log_L_ion_H0, &d.log_L_ion_He0, &d.log_L_ion_He1, &d.log_L_ion_He2, &d.log_Q_ion_H0, &d.log_Q_ion_He0, &d.log_Q_He1};
    for(size_t k = 0; k < sizeof(src3) / sizeof(src3[0]); k++) {*dst3[k] = stbl_to_device(*src3[k], n3d, "stbl_3d");}
    d.surface_abundances = stbl_to_device(h.surface_abundances, n4d, "stbl_surface_abundances");
    d.elem_ej_wind_cumulative = stbl_to_device(h.elem_ej_wind_cumulative, n4d, "stbl_wind_cumulative");
    try {Kokkos::fence();}
    catch(...) {gizmo_fatal_fast_exit(7803, "stellar tables device fence failed (cannot safely free)");}
    if(stbl_device_failed) {stbl_free_device_copies(true); return;} /* fenced above; view stays empty, controlled stop is pending */
    All.StellarTablesDev = d;
    if(ThisTask == 0) {printf("Stellar evolution tables: device copy %.0f MB per rank\n", stbl_device_bytes / 1e6);}
}

static void stbl_win_error_handler(MPI_Win *win, int *err, ...)
{
    (void)win;
    gizmo_fatal_fast_exit(err ? *err : 1, "MPI window error in stellar tables (no cleanup)");
}

void stellar_evolution_tables_free(void)
{
    stbl_free_device_copies(); stbl_device_failed = 0;
    memset(&All.StellarTablesDev, 0, sizeof(All.StellarTablesDev));
    if(stbl_win != MPI_WIN_NULL) {MPI_Win_free(&stbl_win);}
    gizmo_mem_account_add(GIZMO_MEM_SINGLE_STARS, -stbl_ledger_bytes); stbl_ledger_bytes = 0;
    memset(&StellarTbl, 0, sizeof(StellarTbl)); memset(&stbl_host, 0, sizeof(stbl_host)); /* both point into the freed window */
}

void stellar_evolution_tables_load(void)
{
    const size_t n2d = (size_t)STBL_NZ * STBL_NM, n3d = n2d * STBL_NAGE, n4d = n3d * STBL_NELEM;
    enum {N3 = 16};
    float **f3[N3] = {&StellarTbl.v_wind, &StellarTbl.log_L_LW, &StellarTbl.log_L_FUV_total, &StellarTbl.log_L_FUV_M1, &StellarTbl.log_L_NUV, &StellarTbl.log_L_OPT_NIR, &StellarTbl.log_L_bol, &StellarTbl.log_Q_ion, &StellarTbl.log_L_ion_tot, &StellarTbl.log_L_ion_H0, &StellarTbl.log_L_ion_He0, &StellarTbl.log_L_ion_He1, &StellarTbl.log_L_ion_He2, &StellarTbl.log_Q_ion_H0, &StellarTbl.log_Q_ion_He0, &StellarTbl.log_Q_He1
    };
    const char *n3[N3] = {"v_wind", "log_L_LW", "log_L_FUV_total", "log_L_FUV_M1", "log_L_NUV", "log_L_OPT_NIR", "log_L_bol", "log_Q_ion", "log_L_ion_tot", "log_L_ion_H0", "log_L_ion_He0", "log_L_ion_He1", "log_L_ion_He2", "log_Q_ion_H0", "log_Q_ion_He0", "log_Q_He1"
    };
    const size_t nfloat = N3 * n3d + 2 * n4d;

    /* one shared segment per node, owned by node rank 0 */
    gizmo_node_comm_init();
    float *seg = NULL;
    MPI_Aint segsize = (GizmoNodeRankOfTask == 0) ? (MPI_Aint)(nfloat * sizeof(float)) : 0;
    MPI_Info stbl_info = MPI_INFO_NULL;
    MPI_Info_create(&stbl_info);
    MPI_Info_set(stbl_info, "alloc_shared_noncontig", "false");
    MPI_Info_set(stbl_info, "mpi_assert_memory_alloc_kinds", "system");
    /* a failed allocation is returned (the communicator's handler applies to it) and stops the run in a controlled way on every rank */
    MPI_Errhandler old_handler; MPI_Comm_get_errhandler(GizmoNodeComm, &old_handler); MPI_Comm_set_errhandler(GizmoNodeComm, MPI_ERRORS_RETURN);
    int win_bad = (MPI_Win_allocate_shared(segsize, sizeof(float), stbl_info, GizmoNodeComm, &seg, &stbl_win) != MPI_SUCCESS), node_bad = 0, any_bad = 0;
    MPI_Comm_set_errhandler(GizmoNodeComm, old_handler); MPI_Errhandler_free(&old_handler);
    MPI_Info_free(&stbl_info);
    if(win_bad) {stbl_win = MPI_WIN_NULL;}
    MPI_Allreduce(&win_bad, &node_bad, 1, MPI_INT, MPI_MAX, GizmoNodeComm);
    if(!node_bad) {
        MPI_Aint sz = 0; int du = 0; MPI_Win_set_errhandler(stbl_win, MPI_ERRORS_RETURN);
        if(MPI_Win_shared_query(stbl_win, 0, &sz, &du, &seg) != MPI_SUCCESS || !seg || sz < (MPI_Aint)(nfloat * sizeof(float))) {win_bad = 1;}
        MPI_Errhandler win_eh = MPI_ERRHANDLER_NULL;
        if(MPI_Win_create_errhandler(stbl_win_error_handler, &win_eh) != MPI_SUCCESS ||
           MPI_Win_set_errhandler(stbl_win, win_eh) != MPI_SUCCESS) {
            gizmo_fatal_fast_exit(7804, "stellar tables MPI window errhandler setup failed");
        }
        MPI_Errhandler_free(&win_eh); /* window retains its own reference */
    }
    MPI_Allreduce(&win_bad, &any_bad, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(any_bad) {
        if(win_bad) {printf("Stellar evolution tables: rank %d has no node-shared window (%.0f MB per node)\n", ThisTask, nfloat * sizeof(float) / 1e6); fflush(stdout);}
        if(node_bad) {stbl_win = MPI_WIN_NULL;} /* freeing is collective: not possible if a rank of the node has no window */
        gizmo_request_controlled_stop(7804, "stellar evolution tables: the node-shared window could not be allocated", __FILE__, __LINE__, __FUNCTION__);
        return; /* a complete window is freed by stellar_evolution_tables_free */
    }
    gizmo_mem_account_add(GIZMO_MEM_SINGLE_STARS, (long long) segsize); /* the shared segment on its node's lead rank */
    stbl_ledger_bytes += (long long) segsize;
    for(int k = 0; k < N3; k++) {*f3[k] = seg + k * n3d;}
    StellarTbl.surface_abundances = seg + N3 * n3d;
    StellarTbl.elem_ej_wind_cumulative = seg + N3 * n3d + n4d;

    int err = 0;
    if(ThisTask == 0)
    {
        std::string wind;
        try {wind = stellar_wind_tables_path();} catch(...) {err = 1; printf("ERROR: stellar evolution table: out of memory for the file name\n");} /* rank 0 must reach the broadcast of err; an empty name fails to open */
        printf("Stellar evolution tables: loading %s and %s\n", All.StellarTablesFile, wind.c_str());
        hid_t f = H5Fopen(All.StellarTablesFile, H5F_ACC_RDONLY, H5P_DEFAULT);
        if(f < 0) {printf("ERROR: stellar evolution table: cannot open %s\n", All.StellarTablesFile); err = 1;}
        if(f >= 0) {
        err |= stbl_read(f, "log_Z", H5T_NATIVE_DOUBLE, StellarTbl.log_Z, STBL_NZ);
        err |= stbl_read(f, "Z", H5T_NATIVE_DOUBLE, StellarTbl.Z, STBL_NZ);
        err |= stbl_read(f, "log_M_init", H5T_NATIVE_DOUBLE, StellarTbl.log_M, STBL_NM);
        err |= stbl_read(f, "M_init", H5T_NATIVE_DOUBLE, StellarTbl.M, STBL_NM);
        err |= stbl_read(f, "log_age_yr", H5T_NATIVE_DOUBLE, StellarTbl.log_age, STBL_NAGE);
        err |= stbl_read(f, "lifetime_yr", H5T_NATIVE_DOUBLE, StellarTbl.lifetime_yr, STBL_NZ, STBL_NM);
        err |= stbl_read(f, "remnant_mass", H5T_NATIVE_DOUBLE, StellarTbl.remnant_mass, STBL_NZ, STBL_NM);
        err |= stbl_read(f, "remnant_type", H5T_NATIVE_INT, StellarTbl.remnant_type, STBL_NZ, STBL_NM);
        for(int k = 0; !err && k < STBL_NZ * STBL_NM; k++) {if(StellarTbl.remnant_type[k] < REM_WD || StellarTbl.remnant_type[k] > REM_DBH) {printf("ERROR: stellar evolution table: remnant_type %d at grid star %d is none of 0 to 6\n", StellarTbl.remnant_type[k], k); err = 1;}}
        err |= stbl_read(f, "t_PMS", H5T_NATIVE_DOUBLE, StellarTbl.t_PMS, STBL_NZ, STBL_NM);
        for(int k = 0; k < N3; k++) {err |= stbl_read(f, n3[k], H5T_NATIVE_FLOAT, *f3[k], STBL_NZ, STBL_NM, STBL_NAGE);}
        err |= stbl_read(f, "surface_abundances", H5T_NATIVE_FLOAT, StellarTbl.surface_abundances, STBL_NZ, STBL_NM, STBL_NAGE, STBL_NELEM);
        err |= stbl_read(f, "elem_ej_SN_mass", H5T_NATIVE_DOUBLE, StellarTbl.elem_ej_SN_mass, STBL_NZ, STBL_NM, STBL_NELEM);
        err |= stbl_read(f, "elem_ej_AGB_mass", H5T_NATIVE_DOUBLE, StellarTbl.elem_ej_AGB_mass, STBL_NZ, STBL_NM, STBL_NELEM);
        err |= stbl_read(f, "type_ia_yields", H5T_NATIVE_DOUBLE, StellarTbl.type_ia_yields, STBL_NZ, STBL_NELEM);
#ifdef GALSF_RESOLVEDISM_SN_ENERGY_FROM_TABLES
        static const char *en[7] = {NULL, "E_ECSN_erg", "E_CCSN_erg", "E_FSN_erg", "E_PPISN_erg", "E_PISN_erg", "E_DBH_erg"};
        for(int k = 1; k < 7; k++) {
            hid_t a = H5Aopen_name(f, en[k]); StellarTbl.sn_energy_erg[k] = -1;
            if(a < 0 || H5Aread(a, H5T_NATIVE_DOUBLE, &StellarTbl.sn_energy_erg[k]) < 0 || !(StellarTbl.sn_energy_erg[k] >= 0)) {printf("ERROR: stellar evolution table: attribute '%s' missing or negative\n", en[k]); err = 1;}
            if(a >= 0) {H5Aclose(a);}
        }
#endif
        H5Fclose(f);
        }
        hid_t w = H5Fopen(wind.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
        if(w < 0) {printf("ERROR: stellar evolution table: cannot open %s\n", wind.c_str()); err = 1;}
        else {
            err |= stbl_read(w, "elem_ej_wind_cumulative", H5T_NATIVE_FLOAT, StellarTbl.elem_ej_wind_cumulative, STBL_NZ, STBL_NM, STBL_NAGE, STBL_NELEM);
            err |= stbl_read(w, "elem_ej_wind_total", H5T_NATIVE_DOUBLE, StellarTbl.elem_ej_wind_total, STBL_NZ, STBL_NM, STBL_NELEM);
            H5Fclose(w);
        }
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
        if(!err && !(All.IMFSampleMaxMass <= StellarTbl.M[STBL_NM - 1])) { /* lookups clamp to the grid: a heavier star would be read as the top grid star */
            printf("ERROR: IMFSampleMaxMass = %g Msun is above the largest initial mass of the stellar tables, %g Msun (M_init in %s)\n", All.IMFSampleMaxMass, StellarTbl.M[STBL_NM - 1], All.StellarTablesFile);
            err = 1;}
#endif
    }
    MPI_Bcast(&err, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if(err) {gizmo_request_controlled_stop(7802, "stellar evolution tables: not read (the lines above say which file or dataset)", __FILE__, __LINE__, __FUNCTION__); return;}
    /* everything before the pointers is plain data: one broadcast to all ranks */
    MPI_Bcast(&StellarTbl, (int)offsetof(struct StellarEvolutionTables, v_wind), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(StellarTbl.elem_ej_SN_mass, (int)(3 * n2d * STBL_NELEM + (size_t)STBL_NZ * STBL_NELEM), MPI_DOUBLE, 0, MPI_COMM_WORLD);
    /* the shared segment: from world rank 0 to the other node leaders, in chunks below INT_MAX, written inside a passive epoch
       so MPI_Win_sync orders the leader's stores before the node barrier and the other ranks' loads after it */
    MPI_Win_lock_all(MPI_MODE_NOCHECK, stbl_win);
    if(GizmoNodeLeaderComm != MPI_COMM_NULL) {
        for(size_t off = 0; off < nfloat; off += 100000000) {MPI_Bcast(seg + off, (int)DMIN(100000000, nfloat - off), MPI_FLOAT, 0, GizmoNodeLeaderComm);}
    }
    MPI_Win_sync(stbl_win); MPI_Barrier(GizmoNodeComm); MPI_Win_sync(stbl_win);
    MPI_Win_unlock_all(stbl_win);
    StellarTbl.loaded = 1;
    stbl_host = stellar_tables_host_view();
#ifdef GALSF_RESOLVEDISM_TYPE_IA
    stellar_ia_fdead_init();
#endif
    stellar_tables_device_build();
    if(ThisTask == 0) {printf("Stellar evolution tables: %d Z x %d M x %d ages, %.0f MB per node\n", STBL_NZ, STBL_NM, STBL_NAGE, nfloat * sizeof(float) / 1e6);}
}

double stellar_lifetime(double logM, double logZ)
{
    return stbl_interp2d(stbl_host, StellarTbl.lifetime_yr, logM, logZ);
}

double stellar_remnant_mass(double logM, double logZ)
{
    return stbl_interp2d_rt_aware(stbl_host, StellarTbl.remnant_mass, logM, logZ, -1);
}

int stellar_remnant_type(double logM, double logZ) {return stbl_remnant_type(stbl_host, logM, logZ);} /* nearest corner: discrete values */

/* --- PMS duration / feedback delay (2D bilinear) --- */

double stellar_t_PMS(double logM, double logZ)
{
    return stbl_interp2d(stbl_host, StellarTbl.t_PMS, logM, logZ);
}


/* --- 3D trilinear (logM, logZ, log_age) --- */

double stellar_v_wind(double logM, double logZ, double log_age)
{
    return stbl_v_wind(stbl_host, logM, logZ, log_age);
}

double stellar_log_L_LW(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_LW, logM, logZ, log_age);
}

double stellar_log_L_FUV_total(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_FUV_total, logM, logZ, log_age);
}

double stellar_log_L_FUV_M1(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_FUV_M1, logM, logZ, log_age);
}

double stellar_log_L_NUV(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_NUV, logM, logZ, log_age);
}

double stellar_log_L_OPT_NIR(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_OPT_NIR, logM, logZ, log_age);
}

double stellar_log_L_bol(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_bol, logM, logZ, log_age);
}

double stellar_log_Q_ion(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_Q_ion, logM, logZ, log_age);
}

double stellar_log_L_ion_tot(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_ion_tot, logM, logZ, log_age);
}

double stellar_log_L_ion_H0(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_ion_H0, logM, logZ, log_age);
}

double stellar_log_L_ion_He0(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_ion_He0, logM, logZ, log_age);
}

double stellar_log_L_ion_He1(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_ion_He1, logM, logZ, log_age);
}

double stellar_log_L_ion_He2(double logM, double logZ, double log_age)
{
    return stbl_interp3d(stbl_host, StellarTbl.log_L_ion_He2, logM, logZ, log_age);
}


/* --- Surface abundances --- */

double stellar_surface_abundance(double logM, double logZ, double log_age, int elem)
{
    return stbl_surface_abundance(stbl_host, logM, logZ, log_age, elem);
}

double stellar_type_ia_yield(double logZ, int elem)
{
    return stbl_type_ia_yield(stbl_host, logZ, elem);
}

#ifdef GALSF_RESOLVEDISM_TYPE_IA
/* f_dead(t, Z) on the metallicities of the tables and a grid of log age: the mass fraction of the sampled IMF in stars that leave a
   white dwarf and are older than their death at t */
#define IA_FDEAD_NT 381
static const double ia_fdead_logt0 = 6.5, ia_fdead_dlogt = 0.01; /* log10 yr: 3.2 Myr to 20 Gyr */
static double ia_fdead[STBL_NZ][IA_FDEAD_NT];
static void stellar_ia_fdead_init(void)
{
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
    const double m_min = All.IMFSampleMinMass, m_max = All.IMFSampleMaxMass;
#else
    const double m_min = SINGLE_STAR_IMF_MASS_MIN, m_max = SINGLE_STAR_IMF_MASS_MAX_DEFAULT;
#endif
    const int nm = 20000; const double l0 = log10(m_min), dl = (log10(m_max) - l0) / nm, total = single_star_imf_cumulative(m_max) - single_star_imf_cumulative(m_min);
    for(int iz = 0; iz < STBL_NZ; iz++) {
        double *f = ia_fdead[iz]; const double logZ = StellarTbl.log_Z[iz];
        for(int it = 0; it < IA_FDEAD_NT; it++) {f[it] = 0;}
        for(int im = 0; im < nm; im++) {
            const double logM = l0 + (im + 0.5) * dl;
            if(stellar_remnant_type(logM, logZ) != REM_WD) {continue;}
            const double x = (log10(stellar_t_PMS(logM, logZ) + stellar_lifetime(logM, logZ)) - ia_fdead_logt0) / ia_fdead_dlogt;
            if(x > IA_FDEAD_NT - 1) {continue;} /* lives longer than the grid */
            f[(x > 0) ? (int)ceil(x) : 0] += (single_star_imf_cumulative(pow(10., l0 + (im + 1) * dl)) - single_star_imf_cumulative(pow(10., l0 + im * dl))) / total;
        }
        for(int it = 1; it < IA_FDEAD_NT; it++) {f[it] += f[it - 1];}
    }
}

double stellar_ia_fdead(double t_yr, double logZ)
{
    int iz; double fz; stbl_idx_bsearch(StellarTbl.log_Z, STBL_NZ, logZ, &iz, &fz);
    const double x = DMAX(0., DMIN((log10(t_yr) - ia_fdead_logt0) / ia_fdead_dlogt, IA_FDEAD_NT - 1.)); const int it = IMIN((int)x, IA_FDEAD_NT - 2); const double ft = x - it;
    return (1 - fz) * ((1 - ft) * ia_fdead[iz][it] + ft * ia_fdead[iz][it + 1]) + fz * ((1 - ft) * ia_fdead[iz + 1][it] + ft * ia_fdead[iz + 1][it + 1]);
}
#endif

/* Absolute element ejecta tables [Msun] — X_init baked in by table builder.
 * These are the runtime quantities for SN/AGB metal injection. */
double stellar_elem_ej_SN(double logM, double logZ, int elem)
{
    if(elem < 0 || elem >= STBL_NELEM) return 0;
    return stbl_interp2d_rt_aware(stbl_host, StellarTbl.elem_ej_SN_mass, logM, logZ, elem);
}

double stellar_elem_ej_AGB(double logM, double logZ, int elem)
{
    if(elem < 0 || elem >= STBL_NELEM) return 0;
    return stbl_interp2d_rt_aware(stbl_host, StellarTbl.elem_ej_AGB_mass, logM, logZ, elem);
}

double stellar_death_ejecta(double logM, double logZ, double M_death, double *m_k, int winds_returned) {return stbl_death_ejecta(stbl_host, logM, logZ, M_death, m_k, winds_returned);}

/* Cumulative wind ejecta of element `elem` [Msun] from birth up to log_age, ramping to elem_ej_wind_total at death (each corner
   phase-matched with GALSF_RESOLVEDISM_TABLES_PHASE_MATCHED_LOOKUP, at the star's age without it). */
double stellar_elem_ej_wind_cumulative(double logM, double logZ, double log_age, int elem)
{
    return stbl_wind_cumulative(stbl_host, logM, logZ, log_age, elem);
}


#endif /* GALSF_RESOLVEDISM_STELLAR_TABLES */
