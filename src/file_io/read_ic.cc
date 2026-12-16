#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <string.h>
#include <limits.h>


#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../galaxy_sf/single_star_record.h"
#include "../domain/domain.h"
#ifdef CBE_INTEGRATOR_RADIATION
#include "../radiation/rt_functions.h"
#endif

/* Particles of each type in the input file whose header was read last. The io_header keeps a 32-bit
   field for this because the unformatted-binary formats fix its 256-byte layout, but an HDF5 file can
   hold far more than 2^31 particles of a type, so the reader counts from this 64-bit copy instead. Only
   the share each rank receives has to fit a rank-local int, and that is checked against MaxPart. */
static long long npart_in_file[6];
static void npart_in_file_from_binary_header(void) {for(int t = 0; t < 6; t++) {npart_in_file[t] = header.npart[t];}}

/*! This function reads initial conditions that are in the default file format
 * of Gadget, i.e. snapshot files can be used as input files.  However, when a
 * snapshot file is used as input, not all the information in the header is
 * used: THE STARTING TIME NEEDS TO BE SET IN THE PARAMETERFILE.
 * Alternatively, the code can be started with restartflag==2, then snapshots
 * from the code can be used as initial conditions-files without having to
 * change the parameterfile (except for changing the name of the IC file to the snapshot,
 * and ensuring the format tag matches it).  For gas particles, only the internal energy is
 * read, the density and mean molecular weight will be recomputed by the code.
 * When InitGasTemp>0 is given, the gas temperature will be initialzed to this
 * value assuming a mean colecular weight either corresponding to complete
 * neutrality, or full ionization.
 */

/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * in part (adding/removing read items and changing variable units as necessary,
 * changing some parser options, adding run-time flexibility, allowing different
 * input types and structures and compression, updating for modern libraries,
 * and many other under-the-hood changes)
 * by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#ifdef GALSF_RESOLVEDISM
/* the single stars (Type 4 with a record) as read: from initial conditions (RestartFlag 0, INPUT_READ_STELLA_STARS) or a snapshot
   (RestartFlag 2). An absent birth metallicity or formation time arrives as NaN, told apart from a
   value of zero; the fill is per file, so in a multi-file set a star in a file without the dataset is caught. Type 4 without a positive SingleStarDrawnMass is no single star. */
static long long stella_no_drawn_mass, stella_bad_drawn_mass; /* Type 4 particles read from a file without drawn masses (initial conditions); with one that is not finite or negative */
static void stella_stars_check(void)
{
    enum {NO_DRAWN, BAD_AGE, LATE_AGE, BAD_Z, LOW_Z, STARS, LOW_A, BAD_MASS, BAD_DRAWN, BAD_BIRTH_MASS, NCOUNT};
    long long n[NCOUNT] = {0}; n[NO_DRAWN] = stella_no_drawn_mass; n[BAD_DRAWN] = stella_bad_drawn_mass;
    for(int i = 0; i < NumPart; i++) {
        if(P[i].Type != 4) {continue;}
        if(P[i].StarIdx <= 0) {if(isnan(P[i].StellarAge)) {P[i].StellarAge = 0;} continue;}
        const double Zb = SingleStars.Z_birth[single_star_slot(P[i].StarIdx)];
        n[STARS]++;
        if(!isfinite(P[i].StellarAge)) {n[BAD_AGE]++;}
        else if((float)P[i].StellarAge > (float)All.TimeBegin) {n[LATE_AGE]++;} /* as floats: the file may hold single precision */
        else {
            if(P[i].StellarAge > All.TimeBegin) {P[i].StellarAge = All.TimeBegin;} /* clamp float-rounded overshoot so age is never negative */
            if(All.ComovingIntegrationOn && P[i].StellarAge <= 0) {n[LOW_A]++;} /* a formation scale factor; physical time 0 is legal */
        }
        if(!isfinite(Zb)) {n[BAD_Z]++;} else if(Zb < 0 || (Zb == 0 && RestartFlag == 0)) {n[LOW_Z]++;} /* a snapshot may hold a star born in metal-free gas */
        if(!isfinite(P[i].Mass) || P[i].Mass <= 0) {n[BAD_MASS]++;} /* a massless star would be taken for one still collecting its gas */
#ifdef GALSF_RESOLVEDISM_WINDS
        const double Mb = SingleStars.M_birth[single_star_slot(P[i].StarIdx)]; /* 0 = not in the file */
        if(Mb != 0 && !(isfinite(Mb) && Mb >= (1 - 1.e-6) * P[i].Mass * UNIT_MASS_IN_SOLAR)) {n[BAD_BIRTH_MASS]++;} /* 1e-6: the file may hold single precision */
#endif
    }
    MPI_Allreduce(MPI_IN_PLACE, n, NCOUNT, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    if(ThisTask == 0) {
        printf("Single stars: %lld read with their formation time and record\n", n[STARS]);
        if(n[NO_DRAWN]) {printf("Single stars: the ICs have no SingleStarDrawnMass for %lld Type 4 particles: they are not single stars\n", n[NO_DRAWN]);}
        if(n[BAD_AGE]) {printf("Single stars: %lld have no StellarFormationTime dataset or a value that is not finite\n", n[BAD_AGE]);}
        if(n[LATE_AGE]) {printf("Single stars: %lld have a StellarFormationTime after TimeBegin (negative age)\n", n[LATE_AGE]);}
        if(n[LOW_A]) {printf("Single stars: %lld have a formation scale factor of zero or below (ComovingIntegrationOn)\n", n[LOW_A]);}
        if(n[BAD_Z]) {printf("Single stars: %lld have no SingleStarBirthMetallicity dataset or a value that is not finite\n", n[BAD_Z]);}
        if(n[LOW_Z]) {printf("Single stars: %lld have a SingleStarBirthMetallicity %s\n", n[LOW_Z], RestartFlag == 0 ? "of zero or below" : "below zero");}
        if(n[BAD_MASS]) {printf("Single stars: %lld have a mass of zero or below, or not finite\n", n[BAD_MASS]);}
        if(n[BAD_DRAWN]) {printf("Single stars: %lld Type 4 particles have a SingleStarDrawnMass that is not finite or negative\n", n[BAD_DRAWN]);}
        if(n[BAD_BIRTH_MASS]) {printf("Single stars: %lld have a SingleStarBirthMass below their mass, or not finite\n", n[BAD_BIRTH_MASS]);}
        fflush(stdout);
    }
    if(n[BAD_AGE]) {endrun(91603);}
    if(n[LATE_AGE]) {endrun(91604);}
    if(n[BAD_Z]) {endrun(91605);}
    if(n[LOW_Z]) {endrun(91606);}
    if(n[LOW_A]) {endrun(91608);}
    if(n[BAD_MASS]) {endrun(91609);}
    if(n[BAD_DRAWN]) {endrun(91611);}
    if(n[BAD_BIRTH_MASS]) {endrun(91612);}
}
#endif

void read_ic(char *fname)
{
    long i; int num_files, rest_files, ngroups, gr, filenr, primaryTask, lastTask, groupTaskIterator;
    double u_init, molecular_weight; char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];

    cpu_charge(CPU_MISC, measure_time());

#ifdef CBE_INTEGRATOR_OWN_MESH
    /* Reset per-type VlasovMoments-loaded flags before any HDF5 open.
     * Static globals are zero-initialized at process start but this
     * defensive reset covers any future case where read_ic() is called
     * more than once in-process. The flags are then set per PartType in
     * the optional-block HDF5 reader inside the `if(hdf5_dataset >= 0)`
     * branch after H5Dread succeeds. */
    for(int t = 0; t < 6; t++) { CBE_Moments_LoadedFromIC_PType[t] = 0; }
#endif
#ifdef GALSF_RESOLVEDISM
    stella_no_drawn_mass = stella_bad_drawn_mass = 0;
#endif
#ifdef INPUT_READ_STELLA_STARS
    if(RestartFlag == 0 && All.ICFormat != 3) /* a binary file cannot tell that a block of the stars is absent */
    {
        if(ThisTask == 0) {printf("INPUT_READ_STELLA_STARS needs HDF5 initial conditions (ICFormat 3)\n"); fflush(stdout);}
        endrun(91610); gizmo_exit_bad_stop_if_requested("read_ic:stella_stars");
    }
#endif
#ifdef METALS
    for(int t = 0; t < 6; t++) { Metallicity_LoadedFromIC_PType[t] = 0; }
#endif

    NumPart = 0;
    N_gas = 0;
    All.TotNumPart = 0;

    num_files = find_files(fname);

    /* ===== ALL-RANK particle-storage setup (graceful-OOM phase) =====
     * find_files() above read file-0's header on rank 0 and MPI_Bcast it to EVERY rank, so
     * the global particle counts are known symmetrically here -- the one point in the IC path
     * where a collective preflight is safe (read_file() below is subset/turn-dispatched and
     * cannot host one). Compute MaxPart, preflight+allocate the particle storage all-rank,
     * then the read_file turns only read data into the pre-allocated arrays. (Moved out of
     * read_file()'s former `if(All.TotNumPart==0)` block so allocate_memory() is never
     * subset/turn-called from the IC path.) Normal-run behavior is unchanged: identical
     * MaxPart, identical allocations, just hoisted ahead of the per-file turns. */
    if(All.TotNumPart == 0)
    {
        /* find_files() above read file-0's header via the now-soft my_fread(), so a truncated/
         * corrupt header may have set a bad-stop. Validate the input precision here too (the
         * per-file copy of this check still runs inside read_file() for multi-file ICs), then
         * drain BOTH before the header is used to size or allocate anything. */
        /* precision check applies to the unformatted-binary formats only: their layout is implicit,
         * so the header flag is the only record of it. HDF5 datasets carry their own dtype and are
         * read at whatever precision they hold, so the flag cannot constrain that path. */
        if(All.ICFormat != 3)
        {
#ifdef INPUT_IN_DOUBLEPRECISION
            if(!header.flag_doubleprecision) {if(ThisTask == 0) {printf("\nProblem: Code compiled with INPUT_IN_DOUBLEPRECISION, but input files are in single precision!\n"); fflush(stdout);} endrun(11);}
#else
            if(header.flag_doubleprecision) {if(ThisTask == 0) {printf("\nProblem: Code not compiled with INPUT_IN_DOUBLEPRECISION, but input files are in double precision!\n"); fflush(stdout);} endrun(10);}
#endif
        }
        gizmo_exit_bad_stop_if_requested("read_ic:header");   /* drains corrupt-header (soft my_fread) + precision mismatch, before any header-derived sizing/alloc */

        if(header.num_files <= 1)
            for(i = 0; i < 6; i++) { header.npartTotal[i] = (unsigned int) (npart_in_file[i] & 0xFFFFFFFFLL); header.npartTotalHighWord[i] = (unsigned int) (npart_in_file[i] >> 32); }

        All.TotN_gas = header.npartTotal[0] + (((long long) header.npartTotalHighWord[0]) << 32);
        for(i = 0, All.TotNumPart = 0; i < 6; i++)
        {
            All.TotNumPart += header.npartTotal[i];
            All.TotNumPart += (((long long) header.npartTotalHighWord[i]) << 32);
        }
        /* The decomposition's granularity follows the particle load, and this is the first point
           at which that load is known -- before any storage is sized from it.  Settled here once
           for the run; a restart from restart-files carries the value it was given. */
        int lowered_by_leaf_request = 0;
        All.DomainSegmentsPerRank = domain_segments_per_rank_for_particles(All.TotNumPart, &lowered_by_leaf_request);
        PRINT_STATUS("Domain segments per rank: %d (%lld particles over %d ranks%s)",
                     All.DomainSegmentsPerRank, (long long) All.TotNumPart, NTask,
                     lowered_by_leaf_request ? "; top-leaf request lowered by DOMAIN_MAX_REQUESTED_TOPLEAVES" : "");

        for(i = 0; i < 6; i++) {All.MassTable[i] = header.mass[i];}

        /* The total may be any size; what a rank holds is indexed with an int, and the tree's node indices sit
           above the particle range in the same int, which is why the capacity ceiling below stops at INT_MAX/4.
           The per-rank capacity has to fit under that.  Every rank computes the same value, so all stop here
           together if it does not. */
        {
            const double maxpart_wanted = All.PartAllocFactor * (double) balanced_particles_per_rank(All.TotNumPart, NTask);
            const double maxpart_limit = (double) (INT_MAX / 4);
            if(maxpart_wanted > maxpart_limit)
            {
                if(ThisTask == 0)
                {
                    printf("%lld particles over %d ranks need %.0f particle slots per rank (PartAllocFactor=%g), more than a rank "
                           "can index (%.0f). Run on at least %.0f ranks.\n", (long long) All.TotNumPart, NTask, maxpart_wanted,
                           All.PartAllocFactor, maxpart_limit, ceil(maxpart_wanted / maxpart_limit * (double) NTask));
                    fflush(stdout);
                }
                endrun(91571);
                gizmo_exit_bad_stop_if_requested("read_ic:maxpart");
            }
        }
        All.MaxPart = (int) (All.PartAllocFactor * balanced_particles_per_rank(All.TotNumPart, NTask));	/* sets the maximum number of particles that may reside on a processor */
        /* The one place the gas COUNT decides whether gas storage exists: no storage exists yet to
           ask instead, and a run's initial conditions are what settle it for the rest of the run.
           Everywhere after this reads the storage, never the count -- see the helper. */
        All.MaxPartGas = (All.TotN_gas > 0) ? All.MaxPart : 0;
        All.MaxPartAssignable = All.MaxPart;   /* how many LOCAL particles a rank may be assigned, as
                                                  opposed to how much storage it has.  The two start
                                                  equal and the same expression on every rank makes the
                                                  assignment cap uniform without communication. */
        /* Fix, for the whole run, the largest particle capacity a rank may ever be raised to, and
         * with it the gravity tree's node-index base.  Particle indices occupy
         * [0,TreeNodeIndexBase) and every node/foreign-node/pseudo-particle index sits above it, so
         * the base only has to exceed any local particle index that can ever occur; it is not a
         * memory size and nothing is allocated from it.
         *
         * The ceiling divides the node's memory among the ranks sharing it and spends the whole
         * share on particle slots.  That is a deliberate over-estimate -- the tree, transport
         * buffers and the arena need room too -- because erring high costs almost nothing here
         * while erring low would refuse a capacity the machine could have supplied.  Whether the
         * memory is really there remains the allocator's answer at the moment it is asked.
         * The second term keeps the tree's per-particle side arrays, which are sized from this
         * ceiling, to a small share of the node: they cost a couple of dozen bytes per slot
         * against a couple of thousand for the particle arrays, so on a run with substantial
         * per-particle physics the memory term binds and this one never does; it only takes over
         * for configurations whose particles are small enough that the ratio stops being tiny.
         * Where the node's memory cannot be read, a multiple of the balanced particle count stands
         * in -- it needs only to be comfortably above any capacity such a run would reach.
         * A MAXIMUM across ranks keeps the value identical everywhere, which is what lets the node
         * index base be a shared constant; on the homogeneous nodes these runs use, every rank
         * computes the same number anyway.
         *
         * Whether the FULL index space (base plus the node, foreign-node and pseudo-particle
         * ranges above it) fits an int depends on capacities that are not known until a tree is
         * built, so the authoritative check lives in force_treeallocate.  A ceiling that leaves no
         * room for the particle range is unusable, so ask for a stop and leave the base at 0: the
         * tree-readiness checks then read "no tree" rather than accepting a base that collides with
         * particle indices.  The stop drains at the poll below, before any of this is used. */
        {
            long long bytes_per_slot = (long long) sizeof(struct particle_data)
                                     + 2 + 3 * (long long) sizeof(int);
            if(All.TotN_gas > 0) {bytes_per_slot += (long long) sizeof(struct gas_cell_data);}
            const long long tree_aux_bytes_per_slot = 2 * (long long) sizeof(int);   /* Father + Nextnode's particle segment */
            const double    tree_aux_share_of_node  = 0.05;

            /* Take the memory of the least generous node and the crowding of the most
             * crowded one, so the share below is the smallest any rank actually has.  The
             * result is the same number everywhere without a second reduction over it: a
             * maximum over per-rank shares would instead let a partly-filled node -- one
             * rank where its peers hold eight -- hand every other rank a share eight times
             * what it owns, and the tree side arrays are allocated from this, not merely
             * bounded by it. */
            long long mem_total_kb = 0, committed_kb = 0, swaptot_kb = 0, swapfree_kb = 0;
            (void) report_comittable_memory(&mem_total_kb, &committed_kb, &swaptot_kb, &swapfree_kb);
            gizmo_node_comm_init();
            long long ranks_per_node = (GizmoRanksThisNode > 0) ? (long long) GizmoRanksThisNode : 1;
            if(mem_total_kb <= 0) {mem_total_kb = LLONG_MAX;}   /* unreadable here; let a peer that can read it decide */
            MPI_Allreduce(MPI_IN_PLACE, &mem_total_kb,   1, MPI_LONG_LONG, MPI_MIN, MPI_COMM_WORLD);
            MPI_Allreduce(MPI_IN_PLACE, &ranks_per_node, 1, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);

            /* Also stay within reach of what this run could plausibly need.  The memory
             * terms alone say nothing about the problem size, so a small run on a large
             * machine would size the tree side arrays for hundreds of millions of slots it
             * will never hold -- and they are written in full at every tree build.  The
             * starting capacity already carries the user's imbalance allowance, so a wide
             * multiple of it is far above anything a run reaches while still being finite. */
            long long cap = 16LL * (long long) All.MaxPart;
            if(mem_total_kb > 0 && mem_total_kb != LLONG_MAX)
            {
                const long long share = mem_total_kb * 1024 / ranks_per_node;
                const long long cap_mem = share / bytes_per_slot;
                const long long cap_aux = (long long)(tree_aux_share_of_node * (double) share)
                                          / tree_aux_bytes_per_slot;
                if(cap_mem < cap) {cap = cap_mem;}
                if(cap_aux < cap) {cap = cap_aux;}
            }
            if(cap < (long long) All.MaxPart) {cap = (long long) All.MaxPart;}   /* never below what is already allocated */
            if(cap > (long long)(INT_MAX / 4)) {cap = (long long)(INT_MAX / 4);}
            const long long cap_uniform = cap;   /* every rank computed this from the same reduced inputs */

            if(cap_uniform < (long long) All.MaxPart)
            {
                if(ThisTask == 0) {printf("MaxPart=%d is too large for the tree's integer index space (the largest usable ceiling, %lld, is below the particle range). Use more ranks, or lower PartAllocFactor.\n", All.MaxPart, cap_uniform); fflush(stdout);}
                endrun(90001021);
            }
            else
            {
                All.MaxPartExpandable = (int) cap_uniform;
                All.TreeNodeIndexBase = All.MaxPartExpandable;
                if(ThisTask == 0) {printf("Allocating %d particle slots per rank; capacity may rise to %d; tree node indices start at %d.\n", All.MaxPart, All.MaxPartExpandable, All.TreeNodeIndexBase); fflush(stdout);}
            }
        }

        /* All-rank preflight + allocate. allocate_memory(1) sets a SOFT bad-stop (not an
         * fatal hard-exit) on a preflight/UVM/STL OOM; CommBuffer gets the same cheap arena
         * preflight (it is now in an all-rank phase). The poll below reconciles any of these
         * across ranks and finalizes cleanly BEFORE any P/CellP/CommBuffer is dereferenced. */
        (void) allocate_memory(1);

        {
            size_t cbuf_bytes = comm_chunk_bytes();
            if(!gizmo_alloc_fits_all_ranks(gizmo_mymalloc_rounded_size(cbuf_bytes), 1))
                gizmo_request_controlled_stop(2, "read_ic: CommBuffer arena preflight won't fit on >=1 rank", __FILE__, __LINE__, __FUNCTION__);
            else
                CommBuffer = mymalloc("CommBuffer", cbuf_bytes);
        }

        if(RestartFlag >= 2)
        {
            All.Time = All.TimeBegin = header.time;
            set_cosmo_factors_for_current_time();
        }
        gizmo_exit_bad_stop_if_requested("read_ic:alloc");   /* drains particle-storage + CommBuffer OOM, before any P/CellP/CommBuffer use */

#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
        for(int i = 0; i < All.MaxPartGas; i++) {CellP[i].SpawnedEjectaOrigin = 0;}
#endif
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR
        {int i_rf; for(i_rf = 0; i_rf < All.MaxPart; i_rf++) {P[i_rf].Refinement_Flag = 0;}} /* zero the refinement tag across the whole allocated range before reads, so a particle whose IC lacks the RefinementFlag dataset defaults to untagged rather than garbage; the block read below overwrites with the true tag where present */
#endif
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
        for(int i_cbe = 0; i_cbe < All.MaxPartGas; i_cbe++) {
            CellP[i_cbe].CBE_MaxSignalVel = 0;
            for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) {
                CellP[i_cbe].CBE_basis_out_mass_dt[kb] = 0;
                for(int km = 0; km < CBE_INTEGRATOR_NMOMENTS; km++) {
                    CellP[i_cbe].CBE_basis_moments[kb][km] = 0;
                    CellP[i_cbe].CBE_basis_moments_pred[kb][km] = 0;
                    CellP[i_cbe].CBE_basis_moments_dt[kb][km] = 0;
                }
            }
        }
#endif
    }

    rest_files = num_files;

    while(rest_files > NTask)
    {
        snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s.%d", fname, ThisTask + (rest_files - NTask));
        if(All.ICFormat == 3) {snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s.%d.hdf5", fname, ThisTask + (rest_files - NTask));}

        ngroups = NTask / All.NumFilesWrittenInParallel;
        if((NTask % All.NumFilesWrittenInParallel)) {ngroups++;}
        groupTaskIterator = (ThisTask / ngroups) * ngroups;

        for(gr = 0; gr < ngroups; gr++)
        {
            if(ThisTask == (groupTaskIterator + gr)) {(void)read_file(buf, ThisTask, ThisTask);}	/* ok, it's this processor's turn */
            /* All-rank drain replaces the post-turn barrier (one collective, same sync): an IC
             * read failure on the turn's rank set a soft bad-stop inside read_file(); collect it
             * here and finalize cleanly BEFORE read_ic continues into myfree(CommBuffer)/mass-init/
             * P[] loops on junk state. No MPI_Abort, node releases. */
            gizmo_exit_bad_stop_if_requested("read_ic:read_file_turn");
        }
        rest_files -= NTask;
    }


    if(rest_files > 0)
    {
        distribute_file(rest_files, 0, 0, NTask - 1, &filenr, &primaryTask, &lastTask);

        if(num_files > 1)
        {
            snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s.%d", fname, filenr);
            if(All.ICFormat == 3)
                snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s.%d.hdf5", fname, filenr);
        }
        else
        {
            snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s", fname);
            if(All.ICFormat == 3)
                snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s.hdf5", fname);
        }

        ngroups = rest_files / All.NumFilesWrittenInParallel;
        if((rest_files % All.NumFilesWrittenInParallel))
            ngroups++;

        for(gr = 0; gr < ngroups; gr++)
        {
            if((filenr / All.NumFilesWrittenInParallel) == gr) {(void)read_file(buf, primaryTask, lastTask);}	/* ok, it's this processor's turn */
            gizmo_exit_bad_stop_if_requested("read_ic:read_file_turn");
        }
    }


    myfree(CommBuffer);

#ifdef CBE_INTEGRATOR_OWN_MESH
    /* Multi-rank fix: CBE_Moments_LoadedFromIC_PType[] is set
     * inside read_file()'s H5Dread block, which only fires on the task
     * that actually reads the file (primaryTask via distribute_file for
     * the single-file case, or each task's own file when num_files>=NTask).
     * Other tasks receive their share of the loaded VlasovMoments data via
     * MPI distribution from the reading task, but their per-type flag
     * stays at 0. Without this broadcast, do_cbe_initialization would call
     * cbe_synthesize_cold_default on non-reading ranks and overwrite the
     * correctly-distributed loaded data with placeholder synth. MAX-reduce
     * the flags so any rank that loaded the dataset propagates the truth
     * to all ranks. */
    {
        int loaded_local[6];
        for(int t = 0; t < 6; t++) { loaded_local[t] = CBE_Moments_LoadedFromIC_PType[t]; }
        MPI_Allreduce(loaded_local, CBE_Moments_LoadedFromIC_PType, 6, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
#ifdef METALS
    MPI_Allreduce(MPI_IN_PLACE, Metallicity_LoadedFromIC_PType, 6, MPI_INT, MPI_MAX, MPI_COMM_WORLD); /* set only on the tasks that read a file */
    if(ThisTask == 0) {for(int t = 0; t < 6; t++) {
        if(Metallicity_LoadedFromIC_PType[t] == 1) {printf("IC Metallicity kept for particle type %d (%d species) in place of InitMetallicity\n", t, (int) NUM_METAL_SPECIES);}
        if(Metallicity_LoadedFromIC_PType[t] == 2) {printf("IC Metallicity of particle type %d does not have this build's %d species: it is initialized from InitMetallicity as before\n", t, (int) NUM_METAL_SPECIES);}}}
#endif

    if(header.flag_ic_info != FLAG_SECOND_ORDER_ICS)
    {
        /* this makes sure that masses are initialized in the case that the mass-block is empty for this particle type */
        for(i = 0; i < NumPart; i++) {if(All.MassTable[P[i].Type] != 0) {P[i].Mass = All.MassTable[P[i].Type];}}
    }

    /* zero this out, since various operations in the code will want to change particle
     masses and keeping MassTable fixed won't allow that to happen */
    for(i=0;i<6;i++) All.MassTable[i]=0;


#if defined(SINK_PARTICLES)
#if defined(SINK_SWALLOWGAS) || defined(SINK_WIND_KICK) || defined(SINK_GRAVACCRETION) || defined(SINK_GRAVCAPTURE_GAS) || defined(SINK_SEED_FROM_LOCALGAS)
    if(RestartFlag == 0) {All.MassTable[5] = 0;}
#endif
#endif

#ifdef GALSF
    if(RestartFlag == 0)
    {
        if(All.MassTable[4] == 0 && All.MassTable[0] > 0)
        {
            All.MassTable[0] = 0;
            All.MassTable[4] = 0;
        }
    }
#endif

#if defined(GALSF_FB_MECHANICAL) || defined(GALSF_FB_THERMAL)
    if(RestartFlag == 0)
    {
        All.MassTable[2] = 0;
        All.MassTable[3] = 0;
        All.MassTable[4] = 0;
    }
#endif

    u_init = All.InitGasTemp / ((GAMMA_DEFAULT-1) * U_TO_TEMP_UNITS);

    molecular_weight = 4 / (8 - 5 * (1 - HYDROGEN_MASSFRAC)); /* assume full ionization */
    if(All.InitGasTemp < 1.0e4) {molecular_weight = 4 / (1 + 3 * HYDROGEN_MASSFRAC);} /* assume neutral gas */
#if defined(COOL_LOW_TEMPERATURES) || defined(COOL_GRACKLE)
    if(All.InitGasTemp < 1.0e3 && All.ComovingIntegrationOn==0) {molecular_weight =  1. / ( HYDROGEN_MASSFRAC*0.5 + (1-HYDROGEN_MASSFRAC)/4. + 1./(16.+12.));} /* assume fully molecular [self-consistency requires cooling can handle this, and that this is intended to represent dense gas, not e.g. neutral early-universe gas] */
#endif

    u_init /= molecular_weight;

    All.InitGasU = u_init;

    if(RestartFlag == 0)
    {
        if(All.InitGasTemp > 0)
        {
            for(i = 0; i < N_gas; i++)
            {
                if(ThisTask == 0 && i == 0) // && CellP[i].InternalEnergy == 0)
                    {printf("Initializing u from InitGasTemp : InitGasTemp=%g InitGasU=%g MinEgySpec=%g CellP[0].InternalEnergy=%g\n",
                           All.InitGasTemp,All.InitGasU,All.MinEgySpec,CellP[i].InternalEnergy);}

                CellP[i].InternalEnergy = All.InitGasU;
            }
        }
    }

    for(i = 0; i < N_gas; i++) {CellP[i].InternalEnergyPred = CellP[i].InternalEnergy = DMAX(All.MinEgySpec, CellP[i].InternalEnergy);}
#ifdef GALSF_RESOLVEDISM
#ifdef INPUT_READ_STELLA_STARS
    if(RestartFlag == 0) {stella_stars_check();}
#endif
    if(RestartFlag == 2) {stella_stars_check();}
#endif
    gizmo_exit_bad_stop_if_requested("read_ic:done");   /* final all-rank drain (replaces the closing barrier) */
    if(ThisTask == 0) {printf("Reading done. Total number of particles :  %d%09d\n\n", (int) (All.TotNumPart / 1000000000), (int) (All.TotNumPart % 1000000000)); fflush(stdout);}

    cpu_charge(CPU_SNAPSHOT, measure_time());
}


/*! Cursor over the float-valued elements of CommBuffer. The staged width depends on the input
 *  format (get_input_float_bytes is the SSOT): HDF5 blocks arrive as double, unformatted-binary
 *  blocks at the compile-time MyInputFloat/MyInputPosFloat width. Dereferencing yields a double
 *  either way, so the unpack below is written once and is correct for both.
 */
static_assert(sizeof(MyInputFloat) == sizeof(float) || sizeof(MyInputFloat) == sizeof(double), "MyInputFloat must be float or double: input_float_cursor treats any non-double staged width as float");
static_assert(sizeof(MyInputPosFloat) == sizeof(float) || sizeof(MyInputPosFloat) == sizeof(double), "MyInputPosFloat must be float or double: see input_float_cursor");

struct input_float_cursor
{
    const char *ptr; size_t width;
    input_float_cursor(const void *buf, size_t w) : ptr((const char *) buf), width(w) {}
    double at(long i) const {return (width == sizeof(double)) ? ((const double *) ptr)[i] : ((const float *) ptr)[i];}
    double operator*(void) const {return at(0);}
    double operator[](long i) const {return at(i);}
    input_float_cursor &operator++(void) {ptr += width; return *this;}
    input_float_cursor operator++(int) {input_float_cursor prev = *this; ptr += width; return prev;}
    input_float_cursor &operator+=(long i) {ptr += i * (long) width; return *this;}
};

/*! This function reads out the buffer that was filled with particle data.
 */
void empty_read_buffer(enum iofields blocknr, int offset, int pc, int type)
{
    long n, k; MyIDType *ip; int *ip_int;
    input_float_cursor fp(CommBuffer, get_input_float_bytes(blocknr));
    input_float_cursor fp_pos(CommBuffer, get_input_float_bytes(IO_POS));
    ip = (MyIDType *) CommBuffer;
    ip_int = (int *) CommBuffer;

    switch(blocknr)
    {
        case IO_POS:		/* positions */
            for(n = 0; n < pc; n++)
                for(k = 0; k < 3; k++)
                {
                    P[offset + n].Pos[k] = *fp_pos++;
                    // P[offset + n].Pos[k] += 0.5*All.BoxSize; /* manually turn on for some ICs */
                }

            for(n = 0; n < pc; n++) {P[offset + n].Type = type;}	/* initialize type here as well */
            break;

        case IO_VEL:		/* velocities */
            for(n = 0; n < pc; n++) {for(k = 0; k < 3; k++) {P[offset + n].Vel[k] = *fp++;}}
            break;

        case IO_ID:		/* particle ID */
            for(n = 0; n < pc; n++) {P[offset + n].ID = (MyIDType) (*ip++);}
            break;

        case IO_CHILD_ID:		// particle child ID //
            if(RestartFlag == 2 || (RestartFlag == 0 && KEEP_CHILD_IDS_FROM_FILE)) {for(n = 0; n < pc; n++) {P[offset + n].ID_child_number = *ip++;}}
#ifdef SUBFIND_HBT
            if(RestartFlag == 3) {for(n = 0; n < pc; n++) {P[offset + n].ID_child_number = *ip++;}}
#endif
            break;

        case IO_GENERATION_ID:		// particle generation ID //
            if(RestartFlag == 2 || (RestartFlag == 0 && KEEP_CHILD_IDS_FROM_FILE)) {for(n = 0; n < pc; n++) {P[offset + n].ID_generation = *ip++;}}
#ifdef SUBFIND_HBT
            if(RestartFlag == 3) {for(n = 0; n < pc; n++) {P[offset + n].ID_generation = *ip++;}}
#endif
            break;

        case IO_REFINE_FLAG:		// nuclear-zoom refinement tag; read on ALL restart flags (incl. fresh IC start) so tagged ICs work as intended //
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR
            for(n = 0; n < pc; n++) {P[offset + n].Refinement_Flag = *ip++;}
#endif
            break;

        case IO_MASS:		/* particle mass */
            for(n = 0; n < pc; n++) {P[offset + n].Mass = *fp++;}
            break;

        case IO_U:			/* temperature */
            for(n = 0; n < pc; n++) {CellP[offset + n].InternalEnergy = *fp++;}
            break;

        case IO_RHO:		/* density */
            for(n = 0; n < pc; n++) {CellP[offset + n].Density = *fp++;}
            break;

        case IO_NE:		/* electron abundance */
#if defined(COOLING) || defined(RT_CHEM_PHOTOION)
#ifndef CHIMES
            for(n = 0; n < pc; n++) {CellP[offset + n].Ne = *fp++;}
#endif
#endif
            break;

        /* Grackle species: on a snapshot restart they continue from the file (a fresh start sets them in init()) */
        case IO_grHI:
#if (COOL_GRACKLE_CHEMISTRY >= 1)
            for(n = 0; n < pc; n++) {CellP[offset + n].grHI = *fp++;}
#endif
            break;
        case IO_grHII:
#if (COOL_GRACKLE_CHEMISTRY >= 1)
            for(n = 0; n < pc; n++) {CellP[offset + n].grHII = *fp++;}
#endif
            break;
        case IO_grHM:
#if (COOL_GRACKLE_CHEMISTRY >= 1)
            for(n = 0; n < pc; n++) {CellP[offset + n].grHM = *fp++;}
#endif
            break;
        case IO_grHeI:
#if (COOL_GRACKLE_CHEMISTRY >= 1)
            for(n = 0; n < pc; n++) {CellP[offset + n].grHeI = *fp++;}
#endif
            break;
        case IO_grHeII:
#if (COOL_GRACKLE_CHEMISTRY >= 1)
            for(n = 0; n < pc; n++) {CellP[offset + n].grHeII = *fp++;}
#endif
            break;
        case IO_grHeIII:
#if (COOL_GRACKLE_CHEMISTRY >= 1)
            for(n = 0; n < pc; n++) {CellP[offset + n].grHeIII = *fp++;}
#endif
            break;
        case IO_grH2I:
#if (COOL_GRACKLE_CHEMISTRY >= 2)
            for(n = 0; n < pc; n++) {CellP[offset + n].grH2I = *fp++;}
#endif
            break;
        case IO_grH2II:
#if (COOL_GRACKLE_CHEMISTRY >= 2)
            for(n = 0; n < pc; n++) {CellP[offset + n].grH2II = *fp++;}
#endif
            break;
        case IO_grDI:
#if (COOL_GRACKLE_CHEMISTRY >= 3)
            for(n = 0; n < pc; n++) {CellP[offset + n].grDI = *fp++;}
#endif
            break;
        case IO_grDII:
#if (COOL_GRACKLE_CHEMISTRY >= 3)
            for(n = 0; n < pc; n++) {CellP[offset + n].grDII = *fp++;}
#endif
            break;
        case IO_grHDI:
#if (COOL_GRACKLE_CHEMISTRY >= 3)
            for(n = 0; n < pc; n++) {CellP[offset + n].grHDI = *fp++;}
#endif
            break;


        case IO_KERNELRADIUS:		/* gas kernel length */
            for(n = 0; n < pc; n++) {P[offset + n].KernelRadius = *fp++;}
            break;

        case IO_DELAYTIME:
#ifdef GALSF_SUBGRID_WINDS
            for(n = 0; n < pc; n++) {CellP[offset + n].DelayTime = *fp++;}
#endif
            break;

#ifdef GALSF_RESOLVEDISM
        case IO_SINGLE_STAR_DRAWN_MASS: /* a star with a drawn mass > 0 gets a record; the birth metallicity fills it, so the
                                           drawn mass is read first (it comes first in enum iofields) */
        case IO_SINGLE_STAR_BIRTH_Z:
            for(n = 0; n < pc; n++) {
                double v = *fp++;
                if(blocknr == IO_SINGLE_STAR_DRAWN_MASS) {
                    if(P[offset + n].Type == 4 && !(isfinite(v) && v >= 0)) {stella_bad_drawn_mass++;}
                    if(isfinite(v) && v > 0 && P[offset + n].StarIdx <= 0) {struct single_star_record r; memset(&r, 0, sizeof(r)); P[offset + n].StarIdx = single_star_record_new(&r);}
                    if(P[offset + n].StarIdx > 0) {SingleStars.M_drawn[single_star_slot(P[offset + n].StarIdx)] = v;}
                } else if(P[offset + n].StarIdx > 0) {SingleStars.Z_birth[single_star_slot(P[offset + n].StarIdx)] = v;}
            }
            break;
#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
        case IO_SINGLE_STAR_BIRTH_DENSITY: /* fills an existing record */
            for(n = 0; n < pc; n++) {double v = *fp++; if(P[offset + n].StarIdx > 0) {SingleStars.rho_birth[single_star_slot(P[offset + n].StarIdx)] = (float) v;}}
            break;
#ifdef GALSF_FB_MECHANICAL
        case IO_SINGLE_STAR_EVENT_BITS: /* fills an existing record; absent = alive; 3 (past death at the start) holds for the run of a snapshot, a fresh start decides it again */
            for(n = 0; n < pc; n++) {int v = *ip_int++; if(P[offset + n].StarIdx > 0) {SingleStars.event_bits[single_star_slot(P[offset + n].StarIdx)] = (v == 1 || v == 2 || (v == 3 && RestartFlag != 0)) ? (uint8_t) v : 0;}}
            break;
#ifdef GALSF_RESOLVEDISM_WINDS
        case IO_SINGLE_STAR_LAST_WIND_LOG_AGE: /* both fill an existing record; absent = 0: single_star_wind_state_at_start */
        case IO_SINGLE_STAR_BIRTH_MASS:
            for(n = 0; n < pc; n++) {double v = *fp++; if(P[offset + n].StarIdx > 0) {((blocknr == IO_SINGLE_STAR_BIRTH_MASS) ? SingleStars.M_birth : SingleStars.last_wind_log_age)[single_star_slot(P[offset + n].StarIdx)] = (blocknr == IO_SINGLE_STAR_BIRTH_MASS || isfinite(v)) ? v : 0;}}
            break;
#endif
#endif
#endif
#endif
        case IO_AGE:		/* Age of stars */
#ifdef GALSF
            for(n = 0; n < pc; n++) {P[offset + n].StellarAge = *fp++;}
#endif
            break;

        case IO_GRAINSIZE:
#ifdef GRAIN_FLUID
            for(n = 0; n < pc; n++) {P[offset + n].Grain_Size = *fp++;}
#endif
            break;

        case IO_GRAIN_COMPOSITION:
#ifdef GRAIN_EVOLUTION
            for(n = 0; n < pc; n++)
                for(k = 0; k < GRAIN_NUM_SPECIES; k++) P[offset + n].Composition[k] = *fp++;
#endif
            break;

        case IO_GRAINTYPE:
#if defined(PIC_MHD)
            for(n = 0; n < pc; n++) {P[offset + n].MHD_PIC_SubType = *ip_int++;}
#endif
            break;

        case IO_SPAWNED_EJECTA_ORIGIN:
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
            for(n = 0; n < pc; n++) {
                const int origin = *ip_int++;
                CellP[offset + n].SpawnedEjectaOrigin = (origin == 1 || origin == 2) ? origin : 0;
            }
#endif
            break;

        case IO_FLUIDTYPE:
#ifdef HYDRO_MULTIFLUID
            for(n = 0; n < pc; n++) {P[offset + n].FluidType = (unsigned char) (*ip_int++);}
#endif
            break;

        case IO_Z:			/* Gas and star metallicity */
#ifdef METALS
            for(n = 0; n < pc; n++) {
                int nmax=NUM_METAL_SPECIES;
                if(RestartFlag==2 && All.ICFormat==3 && header.flag_metals<NUM_METAL_SPECIES && header.flag_metals>0) {nmax=header.flag_metals;} // special clause to catch cases where read-in snapshot did not use all the metals fields we want to read now
                for(k=0;k<nmax;k++) {P[offset + n].Metallicity[k] = *fp++;} // normal read-in
                if(nmax<NUM_METAL_SPECIES) {for(k=nmax;k<NUM_METAL_SPECIES;k++) {P[offset + n].Metallicity[k]=0;}} // any extra fields zero'd
            }
#endif
            break;

       case IO_DUSTCHEMZMET:
#if defined(GALSF_ISMDUSTCHEM_MODEL)
            for(n = 0; n < pc; n++) {
                for(k = 0; k < NUM_ISMDUSTCHEM_ELEMENTS; k++) {CellP[offset + n].ISMDustChem_Dust_Metal[k] = *fp++;} // Get dust fractions
                for(k = 0; k < NUM_ISMDUSTCHEM_SOURCES; k++) {CellP[offset + n].ISMDustChem_Dust_Source[k] = (*fp++) * CellP[offset + n].ISMDustChem_Dust_Metal[0];} // Then get the sources of dust, converting from dust mass fraction to total gas mass fraction
            }
#endif
            break;

        case IO_DUSTCHEMSPECIESMET:
#if defined(GALSF_ISMDUSTCHEM_MODEL)
            for(n = 0; n < pc; n++) {for(k = 0; k < NUM_ISMDUSTCHEM_SPECIES; k++) {CellP[offset + n].ISMDustChem_Dust_Species[k] = *fp++;}} // Get dust species fractions
#endif
            break;

        case IO_ISMDUSTCHEMMOL:    /* gas dust species following Species routines */
#if defined(GALSF_ISMDUSTCHEM_MODEL) && !defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
            for(n = 0; n < pc; n++) {CellP[offset + n].ISMDustChem_MassFractionInDenseMolecular = *fp++; CellP[offset + n].ISMDustChem_C_in_CO = *fp++;}
#endif
            break;

        case IO_DUSTCHEMGRAINBINNUMBERS:
#if defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
            // Need to check whether the number of grain size bins is the same as the snapshot. If not zero extra bins for now and recalcuate them later in the code
            for(n = 0; n < pc; n++) {
                int nmax=NUM_ISMDUSTCHEM_SIZE_BINS;
                for(k=0;k<NUM_ISMDUSTCHEM_SPECIES;k++) {
                    int kf;
                    for(kf=0;kf<nmax;kf++) { // normal read-in
                        // Grain bin number are stored in special units
                        CellP[offset + n].ISMDustChem_Dust_NumberInBin[k][kf] = (*fp++) * UNIT_GRAIN_NUMBER;
                        if (CellP[offset + n].ISMDustChem_Dust_NumberInBin[k][kf] < 0) {CellP[offset + n].ISMDustChem_Dust_NumberInBin[k][kf] = 0;}
                    } 
                    if(nmax<NUM_ISMDUSTCHEM_SIZE_BINS) {for(kf=nmax;kf<NUM_ISMDUSTCHEM_SIZE_BINS;kf++) {CellP[offset + n].ISMDustChem_Dust_NumberInBin[k][kf]=0;}} // any extra fields zero'd
                }
            }
#endif
            break;

        case IO_DUSTCHEMGRAINBINMASS:
#if defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
            for(n = 0; n < pc; n++) {
                // Check whether the desired number of grain size bins is the same as the snapshot. 
                // If not zero extra bins for now and recalcuate them later in the code.
                int nmax=NUM_ISMDUSTCHEM_SIZE_BINS;
                // The code outputs the bin mass but does not track it directly, instead tracking the bin slope
                // which depends on the bin number, mass, and bin edges. Bin mass is temporarily stored in 
                // the slope field and then the slope is recalculated in Initialize_ISMDustChemEvo_Particle_Variables(, P, CellP)
                for(k=0;k<NUM_ISMDUSTCHEM_SPECIES;k++) {
                    int kf;
                    for(kf=0;kf<nmax;kf++) { // normal read-in
                        CellP[offset + n].ISMDustChem_Dust_SlopeInBin[k][kf] = (*fp++) * UNIT_MASS_IN_CGS;
                        if (CellP[offset + n].ISMDustChem_Dust_SlopeInBin[k][kf] < 0) {CellP[offset + n].ISMDustChem_Dust_SlopeInBin[k][kf] = 0;}
                    } 
                    if(nmax<NUM_ISMDUSTCHEM_SIZE_BINS) {for(kf=nmax;kf<NUM_ISMDUSTCHEM_SIZE_BINS;kf++) {CellP[offset + n].ISMDustChem_Dust_SlopeInBin[k][kf]=0;}} // any extra fields zero'd
                }
            }
#endif
            break;

        case IO_NONIDEAL_FLUX:	/* evolved non-ideal MHD field: restored on a snapshot restart; absent from the file -> zeros */
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
            for(n = 0; n < pc; n++) {for(k = 0; k < 3; k++) {CellP[offset + n].NonIdealMHDFluxPred[k] = *fp++;}}
#endif
            break;

        case IO_BFLD:		/* Magnetic field */
#ifdef MAGNETIC
            for(n = 0; n < pc; n++)
            {
                for(k = 0; k < 3; k++) {CellP[offset + n].BPred[k] = *fp++;}
                CellP[offset + n].divB = 0;
#ifdef DIVBCLEANING_DEDNER
                CellP[offset + n].Phi = 0;
                CellP[offset + n].PhiPred = 0;
#endif
            }
#endif
            break;

        case IO_SINKMASS:
#ifdef SINK_PARTICLES
            for(n = 0; n < pc; n++) {P[offset + n].Sink_Mass = *fp++;}
#endif
            break;

        case IO_SINKDUSTMASSACC:
#if defined(SINK_PARTICLES) && defined(GRAIN_FLUID)
            for(n = 0; n < pc; n++) {P[offset + n].Sink_Dust_Mass = *fp++;}
#endif
            break;

        case IO_SINK_DIST:
            break;

        case IO_SINK_ANGMOM:
#ifdef SINK_FOLLOW_ACCRETED_ANGMOM
            for(n = 0; n < pc; n++) {for(k = 0; k < 3; k++) {P[offset + n].Sink_Specific_AngMom[k] = *fp++;}}
#endif
            break;

        case IO_SINKMASSALPHA:
#ifdef SINK_ALPHADISK_ACCRETION
            for(n = 0; n < pc; n++) {P[offset + n].Sink_Mass_Reservoir = *fp++;}
#endif
            break;

        case IO_SINKMDOT:
#ifdef SINK_PARTICLES
            for(n = 0; n < pc; n++) {P[offset + n].Sink_Mdot = *fp++;}
#endif
            break;

        case IO_R_PROTOSTAR:
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
            for(n = 0; n < pc; n++) {P[offset + n].ProtoStellarRadius_inSolar = *fp++;}
#endif
            break;

        case IO_MASS_D_PROTOSTAR:
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
            for(n = 0; n < pc; n++) {P[offset + n].Mass_D = *fp++;}
#endif
            break;

        case IO_ZAMS_MASS:
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
            for(n = 0; n < pc; n++) {P[offset + n].ZAMS_Mass = *fp++;}
#endif
            break;

        case IO_STAGE_PROTOSTAR:
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
            for(n = 0; n < pc; n++) {P[offset + n].ProtoStellarStage = *ip_int++;}
#endif
            break;
            
        case IO_AGE_PROTOSTAR:
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
            for(n = 0; n < pc; n++) {P[offset + n].ProtoStellarAge = *fp++;}
#endif
            break;

        case IO_LUM_SINGLESTAR:
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
            for(n = 0; n < pc; n++) {P[offset + n].StarLuminosity_Solar = *fp++;}

#endif
            break;

        case IO_SINKPROGS:
#ifdef SINK_COUNTPROGS
            for(n = 0; n < pc; n++) {P[offset + n].Sink_CountProgs = *ip_int++;}
#endif
            break;

        case IO_EOSTEMP:
            for(n = 0; n < pc; n++) {CellP[offset + n].Temperature = *fp++;}
            break;

#ifdef TWO_TEMPERATURE_PLASMA
        /* the electron temperature is integrated state under the two-temperature module, not a
         * per-step cache, so a snapshot restart has to read it back: u_e_cell is not written to
         * snapshots and eos.cc rebuilds it from this value on the first call */
        case IO_TWOTEMP_TE:
            for(n = 0; n < pc; n++) {CellP[offset + n].T_e_cell = *fp++;}
            break;
#endif

        case IO_EOSABAR:
#ifdef EOS_CARRIES_ABAR
            for(n = 0; n < pc; n++) {CellP[offset + n].Abar = *fp++;}
#endif
            break;

        case IO_EOSCOMP:
#if defined(EOS_TILLOTSON) || defined(EOS_ANEOS)
            for(n = 0; n < pc; n++) {CellP[offset + n].CompositionType = *ip_int++;}
#endif
            break;

        case IO_EOSPHASE:
            break;

        case IO_EOSYE:
#ifdef EOS_CARRIES_YE
            for(n = 0; n < pc; n++) {CellP[offset + n].Ye = *fp++;}
#endif
            break;

#ifdef NUCLEAR_NETWORK
        case IO_NUCLEAR_COMPOSITION:
            for(n = 0; n < pc; n++) {for(k = 0; k < NUM_NUCLEAR_SPECIES; k++) {P[offset + n].Metallicity[NUCLEAR_SPECIES_OFFSET_IN_METALLICITY + k] = *fp++;}}
            break;
#endif

        case IO_PARTVEL:
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) && ((HYDRO_FIX_MESH_MOTION==1)||(HYDRO_FIX_MESH_MOTION==2)||(HYDRO_FIX_MESH_MOTION==3))
            for(n = 0; n < pc; n++) {for(k = 0; k < 3; k++) {CellP[offset + n].ParticleVel[k] = *fp++;}}
#endif
            break;


        case IO_RADGAMMA:
#ifdef RADTRANSFER
            for(n = 0; n < pc; n++) {for(k = 0; k < N_RT_FREQ_BINS; k++) {CellP[offset + n].Rad_E_gamma[k] = *fp++;}}
#endif
            break;

        case IO_RAD_OPACITY:
#if defined(RADTRANSFER) && defined(OUTPUT_RT_RAD_OPACITY)
            for(n = 0; n < pc; n++) {for(k = 0; k < N_RT_FREQ_BINS; k++) {CellP[offset + n].Rad_Kappa[k] = *fp++;}}
#endif
            break;

        case IO_RAD_TEMP:
#if defined(RADTRANSFER) && defined(RT_INFRARED)
            for(n = 0; n < pc; n++) {CellP[offset + n].Radiation_Temperature = *fp++;}
#endif
            break;

        case IO_DUST_TEMP:
#if (defined(RADTRANSFER) && defined(RT_INFRARED)) || (defined(OUTPUT_DUST_TEMPERATURE) && (GALSF_FB_FIRE_STELLAREVOLUTION > 2))
            for(n = 0; n < pc; n++) {CellP[offset + n].Dust_Temperature = *fp++;}
#endif
            break;

        case IO_RAD_FLUX:
#if defined(RADTRANSFER) && defined(OUTPUT_RT_RAD_FLUX) && defined(RT_EVOLVE_FLUX)
            for(n = 0; n < pc; n++) {
                for(k=0;k<3;k++) {int kf; for(kf=0;kf<N_RT_FREQ_BINS;kf++) {CellP[offset + n].Rad_Flux_Pred[kf][k] = fp[N_RT_FREQ_BINS*k + kf];}} // will be corrected back into proper 'conserved variable' code units in rt_set_simple_inits subroutine later
                fp += 3*N_RT_FREQ_BINS;
            }
#endif
            break;
            
        case IO_EDDINGTON_TENSOR:
#if defined(RADTRANSFER) && defined(OUTPUT_EDDINGTON_TENSOR)
            for(n = 0; n < pc; n++) {
                for(k=0;k<6;k++) {int kf; for(kf=0;kf<N_RT_FREQ_BINS;kf++) {CellP[offset + n].ET[kf].data[k] = fp[N_RT_FREQ_BINS*k + kf];}}
                fp += 6*N_RT_FREQ_BINS;
            }
#endif
            break;

            
            
            /* adaptive softening parameters */
        case IO_AGS_HKERN:
#if defined(AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE)
            for(n = 0; n < pc; n++) {P[offset + n].AGS_KernelRadius = *fp++;}
#endif
            break;

        case IO_AGS_ZETA:
#if defined (AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE) && defined(AGS_OUTPUTZETA)
            for(n = 0; n < pc; n++) {P[offset + n].AGS_zeta = *fp++;}
#endif
            break;

        case IO_CHIMES_ABUNDANCES:
#if defined(CHIMES) && !defined(CHIMES_INITIALISE_IN_EQM)
            {
            long n_without_abundances = 0; /* a file without this block reads as zeros: those cells have no chemical state to start from */
            for (n = 0; n < pc; n++)
            {
    	        allocate_gas_abundances_memory(&(ChimesGasVars[offset + n]), &ChimesGlobalVars);
                double abundance_total = 0;
	            for (k = 0; k < ChimesGlobalVars.totalNumberOfSpecies; k++) {ChimesGasVars[offset + n].abundances[k] = (ChimesFloat) (*fp++); abundance_total += ChimesGasVars[offset + n].abundances[k];}
                if(!(abundance_total > 0)) {n_without_abundances++;}
            }
            if(n_without_abundances > 0)
            {
                printf("Task %d: %ld gas cells have no CHIMES abundances in the initial-conditions file (no ChimesAbundances block; with CHIMES_REDUCED_OUTPUT, "
                       "only every N_chimes_full_output_freq-th snapshot carries it). Supply them, or start from equilibrium with CHIMES_INITIALISE_IN_EQM.\n", ThisTask, n_without_abundances);
                endrun(1894);
            }
            }
#endif
            break;

        case IO_COSMICRAY_ENERGY:
#ifdef COSMIC_RAY_FLUID
#ifdef CRFLUID_ALT_SPECTRUM_SPECIALSNAPRESTART
            for(n = 0; n < pc; n++) {CellP[offset + n].CosmicRayEnergy[0] = *fp++;}
#else
            for(n = 0; n < pc; n++) {for(k=0; k<N_CR_PARTICLE_BINS; k++) {CellP[offset + n].CosmicRayEnergy[k] = *fp++;}}
#endif
#endif
            break;

        case IO_COSMICRAY_SLOPES:
#if defined(COSMIC_RAY_FLUID) && defined(CRFLUID_EVOLVE_SPECTRUM)
#if !defined(CRFLUID_ALT_SPECTRUM_SPECIALSNAPRESTART) /* normal behavior - read the same list in that we would use */
            for(n = 0; n < pc; n++) {for(k=0; k<N_CR_PARTICLE_BINS; k++) {CellP[offset + n].CosmicRay_Number_in_Bin[k] = *fp++;}} // NOTE this still contains the SLOPE information; in init.c we convert back to number, our evolved variable!
#endif
#endif
            break;

        case IO_COSMICRAY_ALFVEN:
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
            for(n = 0; n < pc; n++) {
                int k2; for(k=0;k<2;k++) {for(k2=0;k2<N_CR_PARTICLE_BINS;k2++) {
                        CellP[offset + n].CosmicRayAlfvenEnergy[k2][k] = fp[N_CR_PARTICLE_BINS*k + k2];}}
                fp += 2*N_CR_PARTICLE_BINS;
            }
#endif
            break;

        case IO_OSTAR:
#ifdef GALSF_SFR_IMF_SAMPLING
             for(n = 0; n < pc; n++) {P[offset + n].IMF_NumMassiveStars = *fp++;}
#endif
            break;

        case IO_DTOSTAR:
#ifdef GALSF_SFR_IMF_SAMPLING_DISTRIBUTE_SF
            for(n = 0; n < pc; n++) {P[offset + n].TimeDistribOfStarFormation = *fp++;}
#endif
            break;

        case IO_STAR_EFFECTIVE_SIZE:
#ifdef GALSF_MERGER_STARCLUSTER_PARTICLES
            for(n = 0; n < pc; n++) {P[offset + n].StarParticleEffectiveSize = *fp++;}
#endif
            break;

        case IO_UNSPMASS:
#if defined(SINK_WIND_SPAWN)
             for(n = 0; n < pc; n++) {P[offset + n].unspawned_wind_mass = *fp++;}
#endif
            break;

        case IO_UNSPJETMASS:
#if defined(SINK_WIND_SPAWN) && defined(SINGLE_STAR_FB_JETS)
             for(n = 0; n < pc; n++) {P[offset + n].unspawned_jet_mass = *fp++;}
#endif
            break; 
            
        case IO_TURB_DYNAMIC_COEFF:
#ifdef TURB_DIFF_DYNAMIC
            for (n = 0; n < pc; n++) {CellP[offset + n].TD_DynDiffCoeff = *fp++;}
#endif
            break;

        case IO_SINKRAD:
#ifdef SINK_GRAVCAPTURE_FIXEDSINKRADIUS
            for(n = 0; n < pc; n++) {P[offset + n].SinkRadius = *fp++;}
#endif
            break;

        case IO_SINK_FORM_MASS:
#ifdef SINK_PARTICLES
            for(n = 0; n < pc; n++) {P[offset + n].Sink_Formation_Mass = *fp++;}
#endif
            break;	    
            
        case IO_MOLECULARFRACTION:
#if defined(COOL_MOLECFRAC_NONEQM) & !defined(IO_MOLECFRAC_NOT_IN_ICFILE)
            for (n = 0; n < pc; n++) {CellP[offset + n].MolecularMassFraction_perNeutralH = *fp++;}
#endif
            break;

        case IO_NH:        /* neutral hydrogen fraction */
#if defined(RT_CHEM_PHOTOION)
            for(n = 0; n < pc; n++) {CellP[offset + n].HI = *fp++;}
#elif defined(COOLING) && !defined(CHIMES) && !(COOL_GRACKLE_CHEMISTRY > 0)
            /* the cooling solver saves this field, and io.cc writes it out for cooling runs with no
               photo-ionization chemistry, so restore it here rather than dropping it */
            for(n = 0; n < pc; n++) {CellP[offset + n].HI = *fp++;}
#endif
            break;
            
        case IO_HII:        /* ionized hydrogen abundance */
#if defined(RT_CHEM_PHOTOION)
            for(n = 0; n < pc; n++) {CellP[offset + n].HII = *fp++;}
#endif
            break;
            
        case IO_HeI:        /* neutral Helium */
#if defined(RT_CHEM_PHOTOION_HE)
            for(n = 0; n < pc; n++) {CellP[offset + n].HeI = *fp++;}
#endif
            break;
            
        case IO_HeII:        /* ionized Helium */
#if defined(RT_CHEM_PHOTOION_HE)
            for(n = 0; n < pc; n++) {CellP[offset + n].HeII = *fp++;}
#endif
            break;

        case IO_CBE_MOMENTS:   /* VlasovMoments reader — see comment below */
#ifdef CBE_INTEGRATOR_OWN_MESH
            /* CommBuffer holds the per-particle flat array of
             * NBASIS*NMOMENTS MyInputFloat values, stored basis-major:
             * index = NMOMENTS*basis + moment. Each per-basis row is
             * [m, p_x, p_y, p_z, T_xx, T_yy, T_zz, T_xy, T_xz, T_yz]
             * truncated to NMOMENTS = NUMDIMS+1 (no SECONDMOMENT) or
             * +NUMDIMS*(NUMDIMS+1)/2 (with SECONDMOMENT), plus NUMDIMS
             * heat-flux slots [Q_x, Q_y, Q_z] appended when CBE_INTEGRATOR_HEATFLUX.
             * A present-but-narrower VlasovMoments dataset (e.g. a pre-heat-flux
             * snapshot read by a HEATFLUX build) does not match the fixed NMOMENTS
             * width used below; the read zeroes CommBuffer and do_cbe_initialization()
             * then ABORTS loudly at its malformed-moments guard (sum_basis_m0==0)
             * rather than silently synthesizing -- restart across a width change
             * requires regenerating the IC at the new width. An ABSENT dataset is
             * different: the per-type loaded flag stays 0 and the cold default is
             * synthesized (q=0), as described below.
             *
             * RELATIVE-FRAME STORAGE CONVENTION (binding):
             *   basis_p_stored[α]  = m_α * (v_phys[α] − P.Vel)
             *   v_phys[α]          = basis_p_stored[α] / m_α + P.Vel
             *   Σ_α basis_p_stored = 0  (enforced by do_cbe_initialization
             *                            closure and the IC writer in
             *                            test/cbe_vlasov_common.py).
             * Per-basis stress slots (when SECONDMOMENT) are likewise stored
             * relative to P.Vel; the flux-frame helper performs the
             * relative→absolute boost when needed for the HLLC vacuum solve.
             *
             * For ranks/PartTypes whose /PartTypeX/VlasovMoments dataset
             * was absent in the HDF5 file, the upstream optional-block
             * path memset CommBuffer to zero (read_ic.cc around line
             * 1246), so this case will store zeros — that's harmless
             * because CBE_Moments_LoadedFromIC_PType[type] stays at 0
             * for those cases and do_cbe_initialization() will overwrite
             * the zeros with the cold-default synthesis. The per-type
             * flag (set up at the HDF5 H5Dread success point) is the
             * SSOT distinguishing "actually loaded" vs "absent → zeros". */
            for(n = 0; n < pc; n++) {
                for(k = 0; k < CBE_INTEGRATOR_NBASIS; k++) {
                    for(int kf = 0; kf < CBE_INTEGRATOR_NMOMENTS; kf++) {
                        P[offset + n].CBE_basis_moments[k][kf] = (MyFloat)(*fp++);
                    }
                }
            }
#endif
            break;

        case IO_CBE_GAS_MOMENTS:
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
            for(n = 0; n < pc; n++) {
                for(k = 0; k < CBE_INTEGRATOR_NBASIS; k++) {
                    for(int kf = 0; kf < CBE_INTEGRATOR_NMOMENTS; kf++) {
                        const double value = *fp++;
                        if(!isfinite(value) || (kf == 0 && value < 0)) {
                            printf("Task %d: invalid CBEMoments value for gas cell %ld, basis %ld, moment %d\n",
                                   ThisTask, (long)(offset+n), k, kf);
                            endrun(1893);
                        }
                        CellP[offset+n].CBE_basis_moments[k][kf] = value;
                    }
                }
            }
#endif
            break;

        case IO_CBE_RAD_MOMENTS:
#if defined(CBE_INTEGRATOR_RADIATION)
            for(n=0;n<pc;n++) {
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
                if(CBE_INTEGRATOR_RAD_DOES_TYPE(type)) {
                    for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(k=0;k<CBE_INTEGRATOR_NBASIS;k++) for(int km=0;km<9;km++) P[offset+n].CBE_Rad_moments[kf][k][km]=(MyFloat)(*fp++);
#ifdef RT_INFRARED
                    for(k=0;k<CBE_INTEGRATOR_NBASIS;k++) P[offset+n].CBE_Rad_IR_S[k]=(MyFloat)(*fp++);
#endif
                    for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(k=0;k<CBE_INTEGRATOR_NBASIS;k++) {
                        double row[9]; for(int km=0;km<9;km++) row[km]=P[offset+n].CBE_Rad_moments[kf][k][km]; cbe_rad_repair_row(row);
                        for(int km=0;km<9;km++) P[offset+n].CBE_Rad_moments[kf][k][km]=P[offset+n].CBE_Rad_moments_pred[kf][k][km]=row[km];
                    }
#ifdef RT_INFRARED
                    for(k=0;k<CBE_INTEGRATOR_NBASIS;k++) P[offset+n].CBE_Rad_IR_S_pred[k]=P[offset+n].CBE_Rad_IR_S[k];
#endif
                    continue;
                }
#endif
#if defined(CBE_INTEGRATOR_ON_GAS_MESH)
                for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(k=0;k<CBE_INTEGRATOR_NBASIS;k++) for(int km=0;km<9;km++) CellP[offset+n].CBE_Rad_moments[kf][k][km]=(MyFloat)(*fp++);
#ifdef RT_INFRARED
                for(k=0;k<CBE_INTEGRATOR_NBASIS;k++) CellP[offset+n].CBE_Rad_IR_S[k]=(MyFloat)(*fp++);
#endif
                for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(k=0;k<CBE_INTEGRATOR_NBASIS;k++) {
                    double row[9]; for(int km=0;km<9;km++) row[km]=CellP[offset+n].CBE_Rad_moments[kf][k][km]; cbe_rad_repair_row(row);
                    for(int km=0;km<9;km++) CellP[offset+n].CBE_Rad_moments[kf][k][km]=CellP[offset+n].CBE_Rad_moments_pred[kf][k][km]=row[km];
                }
#ifdef RT_INFRARED
                for(k=0;k<CBE_INTEGRATOR_NBASIS;k++) CellP[offset+n].CBE_Rad_IR_S_pred[k]=CellP[offset+n].CBE_Rad_IR_S[k];
#endif
                cbe_rad_publish_bridge(offset+n,P,CellP);
#endif
            }
#endif
            break;

        /* damage and porosity are integrated history, not diagnostics: they cannot be recomputed
         * from the other fields, so a snapshot restart has to read them back, and an HDF5 IC may set
         * them (init.cc initializes them on a fresh binary-IC start). A file written without these
         * datasets arrives as zeros; the distention floor in init.cc restores the material default. */
        case IO_DAMAGE_POROSITY_DAMAGE:
#ifdef EOS_DAMAGE_POROSITY
            for(n = 0; n < pc; n++) {CellP[offset + n].Damage = *fp++;}
#endif
            break;

        case IO_DAMAGE_POROSITY_DISTENTION:
#ifdef EOS_DAMAGE_POROSITY
            for(n = 0; n < pc; n++) {CellP[offset + n].Distention = *fp++;}
#endif
            break;

        case IO_DAMAGE_POROSITY_ACTVCRACKS:
#ifdef EOS_DAMAGE_POROSITY
            for(n = 0; n < pc; n++) {CellP[offset + n].ActiveCracks = *fp++;}
#endif
            break;

        case IO_DAMAGE_POROSITY_FLAWSPERMASS: /* fixed per element once set (its body's normalisation): read back, never recomputed; an absent dataset arrives as -1 = not set */
#if defined(EOS_DAMAGE_POROSITY) && ((EOS_DAMAGE_POROSITY) & 1)
            for(n = 0; n < pc; n++) {CellP[offset + n].TensileFlawsPerMass = *fp++;}
#endif
            break;

        case IO_EOS_STRESS_TENSOR: /* evolved deviatoric stress: element 3*k+kf is S[kf][k], the inverse of the snapshot writer */
#ifdef EOS_ELASTIC
            for(n = 0; n < pc; n++) {for(k = 0; k < 3; k++) {for(int kf = 0; kf < 3; kf++) {CellP[offset + n].Elastic_Stress_Tensor[kf][k] = *fp++;}}}
#endif
            break;

        case IO_EOS_RECENT_YIELD_MEMORY: /* evolved history of the same kind: the tensile correction depends on it */
#ifdef EOS_ELASTIC
            for(n = 0; n < pc; n++) {CellP[offset + n].RecentYieldMemory = *fp++;}
#endif
            break;

        case IO_EOS_STRENGTH_FRACTION: /* evolved history: the strength fraction the stored stress was last projected with (thermal softening) */
#ifdef EOS_ELASTIC_MELT
            for(n = 0; n < pc; n++) {CellP[offset + n].StrengthFraction = *fp++;}
#endif
            break;


        /* the other input fields (if present) are not needed to define the
             initial conditions of the code */

        case IO_COSMICRAY_KAPPA:
        case IO_AGS_RHO:
        case IO_AGS_QPT:
        case IO_AGS_PSI_RE:
        case IO_AGS_PSI_IM:
        case IO_EOSCS:
        case IO_SFR:
        case IO_POT:
        case IO_ACCEL:
        case IO_HYDROACCEL:
        case IO_DTENTR:
        case IO_RAD_ACCEL:
        case IO_CRATE:
        case IO_HRATE:
        case IO_NHRATE:
        case IO_HHRATE:
        case IO_MCRATE:
        case IO_PHRATE:
        case IO_DCRATE:
        case IO_TSTP:
        case IO_IMF:
        case IO_DIVB:
#ifdef GENERAL_RELATIVITY
        case IO_RHO0:
        case IO_METRIC:
#endif
        case IO_ABVC:
        case IO_COOLRATE:
        case IO_AMDC:
        case IO_PHI:
        case IO_GRADPHI:
        case IO_GRADRHO:
        case IO_GRADVEL:
        case IO_GRADMAG:
        case IO_TIDALTENSORPS:
        case IO_PRESSURE:
        case IO_HSMS:
        case IO_ACRB:
        case IO_VSTURB_DISS:
        case IO_VSTURB_DRIVE:
        case IO_TURB_DIFF_COEFF:
        case IO_DYNERROR:
        case IO_DYNERRORDEFAULT:
        case IO_VDIV:
        case IO_VORT:
        case IO_CHIMES_MU:
        case IO_CHIMES_REDUCED:
        case IO_CHIMES_NH:
        case IO_CHIMES_STAR_SIGMA:
        case IO_DENS_AROUND_STAR:
        case IO_DELAY_TIME_HII:
        case IO_CHIMES_FLUX_G0:
        case IO_CHIMES_FLUX_ION:
        case IO_MACHNUM:
        case IO_DUST_TO_GAS:
        case IO_AMBIPOLAR:
        case IO_OHMIC:
        case IO_HALL:
        case IO_SOFT:
        case IO_SHOCKMACHNUM:
        case IO_TREECOL_DUST_COLUMN:
            break;

        case IO_HERMITE_POS:
        case IO_HERMITE_VEL:
            /* Output only, and discarded if a file carries them. These are not stored state: they
               are the position and velocity the Hermite integrator predicts for the output time,
               derived from a particle's retained start-of-step state, and no field holds them. The
               state they are derived from is not written to a snapshot at all, so there is nothing
               here to restore and writing these back into Pos/Vel would replace the actual state
               with a prediction. Listed rather than left to fall through the switch, so the choice
               is visible; reading fresh initial conditions skips them earlier anyway, with every
               other block above IO_U. */
            break;

        case IO_LASTENTRY:
            /* Internal "can't happen": unknown iofield. Pure-local void function (no MPI),
             * and every rank unpacking a given block hits the identical iofield, so a soft
             * bad-stop here is collective-symmetric and drains at the read_ic turn poll. */
            endrun(220);
            break;
    }
}



/*! Participant-only bad-stop status reconcile for read_file(). Point-to-point over the
 *  participating ranks ONLY (readTask..lastTask, TAG_IC_STATUS) -- deliberately NOT an
 *  MPI_COMM_WORLD collective: read_file() is dispatched on a SUBSET of ranks per driver
 *  turn (peers outside the group sit at the post-turn read_ic poll), so a COMM_WORLD
 *  reduce here would deadlock. readTask gathers each participant's local status,
 *  OR-combines (first nonzero wins), and scatters the combined status back. Returns the
 *  combined status on every participant (0 == all clear). Lets a per-rank IC failure
 *  become an all-participant graceful return BEFORE any header-derived allocation/use. */
static int read_file_sync_status(int readTask, int lastTask, int local_status)
{
    if(lastTask <= readTask) {return local_status;}   /* single participant (per-rank own-file): no peers waiting */
    MPI_Status mpistat;
    int combined = local_status;
    if(ThisTask == readTask)
    {
        int task, peer_status;
        for(task = readTask + 1; task <= lastTask; task++)
        {
            MPI_Recv(&peer_status, 1, MPI_INT, task, TAG_IC_STATUS, MPI_COMM_WORLD, &mpistat);
            if(peer_status != 0 && combined == 0) {combined = peer_status;}
        }
        for(task = readTask + 1; task <= lastTask; task++) {MPI_Ssend(&combined, 1, MPI_INT, task, TAG_IC_STATUS, MPI_COMM_WORLD);}
    }
    else
    {
        MPI_Ssend(&local_status, 1, MPI_INT, readTask, TAG_IC_STATUS, MPI_COMM_WORLD);
        MPI_Recv(&combined, 1, MPI_INT, readTask, TAG_IC_STATUS, MPI_COMM_WORLD, &mpistat);
    }
    return combined;
}


/*! This function reads a snapshot file and distributes the data it contains
 *  to tasks 'readTask' to 'lastTask'. An HDF5 file shared by several tasks is read by all of them at
 *  once: 'readTask' reads the header and passes it on, then each task opens the file read-only and reads
 *  its own slice of every dataset, in the same chunks the distributing loop would have sent it, so the
 *  result is the same (if any of them cannot open the file, 'readTask' sends every task its share instead);
 *  the other formats are read by 'readTask' and sent out. Returns 0 on success, or a nonzero IC-error
 *  code on failure (a soft bad-stop is also requested; the caller's per-turn poll
 *  drains it to a clean finalize -- no MPI_Abort, the node releases).
 */
int read_file(char *fname, int readTask, int lastTask)
{
    int read_status = 0;   /* soft bad-stop accumulator; reconciled among participants below */
    int parallel_ic = (All.ICFormat == 3) && (lastTask > readTask);   /* every task reads its own slice (see above); cleared below for a file some task cannot open */
    size_t blockmaxlen;
    long long i, n_in_file, n_for_this_task, ntask, pc, offset = 0, task, nall, nread, nstart, npart;
    int blksize1, blksize2, type, bnr, bytes_per_blockelement, nextblock, typelist[6], id_bytes_in_file = sizeof(MyIDType);
    MPI_Status status;
    FILE *fd = 0;
    char label[4], buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];
    enum iofields blocknr;


    int rank;
    long long pcsum;   /* offset of this slice in the file's dataset: spans every earlier rank's share, so 64-bit */
    hid_t hdf5_file = 0, hdf5_grp[6], hdf5_dataspace_in_file;
    hid_t hdf5_datatype = 0, hdf5_dataspace_in_memory, hdf5_dataset;
    hsize_t dims[2], count[2], start[2];

    
#define SKIP  {my_fread(&blksize1,sizeof(int),1,fd);}
#define SKIP2  {my_fread(&blksize2,sizeof(int),1,fd);}

    if(ThisTask == readTask)
    {
        if(All.ICFormat == 1 || All.ICFormat == 2)
        {
            if(!(fd = fopen(fname, "r")))
            {
                printf("can't open file `%s' for reading initial conditions.\n", fname);
                read_status = 123;   /* soft: cannot open IC file (common user error). Reconciled at Checkpoint A. */
            }

            if(fd)   /* only touch the file if it opened -- a NULL-fd my_fread would segfault before the reconcile */
            {
                if(All.ICFormat == 2)
                {
                    SKIP;
                    my_fread(&label, sizeof(char), 4, fd);
                    my_fread(&nextblock, sizeof(int), 1, fd);
                    printf("Reading header => '%c%c%c%c' (%d byte)\n", label[0], label[1], label[2], label[3], nextblock);
                    SKIP2;
                }

                SKIP;
                my_fread(&header, sizeof(header), 1, fd);
                SKIP2;
                npart_in_file_from_binary_header();

                if(blksize1 != 256 || blksize2 != 256)
                {
                    printf("incorrect header format\n");
                    fflush(stdout);
                    read_status = 890;   /* soft: bad IC header format. Reconciled at Checkpoint A. */
                    /* Probable error is wrong size of fill[] in header file. Needs to be 256 bytes in total. */
                }
            }
        }



        if(All.ICFormat == 3)
        {
            /* the reading task holds the file for the whole read: if it cannot open the file, its header or a particle
               group, every participant stops together at Checkpoint A (the header it sends on is then never used) */
            int hdr_rc = read_header_attributes_in_hdf5(fname, 1);
            if(hdr_rc == 3)
            {
                read_status = 125; /* unit-mismatch message already printed by read_header_attributes_in_hdf5 */
            }
            else if(hdr_rc)
            {
                printf("can't open file `%s' or its Header group for reading initial conditions.\n", fname); fflush(stdout);
                read_status = 123;
            }
            else
            {
                int n_groups_open = 0;
                hdf5_file = H5Fopen(fname, H5F_ACC_RDONLY, H5P_DEFAULT);
                if(hdf5_file < 0) {printf("can't open file `%s' for reading initial conditions.\n", fname); fflush(stdout); read_status = 123;}
                for(type = 0; type < 6 && read_status == 0; type++)
                {
                    if(npart_in_file[type] > 0)
                    {
                        snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "/PartType%d", type);
                        hdf5_grp[type] = H5Gopen(hdf5_file, buf);
                        if(hdf5_grp[type] < 0) {printf("no group %s in `%s'.\n", buf, fname); fflush(stdout); read_status = 124;}
                        else {n_groups_open = type + 1;}
                    }
                }
                if(read_status && hdf5_file >= 0)
                {
                    for(type = 0; type < n_groups_open; type++) {if(npart_in_file[type] > 0) {H5Gclose(hdf5_grp[type]);}}
                    H5Fclose(hdf5_file);
                }
            }
        }

        
        for(task = readTask + 1; task <= lastTask; task++)
        {
            MPI_Ssend(&header, sizeof(header), MPI_BYTE, task, TAG_HEADER, MPI_COMM_WORLD);
            MPI_Ssend(npart_in_file, 6, MPI_LONG_LONG, task, TAG_HEADER, MPI_COMM_WORLD);
        }

    }
    else
    {
        MPI_Recv(&header, sizeof(header), MPI_BYTE, readTask, TAG_HEADER, MPI_COMM_WORLD, &status);
        MPI_Recv(npart_in_file, 6, MPI_LONG_LONG, readTask, TAG_HEADER, MPI_COMM_WORLD, &status);
    }

    /* CHECKPOINT A: reconcile header open/parse status among the participants BEFORE any
     * header-derived logic (precision check, TotNumPart, allocate_memory, CommBuffer). The
     * readTask may have failed fopen/format and already Ssent a junk header to its peers; all
     * participants must bail together here, before touching that junk. (readTask..lastTask
     * P2P only -- not a COMM_WORLD collective.) The per-turn read_ic poll then finalizes. */
    read_status = read_file_sync_status(readTask, lastTask, read_status);
    if(read_status) {endrun(read_status); return read_status;}

    /* unformatted-binary formats only -- see the matching note in read_ic(): HDF5 datasets carry
     * their own dtype and are read at the file's precision, so the header flag does not gate them */
    if(All.ICFormat != 3)
    {
#ifdef INPUT_IN_DOUBLEPRECISION
        if(header.flag_doubleprecision == 0)
        {
            if(ThisTask == 0) {printf("\nProblem: Code compiled with INPUT_IN_DOUBLEPRECISION, but input files are in single precision!\n"); fflush(stdout);}
            /* Symmetric across all participants (identical header + compile flag) -- soft bad-stop + return together. */
            endrun(11); return 11;
        }
#else
        if(header.flag_doubleprecision)
        {
            if(ThisTask == 0) {printf("\nProblem: Code not compiled with INPUT_IN_DOUBLEPRECISION, but input files are in double precision!\n"); fflush(stdout);}
            /* Symmetric across all participants (identical header + compile flag) -- soft bad-stop + return together. */
            endrun(10); return 10;
        }
#endif
    }
    /* Precision mismatch (above) is collective-symmetric: every participant sees the same
     * header.flag_doubleprecision and the same compile flag, so all return together -- no
     * peer is stranded, and the per-turn read_ic poll finalizes cleanly (no MPI_Abort). */

    /* NOTE: the global-count compute + MaxPart + allocate_memory() + CommBuffer + cosmo-factor
     * setup that used to live here (gated on `All.TotNumPart==0`, i.e. the first read_file call)
     * has been MOVED to the ALL-RANK setup phase in read_ic() right after find_files(), so the
     * particle storage is preflighted+allocated collectively (graceful OOM) and allocate_memory()
     * is never subset/turn-called from the IC path. By the time read_file() runs, All.TotNumPart
     * is already set and P/CellP/CommBuffer are already allocated; read_file() only reads data. */

    if(parallel_ic)
    {
        /* A task other than the reader that cannot open the file (or its groups) does not stop the run: the reader has
           the file open, so for this file the whole group falls back to the reader sending every task its share. */
        int open_failed = 0;
        if(ThisTask != readTask)
        {
            int n_groups_open = 0;
            hdf5_file = H5Fopen(fname, H5F_ACC_RDONLY, H5P_DEFAULT);
            if(hdf5_file < 0) {printf("task %d: can't open file `%s' for reading initial conditions.\n", ThisTask, fname); fflush(stdout); open_failed = 1;}
            for(type = 0; type < 6 && !open_failed; type++)
            {
                if(npart_in_file[type] > 0)
                {
                    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "/PartType%d", type);
                    hdf5_grp[type] = H5Gopen(hdf5_file, buf);
                    if(hdf5_grp[type] < 0) {printf("task %d: no group %s in `%s'.\n", ThisTask, buf, fname); fflush(stdout); open_failed = 1;}
                    else {n_groups_open = type + 1;}
                }
            }
            if(open_failed && hdf5_file >= 0)
            {
                for(type = 0; type < n_groups_open; type++) {if(npart_in_file[type] > 0) {H5Gclose(hdf5_grp[type]);}}
                H5Fclose(hdf5_file);
            }
        }
        if(read_file_sync_status(readTask, lastTask, open_failed))
        {
            if(ThisTask == readTask) {printf("IC file `%s': at least one of tasks %d-%d could not open it; task %d reads it and sends each task its share instead.\n", fname, readTask + 1, lastTask, readTask); fflush(stdout);}
            if(ThisTask != readTask && !open_failed)
            {
                for(type = 5; type >= 0; type--) {if(npart_in_file[type] > 0) {H5Gclose(hdf5_grp[type]);}}
                H5Fclose(hdf5_file);
            }
            parallel_ic = 0;
        }
    }

    if(ThisTask == readTask)
    {
        for(i = 0, n_in_file = 0; i < 6; i++) {n_in_file += npart_in_file[i];}

        long long type_total[6];
        for(i = 0; i < 6; i++) {type_total[i] = (long long) header.npartTotal[i] + (((long long) header.npartTotalHighWord[i]) << 32);}
        printf("\nReading file `%s' on task=%d (contains %lld particles.)\n"
               " ..distributing this file to tasks %d-%d\n"
               "Type 0 (gas):   %12lld  (tot=%15lld) masstab=%g\n"
               "Type 1 (halo):  %12lld  (tot=%15lld) masstab=%g\n"
               "Type 2 (alt):   %12lld  (tot=%15lld) masstab=%g\n"
               "Type 3 (pic):   %12lld  (tot=%15lld) masstab=%g\n"
               "Type 4 (stars): %12lld  (tot=%15lld) masstab=%g\n"
               "Type 5 (sink):  %12lld  (tot=%15lld) masstab=%g\n\n", fname, ThisTask, n_in_file, readTask, lastTask,
               npart_in_file[0], type_total[0], All.MassTable[0], npart_in_file[1], type_total[1], All.MassTable[1],
               npart_in_file[2], type_total[2], All.MassTable[2], npart_in_file[3], type_total[3], All.MassTable[3],
               npart_in_file[4], type_total[4], All.MassTable[4], npart_in_file[5], type_total[5], All.MassTable[5]);
        fflush(stdout);
    }


    ntask = lastTask - readTask + 1;


    /* to collect the gas particles all at the beginning (in case several
     snapshot files are read on the current CPU) we move the collisionless
     particles such that a gap of the right size is created */

    for(type = 0, nall = 0; type < 6; type++)
    {
        n_in_file = npart_in_file[type];
        n_for_this_task = n_in_file / ntask;
        if((ThisTask - readTask) < (n_in_file % ntask)) {n_for_this_task++;}


        if(type == 0)
        {
            if(N_gas + n_for_this_task > All.MaxPartGas)
            {
                printf("Not enough space on task=%d for gas/fluid cells (space for %d, need at least %lld)\n", ThisTask, All.MaxPartGas, N_gas + n_for_this_task);
                fflush(stdout);
                read_status = 172;   /* soft: insufficient gas space (low PartAllocFactor). Reconciled at Checkpoint B before memmove. */
            }
        }

        nall += n_for_this_task;
    }

    if(NumPart + nall > All.MaxPart)
    {
        printf("Not enough space on task=%d (space for %d, need at least %lld)\n", ThisTask, All.MaxPart, NumPart + nall);
        fflush(stdout);
        read_status = 173;   /* soft: insufficient particle space (low PartAllocFactor). Reconciled at Checkpoint B before memmove. */
    }

    /* CHECKPOINT B: reconcile capacity/CommBuffer/space status among participants BEFORE the
     * memmove and the per-block P2P loop. A returning rank with bad `nall` must not memmove
     * (would corrupt P[]); and a rank that bailed must not be left out of the block-loop
     * Ssend/Recv. (readTask..lastTask P2P only -- not a COMM_WORLD collective.) */
    read_status = read_file_sync_status(readTask, lastTask, read_status);
    if(read_status) {endrun(read_status); return read_status;}

    memmove(&P[N_gas + nall], &P[N_gas], (NumPart - N_gas) * sizeof(struct particle_data));
#ifdef GALSF_RESOLVEDISM_RECORDS
    for(int i_s = N_gas; i_s < N_gas + nall; i_s++) {P[i_s].StarIdx = 0;} /* the opened slots still hold the moved particles' bytes: a later file must not reach their records */
#endif
    nstart = N_gas;


    for(bnr = 0; bnr < 1000; bnr++)
    {
        blocknr = (enum iofields) bnr;
        if(blocknr == IO_LASTENTRY) {break;}
        if(RestartFlag == 5 && blocknr > IO_MASS) {continue;}	/* if we only do power spectra, we don't need to read other blocks beyond the mass */

        if(blockpresent(blocknr))
        {
                /* blocks only for restartflag == 0 */
                if(RestartFlag == 0 && blocknr > IO_U
                   && blocknr != IO_BFLD
#ifdef METALS
                   && !(blocknr == IO_Z && All.ICFormat == 3) /* optional in HDF5 ICs: kept only if it holds exactly this build's species */
#endif
#ifdef INPUT_READ_KERNELRADIUS
                   && blocknr != IO_KERNELRADIUS
#endif
#ifdef INPUT_READ_EOSTEMP
                   && blocknr != IO_EOSTEMP
#endif
#ifdef EOS_CARRIES_ABAR
                   && blocknr != IO_EOSABAR
#endif
#ifdef EOS_CARRIES_YE
                   && blocknr != IO_EOSYE
#endif
#ifdef NUCLEAR_NETWORK
                   && blocknr != IO_NUCLEAR_COMPOSITION
                   && blocknr != IO_Z /* need to read Metallicity for nuclear species stored within it */
#endif
#if (defined(EOS_TILLOTSON) || defined(EOS_ANEOS)) && !defined(IO_COMPOSITIONTYPE_NOT_IN_ICFILE)
                   && blocknr != IO_EOSCOMP
#endif
#ifdef EOS_ELASTIC
                   && blocknr != IO_EOS_STRESS_TENSOR && blocknr != IO_EOS_RECENT_YIELD_MEMORY
#endif
#ifdef EOS_ELASTIC_MELT
                   && blocknr != IO_EOS_STRENGTH_FRACTION
#endif
#ifdef EOS_DAMAGE_POROSITY
                   && blocknr != IO_DAMAGE_POROSITY_DAMAGE && blocknr != IO_DAMAGE_POROSITY_DISTENTION && blocknr != IO_DAMAGE_POROSITY_ACTVCRACKS
#if ((EOS_DAMAGE_POROSITY) & 1)
                   && blocknr != IO_DAMAGE_POROSITY_FLAWSPERMASS
#endif
#endif
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) && ((HYDRO_FIX_MESH_MOTION==1)||(HYDRO_FIX_MESH_MOTION==2)||(HYDRO_FIX_MESH_MOTION==3))
                   && blocknr != IO_PARTVEL
#endif
#if defined(SINK_GRAVCAPTURE_FIXEDSINKRADIUS) && defined(INPUT_READ_SINKPROPS)
                   && blocknr != IO_SINKRAD
#endif
#if defined(SINK_PARTICLES) && defined(INPUT_READ_SINKPROPS)
                   && blocknr != IO_SINK_FORM_MASS
#endif		   
#if defined(CHIMES) && !defined(CHIMES_INITIALISE_IN_EQM)
                   && blocknr != IO_CHIMES_ABUNDANCES
#endif
#ifdef PIC_MHD
                   && blocknr != IO_GRAINTYPE
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
                   && blocknr != IO_GRAINSIZE
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(GRAIN_EVOLUTION)
                   && blocknr != IO_GRAIN_COMPOSITION
#endif
#ifdef HYDRO_MULTIFLUID
                   && blocknr != IO_FLUIDTYPE
#endif
#ifdef CBE_INTEGRATOR_OWN_MESH
                   /* Allow VlasovMoments through during
                    * RestartFlag==0 so the loaded values reach
                    * do_cbe_initialization. Without this, blockpresent()
                    * returns 1 but the dataset is silently skipped, and
                    * cold-default synthesis quietly overwrites the IC
                    * (CBE_Moments_LoadedFromIC_PType stays 0). */
                   && blocknr != IO_CBE_MOMENTS
#endif
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
                   && blocknr != IO_CBE_GAS_MOMENTS
#endif
#if defined(CBE_INTEGRATOR_RADIATION)
                   && blocknr != IO_CBE_RAD_MOMENTS
#endif
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION) && defined(INPUT_READ_SINKPROPS)
                   && blocknr != IO_R_PROTOSTAR
                   && blocknr != IO_MASS_D_PROTOSTAR
                   && blocknr != IO_ZAMS_MASS
                   && blocknr != IO_STAGE_PROTOSTAR
                   && blocknr != IO_AGE_PROTOSTAR
                   && blocknr != IO_LUM_SINGLESTAR
#endif
#if (defined(SINGLE_STAR_SINK_DYNAMICS) || defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)) && defined(INPUT_READ_SINKPROPS)
                   /* the formation time is not only a protostellar-evolution property: eligible_for_hermite()'s
                      settling window keys on it, so a pure-gravity sink build must be able to read a mature
                      age from the IC too. Same gate init.cc uses to keep the read value for type 5. An
                      absent dataset zero-fills (= formed at t=0). */
                   && blocknr != IO_AGE
#endif
#ifdef INPUT_READ_STELLA_STARS
                   && blocknr != IO_SINGLE_STAR_DRAWN_MASS && blocknr != IO_SINGLE_STAR_BIRTH_Z /* initial conditions may carry single stars */
#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
                   && blocknr != IO_SINGLE_STAR_BIRTH_DENSITY
#ifdef GALSF_FB_MECHANICAL
                   && blocknr != IO_SINGLE_STAR_EVENT_BITS
#ifdef GALSF_RESOLVEDISM_WINDS
                   && blocknr != IO_SINGLE_STAR_LAST_WIND_LOG_AGE && blocknr != IO_SINGLE_STAR_BIRTH_MASS
#endif
#endif
#endif
                   && blocknr != IO_AGE /* their formation times: init.cc keeps them for the stars with a record */
#endif
                   )
                                continue;	/* ignore all other blocks in initial conditions */


            if(blocknr == IO_SPAWNED_EJECTA_ORIGIN && All.ICFormat != 3) {continue;}
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
            if(blocknr == IO_PHOTOIONIZED) {continue;} /* output only: the first solve marks the cells */
#endif
#ifdef GALSF_RESOLVEDISM
            if(All.ICFormat != 3 && (blocknr == IO_SINGLE_STAR_DRAWN_MASS || blocknr == IO_SINGLE_STAR_BIRTH_Z
#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
               || blocknr == IO_SINGLE_STAR_BIRTH_DENSITY
#ifdef GALSF_FB_MECHANICAL
               || blocknr == IO_SINGLE_STAR_EVENT_BITS
#ifdef GALSF_RESOLVEDISM_WINDS
               || blocknr == IO_SINGLE_STAR_LAST_WIND_LOG_AGE || blocknr == IO_SINGLE_STAR_BIRTH_MASS
#endif
#endif
#endif
               )) {continue;}
#endif
            if(RestartFlag == 0 && !KEEP_CHILD_IDS_FROM_FILE && (blocknr == IO_GENERATION_ID || blocknr == IO_CHILD_ID)) {continue;}
#if defined(NO_CHILD_IDS_IN_ICS) || defined(ASSIGN_NEW_IDS)
            if(blocknr == IO_GENERATION_ID || blocknr == IO_CHILD_ID) {continue;}
#endif
            if((RestartFlag == 0) && (All.InitGasTemp > 0) && (blocknr == IO_U)) {continue;}


#ifdef MHD_B_SET_IN_PARAMS
            if(RestartFlag == 0 && blocknr == IO_BFLD) {continue;}
#endif

#ifdef SUBFIND
            if(RestartFlag == 2 && blocknr == IO_HSMS) {continue;}
#endif

#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
#ifndef AGS_OUTPUTZETA
            if(blocknr == IO_AGS_ZETA) {continue;}
#endif
#endif
            
#ifdef EOS_ELASTIC
            if((blocknr == IO_EOS_STRESS_TENSOR || blocknr == IO_EOS_RECENT_YIELD_MEMORY || blocknr == IO_EOS_STRENGTH_FRACTION) && RestartFlag == 0 && All.ICFormat != 3) {continue;} /* a fresh binary IC need not carry it (stress then starts from zero); snapshots of every format do */
#endif
#ifdef EOS_DAMAGE_POROSITY
            if((blocknr == IO_DAMAGE_POROSITY_DAMAGE || blocknr == IO_DAMAGE_POROSITY_DISTENTION || blocknr == IO_DAMAGE_POROSITY_ACTVCRACKS || blocknr == IO_DAMAGE_POROSITY_FLAWSPERMASS) && RestartFlag == 0 && All.ICFormat != 3) {continue;} /* likewise: an HDF5 IC may set them (e.g. a porous body), a fresh binary IC does not carry them */
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
            if(blocknr == IO_NONIDEAL_FLUX && All.ICFormat != 3) {continue;} /* HDF5 only: legacy binary formats never carry it (it starts from zero) */
#endif
#ifdef CRFLUID_ALT_SPECTRUM_SPECIALSNAPRESTART
            if(RestartFlag == 2 && blocknr == IO_COSMICRAY_SLOPES) {continue;}
#if (CRFLUID_ALT_SPECTRUM_SPECIALSNAPRESTART==2)
            if(RestartFlag == 2 && blocknr == IO_COSMICRAY_ENERGY) {continue;}
#endif
#endif

#if !defined(RADTRANSFER)
            if(RestartFlag == 2 && blocknr == IO_RADGAMMA) {continue;}
#endif
#if !(defined(OUTPUT_RT_RAD_OPACITY) && defined(RADTRANSFER))
            if(RestartFlag == 2 && blocknr == IO_RAD_OPACITY) {continue;}
#endif
#if !(defined(RT_INFRARED) && defined(RADTRANSFER))
            if(RestartFlag == 2 && blocknr == IO_RAD_TEMP) {continue;}
#endif
#if !(defined(RT_INFRARED) && defined(RADTRANSFER))
            if(RestartFlag == 2 && blocknr == IO_DUST_TEMP) {continue;}
#endif
#if !(defined(OUTPUT_RT_RAD_FLUX) && defined(RT_EVOLVE_FLUX) && defined(RADTRANSFER))
            if(RestartFlag == 2 && blocknr == IO_RAD_FLUX) {continue;}
#endif
#if !(defined(OUTPUT_EDDINGTON_TENSOR) && defined(RADTRANSFER))
            if(RestartFlag == 2 && blocknr == IO_EDDINGTON_TENSOR) {continue;}
#endif

#if defined(SINGLE_STAR_AND_SSP_HYBRID_MODEL) && defined(SINGLE_STAR_RESTART_FROM_FIRESIM)
            if(RestartFlag == 2 && blocknr == IO_RADGAMMA) {continue;}
            if(RestartFlag == 2 && blocknr == IO_RAD_OPACITY) {continue;}
            if(RestartFlag == 2 && blocknr == IO_RAD_TEMP) {continue;}
            if(RestartFlag == 2 && blocknr == IO_DUST_TEMP) {continue;}
            if(RestartFlag == 2 && blocknr == IO_RAD_FLUX) {continue;}
            if(RestartFlag == 2 && blocknr == IO_EDDINGTON_TENSOR) {continue;}
            if(RestartFlag == 2 && blocknr == IO_OSTAR) {continue;}
            if(RestartFlag == 2 && blocknr == IO_DTOSTAR) {continue;}
            if(RestartFlag == 2 && blocknr == IO_HII) {continue;}
            if(RestartFlag == 2 && blocknr == IO_HeI) {continue;}
            if(RestartFlag == 2 && blocknr == IO_HeII) {continue;}
#endif

#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
            if(RestartFlag == 2 && All.ICFormat != 1 && blocknr == IO_TREECOL_DUST_COLUMN) {continue;} /* Format 1 must consume the record; the first gravity walk recomputes it */
#endif

#if defined(IO_MOLECFRAC_NOT_IN_ICFILE)
            if(RestartFlag == 2 && blocknr == IO_MOLECULARFRACTION) {continue;}
#endif

#if defined(IO_DUST_NOT_IN_ICFILE)
#if defined(GALSF_ISMDUSTCHEM_MODEL)
            if(RestartFlag == 2 && blocknr == IO_DUST_TO_GAS) {continue;}
            if(RestartFlag == 2 && blocknr == IO_DUSTCHEMZMET) {continue;}
            if(RestartFlag == 2 && blocknr == IO_DUSTCHEMSPECIESMET) {continue;}
            if(RestartFlag == 2 && blocknr == IO_ISMDUSTCHEMMOL) {continue;}
            if(RestartFlag == 2 && blocknr == IO_DCRATE) {continue;}
#if defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
            if(RestartFlag == 2 && blocknr == IO_MACHNUM) {continue;}
            if(RestartFlag == 2 && blocknr == IO_DUSTCHEMGRAINBINNUMBERS) {continue;}
            if(RestartFlag == 2 && blocknr == IO_DUSTCHEMGRAINBINMASS) {continue;}
#endif
#endif
#endif
            
            if(blocknr == IO_HSMS) {continue;}

#ifdef TURB_DIFF_DYNAMIC
            if(RestartFlag == 0 && blocknr == IO_TURB_DYNAMIC_COEFF) {continue;}
#endif

            if(ThisTask == readTask)
            {
                get_dataset_name(blocknr, buf);
                printf("reading block %d (%s)...\n", bnr, buf);
            }
            int printed_legacy_alias = 0;   /* limit the legacy-name notice below to one line per block */
            int printed_missing_stress = 0; /* and the missing-stress warning */
            int printed_missing_cbe_gas = 0;

            bytes_per_blockelement = get_bytes_per_blockelement(blocknr, 1);
            id_bytes_in_file = sizeof(MyIDType); /* binary IDs may be narrower than MyIDType: set from the record length below */
#if (CRFLUID_ALT_SPECTRUM_SPECIALSNAPRESTART==1)
            if(RestartFlag == 2 && blocknr == IO_COSMICRAY_ENERGY) {bytes_per_blockelement = (1) * get_input_float_bytes(blocknr);}
#endif
#ifdef METALS /* some trickery here to enable snapshot-restarts from runs with different numbers of metal species */
            if(blocknr==IO_Z && RestartFlag==2 && All.ICFormat==3 && header.flag_metals<NUM_METAL_SPECIES && header.flag_metals>0) {bytes_per_blockelement = (header.flag_metals) * get_input_float_bytes(blocknr);}
#endif
            blockmaxlen = (size_t) (comm_chunk_bytes() / bytes_per_blockelement);
            npart = get_particles_in_block(blocknr, &typelist[0], npart_in_file);

            if(npart > 0)
            {
                    if(ThisTask == readTask)
                    {
                        if(All.ICFormat == 2)
                        {
                            get_Tab_IO_Label(blocknr, label);
                            int fb_status = find_block(label, fd);   /* 0 ok; nonzero = bad format / block absent */
                            /* soft: keep the block loop running (readTask keeps Ssending stale/junk, peers keep
                             * Recv-ing) so no peer is stranded; drains at the per-turn read_ic poll. */
                            if(fb_status) {if(read_status == 0) {endrun(fb_status);} read_status = fb_status;}
                        }

                        /* read_status != 0 here means find_block failed -> fd is at EOF / a bad
                         * position; do NOT touch the stream (the SKIP/my_fread below would hit the
                         * my_fread EOF hold). The block's data is zeroed instead (do-while below). */
                        if((All.ICFormat == 1 || All.ICFormat == 2) && read_status == 0) {
                            SKIP;
                            if (blksize1 == 0) { /* workaround for MUSIC ICs */
                              SKIP2;
                              SKIP;
                            }
                            /* binary IDs are 32-bit (legacy GADGET-2) or 64-bit (MUSIC, our own binary snapshots): the record length
                             * says which (the markers are 4-byte, so compared mod 2^32) */
                            if(blocknr == IO_ID || blocknr == IO_CHILD_ID || blocknr == IO_GENERATION_ID)
                            {
                                if((unsigned int) blksize1 == (unsigned int) (npart * sizeof(unsigned int))) {id_bytes_in_file = sizeof(unsigned int);}
                                else if((unsigned int) blksize1 != (unsigned int) (npart * sizeof(MyIDType)))
                                {
                                    printf("ID block %d: record length %u bytes fits neither 32- nor 64-bit IDs for %lld particles\n", bnr, (unsigned int) blksize1, npart);
                                    fflush(stdout);
                                    if(read_status == 0) {endrun(1890);}
                                    read_status = 1890;
                                }
                            }
                        }
                    }

                for(type = 0, offset = 0, nread = 0; type < 6; type++)
                {
                    n_in_file = npart_in_file[type];

                    pcsum = 0;

                    if(typelist[type] == 0)
                    {
                        n_for_this_task = n_in_file / ntask;
                        if((ThisTask - readTask) < (n_in_file % ntask)) {n_for_this_task++;}

                        offset += n_for_this_task;
                    }
                    else
                    {
                        for(task = readTask; task <= lastTask; task++)
                        {
                            n_for_this_task = n_in_file / ntask;
                            if((task - readTask) < (n_in_file % ntask)) {n_for_this_task++;}
                            if(parallel_ic && task != ThisTask) {pcsum += n_for_this_task; continue;}   /* another task's slice */

                            if(task == ThisTask)
                                if(NumPart + n_for_this_task > All.MaxPart)
                                {
                                    printf("too many particles. %d %lld %d\n", NumPart, n_for_this_task, All.MaxPart);
                                    /* soft: per-rank overflow mid-distribution. Keep the Ssend/Recv loop running (so no
                                     * peer is stranded); the out-of-bounds empty_read_buffer write below is skipped while
                                     * read_status is set. Drains at the per-turn read_ic poll. */
                                    if(read_status == 0) {endrun(1313);}
                                    read_status = 1313;
                                }


                            do
                            {
                                pc = n_for_this_task;
                                if(pc > (int)blockmaxlen) {pc = blockmaxlen;}

                                if(ThisTask == readTask || parallel_ic)
                                {
                                    if(All.ICFormat == 1 || All.ICFormat == 2)
                                    {
                                        if(read_status == 0)
                                        {
                                            int narrow_ids = (id_bytes_in_file < (int) sizeof(MyIDType));
                                            my_fread(CommBuffer, narrow_ids ? id_bytes_in_file : bytes_per_blockelement, pc, fd);
                                            /* widen to MyIDType in place, last first so no unread ID is overwritten; memcpy because the two views alias */
                                            if(narrow_ids) {for(long long k = pc - 1; k >= 0; k--) {unsigned int id32; memcpy(&id32, (char *) CommBuffer + k * sizeof(unsigned int), sizeof(id32)); ((MyIDType *) CommBuffer)[k] = id32;}}
                                            nread += pc;
                                        }
                                        else
                                        {
                                            /* stream position invalid (find_block/earlier read failed): do NOT touch fd
                                             * (would hit the my_fread EOF hold). Zero the buffer; the Ssend below still
                                             * delivers defined data so no peer is stranded. Drains at the per-turn poll. */
                                            memset(CommBuffer, 0, bytes_per_blockelement * pc);
                                        }
                                    }


                                    if(All.ICFormat == 3 && pc > 0)
                                    {
                                        get_dataset_name(blocknr, buf);
                                        /* suppress HDF5 error messages for optional datasets that may not exist in the file */
                                        H5E_auto_t old_func; void *old_client_data;
                                        H5Eget_auto(&old_func, &old_client_data);
                                        H5Eset_auto(NULL, NULL);
                                        hdf5_dataset = H5Dopen(hdf5_grp[type], buf);
                                        if(hdf5_dataset < 0)
                                        {
                                            /* modern dataset name absent: retry with the legacy pre-rename name
                                             * (backward-compat for older HDF5 snapshots; see get_dataset_name_legacy_alias) */
                                            char altbuf[DEFAULT_PATH_BUFFERSIZE_TOUSE]; get_dataset_name_legacy_alias(blocknr, altbuf);
                                            if(altbuf[0] != '\0')
                                            {
                                                hdf5_dataset = H5Dopen(hdf5_grp[type], altbuf);
                                                if(hdf5_dataset >= 0 && ThisTask == readTask && !printed_legacy_alias) {printf("   (block %d: '%s' absent, reading legacy-named '%s')\n", bnr, buf, altbuf); printed_legacy_alias = 1;}
                                            }
                                        }
                                        H5Eset_auto(old_func, old_client_data);
#ifdef METALS
                                        if(hdf5_dataset >= 0 && blocknr == IO_Z && RestartFlag == 0) /* the species list depends on the build: keep the ICs' metallicity only if it has exactly this build's columns */
                                        {
                                            hid_t filespace = H5Dget_space(hdf5_dataset); int ndims = H5Sget_simple_extent_ndims(filespace); hsize_t filedims[2] = {0, 1};
                                            if(ndims == 1 || ndims == 2) {H5Sget_simple_extent_dims(filespace, filedims, NULL);}
                                            H5Sclose(filespace);
                                            int width_ok = (NUM_METAL_SPECIES == 1) ? (ndims == 1) : (ndims == 2 && filedims[1] == (hsize_t) NUM_METAL_SPECIES);
                                            Metallicity_LoadedFromIC_PType[type] = width_ok ? 1 : 2;
#ifndef NUCLEAR_NETWORK /* the nuclear network reads this block on a fresh start regardless, for its species */
                                            if(!width_ok) {H5Dclose(hdf5_dataset); hdf5_dataset = -1;}
#endif
                                        }
#endif

                                      if(hdf5_dataset >= 0)
                                      {
                                        dims[0] = (hsize_t) npart_in_file[type];
                                        dims[1] = get_values_per_blockelement(blocknr);
#if (CRFLUID_ALT_SPECTRUM_SPECIALSNAPRESTART==1)
                                        if(RestartFlag == 2 && blocknr == IO_COSMICRAY_ENERGY) {dims[1] = 1;}
#endif
#ifdef METALS /* some trickery here to enable snapshot-restarts from runs with different numbers of metal species */
                                        if(blocknr==IO_Z && RestartFlag==2 && All.ICFormat==3 && header.flag_metals<NUM_METAL_SPECIES && header.flag_metals>0) {dims[1] = header.flag_metals;}
#endif
                                        if(dims[1] == 1) {rank = 1;} else {rank = 2;}
                                        hdf5_dataspace_in_file = H5Screate_simple(rank, dims, NULL);

                                        dims[0] = pc;
                                        hdf5_dataspace_in_memory = H5Screate_simple(rank, dims, NULL);

                                        start[0] = pcsum;
                                        start[1] = 0;

                                        count[0] = pc;
                                        count[1] = get_values_per_blockelement(blocknr);
#if (CRFLUID_ALT_SPECTRUM_SPECIALSNAPRESTART==1)
                                        if(RestartFlag == 2 && blocknr == IO_COSMICRAY_ENERGY) {count[1] = 1;}
#endif
#ifdef METALS /* some trickery here to enable snapshot-restarts from runs with different numbers of metal species */
                                        if(blocknr==IO_Z && RestartFlag==2 && All.ICFormat==3 && header.flag_metals<NUM_METAL_SPECIES && header.flag_metals>0) {count[1] = header.flag_metals;}
#endif
                                        pcsum += pc;

                                        H5Sselect_hyperslab(hdf5_dataspace_in_file, H5S_SELECT_SET, start, NULL, count, NULL);

                                        switch(get_datatype_in_block(blocknr))
                                        {
                                            case 0:
                                                /* CompositionType is signed: reading it into an unsigned type clipped a negative id
                                                 * to 0 in HDF5's conversion, before init could refuse it */
                                                hdf5_datatype = H5Tcopy(blocknr == IO_EOSCOMP ? H5T_NATIVE_INT : H5T_NATIVE_UINT);
                                                break;

                                            case 1:
                                                /* read at the file's own precision: HDF5 converts the
                                                 * stored dtype into this memory type. Reading a
                                                 * double-precision dataset as float silently collapses
                                                 * positions onto the float grid. */
                                                hdf5_datatype = H5Tcopy(H5T_NATIVE_DOUBLE);
                                                break;

                                            case 2:
                                                hdf5_datatype = H5Tcopy(H5T_NATIVE_UINT64);
                                                break;

                                            case 3:
                                                hdf5_datatype = H5Tcopy(H5T_NATIVE_DOUBLE);
                                                break;
                                        }

                                        if(H5Dread(hdf5_dataset, hdf5_datatype, hdf5_dataspace_in_memory, hdf5_dataspace_in_file, H5P_DEFAULT, CommBuffer) < 0)
                                          {
                                            printf("read_ic: H5Dread FAILED for dataset '%s' (particle type %d). "
                                                   "If the IC is HDF5-compressed, the linked HDF5 library is likely "
                                                   "missing the required filter (e.g. deflate). Stopping gracefully "
                                                   "rather than continuing with uninitialized particle data.\n", buf, type);
                                            fflush(stdout);
                                            /* soft: zero the buffer so the Ssend below delivers defined zeros (peers don't
                                             * hang on their Recv), set the bad-stop, finish the block loop, drain at the
                                             * per-turn read_ic poll. Same shape as the optional-dataset-absent path below. */
                                            memset(CommBuffer, 0, bytes_per_blockelement * pc);
                                            if(read_status == 0) {endrun(1888);}
                                            read_status = 1888;
                                          }
                                        H5Tclose(hdf5_datatype);
                                        H5Sclose(hdf5_dataspace_in_memory);
                                        H5Sclose(hdf5_dataspace_in_file);
                                        H5Dclose(hdf5_dataset);
#ifdef CBE_INTEGRATOR_OWN_MESH
                                        /* Per-type flag set ONLY here, inside the
                                         * `if(hdf5_dataset >= 0)` block after a successful H5Dread.
                                         * Setting it inside empty_read_buffer's case would mark
                                         * absent-dataset zeros as "loaded" and silently corrupt the
                                         * IC. Per-PartType (not a global flag) because VlasovMoments
                                         * lives under /PartTypeX/ in the HDF5 layout. */
                                        if(blocknr == IO_CBE_MOMENTS) {
                                            if(type >= 0 && type < 6) {
                                                CBE_Moments_LoadedFromIC_PType[type] = 1;
                                            }
                                        }
#endif
                                      }
                                      else
                                      {
                                        /* Optional HDF5 dataset absent: zero CommBuffer so empty_read_buffer's
                                         * dispatch defaults the field rather than reading stale buffer contents. */
                                        memset(CommBuffer, 0, bytes_per_blockelement * pc);
#ifdef EOS_ELASTIC_MELT
                                        if(blocknr == IO_EOS_STRENGTH_FRACTION) /* absent: the file's stress is taken as at the cold modulus (a present block is used as it is, zero included) */
                                        {
                                            if(get_input_float_bytes(blocknr) == sizeof(double)) {for(int n_one = 0; n_one < pc; n_one++) {((double *) CommBuffer)[n_one] = 1;}}
                                            else {for(int n_one = 0; n_one < pc; n_one++) {((float *) CommBuffer)[n_one] = 1;}}
                                        }
#endif
#if defined(EOS_DAMAGE_POROSITY) && ((EOS_DAMAGE_POROSITY) & 1)
                                        if(blocknr == IO_DAMAGE_POROSITY_FLAWSPERMASS) /* absent: -1 = not set, told apart from a present value (zero included); init decides what an unset element gets */
                                        {
                                            if(get_input_float_bytes(blocknr) == sizeof(double)) {for(int n_one = 0; n_one < pc; n_one++) {((double *) CommBuffer)[n_one] = -1;}}
                                            else {for(int n_one = 0; n_one < pc; n_one++) {((float *) CommBuffer)[n_one] = -1;}}
                                        }
#endif
#ifdef GALSF_RESOLVEDISM
                                        if(type == 4 && RestartFlag == 0 && blocknr == IO_SINGLE_STAR_DRAWN_MASS) {stella_no_drawn_mass += pc;} /* zero: no single star */
                                        if(type == 4 && (RestartFlag == 0 || RestartFlag == 2) && (blocknr == IO_AGE || blocknr == IO_SINGLE_STAR_BIRTH_Z)) /* absent: NaN = not in the file, told apart from a present zero */
                                        {
                                            if(get_input_float_bytes(blocknr) == sizeof(double)) {for(int n_one = 0; n_one < pc; n_one++) {((double *) CommBuffer)[n_one] = NAN;}}
                                            else {for(int n_one = 0; n_one < pc; n_one++) {((float *) CommBuffer)[n_one] = NAN;}}
                                        }
#endif
                                        if(RestartFlag == 2 && (blocknr == IO_EOS_STRESS_TENSOR || blocknr == IO_EOS_RECENT_YIELD_MEMORY) && ThisTask == readTask && !printed_missing_stress)
                                        {
                                            printf("WARNING: the snapshot has no '%s' block for particle type %d: this evolved solid state of these elements restarts from zero, not from its evolved value.\n", buf, type);
                                            printed_missing_stress = 1;
                                        }
                                        if(RestartFlag == 2 && blocknr == IO_CBE_GAS_MOMENTS && ThisTask == readTask && !printed_missing_cbe_gas)
                                        {
                                            printf("NOTICE: the snapshot has no '%s' block for gas; CBE gas moments restart from vacuum.\n", buf);
                                            printed_missing_cbe_gas = 1;
                                        }
                                      }
                                    }

                                }

                                if(!parallel_ic && ThisTask == readTask && task != readTask && pc > 0) {MPI_Ssend(CommBuffer, bytes_per_blockelement * pc, MPI_BYTE, task, TAG_PDATA, MPI_COMM_WORLD);}

                                if(!parallel_ic && ThisTask != readTask && task == ThisTask && pc > 0) {MPI_Recv(CommBuffer, bytes_per_blockelement * pc, MPI_BYTE, readTask, TAG_PDATA, MPI_COMM_WORLD, &status);}

                                if(ThisTask == task && read_status == 0)   /* skip the P[] write if this rank overflowed (read_status set); Recv above still completed the Ssend */
                                {
                                    empty_read_buffer(blocknr, nstart + offset, pc, type);
                                    offset += pc;
                                }

                                n_for_this_task -= pc;
                            }
                            while(n_for_this_task > 0);
                        }
                    }
                }

                if(ThisTask == readTask)
                {
                        /* read_status guard: if the stream is already bad (find_block/earlier read failed)
                         * skip the trailing SKIP2 -- it would hit the my_fread EOF hold and the blksize
                         * mismatch check is meaningless on an invalid position. */
                        if((All.ICFormat == 1 || All.ICFormat == 2) && read_status == 0)
                        {
                            SKIP2;
                            if(blksize1 != blksize2)
                            {
                                printf("incorrect block-sizes detected!\n");
                                printf("Task=%d   blocknr=%d  blksize1=%d  blksize2=%d\n", ThisTask, bnr, blksize1, blksize2);
                                if(blocknr == IO_ID) {printf("The ID block's leading and trailing record lengths disagree: corrupt or inconsistent file\n");}
                                fflush(stdout);
                                /* soft: corrupt/misaligned binary block. This block's P2P already completed; keep the
                                 * outer block loop running (readTask keeps Ssending, peers keep Recv-ing) so no peer is
                                 * stranded; drains at the per-turn read_ic poll. */
                                if(read_status == 0) {endrun(1889);}
                                read_status = 1889;
                            }
                        }
                }
            }
        }
    }

    for(type = 0; type < 6; type++)
    {
        n_in_file = npart_in_file[type];
        n_for_this_task = n_in_file / ntask;
        if((ThisTask - readTask) < (n_in_file % ntask)) {n_for_this_task++;}
        NumPart += n_for_this_task;
        if(type == 0) {N_gas += n_for_this_task;}
    }

    if(ThisTask == readTask || parallel_ic)
    {
        if((All.ICFormat == 1 || All.ICFormat == 2) && ThisTask == readTask) {fclose(fd);}

        if(All.ICFormat == 3)
        {
            for(type = 5; type >= 0; type--) {if(npart_in_file[type] > 0) {H5Gclose(hdf5_grp[type]);}}
            H5Fclose(hdf5_file);
        }

    }

    return read_status;   /* 0 on success; any block-loop soft bad-stop was already requested and drains at the per-turn read_ic poll */
}



/*! This function determines on how many files a given snapshot is distributed.
 */
/*! Build the two candidate paths for an input set: the first file of a multi-file set, and the
 *  single-file form. Shared so that everything asking "what does this input contain" spells the
 *  names the same way. */
static void input_candidate_paths(const char *fname, char *first_of_many, char *single, size_t n)
{
    if(All.ICFormat == 3)
    {
        snprintf(first_of_many, n, "%s.%d.hdf5", fname, 0);
        snprintf(single, n, "%s.hdf5", fname);
    }
    else
    {
        snprintf(first_of_many, n, "%s.%d", fname, 0);
        snprintf(single, n, "%s", fname);
    }
}

/*! Read one candidate file's header into the global `header` on rank 0 and broadcast it to
 *  everyone. `single_file` marks the header as describing a one-file set, which the file itself
 *  does not say. Returns the file count now in the header: zero means the file was not there.
 *  Reads only the header, and takes nothing from the memory arena, so it is safe to call before
 *  the arena exists. */
static int read_input_header(char *path, int single_file, int quiet)
{
    FILE *fd; int dummy; int readable = 1;

    if(ThisTask == 0)
    {
        if((fd = fopen(path, "r")))
        {
            if(All.ICFormat == 1 || All.ICFormat == 2)
            {
                /* A short read means a truncated file. On the run's own read that has to be
                   reported and stop the run; when only looking ahead to see how big the input is,
                   it must not, because the reader will reach the same file a moment later and say
                   so properly. Hence the two readers. */
                if(quiet)
                {
                    if(All.ICFormat == 2)
                    {
                        int k;
                        for(k = 0; k < 4; k++) {if(fread(&dummy, sizeof(dummy), 1, fd) != 1) {readable = 0;}}
                    }
                    if(readable && fread(&dummy, sizeof(dummy), 1, fd) != 1)   {readable = 0;}
                    if(readable && fread(&header, sizeof(header), 1, fd) != 1) {readable = 0;}
                    if(readable && fread(&dummy, sizeof(dummy), 1, fd) != 1)   {readable = 0;}
                    npart_in_file_from_binary_header();
                }
                else
                {
                    if(All.ICFormat == 2)
                    {
                        my_fread(&dummy, sizeof(dummy), 1, fd);
                        my_fread(&dummy, sizeof(dummy), 1, fd);
                        my_fread(&dummy, sizeof(dummy), 1, fd);
                        my_fread(&dummy, sizeof(dummy), 1, fd);
                    }

                    my_fread(&dummy, sizeof(dummy), 1, fd);
                    my_fread(&header, sizeof(header), 1, fd);
                    my_fread(&dummy, sizeof(dummy), 1, fd);
                    npart_in_file_from_binary_header();
                }
            }
            fclose(fd);

            if(All.ICFormat == 3 && read_header_attributes_in_hdf5(path)) {readable = 0;}

            if(!readable)      {header.num_files = 0;}   /* truncated: report nothing usable found */
            else if(single_file) {header.num_files = 1;}
        }
    }

    MPI_Bcast(&header, sizeof(header), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(npart_in_file, 6, MPI_LONG_LONG, 0, MPI_COMM_WORLD);

    return header.num_files;
}

/*! Which file set this run reads its particles from. Starting from a snapshot reads that
 *  snapshot rather than the initial-conditions file, and the snapshot's name depends on whether
 *  it was written as one file or a directory of them. Everything that needs to know what the run
 *  will read -- the reader itself, and the startup memory sizing -- asks here, so the two can
 *  never disagree about which file that is. */
void input_source_filename(char *out, size_t n)
{
    if(RestartFlag >= 2 && RestartSnapNum >= 0)
    {
        if(All.NumFilesPerSnapshot > 1)
            {snprintf(out, n, "%s/snapdir_%03d/%s_%03d", All.OutputDir, RestartSnapNum, All.SnapshotFileBase, RestartSnapNum);}
        else
            {snprintf(out, n, "%s%s_%03d", All.OutputDir, All.SnapshotFileBase, RestartSnapNum);}
    }
    else {snprintf(out, n, "%s", All.InitCondFile);}
}

/*! Total number of particles recorded in an input set's header, or -1 if the header cannot be
 *  read. Used at startup to size the memory arena before anything is allocated from it, which is
 *  the only point early enough to do so; the value is an input to a size, never to physics.
 *
 *  A missing or unreadable file does not stop the run here: the run's own reader reaches the same
 *  file shortly afterwards and reports it in its usual place, and the caller falls back to a
 *  conservative size in the meantime. What that guarantee covers, exactly: the file is opened
 *  before anything is read from it, a short read is detected rather than raised, and the global
 *  header is restored on the way out. It does not extend to what the HDF5 library itself prints
 *  when handed a file that is not the shape it expects -- reading an hdf5 header goes through the
 *  usual reader, which may write its own complaints to the terminal before the run gets to its
 *  own message. */
long long peek_total_particles_in_input(const char *fname)
{
    char first_of_many[DEFAULT_PATH_BUFFERSIZE_TOUSE], single[DEFAULT_PATH_BUFFERSIZE_TOUSE];
    struct io_header saved_header = header;
    long long saved_npart_in_file[6];
    for(int i = 0; i < 6; i++) {saved_npart_in_file[i] = npart_in_file[i];}
    long long total = 0;
    int found;

    input_candidate_paths(fname, first_of_many, single, DEFAULT_PATH_BUFFERSIZE_TOUSE);

    header.num_files = 0;
    found = read_input_header(first_of_many, 0, 1);
    if(found <= 0) {found = read_input_header(single, 1, 1);}

    if(found > 0)
    {
        if(header.num_files <= 1)
            for(int i = 0; i < 6; i++) {total += npart_in_file[i];}
        else
            for(int i = 0; i < 6; i++)
                {total += header.npartTotal[i] + (((long long) header.npartTotalHighWord[i]) << 32);}
    }

    header = saved_header;   /* leave the header exactly as it was: the real read owns it */
    for(int i = 0; i < 6; i++) {npart_in_file[i] = saved_npart_in_file[i];}

    return (found > 0) ? total : -1;
}

int find_files(char *fname)
{
    char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE], buf1[DEFAULT_PATH_BUFFERSIZE_TOUSE];

    input_candidate_paths(fname, buf, buf1, DEFAULT_PATH_BUFFERSIZE_TOUSE);

    header.num_files = 0;

    if(read_input_header(buf, 0, 0) > 0) {return header.num_files;}

    if(read_input_header(buf1, 1, 0) > 0) {return header.num_files;}

    if(ThisTask == 0)
    {
        printf("\nCan't find initial conditions file.");
        printf("neither as '%s'\nnor as '%s'\n", buf, buf1);
        fflush(stdout);
    }

    endrun(1); /* a failure, not a normal end: the caller drains it at read_ic:header before the header is used */
    return 0;
}



/*! This function assigns a certain number of files to processors, such that
 *  each processor is exactly assigned to one file, and the number of cpus per
 *  file is as homogenous as possible. The number of files may at most be
 *  equal to the number of processors.
 */
void distribute_file(int nfiles, int firstfile, int firsttask, int lasttask, int *filenr, int *primary_taskID, int *last)
{
    int ntask, filesleft, filesright, tasksleft;

    if(nfiles > 1)
    {
        ntask = lasttask - firsttask + 1;

        filesleft = (int) ((((double) (ntask / 2)) / ntask) * nfiles);
        if(filesleft <= 0)
            filesleft = 1;
        if(filesleft >= nfiles)
            filesleft = nfiles - 1;

        filesright = nfiles - filesleft;

        tasksleft = ntask / 2;

        distribute_file(filesleft, firstfile, firsttask, firsttask + tasksleft - 1, filenr, primary_taskID, last);
        distribute_file(filesright, firstfile + filesleft, firsttask + tasksleft, lasttask, filenr, primary_taskID, last);
    }
    else
    {
        if(ThisTask >= firsttask && ThisTask <= lasttask)
        {
            *filenr = firstfile;
            *primary_taskID = firsttask;
            *last = lasttask;
        }
    }
}




int read_header_attributes_in_hdf5(char *fname, int check_units)
{
    hid_t hdf5_file, hdf5_headergrp, hdf5_attribute;

    hdf5_file = H5Fopen(fname, H5F_ACC_RDONLY, H5P_DEFAULT);
    if(hdf5_file < 0) {return 1;}   /* nothing read: the header keeps its previous contents */
    hdf5_headergrp = H5Gopen(hdf5_file, "/Header");
    if(hdf5_headergrp < 0) {H5Fclose(hdf5_file); return 2;}

    /* Suppress HDF5 error messages for optional attributes that may not exist in the IC file.
       Many ICs lack attributes like Flag_DoublePrecision, Flag_Metals, cell merge/split limits, etc.
       HDF5 prints verbose error stacks to stderr for each missing attribute, which is harmless
       but confusing. We restore error reporting after reading. */
#if H5_VERSION_GE(1,8,0) && !defined(H5_USE_16_API)
    H5E_auto2_t old_func; void *old_client_data;
    H5Eget_auto(H5E_DEFAULT, &old_func, &old_client_data);
    H5Eset_auto(H5E_DEFAULT, NULL, NULL);
#else
    H5E_auto_t old_func; void *old_client_data;
    H5Eget_auto(&old_func, &old_client_data);
    H5Eset_auto(NULL, NULL);
#endif

    /* Counts are read as 64-bit, whatever width the file stores them at, so a file holding more than
       2^31 particles of a type is read whole rather than narrowed. The 32-bit header field keeps a copy
       capped at INT_MAX for the binary layout only; nothing in the reader counts from it. */
    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_ThisFile");
    H5Aread(hdf5_attribute, H5T_NATIVE_LLONG, npart_in_file);
    H5Aclose(hdf5_attribute);
    for(int t = 0; t < 6; t++) {header.npart[t] = (npart_in_file[t] > INT_MAX) ? INT_MAX : (int) npart_in_file[t];}

    /* The total is a low and a high 32-bit word. Writers that store the whole count in the low word as a
       64-bit integer are read correctly too: both words are read at 64 bits and recombined. */
    unsigned long long total_low[6] = {0,0,0,0,0,0}, total_high[6] = {0,0,0,0,0,0};
    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_Total");
    H5Aread(hdf5_attribute, H5T_NATIVE_ULLONG, total_low);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumPart_Total_HighWord");
    H5Aread(hdf5_attribute, H5T_NATIVE_ULLONG, total_high);
    H5Aclose(hdf5_attribute);
    for(int t = 0; t < 6; t++)
    {
        /* a low word too large for 32 bits already holds the whole count: its writer stored it at 64 bits */
        unsigned long long total = (total_low[t] > 0xFFFFFFFFULL) ? total_low[t] : total_low[t] + (total_high[t] << 32);
        header.npartTotal[t] = (unsigned int) (total & 0xFFFFFFFFULL);
        header.npartTotalHighWord[t] = (unsigned int) (total >> 32);
    }

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "MassTable");
    H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, header.mass);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Time");
    H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &header.time);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumFilesPerSnapshot");
    H5Aread(hdf5_attribute, H5T_NATIVE_INT, &header.num_files);
    H5Aclose(hdf5_attribute);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Flag_DoublePrecision");
    H5Aread(hdf5_attribute, H5T_NATIVE_INT, &header.flag_doubleprecision);
    H5Aclose(hdf5_attribute);

#ifdef METALS /* some trickery here to enable snapshot-restarts from runs with different numbers of metal species */
    if(RestartFlag==2)
    {
        hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Flag_Metals");
        H5Aread(hdf5_attribute, H5T_NATIVE_INT, &header.flag_metals);
        H5Aclose(hdf5_attribute);
    }
#endif
    
    /* things that are not part of the header 'structure' we define in-code, but used in the hdf5 headers and wanted for read here, can be read below */
    if(H5Aexists(hdf5_headergrp, "Minimum_Mass_For_Cell_Merge")) { /* test for existence of this field */
        hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Minimum_Mass_For_Cell_Merge"); /* open it */
        H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &All.MinMassForParticleMerger); H5Aclose(hdf5_attribute);} /* read it and close */
    
    if(H5Aexists(hdf5_headergrp, "Maximum_Mass_For_Cell_Split")) { /* test for existence of this field */
        hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Maximum_Mass_For_Cell_Split"); /* open it */
        H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &All.MaxMassForParticleSplit); H5Aclose(hdf5_attribute);} /* read it and close */

#if defined(SINGLE_STAR_SINK_DYNAMICS) || defined(STARFORGE_GMC_TURBINIT)
    if(H5Aexists(hdf5_headergrp, "Mean_Gas_Cell_Mass_Of_Initial_Conditions")) {
        hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Mean_Gas_Cell_Mass_Of_Initial_Conditions");
        H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &All.MeanGasParticleMass); H5Aclose(hdf5_attribute);}
#endif

    int unit_mismatch_stop = 0;
    if(check_units)
    {
        /* The file's data are in the code units of the run that wrote it. A snapshot restart continues that run, so
           different units in the parameterfile would silently rescale everything read: stop cleanly through Checkpoint A.
           Initial conditions may be reused on purpose with other units, so there this only warns. Files without the attributes are not checked. */
        const char *unit_name[4] = {"UnitLength_In_CGS", "UnitMass_In_CGS", "UnitVelocity_In_CGS", "UnitMagneticField_In_Gauss"};
        double unit_now[4] = {UNIT_LENGTH_IN_CGS, UNIT_MASS_IN_CGS, UNIT_VEL_IN_CGS, 0};
        int n_units = 3, n_mismatch = 0;
#ifdef MAGNETIC
        unit_now[3] = All.UnitMagneticField_in_gauss; n_units = 4; /* the unit of the MagneticField dataset */
#endif
        for(int k = 0; k < n_units; k++)
        {
            if(H5Aexists(hdf5_headergrp, unit_name[k]) <= 0) {continue;}
            double unit_file = 0; hdf5_attribute = H5Aopen_name(hdf5_headergrp, unit_name[k]); H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &unit_file); H5Aclose(hdf5_attribute);
            if(fabs(unit_file - unit_now[k]) > 1.e-3 * fabs(unit_now[k]))
                {printf("%s: %s: %s = %g in the file header, but %g from the parameterfile\n", (RestartFlag == 2) ? "ERROR" : "WARNING", fname, unit_name[k], unit_file, unit_now[k]); n_mismatch++;}
        }
        if(n_mismatch > 0)
        {
            printf("The file is in different code units than the parameterfile sets: its contents %s.\n", (RestartFlag == 2) ? "would be misread. Fix the parameterfile (or the header attributes, if they are what is wrong)" : "are read as if they were in the parameterfile's units");
            fflush(stdout);
            if(RestartFlag == 2) {unit_mismatch_stop = 1;}
        }
    }

    H5Gclose(hdf5_headergrp);
    H5Fclose(hdf5_file);
#if H5_VERSION_GE(1,8,0) && !defined(H5_USE_16_API)
    H5Eset_auto(H5E_DEFAULT, old_func, old_client_data);
#else
    H5Eset_auto(old_func, old_client_data);
#endif
    return unit_mismatch_stop ? 3 : 0;
}







/*---------------------- Routine find a block in a snapfile -------------------*/
/*-------- FILE *fd:      File handle -----------------------------------------*/
/*-------- char *label:   4 byte identifyer for block -------------------------*/
/*-------- returns length of block found, -------------------------------------*/
/*-------- the file fd points to starting point of block ----------------------*/
/*-----------------------------------------------------------------------------*/
/*! Returns 0 if the labelled block is located; nonzero IC-error code otherwise. The caller
 *  (read_file, readTask only) turns a nonzero return into a soft bad-stop and keeps the block
 *  loop running so peers are not stranded -- drains at the per-turn read_ic poll. */
int find_block(char *label, FILE * fd)
{
    unsigned int blocksize = 0, blksize;
    char blocklabel[5] = { "    " };

#define FBSKIP  {my_fread(&blksize,sizeof(int),1,fd);}

    rewind(fd);

    while(!feof(fd) && blocksize == 0)
    {
        FBSKIP;
        if(blksize != 8)
        {
            printf("Incorrect Format (blksize=%llu)!\n", (unsigned long long)blksize);
            fflush(stdout);
            return 1891;   /* soft: incorrect block format */
        }
        else
        {
            my_fread(blocklabel, 4 * sizeof(char), 1, fd);
            my_fread(&blocksize, sizeof(int), 1, fd);
            /*
             printf("Searching <%c%c%c%c>, found Block <%s> with %d bytes\n",
             label[0],label[1],label[2],label[3],blocklabel,blocksize);
             */
            FBSKIP;
            if(strncmp(label, blocklabel, 4) != 0)
            {
                fseek(fd, blocksize, 1);
                blocksize = 0;
            }
        }
    }
    if(feof(fd))
    {
        printf("Block '%c%c%c%c' not found !\n", label[0], label[1], label[2], label[3]);
        fflush(stdout);
        return 1890;   /* soft: labelled block not found */
    }
    return 0;   /* block located */
}
