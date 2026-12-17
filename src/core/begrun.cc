#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <ctype.h>
#include <limits.h>
#include <float.h>

#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"
#include "../sidm/dm_cooling_tables.h"   /* InitCool_dm() declaration only; the full dm_fluid_functions.h chain belongs in GPU_OBJS TUs where Kokkos_Core.hpp is in-scope, not in host TUs like this one */
#ifdef CBE_INTEGRATOR_RADIATION
#include "../radiation/rt_functions.h"
#endif
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
#include "../galaxy_sf/single_star_imf.h"
#endif


/*! \file begrun.c
 *  \brief initial set-up of a simulation run
 *
 *  This file contains various functions to initialize a simulation run. In
 *  particular, the parameterfile is read in and parsed, the initial
 *  conditions or restart files are read, and global variables are initialized
 *  to their proper values.
 */

/*! This function performs the initial set-up of the simulation. First, the
 *  parameterfile is set, then routines for setting units, reading
 *  ICs/restart-files are called, auxialiary memory is allocated, etc.
 */

/*! This file was originally part of the GADGET3 code developed by
 * Volker Springel. The parser is still fundamentally the same, but the code has been modified
 * heavily by Phil Hopkins (phopkins@caltech.edu) and Mike Grudic for GIZMO. The modifications
 * mostly center on quality-of-life improvements, adding the option for default flags to exist,
 * added functionality for new modules, elimination of unnecessary variables, new extensions to
 * the original parser, implementing the DEVELOPER_MODE options, and rewriting the read order
 * to allow easier manipulation on restarts.
 */



void report_parameters_a_restart_cannot_change(const void *from_file);

void begrun(void)
{
  struct global_data_all_processes all;
  memset(&All, 0, sizeof(struct global_data_all_processes));
#ifdef _OPENMP
  int tid;
#endif
  if(ThisTask == 0)
    {
     printf("Running on %d MPI tasks.\n", NTask);
#ifdef _OPENMP
#pragma omp parallel private(tid)
      {
#pragma omp master
          printf("Using %d OpenMP threads\n", omp_get_num_threads());
          tid = omp_get_thread_num();
      }
#endif

      printf("\nSize of particle structure       %d  [bytes]\n", (int) sizeof(struct particle_data));
      printf("Size of hydro-cell structure   %d  [bytes]\n\n", (int) sizeof(struct gas_cell_data));

    }

#ifdef CHIMES_TURB_DIFF_IONS
  // Check that TURB_DIFF_METALS and TURB_DIFF_METALS_LOWORDER
  // have also been switched on.
#ifndef TURB_DIFF_METALS
  if (ThisTask == 0)
    {
      printf("ERROR: CHIMES_TURB_DIFF_IONS requires TURB_DIFF_METALS, but this is missing. Aborting.\n");
    }
  endrun(6572);
#endif // !(TURB_DIFF_METALS)
#ifndef TURB_DIFF_METALS_LOWORDER
  if (ThisTask == 0)
    {
      printf("ERROR: CHIMES_TURB_DIFF_IONS requires TURB_DIFF_METALS_LOWORDER, but this is missing. Aborting.\n");
    }
  endrun(6573);
#endif // !(TURB_DIFF_METALS_LOWORDER)
#endif // CHIMES_TURB_DIFF_IONS

#if defined(CHIMES_TURB_DIFF_IONS) && \
    (!defined(TURB_DIFF_METALS) || !defined(TURB_DIFF_METALS_LOWORDER))
  /* Bad-stop poll for the CHIMES_TURB_DIFF_IONS config checks above, which run
   * BEFORE read_parameter_file() (so the post-read poll below cannot catch
   * them). After the macro flip those all-rank endrun()s become
   * bad-stop requests; this drains them to main()'s post-begrun finalize
   * before any parameter is consumed. No-op until the flip. Gated on exactly
   * the invalid compile combinations where those early bad-stops can fire, so
   * valid configs (including valid CHIMES builds) stay byte-identical. */
  if(gizmo_poll_controlled_stop()) return;
#endif

  read_parameter_file(ParameterFile);	/* ... read in parameters for this run */
  particle_receive_staging_init();   /* a failure is a controlled stop, drained by the poll below */

  /* Bad-stop poll: parameter/config validation (inside read_parameter_file)
   * uses all-rank endrun -> bad-stop request after the macro flip.
   * Catch it here, before any setup consumes invalid parameters; the return
   * drains to main()'s post-begrun finalize. No-op until the flip activates
   * those bad-stops. */
  if(gizmo_poll_controlled_stop()) return;

#ifdef RANDOMIZE_GRAVTREE
  if(ThisTask == 0)
    {
      printf("RANDOMIZE_GRAVTREE is on: the domain frame is re-drawn at random for every tree\n"
             "  rebuild the timestep loop schedules, so the tree-force errors decorrelate between\n"
             "  rebuilds and the spurious centre-of-mass drift they otherwise accumulate is\n"
             "  suppressed. The frame is what positions are keyed against, so each of those\n"
             "  rebuilds now also costs a full domain decomposition: this run cannot reuse one\n"
             "  decomposition across several rebuilds, and TreeRebuild_ActiveFraction (%g)\n"
             "  therefore sets the decomposition rate as well as DomainBuild_ActiveFraction (%g).\n"
             "  How much that costs depends on the problem, and it is worst on GPUs, where a\n"
             "  decomposition re-stages the particle data. Leave it off unless the decorrelation is\n"
             "  what you are after.\n",
             All.TreeRebuild_ActiveFraction, All.DomainBuild_ActiveFraction);
    }
#endif

  /* Ensure the HDF5 deflate (gzip) filter is available before any IC /
   * snapshot read — registers a zlib-backed replacement only if the linked
   * HDF5 library was built without zlib (no-op otherwise). See
   * file_io/hdf5_deflate_filter.cc. */
  gizmo_register_hdf5_deflate_filter();

  /* Decide how big the working memory pool should be before building it. This reads only the
   * header of the file the run is about to load, and touches nothing that the pool owns -- it has
   * to run here because the pool is the first thing built and everything else comes out of it. */
  gizmo_size_memory_arena();

  mymalloc_init();

  /* Bad-stop poll: the Base arena allocation (collective-guarded inside
   * mymalloc_init) may have failed on >=1 rank. Catch before anything touches
   * the arena; return drains to main()'s post-begrun finalize. */
  if(gizmo_poll_controlled_stop()) return;

#ifdef GR_TABULATED_COSMOLOGY
#ifdef GR_TABULATED_COSMOLOGY_W
  fwa_init();
  if(gizmo_poll_controlled_stop()) {return;}
#endif
#endif

  set_units();
  set_cosmo_factors_for_current_time();
  All.Time = All.TimeBegin;
#if defined(GENERAL_RELATIVITY) && (GR_METRIC<0)
  gr_load_metric_table(); /* the tabulated metric into shared memory (the pointer travels with the All mirror) */
  if(gizmo_poll_controlled_stop()) return; /* a bad or missing table stops here, before any metric is evaluated */
#endif

  gizmo_gpu_sync_all();  /* sync All to GPU managed copies before any EOS/cooling calls */

#ifdef COOLING
  InitCool();
#ifdef SGCHEM
  if(ThisTask == 0) {printf("SGCHEM: chemistry network %d is compiled in but does not act yet: gas cools with the default network\n", CHEMISTRYNETWORK);}
#endif
#endif
#ifdef HYDRO_MULTIFLUID_DM_COOLING
  InitCool_dm();
#endif

#ifdef BOX_PERIODIC
  ewald_init();
#endif

    /* boxSize / boxHalf / boxSize_[XYZ] / boxHalf_[XYZ] are macros into
       All.BoxSize — no per-startup sync needed. */

#ifdef BOX_SHEARING
    double L_box_towrap = All.BoxSize;
#ifdef BOX_LONG_X
    L_box_towrap *= BOX_LONG_X;
#endif
    /* Shearing_Box_Vel_Offset is a macro (allvars.h:118) expanding to
       (All.Shearing_Box_Vel_Offset); use the bare macro name — `All.`
       prefix double-resolves and errors with "expected a member name"
       under nvc++. same root cause as timestep.cc:1414. */
    Shearing_Box_Vel_Offset = BOX_SHEARING_Q * BOX_SHEARING_OMEGA_BOX_CENTER * L_box_towrap;
    calc_shearing_box_pos_offset();
#endif

    /* begin pre-definitions for special boundaries */
#if defined(BOX_REFLECT_X) || defined(BOX_REFLECT_Y) || defined(BOX_REFLECT_Z) || defined(BOX_OUTFLOW_X) || defined(BOX_OUTFLOW_Y) || defined(BOX_OUTFLOW_Z)
    special_boundary_condition_xyz_def_reflect[0]=special_boundary_condition_xyz_def_reflect[1]=special_boundary_condition_xyz_def_reflect[2]=BOX_VALUE_FOR_NOTHING_SPECIAL_BOUNDARY_; /* sets arbitrary value code for 'nothing special' */
    special_boundary_condition_xyz_def_outflow[0]=special_boundary_condition_xyz_def_outflow[1]=special_boundary_condition_xyz_def_outflow[2]=BOX_VALUE_FOR_NOTHING_SPECIAL_BOUNDARY_; /* sets arbitrary value code for 'nothing special' */

#if defined(BOX_REFLECT_X)
#if CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(BOX_REFLECT_X)
    special_boundary_condition_xyz_def_reflect[0] = BOX_REFLECT_X; /* set to user definition */
#else
    special_boundary_condition_xyz_def_reflect[0] = 0; /* assume special boundary applies to both 'ends' of box, if not specified by user */
#endif
#endif
#if defined(BOX_REFLECT_Y)
#if CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(BOX_REFLECT_Y)
    special_boundary_condition_xyz_def_reflect[1] = BOX_REFLECT_Y; /* set to user definition */
#else
    special_boundary_condition_xyz_def_reflect[1] = 0; /* assume special boundary applies to both 'ends' of box, if not specified by user */
#endif
#endif
#if defined(BOX_REFLECT_Z)
#if CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(BOX_REFLECT_Z)
    special_boundary_condition_xyz_def_reflect[2] = BOX_REFLECT_Z; /* set to user definition */
#else
    special_boundary_condition_xyz_def_reflect[2] = 0; /* assume special boundary applies to both 'ends' of box, if not specified by user */
#endif
#endif

#if defined(BOX_OUTFLOW_X)
#if CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(BOX_OUTFLOW_X)
    special_boundary_condition_xyz_def_outflow[0] = BOX_OUTFLOW_X; /* set to user definition */
#else
    special_boundary_condition_xyz_def_outflow[0] = 0; /* assume special boundary applies to both 'ends' of box, if not specified by user */
#endif
#endif
#if defined(BOX_OUTFLOW_Y)
#if CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(BOX_OUTFLOW_Y)
    special_boundary_condition_xyz_def_outflow[1] = BOX_OUTFLOW_Y; /* set to user definition */
#else
    special_boundary_condition_xyz_def_outflow[1] = 0; /* assume special boundary applies to both 'ends' of box, if not specified by user */
#endif
#endif
#if defined(BOX_OUTFLOW_Z)
#if CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(BOX_OUTFLOW_Z)
    special_boundary_condition_xyz_def_outflow[2] = BOX_OUTFLOW_Z; /* set to user definition */
#else
    special_boundary_condition_xyz_def_outflow[2] = 0; /* assume special boundary applies to both 'ends' of box, if not specified by user */
#endif
#endif

#endif /* end set of clauses to deal with causal flags for special boundary conditions */





#ifdef PMGRID
  if(RestartFlag != 3 && RestartFlag != 4) {long_range_init();}
#endif

#ifdef SUBFIND
  GrNr = -1;
#endif

#if defined(EOS_TABULATED) && !defined(EOS_ANEOS)
    int ierr = eos_init(All.EosTable);
    if(ierr) {printf("error initializing the eos"); endrun(1);}
#endif

#ifdef EOS_TILLOTSON
    tillotson_eos_init();
#endif

#ifdef EOS_ANEOS
    if(All.AneosNumMaterials < 0 || All.AneosNumMaterials > EOS_ANEOS_MAX_MATERIALS)
    {
        if(ThisTask == 0) {printf("AneosNumMaterials = %d, but this build holds at most %d tables (set EOS_ANEOS_MAX_MATERIALS in Config.sh)\n", All.AneosNumMaterials, EOS_ANEOS_MAX_MATERIALS);}
        endrun(1);
        return; /* every rank reads the same AneosNumMaterials: none loads a table */
    }
    {
        size_t aneos_bytes = 0;
        for(int aneos_k = 0; aneos_k < All.AneosNumMaterials; aneos_k++) {
            int aneos_ierr = aneos_read_table(All.AneosTableFiles[aneos_k], aneos_k);
            if(aneos_ierr) {printf("ANEOS: error loading table %d from %s\n", aneos_k, All.AneosTableFiles[aneos_k]); endrun(1);}
            if(ThisTask == 0) {aneos_report_table(aneos_k, All.AneosTableFiles[aneos_k]);}
            aneos_bytes += aneos_table_bytes(aneos_k);
        }
        if(ThisTask == 0) {printf("ANEOS: %d of %d table slots loaded (EOS_ANEOS_MAX_MATERIALS), %.1f MB on every rank (one allocation the host and the device share)\n",
                                  All.AneosNumMaterials, EOS_ANEOS_MAX_MATERIALS, aneos_bytes / 1048576.0);}
    }
    if(gizmo_poll_controlled_stop()) return; /* a table that failed to load stops the run here, in every build */
#endif
#if defined(EOS_TILLOTSON) || defined(EOS_ANEOS)
    eos_limits_init(); /* before init(): its first equation-of-state evaluations are counted (the startup line of eos_limits.txt) */
    if(gizmo_poll_controlled_stop()) return;
#endif

#ifdef EOS_ELASTIC
    solid_material_resolve(); /* strength/damage/porosity per CompositionType, from the presets and the parameterfile, before init() uses them */
    if(gizmo_poll_controlled_stop()) return;
#endif

#ifdef NUCLEAR_NETWORK
    InitNuclearNetwork();
    if(gizmo_poll_controlled_stop()) return; /* a network that failed to load stops the run here */
#endif

#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
    stellar_evolution_tables_init(); /* the installed tables are checked against their recorded hashes */
    if(gizmo_poll_controlled_stop()) return;
    stellar_evolution_tables_load();
    if(gizmo_poll_controlled_stop()) return;
#endif

#ifdef KETJU_REGULARIZATION
    kj_mstar_startup(); /* the installed MSTAR library: commit in the log, checked before any work is done */
    if(gizmo_poll_controlled_stop()) return;
#endif

#ifdef TURB_DRIVING
    init_turb();
#endif
#ifdef OUTPUT_MASS_METAL_ENERGY_LEDGER
    ledger_init();
    if(gizmo_poll_controlled_stop()) return;
#endif

#if defined(DM_SIDM)
#endif

#if defined(CRFLUID_EVOLVE_SPECTRUM)
    CR_initialize_multibin_quantities(); // initialize the global variables and look-up tables //
#endif
    
  All.TimeLastRestartFile = CPUThisRun;

#if defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
  if(RestartFlag <= 2) {open_sn_details_log();} /* before init(): a star in the initial conditions already past its lifetime explodes there. The post-processing modes (3 and up) end inside init() and write no log */
#endif
  if(RestartFlag == 0 || RestartFlag == 2 || RestartFlag == 3 || RestartFlag == 4 || RestartFlag == 5 || RestartFlag == 6)
    {
      init();			/* ... read in initial model */
      if(gizmo_poll_controlled_stop()) return; /* initial conditions refused while being set up (e.g. a CompositionType naming no material) */
#ifdef TEST_KETJU_MSTAR_PAIR
      ketju_test_mstar_pair();
      if(gizmo_poll_controlled_stop()) return;
#endif
    }
  else
    {
      all = All;		/* save global variables. (will be read from restart file) */

      restart(RestartFlag);	/* ... read restart file. Note: This also resets
				   all variables in the struct `All'.
				   However, during the run, some variables in the parameter
				   file are allowed to be changed, if desired. These need to
				   copied in the way below.
				   Note:  All.PartAllocFactor is treated in restart() separately.
				 */
      check_child_identities(); /* star-forming builds: (ID, child number) unique, old-rule state converted if asked; empty otherwise */
#if defined(GENERAL_RELATIVITY) && (GR_METRIC<0)
      /* the restart file holds the previous run's table address, size and file name: keep the table loaded above */
      All.GR_MetricTable = all.GR_MetricTable; All.GR_MetricTableN = all.GR_MetricTableN; All.GR_MetricTableLog = all.GR_MetricTableLog;
      strcpy(All.GR_MetricTableFile, all.GR_MetricTableFile);
#endif
#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
      /* the restart file holds the previous run's addresses and file name: keep the tables loaded above */
      All.StellarTablesDev = all.StellarTablesDev; strcpy(All.StellarTablesFile, all.StellarTablesFile);
#endif
      /* P[].wakeup is serialized; the flag that gates process_wake_ups on it is not. Force one pass so the
         requests that came back are serviced, instead of resuming with the gate shut over them. */
      NeedToWakeupParticles_local = 1;

      All.MinSizeTimestep = all.MinSizeTimestep;
      All.MaxSizeTimestep = all.MaxSizeTimestep;
      All.CommChunkSize = all.CommChunkSize;
      /* The arena was built above, before this file was read, at a size worked out for THIS run.
       * Keeping this run's value rather than the one recorded by the run that wrote the file is
       * what makes that safe: a restart may be on different nodes, and every consumer of this
       * number -- the memory ledger above all -- would otherwise report a size that is not the
       * one actually reserved. */
      All.WorkingMemoryPoolSize = all.WorkingMemoryPoolSize;
      All.TimeLimitCPU = all.TimeLimitCPU;
      All.ResubmitOn = all.ResubmitOn;
      All.SnapFormat = all.SnapFormat;
      All.TimeBetSnapshot = all.TimeBetSnapshot;
      All.TimeOfFirstSnapshot = all.TimeOfFirstSnapshot;
      All.TimeBetStatistics = all.TimeBetStatistics;
      All.CpuTimeBetRestartFile = all.CpuTimeBetRestartFile;
      All.ErrTolIntAccuracy = all.ErrTolIntAccuracy;
      All.MinGasKernelRadiusFractional = all.MinGasKernelRadiusFractional;
      All.MinGasTemp = all.MinGasTemp;
      All.MinEgySpec = all.MinEgySpec; /* the energy floor set_units() derives from MinGasTemp */
      /* Which neighbour-loop and gravity-walk paths a step takes is a choice about how to compute,
       * not part of the state being resumed, so a restart is free to be given different values.
       * Without these the restart quietly kept whichever values the chain was first started with,
       * while the startup echo reported the ones in the parameter file -- so a run could be walking
       * a different path than its own log said, with nothing to show for it. */
      All.NeighborLoopModeBThresholdSum = all.NeighborLoopModeBThresholdSum;
      All.NeighborLoopModeBThresholdMax = all.NeighborLoopModeBThresholdMax;
      All.NeighborLoopModeDThresholdSum = all.NeighborLoopModeDThresholdSum;
      All.NeighborLoopModeDThresholdMax = all.NeighborLoopModeDThresholdMax;
      All.GPUElementOffloadMinCount = all.GPUElementOffloadMinCount;
      All.GPUTreeOffloadMinCount = all.GPUTreeOffloadMinCount;
      All.GPUParticleLoopOffloadMinCount = all.GPUParticleLoopOffloadMinCount;
      All.GPUDriftOffloadMinCount = all.GPUDriftOffloadMinCount;
      All.GPUTreeWalkOffloadMinCount = all.GPUTreeWalkOffloadMinCount;
      All.GravityHostWalkBelowActive = all.GravityHostWalkBelowActive;
      All.GravityHostWalkMaxWork = all.GravityHostWalkMaxWork;
      All.HostThreadMinCount = all.HostThreadMinCount;
      All.TreeUpdateHostBelowActive = all.TreeUpdateHostBelowActive;
      All.TreeUpdateFullSweep_ActiveFraction = all.TreeUpdateFullSweep_ActiveFraction;
      /* The rest of this block is the same kind of thing: how accurately or how often something is
       * computed, rather than what is being computed.  A physical coefficient is deliberately not
       * here -- changing one mid-run either changes the problem or, worse, changes what the data
       * already in the restart file means. */
#ifdef DEVELOPER_MODE
      All.ErrTolTheta = all.ErrTolTheta;
#endif
#if defined(TURB_DIFFUSION) && defined(TURB_DIFF_DYNAMIC)
      All.TurbDynamicDiffFac = all.TurbDynamicDiffFac;
      All.TurbDynamicDiffIterations = all.TurbDynamicDiffIterations;
      All.TurbDynamicDiffMax = all.TurbDynamicDiffMax;
      All.TurbDynamicDiffSmoothing = all.TurbDynamicDiffSmoothing;
#endif
#ifdef KETJU_REGULARIZATION
      All.KetjuIntegrationTolerance = all.KetjuIntegrationTolerance;
      All.KetjuMaxStepCount = all.KetjuMaxStepCount;
#endif
#ifdef NUCLEAR_NETWORK
      All.NuclearBurningFloor_T = all.NuclearBurningFloor_T;
      All.NuclearBurningFloor_rho = all.NuclearBurningFloor_rho;
      All.NuclearNSE_T_threshold = all.NuclearNSE_T_threshold;
#endif
#ifdef TURB_DRIVING
      All.TurbDriving_Global_DtTurbUpdates = all.TurbDriving_Global_DtTurbUpdates;
#ifdef TURB_DRIVING_TARGET_SIGMA
      All.TurbDriving_TargetSigma_Radius = all.TurbDriving_TargetSigma_Radius;
      All.TurbDriving_TargetSigma_Kp = all.TurbDriving_TargetSigma_Kp;
      All.TurbDriving_TargetSigma_Ti = all.TurbDriving_TargetSigma_Ti;
#endif
#endif
#if defined(TURB_DRIVING) && defined(TURB_DRIVING_SPECTRUMGRID)
      All.TimeBetTurbSpectrum = all.TimeBetTurbSpectrum;
#endif
#if (defined(SINK_PARTICLES) || defined(GALSF_SUBGRID_WINDS)) && defined(FOF)
      All.TimeBetOnTheFlyFoF = all.TimeBetOnTheFlyFoF;
#endif
#if defined(GALSF) && defined(GALSF_SUBGRID_WINDS)
      All.WindFreeTravelDensFac = all.WindFreeTravelDensFac;
#endif
#if defined(SINK_PARTICLES) && defined(SINK_WIND_SPAWN) && defined(SINGLE_STAR_FB_WINDS)
      All.Cell_Spawn_Mass_ratio_MS = all.Cell_Spawn_Mass_ratio_MS;
#endif
#ifdef SINK_WIND_SPAWN_SET_BFIELD_POLTOR
      All.Sink_spawn_injectionradius = all.Sink_spawn_injectionradius;
#endif
#if defined(GRAIN_FLUID) && defined(GRAIN_FLUID_PROMOTION)
      All.GrainPromotion_DustGasRatioThresh = all.GrainPromotion_DustGasRatioThresh;
      All.GrainPromotion_MassThresh_cgs = all.GrainPromotion_MassThresh_cgs;
#endif
#ifdef CBE_INTEGRATOR
      All.CBEMassEffFloor = all.CBEMassEffFloor;
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_COLLISIONS)
      All.CBEGrainCrossSectionRenorm = all.CBEGrainCrossSectionRenorm;
      All.CBEGrainRestitution = all.CBEGrainRestitution;
#endif
#ifdef CHIMES
      All.ChimesThermEvolOn = all.ChimesThermEvolOn;
#endif

        /* allow softenings to be modified during the run */
        if(All.ComovingIntegrationOn)
        {
            All.SofteningGasMaxPhys = all.SofteningGasMaxPhys;
            All.SofteningHaloMaxPhys = all.SofteningHaloMaxPhys;
            All.SofteningDiskMaxPhys = all.SofteningDiskMaxPhys;
            All.SofteningBulgeMaxPhys = all.SofteningBulgeMaxPhys;
            All.SofteningStarsMaxPhys = all.SofteningStarsMaxPhys;
            All.SofteningBndryMaxPhys = all.SofteningBndryMaxPhys;
        }
        All.SofteningGas = all.SofteningGas;
        All.SofteningHalo = all.SofteningHalo;
        All.SofteningDisk = all.SofteningDisk;
        All.SofteningBulge = all.SofteningBulge;
        All.SofteningStars = all.SofteningStars;
        All.SofteningBndry = all.SofteningBndry;

        All.MaxKernelRadius = all.MaxKernelRadius;
        All.MaxRMSDisplacementFac = all.MaxRMSDisplacementFac;

        All.ErrTolForceAcc = all.ErrTolForceAcc;
        All.NumFilesPerSnapshot = all.NumFilesPerSnapshot;
        All.NumFilesWrittenInParallel = all.NumFilesWrittenInParallel;
        All.TreeRebuild_ActiveFraction = all.TreeRebuild_ActiveFraction;
        All.DomainBuild_ActiveFraction = all.DomainBuild_ActiveFraction;
#ifdef MHD_MODIFIED_GRADIENT
        All.ActiveFractionForMGSweep = all.ActiveFractionForMGSweep;
        All.Flag_SkipMGSolve = 0; /* first timestep always runs the MG global solve */
#endif
#ifdef TWO_TEMPERATURE_PLASMA
        All.TwoTemp_InitialTeOverTgas = all.TwoTemp_InitialTeOverTgas;
        All.TwoTemp_ShockElectronFraction = all.TwoTemp_ShockElectronFraction;
#endif

        All.OutputListOn = all.OutputListOn;
#ifdef SUBFIND_HBT
        hbt_restart_parameters(all.TimeBetOnTheFlySubfind);
#endif
        All.CourantFac = all.CourantFac;
        
        All.OutputListLength = all.OutputListLength;
        memcpy(All.OutputListTimes, all.OutputListTimes, sizeof(double) * All.OutputListLength);
        memcpy(All.OutputListFlag, all.OutputListFlag, sizeof(char) * All.OutputListLength);

#ifdef GALSF
        All.CritPhysDensity = all.CritPhysDensity;
        All.MaxSfrTimescale = all.MaxSfrTimescale;
        All.PhysDensThresh = all.PhysDensThresh; /* the code-unit threshold set_units_sfr() derives from CritPhysDensity */
#if defined(GALSF_RESOLVEDISM) && defined(GALSF_FB_MECHANICAL)
        All.MaxStellarTimestep = all.MaxStellarTimestep;
#endif
#ifdef GALSF_RESOLVEDISM_SF_CRITERION
        All.FacSfThreshMJ = all.FacSfThreshMJ;
        All.SFCooldownFreeFallFraction = all.SFCooldownFreeFallFraction;
#ifdef GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF
        All.nHcutoffSF = all.nHcutoffSF;
#endif
#endif
#endif
#ifdef SPHAV_CD10_VISCOSITY_SWITCH
        All.ArtBulkViscConst = all.ArtBulkViscConst;
        All.ViscosityAMin = all.ViscosityAMin;
        All.ViscosityAMax = all.ViscosityAMax;
#endif
#ifdef TURB_DIFFUSION
        All.TurbDiffusion_Coefficient = all.TurbDiffusion_Coefficient;
#endif
#ifdef SPHAV_ARTIFICIAL_CONDUCTIVITY
        All.ArtCondConstant = all.ArtCondConstant;
#endif
#if defined(MAGNETIC) && defined(SPH_TP12_ARTIFICIAL_RESISTIVITY)
        All.ArtMagDispConst = all.ArtMagDispConst;
#endif
#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
        All.DivBcleanParabolicSigma = all.DivBcleanParabolicSigma;
        All.DivBcleanHyperbolicSigma = all.DivBcleanHyperbolicSigma;
        /* FastestWaveSpeed/FastestWaveDecay are derived state, not parameters, and restart() has just
           restored them. They are recomputed only on a global timestep or when zero (find_timesteps), so
           zeroing them here forced an off-schedule recompute at the resume step, which off a global sync
           gives a different value than the resumed run was carrying and perturbs the Dedner damping rate
           of every cell. */
#endif
#ifdef SINK_PARTICLES
        All.SinkEddingtonFactor = all.SinkEddingtonFactor;
        All.SeedSinkMass = all.SeedSinkMass;
        All.SinkNgbFactor = all.SinkNgbFactor;
        All.SinkMaxAccretionRadius = all.SinkMaxAccretionRadius;
        All.SinkRadiativeEfficiency = all.SinkRadiativeEfficiency;
        All.SinkFeedbackFactor = all.SinkFeedbackFactor;
#if defined(SINK_SEED_FROM_FOF) || defined(SINK_SEED_FROM_LOCALGAS)
        All.SeedSinkMassSigma = all.SeedSinkMassSigma;
        All.SeedSinkMinRedshift = all.SeedSinkMinRedshift;
#ifdef SINK_SEED_FROM_LOCALGAS
        All.SeedSinkPerUnitMass = all.SeedSinkPerUnitMass;
#endif
#endif
#ifdef SINK_ALPHADISK_ACCRETION
        All.SeedReservoirMass = all.SeedReservoirMass;
#endif
#ifdef SINK_SEED_FROM_FOF
        All.MinFoFMassForNewSeed = all.MinFoFMassForNewSeed;
#endif
#if defined(SINK_WIND_KICK) || defined(SINK_WIND_SPAWN)
        All.Sink_accreted_fraction = all.Sink_accreted_fraction;
        All.Sink_outflow_velocity = all.Sink_outflow_velocity;
#endif
#if defined(SINGLE_STAR_FB_JETS)
        All.Sink_outflow_jetlaunchvelscaling = all.Sink_outflow_jetlaunchvelscaling;
#endif
#if defined(SINK_COSMIC_RAYS)
        All.Sink_CosmicRay_Injection_Efficiency = all.Sink_CosmicRay_Injection_Efficiency;
#endif
#ifdef SINK_WIND_SPAWN
        All.Sink_outflow_temperature = all.Sink_outflow_temperature;
        All.Sink_outflow_particlemass = all.Sink_outflow_particlemass; // dangeous to change this, as it is also part of the merger criterion!
#endif
#ifdef SINK_PHOTONMOMENTUM
        All.Sink_Rad_MomentumFactor = all.Sink_Rad_MomentumFactor;
#endif
#endif // sinks
#if defined(GALSF) && defined(GALSF_FB_FIRE_RT_LOCALRP)
        All.RP_Local_Momentum_Renormalization = all.RP_Local_Momentum_Renormalization;
#endif
#if defined(GALSF) && (defined(GALSF_FB_FIRE_RT_HIIHEATING) || defined(GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION))
        All.HIIRegion_fLum_Coupled = all.HIIRegion_fLum_Coupled;
#endif
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
        All.PhotoionMaxSearchRadius = all.PhotoionMaxSearchRadius; All.PhotoionMaxTimestep = all.PhotoionMaxTimestep;
#endif
#ifdef RT_LEBRON
        All.PhotonMomentum_Coupled_Fraction = all.PhotonMomentum_Coupled_Fraction;
#endif
#if defined(RT_LEBRON) && defined(GALSF_FB_FIRE_RT_LONGRANGE)
        All.PhotonMomentum_fUV = all.PhotonMomentum_fUV;
        All.PhotonMomentum_fOPT = all.PhotonMomentum_fOPT;
#endif
#if defined(GALSF) && defined(GALSF_FB_FIRE_STELLAREVOLUTION)
        All.SNe_Energy_Renormalization = all.SNe_Energy_Renormalization;
        All.StellarMassLoss_Rate_Renormalization = all.StellarMassLoss_Rate_Renormalization;
        All.StellarMassLoss_Energy_Renormalization = all.StellarMassLoss_Energy_Renormalization;
#endif
#ifdef COSMIC_RAY_FLUID
      All.CosmicRayDiffusionCoeff = all.CosmicRayDiffusionCoeff;
#endif
#if defined(GALSF) && defined(GALSF_FB_FIRE_AGE_TRACERS)
      All.AgeTracerRateNormalization = all.AgeTracerRateNormalization;
#ifdef GALSF_FB_FIRE_AGE_TRACERS_CUSTOM
      strcpy(All.AgeTracerListFilename, all.AgeTracerListFilename);
#else
      All.AgeTracerBinStart = all.AgeTracerBinStart;
      All.AgeTracerBinEnd = all.AgeTracerBinEnd;
#endif
#endif
#if defined(GALSF) && defined(GALSF_FB_FIRE_STELLAREVOLUTION) && (defined(COSMIC_RAY_FLUID) || defined(COSMIC_RAY_SUBGRID_LEBRON)) && defined(CR_DYNAMICAL_INJECTION_IN_SNE)
        All.CosmicRay_SNeFraction = all.CosmicRay_SNeFraction;
#endif

#ifdef GALSF_ISMDUSTCHEM_MODEL
        All.ISMDustChem_SNeIIDustScaling = all.ISMDustChem_SNeIIDustScaling;
        All.ISMDustChem_SNeIaDustScaling = all.ISMDustChem_SNeIaDustScaling;
        All.ISMDustChem_AGBDustScaling = all.ISMDustChem_AGBDustScaling;
        All.ISMDustChem_DustAccretionScaling = all.ISMDustChem_DustAccretionScaling;
        All.ISMDustChem_ThermalSputteringScaling = all.ISMDustChem_ThermalSputteringScaling;
        All.ISMDustChem_AccretionTcutoffScaling = all.ISMDustChem_AccretionTcutoffScaling;
        All.ISMDustChem_SNeGasClearedOfDustScaling = all.ISMDustChem_SNeGasClearedOfDustScaling;
#if defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
        All.ISMDustChem_SNeShatteringScaling = all.ISMDustChem_SNeShatteringScaling;
        All.ISMDustChem_SNeSputteringScaling = all.ISMDustChem_SNeSputteringScaling;
        All.ISMDustChem_ShatteringScaling = all.ISMDustChem_ShatteringScaling;
        All.ISMDustChem_CoagDensityEnhancementScaling = all.ISMDustChem_CoagDensityEnhancementScaling;
        All.ISMDustChem_VCoagScaling = all.ISMDustChem_VCoagScaling;
        All.ISMDustChem_CoagulationScaling = all.ISMDustChem_CoagulationScaling;
        All.ISMDustChem_GrainVelocityScaling = all.ISMDustChem_GrainVelocityScaling;
        All.ISMDustChem_PhotodestructionScaling = all.ISMDustChem_PhotodestructionScaling;
#endif
#endif

#ifdef GR_TABULATED_COSMOLOGY
      All.DarkEnergyConstantW = all.DarkEnergyConstantW;
#endif

      All.MaxNumNgbDeviation = all.MaxNumNgbDeviation;
#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
      /* Allow the tolerance over the number of neighbours to vary during the run:
        If it was initially set to a very strict value, convergence in ngb-iteration may at some point fail */
      All.AGS_MaxNumNgbDeviation = all.AGS_MaxNumNgbDeviation;
#endif

      if(All.ComovingIntegrationOn==0) {set_softenings();}

      strcpy(All.ResubmitCommand, all.ResubmitCommand);
      strcpy(All.OutputListFilename, all.OutputListFilename);
      strcpy(All.OutputDir, all.OutputDir);
      strcpy(All.RestartFile, all.RestartFile);
      /*
      strcpy(All.EnergyFile, all.EnergyFile);
      strcpy(All.InfoFile, all.InfoFile);
      strcpy(All.CpuFile, all.CpuFile);
      strcpy(All.TimingsFile, all.TimingsFile);
      strcpy(All.TimebinFile, all.TimebinFile);
      */
      strcpy(All.SnapshotFileBase, all.SnapshotFileBase);

#ifdef COOL_GRACKLE
      strcpy(All.GrackleDataFile, all.GrackleDataFile);
#endif
#ifdef NUCLEAR_NETWORK
      strcpy(All.NuclearNetworkDataFile, all.NuclearNetworkDataFile);
#endif

#if defined(EOS_TABULATED) && !defined(EOS_ANEOS)
        strcpy(All.EosTable, all.EosTable);
#endif
#ifdef EOS_ANEOS
        All.AneosNumMaterials = all.AneosNumMaterials;
        for(int aneos_k = 0; aneos_k < EOS_ANEOS_MAX_MATERIALS; aneos_k++)
            strcpy(All.AneosTableFiles[aneos_k], all.AneosTableFiles[aneos_k]);
#endif

      if(All.TimeMax != all.TimeMax) {readjust_timebase(All.TimeMax, all.TimeMax);}

      /* Everything a restart is allowed to take from the parameter file has now been taken.  Say
       * which of the rest the file asked for and did not get, since they were read and echoed on
       * the way in and would otherwise look as though they had been applied. */
      report_parameters_a_restart_cannot_change(&all);
    }

#ifdef GALSF_EFFECTIVE_EQS
  init_clouds();
#endif

  char contfname[DEFAULT_PATH_BUFFERSIZE_TOUSE];
  snprintf(contfname, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%scont", All.OutputDir);
  unlink(contfname);
#ifdef SUBFIND_HBT
  hbt_index_start();
#endif
  open_outputfiles();

#ifdef PMGRID
  long_range_init_regionsize();
#endif
  reconstruct_timebins();
  {   /* the first timesteps of a run come before its first sync point: start the lowest occupied bin from the particles as read */
      int lowest_occupied_bin = TIMEBINS; for(int n = 0; n < TIMEBINS; n++) {if(TimeBinCount[n] > 0) {lowest_occupied_bin = n; break;}}
      MPI_Allreduce(&lowest_occupied_bin, &LowestOccupiedTimeBinGlobal, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  }


#ifndef BOX_SHEARING
#if (NUMDIMS==2)
    int i;
    for(i = 0; i < NumPart; i++)
    {
#ifdef GENERAL_RELATIVITY
      P[i].Pos[2] = P[i].GravAccel[2] = 0; /* GR: the z-velocity is kept: it is part of the state, since it enters the Lorentz factor */
      if(P[i].Type == 0) {CellP[i].HydroAccel[2] = 0;}
#else
      P[i].Pos[2] = P[i].Vel[2] = P[i].GravAccel[2] = 0;
      if(P[i].Type == 0) {CellP[i].VelPred[2] = CellP[i].HydroAccel[2] = 0;}
#endif
    }
#endif
#endif

#if defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    single_star_SN_init_directions();
#endif
#ifdef RT_RAD_PRESSURE_OUTPUT
    {int i; for(i=0;i<NumPart;i++) {CellP[i].Rad_Accel = {};}}
#endif
#ifdef RADTRANSFER
#if defined(RT_EVOLVE_INTENSITIES)
    rt_init_intensity_directions();
#endif
#ifdef RT_CHEM_PHOTOION
    rt_get_sigma();
#endif
#endif
    
#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)
    rt_define_effective_frequencies_in_bands();
#endif
#ifdef RADTRANSFER
    rt_set_simple_inits(RestartFlag);
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
    for(int i=0;i<N_gas;i++) {
        for(int kf=0;kf<N_RT_FREQ_BINS;kf++) {
            double cbe_energy=0;
            for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) cbe_energy+=CellP[i].CBE_Rad_moments[kf][kb][0];
            if(cbe_energy==0 && CellP[i].Rad_E_gamma[kf]>0) {
                const double E=CellP[i].Rad_E_gamma[kf];
                for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++) CellP[i].CBE_Rad_moments[kf][kb][km]=CellP[i].CBE_Rad_moments_pred[kf][kb][km]=0;
                CellP[i].CBE_Rad_moments[kf][0][0]=CellP[i].CBE_Rad_moments_pred[kf][0][0]=E;
                CellP[i].CBE_Rad_moments[kf][0][4]=CellP[i].CBE_Rad_moments_pred[kf][0][4]=E/3;
                CellP[i].CBE_Rad_moments[kf][0][5]=CellP[i].CBE_Rad_moments_pred[kf][0][5]=E/3;
#ifdef RT_INFRARED
                if(kf==RT_FREQ_BIN_INFRARED) {
                    const double T=DMAX((double)CellP[i].Radiation_Temperature,MIN_REAL_NUMBER);
                    for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) CellP[i].CBE_Rad_IR_S[kb]=CellP[i].CBE_Rad_IR_S_pred[kb]=0;
                    CellP[i].CBE_Rad_IR_S[0]=CellP[i].CBE_Rad_IR_S_pred[0]=E/T;
                }
#endif
            }
        }
        cbe_rad_publish_bridge(i,P,CellP);
    }
#endif
#endif
#if defined(COOLING) && defined(EXTERNAL_CHEMISTRY_REPORTS_SPECIES)
    if(RestartFlag != 1) /* the external chemistry's species are in place now (from the IC file or snapshot, or CHIMES's equilibrium start): fill the cache the rest of the code reads from the cell. a restart restores it with the cells. this runs after rt_set_simple_inits, which resets the radiation chemistry's ionization states */
    {
        for(int ig = 0; ig < N_gas; ig++)
        {
#if defined(CHIMES)
            chimes_cache_solved_state(ig, CellP[ig].InternalEnergy, CellP);
#ifdef CHIMES_TURB_DIFF_IONS
            chimes_update_turbulent_abundances(ig, 1, P, CellP); /* the abundance-times-mass the turbulent ion diffusion carries */
#endif
#elif defined(COOL_GRACKLE)
            grackle_cache_species_state(ig);
#endif
        }
    }
#endif


  if(All.ComovingIntegrationOn) {init_drift_table();}
#if defined(GALSF_RESOLVEDISM_STELLAR_TABLES) && defined(GALSF_RESOLVEDISM) && defined(GALSF_FB_MECHANICAL)
  single_star_feedback_start(); /* stars past their death in the initial conditions; main() polls for its stop */
#endif

  if(RestartFlag == 2)
    { /* the snapshot we start from was written at an output time that its header time matches only to a few ulps.
         One ulp is ~256*TimeBegin/(TimeMax-TimeBegin) ticks of the 2^60-tick timeline, so a fixed skip of 100 ticks can
         pick that output time again and rewrite the starting state under the next number. Skip every output time
         within 4 ulps (relative 4*DBL_EPSILON) of TimeBegin instead, and never fewer than 100 ticks. */
        double ticks_tol = floor(4. * DBL_EPSILON * (All.ComovingIntegrationOn ? 1. : fabs(All.TimeBegin)) / All.Timebase_interval) + 1.;
        integertime ti_skip = 100;
        if(ticks_tol > (double)ti_skip) {ti_skip = (ticks_tol < (double)TIMEBASE) ? (integertime)ticks_tol : TIMEBASE;}
        All.Ti_nextoutput = find_next_outputtime(All.Ti_Current + ti_skip);
    }
  else if(RestartFlag == 1)
    {All.Ti_nextoutput = find_next_outputtime(All.Ti_Current + 1);}
  else
    {All.Ti_nextoutput = find_next_outputtime(All.Ti_Current);}

  All.TimeLastRestartFile = CPUThisRun;

  gizmo_gpu_sync_all();  /* re-sync All to GPU after ALL initialization (init, InitCool, rt_set_simple_inits, etc.).
                            The early sync at line 100 runs before init() sets All.SolarAbundances and other fields.
                            Without this re-sync, GPU TUs see stale All_dev with SolarAbundances[0]==0,
                            causing division-by-zero in gas_dust_heating_coeff on the first kick. */

}




/*! Computes conversion factors between internal code units and the cgs-system
 */
void set_units(void)
{
#ifdef GENERAL_RELATIVITY
  /* GR: geometric units, G = c = 1. The mass unit M_u is UnitMass_in_g (as usual divided by HubbleParam); the velocity unit is c and the
     length unit the gravitational radius G M_u/c^2 (time unit G M_u/c^3), so that every module working in cgs (cooling, radiation, tabulated
     equations of state) is consistent with the GR equations. UnitLength_in_cm, UnitVelocity_in_cm_per_s and GravityConstantInternal from the
     parameter file are overridden. */
  {
      const double M_u = UNIT_MASS_IN_CGS, L_par = UNIT_LENGTH_IN_CGS, V_par = UNIT_VEL_IN_CGS, G_par = All.G;
      All.UnitVelocity_in_cm_per_s = C_LIGHT_CGS;
      All.UnitLength_in_cm = GRAVITY_G_CGS * M_u / (C_LIGHT_CGS*C_LIGHT_CGS) * All.HubbleParam;
      All.G = 1;
      if(ThisTask == 0)
      {
          printf("\nGR: geometric units (G = c = 1) from the mass unit UnitMass_in_g = %g g = %g M_sun: length unit G M_u/c^2 = %g cm, time unit G M_u/c^3 = %g s\n",
                 M_u, M_u/SOLAR_MASS_CGS, UNIT_LENGTH_IN_CGS, UNIT_TIME_IN_CGS);
          if(fabs(L_par/UNIT_LENGTH_IN_CGS - 1) > 1e-6 || fabs(V_par/UNIT_VEL_IN_CGS - 1) > 1e-6 || (G_par > 0 && fabs(G_par - 1) > 1e-6))
          {printf("GR: WARNING: the parameter file sets UnitLength_in_cm = %g, UnitVelocity_in_cm_per_s = %g, GravityConstantInternal = %g: overridden by the geometric units above\n",
                  L_par*All.HubbleParam, V_par, G_par);}
      }
  }
#endif
  /* convert some physical input parameters to internal units */
  if(All.G <= 0) {All.G = GRAVITY_G_CGS * UNIT_MASS_IN_CGS / (UNIT_LENGTH_IN_CGS * UNIT_VEL_IN_CGS*UNIT_VEL_IN_CGS);}
#ifdef GR_TABULATED_COSMOLOGY_G
  All.Gini = All.G;
  All.G = All.Gini * dGfak(All.TimeBegin);
#endif
  All.Hubble_H0_CodeUnits = H0_CGS * UNIT_TIME_IN_CGS;
  if(ThisTask == 0)
    {
      printf("\nCode units to be used: make sure you check these are correct! \n");
      printf("  Hubble H0 (internal units) = %g \n", All.Hubble_H0_CodeUnits);
      printf("  Gravity G (internal units) = %g \n", All.G);
      printf("  unit Mass in g             = %g \n", UNIT_MASS_IN_CGS);
      printf("  unit Length in cm          = %g \n", UNIT_LENGTH_IN_CGS);
      printf("  unit Time in s             = %g \n", UNIT_TIME_IN_CGS);
      printf("  unit Velocity in cm/s      = %g \n", UNIT_VEL_IN_CGS);
      printf("  unit Energy in erg         = %g \n", UNIT_ENERGY_IN_CGS);
      printf("  unit Density in g/cm^3     = %g \n", UNIT_DENSITY_IN_CGS);
      printf("  unit Pressure in erg/cm^3  = %g \n", UNIT_PRESSURE_IN_CGS);
      printf("  unit Luminosity in erg/s   = %g \n", UNIT_LUM_IN_CGS);
      printf("  unit Flux in erg/s/cm^2    = %g \n", UNIT_FLUX_IN_CGS);
      printf("  unit B[internal] in gauss  = %g \n", UNIT_B_IN_GAUSS);
      printf("\n");
    }
    
#if !defined(SELFGRAVITY_OFF)
    if(ThisTask==0)
    {
        printf("\nThe chosen interaction and softening kernel function is =%d \n",(int)KERNEL_FUNCTION);
        printf("  Gravity will be exactly Newtonian beyond =%g times the given Plummer-equivalent softenings \n",(1./KERNEL_FAC_FROM_FORCESOFT_TO_PLUMMER));
        printf("\n");
    }
#endif

    double meanweight = 4.0 / (1 + 3 * HYDROGEN_MASSFRAC); /* assumes fully-atomic otherwise */
#ifdef COOL_LOW_TEMPERATURES
    meanweight = 1. / ( HYDROGEN_MASSFRAC*0.5 + (1-HYDROGEN_MASSFRAC)/4. + 1./(16.+12.)); /* assumes fully-molecular if low-temp cooling enabled */
#endif
    All.MinEgySpec = All.MinGasTemp / (meanweight * (GAMMA_DEFAULT-1) * U_TO_TEMP_UNITS);

#ifdef COOL_DISK_BETA
    All.BetaCool_u_irr = All.BetaCool_Tirr / (meanweight * (GAMMA_DEFAULT-1) * U_TO_TEMP_UNITS);
#endif
#if defined(GRAIN_FLUID) && defined(GRAIN_FLUID_PROMOTION)
    All.GrainPromotion_MassThresh = All.GrainPromotion_MassThresh_cgs / UNIT_MASS_IN_CGS;
#ifdef CHIMES
    if(ThisTask == 0) {printf("ERROR: GRAIN_FLUID_PROMOTION cannot be combined with CHIMES: a promoted cell has no CHIMES chemistry state.\n");}
    endrun(1156);
#endif
#endif
#ifdef COOL_PLANET_HEATING
    {
        double cgs_to_code_rate = UNIT_TIME_IN_CGS / UNIT_SPECEGY_IN_CGS;
        All.PlanetHeating_RadQ0  = All.PlanetHeating_RadQ0_cgs  * cgs_to_code_rate;
        All.PlanetHeating_RadTau = (All.PlanetHeating_RadTau_cgs > 0.0)
                                   ? All.PlanetHeating_RadTau_cgs / UNIT_TIME_IN_CGS : 0.0;
        All.PlanetHeating_AccQ0  = All.PlanetHeating_AccQ0_cgs  * cgs_to_code_rate;
    }
#endif


#if defined(GALSF)
  /* for historical reasons, we need to convert to "All.MaxSfrTimescale", defined as the SF timescale in code units at the critical physical
     density given above. use the dimensionless SfEffPerFreeFall (which has been read in) to calculate this. This must be done -BEFORE- calling set_units_sfr) */
#ifndef GALSF_EFFECTIVE_EQS
    All.MaxSfrTimescale = (1/All.MaxSfrTimescale) * sqrt(3.*M_PI / (32. * All.G * (All.CritPhysDensity / UNIT_DENSITY_IN_NHCGS)));
#endif
    set_units_sfr();
#endif


#ifdef DM_FUZZY
    /* For Schroedinger equation: this encodes the coefficient with the mass of the particle: units vel*L = hbar / particle_mass. This is the key variable used throughout */
    All.ScalarField_hbar_over_mass = 591569.0 / ((double)All.ScalarField_hbar_over_mass * UNIT_VEL_IN_CGS * UNIT_LENGTH_IN_CGS);
#endif


#ifdef DM_HEATING
    /* CGS → code unit conversions, and parameter sanity validation. The
     * heating rate is dE/dt/m_gas; dimensional analysis gives:
     *   <sigma v>/m_chi:  cm^3 s^-1 g^-1 → code (L^3/T/M):  × UNIT_MASS · UNIT_TIME / UNIT_LENGTH^3
     *   Gamma:            s^-1          → code (1/T):       × UNIT_TIME */
    {
        const double sv_factor = UNIT_MASS_IN_CGS * UNIT_TIME_IN_CGS
                               / (UNIT_LENGTH_IN_CGS * UNIT_LENGTH_IN_CGS * UNIT_LENGTH_IN_CGS);
        All.DM_AnnihilationSigmaV_over_mChi *= sv_factor;
        All.DM_DecayRate                    *= UNIT_TIME_IN_CGS;

        /* Validation: hard-abort on physically impossible inputs. */
        if(All.DM_AnnihilationSigmaV_over_mChi < 0) {
            if(ThisTask == 0) printf("ERROR: DM_AnnihilationSigmaV_over_mChi = %g < 0. Must be non-negative.\n", All.DM_AnnihilationSigmaV_over_mChi);
            endrun(91302);
        }
        if(All.DM_DecayRate < 0) {
            if(ThisTask == 0) printf("ERROR: DM_DecayRate = %g < 0. Must be non-negative.\n", All.DM_DecayRate);
            endrun(91302);
        }
        if(All.DM_AnnihilationHeatingFraction < 0 || All.DM_AnnihilationHeatingFraction > 1) {
            if(ThisTask == 0) printf("ERROR: DM_AnnihilationHeatingFraction = %g out of [0,1].\n", All.DM_AnnihilationHeatingFraction);
            endrun(91302);
        }
        if(All.DM_DecayHeatingFraction < 0 || All.DM_DecayHeatingFraction > 1) {
            if(ThisTask == 0) printf("ERROR: DM_DecayHeatingFraction = %g out of [0,1].\n", All.DM_DecayHeatingFraction);
            endrun(91302);
        }

        if(ThisTask == 0) {
            const int ann_on = (All.DM_AnnihilationSigmaV_over_mChi > 0) && (All.DM_AnnihilationHeatingFraction > 0);
            const int dec_on = (All.DM_DecayRate > 0) && (All.DM_DecayHeatingFraction > 0);
            if(!ann_on && !dec_on) {
                printf("DM_HEATING active but all rate parameters are zero — module is inert.\n"
                       "  Set DM_AnnihilationSigmaV_over_mChi (cm^3/s/g) + DM_AnnihilationHeatingFraction (~1) for annihilation,\n"
                       "  or DM_DecayRate (s^-1) + DM_DecayHeatingFraction (~1) for decay.\n");
            } else {
                printf("DM_HEATING: annihilation %s, decay %s.\n",
                       ann_on ? "ENABLED" : "off", dec_on ? "ENABLED" : "off");
            }
        }
    }
#endif


#if defined(CONDUCTION_SPITZER) || defined(VISCOSITY_BRAGINSKII)
    /* Note: Because we replace \nabla(T) in the conduction equation with \nabla(u), our conduction coefficient is not the usual kappa, but
     * rather kappa*(gamma-1)*mu/kB. We therefore need to multiply with another factor of (meanweight_ion / k_B * (gamma-1)) */
    double meanweight_ion =  4.0 / (8 - 5 * (1 - HYDROGEN_MASSFRAC)); /* mean weight in code units, assuming full ionization */
    double u_to_temp = meanweight_ion * (GAMMA_DEFAULT-1.) * U_TO_TEMP_UNITS; /* for full ionization, assume gas has a monatomic ideal eos gamma=5/3 */
    /* Kappa_Spitzer definition taken from Zakamska & Narayan 2003 ( ApJ 582:162-169, Eq. (5) ) */
    double coulomb_log = 37.8; // Sarazin value (recommendation from PIC calculations) //
    double coefficient = (1.84e-5/coulomb_log) * pow(u_to_temp,3.5) * ((UNIT_TIME_IN_CGS*UNIT_TIME_IN_CGS*UNIT_TIME_IN_CGS) / (UNIT_LENGTH_IN_CGS*UNIT_MASS_IN_CGS)); // ok, this multiplied by the specific energy (u_code)^(3/2) gives the diffusity of u_code, as needed (density term is included in said diffusivity)
#ifdef CONDUCTION_SPITZER
    All.ConductionCoeff *= coefficient;
#endif
#ifdef VISCOSITY_BRAGINSKII
    All.ShearViscosityCoeff *= coefficient * 0.636396*sqrt(ELECTRONMASS_CGS/(PROTONMASS_CGS*meanweight_ion)); // the viscosity coefficient eta is identical in these units up to the order-unity constant, and multiplied by sqrt[m_electron/m_ion] //
    All.BulkViscosityCoeff = 0; // no bulk viscosity in the Braginskii-Spitzer formulation //
#endif
    /* factor used for determining saturation */
    All.ElectronFreePathFactor = 8 * pow(3.0, 1.5) * pow((GAMMA_DEFAULT-1), 2) / pow(3 + 5 * HYDROGEN_MASSFRAC, 2)
        / (1 + HYDROGEN_MASSFRAC) / sqrt(M_PI) / coulomb_log * pow(PROTONMASS_CGS, 3) / pow(ELECTRONCHARGE_CGS, 4) / (UNIT_DENSITY_IN_CGS) * pow(UNIT_SPECEGY_IN_CGS, 2);

  /* If the above value is multiplied with u^2/rho in code units (with rho being the physical density), then
   * one gets the electron mean free path in centimeters. Since we want to compare this with another length
   * scale in code units, we now add an additional factor to convert back to code units. */
  All.ElectronFreePathFactor /= UNIT_LENGTH_IN_CGS;
#endif


}




/*!  This function opens various log-files that report on the status and performance of the simulation.
        On restart from restart-files, (start-option 1), the code will append to these files. */
#if defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
/* SN_details.txt is appended to, and closed again, by whichever task holds a star that explodes or collapses; that can happen as
   early as init() (a star in the initial conditions already past its lifetime). So task 0 creates it, with its header on a fresh
   start, before init() runs; opened later, in open_outputfiles(), it truncated the lines init() had written. */
void open_sn_details_log(void)
{
  if(ThisTask == 0)
  {
    char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE], prefix_char[100] = "###";
    mkdir(All.OutputDir, 02755);
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "SN_details.txt");
    FILE *FdSinkSNDetails = fopen(buf, (RestartFlag == 0) ? "w" : "a");
    if(!FdSinkSNDetails) {printf("error in opening file '%s'\n", buf); endrun(1);} /* no return: every rank reaches the barrier below */
    else {
    if(RestartFlag == 0) {
      fprintf(FdSinkSNDetails,"%s Sink Supernova/Explosion log-file [SINK_PARTICLES]. See User Guide for details. Columns represent: \n",prefix_char);
      fprintf(FdSinkSNDetails,"%s   (1) Simulation time [code units] \n",prefix_char);
      fprintf(FdSinkSNDetails,"%s   (2) Sink ID to explode/implode \n",prefix_char);
      fprintf(FdSinkSNDetails,"%s   (3) Sink mass [code units] \n",prefix_char);
      fprintf(FdSinkSNDetails,"%s   (4,5,6) Sink x,y,z position [code units] \n",prefix_char);
      fprintf(FdSinkSNDetails,"%s   (7,8,9) Sink x,y,z velocity [code units] \n",prefix_char);
    }
    fclose(FdSinkSNDetails);
    }
  }
  MPI_Barrier(MPI_COMM_WORLD);
}
#endif

void open_outputfiles(void)
{
  char mode[2], buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];
  if(RestartFlag == 0) {strcpy(mode, "w");} else {strcpy(mode, "a");}
  if(ThisTask == 0) {mkdir(All.OutputDir, 02755);}
  MPI_Barrier(MPI_COMM_WORLD);
  char prefix_char[100] = "###";

#ifdef SINK_PARTICLES /* Note: This is done by everyone [all tasks can write to these log-files], even if it might be empty */
  if(ThisTask == 0) {snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%ssink_details", All.OutputDir); mkdir(buf, 02755);}
  MPI_Barrier(MPI_COMM_WORLD);
#if defined(OUTPUT_ADDITIONAL_RUNINFO) || defined(SINK_OUTPUT_MOREINFO)
  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%ssink_details/sink_details_%d.txt", All.OutputDir, ThisTask);
  if(!(FdSinksDetails = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
#endif
#ifdef OUTPUT_SINK_ACCRETION_HIST
  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%ssink_details/sink_swallow_%d.txt", All.OutputDir, ThisTask);
  if(!(FdSinkSwallowDetails = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
  else if(RestartFlag == 0 && ThisTask == 0) {
      fprintf(FdSinkSwallowDetails,"%s Logfiles [1 per MPI task] for sink-gas capture/swallow events. See User Guide for details. Columns represent: \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (1) Simulation time [code units] \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (2,3,4) Particle ID, child ID number, ID generation number of primary (sink) \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (5) Particle mass of primary (sink) [code units] \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (6,7,8) Coordinate (x,y,z) position of primary (sink) [code units] \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (9,10,11) Particle ID, child ID number, ID generation number of secondary \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (12) Initial (pre-swallow) particle mass of secondary [code units] \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (13,14,15) Coordinate (x,y,z) position of secondary, relative to primary (Pos[sec]-Pos[prim]) [code units] \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (16,17,18) Velocity (x,y,z) difference of secondary, relative to primary (Vel[sec]-Vel[prim]) [code units] \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (19) Specific internal energy of secondary gas [code units] \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (20,21,22) Magnetic field of secondary gas [code units] \n",prefix_char);
      fprintf(FdSinkSwallowDetails,"%s   (23) Density of secondary gas [code units] \n",prefix_char);
  }
#endif
#ifdef OUTPUT_SINK_FORMATION_PROPS
  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%ssink_details/sink_formation_%d.txt", All.OutputDir, ThisTask);
  if(!(FdSinkFormationDetails = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
  else if(RestartFlag == 0 && ThisTask == 0) {
      fprintf(FdSinkFormationDetails,"%s Logfiles [1 per MPI task] for sink-formation events. See User Guide for details. Columns represent: \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (1) Simulation time [code units] \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (2) Particle ID becoming a sink \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (3) Mass [code units] \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (4,5,6) x,y,z Coordinates [code units] \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (7,8,9) x,y,z Velocity [code units] \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (10,11,12) x,y,z Magnetic field [code units] \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (13) Specific internal energy [code units] \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (14) Density [physical code units] \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (15) Effective sound Speed [code units] \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (16) Cell linear size [physical code units] \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (17) Column density [physical code units of mass/area] integrated to infinity \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (18) Turbulent velocity variance dv*dv [physical code units] from deviatoric shear tensor \n",prefix_char);
      fprintf(FdSinkFormationDetails,"%s   (19) Minimum distance to nearest (other) sink [code units] \n",prefix_char);
  }
#endif
#ifdef SINK_OUTPUT_MOREINFO
  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%ssink_details/sink_mergers_%d.txt", All.OutputDir, ThisTask);
  if(!(FdSinkMergerDetails = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
  else if(RestartFlag == 0 && ThisTask == 0) {
      fprintf(FdSinkMergerDetails,"%s Logfiles [1 per MPI task] for sink merger events. See User Guide for details. Columns represent: \n",prefix_char);
      fprintf(FdSinkMergerDetails,"%s   (1) Simulation time [code units] \n",prefix_char);
      fprintf(FdSinkMergerDetails,"%s   (2,3,4) Particle ID, child ID number, ID generation number of primary \n",prefix_char);
      fprintf(FdSinkMergerDetails,"%s   (5) Sink mass of primary [code units] \n",prefix_char);
      fprintf(FdSinkMergerDetails,"%s   (6,7,8) Coordinate (x,y,z) position of primary (sink) [code units] \n",prefix_char);
      fprintf(FdSinkMergerDetails,"%s   (9,10,11) Particle ID, child ID number, ID generation number of secondary \n",prefix_char);
      fprintf(FdSinkMergerDetails,"%s   (12) Sink mass of secondary [code units] \n",prefix_char);
      fprintf(FdSinkMergerDetails,"%s   (13,14,15) Coordinate (x,y,z) position of secondary [code units] \n",prefix_char);
  }
#ifdef SINK_WIND_KICK
  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%ssink_details/sink_winds_%d.txt", All.OutputDir, ThisTask);
  if(!(FdSinkWindDetails = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
  else if(RestartFlag == 0 && ThisTask == 0) {
      fprintf(FdSinkWindDetails,"%s Logfiles [1 per MPI task] for sink wind-kick [SINK_WIND_KICK] events. See User Guide for details. Columns represent: \n",prefix_char);
      fprintf(FdSinkWindDetails,"%s   (1) Simulation time [code units] \n",prefix_char);
      fprintf(FdSinkWindDetails,"%s   (2) Particle ID of kicked (gas) element \n",prefix_char);
      fprintf(FdSinkWindDetails,"%s   (3) Mass of kicked element [code units] \n",prefix_char);
      fprintf(FdSinkWindDetails,"%s   (4,5,6) Coordinate (x,y,z) position of kicked element [code units] \n",prefix_char);
      fprintf(FdSinkWindDetails,"%s   (7,8,9) Velocity (x,y,z) of kicked element [code units] \n",prefix_char);
      fprintf(FdSinkWindDetails,"%s   (10,11,12) Directional unit vector (x,y,z) of kick \n",prefix_char);
      fprintf(FdSinkWindDetails,"%s   (13,14,15) Coordinate (x,y,z) position of secondary [code units] \n",prefix_char);
      fprintf(FdSinkWindDetails,"%s   (16) ID of kicking sink \n",prefix_char);
      fprintf(FdSinkWindDetails,"%s   (17,18,19) Coordinate (x,y,z) position of kicking sink [code units] \n",prefix_char);
  }
#endif
#endif // output-more-info if
#endif // SINK_PARTICLES if

    if(ThisTask != 0) {return;}	/* only the root processors writes to the log files listed below */

    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "cpu.txt");
    if(!(FdCPU = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}

#ifdef OUTPUT_ADDITIONAL_RUNINFO
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "timebin.txt");
    if(!(FdTimebin = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "info.txt");
    if(!(FdInfo = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "energy.txt");
    if(!(FdEnergy = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
#if defined(CBE_INTEGRATOR) && (defined(OUTPUT_ADDITIONAL_RUNINFO) || defined(CBE_INTEGRATOR_OUTPUT_MOREINFO))
    /* CBE per-output-interval diagnostic counters log. Counters populated by Wave-CBE ; columns
     * documented in the header line written below. Separate file rather
     * than tagged lines in energy.txt to keep energy.txt fixed-column. */
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "cbe_diagnostics.txt");
    if(!(FdCbeDiagnostics = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
    else if(RestartFlag == 0 && ThisTask == 0) {
        fprintf(FdCbeDiagnostics, "%s CBE per-output-interval diagnostic counters. One line per energy_statistics() emit. Columns:\n", prefix_char);
        fprintf(FdCbeDiagnostics, "%s   (1) Simulation time [code units]\n", prefix_char);
        fprintf(FdCbeDiagnostics, "%s   (2) max |sum_basis F_m * A| over pair evaluations \n", prefix_char);
        fprintf(FdCbeDiagnostics, "%s   (3) sum |sum_basis F_m * A| over pair evaluations; note each geometric face contributes once per active-side evaluation, so cosmology runs see ~2x the unique-face count\n", prefix_char);
        fprintf(FdCbeDiagnostics, "%s   (4) root-find bracket-widening failure count\n", prefix_char);
        fprintf(FdCbeDiagnostics, "%s   (5) Q-face rho-clamp count\n", prefix_char);
        fprintf(FdCbeDiagnostics, "%s   (6) Q-face Sxx-clamp count\n", prefix_char);
        fprintf(FdCbeDiagnostics, "%s   (7) sum |dP| from repair\n", prefix_char);
        fprintf(FdCbeDiagnostics, "%s   (8) sum |dT| from repair\n", prefix_char);
#if defined(CBE_INTEGRATOR_WITHGRADIENTS)
        fprintf(FdCbeDiagnostics, "%s   (9) cbe_grad_nonfinite_count: non-finite grad.dp events in CBE flux reconstruction\n", prefix_char);
        fprintf(FdCbeDiagnostics, "%s   (10) cbe_pairing_free_slot_count: free-slot fallback row transforms during flux pairing\n", prefix_char);
#else
        fprintf(FdCbeDiagnostics, "%s   (9) cbe_pairing_free_slot_count: free-slot fallback row transforms during flux pairing\n", prefix_char);
#endif
    }
#endif
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "timings.txt");
    if(!(FdTimings = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}

    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "balance.txt");
    if(!(FdBalance = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1); return;}
    fprintf(FdBalance, "\n");
    /* Each bucket below paints two characters into the map: work share / imbalance share.
       Buckets with no charge site are never painted and are marked with the sentinel. */
    fprintf(FdBalance, "unused slot    = '_' (no writer; never appears in the map)\n");
    fprintf(FdBalance, "a character may be reused by a second bucket: the map is painted in the\n");
    fprintf(FdBalance, "order listed here, each bucket contiguous, so position separates the two.\n");
    fprintf(FdBalance, "Treewalk1      = '%c' / '%c'\n", CPU_Symbol[CPU_TREEWALK1], CPU_SymbolImbalance[CPU_TREEWALK1]);
    fprintf(FdBalance, "Treewait2      = '%c' / '%c'\n", CPU_Symbol[CPU_TREEWAIT2], CPU_SymbolImbalance[CPU_TREEWAIT2]);
    fprintf(FdBalance, "Treebuild      = '%c' / '%c'\n", CPU_Symbol[CPU_TREEBUILD], CPU_SymbolImbalance[CPU_TREEBUILD]);
    fprintf(FdBalance, "Treehmaxupdate = '%c' / '%c'\n", CPU_Symbol[CPU_TREEHMAXUPDATE], CPU_SymbolImbalance[CPU_TREEHMAXUPDATE]);
    fprintf(FdBalance, "Treemisc =       '%c' / '%c'\n", CPU_Symbol[CPU_TREEMISC], CPU_SymbolImbalance[CPU_TREEMISC]);
    fprintf(FdBalance, "Domain decomp  = '%c' / '%c'\n", CPU_Symbol[CPU_DOMAIN], CPU_SymbolImbalance[CPU_DOMAIN]);
    fprintf(FdBalance, "Peano-Hilbert  = '%c' / '%c'\n", CPU_Symbol[CPU_PEANO], CPU_SymbolImbalance[CPU_PEANO]);
    fprintf(FdBalance, "Density compute= '%c' / '%c'\n", CPU_Symbol[CPU_DENSCOMPUTE], CPU_SymbolImbalance[CPU_DENSCOMPUTE]);
    fprintf(FdBalance, "Gradients      = '%c' / '%c'\n", CPU_Symbol[CPU_DENSWAIT], CPU_SymbolImbalance[CPU_DENSWAIT]);
    fprintf(FdBalance, "Density misc   = '%c' / '%c'\n", CPU_Symbol[CPU_DENSMISC], CPU_SymbolImbalance[CPU_DENSMISC]);
    fprintf(FdBalance, "Ghost import   = '%c' / '%c'\n", CPU_Symbol[CPU_GHOSTIMPORT], CPU_SymbolImbalance[CPU_GHOSTIMPORT]);
    fprintf(FdBalance, "Ghost imp corr = '%c' / '%c'\n", CPU_Symbol[CPU_GHOSTIMPORT_SYMM], CPU_SymbolImbalance[CPU_GHOSTIMPORT_SYMM]);
    fprintf(FdBalance, "Hydro compute  = '%c' / '%c'\n", CPU_Symbol[CPU_HYDCOMPUTE], CPU_SymbolImbalance[CPU_HYDCOMPUTE]);
    fprintf(FdBalance, "Drifts         = '%c' / '%c'\n", CPU_Symbol[CPU_DRIFT], CPU_SymbolImbalance[CPU_DRIFT]);
    fprintf(FdBalance, "Kicks          = '%c' / '%c'\n", CPU_Symbol[CPU_KICKS], CPU_SymbolImbalance[CPU_KICKS]);
    fprintf(FdBalance, "Log & stats    = '%c' / '%c'\n", CPU_Symbol[CPU_LOGMSG], CPU_SymbolImbalance[CPU_LOGMSG]);
    fprintf(FdBalance, "Find-timesteps = '%c' / '%c'\n", CPU_Symbol[CPU_FIND_TIMESTEPS], CPU_SymbolImbalance[CPU_FIND_TIMESTEPS]);
    fprintf(FdBalance, "PM-gravity     = '%c' / '%c'\n", CPU_Symbol[CPU_MESH], CPU_SymbolImbalance[CPU_MESH]);
    fprintf(FdBalance, "Snapshot dump  = '%c' / '%c'\n", CPU_Symbol[CPU_SNAPSHOT], CPU_SymbolImbalance[CPU_SNAPSHOT]);
    fprintf(FdBalance, "Sink           = '%c' / '%c'\n", CPU_Symbol[CPU_SINKS], CPU_SymbolImbalance[CPU_SINKS]);
    fprintf(FdBalance, "Cooling & SFR  = '%c' / '%c'\n", CPU_Symbol[CPU_COOLINGSFR], CPU_SymbolImbalance[CPU_COOLINGSFR]);
    fprintf(FdBalance, "Coolimbal check= '%c' / '%c'\n", CPU_Symbol[CPU_COOLSFRIMBAL], CPU_SymbolImbalance[CPU_COOLSFRIMBAL]);
    fprintf(FdBalance, "FoF & subfind  = '%c' / '%c'\n", CPU_Symbol[CPU_FOF], CPU_SymbolImbalance[CPU_FOF]);
    fprintf(FdBalance, "Grain/PIC part = '%c' / '%c'\n", CPU_Symbol[CPU_DRAGFORCE], CPU_SymbolImbalance[CPU_DRAGFORCE]);
    fprintf(FdBalance, "Mech/Thermal FB= '%c' / '%c'\n", CPU_Symbol[CPU_SNIIHEATING], CPU_SymbolImbalance[CPU_SNIIHEATING]);
#if defined(GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION)
    fprintf(FdBalance, "Photoion fronts= '%c' / '%c'\n", CPU_Symbol[CPU_PHOTOION_PER_DIRECTION], CPU_SymbolImbalance[CPU_PHOTOION_PER_DIRECTION]);
#else
    fprintf(FdBalance, "HII-module     = '%c' / '%c'\n", CPU_Symbol[CPU_HIIHEATING], CPU_SymbolImbalance[CPU_HIIHEATING]);
#endif
#if defined(GALSF_RESOLVEDISM_RADPRESSURE)
    fprintf(FdBalance, "Stella radp    = '%c' / '%c'\n", CPU_Symbol[CPU_STELLA_RADPRESSURE], CPU_SymbolImbalance[CPU_STELLA_RADPRESSURE]);
#else
    fprintf(FdBalance, "Local wind kick= '%c' / '%c'\n", CPU_Symbol[CPU_LOCALWIND], CPU_SymbolImbalance[CPU_LOCALWIND]);
#endif
    fprintf(FdBalance, "RHD-nonfluxops = '%c' / '%c'\n", CPU_Symbol[CPU_RTNONFLUXOPS], CPU_SymbolImbalance[CPU_RTNONFLUXOPS]);
    fprintf(FdBalance, "Transport-topo = '%c' / '%c'\n", CPU_Symbol[CPU_TRANSPORT_TOPO], CPU_SymbolImbalance[CPU_TRANSPORT_TOPO]);
    fprintf(FdBalance, "Transport-ghost= '%c' / '%c'\n", CPU_Symbol[CPU_TRANSPORT_GHOST], CPU_SymbolImbalance[CPU_TRANSPORT_GHOST]);
    fprintf(FdBalance, "Transport-flx1 = '%c' / '%c'\n", CPU_Symbol[CPU_TRANSPORT_FLUX1], CPU_SymbolImbalance[CPU_TRANSPORT_FLUX1]);
    fprintf(FdBalance, "Transport-flxN = '%c' / '%c'\n", CPU_Symbol[CPU_TRANSPORT_FLUXN], CPU_SymbolImbalance[CPU_TRANSPORT_FLUXN]);
    fprintf(FdBalance, "Transport-sync = '%c' / '%c'\n", CPU_Symbol[CPU_TRANSPORT_SYNC], CPU_SymbolImbalance[CPU_TRANSPORT_SYNC]);
    fprintf(FdBalance, "Transport-kick = '%c' / '%c'\n", CPU_Symbol[CPU_TRANSPORT_KICK], CPU_SymbolImbalance[CPU_TRANSPORT_KICK]);
    fprintf(FdBalance, "AGS-nongas-comp= '%c' / '%c'\n", CPU_Symbol[CPU_AGSDENSCOMPUTE], CPU_SymbolImbalance[CPU_AGSDENSCOMPUTE]);
    fprintf(FdBalance, "AGS-imbal      = '%c' / '%c'\n", CPU_Symbol[CPU_AGSDENSWAIT], CPU_SymbolImbalance[CPU_AGSDENSWAIT]);
    fprintf(FdBalance, "AGS-comm       = '%c' / '%c'\n", CPU_Symbol[CPU_AGSDENSCOMM], CPU_SymbolImbalance[CPU_AGSDENSCOMM]);
    fprintf(FdBalance, "AGS-misc       = '%c' / '%c'\n", CPU_Symbol[CPU_AGSDENSMISC], CPU_SymbolImbalance[CPU_AGSDENSMISC]);
    fprintf(FdBalance, "DynDiffusn-comp= '%c' / '%c'\n", CPU_Symbol[CPU_DYNDIFFCOMPUTE], CPU_SymbolImbalance[CPU_DYNDIFFCOMPUTE]);
    fprintf(FdBalance, "DynDiffusn-misc= '%c' / '%c'\n", CPU_Symbol[CPU_DYNDIFFMISC], CPU_SymbolImbalance[CPU_DYNDIFFMISC]);
    fprintf(FdBalance, "MultiDiff-comp = '%c' / '%c'\n", CPU_Symbol[CPU_IMPROVDIFFCOMPUTE], CPU_SymbolImbalance[CPU_IMPROVDIFFCOMPUTE]);
    fprintf(FdBalance, "Miscellaneous  = '%c' / '%c'\n", CPU_Symbol[CPU_MISC], CPU_SymbolImbalance[CPU_MISC]);
    /* Neighbor-loop engine and sink sub-phase buckets. */
    fprintf(FdBalance, "Ngb-list build = '%c' / '%c'\n", CPU_Symbol[CPU_NGB_BUILD],     CPU_SymbolImbalance[CPU_NGB_BUILD]);
    fprintf(FdBalance, "Pair kernel    = '%c' / '%c'\n", CPU_Symbol[CPU_PAIR_KERNEL],        CPU_SymbolImbalance[CPU_PAIR_KERNEL]);
    fprintf(FdBalance, "Sink env       = '%c' / '%c'\n", CPU_Symbol[CPU_SINK_ENV],          CPU_SymbolImbalance[CPU_SINK_ENV]);
    fprintf(FdBalance, "Sink feed/swk  = '%c' / '%c'\n", CPU_Symbol[CPU_SINK_FEEDSWK],      CPU_SymbolImbalance[CPU_SINK_FEEDSWK]);
    fprintf(FdBalance, "Sidx refresh   = '%c' / '%c'\n", CPU_Symbol[CPU_SIDX_REFRESH],      CPU_SymbolImbalance[CPU_SIDX_REFRESH]);
    fprintf(FdBalance, "Tree update    = '%c' / '%c'\n", CPU_Symbol[CPU_FORCE_UPDATE_TREE], CPU_SymbolImbalance[CPU_FORCE_UPDATE_TREE]);
    fprintf(FdBalance, "\n");
#endif

#ifdef GALSF
  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "sfr.txt");
  if(!(FdSfr = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
  else if(RestartFlag == 0) {
      fprintf(FdSfr,"%s Star formation log-file [GALSF]. See User Guide for details. Columns represent: \n",prefix_char);
      fprintf(FdSfr,"%s   (1) Simulation time [code units] \n",prefix_char);
      fprintf(FdSfr,"%s   (2) Expectation value of stellar mass formed this timestep [code units] \n",prefix_char);
      fprintf(FdSfr,"%s   (3) Total star formation rate [SFR] summed over gas cells [code units] \n",prefix_char);
      fprintf(FdSfr,"%s   (4) Discretized mass formed / timestep, in solar masses per year \n",prefix_char);
      fprintf(FdSfr,"%s   (5) Total mass actually formed this timestep [code units] \n",prefix_char);
  }
#endif

#ifdef GALSF_FB_FIRE_RT_LOCALRP
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "MomWinds.txt");
    if(!(FdMomWinds = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
    else if(RestartFlag == 0) {
        fprintf(FdMomWinds,"%s Local Photon-momentum model log-file [GALSF_FB_FIRE_RT_LOCALRP]. See User Guide for details. Columns represent: \n",prefix_char);
        fprintf(FdMomWinds,"%s   (1) Simulation time [code units] \n",prefix_char);
        fprintf(FdMomWinds,"%s   (2) Number of star particles checked against the emission criterion this timestep \n",prefix_char);
        fprintf(FdMomWinds,"%s   (3) Number of those actually emitting, after the stochastic pre-check \n",prefix_char);
        fprintf(FdMomWinds,"%s   (4) Number of cells affected by short-range radiation pressure \n",prefix_char);
        fprintf(FdMomWinds,"%s   (5) Mean radius searched around each emitting star [code units] \n",prefix_char);
        fprintf(FdMomWinds,"%s   (6) Total photon momentum (L/c x dt) for which this is being calculated (code units) in timestep \n",prefix_char);
        fprintf(FdMomWinds,"%s   (7) Total momentum actually coupled to gas [code units] \n",prefix_char);
        fprintf(FdMomWinds,"%s   (8) Average velocity of the discretized kicks assigned to gas cells from photon momentum \n",prefix_char);
        fprintf(FdMomWinds,"%s   (9) Mean infrared multiple-scattering boost PER COUPLED CELL: for each cell, the infrared kick it was offered against the bare single-scattering momentum per unit mass, averaged over cells and weighted by the momentum each one received. This is a per-cell mean and not the total boost to the coupled momentum in column (7); the momentum weighting pulls it toward the cells nearest the source, so it runs well above the median cell \n",prefix_char);
    }
#endif

#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "HIIheating.txt");
    if(!(FdHIIHeating = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
    else if(RestartFlag == 0) {
        fprintf(FdHIIHeating,"%s Cells ionised by single stars, per direction [GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION], one row per step with sources. Columns represent: \n",prefix_char);
        fprintf(FdHIIHeating,"%s   (1) time [code] (2) ionising stars (3) their photon rate [1/s] (4) ionised cells (5) their mass [Msun] (6) their mass-weighted distance from their star [physical kpc] \n",prefix_char);
        fprintf(FdHIIHeating,"%s   (7) recombination rate of the ionised cells / photon rate (8, 9) smallest and largest such ratio of a single star (10) search passes \n",prefix_char);
    }
#endif

#ifdef GALSF_FB_FIRE_RT_HIIHEATING
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "HIIheating.txt");
    if(!(FdHIIHeating = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
    else if(RestartFlag == 0) {
        fprintf(FdHIIHeating,"%s Stochastic HII region model log-file [GALSF_FB_FIRE_RT_HIIHEATING]. See User Guide for details. Columns represent: \n",prefix_char);
        fprintf(FdHIIHeating,"%s   (1) Simulation time [code units] \n",prefix_char);
        fprintf(FdHIIHeating,"%s   (2) Number of sources emitting ionizing photons (very young stars active that timestep) \n",prefix_char);
        fprintf(FdHIIHeating,"%s   (3) Total ionizing photon emission in photons/s \n",prefix_char);
        fprintf(FdHIIHeating,"%s   (4) Total number of gas cells ionized (all or in part) by those stars this timestep \n",prefix_char);
        fprintf(FdHIIHeating,"%s   (5) Total gas mass (in solar) ionized this timestep \n",prefix_char);
        fprintf(FdHIIHeating,"%s   (6) Average size of the HII regions being created (distance from source to ionized gas element, in code units) \n",prefix_char);
    }
#endif

#ifdef GALSF_FB_MECHANICAL
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "MechFeedbackEvents.txt");
    if(!(FdSNeFBLogFile = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
    else if(RestartFlag == 0) {
        fprintf(FdSNeFBLogFile,"%s Mechanical feedback log-file [GALSF_FB_MECHANICAL]. See User Guide for details. Columns represent: \n",prefix_char);
        fprintf(FdSNeFBLogFile,"%s   (1) Simulation time [code units] \n",prefix_char);
        fprintf(FdSNeFBLogFile,"%s   (2) Number of active particles which could (potentially) have mechanical injection events \n",prefix_char);
        fprintf(FdSNeFBLogFile,"%s   (3) Number of particles with at least one such event this timestep \n",prefix_char);
        fprintf(FdSNeFBLogFile,"%s   (4) Total number of injection events (one particle can have multiple, and different types) \n",prefix_char);
        fprintf(FdSNeFBLogFile,"%s   (5) Integral of the rate functions over timestep: number should (on average) reflect this \n",prefix_char);
        fprintf(FdSNeFBLogFile,"%s   (6) Mean timestep of active particles [code units] \n",prefix_char);
        fprintf(FdSNeFBLogFile,"%s   (7) Mean event rates of active particles [code units] \n",prefix_char);
    }
#if defined(GALSF_RESOLVEDISM_STELLAR_TABLES) && defined(GALSF_RESOLVEDISM)
    single_star_events_open();
#endif
#endif

#if defined(RT_CHEM_PHOTOION) && defined(OUTPUT_ADDITIONAL_RUNINFO)
  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "rt_photoion_chem.txt");
  if(!(FdPhotoIonChemStats = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
#endif


#ifdef SINK_PARTICLES
  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "sinks.txt");
  if(!(FdSinks = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
  else if(RestartFlag == 0) {
      fprintf(FdSinks,"%s Sink particle log-file [SINK_PARTICLES]. See User Guide for details. Columns represent: \n",prefix_char);
      fprintf(FdSinks,"%s   (1) Simulation time [code units] \n",prefix_char);
      fprintf(FdSinks,"%s   (2) Number of sink particles in the simulation \n",prefix_char);
      fprintf(FdSinks,"%s   (3) Total mass [code units] of the sinks (using the sink central mass, not particle/reservoir masses) \n",prefix_char);
      fprintf(FdSinks,"%s   (4) Total sink accretion rate [code units] (using sink central Mdot) \n",prefix_char);
      fprintf(FdSinks,"%s   (5) Total sink accretion rate in solar masses per year \n",prefix_char);
      fprintf(FdSinks,"%s   (6) Total sink particle dynamical mass in simulation [code units] \n",prefix_char);
      fprintf(FdSinks,"%s   (7) Mean Eddington ratio of accretion onto all sinks \n",prefix_char);
  }
#endif

#if defined(TURB_DRIVING) && defined(OUTPUT_ADDITIONAL_RUNINFO)
  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "turb.txt");
  if(!(FdTurb = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
  else if(RestartFlag == 0) {
      fprintf(FdTurb,"%s Turbulent driving log [TURB_DRIVING]. See User Guide for details. Columns represent: \n",prefix_char);
      fprintf(FdTurb,"%s   (1) Simulation time [code units] \n",prefix_char);
      fprintf(FdTurb,"%s   (2) Energy-weighted rms Mach number in the simulation \n",prefix_char);
      fprintf(FdTurb,"%s   (3) Mean specific total thermal plus kinetic energy [code units] \n",prefix_char);
      fprintf(FdTurb,"%s   (4) Mean specific kinetic energy injection rate per unit mass [code units] \n",prefix_char);
      fprintf(FdTurb,"%s   (5) Mean specific dissipated energy rate per unit mass [code units] \n",prefix_char);
      fprintf(FdTurb,"%s   (6) Integrated kinetic energy injection per unit mass [code units] \n",prefix_char);
      fprintf(FdTurb,"%s   (7) Integrated dissipated energy per unit mass [code units] \n",prefix_char);
  }
#endif

#if defined(GR_TABULATED_COSMOLOGY) && defined(OUTPUT_ADDITIONAL_RUNINFO)
  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "darkenergy.txt");
  if(!(FdDE = fopen(buf, mode))) {printf("error in opening file '%s'\n", buf); endrun(1);}
  else if(RestartFlag == 0)
  {
	  fprintf(FdDE, "nstep time H(a) ");
#ifndef GR_TABULATED_COSMOLOGY_W
	  fprintf(FdDE, "w0 Omega_L ");
#else
	  fprintf(FdDE, "w(a) Omega_L ");
#endif
#ifdef GR_TABULATED_COSMOLOGY_G
	  fprintf(FdDE, "dH dG ");
#endif
      fprintf(FdDE, "\n"); fflush(FdDE);
  }
#endif

}






/* What the parameter file actually set, recorded as it is read.  Resuming from a restart file takes
 * most of All from that file, so a parameter that is not one of the few copied back above is read,
 * echoed, and then quietly replaced -- which reads exactly like it took effect.  Keeping the field's
 * position rather than its name lets one loop report every such parameter without a line of code per
 * parameter.  Only fields inside All are kept: a handful of parameters point elsewhere, and those
 * are not what a restart file overwrites. */
#define PARAMETERS_FROM_FILE_MAX 300
static struct { char name[64]; size_t offset; int kind; } ParametersFromFile[PARAMETERS_FROM_FILE_MAX];
static int NParametersFromFile = 0;   /* kind: 0 floating point, 1 integer, 2 text */

static void note_parameter_from_file(const char *name, void *address, int kind)
{
    if(NParametersFromFile >= PARAMETERS_FROM_FILE_MAX) {return;}
    char *base = (char *) &All, *end = base + sizeof(All), *p = (char *) address;
    if(p < base || p >= end) {return;}
    snprintf(ParametersFromFile[NParametersFromFile].name, sizeof(ParametersFromFile[0].name), "%s", name);
    ParametersFromFile[NParametersFromFile].offset = (size_t) (p - base);
    ParametersFromFile[NParametersFromFile].kind = kind;
    NParametersFromFile++;
}

/*! Report the parameters this run was given but cannot use, because resuming from a restart file
 *  takes them from the file instead.  Called once, after the restart state has been read and the
 *  handful of parameters a restart may change have been copied back, with `from_file` being All as
 *  the parameter file left it. */
void report_parameters_a_restart_cannot_change(const void *from_file)
{
    if(ThisTask != 0) {return;}
    int reported = 0;
    for(int p = 0; p < NParametersFromFile; p++)
    {
        const char *in_use = (const char *) &All + ParametersFromFile[p].offset;
        const char *wanted = (const char *) from_file + ParametersFromFile[p].offset;
        char shown_use[64], shown_want[64];
        int differs = 0;
        switch(ParametersFromFile[p].kind)
        {
            case 0:
                differs = (*(const double *) in_use != *(const double *) wanted);
                snprintf(shown_use, sizeof(shown_use), "%g", *(const double *) in_use);
                snprintf(shown_want, sizeof(shown_want), "%g", *(const double *) wanted);
                break;
            case 1:
                differs = (*(const int *) in_use != *(const int *) wanted);
                snprintf(shown_use, sizeof(shown_use), "%d", *(const int *) in_use);
                snprintf(shown_want, sizeof(shown_want), "%d", *(const int *) wanted);
                break;
            default:
                differs = (strcmp(in_use, wanted) != 0);
                snprintf(shown_use, sizeof(shown_use), "%.60s", in_use);
                snprintf(shown_want, sizeof(shown_want), "%.60s", wanted);
                break;
        }
        if(!differs) {continue;}
        if(!reported)
        {
            printf("\nResuming from a restart file, so the following cannot be taken from the parameter\n"
                   "file: each keeps the value the run was started with. Begin from an initial condition\n"
                   "or a snapshot to change them.\n");
        }
        reported++;
        printf("   %-46s parameter file: %-16s in use: %s\n", ParametersFromFile[p].name, shown_want, shown_use);
    }
    if(reported) {printf("\n"); fflush(stdout);}
}

/* The per-MPI-task counts from which work moves from the host to the device.  Two anchors set the defaults of the counts
 * that scale with them, and every count that has a control of its own keeps it as an override:
 *   GPUElementOffloadMinCount (elements): per-particle loops use it, the particle drift a quarter of it.
 *   GPUTreeOffloadMinCount (tree-walk sources): the neighbour-loop walk batch uses it, the gravity walk a quarter of it,
 *     and the spatial-index builds 2x (imported members), 32x (own members to be sorted) and 64x (own members in order).
 * An own control of -1 takes the anchor's value, 0 sends the work to the device whenever there is any, a positive value is exact.
 * Every default was measured on Frontier, an MI250X GCD against 7 OpenMP threads, so on a machine with another host-thread
 * count per device these are starting points, not constants of nature.
 *   Per-particle loops: a kernel launch and the staging copies cost a fixed amount that the per-element work of cooling,
 *     the nuclear network and the like must exceed.
 *   Drift: its per-element work is far smaller, so it wants a lower count.  Where the particle arrays are device-visible the
 *     device drift works on them in place.  Measured on a 128-rank galaxy run at matched time, the host is ahead by ~0.3 ms
 *     per step up to ~1e3 particles in all, and the two tie from ~1e4 in all, where the busiest ranks hold ~1e3 each.  That
 *     is for a cheap equation of state; a tabulated or solid one makes the device's share grow.
 *   Tree-walk batch: a three-way choice -- fewer sources than the host-thread count below run on one host core, fewer than this count
 *     on the host threads, at or above it on the device.  The lower boundary is the neighbour-loop runner's own OpenMP floor,
 *     so a count at or below it leaves the threaded tier empty.  A walk is a dependent chain per source: a small batch gives
 *     the device nothing to overlap while it still pays a launch and a fence.  Device batches below this count were measured
 *     3-7x slower per member than the host tier (FIRE-dwarf, a FIRE zoom-in), and moving every batch below it to the device
 *     cost 231 s of a 685 s run on a 128-rank cosmological zoom.  Decided per batch and per rank from that batch's own source
 *     count, because a rank's own actives and the queries it received differ by orders of magnitude inside one call.
 *     This prices the device walk as it is today; the deficit at small batches is a defect of that walk still being worked off
 *     (row D-GPU), so the count is to be re-measured as the walk improves, not inherited.
 *   Gravity walk: the walk of a rank with fewer active candidates runs on the host.
 *   Spatial-index builds: a device build pays about a millisecond in launches, staging and allocation and then runs several
 *     times faster per member.  Imported builds cross over between 4096 and 8192 particles; full-rank owned builds of
 *     0.5-1.1M members run 4.5x (sorted) and 2.2x (in order) faster on the device, ~30k-member owned builds are still slower
 *     there, and an in-order build skips the passes the device speeds up most, so its crossover lies higher. */
static const int GPU_OFFLOAD_DEFAULT_ANCHOR = 4096;
struct GpuOffloadRule
{
    const char *what;                       /* named in the startup report */
    int global_data_all_processes::*own;    /* the control that sets this count by itself, or null */
    const char *own_name;
    int global_data_all_processes::*anchor; /* the anchor that sets its default */
    const char *anchor_name;
    int times, per;                         /* the default is anchor * times / per */
};
static constexpr GpuOffloadRule gpu_offload_rules[GPU_OFFLOAD_NUM_SITES] =   /* in the order of enum GizmoOffloadSite */
{
    {"per-particle loops",                          &global_data_all_processes::GPUParticleLoopOffloadMinCount, "GPUParticleLoopOffloadMinCount", &global_data_all_processes::GPUElementOffloadMinCount, "GPUElementOffloadMinCount", 1, 1},
    {"particle drift",                              &global_data_all_processes::GPUDriftOffloadMinCount,        "GPUDriftOffloadMinCount",        &global_data_all_processes::GPUElementOffloadMinCount, "GPUElementOffloadMinCount", 1, 4},
    {"neighbour-loop tree-walk batch",              &global_data_all_processes::GPUTreeWalkOffloadMinCount,     "GPUTreeWalkOffloadMinCount",     &global_data_all_processes::GPUTreeOffloadMinCount,    "GPUTreeOffloadMinCount",    1, 1},
    {"gravity tree walk",                           &global_data_all_processes::GravityHostWalkBelowActive,     "GravityHostWalkBelowActive",     &global_data_all_processes::GPUTreeOffloadMinCount,    "GPUTreeOffloadMinCount",    1, 4},
    {"spatial-index build, own members in order",   nullptr, nullptr,                                                                                &global_data_all_processes::GPUTreeOffloadMinCount,    "GPUTreeOffloadMinCount",    64, 1},
    {"spatial-index build, own members sorted",     nullptr, nullptr,                                                                                &global_data_all_processes::GPUTreeOffloadMinCount,    "GPUTreeOffloadMinCount",    32, 1},
    {"spatial-index build, imported members",       nullptr, nullptr,                                                                                &global_data_all_processes::GPUTreeOffloadMinCount,    "GPUTreeOffloadMinCount",    2, 1},
};
static_assert(gpu_offload_rules[GPU_OFFLOAD_NUM_SITES - 1].what != nullptr, "a count of GizmoOffloadSite has no row");
static_assert(gpu_offload_rules[GPU_OFFLOAD_SIDX_OWNED_PRESORTED].times == 64 && gpu_offload_rules[GPU_OFFLOAD_SIDX_OWNED_SORTED].times == 32 &&
              gpu_offload_rules[GPU_OFFLOAD_SIDX_IMPORTED].times == 2, "the spatial-index rows are out of the order of GizmoOffloadSite");
enum {GPU_OFFLOAD_FROM_DEFAULT = 0, GPU_OFFLOAD_FROM_OWN_CONTROL = 1, GPU_OFFLOAD_FROM_ANCHOR = 2, GPU_OFFLOAD_FROM_HOST_PLACEMENT_DEFAULT = 3};

static int gpu_offload_resolve(int site, int *origin)
{
    const GpuOffloadRule &rule = gpu_offload_rules[site];
    if(rule.own) {
        const int own = All.*(rule.own);
        if(own >= 0) {if(origin) {*origin = GPU_OFFLOAD_FROM_OWN_CONTROL;} return own;}
    }
    const int anchor_set = All.*(rule.anchor);
    const int drift_host_resident = (gizmo_particle_storage_is_host_resident() ||
                                     (P != NULL && !gizmo_particle_storage_device_reads_in_place())) ? 1 : 0;
    if(site == GPU_OFFLOAD_DRIFT && anchor_set < 0 && drift_host_resident) {
        if(origin) {*origin = GPU_OFFLOAD_FROM_HOST_PLACEMENT_DEFAULT;}
        return INT_MAX;
    }
    const long long anchor = (anchor_set >= 0) ? anchor_set : GPU_OFFLOAD_DEFAULT_ANCHOR;
    if(origin) {*origin = (anchor_set >= 0) ? GPU_OFFLOAD_FROM_ANCHOR : GPU_OFFLOAD_FROM_DEFAULT;}
    const long long count = anchor * rule.times / rule.per;
    return (count > INT_MAX) ? INT_MAX : (int) count;
}

int gizmo_gpu_offload_min_count(enum GizmoOffloadSite site)
{
    return gpu_offload_resolve((int) site, nullptr);
}

/* A count of 0 means "the device whenever there is any work", and an empty batch is none: the device paths allocate
 * for their batch and take no zero-size launch. */
int gizmo_gpu_offload_takes(enum GizmoOffloadSite site, long long count)
{
    return (count > 0 && count >= (long long) gpu_offload_resolve((int) site, nullptr)) ? 1 : 0;
}

/* The per-MPI-task counts from which a host loop runs on all OpenMP threads.  One anchor, HostThreadMinCount, sets them all;
 * unset, it is max(64, 4 x threads): starting the threads must be repaid by a few items each, and that floor grows with the
 * thread count.  Each kind of loop scales it by how much work one item is:
 *   Neighbour-loop work (host walks, evaluations, writebacks): the anchor itself.
 *   Per-particle loops: a quarter of it, since one element's update costs several times a neighbour-loop item's bookkeeping.
 *   Bookkeeping (a few operations or a copy per item): 64 times it, since such an item repays almost none of the start.
 * At 16 or fewer threads these give 64, 16 and 4096: the first two are the values the code used before they were collected here,
 * the last a starting value for loops that do almost nothing per item; none is a measured crossover. */
static const int HOST_THREAD_DEFAULT_FLOOR = 64, HOST_THREAD_DEFAULT_PER_THREAD = 4;
struct HostThreadRule {const char *what; int times, per;};   /* the count is the anchor * times / per, rounded up */
static constexpr HostThreadRule host_thread_rules[HOST_THREAD_NUM_SITES] =   /* in the order of enum GizmoHostThreadSite */
{
    {"per-particle loops",       1, 4},
    {"neighbour-loop host work", 1, 1},
    {"bookkeeping loops",       64, 1},
};
static_assert(host_thread_rules[HOST_THREAD_NUM_SITES - 1].what != nullptr, "a count of GizmoHostThreadSite has no row");

int gizmo_host_thread_count(void)
{
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

static long long host_thread_resolve(int site, int nthreads)
{
    const long long default_anchor = (HOST_THREAD_DEFAULT_PER_THREAD * (long long) nthreads > HOST_THREAD_DEFAULT_FLOOR) ?
                                     HOST_THREAD_DEFAULT_PER_THREAD * (long long) nthreads : HOST_THREAD_DEFAULT_FLOOR;
    const long long anchor = (All.HostThreadMinCount >= 0) ? All.HostThreadMinCount : default_anchor;
    const long long per = host_thread_rules[site].per;
    return (anchor * host_thread_rules[site].times + per - 1) / per;   /* rounded up, so only an anchor of 0 threads every loop that has work */
}

int gizmo_host_threads_take(enum GizmoHostThreadSite site, long long count)
{
    const int nthreads = gizmo_host_thread_count();
    if(nthreads <= 1 || count <= 0) {return 0;}
    return (count >= host_thread_resolve((int) site, nthreads)) ? 1 : 0;
}

void gizmo_gpu_offload_report(void)
{
    if(ThisTask != 0) {return;}
    printf("Work moves to the device at or above these counts per MPI task (0: whenever there is any work):\n");
    for(int site = 0; site < GPU_OFFLOAD_NUM_SITES; site++)
    {
        int origin = GPU_OFFLOAD_FROM_DEFAULT;
        const int count = gpu_offload_resolve(site, &origin);
        const GpuOffloadRule &rule = gpu_offload_rules[site];
        char source[160];
        if(origin == GPU_OFFLOAD_FROM_OWN_CONTROL) {snprintf(source, sizeof(source), "set by %s", rule.own_name);}
        else if(origin == GPU_OFFLOAD_FROM_HOST_PLACEMENT_DEFAULT) {snprintf(source, sizeof(source), "host OpenMP default on host-resident particle storage; set %s or %s to override", rule.own_name, rule.anchor_name);}
        else
        {
            char ratio[24] = "";   /* how the anchor is scaled to this count */
            if(rule.per != 1) {snprintf(ratio, sizeof(ratio), " / %d", rule.per);}
            else if(rule.times != 1) {snprintf(ratio, sizeof(ratio), " x %d", rule.times);}
            snprintf(source, sizeof(source), "from %s%s%s%s", (origin == GPU_OFFLOAD_FROM_DEFAULT) ? "default " : "", rule.anchor_name, ratio,
                     (site == GPU_OFFLOAD_DRIFT && origin == GPU_OFFLOAD_FROM_DEFAULT) ? "; provisional before particle allocation (resolves to host OpenMP on non-in-place storage)" : "");
        }
        printf("   %-46s %10d   (%s)\n", rule.what, count, source);
    }
    printf("   %-46s %10d   (TreeUpdateHostBelowActive, independent of the anchors; below it the dynamic tree update runs on the host%s)\n",
           "gravity tree update", All.TreeUpdateHostBelowActive,
           (All.TreeUpdateHostBelowActive == INT_MAX) ? " -- host OpenMP default on host-resident tree arrays" : "");
    const int nthreads = gizmo_host_thread_count();
    printf("Host loops run on all %d OpenMP threads at or above these counts per MPI task%s:\n", nthreads, (nthreads > 1) ? "" : " (one thread: never)");
    for(int site = 0; site < HOST_THREAD_NUM_SITES; site++)
    {
        const HostThreadRule &rule = host_thread_rules[site];
        char ratio[32] = "";
        if(rule.times != 1 && rule.per != 1) {snprintf(ratio, sizeof(ratio), " x %d / %d", rule.times, rule.per);}
        else if(rule.per != 1) {snprintf(ratio, sizeof(ratio), " / %d", rule.per);}
        else if(rule.times != 1) {snprintf(ratio, sizeof(ratio), " x %d", rule.times);}
        printf("   %-46s %10lld   (from %s%s)\n", rule.what, host_thread_resolve(site, nthreads),
               (All.HostThreadMinCount >= 0) ? "HostThreadMinCount" : "default HostThreadMinCount = max(64, 4 x threads)", ratio);
    }
    fflush(stdout);
}

/*! This function parses the parameterfile in a simple way.  Each paramater is
 *  defined by a keyword (`tag'), and can be either of type douple, int, or
 *  character string.  The routine makes sure that each parameter appears
 *  exactly once in the parameterfile, otherwise error messages are
 *  produced that complain about the missing parameters.
 */
void read_parameter_file(char *fname)
{
#define REAL 1
#define STRING 2
#define INT 3
#ifdef EOS_ANEOS
#define MAXTAGS (500 + 18 * EOS_ANEOS_MAX_MATERIALS) /* the per-table tags (18 per table with strength, damage and melt) scale with the table count */
#else
#define MAXTAGS 500
#endif

    FILE *fd, *fdout;
    char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE], buf1[DEFAULT_PATH_BUFFERSIZE_TOUSE], buf2[DEFAULT_PATH_BUFFERSIZE_TOUSE], buf3[DEFAULT_PATH_BUFFERSIZE_TOUSE], tag[MAXTAGS][50], alternate_tag[MAXTAGS][50];
    int i, j, nt, id[MAXTAGS], errorFlag = 0;
    void *addr[MAXTAGS];
    size_t strcap[MAXTAGS]; memset(strcap, 0, sizeof(strcap));
#ifdef CHIMES
    double Tdust_buf, Tmol_buf, relTol_buf, absTol_buf, expTol_buf, z_reion_buf;
#endif

    if(sizeof(long long) != 8)
    {
        if(ThisTask == 0) {printf("\nType `long long' is not 64 bit on this platform. Stopping.\n\n");}
        endrun(0);
    }
    
    if(sizeof(int) != 4)
    {
        if(ThisTask == 0) {printf("\nType `int' is not 32 bit on this platform. Stopping.\n\n");}
        endrun(0);
    }
    
    if(sizeof(float) != 4)
    {
        if(ThisTask == 0) {printf("\nType `float' is not 32 bit on this platform. Stopping.\n\n");}
        endrun(0);
    }
    
    if(sizeof(double) != 8)
    {
        if(ThisTask == 0) {printf("\nType `double' is not 64 bit on this platform. Stopping.\n\n");}
        endrun(0);
    }
    

  if(ThisTask == 0)		/* read parameter file on process 0 */
    {
      nt = 0;
      for(j=0;j<MAXTAGS;j++) {strcpy(alternate_tag[j], "-");}

      strcpy(tag[nt], "InitCondFile");
      strcpy(alternate_tag[nt], "Initial_Conditions_File");
      addr[nt] = All.InitCondFile;
      strcap[nt] = sizeof(All.InitCondFile);
      id[nt++] = STRING;

      strcpy(tag[nt], "OutputDir");
      strcpy(alternate_tag[nt], "Output_Directory");
      addr[nt] = All.OutputDir;
      strcap[nt] = sizeof(All.OutputDir);
      id[nt++] = STRING;

      strcpy(tag[nt], "SnapshotFileBase");
      strcpy(alternate_tag[nt], "Snapshot_Filename_Base");
      addr[nt] = All.SnapshotFileBase;
      strcap[nt] = sizeof(All.SnapshotFileBase);
      id[nt++] = STRING;

      strcpy(tag[nt], "RestartFile");
      strcpy(alternate_tag[nt], "Restart_Filename_Base");
      addr[nt] = All.RestartFile;
      strcap[nt] = sizeof(All.RestartFile);
      id[nt++] = STRING;

#ifdef DEVELOPER_MODE
      strcpy(tag[nt], "ResubmitOn");
      strcpy(alternate_tag[nt], "Use_Automatic_Shell_Resubmission");
      addr[nt] = &All.ResubmitOn;
      id[nt++] = INT;

      strcpy(tag[nt], "ResubmitCommand");
      strcpy(alternate_tag[nt], "Shell_Resubmission_Command");
      addr[nt] = All.ResubmitCommand;
      strcap[nt] = sizeof(All.ResubmitCommand);
      id[nt++] = STRING;
#endif

      strcpy(tag[nt], "OutputListFilename");
      strcpy(alternate_tag[nt], "Snapshot_Times_Table_Filename");
      addr[nt] = All.OutputListFilename;
      strcap[nt] = sizeof(All.OutputListFilename);
      id[nt++] = STRING;

      strcpy(tag[nt], "OutputListOn");
      strcpy(alternate_tag[nt], "Use_Tabulated_Snapshot_Times");
      addr[nt] = &All.OutputListOn;
      id[nt++] = INT;

      strcpy(tag[nt], "Omega0");
      strcpy(alternate_tag[nt], "Omega_Matter");
      addr[nt] = &All.OmegaMatter;
      id[nt++] = REAL;

      strcpy(tag[nt], "OmegaBaryon");
      strcpy(alternate_tag[nt], "Omega_Baryon");
      addr[nt] = &All.OmegaBaryon;
      id[nt++] = REAL;

      strcpy(tag[nt], "OmegaLambda");
      strcpy(alternate_tag[nt], "Omega_Lambda");
      addr[nt] = &All.OmegaLambda;
      id[nt++] = REAL;

      strcpy(tag[nt], "OmegaRadiation");
      strcpy(alternate_tag[nt], "Omega_Radiation");
      addr[nt] = &All.OmegaRadiation;
      id[nt++] = REAL;
        
      strcpy(tag[nt], "HubbleParam");
      strcpy(alternate_tag[nt], "Hubble_Param_Little_h");
      addr[nt] = &All.HubbleParam;
      id[nt++] = REAL;

      strcpy(tag[nt], "BoxSize");
      strcpy(alternate_tag[nt], "Box_Size_In_Code_Units");
      addr[nt] = &All.BoxSize;
      id[nt++] = REAL;

      strcpy(tag[nt], "WorkingMemoryPoolSize");
      strcpy(alternate_tag[nt], "Working_Mem_Pool_Per_Task_in_MB");
      addr[nt] = &All.WorkingMemoryPoolSize;
      id[nt++] = INT;

      strcpy(tag[nt], "TimeOfFirstSnapshot");
      strcpy(alternate_tag[nt], "Simulation_Time_of_First_Snapshot");
      addr[nt] = &All.TimeOfFirstSnapshot;
      id[nt++] = REAL;

      strcpy(tag[nt], "CpuTimeBetRestartFile");
      strcpy(alternate_tag[nt], "Walltime_in_Seconds_Between_Restartfiles");
      addr[nt] = &All.CpuTimeBetRestartFile;
      id[nt++] = REAL;

#ifdef DEVELOPER_MODE
      strcpy(tag[nt], "TimeBetStatistics");
      strcpy(alternate_tag[nt], "Time_Between_Internal_Diagnostic_Statistics");
      addr[nt] = &All.TimeBetStatistics;
      id[nt++] = REAL;
#endif

      strcpy(tag[nt], "TimeBegin");
      strcpy(alternate_tag[nt], "Initial_Simulation_Time");
      addr[nt] = &All.TimeBegin;
      id[nt++] = REAL;

      strcpy(tag[nt], "TimeMax");
      strcpy(alternate_tag[nt], "Final_Simulation_Time");
      addr[nt] = &All.TimeMax;
      id[nt++] = REAL;

      strcpy(tag[nt], "TimeBetSnapshot");
      strcpy(alternate_tag[nt], "ScaleFac_Between_Snapshots");
      addr[nt] = &All.TimeBetSnapshot;
      id[nt++] = REAL;

      strcpy(tag[nt], "UnitVelocity_in_cm_per_s");
      strcpy(alternate_tag[nt], "UnitVelocity_in_centimeterspersecond");
      addr[nt] = &All.UnitVelocity_in_cm_per_s;
      id[nt++] = REAL;

      strcpy(tag[nt], "UnitLength_in_cm");
      strcpy(alternate_tag[nt], "UnitLength_in_centimeters");
      addr[nt] = &All.UnitLength_in_cm;
      id[nt++] = REAL;

      strcpy(tag[nt], "UnitMass_in_g");
      strcpy(alternate_tag[nt], "UnitMass_in_grams");
      addr[nt] = &All.UnitMass_in_g;
      id[nt++] = REAL;

#ifdef MAGNETIC
      strcpy(tag[nt], "UnitMagneticField_in_gauss");
      strcpy(alternate_tag[nt], "UnitMagneticField_in_Gauss_for_ICSnapshotIO");
      addr[nt] = &All.UnitMagneticField_in_gauss;
      id[nt++] = REAL;
#endif

      /* Registered before the tree fraction below, because the tree fraction defaults to whatever
         this one ends up being and the not-set-in-file loop resolves the tags in this order. */
      strcpy(tag[nt], "DomainBuild_ActiveFraction");
      strcpy(alternate_tag[nt], "TreeDomainUpdateFrequency");   /* the one parameter these two were split out of: a file
                                                                    carrying only the old name keeps its old behaviour, since
                                                                    the tree fraction below then inherits this value */
      addr[nt] = &All.DomainBuild_ActiveFraction;
      id[nt++] = REAL;

      strcpy(tag[nt], "TreeRebuild_ActiveFraction");
      addr[nt] = &All.TreeRebuild_ActiveFraction;
      id[nt++] = REAL;

#ifdef MHD_MODIFIED_GRADIENT
      strcpy(tag[nt], "ActiveFractionForMGSweep");
      strcpy(alternate_tag[nt], "MGSweep_ActiveFraction");
      addr[nt] = &All.ActiveFractionForMGSweep;
      id[nt++] = REAL;
#endif

#ifdef TWO_TEMPERATURE_PLASMA
      strcpy(tag[nt], "TwoTemp_InitialTeOverTgas");
      strcpy(alternate_tag[nt], "TwoTemp_InitTeRatio");
      addr[nt] = &All.TwoTemp_InitialTeOverTgas;
      id[nt++] = REAL;

      strcpy(tag[nt], "TwoTemp_ShockElectronFraction");
      strcpy(alternate_tag[nt], "TwoTemp_fE_Shock");
      addr[nt] = &All.TwoTemp_ShockElectronFraction;
      id[nt++] = REAL;
#endif

#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
        strcpy(tag[nt], "TreeColShieldingLength");
        addr[nt] = &All.TreeColShieldingLength;
        id[nt++] = REAL;
#endif

#ifdef DEVELOPER_MODE
        strcpy(tag[nt], "ErrTolIntAccuracy");
        addr[nt] = &All.ErrTolIntAccuracy;
        id[nt++] = REAL;

        strcpy(tag[nt], "ErrTolTheta");
        addr[nt] = &All.ErrTolTheta;
        id[nt++] = REAL;

        strcpy(tag[nt], "CourantFac");
        addr[nt] = &All.CourantFac;
        id[nt++] = REAL;

        strcpy(tag[nt], "ErrTolForceAcc");
        addr[nt] = &All.ErrTolForceAcc;
        id[nt++] = REAL;

        strcpy(tag[nt], "MaxRMSDisplacementFac");
        addr[nt] = &All.MaxRMSDisplacementFac;
        id[nt++] = REAL;

#ifdef HYDRO_SPH
        strcpy(tag[nt], "ArtBulkViscConst");
        addr[nt] = &All.ArtBulkViscConst;
        id[nt++] = REAL;
#ifdef SPHAV_ARTIFICIAL_CONDUCTIVITY
        strcpy(tag[nt], "ArtCondConstant");
        addr[nt] = &All.ArtCondConstant;
        id[nt++] = REAL;
#endif
#ifdef SPHAV_CD10_VISCOSITY_SWITCH
        strcpy(tag[nt], "ViscosityAMin");
        addr[nt] = &All.ViscosityAMin;
        id[nt++] = REAL;

        strcpy(tag[nt], "ViscosityAMax");
        addr[nt] = &All.ViscosityAMax;
        id[nt++] = REAL;
#endif
#ifdef SPH_TP12_ARTIFICIAL_RESISTIVITY
        strcpy(tag[nt], "ArtificialResistivityMax");
        addr[nt] = &All.ArtMagDispConst;
        id[nt++] = REAL;
#endif
#endif

#ifdef DIVBCLEANING_DEDNER
        strcpy(tag[nt], "DivBcleaningParabolicSigma");
        addr[nt] = &All.DivBcleanParabolicSigma;
        id[nt++] = REAL;

        strcpy(tag[nt], "DivBcleaningHyperbolicSigma");
        addr[nt] = &All.DivBcleanHyperbolicSigma;
        id[nt++] = REAL;
#endif
#endif // closes DEVELOPER_MODE check


#ifdef GRAIN_FLUID
#ifdef GRAIN_RDI_TESTPROBLEM
        strcpy(tag[nt],"Grain_Charge_Parameter");
        addr[nt] = &All.Grain_Charge_Parameter;
        id[nt++] = REAL;

        strcpy(tag[nt],"Dust_to_Gas_Mass_Ratio");
        addr[nt] = &All.Dust_to_Gas_Mass_Ratio;
        id[nt++] = REAL;

        strcpy(tag[nt],"Vertical_Gravity_Strength");
        addr[nt] = &All.Vertical_Gravity_Strength;
        id[nt++] = REAL;

        strcpy(tag[nt],"Vertical_Grain_Accel");
        addr[nt] = &All.Vertical_Grain_Accel;
        id[nt++] = REAL;

        strcpy(tag[nt],"Vertical_Grain_Accel_Angle");
        addr[nt] = &All.Vertical_Grain_Accel_Angle;
        id[nt++] = REAL;
        
#ifdef BOX_SHEARING
        strcpy(tag[nt],"Pressure_Gradient_Accel");
        addr[nt] = &All.Pressure_Gradient_Accel;
        id[nt++] = REAL;
#endif
        
#ifdef RT_OPACITY_FROM_EXPLICIT_GRAINS
        strcpy(tag[nt],"Grain_Q_at_MaxGrainSize");
        addr[nt] = &All.Grain_Q_at_MaxGrainSize;
        id[nt++] = REAL;
#endif

#endif
#if !defined(PIC_MHD) || defined(GRAIN_FLUID_AND_PIC_BOTH_DEFINED)
        strcpy(tag[nt],"Grain_Internal_Density");
        addr[nt] = &All.Grain_Internal_Density;
        id[nt++] = REAL;

        strcpy(tag[nt],"Grain_Size_Min");
        addr[nt] = &All.Grain_Size_Min;
        id[nt++] = REAL;

        strcpy(tag[nt],"Grain_Size_Max");
        addr[nt] = &All.Grain_Size_Max;
        id[nt++] = REAL;

        strcpy(tag[nt],"Grain_Size_Spectrum_Powerlaw");
        addr[nt] = &All.Grain_Size_Spectrum_Powerlaw;
        id[nt++] = REAL;
#endif
#endif

#if defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) && defined(RT_GENERIC_USER_FREQ)
        strcpy(tag[nt],"Grain_Absorbed_vs_Total_Extinction");
        addr[nt] = &All.Grain_Absorbed_Fraction_vs_Total_Extinction;
        id[nt++] = REAL;
#endif

#ifdef PIC_MHD
        strcpy(tag[nt],"PIC_Charge_to_Mass_Ratio");
        addr[nt] = &All.PIC_Charge_to_Mass_Ratio;
        id[nt++] = REAL;
#endif

#if defined(INIT_STELLAR_METALS_AGES_DEFINED)
        strcpy(tag[nt],"InitMetallicity");
        strcpy(alternate_tag[nt],"Initial_Metallicity");
        addr[nt] = &All.InitMetallicityinSolar;
        id[nt++] = REAL;

        strcpy(tag[nt],"InitStellarAge");
        strcpy(alternate_tag[nt],"Initial_StellarAge_inICs");
        addr[nt] = &All.InitStellarAgeinGyr;
        id[nt++] = REAL;
#endif

#if defined(GALSF_ISMDUSTCHEM_MODEL)
        strcpy(tag[nt],"Initial_ISMDustChem_Depletion");
        strcpy(alternate_tag[nt],"Initial_ISMDustChem_Dust_Depletion");
        addr[nt] = &All.Initial_ISMDustChem_Depletion;
        id[nt++] = REAL;

        strcpy(tag[nt],"Initial_ISMDustChem_SiltoCarbRatio");
        strcpy(alternate_tag[nt],"Initial_ISMDustChem_Silicate_to_Carbon_Dust_Ratio");
        addr[nt] = &All.Initial_ISMDustChem_SiliconToCarbonRatio;
        id[nt++] = REAL;

        strcpy(tag[nt],"SNeIIDustScaling");
        addr[nt] = &All.ISMDustChem_SNeIIDustScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"SNeIaDustScaling");
        addr[nt] = &All.ISMDustChem_SNeIaDustScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"AGBDustScaling");
        addr[nt] = &All.ISMDustChem_AGBDustScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"DustAccretionScaling");
        addr[nt] = &All.ISMDustChem_DustAccretionScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"ThermalSputteringScaling");
        addr[nt] = &All.ISMDustChem_ThermalSputteringScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"SNeGasClearedOfDustScaling");
        addr[nt] = &All.ISMDustChem_SNeGasClearedOfDustScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"AccretionTcutoffScaling");
        addr[nt] = &All.ISMDustChem_AccretionTcutoffScaling;
        id[nt++] = REAL;        

#if defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)

        strcpy(tag[nt], "UnitGrainNumber");
        addr[nt] = &All.UnitGrainNumber;
        id[nt++] = REAL;

        strcpy(tag[nt], "UnitGrainLength_in_cm");
        addr[nt] = &All.UnitGrainLength_in_cm;
        id[nt++] = REAL;

        strcpy(tag[nt],"ISMDustChem_Grain_Size_Min");
        addr[nt] = &All.ISMDustChem_Grain_Size_Min;
        id[nt++] = REAL;    

        strcpy(tag[nt],"ISMDustChem_Grain_Size_Max");
        addr[nt] = &All.ISMDustChem_Grain_Size_Max;
        id[nt++] = REAL;    

        strcpy(tag[nt],"SNeShatteringScaling");
        addr[nt] = &All.ISMDustChem_SNeShatteringScaling;
        id[nt++] = REAL; 

        strcpy(tag[nt],"SNeSputteringScaling");
        addr[nt] = &All.ISMDustChem_SNeSputteringScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"GrainShatteringScaling");
        addr[nt] = &All.ISMDustChem_ShatteringScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"GrainCoagulationScaling");
        addr[nt] = &All.ISMDustChem_CoagulationScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"VCoagScaling");
        addr[nt] = &All.ISMDustChem_VCoagScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"CoagDensityEnhancementScaling");
        addr[nt] = &All.ISMDustChem_CoagDensityEnhancementScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"GrainVelocityScaling");
        addr[nt] = &All.ISMDustChem_GrainVelocityScaling;
        id[nt++] = REAL;

        strcpy(tag[nt],"PhotodestructionScaling");
        addr[nt] = &All.ISMDustChem_PhotodestructionScaling;
        id[nt++] = REAL;
#endif
#endif

#ifdef GALSF_FB_FIRE_STELLAREVOLUTION
        strcpy(tag[nt], "SNeIIEnergyFrac");
        strcpy(alternate_tag[nt], "SNe_Energy_Renormalization");
        addr[nt] = &All.SNe_Energy_Renormalization;
        id[nt++] = REAL;

        strcpy(tag[nt],"GasReturnFraction");
        strcpy(alternate_tag[nt], "StellarMassLoss_Rate_Renormalization");
        addr[nt] = &All.StellarMassLoss_Rate_Renormalization;
        id[nt++] = REAL;

        strcpy(tag[nt],"GasReturnEnergy");
        strcpy(alternate_tag[nt], "StellarMassLoss_Energy_Renormalization");
        addr[nt] = &All.StellarMassLoss_Energy_Renormalization;
        id[nt++] = REAL;
#endif

#ifdef CR_DYNAMICAL_INJECTION_IN_SNE
        strcpy(tag[nt], "CosmicRay_SNeFraction");
        strcpy(alternate_tag[nt], "CosmicRay_SNeEnergyFraction");
        addr[nt] = &All.CosmicRay_SNeFraction;
        id[nt++] = REAL;
#endif
        
#ifdef COSMIC_RAY_SUBGRID_LEBRON
        strcpy(tag[nt], "CosmicRay_Subgrid_Kappa_0");
        strcpy(alternate_tag[nt], "CosmicRay_Subgrid_Kappa_0");
        addr[nt] = &All.CosmicRay_Subgrid_Kappa_0;
        id[nt++] = REAL;

        strcpy(tag[nt], "CosmicRay_Subgrid_Vstream_0");
        strcpy(alternate_tag[nt], "CosmicRay_Subgrid_Vstream_0");
        addr[nt] = &All.CosmicRay_Subgrid_Vstream_0;
        id[nt++] = REAL;
#endif
        

#ifdef GALSF_FB_FIRE_RT_LOCALRP
        strcpy(tag[nt], "WindMomentumLoading");
        strcpy(alternate_tag[nt], "RP_Local_Momentum_Renormalization");
        addr[nt] = &All.RP_Local_Momentum_Renormalization;
        id[nt++] = REAL;
#endif

#if defined(GALSF_FB_FIRE_RT_HIIHEATING) || defined(GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION)
        strcpy(tag[nt], "HIIRegion_fLum_Coupled");
        addr[nt] = &All.HIIRegion_fLum_Coupled;
        id[nt++] = REAL;
#endif

#ifdef GALSF_FB_FIRE_AGE_TRACERS
        strcpy(tag[nt], "AgeTracerEventsPerTimeBin");
        strcpy(alternate_tag[nt], "AgeTracerActiveTimestepFraction");
        addr[nt] = &All.AgeTracerRateNormalization;
        id[nt++] = REAL;
#ifdef GALSF_FB_FIRE_AGE_TRACERS_CUSTOM
        strcpy(tag[nt], "AgeTracerListFilename");
        addr[nt] = &All.AgeTracerListFilename;
        strcap[nt] = sizeof(All.AgeTracerListFilename);
        id[nt++] = STRING;
#else
        strcpy(tag[nt], "AgeTracerBinStart");
        addr[nt] = &All.AgeTracerBinStart;
        id[nt++] = REAL;

        strcpy(tag[nt], "AgeTracerBinEnd");
        addr[nt] = &All.AgeTracerBinEnd;
        id[nt++] = REAL;
#endif
#endif

#ifdef RT_LEBRON
        strcpy(tag[nt], "PhotonMomentum_Coupled_Fraction");
        addr[nt] = &All.PhotonMomentum_Coupled_Fraction;
        id[nt++] = REAL;
#endif

#ifdef GALSF_FB_FIRE_RT_LONGRANGE
        strcpy(tag[nt], "PhotonMomentum_fUV");
        strcpy(alternate_tag[nt], "PhotonMomentum_min_fUV_in_SED");
        addr[nt] = &All.PhotonMomentum_fUV;
        id[nt++] = REAL;

        strcpy(tag[nt], "PhotonMomentum_fOPT");
        strcpy(alternate_tag[nt], "PhotonMomentum_min_fOPT_in_SED");
        addr[nt] = &All.PhotonMomentum_fOPT;
        id[nt++] = REAL;
#endif



#ifdef DM_SIDM
#if defined(GRAIN_COLLISIONS) && (DM_SIDM & 8)
        strcpy(tag[nt], "Grain_InteractionRenormalization");
        addr[nt] = &All.DM_InteractionCrossSection;
        id[nt++] = REAL;

        strcpy(tag[nt], "Grain_DissipationFactor");
        addr[nt] = &All.DM_DissipationFactor;
        id[nt++] = REAL;

        strcpy(tag[nt], "Grain_KickPerCollision");
        addr[nt] = &All.DM_KickPerCollision;
        id[nt++] = REAL;

        strcpy(tag[nt], "Grain_InteractionVelocityScale");
        addr[nt] = &All.DM_InteractionVelocityScale;
        id[nt++] = REAL;
#else
        strcpy(tag[nt], "DM_InteractionCrossSection");
        addr[nt] = &All.DM_InteractionCrossSection;
        id[nt++] = REAL;

        strcpy(tag[nt], "DM_DissipationFactor");
        addr[nt] = &All.DM_DissipationFactor;
        id[nt++] = REAL;

        strcpy(tag[nt], "DM_KickPerCollision");
        addr[nt] = &All.DM_KickPerCollision;
        id[nt++] = REAL;

        strcpy(tag[nt], "DM_InteractionVelocityScale");
        addr[nt] = &All.DM_InteractionVelocityScale;
        id[nt++] = REAL;
#endif
#endif

#ifdef DM_HEATING
        strcpy(tag[nt], "DM_AnnihilationSigmaV_over_mChi");
        addr[nt] = &All.DM_AnnihilationSigmaV_over_mChi;
        id[nt++] = REAL;

        strcpy(tag[nt], "DM_AnnihilationHeatingFraction");
        addr[nt] = &All.DM_AnnihilationHeatingFraction;
        id[nt++] = REAL;

        strcpy(tag[nt], "DM_DecayRate");
        addr[nt] = &All.DM_DecayRate;
        id[nt++] = REAL;

        strcpy(tag[nt], "DM_DecayHeatingFraction");
        addr[nt] = &All.DM_DecayHeatingFraction;
        id[nt++] = REAL;
#endif


        strcpy(tag[nt], "MinGasKernelRadiusFractional");
        strcpy(alternate_tag[nt], "Minimum_Gas_KernelRadius_RelativetoSoftening");
        addr[nt] = &All.MinGasKernelRadiusFractional;
        id[nt++] = REAL;

        strcpy(tag[nt], "MaxKernelRadius");
        strcpy(alternate_tag[nt], "Maximum_KernelRadius_CodeUnits");
        addr[nt] = &All.MaxKernelRadius;
        id[nt++] = REAL;

        strcpy(tag[nt], "MaxSizeTimestep");
        strcpy(alternate_tag[nt], "Maximum_Timestep_Allowed");
        addr[nt] = &All.MaxSizeTimestep;
        id[nt++] = REAL;

        strcpy(tag[nt], "MinSizeTimestep");
        strcpy(alternate_tag[nt], "Minimum_Timestep_Allowed");
        addr[nt] = &All.MinSizeTimestep;
        id[nt++] = REAL;

#ifdef CBE_INTEGRATOR
        strcpy(tag[nt], "CBEMassEffFloor");
        strcpy(alternate_tag[nt], "CBE_Mass_Effective_Floor_Fraction");
        addr[nt] = &All.CBEMassEffFloor;
        id[nt++] = REAL;
#endif

#ifdef CBE_INTEGRATOR_COLLISIONS
        strcpy(tag[nt], "CBECollisionCrossSection");
        strcpy(alternate_tag[nt], "CBE_Collision_CrossSection_Per_Mass");
        addr[nt] = &All.CBECollisionCrossSection;
        id[nt++] = REAL;
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_COLLISIONS)
        strcpy(tag[nt], "CBEGrainCrossSectionRenorm");
        strcpy(alternate_tag[nt], "CBE_Grain_Cross_Section_Renormalization");
        addr[nt] = &All.CBEGrainCrossSectionRenorm;
        id[nt++] = REAL;

        strcpy(tag[nt], "CBEGrainRestitution");
        strcpy(alternate_tag[nt], "CBE_Grain_Restitution");
        addr[nt] = &All.CBEGrainRestitution;
        id[nt++] = REAL;
#endif


        strcpy(tag[nt], "DesNumNgb");
        strcpy(alternate_tag[nt], "Effective_Kernel_NeighborNumber");
        addr[nt] = &All.DesNumNgb;
        id[nt++] = REAL;

        strcpy(tag[nt], "NeighborLoopModeBThresholdSum");
        addr[nt] = &All.NeighborLoopModeBThresholdSum;
        id[nt++] = INT;

        strcpy(tag[nt], "NeighborLoopModeBThresholdMax");
        addr[nt] = &All.NeighborLoopModeBThresholdMax;
        id[nt++] = INT;

        strcpy(tag[nt], "NeighborLoopModeDThresholdSum");
        addr[nt] = &All.NeighborLoopModeDThresholdSum;
        id[nt++] = INT;

        strcpy(tag[nt], "NeighborLoopModeDThresholdMax");
        addr[nt] = &All.NeighborLoopModeDThresholdMax;
        id[nt++] = INT;

        strcpy(tag[nt], "GPUElementOffloadMinCount");
        addr[nt] = &All.GPUElementOffloadMinCount;
        id[nt++] = INT;

        strcpy(tag[nt], "GPUTreeOffloadMinCount");
        addr[nt] = &All.GPUTreeOffloadMinCount;
        id[nt++] = INT;

        strcpy(tag[nt], "GPUParticleLoopOffloadMinCount");
        addr[nt] = &All.GPUParticleLoopOffloadMinCount;
        id[nt++] = INT;

        strcpy(tag[nt], "GPUDriftOffloadMinCount");
        addr[nt] = &All.GPUDriftOffloadMinCount;
        id[nt++] = INT;

        strcpy(tag[nt], "GPUTreeWalkOffloadMinCount");
        addr[nt] = &All.GPUTreeWalkOffloadMinCount;
        id[nt++] = INT;

        strcpy(tag[nt], "GravityHostWalkBelowActive");
        addr[nt] = &All.GravityHostWalkBelowActive;
        id[nt++] = INT;

        strcpy(tag[nt], "GravityHostWalkMaxWork");
        addr[nt] = &All.GravityHostWalkMaxWork;
        id[nt++] = INT;

        strcpy(tag[nt], "HostThreadMinCount");
        addr[nt] = &All.HostThreadMinCount;
        id[nt++] = INT;

        strcpy(tag[nt], "TreeUpdateHostBelowActive");
        addr[nt] = &All.TreeUpdateHostBelowActive;
        id[nt++] = INT;

        strcpy(tag[nt], "TreeUpdateFullSweep_ActiveFraction");
        addr[nt] = &All.TreeUpdateFullSweep_ActiveFraction;
        id[nt++] = REAL;
#ifdef SUBFIND_HBT
        strcpy(tag[nt], "TimeBetOnTheFlySubfind"); addr[nt] = &All.TimeBetOnTheFlySubfind; id[nt++] = REAL;
#endif


#if defined(SUBFIND) || defined(SUBFIND_HBT)
      strcpy(tag[nt], "DesLinkNgb");
      strcpy(alternate_tag[nt], "Subfind_FOFLink_NeighborNumber");
      addr[nt] = &All.DesLinkNgb;
      id[nt++] = INT;
#endif

#ifdef DEVELOPER_MODE
        strcpy(tag[nt], "MaxNumNgbDeviation");
        addr[nt] = &All.MaxNumNgbDeviation;
        id[nt++] = REAL;
#endif

      strcpy(tag[nt], "ComovingIntegrationOn");
      strcpy(alternate_tag[nt], "Cosmological_Simulation_On");
      addr[nt] = &All.ComovingIntegrationOn;
      id[nt++] = INT;

      strcpy(tag[nt], "ICFormat");
      strcpy(alternate_tag[nt], "Initial_Conditions_Format");
      addr[nt] = &All.ICFormat;
      id[nt++] = INT;

      strcpy(tag[nt], "SnapFormat");
      strcpy(alternate_tag[nt], "Snapshot_Format");
      addr[nt] = &All.SnapFormat;
      id[nt++] = INT;

      strcpy(tag[nt], "NumFilesPerSnapshot");
      strcpy(alternate_tag[nt], "Number_of_Files_per_Snapshot");
      addr[nt] = &All.NumFilesPerSnapshot;
      id[nt++] = INT;

      strcpy(tag[nt], "NumFilesWrittenInParallel");
      strcpy(alternate_tag[nt], "Number_of_Files_Written_in_Parallel");
      addr[nt] = &All.NumFilesWrittenInParallel;
      id[nt++] = INT;

#ifdef COOL_GRACKLE
        strcpy(tag[nt], "GrackleDataFile");
        addr[nt] = All.GrackleDataFile;
        strcap[nt] = sizeof(All.GrackleDataFile);
        id[nt++] = STRING;
#endif

#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
        strcpy(tag[nt], "StellarTablesFile");
        addr[nt] = All.StellarTablesFile;
        strcap[nt] = sizeof(All.StellarTablesFile);
        id[nt++] = STRING;
#endif
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
        strcpy(tag[nt], "PhotoionMaxSearchRadius");
        addr[nt] = &All.PhotoionMaxSearchRadius;
        id[nt++] = REAL;
        strcpy(tag[nt], "PhotoionMaxTimestep");
        addr[nt] = &All.PhotoionMaxTimestep;
        id[nt++] = REAL;
#endif
#if defined(GALSF_RESOLVEDISM) && defined(GALSF_FB_MECHANICAL)
        strcpy(tag[nt], "MaxStellarTimestep");
        addr[nt] = &All.MaxStellarTimestep;
        id[nt++] = REAL;
#endif

#ifdef NUCLEAR_NETWORK
        strcpy(tag[nt], "NuclearNetworkDataFile");
        addr[nt] = All.NuclearNetworkDataFile;
        strcap[nt] = sizeof(All.NuclearNetworkDataFile);
        id[nt++] = STRING;

        strcpy(tag[nt], "NuclearBurningFloor_T");
        addr[nt] = &All.NuclearBurningFloor_T;
        id[nt++] = REAL;

        strcpy(tag[nt], "NuclearBurningFloor_rho");
        addr[nt] = &All.NuclearBurningFloor_rho;
        id[nt++] = REAL;

        strcpy(tag[nt], "NuclearNSE_T_threshold");
        addr[nt] = &All.NuclearNSE_T_threshold;
        id[nt++] = REAL;
#endif

      strcpy(tag[nt], "TimeLimitCPU");
      strcpy(alternate_tag[nt], "MaxSimulationWallTime_in_Seconds");
      addr[nt] = &All.TimeLimitCPU;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningHalo");
      strcpy(alternate_tag[nt], "Softening_Type1");
      addr[nt] = &All.SofteningHalo;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningDisk");
      strcpy(alternate_tag[nt], "Softening_Type2");
      addr[nt] = &All.SofteningDisk;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningBulge");
      strcpy(alternate_tag[nt], "Softening_Type3");
      addr[nt] = &All.SofteningBulge;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningGas");
      strcpy(alternate_tag[nt], "Softening_Type0");
      addr[nt] = &All.SofteningGas;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningStars");
      strcpy(alternate_tag[nt], "Softening_Type4");
      addr[nt] = &All.SofteningStars;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningBndry");
      strcpy(alternate_tag[nt], "Softening_Type5");
      addr[nt] = &All.SofteningBndry;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningHaloMaxPhys");
      strcpy(alternate_tag[nt], "Softening_Type1_MaxPhysLimit");
      addr[nt] = &All.SofteningHaloMaxPhys;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningDiskMaxPhys");
      strcpy(alternate_tag[nt], "Softening_Type2_MaxPhysLimit");
      addr[nt] = &All.SofteningDiskMaxPhys;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningBulgeMaxPhys");
      strcpy(alternate_tag[nt], "Softening_Type3_MaxPhysLimit");
      addr[nt] = &All.SofteningBulgeMaxPhys;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningGasMaxPhys");
      strcpy(alternate_tag[nt], "Softening_Type0_MaxPhysLimit");
      addr[nt] = &All.SofteningGasMaxPhys;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningStarsMaxPhys");
      strcpy(alternate_tag[nt], "Softening_Type4_MaxPhysLimit");
      addr[nt] = &All.SofteningStarsMaxPhys;
      id[nt++] = REAL;

      strcpy(tag[nt], "SofteningBndryMaxPhys");
      strcpy(alternate_tag[nt], "Softening_Type5_MaxPhysLimit");
      addr[nt] = &All.SofteningBndryMaxPhys;
      id[nt++] = REAL;

      strcpy(tag[nt], "CommChunkSize");
      strcpy(alternate_tag[nt], "MPI_Comm_Chunk_Size_in_MB");
      addr[nt] = &All.CommChunkSize;
      id[nt++] = REAL;

      strcpy(tag[nt], "PartAllocFactor");
      strcpy(alternate_tag[nt], "ParticleNumberMemoryImbalance_Limit");
      addr[nt] = &All.PartAllocFactor;
      id[nt++] = REAL;

      strcpy(tag[nt], "GravityConstantInternal");
      strcpy(alternate_tag[nt], "GravityConstant_inCodeUnits");
      addr[nt] = &All.G;
      id[nt++] = REAL;

      strcpy(tag[nt], "InitGasTemp");
      strcpy(alternate_tag[nt], "Initial_Gas_Temperature");
      addr[nt] = &All.InitGasTemp;
      id[nt++] = REAL;

      strcpy(tag[nt], "MinGasTemp");
      strcpy(alternate_tag[nt], "Minimum_Gas_Temperature");
      addr[nt] = &All.MinGasTemp;
      id[nt++] = REAL;

#ifdef HYDRO_MULTIFLUID_DM_COOLING
      strcpy(tag[nt], "ADM_FineStructure");      addr[nt] = &All.ADM_FineStructure;      id[nt++] = REAL;
      strcpy(tag[nt], "ADM_ProtonMass");         addr[nt] = &All.ADM_ProtonMass;         id[nt++] = REAL;
      strcpy(tag[nt], "ADM_ElectronMass");       addr[nt] = &All.ADM_ElectronMass;       id[nt++] = REAL;
      strcpy(tag[nt], "ADM_MolecularFraction");  addr[nt] = &All.ADM_MolecularFraction;  id[nt++] = REAL;
#endif

#ifdef COOL_DISK_BETA
      strcpy(tag[nt], "BetaCool_Beta");
      addr[nt] = &All.BetaCool_Beta;
      id[nt++] = REAL;

      strcpy(tag[nt], "BetaCool_Tirr");
      addr[nt] = &All.BetaCool_Tirr;
      id[nt++] = REAL;
#endif
#ifdef COOL_PLANET_HEATING
      strcpy(tag[nt], "PlanetHeating_RadQ0_cgs");
      addr[nt] = &All.PlanetHeating_RadQ0_cgs;
      id[nt++] = REAL;

      strcpy(tag[nt], "PlanetHeating_RadTau_cgs");
      addr[nt] = &All.PlanetHeating_RadTau_cgs;
      id[nt++] = REAL;

      strcpy(tag[nt], "PlanetHeating_AccQ0_cgs");
      addr[nt] = &All.PlanetHeating_AccQ0_cgs;
      id[nt++] = REAL;
#endif

#if defined(GRAIN_FLUID) && defined(GRAIN_FLUID_PROMOTION)
      strcpy(tag[nt], "GrainPromotion_MassThresh_cgs");
      addr[nt] = &All.GrainPromotion_MassThresh_cgs;
      id[nt++] = REAL;

      strcpy(tag[nt], "GrainPromotion_DustGasRatioThresh");
      addr[nt] = &All.GrainPromotion_DustGasRatioThresh;
      id[nt++] = REAL;
#endif
#ifdef GRAIN_EVOLUTION
      strcpy(tag[nt], "GrainEvolution_StickingCoeff");
      addr[nt] = &All.GrainEvolution_StickingCoeff;
      id[nt++] = REAL;

      strcpy(tag[nt], "GrainEvolution_VelThreshFrag");
      addr[nt] = &All.GrainEvolution_VelThreshFrag;
      id[nt++] = REAL;

      strcpy(tag[nt], "GrainEvolution_VelThreshShat");
      addr[nt] = &All.GrainEvolution_VelThreshShat;
      id[nt++] = REAL;

      strcpy(tag[nt], "GrainEvolution_ThermalSputteringScaling");
      addr[nt] = &All.GrainEvolution_ThermalSputteringScaling;
      id[nt++] = REAL;
#endif

#ifdef DM_SCALARFIELD_SCREENING
      strcpy(tag[nt], "ScalarBeta");
      addr[nt] = &All.ScalarBeta;
      id[nt++] = REAL;

      strcpy(tag[nt], "ScalarScreeningLength");
      addr[nt] = &All.ScalarScreeningLength;
      id[nt++] = REAL;
#endif

#ifdef COSMIC_RAY_FLUID
      strcpy(tag[nt], "CosmicRayDiffusionCoeff");
      addr[nt] = &All.CosmicRayDiffusionCoeff;
        id[nt++] = REAL;
#endif


#if (defined(SINK_PARTICLES) || defined(GALSF_SUBGRID_WINDS)) && defined(FOF)
      strcpy(tag[nt], "TimeBetOnTheFlyFoF");
      addr[nt] = &All.TimeBetOnTheFlyFoF;
      id[nt++] = REAL;
#endif

#ifdef SINK_PARTICLES
        strcpy(tag[nt], "SinkAccretionFactor");
        addr[nt] = &All.SinkAccretionFactor;
        id[nt++] = REAL;

        strcpy(tag[nt], "SinkEddingtonFactor");
        addr[nt] = &All.SinkEddingtonFactor;
        id[nt++] = REAL;

        strcpy(tag[nt], "SeedSinkMass");
        addr[nt] = &All.SeedSinkMass;
        id[nt++] = REAL;

        strcpy(tag[nt], "SinkNgbFactor");
        addr[nt] = &All.SinkNgbFactor;
        id[nt++] = REAL;

        strcpy(tag[nt], "SinkMaxAccretionRadius");
        addr[nt] = &All.SinkMaxAccretionRadius;
        id[nt++] = REAL;

        strcpy(tag[nt], "SinkRadiativeEfficiency");
        addr[nt] = &All.SinkRadiativeEfficiency;
        id[nt++] = REAL;

        strcpy(tag[nt], "SinkFeedbackFactor");
        addr[nt] = &All.SinkFeedbackFactor;
        id[nt++] = REAL;

#if defined(SINK_SEED_FROM_FOF) || defined(SINK_SEED_FROM_LOCALGAS)
        strcpy(tag[nt], "SeedSinkMassSigma");
        addr[nt] = &All.SeedSinkMassSigma;
        id[nt++] = REAL;

        strcpy(tag[nt], "SeedSinkMinRedshift");
        addr[nt] = &All.SeedSinkMinRedshift;
        id[nt++] = REAL;

#ifdef SINK_SEED_FROM_LOCALGAS
        strcpy(tag[nt], "SeedSinkPerUnitMass");
        addr[nt] = &All.SeedSinkPerUnitMass;
        id[nt++] = REAL;
#endif
#endif

#ifdef SINK_ALPHADISK_ACCRETION
        strcpy(tag[nt], "SeedReservoirMass");
        addr[nt] = &All.SeedReservoirMass;
        id[nt++] = REAL;
#endif

#ifdef SINK_SEED_FROM_FOF
        strcpy(tag[nt], "MinFoFMassForNewSeed");
        addr[nt] = &All.MinFoFMassForNewSeed;
        id[nt++] = REAL;
#endif

#if defined(SINK_WIND_KICK) || defined(SINK_WIND_SPAWN)
        strcpy(tag[nt],"Sink_accreted_fraction");
        strcpy(alternate_tag[nt], "Sink_f_accretion");
        addr[nt] = &All.Sink_accreted_fraction;
        id[nt++] = REAL;

        strcpy(tag[nt],"Sink_outflow_velocity");
        strcpy(alternate_tag[nt], "Sink_v_outflow");
        addr[nt] = &All.Sink_outflow_velocity;
        id[nt++] = REAL;
#endif

#if defined(SINGLE_STAR_FB_JETS)
        strcpy(tag[nt],"Sink_outflow_jetlaunchvelscaling");
        strcpy(alternate_tag[nt], "Sink_f_launch_v");
        addr[nt] = &All.Sink_outflow_jetlaunchvelscaling;
        id[nt++] = REAL;
#endif

#if defined(SINK_COSMIC_RAYS)
        strcpy(tag[nt],"Sink_CosmicRay_Injection_Efficiency");
        strcpy(alternate_tag[nt], "Sink_CosmicRay_Injection_Efficiency");
        addr[nt] = &All.Sink_CosmicRay_Injection_Efficiency;
        id[nt++] = REAL;
#endif


#ifdef SINK_WIND_SPAWN
        strcpy(tag[nt], "Sink_outflow_temperature");
        strcpy(alternate_tag[nt], "Cell_Spawn_Temperature");
        addr[nt] = &All.Sink_outflow_temperature;
        id[nt++] = REAL;
        strcpy(tag[nt], "Sink_outflow_particlemass");
        strcpy(alternate_tag[nt], "Cell_Spawn_Mass_ratio");
        addr[nt] = &All.Sink_outflow_particlemass;
        id[nt++] = REAL;
#ifdef SINGLE_STAR_FB_WINDS
        strcpy(tag[nt], "Cell_Spawn_Mass_ratio_MS");
        strcpy(alternate_tag[nt], "Sink_outflow_particlemass_MS");
        addr[nt] = &All.Cell_Spawn_Mass_ratio_MS;
        id[nt++] = REAL;
#endif
#endif

#ifdef SINK_PHOTONMOMENTUM
        strcpy(tag[nt],"Sink_FluxMomentumFactor");
        strcpy(alternate_tag[nt], "Sink_Rad_MomentumFactor");
        addr[nt] = &All.Sink_Rad_MomentumFactor;
        id[nt++] = REAL;
#endif

#endif /* SINK_PARTICLES */


#ifdef GALSF
#ifndef GALSF_EFFECTIVE_EQS
      strcpy(tag[nt], "CritPhysDensity");
      addr[nt] = &All.CritPhysDensity;
      id[nt++] = REAL;

      strcpy(tag[nt], "SfEffPerFreeFall");
      addr[nt] = &All.MaxSfrTimescale;
      id[nt++] = REAL;
      /* for historical reasons, we need to convert to "MaxSfrTimescale",
            defined as the SF timescale in code units at the critical physical
            density given above. use the dimensionless SfEffPerFreeFall
            to calculate this */
#endif

#ifdef GALSF_EFFECTIVE_EQS
      strcpy(tag[nt], "FactorSN");
      addr[nt] = &All.FactorSN;
      id[nt++] = REAL;

      strcpy(tag[nt], "MaxSfrTimescale");
      addr[nt] = &All.MaxSfrTimescale;
      id[nt++] = REAL;

      strcpy(tag[nt], "FactorEVP");
      addr[nt] = &All.FactorEVP;
      id[nt++] = REAL;

      strcpy(tag[nt], "TempSupernova");
      addr[nt] = &All.TempSupernova;
      id[nt++] = REAL;

      strcpy(tag[nt], "TempClouds");
      addr[nt] = &All.TempClouds;
      id[nt++] = REAL;
#endif
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
      strcpy(tag[nt], "IMFSampleMinMass");
      addr[nt] = &All.IMFSampleMinMass;
      id[nt++] = REAL;

      strcpy(tag[nt], "IMFSampleMaxMass");
      addr[nt] = &All.IMFSampleMaxMass;
      id[nt++] = REAL;

      strcpy(tag[nt], "SingleStarsRNGRealisation");
      addr[nt] = &All.SingleStarsRNGRealisation;
      id[nt++] = INT;
#endif
#ifdef GALSF_RESOLVEDISM_SF_CRITERION
      strcpy(tag[nt], "FacSfThreshMJ");
      addr[nt] = &All.FacSfThreshMJ;
      id[nt++] = REAL;

      strcpy(tag[nt], "SFCooldownFreeFallFraction");
      addr[nt] = &All.SFCooldownFreeFallFraction;
      id[nt++] = REAL;
#endif
#ifdef GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF
      strcpy(tag[nt], "nHcutoffSF");
      addr[nt] = &All.nHcutoffSF;
      id[nt++] = REAL;
#endif


#ifdef GALSF_SUBGRID_WINDS
      strcpy(tag[nt], "WindEfficiency");
      addr[nt] = &All.WindEfficiency;
      id[nt++] = REAL;

      strcpy(tag[nt], "WindEnergyFraction");
      addr[nt] = &All.WindEnergyFraction;
      id[nt++] = REAL;

      strcpy(tag[nt], "WindFreeTravelMaxTime");
      addr[nt] = &All.WindFreeTravelMaxTimeFactor;
      id[nt++] = REAL;

      strcpy(tag[nt], "WindFreeTravelDensFac");
      addr[nt] = &All.WindFreeTravelDensFac;
      id[nt++] = REAL;

#if (GALSF_SUBGRID_WIND_SCALING>0)
      strcpy(tag[nt], "VariableWindVelFactor");
      addr[nt] = &All.VariableWindVelFactor;
      id[nt++] = REAL;

      strcpy(tag[nt], "VariableWindSpecMomentum");
      addr[nt] = &All.VariableWindSpecMomentum;
      id[nt++] = REAL;
#endif
#endif // GALSF_SUBGRID_WINDS

#endif

#ifdef GALSF_EFFECTIVE_EQS
      strcpy(tag[nt], "FactorForSofterEQS");
      addr[nt] = &All.FactorForSofterEQS;
      id[nt++] = REAL;
#endif
#ifdef GR_TABULATED_COSMOLOGY
#ifndef GR_TABULATED_COSMOLOGY_W
      strcpy(tag[nt], "DarkEnergyConstantW");
      addr[nt] = &All.DarkEnergyConstantW;
      id[nt++] = REAL;
#endif
#endif

#ifdef GR_TABULATED_COSMOLOGY
#if defined(GR_TABULATED_COSMOLOGY_W) || defined(GR_TABULATED_COSMOLOGY_G) || defined(GR_TABULATED_COSMOLOGY_H)
      strcpy(tag[nt], "TabulatedCosmologyFile");
      addr[nt] = All.TabulatedCosmologyFile;
      strcap[nt] = sizeof(All.TabulatedCosmologyFile);
      id[nt++] = STRING;
#endif
#endif

#ifdef TURB_DIFFUSION
      strcpy(tag[nt], "TurbDiffusionCoefficient");
      addr[nt] = &All.TurbDiffusion_Coefficient;
      id[nt++] = REAL;

#ifdef TURB_DIFF_DYNAMIC
      strcpy(tag[nt], "TurbDynamicDiffFac");
      addr[nt] = &All.TurbDynamicDiffFac;
      id[nt++] = REAL;
        /*
      strcpy(tag[nt], "TurbDynamicDiffIterations");
      addr[nt] = &All.TurbDynamicDiffIterations;
      id[nt++] = INT;
         */
      strcpy(tag[nt], "TurbDynamicDiffSmoothing");
      addr[nt] = &All.TurbDynamicDiffSmoothing;
      id[nt++] = REAL;

      strcpy(tag[nt], "TurbDynamicDiffMax");
      addr[nt] = &All.TurbDynamicDiffMax;
      id[nt++] = REAL;
#endif
#endif


#if defined(CONDUCTION)
        strcpy(tag[nt], "ConductionCoeff");
        addr[nt] = &All.ConductionCoeff;
        id[nt++] = REAL;
#endif

#if defined(VISCOSITY)
        strcpy(tag[nt], "ShearViscosityCoeff");
        addr[nt] = &All.ShearViscosityCoeff;
        id[nt++] = REAL;

        strcpy(tag[nt], "BulkViscosityCoeff");
        addr[nt] = &All.BulkViscosityCoeff;
        id[nt++] = REAL;
#endif


#if defined(GENERAL_RELATIVITY) && (GR_METRIC==1)
      strcpy(tag[nt], "GR_Mass");
      addr[nt] = All.MetricParams;
      id[nt++] = REAL;

      strcpy(tag[nt], "GR_Spin");
      addr[nt] = All.MetricParams+1;
      id[nt++] = REAL;
#endif
#if defined(GENERAL_RELATIVITY) && (GR_METRIC<0)
      strcpy(tag[nt], "GR_MetricTableFile");
      addr[nt] = All.GR_MetricTableFile;
      strcap[nt] = sizeof(All.GR_MetricTableFile);
      id[nt++] = STRING;
#endif

#ifdef MAGNETIC
#ifdef MHD_B_SET_IN_PARAMS
      strcpy(tag[nt], "BiniX");
      strcpy(alternate_tag[nt], "B_initial_x");
      addr[nt] = &All.BiniX;
      id[nt++] = REAL;

      strcpy(tag[nt], "BiniY");
      strcpy(alternate_tag[nt], "B_initial_y");
      addr[nt] = &All.BiniY;
      id[nt++] = REAL;

      strcpy(tag[nt], "BiniZ");
      strcpy(alternate_tag[nt], "B_initial_z");
      addr[nt] = &All.BiniZ;
      id[nt++] = REAL;
#endif
#endif /* MAGNETIC */

#ifdef SINK_WIND_SPAWN_SET_BFIELD_POLTOR
      strcpy(tag[nt], "Sink_spawn_injection_radius");
      addr[nt] = &All.Sink_spawn_injectionradius;
      id[nt++] = REAL;

      strcpy(tag[nt], "Sink_spawn_poloidal_B");
      addr[nt] = &All.B_spawn_pol;
      id[nt++] = REAL;

      strcpy(tag[nt], "Sink_spawn_toroidal_B");
      addr[nt] = &All.B_spawn_tor;
      id[nt++] = REAL;
#endif
#ifdef SINK_WIND_SPAWN_SET_JET_PRECESSION
      strcpy(tag[nt], "Sink_jet_precession_degree");
      addr[nt] = &All.Sink_jet_precess_degree;
      id[nt++] = REAL;

      strcpy(tag[nt], "Sink_jet_precession_period");
      addr[nt] = &All.Sink_jet_precess_period;
      id[nt++] = REAL;
#endif

#if defined(EOS_TABULATED) && !defined(EOS_ANEOS)
        strcpy(tag[nt], "EosTable");
        addr[nt] = All.EosTable;
        strcap[nt] = sizeof(All.EosTable);
        id[nt++] = STRING;
#endif

#ifdef EOS_TILLOTSON
        strcpy(tag[nt], "Tillotson_EOS_params_a");
        addr[nt] = &All.Tillotson_EOS_params[0][0];
        id[nt++] = REAL;

        strcpy(tag[nt], "Tillotson_EOS_params_b");
        addr[nt] = &All.Tillotson_EOS_params[0][1];
        id[nt++] = REAL;

        strcpy(tag[nt], "Tillotson_EOS_params_u_0");
        addr[nt] = &All.Tillotson_EOS_params[0][2];
        id[nt++] = REAL;

        strcpy(tag[nt], "Tillotson_EOS_params_rho_0");
        addr[nt] = &All.Tillotson_EOS_params[0][3];
        id[nt++] = REAL;

        strcpy(tag[nt], "Tillotson_EOS_params_A");
        addr[nt] = &All.Tillotson_EOS_params[0][4];
        id[nt++] = REAL;

        strcpy(tag[nt], "Tillotson_EOS_params_B");
        addr[nt] = &All.Tillotson_EOS_params[0][5];
        id[nt++] = REAL;

        strcpy(tag[nt], "Tillotson_EOS_params_u_s");
        addr[nt] = &All.Tillotson_EOS_params[0][6];
        id[nt++] = REAL;

        strcpy(tag[nt], "Tillotson_EOS_params_u_s_prime");
        addr[nt] = &All.Tillotson_EOS_params[0][7];
        id[nt++] = REAL;

        strcpy(tag[nt], "Tillotson_EOS_params_alpha");
        addr[nt] = &All.Tillotson_EOS_params[0][8];
        id[nt++] = REAL;

        strcpy(tag[nt], "Tillotson_EOS_params_beta");
        addr[nt] = &All.Tillotson_EOS_params[0][9];
        id[nt++] = REAL;
#endif

#ifdef EOS_ANEOS
        strcpy(tag[nt], "AneosNumMaterials");
        addr[nt] = &All.AneosNumMaterials;
        id[nt++] = INT;

        for(int aneos_k = 0; aneos_k < EOS_ANEOS_MAX_MATERIALS; aneos_k++) {
            if(nt >= MAXTAGS) {printf("Parameter registry full at AneosTable%d (room for %d tags: raise MAXTAGS in begrun.cc)\n", aneos_k, MAXTAGS); errorFlag = 1; break;}
            char aneos_tagname[64];
            snprintf(aneos_tagname, sizeof(aneos_tagname), "AneosTable%d", aneos_k);
            strcpy(tag[nt], aneos_tagname);
            addr[nt] = All.AneosTableFiles[aneos_k];
            strcap[nt] = sizeof(All.AneosTableFiles[aneos_k]);
            id[nt++] = STRING;
        }
#endif

#ifdef EOS_ELASTIC
        /* the custom solid material (CompositionType 0 of a Tillotson or plain elastic build); optional, refused in init() if cells use it incomplete */
        strcpy(tag[nt], "SolidMaterial_ShearModulus");
        strcpy(alternate_tag[nt], "Tillotson_EOS_params_mu");
        addr[nt] = &All.SolidMaterialCustom.ShearModulus;
        id[nt++] = REAL;

        strcpy(tag[nt], "SolidMaterial_YieldStrength");
        strcpy(alternate_tag[nt], "Tillotson_EOS_params_Y0");
        addr[nt] = &All.SolidMaterialCustom.YieldStrength;
        id[nt++] = REAL;
#ifdef EOS_DAMAGE_POROSITY
        {
            const char *names[8] = {"WeibullK", "WeibullM", "InternalFriction", "Cohesion", "YieldStrengthMax", "InitialDistention", "CrushPressureElastic", "CrushPressureSolid"};
            double *fields[8] = {&All.SolidMaterialCustom.WeibullK, &All.SolidMaterialCustom.WeibullM, &All.SolidMaterialCustom.InternalFriction,
                                 &All.SolidMaterialCustom.Cohesion, &All.SolidMaterialCustom.YieldStrengthMax,
                                 &All.SolidMaterialCustom.InitialDistention, &All.SolidMaterialCustom.CrushPressureElastic, &All.SolidMaterialCustom.CrushPressureSolid};
            for(int k_f = 0; k_f < 8; k_f++) {snprintf(tag[nt], sizeof(tag[nt]), "SolidMaterial_%s", names[k_f]); addr[nt] = fields[k_f]; id[nt++] = REAL;}
            strcpy(tag[nt], "SolidMaterial_FractureActivation"); addr[nt] = &All.SolidMaterialCustom.FractureActivation; id[nt++] = REAL;
#if (NUMDIMS < 3)
            strcpy(tag[nt], "FractureOutOfPlaneExtent"); addr[nt] = &All.FractureOutOfPlaneExtent; id[nt++] = REAL;
#endif
            for(int k_p = 1; k_p < N_TILLOTSON_MATERIALS; k_p++) {snprintf(tag[nt], sizeof(tag[nt]), "SolidMaterialPreset%d_FractureActivation", k_p); addr[nt] = &All.SolidMaterialPresetFractureActivation[k_p]; id[nt++] = REAL;}
#if ((EOS_DAMAGE_POROSITY) & 4)
            {
                const char *porosity_names[3] = {"InitialDistention", "CrushPressureElastic", "CrushPressureSolid"};
                for(int k_p = 1; k_p < N_TILLOTSON_MATERIALS; k_p++) {for(int k_f = 0; k_f < 3; k_f++) {snprintf(tag[nt], sizeof(tag[nt]), "SolidMaterialPreset%d_%s", k_p, porosity_names[k_f]); addr[nt] = &All.SolidMaterialPresetPorosity[k_p][k_f]; id[nt++] = REAL;}}
            }
#endif
        }
#endif
#ifdef EOS_ELASTIC_MELT
        /* thermal softening (melt) and molten cavitation: the custom material and each preset (not given: resolved in solid_material_resolve) */
    static const char *solid_strength_model_names[N_SOLID_STRENGTH_MODEL_INPUTS] = {"MeltModel", "MeltSpecificEnergy", "MeltTemperature0", "MeltSimonA", "MeltSimonC",
                                                                                 "MeltOhnakaXi", "CavitationStrength"};
        for(int k_f = 0; k_f < N_SOLID_STRENGTH_MODEL_INPUTS; k_f++) {snprintf(tag[nt], sizeof(tag[nt]), "SolidMaterial_%s", solid_strength_model_names[k_f]); addr[nt] = &((double *)&All.SolidStrengthModelCustom)[k_f]; id[nt++] = REAL;}
        for(int k_p = 1; k_p < N_TILLOTSON_MATERIALS; k_p++) {for(int k_f = 0; k_f < N_SOLID_STRENGTH_MODEL_INPUTS; k_f++) {
            snprintf(tag[nt], sizeof(tag[nt]), "SolidMaterialPreset%d_%s", k_p, solid_strength_model_names[k_f]); addr[nt] = &((double *)&All.SolidStrengthModelPreset[k_p])[k_f]; id[nt++] = REAL;}}
#endif
#ifdef EOS_ANEOS
        /* per ANEOS table: the solid material it names (preset 1-6, or 0 = its own values below) */
        for(int aneos_k = 0; aneos_k < EOS_ANEOS_MAX_MATERIALS; aneos_k++) {
            if(nt + 17 > MAXTAGS) {printf("Parameter registry full at AneosTable%d_* (room for %d tags: raise MAXTAGS in begrun.cc)\n", aneos_k, MAXTAGS); errorFlag = 1; break;} /* at most 17 per table below */
            struct solid_material *custom = &All.AneosSolidMaterialCustom[aneos_k];
            snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_SolidMaterial", aneos_k); addr[nt] = &All.AneosSolidMaterialChoice[aneos_k]; id[nt++] = INT;
            snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_ShearModulus", aneos_k); addr[nt] = &custom->ShearModulus; id[nt++] = REAL;
            snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_YieldStrength", aneos_k); addr[nt] = &custom->YieldStrength; id[nt++] = REAL;
#ifdef EOS_DAMAGE_POROSITY
            snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_WeibullK", aneos_k); addr[nt] = &custom->WeibullK; id[nt++] = REAL;
            snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_WeibullM", aneos_k); addr[nt] = &custom->WeibullM; id[nt++] = REAL;
            snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_InternalFriction", aneos_k); addr[nt] = &custom->InternalFriction; id[nt++] = REAL;
            snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_Cohesion", aneos_k); addr[nt] = &custom->Cohesion; id[nt++] = REAL;
            snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_YieldStrengthMax", aneos_k); addr[nt] = &custom->YieldStrengthMax; id[nt++] = REAL;
            snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_ReferenceDensity", aneos_k); addr[nt] = &custom->ReferenceDensity; id[nt++] = REAL;
            snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_FractureActivation", aneos_k); addr[nt] = &custom->FractureActivation; id[nt++] = REAL;
#endif
#ifdef EOS_ELASTIC_MELT
            for(int k_f = 0; k_f < N_SOLID_STRENGTH_MODEL_INPUTS; k_f++) {snprintf(tag[nt], sizeof(tag[nt]), "AneosTable%d_%s", aneos_k, solid_strength_model_names[k_f]); addr[nt] = &((double *)&All.AneosSolidStrengthModel[aneos_k])[k_f]; id[nt++] = REAL;}
#endif
        }
#endif
#endif

#if defined(RT_CHEM_PHOTOION) && !(defined(GALSF_FB_FIRE_RT_HIIHEATING) || defined(GALSF))
        strcpy(tag[nt], "IonizingLuminosityPerSolarMass_cgs");
        addr[nt] = &All.IonizingLuminosityPerSolarMass_cgs;
        id[nt++] = REAL;

        strcpy(tag[nt], "star_Teff");
        addr[nt] = &All.star_Teff;
        id[nt++] = REAL;
#endif

#ifdef RT_ISRF_BACKGROUND
	strcpy(tag[nt], "InterstellarRadiationFieldStrength");
	strcpy(alternate_tag[nt], "ISRF");
        addr[nt] = &All.InterstellarRadiationFieldStrength;
        id[nt++] = REAL;

	strcpy(tag[nt], "Redshift_RT_Background");
	strcpy(alternate_tag[nt], "z_background");
        addr[nt] = &All.RadiationBackgroundRedshift;
        id[nt++] = REAL;
#endif
#ifdef RT_INFRARED
    strcpy(tag[nt], "InitRadiationTemp");
	strcpy(alternate_tag[nt], "InitRadTemp");
    addr[nt] = &All.InitRadiationTemp;
    id[nt++] = REAL;
#endif

#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
        strcpy(tag[nt], "AGS_DesNumNgb");
        strcpy(alternate_tag[nt], "AdaptGravSoft_Effective_NeighborNumber");
        addr[nt] = &All.AGS_DesNumNgb;
        id[nt++] = REAL;

#ifdef DEVELOPER_MODE
        strcpy(tag[nt], "AGS_MaxNumNgbDeviation");
        addr[nt] = &All.AGS_MaxNumNgbDeviation;
        id[nt++] = REAL;
#endif
#endif

#ifdef DM_FUZZY
        strcpy(tag[nt], "FuzzyDM_Mass_in_eV");
        addr[nt] = &All.ScalarField_hbar_over_mass;
        id[nt++] = REAL;
#endif

#ifdef TURB_DRIVING

#if defined(TURB_DRIVING_SPECTRUMGRID)
        strcpy(tag[nt], "TimeBetTurbSpectrum"); // time (code) between evaluations of turb pwrspec
        strcpy(alternate_tag[nt], "TurbDrive_TimeBetTurbSpectrum");
        addr[nt] = &All.TimeBetTurbSpectrum;
        id[nt++] = REAL;
#endif

        strcpy(tag[nt], "ST_decay"); // decay time for driving-mode phase correlations
        strcpy(alternate_tag[nt], "TurbDrive_CoherenceTime");
        addr[nt] = &All.TurbDriving_Global_DecayTime;
        id[nt++] = REAL;

        strcpy(tag[nt], "ST_energy"); // energy of driving-scale modes: sets norm of turb (?)
        strcpy(alternate_tag[nt], "TurbDrive_ApproxRMSVturb");
        addr[nt] = &All.TurbDriving_Global_AccelerationPowerVariable;
        id[nt++] = REAL;

        strcpy(tag[nt], "ST_DtFreq"); // time interval for driving updates (set by hand)
        strcpy(alternate_tag[nt], "TurbDrive_TimeBetweenTurbUpdates");
        addr[nt] = &All.TurbDriving_Global_DtTurbUpdates;
        id[nt++] = REAL;

        strcpy(tag[nt], "ST_Kmin"); // minimum driving-k: should be ~2.*M_PI/All.BoxSize
        strcpy(alternate_tag[nt], "TurbDrive_MaxWavelength"); // should be <= BoxSize
        addr[nt] = &All.TurbDriving_Global_DrivingScaleKMinVar;
        id[nt++] = REAL;

        strcpy(tag[nt], "ST_Kmax"); // maximum driving-k: set to couple times Kmin or more if more cascade desired
        strcpy(alternate_tag[nt], "TurbDrive_MinWavelength"); // should be < MaxWavelength
        addr[nt] = &All.TurbDriving_Global_DrivingScaleKMaxVar;
        id[nt++] = REAL;

        strcpy(tag[nt], "ST_SolWeight"); // fractional wt of solenoidal modes (wt*curl + (1-wt)*div)
        strcpy(alternate_tag[nt], "TurbDrive_SolenoidalFraction");
        addr[nt] = &All.TurbDriving_Global_SolenoidalFraction;
        id[nt++] = REAL;

        strcpy(tag[nt], "ST_SpectForm"); // driving pwr-spec: 0=Ek~k^-1; 1=sharp-peak at kc; 2=Ek~k^(-5/3); 3=Ek~k^-2
        strcpy(alternate_tag[nt], "TurbDrive_DrivingSpectrum");
        addr[nt] = &All.TurbDriving_Global_DrivingSpectrumKey;
        id[nt++] = INT;

        strcpy(tag[nt], "ST_Seed"); // random number seed for modes
        strcpy(alternate_tag[nt], "TurbDrive_RandomNumberSeed");
        addr[nt] = &All.TurbDriving_Global_DrivingRandomNumberKey;
        id[nt++] = INT;

#ifdef TURB_DRIVING_TARGET_SIGMA
        strcpy(tag[nt], "TurbDrive_TargetSigma_Radius"); // gas within this distance of the box centre is measured (code units); <= 0: all gas
        strcpy(alternate_tag[nt], "TurbDrive_TargetSigma_Radius");
        addr[nt] = &All.TurbDriving_TargetSigma_Radius;
        id[nt++] = REAL;

        strcpy(tag[nt], "TurbDrive_TargetSigma_Kp"); // proportional gain of the rms-velocity loop
        strcpy(alternate_tag[nt], "TurbDrive_TargetSigma_Kp");
        addr[nt] = &All.TurbDriving_TargetSigma_Kp;
        id[nt++] = REAL;

        strcpy(tag[nt], "TurbDrive_TargetSigma_Ti"); // integral time of the loop, in units of TurbDrive_MaxWavelength/TurbDrive_ApproxRMSVturb; <= 0 disables
        strcpy(alternate_tag[nt], "TurbDrive_TargetSigma_Ti");
        addr[nt] = &All.TurbDriving_TargetSigma_Ti;
        id[nt++] = REAL;
#endif

        /* Andreas Bauer's paper on turbulence:
         // sub-sonic (Mach~0.3) test: //
         ST_decay        1.
         ST_energy       0.0002 (sigma=0.014)
         ST_DtFreq       0.005
         ST_Kmin         6.27
         ST_Kmax         12.57
         ST_SolWeight    1.
         ST_AmplFac      1.
         ST_Seed         42
         ST_SpectForm    2

         // trans-sonic (Mach~1.2/3.5) test: //
         ST_decay        0.5
         ST_energy       0.21 (sigma=0.21-3.0)
         ST_DtFreq       0.005
         ST_Kmin         6.27
         ST_Kmax         12.57
         ST_SolWeight    1.
         ST_AmplFac      1.
         ST_Seed         42
         ST_SpectForm    2

         // super-sonic (Mach~8.4) test: //
         ST_decay        0.05
         ST_energy       25.0 (sigma=12.247)
         ST_DtFreq       0.005
         ST_Kmin         6.27
         ST_Kmax         18.85
         ST_SolWeight    1.
         ST_AmplFac      1.
         ST_Seed         42
         ST_SpectForm    1
         */
#endif

#ifdef CHIMES
      strcpy(tag[nt], "Chimes_data_path");
      addr[nt] = ChimesDataPath;
      strcap[nt] = sizeof(ChimesDataPath);
      id[nt++] = STRING;

      strcpy(tag[nt], "PhotoIonTable");
      addr[nt] = ChimesPhotoIonTable;
      strcap[nt] = sizeof(ChimesPhotoIonTable);
      id[nt++] = STRING;

      strcpy(tag[nt], "EqAbundanceTable");
      addr[nt] = ChimesEqAbundanceTable;
      strcap[nt] = sizeof(ChimesEqAbundanceTable);
      id[nt++] = STRING;

      strcpy(tag[nt], "Thermal_Evolution_On");
      addr[nt] = &All.ChimesThermEvolOn;
      id[nt++] = INT;

      strcpy(tag[nt], "Chemistry_eqm");
      addr[nt] = &ChimesEqmMode;
      id[nt++] = INT;

      strcpy(tag[nt], "redshift_dependent_UVB_mode");
      addr[nt] = &ChimesUVBMode;
      id[nt++] = INT;

      strcpy(tag[nt], "InitIonState");
      addr[nt] = &ChimesInitIonState;
      id[nt++] = INT;

      strcpy(tag[nt], "StaticMolCooling");
      addr[nt] = &ChimesGlobalVars.StaticMolCooling;
      id[nt++] = INT;

      strcpy(tag[nt], "CellSelfShielding_On");
      addr[nt] = &ChimesGlobalVars.cellSelfShieldingOn;
      id[nt++] = INT;

      strcpy(tag[nt], "Shielding_length_factor");
      addr[nt] = &shielding_length_factor;
      id[nt++] = REAL;

      strcpy(tag[nt], "Grain_Temperature");
      addr[nt] = &Tdust_buf;
      id[nt++] = REAL;

      strcpy(tag[nt], "CR_rate");
      addr[nt] = &cr_rate;
      id[nt++] = REAL;

      strcpy(tag[nt], "max_mol_temperature");
      addr[nt] = &Tmol_buf;
      id[nt++] = REAL;

      strcpy(tag[nt], "rad_field_norm_factor");
      addr[nt] = &chimes_rad_field_norm_factor;
      id[nt++] = REAL;

      strcpy(tag[nt], "relativeTolerance");
      addr[nt] = &relTol_buf;
      id[nt++] = REAL;

      strcpy(tag[nt], "absoluteTolerance");
      addr[nt] = &absTol_buf;
      id[nt++] = REAL;

      strcpy(tag[nt], "explicitTolerance");
      addr[nt] = &expTol_buf;
      id[nt++] = REAL;

      strcpy(tag[nt], "reionisation_redshift");
      addr[nt] = &z_reion_buf;
      id[nt++] = REAL;

      strcpy(tag[nt], "scale_metal_tolerances");
      addr[nt] = &ChimesGlobalVars.scale_metal_tolerances;
      id[nt++] = INT;

      strcpy(tag[nt], "IncludeCarbon");
      addr[nt] = &ChimesGlobalVars.element_included[0];
      id[nt++] = INT;

      strcpy(tag[nt], "IncludeNitrogen");
      addr[nt] = &ChimesGlobalVars.element_included[1];
      id[nt++] = INT;

      strcpy(tag[nt], "IncludeOxygen");
      addr[nt] = &ChimesGlobalVars.element_included[2];
      id[nt++] = INT;

      strcpy(tag[nt], "IncludeNeon");
      addr[nt] = &ChimesGlobalVars.element_included[3];
      id[nt++] = INT;

      strcpy(tag[nt], "IncludeMagnesium");
      addr[nt] = &ChimesGlobalVars.element_included[4];
      id[nt++] = INT;

      strcpy(tag[nt], "IncludeSilicon");
      addr[nt] = &ChimesGlobalVars.element_included[5];
      id[nt++] = INT;

      strcpy(tag[nt], "IncludeSulphur");
      addr[nt] = &ChimesGlobalVars.element_included[6];
      id[nt++] = INT;

      strcpy(tag[nt], "IncludeCalcium");
      addr[nt] = &ChimesGlobalVars.element_included[7];
      id[nt++] = INT;

      strcpy(tag[nt], "IncludeIron");
      addr[nt] = &ChimesGlobalVars.element_included[8];
      id[nt++] = INT;

      strcpy(tag[nt], "N_chimes_full_output_freq");
      addr[nt] = &N_chimes_full_output_freq;
      id[nt++] = INT;

      strcpy(tag[nt], "chimes_debug");
      addr[nt] = &ChimesGlobalVars.chimes_debug;
      id[nt++] = INT;

#ifdef CHIMES_STELLAR_FLUXES
      strcpy(tag[nt], "Chimes_f_esc_ion");
      addr[nt] = &All.Chimes_f_esc_ion;
      id[nt++] = REAL;

      strcpy(tag[nt], "Chimes_f_esc_G0");
      addr[nt] = &All.Chimes_f_esc_G0;
      id[nt++] = REAL;
#endif
#endif  // CHIMES

#ifdef KETJU_REGULARIZATION
      nt = ketju_register_params(tag, addr, id, nt, MAXTAGS, REAL, INT);
#endif

        if(nt > MAXTAGS) {printf("Parameter registry overflow: %d tags for room for %d (raise MAXTAGS in begrun.cc)\n", nt, MAXTAGS); errorFlag = 1;}

        if((fd = fopen(fname, "r")))
        {
            snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", fname, "-usedvalues");
            if(!(fdout = fopen(buf, "w")))
            {
                printf("error opening file '%s' \n", buf);
                errorFlag = 1;
            }
            else
            {
                printf("Obtaining parameters from file '%s':\n", fname);
                while(!feof(fd))
                {

                    *buf = 0;
                    if(fgets(buf, sizeof(buf), fd) == NULL) {break;}   /* EOF, or a read error feof() will not report */
                    int line_was_truncated = (strlen(buf) == sizeof(buf) - 1 && buf[sizeof(buf) - 2] != '\n' && !feof(fd));   /* !feof distinguishes a cut line from a final line that merely ends without a newline */
                    if(sscanf(buf, "%s%s%s", buf1, buf2, buf3) < 2)
                        continue;

                    if(buf1[0] == '%')
                        continue;
                    /* Only now is this known to be a parameter line rather than a comment. A line
                       that filled the buffer without its newline was cut mid-value, and the tail
                       would be read as a line of its own -- a parameter set from a fragment. */
                    if(line_was_truncated)
                    {
                        printf("PARAMETER FILE ERROR: line longer than %d characters in '%s':\n  %.60s...\n",
                               (int) sizeof(buf) - 1, fname, buf);
                        endrun(886601);
                    }

                    for(i = 0, j = -1; i < nt; i++)
                        if((strcmp(buf1, tag[i]) == 0) || (strcmp(buf1, alternate_tag[i]) == 0))
                        {
                            j = i;
                            tag[i][0] = 0;
                            break;
                        }

                    if(j >= 0)
                    {
                        /* Remember that the file set this one, so a restart can report the ones it
                         * is about to override rather than echoing them as though they took. */
                        note_parameter_from_file(buf1, addr[j], (id[j] == REAL) ? 0 : ((id[j] == INT) ? 1 : 2));
                        switch (id[j])
                        {
                            case REAL:
                                *((double *) addr[j]) = atof(buf2);
                                fprintf(fdout, "%-50s%g\n", buf1, *((double *) addr[j]));
                                fprintf(stdout, "%-50s%g\n", buf1, *((double *) addr[j]));
                                break;
                            case STRING:
                                if(strcap[j] > 0 && strlen(buf2) >= strcap[j]) /* would run on into the next field */
                                {
                                    printf("ERROR. Parameter '%s' in parameter file '%s' is %d characters long, but at most %d characters are allowed.\n",
                                           buf1, fname, (int) strlen(buf2), (int) strcap[j] - 1);
                                    errorFlag = 1;
                                    break;
                                }
                                strcpy((char *) addr[j], buf2);
                                fprintf(fdout, "%-50s%s\n", buf1, buf2);
                                fprintf(stdout, "%-50s%s\n", buf1, buf2);
                                break;
                            case INT:
                                *((int *) addr[j]) = atoi(buf2);
                                fprintf(fdout, "%-50s%d\n", buf1, *((int *) addr[j]));
                                fprintf(stdout, "%-50s%d\n", buf1, *((int *) addr[j]));
                                break;
                        }
                    }
                    else
                    {
                        fprintf(stdout, "Possible warning to be aware of from file %s:   Tag '%s' was specified, but it is being ignored -- make sure this is intended!\n", fname, buf1);
                    }
                }
                fclose(fd);
                fclose(fdout);
                printf("\n");

                i = strlen(All.OutputDir);
                if(i > 0 && All.OutputDir[i - 1] != '/')
                {
                    if(i + 1 < (int) sizeof(All.OutputDir)) {strcat(All.OutputDir, "/");}
                    else
                    {
                        printf("ERROR. Parameter 'OutputDir' in parameter file '%s' is %d characters long, but at most %d characters are allowed without a trailing '/'.\n",
                               fname, i, (int) sizeof(All.OutputDir) - 2);
                        errorFlag = 1;
                    }
                }
                if(strlen(All.OutputDir) + DMAX(strlen(All.RestartFile), strlen(All.SnapshotFileBase)) + 64 > DEFAULT_PATH_BUFFERSIZE_TOUSE) /* the room each output path built from them needs */
                {
                    printf("OutputDir and RestartFile or SnapshotFileBase are too long for the paths built from them (together they must stay about 64 characters under %d).\n", DEFAULT_PATH_BUFFERSIZE_TOUSE);
                    errorFlag = 1;
                }

                snprintf(buf1, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", fname, "-usedvalues");
                snprintf(buf2, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "parameters-usedvalues");
                /* silence cp stderr when output dir does not yet exist; mkdir -p ensures the dest exists */
                if(errorFlag == 0) {char copy_command[3*DEFAULT_PATH_BUFFERSIZE_TOUSE + 64]; snprintf(copy_command, sizeof(copy_command), "mkdir -p %s 2>/dev/null; cp %s %s 2>/dev/null", All.OutputDir, buf1, buf2);
                int ret = system(copy_command); (void)ret;}
            }
        }
        else
        {
            printf("Parameter file %s not found.\n", fname);
            errorFlag = 1;
        }

        /* do two loops over the parameters, first to check 'high-level' parameters that others depend on for defaults in the second check, because we aren't gauranteed a certain desired order of parameter checks */
        for(i = 0; i < nt; i++)
        {
            if(*tag[i])
            {
                if(strcmp("ComovingIntegrationOn",tag[i])==0) {*((int *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to assume this is a NON-cosmological (static-spacetime) simulation (=%d) \n",tag[i],alternate_tag[i],All.ComovingIntegrationOn); continue;}
                if(strcmp("OutputListOn",tag[i])==0) {*((int *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to assume the snapshots will be output at user-specified intervals rather than adopting a list from a given file (=%d) \n",tag[i],alternate_tag[i],All.OutputListOn); continue;}
                if(strcmp("CommChunkSize",tag[i])==0) {*((double *)addr[i])=comm_chunk_megabytes_default(); printf("Tag %s (%s) not set in parameter file: sending particle data between tasks in chunks of %g MB. Set it here only to override that.\n",tag[i],alternate_tag[i],All.CommChunkSize); continue;}
            }
        }
        /* ok now safe to do a loop that has statements (e.g. if's) which can depend on some of the variables above */
        for(i = 0; i < nt; i++)
        {
            if(*tag[i])
            {
                /* skip the flags we already addressed above so we dont throw an unintentional error */
                if(strcmp("ComovingIntegrationOn",tag[i])==0) {continue;}
                if(strcmp("OutputListOn",tag[i])==0) {continue;}
                if(strcmp("CommChunkSize",tag[i])==0) {continue;}
                /* now move on to the flags we have not addressed already */
                /* below more like what is needed for safe runs on Frontera, notoriously picky about memory for the system */
                if(strcmp("WorkingMemoryPoolSize",tag[i])==0) {*((int *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: the size of the working memory pool will be worked out from what this run needs, once its particle count is known. Set it here only to override that.\n",tag[i],alternate_tag[i]); continue;}
                if(strcmp("ICFormat",tag[i])==0) {*((int *)addr[i])=3; printf("Tag %s (%s) not set in parameter file: defaulting to standard hdf5 ICs format (=%d) - change this if needed for your ICs (many codes generate ICs in the old GADGET unformatted binary format, which requires value=1 here) \n",tag[i],alternate_tag[i],All.ICFormat); continue;}
                if(strcmp("NumFilesWrittenInParallel",tag[i])==0) {*((int *)addr[i]) = NTask; printf("Tag %s (%s) not set in parameter file: defaulting to the number of MPI ranks, so every rank writes or reads its restart file at once (=%d) \n",tag[i],alternate_tag[i],All.NumFilesWrittenInParallel); continue;}
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
                if(strcmp("TreeColShieldingLength",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to columns as far as the tree walk reaches (=%g) \n",tag[i],alternate_tag[i],*((double *)addr[i])); continue;}
#endif
                if(strcmp("NumFilesPerSnapshot",tag[i])==0) {*((int *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to single-file snapshots (=%d) \n",tag[i],alternate_tag[i],All.NumFilesPerSnapshot); continue;}
                if(strcmp("SnapFormat",tag[i])==0) {*((int *)addr[i])=3; printf("Tag %s (%s) not set in parameter file: defaulting to standard hdf5 snapshot format (=%d) \n",tag[i],alternate_tag[i],All.SnapFormat); continue;}
                if(strcmp("RestartFile",tag[i])==0) {strcpy((char *)addr[i],"restart"); printf("Tag %s (%s) not set in parameter file: defaulting to value = 'restart' \n",tag[i],alternate_tag[i]); continue;}
                if(strcmp("SnapshotFileBase",tag[i])==0) {strcpy((char *)addr[i],"snapshot"); printf("Tag %s (%s) not set in parameter file: defaulting to value = 'snapshot' \n",tag[i],alternate_tag[i]); continue;}
#ifdef SUBFIND_HBT
                if(strcmp("TimeBetOnTheFlySubfind",tag[i])==0) {*((double *)addr[i]) = 0; printf("Tag %s (%s) not set in parameter file: defaulting to 0 (subhalo catalogues at snapshots only) \n", tag[i], alternate_tag[i]); continue;}
#endif
                if(All.ComovingIntegrationOn==0)
                {
                    if(strcmp("TimeBegin",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: since this is a non-cosmological simulation, defaulting to assume time starts at t = %g \n",tag[i],alternate_tag[i],All.TimeBegin); continue;}
                    if(strcmp("Omega0",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to [non-cosmological] value (assuming integration in flat non-expanding space with physical units) = %g \n",tag[i],alternate_tag[i],All.OmegaMatter); continue;}
                    if(strcmp("OmegaLambda",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to [non-cosmological] value (assuming integration in flat non-expanding space with physical units) = %g \n",tag[i],alternate_tag[i],All.OmegaLambda); continue;}
                    if(strcmp("HubbleParam",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to [non-cosmological] value (assuming integration in flat non-expanding space with physical units) = %g \n",tag[i],alternate_tag[i],All.HubbleParam); continue;}
                    if(strcmp("OmegaRadiation",tag[i])==0) {*((double *)addr[i])=0; continue;}
                    if(strcmp("OmegaBaryon",tag[i])==0) {*((double *)addr[i])=0; continue;}
                    if(strcmp("SofteningGasMaxPhys",tag[i])==0) {*((double *)addr[i])=0; continue;}
                    if(strcmp("SofteningHaloMaxPhys",tag[i])==0) {*((double *)addr[i])=0; continue;}
                    if(strcmp("SofteningDiskMaxPhys",tag[i])==0) {*((double *)addr[i])=0; continue;}
                    if(strcmp("SofteningBulgeMaxPhys",tag[i])==0) {*((double *)addr[i])=0; continue;}
                    if(strcmp("SofteningStarsMaxPhys",tag[i])==0) {*((double *)addr[i])=0; continue;}
                    if(strcmp("SofteningBndryMaxPhys",tag[i])==0) {*((double *)addr[i])=0; continue;}
                } else {
                    if(strcmp("OmegaRadiation",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to ignore radiation in expansion (Omega_r = %g) \n",tag[i],alternate_tag[i],All.OmegaRadiation); continue;}
                }
                if(All.OutputListOn==0) {
                    if(strcmp("OutputListFilename",tag[i])==0) {strcpy((char *)addr[i],"output_times_dummy.txt"); continue;}
                    if(strcmp("TimeOfFirstSnapshot",tag[i])==0) {*((double *)addr[i])=(All.TimeBegin); printf("Tag %s (%s) not set in parameter file: defaulting to All.TimeBegin (=%g) \n",tag[i],alternate_tag[i],All.TimeOfFirstSnapshot); continue;}
                    if(All.ComovingIntegrationOn==0)
                    {
                        if(strcmp("MaxSizeTimestep",tag[i])==0) {*((double *)addr[i])=(DMIN(1.e-3*All.TimeMax,1.e-2*All.TimeBetSnapshot)); printf("Tag %s (%s) not set in parameter file: it is often unsafe to not set a maximum timestep. We will default to assume 0.1 percent of the maximum time or 1 percent of the time between snapshots (=%g), but this may need to be set lower. \n",tag[i],alternate_tag[i],All.MaxSizeTimestep); continue;}
                    } else {
                        if(strcmp("MaxSizeTimestep",tag[i])==0) {*((double *)addr[i])=(DMIN(1.e-3*All.TimeMax,1.e-2*(All.TimeBetSnapshot-1.))); printf("Tag %s (%s) not set in parameter file: it is often unsafe to not set a maximum timestep. We will default to assume 0.1 percent of the maximum time or 1 percent of the time between snapshots (=%g), but this may need to be set lower. \n",tag[i],alternate_tag[i],All.MaxSizeTimestep); continue;}
                    }
                } else {
                    if(strcmp("TimeOfFirstSnapshot",tag[i])==0) {*((double *)addr[i])=0; continue;}
                    if(strcmp("TimeBetSnapshot",tag[i])==0) {*((double *)addr[i])=1.1; continue;}
                    if(strcmp("MaxSizeTimestep",tag[i])==0) {*((double *)addr[i])=(1.e-3*All.TimeMax); printf("Tag %s (%s) not set in parameter file: it is often unsafe to not set a maximum timestep. We will default to assume 0.1 percent of the maximum time (=%g), but this may need to be set lower. \n",tag[i],alternate_tag[i],All.MaxSizeTimestep); continue;}
                }
                if(strcmp("DesNumNgb",tag[i])==0) {*((double *)addr[i])=(KERNEL_NDEF); printf("Tag %s (%s) not set in parameter file: you did not set a target effective neighbor number for the interaction kernel. Defaulting to =%g based on the kernel specified, but PLEASE CHECK that this is intended and experiment with different values or set your own for safety. \n",tag[i],alternate_tag[i],All.DesNumNgb); continue;}
                if(strcmp("NeighborLoopModeBThresholdSum",tag[i])==0) {*((int *)addr[i])=-1; continue;} /* unset -> each loop's built-in default */
                if(strcmp("NeighborLoopModeBThresholdMax",tag[i])==0) {*((int *)addr[i])=-1; continue;} /* unset -> each loop's built-in default */
                if(strcmp("NeighborLoopModeDThresholdSum",tag[i])==0) {*((int *)addr[i])=-1; continue;} /* unset -> 0: Mode D wherever Mode B is not chosen */
                if(strcmp("NeighborLoopModeDThresholdMax",tag[i])==0) {*((int *)addr[i])=-1; continue;}
                if(strcmp("GPUElementOffloadMinCount",tag[i])==0 || strcmp("GPUTreeOffloadMinCount",tag[i])==0 || strcmp("GPUParticleLoopOffloadMinCount",tag[i])==0 ||
                   strcmp("GPUDriftOffloadMinCount",tag[i])==0 || strcmp("GPUTreeWalkOffloadMinCount",tag[i])==0 || strcmp("GravityHostWalkBelowActive",tag[i])==0 ||
                   strcmp("HostThreadMinCount",tag[i])==0)
                    {*((int *)addr[i])=-1; continue;} /* unset -> the count the anchor gives it; the startup report lists every resolved count */
                if(strcmp("GravityHostWalkMaxWork",tag[i])==0) {*((int *)addr[i])=16384; continue;} /* unset -> 16384 interactions/particle heavy-straggler GPU override (0 disables) */
                if(strcmp("TreeUpdateFullSweep_ActiveFraction",tag[i])==0) {*((double *)addr[i])=2; printf("Tag %s (%s) not set in parameter file: defaulting to %g -- the device tree update drifts every node of the tree unless the rank-local fraction of elements it updates is below this, in which case it brings current only the nodes the update touches. \n",tag[i],alternate_tag[i],All.TreeUpdateFullSweep_ActiveFraction); continue;}
                if(strcmp("TreeUpdateHostBelowActive",tag[i])==0) {
#if (!defined(GPU_TREE_NODE_ARRAYS_PLACEMENT) || (GPU_TREE_NODE_ARRAYS_PLACEMENT != 2)) && !(defined(GPU_TREE_PASSES_ON_DEVICE) && GPU_TREE_PASSES_ON_DEVICE)
                    if(gpu_force_update_backend_is_device()) {
                        *((int *)addr[i])=INT_MAX;
                        g_tree_update_host_below_default_intmax = 1;
                        printf("Tag %s (%s) not set in parameter file: defaulting to host OpenMP (%d) on GPU builds with host-resident tree node arrays (set 0 for always-device or a positive rank-local element threshold to override). \n",tag[i],alternate_tag[i],All.TreeUpdateHostBelowActive);
                        continue;
                    }
#endif
                    *((int *)addr[i])=1000;
                    printf("Tag %s (%s) not set in parameter file: defaulting to run the dynamic tree update on the host below %d RANK-LOCAL elements due a force update per step (0 would disable this and use the device path whenever it is allowed). \n",tag[i],alternate_tag[i],All.TreeUpdateHostBelowActive);
                    continue;
                }
#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
                if(strcmp("AGS_DesNumNgb",tag[i])==0) {*((double *)addr[i])=(KERNEL_NDEF); printf("Tag %s (%s) not set in parameter file: you did not set a target effective neighbor number for the adaptive-gravity (non-fluid) interaction kernel. Defaulting to (=%g) based on the kernel specified, but PLEASE CHECK that this is intended and experiment with different values or set your own for safety. \n",tag[i],alternate_tag[i],All.AGS_DesNumNgb); continue;}
#endif
                if(strcmp("InitGasTemp",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to assume temperatures defined in ICs (=%g) \n",tag[i],alternate_tag[i],All.InitGasTemp); continue;}
                if(strcmp("MinGasTemp",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to assume no mininum (=%g) \n",tag[i],alternate_tag[i],All.MinGasTemp); continue;}
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || defined(ADAPTIVE_GRAVSOFT_FORALL)
                if(strcmp("MinGasKernelRadiusFractional",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to assume minimum matches the specified force softening (=%g) \n",tag[i],alternate_tag[i],All.MinGasKernelRadiusFractional); continue;}
#else
                if(strcmp("MinGasKernelRadiusFractional",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to assume no mininum (=%g) \n",tag[i],alternate_tag[i],All.MinGasKernelRadiusFractional); continue;}
#endif
                if(strcmp("DomainBuild_ActiveFraction",tag[i])==0) {*((double *)addr[i])=0.05; printf("Tag %s (%s) not set in parameter file: defaulting to guess that we should re-decompose whenever 5 percent of the system is active. But this should be adjusted manually for performance and accuracy in most cases (=%g) \n",tag[i],alternate_tag[i],All.DomainBuild_ActiveFraction); continue;}
                if(strcmp("TreeRebuild_ActiveFraction",tag[i])==0) {*((double *)addr[i])=All.DomainBuild_ActiveFraction; printf("Tag %s (%s) not set in parameter file: defaulting to rebuild the gravity tree on the same active fraction the domain is decomposed on (=%g). A decomposition always brings a new tree with it, so a larger value here has no effect; a smaller one rebuilds the tree on steps that keep the existing decomposition. \n",tag[i],alternate_tag[i],All.TreeRebuild_ActiveFraction); continue;}
#ifdef MHD_MODIFIED_GRADIENT
                if(strcmp("ActiveFractionForMGSweep",tag[i])==0) {*((double *)addr[i])=DMIN(All.TreeRebuild_ActiveFraction, All.DomainBuild_ActiveFraction); printf("Tag %s (%s) not set in parameter file: defaulting to run the MG global solve on steps where at least the fraction of gas is active at which the tree or domain is rebuilt (=%g, the smaller of TreeRebuild_ActiveFraction=%g and DomainBuild_ActiveFraction=%g), i.e. when the step already does work over every element; on smaller steps the retained MG correction plus the local CG correction is used. Set 0 to solve on every step with active gas (much more expensive with a deep timestep hierarchy). \n",tag[i],alternate_tag[i],All.ActiveFractionForMGSweep,All.TreeRebuild_ActiveFraction,All.DomainBuild_ActiveFraction); continue;}
#endif
#ifdef TWO_TEMPERATURE_PLASMA
                if(strcmp("TwoTemp_InitialTeOverTgas",tag[i])==0) {*((double *)addr[i])=1.0; printf("Tag %s (%s) not set in parameter file: defaulting to LTE seed (T_e = T_gas) at startup (=%g) \n",tag[i],alternate_tag[i],All.TwoTemp_InitialTeOverTgas); continue;}
                if(strcmp("TwoTemp_ShockElectronFraction",tag[i])==0) {*((double *)addr[i])=0.0; printf("Tag %s (%s) not set in parameter file: defaulting to collisionless-shock limit f_e=0 (all hydro dissipation to ions; electrons heat only via Spitzer Coulomb exchange) (=%g) \n",tag[i],alternate_tag[i],All.TwoTemp_ShockElectronFraction); continue;}
#endif
                if(strcmp("MaxKernelRadius",tag[i])==0) {*((double *)addr[i])=MAX_REAL_NUMBER; printf("Tag %s (%s) not set in parameter file: defaulting to assume no maximum (=%g) \n",tag[i],alternate_tag[i],All.MaxKernelRadius); continue;}
                if(strcmp("GravityConstantInternal",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to calculating in terms of other specified units if needed (=%g) \n",tag[i],alternate_tag[i],All.G); continue;}
                if(strcmp("MinSizeTimestep",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to minimum allowed by memory table-size (=%g) \n",tag[i],alternate_tag[i],All.MinSizeTimestep); continue;}
#ifdef CBE_INTEGRATOR
                if(strcmp("CBEMassEffFloor",tag[i])==0) {*((double *)addr[i])=0.1; printf("Tag %s (%s) not set in parameter file: defaulting to CBE m_eff floor fraction (=%g) \n",tag[i],alternate_tag[i],All.CBEMassEffFloor); continue;}
#endif
#ifdef CBE_INTEGRATOR_COLLISIONS
                if(strcmp("CBECollisionCrossSection",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to 0 = collisions disabled (=%g) \n",tag[i],alternate_tag[i],All.CBECollisionCrossSection); continue;}
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_COLLISIONS)
                if(strcmp("CBEGrainCrossSectionRenorm",tag[i])==0) {*((double *)addr[i])=1.0; printf("Tag %s (%s) not set in parameter file: defaulting to geometric grain cross-section normalization (=%g) \n",tag[i],alternate_tag[i],All.CBEGrainCrossSectionRenorm); continue;}
                if(strcmp("CBEGrainRestitution",tag[i])==0) {*((double *)addr[i])=1.0; printf("Tag %s (%s) not set in parameter file: defaulting to elastic grain collisions (=%g) \n",tag[i],alternate_tag[i],All.CBEGrainRestitution); continue;}
#endif
                if(strcmp("TimeLimitCPU",tag[i])==0) {*((double *)addr[i])=8.6e4; printf("Tag %s (%s) not set in parameter file: defaulting to 24-hours before auto-shutdown (=%g) \n",tag[i],alternate_tag[i],All.TimeLimitCPU); continue;}
                if(strcmp("PartAllocFactor",tag[i])==0) {*((double *)addr[i])=2.0; printf("Tag %s (%s) not set in parameter file: defaulting to %g (the largest local particle imbalance the decomposition may produce; room for imported ghosts is measured and added separately) \n",tag[i],alternate_tag[i],All.PartAllocFactor); continue;}
#if !(defined(BOX_PERIODIC) || defined(BOX_SHEARING) || defined(BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE) || defined(BOX_LONG_X) || defined(BOX_LONG_Y) || defined(BOX_LONG_Z))
                if(strcmp("BoxSize",tag[i])==0) {*((double *)addr[i])=0; continue;} /* can ignore box size */
#endif
#ifdef SELFGRAVITY_OFF /* can ignore softenings here */
                if(strcmp("SofteningGas",tag[i])==0) {*((double *)addr[i])=0; continue;} 
                if(strcmp("SofteningHalo",tag[i])==0) {*((double *)addr[i])=0; continue;}
                if(strcmp("SofteningDisk",tag[i])==0) {*((double *)addr[i])=0; continue;}
                if(strcmp("SofteningBulge",tag[i])==0) {*((double *)addr[i])=0; continue;}
                if(strcmp("SofteningStars",tag[i])==0) {*((double *)addr[i])=0; continue;}
                if(strcmp("SofteningBndry",tag[i])==0) {*((double *)addr[i])=0; continue;}
#endif
                if(strcmp("CpuTimeBetRestartFile",tag[i])==0) {*((double *)addr[i])=3450.; printf("Tag %s (%s) not set in parameter file: defaulting to write restart checkpoints just under every hour (=%g) \n",tag[i],alternate_tag[i],All.CpuTimeBetRestartFile); continue;}
#if !defined(COOLING) && !defined(GALSF) && !defined(EOS_HELMHOLTZ) && !defined(EOS_ELASTIC) && !defined(EOS_TILLOTSON)
                if(strcmp("UnitLength_in_cm",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: will default to assume code units are cgs (=%g), if conversion to physical units for e.g. cooling are needed \n",tag[i],alternate_tag[i],All.UnitLength_in_cm); continue;}
                if(strcmp("UnitMass_in_g",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: will default to assume code units are cgs (=%g), if conversion to physical units for e.g. cooling are needed \n",tag[i],alternate_tag[i],All.UnitMass_in_g); continue;}
                if(strcmp("UnitVelocity_in_cm_per_s",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: will default to assume code units are cgs (=%g), if conversion to physical units for e.g. cooling are needed \n",tag[i],alternate_tag[i],All.UnitVelocity_in_cm_per_s); continue;}
#ifdef MAGNETIC
                if(strcmp("UnitMagneticField_in_gauss",tag[i])==0) {*((double *)addr[i])=3.5449077018110318; printf("Tag %s (%s) not set in parameter file: will default to assume code units are cgs (=%g), if conversion to physical units for e.g. cooling are needed \n",tag[i],alternate_tag[i],All.UnitMagneticField_in_gauss); continue;}
#endif
#endif
#if defined(SINGLE_STAR_FB_JETS) && defined(SINGLE_STAR_STARFORGE_DEFAULTS)
                if(strcmp("Sink_outflow_jetlaunchvelscaling",tag[i])==0) {*((double *)addr[i])=0.3; printf("Tag %s (%s) not set in parameter file: will default to =%g (this is the fraction of escape velocity outflows are launched with) \n",tag[i],alternate_tag[i],All.Sink_outflow_jetlaunchvelscaling); continue;}
#endif
#ifdef CONDUCTION_SPITZER
                if(strcmp("ConductionCoeff",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: code was compiled with Spitzer-Braginski conductivity, so will default to calculating the physical coefficient without arbitrary re-normalization (i.e. user-specified additional coefficient/multipler=%g) \n",tag[i],alternate_tag[i],All.ConductionCoeff); continue;}
#endif
#ifdef VISCOSITY_BRAGINSKII
                if(strcmp("ShearViscosityCoeff",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: code was compiled with Spitzer-Braginski viscosity, so will default to calculating the physical coefficient without arbitrary re-normalization (i.e. user-specified additional coefficient/multipler=%g) \n",tag[i],alternate_tag[i],All.ShearViscosityCoeff); continue;}
                if(strcmp("BulkViscosityCoeff",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: code was compiled with Spitzer-Braginski viscosity, so will default to 0 bulk viscosity as defined by those physics (=%g) \n",tag[i],alternate_tag[i],All.BulkViscosityCoeff); continue;}
#endif
#ifdef TURB_DIFFUSION
                if(strcmp("TurbDiffusionCoefficient",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: code was compiled with turbulent diffusion, so will default to calculating the coefficients without arbitrary re-normalization (i.e. user-specified additional coefficient/multipler=%g) \n",tag[i],alternate_tag[i],All.TurbDiffusion_Coefficient); continue;}
#endif
#if defined(INIT_STELLAR_METALS_AGES_DEFINED)
                if(strcmp("InitMetallicity",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to zero (Z=%g) \n",tag[i],alternate_tag[i],All.InitMetallicityinSolar); continue;}
                if(strcmp("InitStellarAge",tag[i])==0) {*((double *)addr[i])=10.; printf("Tag %s (%s) not set in parameter file: defaulting to very old pre-existing stars [if any exist, otherwise this is irrelevant] (=%g Gyr) \n",tag[i],alternate_tag[i],All.InitStellarAgeinGyr); continue;}
#endif
#ifdef GRAIN_EVOLUTION
                if(strcmp("GrainEvolution_VelThreshFrag",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to zero (=%g; use the sticking speed)\n",tag[i],alternate_tag[i],All.GrainEvolution_VelThreshFrag); continue;}
                if(strcmp("GrainEvolution_VelThreshShat",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to zero (=%g; use the species value)\n",tag[i],alternate_tag[i],All.GrainEvolution_VelThreshShat); continue;}
#endif
#if defined(GALSF_ISMDUSTCHEM_MODEL)
                if(strcmp("Initial_ISMDustChem_Depletion",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to zero (=%g) \n",tag[i],alternate_tag[i],All.Initial_ISMDustChem_Depletion); continue;}
                if(strcmp("Initial_ISMDustChem_SiltoCarbRatio",tag[i])==0) {*((double *)addr[i])=0.; printf("Tag %s (%s) not set in parameter file: defaulting to zero (=%g)\n",tag[i],alternate_tag[i],All.Initial_ISMDustChem_SiliconToCarbonRatio); continue;}
                if(strcmp("SNeIIDustScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_SNeIIDustScaling); continue;}
                if(strcmp("SNeIaDustScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_SNeIaDustScaling); continue;}
                if(strcmp("AGBDustScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_AGBDustScaling); continue;}
                if(strcmp("DustAccretionScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_DustAccretionScaling); continue;}
                if(strcmp("ThermalSputteringScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_ThermalSputteringScaling); continue;}
                if(strcmp("AccretionTcutoffScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_AccretionTcutoffScaling); continue;}
                if(strcmp("SNeGasClearedOfDustScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_SNeGasClearedOfDustScaling); continue;}
#if defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
                if(strcmp("ISMDustChem_Grain_Size_Min",tag[i])==0) {*((double *)addr[i])=1E-7; printf("Tag %s (%s) not set in parameter file: defaulting to 1E-7 (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_Grain_Size_Min); continue;}
                if(strcmp("ISMDustChem_Grain_Size_Max",tag[i])==0) {*((double *)addr[i])=1E-4; printf("Tag %s (%s) not set in parameter file: defaulting to 1E-4 (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_Grain_Size_Max); continue;}
                if(strcmp("SNeShatteringScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_SNeShatteringScaling); continue;}
                if(strcmp("SNeSputteringScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_SNeSputteringScaling); continue;}
                if(strcmp("GrainShatteringScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_ShatteringScaling); continue;}
                if(strcmp("GrainCoagulationScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_CoagulationScaling); continue;}
                if(strcmp("VCoagScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_VCoagScaling); continue;}
                if(strcmp("CoagDensityEnhancementScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_CoagDensityEnhancementScaling); continue;}
                if(strcmp("GrainVelocityScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_GrainVelocityScaling); continue;}
                if(strcmp("PhotodestructionScaling",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: defaulting to one (=%g)\n",tag[i],alternate_tag[i],All.ISMDustChem_PhotodestructionScaling); continue;}
#endif
#endif
#ifdef GALSF_FB_FIRE_STELLAREVOLUTION
                if(strcmp("SNeIIEnergyFrac",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to standard stellar-evolution-defaults (=%g) \n",tag[i],alternate_tag[i],All.SNe_Energy_Renormalization); continue;}
                if(strcmp("GasReturnFraction",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to standard stellar-evolution-defaults (=%g) \n",tag[i],alternate_tag[i],All.StellarMassLoss_Rate_Renormalization); continue;}
                if(strcmp("GasReturnEnergy",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to standard stellar-evolution-defaults (=%g) \n",tag[i],alternate_tag[i],All.StellarMassLoss_Energy_Renormalization); continue;}
#endif
#ifdef GALSF_FB_FIRE_RT_LOCALRP
                if(strcmp("WindMomentumLoading",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to standard stellar-evolution-defaults (=%g) \n",tag[i],alternate_tag[i],All.RP_Local_Momentum_Renormalization); continue;}
#endif
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
                if(strcmp("PhotoionMaxSearchRadius",tag[i])==0) {*((double *)addr[i])=0.05; printf("Tag %s not set in parameter file: defaulting to %g physical kpc \n",tag[i],All.PhotoionMaxSearchRadius); continue;}
                if(strcmp("PhotoionMaxTimestep",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s not set in parameter file: defaulting to %g yr (no limit) \n",tag[i],All.PhotoionMaxTimestep); continue;}
#endif
#if defined(GALSF_FB_FIRE_RT_HIIHEATING) || defined(GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION)
                if(strcmp("HIIRegion_fLum_Coupled",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to standard stellar-evolution-defaults (=%g) \n",tag[i],alternate_tag[i],All.HIIRegion_fLum_Coupled); continue;}
#endif
#ifdef RT_LEBRON
                if(strcmp("PhotonMomentum_Coupled_Fraction",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to use the explicitly-resolved absorption (=%g) \n",tag[i],alternate_tag[i],All.PhotonMomentum_Coupled_Fraction); continue;}
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
                if(strcmp("PhotonMomentum_fUV",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to use the explicitly-resolved absorption (=%g) \n",tag[i],alternate_tag[i],All.PhotonMomentum_fUV); continue;}
                if(strcmp("PhotonMomentum_fOPT",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to use the explicitly-resolved absorption (=%g) \n",tag[i],alternate_tag[i],All.PhotonMomentum_fOPT); continue;}
#endif
#if defined(FIRE_MHD)
                if(strcmp("BiniX",tag[i])==0) {*((double *)addr[i])=1.e-10; printf("Tag %s (%s) not set in parameter file: defaulting =%g (assuming units of Gauss), typical for cosmological FIRE simulations starting around z=100 \n",tag[i],alternate_tag[i],All.BiniX); continue;}
                if(strcmp("BiniY",tag[i])==0) {*((double *)addr[i])=1.e-10; printf("Tag %s (%s) not set in parameter file: defaulting =%g (assuming units of Gauss), typical for cosmological FIRE simulations starting around z=100 \n",tag[i],alternate_tag[i],All.BiniY); continue;}
                if(strcmp("BiniZ",tag[i])==0) {*((double *)addr[i])=1.e-10; printf("Tag %s (%s) not set in parameter file: defaulting =%g (assuming units of Gauss), typical for cosmological FIRE simulations starting around z=100 \n",tag[i],alternate_tag[i],All.BiniZ); continue;}
#endif
#if defined(FIRE_CRS)
#if defined(COSMIC_RAY_SUBGRID_LEBRON)
                if(strcmp("CosmicRay_Subgrid_Kappa_0",tag[i])==0) {*((double *)addr[i])=120; printf("Tag %s (%s) not set in parameter file: defaulting to calibrated value from FIRE simulations, assuming units kpc/h and km/s (=%g) \n",tag[i],alternate_tag[i],All.CosmicRay_Subgrid_Kappa_0); continue;}
                if(strcmp("CosmicRay_Subgrid_Vstream_0",tag[i])==0) {*((double *)addr[i])=20; printf("Tag %s (%s) not set in parameter file: defaulting to calibrated value from FIRE simulations, assuming units kpc/h and km/s (=%g) \n",tag[i],alternate_tag[i],All.CosmicRay_Subgrid_Vstream_0); continue;}
#endif
#if defined(CRFLUID_DIFFUSION_MODEL) && (CRFLUID_DIFFUSION_MODEL == 0)
                if(strcmp("CosmicRayDiffusionCoeff",tag[i])==0) {*((double *)addr[i])=690.; printf("Tag %s (%s) not set in parameter file: defaulting to observationally-favored diffusivity ~3e29, assuming units kpc/h and km/s (=%g) \n",tag[i],alternate_tag[i],All.CosmicRayDiffusionCoeff); continue;}
#endif
                if(strcmp("CosmicRay_SNeFraction",tag[i])==0) {*((double *)addr[i])=0.1; printf("Tag %s (%s) not set in parameter file: defaulting to observationally-favored ~10 percent conversion to CRs (=%g) \n",tag[i],alternate_tag[i],All.CosmicRay_SNeFraction); continue;}
#endif
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
                if(strcmp("SingleStarsRNGRealisation",tag[i])==0) {*((int *)addr[i])=0; printf("Tag %s not set in parameter file: defaulting to realisation 0\n",tag[i]); continue;}
                if(strcmp("IMFSampleMinMass",tag[i])==0) {*((double *)addr[i])=SINGLE_STAR_IMF_MASS_MIN; printf("Tag %s not set in parameter file: defaulting to the hydrogen-burning limit (%g Msun)\n",tag[i],SINGLE_STAR_IMF_MASS_MIN); continue;}
                if(strcmp("IMFSampleMaxMass",tag[i])==0) {*((double *)addr[i])=SINGLE_STAR_IMF_MASS_MAX_DEFAULT; printf("Tag %s not set in parameter file: defaulting to %g Msun\n",tag[i],SINGLE_STAR_IMF_MASS_MAX_DEFAULT); continue;}
#endif
#if defined(GALSF_RESOLVEDISM) && defined(GALSF_FB_MECHANICAL)
                if(strcmp("MaxStellarTimestep",tag[i])==0) {*((double *)addr[i])=50000.; printf("Tag %s not set in parameter file: defaulting to 50 kyr\n",tag[i]); continue;}
#endif
#if defined(SINGLE_STAR_STARFORGE_DEFAULTS)
                if(strcmp("SfEffPerFreeFall",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to scaling-default of unity (=%g) \n",tag[i],alternate_tag[i],All.MaxSfrTimescale); continue;}
                if(strcmp("SinkAccretionFactor",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to Hopkins and Quataert best-estimate (=%g) \n",tag[i],alternate_tag[i],All.SinkAccretionFactor); continue;}
                if(strcmp("SinkEddingtonFactor",tag[i])==0) {*((double *)addr[i])=1e10; printf("Tag %s (%s) not set in parameter file: defaulting to no Eddington-limit in accretion from disk to sink (=%g) \n",tag[i],alternate_tag[i],All.SinkEddingtonFactor); continue;}
                if(strcmp("SeedSinkMass",tag[i])==0) {*((double *)addr[i])=1e-20; printf("Tag %s (%s) not set in parameter file: defaulting to arbitrary small value which will be ignored later (=%g) \n",tag[i],alternate_tag[i],All.SeedSinkMass); continue;}
                if(strcmp("SeedReservoirMass",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to sinks beginning their existence without an active accretion disk (=%g) \n",tag[i],alternate_tag[i],All.SeedReservoirMass); continue;}
                if(strcmp("SinkNgbFactor",tag[i])==0) {*((double *)addr[i])=1.0; printf("Tag %s (%s) not set in parameter file: defaulting to no augment of sink neighbors vs gas (=%g) \n",tag[i],alternate_tag[i],All.SinkNgbFactor); continue;}
                if(strcmp("SinkMaxAccretionRadius",tag[i])==0) {*((double *)addr[i])=5.0; printf("Tag %s (%s) not set in parameter file: defaulting to some large size of order a few in code units (=%g) \n",tag[i],alternate_tag[i],All.SinkMaxAccretionRadius); continue;}
                if(strcmp("SinkFeedbackFactor",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to follow user-defined coefficients for each mechanism (=%g) \n",tag[i],alternate_tag[i],All.SinkFeedbackFactor); continue;}
                if(strcmp("SinkRadiativeEfficiency",tag[i])==0) {*((double *)addr[i])=5.e-7; printf("Tag %s (%s) not set in parameter file: defaulting to a reference radiative efficiency, but tracks ignore this (=%g) \n",tag[i],alternate_tag[i],All.SinkRadiativeEfficiency); continue;}
#if defined(SINK_WIND_SPAWN)
                if(strcmp("Sink_accreted_fraction",tag[i])==0) {*((double *)addr[i])=0.7; printf("Tag %s (%s) not set in parameter file: defaulting to assume 70 percent is accreted onto sink versus outflow (=%g) \n",tag[i],alternate_tag[i],All.Sink_accreted_fraction); continue;}
                if(strcmp("Sink_outflow_velocity",tag[i])==0) {*((double *)addr[i])=100.; printf("Tag %s (%s) not set in parameter file: defaulting to assume mechanical outflow with 100 in code units, but tracks ignore this (=%g) \n",tag[i],alternate_tag[i],All.Sink_outflow_velocity); continue;}
                if(strcmp("Sink_outflow_temperature",tag[i])==0) {*((double *)addr[i])=1.e3; printf("Tag %s (%s) not set in parameter file: defaulting to assuming ISM-type temperatures in internal spawned elements (=%g) \n",tag[i],alternate_tag[i],All.Sink_outflow_temperature); continue;}
#ifdef SINGLE_STAR_FB_WINDS
                if(strcmp("Cell_Spawn_Mass_ratio_MS",tag[i])==0) {*((double *)addr[i])=0.0; printf("Tag %s (%s) not set in parameter file, Sink_outflow_particlemass will be used instead \n",tag[i],alternate_tag[i]); continue;}
#endif
#endif
#endif
#if defined(RT_ISRF_BACKGROUND)
                if(strcmp("InterstellarRadiationFieldStrength",tag[i])==0) {*((double *)addr[i])=1.0; printf("Tag %s (%s) not set in parameter file: defaulting to assuming Solar neighborhood (Draine) background radiation field (=%g) \n",tag[i],alternate_tag[i],All.InterstellarRadiationFieldStrength); continue;}

                if(strcmp("Redshift_RT_Background",tag[i])==0) {*((double *)addr[i])=0.0; printf("Tag %s (%s) not set in parameter file: defaulting to assuming z=0 background radiation field \n",tag[i],alternate_tag[i]); continue;}
#endif
#if defined(RT_INFRARED)
                if(strcmp("InitRadiationTemp",tag[i])==0) {*((double *)addr[i])=20.; printf("Tag %s (%s) not set in parameter file: defaulting to assuming 20K radiation temperature \n",tag[i],alternate_tag[i]); continue;}
#endif
#if defined(FIRE_PHYSICS_DEFAULTS)
                if(strcmp("SfEffPerFreeFall",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to FIRE-default of unity (=%g) \n",tag[i],alternate_tag[i],All.MaxSfrTimescale); continue;}
#if (FIRE_PHYSICS_DEFAULTS >= 3)
                if(strcmp("CritPhysDensity",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: using FIRE-3 default of 1/cm3 (=%g) \n",tag[i],alternate_tag[i],All.CritPhysDensity); continue;}
#else
                if(strcmp("CritPhysDensity",tag[i])==0) {*((double *)addr[i])=100; printf("Tag %s (%s) not set in parameter file: using FIRE-1/2 default of 100/cm3 (=%g) \n",tag[i],alternate_tag[i],All.CritPhysDensity); continue;}
#endif
#endif
#if defined(FIRE_BHS)
                if(strcmp("SinkAccretionFactor",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to Hopkins and Quataert best-estimate (=%g) \n",tag[i],alternate_tag[i],All.SinkAccretionFactor); continue;}
                if(strcmp("SinkEddingtonFactor",tag[i])==0) {*((double *)addr[i])=100; printf("Tag %s (%s) not set in parameter file: defaulting no Eddington-limit in accretion from disk to sink (=%g) \n",tag[i],alternate_tag[i],All.SinkEddingtonFactor); continue;}
                if(strcmp("SeedSinkMass",tag[i])==0) {*((double *)addr[i])=0.7e-8; printf("Tag %s (%s) not set in parameter file: defaulting to upper-limit of normal stellar BHs, assuming code mass units of 1e10 Msun/h (=%g) \n",tag[i],alternate_tag[i],All.SeedSinkMass); continue;}
                if(strcmp("SinkNgbFactor",tag[i])==0) {*((double *)addr[i])=8.0; printf("Tag %s (%s) not set in parameter file: defaulting to standard augment of sink neighbors vs gas (=%g) \n",tag[i],alternate_tag[i],All.SinkNgbFactor); continue;}
                if(strcmp("SinkMaxAccretionRadius",tag[i])==0) {*((double *)addr[i])=5.0; printf("Tag %s (%s) not set in parameter file: defaulting to typical galaxy size assuming code units of kpc/h (=%g) \n",tag[i],alternate_tag[i],All.SinkMaxAccretionRadius); continue;}
                if(strcmp("SinkRadiativeEfficiency",tag[i])==0) {*((double *)addr[i])=0.1; printf("Tag %s (%s) not set in parameter file: defaulting to canonical radiative efficiency (=%g) \n",tag[i],alternate_tag[i],All.SinkRadiativeEfficiency); continue;}
                if(strcmp("SinkFeedbackFactor",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to follow user-defined coefficients for each mechanism (=%g) \n",tag[i],alternate_tag[i],All.SinkFeedbackFactor); continue;}
                if(strcmp("SeedSinkMassSigma",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to a uniform sink seed mass (=%g) \n",tag[i],alternate_tag[i],All.SeedSinkMassSigma); continue;}
                if(strcmp("SeedSinkMinRedshift",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to allow seed creation at all times (=%g) \n",tag[i],alternate_tag[i],All.SeedSinkMinRedshift); continue;}
                if(strcmp("SeedReservoirMass",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to sinks beginning their existence without an active accretion disk (=%g) \n",tag[i],alternate_tag[i],All.SeedReservoirMass); continue;}
#ifdef SINK_PHOTONMOMENTUM
                if(strcmp("Sink_FluxMomentumFactor",tag[i])==0) {*((double *)addr[i])=1; printf("Tag %s (%s) not set in parameter file: defaulting to using actual AGN spectrum for radiative feedback (=%g) \n",tag[i],alternate_tag[i],All.Sink_Rad_MomentumFactor); continue;}
#endif
                if(strcmp("Sink_accreted_fraction",tag[i])==0) {*((double *)addr[i])=0.5; printf("Tag %s (%s) not set in parameter file: defaulting to assume equal sink accretion and outflow rate intrinsically (=%g) \n",tag[i],alternate_tag[i],All.Sink_accreted_fraction); continue;}
                if(strcmp("Sink_outflow_velocity",tag[i])==0) {*((double *)addr[i])=1.e4; printf("Tag %s (%s) not set in parameter file: defaulting to assume mechanical outflow with 1e4 km/s assuming km/s code units (=%g) \n",tag[i],alternate_tag[i],All.Sink_outflow_velocity); continue;}
#if defined(SINK_WIND_SPAWN)
                if(strcmp("Sink_outflow_temperature",tag[i])==0) {*((double *)addr[i])=1.e4; printf("Tag %s (%s) not set in parameter file: defaulting to assuming ISM-type temperatures in internal spawned elements (=%g) \n",tag[i],alternate_tag[i],All.Sink_outflow_temperature); continue;}
#if defined(SINK_SCALE_SPAWNINGMASS_WITH_INITIALMASS)
                if(strcmp("Sink_outflow_particlemass",tag[i])==0) {*((double *)addr[i])=0.01; printf("Tag %s (%s) not set in parameter file: defaulting to assuming spawned cells from the sink have mass a fixed fraction (=%g) of the sink initial formation mass \n",tag[i],alternate_tag[i],All.Sink_outflow_particlemass); continue;}
#endif
#endif
#if defined(SINK_COSMIC_RAYS)
                if(strcmp("Sink_CosmicRay_Injection_Efficiency",tag[i])==0) {*((double *)addr[i])=1.e-2; printf("Tag %s (%s) not set in parameter file: defaulting to assuming CR injection efficiency of ~1 percent (=%g) \n",tag[i],alternate_tag[i],All.Sink_CosmicRay_Injection_Efficiency); continue;}
#endif
#endif
#if defined(TURB_DRIVING)
                if(strcmp("ST_DtFreq",tag[i])==0) {*((double *)addr[i])=-1; printf("Tag %s (%s) not set in parameter file: defaulting to update turbulent driving fields every 0.01 coherence times (=%g) \n",tag[i],alternate_tag[i],All.TurbDriving_Global_DtTurbUpdates); continue;}
                if(strcmp("ST_decay",tag[i])==0) {*((double *)addr[i])=-1; printf("Tag %s (%s) not set in parameter file: defaulting to assume driving-scale mode coherence time is given by expected rms eddy turnover time ~ L_drive / rms v_turb (=%g) \n",tag[i],alternate_tag[i],All.TurbDriving_Global_DecayTime); continue;}
                if(strcmp("ST_SpectForm",tag[i])==0) {*((int *)addr[i])=2; printf("Tag %s (%s) not set in parameter file: defaulting to assume driving follows a Kolmogorov spectrum (=%d) \n",tag[i],alternate_tag[i],All.TurbDriving_Global_DrivingSpectrumKey); continue;}
                if(strcmp("ST_Seed",tag[i])==0) {*((int *)addr[i])=42; printf("Tag %s (%s) not set in parameter file: defaulting to the answer to everything (=%d) \n",tag[i],alternate_tag[i],All.TurbDriving_Global_DrivingRandomNumberKey); continue;}
#ifdef TURB_DRIVING_TARGET_SIGMA
                if(strcmp("TurbDrive_TargetSigma_Radius",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to measuring all gas (=%g) \n",tag[i],alternate_tag[i],All.TurbDriving_TargetSigma_Radius); continue;}
                if(strcmp("TurbDrive_TargetSigma_Kp",tag[i])==0) {*((double *)addr[i])=2.0; printf("Tag %s (%s) not set in parameter file: defaulting to proportional gain (=%g) \n",tag[i],alternate_tag[i],All.TurbDriving_TargetSigma_Kp); continue;}
                if(strcmp("TurbDrive_TargetSigma_Ti",tag[i])==0) {*((double *)addr[i])=0.25; printf("Tag %s (%s) not set in parameter file: defaulting to integral time in units of TurbDrive_MaxWavelength/TurbDrive_ApproxRMSVturb (=%g) \n",tag[i],alternate_tag[i],All.TurbDriving_TargetSigma_Ti); continue;}
#endif
                if(strcmp("ST_SolWeight",tag[i])==0) {*((double *)addr[i])=0.5; printf("Tag %s (%s) not set in parameter file: defaulting to assume the so-called natural mix of modes for pressure-free turbulence (=%g) \n",tag[i],alternate_tag[i],All.TurbDriving_Global_SolenoidalFraction); continue;}
#endif
#ifdef GALSF_FB_FIRE_AGE_TRACERS
                if(strcmp("AgeTracerEventsPerTimeBin",tag[i])==0) {*((double *)addr[i])=10; printf("Tag %s (%s) not set in parameter file: defaulting to aim for ~10 enrichment-age-tracer deposition events per timebin (=%g) \n",tag[i],alternate_tag[i],All.AgeTracerRateNormalization); continue;}
#if !defined(GALSF_FB_FIRE_AGE_TRACERS_CUSTOM)
                if(strcmp("AgeTracerBinStart",tag[i])==0) {*((double *)addr[i])=1.; printf("Tag %s (%s) not set in parameter file: left-edge of first enrichment-age-tracer bin, to determine log spacing (=%g Myr) \n",tag[i],alternate_tag[i],All.AgeTracerBinStart); continue;}
                if(strcmp("AgeTracerBinEnd",tag[i])==0) {*((double *)addr[i])=13700.; printf("Tag %s (%s) not set in parameter file: right-edge of last enrichment-age-tracer bin, to determine log spacing, is at ~t_Hubble (=%g Myr) \n",tag[i],alternate_tag[i],All.AgeTracerBinEnd); continue;}
#endif
#endif
#ifdef EOS_ANEOS
                if(strncmp(tag[i], "AneosTable", 10)==0) { /* unused ANEOS table slots default to 'none'; their per-table solid material to 'not given' */
                    if(id[i] == STRING) {strcpy((char *)addr[i], "none");} else if(id[i] == INT) {*((int *)addr[i]) = -1;} else {*((double *)addr[i]) = NAN;}
                    continue;}
#endif
#ifdef EOS_ELASTIC
                if(strncmp(tag[i], "SolidMaterial_", 14)==0) {*((double *)addr[i]) = NAN; continue;} /* not given: refused in init() only if cells carry the custom material */
                if(strncmp(tag[i], "SolidMaterialPreset", 19)==0) {*((double *)addr[i]) = NAN; continue;} /* not given: the preset keeps the default law */
                if(strcmp(tag[i], "FractureOutOfPlaneExtent")==0) {*((double *)addr[i]) = NAN; continue;} /* not given: refused in init() only if a 1D/2D material uses tensile flaws */
#endif
#ifdef DM_HEATING
                if(strcmp("DM_AnnihilationSigmaV_over_mChi",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to 0 (annihilation channel disabled) \n",tag[i],alternate_tag[i]); continue;}
                if(strcmp("DM_AnnihilationHeatingFraction",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to 0 (no annihilation heating) \n",tag[i],alternate_tag[i]); continue;}
                if(strcmp("DM_DecayRate",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to 0 (decay channel disabled) \n",tag[i],alternate_tag[i]); continue;}
                if(strcmp("DM_DecayHeatingFraction",tag[i])==0) {*((double *)addr[i])=0; printf("Tag %s (%s) not set in parameter file: defaulting to 0 (no decay heating) \n",tag[i],alternate_tag[i]); continue;}
#endif
#ifdef NUCLEAR_NETWORK
                if(strcmp("NuclearNetworkDataFile",tag[i])==0) {strcpy((char *)addr[i], ""); continue;} /* empty = built-in aprox13, no external data needed */
                if(strcmp("NuclearBurningFloor_T",tag[i])==0) {*((double *)addr[i])=1.0e8; continue;} /* default: 10^8 K */
                if(strcmp("NuclearBurningFloor_rho",tag[i])==0) {*((double *)addr[i])=0; continue;} /* default: no density floor */
                if(strcmp("NuclearNSE_T_threshold",tag[i])==0) {*((double *)addr[i])=6.0e9; continue;} /* default: 6 GK */
#endif
#ifdef KETJU_REGULARIZATION
                if(ketju_param_default(tag[i])) {continue;}
#endif
                printf("ERROR. I miss a required value for tag '%s' (or alternate name '%s') in parameter file '%s'.\n", tag[i], alternate_tag[i], fname);
                errorFlag = 1;
            }
        }

#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
        if(!(All.IMFSampleMinMass >= SINGLE_STAR_IMF_MASS_MIN) || !(All.IMFSampleMinMass < All.IMFSampleMaxMass) || !isfinite(All.IMFSampleMaxMass)) { /* checked once: the draws and the sub-event count use these values */
            printf("ERROR: the sampled IMF needs %g <= IMFSampleMinMass < IMFSampleMaxMass [Msun], both finite; IMFSampleMinMass = %g, IMFSampleMaxMass = %g\n",
                   SINGLE_STAR_IMF_MASS_MIN, All.IMFSampleMinMass, All.IMFSampleMaxMass);
            errorFlag = 1;}
#endif
#ifdef GALSF_FB_FIRE_AGE_TRACERS_CUSTOM
        errorFlag += read_agetracerlist(All.AgeTracerListFilename);
#endif
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
        if(!(All.PhotoionMaxSearchRadius > 0)) {printf("ERROR. PhotoionMaxSearchRadius must be positive (physical kpc): it is the limit of every source's search sphere.\n"); errorFlag = 1;}
#endif

        if(All.OutputListOn && errorFlag == 0) {errorFlag += read_outputlist(All.OutputListFilename);} else {All.OutputListLength = 0;}
    }

    MPI_Bcast(&errorFlag, 1, MPI_INT, 0, MPI_COMM_WORLD);

    if(errorFlag)
    {
        gizmo_clean_exit(1);
    }


    /* now communicate the relevant parameters to the other processes */
    MPI_Bcast(&All, sizeof(struct global_data_all_processes), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&g_tree_update_host_below_default_intmax, 1, MPI_INT, 0, MPI_COMM_WORLD);
#ifdef CHIMES
    if(ThisTask == 0)
    {
        ChimesGlobalVars.grain_temperature = (ChimesFloat) Tdust_buf;
        ChimesGlobalVars.T_mol = (ChimesFloat) Tmol_buf;
        ChimesGlobalVars.relativeTolerance = (ChimesFloat) relTol_buf;
        ChimesGlobalVars.absoluteTolerance = (ChimesFloat) absTol_buf;
        ChimesGlobalVars.explicitTolerance = (ChimesFloat) expTol_buf;
        ChimesGlobalVars.reionisation_redshift = (ChimesFloat) z_reion_buf;
    }
    MPI_Bcast(&ChimesGlobalVars, sizeof(struct globalVariables), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&ChimesDataPath, sizeof(ChimesDataPath), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&ChimesEqAbundanceTable, sizeof(ChimesEqAbundanceTable), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&ChimesPhotoIonTable, sizeof(ChimesPhotoIonTable), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&chimes_rad_field_norm_factor, sizeof(double), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&shielding_length_factor, sizeof(double), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&cr_rate, sizeof(double), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&N_chimes_full_output_freq, sizeof(int), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&ChimesEqmMode, sizeof(int), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&ChimesUVBMode, sizeof(int), MPI_BYTE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&ChimesInitIonState, sizeof(int), MPI_BYTE, 0, MPI_COMM_WORLD);
#endif


    /* ok, -NOW- we can properly read the "All" variables; we should do any if/then checks on
     them at this point. if any all variable depends on another, it must be set AFTER this point! */

#ifndef DEVELOPER_MODE
    /*
     %- PFH: these are generally not parameters that should be freely-varied. we're
     %- going to default to hard-coding them, instead, so that only development-level
     %- users are modifying them. However, if you want to set them, here are some
     %- reasonable values that you will need to insert into your parameterfile

     %---- Accuracy of time integration
     ErrTolIntAccuracy       0.010   % <0.02
     CourantFac              0.2 	% <0.40
     MaxRMSDisplacementFac   0.125	% <0.25

     %---- Tree algorithm, force accuracy, domain update frequency
     ErrTolTheta                 0.7	    % 0.7=standard
     ErrTolForceAcc              0.0025	% 0.0025=standard
     %---- Convergence error for evaluating particle volumes
     MaxNumNgbDeviation      0.05    % <<DesNumNgb (values<1 are fine)
     AGS_MaxNumNgbDeviation  2   % same, for adaptive gravsoft: can be much larger

     %--- Dedner Divergence-cleaning Parameters (for MHD)
     DivBcleaningParabolicSigma      0.2  % <1, ~0.2-0.5 needed for stability
     DivBcleaningHyperbolicSigma     1.0  % ~1

     %---------- SPH-Specific Parameters ---------------------------------
     %---- Artificial viscosity
     ArtBulkViscConst    1.0     % multiplies 'standard' AV (use 1.0)
     %---- P&M artificial conductivity (if present); normalized to Alpha_Visc:
     ArtCondConstant     0.25    % multiplies 'standard' (use 0.25-0.5)
     %---- Cullen & Dehnen viscosity suppression
     ViscosityAMin       0.05    % minimum viscosity away from shocks (>0.025)
     ViscosityAMax       2.00    % maximum viscosity in shocks (>1)
     %---- Artificial resistivity (for MHD runs)
     ArtificialResistivityMax    1.  % maximum alpha_B (~1-2) for art. res. (like art. visc)
     */

    All.CourantFac = 0.4;
    All.ErrTolIntAccuracy = 0.02;
#ifdef GENERAL_RELATIVITY /* the more conservative defaults of Lupi (2023) */
    All.CourantFac = 0.2;
    All.ErrTolIntAccuracy = 0.01;
#endif
    All.ErrTolTheta = 0.7;
    All.ErrTolForceAcc = 0.0025;
    All.MaxRMSDisplacementFac = 0.25;
    All.TimeBetStatistics = 1.0e10;
    strcpy(All.ResubmitCommand,"none");
    All.ResubmitOn = 0;
#ifdef HYDRO_SPH
    All.ArtBulkViscConst = 1.0;
#ifdef SPHAV_ARTIFICIAL_CONDUCTIVITY
    All.ArtCondConstant = 0.25;
#endif
#ifdef SPHAV_CD10_VISCOSITY_SWITCH
    All.ViscosityAMin = 0.05;
    All.ViscosityAMax = 2.00;
#endif
#ifdef SPH_TP12_ARTIFICIAL_RESISTIVITY
    All.ArtMagDispConst = 1.0;
#endif
#endif
    
#ifdef DIVBCLEANING_DEDNER
#ifdef MHD_CONSTRAINED_GRADIENT
    All.DivBcleanParabolicSigma = 1.0;
#else
    All.DivBcleanParabolicSigma = 0.2;
#endif
    All.DivBcleanHyperbolicSigma = 1.0;
#endif

#ifdef TURB_DIFF_DYNAMIC
    /* Multi-iteration dynamic diffusion is disabled — untested above 0
       (D. Rennehan). Note the TurbDynamicDiffIterations parameter registration
       is also commented out above (~line 1994), so a value supplied in the
       parameterfile is reported as "ignored" by the parser; this line is the
       authoritative setting and the iteration loop in turb/dynamic_diffusion.cc
       therefore always runs exactly once (iteration 0). */
    All.TurbDynamicDiffIterations = 0;
#endif
#if !defined(SINGLE_STAR_AND_SSP_HYBRID_MODEL)
    if(All.ComovingIntegrationOn) {All.ErrTolForceAcc = 0.005; All.ErrTolIntAccuracy = 0.05;}
#endif
    All.MaxNumNgbDeviation = All.DesNumNgb / 640.;
#ifdef GALSF
    All.MaxNumNgbDeviation = All.DesNumNgb / 64.;
#endif
#if NUMDIMS==3    
    if(All.MaxNumNgbDeviation < 0.05) All.MaxNumNgbDeviation = 0.05;
#endif    
#ifdef EOS_ELASTIC
    All.MaxNumNgbDeviation /= 20.0;
#endif
#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
    All.AGS_MaxNumNgbDeviation = All.AGS_DesNumNgb / 640.;
#ifdef GALSF
    All.AGS_MaxNumNgbDeviation = All.AGS_DesNumNgb / 64.;
#endif
    if(All.AGS_MaxNumNgbDeviation < 0.05) All.AGS_MaxNumNgbDeviation = 0.05;
#endif
#endif // closes DEVELOPER_MODE check //
#ifdef SINK_WIND_SPAWN
    All.SpawnedWindCellID = 1913298393;       // this seems weird, but is the bitshifted version of 1234568912345 for not long IDs.
#endif

#ifdef GALSF
    All.CritOverDensity = 1000.0;
    /* this just needs to be some number >> 1, or else we get nonsense.
     In cosmological runs, star formation is not allowed below this overdensity, to prevent spurious
     star formation at very high redshifts */
#endif
#ifdef GALSF_EFFECTIVE_EQS
    All.CritPhysDensity = 0.0; /* this will be calculated by the code below */
#endif
    All.TypeOfOpeningCriterion = 1;
    /* determines tree cell-opening criterion: 0 for Barnes-Hut, 1 for relative criterion: this
     should only be changed if you -really- know what you're doing! */

#if defined(GRAVITY_ACCURATE_FEWBODY_INTEGRATION)
    if(All.ErrTolIntAccuracy > 0.01) {All.ErrTolIntAccuracy = 0.01;}
    if(All.MaxRMSDisplacementFac > 0.125) {All.MaxRMSDisplacementFac = 0.125;}
    if(All.ErrTolTheta > 0.5) {All.ErrTolTheta = 0.5;}
    if(All.MaxNumNgbDeviation > 0.05) {All.MaxNumNgbDeviation = 0.05;}
#endif
    
#if defined(MAGNETIC) || defined(HYDRO_MESHLESS_FINITE_VOLUME) || defined(SINK_WIND_SPAWN) || defined(GENERAL_RELATIVITY)
    if(All.CourantFac > 0.2) {All.CourantFac = 0.2;}
    /* (PFH) safety factor needed for MHD calc, because people keep using the same CFac as hydro! */
#endif

#if defined(PIC_MHD) && !defined(GRAIN_FLUID_AND_PIC_BOTH_DEFINED)
    All.Grain_Internal_Density=1; All.Grain_Size_Min=1; All.Grain_Size_Max=1; All.Grain_Size_Spectrum_Powerlaw=1; /* in this case these are never used, so we treat them as dummy variables */
#endif

    /* now we're going to do a bunch of checks */
#ifdef KETJU_REGULARIZATION
    ketju_check_params();
#endif
#ifdef CBE_INTEGRATOR_DUST
    if(!(All.Grain_Size_Min > 0) || !(All.Grain_Internal_Density > 0))
    {
        if(ThisTask==0) {printf("CBE dust requires Grain_Size_Min>0 and Grain_Internal_Density>0\n");} endrun(1);
    }
#if defined(CBE_INTEGRATOR_COLLISIONS)
    if(!(All.CBEGrainCrossSectionRenorm >= 0) ||
       !(All.CBEGrainRestitution >= 0 && All.CBEGrainRestitution <= 1))
    {
        if(ThisTask==0) {printf("CBE dust collisions require CBEGrainCrossSectionRenorm>=0 and 0<=CBEGrainRestitution<=1\n");} endrun(1);
    }
#endif
#endif
    /* The working memory pool is checked against what this machine can give a task in
       gizmo_size_memory_arena(), which runs after this and sees the size whether it came from here
       or was worked out from the run itself. Checking it here as well would miss the second case
       and say it twice in the first. */
    if((All.ErrTolIntAccuracy<=0)||(All.ErrTolIntAccuracy>0.05))
    {
        if(ThisTask==0) {printf("ErrTolIntAccuracy must be >0 and <0.05 to ensure stability \n");} endrun(1);
    }
#ifdef SUBFIND_HBT
    hbt_check_parameters();
#endif
    if((All.ErrTolTheta<=0.1)||(All.ErrTolTheta>=0.9))
    {
        if(ThisTask==0) {printf("ErrTolTheta must be >0.1 and <0.9 to ensure stability \n");} endrun(1);
    }
    if((All.CourantFac<=0)||(All.CourantFac>0.5))
    {
        if(ThisTask==0) {printf("CourantFac must be >0 and <0.5 to ensure stability \n");} endrun(1);
    }
#ifdef CR_DYNAMICAL_INJECTION_IN_SNE
    if(!(All.CosmicRay_SNeFraction >= 0. && All.CosmicRay_SNeFraction < 1.))
    {
        if(ThisTask == 0) {printf("CosmicRay_SNeFraction must be in [0, 1) to retain kinetic ejecta energy\n");} endrun(1);
    }
#endif
    if(All.NeighborLoopModeBThresholdSum < -1)
    {
        if(ThisTask==0) {printf("NeighborLoopModeBThresholdSum must be >= -1 (-1 = unset/use per-loop defaults, 0 = disable Mode B on adaptive paths, positive = threshold)\n");} endrun(1);
    }
    if(All.NeighborLoopModeBThresholdMax < -1)
    {
        if(ThisTask==0) {printf("NeighborLoopModeBThresholdMax must be >= -1 (-1 = unset/use per-loop defaults, 0 = disable Mode B on adaptive paths, positive = threshold)\n");} endrun(1);
    }
    if(All.NeighborLoopModeDThresholdSum < -1 || All.NeighborLoopModeDThresholdMax < -1)
    {
        if(ThisTask==0) {printf("NeighborLoopModeDThresholdSum and NeighborLoopModeDThresholdMax must be >= -1 (-1 = unset, 0 = no bound beyond the fewest actives one device batch holds, positive = lower bound on the summed / per-rank-max active count)\n");} endrun(1);
    }
    gizmo_nlr_report_dispatch_thresholds();
    if(All.GPUElementOffloadMinCount < -1 || All.GPUTreeOffloadMinCount < -1 || All.GPUParticleLoopOffloadMinCount < -1 ||
       All.GPUDriftOffloadMinCount < -1 || All.GPUTreeWalkOffloadMinCount < -1 || All.GravityHostWalkBelowActive < -1)
    {
        if(ThisTask==0) {printf("GPUElementOffloadMinCount, GPUTreeOffloadMinCount, GPUParticleLoopOffloadMinCount, GPUDriftOffloadMinCount, GPUTreeWalkOffloadMinCount and GravityHostWalkBelowActive must be >= -1 (-1 = unset, 0 = the device whenever there is any work, positive = the rank-local count from which the work moves to the device)\n");} endrun(1);
    }
    if(All.GravityHostWalkMaxWork < 0)
    {
        if(ThisTask==0) {printf("GravityHostWalkMaxWork must be >= 0 (0 = disabled, positive = work scale for host->device override; discrete GPU: 4x/576x, coherent system memory: 1024x/1800x with >=64 actives)\n");} endrun(1);
    }
    if(All.HostThreadMinCount < -1)
    {
        if(ThisTask==0) {printf("HostThreadMinCount must be >= -1 (-1 = unset, 0 = host loops threaded whenever there is any work, positive = the rank-local count from which they run on all OpenMP threads)\n");} endrun(1);
    }
    if(All.TreeUpdateFullSweep_ActiveFraction < 0)
    {
        if(ThisTask==0) {printf("TreeUpdateFullSweep_ActiveFraction must be >= 0 (0 = the device tree update always drifts every node; larger = it brings current only the kicked chains when the rank-local update fraction is below this)\n");} endrun(1);
    }
    if(All.TreeUpdateHostBelowActive < 0)
    {
        if(ThisTask==0) {printf("TreeUpdateHostBelowActive must be >= 0 (0 = no count-based host routing, positive = rank-local force-update count below which the host tree update is used)\n");} endrun(1);
    }
    gizmo_gpu_offload_report();
#if defined(GALSF_RESOLVEDISM) && defined(GALSF_FB_MECHANICAL)
    if(!(isfinite(All.MaxStellarTimestep) && All.MaxStellarTimestep >= 0)) {if(ThisTask==0) {printf("MaxStellarTimestep must be finite and >=0 [yr] (0 = no limit)\n");} endrun(1);}
#endif
#ifdef GALSF_RESOLVEDISM_SF_CRITERION
    if(!(isfinite(All.FacSfThreshMJ) && All.FacSfThreshMJ > 0)) {if(ThisTask==0) {printf("FacSfThreshMJ must be finite and >0\n");} endrun(1);}
    if(!(isfinite(All.SFCooldownFreeFallFraction) && All.SFCooldownFreeFallFraction >= 0)) {if(ThisTask==0) {printf("SFCooldownFreeFallFraction must be finite and >=0 (0 = no cool-down)\n");} endrun(1);}
#ifdef GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF
    if(!(isfinite(All.nHcutoffSF) && All.nHcutoffSF > 0)) {if(ThisTask==0) {printf("nHcutoffSF must be finite and >0 [cm^-3]\n");} endrun(1);}
#endif
#endif
    if((All.ErrTolForceAcc<=0)||(All.ErrTolForceAcc>=0.01))
    {
        if(ThisTask==0) {printf("ErrTolForceAcc must be >0 and <0.01 to ensure stability \n");} endrun(1);
    }
    if((All.MaxRMSDisplacementFac<=0)||(All.MaxRMSDisplacementFac>0.25))
    {
        if(ThisTask==0) {printf("MaxRMSDisplacementFac must be >0 and <0.25 to ensure stability \n");} endrun(1);
    }
#ifdef HYDRO_SPH
    if((All.ArtBulkViscConst<=0.5)||(All.ArtBulkViscConst>=2.0))
    {
        if(ThisTask==0) {printf("ArtBulkViscConst must be >0.5 and <2 to ensure stability \n");} endrun(1);
    }
#ifdef SPHAV_ARTIFICIAL_CONDUCTIVITY
    if((All.ArtCondConstant<=0)||(All.ArtCondConstant>0.5))
    {
        if(ThisTask==0) {printf("For SPH-mode runs, ArtCondConstant must be >0 and <0.5");} endrun(1);
    }
#endif
#ifdef SPHAV_CD10_VISCOSITY_SWITCH
    if((All.ViscosityAMin<=0.025)||(All.ViscosityAMin>=All.ViscosityAMax)||(All.ViscosityAMin>1.0))
    {
        if(ThisTask==0) {printf("For SPH-mode runs, ViscosityAMin must be >0.025 (stability) and <MIN(1,ViscosityAMax)");} endrun(1);
    }
    if((All.ViscosityAMax<1))
    {
        if(ThisTask==0) {printf("For SPH-mode runs, ViscosityAMax must be >1");} endrun(1);
    }
#endif
#ifdef SPH_TP12_ARTIFICIAL_RESISTIVITY
    if((All.ArtMagDispConst<1)||(All.ArtMagDispConst>2))
    {
        if(ThisTask==0) {printf("For SPH-mode runs, ArtificialResistivityMax must be >1 and <2");} endrun(1);
    }
#endif
#endif
#ifdef DIVBCLEANING_DEDNER
    if((All.DivBcleanParabolicSigma<0.1)||(All.DivBcleanParabolicSigma>1))
    {
        if(ThisTask==0) {printf("Divergence-Cleaning Damping Parameter DivBcleaningParabolicSigma must be >0.1 and <1");} endrun(1);
    }
    if((All.DivBcleanHyperbolicSigma<0.5)||(All.DivBcleanHyperbolicSigma>2))
    {
        if(ThisTask==0) {printf("Divergence-Cleaning Damping Parameter DivBcleanHyperbolicSigma must be >0.5 and <2");} endrun(1);
    }
#endif
    if((All.MaxNumNgbDeviation<=0)||(All.MaxNumNgbDeviation>0.1*All.DesNumNgb))
    {
        if(ThisTask==0) {printf("MaxNumNgbDeviation must be >0 and <0.1*DesNumNgb \n");} endrun(1);
    }
    if(!isnan(All.DesNumNgb))
    {
        if((All.DesNumNgb<KERNEL_NMIN)||(All.DesNumNgb>KERNEL_NMAX))
        {
            if(ThisTask==0) {printf("For the kernel chosen, proper sampling and stability requires DesNumNgb must be >%d and <%d \n",KERNEL_NMIN,KERNEL_NMAX);} endrun(1);
        }
    }
#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
    if((All.AGS_MaxNumNgbDeviation<=0)||(All.AGS_MaxNumNgbDeviation>0.1*All.AGS_DesNumNgb))
    {
        if(ThisTask==0) {printf("AGS_MaxNumNgbDeviation must be >0 and <0.1*AGS_DesNumNgb \n");} endrun(1);
    }
    if(!isnan(All.AGS_DesNumNgb))
    {
        if((All.AGS_DesNumNgb<KERNEL_NMIN)||(All.AGS_DesNumNgb>KERNEL_NMAX))
        {
            if(ThisTask==0) {printf("For the kernel chosen, proper sampling and stability requires AGS_DesNumNgb must be >%d and <%d \n",KERNEL_NMIN,KERNEL_NMAX);} endrun(1);
        }

    }
#endif


    if(All.NumFilesWrittenInParallel < 1 || All.NumFilesWrittenInParallel > NTask)
    {
        if(ThisTask == 0) {printf("NumFilesWrittenInParallel must be at least 1 and no larger than the number of MPI ranks (%d)\n", NTask);} endrun(1);
    }

#if defined(BOX_LONG_X) ||  defined(BOX_LONG_Y) || defined(BOX_LONG_Z)
#if !defined(SELFGRAVITY_OFF) && !defined(GRAVITY_NOT_PERIODIC) && (defined(BOX_PERIODIC) || defined(PMGRID))
    if(ThisTask == 0)
    {
        printf("Code was compiled with BOX_LONG_X/Y/Z and either BOX_PERIODIC or PMGRID, but not with SELFGRAVITY_OFF or GRAVITY_NOT_PERIODIC.\n");
        printf("The gravitational solver does not allow stretched-periodic boxes (cubic-box periodic or non-periodic gravity required).\n");
    }
    endrun(1);
#endif
#endif


#ifdef GR_TABULATED_COSMOLOGY_W
#ifndef GR_TABULATED_COSMOLOGY
    if(ThisTask == 0) {fprintf(stdout, "Code was compiled with GR_TABULATED_COSMOLOGY_W, but not with GR_TABULATED_COSMOLOGY; this is not allowed.\n");} endrun(1);
#endif
#endif






#undef REAL
#undef STRING
#undef INT
#undef MAXTAGS

}


#ifdef GALSF_FB_FIRE_AGE_TRACERS_CUSTOM
int read_agetracerlist(char *fname)
{
    FILE *fd; int count,i=0; char buf[512]; double age_bin;
    if(!(fd = fopen(fname, "r"))) {printf("can't read enrichment-age-tracer list in file '%s'\n", fname); return 1;}
    while(1)
    {
      if(fgets(buf, 500, fd) != buf) {break;}
      count = sscanf(buf, " %lg", &age_bin);
      if(count == 1 || count == 2)
      {
          if(i >= NUM_AGE_TRACERS+1)
          {
              PRINT_WARNING("Too many entries in enrichment-age-tracer list. You should increase NUM_AGE_TRACERS=%d",(int)NUM_AGE_TRACERS);
              endrun(314);
              break;
          }
          All.AgeTracerTimeBins[i] = age_bin;
          i++;
      }
    }
    if(i < NUM_AGE_TRACERS+1) {PRINT_WARNING("Not enough entries in enrichment-age-tracer list. Found %d entries, but we need %d\n", i, NUM_AGE_TRACERS+1); endrun(314);}
    fclose(fd);
    if(ThisTask==0) {printf("Read enrichment-age-tracer bin set. Found %d age bin edges in age list.\n", i); fflush(stdout);}
    return 0;
}
#endif


/*! this function reads a table with a list of desired output times. The table
 *  does not have to be ordered in any way, but may not contain more than
 *  MAXLEN_OUTPUTLIST entries.
 */
int read_outputlist(char *fname)
{
  FILE *fd;
  int count, flag; double output_time;
  char buf[512];

  if(!(fd = fopen(fname, "r")))
    {
      printf("can't read output list in file '%s'\n", fname);
      return 1;
    }

  All.OutputListLength = 0;

  while(1)
    {
      if(fgets(buf, 500, fd) != buf)
	break;

      count = sscanf(buf, " %lg %d ", &output_time, &flag);

      if(count == 1)
	flag = 1;

      if(count == 1 || count == 2)
	{
	  if(All.OutputListLength >= MAXLEN_OUTPUTLIST)
	    {
	      if(ThisTask == 0)
		printf("\ntoo many entries in output-list. You should increase MAXLEN_OUTPUTLIST=%d.\n",
		       (int) MAXLEN_OUTPUTLIST);
	      endrun(13);
	      break;
	    }

	  All.OutputListTimes[All.OutputListLength] = output_time;
	  All.OutputListFlag[All.OutputListLength] = flag;
	  All.OutputListLength++;
	}
    }

  fclose(fd);

  printf("\nfound %d times in output-list.\n", All.OutputListLength);

  return 0;
}


/*! If a restart from restart-files is carried out where the TimeMax variable
 * is increased, then the integer timeline needs to be adjusted. The approach
 * taken here is to reduce the resolution of the integer timeline by factors
 * of 2 until the new final time can be reached within TIMEBASE.
 */
void readjust_timebase(double TimeMax_old, double TimeMax_new)
{
  int i; long long ti_end;

  if(sizeof(long long) != 8)
    {if(ThisTask == 0) {printf("\nType 'long long' is not 64 bit on this platform; this will produce segfaults: need to exit.\n\n");} endrun(555);}

  if(ThisTask == 0)
    {
      printf("\n TimeMax (Time_at_End_of_Simulation) has been augmented to be larger in the parameterfile;\n");
      printf("  We need to adjust integer timeline, which perturbs all the structure of particle timesteps. Usually this is ok, but with some config flags on, your run will suddently be extremely slow (because the code cannot correctly reorder the timeline). In those cases, restarting from a snapshot is recommended.\n\n");
    }

  if(TimeMax_new < TimeMax_old)
    {if(ThisTask == 0) {printf("\n You cannot reduce TimeMax (Time_at_End_of_Simulation) in the parameterfile, in a restart [this breaks the integer timeline]. Simply stop the run when desired, instead. Quitting.\n");} endrun(556);}

  if(All.ComovingIntegrationOn) {ti_end = (long long) (log(TimeMax_new / All.TimeBegin) / All.Timebase_interval);}
    else {ti_end = (long long) ((TimeMax_new - All.TimeBegin) / All.Timebase_interval);}

#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
  if(ti_end > TIMEBASE) {
      /* Remove expired histories before live deadlines round upward and the clock rounds down. */
      for(int i = 0; i < NumPart; i++) {
          if(P[i].Type != 0) {continue;}
          auto &crossing = CellP[i].CRShock;
          if(crossing.expiry <= All.Ti_Current) {crossing.clear_balance();}
          if(crossing.accepted_expiry <= All.Ti_Current) {crossing.accepted_expiry = 0;}
      }
  }
#endif

  while(ti_end > TIMEBASE)
  {
      All.Timebase_interval *= 2.0;
      ti_end /= 2;
      All.Ti_Current /= 2;
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
      All.Ti_Photoion /= 2;
      for(i = 0; i < N_gas; i++) {CellP[i].PhotoionizedUntil = CellP[i].PhotoionizedUntil / 2 + (CellP[i].PhotoionizedUntil & 1);} /* rounded up: a valid mark stays valid */
#endif
#ifdef PMGRID
      All.PM_Ti_begstep /= 2;
      All.PM_Ti_endstep /= 2;
#endif
#ifdef TURB_DRIVING
      StTPrev /= 2;
      StTUpdatedAt /= 2;
#endif
      if(All.HighestActiveTimeBin > 0) {All.HighestActiveTimeBin--;} /* every occupied bin moves down by one below */
      if(All.HighestOccupiedTimeBin > 0) {All.HighestOccupiedTimeBin--;}

    for(i = 0; i < NumPart; i++)
	{
        P[i].Ti_begstep /= 2;
        P[i].Ti_current /= 2;
        host_walk_shadow_update_particle(i);
        P[i].dt_step /= 2;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
        if(P[i].Type == 0) {
            auto &crossing = CellP[i].CRShock;
            crossing.expiry = crossing.expiry / 2 + (crossing.expiry & 1);
            crossing.accepted_expiry = crossing.accepted_expiry / 2 + (crossing.accepted_expiry & 1);
        }
#endif
        if(P[i].wakeup > 0 && wakeup_timebin_from_flag(P[i].wakeup) > 0) {P[i].wakeup = wakeup_flag_from_timebin(wakeup_timebin_from_flag(P[i].wakeup) - 1);} /* a pending request names its waker's bin, which moves down with the others */
        if(P[i].TimeBin > 0)
	    {
	      P[i].TimeBin--;
	      if(P[i].TimeBin <= 0) {printf("Attempted to restructure integer timeline but ran into an error in readjust_timebase(). The minimum timebin for particle %d has been reached -- need smaller timesteps. Exiting.\n", i); endrun(8765);}
	    }
	}
  }
  /* The flags restored from the restart files mark the bins synchronised now in the OLD bin numbering, and the resume
     builds its first active list from them before any sync point recomputes them: with the particles' bins lowered,
     particles in the middle of a step would be treated as active. Recompute them in the new numbering, by the same rule
     find_next_sync_point_and_drift uses. */
  for(i = 1, TimeBinActive[0] = 1; i < TIMEBINS; i++) {TimeBinActive[i] = ((All.Ti_Current % GET_INTEGERTIME_FROM_TIMEBIN(i)) == 0) ? 1 : 0;}
  All.TimeMax = TimeMax_new;
}
