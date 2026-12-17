/*! \file precompiler_logic.h
 *  \brief logic statements that need to be near the top of variable definitions.
 */

/*------- Things that are always recommended (this must follow loading GIZMO_config.h!) -------*/
/* also many logical options to force 'parent' or 'top-level' flags to be enabled for the appropriate methods, if we have enabled something using those methods */

/* macro definition we will use throughout below, make sure this is defined up-top here */
#define DO_PREPROCESSOR_EXPAND_(VAL)  VAL ## 1
#define EXPAND_PREPROCESSOR_(VAL)     DO_PREPROCESSOR_EXPAND_(VAL) /* checks for a NON-ZERO value of this parameter */
#define CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(VAL) !(EXPAND_PREPROCESSOR_(VAL) == 1) /* returns True if a non-zero int value of VAL is set */

/* older spellings of renamed Config.sh flags that setups still use (or that are easy to type): accepted as aliases */
#if defined(MERGESPLIT_HARDCODE_MAX_MASS) && defined(MERGE_SPLIT_HARDCODE_MAX_MASS) && !defined(MERGE_SPLIT_HARDCODE_MAX_MASS_FROM_OLDER_SPELLING)
#error "Set only MERGE_SPLIT_HARDCODE_MAX_MASS (MERGESPLIT_HARDCODE_MAX_MASS is its older spelling)"
#elif defined(MERGESPLIT_HARDCODE_MAX_MASS) && !defined(MERGE_SPLIT_HARDCODE_MAX_MASS)
#define MERGE_SPLIT_HARDCODE_MAX_MASS MERGESPLIT_HARDCODE_MAX_MASS
#define MERGE_SPLIT_HARDCODE_MAX_MASS_FROM_OLDER_SPELLING /* this file is included more than once per file: the alias above is ours, not a second user setting */
#endif
#if defined(MERGESPLIT_HARDCODE_MIN_MASS) && defined(MERGE_SPLIT_HARDCODE_MIN_MASS) && !defined(MERGE_SPLIT_HARDCODE_MIN_MASS_FROM_OLDER_SPELLING)
#error "Set only MERGE_SPLIT_HARDCODE_MIN_MASS (MERGESPLIT_HARDCODE_MIN_MASS is its older spelling)"
#elif defined(MERGESPLIT_HARDCODE_MIN_MASS) && !defined(MERGE_SPLIT_HARDCODE_MIN_MASS)
#define MERGE_SPLIT_HARDCODE_MIN_MASS MERGESPLIT_HARDCODE_MIN_MASS
#define MERGE_SPLIT_HARDCODE_MIN_MASS_FROM_OLDER_SPELLING /* this file is included more than once per file: the alias above is ours, not a second user setting */
#endif

/* set default slope limiters */
#if !defined(SLOPE_LIMITER_TOLERANCE)
#define SLOPE_LIMITER_TOLERANCE 1
#endif

/* lock the 'default' hydro mode */
#if !(defined(HYDRO_MESHLESS_FINITE_VOLUME) || defined(HYDRO_MESHLESS_FINITE_MASS) || defined(HYDRO_DENSITY_SPH) || defined(HYDRO_PRESSURE_SPH)) // default solver is not defined
#if (defined(HYDRO_FIX_MESH_MOTION) && (HYDRO_FIX_MESH_MOTION != 7)) || defined(HYDRO_REGULAR_GRID)
#define HYDRO_MESHLESS_FINITE_VOLUME /* only makes sense to use this modules with this 'backbone' of MFV here */
#else
#define HYDRO_MESHLESS_FINITE_MASS   /* otherwise default to MFM if nothing is specified */
#endif
#endif

/* ----- general relativity (gr/gr.h): Lupi 2023 (GR hydro). The metric is prescribed (no self-gravity) ----- */
#ifdef GENERAL_RELATIVITY
#ifdef MAGNETIC
#error "GENERAL_RELATIVITY is hydrodynamics only in this version: GR MHD is not available"
#endif
#if defined(HYDRO_DENSITY_SPH) || defined(HYDRO_PRESSURE_SPH)
#error "GENERAL_RELATIVITY does not work with the SPH solvers"
#endif
#ifndef GR_METRIC
#define GR_METRIC (1)                 /* default: Kerr (Schwarzschild for GR_Spin=0) */
#endif
#if ((GENERAL_RELATIVITY != 0) && (GENERAL_RELATIVITY != 1)) || (GR_METRIC > 1)
#error "GENERAL_RELATIVITY must be 0 (HLL) or 1 (HLLC), and GR_METRIC 0 (Minkowski), 1 (Kerr) or negative (tabulated)"
#endif
#ifndef SELFGRAVITY_OFF
#define SELFGRAVITY_OFF               /* the metric is prescribed: no Newtonian self-gravity */
#endif
#if (GR_METRIC==1)
#ifndef GR_METRIC_USE_BOYER_LINDQUIST
#define GR_METRIC_USE_KERR_SCHILD    /* Kerr-Schild coordinates by default for a single black hole */
#endif
#endif
#if (GR_METRIC>0)
#ifndef PARTICLE_EXCISION
#define PARTICLE_EXCISION             /* the cells inside GR_EXCISION_RADIUS horizon radii are removed */
#endif
#ifndef GR_EXCISION_RADIUS
#define GR_EXCISION_RADIUS (1.05)     /* in units of the horizon radius */
#endif
#endif
#endif

/* define the default mesh-motion assumption, if this is not provided by the user */
#if !defined(HYDRO_FIX_MESH_MOTION)
#if defined(HYDRO_REGULAR_GRID)
#define HYDRO_FIX_MESH_MOTION 0     /* default to non-moving for regular grids */
#else
#define HYDRO_FIX_MESH_MOTION 5     /* otherwise default to smoothed motion, only relevant for MFV (MFM/SPH will always move with flow) */
#endif
#endif

/* determine whether the mesh is adaptive via splitting/merging (refinement) or 'frozen' to the initial number of elements */
#if !defined(PREVENT_PARTICLE_MERGE_SPLIT) && (HYDRO_FIX_MESH_MOTION<5)
#define PREVENT_PARTICLE_MERGE_SPLIT  /* particle merging/splitting doesn't make sense with frozen grids */
#endif

#if (defined(HYDRO_DENSITY_SPH) || defined(HYDRO_PRESSURE_SPH)) && !defined(HYDRO_SPH)
#define HYDRO_SPH               /* top-level flag for SPH: must be enabled if any SPH method is used */
#endif
#ifdef HYDRO_SPH
#if !defined(SPH_DISABLE_CD10_ARTVISC) && !(defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)) // fancy viscosity switches assume positive pressures //
#define SPHAV_CD10_VISCOSITY_SWITCH        /* Enables Cullen & Dehnen 2010 'inviscid sph' (viscosity suppression outside shocks) */
#endif
#ifndef SPH_DISABLE_PM_CONDUCTIVITY
#define SPHAV_ARTIFICIAL_CONDUCTIVITY      /* Enables mixing entropy (J.Read's improved Price-Monaghan conductivity with Cullen-Dehnen switches) */
#endif
#endif

#if defined(DILATION_FOR_STELLAR_KINEMATICS_ONLY) && !defined(USE_TIMESTEP_DILATION_FOR_ZOOMS)
#define USE_TIMESTEP_DILATION_FOR_ZOOMS
#endif
#if defined(SPECIAL_POINT_WEIGHTED_MOTION) && !defined(SPECIAL_POINT_MOTION)
#define SPECIAL_POINT_MOTION /* flag only; SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES defaults to 5 below */
#endif
#if defined(SPECIAL_POINT_MOTION) && !defined(SINK_CALC_DISTANCES)
#define SINK_CALC_DISTANCES
#endif
#if defined(DILATION_FOR_STELLAR_KINEMATICS_ONLY) && !defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM) && !defined(SPECIAL_POINT_MOTION)
#define STELLAR_DILATION_LOCAL_FRAME
#endif

#if defined(EOS_DAMAGE_POROSITY)
/* damage + porosity bitfield (bit 0 fracture damage, bit 1 pressure-dependent strength, bit 2 P-alpha Jutzi) auto-implies elastic+Tillotson machinery */
#ifndef EOS_TILLOTSON
#define EOS_TILLOTSON
#endif
#ifndef EOS_ELASTIC
#define EOS_ELASTIC
#endif
#endif

#if defined(EOS_ELASTIC_MELT) && !defined(EOS_ELASTIC)
#define EOS_ELASTIC /* thermal softening (melt) is a property of the elastic solids */
#endif
/* a solid strength that depends on the evolving state (pressure-dependent rock strength, EOS_DAMAGE_POROSITY model 2; thermal softening,
   EOS_ELASTIC_MELT): the deviatoric stress is projected onto it after every accepted equation-of-state refresh (refresh_eos_and_project) */
#if defined(EOS_ELASTIC) && ((defined(EOS_DAMAGE_POROSITY) && ((EOS_DAMAGE_POROSITY) & 2)) || defined(EOS_ELASTIC_MELT))
#define ELASTIC_STATE_DEPENDENT_STRENGTH
#endif

#if defined(COOL_PLANET_HEATING)
/* radiogenic + accretional heating; solid material required */
#ifndef EOS_TILLOTSON
#define EOS_TILLOTSON
#endif
#endif

#if defined(EOS_ELASTIC)
#if !defined(DISABLE_SURFACE_VOLCORR) && !defined(HYDRO_KERNEL_SURFACE_VOLCORR)
#define HYDRO_KERNEL_SURFACE_VOLCORR
#endif
#if !defined(DISABLE_EXPLICIT_VOLUME_INTEGRATION) && !defined(HYDRO_EXPLICITLY_INTEGRATE_VOLUME)
#define HYDRO_EXPLICITLY_INTEGRATE_VOLUME
#endif
#endif

/* nuclear network requires Helmholtz EOS, metals tracking, and automatically enables Ye/Abar tracking */
#ifdef NUCLEAR_NETWORK
#ifndef EOS_HELMHOLTZ
#define EOS_HELMHOLTZ
#endif
#ifndef EOS_CARRIES_YE
#define EOS_CARRIES_YE
#endif
#ifndef EOS_CARRIES_ABAR
#define EOS_CARRIES_ABAR
#endif
#ifndef METALS
#define METALS  /* nuclear species ride in the Metallicity[] passive scalar array */
#endif
#ifndef NUCLEAR_NETWORK_SOLVER
#define NUCLEAR_NETWORK_SOLVER 0
#endif
#ifndef NUCLEAR_NETWORK_NSPECIES
#define NUCLEAR_NETWORK_NSPECIES 13
#endif
#define NUM_NUCLEAR_SPECIES NUCLEAR_NETWORK_NSPECIES
#if (NUCLEAR_NETWORK_SOLVER == 2)
#error "NUCLEAR_NETWORK_SOLVER=2 is a stub that does no burning (nuclear/nuclear_torch.cc marks where an external network can be connected): use 0 (built-in) or 1 (SkyNet)"
#elif (NUCLEAR_NETWORK_SOLVER != 0) && (NUCLEAR_NETWORK_SOLVER != 1)
#error "NUCLEAR_NETWORK_SOLVER must be 0 (built-in network) or 1 (SkyNet)"
#endif
#if (NUCLEAR_NETWORK_NSPECIES != 13)
#error "NUCLEAR_NETWORK_NSPECIES must be 13: both solvers use the 13-species table"
#endif
#if (NUCLEAR_NETWORK_SOLVER == 1) && (defined(NUCLEAR_NETWORK_NSE_TABLE) || defined(NUCLEAR_NETWORK_NEUTRINOS))
#error "NUCLEAR_NETWORK_NSE_TABLE and NUCLEAR_NETWORK_NEUTRINOS work with the built-in network only, not with SkyNet"
#endif
#ifdef NUCLEAR_NETWORK_NEUTRINOS
#ifndef RADTRANSFER
#define RADTRANSFER  /* neutrino transport requires RT framework */
#endif
#define RT_NEUTRINO_ELECTRON
#define RT_NEUTRINO_ANTIELECTRON
#define RT_NEUTRINO_HEAVY
#endif
#endif

#if (defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_HELMHOLTZ) || defined(EOS_ANEOS) || defined(COSMIC_RAY_FLUID) || defined(RT_RADPRESSURE_IN_HYDRO) || defined(EOS_TRUELOVE_PRESSURE) || defined(TRUELOVE_CRITERION_PRESSURE) || defined(EOS_GMC_BAROTROPIC) || defined(COSMIC_RAY_SUBGRID_LEBRON)) && !defined(EOS_GENERAL)
#define EOS_GENERAL
#endif

#ifdef HYDRO_MULTIFLUID
#ifndef EOS_GENERAL
#define EOS_GENERAL
#endif
#endif

#if defined(HYDRO_MULTIFLUID_DM_COOLING) && (!defined(HYDRO_MULTIFLUID_DM) || !defined(COOLING))
#error "HYDRO_MULTIFLUID_DM_COOLING requires HYDRO_MULTIFLUID_DM and COOLING."
#endif

/* =========================================================================
 * Continuum Vlasov (CBE_INTEGRATOR) convenience wrappers & defaults.
 * All four wrappers take a positive basis count (=N_basis):
 *   GRAIN_FLUID_VLASOV_ONDUSTGRID=N : Type 3 (bit 8) own-mesh dust Vlasov
 *   GRAIN_FLUID_VLASOV_ONGASGRID=N  : Type 0 gas-mesh dust Vlasov
 *   RT_MC_VLASOV=N                  : own-mesh photon packet Vlasov (default Type 2 = bit 4)
 *   RT_VET_VLASOV=N                 : Type 0 gas-mesh radiation Vlasov
 * ========================================================================= */
#if defined(GRAIN_FLUID_VLASOV_ONDUSTGRID) && defined(GRAIN_FLUID_VLASOV_ONGASGRID)
#error "GRAIN_FLUID_VLASOV_ONDUSTGRID and GRAIN_FLUID_VLASOV_ONGASGRID are mutually exclusive."
#endif
#if defined(GRAIN_FLUID_VLASOV_ONGASGRID) && defined(RT_MC_VLASOV) && !defined(RT_VET_VLASOV)
#error "Mixing gas-mesh dust (GRAIN_FLUID_VLASOV_ONGASGRID) with packet-only RT (RT_MC_VLASOV) is not yet supported (add RT_VET_VLASOV for mixed RT, or use GRAIN_FLUID_VLASOV_ONDUSTGRID)."
#endif

#ifdef GRAIN_FLUID_VLASOV_ONDUSTGRID
#if ((GRAIN_FLUID_VLASOV_ONDUSTGRID + 0) <= 0)
#error "GRAIN_FLUID_VLASOV_ONDUSTGRID requires a positive integer basis count (e.g. GRAIN_FLUID_VLASOV_ONDUSTGRID=8)."
#endif
#ifndef CBE_INTEGRATOR
#define CBE_INTEGRATOR (GRAIN_FLUID_VLASOV_ONDUSTGRID)
#elif ((CBE_INTEGRATOR) != (GRAIN_FLUID_VLASOV_ONDUSTGRID))
#error "GRAIN_FLUID_VLASOV_ONDUSTGRID and CBE_INTEGRATOR must specify the same basis count."
#endif
#ifndef GRAIN_FLUID
#define GRAIN_FLUID
#endif
#ifndef CBE_INTEGRATOR_DUST
#define CBE_INTEGRATOR_DUST
#endif
#endif

#ifdef GRAIN_FLUID_VLASOV_ONGASGRID
#if ((GRAIN_FLUID_VLASOV_ONGASGRID + 0) <= 0)
#error "GRAIN_FLUID_VLASOV_ONGASGRID requires a positive integer basis count (e.g. GRAIN_FLUID_VLASOV_ONGASGRID=8)."
#endif
#ifndef CBE_INTEGRATOR
#define CBE_INTEGRATOR (GRAIN_FLUID_VLASOV_ONGASGRID)
#elif ((CBE_INTEGRATOR) != (GRAIN_FLUID_VLASOV_ONGASGRID))
#error "GRAIN_FLUID_VLASOV_ONGASGRID and CBE_INTEGRATOR must specify the same basis count."
#endif
#ifndef GRAIN_FLUID
#define GRAIN_FLUID
#endif
#ifndef CBE_INTEGRATOR_DUST
#define CBE_INTEGRATOR_DUST
#endif
#ifndef CBE_INTEGRATOR_ON_GAS_MESH
#define CBE_INTEGRATOR_ON_GAS_MESH
#endif
#endif

#ifdef RT_MC_VLASOV
#if ((RT_MC_VLASOV + 0) <= 0)
#error "RT_MC_VLASOV requires a positive integer angular basis count per frequency band (e.g. RT_MC_VLASOV=4)."
#endif
#ifndef CBE_INTEGRATOR
#define CBE_INTEGRATOR (RT_MC_VLASOV)
#elif ((CBE_INTEGRATOR) != (RT_MC_VLASOV))
#error "RT_MC_VLASOV and CBE_INTEGRATOR (or a dust Vlasov wrapper) must specify the same basis count."
#endif
#ifndef CBE_INTEGRATOR_RADIATION
#define CBE_INTEGRATOR_RADIATION
#endif
#ifndef CBE_INTEGRATOR_RADIATION_PARTICLETYPES
#define CBE_INTEGRATOR_RADIATION_PARTICLETYPES 4 /* default Type 2 (bit 1<<2) own-mesh photon packets; override with CBE_INTEGRATOR_RADIATION_PARTICLETYPES */
#endif
#endif

#ifdef RT_VET_VLASOV
#if ((RT_VET_VLASOV + 0) <= 0)
#error "RT_VET_VLASOV requires a positive integer angular basis count per frequency band (e.g. RT_VET_VLASOV=4)."
#endif
#ifndef CBE_INTEGRATOR
#define CBE_INTEGRATOR (RT_VET_VLASOV)
#elif ((CBE_INTEGRATOR) != (RT_VET_VLASOV))
#error "RT_VET_VLASOV and CBE_INTEGRATOR (or a dust Vlasov wrapper) must specify the same basis count."
#endif
#ifndef CBE_INTEGRATOR_RADIATION
#define CBE_INTEGRATOR_RADIATION
#endif
#ifndef CBE_INTEGRATOR_ON_GAS_MESH
#define CBE_INTEGRATOR_ON_GAS_MESH
#endif
#endif

#if defined(GRAIN_FLUID_VLASOV_ONDUSTGRID) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
#error "GRAIN_FLUID_VLASOV_ONDUSTGRID cannot be combined with CBE_INTEGRATOR_ON_GAS_MESH (use GRAIN_FLUID_VLASOV_ONGASGRID instead)."
#endif

#ifdef GRAIN_FLUID_VLASOV_ONDUSTGRID
#ifndef CBE_INTEGRATOR_PARTICLETYPES
#define CBE_INTEGRATOR_PARTICLETYPES 8 /* Type 3 grains (matches GRAIN_PTYPES in global_data_all_struct.h) */
#elif (((CBE_INTEGRATOR_PARTICLETYPES) & 8) == 0)
#error "GRAIN_FLUID_VLASOV_ONDUSTGRID requires Type 3 (bit 8) in CBE_INTEGRATOR_PARTICLETYPES."
#endif
#elif defined(RT_MC_VLASOV) && !defined(CBE_INTEGRATOR_ON_GAS_MESH) && !defined(CBE_INTEGRATOR_PARTICLETYPES)
#define CBE_INTEGRATOR_PARTICLETYPES 0 /* standalone packet RT: do not activate Type-1 massive CBE */
#endif

#if defined(RT_MC_VLASOV) && (((CBE_INTEGRATOR_RADIATION_PARTICLETYPES) <= 0) || (((CBE_INTEGRATOR_RADIATION_PARTICLETYPES) & ~62) != 0))
#error "CBE_INTEGRATOR_RADIATION_PARTICLETYPES must be a non-empty bitmask of non-gas types 1..5 (bits 2, 4, 8, 16, 32)."
#endif
#if defined(RT_MC_VLASOV) && defined(CBE_INTEGRATOR_PARTICLETYPES) && ((((CBE_INTEGRATOR_PARTICLETYPES) & ~1) & (CBE_INTEGRATOR_RADIATION_PARTICLETYPES)) != 0)
#error "CBE_INTEGRATOR_RADIATION_PARTICLETYPES cannot overlap non-gas massive types in CBE_INTEGRATOR_PARTICLETYPES when using RT_MC_VLASOV."
#endif

#if defined(CBE_INTEGRATOR_NO_SECONDMOMENT) && (defined(CBE_INTEGRATOR_SECONDMOMENT) || defined(CBE_INTEGRATOR_HEATFLUX) || defined(CBE_INTEGRATOR_DUST))
#error "CBE_INTEGRATOR_NO_SECONDMOMENT cannot be combined with CBE_INTEGRATOR_SECONDMOMENT, CBE_INTEGRATOR_HEATFLUX, or CBE_INTEGRATOR_DUST."
#endif
#if defined(CBE_INTEGRATOR_NO_GRADIENTS) && defined(CBE_INTEGRATOR_WITHGRADIENTS)
#error "CBE_INTEGRATOR_NO_GRADIENTS cannot be combined with CBE_INTEGRATOR_WITHGRADIENTS."
#endif

#if defined(CBE_INTEGRATOR_ON_GAS_MESH) && !defined(CBE_INTEGRATOR)
#error "CBE_INTEGRATOR_ON_GAS_MESH requires CBE_INTEGRATOR."
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && !defined(CBE_INTEGRATOR)
#error "CBE_INTEGRATOR_RADIATION requires CBE_INTEGRATOR."
#endif
#if defined(CBE_INTEGRATOR_ON_GAS_MESH) && (defined(HYDRO_SPH) || defined(GENERAL_RELATIVITY))
#error "CBE_INTEGRATOR_ON_GAS_MESH requires Newtonian meshless finite-volume hydro."
#endif
#if defined(CBE_INTEGRATOR_DUST) && !defined(CBE_INTEGRATOR)
#error "CBE_INTEGRATOR_DUST requires CBE_INTEGRATOR."
#endif
#if defined(CBE_INTEGRATOR_DUST) && !defined(GRAIN_FLUID)
#error "CBE_INTEGRATOR_DUST requires GRAIN_FLUID."
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(PIC_MHD)
#error "CBE_INTEGRATOR_DUST is incompatible with PIC_MHD."
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_ON_GAS_MESH) && defined(HYDRO_MULTIFLUID)
#error "Gas-anchored CBE dust is incompatible with HYDRO_MULTIFLUID."
#endif
#if defined(CBE_INTEGRATOR_DUST) && (BOX_SPATIAL_DIMENSION == 1) && defined(GRAIN_LORENTZFORCE)
#error "CBE dust Lorentz rotation requires at least two spatial dimensions."
#endif

#if defined(CBE_INTEGRATOR)
#ifndef CBE_INTEGRATOR_PARTICLETYPES
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
#define CBE_INTEGRATOR_PARTICLETYPES 1
#else
#define CBE_INTEGRATOR_PARTICLETYPES 2
#endif
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && (!defined(CBE_INTEGRATOR_ON_GAS_MESH) || (defined(CBE_INTEGRATOR_RADIATION_PARTICLETYPES) && ((CBE_INTEGRATOR_RADIATION_PARTICLETYPES & ~1) != 0)))
#define CBE_INTEGRATOR_RAD_OWN_MESH
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH) && !defined(CBE_INTEGRATOR_RADIATION_PARTICLETYPES)
#define CBE_INTEGRATOR_RADIATION_PARTICLETYPES ((CBE_INTEGRATOR_PARTICLETYPES) & ~1)
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH) && ((CBE_INTEGRATOR_RADIATION_PARTICLETYPES & 1) != 0)
#error "CBE_INTEGRATOR_RADIATION_PARTICLETYPES cannot place Type 0 gas on the radiation packet mesh."
#endif
#if defined(GRAIN_FLUID_VLASOV_ONDUSTGRID) && defined(CBE_INTEGRATOR_RAD_OWN_MESH) && (((CBE_INTEGRATOR_RADIATION_PARTICLETYPES) & 8) != 0)
#error "CBE_INTEGRATOR_RADIATION_PARTICLETYPES cannot overlap Type 3 (bit 8) reserved by GRAIN_FLUID_VLASOV_ONDUSTGRID (set a disjoint CBE_INTEGRATOR_RADIATION_PARTICLETYPES, e.g. 4)."
#endif
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
#define CBE_INTEGRATOR_RAD_DOES_TYPE(t) (((CBE_INTEGRATOR_RADIATION_PARTICLETYPES) & (1 << (t))) != 0)
#define CBE_INTEGRATOR_MASSIVE_DOES_TYPE(t) (CBE_INTEGRATOR_DOES_TYPE(t) && !CBE_INTEGRATOR_RAD_DOES_TYPE(t))
#if ((((CBE_INTEGRATOR_PARTICLETYPES) & ~1) & ~(CBE_INTEGRATOR_RADIATION_PARTICLETYPES)) != 0)
#define CBE_INTEGRATOR_OWN_MESH
#endif
#else
#define CBE_INTEGRATOR_RAD_DOES_TYPE(t) 0
#define CBE_INTEGRATOR_MASSIVE_DOES_TYPE(t) CBE_INTEGRATOR_DOES_TYPE(t)
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
#if ((CBE_INTEGRATOR_PARTICLETYPES & ~1) != 0)
#define CBE_INTEGRATOR_OWN_MESH
#endif
#elif (CBE_INTEGRATOR_PARTICLETYPES != 0)
#define CBE_INTEGRATOR_OWN_MESH
#endif
#endif
#endif

#if defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH) || defined(DM_FUZZY)
#define AGS_FACE_CALCULATION_IS_ACTIVE
#endif

#if defined(GRAIN_COLLISIONS) && !(defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_OWN_MESH) && ((CBE_INTEGRATOR_PARTICLETYPES & 8) != 0))
#ifndef DM_SIDM
#define DM_SIDM 8 /* use the SIDM module to handle scattering of otherwise-collisionless particles against each other -- set to Particle Type=3 here */
#elif ((DM_SIDM) != 8)
#error "GRAIN_COLLISIONS requires DM_SIDM=8 (cannot combine stochastic grain collisions with a different DM_SIDM bitmask)."
#endif
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH) && defined(DM_SIDM) && (((CBE_INTEGRATOR_RADIATION_PARTICLETYPES) & (DM_SIDM)) != 0)
#error "CBE_INTEGRATOR_RADIATION_PARTICLETYPES cannot overlap DM_SIDM (including Type 3 = bit 8 from GRAIN_COLLISIONS)."
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH) && defined(DM_SIDM) && ((((CBE_INTEGRATOR_PARTICLETYPES) & ~1) & (DM_SIDM)) != 0)
#error "Massive own-mesh CBE types in CBE_INTEGRATOR_PARTICLETYPES cannot overlap DM_SIDM."
#endif

#if defined(CBE_INTEGRATOR)
#define CBE_INTEGRATOR_NBASIS (CBE_INTEGRATOR)
#if !defined(CBE_INTEGRATOR_NO_SECONDMOMENT) && !defined(CBE_INTEGRATOR_SECONDMOMENT)
#define CBE_INTEGRATOR_SECONDMOMENT
#endif
#if !defined(CBE_INTEGRATOR_NO_GRADIENTS) && !defined(CBE_INTEGRATOR_WITHGRADIENTS)
#define CBE_INTEGRATOR_WITHGRADIENTS
#endif
#if !defined(OUTPUT_POTENTIAL)
#define OUTPUT_POTENTIAL
#endif
#if defined(CBE_INTEGRATOR_OUTPUT_MOREINFO) && !defined(OUTPUT_ADDITIONAL_RUNINFO)
#define OUTPUT_ADDITIONAL_RUNINFO
#endif
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
#define CBE_INTEGRATOR_DOES_TYPE(t) (((1<<(t)) & ((CBE_INTEGRATOR_PARTICLETYPES) & ~1)) != 0)
#else
#define CBE_INTEGRATOR_DOES_TYPE(t) (((1<<(t)) & (CBE_INTEGRATOR_PARTICLETYPES)) != 0)
#endif
#if defined(CBE_INTEGRATOR_DUST) && (defined(GRAIN_COLLISIONS) || (defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7)))
#ifndef CBE_INTEGRATOR_COLLISIONS
#define CBE_INTEGRATOR_COLLISIONS
#endif
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH) && defined(CBE_INTEGRATOR_WITHGRADIENTS) && !defined(CBE_INTEGRATOR_RAD_OWN_MESH) && !defined(DM_SIDM)
/* RAD_OWN is excluded: its packet-gradient pass runs between the massive
 * gradients and AGSForce, and its ghost import would renumber the corridor pool. */
#define CBE_NEIGHBOUR_CORRIDOR /* CBEGrad's two passes and AGSForce share one ghost import and one neighbour list per subgroup (sidm/cbe_integrator_gradients.cc); SIDM types never carry CBE, so a DM_SIDM build keeps the separate searches */
#endif
/* CBE collision operators: each can be given a different numerical code to check against in the subroutines employing them */
#define CBE_COLLISION_MODEL_BGK_ISOTROPIC 1 /* isotropic elastic hard-sphere relaxation to Maxwellian (BGK) */
#ifdef CBE_INTEGRATOR_COLLISIONS
#ifndef CBE_COLLISION_MODEL
#define CBE_COLLISION_MODEL CBE_COLLISION_MODEL_BGK_ISOTROPIC
#endif
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH) && !defined(ADAPTIVE_GRAVSOFT_FORALL)
/* Own-mesh photon packets need AGS kernel radii and faces even when self-gravity is off.
 * Include any active massive own-mesh and DM_SIDM types in the derived bitmask so the
 * shared AGS neighbor selector does not drop them when ADAPTIVE_GRAVSOFT_FORALL is defined. */
#if defined(CBE_INTEGRATOR_OWN_MESH) && defined(DM_SIDM)
#define ADAPTIVE_GRAVSOFT_FORALL (((CBE_INTEGRATOR_PARTICLETYPES) & ~1) | (CBE_INTEGRATOR_RADIATION_PARTICLETYPES) | (DM_SIDM))
#elif defined(CBE_INTEGRATOR_OWN_MESH)
#define ADAPTIVE_GRAVSOFT_FORALL (((CBE_INTEGRATOR_PARTICLETYPES) & ~1) | (CBE_INTEGRATOR_RADIATION_PARTICLETYPES))
#elif defined(DM_SIDM)
#define ADAPTIVE_GRAVSOFT_FORALL ((CBE_INTEGRATOR_RADIATION_PARTICLETYPES) | (DM_SIDM))
#else
#define ADAPTIVE_GRAVSOFT_FORALL (CBE_INTEGRATOR_RADIATION_PARTICLETYPES)
#endif
#elif defined(CBE_INTEGRATOR_OWN_MESH) && !defined(ADAPTIVE_GRAVSOFT_FORALL) && !defined(SELFGRAVITY_OFF)
#ifdef DM_SIDM
#define ADAPTIVE_GRAVSOFT_FORALL (((CBE_INTEGRATOR_PARTICLETYPES) & ~1) | (DM_SIDM))
#else
#define ADAPTIVE_GRAVSOFT_FORALL ((CBE_INTEGRATOR_PARTICLETYPES) & ~1)
#endif
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORALL) && defined(CBE_INTEGRATOR_RAD_OWN_MESH) && (((ADAPTIVE_GRAVSOFT_FORALL) & (CBE_INTEGRATOR_RADIATION_PARTICLETYPES)) != (CBE_INTEGRATOR_RADIATION_PARTICLETYPES))
#error "Explicit ADAPTIVE_GRAVSOFT_FORALL must include all bits of CBE_INTEGRATOR_RADIATION_PARTICLETYPES (required for own-mesh radiation packet transport)."
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORALL) && defined(CBE_INTEGRATOR_OWN_MESH) && (((ADAPTIVE_GRAVSOFT_FORALL) & ((CBE_INTEGRATOR_PARTICLETYPES) & ~1)) != ((CBE_INTEGRATOR_PARTICLETYPES) & ~1))
#error "Explicit ADAPTIVE_GRAVSOFT_FORALL must include all non-gas bits of CBE_INTEGRATOR_PARTICLETYPES (required for own-mesh CBE transport)."
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORALL) && defined(DM_SIDM) && (((ADAPTIVE_GRAVSOFT_FORALL) & (DM_SIDM)) != (DM_SIDM))
#error "Explicit ADAPTIVE_GRAVSOFT_FORALL must include all bits of DM_SIDM (including Type 3 = bit 8 from GRAIN_COLLISIONS)."
#endif
/* define the moment number. base is the 10-moment scheme [norm, D-mom, symm
 * D(D+1)/2 stress]; CBE_INTEGRATOR_HEATFLUX appends a D-component contracted
 * third-moment (heat-flux) vector -> 13-moment in 3D. */
/* heat flux is the third moment about the evolved second moment, and the
 * regularized 13-moment closure is built around a near-Maxwellian basis, so
 * HEATFLUX implies RP_GAUSSIAN (split-normal closure; SECONDMOMENT is already on by default). */
#if defined(CBE_INTEGRATOR_HEATFLUX) && !defined(CBE_INTEGRATOR_RP_GAUSSIAN)
#define CBE_INTEGRATOR_RP_GAUSSIAN
#endif
#ifdef CBE_INTEGRATOR_SECONDMOMENT
#if (BOX_SPATIAL_DIMENSION==1) || defined(ONEDIM)
#ifdef CBE_INTEGRATOR_HEATFLUX
#define CBE_INTEGRATOR_NMOMENTS 4  /* [norm, 1-mom, 1-second, 1-heatflux] */
#else
#define CBE_INTEGRATOR_NMOMENTS 3  /* [0-norm,1-mom,1-second] */
#endif
#elif (BOX_SPATIAL_DIMENSION==2) || defined(TWODIMS)
#ifdef CBE_INTEGRATOR_HEATFLUX
#define CBE_INTEGRATOR_NMOMENTS 8  /* [norm, 2-mom, 3-symm-tensor, 2-heatflux] */
#else
#define CBE_INTEGRATOR_NMOMENTS 6  /* [0-norm,2-mom,3-symm-tensor] */
#endif
#else
#ifdef CBE_INTEGRATOR_HEATFLUX
#define CBE_INTEGRATOR_NMOMENTS 13  /* [norm, 3-mom, 6-symm-tensor, 3-heatflux] */
#else
#define CBE_INTEGRATOR_NMOMENTS 10  /* 10 non-trivial moments [0th/norm, 3-mom, 6-symm-tensor] */
#endif
#endif
#else
#define CBE_INTEGRATOR_NMOMENTS (NUMDIMS + 1)
#endif
#define CBE_COST_TRACE_W2   1
#define CBE_ASSIGN_GREEDY   0
#ifndef CBE_PAIRING_COST
#define CBE_PAIRING_COST            CBE_COST_TRACE_W2 /* harness §4.4 production default (flipped) */
#endif
#ifndef CBE_PAIRING_USE_FREE_SLOT
#define CBE_PAIRING_USE_FREE_SLOT   1                 /* production default */
#endif
#ifndef CBE_PAIRING_ASSIGN
#define CBE_PAIRING_ASSIGN          CBE_ASSIGN_GREEDY /* harness §4.1 + Phil */
#endif
#endif

/* Own-mesh dust returns eroded mass and its momentum to the gas. */
#if defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_OWN_MESH) && defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & (8|16|32|64))
#define CBE_DUST_PHASE_TRANSFER
#if (GRAIN_EVOLUTION & (8|16)) && !defined(GRAIN_BACKREACTION)
#define GRAIN_BACKREACTION
#endif
#endif

#if defined(PIC_MHD)
#define PIC_MHD_NEW_RSOL_METHOD /* prefer new method for dealing with RSOL, should make simulations easier if done correctly */
#ifdef GRAIN_FLUID
#define GRAIN_FLUID_AND_PIC_BOTH_DEFINED /* keyword used later to know what we need to read in */
#else
#define GRAIN_FLUID
#endif
#ifndef GRAIN_LORENTZFORCE
#define GRAIN_LORENTZFORCE
#endif
#ifndef GRAIN_BACKREACTION
#define GRAIN_BACKREACTION
#endif
#endif

#if (defined(GALSF_RESOLVEDISM) || defined(GALSF_RESOLVEDISM_SAMPLE_IMF)) && !defined(SELFGRAVITY_OFF) && !defined(RT_SELFGRAVITY_OFF) && !defined(ADAPTIVE_GRAVSOFT_FORGAS) /* SAMPLE_IMF switches RESOLVEDISM on further down */
#define ADAPTIVE_GRAVSOFT_FORGAS            /* single stars: the gas they form from is softened on its own resolution scale; the stars keep their fixed softening */
#endif

#if defined(ADAPTIVE_GRAVSOFT_FORALL) || defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH) || defined(DM_FUZZY) || defined(AGS_FACE_CALCULATION_IS_ACTIVE) || defined(DM_SIDM)
#define AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
#endif

#if defined(ADAPTIVE_GRAVSOFT_FORALL)
#if !defined(ADAPTIVE_GRAVSOFT_FORGAS)
#define ADAPTIVE_GRAVSOFT_FORGAS            /*! default choice is adaptive force softening for gas, but not stars [since ambiguously defined] */
#endif
/* Where the non-gas adaptive-softening correction 'zeta' is summed (gas sums its own in the hydro gradients). With the
   forces of a pair inside the softening symmetrized by averaging, the sum needs only the element's own softening, so the
   softening (density) loop can take it; taking the larger softening needs both converged softenings, which the force
   loop that CBE / fuzzy DM / SIDM already run over these elements has. Without such a loop, averaging is used. */
#if defined(ADAPTIVE_GRAVSOFT_SYMMETRIZE_FORCE_BY_AVERAGING)
#define AGS_ZETA_IN_DENSITY
#elif defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH) || defined(DM_FUZZY) || defined(DM_SIDM)
#define AGS_ZETA_IN_FORCE
#else
#define AGS_ZETA_IN_DENSITY
#define ADAPTIVE_GRAVSOFT_SYMMETRIZE_FORCE_BY_AVERAGING /* symmetrize pairs inside the softening by averaging, instead of taking the larger softening */
#endif
#endif

#if defined(COOL_GRACKLE) && !defined(COOLING)
#define COOLING
#endif
/* a chemistry library that tracks species hands each cell's result to the shared cache (store_solved_chemistry in cell_data.h), which is
   where every other module reads it: the species fractions, and for molecular networks the H2 fraction. A new library defines these two */
#if defined(CHIMES) || (defined(COOL_GRACKLE) && (COOL_GRACKLE_CHEMISTRY >= 1))
#define EXTERNAL_CHEMISTRY_REPORTS_SPECIES
#endif
#if defined(CHIMES) || (defined(COOL_GRACKLE) && (COOL_GRACKLE_CHEMISTRY >= 2))
#define EXTERNAL_CHEMISTRY_REPORTS_H2
#endif
#if defined(COOL_GRACKLE) && (COOL_GRACKLE_CHEMISTRY >= 2)
#define EOS_CHEMISTRY_PROVIDES_GAMMA /* the chemistry library evolves the molecules and stores the adiabatic index of the state it solved, and the equation of state uses it */
#endif



/* set 'default' options for FIRE module packages as a whole */
#ifdef FIRE_PHYSICS_DEFAULTS

#define COOLING                             /*! top-level switch for cooling */
#define COOL_LOW_TEMPERATURES               /*! include low-temperature (<1e4 K) cooling */
#define COOL_METAL_LINES_BY_SPECIES         /*! include high-temperature metal-line cooling, species-by-species */
#define GALSF                               /*! top-level switch for star formation */
#define METALS                              /*! follow metals as passive scalars, use in cooling, etc */
#define TURB_DIFF_METALS                    /*! explicit sub-grid diffusivity for metals/passive scalars */
#define TURB_DIFF_METALS_LOWORDER           /*! memory-saving custom mod */
#define GALSF_FB_MECHANICAL                 /*! top-level switch for mechanical feedback modules */
#define GALSF_FB_FIRE_STELLAREVOLUTION (FIRE_PHYSICS_DEFAULTS) /*! turns on default FIRE processes+lookup tables including gas return, SNe, R-process, etc. this carries a number matching the defaults set you choose */
#if !(defined(RT_OTVET) || defined(RT_FLUXLIMITEDDIFFUSION) || defined(RT_M1) || defined(RT_LOCALRAYGRID) || defined(CBE_INTEGRATOR_RADIATION))
/* Sub-grid FIRE RT modules: only enabled when no explicit RT solver is active.
   When a real RT method (RT_M1, RT_OTVET, RT_FLUXLIMITEDDIFFUSION, or RT_LOCALRAYGRID)
   is on, photoionization / local radiation pressure / long-range starlight propagation
   are handled by the explicit solver — enabling both produces duplicate symbols and
   double-counted physics. */
#define GALSF_FB_FIRE_RT_HIIHEATING         /*! gas within HII regions around young stars is photo-heated to 10^4 K - local stromgren approximation */
#define GALSF_FB_FIRE_RT_LOCALRP            /*! turn on local radiation pressure coupling to gas - account for local multiple-scattering and isotropic local absorption */
#define GALSF_FB_FIRE_RT_LONGRANGE          /*! continuous acceleration from starlight (uses luminosity tree) to propagate FIRE RT */
#endif
#if !defined(GALSF_FB_FIRE_AGE_TRACERS)
#define GALSF_FB_FIRE_AGE_TRACERS 16        /*! enrichment-age-tracer model, tracks a set of passive scalars corresponding to stellar ages for modeling metal enrichment in postprocessing */
#endif

#if !defined(ADAPTIVE_GRAVSOFT_FORGAS)
#define ADAPTIVE_GRAVSOFT_FORGAS            /*! default choice is adaptive force softening for gas, but not stars [since ambiguously defined] */
#endif

#if (FIRE_PHYSICS_DEFAULTS <= 2)
#define GALSF_SFR_CRITERION (0+256) // 0=density threshold, 1=virial criterion (strict), 2=convergent flow, 4=local extremum, 8=no sink in kernel, 16=not falling into sink, 32=hill (tidal) criterion, 64=Jeans criterion, 128=converging flow along all principle axes, 256=self-shielding/molecular, 512=multi-free-fall (smooth dependence on virial), 1024='catch' for un-resolvable densities
#define GALSF_SFR_VIRIAL_SCALING (-1) // old threshold modification with exception when densities 100x above threshold density
#endif

#if (FIRE_PHYSICS_DEFAULTS == 3)
#if !defined(CHIMES) && !defined(COOL_GRACKLE) /* CHIMES and Grackle replace the default network this model belongs to: its molecules would not match the composition they cache */
#define COOL_MOLECFRAC_NONEQM
#endif
#define OUTPUT_MOLECULAR_FRACTION
#if !defined(CHIMES) /* the net cooling rate it writes is a query of the in-code network, which CHIMES replaces */
#define OUTPUT_COOLRATE
#endif
#if !(defined(RT_OTVET) || defined(RT_FLUXLIMITEDDIFFUSION) || defined(RT_M1) || defined(RT_LOCALRAYGRID) || defined(CBE_INTEGRATOR_RADIATION))
#define RT_USE_GRAVTREE_SAVE_RAD_FLUX  /* LEBRON-style gravtree flux save; mutex with explicit RT solvers (same reasoning as the GALSF_FB_FIRE_RT_* / SINK_*_HEATING blocks) */
#endif
#define OUTPUT_POTENTIAL
#define GALSF_SFR_CRITERION (0+1+2+64) // 0=density threshold, 1=virial criterion (strict), 2=convergent flow, 4=local extremum, 8=no sink in kernel, 16=not falling into sink, 32=hill (tidal) criterion, 64=Jeans criterion, 128=converging flow along all principle axes, 256=self-shielding/molecular, 512=multi-free-fall (smooth dependence on virial), 1024='catch' for un-resolvable densities
#define ADAPTIVE_GRAVSOFT_MAX_SOFT_HARD_LIMIT (0.1/UNIT_LENGTH_IN_KPC)
#define GALSF_SFR_IMF_SAMPLING /* use the IMF-sampling discrete number of O-star scheme, no penalty at low mass-res */
#define FIRE_SNE_ENERGY_METAL_DEPENDENCE_EXPERIMENT (1) /* ramp the SNe rate and massive stellar feedback fraction of total mass (essentially L/M) at low metallicities, leaves no dwarf stars below [Z/H]<-7 or so ramping down to -5 */
#if !defined(ADAPTIVE_TREEFORCE_UPDATE)
#define ADAPTIVE_TREEFORCE_UPDATE (0.0625) /* re-walk the tree for a particle's gravity only once per this fraction of its dynamical time, extrapolating with the jerk in between */
#endif
#endif // defaults = 3

#if defined(FIRE_MHD)
#define MAGNETIC            /* top-level flag */
#define MHD_B_SET_IN_PARAMS /* B-field must be set in ICs */
#define CONDUCTION          /* enable conduction */
#define CONDUCTION_SPITZER  /* compute proper coefficients and anisotropy for conduction */
#define VISCOSITY           /* enable viscosity */
#define VISCOSITY_BRAGINSKII /* compute proper coefficients and anisotropy for viscosity */
#endif // FIRE_MHD

#if defined(FIRE_CRS)
#if !defined(CRFLUID_SPEEDOFLIGHT_REDUCTION)
#define CRFLUID_SPEEDOFLIGHT_REDUCTION (1.0e8/C_LIGHT_CGS) /*! maximum CR transport speed: 1000 km/s safe for our default diffusivities in constant/variable-kappa model */
#endif
#if (FIRE_CRS == -2)
#define COSMIC_RAY_SUBGRID_LEBRON   /*! this simply uses the sub-grid model */
#else
#define COSMIC_RAY_FLUID            /*! use 'explicit' CR integration in one of the code formulations */
#endif // closes whether to do cr fluid or subgrid
#if !defined(CRFLUID_EVOLVE_SPECTRUM) /*! check to enable flags for which CR spectrum or single-bin to evolve */
#if (FIRE_CRS >= 0) && (FIRE_CRS <= 1)
#define CRFLUID_EVOLVE_SPECTRUM 1   /*! evolve proton + electron spectrum */
#endif
#if (FIRE_CRS >= 2)
#define CRFLUID_EVOLVE_SPECTRUM 2   /*! evolve full set of 10 different CR species */
#endif
#endif // closes which spectrum check
#if !defined(CRFLUID_DIFFUSION_MODEL) && !defined(COSMIC_RAY_SUBGRID_LEBRON)
#if (FIRE_CRS <= 0)
#define CRFLUID_DIFFUSION_MODEL 0   /*! constant diffusivity (set by params file) */
#else
#define CRFLUID_DIFFUSION_MODEL 8   /*! best-guess for an empirical model which varies as a function of CR gradient scale length from ISM-to-CGM, but not with real plasma properties. lots of options for that. */
//#define CRFLUID_DIFFUSION_MODEL 6   /*! best-guess for variable-kappa model, combining updated SC+ET */
//#define CRFLUID_SET_SC_MODEL (7)    /*! set mode for SC model using best-estimate of fQLT and fCAS, and best model for extrinsic driving of CRs */
//#define CRFLUID_SET_ET_MODEL (-1)   /*! set mode for ET model using best-estimate of fturb from Alfven-wave scattering */
#endif
#endif // closes which diffusion model[s] to enable (not meaningful when only the sub-grid LEBRON model is active)
#endif // FIRE_CRS

#if defined(FIRE_BHS)
#define SINK_PARTICLES                 /* top-level flag */
#define SINK_SEED_FROM_LOCALGAS       /* seed BHs locally in SF-ing gas */
#define SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA /* use the total surface-density criterion, not just gas */
#define SINK_CALC_DISTANCES           /* use this for various checks, particularly in seeding */
#if (defined(GALSF_SFR_IMF_SAMPLING) || (FIRE_PHYSICS_DEFAULTS > 2)) && !defined(SINK_REPOSITION_ON_POTMIN) && !defined(SINK_DYNFRICTION_FROMTREE)
#define SINK_DYNFRICTION_FROMTREE /* use the dynamical friction model instead of pinning/forcing BHs to potential minimum */
#endif
#if !defined(SINK_REPOSITION_ON_POTMIN) && !defined(SINK_DYNFRICTION_FROMTREE)
#define SINK_REPOSITION_ON_POTMIN   /* anchor BHs to centers smoothly */
#endif
#if (FIRE_PHYSICS_DEFAULTS > 2)
#define SINK_SCALE_SPAWNINGMASS_WITH_INITIALMASS /* purely a convention-choice when doing spawning, to use fraction of original BH mass -- this one more useful if using multi-resolution (hyper-refinement) techniques */
#endif
#define SINK_SWALLOWGAS               /* allow BHs to accrete in principle */
#if !defined(SINK_GRAVACCRETION)
#define SINK_GRAVACCRETION 1          /* accrete following our standard gravitational torques model */
#define SINK_GRAVACCRETION_STELLARFBCORR          /* account for additional acceleration-dependent retention from stellar FB in Mdot */
#endif
#if !defined(SINK_ALPHADISK_ACCRETION)
#define SINK_ALPHADISK_ACCRETION (1.e10) /* smooth out accretion + allow super-eddington capture with alpha-disk model */
#endif
#if !(defined(RT_OTVET) || defined(RT_FLUXLIMITEDDIFFUSION) || defined(RT_M1) || defined(RT_LOCALRAYGRID) || defined(CBE_INTEGRATOR_RADIATION))
/* AGN-source counterparts of the FIRE sub-grid stellar RT modules. They share
   the LEBRON/gravity-tree numerical infrastructure (RT_USE_GRAVTREE,
   valid_gas_particle_for_rt accumulators, etc.) and are therefore mutually
   exclusive with explicit RT solvers (RT_M1, RT_OTVET, RT_FLUXLIMITEDDIFFUSION,
   RT_LOCALRAYGRID), exactly as their stellar GALSF_FB_FIRE_RT_* counterparts. */
#define SINK_PHOTONMOMENTUM           /* allow AGN radiation pressure */
#define SINK_COMPTON_HEATING          /* allow Compton heating from AGN spectrum */
#define SINK_HII_HEATING              /* allow photo-ionization heating from AGN spectrum */
#endif
#define SINK_FB_COLLIMATED            /* BHFB directed along collimated axis following BH ang. mom */
#define SINK_WIND_SPAWN (2)           /* spawn module: N=min num spawned/step */
#define MAINTAIN_TREE_IN_REARRANGE    /* avoid constant domain decompositions in bottom timebin each time a spawn occurs */
#if defined(COSMIC_RAY_FLUID) || defined(COSMIC_RAY_SUBGRID_LEBRON)
#define SINK_COSMIC_RAYS              /* allow CR injection from AGN */
#endif
#endif // FIRE_BHS

#if defined(PMGRID)
#if !defined(PM_PLACEHIGHRESREGION)
#if (FIRE_PHYSICS_DEFAULTS == 3)
#define PM_PLACEHIGHRESREGION 2 /* 2 -- if we want to have potentially resolved hyper-velocity stars/bhs/cells, need to avoid them restructuring the PMGRID completely */
#else
#if defined(SINK_PARTICLES)
#define PM_PLACEHIGHRESREGION 51 /* 1+2+16+32 */
#else
#define PM_PLACEHIGHRESREGION 19 /* 1+2+16 */
#endif
#endif
#endif
#endif // PMGRID check

#endif // FIRE_PHYSICS_DEFAULTS clauses

/* Lightweight domain repartition rebalances the particle load while reusing the
   existing top-level tree, and is used whenever a full decomposition was not
   actually requested.  It is the default for every configuration: a full
   decomposition rewrites the particle arrays wholesale, which is far more
   expensive than the rebalance it performs, and on an accelerator it also
   discards the residency of everything that reads those arrays afterwards.
   Full decomposition still runs whenever one is required.  Set
   DOMAIN_NO_LIGHTWEIGHT_REPARTITION to force a full decomposition every time. */
#if !defined(DOMAIN_LIGHTWEIGHT_REPARTITION) && !defined(DOMAIN_NO_LIGHTWEIGHT_REPARTITION)
#define DOMAIN_LIGHTWEIGHT_REPARTITION
#endif

/* SINK_COMPTON_HEATING shares the per-sink angle-weighted luminosity tree
 * infrastructure (mass_sinklumwt_forradfb, NODE::sink_lum / sink_lum_grad,
 * pseudo-node aggregation) with SINK_PHOTONMOMENTUM — the Compton incident
 * flux IS the same angle-weighted luminosity the rad-pressure module reads.
 * Legacy code carried this implication; it was incorrectly dropped during
 * refactor. The rad-pressure momentum-kick term itself remains independently
 * disable-able at runtime via the All.PhotonMomentum_Coupled_Fraction
 * parameter, so a Compton-only physics setup is still expressible. Placed
 * OUTSIDE the FIRE_PHYSICS_DEFAULTS clauses block so it fires for any Config
 * that explicitly enables SINK_COMPTON_HEATING. */
#if defined(SINK_COMPTON_HEATING) && !defined(SINK_PHOTONMOMENTUM)
#define SINK_PHOTONMOMENTUM
#endif


#ifdef GALSF_SFR_CRITERION // flag for pure cross-compatibility [identical functionality, just ease-of-use for galaxy simulators here]
#define SINGLE_STAR_SINK_FORMATION GALSF_SFR_CRITERION
#endif
#ifdef GALSF_RESOLVEDISM_SF_CRITERION /* the single-star star-formation criterion (galaxy_sf/sfr_eff.cc): its own switch, so no sink-formation macro is defined in a single-star build */
#ifndef GALSF_RESOLVEDISM_SAMPLE_IMF
#error "GALSF_RESOLVEDISM_SF_CRITERION requires the gas collection (GALSF_RESOLVEDISM_SAMPLE_IMF)"
#endif
#if defined(GALSF_SFR_CRITERION) || defined(SINGLE_STAR_SINK_FORMATION)
#error "GALSF_RESOLVEDISM_SF_CRITERION is the single-star criterion: do not also set GALSF_SFR_CRITERION (the galaxy/sink criteria)"
#endif
#if defined(GALSF_SFR_VIRIAL_SCALING) || defined(GALSF_SFR_VIRIAL_CRITERION_TIMEAVERAGED) || defined(GALSF_SFR_TIDAL_HILL_CRITERION)
#error "GALSF_RESOLVEDISM_SF_CRITERION replaces the rate of the galaxy models: not with GALSF_SFR_VIRIAL_SCALING, GALSF_SFR_VIRIAL_CRITERION_TIMEAVERAGED or GALSF_SFR_TIDAL_HILL_CRITERION"
#endif
#endif
#if defined(GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF) && !defined(GALSF_RESOLVEDISM_SF_CRITERION)
#error "GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF requires the single-star criterion (GALSF_RESOLVEDISM_SF_CRITERION)"
#endif
#if defined(GALSF_RESOLVEDISM_SF_CONVERGING_FLOW_ONLY) && !defined(GALSF_RESOLVEDISM_SF_CRITERION)
#error "GALSF_RESOLVEDISM_SF_CONVERGING_FLOW_ONLY requires the single-star criterion (GALSF_RESOLVEDISM_SF_CRITERION)"
#endif


/* set default modules for different cosmic ray transport settings/packages */
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && !defined(COSMIC_RAY_FLUID)
#error "CRFLUID_INJECTION_AT_SHOCKS requires COSMIC_RAY_FLUID."
#endif
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && ((CRFLUID_INJECTION_AT_SHOCKS) != 1) && ((CRFLUID_INJECTION_AT_SHOCKS) != 2)
#error "CRFLUID_INJECTION_AT_SHOCKS is a model selector: use 1 for the legacy pairwise model or 2 for the Böss et al. (arXiv:2610.38700) reconstructed-surface model."
#endif
#ifdef COSMIC_RAY_FLUID
#if !defined(CRFLUID_SPEEDOFLIGHT_REDUCTION)
#define CRFLUID_SPEEDOFLIGHT_REDUCTION (1.0)
#endif
#if !defined(CRFLUID_EVOLVE_SPECTRUM)
#define GAMMA_COSMICRAY(k) (4.0/3.0)
#endif
#ifndef CRFLUID_DIFFUSION_MODEL
#define CRFLUID_DIFFUSION_MODEL 0
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
#define GAMMA_COSMICRAY(k) (gamma_eos_of_crs_in_bin(k)) /*! adiabatic index of the CRs in bin k: 4/3 relativistic to 5/3 non-relativistic */
#if (CRFLUID_EVOLVE_SPECTRUM == 2)
#define N_CR_PARTICLE_BINS 70       /*<! set default bin number here -- needs to match hard-coded list in function 'CR_spectrum_define_bins', for now> */
#define N_CR_PARTICLE_SPECIES 8     /*<! total number of CR species to be evolved. must be set here because of references below*/
#else
#define N_CR_PARTICLE_BINS 19       /*<! set default bin number here -- needs to match hard-coded list in function 'CR_spectrum_define_bins', for now> */
#define N_CR_PARTICLE_SPECIES 2     /*<! total number of CR species to be evolved. must be set here because of references below*/
#endif
#endif
#ifndef N_CR_PARTICLE_BINS
#define N_CR_PARTICLE_BINS 1
#endif
#if (N_CR_PARTICLE_BINS > 2) && !defined(CRFLUID_EVOLVE_SPECTRUM)
#define CRFLUID_EVOLVE_SPECTRUM
#endif
#endif


#ifdef COSMIC_RAY_SUBGRID_LEBRON
#define N_CR_PARTICLE_BINS 1
#endif





/* set default options for hybrid single star and ssp model packages */
#if defined(SINGLE_STAR_AND_SSP_HYBRID_MODEL_DEFAULTS) /* options for hybrid/combined FIRE+STARFORGE simulations */
#define SINGLE_STAR_STARFORGE_DEFAULTS   /* parent flag enabling the STARFORGE modules, which themselves enable the FIRE modules */
#define SINGLE_STAR_AND_SSP_HYBRID_MODEL (SINGLE_STAR_AND_SSP_HYBRID_MODEL_DEFAULTS) /* do single-star routines below this mass resolution in solar, FIRE-like above */
#define GALSF_SFR_IMF_SAMPLING           /* use discrete sampling of 'number of O-stars' so we can handle the intermediate-mass regime in at least a simple approximate manner */
#define COOLING              /* only physical if include cooling for both sides, using same cooling functions */
#define MAGNETIC             /* enable MHD, important for systems here */
#define CONDUCTION           /* enable conduction */
#define CONDUCTION_SPITZER   /* compute proper coefficients and anisotropy for conduction */
#define VISCOSITY            /* enable viscosity */
#define VISCOSITY_BRAGINSKII /* compute proper coefficients and anisotropy for viscosity */
#define SINGLE_STAR_FB_JETS  /* enable jets from protostars */
#define SINGLE_STAR_FB_WINDS 0 /* enable continuous mass-loss feedback - will also enable ssp mass-loss */
#define SINGLE_STAR_FB_SNE   /* enable SNe feedback - will also enable ssp mechanical feedback */
#define SINGLE_STAR_FB_RAD   /* enable RHD feedback */
#define RT_COMOVING          /* significantly more stable and accurate formulation given the structure of the problem and method we use */
#define RT_SOURCES (16+32)   /* need to allow -both- ssp-particles and single-star particles to emit */
#if !defined(RT_SPEEDOFLIGHT_REDUCTION)
#define RT_SPEEDOFLIGHT_REDUCTION (0.1)   /* for many problems on these scales, need much larger RSOL than default starforge values (dynamical velocities are big, without this they will severely lag behind) */
#endif
#define ADAPTIVE_TREEFORCE_UPDATE (0.0625) /* rough typical value we use for ensuring stability */
#if defined(FIRE_SUPERLAGRANGIAN_JEANS_REFINEMENT) || defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
#define OUTPUT_ACCELERATION
#define OUTPUT_HYDROACCELERATION
#define OUTPUT_MOLECULAR_FRACTION
#define OUTPUT_TEMPERATURE
#define OUTPUT_ADDITIONAL_RUNINFO
#endif
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
#define PARTICLE_EXCISION
#define OUTPUT_GRADIENT_RHO
#define OUTPUT_GRADIENT_VEL
#define OUTPUT_RT_RAD_FLUX
#define OUTPUT_RT_RAD_OPACITY
#define RT_RAD_PRESSURE_OUTPUT
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES
#define GRAVITY_ANALYTIC
#endif
#endif
#endif // closes hybrid FIRE+STARFORGE model settings




/* set default options for STARFORGE module packages */
#ifdef SINGLE_STAR_STARFORGE_DEFAULTS /* bunch of options -NOT- strictly required here, but this is a temporary convenience block */
#define INPUT_POSITIONS_IN_DOUBLE
#define OUTPUT_POTENTIAL
#if !defined(SINGLE_STAR_AND_SSP_HYBRID_MODEL) && !defined(DISABLE_GRADUAL_SNAPSHOT_RESTART)
#define IO_GRADUAL_SNAPSHOT_RESTART
#endif
#ifndef IO_SINKS_ONLY_SNAPSHOT_FREQUENCY
#define IO_SINKS_ONLY_SNAPSHOT_FREQUENCY 0 /* Determines the number of snapshots with reduced data (stars only) per full snapshots (gas+stars), e.g., setting it to 2 means 2/3 of the snapshots will be reduced, 1/3 will have full data. Setting it to 0 disables it.  */
#endif
#define SINGLE_STAR_SINK_DYNAMICS
#if !defined(PMGRID) && !defined(FIRE_SUPERLAGRANGIAN_JEANS_REFINEMENT) && !defined(USE_TIMESTEP_DILATION_FOR_ZOOMS) && !defined(DISABLE_HERMITE_INTEGRATION)
#define HERMITE_INTEGRATION 32 // bitflag for which particles to do 4th-order Hermite integration
#endif
#define ADAPTIVE_GRAVSOFT_FORGAS
#define GRAVITY_ACCURATE_FEWBODY_INTEGRATION
#ifndef SINGLE_STAR_TIMESTEPPING
#define SINGLE_STAR_TIMESTEPPING 0 /* a run may set 1 or 2 in Config.sh to super-timestep hard binaries */
#endif
#define SINGLE_STAR_ACCRETION 12
#define SINGLE_STAR_SINK_FORMATION (0+1+2+4+8+16+32+64+2048) // 0=density threshold, 1=virial criterion, 2=convergent flow, 4=local extremum, 8=no sink in kernel, 16=not falling into sink, 32=hill (tidal) criterion, 64=Jeans criterion, 128=converging flow along all principle axes, 256=self-shielding/molecular, 512=multi-free-fall (smooth dependence on virial), 1024=numerical escape if too dense, 2048=virial is time-averaged
#ifndef SINGLE_STAR_DIRECT_GRAVITY_RADIUS
#define SINGLE_STAR_DIRECT_GRAVITY_RADIUS (1000.) // distance inside of which star-star gravitational interactions are calculated exactly, in AU
#endif
#ifndef ADAPTIVE_TREEFORCE_UPDATE
#define ADAPTIVE_TREEFORCE_UPDATE (0.0625) // optimization
#endif
#if !defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM) && !defined(FIRE_SUPERLAGRANGIAN_JEANS_REFINEMENT) && !defined(OUTPUT_ADDITIONAL_RUNINFO) && !defined(IO_SUPPRESS_TIMEBIN_STDOUT)
#define IO_SUPPRESS_TIMEBIN_STDOUT 16 // only prints outputs to log file if the highest active timebin index is within n of the highest timebin (dt_bin=2^(-N)*dt_bin,max)
#endif
#define OUTPUT_SINK_ACCRETION_HIST // save accretion histories
#define OUTPUT_SINK_FORMATION_PROPS // save at-formation properties of sink particles
#define INPUT_READ_SINKPROPS // read sink properties (ProtoStellarStage, ZAMS_Mass, ...) back from the IC or snapshot. Without this a star written as main-sequence comes back as a protostar and has to re-evolve, so everything gated on the main-sequence stage -- winds, and the channel the spawning uses -- is silently dead for the first part of the run
#if ( defined(STARFORGE_GMC_TURBINIT) || defined(STARFORGE_FILAMENT_TURBINIT) ) // these flags should be given numerical values equal to the desired virial parameter
#define TURB_DRIVING
#define GRAVITY_ANALYTIC
#define SELFGRAVITY_OFF
#endif
#define SINK_ALPHADISK_ACCRETION (1.0e6)
#ifdef GRAIN_FLUID
#define SINK_GRAVCAPTURE_NONGAS
#endif
#ifdef MAGNETIC
#define MHD_CONSTRAINED_GRADIENT 1
#endif
#if ( defined(SINGLE_STAR_FB_JETS) || defined(SINGLE_STAR_FB_WINDS) || defined(SINGLE_STAR_FB_RT_HEATING) || defined(SINGLE_STAR_FB_SNE) || defined(SINGLE_STAR_FB_RAD) || defined(SINGLE_STAR_FB_LOCAL_RP))
#define SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION 2 //we are using the protostellar evolution model from ORION
#endif
#if ( defined(SINGLE_STAR_FB_JETS) || defined(SINGLE_STAR_FB_WINDS) || defined(SINGLE_STAR_FB_SNE) ) //enable diffusion for metals and enable tracers for different feedback channels
#define STARFORGE_FEEDBACK_TRACERS 3 // 0 for jets, 1 for winds, 2 for SNe
#define TURB_DIFF_METALS
#define TURB_DIFF_METALS_LOWORDER
#endif
#ifdef SINGLE_STAR_FB_RAD
#define SINGLE_STAR_RT_DEFAULTS
#define RT_OPTICAL_NIR
#define RT_NUV
#define RT_PHOTOELECTRIC
#ifndef RT_CHEM_PHOTOION
#define RT_CHEM_PHOTOION 1
#endif
#define RT_INFRARED
#if !defined(RT_ISRF_BACKGROUND) && !defined(SINGLE_STAR_AND_SSP_HYBRID_MODEL)
#define RT_ISRF_BACKGROUND
#endif
#if defined(RT_INFRARED)
#define RT_REINJECT_ACCRETED_PHOTONS // need to reinject any photons that are removed from the simulation by the accretion algorithm; particularly important at small RSOL and high optical depths
#endif
#endif

/* The RT transport settings shared by the STARFORGE radiative modules, named so a problem can
   ask for the solver defaults without also pulling in the full radiative-feedback band set --
   the HII_region tests do exactly that. SINGLE_STAR_FB_RAD defines it above, so what that flag
   produces is unchanged. */
#ifdef SINGLE_STAR_RT_DEFAULTS
#ifndef CBE_INTEGRATOR_RADIATION
#define RT_M1
#define RT_COMOVING
#endif
#ifndef OUTPUT_RT_RAD_FLUX
#define OUTPUT_RT_RAD_FLUX
#if !defined(SINGLE_STAR_AND_SSP_HYBRID_MODEL)
#define IO_SUPPRESS_OUTPUT_EDDINGTON_TENSOR
#endif
#endif
#ifndef RT_SOURCES
#define RT_SOURCES 32
#endif
#ifndef RT_SPEEDOFLIGHT_REDUCTION
#define RT_SPEEDOFLIGHT_REDUCTION (3.0e-4)
#endif
#define RT_REPROCESS_INJECTED_PHOTONS
#define RT_SINK_ANGLEWEIGHT_PHOTON_INJECTION
#endif // closes SINGLE_STAR_RT_DEFAULTS

#if defined(CBE_INTEGRATOR_RADIATION) && (defined(RT_M1) || defined(RT_FLUXLIMITEDDIFFUSION) || defined(RT_OTVET) || defined(RT_LOCALRAYGRID) || defined(RT_EVOLVE_INTENSITIES) || defined(RT_COMOVING))
#error "CBE_INTEGRATOR_RADIATION is incompatible with every other radiation transport solver."
#endif

#if (defined(COOLING) && !defined(COOL_LOWTEMP_THIN_ONLY) && !defined(RT_INFRARED) && !defined(SELFGRAVITY_OFF)) /* the column densities come from the gravity tree walk */
#define RT_USE_TREECOL_FOR_NH 6 /* This gives a better approximation for column density than the usual scale-length estimator, but is overkill for typical 1e-3msun-resolving simulations that only marginally resolve the opacity limit. Enable for high (<1e-5msun) resolution sims */
#endif
#ifdef COOLING
#define SIMPLE_STEADYSTATE_CHEMISTRY
#if !defined(CHIMES) && !defined(COOL_GRACKLE) /* not compatible with CHIMES or Grackle, which replace the default network this model belongs to */
#define COOL_MOLECFRAC_NONEQM
#endif
#define EOS_SUBSTELLAR_ISM
#define OUTPUT_MOLECULAR_FRACTION
#if defined(MAGNETIC) && !defined(CONDUCTION) && !defined(VISCOSITY) // if we have cooling and magnetic fields, enable conduction + viscosity
#define CONDUCTION           /* enable conduction */
#define CONDUCTION_SPITZER   /* compute proper coefficients and anisotropy for conduction */
#define VISCOSITY            /* enable viscosity */
#define VISCOSITY_BRAGINSKII /* compute proper coefficients and anisotropy for viscosity */
#define DIFFUSION_OPTIMIZERS
#endif // MAGNETIC
#if !defined(RT_ISRF_BACKGROUND) && !defined(SINGLE_STAR_AND_SSP_HYBRID_MODEL)
#define RT_ISRF_BACKGROUND  // Draine 1978 ISRF for photoelectric heating (appropriate for solar circle, must be re-scaled for different environments)
#endif
#endif // COOLING
#if defined(SINGLE_STAR_FB_WINDS) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION) || defined(COOLING)
#define GALSF_FB_FIRE_STELLAREVOLUTION 3 // enable multi-loop feedback from such sources [this is specific to the DG-MG implementations here, not for public use right now!]. for now set to =2, which should force the code version to match previous iterations, as compared to the newer implementations.
#endif
#if defined(RT_ISRF_BACKGROUND)
#if CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(RT_ISRF_BACKGROUND)
#if (RT_ISRF_BACKGROUND <= 0)
#undef RT_ISRF_BACKGROUND /* use the negative or zero value above as a key to specifically -undefine- this variable, otherwise it will cause problems below by calling 0 to reset quantities it should not */
#endif
#endif
#endif
#endif // closes SINGLE_STAR_STARFORGE_DEFAULTS settings

/* starforge names this INPUT_READ_TEMPERATURE; we already had the same capability as
   INPUT_READ_EOSTEMP. Alias them rather than renaming either, so a Config.sh written against
   either name works and no existing use changes. */
#if defined(INPUT_READ_TEMPERATURE) && !defined(INPUT_READ_EOSTEMP)
#define INPUT_READ_EOSTEMP
#endif
#if defined(INPUT_READ_EOSTEMP) && !defined(INPUT_READ_TEMPERATURE)
#define INPUT_READ_TEMPERATURE
#endif


#ifdef SINGLE_STAR_SINK_DYNAMICS
#define GALSF // top-level switch needed to enable various frameworks
#define METALS  // metals should be active for stellar return
#define SINK_PARTICLES // need to have sink particles active since these are our sink particles
#define SINK_INTERACT_ON_GAS_TIMESTEP // BH-gas interactions (feedback and accretion) occur with frequency set by the gas timestep
#define SINK_CALC_DISTANCES // calculate distance to nearest sink in gravity tree

#ifdef SINGLE_STAR_ACCRETION // figure out flags needed for the chosen sink accretion model
#define SINK_SWALLOWGAS // need to swallow gas [part of sink model]
#ifndef SINK_ALPHADISK_ACCRETION
#define SINK_ALPHADISK_ACCRETION (2.) // all models will use a 'reservoir' of some kind to smooth out accretion rates (and represent unresolved disk)
#endif
#if (SINGLE_STAR_ACCRETION <= 10)
#define SINK_GRAVACCRETION (SINGLE_STAR_ACCRETION) // use one of these pre-built accretion models
#endif
#if (SINGLE_STAR_ACCRETION == 11)
#define SINK_GRAVCAPTURE_GAS // use gravitational capture swallow criterion for resolved gravitational capture
#endif
#if (SINGLE_STAR_ACCRETION == 12)
#define SINK_GRAVCAPTURE_GAS
#define SINK_GRAVCAPTURE_FIXEDSINKRADIUS // modify grav capture to Bate-style, fixed (in time) sink radius based on SF neighbor distance, plus angular momentum criterion
#endif
#endif

#if (defined(SINGLE_STAR_FB_JETS) || defined(SINGLE_STAR_FB_WINDS) || defined(SINGLE_STAR_FB_RT_HEATING) || defined(SINGLE_STAR_FB_SNE) || defined(RT_OTVET) || defined(RT_FLUXLIMITEDDIFFUSION) || defined(RT_M1) || defined(RT_LOCALRAYGRID) || defined(CBE_INTEGRATOR_RADIATION) || defined(SINGLE_STAR_FB_LOCAL_RP)) && defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_SINK_DYNAMICS)
#define SINGLE_STAR_FB_TIMESTEPLIMIT // general flag indicating feedback is on
#endif

#if defined(SINGLE_STAR_FB_RT_HEATING) && !(defined(RT_OTVET) || defined(RT_FLUXLIMITEDDIFFUSION) || defined(RT_M1) || defined(RT_LOCALRAYGRID) || defined(CBE_INTEGRATOR_RADIATION))
#define GALSF_FB_FIRE_RT_LONGRANGE  // turn on FIRE RT approximation: no Type-4 particles so don't worry about its approximations
#define SINK_PHOTONMOMENTUM // enable BHs within the FIRE-RT framework.
#define RT_DISABLE_RAD_PRESSURE
#endif

#if (defined(SINGLE_STAR_FB_WINDS) || defined(SINGLE_STAR_FB_SNE)) && !defined(GALSF_FB_MECHANICAL)
#define GALSF_FB_MECHANICAL // we will use the mechanical wind module for low mass loss rate stars (spawning leads to issues). enable regardless if either the winds or sne module is active
#endif

#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION) && !defined(GALSF_FB_FIRE_STELLAREVOLUTION)
#define GALSF_FB_FIRE_STELLAREVOLUTION 3 /* this particular set of modules depends on the fire modules explicitly now, using them for yields and other infrastructure */
#endif

#if defined(SINGLE_STAR_FB_JETS) || ((defined(SINGLE_STAR_FB_WINDS) || defined(SINGLE_STAR_FB_SNE)) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION))
#define SINK_WIND_SPAWN (2) // leverage the BHFB model already developed within the FIRE-BHs framework. gives accurate launching of arbitrarily-structured jets.
/* Retirement criteria for spawned outflow cells, default-on for the STARFORGE protostellar spawning
   model they were built and tested against. Both act ONLY on a spawned cell, never on ordinary
   de-refinement. Keyed on the protostellar model rather than on the feature macros alone, so
   black-hole and alpha-disk spawning, which share this machinery but have not been priced against
   these criteria, keep the previous behaviour unless asked for explicitly. */
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
#if !defined(SINK_SPAWN_MERGE_ANY_NEIGHBOR) && !defined(SINK_SPAWN_NO_MERGE) && !defined(SINK_SPAWN_MERGE_WHEN_AMBIENT)
#define SINK_SPAWN_MERGE_WHEN_AMBIENT
#endif
#if !defined(MERGE_SPLIT_ALLOW_KINETIC_DISSIPATION) && !defined(MERGE_SPLIT_LIMIT_KINETIC_DISSIPATION)
#define MERGE_SPLIT_LIMIT_KINETIC_DISSIPATION
#endif
#endif
#if !defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
#define MAINTAIN_TREE_IN_REARRANGE // don't rebuild the domains/tree every time a particle is spawned - salvage the existing one by redirecting pointers as needed
#endif
#endif

#if defined(SINGLE_STAR_FB_LOCAL_RP) // use standard angle-weighted local coupling to impart photon momentum from stars
#if !defined(SINK_PHOTONMOMENTUM)
#define SINK_PHOTONMOMENTUM
#endif
#if !defined(RT_DISABLE_RAD_PRESSURE)
#define RT_DISABLE_RAD_PRESSURE // we only want the local short-ranged photon momentum, since SF sims can easily get into the badly non-photon-conserving limit where LEBRON fluxes are less accurate
#endif
#endif

#if defined(COOLING) && !defined(COOL_GRACKLE) // if not using grackle modules, need to make sure appropriate cooling is enabled
#ifndef COOL_LOW_TEMPERATURES
#define COOL_LOW_TEMPERATURES // make sure low-temperature cooling is enabled!
#endif
#ifndef COOL_METAL_LINES_BY_SPECIES
#define COOL_METAL_LINES_BY_SPECIES // metal-based cooling enabled
#endif
#define OUTPUT_TEMPERATURE
#endif

#endif // SINGLE_STAR_SINK_DYNAMICS


#if (SINGLE_STAR_SINK_FORMATION & 16)
#ifndef SINGLE_STAR_TIMESTEPPING
#define SINGLE_STAR_TIMESTEPPING 0
#endif
#endif
#if (SINGLE_STAR_SINK_FORMATION & 32)
#define GALSF_SFR_TIDAL_HILL_CRITERION
#endif
#if (SINGLE_STAR_SINK_FORMATION & 512)
#define GALSF_SFR_VIRIAL_SCALING 2
#endif
#if (SINGLE_STAR_SINK_FORMATION & 1)
#ifndef GALSF_SFR_VIRIAL_SCALING
#define GALSF_SFR_VIRIAL_SCALING 0
#endif
#endif
#if (SINGLE_STAR_SINK_FORMATION & 2048)
#define GALSF_SFR_VIRIAL_CRITERION_TIMEAVERAGED
#endif

#ifdef GRAVITY_ACCURATE_FEWBODY_INTEGRATION /* utility flag to enable a few different extra-conservative time-integration flags for gravity */
#if !defined(GRAVITY_HYBRID_OPENING_CRIT)
#define GRAVITY_HYBRID_OPENING_CRIT // use both Barnes-Hut + relative tree opening criterion
#endif
#define TIDAL_TIMESTEP_CRITERION // use tidal tensor timestep criterion
#endif
#ifdef HERMITE_INTEGRATION
#define COMPUTE_JERK_IN_GRAVTREE /* needs to be computed in order to do the Hermite integration */
#if !(defined(SINGLE_STAR_DIRECT_GRAVITY) && ((HERMITE_INTEGRATION) == 32))
#define HERMITE_FOREIGN_SOURCE_TABLE /* Hermite passes take a foreign Hermite-type leaf at its owner's predicted state (gravtree.cc). Not needed when Hermite covers only sinks and their mutual gravity is the direct sum, which the tree never evaluates */
#endif
#if defined(SINK_WIND_SPAWN) && !defined(MAINTAIN_TREE_IN_REARRANGE)
#define MAINTAIN_TREE_IN_REARRANGE /* spawning winds is the one thing that re-sequences the particles while the tree is still standing, and the Hermite pass walks that tree after the source terms have run, deliberately skipping the rebuild they asked for.  Together they need a tree whose links are repaired as particles move rather than one waiting to be rebuilt.  Every other caller re-sequences either inside a decomposition or immediately before a build, so this asks nothing of a run that does not spawn. */
#endif
#ifndef TIDAL_TIMESTEP_CRITERION
#define TIDAL_TIMESTEP_CRITERION // use tidal tensor timestep criterion -- otherwise won't effectively leverage the Hermite integrator timesteps
#endif
#endif



#ifdef RT_USE_TREECOL_FOR_NH
#if !defined(GRAVTREE_CALCULATE_GAS_MASS_IN_NODE)
#define GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
#endif
#endif


#if (defined(SINGLE_STAR_FB_SNE) || defined(SINGLE_STAR_FB_WINDS)) && !defined(SINGLE_STAR_FB_SNE_N_EJECTA_QUADRANT)
#define SINGLE_STAR_FB_SNE_N_EJECTA_QUADRANT 2 // determines the maximum number of ejecta particles spawned per timestep, see below
#endif
#if defined(SINGLE_STAR_FB_SNE_N_EJECTA_QUADRANT)
#define SINGLE_STAR_FB_SNE_N_EJECTA (4*(SINGLE_STAR_FB_SNE_N_EJECTA_QUADRANT)*((SINGLE_STAR_FB_SNE_N_EJECTA_QUADRANT)+1)) // maximum number of ejecta cells spawned per timestep - follows from tiling rules for rays from RHD-direct-ray method
#endif


#ifdef ADAPTIVE_TREEFORCE_UPDATE // instead of going into the tree every timestep, only update gravity with a frequency set by this fraction of dynamical timescale (every type; single-star sinks always update)
#ifndef TIDAL_TIMESTEP_CRITERION
#define TIDAL_TIMESTEP_CRITERION // need this to estimate the dynamical time
#endif
#ifndef COMPUTE_JERK_IN_GRAVTREE
#define COMPUTE_JERK_IN_GRAVTREE // the steps between tree forces extrapolate the acceleration with the jerk
#endif
#endif


#if (SINGLE_STAR_TIMESTEPPING > 0) /* if single-star timestepping is on, need to make sure the binary-identification flag is active */
#ifndef SINGLE_STAR_FIND_BINARIES
#define SINGLE_STAR_FIND_BINARIES
#endif
#endif


/* MHD_BATTERY_MECHANISMS: in-situ EMF generation. Bitfield, see Template_Config.sh.
   bit 0 (=1) Biermann, bit 1 (=2) radiative-ionization, bit 2 (=4) dust TVA, bit 3 (=8) dust-explicit. */
#ifdef MHD_BATTERY_MECHANISMS
#ifndef MAGNETIC
#error "MHD_BATTERY_MECHANISMS requires MAGNETIC"
#endif
#if (MHD_BATTERY_MECHANISMS & 4) && !defined(GRAIN_FLUID)
#error "MHD_BATTERY_MECHANISMS bit 2 (=4, dust-TVA battery) requires GRAIN_FLUID for grain properties (charge, size, stopping time). The TVA approximation does NOT require explicit J_d evolution but still uses grain state from GRAIN_FLUID."
#endif
#if (MHD_BATTERY_MECHANISMS & 8) && !defined(GRAIN_FLUID)
#error "MHD_BATTERY_MECHANISMS bit 3 (=8, explicit-dust battery) requires GRAIN_FLUID"
#endif
#if (MHD_BATTERY_MECHANISMS & 8) && !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
#error "MHD_BATTERY_MECHANISMS bit 3 (=8, explicit-dust battery) requires RT_OPACITY_FROM_EXPLICIT_GRAINS — the J_dust accumulation piggybacks on the existing grain->gas pass to avoid duplicating the neighbor walk."
#endif
#if (MHD_BATTERY_MECHANISMS & 2) && !defined(RT_EVOLVE_FLUX)
#error "MHD_BATTERY_MECHANISMS bit 1 (=2, radiative-ionization battery) requires an RT solver that evolves the radiation flux vector (RT_EVOLVE_FLUX)"
#endif
#if (MHD_BATTERY_MECHANISMS & 2) && !defined(RT_CHEM_PHOTOION)
#error "MHD_BATTERY_MECHANISMS bit 1 (=2, radiative-ionization battery) requires RT_CHEM_PHOTOION (provides cell.HI and per-band photoionization cross-sections All.rt_ion_sigma_*)"
#endif
#if (MHD_BATTERY_MECHANISMS & ~15)
#error "MHD_BATTERY_MECHANISMS may only set bits 0-3 (values 1,2,4,8); higher bits are reserved"
#endif
/* Bit 3 implies bit 2 should NOT also be active (would double-count) — bit 3 wins. */
#if (MHD_BATTERY_MECHANISMS & 8) && (MHD_BATTERY_MECHANISMS & 4)
#error "MHD_BATTERY_MECHANISMS bits 2 (dust-TVA) and 3 (dust-explicit) are mutually exclusive; pick one"
#endif
#endif /* MHD_BATTERY_MECHANISMS */

/* TWO_TEMPERATURE_PLASMA: independently evolved electron temperature T_e.
   Bitfield, see Template_Config.sh. bit 0 (=1) Spitzer e-i + radiative routing,
   bit 1 (=2) e-neutral [reserved], bit 2 (=4) conduction-to-electrons. */
#ifdef TWO_TEMPERATURE_PLASMA
#ifndef COOLING
#error "TWO_TEMPERATURE_PLASMA requires COOLING"
#endif
#ifdef CHIMES
#error "TWO_TEMPERATURE_PLASMA conflicts with CHIMES (CHIMES already evolves T_e internally)"
#endif
#ifdef EOS_HELMHOLTZ
#error "TWO_TEMPERATURE_PLASMA conflicts with EOS_HELMHOLTZ in v1 (Helmholtz EOS owns T directly)"
#endif
#ifdef COOLING_OPERATOR_SPLIT
#error "TWO_TEMPERATURE_PLASMA does not support COOLING_OPERATOR_SPLIT in v1; use the unsplit cooling path"
#endif
#if (TWO_TEMPERATURE_PLASMA & ~7)
#error "TWO_TEMPERATURE_PLASMA may only set bits 0-2 (values 1,2,4); higher bits are reserved"
#endif
#if (TWO_TEMPERATURE_PLASMA & 2)
#error "TWO_TEMPERATURE_PLASMA bit 1 (e-neutral coupling) is reserved and not yet implemented"
#endif
#if (TWO_TEMPERATURE_PLASMA & 4) && !defined(CONDUCTION)
#error "TWO_TEMPERATURE_PLASMA bit 2 (conduction-to-electrons) requires CONDUCTION"
#endif
#endif /* TWO_TEMPERATURE_PLASMA */

/* Unified guard for the per-cell electron-state cache (T_e_cell, n_e_cell).
   Active under either the Biermann battery (bit 0 of MHD_BATTERY_MECHANISMS) or
   under TWO_TEMPERATURE_PLASMA. Both modules consume T_e()/n_e() via the same
   accessors; battery treats T_e_cell as a per-step cache (== T_gas), 2-T treats
   it as the derived view of u_e_cell. */
#if (defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & 1)) || defined(TWO_TEMPERATURE_PLASMA)
#define GIZMO_TRACK_ELECTRON_STATE
#endif


#if defined(MHD_MODIFIED_GRADIENT_RELATIVE_FIELD_WEIGHT) && !defined(MHD_MODIFIED_GRADIENT)
#error "MHD_MODIFIED_GRADIENT_RELATIVE_FIELD_WEIGHT selects the face weighting of the MHD_MODIFIED_GRADIENT solve: enable MHD_MODIFIED_GRADIENT as well"
#endif
#ifdef MHD_MODIFIED_GRADIENT
#ifndef MAGNETIC
#define MAGNETIC
#endif
/* MG builds on top of the CG infrastructure (FaceCrossX, FaceDotB, Face_Area),
   but replaces the iterative correction with a global sparse-matrix solve.
   If user set CG explicitly alongside MG, warn them. Otherwise, auto-enable CG=1. */
#ifdef MHD_CONSTRAINED_GRADIENT
#undef MHD_CONSTRAINED_GRADIENT
#endif
#define MHD_CONSTRAINED_GRADIENT 1
#endif


#if defined(SPECIAL_POINT_MOTION)
#if !defined(SINK_CALC_DISTANCES)
#define SINK_CALC_DISTANCES /* make sure the distance tracking is actually enabled */
#endif
#if CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(SPECIAL_POINT_MOTION)
#define SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES (SPECIAL_POINT_MOTION) /* set the special particle type to be used for tracking */
#endif
#endif
#if defined(SINK_CALC_DISTANCES) && !defined(SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES)
#define SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES (5) /* default to type = 5 for this module */
#endif


#if defined(GRAVITY_ANALYTIC)
#if CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(GRAVITY_ANALYTIC)
#if (GRAVITY_ANALYTIC > 0)
#define GRAVITY_ANALYTIC_ANCHOR_TO_PARTICLE /* ok, analytic gravity is defined with a numerical value > 0, indicating we should use this flag */
#ifndef SINK_CALC_DISTANCES
#define SINK_CALC_DISTANCES
#endif
#endif
#endif
#endif

/* One name for "the tree carries sink velocity as well as sink position". Every site below is
   already inside #ifdef SINK_CALC_DISTANCES, so that conjunct is what the name adds rather than
   a narrowing. Tested here because this is past the last place SINK_CALC_DISTANCES can be set
   (the GRAVITY_ANALYTIC block just above). */
#if defined(SINK_CALC_DISTANCES) && (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES) || defined(SPECIAL_POINT_MOTION))
#define SINK_NODE_MOTION_TRACKED
#endif


#ifdef SINGLE_STAR_DIRECT_GRAVITY /* exact O(N_star^2) star-star gravity, replacing the tree for those pairs */
#if !defined(SINK_CALC_DISTANCES)
#define SINK_CALC_DISTANCES /* the tree's node-level sink_mass is what tells the walk which nodes to drop for star targets */
#endif
#if defined(SINGLE_STAR_FIND_BINARIES)
/* SINGLE_STAR_FIND_BINARIES identifies a binary companion during the tree walk, from the very
   star-star node interactions this flag removes, and the direct sum does not reconstruct it.
   Silently losing binary detection would change the integration, so refuse the combination. */
#error "SINGLE_STAR_DIRECT_GRAVITY is incompatible with SINGLE_STAR_FIND_BINARIES (and hence with SINGLE_STAR_TIMESTEPPING > 0): the binary search reads the star-star tree interactions that direct summation removes. Use one or the other."
#endif
#endif


/* Drift and kick the sink node moments between rebuilds, as the main moments already are. Requires
   sink_vel to exist to drift with, hence the condition below -- which must be tested here, after every
   site that can turn SINK_CALC_DISTANCES on (the last is the GRAVITY_ANALYTIC block just above).
   SINGLE_STAR_DIRECT_GRAVITY is in the list because it subtracts the sink monopole from mixed nodes and
   so needs sink_pos on the same clock as u.d.s; it can be set without SINGLE_STAR_TIMESTEPPING, and
   where it is, the sink_vel declaration and the moment sums that fill it widen to match this macro. */
#if defined(SINK_CALC_DISTANCES) && (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES) || defined(SPECIAL_POINT_MOTION) || defined(SINGLE_STAR_DIRECT_GRAVITY))
#define SINK_NODE_MOTION_TRACKED
#endif



#if defined(GRAIN_FLUID) || defined(HYDRO_MULTIFLUID_DUST_DRAG) || defined(HYDRO_MULTIFLUID_IONNEUTRAL)
  #define DO_FLUID_ALTSPECIES_DRAG_CALCULATION
  #if defined(GRAIN_FLUID)
   #define IS_PARTICLE_DRAGVALID(Type, FluidType) ((1 << (Type)) & (GRAIN_PTYPES))
   #define IS_DUST_GRAIN(Type) (((1 << (Type)) & (GRAIN_PTYPES)) != 0)
  #endif
  #if defined(HYDRO_MULTIFLUID_DUST_DRAG)
   #define IS_PARTICLE_DRAGVALID(Type, FluidType) ((Type==0) && (FluidType == FLUID_DUST_GRAIN))
  #endif
  #if defined(HYDRO_MULTIFLUID_IONNEUTRAL)
   #define IS_PARTICLE_DRAGVALID(Type, FluidType) ((Type==0) && (FluidType == FLUID_ION))
  #endif

  #if (defined(GRAIN_LORENTZFORCE) || defined(HYDRO_MULTIFLUID_DUST_DRAG)) && defined(MAGNETIC)
   #define DO_FLUID_DRAG_CALCULATION_WITHBFIELDS
  #endif
  #if defined(HYDRO_MULTIFLUID) && !defined(GRAIN_BACKREACTION)
   #define GRAIN_BACKREACTION /* no 'passive' option for the multifluid case */
  #endif
#endif



#if defined(COOL_MOLECFRAC)
#if (COOL_MOLECFRAC == 6) && !defined(COOL_MOLECFRAC_NONEQM) && !defined(CHIMES) && !defined(COOL_GRACKLE)
#define COOL_MOLECFRAC_NONEQM // estimate molecular fractions for thermochemistry+cooling with explicitly-evolved non-equilibirum H2 formation+destruction with clumping and self-shielding (Hopkins et al arXiv:2203.00040)
#endif
#endif


#if defined(EOS_SUBSTELLAR_ISM) || defined(COOL_MOLECFRAC_NONEQM) || defined(EOS_CHEMISTRY_PROVIDES_GAMMA)
#define EOS_GAMMA_VARIABLE
#endif


#if defined(EOS_GAMMA_VARIABLE)
#ifndef EOS_GENERAL
#define EOS_GENERAL /*! needs to be on for this to work */
#endif
#endif
/* GR assumes an ideal gas with the constant adiabatic index GAMMA_DEFAULT (EOS_GAMMA) everywhere: inversion (h = 1 + Gamma u), pressure,
   sound speed, Riemann solvers and the drift re-inversion */
#if defined(GENERAL_RELATIVITY) && defined(EOS_GENERAL)
#error "GENERAL_RELATIVITY assumes an ideal gas with a constant adiabatic index (EOS_GAMMA): it does not work with the general equations of state (EOS_GENERAL)"
#endif
#define GAMMA_DEFAULT (EOS_GAMMA)


#if defined(CONDUCTION) || defined(EOS_GENERAL) || defined(TURB_DIFF_ENERGY)
#define DOGRAD_INTERNAL_ENERGY 1
#endif


#if defined(EOS_GENERAL)
#define DOGRAD_SOUNDSPEED 1
#endif


#if defined(GALSF) && !defined(GALSF_GENERATIONS)
#define  GALSF_GENERATIONS     1    /*!< Number of star particles that may be created per gas particle */
#endif


#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
#define OUTPUT_SOFTENING  /*! output softening to snapshots */
#endif


#ifdef GALSF_SFR_IMF_VARIATION
#define N_IMF_FORMPROPS  13  /*!< formation properties of star particles to record for output */
#endif


#define CRFLUID_REDUCED_C_CODE(k) (return_CRbin_M1speed(k)) // allow for bin-to-bin variations in RSOL


#if defined(FOF) || defined(SUBFIND) /* the group finders are the only users of the link types */
#ifndef FOF_PRIMARY_LINK_TYPES
#define FOF_PRIMARY_LINK_TYPES 2
#endif
#ifndef FOF_SECONDARY_LINK_TYPES
#define FOF_SECONDARY_LINK_TYPES 0
#endif
#endif


#if defined(ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION)
#define OUTPUT_TIDAL_TENSOR
#define OUTPUT_SOFTENING
#endif


#ifdef RT_INFRARED
#define COOL_LOWTEMP_THIN_ONLY // don't want to double-count trapping of radiation if we're doing it self-consistently
#endif

/* the thermodynamics follows gas into the optically thick regime (cooling not restricted to optically thin gas, the infrared
   radiation that traps it, or a barotropic equation of state), so a collapsing core stalls at the opacity limit: sink formation
   and sink capture both ask this one question (after every block above that can switch on one of its inputs) */
#if (defined(COOLING) && !defined(COOL_LOWTEMP_THIN_ONLY)) || defined(RT_INFRARED) || defined(EOS_GMC_BAROTROPIC)
#define SINK_OPACITY_LIMIT_THERMODYNAMICS
#endif



#if defined(CHIMES_HII_REGIONS) && !defined(GALSF_FB_FIRE_RT_HIIHEATING)
#define GALSF_FB_FIRE_RT_HIIHEATING // must be on, this module uses the same code
#endif
#if defined(CHIMES) && defined(GALSF_FB_FIRE_RT_HIIHEATING) && !defined(CHIMES_HII_REGIONS)
#define CHIMES_HII_REGIONS // with CHIMES, the HII-region heating acts through CHIMES (the default model assumes the in-code network's composition)
#endif
#if defined(CHIMES_HII_REGIONS) && !defined(CHIMES_STELLAR_FLUXES)
#define CHIMES_STELLAR_FLUXES // the HII regions pass CHIMES the stellar fluxes in its age bins
#endif
#if defined(CHIMES_STELLAR_FLUXES) && !defined(GALSF_FB_FIRE_RT_LONGRANGE)
#define GALSF_FB_FIRE_RT_LONGRANGE // the stellar fluxes CHIMES reads come from FIRE's long-range radiation (its luminosity tree and bands)
#endif

/* ----- giant block of options for RHD modules ------ */

/* options for FIRE RT method */
#if defined(GALSF_FB_FIRE_RT_LONGRANGE)
#define RT_LEBRON // this flag requires lebron for rhd
#endif
#if defined(RT_LEBRON)
#define RT_USE_GRAVTREE // use gravity tree for flux propagation
#define RT_USE_GRAVTREE_SAVE_RAD_ENERGY
#if !defined(GALSF_FB_FIRE_RT_LONGRANGE)
#define RADTRANSFER // for cross-compatibility reasons, if the FIRE version is not on, need RADTRANSFER flag also enabled
#define RT_USE_GRAVTREE_SAVE_RAD_FLUX
#endif
#endif

/* RT_DIFFUSION_IMPLICIT / RT_DIFFUSION_CG retired 2026-04: the Petkova+Springel CG-FLD solver
   was not used by any group for >10 years and is a poor match for GIZMO's adaptive-timestep,
   high-dynamic-range regime (globally-synchronous CG, diagonal-only preconditioner, OTVET
   closure pathologies). Use M1+subcycling (RT_M1) instead. If stiff implicit diffusion is
   ever needed, the MG-CG infrastructure in gravity/mg_gradient_correction.cc +
   mesh/compute_finitevol_faces.cc can be retargeted; for neutrinos use multigroup-M1. */
#ifdef RT_DIFFUSION_IMPLICIT
#error "RT_DIFFUSION_IMPLICIT has been retired. Use RT_M1 with subcycling (TRANSPORT_SUBCYCLE) instead."
#endif

/* The counts from which work moves to the device are parameterfile parameters now; a Config.sh line that still sets one
   of the old compile-time values would be ignored without this. */
#ifdef GPU_MIN_PARTICLES_FOR_OFFLOAD
#error "GPU_MIN_PARTICLES_FOR_OFFLOAD has been replaced by the parameterfile parameter GPUParticleLoopOffloadMinCount (or GPUElementOffloadMinCount for all per-particle loops and the drift). Remove it from Config.sh."
#endif
#ifdef GPU_MIN_PARTICLES_FOR_DRIFT_OFFLOAD
#error "GPU_MIN_PARTICLES_FOR_DRIFT_OFFLOAD has been replaced by the parameterfile parameter GPUDriftOffloadMinCount. Remove it from Config.sh."
#endif
#ifdef GPU_MIN_SOURCES_FOR_WALK_OFFLOAD
#error "GPU_MIN_SOURCES_FOR_WALK_OFFLOAD has been replaced by the parameterfile parameter GPUTreeWalkOffloadMinCount (or GPUTreeOffloadMinCount for the walk, the gravity walk and the spatial-index builds together). Remove it from Config.sh."
#endif

/* options for FLD or OTVET or M1 or Ray/Rad_Intensity modules */
#if defined(RT_OTVET) || defined(RT_FLUXLIMITEDDIFFUSION) || defined(RT_M1) || defined(RT_LOCALRAYGRID) || defined(CBE_INTEGRATOR_RADIATION)
#ifndef RADTRANSFER
#define RADTRANSFER // RADTRANSFER is ON, obviously
#endif
#define RT_SOURCE_INJECTION // need source injection enabled to define emissivity
#define RT_SOLVER_EXPLICIT // explicit solutions (much more accurate/flexible)
#endif /* end of options for our general RHD methods */

#ifdef CBE_INTEGRATOR_RADIATION
#ifdef RT_INFRARED
#define CBE_INTEGRATOR_RADIATION_IO_VALUES (N_RT_FREQ_BINS*CBE_INTEGRATOR_NBASIS*9+CBE_INTEGRATOR_NBASIS)
#else
#define CBE_INTEGRATOR_RADIATION_IO_VALUES (N_RT_FREQ_BINS*CBE_INTEGRATOR_NBASIS*9)
#endif
#endif

/* OTVET-specific options [uses the gravity tree to calculate the Eddington tensor] */
#if defined(RT_OTVET)
#define RT_USE_GRAVTREE // use gravity tree for Eddington tensor
#ifndef RT_SEPARATELY_TRACK_LUMPOS
#define RT_SEPARATELY_TRACK_LUMPOS // and be sure to track luminosity locations
#endif
#endif /* end of otvet-specific options */

/* M1-specific options [make sure to add the flux moment */
#if defined(RT_M1)
#define RT_EVOLVE_FLUX // evolve flux moment [not just energy moment assumed by FLD/OTVET]
#endif

/* options for direct/exact Jiang et al. method for direct evolution on an intensity grid */
#if defined(RT_LOCALRAYGRID)
#define RT_EVOLVE_INTENSITIES // evolve the intensities explicitly
#define N_RT_INTENSITY_BINS (4*(RT_LOCALRAYGRID)*((RT_LOCALRAYGRID)+1)) // define number of directional bins, used throughout
#define RT_INTENSITY_BINS_DOMEGA (4.*M_PI/((double)N_RT_INTENSITY_BINS)) // normalization coefficient (for convenience defined here)
#endif

/* check if we are -explicitly- evolving the radiation energy density [0th moment], in which case we need to carry time-derivatives of the field */
#if defined(RT_SOLVER_EXPLICIT) && !defined(RT_EVOLVE_INTENSITIES) // only needed if we are -not- evolving intensities and -are- solving explicitly
#define RT_EVOLVE_ENERGY
#if !defined(RT_EVOLVE_FLUX) && !defined(CBE_INTEGRATOR_RADIATION) // evolving energy explicitly but not flux, flux-limiting is not disabled
#define RT_FLUXLIMITER // default to include flux-limiter under these conditions
#endif
#endif

/* enable radiation pressure forces unless they have been explicitly disabled */
#if defined(RADTRANSFER) && !defined(RT_DISABLE_RAD_PRESSURE) && !defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
#define RT_RAD_PRESSURE_FORCES
#endif

#ifdef RT_SOURCE_INJECTION
/* The packet-only Iliev test 1 uses the full-step continuous source update. */
#if (defined(GALSF) || (defined(CBE_INTEGRATOR_RAD_OWN_MESH) && (!defined(RT_ILIEV_TEST1) || defined(CBE_INTEGRATOR_ON_GAS_MESH)))) && !defined(RT_INJECT_PHOTONS_DISCRETELY)
#define RT_INJECT_PHOTONS_DISCRETELY // modules will not work correctly with differential timestepping with point sources without discrete injection
#endif
#if defined(RT_INJECT_PHOTONS_DISCRETELY) && defined(RT_RAD_PRESSURE_FORCES) && (defined(RT_ENABLE_R15_GRADIENTFIX) || defined(GALSF)) && !defined(CBE_INTEGRATOR_RADIATION)
#define RT_INJECT_PHOTONS_DISCRETELY_ADD_MOMENTUM_FOR_LOCAL_EXTINCTION // adds correction for un-resolved extinction which cannot generate photon momentum with M1, FLD, OTVET, etc.
#endif
#endif

/* check if we need to explicitly calculate gradients of the radiation pressure tensor for the diffusive step */
#if (defined(RT_FLUXLIMITER) || defined(RT_RAD_PRESSURE_FORCES) || defined(RT_SOLVER_EXPLICIT)) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR) //&& !defined(RT_EVOLVE_FLUX) && !defined(RT_EVOLVE_INTENSITIES))
#define RT_COMPGRAD_EDDINGTON_TENSOR
#endif
/* the neighbour-loop gradient of the Eddington-tensor-weighted radiation energy is read only by the flux limiter and by OTVET; otherwise (M1, or
   any method without a flux limiter) the gradient finalization replaces it with ET.grad(E) before anything reads it, so it is neither computed nor carried */
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (defined(RT_FLUXLIMITER) || defined(RT_OTVET))
#define RT_COMPGRAD_ET_IN_NGB_LOOP
#endif
/* the transport sub-steps recompute the cosmic-ray and radiation gradients before each sub-step only if there are any */
#if defined(TRANSPORT_SUBCYCLE) && defined(TRANSPORT_SUBCYCLE_REFRESH_GRADIENTS) && (defined(COSMIC_RAY_FLUID) || defined(RT_COMPGRAD_EDDINGTON_TENSOR))
#define TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
#endif
/* each cell takes only the transport sub-steps it needs; with cooling inside the sub-steps every active cell takes all of them */
#if defined(TRANSPORT_SUBCYCLE) && defined(TRANSPORT_SUBCYCLE_PER_CELL_LEVELS) && !(defined(TRANSPORT_SUBCYCLE_COOLING) && defined(COOLING))
#define TRANSPORT_SUBCYCLE_CELL_LEVELS
#endif

/* enable appropriate chemistry flags if we are using the photoionization modules */
#if defined(RT_CHEM_PHOTOION)
#if (RT_CHEM_PHOTOION > 1)
/* enables multi-frequency radiation transport for ionizing photons. Integration variable is the ionising intensity J_nu */
#define RT_CHEM_PHOTOION_HE
#define RT_PHOTOION_MULTIFREQUENCY // if using He-ionization, default to multi-frequency RT [otherwise doesn't make sense] //
#endif
#endif

/* enable appropriate flags for X-ray sub-modules */
#if defined(RT_XRAY)
#if (RT_XRAY == 1)
#define RT_SOFT_XRAY
#endif
#if (RT_XRAY == 2)
#define RT_HARD_XRAY
#endif
#if (RT_XRAY == 3)
#define RT_SOFT_XRAY
#define RT_HARD_XRAY
#endif
#endif

/* default to speed-of-light equal to actual speed-of-light, and stars as photo-ionizing sources */
#ifndef RT_SPEEDOFLIGHT_REDUCTION
#define RT_SPEEDOFLIGHT_REDUCTION (1.0)
#endif

/* non-ideal MHD: MHD_NON_IDEAL (bare or =1) solves the non-ideal terms as diffusive fluxes; MHD_NON_IDEAL=2 instead evolves the
   non-ideal electric field explicitly with a reduced speed of light. The reduced speed defaults to the one already used by an
   explicit radiation solver, else by cosmic rays, else the true speed of light. */
#ifdef MHD_NON_IDEAL
#if !((MHD_NON_IDEAL+0 == 0) || (MHD_NON_IDEAL+0 == 1) || (MHD_NON_IDEAL+0 == 2))
#error "MHD_NON_IDEAL must be set bare, =1 (diffusive non-ideal fluxes) or =2 (evolved non-ideal electric field)"
#endif
#if (MHD_NON_IDEAL+0 == 2)
#define MHD_NON_IDEAL_EVOLVED_FLUX
#if !defined(MHD_NON_IDEAL_SPEEDOFLIGHT_REDUCTION)
#if defined(RT_SOLVER_EXPLICIT)
#define MHD_NON_IDEAL_SPEEDOFLIGHT_REDUCTION (RT_SPEEDOFLIGHT_REDUCTION)
#elif defined(COSMIC_RAY_FLUID)
#define MHD_NON_IDEAL_SPEEDOFLIGHT_REDUCTION (CRFLUID_SPEEDOFLIGHT_REDUCTION)
#else
#define MHD_NON_IDEAL_SPEEDOFLIGHT_REDUCTION (1.0)
#endif
#endif
#endif
#endif
#if (defined(RADTRANSFER) || defined(RT_USE_GRAVTREE) || defined(RT_SOURCE_INJECTION)) && !defined(RT_SOURCES) /* only radiation code reads the source types */
#define RT_SOURCES 1+2+4+8+16+32 // default to allowing all types to act as sources //
#endif

#if !defined(RT_USE_GRAVTREE) && defined(RT_SELFGRAVITY_OFF) && !defined(SELFGRAVITY_OFF)
#define SELFGRAVITY_OFF // safely define SELFGRAVITY_OFF in this case, otherwise we act like there is gravity except in the final setting of accelerations
#endif

/* after every definition of SELFGRAVITY_OFF (also the one RT_SELFGRAVITY_OFF implies above) */
#ifdef SUBFIND_HBT /* history-based subhalo finder (structure/hbt/), an alternative to SUBFIND */
#if !defined(FOF)
#error "SUBFIND_HBT finds the subhaloes of the FOF groups: switch on FOF"
#endif
#if defined(SUBFIND)
#error "SUBFIND_HBT and SUBFIND are alternative subhalo finders and read the parameter DesLinkNgb with different meanings (SUBFIND: neighbour number of its density estimate; SUBFIND_HBT: smallest subhalo): set only one of them"
#endif
#if (defined(BOX_SPATIAL_DIMENSION) && (BOX_SPATIAL_DIMENSION < 3)) || defined(ONEDIM) || defined(TWODIMS)
#error "SUBFIND_HBT works in three dimensions: its unbinding potential and spherical-overdensity masses are three-dimensional"
#endif
#if defined(SELFGRAVITY_OFF)
#error "SUBFIND_HBT unbinds subhaloes with their own gravitational potential: it needs self-gravity"
#endif
#if defined(BOX_LONG_X) || defined(BOX_LONG_Y) || defined(BOX_LONG_Z) || defined(BOX_SHEARING) || defined(BOX_REFLECT_X) || defined(BOX_REFLECT_Y) || defined(BOX_REFLECT_Z) || defined(BOX_OUTFLOW_X) || defined(BOX_OUTFLOW_Y) || defined(BOX_OUTFLOW_Z)
#error "SUBFIND_HBT wraps separations in a cubic periodic box or not at all: it does not handle long, shearing, reflecting or outflow boxes"
#endif
#endif

/* a particle whose tree walk is skipped advances the tree and direct-sum part of its gravity with the jerk. Forces added to GravAccel after the gravity call (drag and
   grain radiation under the drag flag, quantum pressure, the shearing-box Coriolis force) must then not ride along on that value, so in these builds that
   part is kept apart in GravAccel_Retained and the analytic terms are added afresh every step. Without this list a skipped walk keeps the
   acceleration its last walk finalized, analytic terms included. Any new force added to GravAccel after gravity must join this list. */
#if defined(ADAPTIVE_TREEFORCE_UPDATE) && !defined(SELFGRAVITY_OFF) && !defined(RT_SELFGRAVITY_OFF) && (defined(DO_FLUID_ALTSPECIES_DRAG_CALCULATION) || defined(DM_FUZZY) || defined(BOX_SHEARING))
#define GRAVACCEL_RETAINED_ON_SKIPPED_WALK
#endif

/* turn on outputs appropriately */
#ifdef RADTRANSFER
#if !defined(OUTPUT_EDDINGTON_TENSOR) && !defined(IO_SUPPRESS_OUTPUT_EDDINGTON_TENSOR)
#define OUTPUT_EDDINGTON_TENSOR
#endif
#endif


/* set up the 'bins' for different frequencies for the RHD -- there's probably a more elegant way to do this with inline functions
    instead of precompiler logic, but for now this is the solution */
#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)
#define RT_BIN0 (-1)

#ifndef RT_CHEM_PHOTOION
#define RT_FREQ_BIN_H0 (RT_BIN0+0)
#else
#define RT_FREQ_BIN_H0 (RT_BIN0+1)
#endif

#ifndef RT_PHOTOION_MULTIFREQUENCY
#define RT_FREQ_BIN_He0 (RT_FREQ_BIN_H0+0)
#define RT_FREQ_BIN_He1 (RT_FREQ_BIN_He0+0)
#define RT_FREQ_BIN_He2 (RT_FREQ_BIN_He1+0)
#else
#define RT_FREQ_BIN_He0 (RT_FREQ_BIN_H0+1)
#define RT_FREQ_BIN_He1 (RT_FREQ_BIN_He0+1)
#define RT_FREQ_BIN_He2 (RT_FREQ_BIN_He1+1)
#endif

#ifdef RT_CHEM_PHOTOION
#define RT_BAND_IS_IONIZING(k) ((k==RT_FREQ_BIN_H0) || (k==RT_FREQ_BIN_He0) || (k==RT_FREQ_BIN_He1) || (k==RT_FREQ_BIN_He2))
#else
#define RT_BAND_IS_IONIZING(k) (0) /* no ionizing bands without photo-ionization chemistry */
#endif

#ifndef GALSF_FB_FIRE_RT_LONGRANGE
#define RT_FREQ_BIN_FIRE_UV (RT_FREQ_BIN_He2+0)
#define RT_FREQ_BIN_FIRE_OPT (RT_FREQ_BIN_FIRE_UV+0)
#define RT_FREQ_BIN_FIRE_IR (RT_FREQ_BIN_FIRE_OPT+0)
#else
#define RT_FREQ_BIN_FIRE_UV (RT_FREQ_BIN_He2+1)
#define RT_FREQ_BIN_FIRE_OPT (RT_FREQ_BIN_FIRE_UV+1)
#define RT_FREQ_BIN_FIRE_IR (RT_FREQ_BIN_FIRE_OPT+1)
#endif

#ifndef RT_SOFT_XRAY
#define RT_FREQ_BIN_SOFT_XRAY (RT_FREQ_BIN_FIRE_IR+0)
#else
#define RT_FREQ_BIN_SOFT_XRAY (RT_FREQ_BIN_FIRE_IR+1)
#endif

#ifndef RT_HARD_XRAY
#define RT_FREQ_BIN_HARD_XRAY (RT_FREQ_BIN_SOFT_XRAY+0)
#else
#define RT_FREQ_BIN_HARD_XRAY (RT_FREQ_BIN_SOFT_XRAY+1)
#endif

#ifndef RT_PHOTOELECTRIC
#define RT_FREQ_BIN_PHOTOELECTRIC (RT_FREQ_BIN_HARD_XRAY+0)
#else
#define RT_FREQ_BIN_PHOTOELECTRIC (RT_FREQ_BIN_HARD_XRAY+1)
#endif

#ifndef RT_LYMAN_WERNER
#define RT_FREQ_BIN_LYMAN_WERNER (RT_FREQ_BIN_PHOTOELECTRIC+0)
#else
#define RT_FREQ_BIN_LYMAN_WERNER (RT_FREQ_BIN_PHOTOELECTRIC+1)
#endif

#ifndef RT_NUV
#define RT_FREQ_BIN_NUV (RT_FREQ_BIN_LYMAN_WERNER+0)
#else
#define RT_FREQ_BIN_NUV (RT_FREQ_BIN_LYMAN_WERNER+1)
#endif

#ifndef RT_OPTICAL_NIR
#define RT_FREQ_BIN_OPTICAL_NIR (RT_FREQ_BIN_NUV+0)
#else
#define RT_FREQ_BIN_OPTICAL_NIR (RT_FREQ_BIN_NUV+1)
#endif

#ifndef RT_FREEFREE
#define RT_FREQ_BIN_FREEFREE (RT_FREQ_BIN_OPTICAL_NIR+0)
#else
#define RT_FREQ_BIN_FREEFREE (RT_FREQ_BIN_OPTICAL_NIR+1)
#endif


#ifndef RT_GENERIC_USER_FREQ
#define RT_FREQ_BIN_GENERIC_USER_FREQ (RT_FREQ_BIN_FREEFREE+0)
#else
#define RT_FREQ_BIN_GENERIC_USER_FREQ (RT_FREQ_BIN_FREEFREE+1)
#endif


/* neutrino transport bands (3 flavors: electron, anti-electron, heavy) */
#ifndef RT_NEUTRINO_ELECTRON
#define RT_FREQ_BIN_NU_E (RT_FREQ_BIN_GENERIC_USER_FREQ+0)
#else
#define RT_FREQ_BIN_NU_E (RT_FREQ_BIN_GENERIC_USER_FREQ+1)
#endif

#ifndef RT_NEUTRINO_ANTIELECTRON
#define RT_FREQ_BIN_NU_EBAR (RT_FREQ_BIN_NU_E+0)
#else
#define RT_FREQ_BIN_NU_EBAR (RT_FREQ_BIN_NU_E+1)
#endif

#ifndef RT_NEUTRINO_HEAVY
#define RT_FREQ_BIN_NU_X (RT_FREQ_BIN_NU_EBAR+0)
#else
#define RT_FREQ_BIN_NU_X (RT_FREQ_BIN_NU_EBAR+1)
#endif

/* be sure to add all new wavebands to these lists, or else we will run into problems */
/* ALSO, the IR bin here should be the last bin: add additional bins ABOVE this line */
#ifndef RT_INFRARED
#define RT_FREQ_BIN_INFRARED (RT_FREQ_BIN_NU_X+0)
#else
#define RT_FREQ_BIN_INFRARED (RT_FREQ_BIN_NU_X+1)
#endif

#define N_RT_FREQ_BINS (RT_FREQ_BIN_INFRARED+1)

#endif // #if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)


/* ----- end block of options for RHD modules ------ */



#if defined(GALSF) || defined(SINK_PARTICLES) || defined(RADTRANSFER) || defined(OUTPUT_DENS_AROUND_NONGAS) || defined(CHIMES) || defined(RT_REPROCESS_INJECTED_PHOTONS)
#define DO_DENSITY_AROUND_NONGAS_PARTICLES
#endif

/* ALLOW_IMBALANCED_GASPARTICLELOAD is retired: the gas-cell capacity now always follows the
   particle capacity (see gizmo_set_gas_capacity_from_maxpart), so what the flag used to request
   is unconditional. Imported ghosts share the particle index space and a gas ghost can land at
   any index in that range, so a smaller CellP[] cannot be made safe. A run with no gas anywhere
   still allocates no CellP[]. A config that still sets the flag builds and runs unchanged: it asks
   for the behaviour that is now unconditional. */

#if defined(SINK_SWALLOWGAS)
#define SINK_FOLLOW_ACCRETED_COM
#define SINK_FOLLOW_ACCRETED_MOMENTUM
#if defined(SINGLE_STAR_SINK_DYNAMICS) || defined(SINK_GRAVCAPTURE_GAS)
#define SINK_FOLLOW_ACCRETED_ANGMOM 0 // follow accreted AM just from explicit 'swallow' operations
#else
#define SINK_FOLLOW_ACCRETED_ANGMOM 1 // follow accreted AM from 'swallowed' BH particles, and from continuous/smooth properties [mdot] of kernel gas near BH
#endif
#endif

#if defined(GENERAL_RELATIVITY) && !defined(GR_DRIFT_LEGACY) && !defined(GR_DRIFT_HOLD_INTERNAL_ENERGY)
#define GR_DRIFT_HOLD_INTERNAL_ENERGY /* GR: the drift holds D, S_j and u fixed and recomputes W and tau at the new metric (default); GR_DRIFT_LEGACY restores the drift of Lupi (2023) */
#endif

#ifdef MAGNETIC /* recommended MHD switches -- only turn these off for de-bugging */
#define DIVBCLEANING_DEDNER         /* hyperbolic/parabolic div-cleaing (Dedner 2002), with TP improvements */
#ifdef HYDRO_SPH /* MHD switches specific to SPH MHD */
#define SPH_TP12_ARTIFICIAL_RESISTIVITY   /* turns on magnetic dissipation ('artificial resistivity'): uses tricco switch =h*|gradB|/|B| */
#endif
#endif

/* constrained gradients (and MHD_MODIFIED_GRADIENT, which turns them on above) fit the cleaning-field gradient at the
   face mid-points; that needs the Dedner field, so it is on exactly when both are, whatever the order they were set in */
#if defined(MHD_CONSTRAINED_GRADIENT) && defined(DIVBCLEANING_DEDNER)
#ifndef MHD_CONSTRAINED_GRADIENT_MIDPOINT
#define MHD_CONSTRAINED_GRADIENT_MIDPOINT
#endif
#else
#undef MHD_CONSTRAINED_GRADIENT_MIDPOINT
#endif

#if defined(TURB_DIFF_ENERGY) || defined(TURB_DIFF_VELOCITY) || defined(TURB_DIFF_MASS) || defined(TURB_DIFF_METALS)
#define TURB_DIFFUSION /* top-level switch to calculate properties needed for scalar turbulent diffusion/mixing: must enable with any specific version */
#if defined(TURB_DIFF_VELOCITY) && !defined(VISCOSITY)
#define VISCOSITY
#endif
#if defined(TURB_DIFF_ENERGY) && !defined(CONDUCTION)
#define CONDUCTION
#endif
#endif

#ifdef METALS_EXACT_PAIRWISE_EXCHANGE
#if !defined(METALS) || !defined(TURB_DIFF_METALS)
#error "METALS_EXACT_PAIRWISE_EXCHANGE needs METALS with TURB_DIFF_METALS"
#endif
#if !defined(HYDRO_MESHLESS_FINITE_MASS)
#error "METALS_EXACT_PAIRWISE_EXCHANGE is validated with HYDRO_MESHLESS_FINITE_MASS only (with HYDRO_MESHLESS_FINITE_VOLUME metal is not yet conserved across cell merges)"
#endif
#if defined(GALSF_ISMDUSTCHEM_MODEL) || defined(TRANSPORT_SUBCYCLE) || defined(CHIMES_TURB_DIFF_IONS)
#error "METALS_EXACT_PAIRWISE_EXCHANGE is not implemented yet with GALSF_ISMDUSTCHEM_MODEL, TRANSPORT_SUBCYCLE or CHIMES_TURB_DIFF_IONS"
#endif
#endif

#if defined(RT_OPACITY_FROM_EXPLICIT_GRAINS) || defined(GALSF_ISMDUSTCHEM_MODEL) || defined(RT_INFRARED)
#define OUTPUT_DUST_TO_GAS_RATIO // helpful if these special modules are on to see this output and save it for use in analysis
/* All three modules above are written against the Metallicity[] passive-scalar
 * array -- the dust-to-gas output enabled just above reads Metallicity[0]
 * directly -- so metals must be tracked for them to mean anything. Enabling any
 * of them without METALS previously failed to compile in the snapshot writer
 * rather than saying so; none of them is usable without it in practice. */
#if !defined(METALS)
#define METALS
#endif
#endif

#ifdef OUTPUT_ENERGY_STEP_TRACE /* system/energy_step_trace.cc: E = the ledger's energy state rows; refused where E would miss a component */
#ifndef OUTPUT_MASS_METAL_ENERGY_LEDGER
#error "OUTPUT_ENERGY_STEP_TRACE reads the rows of OUTPUT_MASS_METAL_ENERGY_LEDGER: enable both"
#endif
#if defined(MAGNETIC) || defined(COSMIC_RAY_FLUID) || defined(RADTRANSFER) || defined(GENERAL_RELATIVITY)
#error "OUTPUT_ENERGY_STEP_TRACE: magnetic, cosmic-ray and radiation energy (and GR energies) are not in the trace's E yet"
#endif
#if defined(GRAVITY_ANALYTIC) || defined(ADAPTIVE_TREEFORCE_UPDATE)
#error "OUTPUT_ENERGY_STEP_TRACE: E_pot = 1/2 sum m Phi needs a current self-gravity potential (no external field, no skipped tree walks)"
#endif
#if !defined(SELFGRAVITY_OFF) && !defined(EVALPOTENTIAL)
#define EVALPOTENTIAL /* E_pot at full syncs */
#endif
#endif

/* dust-weighted gas column per HEALPix direction (gravity/gravtree_treecol_pixels.h); after every definition of METALS and SELFGRAVITY_OFF */
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
#if (GALSF_RESOLVEDISM_TREECOL_PIXELS != 12)
#error "GALSF_RESOLVEDISM_TREECOL_PIXELS must be 12: only the 12 HEALPix base pixels are implemented"
#endif
#if !defined(METALS) || defined(SELFGRAVITY_OFF)
#error "GALSF_RESOLVEDISM_TREECOL_PIXELS sums gas weighted by its dust content in the gravity walk: it needs METALS and self-gravity"
#endif
#define TREECOL_PIXELS_N GALSF_RESOLVEDISM_TREECOL_PIXELS
#endif

/* COMPUTE_POTENTIAL_ENERGY / OUTPUT_POTENTIAL / EVALPOTENTIAL are now equivalent.
 * Any one set implies the others.  The standalone gravity/potential.cc (separate force_treebuild
 * + export-style force_treeevaluate_potential) is retired; potentials come from the unified
 * gravity tree walk (gravtree.cc with EVALPOTENTIAL). */
#if defined(COMPUTE_POTENTIAL_ENERGY) || defined(OUTPUT_POTENTIAL)
#ifndef EVALPOTENTIAL
#define EVALPOTENTIAL
#endif
#endif

#if defined(SINK_PARTICLES) && (defined(SINK_REPOSITION_ON_POTMIN) || defined(SINK_SEED_FROM_FOF))
#ifndef EVALPOTENTIAL
#define EVALPOTENTIAL
#endif
#endif

#ifdef EVALPOTENTIAL
#ifndef COMPUTE_POTENTIAL_ENERGY
#define COMPUTE_POTENTIAL_ENERGY
#endif
#endif

#ifdef COOL_MOLECFRAC_NONEQM
#ifndef OUTPUT_MOLECULAR_FRACTION
#define OUTPUT_MOLECULAR_FRACTION
#endif
#endif




#ifdef BOX_SHEARING
/* set default compile-time flags for the shearing-box (or shearing-sheet) boundaries */
/* shearing box boundaries: 1=r-z sheet (coordinates [0,1,2] = [r,z,phi]), 2=r-phi sheet [r,phi,z], 3=[r-phi-z] box */
#if (BOX_SHEARING==1)
#define BOX_SHEARING_PHI_COORDINATE 2
#else
#define BOX_SHEARING_PHI_COORDINATE 1
#endif
/* if the r-z or r-phi sheet is set, the code must be compiled in 2D mode */
#if (BOX_SHEARING==1) || (BOX_SHEARING==2)
#ifndef BOX_SPATIAL_DIMENSION
#define BOX_SPATIAL_DIMENSION 2
#endif
#endif
/* box must be periodic in this approximation */
#ifndef BOX_PERIODIC
#define BOX_PERIODIC
#endif
/* if not set, default to q=3/2 (q==-dlnOmega/dlnr, used for boundary and velocity corrections) */
#ifndef BOX_SHEARING_Q
#define BOX_SHEARING_Q (3.0/2.0)
#endif
/* Omega at the box center, in code units: defaults to 1 (time in units of 1/Omega) */
#ifndef BOX_SHEARING_OMEGA_BOX_CENTER
#define BOX_SHEARING_OMEGA_BOX_CENTER 1.0
#endif
/* need analytic gravity on so we can add the appropriate source terms to the EOM */
#ifndef GRAVITY_ANALYTIC
#define GRAVITY_ANALYTIC
#endif
/* if self-gravity is on, we need to make sure the gravitational forces are not periodic. this is going to cause some errors at the x/y 'edges',
 but for now at least, the periodic gravity routines (particularly the FFT's involved) require a regular periodic map, they cannot handle the
 non-standard map that the shearing box represents. */
#ifndef GRAVITY_NOT_PERIODIC
#define GRAVITY_NOT_PERIODIC
#endif
#endif // BOX_SHEARING


#ifdef COOL_DISK_BETA
/* minimal beta-cooling for protoplanetary-disk problems; mutually exclusive with COOLING.
 * see cooling/disk_betacool.h for the actual operator and design notes. */
#if defined(COOLING)
#error "COOL_DISK_BETA is mutually exclusive with COOLING (both write CellP.InternalEnergy)."
#endif
#endif


#ifdef GRAIN_EVOLUTION
/* Phase-17b grain evolution: per-superparticle stochastic translation of the ISMDustChem
 * fluid grain-size-evolution physics. Bitfield mirrors MHD_BATTERY_MECHANISMS:
 *   bit 0 (=1)  COAG       — pairwise coagulation        (extends GRAIN_COLLISIONS)
 *   bit 1 (=2)  FRAG       — pairwise fragmentation      (extends GRAIN_COLLISIONS)
 *   bit 2 (=4)  SHAT       — pairwise shattering         (extends GRAIN_COLLISIONS)
 *   bit 3 (=8)  THERM_SPUT — thermal sputtering          (local operator)
 *   bit 4 (=16) NTHERM_SPUT— non-thermal sputtering      (local, drift-driven)
 *   bit 5 (=32) COND       — condensation/mantle growth  (local; reads VolatileSpecies)
 *   bit 6 (=64) SUBL       — sublimation/desorption      (local; inverse of bit 5)
 * See solids/grain_evolution.cc and solids/grain_evolution_functions.h for the operators.
 * Storage is monodisperse per super-particle: (Mass, Grain_Size, Composition[]) is the
 * complete state — N_phys is derived on demand at call sites that need cross-section. */
#ifndef GRAIN_FLUID
#error "GRAIN_EVOLUTION requires GRAIN_FLUID (operates on Type-3 grain super-particles)."
#endif
#if defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
#error "GRAIN_EVOLUTION is mutually exclusive with GALSF_ISMDUSTCHEM_GRAINSIZEEVO (different mass-conservation models: per-superparticle vs bin-based fluid)."
#endif
#if (GRAIN_EVOLUTION & 7) && !defined(GRAIN_COLLISIONS) && !defined(CBE_INTEGRATOR_DUST)
#error "GRAIN_EVOLUTION pairwise bits (1|2|4 = COAG/FRAG/SHAT) require GRAIN_COLLISIONS for Monte-Carlo grains or CBE_INTEGRATOR_DUST for mono-size CBE evolution."
#endif
#if (GRAIN_EVOLUTION & (32|64)) && !defined(GRAIN_BACKREACTION)
#error "GRAIN_EVOLUTION condensation/sublimation bits (32|64 = COND/SUBL) require GRAIN_BACKREACTION -- they piggyback on the same kernel-weighted grain->gas writeback infrastructure (no parallel ghost-writeback path is built)."
#endif
/* Composition split: 3 refractory (silicate, carbon, Fe — match ISMDustChem) + 3 ice (H2O, CO, CO2). */
#define GRAIN_NUM_REFRACTORY_SPECIES 3
#define GRAIN_NUM_ICE_SPECIES        3
#define GRAIN_NUM_SPECIES (GRAIN_NUM_REFRACTORY_SPECIES + GRAIN_NUM_ICE_SPECIES)
/* Volatile gas-phase species: {H2O, CO, CO2, refractory-vapor}. Allocated only when bits 5|6 active. */
#if (GRAIN_EVOLUTION & (32|64))
#define GRAIN_NUM_VOLATILE_SPECIES 4
#endif
#endif // GRAIN_EVOLUTION

#if defined(GRAIN_FLUID_PROMOTION)
#ifndef GRAIN_FLUID
#error "GRAIN_FLUID_PROMOTION requires GRAIN_FLUID"
#endif
#ifndef EOS_TILLOTSON
#define EOS_TILLOTSON
#endif
/* Promotion runs treat every initial Type-0 cell as gas; solid bodies are created
   dynamically (a promoted grain sets its own CompositionType). So slot-0 behaves
   as gas, and per-particle CompositionType is NOT read from the initial-conditions
   file. NOTE: a promotion IC carrying pre-existing solid CompositionType labels is
   not supported -- those labels would be zeroed at startup. (On restart from a
   snapshot the composition IS read, so promoted solids survive restarts.) */
#ifndef EOS_TYPES_DEFAULTGAS_AND_SOLIDS
#define EOS_TYPES_DEFAULTGAS_AND_SOLIDS
#endif
#ifndef IO_COMPOSITIONTYPE_NOT_IN_ICFILE
#define IO_COMPOSITIONTYPE_NOT_IN_ICFILE
#endif
#endif // GRAIN_FLUID_PROMOTION

/* gas+solid builds: a solid cell beside gas deforms with its own material (hydro/gradients_loop.cc). Its stress rate (EOS_ELASTIC)
   and, where cell volumes are integrated (MFM), its volume use the velocity gradient of its solid neighbours, while gas keeps its kernel density */
#if defined(EOS_TYPES_DEFAULTGAS_AND_SOLIDS) && (defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)) && defined(HYDRO_EXPLICITLY_INTEGRATE_VOLUME) && defined(HYDRO_MESHLESS_FINITE_MASS) && !defined(HYDRO_SPH)
#define SOLID_VOLUME_FROM_SOLID_NEIGHBOURS
#endif
#if defined(EOS_TYPES_DEFAULTGAS_AND_SOLIDS) && (defined(EOS_ELASTIC) || defined(SOLID_VOLUME_FROM_SOLID_NEIGHBOURS))
#define SOLID_OWN_VELOCITY_GRADIENT
#endif



/* block for metals and other passive scalars, should stay in this order. like the RHD, probably a more elegant way to do this with functions, but designed here to use compiler logic instead */
#ifdef METALS
#ifdef GALSF_FB_FIRE_RPROCESS
#define NUM_RPROCESS_SPECIES (GALSF_FB_FIRE_RPROCESS)
#else
#define NUM_RPROCESS_SPECIES 0
#endif

#ifdef GALSF_FB_FIRE_AGE_TRACERS
#define NUM_AGE_TRACERS (GALSF_FB_FIRE_AGE_TRACERS)
#else
#define NUM_AGE_TRACERS 0
#endif

#ifdef STARFORGE_FEEDBACK_TRACERS
#define NUM_STARFORGE_FEEDBACK_TRACERS 3 /* one per channel (0=jets, 1=winds, 2=SNe), whatever value the flag carries: the writers fill all three */
#else
#define NUM_STARFORGE_FEEDBACK_TRACERS 0
#endif

#if defined(COOL_METAL_LINES_BY_SPECIES) || defined(SGCHEM) /* SGCHEM takes its gas-phase C, O and Si from these slots, without the cooling tables */
#define NUM_LIVE_SPECIES_FOR_COOLTABLES 10
#else
#define NUM_LIVE_SPECIES_FOR_COOLTABLES 0
#endif

/* ISM dust chemistry species counts (defined before NUM_METAL_SPECIES so they can be included) */
#if defined(GALSF_ISMDUSTCHEM_MODEL)
#if defined(COOLING)
#define GALSF_ISMDUSTCHEM_HIGHTEMPDUSTCOOLING // optional, can turn off
#endif
#ifndef OUTPUT_MOLECULAR_FRACTION
#define OUTPUT_MOLECULAR_FRACTION // useful since we track dense molecular fraction
#endif

#ifndef GALSF_ISMDUSTCHEM_SILICATE_COMPOSITION
#define GALSF_ISMDUSTCHEM_SILICATE_COMPOSITION (1) /* default: olivine-pyroxene mix; the module reads this as a plain integer, so it must always be defined when GALSF_ISMDUSTCHEM_MODEL is active */
#endif
#define NUM_ISMDUSTCHEM_ELEMENTS (1+NUM_LIVE_SPECIES_FOR_COOLTABLES) // number of metal species evolved for dust
#define NUM_ISMDUSTCHEM_SOURCES (4) // Sources of dust creation/growth 0=gas-dust accretion, 1=SNe Ia, 2=SNe II, 3=AGB outflows
#define NUM_ISMDUSTCHEM_SPECIES (2*(GALSF_ISMDUSTCHEM_MODEL & 1) + (GALSF_ISMDUSTCHEM_MODEL & 2)/2 + (GALSF_ISMDUSTCHEM_MODEL & 4)/4 + (GALSF_ISMDUSTCHEM_MODEL & 8)/8) /* number of dust species tracked, depends on the model */
#define NUM_ISMDUSTCHEM_SPECIES_IDS (5) /* number of possible species IDs (0=silicate,1=carbon,2=free iron,3=O reservoir,4=iron inclusions); the sparse SpeciesFieldIndexTable is indexed by these fixed IDs, not the packed tracked-species count */
#if !(GALSF_ISMDUSTCHEM_MODEL & 1)
#error "GALSF_ISMDUSTCHEM_MODEL requires bit 1 (silicates+carbon are the base species always tracked); e.g. use (1), (1+2), ..."
#endif
#if (GALSF_ISMDUSTCHEM_MODEL & 8) && !(GALSF_ISMDUSTCHEM_MODEL & 2)
#error "GALSF_ISMDUSTCHEM_MODEL bit 8 (iron inclusions in silicates) requires bit 2 (metallic iron)"
#endif
#define GALSF_ISMDUSTCHEM_VAR_ELEM_IN_SILICATES 4 /* O, Mg, Si, and Fe needed to make silicates */
/* total number of dustchem passive scalars in the Metallicity array */
#ifdef GALSF_ISMDUSTCHEM_GRAINSIZEEVO
#ifndef OUTPUT_MACH_NUMBER // mach number is used for subresolved clumping in grain size evo model
#define OUTPUT_MACH_NUMBER
#endif
#define NUM_ISMDUSTCHEM_SIZE_BINS (GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
#define UNIT_GRAIN_NUMBER      (All.UnitGrainNumber)
#define UNIT_GRAIN_LENGTH      (All.UnitGrainLength_in_cm)
#define NUM_ISMDUSTCHEM_PASSIVE_SCALARS (NUM_ISMDUSTCHEM_ELEMENTS+NUM_ISMDUSTCHEM_SOURCES+NUM_ISMDUSTCHEM_SPECIES+(2*NUM_ISMDUSTCHEM_SPECIES*NUM_ISMDUSTCHEM_SIZE_BINS))
#else
#define NUM_ISMDUSTCHEM_PASSIVE_SCALARS (NUM_ISMDUSTCHEM_ELEMENTS+NUM_ISMDUSTCHEM_SOURCES+NUM_ISMDUSTCHEM_SPECIES)
#endif
#else
#define NUM_ISMDUSTCHEM_PASSIVE_SCALARS 0
#endif

/* nuclear network species count */
#ifdef NUCLEAR_NETWORK
#define NUM_NUCLEAR_PASSIVE_SCALARS NUM_NUCLEAR_SPECIES
#else
#define NUM_NUCLEAR_PASSIVE_SCALARS 0
#endif

/* NUM_METAL_SPECIES: total size of Metallicity[] array, including ALL passive scalars.
   Layout: [total_Z, cooling_species..., rprocess..., age_tracers..., starforge_tracers..., dustchem..., nuclear...]
   Every module that adds fields must add its count here so that all loops, I/O, diffusion,
   merge/split, and MPI exchange automatically handle the correct number of species. */
#define NUM_METAL_SPECIES (1+NUM_LIVE_SPECIES_FOR_COOLTABLES+NUM_RPROCESS_SPECIES+NUM_AGE_TRACERS+NUM_STARFORGE_FEEDBACK_TRACERS+NUM_ISMDUSTCHEM_PASSIVE_SCALARS+NUM_NUCLEAR_PASSIVE_SCALARS)

/* offset of ISM dustchem species within Metallicity array */
#define AGE_TRACER_OFFSET (1+NUM_LIVE_SPECIES_FOR_COOLTABLES+NUM_RPROCESS_SPECIES) /* first enrichment-age-tracer slot in Metallicity[]; other tracers and scalars follow */
#define STARFORGE_FEEDBACK_TRACER_OFFSET (1+NUM_LIVE_SPECIES_FOR_COOLTABLES+NUM_RPROCESS_SPECIES+NUM_AGE_TRACERS) /* first feedback-tracer slot in Metallicity[]; dust-chemistry and nuclear scalars follow the tracers */
#define ISMDUSTCHEM_SPECIES_OFFSET_IN_METALLICITY (1+NUM_LIVE_SPECIES_FOR_COOLTABLES+NUM_RPROCESS_SPECIES+NUM_AGE_TRACERS+NUM_STARFORGE_FEEDBACK_TRACERS)

/* Sub-block offsets within Metallicity[] / yields[] / Z_injected[] for the dustchem layout.
   Dustchem block begins at ISMDUSTCHEM_SPECIES_OFFSET_IN_METALLICITY and contains, in order:
     Dust_Metal      (NUM_ISMDUSTCHEM_ELEMENTS)
     Dust_Source     (NUM_ISMDUSTCHEM_SOURCES)
     Dust_Species    (NUM_ISMDUSTCHEM_SPECIES)
     Dust_NumberInBin (NUM_ISMDUSTCHEM_SPECIES * NUM_ISMDUSTCHEM_SIZE_BINS)  [GRAINSIZEEVO only]
     Dust_SlopeInBin  (NUM_ISMDUSTCHEM_SPECIES * NUM_ISMDUSTCHEM_SIZE_BINS)  [GRAINSIZEEVO only]
   These are ABSOLUTE indices into the Metallicity-sized arrays (NOT offsets to add to NUM_METAL_SPECIES;
   NUM_METAL_SPECIES already includes the dustchem block). Always use these macros for dustchem indexing. */
#define ISMDUSTCHEM_DUST_METAL_OFFSET_IN_METALLICITY       (ISMDUSTCHEM_SPECIES_OFFSET_IN_METALLICITY)
#define ISMDUSTCHEM_DUST_SOURCE_OFFSET_IN_METALLICITY      (ISMDUSTCHEM_DUST_METAL_OFFSET_IN_METALLICITY      + NUM_ISMDUSTCHEM_ELEMENTS)
#define ISMDUSTCHEM_DUST_SPECIES_OFFSET_IN_METALLICITY     (ISMDUSTCHEM_DUST_SOURCE_OFFSET_IN_METALLICITY     + NUM_ISMDUSTCHEM_SOURCES)
#define ISMDUSTCHEM_DUST_NUMBERINBIN_OFFSET_IN_METALLICITY (ISMDUSTCHEM_DUST_SPECIES_OFFSET_IN_METALLICITY    + NUM_ISMDUSTCHEM_SPECIES)
#define ISMDUSTCHEM_DUST_SLOPEINBIN_OFFSET_IN_METALLICITY  (ISMDUSTCHEM_DUST_NUMBERINBIN_OFFSET_IN_METALLICITY + NUM_ISMDUSTCHEM_SPECIES*NUM_ISMDUSTCHEM_SIZE_BINS)

/* offset of nuclear species within Metallicity array (after dustchem) */
#ifdef NUCLEAR_NETWORK
#define NUCLEAR_SPECIES_OFFSET_IN_METALLICITY (ISMDUSTCHEM_SPECIES_OFFSET_IN_METALLICITY+NUM_ISMDUSTCHEM_PASSIVE_SCALARS)
#endif

/* legacy compatibility: some code uses this macro; define it as 0 since everything is now in NUM_METAL_SPECIES */
#define NUM_ADDITIONAL_PASSIVESCALAR_SPECIES_FOR_YIELDS_AND_DIFFUSION 0

#endif // METALS //

/* end of metals block */




/* ??? this should be done with an inline function inside the particle data, not a compiler directive */
#define SinkParticle_GravityKernelRadius (All.ForceSoftening[5])


#ifdef SINK_PARTICLES
#define SINK_COUNTPROGS /* carries a counter for each BH that gives the total number of seeds that merged into it */
#define SINK_ENFORCE_EDDINGTON_LIMIT /* put a hard limit on the maximum accretion rate (set SinkEddingtonFactor>>1 to allow super-eddington) */
#if defined(SINK_PHOTONMOMENTUM) || defined(RT_SINK_ANGLEWEIGHT_PHOTON_INJECTION)
#define SINK_CALC_LOCAL_ANGLEWEIGHTS
#endif
#if defined(SINK_GRAVCAPTURE_GAS) || defined(SINK_GRAVACCRETION) || defined(SINK_GRAVCAPTURE_NONGAS) || defined(SINK_CALC_LOCAL_ANGLEWEIGHTS) || defined(SINK_REPOSITION_ON_POTMIN)
#define SINK_NEIGHBOR_BITFLAG 63 /* allow all particle types in the BH search: 63=2^0+2^1+2^2+2^3+2^4+2^5 */
#else
#define SINK_NEIGHBOR_BITFLAG 33 /* only search for particles of types 0 and 5 (gas and sinks) around a primary BH particle */
#endif
#endif


#if defined(BOX_REFLECT_X) || defined(BOX_REFLECT_Y) || defined(BOX_REFLECT_Z) || defined(BOX_OUTFLOW_X) || defined(BOX_OUTFLOW_Y) || defined(BOX_OUTFLOW_Z)
#define BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE 1 /* flag to let the code know to use everything below */
#define BOX_VALUE_FOR_NOTHING_SPECIAL_BOUNDARY_ 20 /* define a dummy value we won't have the user set for reference below */
#endif


#ifdef CHIMES_STELLAR_FLUXES /* The following defines the stellar age bins that we will use to define the UV spectra from stars used in CHIMES. */
#define CHIMES_LOCAL_UV_NBINS 8
#define CHIMES_LOCAL_UV_AGE_LOW 0.0
#define CHIMES_LOCAL_UV_DELTA_AGE_LOW 0.2
#define CHIMES_LOCAL_UV_AGE_MID 1.0
#define CHIMES_LOCAL_UV_DELTA_AGE_HI 1.0
#endif


#if defined(COOLING) && defined(GALSF_EFFECTIVE_EQS)
#ifndef COOLING_OPERATOR_SPLIT
#define COOLING_OPERATOR_SPLIT /*!< the Springel-Hernquist EOS depends explicitly on the cooling time in a way that requires de-coupled hydro cooling */
#endif
#endif

#if defined(GALSF_EFFECTIVE_EQS) && defined(GALSF_SFR_CRITERION) && (GALSF_SFR_CRITERION != 0)
#error "GALSF_EFFECTIVE_EQS requires GALSF_SFR_CRITERION=0; molecular/virial/etc. criteria are not defined for this model (molecular fraction is undefined in the effective EOS)."
#endif

#if defined(GALSF_SUBGRID_WINDS) && !defined(GALSF_EFFECTIVE_EQS)
#error "GALSF_SUBGRID_WINDS requires GALSF_EFFECTIVE_EQS; the wind energy and speed are normalized by the effective-EOS supernova energy (FactorSN, EgySpecSN), which exists only with that model."
#endif


#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
#if !(CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)) // allow to be set to integer value to represent a >1 number of special zoom sites
#undef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
#define SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM (1)
#endif
#endif

#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR // tag-derived nuclear-zoom anchor: slot 0 of SpecialParticle_Position_ForRefinement comes from IC-tagged particles instead of a Type-3 special particle. requires SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM (it reuses that module's SpecialParticle refinement array), which is enforced naturally since the producer writes to that NUCLEAR_ZOOM-gated array.
#if !(CHECK_IF_PREPROCESSOR_HAS_NUMERICAL_VALUE_(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR)) // 1 = mass-weighted COM of tagged particles (default); 2 = lock onto densest tagged particle
#undef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR
#define SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR (1)
#endif
#endif


/* Some modules compute neighbor fluxes explicitly within the force tree: those
 * require the tree walk to open leaves more aggressively (sphere-box intersection)
 * so possible neighbors are not missed. This must be a GLOBAL define so the CPU
 * tree build/walk (forcetree.cc), the GPU walk (gpu_gravtree.cc), and the shared
 * opening predicate (gravtree_opening.h) all use the same opening criterion; a
 * file-local define would silently leave the GPU path on a weaker criterion and
 * diverge from the CPU forces. */
#if (defined(ADAPTIVE_GRAVSOFT_FORALL) || defined(SINGLE_STAR_SINK_DYNAMICS) || defined(GRAVITY_ACCURATE_FEWBODY_INTEGRATION) || defined(ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION))
#define NEIGHBORS_MUST_BE_COMPUTED_EXPLICITLY_IN_FORCETREE
#endif

/* Reduced speed-of-light factor for PIC dust dynamics. Global default so the
 * grain drag (solids/grain_drag.cc) and the PIC timestep limiter (core/timestep.cc)
 * use the same value; overridable from Config.sh. */
#if defined(PIC_MHD) && !defined(PIC_SPEEDOFLIGHT_REDUCTION)
#define PIC_SPEEDOFLIGHT_REDUCTION (1)
#endif

/* Fractional amount by which adaptive-gravity softening lengths are allowed to
 * vary in a single timestep. Global so the AGS radius solver (gravity/ags_rkern.cc)
 * and the AGS density loop (gravity/ags_density_loop.cc) share one tolerance. */
#if defined(AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE) && !defined(AGS_DSOFT_TOL)
#define AGS_DSOFT_TOL (0.5)
#endif

/* CBE_INTEGRATOR_SECONDMOMENT dimension fence.
 *
 * The original guard fenced ALL CBE at 3D because every momentum-slot
 * access in sidm/cbe_integrator{.cc, _functions.h, _flux_functions.h}
 * hard-coded [1]/[2]/[3] as p_x/p_y/p_z. This was lifted to
 * NUMDIMS = 1, 2, 3 for the no-SECONDMOMENT path once
 * sidm/cbe_integrator_functions.h gained dimension-aware momentum-slot
 * helpers (cbe_basis_p_r/_w/_a, _load_3, _store_3, _v_load_3) and the
 * init / conservation / flux / drift-kick / postgrav sites were migrated
 * through them.
 *
 * The SECONDMOMENT D!=3 fence has since been lifted as well: all
 * stress-block helpers (cbe_face_K_and_vn_from_Q, cbe_flux_hllc_vacuum,
 * cbe_basis_row_is_realizable, cbe_basis_row_project_central_stress_to_PSD,
 * cbe_clamp_face_Q, drift-kick repair, postgravity dT block) access stress
 * slots via cbe_T_idx / cbe_basis_T_r/_w with loops bounded by NUMDIMS, so
 * the layout-dependent code is dim-agnostic. The relative-frame T_abs
 * boost in cbe_build_flux_frame_Q_from_stored_moments lets the flux
 * solver see absolute-frame Q. The frame conversion on the storage side
 * was moved from a continuous-time differential postgravity formula into
 * a finite absolute-update round-trip inside do_cbe_drift_kick_kernel
 * (see SSOT helpers cbe_relative_row_to_absolute /
 * cbe_absolute_to_relative_row); postgravity is now reduced to a
 * mass-closure safety net, and pi.Vel is updated directly from the
 * post-update mass-weighted-mean basis velocity rather than through a
 * GravAccel injection. With these pieces in place, the SECONDMOMENT-on
 * low-D code passes the 1D uniform warm two-stream and the warm
 * density-wave analytic gates (mass, central S, total M/p/E preserved
 * to roundoff).
 *
 * Caveat: the 3D-only Cauchy-Schwarz + det-test repair sub-block at
 * sidm/cbe_integrator_functions.h is intentionally gated #if (NUMDIMS == 3)
 * — that whole repair chain (diagonal floor + CS + det + SPD projection +
 * split-largest) is slated for replacement by a conservative-shift repair.
 * The active-dim SPD projection is what carries realizability now that
 * 1D/2D SECONDMOMENT is reachable. */


/* Gravtree source-luminosity lazy-touch capability predicate.
 * The per-particle source payload can be evaluated on-device at each gravity
 * walk particle-open (lazy) only when every enabled gravtree source family has
 * a device-callable core. All families are device-ported EXCEPT the
 * GR_TABULATED_COSMOLOGY* set, whose expansion/gravity history is read from a
 * host-only tabulated file. Undefined => the eager dense O(NumPart) source
 * prepass is used (correct, just not tiny-N optimized). Any future gravtree
 * source family lacking a device core must be added to this exclusion.
 * This is a COMPILE-TIME capability predicate; the eager-vs-lazy choice at
 * runtime is made by a separate structural (num_active) threshold. */
#if !defined(GR_TABULATED_COSMOLOGY) && !defined(GR_TABULATED_COSMOLOGY_W) \
 && !defined(GR_TABULATED_COSMOLOGY_G) && !defined(GR_TABULATED_COSMOLOGY_H)
#define GRAVTREE_SOURCE_LAZY_SUPPORTED
#endif


/* RANDOMIZE_GRAVTREE: pick the randomization method, and refuse the setups where the
 * periodic one is not a symmetry.  Placed at the end of this file so every flag tested
 * below has already been auto-defined above.
 *
 * Which method applies is decided by whether GRAVITY is periodic, not by whether the box is.
 * Under GRAVITY_NOT_PERIODIC the tree works in bare separations, so translating coordinates
 * mod box is not a symmetry -- wrapping a particle across a face would move it a whole box
 * away gravitationally.  Those runs (STARFORGE setups, and shearing boxes, which define
 * GRAVITY_NOT_PERIODIC themselves) keep the method that moves and enlarges the root node
 * instead, and pay a bit of Peano resolution per dimension for it.  Where gravity is periodic
 * that cost is not worth paying: translating every coordinate by a random vector decorrelates
 * the tree the same way while the root node stays the size of the box, which matters most for
 * a zoom, whose nested region and load balance the doubling would damage.
 *
 * A run carrying a nested high-resolution PM region keeps the root-node method as well.
 * Translating coordinates would move that region across a box face, and pm_init_regionsize()
 * measures its extent with a plain min/max over the wrapped coordinates, so a region lying across
 * a face measures as box-sized: the nested mesh coarsens to the whole box and the resolution the
 * zoom exists for is gone, with nothing to see.  Making that safe means teaching the region
 * measurement and its membership test about wrapping, which is a piece of PM design rather than a
 * detail of this feature, so until then those runs pay the root node's Peano resolution instead. */
#if defined(RANDOMIZE_GRAVTREE) && defined(BOX_PERIODIC) && !defined(GRAVITY_NOT_PERIODIC) && !defined(PM_PLACEHIGHRESREGION)
#define RANDOMIZE_GRAVTREE_PERIODIC

/* The translation is a symmetry only for physics that reads separations.  Anything that reads
 * a position against a fixed reference -- the origin, the box centre, a point written into the
 * source, a stored anchor -- gives a different answer in the moved frame, and gives it quietly.
 * Coordinate outputs are moved back before they are written, and the stored coordinate state
 * that belongs to the frame is carried along with it, but a potential or a driving field
 * anchored in space cannot be, so those combinations are refused here rather than left to
 * produce wrong physics with nothing to see. */
#if defined(GRAVITY_ANALYTIC)
#error "RANDOMIZE_GRAVTREE with periodic gravity translates every coordinate by a random vector each decomposition, and an analytic potential is anchored in space: the matter would move relative to it. Use one or the other."
#endif
#if defined(GENERAL_RELATIVITY) && (GR_METRIC != 0)
#error "RANDOMIZE_GRAVTREE with periodic gravity translates every coordinate by a random vector each decomposition, and the prescribed metric is centred on the box: the matter would move relative to the hole or star. Use one or the other."
#endif
#if defined(GRAVITY_SPHERICAL_SYMMETRY)
#error "RANDOMIZE_GRAVTREE with periodic gravity translates every coordinate by a random vector each decomposition, and GRAVITY_SPHERICAL_SYMMETRY measures radius from the box centre. Use one or the other."
#endif
#if defined(TURB_DRIVING)
#error "RANDOMIZE_GRAVTREE with periodic gravity translates every coordinate by a random vector each decomposition, and the turbulent driving field is defined in the box frame: the gas would sample a different phase of it after every shift. Use one or the other."
#endif
#if defined(BOX_REFLECT_X) || defined(BOX_REFLECT_Y) || defined(BOX_REFLECT_Z) || defined(BOX_OUTFLOW_X) || defined(BOX_OUTFLOW_Y) || defined(BOX_OUTFLOW_Z)
#error "RANDOMIZE_GRAVTREE with periodic gravity translates every coordinate by a random vector each decomposition, which a reflecting or outflow boundary is not invariant under. Use one or the other."
#endif
#if defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
#error "RANDOMIZE_GRAVTREE with periodic gravity translates every coordinate by a random vector each decomposition. The nuclear-zoom refinement centre would travel with the frame, but the distance to it is measured without wrapping, so a zoom region sitting across a box face would be measured through the box instead of around it, changing both refinement and the timestep dilation. Use one or the other."
#endif
/* Group catalogues are written straight out rather than through the snapshot path, so their
   positions would carry the moved frame with nothing recording the offset. Group finding itself is
   translation-invariant, so the answer is to run it on the snapshots in postprocessing. Refused
   here rather than where the catalogue is written, because a stop requested at that point returns
   to a caller that goes on to exchange particles collectively before the stop is drained. */
#if defined(FOF) || defined(SUBFIND)
#error "RANDOMIZE_GRAVTREE with periodic gravity moves the coordinate frame at every decomposition, and the group catalogues FOF/SUBFIND write are not un-shifted back to the frame the snapshots report. Run group finding on the snapshots in postprocessing instead."
#endif
#endif
/* Stopping when a cell asks for a step below MinSizeTimestep is the safe
   default. A run that reaches that point has almost always gone unstable, and
   the alternative is to clamp the step and keep going: the code then spends
   its entire wall-clock allocation making no progress, and the diagnostic
   naming the cell that failed scrolls past instead of ending the run. Define
   CONTINUE_BELOW_MINTIMESTEP to restore the clamp-and-continue behaviour for
   a problem where reaching the floor is expected and survivable. */
#if defined(CONTINUE_BELOW_MINTIMESTEP) && defined(STOP_WHEN_BELOW_MINTIMESTEP)
#error "CONTINUE_BELOW_MINTIMESTEP and STOP_WHEN_BELOW_MINTIMESTEP ask for opposite things at the timestep floor. Set at most one; stopping is the default with neither."
#endif
#if !defined(CONTINUE_BELOW_MINTIMESTEP)
#define STOP_WHEN_BELOW_MINTIMESTEP
#endif


/* Anchor the cached internal-energy -> temperature conversion at the last solve
   (T = Temperature + (Gamma-1)*mu*U_TO_TEMP*(u - u_anchor)) rather than extrapolating that same
   slope through the origin. The chord form under-cools shocked gas through the helium-ionization
   band and mislabels warm molecular shell gas at matched energy, because the energy is the integral
   of the specific heat while Gamma carries only its local value. The cached pair is coherent only if
   every writer of Temperature updates the anchor beside it. The equations of state below each set
   Temperature from a solver this cache cannot follow, and the table dispatch is per-cell rather than
   per-build, so a compile gate cannot separate them: refuse the combination instead of silently
   reading a stale anchor. */
#if defined(EOS_SUBSTELLAR_ISM) && defined(COOLING) && !defined(CHIMES)
#if defined(COOL_GRACKLE) || defined(EOS_HELMHOLTZ) || defined(EOS_ANEOS) || defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_TYPES_DEFAULTGAS_AND_SOLIDS)
#error "EOS_SUBSTELLAR_ISM anchors the cached energy-to-temperature conversion, which requires every writer of the cached temperature to update its anchor alongside. Grackle, Helmholtz, ANEOS, Tillotson, elastic and mixed gas/solid equations of state each set that temperature from a solver the cache cannot follow, and the table dispatch is per-cell, so the combination is refused rather than reading a stale anchor. CHIMES is excluded by the gate above rather than here."
#endif
#define EOS_ANCHOR_INTERNALENERGY_IN_DRIFTS
#endif

/* single stars (Stella): a compact record per IMF-sampled star (galaxy_sf/single_star_record.h) */
#if defined(GALSF_RESOLVEDISM_SAMPLE_IMF) && (defined(GALSF_EFFECTIVE_EQS) || defined(GALSF_SUBGRID_WINDS))
#error "GALSF_RESOLVEDISM_SAMPLE_IMF: incompatible with GALSF_EFFECTIVE_EQS and GALSF_SUBGRID_WINDS (star formation of an unresolved medium: its enrichment and wind kick would act on the cell that forms single stars)"
#endif
#if defined(GALSF_RESOLVEDISM_SAMPLE_IMF) && defined(SINK_PARTICLES)
#error "GALSF_RESOLVEDISM_SAMPLE_IMF: not implemented yet together with SINK_PARTICLES (new stars collecting gas next to accreting sinks)"
#endif
#if defined(GALSF_RESOLVEDISM_SAMPLE_IMF) && defined(RADTRANSFER)
#error "GALSF_RESOLVEDISM_SAMPLE_IMF: not implemented yet together with RADTRANSFER (no luminosities of single stars and no handling of the donors' radiation)"
#endif
#if defined(GALSF_RESOLVEDISM_SAMPLE_IMF) && (defined(BOX_SHEARING) || defined(CBE_INTEGRATOR_ON_GAS_MESH))
#error "GALSF_RESOLVEDISM_SAMPLE_IMF: not implemented yet together with BOX_SHEARING (donors across the shearing boundary) and CBE_INTEGRATOR_ON_GAS_MESH (the donors' moments)"
#endif
#if defined(GALSF_RESOLVEDISM_SAMPLE_IMF) && defined(GENERAL_RELATIVITY)
#error "GALSF_RESOLVEDISM_SAMPLE_IMF: not implemented yet together with GENERAL_RELATIVITY (the donors' conserved quantities)"
#endif
#if defined(GALSF_RESOLVEDISM_SAMPLE_IMF) && !defined(GALSF_RESOLVEDISM)
#define GALSF_RESOLVEDISM /* the sampled stars carry their drawn mass in the single-star record */
#endif
#if defined(INPUT_READ_STELLA_STARS) && !defined(GALSF_RESOLVEDISM)
#error "INPUT_READ_STELLA_STARS needs GALSF_RESOLVEDISM"
#endif
#if defined(GALSF_RESOLVEDISM_SN_ENERGY_FROM_TABLES) && !defined(GALSF_RESOLVEDISM)
#error "GALSF_RESOLVEDISM_SN_ENERGY_FROM_TABLES needs GALSF_RESOLVEDISM (single stars)"
#endif
#if defined(GALSF_RESOLVEDISM_WINDS) && !defined(GALSF_RESOLVEDISM)
#error "GALSF_RESOLVEDISM_WINDS needs GALSF_RESOLVEDISM (single stars)"
#endif
#if defined(GALSF_RESOLVEDISM_TYPE_IA) && !defined(GALSF_RESOLVEDISM)
#error "GALSF_RESOLVEDISM_TYPE_IA needs GALSF_RESOLVEDISM (single stars)"
#endif
#if defined(GALSF_RESOLVEDISM) && !defined(GALSF)
#error "GALSF_RESOLVEDISM needs GALSF (the stars' formation times)"
#endif
#ifdef GALSF_RESOLVEDISM
#define GALSF_RESOLVEDISM_RECORDS /* compact star records and P[i].StarIdx */
/* cannot be combined: a second model decides what a Type-4 particle's mass stands for */
#if defined(GALSF_SFR_IMF_SAMPLING) || defined(GALSF_SFR_IMF_VARIATION)
#error "GALSF_RESOLVEDISM: incompatible with GALSF_SFR_IMF_SAMPLING and GALSF_SFR_IMF_VARIATION (star particles that stand for a population)"
#endif
#if defined(SINGLE_STAR_SINK_DYNAMICS) || defined(SINGLE_STAR_SINK_FORMATION) || defined(SINGLE_STAR_FB_SNE) || defined(SINGLE_STAR_FB_WINDS)
#error "GALSF_RESOLVEDISM: incompatible with STARFORGE single-star sinks and their feedback (a second single-star model)"
#endif
#if defined(GALSF_MERGER_STARCLUSTER_PARTICLES)
#error "GALSF_RESOLVEDISM: incompatible with GALSF_MERGER_STARCLUSTER_PARTICLES (merges star particles into clusters; a single star is never merged)"
#endif
/* not implemented yet: a seed taken from a star leaves the star's record behind */
#if defined(SINK_SEED_FROM_FOF)
#if (SINK_SEED_FROM_FOF == 1)
#error "GALSF_RESOLVEDISM: SINK_SEED_FROM_FOF=1 (sinks seeded from star particles) is not implemented yet"
#endif
#endif
/* not implemented yet (pfhopkins/gizmo#69): these give every Type-4 particle the rates of a stellar population; each check goes with the
   change that gives single stars their own source term */
#if defined(GALSF_FB_THERMAL) || defined(GALSF_FB_FIRE_STELLAREVOLUTION)
#error "GALSF_RESOLVEDISM: single stars are no source of GALSF_FB_THERMAL or GALSF_FB_FIRE_STELLAREVOLUTION (feedback of stellar populations)"
#endif
#if defined(COSMIC_RAY_SUBGRID_LEBRON) && defined(GALSF_FB_MECHANICAL)
#error "GALSF_RESOLVEDISM: cosmic rays from single-star supernovae are not implemented yet (COSMIC_RAY_SUBGRID_LEBRON takes the supernova rate of a population for every Type-4 particle)"
#endif
/* with GALSF_FB_MECHANICAL the deaths of single stars are timed by the stellar tables (galaxy_sf/single_star_feedback.cc) */
#if defined(GALSF_FB_MECHANICAL) && !defined(GALSF_RESOLVEDISM_STELLAR_TABLES)
#error "GALSF_RESOLVEDISM: GALSF_FB_MECHANICAL for single stars needs GALSF_RESOLVEDISM_STELLAR_TABLES"
#endif
#ifdef GALSF_FB_MECHANICAL
#define GALSF_FB_MECHANICAL_SNE_THERMAL_ONLY /* single stars: supernovae give their whole energy as heat, no radial momentum */
#define GALSF_FB_MECHANICAL_MASS_KERNEL_WEIGHTS /* single stars: shares over the star's own kernel, weights mass x kernel */
#define GALSF_RESOLVEDISM_MASS_RETURN_EVENTS /* single stars: mass return (mode 1 of the mechanical feedback loop) with its momentum */
#endif
#if defined(GALSF_RESOLVEDISM_WINDS) && !defined(GALSF_FB_MECHANICAL)
#error "GALSF_RESOLVEDISM_WINDS: the winds of single stars need GALSF_FB_MECHANICAL and GALSF_RESOLVEDISM_STELLAR_TABLES"
#endif
#if defined(GALSF_RESOLVEDISM_TYPE_IA) && !defined(GALSF_FB_MECHANICAL)
#error "GALSF_RESOLVEDISM_TYPE_IA: the Type Ia supernovae of single white dwarfs need GALSF_FB_MECHANICAL and GALSF_RESOLVEDISM_STELLAR_TABLES"
#endif
#if defined(GALSF_RESOLVEDISM_TYPE_IA) && defined(GALSF_ISMDUSTCHEM_MODEL)
#error "GALSF_RESOLVEDISM_TYPE_IA: not implemented yet with GALSF_ISMDUSTCHEM_MODEL (gas turned into Type Ia ejecta would keep its dust)"
#endif
#if defined(GALSF_RESOLVEDISM_WINDS) && !defined(GALSF_RESOLVEDISM_TABLES_PHASE_MATCHED_LOOKUP)
#define GALSF_RESOLVEDISM_TABLES_PHASE_MATCHED_LOOKUP /* winds: each grid star is read at the star's fraction of its life, so that all its wind has left at its death */
#endif
#if defined(GALSF_RESOLVEDISM_SN_ENERGY_FROM_TABLES) && !defined(GALSF_FB_MECHANICAL)
#error "GALSF_RESOLVEDISM_SN_ENERGY_FROM_TABLES is an option of the single-star supernovae (GALSF_FB_MECHANICAL)"
#endif
#if defined(GALSF_FB_FIRE_RT_HIIHEATING) || defined(GALSF_FB_FIRE_RT_LONGRANGE)
#error "GALSF_RESOLVEDISM: local radiative feedback of single stars is not implemented yet"
#endif
#if defined(GALSF_FB_FIRE_RT_LOCALRP)
#error "GALSF_RESOLVEDISM: single stars have their own radiation pressure on dust (GALSF_RESOLVEDISM_RADPRESSURE); GALSF_FB_FIRE_RT_LOCALRP would push the gas with the rates of a stellar population"
#endif
/* single stars shine with the band luminosities of the stellar tables (radiation/rt_functions.h); bands without a table column are refused */
#if (defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)) && !defined(GALSF_RESOLVEDISM_STELLAR_TABLES)
#error "GALSF_RESOLVEDISM: luminosities of single stars need GALSF_RESOLVEDISM_STELLAR_TABLES"
#endif
#if defined(RT_SOFT_XRAY) || defined(RT_HARD_XRAY)
#error "GALSF_RESOLVEDISM: the stellar tables have no X-ray band (RT_XRAY)"
#endif
#endif
#if defined(GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION) && !(defined(GALSF_RESOLVEDISM) && defined(GALSF_RESOLVEDISM_STELLAR_TABLES))
#error "GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION: the sources are single stars with table photon rates (GALSF_RESOLVEDISM, GALSF_RESOLVEDISM_STELLAR_TABLES)"
#endif
#if defined(GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION) && defined(GALSF_FB_FIRE_RT_HIIHEATING)
#error "GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION: its time bucket (CPU_PHOTOION_PER_DIRECTION) is the HII-heating slot; GALSF_FB_FIRE_RT_HIIHEATING cannot be on beside it"
#endif
#if defined(GALSF_RESOLVEDISM_RADPRESSURE) && !(defined(GALSF_RESOLVEDISM) && defined(GALSF_RESOLVEDISM_STELLAR_TABLES))
#error "GALSF_RESOLVEDISM_RADPRESSURE: the sources are single stars with table luminosities (GALSF_RESOLVEDISM, GALSF_RESOLVEDISM_STELLAR_TABLES)"
#endif
#if defined(GALSF_RESOLVEDISM_RADPRESSURE) && defined(RT_RAD_PRESSURE_FORCES)
#error "GALSF_RESOLVEDISM_RADPRESSURE: the M1 radiation transport pushes the gas itself (RT_RAD_PRESSURE_FORCES); set RT_DISABLE_RAD_PRESSURE or leave this flag off"
#endif

/* last, after every block that can switch on an equation of state (GRAIN_FLUID_PROMOTION turns on EOS_TILLOTSON above) */
#if defined(HYDRO_KERNEL_SURFACE_VOLCORR) && (defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS))
#define KERNEL_SURFACE_VOLCORR_MATERIAL_AWARE /* cells carry a CompositionType: the surface correction stands down at material interfaces (mesh/kernel.h) */
#endif

#if defined(GALSF_FB_MECHANICAL_SNE_SPAWN) && !(defined(GALSF) && defined(GALSF_FB_MECHANICAL) && defined(GALSF_FB_FIRE_STELLAREVOLUTION) && defined(SINK_PARTICLES) && defined(SINK_WIND_SPAWN))
#error "GALSF_FB_MECHANICAL_SNE_SPAWN requires FIRE stellar evolution, mechanical feedback and sink wind spawning (e.g., FIRE_PHYSICS_DEFAULTS=3 with FIRE_BHS)."
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH) && defined(SINK_PARTICLES) && (((CBE_INTEGRATOR_RADIATION_PARTICLETYPES) & 32) != 0)
#error "CBE_INTEGRATOR_RADIATION_PARTICLETYPES cannot assign Type 5 (bit 32) when SINK_PARTICLES is enabled."
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH) && defined(SINK_PARTICLES) && ((((CBE_INTEGRATOR_PARTICLETYPES) & ~1) & 32) != 0)
#error "CBE_INTEGRATOR_PARTICLETYPES cannot assign Type 5 (bit 32) when SINK_PARTICLES is enabled."
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH) && defined(GALSF) && (((CBE_INTEGRATOR_RADIATION_PARTICLETYPES) & 16) != 0)
#error "CBE_INTEGRATOR_RADIATION_PARTICLETYPES cannot include Type 4 (bit 16, stars) with GALSF."
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH) && defined(GALSF) && (((CBE_INTEGRATOR_RADIATION_PARTICLETYPES) & (4|8)) != 0) && !defined(GRAIN_FLUID) && !defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM) && !defined(FIRE_SUPERLAGRANGIAN_JEANS_REFINEMENT)
#error "With GALSF (without GRAIN_FLUID), Types 2/3 are stellar feedback candidates in non-cosmological runs; set CBE_INTEGRATOR_RADIATION_PARTICLETYPES to a non-stellar type (e.g. 2 = Type 1)."
#endif

/* what the tabulated equations of state imply: the global parameter, cell and EOS structures depend on these, so every file must see them */
#ifdef EOS_HELMHOLTZ
#define EOS_TABULATED
#define EOS_USES_CGS
#define EOS_CARRIES_YE
#define EOS_CARRIES_ABAR
#define EOS_PROVIDES_ENTROPY
#define EOS_PROVIDES_CV
#endif

#ifdef EOS_ANEOS
#define EOS_TABULATED
#define EOS_USES_CGS
#define EOS_PROVIDES_ENTROPY
#define EOS_PROVIDES_CV
#endif

#if defined(KEEP_CHILD_IDS_IN_ICS) && (defined(NO_CHILD_IDS_IN_ICS) || defined(ASSIGN_NEW_IDS))
#error "KEEP_CHILD_IDS_IN_ICS reads the child numbers of the initial conditions; NO_CHILD_IDS_IN_ICS and ASSIGN_NEW_IDS discard them"
#endif
#if defined(CONVERT_OLD_CHILD_IDS) && defined(SINK_WIND_SPAWN)
#error "CONVERT_OLD_CHILD_IDS: cells spawned by SINK_WIND_SPAWN hold the sink's ID in ID_generation and must not be converted"
#endif
#if defined(CONVERT_OLD_CHILD_IDS) && defined(BOX_BND_PARTICLES)
#error "CONVERT_OLD_CHILD_IDS: boundary particles share their IDs by design and must not be renamed"
#endif
#if !defined(GALSF) && (defined(KEEP_CHILD_IDS_IN_ICS) || defined(CONVERT_OLD_CHILD_IDS))
#error "KEEP_CHILD_IDS_IN_ICS and CONVERT_OLD_CHILD_IDS act on the child-identity check of star-forming builds (GALSF) only"
#endif

#ifdef KETJU_REGULARIZATION
#include "../gravity/ketju/ketju_precompiler_logic.h"
#endif

/* SGChem chemistry (cooling/sgchem). Late in this file, after every block that switches on one of the modules it checks. */
#ifdef SGCHEM
#if !defined(COOLING) || !defined(METALS)
#error "SGCHEM requires COOLING and METALS"
#endif
#if !defined(CHEMISTRYNETWORK) || ((CHEMISTRYNETWORK+0 != 5) && (CHEMISTRYNETWORK+0 != 17))
#error "SGCHEM requires CHEMISTRYNETWORK=5 (H2, H+, CO) or CHEMISTRYNETWORK=17 (adds He+, He++, D+, HD)"
#endif
#if defined(CHIMES) || defined(COOL_GRACKLE)
#error "SGCHEM, CHIMES and COOL_GRACKLE are alternative chemistry networks: choose one"
#endif
#if defined(COOL_MOLECFRAC_NONEQM)
#error "SGCHEM: COOL_MOLECFRAC=6 integrates its own H2 fraction; the network follows H2 itself"
#endif
/* not implemented yet (pfhopkins/gizmo#69): each check goes with the change that couples the module to the network */
#if defined(RADTRANSFER) || defined(RT_USE_TREECOL_FOR_NH) || defined(GALSF_FB_FIRE_RT_HIIHEATING) || defined(GALSF_FB_FIRE_RT_LONGRANGE) || defined(RT_ISRF_BACKGROUND)
#error "SGCHEM: photochemistry from a transported radiation field, stellar or background far-UV light, tree columns or HII regions is not implemented yet"
#endif
#if defined(COSMIC_RAY_FLUID) || defined(COSMIC_RAY_SUBGRID_LEBRON)
#error "SGCHEM: ionization by an evolved cosmic-ray fluid or COSMIC_RAY_SUBGRID_LEBRON is not implemented yet"
#endif
#if defined(GALSF_ISMDUSTCHEM_MODEL)
#error "SGCHEM: dust and depletion from GALSF_ISMDUSTCHEM_MODEL are not implemented yet"
#endif
#if defined(TWO_TEMPERATURE_PLASMA) || defined(EOS_SUBSTELLAR_ISM)
#error "SGCHEM: the network solves for one gas temperature with its own equation of state; TWO_TEMPERATURE_PLASMA and EOS_SUBSTELLAR_ISM are not implemented yet"
#endif
#if (CHEMISTRYNETWORK+0 == 17)
#define SGCHEM_NUM_TRACKED_SPECIES 7
#else
#define SGCHEM_NUM_TRACKED_SPECIES 3
#endif
#elif defined(CHEMISTRYNETWORK) || defined(SGCHEM_PRIMORDIAL_HELIUM)
#error "CHEMISTRYNETWORK and SGCHEM_PRIMORDIAL_HELIUM are options of SGCHEM, which is not set"
#endif
