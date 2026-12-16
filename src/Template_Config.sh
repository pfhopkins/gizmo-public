#!/bin/bash            # this line only there to enable syntax highlighting in this file

####################################################################################################
#  Enable/Disable compile-time options as needed: this is where you determine how the code will act
#  From the list below, please activate/deactivate the
#       options that apply to your run. If you modify any of these options,
#       make sure that you recompile the whole code by typing "make clean; make".
#  Plain "make" stops if an active option here is read by no source file or Makefile (a typo or a
#       removed option); "make build" skips that check.
#
#  Consult the User Guide before enabling any option. Modules still in development name their developers:
#    please contact them before using one, or it may be broken or not behave as intended.
#    Modules have citations which must be included if the module is used for published work,
#    these are all given in the User Guide.
#
# This file was originally part of the GADGET3 code developed by Volker Springel. It has been modified
#   substantially by Phil Hopkins (phopkins@caltech.edu) for GIZMO (to add new modules, change
#   naming conventions, restructure, add documention, and match GIZMO conventions)
#
####################################################################################################



####################################################################################################
# --------------------------------------- Boundary Conditions & Dimensions
####################################################################################################
#BOX_SPATIAL_DIMENSION=3    # sets number of spatial dimensions evolved (default=3). Switch for 1D/2D test problems: if =1, code only follows the x-line (all y=z=0), if =2, only xy-plane (all z=0). requires SELFGRAVITY_OFF
#BOX_PERIODIC               # Use this if periodic/finite boundaries are needed (otherwise an infinite box [no boundary] is assumed)
#BOX_BND_PARTICLES          # particles with ID=0 are forced in place (their accelerations are set =0): use for special boundary conditions where these particles represent fixed "walls"
#BOX_SHEARING=1             # shearing box boundaries: 1=r-z sheet (r,z,phi coordinates), 2=r-phi sheet (r,phi,z), 3=r-phi-z box, 4=as 3, with vertical gravity
#BOX_SHEARING_Q=(3./2.)     # shearing box q=-dlnOmega/dlnr; will default to 3/2 (Keplerian) if not set
#BOX_SHEARING_OMEGA_BOX_CENTER=1 # Omega at the box center in code units; defaults to 1 (time in units of 1/Omega)
#BOX_LONG_X=140             # modify box dimensions (non-square finite box): multiply X (not compatible with periodic gravity: if BOX_PERIODIC or PMGRID is active, make sure SELFGRAVITY_OFF or GRAVITY_NOT_PERIODIC is on)
#BOX_LONG_Y=1               # modify box dimensions (non-square finite box): multiply Y
#BOX_LONG_Z=1               # modify box dimensions (non-square finite box): multiply Z
#BOX_REFLECT_X=0            # make the x-boundary reflecting (assumes a box 0<x<BoxSize_X, where BoxSize_X=BoxSize*BOX_LONG_X, if BOX_LONG_X is set); if no value set or =0, both x-boundaries reflect, if =-1, only lower-x (x=0) boundary reflects, if =+1, only upper-x (x=BoxSize) boundary reflects
#BOX_REFLECT_Y              # make the y-boundary reflecting (assumes a box 0<y<BoxSize_Y); if no value set or =0, both y-boundaries reflect, if =-1, only lower-y (y=0) boundary reflects, if =+1, only upper-y (y=BoxSize) boundary reflects
#BOX_REFLECT_Z              # make the z-boundary reflecting (assumes a box 0<z<BoxSize_Z); if no value set or =0, both z-boundaries reflect, if =-1, only lower-z (z=0) boundary reflects, if =+1, only upper-z (z=BoxSize) boundary reflects
#BOX_OUTFLOW_X=0            # make the x-boundary outflowing (assumes a box 0<x<BoxSize_X, where BoxSize_X=BoxSize*BOX_LONG_X, if BOX_LONG_X is set); if no value set or =0, both x-boundaries outflow, if =-1, only lower-x (x=0) boundary outflows, if =+1, only upper-x (x=BoxSize) boundary outflows
#BOX_OUTFLOW_Y              # make the y-boundary outflowing (rules follow BOX_OUTFLOW_X, for the y-axis here). note that outflow boundaries are usually not needed, with Lagrangian methods, but may be useful in special cases.
#BOX_OUTFLOW_Z              # make the z-boundary outflowing (rules follow BOX_OUTFLOW_X, for the z-axis here)
####################################################################################################



####################################################################################################
# --------------------------------------- Hydro solver method
####################################################################################################
# --------------------------------------- Finite-volume Godunov methods (choose one, or SPH)
#HYDRO_MESHLESS_FINITE_MASS     # solve hydro using the mesh-free Lagrangian (fixed-mass) finite-volume Godunov method
#HYDRO_MESHLESS_FINITE_VOLUME   # solve hydro using the mesh-free (quasi-Lagrangian) finite-volume Godunov method (control mesh motion with HYDRO_FIX_MESH_MOTION)
#HYDRO_REGULAR_GRID             # solve hydro equations on a regular (recti-linear) Cartesian mesh (grid) with a finite-volume Godunov method
## -----------------------------------------------------------------------------------------------------
# --------------------------------------- Options to explicitly control the mesh motion (for use with the MFV or grid solvers): only set for non-standard behavior
#HYDRO_FIX_MESH_MOTION=0        # mesh with arbitrarily-defined mesh-generating velocities: (0=non-moving, 1=fixed-v [set in ICs] cartesian, 2=fixed-v [ICs] cylindrical, 3=fixed-v [ICs] spherical, 4=analytic function, 5=smoothed-Lagrangian, 6=glass-generating, 7=fully-Lagrangian)
#HYDRO_GENERATE_TARGET_MESH     # use for IC generation (can be used with -any- hydro method: MFM/MFV/SPH/grid): this allows you to specify in the functions 'return_user_desired_target_density' and 'return_user_desired_target_pressure' (in eos.c) the desired initial density/pressure profile, and the code will try to evolve towards this.
## -----------------------------------------------------------------------------------------------------
# --------------------------------------- SPH methods (enable one of these flags to use SPH):
#HYDRO_PRESSURE_SPH             # solve hydro using SPH with the 'pressure-sph' formulation ('P-SPH')
#HYDRO_DENSITY_SPH              # solve hydro using SPH with the 'density-sph' formulation (GADGET-2 & GASOLINE SPH)
## -----------------------------------------------------------------------------------------------------
# --------------------------------------- Kernel Options
#KERNEL_FUNCTION=3              # Choose the kernel function (2=quadratic peak, 3=cubic spline [default], 4=quartic spline, 5=quintic spline, 6=Wendland C2, 7=Wendland C4, 8=2-part quadratic, 9=Wendland C6)
#KERNEL_CRK_FACES               # Use the consistent reproducing kernel [higher-order tensor corrections to kernel above, compared to our usual matrix formalism] from Frontiere, Raskin, and Owen to define the faces in MFM/MFV methods. can give more accurate closure, potentially improved accuracy in MHD problems. remains experimental for now.
####################################################################################################



####################################################################################################
# --------------------------------------- Additional Fluid Physics
####################################################################################################
## ----------------------------------------------------------------------------------------------------
# --------------------------------------- Gas (or Material) Equations-of-State [some EOS options for specific regimes, like galaxy or star formation simulations, are also described in the blocks below for those sections]
#MEAN_MOLECULAR_WEIGHT_DEFAULT=(2.3)  # Mean molecular weight assumed wherever no chemistry is solved (defaults to the fully-ionized 0.59); set to e.g. 2.3 for a run whose gas is cold and molecular
#EOS_GAMMA=(5.0/3.0)            # Polytropic Index of Gas (for an ideal gas law): if not set and no other (more complex) EOS set, defaults to GAMMA=5/3
#EOS_HELMHOLTZ                  # Use Timmes & Swesty 2000 EOS (for e.g. stellar or degenerate equations of state); if additional tables needed, download at http://www.tapir.caltech.edu/~phopkins/public/helm_table.dat (or the GitHub site)
#EOS_TILLOTSON                  # Use Tillotson (1962) EOS (for solid/liquid+vapor bodies, impacts); custom EOS params can be specified or pre-computed materials used. see User Guide and Deng et al., arXiv:1711.04589
#EOS_ANEOS                      # Use ANEOS/SESAME tabulated EOS (for planetary impacts/collisions); specify table file paths in parameterfile (AneosTable0, AneosTable1, etc.)
#EOS_ELASTIC                    # treat fluid as elastic or plastic (or visco-elastic) material, obeying Hooke's law with full stress terms and von Mises yield model. custom EOS params can be specified or pre-computed materials used.
#EOS_DAMAGE_POROSITY=7          # damage + porosity for EOS_ELASTIC solids (turns on EOS_ELASTIC + EOS_TILLOTSON): sum of 1 = fracture damage (per material: tensile-flaw model of Benz & Asphaug by default, or the shear-activated law), 2 = pressure-dependent strength of intact rock (Collins et al. 2004), 4 = P-alpha porosity (Tillotson materials only). Per-material values from the presets or the parameterfile.
#EOS_ELASTIC_MELT               # thermal softening (melt) of the EOS_ELASTIC solids: per material (MeltModel 1), the shear modulus and yield strength fall to zero at melt (energy form for Tillotson materials, Simon melt curve + Ohnaka softening for ANEOS tables); molten material holds at most its cavitation strength in tension. Cited preset defaults; off for every material unless switched on.
#EOS_TYPES_DEFAULTGAS_AND_SOLIDS # for hybrid gas+solid setups (e.g. grain-fluid promotion): make CompositionType=0 Type-0 cells behave as the standard gas fluid instead of a Tillotson/ANEOS material (solid materials then use CompositionType>=1). auto-enabled by GRAIN_FLUID_PROMOTION.
#COOL_PLANET_HEATING                 # radiogenic-decay + background accretional heating of solid bodies: du/dt = Q_rad*exp(-t/tau_rad) + Q_acc (params PlanetHeating_RadQ0_cgs, PlanetHeating_RadTau_cgs, PlanetHeating_AccQ0_cgs). auto-enables EOS_TILLOTSON
## ----------------------------------------------------------------------------------------------------
# --------------------------------------- Nuclear Reaction Networks
#NUCLEAR_NETWORK                 # top-level switch: enables nuclear burning and species tracking. requires EOS_HELMHOLTZ.
#NUCLEAR_NETWORK_SOLVER=0        # solver: 0=built-in aprox13 alpha-chain (default, no external deps), 1=SkyNet (Lippuner & Roberts 2017), 2=stub, not for production: no burning, marks where an external library (e.g. XNet) can be connected
#NUCLEAR_NETWORK_NSPECIES=13     # number of species (default 13 for aprox13: He4,C12,O16,Ne20,Mg24,Si28,S32,Ar36,Ca40,Ti44,Cr48,Fe52,Ni56)
#NUCLEAR_NETWORK_SCREENING       # include Coulomb screening corrections to thermonuclear reaction rates
#NUCLEAR_NETWORK_NSE_TABLE       # use tabulated NSE (nuclear statistical equilibrium) above threshold T, instead of integrating
#NUCLEAR_NETWORK_NEUTRINOS       # enable neutrino emission/absorption coupling via RT bands (requires RADTRANSFER)
## ----------------------------------------------------------------------------------------------------
# --------------------------------- Magneto-Hydrodynamics
# ---------------------------------  these modules are public, but if used, the user should also cite the MHD-specific GIZMO methods paper
# ---------------------------------  (Hopkins 2015: 'Accurate, Meshless Methods for Magneto-Hydrodynamics') as well as the standard GIZMO paper
#MAGNETIC                       # top-level switch for MHD, regardless of which Hydro solver is used
#MHD_B_SET_IN_PARAMS            # set initial fields (Bx,By,Bz) in parameter file
#MHD_NON_IDEAL                  # enable non-ideal MHD terms: Ohmic resistivity, Hall effect, and ambipolar diffusion (solved explicitly); Users should cite Hopkins 2017, MNRAS, 466, 3387, in addition to the MHD paper. Set bare (or =1) to solve them as diffusive fluxes; set =2 to instead evolve the non-ideal electric field explicitly with a reduced speed of light, which replaces the diffusive timestep (~dx^2/eta) with a Courant condition at that speed (keeping the diffusive step only where the field relaxes fully within it)
#MHD_NON_IDEAL_SPEEDOFLIGHT_REDUCTION=1 # with MHD_NON_IDEAL=2: reduced speed of light for the evolved non-ideal field, as a fraction of c. If unset, uses RT_SPEEDOFLIGHT_REDUCTION when an explicit radiation solver (M1/FLD/OTVET/LOCALRAYGRID) is on, else CRFLUID_SPEEDOFLIGHT_REDUCTION when COSMIC_RAY_FLUID is on, else 1 (the true speed of light)
#MHD_CONSTRAINED_GRADIENT=1     # use CG method (in addition to cleaning, optional!) to maintain low divB: set this value to control how aggressive the div-reduction is:
                                # 0=minimal (safest: default slope-limiter tolerances), 1=intermediate (recommended), 2 or higher=aggressive (looser tolerances + one more gradient iteration; less stable, more expensive; all values >=2 are the same). [Please cite Hopkins, MNRAS, 2016, 462, 576]
#MHD_MODIFIED_GRADIENT          # use MG method (Tu, Wang, Gao & Tang 2026) to correct B-field gradients via global sparse-matrix solve for exact divB=0 (to machine precision). applied after gradient calculation + slope limiting, before hydro force loop. enables MHD_CONSTRAINED_GRADIENT automatically (used on steps without the global solve; do not set both). can also enable MHD_MODIFIED_GRADIENT_USE_PARDISO to use MKL PARDISO direct sparse solver instead of Hypre AMG for the MG matrix solve. requires Intel MKL. gathers matrix to rank 0 (best for small-medium problems).
#MHD_NON_IDEAL_CORRECTIONTERMS  # enable approximate corrections for anomalous resistivity and Epstein-like (drift/slip-dependent) cross sections in non-ideal MHD coefficients. Please cite Hopkins et al., https://arxiv.org/abs/2405.06026, where the scalings here are derived and presented
#MHD_BATTERY_MECHANISMS=1       # in-situ generation of seed magnetic fields from non-ideal EMFs. Bitfield: bit 0 (=1) electron Biermann battery (Kulsrud 1997); bit 1 (=2) radiative-ionization battery (Harrison 1973 / Durrive & Langer 2015); bit 2 (=4) charged-dust battery in TVA / fluid-limit (Soliman, Hopkins & Squire 2025 §2.6 subgrid form, dust treated implicitly via local metallicity + radiation pressure); bit 3 (=8) charged-dust battery with explicit dust current J_d summed from grain particles (Soliman, Hopkins & Squire 2025 Eq. 9; requires GRAIN_FLUID). Combine bits with addition (e.g., =5 enables Biermann + dust-explicit). Requires MAGNETIC. Bit 3 requires GRAIN_FLUID. Cite Soliman, Hopkins & Squire 2025, ApJ 985, 55, when using bits 2 or 3.
#TWO_TEMPERATURE_PLASMA=1       # evolve the electron temperature T_e independently from the ion/gas temperature T_i (two-temperature plasma). Bitfield: bit 0 (=1) electron-ion Coulomb (Spitzer 1962) equilibration + radiative cooling/Compton routed to T_e (required core); bit 1 (=2) electron-neutral elastic coupling [reserved, not yet implemented]; bit 2 (=4) route Spitzer thermal conduction deposition into u_e instead of u_total. Combine bits with addition. Primary state is u_e_cell (specific electron internal energy per gas mass); T_e_cell is a derived cache so the Biermann battery + gradient pass + snapshot consumers do not change. Total InternalEnergy remains the single conserved hydro variable (sub-energy mode); Riemann solver untouched. Requires COOLING. Mutually exclusive with CHIMES, EOS_HELMHOLTZ, COOLING_OPERATOR_SPLIT (v1).
## ----------------------------------------------------------------------------------------------------
# -------------------------------------- Conduction
# ----------------------------------------- [Please cite and read the methods paper Hopkins 2017, MNRAS, 466, 3387]
#CONDUCTION                     # Thermal conduction solved *explicitly*: isotropic if MAGNETIC off, otherwise anisotropic
#CONDUCTION_SPITZER             # Spitzer conductivity accounting for saturation: otherwise conduction coefficient is constant  [cite Su et al., 2017, MNRAS, 471, 144, in addition to the conduction methods paper above].  Requires COOLING to calculate local thermal state of gas.
## ----------------------------------------------------------------------------------------------------
# -------------------------------------- Viscosity
# ----------------------------------------- [Please cite and read the methods paper Hopkins 2017, MNRAS, 466, 3387]
#VISCOSITY                      # Navier-stokes equations solved *explicitly*: isotropic coefficients if MAGNETIC off, otherwise anisotropic
#VISCOSITY_BRAGINSKII           # Braginskii viscosity tensor for ideal MHD [cite Su et al., 2017, MNRAS, 471, 144, in addition to the viscosity methods paper above]. Requires COOLING to calculate local thermal state of gas.
## ----------------------------------------------------------------------------------------------------
# -------------------------------------- Smagorinsky Turbulent Eddy Diffusion Model
# --------------------------------------- Users of these modules should cite Hopkins et al. 2017 (arXiv:1702.06148) and Colbrook et al. (arXiv:1610.06590)
#TURB_DIFF_METALS               # turbulent diffusion of metals (passive scalars); requires METALS
#METALS_EXACT_PAIRWISE_EXCHANGE # metal mass conserved to round-off with individual timesteps: the cell with the shorter step does each pair exchange (TURB_DIFF_METALS) for both cells; HYDRO_MESHLESS_FINITE_MASS only; default off
#TURB_DIFF_ENERGY               # turbulent diffusion of internal energy (conduction with effective turbulent coefficients)
#TURB_DIFF_VELOCITY             # turbulent diffusion of momentum (viscosity with effective turbulent coefficients)
#TURB_DIFF_DYNAMIC              # replace Smagorinsky-style eddy diffusion with the 'dynamic localized Smagorinsky' model from Rennehan et al. (arXiv:1807.11509 and 2104.07673): cite those papers for all methods. more accurate but more complex and expensive.
## ----------------------------------------------------------------------------------------------------
# --------------------------------------- Aerodynamic Particles
# ----------------------------- This is developed by P. Hopkins, who requests that you inform him of planned projects with these modules
# ------------------------------  because he is supervising several students using them as well, and there are some components still in active development.
# ------------------------------  Users should cite: Hopkins & Lee 2016, MNRAS, 456, 4174, and Lee, Hopkins, & Squire 2017, MNRAS, 469, 3532, for the numerical methods (plus other papers cited or listed below, for each of the appropriate modules as described below or in the User Guide)
#GRAIN_FLUID                    # aerodynamically-coupled grains (particle type 3 are grains); default is Epstein drag. Cite papers above.
#GRAIN_EPSTEIN_STOKES=1         # uses the cross section for molecular hydrogen (times this number) to calculate Epstein-Stokes drag; need to set GrainType=1 (will use calculate which applies and use appropriate value); if used with GRAIN_LORENTZFORCE and GrainType=2, will also compute Coulomb drag. Cite Hopkins et al., 2020, MNRAS, 496, 2123
#GRAIN_BACKREACTION             # account for momentum of grains pushing back on gas (from drag terms); users should cite Moseley et al., 2018, arXiv:1810.08214.
#GRAIN_LORENTZFORCE             # charged grains feel Lorentz forces (requires MAGNETIC); if used with GRAIN_EPSTEIN_STOKES flag, will also compute Coulomb drag (grain charges self-consistently computed from gas properties). Need to set GrainType=2. Please cite Seligman et al., 2019, MNRAS 485 3991
#GRAIN_COLLISIONS               # model collisions between grains (super-particles; so this is stochastic). Hard-sphere scattering across pi*(R_i+R_j)^2, weighted by how many grains each super-particle represents (see the scattering-rate equations in the User Guide); options for inelastic or velocity-dependent terms.  Approved users please cite paper
#GRAIN_EVOLUTION=(1+2+4+8+16+32+64) # mono-size grain size+composition evolution (bitflag): 1=coagulation, 2=fragmentation, 4=shattering, 8=thermal sputtering, 16=non-thermal (drift) sputtering, 32=ice condensation/mantle growth, 64=sublimation. Supports ordinary GRAIN_FLUID super-particles and CBE_INTEGRATOR_DUST on either carrier; CBE 1|2|4 auto-enable CBE_INTEGRATOR_COLLISIONS, while non-CBE grains still require GRAIN_COLLISIONS. 32|64 require GRAIN_BACKREACTION. Not compatible with GALSF_ISMDUSTCHEM_GRAINSIZEEVO. In development, contact PFH before use
#GRAIN_FLUID_PROMOTION          # promote grain super-particles (type 3) that grow above a mass threshold (and optionally a local dust-to-gas ratio threshold) into Type-0 solid bodies evolved with EOS_TILLOTSON (params GrainPromotion_MassThresh_cgs, GrainPromotion_DustGasRatioThresh). requires GRAIN_FLUID; auto-enables EOS_TILLOTSON, EOS_TYPES_DEFAULTGAS_AND_SOLIDS, IO_COMPOSITIONTYPE_NOT_IN_ICFILE. in development, contact PFH before use
#GRAIN_FLUID_VLASOV_ONDUSTGRID=8 # continuum Vlasov (CBE) grain velocity distribution on a volume-filling dust mesh (value = N_basis velocity-space basis functions per dust cell; defaults to Type 3 grains, overridable via CBE_INTEGRATOR_PARTICLETYPES provided bit 8 is retained). Auto-enables GRAIN_FLUID, CBE_INTEGRATOR, CBE_INTEGRATOR_DUST; see User Guide for monodisperse caveat and collision/evolution options. Cite Hopkins, arXiv:2611.23084
#GRAIN_FLUID_VLASOV_ONGASGRID=8  # continuum Vlasov (CBE) grain velocity distribution collocated on the Type-0 gas mesh (value = N_basis velocity-space basis functions per gas cell; extends dust-as-fluid with a full arbitrary velocity DF). Auto-enables GRAIN_FLUID, CBE_INTEGRATOR, CBE_INTEGRATOR_DUST, CBE_INTEGRATOR_ON_GAS_MESH. Cite Hopkins, arXiv:2611.23084
## ----------------------------------------------------------------------------------------------------
# --------------------------------------- Multi-Fluid Framework (Lagrangian-partition multi-fluid)
#HYDRO_MULTIFLUID               # Lagrangian multi-fluid partition: Type=0 particles carry a FluidType ID (see declarations/multifluid_helpers.h); hydro pair operators skip cross-FluidType pairs. Force-implies EOS_GENERAL.
#HYDRO_MULTIFLUID_DUST_DRAG     # Cross-fluid drag coupling for Type==0 dust-as-fluid (FluidType=FLUID_DUST_GRAIN) elements against Type==0 default-fluid (FluidType=FLUID_DEFAULT) gas; reuses existing grain drag/backreaction kernels.
#HYDRO_MULTIFLUID_IONNEUTRAL    # Two-fluid ion-neutral ambipolar drag: Type==0+FluidType=FLUID_ION ions coupled to Type==0+FluidType=FLUID_DEFAULT neutrals via Draine ambipolar form (tstop_inv = <sigma v>_in / (m_i+m_n) * rho_neutral; hardcoded HI/H+ values, edit grain_drag_kernel for other regimes). Neutrals carry B=0 in IC; corridor skip keeps it so. Mutually exclusive with GRAIN_FLUID / HYDRO_MULTIFLUID_DUST_DRAG.
#HYDRO_MULTIFLUID_DM            # Dark-fluid placeholder: Type=0+FluidType=FLUID_DM particles get a dedicated trivial adiabatic EOS (γ=5/3) and dedicated do_dark_cooling_for_particle hook (placeholder; see sidm/dm_fluid_functions.h for user-extension API). Gas->star/sink promotion redirected to Type=3 inert. Feedback kernels (mechfb, thermalfb, sink wind/kick, HII, radfb_local) skip FLUID_DM neighbors so DM gas does not feel baryonic stellar feedback. Dark fluid does not absorb, emit or feel baryonic radiation (no RHD on dark fluid in this minimal model).
## ----------------------------------------------------------------------------------------------------
####################################################################################################



####################################################################################################
# -------------------------------------- Continuum Vlasov (6D Phase-Space Integration) Methods -- directly integrate the collisionless/weakly-collisional Boltzmann (Vlasov) equation in place of N-body sampling; cite Hopkins, arXiv:2611.23084. Still under active development/testing; discuss with PFH before production use.
####################################################################################################
#CBE_INTEGRATOR=8               # top-level switch: represent the local velocity distribution function (DF) in each cell/particle as a Lagrangian mixture of this many basis functions (N_basis), evolved via Godunov-type fluxes between cells and bases instead of Monte-Carlo/N-body sampling. Designated particle types (CBE_INTEGRATOR_PARTICLETYPES) carry the representation and are automatically given adaptive gravitational softening (as ADAPTIVE_GRAVSOFT_FORALL). Evolves 2nd moments (10-moment stress tensor in 3D) and 2nd-order slope-limited gradients by default (opt-outs CBE_INTEGRATOR_NO_SECONDMOMENT / CBE_INTEGRATOR_NO_GRADIENTS in special options). For dust or radiation Vlasov modes, see GRAIN_FLUID_VLASOV_* and RT_*_VLASOV in their respective blocks. Cite Hopkins, arXiv:2611.23084, if used.
#CBE_INTEGRATOR_ON_GAS_MESH     # evolve CBE moments on the existing Type-0 hydro mesh, stored in CellP[] and transported through hydro faces. Defaults CBE_INTEGRATOR_PARTICLETYPES to Type 0; an explicit mixed mask (for example =3) may also enable the independent adaptive-softening CBE mesh on non-gas types. Currently applies to all active CBE species ("all on gas mesh" or none). Incompatible with HYDRO_SPH and GENERAL_RELATIVITY.
#CBE_INTEGRATOR_PARTICLETYPES=2 # bitmask (as for PM_PLACEHIGHRESREGION above) for CBE types; defaults to Type 1 normally, Type 3 for GRAIN_FLUID_VLASOV_ONDUSTGRID, Type 0 with CBE_INTEGRATOR_ON_GAS_MESH, and 0 (no massive CBE) for standalone RT_MC_VLASOV. In gas-mesh mode, bits above Type 0 additionally enable the independent own-mesh path.
#CBE_INTEGRATOR_HEATFLUX        # extend to the regularized 13-moment closure by evolving a contracted third-moment (heat-flux) vector per basis (incompatible with CBE_INTEGRATOR_NO_SECONDMOMENT; implies CBE_INTEGRATOR_RP_GAUSSIAN, selecting the positive split-normal near-Maxwellian basis). Intended for near-Maxwellian / plasma-like regimes (dynamical Cattaneo/Fourier heat conduction with fewer bases); for arbitrary far-from-Maxwellian collisionless DFs (dark matter, dust, neutrals), prefer the default 10-moment closure with more bases. Enables 13-moment-specific skew regulators (conserving m/p/T).
#CBE_INTEGRATOR_COLLISIONS      # enable an intra-cell collision operator acting locally on the basis mixture within each cell (e.g. isotropic hard-sphere elastic scattering), allowing the method to interpolate smoothly between the collisionless and strongly-collisional (fluid) limits. Defaults to isotropic BGK-type relaxation (CBE_COLLISION_MODEL=CBE_COLLISION_MODEL_BGK_ISOTROPIC) unless CBE_COLLISION_MODEL is set explicitly. Requires setting the run-time parameter CBECollisionCrossSection>0 (default 0, i.e. collisions OFF/no-op even with this flag compiled in).
## -----------------------------------------------------------------------------------------------------
####################################################################################################



####################################################################################################
# ------------------------------------- Driven turbulence (for turbulence tests, large-eddy sims)
# ------------------------------- users of these routines should cite Bauer & Springel 2012, MNRAS, 423, 3102. Thanks to A. Bauer for providing the core algorithms
####################################################################################################
#TURB_DRIVING                   # turns on turbulent driving/stirring. see begrun for parameters that must be set
#TURB_DRIVING_SPECTRUMGRID=128  # activates on-the-fly calculation of the turbulent velocity, vorticity, and smoothed-velocity power spectra, evaluated on a grid of linear-size TURB_DRIVING_SPECTRUMGRID elements. Requires BOX_PERIODIC
#TURB_DRIVING_TARGET_SIGMA      # steer the driving amplitude so the gas rms velocity approaches TurbDrive_ApproxRMSVturb: approximately corrects the order-unity mismatch between the driving parameters and the velocity they produce (parameters TurbDrive_TargetSigma_Radius/_Kp/_Ti)
####################################################################################################



####################################################################################################
# --------------------------------------- General relativity
# ------------------------------- users of these routines should cite Lupi 2023, MNRAS, 519, 1115 (GR hydro)
####################################################################################################
#GENERAL_RELATIVITY=0           # turns on general relativistic hydrodynamics; 0=HLL solver/1=HLLC solver (Mignone & Bodo 2005). Does not work with SPH; forces SELFGRAVITY_OFF. Hydro HLLC (=1) is accurate in smooth flows (special relativity and Kerr), but with MFM it is not suited to strong shocks: in the relativistic blast wave it needs MaxSizeTimestep <~ 1e-5 and still gives a contact density spike ~2x the exact value (Lupi 2023), while MFV overshoots only mildly; HLL (=0) is the robust choice for MFM. Ideal gas with the constant adiabatic index EOS_GAMMA (not with the general equations of state, EOS_GENERAL). Code units G = c = 1: the mass unit is UnitMass_in_g, the length (G M/c^2) and velocity (c) units follow from it (begrun.cc, set_units)
#GR_METRIC=1                    # metric: 0=Minkowski, 1=Kerr (default; GR_Mass/GR_Spin in the parameterfile, in code units G=c=1), <0=tabulated static spherically symmetric metric (TOV: GR_MetricTableFile in the parameterfile, header "# N log" then rows "r M(r) -g_tt r_iso")
#GR_METRIC_USE_ISOTROPIC_RADIUS           # GR_METRIC<0: the table is indexed by the isotropic radius (conformally flat spatial metric) instead of the areal radius
#GR_METRIC_USE_BOYER_LINDQUIST             # force Boyer-Lindquist coordinates for GR_METRIC=1 (otherwise Kerr-Schild coordinates, which are regular at the horizon); Cartesian components, written as Minkowski plus a deviation that is regular on the rotation axis (singular only at the horizon)
#GR_EXCISION_RADIUS=1.05        # cells whose Kerr radius r (the distance from the hole, without spin) is below this value (in units of the horizon radius) are removed from the simulation, to avoid the divergence at the black hole (default 1.05; larger with GR_METRIC_USE_BOYER_LINDQUIST, whose coordinates are singular at the horizon)
#GR_TEST_PARTICLE               # forces the gas to behave like collisionless particles (tests of the source terms)
#SLOPE_LIMITER_POSITIVITY_RANGE_FAC=0.5  # GR only: the positivity-preserving slope limiter acts over this fraction of the maximum neighbour distance (default 0.5, as in Lupi 2023; Newtonian builds use the full distance). The full distance excites an inward density wave in TOV stars, 0.25 lets a noise front from the poorly resolved surface of a low-resolution star cross it
#GR_DRIFT_LEGACY                # GR: the drift of Lupi (2023), carrying tau through the drift (default off: the drift holds D, S_j and u fixed while the metric changes along the path and recomputes W and tau at the new metric, GR_DRIFT_HOLD_INTERNAL_ENERGY; second-order geodesics in Kerr-Schild coordinates)
#GR_GAMMA_LIMITER_RADIUS=0      # GR (advanced): radius from the hole, in code length units (G M/c^2 of UnitMass_in_g), inside which the Lorentz factor of the gas is capped at GR_GAMMA_LIMITER (default 0 = off; must be >= 0). A protection against pathological reconstructed or numerical states near the hole, not a way to impose a lower Lorentz factor on a physically consistent flow (a cap below the flow's own Lorentz factor contradicts its conserved momentum and the inversions fail)
#GR_GAMMA_LIMITER=1000          # GR (advanced): the maximum Lorentz factor inside GR_GAMMA_LIMITER_RADIUS (default 1000; must be > 1)
#OUTPUT_GR_METRIC               # GR: write the covariant 4-metric, the lapse and sqrt(gamma) of every cell to the snapshots (GRMetricTensor, 12 values per cell; they follow from the positions, so they are off by default)
####################################################################################################



####################################################################################################
## ------------------------ Gravity & Cosmological Integration Options ---------------------------------
####################################################################################################
# --------------------------------------- TreePM Options (recommended for cosmological sims)
#PMGRID=512                     # adds Particle-Mesh grid for faster (but less accurate) long-range gravitational forces: value sets resolution (e.g. a PMGRID^3 grid will overlay the box, as the 'top level' grid)
#PM_PLACEHIGHRESREGION=1+2+16   # adds a second-level (nested) PM grid before the tree: value denotes particle types (via bit-mask) to place high-res PMGRID around. Requires PMGRID.
## -----------------------------------------------------------------------------------------------------
# ---------------------------------------- Adaptive Grav. Softening (including Lagrangian conservation terms!)
#ADAPTIVE_GRAVSOFT_FORGAS       # allows variable softening length for gas particles (scaled with local inter-element separation), so gravity traces same density field seen by hydro
#ADAPTIVE_GRAVSOFT_FORALL=2     # enable adaptive gravitational softening lengths for designated particle types (ADAPTIVE_GRAVSOFT_FORGAS will be automatically enabled). the softening is set to the distance
                                # enclosing a neighbor number set in the parameter file. flag value = bitflag like PM_PLACEHIGHRESREGION, which determines which non-gas particle types are adaptive (others use fixed softening). cite Hopkins et al., arXiv:1702.06148
#ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION=2 # enable adaptive gravitational softening lengths for designated particle types (value = bitflag like ADAPTIVE_GRAVSOFT_FORALL), but setting the softening to the tidal-tensor based value instead of nearest-neighbor values, following Hopkins et al. (arXiv:2212.06851). this is cross-compatible with ADAPTIVE_GRAVSOFT_FORGAS, or even ADAPTIVE_GRAVSOFT_FORALL so long as the same particle type does not appear in both.
## -----------------------------------------------------------------------------------------------------
#SELFGRAVITY_OFF                # turn off self-gravity (compatible with GRAVITY_ANALYTIC)
#GRAVITY_NOT_PERIODIC           # self-gravity is not periodic, even though the rest of the box is periodic
## -----------------------------------------------------------------------------------------------------
#GRAVITY_ANALYTIC               # specific analytic gravitational force to use instead of or with self-gravity. If set to a numerical value
                                #  > 0 (e.g. =1), then SINK_CALC_DISTANCES will be enabled, and it will use the nearest BH particle as the center for analytic gravity computations
                                #  (edit "gravity/analytic_gravity.h" to actually assign the analytic gravitational forces). 'ANALYTIC_GRAVITY' gives same functionality
## ----------------------------------------------------------------------------------------------------
# -------------------------------------- Self-Interacting DM (Rocha et al. 2012) and Scalar-field DM and Fuzzy DM; users please cite Rocha et al., MNRAS 2013, 430, 81 and Robles et al, 2017 (arXiv:1706.07514)
#DM_SIDM=2                      # self-interacting particle types (specify the particle types which are self-interacting DM with a bit mask, as for PM_PLACEHIGHRESREGION above (see description); previous "DMDISK_INTERACTIONS" is identical to setting DM_SIDM=2+4  [cite Rocha et al., MNRAS 2013, 430, 81 and Robles et al, 2017 (arXiv:1706.07514)]
#DM_SCALARFIELD_SCREENING       # gravity is mediated by a long-range scalar field, with dynamical screening (primarily alternative DE models) [cite Rocha et al., MNRAS 2013, 430, 81 and Robles et al, 2017 (arXiv:1706.07514)]
#DM_FUZZY=0                     # DM particles (Type=1) are described by Bose-Einstein Condensate: within gravity kernel (adaptive), solves quantum pressure tensor for non-linear terms arising from Schroedinger equation for a given particle mass. Still some testing recommended, while this is public we encourage discussion with PFH over different use cases and applications of the method. The value here is: 0=fully-conservative Madelung method. 1=mass-conserving direct SPE integration. 2=direct SPE (non mass-conserving). Cite Hopkins et al., 2019MNRAS.489.2367H if used.
#DM_HEATING                     # Continuous gas heating from DM annihilation and/or decay. Hooks dm_dispersion_loop to obtain kernel-weighted local DM density rho_DM at each gas cell, then adds dE/dt/m_gas = f_h^ann*(<sigma v>/m_chi)*rho_DM^2*c^2/rho_gas + f_h^dec*Gamma*rho_DM*c^2/rho_gas to DtInternalEnergy. ANNIHILATION CONVENTION: self-conjugate DM, NO extra factor of 1/2 (rate (1/2)n_chi^2<sv> * energy 2 m_chi c^2 = rho_DM^2 (<sv>/m_chi) c^2). Dirac/non-self-conjugate users fold the factor into DM_AnnihilationSigmaV_over_mChi. Run-time params: DM_AnnihilationSigmaV_over_mChi [cm^3/s/g], DM_AnnihilationHeatingFraction in [0,1], DM_DecayRate [1/s], DM_DecayHeatingFraction in [0,1]. Setting both rate params to 0 leaves the module inert. No daughter kicks, no DM mass loss (Gamma*t << 1 assumed). Enabling this without GALSF_SUBGRID_WINDS activates CellP[].KernelRadiusDM, NumNgbDM, DM_Vx/y/z, DM_VelDisp, DM_Rho as the dispersion-loop's standard support fields. Cite Hopkins et al., 2026 (internal).
## -----------------------------------------------------------------------------------------------------
# --------------------------------------- Pure-Tree Options for Direct N-body of small-N groups (recommended for hard binaries, etc)
#GRAVITY_ACCURATE_FEWBODY_INTEGRATION # enables a suite: GRAVITY_HYBRID_OPENING_CRIT, TIDAL_TIMESTEP_CRITERION, to more accurately follow few-body point-like dynamics in the tree. currently compatible only with pure-tree gravity.
#KETJU_REGULARIZATION           # regularised few-body integration (KETJU, with the MSTAR library installed by scripts/get_ketju.sh). Covers the build, the start-up check, the parameters, the particle fields, the interface to the integrator and the search for the groups of stars it is meant for: no particle of a run is integrated with it. cite Rantala et al. 2020 (MNRAS 492, 4131), Mannerkoski et al. 2023 (MNRAS 524, 4062)
#TEST_KETJU_MSTAR_PAIR          # TESTING ONLY: integrate the two particles with IDs 1 and 2 with MSTAR from TimeBegin to TimeMax at start-up and print the result (test/ketju_binary); the run itself is not changed. Requires KETJU_REGULARIZATION.
#TEST_KETJU_REGION_LOG          # TESTING ONLY: print the stars every search for regions considers and the regions it finds (test/ketju_regions). Requires KETJU_REGULARIZATION.
## ----------------------------------------------------------------------------------------------------
# -------------------------------------- arbitrary time-dependent dark energy equations-of-state, expansion histories, or gravitational constants
#GR_TABULATED_COSMOLOGY         # enable reading tabulated cosmological/gravitational parameters (top-level switch)
#GR_TABULATED_COSMOLOGY_W       # read pre-tabulated dark energy equation-of-state w(z)
#GR_TABULATED_COSMOLOGY_H       # read pre-tabulated hubble function (expansion history) H(z)
#GR_TABULATED_COSMOLOGY_G       # read pre-tabulated gravitational constant G(z) [also rescales H(z) appropriately]
## ----------------------------------------------------------------------------------------------------
#EOS_TRUELOVE_PRESSURE          # adds artificial pressure floor force Jeans length above resolution scale (means you can get the wrong answer, but things will look smooth).  cite Robertson & Kravtsov 2008, ApJ, 680, 1083
####################################################################################################



####################################################################################################
# --------------------------------------- On the fly FOF groupfinder
# ----------------- This is originally developed as part of GADGET-3 by V. Springel
# ----------------- Users of any of these modules should cite Springel et al., MNRAS, 2001, 328, 726 for the numerical methods.
####################################################################################################
## ----------------------------------------------------------------------------------------------------
# ------------------------------------- Friends-of-friends on-the-fly finder options (source in fof.c)
# -----------------------------------------------------------------------------------------------------
#FOF                                # top-level switch: enable FoF searching on-the-fly and outputs (set parameter LINKLENGTH=x to control LinkingLength; default=0.2)
#FOF_PRIMARY_LINK_TYPES=2           # bitflag: sum of 2^type for the primary type used to define initial FOF groups (use a common type to ensure 'start' in reasonable locations)
#FOF_SECONDARY_LINK_TYPES=1+16+32   # bitflag: sum of 2^type for the seconary types which can be linked to nearest primaries (will be 'seen' when calculating group properties)
#FOF_DENSITY_SPLIT_TYPES=1+2+16+32  # bitflag: sum of 2^type for which the densities should be calculated seperately (i.e. if 1+2+16+32, fof densities are separately calculated for types 0,1,4,5, and shared for types 2,3)
#FOF_GROUP_MIN_SIZE=32              # minimum number of identified members required to qualify as a 'group': default is 32
## ----------------------------------------------------------------------------------------------------
# -------------------------------------  Subhalo on-the-fly finder options (uses "subfind" source code).
## ----------------------------------------------------------------------------------------------------
#SUBFIND                            # top-level switch to enable substructure-finding with the SubFind algorithm
#SUBFIND_HBT                        # history-based subhalo finder (GADGET-4's SUBFIND-HBT), an alternative to SUBFIND (not both); needs FOF; DesLinkNgb = smallest subhalo
#SUBFIND_ADDIO_NUMOVERDEN=1         # for M200,R200-type properties, compute values within in this number of different overdensities (default=1=)
#SUBFIND_ADDIO_VELDISP              # add the mass-weighted 1D velocity dispersions to properties computed in parent group[s], within the chosen overdensities
#SUBFIND_ADDIO_BARYONS              # add gas mass, mass-weighted temperature, and x-ray luminosity (assuming ionized primoridal gas), and stellar masses, to properties computed in parent group[s], within the chosen overdensities
## ----------------------------------------------------------------------------------------------------
#SUBFIND_REMOVE_GAS_STRUCTURES      # delete (do not save) any structures which are entirely gas (or have fewer than target number of elements which are non-gas, with the rest in gas)
#SUBFIND_SAVE_PARTICLEDATA          # save all particle positions,velocity,type,mass in subhalo file (in addition to IDs: this is highly redundant with snapshots, so makes subhalo info more like a snapshot)
####################################################################################################



####################################################################################################
# ----------------- Galaxy formation & Galactic Star formation
####################################################################################################
## ---------------------------------------------------------------------------------------------------
#GALSF                           # top-level switch for galactic star formation model: enables SF, stellar ages, generations, etc. [cite Springel+Hernquist 2003, MNRAS, 339, 289]
## ----------------------------------------------------------------------------------------------------
# --- star formation law/particle spawning (additional options: otherwise all star particles will reflect IMF-averaged populations and form strictly based on a density criterion) ---- #
## ----------------------------------------------------------------------------------------------------
#GALSF_SFR_CRITERION=(0+1+2)     # mix-and-match SF criteria with a bitflag: 0=density threshold, 1=virial criterion, 2=convergent flow, 4=local extremum, 8=no sink in kernel, 16=not falling into sink, 32=hill (tidal) criterion, 64=Jeans criterion, 128=converging flow along all principle axes, 256=self-shielding/molecular, 512=multi-free-fall (smooth dependence on virial), 1024=adds a 'catch' which weakens some kinematic criteria when forces become strongly non-Newtonian (when approach minimum force-softening), 2048=uses time-averaged virial criterion
#GALSF_SFR_VIRIAL_SCALING=2      # instead of a threshold, implements a semi-continuous SF efficiency as a function of alpha_vir. set 0=step function above 1 to 0; 1=Padoan 2012 prescription; 2=multi-free-fall model, as in e.g. Federrath+Klessen 2012/2013 ApJ 761,156; 763,51 (similar to that implemented in e.g. Kretschmer+Teyssier 2020), based on the analytic models in Hopkins MNRAS 2013, 430 1653, with correct virial parameter
#GALSF_SFR_IMF_VARIATION         # determines the stellar IMF for each particle from the Guszejnov/Hopkins/Hennebelle/Chabrier/Padoan theory. Cite Guszejnov, Hopkins, & Ma 2017, MNRAS, 472, 2107
#GALSF_SFR_IMF_SAMPLING          # discretely sample the IMF: simplified model with quantized number of massive stars. Cite Kung-Yi Su, Hopkins, et al., Hayward, et al., 2017, "Discrete Effects in Stellar Feedback: Individual Supernovae, Hypernovae, and IMF Sampling in Dwarf Galaxies". 
#GALSF_SFR_IMF_SAMPLING_DISTRIBUTE_SF=(2.0) # spread formation of a sampled particle's O stars over this multiple of the parent gas free-fall time; requires GALSF_SFR_IMF_SAMPLING. Developed by PFH. Cite Su et al., arXiv:1712.02795, for the underlying IMF sampling.
#GALSF_GENERATIONS=1             # the number of star particles a gas particle may spawn (defaults to 1, set otherwise if desired)
## ----------------------------------------------------------------------------------------------------------------------------
# ---- sub-grid models (for large-volume simulations or modest/low resolution galaxy simulations) -----------------------------
# -------- the SUBGRID_WINDS models are variations of the Springel & Hernquist 2005 sub-grid models for the ISM, star formation, and winds.
# -------- Volker has granted permissions for their use, provided users properly cite the sources for the relevant models and scalings (described below)
#GALSF_EFFECTIVE_EQS            # Springel-Hernquist 'effective equation of state' model for the ISM and star formation [cite Springel & Hernquist, MNRAS, 2003, 339, 289]
#GALSF_SUBGRID_WINDS            # sub-grid winds ('kicks' as in Oppenheimer+Dave,Springel+Hernquist,Boothe+Schaye,etc): enable this top-level switch for basic functionality; currently requires GALSF_EFFECTIVE_EQS, whose supernova energy sets the wind energy [cite Springel & Hernquist, MNRAS, 2003, 339, 289]
#GALSF_SUBGRID_WIND_SCALING=0   # set wind velocity scaling: 0 (default)=constant v [and mass-loading]; 1=velocity scales with halo mass (cite Oppenheimer & Dave, 2006, MNRAS, 373, 1265), requires FOF modules; 2=scale with local DM dispersion as Vogelsberger 13 (cite Zhu & Li, ApJ, 2016, 831, 52)
#GALSF_WINDS_ORIENTATION=0      # directs wind orientation [0=isotropic/random, 1=polar, 2=along density gradient]
#GALSF_FB_TURNOFF_COOLING       # turn off cooling for SNe-heated particles (as Stinson+ 2006 GASOLINE model, cite it); requires GALSF_FB_THERMAL
## ----------------------------------------------------------------------------------------------------------------------------
# ---- explicit thermal/kinetic stellar models: i.e. models which track individual 'events' (SNe, stellar mass loss, etc) and inject energy/mass/metals/momentum directly from star particles into neighboring gas
# -------- these modules explicitly evolve individual stars+stellar populations. Event rates (SNe rates, mass-loss rates) and associated yields, etc, are all specified in 'stellar_evolution.c'. the code will then handle the actual injection and events.
# -------- users are encouraged to explore their own stellar evolution models and include various types of feedback (e.g. SNe, stellar mass-loss, NS mergers, etc)
#GALSF_FB_MECHANICAL            # explicit algorithm including thermal+kinetic/momentum terms from Hopkins+ 2018 (MNRAS, 477, 1578): manifestly conservative+isotropic, and accounts properly for un-resolved PdV work+cooling during blastwave expansion. cite Hopkins et al. 2018, MNRAS, 477, 1578, and Hopkins+ 2014 (MNRAS 445, 581)
#GALSF_FB_MECHANICAL_SNE_SPAWN              # FIRE Type-4 supernovae spawn half their ejecta in equal-mass antipodal pairs and couple the other half mechanically. Typical cells target 0.5 Msun. An isolated Ia launches two 0.35 Msun cells. Ambient and kinetic retirement checks default on for Type-4 ejecta. Use FIRE stellar evolution, mechanical feedback and sink wind spawning (e.g., FIRE_PHYSICS_DEFAULTS=3 with FIRE_BHS).
#GALSF_FB_THERMAL               # simple 'pure thermal energy dump' feedback: mass, metals, and thermal energy are injected locally in simple kernel-weighted fashion around young stars. tends to severely over-cool owing to lack of mechanical/kinetic treatment at finite resolution (better algorithm is mechanical)
#GALSF_RESOLVEDISM                 # single stars: each Type-4 particle that is one IMF-sampled star carries a compact record (drawn mass, birth metallicity; with GALSF_RESOLVEDISM_STELLAR_TABLES also its birth density) that follows it through domain exchange, restart files and snapshots. Needs GALSF; with self-gravity it switches on ADAPTIVE_GRAVSOFT_FORGAS. With GALSF_RESOLVEDISM_STELLAR_TABLES and a radiation solver each star shines with the tables' band luminosities at its drawn mass, birth metallicity and age, from the start of its main sequence to its death (OPTICAL_NIR, NUV, PHOTOELECTRIC, LYMAN_WERNER and the ionising bands; each ionising bin carries the table's photon rate at the bin's mean photon energy, the one table rate above 54.4 eV split between the two upper bins as their band energies over their mean photon energies; no direct infrared; X-ray and FIRE bands are refused); a Type-4 particle without a record is no source. With GALSF_RESOLVEDISM_STELLAR_TABLES and GALSF_FB_MECHANICAL the deaths of single stars are timed by the tables: a star dies at its first step past pre-main-sequence time + table lifetime (drawn mass, birth metallicity), as a supernova or, if the table remnant is a white dwarf, an AGB death; the death is recorded (record field and integer snapshot dataset SingleStarEventBits: 1 supernova, 2 white dwarf, 3 past death in the initial conditions: no event) and written to single_star_events.txt; a supernova gives the table ejecta of the star's mass (total metals, and He, C, N, O, Ne, Mg, Si, S, Ca, Fe where those slots exist) and 1e51 erg (none for failed supernovae and direct collapse) to the gas cells inside the star's kernel, weights mass x kernel, all energy as heat and no radial momentum (the ejecta carry the star's velocity), and leaves what the table gives as remnant (a difference stops the run); one that deposits nothing stays pending, is counted and shown as kind 4; an AGB death gives the table ejecta at 30 km/s: mass and balanced momentum, the kinetic energy a cell does not gain as heat; only Type-4 particles with a record are feedback sources (no other Type 4, and not Types 2 and 3 of a non-cosmological run); the steps of the stars are not limited by their death times.
#GALSF_RESOLVEDISM_WINDS           # winds of single stars of 8 Msun and up (with GALSF_FB_MECHANICAL and GALSF_RESOLVEDISM_STELLAR_TABLES): on each of its steps a star returns the table's cumulative wind less what it has returned, at the table's wind speed, with balanced momentum dM v and the rest of 1/2 dM v^2 as heat; composition = the table's wind since the last delivery. Switches on GALSF_RESOLVEDISM_TABLES_PHASE_MATCHED_LOOKUP. Snapshot datasets SingleStarBirthMass, SingleStarLastWindLogAge
#GALSF_RESOLVEDISM_TYPE_IA         # Type Ia supernovae of the white dwarfs of single stars (with GALSF_FB_MECHANICAL and GALSF_RESOLVEDISM_STELLAR_TABLES): probability per step from a 1/t delay-time distribution from 40 Myr on, 1.664e-3 per Msun formed; 1e51 erg as heat, nothing remains. An event is the ejecta of the table: the white dwarf plus, for the rest of their mass, gas of its kernel that turns into ejecta in place. Not yet with GALSF_ISMDUSTCHEM_MODEL
#GALSF_RESOLVEDISM_SN_ENERGY_FROM_TABLES # with the supernovae of single stars: the energy of each class (electron capture, core collapse, failed, pulsational pair instability, pair instability, direct collapse) from the attributes of the stellar-table file in place of 1e51 erg (0 for failed and direct collapse); thermal as the default
#GALSF_RESOLVEDISM_SAMPLE_IMF      # single stars from the IMF at star formation (implies GALSF_RESOLVEDISM): a forming cell draws a mass from the mass-weighted Kroupa IMF and forms a star with probability m_cell/M_drawn (an event of expected mass above the lower IMF end is split so every formed star follows the number IMF); the star is spawned with zero mass and collects its drawn mass from the gas around it. Draws keyed by particle identity (independent of the rank count). Params IMFSampleMinMass (lower IMF end, default 0.08 Msun), IMFSampleMaxMass (upper IMF end, default 350 Msun; start-up stops unless 0.08 <= min < max, and with the stellar tables max <= their largest mass), SingleStarsRNGRealisation
#GALSF_RESOLVEDISM_SF_CRITERION # with GALSF_RESOLVEDISM_SAMPLE_IMF: the star-formation criterion for single stars (its own switch; not with GALSF_SFR_CRITERION, so no sink or FIRE criterion runs and no sink macro is defined): density threshold, Jeans mass below FacSfThreshMJ x DesNumNgb x cell mass (sound speed from the gas pressure), rate m/t_sf; after a draw the parent cell and the cells a star took gas from form no star by this criterion for SFCooldownFreeFallFraction x their free-fall time, from their next star-formation step on (a cell above nHcutoffSF of GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF forms anyway) 
#GALSF_RESOLVEDISM_SF_CONVERGING_FLOW_ONLY # with the single-star criterion (GALSF_RESOLVEDISM_SF_CRITERION): no star formation in a cell with a zero or positive velocity divergence
#GALSF_RESOLVEDISM_SF_INSTANT_CUTOFF # with the single-star criterion (GALSF_RESOLVEDISM_SF_CRITERION): an eligible cell above the hydrogen density nHcutoffSF [cm^-3] (parameter) goes to star formation in its step whatever the Jeans test, the rate and a running cool-down say: with X = m pfac and M0 the first mass-weighted draw, X/M0 < 2 gives one star drawn by number, else the sub-event split of X from a fresh draw [in development (developer: Ulrich Steinwandel, GitHub Ulli1991); please contact the developer before using it]
#INPUT_READ_STELLA_STARS           # with GALSF_RESOLVEDISM: a fresh start reads single stars from the initial conditions (Type 4 with SingleStarDrawnMass > 0, their SingleStarBirthMetallicity and StellarFormationTime, and SingleStarEventBits if present); a star missing one of these stops the run
#GALSF_RESOLVEDISM_STELLAR_TABLES   # single-star stellar evolution tables from stella-tables (lifetimes, remnants, ejecta and yields, wind speeds and cumulative winds, band luminosities and ionising photon rates, on a grid of initial mass, metallicity and age); installed outside the code with scripts/get_stella_tables.sh (a pinned stella-tables commit by default), never fetched at run time; required parameter StellarTablesFile names the main table (the wind table is read from the same directory); the content hashes of both are checked at start-up and a mismatch stops the run; rank 0 reads, each node shares one copy, and kernels read a device copy (All.StellarTablesDev; the flag changes the restart-file layout). Lookups only: nothing in the run uses them without the single-star options built on it
#GALSF_RESOLVEDISM_RADPRESSURE     # with GALSF_RESOLVEDISM_STELLAR_TABLES: radiation pressure on dust of single stars (at least 2 Msun, from the start of the main sequence to death); each star absorbs its table light (FUV 6-13.6, NUV 3.4-6, optical 0.4-3.4 eV) in the column of its kernel, N_H = rho h, with dust cross-sections 2.0, 1.3, 0.5e-21 cm^2 per H times the dust-to-gas ratio (the star's metallicity over solar, at most 10), and hands L_abs dt/c (1 + tau_IR) to the gas in its kernel, tau_IR = 5 cm^2/g x DGR x rho h (trapped infrared); kernel-weighted by mass, the kicks sum to zero momentum. Refused with GALSF_FB_FIRE_RT_LOCALRP and with the M1 radiation force
#GALSF_RESOLVEDISM_TABLES_PHASE_MATCHED_LOOKUP # with GALSF_RESOLVEDISM_STELLAR_TABLES: age lookups of wind speed, surface abundances and cumulative wind read each grid star at the same fraction of its own lifetime as the star, so all four corners of a (mass, metallicity) cell reach death together; default: every grid star at the star's own age, clamped at the corner's lifetime
#GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION # with GALSF_RESOLVEDISM and GALSF_RESOLVEDISM_STELLAR_TABLES: Stromgren fronts of single stars per direction. Each star of at least 8 Msun, from the end of its pre-main sequence (and of its onset delay) to its death, splits its table photon rate over 12 HEALPix directions; in each the front lies where the recombinations of the cells (case B, 1e4 K), summed outward, use up the direction's share. The search sphere grows until every direction is used up, at most to PhotoionMaxSearchRadius (physical kpc in every unit system and at every redshift, default 0.05). The bill of a cell is alpha_B X_H^2 rho m / m_p^2 with the constant hydrogen fraction, hydrogen fully ionised, no helium electrons. Every star solves on every step after Time 0; of two unfinished stars with overlapping search spheres the one with the larger ID waits. A direction marks at least one cell, also if that cell costs more than its share of the photons; the cells inside the fronts are marked as ionised until the next step (snapshot field Photoionized, log HIIheating.txt) and can be given a largest timestep, PhotoionMaxTimestep (yr, default 0: no limit); HIIRegion_fLum_Coupled (default 1) scales the photon rates, 0 switches the solve off. The marks do not act on the gas yet: no heating, no chemistry, no effect on star formation. PhotoionMaxSearchRadius must be positive. The flag adds members to the gas cells and the global parameters: the restart-file layout changes with it
#GALSF_FB_FIRE_AGE_TRACERS=16   # model for arbitrary tracers of different age-bins of stellar yields (number here = number of log-spaced bins), which can be re-convolved in post-processing. developed by A. Emerick, paper in prep by A. Wetzel, meantime cite arXiv:2203.00040
## ----------------------------------------------------------------------------------------------------
# ----- FIRE simulation modules for mechanical+radiative FB with full evolution+yield tracks (Hopkins et al. 2014, Hopkins et al., 2017a, arXiv:1702.06148 and 2203.00040) ------ ##
# -------- Use of these modules as part of the public code is now allowed with appropriate citations to the specific methods papers above. These should be referred to as using the methods "from the FIRE public code (as in citations)", not as FIRE collaboration papers or FIRE simulations. FIRE simulations/papers follow FIRE collaboration guidelines, and you should reach out to members of the collaboration if you wish to write FIRE papers or use still in-development FIRE codes/outputs/etc.
#FIRE_PHYSICS_DEFAULTS=3        # enable standard set of FIRE physics packages (number=fire version). note use policy above. convenience flags for MHD (FIRE_MHD), BHs (FIRE_BHS), and CRs (FIRE_CRS=X, where X=-2 is toy-model sub-grid LEBRON-approximation CRs; -1=single-bin CRs (defaults to constant scattering rate); 0=full-spectrum p+e, constant (power-law) scattering rate; 1=full-spectrum p+e, variable scattering rate 2509.07104; 2=full-spectrum 10-species treatment)
# FIRE_MHD uses resolved-scale saturation limits for Spitzer conduction and Braginskii viscosity.
#FIRE_SUPERLAGRANGIAN_JEANS_REFINEMENT=(100.) # super-lagrangian refinement based on jeans mass or other criteria. this is a generic flag to be used for high-resolution massive-galaxy simulations using hyper-refinement to achieve 'standard' high-resolution FIRE quality in galaxies, without trillion-particle loads The value is required: the minimum cell mass, in solar masses, the refinement may go down to (it stops a galaxy simulation refining to absurdly small, unrunnable masses). The right value is entirely problem-dependent; it must lie somewhat below the median initial gas-cell mass.
#GALSF_FB_FIRE_RT_HIIHEATING    # enable the generic stochastic HII-region model when HII regions are not extremely well-resolved, ionize and heat to local equilibrium temperature in immediate vicinity of O-stars probabilistically so they can be semi-resolved in a statistical sense. cite FIRE methods papers. do not use if enabling FIRE defaults flags OR any explicit RHD modules of your own (FIRE modules will work with any other RHD modules/bands where they are enabled)
#GALSF_FB_FIRE_RT_LONGRANGE     # enables LEBRON radiative transport with continuous acceleration from starlight (uses luminosity tree) to propagate approximate RT, also enables simple uv/euv/nuv/optical/nir/fir band set, for photo-ionization, photo-electric, and dust radiation heating. do not use if enabling FIRE defaults flags OR any explicit RHD modules of your own (FIRE modules will work with any other RHD modules/bands where they are enabled)
#GALSF_FB_FIRE_RT_LOCALRP       # enables local radiation pressure coupling to gas - account for local multiple-scattering and isotropic local absorption, assuming unresolved local-source approximation, designed to be used when those are not treated explicitly (i.e. if and only if an RHD module like LEBRON is used, as opposed to M1 or some other RHD module. do not use if enabling FIRE defaults flags OR any explicit RHD modules of your own (FIRE modules will work with any other RHD modules/bands where they are enabled)
############################################################################################################################



############################################################################################################################
## ----------------------------------------------------------------------------------------------------
# --------------- Star+Planet+Compact Object Formation (Sink Particle + Explicit/Keplerian N-Body Dynamics)
# -------------------- (unlike GALSF options, these sinks are individual accretors, not populations). Much in common with sink particle modules below.
# -------------------- Most of the 'core' modules here are now public. Some specific stellar evolution tracks and modifications to the public modules made for the STARFORGE project remain in development: please contact their developers before using them, and please contact Mike Grudic or Stella Offner or Claude-Andre Faucher-Giguere or Phil Hopkins if you wish to run simulations as part of the STARFORGE project/suite/collaboration
## ----------------------------------------------------------------------------------------------------
#SINGLE_STAR_SINK_DYNAMICS      # top-level switch to enable any other modules in this section
## ----------------------------------------------------------------------------------------------------
# ----- time integration, regularization, and explicit small-N-body dynamical treatments (for e.g. hard binaries, etc)
## ----------------------------------------------------------------------------------------------------
#SINGLE_STAR_TIMESTEPPING=1     # use additional timestep criteria to ensure resolved binaries/multiples dont dissolve in close encounters. 0=most conservative. 1=super-timestep hard binaries by operator-splitting the binary orbit. 2=more aggressive super-timestep. cite Grudic et al., arXiv:2010.11254, for the methods here.
#HERMITE_INTEGRATION=32         # Instead of the usual 2nd order DKD Leapfrog timestep, do 4th order Hermite integration for particles matching the bitflag. Allows longer timesteps and higher accuracy collisional dynamics. cite Grudic et al., arXiv:2010.11254, for the methods here. Not supported with SELFGRAVITY_OFF/RT_SELFGRAVITY_OFF plus an analytic force that needs jerk handling or is added outside the gravity routine (e.g. the shearing-box Coriolis force).
#SINGLE_STAR_RT_DEFAULTS        # the RT transport settings the STARFORGE radiative modules share (M1 solver, comoving frame, reduced speed of light, sink photon injection), without the radiative-feedback band set. SINGLE_STAR_FB_RAD switches this on for you.
## ----------------------------------------------------------------------------------------------------
# ----- sink creation and accretion/growth/merger modules
## ----------------------------------------------------------------------------------------------------
#SINGLE_STAR_SINK_FORMATION=(0+1+2+4+8+16+32+64) # form new sinks on the fly, criteria from bitflag: 0=density threshold, 1=virial criterion, 2=convergent flow, 4=local extremum, 8=no sink in kernel, 16=not falling into sink, 32=hill (tidal) criterion, 64=Jeans criterion, 128=converging flow along all principle axes, 256=self-shielding/molecular, 512=multi-free-fall (smooth dependence on virial). cite Grudic et al., arXiv:2010.11254, for the methods here.
#SINGLE_STAR_ACCRETION=7        # sink accretion [details in BH info below]: 0-10: use SINK_GRAVACCRETION=X, 11: SINK_GRAVCAPTURE_GAS, 12: SINK_GRAVCAPTURE_GAS modified with Bate-style FIXEDSINKRADIUS.  cite Grudic et al., arXiv:2010.11254, for the methods here.
## ----------------------------------------------------------------------------------------------------
# ----- star (+planet) formation-specific modules (feedback, jets, radiation, protostellar evolution, etc)
## ----------------------------------------------------------------------------------------------------
#SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION=1 # sinks are assumed to be proto-stars and follow protostellar evolution tracks as they accrete to evolve radii+luminosities, determines proto-stellar feedback properties. 1=simple model [PFH], 2=fancy model [DG+MG]. Cite Grudic et al., arXiv:2010.11254, for the methods here.
#SINGLE_STAR_FB_JETS            # kinematic jets from sinks: outflow rate+velocity set by Sink_accreted_fraction+Sink_outflow_velocity. for now cite Angles-Alcazar et al., 2017, MNRAS, 464, 2840 (for algorithm, developed for sink particle jets), though now using SPAWN algorithm developed by KY Su. cite Su et al, arXiv:2102.02206, and Grudic et al., arXiv:2010.11254, for the methods here.
#SINGLE_STAR_FB_WINDS=0+1+2     # enable continuous main-sequence mechanical feedback from single stellar sources accounting for OB/AGB/WR winds. with STARFORGE parent flag[s] enabled, this will following STARFORGE methods (Grudic+ arXiv:2010.11254). Otherwise, this will follow a simpler Castor, Abbot, & Klein scaling, for type=4 particles representing single stars, using the standard GALSF_FB_MECHNICAL algorithms in code, for which you should cite Hopkins et al. 2018MNRAS.477.1578H. With STARFORGE model enabled, the numerical value encodes a bitflag toggling use of the Vink 2001 mass loss prescription (&1) and Eddington-limit floor by Sabhahit et al. arXiv:2205.09125 (&2)
#SINGLE_STAR_FB_SNE             # enable supernovae from single stellar sources at end of main-sequence lifetime. with STARFORGE flag[s] enabled this will use particle spawning in shells following STARFORGE methods (Grudic+ arXiv:2010.11254). Otherwise, this will act uniformly and in a single timestep at the end of the stellar main-sequence lifetime for type=4 particles representing single stars, using the standard GALSF_FB_MECHNICAL algorithms in code, for which you should cite Hopkins et al. 2018MNRAS.477.1578H
#SINGLE_STAR_FB_RAD             # enable radiative feedback from stars, hooking into the standard radiation hydrodynamics algorithms. you need to determine how the effective temperatures of the stars scale, which will be used to determine their input fluxes into the different explicitly-evolved bands.
#EOS_SUBSTELLAR_ISM             # allows for the local equation of state polytropic index to vary between 7/5 and 5/3 and outside this range following the detailed fit from Vaidya et al. A&A 580, A110 (2015) for n_H ~ 10^7, which accounts for collisional dissociation at 2000K and ionization at 10^4K, and take the fmol-weighted average with 5./3 at the end to interpolate between atomic/not self-shielding and molecular/self-shielding. Gamma should technically really come from calculating the species number-weighted specific heats, but fmol is very approximate so this should be OK. See the code and uncomment the noted lines in EOS.c if you want to use the exact version from Vaidya+15, which rolls the heat of ionization into the EOS. cite Grudic+ arXiv:2010.11254
#EOS_GMC_BAROTROPIC             # Barotropic EOS calibratied to Masunaga & Inutsuka 2000; useful for test problems in small-scale star formation such as cloud collapse, jet launching. See Federrath et al. 2014ApJ...790..128F. Can also set to a numerical value =1 to instead use EOS used in Bate Bonnell & Bromm 2003
## ----------------------------------------------------------------------------------------------------
# ----- optional and de-bugging modules (intended for specific behaviors)
## ----------------------------------------------------------------------------------------------------
#SINK_RETURN_ANGMOM_TO_GAS      # BH/sink particles return accreted angular momentum to surrounding gas (following Hubber+13) to represent AM transfer (loss in accreting material)
#SINK_RETURN_BFLUX              # (experimental) sinks carry the magnetic flux of the gas they accrete and return it to the surrounding gas over the depletion time of their accretion reservoir (at most 10% per step). Requires MAGNETIC and SINK_ALPHADISK_ACCRETION.
#SINGLE_STAR_FIND_BINARIES      # manually enable identification of close binaries (normally enabled automatically if actually used for e.g. hermite timestepping). cite Grudic et al. arXiv:2010.11254
#SINGLE_STAR_FB_LOCAL_RP        # approximate local radiation pressure from single-star sources, using the same LEBRON-type approximation as in FIRE - useage follows the FIRE collaboration policies
#SINGLE_STAR_FB_RT_HEATING      # proto-stellar heating: luminosity determined by SinkRadiativeEfficiency (typical ~5e-7). This particular module used without radiation-hydrodynamics uses FIRE modules, so citations follow those. But by enabling explicit radiation-hydrodynamics, this is not needed, and the user can treat full radiative feedback in the public code.
############################################################################################################################



####################################################################################################
# ---------------- sink particles (Sink-Particles with Accretion and Feedback: Black Holes, Stars, Planets, etc.)
####################################################################################################
#SINK_PARTICLES                   # top-level switch to enable sink particle modules
## ----------------------------------------------------------------------------------------------------
# ----- seeding / BH-particle spawning
## ----------------------------------------------------------------------------------------------------
#SINK_SEED_FROM_FOF=0             # use FOF on-the-fly to seed BHs in massive FOF halos; =0 uses DM groups, =1 uses stellar [type=4] groups; requires FOF with linking type including relevant particles (cite Angles-Alcazar et al., MNRAS, 2017, arXiv:1707.03832)
#SINK_SEED_FROM_LOCALGAS          # BHs seeded on-the-fly from dense, low-metallicity gas (no FOF), like star formation; criteria define-able in modular fashion in sfr_eff.c (function return_probability_of_this_forming_sink_from_seed_model). cite Grudic et al. (arXiv:1612.05635) and Lamberts et al. (MNRAS, 2016, 463, L31). Requires GALSF and METALS
#SINK_INCREASE_DYNAMIC_MASS=100   # increase the particle dynamical mass by this factor at the time of BH seeding
## ----------------------------------------------------------------------------------------------------
# ----- dynamics (when BH mass is not >> other particle masses, it will artificially get kicked and not sink via dynamical friction; these 're-anchor' the BH for low-res sims)
## ----------------------------------------------------------------------------------------------------
#SINK_DYNFRICTION_FROMTREE        # compute dynamical friction forces on BH following the discrete DF estimator in Linhao Ma et al., arXiv:2101.02727 and arXiv:2208.12275. This is a more flexible, general, and less noisy and more accurate version of the traditional Chandrasekhar dynamical friction formula. Cite L Ma et al. 2021 and 2022 if used, and contact author L. Ma for applications as testing is still ongoing.
#SINK_REPOSITION_ON_POTMIN        # reposition sink particle on potential minimum. moves smoothly with damped velocity to most-bound particle in kernel. Cite Wellons et al. arXiv:2203.06201
## ----------------------------------------------------------------------------------------------------
# ----- accretion models (modules for gas or other particle accretion)
## ----------------------------------------------------------------------------------------------------
#SINK_SWALLOWGAS                  # 'top-level switch' for accretion (should always be enabled if accretion is on). enables BH to actually eliminate gas particles and take their mass.
#SINK_ALPHADISK_ACCRETION=(10)    # gas accreted goes into a 'virtual' alpha-disk (mass reservoir), which then accretes onto the BH at the viscous rate (determining luminosity, etc). cite GIZMO methods. should be set to a value, which limits the maximum mass of the reservoir to that multiple of the central sink mass
#SINK_SUBGRIDBHVARIABILITY        # model variability below resolved dynamical time for BH (convolve accretion rate with a uniform power spectrum of fluctuations on timescales below the minimum resolved dynamical time). cite Hopkins & Quataert 2011, MNRAS, 415, 1027. Requires GALSF.
#SINK_GRAVCAPTURE_NONGAS          # accretion determined only by resolved gravitational capture by the BH, for non-gas particles (can be enabled with other accretion models for gas). cite Hopkins et al., 2016, MNRAS, 458, 816
## ----
#SINK_GRAVCAPTURE_GAS             # accretion determined only by resolved gravitational capture by the BH (for gas particles). cite Hopkins et al., 2016, MNRAS, 458, 816
#SINK_GRAVACCRETION=1             # family of gravitational/torque/angular-momentum-driven accretion models from Hopkins & Quataert (2011): cite Hopkins & Quataert 2011, MNRAS, 415, 1027 and Angles-Alcazar et al. 2017, MNRAS, 464, 2840. see `notes_blackholes` for details:
#                                 # [=0] evaluate at density kernel radius, [=1] evaluate at fixed physical radius, [=2] fixed efficiency per FF time at physical radius, [=3] gravito-turbulent scaling, [=4] fixed per FF at BH radius of influence, [=5] hybrid scaling (switch to Bondi if circularization radius small),
#                                 # [=6] modified bondi-hoyle/fixed accretion in sonic point for rho~r^-1 profile, [=7] shu+pressure+turbulence solution for isothermal sphere (self-similar isothermal sphere solution with these terms), [=8] hubber+13 estimator of local inflow (limited by 'external alpha-disk' and 'internal bondi' estimates)
#                                 # [=9] pure Bondi-Hoyle (ignore cooling/angular momentum), [=10] pure Bondi (dont use gas velocity with sound speed), [=11] variable-alpha tweak (Booth & Schaye 2009; requires GALSF)
#SINK_GRAVACCRETION_STELLARFBCORR # account for additional acceleration-dependent retention from stellar FB in Mdot. cite Hopkins et al., arXiv:2103.10444, for both the analytic derivation of these scalings and the numerical methods/implementation.
## ----------------------------------------------------------------------------------------------------
# ----- feedback models/options
## ----------------------------------------------------------------------------------------------------
#SINK_FB_COLLIMATED               # BH feedback is narrowly collimated along the axis defined by the angular momentum accreted thus far in the simulation. Cite Su et al. arXiv:2102.02206
#SINK_THERMALFEEDBACK             # thermal (pure thermal energy injection around BH particle, proportional to BH accretion rate). constant fraction of luminosity coupled in kernel around BH. cite Springel, Di Matteo, and Hernquist, 2005, MNRAS, 361, 776
#SINK_WIND_KICK=1                 # mechanical (wind from accretion disk/BH with specified mass/momentum/energy-loading relative to accretion rate). gas in kernel given stochastic 'kicks' at fixed velocity. (>0=isotropic, <0=collimated, absolute value sets momentum-loading in L/c units). cite Angles-Alcazar et al., 2017, MNRAS, 464, 2840
#SINK_WIND_SPAWN=2                # mechanical (wind from accretion disk/BH with specified mass/momentum/energy-loading relative to accretion rate). spawn virtual 'wind' particles to carry BH winds out. value=min number spawned per spawn-step. Cite Torrey et al 2020MNRAS.497.5292T, Su et al., arXiv:2102.02206, and Grudic et al. arXiv:2010.11254 for use and numerical methods and tests
#SINK_COSMIC_RAYS                 # cosmic ray: explicitly inject and transport CRs from BH. set injection energy efficiency. injected alongside mechanical energy (params file sets ratios of energy in different mechanisms). these currently build on the architecture of the SINK_WIND modules, one of those must be enabled, along with the usual cosmic-ray physics set of modules for CR transport. the same restrictions apply to this as CR modules. developed by P. Hopkins
#SINK_CR_INJECTION_AT_TERMINATION=(0.25) # with SINK_WIND_SPAWN and SINK_COSMIC_RAYS, store a spawned cell's CR energy until its speed falls below this fraction of the reference outflow speed or it loses its spawned-cell ID, approximating injection at its termination shock. Developed by Kung-Yi Su; cite Su et al., arXiv:2502.00927.
# --- radiative: [LEBRON] these currently are built on the architecture of the FIRE stellar FB modules, and require some of those be active. their use therefore follows FIRE policies (see details above). however, if explicit-radiation-hydrodynamics is enabled, users can achieve this functionality entirely in the public code, with appropriate hooks in the cooling functions
#SINK_COMPTON_HEATING             # enable Compton heating/cooling from BHs in cooling function (needs SINK_PHOTONMOMENTUM). cite Hopkins et al., 2016, MNRAS, 458, 816
#SINK_HII_HEATING                 # photo-ionization feedback from BH (needs GALSF_FB_FIRE_RT_HIIHEATING). cite Hopkins et al., arXiv:1702.06148
#SINK_PHOTONMOMENTUM              # continuous long-range IR radiation pressure acceleration from BH (needs GALSF_FB_FIRE_RT_LONGRANGE). cite Hopkins et al., arXiv:1702.06148
## ----------------------------------------------------------------------------------------------------
# ----- output options
## ----------------------------------------------------------------------------------------------------
#SINK_OUTPUT_MOREINFO             # output additional info to "sink_details" on timestep-level, following Angles-Alcazar et al. 2017, MNRAS 472, 109 (use caution: files can get very large if many BHs exist)
#SINK_CALC_DISTANCES              # calculate distances for all particles to closest BH for, e.g., refinement, external potentials, etc. cite Garrison-Kimmel et al., MNRAS, 2017, 471, 1709
####################################################################################################



####################################################################################################
# ---- Radiative Cooling & Thermo-Chemistry
# ------ Modules designed to follow radiative cooling in optically thin/thick limits, with ionized/atomic/molecular gas-phase chemistry.
# ------  These are generally designed to be applicable at densities << 1e-6 g/cm^3, or nH << 10^18 atoms/cm^3 -- i.e. densities from
# ------  low-density inter-galactic medium through proto-planetary/stellar disks, but not planetary or stellar interiors (for those, other modules are more appropriate).
# ------  Proper citations are below and in User Guide; all users should cite Hopkins et al. 2017 (arXiv:1702.06148), where Appendix B details the cooling physics
####################################################################################################
## ----------------------------------------------------------------------------------------------------
#COOLING                        # top-level switch to enable radiative cooling and heating. if nothing else enabled, uses Hopkins et al. arXiv:1702.06148 cooling physics. if GALSF, also external UV background read from file "TREECOOL" (included in the cooling folder; be sure to cite its source as well, given in the TREECOOL file)
#METALS                         # top-level switch to enable tracking metallicities / different heavy elements (with multiple species optional) for gas and stars [must be included in ICs or injected via dynamical feedback; needed for some routines]
#COOL_DISK_BETA                 # simple 'beta-cooling' for protoplanetary-disk problems: relax gas internal energy to a constant irradiation floor on t_cool=beta/Omega (params BetaCool_Beta, BetaCool_Tirr). mutually exclusive with COOLING
## ----------------------------------------------------------------------------------------------------
# ---- additional cooling physics options within the default COOLING (Hopkins et al. 2017) module
## ----------------------------------------------------------------------------------------------------
#COOL_METAL_LINES_BY_SPECIES    # use full multi-species-dependent cooling tables ( http://www.tapir.caltech.edu/~phopkins/public/spcool_tables.tgz, or the GitHub site); requires METALS on; cite Wiersma et al. 2009 (MNRAS, 393, 99) in addition to Hopkins et al. 2017 (arXiv:1702.06148)
#COOL_LOW_TEMPERATURES          # allow fine-structure and molecular cooling to ~10 K; account for optical thickness and line-trapping effects with proper opacities [requires METALS]. attempts to interpolate between optically-thin and optically-thick cooling limits even if explicit rad-hydro not enabled. Cite Hopkins et al. arXiv:1702.06148
#COOL_MOLECFRAC=6               # track molecular H2 fractions for use in COOL_LOW_TEMPERATURES and thermochemistry using different estimators: (1) simplest, fit to density+temperature from Glover+Clark 2012; (2) Krumholz+Gnedin 2010 fit vs. column+metallicity; (3) Gnedin+Draine 2014 fit vs column+metallicity+MW radiation field; (4) Krumholz, McKee, & Tumlinson 2009 local equilibrium cloud model vs column, metallicity, incident FUV; (5) explicit local equilibrium H2 fraction explicitly tracking rates, metals, clumping, shielding, UV [cite Hopkins et al. 2023MNRAS.519.3154H]; (6) explicit non-equilibrium integration of rates in level 5 [cite Hopkins et al. 2023MNRAS.519.3154H]
## ----------------------------------------------------------------------------------------------------
# ---- GRACKLE: alternative chemical network using external libraries for solving thermochemistry+cooling. These treat molecular hydrogen, in particular, in more detail than our default networks, and are more accurate for 'primordial' (e.g. 1st-star) gas. But they have less-accurate treatment of
# ----            effects such as dust-gas coupling and radiative feedback (Compton and photo-electric and local ionization heating) and high-optical-depth effects, so are usually less accurate for low-redshift, metal-rich star formation or planet formation simulations.
## ----------------------------------------------------------------------------------------------------
#COOL_GRACKLE                   # enable Grackle: cooling+chemistry package (requires COOLING above, and Grackle 3 or later built with its CMake build, found through GRACKLE_PATH or pkg-config; https://grackle.readthedocs.org/en/latest ); see Grackle code for their required citations
#COOL_GRACKLE_CHEMISTRY=1       # choose Grackle cooling chemistry: (0)=tabular, (1)=Atomic, (2)=(1)+H2+H2I+H2II, (3)=(2)+DI+DII+HD. Modules with dust and/or metal-line cooling require METALS also
## ----------------------------------------------------------------------------------------------------
# ---- CHIMES: alternative non-equilibrium chemical (ion+atomic+molecular) network, developed by Alex Richings. The core methods are laid out in 2014MNRAS.440.3349R, 2014MNRAS.442.2780R. These should be cited in any paper that uses the modules below.
# ----   Per permission from Alex Richings, the CHIMES modules are now public. However recall that Alex Richings is the lead developer of CHIMES, please contact Alex or Joop Schaye, or Ben Oppenheimer to obtain the relevant permissions to port beyond GIZMO or questions about CHIMES
# ----   This implementation of CHIMES has additional hooks to use the various gizmo radiation fields if desired. The modules solve a large molecular and ion network, so can trace predictive chemistry for species in dense ISM gas in much greater detail than the other modules above (at additional CPU cost)
# ----   DEPENDENCY: CHIMES links the SUNDIALS/CVODE ODE solver and needs SUNDIALS 6.0 or newer (its SUNContext API). Set CHIMESINCL/CHIMESLIBS in the Makefile to that install (SUNDIALS 7.x also needs -lsundials_core).
## ----------------------------------------------------------------------------------------------------
#CHIMES                         # top-level switch to enable CHIMES. Requires COOLING above. Also, requires COOL_METAL_LINES_BY_SPECIES to include metals.
#CHIMES_SOBOLEV_SHIELDING       # enables local self-shielding for different species, using a Sobolev-like length scale
#CHIMES_HII_REGIONS             # disables shielding withing HII region (switches on GALSF_FB_FIRE_RT_HIIHEATING and CHIMES_STELLAR_FLUXES; on automatically with CHIMES + GALSF_FB_FIRE_RT_HIIHEATING; citations follow those modules)
#CHIMES_STELLAR_FLUXES          # couple UV fluxes from the luminosity tree to CHIMES (switches on FIRE's long-range radiation, GALSF_FB_FIRE_RT_LONGRANGE, which provides it: citations follow those modules)
#CHIMES_TURB_DIFF_IONS          # turbulent diffusions of CHIMES abundances. Requires TURB_DIFF_METALS and TURB_DIFF_METALS_LOWORDER (see modules for metal diffusion above: use/citation policy follows those)
#CHIMES_METAL_DEPLETION         # uses density-dependent metal depletion factors (Jenkins 2009, De Cia et al. 2016) to obtain gas-phase abundances for chemical network
## ------------ CHIMES de-bugging and special behaviors ------------------------------------------------------------------------
#CHIMES_HYDROGEN_ONLY           # hydrogen-only. This is ignored if METALS are also set.
#CHIMES_REDUCED_OUTPUT          # full CHIMES abundance array only output in some snapshots
#CHIMES_NH_OUTPUT               # write out column densities of gas particles to snapshots
#CHIMES_INITIALISE_IN_EQM       # initialise CHIMES abundances in equilibrium at the start of the simulation
## ----------------------------------------------------------------------------------------------------
# ---- SGCHEM: alternative non-equilibrium network for H2, H+ and CO (optionally He+, He++, D+, HD) and the cooling of interstellar gas, a rewrite in C++ of the SGChem networks 5 and 17 (S. Glover; 17: S. Glover and U. Steinwandel).
# ----   IN DEVELOPMENT: so far only library layers exist that nothing calls; with SGCHEM set, gas still cools with the default network. Origin, terms and papers to cite: cooling/sgchem/NOTICE
## ----------------------------------------------------------------------------------------------------
#SGCHEM                         # top-level switch. Requires COOLING, METALS and CHEMISTRYNETWORK; carries the 10 element slots of COOL_METAL_LINES_BY_SPECIES, without its tables
#CHEMISTRYNETWORK=5             # network: (5) H2, H+, CO; (17) also He+, He++, D+, HD. Requires SGCHEM
#SGCHEM_PRIMORDIAL_HELIUM       # helium per hydrogen nucleus 0.079 (primordial, mass fraction 0.24) instead of 0.1 (0.286). Requires SGCHEM
## ----------------------------------------------------------------------------------------------------
# ----  ISM Dust Chemical Evolution Models (follow growth, destruction, and size evolution of different grain species)
# ----    Users of any of these modules should cite Choban et al., 2022/25 for the methods/implementation in GIZMO and FIRE
## ----------------------------------------------------------------------------------------------------
#GALSF_ISMDUSTCHEM_MODEL=(1+2)              # enable live dust evolution model (value deteremines the dust species tracked). Use GALSF_ISMDUSTCHEM_SILICATE_COMPOSITION to set the silicate composition.
                                            # model = 1: Track silicates and carbonaceous dust.
                                            # model = 2: Track metallic iron dust.
                                            # model = 4: Track oxygen bearing dust species which is a simple match to observations of MW oxygen depletion.
                                            # model = 8: Track metallic iron nanoparticles with set fraction assumed to be locked in silicate dust as inclusions based on Zhukovska+(2018). Requires GALSF_ISMDUSTCHEM_MODEL=2.
#GALSF_ISMDUSTCHEM_SILICATE_COMPOSITION=(1+2+8)   # set the silicate dust chemical composition. This changes the production, growth, and destruction rates of silicate dust, and the max depletions of Mg, Fe, Si, and O in the gas phase.
                                            # model = 1 (default): olivine-pyroxene mix [(Fe_0.571 Mg_1.06) Si O_3.63]
                                            # model = 2: add 2 extra O atoms to better match O depletions.
                                            # model = 4: add 1 extra Fe atom to better match Fe depletions.
                                            # model = 8: remove all Fe. Use with additional metallic iron species to avoid Fe limiting silicate growth.
#GALSF_ISMDUSTCHEM_GRAINSIZEEVO=16          # enable grain size evolution model w/ N number of logarithmically spaced bins (must also turn on GALSF_ISMDUSTCHEM_MODEL= 1 or (1 + 2) only and GALSF_ISMDUSTCHEM_SILICATE_COMPOSITION)
####################################################################################################



############################################################################################################################
# -------------------------------------- Radiative Transfer & Radiation Hydrodynamics:
# -------------------------------------------- modules developed by PFH with David Khatami, Mike Grudic, and Nathan Butcher (special  thanks to Alessandro Lupi)
# --------------------------------------------  these are now public, but if used, cite the appropriate paper[s] for their methods/implementation in GIZMO
############################################################################################################################
# -------------------- methods for calculating photon propagation (one, and only one, of these MUST be on for RT). whatever method is used, you must cite the appropriate methods paper.
#RT_FLUXLIMITEDDIFFUSION                # RT solved using moments-based 0th-order flux-limited diffusion approximation (constant, always-isotropic Eddington tensor). cite Hopkins & Grudic, 2018, arXiv:1803.07573
#RT_M1                                  # RT solved using moments-based 1st-order M1 approximation (solve fluxes and tensors with M1 closure; gives better shadowing; currently only compatible with explicit diffusion solver). cite Hopkins & Grudic, 2018, arXiv:1803.07573
#RT_OTVET                               # RT solved using moments-based 0th-order OTVET approximation (optically thin Eddington tensor, but interpolated to thick when appropriate). cite Hopkins & Grudic, 2018, arXiv:1803.07573
#RT_LOCALRAYGRID=1                      # RT solved using exact method of Jiang et al. (each cell carries a mesh in phase space of the intensity directions, rays directly solved over the 6+1D direction-space-frequency-time mesh [value=number of polar angles per octant: N_rays=4*value*(value+1)]. this is still in development, DO NOT USE without contacting PFH
#RT_LEBRON                              # RT solved using ray-based LEBRON approximation (locally-extincted background radiation in optically-thin networks; default in the FIRE simulations). cite Hopkins et al. 2012, MNRAS, 421, 3488 and Hopkins et al. 2018, MNRAS, 480, 800 [former developed methods and presented tests, latter details all algorithmic aspects explicitly]
#RT_MC_VLASOV=4                         # RT solved using continuum Vlasov (CBE) angular transport on an independent non-gas packet mesh (default Type 2, overridable via CBE_INTEGRATOR_RADIATION_PARTICLETYPES; value = N_basis angular S^2 basis functions per frequency band). Captures crossing beams, sharp shadows, full multi-group spectra, and optically-thick-to-thin UGKS limit without Monte-Carlo noise. Auto-enables CBE_INTEGRATOR and CBE_INTEGRATOR_RADIATION. Cite Hopkins, arXiv:2611.23084
#RT_VET_VLASOV=4                        # RT solved using continuum Vlasov (CBE) angular transport collocated on the Type-0 gas mesh (value = N_basis angular S^2 basis functions per frequency band): multi-modal generalization of Variable Eddington Tensor (VET) methods with arbitrary Eddington tensors and crossing beams. Auto-enables CBE_INTEGRATOR, CBE_INTEGRATOR_RADIATION, CBE_INTEGRATOR_ON_GAS_MESH. Cite Hopkins, arXiv:2611.23084
# -------------------- solvers (numerical) --------------------------------------------------------
#RT_SPEEDOFLIGHT_REDUCTION=1            # set to a number <1 to use the 'reduced speed of light' approximation for photon propagation (C_eff=C_true*RT_SPEEDOFLIGHT_REDUCTION)
#RT_COMOVING                            # solve RHD equations formulated in the comoving frame, as compared to the default mixed-frame formulation; see Mihalas+Mihalas 84
# -------------------- physics: wavelengths+coupled RT-chemistry networks (if any of these is used, cite Hopkins et al. 2018, MNRAS, 480, 800) -----------------------------------
#RT_SOURCES=1+16+32                     # source types for radiation given by bitflag (1=2^0=gas,16=2^4=new stars,32=2^5=BH)
#RT_XRAY=3                              # x-rays: 1=soft (0.5-2 keV), 2=hard (>2 keV), 3=soft+hard; used for Compton-heating
#RT_CHEM_PHOTOION=2                     # ionizing photons: 1=H-only [single-band], 2=H+He [four-band]
#RT_LYMAN_WERNER                        # lyman-werner [narrow H2 dissociating] band
#RT_PHOTOELECTRIC                       # far-uv (8-13.6eV): track photo-electric heating photons + their dust interactions
#RT_NUV                                 # near-UV: 1550-3600 Angstrom (where direct stellar emission dominates)
#RT_OPTICAL_NIR                         # optical+near-ir: 3600 Angstrom-3 micron (where direct stellar emission dominates)
#RT_FREEFREE                            # scattering from Thompson, absorption+emission from free-free, appropriate for fully-ionized plasma
#RT_INFRARED                            # infrared: photons absorbed in other bands are down-graded to IR: IR radiation + dust + gas temperatures evolved independently. Requires METALS and COOLING.
#RT_GENERIC_USER_FREQ                   # example of an easily-customizable, grey or narrow band: modify this to add your own custom wavebands easily!
#RT_OPACITY_FROM_EXPLICIT_GRAINS        # calculate opacities back-and-forth from explicitly-resolved grain populations. Cite Hopkins et al., arXiv:2107.04608, if used.
# -------------------- radiation pressure options -------------------------------------------------
#RT_DISABLE_RAD_PRESSURE                # turn off radiation pressure forces (included by default)
#RT_RAD_PRESSURE_OUTPUT                 # print radiation pressure to file (requires some extra variables to save it)
#RT_ENABLE_R15_GRADIENTFIX              # for moments [FLD/OTVET/M1]: enable the Rosdahl+ 2015 approximate 'fix' (off by default) for gradients under-estimating flux when under-resolved by replacing it with E_nu*c
## ----------------------------------------------------------------------------------------------------
# ----------- alternative, test-problem, or special behavior options
## ----------------------------------------------------------------------------------------------------
#RT_SELFGRAVITY_OFF                     # turn off gravity: if using an RT method that needs the gravity tree (FIRE, OTVET), use this -instead- of SELFGRAVITY_OFF to safely turn off gravitational forces
#RT_USE_TREECOL_FOR_NH=6                # uses the TreeCol method to estimate effective optical depth using non-local information from the gravity tree; cite Clark, Glover & Klessen 2012 MNRAS 420 754. Value specifies the number of angular bins on the sky for ray-tracing column density.
#GALSF_RESOLVEDISM_TREECOL_PIXELS=12   # column of dust-weighted gas around each gas cell in 12 HEALPix directions, updated whenever the cell's tree force is (snapshot field TreeColDustColumn, comoving code mass/length^2). parameter TreeColShieldingLength limits the distance (physical code length; 0 = as far as the tree walk reaches: with PMGRID that is about the short-range cutoff of the mesh, and a longer length has no effect). needs METALS and self-gravity
#RT_INJECT_PHOTONS_DISCRETELY           # do photon injection in discrete packets, instead of sharing a continuous source function. works better with adaptive timestepping (default with GALSF)
#RT_USE_GRAVTREE_SAVE_RAD_FLUX          # save radiative fluxes incident on each cell if using RHD methods that propagate fluxes through the gravity tree when these wouldn't be saved by default
#RT_REPROCESS_INJECTED_PHOTONS          # re-process photon energy while doing the discrete injection operation conserving photon energy, put only the un-absorbed component of the current band into that band, putting the rest in its "donation" bin (ionizing->optical, all others->IR). This would happen anyway during the routine for resolved absorption, but this may more realistically handle situations where e.g. your dust destruction front is at totally unresolved scales and you don't want to spuriously ionize stuff on larger scales. Assume isotropic re-radiation, so inject only energy for the donated bin and not net flux/momentum. follows STARFORGE methods (Grudic+ arXiv:2010.11254) - cite this
#RT_SINK_ANGLEWEIGHT_PHOTON_INJECTION   # uses a solid-angle as opposed to simple kernel weight (requires extra passes) for depositing radiation from sinks/BHs when the direct deposition is used. also ensures the sink uses a 2-way search to ensure overlapping diffuse gas gets radiation. cite Grudic+ arXiv:2010.11254
#RT_ISRF_BACKGROUND=1                   # include Draine 1978 ISRF for photoelectric heating (appropriate for solar circle, must be re-scaled for different environments); normalized by the parameter InterstellarRadiationFieldStrength (the value here is only an on/off switch), if defined
## ----------------------------------------------------------------------------------------------------
# ----------- Transport subcycling: allow RT and/or CR transport to take multiple smaller steps per hydro step  [HIGHLY EXPERIMENTAL]
## ----------------------------------------------------------------------------------------------------
#TRANSPORT_SUBCYCLE=100                 # max number of transport (RT+CR) subcycles per hydro step. decouples the transport CFL from the hydro timestep.
#TRANSPORT_SUBCYCLE_COOLING             # also subcycle cooling within the transport subcycle loop (otherwise cooling runs once per hydro step)
#TRANSPORT_SUBCYCLE_REFRESH_GRADIENTS   # recompute the cosmic-ray and radiation gradients before every transport subcycle (otherwise they are held from the start of the hydro step)
#TRANSPORT_SUBCYCLE_PER_CELL_LEVELS     # each cell takes only the transport subcycles its own (and its neighbours') transport timestep needs, instead of every cell taking all of them
####################################################################################################



####################################################################################################
## --------------------------------------------------------------------------------------------------
# --------- Cosmic Rays & Relativistic Particles: MHD-PIC and Cosmic Ray-MHD simulations
# ---------  This is developed by P. Hopkins, with major contributions from TK Chan for the CR-fluid and S Ji for the MHD-PIC implementations. The fluid modules solve the CR transport in the two moment limit [second-order expansion of the collisionless boltzmann eqn] as in Hopkins et al. arXiv:2103.10443,2002.06211,2202.05283 (cite that paper for the modern version, but also Chan et al. 2019MNRAS.488.3716C, Hopkins et al. arXiv:2002.06211); can set here the reduced speed of light (maximum free-streaming speed) in code units. requires MAGNETIC for proper behavior for fully-anisotropic equations
# ---------  Note this formulation with appropriate physical terms is valid in both the frequent-scattering and free-streaming limits, it does NOT require CRs be in the 'fluid-like' or frequent-scattering limit, only that resolved scales are large compared to CR gyro radii. For resolved scales smaller than CR gyro radii, use the PIC methods below.
## --------------------------------------------------------------------------------------------------
#PIC_MHD                          #  hybrid MHD-PIC simulations for relativistic particles / cosmic rays (particle type=3). need to set 'subtype'. cite Ji, Squire, & Hopkins, arXiv:2112.00752
#PIC_SPEEDOFLIGHT_REDUCTION=1     #  factor to reduce the speed-of-light for mhd-pic simulations (relative to true value of c). requires PIC_MHD. cite Ji & Hopkins, arXiv:2111.14704
#GRAIN_FLUID_AND_PIC_BOTH_DEFINED #  this tells the code that both GRAIN_FLUID (dust) and MHD_PIC (for e.g. cosmic rays or other applications) are simultaneously active. cite Ji, Squire, & Hopkins, arXiv:2112.00752
## -----
#COSMIC_RAY_FLUID                 #  top-level switch to evolve the distribution function (continuum limit) of a population of CRs. includes losses/gains, coupling to gas, streaming, diffusion. this uses the multi-moment expansion valid generally in free-streaming and fluid-like limits so long as CR gyro radii are small, as derived and implemented in Hopkins et al. arXiv:2103.10443,2002.06211,2202.05283 (cite these). all operators will be anisotropic as it should unless MHD is turned off
# With MAGNETIC, the gas-force update bounds unresolved CR pressure slopes at the physical cell scale.
#CRFLUID_DIFFUSION_MODEL=0        #  determine how coefficients for CR transport scale. 0=spatial/temporal constant diffusivity (power law in rigidity), -1=no diffusion (but stream at vAlfven), values >=1 correspond to different literature scalings for the coefficients (see user guide). cite Hopkins et al. arXiv:2002.06211 for all derivations, models here (and see refs therein for sources for some of the models re-derived and implemented here)
#CRFLUID_INJECTION_AT_SHOCKS=1  # 1: pairwise shock acceleration. 2: reconstruct the shock surface (Böss et al., arXiv:2610.38700). Both use a maximum efficiency of 0.1.
#CRFLUID_EVOLVE_SPECTRUM=2        #  follow a spectrally-resolved CR population of (=1:e-/p, =2:e-,e+,p,anti-p,B,C/N/O,stable (7-9)Be, unstable 10Be) from ~MeV-TeV (and other species if extended network is enabled), including injection and adiabatic+hadronic/catastrophic/pionic/fragmentation+inverse compton+ionization+coulomb+bremstrahhlung+gyroresonant/streaming+synchrotron+annihilation+radioactive losses and (optionally) re-acceleration. cite Hopkins et al. 2022MNRAS.516.3470H and arXiv:2202.05283 for implementation+electrons+loss/gain terms and Girichidis+ 2020MNRAS.491..993G for the fundamental spectral bin-to-bin method
#CRFLUID_EVOLVE_SCATTERINGWAVES   #  follows Zweibel+13,17 and Thomas+Pfrommer 18 to explicitly evolve gyro-resonant wave packets which define the (gyro-averaged) CR scattering rates; requires MAGNETIC and COOLING for detailed MHD and ionization+thermal states. cite Hopkins et al. arXiv:2002.06211 for numerical implementation into various solvers here
#CRFLUID_SPEEDOFLIGHT_REDUCTION=1 #  reduce the speed of light for CRs specifically (can be done separately from e.g. radiation), following the self-consistent formulation in Hopkins et al. arXiv:2103.10443, which should be cited for these methods
## -----
#COSMIC_RAY_SUBGRID_LEBRON        #  uses a simplified sub-grid LEBRON-type model for CR transport for cheap approximation in galaxy simulations. Cite Hopkins et al. arXiv:2211.05811 for any use (see there for methods details)
## -----
#CRFLUID_ALT_RSOL_FORM            #  enable the alternative reduced-speed-of-light formulation where 1/reduced_c appears in front of all D/Dt terms, as opposed to only in the flux equation. converges more slowly but accurately. will get made default, we think, once de-bugged
####################################################################################################



####################################################################################################
# --------------------------------------- Multi-Threading and Parallelization options
####################################################################################################
#OPENMP                         # top-level switch for explicit OpenMP implementation (can turn on here, or enable in Makefile for your machine)
#DOMAIN_SEGMENTS_SCALE=1        # scale the number of separate Peano-Hilbert segments each rank is given, relative to the automatic choice. The code picks that number at every full domain decomposition so each segment holds roughly ten thousand particles, which is where finer load-balancing stops paying for the extra top-tree refinement, pseudo-particle communication and spatial fragmentation it costs. Raise it for problems whose cost is dominated by load imbalance, lower it for problems limited by memory or communication.
#DOMAIN_TIMEBINS=1              # =1: balance the work done on each occupied timebin separately (Gadget-4 scheme) as well as the total. =0 or omitted: balance the total work, which already counts how often each element is active.
#GPU_PARTICLE_STORAGE_PLACEMENT=1 # override where the particle storage prefers to live on a GPU with managed memory. The particle arrays are demand-paged between host and device; by default the code picks from the per-rank size of that storage, asking above roughly a gigabyte for the pages to stay on the host with the device mapped in as an accessor. THAT DEFAULT IS A STOPGAP that keeps the largest runs completing, and it works against the port: host-resident particle storage makes every routine moved onto the device reach across the fabric for it, so a device flip priced against it loses alone even when the same flips would win together. 0 = no hint, pages settle wherever they are used; 1 = prefer host, device mapped in; 2 = prefer device, host mapped in -- use 2 to measure a device flip against storage that moved with it. On NVIDIA GPUs a PCIe-attached GPU defaults to 2 (prefer device) at any size and a Grace-Hopper node to no hint; an explicit setting applies on both. No effect on CPU-only builds.
#GPU_TREE_STORAGE_PLACEMENT=2 # override where the gravity tree's device mirror prefers to live on a GPU with managed memory. The mirror is the structure the device gravity walk reads -- it exists for that reason, and the walk reads nothing else, the tree's host-side representation being untouched by device code. Like the particle storage it is demand-paged, but unlike it the code asks for nothing by default, and no hint is not a neutral state: managed pages settle where they are FIRST touched, the host builds the tree, so the device then chases pointers through host-resident pages across the fabric for the whole of every walk. Which side should own it is genuinely moving -- the moment refresh and the node drift sweep are already device kernels writing this mirror, while the build and the lazy per-node repair still write it from the host -- so it is a knob rather than a constant. 0 = no hint (the default, i.e. today's behaviour, and a placeholder rather than a measured choice); 1 = prefer host, device mapped in; 2 = prefer device, host mapped in. On an NVIDIA GPU attached over PCIe the same applies; on a Grace-Hopper node there is no hint unless one is set here. No effect on CPU-only builds.
#GPU_COOLING_IN_PLACE_BATCH_CELLS=1048576 # expert hardware tuning: the most cells one device cooling launch takes where the device reads the particle storage in place (coherent host-device memory, or particle storage placed on the device). A launch lasts as long as its slowest cell, so on a large GPU fewer, longer launches are faster. Default 32768; the Horizon_GPU build sets 1048576 (measured there: ~37% faster cooling on a 36M-cell zoom) and the Vista build sets it together with the three Grace flags below (single matched test/fire PMGRID=64 1N 2x36 A/B: 3.44x faster per step, 2.52x total vs UVM defaults, plus PMGRID=512 smoke; not measured individually on Vista). Must be positive. Affects only in-place cooling: staged cooling always launches 32768 cells; on CPU-only builds the same loop runs on host threads and the value only changes how the active cells are split.
#GPU_NUCLEAR_IN_PLACE_BATCH_CELLS=1048576 # expert hardware tuning: the most cells one device nuclear-burning launch takes where the device reads particle storage in place (analogous to GPU_COOLING_IN_PLACE_BATCH_CELLS). Default 32768; Horizon_GPU and Vista set 1048576 unless overridden in Config.sh. Must be positive. Staged nuclear burning always launches 32768 cells.
#GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY=1 # hardware tuning, CUDA only: hold the bulk particle arrays (P, CellP) statically in ordinary page-aligned system memory with a host preferred-location hint, instead of CUDA managed memory. On a GPU that reaches pageable memory through the host page tables (cudaDevAttrPageableMemoryAccess and cudaDevAttrPageableMemoryAccessUsesHostPageTables both 1: the hardware path over a coherent link, e.g. Grace-Hopper / Grace-Blackwell) the device then works on the records in place while host loops find them in their own memory; GPU_PARTICLE_STORAGE_PLACEMENT then has no effect on them. On a GPU without both the run stops at startup with a message (no fallback to managed memory). The Horizon_GPU build defaults to =0 (device HBM3e start with runtime-adaptive HBM3e <-> hardware-ATS system memory switching when tiny-N host work dominates); the Vista build sets =1 together with the other three Grace flags (see GPU_COOLING_IN_PLACE_BATCH_CELLS); set =1 or =0 in Config.sh to override explicitly. No effect on CPU-only or HIP builds.
#GPU_TREE_NODE_ARRAYS_PLACEMENT=2 # hardware tuning, GPU builds with managed memory: where the gravity tree's node arrays (Nodes, Extnodes and the imported-leaf sidecars, which the tree build, the import install, the node drift and moment passes and the host tree walks write and read) prefer to live. 0 = no hint (the default), 1 = prefer host memory, the device mapped in (the better choice while the tree build's bookkeeping passes run on the host), 2 = prefer device memory, the host mapped in (the better choice with GPU_TREE_PASSES_ON_DEVICE). The arrays the device walk reads (Nextnode and the tree's device mirror) are placed by GPU_TREE_STORAGE_PLACEMENT instead. The Horizon_GPU build sets 2 together with GPU_TREE_PASSES_ON_DEVICE=1 (measured there: 1.3-6.6% faster than host passes with host-preferred node arrays) and the Vista build sets them together with the other two Grace flags (see GPU_COOLING_IN_PLACE_BATCH_CELLS); a Config that sets it keeps its own value. On GPUs reached over a slow link (e.g. MI250X) host placement of tree arrays measured as a large loss. No effect on CPU-only builds.
#GPU_TREE_PASSES_ON_DEVICE=1 # hardware tuning, GPU builds: run the gravity tree's bookkeeping passes that otherwise run on the host between its device passes -- the reset of the nodes' per-step fields and of the particle-to-node links, the per-type kernel-length bands, the step-to-step kernel-length update of the nodes (routed by TreeUpdateHostBelowActive like the tree update) and the decode-and-store of imported nodes -- on the device, so the node pages need not cross to the host and back. Same results (maxima and plain stores). Worth it where the tree's node arrays live on the device (GPU_TREE_NODE_ARRAYS_PLACEMENT=2); measured on AMD the host is faster for the resets with managed pages. Off by default; a machine choice for a SYSTYPE block (the Horizon_GPU and Vista builds set it; =0 in a Config switches it off). No effect on CPU-only builds.
####################################################################################################



####################################################################################################
# --------------------------------------- Input/Output options
####################################################################################################
#OUTPUT_ADDITIONAL_RUNINFO      # enables extended simulation output data (can slow down machines significantly in massively-parallel runs)
#OUTPUT_TIMING_BREAKDOWN        # cpu.txt rows also give, per bucket, the device kernel time of the kernels launched in it, host time waiting on the device (fences, copies), host time in OpenMP parallel regions, single-thread host time, kernel launches and fences; plus a per-step line. Measured without adding any synchronization (device events, Kokkos Tools and OpenMP tools callbacks). It takes over Kokkos's kernel, fence and copy callbacks and the OpenMP tools interface, so do not combine it with an external Kokkos or OpenMP profiling tool (one loaded through the Kokkos tools library or OMP_TOOL_LIBRARIES would lose those events)
#OUTPUT_MASS_METAL_ENERGY_LEDGER # ledger.txt, one row per snapshot: gas, star and other mass, metal mass of gas and stars (with METALS), kinetic energy of gas and of the other particles, thermal energy, potential energy (with OUTPUT_POTENTIAL), as exact sums over all particles (the same digits for any rank and thread count); no work in steps without a snapshot; carried in the restart files
#OUTPUT_ENERGY_STEP_TRACE       # with OUTPUT_MASS_METAL_ENERGY_LEDGER: energy_step_trace.txt, one line per full sync (every particle at the same time): the change of the total energy (the ledger's energy rows: kinetic, thermal, potential), the energy the flux rows booked (the cooling call's change less the hydro work it applies, with COOLING), and the residual = change - booked, i.e. what no row accounts for (time integration and every source or sink not booked yet: feedback, star formation, boundaries, floors). Work, one reduction and the run's stop poll only at full syncs; host builds without MHD, CR or RT
#OUTPUT_IN_DOUBLEPRECISION      # snapshot files will be written in double precision
#INPUT_IN_DOUBLEPRECISION       # input files assumed to be in double precision (otherwise float is assumed)
#INPUT_POSITIONS_IN_DOUBLE      # as above, but specific to the ICs file
#OUTPUT_POTENTIAL               # forces code to compute+output potentials in snapshots
#OUTPUT_TIDAL_TENSOR            # writes tidal tensor (computed in gravity) to snapshots
#OUTPUT_ACCELERATION            # output physical acceleration of each particle in snapshots
#OUTPUT_HYDROACCELERATION       # output the 'hydrodynamic' (includes -all- stress tensor terms) acceleration. if enabled with 'OUTPUT_ACCELERATION', that will output the gravitational acceleration, so the sum of the two is the total
#OUTPUT_CHANGEOFENERGY          # outputs rate-of-change of internal energy of gas particles in snapshots
#OUTPUT_VORTICITY               # outputs the vorticity vector
#OUTPUT_GRADIENT_RHO            # outputs the gradients of the gas density field
#OUTPUT_GRADIENT_VEL            # outputs the full velocity gradient tensor field for the gas
#OUTPUT_BFIELD_DIVCLEAN_INFO    # outputs the phi, phi-gradient, and numerical div-B fields used for de-bugging MHD simulations
#OUTPUT_TIMESTEP                # outputs timesteps for each particle
#OUTPUT_SOFTENING               # outputs force softening for each particle
#AGS_OUTPUTZETA                 # outputs the adaptive-softening correction term zeta for each adaptively-softened particle
#OUTPUT_COOLRATE                # outputs the net cooling rate (negative where gas is net heating), and conduction rate if enabled
#OUTPUT_COOLRATE_DETAIL         # outputs cooling rate term by term [saves all individually to snapshot]
#OUTPUT_POWERSPEC               # compute and output cosmological power spectra. requires BOX_PERIODIC and PMGRID.
#OUTPUT_DENS_AROUND_NONGAS      # output gas density in neighborhood of stars [collisionless particle types], not just gas
#OUTPUT_DELAY_TIME_HII          # output DelayTimeHII. Requires GALSF_FB_FIRE_RT_HIIHEATING (and corresponding flags set)
#OUTPUT_MOLECULAR_FRACTION      # output the code-estimated molecular mass fraction [needs COOLING], for e.g. approximate molecular fraction estimators (as opposed to detailed chemistry modules, which already output this)
#OUTPUT_TEMPERATURE             # output the in-code gas temperature
#OUTPUT_SINK_ACCRETION_HIST     # save full accretion histories of sink (BH/star/etc) particles
#OUTPUT_SINK_FORMATION_PROPS    # save at-formation properties of sink particles
#OUTPUT_SINK_DISTANCES          # saves the distance to the nearest sink, if SINK_CALC_DISTANCES is enabled, to snapshots
#IO_HERMITE_SYNC                # write HermiteSyncCoordinates/HermiteSyncVelocities: a mutually consistent position-velocity pair at the output time, unlike the ordinary drift-time positions against kick-time velocities. Needed for orbital elements, vis-viva or kinetic energy from a snapshot.
#OUTPUT_RT_RAD_FLUX             # save flux vector for radiation methods that explictly evolve the flux (e.g. M1)
#OUTPUT_RT_RAD_OPACITY          # save opacities for the different bands for explicit radiation-hydro methods
#OUTPUT_SHOCK_MACH_NUMBER       # compute and output the shock Mach number for each gas cell, using the information in the Riemann problem and reconstruction, plus additional converging flow and spurious compression checks.
#CBE_INTEGRATOR_OUTPUT_MOREINFO # output additional per-basis diagnostic information in snapshots (enables OUTPUT_ADDITIONAL_RUNINFO)
#INPUT_READ_KERNELRADIUS        # force reading rkern from IC file (instead of re-computing them; in general this is redundant but useful if special guesses needed)
#INPUT_READ_SINKPROPS           # force reading sink properties including sink radius, zams mass, luminosity, age, etc, from ICs file if it includes sink particles and the IC is designed for use with the single-star modules
#OUTPUT_TWOPOINT_ENABLED        # allows user to calculate mass 2-point function by enabling and setting restartflag=5
#IO_COMPRESS_HDF5     		    # write HDF5 in compressed form (will slow down snapshot I/O and may cause issues on old machines, but reduce snapshots 2x; float32 Metallicity keeps about 3 significant digits)
#IO_SUPPRESS_TIMEBIN_STDOUT=10  # only prints timebin-list to log file if highest active timebin index is within N (value set) of the highest timebin (dt_bin=2^(-N)*dt_bin,max)
#IO_SUBFIND_READFOF_FROMIC      # try read already existing FOF files associated with a run instead of recomputing them: not de-bugged
#OUTPUT_TURB_DIFF_DYNAMIC_ERROR # save error terms from localized dynamic Smagorinsky model to snapshots
#IO_MOLECFRAC_NOT_IN_ICFILE     # special flag needed if using certain molecular modules with restart flag=2 where molecular data was not in that snapshot, to tell code not to read it
#IO_COMPOSITIONTYPE_NOT_IN_ICFILE # for EOS_TILLOTSON/EOS_ANEOS: do NOT read per-particle CompositionType from the initial-conditions file; instead initialize every Type-0 cell to slot 0 (gas under EOS_TYPES_DEFAULTGAS_AND_SOLIDS, else custom material-0). use when the IC has no CompositionType block and composition is set at runtime (e.g. grain promotion). auto-enabled by GRAIN_FLUID_PROMOTION. (restarts from snapshots still read composition.)
#IO_REPAIR_COINCIDENT_POSITIONS # opt-in repair of invalid input data in which two particles share a position to the bit. By default such data stops the run, since it is an invalid IC/snapshot and should be seen rather than silently altered; this instead separates each pair once at startup, by 1e-4 of the local interparticle spacing along an ID-seeded direction, preserving the pair's center of mass, and logs every repaired ID and position. Leave off unless deliberately repairing a known-bad input file.
#IO_REDUNDANT_BACKUP_RESTARTFILE_FREQUENCY=3  # keep an extra set of backup files that are IO_REDUNDANT_BACKUP_RESTARTFILE_FREQUENCY number of restarts old (allows for soft restarts from an older position)
#IO_GRADUAL_SNAPSHOT_RESTART    # when restarting from a snapshot (flag=2) start every element on the shortest possible timestep - can reduce certain transient behaviors from the restart procedure
#DISABLE_GRADUAL_SNAPSHOT_RESTART # do not switch on IO_GRADUAL_SNAPSHOT_RESTART by default with SINGLE_STAR_STARFORGE_DEFAULTS, so a snapshot restart (flag=2) takes its physical timesteps from the first step (e.g. for benchmarks); an explicit IO_GRADUAL_SNAPSHOT_RESTART still applies
#IO_SINKS_ONLY_SNAPSHOT_FREQUENCY=0 # determines the number of snapshots with reduced data (sinks only) per full snapshots (gas+sinks+other), e.g., setting this to 2 means 2/3 of the snapshots will be reduced, 1/3 will have full data. Setting this to 0 disables it. developed by DG.
####################################################################################################



####################################################################################################
# -------------------------------------------- De-Bugging & special (usually test-problem only) behaviors
####################################################################################################
# --------------------
# ----- General De-Bugging and Special Behaviors
#DEVELOPER_MODE                    # allows you to modify various numerical parameters (courant factor, etc) at run-time
#FORCE_EQUAL_TIMESTEPS             # force the code to use a single universal timestep (can change in time, but all particles advance together). chosen as minimum of any particle that step.
#STOP_WHEN_BELOW_MINTIMESTEP       # forces code to quit when stepsize wants to go below MinSizeTimestep specified in the parameterfile. this is ON BY DEFAULT: a run that hits the floor has almost always gone unstable, and continuing burns the whole allocation making no progress
#CONTINUE_BELOW_MINTIMESTEP        # opts out of the above, clamping the stepsize to MinSizeTimestep and carrying on. only for a problem where reaching the floor is expected and survivable
# --------------------
# ----- Hydrodynamics (and MHD)
#FREEZE_HYDRO                      # zeros all fluxes from RP and doesn't let particles move (for testing additional physics layers)
#EOS_ENFORCE_ADIABAT=(1.0)         # if set, this forces gas to lie -exactly- along the adiabat P=EOS_ENFORCE_ADIABAT*(rho^GAMMA)
#HYDRO_REPLACE_RIEMANN_KT          # replaces the hydro Riemann solver (HLLC) with a Kurganov-Tadmor flux derived in Panuelos, Wadsley, and Kevlahan, 2019. works with MFM/MFV/fixed-grid methods [-without- MHD active, but other modules are fine]. more diffusive, but smoother, and more stable convergence results
#SLOPE_LIMITER_TOLERANCE=1         # sets the slope-limiters used. higher=more aggressive (less diffusive, but less stable). 1=default. 0=conservative. use on problems where sharp density contrasts in poor particle arrangement may cause errors. 2=use the original GIZMO paper (more aggressive) slope-limiters. more accurate for smooth problems, but these can introduce numerical instability in problems with poorly-resolved large noise or density contrasts (e.g. multi-phase, self-gravitating flows)
#WAKEUP=4.1                        # timestep-limiter factor (Saitoh & Makino 2009): a cell is woken when a neighbour's timestep is this much shorter than its own. smaller is more accurate and more expensive (their Table 1: f=2 gives a smaller energy error than f=4 on Sedov, at roughly twice the cost). if unset, follows SLOPE_LIMITER_TOLERANCE: 4.1 when that is >0, else 2.1
#ENERGY_ENTROPY_SWITCH_IS_ACTIVE   # enable energy-entropy switch as described in GIZMO methods paper. This can greatly improve performance on some problems where the the flow is very cold and highly super-sonic. it can cause problems in multi-phase flows with strong cooling, though, and is not compatible with non-barytropic equations of state
#FORCE_ENTROPIC_EOS_BELOW=(0.01)   # set (manually) the alternative energy-entropy switch which is enabled by default in MFM: if relative velocities are below this threshold, it uses the entropic EOS
#HYDRO_KERNEL_SURFACE_VOLCORR      # attempt to correct SPH/MFM/MFV cell volumes for free-surface effects, using the boundary corrections fitted for the cubic spline and Wendland C2 kernels based on asymmetry of neighbors within kernel, as calibrated in Reinhardt & Stadel 2017 (arXiv:1701.08296), see e.g. their Fig 3; other kernels use the Wendland C2 fit; in 2D each fit has 2D coefficients, in 1D the 3D ones are used: see the User Guide for its caveats
#DISABLE_SURFACE_VOLCORR           # disables HYDRO_KERNEL_SURFACE_VOLCORR if it would be set by default (e.g. if EOS_ELASTIC is enabled)
#HYDRO_VOLUME_CORRECTIONS          # apply a higher-order partition-of-unity volume correction to meshless cell volumes via a dedicated extra neighbor pass (one full extra symmetric-stencil neighbor loop per active step). Improves cubature accuracy beyond the inline-FD correction in HYDRO_PARTITION_UNITY_IMPROVE_FD; the two are complementary and can be combined. Only relevant for meshless (MFM/MFV) methods.
#HYDRO_PARTITION_UNITY_IMPROVE_FD  # apply the first-derivative (FD) partition-of-unity volume correction from Massaro Acha, Alonso Asensio & Dalla Vecchia 2026, which corrects cell volume estimates using the spatial gradient of the kernel support size. This is a low-cost correction (no extra neighbor loop) that improves the cubature rule accuracy by a factor ~3-4x. Only relevant for meshless (MFM/MFV) methods. Complementary to HYDRO_VOLUME_CORRECTIONS (which uses a separate neighbor loop for a different quadrature correction)
#HYDRO_EXPLICITLY_INTEGRATE_VOLUME # explicitly integrate the kernel continuity equation for cell volumes (giving e.g. densities), as in e.g. Monaghan 2000, but with a term that relaxes the integrated cell volume back to the explicitly evaluated kernel calculation on a timescale ~10 t_cross where t_cross ~ MAX(H_kernel , L_grad) / MIN(cs_eff) where L_grad is the density gradient scale length and cs_eff the minimum sound/torsion/tension wave speed. This module ONLY makes sense for strictly fixed-mass (SPH/MFM) methods. In gas+solid builds (MFM) it acts on solids only (gas takes its kernel density); see the user guide before using it without EOS_ELASTIC
#DISABLE_EXPLICIT_VOLUME_INTEGRATION # disables HYDRO_EXPLICITLY_INTEGRATE_VOLUME if it would be set by default (e.g. if EOS_ELASTIC is enabled)
#SPH_DISABLE_CD10_ARTVISC          # for SPH only: Disable Cullen & Dehnen 2010 'inviscid sph' (viscosity suppression outside shocks); just use Balsara switch
#SPH_DISABLE_PM_CONDUCTIVITY       # for SPH only: Disable mixing entropy (J.Read's improved Price-Monaghan conductivity with Cullen-Dehnen switches)
#MHD_ALTERNATIVE_LEAPFROG_SCHEME   # use alternative leapfrog where magnetic fields are treated like potential/positions (per Federico Stasyszyn's suggestion): still testing
#MHD_MODIFIED_GRADIENT_RELATIVE_FIELD_WEIGHT # (requires MHD_MODIFIED_GRADIENT) weight each face of the MG solve by the local field (pair field scale |B| squared, plus a floor of 0.1 times the rms field) instead of the separation (r^2/8): the correction then minimizes face-flux changes relative to the symmetric field-flux scale |A| B_e of each face. Default (off) is the published MG weighting.
# --------------------
# ----- Cooling and Additional Fluid Physics
#COOLING_OPERATOR_SPLIT            # do the hydro heating/cooling in operator-split fashion from chemical/radiative. slightly more accurate when tcool >> tdyn, but much noisier when tcool << tdyn
#COOL_LOWTEMP_THIN_ONLY            # in the COOL_LOW_TEMPERATURES module, neglect the suppression of cooling at very high surface densities due to the opacity limit (disables limiter in Eqs B29-B30, Hopkins et al arXiv:1702.06148)
#SUPER_TIMESTEP_DIFFUSION          # use super-timestepping to accelerate integration of diffusion operators [for testing or if there are stability concerns]
#TURB_DRIVING_UPDATE_FORCE_ON_TURBUPDATE # if this is enabled, we only update as frequently as the driving phases are recomputed, as set by TurbDrive_TimeBetweenTurbUpdates. Only enable as an optimization if the cost of evaluating the turbulent force is large. To avoid large errors, TurbDrive_TimeBetweenTurbUpdates must be set by-hand to be << lambda_min / V where V is the typical turbulent velocity and lambda_min is the smallest driven wavelength.
#EOS_ANEOS_MAX_MATERIALS=40         # with EOS_ANEOS: the most tables a run can load (default 7); each slot adds ~0.5 KB to the global struct copied to the device per dispatch, and every loaded table is held in memory on every rank
# --------------------
# ----- Gravity (force/timestep/potential/gravity-tree related options)
#EVALPOTENTIAL                     # computes gravitational potential (even if not otherwise needed)
#GRAVITY_HYBRID_OPENING_CRIT       # use -both- Barnes-Hut + relative angle opening criterion for the gravity tree (normally choose one or the other)
#TIDAL_TIMESTEP_CRITERION          # replace standard acceleration-based timestep criterion with one based on the tidal tensor norm, which is more accurate and adaptive (testing, but may be promoted to default code)
#TIDAL_TIMESTEP_PREFAC=0.5         # with TIDAL_TIMESTEP_CRITERION: multiply the tidal-tensor timestep by this factor (default 1). Shorter tidal steps without changing ErrTolIntAccuracy, which also sets the other timestep criteria; not normally needed. Under SINGLE_STAR_TIMESTEPPING a value well below 1 can let the tidal step undercut the two-body step of a bound pair, which then stops advancing the pair together
#ADAPTIVE_TREEFORCE_UPDATE=0.06    # use the tidal timescale to estimate how often gravity needs to be updated, updating an element's gravity (any type; single-star sinks under SINGLE_STAR_SINK_DYNAMICS always update) no more often than ADAPTIVE_TREEFORCE_UPDATE * dt_tidal, the factor N_f in Grudic 2020 arxiv:2010.13792 (cite this). Smaller is more accurate, larger is faster, should be tuned for your problem if used.
#GRAVITY_MIXED_PRECISION           # store selected GPU gravity-tree mirror fields and moments as float while positions and force accumulators remain double. Debug/performance option for the GPU tree path; default OFF. Follows pkdgrav3/Bonsai conventions.
#RANDOMIZE_GRAVTREE                # move the top tree node around randomly so that treeforce errors are not correlated between one treebuild and another. costs a full domain decomposition per scheduled tree rebuild, which can be expensive, most of all on GPUs. cite Grudic+ arXiv:2010.11254 With periodic gravity the whole frame moves at each decomposition, so the setups anchored in space are refused at compile time: GRAVITY_ANALYTIC, GRAVITY_SPHERICAL_SYMMETRY, TURB_DRIVING, reflecting/outflow boundaries, SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM, FOF/SUBFIND and GENERAL_RELATIVITY with a metric other than Minkowski.
#TREE_LEAF_BUCKET_SIZE=4           # stop subdividing tree nodes at this many elements, so a leaf holds several which the walk evaluates directly: smaller, shallower, cheaper-to-build and cheaper-to-communicate tree, traded against more direct element-element work per walk. Problem-dependent, worth tuning if you care about speed; 1 recovers one element per leaf.
#TREE_QUERY_PACKET_SIZE=8         # walk the gravity tree for this many adjacent active elements at once: they share one traversal while every element keeps its own opening decisions and evaluates its own accepted elements, so forces are unchanged and the traversal cost of a deep tree is divided among them. Default 8; problem-dependent, worth tuning if you care about speed; 1 walks every element alone. On the device the team walking a packet is generally WIDER than the packet: every thread in it traverses (so even a single element gets a whole team on its descent) while the first elements-many threads also evaluate. So this sets how many elements SHARE a traversal, not how many threads perform one; the count is additionally capped by the team the call runs on, so a larger value is walked as several packets and the members actually used are reported as Qdev. A device call whose elements reach about half the device's lanes walks one element per lane instead, since independent walks are then faster, so on the device this matters only below that (the host walk's packets are unaffected). The shape actually used is in the per-call record in timings.txt (packet: Q= T= Qdev= walkers= ...). The same value sets the packets of the fused neighbour walk (density and the other neighbour loops that only accumulate into the searching element), where device batches of a few thousand to about a hundred thousand elements per rank share traversals the same way; 1 walks every element alone there too.
#LET_TREE_LIFETIME_PAD_FACTOR=2  # with self-gravity on more than one MPI rank: how far ahead each rank's exported locally essential tree (LET) assumes the tree will be reused when it decides which nodes to send, in units of the timestep of the bin whose activity triggers the next tree rebuild (TreeRebuild_ActiveFraction). An integer >= 0 (write 3, not 3.0), default 2. Larger sends more; smaller (0 = no allowance) sends less, at the price of more evaluations in which a rank finds its import incomplete and rebuilds the tree and redoes the gravity evaluation. A performance tunable only.
#GRAVITY_SPHERICAL_SYMMETRY=0      # modifies the tree gravity solver to give the solution assuming spherical symmetry about the origin (if BOX_PERIODIC is not enabled) or the box center. Useful for IC generation and test problems. Numerical value specifies a minimum softening length. (cite Lane et al., arXiv:2110.14816)
#SINGLE_STAR_DIRECT_GRAVITY_RADIUS=1000. # enforce direct gravity summation for star-star gravity interactions *and* tree searches (e.g. for timestepping, binarity checks) within this radius *in AU*
#SINGLE_STAR_DIRECT_GRAVITY        # exact star-star (type 5) gravity at ALL separations, by brute-force summation over a table of every star broadcast to every task, with the tree dropping star mass for star targets so nothing is counted twice. Unlike the _RADIUS option above there is no cutoff, so the tree never approximates one star's pull on another. Costs O(N_star^2) per gravity step and stores O(N_star) per task, so it is for runs with few stars; incompatible with SINGLE_STAR_TIMESTEPPING>0 (whose binary search reads the star-star tree interactions this removes)
#ADAPTIVE_GRAVSOFT_MAX_SOFT_HARD_LIMIT=(1) # impose a hard upper limit (arbitrarily) to the softening kernel size for adaptive gravitational softening for gas cells
#ADAPTIVE_GRAVSOFT_SYMMETRIZE_FORCE_BY_AVERAGING # use the 'average the forces' implementation of force symmtrization in the gravity solver, instead of the default 'calculate forces for the larger softening', when two particles or cells with different force softening values interact inside each others kernels (enabled automatically with ADAPTIVE_GRAVSOFT_FORALL unless CBE_INTEGRATOR, DM_FUZZY or DM_SIDM is also on)
# --------------------
# ----- Continuum Vlasov (CBE_INTEGRATOR) special options
#CBE_INTEGRATOR_NO_SECONDMOMENT # disable the default second-moment (10-moment stress tensor) evolution and fall back to isothermal/first-moment bases. Special-case / method-comparison option only (incompatible with CBE_INTEGRATOR_HEATFLUX and CBE_INTEGRATOR_DUST).
#CBE_INTEGRATOR_NO_GRADIENTS    # disable the default second-order slope-limited spatial reconstruction and fall back to first-order (piecewise-constant) reconstruction. Special-case / method-comparison option only.
#CBE_INTEGRATOR_RP_GAUSSIAN     # use the exact one-sided Gaussian-basis Riemann flux solution for inter-cell/inter-basis fluxes, instead of the default compact-support ("top-hat") approximate solver. Method-comparison option (not the production default).
#CBE_INTEGRATOR_STRICT_FACE_SPD_GUARD  # additional (more expensive) guard strictly enforcing positive-definiteness of the reconstructed face-state stress tensor at every face, beyond the default realizability-repair operator. Safety/diagnostic option.
#CBE_INTEGRATOR_OUTBUDGET_VERBOSE # per-basis outflow-budget ledger debug printf path (diagnostic only; verbose, not for production runs)
#CBE_INTEGRATOR_DUST            # low-level dust Vlasov flag (prefer GRAIN_FLUID_VLASOV_ONDUSTGRID or GRAIN_FLUID_VLASOV_ONGASGRID in the Aerodynamic Particles block)
#CBE_INTEGRATOR_RADIATION       # low-level radiation Vlasov flag (prefer RT_MC_VLASOV or RT_VET_VLASOV in the Radiative Transfer block)
#CBE_INTEGRATOR_RADIATION_PARTICLETYPES=4 # bitmask of non-gas particle types for the independent radiation packet mesh (defaults to Type 2 = 4 with RT_MC_VLASOV; set explicitly to override packet type or combine with bare CBE_INTEGRATOR_RADIATION; with GALSF without GRAIN_FLUID override away from stellar Types 2/3/4 e.g. to 2 = Type 1; Type 5 is reserved when SINK_PARTICLES is enabled, and any explicit ADAPTIVE_GRAVSOFT_FORALL must include all packet bits)
# --------------------
# ----- Particle IDs
#TEST_FOR_IDUNIQUENESS             # explicitly check if particles have unique id numbers (only use for special behaviors)
#ASSIGN_NEW_IDS                    # assign IDs on startup instead of reading from ICs
#NO_CHILD_IDS_IN_ICS               # IC file does not have child IDs: do not read them (used for compatibility with snapshot restarts from old versions of the code)
#KEEP_CHILD_IDS_IN_ICS             # star-forming builds (GALSF): a fresh start keeps the child numbers of the IC file (absent HDF5 blocks give 0), so particles of one ID can be told apart; at start-up every gas cell is moved to a child-number range no existing key lies in and repeated keys are renamed (count logged)
#CONVERT_OLD_CHILD_IDS             # star-forming builds (GALSF), once, when continuing restart files or a snapshot written by the old child-number rule (back to 0 after 31 children): repeated keys renamed, gas cells moved to the new ranges (not with SINK_WIND_SPAWN)
#CHILD_IDS_REPEATS_WARN_ONLY       # star-forming builds (GALSF): initial conditions that repeat the identity of gas cells (or give inconsistent child numbers) only give a warning instead of stopping the run
# --------------------
# ----- Particle Merging/Splitting/Deletion/Boundaries
#MAINTAIN_TREE_IN_REARRANGE        # don't rebuild the domains/tree every time a particle is spawned - salvage the existing one by redirecting pointers as needed. cite Grudic+ arXiv:2010.11254
#GALSF_MERGER_STARCLUSTER_PARTICLES # merge old, low-mass Type-4 star particles that meet dense, bound core-collapse conditions into cosmologically tractable star-cluster particles. Developed by PFH.
#PREVENT_PARTICLE_MERGE_SPLIT      # don't allow gas particle splitting/merging operations
#PREVENT_PARTICLE_MERGE            # don't allow gas merging but still allow splitting: diffusion-free, finest-resolution reference for spawned outflows (cf. SINK_SPAWN_NO_MERGE, which protects only spawned cells)
#SINK_SPAWN_NO_MERGE            # never merge spawned jet/wind cells, in either direction (compare merged vs unmerged outflows). Diagnostic: removes retirement, so cell counts grow without bound
# ----- spawned-cell retirement checks default on with the STARFORGE protostellar model and for Type-4 ejecta. Each has an opt-out.
#SINK_SPAWN_MERGE_WHEN_AMBIENT  # retire a spawned jet/wind cell only once it is subsonic and thermally equilibrated with the non-spawned gas around it, not merely subsonic wrt its merge target. auto-set with the STARFORGE protostellar model
#SINK_SPAWN_MERGE_MAX_THERMAL_CONTRAST=(1.0)  # max |ln(u_cell/u_ambient)| for a spawned cell to count as having joined the ambient medium
#SINK_SPAWN_MERGE_ANY_NEIGHBOR  # disable the default ambient retirement check where STARFORGE or FIRE Type-4 ejecta enable it
#MERGE_SPLIT_LIMIT_KINETIC_DISSIPATION  # never retire a spawned cell into a target if that would thermalize the majority of the energy involved, which is an unresolved shock. auto-set with the STARFORGE protostellar model
#MERGE_SPLIT_MAX_KINETIC_DISSIPATION_FRACTION=(0.5)  # max KE_com/(KE_com+E_light) allowed by the above; lower is stricter (~0.34 is Mach 1 on the lighter cell)
#MERGE_SPLIT_ALLOW_KINETIC_DISSIPATION  # disable the default kinetic retirement check where STARFORGE or FIRE Type-4 ejecta enable it
#PARTICLE_EXCISION                 # enable dynamical excision (remove particles within some radius)
#MERGE_SPLIT_HARDCODE_MAX_MASS=(1.0e-6)   # manually set maximum mass for particle merge-split operations (in code units): useful for snapshot restarts and other special circumstances
#MERGE_SPLIT_HARDCODE_MIN_MASS=(1.0e-7)   # manually set minimum mass for particle merge-split operations (in code units): useful for snapshot restarts and other special circumstances
#MHD_CONSERVE_B_ON_REFINEMENT      # redefine B after density step after a refinement/de-refinement operation so as to exactly conserve "B" between the steps, as compared to conserving the code "VB" between the steps [the default conserved integrated quantity]
# --------------------
# ----- Radiation-Hydrodynamics Special Options for Test Problems + Disabled or Other Special Features
#RT_DISABLE_UV_BACKGROUND          # disable external UV background in cooling functions (to isolate pure effects of local RT, or if simulating the background directly)
#RT_SEPARATELY_TRACK_LUMPOS        # keep luminosity vs. mass positions separate in tree. not compatible with Tree-PM mode, but it can be slightly more accurate and useful for testing in tree-only mode with LEBRON or OTVET algorithms.
#RT_HYDROGEN_GAS_ONLY              # sets hydrogen fraction to 1.0 (used for certain idealized chemistry calculations)
#RT_TIMESTEP_LIMIT_RECOMBINATION   # limit timesteps to the explicit recombination time when transporting ionizing photons. note our chemistry solvers are all implicit and can handle larger timesteps, but no gaurantee of transport accuracy for much larger steps since opacities depend on ionization states.
#RT_ENHANCED_NUMERICAL_DIFFUSION   # option which increases numerical diffusion, to get smoother solutions (akin to using HLL instead of HLLC+E fluxes), if desired; akin to slopelimiters~0 model
#RT_COMPGRAD_EDDINGTON_TENSOR      # forces computation of eddington tensor even when not needed by the code
#RT_REINJECT_ACCRETED_PHOTONS      # when sink particles are used, photons lost when a gas cell is accreted are reinjected into the lowest-energy frequency bin on the following photon injection from that sink
#RT_ILIEV_TEST1                         # test problem (Iliev et al. 2006 test 1, test/iliev_test1): type-4 sources emit 5e48 ionizing photons/s (single-band H0) and the photoionization chemistry uses rates at a fixed 1e4 K
# --------------------
# ----- Sink particle/sink particle special options
#SINK_WIND_SPAWN_SET_BFIELD_POLTOR  # set poloridal and toroidal magnetic field for spawn particles (should work for all particle spawning). Cite Su et al., arXiv:2102.02206, for methods.
#SINK_WIND_SPAWN_SET_JET_PRECESSION # manually set precession in parameter file (does not work for cosmological simulations).  Cite Su et al., arXiv:2102.02206, for methods.
#SINK_RIAF_SUBEDDINGTON_MODEL=(0.01) # modular low-Eddington radiative-efficiency and jet/outflow prescription; the value is the transition in mdot/mdot_crit. Cite Hopkins et al., arXiv:2611.38339, for the resolved low-Eddington regime; the sub-grid prescription remains specialized.
#SINK_TEST_WIND_MIXED_FASTSLOW=(1.e5) # specialized mixed slow-wind/fast-jet model: each fast cell has 1/100 the mass of a slow cell and this speed in km/s. Cite Hopkins et al., arXiv:2611.38339, for resolved multi-regime outflows.
#SINK_SCALE_SPAWNINGMASS_WITH_INITIALMASS # rescale the cell spawning mass criterion to scale with the initial sink mass for any sink and sink feedback model (instead of setting the spawning mass to a fixed universal constant in code units).
#SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA # modifies SINK_SEED_FROM_LOCALGAS to require that the local acceleration scale (including all mass/gravity sources) exceeds the critical value defined in arXiv:2103.10444. cite that paper for implementation
#SINK_INTERACT_ON_GAS_TIMESTEP      # perform the sink's gas interactions (neighbor search, accretion, feedback) only once about half the shortest neighboring-gas timestep has elapsed since the last ones, using the accumulated interval as their timestep
#SINK_GRAVCAPTURE_FIXEDSINKRADIUS   # uses a fixed sink radius for gravitational capture/accretion onto sink particles, taken to be the force softening kernel radius of the sink particle
#SINGLE_STAR_FB_TIMESTEPLIMIT       # limit the timesteps in gas cells potentially interacting with sink particles in the SINGLE_STAR modules, so that they cannot take timesteps large compared to quantities like the time for jets/winds to cross from the sink to the gas cell
#DISABLE_SINK_MERGERS             # never merge two sink particles, whatever the pair satisfies otherwise
# --------------------
# ----- Cosmic ray special options
#CRFLUID_ALT_SPECTRUM_SPECIALSNAPRESTART=1  # allows restart from a snapshot (flag=2) where single-bin CR model was used, for runs with CR spectra: the spectra are populated with the energy of the single-bin snapshot and fixed initial spectral shapes/ratios
#CRFLUID_ALT_DISABLE_LOSSES         # turn off CR heating/cooling interactions with gas (catastrophic losses, hadronic interactions, etc; only adiabatic/D:GradU work terms remain)
#CRFLUID_ALT_REACCEL_ONLY_DIFFUSIVE # replaces the correct form of the re-acceleration terms calculated from the focused CR transport equation with the more ad-hoc diffusive re-acceleration assumption that CR scattering/diffusion is dominated by an undamped, perfectly-symmetric, isotropic extrinsic turbulent cascade (not likely valid below ~TeV), following e.g. Drury+Strong 2017A&A...597A.117D; requires CRFLUID_EVOLVE_SPECTRUM.
#CRFLUID_ALT_VARIABLE_RSOL          # allows a variable (CR energy-dependent) reduced speed of light to be used for CRs, which is set in the function return_CRbin_M1speed defined by the user. cite Hopkins et al. 2021, arXiv:2103.10443
# --------------------
# ----- FIRE and STARFORGE sub-module special options
#GALSF_FB_FIRE_RPROCESS             # optional module to inject some tracers representing R-process or S-process or any other species into the system, with an arbitrary yield or rate model. designed to be customized
#FIRE_SNE_ENERGY_METAL_DEPENDENCE_EXPERIMENT=0 # experiment with modified supernova energies as a function of metallicity - freely modify this module as desired. used for numerical experiments only.
#SINGLE_STAR_AND_SSP_HYBRID_MODEL=1 # cells with mass less than this (in solar) are treated with the single-stellar evolution models, larger mass with ssp models. needs user to specify a refinement criterion, and a criterion for when one module or another will be used. still in testing.
#SINGLE_STAR_AND_SSP_HYBRID_MODEL_DEFAULTS=1 # uses default settings for SINGLE_STAR_AND_SSP_HYBRID_MODEL=SINGLE_STAR_AND_SSP_HYBRID_MODEL_DEFAULTS (plus lots of other flag settings) from zoom-in experiments around special particles
#SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM   # custom nuclear zoom-in/re-simulation module centered on special particles. Cite Hopkins et al., arXiv:2611.38339; contact the developers before adapting it to a new application.
#SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR # derive refinement anchor 0 from IC particles with RefinementFlag=1: value 1 follows their mass-weighted COM, value 2 follows the densest tagged gas cell. Requires SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM. Cite Hopkins et al., arXiv:2611.38339.
#USE_TIMESTEP_DILATION_FOR_ZOOMS    # timestep-dilation framework whose spatial profile must be supplied by the application; the nuclear-zoom module provides one. Cite Hopkins & Most, arXiv:2510.09756, and Hopkins et al., arXiv:2611.38339.
#STARFORGE_GMC_TURBINIT=1           # special flag for custom ICs behavior in star formation simulations for turbulent clouds. adds an analytic uniform sphere harmonic potential + r^-3 halo outside to confine stirred turbulent gas, during the 'stirring' phase. cite Lane et al., 2022MNRAS.510.4767L
#STARFORGE_FILAMENT_TURBINIT        # special flag for custom ICs behavior in star formation simulations for turbulent clouds. adds an analytic potential of an finitite cylinder with a Plummer density profile, truncated at the ends of the cylinder, to confine stirred turbulent gas, during the 'stirring' phase. set STARFORGE_FILAMENT_MASS, _RADIUS and _LENGTH (code units) here as well. cite Lane et al., 2022MNRAS.510.4767L
#STARFORGE_FEEDBACK_TRACERS         # passive tracer fields for the three feedback channels (0=jets, 1=winds, 2=SNe); on automatically with STARFORGE jets/winds/SNe
#SINGLE_STAR_FB_SNE_N_EJECTA_QUADRANT=2  # determines the maximum number of ejecta particles spawned per timestep in the supernova shell approximation for spawning. only needs to be modified for testing purposes.
#DISABLE_HERMITE_INTEGRATION    # negate the HERMITE_INTEGRATION that SINGLE_STAR_STARFORGE_DEFAULTS would otherwise switch on, leaving sinks on plain KDK leapfrog. Useful as a convergence control, leapfrog being 2nd order.
#SINGLE_STAR_FB_WINDS_TEST_MODE=1        # pin the jets/winds discrete-spawn channel (1=winds spawn, 2=winds injected continuously) instead of letting the momentum-rate comparison choose, to exercise one injection path on its own
#SINGLE_STAR_FB_JETS_TEST_FIXED_Z          # TESTING ONLY: launch spawned jets along +/-z instead of the accreted angular-momentum axis, so a launch geometry can be checked against a known direction. Not physical for production.
#SINGLE_STAR_FB_WINDS_TEST_MDOT=1e-7                 # TESTING ONLY: hard-code the stellar wind mass-loss rate [Msun/yr] instead of taking it from the stellar evolution model, for controlled wind tests.
#SINGLE_STAR_FB_WINDS_TEST_LUMINOSITY=1e36           # TESTING ONLY: hard-code the wind luminosity [erg/s]; with SINGLE_STAR_FB_WINDS_TEST_MDOT this sets the wind speed via L_w=(1/2) Mdot v_w^2.
# --------------------
# ----- Dust grain/particulate/aerosol module special options
#GRAIN_RDI_TESTPROBLEM             # top-level flag to enable a variety of test problem behaviors, customized for the idealized studies of dust dynamics in Moseley et al 2019MNRAS.489..325M, Seligman et al 2019MNRAS.485.3991S, Steinwandel et al arXiv:2111.09335, Ji et al arXiv:2112.00752, Hopkins et al 2020MNRAS.496.2123H and arXiv:2107.04608, Squire et al 2022MNRAS.510..110S. Cite these if used.
#GRAIN_RDI_TESTPROBLEM_ACCEL_DEPENDS_ON_SIZE    # Make the idealized external grain acceleration grain size-dependent; equivalent to assuming an absorption efficiency Q=1. Cite GRAIN_RDI_TESTPROBLEM papers.
#GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION # Enables idealized radiation injection by a source population designed to set up outflow test problems with live radiation-hydrodynamics as in Hopkins et al., arXiv:2107.04608. Cite that paper if this module is used.
#IO_DUST_NOT_IN_ICFILE              # special flag needed if restarting from a snapshot (flag=2) with no dust. Will set dust species via params arguments and assume an MRN size distribution, if GALSF_ISMDUSTCHEM_MODEL is active 
# --------------------
# ----- MPI & Parallel-FFTW De-Bugging
#DOUBLEPRECISION_FFTW               # FFTW in double precision to match libraries
# --------------------
# ----- Load-Balancing
# (ALLOW_IMBALANCED_GASPARTICLELOAD is retired and has no effect: the gas-cell capacity always follows the particle capacity, so the load-balancing freedom it used to enable is unconditional. A run with no gas allocates no gas-cell storage at all.)
#DOMAIN_TARGET_PARTICLES_PER_SEGMENT=10000 # particles per Peano-Hilbert segment that the automatic segment count aims for (see DOMAIN_SEGMENTS_SCALE). The default suits strongly clustered problems; a nearly uniform problem with many particles per rank (around a million or more) can run faster with far fewer, larger segments (e.g. 100000). DOMAIN_MIN_SEGMENTS_PER_RANK=1, DOMAIN_MAX_SEGMENTS_PER_RANK=256 and DOMAIN_MIN_TOPLEAVES_PER_RANK=16 may be set the same way.
#DOMAIN_MAX_REQUESTED_TOPLEAVES=131072 # most top-tree leaves the automatic choice may ask for in total, summed over all ranks. Every rank holds the whole top tree, so its memory and build cost follow this total, which the default segment count makes grow with the particle count. Acts only on very large problems (around a billion particles and up) and, through the per-rank leaf floor, above 8192 ranks; achieved leaves can exceed the request several-fold because refinement splits eight ways. See the FAQ "Running Very Large Problems on Many Tasks".
#DOMAIN_TOPTREE_REFINEMENT_SCALE=1 # scale how finely the top tree is refined, relative to the number of domain segments it has to fill. Values below 1 are clamped away, since a top tree with fewer leaves than segments cannot be assigned. The effect on run time is much weaker than DOMAIN_SEGMENTS_SCALE.
#DOMAIN_NO_LIGHTWEIGHT_REPARTITION # force a full domain decomposition every time one is triggered. By default the code instead rebalances the load while reusing the existing top-level tree whenever a full decomposition was not actually required, which is much cheaper. Only set this if a run needs the top tree rebuilt every time.
####################################################################################################




####################################################################################################-
####################################################################################################-
##-
##- LEGACY CODE & PARTIALLY-IMPLEMENTED FEATURES: BEWARE EVERYTHING BELOW THIS LINE !
##-
####################################################################################################-
####################################################################################################-

####################################################################################################-
#-------------------------------- misc dev flags needing to be incorporated here (in testing)
#DILATION_FOR_STELLAR_KINEMATICS_ONLY       #- stellar-only timestep dilation for dense bound star clusters or galactic nuclei. Without SPECIAL_POINT_MOTION or SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM, estimates each Type-4 star's local bound stellar frame during the gravity tree walk, dilating internal relative kinematics while keeping bulk orbital motion and stellar feedback/evolution on the physical clock. Cite Hopkins & Most, arXiv:2510.09756.
####################################################################################################-

