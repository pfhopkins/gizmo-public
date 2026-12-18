#ifndef ALLVARS_H
#include "../declarations/allvars.h"
#endif
#include <stdint.h>
#include <string.h>
#include "../gravity/forcetree.h"
#include "../domain/domain.h"
#ifdef COOLING
#include "../cooling/cooling.h"
#endif
#ifdef SINK_PARTICLES
#include "../sinks/sink.h"
#endif

/*! declarations of functions throughout the code */
/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * (adding/removing routines as necessary)
 * by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */


void write_header_attributes_in_hdf5(hid_t handle, const long long *npart_this_file);
int read_header_attributes_in_hdf5(char *fname, int check_units = 0);   /* 0 on success; 1/2 if the file or its Header group cannot be opened; 3 on unit mismatch when check_units != 0 and RestartFlag == 2 */

void output_compile_time_options(void);
const char *compile_time_config_literal(void);              /* the Config.sh lines, one per line */
const char *compile_time_effective_options(void);           /* every option defined in the build, NAME or NAME=value, one per line */
unsigned long long compile_time_effective_options_fnv1a64(void);
const char *compile_time_compiler_version(void);
unsigned long long executable_fnv1a64(void);
long long executable_size_in_bytes(void);

void report_pinning(void);
void pin_to_core_set(void);
void get_core_set(void);

void init_turb(void);
void set_turb_ampl(void);
int new_turbforce_needed_this_timestep(void);
void add_turb_accel(void);
void turb_accel_refresh_for_new_step(int i, integertime ti_previous_step_start);
void log_turb_temp(void);
uint64_t particle_event_rng_key(int i);
uint64_t single_star_draw_rng_key(int i);
int spawn_star_from_gas(int i, double mass_of_star, int stars_spawned);
#ifdef GALSF_RESOLVEDISM_SAMPLE_IMF
void single_star_attach_to_new_star(int i_star, int i, double M_drawn);
double single_stars_collect_gas(long long tot_spawned, long long tot_awaiting_gas_collection);
#endif
double single_star_random_number(int i, uint64_t site_salt, uint64_t event, uint64_t draw_index);
double particle_random_number(int i, uint64_t site_salt, uint64_t event, uint64_t draw_index);
double mpi_report_comittable_memory(long long BaseMem, int verbose);
int report_node_memory_headroom(long long *avail_kb, long long *commit_headroom_kb);
long long gizmo_cgroup_headroom_bytes(void);
int gizmo_node_headroom_admits(long long bytes_this_rank);
int gizmo_node_headroom_admits_frac(long long bytes_this_rank, double max_fraction);
int gizmo_device_has_room(size_t bytes, double fraction);
int gizmo_tree_speculative_grow_fits(size_t host_bytes, size_t dev_bytes);
void gizmo_kept_list_grow(long long delta_bytes);
void gizmo_kept_list_note_refused(long long bytes);
long long report_comittable_memory(long long *MemTotal,
                                   long long *Committed_AS,
                                   long long *SwapTotal,
                                   long long *SwapFree);

void merge_and_split_particles(void);
int does_particle_need_to_be_merged(int i);
int does_particle_need_to_be_split(int i);
double target_mass_renormalization_factor_for_mergesplit(int i, int split_key);
#if defined(FIRE_SUPERLAGRANGIAN_JEANS_REFINEMENT) || defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
int check_if_sufficient_mergesplit_time_has_passed(int i);
int is_particle_a_special_zoom_target(int i);
#endif
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR
void update_tag_anchor_refinement_center(void);
#endif
int merge_particles_ij(int i, int j, double target_share = -1);
int split_particle_i(int i, int n_particles_split, double r_near);
#ifdef GALSF /* star-forming builds: child numbers unique within an ID however many children, checked at start-up */
void assign_child_identity(int i, int j);
void report_child_identity_top_bit(void);
void check_child_identities(void);
#else /* other builds keep trunk's child numbers and have no start-up check */
inline void check_child_identities(void) {}
#endif
#ifdef KEEP_CHILD_IDS_IN_ICS
#define KEEP_CHILD_IDS_FROM_FILE 1 /* a fresh start reads child numbers and generations from the file */
#else
#define KEEP_CHILD_IDS_FROM_FILE 0
#endif
void do_first_halfstep_kick(void);
void do_second_halfstep_kick(void);
/* routine to invert square matrices of side Ndims x Ndims, used in a number of places in code for e.g. gradients, etc.
   Callable on host and device, so the per-particle solvers that use it run unchanged in either place. */
GIZMO_GPU_FUNCTION static inline double matrix_invert_ndims(Mat3<double>& T, Mat3<double>& Tinv)
{
    double FrobNorm = T.frobenius_norm_sq(); /* Frobenius norm of T */
    Tinv = Mat3<double>{}; /* initialize Tinv to null */
#if (NUMDIMS==1) /* one-dimensional case */
    double detT = T[0][0]; if((detT != 0) && !isnan(detT)) {Tinv[0][0] = 1./detT;} else {Tinv[0][0]=1;} /* only one non-trivial element in 1D! */
#elif (NUMDIMS==2) /* two-dimensional case */
    double detT = T[0][0]*T[1][1] - T[0][1]*T[1][0];
    if((detT != 0) && !isnan(detT))
    {
        Tinv[0][0] =  T[1][1] / detT; Tinv[0][1] = -T[0][1] / detT;
        Tinv[1][0] = -T[1][0] / detT; Tinv[1][1] =  T[0][0] / detT;
    }
#else /* three-dimensional case */
    double detT = T.invert(Tinv);
#endif
    double FrobNorm_inv = Tinv.frobenius_norm_sq(); /* Frobenius norm of inverse matrix */
    double ConditionNumber = DMAX( sqrt(FrobNorm*FrobNorm_inv) / NUMDIMS , 1 ); /* this = sqrt( ||T^-1||*||T|| ) :: should be ~1 for a well-conditioned matrix */
    (void)detT;
    return ConditionNumber;
}
/* legacy overload accepting raw arrays -- forwards to the Mat3 version */
GIZMO_GPU_FUNCTION static inline double matrix_invert_ndims(double T[3][3], double Tinv[3][3])
{
    return matrix_invert_ndims(*reinterpret_cast<Mat3<double>*>(T), *reinterpret_cast<Mat3<double>*>(Tinv));
}
#ifdef HERMITE_INTEGRATION
GIZMO_GPU_FUNCTION int eligible_for_hermite(int i, struct particle_data *pp); /* definition in core/timestep_functions.h (single source of truth) */
void do_hermite_prediction(void);
void do_hermite_correction(void);
#endif
#ifdef ADAPTIVE_TREEFORCE_UPDATE
int needs_new_treeforce(int i);
#endif
int gravity_treewalk_candidate_prewalk(int i, int ii); /* SSOT: active particle i (at position ii in ActiveParticleList) will receive a real gravity tree walk this step (LET consumer) */
#ifdef ADAPTIVE_TREEFORCE_UPDATE
void gravity_freeze_treeforce_candidates(void); /* freeze needs_new_treeforce() for the whole gravity_tree() call, before any walk mutates its inputs */
int gravity_treeforce_candidate_frozen(int ii);
#endif
void find_timesteps(void);
#ifdef GALSF
void compute_stellar_feedback(void);
#endif
void compute_hydro_densities_and_forces(void);
void compute_grav_accelerations(void);

GIZMO_GPU_FUNCTION void calculate_and_assign_nonideal_mhd_coefficients(int i, struct particle_data *pp, struct gas_cell_data *cell);
void calculate_and_assign_conduction_and_viscosity_coefficients(int i, struct particle_data *pp, struct gas_cell_data *cell);
#ifdef TURB_DIFFUSION
void calculate_and_assign_turbulent_diffusion_coefficients(int i, struct particle_data *pp = P, struct gas_cell_data *cell = CellP);
#endif

void interpolate_fluxes_opacities_gasgrains(void);
#if defined(RT_OPACITY_FROM_EXPLICIT_GRAINS)
double return_grain_extinction_efficiency_Q(int i, int k_freq);
#endif
int powerspec_turb_find_nearest_evaluate(int target, int mode, int *nexport, int *nsend_local);
void powerspec_turb_calc_dispersion(void);
double powerspec_turb_obtain_fields(void);
void powerspec_turb_save(char *fname, double *disp);
void powerspec_turb_collect(void);
void powerspec_turb(int filenr);
void compute_additional_forces_for_all_particles(void);


void set_cosmo_factors_for_current_time(void);
void drift_extra_physics(int i, integertime tstart, integertime tend, double dt_entr);

void set_non_standard_physics_for_current_time(void);
void calculate_non_standard_physics(void);
void compute_statistics(void);
void execute_resubmit_command(void);
void make_list_of_active_particles(void);
void domain_reset_work_history(void);
void domain_clear_work_history(int i);
void domain_record_step_work(int i);
void domain_arm_step_prepay(int on);
void domain_merge_work_history(int i, int j);
void output_extra_log_messages(void);


/*! Particles per rank in a balanced split, ROUNDED UP.  A rank has to be able to hold the larger
    side of a split that does not divide evenly, so the ceiling is the balanced count -- truncating
    it throws away the remainder before PartAllocFactor is applied, which is invisible at large N
    and is the whole budget at small N (3 particles on 2 ranks truncates to 1, and no split of 3
    fits in 1).  Both places that derive the per-rank assignment cap call this. */
static inline long long balanced_particles_per_rank(long long total, int ntask)
{
    if(ntask <= 0) {return total;}
    return total / (long long) ntask + ((total % (long long) ntask) != 0);   /* not (total+ntask-1)/ntask, which can overflow */
}

static inline double WRAP_POSITION_UNIFORM_BOX(double x)
{
    while(x >= All.BoxSize) {x -= All.BoxSize;}
    while(x < 0) {x += All.BoxSize;}
    return x;
}

/* DMAX/DMIN/IMAX/IMIN are now macros in macros.h (GPU-safe, no linkage issues). */
GIZMO_GPU_FUNCTION static inline double MINMOD(double a, double b) {return (a>0) ? ((b<0) ? 0 : DMIN(a,b)) : ((b>=0) ? 0 : DMAX(a,b));}
/* special version of MINMOD below: a is always the "preferred" choice, b the stability-required one. here we allow overshoot, just not opposite signage */
GIZMO_GPU_FUNCTION static inline double MINMOD_G(double a, double b) {return a;}
/* the smaller of two domain-work timebin keys (P[].MinGravWorkBin and its siblings), where -1 means none recorded */
GIZMO_GPU_FUNCTION static inline signed char min_work_bin(signed char a, signed char b) {return (a < 0) ? b : ((b < 0) ? a : ((a < b) ? a : b));}
/* the positive P[].wakeup flag a particle active in timebin `bin` leaves on a neighbour it must wake (0 means none, -1 a wake-up
   without a requested bin), and its inverse. The flag grows as the bin shrinks, so that every place requests meet -- device atomics,
   ghost write-back, feedback accumulators -- keeps the request of the neighbour with the SHORTEST step by taking the maximum: the
   woken particle's step is limited relative to its fastest neighbour. Flags run from 1 (bin TIMEBINS-1) to TIMEBINS (bin 0). */
GIZMO_GPU_FUNCTION static inline int wakeup_flag_from_timebin(int bin) {return TIMEBINS - bin;}
GIZMO_GPU_FUNCTION static inline int wakeup_timebin_from_flag(int flag) {return TIMEBINS - flag;}
#ifdef MAGNETIC
/* Shared magnetic-field face-limiter mode for hydro reconstruction and MG divergence-projection assembly.
   On MG-solve steps (skip_mg_solve == 0) and rejected-solve steps (skip_mg_solve == 2), constrained-gradient
   fitting did not run, so use the standard bounded limiter (mode 1) identically in both mg_gradient_correction.cc
   and hydro_core_meshless_functions.h. On non-solve CG steps (skip_mg_solve == 1), preserve mode -1 when both
   cells have FlagForConstrainedGradients != 0. */
GIZMO_GPU_FUNCTION static inline int mhd_B_face_limiter_mode(int flag_cg_i, int flag_cg_j, int skip_mg_solve)
{
#ifdef MHD_MODIFIED_GRADIENT
    if((skip_mg_solve != 1) || (flag_cg_i == 0) || (flag_cg_j == 0)) {return 1;}
    return -1;
#elif defined(MHD_CONSTRAINED_GRADIENT)
    (void)skip_mg_solve;
    if((flag_cg_i == 0) || (flag_cg_j == 0)) {return 1;}
    return -1;
#else
    (void)flag_cg_i; (void)flag_cg_j; (void)skip_mg_solve;
    return 1;
#endif
}
#endif
#ifdef MHD_MODIFIED_GRADIENT
/* The MG face shift factor kappa: the correction moves both states of a face by (c_j - c_i) kappa A, and that face's coefficient in
   the solve is kappa |A|^2, so the solve minimises sum_faces (flux change)^2 / (kappa |A|^2). By default kappa = r^2/8 (Tu et al.).
   Under MHD_MODIFIED_GRADIENT_RELATIVE_FIELD_WEIGHT, kappa = B_e^2 / <|B|^2> + 0.01, with B_e = (|B_i| + |B_j|)/2 the symmetric pair
   field scale of the two cells (not a reconstructed face field) and <|B|^2> the mean over the cells of the solve (inv_mean_Bsq is its
   inverse, 0 if the field is zero everywhere): the solve then minimises the flux changes relative to the symmetric field-flux scale
   |A| B_e (not the normal flux |B.A|), with a floor of 0.1 times the rms field. Dividing by <|B|^2> leaves the correction (c kappa) unchanged in
   exact arithmetic but makes the coefficients independent of the field's units and amplitude. Bsq_i and Bsq_j are the cells' |B|^2.
   Every consumer (the solve's coefficients, the hydro face shift, the constrained-gradient face sum, the envelope cap) calls this. */
GIZMO_GPU_FUNCTION static inline double mg_face_shift_factor(double r2, double Bsq_i, double Bsq_j, double inv_mean_Bsq)
{
#ifdef MHD_MODIFIED_GRADIENT_RELATIVE_FIELD_WEIGHT
    double Bmag_i = sqrt(Bsq_i), Bmag_j = sqrt(Bsq_j);
    (void)r2;
    return 0.25 * (Bmag_i + Bmag_j) * (Bmag_i + Bmag_j) * inv_mean_Bsq + 0.01;
#else
    (void)Bsq_i; (void)Bsq_j; (void)inv_mean_Bsq;
    return 0.125 * r2;
#endif
}
/* c_j - c_i of the last applied MG solve on a face, as the face applies it. Each connected piece of that solve fixed its
   own constant in c, so the difference is defined only between cells that shared a piece; across pieces (two cells that
   have come into contact since), or for a cell with no MG state (token 0), the face takes no MG correction. On a step
   without the solve the cells have moved since c was computed, so the correction flux |c_j - c_i| kappa |A|^2 through the
   face (kappa = mg_face_shift_factor at the current geometry and field) is capped at the smaller envelope of its two cells,
   the largest flux each put through any of its faces at the solve: a reused correction never exceeds what the solve itself
   applied. A cell with no envelope (0) takes none. Hydro and the constrained-gradient face sum both call this, so they apply
   the same correction. */
GIZMO_GPU_FUNCTION static inline double mg_face_coefficient_difference(double c_i, long long piece_token_i, double envelope_i,
                                                                       double c_j, long long piece_token_j, double envelope_j,
                                                                       double face_shift_factor, double face_area_sq, int without_solve)
{
    if((piece_token_i == 0) || (piece_token_i != piece_token_j)) {return 0.0;}
    double dc = c_j - c_i;
    if(without_solve) {
        double flux = fabs(dc) * face_shift_factor * face_area_sq, envelope = (envelope_i < envelope_j) ? envelope_i : envelope_j;
        if(flux > envelope) {dc *= (envelope > 0) ? envelope / flux : 0.0;}
    }
    return dc;
}
#endif

/* Whether a position lies outside the extent the domain was built on (DomainCorner, DomainLen). A Peano
   key is the mantissa of (Pos-DomainCorner)/DomainLen + 1, which encodes the position only while that
   sum is in [1,2) on every axis; outside it the key names some other cell. The test is put to the sum
   the key is read from, not to the fraction, because rounding can carry a fraction just below 1 up to 2.
   A non-finite coordinate, or no extent yet (DomainLen 0), counts as outside. */
GIZMO_GPU_FUNCTION static inline int position_outside_domain_extent(double x, double y, double z,
    double corner_x, double corner_y, double corner_z, double domain_len)
{
    if(!(domain_len > 0)) {return 1;}
    const double key_x = (x - corner_x) / domain_len + 1.0, key_y = (y - corner_y) / domain_len + 1.0, key_z = (z - corner_z) / domain_len + 1.0;
    return !(key_x >= 1.0 && key_x < 2.0 && key_y >= 1.0 && key_y < 2.0 && key_z >= 1.0 && key_z < 2.0);
}

/* Thermal soundspeed squared, and temperature, for a specific internal energy carried by something
   that is NOT a gas cell: a grain moving through gas, or a sink reporting on the gas around it.
   These callers hold an energy but have no cell of their own, so there is no composition to read,
   and an ideal fully-ionized gas is assumed. Do NOT reach for the gas-cell versions with a non-gas
   index -- the cell entry for such a particle is never filled, so its composition is meaningless. */
GIZMO_GPU_FUNCTION static inline double soundspeed2_from_u_nongas(double u) {return GAMMA_DEFAULT * (GAMMA_DEFAULT - 1.) * u;}
GIZMO_GPU_FUNCTION static inline double temperature_from_u_nongas(double u) {return MEAN_MOLECULAR_WEIGHT_DEFAULT * (GAMMA_DEFAULT - 1.) * U_TO_TEMP_UNITS * u;}

/* Approximate mean molecular weight of the gas surrounding a grain. A grain has no cell of its own,
   so this stands in for the composition a cell would carry.
   Without chemistry there is nothing to estimate from, and the value must instead MATCH the one the
   gas cells themselves were given, or the soundspeed rebuilt from the interpolated temperature will
   not agree with the gas it came from. So that case returns MEAN_MOLECULAR_WEIGHT_DEFAULT, the same
   constant the cells use, and the two cancel exactly whatever the user sets it to.
   With chemistry, the interpolated temperature and ionized fraction give a real estimate. The
   molecular fraction is a crude temperature scaling, which is ample here: this feeds drag
   coefficients and sputtering rates, not a thermodynamic solve. The coefficients reproduce the
   standard solar-composition limits -- 1.25 neutral atomic, 0.56 fully ionized, 2.32 fully
   molecular. A negative f_ion means no fraction was available and returns the molecular value. */
GIZMO_GPU_FUNCTION static inline double molecular_weight_estimator_for_gas_around_grain(double gas_temperature, double f_ion)
{
#if !defined(COOLING)
   return MEAN_MOLECULAR_WEIGHT_DEFAULT; /* in this case return the default constant value in the code, as the functions below only make sense for runs with the COOLING physics enabled */
#else
    if(!(f_ion >= 0)) {return MEAN_MOLECULAR_WEIGHT_MOLECULAR;}
    double f_i = DMAX(0., DMIN(1., f_ion));
    double f_mol = exp(-DMIN(40., DMAX(0., gas_temperature) / 100.));
    f_mol = DMIN(f_mol, 1. - f_i); /* molecular and ionized are exclusive; the fit is only sensible where they do not overlap */
    return 1. / DMAX(0.1, 0.80125 + f_i - 0.37 * f_mol);
#endif
}
/* the squared thermal sound speed of the gas around a grain, from its carried temperature and ionized fraction */
GIZMO_GPU_FUNCTION static inline double gas_soundspeed2_around_grain(double gas_temperature, double f_ion)
{
    return GAMMA_DEFAULT * gas_temperature / (molecular_weight_estimator_for_gas_around_grain(gas_temperature, f_ion) * U_TO_TEMP_UNITS);
}

static inline double c_light_code_reduced(int k_freq, struct particle_data *pp, struct gas_cell_data *cell) {
#if defined(RT_FLUXLIMITER)
    return C_LIGHT_CODE;
#else
    return RT_SPEEDOFLIGHT_REDUCTION * C_LIGHT_CODE;
#endif
}
static inline double rsol_correction_factor_for_velocity_terms(int k_freq, struct particle_data *pp, struct gas_cell_data *cell) {return RT_SPEEDOFLIGHT_REDUCTION;}

/* Gravitational softening kernel radius of particle p: the value cached by
 * compute_all_force_softening(). The _P form is the single source of truth and is
 * callable from device code; the host entry point in gravity/forcetree.cc forwards
 * to it so the ~40 existing call sites are unchanged. */
GIZMO_GPU_FUNCTION inline double ForceSoftening_KernelRadius_P(int p, const struct particle_data *pp) {return pp[p].ForceSoftening;}
double ForceSoftening_KernelRadius(int p);
double compute_force_softening_kernel_radius(int p); /* internal: source-of-truth softening computation */
void   compute_all_force_softening(int mode);        /* mode=0 active-only; mode=1 all NumPart (init/restart) */
int    gpu_compute_all_force_softening(int mode);    /* device sweep for compute_all_force_softening(); 1 if handled on GPU, 0 to fall back */
GIZMO_GPU_FUNCTION inline double sigmoid_sqrt(double x) {return 0.5*(1 + x/sqrt(1+x*x));} /* inline for GPU single-TU; definition also in global.cc for non-GPU TUs */

/* SSOT for "is this particle TYPE a stellar feedback/source candidate": type 4 is
   always a 'star'; in non-cosmological runs types 2/3 too, EXCEPT in nuclear-zoom /
   Jeans-refinement / grain-fluid builds where those types are reserved for
   non-stellar roles (analytic-BH anchor; grains, GRAIN_PTYPES defaults to type 3).
   Callers apply their own Mass>0 / KernelRadius>0 / age guards on top. */
/*! Transient claim token for the claim-then-consume protocols (sink accretion/merger, grain
 *  coagulation): which particle has claimed a given particle this step. It replaces the particle ID
 *  there, which cannot do the job -- IDs repeat (every spawned wind cell carries one stamped value,
 *  and an input can hold duplicates), so two claimants sharing an ID were indistinguishable to the
 *  claim, the owner match and the cross-rank arbitration alike.
 *
 *  The owning rank and the slot the claimant occupies on it are EXACTLY unique for a given particle
 *  layout, so no hashing and no collision handling are needed. The token is formed on the owner and
 *  carried in the transported record, so a remote evaluation compares the same value; it stays valid
 *  because nothing reorders particles between the pass that writes a claim and the pass that
 *  consumes it. The +1 keeps it clear of the 0 that means "unclaimed".
 *
 *  It is a token, NOT an identity: P[].ID remains what identifies a particle for physics and output.
 *  Ordering comparisons on it (the arbitration among competing claims) stay well defined, but select
 *  the largest TOKEN rather than the largest ID -- an arbitrary tie-break either way. */
GIZMO_GPU_FUNCTION static inline MyIDType gizmo_claim_token(int owner_task, int owner_slot)
{
    return (MyIDType)1 + (((MyIDType)(unsigned int)owner_task << 32) | (MyIDType)(unsigned int)owner_slot);
}

GIZMO_GPU_FUNCTION static inline int is_galsf_stellar_candidate_type(int type, int comoving_on)
{
    if(type == 4) {return 1;}
#if !defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM) && !defined(FIRE_SUPERLAGRANGIAN_JEANS_REFINEMENT) && !defined(GRAIN_FLUID)
    if(comoving_on == 0 && (type == 2 || type == 3)) {return 1;}
#endif
    return 0;
}
/* velocity_gradient_norm is now a member function of gas_cell_data — use cell[i].velocity_gradient_norm() */

/* SSOT for reporting a coordinate: the one place that turns the position a particle is held at
   into the position it is written out at.  Ordinarily they are the same.  Under
   RANDOMIZE_GRAVTREE_PERIODIC the coordinates sit in a frame that moves at every decomposition,
   so the frame offset comes back off here and the result is folded into the box, giving the frame
   the initial conditions were written in.  Every output that reports a position -- snapshots, the
   sink, formation and supernova detail files, the global centre-of-mass and angular-momentum
   diagnostics -- goes through this, so that adding another one is a single call rather than a
   subtraction that is easy to leave out. */
static inline Vec3<double> gizmo_reported_position(const Vec3<MyDouble> &pos)
{
#ifdef RANDOMIZE_GRAVTREE_PERIODIC
    Vec3<double> out = Vec3<double>{(double)pos[0], (double)pos[1], (double)pos[2]} - All.RandomShift;
    const double box[3] = {boxSize_X, boxSize_Y, boxSize_Z};
    for(int k = 0; k < 3; k++)
    {
        while(out[k] < 0) {out[k] += box[k];}
        while(out[k] >= box[k]) {out[k] -= box[k];}
    }
    return out;
#else
    return Vec3<double>{(double)pos[0], (double)pos[1], (double)pos[2]};
#endif
}

/* SSOT for the gas-cell capacity: CellP[] is indexed by the PARTICLE index, so it must
   span the same index range as P[] whenever any gas exists. Imported ghosts are appended
   into that shared index space above the local particles and a gas ghost can land at any
   index in the imported range, so a gas record is reachable at any index P[] can reach.
   A run with no gas anywhere allocates no CellP[] at all. Call this after every change to
   All.MaxPart; never assign All.MaxPartGas directly.

   Whether gas storage exists is a property of the RUN, fixed when the initial conditions were
   read, so it is read from the storage that exists rather than from All.TotN_gas: that count
   falls as gas turns into stars, and a run that converted its last gas cell would otherwise
   lose CellP[] the next time its capacity moved, with no way to get it back. The initial
   conditions are the one place the count IS the right question, since no storage exists yet;
   read_ic seeds it there. resize_particle_storage keeps the same rule for the same reason. */
static inline void gizmo_set_gas_capacity_from_maxpart(void)
{
    All.MaxPartGas = (All.MaxPartGas > 0) ? All.MaxPart : 0;
}

#ifdef BOX_SHEARING
void calc_shearing_box_pos_offset(void);
#endif


/* ngb_treefind_*_targeted decls retired with mesh/ngb.cc */



void set_predicted_quantities_for_extra_physics(int i);
void do_kick_for_extra_physics(int i, integertime tstart, integertime tend, double dt_entr);
#if (SINGLE_STAR_TIMESTEPPING > 0)
#endif

void set_eos_pressure(int i, struct particle_data *pp, struct gas_cell_data *cell);
/* the copies of the evolved state an accepted equation-of-state refresh stands for: the deviatoric stress of a material whose strength
   depends on the refreshed state is then projected onto that strength (refresh_eos_and_project, eos/eos.cc) */
#define STATE_COPY_COMMITTED 1
#define STATE_COPY_PREDICTED 2
void refresh_eos_and_project(int i, int state_copies);
#ifdef HYDRO_GENERATE_TARGET_MESH
/* Declared under the same flag the definitions in eos/eos_functions.h carry: they
   used to be defined unconditionally in eos.cc, so an unguarded declaration would
   now name a symbol that does not exist in builds without the flag. */
GIZMO_GPU_FUNCTION double return_user_desired_target_density(int i, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double return_user_desired_target_pressure(int i, struct particle_data *pp, struct gas_cell_data *cell);
#endif
#ifdef EOS_TILLOTSON
void tillotson_eos_init(void);
#endif
#ifdef EOS_ELASTIC
void solid_material_resolve(void);
void solid_material_check_cells(void);
#endif
#ifdef EOS_ANEOS
#include "../eos/aneos.h"
/* the lowest specific internal energy [code units] at which a cell's material has a valid equation of state at density rho
   [code units]: for a table material, the energy at the table's lowest valid temperature there; 0 (no bound) otherwise */
GIZMO_GPU_FUNCTION static inline double lowest_valid_internal_energy(const struct aneos_table *aneos_tables, int composition_type, double rho)
{
    if(!aneos_tables || eos_branch_of(composition_type) != EOS_BRANCH_ANEOS) {return 0;}
    return aneos_min_specific_energy(aneos_tables, aneos_subindex(composition_type), rho * UNIT_DENSITY_IN_CGS) / UNIT_SPECEGY_IN_CGS;
}
#endif
/* the positivity catch on a specific internal energy update u_old -> u_new: the energy halves when the update would take it
   below half; and where the material has a lowest valid energy u_floor > 0, the result is never below that (0: no bound) */
GIZMO_GPU_FUNCTION static inline double internal_energy_positivity_catch(double u_old, double u_new, double u_floor)
{
    double u = (u_new < 0.5*u_old) ? 0.5*u_old : u_new;
    return (u_floor > 0 && u < u_floor) ? u_floor : u;
}

#if defined(EOS_TILLOTSON) || defined(EOS_ANEOS)
void eos_limits_init(void);                                     /* allocates this rank's counter blocks (startup, before init) */
void eos_limits_record_host(int composition_type, int counter, int energy_index, double energy); /* one host-side event (energy_index < 0: none) */
void eos_limits_count_cell_updates(void);                       /* this step's active cells per material (the denominator) */
void eos_limits_emit(int startup);                              /* reduce, write a line per material to eos_limits.txt, reset the interval */

/* The kick's limits on the committed energy, each with the energy it adds (never negative): the halving from u_new to u_old / 2, then
   the floor from there to u_floor */
static inline void eos_limits_record_kick_catch(int composition_type, double u_old, double u_new, double u_floor, double mass)
{
    int event = internal_energy_positivity_catch_event(u_old, u_new, u_floor);
    double u_halved = (event & 1) ? 0.5 * u_old : u_new;
    if(event & 1) {eos_limits_record_host(composition_type, EOS_LIMIT_KICK_HALVED, EOS_LIMIT_ENERGY_KICK_HALVED, (u_halved - u_new) * mass);}
    if(event & 2) {eos_limits_record_host(composition_type, EOS_LIMIT_KICK_FLOOR, EOS_LIMIT_ENERGY_KICK_FLOOR, (u_floor - u_halved) * mass);}
}
#define EOS_LIMIT_RECORD_KICK_CATCH(...) eos_limits_record_kick_catch(__VA_ARGS__)
#define EOS_LIMIT_RECORD_KICK_MIN_ENERGY(composition_type, u, mass) \
    {if(All.MinEgySpec && (u) < All.MinEgySpec) {eos_limits_record_host(composition_type, EOS_LIMIT_KICK_MIN_ENERGY, EOS_LIMIT_ENERGY_KICK_MIN_ENERGY, (All.MinEgySpec - (u)) * (mass));}}
#define EOS_LIMIT_RECORD_KICK_RADIATION_FLOOR(composition_type) eos_limits_record_host(composition_type, EOS_LIMIT_RADIATION_FLOOR, -1, 0)
#else
#define EOS_LIMIT_RECORD_KICK_CATCH(...)   /* builds without a solid or tabulated equation of state count nothing */
#define EOS_LIMIT_RECORD_KICK_MIN_ENERGY(...)
#define EOS_LIMIT_RECORD_KICK_RADIATION_FLOOR(...)
#endif

#ifdef SPECIAL_POINT_WEIGHTED_MOTION
double weight_function_for_weighted_motion_smoothing(double r, int mode);
#endif

#ifdef EOS_SUBSTELLAR_ISM
GIZMO_GPU_FUNCTION void hydrogen_molecule_partitionfunc(double temp, double result[3]);
GIZMO_GPU_FUNCTION void hydrogen_molecule_zrot_mixture(double temp, double result[3]);
GIZMO_GPU_FUNCTION void hydrogen_molecule_zvib(double temp, double result[3]);
GIZMO_GPU_FUNCTION double hydrogen_molecule_energy(double temp);
GIZMO_GPU_FUNCTION double hydrogen_molecule_gamma(double temp);
#endif

void read_fof(int num);
int fof_compare_ID_list_ID(const void *a, const void *b);

#ifdef OUTPUT_TWOPOINT_ENABLED
void twopoint(void);
void twopoint_save(void);
#endif

void powerspec(int flag, int *typeflag);
double PowerSpec_Efstathiou(double k);
void powerspec_save(void);
void foldonitself(int *typelist);


int MPI_Check_Sendrecv(void *sendbuf, int sendcount, MPI_Datatype sendtype,
                       int dest, int sendtag, void *recvbufreal, int recvcount,
                       MPI_Datatype recvtype, int source, int recvtag, MPI_Comm comm, MPI_Status * status);

int MPI_Sizelimited_Sendrecv(void *sendbuf0, size_t sendcount, MPI_Datatype sendtype,
                             int dest, int sendtag, void *recvbuf0, size_t recvcount,
                             MPI_Datatype recvtype, int source, int recvtag, MPI_Comm comm,
                             MPI_Status *status);
/* the same exchange for a receive into the particle storage (P, CellP): staged through host memory where that
   storage is CUDA managed memory, otherwise MPI_Sizelimited_Sendrecv (size_limited=1) or MPI_Sendrecv (0) */
int MPI_Sendrecv_into_particle_storage(void *sendbuf0, size_t sendcount, MPI_Datatype sendtype,
                                       int dest, int sendtag, void *recvbuf0, size_t recvcount,
                                       MPI_Datatype recvtype, int source, int recvtag, MPI_Comm comm,
                                       MPI_Status *status, int size_limited);
void particle_receive_staging_init(void);   /* allocates the staging buffer where it is needed; once, at start-up */

int getNodeCount(void);
void gizmo_node_comm_init(void);
extern MPI_Comm GizmoNodeComm;
extern MPI_Comm GizmoGpuComm;
extern MPI_Comm GizmoNodeLeaderComm;
extern MPI_Comm GizmoNodeLaneComm;
extern int GizmoNodeRankOfTask;
extern int GizmoRanksThisNode;
extern int GizmoRanksPerGpu;
extern int GizmoNodeCount;
extern int GizmoHierCommEnabled;
extern int GizmoUniformNodeSize;
extern int GizmoNodeStripeAllgatherOk;
extern int GizmoMpiGpuDirectEnabled;
void gizmo_init_gpu_topology(void);
extern "C" int gizmo_gpu_get_pci_bus_id(char *buf, int len);
void gizmo_mpi_allreduce_sum_hier_int_inplace(int *buf, size_t count);
void gizmo_mpi_allreduce_sum_hier_float_inplace(float *buf, size_t count);
int  gizmo_mpi_gpu_direct_enabled(void);
/* Allocation families the memory ledger tracks outside the central Base arena.
   Each family updates its byte counter at its own allocation seam. */
enum {
  GIZMO_MEM_PARTICLE_SOA = 0,   /* P / CellP / WakeupDirty persistent particle storage (UVM) */
  GIZMO_MEM_TREE_NODES,         /* local + foreign tree-node arrays (UVM) */
  GIZMO_MEM_STL_TIMEBIN,        /* ActiveParticleList / Next- / PrevInTimeBin (host STL) */
#if defined(GALSF_RESOLVEDISM_RECORDS) || defined(GALSF_RESOLVEDISM_STELLAR_TABLES)
  GIZMO_MEM_SINGLE_STARS,       /* single-star records, stellar-evolution tables (galaxy_sf/) */
#endif
  GIZMO_MEM_PINNED_HOST,        /* persistent page-locked host buffers (the staged host-to-device copy, Mode D's transfer staging) */
  GIZMO_MEM_NFAMILY
};
void gizmo_mem_account_add(int family, long long delta_bytes);
void gizmo_mem_account_set(int family, long long value_bytes);
/* LET wire transient buffers -- tracked as a high-water, not a persistent family. */
void gizmo_let_wire_grow(long long delta_bytes);
void gizmo_let_wire_reset(void);
void gizmo_let_wire_note_failed(long long bytes);
void report_memory_ledger(const char *when);
void report_memory_ledger_on_growth(const char *when);
int gizmo_memory_preflight(void);
void gizmo_nlr_report_dispatch_thresholds(void);   /* rank 0 prints the resolved neighbour-loop Mode B/D thresholds */
/* The work a device takes over from the host is chosen by a per-MPI-task count: below it the work stays on the host,
 * at or above it the device takes it (0: the device whenever there is any work).  gizmo_gpu_offload_min_count resolves each from the
 * parameter file (core/begrun.cc), so every reader of a count and the startup report agree on its value. */
enum GizmoOffloadSite
{
    GPU_OFFLOAD_PARTICLE_LOOP = 0,    /* elements in a per-particle loop: cooling, nuclear network, turbulence driving, RT chemistry, grain drag, CBE integrator */
    GPU_OFFLOAD_DRIFT,                /* particles that need a drift */
    GPU_OFFLOAD_TREE_WALK,            /* sources in one batch of a neighbour-loop tree walk; the fewest actives Mode D takes on its busiest rank */
    GPU_OFFLOAD_GRAVITY_WALK,         /* active gravity candidates; fewer are walked on the host */
    GPU_OFFLOAD_SIDX_OWNED_PRESORTED, /* members of a spatial-index build over the rank's own particles, already in order */
    GPU_OFFLOAD_SIDX_OWNED_SORTED,    /* members of a spatial-index build over the rank's own particles, to be sorted */
    GPU_OFFLOAD_SIDX_IMPORTED,        /* members of a spatial-index build over imported particles */
    GPU_OFFLOAD_NUM_SITES
};
int gizmo_gpu_offload_min_count(enum GizmoOffloadSite site);
int gizmo_gpu_offload_takes(enum GizmoOffloadSite site, long long count);   /* 1 if `count` work items go to the device: at least the site's count, and never an empty batch */
void gizmo_gpu_offload_report(void);   /* rank 0 prints every resolved count and where it came from, the host-thread counts below included */
/* A host loop runs on all OpenMP threads only from a per-MPI-task count of items, below which starting the threads costs more than
 * the loop.  One anchor, HostThreadMinCount, sets the count of each kind of loop below (core/begrun.cc), scaled by how much work an item is. */
enum GizmoHostThreadSite
{
    HOST_THREAD_PARTICLE_LOOP = 0,    /* one element per item: drift, the gradient and corridor passes over active gas, subcycled transport, sink properties */
    HOST_THREAD_NEIGHBOUR_WORK,       /* neighbour-loop walks, evaluations and writebacks run on the host */
    HOST_THREAD_BOOKKEEPING,          /* a few arithmetic operations or a copy per item: the turbulence energy tracking and compact staging */
    HOST_THREAD_NUM_SITES
};
int gizmo_host_threads_take(enum GizmoHostThreadSite site, long long count);   /* 1 if a loop over `count` items should run on all OpenMP threads */
int gizmo_host_thread_count(void);   /* the OpenMP threads a host loop would run on (1 without OpenMP) */
/* Chunk for schedule(dynamic, ...) in a host loop over n particles: about four chunks per thread, so a small or mid-size loop of
 * costly bodies still spreads over every thread; at most 256, because each chunk is a trip through the OpenMP runtime's shared work
 * counter (~20 ns, measured on Grace at 7-36 threads), which with chunks of 1 would cap a large loop of cheap bodies at ~50M
 * iterations per second per MPI task whatever the thread count. Computed once before the loop. */
static inline int gizmo_omp_particle_chunk(long long n)
{
    const long long threads = (long long) gizmo_host_thread_count();
    if(n <= 0 || threads <= 1) {return 1;}
    const long long chunk = n / (4 * threads);
    return (int) (chunk < 1 ? 1 : (chunk > 256 ? 256 : chunk));
}
/* Atomic max of a double shared by host threads: an atomic load and compare-and-swap on its bits (clang has no __atomic on floating
 * types).  Returns 1 if this call raised the value.  While threads share the address, every access to it goes through here: a plain
 * read beside these atomic writes is a data race.  A maximum does not depend on the order its terms arrive in, so any number of
 * threads give the one-thread result. */
static_assert(sizeof(double) == sizeof(uint64_t), "double must be 64-bit for atomic CAS");
static inline int atomic_max_double(double* addr, double val) {
    uint64_t val_bits; memcpy(&val_bits, &val, sizeof(double));
    uint64_t old_bits = __atomic_load_n((uint64_t*)addr, __ATOMIC_RELAXED);
    double old_val; memcpy(&old_val, &old_bits, sizeof(double));
    while(val > old_val) {
        if(__atomic_compare_exchange_n((uint64_t*)addr, &old_bits, val_bits, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {return 1;}
        memcpy(&old_val, &old_bits, sizeof(double));
    }
    return 0;
}
/* The items k = 0..n-1 that pass keep(k), in increasing k, numbered 0, 1, ... -- the serial selection on any number of threads.
 * count() counts them; fill() hands each to put(k, slot) and returns the first slot whose put() returned nonzero, -1 if none.
 * From the site's count on, both passes run on all threads over contiguous blocks, each block numbered after the ones before
 * it; below it they are the plain serial loops and nothing is allocated.  keep() must give the same answer in both passes. */
class GizmoOrderedSelection
{
public:
    template<class Keep> long count(long n, enum GizmoHostThreadSite site, Keep keep)
    {
        n_items = n;
        n_blocks = 0;
        block_start.clear();
        if(!gizmo_host_threads_take(site, n))
        {
            long kept = 0;
            for(long k = 0; k < n; k++) {if(keep(k)) {kept++;}}
            return kept;
        }
        const long blocks_wanted = 4L * gizmo_host_thread_count();   /* a few per thread, so uneven blocks still share out */
        n_blocks = (n < blocks_wanted) ? n : blocks_wanted;
        block_start.assign((size_t) n_blocks + 1, 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for(long b = 0; b < n_blocks; b++)
        {
            long kept = 0;
            for(long k = block_first(b); k < block_first(b + 1); k++) {if(keep(k)) {kept++;}}
            block_start[(size_t) b + 1] = kept;
        }
        for(long b = 0; b < n_blocks; b++) {block_start[(size_t) b + 1] += block_start[(size_t) b];}
        return block_start[(size_t) n_blocks];
    }
    template<class Keep, class Put> long fill(Keep keep, Put put) const
    {
        long first_flagged = n_items;   /* no slot reaches n_items */
        if(n_blocks == 0)
        {
            long slot = 0;
            for(long k = 0; k < n_items; k++) {if(keep(k)) {if(put(k, slot) && slot < first_flagged) {first_flagged = slot;} slot++;}}
        }
        else
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(min:first_flagged)
#endif
            for(long b = 0; b < n_blocks; b++)
            {
                long slot = block_start[(size_t) b];
                for(long k = block_first(b); k < block_first(b + 1); k++) {if(keep(k)) {if(put(k, slot) && slot < first_flagged) {first_flagged = slot;} slot++;}}
            }
        }
        return (first_flagged < n_items) ? first_flagged : -1;
    }
private:
    long block_first(long b) const {return (n_items * b) / n_blocks;}
    long n_items = 0, n_blocks = 0;
    std::vector<long> block_start;
};
void gizmo_size_memory_arena(void);   /* sets All.WorkingMemoryPoolSize from what will draw on the pool, unless the parameter file asked for a size; call once, before mymalloc_init */
#ifdef PMGRID
/* Arena bytes the long-range mesh will want, for startup sizing, split into what it holds for the
   whole run and what one force computation needs on top of that. */
void long_range_estimated_arena_bytes(long long npart_per_rank, size_t *held_always, size_t *held_per_force);
void pm_periodic_estimated_arena_bytes(long long npart_per_rank, size_t *held_always, size_t *held_per_force);
void pm_nonperiodic_estimated_arena_bytes(long long npart_per_rank, size_t *held_always, size_t *held_per_force);
#endif

/* Kokkos allocation telemetry (defined in system/kokkos_mem_telemetry.cc, a device
   TU). A superset high-water of ALL Kokkos-managed memory, reported separately by the
   ledger -- NOT a per-family counter. extern "C" so the host ledger/main TUs link it
   across the device-compiler boundary. */
extern "C" void      gizmo_kokkos_mem_register(void);
extern "C" int       gizmo_kokkos_mem_available(void);
extern "C" long long gizmo_kokkos_mem_current_bytes(void);
extern "C" long long gizmo_kokkos_mem_highwater_bytes(void);
/* Label-classified buckets of the same telemetry stream (classification by allocation
   label prefix x memory-space class, done inside the callback). Buckets decompose the
   superset; anything unlabeled or unrecognized lands in UNCLASSIFIED -- the split is
   honest, never assumed exhaustive. */
enum {
  GIZMO_KOKBUCKET_PARTICLE_SOA = 0,     /* label prefix particle_soa_  */
  GIZMO_KOKBUCKET_TREE_ARRAYS,          /* label prefix tree_ (AoS node arrays Nodes_base/Extnodes/Nextnode) */
  GIZMO_KOKBUCKET_GRAVITY_TREE_SOA,     /* label gravity_tree_soa (GPU node-SoA mirror -- 2nd tree representation) */
  GIZMO_KOKBUCKET_GRAVITY_WALK,         /* label gravity_walk (per-particle gravity-walk accel/pot/source buffers) */
  GIZMO_KOKBUCKET_MODEA_RUNNER,         /* label modea_runner (Mode-A/iterative runner scratch + CSR + router) */
  GIZMO_KOKBUCKET_FINE_SIDECAR,         /* label fine_sidecar (device fine sidecar) */
  GIZMO_KOKBUCKET_TREESCRATCH_BUILD,    /* label prefix treescratch_build_  (topology/Peano/Morton) */
  GIZMO_KOKBUCKET_TREESCRATCH_MOMENT,   /* label prefix treescratch_moment_ (moment-refresh pools)  */
  GIZMO_KOKBUCKET_NGL_SIDX,             /* label prefix ngl_sidx_  (tile/BVH/pool/compact-position spatial index) */
  GIZMO_KOKBUCKET_NGL_PAIRS,            /* label prefix ngl_pairs_ (per-dispatch active list, CSR offsets/neighbours, search scratch) */
  GIZMO_KOKBUCKET_NGL_PACKET,           /* label prefix ngl_packet_ (the fused neighbour walk's packet workspace, kept between calls) */
  GIZMO_KOKBUCKET_NGL_MODE_D_CALL,      /* label prefix ngl_moded_ (a device-resident neighbour call's workspace, held for that call, and its persistent pinned staging) */
  GIZMO_KOKBUCKET_NGL,                  /* label prefix ngl_ (remaining neighbour-list memory: build/refresh scratch) */
  GIZMO_KOKBUCKET_MG_GRAPH,             /* label prefix mg_graph_  (MG div(B) face graph, its per-row values and build scratch) */
  GIZMO_KOKBUCKET_MG_INSERT,            /* label prefix mg_insert_ (MG solver insertion arrays, freed once HYPRE has assembled) */
  GIZMO_KOKBUCKET_DEVICE_CACHE,         /* label gpu_device_cache (reusable device blocks of a call's lifetime, in use or kept) */
  GIZMO_KOKBUCKET_UNCLASSIFIED,
  GIZMO_KOKBUCKET_COUNT
};
enum {
  GIZMO_KOKSPACE_HOST = 0, GIZMO_KOKSPACE_SHARED, GIZMO_KOKSPACE_DEVICE, GIZMO_KOKSPACE_UNKNOWN,
  GIZMO_KOKSPACE_COUNT
};
/* Cells in the flattened bucket x space table. The int casts keep the product out of
   arithmetic between two distinct enumeration types, which C++20 deprecates. */
enum { GIZMO_KOKCELL_COUNT = (int)GIZMO_KOKBUCKET_COUNT * (int)GIZMO_KOKSPACE_COUNT };
/* Fill caller arrays [GIZMO_KOKCELL_COUNT], row-major bucket x space. */
extern "C" void        gizmo_kokkos_mem_buckets(long long *cur, long long *hw);
extern "C" const char *gizmo_kokkos_mem_unknown_space_name(void);  /* first unrecognized space seen, or NULL */

/* Allocation that reports exhaustion by RETURNING NULL rather than throwing.  Kokkos::kokkos_malloc
   throws, and an exception leaving a dispatcher kills the rank where it stands: the run never reaches
   the phase boundary that drains a controlled stop, so instead of every rank finalizing cleanly one
   dies and the rest wait on it.  A caller that checks the result can request the stop and return, and
   the run ends the way every other failure ends.  `label` is passed through unchanged because the
   memory ledger classifies allocations by it; pass NULL where the call site has none, so an unlabeled
   allocation stays unlabeled and keeps landing where it did.  Declared without any Kokkos type so
   host-compiled TUs including this header gain no dependency on <Kokkos_Core.hpp>; the space each one
   names is fixed by which function is called.  Zero cost when the allocation succeeds. */
extern "C" void *gizmo_gpu_alloc_shared(size_t nbytes, const char *label);   /* SharedSpace/UVM: host- and device-readable */
extern "C" void  gizmo_gpu_place_shared(void *p, size_t nbytes, int placement, const char *what); /* preferred-location + other-side-accessed hint for managed buffers (0=none, 1=host, 2=device) */
extern "C" void  gizmo_gpu_place_shared_device(void *p, size_t nbytes, const char *what);         /* device-preferred + host-mapped hint for managed buffers */
extern "C" void *gizmo_gpu_alloc_device(size_t nbytes, const char *label);   /* device-only memory */
extern "C" void *gizmo_gpu_alloc_mpi_direct(size_t nbytes, const char *label); /* device wire memory outside HIP's async pool */
extern "C" void  gizmo_gpu_free_mpi_direct(void *ptr);                        /* after MPI requests and device uses have drained */
bool gizmo_gpu_grow_mpi_direct(char *&ptr, size_t &capacity, size_t need, const char *label);
void gizmo_gpu_mpi_direct_release(void);                                      /* superseded wire allocations, at shutdown */
extern "C" void *gizmo_gpu_alloc_host(size_t nbytes, const char *label);     /* host memory obtained through Kokkos */
extern "C" void *gizmo_gpu_alloc_pinned_host(size_t nbytes, const char *label);   /* page-locked host memory: device copies and MPI run at full speed from it */
extern "C" void  gizmo_gpu_free_pinned_host(void *ptr);                            /* releases gizmo_gpu_alloc_pinned_host memory */
extern "C" void  gizmo_gpu_free_shared(void *ptr);                                              /* releases gizmo_gpu_alloc_shared memory */
extern "C" void  gizmo_gpu_free_device(void *ptr);                                              /* releases gizmo_gpu_alloc_device memory */
extern "C" void  gizmo_gpu_free_device_unfenced(void *ptr);                                     /* same when caller just executed Kokkos::fence() */
extern "C" void  gizmo_gpu_fence_device(void);                                                  /* unconditional device-wide Kokkos::fence() for host TUs */
extern "C" int   gizmo_gpu_is_host_backend(void);                                               /* 1 when Kokkos DefaultExecutionSpace is host (OpenMP/Serial), 0 on discrete GPU (HIP/CUDA) */
extern "C" void  gizmo_gpu_copy_to_device(void *dst_device, const void *src_host, size_t nbytes); /* blocking bulk copies between */
extern "C" int   gizmo_gpu_copy_to_device_staged(void *dst_device, const void *src_host, size_t nbytes); /* returns 1 on success, 0 on transfer/sync failure (with controlled stop requested); stages large pageable copies through persistent page-locked slots */
struct gizmo_gpu_copy_region { void *dst_device; const void *src_host; size_t nbytes; };
extern "C" int   gizmo_gpu_copy_to_device_staged_batch(const struct gizmo_gpu_copy_region *regions, int n_regions); /* batches multiple separate H2D device targets through the 2-slot pinned staging ring behind one trailing fence */
extern "C" void  gpu_gravity_tree_prefetch_foreign_soa(int foreign_start, int n_foreign); /* bulk-migrates host-written foreign SoA slices to GPU HBM on HIP before treewalk */
extern "C" int   gizmo_gpu_copy_from_device_staged(void *dst_host, const void *src_device, size_t nbytes); /* returns 1 on success, 0 on transfer/sync failure; stages large pageable D2H copies through persistent page-locked slots */
extern "C" int   gizmo_gpu_copy_staging_get_slots(void **slot0_out, void **slot1_out, size_t *slot_bytes_out); /* returns 1 + two 32 MiB pinned staging slots if available (0 on host/OOM) */
extern "C" void  gizmo_gpu_device_cache_drain(void);     /* returns the device blocks kept for reuse */
extern "C" void  gizmo_gpu_device_cache_release(void);   /* the same at teardown, and later releases pass through */
extern "C" size_t gizmo_gpu_device_cache_bytes(void);    /* bytes kept for reuse (free on demand) */
extern "C" void  gizmo_gpu_copy_staging_release(void);   /* releases that buffer (teardown) */
extern "C" void  gizmo_gpu_copy_to_host(void *dst_host, const void *src_device, size_t nbytes);   /* host and device-only memory (waits for all device work first) */
/* 1 when the particle storage is CUDA managed memory, which MPI must not receive into directly: such receives go
   through host staging (MPI_Sendrecv_into_particle_storage, the ghost transport).  0 on HIP and host builds. */
extern "C" int gizmo_particle_storage_needs_staged_mpi_receive(void);
extern "C" int gizmo_particle_storage_device_reads_in_place(void);   /* 1 if device kernels can work on scattered particle records in place (coherent memory or device-preferred storage) */
extern "C" int gizmo_particle_storage_is_host_resident(void);        /* 1 when particle storage is host-resident on a coherent CUDA GPU build (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY=1 or host-preferred managed placement) */
extern "C" int gizmo_particle_storage_is_device_resident(void);      /* 1 when particle storage is confirmed device-HBM resident (Frontier HBM, GB200 HBM3e, discrete GPU), 0 on host-resident or CPU builds */
extern "C" void gizmo_particle_storage_note_consumer_time(int on_device, double seconds); /* record host (0) vs device (1) wall time of major P[]/CellP[] consumers for adaptive coherent placement */
extern "C" void gizmo_particle_storage_adaptive_step(long long step_num);                 /* collective step-boundary evaluation/migration of coherent particle storage placement */
extern "C" void gpu_gravtree_reset_solo_comm_cache(void);                                 /* clear cached solo-GPU communicator eligibility after a runtime placement switch */
extern "C" void gpu_particles_arena_prefetch_range_to_device(int start, int count, int include_cellp);
extern "C" void gpu_particles_arena_prefetch_to_device(void);
/* Tree-array byte breakdown at the current allocation (forcetree.cc provider; zeros when
   no tree is allocated). Foreign "used" is the since-start high-water of Numforeignnodes
   (current-at-print is misleading: force_treeallocate resets it before a stop ledger).
   "alloc" is the foreign storage that exists; "ceiling" is the index range it sits in, which
   costs only its Nextnode ints (counted in the aux term) -- the two are far apart by design. */
void gizmo_tree_mem_breakdown(double *local_mb, double *foreign_cap_mb, double *aux_mb,
                              long long *foreign_alloc_nodes, long long *foreign_used_hw_nodes,
                              long long *foreign_floor_nodes, long long *foreign_ceiling_nodes);
extern "C" size_t gpu_gravity_tree_bytes_per_node(void);   /* per-node size of the GPU node mirror, counting only the always-present fields, for the startup projection (which runs before a tree exists) */

void parallel_sort_special_P_GrNr_ID(void);
void calculate_power_spectra(int num, long long *ntot_type_all);


/* pmforce_is_particle_high_res() is now a KOKKOS_INLINE_FUNCTION in gravity/pm_highres_region.h. */

void assign_unique_ids(void);

void conduction(void);
int conduction_evaluate(int target, int mode, double *in, double *out, double *sum,
			int *nexport, int *nsend_local);


void fof_compute_group_properties(int gr, int start, int len);

#ifdef TURB_DIFF_DYNAMIC
#endif
void parallel_sort(void *base, size_t nmemb, size_t size, int (*compar) (const void *, const void *));
void parallel_sort_comm(void *base, size_t nmemb, size_t size, int (*compar) (const void *, const void *), MPI_Comm comm);
int compare_IDs(const void *a, const void *b);
void test_id_uniqueness(void);
int compare_densities_for_sort(const void *a, const void *b);
int io_compare_P_ID(const void *a, const void *b);
int io_compare_P_GrNr_SubNr(const void *a, const void *b);
void host_walk_shadow_invalidate(void);
void host_walk_shadow_ensure_built(void);
void host_walk_shadow_update_particle(int i);
void host_walk_shadow_update_indices(const int *idx, int n);
void host_walk_shadow_update_after_rearrange(int *touched, int n_touched, int new_n_local);
void host_walk_shadow_validate_count(int expected_n_local);
void host_walk_shadow_release(void);
void drift_particle(int i, integertime time1);
/* Drift a list of particles to time1, or the contiguous range [0, n_idx) when idx is
   null. Compacts to those not already there and runs them on the device when there
   are enough to be worth it, otherwise on the host; either way every particle in the
   list is drifted.

   Returns 0 when the drift completed AND no controlled stop is pending on this rank,
   nonzero otherwise. Nonzero does NOT mean "some particle is still behind" -- a device
   failure can be followed by a host fallback that advances every Ti_current while the
   device error stands, and a body that trapped part-way through leaves some of the
   fields it writes advanced and others not, which a re-run from the stale Ti_current
   would advance twice. So the only thing a caller may conclude from 0 is that the
   result is trustworthy; on nonzero the caller must not publish any claim about the
   particle set, and the run is already draining toward its next stop poll. */
/* Advance idx[0..n_idx) to time1, or the contiguous range [0,n_idx) when idx is
   NULL. Optionally reports which of them were behind and were therefore handed
   to the drift: pass a buffer of at least n_idx ints, an int for the count, or
   either one alone -- the count is written whenever it is asked for. The
   caller wants this when it owes follow-up work per advanced particle -- a
   kernel-radius dirty mark, say -- because this routine already computes that
   compaction and a caller repeating the test would be a second place deciding
   the same thing. out_drifted MAY alias idx: the compaction only ever moves
   entries leftward and preserves their order. */
int drift_particles_batch(const int *idx, int n_idx, integertime time1,
                          int *out_drifted = NULL, int *out_n_drifted = NULL);
int gizmo_gpu_do_box_wrapping(void);
int gizmo_gpu_merge_split_has_any_candidate(int *out_has_cand);
int gizmo_gpu_merge_split_max_star_softening(double *out_max_eps);
void gpu_drift_workspace_release(void);
void gpu_force_update_release(void);
void domain_sumcost_release(void);
void hydro_substep_host_cache_release(void);
void hydro_substep_dev_pool_trim(void);
extern "C" int hydro_substep_dev_pool_trim_if_idle(void);
extern "C" int nlr_mode_a_hbm_mirror_trim_if_idle(void);
extern "C" int transport_substep_kick_pool_trim_if_idle(void);
extern "C" int transport_substep_geom_pool_trim_if_idle(void);
extern "C" int  gradients_dev_pool_trim_if_idle(void);
extern "C" void gravity_last_ninter_invalidate(void);
extern "C" int  gpu_gravtree_hbm_trim_if_idle(void);
extern "C" int  gpu_pm_pool_trim_if_idle(void);
extern "C" int  star_direct_gravity_gpu_trim_if_idle(void);
extern "C" int  gpu_domain_trim_if_idle(void);
extern "C" void gradients_dev_pool_release_all(void);
extern "C" int  gpu_let_install_ring_trim_if_idle(void);
extern "C" int  gpu_ngb_build_scratch_trim_if_idle(void);
int let_w3_mpi_buffers_trim_if_idle(void);
int ghost_mpi_buffers_trim_if_idle(void);
extern "C" int ghost_device_staging_trim_if_idle(void);
extern "C" int gx_device_receiver_trim_if_idle(void);
extern "C" int gx_qbuild_pool_trim_if_idle(void);
extern "C" void gx_qbuild_pool_release(void);
int mode_d_gpudirect_ring_trim_if_idle(void);
void transport_substep_geom_pool_release_all(void);
/* SSOT CPU-OpenMP vs GPU-compact-HBM active-set cutoff for transport subcycling. */
static inline int hydro_substep_use_host_omp(int n_rows, int64_t n_pairs)
{
#if defined(GALSF_ISMDUSTCHEM_MODEL)
    (void)n_rows; (void)n_pairs;
    return 0;
#else
    return (n_rows > 0 && n_rows < 2048 && n_pairs < 262144) ? 1 : 0;
#endif
}
void nlr_mode_a_staging_release(void);
void nlr_mode_b_neighbor_cache_release(void);
void nlr_mode_a_hbm_mirror_release(void);
void hydro_force_device_ctx_pool_release(void);
int  hydro_force_preloop_gpu(void);
int  hydro_force_final_gpu(void);
void put_symbol(double t0, double t1, char c);
void write_cpu_log(void);
int get_timestep_bin(integertime ti_step);
void find_particles_and_save_them(int num);
void do_the_kick(int i, integertime tstart, integertime tend, integertime tcurrent, int mode, bool regular_closing_kick = false);
int gpu_kicks_run(const int *active_list, int n_active, int mode);
int gpu_gravaccel_set_zeros(const int *active_list, int n_active);
int gpu_gravaccel_special_nuclear_zoom(const int *active_list, int n_active);
int gizmo_gpu_filter_active_sinks(const int *active_list, int n_active, int **sinks_out, int *n_sinks_out);
int gizmo_gpu_filter_spawn_candidates(const int *active_list, int n_active, int **cands_out, int *n_cands_out);
int gizmo_gpu_find_nearest_gas(double px, double py, double pz, int n_gas, MyIDType wind_template_id, int *best_j_out);
int gpu_pm_kick_run(int n_part, double dt_gravkick, int mode);
void gpu_kicks_release(void);
void x86_fix(void) ;

void *mymalloc_fullinfo(const char *varname, size_t n, const char *func, const char *file, int linenr);
void *mymalloc_movable_fullinfo(void *ptr, const char *varname, size_t n, const char *func, const char *file, int line);

void *myrealloc_fullinfo(void *p, size_t n, const char *func, const char *file, int line);
void *myrealloc_movable_fullinfo(void *p, size_t n, const char *func, const char *file, int line);

void myfree_fullinfo(void *p, const char *func, const char *file, int line);
void myfree_movable_fullinfo(void *p, const char *func, const char *file, int line);

void mymalloc_init(void);
void dump_memory_table(void);
void report_detailed_memory_usage_of_largest_task(size_t *OldHighMarkBytes, const char *label, const char *func, const char *file, int line);

GIZMO_GPU_FUNCTION double Get_Gas_Ionized_Fraction(int i, struct particle_data *pp = P, struct gas_cell_data *cell = CellP);
GIZMO_GPU_FUNCTION double CR_calculate_adiabatic_gasCR_exchange_term(int i, double dt_entr, double gamma_minus_eCR_tmp, int mode, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double Get_CosmicRayEnergyDensity_cgs(int i, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double CR_gas_heating(int target, double n_elec, double nH0, double nHcgs, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double Get_CosmicRayIonizationRate_cgs(int i, struct particle_data *pp, struct gas_cell_data *cell);
#ifdef COSMIC_RAY_FLUID
/* CR inline functions (Get_Gas_CosmicRayPressure, cosmicrayfluid_rsol_corrfac, etc.) are in
   cosmic_ray_functions.h. Included by gradient_functions.h, hydro_functions.h, and
   cooling_functions.h — NOT here, because cosmic_ray_functions.h calls functions
   declared later in this file (CR_return_mean_rigidity_in_bin_in_GV, etc.). */
GIZMO_GPU_FUNCTION double return_CRbin_M1speed(int k_CRegy);
GIZMO_GPU_FUNCTION double cosmicrayfluid_rsol_corrfac(int k);
GIZMO_GPU_FUNCTION double Get_Gas_CosmicRayPressure(int i, int k_CRegy, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double gamma_eos_of_crs_in_bin(int k_CRegy);
GIZMO_GPU_FUNCTION void CalculateAndAssign_CosmicRay_DiffusionAndStreamingCoefficients(int i, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double Get_CosmicRayGradientLength(int i, int k_CRegy, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double CosmicRay_Update_DriftKick(int i, double dt_entr, int mode, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double CR_energy_spectrum_injection_fraction(int k_CRegy, int source_type, double shock_vel, int return_index_in_bin, int target, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double return_cosmic_ray_anisotropic_closure_function_threechi(int target, int k_CRegy, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION void inject_cosmic_rays(double CR_energy_to_inject, double injection_velocity, int source_type, int target, double *dir, struct particle_data *pp, struct gas_cell_data *cell, int mode, bool inject_net_flux=true);
GIZMO_GPU_FUNCTION double evaluate_cr_transport_reductionfactor(int target, int k_CRegy, int mode, struct gas_cell_data *cell);
double Get_AlfvenMachNumber_Local(int i, double vA_idealMHD_codeunits, int use_shear_corrected_vturb_flag, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double diffusion_coefficient_constant(int target, int k_CRegy, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double return_CRbin_CR_charge_in_e(int target, int k_CRegy);
GIZMO_GPU_FUNCTION int return_CRbin_CR_species_ID(int k_CRegy);
GIZMO_GPU_FUNCTION void CR_cooling_and_losses(int target, double n_elec, double nHcgs, double dtime_cgs, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double return_CRbin_CRmass_in_mp(int target, int k_CRegy);
GIZMO_GPU_FUNCTION double CR_get_streaming_loss_rate_coefficient(int target, int k_CRegy, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double Get_Gas_ion_Alfven_speed_i(int i, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double return_CRbin_nuplusminus_asymmetry(int i, int k_CRegy, struct gas_cell_data *cell);
#if defined(CRFLUID_EVOLVE_SPECTRUM)
void CR_spectrum_define_bins(void);
void CR_initialize_multibin_quantities(void);
GIZMO_GPU_FUNCTION void CR_cooling_and_losses_multibin(int target, double n_elec, double nHcgs, double dtime_cgs, int mode_driftkick, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double CR_return_slope_from_number_and_energy_in_bin(double energy_in_code_units, double number_effective_in_code_units, double bin_centered_energy_in_GeV, int k_bin);
GIZMO_GPU_FUNCTION double CR_return_new_bin_edge_from_rate(double rate_dt_dimless, double x_m_bin, double x_p_bin, int loss_mode, int NR_key, double additional_variable_dummy);
GIZMO_GPU_FUNCTION double CR_coulomb_energy_integrand(double x, double tau, double slope);
GIZMO_GPU_FUNCTION double CR_reaccel_energy_integrand(double x, double tau, double slope, double delta_slope, int NR_key);
GIZMO_GPU_FUNCTION double CR_compton_energy_integrand(double x, double tau, double slope);
GIZMO_GPU_FUNCTION int CR_check_if_bin_is_nonrelativistic(int k_bin);
double CR_return_true_number_in_bin(int target, int k_bin, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double CR_return_effective_number_in_bin_in_codeunits(int target, int k_bin, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double CR_return_spectral_slope_target(int target, int k_bin, struct gas_cell_data *cell);
double CR_get_number_in_bin_from_slope(int target, int k_bin, double energy, double slope);
double CR_return_mean_energy_in_bin_in_GeV(int target, int k_bin, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double CR_return_mean_rigidity_in_bin_in_GV(int target, int k_bin, struct gas_cell_data *cell);
int compare_CR_rigidity_for_sort(const void *a, const void *b);
GIZMO_GPU_FUNCTION double return_CRbin_kinetic_energy_in_GeV_binvalsNRR(int k_CRegy);
#endif
#endif
#ifdef EOS_ELASTIC
void elastic_body_update_driftkick(int i, double dt_entr, int mode);
void elastic_stress_rate(int i, const double velocity_gradient[3][3]);
#endif
#ifdef ELASTIC_STATE_DEPENDENT_STRENGTH
void elastic_project_after_eos(int i, int state_copies);
#endif
#if defined(EOS_ELASTIC) || defined(EOS_TILLOTSON) || defined(EOS_ANEOS)
GIZMO_GPU_FUNCTION double get_negative_pressure_tensilecorrfac(double r, double h_i, double h_j);
#endif
/* Get_Gas_effective_soundspeed_i is now cell[i].effective_soundspeed() */
/* Get_Gas_Fast_MHD_wavespeed_i is now cell[i].fast_MHD_wavespeed() */
GIZMO_GPU_FUNCTION double Get_Gas_Mean_Molecular_Weight_mu(double T_guess, double rho, double *xH0, double *ne_guess, double urad_from_uvb_in_G0, int target, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION void update_explicit_molecular_fraction(int i, double dtime_cgs, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double molecfrac_rootfind_function(double fH2, double x00, double x01, double x_b_0, double x_c, double y_a, double G_LW_dt_unshielded);
GIZMO_GPU_FUNCTION double return_dust_to_metals_ratio_vs_solar(int i, double T_dust_manual_override, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double yhelium(int target, struct particle_data *pp);
GIZMO_GPU_FUNCTION double Get_Gas_Molecular_Mass_Fraction(int i, double temperature, double neutral_fraction, double free_electron_ratio, double urad_from_uvb_in_G0, struct particle_data *pp, struct gas_cell_data *cell);
#ifdef MAGNETIC
double Get_DtB_FaceArea_Limiter(int i, struct particle_data *pp, struct gas_cell_data *cell);
#ifdef DIVBCLEANING_DEDNER
double INLINE_FUNC Get_Gas_PhiField(int i_particle_id);
double INLINE_FUNC Get_Gas_PhiField_DampingTimeInv(int i_particle_id);
#endif
#endif
#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
double INLINE_FUNC Get_Particle_Size_AGS(int i);
double get_particle_volume_ags(int j);
#endif

double INLINE_FUNC hubble_function(double a);
#ifdef GR_TABULATED_COSMOLOGY
double DarkEnergy_a(double);
double DarkEnergy_t(double);
#ifdef GR_TABULATED_COSMOLOGY_W
void fwa_init(void);
double INLINE_FUNC fwa(double);
double INLINE_FUNC get_wa(double);
#ifdef GR_TABULATED_COSMOLOGY_G
double INLINE_FUNC dHfak(double a);
double INLINE_FUNC dGfak(double a);
#endif
#endif
#endif

#ifdef GR_TABULATED_COSMOLOGY_H
double INLINE_FUNC hubble_function_external(double a);
#endif

void sink_accretion(void);
#ifdef SINK_WIND_SPAWN
void get_random_orthonormal_basis(int i, uint64_t site_salt, uint64_t event, Vec3<double>& nx, Vec3<double>& ny, Vec3<double>& nz);
void get_wind_spawn_direction(int i, int num_spawned_this_call, int mode, Vec3<double>& ny, Vec3<double>& nz, Vec3<double>& veldir, Vec3<double>& dpdir);
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
bool fire_sn_spawn_ready(int i);
#endif
#ifdef MAGNETIC
void get_wind_spawn_magnetic_field(int j, int template_index, int mode, Vec3<double>& ny, Vec3<double>& nz, Vec3<double>& dpdir, double d_r);
#endif
int sink_spawn_particle_wind_shell( int i, int dummy_cell_i_to_clone, int num_already_spawned );
void spawn_sink_wind_feedback(void);
#endif
int sink_evaluate(int target, int mode, int *nexport, int *nsend_local);
int sink_evaluate_swallow(int target, int mode, int *nexport, int *nsend_local);


void fof_fof(int num);
void fof_compile_catalogue(void);
void fof_save_groups(int num);
void fof_save_local_catalogue(int num);

void fof_make_sink_particles(void);

int io_compare_P_GrNr_ID(const void *a, const void *b);
void write_file(char *fname, int readTask, int lastTask);
void distribute_file(int nfiles, int firstfile, int firsttask, int lasttask, int *filenr, int *primary_taskID, int *last);
int get_values_per_blockelement(enum iofields blocknr);
int get_datatype_in_block(enum iofields blocknr);
void get_dataset_name(enum iofields blocknr, char *buf);
void get_dataset_name_legacy_alias(enum iofields blocknr, char *buf);
int blockpresent(enum iofields blocknr);
void fill_write_buffer(enum iofields blocknr, int *pindex, int pc, int type);
void empty_read_buffer(enum iofields blocknr, int offset, int pc, int type);
long long get_particles_in_block(enum iofields blocknr, int *typelist, const long long *npart_in_file);
int get_bytes_per_blockelement(enum iofields blocknr, int mode);
size_t get_input_float_bytes(enum iofields blocknr);
int read_file(char *fname, int readTask, int lastTask);
void get_Tab_IO_Label(enum iofields blocknr, char *label);

#ifdef GALSF_MERGER_STARCLUSTER_PARTICLES
double evaluate_starstar_merger_for_starcluster_particle_pair(int i, int j);
int evaluate_starstar_merger_for_starcluster_eligibility(int i);
#endif


void long_range_init_regionsize(void);
int find_files(char *fname);
void pm_init_nonperiodic_allocate(void);
void  pm_init_nonperiodic_free(void);
int peano_compare_key(const void *a, const void *b);
void mysort_domain(void *b, size_t n, size_t s);
void mysort_pmperiodic(void *b, size_t n, size_t s, int (*cmp) (const void *, const void *));
void mysort_pmnonperiodic(void *b, size_t n, size_t s, int (*cmp) (const void *, const void *));
void mysort_peano(void *b, size_t n, size_t s, int (*cmp) (const void *, const void *));

int density_isactive(int n);
int GasGrad_isactive(int i, struct particle_data *pp, struct gas_cell_data *cell);

#ifdef HYDRO_VOLUME_CORRECTIONS
void cellcorrections_calc(void);
void cellcorrections_final_operations_and_cleanup(void);
#endif

/* Hydro corridor lifecycle (hydro/hydro_corridor.{h,cc}) — corridor span:
 * decide before density(), end after hydro_force(). Future consumers
 * (cellcorrections / gradients / hydro_force as runner Specs) read the
 * mode via gizmo_hydro_corridor_get_mode() — include hydro_corridor.h
 * for the enum + accessor. */
void gizmo_hydro_corridor_decide_mode(void);
void gizmo_hydro_corridor_begin(void);
void gizmo_hydro_corridor_end(void);

size_t sizemax(size_t a, size_t b);

void reconstruct_timebins(int prefer_host = 0);
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
void hermite_local_sources_rebuild(void);
void hermite_ghost_table_release(void);
void let_foreign_leaf_id_release(void);
#endif
int domain_topleaf_of_key(peanokey key);                /* top leaf of TopNodes holding key */
int domain_topleaf_of_position(const double pos[3]);   /* top leaf whose key range holds pos */
int domain_collect_owned_topleaves(int *out, int cap); /* sorted local owned top-leaf indices */
peanokey domain_peano_key(int i);                     /* Peano key of particle i: the ONLY host route from a position to a key */
struct TimestepBinEntry {integertime ti; int bin; int flags;};
struct TimestepChangeEvent {int idx; int binold; int bin; int type; int host_fallback; double sfr;};
bool gpu_timestep_assignment_takes(long count);
bool gpu_timestep_assign(TimestepBinEntry *steps, int count, double dt_displacement, double dt_turb_driving = 0.0);
bool gpu_timestep_assign_inplace(int count, double dt_displacement, double dt_turb_driving,
                                 TimestepChangeEvent **events_out, int *n_events_out,
                                 int *flags_out);
bool gpu_timestep_zoom_minmax(int count, integertime *ti_min_out, integertime *ti_max_out);
/* Compact inputs for host hmax updates on a lazily drifted tree. */
struct GpuHmaxParticle {
    double radius, scalar_radius, growth;
    int type, growth_eligible;
};
bool gpu_hmax_gather_particles(GpuHmaxParticle *result, int count);
#ifdef RT_SOURCE_INJECTION
bool gpu_rt_source_candidates(std::vector<int> &candidates);
#endif

/* Device data plane of the domain decomposition (domain/gpu_domain.cc): the passes over P[]/CellP[] run on the
 * device where the particle records live.  Each returns 1 when the device did the work, bit-identical to the host
 * loop it stands in for, and 0 when it declined (host backend, coherent host/device memory, particle storage the
 * device cannot read in place, fewer particles than the offload threshold, no device memory) -- the caller then
 * runs that host loop.  A decline never leaves partial results behind. */
struct domain_particle_record;   /* domain/domain_cost_functions.h */
int  gpu_domain_device_storage_active(void);                                          /* 1 if discrete GPU-accessible particle storage is active */
int  gpu_domain_takes(long long n);                                                   /* 1 if the device data plane takes a pass over n particles */
int  gpu_domain_peano_keys(peanokey *key_out, int n);                                 /* key_out[i] = domain_peano_key(i), i < n */
int  gpu_domain_extent_outgrown(int n, int *outgrown_out);                            /* any particle outside the current extent */
int  gpu_domain_local_extent(int n, int grnr, double xmin_out[3], double xmax_out[3]);/* domain_findExtent's local min/max */
int  gpu_domain_first_bad_type(int n, int *first_bad_out);                            /* smallest i with Type outside [0,5], else n */
int  gpu_domain_particle_records(struct domain_particle_record *rec_out, int n, int grnr); /* the costing record of every particle */
int  gpu_domain_set_dest(const int *dest, int n);                                     /* destination task of each particle, -1 if none */
void gpu_domain_dest_invalidate(void);                                                /* particle slots moved: forget the destinations */
int  gpu_domain_flag_exports(int n, int this_task, int grnr, uint64_t p_bytes, uint64_t g_bytes, uint64_t *bytes_out);
int  gpu_domain_count_togo(int n, int this_task, int ntask, int grnr, int *togo, int *togo_gas);
int  gpu_domain_pack_exports(int n, int ntask, const int *togo, const int *togo_gas, long count_togo, long count_togo_gas,
                             int direct, unsigned long long *order_out,
                             struct particle_data *part_host, struct gas_cell_data *gas_host,
                             struct particle_data **part_dev_out, struct gas_cell_data **gas_dev_out);
int  gpu_domain_acquire_recv_buffers(long count_get, long count_get_gas,
                                     struct particle_data **part_dev_out, struct gas_cell_data **gas_dev_out);
int  gpu_domain_unpack_received(const struct particle_data *part_dev, const struct gas_cell_data *gas_dev,
                                int gas_dst_start, long count_get_gas,
                                int other_dst_start, long count_get_other);
void gpu_domain_free_send_buffers(struct particle_data *part_dev, struct gas_cell_data *gas_dev);
void gpu_domain_release_mpi_direct(void);
struct GpuDeadMeta {
    int   idx;
    short type;
    short timebin;
    int   star_idx;
};
int  gpu_domain_move_records(const int *dst, const int *src, int n_moves, int with_cells); /* 1=done, 0=declined unmutated, -1=post-launch error */
int  gpu_domain_swap_records(const int *a, const int *b, int n_swaps, int with_cells);     /* 1=done, 0=declined unmutated, -1=post-launch error */
int  gpu_domain_move_records_two_phase(const int *gas_dst, const int *gas_src, int n_gas_moves,
                                       const int *ng_dst, const int *ng_src, int n_ng_moves); /* 1=done, 0=declined unmutated, -1=post-launch error */
int  gpu_domain_rearrange_find_type_swaps(int ngas, int n, int *gas_bad_out, int *nongas_gas_out,
                                          int max_swaps, int *n_gas_bad_out, int *n_nongas_gas_out);
int  gpu_domain_rearrange_scan_dead(int n, int ngas, int *first_bad_out,
                                    long long *n_dead_gas_out, long long *n_dead_nongas_out);
int  gpu_domain_rearrange_gather_dead(int first_bad, int n, struct GpuDeadMeta *meta_out,
                                      int max_meta, int *n_meta_out);
int  gpu_domain_timebin_compact(int n, uint16_t **tags_out, double *sfr_by_bin,
                                double *sink_mass_by_bin, double *sink_dynmass_by_bin,
                                double *sink_mdot_by_bin, double *sink_medd_by_bin);
int  gpu_domain_filter_positive_mass(const int *cand, int n_cand, unsigned char *keep_out);
#ifdef SINK_PARTICLES
int  gpu_domain_zero_swallow_id(int n);
#endif
int  gpu_domain_move_range(int dst_start, int src_start, int n);                     /* P[dst_start+i] = P[src_start+i], ranges disjoint */
void gpu_domain_end_decomp(void);                                                     /* end of a decomposition: retain bounded scratch */
void gpu_domain_release(void);                                                        /* device scratch, at shutdown */
peanokey peano_hilbert_key(peano1D x, peano1D y, peano1D z, int bits);
peanokey peano_and_morton_key(peano1D x, peano1D y, peano1D z, int bits, peanokey *morton);
peanokey morton_key(peano1D x, peano1D y, peano1D z, int bits);

void pm_init_periodic_allocate(void);
void pm_init_periodic_free(void);
void move_particles(integertime time1);
void gizmo_full_drift_to(integertime time1);
#ifdef __cplusplus
extern "C" {
#endif
void gizmo_full_drift_invalidate(void);
integertime gizmo_full_drift_ti(void);
#ifdef __cplusplus
}
#endif
struct ghost_compact_record;
void ghost_exchange(double safety_factor);
void ghost_exchange_hydro(double safety_factor);
void ghost_exchange_hydro_compact(double safety_factor, const struct ghost_compact_record *import_rec);
void ghost_exchange_hydro_oneway(double safety_factor);
struct ghost_exchange_spec_t;
extern "C" void ghost_exchange_run(const struct ghost_exchange_spec_t *spec);
void ghost_exchange_cleanup(void);
/* True iff a ghost import is live (pool materialized, between import and cleanup);
 * do not infer liveness from ghost_get_num_ghosts()==0, which also holds for a live
 * zero-ghost pool. */
int ghost_pool_is_live(void);
static inline uint32_t gizmo_hash_slot_u32(int x)
{
    uint32_t u = (uint32_t) x;
    u ^= u >> 16;
    u *= 0x7feb352du;
    u ^= u >> 15;
    u *= 0x846ca68bu;
    u ^= u >> 16;
    return u;
}
const int *ghost_get_send_home_idx(int *count_out);
int ghost_send_home_lookup_status(int max_cold_send);
int ghost_send_home_contains(int idx);
/* Local particles may be added, removed or reordered only while no ghost pool is live: imported ghosts
 * occupy the slots just past the local particles.  Every function that changes the local layout calls
 * this first and returns at once when it returns 1, having requested a controlled stop that names `who`.
 * Liveness is entered and left collectively, so every rank answers alike. */
int ghost_require_no_live_pool_for_layout_change(const char *who);
/* Time every particle in the live ghost pool is current to, or -1 when there is
 * no such guarantee. Established only when the owners advanced their particles
 * before packing them; a consumer that reads -1 must keep testing each ghost's
 * own Ti_current. */
integertime ghost_pool_current_ti(void);
/* Largest ghost import this rank has completed over the current and previous domain epoch, and
 * the roll that ends an epoch.  The epoch sizing reads the first and calls the second. */
int ghost_get_epoch_high_water(void);
void ghost_reset_epoch_high_water(void);
int gizmo_get_unmet_split_demand(void);
void gizmo_reset_unmet_split_demand(void);
/* Value-only in-place refresh of the CURRENT ghost pool along the provenance
 * recorded at the last import: owners re-pack their current P/CellP for exactly
 * the already-exported particles; receivers overwrite the existing ghost slots
 * in place. Topology (Pos/h/active-set/slot identity) is assumed unchanged, so
 * NumPart, the home-rank/home-index maps, and any built CSR stay valid. Returns
 * a ghost_refresh_status; on any GHOST_REFRESH_FAIL_* the caller must fall back
 * to a full ghost_exchange_cleanup() + reimport (fail-closed, never a silent
 * partial refresh). The outcome is collective: every rank refreshes or none
 * does, so the fallback is entered by all ranks together. */
enum ghost_refresh_status {
    GHOST_REFRESH_OK              = 0,  /* in-place value refresh done */
    GHOST_REFRESH_SKIP_SERIAL,          /* NTask<=1: no remote ghosts, nothing to do */
    GHOST_REFRESH_FAIL_NO_POOL,         /* no live ghost pool (NumPart_before_ghost<0) */
    GHOST_REFRESH_FAIL_NO_PROVENANCE,   /* send provenance / comm maps absent */
    GHOST_REFRESH_FAIL_POOL_MUTATED,    /* live-pool counts inconsistent with provenance */
    GHOST_REFRESH_FAIL_ON_PEER          /* this rank could refresh, another could not */
};
int ghost_refresh_values(void);
/* The same refresh carrying only a compact record per ghost: a subset of the gas-cell
   fields, for a caller that knows only those changed (the transport sub-steps). The
   record's pack copies a local cell's fields out (a zeroed record for a non-gas slot);
   unpack copies them into a ghost slot. */
struct ghost_compact_record {
    size_t bytes;                                   /* per ghost */
    void (*pack)(int index, char *dst);
    void (*unpack)(int index, const char *src);
    int (*unpack_batch)(const int *slots, const char *buf, int n, size_t rb); /* optional batch unpack; returns 1 if handled directly */
    /* Optional GPU-direct MPI callbacks (active only when gizmo_mpi_gpu_direct_enabled() != 0).
     *  - prepare_host_pack(): invoked outside OpenMP before any host-pack fallback so deferred GPU exports materialize safely.
     *  - pack_device(d_slots, d_buf, n, rb): probe with (NULL, NULL, 0, rb); actual call packs n slots into device d_buf,
     *    fences once before returning 1 so d_buf is ready for GPU-aware MPI_Isend (or returns 0 to fall back to host pack).
     *  - unpack_device(d_slots, d_buf, n, rb, h_slots, class_id): probe with (NULL, NULL, 0, rb, NULL, -1); drain prior async
     *    device unpack before MPI_Irecv with (NULL, NULL, -2, rb, NULL, -1); actual call scatters n records from device d_buf
     *    asynchronously on Kokkos::DefaultExecutionSpace and returns 1 (or 0 to D2H-copy d_buf->rbuf and fall back). */
    void (*prepare_host_pack)(void);
    int (*pack_device)(const int *d_slots, char *d_buf, int n, size_t rb);
    int (*unpack_device)(const int *d_slots, const char *d_buf, int n, size_t rb, const int *h_slots, int class_id);
};
int ghost_refresh_values_compact(const struct ghost_compact_record *rec);
int ghost_refresh_values_compact_restore(const struct ghost_compact_record *rec);
typedef int (*ghost_slot_predicate_fn)(int slot, const void *ctx);
/* Filtered compact refresh: exchanges only slots where pred(slot, ctx) != 0.
   Caller MUST guarantee pred evaluates identically on sender's home slot and
   receiver's ghost slot (e.g., from previously synchronized per-slot metadata)
   so both sides compute matching per-peer counts with zero extra collectives. */
int ghost_refresh_values_compact_filtered(const struct ghost_compact_record *rec,
                                          ghost_slot_predicate_fn pred, const void *ctx);
/* Pre-bucketed power-of-two stride refresh plan: built once per subcycle step with a single
   collective validation, then executed per sub-step as pure nearest-neighbor P2P with zero
   per-substep MPI_Allreduce or NTask scans. */
int  ghost_refresh_stride_plan_build(const int *slot_stride, int slot_stride_len, int n_classes, size_t max_rec_bytes);
void ghost_refresh_stride_plan_preupload_device(void);
int  ghost_refresh_stride_plan_run(const struct ghost_compact_record *rec, int max_class);
int  ghost_refresh_stride_plan_async_prepare_send(int max_class, size_t rb,
                                                  const int **d_send_slots_out, char **d_send_buf_out,
                                                  int *tot_send_out);
/* A successful producer fences the default stream before posting packed sends. */
int  ghost_refresh_stride_plan_begin_async(int max_class, size_t rb, int local_aborted);
int  ghost_refresh_stride_plan_has_pending_async(void);
int  ghost_refresh_stride_plan_finish_async(const struct ghost_compact_record *rec);
/* Call after synchronizing the default stream that reads the shared receive buffers. */
void ghost_plan_device_recv_fenced(void);
int  ghost_refresh_stride_plan_gpu_direct_ready(void);
void ghost_refresh_stride_plan_clear(void);
void ghost_refresh_stride_plan_release_all(void);
/* Unified zero-Allreduce GPU-direct corridor refresh plan (TimeBin/Type-bucketed):
 *   0 = active gas only (O(N_active) on sub-bin steps), 1 = all gas,
 *   2 = all ghosts, 3 = inactive gas only (transport_restore_t2). */
enum {
    GHOST_CORRIDOR_ACTIVE_GAS   = 0,
    GHOST_CORRIDOR_ALL_GAS      = 1,
    GHOST_CORRIDOR_ALL_GHOSTS   = 2,
    GHOST_CORRIDOR_INACTIVE_GAS = 3
};
int  ghost_corridor_plan_build(size_t max_rec_bytes);
int  ghost_corridor_plan_is_valid(void);
int  ghost_corridor_plan_run(const struct ghost_compact_record *rec, int range_id);
void ghost_corridor_plan_clear(void);
/* Request-driven ghost-exchange wire query (shared by mesh/ghost_exchange.cc & hydro/density_gpu.cc). */
struct gx_query_t {
    double pos[3];
    double h;
    int    type;       /* for caller diagnostics; predicate uses h_i directly */
    int    _pad;
};
/* GPU-in-HBM helpers for ghost_exchange.cc (implemented in hydro/density_gpu.cc). */
extern "C" int gizmo_gpu_classify_corridor_slots(const int *send_home_idx, int send_count,
                                                 int num_local, int num_ghosts,
                                                 unsigned char *send_cls_out, unsigned char *recv_cls_out,
                                                 int *bad_out);
extern "C" int gizmo_gpu_send_list_any_behind(const int *home_idx, int n_slots, integertime t_now, int *any_behind_out);
extern "C" int gizmo_gpu_fill_iota(int *d_out, int n, int base, bool fence = true);
struct GxTopFilterNode {
    double center[3];
    double len;
    double sym_h;
    int    nextnode;
    int    sibling;
    int    is_remote;
};
extern "C" int gizmo_gpu_build_queries_from_active(const int *active_list, int n_act,
                                                   unsigned int request_mask, double safety_factor,
                                                   struct gx_query_t **queries_out, int *n_queries_out,
                                                   int *q_bad_out,
                                                   const struct GxTopFilterNode *top_nodes = NULL,
                                                   int n_top_nodes = 0,
                                                   double srm_root_half_len = 0.0);
/* Reverse writeback peer topology over the live ghost pool (for zero-Allreduce P2P writeback). */
int  ghost_wb_peer_topology(const int **peers_out, int *n_peers_out,
                            const int **fwd_send_cnt_out, const int **fwd_recv_cnt_out);
int  hydro_evaluate_gpu_last_call_had_wakeup(void);
/* Set the live ghost pool aside (NumPart back to local, provenance held privately), restore it
 * (same slot layout, new provenance epoch, values to be refreshed by the caller), or drop it.
 * Restore is local and returns 0 when the layout it needs is not there; callers decide
 * collectively. */
int ghost_pool_park(void);
int ghost_pool_restore(void);
void ghost_pool_discard_parked(void);
/* Monotonic count of completed ghost imports. Read by the hydro corridor, which
 * fast-paths a value-refresh only when the live pool's epoch matches the one its
 * published CSR was built from — see hydro/hydro_corridor.cc. */
unsigned long long ghost_provenance_epoch(void);
/* Canonical out-of-line host accessors for `All.*` — defined in
 * declarations/allvars.cc (the TU that owns `All`). Useful where
 * explicit host-extern intent helps readability. With the central
 * AllDevice mirror's device-pass-gated redirect, host wrapper code in
 * GPU TUs may also read `All.*` directly. */
#ifdef __cplusplus
extern "C" {
#endif
struct global_data_all_processes *gizmo_host_all_ptr(void);
integertime gizmo_host_ti_current(void);
#ifdef __cplusplus
}
#endif
#ifdef __cplusplus
extern "C" {
#endif
/* Announce that the local particle set changed membership or order, so cached
 * supply pools keyed on it stop matching. Rank-local, O(1), frees nothing.
 * `reason` documents the call site. */
void ghost_exchange_supply_identity_changed(const char *reason);
/* Announce that gas cells left the gas set without leaving their slots (a swallow zeroed their
 * mass). Rank-local, O(1). The topology stamp reads both epochs. */
void ghost_exchange_gas_eligibility_changed(const char *reason);
void ghost_exchange_topology_stamp(long long *identity_epoch, long long *eligibility_epoch);
#ifdef __cplusplus
}
#endif
void find_next_sync_point_and_drift(void);
void find_dt_displacement_constraint(double hfac);
void process_wake_ups(void);
int particles_woken_last(const int **idx);
void set_units_sfr(void);
int allocate_memory(int do_collective_preflight);   /* Never holds on OOM: requests a soft controlled-stop and returns nonzero; caller drains at its poll. do_collective_preflight selects the arena preflight's fit-check: =1 all-rank (read_ic, one Allreduce); =0 LOCAL only (restart subset/turn, no MPI). Returns 0 ok / 812 arena-OOM / 1 UVM-STL-OOM. */
/* Move the persistent particle-storage arrays owned by allocate_memory() to new_maxpart, carrying the
   live particles over, and publish the new All.MaxPart (All.MaxPartGas follows it). The saved Peano
   keys are NOT among them -- they reallocate themselves when short and are harmless when oversized,
   so they are left to the domain code that owns them. Growing is legal with imported ghosts
   present and a tree standing; releasing capacity requires neither, plus new_maxpart >= NumPart.
   Requesting the current capacity returns immediately. On failure some arrays are left oversized --
   never undersized relative to All -- the accounting stays truthful, a controlled stop is requested
   for the caller to drain, and a nonzero code is returned: 7720 target below the live particle count,
   7721 allocation failed mid-migration, 7723 illegal context, 7724 target overlaps the tree node
   index base. This is the ONLY route by which All.MaxPart may change once storage exists. */
int resize_particle_storage(int new_maxpart);
void begrun(void);
void check_omega(void);
void compute_global_quantities_of_system(void);
void star_formation_parent_routine(void);
int gizmo_gpu_sfr_filter_active(const int *active_list, int n_active, int **candidates_out, int *n_candidates_out);
#if defined(GRAIN_FLUID) && defined(GRAIN_FLUID_PROMOTION)
void grain_promotion_parent_routine(void);
#endif
#if defined(TURB_DRIVING)
void do_turb_driving_step_first_half(void);
void do_turb_driving_step_second_half(void);
double st_return_dt_between_updates(void);
double st_return_mode_correlation_time(void);
double st_return_rms_acceleration(void);
double st_turbdrive_get_gaussian_random_variable(void);
void st_turbdrive_init_ouseq(void);
void st_turbdrive_calc_phases(void);
double st_return_driving_scale(void);
#endif
GIZMO_GPU_FUNCTION double evaluate_NH_from_GradRho(MyFloat gradrho[3], double rkern, double rho, double numngb_ndim, double include_h, int target, struct particle_data *pp = P);
GIZMO_GPU_FUNCTION inline double evaluate_NH_from_GradRho(const Vec3<MyFloat>& gradrho, double rkern, double rho, double numngb_ndim, double include_h, int target, struct particle_data *pp = P) { return evaluate_NH_from_GradRho(const_cast<MyFloat*>(gradrho.data), rkern, rho, numngb_ndim, include_h, target, pp); }
double evaluate_time_since_t_initial_in_Gyr(double t_initial);

#ifdef GALSF
int is_particle_single_star_eligible(long i);
double evaluate_stellar_age_Gyr(long i);
double evaluate_light_to_mass_ratio(double stellar_age_in_gyr, int i);
double calculate_relative_light_to_mass_ratio_from_imf(double stellar_age_in_gyr, int i, int mode);
double calculate_individual_stellar_luminosity(double mdot, double mass, long i);
double return_probability_of_this_forming_sink_from_seed_model(int i);

void particle2in_addFB_fromstars(struct addFB_evaluate_data_in_ *in, int i, int fb_loop_iteration);
double mechanical_fb_calculate_eventrates(int i, double dt);
#if defined(GALSF_RESOLVEDISM_STELLAR_TABLES) && defined(GALSF_RESOLVEDISM) && defined(GALSF_FB_MECHANICAL)
double single_star_eventrates(int i, double dt);
void single_star_events_open(void);
void single_star_feedback_start(void);
int single_star_is_alive(int i);
void single_star_particle2in(struct addFB_evaluate_data_in_ *in, int i, int fb_loop_iteration);
void single_star_feedback_prepare(const int *list, int n);
void single_star_feedback_finish(int loop_ran);
void single_star_deaths_reduce(const double *loc_diag, double *glob_diag);
#ifdef GALSF_RESOLVEDISM_TYPE_IA
double single_star_type_ia_converted_gas(int i);
#endif
#endif
double Z_for_stellar_evol(int i);
#ifdef METALS
void get_jet_yields(double *yields, int i);
#endif
#if defined(GALSF_FB_MECHANICAL) && defined(GALSF_FB_FIRE_STELLAREVOLUTION)
double mechanical_fb_calculate_eventrates_SNe(int i, double dt);
void mechanical_fb_calculate_eventrates_Winds(int i, double dt);
void mechanical_fb_calculate_eventrates_Rprocess(int i, double dt);
void mechanical_fb_calculate_eventrates_Agetracers(int i, double dt);
void particle2in_addFB_SNe(struct addFB_evaluate_data_in_ *in, int i);
int SNe_are_type_Ia(double t_gyr);
double SNe_core_collapse_max_age_Gyr();
double SNe_energy_per_event(int i, int SNeIaFlag);
void particle2in_addFB_winds(struct addFB_evaluate_data_in_ *in, int i);
void particle2in_addFB_Rprocess(struct addFB_evaluate_data_in_ *in, int i);
void particle2in_addFB_ageTracer(struct addFB_evaluate_data_in_ *in, int i);
#ifdef METALS
void get_wind_yields(double *yields, int i);
void get_SNe_yields(double *yields,int i,double t_gyr,int SNeIaFlag, double *Msne);
#endif
#ifdef GALSF_FB_FIRE_AGE_TRACERS
#ifdef GALSF_FB_FIRE_AGE_TRACERS_CUSTOM
int read_agetracerlist(char *fname);
#endif
int get_age_tracer_bin(double age);
double get_age_tracer_bin_start_time(int k);
#endif
#endif
#endif


#if defined(GALSF_ISMDUSTCHEM_MODEL)
void Initialize_ISMDustChem_Global_Variables();
void Initialize_ISMDustChem_Particle_Variables(int i, struct particle_data *pp, struct gas_cell_data *cell);
void ISMDustChem_get_SNe_dust_yields(double *yields, int i, double t_gyr, int SNeIaFlag, double Msne, struct particle_data *pp, struct gas_cell_data *cell);
void ISMDustChem_get_wind_dust_yields(double *yields, int i, struct gas_cell_data *cell);
double specific_Z_AGB_dust(int spec_indx, double star_age, int z_bound);
double cumulative_AGB_dust_returns(int dust_type, double star_age, double z);
/* update_dust_processes + its full hot-path call graph (update_dense_molecular_fields,
 * update_dust_accretion, update_dust_sputtering, update_dust_shattering_and_coagulation,
 * update_dust_photodestruction, ISMDustChem_update_iron_inclusions,
 * ISMDustChem_get_elem_yields_from_species_yields, ISMDustChem_get_species_key_elem,
 * ISMDustChem_get_species_properties, ismdustchem_spec_indx_to_outcome_kind, and the
 * GRAINSIZEEVO-gated bin helpers update_ISMDustChemEvo_bin_number_and_slope,
 * check_for_slope_limiting, ISMDustChemEvo_update_bins_given_{grain_size,mass}_change,
 * ISMDustChemEvo_explicit_shat_coag_poly, ISMDustChemEvo_fast_shat_coag_poly,
 * ISMDustChemEvo_get_new_bin_N_and_slope_given_mass_change,
 * get_ISMDustChemEvo_bin_mass) migrated to solids/ism_dust_chemistry_functions.h as
 * KOKKOS_INLINE_FUNCTION.
 *
 * Lambda_Dust_HighTemperature_Gas_ISM and ISMDustChem_Return_Mass_Where_Dust_Shocked
 * also live there.
 *
 * Plain host-only declarations are intentionally NOT carried in proto.h for the
 * migrated set: a first-declaration trap can bind device-lambda calls
 * (cooling/cooling.cc post_cooling_tail kernel) to the host-only proto.h decl
 * before the inline body from the header is seen. TUs that need these symbols
 * must `#include "../solids/ism_dust_chemistry_functions.h"`. */
double return_ismdustchem_species_of_interest_for_diffusion_and_yields(int i, int k, double mass, struct gas_cell_data *cell);
void update_ISMDustChem_after_mechanical_injection(int j, double mass_shocked, double m0, double mf, double *Z_injected);
void ISMDustChemEvo_renormalize_dust_fields(int i, struct particle_data *pp, struct gas_cell_data *cell);
#if defined(GALSF_ISMDUSTCHEM_GRAINSIZEEVO)
void Initialize_ISMDustChemEvo_Particle_Variables(int i, struct particle_data *pp, struct gas_cell_data *cell);
void ISMDustChemEvo_get_SNe_dust_grain_size_yields(double *yields, int i, int SNeIaFlag, double Msne, struct particle_data *pp, struct gas_cell_data *cell);
void ISMDustChemEvo_get_wind_dust_grain_size_yields(double *yields, double Msne);
void ISMDustChem_SNe_sputtering_step(int spec_indx, double *init_bin_N, double *init_bin_slope, double *init_bin_M, double *final_bin_N, double *final_bin_slope, double *final_bin_M, double bulk_dens);
void ISMDustChem_SNe_shattering_step(int spec_indx, double *init_bin_N, double *init_bin_slope, double *init_bin_M, double *final_bin_N, double *final_bin_slope, double *final_bin_M, double bulk_dens);
// Below functions only for debugging
void ISMDustChemEvo_check_bins_after_update(int i, int update_process, double mass); 
void ISMDustChemEvo_check_yields_before_update(double *bin_nums, double *bin_slopes, double *bin_masses, int yields_process, int species_num, double total_mass);
#endif
#endif

#if defined(GALSF_SFR_IMF_SAMPLING_DISTRIBUTE_SF)
void update_stellarnumber_and_timedistribofstarformation(void);
#endif

#ifdef SINGLE_STAR_DIRECT_GRAVITY
void star_direct_gravity_build_table(void);
void star_direct_gravity_compute(void);
void star_direct_gravity_free_table(void);
#endif
void star_direct_gravity_gpu_release(void);
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
void photoion_per_direction_gpu_release(void);
#endif

#ifdef SINGLE_STAR_FB_JETS
double single_star_jet_velocity(int n);
double single_star_jet_mdot(int n);
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
double single_star_feedback_velocity_fortimestep(int n);
#endif
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
void singlestar_subgrid_protostellar_evolution_update_track(int n, double dm, double dt, int allow_stage_change = 1);
#if (SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION == 2)
double ps_polytropic_index(int stage, double mdot, double mass);
double ps_rhoc(double m, double n_ad, double r);
double ps_Pc(double m, double n_ad, double r);
double ps_Tc(double rhoc, double Pc);
double ps_beta(double m, double n_ad, double rhoc, double Pc);
double ps_betac(double rhoc, double Pc, double Tc);
double ps_dlogbeta_dlogm(double m, double r, double n_ad, double beta, double rhoc, double Pc);
double ps_dlogbetaperbetac_dlogm(double m, double r, double n_ad, double beta, double rhoc, double Pc, double Tc);
double ps_lum_I(double mdot);
double ps_lum_MS(double m);
double ps_radius_MS_in_solar(double m);
double ps_lum_Hayashi_BB(double m, double r);
#endif
double stellar_lifetime_in_Gyr(int n);
double single_star_relic_SN_mass(int n);
#if defined(SINGLE_STAR_FB_WINDS)
double single_star_wind_mdot(int n, int set_mode);
double single_star_wind_velocity(int n);
double single_star_escape_speed(int n);
double singlestar_WR_lifetime_Gyr(int n);
#endif
#if defined(SINGLE_STAR_FB_SNE)
double single_star_SN_velocity(int n);
void single_star_SN_init_directions(void);
#endif
#ifdef SINGLE_STAR_MERGE_AWAY_CLOSE_BINARIES
int is_star_eligible_for_binary_merge_away(int j);
#endif
#endif

#if defined(DO_FLUID_ALTSPECIES_DRAG_CALCULATION)
void apply_grain_dragforce(void);
#endif

#ifdef RT_INFRARED
GIZMO_GPU_FUNCTION double get_min_allowed_dustIRrad_temperature(void);
GIZMO_GPU_FUNCTION double dust_dE_cooling(int i, double Tgas, double Tdust, double *Tdust_fixedpoint_1, double *Tdust_fixedpoint_2, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double rt_ir_lambdadust(int i, double Tgas, struct particle_data *pp, struct gas_cell_data *cell);
#endif

#if defined(GALSF_FB_FIRE_RT_HIIHEATING) || (defined(RT_CHEM_PHOTOION) && defined(GALSF))
double particle_ionizing_luminosity_in_cgs(long i);
#endif

#ifdef GALSF_FB_FIRE_RT_HIIHEATING
void HII_heating_singledomain(void);
int do_the_local_ionization(int target, double dt, int source);
#endif

#ifdef GALSF_FB_FIRE_RT_LONGRANGE
void selfshield_local_incident_uv_flux(void);
#endif

#ifdef GALSF_FB_MECHANICAL
void determine_where_SNe_occur(void);
void mechanical_fb_calc_toplevel(void);
void verify_and_assign_local_mechfb_integrals(void);
#endif

#ifdef GALSF_FB_THERMAL
void determine_where_addthermalFB_events_occur(void);
void thermal_fb_calc(void);
#endif

#ifdef COOL_METAL_LINES_BY_SPECIES
/*double GetMetalLambda(double, double);*/
#ifndef CHIMES
GIZMO_GPU_FUNCTION double GetLambdaSpecies(long k_index, long index_x0y0, long index_x0y1, long index_x1y0, long index_x1y1, double dx, double dy, double dz, double mdz);
void LoadMultiSpeciesTables(void);
void ReadMultiSpeciesTables(int iT);
char *GetMultiSpeciesFilename(int i, int hk);
#endif
#endif

double sink_fb_angleweight(double sink_lum_input, Vec3<double>& sink_angle, double dx, double dy, double dz);

#if defined(GALSF_SUBGRID_WINDS)
void assign_wind_kick_from_sf_routine(int i, double sm, double dtime, double* pvtau_return);
#endif

#if defined(GALSF_FB_FIRE_RT_LOCALRP)
void radiation_pressure_winds_consolidated(void);
#endif
#ifdef GALSF_RESOLVEDISM_RADPRESSURE
void stella_radiation_pressure(void);
int stella_radp_star_shines(int i);
#endif

#if defined(SINK_PARTICLES)
#endif

#ifdef DM_DISPERSION_LOOP_ACTIVE
void disp_setup_smoothinglengths(void);
void disp_density(void);
#endif

#ifdef DM_HEATING
void apply_dm_heating(void);
#endif


#ifdef COSMIC_RAY_SUBGRID_LEBRON
GIZMO_GPU_FUNCTION double cr_get_source_injection_rate(int i, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double cr_get_source_shieldfac(int i, struct particle_data *pp, struct gas_cell_data *cell);
#endif


#ifdef CHIMES
double chimes_convert_u_to_temp(double u, double rho, int target, struct particle_data *pp, struct gas_cell_data *cell);
void chimes_update_gas_vars(int target, struct particle_data *pp, struct gas_cell_data *cell);
void chimes_cache_solved_state(int target, double u_code, struct gas_cell_data *cell);
void chimes_gizmo_exit(void);
#ifdef COOL_METAL_LINES_BY_SPECIES
void chimes_update_element_abundances(int i, struct particle_data *pp, struct gas_cell_data *cell);
#endif
#ifdef CHIMES_TURB_DIFF_IONS
void chimes_update_turbulent_abundances(int i, int mode, struct particle_data *pp, struct gas_cell_data *cell);
#endif
#ifdef CHIMES_METAL_DEPLETION
void chimes_init_depletion_data(void);
void chimes_compute_depletions(double nH, double T, int thread_id);
#endif
#else
#endif
#if defined(COOL_GRACKLE) && (COOL_GRACKLE_CHEMISTRY > 0)
void grackle_cache_species_state(int target);
#endif
void cooling_parent_routine(void);
#ifdef NUCLEAR_NETWORK
void nuclear_parent_routine(void);
void InitNuclearNetwork(void);
#endif
void density(void);
void do_box_wrapping(bool refresh_unchanged_shadow = true);
void energy_statistics(void);
void ensure_neighbours(void);

void output_log_messages(void);
void ewald_corr(double dx, double dy, double dz, double *fper);
void ewald_force(int ii, int jj, int kk, double x[3], double force[3]);
void ewald_init(void);
double ewald_psi(double x[3]);
double ewald_pot_corr(double dx, double dy, double dz);
integertime find_next_outputtime(integertime time);
integertime get_timestep(int p, double *a, int flag);
double diffusion_timestep_prefactor(void);
double gas_courant_dt(int p, double L_particle);
#ifdef COSMIC_RAY_FLUID
double cosmic_ray_courant_dt(double L_particle, double cr_speed);
double cosmic_ray_transport_dt(int p, int k_CRegy, double L_particle);
#endif
#ifdef RADTRANSFER
double radiation_courant_dt(int p, double L_particle);
double radiation_transport_dt(int p, double dt, double L_particle, double csnd, double dt_prefac_diffusion, double *dt_courant_io, double *dt_superstep_io);
#endif
double return_timestep_dilation_factor(int i, struct particle_data *pp);      /* live, host-only: particle */
double return_node_timestep_dilation_factor(int no);                          /* live, host-only: tree node */
GIZMO_GPU_FUNCTION double timestep_dilation_factor(int i, const struct particle_data *pp); /* value frozen at timestep assignment */
GIZMO_GPU_FUNCTION double unit_integertime_in_physical(int i, struct particle_data *pp);
GIZMO_GPU_FUNCTION double get_physical_timestep_from_timebin(int bin, int i, struct particle_data *pp);
GIZMO_GPU_FUNCTION double get_particle_timestep_in_physical(int i, struct particle_data *pp);
GIZMO_GPU_FUNCTION double get_particle_feedback_timestep_in_physical(int i, struct particle_data *pp);

void gravity_tree(void);
void refresh_old_acceleration_for_tree_opening(void);
void gravity_note_incomplete_import(int node, unsigned long long id, int ptype, double len, double mass);
void gravity_note_incomplete_import_count(long long n);
void gravity_note_incomplete_import_nodes(const int *nodes, int n, int overflow);
int gravity_get_incomplete_import_nodes(int *out, int cap, int *overflow_out);
long long gravity_incomplete_import_count(void);
void gravity_note_unshippable_import(long long n);
long long gravity_unshippable_import_count(void);
int gravity_incomplete_import_example(char *buf, int buflen);
void gravity_clear_incomplete_import(void);
void hydro_force(void);
#ifdef METALS_EXACT_PAIRWISE_EXCHANGE
void metal_exchange_record_touched(int i);              /* a local cell whose pair count left zero (gradients_loop.cc) */
int metal_exchange_take_touched(const int **list);
void metal_exchange_release_touched(void);
#endif
void init(void);
double GetCoolingTime(double u_old, double rho, double ne_guess, double *ne_eval, int target, struct particle_data *pp, struct gas_cell_data *cell);
double GetNetCoolingRate(double u_old, double rho, double ne_guess, double *ne_eval, int target, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double get_equilibrium_dust_temperature_estimate(int i, double shielding_factor_for_exgalbg, double T, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double gas_dust_heating_coeff(int i, double T, double Tdust, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double rt_eqm_dust_temp(int i, double T, double dust_absorption_rate, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double dust_dEdt(int i, double T, double Tdust, double dust_absorption_rate, double fdustmet_init, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double return_electron_fraction_from_heavy_ions(int target, double temperature, double density_cgs, double n_elec_HHe, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION MyFloat return_electron_fraction_from_Cplus(int target, MyFloat temp, MyFloat x_elec, MyFloat shieldfac, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION MyFloat return_electron_fraction_from_Oplus(int target, MyFloat nHp, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION MyFloat return_electron_fraction_from_molecular_ions(int target, MyFloat temp, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION MyFloat return_electron_fraction_from_alkali(int i, MyFloat temp, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION MyFloat get_FUV_G0(int i, MyFloat shieldfac, int mode, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION MyFloat f_Cplus(int i, MyFloat temp, MyFloat x_elec, MyFloat shieldfac, struct particle_data *pp, struct gas_cell_data *cell); 
GIZMO_GPU_FUNCTION MyFloat f_Oplus(MyFloat nHp);
MyFloat f_CO(int i, MyFloat temp, MyFloat x_elec, MyFloat shieldfac, MyFloat nHp, struct particle_data *pp, struct gas_cell_data *cell);
MyFloat alpha_recomb_grain(int i, MyFloat temp, MyFloat x_slec, MyFloat shieldfac, const char *ion_name, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION MyFloat grain_charge_psi(int i, MyFloat temp, MyFloat x_elec, MyFloat shieldfac, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION MyFloat total_ionization_rate_C(int i, MyFloat shieldfac, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION MyFloat cosmic_ray_ionization_rate_C(int i, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION MyFloat photoionization_rate_C(int i, MyFloat shieldfac, struct particle_data *pp, struct gas_cell_data *cell);
int ion_name_to_index(const char *ion_name, struct gas_cell_data *cell);
double get_starformation_rate(int i, int mode);
void update_internalenergy_for_galsf_effective_eos(int i, double tcool, double tsfr, double cloudmass_fraction, double rateOfSF);
void init_clouds(void);
size_t my_fwrite(void *ptr, size_t size, size_t nmemb, FILE * stream);
size_t my_fread(void *ptr, size_t size, size_t nmemb, FILE * stream);
void mpi_printf(const char *fmt, ...);
void open_outputfiles(void);
#if defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
void open_sn_details_log(void);
#endif
int peano_hilbert_order(void);   /* 1 if it ordered the particles */
void predict(double time);
void read_ic(char *fname);
void input_source_filename(char *out, size_t n);   /* which file set this run reads its particles from (IC, or a snapshot when starting from one) */
long long peek_total_particles_in_input(const char *fname);   /* particle count from an input header, for startup memory sizing; -1 if unreadable */
void gizmo_register_hdf5_deflate_filter(void);  /* file_io/hdf5_deflate_filter.cc */
int read_outputlist(char *fname);
void read_parameter_file(char *fname);
void rearrange_particle_sequence(int tree_rebuilt_before_next_walk = 0, bool gas_appended_at_tail = false);
void swap_treewalk_pointers(int i, int j);
void remove_particle_from_tree(int i);
void reorder_gas(void);
void reorder_particles(void);
void restart(int modus);
long long peek_total_particles_in_restart(void);   /* particle count from the restart set, for startup memory sizing; -1 if unreadable */
void run(void);
/* Controlled-stop / bad-stop machinery for the Vista no-MPI_Abort policy.
 *
 * Vista policy: a bad stop is the DEFAULT termination. The flagging rank
 * records the stop (no MPI / no alloc / no Kokkos here, so it is safe inside
 * per-particle loops and device-dispatcher callers), keeps draining to the
 * next collective poll, and the run exits through main()'s normal
 * gizmo_kokkos_finalize() + MPI_Finalize() shutdown — NOT MPI_Abort, which
 * wedges Vista GH200 nodes in SLURM CG.
 *
 * Use where (a) all ranks reach a collective poll in the same collective
 * order regardless of which rank flagged (collective symmetry — a
 * short-circuit that skips a collective peers still call DEADLOCKS), AND
 * (b) the flagging rank can drain to that poll without dereferencing the
 * failed object, mutating a table/global with the invalid value, or
 * launching invalid device work (else add a tiny local return/break).
 *
 * gizmo_fatal_hard_exit_reviewed() (core/gizmo_fatal.cc) is the SSOT last-resort
 * termination home. Its DEFAULT path is a no-cleanup fail-fast _exit -- NO
 * MPI_Abort, NO fence, NO finalize, NO hold (the former infinite scancel-wait
 * hold + device fence was itself a GH200 node-lock amplifier and is retired).
 * It is a last resort, NOT the target --
 * prefer converting the caller to graceful controlled-stop + poll.
 * Use ONLY for the rare audited cases where no collective poll
 * is reachable: mid-protocol MPI transport corruption, and residual incidental
 * allocator capacity failures with no preflight coverage. NOTE on allocation:
 * this is NOT a blanket "allocation failure = hard-abort" rule — large
 * symmetric allocations get caller-side collective preflight (graceful);
 * myfree* invariant paths are bad-stop + immediate local return (void, safe to
 * drain to the next poll); but myrealloc* invariant paths are temporary
 * reviewed hard candidates until their two callers (domain.cc, mpi_util.cc) are
 * guarded — a bad-stop+return there would hand the caller a falsely "resized"
 * buffer. Only the residual incidental capacity failures + myrealloc* invariants
 * are TEMP hard candidates. Everything else uses the bad-stop request.
 *
 * The "_local_reason" accessor is honest: ranks that did not flag
 * return NULL. Run-loop printers should NULL-check. */
void        gizmo_request_controlled_stop(int code, const char *reason,
                                          const char *file, int line, const char *func);
void        gizmo_collect_controlled_stop(void);
#ifdef KETJU_REGULARIZATION
int         gizmo_collect_controlled_stop_and_max(int value);   /* the same collective; returns the largest value over the ranks */
#endif
int         gizmo_poll_controlled_stop(void);   /* collect + return global code; for top-level poll points */
void        gizmo_exit_bad_stop_if_requested(const char *poll_site);  /* collect + graceful finalize+exit if any rank flagged; barrier-equivalent sync */
[[noreturn]] void gizmo_clean_exit(int status);  /* collective clean teardown (AMG + Kokkos + MPI_Finalize) then exit(status) */
#ifdef GALSF_RESOLVEDISM_STELLAR_TABLES
void stellar_evolution_tables_init(void);  /* start-up check of the installed tables (rank 0) */
void stellar_evolution_tables_load(void);  /* collective: read on rank 0, shared per node, device copy */
void stellar_evolution_tables_free(void);  /* collective: device copies and the node-shared window; idempotent */
#endif
#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION
void photoionization_per_direction(void);  /* collective: Stromgren fronts of the ionising single stars; marks the cells inside */
#endif
#ifdef GALSF_RESOLVEDISM_RECORDS
void single_star_records_free_all(void);  /* galaxy_sf/single_star_record.cc */
#endif
int         gizmo_controlled_stop_code(void);
const char *gizmo_controlled_stop_local_reason(void);
/* Asking the working memory pool whether something will fit, before trying to take it.
 *
 * These three are the way to do that; there is no other, and nothing new should be built for it.
 * Code that is about to take a large amount from the pool asks first and arranges its own graceful
 * stop, or shortens what it was going to take, rather than finding out from a failed allocation
 * partway through. The round-based transports use them to decide how much to move at once, and the
 * long-range mesh uses them to refuse a step that cannot be served. `mpi_report_comittable_memory`
 * below answers the related but separate question of how much the machine itself can give a task.
 */
int         gizmo_alloc_fits_this_rank(size_t bytes, int nblocks);   /* LOCAL (no MPI): 1 if `bytes` + `nblocks` fit in THIS rank's arena + block-table, else 0. Safe in subset/turn; building block for caller-side OOM preflight. */
int         gizmo_alloc_fits_all_ranks(size_t bytes, int nblocks);   /* collective: 1 if `bytes` AND `nblocks` blocks fit in the arena + block-table on EVERY rank, else 0 (caller-side preflight for large symmetric allocations) */
size_t      gizmo_mymalloc_rounded_size(size_t n);      /* arena bytes a request of n actually consumes (MIN_ALIGNMENT rounding); for accurate preflight totals */
size_t      comm_chunk_bytes(void);                      /* CommChunkSize in bytes: a fraction of a megabyte counts, at least 1, capped so that no byte arithmetic on it overflows */
double      comm_chunk_megabytes_default(void);         /* size to send particle data between tasks in, when the parameter file does not say */
/* Vista never-hang fatal policy (fail-fast, cleanup-forbidden) -- core/gizmo_fatal.{h,cc}. */
[[noreturn]] void gizmo_fatal_hard_exit_reviewed(int code, const char *reason,
                                            const char *file, int line, const char *func);
[[noreturn]] void gizmo_fatal_fast_exit(int code, const char *reason_static);
void gizmo_install_fatal_signal_handlers(void);
void gizmo_install_mpi_error_handler(void);
void gizmo_mpi_set_failfast_errhandler(MPI_Comm comm);
void savepositions(int num);
double my_second(void);
void set_softenings(void);
void set_units(void);
void setup_smoothinglengths(void);
void apply_special_boundary_conditions(int i, double mass_for_dp, int mode);

void minimum_large_ints(int n, long long *src, long long *res);
void sumup_large_ints(int n, int *src, long long *res);
void sumup_longs(int n, long long *src, long long *res);

void statistics(void);
double timediff(double t0, double t1);
void veldisp(void);
int binarySearch(const double * arr, const double x, const int l, const int r, const int total);

double get_gravkick_factor(integertime time0, integertime time1, int i, int mode);
double drift_integ(double a, void *param);
double gravkick_integ(double a, void *param);
double growthfactor_integ(double a, void *param);
void init_drift_table(void);
double get_drift_factor(integertime time0, integertime time1, int i, int mode);
double get_drift_factor_undilated(integertime time0, integertime time1);
double measure_time(void);
void cpu_charge(int bucket, double dt);
void cpu_charge_child(int bucket, double dt);
double cpu_minus_children(double elapsed, double child0);
void cpu_chain_sync(double t);
#ifdef OUTPUT_TIMING_BREAKDOWN
/* What each cpu.txt bucket's wall time was spent on (system/timing_breakdown.cc): device kernel time of the kernels
 * launched in it, host time waiting on the device, host time in OpenMP parallel regions, kernel launches, fences. */
enum {TIMING_BREAKDOWN_GPU, TIMING_BREAKDOWN_WAIT, TIMING_BREAKDOWN_OMP, TIMING_BREAKDOWN_LAUNCHES, TIMING_BREAKDOWN_FENCES, TIMING_BREAKDOWN_FIELDS};
void timing_breakdown_register_settings(void);
void timing_breakdown_register(void);
void timing_breakdown_release(void);
void timing_breakdown_note_span_start(double t);
void timing_breakdown_charge(int bucket, double dt);
void timing_breakdown_end_step(double *step);
#endif
double report_time(void);

/* on some DEC Alphas, the correct prototype for pow() is missing,
   even when math.h is included ! */
#ifndef __NVCOMPILER
double pow(double, double);
#endif


void long_range_init(void);
void long_range_force(void);
void pm_init_periodic(void);
#ifdef PMGRID
struct GpuPmMesh;
int gpu_pm_region_extent(double xmin[2][3], double xmax[2][3]);
int gpu_pm_check_bounds(int grnr, long *count, int *first);
GpuPmMesh *gpu_pm_mesh_prepare(int grid, int grnr, double scale, int components);
int gpu_pm_mesh_count(const GpuPmMesh *mesh);
void gpu_pm_mesh_export(const GpuPmMesh *mesh, void *indices, size_t index_bytes, void *density,
                        const int *slab_to_task, int *first, int *count);
void gpu_pm_mesh_readout(const GpuPmMesh *mesh, const void *field, int ncomp, int first_component,
                         double factor = 1.0, double periodic_potential_factor = 1.0);
void gpu_pm_mesh_release(GpuPmMesh *mesh);
int gpu_pm_reset_fields(void);
int gpu_pm_add_background_accel(double fac);
#endif
void pmforce_periodic(int mode, int *typelist);
void pm_init_regionsize(void);
void pm_init_nonperiodic(void);
int pmforce_nonperiodic(int grnr);

int pmpotential_nonperiodic(int grnr);
void pmpotential_periodic(void);

void readjust_timebase(double TimeMax_old, double TimeMax_new);

void pm_setup_nonperiodic_kernel(void);


#if defined(RADTRANSFER) || defined(RT_USE_GRAVTREE)
#ifdef CHIMES_STELLAR_FLUXES
GIZMO_GPU_FUNCTION double chimes_G0_luminosity(double stellar_age, double stellar_mass);
GIZMO_GPU_FUNCTION double chimes_ion_luminosity(double stellar_age, double stellar_mass);
GIZMO_GPU_FUNCTION int rt_get_source_luminosity_chimes(int i, int mode, double *lum, double *chimes_lum_G0, double *chimes_lum_ion, struct particle_data *pp, struct gas_cell_data *cell);
#endif
GIZMO_GPU_FUNCTION int rt_get_source_luminosity(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION int rt_get_donation_target_bin(int bin);
GIZMO_GPU_FUNCTION int rt_get_lum_band_stellarpopulation(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION int rt_get_lum_band_agn(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION int rt_get_lum_band_singlestar(int i, int mode, double *lum, struct particle_data *pp, struct gas_cell_data *cell);
void rt_define_effective_frequencies_in_bands(void);
GIZMO_GPU_FUNCTION double rt_kappa(int j, int k_freq, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION void rt_update_kappas_for_cell(int i, int update_gas_and_ir_bands, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION int check_if_absorbed_photons_can_be_reemitted_into_same_band(int kfreq);
GIZMO_GPU_FUNCTION double rt_absorb_frac_albedo(int j, int k_freq, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double rt_absorption_rate(int i, int k_freq, struct particle_data *pp, struct gas_cell_data *cell);
#ifdef RT_SOLVER_EXPLICIT
GIZMO_GPU_FUNCTION inline double rt_diffusion_coefficient(int i, int k_freq, struct gas_cell_data *cell) {
    return cell[i].flux_limiter(k_freq) * C_LIGHT_CODE_REDUCED / (1.e-45 + cell[i].Rad_Kappa[k_freq] * cell[i].Density*All.cf_a3inv);
}
#endif
GIZMO_GPU_FUNCTION void rt_eddington_update_calculation(int j, struct particle_data *pp, struct gas_cell_data *cell);
#ifdef RADTRANSFER
GIZMO_GPU_FUNCTION void rt_update_driftkick(int i, double dt_entr, int mode, struct particle_data *pp, struct gas_cell_data *cell);
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
void cbe_rad_packet_ambient_gather(void);
void cbe_rad_packet_material_update_and_return(void);
void cbe_rad_packet_scratch_free(void);
void cbe_rad_source_packet_normalize(void);
#endif
#ifdef RT_INFRARED
GIZMO_GPU_FUNCTION double rt_update_driftkick_and_ir_kappa(int i, double dt_entr, struct particle_data *pp, struct gas_cell_data *cell);
#endif
#endif
#endif
#ifdef RT_SOURCE_INJECTION
void rt_source_injection(void);
#endif
GIZMO_GPU_FUNCTION MyFloat dust_planck_mean_opacity(MyFloat Trad, MyFloat Tdust);

#ifdef TRANSPORT_SUBCYCLE
int transport_subcycle_keep_wanted(void);
int transport_subcycle_keep_topology(void);
void transport_subcycle_exchange_fluxes(int transport_sub);
void transport_subcycle_kick(int transport_sub);
void transport_subcycle_prepare_topology(void);
void transport_subcycle_finish_topology(void);
const int64_t *transport_subcycle_pair_starts(void);
#endif

#ifdef RADTRANSFER
void rt_set_simple_inits(int RestartFlag);
#if defined(RT_EVOLVE_INTENSITIES)
void rt_init_intensity_directions(void);
#endif
GIZMO_GPU_FUNCTION void rt_get_lum_gas(int target, double *je, struct particle_data *pp, struct gas_cell_data *cell);
#ifdef RT_ISRF_BACKGROUND
GIZMO_GPU_FUNCTION void rt_apply_boundary_conditions(int i, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION void get_background_isrf_urad(int i, double *urad);
GIZMO_GPU_FUNCTION double background_isrf_cmb_Teff(void);
#endif
GIZMO_GPU_FUNCTION double slab_averaging_function(double x);
GIZMO_GPU_FUNCTION double blackbody_lum_frac(double E_lower, double E_upper, double T_eff);
GIZMO_GPU_FUNCTION double stellar_lum_in_band(int i, double E_lower, double E_upper, struct particle_data *pp, struct gas_cell_data *cell);
GIZMO_GPU_FUNCTION double rt_irband_egydensity_in_band(int i, double E_lower, double E_upper, struct gas_cell_data *cell);

#ifdef RT_CHEM_PHOTOION
/* rt_return_photon_number_density is now cell[i].rt_photon_number_density(k) */
GIZMO_GPU_FUNCTION double rt_photoion_chem_return_temperature(int i, double internal_energy, struct particle_data *pp, struct gas_cell_data *cell);
void rt_update_chemistry(void);
void rt_get_sigma(void);
void rt_write_chemistry_stats(void);
#endif

#endif
GIZMO_GPU_FUNCTION double rt_kappa_adaptive_IR_band(int i, double T_dust, double Trad, int do_emission_absorption_scattering_opacity, int dust_or_gas_opacity_only_flag, struct particle_data *pp, struct gas_cell_data *cell);


int find_block(char *label,FILE *fd);


#if defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE)
#ifdef PMGRID
void pmtidaltensor_periodic_diff(void);
int pmtidaltensor_nonperiodic_diff(int grnr);
void pmtidaltensor_periodic_fourier(int component);
int pmtidaltensor_nonperiodic_fourier(int component, int grnr);
void pmforce_periodic_with_tidal(void);
int pmforce_nonperiodic_with_tidal(int grnr);
#endif
#endif

int ags_gravity_kernel_shared_BITFLAG(short int particle_type_primary);
#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
void ags_setup_smoothinglengths(void);
void ags_density(void);
int ags_density_isactive(int i);
double ags_return_maxsoft(int i);
double ags_return_minsoft(int i);
void AGSForce_calc(void);
#endif

#ifdef HYDRO_MESHLESS_FINITE_VOLUME
void advect_mesh_point(int i, double dt);
#endif

#if (SINGLE_STAR_TIMESTEPPING > 0)
void subtract_companion_gravity(int i);
#endif


void hydro_gradient_calc(void);
void construct_gradient(Vec3<MyDouble>& grad, int i);
#ifdef MHD_MODIFIED_GRADIENT
void mg_gradient_correction_calc(void);
void mg_note_gas_slots_changed(void);       /* local gas cells changed slots (moved between tasks, reordered, created, removed) */
void mg_free_kept_amg_hierarchy(int only_if_stale); /* collective: frees the MG solver's kept AMG hierarchy (if any task noted a change) */
#else
static inline void mg_note_gas_slots_changed(void) {}
static inline void mg_free_kept_amg_hierarchy(int only_if_stale) {(void) only_if_stale;}
#endif
inline void construct_gradient(double *grad, int i) { Vec3<MyDouble> v{grad[0],grad[1],grad[2]}; construct_gradient(v,i); grad[0]=v[0]; grad[1]=v[1]; grad[2]=v[2]; }
void local_slopelimiter(double *grad, double valmax, double valmin, double alim, double h, double shoot_tol, int pos_preserve, double d_max, double val_cen);
inline void local_slopelimiter(Vec3<double>& grad, double valmax, double valmin, double alim, double h, double shoot_tol, int pos_preserve, double d_max, double val_cen) { local_slopelimiter(grad.data, valmax, valmin, alim, h, shoot_tol, pos_preserve, d_max, val_cen); }

#ifdef TURB_DIFF_DYNAMIC
void dynamic_diff_vel_calc(void);
void dynamic_diff_calc(void);
#endif

#ifdef PARTICLE_EXCISION
void apply_excision();
#endif

#ifdef DM_SIDM
/* prob_of_interaction / calculate_interact_kick moved to
   sidm/sidm_helper_functions.h (KOKKOS_INLINE_FUNCTION). Only the
   host-only tabulation and initialization helpers remain here. */
void init_self_interactions();
#ifdef GRAIN_COLLISIONS
/* return_grain_cross_section_per_unit_mass / prob_of_grain_interaction moved
   to solids/grain_helper_functions.h. */
#endif
#endif

#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4)
void special_rt_feedback_injection(void);
#endif

#ifdef CBE_INTEGRATOR
void do_cbe_initialization(void);
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
void cbe_on_gas_cell_destroy(int i);
#endif
void do_cbe_predict_drift(int i, double dt_drift, double dt_gravkick, double dt_gravkick_pm);
void cbe_particle_moment_accel(int i, double a_out[3]); /* strongest-basis dv/dt for the accel timestep */
void cbe_collision_parent_routine(void); /* operator-split intra-cell CBE collision operators (no-op unless CBE_INTEGRATOR_COLLISIONS + cross-section>0) */
void cbe_sync_pred_to_conserved(int i);
/* cbe_flux_tophat_vacuum, do_cbe_drift_kick_kernel, do_cbe_postgravity_kernel,
   do_cbe_predict_drift_kernel live in sidm/cbe_integrator_functions.h
   (KOKKOS_INLINE_FUNCTION). The host entry points are
   cbe_drift_kick_evaluate_gpu / cbe_postgravity_evaluate_gpu
   (sidm/sidm_gpu_decls.h) and do_cbe_predict_drift (above). */
/* Per-output-interval CBE diagnostic counter scaffold. Counters defined in sidm/cbe_integrator.cc; populated by
 * later commits; emitted to FdCbeDiagnostics (cbe_diagnostics.txt) when
 * the CBE_INTEGRATOR_OUTPUT_MOREINFO gate is set (or under the broader
 * OUTPUT_ADDITIONAL_RUNINFO gate). Gated entirely so production runs can
 * purge the diagnostic subsystem by disabling the flag. */
#if defined(OUTPUT_ADDITIONAL_RUNINFO) || defined(CBE_INTEGRATOR_OUTPUT_MOREINFO)
void cbe_step_diagnostics_reset(void);
void cbe_step_diagnostics_emit(void);
void cbe_step_diagnostics_observe_face(double face_residual_max,
                                        double face_residual_sum,
                                        long long bracket_fail_count);
void cbe_step_diagnostics_observe_recon(long long rho_clamp_count,
                                         long long S_clamp_count);
void cbe_step_diagnostics_observe_repair(double dP, double dT);
void cbe_step_diagnostics_observe_pairing_free_slot(long long count);
#if defined(CBE_INTEGRATOR_HEATFLUX)
void cbe_step_diagnostics_observe_qclamp(long long n, long long frozen, double mass, double max_shat, double dQ);
#endif
#if defined(CBE_INTEGRATOR_WITHGRADIENTS)
void cbe_step_diagnostics_observe_grad_nonfinite(long long count);
#endif
#endif
#if defined(CBE_INTEGRATOR_WITHGRADIENTS)
/* CBE persistent gradient pre-force pass — parallel to DMGrad_gradient_calc.
 * Called from core/accel.cc compute_additional_forces_for_all_particles().
 * Refreshes P[i].Gradients_CBE_basis_moments for AGSForce-active i (two
 * passes: raw LSQ + pairwise BJ-style limiter); inactive particles retain
 * prior gradient (hydro semantics). */
void CBEGrad_gradient_calc(void);
#ifdef CBE_NEIGHBOUR_CORRIDOR
/* The CBE neighbour corridor (declarations/precompiler_logic.h): CBEGrad's two
 * passes and AGSForce share one ghost import and one neighbour list per
 * subgroup (sidm/cbe_integrator_gradients.cc). */
void cbe_corridor_begin(void);
void cbe_corridor_refresh(void);
void cbe_corridor_end(void);
#endif
#endif
#endif


#ifdef DM_FUZZY
void do_dm_fuzzy_initialization(void);
void do_dm_fuzzy_drift_kick(int pindex, double dt_entr, int mode);
void DMGrad_gradient_calc(void);
/* do_dm_fuzzy_flux_computation / _old / dm_fuzzy_reconstruct_and_slopelimit
   moved to sidm/dm_fuzzy_functions.h (KOKKOS_INLINE_FUNCTION). */
#endif


/* The binary-orbit integrators (kepler_timestep, odeint_super_timestep, gravfac,
   gravfac2, grav_accel_jerk, eccentric_anomaly) are defined inline in
   gravity/binary_functions.h so they are callable from device code; include that
   header to use them. No prototypes here — a declaration visible without the
   definition would make the compiler emit an external device call that has no
   device-side symbol to resolve against. */

/* Kokkos/GPU lifecycle and sync functions (defined in cooling/cooling.cc).
   Declared unconditionally — the call sites in main.cc/begrun.cc/run.cc are
   retired; these sync functions are always compiled
   offload is active.  Declarations are harmless without definitions. */
void gizmo_kokkos_initialize(int argc, char *argv[]);
void gizmo_kokkos_finalize(void);
void gizmo_kokkos_fence(void);   /* best-effort device drain for normal (non-fatal) sync points */
int  gizmo_gpu_device_memory(size_t *free_bytes, size_t *total_bytes);   /* advisory free/total device memory; 0 = unknown */
void gizmo_gpu_sync_all(void);
#ifdef SUBFIND_HBT /* structure/hbt/hbt_subfind.cc: where SUBFIND_HBT enters begrun, init, run, read_ic and fof */
void hbt_check_parameters(void);
void hbt_restart_parameters(double time_between_catalogues);
void hbt_index_drop_later_than(double now);
void hbt_index_start(void);
void hbt_snapshot_softening(int stage);
void hbt_run_cadence(void);
void hbt_fof_check_keys(void);
void hbt_fof_members_begin(void);
void hbt_fof_member(int p, long long grnr);
void hbt_fof_subfind(int num, void *groups, int ngroups);
int hbt_next_catalogue_only_number(double scheduled);
#endif
#ifdef OUTPUT_MASS_METAL_ENERGY_LEDGER /* system/ledger.cc. Rows X(id, name in ledger.txt, code unit -> output unit, state): state rows are sums over the particles at output, the others cumulative bookings */
#ifdef METALS
#define LEDGER_ROWS_METALS(X) X(LEDGER_MZ_GAS, "MZ_gas_Msun", UNIT_MASS_IN_SOLAR, 1) X(LEDGER_MZ_STARS, "MZ_stars_Msun", UNIT_MASS_IN_SOLAR, 1)
#else
#define LEDGER_ROWS_METALS(X)
#endif
#ifdef EVALPOTENTIAL
#define LEDGER_ROWS_POTENTIAL(X) X(LEDGER_E_POT, "E_pot_erg", UNIT_ENERGY_IN_CGS, 1)
#else
#define LEDGER_ROWS_POTENTIAL(X)
#endif
#if defined(OUTPUT_ENERGY_STEP_TRACE) && defined(COOLING) /* energy added by the cooling call, less the hydro work it applies (cooling.cc) */
#define LEDGER_ROWS_COOLING(X) X(LEDGER_E_COOL, "E_cool_erg", UNIT_ENERGY_IN_CGS, 0)
#else
#define LEDGER_ROWS_COOLING(X)
#endif
#define LEDGER_ROWS(X) X(LEDGER_M_GAS, "M_gas_Msun", UNIT_MASS_IN_SOLAR, 1) X(LEDGER_M_STARS, "M_stars_Msun", UNIT_MASS_IN_SOLAR, 1) X(LEDGER_M_OTHER, "M_other_Msun", UNIT_MASS_IN_SOLAR, 1) LEDGER_ROWS_METALS(X) \
    X(LEDGER_E_KIN, "E_kin_erg", UNIT_ENERGY_IN_CGS, 1) X(LEDGER_E_KIN_NONGAS, "E_kin_nongas_erg", UNIT_ENERGY_IN_CGS, 1) X(LEDGER_E_TH, "E_th_erg", UNIT_ENERGY_IN_CGS, 1) LEDGER_ROWS_POTENTIAL(X) \
    LEDGER_ROWS_COOLING(X)
#define LEDGER_ROW_ENUM(id, name, unit, state) id,
enum ledger_rows {LEDGER_ROWS(LEDGER_ROW_ENUM) LEDGER_NROWS};
void ledger_init(void);
void ledger_add(int row, double x, MyIDType id);
void ledger_output(void);
unsigned long long ledger_restart_io(void (*io)(void *, size_t, int), int modus);
#ifdef OUTPUT_ENERGY_STEP_TRACE
int ledger_collect(double *val);
void energy_step_trace(void);
#endif
#endif
#ifdef KETJU_REGULARIZATION
#include "../gravity/ketju/ketju_proto.h"
#endif
