/* timestep_functions.h — Canonical KOKKOS_INLINE_FUNCTION implementations of
 * timestep utility functions.  Single source of truth for both CPU and GPU.
 *
 * timestep_dilation_factor returns the dilation factor frozen for this particle when its
 * timestep was assigned (core/timestep.cc, get_timestep), so a step's physical landing time
 * cannot mutate while it is being taken.  Identical on CPU and GPU.  The live evaluations,
 * for timestep assignment and for tree nodes, are host-only and live in core/timestep.cc.
 *
 * Include order: after allvars.h, proto.h. */
#ifndef GIZMO_TIMESTEP_FUNCTIONS_H
#define GIZMO_TIMESTEP_FUNCTIONS_H
#include "../declarations/gpu_rng.h"   /* the near-wall offset of a reflected particle */

#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif
#if (SINGLE_STAR_TIMESTEPPING > 0)
#include "../gravity/binary_functions.h"   /* binary_relative_speed_bound, for the motion bound below */
#endif

KOKKOS_INLINE_FUNCTION
double timestep_dilation_factor(int i, const struct particle_data *pp)
{
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    if(i < 0) {return 1;}
    return pp[i].TimestepDilationFactor;
#else
    (void)i; (void)pp; return 1;
#endif
}

/* How fast a drift can change this particle's kernel length, per unit of UNDILATED time: its Particle_DivVel
   times its timestep dilation factor, since a drift grows the length over the particle's own dilated interval
   (drift_particle_impl).  A node's divVmax is the largest of these among its members, so growth over the
   node's undilated interval bounds every member without counting a heavily dilated member's divergence over
   time it never drifts through. */
KOKKOS_INLINE_FUNCTION
double particle_radius_growth_rate(int i, const struct particle_data *pp)
{
    return (double)pp[i].Particle_DivVel * timestep_dilation_factor(i, pp);
}

KOKKOS_INLINE_FUNCTION
double unit_integertime_in_physical(int i, struct particle_data *pp)
{
    return (All.Timebase_interval / All.cf_hubble_a) * timestep_dilation_factor(i, pp);
}

KOKKOS_INLINE_FUNCTION
double get_physical_timestep_from_timebin(int bin, int i, struct particle_data *pp)
{
    return GET_INTEGERTIME_FROM_TIMEBIN(bin) * unit_integertime_in_physical(i, pp);
}

KOKKOS_INLINE_FUNCTION
double get_particle_timestep_in_physical(int i, struct particle_data *pp)
{
    return pp[i].integertime_step() * unit_integertime_in_physical(i, pp);
}

/* --- live dilation factors -------------------------------------------------
 * The two nuclear-zoom helpers were file-scope statics in core/timestep.cc and read
 * nothing but All; the node factor below reads All and the node array passed to it.
 * They live here because the node dilation factor is needed wherever a drift factor
 * is, on host and device alike. core/timestep.cc provides their externally-visible
 * host symbols through its non-inline re-include of this header. */

#if defined(USE_TIMESTEP_DILATION_FOR_ZOOMS) && defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
/* smallest physical distance from pos to any of the refinement centers */
KOKKOS_INLINE_FUNCTION
double distance_to_nearest_refinement_center(Vec3<double> pos)
{
    double rmin = MAX_REAL_NUMBER;
    for(int j = 0; j < SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM; j++)
    {
        Vec3<double> p0 = All.SpecialParticle_Position_ForRefinement[j];
        Vec3<double> dp = All.cf_atime * (pos - p0);
        double r = dp.norm(); if(r < rmin) {rmin = r;}
    }
    return rmin;
}

/* dilation amplitude a >= 1 at distance r from the refinement center: unity far away, saturating
   at amax on approach */
KOKKOS_INLINE_FUNCTION
double nuclear_zoom_dilation_amplitude(double r)
{
    double fac_amax = 100.;
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 3)
    fac_amax = 1.e6;
#endif
#endif
    double amax = fac_amax;
    double r_amax = fac_amax * All.ForceSoftening[3]; // modify as needed
    if(r < 1.e-10 || isnan(r) || isfinite(r)==0) {r = 1.e-10;}
    /* The exponent is one. ROCm's general pow(x, 1.0) can round away from x. */
    return 1. + 1. / (1./amax + r / r_amax);
}
#endif


/* live dilation factor at the center of mass of tree node 'no', for drifting the node itself. Nodes
   carry no particle type, so the stars-only restriction is particle-only and does not apply here.

   Nodes also carry no sink distance or per-star local frame: Min_Distance_to_Sink and
   STELLAR_DILATION_LOCAL_FRAME are per-particle results of the gravity walk, so under
   SPECIAL_POINT_WEIGHTED_MOTION or STELLAR_DILATION_LOCAL_FRAME (without the nuclear-zoom term,
   which does work for nodes) tree nodes drift undilated while dilated Type-4 stars drift at their
   local-frame velocity. */
KOKKOS_INLINE_FUNCTION
double node_timestep_dilation_factor_at(const Vec3<double> &pos_node)
{
#if !defined(USE_TIMESTEP_DILATION_FOR_ZOOMS) || defined(DILATION_FOR_STELLAR_KINEMATICS_ONLY)
    (void)pos_node; return 1;
#else

    if(All.Time <= All.TimeBegin) {return 1;}

    double a = 1;

#if defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
    a = nuclear_zoom_dilation_amplitude(distance_to_nearest_refinement_center(pos_node));
#else
    (void)pos_node;
#endif

    return 1. / a;
#endif
}

/* The same, at the node's centre of mass as the tree array holds it.  A walk reading its own
   copy of a node evaluates node_timestep_dilation_factor_at on that copy's centre instead. */
KOKKOS_INLINE_FUNCTION
double return_node_timestep_dilation_factor_P(int no, const struct NODE *nodes)
{
#if !defined(USE_TIMESTEP_DILATION_FOR_ZOOMS) || defined(DILATION_FOR_STELLAR_KINEMATICS_ONLY)
    (void)no; (void)nodes; return 1;
#else
    if(no < 0) {return 1;}
    Vec3<double> pos_node = {};
#if defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
    pos_node = nodes[no].u.d.s;
#else
    (void)nodes;
#endif
    return node_timestep_dilation_factor_at(pos_node);
#endif
}


/* --- drift and gravitational-kick time factors -----------------------------
 * A drift or kick factor is the time integral over the step, times the particle's
 * or node's timestep dilation. For a non-cosmological run the integral is just
 * the elapsed code time; for a cosmological one it is a lookup in the tables
 * built once by init_drift_table(), which is called only when
 * ComovingIntegrationOn is set -- so on a non-cosmological run the tables are
 * never filled and the pointers below are null.
 *
 * The view carries whatever a caller needs to evaluate a factor without reaching
 * a global: on the host it is filled from the tables themselves, in device code
 * from their shared-memory mirror. */
struct DriftKickTableView
{
    const double *drift;        /*!< DriftTable, or null on a non-cosmological run */
    const double *gravkick;     /*!< GravKickTable, or null on a non-cosmological run */
    double logTimeBegin;        /*!< log of the scale factor the tables start at */
    double logTimeMax;          /*!< log of the scale factor they end at */
    double timebase_interval;   /*!< code time per unit of integer time */
    int comoving;               /*!< nonzero if the tables are live and must be used */
};

/* Assembles a view. Both the host entry points and the device-side mirror build
   their view here, so the meaning of each field is fixed in one place. */
KOKKOS_INLINE_FUNCTION
struct DriftKickTableView drift_kick_table_view(const double *drift, const double *gravkick,
                                                double logTimeBegin, double logTimeMax,
                                                double timebase_interval, int comoving)
{
    struct DriftKickTableView view;
    view.drift = comoving ? drift : NULL;          /* never read when not comoving, and never built */
    view.gravkick = comoving ? gravkick : NULL;
    view.logTimeBegin = logTimeBegin;
    view.logTimeMax = logTimeMax;
    view.timebase_interval = timebase_interval;
    view.comoving = comoving;
    return view;
}

/* The host view, built from the live tables. Host code that needs a factor for an
   arbitrary interval goes through here rather than naming the four globals again. */
static inline struct DriftKickTableView drift_kick_table_view_host(void)
{
    return drift_kick_table_view(DriftTable, GravKickTable, DriftTable_logTimeBegin,
                                 DriftTable_logTimeMax, All.Timebase_interval, All.ComovingIntegrationOn);
}

/* The one interpolator. Returns the time integral over [time0, time1] with no
   dilation applied; callers multiply in the factor for the particle or node
   they are drifting. table[k] is the cumulative integral at u = k + 1.
   Only the first interval starts at the implicit zero; the second must
   interpolate between table[0] and table[1] to stay continuous. */
KOKKOS_INLINE_FUNCTION
double drift_kick_table_factor(const double *table, integertime time0, integertime time1,
                               const struct DriftKickTableView *view)
{
    if(!view->comoving) {return (time1 - time0) * view->timebase_interval;}

    double logTimeBegin = view->logTimeBegin, logTimeMax = view->logTimeMax;
    double a1 = logTimeBegin + time0 * view->timebase_interval;
    double a2 = logTimeBegin + time1 * view->timebase_interval;
    double u1, u2, df1, df2; int i1, i2;

    if(logTimeMax > logTimeBegin)
        u1 = (a1 - logTimeBegin) / (logTimeMax - logTimeBegin) * DRIFT_TABLE_LENGTH;
    else
        u1 = 0;
    i1 = (int) u1;
    if(i1 >= DRIFT_TABLE_LENGTH)
        i1 = DRIFT_TABLE_LENGTH - 1;

    if(i1 <= 0)
        df1 = u1 * table[0];
    else
        df1 = table[i1 - 1] + (table[i1] - table[i1 - 1]) * (u1 - i1);

    if(logTimeMax > logTimeBegin)
        u2 = (a2 - logTimeBegin) / (logTimeMax - logTimeBegin) * DRIFT_TABLE_LENGTH;
    else
        u2 = 0;
    i2 = (int) u2;
    if(i2 >= DRIFT_TABLE_LENGTH)
        i2 = DRIFT_TABLE_LENGTH - 1;

    if(i2 <= 0)
        df2 = u2 * table[0];
    else
        df2 = table[i2 - 1] + (table[i2] - table[i2 - 1]) * (u2 - i2);

    return df2 - df1;
}

/*! Cosmological prefactor for a drift step between time0 and time1, dilated by
 *  'dilation'. The value returned is \f[ \int_{a_0}^{a_1} \frac{{\rm d}a}{H(a)} \f]
 */
KOKKOS_INLINE_FUNCTION
double get_drift_factor_impl(integertime time0, integertime time1, double dilation,
                             const struct DriftKickTableView *view)
{
    return drift_kick_table_factor(view->drift, time0, time1, view) * dilation;
}

KOKKOS_INLINE_FUNCTION
double get_gravkick_factor_impl(integertime time0, integertime time1, double dilation,
                                const struct DriftKickTableView *view)
{
    return drift_kick_table_factor(view->gravkick, time0, time1, view) * dilation;
}

/* The two intervals a tree node moves over between time0 and time1: its centres on its own
   (dilated) clock, and its length widened on the undilated clock, because vmax already carries each
   member's own dilation.  One home for both on the device: the full sweep, the claimed-subset drift
   and the gravity walk's read-only prediction.  The host lazy drift (force_drift_node) computes the
   same two factors itself, through the host tables. */
KOKKOS_INLINE_FUNCTION
void node_motion_intervals(integertime time0, integertime time1, double dilation,
                           const struct DriftKickTableView *view, double &dt_drift, double &dt_widen)
{
    dt_drift = get_drift_factor_impl(time0, time1, dilation, view);
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    dt_widen = get_drift_factor_impl(time0, time1, 1.0, view);
#else
    dt_widen = dt_drift;
#endif
}

/* --- Widening a spatial bound for the motion of what it holds ----------------
 * A node or tile records the box its members occupied when it was written, at
 * time t_ref, and the largest speed any of them can have (vmax, from
 * particle_motion_speed_bound, which already carries each member's own
 * dilation).  By `now` a member can have travelled vmax * dt on the UNDILATED
 * clock, so the box LENGTH grows by twice that -- the same rule
 * force_drift_node applies eagerly to a tree node.  Every reader of such a
 * bound widens through this one function, so a tree node opened on the device,
 * a tile opened by the BVH walk, and a node advanced on the host cannot disagree
 * about how far a box may have moved.
 *
 * Returns the growth of the LENGTH (a halfwidth grows by half of it).  Zero
 * when t_ref is not before `now`, so a fresh bound is read as written. */
KOKKOS_INLINE_FUNCTION
double motion_bound_widening(double vmax, integertime t_ref, integertime ti_now,
                             const struct DriftKickTableView *view)
{
    if(!(t_ref >= 0 && t_ref < ti_now)) {return 0.0;}   /* zero is a valid timestamp: >= 0, not > 0 */
    return TREE_NODE_WIDENING_DELTA(vmax, get_drift_factor_impl(t_ref, ti_now, 1.0, view));
}

/* A non-finite or absurd widening is a defect in the bound, never a large
 * number: falling back to the unwidened box would under-include silently, so
 * every reader tests the value and reports rather than narrows.  NaN fails
 * every comparison, hence the explicit form rather than a range check alone. */
KOKKOS_INLINE_FUNCTION
int motion_bound_widening_is_valid(double dl)
{
    return (dl >= 0.0) && (dl < 1.0e30);
}

/* The kernel radius a drift predicts follows the local compression: over an interval in
 * which the volume changes by exp(DivVel*dt), the radius changes by the NUMDIMS-th root of
 * that.  The exponent is capped so a prediction cannot move far from the last solved value.
 * The cap applies to ONE drift: a bound spanning several (a tree node's) grows by
 * aggregate_radius_bound below instead. */
static constexpr double KERNEL_RADIUS_DRIFT_MAX_LOG_CHANGE = 0.3;

/* The relative margin a bound on drifted kernel radii (aggregate_radius_bound) is rounded outward by.  Measured with the
 * code's own drift arithmetic: a radius drifted in 10^4..10^5 steps exceeds the single-factor bound by at most ~8e-14
 * (growing as the square root of the number of drifts); host and device exp add a few units in the last place per drift.
 * The margin covers those with a wide factor and costs nothing measurable in a search radius.  It is an engineering
 * margin for any realistic number of drifts between two tree builds, not a proof for an unlimited number. */
static constexpr double KERNEL_RADIUS_BOUND_ROUNDING_MARGIN = 1.0e-12;

/* The capped change in log-volume over the drift; the predicted density moves by its inverse. */
KOKKOS_INLINE_FUNCTION
double kernel_radius_drift_log_change(double divv_times_dt)
{
    if(divv_times_dt > +KERNEL_RADIUS_DRIFT_MAX_LOG_CHANGE) {return +KERNEL_RADIUS_DRIFT_MAX_LOG_CHANGE;}
    if(divv_times_dt < -KERNEL_RADIUS_DRIFT_MAX_LOG_CHANGE) {return -KERNEL_RADIUS_DRIFT_MAX_LOG_CHANGE;}
    return divv_times_dt;
}

/* The factor a radius (or a bound on radii) is multiplied by over the drift. */
KOKKOS_INLINE_FUNCTION
double kernel_radius_drift_factor(double divv_times_dt)
{
    return exp(kernel_radius_drift_log_change(divv_times_dt) / ((double)NUMDIMS));
}

/* Whether x is a finite number no smaller than zero.  A bit test, since fast-math may fold the usual ones. */
KOKKOS_INLINE_FUNCTION
int radius_bound_input_is_valid(double x)
{
    union {double d; unsigned long long u;} bits; bits.d = x;
    if(((bits.u >> 52) & 0x7ffULL) == 0x7ffULL) {return 0;}   /* Inf or NaN */
    return (x >= 0.0) ? 1 : 0;
}

/* A bound on the kernel radii of members that may each have drifted SEVERAL times over an interval dt
 * (undilated) in which none had a divergence above divvmax.  Each drift caps its own log change
 * (kernel_radius_drift_log_change), so their product can exceed one capped factor over the whole interval;
 * a bound spanning several drifts therefore grows by exp(divvmax*dt/NUMDIMS) uncapped.  No drift takes a
 * kernel radius past max_kernel_radius and softenings do not drift, so the bound never needs to pass
 * max(bound, max_kernel_radius) -- that ceiling keeps it finite whatever the interval.  Below the per-drift
 * cap the arithmetic is the per-drift rule's.  Returns the grown bound; *invalid is set when an input is not
 * a finite non-negative number, which the caller must report, and the larger of the bound and the ceiling
 * is returned, of whichever of the two are valid.
 * A grown bound is rounded outward by KERNEL_RADIUS_BOUND_ROUNDING_MARGIN: a member's radius is the product of
 * one rounded factor per drift, and the bound's one factor over the same interval can come out a few units in
 * the last place below it -- more over many drifts, and more again where the member and the node drift on
 * different backends (host and device exp differ).  The ceiling is exact (no drift passes it) and is not padded. */
KOKKOS_INLINE_FUNCTION
double aggregate_radius_bound(double bound, double divvmax, double dt, double max_kernel_radius, int *invalid)
{
    if(!radius_bound_input_is_valid(bound) || !radius_bound_input_is_valid(divvmax) || !radius_bound_input_is_valid(dt)
       || !radius_bound_input_is_valid(max_kernel_radius))
    {
        *invalid = 1;
        const double c = radius_bound_input_is_valid(max_kernel_radius) ? max_kernel_radius : 0.0;
        return (radius_bound_input_is_valid(bound) && bound > c) ? bound : c;
    }
    if(bound <= 0.0) {return bound;}
    const double ceiling = (bound > max_kernel_radius) ? bound : max_kernel_radius;
    const double x = divvmax * dt;
    if(x <= 0.0) {return bound;}   /* no member grew: every factor was exactly one */
    /* above the per-drift cap a large interval can overflow the product, so the ceiling is tested on logs first */
    if(x > KERNEL_RADIUS_DRIFT_MAX_LOG_CHANGE && x >= (log(ceiling) - log(bound)) * ((double)NUMDIMS)) {return ceiling;}
    /* below the cap this is the per-drift factor kernel_radius_drift_factor(x) exactly; above it, uncapped */
    const double grown = bound * exp(x / ((double)NUMDIMS)) * (1.0 + KERNEL_RADIUS_BOUND_ROUNDING_MARGIN);
    return (grown < ceiling) ? grown : ceiling;
}

/* The most one drift can grow a kernel radius by (before the radius floors are applied). */
KOKKOS_INLINE_FUNCTION
double kernel_radius_drift_max_growth_factor(void)
{
    return exp(KERNEL_RADIUS_DRIFT_MAX_LOG_CHANGE / ((double)NUMDIMS));
}


/* --- 4th-order Hermite integration -----------------------------------------
 * Which particles the Hermite integrator advances, and how a source that is not
 * itself being advanced this step is evaluated by a force walk.
 *
 * These live here rather than beside the Hermite kick routines in core/kicks.cc
 * because both gravity walks -- the host walk in gravity/forcetree.cc and the
 * device walk in gravity/gpu_gravtree.cc -- need them per interaction, and they
 * are built on the drift/kick primitives above. A cross-translation-unit call
 * per (target, source) pair costs about 16% of the walk, so the definitions are
 * inline and the walks include this header. */

#ifdef HERMITE_INTEGRATION

/*! Is particle i one the Hermite integrator advances? The bitmask says which
 *  types are eligible in principle; the tests after it drop particles whose
 *  state the scheme cannot use, either because another integrator owns their
 *  dynamics or because their history is too short or too disturbed to
 *  extrapolate from. */
KOKKOS_INLINE_FUNCTION
int eligible_for_hermite(int i, struct particle_data *pp)
{
    if(!(HERMITE_INTEGRATION & (1 << pp[i].Type))) {return 0;} // hermite flag said to not include these types
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    const volatile int is_rad_packet = CBE_INTEGRATOR_RAD_DOES_TYPE(pp[i].Type);
    if(is_rad_packet) {return 0;}
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH)
    if(CBE_INTEGRATOR_MASSIVE_DOES_TYPE(pp[i].Type)) {return 0;} // CBE moment particles: not compatible with Hermite
#elif defined(DM_FUZZY)
    if(pp[i].Type==1) {return 0;} // fuzzy-DM: not compatible with Hermite
#endif
#if defined(GRAIN_FLUID)
    if((1 << pp[i].Type) & (GRAIN_PTYPES)) {return 0;} // not compatible with these flags for these types
#endif
#if defined(GALSF) /* the formation time only exists, and new particles are only spawned, with GALSF */
    double t_form = pp[i].StellarAge;
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
    if(pp[i].Type == 5) {t_form = pp[i].ProtoStellarAge;} /* formation time, not the start of the current protostellar stage */
#endif
    if(t_form >= DMAX(All.Time - 2*(get_particle_timestep_in_physical(i, pp)*All.cf_hubble_a), 0)) {return 0;} // if we were literally born yesterday then let things settle down a bit with the less-accurate, but more-robust regular integration
#endif
    /* An accreting sink stays Hermite-integrated: a per-particle fallback would put the two members of a pair on different
       schemes whenever only one of them accretes, and the force between them would no longer be reciprocal. The accretion
       jump is carried into the Hermite step's starting state instead (sink_final_operations). */
#if (SINGLE_STAR_TIMESTEPPING > 0)
    if(pp[i].SuperTimestepFlag >= 2) {return 0;}
#endif
    return 1;
}

/*! The per-pass state a gravity walk needs to evaluate Hermite sources, snapshotted
 *  once by the caller. HermiteOnlyFlag and TimeBinActive[] are host globals, and the
 *  active bins are carried as a bitmask so the whole thing is a few words that can be
 *  passed by value into a device kernel: no allocation and no per-particle array. */
struct HermiteWalkState
{
    integertime    ti_current;        /* All.Ti_Current at the walk */
    unsigned long long active_bins;   /* bit b set iff TimeBinActive[b] (TIMEBINS is 60) */
    int            hermite_only;      /* HermiteOnlyFlag: 0 on an ordinary leapfrog pass, 1 predictor, 2 corrector */
};

static_assert(TIMEBINS <= 64, "HermiteWalkState carries the active timebins as a 64-bit mask");

/*! The pass state the gravity walks read, refreshed once per gravity pass in gravity_tree().
 *  Host globals: the walks consume them on the host, and the device walk is handed a copy. */
extern struct HermiteWalkState   HermiteWalk;
extern struct DriftKickTableView HermiteWalkTables;   /*!< assembled only while HermiteOnlyFlag is set */

#ifdef HERMITE_FOREIGN_SOURCE_TABLE
/*! Owner-side source state of one Hermite-type particle for a Hermite pass.
 *
 *  A foreign leaf in the imported tree is a moment snapshot taken at the last tree build, so in a
 *  Hermite pass it stands where the leapfrog left it with the leapfrog velocity, not where the
 *  owner's Hermite predictor/corrector has put it, and it has no Old* state to re-predict from.
 *  Each Hermite pass every rank therefore publishes, for its own Hermite-type particles, the state a
 *  LOCAL walk would read (live state, or the Old* prediction for an inactive eligible source), and
 *  the walks substitute it for a foreign leaf's position and velocity, looked up by particle ID.
 *  Sorted by ID; SharedSpace, so the device walk reads it directly. */
struct hermite_ghost_entry {
    MyIDType id;
    Vec3<double> pos, vel;
};
extern struct hermite_ghost_entry *HermiteGhostTab;   /*!< non-NULL only inside a Hermite-pass gravity_tree() */
extern int NHermiteGhost;

KOKKOS_INLINE_FUNCTION int hermite_ghost_lookup(const struct hermite_ghost_entry *tab, int n, MyIDType id)
{
    int lo = 0, hi = n - 1;
    while(lo <= hi)
    {
        const int mid = lo + ((hi - lo) >> 1);
        if(tab[mid].id == id) {return mid;}
        if(tab[mid].id < id) {lo = mid + 1;} else {hi = mid - 1;}
    }
    return -1;
}
#endif

/*! Take the snapshot. Host only: it reads the host globals the walks cannot see from
 *  device code, which is the whole reason the snapshot exists. */
static inline struct HermiteWalkState hermite_walk_state_snapshot(void)
{
    struct HermiteWalkState hw;
    hw.ti_current = All.Ti_Current;
    hw.hermite_only = HermiteOnlyFlag;
    hw.active_bins = 0;
    for(int bin = 0; bin < TIMEBINS; bin++) {if(TimeBinActive[bin]) {hw.active_bins |= (1ULL << bin);}}
    return hw;
}

/*! Does source 'no' have to be re-predicted before it contributes a force?
 *
 *  Only on a Hermite pass, and only for a source the Hermite integrator owns that is
 *  NOT being advanced this step. Such a source sits at its leapfrog-drifted position
 *  and carries a whole-step-kicked velocity, both wrong at second order in the middle
 *  of its step, which caps the accuracy of the fourth-order corrector reading it.
 *
 *  A source that IS being advanced keeps its live state. On the predictor pass that
 *  state is already synchronous, and its Old* fields cannot be used anyway because
 *  find_timesteps has moved Ti_begstep up to the present, so the interval below would
 *  be empty and would return the start of its previous step. On the corrector pass
 *  do_hermite_prediction has already written the predicted state into Pos and Vel.
 *
 *  The prediction is used only inside the source's own step: the Old* polynomial
 *  describes the source over that step, and evaluated beyond it, it is an
 *  extrapolation that can carry the source a multiple of a close pair's separation
 *  along the orbit. Outside the step the leapfrog-drifted state is used instead.
 *
 *  The type test comes first because it is a mask compare, while the full predicate
 *  below it reads several fields and computes a timestep; the step-span test is two
 *  integer compares and goes ahead of it for the same reason. */
KOKKOS_INLINE_FUNCTION
int hermite_source_needs_prediction(int no, struct particle_data *pp, struct HermiteWalkState hw)
{
    if(!hw.hermite_only) {return 0;}
    if(!(HERMITE_INTEGRATION & (1 << pp[no].Type))) {return 0;}
    if(hw.active_bins & (1ULL << pp[no].TimeBin)) {return 0;}
    if(hw.ti_current < pp[no].Ti_begstep) {return 0;}
    if(hw.ti_current - pp[no].Ti_begstep > pp[no].integertime_step()) {return 0;}
    return eligible_for_hermite(no, pp);
}

/*! Position and velocity of source 'no' at the present time, extrapolated from the state
 *  it held at the start of its own step with the same third-order formula
 *  do_hermite_prediction applies to the particles being advanced. Nothing is written
 *  back: the predicted state exists only for the force evaluation asking for it. */
KOKKOS_INLINE_FUNCTION
void hermite_predict_source_state(int no, struct particle_data *pp, struct HermiteWalkState hw,
                                  const struct DriftKickTableView *tables,
                                  Vec3<double> &pos_pred, Vec3<double> &vel_pred)
{
    double dt_grav = get_gravkick_factor_impl(pp[no].Ti_begstep, hw.ti_current,
                                              timestep_dilation_factor(no, pp), tables);
    pos_pred = pp[no].OldPos + (pp[no].OldVel + (pp[no].Hermite_OldAcc + pp[no].OldJerk * (dt_grav/3)) * (dt_grav/2)) * dt_grav;
    vel_pred = pp[no].OldVel + (pp[no].Hermite_OldAcc + pp[no].OldJerk * (dt_grav/2)) * dt_grav;
}

#endif /* HERMITE_INTEGRATION */

#if (SINGLE_STAR_TIMESTEPPING > 0)
/* A sink whose binary is integrated over its own super-timestep: it drifts with the binary's centre
   of mass, and its orbit about it is advanced separately. */
KOKKOS_INLINE_FUNCTION int is_super_timestepped_sink(int i, const struct particle_data *pp)
{
    return ((pp[i].Type == 5) && (pp[i].SuperTimestepFlag >= 2)) ? 1 : 0;
}
#endif

/* The velocity a particle's POSITION advances at: a finite-volume gas cell moves with its
   mesh-generating point, everything else with its own velocity, and nothing moves at all when the
   hydro is frozen.  This is the term the drift's position step (particle_position_step) applies, stated once so that the speed
   bound below and anything that predicts where a particle will be cannot disagree about which
   velocity moves it.  It is the BASE term only: the bound adds a super-timestepped sink's orbital
   motion and the dilation factor on top, because those do not enter a straight-line prediction.
   Curvilinear mesh motion (HYDRO_FIX_MESH_MOTION 2/3) turns this vector as the point moves; a
   predictor may treat it as linear, since that motion assumes a radius of curvature far larger
   than either the inter-particle spacing or the distance moved in a step. */
KOKKOS_INLINE_FUNCTION
Vec3<double> particle_drift_velocity(int i, const struct particle_data *pp, const struct gas_cell_data *cell)
{
#if defined(FREEZE_HYDRO)
    (void)i; (void)pp; (void)cell;
    return Vec3<double>{0, 0, 0};
#else
#if defined(HYDRO_MESHLESS_FINITE_VOLUME)
    if(pp[i].Type == 0) {return Vec3<double>{(double)cell[i].ParticleVel[0], (double)cell[i].ParticleVel[1], (double)cell[i].ParticleVel[2]};}
#else
    (void)cell;
#endif
    return Vec3<double>{(double)pp[i].Vel[0], (double)pp[i].Vel[1], (double)pp[i].Vel[2]};
#endif
}

/* The fastest a particle can move along any one coordinate axis, per unit of the UNDILATED drift
   interval.  A box measured when the particle was last drifted still contains it after it has
   grown by this speed times the interval since, which is what the gravity tree and the spatial
   index rely on to search among particles that have not been brought current.  Follows the
   drift's position step (particle_position_step) term by term -- the mesh velocity moves a finite-volume
   cell, a super-timestepped sink adds its orbital motion about the binary's centre of mass, and
   under dilation the drift covers only the dilated fraction of the interval while the nearest
   special particle's motion is added back over the rest -- so a change to how a particle moves
   belongs there and here together.  Reported per unit undilated interval so that one clock
   serves every box whatever dilation its members carry: the node's own drift may run on a
   dilated clock, but the widening that bounds its members must not. */
KOKKOS_INLINE_FUNCTION
double particle_motion_speed_bound(int i, const struct particle_data *pp, const struct gas_cell_data *cell)
{
    const Vec3<double> v_drift = particle_drift_velocity(i, pp, cell);
    double vx = v_drift[0], vy = v_drift[1], vz = v_drift[2];
    double ax = fabs(vx), ay = fabs(vy), az = fabs(vz);
    double bound = ax; if(ay > bound) {bound = ay;} if(az > bound) {bound = az;}
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) && ((HYDRO_FIX_MESH_MOTION == 2) || (HYDRO_FIX_MESH_MOTION == 3))
    /* The curvilinear mesh motion (advect_mesh_point_P) advances the radius by |v_r| dt and turns
       the point through a chord no longer than |v_t| dt; the two are not orthogonal, so the step is
       within (|v_r| + |v_t|) dt <= sqrt(2) |v| dt along every axis. */
    if(pp[i].Type == 0) {bound = 1.4142135623730951 * sqrt(vx*vx + vy*vy + vz*vz);}
#endif
#if (SINGLE_STAR_TIMESTEPPING > 0) && !defined(FREEZE_HYDRO)
    if(is_super_timestepped_sink(i, pp))
    {
        /* The binary's centre of mass drifts at its own velocity, and the sink moves about it by
           its companion's mass share of the relative motion, whose speed can only rise as far as
           the softened two-body problem allows (binary_relative_speed_bound).  The instantaneous
           relative speed would not do: the box may be left ungrown across a close passage. */
        const double Mtot = pp[i].Mass + pp[i].comp_Mass, share = pp[i].comp_Mass / Mtot;
        double cx = fabs(vx + (double)pp[i].comp_dv[0] * share), cy = fabs(vy + (double)pp[i].comp_dv[1] * share), cz = fabs(vz + (double)pp[i].comp_dv[2] * share);
        bound = cx; if(cy > bound) {bound = cy;} if(cz > bound) {bound = cz;}
        bound += share * binary_relative_speed_bound(i, pp);
    }
#endif
    const double dilation = timestep_dilation_factor(i, pp);   /* 1 unless zoom dilation is active */
    bound *= dilation;
#ifdef DILATION_FOR_STELLAR_KINEMATICS_ONLY
    if(dilation < 1.)
    {
        double ux = fabs((double)pp[i].vel_of_nearest_special[0]), uy = fabs((double)pp[i].vel_of_nearest_special[1]), uz = fabs((double)pp[i].vel_of_nearest_special[2]);
        double u = ux; if(uy > u) {u = uy;} if(uz > u) {u = uz;}
        bound += (1. - dilation) * u;
    }
#endif
    return bound;
}

/* Where particle i will be once drifted to ti_now, for a search that reads particles which may not
   have been.  Returns the centre of that position and a half-width around it, per axis:
     CURRENT   -- drifted to ti_now already: the centre is its position, the half-width zero.
     BOUNDED   -- behind: the centre is where the drift will put it and the half-width how far it
                  can be from there, including MOTION_ENVELOPE_ROUNDING.
     UNBOUNDED -- a clock that is negative or ahead of ti_now, a result that is not finite, or a
                  centre past a special boundary the drift would move it back across: a search
                  must keep it as a candidate and leave the drift to handle or reject that state,
                  never narrow around it.
   Over a drift a particle moves in a straight line at the level the code treats it: its own velocity
   (the mesh velocity for a finite-volume cell), a super-timestepped sink's binary centre of mass,
   and under dilation the nearest special particle's motion over the undilated remainder.  These are
   the terms of the drift's position step (particle_position_step), computed by the same helpers, so an
   ordinary particle's centre is exactly where the drift puts it and a search testing it needs no
   allowance beyond rounding -- in particular none for bulk motion, which a bound built from the
   particle's speed would charge to every particle of a moving flow.  What is left carries a residual:
   a sink's orbit about its binary's centre of mass, bounded by the softened two-body speed; and a
   curvilinear mesh cell, which advect_mesh_point_P turns along an arc.  That arc ends within
   r_new |exp(i theta) - 1 - i theta| <= 2 r_new theta = 2 v_t dt of the straight line (theta = v_t dt /
   r_new), and the branches that advance straight differ from it by nothing, so 2 |v| dt covers it. */
/* The straight-line parts of how a drift over dt_drift moves particle i, shared by the drift's position
   step (particle_position_step) and particle_motion_envelope so that the position a search predicts and the one the drift produces
   come from the same arithmetic.  The displacement of a particle moving with its own velocity (the
   mesh velocity for a finite-volume cell; a super-timestepped sink's binary uses its centre-of-mass
   velocity below): */
KOKKOS_INLINE_FUNCTION
Vec3<double> drift_straight_displacement(int i, const struct particle_data *pp, const struct gas_cell_data *cell, double dt_drift)
{
    return particle_drift_velocity(i, pp, cell) * dt_drift;
}

#if (SINGLE_STAR_TIMESTEPPING > 0)
/* A super-timestepped sink drifts with its binary's centre of mass; its orbit about it is added apart. */
KOKKOS_INLINE_FUNCTION
Vec3<double> super_timestepped_sink_com_velocity(int i, const struct particle_data *pp)
{
    return pp[i].Vel + pp[i].comp_dv * (pp[i].comp_Mass/(pp[i].Mass+pp[i].comp_Mass));
}
#endif

/* How a drift moves particle i, on the particle's own (possibly dilated) drift clock: the velocity its
   position advances at in a straight line, and the speed of whatever part of the motion is not one -- a
   super-timestepped sink's orbit about its binary's centre of mass, and a curvilinear mesh cell's turn
   (bounded by 2|v|, see particle_motion_envelope).  The drift's position terms are these, so the
   predicted position and the drifted one agree bit for bit. */
struct particle_straight_motion {
    Vec3<double> velocity;
    double residual_speed;
};

KOKKOS_INLINE_FUNCTION
struct particle_straight_motion particle_straight_line_motion(int i, const struct particle_data *pp, const struct gas_cell_data *cell)
{
    struct particle_straight_motion m;
    m.velocity = Vec3<double>{0, 0, 0};
    m.residual_speed = 0.0;
#if !defined(FREEZE_HYDRO)
#if (SINGLE_STAR_TIMESTEPPING > 0)
    if(is_super_timestepped_sink(i, pp))
    {
        m.velocity = super_timestepped_sink_com_velocity(i, pp);
        m.residual_speed = (pp[i].comp_Mass/(pp[i].Mass+pp[i].comp_Mass)) * binary_relative_speed_bound(i, pp);
        return m;
    }
#endif
    m.velocity = particle_drift_velocity(i, pp, cell);
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) && ((HYDRO_FIX_MESH_MOTION == 2) || (HYDRO_FIX_MESH_MOTION == 3))
    if(pp[i].Type == 0) {m.residual_speed = 2.0 * m.velocity.norm();}
#endif
#else
    (void)i; (void)pp; (void)cell;
#endif
    return m;
}

/* What every drift does to a position after moving it: zero the unused dimensions, and under dilation
   add back the nearest special particle's motion over the undilated remainder of the interval (dt_drift
   carries the dilation, so only the motion relative to the surroundings is dilated). */
KOKKOS_INLINE_FUNCTION
void drift_position_finish(int i, const struct particle_data *pp, double dt_drift, Vec3<MyDouble> &pos)
{
#if (NUMDIMS==1)
    pos[1] = pos[2] = 0;
#endif
#if (NUMDIMS==2)
    pos[2] = 0;
#endif
#if defined(DILATION_FOR_STELLAR_KINEMATICS_ONLY) && !defined(FREEZE_HYDRO)
    const double dilation = timestep_dilation_factor(i, pp); /* f = 1/a <= 1 */
    if(dilation < 1.) {pos += pp[i].vel_of_nearest_special * (dt_drift * (1./dilation - 1.));}
#else
    (void)i; (void)pp; (void)dt_drift;
#endif
}

/* Discovery tests a position the drift has not yet produced, possibly in different arithmetic from the
   drift and from the exact test that follows it (a device kernel may fuse a multiply and an add into one
   rounding where the host rounds twice).  Each of those few operations can move a coordinate by one
   rounding of the largest magnitude involved, so every half-width carries this many roundings of that
   scale -- outward only: it can add a candidate the exact test then rejects, never lose one. */
static constexpr double MOTION_ENVELOPE_ROUNDINGS = 16.0;

KOKKOS_INLINE_FUNCTION
double motion_envelope_rounding_floor(const double center[3], double scale)
{
    double m = fabs(scale);
    for(int k = 0; k < 3; k++) {if(fabs(center[k]) > m) {m = fabs(center[k]);}}
    return MOTION_ENVELOPE_ROUNDINGS * 2.220446049250313e-16 * m;   /* DBL_EPSILON */
}

/* The allowance a leaf test adds to a half-width for its own comparison: the separation of the query
   from the particle and its comparison with the reach are rounded at the scale of all three, which the
   exact test that decides the pair may do differently (on another device, or in another form). */
KOKKOS_INLINE_FUNCTION
double motion_envelope_test_slack(const double center[3], const double query[3], double reach)
{
    double m = fabs(reach);
    for(int k = 0; k < 3; k++) {if(fabs(query[k]) > m) {m = fabs(query[k]);}}
    return motion_envelope_rounding_floor(center, m);
}

enum particle_motion_bound_state {
    PARTICLE_MOTION_CURRENT   = 0,
    PARTICLE_MOTION_BOUNDED   = 1,
    PARTICLE_MOTION_UNBOUNDED = 2
};

/* Whether particle i is already at ti_now, so its stored position is where it is: the one definition of a
   current particle for the motion envelope and the searches that skip it. */
KOKKOS_INLINE_FUNCTION
int particle_is_current(int i, const struct particle_data *pp, integertime ti_now) {return pp[i].Ti_current == ti_now;}

KOKKOS_INLINE_FUNCTION
int particle_motion_envelope(int i, const struct particle_data *pp, const struct gas_cell_data *cell,
                             integertime ti_now, const struct DriftKickTableView *view,
                             double center[3], double *half_width)
{
    center[0] = (double)pp[i].Pos[0]; center[1] = (double)pp[i].Pos[1]; center[2] = (double)pp[i].Pos[2];
    *half_width = 0.0;
    if(particle_is_current(i, pp, ti_now)) {return PARTICLE_MOTION_CURRENT;}
    const integertime ti_i = pp[i].Ti_current;
    if(ti_i < 0 || ti_i > ti_now) {return PARTICLE_MOTION_UNBOUNDED;}
    const double dt_drift = get_drift_factor_impl(ti_i, ti_now, timestep_dilation_factor(i, pp), view);
    const Vec3<MyDouble> pos0 = pp[i].Pos;
    Vec3<MyDouble> pos = pos0;
    double residual = 0.0;
#if !defined(FREEZE_HYDRO)
    const struct particle_straight_motion motion = particle_straight_line_motion(i, pp, cell);
    pos += motion.velocity * dt_drift;
    residual = motion.residual_speed * fabs(dt_drift);
#endif
    drift_position_finish(i, pp, dt_drift, pos);
    for(int k = 0; k < 3; k++) {
        center[k] = (double)pos[k];
        if(!(center[k] - center[k] == 0.0)) {return PARTICLE_MOTION_UNBOUNDED;}   /* NaN or Inf, fast-math safe */
    }
    if(!(residual >= 0.0 && residual < 1.0e30)) {return PARTICLE_MOTION_UNBOUNDED;}
    double moved = 0.0;
    for(int k = 0; k < 3; k++) {const double d = fabs(center[k] - (double)pos0[k]); if(d > moved) {moved = d;}}
    const double width = residual + motion_envelope_rounding_floor(center, moved);
#if BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
    {   /* the sides the drift acts on: reflect or outflow, lower (code 0 or -1) and upper (0 or 1) */
        const double box_upper[3] = {boxSize_X, boxSize_Y, boxSize_Z};
        for(int k = 0; k < NUMDIMS; k++) {
            const int rf = special_boundary_condition_xyz_def_reflect[k], of = special_boundary_condition_xyz_def_outflow[k];
            const int lower = (rf == 0 || rf == -1 || of == 0 || of == -1), upper = (rf == 0 || rf == 1 || of == 0 || of == 1);
            if((lower && center[k] <= width) || (upper && center[k] >= box_upper[k] - width)) {return PARTICLE_MOTION_UNBOUNDED;}
        }
    }
#endif
    *half_width = width;
    return PARTICLE_MOTION_BOUNDED;
}

/* How far a drift carries particle i per unit of the UNDILATED drift interval, so that one clock serves
   every member of a spatial index whatever dilation each carries: over an undilated interval D the drift
   moves it by u D in a straight line, to within residual_speed D.  These are particle_straight_line_motion's
   terms put on the undilated clock -- the drift covers only the dilated fraction f of the interval, and
   under DILATION_FOR_STELLAR_KINEMATICS_ONLY adds back the nearest special particle's motion over the rest
   (drift_position_finish) -- so a position the drift produced at one time, moved by u D, is where the drift
   puts the particle a drift interval D later.  u changes only when the particle is kicked or its motion is
   written directly; a drift leaves it alone. */
KOKKOS_INLINE_FUNCTION
void particle_transport_velocity(int i, const struct particle_data *pp, const struct gas_cell_data *cell,
                                 double u[3], double *residual_speed)
{
    const double f = timestep_dilation_factor(i, pp);
    u[0] = u[1] = u[2] = 0.0;
    *residual_speed = 0.0;
#if !defined(FREEZE_HYDRO)
    const struct particle_straight_motion m = particle_straight_line_motion(i, pp, cell);
    for(int k = 0; k < 3; k++) {u[k] = f * m.velocity[k];}
    *residual_speed = f * m.residual_speed;
#else
    (void)cell;
#endif
#if defined(DILATION_FOR_STELLAR_KINEMATICS_ONLY) && !defined(FREEZE_HYDRO)
    if(f < 1.) {for(int k = 0; k < 3; k++) {u[k] += (1. - f) * (double)pp[i].vel_of_nearest_special[k];}}
#endif
#if (NUMDIMS == 1)
    u[1] = u[2] = 0.0;
#endif
#if (NUMDIMS == 2)
    u[2] = 0.0;
#endif
}


/* ==========================================================================================
 * Particle motion over a drift.  The drift (core/drift_particle_functions.h) and the read-only
 * prediction below run the same bodies; particle_motion_speed_bound above bounds this motion.
 * ========================================================================================== */
/* Where a particle's motion is read and written by the step bodies below: the mesh-point advection,
 * the special boundaries and the position step.  One body serves two
 * callers.  The drift's accessor, particle_motion_in_arrays, reaches into the particle's own arrays,
 * and its hooks carry out the step's writes to other fields (the predicted gas velocity, the momentum
 * ledger, the reflected fluxes, the cell mass).  A read-only prediction, particle_motion_prediction,
 * keeps its own copies of position, velocity, mass and mesh velocity, and its hooks do nothing, so it
 * writes nothing.  Every hook runs at the point in the body where the original write stood.  Fields a
 * step reads but never changes come from stored() in both. */
struct particle_motion_in_arrays {
    struct particle_data *pp; struct gas_cell_data *cell; int i;
    static constexpr int fewbody_mode = 1;   /* the binary's internal state is advanced and kept */
    KOKKOS_INLINE_FUNCTION struct particle_data *particles() const {return pp;}
    KOKKOS_INLINE_FUNCTION const struct particle_data &stored() const {return pp[i];}
    KOKKOS_INLINE_FUNCTION decltype(particle_data::Pos)  &pos()  const {return pp[i].Pos;}
    KOKKOS_INLINE_FUNCTION decltype(particle_data::Vel)  &vel()  const {return pp[i].Vel;}
    KOKKOS_INLINE_FUNCTION decltype(particle_data::Mass) &mass() const {return pp[i].Mass;}
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    KOKKOS_INLINE_FUNCTION decltype(gas_cell_data::ParticleVel) &mesh_vel() const {return cell[i].ParticleVel;}
#endif
#if (SINGLE_STAR_TIMESTEPPING > 0)
    KOKKOS_INLINE_FUNCTION void fewbody_use_com_acceleration() const {pp[i].GravAccel = pp[i].COM_GravAccel;}
#endif
    KOKKOS_INLINE_FUNCTION void velocity_reflected(int j) const {
        if(pp[i].Type==0) {cell[i].VelPred[j]=pp[i].Vel[j]; cell[i].HydroAccel[j]=0;}
#ifdef DILATION_FOR_STELLAR_KINEMATICS_ONLY
        if(pp[i].Type==4) {
            pp[i].vel_of_nearest_special[j]=-pp[i].vel_of_nearest_special[j];
#ifndef STELLAR_DILATION_LOCAL_FRAME
            pp[i].acc_of_nearest_special[j]=-pp[i].acc_of_nearest_special[j];
#endif
        }
#endif
    }
    KOKKOS_INLINE_FUNCTION void add_reflected_momentum(int j, double mass_for_dp, double vel_before) const {pp[i].dp[j]+=(pp[i].Vel[j]-vel_before)*mass_for_dp;}
    KOKKOS_INLINE_FUNCTION void zero_momentum() const {pp[i].dp[0]=pp[i].dp[1]=pp[i].dp[2]=0;}
    KOKKOS_INLINE_FUNCTION void outflow_removed_mass() const {
        if(pp[i].Type==0) {
            cell[i].Mass=0;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
            cell[i].CRShock = {};
#endif
        }
    }
    /* A gas cell's radiation and cosmic-ray fluxes, and its evolved non-ideal MHD field, are mirrored with it: their normal components change sign. */
    KOKKOS_INLINE_FUNCTION void reflect_normal_fluxes(int j) const
    {
        (void)j;
#ifdef RT_EVOLVE_FLUX
        if(pp[i].Type==0) {int kf; for(kf=0;kf<N_RT_FREQ_BINS;kf++) {cell[i].Rad_Flux[kf][j]=-cell[i].Rad_Flux[kf][j]; cell[i].Rad_Flux_Pred[kf][j]=cell[i].Rad_Flux[kf][j];}}
#endif
#ifdef COSMIC_RAY_FLUID
        if(pp[i].Type==0) {int kf; for(kf=0;kf<N_CR_PARTICLE_BINS;kf++) {cell[i].CosmicRayFlux[kf][j]=-cell[i].CosmicRayFlux[kf][j]; cell[i].CosmicRayFluxPred[kf][j]=cell[i].CosmicRayFlux[kf][j];}}
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
        if(pp[i].Type==0) {cell[i].NonIdealMHDFlux[j]=-cell[i].NonIdealMHDFlux[j]; cell[i].NonIdealMHDFluxPred[j]=cell[i].NonIdealMHDFlux[j];}
#endif
    }
};

struct particle_motion_prediction {
    struct particle_data *pp; struct gas_cell_data *cell; int i;
    decltype(particle_data::Pos)  pos_;
    decltype(particle_data::Vel)  vel_;
    decltype(particle_data::Mass) mass_;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    decltype(gas_cell_data::ParticleVel) mesh_vel_;
#endif
    static constexpr int fewbody_mode = 0;   /* the binary's internal state is read, not advanced */
    /* Starts from the stored state; the cell is read only for a gas particle. */
    KOKKOS_INLINE_FUNCTION particle_motion_prediction(struct particle_data *pp_in, struct gas_cell_data *cell_in, int i_in)
        : pp(pp_in), cell(cell_in), i(i_in), pos_(pp_in[i_in].Pos), vel_(pp_in[i_in].Vel), mass_(pp_in[i_in].Mass)
    {
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        mesh_vel_ = {}; if(pp_in[i_in].Type == 0) {mesh_vel_ = cell_in[i_in].ParticleVel;}
#endif
    }
    KOKKOS_INLINE_FUNCTION struct particle_data *particles() const {return pp;}
    KOKKOS_INLINE_FUNCTION const struct particle_data &stored() const {return pp[i];}
    KOKKOS_INLINE_FUNCTION decltype(particle_data::Pos)  &pos()  {return pos_;}
    KOKKOS_INLINE_FUNCTION decltype(particle_data::Vel)  &vel()  {return vel_;}
    KOKKOS_INLINE_FUNCTION decltype(particle_data::Mass) &mass() {return mass_;}
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    KOKKOS_INLINE_FUNCTION decltype(gas_cell_data::ParticleVel) &mesh_vel() {return mesh_vel_;}
#endif
#if (SINGLE_STAR_TIMESTEPPING > 0)
    KOKKOS_INLINE_FUNCTION void fewbody_use_com_acceleration() const {}
#endif
    KOKKOS_INLINE_FUNCTION void velocity_reflected(int) const {}
    KOKKOS_INLINE_FUNCTION void add_reflected_momentum(int, double, double) const {}
    KOKKOS_INLINE_FUNCTION void zero_momentum() const {}
    KOKKOS_INLINE_FUNCTION void outflow_removed_mass() const {}
    KOKKOS_INLINE_FUNCTION void reflect_normal_fluxes(int) const {}
};


#ifdef HYDRO_MESHLESS_FINITE_VOLUME
template <class Motion>
KOKKOS_INLINE_FUNCTION
void advect_mesh_point_body(Motion &a, double dt)
{
#if (HYDRO_FIX_MESH_MOTION == 2) || (HYDRO_FIX_MESH_MOTION == 3) // cylindrical or spherical coordinates
    /* The mesh velocity is read as a rotation about the centre plus a radial (and, for the
       cylindrical case, a vertical) motion, so that a rigidly rotating mesh stays rigid: the
       point's direction from the centre is turned in the plane it and its tangential velocity
       span, through the angle that velocity sweeps in dt, and its velocity is turned with it. */
    Vec3<double> dp = a.pos(); Vec3<double> dp_offset = {}; // location relative to the centre; the centre is the coordinate origin ...
#if defined(GRAVITY_ANALYTIC_ANCHOR_TO_PARTICLE) // ... unless a special anchor defines it
    dp_offset = -(a.pos() + a.stored().Min_xyz_to_Sink);   /* Min_xyz_to_Sink = x_sink - x, so dp = x - x_sink */
#elif defined(BOX_PERIODIC) // ... or the box is periodic, when it is the box mid-point
#if (NUMDIMS==1)
    dp_offset[0] = -boxHalf_X;
#elif (NUMDIMS==2)
    dp_offset[0] = -boxHalf_X; dp_offset[1] = -boxHalf_Y;
#else
    dp_offset = Vec3<double>{-boxHalf_X, -boxHalf_Y, -boxHalf_Z};
#endif
#endif
    dp += dp_offset;
    Vec3<double> v = a.mesh_vel();
    Vec3<double> radial = dp;                 // the part of the position that rotates
#if (HYDRO_FIX_MESH_MOTION == 2)
    radial[2] = 0;                            // cylindrical: z advances on its own
#endif
    const double r = radial.norm();
    if(r > 0)
    {
        const Vec3<double> e_r = radial / r;
        const double v_r = dot(v, e_r);
        Vec3<double> v_t = v - v_r * e_r;     // tangential velocity, in the plane of rotation
#if (HYDRO_FIX_MESH_MOTION == 2)
        v_t[2] = 0;
#endif
        const double vt = v_t.norm();
        const double r_new = r + v_r * dt;
        Vec3<double> e_r_new = e_r, e_t_new = {};
        if(r_new <= 0) {a.pos() += v * dt; return;}    /* carried through the axis in one step: the turn is undefined, so advance straight */
        if(vt > 0)
        {
            /* The angle is the tangential distance over the radius the point ends up at, so the
               chord it turns through is no longer than v_t dt, beside a radial advance of
               |v_r| dt: a displacement of at most (|v_r| + |v_t|) dt (particle_motion_speed_bound). */
            const Vec3<double> e_t = v_t / vt;
            const double angle = vt * dt / r_new, c = cos(angle), s = sin(angle);
            e_r_new = c * e_r + s * e_t;      // the direction turned through the swept angle
            e_t_new = c * e_t - s * e_r;      // and the tangential direction with it
        }
        dp = r_new * e_r_new;
        v  = v_r * e_r_new + vt * e_t_new;    // the same speed, turned with the point
#if (HYDRO_FIX_MESH_MOTION == 2)
        dp[2] = a.pos()[2] + dp_offset[2] + a.mesh_vel()[2] * dt;
        v[2]  = a.mesh_vel()[2];
#endif
        a.mesh_vel() = v;
    }
    else {dp += v * dt;}                      // a point at the centre has no direction to turn
    a.pos() = dp - dp_offset;                 // back to the simulation frame
    return;
#endif // ok done with cylindrical/spherical coordinates


    // ok anything else ('normal' coordinates), does down here
    a.pos() += a.mesh_vel() * dt; // for standard grid velocities, this is trivial //
    return;
}

KOKKOS_INLINE_FUNCTION
void advect_mesh_point_P(int i, double dt, struct particle_data *pp, struct gas_cell_data *cell)
{
    particle_motion_in_arrays a = {pp, cell, i};
    advect_mesh_point_body(a, dt);
}

/* A finite-volume cell's mass after a drift of dt_entr: it follows the mass flux, but never falls
   below half of its conserved mass. */
KOKKOS_INLINE_FUNCTION
double mfv_drifted_mass(double mass, double dt_mass, double mass_true, double dt_entr)
{
    return DMAX(mass + dt_mass * dt_entr, 0.5 * mass_true);
}
#endif /* HYDRO_MESHLESS_FINITE_VOLUME */

/* Reflecting and outflow faces of the box.  A reflecting face mirrors the particle's state through it: the
   position is folded back into the box (with both faces of an axis reflecting, through as many crossings as the
   step carried it), and on an odd number of crossings the normal components of its velocity, its finite-volume
   mesh velocity and its radiation and cosmic-ray fluxes change sign; a particle, or its image, exactly on a
   face crosses it once more only when it is moving out.  An image within 1e-8 of the box length of a reflecting face is set a
   small random distance off it, so particles cannot sit on the face or on each other; the draw is keyed on the
   particle's identity and the target time, so a drift and a prediction to the same time agree.  An outflow face
   removes the particle if its path crossed that face, before or after a reflection.  mass_for_dp is the caller's: the
   kick passes the mass it has just assigned, the drift the particle's current mass; only the kick (mode 1)
   books the momentum change. */
template <class Motion>
KOKKOS_INLINE_FUNCTION
void apply_special_boundary_conditions_body(Motion &a, double mass_for_dp, int mode, integertime ti_target)
{
#if BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
    static constexpr uint64_t SPECIAL_BOUNDARY_RNG_SALT = gizmo_loop_rng_salt("special_boundary");
    double box_upper[3]; int j;
    box_upper[0]=boxSize_X; box_upper[1]=boxSize_Y; box_upper[2]=boxSize_Z;
    for(j=0; j<3; j++)
    {
        const double L = box_upper[j], x0 = a.pos()[j];
        int lower_hit = (x0 <= 0), upper_hit = (x0 >= L);   /* the faces the step's path crossed */
        if(!lower_hit && !upper_hit) {continue;}
        const int r = special_boundary_condition_xyz_def_reflect[j], o = special_boundary_condition_xyz_def_outflow[j];
        const int reflect_lower = (r == 0 || r == -1), reflect_upper = (r == 0 || r == 1);
        if((lower_hit && reflect_lower) || (upper_hit && reflect_upper))
        {
            double x; long long crossings;
            if(x0 == 0 || x0 == L) {x = x0; crossings = 0;}
            else if(reflect_lower && reflect_upper)
            {
                const double n = floor(x0 / L);
                if(!(fabs(n) < 9.e15)) {x = (x0 < 0) ? 0 : L; crossings = 0;}   /* no finite path: put it on the face it left by */
                else
                {
                    crossings = (long long) fabs(n);
                    const double y = DMIN(DMAX(x0 - n * L, 0.), L);  /* the position within its image cell */
                    x = (crossings & 1) ? L - y : y;
                    if(crossings >= 2) {lower_hit = upper_hit = 1;}
                }
            }
            else if(lower_hit) {x = -x0; crossings = 1; if(x >= L) {upper_hit = 1;}}
            else {x = 2 * L - x0; crossings = 1; if(x <= 0) {lower_hit = 1;}}
            /* an image exactly on a face crosses it once more if it is moving out through it */
            double v_face = a.vel()[j];
#if defined(DILATION_FOR_STELLAR_KINEMATICS_ONLY) && !defined(FREEZE_HYDRO)
            const double dil_face = timestep_dilation_factor(a.i, a.particles());
            if(dil_face < 1.) {v_face = dil_face * v_face + (1. - dil_face) * (double)a.stored().vel_of_nearest_special[j];}
#endif
            const double v_image = (crossings & 1) ? -v_face : v_face;
            if((x == 0 && reflect_lower && v_image < 0) || (x == L && reflect_upper && v_image > 0)) {crossings++;}
            if(x <= 0) {lower_hit = 1;}
            if(x >= L) {upper_hit = 1;}
            if(crossings & 1)
            {
                const double vel_before = a.vel()[j];
                a.vel()[j] = -a.vel()[j]; a.velocity_reflected(j);
                if(mode == 1) {a.add_reflected_momentum(j, mass_for_dp, vel_before);}
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
                if(a.stored().Type == 0) {a.mesh_vel()[j] = -a.mesh_vel()[j];}
#endif
                a.reflect_normal_fluxes(j);
            }
            const double wall_gap = 1.e-8 * L;
            if((reflect_lower && x < wall_gap) || (reflect_upper && L - x < wall_gap))
            {
                const struct particle_data &s = a.stored();
                const uint64_t key = gizmo_rng_particle_identity((uint64_t) s.ID, (uint64_t) s.ID_child_number, (uint64_t) s.ID_generation);
                const int face = (reflect_lower && x < wall_gap) ? 0 : 1;
                const uint64_t counter = gizmo_gpu_splitmix64(((uint64_t) ti_target) ^ SPECIAL_BOUNDARY_RNG_SALT) + (uint64_t)(6 * crossings + 2 * j + face);
                const double offset = wall_gap * (0.5 + gizmo_gpu_rand_double(key, counter));
                x = (face == 0) ? offset : L - offset;
            }
            a.pos()[j] = x;
#ifdef GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION
            if(lower_hit && reflect_lower) {a.pos()[j]+=3.e-3*boxSize_X; a.vel()[j] += 0.1;} /* special because of our wierd boundary condition for this problem, sorry to have so many hacks for this! */
#endif
        }
        const int outflow_lower = (o == 0 || o == -1), outflow_upper = (o == 0 || o == 1);
        /* The one place a drift changes whether a mass is positive: the fused Mode-D walk retires its mass verdicts
         * for drifted particles under this same flag (gx_touched_set_drift_and_mark). */
        if((lower_hit && outflow_lower) || (upper_hit && outflow_upper)) {a.mass()=0; a.outflow_removed_mass(); if(mode==1) {a.zero_momentum();}}
    }
#else
    (void)a; (void)mass_for_dp; (void)mode; (void)ti_target;
#endif
    return;
}

KOKKOS_INLINE_FUNCTION
void apply_special_boundary_conditions_P(int i, double mass_for_dp, int mode, integertime ti_target, struct particle_data *pp, struct gas_cell_data *cell)
{
    particle_motion_in_arrays a = {pp, cell, i};
#if defined(GENERAL_RELATIVITY) && BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
    const Vec3<double> pos_before = pp[i].Pos;
#endif
    apply_special_boundary_conditions_body(a, mass_for_dp, mode, ti_target);
#if defined(GENERAL_RELATIVITY) && BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
    if((pp[i].Type == 0) && (pp[i].Mass > 0) && (pp[i].Pos[0] != pos_before[0] || pp[i].Pos[1] != pos_before[1] || pp[i].Pos[2] != pos_before[2]))
        {set_metric_coefficients(pp[i].Pos, &(cell[i].gr));} /* a reflection moved the cell: the metric at its new position */
#endif
}

/* The position a drift of dt_drift gives a particle: its binary's motion for a super-timestepped
   sink, its mesh-generating point's for a finite-volume gas cell, its own velocity otherwise; then
   the unused axes are zeroed and, under DILATION_FOR_STELLAR_KINEMATICS_ONLY, the bulk motion over
   the undilated remainder of the interval is added back.  One body for the drift and for a
   read-only prediction (see particle_motion_in_arrays above).  fewbody_kick_dv returns the
   binary's velocity kick, which the drift also applies to the gas velocity it predicts. */
template <class Motion>
KOKKOS_INLINE_FUNCTION
void particle_position_step(Motion &a, double dt_drift, Vec3<double> &fewbody_kick_dv)
{
    (void)fewbody_kick_dv;
#if !defined(FREEZE_HYDRO)
    /* A finite-volume gas cell moves with its mesh-generating point, a super-timestepped sink
       with its binary, everything else with its own velocity.  The two special cases are
       different particle types, so both must be live in a build that has both. */
#if (SINGLE_STAR_TIMESTEPPING > 0)
    volatile int super_timestepped_sink = is_super_timestepped_sink(a.i, a.particles());
    if(super_timestepped_sink)
    {
        /* The orbit integration reads the binary's stored state, so the centre-of-mass velocity does too. */
        Vec3<double> fewbody_drift_dx = {};
        const Vec3<double> COM_Vel = super_timestepped_sink_com_velocity(a.i, a.particles()); //center of mass velocity
        a.pos() += COM_Vel * dt_drift; //center of mass drift
        odeint_super_timestep(a.i, dt_drift, fewbody_kick_dv, fewbody_drift_dx, Motion::fewbody_mode, a.particles()); // do_fewbody_drift
        a.fewbody_use_com_acceleration(); //Overwrite the acceleration with center of mass value
        a.pos() += fewbody_drift_dx; //Keplerian evolution
        a.vel() += fewbody_kick_dv; //move on binary.orbit
    }
    else
#endif
#if defined(HYDRO_MESHLESS_FINITE_VOLUME)
    if(a.stored().Type==0) {advect_mesh_point_body(a, dt_drift);}
    else
#endif
    {a.pos() += drift_straight_displacement(a.i, a.particles(), a.cell, dt_drift);}
#endif // FREEZE_HYDRO clause
    drift_position_finish(a.i, a.particles(), dt_drift, a.pos());   /* unused dimensions, dilation add-back */
}

/* A particle's position, velocity and mass at ti_to, predicted from its stored state (m starts
   there) by the same step bodies the drift runs -- position, finite-volume mass, special
   boundaries, in the drift's order -- with nothing written back.  Nothing else a drift changes is
   predicted: softening, kernel lengths, density, energy, pressure and the gas velocity stay as
   stored.  A particle already at or past ti_to is left as stored; the caller rejects a source
   ahead of its walk time.  A Hermite source's position and velocity are the caller's to replace
   afterwards (hermite_predict_source_state); a super-timestepped sink is never a Hermite source.
   drift_particle_impl runs these steps in this order with other physics between them (the mass step
   sits in its gas block, the boundaries at its end); a change to one composition belongs in both. */
KOKKOS_INLINE_FUNCTION
void predict_particle_motion(struct particle_motion_prediction &m, integertime ti_to, const struct DriftKickTableView *tables)
{
    const int i = m.i; struct particle_data *pp = m.pp; struct gas_cell_data *cell = m.cell;
    const integertime ti_from = pp[i].Ti_current;
    if(ti_to <= ti_from) {return;}
    const double dt_drift = get_drift_factor_impl(ti_from, ti_to, timestep_dilation_factor(i, pp), tables);
    Vec3<double> fewbody_kick_dv = {};
    particle_position_step(m, dt_drift, fewbody_kick_dv);
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    if((pp[i].Type == 0) && (m.mass() > 0)) {m.mass() = mfv_drifted_mass(m.mass(), cell[i].DtMass, cell[i].MassTrue, (ti_to - ti_from) * unit_integertime_in_physical(i, pp));}
#else
    (void)cell;
#endif
    apply_special_boundary_conditions_body(m, m.mass(), 0, ti_to);
}

/* The read-only search uses this for both sides of a pair and discards particles
   removed by the predicted motion. An invalid state differs from a removed one. */
inline bool predict_neighbor_position(int i, struct particle_data *particles, struct gas_cell_data *cells,
                                      integertime time, const DriftKickTableView &tables,
                                      Vec3<double> &position, bool &alive)
{
    const integertime clock = particles[i].Ti_current;
    if(clock < 0 || clock > time) {return false;}
    if(clock == time) {
        position = particles[i].Pos;
        alive = particles[i].Mass > 0.;
    } else {
        particle_motion_prediction motion(particles, cells, i);
        predict_particle_motion(motion, time, &tables);
        position = motion.pos();
        alive = motion.mass() > 0.;
    }
    for(int k = 0; k < 3; ++k) {if(!(position[k] - position[k] == 0.)) {return false;}}
    return true;
}


/* These builds use host-only physics, shared state or a non-idempotent update
 * before the integer-timeline checks. Keep their full host assignment. */
#if !defined(FORCE_EQUAL_TIMESTEPS) \
    && !defined(CBE_INTEGRATOR_OWN_MESH) \
    && !defined(ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION) && !defined(SINK_WIND_SPAWN_SET_BFIELD_POLTOR) \
    && !defined(SPECIAL_POINT_WEIGHTED_MOTION)
#define GIZMO_TIMESTEP_DEVICE_SUPPORTED
#endif

#if defined(GALSF_FB_FIRE_RT_HIIHEATING) || defined(GALSF_FB_MECHANICAL) || defined(GALSF_FB_FIRE_RT_LONGRANGE) || (defined(GALSF) && defined(RADTRANSFER))
#define GIZMO_TIMESTEP_STELLAR_AGE
#endif
#if defined(GALSF) && !defined(GR_TABULATED_COSMOLOGY) && !defined(GR_TABULATED_COSMOLOGY_H) && !defined(GR_TABULATED_COSMOLOGY_G)
#define GIZMO_TIMESTEP_STELLAR_AGE_DEVICE
#endif

#endif /* GIZMO_TIMESTEP_FUNCTIONS_H */

/* Include at the assignment entry points only. The rest of the timestep
 * helpers above are used in many unrelated kernels. */
#if defined(GIZMO_TIMESTEP_ASSIGN_HOST) || (defined(GIZMO_TIMESTEP_ASSIGN_DEVICE) && defined(GIZMO_TIMESTEP_DEVICE_SUPPORTED))
#include "../mesh/kernel.h"
#include "../gravity/ags_functions.h"
#include "predict_functions.h"
#ifdef GIZMO_TIMESTEP_STELLAR_AGE_DEVICE
#include "../galaxy_sf/stellar_evolution_functions.h"
#endif
#if defined(DM_SIDM)
#include "../sidm/sidm_helper_functions.h"
#ifdef GRAIN_COLLISIONS
#include "../solids/grain_helper_functions.h"
#endif
#endif
#ifdef COSMIC_RAY_FLUID
#include "../eos/cosmic_ray_fluid/cosmic_ray_functions.h"
static KOKKOS_INLINE_FUNCTION double cosmic_ray_courant_dt_impl(double L_particle, double cr_speed)
{
    return 0.4 * (L_particle * All.cf_atime) / cr_speed;
}
static KOKKOS_INLINE_FUNCTION double cosmic_ray_transport_dt_impl(int p, int k_CRegy, double L_particle,
                                                                  struct particle_data *pp, struct gas_cell_data *cell)
{
    double kappa_cr_eff = fabs(cell[p].CosmicRayDiffusionCoeff[k_CRegy]);
    kappa_cr_eff *= cosmicrayfluid_rsol_corrfac(k_CRegy);
    double cr_m1_speed = CRFLUID_REDUCED_C_CODE(k_CRegy);
    double cr_speed = DMAX(DMIN(cr_m1_speed, cell[p].MaxSignalVel),
                           DMIN(cr_m1_speed, kappa_cr_eff / (pp[p].Get_Particle_Size() * All.cf_atime)));
    return cosmic_ray_courant_dt_impl(L_particle, cr_speed);
}
#endif
template<class ActiveBins>
static KOKKOS_INLINE_FUNCTION TimestepBinEntry timestep_resolve_bin(integertime raw_step, int binold,
                                                                    integertime ti_current,
                                                                    const ActiveBins &active_bins)
{
    integertime ts = TIMEBASE;
    while(ts > raw_step) {ts >>= 1;}
    int flags = (ts == 1);
    int bin = 0;
    for(integertime step = ts; step > 1; step >>= 1) {++bin;}
    if(bin > binold) {
        while(active_bins[bin] == 0 && bin > binold) {--bin;}
        ts = GET_INTEGERTIME_FROM_TIMEBIN(bin);
    }
    if(ti_current >= TIMEBASE) {ts = 0; bin = 0;}
    if(TIMEBASE - ti_current < ts) {
        flags |= 2;
        const integertime remaining = TIMEBASE - ti_current;
        ts = TIMEBASE;
        while(ts > remaining) {ts >>= 1;}
    }
    return {ts, bin, flags};
}

static KOKKOS_INLINE_FUNCTION double timestep_live_dilation(int i, struct particle_data *pp)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
#if !defined(USE_TIMESTEP_DILATION_FOR_ZOOMS)
    (void)i; (void)pp; return 1;
#else

    if(All.Time <= All.TimeBegin) {return 1;}
    if(i < 0) {return 1;}
#ifdef STELLAR_DILATION_LOCAL_FRAME
    if(pp[i].Type != 4) {return 1;}
#ifdef HERMITE_INTEGRATION
    if(eligible_for_hermite(i, pp)) {return 1;} /* Hermite-integrated stars remain on the undilated physical clock */
#endif
    double candidate = pp[i].StellarDilationCandidate;
    if(!(candidate > 0. && candidate < 1.)) {candidate = 1.;}
    double f_old = pp[i].TimestepDilationFactor;
    if(!(f_old > 0. && f_old <= 1.)) {f_old = 1.;}
    /* Ramp the dilation factor by at most a factor of two per step to match
       the power-of-two timebin hierarchy and avoid abrupt kick transitions. */
    candidate = DMAX(0.5 * f_old, DMIN(2.0 * f_old, candidate));
    return DMAX(0.25, DMIN(1.0, candidate));
#endif
#ifdef DILATION_FOR_STELLAR_KINEMATICS_ONLY
#ifdef SPECIAL_POINT_WEIGHTED_MOTION
    if(pp[i].Type != 4 && pp[i].Type != SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES) {return 1;} /* only do cosmological 'stars' type -and- the special smoothing-source-types */
#else
    if(pp[i].Type != 4) {return 1;} /* only do cosmological 'stars' type */
#endif
#endif

    /* now specify some dilation factor a(r) or otherwise */
    double a = 1;

#ifdef SPECIAL_POINT_WEIGHTED_MOTION
    double r_to_sink = pp[i].Min_Distance_to_Sink;
    if(pp[i].Type == SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES) {r_to_sink = 0;}
    double wt = weight_function_for_weighted_motion_smoothing(r_to_sink, 0);
    if(wt > 0 && wt < 1) {a = 1. / wt;}
#endif

#if defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
    double r = distance_to_nearest_refinement_center(pp[i].Pos);
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 3)
    r = sqrt(pp[i].Pos[0]*pp[i].Pos[0] + pp[i].Pos[1]*pp[i].Pos[1] + pp[i].Pos[2]*pp[i].Pos[2]);
#endif
    a = nuclear_zoom_dilation_amplitude(r);
#endif

    return 1. / a;
#endif
}


#ifdef RADTRANSFER
/* Courant step of the reduced-speed-of-light radiation (M1, ray-grid) in cell p of (comoving) size L_particle */
static KOKKOS_INLINE_FUNCTION double timestep_radiation_courant(int p, double L_particle,
                                                               particle_data *pp, gas_cell_data *cell)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    double v_face_mag = 0;
#if defined(CBE_INTEGRATOR_RADIATION) && !defined(FREEZE_HYDRO)
    v_face_mag = pp[p].Vel.norm()/All.cf_atime;
#endif
    double dt_courant = All.CourantFac * (L_particle*All.cf_atime) / (C_LIGHT_CODE_REDUCED + v_face_mag);
#if defined(SINGLE_STAR_STARFORGE_DEFAULTS)
    dt_courant = 0.4 * (L_particle*All.cf_atime) / (C_LIGHT_CODE_REDUCED + v_face_mag);
#ifdef SINK_WIND_SPAWN
    if((cell[p].MaxSignalVel > 0.5*C_LIGHT_CODE_REDUCED) || (pp[p].ID == All.SpawnedWindCellID && pp[p].Type == 0)) {dt_courant *= 0.5;} // be more careful if this is a jet cell or there are transluminal velocities
#endif
#endif
    return dt_courant;
}
#endif

/* the hydro Courant step of gas cell p (comoving size L_particle), at the signal speed csnd = MaxSignalVel / 2 */
static KOKKOS_INLINE_FUNCTION double timestep_gas_courant(int p, double L_particle,
                                                         particle_data *pp, gas_cell_data *cell)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    const double csnd = 0.5 * cell[p].MaxSignalVel;
    /* GR: MaxSignalVel is measured by the Eulerian observer, L is a coordinate length and dt a coordinate time. A consistent
       coordinate form would allow a step larger by sqrt(gamma_nn)/alpha (x2 at the Kerr-Schild horizon); that was too large near
       the horizon (Bondi failed), so this mixed form is kept on purpose as a safety margin in strongly curved regions. */
    double courant_fac = All.CourantFac;
#ifdef EOS_ELASTIC
#ifdef EOS_TYPES_DEFAULTGAS_AND_SOLIDS
    if(solid_material_is_elastic(cell[p].CompositionType) || cell[p].ElasticImpedanceNeighbour) /* in a gas+solid build, only solids and the gas next to them carry the dissipation */
#endif
    courant_fac = DMIN(courant_fac, ELASTIC_IMPEDANCE_COURANT_MAX); /* the solids' explicit face impedance dissipation is unstable above ~0.27 (constants.h) */
#endif
    double dt_courant = courant_fac * (L_particle*All.cf_atime) / csnd;
#if defined(SINK_WIND_SPAWN) && !defined(SINK_RIAF_SUBEDDINGTON_MODEL)
    if(pp[p].ID == All.SpawnedWindCellID) {dt_courant *= 0.5;} // be more careful if this is a spawned-in gas cell
#endif
    return dt_courant;
}

/* prefactor of the explicit diffusion timesteps */
static KOKKOS_INLINE_FUNCTION double timestep_diffusion_prefactor(void)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    double dt_prefac_diffusion;
    dt_prefac_diffusion = 0.5;
#if (defined(GALSF) || defined(DIFFUSION_OPTIMIZERS)) && !defined(MHD_NON_IDEAL)
    dt_prefac_diffusion = 1.8;
#endif
    return dt_prefac_diffusion;
}

#ifdef RADTRANSFER
/* The transport step of the radiation in gas cell p (comoving size L_particle, signal speed csnd), given the step dt found so far:
   called by get_timestep, and by the transport sub-steps after source injection. Writes the reduced-light Courant step to
   *dt_courant_io (M1, ray grid) and, with SUPER_TIMESTEP_DIFFUSION, lowers *dt_superstep_io. */
static KOKKOS_INLINE_FUNCTION double timestep_radiation_transport(int p, double dt, double L_particle, double csnd,
     double dt_prefac_diffusion, double *dt_courant_io, double *dt_superstep_io, particle_data *pp, gas_cell_data *cell)
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    double dt_courant = *dt_courant_io;
#ifdef SUPER_TIMESTEP_DIFFUSION
    double dt_superstep_explicit = *dt_superstep_io;
#endif
    double dt_rad = 1.e10 * dt; // make some ridiculously large number here

    /* first check if we are using an explicit diffusion-type solver (FLD, OTVET). need to consider the standard diffusive timestep, which we calculate below */
#if (defined(RT_OTVET) || defined(RT_FLUXLIMITEDDIFFUSION)) && defined(RT_COMPGRAD_EDDINGTON_TENSOR) && !defined(RT_EVOLVE_FLUX) /* for explicit diffusion, we include the usual second-order diffusion timestep */
    int kf; for(kf=0;kf<N_RT_FREQ_BINS;kf++)
    {
#if defined(RT_SOLVER_EXPLICIT) // explicit solver -- need diffusion timestep //
        double gradETmag = cell[p].Gradients.Rad_E_gamma_ET[kf].norm_sq();
        double L_ETgrad_inv = sqrt(gradETmag) / (1.e-37 + cell[p].Rad_E_gamma[kf] * cell[p].Density/pp[p].Mass);
        double L_RT_diffusion = DMIN(L_particle , 1./(3.*L_ETgrad_inv)) * All.cf_atime;
        double dt_rt_diffusion = dt_prefac_diffusion * L_RT_diffusion*L_RT_diffusion / (MIN_REAL_NUMBER + rt_diffusion_coefficient(p,kf, cell));
        double dt_advective = dt_rt_diffusion * DMAX(1,DMAX(L_particle , 1/(MIN_REAL_NUMBER + L_ETgrad_inv))*All.cf_atime / L_RT_diffusion);
        double dt_rt_work = All.CourantFac * DMIN( L_RT_diffusion / csnd , L_particle*All.cf_atime / ((2./3.)*sqrt(cell[p].Rad_E_gamma[kf]/pp[p].Mass)) ); /* time-step related to radiation work, radiation soundspeed, relevant in strongly-coupled limit */
#ifdef RT_FLUXLIMITER /* if we are flux-limited, we can account for the flux limiter making the timestep advective */
        if(dt_advective > dt_rt_diffusion) {dt_rt_diffusion *= 1. + (1.-cell[p].Rad_Flux_Limiter[kf]) * DMAX(0,(dt_advective/dt_rt_diffusion-1.));}
        dt_advective = All.CourantFac * 0.5 * (L_particle*All.cf_atime) / C_LIGHT_CODE_REDUCED;
        dt_rt_diffusion = DMAX(dt_rt_diffusion, dt_advective);
        dt_rt_work /= MIN_REAL_NUMBER + cell[p].Rad_Flux_Limiter[kf];
        if((cell[p].Rad_Flux_Limiter[kf] <= 0)||(dt_rt_diffusion<=0)) {dt_rt_diffusion = 1.e9 * dt;}
#endif
        if((cell[p].Rad_E_gamma[kf] <= MIN_REAL_NUMBER) || (cell[p].Rad_E_gamma_Pred[kf] <= MIN_REAL_NUMBER)) {dt_rt_diffusion = dt_advective;} /* if the radiation is totally negligible, just use an advective timestep instead */
#ifdef SUPER_TIMESTEP_DIFFUSION /* if super-timestepping, limit the -super- step with the advective step, since you can still get inaccuracies if this is not respected */
        if(dt_rt_diffusion < dt_superstep_explicit) dt_superstep_explicit = dt_rt_diffusion; // explicit time-step
        dt_advective = dt_rt_diffusion * DMAX(1,DMAX(L_particle , 1/(MIN_REAL_NUMBER + L_ETgrad_inv))*All.cf_atime / L_RT_diffusion);
        if(dt_advective < dt_rad) dt_rad = dt_advective; // 'advective' timestep: needed to limit super-stepping
#else
        if(dt_rt_diffusion < dt_rad) dt_rad = dt_rt_diffusion; // normal explicit time-step
        if(dt_rt_work < dt_rad) {dt_rad = dt_rt_work;} // normal explicit time-step
#endif
#endif // explicit-solver check
#if defined(RT_RAD_PRESSURE_FORCES) // -regardless- of if using an explicit solver, here the acceleration isn't saved to Rad_Accel so we calculate that timestep constraint
        double gradErad = cell[p].Gradients.Rad_E_gamma_ET[kf].norm_sq();
        double radacc = 0; // radiation acceleration for a timestep criterion; needs a density to divide by, and a cell without one imposes no constraint here
        if(cell[p].Density > 0) {radacc = cell[p].flux_limiter(kf) * (sqrt(gradErad) / cell[p].Density) / All.cf_atime;}
        if(gradErad > 0 && radacc > 0)
        {
            double dt_radacc = sqrt(2 * All.ErrTolIntAccuracy * All.cf_atime * KERNEL_CORE_SIZE * DMAX(ForceSoftening_KernelRadius_P(p, pp), pp[p].KernelRadius) / radacc);
            if(dt_radacc < dt_rad) {dt_rad = dt_radacc;}
        }
#endif
    } // end of loop over frequency bins
#endif // end of conditional to check if we're using FLD or OTVET with an explicit solver


    /* now consider the (simpler) CFL-type condition required for advective solvers like M1 or intensity/ray integrators */
#if defined(RT_M1) || defined(RT_LOCALRAYGRID)
    dt_courant = timestep_radiation_courant(p, L_particle, pp, cell);
#if defined(GALSF) && !defined(SINGLE_STAR_SINK_DYNAMICS) && defined(GALSF_FB_FIRE_STELLAREVOLUTION) // custom hacks for FIRE-RT tests; can override CFL condition with diffusion timestep certain limits
    int kf; for(kf=0;kf<N_RT_FREQ_BINS;kf++)
    {
        double dt_rt_diffusion = dt_prefac_diffusion * (L_particle*All.cf_atime)*(L_particle*All.cf_atime) / (MIN_REAL_NUMBER + rt_diffusion_coefficient(p,kf, cell));
        if((cell[p].Rad_E_gamma[kf] <= MIN_REAL_NUMBER) || (cell[p].Rad_E_gamma_Pred[kf] <= MIN_REAL_NUMBER) || (cell[p].Rad_E_gamma[kf] < 1.e-5*pp[p].Mass*cell[p].InternalEnergy)) {dt_rt_diffusion = 1.e10 * dt;} /* ignore particles where the radiation energy density is negligible */
        dt_rad = DMIN(dt_rad, dt_rt_diffusion);
    }
    /* In the optically-thin / near-zero-opacity limit the FLD-style diffusion estimate above
       diverges (rt_diffusion_coefficient ~ c_reduced/(kappa*rho) grows without bound as
       kappa->0), which would demand an unphysical sub-free-streaming step. For the M1
       advective solver the reduced-c Courant limit is the correct floor in that limit, so the
       diffusion term may only relax the step upward, never push dt_rad below it. */
    dt_rad = DMAX(dt_rad, dt_courant);
    if(All.ComovingIntegrationOn) {dt_courant = DMAX(dt_courant, DMIN(dt_rad, 1.e3*dt_courant));}
#endif
    if(dt_courant < dt_rad) {dt_rad = dt_courant;}
#endif // explicit advective-type solver check


    /* one more check - we can optionally limit the timestep for explicit chemical timesteps: implicit solve is fine locally, but gets propagation somewhat wrong if timesteps too large, as that depends on opacity, which depends on ionization step! */
#if defined(RT_CHEM_PHOTOION) && defined(RT_TIMESTEP_LIMIT_RECOMBINATION) /* make sure this doesn't overshoot the recombination time for the opacity to change for ionizing photons */
    double ne_cgs = (cell[p].Density * All.cf_a3inv * UNIT_DENSITY_IN_NHCGS), dt_recombination = All.CourantFac * (3.3e12/ne_cgs) / UNIT_TIME_IN_CGS;
    double dt_change = 1.e10*dt; if((cell[p].Rad_E_gamma[RT_FREQ_BIN_H0] > 0)&&(fabs(cell[p].Dt_Rad_E_gamma[RT_FREQ_BIN_H0])>0)) {dt_change = cell[p].Rad_E_gamma[RT_FREQ_BIN_H0] / fabs(cell[p].Dt_Rad_E_gamma[RT_FREQ_BIN_H0]);}
    dt_recombination = DMIN(DMAX(dt_recombination,dt_change), DMAX(dt_courant,dt_rad));
    if(dt_recombination < dt_rad) {dt_rad = dt_recombination;}
#endif

    *dt_courant_io = dt_courant;
#ifdef SUPER_TIMESTEP_DIFFUSION
    *dt_superstep_io = dt_superstep_explicit;
#endif
    (void)dt_superstep_io; (void)csnd; (void)dt_prefac_diffusion; (void)L_particle;
    return dt_rad;
}
#endif

#ifdef SUPER_TIMESTEP_DIFFUSION
/* Host-evaluated super-timestepping stage denominators shared verbatim with device kernels so
 * host and GPU never disagree by 1 ULP across libm cos() implementations. */
struct SuperTimestepDenoms {
    static constexpr int N_SUBSTEPS = 5;
    double denom[N_SUBSTEPS];
};
static inline SuperTimestepDenoms make_super_timestep_denoms(void)
{
    SuperTimestepDenoms s = {};
    const double nu_substeps = 0.04;
    for(int j = 0; j < SuperTimestepDenoms::N_SUBSTEPS; ++j) {
        const double j_p_super = (double)(j + 1);
        s.denom[j] = (nu_substeps + 1.0) + (nu_substeps - 1.0) * cos(M_PI * (2.0 * j_p_super - 1.0) / (2.0 * (double)SuperTimestepDenoms::N_SUBSTEPS));
    }
    return s;
}
#endif

static KOKKOS_INLINE_FUNCTION integertime timestep_raw_step(int p, double *aphys, int flag,
                                      double dt_displacement, double dt_turb_driving,
                                      particle_data *pp, gas_cell_data *cell
#ifdef GIZMO_TIMESTEP_ASSIGN_DEVICE
                                      , uint64_t active_bins_mask
#ifdef SUPER_TIMESTEP_DIFFUSION
                                      , SuperTimestepDenoms super_denoms
#endif
#endif
                                      )
{
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    (void) dt_turb_driving;
#ifdef GIZMO_TIMESTEP_ASSIGN_DEVICE
    (void) active_bins_mask;
#endif
    double ax, ay, az, ac, csnd = 0, dt = All.MaxSizeTimestep, dt_courant = 0, dt_divv = 0;
    integertime ti_step; int k; k=0;
#if defined(SUPER_TIMESTEP_DIFFUSION) && defined(GIZMO_TIMESTEP_ASSIGN_DEVICE)
    const int old_super_j = (pp[p].Type == 0) ? cell[p].Super_Timestep_j : 0;
    const MyFloat old_super_dt = (pp[p].Type == 0) ? cell[p].Super_Timestep_Dt_Explicit : (MyFloat)0;
#endif
#ifdef TRANSPORT_SUBCYCLE
    if(pp[p].Type == 0) {cell[p].Transport_Dt_Subcycle = MAX_REAL_NUMBER;}
#endif

#if defined(USE_TIMESTEP_DILATION_FOR_ZOOMS)
    /* freeze this particle's dilation factor for the step we are about to assign. Every later
       conversion of its integer step back to physical time must use this same value, so that the
       physical landing time of the step cannot mutate as the particle moves. Set here at entry so
       it covers every exit from this function. */
#ifdef GIZMO_TIMESTEP_ASSIGN_DEVICE
    const double old_dilation = pp[p].TimestepDilationFactor;
#endif
    pp[p].TimestepDilationFactor = timestep_live_dilation(p, pp);
#endif

#if defined(IO_GRADUAL_SNAPSHOT_RESTART) && defined(GIZMO_TIMESTEP_ASSIGN_HOST) // if on the first timestep of a snapshot restart, start at the lowest allowed timestep to minimize any transient effects
    if(RestartFlag == 2 && All.Ti_Current == 0) {return 2;}
#endif
#if (SINGLE_STAR_TIMESTEPPING > 0)
    pp[p].SuperTimestepFlag = 0;
    if( (pp[p].Type == 5) && pp[p].is_in_a_binary ) // candidate: need to decide whether to use super timestepping for binaries
    {
#if (SINGLE_STAR_TIMESTEPPING == 1) // to be conservative, use the semimajor axis, ie. the internal timescale is the orbital period
	    double dt_bin = pp[p].Min_Sink_OrbitalTime / (2.*M_PI); // sqrt(a^3/GM) for binary
	    if(0.03*pp[p].COM_dt_tidal>dt_bin) {pp[p].SuperTimestepFlag=2;
	    } // external timestep is appropriately larger than 'internal' timestep, so use super-timestepping routine
#else // to be more aggressive, use the instantaneous orbital timescale, ie. freefall time from the CURRENT orbital separation. This lets us super step an orbit on the close passages, even when it is affected by tides at apopase
	    double dr = pp[p].comp_dx.norm();
	    double dt_bin = sqrt(dr*dr*dr / (All.G * (pp[p].Mass + pp[p].comp_Mass)));
        if(0.005*pp[p].COM_dt_tidal>dt_bin) {pp[p].SuperTimestepFlag=2;} // external timestep is appropriately larger than 'internal' timestep, so use super-timestepping routine [constant here stricter for more aggressive routine]
#endif
    }
#endif



#if defined(SPECIAL_POINT_MOTION)
    {
#ifdef SPECIAL_POINT_WEIGHTED_MOTION
        if(pp[p].Type != SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES)
#endif
        {
            Vec3<double> acc = pp[p].GravAccel * All.cf_a2inv;
#ifdef PMGRID
            acc += pp[p].GravPM * All.cf_a2inv;
#endif
            if(pp[p].Type==0) {
                acc += cell[p].HydroAccel;
#ifdef TURB_DRIVING
                acc += cell[p].TurbAccel;
#endif
#ifdef RT_RAD_PRESSURE_OUTPUT
                acc += cell[p].Rad_Accel;
#endif
            }
            pp[p].Acc_Total_PrevStep = acc;
        }
    }
#endif


    if(flag == 0)
    {
        ax = All.cf_a2inv * pp[p].GravAccel[0];
        ay = All.cf_a2inv * pp[p].GravAccel[1];
        az = All.cf_a2inv * pp[p].GravAccel[2];
#ifdef PMGRID
        ax += All.cf_a2inv * pp[p].GravPM[0];
        ay += All.cf_a2inv * pp[p].GravPM[1];
        az += All.cf_a2inv * pp[p].GravPM[2];
#endif

#if defined(TIDAL_TIMESTEP_CRITERION)
#if defined(RT_USE_GRAVTREE) && !defined(SINGLE_STAR_FB_RT_HEATING)
        if(pp[p].Type>0) // strictly this is better for accuracy, but not necessary
#endif
        ax = ay = az = 0.0; // we're getting our gravitational timestep criterion from the tidal tensor, but still want to do the accel criterion for other forces
#endif

        if(pp[p].Type == 0)
        {
            ax += cell[p].HydroAccel[0];
            ay += cell[p].HydroAccel[1];
            az += cell[p].HydroAccel[2];
#ifdef TURB_DRIVING
            ax += cell[p].TurbAccel[0];
            ay += cell[p].TurbAccel[1];
            az += cell[p].TurbAccel[2];
#endif
#ifdef RT_RAD_PRESSURE_OUTPUT
            ax += cell[p].Rad_Accel[0];
            ay += cell[p].Rad_Accel[1];
            az += cell[p].Rad_Accel[2];
#endif
        }

#if defined(CBE_INTEGRATOR_OWN_MESH)
        if(CBE_INTEGRATOR_MASSIVE_DOES_TYPE(pp[p].Type))
        {   /* CBE moment-flux acceleration enters the accel timestep like HydroAccel does for gas;
             * reduces to the hydro acceleration when all bases are identical isotropic Gaussians */
            double a_cbe[3]; cbe_particle_moment_accel(p, a_cbe);
            ax += a_cbe[0]; ay += a_cbe[1]; az += a_cbe[2];
        }
#endif

        ac = sqrt(ax * ax + ay * ay + az * az);	/* this is now the physical acceleration */
        *aphys = ac;
    }
    else
    {ac = *aphys;}

    if(ac == 0) {ac = 1.0e-30;}


    if(flag > 0)
    {
        /* this is the non-standard mode; use timestep to get the maximum acceleration tolerated */
        dt = flag * unit_integertime_in_physical(p, pp); /* convert dloga to physical timestep  */
        ac = 2 * All.ErrTolIntAccuracy * All.cf_atime * KERNEL_CORE_SIZE * ForceSoftening_KernelRadius_P(p, pp) / (dt * dt);
        *aphys = ac;
        return flag;
    }
    {double h_for_accel_dt = KERNEL_CORE_SIZE * ForceSoftening_KernelRadius_P(p, pp);
#if defined(CBE_INTEGRATOR_OWN_MESH)
    if(CBE_INTEGRATOR_MASSIVE_DOES_TYPE(pp[p].Type)) {h_for_accel_dt = KERNEL_CORE_SIZE * Get_Particle_Size_AGS_P(p, pp);} /* AGS particle size, not force-softening, like gas */
#endif
    if(h_for_accel_dt <= 0) {h_for_accel_dt = pp[p].Get_Particle_Size() * All.cf_atime;} /* a particle without a force softening (e.g. grains without gravity, or an element whose type changed this step before its softening was refreshed) uses the inter-particle spacing as the characteristic length scale */
    dt = sqrt(2 * All.ErrTolIntAccuracy * All.cf_atime * h_for_accel_dt / ac);}

#if (defined(ADAPTIVE_GRAVSOFT_FORGAS) || defined(ADAPTIVE_GRAVSOFT_FORALL)) && defined(GALSF) && defined(GALSF_FB_MECHANICAL)
    if(is_galsf_stellar_candidate_type(pp[p].Type, All.ComovingIntegrationOn) && (pp[p].Mass>0))
    {
        if((All.ComovingIntegrationOn)) // sort of a hack here, but acceptable in applications
        {
            double h_min = All.ForceSoftening[pp[p].Type], ags_h = DMIN(DMAX(pp[p].KernelRadius, h_min), 10.*h_min);
#ifdef ADAPTIVE_GRAVSOFT_FORALL
            ags_h = DMIN(DMAX(pp[p].AGS_KernelRadius , DMAX(pp[p].KernelRadius, h_min)) , DMAX(100.*h_min, 10.*pp[p].AGS_KernelRadius));
#endif
            dt = sqrt(2 * All.ErrTolIntAccuracy * All.cf_atime  * KERNEL_CORE_SIZE * ags_h / ac);
        }
    }
#endif


#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    double tidal_mag = pp[p].tidal_tensorps.frobenius_norm();
    if(tidal_mag != pp[p].tidal_tensor_mag_prev) { /* a new tree walk measured the tensor: refresh its fractional change since the last measurement (steps that reuse the walk's force keep the last one) */
        double tidal_mag_old = pp[p].tidal_tensor_mag_prev;
        pp[p].tidal_tensor_frac_change = (tidal_mag_old > 0) ? fabs(tidal_mag - tidal_mag_old) / (tidal_mag + tidal_mag_old) : 0;
        pp[p].tidal_tensor_mag_prev = tidal_mag;
    }
    double dt_tidalsoft = All.CourantFac * NUMDIMS * DMAX(DMAX(get_particle_timestep_in_physical(p, pp), dt), All.MinSizeTimestep) / (pp[p].tidal_tensor_frac_change + MIN_REAL_NUMBER);
    if(((1 << pp[p].Type) & (ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION)) && (pp[p].tidal_tensor_mag_prev>0 && All.Time>All.TimeBegin)) {dt = DMIN(dt, dt_tidalsoft);} // use as a timestep criterion for tidal-ags-active particles
    {
        double tt2 = pp[p].tidal_tensorps.frobenius_norm_sq();
        double tracett = pp[p].tidal_tensorps.trace(); /* compute numbers needed below */
        double H_eff = ForceSoftening_KernelRadius_P(p, pp); /* get value to calculate H we need to use in the equations below */
        /* pp[p].tidal_zeta is the raw kernel sum of this particle's last tree walk and stays unconverted until the next walk:
           a step that reuses the last walk's force (ADAPTIVE_TREEFORCE_UPDATE) still comes here, so the conversion goes into a
           local and is never stored back, which would apply it again on every such step */
        double zeta = 0;
        if(tidal_mag > 0) {zeta = pp[p].tidal_zeta * (-All.G*(H_eff-All.ForceSoftening[pp[p].Type])/(2.*NUMDIMS*tt2 - 0 * 8.*M_PI*tracett*(All.G*pp[p].Mass/pow(H_eff,NUMDIMS))));}
        pp[p].tidal_tensorps_prevstep = zeta * pp[p].tidal_tensorps; /* save for next iteration in gravtree */
    }
#endif


/* Safety factor on the two-body sink timestep. A Hermite-eligible particle divides it back out: the
   4th-order integrator tolerates the longer step that these 2nd-order-calibrated coefficients shorten. */
#ifndef SINK_TIMESTEP_SAFETY_FACTOR
#define SINK_TIMESTEP_SAFETY_FACTOR (0.3)
#endif

/* Optional factor on the tidal timestep (Config option, default 1: the tidal step is set by ErrTolIntAccuracy alone). It scales
   only the tidal-tensor estimate, not the gas self-gravity and cosmological floors below nor the dynamical time that sets the
   tree-force update cadence. */
#ifndef TIDAL_TIMESTEP_PREFAC
#define TIDAL_TIMESTEP_PREFAC (1.0)
#endif
static_assert((TIDAL_TIMESTEP_PREFAC) > 0.0 && (TIDAL_TIMESTEP_PREFAC) <= 1.0, "TIDAL_TIMESTEP_PREFAC shortens the tidal timestep: it must lie in (0,1]");

#ifdef TIDAL_TIMESTEP_CRITERION // tidal criterion obtains the same energy error in an optimally-softened Plummer sphere over ~100 crossing times as the Power 2003 criterion
    double tidal_mag_dt = pp[p].tidal_tensorps.frobenius_norm_sq();
    double dt_dynamical = sqrt(All.ErrTolIntAccuracy / (All.cf_a3inv * sqrt(tidal_mag_dt / 6))); // recovers sqrt(eta) * tdyn for a Keplerian potential
    double dt_tidal = (TIDAL_TIMESTEP_PREFAC) * dt_dynamical;
    if(pp[p].Type == 0) { // gas self-gravity timescale as a bare minimum
        double dt_selfgravity = sqrt(All.ErrTolIntAccuracy/(All.G*cell[p].Density*All.cf_a3inv));
        dt_tidal = DMIN(dt_selfgravity, dt_tidal); dt_dynamical = DMIN(dt_selfgravity, dt_dynamical);
    }
    if(All.ComovingIntegrationOn){ // floor to the dynamical time of the universe
        double rho0 = (H0_CGS*H0_CGS*(3./(8.*M_PI*GRAVITY_G_CGS))*All.cf_a3inv / UNIT_DENSITY_IN_CGS);
        double dt_hubble = sqrt(All.ErrTolIntAccuracy / (All.G * rho0));
        dt_tidal = DMIN(dt_tidal, dt_hubble); dt_dynamical = DMIN(dt_dynamical, dt_hubble);
    }
#ifdef ADAPTIVE_TREEFORCE_UPDATE
    pp[p].tdyn_step_for_treeforce = dt_dynamical; // hang onto this to decide how frequently to update the treeforce
#endif
#ifdef HERMITE_INTEGRATION
    /* divide out the second-order margin, as the two-body criterion below does. After the tree-update
       cadence above, which wants the unscaled dynamical estimate rather than the integrator's step. */
    if(eligible_for_hermite(p, pp)) {dt_tidal /= SINK_TIMESTEP_SAFETY_FACTOR;}
#endif

#if (SINGLE_STAR_TIMESTEPPING > 0)
    if(pp[p].SuperTimestepFlag>=2) {dt_tidal = (TIDAL_TIMESTEP_PREFAC) * sqrt(2*All.ErrTolIntAccuracy) * pp[p].COM_dt_tidal;} // the binary's centre-of-mass tidal step replaces the one above, so it takes the same factor
#endif
    dt=DMIN(dt,dt_tidal);
#endif

#ifdef SINGLE_STAR_TIMESTEPPING // this ensures that binaries advance in lock-step, which gives superior conservation
    if(pp[p].Type == 5)
    {
        double dt_2body = sqrt(2*All.ErrTolIntAccuracy) * SINK_TIMESTEP_SAFETY_FACTOR / (1./pp[p].Min_Sink_Approach_Time + 1./pp[p].Min_Sink_Freefall_time); // timestep is harmonic mean of freefall and approach time
#ifdef HERMITE_INTEGRATION
        if(eligible_for_hermite(p, pp)) dt_2body /= SINK_TIMESTEP_SAFETY_FACTOR;
#endif
#if (SINGLE_STAR_TIMESTEPPING > 0)
        if(pp[p].is_in_a_binary && (pp[p].SuperTimestepFlag >= 2)) //binary candidate or a confirmed binary
	    {    // First we need to construct the same 2-body timescale as above, but from the binary parameters. If this is longer than the above, there is another star that is requiring us to
	         // take a short timestep, so we better not super-timestep otherwise we risk messing up that star's integration. But if it is consistent with the above, then we can safely super-timestep
	        double Mtot=pp[p].comp_Mass+pp[p].Mass, dr=pp[p].comp_dx.norm_sq(), dv=pp[p].comp_dv.norm_sq(), dv_dot_dx=dot(pp[p].comp_dx,pp[p].comp_dv), binary_dt_2body=0;
            double r_effective = KERNEL_FAC_FROM_FORCESOFT_TO_PLUMMER * ForceSoftening_KernelRadius_P(p, pp); // plummer-equivalent softening
	        dr += r_effective*r_effective; // add in quadrature for simple softening estimate
            dr=sqrt(dr); if(dv>0) {dv=sqrt(dv);} else {dv=0;}
            double dt_2body_base = 1/(1./pp[p].Min_Sink_Approach_Time + 1./pp[p].Min_Sink_Freefall_time); // timestep is harmonic mean of freefall and approach time
	        binary_dt_2body = 1. / (dv / dr + sqrt(All.G * Mtot / (dr*dr*dr)));
	        if(fabs(binary_dt_2body - dt_2body_base)/dt_2body_base < 1e-2)
	        { // If consistent with the binary parameters, we choose a super-timestep that gives ~constant number of timesteps per orbit
                double SUPERTIMESTEPPING_NUM_STEPS_PER_ORBIT = 50;
                dt_2body = 2.*M_PI / SUPERTIMESTEPPING_NUM_STEPS_PER_ORBIT * (binary_dt_2body*2); // orbital frequency is |dr x dv| / r^2, so timestep will be inverse to this
	        } else {pp[p].SuperTimestepFlag = 0;}  // we still have to take a proper short N-body integration timestep due to a third body whose approach requires careful integration, so no super timestepping is possible
	    }
#endif
        dt = DMIN(dt, dt_2body);
#ifdef HERMITE_INTEGRATION
        if(eligible_for_hermite(p, pp)) dt *= 1.4; // gives 10^-6 energy error per orbit for a 0.9 eccentricity binary
#endif
    }
#if defined(SINGLE_STAR_FB_TIMESTEPLIMIT) && !defined(SELFGRAVITY_OFF)
    if(pp[p].Type == 0) {dt = DMIN(dt, 0.5 * All.CourantFac * DMIN(pp[p].Min_Sink_FeedbackTime, pp[p].Min_Sink_Approach_Time));}
#endif
#endif // SINGLE_STAR_TIMESTEPPING

#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
    /* Particles using the adaptive kernel radius need a kernel-size signal-speed
       timestep. Which TYPES require it depends on the active physics, so collect
       the OR of all module triggers, then apply the single AGS Courant criterion.
       Gate on AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE (the SSOT for AGS_KernelRadius/
       AGS_vsig existence), NOT on ADAPTIVE_GRAVSOFT_FORALL alone -- that flag is
       only one of several triggers (SIDM / fuzzy / CBE also need this limiter). */
    int need_agscfl = 0;
#if defined(CBE_INTEGRATOR_OWN_MESH)
    int need_cbe_agscfl = 0;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FORALL
    if(((1 << pp[p].Type) & (ADAPTIVE_GRAVSOFT_FORALL)) && (pp[p].Type > 0)) {need_agscfl = 1;}
#endif
#ifdef DM_SIDM
    if((1 << pp[p].Type) & (DM_SIDM)) {need_agscfl = 1;}
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH)
    if(CBE_INTEGRATOR_MASSIVE_DOES_TYPE(pp[p].Type))
    {
        need_agscfl = 1;
        need_cbe_agscfl = 1; /* CBE-moment-flux particle: gets the stricter factor below */
    }
#elif defined(DM_FUZZY)
    if(pp[p].Type == 1) {need_agscfl = 1;}
#endif
    if(need_agscfl)
    {
        /* make sure smoothing length of non-gas particles doesn't change too much in one timestep */
        double dt_divv = 0.1 / (MIN_REAL_NUMBER + All.cf_a2inv*fabs(pp[p].Particle_DivVel)); // with new integration accuracy in gravtree, we may not need to be super-conservative here. old code used pre-factor 0.25 here, see if we can get away with the larger value which is standard for gas below
        if(dt_divv < dt) {dt = dt_divv;}
        double dt_cour = 2. * All.CourantFac * (Get_Particle_Size_AGS_P(p, pp)*All.cf_atime) / (MIN_REAL_NUMBER + 0.5*pp[p].AGS_vsig); // can be generous here, really the signal velocity isn't that important in the collisionless case, but it is important with some of the physics above //
#if defined(CBE_INTEGRATOR_OWN_MESH)
#if defined(CBE_INTEGRATOR_RP_GAUSSIAN)
        if(need_cbe_agscfl) {dt_cour *= 0.25;} // stricter criterion for CBE moment fluxes (CBE particles only, not other AGS-CFL types) //
#else
        if(need_cbe_agscfl) {dt_cour *= 0.125;} // as above, tighter still: the top-hat face fluxes also transport second moment, through their gomega and pstress terms, and the compact-support signal speed |u|+c_x is not enough margin for those on its own //
#endif
        if(need_cbe_agscfl)
        {   /* CBE mass-depletion criterion: cap the per-basis fractional mass change per step.
             * m_eff-floor: regularize the softened basis mass as m_eff = max(m_b,
             * CBEMassEffFloor*m_cell), so a near-empty placeholder/free-slot basis
             * (m_b ~ eps*m_cell) receiving a cell-scale flux cannot force an absurdly small step,
             * while an occupied basis (m_b > f_floor*m_cell) still constrains smoothly as it gains
             * mass. Continuous (max, not a hard gate) -> no threshold chatter. Timestep-only (does
             * NOT touch the flux/update). */
            for(int b = 0; b < CBE_INTEGRATOR_NBASIS; b++)
            {
                const double m_b = pp[p].CBE_basis_moments[b][0];
                if(!(m_b > 0)) continue;
                const double m_eff = DMAX(m_b, All.CBEMassEffFloor * pp[p].Mass);
                const double rate_m = DMAX(fabs(pp[p].CBE_basis_out_rate_dt[b][0]), fabs(pp[p].CBE_basis_moments_dt[b][0]));
                if(rate_m > MIN_REAL_NUMBER) {double dt_m = 0.1 * m_eff / rate_m; if(dt_m < dt) {dt = dt_m;}}
            }
        }
#endif
        if(dt_cour < dt) {dt = dt_cour;}
    }
#endif


#ifdef DM_FUZZY
    if((pp[p].Type > 0) && (pp[p].AGS_Density > 0))
    {
        /* fuzzy DM admits longitudinal waves with group velocity =(hbar/m_dm)*k, so need a courant criterion, but because of scaling with k (like diffusion), timestep is quadratic in resolution */
        double L_particle_ags_x = Get_Particle_Size_AGS_P(p, pp) * All.cf_atime;
        double dt_cour_ags_fuzzy = 0.25 * (L_particle_ags_x*L_particle_ags_x) / All.ScalarField_hbar_over_mass; // wavespeed of resolve-able waves
        if(dt_cour_ags_fuzzy < dt) {dt = dt_cour_ags_fuzzy;}
        dt_cour_ags_fuzzy = 0.25 * L_particle_ags_x / sqrt(MIN_REAL_NUMBER + (10./9.)*pp[p].AGS_Numerical_QuantumPotential/pp[p].Mass); // wavespeed based on 'stored' sub-grid energy [can get comparable]
        if(dt_cour_ags_fuzzy < dt) {dt = dt_cour_ags_fuzzy;}
    }
#endif


#ifdef DO_FLUID_ALTSPECIES_DRAG_CALCULATION
    if(IS_PARTICLE_DRAGVALID(pp[p].Type, pp[p].FluidType))
    {
        /* a grain has no cell of its own, so the surrounding gas temperature and ionized fraction are carried onto
           it and the composition estimated from them */
        csnd = gas_soundspeed2_around_grain(pp[p].Gas_Temperature, pp[p].Gas_fion);
        csnd += (pp[p].Gas_Velocity - pp[p].Vel).norm_sq();
#if defined(DO_FLUID_DRAG_CALCULATION_WITHBFIELDS)
        csnd += pp[p].Gas_B.norm_sq() / (2.0 * pp[p].Gas_Density + MIN_REAL_NUMBER);
#endif
        csnd = sqrt(csnd);
        double L_particle = pp[p].Get_Particle_Size();
        dt_courant = 0.5 * All.CourantFac * (L_particle*All.cf_atime) / csnd;
#if defined(GRAIN_BACKREACTION) || defined(CBE_INTEGRATOR_DUST)
        if(6.*pp[p].Grain_AccelTimeMin < dt_courant) {dt_courant = 6.*pp[p].Grain_AccelTimeMin;}
#endif
#if defined(GRAIN_LORENTZFORCE) && defined(GRAIN_RDI_TESTPROBLEM)
        if(All.Grain_Charge_Parameter != 0) {double bmag = pp[p].Gas_B.norm_sq();
            if(bmag>0) {double dt_gyro = 1. / ((All.Grain_Charge_Parameter*sqrt(1.)/((All.Grain_Internal_Density/UNIT_DENSITY_IN_CGS)*(All.Grain_Size_Max/UNIT_LENGTH_IN_CGS))) * DMIN(100.,pow(All.Grain_Size_Max/pp[p].Grain_Size,2)) * sqrt(bmag)); if(dt_gyro>0 && dt_gyro<dt_courant) {dt_courant=dt_gyro;}}} /* this gives t_Lorentz in code units; sqrt[1] reflects expected unity mean density definition, hard-coded for rdi testproblem options here */
#endif
#ifdef PIC_MHD
        if(pp[p].MHD_PIC_SubType>=3)
        {
            double lorentz_units = UNIT_B_IN_GAUSS * UNIT_VEL_IN_CGS * (ELECTRONCHARGE_CGS/(PROTONMASS_CGS*C_LIGHT_CGS)) / (UNIT_VEL_IN_CGS/UNIT_TIME_IN_CGS); // code velocity to CGS and B to Gauss, times base units e/(mp*c), then convert 'back' to code-units acceleration
            double reduced_C = PIC_SPEEDOFLIGHT_REDUCTION * C_LIGHT_CODE, charge_to_mass_ratio_dimensionless = All.PIC_Charge_to_Mass_Ratio;
#ifdef PIC_MHD_NEW_RSOL_METHOD
            lorentz_units *= PIC_SPEEDOFLIGHT_REDUCTION; // the rsol enters by slowing down the forces here, acts as a unit shift for time
#endif
            double B2=(pp[p].Gas_B * All.cf_a2inv).norm_sq(), beta2=(pp[p].Vel * (1.0/(All.cf_atime*reduced_C))).norm_sq(); /* get magnitude and unit vector for B, and vector beta [-true- beta here] */
            double gamma_lorentz = 1./sqrt(DMAX(1.-DMAX(DMIN(beta2,1.),0.),MIN_REAL_NUMBER)); // calculate lorentz factor (with safety factors included to prevent accidental nan here //
            double dt_courant_pic = 0.5 / ((charge_to_mass_ratio_dimensionless/gamma_lorentz) * sqrt(B2) * lorentz_units); /* dt = 0.5/omega_gyro*/
            if(dt_courant_pic < dt_courant) dt_courant = dt_courant_pic;
        }
#endif
        if(dt_courant < dt) dt = dt_courant;
    }
#ifdef GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION
    if(pp[p].Type>-1) {double dt_inj = 0.1 * pp[p].KernelRadius / C_LIGHT_CODE_REDUCED; if(pp[p].Type==4) {dt_inj*=0.25;} if(dt_inj < dt) {dt = dt_inj;}}
#endif
#endif


    if((pp[p].Type == 0) && (pp[p].Mass > 0))
        {
            csnd = 0.5 * cell[p].MaxSignalVel ;
            double L_particle = pp[p].Get_Particle_Size();
            dt_courant = timestep_gas_courant(p, L_particle, pp, cell);
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
            double m_cbe = 0;
            for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++)
                m_cbe += DMAX(cell[p].CBE_basis_moments[kb][0], 0.0);
            if(m_cbe > 0) {
#ifdef CBE_INTEGRATOR_RP_GAUSSIAN
                const double cbe_courant_fac = 0.25;
#else
                const double cbe_courant_fac = 0.125;
#endif
                if(cell[p].CBE_MaxSignalVel > 0) {
                    const double dt_cbe = 2.0 * All.CourantFac * cbe_courant_fac
                                        * (L_particle * All.cf_atime) / cell[p].CBE_MaxSignalVel;
                    dt_courant = DMIN(dt_courant, dt_cbe);
                }
                for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) {
                    const double m_eff = DMAX(cell[p].CBE_basis_moments[kb][0],
                                              All.CBEMassEffFloor * m_cbe);
                    const double rate = cell[p].CBE_basis_out_mass_dt[kb];
                    if(rate > MIN_REAL_NUMBER)
                        dt_courant = DMIN(dt_courant, 0.1 * m_eff / rate);
                }
            }
#endif
            if(dt_courant < dt) dt = dt_courant;
#ifdef GENERAL_RELATIVITY
            {
                /* (the C/C++ GR code also limited the change of the conserved energy tau per step to 10% of tau: removed, since with the Courant limit
                   and the limit below it binds only in a handful of cell-steps and no test changes without it) */
                const struct gr_metric *gr = &(cell[p].gr);
                Vec3<double> vphys = Vphys(pp[p].Vel, gr);
                double rho = gr_get_primitive_density(cell[p].Density, pp[p].Vel, gr, gr->limiter);
                double hstar = 1.0 + cell[p].InternalEnergy + cell[p].Pressure/rho;
                double Wl = lorentz_factor(gr->gamma, vphys, gr->limiter);
                /* (not in the C/C++ GR code) where the internal energy is a small part of the energy of the cell (fast or cold
                   flows), the inversion amplifies the error of the conserved variables in u by ~ tau/(rho0 u): the conserved update of the first-order
                   sub-steps (the half-kicks and the drift prediction) then drains u until no positive u exists for the given D, S_j (tau < tau_min).
                   The limit below bounds that error. */
                /* energy consistency of the first-order sub-steps: the conserved variables are advanced linearly, so the kinetic energy recovered
                   from S + dS exceeds the work v.dS by ~ (1/2) rho0 h* W^3 dv^2 (W^3 along v), which the inversion takes from the internal energy;
                   with dv = |a| dt (a = the coordinate dv/dt of the last kick) this is at most GR_TIMESTEP_ENERGY_FRAC of rho0 u.
                   Not applied where the inversion of a kick found no admissible u (tau < tau_min) and kept the previous one (gr_kick_impl): that u carries
                   no information, and a limit ~ sqrt(u) would shrink the step without bound while a drain of u goes on.
                   Not applied to test particles (GR_TEST_PARTICLE: geodesics, no hydro; their u is a placeholder) */
#ifndef GR_TEST_PARTICLE
                if((ac > MIN_REAL_NUMBER) && (cell[p].InternalEnergy > 0) && (cell[p].InversionKeptU == 0))
                    {dt = DMIN(dt, sqrt(2.*GR_TIMESTEP_ENERGY_FRAC*cell[p].InternalEnergy/(hstar*Wl*Wl*Wl))/ac);}
#endif
            }
#endif
#ifdef EOS_ELASTIC
            if(solid_material_is_elastic(cell[p].CompositionType) && cell[p].ElasticFiniteVolumeTimestep > 0) /* the solids' finite-volume step limit (constants.h) */
            {
                double dt_finite_volume = ELASTIC_FINITE_VOLUME_COURANT * cell[p].ElasticFiniteVolumeTimestep;
                if(dt_finite_volume < dt) {dt = dt_finite_volume;}
            }
#endif

#ifdef MHD_BATTERY_MECHANISMS
            /* The battery builds a field out of nothing, at a rate set by the thermodynamic
               gradients rather than by anything the hydro timestep knows about, so the Courant
               condition does not see it. Resolve the time the source takes to change the field
               it is building. The floor on the numerator matters: while the field grows linearly
               from zero, |B|/|dB/dt| IS the elapsed time, so the bare ratio would drive the step
               to zero at the start of a run for a field far too weak to matter. Adding a small
               dimensionless fraction of the thermal pressure stops that, and is negligible once
               the field carries any dynamical weight. */
            if(cell[p].DtB_battery_magnitude > MIN_REAL_NUMBER)
            {
                const double eta_battery = 0.03;      /* fraction of the field-doubling time per step */
                const double eps_battery = 1.0e-4;    /* dimensionless floor, in units of the thermal pressure */
                const double b_sq = (cell[p].Bfield() * All.cf_a2inv).norm_sq(); /* physical, matching the stored rate */
                const double p_thermal = cell[p].Pressure * All.cf_a3inv;
                const double dt_battery = eta_battery * sqrt(b_sq + eps_battery * p_thermal)
                                          / cell[p].DtB_battery_magnitude;
                if(dt_battery < dt) {dt = dt_battery;}
            }
#endif

            double dt_prefac_diffusion = timestep_diffusion_prefactor();
#ifdef SUPER_TIMESTEP_DIFFUSION
            double dt_superstep_explicit = 1.e10 * dt;
#endif



#ifdef CONDUCTION
            if(cell[p].Kappa_Conduction > 0) /* no conductivity means no conduction constraint at all; without this test the regularizer below stands in for the zero and returns a finite limit that is not physical. A real conductivity at low density genuinely does demand a short step, so that case is left alone */
            {
                double L_cond_inv = sqrt(cell[p].Gradients.InternalEnergy[0]*cell[p].Gradients.InternalEnergy[0] +
                                         cell[p].Gradients.InternalEnergy[1]*cell[p].Gradients.InternalEnergy[1] +
                                         cell[p].Gradients.InternalEnergy[2]*cell[p].Gradients.InternalEnergy[2]) / cell[p].InternalEnergy;
                double L_cond = DMAX(L_particle , 1./(L_cond_inv + 1./L_particle)) * All.cf_atime;
                double dt_conduction = dt_prefac_diffusion * L_cond*L_cond / (MIN_REAL_NUMBER + cell[p].Kappa_Conduction);
                // since we use CONDUCTIVITIES, not DIFFUSIVITIES, we need to add a power of density to get the right units //
                dt_conduction *= cell[p].Density * All.cf_a3inv;
#ifdef SUPER_TIMESTEP_DIFFUSION
                if(dt_conduction < dt_superstep_explicit) dt_superstep_explicit = dt_conduction; // explicit time-step
                double dt_advective = dt_conduction * DMAX(1,DMAX(L_particle , 1/(MIN_REAL_NUMBER + L_cond_inv))*All.cf_atime / L_cond);
                if(dt_advective < dt) dt = dt_advective; // 'advective' timestep: needed to limit super-stepping
#else
                if(dt_conduction < dt) dt = dt_conduction; // normal explicit time-step
#endif
            }
#endif


/* No battery-specific CFL: the battery EMF is a SOURCE, not a self-feedback
   growth mode. Pure source dB/dt = const integrates as a linear ramp -- no
   intrinsic stability constraint. Once B grows to dynamically-relevant
   values, the existing MaxSignalVel-driven CFL just below picks up the
   Alfven speed and limits dt naturally. An energy-fraction limiter on the
   battery contribution to dB/dt is applied per-cell in
   hydro_toplevel.cc::out2particle_hydra, which is the right place
   (limits |dE_mag|/dt, not |B|/dt). */

#ifdef MHD_NON_IDEAL
            {
                double b_grad = 0, b_mag = 0;
                for(int k=0;k<3;k++)
                {
                    b_grad += cell[p].Gradients.B[k].norm_sq();
                    b_mag += cell[p].Bfield_component(k) * cell[p].Bfield_component(k);
                }
                double L_cond_inv = MIN_REAL_NUMBER + sqrt(b_grad / (MIN_REAL_NUMBER + b_mag));
                double L_cond = DMAX(0.5*L_particle , DMIN(L_particle , 1./(L_cond_inv + 1./L_particle))) * All.cf_atime;
                L_cond = DMIN( L_particle , DMAX(1./L_cond_inv, 0.5*L_particle) ) * All.cf_atime; // more conservative estimator - may be needed sometimes to deal accurately with steep local gradients //
                double diff_coeff = fabs(cell[p].Eta_MHD_OhmicResistivity_Coeff) + fabs(cell[p].Eta_MHD_HallEffect_Coeff) + fabs(cell[p].Eta_MHD_AmbiPolarDiffusion_Coeff);
                double dt_conduction = dt_prefac_diffusion * L_cond*L_cond / (MIN_REAL_NUMBER + diff_coeff);
#if defined(MHD_NON_IDEAL_EVOLVED_FLUX)
                if(diff_coeff > 0)
                {   /* the evolved non-ideal field propagates at the reduced speed of light: a Courant condition. The larger diffusive
                       step above is taken instead only where the field relaxes to the standard non-ideal value within that step: the
                       slowest (transverse) relaxation exponent over it, c~^2 dt (eta_O+eta_A)/eta_NI^2, must be large (residual < e^-10).
                       There the evolved solver reproduces the standard one; elsewhere the explicit coupling needs the Courant step. */
                    double dt_nonideal = All.CourantFac * (L_particle*All.cf_atime) / MHD_NON_IDEAL_REDUCED_C_CODE;
                    double eta_OA = fabs(cell[p].Eta_MHD_OhmicResistivity_Coeff) + fabs(cell[p].Eta_MHD_AmbiPolarDiffusion_Coeff), eta_H = cell[p].Eta_MHD_HallEffect_Coeff;
                    double relax_exponent = MHD_NON_IDEAL_REDUCED_C_CODE * MHD_NON_IDEAL_REDUCED_C_CODE * dt_conduction * eta_OA / (MIN_REAL_NUMBER + eta_OA*eta_OA + eta_H*eta_H);
                    if((dt_conduction > dt_nonideal) && (relax_exponent >= 10.)) {dt_nonideal = dt_conduction;}
                    if(dt_nonideal < dt) {dt = dt_nonideal;}
                }
#elif defined(SUPER_TIMESTEP_DIFFUSION)
                if(dt_conduction < dt_superstep_explicit) dt_superstep_explicit = dt_conduction; // explicit time-step
                double dt_advective = dt_conduction * DMAX(1,DMAX(L_particle , 1/(MIN_REAL_NUMBER + L_cond_inv))*All.cf_atime / L_cond);
                if(dt_advective < dt) dt = dt_advective; // 'advective' timestep: needed to limit super-stepping
#else
                if(dt_conduction < dt) dt = dt_conduction; // normal explicit time-step
#endif
            }
#endif


#ifdef COSMIC_RAY_FLUID
            int k_CRegy;
            for(k_CRegy=0;k_CRegy<N_CR_PARTICLE_BINS;k_CRegy++)
            {
                if(Get_Gas_CosmicRayPressure(p, k_CRegy, cell) > 1.0e-20)
                {
                    int explicit_timestep_on, cr_diffusion_opt = 1;
                    double CRPressureGradScaleLength = Get_CosmicRayGradientLength(p,k_CRegy, pp, cell);
                    double L_cr_weak; L_cr_weak = CRPressureGradScaleLength;
                    double kappa_cr_eff = fabs(cell[p].CosmicRayDiffusionCoeff[k_CRegy]);
                    kappa_cr_eff *= cosmicrayfluid_rsol_corrfac(k_CRegy); // account for RSOL factor as it actually appears in the flux eqn in code units with this RSOL form
                    double L_cr_strong = DMAX(L_particle*All.cf_atime , 1./(1./CRPressureGradScaleLength + 1./(L_particle*All.cf_atime)));
                    double coeff_inv = 0.67 * L_cr_strong * dt_prefac_diffusion / (1.e-33 + kappa_cr_eff * (GAMMA_COSMICRAY(k_CRegy)-1.));
                    double dt_conduction =  L_cr_strong * coeff_inv; /* true diffusion requires the stronger timestep criterion be applied */
                    explicit_timestep_on = 1;
#if (CRFLUID_DIFFUSION_MODEL < 0)
                    dt_conduction = L_cr_weak * coeff_inv; /* streaming allows weaker timestep criterion because it's really an advection equation */
                    explicit_timestep_on = 0;
#endif
#ifdef GALSF
                    /* for multi-physics problems, we will use a more aggressive timestep criterion
                     based on whether or not the cosmic ray physics are relevant for what we are modeling */
                    if((cell[p].CosmicRayEnergy[k_CRegy]==0)||(cell[p].DtCosmicRayEnergy[k_CRegy]==0))
                    {
                        dt_conduction = 10. * dt;
                    } else {
                        double delta_cr = dt_conduction*fabs(cell[p].DtCosmicRayEnergy[k_CRegy]);
                        double dL_cr = CRPressureGradScaleLength / (L_particle*All.cf_atime);
                        double thres_dL = 2., thres_egy = 1.e-3;
                        if(cr_diffusion_opt==1) {thres_dL = 1.; thres_egy = 1.e-2;}
                        if((dL_cr > thres_dL) || (delta_cr < thres_egy*cell[p].CosmicRayEnergy[k_CRegy]))
                        {
                            double dt_weak = DMIN(L_cr_weak*coeff_inv , (delta_cr + 1.e-4*cell[p].CosmicRayEnergy[k_CRegy])/fabs(cell[p].DtCosmicRayEnergy[k_CRegy]));
                            if((dL_cr > thres_dL+1.) && (delta_cr < 0.1*thres_egy*cell[p].CosmicRayEnergy[k_CRegy])) {dt_conduction = dt_weak; explicit_timestep_on = 0;}
                        }
                    }
#endif
#ifdef SUPER_TIMESTEP_DIFFUSION
                    if(explicit_timestep_on==1)
                    {
                        if(dt_prefac_diffusion > 1) {dt_conduction *= 0.5;}
                        if(dt_conduction < dt_superstep_explicit) dt_superstep_explicit = dt_conduction; // explicit time-step
                        double dt_advective = dt_conduction * DMAX(1 , DMAX(L_cr_strong,L_cr_weak)/L_cr_strong);
                        if(dt_advective < dt) dt = dt_advective; // 'advective' timestep: needed to limit super-stepping
                    } else {
                        if(dt_conduction < dt) dt = dt_conduction; // this is an advective timestep and super-stepping doesn't apply
                    }
#else
                    double cr_m1_speed = CRFLUID_REDUCED_C_CODE(k_CRegy); // pull for use below
                    if(cr_diffusion_opt==1)
                    {
                        if(cell[p].CosmicRayEnergy[k_CRegy] > 0)
                        {
                            double dt_courant_CR = cosmic_ray_transport_dt_impl(p, k_CRegy, L_particle, pp, cell);
                            dt_conduction = dt_courant_CR; // per TK, strictly enforce this timestep //
                        } else {dt_conduction=10.*dt;}
                    } else {
                        double dt_courant_CR = cosmic_ray_courant_dt_impl(L_particle, cr_m1_speed);
                        dt_conduction = dt_courant_CR; // per TK, strictly enforce this timestep //
                    }
                    if(dt_conduction < dt) {
#ifdef TRANSPORT_SUBCYCLE
                        cell[p].Transport_Dt_Subcycle = DMIN(cell[p].Transport_Dt_Subcycle, dt_conduction);
                        double dt_max_hydro = TRANSPORT_SUBCYCLE * dt_conduction;
                        if(dt_max_hydro < dt) {dt = dt_max_hydro;}
#else
                        dt = dt_conduction; // normal explicit time-step
#endif
                    }
#endif
                }
            }
#endif


#if defined(RADTRANSFER) && (!defined(CBE_INTEGRATOR_RADIATION) || defined(CBE_INTEGRATOR_ON_GAS_MESH))
            {
#if defined(CBE_INTEGRATOR_RADIATION)
                double dt_rad=timestep_radiation_courant(p, L_particle, pp, cell);
                dt_courant=dt_rad;
#if defined(RT_CHEM_PHOTOION) && defined(RT_TIMESTEP_LIMIT_RECOMBINATION)
                double ne_cgs=cell[p].Density*All.cf_a3inv*UNIT_DENSITY_IN_NHCGS;
                double dt_recombination=All.CourantFac*(3.3e12/ne_cgs)/UNIT_TIME_IN_CGS;
                double dE_dt=0; for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) dE_dt+=cell[p].CBE_Rad_moments_dt[RT_FREQ_BIN_H0][kb][0];
                double dt_change=1.e10*dt;
                if(cell[p].Rad_E_gamma[RT_FREQ_BIN_H0]>0&&fabs(dE_dt)>0) dt_change=cell[p].Rad_E_gamma[RT_FREQ_BIN_H0]/fabs(dE_dt);
                dt_recombination=DMIN(DMAX(dt_recombination,dt_change),DMAX(dt_courant,dt_rad));
                if(dt_recombination<dt_rad) dt_rad=dt_recombination;
#endif
#else
#ifdef SUPER_TIMESTEP_DIFFUSION
                double dt_rad = timestep_radiation_transport(p, dt, L_particle, csnd, dt_prefac_diffusion, &dt_courant, &dt_superstep_explicit, pp, cell);
#else
                double dt_rad = timestep_radiation_transport(p, dt, L_particle, csnd, dt_prefac_diffusion, &dt_courant, NULL, pp, cell);
#endif
#endif
                if(dt_rad < dt) {
#ifdef TRANSPORT_SUBCYCLE
                    cell[p].Transport_Dt_Subcycle = DMIN(cell[p].Transport_Dt_Subcycle, dt_rad);
                    /* limit hydro dt so the subcycle cap is never exceeded, while allowing subcycling speedup */
                    double dt_max_hydro = (TRANSPORT_SUBCYCLE - 0.5) * dt_rad; /* -0.5 safety margin for rounding */
                    if(dt_max_hydro < dt) {dt = dt_max_hydro;}
#else
                    dt = dt_rad; // set the actual radiation timestep!
#endif
                }
            }
#endif // RADTRANSFER


#ifdef VISCOSITY
            if((cell[p].Eta_ShearViscosity != 0) || (cell[p].Zeta_BulkViscosity != 0)) /* no viscosity means no viscous constraint: same stand-in-regularizer trap as the conduction step above */
            {
                int kv1; double dv_mag=0,v_mag=1.0e-33;
                v_mag += pp[p].Vel.norm_sq();
                double dv_mag_all = 0.0;
                for(kv1=0;kv1<3;kv1++)
                {
                    double dvmag_tmp = cell[p].Gradients.Velocity[kv1].norm_sq();
                    dv_mag += dvmag_tmp /DMAX(pp[p].Vel[kv1]*pp[p].Vel[kv1],0.01*v_mag);
                    dv_mag_all += dvmag_tmp;
                }
                dv_mag = sqrt(DMAX(dv_mag, dv_mag_all/v_mag));
                double L_visc = DMAX(L_particle , 1. / (dv_mag + 1./L_particle)) * All.cf_atime;
                double visc_coeff = sqrt(cell[p].Eta_ShearViscosity*cell[p].Eta_ShearViscosity + cell[p].Zeta_BulkViscosity*cell[p].Zeta_BulkViscosity);
                double dt_viscosity = 0.25 * L_visc*L_visc / (1.0e-33 + visc_coeff) * cell[p].Density * All.cf_a3inv;
                // since we use VISCOSITIES, not DIFFUSIVITIES, we need to add a power of density to get the right units //
#ifdef SUPER_TIMESTEP_DIFFUSION
                if(dt_viscosity < dt_superstep_explicit) dt_superstep_explicit = dt_viscosity; // explicit time-step
                double dt_advective = dt_viscosity * DMAX(1,DMAX(L_particle , 1/(MIN_REAL_NUMBER + dv_mag))*All.cf_atime / L_visc);
                if(dt_advective < dt) dt = dt_advective; // 'advective' timestep: needed to limit super-stepping
#else
                if(dt_viscosity < dt) dt = dt_viscosity; // normal explicit time-step
#endif
            }
#endif

#if defined(GRAIN_BACKREACTION) || (defined(CBE_INTEGRATOR_DUST) && defined(CBE_INTEGRATOR_ON_GAS_MESH))
            if(6.*pp[p].Grain_AccelTimeMin < dt) {dt = 6.*pp[p].Grain_AccelTimeMin;}
#endif


#ifdef TURB_DIFFUSION
            {
#ifdef TURB_DIFF_METALS
                int k_species; double L_tdiff = L_particle * All.cf_atime; // don't use gradient b/c ill-defined pre-enrichment
                for(k_species=0;k_species<NUM_METAL_SPECIES;k_species++)
                {
                    double dt_tdiff = L_tdiff*L_tdiff / (1.0e-33 + cell[p].TD_DiffCoeff); // here, we use DIFFUSIVITIES, so there is no extra density power in the equation //
                    if(dt_tdiff < dt) dt = dt_tdiff; // normal explicit time-step
                }
#endif
            }
#endif


#if defined(DIVBCLEANING_DEDNER)
            double fac_magnetic_pressure = 1. / All.cf_atime;
            double phi_b_units = Get_Gas_PhiField_P(p, pp, cell) / ( All.cf_atime * cell[p].MaxSignalVel);
            double vA2_for_vsig = 0; // as in the fast-wavespeed scan above: no density to divide by means no magnetic contribution here, not an infinite signal speed
            if(cell[p].Density > 0) {vA2_for_vsig = fac_magnetic_pressure * (cell[p].Bfield().norm_sq() + phi_b_units*phi_b_units) / cell[p].Density;}
            double vsig1 =  sqrt( cell[p].effective_soundspeed()*cell[p].effective_soundspeed() + vA2_for_vsig );

            dt_courant = 0.8 * All.CourantFac * (All.cf_atime*L_particle) / vsig1; // 2.0 factor may be added (PFH) //
            if(dt_courant < dt) {dt = dt_courant;}
#endif

            /* make sure that the velocity divergence does not imply a too large change of density or kernel length in the step */
            double divVel = pp[p].Particle_DivVel;
            if(divVel != 0)
            {
                dt_divv = 1.5 / fabs(All.cf_a2inv * divVel);
                if(dt_divv < dt) {dt = dt_divv;}
            }


#if defined(TURB_DRIVING) && !defined(TURB_DRIVING_UPDATE_FORCE_ON_TURBUPDATE)
                /* gas cannot step larger than major updates to turbulent driving routine */
                if (dt_turb_driving > 0 && dt > dt_turb_driving) {dt = dt_turb_driving;}
#endif


#ifdef SUPER_TIMESTEP_DIFFUSION
            /* now use the timestep information above to limit the super-stepping timestep */
            {
                const int N_substeps = SuperTimestepDenoms::N_SUBSTEPS; /*!< number of sub-steps per super-timestep for super-timestepping algorithm */
#ifndef GIZMO_TIMESTEP_ASSIGN_DEVICE
                static const SuperTimestepDenoms super_denoms = make_super_timestep_denoms();
#endif

                /*!< pre-calculate the multipliers needed for the super-timestep sub-step */
                if(cell[p].Super_Timestep_j == 0) {cell[p].Super_Timestep_Dt_Explicit = dt_superstep_explicit;} // reset dt_explicit //
                const int j_idx = cell[p].Super_Timestep_j;
                double dt_superstep = 0.0;
                if(j_idx >= 0 && j_idx < N_substeps) {
                    dt_superstep = cell[p].Super_Timestep_Dt_Explicit / super_denoms.denom[j_idx];
                } else {
                    const double nu_substeps = 0.04;
                    const double j_p_super = (double)(j_idx + 1);
                    dt_superstep = cell[p].Super_Timestep_Dt_Explicit / ((nu_substeps+1) + (nu_substeps-1) * cos(M_PI * (2*j_p_super - 1) / (2*(double)N_substeps)));
                }

                double dt_touse = dt_superstep;
                if((dt <= dt_superstep)||(cell[p].Super_Timestep_j > 0))
                {
                    /* if(dt <= dt_superstep): other constraints beat our super-step, so it doesn't matter: iterate */
                    /* if(cell[p].Super_Timestep_j > 0): don't break mid-cycle, so iterate */
                    cell[p].Super_Timestep_j++; if(cell[p].Super_Timestep_j>=N_substeps) {cell[p].Super_Timestep_j=0;} /*!< increment substep 'j' and loop if it cycles fully */
                } else {
                    /* ok, j=0 and dt > dt_superstep [the next super-step matters for starting a new cycle]: think about whether to start */
                    double dt_pred = dt_superstep * All.cf_hubble_a;
                    if(dt_pred > All.MaxSizeTimestep) {dt_pred = All.MaxSizeTimestep;}
                    if(dt_pred < All.MinSizeTimestep) {dt_pred = All.MinSizeTimestep;}
                    /* convert our physical timestep into the dimensionless units of the code */
                    integertime ti_min=TIMEBASE, ti_step = (integertime) (dt_pred / All.Timebase_interval);
                    /* check against valid limits */
                    if(ti_step<=1) {ti_step=2;}
                    if(ti_step>=TIMEBASE) {ti_step=TIMEBASE-1;}
                    while(ti_min > ti_step) {ti_min >>= 1;}  /* make it a power 2 subdivision */
                    ti_step = ti_min;
                    /* now turn it into a timebin (ti_step is a power of 2 in [2, TIMEBASE/2]) */
                    int bin = 0;
                    for(integertime ts_bin = ti_step; ts_bin > 1; ts_bin >>= 1) {++bin;}
                    int binold = pp[p].TimeBin;
                    if(bin > binold)  /* timestep wants to increase: check whether it wants to move into a valid timebin */
                    {
#ifdef GIZMO_TIMESTEP_ASSIGN_DEVICE
                        while(((active_bins_mask >> bin) & 1ULL) == 0 && bin > binold) {bin--;} /* make sure the new step is synchronized */
#else
                        while(TimeBinActive[bin] == 0 && bin > binold) {bin--;} /* make sure the new step is synchronized */
#endif
                    }
                    /* now convert this -back- to a physical timestep */
                    double dt_allowed = GET_INTEGERTIME_FROM_TIMEBIN(bin) * unit_integertime_in_physical(-1, pp);
                    if(dt_superstep > 1.5*dt_allowed)
                    {
                        /* the next allowed timestep [because of synchronization] is not big enough to fit the 'big step'
                            part of the super-stepping cycle. rather than 'waste' our timestep which will knock us into a
                            lower bin and defeat the super-stepping, we simply take the -safe- explicit timestep and
                            wait until the desired time-bin synchs up, so we can super-step */
                        dt_touse = dt_superstep_explicit; // use the safe [normal explicit] timestep and -do not- cycle j //
                    } else {
                        /* ok, we can jump up in bins to use our super-step; begin the cycle! */
                        cell[p].Super_Timestep_j++; if(cell[p].Super_Timestep_j>=N_substeps) {cell[p].Super_Timestep_j=0;}
                    }
                }
                if(dt < dt_touse) {dt = dt_touse;} // set the actual timestep [now that we've appropriately checked everything above] //
            }
#endif

#ifdef NUCLEAR_NETWORK
            /* nuclear burning timestep limiter: the ODE solver handles stiffness internally
               via subcycling, and the energy cap in nuclear.cc prevents runaway injection.
               only limit the hydro timestep if the actual energy deposited last step was a
               significant fraction of the internal energy (> 10%), to improve operator-split accuracy. */
            if(cell[p].NuclearEnergyGenerationRate != 0 && cell[p].InternalEnergy > 0) {
                double de_last = fabs(cell[p].NuclearEnergyGenerationRate) * dt; /* approx energy change at current dt */
                if(de_last > 0.5 * cell[p].InternalEnergy) { /* would change u by >50% */
                    double dt_nuclear = 0.5 * cell[p].InternalEnergy / fabs(cell[p].NuclearEnergyGenerationRate);
                    if(dt_nuclear > 0 && dt_nuclear < dt) dt = dt_nuclear;
                }
            }
#endif

        } // closes if(pp[p].Type == 0) [gas particle check] //

#ifdef GALSF_RESOLVEDISM_PHOTOION_PER_DIRECTION /* the solve of this step precedes the assignment, so its marks are above Ti_Current */
    if(pp[p].Type == 0 && All.PhotoionMaxTimestep > 0) {if(cell[p].PhotoionizedUntil > All.Ti_Current) {dt = DMIN(dt, All.PhotoionMaxTimestep / UNIT_TIME_IN_YR);}}
#endif


#if defined(DM_SIDM)
    /* Reduce time-step if this particle got interaction probabilities > 0.2 during the last time-step */
    if((1 << pp[p].Type) & (DM_SIDM))
    {
        if(pp[p].dtime_sidm > 0) {if(pp[p].dtime_sidm < dt) {dt = pp[p].dtime_sidm;}}
        if(dt > 0)
        {
            double p_target = 0.2; // desired maximum probability per timestep
            double vsig_fac = pp[p].AGS_vsig*All.cf_atime/sqrt(3.);
            Vec3<double> dV = {vsig_fac, vsig_fac, vsig_fac}; // convert signal vel to velocity dispersion for estimating rates
#ifdef GRAIN_COLLISIONS
            double p_dt = prob_of_grain_interaction(pp[p].Mass, pp[p].Grain_Size, 0., pp[p].AGS_KernelRadius, pp[p].AGS_KernelRadius, dV, dt, p, pp); // probability of interacting with another grain super-particle well within kernel, assuming same mass, H, and V~signalvel, for current timestep dt
#else
            double p_dt = prob_of_interaction(pp[p].Mass, pp[p].Mass, 0., pp[p].AGS_KernelRadius, pp[p].AGS_KernelRadius, dV, dt); // probability of interacting with another DM particle well within kernel, assuming same mass, H, and V~signalvel, for current timestep dt
#endif
            if(p_dt > p_target) {dt *= p_target / p_dt;}
        }
    }
#endif


    // add a 'stellar evolution timescale' criterion to the timestep, to prevent too-large jumps in feedback //
#if defined(GIZMO_TIMESTEP_STELLAR_AGE) && (defined(GIZMO_TIMESTEP_ASSIGN_HOST) || defined(GIZMO_TIMESTEP_STELLAR_AGE_DEVICE))
    if(is_galsf_stellar_candidate_type(pp[p].Type, All.ComovingIntegrationOn) && (pp[p].Mass>0))
    {
#ifdef GIZMO_TIMESTEP_STELLAR_AGE_DEVICE
        double star_age = evaluate_stellar_age_Gyr_core(p, pp);
#else
        double star_age = evaluate_stellar_age_Gyr(p);
#endif
        double dt_stellar_evol;
        dt_stellar_evol = DMAX(2.0e-4, star_age/250.); // restrict to small steps for young stars //
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
#if defined(GALSF_FB_MECHANICAL_SNE_SPAWN)
        double mcorr = 1.e-4 * (pp[p].Mass*UNIT_MASS_IN_SOLAR) / 0.1; // expectation of ()/X SNe per timestep -- here 0.1
        if(star_age > 0.044) {mcorr *= 0.02;} // into Ia regime, lower SNR means we can substantially relax this mass-dependent criterion
        if(mcorr > 1) {dt_stellar_evol /= DMIN(mcorr, 100.);} // don't use - ok to have multiple at low-res, but don't want too-big a jump or miss key stellar evolution
#endif
/* // below not necessary with newer code, can be safely skipped for optimization //
        double mcorr = 1.e-4 * (pp[p].Mass*UNIT_MASS_IN_SOLAR) / 0.1; // expectation of ()/X SNe per timestep -- here 0.1
        if(star_age > 0.044) {mcorr *= 0.02;} // into Ia regime, lower SNR means we can substantially relax this mass-dependent criterion
        if(mcorr > 1) {dt_stellar_evol /= DMIN(mcorr, 10.);} // don't use - ok to have multiple at low-res, but don't want too-big a jump or miss key stellar evolution
*/
#else
        double mcorr = 1.e-5 * (pp[p].Mass*UNIT_MASS_IN_SOLAR);
        if(mcorr < 1 && mcorr > 0) {dt_stellar_evol /= mcorr;}
#endif
        if(dt_stellar_evol < 1.e-6) {dt_stellar_evol = 1.e-6;}
        dt_stellar_evol /= (UNIT_TIME_IN_GYR); // convert to code units //
#ifdef STELLAR_DILATION_LOCAL_FRAME
        /* Stellar evolution and feedback run on the undilated physical clock. */
        dt_stellar_evol *= timestep_dilation_factor(p, pp);
#endif
        if(dt_stellar_evol>0) {if(dt_stellar_evol<dt) {dt = dt_stellar_evol;}}
    }
#endif
#if defined(GALSF_RESOLVEDISM) && defined(GALSF_FB_MECHANICAL)
    if(pp[p].StarIdx > 0 && All.MaxStellarTimestep > 0) { /* living single stars: a cap in physical time, not a step to the death */
        double dt_star = All.MaxStellarTimestep / UNIT_TIME_IN_YR;
#ifdef STELLAR_DILATION_LOCAL_FRAME
        dt_star *= timestep_dilation_factor(p, pp);
#endif
#ifdef GIZMO_TIMESTEP_ASSIGN_DEVICE
        if(dt > dt_star) { /* the star's state is in its record, which this kernel does not hold: replay on the host */
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
            pp[p].TimestepDilationFactor = old_dilation;
#endif
#ifdef SUPER_TIMESTEP_DIFFUSION
            if(pp[p].Type == 0) {cell[p].Super_Timestep_j = old_super_j; cell[p].Super_Timestep_Dt_Explicit = old_super_dt;}
#endif
            return -1;
        }
#else
        if(dt > dt_star && single_star_is_alive(p)) {dt = dt_star;}
#endif
    }
#endif


#if defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM) && defined(GIZMO_TIMESTEP_ASSIGN_HOST)
    if(is_particle_a_special_zoom_target(p))
    {
        double dt_special_max = 1000./UNIT_TIME_IN_YR; // set a maximum physical timestep to prevent this centering from jumping
        if(dt > dt_special_max) {dt = dt_special_max;}
    }
#endif


#if defined(SINK_PARTICLES) && defined(GIZMO_TIMESTEP_ASSIGN_HOST)
    if(pp[p].Type == 5)
    {
#if !defined(SINGLE_STAR_SINK_DYNAMICS) && defined(GALSF)
      double dt_accr = 4.2e5 / UNIT_TIME_IN_YR; // this is the 1% of Salpeter timescale; not relevant for low radiative efficiency
#else
      double dt_accr = All.MaxSizeTimestep;
#endif
        if(pp[p].Sink_Mdot > 0 && pp[p].Sink_Mass > 0 && All.Time > All.TimeBegin)
        {
#if (defined(SINK_GRAVCAPTURE_GAS) || defined(SINK_WIND_KICK)) && !defined(SINGLE_STAR_SINK_DYNAMICS)
            /* really want prefactor to be ratio of median gas mass to sink mass */
            dt_accr = 0.001 * DMAX(pp[p].Sink_Mass, All.MaxMassForParticleSplit) / pp[p].Sink_Mdot;
#if defined(SINK_WIND_KICK)
            dt_accr *= DMAX(0.1, All.Sink_accreted_fraction);
#endif
#else
            dt_accr = 0.1 * DMIN(pp[p].Sink_Mass, All.MaxMassForParticleSplit) / pp[p].Sink_Mdot;
#endif
#ifdef SINGLE_STAR_FB_JETS
            dt_accr = DMIN(dt_accr, target_mass_for_wind_spawning(p) / pp[p].Sink_Mdot);
#endif
        } // if(pp[p].Sink_Mdot > 0 && pp[p].Sink_Mass > 0)
#if defined(FIRE_BHS)
        double dt_evol = 4.2e5 / UNIT_TIME_IN_YR; // totally arbitrary hard-coding here //
#ifdef TURB_DRIVING
        if(dt_evol > 1.e-3*st_return_mode_correlation_time()) {dt_evol=1.e-3*st_return_mode_correlation_time();}
#endif
        if(dt_accr > dt_evol) {dt_accr=dt_evol;}
#endif
        if(dt_accr > 0 && dt_accr < dt) {dt = dt_accr;}

        double dt_ngbs = 4.1 * get_physical_timestep_from_timebin(pp[p].Sink_TimeBinGasNeighbor, p, pp); /* standard wakeup-type threshold: use this by default here, unless dynamical interaction important (e.g. back-rx term from oscillation of sink c-o-m, which is important for single-sink sims */
        if(dt_ngbs > 0) {dt_ngbs = DMAX(dt_ngbs, All.MinSizeTimestep);} /* neighbours on steps below the floor only exist while a snapshot restart ramps everything up from its smallest step (IO_GRADUAL_SNAPSHOT_RESTART); that ramp, not this limiter, holds the sink's step down then */
        if(dt > dt_ngbs && dt_ngbs > 0) {dt = 1.01 * dt_ngbs; }

#if defined(SINGLE_STAR_TIMESTEPPING)
	    if(pp[p].DensityAroundParticle > 0)
	    {
            double eps = DMAX( KERNEL_CORE_SIZE*ForceSoftening_KernelRadius_P(p, pp), pp[p].Sink_dr_to_NearestGasNeighbor);
#ifdef SINK_GRAVCAPTURE_FIXEDSINKRADIUS
            eps = DMAX(eps, pp[p].SinkRadius);
#endif
            if(eps < MAX_REAL_NUMBER) {eps = DMAX(pp[p].Get_Particle_Size(), eps);} else {eps = pp[p].Get_Particle_Size();}
#if (ADAPTIVE_GRAVSOFT_FORALL & 32)
            eps = DMAX(eps, KERNEL_CORE_SIZE*pp[p].AGS_KernelRadius);
#endif
            double dt_ff = sqrt(2*All.ErrTolIntAccuracy * pow(eps*All.cf_atime,3) / (All.G * pp[p].Mass)); // fraction of the freefall time of the nearest gas particle from rest
            if(dt > dt_ff && dt_ff > 0) {dt = 1.01 * dt_ff;}

            double L_particle = pp[p].Get_Particle_Size();
            double vsig = pp[p].Sink_SurroundingGasVel;
#if defined(SINGLE_STAR_FB_TIMESTEPLIMIT) && !defined(SELFGRAVITY_OFF) /* as for the gas feedback limiter: the feedback velocity is zero there */
            vsig += pp[p].MaxFeedbackVel;
#endif
            double dt_cour_sink = All.CourantFac * (L_particle*All.cf_atime) / vsig;
            if(dt > dt_cour_sink && dt_cour_sink > 0 && isfinite(dt_cour_sink)) {dt = 1.01 * dt_cour_sink;}
        }
        double t_sink_born = pp[p].StellarAge;
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
        t_sink_born = pp[p].ProtoStellarAge; /* formation time, not the start of the current protostellar stage */
#endif
        if(t_sink_born == All.Time)
        {   // want a brand new sink to be on the lowest occupied timebin
            double dt_min =  get_physical_timestep_from_timebin(LowestOccupiedTimeBinGlobal, p, pp); /* over all tasks: this task's own lowest bin would tie the step to the domain decomposition */
            if(dt > dt_min && dt_min > 0) dt = 1.01 * dt_min;
        }
#endif // SINGLE_STAR_TIMESTEPPING
#ifdef SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION
#ifdef SINGLE_STAR_FB_WINDS
        if(pp[p].ProtoStellarStage == 5) {
            double mdot_spawn = single_star_wind_mdot(p,1); // also (re)decides the star's wind_mode
            if((mdot_spawn > 0) && (pp[p].wind_mode == 1)) { // one wind cell per step at most; when the winds are injected continuously instead, there is no wind cell to pace
                double dm_spawn = target_mass_for_wind_spawning(p), dt_spawn = dm_spawn / mdot_spawn;
                if(dt > dt_spawn && dt_spawn > 0) {dt = 1.01 * dt_spawn;}
            }}
#endif
#ifdef SINGLE_STAR_FB_SNE
        if ( (pp[p].ProtoStellarStage == 6) && ( (pp[p].Sink_Mass > 0) || (pp[p].unspawned_wind_mass > 0) ) ) { //Star going supernova, still has mass to eject
            double eps = DMIN(KERNEL_CORE_SIZE*ForceSoftening_KernelRadius_P(p, pp), pp[p].KernelRadius);
#ifdef SINK_GRAVCAPTURE_FIXEDSINKRADIUS
            eps = DMAX(eps, pp[p].SinkRadius);
#endif
            double t_clear=eps/single_star_SN_velocity(p);
            if(t_clear > 0 && dt > 0) {dt=DMIN(dt, DMAX(0.5*t_clear, 1.01*All.MinSizeTimestep));}; // time needed spawned wind particles to clear the sink so that we don't spawn on top of them (leading to progressively smaller timesteps from each spawn until crashing the code)
        }
#endif
#endif
    } // if(pp[p].Type == 5)

#if defined(SINK_WIND_SPAWN_SET_BFIELD_POLTOR) /* KYSu: here for de-bugging jet injection model right now */
    if((pp[p].Type==5) || (pp[p].Type==0 && pp[p].ID==All.SpawnedWindCellID && cell[p].IniDen<0)) {if(dt>All.Sink_spawn_injectionradius/All.Sink_outflow_velocity && All.Sink_spawn_injectionradius>0 && All.Sink_outflow_velocity>0) {dt=All.Sink_spawn_injectionradius/All.Sink_outflow_velocity;}}
#endif
#endif // SINK_PARTICLES

#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    if(CBE_INTEGRATOR_RAD_DOES_TYPE(pp[p].Type))
        dt = All.CourantFac * KERNEL_CORE_SIZE * Get_Particle_Size_AGS_P(p, pp) * All.cf_atime
             / (2.0 * C_LIGHT_CODE_REDUCED);
#endif



    /* convert the physical timestep to dloga if needed. Note: If comoving integration has not been selected, All.cf_hubble_a=1. */
    dt *= All.cf_hubble_a;

#if defined(SINK_WIND_SPAWN) && !defined(SINGLE_STAR_SINK_DYNAMICS) && defined(GIZMO_TIMESTEP_ASSIGN_HOST)
    if(pp[p].Type == 5) {
        const double wind_mdot = sink_bh_wind_mdot(pp[p]);
        if(wind_mdot > 0.) {
            // Accrue approximately one STARFORGE-style launch packet per step.
            const double packet_mass = sink_bh_wind_packet_size() * target_mass_for_wind_spawning(p);
            const double min_ticks = 2. * All.Timebase_interval * timestep_dilation_factor(p, pp);
            const double min_step = 1.01 * DMAX(All.MinSizeTimestep, min_ticks);
            if(packet_mass > 0.) {
                dt = DMIN(dt, DMAX(min_step, (packet_mass / wind_mdot) * All.cf_hubble_a));
            }
        }
    }
#endif

    if(dt >= All.MaxSizeTimestep) {dt = All.MaxSizeTimestep;}

    if(dt >= dt_displacement) {dt = dt_displacement;}

    double dt_min_policy = All.MinSizeTimestep;
#ifdef STELLAR_DILATION_LOCAL_FRAME
    const double stellar_dilation = timestep_dilation_factor(p, pp);
    if(pp[p].Type == 4 && stellar_dilation < 1.) {
        /* dt is the local (dilated) interval (get_timestep converts dt / f to raw timeline ticks
           before returning). Bound the raw interval used by the external-force add-back first. */
        double external_accel = (pp[p].GravAccel - pp[p].acc_of_nearest_special).norm();
#ifdef PMGRID
        external_accel += pp[p].GravPM.norm(); /* conservative bound; the PM kick itself has its own clock */
#endif
        const double h = KERNEL_CORE_SIZE * ForceSoftening_KernelRadius_P(p, pp);
        if(external_accel > 0. && h > 0.) {
            const double dt_external = sqrt(2. * All.ErrTolIntAccuracy * All.cf_atime * h / (external_accel * All.cf_a2inv));
            dt = DMIN(dt, dt_external * All.cf_hubble_a * stellar_dilation);
        }
        dt = DMIN(dt, stellar_dilation * DMIN(All.MaxSizeTimestep, dt_displacement));
        dt_min_policy *= stellar_dilation;
    }
#endif

    const double dilation_fac = timestep_dilation_factor(p, pp);
    /* Physical MinSizeTimestep policy (on the local interval) and "below two ticks of the integer timeline"
       (on the raw timeline interval dt / dilation_fac), compared in floating point before integer conversion. */
    if((dt < dt_min_policy) || !((dt / dilation_fac) / All.Timebase_interval >= 2.0))
    {
#ifdef GIZMO_TIMESTEP_ASSIGN_DEVICE
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
        pp[p].TimestepDilationFactor = old_dilation;
#endif
#ifdef SUPER_TIMESTEP_DIFFUSION
        if(pp[p].Type == 0) {cell[p].Super_Timestep_j = old_super_j; cell[p].Super_Timestep_Dt_Explicit = old_super_dt;}
#endif
        return -1;  /* replay this particle on the host for the diagnostic and stop policy */
#else
        PRINT_WARNING("Timestep wants to be below the limit `MinSizeTimestep'");
        double agrav_pm=0, agrav = pp[p].GravAccel.norm() * All.cf_a2inv;
#ifdef PMGRID
        agrav_pm = pp[p].GravPM.norm() * All.cf_a2inv;
#endif
        if(pp[p].Type == 0)
        {
            double aturb=0, arad=0, ahydro = cell[p].HydroAccel.norm();
#ifdef TURB_DRIVING
            aturb = cell[p].TurbAccel.norm();
#endif
#ifdef RT_RAD_PRESSURE_OUTPUT
            arad = cell[p].Rad_Accel.norm();
#endif
            PRINT_WARNING("\n Cell-ID=%llu  dt_desired=%g dt_Courant=%g dt_Accel=%g\n accel_tot=%g accel_gravTree=%g accel_gravPM=%g accel_hydro=%g accel_rad=%g accel_turb=%g Pos_xyz=(%g|%g|%g) Vel_xyz=(%g|%g|%g)\n KernelRadius=%g Density=%g InternalEnergy=%g dtInternalEnergy=%g divV=%g Pressure=%g Cs_Eff=%g vAlfven=%g f_ion=%g\n csnd_for_signalspeed=%g eps_forcesoftening=%g mass=%g type=%d condition_number=%g Nngb=%g\n NVT=%.17g/%.17g/%.17g %.17g/%.17g/%.17g %.17g/%.17g/%.17g\n",
                          (unsigned long long) pp[p].ID, dt, dt_courant*All.cf_hubble_a, sqrt(2*All.ErrTolIntAccuracy*All.cf_atime*ForceSoftening_KernelRadius_P(p, pp) / ac)*All.cf_hubble_a,
                          ac, agrav, agrav_pm, ahydro, arad, aturb, pp[p].Pos[0], pp[p].Pos[1], pp[p].Pos[2], pp[p].Vel[0]/All.cf_atime, pp[p].Vel[1]/All.cf_atime, pp[p].Vel[2]/All.cf_atime,
                          pp[p].KernelRadius*All.cf_atime, cell[p].Density*All.cf_a3inv, cell[p].InternalEnergy, cell[p].DtInternalEnergy, pp[p].Particle_DivVel*All.cf_a2inv,
                          cell[p].Pressure*All.cf_a3inv, cell[p].effective_soundspeed(), cell[p].Alfven_speed(), Get_Gas_Ionized_Fraction(p, pp, cell),
                          csnd, ForceSoftening_KernelRadius_P(p, pp)*All.cf_atime, pp[p].Mass, pp[p].Type, cell[p].ConditionNumber, pp[p].NumNgb,
                          cell[p].NV_T[0][0],cell[p].NV_T[0][1],cell[p].NV_T[0][2],cell[p].NV_T[1][0],cell[p].NV_T[1][1],cell[p].NV_T[1][2],cell[p].NV_T[2][0],cell[p].NV_T[2][1],cell[p].NV_T[2][2]);
        }
        else // if(pp[p].Type == 0)
        {
            PRINT_WARNING("Part-ID=%llu  dt_desired=%g dt_Accel=%g\n accel_tot=%g accel_gravTree=%g accel_gravPM=%g  mass=%g pos_xyz=(%g|%g|%g) vel_xyz=(%g|%g|%g) soft=%g type=%d\n",
                          (unsigned long long) pp[p].ID, dt, sqrt(2*All.ErrTolIntAccuracy*All.cf_atime*ForceSoftening_KernelRadius_P(p, pp) / ac)*All.cf_hubble_a,
                          ac, agrav, agrav_pm, pp[p].Mass, pp[p].Pos[0], pp[p].Pos[1], pp[p].Pos[2], pp[p].Vel[0], pp[p].Vel[1], pp[p].Vel[2], ForceSoftening_KernelRadius_P(p, pp), pp[p].Type);
        }
        fflush(stdout); fprintf(stderr, "\n @ fflush \n");
#ifdef STOP_WHEN_BELOW_MINTIMESTEP
        /* Replaced endrun(888) with a CONTROLLED
         * stop request. Routing dt-floor through MPI_Abort (what
         * endrun(non-zero) does) bypasses Kokkos / CUDA-aware-MPI
         * cleanup and has correlated with Vista jobs stuck in SLURM CG
         * state. find_timesteps() collects the request at its end via
         * MPI_Allreduce; run() handles the global stop after the
         * find_timesteps call. NO MPI here -- this is inside a
         * per-particle loop where rank counts will differ. */
        if(pp[p].Mass > 0) {
            gizmo_request_controlled_stop(888,
                "STOP_WHEN_BELOW_MINTIMESTEP: timestep < MinSizeTimestep",
                __FILE__, __LINE__, __FUNCTION__);
        }
#endif
        dt = dt_min_policy;
#endif
    }

    double dt_timeline = dt / dilation_fac;
    if(dt_timeline > 0.5 * TIMEBASE * All.Timebase_interval) {dt_timeline = 0.5 * TIMEBASE * All.Timebase_interval;} /* prevent integer timeline overflow */
    ti_step = (integertime) (dt_timeline / All.Timebase_interval);
    /* Floor the step on the integer timeline. This is not the MinSizeTimestep policy: a run that
       has asked for a controlled stop still has to reach the next phase boundary to take it, and a
       zero-length step here would instead abort hard from inside a per-particle loop. */
    if(ti_step<=1) ti_step=2;

    if(!(ti_step > 0 && ti_step < TIMEBASE))
    {
#ifdef GIZMO_TIMESTEP_ASSIGN_DEVICE
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
        pp[p].TimestepDilationFactor = old_dilation;
#endif
#ifdef SUPER_TIMESTEP_DIFFUSION
        if(pp[p].Type == 0) {cell[p].Super_Timestep_j = old_super_j; cell[p].Super_Timestep_Dt_Explicit = old_super_dt;}
#endif
        return -1;
#else
        printf("\nError: A timestep of size zero was assigned on the integer timeline. Code must stop.\n"
               "Task=%d Part-ID=%llu dt=%g dtc=%g dtv=%g dtdis=%g tibase=%g ti_step=%lld ac=%g xyz=(%g|%g|%g) tree=(%g|%g|%g)\n\n",
               ThisTask, (unsigned long long) pp[p].ID, dt, dt_courant, dt_divv, dt_displacement,
               All.Timebase_interval, (long long) ti_step, ac, pp[p].Pos[0], pp[p].Pos[1], pp[p].Pos[2], pp[p].GravAccel[0], pp[p].GravAccel[1], pp[p].GravAccel[2]);
#ifdef PMGRID
        printf("pm_force=(%g|%g|%g)\n", pp[p].GravPM[0], pp[p].GravPM[1], pp[p].GravPM[2]);
#endif
        fflush(stdout); endrun(818);
        /* Soft-stop drains at the find_timesteps poll; until then, hand back a minimal
         * in-bounds integer-timeline step (matches the non-STOP_WHEN_BELOW_MINTIMESTEP
         * floor below) so the caller's get_timestep_bin() stays in range. This is a
         * continuation sentinel for a dying run, NOT a recovered/physical timestep. */
        ti_step = 2;
#endif
    }

    return ti_step;
}

#endif /* timestep assignment */
