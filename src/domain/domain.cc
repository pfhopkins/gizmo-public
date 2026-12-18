#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <algorithm>
#include <new>
#include <vector>
#include <set>

#include "../declarations/allvars.h"
#include "../core/proto.h"
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
#include "../core/transport_subcycle.h"
#endif
#include "domain_key_functions.h"
#include "domain_cost_functions.h"
#include "../galaxy_sf/single_star_record.h"
#include "../declarations/gpu_rng.h"
#include "../core/wakeup_sidecar.h"
#include "../system/gpu_particles_arena.h"
#include "../mesh/gpu_neighbor_list.h" /* gizmo_mark_kernel_radius_dirty_range */
#include "../gravity/gpu_peano_walk.h"
#include "../mesh/source_reach_map.h"   /* off from here to the next tree build */
#include "../mesh/mode_b_local_walker.h" /* invalidate host-DRAM Mode-B mirror before repartition */


/*! Announce that the local particle array was re-indexed: particles were
 *  exchanged between ranks and the remaining ones compacted, so a given slot
 *  in P[] generally holds a different particle than it did before.
 *
 *  Everything cached against local slot identity or ordering is therefore
 *  invalid: the supply pools keyed on membership/order, the ghost-exchange
 *  local tree, and the GPU spatial index (its tiles and pool reference slots
 *  by number). None of them can detect this on their own -- a redistribution
 *  can leave a rank's particle count unchanged, and it changes no particle's
 *  own properties, so counts and per-particle state both look untouched.
 *
 *  This lives here, at the point where the re-indexing happens, because
 *  callers cannot be relied on to follow every decomposition with the same
 *  bookkeeping: the initial decomposition, the restart path, FOF and SUBFIND
 *  all call it from outside the main loop, and a stale index there produced
 *  neighbour lists that silently omitted real neighbours.
 *
 *  Not needed for the GPU particle arena: it aliases P[] directly rather than
 *  holding a copy, so there is nothing in it to go stale. */
static void domain_particle_layout_changed(const char *reason, int particles_ordered)
{
    /* Epochs only: the neighbour indexes' memory was already returned at the entry
     * of the decomposition, so an index built before this point is never reused.
     * particles_ordered: this decomposition also left them in curve order. */
    ghost_exchange_supply_identity_changed(reason);
    if(particles_ordered) {gpu_sidx_notify_owned_reordered();} else {gpu_sidx_notify_owned_changed();}
    gpu_leaf_mirror_note_slots_moved();
    gpu_particles_arena_prefetch_to_device();
}


/*! \file domain.c
 *  \brief code for domain decomposition
 *
 *  This file contains the code for the domain decomposition of the
 *  simulation volume.  The domains are constructed from disjoint subsets
 *  of the leaves of a fiducial top-level tree that covers the full
 *  simulation volume. Domain boundaries hence run along tree-node
 *  divisions of a fiducial global BH tree. As a result of this method, the
 *  tree force are in principle strictly independent of the way the domains
 *  are cut. The domain decomposition can be carried out for an arbitrary
 *  number of CPUs. Individual domains are not cubical, but spatially
 *  coherent since the leaves are traversed in a Peano-Hilbert order and
 *  individual domains form segments along this order.  This also ensures
 *  that each domain has a small surface to volume ratio, which minimizes
 *  communication.
 */


/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * significantly by Phil Hopkins (phopkins@caltech.edu) for GIZMO; these
 * modifications do not change the most basic algorithmic choices in the domain
 * decomposion, but have optimized it in
 * some places, changed relative weighting factors for different levels in the
 * domain decomposition, and similar details. Also how some memory issues are
 * handled has been updated to reflect the newer more general parallelization
 * structures in GIZMO. Changed buffer structures. Many variable name changes,
 * and changes in how cells vs non-cell elements are treated and weighted
 * and assigned to memory. Removed extensive non-functional code not relevant
 * for GIZMO.
 */


/*! toGo[task*NTask + partner] gives the number of particles in task 'task'
 *  that have to go to task 'partner'
 */
static int *toGo, *toGoGas;
static int *toGet, *toGetGas;
static int *list_NumPart;
static int *list_N_gas;
static int *list_MaxPart;      /*!< every rank's particle capacity, gathered when the exchange has to be reworked */
static int *list_MaxPartGas;   /*!< every rank's gas-cell capacity, gathered alongside it */
static int *list_load;
static int *list_loadgas;
static double *list_work;
static double *list_workgas;
extern int old_MaxPart, new_MaxPart;
#define N_DOMAINDECOMP_QUEUES 4

/* The adaptive domain balance weights (All.DomainFacWork/WorkGas/Load) are updated after each
   decomposition from the measured imbalance, following the GADGET-4 approach of dynamically adjusting
   the relative importance of work vs memory balance. They live in All, not here: they are moving
   averages over the decomposition history, and a resume that reset them would split differently. */

static struct local_topnode_data
{
  peanokey Size;		/*!< number of Peano-Hilbert mesh-cells represented by top-level node */
  peanokey StartKey;		/*!< first Peano-Hilbert key in top-level node */
  long long Count;		/*!< counts the number of particles in this top-level node */
  double Cost;
  double GasCost;
  int Daughter;			/*!< index of first daughter cell (out of 8) of top-level node */
  int Leaf;			/*!< if the node is a leaf, this gives its number when all leaves are traversed in Peano-Hilbert order */
  int Parent;
  int PIndex;			/*!< first particle in node */
}
 *topNodes;			/*!< points to the root node of the top-level tree */

static struct peano_hilbert_data
{
  peanokey key;
  int index;
}
 *mp;

static int domain_insertnode(struct local_topnode_data *treeA, struct local_topnode_data *treeB, int noA, int noB);
static void domain_add_cost(struct local_topnode_data *treeA, int noA, long long count, double cost, double gascost);

/*! Walk the top tree to find the leaf node for a given Peano-Hilbert key, using bitwise operations instead of 128-bit division */
template <typename TopNodeT>
static inline int domain_toptree_leaf_T(peanokey key, const TopNodeT *tNodes)
{
    int no = 0;
    peanokey mask = ((peanokey)7) << (3 * (BITS_PER_DIMENSION - 1));
    int shift = 3 * (BITS_PER_DIMENSION - 1);
    while(tNodes[no].Daughter >= 0)
    {
        no = tNodes[no].Daughter + (int)((key & mask) >> shift);
        mask >>= 3;
        shift -= 3;
    }
    return tNodes[no].Leaf;
}

static inline int domain_toptree_leaf(peanokey key, const struct local_topnode_data *tNodes)
{
    return tNodes ? domain_toptree_leaf_T(key, tNodes) : domain_toptree_leaf_T(key, TopNodes);
}

static float *particle_total_cost;  /*!< per-particle total work, gravity and hydro each normalized to its global total (domain_compute_particle_costs) */
static float *particle_hydro_cost;  /*!< per-gas-cell hydro work weight (domain_compute_particle_costs) */
static float *domainWork;	/*!< a table that gives the total "work" due to the particles stored by each processor */
static float *domainWorkGas;	/*!< a table that gives the total "work" due to the particles stored by each processor */
static int *domainCount;	/*!< a table that gives the total number of particles held by each processor */
static int *domainCountGas;	/*!< a table that gives the total number of gas cells held by each processor */
static int domain_allocated_flag = 0;
/* domain_free_trick parks the outer layout and hands its arrays back untouched later, so the count
 * those arrays were sized with is parked with them and the automatic choice is suspended until they
 * are restored.  Without that, a nested decomposition could leave the run holding pointers of one
 * size and a count of another. */
static int domain_layout_parked = 0;
static int domain_parked_segments_per_rank = 0;
static int DomainMaxPartLocal, DomainMaxGasLocal;	/*!< domain local-particle assignment caps (all-type P, and gas): All.MaxPartAssignable*REDUC_FAC, the all-type one then reduced by predicted ghost headroom (prev-epoch ghost high-water * 1.3), never below half.  Rank-identical, and every consumer depends on that: domain_assign_load_or_work_balanced runs on every rank over globally-reduced inputs and would otherwise build DIFFERENT DomainTask[] maps on different ranks. */
/* What the most recent bound check found short, so the caller that gives up can explain itself.
 * The check reads counts that domain_sumCost has already reduced across all ranks, so these end up
 * holding the same values everywhere -- the agreement comes from those inputs, not from anything the
 * check itself does. */
static long long domain_bound_needed = 0;   /* a candidate's per-rank load: a sum of leaf counts, so it can pass INT_MAX */
static int domain_bound_limit = 0;
static double totgravcost, gravcost, totgascost, gascost;
static void domain_compute_particle_costs(void);
static uint64_t domain_flagged_export_bytes = 0;
static int domain_flagged_bytes_valid = 0;
/* The timebin a particle's recorded work is balanced under: the smallest bin it did that work on, or
   its current bin if that is smaller or it has not been active since the last decomposition. */
static inline int domain_work_bin(signed char min_work_bin, int current_bin)
{
    return (min_work_bin >= 0 && min_work_bin < current_bin) ? (int) min_work_bin : current_bin;
}
/* The three kinds of recorded work, each kept apart wherever it is attributed to a timebin by its own
   key: gravity (interactions walked, MinGravWorkBin), the stellar-feedback prior in gravity units
   (MinExtraWorkBin), and hydro (CellP[].HydroWorkEstimate, MinHydroWorkBin). Only the normalized total
   used for top-tree refinement and total-work balancing combines them (domain_compute_particle_costs). */
static double domain_stellar_prior_scale = 0; /*!< C, set by domain_compute_particle_costs for the decomposition in progress */
/* No work recorded anywhere yet (the decompositions before the first step): domain_compute_particle_costs then sets each
   particle's cost from the a-priori estimate instead (domain_a_priori_cost_multiplier), and the per-timebin attribution
   below uses that estimate in place of the recorded work. */
static int domain_no_work_recorded = 0;
/* A decomposition made by the step loop is made for the step about to run, whose active set is known; the recorded work
   only covers the steps since the previous decomposition, in which a gas cell that was not active carries no hydro
   weight. So such a decomposition also costs its own step: one step's hydro weight for each currently active gas cell,
   in the costs it balances on and nowhere else. The step is still recorded in the fresh history afterwards, as usual.
   Under DOMAIN_TIMEBINS the weight is attributed with the cell's recorded work, to its finest recorded bin or, with no
   history, its current one. */
static int domain_prepay_armed = 0;
void domain_arm_step_prepay(int on) {domain_prepay_armed = on;}
/* The costing inputs of the decomposition in progress, one record per particle (domain_cost_functions.h), gathered by
   the device from the particle records where they live (gpu_domain_particle_records) so the costing and histogram
   loops below read 32 host-local bytes per particle instead of crossing to device memory several times over.  NULL
   when the device declined: the dp_* accessors then read P[]/CellP[] directly, as they always did.  Valid from
   domain_compute_particle_costs to the export flagging (the flags change P[].Type); dropped there. */
static struct domain_particle_record *g_dprec = NULL;       /* armed view of g_dprec_buf, or NULL */
static struct domain_particle_record *g_dprec_buf = NULL;   /* host storage, kept between decompositions */
static size_t g_dprec_cap = 0;
static void domain_records_drop(void) {g_dprec = NULL;}
static void domain_records_release(void) {free(g_dprec_buf); g_dprec_buf = NULL; g_dprec_cap = 0; g_dprec = NULL;}
static inline int dp_type(int i) {return g_dprec ? (int) g_dprec[i].type : (int) P[i].Type;}
static inline int dp_timebin(int i) {return g_dprec ? (int) g_dprec[i].timebin : (int) P[i].TimeBin;}
static inline float dp_grav_work(int i) {return g_dprec ? g_dprec[i].grav_work : P[i].GravWork;}
static inline signed char dp_min_grav_bin(int i) {return g_dprec ? g_dprec[i].min_grav_bin : P[i].MinGravWorkBin;}
#if defined(GALSF) && !defined(CHIMES)
static inline float dp_extra_work(int i) {return g_dprec ? g_dprec[i].extra_work : P[i].ExtraWorkEstimate;}
static inline signed char dp_min_extra_bin(int i) {return g_dprec ? g_dprec[i].min_extra_bin : P[i].MinExtraWorkBin;}
#endif
/* gas cells only */
static inline float dp_hydro_work(int i) {return g_dprec ? g_dprec[i].hydro_work : CellP[i].HydroWorkEstimate;}
static inline signed char dp_min_hydro_bin(int i) {return g_dprec ? g_dprec[i].min_hydro_bin : CellP[i].MinHydroWorkBin;}
static inline double dp_gas_work_weight(int i) {return g_dprec ? g_dprec[i].gas_weight : domain_gas_work_weight_core(i, P, CellP);}
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
static inline int dp_subcycle_need(int i) {return g_dprec ? g_dprec[i].subcycle_need : domain_transport_subcycle_need_core(i, P, CellP);}
#endif
#ifdef SUBFIND
/* left out of a SUBFIND group decomposition */
static inline int dp_skip(int i) {return g_dprec ? (int) g_dprec[i].skip : (GrNr >= 0 && P[i].GrNr != GrNr);}
#endif
static inline double domain_gravity_work(int i) {return domain_no_work_recorded ? (double) particle_total_cost[i] : 0.1 + (double) dp_grav_work(i);}
static inline double domain_stellar_work(int i)
{
#if defined(GALSF) && !defined(CHIMES)
    return domain_no_work_recorded ? 0 : domain_stellar_prior_scale * (double) dp_extra_work(i);
#else
    return 0;
#endif
}
static inline double domain_hydro_bin_work(int i) {return domain_no_work_recorded ? 1.0 : (double) particle_hydro_cost[i];}
static inline int domain_stellar_work_bin(int i)
{
#if defined(GALSF) && !defined(CHIMES)
    return domain_work_bin(dp_min_extra_bin(i), dp_timebin(i));
#else
    return dp_timebin(i);
#endif
}
static long long totpartcount;
static int UseAllParticles;
static peanokey *PersistentKey = NULL; /*!< persistent Peano-Hilbert keys surviving between domain decompositions, used by lightweight repartition */
static int PersistentKeySize = 0;     /*!< allocated size of PersistentKey array */
static int LightRepartitionCount = 0; /*!< number of consecutive lightweight repartitions since last full decomposition */
#ifndef MAX_LIGHT_REPARTITIONS
#define MAX_LIGHT_REPARTITIONS 20     /*!< force a full domain decomposition after this many consecutive lightweight ones, to adapt top tree to changed particle distribution */
#endif
/* A lightweight repartition keeps the top tree, so it cannot split a top leaf that carries too much of a balanced quantity.
   It gives way to a full decomposition, which refines the top tree with the work recorded so far, when all of these hold:
   a refinable leaf holds more than LIGHT_REPARTITION_LEAF_SHARE_LIMIT times the fair share 1/NTask; that leaf is what limits
   the assignment (its share is at least LIGHT_REPARTITION_LEAF_LIMITED_FRACTION of the largest share any task was given);
   and it is LIGHT_REPARTITION_LEAF_SHARE_GROWTH times larger than the largest leaf the last full decomposition left, so a
   leaf a full decomposition could not split does not trigger one on every call.  A full decomposition is expensive and
   slows much of the code for a while after it, and moderately concentrated work is normal where the active region is
   compact and moves -- a full decomposition splits that leaf, and the next active region shows up in another -- so the
   limits are set to catch only a leaf far beyond any assignment's reach. */
/* Minimum particle count below which COST-driven top-tree refinement is suppressed. At low
 * counts a node's cost is dominated by one/few particles whose work is NOT divisible by further
 * spatial splitting, so refining only wastes topnodes + downstream per-leaf work (Morton sort,
 * DomainNodeIndex, LET subtree headers, routing band checks) without improving load balance.
 * Count-driven refinement has its own low-count rule below. Internal constant, not a user parameter. */
static const int DOMAIN_COST_REFINE_MIN_COUNT = 16;
/* When the count limit falls below DOMAIN_TINY_COUNT_LIMIT particles per requested leaf (few particles per rank), the
 * count rules (over the limit, or holding most of the parent) chain nodes of a few particles -- a single particle, a
 * tight pair -- down to the finest key level, eight nodes a level, giving more top leaves than particles that every
 * decomposition, tree build and small-step neighbour search then carries; so does the cost rule of the pass after the
 * combine, which has no low-count floor. There, a node holding at most DOMAIN_TINY_MIN_SPLIT_COUNT particles is not
 * split by count, nor by cost after the combine (local cost refinement already needs DOMAIN_COST_REFINE_MIN_COUNT).
 * Applied only when the problem has more than DOMAIN_TINY_COUNT_LIMIT particles per domain segment: leaves then hold
 * about DOMAIN_TINY_MIN_SPLIT_COUNT particles or fewer (up to ~9 where the pass after the combine splits on rounded-down
 * estimates), so there are still more leaves than segments and the root splits. Internal constants, not user parameters. */
static const int DOMAIN_TINY_COUNT_LIMIT = 16;
static const int DOMAIN_TINY_MIN_SPLIT_COUNT = 8;
static long long g_domain_tiny_split_min = 0; /* set per top-tree build; 0 = rule off */
static inline int domain_tiny_rule_allows_split(long long count) {return (g_domain_tiny_split_min == 0) || (count > g_domain_tiny_split_min);}
#ifndef LIGHT_REPARTITION_LEAF_SHARE_LIMIT
/* An indivisible over-weighted top leaf (exceeding 4x fair rank share) serializes
   gravity tree walks, transport sub-steps, and active-bin barriers across all ranks;
   triggering a full top-tree rebuild at 4.0 splits hot galaxy cores promptly while
   LIGHT_REPARTITION_LEAF_LIMITED_FRACTION (0.85) and LIGHT_REPARTITION_LEAF_SHARE_GROWTH (2.0)
   prevent thrashing when a leaf is genuinely indivisible. Overridable at compile time. */
#define LIGHT_REPARTITION_LEAF_SHARE_LIMIT 4.0
#endif
#ifndef LIGHT_REPARTITION_LEAF_LIMITED_FRACTION
#define LIGHT_REPARTITION_LEAF_LIMITED_FRACTION 0.85
#endif
#ifndef LIGHT_REPARTITION_LEAF_SHARE_GROWTH
#define LIGHT_REPARTITION_LEAF_SHARE_GROWTH 2.0
#endif
static double domain_assigned_objective = -1;      /*!< largest share of a balanced quantity any task holds after the last work-balanced assignment, -1 if none */
static double domain_leaf_share_after_full = -1;   /*!< largest share of a balanced quantity in one refinable top leaf, after the last full decomposition */
static double domain_largest_refinable_leaf_share(void);
static void domain_light_free_work_arrays(void);
static int domain_light_keep_owners(int multipledomains, const int *prev_start, const int *prev_end, const int *prev_owner,
                                    const int *prev_leaf_owner, const int *fresh_start, const int *fresh_end);
static int domain_full_keep_owners(int multipledomains, const int *fresh_start, const int *fresh_end);
/* Share of a rank's particle (and gas-cell) capacity a domain assignment may fill, leaving room for what arrives before the next one. */
static const double DOMAIN_MEMORY_SAFETY_FRACTION = 0.9;
#ifndef MAX_DOMAIN_CALLS_BETWEEN_PEANO_ORDERS
#define MAX_DOMAIN_CALLS_BETWEEN_PEANO_ORDERS 20 /*!< re-establish Peano-Hilbert order at most this far apart. The reorder moves nearly every element of P and CellP and is expensive, especially where those arrays are device-accessible, but particle exchange decays the ordering that the SFC tiles and the tree build rely on, so it cannot be dropped entirely */
#endif
static int DomainCallsSincePeanoOrder = MAX_DOMAIN_CALLS_BETWEEN_PEANO_ORDERS; /*!< domain decompositions, full or lightweight, since the last ordering. Starts at the interval so the first decomposition of a run always orders, including after a restart, which does not take the startup one */

/*! How much particle storage this rank should hold for the coming epoch.
 *
 *  Storage covers three things that are measured, not guessed: the local particles the
 *  decomposition is allowed to assign (world-uniform, so the assignment decisions stay uniform),
 *  the particles that may be created between decompositions, and the imported ghosts, which are
 *  the only strongly rank-dependent term and are taken from what this rank actually imported.
 *  The last term is a cushion for the amount by which the next epoch's worst import may exceed
 *  the one just observed; it scales with the particles per rank, since that is what sets the
 *  scale of the error, and not with how much memory the machine happens to have.
 *
 *  Growing is unconditional: too little storage stops the run, and the reactive growth at the
 *  ghost boundary can only rescue what it sees coming.  Releasing storage is deliberately
 *  reluctant -- it only happens when the saving is worth a migration by both a proportion and an
 *  absolute count, and never before an import has actually been observed, which is what keeps a
 *  fresh start and a restart from immediately discarding capacity they are about to want back. */
static int domain_target_particle_capacity(void)
{
    const double balanced      = (NTask > 0) ? ((double) All.TotNumPart / (double) NTask) : 0.0;
    const double append_margin = (1.0 - REDUC_FAC_FOR_MEMORY_IN_DOMAIN) * (double) All.MaxPartAssignable;
    const double safety        = DOMAIN_CAPACITY_SAFETY_FRACTION * balanced;

    /* What the coming epoch is expected to need, and what to hold if the capacity has to move.
     * The cushion belongs to the second and not the first, so it is headroom rather than an
     * offset: capacity is left alone while the need still fits inside it, and a need that has
     * grown past it is met with room to spare.  Making the capacity track the need exactly would
     * migrate every particle array each time the measured ghost import ticked up by one slot.
     * Demand that was REFUSED rather than met enters as its own floor, not as another term: the
     * splitting that refused it tests against this rank's STORAGE (NumPart + n + 1 >= REDUC * MaxPart),
     * which sits ABOVE the assignment cap whenever a ghost import has grown it, so adding the count
     * to a cap-based total can leave the total below the storage the refusal was measured against --
     * and then nothing grows, while the demand is answered on paper.  Expressed against the same
     * predicate it cannot do that. */
    double need_f = (double) All.MaxPartAssignable + append_margin
                    + (double) ghost_get_epoch_high_water();
    const int unmet_splits = gizmo_get_unmet_split_demand();
    if(unmet_splits > 0)
      {
        const double split_floor = ((double) NumPart + (double) unmet_splits + 1.0)
                                   / REDUC_FAC_FOR_MEMORY_IN_DOMAIN;
        if(split_floor > need_f) {need_f = split_floor;}
      }
    const double target_f = need_f + safety;

    int need   = (int) need_f;
    int target = (target_f >= (double) All.MaxPartExpandable) ? All.MaxPartExpandable : (int) target_f;
    if(target < All.MaxPartAssignable) {target = All.MaxPartAssignable;}   /* invariant I5 */
    if(need   > target)                {need   = target;}                  /* at the run's ceiling */
    /* Never ask for less storage than the particles already present.  Creation between
     * decompositions is bounded by the storage capacity rather than by the assignment cap, so a
     * burst of splits can leave more particles here than the cap alone would suggest. */
    if(target < NumPart)               {target = NumPart;}

    if(All.MaxPart < need) {return target;}

    /* Release only a worthwhile amount, and only once an import has actually been measured -- which
     * is also what stops a fresh start, or a restart holding a capacity the run already grew into,
     * from discarding storage it is about to want back. */
    if(ghost_get_epoch_high_water() <= 0) {return All.MaxPart;}
    const int slack = All.MaxPart - target;
    if(slack < (int) (DOMAIN_CAPACITY_SHRINK_FRACTION * (double) All.MaxPart)) {return All.MaxPart;}
    if(slack < (int) (DOMAIN_CAPACITY_SHRINK_MIN_FRAC * balanced))            {return All.MaxPart;}
    return target;
}

/*! Compute the domain local-particle assignment caps into DomainMaxPartLocal /
 *  DomainMaxGasLocal, both MaxPartAssignable*REDUC_FAC.  report is retained for the
 *  caller's benefit and prints nothing now that the caps are a plain fraction of the
 *  assignment ceiling.  Single source of truth for both callers.
 *
 *  These caps do NOT reserve room for imported ghosts.  They once did, subtracting the
 *  previous exchange's ghost count from the assignment ceiling, because ghosts and local
 *  particles were drawn from a single capacity and anything given away to one was taken
 *  from the other.  They are separate quantities now -- MaxPartAssignable bounds what the
 *  decomposition may assign, All.MaxPart is this rank's storage and covers the ghosts on
 *  top of it -- so subtracting the ghost count here charged for the same slots twice.  At
 *  a large import that double charge exceeded the whole assignment ceiling and drove the
 *  cap to its floor, and no decomposition could satisfy it: the ceiling had to be set
 *  several times larger than the run needed simply to survive its own reservation.
 *
 *  EVERY term here comes from All.MaxPartAssignable, never from this rank's All.MaxPart:
 *  the caps decide how work is DISTRIBUTED, and both callers feed them to comparisons whose
 *  outcome selects a collective path (domain_check_memory_bound gates a collective re-split
 *  on an already-reduced load, so the cap is the only term that could differ between ranks).
 *  Deriving any one of them from per-rank storage would let ranks disagree there.  The gas
 *  cap keys on whether gas STORAGE exists, not on All.TotN_gas, which falls as gas turns
 *  into stars; the two capacities are one quantity (see gizmo_set_gas_capacity_from_maxpart),
 *  so the gas cap is the same number whenever any gas exists. */
static void domain_compute_local_caps(int report)
{
    (void) report;
    DomainMaxGasLocal  = (All.MaxPartGas > 0) ? (int) (All.MaxPartAssignable * REDUC_FAC_FOR_MEMORY_IN_DOMAIN) : 0;
    DomainMaxPartLocal = (int) (All.MaxPartAssignable * REDUC_FAC_FOR_MEMORY_IN_DOMAIN);
}

/*! Number of tree nodes to allocate for the local gravity tree. The tree holds only the
 *  particles resident on this rank, so it is sized from the domain's local-particle
 *  assignment cap rather than All.MaxPart, which additionally covers imported ghosts.
 *  All.TreeAllocFactor (default 0.45, set in init.cc) is calibrated against a cap that carries the
 *  PartAllocFactor cushion, while a tree over N particles needs up to ~0.7*N nodes to be
 *  on the safe side, so the cushion is restored here as a 0.7/0.45 = 1.56 factor on the
 *  cap; the result is clamped to the assignment cap the storage was originally sized from,
 *  so this never allocates more than before. Undersizing is not an error (the TreeAllocFactor ratchet
 *  in force_treebuild recovers) but the ratchet is global and permanent, so the margin is
 *  set to avoid it rather than to squeeze the last few percent.
 *  Both inputs are rank-independent -- DomainMaxPartLocal and the clamp derive from
 *  All.MaxPartAssignable, and the ratchet moves All.TreeAllocFactor off a collective in
 *  force_treebuild -- so MaxNodes stays rank-uniform.  Clamping against this rank's own
 *  All.MaxPart instead would break that on its own, since storage may grow on one rank alone. */
static int domain_tree_maxnodes(void)
{
    double sizing_cap = (0.7 / TREE_ALLOC_FACTOR_START) * (double) DomainMaxPartLocal;   /* calibrated against the tree factor a run starts from */
    if(sizing_cap > (double) All.MaxPartAssignable) {sizing_cap = (double) All.MaxPartAssignable;}
    return (int) (All.TreeAllocFactor * sizing_cap) + NTopnodes;
}

#if (DOMAIN_TIMEBINS == 1)
/* Per-timebin cost tracking for Gadget-4-style domain decomposition.
   Instead of a single composite cost, we track gravity and hydro costs separately
   for each occupied timebin, then balance all timebins simultaneously during
   domain assignment. */
static int NumTimeBinsToBeBalanced;
static int ListOfTimeBinsToBeBalanced[TIMEBINS];
static double GravCostPerListedTimeBin[TIMEBINS];
static double GravCostNormFactors[TIMEBINS];
static double HydroCostPerListedTimeBin[TIMEBINS];
static double HydroCostNormFactors[TIMEBINS];
static double NormFactorLoad, NormFactorLoadGas;
static float *domainBinGravCost = NULL;  /* [NumTimeBinsToBeBalanced * NTopleaves] per-timebin gravity cost per leaf */
static float *domainBinHydroCost = NULL; /* [NumTimeBinsToBeBalanced * NTopleaves] per-timebin hydro cost per leaf */
static float *g_bin_cost_buf = NULL;     /* persistent contiguous backing for [domainBinGravCost | domainBinHydroCost] */
static size_t g_bin_cost_cap = 0;

/* Map each raw timebin b in [0, TIMEBINS) to the largest listed index k in [0, NumTimeBinsToBeBalanced)
 * such that ListOfTimeBinsToBeBalanced[k] >= b (or -1 if none). Because ListOfTimeBinsToBeBalanced[] is
 * strictly descending, a particle with work bin b contributes to every listed bin in [0, last_k[b]]. */
static inline void domain_build_timebin_last_k(int last_k[TIMEBINS])
{
    const int ntb = NumTimeBinsToBeBalanced;
    for(int b = 0; b < TIMEBINS; b++)
    {
        int lk = -1;
        for(int k = 0; k < ntb; k++)
        {
            if(ListOfTimeBinsToBeBalanced[k] >= b) {lk = k;}
        }
        last_k[b] = lk;
    }
}

static inline int domain_timebin_last_k_lookup(const int last_k[TIMEBINS], int b, int ntb)
{
    if(b >= 0 && b < TIMEBINS) {return last_k[b];}
    return (b < 0) ? (ntb - 1) : -1;
}

/*! Determine which timebins need to be individually balanced and compute their
 *  normalization factors. Follows Gadget-4's domain_init_sum_cost() and
 *  domain_find_total_cost(). */
void domain_init_timebin_costs(void)
{
    /* Determine which timebins to balance: all occupied timebins from
       HighestOccupiedTimeBin down to the lowest with particles */
    NumTimeBinsToBeBalanced = 0;
    long long tot_count[TIMEBINS], tot_count_gas[TIMEBINS];
    sumup_large_ints(TIMEBINS, TimeBinCount, tot_count);
    sumup_large_ints(TIMEBINS, TimeBinCountGas, tot_count_gas);

    /* Always include the highest occupied timebin: the work recorded on its steps is as real as the
       work on the steps of the bin that happens to be active at this decomposition */
    ListOfTimeBinsToBeBalanced[0] = All.HighestOccupiedTimeBin;
    NumTimeBinsToBeBalanced = 1;

    /* Add all lower timebins that have particles */
    for(int i = All.HighestOccupiedTimeBin - 1; i >= 0; i--)
    {
        if(tot_count[i] > 0 || tot_count_gas[i] > 0)
        {
            ListOfTimeBinsToBeBalanced[NumTimeBinsToBeBalanced] = i;
            NumTimeBinsToBeBalanced++;
        }
    }

    /* Compute global per-timebin cost totals and normalization factors.
       A particle on timebin b contributes to all listed timebins with bin >= b.
       Per-thread partials are merged in ascending thread ID order so the float
       normalization is deterministic for a given thread count. */
    const int ntb = NumTimeBinsToBeBalanced;
    for(int n = 0; n < ntb; n++)
    {
        GravCostPerListedTimeBin[n] = 0;
        HydroCostPerListedTimeBin[n] = 0;
    }

    int tb_nth = 1;
#ifdef _OPENMP
    if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, NumPart))
        {tb_nth = omp_get_max_threads();}
#endif
    const size_t tb_stride = (size_t) TIMEBINS;
    double *thr_grav = (tb_nth > 1) ? (double *) calloc((size_t) tb_nth * tb_stride, sizeof(double)) : NULL;
    double *thr_hydro = (tb_nth > 1) ? (double *) calloc((size_t) tb_nth * tb_stride, sizeof(double)) : NULL;
    if(thr_grav == NULL || thr_hydro == NULL)
    {
        free(thr_grav); free(thr_hydro);
        thr_grav = NULL; thr_hydro = NULL;
        tb_nth = 1;
    }

    int tb_n_actual = 1;
    int last_k_for_bin[TIMEBINS];
    domain_build_timebin_last_k(last_k_for_bin);
#ifdef _OPENMP
    #pragma omp parallel num_threads(tb_nth) if(tb_nth > 1)
#endif
    {
#ifdef _OPENMP
        const int tid = (tb_nth > 1) ? omp_get_thread_num() : 0;
        #pragma omp single
        {tb_n_actual = (tb_nth > 1) ? omp_get_num_threads() : 1;}
#else
        const int tid = 0;
#endif
        double *my_grav  = (tb_nth > 1) ? (thr_grav  + (size_t) tid * tb_stride) : GravCostPerListedTimeBin;
        double *my_hydro = (tb_nth > 1) ? (thr_hydro + (size_t) tid * tb_stride) : HydroCostPerListedTimeBin;

#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for(int i = 0; i < NumPart; i++)
        {
#ifdef SUBFIND
            if(dp_skip(i)) {continue;}   /* the same particles domain_compute_particle_costs costed */
#endif
            const double grav_work = domain_gravity_work(i), stellar_work = domain_stellar_work(i);
            const int grav_bin = domain_work_bin(dp_min_grav_bin(i), dp_timebin(i));
            const int lg = domain_timebin_last_k_lookup(last_k_for_bin, grav_bin, ntb);
            if(lg >= 0) {my_grav[lg] += grav_work;}
            if(stellar_work > 0)
            {
                const int stellar_bin = domain_stellar_work_bin(i);
                const int ls = domain_timebin_last_k_lookup(last_k_for_bin, stellar_bin, ntb);
                if(ls >= 0) {my_grav[ls] += stellar_work;}
            }
            if(dp_type(i) == 0)
            {
                const int hydro_bin = domain_work_bin(dp_min_hydro_bin(i), dp_timebin(i));
                const int lh = domain_timebin_last_k_lookup(last_k_for_bin, hydro_bin, ntb);
                if(lh >= 0) {my_hydro[lh] += domain_hydro_bin_work(i);}
            }
        }
    }
    if(tb_nth > 1)
    {
        for(int tid = 0; tid < tb_n_actual; tid++)
        {
            const double *tg = thr_grav  + (size_t) tid * tb_stride;
            const double *th = thr_hydro + (size_t) tid * tb_stride;
            for(int n = 0; n < ntb; n++)
            {
                GravCostPerListedTimeBin[n] += tg[n];
                HydroCostPerListedTimeBin[n] += th[n];
            }
        }
        free(thr_grav);
        free(thr_hydro);
    }
    /* Suffix sum from finest listed bin (ntb-1) up to coarsest (0): each particle's work
     * written at last_k[bin] propagates to every coarser listed bin k <= last_k[bin]. */
    for(int n = ntb - 2; n >= 0; n--)
    {
        GravCostPerListedTimeBin[n]  += GravCostPerListedTimeBin[n + 1];
        HydroCostPerListedTimeBin[n] += HydroCostPerListedTimeBin[n + 1];
    }

    double tb_pack[2 * TIMEBINS];
    for(int n = 0; n < ntb; n++)
    {
        tb_pack[n] = GravCostPerListedTimeBin[n];
        tb_pack[ntb + n] = HydroCostPerListedTimeBin[n];
    }
    MPI_Allreduce(MPI_IN_PLACE, tb_pack, 2 * ntb, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    for(int n = 0; n < ntb; n++)
    {
        GravCostPerListedTimeBin[n] = tb_pack[n];
        HydroCostPerListedTimeBin[n] = tb_pack[ntb + n];
    }

    /* Normalization: each timebin's total cost normalizes to ~1, so all timebins
       contribute equally to the composite cost used for tree splitting */
    for(int n = 0; n < NumTimeBinsToBeBalanced; n++)
    {
        GravCostNormFactors[n] = (GravCostPerListedTimeBin[n] > 0) ? 1.0 / GravCostPerListedTimeBin[n] : 0.0;
        HydroCostNormFactors[n] = (HydroCostPerListedTimeBin[n] > 0) ? 1.0 / HydroCostPerListedTimeBin[n] : 0.0;
    }

    /* Load normalization */
    NormFactorLoad = (totpartcount > 0) ? 1.0 / (double)totpartcount : 0.0;
    long long totgas = 0; for(int i = 0; i < 6; i++) {if(i == 0) totgas = Ntype[0];}
    NormFactorLoadGas = (totgas > 0) ? 1.0 / (double)totgas : 0.0;

    if(ThisTask == 0)
    {
        printf("DOMAIN_TIMEBINS: balancing %d timebins:", NumTimeBinsToBeBalanced);
        for(int n = 0; n < NumTimeBinsToBeBalanced; n++)
            printf(" [bin=%d grav=%.3g hydro=%.3g]", ListOfTimeBinsToBeBalanced[n],
                   GravCostPerListedTimeBin[n], HydroCostPerListedTimeBin[n]);
        printf("\n");
    }
}
#endif /* DOMAIN_TIMEBINS == 1 */

#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
static double SubcycleWorkTotal = 0.0;
static double SubcycleWorkNormFactor = 0.0;
static float *domainWorkSubcycle = NULL; /* [NTopleaves] per-leaf normalized s>0 subcycle work */
static float *g_subcycle_cost_buf = NULL;
static size_t g_subcycle_cost_cap = 0;

/* Single eligibility predicate for s>0 transport subcycle work across total, top-tree refinement, and leaf sums. */
static inline double domain_subcycle_work(int i)
{
    if(dp_type(i) != 0) {return 0.0;}
    const int n_need = dp_subcycle_need(i);
    return (n_need > 1) ? (double)(n_need - 1) : 0.0;
}

static void domain_init_subcycle_work_total(void)
{
    double local_sub = 0.0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:local_sub) if(NumPart >= 4096)
#endif
    for(int i = 0; i < NumPart; i++)
    {
#ifdef SUBFIND
        if(dp_skip(i)) {continue;}
#endif
        local_sub += domain_subcycle_work(i);
    }
    MPI_Allreduce(&local_sub, &SubcycleWorkTotal, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    SubcycleWorkNormFactor = (SubcycleWorkTotal > 0.0) ? (1.0 / SubcycleWorkTotal) : 0.0;
}
#endif

/* Cached per-particle topleaf index populated by domain_sumCost() and consumed by Pass 4
 * flagging, domain_countToGo(), and domain_exchange() Pass 1 (avoiding 3 redundant O(NumPart)
 * top-tree walks). Invalidated as soon as domain_exchange() mutates P[]/Key[] or a decomposition exits. */
static int   *g_domain_particle_leaf = NULL;
static size_t g_domain_particle_leaf_cap = 0;
static int    g_domain_particle_leaf_n = 0;
static int    g_domain_particle_leaf_valid = 0;
/* Rank-local per-topleaf [count | gas_count] snapshot from domain_sumCost() (before Allreduce),
 * reused by locality-preserving ownership scoring and seeding to avoid extra O(NumPart) scans. */
static int   *g_local_leaf_counts = NULL;
static size_t g_local_leaf_counts_cap = 0;
static int    g_local_leaf_counts_n = 0;
static int    g_local_leaf_counts_valid = 0;

static const double DOMAIN_KEEP_OWNERS_FAIR_SHARE_FLOOR = 1.02;
static int g_domain_assign_stopped_early = 0;
static void domain_assign_load_or_work_balanced_impl(int mode, int multipledomains, double floor_stop_ratio);
static void domain_trim_sumcost_retained(int allow_leaf_free);

static void domain_free_aux_cost_arrays(void)
{
#if (DOMAIN_TIMEBINS == 1)
    /* Backed by persistent g_bin_cost_buf (trimmed below if above retention cap). */
    domainBinGravCost  = NULL;
    domainBinHydroCost = NULL;
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    /* Backed by persistent g_subcycle_cost_buf (trimmed below if above retention cap). */
    domainWorkSubcycle = NULL;
#endif
    domain_trim_sumcost_retained(/*allow_leaf_free=*/!g_domain_particle_leaf_valid);
    domain_records_drop();
}

static inline int domain_particle_leaf_cached(int k)
{
    if(g_domain_particle_leaf_valid && k < g_domain_particle_leaf_n)
    {
        const int leaf = g_domain_particle_leaf[k];
        if(leaf >= 0) {return leaf;}
    }
    return domain_toptree_leaf(Key[k], topNodes);
}

/* Hand the device each particle's destination task, DomainTask[domain_particle_leaf_cached(k)], built on the host from
 * host-local leaves and keys.  Only while the leaf cache is current (the first exchange round of a decomposition);
 * later rounds, and anything the device declines, run on the host. */
static int g_domain_dest_on_device = 0;   /* the device holds the destinations of the current slots (until domain_exchange moves them) */
static void domain_dest_forget(void) {g_domain_dest_on_device = 0; gpu_domain_dest_invalidate();}
static int domain_dest_to_device(int reuse)
{
    if(reuse && g_domain_dest_on_device) {return 1;}
    domain_dest_forget();
    if(!gpu_domain_takes(NumPart)) {return 0;}
    if(!g_domain_particle_leaf_valid || !g_domain_particle_leaf || g_domain_particle_leaf_n != NumPart) {return 0;}
    std::vector<int> dest;
    try {dest.resize((size_t) NumPart);} catch(const std::bad_alloc &) {return 0;}
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NumPart))
#endif
    for(int k = 0; k < NumPart; k++) {dest[(size_t) k] = DomainTask[domain_particle_leaf_cached(k)];}
    g_domain_dest_on_device = gpu_domain_set_dest(dest.data(), NumPart);
    return g_domain_dest_on_device;
}

/* Flag every particle whose top leaf another task owns (Type |= 32) and return the bytes they will take to send, for
 * domain_countToGo.  grnr: the SUBFIND group being decomposed, -1 for all particles.  The flags change P[].Type, so
 * the costing records stop describing the particles here. */
static uint64_t domain_flag_exports(int grnr)
{
    domain_records_drop();
    const uint64_t p_bytes = (uint64_t)(sizeof(struct particle_data) + sizeof(peanokey));
    const uint64_t g_bytes = (uint64_t) sizeof(struct gas_cell_data);
    uint64_t flagged_bytes = 0;
    if(domain_dest_to_device(/*reuse=*/0) && gpu_domain_flag_exports(NumPart, ThisTask, grnr, p_bytes, g_bytes, &flagged_bytes)) {return flagged_bytes;}
    flagged_bytes = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+: flagged_bytes) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, NumPart))
#endif
    for(int k = 0; k < NumPart; k++)
    {
#ifdef SUBFIND
        if(grnr >= 0 && P[k].GrNr != grnr) {continue;}
#endif
        if(DomainTask[domain_particle_leaf_cached(k)] != ThisTask)
        {
            P[k].Type |= 32;
            flagged_bytes += p_bytes + (((P[k].Type & 15) == 0) ? g_bytes : 0ULL);
        }
    }
    (void) grnr;
    return flagged_bytes;
}

/* top-tree leaves asked for per domain segment; below 1 a top tree could hold fewer leaves than segments */
static double domain_toptree_refinement_scale(void)
{
  const double scale = (double) DOMAIN_TOPTREE_REFINEMENT_SCALE;
  return (scale < 1.0) ? 1.0 : scale;
}

/* The floor on top-tree leaves asked for per rank: DOMAIN_MIN_TOPLEAVES_PER_RANK, lowered (never below
 * one) where the rank count alone would take the total request past DOMAIN_MAX_REQUESTED_TOPLEAVES. */
static double domain_min_toptree_leaves_per_rank(void)
{
  const double within_request = (double) DOMAIN_MAX_REQUESTED_TOPLEAVES / (double) NTask;
  double floor = (double) DOMAIN_MIN_TOPLEAVES_PER_RANK;
  if(floor > within_request) {floor = (within_request > 1.0) ? within_request : 1.0;}
  return floor;
}

/* the explicit user controls, applied after the automatic choice */
static int domain_segments_with_user_bounds(int segments)
{
  segments *= DOMAIN_SEGMENTS_SCALE;
  if(segments < DOMAIN_MIN_SEGMENTS_PER_RANK) {segments = DOMAIN_MIN_SEGMENTS_PER_RANK;}
  if(segments > DOMAIN_MAX_SEGMENTS_PER_RANK) {segments = DOMAIN_MAX_SEGMENTS_PER_RANK;}
  return segments;
}

/*! Choose how many contiguous Peano-Hilbert segments each rank is given.  The decomposition
 *  balances work by distributing these, so more of them balance more finely while costing extra
 *  top-tree refinement, an extra pseudo-particle all-gather apiece, and more spatially fragmented
 *  rank territory.  Holding a roughly fixed number of particles per segment is what keeps those in
 *  balance across problem sizes, until the top-tree leaves that asks for in total (segments x ranks x
 *  refinement scale) would pass DOMAIN_MAX_REQUESTED_TOPLEAVES; it cannot go below one segment per
 *  rank, so a very large rank count can still exceed it.  Chosen when the initial conditions are
 *  read and revisited at every full decomposition.  lowered_by_leaf_request (may be NULL) is set
 *  when that limit changed the outcome: fewer segments than without it, or a lowered leaf floor.
 */
int domain_segments_per_rank_for_particles(long long total_particles, int *lowered_by_leaf_request)
{
  const double ideal = (double) total_particles / ((double) DOMAIN_TARGET_PARTICLES_PER_SEGMENT * (double) NTask);
  int automatic = 1;
  while(automatic < DOMAIN_MAX_SEGMENTS_PER_RANK && (double) automatic * 1.5 < ideal) {automatic *= 2;}
  int segments = automatic;
  const double leaves_per_segment_everywhere = (double) NTask * domain_toptree_refinement_scale();
  while(segments > 1 && (double) segments * leaves_per_segment_everywhere > (double) DOMAIN_MAX_REQUESTED_TOPLEAVES) {segments /= 2;}
  const int chosen = domain_segments_with_user_bounds(segments);
  if(lowered_by_leaf_request)
    {
      *lowered_by_leaf_request = (chosen < domain_segments_with_user_bounds(automatic))
                                 || (domain_min_toptree_leaves_per_rank() < (double) DOMAIN_MIN_TOPLEAVES_PER_RANK);
    }
  return chosen;
}


/*! This is the main routine for the domain decomposition.  It acts as a driver routine that allocates various temporary buffers, maps the
 *  particles back onto the periodic box if needed, and then does the domain decomposition, and a final Peano-Hilbert order of all particles as a tuning measure.
 *  With allow_peano_order_cadence set, the caller permits that final ordering to be taken on a cadence rather than on every call (see MAX_DOMAIN_CALLS_BETWEEN_PEANO_ORDERS);
 *  the routine-driven decompositions of the main loop set it, while startup, restart and group finding order every time. */
void domain_Decomposition(int UseAllTimeBins, int SaveKeys, int do_particle_mergesplit_key, int allow_peano_order_cadence)
{
    (void) ghost_require_no_live_pool_for_layout_change("domain_Decomposition");
    gizmo_exit_bad_stop_if_requested("domain:precondition");
    source_reach_map_invalidate();   /* the top-leaf layout is about to change */
    mode_b_host_tree_invalidate();
    int i, ret, retsum; size_t bytes, all_bytes; double t0, t1;
    
    /* call first -before- a merge-split, to be sure particles are in the correct order in the tree */
    // TO: we don't have to call this before merge_and_split particles()
    // Actually we shouldn't because there are tree-walks in merge_and_split_particles().
    //rearrange_particle_sequence();
    /* Release kept neighbour indexes before merge_and_split_particles (whose msplit query builds
     * its own temporary index with cached_idx=NULL) and before decomposition allocations; done
     * prior to cpu_charge(CPU_DOMAIN) so teardown time stays accounted inside CPU_DOMAIN. */
    gpu_step_sidx_invalidate_full();
    /* Close the measure_time chain BEFORE this bracket's own t0. The
     * cpu_chain_sync at the end of the bracket advances the clock to its
     * t1, so without this the interval preceding t0 is charged to nobody. */
    cpu_charge(CPU_DOMAIN, measure_time());
    const double child0_drift = CPU_ChildCharged;
    double t_drift_start = my_second(), t_mergesplit=0, t_rearrange=0, t_drift_loop=0, t_treefree=0, t_boxwrap=0, t_barrier=0;
    if((All.Ti_Current > All.TimeBegin)&&(do_particle_mergesplit_key==1))
    {
        merge_and_split_particles();
    }
    t_mergesplit = timediff(t_drift_start, my_second());
    double t_tmp = my_second();
    rearrange_particle_sequence(1); /* must be called after merge_and_split_particles, and should always be called before new domains are built; the tree is freed below */
    t_rearrange = timediff(t_tmp, my_second());

    UseAllParticles = UseAllTimeBins;

    t_tmp = my_second();
    drift_particles_batch(NULL, NumPart, All.Ti_Current);
    gizmo_exit_bad_stop_if_requested("domain:drift");
    gizmo_mark_kernel_radius_dirty_range(0, NumPart);
    t_drift_loop = timediff(t_tmp, my_second());
    /* The merge/split, the reordering and the drift above are what this row is
     * named for.  What follows -- freeing the tree, resizing particle storage,
     * wrapping the box -- is decomposition work, so the row closes here rather
     * than swallowing it. */
    cpu_charge(CPU_DRIFT, cpu_minus_children(timediff(t_drift_start, my_second()), child0_drift));
    cpu_chain_sync(my_second());
    const double t_dom_rest = my_second();
    const double child0_dom_rest = CPU_ChildCharged;

    t_tmp = my_second();
    /* Logically retire the tree while retaining its SharedSpace buffers for the
     * immediate rebuild after decomposition; resize_particle_storage() below
     * physically releases any retained pool before migrating capacities. */
    force_tree_retire_for_repartition();
    domain_free();
    t_treefree = timediff(t_tmp, my_second());

    /* A restart that raised the particle capacity -- because the parameter file asked for it, or
     * because the run has grown since it started -- has been running on the writer's MaxPart so the
     * serialized tree payload stayed readable (see restart.cc).  The tree is freed just above, so
     * the new value can take effect now. */
    if(old_MaxPart) {All.MaxPart = new_MaxPart; old_MaxPart = 0;}   /* restores a capacity the storage
                                                                       was already allocated with, so it
                                                                       is not a capacity change */

    /* The one point in a step where the particle capacity may be raised or lowered freely: the tree
     * is down, no ghosts are imported, and the active list has not been rebuilt. */
    if(resize_particle_storage(domain_target_particle_capacity()) == 0) {
        ghost_reset_epoch_high_water();   /* the window this decision consumed ends here */
        /* Refused splits are answered only if the capacity now in force could actually take them,
         * under the very predicate that refused them.  A capacity that did not move answers
         * nothing, so the demand survives to the next boundary rather than being forgotten here. */
        const int unmet_now = gizmo_get_unmet_split_demand();
        /* Written exactly as the refusal writes it, truncation included, and against the gas
         * capacity too: a test that is a fraction more generous than the one that refused would
         * clear a demand the next step still cannot meet. */
        const int room     = (int)(REDUC_FAC_FOR_MEMORY_IN_DOMAIN * All.MaxPart);
        const int room_gas = (All.MaxPartGas > 0) ? (int)(REDUC_FAC_FOR_MEMORY_IN_DOMAIN * All.MaxPartGas) : room;
        const int wanted   = NumPart + unmet_now + 1;
        if(unmet_now == 0 || (wanted < room && wanted < room_gas))
          {gizmo_reset_unmet_split_demand();}
    }

#ifdef RANDOMIZE_GRAVTREE_PERIODIC
    /* Draw the frame this decomposition will key against.  Here because the tree is down and no
       ghosts are imported, so nothing holds a coordinate that would be left behind, and because
       the wrapping and the keys that follow are what the moved coordinates have to reach.  Group
       finding runs decompositions of its own and passes UseAllTimeBins=1: those must not move the
       frame, since their catalogues do not go through the un-shift on output.  Group finding is
       translation-invariant anyway, so the frame in force serves it. */
    if(UseAllTimeBins == 0) {domain_apply_random_shift();}
#endif

#ifdef BOX_PERIODIC
    t_tmp = my_second();
    do_box_wrapping();		/* map the particles back onto the box */
    t_boxwrap = timediff(t_tmp, my_second());
#endif

    t_tmp = my_second();
    /* This poll is itself an all-rank reduction, so it synchronizes exactly like the barrier it
     * replaces and drains anything the storage resize above (or any earlier phase) asked to stop
     * for, without adding a collective to the step. */
    gizmo_exit_bad_stop_if_requested("domain:particle_capacity");
    t_barrier = timediff(t_tmp, my_second());
    const double t_drift_end = my_second();
    double t_drift_total = cpu_minus_children(timediff(t_dom_rest, t_drift_end), child0_dom_rest);
    cpu_charge(CPU_DOMAIN, t_drift_total);
    cpu_chain_sync(t_drift_end);
    if(ThisTask == 0) {
        printf("  domain_Decomp drift breakdown: mergesplit=%.4f rearrange=%.4f drift_loop=%.4f treefree=%.4f boxwrap=%.4f barrier=%.4f total=%.4f\n",
               t_mergesplit, t_rearrange, t_drift_loop, t_treefree, t_boxwrap, t_barrier, t_drift_total);
    }
    
    TreeReconstructFlag = 1;	/* ensures that new tree will be constructed */

    /* The particle load moves during a run, so revisit the granularity here -- the only point
     * where the old domain arrays are already freed and the new ones are not yet allocated, so the
     * count and the arrays it sizes can never disagree.  Suspended while a layout is parked, and
     * never reached by the lightweight repartition, which reuses the existing arrays. */
    if(!domain_layout_parked)
      {
        int lowered_by_leaf_request = 0;
        const int segments_wanted = domain_segments_per_rank_for_particles(All.TotNumPart, &lowered_by_leaf_request);
        if(segments_wanted != All.DomainSegmentsPerRank)
          {
            PRINT_STATUS(" ..domain segments per rank: %d -> %d (%lld particles over %d ranks%s)",
                         All.DomainSegmentsPerRank, segments_wanted, (long long) All.TotNumPart, NTask,
                         lowered_by_leaf_request ? "; top-leaf request lowered by DOMAIN_MAX_REQUESTED_TOPLEAVES" : "");
            All.DomainSegmentsPerRank = segments_wanted;
          }
      }

    PRINT_STATUS("Domain decomposition building... (presently allocated=%g MB)", AllocatedBytes / (1024.0 * 1024.0));
    t0 = my_second();

    do
    {
      domain_allocate();

      all_bytes = 0;

      Key = (peanokey *) mymalloc("domain_key", bytes = (sizeof(peanokey) * All.MaxPart));
      all_bytes += bytes;

      toGo = (int *) mymalloc("toGo", bytes = (sizeof(int) * NTask));
      all_bytes += bytes;
      toGoGas = (int *) mymalloc("toGoGas", bytes = (sizeof(int) * NTask));
      all_bytes += bytes;
      toGet = (int *) mymalloc("toGet", bytes = (sizeof(int) * NTask));
      all_bytes += bytes;
      toGetGas = (int *) mymalloc("toGetGas", bytes = (sizeof(int) * NTask));
      all_bytes += bytes;
      list_NumPart = (int *) mymalloc("list_NumPart", bytes = (sizeof(int) * NTask));
      all_bytes += bytes;
      list_N_gas = (int *) mymalloc("list_N_gas", bytes = (sizeof(int) * NTask));
      all_bytes += bytes;
      list_MaxPart = (int *) mymalloc("list_MaxPart", bytes = (sizeof(int) * NTask));
      all_bytes += bytes;
      list_MaxPartGas = (int *) mymalloc("list_MaxPartGas", bytes = (sizeof(int) * NTask));
      all_bytes += bytes;
      list_load = (int *) mymalloc("list_load", bytes = (sizeof(int) * NTask));
      all_bytes += bytes;
      list_loadgas = (int *) mymalloc("list_loadgas", bytes = (sizeof(int) * NTask));
      all_bytes += bytes;
      list_work = (double *) mymalloc("list_work", bytes = (sizeof(double) * NTask));
      all_bytes += bytes;
      list_workgas = (double *) mymalloc("list_workgas", bytes = (sizeof(double) * NTask));
      all_bytes += bytes;
      domainWork = (float *) mymalloc("domainWork", bytes = (MaxTopNodes * sizeof(float)));
      all_bytes += bytes;
      domainWorkGas = (float *) mymalloc("domainWorkGas", bytes = (MaxTopNodes * sizeof(float)));
      all_bytes += bytes;
      domainCount = (int *) mymalloc("domainCount", bytes = (MaxTopNodes * sizeof(int)));
      all_bytes += bytes;
      domainCountGas = (int *) mymalloc("domainCountGas", bytes = (MaxTopNodes * sizeof(int)));
      all_bytes += bytes;

      topNodes = (struct local_topnode_data *) mymalloc("topNodes", bytes =
							(MaxTopNodes * sizeof(struct local_topnode_data)));
      all_bytes += bytes;

	  PRINT_STATUS(" ..using %g MB of temporary storage for domain decomposition... (presently allocated=%g MB)",all_bytes / (1024.0 * 1024.0), AllocatedBytes / (1024.0 * 1024.0));

      domain_compute_local_caps(1);	/* sets DomainMaxPartLocal/DomainMaxGasLocal; reports the ghost-headroom reduction */

      report_memory_usage(&HighMark_domain, "DOMAIN");

      ret = domain_decompose();
        
      /* copy what we need for the topnodes */
      for(i = 0; i < NTopnodes; i++)
      {
          TopNodes[i].StartKey = topNodes[i].StartKey;
          TopNodes[i].Size = topNodes[i].Size;
          TopNodes[i].Daughter = topNodes[i].Daughter;
          TopNodes[i].Leaf = topNodes[i].Leaf;
      }
      gpu_peano_walk_mark_topnodes_dirty();

      myfree(topNodes);
      topNodes = NULL;

      myfree(domainCountGas);
      myfree(domainCount);
      myfree(domainWorkGas);
      myfree(domainWork);
      myfree(list_workgas);
      myfree(list_work);
      myfree(list_loadgas);
      myfree(list_load);
      myfree(list_MaxPartGas);
      myfree(list_MaxPart);
      myfree(list_N_gas);
      myfree(list_NumPart);
      myfree(toGetGas);
      myfree(toGet);
      myfree(toGoGas);
      myfree(toGo);

      MPI_Allreduce(&ret, &retsum, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      if(retsum)
      {
        myfree(Key);
        domain_free();

        if(ThisTask == 0) {printf("Increasing TopNodeAllocFactor=%g  ", All.TopNodeAllocFactor);}

        All.TopNodeAllocFactor *= 1.3;

        PRINT_STATUS("..new value=%g", All.TopNodeAllocFactor);
        double topnode_limit = 1000;
#if (NUMDIMS < 3)
        topnode_limit = 100000; /* 1D/2D problems need many more top nodes because the 3D Peano-Hilbert decomposition wastes refinement on degenerate dimensions */
#endif
        /* Symmetric (follows MPI_Allreduce(&ret,&retsum); All.TopNodeAllocFactor
         * grows identically on every rank). Key + domain are already freed above,
         * so a break would use-after-free below -- soft bad-stop + an immediate
         * all-rank poll drains here before any continuation on freed domain state. */
        if(All.TopNodeAllocFactor > topnode_limit) {printf("something seems to be going seriously wrong here. Stopping.\n"); fflush(stdout); endrun(90000010); gizmo_exit_bad_stop_if_requested("domain:topnode_alloc_factor");}
      }
    }
    while(retsum);

    t1 = my_second();

    PRINT_STATUS(" ..domain decomposition done. (took %g sec)", timediff(t0, t1));
    domain_records_drop();
    domain_dest_forget();
    gpu_domain_end_decomp();   /* retain bounded device scratch across decompositions */
    cpu_charge(CPU_DOMAIN, measure_time());

    /* Per-rank particle-type validation. A bad type must not continue into
     * peano_hilbert_order / topnode compaction / tree alloc below, so soft
     * bad-stop on the first offender and poll AFTER the loop -- all ranks call
     * the poll (one domain-phase Allreduce on the clean path). */
    int first_bad_type = NumPart;
    const int type_check_on_device = gpu_domain_first_bad_type(NumPart, &first_bad_type);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(min:first_bad_type) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, NumPart))
#endif
    for(i = 0; i < (type_check_on_device ? 0 : NumPart); i++) {
        if(P[i].Type > 5 || P[i].Type < 0) {
            if(i < first_bad_type) {first_bad_type = i;}
        }
    }
    if(first_bad_type < NumPart) {
        printf("task=%d:  P[i=%d].Type=%d\n", ThisTask, first_bad_type, P[first_bad_type].Type);
        endrun(90000011);
    }
    gizmo_exit_bad_stop_if_requested("domain:particle_type_check");

    int particles_ordered = 0;
#ifdef SUBFIND
    if(GrNr < 0)			/* we don't do it when SUBFIND is executed for a certain group */
#endif
    /* Order the particles, or let this call ride the cadence. Passing over the reorder is safe: every
     * consumer of Key[] rebuilds it from P[].Pos before reading it, P/CellP/ChimesGasVars move together
     * or not at all, and the domain assignment is key-to-leaf and so independent of the order the
     * particles sit in. What the ordering buys is locality for the SFC tiles and the tree build, which
     * decays with particle exchange rather than with any one decomposition, so it is re-established on
     * a bounded interval of decompositions instead of on each one. */
    {
        if(!allow_peano_order_cadence || DomainCallsSincePeanoOrder >= MAX_DOMAIN_CALLS_BETWEEN_PEANO_ORDERS)
          {particles_ordered = peano_hilbert_order(); DomainCallsSincePeanoOrder = 0;}
        else
          {DomainCallsSincePeanoOrder++;}
    }
    cpu_charge(CPU_PEANO, measure_time());
    mg_free_kept_amg_hierarchy(1); /* every task is here: a reorder frees it before the tree is built */

  LightRepartitionCount = 0; /* reset counter: top tree is fresh */

  /* save keys persistently for potential lightweight repartition */
  if(PersistentKeySize < All.MaxPart) {
      if(PersistentKey) {free(PersistentKey);}
      PersistentKey = (peanokey *) malloc(All.MaxPart * sizeof(peanokey));
      PersistentKeySize = All.MaxPart;
  }
  memcpy(PersistentKey, Key, NumPart * sizeof(peanokey));

  myfree(Key);
  memmove(TopNodes + NTopnodes, DomainTask, NTopnodes * sizeof(int));
  TopNodes = (struct topnode_data *) myrealloc(TopNodes, bytes = (NTopnodes * sizeof(struct topnode_data) + NTopnodes * sizeof(int)));
  PRINT_STATUS(" ..freed %g MByte in top-level domain structure", (MaxTopNodes - NTopnodes) * sizeof(struct topnode_data) / (1024.0 * 1024.0));
  DomainTask = (int *) (TopNodes + NTopnodes);
  force_treeallocate(domain_tree_maxnodes(), All.MaxPartExpandable, -1, (UseAllTimeBins == 0) ? force_tree_remembered_foreign_slots() : 0);   /* group finding gets none */
  gizmo_exit_bad_stop_if_requested("domain:treeallocate"); /* drain a tree-alloc UVM OOM (all-rank) before any tree use */
  reconstruct_timebins(particles_ordered); /* peano_hilbert_order() leaves P[]/CellP[] hot on host until layout_changed prefetches */
  gpu_particles_arena_invalidate(); /* P[] reordered across ranks; arena stale */
  wakeup_sidecar_invalidate();      /* P[] reindexed across ranks → rebuild WakeupDirty from P[] next scan */
  domain_particle_layout_changed("domain_Decomposition", particles_ordered);
  report_memory_ledger_on_growth("post-domain");  /* memory peak (persistent + tree); collective; prints only on growth */
  DomainExtentOutgrownLocal = 0;   /* the extent was just re-measured around every particle */
  if(UseAllTimeBins == 0) {domain_reset_work_history();}  /* group-finding decompositions do not consume it */
}


/*! Lightweight domain repartition: reuses the existing top-tree structure and Peano-Hilbert keys,
 *  only recomputing particle costs, re-splitting, and exchanging particles that changed domain.
 *  Skips: key computation, sorting, top-tree building/combining, and PH reorder.
 *  This is O(N) instead of O(N log N) and avoids expensive MPI tree combination. */
/*! do_particle_mergesplit_key carries the same meaning as in domain_Decomposition: whether this call
    is also the step's refinement pass.  It is 0 when the repartition is being used only to restore
    geometric particle ownership -- a tree rebuild whose particles have drifted into top-leaves owned
    by other tasks needs their ownership back, but must not refine the fluid a second time in the
    same step. */
void domain_Decomposition_light(int UseAllTimeBins, int do_particle_mergesplit_key)
{
    /* fall back to full decomposition if persistent state is not available, or if
       too many consecutive lightweight repartitions have occurred (top tree may be stale);
       checked before the precondition poll so fallback does not run domain:precondition twice */
    if(!PersistentKey || !domain_allocated_flag || LightRepartitionCount >= MAX_LIGHT_REPARTITIONS) {domain_Decomposition(UseAllTimeBins, 0, do_particle_mergesplit_key, 1); return;}
    (void) ghost_require_no_live_pool_for_layout_change("domain_Decomposition_light");
    gizmo_exit_bad_stop_if_requested("domain:precondition");
    source_reach_map_invalidate();   /* the top-leaf layout is about to change */
    mode_b_host_tree_invalidate();
    int i; size_t bytes; double t0, t1;
    LightRepartitionCount++;
    DomainCallsSincePeanoOrder++; /* a repartition exchanges particles, so it decays the ordering just as a full decomposition does */

    gpu_step_sidx_invalidate_full();   /* released before msplit / rearrange / repartition allocations; charged to CPU_DOMAIN */
    /* Close the measure_time chain BEFORE this bracket's own t0. The
     * cpu_chain_sync at the end of the bracket advances the clock to its
     * t1, so without this the interval preceding t0 is charged to nobody. */
    cpu_charge(CPU_DOMAIN, measure_time());
    const double child0_light = CPU_ChildCharged;
    double t_light_start = my_second(), t_light_mergesplit=0, t_light_rearrange=0, t_light_drift=0, t_light_boxwrap=0, t_light_barrier=0;
    if((All.Ti_Current > All.TimeBegin) && (do_particle_mergesplit_key == 1))
    {
        merge_and_split_particles();
    }
    t_light_mergesplit = timediff(t_light_start, my_second());
    double t_tmp_light = my_second();
    rearrange_particle_sequence(1); /* must be called after merge_and_split_particles, and should always be called before new domains are built; the tree is freed below */
    t_light_rearrange = timediff(t_tmp_light, my_second());
    UseAllParticles = UseAllTimeBins;

    double t_tmp2 = my_second();
    drift_particles_batch(NULL, NumPart, All.Ti_Current);
    gizmo_exit_bad_stop_if_requested("domain:light_drift");
    gizmo_mark_kernel_radius_dirty_range(0, NumPart);
    t_light_drift = timediff(t_tmp2, my_second());

#ifdef BOX_PERIODIC
    t_tmp2 = my_second();
    do_box_wrapping();
    t_light_boxwrap = timediff(t_tmp2, my_second());
#endif

    t_tmp2 = my_second();
    /* This poll is itself an all-rank reduction, so it synchronizes like the barrier it replaces
     * and drains any stop raised by drift/box-wrapping before extent checks or key generation. */
    gizmo_exit_bad_stop_if_requested("domain:light_boxwrap");
    t_light_barrier = timediff(t_tmp2, my_second());
    const double t_light_end = my_second();
    double t_light_total = cpu_minus_children(timediff(t_light_start, t_light_end), child0_light);
    cpu_charge(CPU_DRIFT, t_light_total);
    cpu_chain_sync(t_light_end);
    PRINT_STATUS("  domain_light drift breakdown: mergesplit=%.4f rearrange=%.4f drift_loop=%.4f boxwrap=%.4f barrier=%.4f total=%.4f",
                 t_light_mergesplit, t_light_rearrange, t_light_drift, t_light_boxwrap, t_light_barrier, t_light_total);

    /* The lightweight repartition reuses the extent the last full decomposition measured, and the
       Peano key is only meaningful for a particle inside it: the key is read from the mantissa of
       (Pos-DomainCorner)/DomainLen + 1.0 (domain_key_functions.h), which encodes the position only
       while that value stays in [1,2).  A particle outside the extent leaves that range, and the
       key it gets is a valid-looking key for somewhere else -- the top tree spans every Peano cell,
       so nothing downstream can notice.  Only a full decomposition re-measures the extent, so check it here,
       after this step's drift and wrapping have settled the positions the keys will be built from,
       and before anything has been freed or rebuilt.  The test is the exact validity condition
       rather than a padded one, so it fires only when a key would actually be wrong. */
    int extent_outgrown_local = 0;
    if(gpu_domain_extent_outgrown(NumPart, &extent_outgrown_local)) {}   /* on the device, where the positions live */
    else if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NumPart))
    {   /* on all threads: only whether any particle fails the test matters, so there is no early exit to keep */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:extent_outgrown_local)
#endif
        for(int k = 0; k < NumPart; k++)
        {
            if(position_outside_domain_extent(P[k].Pos[0], P[k].Pos[1], P[k].Pos[2], DomainCorner[0], DomainCorner[1], DomainCorner[2], DomainLen))
                {extent_outgrown_local = 1;}
        }
    }
    else
    {
        for(i = 0; i < NumPart; i++)
        {
            if(position_outside_domain_extent(P[i].Pos[0], P[i].Pos[1], P[i].Pos[2], DomainCorner[0], DomainCorner[1], DomainCorner[2], DomainLen))
                {extent_outgrown_local = 1; break;}
        }
    }
    int extent_outgrown = 0;
    MPI_Allreduce(&extent_outgrown_local, &extent_outgrown, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(extent_outgrown)
    {
        if(ThisTask == 0) {printf("Domain: the particles have moved outside the bounds the domain was built on, so the Peano keys the lightweight repartition reuses are no longer valid there; forcing a full decomposition. If this fires often, widen the margin domain_findExtent() puts around the particles.\n"); fflush(stdout);}
        /* This call re-measures the extent and rebuilds the top tree from it.  Merging and
           splitting is skipped either way: if this call was asked for it, that pass already ran at
           the top of this routine and running it twice in one step would refine twice; if it was
           not, the caller does not want it at all. */
        domain_Decomposition(UseAllTimeBins, 0, 0, 1);
        return;
    }

    PRINT_STATUS("Domain decomposition (lightweight)...");
    t0 = my_second();

    /* logically retire force tree while retaining its SharedSpace buffers for the immediate
     * reallocation at the end of this repartition; keep domain structures (TopNodes, DomainTask) */
    force_tree_retire_for_repartition();

    TreeReconstructFlag = 1;

    int multipledomains = All.DomainSegmentsPerRank;

    /* Only a full decomposition sizes this, but All.MaxPart can grow between two of them
       (resize_particle_storage), and both key loops here write one entry per local particle. */
    if(PersistentKeySize < All.MaxPart) {
        if(PersistentKey) {free(PersistentKey);}
        PersistentKey = (peanokey *) malloc(All.MaxPart * sizeof(peanokey));
        PersistentKeySize = All.MaxPart;
    }

    /* recompute keys for particles that may have drifted across cell boundaries */
    Key = PersistentKey; /* reuse persistent key storage directly */
    if(!gpu_domain_peano_keys(Key, NumPart))
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, NumPart))
#endif
        for(int k = 0; k < NumPart; k++)
        {
            Key[k] = domain_peano_key(k);
        }
    }

    /* Lightweight repartition keeps the existing global TopNodes untouched: domain_toptree_leaf()
       walks the compact persistent TopNodes directly when topNodes == NULL, avoiding a ~37 MB
       topNodes_light allocation/copy/free on every light step and halving top-tree cache footprint. */
    topNodes = NULL;

    /* recompute per-particle costs */
    for(i = 0; i < 6; i++) {NtypeLocal[i] = 0;}
    particle_total_cost = (float *) mymalloc("particle_total_cost", NumPart * sizeof(float));
    particle_hydro_cost = (float *) mymalloc("particle_hydro_cost", NumPart * sizeof(float));
    domain_compute_particle_costs();
    sumup_large_ints(6, NtypeLocal, Ntype);
    for(i = 0, totpartcount = 0; i < 6; i++) {totpartcount += Ntype[i];}
    {
        double loc_cg[2] = {gravcost, gascost}, glob_cg[2] = {0.0, 0.0};
        MPI_Allreduce(loc_cg, glob_cg, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        totgravcost = glob_cg[0];
        totgascost  = glob_cg[1];
    }

#if (DOMAIN_TIMEBINS == 1)
    domain_init_timebin_costs();
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    domain_init_subcycle_work_total();
#endif

    /* allocate work/count arrays */
    domainWork = (float *) mymalloc("domainWork", NTopnodes * sizeof(float));
    domainWorkGas = (float *) mymalloc("domainWorkGas", NTopnodes * sizeof(float));
    domainCount = (int *) mymalloc("domainCount", NTopnodes * sizeof(int));
    domainCountGas = (int *) mymalloc("domainCountGas", NTopnodes * sizeof(int));

    /* recompute costs per top-tree leaf (TopNodes[k].Leaf & NTopleaves are unchanged in light decomp) */
    domain_sumCost_ex(/*skip_walk_toptree=*/1);

    /* free cost caches (LIFO: domainCountGas is on top, but we need them for the split below,
       so free cost arrays first since they sit below domainWork on the stack) */
    /* Actually cost arrays are above domainWork... let's just keep them all alive until the end. */

    /* allocate list arrays for the split/assignment */
    toGo = (int *) mymalloc("toGo", NTask * sizeof(int));
    toGoGas = (int *) mymalloc("toGoGas", NTask * sizeof(int));
    toGet = (int *) mymalloc("toGet", NTask * sizeof(int));
    toGetGas = (int *) mymalloc("toGetGas", NTask * sizeof(int));
    list_NumPart = (int *) mymalloc("list_NumPart", NTask * sizeof(int));
    list_N_gas = (int *) mymalloc("list_N_gas", NTask * sizeof(int));
    list_MaxPart = (int *) mymalloc("list_MaxPart", NTask * sizeof(int));
    list_MaxPartGas = (int *) mymalloc("list_MaxPartGas", NTask * sizeof(int));
    list_load = (int *) mymalloc("list_load", NTask * sizeof(int));
    list_loadgas = (int *) mymalloc("list_loadgas", NTask * sizeof(int));
    list_work = (double *) mymalloc("list_work", NTask * sizeof(double));
    list_workgas = (double *) mymalloc("list_workgas", NTask * sizeof(double));

    domain_compute_local_caps(0);	/* light repartition: same caps, silent (matches historical no-report here) */

    /* Snapshot current segments and owners on the host heap with collective admission (never touches
     * the Base arena and never hard-exits on memory pressure; if any rank lacks the per-leaf count
     * snapshot or fails allocation, all skip locality and immediately release scratch capacity). */
    const int n_segments_light = multipledomains * NTask;
    std::vector<int> prev_start, prev_end, prev_owner, fresh_start, fresh_end, prev_leaf_owner;
    auto release_light_snaps = [&]() {
        std::vector<int>().swap(prev_start);
        std::vector<int>().swap(prev_end);
        std::vector<int>().swap(prev_owner);
        std::vector<int>().swap(fresh_start);
        std::vector<int>().swap(fresh_end);
        std::vector<int>().swap(prev_leaf_owner);
    };
    int light_snap_ok = (g_local_leaf_counts_valid && g_local_leaf_counts && g_local_leaf_counts_n == NTopleaves) ? 1 : 0;
    if(light_snap_ok)
    {
        try
        {
            prev_start.resize((size_t) n_segments_light);
            prev_end.resize((size_t) n_segments_light);
            prev_owner.resize((size_t) n_segments_light);
            fresh_start.resize((size_t) n_segments_light);
            fresh_end.resize((size_t) n_segments_light);
            prev_leaf_owner.resize((size_t) NTopleaves);
            for(int s = 0; s < n_segments_light; s++)
            {
                prev_start[(size_t) s] = DomainStartList[s];
                prev_end[(size_t) s]   = DomainEndList[s];
                prev_owner[(size_t) s] = DomainTask[DomainStartList[s]];
            }
            std::copy(DomainTask, DomainTask + NTopleaves, prev_leaf_owner.begin());
        }
        catch(const std::bad_alloc &)
        {
            light_snap_ok = 0;
            release_light_snaps();
        }
    }
    int light_snap_all = 0;
    MPI_Allreduce(&light_snap_ok, &light_snap_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!light_snap_all) {release_light_snaps();}

    /* re-split and re-assign */
    const double pre_leaf_share = (!UseAllParticles) ? domain_largest_refinable_leaf_share() : 0.0;
    const double light_floor_stop = (light_snap_all && (UseAllParticles || pre_leaf_share <= LIGHT_REPARTITION_LEAF_SHARE_LIMIT / NTask))
                                  ? DOMAIN_KEEP_OWNERS_FAIR_SHARE_FLOOR : 0.0;
    int used_mode = 1, stopped_early = 0;
    domain_findSplit_work_balanced(multipledomains * NTask, NTopleaves);
    if(light_snap_all)
    {
        std::copy(DomainStartList, DomainStartList + n_segments_light, fresh_start.begin());
        std::copy(DomainEndList, DomainEndList + n_segments_light, fresh_end.begin());
    }
    domain_assign_load_or_work_balanced_impl(1, multipledomains, light_floor_stop);
    stopped_early = g_domain_assign_stopped_early;

    int status = domain_check_memory_bound(multipledomains);
    if(status != 0 && stopped_early)
    {
        /* Restore original split order before re-running full polish so tie-breaking matches
         * the un-shortcutted work-balanced assignment before deciding on memory bounds. */
        if(light_snap_all)
        {
            std::copy(fresh_start.begin(), fresh_start.end(), DomainStartList);
            std::copy(fresh_end.begin(), fresh_end.end(), DomainEndList);
        }
        domain_assign_load_or_work_balanced_impl(1, multipledomains, 0.0);
        stopped_early = 0;
        status = domain_check_memory_bound(multipledomains);
    }
    if(status != 0)
    {
        used_mode = 0;
        domain_findSplit_load_balanced(multipledomains * NTask, NTopleaves);
        if(light_snap_all)
        {
            std::copy(DomainStartList, DomainStartList + n_segments_light, fresh_start.begin());
            std::copy(DomainEndList, DomainEndList + n_segments_light, fresh_end.begin());
        }
        domain_assign_load_or_work_balanced_impl(0, multipledomains, light_floor_stop);
        stopped_early = g_domain_assign_stopped_early;
        status = domain_check_memory_bound(multipledomains);
        if(status != 0 && stopped_early)
        {
            if(light_snap_all)
            {
                std::copy(fresh_start.begin(), fresh_start.end(), DomainStartList);
                std::copy(fresh_end.begin(), fresh_end.end(), DomainEndList);
            }
            domain_assign_load_or_work_balanced_impl(0, multipledomains, 0.0);
            stopped_early = 0;
            status = domain_check_memory_bound(multipledomains);
        }
        if(status != 0) {if(ThisTask == 0) {printf("Lightweight repartition: memory bound violated.\n");}}
    }
    /* every input is reduced across ranks and the assignment is identical on all of them, so all take the same branch */
    int give_way_to_full = 0;
    double leaf_share = 0;
    if(status == 0 && !UseAllParticles && domain_assigned_objective > 0)
    {
        leaf_share = pre_leaf_share;
        give_way_to_full = (leaf_share > LIGHT_REPARTITION_LEAF_SHARE_LIMIT / NTask)
                        && (leaf_share >= LIGHT_REPARTITION_LEAF_LIMITED_FRACTION * domain_assigned_objective)
                        && (leaf_share > LIGHT_REPARTITION_LEAF_SHARE_GROWTH * domain_leaf_share_after_full);
    }

    /* The fresh assignment above (whether work-balanced or load-balanced retry) sets the balance to meet;
       keep particles resident where possible (trying both the existing segment boundaries and locality-seeded
       ownership on the fresh split, installing whichever migrates strictly fewer actual bytes while meeting
       every per-quantity bound [with the 2% fair-share floor] and both strict memory caps). */
    int kept_owners = 0;
    if(status == 0 && !give_way_to_full && light_snap_all)
    {
        kept_owners = domain_light_keep_owners(multipledomains, prev_start.data(), prev_end.data(),
                                               prev_owner.data(), prev_leaf_owner.data(),
                                               fresh_start.data(), fresh_end.data());
    }
    /* If keep-owners declined and the fresh split stopped early at the fair-share floor,
     * restore the saved split order, run full polish, and verify memory bounds (honoring the
     * load-balanced fallback if needed) before installing the fresh split. */
    if(status == 0 && !give_way_to_full && !kept_owners && stopped_early)
    {
        if(light_snap_all)
        {
            std::copy(fresh_start.begin(), fresh_start.end(), DomainStartList);
            std::copy(fresh_end.begin(), fresh_end.end(), DomainEndList);
        }
        domain_assign_load_or_work_balanced_impl(used_mode, multipledomains, 0.0);
        status = domain_check_memory_bound(multipledomains);
        if(status != 0 && used_mode == 1)
        {
            domain_findSplit_load_balanced(multipledomains * NTask, NTopleaves);
            domain_assign_load_or_work_balanced_impl(0, multipledomains, 0.0);
            status = domain_check_memory_bound(multipledomains);
            if(status != 0) {if(ThisTask == 0) {printf("Lightweight repartition: memory bound violated.\n");}}
        }
    }
    release_light_snaps();

    /* Freed only after the memory-bound retry and domain_light_keep_owners above, both of which read these arrays. */
    domain_free_aux_cost_arrays();
    if(give_way_to_full)
    {
        if(ThisTask == 0) {printf("Domain: one top leaf holds %g of a balanced quantity (fair share %g, largest task share %g, %g after the last full decomposition), which a lightweight repartition cannot split. Rebuilding the top tree with a full decomposition.\n",
                                  leaf_share, 1.0 / NTask, domain_assigned_objective, domain_leaf_share_after_full);}
        g_domain_particle_leaf_valid = 0;
        g_local_leaf_counts_valid = 0;
        domain_trim_sumcost_retained(/*allow_leaf_free=*/1);
        domain_light_free_work_arrays();
        Key = NULL;
        /* merge/split already ran at the top of this call */
        domain_Decomposition(UseAllTimeBins, 0, 0, 1);
        return;
    }

    /* flag particles that need to move and accumulate exact export bytes for domain_countToGo() */
    domain_flagged_export_bytes = domain_flag_exports(/*grnr=*/-1);
    domain_flagged_bytes_valid = 1;

    /* exchange particles */
    int ret; size_t exchange_limit;
    const size_t exchange_overhead = NTask * (24 * sizeof(int) + 16 * sizeof(MPI_Request));
    const size_t exchange_min_package = sizeof(struct particle_data) + sizeof(struct gas_cell_data) + sizeof(peanokey);
    do
    {
        /* arena-capacity guard. FreeBytes is size_t, so the old `FreeBytes - overhead`
         * underflowed (never <=0) when the arena was too small -- a dead check that let
         * exchange-OOM fall through to the rank-divergent allocator. Guard explicitly and
         * request a graceful symmetric stop (drained at the all-rank poll below). */
        if(FreeBytes <= exchange_overhead + exchange_min_package) {
            printf("task=%d: domain exchange arena exhausted (FreeBytes=%g MB)\n", ThisTask, FreeBytes / (1024.0 * 1024.0));
            endrun(90000012);
            exchange_limit = exchange_min_package;   /* avoid size_t underflow; poll below exits before use */
        } else {
            exchange_limit = FreeBytes - exchange_overhead;
        }
        ret = domain_countToGo(exchange_limit);
        /* predicted post-exchange occupancy from the toGo/toGet just computed -- guard
         * BEFORE domain_exchange() receives into P[]/CellP[] so an overflow never overruns
         * the arrays (per-rank condition, drained at the all-rank poll). */
        {
            int n; long long ng_out = 0, ng_in = 0, gas_out = 0, gas_in = 0;
            for(n = 0; n < NTask; n++) {ng_out += toGo[n]; ng_in += toGet[n]; gas_out += toGoGas[n]; gas_in += toGetGas[n];}
            if((long long)NumPart - ng_out + ng_in > All.MaxPart)    {endrun(90000015);}
            if((long long)N_gas   - gas_out + gas_in > All.MaxPartGas) {endrun(90000016);}
        }
        gizmo_exit_bad_stop_if_requested("domain:exchange_capacity");
        domain_exchange();
        gizmo_exit_bad_stop_if_requested("domain:exchange");
    }
    while(ret > 0);

    domain_light_free_work_arrays();
    g_domain_particle_leaf_valid = 0;
    g_local_leaf_counts_valid = 0;
    domain_trim_sumcost_retained(/*allow_leaf_free=*/1);
    domain_dest_forget();
    gpu_domain_end_decomp();   /* retain bounded device scratch across repartitions */

    t1 = my_second();
    PRINT_STATUS(" ..lightweight domain repartition done. (took %g sec%s)", timediff(t0, t1), kept_owners ? "; segments kept with their owners" : "");
    cpu_charge(CPU_DOMAIN, measure_time());

    /* Key aliases PersistentKey (bound at entry) and is maintained in lockstep across
     * domain_exchange(); PersistentKey is private to domain.cc and recomputed from
     * domain_peano_key() at the start of every domain_Decomposition_light(). */
    Key = NULL; /* detach alias after exchange */

    force_treeallocate(domain_tree_maxnodes(), All.MaxPartExpandable, -1, (UseAllTimeBins == 0) ? force_tree_remembered_foreign_slots() : 0);   /* group finding gets none */
    gizmo_exit_bad_stop_if_requested("domain:treeallocate_light"); /* drain a tree-alloc UVM OOM (all-rank) before any tree use */
    reconstruct_timebins();
    wakeup_sidecar_invalidate();   /* light repartition rearranged + exchanged particles → rebuild WakeupDirty next scan */
    domain_particle_layout_changed("domain_Decomposition_light", 0);
    report_memory_ledger_on_growth("post-domain-light");  /* same memory boundary as full decomposition; collective; growth-gated */
    if(UseAllTimeBins == 0) {domain_reset_work_history();}
}


/* One rank's worst holding relative to its bound in the targeted locality solver, ordered worst first:
   the larger excess, then the lower quantity, then the lower rank. */
struct keep_owners_rank {double excess; int quantity, task;};
static bool keep_owners_rank_worse(const keep_owners_rank &a, const keep_owners_rank &b)
{
    return (a.excess > b.excess) || (a.excess == b.excess && (a.quantity < b.quantity || (a.quantity == b.quantity && a.task < b.task)));
}

/* Number of balanced quantities active in the current decomposition (matches domain_assign_load_or_work_balanced). */
static int domain_keep_owners_num_quantities(int *has_subcycle_out, int *base_quantities_out)
{
#if (DOMAIN_TIMEBINS == 1)
    const int base_quantities = 4 + 2 * NumTimeBinsToBeBalanced;
#else
    const int base_quantities = 4;
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    const int has_subcycle = (domainWorkSubcycle != NULL && SubcycleWorkTotal > 0.0) ? 1 : 0;
#else
    const int has_subcycle = 0;
#endif
    if(has_subcycle_out) {*has_subcycle_out = has_subcycle;}
    if(base_quantities_out) {*base_quantities_out = base_quantities;}
    return base_quantities + has_subcycle;
}

/* Minimum fair-share ceiling (2%) for locality-preserving ownership bounds: never loosens any quantity whose
 * fresh baseline maximum is already >2% above fair share (exact bq preserved on imbalanced bottlenecks such as
 * DOMAIN_TIMEBINS=1 gravity bins), while allowing sub-2% needle-point bounds to absorb 0.5-2% drift so
 * multi-quantity over-fitting does not reject 90%+ resident maps and trigger a full-box particle shuffle.
 * Memory caps (DomainMaxPartLocal / DomainMaxGasLocal) remain strict hard bounds. */
/* Exact-floor constant declared above domain_Decomposition_light. */

/* Single-source-of-truth selector mapping balanced quantity index `q` to its per-leaf array. */
static inline void domain_keep_owners_select_array(int q, int base_quantities, int has_subcycle,
                                                   const float **farr_out, const int **iarr_out)
{
    const float *farr = NULL;
    const int   *iarr = NULL;
    if(q == 0)      {farr = domainWork;}
    else if(q == 1) {iarr = domainCount;}
    else if(q == 2) {farr = domainWorkGas;}
    else if(q == 3) {iarr = domainCountGas;}
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    else if(has_subcycle && q == base_quantities) {farr = domainWorkSubcycle;}
#endif
#if (DOMAIN_TIMEBINS == 1)
    else {
        const int k = (q - 4) % NumTimeBinsToBeBalanced;
        farr = (q - 4 < NumTimeBinsToBeBalanced)
             ? (domainBinGravCost  + (size_t) k * (size_t) NTopleaves)
             : (domainBinHydroCost + (size_t) k * (size_t) NTopleaves);
    }
#endif
    (void) base_quantities; (void) has_subcycle;
    *farr_out = farr;
    *iarr_out = iarr;
}

/* Compute per-quantity bounds (`bound[q] = max(bq, fair_q * DOMAIN_KEEP_OWNERS_FAIR_SHARE_FLOOR)`, clamped to
 * memory caps) and roundoff allowances (`roundoff[q]`) from the currently installed baseline `DomainTask[]`.
 * Every rank reads identical globally reduced leaf arrays. */
static void domain_keep_owners_baseline_bounds(int n_quantities, int base_quantities, int has_subcycle,
                                               std::vector<double> &bound, std::vector<double> &roundoff)
{
    bound.assign((size_t) n_quantities, 0.0);
    roundoff.assign((size_t) n_quantities, 0.0);
    int nblk = 1;
    const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n_quantities * (long long) NTopleaves);
#ifdef _OPENMP
    if(threaded && n_quantities > 1) {nblk = omp_get_max_threads();}
#endif
    if(nblk < 1) {nblk = 1;}
    if(nblk > n_quantities && n_quantities > 0) {nblk = n_quantities;}
    std::vector<double> thr_hold((size_t) nblk * (size_t) NTask, 0.0);

#ifdef _OPENMP
#pragma omp parallel num_threads(nblk) if(threaded && nblk > 1)
#endif
    {
#ifdef _OPENMP
        const int tid = (threaded && nblk > 1) ? omp_get_thread_num() : 0;
#else
        const int tid = 0;
#endif
        double *task_hold = thr_hold.data() + (size_t) tid * (size_t) NTask;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for(int q = 0; q < n_quantities; q++)
        {
            const float *farr = NULL;
            const int   *iarr = NULL;
            domain_keep_owners_select_array(q, base_quantities, has_subcycle, &farr, &iarr);
            std::fill(task_hold, task_hold + NTask, 0.0);
            double tot_q = 0.0;
            if(farr)
            {
                for(int leaf = 0; leaf < NTopleaves; leaf++)
                {
                    const double v = (double) farr[leaf];
                    tot_q += v;
                    task_hold[(size_t) DomainTask[leaf]] += v;
                }
            }
            else if(iarr)
            {
                for(int leaf = 0; leaf < NTopleaves; leaf++)
                {
                    const double v = (double) iarr[leaf];
                    tot_q += v;
                    task_hold[(size_t) DomainTask[leaf]] += v;
                }
            }
            double bq = 0.0;
            for(int t = 0; t < NTask; t++) {if(task_hold[(size_t) t] > bq) {bq = task_hold[(size_t) t];}}
            const double fair_q = (NTask > 0) ? (tot_q / (double) NTask) : tot_q;
            double b_tol = DMAX(bq, fair_q * DOMAIN_KEEP_OWNERS_FAIR_SHARE_FLOOR);
            if(q == 1 && (double) DomainMaxPartLocal > bq && b_tol > (double) DomainMaxPartLocal) {b_tol = (double) DomainMaxPartLocal;}
            if(q == 3 && (double) DomainMaxGasLocal  > bq && b_tol > (double) DomainMaxGasLocal)  {b_tol = (double) DomainMaxGasLocal;}
            bound[(size_t) q] = b_tol;
            roundoff[(size_t) q] = 1.0e-9 * b_tol + 1.0e-12 * tot_q;
        }
    }
}

/* Fill per-segment quantity table `seg[s * n_quantities + q]` for segments `[seg_start[s], seg_end[s]]`. */
static void domain_keep_owners_fill_seg_table(int n_segments, const int *seg_start, const int *seg_end,
                                              int n_quantities, int base_quantities, int has_subcycle,
                                              std::vector<double> &seg)
{
    seg.assign((size_t) n_segments * (size_t) n_quantities, 0.0);
    const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n_quantities * (long long) NTopleaves);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded && n_quantities > 1)
#endif
    for(int q = 0; q < n_quantities; q++)
    {
        const float *farr = NULL;
        const int   *iarr = NULL;
        domain_keep_owners_select_array(q, base_quantities, has_subcycle, &farr, &iarr);
        if(farr)
        {
            for(int s = 0; s < n_segments; s++)
            {
                double sum = 0.0;
                for(int leaf = seg_start[s]; leaf <= seg_end[s]; leaf++) {sum += (double) farr[leaf];}
                seg[(size_t) s * (size_t) n_quantities + (size_t) q] = sum;
            }
        }
        else if(iarr)
        {
            for(int s = 0; s < n_segments; s++)
            {
                double sum = 0.0;
                for(int leaf = seg_start[s]; leaf <= seg_end[s]; leaf++) {sum += (double) iarr[leaf];}
                seg[(size_t) s * (size_t) n_quantities + (size_t) q] = sum;
            }
        }
    }
}

/* Build a deterministic balanced initial segment->rank assignment (every rank gets exactly `multipledomains`
 * segments) seeded from preferred resident owners `(pref_owner[s], pref_bytes[s])`. Segments that fit their
 * preferred owner's slot count and memory cap stay home; overflow segments are placed greedily by probing a
 * deterministic window of up to 64 open ranks (falling back to the lowest-score open rank if none fits the cap,
 * leaving feasibility repair to the swap solver and memory-cap check). Returns 1 if a complete seed was formed,
 * 0 if no open rank remained. */
static int domain_seed_owners_from_prefs(int multipledomains, const std::vector<double> &seg, int n_quantities,
                                         const std::vector<double> &bound, const std::vector<double> &roundoff,
                                         const std::vector<int> &pref_owner, const std::vector<double> &pref_bytes,
                                         std::vector<int> &out_owner)
{
    const int n_segments = multipledomains * NTask;
    out_owner.assign((size_t) n_segments, -1);
    std::vector<int> order((size_t) n_segments);
    for(int s = 0; s < n_segments; s++) {order[(size_t) s] = s;}
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if(pref_bytes[(size_t) a] != pref_bytes[(size_t) b]) {return pref_bytes[(size_t) a] > pref_bytes[(size_t) b];}
        return a < b;
    });

    const double cap_particles = DOMAIN_MEMORY_SAFETY_FRACTION * DomainMaxPartLocal;
    const double cap_gas       = DOMAIN_MEMORY_SAFETY_FRACTION * DomainMaxGasLocal;
    std::vector<int> per_task((size_t) NTask, 0);
    /* Track ALL balanced quantities (work, load, gas work, gas load, per-timebin grav/hydro, subcycle)
     * so overflow placement minimizes the true max normalized excess instead of only (work, load, gas). */
    std::vector<double> t_held((size_t) NTask * (size_t) n_quantities, 0.0);
    std::vector<double> inv_lim((size_t) n_quantities, 0.0);
    for(int q = 0; q < n_quantities; q++)
    {
        const double lim = bound[(size_t) q] + roundoff[(size_t) q];
        inv_lim[(size_t) q] = (lim > 0.0) ? (1.0 / lim) : 0.0;
    }

    std::vector<int> overflow;
    overflow.reserve((size_t) n_segments);
    for(int idx = 0; idx < n_segments; idx++)
    {
        const int s = order[(size_t) idx];
        const int t = pref_owner[(size_t) s];
        const double *srow = &seg[(size_t) s * (size_t) n_quantities];
        const double sl = srow[1];
        const double sg = srow[3];
        int fits_home = (t >= 0 && t < NTask && per_task[(size_t) t] < multipledomains
                         && t_held[(size_t) t * (size_t) n_quantities + 1] + sl <= cap_particles
                         && t_held[(size_t) t * (size_t) n_quantities + 3] + sg <= cap_gas) ? 1 : 0;
        if(fits_home)
        {
            const double *hrow = &t_held[(size_t) t * (size_t) n_quantities];
            for(int q = 0; q < n_quantities; q++)
            {
                const double lim = bound[(size_t) q] + roundoff[(size_t) q];
                if(lim > 0.0 && hrow[q] + srow[q] > lim) {fits_home = 0; break;}
            }
        }
        if(fits_home)
        {
            out_owner[(size_t) s] = t;
            per_task[(size_t) t]++;
            double *hrow = &t_held[(size_t) t * (size_t) n_quantities];
            for(int q = 0; q < n_quantities; q++) {hrow[q] += srow[q];}
        }
        else
        {
            overflow.push_back(s);
        }
    }

    if(!overflow.empty())
    {
        std::vector<double> seg_heavy((size_t) n_segments, 0.0);
        for(int s : overflow)
        {
            const double *srow = &seg[(size_t) s * (size_t) n_quantities];
            double mx = 0.0;
            for(int q = 0; q < n_quantities; q++)
            {
                const double v = srow[q] * inv_lim[(size_t) q];
                if(v > mx) {mx = v;}
            }
            seg_heavy[(size_t) s] = mx;
        }
        std::sort(overflow.begin(), overflow.end(), [&](int a, int b) {
            if(seg_heavy[(size_t) a] != seg_heavy[(size_t) b]) {return seg_heavy[(size_t) a] > seg_heavy[(size_t) b];}
            return a < b;
        });
        /* Flat L1-resident indexed binary min-heap of open ranks ordered by ascending (key, task),
         * bit-identical to std::set<std::pair<double, int>> with zero per-node heap allocations. */
        struct IndexedTaskMinHeap {
            std::vector<int> heap;
            std::vector<int> pos;
            std::vector<double> key;
            int sz = 0;
            void init(int ntask) {
                heap.resize((size_t) ntask);
                pos.assign((size_t) ntask, -1);
                key.assign((size_t) ntask, 0.0);
                sz = 0;
            }
            inline bool less_task(int a, int b) const {
                const double ka = key[(size_t) a], kb = key[(size_t) b];
                return (ka < kb) || (ka == kb && a < b);
            }
            inline void sift_up(int i) {
                const int t = heap[(size_t) i];
                while(i > 0) {
                    const int p = (i - 1) >> 1;
                    if(!less_task(t, heap[(size_t) p])) {break;}
                    heap[(size_t) i] = heap[(size_t) p];
                    pos[(size_t) heap[(size_t) i]] = i;
                    i = p;
                }
                heap[(size_t) i] = t;
                pos[(size_t) t] = i;
            }
            inline void sift_down(int i) {
                const int t = heap[(size_t) i];
                while(true) {
                    const int l = (i << 1) + 1;
                    if(l >= sz) {break;}
                    const int r = l + 1;
                    const int c = (r < sz && less_task(heap[(size_t) r], heap[(size_t) l])) ? r : l;
                    if(!less_task(heap[(size_t) c], t)) {break;}
                    heap[(size_t) i] = heap[(size_t) c];
                    pos[(size_t) heap[(size_t) i]] = i;
                    i = c;
                }
                heap[(size_t) i] = t;
                pos[(size_t) t] = i;
            }
            inline void push(int t, double val) {
                key[(size_t) t] = val;
                const int i = sz++;
                heap[(size_t) i] = t;
                pos[(size_t) t] = i;
                sift_up(i);
            }
            inline void update(int t, double val) {
                const int i = pos[(size_t) t];
                if(i < 0) {return;}
                const double old = key[(size_t) t];
                key[(size_t) t] = val;
                if(val < old) {sift_up(i);}
                else if(val > old) {sift_down(i);}
            }
            inline void erase(int t) {
                const int i = pos[(size_t) t];
                if(i < 0) {return;}
                const int last = heap[(size_t) --sz];
                pos[(size_t) t] = -1;
                if(i < sz) {
                    heap[(size_t) i] = last;
                    pos[(size_t) last] = i;
                    sift_up(i);
                    sift_down(i);
                }
            }
            /* Read-only top-k extraction in exact ascending (key, task) order via a fixed stack frontier. */
            inline int top_k(int k_max, int *out) const {
                if(sz <= 0 || k_max <= 0) {return 0;}
                constexpr int MAX_TOP_K = 64;
                int lim = (k_max < sz) ? k_max : sz;
                if(lim > MAX_TOP_K) {lim = MAX_TOP_K;}
                int f_idx[MAX_TOP_K + 1];
                int f_sz = 1;
                f_idx[0] = 0;
                int n_out = 0;
                auto f_push = [&](int hi) {
                    int fi = f_sz++;
                    while(fi > 0) {
                        const int fp = (fi - 1) >> 1;
                        if(!less_task(heap[(size_t) hi], heap[(size_t) f_idx[fp]])) {break;}
                        f_idx[fi] = f_idx[fp];
                        fi = fp;
                    }
                    f_idx[fi] = hi;
                };
                while(n_out < lim && f_sz > 0) {
                    const int best_hi = f_idx[0];
                    const int last_hi = f_idx[--f_sz];
                    if(f_sz > 0) {
                        int fi = 0;
                        while(true) {
                            const int fl = (fi << 1) + 1;
                            if(fl >= f_sz) {break;}
                            const int fr = fl + 1;
                            const int fc = (fr < f_sz && less_task(heap[(size_t) f_idx[fr]], heap[(size_t) f_idx[fl]])) ? fr : fl;
                            if(!less_task(heap[(size_t) f_idx[fc]], heap[(size_t) last_hi])) {break;}
                            f_idx[fi] = f_idx[fc];
                            fi = fc;
                        }
                        f_idx[fi] = last_hi;
                    }
                    out[n_out++] = heap[(size_t) best_hi];
                    if(n_out < lim) {
                        const int cl = (best_hi << 1) + 1;
                        if(cl < sz) {f_push(cl);}
                        if(cl + 1 < sz) {f_push(cl + 1);}
                    }
                }
                return n_out;
            }
        };

        IndexedTaskMinHeap open_by_score;
        open_by_score.init(NTask);
        std::vector<IndexedTaskMinHeap> open_by_qty((size_t) n_quantities);
        for(int q = 0; q < n_quantities; q++)
        {
            if(inv_lim[(size_t) q] > 0.0) {open_by_qty[(size_t) q].init(NTask);}
        }
        auto compute_task_score = [&](int t) -> double {
            const double *hrow = &t_held[(size_t) t * (size_t) n_quantities];
            double sc = 0.0;
            for(int q = 0; q < n_quantities; q++)
            {
                if(inv_lim[(size_t) q] <= 0.0) {continue;}
                const double v = hrow[q] * inv_lim[(size_t) q];
                if(v > sc) {sc = v;}
            }
            return sc;
        };
        for(int t = 0; t < NTask; t++)
        {
            if(per_task[(size_t) t] < multipledomains)
            {
                open_by_score.push(t, compute_task_score(t));
                const double *hrow = &t_held[(size_t) t * (size_t) n_quantities];
                for(int q = 0; q < n_quantities; q++)
                {
                    if(inv_lim[(size_t) q] > 0.0) {open_by_qty[(size_t) q].push(t, hrow[q]);}
                }
            }
        }
        constexpr int K_PROBE_QTY   = 32;
        constexpr int K_PROBE_SCORE = 32;
        int cand_tasks[K_PROBE_QTY + K_PROBE_SCORE];
        int score_probe[K_PROBE_SCORE];
        for(size_t oi = 0; oi < overflow.size(); oi++)
        {
            const int s = overflow[oi];
            if(open_by_score.sz == 0) {return 0;}
            const double *srow = &seg[(size_t) s * (size_t) n_quantities];
            const double sl = srow[1];
            const double sg = srow[3];
            int q_dom = -1;
            double v_dom = -1.0;
            for(int q = 0; q < n_quantities; q++)
            {
                if(inv_lim[(size_t) q] <= 0.0) {continue;}
                const double v = srow[q] * inv_lim[(size_t) q];
                if(v > v_dom) {v_dom = v; q_dom = q;}
            }
            int n_cand = 0;
            if(q_dom >= 0)
            {
                n_cand = open_by_qty[(size_t) q_dom].top_k(K_PROBE_QTY, cand_tasks);
            }
            {
                const int n_sc = open_by_score.top_k(K_PROBE_SCORE, score_probe);
                for(int j = 0; j < n_sc; j++)
                {
                    const int t = score_probe[j];
                    int dup = 0;
                    for(int i = 0; i < n_cand; i++) {if(cand_tasks[i] == t) {dup = 1; break;}}
                    if(!dup) {cand_tasks[n_cand++] = t;}
                }
            }
            int best_fit = -1, best_any = -1;
            double score_fit = 1.0e30, score_any = 1.0e30;
            for(int ci = 0; ci < n_cand; ci++)
            {
                const int t = cand_tasks[ci];
                const double *hrow = &t_held[(size_t) t * (size_t) n_quantities];
                double sc = 0.0;
                for(int q = 0; q < n_quantities; q++)
                {
                    if(inv_lim[(size_t) q] <= 0.0) {continue;}
                    const double r_after = (hrow[q] + srow[q]) * inv_lim[(size_t) q];
                    if(r_after > sc) {sc = r_after;}
                }
                const int fits = (hrow[1] + sl <= cap_particles && hrow[3] + sg <= cap_gas) ? 1 : 0;
                if(fits && (best_fit < 0 || sc < score_fit || (sc == score_fit && t < best_fit)))
                {
                    best_fit = t; score_fit = sc;
                }
                if(best_any < 0 || sc < score_any || (sc == score_any && t < best_any))
                {
                    best_any = t; score_any = sc;
                }
            }
            const int chosen = (best_fit >= 0) ? best_fit : best_any;
            double *hrow = &t_held[(size_t) chosen * (size_t) n_quantities];
            out_owner[(size_t) s] = chosen;
            per_task[(size_t) chosen]++;
            for(int q = 0; q < n_quantities; q++) {hrow[q] += srow[q];}
            if(per_task[(size_t) chosen] < multipledomains)
            {
                open_by_score.update(chosen, compute_task_score(chosen));
                for(int q = 0; q < n_quantities; q++)
                {
                    if(inv_lim[(size_t) q] > 0.0) {open_by_qty[(size_t) q].update(chosen, hrow[q]);}
                }
            }
            else
            {
                open_by_score.erase(chosen);
                for(int q = 0; q < n_quantities; q++)
                {
                    if(inv_lim[(size_t) q] > 0.0) {open_by_qty[(size_t) q].erase(chosen);}
                }
            }
        }
    }
    return 1;
}

/* Deterministic, targeted multi-objective swap solver: starting from `init_owner` (where every rank holds
 * `multipledomains` segments), swaps whole segments off the worst-excess rank until every balanced quantity on
 * every rank satisfies `held[t][q] <= bound[q] + roundoff[q]` (excess <= 1.0) while respecting both memory caps.
 * Uses lexicographic worst-rank descent (`max(r1, r2) < old_r1 * (1 - 1e-12)`) so multi-rank ties at the global
 * maximum never block progress, prefers swaps with lower marginal byte migration relative to `(home_owner, home_bytes)`,
 * and bounds total pair evaluations strictly. Purely rank-uniform over globally reduced inputs; returns 1 on success
 * (`out_owner` filled), 0 otherwise. */
static int domain_targeted_keep_owners_solve(int multipledomains,
                                             const std::vector<double> &seg, int n_quantities,
                                             const std::vector<double> &bound, const std::vector<double> &roundoff,
                                             const std::vector<int> &init_owner,
                                             const std::vector<int> &home_owner, const std::vector<double> &home_bytes,
                                             std::vector<int> &out_owner)
{
    const int n_segments = multipledomains * NTask;
    if((int) init_owner.size() != n_segments) {return 0;}
    std::vector<int> per_task((size_t) NTask, 0);
    for(int s = 0; s < n_segments; s++)
    {
        if(init_owner[(size_t) s] < 0 || init_owner[(size_t) s] >= NTask) {return 0;}
        per_task[(size_t) init_owner[(size_t) s]]++;
    }
    for(int t = 0; t < NTask; t++) {if(per_task[(size_t) t] != multipledomains) {return 0;}}

    std::vector<double> held((size_t) NTask * (size_t) n_quantities, 0.0);
    std::vector<int> owner(init_owner);
    std::vector<int> segments_of((size_t) n_segments, 0);
    std::vector<int> slot((size_t) n_segments, 0);
    std::fill(per_task.begin(), per_task.end(), 0);

    const double p_bytes = (double)(sizeof(struct particle_data) + sizeof(peanokey));
    const double g_bytes = (double) sizeof(struct gas_cell_data);
    std::vector<double> seg_bytes((size_t) n_segments, 0.0);
    double sum_seg_bytes = 0.0;
    for(int s = 0; s < n_segments; s++)
    {
        const int t = owner[(size_t) s];
        slot[(size_t) s] = per_task[(size_t) t]++;
        segments_of[(size_t) t * (size_t) multipledomains + (size_t) slot[(size_t) s]] = s;
        for(int q = 0; q < n_quantities; q++)
        {
            held[(size_t) t * (size_t) n_quantities + (size_t) q] += seg[(size_t) s * (size_t) n_quantities + (size_t) q];
        }
        const double b = seg[(size_t) s * (size_t) n_quantities + 1] * p_bytes + seg[(size_t) s * (size_t) n_quantities + 3] * g_bytes;
        seg_bytes[(size_t) s] = b;
        sum_seg_bytes += b;
    }
    const double avg_seg_bytes = (n_segments > 0 && sum_seg_bytes > 0.0) ? (sum_seg_bytes / (double) n_segments) : 1.0;

    std::vector<double> rank_excess((size_t) NTask, 0.0);
    std::vector<int> rank_quantity((size_t) NTask, -1);
    auto excess_of = [&](int t, int &q_out) -> double {
        double w = 0.0; q_out = -1;
        const double *ht = &held[(size_t) t * (size_t) n_quantities];
        for(int q = 0; q < n_quantities; q++)
        {
            if(bound[(size_t) q] <= 0.0) {continue;}
            const double r = (ht[q] - roundoff[(size_t) q]) / bound[(size_t) q];
            if(r > w) {w = r; q_out = q;}
        }
        return w;
    };
    /* Flat indexed binary max-heap for worst-rank tracking (exact keep_owners_rank_worse ordering,
     * zero dynamic allocations per swap). */
    std::vector<keep_owners_rank> ranked_heap;
    std::vector<int> ranked_pos((size_t) NTask, -1);
    ranked_heap.reserve((size_t) NTask);
    auto ranked_swap = [&](int i, int j) {
        keep_owners_rank tmp = ranked_heap[(size_t) i];
        ranked_heap[(size_t) i] = ranked_heap[(size_t) j];
        ranked_heap[(size_t) j] = tmp;
        ranked_pos[(size_t) ranked_heap[(size_t) i].task] = i;
        ranked_pos[(size_t) ranked_heap[(size_t) j].task] = j;
    };
    auto ranked_sift_up = [&](int i) {
        while(i > 0)
        {
            const int p = (i - 1) >> 1;
            if(!keep_owners_rank_worse(ranked_heap[(size_t) i], ranked_heap[(size_t) p])) {break;}
            ranked_swap(i, p);
            i = p;
        }
    };
    auto ranked_sift_down = [&](int i) {
        const int sz = (int) ranked_heap.size();
        for(;;)
        {
            const int l = (i << 1) + 1;
            if(l >= sz) {break;}
            const int best = (l + 1 < sz && keep_owners_rank_worse(ranked_heap[(size_t) (l + 1)], ranked_heap[(size_t) l])) ? (l + 1) : l;
            if(!keep_owners_rank_worse(ranked_heap[(size_t) best], ranked_heap[(size_t) i])) {break;}
            ranked_swap(i, best);
            i = best;
        }
    };
    auto set_rank_excess = [&](int t, double r, int q) {
        rank_excess[(size_t) t] = r;
        rank_quantity[(size_t) t] = q;
        const int cur = ranked_pos[(size_t) t];
        if(q < 0)
        {
            if(cur >= 0)
            {
                const int last = (int) ranked_heap.size() - 1;
                ranked_pos[(size_t) t] = -1;
                if(cur != last)
                {
                    const int moved_t = ranked_heap[(size_t) last].task;
                    ranked_heap[(size_t) cur] = ranked_heap[(size_t) last];
                    ranked_pos[(size_t) moved_t] = cur;
                    ranked_heap.pop_back();
                    ranked_sift_up(cur);
                    ranked_sift_down(ranked_pos[(size_t) moved_t]);
                }
                else
                {
                    ranked_heap.pop_back();
                }
            }
            return;
        }
        const keep_owners_rank rec{r, q, t};
        if(cur >= 0)
        {
            ranked_heap[(size_t) cur] = rec;
            ranked_sift_up(cur);
            ranked_sift_down(ranked_pos[(size_t) t]);
        }
        else
        {
            const int idx = (int) ranked_heap.size();
            ranked_heap.push_back(rec);
            ranked_pos[(size_t) t] = idx;
            ranked_sift_up(idx);
        }
    };
    for(int t = 0; t < NTask; t++) {int q; const double r = excess_of(t, q); set_rank_excess(t, r, q);}
    double excess = 0.0; int q_worst = -1, t_worst = -1;
    if(!ranked_heap.empty()) {excess = ranked_heap[0].excess; q_worst = ranked_heap[0].quantity; t_worst = ranked_heap[0].task;}

    const double cap_particles = DOMAIN_MEMORY_SAFETY_FRACTION * DomainMaxPartLocal;
    const double cap_gas       = DOMAIN_MEMORY_SAFETY_FRACTION * DomainMaxGasLocal;
    int n_over = 0;
    for(int t = 0; t < NTask; t++) {if(rank_excess[(size_t) t] > 1.0) {n_over++;}}
    long long max_pair_evals = 400000LL;
    const long long scaled_evals = (long long) (n_over > 0 ? n_over : 1) * 4096LL;
    if(scaled_evals > max_pair_evals) {max_pair_evals = scaled_evals;}
    if(max_pair_evals > 8000000LL) {max_pair_evals = 8000000LL;}
    int max_swaps = (4 * n_segments < 16384) ? (4 * n_segments) : 16384;
    if(16 * NTask < max_swaps) {max_swaps = 16 * NTask;}
    long long pair_evals = 0;
    int swaps = 0;

    std::vector<int> cand_s1, cand_s2;
    cand_s1.reserve(16); cand_s2.reserve(8);
    /* Lazy flat indexed binary min-heaps per quantity (ascending by held[t][q], ties by lower rank):
     * O(log NTask) in-place updates with zero dynamic allocations per swap, and O(K log K) exact
     * lowest-K partner extraction matching std::set traversal order bit-for-bit. */
    struct QtyMinHeap {
        std::vector<std::pair<double, int>> h;
        std::vector<int> pos;
        static inline bool less(const std::pair<double, int> &a, const std::pair<double, int> &b)
        {
            return (a.first != b.first) ? (a.first < b.first) : (a.second < b.second);
        }
        inline bool empty() const {return h.empty();}
        inline void swap_idx(int i, int j)
        {
            std::pair<double, int> tmp = h[(size_t) i];
            h[(size_t) i] = h[(size_t) j];
            h[(size_t) j] = tmp;
            pos[(size_t) h[(size_t) i].second] = i;
            pos[(size_t) h[(size_t) j].second] = j;
        }
        inline void sift_up(int i)
        {
            while(i > 0)
            {
                const int p = (i - 1) >> 1;
                if(!less(h[(size_t) i], h[(size_t) p])) {break;}
                swap_idx(i, p);
                i = p;
            }
        }
        inline void sift_down(int i)
        {
            const int sz = (int) h.size();
            for(;;)
            {
                const int l = (i << 1) + 1;
                if(l >= sz) {break;}
                const int best = (l + 1 < sz && less(h[(size_t) (l + 1)], h[(size_t) l])) ? (l + 1) : l;
                if(!less(h[(size_t) best], h[(size_t) i])) {break;}
                swap_idx(i, best);
                i = best;
            }
        }
        void build(int nt, const std::vector<double> &held_arr, int nq, int q)
        {
            h.resize((size_t) nt);
            pos.resize((size_t) nt);
            for(int t = 0; t < nt; t++)
            {
                h[(size_t) t] = std::make_pair(held_arr[(size_t) t * (size_t) nq + (size_t) q], t);
                pos[(size_t) t] = t;
            }
            for(int i = (nt >> 1) - 1; i >= 0; i--) {sift_down(i);}
        }
        inline void update(int t, double val)
        {
            const int idx = pos[(size_t) t];
            h[(size_t) idx].first = val;
            sift_up(idx);
            sift_down(pos[(size_t) t]);
        }
        /* Extract up to max_k <= 64 tasks != skip_task in exact ascending (val, task) order. */
        int extract_lowest(int max_k, int use_limit, double limit_val, int skip_task, int *out_tasks) const
        {
            const int sz = (int) h.size();
            if(sz <= 0 || max_k <= 0) {return 0;}
            int cand[160];
            int csz = 0;
            auto cand_push = [&](int hidx) {
                int i = csz++;
                cand[i] = hidx;
                while(i > 0)
                {
                    const int p = (i - 1) >> 1;
                    if(!less(h[(size_t) cand[i]], h[(size_t) cand[p]])) {break;}
                    const int tmp = cand[i]; cand[i] = cand[p]; cand[p] = tmp;
                    i = p;
                }
            };
            auto cand_pop = [&]() -> int {
                const int top_idx = cand[0];
                cand[0] = cand[--csz];
                int i = 0;
                for(;;)
                {
                    const int l = (i << 1) + 1;
                    if(l >= csz) {break;}
                    const int best = (l + 1 < csz && less(h[(size_t) cand[l + 1]], h[(size_t) cand[l]])) ? (l + 1) : l;
                    if(!less(h[(size_t) cand[best]], h[(size_t) cand[i]])) {break;}
                    const int tmp = cand[i]; cand[i] = cand[best]; cand[best] = tmp;
                    i = best;
                }
                return top_idx;
            };
            cand_push(0);
            int n_out = 0;
            while(csz > 0 && n_out < max_k)
            {
                const int idx = cand_pop();
                const auto &kv = h[(size_t) idx];
                if(use_limit && kv.first >= limit_val) {break;}
                if(kv.second != skip_task) {out_tasks[n_out++] = kv.second;}
                const int l = (idx << 1) + 1;
                if(l < sz) {cand_push(l);}
                if(l + 1 < sz) {cand_push(l + 1);}
            }
            return n_out;
        }
    };
    std::vector<QtyMinHeap> by_qty((size_t) n_quantities);
    auto ensure_by_qty = [&](int q) -> const QtyMinHeap & {
        auto &s = by_qty[(size_t) q];
        if(s.empty()) {s.build(NTask, held, n_quantities, q);}
        return s;
    };

    auto eval_pair = [&](int t1, int s1, int t2, int s2, double thresh,
                         double &r1_out, int &q1_out, double &r2_out, int &q2_out) -> int {
        pair_evals++;
        const double *s1_vec = &seg[(size_t) s1 * (size_t) n_quantities];
        const double *s2_vec = &seg[(size_t) s2 * (size_t) n_quantities];
        const double *h1     = &held[(size_t) t1 * (size_t) n_quantities];
        const double *h2     = &held[(size_t) t2 * (size_t) n_quantities];
        const double n1 = h1[1] - s1_vec[1] + s2_vec[1];
        const double n2 = h2[1] - s2_vec[1] + s1_vec[1];
        const double g1 = h1[3] - s1_vec[3] + s2_vec[3];
        const double g2 = h2[3] - s2_vec[3] + s1_vec[3];
        if((n1 > cap_particles && n1 > h1[1]) || (n2 > cap_particles && n2 > h2[1])
           || (g1 > cap_gas && g1 > h1[3]) || (g2 > cap_gas && g2 > h2[3])) {return 0;}
        double r1 = 0.0, r2 = 0.0;
        int q1 = -1, q2 = -1;
        for(int q = 0; q < n_quantities; q++)
        {
            if(bound[(size_t) q] <= 0.0) {continue;}
            const double d = s2_vec[q] - s1_vec[q];
            const double v1 = (h1[q] + d - roundoff[(size_t) q]) / bound[(size_t) q];
            if(v1 >= thresh) {return 0;}
            if(v1 > r1) {r1 = v1; q1 = q;}
            const double v2 = (h2[q] - d - roundoff[(size_t) q]) / bound[(size_t) q];
            if(v2 >= thresh) {return 0;}
            if(v2 > r2) {r2 = v2; q2 = q;}
        }
        r1_out = r1; q1_out = q1; r2_out = r2; q2_out = q2;
        return 1;
    };

    auto pair_score = [&](int t1, int s1, int t2, int s2, double old_r1, double r1, double r2, double &mig_delta_out) -> double {
        const double mx = (r1 > r2) ? r1 : r2;
        const double drop = old_r1 - mx;
        double mig_delta = 0.0;
        if(home_owner[(size_t) s1] == t1)      {mig_delta += home_bytes[(size_t) s1];}
        else if(home_owner[(size_t) s1] == t2) {mig_delta -= home_bytes[(size_t) s1];}
        if(home_owner[(size_t) s2] == t2)      {mig_delta += home_bytes[(size_t) s2];}
        else if(home_owner[(size_t) s2] == t1) {mig_delta -= home_bytes[(size_t) s2];}
        mig_delta_out = mig_delta;
        const double mig_pen = (mig_delta > 0.0) ? (mig_delta / avg_seg_bytes) : 0.0;
        double sc = drop / (1.0 + 0.5 * mig_pen);
        if(r1 <= 1.0 && r2 <= 1.0) {sc *= 2.0;}
        return sc;
    };

    while(excess > 1.0 && q_worst >= 0 && swaps < max_swaps && pair_evals < max_pair_evals)
    {
        const int t1 = t_worst;
        const int qw = q_worst;
        const double old_r1 = rank_excess[(size_t) t1];
        const double thresh = old_r1 * (1.0 - 1.0e-12);
        const double h1_qw  = held[(size_t) t1 * (size_t) n_quantities + (size_t) qw];

        /* 1. Select up to K1=16 segments on t1 with seg[s1][qw] > 0: top-8 by qw + top-8 by qw/bytes. */
        cand_s1.clear();
        struct SegKey { double val; int seg; };
        SegKey top_q[8], top_eff[8];
        int n_tq = 0, n_te = 0;
        double max_s1_q = 0.0;
        const int *t1_segs = &segments_of[(size_t) t1 * (size_t) multipledomains];
        for(int k = 0; k < multipledomains; k++)
        {
            const int s = t1_segs[k];
            const double vq = seg[(size_t) s * (size_t) n_quantities + (size_t) qw];
            if(vq <= 0.0) {continue;}
            if(vq > max_s1_q) {max_s1_q = vq;}
            /* Insert into top_q (descending by val, ties lower seg) */
            if(n_tq < 8 || vq > top_q[n_tq - 1].val || (vq == top_q[n_tq - 1].val && s < top_q[n_tq - 1].seg))
            {
                int pos = (n_tq < 8) ? n_tq++ : 7;
                while(pos > 0 && (vq > top_q[pos - 1].val || (vq == top_q[pos - 1].val && s < top_q[pos - 1].seg)))
                {
                    top_q[pos] = top_q[pos - 1]; pos--;
                }
                top_q[pos] = {vq, s};
            }
            const double eff = vq / (seg_bytes[(size_t) s] + 1.0);
            if(n_te < 8 || eff > top_eff[n_te - 1].val || (eff == top_eff[n_te - 1].val && s < top_eff[n_te - 1].seg))
            {
                int pos = (n_te < 8) ? n_te++ : 7;
                while(pos > 0 && (eff > top_eff[pos - 1].val || (eff == top_eff[pos - 1].val && s < top_eff[pos - 1].seg)))
                {
                    top_eff[pos] = top_eff[pos - 1]; pos--;
                }
                top_eff[pos] = {eff, s};
            }
        }
        for(int i = 0; i < n_tq; i++) {cand_s1.push_back(top_q[i].seg);}
        for(int i = 0; i < n_te; i++)
        {
            int dup = 0;
            for(int x : cand_s1) {if(x == top_eff[i].seg) {dup = 1; break;}}
            if(!dup) {cand_s1.push_back(top_eff[i].seg);}
        }
        if(cand_s1.empty()) {break;}

        /* 2. Select up to K2=16 partner ranks t2 != t1 with lowest held[t2][qw] (< h1_qw) in O(K2 log K2). */
        const auto &qty_ranks = ensure_by_qty(qw);
        const int K2 = 16;
        int low_t[16];
        const int n_lt = qty_ranks.extract_lowest(K2, 1, h1_qw, t1, low_t);
        if(n_lt == 0) {break;}

        int best_s1 = -1, best_t2 = -1, best_s2 = -1, best_q1 = -1, best_q2 = -1;
        double best_r1 = 0.0, best_r2 = 0.0, best_sc = -1.0, best_mig_delta = 1.0e300;

        /* 3. Evaluate targeted (cand_s1 x low_t x cand_s2) window. */
        for(int ti = 0; ti < n_lt && pair_evals < max_pair_evals; ti++)
        {
            const int t2 = low_t[ti];
            const int *t2_segs = &segments_of[(size_t) t2 * (size_t) multipledomains];
            SegKey low_q2[4], low_b2[4];
            int n_lq2 = 0, n_lb2 = 0;
            for(int k = 0; k < multipledomains; k++)
            {
                const int s = t2_segs[k];
                const double vq = seg[(size_t) s * (size_t) n_quantities + (size_t) qw];
                if(vq >= max_s1_q) {continue;}
                if(n_lq2 < 4 || vq < low_q2[n_lq2 - 1].val || (vq == low_q2[n_lq2 - 1].val && s < low_q2[n_lq2 - 1].seg))
                {
                    int pos = (n_lq2 < 4) ? n_lq2++ : 3;
                    while(pos > 0 && (vq < low_q2[pos - 1].val || (vq == low_q2[pos - 1].val && s < low_q2[pos - 1].seg)))
                    {
                        low_q2[pos] = low_q2[pos - 1]; pos--;
                    }
                    low_q2[pos] = {vq, s};
                }
                if(vq < 0.5 * max_s1_q)
                {
                    const double sb = seg_bytes[(size_t) s];
                    if(n_lb2 < 4 || sb < low_b2[n_lb2 - 1].val || (sb == low_b2[n_lb2 - 1].val && s < low_b2[n_lb2 - 1].seg))
                    {
                        int pos = (n_lb2 < 4) ? n_lb2++ : 3;
                        while(pos > 0 && (sb < low_b2[pos - 1].val || (sb == low_b2[pos - 1].val && s < low_b2[pos - 1].seg)))
                        {
                            low_b2[pos] = low_b2[pos - 1]; pos--;
                        }
                        low_b2[pos] = {sb, s};
                    }
                }
            }
            cand_s2.clear();
            for(int i = 0; i < n_lq2; i++) {cand_s2.push_back(low_q2[i].seg);}
            for(int i = 0; i < n_lb2; i++)
            {
                int dup = 0;
                for(int x : cand_s2) {if(x == low_b2[i].seg) {dup = 1; break;}}
                if(!dup) {cand_s2.push_back(low_b2[i].seg);}
            }
            for(int s1 : cand_s1)
            {
                const double s1_q = seg[(size_t) s1 * (size_t) n_quantities + (size_t) qw];
                for(int s2 : cand_s2)
                {
                    if(pair_evals >= max_pair_evals) {break;}
                    if(s1_q <= seg[(size_t) s2 * (size_t) n_quantities + (size_t) qw]) {continue;}
                    double r1 = 0.0, r2 = 0.0;
                    int q1 = -1, q2 = -1;
                    if(!eval_pair(t1, s1, t2, s2, thresh, r1, q1, r2, q2)) {continue;}
                    double mig_delta = 0.0;
                    const double sc = pair_score(t1, s1, t2, s2, old_r1, r1, r2, mig_delta);
                    if(best_s1 < 0 || sc > best_sc
                       || (sc == best_sc && (s1 < best_s1 || (s1 == best_s1 && (t2 < best_t2 || (t2 == best_t2 && s2 < best_s2))))))
                    {
                        best_s1 = s1; best_t2 = t2; best_s2 = s2;
                        best_r1 = r1; best_q1 = q1; best_r2 = r2; best_q2 = q2;
                        best_sc = sc; best_mig_delta = mig_delta;
                    }
                }
            }
            /* Finish evaluating the current partner rank, then exit early if its best swap
             * already brings both ranks within bound without increasing migration. */
            if(best_s1 >= 0 && best_r1 <= 1.0 && best_r2 <= 1.0 && best_mig_delta <= 0.0) {break;}
        }

        /* 4. Wider bounded fallback if the compact (16x16x8) window found no improving swap. */
        if(best_s1 < 0 && pair_evals < max_pair_evals)
        {
            const int K2_wide = 64;
            int wide_t[64];
            const int n_wt = qty_ranks.extract_lowest(K2_wide, 1, h1_qw, t1, wide_t);
            for(int ti = 0; ti < n_wt && best_s1 < 0 && pair_evals < max_pair_evals; ti++)
            {
                const int t2 = wide_t[ti];
                const int *t2_segs = &segments_of[(size_t) t2 * (size_t) multipledomains];
                SegKey low_q2[4];
                int n_lq2 = 0;
                for(int k = 0; k < multipledomains; k++)
                {
                    const int s = t2_segs[k];
                    const double vq = seg[(size_t) s * (size_t) n_quantities + (size_t) qw];
                    if(vq >= max_s1_q) {continue;}
                    if(n_lq2 < 4 || vq < low_q2[n_lq2 - 1].val || (vq == low_q2[n_lq2 - 1].val && s < low_q2[n_lq2 - 1].seg))
                    {
                        int pos = (n_lq2 < 4) ? n_lq2++ : 3;
                        while(pos > 0 && (vq < low_q2[pos - 1].val || (vq == low_q2[pos - 1].val && s < low_q2[pos - 1].seg)))
                        {
                            low_q2[pos] = low_q2[pos - 1]; pos--;
                        }
                        low_q2[pos] = {vq, s};
                    }
                }
                for(int k1 = 0; k1 < multipledomains && best_s1 < 0 && pair_evals < max_pair_evals; k1++)
                {
                    const int s1 = t1_segs[k1];
                    const double s1_q = seg[(size_t) s1 * (size_t) n_quantities + (size_t) qw];
                    if(s1_q <= 0.0) {continue;}
                    for(int i2 = 0; i2 < n_lq2 && pair_evals < max_pair_evals; i2++)
                    {
                        const int s2 = low_q2[i2].seg;
                        if(s1_q <= seg[(size_t) s2 * (size_t) n_quantities + (size_t) qw]) {continue;}
                        double r1 = 0.0, r2 = 0.0;
                        int q1 = -1, q2 = -1;
                        if(eval_pair(t1, s1, t2, s2, thresh, r1, q1, r2, q2))
                        {
                            best_s1 = s1; best_t2 = t2; best_s2 = s2;
                            best_r1 = r1; best_q1 = q1; best_r2 = r2; best_q2 = q2;
                            break;
                        }
                    }
                }
            }
        }

        if(best_s1 < 0) {break;}

        /* Apply the winning swap and update ranked excess state. */
        const double *s1_vec = &seg[(size_t) best_s1 * (size_t) n_quantities];
        const double *s2_vec = &seg[(size_t) best_s2 * (size_t) n_quantities];
        double *h1 = &held[(size_t) t1 * (size_t) n_quantities];
        double *h2 = &held[(size_t) best_t2 * (size_t) n_quantities];
        for(int q = 0; q < n_quantities; q++)
        {
            const double d = s2_vec[q] - s1_vec[q];
            if(d == 0.0) {continue;}
            h1[q] += d; h2[q] -= d;
            auto &sq = by_qty[(size_t) q];
            if(!sq.empty())
            {
                sq.update(t1, h1[q]);
                sq.update(best_t2, h2[q]);
            }
        }
        const int k1 = slot[(size_t) best_s1], k2 = slot[(size_t) best_s2];
        segments_of[(size_t) t1 * (size_t) multipledomains + (size_t) k1] = best_s2;
        segments_of[(size_t) best_t2 * (size_t) multipledomains + (size_t) k2] = best_s1;
        slot[(size_t) best_s2] = k1; slot[(size_t) best_s1] = k2;
        owner[(size_t) best_s1] = best_t2; owner[(size_t) best_s2] = t1;
        set_rank_excess(t1, best_r1, best_q1);
        set_rank_excess(best_t2, best_r2, best_q2);
        if(!ranked_heap.empty()) {excess = ranked_heap[0].excess; q_worst = ranked_heap[0].quantity; t_worst = ranked_heap[0].task;}
        else {excess = 0.0; q_worst = -1; t_worst = -1;}
        swaps++;
    }

    /* Resident-seeded top-0 swap polish fallback: if the narrow steepest-descent loop above
     * stalled on multi-rank plateaus with excess > 1.0, run a deterministic top-0 swap polish
     * starting from the already-mostly-resident `owner` map and stopping the instant every
     * quantity on every rank satisfies `excess <= 1.0`. Preserves exact bounds (1.02 floor)
     * and both strict memory caps while avoiding 70-95% fallback shuffles. */
    if(excess > 1.0 && NTask > 1 && n_segments > multipledomains)
    {
        unsigned long long rng_state = 0x9e3779b97f4a7c15ULL ^ (unsigned long long) n_segments
                                       ^ ((unsigned long long) NTask << 17);
        auto next_rand = [&]() -> unsigned long long {
            unsigned long long z = (rng_state += 0x9e3779b97f4a7c15ULL);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };
        const long long max_polish_iters = ((long long) n_segments * 64LL < 131072LL)
                                         ? ((long long) n_segments * 64LL) : 131072LL;
        const long long max_polish_stale = ((long long) n_segments * 16LL < 16384LL)
                                         ? ((long long) n_segments * 16LL) : 16384LL;
        long long stale = 0;
        for(long long iter = 0; iter < max_polish_iters && excess > 1.0 && stale < max_polish_stale; iter++)
        {
            stale++;
            const int t1 = t_worst;
            const int qw = q_worst;
            if(t1 < 0 || qw < 0) {break;}
            const int *t1_segs = &segments_of[(size_t) t1 * (size_t) multipledomains];
            const int s1 = t1_segs[(int) (next_rand() % (unsigned long long) multipledomains)];
            int s2 = -1, t2 = -1;
            if((iter & 1LL) == 0LL)
            {
                /* Targeted half: pick from one of the 16 lowest-loaded ranks on qw. */
                const auto &sq = ensure_by_qty(qw);
                const int pick_k = (int) (next_rand() % (unsigned long long) ((NTask < 16) ? NTask : 16));
                int low16[16];
                const int n_low16 = sq.extract_lowest(pick_k + 1, 0, 0.0, t1, low16);
                if(pick_k < n_low16) {t2 = low16[pick_k];}
                if(t2 >= 0)
                {
                    const int *t2_segs = &segments_of[(size_t) t2 * (size_t) multipledomains];
                    s2 = t2_segs[(int) (next_rand() % (unsigned long long) multipledomains)];
                }
            }
            if(t2 < 0 || s2 < 0)
            {
                s2 = (int) (next_rand() % (unsigned long long) n_segments);
                t2 = owner[(size_t) s2];
            }
            if(t1 == t2) {continue;}

            const double *s1_vec = &seg[(size_t) s1 * (size_t) n_quantities];
            const double *s2_vec = &seg[(size_t) s2 * (size_t) n_quantities];
            const double *h1 = &held[(size_t) t1 * (size_t) n_quantities];
            const double *h2 = &held[(size_t) t2 * (size_t) n_quantities];
            const double l1 = h1[1] + (s2_vec[1] - s1_vec[1]), g1 = h1[3] + (s2_vec[3] - s1_vec[3]);
            const double l2 = h2[1] + (s1_vec[1] - s2_vec[1]), g2 = h2[3] + (s1_vec[3] - s2_vec[3]);
            if(l1 > cap_particles || g1 > cap_gas || l2 > cap_particles || g2 > cap_gas) {continue;}

            double r1 = 0.0, r2 = 0.0;
            int q1 = -1, q2 = -1;
            for(int q = 0; q < n_quantities; q++)
            {
                if(bound[(size_t) q] <= 0.0) {continue;}
                const double d = s2_vec[q] - s1_vec[q];
                const double v1 = (h1[q] + d - roundoff[(size_t) q]) / bound[(size_t) q];
                const double v2 = (h2[q] - d - roundoff[(size_t) q]) / bound[(size_t) q];
                if(v1 > r1) {r1 = v1; q1 = q;}
                if(v2 > r2) {r2 = v2; q2 = q;}
            }
            const double old_r1 = rank_excess[(size_t) t1];
            const double old_r2 = rank_excess[(size_t) t2];
            const double new_mx = (r1 > r2) ? r1 : r2;
            const double old_mx = (old_r1 > old_r2) ? old_r1 : old_r2;
            const int accept = (new_mx < old_mx * (1.0 - 1.0e-12))
                || (new_mx <= old_mx && (r1 + r2) < (old_r1 + old_r2) - 1.0e-12);
            if(!accept) {continue;}

            double *h1w = &held[(size_t) t1 * (size_t) n_quantities];
            double *h2w = &held[(size_t) t2 * (size_t) n_quantities];
            for(int q = 0; q < n_quantities; q++)
            {
                const double d = s2_vec[q] - s1_vec[q];
                if(d == 0.0) {continue;}
                h1w[q] += d; h2w[q] -= d;
                auto &sq = by_qty[(size_t) q];
                if(!sq.empty())
                {
                    sq.update(t1, h1w[q]);
                    sq.update(t2, h2w[q]);
                }
            }
            const int k1 = slot[(size_t) s1], k2 = slot[(size_t) s2];
            segments_of[(size_t) t1 * (size_t) multipledomains + (size_t) k1] = s2;
            segments_of[(size_t) t2 * (size_t) multipledomains + (size_t) k2] = s1;
            slot[(size_t) s2] = k1; slot[(size_t) s1] = k2;
            owner[(size_t) s1] = t2; owner[(size_t) s2] = t1;
            set_rank_excess(t1, r1, q1);
            set_rank_excess(t2, r2, q2);
            if(!ranked_heap.empty()) {excess = ranked_heap[0].excess; q_worst = ranked_heap[0].quantity; t_worst = ranked_heap[0].task;}
            else {excess = 0.0; q_worst = -1; t_worst = -1;}
            stale = 0;
        }
    }

    if(excess <= 1.0)
    {
        out_owner.swap(owner);
        return 1;
    }
    return 0;
}

/* Compute exact global export bytes (summed across all ranks in one collective) for up to 4 candidate
 * `leaf_owner` maps from the pre-reduced `g_local_leaf_counts` snapshot in O(NTopleaves) (never rescans P[]).
 * Caller must have collectively verified `g_local_leaf_counts_valid && g_local_leaf_counts_n == NTopleaves`. */
static void domain_measure_export_bytes_multi(int n_maps, const int *const *maps, unsigned long long *global_bytes_out)
{
    const unsigned long long p_bytes = (unsigned long long)(sizeof(struct particle_data) + sizeof(peanokey));
    const unsigned long long g_bytes = (unsigned long long) sizeof(struct gas_cell_data);
    unsigned long long local_b[4] = {0ULL, 0ULL, 0ULL, 0ULL};
    unsigned long long b0 = 0ULL, b1 = 0ULL, b2 = 0ULL, b3 = 0ULL;
    const int *m0 = (n_maps > 0) ? maps[0] : NULL;
    const int *m1 = (n_maps > 1) ? maps[1] : NULL;
    const int *m2 = (n_maps > 2) ? maps[2] : NULL;
    const int *m3 = (n_maps > 3) ? maps[3] : NULL;
    const int *lc_part = g_local_leaf_counts;
    const int *lc_gas  = g_local_leaf_counts + (size_t) NTopleaves;
    for(int leaf = 0; leaf < NTopleaves; leaf++)
    {
        const unsigned long long w = (unsigned long long) lc_part[leaf] * p_bytes
                                   + (unsigned long long) lc_gas[leaf]  * g_bytes;
        if(w == 0ULL) {continue;}
        if(m0 && m0[leaf] != ThisTask) {b0 += w;}
        if(m1 && m1[leaf] != ThisTask) {b1 += w;}
        if(m2 && m2[leaf] != ThisTask) {b2 += w;}
        if(m3 && m3[leaf] != ThisTask) {b3 += w;}
    }
    local_b[0] = b0; local_b[1] = b1; local_b[2] = b2; local_b[3] = b3;
    MPI_Allreduce(local_b, global_bytes_out, n_maps, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
}

/* Deterministic greedy max-overlap rank-ID permutation of the fresh baseline assignment:
 * permutes task IDs {0..NTask-1} -> {0..NTask-1} (exact bijection, 0% change to any load-balance
 * quantity or memory bound!) to maximize byte overlap with prior/resident owners.
 * Input `edges` holds (fresh_task, target_rank, overlap_bytes) pairs identical on every rank.
 * Returns 1 if a non-identity permutation was constructed. */
struct DomainRelabelEdge { double weight; int fresh_t; int target_t; };
static int domain_build_relabel_candidate(int multipledomains, const int *fresh_start, const int *fresh_end,
                                          std::vector<DomainRelabelEdge> &edges,
                                          std::vector<int> &out_owner, std::vector<int> &out_map)
{
    if(edges.empty() || NTask <= 1) {return 0;}
    std::sort(edges.begin(), edges.end(), [](const DomainRelabelEdge &a, const DomainRelabelEdge &b) {
        if(a.weight != b.weight) {return a.weight > b.weight;}
        if(a.fresh_t != b.fresh_t) {return a.fresh_t < b.fresh_t;}
        return a.target_t < b.target_t;
    });
    std::vector<int> perm((size_t) NTask, -1);
    std::vector<unsigned char> used((size_t) NTask, 0);
    for(const DomainRelabelEdge &e : edges)
    {
        if(e.fresh_t < 0 || e.fresh_t >= NTask || e.target_t < 0 || e.target_t >= NTask) {continue;}
        if(perm[(size_t) e.fresh_t] < 0 && !used[(size_t) e.target_t])
        {
            perm[(size_t) e.fresh_t] = e.target_t;
            used[(size_t) e.target_t] = 1;
        }
    }
    int next_free = 0;
    int non_identity = 0;
    for(int t = 0; t < NTask; t++)
    {
        if(perm[(size_t) t] < 0)
        {
            while(next_free < NTask && used[(size_t) next_free]) {next_free++;}
            if(next_free >= NTask) {return 0;}
            perm[(size_t) t] = next_free;
            used[(size_t) next_free] = 1;
        }
        if(perm[(size_t) t] != t) {non_identity = 1;}
    }
    if(!non_identity) {return 0;}
    const int n_segments = multipledomains * NTask;
    out_owner.resize((size_t) n_segments);
    out_map.resize((size_t) NTopleaves);
    for(int s = 0; s < n_segments; s++)
    {
        const int ft = DomainTask[fresh_start[s]];
        if(ft < 0 || ft >= NTask) {out_owner.clear(); out_map.clear(); return 0;}
        const int nt = perm[(size_t) ft];
        out_owner[(size_t) s] = nt;
        for(int leaf = fresh_start[s]; leaf <= fresh_end[s]; leaf++) {out_map[(size_t) leaf] = nt;}
    }
    return 1;
}

/* Verify that installing `(seg_start, seg_end, cand_owner)` satisfies `domain_check_memory_bound(multipledomains)`.
 * Does not mutate live domain arrays. Returns 1 if it fits both particle and gas caps on every rank. */
static int domain_candidate_fits_memory(int multipledomains, const std::vector<double> &seg, int n_quantities,
                                        const std::vector<int> &cand_owner)
{
    const int n_segments = multipledomains * NTask;
    std::vector<long long> t_load((size_t) NTask, 0), t_gas((size_t) NTask, 0);
    for(int s = 0; s < n_segments; s++)
    {
        const int t = cand_owner[(size_t) s];
        t_load[(size_t) t] += (long long) llround(seg[(size_t) s * (size_t) n_quantities + 1]);
        t_gas[(size_t) t]  += (long long) llround(seg[(size_t) s * (size_t) n_quantities + 3]);
    }
    for(int t = 0; t < NTask; t++)
    {
        if(t_load[(size_t) t] > (long long) DomainMaxPartLocal || t_gas[(size_t) t] > (long long) DomainMaxGasLocal) {return 0;}
    }
    return 1;
}

/* Install a verified candidate `(seg_start, seg_end, cand_owner)` into DomainStartList, DomainEndList,
 * DomainTask, and list_{load,loadgas,work,workgas}, re-verifying `domain_check_memory_bound` with exact rollback.
 * Collectively admits all rollback scratch on the host heap before mutating any domain state (never touches
 * the Base arena and never diverges across ranks on bad_alloc). */
static int domain_install_verified_candidate(int multipledomains, const int *seg_start, const int *seg_end,
                                             const std::vector<int> &cand_owner, int warn_on_fail)
{
    const int n_segments = multipledomains * NTask;
    std::vector<int> fresh_start, fresh_end, fresh_task, fresh_load, fresh_loadgas, per_task;
    std::vector<double> fresh_work, fresh_workgas;
    int inst_ok = 1;
    try
    {
        fresh_start.assign(DomainStartList, DomainStartList + n_segments);
        fresh_end.assign(DomainEndList, DomainEndList + n_segments);
        fresh_task.assign(DomainTask, DomainTask + NTopleaves);
        fresh_load.assign(list_load, list_load + NTask);
        fresh_loadgas.assign(list_loadgas, list_loadgas + NTask);
        fresh_work.assign(list_work, list_work + NTask);
        fresh_workgas.assign(list_workgas, list_workgas + NTask);
        per_task.assign((size_t) NTask, 0);
    }
    catch(const std::bad_alloc &)
    {
        inst_ok = 0;
    }
    int inst_all = 0;
    MPI_Allreduce(&inst_ok, &inst_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!inst_all) {return 0;}

    const long long fresh_bound_needed = domain_bound_needed;
    const int fresh_bound_limit = domain_bound_limit;

    for(int s = 0; s < n_segments; s++)
    {
        const int t = cand_owner[(size_t) s], k = t * multipledomains + per_task[(size_t) t]++;
        DomainStartList[k] = seg_start[s];
        DomainEndList[k]   = seg_end[s];
        for(int leaf = seg_start[s]; leaf <= seg_end[s]; leaf++) {DomainTask[leaf] = t;}
    }
    gpu_peano_walk_mark_domain_task_dirty();
    int installed = 1;
    if(domain_check_memory_bound(multipledomains) != 0)
    {
        std::copy(fresh_start.begin(), fresh_start.end(), DomainStartList);
        std::copy(fresh_end.begin(), fresh_end.end(), DomainEndList);
        std::copy(fresh_task.begin(), fresh_task.end(), DomainTask);
        gpu_peano_walk_mark_domain_task_dirty();
        std::copy(fresh_load.begin(), fresh_load.end(), list_load);
        std::copy(fresh_loadgas.begin(), fresh_loadgas.end(), list_loadgas);
        std::copy(fresh_work.begin(), fresh_work.end(), list_work);
        std::copy(fresh_workgas.begin(), fresh_workgas.end(), list_workgas);
        domain_bound_needed = fresh_bound_needed;
        domain_bound_limit  = fresh_bound_limit;
        installed = 0;
        if(warn_on_fail && ThisTask == 0)
        {
            printf("Lightweight repartition: keeping the segments with their owners would exceed that memory bound, so the fresh assignment stands.\n");
        }
    }
    return installed;
}

/* Lightweight repartition locality preservation: tries (1) keeping the previous segment boundaries with their
 * previous owners via targeted swaps, and (2) locality-seeded ownership on the fresh split (seeded from
 * `prev_leaf_owner`, zero extra MPI). Every candidate must satisfy every per-quantity bound (with
 * `DOMAIN_KEEP_OWNERS_FAIR_SHARE_FLOOR` + roundoff) and both strict memory caps. Candidate export bytes are
 * measured from `g_local_leaf_counts` in O(NTopleaves) and reduced collectively so only a candidate that
 * migrates strictly fewer real bytes than the baseline wins. Returns 1 if installed. */
static int domain_light_keep_owners(int multipledomains, const int *prev_start, const int *prev_end, const int *prev_owner,
                                    const int *prev_leaf_owner, const int *fresh_start, const int *fresh_end)
{
    if(NTask <= 1) {return 0;}
#ifdef SUBFIND
    if(GrNr >= 0) {return 0;}
#endif
    const int n_segments = multipledomains * NTask;
    int has_subcycle = 0, base_quantities = 4;
    const int n_quantities = domain_keep_owners_num_quantities(&has_subcycle, &base_quantities);

    /* Validate prev_owner gives every rank multipledomains segments. */
    int prev_valid = 1;
    std::vector<int> per_task;
    std::vector<double> bound, roundoff, seg_tbl, prev_bytes, pref_bytes;
    std::vector<int> prev_owner_vec, pref_owner, init_fresh_owner, cand1_owner, cand2_owner, cand3_owner;
    std::vector<int> cand1_map, cand2_map, cand3_map;
    int alloc_ok = (g_local_leaf_counts_valid && g_local_leaf_counts && g_local_leaf_counts_n == NTopleaves) ? 1 : 0;
    if(alloc_ok)
    {
        try
        {
            per_task.assign((size_t) NTask, 0);
            for(int s = 0; s < n_segments; s++)
            {
                if(prev_owner[s] < 0 || prev_owner[s] >= NTask) {prev_valid = 0; break;}
                per_task[(size_t) prev_owner[s]]++;
            }
            for(int t = 0; t < NTask && prev_valid; t++) {if(per_task[(size_t) t] != multipledomains) {prev_valid = 0;}}

            domain_keep_owners_baseline_bounds(n_quantities, base_quantities, has_subcycle, bound, roundoff);

            const double p_bytes = (double)(sizeof(struct particle_data) + sizeof(peanokey));
            const double g_bytes = (double) sizeof(struct gas_cell_data);
            int have_cand1 = 0;

            /* Candidate 1: previous segment boundaries, targeted swaps from prev_owner. */
            if(prev_valid)
            {
                domain_keep_owners_fill_seg_table(n_segments, prev_start, prev_end, n_quantities, base_quantities, has_subcycle, seg_tbl);
                prev_owner_vec.assign(prev_owner, prev_owner + n_segments);
                prev_bytes.resize((size_t) n_segments);
                for(int s = 0; s < n_segments; s++)
                {
                    prev_bytes[(size_t) s] = seg_tbl[(size_t) s * (size_t) n_quantities + 1] * p_bytes
                                           + seg_tbl[(size_t) s * (size_t) n_quantities + 3] * g_bytes;
                }
                int c1_ok = domain_targeted_keep_owners_solve(multipledomains, seg_tbl, n_quantities, bound, roundoff,
                                                              prev_owner_vec, prev_owner_vec, prev_bytes, cand1_owner);
                if(c1_ok && domain_candidate_fits_memory(multipledomains, seg_tbl, n_quantities, cand1_owner))
                {
                    cand1_map.resize((size_t) NTopleaves);
                    for(int s = 0; s < n_segments; s++)
                    {
                        const int t = cand1_owner[(size_t) s];
                        for(int leaf = prev_start[s]; leaf <= prev_end[s]; leaf++) {cand1_map[(size_t) leaf] = t;}
                    }
                    have_cand1 = 1;
                }
                /* Release Candidate 1 segment table before potentially building Candidate 2 so only one table is live. */
                std::vector<double>().swap(seg_tbl);
            }

            /* Candidate 2: fresh segment boundaries seeded from previous leaf ownership (zero extra MPI).
             * Always run when Candidate 1 failed, or when Candidate 1 swapped >15% of segments. */
            int run_cand2 = (!have_cand1) ? 1 : 0;
            if(have_cand1)
            {
                int moved_segs = 0;
                for(int s = 0; s < n_segments; s++) {if(cand1_owner[(size_t) s] != prev_owner[s]) {moved_segs++;}}
                if(moved_segs * 20 > n_segments * 3) {run_cand2 = 1;}
            }
            /* Build Candidate 2's segment table first with full OpenMP width, then run the two
             * independent serial solvers — Candidate 2 (fresh split seeded from prev_leaf_owner)
             * and Candidate 3 (exact rank-ID bijection) — concurrently on 2 OpenMP threads. */
            if(run_cand2)
            {
                domain_keep_owners_fill_seg_table(n_segments, fresh_start, fresh_end, n_quantities, base_quantities, has_subcycle, seg_tbl);
                int c2_alloc_bad = 0, c3_alloc_bad = 0;
#ifdef _OPENMP
#pragma omp parallel sections num_threads(2) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_segments))
#endif
                {
#ifdef _OPENMP
#pragma omp section
#endif
                    {
                        try
                        {
                            pref_owner.assign((size_t) n_segments, -1);
                            pref_bytes.assign((size_t) n_segments, 0.0);
                            std::vector<double> rank_acc((size_t) NTask, 0.0);
                            std::vector<int> touched;
                            touched.reserve(32);
                            for(int s = 0; s < n_segments; s++)
                            {
                                touched.clear();
                                for(int leaf = fresh_start[s]; leaf <= fresh_end[s]; leaf++)
                                {
                                    const int r = prev_leaf_owner[leaf];
                                    if(r < 0 || r >= NTask) {continue;}
                                    const double b = (double) domainCount[leaf] * p_bytes + (double) domainCountGas[leaf] * g_bytes;
                                    if(b <= 0.0) {continue;}
                                    if(rank_acc[(size_t) r] == 0.0) {touched.push_back(r);}
                                    rank_acc[(size_t) r] += b;
                                }
                                int best_r = -1; double best_b = 0.0;
                                for(int r : touched)
                                {
                                    const double b = rank_acc[(size_t) r];
                                    rank_acc[(size_t) r] = 0.0;
                                    if(b > best_b || (b == best_b && (best_r < 0 || r < best_r))) {best_b = b; best_r = r;}
                                }
                                pref_owner[(size_t) s] = best_r;
                                pref_bytes[(size_t) s] = best_b;
                            }
                            int c2_ok = 0;
                            if(domain_seed_owners_from_prefs(multipledomains, seg_tbl, n_quantities, bound, roundoff, pref_owner, pref_bytes, init_fresh_owner))
                            {
                                c2_ok = domain_targeted_keep_owners_solve(multipledomains, seg_tbl, n_quantities, bound, roundoff,
                                                                          init_fresh_owner, pref_owner, pref_bytes, cand2_owner);
                            }
                            if(c2_ok && domain_candidate_fits_memory(multipledomains, seg_tbl, n_quantities, cand2_owner))
                            {
                                cand2_map.resize((size_t) NTopleaves);
                                for(int s = 0; s < n_segments; s++)
                                {
                                    const int t = cand2_owner[(size_t) s];
                                    for(int leaf = fresh_start[s]; leaf <= fresh_end[s]; leaf++) {cand2_map[(size_t) leaf] = t;}
                                }
                            }
                        }
                        catch(const std::bad_alloc &)
                        {
                            c2_alloc_bad = 1;
                            cand2_map.clear();
                        }
                        std::vector<double>().swap(seg_tbl);
                    }
#ifdef _OPENMP
#pragma omp section
#endif
                    {
                        try
                        {
                            std::vector<std::vector<int>> task_segs((size_t) NTask);
                            for(int s = 0; s < n_segments; s++)
                            {
                                const int ft = DomainTask[fresh_start[s]];
                                if(ft >= 0 && ft < NTask) {task_segs[(size_t) ft].push_back(s);}
                            }
                            std::vector<double> r_acc((size_t) NTask, 0.0);
                            std::vector<int> touched;
                            touched.reserve(64);
                            std::vector<DomainRelabelEdge> edges;
                            edges.reserve((size_t) NTask * 4);
                            for(int ft = 0; ft < NTask; ft++)
                            {
                                touched.clear();
                                for(int s : task_segs[(size_t) ft])
                                {
                                    for(int leaf = fresh_start[s]; leaf <= fresh_end[s]; leaf++)
                                    {
                                        const int pr = prev_leaf_owner[leaf];
                                        if(pr < 0 || pr >= NTask) {continue;}
                                        const double b = (double) domainCount[leaf] * p_bytes + (double) domainCountGas[leaf] * g_bytes;
                                        if(b <= 0.0) {continue;}
                                        if(r_acc[(size_t) pr] == 0.0) {touched.push_back(pr);}
                                        r_acc[(size_t) pr] += b;
                                    }
                                }
                                for(int pr : touched)
                                {
                                    edges.push_back(DomainRelabelEdge{r_acc[(size_t) pr], ft, pr});
                                    r_acc[(size_t) pr] = 0.0;
                                }
                            }
                            domain_build_relabel_candidate(multipledomains, fresh_start, fresh_end, edges, cand3_owner, cand3_map);
                        }
                        catch(const std::bad_alloc &)
                        {
                            c3_alloc_bad = 1;
                            cand3_map.clear();
                        }
                    }
                }
                if(c2_alloc_bad || c3_alloc_bad) {alloc_ok = 0;}
            }
        }
        catch(const std::bad_alloc &)
        {
            alloc_ok = 0;
        }
    }

    int all_ok = 0;
    MPI_Allreduce(&alloc_ok, &all_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!all_ok) {return 0;}

    const int has1 = !cand1_map.empty() ? 1 : 0;
    const int has2 = !cand2_map.empty() ? 1 : 0;
    const int has3 = !cand3_map.empty() ? 1 : 0;
    if(!has1 && !has2 && !has3) {return 0;}

    /* Compare exact real export bytes across baseline + surviving candidate(s) in one collective. */
    const int *maps[4] = {DomainTask, has1 ? cand1_map.data() : NULL, has2 ? cand2_map.data() : NULL, has3 ? cand3_map.data() : NULL};
    unsigned long long gbytes[4] = {0ULL, 0ULL, 0ULL, 0ULL};
    domain_measure_export_bytes_multi(4, maps, gbytes);

    int winner = 0;
    unsigned long long best_bytes = gbytes[0];
    if(has1 && gbytes[1] < best_bytes) {winner = 1; best_bytes = gbytes[1];}
    if(has2 && gbytes[2] < best_bytes) {winner = 2; best_bytes = gbytes[2];}
    if(has3 && gbytes[3] < best_bytes) {winner = 3; best_bytes = gbytes[3];}

    if(winner == 1) {return domain_install_verified_candidate(multipledomains, prev_start, prev_end, cand1_owner, 1);}
    if(winner == 2) {return domain_install_verified_candidate(multipledomains, fresh_start, fresh_end, cand2_owner, 0);}
    if(winner == 3) {return domain_install_verified_candidate(multipledomains, fresh_start, fresh_end, cand3_owner, 0);}
    return 0;
}

/* Full-decomposition locality preservation: gathers each fresh segment's dominant resident owner via one
 * collective MPI_DOUBLE_INT/MPI_MAXLOC over `g_local_leaf_counts` in O(NTopleaves) (never rescans P[]),
 * seeds ownership from those resident ranks, and runs the same targeted swap solver against the baseline bounds
 * (with `DOMAIN_KEEP_OWNERS_FAIR_SHARE_FLOOR` + roundoff). Installs only if every bound and strict memory cap
 * is satisfied and real export bytes drop. */
static int domain_full_keep_owners(int multipledomains, const int *fresh_start, const int *fresh_end)
{
    if(NTask <= 1) {return 0;}
#ifdef SUBFIND
    if(GrNr >= 0) {return 0;}
#endif
    const int n_segments = multipledomains * NTask;
    int has_subcycle = 0, base_quantities = 4;
    const int n_quantities = domain_keep_owners_num_quantities(&has_subcycle, &base_quantities);

    struct DomainSegMaxLoc { double val; int rank; };
    std::vector<DomainSegMaxLoc> loc_ml, glob_ml;
    int prep_ok = (g_local_leaf_counts_valid && g_local_leaf_counts && g_local_leaf_counts_n == NTopleaves) ? 1 : 0;
    if(prep_ok)
    {
        try
        {
            loc_ml.resize((size_t) n_segments);
            glob_ml.resize((size_t) n_segments);
        }
        catch(const std::bad_alloc &)
        {
            prep_ok = 0;
        }
    }
    int prep_all = 0;
    MPI_Allreduce(&prep_ok, &prep_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!prep_all) {return 0;}

    const uint64_t p_bytes = (uint64_t)(sizeof(struct particle_data) + sizeof(peanokey));
    const uint64_t g_bytes = (uint64_t) sizeof(struct gas_cell_data);
    const uint64_t max_exact_dbl = (1ULL << 53);
    const int *lc_part = g_local_leaf_counts;
    const int *lc_gas  = g_local_leaf_counts + (size_t) NTopleaves;
    for(int s = 0; s < n_segments; s++)
    {
        uint64_t sb = 0ULL;
        for(int leaf = fresh_start[s]; leaf <= fresh_end[s]; leaf++)
        {
            sb += (uint64_t) lc_part[leaf] * p_bytes + (uint64_t) lc_gas[leaf] * g_bytes;
        }
        const uint64_t b = (sb <= max_exact_dbl) ? sb : max_exact_dbl;
        loc_ml[(size_t) s].val  = (double) b;
        loc_ml[(size_t) s].rank = ThisTask;
    }
    MPI_Allreduce(loc_ml.data(), glob_ml.data(), n_segments, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM_WORLD);
    std::vector<DomainSegMaxLoc>().swap(loc_ml);

    std::vector<double> bound, roundoff, seg_fresh, pref_bytes;
    std::vector<int> pref_owner, init_owner, cand_owner, cand_map, relabel_owner, relabel_map;
    int solve_ok = 1;
    try
    {
        pref_owner.assign((size_t) n_segments, -1);
        pref_bytes.assign((size_t) n_segments, 0.0);
        double total_pref = 0.0;
        for(int s = 0; s < n_segments; s++)
        {
            if(glob_ml[(size_t) s].val > 0.0)
            {
                pref_owner[(size_t) s] = glob_ml[(size_t) s].rank;
                pref_bytes[(size_t) s] = glob_ml[(size_t) s].val;
                total_pref += glob_ml[(size_t) s].val;
            }
        }
        std::vector<DomainSegMaxLoc>().swap(glob_ml);
        if(total_pref > 0.0)
        {
            domain_keep_owners_baseline_bounds(n_quantities, base_quantities, has_subcycle, bound, roundoff);
            domain_keep_owners_fill_seg_table(n_segments, fresh_start, fresh_end, n_quantities, base_quantities, has_subcycle, seg_fresh);
            int cf_ok = 0;
            if(domain_seed_owners_from_prefs(multipledomains, seg_fresh, n_quantities, bound, roundoff, pref_owner, pref_bytes, init_owner))
            {
                cf_ok = domain_targeted_keep_owners_solve(multipledomains, seg_fresh, n_quantities, bound, roundoff,
                                                          init_owner, pref_owner, pref_bytes, cand_owner);
            }
            if(cf_ok && domain_candidate_fits_memory(multipledomains, seg_fresh, n_quantities, cand_owner))
            {
                cand_map.resize((size_t) NTopleaves);
                for(int s = 0; s < n_segments; s++)
                {
                    const int t = cand_owner[(size_t) s];
                    for(int leaf = fresh_start[s]; leaf <= fresh_end[s]; leaf++) {cand_map[(size_t) leaf] = t;}
                }
            }
            std::vector<double>().swap(seg_fresh);

            /* Fallback candidate: exact rank-ID bijection of the fresh baseline maximizing overlap
             * with the resident segment owners gathered above (0% load-balance change, zero extra MPI). */
            {
                std::vector<std::vector<int>> task_segs((size_t) NTask);
                for(int s = 0; s < n_segments; s++)
                {
                    const int ft = DomainTask[fresh_start[s]];
                    if(ft >= 0 && ft < NTask) {task_segs[(size_t) ft].push_back(s);}
                }
                std::vector<double> r_acc((size_t) NTask, 0.0);
                std::vector<int> touched;
                touched.reserve(32);
                std::vector<DomainRelabelEdge> edges;
                edges.reserve((size_t) NTask * 4);
                for(int ft = 0; ft < NTask; ft++)
                {
                    touched.clear();
                    for(int s : task_segs[(size_t) ft])
                    {
                        const int pr = pref_owner[(size_t) s];
                        const double b = pref_bytes[(size_t) s];
                        if(pr < 0 || pr >= NTask || b <= 0.0) {continue;}
                        if(r_acc[(size_t) pr] == 0.0) {touched.push_back(pr);}
                        r_acc[(size_t) pr] += b;
                    }
                    for(int pr : touched)
                    {
                        edges.push_back(DomainRelabelEdge{r_acc[(size_t) pr], ft, pr});
                        r_acc[(size_t) pr] = 0.0;
                    }
                }
                domain_build_relabel_candidate(multipledomains, fresh_start, fresh_end, edges, relabel_owner, relabel_map);
            }
        }
    }
    catch(const std::bad_alloc &)
    {
        solve_ok = 0;
    }
    std::vector<DomainSegMaxLoc>().swap(glob_ml);
    std::vector<double>().swap(seg_fresh);
    std::vector<double>().swap(bound);
    std::vector<double>().swap(roundoff);
    std::vector<double>().swap(pref_bytes);
    std::vector<int>().swap(pref_owner);
    std::vector<int>().swap(init_owner);

    int solve_all = 0;
    MPI_Allreduce(&solve_ok, &solve_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    const int has_cand = !cand_map.empty() ? 1 : 0;
    const int has_relabel = !relabel_map.empty() ? 1 : 0;
    if(!solve_all || (!has_cand && !has_relabel)) {return 0;}

    const int *maps[3] = {DomainTask, has_cand ? cand_map.data() : NULL, has_relabel ? relabel_map.data() : NULL};
    unsigned long long gbytes[3] = {0ULL, 0ULL, 0ULL};
    domain_measure_export_bytes_multi(3, maps, gbytes);
    int winner = 0;
    unsigned long long best_bytes = gbytes[0];
    if(has_cand && gbytes[1] < best_bytes) {winner = 1; best_bytes = gbytes[1];}
    if(has_relabel && gbytes[2] < best_bytes) {winner = 2; best_bytes = gbytes[2];}
    if(winner == 1) {return domain_install_verified_candidate(multipledomains, fresh_start, fresh_end, cand_owner, 0);}
    if(winner == 2) {return domain_install_verified_candidate(multipledomains, fresh_start, fresh_end, relabel_owner, 0);}
    return 0;
}

/* Free what a lightweight repartition allocated for its split and assignment, in LIFO order. */
static void domain_light_free_work_arrays(void)
{
    myfree(list_workgas); myfree(list_work); myfree(list_loadgas); myfree(list_load);
    myfree(list_MaxPartGas); myfree(list_MaxPart);
    myfree(list_N_gas); myfree(list_NumPart);
    myfree(toGetGas); myfree(toGet); myfree(toGoGas); myfree(toGo);
    myfree(domainCountGas); myfree(domainCount); myfree(domainWorkGas); myfree(domainWork);
    myfree(particle_hydro_cost); myfree(particle_total_cost);
    domain_records_drop();
}

/* The largest share of any balanced quantity (work, particles, gas work, gas cells, and with DOMAIN_TIMEBINS=1 the work of
   each balanced timebin) held by one top leaf that cost-driven refinement could still split, i.e. one holding more than
   DOMAIN_COST_REFINE_MIN_COUNT particles. No assignment of whole leaves can give any task less than this. Reads the
   per-leaf totals domain_sumCost has reduced across ranks, so every rank gets the same answer. */
static double domain_largest_refinable_leaf_share(void)
{
    double tot_work = 0, tot_count = 0, tot_workgas = 0, tot_countgas = 0;
    for(int l = 0; l < NTopleaves; l++) {tot_work += domainWork[l]; tot_count += domainCount[l]; tot_workgas += domainWorkGas[l]; tot_countgas += domainCountGas[l];}
    double largest = 0;
    for(int l = 0; l < NTopleaves; l++)
    {
        if(domainCount[l] <= DOMAIN_COST_REFINE_MIN_COUNT) {continue;}
        double f;
        f = (tot_work > 0) ? domainWork[l] / tot_work : 0; if(f > largest) {largest = f;}
        f = (tot_count > 0) ? domainCount[l] / tot_count : 0; if(f > largest) {largest = f;}
        f = (tot_workgas > 0) ? domainWorkGas[l] / tot_workgas : 0; if(f > largest) {largest = f;}
        f = (tot_countgas > 0) ? domainCountGas[l] / tot_countgas : 0; if(f > largest) {largest = f;}
#if (DOMAIN_TIMEBINS == 1)
        for(int k = 0; k < NumTimeBinsToBeBalanced; k++)   /* each balanced timebin's per-leaf costs are already normalized to its total */
        {
            if(domainBinGravCost[k * NTopleaves + l] > largest) {largest = domainBinGravCost[k * NTopleaves + l];}
            if(domainBinHydroCost[k * NTopleaves + l] > largest) {largest = domainBinHydroCost[k * NTopleaves + l];}
        }
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
        if(domainWorkSubcycle != NULL && SubcycleWorkTotal > 0.0)
        {
            if(domainWorkSubcycle[l] > largest) {largest = domainWorkSubcycle[l];}
        }
#endif
    }
    return largest;
}


/*! This function allocates all the stuff that will be required for the tree-construction/walk later on */
void domain_allocate(void)
{
  size_t bytes, all_bytes = 0;

  /* Sized from the assignment cap, not this rank's storage: the top tree is refined by a computation
   * every rank runs over the same globally-shared counts, and this bound decides where that
   * refinement stops (domain_insertnode and the tree-import/merge paths all test against it).  A
   * rank-dependent bound would let ranks build DIFFERENT top trees, and every particle's destination
   * is read off that tree. Floor against the rank-uniform top-leaf refinement target so high-rank
   * runs do not hit repeated "Can't combine trees due to lack of storage" retries. */
  long long max_top = (long long) (All.TopNodeAllocFactor * All.MaxPartAssignable + 1);
  if(NTask >= 16 && All.MaxPartAssignable > 0)
  {
      double leaves_per_rank = domain_toptree_refinement_scale() * (double) All.DomainSegmentsPerRank;
      const double min_leaves_per_rank = domain_min_toptree_leaves_per_rank();
      if(leaves_per_rank < min_leaves_per_rank) {leaves_per_rank = min_leaves_per_rank;}
      const double target_top_leaves = leaves_per_rank * (double) NTask;
      long long leaf_floor = (long long) ceil(2.5 * (8.0 / 7.0) * target_top_leaves) + 8LL;
      const long long cap_floor = (long long) All.MaxPartAssignable * 2LL;
      if(leaf_floor > cap_floor) {leaf_floor = cap_floor;}
      if(leaf_floor > (long long) INT_MAX) {leaf_floor = (long long) INT_MAX;}
      if(leaf_floor > max_top) {max_top = leaf_floor;}
  }
  if(max_top > (long long) INT_MAX) {max_top = (long long) INT_MAX;}
  MaxTopNodes = (int) max_top;

  DomainStartList = (int *) mymalloc("DomainStartList", bytes = (NTask * All.DomainSegmentsPerRank * sizeof(int)));
  all_bytes += bytes;

  DomainEndList = (int *) mymalloc("DomainEndList", bytes = (NTask * All.DomainSegmentsPerRank * sizeof(int)));
  all_bytes += bytes;

  TopNodes = (struct topnode_data *) mymalloc("TopNodes", bytes = (MaxTopNodes * sizeof(struct topnode_data) + MaxTopNodes * sizeof(int)));
  all_bytes += bytes;

  DomainTask = (int *) (TopNodes + MaxTopNodes);

  PRINT_STATUS(" ..allocated %g MByte for top-level domain structure", all_bytes / (1024.0 * 1024.0));

  domain_allocated_flag = 1;
}

void domain_free(void)
{
  if(domain_allocated_flag)
    {
      myfree(TopNodes);
      myfree(DomainEndList);
      myfree(DomainStartList);
      domain_allocated_flag = 0;
    }
}

static struct topnode_data *save_TopNodes;
static int *save_DomainStartList, *save_DomainEndList;

void domain_free_trick(int segments_per_rank_while_parked)
{
  if(domain_allocated_flag)
    {
      save_TopNodes = TopNodes;
      save_DomainEndList = DomainEndList;
      save_DomainStartList = DomainStartList;
      gpu_peano_walk_mark_all_dirty();
      domain_allocated_flag = 0;
      domain_layout_parked = 1;
      domain_parked_segments_per_rank = All.DomainSegmentsPerRank;
      /* What the nested decomposition builds is sized for the population the caller is about to
       * decompose -- for one group of a group-finding pass, far smaller than the whole run. */
      All.DomainSegmentsPerRank = segments_per_rank_while_parked;
    }
  else
    {endrun(90000013); return;} /* not allocated: soft bad-stop + return (void fn, MPI-free, symmetric invariant); drains at the next domain poll */
}

void domain_allocate_trick(void)
{
  domain_allocated_flag = 1;
  TopNodes = save_TopNodes;
  DomainEndList = save_DomainEndList;
  DomainStartList = save_DomainStartList;
  gpu_peano_walk_mark_all_dirty();
  /* The count goes back with the arrays it sized; restoring one without the other is what would
   * corrupt them.  Only a count that was really parked: domain_free_trick leaves the saved value
   * alone when it finds nothing allocated, and installing that would zero the live count. */
  if(domain_layout_parked)
    {
      All.DomainSegmentsPerRank = domain_parked_segments_per_rank;
      domain_layout_parked = 0;
    }
}


/* this function determines how particle work-costs are 'weighted' for load-balancing. if you 
    have additional, expensive physics which only apply to a subset of particles, it may be worth 
    up-weighting those particles here, so the code knows to try and spread them around. otherwise, 
    they may end up all bunched onto the same processor */
/* Hydro work weight of one active step of a gas cell: cells with more neighbours cost more, and the
   physics modules whose cost is dominated by dense gas weight it further. An estimate, summed over the
   cell's active steps into CellP[].HydroWorkEstimate.  One definition for host and device: domain_cost_functions.h. */
static double domain_gas_work_weight(int i) {return domain_gas_work_weight_core(i, P, CellP);}

#if defined(GALSF) && !defined(CHIMES)
/* Provisional prior for the feedback work of a star particle, per active step: every star-particle type
   is weighted, young ones (active feedback sources) most. Zero for anything else. Not used with CHIMES,
   where the chemistry dominates the cost. Summed over active steps into P[].ExtraWorkEstimate. */
static double domain_star_age_work_weight(int i)
{
    if(is_galsf_stellar_candidate_type(P[i].Type, All.ComovingIntegrationOn) && (P[i].Mass>0))
    {
        double star_age = evaluate_stellar_age_Gyr(i);
        if(star_age>0.1) {return 3.125;} else {if(star_age>0.035) {return 5.;} else {return 10.;}}
    }
    return 0;
}
#endif

/* Clear one particle's work history: a particle with no parent to inherit from starts here. */
void domain_clear_work_history(int i)
{
    P[i].GravWork = 0; P[i].MinGravWorkBin = -1;
#if defined(GALSF) && !defined(CHIMES)
    P[i].ExtraWorkEstimate = 0; P[i].MinExtraWorkBin = -1;
#endif
    if(P[i].Type == 0) {CellP[i].HydroWorkEstimate = 0; CellP[i].MinHydroWorkBin = -1;}
}

/* Clear the work recorded since the last production decomposition, which has just balanced on it. */
void domain_reset_work_history(void)
{
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for(int i = 0; i < NumPart; i++) {domain_clear_work_history(i);}
}

/* One completed active step of particle i, as work for the next domain decomposition: a gas cell's
   hydro work estimate, a star's feedback prior. Called once per active particle per step, when its
   next timestep is assigned. Gravity records its own work when a walk commits. A star formed this step
   is still on the active list here (spawned stars are appended to it, converted cells stay on it), and
   this runs before the next decomposition, so its first call is the one prior weight a new star carries. */
void domain_record_step_work(int i)
{
    if(P[i].Type == 0)
    {
        CellP[i].HydroWorkEstimate += (float) domain_gas_work_weight(i);
        CellP[i].MinHydroWorkBin = min_work_bin(CellP[i].MinHydroWorkBin, (signed char) P[i].TimeBin);
    }
#if defined(GALSF) && !defined(CHIMES)
    else
    {
        const double weight = domain_star_age_work_weight(i);
        if(weight > 0) {P[i].ExtraWorkEstimate += (float) weight; P[i].MinExtraWorkBin = min_work_bin(P[i].MinExtraWorkBin, (signed char) P[i].TimeBin);}
    }
#endif
}

/* Particle i merges into j, which survives and walks once: j keeps the larger history (these predict
   the next interval's work, they are not conserved) and the smaller timebin it was done on. */
void domain_merge_work_history(int i, int j)
{
    if(P[i].GravWork > P[j].GravWork) {P[j].GravWork = P[i].GravWork;}
    P[j].MinGravWorkBin = min_work_bin(P[j].MinGravWorkBin, P[i].MinGravWorkBin);
#if defined(GALSF) && !defined(CHIMES)
    if(P[i].ExtraWorkEstimate > P[j].ExtraWorkEstimate) {P[j].ExtraWorkEstimate = P[i].ExtraWorkEstimate;}
    P[j].MinExtraWorkBin = min_work_bin(P[j].MinExtraWorkBin, P[i].MinExtraWorkBin);
#endif
    if(P[i].Type == 0 && P[j].Type == 0)
    {
        if(CellP[i].HydroWorkEstimate > CellP[j].HydroWorkEstimate) {CellP[j].HydroWorkEstimate = CellP[i].HydroWorkEstimate;}
        CellP[j].MinHydroWorkBin = min_work_bin(CellP[j].MinHydroWorkBin, CellP[i].MinHydroWorkBin);
    }
}

/* Per-particle domain costs from the work recorded since the last production decomposition.
   Gravity work of a particle is the interactions its walks evaluated, plus the stellar-feedback prior
   converted to the same units by a provisional factor taken from the interval,
   C = sum(w * GravWork) / sum(ExtraWorkEstimate) over stars, w being each star's current age weight.
   C is only roughly the interactions per star step: a step whose walk was skipped adds to the
   denominator and not the numerator, a star whose age weight changed during the interval is weighted
   by its current one, and a star formed during the interval brings its gas cell's walks into the
   numerator but only its own steps into the denominator. The 0.1 floor keeps a particle that never walked
   from costing nothing. Hydro work of a gas cell is its hydro work estimate (plus, in a step-loop decomposition, one step's
   weight if it is active now: domain_prepay_armed).
   particle_total_cost -- the work queue and the cost-driven top-tree refinement -- is the sum of the
   two, each normalized to its global total, the same construction normalized_load uses, so a region
   heavy in either kind of work is refined and spread. particle_hydro_cost -- the gas-work queue -- is
   the hydro work alone. Frequency is in all of these: a particle on a short timestep was active more
   often, so no per-timebin weighting is applied. Also fills NtypeLocal and the two local totals. */
/* The a-priori estimate of a particle's work relative to a bare gravity target, used before any work has been recorded:
   a gas cell's per-step hydro weight, a star particle's age weight, nothing for anything else. */
static double domain_a_priori_cost_multiplier(int i)
{
    const int type = dp_type(i);
    if(type == 0) {return dp_gas_work_weight(i);}
#if defined(GALSF) && !defined(CHIMES)
    /* the age weight is read from the particle (its cosmological age is evaluated on the host only), so only candidates are */
    return is_galsf_stellar_candidate_type(type, All.ComovingIntegrationOn) ? domain_star_age_work_weight(i) : 0;
#else
    return 0;
#endif
}

/* Gather the costing records of the decomposition in progress on the device (g_dprec), or leave the accessors on
   P[]/CellP[] where it declines.  Either way the loops that read them compute the same bits. */
static void domain_records_gather(void)
{
    domain_records_drop();
    if(!gpu_domain_takes(NumPart)) {return;}
    if((size_t) NumPart > g_dprec_cap)
    {
        domain_records_release();
        g_dprec_buf = (struct domain_particle_record *) malloc((size_t) NumPart * sizeof(struct domain_particle_record));
        if(!g_dprec_buf) {return;}
        g_dprec_cap = (size_t) NumPart;
    }
#ifdef SUBFIND
    const int grnr = GrNr;
#else
    const int grnr = -1;
#endif
    if(gpu_domain_particle_records(g_dprec_buf, NumPart, grnr)) {g_dprec = g_dprec_buf;}   /* armed only once complete */
}

static void domain_compute_particle_costs(void)
{
    /* global sums: [0] sum(w * GravWork) over stars, [1] sum(ExtraWorkEstimate), [2] sum(0.1 + GravWork), [3] sum(hydro),
       [4] all recorded work. Per-thread partials are merged in ascending thread ID order
       so float sums remain deterministic for a given thread count. */
    domain_records_gather();
    double sums[5] = {0, 0, 0, 0, 0};
    domain_no_work_recorded = 0;
    const int prepay = domain_prepay_armed && !UseAllParticles;   /* step-loop decompositions only */

    int nth = 1;
#ifdef _OPENMP
    if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, NumPart)) {nth = omp_get_max_threads();}
#endif
    struct CostPartial { double sums[5]; double gc; double hc; int nt[6]; };
    struct CostPartial *partials = (nth > 1) ? (struct CostPartial *) calloc((size_t) nth, sizeof(struct CostPartial)) : NULL;
    if(partials == NULL) {nth = 1;}

    int n_actual = 1;
#ifdef _OPENMP
    #pragma omp parallel num_threads(nth) if(nth > 1)
    {
        const int tid = (nth > 1) ? omp_get_thread_num() : 0;
        #pragma omp single
        {n_actual = (nth > 1) ? omp_get_num_threads() : 1;}
        double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0;
        #pragma omp for schedule(static)
        for(int i = 0; i < NumPart; i++)
        {
#ifdef SUBFIND
            if(dp_skip(i)) {continue;}
#endif
            s2 += domain_gravity_work(i);
            s4 += (double) dp_grav_work(i);
#if defined(GALSF) && !defined(CHIMES)
            s4 += (double) dp_extra_work(i);
#endif
            if(dp_type(i) == 0) {s4 += (double) dp_hydro_work(i);}
            if(dp_type(i) == 0) {s3 += (double) dp_hydro_work(i);}
            if(prepay && dp_type(i) == 0 && TimeBinActive[dp_timebin(i)]) {s3 += dp_gas_work_weight(i);}
#if defined(GALSF) && !defined(CHIMES)
            if(dp_extra_work(i) > 0) {s0 += domain_star_age_work_weight(i) * (double) dp_grav_work(i); s1 += (double) dp_extra_work(i);}
#endif
        }
        if(nth > 1)
        {
            partials[tid].sums[0] = s0; partials[tid].sums[1] = s1;
            partials[tid].sums[2] = s2; partials[tid].sums[3] = s3; partials[tid].sums[4] = s4;
        }
        else
        {
            sums[0] = s0; sums[1] = s1; sums[2] = s2; sums[3] = s3; sums[4] = s4;
        }
    }
#else
    for(int i = 0; i < NumPart; i++)
    {
#ifdef SUBFIND
        if(dp_skip(i)) {continue;}
#endif
        sums[2] += domain_gravity_work(i);
        sums[4] += (double) dp_grav_work(i);
#if defined(GALSF) && !defined(CHIMES)
        sums[4] += (double) dp_extra_work(i);
#endif
        if(dp_type(i) == 0) {sums[4] += (double) dp_hydro_work(i);}
        if(dp_type(i) == 0) {sums[3] += (double) dp_hydro_work(i);}
        if(prepay && dp_type(i) == 0 && TimeBinActive[dp_timebin(i)]) {sums[3] += dp_gas_work_weight(i);}
#if defined(GALSF) && !defined(CHIMES)
        if(dp_extra_work(i) > 0) {sums[0] += domain_star_age_work_weight(i) * (double) dp_grav_work(i); sums[1] += (double) dp_extra_work(i);}
#endif
    }
#endif
    if(nth > 1)
    {
        for(int tid = 0; tid < n_actual; tid++)
        {
            for(int k = 0; k < 5; k++) {sums[k] += partials[tid].sums[k];}
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, sums, 5, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    if(sums[4] <= 0)
    {
        /* Nothing has been recorded yet: weight each particle by the a-priori estimate of its work, (1 + multiplier) times
           the bare gravity floor, and count active gas cells at that floor for the gas queue. */
        domain_no_work_recorded = 1;
        domain_stellar_prior_scale = 0;
        if(ThisTask == 0) {PRINT_STATUS(" ..no work recorded yet: costs from the a-priori estimate");}
        gravcost = gascost = 0;
        if(nth > 1) {memset(partials, 0, (size_t) nth * sizeof(struct CostPartial));}
        n_actual = 1;
#ifdef _OPENMP
        #pragma omp parallel num_threads(nth) if(nth > 1)
        {
            const int tid = (nth > 1) ? omp_get_thread_num() : 0;
            #pragma omp single
            {n_actual = (nth > 1) ? omp_get_num_threads() : 1;}
            double gc = 0, hc = 0;
            int nt[6] = {0, 0, 0, 0, 0, 0};
            #pragma omp for schedule(static)
            for(int i = 0; i < NumPart; i++)
            {
#ifdef SUBFIND
                if(dp_skip(i)) {continue;}
#endif
                nt[dp_type(i)]++;
                const double total = (1 + domain_a_priori_cost_multiplier(i)) * 0.1;
                const double hydro = (dp_type(i) == 0 && (TimeBinActive[dp_timebin(i)] || UseAllParticles)) ? 0.1 : 0;
                particle_total_cost[i] = (float) total;
                particle_hydro_cost[i] = (float) hydro;
                gc += total;
                hc += hydro;
            }
            if(nth > 1)
            {
                partials[tid].gc = gc; partials[tid].hc = hc;
                for(int t = 0; t < 6; t++) {partials[tid].nt[t] = nt[t];}
            }
            else
            {
                gravcost = gc; gascost = hc;
                for(int t = 0; t < 6; t++) {NtypeLocal[t] += nt[t];}
            }
        }
#else
        for(int i = 0; i < NumPart; i++)
        {
#ifdef SUBFIND
            if(dp_skip(i)) {continue;}
#endif
            NtypeLocal[dp_type(i)]++;
            const double total = (1 + domain_a_priori_cost_multiplier(i)) * 0.1;
            const double hydro = (dp_type(i) == 0 && (TimeBinActive[dp_timebin(i)] || UseAllParticles)) ? 0.1 : 0;
            particle_total_cost[i] = (float) total;
            particle_hydro_cost[i] = (float) hydro;
            gravcost += total;
            gascost += hydro;
        }
#endif
        if(nth > 1)
        {
            for(int tid = 0; tid < n_actual; tid++)
            {
                gravcost += partials[tid].gc;
                gascost  += partials[tid].hc;
                for(int t = 0; t < 6; t++) {NtypeLocal[t] += partials[tid].nt[t];}
            }
        }
        free(partials);
        return;
    }
    domain_stellar_prior_scale = (sums[1] > 0) ? sums[0] / sums[1] : 0;
    const double grav_total = sums[2] + domain_stellar_prior_scale * sums[1];
    const double inv_grav_total = (grav_total > 0) ? 1.0 / grav_total : 0, inv_hydro_total = (sums[3] > 0) ? 1.0 / sums[3] : 0;
    gravcost = gascost = 0;
    if(nth > 1) {memset(partials, 0, (size_t) nth * sizeof(struct CostPartial));}
    n_actual = 1;
#ifdef _OPENMP
    #pragma omp parallel num_threads(nth) if(nth > 1)
    {
        const int tid = (nth > 1) ? omp_get_thread_num() : 0;
        #pragma omp single
        {n_actual = (nth > 1) ? omp_get_num_threads() : 1;}
        double gc = 0, hc = 0;
        int nt[6] = {0, 0, 0, 0, 0, 0};
        #pragma omp for schedule(static)
        for(int i = 0; i < NumPart; i++)
        {
#ifdef SUBFIND
            if(dp_skip(i)) {continue;}
#endif
            nt[dp_type(i)]++;
            const double grav = domain_gravity_work(i) + domain_stellar_work(i);
            double hydro = (dp_type(i) == 0) ? (double) dp_hydro_work(i) : 0;
            if(prepay && dp_type(i) == 0 && TimeBinActive[dp_timebin(i)]) {hydro += dp_gas_work_weight(i);}
            const double total = grav * inv_grav_total + hydro * inv_hydro_total;
            particle_total_cost[i] = (float) total;
            particle_hydro_cost[i] = (float) hydro;
            gc += total;
            hc += hydro;
        }
        if(nth > 1)
        {
            partials[tid].gc = gc; partials[tid].hc = hc;
            for(int t = 0; t < 6; t++) {partials[tid].nt[t] = nt[t];}
        }
        else
        {
            gravcost = gc; gascost = hc;
            for(int t = 0; t < 6; t++) {NtypeLocal[t] += nt[t];}
        }
    }
#else
    for(int i = 0; i < NumPart; i++)
    {
#ifdef SUBFIND
        if(dp_skip(i)) {continue;}
#endif
        NtypeLocal[dp_type(i)]++;
        const double grav = domain_gravity_work(i) + domain_stellar_work(i);
        double hydro = (dp_type(i) == 0) ? (double) dp_hydro_work(i) : 0;
        if(prepay && dp_type(i) == 0 && TimeBinActive[dp_timebin(i)]) {hydro += dp_gas_work_weight(i);}
        const double total = grav * inv_grav_total + hydro * inv_hydro_total;
        particle_total_cost[i] = (float) total;
        particle_hydro_cost[i] = (float) hydro;
        gravcost += total;
        gascost += hydro;
    }
#endif
    if(nth > 1)
    {
        for(int tid = 0; tid < n_actual; tid++)
        {
            gravcost += partials[tid].gc;
            gascost  += partials[tid].hc;
            for(int t = 0; t < 6; t++) {NtypeLocal[t] += partials[tid].nt[t];}
        }
    }
    free(partials);
}


/*! Update the adaptive domain balance weights based on measured imbalance from the
 *  current decomposition. Weights are shifted toward the metric with the worst imbalance,
 *  following the GADGET-4 approach. Uses exponential moving average with smoothing factor alpha. */
void domain_update_adaptive_weights(void)
{
    double alpha = 0.3; /* smoothing factor: 0 = keep old weights, 1 = fully replace */
    double imbal_work = 0, imbal_load = 0, imbal_workgas = 0;
    double sumwork = 0, sumload = 0, sumworkgas = 0;
    double maxwork = 0, maxloadd = 0, maxworkgas = 0;

    for(int i = 0; i < NTask; i++) {
        sumwork += list_work[i];
        sumload += list_load[i];
        sumworkgas += list_workgas[i];
        if(list_work[i] > maxwork) maxwork = list_work[i];
        if(list_load[i] > maxloadd) maxloadd = list_load[i];
        if(list_workgas[i] > maxworkgas) maxworkgas = list_workgas[i];
    }

    /* imbalance = max/avg - 1: 0 = perfect, higher = worse */
    if(sumwork > 0) imbal_work = maxwork / (sumwork / NTask) - 1.0;
    if(sumload > 0) imbal_load = maxloadd / (sumload / NTask) - 1.0;
    if(sumworkgas > 0) imbal_workgas = maxworkgas / (sumworkgas / NTask) - 1.0;

    /* target weights proportional to measured imbalance (shift attention to worst-balanced metric) */
    double eps = 0.05; /* minimum weight floor to prevent any metric from being totally ignored */
    double target_work = DMAX(imbal_work, eps);
    double target_load = DMAX(imbal_load, eps);
    double target_workgas = (sumworkgas > 0) ? DMAX(imbal_workgas, eps) : 0.0;

    double target_total = target_work + target_load + target_workgas;
    target_work /= target_total;
    target_load /= target_total;
    target_workgas /= target_total;

    /* exponential moving average update */
    All.DomainFacWork = (1.0 - alpha) * All.DomainFacWork + alpha * target_work;
    All.DomainFacLoad = (1.0 - alpha) * All.DomainFacLoad + alpha * target_load;
    All.DomainFacWorkGas = (1.0 - alpha) * All.DomainFacWorkGas + alpha * target_workgas;

    /* ensure minimum floor */
    if(All.DomainFacWork < eps) All.DomainFacWork = eps;
    if(All.DomainFacLoad < eps) All.DomainFacLoad = eps;

    if(ThisTask == 0) {
        printf("Domain adaptive weights: work=%.3f  load=%.3f  workgas=%.3f  (imbalance: work=%.3f load=%.3f gas=%.3f)\n",
               All.DomainFacWork, All.DomainFacLoad, All.DomainFacWorkGas, imbal_work, imbal_load, imbal_workgas);
    }
}


/*! This function carries out the actual domain decomposition for all
 *  particle types. It will try to balance the work-load for each domain,
 *  as estimated from the work recorded since the last decomposition (domain_compute_particle_costs).  The decomposition will
 *  respect the maximum allowed memory-imbalance given by the value of
 *  PartAllocFactor.
 */
int domain_decompose(void)
{
    int i, no, status;
    long long sumtogo, sumload, sumloadgas;
    int maxload, maxloadgas, multipledomains = All.DomainSegmentsPerRank;
    double sumwork, maxwork, sumworkgas, maxworkgas;

    for(i = 0; i < 6; i++) {NtypeLocal[i] = 0;}

    /* compute and cache per-particle costs once, reused in domain_check_for_local_refine and domain_sumCost */
    particle_total_cost = (float *) mymalloc("particle_total_cost", NumPart * sizeof(float));
    particle_hydro_cost = (float *) mymalloc("particle_hydro_cost", NumPart * sizeof(float));
    domain_compute_particle_costs();
    /* because Ntype[] is of type `long long', we cannot do a simple MPI_Allreduce() to sum the total particle numbers */
    sumup_large_ints(6, NtypeLocal, Ntype);

    for(i = 0, totpartcount = 0; i < 6; i++) {totpartcount += Ntype[i];}

    {
        double loc_cg[2] = {gravcost, gascost}, glob_cg[2] = {0.0, 0.0};
        MPI_Allreduce(loc_cg, glob_cg, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        totgravcost = glob_cg[0];
        totgascost  = glob_cg[1];
    }

#if (DOMAIN_TIMEBINS == 1)
    domain_init_timebin_costs(); /* compute per-timebin normalization before tree building / cost accumulation */
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    domain_init_subcycle_work_total();
#endif
#if (DOMAIN_TIMEBINS == 1) || defined(TRANSPORT_SUBCYCLE_CELL_LEVELS)
    /* Align top-tree refinement cost with the composite cost balanced by domain_sumCost(), so fine timebins
       and subcycled transport regions are refined rather than left in large indivisible top leaves. */
    {
#if (DOMAIN_TIMEBINS == 1)
        double grav_norm_sum[TIMEBINS], hydro_norm_sum[TIMEBINS];
        double grav_norm_all = 0.0, hydro_norm_all = 0.0;
        for(int k_ = 0; k_ < NumTimeBinsToBeBalanced; k_++) {
            grav_norm_all  += GravCostNormFactors[k_];
            hydro_norm_all += HydroCostNormFactors[k_];
        }
        for(int b = 0; b < TIMEBINS; b++) {
            double gs = 0.0, hs = 0.0;
            for(int k_ = 0; k_ < NumTimeBinsToBeBalanced; k_++) {
                if(ListOfTimeBinsToBeBalanced[k_] >= b) {
                    gs += GravCostNormFactors[k_];
                    hs += HydroCostNormFactors[k_];
                }
            }
            grav_norm_sum[b]  = gs;
            hydro_norm_sum[b] = hs;
        }
#endif
        double new_gravcost = 0.0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+: new_gravcost) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, NumPart))
#endif
        for(int n = 0; n < NumPart; n++)
        {
#ifdef SUBFIND
            if(dp_skip(n)) {continue;}
#endif
            double c = 0.0;
#if (DOMAIN_TIMEBINS == 1)
            const double grav_work_ = domain_gravity_work(n), stellar_work_ = domain_stellar_work(n);
            const int grav_bin_ = domain_work_bin(dp_min_grav_bin(n), dp_timebin(n));
            const double gn = (grav_bin_ >= 0 && grav_bin_ < TIMEBINS) ? grav_norm_sum[grav_bin_] : ((grav_bin_ < 0) ? grav_norm_all : 0.0);
            c += gn * grav_work_;
            if(stellar_work_ > 0.0) {
                const int stellar_bin_ = domain_stellar_work_bin(n);
                const double sn = (stellar_bin_ >= 0 && stellar_bin_ < TIMEBINS) ? grav_norm_sum[stellar_bin_] : ((stellar_bin_ < 0) ? grav_norm_all : 0.0);
                c += sn * stellar_work_;
            }
            if(dp_type(n) == 0) {
                const int hydro_bin_ = domain_work_bin(dp_min_hydro_bin(n), dp_timebin(n));
                const double hn = (hydro_bin_ >= 0 && hydro_bin_ < TIMEBINS) ? hydro_norm_sum[hydro_bin_] : ((hydro_bin_ < 0) ? hydro_norm_all : 0.0);
                c += hn * domain_hydro_bin_work(n);
            }
#else
            c = (double) particle_total_cost[n];
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
            if(SubcycleWorkNormFactor > 0.0) {c += SubcycleWorkNormFactor * domain_subcycle_work(n);}
#endif
            particle_total_cost[n] = (float) c;
            new_gravcost += c;
        }
        gravcost = new_gravcost;
        MPI_Allreduce(&gravcost, &totgravcost, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    }
#endif

    /* determine global dimensions of domain grid */
    domain_findExtent();
    {int toptree_status = domain_determineTopTree();
     if(toptree_status) {domain_free_aux_cost_arrays(); myfree(particle_hydro_cost); myfree(particle_total_cost); return toptree_status;}}
    myfree(particle_hydro_cost); myfree(particle_total_cost);

    /* find the split of the domain grid; snapshot segment boundaries on the host heap with
     * collective admission (never touches Base arena or hard-exits on memory pressure; releases
     * capacity immediately on rejection or after locality preservation). */
    const int n_segments_full = multipledomains * NTask;
    std::vector<int> fresh_full_start, fresh_full_end;
    auto release_full_snaps = [&]() {
        std::vector<int>().swap(fresh_full_start);
        std::vector<int>().swap(fresh_full_end);
    };
    int full_snap_ok = (g_local_leaf_counts_valid && g_local_leaf_counts && g_local_leaf_counts_n == NTopleaves) ? 1 : 0;
    if(full_snap_ok)
    {
        try
        {
            fresh_full_start.resize((size_t) n_segments_full);
            fresh_full_end.resize((size_t) n_segments_full);
        }
        catch(const std::bad_alloc &)
        {
            full_snap_ok = 0;
            release_full_snaps();
        }
    }
    int full_snap_all = 0;
    MPI_Allreduce(&full_snap_ok, &full_snap_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!full_snap_all) {release_full_snaps();}

    domain_findSplit_work_balanced(n_segments_full, NTopleaves);
    if(full_snap_all)
    {
        std::copy(DomainStartList, DomainStartList + n_segments_full, fresh_full_start.begin());
        std::copy(DomainEndList, DomainEndList + n_segments_full, fresh_full_end.begin());
    }
    domain_assign_load_or_work_balanced(1, multipledomains);

    status = domain_check_memory_bound(multipledomains);
    if(status == 0 && full_snap_all)
    {
        domain_full_keep_owners(multipledomains, fresh_full_start.data(), fresh_full_end.data());
    }

    if(status != 0)		/* the optimum balanced solution violates memory constraint, let's try something different */
    {
      if(ThisTask == 0) {printf("Note: the domain decomposition is suboptimum because the ceiling for memory-imbalance is reached\n");}

      domain_findSplit_load_balanced(multipledomains * NTask, NTopleaves);
      if(full_snap_all)
      {
          std::copy(DomainStartList, DomainStartList + n_segments_full, fresh_full_start.begin());
          std::copy(DomainEndList, DomainEndList + n_segments_full, fresh_full_end.begin());
      }
      domain_assign_load_or_work_balanced(0,multipledomains);
      status = domain_check_memory_bound(multipledomains);
      if(status == 0 && full_snap_all)
      {
          domain_full_keep_owners(multipledomains, fresh_full_start.data(), fresh_full_end.data());
      }
      release_full_snaps();

      if(status != 0)
      {
          /* The per-rank cap is PartAllocFactor times the average particle count per rank AT THE TIME THE
           * CAP WAS SET -- when the initial conditions were read, or when PartAllocFactor was last changed
           * on a restart.  A run whose particle number grows spends that headroom, so say so with the
           * numbers rather than leaving the user to work out why a limit they never chose was reached. */
          if(ThisTask == 0)
          {
              const double avg_now = (NTask > 0) ? ((double) All.TotNumPart / (double) NTask) : 0.0;
              const double avg_when_capped = (All.PartAllocFactor > 0) ? ((double) All.MaxPartAssignable / All.PartAllocFactor) : 0.0;
              printf("No domain decomposition fits within the per-rank limit on particles.\n");
              printf("  particles now:  %lld total, %.0f per rank on average\n", (long long) All.TotNumPart, avg_now);
              printf("  when cap set:   %.0f per rank on average", avg_when_capped);
              if(avg_when_capped > 0) {printf("  (growth since: %.2fx)", avg_now / avg_when_capped);}
              printf("\n");
              printf("  per-rank cap:   %d = %g x PartAllocFactor %g x that average\n",
                     domain_bound_limit, (double) REDUC_FAC_FOR_MEMORY_IN_DOMAIN, All.PartAllocFactor);
              printf("  best attempt:   %lld per rank, over the cap by %lld\n", domain_bound_needed, domain_bound_needed - domain_bound_limit);
              /* Changing PartAllocFactor on a restart re-derives the cap from the CURRENT particle count,
               * so what is needed is a factor over the CURRENT average -- NOT the old factor scaled by
               * how much the run has grown, which would reserve that much again and exhaust the node.
               * There is also a limit to what a restart will take: the run's capacity ceiling was fixed
               * when it started, and a restart refuses a factor that would put the per-rank slot count
               * above it (restart.cc).  A factor that would be refused is not worth suggesting, so when
               * the ceiling is what binds, say that and point at the one route that does work. */
              if(avg_now > 0)
              {
                  const double factor_needed  = 1.1 * (double) domain_bound_needed / (REDUC_FAC_FOR_MEMORY_IN_DOMAIN * avg_now);
                  const double factor_ceiling = (double) All.MaxPartExpandable / avg_now;
                  if(factor_needed <= factor_ceiling)
                      printf("Restart with PartAllocFactor of about %.2f, or treat the present state as the\n"
                             "initial conditions for a new run.  Changing it re-derives the cap from the current\n"
                             "particle count, so it need only cover the imbalance above -- raising it in\n"
                             "proportion to how much the run has grown would reserve far more memory than that.\n",
                             factor_needed);
                  else
                      printf("A restart cannot fix this: it would need PartAllocFactor of about %.2f, and this run\n"
                             "cannot go above %.2f, its ceiling of %d particle slots per rank having been fixed when\n"
                             "it started.  Treat the present state as the initial conditions for a new run.\n",
                             factor_needed, factor_ceiling, All.MaxPartExpandable);
              }
              fflush(stdout);
          }
          /* All ranks arrive here together, because the bound check tests counts that domain_sumCost has
           * already reduced across all of them, so the stop can be requested and drained on the spot
           * rather than continuing into the exchange with an assignment that does not fit.  Anything
           * rank-local added to that check would break this and hang the poll below. */
          endrun(90000022);
          gizmo_exit_bad_stop_if_requested("domain:memory_bound");
      }
    }
    release_full_snaps();
    if(!UseAllParticles)
    {
        domain_leaf_share_after_full = domain_largest_refinable_leaf_share();
        PRINT_STATUS(" ..largest share of a balanced quantity in one refinable top leaf: %g (fair share %g)", domain_leaf_share_after_full, 1.0 / NTask);
    }

    /* Freed only after the memory-bound retry above, which calls
       domain_assign_load_or_work_balanced() a second time and reads these arrays. Freeing them
       before it leaves that call dereferencing NULL. */
    domain_free_aux_cost_arrays();

    if(ThisTask == 0)
    {
        sumload = maxload = sumloadgas = maxloadgas = 0;
        sumwork = sumworkgas = maxwork = maxworkgas = 0;

        for(i = 0; i < NTask; i++)
        {
            sumload += list_load[i];
            sumloadgas += list_loadgas[i];
            sumwork += list_work[i];
            sumworkgas += list_workgas[i];

            if(list_load[i] > maxload) {maxload = list_load[i];}
            if(list_loadgas[i] > maxloadgas) {maxloadgas = list_loadgas[i];}
            if(list_work[i] > maxwork) {maxwork = list_work[i];}
            if(list_workgas[i] > maxworkgas) {maxworkgas = list_workgas[i];}
        }

        printf("Balance: gravity work-load balance=%g   memory-balance=%g   hydro work-load balance=%g\n",
	     maxwork / (sumwork / NTask), maxload / (((double) sumload) / NTask), maxworkgas / ((sumworkgas + 1.0e-30) / NTask));
    }

    /* update adaptive weights for next decomposition based on current imbalance */
    if(ThisTask == 0) {domain_update_adaptive_weights();}
    MPI_Bcast(&All.DomainFacWork, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&All.DomainFacLoad, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&All.DomainFacWorkGas, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    /* flag the particles that need to be exported and accumulate exact export bytes */
#ifdef SUBFIND
    domain_flagged_export_bytes = domain_flag_exports(GrNr);
#else
    domain_flagged_export_bytes = domain_flag_exports(-1);
#endif
    domain_flagged_bytes_valid = 1;

    int iter = 0, ret;
    size_t exchange_limit;
    const size_t exchange_overhead = NTask * (24 * sizeof(int) + 16 * sizeof(MPI_Request));
    const size_t exchange_min_package = sizeof(struct particle_data) + sizeof(struct gas_cell_data) + sizeof(peanokey);

    do
    {
        /* arena-capacity guard (see domain_Decomposition_light): the old size_t
         * `FreeBytes - overhead <= 0` underflowed and never fired. Guard explicitly and
         * request a graceful symmetric stop, drained at the all-rank poll below. */
        if(FreeBytes <= exchange_overhead + exchange_min_package) {
            printf("task=%d: domain exchange arena exhausted (FreeBytes=%g MB)\n", ThisTask, FreeBytes / (1024.0 * 1024.0));
            endrun(90000014);
            exchange_limit = exchange_min_package;   /* avoid size_t underflow; poll below exits before use */
        } else {
            exchange_limit = FreeBytes - exchange_overhead;
        }

        /* determine for each cpu how many particles have to be shifted to other cpus */
        ret = domain_countToGo(exchange_limit);

        for(i = 0, sumtogo = 0; i < NTask; i++) {sumtogo += toGo[i];}

        sumup_longs(1, &sumtogo, &sumtogo);

        PRINT_STATUS(" ..iter=%d exchange of %d%09d particles (ret=%d)", iter, (int) (sumtogo / 1000000000), (int) (sumtogo % 1000000000), ret);

        /* predicted post-exchange occupancy -- guard BEFORE domain_exchange() receives
         * into P[]/CellP[] so an overflow never overruns the arrays (drained at the poll). */
        {
            int n; long long ng_out = 0, ng_in = 0, gas_out = 0, gas_in = 0;
            for(n = 0; n < NTask; n++) {ng_out += toGo[n]; ng_in += toGet[n]; gas_out += toGoGas[n]; gas_in += toGetGas[n];}
            if((long long)NumPart - ng_out + ng_in > All.MaxPart)    {endrun(90000015);}
            if((long long)N_gas   - gas_out + gas_in > All.MaxPartGas) {endrun(90000016);}
        }
        gizmo_exit_bad_stop_if_requested("domain:exchange_capacity");

        domain_exchange();
        gizmo_exit_bad_stop_if_requested("domain:exchange");

        iter++;
    }
    while(ret > 0);
    g_domain_particle_leaf_valid = 0;
    g_local_leaf_counts_valid = 0;
    domain_trim_sumcost_retained(/*allow_leaf_free=*/1);

    return 0;
}






int domain_check_memory_bound(int multipledomains)
{
  int ta, m, i;
  long long load, gasload, max_load, max_gasload;   /* sums of leaf counts for a candidate assignment: checked before any is narrowed */
  double work, workgas;

  max_load = max_gasload = 0;

  for(ta = 0; ta < NTask; ta++)
    {
      load = gasload = 0;
      work = workgas = 0;

      for(m = 0; m < multipledomains; m++)
      for(i = DomainStartList[ta * multipledomains + m]; i <= DomainEndList[ta * multipledomains + m]; i++)
	  {
	    load += domainCount[i];
	    gasload += domainCountGas[i];
	    work += domainWork[i];
	    workgas += domainWorkGas[i];
	  }

      /* stored as int; a load past INT_MAX also exceeds DomainMaxPartLocal, so that candidate is rejected below */
      list_load[ta] = (load > INT_MAX) ? INT_MAX : (int) load;
      list_loadgas[ta] = (gasload > INT_MAX) ? INT_MAX : (int) gasload;
      list_work[ta] = work;
      list_workgas[ta] = workgas;

      if(load > max_load) {max_load = load;}
      if(gasload > max_gasload) {max_gasload = gasload;}
    }

#ifdef SUBFIND
  if(GrNr >= 0)
    {
      load = max_load;
      gasload = max_gasload;

      for(i = 0; i < NumPart; i++)
	  {
	    if(P[i].GrNr != GrNr)
	    {
	      load++;
	      if(P[i].Type == 0) {gasload++;}
	    }
	  }
      MPI_Allreduce(&load, &max_load, 1, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
      MPI_Allreduce(&gasload, &max_gasload, 1, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
    }
#endif

    if(max_load > DomainMaxPartLocal)
    {
      domain_bound_needed = max_load; domain_bound_limit = DomainMaxPartLocal;
      if(ThisTask == 0) {printf("desired memory imbalance=%g  (limit=%d, needed=%lld)\n", (max_load * All.PartAllocFactor) / DomainMaxPartLocal, DomainMaxPartLocal, max_load);}
      return 1;
    }

    if(max_gasload > DomainMaxGasLocal)
    {
      domain_bound_needed = max_gasload; domain_bound_limit = DomainMaxGasLocal;
      if(ThisTask == 0) {printf("desired memory imbalance=%g  (GAS/FLUID) (limit=%d, needed=%lld)\n", (max_gasload * All.PartAllocFactor) / DomainMaxGasLocal, DomainMaxGasLocal, max_gasload);}
      return 1;
    }

  return 0;
}


/* Unordered O(min(shift, n_move)) parallel relocation of surviving non-gas P[] and Key[]
 * from [src_start, src_start + n_move) to [dst_start, dst_start + n_move) in domain_exchange().
 * Non-gas order in [N_gas, NumPart) is not preserved across domain_exchange() (compaction already
 * swaps from NumPart-1 and peano_hilbert_order() re-sorts afterward), so overlapping shifts only
 * need to relocate the `shift` boundary elements across the non-overlapping tail/head. */
static void domain_shift_non_gas(int dst_start, int src_start, int n_move)
{
  if(n_move <= 0 || dst_start == src_start) {return;}
  const size_t psz = sizeof(struct particle_data), ksz = sizeof(peanokey);
  const int right = (dst_start > src_start) ? 1 : 0;
  const int shift = right ? (dst_start - src_start) : (src_start - dst_start);
  int copy_dst, copy_src, copy_n;
  if(shift >= n_move)
    {
      copy_dst = dst_start;
      copy_src = src_start;
      copy_n   = n_move;
    }
  else if(right)
    {
      copy_dst = src_start + n_move;
      copy_src = src_start;
      copy_n   = shift;
    }
  else
    {
      copy_dst = dst_start;
      copy_src = src_start + n_move - shift;
      copy_n   = shift;
    }
  const int p_on_device = gpu_domain_move_range(copy_dst, copy_src, copy_n);   /* the records move where they live */
#ifdef _OPENMP
  if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, copy_n))
    {
      const int nthr = omp_get_max_threads();
      if(nthr > 1)
        {
#pragma omp parallel num_threads(nthr)
          {
            const int nt = omp_get_num_threads(), tid = omp_get_thread_num();
            const int lo = (int)(((long long) copy_n * tid) / nt);
            const int hi = (int)(((long long) copy_n * (tid + 1)) / nt);
            if(hi > lo)
              {
                if(!p_on_device) {memcpy(P + copy_dst + lo, P + copy_src + lo, (size_t)(hi - lo) * psz);}
                memcpy(Key + copy_dst + lo, Key + copy_src + lo, (size_t)(hi - lo) * ksz);
              }
          }
          return;
        }
    }
#endif
  if(!p_on_device) {memcpy(P + copy_dst, P + copy_src, (size_t) copy_n * psz);}
  memcpy(Key + copy_dst, Key + copy_src, (size_t) copy_n * ksz);
}

/* Move the particles in slots src[s] to slots dst[s] (with their gas cells if with_cells), the two sets disjoint:
 * the records on the device where it takes the move, the keys on the host where they live. */
static void domain_move_particle_slots(const std::vector<int> &dst, const std::vector<int> &src, int with_cells)
{
  const int n_moves = (int) dst.size();
  if(n_moves <= 0) {return;}
  const int on_device = gpu_domain_move_records(dst.data(), src.data(), n_moves, with_cells);
  if(on_device < 0) {return;}  /* post-launch failure already requested controlled stop; do not replay overwritten slots on host */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_moves))
#endif
  for(int s = 0; s < n_moves; s++)
    {
      const int d = dst[s], sr = src[s];
      if(!on_device) {P[d] = P[sr]; if(with_cells) {CellP[d] = CellP[sr];}}
      Key[d] = Key[sr];
    }
}

/* Passes 1 and 2 of domain_exchange on the device: the flagged particles are classified, packed into the send
 * buffers in the host's order (gas first, by destination, by slot), and unflagged.  Fills count[]/count_gas[],
 * dst_rank[] and keyBuf[] as the host passes do.  The records land in partBuf/gasBuf, or with `direct` in device
 * buffers MPI sends from (*part_dev, *gas_dev; gpu_domain_free_send_buffers after the sends).  Returns 0, with
 * nothing changed, where the device declines -- including when the leaf cache the destinations come from is stale. */
static int domain_exchange_pack_on_device(long count_togo, long count_togo_gas, long *count, long *count_gas, int *dst_rank,
                                          peanokey *keyBuf, struct particle_data *partBuf, struct gas_cell_data *gasBuf,
                                          int direct, struct particle_data **part_dev, struct gas_cell_data **gas_dev)
{
  *part_dev = NULL; *gas_dev = NULL;
  if(count_togo <= 0 || !gpu_domain_takes(NumPart) || !domain_dest_to_device(/*reuse=*/1)) {return 0;}
  std::vector<unsigned long long> order;
  try {order.resize((size_t) count_togo);} catch(const std::bad_alloc &) {return 0;}
  if(!gpu_domain_pack_exports(NumPart, NTask, toGo, toGoGas, count_togo, count_togo_gas, direct, order.data(),
                              partBuf, gasBuf, part_dev, gas_dev)) {return 0;}
  for(int r = 0; r < NTask; r++) {count_gas[r] = toGoGas[r]; count[r] = toGo[r] - toGoGas[r];}
  /* order[] holds distinct local slot indices k, so each j writes unique keyBuf[j] and dst_rank[k]. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, count_togo))
#endif
  for(long j = 0; j < count_togo; j++)
    {
      const unsigned long long b = order[(size_t) j] >> 32;
      const int k = (int) (order[(size_t) j] & 0xFFFFFFFFull);
      const int r = (b < (unsigned long long) NTask) ? (int) b : (int) (b - (unsigned long long) NTask);
      dst_rank[k] = r;
      keyBuf[j] = Key[k];
    }
  return 1;
}

void domain_exchange(void)
{
    gravity_last_ninter_invalidate();
  if(ghost_require_no_live_pool_for_layout_change("domain_exchange")) {return;}
  domain_records_drop();   /* the slots are about to move */
  long count_togo = 0, count_togo_gas = 0, count_get = 0, count_get_gas = 0;
  long *count, *count_gas, *offset, *offset_gas;
  long *count_recv, *count_recv_gas, *offset_recv, *offset_recv_gas;
  long i, n, ngrp, no, target;
  struct particle_data *partBuf;
  struct gas_cell_data *gasBuf;
  peanokey *keyBuf;

  count = (long *) mymalloc("count", NTask * sizeof(long));
  count_gas = (long *) mymalloc("count_gas", NTask * sizeof(long));
  offset = (long *) mymalloc("offset", NTask * sizeof(long));
  offset_gas = (long *) mymalloc("offset_gas", NTask * sizeof(long));

  count_recv = (long *) mymalloc("count_recv", NTask * sizeof(long));
  count_recv_gas = (long *) mymalloc("count_recv_gas", NTask * sizeof(long));
  offset_recv = (long *) mymalloc("offset_recv", NTask * sizeof(long));
  offset_recv_gas = (long *) mymalloc("offset_recv_gas", NTask * sizeof(long));


  long prec_offset, prec_count;
  long *decrease;

  decrease = (long *) mymalloc("decrease", NTask * sizeof(long));

  for(i = 1, offset_gas[0] = 0, decrease[0] = 0; i < NTask; i++)
    {
      offset_gas[i] = offset_gas[i - 1] + toGoGas[i - 1];
      decrease[i] = toGoGas[i - 1];
    }

  prec_offset = offset_gas[NTask - 1] + toGoGas[NTask - 1];


  offset[0] = prec_offset;
  for(i = 1; i < NTask; i++) {offset[i] = offset[i - 1] + (toGo[i - 1] - decrease[i]);}

  myfree(decrease);

  for(i = 0; i < NTask; i++)
    {
      count_togo += toGo[i];
      count_togo_gas += toGoGas[i];

      count_get += toGet[i];
      count_get_gas += toGetGas[i];

    }
  if(count_togo + count_get > 0) {mg_note_gas_slots_changed();}
  mg_free_kept_amg_hierarchy(1); /* every task is here: free it before the exchange buffers are allocated */

  partBuf = (struct particle_data *) mymalloc("partBuf", count_togo * sizeof(struct particle_data));
  gasBuf = (struct gas_cell_data *) mymalloc("gasBuf", count_togo_gas * sizeof(struct gas_cell_data));
#ifdef CHIMES 
  struct gasVariables *gasChimesBuf;
  ChimesFloat *gasAbundancesBuf, *gasAbundancesRecvBuf, *tempAbundanceArray;
  int abunIndex; 
  gasChimesBuf = (struct gasVariables *) mymalloc("chiBuf", count_togo_gas * sizeof(struct gasVariables));
  gasAbundancesBuf = (ChimesFloat *) mymalloc("abunBuf", count_togo_gas * ChimesGlobalVars.totalNumberOfSpecies * sizeof(ChimesFloat));
  gasAbundancesRecvBuf = (ChimesFloat *) mymalloc("xRecBuf", count_get_gas * ChimesGlobalVars.totalNumberOfSpecies * sizeof(ChimesFloat));
  tempAbundanceArray = (ChimesFloat *) malloc(ChimesGlobalVars.totalNumberOfSpecies * sizeof(ChimesFloat));
#endif
  keyBuf = (peanokey *) mymalloc("keyBuf", count_togo * sizeof(peanokey));
#ifdef GALSF_RESOLVEDISM_RECORDS
  struct single_star_xfer ssx; single_star_xfer_init(ssx, NTask); /* star records follow their particles */
#endif

  for(i = 0; i < NTask; i++) {count[i] = count_gas[i] = 0;}


#ifndef CHIMES
  /* Agree collectively once (and if All.CommChunkSize ever changes) on whether every rank can
   * receive directly into P/CellP and on a common per-message byte cap so every rank enters the
   * exact same MPI exchange schedule without two redundant Allreduces per exchange. */
  static int s_exch_cap_ready = 0;
  static double s_exch_chunk_mb = -1.0;
  static int s_exch_any_staged = 0;
  static unsigned long long s_exch_cap_min = 0;
  if(!s_exch_cap_ready || All.CommChunkSize != s_exch_chunk_mb)
    {
      int local_staged = gizmo_particle_storage_needs_staged_mpi_receive() ? 1 : 0;
      size_t local_cap = comm_chunk_bytes();
      if(local_cap > (size_t) INT_MAX) {local_cap = (size_t) INT_MAX;}
      unsigned long long cap_local = (unsigned long long) local_cap;
      MPI_Allreduce(&local_staged, &s_exch_any_staged, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      MPI_Allreduce(&cap_local, &s_exch_cap_min, 1, MPI_UNSIGNED_LONG_LONG, MPI_MIN, MPI_COMM_WORLD);
      s_exch_chunk_mb = All.CommChunkSize;
      s_exch_cap_ready = 1;
    }
  const int any_staged = s_exch_any_staged;
  /* What the sends read: the host pack buffers, or -- when the device packed them and MPI reads device memory on
   * the non-blocking path below -- device buffers, so the records never cross to the host.  Receivers are unaffected. */
  struct particle_data *sendPart = partBuf;
  struct gas_cell_data *sendGas = gasBuf;
  struct particle_data *sendPartDev = NULL;
  struct gas_cell_data *sendGasDev = NULL;
  if(count_togo > 0)
    {
      const int old_N_gas = N_gas;
      const int old_NumPart = NumPart;
      const int new_N_gas = old_N_gas - (int) count_togo_gas;
      const int n_other_keep = (old_NumPart - old_N_gas) - (int)(count_togo - count_togo_gas);
      int nthreads = 1;
#ifdef _OPENMP
      if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, old_NumPart)) {nthreads = omp_get_max_threads();}
#endif
      if(nthreads < 1) {nthreads = 1;}

      /* Pre-allocate all parallel pack/compaction scratch before mutating any P[k].Type,
       * so an allocation failure never strands MPI and falls back cleanly to the zero-alloc
       * serial compaction loop below. */
      std::vector<int> dst_rank;
      std::vector<long> thr_gas, thr_oth;
      std::vector<int> swap_dst, swap_src;
      int parallel_pack_ok = 1;
      try
        {
          dst_rank.assign((size_t) old_NumPart, -1);
          thr_gas.assign((size_t) nthreads * (size_t) NTask, 0);
          thr_oth.assign((size_t) nthreads * (size_t) NTask, 0);
          const long max_gas_swaps = (count_togo_gas > 0 && new_N_gas > 0)
              ? std::min<long>(count_togo_gas, new_N_gas) : 0;
          const long max_oth_swaps = ((count_togo - count_togo_gas) > 0 && n_other_keep > 0)
              ? std::min<long>(count_togo - count_togo_gas, n_other_keep) : 0;
          const size_t max_swaps = (size_t) std::max<long>(max_gas_swaps, max_oth_swaps);
          swap_dst.reserve(max_swaps);
          swap_src.reserve(max_swaps);
        }
      catch(const std::bad_alloc &)
        {
          dst_rank.clear(); thr_gas.clear(); thr_oth.clear();
          swap_dst.clear(); swap_src.clear();
          parallel_pack_ok = 0;
        }

      if(parallel_pack_ok)
        {
          /* Pass 1 + 2 on the device where it takes them (the same packing order, buffers, counts and flags).
           * Keep domain_exchange MPI sends host-staged (partBuf/gasBuf) and receives direct into P/CellP:
           * GPU pack + single D2H copy avoids both multi-GB parked raw hipMalloc wire buffers and Cray GTL
           * hipIpcOpenMemHandle faults under MPICH_GPU_IPC_ENABLED=1 while letting MPI write received particles
           * directly into P/CellP with zero extra host receive buffer or chunked H2D staging overhead. */
          const int direct_send = 0;
          const int device_packed = domain_exchange_pack_on_device(count_togo, count_togo_gas, count, count_gas, dst_rank.data(), keyBuf,
                                                                   partBuf, gasBuf, direct_send, &sendPartDev, &sendGasDev);
          if(sendPartDev) {sendPart = sendPartDev; if(sendGasDev) {sendGas = sendGasDev;}}
          if(!device_packed)
          {
          /* Single parallel region for Pass 1 (classify/count), prefix offsets, and Pass 2 (pack)
           * so both passes use the exact same actual OpenMP team size even under OMP_DYNAMIC. */
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads) if(nthreads > 1)
#endif
          {
#ifdef _OPENMP
            const int nt  = (nthreads > 1) ? omp_get_num_threads() : 1;
            const int tid = (nthreads > 1) ? omp_get_thread_num()  : 0;
#else
            const int nt  = 1;
            const int tid = 0;
#endif
            const int lo = (int)(((long long) old_NumPart * tid) / nt);
            const int hi = (int)(((long long) old_NumPart * (tid + 1)) / nt);
            long *cg = thr_gas.data() + (size_t) tid * (size_t) NTask;
            long *co = thr_oth.data() + (size_t) tid * (size_t) NTask;
            for(int k = lo; k < hi; k++)
              {
                if((P[k].Type & (32 + 16)) == (32 + 16))
                  {
                    P[k].Type &= 15;
                    const int t_dst = DomainTask[domain_particle_leaf_cached(k)];
                    dst_rank[k] = t_dst;
                    if(P[k].Type == 0) {cg[t_dst]++;} else {co[t_dst]++;}
                  }
              }

#ifdef _OPENMP
#pragma omp barrier
#pragma omp single
#endif
            {
              /* Compute per-thread disjoint write offsets into partBuf/gasBuf/keyBuf. */
              for(int r = 0; r < NTask; r++)
                {
                  long sg = 0, so = 0;
                  for(int t = 0; t < nt; t++)
                    {
                      const size_t idx = (size_t) t * (size_t) NTask + (size_t) r;
                      const long dg = thr_gas[idx]; thr_gas[idx] = offset_gas[r] + sg; sg += dg;
                      const long do_ = thr_oth[idx]; thr_oth[idx] = offset[r] + so; so += do_;
                    }
                  count_gas[r] = sg;
                  count[r] = so;
                }
            }

            /* Pass 2: pack outgoing payloads in parallel across the same team. */
            long *og = thr_gas.data() + (size_t) tid * (size_t) NTask;
            long *oo = thr_oth.data() + (size_t) tid * (size_t) NTask;
            for(int k = lo; k < hi; k++)
              {
                const int t_dst = dst_rank[k];
                if(t_dst < 0) {continue;}
                if(P[k].Type == 0)
                  {
                    const long dst = og[t_dst]++;
                    partBuf[dst] = P[k];
                    gasBuf[dst]  = CellP[k];
                    keyBuf[dst]  = Key[k];
                  }
                else
                  {
                    const long dst = oo[t_dst]++;
                    partBuf[dst] = P[k];
                    keyBuf[dst]  = Key[k];
                  }
              }
          }
          }

#ifdef GALSF_RESOLVEDISM_RECORDS
          /* records travel with their stars, in the packed (= receive) order of each destination */
          for(int r = 0; r < NTask; r++)
            for(long b = offset[r]; b < offset[r] + count[r]; b++)
              {single_star_xfer_detach(ssx, partBuf[b], r);}
#endif
          /* Pass 3: minimal-copy parallel compaction of gas [0, old_N_gas) and non-gas [old_N_gas, old_NumPart). */
          if(count_togo_gas > 0 && new_N_gas > 0)
            {
              int lo = 0, hi = old_N_gas - 1;
              while(lo < new_N_gas)
                {
                  if(dst_rank[lo] < 0) {lo++; continue;}
                  while(hi >= new_N_gas && dst_rank[hi] >= 0) {hi--;}
                  if(hi < new_N_gas) {break;}
                  swap_dst.push_back(lo);
                  swap_src.push_back(hi);
                  lo++; hi--;
                }
              domain_move_particle_slots(swap_dst, swap_src, /*with_cells=*/1);
            }
          if((count_togo - count_togo_gas) > 0 && n_other_keep > 0)
            {
              swap_dst.clear(); swap_src.clear();
              const int other_end = old_N_gas + n_other_keep;
              int lo = old_N_gas, hi = old_NumPart - 1;
              while(lo < other_end)
                {
                  if(dst_rank[lo] < 0) {lo++; continue;}
                  while(hi >= other_end && dst_rank[hi] >= 0) {hi--;}
                  if(hi < other_end) {break;}
                  swap_dst.push_back(lo);
                  swap_src.push_back(hi);
                  lo++; hi--;
                }
              domain_move_particle_slots(swap_dst, swap_src, /*with_cells=*/0);
            }
          /* Place surviving non-gas directly at its final post-receive offset (single shift). */
          const int final_other_start = new_N_gas + (int) count_get_gas;
          if(final_other_start != old_N_gas && n_other_keep > 0)
            {
              domain_shift_non_gas(final_other_start, old_N_gas, n_other_keep);
            }
          N_gas = new_N_gas;
          NumPart = new_N_gas + n_other_keep;
          g_domain_particle_leaf_valid = 0;
        }
      else
        {
          /* Zero-allocation serial fallback if scratch allocation failed under memory pressure. */
          for(n = 0; n < NumPart; n++)
            {
              if((P[n].Type & (32 + 16)) == (32 + 16))
                {
                  P[n].Type &= 15;
                  no = domain_toptree_leaf(Key[n], topNodes);
                  target = DomainTask[no];
                  if(P[n].Type == 0)
                    {
                      partBuf[offset_gas[target] + count_gas[target]] = P[n];
                      keyBuf[offset_gas[target] + count_gas[target]]  = Key[n];
                      gasBuf[offset_gas[target] + count_gas[target]]  = CellP[n];
                      count_gas[target]++;
                      P[n] = P[N_gas - 1];
                      CellP[n] = CellP[N_gas - 1];
                      Key[n] = Key[N_gas - 1];
                      P[N_gas - 1] = P[NumPart - 1];
                      Key[N_gas - 1] = Key[NumPart - 1];
                      NumPart--;
                      N_gas--;
                      n--;
                    }
                  else
                    {
                      partBuf[offset[target] + count[target]] = P[n];
                      keyBuf[offset[target] + count[target]]  = Key[n];
#ifdef GALSF_RESOLVEDISM_RECORDS
                      single_star_xfer_detach(ssx, P[n], target);
#endif
                      count[target]++;
                      P[n] = P[NumPart - 1];
                      Key[n] = Key[NumPart - 1];
                      NumPart--;
                      n--;
                    }
                }
            }
          if(count_get_gas > 0 && NumPart > N_gas)
            {
              memmove(P + N_gas + count_get_gas, P + N_gas, (size_t)(NumPart - N_gas) * sizeof(struct particle_data));
              memmove(Key + N_gas + count_get_gas, Key + N_gas, (size_t)(NumPart - N_gas) * sizeof(peanokey));
            }
        }
    }
  else if(count_get_gas > 0 && NumPart > N_gas)
    {
      domain_shift_non_gas(N_gas + (int) count_get_gas, N_gas, NumPart - N_gas);
    }
#else
  for(n = 0; n < NumPart; n++)
    {
      if((P[n].Type & (32 + 16)) == (32 + 16)) /* flagged with both 16 and 32 */
	{
	  P[n].Type &= 15; /* clear 16 and 32 */

	  no = domain_toptree_leaf(Key[n], topNodes);

	  target = DomainTask[no];

	  if(P[n].Type == 0)
	    {
	      partBuf[offset_gas[target] + count_gas[target]] = P[n];
	      keyBuf[offset_gas[target] + count_gas[target]] = Key[n];
	      for(i = 0; i < ChimesGlobalVars.totalNumberOfSpecies; i++) {gasAbundancesBuf[((offset_gas[target] + count_gas[target]) * ChimesGlobalVars.totalNumberOfSpecies) + i] = ChimesGasVars[n].abundances[i];}
	      free_gas_abundances_memory(&(ChimesGasVars[n]), &ChimesGlobalVars);
	      ChimesGasVars[n].abundances = NULL;
	      ChimesGasVars[n].isotropic_photon_density = NULL;
	      ChimesGasVars[n].G0_parameter = NULL;
	      ChimesGasVars[n].H2_dissocJ = NULL;
	      gasChimesBuf[offset_gas[target] + count_gas[target]] = ChimesGasVars[n];
	      gasBuf[offset_gas[target] + count_gas[target]] = CellP[n];
	      count_gas[target]++;
	    }
	  else
	    {
	      partBuf[offset[target] + count[target]] = P[n];
	      keyBuf[offset[target] + count[target]] = Key[n];
#ifdef GALSF_RESOLVEDISM_RECORDS
	      single_star_xfer_detach(ssx, P[n], target);
#endif
	      count[target]++;
	    }

	  if(P[n].Type == 0)
	    {
	      P[n] = P[N_gas - 1];
	      CellP[n] = CellP[N_gas - 1];
	      Key[n] = Key[N_gas - 1];

	      if (n < N_gas - 1)
		{
		  for(abunIndex = 0; abunIndex < ChimesGlobalVars.totalNumberOfSpecies; abunIndex++)
		    {tempAbundanceArray[abunIndex] = ChimesGasVars[N_gas - 1].abundances[abunIndex];}
		  free_gas_abundances_memory(&(ChimesGasVars[N_gas - 1]), &ChimesGlobalVars);
		  ChimesGasVars[N_gas - 1].abundances = NULL;
		  ChimesGasVars[N_gas - 1].isotropic_photon_density = NULL;
		  ChimesGasVars[N_gas - 1].G0_parameter = NULL;
		  ChimesGasVars[N_gas - 1].H2_dissocJ = NULL;
		  ChimesGasVars[n] = ChimesGasVars[N_gas - 1];
		  allocate_gas_abundances_memory(&(ChimesGasVars[n]), &ChimesGlobalVars);
		  for (abunIndex = 0; abunIndex < ChimesGlobalVars.totalNumberOfSpecies; abunIndex++)
		    {ChimesGasVars[n].abundances[abunIndex] = tempAbundanceArray[abunIndex];}
		}

	      P[N_gas - 1] = P[NumPart - 1];
	      Key[N_gas - 1] = Key[NumPart - 1];

	      NumPart--;
	      N_gas--;
	      n--;
	    }
	  else
	    {
	      P[n] = P[NumPart - 1];
	      Key[n] = Key[NumPart - 1];
	      NumPart--;
	      n--;
	    }
	}
    }

  free(tempAbundanceArray);

  long count_totget;
  count_totget = count_get_gas;
  if(count_totget)
    {
      memmove(P + N_gas + count_totget, P + N_gas, (NumPart - N_gas) * sizeof(struct particle_data));
      memmove(Key + N_gas + count_totget, Key + N_gas, (NumPart - N_gas) * sizeof(peanokey));
    }
#endif


  for(i = 0; i < NTask; i++)
    {
      count_recv_gas[i] = toGetGas[i];
      count_recv[i] = toGet[i] - toGetGas[i];
    }


  for(i = 1, offset_recv_gas[0] = N_gas; i < NTask; i++)
    {offset_recv_gas[i] = offset_recv_gas[i - 1] + count_recv_gas[i - 1];}
  prec_count = N_gas + count_get_gas;


  offset_recv[0] = NumPart - N_gas + prec_count;

  for(i = 1; i < NTask; i++)
    {offset_recv[i] = offset_recv[i - 1] + count_recv[i - 1];}


#if !defined(CHIMES)
  const unsigned long long cap_min = s_exch_cap_min;
  if(!any_staged)
    {
      /* Bounded-window non-blocking peer exchange: symmetric shift windows overlap up to
       * shift_window partner transfers concurrently while preserving exact tag/peer matching. Any rare
       * single-pair message exceeding the agreed single-call byte cap falls back to chunked Sendrecv.
       * Reserve the full per-window request bound upfront so push_back can never throw while MPI
       * operations are in flight; fall back to the bounded 128-shift stack array on allocation failure. */
      const size_t max_nb_bytes = (size_t) cap_min;
      int shift_window = (NTask <= 2048) ? NTask : 256;
      std::vector<MPI_Request> reqs_vec;
      try {
          reqs_vec.reserve((size_t) shift_window * 10ULL);
      } catch(const std::bad_alloc &) {
          shift_window = 128;
      }
      MPI_Request stack_reqs[128 * 10];
      int use_vec_reqs = (shift_window > 128) ? 1 : 0;
      int nreqs = 0;
      int any_oversized = 0;

      auto push_req = [&](MPI_Request *&slot_out) {
          if(use_vec_reqs) {
              reqs_vec.push_back(MPI_REQUEST_NULL);
              slot_out = &reqs_vec.back();
          } else {
              stack_reqs[nreqs] = MPI_REQUEST_NULL;
              slot_out = &stack_reqs[nreqs++];
          }
      };
      auto post_irecv = [&](void *buf, size_t bytes, int src, int tag) {
          if(bytes == 0) {return;}
          if(bytes > max_nb_bytes) {any_oversized = 1; return;}
          MPI_Request *rslot = NULL;
          push_req(rslot);
          MPI_Irecv(buf, (int) bytes, MPI_BYTE, src, tag, MPI_COMM_WORLD, rslot);
      };
      auto post_isend = [&](void *buf, size_t bytes, int dst, int tag) {
          if(bytes == 0) {return;}
          if(bytes > max_nb_bytes) {any_oversized = 1; return;}
          MPI_Request *rslot = NULL;
          push_req(rslot);
          MPI_Isend(buf, (int) bytes, MPI_BYTE, dst, tag, MPI_COMM_WORLD, rslot);
      };

      for(int s0 = 1; s0 < NTask; s0 += shift_window)
        {
          const int s1 = (s0 + shift_window < NTask) ? (s0 + shift_window) : NTask;
          nreqs = 0;
          reqs_vec.clear();
          for(int sh = s0; sh < s1; sh++)
            {
              const int src = (ThisTask - sh + NTask) % NTask;
              post_irecv(P + offset_recv_gas[src],     (size_t) count_recv_gas[src] * sizeof(struct particle_data), src, TAG_PDATA_GAS);
              post_irecv(CellP + offset_recv_gas[src], (size_t) count_recv_gas[src] * sizeof(struct gas_cell_data), src, TAG_GASDATA);
              post_irecv(Key + offset_recv_gas[src],   (size_t) count_recv_gas[src] * sizeof(peanokey),             src, TAG_KEY_GAS);
              post_irecv(P + offset_recv[src],         (size_t) count_recv[src]     * sizeof(struct particle_data), src, TAG_PDATA);
              post_irecv(Key + offset_recv[src],       (size_t) count_recv[src]     * sizeof(peanokey),             src, TAG_KEY);
            }
          for(int sh = s0; sh < s1; sh++)
            {
              const int dst = (ThisTask + sh) % NTask;
              post_isend(sendPart + offset_gas[dst], (size_t) count_gas[dst] * sizeof(struct particle_data), dst, TAG_PDATA_GAS);
              post_isend(sendGas + offset_gas[dst],  (size_t) count_gas[dst] * sizeof(struct gas_cell_data), dst, TAG_GASDATA);
              post_isend(keyBuf + offset_gas[dst],  (size_t) count_gas[dst] * sizeof(peanokey),             dst, TAG_KEY_GAS);
              post_isend(sendPart + offset[dst],     (size_t) count[dst]     * sizeof(struct particle_data), dst, TAG_PDATA);
              post_isend(keyBuf + offset[dst],      (size_t) count[dst]     * sizeof(peanokey),             dst, TAG_KEY);
            }
          if(use_vec_reqs) {
              if(!reqs_vec.empty()) {MPI_Waitall((int) reqs_vec.size(), reqs_vec.data(), MPI_STATUSES_IGNORE);}
          } else {
              if(nreqs > 0) {MPI_Waitall(nreqs, stack_reqs, MPI_STATUSES_IGNORE);}
          }
        }

      if(any_oversized)
        {
          for(ngrp = 1; ngrp < (1 << PTask); ngrp++)
            {
              target = ThisTask ^ ngrp;
              if(target < NTask)
                {
                  const size_t sg_p = (size_t) count_gas[target] * sizeof(struct particle_data);
                  const size_t rg_p = (size_t) count_recv_gas[target] * sizeof(struct particle_data);
                  if(sg_p > max_nb_bytes || rg_p > max_nb_bytes)
                    {MPI_Sizelimited_Sendrecv(sendPart + offset_gas[target], sg_p > max_nb_bytes ? sg_p : 0, MPI_BYTE, target, TAG_PDATA_GAS,
                                              P + offset_recv_gas[target],   rg_p > max_nb_bytes ? rg_p : 0, MPI_BYTE, target, TAG_PDATA_GAS, MPI_COMM_WORLD, MPI_STATUS_IGNORE);}
                  const size_t sg_c = (size_t) count_gas[target] * sizeof(struct gas_cell_data);
                  const size_t rg_c = (size_t) count_recv_gas[target] * sizeof(struct gas_cell_data);
                  if(sg_c > max_nb_bytes || rg_c > max_nb_bytes)
                    {MPI_Sizelimited_Sendrecv(sendGas + offset_gas[target],   sg_c > max_nb_bytes ? sg_c : 0, MPI_BYTE, target, TAG_GASDATA,
                                              CellP + offset_recv_gas[target], rg_c > max_nb_bytes ? rg_c : 0, MPI_BYTE, target, TAG_GASDATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);}
                  const size_t sg_k = (size_t) count_gas[target] * sizeof(peanokey);
                  const size_t rg_k = (size_t) count_recv_gas[target] * sizeof(peanokey);
                  if(sg_k > max_nb_bytes || rg_k > max_nb_bytes)
                    {MPI_Sizelimited_Sendrecv(keyBuf + offset_gas[target], sg_k > max_nb_bytes ? sg_k : 0, MPI_BYTE, target, TAG_KEY_GAS,
                                              Key + offset_recv_gas[target], rg_k > max_nb_bytes ? rg_k : 0, MPI_BYTE, target, TAG_KEY_GAS, MPI_COMM_WORLD, MPI_STATUS_IGNORE);}
                  const size_t so_p = (size_t) count[target] * sizeof(struct particle_data);
                  const size_t ro_p = (size_t) count_recv[target] * sizeof(struct particle_data);
                  if(so_p > max_nb_bytes || ro_p > max_nb_bytes)
                    {MPI_Sizelimited_Sendrecv(sendPart + offset[target], so_p > max_nb_bytes ? so_p : 0, MPI_BYTE, target, TAG_PDATA,
                                              P + offset_recv[target],   ro_p > max_nb_bytes ? ro_p : 0, MPI_BYTE, target, TAG_PDATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);}
                  const size_t so_k = (size_t) count[target] * sizeof(peanokey);
                  const size_t ro_k = (size_t) count_recv[target] * sizeof(peanokey);
                  if(so_k > max_nb_bytes || ro_k > max_nb_bytes)
                    {MPI_Sizelimited_Sendrecv(keyBuf + offset[target], so_k > max_nb_bytes ? so_k : 0, MPI_BYTE, target, TAG_KEY,
                                              Key + offset_recv[target], ro_k > max_nb_bytes ? ro_k : 0, MPI_BYTE, target, TAG_KEY, MPI_COMM_WORLD, MPI_STATUS_IGNORE);}
                }
            }
        }
    }
  else
#endif
  for(ngrp = 1; ngrp < (1 << PTask); ngrp++)
    {
      target = ThisTask ^ ngrp;

      if(target < NTask)
	{
	  if(count_gas[target] > 0 || count_recv_gas[target] > 0)
	    {
            MPI_Sendrecv_into_particle_storage(sendPart + offset_gas[target], count_gas[target] * sizeof(struct particle_data),
			   MPI_BYTE, target, TAG_PDATA_GAS,
			   P + offset_recv_gas[target], count_recv_gas[target] * sizeof(struct particle_data),
			   MPI_BYTE, target, TAG_PDATA_GAS, MPI_COMM_WORLD, MPI_STATUS_IGNORE, 1);

            MPI_Sendrecv_into_particle_storage(sendGas + offset_gas[target], count_gas[target] * sizeof(struct gas_cell_data),
			   MPI_BYTE, target, TAG_GASDATA,
			   CellP + offset_recv_gas[target],
			   count_recv_gas[target] * sizeof(struct gas_cell_data), MPI_BYTE, target,
			   TAG_GASDATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE, 1);
#ifdef CHIMES 
            MPI_Sizelimited_Sendrecv(gasChimesBuf + offset_gas[target], count_gas[target] * sizeof(struct gasVariables),
			   MPI_BYTE, target, TAG_CHIMESDATA, ChimesGasVars + offset_recv_gas[target],
			   count_recv_gas[target] * sizeof(struct gasVariables), MPI_BYTE, target,
			   TAG_CHIMESDATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

#ifdef CHIMES_USE_DOUBLE_PRECISION
            MPI_Sizelimited_Sendrecv(gasAbundancesBuf + (offset_gas[target] * ChimesGlobalVars.totalNumberOfSpecies),
			   count_gas[target] * ChimesGlobalVars.totalNumberOfSpecies, MPI_DOUBLE, target, TAG_ABUNDATA, 
			   gasAbundancesRecvBuf + ((offset_recv_gas[target] - offset_recv_gas[0]) * ChimesGlobalVars.totalNumberOfSpecies),
			   count_recv_gas[target] * ChimesGlobalVars.totalNumberOfSpecies, MPI_DOUBLE, target, 
			   TAG_ABUNDATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
#else 
            MPI_Sizelimited_Sendrecv(gasAbundancesBuf + (offset_gas[target] * ChimesGlobalVars.totalNumberOfSpecies),
			   count_gas[target] * ChimesGlobalVars.totalNumberOfSpecies, MPI_FLOAT, target, TAG_ABUNDATA, 
			   gasAbundancesRecvBuf + ((offset_recv_gas[target] - offset_recv_gas[0]) * ChimesGlobalVars.totalNumberOfSpecies),
			   count_recv_gas[target] * ChimesGlobalVars.totalNumberOfSpecies, MPI_FLOAT, target, 
			   TAG_ABUNDATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
#endif 
#endif 

            MPI_Sizelimited_Sendrecv(keyBuf + offset_gas[target], count_gas[target] * sizeof(peanokey),
			   MPI_BYTE, target, TAG_KEY_GAS,
			   Key + offset_recv_gas[target], count_recv_gas[target] * sizeof(peanokey),
			   MPI_BYTE, target, TAG_KEY_GAS, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	    }


	  if(count[target] > 0 || count_recv[target] > 0)
	    {
	      /* Use the chunking wrapper — fire_m11i with ~6M non-gas parts/rank
	       * × sizeof(struct particle_data)~400 B exceeds int_max for the
	       * MPI_Sendrecv byte count. The gas branch above already uses this
	       * wrapper for the same reason. */
	      MPI_Sendrecv_into_particle_storage(sendPart + offset[target], count[target] * sizeof(struct particle_data),
			   MPI_BYTE, target, TAG_PDATA,
			   P + offset_recv[target], count_recv[target] * sizeof(struct particle_data),
			   MPI_BYTE, target, TAG_PDATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE, 1);

	      MPI_Sizelimited_Sendrecv(keyBuf + offset[target], count[target] * sizeof(peanokey),
			   MPI_BYTE, target, TAG_KEY,
			   Key + offset_recv[target], count_recv[target] * sizeof(peanokey),
			   MPI_BYTE, target, TAG_KEY, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	    }
	}
    }

#ifdef CHIMES 
  /* Loop through received gas cells and read in abundances from the buffer. */ 
  for (target = 0; target < NTask; target++)
    {
      if(count_recv_gas[target] > 0)
	{
	  for (i = 0; i < count_recv_gas[target]; i++)
	    {
	      allocate_gas_abundances_memory(&(ChimesGasVars[offset_recv_gas[target] + i]), &ChimesGlobalVars); 
	      for (abunIndex = 0; abunIndex < ChimesGlobalVars.totalNumberOfSpecies; abunIndex++)
          {ChimesGasVars[offset_recv_gas[target] + i].abundances[abunIndex] = gasAbundancesRecvBuf[((offset_recv_gas[target] - offset_recv_gas[0] + i) * ChimesGlobalVars.totalNumberOfSpecies) + abunIndex];}
	    }
	}
    }
#endif 

#ifdef GALSF_RESOLVEDISM_RECORDS
  single_star_xfer_finish(ssx, P, offset_recv, count_recv); /* the star records, after the particles on either exchange path (non-blocking or the blocking fallback) */
#endif
  NumPart += count_get;
  N_gas += count_get_gas;
  g_domain_particle_leaf_valid = 0;
#ifndef CHIMES
  gpu_domain_free_send_buffers(sendPartDev, sendGasDev);   /* every send has completed */
#endif
  domain_dest_forget();   /* the particle slots moved */


  /* Defensive post-exchange occupancy checks. The predictive caller guard
   * (domain:exchange_capacity) already prevents reaching domain_exchange() with an
   * overflow, so these should be unreachable; kept as soft belt-and-suspenders, drained
   * at the caller's post-exchange poll. */
  if(NumPart > All.MaxPart)
    {
      printf("Task=%d NumPart=%d All.MaxPart=%d\n", ThisTask, NumPart, All.MaxPart);
      endrun(90000090);
    }

  if(N_gas > All.MaxPartGas) {endrun(90000091);}


  myfree(keyBuf);
#ifdef CHIMES 
  myfree(gasAbundancesRecvBuf);
  myfree(gasAbundancesBuf);
  myfree(gasChimesBuf);
#endif 
  myfree(gasBuf);
  myfree(partBuf);


  myfree(offset_recv_gas);
  myfree(offset_recv);
  myfree(count_recv_gas);
  myfree(count_recv);

  myfree(offset_gas);
  myfree(offset);
  myfree(count_gas);
  myfree(count);
}



void domain_findSplit_work_balanced(int ncpu, int ndomain)
{
  int i, start, end;
  double work, workgas, workavg, work_before, workavg_before;
  double load, fac_work, fac_load, fac_workgas;

  for(i = 0, work = load = workgas = 0; i < ndomain; i++)
    {
      work += domainWork[i];
      load += domainCount[i];
      workgas += domainWorkGas[i];
    }
 
      /* Use adaptive weights that are updated after each decomposition based on measured
         imbalance (GADGET-4 approach). All.DomainFacWork/WorkGas/Load are adjusted in
         domain_update_adaptive_weights() after each decomposition. */
      if(workgas <= 0) {
          /* no gas work: redistribute gas weight to gravity and load */
          double total = All.DomainFacWork + All.DomainFacLoad + All.DomainFacWorkGas;
          fac_work = (All.DomainFacWork + 0.5 * All.DomainFacWorkGas) / (total * work);
          fac_load = (All.DomainFacLoad + 0.5 * All.DomainFacWorkGas) / (total * load);
          fac_workgas = 0.0;
      } else {
          double total = All.DomainFacWork + All.DomainFacLoad + All.DomainFacWorkGas;
          fac_work = All.DomainFacWork / (total * work);
          fac_load = All.DomainFacLoad / (total * load);
          fac_workgas = All.DomainFacWorkGas / (total * workgas);
      }

  workavg = 1.0 / ncpu;

  work_before = workavg_before = 0;

  start = 0;

  for(i = 0; i < ncpu; i++)
    {
      work = 0;
      end = start;

      work += fac_work * domainWork[end] + fac_load * domainCount[end] + fac_workgas * domainWorkGas[end];
      while((work + work_before < workavg + workavg_before) || (i == ncpu - 1 && end < ndomain - 1))
	{
	  if((ndomain - end) > (ncpu - i))
	    {end++;}
	  else
	    {break;}

	  work += fac_work * domainWork[end] + fac_load * domainCount[end] + fac_workgas * domainWorkGas[end];
	}

      DomainStartList[i] = start;
      DomainEndList[i] = end;

      work_before += work;
      workavg_before += workavg;
      start = end + 1;
    }
}

static struct domain_segments_data
{
  int task, start, end;
  double work;
  double load;
  double load_activegas;
  double load_gas;         /* gas particle count for memory constraint */
  double normalized_load;
#if (DOMAIN_TIMEBINS == 1)
  double bin_GravCost[TIMEBINS];   /* per-timebin gravity cost for this segment */
  double bin_HydroCost[TIMEBINS];  /* per-timebin hydro cost for this segment */
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
  double work_subcycle;            /* s>0 transport subcycle work for this segment */
#endif
}
 *domainAssign;


/* One balance queue: flat indexed binary min-heap of tasks that can still take a segment,
   ordered by (value, stamp) lowest first — bit-exact equivalent of std::set<balance_queue_entry>
   with zero per-mutation heap allocations and contiguous L1-resident storage. */
struct balance_queue_entry
{
  double value;
  long long stamp;
  int task;
};
static inline bool balance_queue_less(const balance_queue_entry &a, const balance_queue_entry &b)
{
  if(a.value != b.value) {return a.value < b.value;}
  return a.stamp < b.stamp;
}
struct DomainBalanceHeap
{
  std::vector<balance_queue_entry> heap;
  std::vector<int> pos;
  void init_zero(int ntask)
  {
    heap.resize((size_t)ntask);
    pos.resize((size_t)ntask);
    for(int ta = 0; ta < ntask; ta++) {
      heap[(size_t)ta] = {0.0, (long long)ta, ta};
      pos[(size_t)ta] = ta;
    }
  }
  inline void swap_idx(int i, int j)
  {
    balance_queue_entry tmp = heap[(size_t)i];
    heap[(size_t)i] = heap[(size_t)j];
    heap[(size_t)j] = tmp;
    pos[(size_t)heap[(size_t)i].task] = i;
    pos[(size_t)heap[(size_t)j].task] = j;
  }
  inline void sift_up(int i)
  {
    while(i > 0) {
      int p = (i - 1) >> 1;
      if(!balance_queue_less(heap[(size_t)i], heap[(size_t)p])) {break;}
      swap_idx(i, p);
      i = p;
    }
  }
  inline void sift_down(int i)
  {
    const int n = (int)heap.size();
    for(;;) {
      int l = (i << 1) + 1;
      if(l >= n) {break;}
      int best = (l + 1 < n && balance_queue_less(heap[(size_t)(l + 1)], heap[(size_t)l])) ? (l + 1) : l;
      if(!balance_queue_less(heap[(size_t)best], heap[(size_t)i])) {break;}
      swap_idx(i, best);
      i = best;
    }
  }
  inline void update_or_erase(int task, double new_val, long long new_stamp, bool keep)
  {
    int idx = pos[(size_t)task];
    if(idx < 0) {return;}
    if(keep) {
      heap[(size_t)idx].value = new_val;
      heap[(size_t)idx].stamp = new_stamp;
      sift_up(idx);
      sift_down(pos[(size_t)task]);
    } else {
      int last = (int)heap.size() - 1;
      if(idx != last) {
        heap[(size_t)idx] = heap[(size_t)last];
        pos[(size_t)heap[(size_t)idx].task] = idx;
      }
      heap.pop_back();
      pos[(size_t)task] = -1;
      if(idx < (int)heap.size()) {
        sift_up(idx);
        sift_down(pos[(size_t)heap[(size_t)idx].task]);
      }
    }
  }
};

struct tasklist_data
{
  double work;
  double load;
  double load_activegas;
  double load_gas;         /* gas particle count for memory constraint */
  int count;
#if (DOMAIN_TIMEBINS == 1)
  double bin_GravCost[TIMEBINS];   /* per-timebin gravity cost accumulated on this task */
  double bin_HydroCost[TIMEBINS];  /* per-timebin hydro cost accumulated on this task */
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
  double work_subcycle;            /* s>0 transport subcycle work accumulated on this task */
#endif
}
 *tasklist;

int domain_sort_task(const void *a, const void *b)
{
  if(((struct domain_segments_data *) a)->task < (((struct domain_segments_data *) b)->task)) {return -1;}
  if(((struct domain_segments_data *) a)->task > (((struct domain_segments_data *) b)->task)) {return +1;}
  return 0;
}

int domain_sort_load(const void *a, const void *b)
{
  if(((struct domain_segments_data *) a)->normalized_load >
     (((struct domain_segments_data *) b)->normalized_load)) {return -1;}
  if(((struct domain_segments_data *) a)->normalized_load <
     (((struct domain_segments_data *) b)->normalized_load)) {return +1;}
  return 0;
}

void domain_assign_load_or_work_balanced(int mode, int multipledomains)
{
    domain_assign_load_or_work_balanced_impl(mode, multipledomains, 0.0);
}

static void domain_assign_load_or_work_balanced_impl(int mode, int multipledomains, double floor_stop_ratio)
{
  g_domain_assign_stopped_early = 0;
  double target_work_balance, target_load_balance, target_load_activegas_balance, target_load_gas_balance;
  double value, target_max_balance, best_balance;
  double tot_work, tot_load, tot_loadactivegas, tot_loadgas;


  int best_queue, target;
  int i, n, q, ta;

  /* memory limits: reject assignments that would push a rank above this fraction of max capacity */
  double max_load_per_task = DOMAIN_MEMORY_SAFETY_FRACTION * DomainMaxPartLocal;
  double max_gasload_per_task = DOMAIN_MEMORY_SAFETY_FRACTION * DomainMaxGasLocal;

  domain_assigned_objective = -1;
  domainAssign = (struct domain_segments_data *) mymalloc("domainAssign",
							  multipledomains * NTask *
							  sizeof(struct domain_segments_data));

  tasklist = (struct tasklist_data *) mymalloc("tasklist", NTask * sizeof(struct tasklist_data));

  for(ta = 0; ta < NTask; ta++)
    {
      tasklist[ta].work = 0;
      tasklist[ta].load = 0;
      tasklist[ta].load_activegas = 0;
      tasklist[ta].load_gas = 0;
      tasklist[ta].count = 0;
#if (DOMAIN_TIMEBINS == 1)
      for(int k = 0; k < NumTimeBinsToBeBalanced; k++) {tasklist[ta].bin_GravCost[k] = 0; tasklist[ta].bin_HydroCost[k] = 0;}
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
      tasklist[ta].work_subcycle = 0;
#endif
    }

  tot_work = 0;
  tot_load = 0;
  tot_loadactivegas = 0;
  tot_loadgas = 0;
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
  double tot_worksubcycle = 0;
#endif

#if (DOMAIN_TIMEBINS == 1)
  /* Per-timebin cost totals for normalization during imbalance evaluation */
  double tot_binGravCost[TIMEBINS], tot_binHydroCost[TIMEBINS];
  for(int k = 0; k < NumTimeBinsToBeBalanced; k++) {tot_binGravCost[k] = 0; tot_binHydroCost[k] = 0;}
#endif

  const int n_seg_assign = multipledomains * NTask;
#if (DOMAIN_TIMEBINS == 1)
  const long long seg_acc_work = (long long) NTopleaves * (long long) (4 + 2 * NumTimeBinsToBeBalanced);
#else
  const long long seg_acc_work = (long long) NTopleaves * 4LL;
#endif
  const int seg_acc_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, seg_acc_work);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(seg_acc_threaded && n_seg_assign > 1)
#endif
  for(int ns = 0; ns < n_seg_assign; ns++)
    {
      const int s_start = DomainStartList[ns];
      const int s_end   = DomainEndList[ns];
      domainAssign[ns].start = s_start;
      domainAssign[ns].end   = s_end;
      double s_work = 0.0, s_load = 0.0, s_ag = 0.0, s_gas = 0.0;
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
      double s_sub = 0.0;
#endif
      for(int ii = s_start; ii <= s_end; ii++)
	{
	  s_work += domainWork[ii];
	  s_load += domainCount[ii];
	  s_ag   += domainWorkGas[ii];
	  s_gas  += domainCountGas[ii];
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
	  if(domainWorkSubcycle != NULL) {s_sub += domainWorkSubcycle[ii];}
#endif
	}
      domainAssign[ns].work           = s_work;
      domainAssign[ns].load           = s_load;
      domainAssign[ns].load_activegas = s_ag;
      domainAssign[ns].load_gas       = s_gas;
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
      domainAssign[ns].work_subcycle  = s_sub;
#endif
#if (DOMAIN_TIMEBINS == 1)
      /* Loop k outer, ii inner so domainBinGravCost/domainBinHydroCost reads are unit-stride sequential. */
      for(int k = 0; k < NumTimeBinsToBeBalanced; k++)
	{
	  const float *bg_row = domainBinGravCost  + (size_t) k * (size_t) NTopleaves;
	  const float *bh_row = domainBinHydroCost + (size_t) k * (size_t) NTopleaves;
	  double sg = 0.0, sh = 0.0;
	  for(int ii = s_start; ii <= s_end; ii++)
	    {
	      sg += bg_row[ii];
	      sh += bh_row[ii];
	    }
	  domainAssign[ns].bin_GravCost[k]  = sg;
	  domainAssign[ns].bin_HydroCost[k] = sh;
	}
#endif
    }

  /* Deterministic ascending-segment reduction preserves bit-exact totals across all ranks. */
  for(n = 0; n < n_seg_assign; n++)
    {
      tot_work += domainAssign[n].work;
      tot_load += domainAssign[n].load;
      tot_loadactivegas += domainAssign[n].load_activegas;
      tot_loadgas += domainAssign[n].load_gas;
#if (DOMAIN_TIMEBINS == 1)
      for(int k = 0; k < NumTimeBinsToBeBalanced; k++) {
          tot_binGravCost[k] += domainAssign[n].bin_GravCost[k];
          tot_binHydroCost[k] += domainAssign[n].bin_HydroCost[k];
      }
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
      tot_worksubcycle += domainAssign[n].work_subcycle;
#endif
    }

  for(n = 0; n < multipledomains * NTask; n++)
    {
        if(mode==1) {
            domainAssign[n].normalized_load = domainAssign[n].work / (tot_work + 1.0e-30) + domainAssign[n].load_activegas / (tot_loadactivegas + 1.0e-30);
        } else {
            domainAssign[n].normalized_load = domainAssign[n].load / (tot_load + 1.0e-30);
        }
    }

  qsort(domainAssign, multipledomains * NTask, sizeof(struct domain_segments_data), domain_sort_load);

  /* initialize queues (4 flat indexed min-heaps: work, load, active gas, gas memory), every task at zero in task order */
  std::vector<DomainBalanceHeap> queues(N_DOMAINDECOMP_QUEUES);
  for(q = 0; q < N_DOMAINDECOMP_QUEUES; q++) {queues[q].init_zero(NTask);}
  long long queue_stamp = (long long)NTask;

  /* The task a segment goes to from one queue: its least-loaded task (heap[0]), or under the memory cap the
     minimum-(value,stamp) live task the segment fits on (returning heap[0] when none fits, accepting overload
     rather than stopping). Comparing keys before reading tasklist avoids unnecessary cache misses on the rare
     cap-bound fallback while preserving exact std::set traversal order. */
  auto queue_target = [&](int qq, int seg) -> int {
      const auto &h = queues[qq].heap;
      const int chosen = h[0].task;
      if(mode == 1 && (tasklist[chosen].load + domainAssign[seg].load > max_load_per_task || tasklist[chosen].load_gas + domainAssign[seg].load_gas > max_gasload_per_task))
        {
          const int sz = (int)h.size();
          int best_t = -1;
          balance_queue_entry best_e = {0.0, 0, -1};
          for(int idx = 1; idx < sz; idx++)
            {
              const balance_queue_entry &e = h[(size_t)idx];
              if(best_t >= 0 && !balance_queue_less(e, best_e)) {continue;}
              const int t = e.task;
              if(tasklist[t].load + domainAssign[seg].load <= max_load_per_task && tasklist[t].load_gas + domainAssign[seg].load_gas <= max_gasload_per_task)
                {
                  best_t = t;
                  best_e = e;
                }
            }
          if(best_t >= 0) {return best_t;}
        }
      return chosen;
  };

  for(n = 0; n < multipledomains * NTask; n++)
    {
      /* need to decide, which of the tasks that has the lowest load in one of the queues is best */
      for(q = 0, best_balance = 1.0e30, best_queue = 0; q < N_DOMAINDECOMP_QUEUES; q++)
	{
	  target = queue_target(q, n);

	  target_work_balance = (domainAssign[n].work + tasklist[target].work) / (tot_work + 1.0e-30);
	  target_load_balance = (domainAssign[n].load + tasklist[target].load) / (tot_load + 1.0e-30);
	  target_load_activegas_balance = (domainAssign[n].load_activegas + tasklist[target].load_activegas) / (tot_loadactivegas + 1.0e-30);
	  target_load_gas_balance = (domainAssign[n].load_gas + tasklist[target].load_gas) / (tot_loadgas + 1.0e-30);

        if(mode==1) {
            target_max_balance = target_work_balance;
            if(target_max_balance < target_load_balance) {target_max_balance = target_load_balance;}
            if(target_max_balance < target_load_activegas_balance) {target_max_balance = target_load_activegas_balance;}
            if(target_max_balance < target_load_gas_balance) {target_max_balance = target_load_gas_balance;}
#if (DOMAIN_TIMEBINS == 1)
            /* Also check per-timebin cost imbalance: the assignment must balance
               each timebin individually, not just the composite cost */
            for(int k = 0; k < NumTimeBinsToBeBalanced; k++) {
                double bg = (domainAssign[n].bin_GravCost[k] + tasklist[target].bin_GravCost[k]) / (tot_binGravCost[k] + 1.0e-30);
                double bh = (domainAssign[n].bin_HydroCost[k] + tasklist[target].bin_HydroCost[k]) / (tot_binHydroCost[k] + 1.0e-30);
                if(bg > target_max_balance) {target_max_balance = bg;}
                if(bh > target_max_balance) {target_max_balance = bh;}
            }
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
            if(tot_worksubcycle > 0.0) {
                double bsub = (domainAssign[n].work_subcycle + tasklist[target].work_subcycle) / (tot_worksubcycle + 1.0e-30);
                if(bsub > target_max_balance) {target_max_balance = bsub;}
            }
#endif
        } else {
            target_max_balance = target_load_balance;
        }

	  if(target_max_balance < best_balance)
	    {
	      best_balance = target_max_balance;
	      best_queue = q;
	    }
	}

      /* Now we know the best queue, and hence the best target task. Assign this piece to this task */
      target = queue_target(best_queue, n);

      domainAssign[n].task = target;
      tasklist[target].work += domainAssign[n].work;
      tasklist[target].load += domainAssign[n].load;
      tasklist[target].load_activegas += domainAssign[n].load_activegas;
      tasklist[target].load_gas += domainAssign[n].load_gas;
#if (DOMAIN_TIMEBINS == 1)
      for(int k = 0; k < NumTimeBinsToBeBalanced; k++) {
          tasklist[target].bin_GravCost[k] += domainAssign[n].bin_GravCost[k];
          tasklist[target].bin_HydroCost[k] += domainAssign[n].bin_HydroCost[k];
      }
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
      tasklist[target].work_subcycle += domainAssign[n].work_subcycle;
#endif
      tasklist[target].count++;

      /* re-file 'target' in every queue at its new totals, behind any task already at the same total; a task with no room left
         for another segment leaves the queues */
      for(q = 0; q < N_DOMAINDECOMP_QUEUES; q++)
	{
	  switch (q)
	    {
	    case 0:
	      value = tasklist[target].work;
	      break;
	    case 1:
	      value = tasklist[target].load;
	      break;
	    case 2:
	      value = tasklist[target].load_activegas;
	      break;
	    case 3:
	      value = tasklist[target].load_gas;
	      break;
	    default:
	      value = 0;
	      break;
	    }
	  queues[q].update_or_erase(target, value, queue_stamp, tasklist[target].count < multipledomains);
	}
      queue_stamp++;
    }

  /* Iterative refinement (Gadget-4 approach): try random swaps of two segments between tasks, and keep a swap when it
     lowers the objective.  Every balanced quantity has a floor no assignment can go below, an even split or the share of
     its largest single segment, and a task's score on it is the fraction of the avoidable imbalance it still carries,
     (share - floor) / (1 - floor), zero at or below the floor and zero when one segment holds all of it.  The objective is
     the largest score of any task on any quantity: a quantity that cannot be divided does not pin it, and while every
     floor is the even split it ranks assignments exactly as the largest share does.  A swap changes only its two tasks,
     so it is scored from those two plus the largest score held by a task outside the pair: each task's own largest score
     is cached, with the three tasks holding the largest of them.  A swap that leaves the task holding the objective
     untouched cannot lower it, so it is rejected without being scored.  A swap may not take a task over its memory cap,
     nor further over it.  The search stops once no task carries any avoidable imbalance. */
  if(mode == 1 && multipledomains * NTask > 1 && NTask > 1)
  {
      int nswaps_accepted = 0;
      long long iterations_done = 0;
      const int n_segments = multipledomains * NTask;
      /* Target swaps directly at top[0] (the task holding the objective): uniform sampling of
         (s1, s2) over n_segments rejects (1 - 2/NTask) (~99.8% at NTask=1024) of attempts before
         scoring, yielding ~400*multipledomains actual top[0] proposals out of 200*n_segments.
         Direct top[0] sampling evaluates up to 800*multipledomains (2x more active proposals!)
         in O(multipledomains) time with identical determinism across all ranks. */
      const long long max_iterations = (800LL * multipledomains > 8192LL) ? (800LL * multipledomains) : 8192LL;
      const long long max_stale      = (400LL * multipledomains > 4096LL) ? (400LL * multipledomains) : 4096LL;
      /* deterministic 64-bit generator, drawn from its high bits so every segment index is reachable however many there are */
      unsigned long long seed = 42ULL + (unsigned long long) NTask;
      auto next_rand_u64 = [&]() -> unsigned long long {seed = seed * 6364136223846793005ULL + 1442695040888963407ULL; return (seed >> 33);};
      auto random_segment = [&]() -> int {return (int) (next_rand_u64() % (unsigned long long) n_segments);};

      /* Maintain per-task segment lists (compact O(n_segments) ints) for O(1) top[0] selection & swap update. */
      std::vector<int> task_nseg(NTask, 0), task_off(NTask + 1, 0), task_segs(n_segments, 0), seg_pos(n_segments, 0);
      for(int s = 0; s < n_segments; s++) {task_nseg[domainAssign[s].task]++;}
      for(int t = 0; t < NTask; t++) {task_off[t + 1] = task_off[t] + task_nseg[t];}
      {
          std::vector<int> cur(task_off.begin(), task_off.begin() + NTask);
          for(int s = 0; s < n_segments; s++) {
              int t = domainAssign[s].task;
              int p = cur[t]++ - task_off[t];
              task_segs[task_off[t] + p] = s;
              seg_pos[s] = p;
          }
      }

      /* the balanced quantities: work, particles, active-gas work, gas cells, per balanced timebin gravity and hydro, and s>0 subcycle work */
#if (DOMAIN_TIMEBINS == 1)
      const int base_quantities = 4 + 2 * NumTimeBinsToBeBalanced;
#else
      const int base_quantities = 4;
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
      const int has_subcycle = (domainWorkSubcycle != NULL && tot_worksubcycle > 0.0) ? 1 : 0;
#else
      const int has_subcycle = 0;
#endif
      const int n_quantities = base_quantities + has_subcycle;
      auto segment_value = [&](int s, int q) -> double {
          switch(q) {case 0: return domainAssign[s].work; case 1: return domainAssign[s].load; case 2: return domainAssign[s].load_activegas; case 3: return domainAssign[s].load_gas;}
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
          if(has_subcycle && q == base_quantities) {return domainAssign[s].work_subcycle;}
#endif
#if (DOMAIN_TIMEBINS == 1)
          return ((q - 4) % 2 == 0) ? domainAssign[s].bin_GravCost[(q - 4) / 2] : domainAssign[s].bin_HydroCost[(q - 4) / 2];
#else
          return 0;
#endif
      };
      auto task_value = [&](int t, int q) -> double {
          switch(q) {case 0: return tasklist[t].work; case 1: return tasklist[t].load; case 2: return tasklist[t].load_activegas; case 3: return tasklist[t].load_gas;}
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
          if(has_subcycle && q == base_quantities) {return tasklist[t].work_subcycle;}
#endif
#if (DOMAIN_TIMEBINS == 1)
          return ((q - 4) % 2 == 0) ? tasklist[t].bin_GravCost[(q - 4) / 2] : tasklist[t].bin_HydroCost[(q - 4) / 2];
#else
          return 0;
#endif
      };
      /* Optional flat contiguous [n_segments x n_quantities] and [NTask x n_quantities] views
       * eliminate switch dispatch and struct-stride misses inside the swap loop (bit-exact with
       * segment_value/task_value; falls back locally to struct-backed scoring on std::bad_alloc so
       * allocation pressure never terminates a rank). */
      std::vector<double> seg_q;
      std::vector<double> task_q;
      bool use_flat_q = true;
      try
      {
          seg_q.resize((size_t) n_segments * (size_t) n_quantities);
          task_q.resize((size_t) NTask * (size_t) n_quantities);
      }
      catch(const std::bad_alloc &)
      {
          use_flat_q = false;
          std::vector<double>().swap(seg_q);
          std::vector<double>().swap(task_q);
      }
      if(use_flat_q)
      {
          for(int s = 0; s < n_segments; s++)
          {
              double *sq = &seg_q[(size_t) s * (size_t) n_quantities];
              for(int q = 0; q < n_quantities; q++) {sq[q] = segment_value(s, q);}
          }
          for(int t = 0; t < NTask; t++)
          {
              double *tq = &task_q[(size_t) t * (size_t) n_quantities];
              for(int q = 0; q < n_quantities; q++) {tq[q] = task_value(t, q);}
          }
      }

      std::vector<double> quantity_total(n_quantities), quantity_floor(n_quantities, 1.0 / NTask);
      quantity_total[0] = tot_work; quantity_total[1] = tot_load; quantity_total[2] = tot_loadactivegas; quantity_total[3] = tot_loadgas;
#if (DOMAIN_TIMEBINS == 1)
      for(int k = 0; k < NumTimeBinsToBeBalanced; k++) {quantity_total[4 + 2 * k] = tot_binGravCost[k]; quantity_total[5 + 2 * k] = tot_binHydroCost[k];}
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
      if(has_subcycle) {quantity_total[base_quantities] = tot_worksubcycle;}
#endif
      for(int s = 0; s < n_segments; s++)
      {
          if(use_flat_q)
          {
              const double *sq = &seg_q[(size_t) s * (size_t) n_quantities];
              for(int q = 0; q < n_quantities; q++) {double f = sq[q] / (quantity_total[q] + 1.0e-30); if(f > quantity_floor[q]) {quantity_floor[q] = f;}}
          }
          else
          {
              for(int q = 0; q < n_quantities; q++) {double f = segment_value(s, q) / (quantity_total[q] + 1.0e-30); if(f > quantity_floor[q]) {quantity_floor[q] = f;}}
          }
      }

      /* Single-source-of-truth per-quantity normalized score used by both flat and struct-backed paths. */
      auto score_qty = [&](int q, double v, double &best) {
          if(quantity_floor[q] >= 1) {return;}
          const double score = (v / (quantity_total[q] + 1.0e-30) - quantity_floor[q]) / (1 - quantity_floor[q]);
          if(score > best) {best = score;}
      };
      /* largest score task t would carry if segment s_out were replaced by segment s_in (s_in < 0: as it stands) */
      auto share_after = [&](int t, int s_out, int s_in) -> double {
          double result = 0;
          if(use_flat_q)
          {
              const double *tq = &task_q[(size_t) t * (size_t) n_quantities];
              if(s_in >= 0)
              {
                  const double *so = &seg_q[(size_t) s_out * (size_t) n_quantities];
                  const double *si = &seg_q[(size_t) s_in  * (size_t) n_quantities];
                  for(int q = 0; q < n_quantities; q++) {score_qty(q, tq[q] + (si[q] - so[q]), result);}
              }
              else
              {
                  for(int q = 0; q < n_quantities; q++) {score_qty(q, tq[q], result);}
              }
          }
          else
          {
              for(int q = 0; q < n_quantities; q++)
              {
                  const double v = (s_in >= 0) ? task_value(t, q) + (segment_value(s_in, q) - segment_value(s_out, q)) : task_value(t, q);
                  score_qty(q, v, result);
              }
          }
          return result;
      };
      std::vector<double> task_share(NTask);
      for(int t = 0; t < NTask; t++) {task_share[t] = share_after(t, -1, -1);}
      /* Flat indexed binary max-heap of task scores (largest first, ties to lower task number):
         in-place O(log NTask) updates per swap with zero allocations and O(1) exact top-3 extraction. */
      auto score_better = [](const std::pair<double, int> &a, const std::pair<double, int> &b) -> bool {
          return (a.first != b.first) ? (a.first > b.first) : (a.second < b.second);
      };
      std::vector<std::pair<double, int>> score_heap((size_t)NTask);
      std::vector<int> score_pos((size_t)NTask);
      for(int t = 0; t < NTask; t++) {score_heap[(size_t)t] = std::make_pair(task_share[t], t); score_pos[(size_t)t] = t;}
      auto score_swap = [&](int i, int j) {
          std::pair<double, int> tmp = score_heap[(size_t)i];
          score_heap[(size_t)i] = score_heap[(size_t)j];
          score_heap[(size_t)j] = tmp;
          score_pos[(size_t)score_heap[(size_t)i].second] = i;
          score_pos[(size_t)score_heap[(size_t)j].second] = j;
      };
      auto score_sift_up = [&](int i) {
          while(i > 0) {
              int p = (i - 1) >> 1;
              if(!score_better(score_heap[(size_t)i], score_heap[(size_t)p])) {break;}
              score_swap(i, p);
              i = p;
          }
      };
      auto score_sift_down = [&](int i) {
          const int n = (int)score_heap.size();
          for(;;) {
              int l = (i << 1) + 1;
              if(l >= n) {break;}
              int best = (l + 1 < n && score_better(score_heap[(size_t)(l + 1)], score_heap[(size_t)l])) ? (l + 1) : l;
              if(!score_better(score_heap[(size_t)best], score_heap[(size_t)i])) {break;}
              score_swap(i, best);
              i = best;
          }
      };
      for(int i = (NTask >> 1) - 1; i >= 0; i--) {score_sift_down(i);}
      auto score_update = [&](int t, double val) {
          int idx = score_pos[(size_t)t];
          score_heap[(size_t)idx].first = val;
          score_sift_up(idx);
          score_sift_down(score_pos[(size_t)t]);
      };
      int top[3] = {-1, -1, -1};   /* the three tasks holding the largest scores, largest first */
      auto rank_top = [&]() {
          top[0] = top[1] = top[2] = -1;
          const int sz = (int)score_heap.size();
          if(sz < 1) {return;}
          top[0] = score_heap[0].second;
          if(sz < 2) {return;}
          const int i1 = (sz >= 3 && score_better(score_heap[2], score_heap[1])) ? 2 : 1;
          top[1] = score_heap[(size_t)i1].second;
          if(sz < 3) {return;}
          int best_idx = 3 - i1;
          const int c1 = (i1 << 1) + 1;
          const int c2 = c1 + 1;
          if(c1 < sz && score_better(score_heap[(size_t)c1], score_heap[(size_t)best_idx])) {best_idx = c1;}
          if(c2 < sz && score_better(score_heap[(size_t)c2], score_heap[(size_t)best_idx])) {best_idx = c2;}
          top[2] = score_heap[(size_t)best_idx].second;
      };
      rank_top();
      double current_imbalance = task_share[top[0]];
      const double stop_at = 1.0e-12;   /* no avoidable imbalance left, to round-off */
      long long stale_iters = 0;

      /* Exact-floor early exit for lightweight repartition: when every balanced quantity (including
       * DOMAIN_TIMEBINS bins) is already <= (total/NTask) * floor_stop_ratio, domain_keep_owners_baseline_bounds()
       * clamps bound[q] to the exact same floor regardless of further polish swaps. If keep-owners declines,
       * the caller re-runs full polish before installing the fresh split. */
      auto all_within_floor = [&]() -> bool {
          if(floor_stop_ratio <= 0.0) {return false;}
          const double inv_ntask = 1.0 / (double) NTask;
          for(int q = 0; q < n_quantities; q++)
          {
              const double tot = quantity_total[q];
              if(tot <= 0.0) {continue;}
              const double lim = (tot * inv_ntask) * floor_stop_ratio;
              if(use_flat_q) {
                  for(int tt = 0; tt < NTask; tt++) {
                      if(task_q[(size_t) tt * (size_t) n_quantities + (size_t) q] > lim) {return false;}
                  }
              } else {
                  for(int tt = 0; tt < NTask; tt++) {
                      if(task_value(tt, q) > lim) {return false;}
                  }
              }
          }
          return true;
      };
      bool floor_met = all_within_floor();
      if(floor_met) {g_domain_assign_stopped_early = 1;}

      for(long long iter = 0; !floor_met && iter < max_iterations && current_imbalance > stop_at && stale_iters < max_stale; iter++)
      {
          iterations_done = iter + 1;
          stale_iters++;
          /* pick s1 directly from top[0]'s segments, and s2 uniformly from all other segments */
          int t1 = top[0];
          int n1 = (t1 >= 0) ? task_nseg[t1] : 0;
          if(n1 <= 0) {break;}
          int s1 = task_segs[task_off[t1] + (int) (next_rand_u64() % (unsigned long long) n1)];
          int s2 = random_segment();
          int t2 = domainAssign[s2].task;
          if(t1 == t2) continue;

          double load1 = tasklist[t1].load + (domainAssign[s2].load - domainAssign[s1].load), gas1 = tasklist[t1].load_gas + (domainAssign[s2].load_gas - domainAssign[s1].load_gas);
          double load2 = tasklist[t2].load + (domainAssign[s1].load - domainAssign[s2].load), gas2 = tasklist[t2].load_gas + (domainAssign[s1].load_gas - domainAssign[s2].load_gas);
          if((load1 > max_load_per_task && load1 > tasklist[t1].load) || (gas1 > max_gasload_per_task && gas1 > tasklist[t1].load_gas) ||
             (load2 > max_load_per_task && load2 > tasklist[t2].load) || (gas2 > max_gasload_per_task && gas2 > tasklist[t2].load_gas)) {continue;}

          double share1 = share_after(t1, s1, s2), share2 = share_after(t2, s2, s1);
          double new_imbalance = (share1 > share2) ? share1 : share2;
          for(int m = 0; m < 3; m++) {if(top[m] >= 0 && top[m] != t1 && top[m] != t2) {if(task_share[top[m]] > new_imbalance) {new_imbalance = task_share[top[m]];} break;}}

          if(new_imbalance < current_imbalance)
          {
              tasklist[t1].work += domainAssign[s2].work - domainAssign[s1].work;
              tasklist[t1].load += domainAssign[s2].load - domainAssign[s1].load;
              tasklist[t1].load_activegas += domainAssign[s2].load_activegas - domainAssign[s1].load_activegas;
              tasklist[t1].load_gas += domainAssign[s2].load_gas - domainAssign[s1].load_gas;
              tasklist[t2].work += domainAssign[s1].work - domainAssign[s2].work;
              tasklist[t2].load += domainAssign[s1].load - domainAssign[s2].load;
              tasklist[t2].load_activegas += domainAssign[s1].load_activegas - domainAssign[s2].load_activegas;
              tasklist[t2].load_gas += domainAssign[s1].load_gas - domainAssign[s2].load_gas;
#if (DOMAIN_TIMEBINS == 1)
              for(int k = 0; k < NumTimeBinsToBeBalanced; k++) {
                  tasklist[t1].bin_GravCost[k] += domainAssign[s2].bin_GravCost[k] - domainAssign[s1].bin_GravCost[k];
                  tasklist[t1].bin_HydroCost[k] += domainAssign[s2].bin_HydroCost[k] - domainAssign[s1].bin_HydroCost[k];
                  tasklist[t2].bin_GravCost[k] += domainAssign[s1].bin_GravCost[k] - domainAssign[s2].bin_GravCost[k];
                  tasklist[t2].bin_HydroCost[k] += domainAssign[s1].bin_HydroCost[k] - domainAssign[s2].bin_HydroCost[k];
              }
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
              tasklist[t1].work_subcycle += domainAssign[s2].work_subcycle - domainAssign[s1].work_subcycle;
              tasklist[t2].work_subcycle += domainAssign[s1].work_subcycle - domainAssign[s2].work_subcycle;
#endif
              if(use_flat_q)
              {
                  /* Keep flat task_q cache synchronized with tasklist[] above (same quantity ordering as segment_value/task_value). */
                  double *tq1 = &task_q[(size_t) t1 * (size_t) n_quantities];
                  double *tq2 = &task_q[(size_t) t2 * (size_t) n_quantities];
                  const double *sq1 = &seg_q[(size_t) s1 * (size_t) n_quantities];
                  const double *sq2 = &seg_q[(size_t) s2 * (size_t) n_quantities];
                  for(int q = 0; q < n_quantities; q++)
                  {
                      tq1[q] += sq2[q] - sq1[q];
                      tq2[q] += sq1[q] - sq2[q];
                  }
              }
              int p1 = seg_pos[s1], p2 = seg_pos[s2];
              task_segs[task_off[t1] + p1] = s2; seg_pos[s2] = p1;
              task_segs[task_off[t2] + p2] = s1; seg_pos[s1] = p2;
              domainAssign[s1].task = t2;
              domainAssign[s2].task = t1;
              task_share[t1] = share_after(t1, -1, -1);
              task_share[t2] = share_after(t2, -1, -1);
              score_update(t1, task_share[t1]);
              score_update(t2, task_share[t2]);
              rank_top();
              current_imbalance = task_share[top[0]];
              nswaps_accepted++;
              stale_iters = 0;
              if(floor_stop_ratio > 0.0 && all_within_floor()) {floor_met = true; g_domain_assign_stopped_early = 1;}
          }
      }
      /* the objective is a transformed quantity, so report the largest raw share beside it, with that quantity's floor */
      double largest_share = 0, its_floor = 0;
      for(int tt = 0; tt < NTask; tt++)
          for(int q = 0; q < n_quantities; q++) {double f = task_value(tt, q) / (quantity_total[q] + 1.0e-30); if(f > largest_share) {largest_share = f; its_floor = quantity_floor[q];}}
      PRINT_STATUS(" ..domain iterative refinement: %d swaps accepted out of %lld attempts; largest avoidable imbalance left %g; largest share of a balanced quantity %g (its floor %g, even split %g)",
                   nswaps_accepted, iterations_done, current_imbalance, largest_share, its_floor, 1.0 / NTask);
      domain_assigned_objective = largest_share;
  }

  qsort(domainAssign, multipledomains * NTask, sizeof(struct domain_segments_data), domain_sort_task);

  for(n = 0; n < multipledomains * NTask; n++)
    {
      DomainStartList[n] = domainAssign[n].start;
      DomainEndList[n] = domainAssign[n].end;

      for(i = DomainStartList[n]; i <= DomainEndList[n]; i++) {DomainTask[i] = domainAssign[n].task;}
    }
  gpu_peano_walk_mark_domain_task_dirty();

  myfree(tasklist);

  myfree(domainAssign);
}


void domain_findSplit_load_balanced(int ncpu, int ndomain)
{
  int i, start, end;
  double load, loadavg, load_before, loadavg_before, fac_load, fac;
  for(i = 0, load = 0; i < ndomain; i++)
    {
      load += domainCount[i];
    }
  fac = 1;
  fac_load = fac / load;
  loadavg = 1.0 / ncpu;
  load_before = loadavg_before = 0;
  start = 0;
  for(i = 0; i < ncpu; i++)
    {
      load = 0;
      end = start;
      load += fac_load * domainCount[end];
      while((load + load_before < loadavg + loadavg_before) || (i == ncpu - 1 && end < ndomain - 1))
	{
	  if((ndomain - end) > (ncpu - i)) {end++;} else {break;}
	  load += fac_load * domainCount[end];
	}
      DomainStartList[i] = start;
      DomainEndList[i] = end;
      load_before += load;
      loadavg_before += loadavg;
      start = end + 1;
    }
}







/*! This function determines how many particles that are currently stored
 *  on the local CPU have to be moved off according to the domain
 *  decomposition.
 */
int domain_countToGo(size_t nlimit)
{
    int n, no, ret, retsum; size_t package;

    for(n = 0; n < NTask; n++)
    {
        toGo[n] = 0;
        toGoGas[n] = 0;
    }

    package = (sizeof(struct particle_data) + sizeof(struct gas_cell_data) + sizeof(peanokey));
    /* cannot pack even one particle into the exchange budget. Soft bad-stop: the
     * packing loop below no-ops (package>=nlimit => 0 iterations, toGo stays zero so the
     * Alltoalls move nothing and stay matched) and the caller's exchange-capacity poll
     * drains it. The caller's arena guard normally catches this first. */
    if(package >= nlimit) {endrun(90000017);}

    int parallel_done = 0;
    if(package < nlimit && domain_flagged_bytes_valid && domain_flagged_export_bytes < (uint64_t)(nlimit - package))
    {   /* everything flagged fits: count and flag on the device where it holds the destinations (integer counts, exact) */
#ifdef SUBFIND
        const int grnr = GrNr;
#else
        const int grnr = -1;
#endif
        parallel_done = gpu_domain_count_togo(NumPart, ThisTask, NTask, grnr, toGo, toGoGas);
    }
#ifdef _OPENMP
    if(!parallel_done && package < nlimit && domain_flagged_bytes_valid
       && domain_flagged_export_bytes < (uint64_t)(nlimit - package)
       && gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, NumPart))
    {
        const int nth = omp_get_max_threads();
        int *thr_counts = (int *) calloc(2 * (size_t) nth * (size_t) NTask, sizeof(int));
        int n_actual = 0;
        if(thr_counts != NULL)
        {
            #pragma omp parallel num_threads(nth)
            {
                #pragma omp single
                {n_actual = omp_get_num_threads();}
                const int tid = omp_get_thread_num();
                int *my_go = thr_counts + (size_t) tid * 2 * (size_t) NTask;
                int *my_go_gas = my_go + NTask;
                #pragma omp for schedule(static)
                for(int k = 0; k < NumPart; k++)
                {
#ifdef SUBFIND
                    if(GrNr >= 0 && P[k].GrNr != GrNr) {continue;}
#endif
                    if(P[k].Type & 32)
                    {
                        const int leaf = domain_particle_leaf_cached(k);
                        const int dst = DomainTask[leaf];
                        if(dst != ThisTask)
                        {
                            my_go[dst] += 1;
                            if((P[k].Type & 15) == 0) {my_go_gas[dst] += 1;}
                            P[k].Type |= 16;    /* flag this particle for export */
                        }
                    }
                }
            }
            for(int tid = 0; tid < n_actual; tid++)
            {
                const int *my_go = thr_counts + (size_t) tid * 2 * (size_t) NTask;
                const int *my_go_gas = my_go + NTask;
                for(int t = 0; t < NTask; t++)
                {
                    toGo[t] += my_go[t];
                    toGoGas[t] += my_go_gas[t];
                }
            }
            free(thr_counts);
            parallel_done = 1;
        }
    }
#endif
    if(!parallel_done)
    {
    for(n = 0; n < NumPart && package < nlimit; n++)
    {
#ifdef SUBFIND
        if(GrNr >= 0 && P[n].GrNr != GrNr) {continue;}
#endif
        if(P[n].Type & 32)
        {
            no = domain_particle_leaf_cached(n);

            if(DomainTask[no] != ThisTask)
            {
                toGo[DomainTask[no]] += 1;
                nlimit -= sizeof(struct particle_data) + sizeof(peanokey);
                
                if((P[n].Type & 15) == 0)
                {
                    toGoGas[DomainTask[no]] += 1;
                    nlimit -= sizeof(struct gas_cell_data);
                }
                P[n].Type |= 16;    /* flag this particle for export */
            }
        }
    }
    }

    MPI_Alltoall(toGo, 1, MPI_INT, toGet, 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Alltoall(toGoGas, 1, MPI_INT, toGetGas, 1, MPI_INT, MPI_COMM_WORLD);

    if(package >= nlimit) {ret = 1;} else {ret = 0;}
    MPI_Allreduce(&ret, &retsum, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

    if(retsum)
    {
        /* in this case, we are not guaranteed that the temporary state after the partial exchange will actually observe the particle limits on all
         processors... we need to test this explicitly and rework the exchange such that this is guaranteed. This is actually a rather non-trivial constraint. */
        
        MPI_Allgather(&NumPart, 1, MPI_INT, list_NumPart, 1, MPI_INT, MPI_COMM_WORLD);
        MPI_Allgather(&N_gas, 1, MPI_INT, list_N_gas, 1, MPI_INT, MPI_COMM_WORLD);
        /* Capacities are per-rank, so the question "can task ta receive this many?" has to be asked of
           ta's own capacity. Every other input to the overflow test below is already synchronized --
           the counts by Bcast from ta, the loads by the two gathers above -- so reading the LOCAL
           capacity instead would be the one term that differs between ranks, and it feeds both the
           iteration count of the Bcast loops and the outer convergence flag. */
        MPI_Allgather(&All.MaxPart, 1, MPI_INT, list_MaxPart, 1, MPI_INT, MPI_COMM_WORLD);
        MPI_Allgather(&All.MaxPartGas, 1, MPI_INT, list_MaxPartGas, 1, MPI_INT, MPI_COMM_WORLD);
        int flag, flagsum, ntoomany, ta, i, target;
        int count_togo, count_toget, count_togo_gas, count_toget_gas;

        /* Fast collective check: if NO rank exceeds MaxPartGas or MaxPart, skip the
         * 4*NTask sequential MPI_Bcast sweep completely (100% identical when no overflow exists). */
        {
            int loc_cnts[4] = {0, 0, 0, 0};
            for(i = 0; i < NTask; i++)
            {
                loc_cnts[0] += toGo[i];
                loc_cnts[1] += toGet[i];
                loc_cnts[2] += toGoGas[i];
                loc_cnts[3] += toGetGas[i];
            }
            int any_overflow = (list_N_gas[ThisTask] + loc_cnts[3] - loc_cnts[2] > list_MaxPartGas[ThisTask]
                                || list_NumPart[ThisTask] + loc_cnts[1] - loc_cnts[0] > list_MaxPart[ThisTask]) ? 1 : 0;
            int glob_overflow = 0;
            MPI_Allreduce(&any_overflow, &glob_overflow, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
            if(glob_overflow)
            {

        do
        {
            flagsum = 0;
            do
            {
                flag = 0;
                for(ta = 0; ta < NTask; ta++)
                {
                    if(ta == ThisTask)
                    {
                        count_togo = count_toget = 0;
                        count_togo_gas = count_toget_gas = 0;
                        for(i = 0; i < NTask; i++)
                        {
                            count_togo += toGo[i];
                            count_toget += toGet[i];
                            count_togo_gas += toGoGas[i];
                            count_toget_gas += toGetGas[i];
                        }
                    }
                    MPI_Bcast(&count_togo, 1, MPI_INT, ta, MPI_COMM_WORLD);
                    MPI_Bcast(&count_toget, 1, MPI_INT, ta, MPI_COMM_WORLD);
                    MPI_Bcast(&count_togo_gas, 1, MPI_INT, ta, MPI_COMM_WORLD);
                    MPI_Bcast(&count_toget_gas, 1, MPI_INT, ta, MPI_COMM_WORLD);
                    
                    int ifntoomany;
                    ntoomany = list_N_gas[ta] + count_toget_gas - count_togo_gas - list_MaxPartGas[ta];
                    ifntoomany = (ntoomany > 0);
                    if(ifntoomany)
                    {
                        if(ntoomany > 0 && ThisTask==0)
                        {
                            if(flagsum < 25) {PRINT_STATUS(" ..domain exchange must be modified - cannot receive %d gas elements on task=%d (iter=%d)", ntoomany, ta, flagsum+1);}
                            else {
                                printf(" ..domain exchange must be modified - cannot receive %d gas elements on task=%d (iter=%d)\n", ntoomany, ta, flagsum+1);
                                printf(" ..list_N_gas[ta=%d]=%d  count_toget_gas=%d count_togo_gas=%d MaxPartGas=%d NTask=%d flagsum=%d\n", ta, list_N_gas[ta], count_toget_gas, count_togo_gas,list_MaxPartGas[ta],NTask,flagsum); fflush(stdout);
                            }
                        }
                        flag = 1;
                        i = flagsum % NTask;
                        while(ifntoomany)
                        {
                            if(i == ThisTask)
                            {
                                if(toGoGas[ta] > 0)
                                    if(ntoomany > 0)
                                    {
                                        toGoGas[ta]--;
                                        count_toget_gas--;
                                        count_toget--;
                                        ntoomany--;
                                    }
                            }
                            
                            MPI_Bcast(&ntoomany, 1, MPI_INT, i, MPI_COMM_WORLD);
                            MPI_Bcast(&count_toget, 1, MPI_INT, i, MPI_COMM_WORLD);
                            MPI_Bcast(&count_toget_gas, 1, MPI_INT, i, MPI_COMM_WORLD);
                            i++;
                            if(i >= NTask) {i = 0;}
                            
                            ifntoomany = (ntoomany > 0);
                        }
                    }
                    
                    ntoomany = list_NumPart[ta] + count_toget - count_togo - list_MaxPart[ta];
                    ifntoomany = (ntoomany > 0);
                    if(ifntoomany) {
                        if(ntoomany > 0 && ThisTask==0) {
                            if(flagsum < 25) {PRINT_STATUS(" ..domain exchange must be modified - cannot receive %d elements on task=%d (iter=%d)", ntoomany, ta, flagsum+1);}
                            else {
                                printf(" ..domain exchange must be modified - cannot receive %d elements on task=%d (iter=%d)\n", ntoomany, ta, flagsum+1);
                                printf(" ..list_NumPart[ta=%d]=%d count_toget=%d count_togo=%d MaxPart=%d NTask=%d flagsum=%d \n", ta, list_NumPart[ta], count_toget, count_togo, list_MaxPart[ta], NTask, flagsum); fflush(stdout);
                            }
                        }
                    
                        flag = 1;
                        i = flagsum % NTask;
                        while(ntoomany)
                        {
                            if(i == ThisTask)
                            {
                                if(toGo[ta] > 0)
                                {
                                    toGo[ta]--;
                                    count_toget--;
                                    ntoomany--;
                                }
                            }
                            
                            MPI_Bcast(&ntoomany, 1, MPI_INT, i, MPI_COMM_WORLD);
                            MPI_Bcast(&count_toget, 1, MPI_INT, i, MPI_COMM_WORLD);
                            
                            i++;
                            if(i >= NTask) {i = 0;}
                        }
                    }
                }
                flagsum += flag;
                
                /* Symmetric: flagsum is driven only by MPI_Bcast/MPI_Allgather-
                 * synchronized counters, so it is identical on every rank and this
                 * branch fires on all ranks together. Soft bad-stop + an immediate
                 * all-rank poll (error-branch only, no normal-path cost) drains here
                 * instead of re-entering the inner do/while forever. */
                if(flagsum > 100) {if(ThisTask==0) {printf("Failed to converge in domain.c, flagsum=%d",flagsum); fflush(stdout);} endrun(90000018); gizmo_exit_bad_stop_if_requested("domain:countToGo_converge");}
                MPI_Alltoall(toGo, 1, MPI_INT, toGet, 1, MPI_INT, MPI_COMM_WORLD);
                MPI_Alltoall(toGoGas, 1, MPI_INT, toGetGas, 1, MPI_INT, MPI_COMM_WORLD);
            }
            while(flag);
            
            if(flagsum)
            {
                int *local_toGo, *local_toGoGas;
                local_toGo = (int *) mymalloc("          local_toGo", NTask * sizeof(int));
                local_toGoGas = (int *) mymalloc("          local_toGoGas", NTask * sizeof(int));
                
                for(n = 0; n < NTask; n++)
                {
                    local_toGo[n] = 0;
                    local_toGoGas[n] = 0;
                }
                
                for(n = 0; n < NumPart; n++)
                {
                    if(P[n].Type & 32)
                    {
                        P[n].Type &= (15 + 32);    /* clear 16 */
                        
                        no = domain_toptree_leaf(Key[n], topNodes);
                        target = DomainTask[no];
                        
                        if((P[n].Type & 15) == 0)
                        {
                            if(local_toGoGas[target] < toGoGas[target] && local_toGo[target] < toGo[target])
                            {
                                local_toGo[target] += 1;
                                local_toGoGas[target] += 1;
                                P[n].Type |= 16;
                            }
                        }
                        else
                        {
                            if(local_toGo[target] < toGo[target])
                            {
                                local_toGo[target] += 1;
                                P[n].Type |= 16;
                            }
                        }
                    }
                }
                
                for(n = 0; n < NTask; n++)
                {
                    toGo[n] = local_toGo[n];
                    toGoGas[n] = local_toGoGas[n];
                }
                
                MPI_Alltoall(toGo, 1, MPI_INT, toGet, 1, MPI_INT, MPI_COMM_WORLD);
                MPI_Alltoall(toGoGas, 1, MPI_INT, toGetGas, 1, MPI_INT, MPI_COMM_WORLD);
                myfree(local_toGoGas);
                myfree(local_toGo);
            }
        }
        while(flagsum);
            }
        }

        if(domain_flagged_bytes_valid)
        {
            const uint64_t p_bytes = (uint64_t)(sizeof(struct particle_data) + sizeof(peanokey));
            const uint64_t g_bytes = (uint64_t) sizeof(struct gas_cell_data);
            uint64_t sent_bytes = 0;
            for(int t = 0; t < NTask; t++)
            {
                sent_bytes += (uint64_t) toGo[t] * p_bytes + (uint64_t) toGoGas[t] * g_bytes;
            }
            domain_flagged_export_bytes = (sent_bytes < domain_flagged_export_bytes)
                ? (domain_flagged_export_bytes - sent_bytes) : 0ULL;
        }
        return 1;
    }
    else
    {
        domain_flagged_export_bytes = 0;
        domain_flagged_bytes_valid = 0;
        return 0;
    }
}






/*! This function walks the global top tree in order to establish the
 *  number of leaves it has. These leaves are distributed to different
 *  processors.
 */
void domain_walktoptree(int no)
{
  int i;
  if(topNodes[no].Daughter == -1)
    {
      topNodes[no].Leaf = NTopleaves;
      NTopleaves++;
    }
  else
    {
      for(i = 0; i < 8; i++) {domain_walktoptree(topNodes[no].Daughter + i);}
    }
}


int domain_compare_key(const void *a, const void *b)
{
  if(((struct peano_hilbert_data *) a)->key < (((struct peano_hilbert_data *) b)->key)) {return -1;}
  if(((struct peano_hilbert_data *) a)->key > (((struct peano_hilbert_data *) b)->key)) {return +1;}
  return 0;
}


static long   g_domain_cost_suppressed = 0;         /* nodes where cost-refine was floor-suppressed this decomposition */
static double g_domain_cost_suppressed_maxratio = 0;
int domain_check_for_local_refine(int i, double countlimit, double costlimit)
{
  int j, p, sub, flag_count = 0, flag_cost = 0;

  if(topNodes[i].Parent >= 0)
    {
      if(topNodes[i].Count > 0.8 * topNodes[topNodes[i].Parent].Count) {flag_count = 1;}
      if(topNodes[i].Cost  > 0.8 * topNodes[topNodes[i].Parent].Cost)  {flag_cost  = 1;}
    }

  /* Count-driven refinement is guarded only on tiny problems (domain_tiny_rule_allows_split). Cost-driven
   * refinement is guarded: below DOMAIN_COST_REFINE_MIN_COUNT the node's cost is dominated by
   * indivisible per-particle work that further splitting cannot redistribute. Full particle cost
   * is still used unchanged for domain ASSIGNMENT (domain_sumCost) -- only the refinement DECISION
   * here is guarded. */
  int count_refine = ((topNodes[i].Count > countlimit) || flag_count) && domain_tiny_rule_allows_split(topNodes[i].Count);
  int cost_wants   = (topNodes[i].Cost > costlimit) || flag_cost;
  int cost_refine  = (topNodes[i].Count > DOMAIN_COST_REFINE_MIN_COUNT) && cost_wants;
  if(cost_wants && !cost_refine && !count_refine)
    {
      g_domain_cost_suppressed++;
      double r = (costlimit > 0) ? topNodes[i].Cost / costlimit : 0.0;
      if(r > g_domain_cost_suppressed_maxratio) {g_domain_cost_suppressed_maxratio = r;}
    }

  if((count_refine || cost_refine) && topNodes[i].Size >= 8)
    {
      if(topNodes[i].Size >= 8)
	{
	  if((NTopnodes + 8) <= MaxTopNodes)
	    {
	      topNodes[i].Daughter = NTopnodes;

	      for(j = 0; j < 8; j++)
		{
		  sub = topNodes[i].Daughter + j;
		  topNodes[sub].Daughter = -1;
		  topNodes[sub].Parent = i;
		  topNodes[sub].Size = (topNodes[i].Size >> 3);
		  topNodes[sub].StartKey = topNodes[i].StartKey + j * topNodes[sub].Size;
		  topNodes[sub].PIndex = topNodes[i].PIndex;
		  topNodes[sub].Count = 0;
		  topNodes[sub].Cost = 0;

		}

	      NTopnodes += 8;

	      sub = topNodes[i].Daughter;

	      for(p = topNodes[i].PIndex, j = 0; p < topNodes[i].PIndex + topNodes[i].Count; p++)
		{
		  if(j < 7)
		    while(mp[p].key >= topNodes[sub + 1].StartKey)
		      {
			j++;
			sub++;
			topNodes[sub].PIndex = p;
			if(j >= 7) {break;}
		      }

		  topNodes[sub].Cost += particle_total_cost[mp[p].index];
		  topNodes[sub].Count++;
		}

	      for(j = 0; j < 8; j++)
		{
		  sub = topNodes[i].Daughter + j;

		  if(domain_check_for_local_refine(sub, countlimit, costlimit)) {return 1;}
		}
	    }
	  else
	    {return 1;}
	}
    }

  return 0;
}


int domain_recursively_combine_topTree(int start, int ncpu)
{
  int i, nleft, nright, errflag = 0;
  int recvTask, ntopnodes_import;
  int domainkey_top_left, domainkey_top_right;
  struct local_topnode_data *topNodes_import = 0, *topNodes_temp;

  nleft = ncpu / 2;
  nright = ncpu - nleft;

  if(ncpu > 2)
    {
      errflag += domain_recursively_combine_topTree(start, nleft);
      errflag += domain_recursively_combine_topTree(start + nleft, nright);
    }

  if(ncpu >= 2)
    {
      domainkey_top_left = start;
      domainkey_top_right = start + nleft;
      /* Symmetric (start/ncpu identical on every rank); impossible under correct
       * logic (nleft=ncpu/2>=1 when ncpu>=2). Soft bad-stop + status-return BEFORE
       * the guarded Sendrecv: all ranks return together (no deadlock) and errflag
       * propagates to the MPI_Allreduce(&errflag,&errsum) -> TopNodeAllocFactor retry. */
      if(domainkey_top_left == domainkey_top_right) {endrun(90000019); return errflag + 1;}

      if(ThisTask == domainkey_top_left || ThisTask == domainkey_top_right)
	{
	  if(ThisTask == domainkey_top_left)
	    {recvTask = domainkey_top_right;}
	  else
	    {recvTask = domainkey_top_left;}

	  /* inform each other about the length of the trees */
	  MPI_Sendrecv(&NTopnodes, 1, MPI_INT, recvTask, TAG_GRAV_A,
		       &ntopnodes_import, 1, MPI_INT, recvTask, TAG_GRAV_A, MPI_COMM_WORLD,
		       MPI_STATUS_IGNORE);


	  topNodes_import = (struct local_topnode_data *) mymalloc("topNodes_import",
						   IMAX(ntopnodes_import, NTopnodes) * sizeof(struct local_topnode_data));

	  /* exchange the trees */
	  MPI_Sendrecv(topNodes,
		       NTopnodes * sizeof(struct local_topnode_data), MPI_BYTE,
		       recvTask, TAG_GRAV_B,
		       topNodes_import,
		       ntopnodes_import * sizeof(struct local_topnode_data), MPI_BYTE,
		       recvTask, TAG_GRAV_B, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	}

      if(ThisTask == domainkey_top_left)
	{
	  for(recvTask = domainkey_top_left + 1; recvTask < domainkey_top_left + nleft; recvTask++)
	    {
	      MPI_Send(&ntopnodes_import, 1, MPI_INT, recvTask, TAG_GRAV_A, MPI_COMM_WORLD);
	      MPI_Send(topNodes_import,
		       ntopnodes_import * sizeof(struct local_topnode_data), MPI_BYTE,
		       recvTask, TAG_GRAV_B, MPI_COMM_WORLD);
	    }
	}

      if(ThisTask == domainkey_top_right)
	{
	  for(recvTask = domainkey_top_right + 1; recvTask < domainkey_top_right + nright; recvTask++)
	    {
	      MPI_Send(&ntopnodes_import, 1, MPI_INT, recvTask, TAG_GRAV_A, MPI_COMM_WORLD);
	      MPI_Send(topNodes_import,
		       ntopnodes_import * sizeof(struct local_topnode_data), MPI_BYTE,
		       recvTask, TAG_GRAV_B, MPI_COMM_WORLD);
	    }
	}

      if(ThisTask > domainkey_top_left && ThisTask < domainkey_top_left + nleft)
	{
	  MPI_Recv(&ntopnodes_import, 1, MPI_INT, domainkey_top_left, TAG_GRAV_A, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

	  topNodes_import =
	    (struct local_topnode_data *) mymalloc("topNodes_import",
						   IMAX(ntopnodes_import,
							NTopnodes) * sizeof(struct local_topnode_data));

	  MPI_Recv(topNodes_import,
		   ntopnodes_import * sizeof(struct local_topnode_data), MPI_BYTE,
		   domainkey_top_left, TAG_GRAV_B, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

	}


      if(ThisTask > domainkey_top_right && ThisTask < domainkey_top_right + nright)
	{
	  MPI_Recv(&ntopnodes_import, 1, MPI_INT, domainkey_top_right, TAG_GRAV_A, MPI_COMM_WORLD,
		   MPI_STATUS_IGNORE);

	  topNodes_import =
	    (struct local_topnode_data *) mymalloc("topNodes_import",
						   IMAX(ntopnodes_import,
							NTopnodes) * sizeof(struct local_topnode_data));

	  MPI_Recv(topNodes_import,
		   ntopnodes_import * sizeof(struct local_topnode_data), MPI_BYTE,
		   domainkey_top_right, TAG_GRAV_B, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	}

      if(ThisTask >= domainkey_top_left && ThisTask < domainkey_top_left + nleft)
	{
	  /* swap the two trees so that result will be equal on all cpus */

	  topNodes_temp =
	    (struct local_topnode_data *) mymalloc("topNodes_temp",
						   NTopnodes * sizeof(struct local_topnode_data));
	  memcpy(topNodes_temp, topNodes, NTopnodes * sizeof(struct local_topnode_data));
	  memcpy(topNodes, topNodes_import, ntopnodes_import * sizeof(struct local_topnode_data));
	  memcpy(topNodes_import, topNodes_temp, NTopnodes * sizeof(struct local_topnode_data));
	  myfree(topNodes_temp);
	  i = NTopnodes;
	  NTopnodes = ntopnodes_import;
	  ntopnodes_import = i;
	}

      if(ThisTask >= start && ThisTask < start + ncpu)
	{
	  if(errflag == 0)
	    {
	      if((NTopnodes + ntopnodes_import) <= MaxTopNodes)
		{
		  errflag += domain_insertnode(topNodes, topNodes_import, 0, 0);
		}
	      else
		{
		  errflag += 1;
		}
	    }

	  myfree(topNodes_import);
	}
    }

  return errflag;
}


#ifdef ALT_QSORT
#define KEY_TYPE struct peano_hilbert_data
#define KEY_BASE_TYPE peanokey
#define KEY_GETVAL(pk) ((pk)->key)
#define KEY_COPY(pk1,pk2)       \
  {                               \
    (pk2)->key = (pk1)->key;      \
    (pk2)->index = (pk1)->index;  \
  }
#define QSORT qsort_domain
#include "system/myqsort.h"
#endif

/*! This function constructs the global top-level tree node that is used
 *  for the domain decomposition. This is done by considering the string of
 *  Peano-Hilbert keys for all particles, which is recursively chopped off
 *  in pieces of eight segments until each segment holds at most a certain
 *  number of particles.
 */
int domain_determineTopTree(void)
{
  int i, count, j, sub, ngrp;
  int recvTask, sendTask, ntopnodes_import, errflag, errsum;
  struct local_topnode_data *topNodes_import, *topNodes_temp;
  double costlimit, countlimit;
  MPI_Status status;
  int multipledomains = All.DomainSegmentsPerRank;

  mp = (struct peano_hilbert_data *) mymalloc("mp", sizeof(struct peano_hilbert_data) * NumPart);

  /* Compute Peano-Hilbert keys for all particles */
#ifdef SUBFIND
  /* With SUBFIND, some particles may be skipped, so compute keys in parallel then compact */
  if(!gpu_domain_peano_keys(Key, NumPart))
    {
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static)
  #endif
      for(i = 0; i < NumPart; i++)
        {
          Key[i] = domain_peano_key(i);
        }
    }
  for(i = 0, count = 0; i < NumPart; i++)
    {
      if(dp_skip(i)) {continue;}
      mp[count].key = Key[i];
      mp[count].index = i;
      count++;
    }
#else
  /* Without SUBFIND, count == i always, so the loop is embarrassingly parallel */
  const int keys_on_device = gpu_domain_peano_keys(Key, NumPart);   /* from the positions where they live */
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static)
  #endif
  for(i = 0; i < NumPart; i++)
    {
      mp[i].key = keys_on_device ? Key[i] : (Key[i] = domain_peano_key(i));
      mp[i].index = i;
    }
  count = NumPart;
#endif

#ifdef SUBFIND
  if(GrNr >= 0 && count != NumPartGroup)
    endrun(1222);   /* SUBFIND group-count invariant; soft stop drains at the caller's poll after domain_Decomposition (continuation here is bounded: mysort_domain uses count<=NumPart) */
#endif

  mysort_domain(mp, count, sizeof(struct peano_hilbert_data));

  NTopnodes = 1;
  topNodes[0].Daughter = -1;
  topNodes[0].Parent = -1;
  topNodes[0].Size = PEANOCELLS;
  topNodes[0].StartKey = 0;
  topNodes[0].PIndex = 0;
  topNodes[0].Count = count;
  topNodes[0].Cost = gravcost;

  /* Refine the top tree until no leaf holds more than this share of the particles or of the cost.
   * Expressed per domain segment, because the segments are what the leaves get distributed between.
   * The floor is a feasibility bound for a rank holding few segments, which would otherwise have
   * almost nothing to balance with; it is lowered (never below one leaf per rank) where the rank
   * count alone would take the total request past DOMAIN_MAX_REQUESTED_TOPLEAVES. */
  double leaves_per_rank = domain_toptree_refinement_scale() * (double) multipledomains;
  const double min_leaves_per_rank = domain_min_toptree_leaves_per_rank();
  if(leaves_per_rank < min_leaves_per_rank) {leaves_per_rank = min_leaves_per_rank;}
  const double target_top_leaves = leaves_per_rank * (double) NTask;
  costlimit = totgravcost / target_top_leaves;
  countlimit = totpartcount / target_top_leaves;
  const int tiny_rule = (countlimit < DOMAIN_TINY_COUNT_LIMIT)
                        && ((double) totpartcount > (double) DOMAIN_TINY_COUNT_LIMIT * (double) multipledomains * (double) NTask);
  g_domain_tiny_split_min = tiny_rule ? DOMAIN_TINY_MIN_SPLIT_COUNT : 0;

  g_domain_cost_suppressed = 0; g_domain_cost_suppressed_maxratio = 0;
  errflag = domain_check_for_local_refine(0, countlimit, costlimit);
  /* Compact aggregate report when the indivisible-cost floor suppressed cost-driven refinement,
   * so the guard's effect is visible without per-node spam. */
  if(ThisTask == 0 && g_domain_cost_suppressed > 0)
    PRINT_STATUS(" ..top-tree: suppressed cost refinement in %ld low-count node(s) (min_count=%d, max Cost/costlimit=%.1f); tiny-problem split minimum=%lld",
                 g_domain_cost_suppressed, DOMAIN_COST_REFINE_MIN_COUNT, g_domain_cost_suppressed_maxratio, g_domain_tiny_split_min);

  myfree(mp);

  /* errsum COUNTS FAILING RANKS -- it is a tally, never a status code.  Handing it back
   * directly leaves a two-rank capacity failure indistinguishable from a refinement one. */
  MPI_Allreduce(&errflag, &errsum, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if(errsum)
    {
      if(ThisTask == 0) printf("We are out of Topnodes. We'll try to repeat with a higher value than All.TopNodeAllocFactor=%g\n", All.TopNodeAllocFactor);
      return errsum;
    }


  /* we now need to exchange tree parts and combine them as needed */

  if(NTask == (1 << PTask))	/* the following algoritm only works for power of 2 */
    {
      for(ngrp = 1, errflag = 0; ngrp < (1 << PTask); ngrp <<= 1)
	{
	  sendTask = ThisTask;
	  recvTask = ThisTask ^ ngrp;

	  if(recvTask < NTask)
	    {
	      /* inform each other about the length of the trees */
	      MPI_Sendrecv(&NTopnodes, 1, MPI_INT, recvTask, TAG_GRAV_A,
			   &ntopnodes_import, 1, MPI_INT, recvTask, TAG_GRAV_A, MPI_COMM_WORLD, &status);


	      topNodes_import =
		(struct local_topnode_data *) mymalloc("topNodes_import",
						       IMAX(ntopnodes_import,
							    NTopnodes) * sizeof(struct local_topnode_data));

	      /* exchange the trees */
	      MPI_Sendrecv(topNodes,
			   NTopnodes * sizeof(struct local_topnode_data), MPI_BYTE,
			   recvTask, TAG_GRAV_B,
			   topNodes_import,
			   ntopnodes_import * sizeof(struct local_topnode_data), MPI_BYTE,
			   recvTask, TAG_GRAV_B, MPI_COMM_WORLD, &status);

	      if(sendTask > recvTask)	/* swap the two trees so that result will be equal on all cpus */
		{
		  topNodes_temp =
		    (struct local_topnode_data *) mymalloc("topNodes_temp",
							   NTopnodes * sizeof(struct local_topnode_data));
		  memcpy(topNodes_temp, topNodes, NTopnodes * sizeof(struct local_topnode_data));
		  memcpy(topNodes, topNodes_import, ntopnodes_import * sizeof(struct local_topnode_data));
		  memcpy(topNodes_import, topNodes_temp, NTopnodes * sizeof(struct local_topnode_data));
		  myfree(topNodes_temp);
		  i = NTopnodes;
		  NTopnodes = ntopnodes_import;
		  ntopnodes_import = i;
		}


	      if(errflag == 0)
		{
		  if((NTopnodes + ntopnodes_import) <= MaxTopNodes)
		    {
		      errflag += domain_insertnode(topNodes, topNodes_import, 0, 0);
		    }
		  else
		    {
		      errflag = 1;
		    }
		}

	      myfree(topNodes_import);
	    }
	}
    }
  else
    {
      errflag = domain_recursively_combine_topTree(0, NTask);
    }

  MPI_Allreduce(&errflag, &errsum, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

  if(errsum) {if(ThisTask == 0) printf("Can't combine trees due to lack of storage. Will try again.\n"); return errsum;}

  /* now let's see whether we should still append more nodes, based on the estimated cumulative cost/count in each cell */

  PRINT_STATUS(" ..NTopNodes before=%d", NTopnodes);
    
  for(i = 0, errflag = 0; i < NTopnodes; i++)
    {
      if(topNodes[i].Daughter < 0)
	if(((topNodes[i].Count > countlimit) || (topNodes[i].Cost > costlimit)) && domain_tiny_rule_allows_split(topNodes[i].Count))	/* ok, let's add nodes if we can */
	  if(topNodes[i].Size > 1)
	    {
	      if((NTopnodes + 8) <= MaxTopNodes)
		{
		  topNodes[i].Daughter = NTopnodes;

		  for(j = 0; j < 8; j++)
		    {
		      sub = topNodes[i].Daughter + j;
		      topNodes[sub].Size = (topNodes[i].Size >> 3);
		      topNodes[sub].Count = topNodes[i].Count / 8;
		      topNodes[sub].Cost = topNodes[i].Cost / 8;
		      topNodes[sub].Daughter = -1;
		      topNodes[sub].Parent = i;
		      topNodes[sub].StartKey = topNodes[i].StartKey + j * topNodes[sub].Size;
		    }

		  NTopnodes += 8;
		}
	      else
		{
		  errflag = 1;
		  break;
		}
	    }
    }

  MPI_Allreduce(&errflag, &errsum, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if(errsum) {return errsum;}

  PRINT_STATUS(" ..NTopnodes after=%d", NTopnodes);
  /* count toplevel leaves */
  domain_sumCost();

  PRINT_STATUS(" ..top-tree leaves: %d achieved against %.0f the refinement limit asked for", NTopleaves, target_top_leaves);
  /* A top tree with fewer leaves than there are domain segments cannot be assigned at all.  The
   * refinement scale is held at one or above so this is not normally reachable; if a distribution
   * still lands short, say which knob moves it rather than leaving the caller to infer it from the
   * top-node retry that follows. */
  if(NTopleaves < multipledomains * NTask)
    {
      if(ThisTask == 0)
        {
          printf("The top tree refined to %d leaves, fewer than the %d domain segments to assign them to.\n", NTopleaves, multipledomains * NTask);
          printf("Raise DOMAIN_TOPTREE_REFINEMENT_SCALE (currently %g) or lower DOMAIN_SEGMENTS_SCALE (currently %g).\n",
                 (double) DOMAIN_TOPTREE_REFINEMENT_SCALE, (double) DOMAIN_SEGMENTS_SCALE);
          fflush(stdout);
        }
      endrun(90000021); return 1;
    }

  return 0;
}



/* Persistent grow-only host scratch for domain_sumCost() per-thread histograms,
 * avoiding hundreds of MB of per-call calloc/free page-fault storms and TLB shootdowns
 * at large NTopleaves. Released cleanly before exit via domain_sumcost_release(). */
static float *g_sumcost_flt = NULL;
static size_t g_sumcost_flt_cap = 0;
static int   *g_sumcost_int = NULL;
static size_t g_sumcost_int_cap = 0;
static std::vector<unsigned char> g_sumcost_leaf_touched;
static std::vector<int> g_sumcost_leaf_to_dense;
static std::vector<int> g_sumcost_dense_to_leaf;
static constexpr size_t GIZMO_SUMCOST_RETAIN_CAP_BYTES = 192ULL * 1024ULL * 1024ULL;

static void domain_trim_sumcost_retained(int allow_leaf_free)
{
    size_t kept = g_sumcost_flt_cap * sizeof(float) + g_sumcost_int_cap * sizeof(int);
#if (DOMAIN_TIMEBINS == 1)
    kept += g_bin_cost_cap * sizeof(float);
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    kept += g_subcycle_cost_cap * sizeof(float);
#endif
    kept += g_domain_particle_leaf_cap * sizeof(int) + g_local_leaf_counts_cap * sizeof(int);
    if(kept <= GIZMO_SUMCOST_RETAIN_CAP_BYTES) {return;}
    if(g_sumcost_flt_cap * sizeof(float) + g_sumcost_int_cap * sizeof(int) > GIZMO_SUMCOST_RETAIN_CAP_BYTES / 2)
    {
        free(g_sumcost_flt); g_sumcost_flt = NULL; g_sumcost_flt_cap = 0;
        free(g_sumcost_int); g_sumcost_int = NULL; g_sumcost_int_cap = 0;
    }
#if (DOMAIN_TIMEBINS == 1)
    if(!domainBinGravCost && g_bin_cost_buf)
    {
        free(g_bin_cost_buf); g_bin_cost_buf = NULL; g_bin_cost_cap = 0;
    }
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    if(!domainWorkSubcycle && g_subcycle_cost_buf)
    {
        free(g_subcycle_cost_buf); g_subcycle_cost_buf = NULL; g_subcycle_cost_cap = 0;
    }
#endif
    if(allow_leaf_free && !g_domain_particle_leaf_valid && g_domain_particle_leaf)
    {
        free(g_domain_particle_leaf); g_domain_particle_leaf = NULL;
        g_domain_particle_leaf_cap = 0; g_domain_particle_leaf_n = 0;
    }
    if(allow_leaf_free && !g_local_leaf_counts_valid && g_local_leaf_counts)
    {
        free(g_local_leaf_counts); g_local_leaf_counts = NULL;
        g_local_leaf_counts_cap = 0; g_local_leaf_counts_n = 0;
    }
}

void domain_sumcost_release(void)
{
    free(g_sumcost_flt); g_sumcost_flt = NULL; g_sumcost_flt_cap = 0;
    free(g_sumcost_int); g_sumcost_int = NULL; g_sumcost_int_cap = 0;
    std::vector<unsigned char>().swap(g_sumcost_leaf_touched);
    std::vector<int>().swap(g_sumcost_leaf_to_dense);
    std::vector<int>().swap(g_sumcost_dense_to_leaf);
#if (DOMAIN_TIMEBINS == 1)
    free(g_bin_cost_buf); g_bin_cost_buf = NULL; g_bin_cost_cap = 0;
    domainBinGravCost = NULL; domainBinHydroCost = NULL;
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    free(g_subcycle_cost_buf); g_subcycle_cost_buf = NULL; g_subcycle_cost_cap = 0;
    domainWorkSubcycle = NULL;
#endif
    free(g_domain_particle_leaf); g_domain_particle_leaf = NULL;
    g_domain_particle_leaf_cap = 0; g_domain_particle_leaf_n = 0; g_domain_particle_leaf_valid = 0;
    free(g_local_leaf_counts); g_local_leaf_counts = NULL;
    g_local_leaf_counts_cap = 0; g_local_leaf_counts_n = 0; g_local_leaf_counts_valid = 0;
}

void domain_sumCost(void)
{
  domain_sumCost_ex(0);
}

void domain_sumCost_ex(int skip_walk_toptree)
{
  int i, n;
  if(!skip_walk_toptree || NTopleaves <= 0)
  {
      NTopleaves = 0;
      domain_walktoptree(0);
  }

  const size_t ntl = (size_t)(NTopleaves > 0 ? NTopleaves : 1);
#if !(DOMAIN_TIMEBINS == 1) && defined(TRANSPORT_SUBCYCLE_CELL_LEVELS)
  const int fuse_subcycle_allreduce = (NTopleaves <= INT_MAX / 3) ? 1 : 0;
#else
  const int fuse_subcycle_allreduce = 0;
#endif
  float *local_work_pair  = (float *) mymalloc("local_work_pair",  (fuse_subcycle_allreduce ? 3 : 2) * ntl * sizeof(float));
  int   *local_count_pair = (int *)   mymalloc("local_count_pair", 2 * ntl * sizeof(int));
  float *local_domainWork    = local_work_pair;
  float *local_domainWorkGas = local_work_pair + ntl;
  int   *local_domainCount    = local_count_pair;
  int   *local_domainCountGas = local_count_pair + ntl;

  /* Prepare per-particle cached leaf array (grow-only, freed in domain_sumcost_release()). */
  g_domain_particle_leaf_valid = 0;
  g_local_leaf_counts_valid = 0;
  if(NumPart > 0)
  {
      if((size_t) NumPart > g_domain_particle_leaf_cap)
      {
          int *nl = (int *) realloc(g_domain_particle_leaf, (size_t) NumPart * sizeof(int));
          if(nl) {g_domain_particle_leaf = nl; g_domain_particle_leaf_cap = (size_t) NumPart;}
          else   {free(g_domain_particle_leaf); g_domain_particle_leaf = NULL; g_domain_particle_leaf_cap = 0;}
      }
  }
  int *pleaf_out = (NumPart > 0 && g_domain_particle_leaf && (size_t) NumPart <= g_domain_particle_leaf_cap) ? g_domain_particle_leaf : NULL;

  int aux_alloc_ok = 1;
#if (DOMAIN_TIMEBINS == 1)
  /* Persistent contiguous per-timebin cost buffer [domainBinGravCost | domainBinHydroCost],
   * avoiding 20 MB/call calloc/free page-fault storms and enabling a single combined Allreduce. */
  const int ntb = NumTimeBinsToBeBalanced;
  const size_t bin_elems_alloc = (size_t)(ntb > 0 ? ntb : 1) * ntl;
  const size_t bin_need = 2 * bin_elems_alloc;
  if(bin_need > g_bin_cost_cap)
  {
      free(g_bin_cost_buf);
      g_bin_cost_buf = (float *) malloc(bin_need * sizeof(float));
      g_bin_cost_cap = g_bin_cost_buf ? bin_need : 0;
  }
  domainBinGravCost  = g_bin_cost_buf;
  domainBinHydroCost = g_bin_cost_buf ? (g_bin_cost_buf + bin_elems_alloc) : NULL;
  if(!g_bin_cost_buf) {aux_alloc_ok = 0;}
  int last_k_for_bin[TIMEBINS];
  domain_build_timebin_last_k(last_k_for_bin);
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
  if(ntl > g_subcycle_cost_cap)
  {
      free(g_subcycle_cost_buf);
      g_subcycle_cost_buf = (float *) malloc(ntl * sizeof(float));
      g_subcycle_cost_cap = g_subcycle_cost_buf ? ntl : 0;
  }
  domainWorkSubcycle = g_subcycle_cost_buf;
  if(!g_subcycle_cost_buf) {aux_alloc_ok = 0;}
#endif
  {
      int aux_alloc_all = 0;
      MPI_Allreduce(&aux_alloc_ok, &aux_alloc_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
      if(!aux_alloc_all)
      {
          if(!aux_alloc_ok)
          {
              fprintf(stderr, "domain_sumCost: rank %d failed to allocate auxiliary cost buffers (NTopleaves=%d)\n",
                      ThisTask, NTopleaves);
              fflush(stderr);
          }
          myfree(local_count_pair);
          myfree(local_work_pair);
          endrun(912340);
          gizmo_exit_bad_stop_if_requested("domain_sumCost:aux_alloc");
          return;
      }
  }

  PRINT_STATUS(" ..NTopleaves= %d  NTopnodes=%d (space for %d)", NTopleaves, NTopnodes, MaxTopNodes);

  /* Cost accumulation: each particle adds the work recorded since the last production decomposition
     (domain_compute_particle_costs). With DOMAIN_TIMEBINS=1, each particle accumulates its raw work
     into ONLY its finest matching listed bin last_k[bin] (O(1) writes instead of O(ntb) strided writes);
     after the single Allreduce, a fast O(ntb * NTopleaves) suffix sum propagates work to coarser bins,
     applies GravCostNormFactors/HydroCostNormFactors, and forms domainWork[]. */
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
  #define DOMAIN_SUMCOST_SUBCYCLE_PART(n, no, wk, wsub, add_to_wk) \
    if(SubcycleWorkNormFactor > 0.0) { \
        const float sw_ = (float)(SubcycleWorkNormFactor * domain_subcycle_work(n)); \
        if(sw_ > 0.0f) {if(add_to_wk) {wk[no] += sw_;} wsub[no] += sw_;} }
#else
  #define DOMAIN_SUMCOST_SUBCYCLE_PART(n, no, wk, wsub, add_to_wk)
#endif
#if defined(DOMAIN_TIMEBINS) && (DOMAIN_TIMEBINS == 1)
  #define DOMAIN_SUMCOST_PARTICLE_BODY(n, no, stride, wk, wkg, cnt, cntg) \
    { const double grav_work_ = domain_gravity_work(n), stellar_work_ = domain_stellar_work(n); \
      const int grav_bin_ = domain_work_bin(dp_min_grav_bin(n), dp_timebin(n)); \
      const int lg_ = domain_timebin_last_k_lookup(last_k_for_bin, grav_bin_, ntb); \
      if(lg_ >= 0 && grav_work_ > 0.0) {my_binGravCost[(size_t) lg_ * (size_t) (stride) + (size_t) (no)] += (float) grav_work_;} \
      if(stellar_work_ > 0.0) { \
          const int ls_ = domain_timebin_last_k_lookup(last_k_for_bin, domain_stellar_work_bin(n), ntb); \
          if(ls_ >= 0) {my_binGravCost[(size_t) ls_ * (size_t) (stride) + (size_t) (no)] += (float) stellar_work_;} } \
      if(dp_type(n) == 0) { \
          const int lh_ = domain_timebin_last_k_lookup(last_k_for_bin, domain_work_bin(dp_min_hydro_bin(n), dp_timebin(n)), ntb); \
          if(lh_ >= 0) {my_binHydroCost[(size_t) lh_ * (size_t) (stride) + (size_t) (no)] += (float) domain_hydro_bin_work(n);} \
          wkg[no] += particle_hydro_cost[n]; cntg[no] += 1; } \
      DOMAIN_SUMCOST_SUBCYCLE_PART(n, no, wk, my_workSubcycle, 0) \
      cnt[no] += 1; }
#else
  #define DOMAIN_SUMCOST_PARTICLE_BODY(n, no, stride, wk, wkg, cnt, cntg) \
    { wk[no] += particle_total_cost[n]; \
      DOMAIN_SUMCOST_SUBCYCLE_PART(n, no, wk, my_workSubcycle, 0) \
      cnt[no] += 1; \
      if(dp_type(n) == 0) {wkg[no] += particle_hydro_cost[n]; cntg[no] += 1;} }
#endif

  int parallel_ran = 0;
#ifdef _OPENMP
  const int nth = omp_get_max_threads();
  if(nth > 1 && NTopleaves > 0 && pleaf_out != NULL && gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, NumPart))
  {
    /* Compact touched-leaf per-thread histograms: each rank's particles only touch ~NTopleaves/NTask
     * leaves (e.g. ~600 out of 587,000 at 1,024 ranks). Retain scratch arrays across calls so clearing
     * leaf_touched is O(prev_k_touched) (~600 writes) instead of malloc + 587k memset every repartition,
     * and parallelize the touched-leaf compaction scan over NTopleaves with OpenMP. */
    std::vector<unsigned char> &leaf_touched = g_sumcost_leaf_touched;
    std::vector<int> &leaf_to_dense = g_sumcost_leaf_to_dense;
    std::vector<int> &dense_to_leaf = g_sumcost_dense_to_leaf;
    bool compact_ok = true;
    try {
      if(leaf_touched.size() != (size_t) NTopleaves) {
        leaf_touched.assign((size_t) NTopleaves, 0);
        leaf_to_dense.assign((size_t) NTopleaves, -1);
      } else {
        for(int l : dense_to_leaf) {
          if(l >= 0 && l < NTopleaves) {
            leaf_touched[(size_t) l] = 0;
            leaf_to_dense[(size_t) l] = -1;
          }
        }
      }
      dense_to_leaf.clear();
    } catch(const std::bad_alloc &) {
      compact_ok = false;
      std::vector<unsigned char>().swap(leaf_touched);
      std::vector<int>().swap(leaf_to_dense);
      std::vector<int>().swap(dense_to_leaf);
    }
    if(compact_ok)
    {
      #pragma omp parallel for schedule(static) num_threads(nth)
      for(int p = 0; p < NumPart; p++)
      {
#ifdef SUBFIND
        if(dp_skip(p)) {pleaf_out[p] = -1; continue;}
#endif
        const int leaf = domain_toptree_leaf(Key[p], topNodes);
        pleaf_out[p] = leaf;
        if(leaf >= 0 && leaf < NTopleaves) {__atomic_store_n(&leaf_touched[(size_t) leaf], (unsigned char) 1, __ATOMIC_RELAXED);}
      }
      int k_touched = 0;
      if(NTopleaves >= 32768)
      {
        std::vector<int> thr_cnt, thr_off;
        try {
          thr_cnt.assign((size_t) nth, 0);
          thr_off.assign((size_t) nth, 0);
        } catch(const std::bad_alloc &) {
          compact_ok = false;
        }
        if(compact_ok)
        {
          /* Single parallel region using actual team size omp_get_num_threads() for count,
           * single-threaded prefix sum + resize, and scatter so reduced OpenMP teams never
           * leave tail leaves unscanned. */
          #pragma omp parallel num_threads(nth)
          {
            const int n_act = omp_get_num_threads();
            const int tid = omp_get_thread_num();
            const int l0 = (int)(((long long) tid * NTopleaves) / n_act);
            const int l1 = (int)(((long long)(tid + 1) * NTopleaves) / n_act);
            int cnt = 0;
            for(int l = l0; l < l1; l++) {if(leaf_touched[(size_t) l]) {cnt++;}}
            if(tid < nth) {thr_cnt[(size_t) tid] = cnt;}
            #pragma omp barrier
            #pragma omp single
            {
              int tot = 0;
              const int nt_use = (n_act < nth) ? n_act : nth;
              for(int t = 0; t < nt_use; t++) {thr_off[(size_t) t] = tot; tot += thr_cnt[(size_t) t];}
              k_touched = tot;
              try {
                dense_to_leaf.resize((size_t) k_touched);
              } catch(const std::bad_alloc &) {
                compact_ok = false;
              }
            }
            if(compact_ok && tid < nth)
            {
              int d_idx = thr_off[(size_t) tid];
              for(int l = l0; l < l1; l++) {
                if(leaf_touched[(size_t) l]) {
                  leaf_to_dense[(size_t) l] = d_idx;
                  dense_to_leaf[(size_t) d_idx] = l;
                  d_idx++;
                }
              }
            }
          }
        }
      }
      else
      {
        for(int l = 0; l < NTopleaves; l++) {if(leaf_touched[(size_t) l]) {k_touched++;}}
        try {
          dense_to_leaf.resize((size_t) k_touched);
        } catch(const std::bad_alloc &) {
          compact_ok = false;
        }
        if(compact_ok)
        {
          int d_idx = 0;
          for(int l = 0; l < NTopleaves; l++)
          {
            if(leaf_touched[(size_t) l])
            {
              leaf_to_dense[(size_t) l] = d_idx;
              dense_to_leaf[(size_t) d_idx] = l;
              d_idx++;
            }
          }
        }
      }
      if(!compact_ok)
      {
        /* Discard all three retained vectors on any allocation failure so stale marks
         * in leaf_touched can never persist into a subsequent call. */
        std::vector<unsigned char>().swap(leaf_touched);
        std::vector<int>().swap(leaf_to_dense);
        std::vector<int>().swap(dense_to_leaf);
      }
      if(compact_ok)
      {
        const size_t k_stride = (size_t) (k_touched > 0 ? k_touched : 1);
#if (DOMAIN_TIMEBINS == 1)
        const size_t bin_elems_k = (size_t) ntb * k_stride;
        size_t flt_per_thr = 2 * k_stride + 2 * bin_elems_k;
#else
        size_t flt_per_thr = 2 * k_stride;
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
        const size_t sub_off = flt_per_thr;
        flt_per_thr += k_stride;
#endif
        const size_t int_per_thr = 2 * k_stride;
        const size_t want_flt = (size_t) nth * flt_per_thr;
        const size_t want_int = (size_t) nth * int_per_thr;
        const size_t want_bytes = want_flt * sizeof(float) + want_int * sizeof(int);

        float *flt_buf = NULL;
        int   *int_buf = NULL;
        int    transient = 0;
        if(want_flt <= g_sumcost_flt_cap && want_int <= g_sumcost_int_cap && g_sumcost_flt && g_sumcost_int)
        {
          flt_buf = g_sumcost_flt;
          int_buf = g_sumcost_int;
        }
        else
        {
          free(g_sumcost_flt); g_sumcost_flt = NULL; g_sumcost_flt_cap = 0;
          free(g_sumcost_int); g_sumcost_int = NULL; g_sumcost_int_cap = 0;
          if(want_bytes <= GIZMO_SUMCOST_RETAIN_CAP_BYTES)
          {
            flt_buf = (float *) malloc(want_flt * sizeof(float));
            int_buf = (int *)   malloc(want_int * sizeof(int));
            if(flt_buf && int_buf)
            {
              g_sumcost_flt = flt_buf; g_sumcost_flt_cap = want_flt;
              g_sumcost_int = int_buf; g_sumcost_int_cap = want_int;
            }
            else
            {
              free(flt_buf); free(int_buf);
              flt_buf = NULL; int_buf = NULL;
            }
          }
          else
          {
            flt_buf = (float *) malloc(want_flt * sizeof(float));
            int_buf = (int *)   malloc(want_int * sizeof(int));
            if(flt_buf && int_buf) {transient = 1;}
            else {free(flt_buf); free(int_buf); flt_buf = NULL; int_buf = NULL;}
          }
        }

        if(flt_buf && int_buf)
        {
          #pragma omp parallel num_threads(nth)
          {
            const int n_actual = omp_get_num_threads();
            const int tid = omp_get_thread_num();
            /* Parallel zero of dense rank output arrays + tiny L2-resident thread histograms. */
            #pragma omp for schedule(static) nowait
            for(int k_ = 0; k_ < NTopleaves; k_++)
            {
              local_domainWork[k_]     = 0.0f;
              local_domainWorkGas[k_]  = 0.0f;
              local_domainCount[k_]    = 0;
              local_domainCountGas[k_] = 0;
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
              domainWorkSubcycle[k_]   = 0.0f;
#endif
            }
#if (DOMAIN_TIMEBINS == 1)
            const size_t full_bin_elems = (size_t) ntb * (size_t) NTopleaves;
            #pragma omp for schedule(static) nowait
            for(size_t k_ = 0; k_ < full_bin_elems; k_++)
            {
              domainBinGravCost[k_]  = 0.0f;
              domainBinHydroCost[k_] = 0.0f;
            }
#endif
            float *my_flt = flt_buf + (size_t) tid * flt_per_thr;
            int   *my_int = int_buf + (size_t) tid * int_per_thr;
            memset(my_flt, 0, flt_per_thr * sizeof(float));
            memset(my_int, 0, int_per_thr * sizeof(int));

            float *my_domainWork    = my_flt;
            float *my_domainWorkGas = my_flt + k_stride;
            int   *my_domainCount    = my_int;
            int   *my_domainCountGas = my_int + k_stride;
#if (DOMAIN_TIMEBINS == 1)
            float *my_binGravCost  = my_flt + 2 * k_stride;
            float *my_binHydroCost = my_binGravCost + bin_elems_k;
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
            float *my_workSubcycle = my_flt + sub_off;
#endif

            #pragma omp for schedule(static)
            for(int p = 0; p < NumPart; p++)
            {
              const int leaf = pleaf_out[p];
              if(leaf < 0 || leaf >= NTopleaves) {continue;}
              const int d = leaf_to_dense[(size_t) leaf];
              if(d < 0) {continue;}
              DOMAIN_SUMCOST_PARTICLE_BODY(p, d, k_stride, my_domainWork, my_domainWorkGas, my_domainCount, my_domainCountGas)
            }

            /* Implicit barrier above guarantees BOTH dense zeroing and per-thread histograms finished.
             * Reduce ONLY the k_touched entries in exact ascending thread order (0..n_actual-1). */
            #pragma omp for schedule(static)
            for(int d = 0; d < k_touched; d++)
            {
              const int leaf = dense_to_leaf[(size_t) d];
              float sw = 0.0f, swg = 0.0f;
              int   sc = 0, scg = 0;
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
              float ssub = 0.0f;
#endif
              for(int t_ = 0; t_ < n_actual; t_++)
              {
                const float *tf = flt_buf + (size_t) t_ * flt_per_thr;
                const int   *ti = int_buf + (size_t) t_ * int_per_thr;
                sw  += tf[d];
                swg += tf[k_stride + (size_t) d];
                sc  += ti[d];
                scg += ti[k_stride + (size_t) d];
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
                ssub += tf[sub_off + (size_t) d];
#endif
              }
              local_domainWork[leaf]     = sw;
              local_domainWorkGas[leaf]  = swg;
              local_domainCount[leaf]    = sc;
              local_domainCountGas[leaf] = scg;
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
              domainWorkSubcycle[leaf]   = ssub;
#endif
#if (DOMAIN_TIMEBINS == 1)
              const size_t b_off_g = 2 * k_stride;
              const size_t b_off_h = b_off_g + bin_elems_k;
              for(int b_ = 0; b_ < ntb; b_++)
              {
                const size_t kd = (size_t) b_ * k_stride + (size_t) d;
                float sg = 0.0f, sh = 0.0f;
                for(int t_ = 0; t_ < n_actual; t_++)
                {
                  const float *tf = flt_buf + (size_t) t_ * flt_per_thr;
                  sg += tf[b_off_g + kd];
                  sh += tf[b_off_h + kd];
                }
                const size_t kl = (size_t) b_ * (size_t) NTopleaves + (size_t) leaf;
                domainBinGravCost[kl]  = sg;
                domainBinHydroCost[kl] = sh;
              }
#endif
            }
          }
          if(transient) {free(flt_buf); free(int_buf);}
          parallel_ran = 1;
        }
      }
    }
  }
#endif
  if(!parallel_ran)
  {
    for(i = 0; i < NTopleaves; i++)
    {
      local_domainWork[i] = 0;
      local_domainWorkGas[i] = 0;
      local_domainCount[i] = 0;
      local_domainCountGas[i] = 0;
    }
#if (DOMAIN_TIMEBINS == 1)
    for(size_t k_ = 0; k_ < (size_t) ntb * (size_t) NTopleaves; k_++) {domainBinGravCost[k_] = 0; domainBinHydroCost[k_] = 0;}
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    for(i = 0; i < NTopleaves; i++) {domainWorkSubcycle[i] = 0;}
#endif
    for(n = 0; n < NumPart; n++)
    {
#ifdef SUBFIND
      if(dp_skip(n)) {if(pleaf_out) {pleaf_out[n] = -1;} continue;}
#endif
      int leaf = domain_toptree_leaf(Key[n], topNodes);
      if(pleaf_out) {pleaf_out[n] = leaf;}
#if (DOMAIN_TIMEBINS == 1)
      float *my_binGravCost = domainBinGravCost;
      float *my_binHydroCost = domainBinHydroCost;
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
      float *my_workSubcycle = domainWorkSubcycle;
#endif
      DOMAIN_SUMCOST_PARTICLE_BODY(n, leaf, NTopleaves, local_domainWork, local_domainWorkGas, local_domainCount, local_domainCountGas)
    }
  }
  if(pleaf_out) {g_domain_particle_leaf_n = NumPart; g_domain_particle_leaf_valid = 1;}
  g_local_leaf_counts_valid = 0;
  if(NTopleaves > 0)
  {
      const size_t need_lc = 2 * (size_t) NTopleaves;
      if(need_lc > g_local_leaf_counts_cap)
      {
          int *nlc = (int *) realloc(g_local_leaf_counts, need_lc * sizeof(int));
          if(nlc) {g_local_leaf_counts = nlc; g_local_leaf_counts_cap = need_lc;}
          else    {free(g_local_leaf_counts); g_local_leaf_counts = NULL; g_local_leaf_counts_cap = 0;}
      }
      if(g_local_leaf_counts && need_lc <= g_local_leaf_counts_cap)
      {
          memcpy(g_local_leaf_counts, local_count_pair, need_lc * sizeof(int));
          g_local_leaf_counts_n = NTopleaves;
          g_local_leaf_counts_valid = 1;
      }
  }
#undef DOMAIN_SUMCOST_PARTICLE_BODY
#undef DOMAIN_SUMCOST_SUBCYCLE_PART

  if(NTopleaves > 0)
  {
#if (DOMAIN_TIMEBINS == 1)
    /* domainWork[] will be computed from the reduced per-timebin arrays below; only domainWorkGas[] needs reduction here. */
    memcpy(domainWorkGas, local_domainWorkGas, (size_t) NTopleaves * sizeof(float));
    gizmo_mpi_allreduce_sum_hier_float_inplace(domainWorkGas, (size_t) NTopleaves);
    gizmo_mpi_allreduce_sum_hier_int_inplace(local_count_pair, 2 * (size_t) NTopleaves);
    memcpy(domainCount,    local_domainCount,    (size_t) NTopleaves * sizeof(int));
    memcpy(domainCountGas, local_domainCountGas, (size_t) NTopleaves * sizeof(int));
    /* Single combined node-hierarchical Allreduce over contiguous [domainBinGravCost | domainBinHydroCost]. */
    gizmo_mpi_allreduce_sum_hier_float_inplace(g_bin_cost_buf, 2 * (size_t) ntb * (size_t) NTopleaves);
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    gizmo_mpi_allreduce_sum_hier_float_inplace(domainWorkSubcycle, (size_t) NTopleaves);
#endif
    /* Suffix sum from finest listed bin (ntb-1) to coarsest (0), scale by per-bin normalization,
     * and derive composite domainWork[no] = sum_k(grav + hydro) + subcycle. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopleaves))
#endif
    for(int no = 0; no < NTopleaves; no++)
    {
      double acc_g = 0.0, acc_h = 0.0, wk_sum = 0.0;
      for(int k = ntb - 1; k >= 0; k--)
      {
        const size_t idx = (size_t) k * (size_t) NTopleaves + (size_t) no;
        acc_g += (double) domainBinGravCost[idx];
        acc_h += (double) domainBinHydroCost[idx];
        const float gn = (float)(GravCostNormFactors[k] * acc_g);
        const float hn = (float)(HydroCostNormFactors[k] * acc_h);
        domainBinGravCost[idx]  = gn;
        domainBinHydroCost[idx] = hn;
        wk_sum += (double) gn + (double) hn;
      }
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
      if(domainWorkSubcycle != NULL && SubcycleWorkNormFactor > 0.0) {wk_sum += (double) domainWorkSubcycle[no];}
#endif
      domainWork[no] = (float) wk_sum;
    }
#else
#if !(DOMAIN_TIMEBINS == 1) && defined(TRANSPORT_SUBCYCLE_CELL_LEVELS)
    if(fuse_subcycle_allreduce)
    {
      memcpy(local_work_pair + 2 * ntl, domainWorkSubcycle, (size_t) NTopleaves * sizeof(float));
      gizmo_mpi_allreduce_sum_hier_float_inplace(local_work_pair,  3 * (size_t) NTopleaves);
      gizmo_mpi_allreduce_sum_hier_int_inplace(local_count_pair,   2 * (size_t) NTopleaves);
      memcpy(domainWork,         local_domainWork,          (size_t) NTopleaves * sizeof(float));
      memcpy(domainWorkGas,      local_domainWorkGas,       (size_t) NTopleaves * sizeof(float));
      memcpy(domainWorkSubcycle, local_work_pair + 2 * ntl, (size_t) NTopleaves * sizeof(float));
      memcpy(domainCount,        local_domainCount,         (size_t) NTopleaves * sizeof(int));
      memcpy(domainCountGas,     local_domainCountGas,      (size_t) NTopleaves * sizeof(int));
    }
    else
#endif
    {
      gizmo_mpi_allreduce_sum_hier_float_inplace(local_work_pair,  2 * (size_t) NTopleaves);
      gizmo_mpi_allreduce_sum_hier_int_inplace(local_count_pair,   2 * (size_t) NTopleaves);
      memcpy(domainWork,     local_domainWork,     (size_t) NTopleaves * sizeof(float));
      memcpy(domainWorkGas,  local_domainWorkGas,  (size_t) NTopleaves * sizeof(float));
      memcpy(domainCount,    local_domainCount,    (size_t) NTopleaves * sizeof(int));
      memcpy(domainCountGas, local_domainCountGas, (size_t) NTopleaves * sizeof(int));
    }
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    if(!fuse_subcycle_allreduce)
    {
      gizmo_mpi_allreduce_sum_hier_float_inplace(domainWorkSubcycle, (size_t) NTopleaves);
    }
#endif
#endif
  }

  myfree(local_count_pair);
  myfree(local_work_pair);
}


/*! The top leaf of the domain's top tree (TopNodes) holding Peano key `key`. */
int domain_topleaf_of_key(peanokey key)
{
    int no = 0;
    peanokey mask = ((peanokey)7) << (3 * (BITS_PER_DIMENSION - 1));
    int shift = 3 * (BITS_PER_DIMENSION - 1);
    while(TopNodes[no].Daughter >= 0)
    {
        no = TopNodes[no].Daughter + (int)((key & mask) >> shift);
        mask >>= 3;
        shift -= 3;
    }
    return TopNodes[no].Leaf;
}

/*! The top leaf whose key range holds position pos (a position outside the extent keys to a boundary leaf). */
int domain_topleaf_of_position(const double pos[3])
{
    uint64_t c[3];
    domain_key_integer_coordinates(pos[0], pos[1], pos[2], DomainCorner[0], DomainCorner[1], DomainCorner[2], DomainLen, BITS_PER_DIMENSION, c);
    return domain_topleaf_of_key(peano_hilbert_key((peano1D) c[0], (peano1D) c[1], (peano1D) c[2], BITS_PER_DIMENSION));
}


/*! Peano key of particle i's current position: the host's one route from a position to a key, through the
 *  mapping in domain_key_functions.h that the device tree build and the neighbour-list index also use. */
peanokey domain_peano_key(int i)
{
    uint64_t c[3];
    domain_key_integer_coordinates(P[i].Pos[0], P[i].Pos[1], P[i].Pos[2], DomainCorner[0], DomainCorner[1], DomainCorner[2], DomainLen, BITS_PER_DIMENSION, c);
    return peano_hilbert_key((peano1D) c[0], (peano1D) c[1], (peano1D) c[2], BITS_PER_DIMENSION);
}


/* Margin domain_findExtent() puts around the particles, as a factor on the measured length.  Between two
   full decompositions a particle may drift up to about half of it past the outermost particle -- in a
   periodic box also past the box face, since positions are wrapped only at decompositions -- and keep a
   valid Peano key.  One that goes further raises DomainExtentOutgrownLocal, and the next step decomposes. */
static const double DOMAIN_EXTENT_PADDING_FACTOR = 1.01;

/*! This routine finds the extent of the global domain grid.
 */
void domain_findExtent(void)
{
  int i, j;
  double len, xmin_glob[3], xmax_glob[3];

  /* determine local extension */
  double xmin0 = MAX_REAL_NUMBER, xmin1 = MAX_REAL_NUMBER, xmin2 = MAX_REAL_NUMBER;
  double xmax0 = -MAX_REAL_NUMBER, xmax1 = -MAX_REAL_NUMBER, xmax2 = -MAX_REAL_NUMBER;
  double dev_min[3], dev_max[3];
#ifdef SUBFIND
  const int extent_on_device = gpu_domain_local_extent(NumPart, GrNr, dev_min, dev_max);
#else
  const int extent_on_device = gpu_domain_local_extent(NumPart, -1, dev_min, dev_max);
#endif
  if(extent_on_device)   /* minima and maxima: the same values whichever side, in whatever order, takes them */
    {
      xmin0 = dev_min[0]; xmin1 = dev_min[1]; xmin2 = dev_min[2];
      xmax0 = dev_max[0]; xmax1 = dev_max[1]; xmax2 = dev_max[2];
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(min:xmin0,xmin1,xmin2) reduction(max:xmax0,xmax1,xmax2) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, NumPart))
#endif
  for(i = 0; i < (extent_on_device ? 0 : NumPart); i++)
    {
#ifdef SUBFIND
      if(GrNr >= 0 && P[i].GrNr != GrNr) {continue;}
#endif
      const double p0 = P[i].Pos[0], p1 = P[i].Pos[1], p2 = P[i].Pos[2];
      if(p0 < xmin0) {xmin0 = p0;} if(p0 > xmax0) {xmax0 = p0;}
      if(p1 < xmin1) {xmin1 = p1;} if(p1 > xmax1) {xmax1 = p1;}
      if(p2 < xmin2) {xmin2 = p2;} if(p2 > xmax2) {xmax2 = p2;}
    }
  double loc_ext[6] = {xmin0, xmin1, xmin2, -xmax0, -xmax1, -xmax2};
  double glob_ext[6];
  MPI_Allreduce(loc_ext, glob_ext, 6, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  for(j = 0; j < 3; j++) {xmin_glob[j] = glob_ext[j]; xmax_glob[j] = -glob_ext[3 + j];}

  len = 0;
  for(j = 0; j < 3; j++) {if(xmax_glob[j] - xmin_glob[j] > len) {len = xmax_glob[j] - xmin_glob[j];}}

  len *= DOMAIN_EXTENT_PADDING_FACTOR;

  for(j = 0; j < 3; j++)
    {
      DomainCenter[j] = 0.5 * (xmin_glob[j] + xmax_glob[j]);
      DomainCorner[j] = 0.5 * (xmin_glob[j] + xmax_glob[j]) - 0.5 * len;
    }
#if defined(RANDOMIZE_GRAVTREE) && !defined(RANDOMIZE_GRAVTREE_PERIODIC) // double the size of the root node and pick a random offset for its center, so that forcetree errors get decorrelated each time the tree is rebuilt. Where gravity is periodic the coordinates are translated instead (domain_apply_random_shift), which leaves the root node the size of the box
  double dx[3]; static constexpr uint64_t TREE_OFFSET_RNG_SALT = gizmo_loop_rng_salt("random_tree_offset");
  for(j = 0; j < 3; j++) {dx[j] = len * (gizmo_gpu_rand_double((uint64_t)All.RandomTreeDraws, gizmo_rng_event_counter(TREE_OFFSET_RNG_SALT, (uint64_t)All.Ti_Current, j)) - 0.5);} /* every rank draws the same offset */
  All.RandomTreeDraws++; /* every rank rebuilds together, so the count agrees */
  for(j=0; j<3; j++) {
      DomainCenter[j] += dx[j];
      DomainCorner[j] = DomainCenter[j] - len;
  }
  len *= 2;
#endif
  DomainLen = len;
  DomainFac = 1.0 / len * (((peanokey) 1) << (BITS_PER_DIMENSION));
}


#ifdef RANDOMIZE_GRAVTREE_PERIODIC
/*! Move every coordinate by a fresh random vector, mod the box, so that the tree built next
 *  divides the matter differently and its force errors do not repeat those of the last one.
 *  Where gravity is periodic this is what randomization means: forces and velocities are
 *  unchanged by a translation, the root node stays the size of the box, and a nested zoom
 *  region keeps the balance it was decomposed for -- none of which is true of moving and
 *  doubling the root node instead.
 *
 *  The coordinates stay in the moved frame until the next shift, so the offset from the frame
 *  the initial conditions were written in is accumulated in All.RandomShift and taken back off
 *  wherever a physical coordinate is reported. The stored coordinates that belong to the frame
 *  rather than to a particle's history are carried along here; the setups whose physics is
 *  anchored in space are refused at compile time (precompiler_logic.h), because there is no
 *  frame in which both they and the shifted matter are right.
 *
 *  A function of the time and of how many shifts came before, so every rank draws the same shift, as it must to key against the same frame. Called
 *  from the full decomposition only, with the tree already freed and no ghosts imported, and
 *  before the box wrapping and the keys that follow it. */
void domain_apply_random_shift(void)
{
    int i, j;
    double box[3], delta[3], u[3] = {0,0,0};
    box[0] = boxSize_X; box[1] = boxSize_Y; box[2] = boxSize_Z;
    static constexpr uint64_t FRAME_SHIFT_RNG_SALT = gizmo_loop_rng_salt("random_frame_shift");
    for(j = 0; j < 3; j++) {u[j] = gizmo_gpu_rand_double((uint64_t)All.RandomTreeDraws, gizmo_rng_event_counter(FRAME_SHIFT_RNG_SALT, (uint64_t)All.Ti_Current, j));}
    All.RandomTreeDraws++; /* every rank decomposes together, so the count agrees */

    for(j = 0; j < 3; j++)
    {
        delta[j] = box[j] * u[j] - All.RandomShift[j];   /* put the frame's origin anywhere in the box */
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 256)
#endif
    for(i = 0; i < NumPart; i++)
    {
        int k; for(k = 0; k < 3; k++) {P[i].Pos[k] += delta[k];}
        /* The stored positions below are carried into the new frame with Pos, and are folded back
           into the box exactly as do_box_wrapping() is about to fold Pos: they are positions in the
           same frame, and left unwrapped they would walk a whole box further out at every
           decomposition rather than staying where the box is. */
#ifdef HERMITE_INTEGRATION
        /* OldPos is the reference do_hermite_prediction() rebuilds Pos from every step, so a shift
           that lands between a particle's Hermite seed and its next prediction would snap it back
           to the frame before this one. Everything else integrates Pos forward from Vel and needs
           no such carry. Its fold back into the box is the one do_box_wrapping() gives Pos, applied
           there to both, so the two stay on the same side of a face (folded separately, a particle
           that crossed a face during its step would have them on opposite sides); in a shearing box,
           where that routine does not move OldPos, it is folded here on its own. */
        if((1 << P[i].Type) & HERMITE_INTEGRATION)
        {
            for(k = 0; k < 3; k++)
            {
                P[i].OldPos[k] += delta[k];
#ifdef BOX_SHEARING
                while(P[i].OldPos[k] < 0) {P[i].OldPos[k] += box[k];}
                while(P[i].OldPos[k] >= box[k]) {P[i].OldPos[k] -= box[k];}
#endif
            }
        }
#endif
#ifdef SINK_REPOSITION_ON_POTMIN
        /* the position a sink is being drawn toward, held from the pass that found it */
        if(P[i].Type == 5)
        {
            for(k = 0; k < 3; k++)
            {
                P[i].Sink_PotentialMinimumOfNeighborsPos[k] += delta[k];
                while(P[i].Sink_PotentialMinimumOfNeighborsPos[k] < 0) {P[i].Sink_PotentialMinimumOfNeighborsPos[k] += box[k];}
                while(P[i].Sink_PotentialMinimumOfNeighborsPos[k] >= box[k]) {P[i].Sink_PotentialMinimumOfNeighborsPos[k] -= box[k];}
            }
        }
#endif
    }

    /* keep the accumulated offset in [0,box) so it cannot grow without bound over a long run;
       coordinates are only defined mod box, and the un-shift on output is followed by a wrap */
    for(j = 0; j < 3; j++)
    {
        All.RandomShift[j] += delta[j];
        while(All.RandomShift[j] < 0) {All.RandomShift[j] += box[j];}
        while(All.RandomShift[j] >= box[j]) {All.RandomShift[j] -= box[j];}
    }
}
#endif




void domain_add_cost(struct local_topnode_data *treeA, int noA, long long count, double cost, double gascost)
{
  int i, sub;
  long long countA, countB;

  countB = count / 8;
  countA = count - 7 * countB;

  cost = cost / 8;
  gascost = gascost / 8;

  for(i = 0; i < 8; i++)
    {
      sub = treeA[noA].Daughter + i;
      if(i == 0) {count = countA;} else {count = countB;}

      treeA[sub].Count += count;
      treeA[sub].Cost += cost;
      treeA[sub].GasCost += gascost;

      if(treeA[sub].Daughter >= 0) {domain_add_cost(treeA, sub, count, cost, gascost);}
    }
}


/* Pure local recursive combine of two replicated top-trees -- no MPI here, so it
 * runs identically on every rank. Returns nonzero (status) on a capacity/invariant
 * failure so the caller can fold it into errflag -> MPI_Allreduce(errsum) ->
 * TopNodeAllocFactor retry instead of a hard abort. */
int domain_insertnode(struct local_topnode_data *treeA, struct local_topnode_data *treeB, int noA, int noB)
{
  int j, sub;
  long long count, countA, countB;
  double cost, costA, costB;

  if(treeB[noB].Size < treeA[noA].Size)
    {
      if(treeA[noA].Daughter < 0)
	{
	  if((NTopnodes + 8) <= MaxTopNodes)
	    {
	      count = treeA[noA].Count - treeB[treeB[noB].Parent].Count;
	      countB = count / 8;
	      countA = count - 7 * countB;

	      cost = treeA[noA].Cost - treeB[treeB[noB].Parent].Cost;
	      costB = cost / 8;
	      costA = cost - 7 * costB;

	      treeA[noA].Daughter = NTopnodes;
	      for(j = 0; j < 8; j++)
		{
		  if(j == 0)
		    {
		      count = countA;
		      cost = costA;
		    }
		  else
		    {
		      count = countB;
		      cost = costB;
		    }

		  sub = treeA[noA].Daughter + j;
		  topNodes[sub].Size = (treeA[noA].Size >> 3);
		  topNodes[sub].Count = count;
		  topNodes[sub].Cost = cost;
		  topNodes[sub].Daughter = -1;
		  topNodes[sub].Parent = noA;
		  topNodes[sub].StartKey = treeA[noA].StartKey + j * treeA[sub].Size;
		}
	      NTopnodes += 8;
	    }
	  else
	    {return 1;} /* out of TopNodes: report it and let the caller retry with a larger
			   TopNodeAllocFactor, exactly as the other sites that run out do.  Asking
			   for a stop here as well would end the run on the first overflow, which is
			   the case the retry exists to absorb; a retry that cannot grow the top tree
			   enough still stops, at the factor's own limit in domain_Decomposition. */
	}

      sub = treeA[noA].Daughter + (treeB[noB].StartKey - treeA[noA].StartKey) / (treeA[noA].Size >> 3);
      return domain_insertnode(treeA, treeB, sub, noB);
    }
  else if(treeB[noB].Size == treeA[noA].Size)
    {
      treeA[noA].Count += treeB[noB].Count;
      treeA[noA].Cost += treeB[noB].Cost;

      if(treeB[noB].Daughter >= 0)
	{
	  for(j = 0; j < 8; j++)
	    {
	      sub = treeB[noB].Daughter + j;
	      if(domain_insertnode(treeA, treeB, noA, sub)) {return 1;}
	    }
	}
      else
	{
	  if(treeA[noA].Daughter >= 0)
	    domain_add_cost(treeA, noA, treeB[noB].Count, treeB[noB].Cost, treeB[noB].GasCost);
	}
    }
  else
    {endrun(90000023); return 1;} /* unexpected node size (symmetric invariant): soft bad-stop + status-return -> caller errflag -> TopNodeAllocFactor retry */

  return 0;
}



static void parallel_sort_phdata_domain(struct peano_hilbert_data *arr, size_t n)
{
  auto cmp = [](const peano_hilbert_data &a, const peano_hilbert_data &b) { return a.key < b.key; };
  const size_t CUTOFF = 10000;
  if(n <= CUTOFF) { std::sort(arr, arr + n, cmp); return; }
  size_t mid = n / 2;
#ifdef _OPENMP
  #pragma omp task shared(arr) if(n > CUTOFF)
#endif
  parallel_sort_phdata_domain(arr, mid);
#ifdef _OPENMP
  #pragma omp task shared(arr) if(n > CUTOFF)
#endif
  parallel_sort_phdata_domain(arr + mid, n - mid);
#ifdef _OPENMP
  #pragma omp taskwait
#endif
  std::inplace_merge(arr, arr + mid, arr + n, cmp);
}

void mysort_domain(void *b, size_t n, size_t s)
{
  struct peano_hilbert_data *arr = (struct peano_hilbert_data *)b;
#ifdef _OPENMP
  #pragma omp parallel
  {
    #pragma omp single
    parallel_sort_phdata_domain(arr, n);
  }
#else
  parallel_sort_phdata_domain(arr, n);
#endif
}

/* Collect this rank's owned top-leaf indices in ascending order into out[0..cap),
 * using DomainStartList/DomainEndList segments when available and falling back to
 * a full DomainTask scan otherwise. If out == NULL, counts owned top-leaves without
 * writing so callers can size buffers to O(n_owned). */
int domain_collect_owned_topleaves(int *out, int cap)
{
  if(NTopleaves <= 0 || !DomainTask) {return 0;}
  const int limit = out ? cap : NTopleaves;
  if(limit <= 0) {return 0;}
  int count = 0;
  if(DomainStartList && DomainEndList && All.DomainSegmentsPerRank > 0)
  {
    const int segs = All.DomainSegmentsPerRank;
    for(int m = 0; m < segs && count < limit; m++)
    {
      const int s0 = DomainStartList[ThisTask * segs + m];
      const int s1 = DomainEndList[ThisTask * segs + m];
      for(int t = s0; t <= s1 && count < limit; t++)
      {
        if(t >= 0 && t < NTopleaves && DomainTask[t] == ThisTask)
        {
          if(out) {out[count] = t;}
          count++;
        }
      }
    }
    if(out && segs > 1 && count > 1) {std::sort(out, out + count);}
  }
  else
  {
    for(int t = 0; t < NTopleaves && count < limit; t++)
    {
      if(DomainTask[t] == ThisTask)
      {
        if(out) {out[count] = t;}
        count++;
      }
    }
  }
  return count;
}
