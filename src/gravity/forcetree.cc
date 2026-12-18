#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>
#include <mutex>
#include <new>
#include <vector>
#include "../declarations/allvars.h"
#include "../declarations/multifluid_helpers.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"
#include "forcetree.h"               /* GIZMO_EWALD_EN + Ewald-table accessor decls */
#include "gravtree_force_kernel.h"   /* shared CPU/GPU accepted-source contribution physics (SSOT) */
#include "gravtree_moment_kernel.h"  /* shared node moment/payload construction physics (SSOT); plain primitives only here */
#include "gravtree_moment_sources.h" /* shared per-particle RT/sink/CR source-input gates (SSOT) */
#include "gravtree_ewald.h"          /* shared CPU/GPU Ewald image-correction trilinear interp (SSOT) */
#include "gravtree_treecol_pixels.h"
#include "pm_highres_region.h"       /* pmforce_is_particle_high_res SSOT (device-callable) */
#include "let_data.h"   /* LET wire format + per-rank payload structs */
#include "force_node_drift_sync.h"   /* tree_node_bring_current: the walks' lazy node drift */
#include "../mesh/ghost_writeback.h"  /* ghost_get_num_local */
#include "../mesh/gpu_neighbor_list.h" /* gizmo_mark_kernel_radius_dirty_indices */
#include "../mesh/nlr_radius_policy.h" /* SSOT helper for force_hmax_per_type_particle_radius */
#include "../mesh/source_reach_map.h"  /* symmetric export routing, built when its measured-cost gate wants it */
#include "../mesh/mode_b_local_walker.h" /* ModeBHostTreeView host-DRAM mirror lifecycle */
#include "../core/timestep_functions.h" /* Hermite source eligibility + prediction, inline (a cross-TU call here costs ~16% of the walk) */
#ifdef SUBFIND
#include "../structure/subfind/subfind.h"
#endif
#include "gpu_gravity_tree.h"
#include "gpu_peano_walk.h"
#include "gpu_topology_build.h"
#include "gpu_topology_finalize.h"
#include "gpu_pseudo_update.h"
#include "../system/mpi_allgatherv_chunked.h"

/*! \file forcetree.c
 *  \brief gravitational tree and code for Ewald correction
 *
 *  This file contains the computation of the gravitational force by means
 *  of a tree. The type of tree implemented is a geometrical oct-tree,
 *  starting from a cube encompassing all particles. This cube is
 *  automatically found in the domain decomposition, which also splits up
 *  the global "top-level" tree along node boundaries, moving the particles
 *  of different parts of the tree to separate processors. Tree nodes can
 *  be dynamically updated in drift/kick operations to avoid having to
 *  reconstruct the tree every timestep.
 */
/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * substantially (condensed, new feedback routines added, many different
 * types of walk and calculations added, structures in memory changed,
 * switched options for nodes, optimizations, new physics modules and
 * calcutions, and new variable/memory conventions added)
 * by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 * Mike Grudic has also made major revisions to code the Hermitian calculations and binary timestepping.
 */


/* Compute the force-softening kernel radius for one particle.
 *
 * Single source of truth for the per-particle softening logic.  All call sites
 * (CPU walk, GPU walk, tree-build split-scale, etc.) read the cached result via
 * ForceSoftening_KernelRadius() / gpu_force_softening_kernel_radius(); this
 * routine is the only place that performs the actual computation.
 *
 * The cache is refreshed once per gravity_tree() call by compute_all_force_softening()
 * (active-particle loop) and seeded over all particles at startup in init.c.  For an
 * inactive particle the cached value is deliberately the softening of its last active
 * step (a force-epoch snapshot), not a value recomputed from drifted inputs: it stays
 * paired with that step's AGS zeta and tidal correction, and node maxsoft and LET leaf
 * softening are built from the same cache, so every piece of one source's force law
 * refers to one epoch.  Some inputs (e.g. a drifted KernelRadius) do change between
 * active steps; softening that follows them would be a different numerical method,
 * not a refresh of this cache. */

double compute_force_softening_kernel_radius(int p)
{
    return compute_force_softening_kernel_radius_P(P[p]);
}

/* Public accessor: returns the cached value populated by compute_all_force_softening().
 * Both CPU and GPU walks read this same value, so the softening logic above lives in
 * exactly one place. The body is ForceSoftening_KernelRadius_P in core/proto.h, which
 * device code calls directly. */
double ForceSoftening_KernelRadius(int p)
{
    return ForceSoftening_KernelRadius_P(p, P);
}

/* Refresh the per-particle ForceSoftening cache.  Called from gravity_tree() at
 * the start of every walk dispatch (active particles only) and from init.c during
 * startup (all particles).  Refreshing only the active particles is the contract, not
 * a shortcut: an inactive particle keeps the softening of its last active step (see
 * compute_force_softening_kernel_radius above); the init pass seeds inactive particles
 * loaded from the IC file or spawned mid-run. */
void compute_all_force_softening(int mode)
{
    if(gpu_compute_all_force_softening(mode)) {return;}
    /* mode = 0 : active particles only (FirstActiveParticle list)
     * mode = 1 : every particle in [0, NumPart) -- used at startup / after restart  */
    if(mode == 1)
    {
        int i;
#pragma omp parallel for schedule(static)
        for(i = 0; i < NumPart; i++) {
            P[i].ForceSoftening = compute_force_softening_kernel_radius(i);
            host_walk_shadow_update_particle(i);
        }
    }
    else
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
        {
            int i = ActiveParticleList[ii];
            P[i].ForceSoftening = compute_force_softening_kernel_radius(i);
            host_walk_shadow_update_particle(i);
        }
    }
}



/*! auxiliary variable used to set-up non-recursive walk */
static int last;

/* NEIGHBORS_MUST_BE_COMPUTED_EXPLICITLY_IN_FORCETREE is defined globally in
 * precompiler_logic.h (via allvars.h) so the CPU and GPU tree walks share the
 * same leaf-opening criterion. */

/*! length of look-up table for short-range force kernel in TreePM algorithm */
#define NTAB GRAVTREE_SHORTRANGE_NTAB   /* table length owned by gravtree_force_kernel.h (shared with the GPU walk) */
/*! variables for short-range lookup table.  Non-static so the GPU gravity
 *  walk in gpu_gravtree.cc can read them via extern declarations.  Sized at
 *  NTAB floats = 4 KB each — fine to leave in host memory on Kokkos OMP;
 *  for true device offload they will need mirroring. */
float shortrange_table[NTAB], shortrange_table_potential[NTAB];
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
/* Non-static so the GPU walk in gpu_gravtree.cc can read this via extern (mirrors
 * the shortrange_table / shortrange_table_potential pattern above). */
float shortrange_table_tidal[NTAB];
#endif
/*! toggles after first tree-memory allocation, has only influence on log-files */
static int first_flag = 0;
static int tree_allocated_flag = 0;

/*! Whether tree storage is currently held. The flag is the only record of that, so callers who
 *  must know (the particle-storage resize, which may not release capacity under a standing tree)
 *  ask here rather than inferring it from MaxNodes or a live pointer. */
int force_tree_is_allocated(void) {return tree_allocated_flag;}
/* Imported foreign subtrees are read only by the gravity walks and SUBFIND's potential walk; every neighbour
   walk skips them and stops at a remote top leaf.  Without either consumer no subtree is imported, the foreign
   index range is empty, and foreign top leaves keep pointing at their pseudo-particles. */
#if !defined(SELFGRAVITY_OFF) || defined(SUBFIND)
#define TREE_IMPORTS_FOREIGN_SUBTREES
#endif

/* The foreign storage this rank reserves for the gravity tree, derived from its own past demand: raised whenever a
   force_treebuild_gravity build that finished its LET exchange over the whole tree needed more, to that import or a
   quarter above the old reservation, whichever is larger (so it can exceed any import seen so far).  The gravity
   tree's allocations reserve that much foreign storage up front, so the exchange usually finds it in place instead of
   reallocating the node arrays and copying the local tree into them.  Trees built for group finding (their
   decompositions pass UseAllTimeBins = 1) and the restart read neither update nor use it. */
static long long remembered_foreign_slots = 0;
static int       remembered_foreign_low_streak = 0;
static int building_gravity_tree = 0;   /* set only for the duration of force_treebuild_gravity */
static int node_arrays_foreign_slots = 0;   /* foreign slots the node arrays were allocated with (the sidecars can lack them) */
int force_tree_remembered_foreign_slots(void) {return (int) ((remembered_foreign_slots < (long long) INT_MAX) ? remembered_foreign_slots : INT_MAX);}
int force_treebuild_gravity(void)
{
#ifdef TRANSPORT_SUBCYCLE
    /* Headroom-gated trim: reclaim idle retained transport HBM pool only when free HBM is
     * tight relative to expected tree-build + Morton-sort device demand, keeping pools and
     * the 256 MiB device cache warm on normal steps without pushing managed tree pages out. */
    const size_t tree_need_b = ((size_t)(NumPart > 0 ? NumPart : 0) * 160ULL) + (256ULL << 20);
    (void) gizmo_device_has_room(tree_need_b, 0.5);
#endif
    building_gravity_tree = 1;
    const int status = force_treebuild(NumPart, NULL);
    building_gravity_tree = 0;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    hermite_local_sources_rebuild();   /* the Hermite-type particles this tree exports, listed while the build has visited every particle */
#endif
    return status;
}

#ifdef BOX_PERIODIC
/*! Size of 3D look-up table for Ewald correction force */
#define EN  64
/*! 3D look-up table for Ewald correction to force and potential. Only one octant is stored, the rest constructed by using the symmetry of the problem */
static MyFloat fcorrx[EN + 1][EN + 1][EN + 1];
static MyFloat fcorry[EN + 1][EN + 1][EN + 1];
static MyFloat fcorrz[EN + 1][EN + 1][EN + 1];
static MyFloat potcorr[EN + 1][EN + 1][EN + 1];
static double fac_intp;
#if !defined(GRAVITY_NOT_PERIODIC)
/* Accessor for gpu_gravtree.cc — see forcetree.h. */
void gizmo_get_ewald_tables(const MyFloat **fcorrx_out, const MyFloat **fcorry_out,
                            const MyFloat **fcorrz_out, const MyFloat **potcorr_out,
                            double *fac_intp_out)
{
    *fcorrx_out  = &fcorrx[0][0][0];
    *fcorry_out  = &fcorry[0][0][0];
    *fcorrz_out  = &fcorrz[0][0][0];
    *potcorr_out = &potcorr[0][0][0];
    *fac_intp_out = fac_intp;
}
#endif
#endif


/* Gravity box-wrap policy is centralized in the shared helpers (single source used by both
 * the CPU tree walk here and the GPU walks). The gravity gate (wrap only for periodic box
 * AND periodic gravity, else no-op/abs) lives inside gravity_box_distance.h. The GRAVITY_*
 * macros below are thin wrappers so the existing call sites are unchanged. */
#include "gravity_box_distance.h"
#include "gravtree_opening.h"
#define GRAVITY_NEAREST_XYZ(x,y,z,sign)             gravity_box_nearest_image(x,y,z,sign)
#define GRAVITY_NGB_PERIODIC_BOX_LONG_X(x,y,z,sign) gravity_box_long_abs_x(x,y,z,sign)
#define GRAVITY_NGB_PERIODIC_BOX_LONG_Y(x,y,z,sign) gravity_box_long_abs_y(x,y,z,sign)
#define GRAVITY_NGB_PERIODIC_BOX_LONG_Z(x,y,z,sign) gravity_box_long_abs_z(x,y,z,sign)

/*! This function is a driver routine for constructing the gravitational
 *  oct-tree, which is done by calling a small number of other functions.
 */
/*! Mode B per-type hmax host-side re-seed.
 *
 *  Why this exists: gpu_moment_refresh() writes the scalar Extnodes[no].hmax
 *  to AoS but not the per-type bands Extnodes[no].hmax_per_type[].  The GPU
 *  SoA does not carry the per-type bands: their consumer is this host-side
 *  Mode B walker (mesh/mode_b_local_walker.cc), whose SYMMETRIC opening needs
 *  a per-type REACH.  The device walks ask a different question -- whether a
 *  type is present below a node at all -- and answer it from the presence bits
 *  packed into the node's bitflags word, which cost no extra storage and are
 *  already mirrored.  Presence does not bound reach, so mirroring the bands
 *  remains what a device SYMMETRIC walk would need.  Either way the GPU moment
 *  path bypasses the host moment loop that would otherwise seed the bands.
 *  Without this pass every full force_treebuild and every
 *  force_refresh_node_moments would leave the bands at zero, and Mode B's
 *  SYMMETRIC walker reading zero bands would over-prune (collapse to ONEWAY)
 *  -- the neighbour-set loss observed on fire_m11i.
 *
 *  Behavior: zero all internal-node bands, leaf-seed each particle's
 *  conservative radius into Father[i]'s band, then bottom-up max-over-children
 *  (cheap host loop ~O(NumPart + Nnodes)).  Caller-restriction: must run AFTER
 *  gpu_moment_refresh has populated Father[] / Nodes[].u.d.father, since the
 *  bottom-up step walks the father chain.
 */
/* Conservative per-particle radius (node-prune upper bound) for
 * Extnodes[no].hmax_per_type[Type] band seeding. See forcetree.h docstring.
 * Used by every site that grows or seeds a per-type band:
 * force_refresh_hmax_per_type_host, force_update_node_recursive,
 * force_refresh_node_moments, force_update_hmax (forcetree_update.cc),
 * force_add_element_to_tree.
 *
 * SSOT: routes through nlr_particle_symmetric_radius_capped — no
 * AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE branch here.  MODE_B_RADIUS_ALL_SOURCES
 * is the conservative union (KernelRadius / AGS_KernelRadius / ForceSoftening
 * across all types).  Capping at All.MaxKernelRadius applies to kernel radii
 * only; ForceSoftening is uncapped so the band dominates the leaf-policy reach
 * even when FS > All.MaxKernelRadius. */
double force_hmax_per_type_particle_radius(int i)
{
    return force_hmax_per_type_radius(P[i], (double)All.MaxKernelRadius);
}

static void force_refresh_hmax_per_type_host(int Numnodestree, int skip_internal_topnodes = 0);
/* The per-type bands of a fresh tree: on the device where the tree passes run there (GPU_TREE_PASSES_ON_DEVICE, a machine
   choice: the node pages then stay on the device between the build's device passes), else on the host. */
static void force_refresh_hmax_per_type(int Numnodestree, int skip_internal_topnodes = 0)
{
#if defined(GPU_TREE_PASSES_ON_DEVICE) && GPU_TREE_PASSES_ON_DEVICE
    (void)skip_internal_topnodes;
    if(gpu_refresh_hmax_per_type(Numnodestree) == 0) {return;}
#endif
    force_refresh_hmax_per_type_host(Numnodestree, skip_internal_topnodes);
}

static void force_refresh_hmax_per_type_host(int Numnodestree, int skip_internal_topnodes)
{
    /* Step 1: zero per-type bands in all internal nodes. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, Numnodestree))
#endif
    for(int no = All.TreeNodeIndexBase; no < All.TreeNodeIndexBase + Numnodestree; no++) {
        for(int t = 0; t < 6; t++) Extnodes[no].hmax_per_type[t] = 0;
    }
    /* Step 2: leaf seed — Father[i] only (per-particle to its immediate
     * parent), conservative across every leaf-policy-selectable source.
     * Stops at the tree's own particle slots rather than at NumPart: this also runs as a refresh on
     * a tree that is already standing, and by then P[] can reach further than Father[] does, since
     * the particle capacity may be raised mid-step.  Imported ghosts, which also sit above the local
     * particles, are skipped by the test just below instead: every slot the tree does not contain
     * carries -1, which is what a ghost's slot holds. */
    const int nseed = (NumPart < All.TreeParticleSlots) ? NumPart : All.TreeParticleSlots;
    const int seed_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, nseed);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(seed_threaded)
#endif
    for(int i = 0; i < nseed; i++) {
        int no = Father[i];
        if(no < 0) continue;
        struct particle_data *pa = &P[i];
        if(pa->Mass <= 0) continue;
        double htmp = force_hmax_per_type_particle_radius(i);
        int t = (int)pa->Type;
        if(seed_threaded) {atomic_max_double(&Extnodes[no].hmax_per_type[t], htmp);}   /* particles of one node may sit on different threads */
        else if(htmp > Extnodes[no].hmax_per_type[t]) {Extnodes[no].hmax_per_type[t] = (MyFloat)htmp;}
    }
    /* Step 3: bottom-up max-over-children via father chain. Children always
     * allocated at higher indices than parents, so reverse iteration gives
     * children-before-parent order without an explicit DAG sort. When the tree
     * was emitted level-by-level by gpu_topology_emit_bfs(), every node in BFS
     * level L has its father strictly below lvl_bounds[L], so each level can
     * reduce into its fathers concurrently in reverse level order. */
    const int base = All.TreeNodeIndexBase;
    const int *lvl_bounds = NULL;
    const int n_levels = gpu_topology_bfs_level_bounds(&lvl_bounds);
    if(n_levels > 0 && lvl_bounds != NULL && lvl_bounds[0] >= 0 && lvl_bounds[n_levels] <= Numnodestree
       && gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, Numnodestree)) {
        /* Any nodes added post-BFS (e.g. force_add_element_to_tree) reduce serially first. */
        for(int no = base + Numnodestree - 1; no >= base + lvl_bounds[n_levels]; no--) {
            int father = Nodes[no].u.d.father;
            if(father < base || father >= base + Numnodestree) continue;
            for(int t = 0; t < 6; t++) {
                MyFloat v = Extnodes[no].hmax_per_type[t];
                if(v > Extnodes[father].hmax_per_type[t]) {Extnodes[father].hmax_per_type[t] = v;}
            }
        }
        /* BFS-emitted levels in reverse order: independent per-level sources. */
        for(int L = n_levels - 1; L >= 0; L--) {
            const int lvl_start = lvl_bounds[L];
            const int lvl_end   = lvl_bounds[L + 1];
            const int lvl_n     = lvl_end - lvl_start;
            if(lvl_n <= 0) continue;
            const int lvl_thr = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, lvl_n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(lvl_thr)
#endif
            for(int soa_no = lvl_start; soa_no < lvl_end; soa_no++) {
                const int no = base + soa_no;
                const int father = Nodes[no].u.d.father;
                if(father < base || father >= base + Numnodestree) continue;
                for(int t = 0; t < 6; t++) {
                    const MyFloat v = Extnodes[no].hmax_per_type[t];
                    if(v <= 0) continue;
                    if(lvl_thr) {atomic_max_double(&Extnodes[father].hmax_per_type[t], (double)v);}
                    else if(v > Extnodes[father].hmax_per_type[t]) {Extnodes[father].hmax_per_type[t] = v;}
                }
            }
        }
        /* Topnode skeleton [0, lvl_bounds[0]) reduces serially in reverse order.
         * All edges from local subtree roots into topleaves already ran in the level loops above;
         * every remaining edge inside [base, base + lvl_bounds[0]) writes only to internal topnodes,
         * which gpu_topnode_moment_resum() recomputes from zero after pseudodata exchange when NTask > 1. */
        if(!(skip_internal_topnodes && NTask > 1)) {
            for(int no = base + lvl_bounds[0] - 1; no >= base; no--) {
                int father = Nodes[no].u.d.father;
                if(father < base || father >= base + Numnodestree) continue;
                for(int t = 0; t < 6; t++) {
                    MyFloat v = Extnodes[no].hmax_per_type[t];
                    if(v > Extnodes[father].hmax_per_type[t]) {Extnodes[father].hmax_per_type[t] = v;}
                }
            }
        }
    } else {
        for(int no = base + Numnodestree - 1; no >= base; no--) {
            int father = Nodes[no].u.d.father;
            if(father < base || father >= base + Numnodestree) continue;
            for(int t = 0; t < 6; t++) {
                MyFloat v = Extnodes[no].hmax_per_type[t];
                if(v > Extnodes[father].hmax_per_type[t]) {Extnodes[father].hmax_per_type[t] = v;}
            }
        }
    }
}



/* Gravity-tree freshness generations (see forcetree.h). Plain host counters,
 * SSOT in this TU; force_update_hmax (forcetree_update.cc) bumps the hmax one
 * via force_bump_hmax_refresh_generation(). */
static long g_force_treebuild_generation = 0;
static long g_force_hmax_refresh_generation = 0;
long force_treebuild_generation(void)        { return g_force_treebuild_generation; }
long force_hmax_refresh_generation(void)      { return g_force_hmax_refresh_generation; }
void force_bump_hmax_refresh_generation(void) { g_force_hmax_refresh_generation++; }

/* Whether the standing tree's Father[] links still describe the particles they were built for.  A
 * whole-tree rebuild that happens without a domain decomposition on the same step needs them: a
 * particle that has drifted into a top-leaf owned by another rank is kept under the leaf it hung from
 * here, and these links are the only record of that.  Set by a successful whole-tree build, dropped
 * when the tree goes away or when the particle array is reordered underneath it. */
static int g_force_global_topology_valid = 0;
int  force_tree_global_topology_valid(void) {return g_force_global_topology_valid;}
void force_tree_invalidate_global_topology(void) {g_force_global_topology_valid = 0;}

/*! Let a particle keep its parent when it changes slots.  Re-sequencing moves particles between
 *  slots without moving what the tree says about them, so without this the record stops describing
 *  the particles and the next rebuild has to fall back to restoring ownership instead -- which is a
 *  domain repartition, the very thing the tree's own cadence exists to avoid.  Only the parent moves:
 *  the walk's own links are not repaired, because repairing them means a full tree traversal per
 *  swap.  What makes that safe is that a re-sequencing which moved slots asks for a rebuild, and
 *  until that rebuild happens nothing may combine the carried parents with the old walk links --
 *  force_add_element_to_tree declines to, which is the one operation that reads both together.
 *
 *  The standing contract for creation: a particle that is CREATED must either be inserted into the
 *  live tree by force_add_element_to_tree, or the record must be dropped.  Every creation path
 *  satisfies one or the other -- the wind spawn and star formation insert, and the refinement pass
 *  runs only inside a decomposition, which frees the tree.  A future creation path that does neither
 *  would leave a parent belonging to some other particle, and the rebuild would attach this one
 *  wherever that parent happens to be. */
void force_tree_swap_attachment_slots(int i, int j)
{
    if(!g_force_global_topology_valid) {return;}
    if(i < 0 || j < 0 || i >= All.TreeParticleSlots || j >= All.TreeParticleSlots || !Father)
    {
        /* The attachment could not be moved, so the record no longer describes the particles.
           Saying so is the whole job: returning quietly would leave it advertised as valid and the
           next rebuild would trust it. */
        force_tree_invalidate_global_topology();
        return;
    }
    const int no = Father[i]; Father[i] = Father[j]; Father[j] = no;
}

/* How much the foreign-node index ceiling is padded above measured demand when it grows.  It is
 * a large fraction because the ceiling is cheap: it buys index range and its Nextnode ints, not
 * the nodes, which are allocated to this rank's own imports.  The pad is what stops a build that grows
 * slightly from forcing another full rebuild. */
static const double LET_FOREIGN_PAD_FRACTION = 0.5;

/* Why a tree build failed, as seen by the retry in force_treebuild.  A non-negative return is
 * the node count.  Only OUT_OF_NODES may be answered by growing the node arena: every other
 * cause is indifferent to how many nodes are reserved, so retrying it larger cannot succeed and
 * instead ratchets MaxNodes -- and MaxForeignNodes with it, since that is derived from it --
 * until the arena itself cannot be allocated.  That is how one build failure became a 409x
 * growth and a dead run.  The outer loop reduces this with MPI_Allreduce(MIN), so HARD_FAILURE
 * on any rank outranks OUT_OF_NODES everywhere and all ranks stop together. */
#define FORCE_TREEBUILD_OUT_OF_NODES  (-1)
/* NOT -2: that is FORCE_TREE_NEEDS_OWNERSHIP_RESTORE, which force_treebuild returns to its own
 * callers and which asks them to restore ownership and build again.  The two are consumed in
 * different places today, but sharing a value would let a later refactor answer a fatal
 * allocation failure with a decomposition and a retry. */
#define FORCE_TREEBUILD_HARD_FAILURE  (-3)


/* How long the tree being built is expected to stand, as an INTEGER time interval.
 *
 * A reused tree's nodes widen as they drift, so anything decided against a node at build time and
 * relied on later needs to know how far the node may move and grow before the next rebuild.  Two
 * readers plan to this horizon: the LET pack (let_pack.cc), which prunes the exported import
 * against the size a node may reach, and the source-reach map (mesh/source_reach_map.cc), which
 * lists which other ranks' leaves a leaf's members may reach.  Neither relies on it being right:
 * the LET's incomplete-import repair and the map's own validity test cover a tree that outlives it.
 *
 * The rebuild cadence supplies it: walking the timebins from the smallest up, the first whose
 * cumulative occupancy crosses the update-frequency threshold is the bin that will trigger the
 * next rebuild, and its timestep, times LET_TREE_LIFETIME_PAD_FACTOR, is how long this tree is
 * expected to last.  Collective, because the occupancies are global: computed in every build that builds a LET; without
 * one, at most once per tree, when the source-reach map first needs it (its drift factor then counts from that time). */
static integertime g_tree_lifetime_dti = 0;
static int g_tree_lifetime_valid = 0;     /* computed for the current tree */
static double g_tree_lifetime_drift = 0;   /* undilated drift factor over that horizon, from now */

void tree_lifetime_compute(void)
{
    g_tree_lifetime_valid = 1;
    long long local_bin_count[TIMEBINS], global_bin_count[TIMEBINS];
    for(int bin = 0; bin < TIMEBINS; bin++) {local_bin_count[bin] = (long long) TimeBinCount[bin];}
    MPI_Allreduce(local_bin_count, global_bin_count, TIMEBINS, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);

    double rebuild_threshold = All.TreeRebuild_ActiveFraction * (double) All.TotNumPart;
    long long cumulative = 0, occupied_total = 0;
    int trigger_bin = -1, highest_occupied = -1;
    for(int bin = 0; bin < TIMEBINS; bin++)
    {
        occupied_total += global_bin_count[bin];
        if(global_bin_count[bin] > 0) {highest_occupied = bin;}
        cumulative += global_bin_count[bin];
        if(trigger_bin < 0 && (double) cumulative > rebuild_threshold) {trigger_bin = bin;}
    }
    /* The builds that run before any timestep has been assigned see empty bins.  Nothing has been
     * drifted at that point and the tree is fresh, so the honest horizon is zero -- and reaching for
     * All.HighestOccupiedTimeBin here would read a value this run has not written yet (on a restart,
     * the PREVIOUS run's, which pads maximally for no reason). */
    g_tree_lifetime_drift = 0;
    if(occupied_total <= 0) {g_tree_lifetime_dti = 0; return;}
    /* Nothing crosses the threshold: the system steps as a whole, so the coarsest occupied bin is
     * the interval that matters.  Taken from the counts just reduced, not from global state. */
    if(trigger_bin < 0) {trigger_bin = highest_occupied;}

    /* The horizon is only ever used as an offset from the current time, so it must not run off the
     * end of the integer timeline: get_drift_factor maps time1 into the drift table and clamps the
     * index only after forming it.  The clamp is tested before the multiplication so that a large
     * pad factor cannot overflow the integer time; the product is formed unsigned and only once it
     * is known not to exceed the remaining interval. */
    integertime remaining = TIMEBASE - All.Ti_Current;
    if(remaining < 0) {remaining = 0;}
    const unsigned long long pad_factor = (LET_TREE_LIFETIME_PAD_FACTOR);
    const unsigned long long trigger_interval = (unsigned long long) GET_INTEGERTIME_FROM_TIMEBIN(trigger_bin);
    if(pad_factor > 0 && trigger_interval > (unsigned long long) remaining / pad_factor) {g_tree_lifetime_dti = remaining;}
    else {g_tree_lifetime_dti = (integertime) (pad_factor * trigger_interval);}
    if(g_tree_lifetime_dti > 0) {g_tree_lifetime_drift = get_drift_factor_undilated(All.Ti_Current, All.Ti_Current + g_tree_lifetime_dti);}
}

void tree_lifetime_ensure(void) {if(!g_tree_lifetime_valid) {tree_lifetime_compute();}}
integertime tree_lifetime_dti(void) {return g_tree_lifetime_dti;}
double tree_lifetime_drift(void) {return g_tree_lifetime_drift;}


static int force_exchange_pseudodata_total_leaves(int segments);
static int force_exchange_pseudodata_preflight_local(int total_leaves);

int force_treebuild(int npart, struct unbind_data *mp)
{
    int flag;
    const bool preserve_shadow = (building_gravity_tree != 0 && mp == NULL && npart == NumPart);
    source_reach_map_invalidate();   /* until rebuilt below, symmetric exports use the node bound */
    mode_b_host_tree_invalidate(!preserve_shadow);   /* the canonical node topology is about to change */
    /* Adaptive LET foreign-arena retry: force_treebuild owns the rebuild loop (same
     * idiom as the TreeAllocFactor-overflow retry below). On a retryable LET overflow
     * we grow the adaptive floor and rebuild the whole tree from scratch -- the foreign
     * arena is contiguous inside Nodes_base, so growing it means reallocating + rebuilding.
     * One rebuild per ratchet event suffices (the in-call domain is fixed, so the rebuilt
     * LET needs the same capacity and the pad covers it); the bound is a backstop. */
    int let_retry = 0;
    const int LET_MAX_RETRY = 3;

    /* Retained attachment.  Particles drift across top-leaf boundaries between decompositions, so a
     * whole-tree rebuild that happens without one finds some of this rank's particles falling
     * geometrically in top-leaves another rank owns.  Bucketing them there detaches them: the
     * pseudo-particle exchange below overwrites those nodes, and the subtree holding them is left
     * unreachable from the root, so their mass enters no rank's multipole moments and the forces on
     * everything else are wrong by it.  They are kept under the top-leaf they hung from in the
     * standing tree instead.
     *
     * This runs here, before the loop, because it is the last point at which the standing tree still
     * exists: a retry frees the tree, taking Father[] and DomainNodeIndex with it.  Its result is
     * reused by every attempt -- positions, the top tree and the retained attachment do not change
     * while the build retries for a larger arena. */
    long crossed_local = 0, unrecovered_local = 0, outside_extent_local = 0;
    /* Whether THIS rank is building its whole local tree.  The test is rank-local -- a group tree the
       halo finder builds can happen to hold as many members as a rank has particles -- so the
       reduction below carries it too, and a build that is not the whole tree everywhere keeps nothing
       from this stage. */
    const int whole_tree_local = (mp == NULL && npart == NumPart) ? 1 : 0;
    long prep_failed_local = 0;
    if(whole_tree_local)
    {
        if(gpu_topology_prepare_retained_attachment(npart, force_tree_global_topology_valid(),
                                                    &crossed_local, &unrecovered_local, &outside_extent_local) != 0)
        {
            printf("force_treebuild: task %d could not prepare retained top-leaf attachments\n", ThisTask);
            endrun(91564);
            prep_failed_local = 1;
        }
    }
    else {gpu_topology_forget_prepared();}

    /* Globally-reduced answers, in one collective every rank reaches.  "Restore ownership" is a
       request the caller can honour with a repartition, and is raised only when there is something to
       restore: a build with no crossers needs nothing from the standing tree, which is why an ordinary
       build after a decomposition is unaffected.  "Unrecovered" is a valid standing tree that
       nevertheless cannot place a particle -- the tree and the particles disagree, and there is nothing
       to fall back to.  "prep_failed" drains a retained-attachment error cleanly before rebuilding. */
    long counts_local[5], counts_any[5];
    counts_local[0] = (crossed_local > 0 && !force_tree_global_topology_valid()) ? 1 : 0;
    counts_local[1] = unrecovered_local;
    counts_local[2] = whole_tree_local ? 0 : 1;
    counts_local[3] = outside_extent_local;
    counts_local[4] = prep_failed_local;
    MPI_Allreduce(counts_local, counts_any, 5, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
    if(counts_any[4] > 0)
    {
        gpu_topology_forget_prepared();
        gizmo_exit_bad_stop_if_requested("forcetree:prepare_retained_attachment");
        return 0;
    }
    if(counts_any[2] > 0)
    {
        gpu_topology_forget_prepared();   /* not the whole tree somewhere: this build keeps nothing */
    }
    else if(counts_any[3] > 0)
    {
        /* A particle has left the extent the domain was built on, so no key this build could form for it
           is right, and neither restoring ownership nor retaining attachments can fix that. */
        if(ThisTask == 0)
            {printf("Tree build: up to %ld particles per rank lie outside the extent the domain was built on; doing a full domain decomposition before building.\n", counts_any[3]); fflush(stdout);}
        gpu_topology_forget_prepared();
        return FORCE_TREE_NEEDS_DOMAIN_REBUILD;
    }
    else
    {
        if(counts_any[1] > 0 && unrecovered_local > 0)
        {
            /* Said only by the ranks that actually hold one; the others would print zeros and bury it.
               This one is worth reporting on its own: the standing tree was declared usable and then
               could not place a particle, so something about that declaration is wrong even though the
               state itself is repairable below. */
            printf("force_treebuild: task %d holds %ld particles whose standing-tree attachment cannot be "
                   "used -- it names no top-leaf this rank owns, or a top-leaf whose node lies outside the "
                   "tree -- from %ld that have crossed a top-leaf boundary. The tree and the particles "
                   "disagree.\n", ThisTask, unrecovered_local, crossed_local);
        }
        if(counts_any[0] > 0 || counts_any[1] > 0)
        {
            /* Both states have the same repair and it already exists: recomputing ownership from the
               particles' actual positions leaves every particle in a top-leaf its own rank owns, after
               which the build needs nothing from the standing tree at all.  Nothing has been freed or
               rebuilt yet, so the caller can do that and ask again; it stops only if the repair itself
               does not take. */
            gpu_topology_forget_prepared();
            return FORCE_TREE_NEEDS_OWNERSHIP_RESTORE;
        }
    }

    struct ForceTreeLeafChainGuard {
        ~ForceTreeLeafChainGuard() { gpu_topology_build_release_leaf_chain(); }
    } force_tree_leaf_chain_guard;
    (void) force_tree_leaf_chain_guard;

let_build_attempt:
    /* reset force_add_element insertion counter at each full build. */
    ForceAddElementToTree_CallsSinceBuild = 0;
    /* How many times the node arena may be GROWN for one build; the build that fails after the
     * last of those stops instead of growing again.  Each growth multiplies the arena by 1.15, so
     * this allows 5.4x, far more than a genuine shortfall has needed, while keeping the loop
     * finite.  Without a bound, a cause the arena cannot fix ratchets until the arena itself
     * cannot be allocated: 43 growths once took MaxNodes from 2.1e6 to 8.6e8, a 2.1 TB request. */
    const int TREEBUILD_MAX_NODE_RETRY = 12;
    int treebuild_node_retry = 0;
    do
    {
        Numnodestree = force_treebuild_single(npart, mp);
        MPI_Allreduce(&Numnodestree, &flag, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if(flag < 0 && flag != FORCE_TREEBUILD_OUT_OF_NODES)
        {
            /* A cause that reserving more nodes cannot address.  The rank that hit it has already
             * said which one; stop here rather than growing the arena against it.  Symmetric:
             * flag comes from the Allreduce, so every rank takes this branch together. */
            if(ThisTask == 0)
            {
                printf("The tree could not be built, for a reason that more tree nodes would not fix (see the failure\n"
                       "reported above). Not growing the node arena. Stopping.\n");
                fflush(stdout);
            }
            endrun(90000060);
            /* endrun only REQUESTS a stop; drain it here, because the finalize stages below index
             * the node array with Numnodestree, which is negative on a failed build.  Symmetric:
             * flag is the reduced value, so every rank reaches this branch with the same verdict. */
            gizmo_exit_bad_stop_if_requested("gravtree:treebuild");
            break;
        }
        if(flag == FORCE_TREEBUILD_OUT_OF_NODES && treebuild_node_retry >= TREEBUILD_MAX_NODE_RETRY)
        {
            if(ThisTask == 0)
            {
                printf("The tree still ran out of nodes after %d successive growths of the node arena, each 1.15x the\n"
                       "last (MaxNodes=%d now). The demand is outrunning the growth, so this is not a shortfall that a\n"
                       "further retry settles; running on more ranks or nodes reduces what each one has to hold. Stopping.\n",
                       treebuild_node_retry, MaxNodes);
                fflush(stdout);
            }
            endrun(90000061);
            gizmo_exit_bad_stop_if_requested("gravtree:treebuild");   /* as above: stop before the finalize stages read a negative node count */
            break;
        }
        if(flag == FORCE_TREEBUILD_OUT_OF_NODES)
        {
            treebuild_node_retry++;
            /* Grow the node arena by the same factor the ratchet applies, measured from the
               current allocation rather than re-derived from All.MaxPart: that keeps the retry
               on whatever basis this tree was sized from (the domain's local-particle cap for
               the gravity tree, All.MaxPart for the trees subfind builds over its own particle
               sets), so the ratcheted factor converges on the size the next build will ask for. */
            int maxnodes_grown = (int) (1.15 * (double) (MaxNodes - NTopnodes)) + NTopnodes;
            if(maxnodes_grown <= MaxNodes) {maxnodes_grown = MaxNodes + 1;}   /* integer truncation makes the 1.15x a no-op below 7 nodes; always make progress */
            force_treefree();
            if(ThisTask == 0) {printf("Increasing TreeAllocFactor=%g", All.TreeAllocFactor);}
            All.TreeAllocFactor *= 1.15;
            if(ThisTask == 0) {printf(" new value=%g\n", All.TreeAllocFactor);}
            force_treeallocate(maxnodes_grown, All.MaxPartExpandable, -1, building_gravity_tree ? force_tree_remembered_foreign_slots() : 0);
            /* drain a tree-alloc UVM OOM before force_treebuild_single re-runs on a NULL-based
             * tree. Symmetric: all ranks enter this block together (flag from Allreduce(MIN)). */
            gizmo_exit_bad_stop_if_requested("gravtree:treeallocate");
        }
    }
    while(flag == FORCE_TREEBUILD_OUT_OF_NODES);
    /* GPU finalize stage replaces force_update_node_recursive's
     * sibling/father/Father[] outputs.  Order matters:
     *   1. finalize_father: writes soa->father for all internal nodes
     *      (covers topnodes — emit_bfs only set inside-topleaf), and
     *      writes Father[i] for every particle child.  Must run before
     *      moment_refresh (which reads soa->father in its dependency walk).
     *   2. finalize_sibling: writes soa->sibling for all internal nodes.
     *      Must run before nextnode_thread (which reads soa->sibling).
     *   3. moment_refresh: writes moments + Extnodes/N_part/maxsoft/bitflags.
     *   4. nextnode_thread: writes nextnode + Nextnode[] from suns_backup.
     *   5. writeback_d_to_aos: pushes soa->sibling/father into AoS u.d for
     *      legacy CPU walks.  Clobbers u.suns via union, but suns_backup
     *      in SoA is the truth.  Runs last so prior steps reading SoA see
     *      consistent state.  topnode-range center/len was already
     *      pulled into SoA by gpu_nextnode_backup_suns inside
     *      force_treebuild_single. */
    /* The GPU tree-finalize steps below are rank-local; on failure they set
     * a soft bad-stop. Once a local stop is pending, skip all subsequent
     * dependent finalize calls so invalid state cannot flow into downstream
     * kernels (e.g. leaf_chain_materialize reading unthreaded Nextnode[]),
     * while every rank meets at the single collective treebuild:after_leaf_materialize
     * poll below before any downstream host/pseudo/LET work. */
    if(!gizmo_controlled_stop_local_reason() && gpu_topology_finalize_father(Numnodestree) != 0) {endrun(90000065);}
    /* Every further member of a multi-particle leaf takes the same father as its head. Must precede
     * the moment pass, which accumulates through Father[] one particle at a time. */
    if(!gizmo_controlled_stop_local_reason() && gpu_leaf_chain_assign_fathers() != 0) {endrun(90000081);}
    if(!gizmo_controlled_stop_local_reason() && gpu_topology_finalize_sibling(Numnodestree) != 0) {endrun(90000066);}
    /* Cover the retained particles' true positions.  gpu_topology_finalize_father above is what
     * establishes the particle Father[] links this walks, and the pseudo-particle exchange further
     * down is what carries a grown top-leaf length to the other ranks, so it belongs between them. */
    if(!gizmo_controlled_stop_local_reason() && gpu_topology_grow_retained_paths() != 0) {endrun(90000090);}
    /* GPU kernel resets the ephemeral fields for all
     * nodes.  On the CPU path FUNR does this work inline; on the GPU path
     * FUNR is retired so the kernel takes its place.  Replaces a
     * host loop over Numnodestree -- the worst sparse-active scaling. */
    if(!gizmo_controlled_stop_local_reason() && gpu_node_reset_ephemeral(Numnodestree) != 0) {endrun(90000067);}
    if(!gizmo_controlled_stop_local_reason() && gpu_moment_refresh(-1) != 0) {endrun(90000068);}
    if(!gizmo_controlled_stop_local_reason() && gpu_nextnode_thread() != 0) {endrun(90000069);}
    /* Link each multi-particle leaf's members now that its successor is known. ⛔ Must run BEFORE the
     * writeback and the tree export below: the export enumerates a leaf by following these links, so
     * exporting an unlinked leaf would ship its first particle and silently omit the rest. */
    if(!gizmo_controlled_stop_local_reason() && gpu_leaf_chain_materialize() != 0) {endrun(90000079);}
    if(!gizmo_controlled_stop_local_reason() && gpu_topology_writeback_d_to_aos(Numnodestree) != 0) {endrun(90000070);}
    /* Mode B: GPU moment refresh writes scalar hmax but not per-type bands;
     * re-seed those host-side now. MUST run AFTER gpu_topology_writeback_d_to_aos
     * because force_refresh_hmax_per_type_host's Step 3 propagation walks via
     * Nodes[no].u.d.father, which is only valid post-writeback (the SoA→AoS
     * writeback overwrites the union slot from the build-time u.suns layout). */
    if(!gizmo_controlled_stop_local_reason()) {
        force_refresh_hmax_per_type(Numnodestree, /*skip_internal_topnodes=*/1);
    }
    /* set TOPLEVEL/INTERNAL_TOPLEVEL/DEPENDS bitflags in SoA
     * (and mirror to AoS for force_exchange_pseudodata / force_treeupdate_pseudos
     * which still run on CPU). */
    if(!gizmo_controlled_stop_local_reason() && gpu_force_flag_localnodes() != 0) {endrun(90000071);}
    if(!gizmo_controlled_stop_local_reason()) {
        (void) force_exchange_pseudodata_preflight_local(force_exchange_pseudodata_total_leaves(All.DomainSegmentsPerRank));
    }
    gizmo_exit_bad_stop_if_requested("treebuild:after_leaf_materialize");
    /* Non-blocking overlap: post the pseudo-data Iallgathervs first, then run the
     * LET MPI round concurrently, then wait/unpack pseudo-data and resum.
     * LET pack reads only LOCAL Nodes/Extnodes (which are already valid from
     * gpu_moment_refresh above) and does not depend on foreign topleaves; so
     * the two MPI exchanges can overlap.  Latency drops from sum to max of
     * the two collectives' wall-times. */
    g_tree_lifetime_valid = 0;   /* a new tree: its horizon is computed by its first user (one collective) */
#ifdef TREE_IMPORTS_FOREIGN_SUBTREES
    tree_lifetime_compute();   /* the LET plans for it in every build; the source-reach map reuses it */
#endif
    force_exchange_pseudodata_issue();
    /* LET exchange returns a typed status + (on overflow) the foreign-node capacity the
     * receiver needed. The pseudodata Iallgatherv posted just above must still be
     * completed regardless, so no early return here. */
    long long foreign_needed = 0;
#ifdef TREE_IMPORTS_FOREIGN_SUBTREES
    let_exchange_status_t let_status = let_run_exchange(&foreign_needed);
#else
    let_exchange_status_t let_status = LET_OK;   /* no consumer of imported subtrees in this build */
#endif
    gpu_topology_build_release_leaf_chain();
    int pseudo_status = force_exchange_pseudodata_complete();

    /* Classify globally (worst status wins). A send-buffer malloc failure
     * (LET_PACK_OOM), a malformed exchange (LET_UNPACK_INTERNAL), or a pseudodata
     * failure are HARD -- graceful stop, no retry (a bigger arena cannot fix them).
     * A LET_OVERFLOW_RETRYABLE on any rank triggers an arena grow + full rebuild.
     * Deciding globally keeps every rank on the same path (downstream + retry are
     * collective). */
    long long flags_local[8], flags_any[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    flags_local[0] = (let_status == LET_OVERFLOW_RETRYABLE) ? 1LL : 0LL;
    flags_local[1] = ((let_status == LET_PACK_OOM) || (let_status == LET_COVER_OOM) || (let_status == LET_ARENA_SHORT) || (let_status == LET_FOREIGN_STORAGE_SHORT) || (let_status == LET_UNPACK_INTERNAL) || (pseudo_status != 0)) ? 1LL : 0LL;
    /* Whether this is a build over the whole particle set, for the integrity check at the end.
       It rides here rather than in its own reduction, and must be reduced UNCONDITIONALLY: the
       predicate is rank-local, and SUBFIND calls force_treebuild(NumPartGroup, NULL) after an
       exchange that leaves NumPart unequal across ranks, so testing it before deciding to
       communicate would have some ranks reduce while their peers did not, offsetting every later
       collective. Any rank answering "not the whole set" vetoes, hence MAX of the negation. */
    flags_local[2] = (mp == NULL && npart == NumPart) ? 0LL : 1LL;
    flags_local[3] = foreign_needed;
    /* The LET phase split rides the same reduction (slowest rank per phase, no collective of its own). */
#ifdef TREE_IMPORTS_FOREIGN_SUBTREES
    let_phase_report_local(&flags_local[4]);
#else
    flags_local[4] = flags_local[5] = flags_local[6] = flags_local[7] = 0;
#endif
    MPI_Allreduce(flags_local, flags_any, 8, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
    int overflow_any = (int) flags_any[0], hardfail_any = (int) flags_any[1], not_whole_tree_any = (int) flags_any[2];
    long long need_max = flags_any[3];

    if(hardfail_any)
    {
        /* Non-retryable. The failing rank records the cause; pseudodata failures
         * already soft-stopped in force_exchange_pseudodata_post() or _complete(). Skip the
         * foreign-moment scatter/finalize/resum; drains below at treebuild:let_or_pseudo_hardfail. */
        if(let_status == LET_PACK_OOM)
        {
            printf("LET wire OOM on rank %d: ran out of memory reserving ghost-import (LET) transport buffers "
                   "(the memory ledger's LET-wire 'failed' bytes shows how much). This configuration's ghost import "
                   "does not fit in node memory; feasible: fewer ranks/node, or lower resolution. Stopping cleanly.\n",
                   ThisTask);
            fflush(stdout);
        }
        /* LET_COVER_OOM, LET_ARENA_SHORT, and LET_FOREIGN_STORAGE_SHORT already reported themselves,
         * from the rank that actually failed and with the sizes involved, at the point the shortfall
         * was found. Every rank carries those statuses because the decision is collective, so anything
         * printed here would print NTask times and say nothing the failing rank has not said more precisely. */
        if(let_status == LET_PACK_OOM || let_status == LET_COVER_OOM || let_status == LET_ARENA_SHORT
           || let_status == LET_FOREIGN_STORAGE_SHORT || let_status == LET_UNPACK_INTERNAL) {endrun(90000072);}
        /* Globally agreed hard failure (after pseudo completion): drain the controlled stop
         * immediately so no caller (gravity, SUBFIND, two-point) sees a published valid tree. */
        gizmo_exit_bad_stop_if_requested("treebuild:let_or_pseudo_hardfail");
    }
    else if(overflow_any)
    {
        if(let_retry >= LET_MAX_RETRY)
        {
            /* Should not happen: one rebuild per ratchet suffices (fixed in-call domain
             * + 1.5x headroom). Each overflowing rank reports its own need, then stop.
             * Which rank is short is asked of the capacity itself: the exchange answers
             * whether ANY rank overflowed, so its status is the same on every rank and
             * cannot say who. */
            if(foreign_needed > (long long) MaxForeignNodes)
                printf("The foreign-node index range could not be made large enough in %d rebuilds on rank=%d: needed %lld nodes against a range of %d (local nodes %d). The range grows itself when an import does not fit, so reaching this means the demand outran it every time; running on more ranks or nodes reduces what each one imports. Stopping.\n",
                       LET_MAX_RETRY, ThisTask, foreign_needed, MaxForeignNodes, MaxNodes);
            fflush(stdout);
            endrun(90000062);   /* graceful drain; skip the foreign-moment steps */
            gizmo_exit_bad_stop_if_requested("treebuild:let_retry_exhausted");
        }
        else
        {
            /* Raise the index ceiling to the demand plus a pad, so one rebuild settles the retry
             * instead of ratcheting again on the next slightly larger step.  The pad is generous
             * on purpose: what it buys is four bytes per slot in Nextnode[], since the nodes
             * themselves are no longer sized from this ceiling but from this rank's own imports
             * (reserved at allocation, grown by force_tree_grow_foreign_storage).  A rebuild is far more expensive than the ints,
             * so the ceiling is the one place here worth being loose about.  The floor is monotone
             * and restart-persisted, which is now equally cheap for the same reason. */
            long long want = need_max + (long long) ceil(LET_FOREIGN_PAD_FRACTION * (double) need_max);
            if(want > RuntimeMinLETForeignNodes) {RuntimeMinLETForeignNodes = want;}
            if(ThisTask == 0)
                printf("LET foreign-node index range too small (needed up to %lld nodes); raising the ceiling to %lld and rebuilding the tree (retry %d/%d).\n",
                       need_max, RuntimeMinLETForeignNodes, let_retry + 1, LET_MAX_RETRY);
            fflush(stdout);
            let_retry++;
            int maxnodes_same = MaxNodes;   /* only the foreign floor grew; keep the local node sizing */
            force_treefree();
            force_treeallocate(maxnodes_same, All.MaxPartExpandable, -1, building_gravity_tree ? force_tree_remembered_foreign_slots() : 0);
            /* drain a tree-alloc UVM OOM before rebuilding on a NULL-based tree (symmetric) */
            gizmo_exit_bad_stop_if_requested("gravtree:treeallocate");
            goto let_build_attempt;   /* rebuild the whole tree with the larger arena */
        }
    }
    else
    {
        /* Success: foreign moments complete. Scatter AoS→SoA, finalize LET
         * completeness, then re-sum ancestor topnode moments. */
        int pseudo_ok = 1;
        if(gpu_scatter_pseudo_to_soa() != 0)    {endrun(90000073); pseudo_ok = 0;}
        if(pseudo_ok) {
#ifdef TREE_IMPORTS_FOREIGN_SUBTREES
            let_finalize_unredirected_foreign_topleaves();
            if(gizmo_controlled_stop_local_reason() != NULL) {pseudo_ok = 0;}
#endif
            if(pseudo_ok && gpu_topnode_moment_resum() != 0) {endrun(90000074); pseudo_ok = 0;}
        }
        /* Tree-integrity invariant (runs before publishing tree generation/validity).
           The root node's count is re-accumulated across foreign domains above, so after
           the resum it must equal the global particle number. A particle inserted under a
           top node owned by another task is detached and appears in NO rank's tree. */
        if(pseudo_ok && !not_whole_tree_any)
        {
            long long in_tree = (long long) Nodes[All.TreeNodeIndexBase].N_part;
            if(in_tree != (long long) All.TotNumPart)
            {
                if(ThisTask == 0)
                {
                    printf("STOP: tree integrity check failed: root node holds %lld particles, expected %lld. "
                           "Particles missing from the tree contribute to no rank's multipole moments, so the "
                           "forces on everything else are wrong by their mass. Stopping.\n",
                           in_tree, (long long) All.TotNumPart);
                    fflush(stdout);
                }
                endrun(90000102);
            }
        }
        /* Prepare host top-tree kick shadow for the upcoming generation BEFORE the
         * collective pre-publish stop poll so any host OOM drains cleanly before
         * publishing generation, reach map, or topology validity to callers. */
        if(pseudo_ok && !gizmo_controlled_stop_local_reason()) {
            force_kick_top_shadow_on_treebuild();
        }
        gizmo_exit_bad_stop_if_requested("treebuild:before_publish");
        g_force_treebuild_generation++;   /* topology + Father[] + node structure changed: before the map build, which reads the top-leaf map cached per generation */
        if(!not_whole_tree_any && pseudo_ok) {
            mode_b_host_tree_build();
            /* When host-resident storage has already engaged GravHostTreeView on an earlier
             * step, refresh it eagerly on every rank in parallel right after treebuild so the
             * first post-build tiny-N host gravity walk does not serialize rank-by-rank packs
             * into treeimbal. Never allocates new pinned memory on runs without host walks. */
            if(!gizmo_particle_storage_is_device_resident() && grav_host_tree_has_allocated_buffer()) {
                grav_host_tree_ensure_built(32);
            }
        }
        if(preserve_shadow && !not_whole_tree_any && pseudo_ok) {
            host_walk_shadow_validate_count(ghost_get_num_local());
        } else {
            host_walk_shadow_invalidate();
        }
        source_reach_map_build(!not_whole_tree_any && pseudo_ok);   /* closes the prior tree's gate account and arms the deferred post-density build */
#ifdef TREE_IMPORTS_FOREIGN_SUBTREES
        if(building_gravity_tree && !not_whole_tree_any)
        {
            /* Where the LET exchange of the gravity builds spends its time, per phase on its slowest rank. */
            static double let_phase_cum[3] = {0, 0, 0};
            static long long let_phase_builds = 0;
            for(int k = 0; k < 3; k++) {let_phase_cum[k] += 1.0e-6 * (double) flags_any[4 + k];}
            let_phase_builds++;
            PRINT_STATUS(" ..LET phases (slowest rank, s): setup %.3f pack %.3f exchange+install %.3f, open tests %lld; cumulative over %lld builds: %.2f %.2f %.2f",
                         1.0e-6 * (double) flags_any[4], 1.0e-6 * (double) flags_any[5], 1.0e-6 * (double) flags_any[6], flags_any[7],
                         let_phase_builds, let_phase_cum[0], let_phase_cum[1], let_phase_cum[2]);
        }
#endif
        if(building_gravity_tree && !not_whole_tree_any)
        {
            /* Track actual foreign-node demand cleanly without overshooting the live
             * allocation on a non-growing build (which previously triggered gratuitous
             * host+SoA reallocations on the very next lightweight domain decomposition).
             * Decay gently after sustained low demand so transient spikes aren't held forever. */
            if(foreign_needed > remembered_foreign_slots)
            {
                const long long by_quarter = (5 * remembered_foreign_slots + 3) / 4;
                long long next_rem = (foreign_needed > by_quarter) ? foreign_needed : by_quarter;
                if(AllocatedForeignNodes > 0 && foreign_needed <= (long long) AllocatedForeignNodes
                   && next_rem > (long long) AllocatedForeignNodes)
                {
                    next_rem = (long long) AllocatedForeignNodes;
                }
                remembered_foreign_slots = next_rem;
                remembered_foreign_low_streak = 0;
            }
            else if(remembered_foreign_slots > 0 && foreign_needed * 2LL < remembered_foreign_slots)
            {
                if(++remembered_foreign_low_streak >= 32)
                {
                    remembered_foreign_slots = (remembered_foreign_slots + foreign_needed) / 2;
                    remembered_foreign_low_streak = 0;
                }
            }
            else
            {
                remembered_foreign_low_streak = 0;
            }
        }
    }

    TimeOfLastTreeConstruction = All.Time;
    /* Only a whole-tree build leaves Father[] describing every local particle; a subset build writes
       links for its own members and leaves the rest at -1, which is no use as an attachment record.
       A whole-tree build whose retained stage was vetoed because some other rank was building a subset
       does not qualify either: its crossers went under foreign top-leaves, so its Father[] would send
       the next build's recovery to a leaf this rank does not own. */
    g_force_global_topology_valid = (whole_tree_local && counts_any[2] == 0) ? 1 : 0;
    return Numnodestree;
}



/*! Constructs the gravitational oct-tree.
 *
 *  The index convention for accessing tree nodes is the following: the
 *  indices 0...NumPart-1 reference single particles, the indices
 *  All.TreeNodeIndexBase.... All.TreeNodeIndexBase+nodes-1 reference tree nodes. `Nodes_base'
 *  points to the first tree node, while `nodes' is shifted such that
 *  nodes[All.TreeNodeIndexBase] gives the first tree node. Finally, node indices
 *  with values 'All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes' and larger indicate "pseudo
 *  particles", i.e. multipole moments of top-level nodes that lie on
 *  different CPUs. If such a node needs to be opened, the corresponding
 *  particle must be exported to that CPU. The 'Extnodes' structure
 *  parallels that of 'Nodes'. Its information is only needed for the hydro
 *  part of the computation. (The data is split onto these two structures
 *  as a tuning measure.  If it is merged into 'Nodes' a somewhat bigger
 *  size of the nodes also for gravity would result, which would reduce
 *  cache utilization slightly.
 */
/* What gpu_topology_emit_bfs's nonzero codes mean, so a failure says which one happened instead
 * of printing a bare number the reader has to go and look up. */
static const char *force_emit_bfs_reason(int rc)
{
    switch(rc)
    {
        case 1:  return "the node arena overflowed";
        case 3: return "a build allocation had already failed, or the leaves needing a member list did not fit the room reserved for them";
        case 4:  return "the breadth-first emit hit its depth guard, so some node would not subdivide";
        default: return "an unrecognised failure";
    }
}

/* Cached relative top-tree skeleton keyed on (TopNodes epoch, NTopnodes, NTopleaves, DomainLen,
 * DomainCenter): eliminates 500k+ serial recursive peano_hilbert_key() calls in
 * force_create_empty_nodes() on every non-full-decomp rebuild and lightweight domain repartition.
 * All stored node indices are relative to All.TreeNodeIndexBase so arena base changes restore
 * cleanly; pseudo-particle links are still recomputed every build in force_insert_pseudo_particles(). */
struct CachedTopTreeNode {
    MyFloat len;
    MyFloat center[3];
    int suns_rel[8];
};
static struct {
    int valid;
    uint64_t epoch;
    int n_topnodes;
    int n_topleaves;
    double domain_len;
    double domain_center[3];
    int numnodes;
    int last_di_valid;
    uint64_t last_di_epoch;
    int last_di_ntopleaves;
    int last_di_base;
    std::vector<CachedTopTreeNode> nodes;
    std::vector<int> topnode_rel;
    std::vector<int> domain_idx_rel;
} g_toptree_skel_cache = {0, 0, 0, 0, 0.0, {0.0, 0.0, 0.0}, 0, 0, 0, 0, 0, {}, {}, {}};

static void force_toptree_skel_cache_release(void)
{
    g_toptree_skel_cache.valid = 0;
    g_toptree_skel_cache.epoch = 0;
    g_toptree_skel_cache.n_topnodes = 0;
    g_toptree_skel_cache.n_topleaves = 0;
    g_toptree_skel_cache.numnodes = 0;
    g_toptree_skel_cache.last_di_valid = 0;
    g_toptree_skel_cache.last_di_epoch = 0;
    g_toptree_skel_cache.last_di_ntopleaves = 0;
    g_toptree_skel_cache.last_di_base = 0;
    std::vector<CachedTopTreeNode>().swap(g_toptree_skel_cache.nodes);
    std::vector<int>().swap(g_toptree_skel_cache.topnode_rel);
    std::vector<int>().swap(g_toptree_skel_cache.domain_idx_rel);
}

int force_treebuild_single(int npart, struct unbind_data *mp)
{
    int i, j, k, subnode = 0, shift, parent, numnodes, rep, nfree, th, nn, no;
    struct NODE *nfreep;
    MyFloat lenhalf;
    peanokey key, morton, th_key, *morton_list;
    
    nlr_mode_d_packet_tree_rebuilt();   /* every build, in place or not: the packet walk's top-level order is recomputed */
    gx_top_leaf_map_tree_rebuilt();     /* and Mode D's top-leaf map is rebuilt on its next use */
    gpu_topology_invalidate_bfs_levels();
    /* create an empty root node + top-level tree skeleton (either from the epoch-keyed
     * relative cache via OpenMP or via recursive force_create_empty_nodes() on cache miss). */
    const int base = All.TreeNodeIndexBase;
    const uint64_t tn_epoch = gpu_peano_walk_topnodes_epoch();
    const int skel_hit = (g_toptree_skel_cache.valid
                          && g_toptree_skel_cache.epoch == tn_epoch
                          && g_toptree_skel_cache.n_topnodes == NTopnodes
                          && g_toptree_skel_cache.n_topleaves == NTopleaves
                          && g_toptree_skel_cache.domain_len == DomainLen
                          && g_toptree_skel_cache.domain_center[0] == DomainCenter[0]
                          && g_toptree_skel_cache.domain_center[1] == DomainCenter[1]
                          && g_toptree_skel_cache.domain_center[2] == DomainCenter[2]
                          && g_toptree_skel_cache.numnodes > 0
                          && g_toptree_skel_cache.numnodes < MaxNodes) ? 1 : 0;
    if(skel_hit)
    {
        const int n_skel = g_toptree_skel_cache.numnodes;
        const CachedTopTreeNode *src_nodes = g_toptree_skel_cache.nodes.data();
        const int *src_tn = g_toptree_skel_cache.topnode_rel.data();
        const int *src_di = g_toptree_skel_cache.domain_idx_rel.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_skel))
#endif
        for(int k = 0; k < n_skel; k++)
        {
            struct NODE *nd = &Nodes[base + k];
            nd->len = src_nodes[k].len;
            nd->center = {src_nodes[k].center[0], src_nodes[k].center[1], src_nodes[k].center[2]};
            for(int s = 0; s < 8; s++)
            {
                const int rel = src_nodes[k].suns_rel[s];
                nd->u.suns[s] = (rel >= 0) ? (base + rel) : -1;
            }
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopnodes))
#endif
        for(int t = 0; t < NTopnodes; t++) {TopNodeNodeIndex[t] = base + src_tn[t];}
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopleaves))
#endif
        for(int l = 0; l < NTopleaves; l++) {DomainNodeIndex[l] = base + src_di[l];}
        numnodes = n_skel;
        nfree = base + n_skel;
        nfreep = &Nodes[nfree];
        if(!(g_toptree_skel_cache.last_di_valid
             && g_toptree_skel_cache.last_di_epoch == tn_epoch
             && g_toptree_skel_cache.last_di_ntopleaves == NTopleaves
             && g_toptree_skel_cache.last_di_base == base))
        {
            gpu_peano_walk_mark_domain_idx_dirty();
            g_toptree_skel_cache.last_di_valid = 1;
            g_toptree_skel_cache.last_di_epoch = tn_epoch;
            g_toptree_skel_cache.last_di_ntopleaves = NTopleaves;
            g_toptree_skel_cache.last_di_base = base;
        }
    }
    else
    {
        nfree = base;        /* index of first free node */
        nfreep = &Nodes[nfree];    /* select first node */
        nfreep->len = DomainLen;
        nfreep->center = {(MyFloat)DomainCenter[0], (MyFloat)DomainCenter[1], (MyFloat)DomainCenter[2]};
        for(j = 0; j < 8; j++) {nfreep->u.suns[j] = -1;}
        numnodes = 1;
        nfreep++;
        nfree++;

        /* Root topnode 0 maps to the root tree node All.TreeNodeIndexBase; children are mapped
         * inside the recursion (top-leaf router geometry SSOT, H0). */
        TopNodeNodeIndex[0] = base;
        if(TopNodes[0].Daughter < 0) {
            /* Degenerate root-is-leaf (single top-cell): the recursion below sets no
             * children, so set the leaf's DomainNodeIndex explicitly to keep both maps
             * complete + consistent. */
            DomainNodeIndex[TopNodes[0].Leaf] = base;
        }
        if(force_create_empty_nodes(base, 0, 1, 0, 0, 0, &numnodes, &nfree) < 0) {return FORCE_TREEBUILD_OUT_OF_NODES;}
        gpu_peano_walk_mark_domain_idx_dirty();
        /* H0 post-build validation: every topnode must map to a valid Nodes[] slot. */
        {
            const int node_lo = base, node_hi = base + MaxNodes;
            for(int tnchk = 0; tnchk < NTopnodes; tnchk++) {
                if(TopNodeNodeIndex[tnchk] < node_lo || TopNodeNodeIndex[tnchk] >= node_hi) {
                    printf("force_treebuild: TopNodeNodeIndex[%d]=%d out of range [%d,%d) (NTopnodes=%d) — top-leaf router map incomplete\n",
                           tnchk, TopNodeNodeIndex[tnchk], node_lo, node_hi, NTopnodes);
                    endrun(91561);
                }
            }
        }
        /* Populate relative top-tree skeleton cache for subsequent rebuilds on the same TopNodes epoch. */
        if(numnodes > 0 && NTopnodes > 0 && NTopleaves > 0)
        {
            try
            {
                g_toptree_skel_cache.valid = 0;
                g_toptree_skel_cache.nodes.resize((size_t) numnodes);
                g_toptree_skel_cache.topnode_rel.resize((size_t) NTopnodes);
                g_toptree_skel_cache.domain_idx_rel.resize((size_t) NTopleaves);
                CachedTopTreeNode *dst_nodes = g_toptree_skel_cache.nodes.data();
                int *dst_tn = g_toptree_skel_cache.topnode_rel.data();
                int *dst_di = g_toptree_skel_cache.domain_idx_rel.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, numnodes))
#endif
                for(int k = 0; k < numnodes; k++)
                {
                    const struct NODE *nd = &Nodes[base + k];
                    dst_nodes[k].len = nd->len;
                    dst_nodes[k].center[0] = nd->center[0];
                    dst_nodes[k].center[1] = nd->center[1];
                    dst_nodes[k].center[2] = nd->center[2];
                    for(int s = 0; s < 8; s++)
                    {
                        const int sun = nd->u.suns[s];
                        dst_nodes[k].suns_rel[s] = (sun >= base) ? (sun - base) : -1;
                    }
                }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopnodes))
#endif
                for(int t = 0; t < NTopnodes; t++) {dst_tn[t] = TopNodeNodeIndex[t] - base;}
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopleaves))
#endif
                for(int l = 0; l < NTopleaves; l++) {dst_di[l] = DomainNodeIndex[l] - base;}
                g_toptree_skel_cache.epoch = tn_epoch;
                g_toptree_skel_cache.n_topnodes = NTopnodes;
                g_toptree_skel_cache.n_topleaves = NTopleaves;
                g_toptree_skel_cache.domain_len = DomainLen;
                g_toptree_skel_cache.domain_center[0] = DomainCenter[0];
                g_toptree_skel_cache.domain_center[1] = DomainCenter[1];
                g_toptree_skel_cache.domain_center[2] = DomainCenter[2];
                g_toptree_skel_cache.numnodes = numnodes;
                g_toptree_skel_cache.last_di_valid = 1;
                g_toptree_skel_cache.last_di_epoch = tn_epoch;
                g_toptree_skel_cache.last_di_ntopleaves = NTopleaves;
                g_toptree_skel_cache.last_di_base = base;
                g_toptree_skel_cache.valid = 1;
            }
            catch(const std::bad_alloc &)
            {
                force_toptree_skel_cache_release();
            }
        }
    }
    /* if a high-resolution region in a global tree is used, we need to generate an additional set empty nodes to make sure that we have a complete top-level tree for the high-resolution inset */

    /* GPU tree-build replaces the per-particle CPU
     * insertion loop for inside-topleaf topology.  Order on GPU compile:
     *   1. force_insert_pseudo_particles (modifies foreign-topleaf u.suns).
     *   2. Acquire SoA + Peano-walk mirrors.
     *   3. gpu_topology_build_data_path: per-particle Peano walk + Morton
     *      sort within each topleaf.
     *   4. gpu_topology_emit_bfs: BFS from each topleaf root, emits
     *      inside-topleaf internal-node topology into SoA suns_backup,
     *      center, len, father.
     *   5. Writeback inside-topleaf range [topnode_end..numnodes) AoS
     *      center and len (topnodes [0..topnode_end) already hold exact
     *      geometry in AoS, and no consumer reads AoS u.suns before
     *      gpu_topology_writeback_d_to_aos overwrites u.d).  Needed because
     *      gpu_moment_refresh's mr_writeback_node_ mirrors Nodes_base[k].len
     *      back into SoA.
     *
     * On overflow (rc=1), return -1 so force_treebuild's outer loop grows
     * TreeAllocFactor and retries -- same contract as the CPU path. */
    {
        force_insert_pseudo_particles();

        /* the old mark_all_dirty + acquire pair triggered seed_full_
         * to copy AoS topnode center/len into SoA before BFS.  That seeding now
         * happens inside gpu_nextnode_backup_suns below (single GPU kernel reads
         * UVM AoS, writes SoA suns_backup + center + len for [0..numnodes)). */
        if(gpu_peano_walk_acquire() != 0)
        {
            printf("force_treebuild_single: rank %d could not acquire the peano-walk mirrors. That is an allocation\n"
                   "or upload failure, not a shortage of tree nodes, so the build is not retried with a larger node arena.\n", ThisTask);
            fflush(stdout);
            return FORCE_TREEBUILD_HARD_FAILURE;
        }
        /* Snapshot topnode u.suns -> SoA suns_backup.  At this point u.suns
         * for intermediate topnodes is populated by force_create_empty_nodes;
         * force_insert_pseudo_particles set u.suns[0] for foreign topleafs;
         * local topleaf u.suns are uninitialized (BFS will overwrite their
         * suns_backup entries with the local particle subtree topology). */
        gpu_nextnode_backup_suns(numnodes);
        /* It reports an allocation failure by invalidating the SoA and requesting a stop, and it returns
         * void.  Reading that here names the real site: otherwise the first symptom is the topology emit
         * finding a null SoA, which reads as a topology fault rather than as running out of memory. */
        if(!gpu_gravity_tree_valid())
        {
            printf("force_treebuild_single: rank %d could not allocate the tree SoA for %d nodes. That is an\n"
                   "allocation failure, not a shortage of tree nodes, so the build is not retried larger.\n", ThisTask, numnodes);
            fflush(stdout);
            return FORCE_TREEBUILD_HARD_FAILURE;
        }

        if(gpu_topology_build_data_path(npart, mp) != 0)
        {
            printf("force_treebuild_single: rank %d could not build the topology data path -- an allocation failure,\n"
                   "a key/top-tree disagreement, or a missing DomainTask mirror; the site above says which. None of\n"
                   "them is a shortage of tree nodes, so the build is not retried with a larger node arena.\n", ThisTask);
            fflush(stdout);
            return FORCE_TREEBUILD_HARD_FAILURE;
        }
        int new_numnodes = numnodes;
        int rc = gpu_topology_emit_bfs(numnodes, &new_numnodes);
        if(rc == 1) {return FORCE_TREEBUILD_OUT_OF_NODES;}   /* the one cause a larger node arena fixes */
        if(rc != 0) {
            printf("force_treebuild_single: the topology emit failed on rank %d (rc=%d): %s. A larger node arena\n"
                   "does not address that, so the build is not retried.\n", ThisTask, rc, force_emit_bfs_reason(rc));
            fflush(stdout);
            return FORCE_TREEBUILD_HARD_FAILURE;
        }
        int topnode_end = numnodes;
        numnodes = new_numnodes;

        /* Writeback GPU-built center/len for the newly emitted BFS nodes
         * [topnode_end..numnodes) to AoS Nodes_base (topnodes [0..topnode_end)
         * already carry exact center/len from force_create_empty_nodes, and
         * u.suns is unused now that force_update_node_recursive is retired).
         * Must run before gpu_moment_refresh, whose mr_writeback_node_ reads
         * Nodes_base[k].len. */
        if(gpu_topology_writeback_to_aos(topnode_end, numnodes) != 0)
        {
            printf("force_treebuild_single: rank %d could not write the built topology back to the node array.\n"
                   "That is not a shortage of tree nodes, so the build is not retried larger.\n", ThisTask);
            fflush(stdout);
            return FORCE_TREEBUILD_HARD_FAILURE;
        }
    }

    /* now compute the multipole moments recursively */
    last = -1;
    /* force_update_node_recursive retired on GPU build.  The GPU
     * finalize stage in force_treebuild (gpu_topology_finalize_father,
     * gpu_topology_finalize_sibling, gpu_moment_refresh, gpu_nextnode_thread)
     * now produces all of FUNR's outputs (sibling, father, Father[], moments,
     * nextnode).  The Nextnode[last]=-1 tail fixup is redundant: sibling
     * for the root is -1, which propagates through the DFS chain in
     * gpu_nextnode_thread to give the last DFS particle Nextnode[] = -1
     * automatically.  The second gpu_nextnode_backup_suns is removed too:
     * snapshot #1 (in the GPU build block above) plus emit_bfs's direct
     * SoA writes give complete suns_backup coverage, and nothing clobbers
     * AoS u.suns until gpu_topology_writeback_d_to_aos at the very end of
     * force_treebuild (by which point all SoA readers are done). */

    return numnodes;
}



/*! This function recursively creates a set of empty tree nodes which
 *  corresponds to the top-level tree for the domain grid. This is done to
 *  ensure that this top-level tree is always "complete" so that we can easily
 *  associate the pseudo-particles of other CPUs with tree-nodes at a given
 *  level in the tree, even when the particle population is so sparse that
 *  some of these nodes are actually empty.
 */
static inline int force_init_empty_child_node(int parent_no, int parent_top, int bits,
                                              peano1D x, peano1D y, peano1D z,
                                              int i, int j, int k, int child_no)
{
    const int sub = 7 & peano_hilbert_key((x << 1) + i, (y << 1) + j, (z << 1) + k, bits);
    const int count = i + 2 * j + 4 * k;
    const int child_top = TopNodes[parent_top].Daughter + sub;

    Nodes[parent_no].u.suns[count] = child_no;

    /* H0 (top-leaf router geometry SSOT): map this child topnode
     * (PH offset Daughter+sub) to the physical Nodes[] slot (child_no)
     * whose exact center/len is set just below. NOTE the topnode child
     * offset `sub` is Peano-Hilbert while the Nodes suns index `count`
     * is Morton i+2j+4k — they differ, so the router reads geometry via this map. */
    TopNodeNodeIndex[child_top] = child_no;

    const MyFloat lenhalf = 0.25 * Nodes[parent_no].len;
    Nodes[child_no].len = 0.5 * Nodes[parent_no].len;
    Nodes[child_no].center[0] = Nodes[parent_no].center[0] + (2 * i - 1) * lenhalf;
    Nodes[child_no].center[1] = Nodes[parent_no].center[1] + (2 * j - 1) * lenhalf;
    Nodes[child_no].center[2] = Nodes[parent_no].center[2] + (2 * k - 1) * lenhalf;

    for(int n = 0; n < 8; n++) {Nodes[child_no].u.suns[n] = -1;}

    if(TopNodes[child_top].Daughter == -1)
    {
        DomainNodeIndex[TopNodes[child_top].Leaf] = child_no;
        if(TopNodeNodeIndex[child_top] != DomainNodeIndex[TopNodes[child_top].Leaf])
        {
            printf("force_create_empty_nodes: TopNodeNodeIndex/DomainNodeIndex mismatch "
                   "(child topnode %d, leaf %d)\n", child_top, TopNodes[child_top].Leaf);
            endrun(91560);
        }
    }
    return child_top;
}

static int force_create_empty_nodes_serial(int no, int topnode, int bits, peano1D x, peano1D y, peano1D z, int *nodecount,
                                           int *nextfree)
{
    int i, j, k;

    if(TopNodes[topnode].Daughter >= 0)
    {
        for(i = 0; i < 2; i++)
            for(j = 0; j < 2; j++)
                for(k = 0; k < 2; k++)
                {
                    const int child_no = *nextfree;
                    const int child_top = force_init_empty_child_node(no, topnode, bits, x, y, z, i, j, k, child_no);

                    *nextfree = *nextfree + 1;
                    *nodecount = *nodecount + 1;

                    if((*nodecount) >= MaxNodes)
                    {
                        printf("task %d: maximum number MaxNodes=%d of tree-nodes reached."
                               "MaxTopNodes=%d NTopnodes=%d NTopleaves=%d nodecount=%d\n",
                               ThisTask, MaxNodes, MaxTopNodes, NTopnodes, NTopleaves, *nodecount);
                        printf("in create empty nodes\n");
                        if(All.TreeAllocFactor > 5.0)
                        {
                            dump_particles();
                            endrun(11);
                        }
                        return -1; /* signal to caller to retry with larger TreeAllocFactor */
                    }

                    if(force_create_empty_nodes_serial(child_no, child_top,
                                                       bits + 1, 2 * x + i, 2 * y + j, 2 * z + k, nodecount, nextfree) < 0)
                        return -1;
                }
    }
    return 0;
}

int force_create_empty_nodes(int no, int topnode, int bits, peano1D x, peano1D y, peano1D z, int *nodecount,
                              int *nextfree)
{
#ifdef _OPENMP
    /* Depth-2 parallel top-tree materialization: precompute exact TopNodes subtree sizes
     * so every depth-2 subtree (up to 64 independent branches) gets its exact deterministic
     * [nextfree_start, nodecount_start] offset — bit-for-bit identical Nodes[] slots to
     * serial DFS while parallelizing peano_hilbert_key() across OpenMP threads. */
    if(topnode == 0 && bits == 1 && TopNodes[0].Daughter >= 0 && NTopnodes >= 4096
       && gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopnodes))
    {
        std::vector<int> desc_cnt;
        bool prep_ok = true;
        try { desc_cnt.assign((size_t) NTopnodes, 0); }
        catch(const std::bad_alloc &) { prep_ok = false; }
        if(prep_ok)
        {
            for(int t = NTopnodes - 1; t >= 0; t--)
            {
                const int d = TopNodes[t].Daughter;
                if(d >= 0)
                {
                    if(d <= t || d + 7 >= NTopnodes) {prep_ok = false; break;}
                    int sum = 8;
                    for(int s = 0; s < 8; s++) {sum += desc_cnt[(size_t)(d + s)];}
                    desc_cnt[(size_t) t] = sum;
                }
            }
        }
        /* Only take parallel path when entire top-tree strictly fits below MaxNodes (so any
         * MaxNodes overflow runs the exact serial path with identical diagnostic & retry). */
        if(prep_ok && desc_cnt[0] == NTopnodes - 1 && (long long)(*nodecount) + (long long) desc_cnt[0] < (long long) MaxNodes)
        {
            struct EmptySubtreeTask {
                int no, topnode, bits, nc_start, nf_start;
                peano1D x, y, z;
            };
            EmptySubtreeTask tasks[64];
            int ntasks = 0;
            int cur_nc = *nodecount;
            int cur_nf = *nextfree;

            for(int i1 = 0; i1 < 2; i1++)
                for(int j1 = 0; j1 < 2; j1++)
                    for(int k1 = 0; k1 < 2; k1++)
                    {
                        const int c1_no = cur_nf++;
                        cur_nc++;
                        const int c1_top = force_init_empty_child_node(no, topnode, bits, x, y, z, i1, j1, k1, c1_no);
                        if(TopNodes[c1_top].Daughter >= 0)
                        {
                            const peano1D x1 = 2 * x + i1, y1 = 2 * y + j1, z1 = 2 * z + k1;
                            for(int i2 = 0; i2 < 2; i2++)
                                for(int j2 = 0; j2 < 2; j2++)
                                    for(int k2 = 0; k2 < 2; k2++)
                                    {
                                        const int c2_no = cur_nf++;
                                        cur_nc++;
                                        const int c2_top = force_init_empty_child_node(c1_no, c1_top, bits + 1, x1, y1, z1, i2, j2, k2, c2_no);
                                        const int sub_sz = desc_cnt[(size_t) c2_top];
                                        if(sub_sz > 0)
                                        {
                                            tasks[ntasks++] = {c2_no, c2_top, bits + 2, cur_nc, cur_nf,
                                                               2 * x1 + i2, 2 * y1 + j2, 2 * z1 + k2};
                                            cur_nc += sub_sz;
                                            cur_nf += sub_sz;
                                        }
                                    }
                        }
                    }

            int any_err = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(|:any_err)
            for(int ti = 0; ti < ntasks; ti++)
            {
                int loc_nc = tasks[ti].nc_start;
                int loc_nf = tasks[ti].nf_start;
                if(force_create_empty_nodes_serial(tasks[ti].no, tasks[ti].topnode, tasks[ti].bits,
                                                   tasks[ti].x, tasks[ti].y, tasks[ti].z, &loc_nc, &loc_nf) < 0)
                {
                    any_err = 1;
                }
            }
            *nodecount = cur_nc;
            *nextfree  = cur_nf;
            return any_err ? -1 : 0;
        }
    }
#endif
    return force_create_empty_nodes_serial(no, topnode, bits, x, y, z, nodecount, nextfree);
}



/*! this function inserts pseudo-particles which will represent the mass
 *  distribution of the other CPUs. Initially, the mass of the
 *  pseudo-particles is set to zero, and their coordinate is set to the
 *  center of the domain-cell they correspond to. These quantities will be
 *  updated later on.
 */
void force_insert_pseudo_particles(void)
{
    const int pseudo_base = All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes;
    const int ntl = NTopleaves;
    const int me = ThisTask;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, ntl))
#endif
    for(int i = 0; i < ntl; i++)
    {
        if(DomainTask[i] != me)
            Nodes[DomainNodeIndex[i]].u.suns[0] = pseudo_base + i;    /* pseudo-particles live above the foreign-node range */
    }
}






/*! Pseudo-particle exchange wire format.  Lifted to file scope so
 *  the issue/complete halves of force_exchange_pseudodata can share the type
 *  across the LET overlap window. */
struct DomainNODE
    {
        Vec3<MyFloat> s;
        Vec3<MyFloat> vs;
        MyFloat mass;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
        MyFloat gasmass;
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
        MyFloat dustmass;
#endif
        MyFloat hmax;
        MyFloat hmax_per_type[6];   /* cross-rank per-type h band (mirror of Extnodes.hmax_per_type) */
        /* The owner's sidelength for this top-leaf.  Every rank builds the top tree to the same
           nominal geometry, but the owner may have grown this leaf to cover a particle it kept there
           after the particle drifted out of the leaf's nominal cube.  That growth is not a function of
           anything else on the wire -- unlike the drift growth, which every rank reproduces from vmax
           by the same rule -- so without it a remote walk can accept the nominal box and be wrong. */
        MyFloat len;
        MyFloat vmax;
        MyFloat divVmax;
        long N_part;
        MyFloat maxsoft;
#ifdef COSMIC_RAY_SUBGRID_LEBRON
        MyFloat cr_injection;
#endif
#ifdef RT_USE_GRAVTREE
        MyFloat stellar_lum[N_RT_FREQ_BINS];
#ifdef CHIMES_STELLAR_FLUXES
        double chimes_stellar_lum_G0[CHIMES_LOCAL_UV_NBINS];
        double chimes_stellar_lum_ion[CHIMES_LOCAL_UV_NBINS];
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
        Vec3<MyFloat> rt_source_lum_s;
        Vec3<MyFloat> rt_source_lum_vs;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
        SymmetricTensor2<MyFloat> tidal_tensorps_prevstep;
#endif
#ifdef DM_SCALARFIELD_SCREENING
        Vec3<MyFloat> s_dm;
        Vec3<MyFloat> vs_dm;
        MyFloat mass_dm;
#endif
        unsigned int bitflags;
#ifdef PAD_STRUCTURES
        int pad[3];
#endif
    };

#if defined(SINK_CALC_DISTANCES) || defined(SINK_PHOTONMOMENTUM)
/* Sparse side-stream record for top-leaves with non-default sink moments:
 * avoids shipping 64-120 B of sink fields on >99.9% of dark top-leaves while
 * preserving value-identical unpacked Nodes[] moments across all configs. */
struct DomainSINK
    {
        int leaf_idx;
#ifdef SINK_PHOTONMOMENTUM
        MyFloat sink_lum;
        Vec3<MyFloat> sink_lum_grad;
#endif
#ifdef SINK_CALC_DISTANCES
        MyFloat sink_mass;
        Vec3<MyFloat> sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
        int N_SINK;
        Vec3<MyFloat> sink_vel;
#ifdef SPECIAL_POINT_MOTION
        Vec3<MyFloat> sink_acc;
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
        MyFloat MaxFeedbackVel;
#endif
#endif
#endif
    };

static inline bool domain_sink_is_default(const struct NODE &nd)
{
#ifdef SINK_PHOTONMOMENTUM
    if(nd.sink_lum != (MyFloat)0 || nd.sink_lum_grad[0] != (MyFloat)0
       || nd.sink_lum_grad[1] != (MyFloat)0 || nd.sink_lum_grad[2] != (MyFloat)1) {return false;}
#endif
#ifdef SINK_CALC_DISTANCES
    if(nd.sink_mass != (MyFloat)0 || nd.sink_pos[0] != (MyFloat)0
       || nd.sink_pos[1] != (MyFloat)0 || nd.sink_pos[2] != (MyFloat)0) {return false;}
#if defined(SINK_NODE_MOTION_TRACKED)
    if(nd.N_SINK != 0 || nd.sink_vel[0] != (MyFloat)0
       || nd.sink_vel[1] != (MyFloat)0 || nd.sink_vel[2] != (MyFloat)0) {return false;}
#ifdef SPECIAL_POINT_MOTION
    if(nd.sink_acc[0] != (MyFloat)0 || nd.sink_acc[1] != (MyFloat)0
       || nd.sink_acc[2] != (MyFloat)0) {return false;}
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
    if(nd.MaxFeedbackVel != (MyFloat)0) {return false;}
#endif
#endif
#endif
    return true;
}

static inline void domain_sink_set_default(struct NODE &nd)
{
#ifdef SINK_PHOTONMOMENTUM
    nd.sink_lum = (MyFloat)0;
    nd.sink_lum_grad = Vec3<MyFloat>{(MyFloat)0, (MyFloat)0, (MyFloat)1};
#endif
#ifdef SINK_CALC_DISTANCES
    nd.sink_mass = (MyFloat)0;
    nd.sink_pos = Vec3<MyFloat>{};
#if defined(SINK_NODE_MOTION_TRACKED)
    nd.N_SINK = 0;
    nd.sink_vel = Vec3<MyFloat>{};
#ifdef SPECIAL_POINT_MOTION
    nd.sink_acc = Vec3<MyFloat>{};
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
    nd.MaxFeedbackVel = (MyFloat)0;
#endif
#endif
#endif
}

static std::vector<struct DomainSINK> pseudo_sink_local_pending;
static std::vector<struct DomainSINK> pseudo_sink_global_pending;
static int pseudo_sink_valid_pending = 0;
#endif

/*! State shared between force_exchange_pseudodata_post() and ..._complete().
 *  In the tree build, let_run_exchange runs between the two, concurrently with
 *  the nonblocking pseudodata all-gather. */
static struct DomainNODE *DomainMoment_pending = NULL;
static MPI_Request pseudo_request_pending = MPI_REQUEST_NULL;
static int *pseudo_elem_offset_pending = NULL;
static int *pseudo_recvcounts_pending = NULL;
static int *pseudo_recvoffset_pending = NULL;
static int  pseudo_segments_pending = 0;

/* Non-blocking stepped recursive-doubling state for power-of-2 dense pseudodata
 * exchanges (>4 MiB, <=1 GiB). Uses zero dynamic memory (reads contiguous offsets
 * directly from pseudo_elem_offset_pending and keeps at most 2 static MPI_Requests
 * per hop on dedicated TAG_PSEUDO_RD) so the 50-230 MB DomainNODE exchange overlaps
 * let_run_exchange() cleanly while avoiding Cray MPICH MPI_Iallgatherv issues. */
static int          pseudo_rd_active = 0;
static unsigned int pseudo_rd_mask = 0;
static uint64_t     pseudo_rd_total_bytes = 0;
static int          pseudo_rd_nreqs = 0;
static MPI_Request  pseudo_rd_reqs[2] = {MPI_REQUEST_NULL, MPI_REQUEST_NULL};

static inline uint64_t pseudo_rd_byte_off(int rank_idx)
{
    if(rank_idx >= NTask) {return pseudo_rd_total_bytes;}
    return (uint64_t) pseudo_elem_offset_pending[rank_idx] * (uint64_t) sizeof(struct DomainNODE);
}

static void pseudo_rd_post_hop(unsigned int mask)
{
    pseudo_rd_nreqs = 0;
    const int peer    = (int) ((unsigned int) ThisTask ^ mask);
    const int my_lo   = (int) ((unsigned int) ThisTask & ~(mask - 1U));
    const int my_hi   = my_lo + (int) mask;
    const int peer_lo = (int) ((unsigned int) peer & ~(mask - 1U));
    const int peer_hi = peer_lo + (int) mask;
    const uint64_t send_off = pseudo_rd_byte_off(my_lo);
    const uint64_t send_len = pseudo_rd_byte_off(my_hi) - send_off;
    const uint64_t recv_off = pseudo_rd_byte_off(peer_lo);
    const uint64_t recv_len = pseudo_rd_byte_off(peer_hi) - recv_off;
    unsigned char *base = (unsigned char *) DomainMoment_pending;
    if(recv_len > 0)
    {
        const int rc = MPI_Irecv(base + (size_t) recv_off, (int) recv_len, MPI_BYTE,
                                 peer, TAG_PSEUDO_RD, MPI_COMM_WORLD, &pseudo_rd_reqs[pseudo_rd_nreqs++]);
        if(rc != MPI_SUCCESS) {gizmo_fatal_fast_exit(rc, "force_exchange_pseudodata: MPI_Irecv failed");}
    }
    if(send_len > 0)
    {
        const int rc = MPI_Isend(base + (size_t) send_off, (int) send_len, MPI_BYTE,
                                 peer, TAG_PSEUDO_RD, MPI_COMM_WORLD, &pseudo_rd_reqs[pseudo_rd_nreqs++]);
        if(rc != MPI_SUCCESS) {gizmo_fatal_fast_exit(rc, "force_exchange_pseudodata: MPI_Isend failed");}
    }
}

void force_exchange_pseudodata_progress(void)
{
    if(!pseudo_rd_active) {return;}
    while(pseudo_rd_active)
    {
        if(pseudo_rd_nreqs > 0)
        {
            int flag = 0;
            const int rc = MPI_Testall(pseudo_rd_nreqs, pseudo_rd_reqs, &flag, MPI_STATUSES_IGNORE);
            if(rc != MPI_SUCCESS) {gizmo_fatal_fast_exit(rc, "force_exchange_pseudodata_progress: MPI_Testall failed");}
            if(!flag) {return;}
            pseudo_rd_nreqs = 0;
        }
        pseudo_rd_mask <<= 1;
        if(pseudo_rd_mask < (unsigned int) NTask)
        {
            pseudo_rd_post_hop(pseudo_rd_mask);
            if(pseudo_rd_nreqs > 0) {return;}
        }
        else
        {
            pseudo_rd_active = 0;
        }
    }
}

static void force_exchange_pseudodata_post(int blocking, int already_preflighted);
void force_exchange_pseudodata_issue(void) {force_exchange_pseudodata_post(0, /*already_preflighted=*/1);}

/* Packs all segments owned by each rank into one contiguous run per rank so the entire
 * topleaf moment exchange runs as ONE collective instead of All.DomainSegmentsPerRank
 * separate collectives (32x fewer collective starts/progress contexts at 128 nodes).
 * blocking=1 (moment refresh), sparse >GIZMO_ALLGATHERV_P2P_SPARSE_BYTES, dense power-of-2
 * >GIZMO_ALLGATHERV_P2P_DENSE_BYTES, or >INT_MAX totals use gizmo_mpi_allgatherv_typed();
 * smaller/non-power-of-2 nonblocking dense calls overlap a single MPI_Iallgatherv(MPI_BYTE). */
static int pseudo_preflight_leaves = -1;

static int force_exchange_pseudodata_total_leaves(int segments)
{
    int total_leaves = 0;
    for(int ta = 0; ta < NTask; ta++)
    {
        for(int m = 0; m < segments; m++)
        {
            const int s = DomainStartList[ta * segments + m];
            const int e = DomainEndList[ta * segments + m];
            if(e >= s) {total_leaves += (e - s + 1);}
        }
    }
    return total_leaves;
}

static int force_exchange_pseudodata_preflight_local(int total_leaves)
{
    pseudo_preflight_leaves = total_leaves;
    const size_t n_dm = (size_t)(total_leaves > 0 ? total_leaves : 1);
    const size_t dm_bytes = gizmo_mymalloc_rounded_size(n_dm * sizeof(struct DomainNODE));
    const size_t rk_bytes = gizmo_mymalloc_rounded_size((size_t)NTask * sizeof(int));
#if defined(SINK_CALC_DISTANCES) || defined(SINK_PHOTONMOMENTUM)
    const int need_sink_cnts = (NTask > 1 && total_leaves > 0) ? 1 : 0;
    const size_t need_bytes = dm_bytes + (need_sink_cnts ? 5 : 3) * rk_bytes;
    const int need_blocks = need_sink_cnts ? 6 : 4;
#else
    const size_t need_bytes = dm_bytes + 3 * rk_bytes;
    const int need_blocks = 4;
#endif
    if(!gizmo_alloc_fits_this_rank(need_bytes, need_blocks))
    {
        gizmo_request_controlled_stop(90000077,
            "force_exchange_pseudodata_post: insufficient Base arena for DomainMoment staging",
            __FILE__, __LINE__, __FUNCTION__);
        return 0;
    }
    return 1;
}

static void force_exchange_pseudodata_post(int blocking, int already_preflighted)
{
    /* Re-entrant issue() (a prior issue had no matching complete()): soft
     * bad-stop + return BEFORE allocating/posting a second exchange, so the
     * already-pending one is left intact for its complete(). No poll here
     * (a nonblocking collective may be outstanding); drains at a later poll. */
    if(DomainMoment_pending != NULL) {endrun(90000075); return;}

    const int segments = All.DomainSegmentsPerRank;
    pseudo_segments_pending = segments;
    pseudo_request_pending = MPI_REQUEST_NULL;

    const int total_leaves = (already_preflighted && pseudo_preflight_leaves >= 0)
        ? pseudo_preflight_leaves : force_exchange_pseudodata_total_leaves(segments);
    pseudo_preflight_leaves = -1;
    const size_t n_dm = (size_t)(total_leaves > 0 ? total_leaves : 1);
    if(!already_preflighted)
    {
        if(!gizmo_controlled_stop_local_reason()) {(void) force_exchange_pseudodata_preflight_local(total_leaves);}
        pseudo_preflight_leaves = -1;
        gizmo_exit_bad_stop_if_requested("refresh:pseudo_staging_oom");
    }

    DomainMoment_pending = (struct DomainNODE *) mymalloc("DomainMoment",
        n_dm * sizeof(struct DomainNODE));
    struct DomainNODE *DomainMoment = DomainMoment_pending;
    pseudo_elem_offset_pending = (int *) mymalloc("pseudo_elem_offset", NTask * sizeof(int));
    pseudo_recvcounts_pending  = (int *) mymalloc("pseudo_recvcounts",  NTask * sizeof(int));
    pseudo_recvoffset_pending  = (int *) mymalloc("pseudo_recvoffset",  NTask * sizeof(int));

    int any_zero = 0;
    int off = 0;
    for(int ta = 0; ta < NTask; ta++)
    {
        int cnt = 0;
        for(int m = 0; m < segments; m++)
        {
            const int s = DomainStartList[ta * segments + m];
            const int e = DomainEndList[ta * segments + m];
            if(e >= s) {cnt += (e - s + 1);}
        }
        pseudo_elem_offset_pending[ta] = off;
        pseudo_recvcounts_pending[ta]  = cnt;
        pseudo_recvoffset_pending[ta]  = off;
        if(cnt == 0) {any_zero = 1;}
        off += cnt;
    }

#if defined(SINK_CALC_DISTANCES) || defined(SINK_PHOTONMOMENTUM)
    pseudo_sink_local_pending.clear();
    pseudo_sink_global_pending.clear();
    pseudo_sink_valid_pending = 0;
    int sink_local_alloc_ok = 1;
#endif
    int pos = pseudo_elem_offset_pending[ThisTask];
    for(int m = 0; m < segments; m++)
        for(int i = DomainStartList[ThisTask * segments + m];
            i <= DomainEndList[ThisTask * segments + m]; i++)
        {
            const int no = DomainNodeIndex[i];
            struct DomainNODE &dm = DomainMoment[pos++];

            /* read out the multipole moments from the local base cells */
            dm.s = Nodes[no].u.d.s;
            dm.vs = Extnodes[no].vs;
            dm.mass = Nodes[no].u.d.mass;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
            dm.gasmass = Nodes[no].gasmass;
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
            dm.dustmass = Nodes[no].dustmass;
#endif
            dm.hmax = Extnodes[no].hmax;
            for(int t = 0; t < 6; t++) dm.hmax_per_type[t] = Extnodes[no].hmax_per_type[t];
            dm.len = Nodes[no].len;
            dm.vmax = Extnodes[no].vmax;
            dm.divVmax = Extnodes[no].divVmax;
            dm.bitflags = Nodes[no].u.d.bitflags;
            dm.N_part = Nodes[no].N_part;
            dm.maxsoft = Nodes[no].maxsoft;
#ifdef COSMIC_RAY_SUBGRID_LEBRON
            dm.cr_injection = Nodes[no].cr_injection;
#endif
#ifdef RT_USE_GRAVTREE
            int k; for(k=0;k<N_RT_FREQ_BINS;k++) {dm.stellar_lum[k] = Nodes[no].stellar_lum[k];}
#ifdef CHIMES_STELLAR_FLUXES
            for (k = 0; k < CHIMES_LOCAL_UV_NBINS; k++)
            {
                dm.chimes_stellar_lum_G0[k] = Nodes[no].chimes_stellar_lum_G0[k];
                dm.chimes_stellar_lum_ion[k] = Nodes[no].chimes_stellar_lum_ion[k];
            }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
            dm.rt_source_lum_s = Nodes[no].rt_source_lum_s;
            dm.rt_source_lum_vs = Extnodes[no].rt_source_lum_vs;
#endif
#if defined(SINK_CALC_DISTANCES) || defined(SINK_PHOTONMOMENTUM)
            if(sink_local_alloc_ok && !domain_sink_is_default(Nodes[no]))
            {
                struct DomainSINK ds = {};
                ds.leaf_idx = i;
#ifdef SINK_PHOTONMOMENTUM
                ds.sink_lum = Nodes[no].sink_lum;
                ds.sink_lum_grad = Nodes[no].sink_lum_grad;
#endif
#ifdef SINK_CALC_DISTANCES
                ds.sink_mass = Nodes[no].sink_mass;
                ds.sink_pos = Nodes[no].sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
                ds.sink_vel = Nodes[no].sink_vel;
                ds.N_SINK = Nodes[no].N_SINK;
#ifdef SPECIAL_POINT_MOTION
                ds.sink_acc = Nodes[no].sink_acc;
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
                ds.MaxFeedbackVel = Nodes[no].MaxFeedbackVel;
#endif
#endif
#endif
                try { pseudo_sink_local_pending.push_back(ds); }
                catch(const std::bad_alloc &) { sink_local_alloc_ok = 0; }
            }
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
            dm.tidal_tensorps_prevstep = Nodes[no].tidal_tensorps_prevstep;
#endif
#ifdef DM_SCALARFIELD_SCREENING
            dm.s_dm = Nodes[no].s_dm;
            dm.mass_dm = Nodes[no].mass_dm;
            dm.vs_dm = Extnodes[no].vs_dm;
#endif
        }

    if(total_leaves == 0) {
#if defined(SINK_CALC_DISTANCES) || defined(SINK_PHOTONMOMENTUM)
        pseudo_sink_valid_pending = 1;
#endif
        return;
    }

#if defined(SINK_CALC_DISTANCES) || defined(SINK_PHOTONMOMENTUM)
    if(NTask > 1)
    {
        /* Exchange sparse non-default sink top-leaves (typically a few KB total).
         * Count/displ buffers are preflighted in Base arena so every rank unconditionally
         * enters the single MPI_Allgather (my_sink_cnt == -1 signals local OOM without an
         * extra global MPI_Allreduce). */
        int my_sink_cnt = sink_local_alloc_ok ? (int)pseudo_sink_local_pending.size() : -1;
        int *sink_rcounts = (int *) mymalloc("pseudo_sink_rcounts", (size_t)NTask * sizeof(int));
        int *sink_displs  = (int *) mymalloc("pseudo_sink_displs",  (size_t)NTask * sizeof(int));
        MPI_Allgather(&my_sink_cnt, 1, MPI_INT, sink_rcounts, 1, MPI_INT, MPI_COMM_WORLD);
        int any_sink_err = 0;
        int64_t tot_sinks = 0;
        int cnt_overflow = 0;
        for(int ta = 0; ta < NTask; ta++)
        {
            if(sink_rcounts[ta] < 0) {any_sink_err = 1; break;}
            if(tot_sinks > (int64_t)INT_MAX - (int64_t)sink_rcounts[ta]) {cnt_overflow = 1; break;}
            sink_displs[ta] = (int)tot_sinks;
            tot_sinks += (int64_t)sink_rcounts[ta];
        }
        if(any_sink_err || cnt_overflow)
        {
            gizmo_request_controlled_stop(90000077,
                "force_exchange_pseudodata_post: sparse DomainSINK side-stream OOM or count overflow",
                __FILE__, __LINE__, __FUNCTION__);
        }
        else if(tot_sinks > 0)
        {
            int glob_ok = 1;
            try { pseudo_sink_global_pending.resize((size_t)tot_sinks); }
            catch(const std::bad_alloc &) { glob_ok = 0; }
            int all_glob_ok = 0;
            MPI_Allreduce(&glob_ok, &all_glob_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
            if(!all_glob_ok)
            {
                pseudo_sink_global_pending.clear();
                gizmo_request_controlled_stop(90000077,
                    "force_exchange_pseudodata_post: OOM in global DomainSINK side-stream",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            else
            {
                if(my_sink_cnt > 0)
                {
                    memcpy(pseudo_sink_global_pending.data() + sink_displs[ThisTask],
                           pseudo_sink_local_pending.data(),
                           (size_t)my_sink_cnt * sizeof(struct DomainSINK));
                }
                gizmo_mpi_allgatherv_typed(MPI_IN_PLACE, 0, pseudo_sink_global_pending.data(),
                                           sink_rcounts, sink_displs,
                                           sizeof(struct DomainSINK), MPI_COMM_WORLD);
                pseudo_sink_valid_pending = 1;
            }
        }
        else
        {
            pseudo_sink_valid_pending = 1;
        }
        myfree(sink_displs);
        myfree(sink_rcounts);
    }
    else
    {
        pseudo_sink_valid_pending = 1;
    }
#endif

    const uint64_t total_bytes = (uint64_t) total_leaves * (uint64_t) sizeof(struct DomainNODE);
    const int is_pow2 = (NTask > 1 && (NTask & (NTask - 1)) == 0);
    if(!blocking && is_pow2 && !any_zero
       && total_bytes > GIZMO_ALLGATHERV_P2P_DENSE_BYTES
       && total_bytes <= GIZMO_ALLGATHERV_P2P_CHUNK_BYTES)
    {
        /* Non-blocking stepped recursive-doubling: post hop 0 immediately so
         * force_exchange_pseudodata_progress() overlaps hops across let_run_exchange(). */
        pseudo_rd_active      = 1;
        pseudo_rd_mask        = 1U;
        pseudo_rd_total_bytes = total_bytes;
        pseudo_rd_nreqs       = 0;
        pseudo_rd_post_hop(1U);
        if(pseudo_rd_nreqs == 0) {force_exchange_pseudodata_progress();}
    }
    else if(blocking
            || (any_zero && total_bytes > GIZMO_ALLGATHERV_P2P_SPARSE_BYTES)
            || (is_pow2 && total_bytes > GIZMO_ALLGATHERV_P2P_DENSE_BYTES)
            || (total_bytes > (uint64_t) INT_MAX))
    {
        gizmo_mpi_allgatherv_typed(MPI_IN_PLACE, 0, &DomainMoment[0],
                                   pseudo_recvcounts_pending, pseudo_elem_offset_pending,
                                   sizeof(struct DomainNODE), MPI_COMM_WORLD);
    }
    else
    {
        for(int ta = 0; ta < NTask; ta++)
        {
            pseudo_recvcounts_pending[ta] = (int)((uint64_t) pseudo_recvcounts_pending[ta] * (uint64_t) sizeof(struct DomainNODE));
            pseudo_recvoffset_pending[ta] = (int)((uint64_t) pseudo_elem_offset_pending[ta] * (uint64_t) sizeof(struct DomainNODE));
        }
        MPI_Iallgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL,
                        &DomainMoment[0], pseudo_recvcounts_pending, pseudo_recvoffset_pending,
                        MPI_BYTE, MPI_COMM_WORLD, &pseudo_request_pending);
    }
}

/*! Waits on the all-gather posted by force_exchange_pseudodata_post() (done already when posted blocking) and
 *  unpacks the received topleaf moments into the AoS Nodes_base / Extnodes_base in parallel across foreign ranks.
 *  The tree build calls let_run_exchange() in between to overlap MPI; the moment
 *  refresh calls the sync wrapper force_exchange_pseudodata() below. */
int force_exchange_pseudodata_complete(void)
{
    /* Unmatched complete (pending==NULL = complete without a matching issue, or a
     * double-complete): symmetric control-flow invariant. Soft bad-stop + status-return
     * (1) so the caller skips the foreign-moment scatter/finalize/resum -- which would run
     * on un-exchanged moments and could itself fatal hard-exit in let_finalize -- and
     * drains at the next poll. */
    if(DomainMoment_pending == NULL) {endrun(90000076); return 1;}
    struct DomainNODE *DomainMoment = DomainMoment_pending;

    while(pseudo_rd_active)
    {
        if(pseudo_rd_nreqs > 0)
        {
            const int rc = MPI_Waitall(pseudo_rd_nreqs, pseudo_rd_reqs, MPI_STATUSES_IGNORE);
            if(rc != MPI_SUCCESS) {gizmo_fatal_fast_exit(rc, "force_exchange_pseudodata_complete: MPI_Waitall failed");}
            pseudo_rd_nreqs = 0;
        }
        pseudo_rd_mask <<= 1;
        if(pseudo_rd_mask < (unsigned int) NTask)
        {
            pseudo_rd_post_hop(pseudo_rd_mask);
        }
        else
        {
            pseudo_rd_active = 0;
        }
    }
    if(pseudo_request_pending != MPI_REQUEST_NULL)
    {
        MPI_Wait(&pseudo_request_pending, MPI_STATUS_IGNORE);
        pseudo_request_pending = MPI_REQUEST_NULL;
    }

#if defined(SINK_CALC_DISTANCES) || defined(SINK_PHOTONMOMENTUM)
    const int sink_stream_failed = !pseudo_sink_valid_pending;
    if(sink_stream_failed)
    {
        /* Sparse sink side-stream failed collectively in post(): dense exchange has been
         * drained above; skip unpacking incomplete foreign moments, free staging in strict
         * LIFO order, and return failure (1) so callers skip dependent pseudo-update/scatter. */
        pseudo_sink_local_pending.clear();
        pseudo_sink_global_pending.clear();
        pseudo_sink_valid_pending = 0;
        myfree(pseudo_recvoffset_pending);
        myfree(pseudo_recvcounts_pending);
        myfree(pseudo_elem_offset_pending);
        myfree(DomainMoment);
        pseudo_recvoffset_pending = NULL;
        pseudo_recvcounts_pending = NULL;
        pseudo_elem_offset_pending = NULL;
        pseudo_segments_pending = 0;
        DomainMoment_pending = NULL;
        return 1;
    }
#endif

    /* The segment count this exchange was posted with, not whatever it is now: the domain lists
     * being walked here are the ones that were current at issue time. */
    const int segments = pseudo_segments_pending;
    const int *elem_ro = pseudo_elem_offset_pending;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NTopleaves))
#endif
    for(int ta = 0; ta < NTask; ta++)
    {
        if(ta == ThisTask) {continue;}
        int pos = elem_ro[ta];
        for(int m = 0; m < segments; m++)
            for(int i = DomainStartList[ta * segments + m]; i <= DomainEndList[ta * segments + m]; i++)
            {
                const struct DomainNODE &dm = DomainMoment[pos++];
                const int no = DomainNodeIndex[i];

                Nodes[no].u.d.s = dm.s;
                Extnodes[no].vs = dm.vs;
                Nodes[no].u.d.mass = dm.mass;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
                Nodes[no].gasmass = dm.gasmass;
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
                Nodes[no].dustmass = dm.dustmass;
#endif
                Extnodes[no].hmax = dm.hmax;
                for(int t = 0; t < 6; t++) Extnodes[no].hmax_per_type[t] = dm.hmax_per_type[t];
                /* The receiver's own copy is the nominal cube, so the maximum is the owner's value;
                   taken as a maximum rather than an assignment so the node can only ever bound more
                   of its contents, never less. */
                if(dm.len > Nodes[no].len) {Nodes[no].len = dm.len;}
                Extnodes[no].vmax = dm.vmax;
                Extnodes[no].divVmax = dm.divVmax;
                Nodes[no].N_part = dm.N_part;
                /* The type-presence bits mean "present AND owned here"; this top-leaf is
                 * another rank's, so ours are cleared rather than imported.  The remote
                 * multiple-particles bit is the only thing taken from the wire. */
                Nodes[no].u.d.bitflags = (Nodes[no].u.d.bitflags
                                            & (~((1 << BITFLAG_MULTIPLEPARTICLES) | BITFLAG_TYPEPRESENT_MASK)))
                                         | (dm.bitflags & ((1 << BITFLAG_MULTIPLEPARTICLES)));
#ifdef STELLAR_DILATION_LOCAL_FRAME
                Nodes[no].u.d.bitflags &= ~(1u << BITFLAG_PURE_TYPE4_NODE);
                if(NODE_TYPE_PRESENCE(dm.bitflags) == (1u << 4)) {
                    Nodes[no].u.d.bitflags |= (1u << BITFLAG_PURE_TYPE4_NODE);
                }
#endif
                Nodes[no].maxsoft = dm.maxsoft;
#ifdef COSMIC_RAY_SUBGRID_LEBRON
                Nodes[no].cr_injection = dm.cr_injection;
#endif
#ifdef RT_USE_GRAVTREE
                int k; for(k=0;k<N_RT_FREQ_BINS;k++) {Nodes[no].stellar_lum[k] = dm.stellar_lum[k];}
#ifdef CHIMES_STELLAR_FLUXES
                for (k = 0; k < CHIMES_LOCAL_UV_NBINS; k++)
                {
                    Nodes[no].chimes_stellar_lum_G0[k] = dm.chimes_stellar_lum_G0[k];
                    Nodes[no].chimes_stellar_lum_ion[k] = dm.chimes_stellar_lum_ion[k];
                }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
                Nodes[no].rt_source_lum_s = dm.rt_source_lum_s;
                Extnodes[no].rt_source_lum_vs = dm.rt_source_lum_vs;
#endif
#if defined(SINK_CALC_DISTANCES) || defined(SINK_PHOTONMOMENTUM)
                domain_sink_set_default(Nodes[no]);
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
                Nodes[no].tidal_tensorps_prevstep = dm.tidal_tensorps_prevstep;
#endif
#ifdef DM_SCALARFIELD_SCREENING
                Nodes[no].s_dm = dm.s_dm;
                Nodes[no].mass_dm = dm.mass_dm;
                Extnodes[no].vs_dm = dm.vs_dm;
#endif
            }
    }
#if defined(SINK_CALC_DISTANCES) || defined(SINK_PHOTONMOMENTUM)
    if(pseudo_sink_valid_pending)
    {
        for(size_t sk = 0; sk < pseudo_sink_global_pending.size(); sk++)
        {
            const struct DomainSINK &ds = pseudo_sink_global_pending[sk];
            if(ds.leaf_idx < 0 || ds.leaf_idx >= NTopleaves || DomainTask[ds.leaf_idx] == ThisTask) {continue;}
            const int no = DomainNodeIndex[ds.leaf_idx];
#ifdef SINK_PHOTONMOMENTUM
            Nodes[no].sink_lum = ds.sink_lum;
            Nodes[no].sink_lum_grad = ds.sink_lum_grad;
#endif
#ifdef SINK_CALC_DISTANCES
            Nodes[no].sink_mass = ds.sink_mass;
            Nodes[no].sink_pos = ds.sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
            Nodes[no].sink_vel = ds.sink_vel;
            Nodes[no].N_SINK = ds.N_SINK;
#ifdef SPECIAL_POINT_MOTION
            Nodes[no].sink_acc = ds.sink_acc;
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
            Nodes[no].MaxFeedbackVel = ds.MaxFeedbackVel;
#endif
#endif
#endif
        }
    }
    pseudo_sink_local_pending.clear();
    pseudo_sink_global_pending.clear();
    pseudo_sink_valid_pending = 0;
#endif

    /* Free count/offset/payload buffers in strict LIFO order. */
    myfree(pseudo_recvoffset_pending);
    myfree(pseudo_recvcounts_pending);
    myfree(pseudo_elem_offset_pending);
    myfree(DomainMoment);
    pseudo_recvoffset_pending = NULL;
    pseudo_recvcounts_pending = NULL;
    pseudo_elem_offset_pending = NULL;
    pseudo_segments_pending = 0;
    DomainMoment_pending = NULL;
    return 0;
}

/*! Synchronous wrapper (begin + complete in one call) for the moment refresh,
 *  which has no LET round to overlap with.
 *  Returns the complete() status (nonzero = unmatched or not fully posted; caller skips dependent
 *  pseudo-update work and drains at its poll). */
int force_exchange_pseudodata(void)
{
    force_exchange_pseudodata_post(1, /*already_preflighted=*/0);
    return force_exchange_pseudodata_complete();
}



/*! This function updates the top-level tree after the multipole moments of
 *  the pseudo-particles have been updated.
 */
void force_treeupdate_pseudos(int no)
{
    int j, p, count_particles, multiple_flag;
    MyFloat hmax, vmax;
    MyFloat hmax_per_type[6];
    MyFloat divVmax;
    Vec3<MyFloat> s, vs; MyFloat mass;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    MyFloat gasmass = 0;
#endif

#ifdef COSMIC_RAY_SUBGRID_LEBRON
    double cr_injection = 0;
#endif
#ifdef RT_USE_GRAVTREE
    MyFloat stellar_lum[N_RT_FREQ_BINS]={0};
#ifdef CHIMES_STELLAR_FLUXES
    double chimes_stellar_lum_G0[CHIMES_LOCAL_UV_NBINS]={0}, chimes_stellar_lum_ion[CHIMES_LOCAL_UV_NBINS]={0};
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    Vec3<MyFloat> rt_source_lum_s, rt_source_lum_vs;
#endif
#ifdef DM_SCALARFIELD_SCREENING
    Vec3<MyFloat> s_dm, vs_dm; MyFloat mass_dm;
#endif
    
    MyFloat maxsoft;
    
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    rt_source_lum_s = rt_source_lum_vs = {};
#endif
#ifdef SINK_PHOTONMOMENTUM
    MyFloat sink_lum = 0; Vec3<MyFloat> sink_lum_grad = {};
#endif
#ifdef SINK_CALC_DISTANCES
    MyFloat sink_mass=0;
    Vec3<MyFloat> sink_pos_times_mass = {};
#if defined(SINK_NODE_MOTION_TRACKED)
    Vec3<MyFloat> sink_mom = {};
    int N_SINK = 0;
#ifdef SPECIAL_POINT_MOTION
    Vec3<MyFloat> sink_force = {};
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
    MyFloat max_feedback_vel=0;
#endif
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    SymmetricTensor2<MyFloat> tidal_tensorps_prevstep = {};
#endif
#ifdef DM_SCALARFIELD_SCREENING
    mass_dm = 0;
    s_dm = vs_dm = {};
#endif
    mass = 0;
    s = vs = {};
    hmax = 0;
    for(int t = 0; t < 6; t++) hmax_per_type[t] = 0;
    vmax = 0;
    divVmax = 0;
    count_particles = 0;
    maxsoft = 0;

    p = Nodes[no].u.d.nextnode;
    
    for(j = 0; j < 8; j++)    /* since we are dealing with top-level nodes, we now that there are 8 consecutive daughter nodes */
    {
        if(p >= All.TreeNodeIndexBase && p < All.TreeNodeIndexBase + MaxNodes)    /* internal node */
        {
            if(Nodes[p].u.d.bitflags & (1 << BITFLAG_INTERNAL_TOPLEVEL)) {force_treeupdate_pseudos(p);}
            
            mass += (Nodes[p].u.d.mass);
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
            gasmass += Nodes[p].gasmass;
#endif
            s += Nodes[p].u.d.mass * Nodes[p].u.d.s;
#ifdef COSMIC_RAY_SUBGRID_LEBRON
            cr_injection += Nodes[p].cr_injection;
#endif
#ifdef RT_USE_GRAVTREE
            int k; for(k=0;k<N_RT_FREQ_BINS;k++) {stellar_lum[k] += (Nodes[p].stellar_lum[k]);}
#ifdef CHIMES_STELLAR_FLUXES
            for (k = 0; k < CHIMES_LOCAL_UV_NBINS; k++)
            {
                chimes_stellar_lum_G0[k] += Nodes[p].chimes_stellar_lum_G0[k];
                chimes_stellar_lum_ion[k] += Nodes[p].chimes_stellar_lum_ion[k];
            }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
            double l_tot=0; for(k=0;k<N_RT_FREQ_BINS;k++) {l_tot += (Nodes[p].stellar_lum[k]);}
            rt_source_lum_s += l_tot * Nodes[p].rt_source_lum_s;
            rt_source_lum_vs += l_tot * Extnodes[p].rt_source_lum_vs;
#endif
#ifdef SINK_PHOTONMOMENTUM
            sink_lum += Nodes[p].sink_lum;
            sink_lum_grad += Nodes[p].sink_lum * Nodes[p].sink_lum_grad;
#endif
#ifdef SINK_CALC_DISTANCES
            sink_mass += Nodes[p].sink_mass;
            sink_pos_times_mass += Nodes[p].sink_mass * Nodes[p].sink_pos;
#if defined(SINK_NODE_MOTION_TRACKED)
            N_SINK += Nodes[p].N_SINK;
            sink_mom += Nodes[p].sink_mass * Nodes[p].sink_vel;
#ifdef SPECIAL_POINT_MOTION
            sink_force += Nodes[p].sink_mass * Nodes[p].sink_acc;
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
            if(Nodes[p].sink_mass > 0) {max_feedback_vel = DMAX(max_feedback_vel, Nodes[p].MaxFeedbackVel);}
#endif
#endif
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
            {int k; for(k=0;k<6;k++) {tidal_tensorps_prevstep.data[k] += Nodes[p].u.d.mass * Nodes[p].tidal_tensorps_prevstep.data[k];}}
#endif
#ifdef DM_SCALARFIELD_SCREENING
            mass_dm += (Nodes[p].mass_dm);
            s_dm += Nodes[p].mass_dm * Nodes[p].s_dm;
            vs_dm += Nodes[p].mass_dm * Extnodes[p].vs_dm;
#endif
            vs += Nodes[p].u.d.mass * Extnodes[p].vs;
            
            if(Extnodes[p].hmax > hmax) {hmax = Extnodes[p].hmax;}
            for(int t = 0; t < 6; t++) {
                if(Extnodes[p].hmax_per_type[t] > hmax_per_type[t]) {hmax_per_type[t] = Extnodes[p].hmax_per_type[t];}
            }
            if(Extnodes[p].vmax > vmax) {vmax = Extnodes[p].vmax;}
            if(Extnodes[p].divVmax > divVmax) {divVmax = Extnodes[p].divVmax;}
            /* Count every particle, including those whose mass is zero (swallowed sinks awaiting
               cleanup). The device moment kernel counts them unconditionally, so gating here made
               the same tree report two different root counts depending on which path built it, and
               with it two different BITFLAG_MULTIPLEPARTICLES: a zero-mass node holding two
               particles read as single-particle, which the LET packer resolves by shipping one
               particle's leaf identity for the pair. N_part also divides node mass for the
               dynamical-friction effective mass, which diverged the same way. */
            count_particles += Nodes[p].N_part;
            if(Nodes[p].maxsoft > maxsoft) {maxsoft = Nodes[p].maxsoft;}
        }
        else
        {   /* invalid node type: soft bad-stop + break before the corrupt
             * Nodes[p].sibling deref below; drains at a gravtree poll */
            endrun(90000077);
            break;
        }

        p = Nodes[p].u.d.sibling;
    }
    
    if(mass)
    {
        s /= mass;
        vs /= mass;
    }
    else
    {
        s = Nodes[no].center;
        vs = {};
    }
    
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    double l_tot=0; int kfreq; for(kfreq=0;kfreq<N_RT_FREQ_BINS;kfreq++) {l_tot += stellar_lum[kfreq];}
    if(l_tot)
    {
        rt_source_lum_s /= l_tot;
        rt_source_lum_vs /= l_tot;
    }
    else
    {
        rt_source_lum_s = Nodes[no].center;
        rt_source_lum_vs = {};
    }
#endif
#ifdef SINK_PHOTONMOMENTUM
    if(sink_lum)
    {
        sink_lum_grad /= sink_lum;
    }
    else
    {
        sink_lum_grad = {0, 0, 1};
    }
#endif
#ifdef DM_SCALARFIELD_SCREENING
    if(mass_dm)
    {
        s_dm /= mass_dm;
        vs_dm /= mass_dm;
    }
    else
    {
        s_dm = Nodes[no].center;
        vs_dm = {};
    }
#endif


    Nodes[no].u.d.s = s;
    Extnodes[no].vs = vs;
    Nodes[no].u.d.mass = mass;
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    Nodes[no].gasmass = gasmass;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    Nodes[no].cr_injection = cr_injection;
#endif
#ifdef RT_USE_GRAVTREE
    int k; for(k=0;k<N_RT_FREQ_BINS;k++) {Nodes[no].stellar_lum[k] = stellar_lum[k];}
#ifdef CHIMES_STELLAR_FLUXES
    for (k = 0; k < CHIMES_LOCAL_UV_NBINS; k++)
    {
        Nodes[no].chimes_stellar_lum_G0[k] = chimes_stellar_lum_G0[k];
        Nodes[no].chimes_stellar_lum_ion[k] = chimes_stellar_lum_ion[k];
    }
#endif
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    Nodes[no].rt_source_lum_s = rt_source_lum_s;
    Extnodes[no].rt_source_lum_vs = rt_source_lum_vs;
#endif
#ifdef SINK_PHOTONMOMENTUM
    Nodes[no].sink_lum = sink_lum;
    Nodes[no].sink_lum_grad = sink_lum_grad;
#endif
#ifdef SINK_CALC_DISTANCES
    Nodes[no].sink_mass = sink_mass;
#if defined(SINK_NODE_MOTION_TRACKED)
    Nodes[no].N_SINK = N_SINK;
#endif
    if(sink_mass > 0)
    {
        Nodes[no].sink_pos = sink_pos_times_mass / sink_mass;
#if defined(SINK_NODE_MOTION_TRACKED)
        Nodes[no].sink_vel = sink_mom / sink_mass;
#if defined(SPECIAL_POINT_MOTION)
        Nodes[no].sink_acc = sink_force / sink_mass;
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
        Nodes[no].MaxFeedbackVel = max_feedback_vel;
#endif
#endif
    }
    else
    {
        Nodes[no].sink_pos = Vec3<MyFloat>{};
#if defined(SINK_NODE_MOTION_TRACKED)
        Nodes[no].sink_vel = Vec3<MyFloat>{};
#if defined(SPECIAL_POINT_MOTION)
        Nodes[no].sink_acc = Vec3<MyFloat>{};
#endif
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
        Nodes[no].MaxFeedbackVel = (MyFloat)0;
#endif
#endif
    }
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    {MyFloat inv_mass = 1.0/(mass+MIN_REAL_NUMBER); int k; for(k=0;k<6;k++) {Nodes[no].tidal_tensorps_prevstep.data[k] = tidal_tensorps_prevstep.data[k] * inv_mass;}}
#endif
#ifdef DM_SCALARFIELD_SCREENING
    Nodes[no].s_dm = s_dm;
    Nodes[no].mass_dm = mass_dm;
    Extnodes[no].vs_dm = vs_dm;
#endif
    
    Extnodes[no].hmax = hmax;
    for(int t = 0; t < 6; t++) Extnodes[no].hmax_per_type[t] = hmax_per_type[t];
    Extnodes[no].vmax = vmax;
    Extnodes[no].divVmax = divVmax;
    Extnodes[no].Flag = GlobFlag;
    Nodes[no].N_part = count_particles; // record
    if(count_particles > 1) {multiple_flag = (1 << BITFLAG_MULTIPLEPARTICLES);} else {multiple_flag = 0;}
    Nodes[no].u.d.bitflags &= (~((1 << BITFLAG_MULTIPLEPARTICLES)));    /* this clears the bits */
    Nodes[no].u.d.bitflags |= multiple_flag;
    Nodes[no].maxsoft = maxsoft;
    /* No GPU SoA hook here — force_treeupdate_pseudos is the CPU
     * pseudo-path; on GPU builds it is replaced by gpu_topnode_moment_resum
     * (gpu_pseudo_update.cc) which writes the SoA directly.  This function
     * compiles on both, but the GPU build never calls it. */
}



/*! This function flags nodes in the top-level tree that are dependent on
 *  local particle data.
 */
void force_flag_localnodes(void)
{
    int no, i, m;
    
    /* mark all top-level nodes */
    
    for(i = 0; i < NTopleaves; i++)
    {
        no = DomainNodeIndex[i];
        
        while(no >= 0)
        {
            if(Nodes[no].u.d.bitflags & (1 << BITFLAG_TOPLEVEL)) {break;}
            
            Nodes[no].u.d.bitflags |= (1 << BITFLAG_TOPLEVEL);
            
            no = Nodes[no].u.d.father;
        }
        
        /* mark also internal top level nodes */
        
        no = DomainNodeIndex[i];
        no = Nodes[no].u.d.father;
        
        while(no >= 0)
        {
            if(Nodes[no].u.d.bitflags & (1 << BITFLAG_INTERNAL_TOPLEVEL)) {break;}
            
            Nodes[no].u.d.bitflags |= (1 << BITFLAG_INTERNAL_TOPLEVEL);
            
            no = Nodes[no].u.d.father;
        }
    }
    
    /* mark top-level nodes that contain local particles */
    
    for(m = 0; m < All.DomainSegmentsPerRank; m++)
        for(i = DomainStartList[ThisTask * All.DomainSegmentsPerRank + m];
            i <= DomainEndList[ThisTask * All.DomainSegmentsPerRank + m]; i++)
        {
            no = DomainNodeIndex[i];
            
            if(DomainTask[i] != ThisTask) {endrun(90000078); continue;} /* soft bad-stop + skip the foreign entry instead of mismarking its DEPENDS bitflags; drains at a gravtree poll */
            
            while(no >= 0)
            {
                if(Nodes[no].u.d.bitflags & (1 << BITFLAG_DEPENDS_ON_LOCAL_ELEMENT)) {break;}
                
                Nodes[no].u.d.bitflags |= (1 << BITFLAG_DEPENDS_ON_LOCAL_ELEMENT);
                
                no = Nodes[no].u.d.father;
            }
        }
}


/*! When a new additional resolution element is created, we can put it into the
 *  tree at the position of the spawning element. This is possible
 *  because the Nextnode[] array essentially describes the full tree walk as a
 *  link list. Multipole moments of tree nodes need not be changed (the new
 *  particle inherits the parent's position so mass+CoM are preserved at the
 *  insertion site; the ForceAddElementToTree_CallsSinceBuild insertion limit
 *  bounds drift to ancestor nodes between full rebuilds).
 *
 *  Father/Nextnode/Extnodes are
 *  UVM (SharedSpace), so the CPU mutations below
 *  are GPU-visible without a copy.  We additionally mirror the parent node's
 *  hmax/vmax/len into the SoA walk view, because the next gpu_force_drift_nodes
 *  early-outs when the parent's Ti_current already matches All.Ti_Current
 *  (insertions between drifts at the same Ti_current would otherwise leave
 *  the SoA stale until the next full rebuild).
 */

/*! Mark the type a particle now has on every node above it.
 *
 *  The per-node type-presence bits are recomputed exactly by a build or a moment refresh, but a
 *  particle can change type, or join the tree, while that tree is still standing -- star formation
 *  converts a gas element in place, FoF seeds a sink, a wind cell is spawned.  Nothing else in the
 *  tree depends on a particle's type, so no existing signal covers this; the moments are untouched
 *  by a conversion that preserves mass, which is why TreeMomentsStaleFlag does not fire for one.
 *
 *  The raise walks all the way to the root rather than stopping at the first ancestor that already
 *  carries the bit.  Stopping early would assume the bits are consistent from that node upward --
 *  which is the property this function exists to restore, so it cannot be relied on here.  Walking
 *  the whole chain is what lets a single call repair an arbitrarily broken chain.  It is cheap
 *  regardless: the test comes before the write, so an ancestor that already has the bit costs a
 *  read, and only a genuinely missing one pays for a write.
 *
 *  Both the AoS node and its device mirror are written, since the walks read the mirror.
 */

void force_tree_note_type_presence(int particle)
{
    host_walk_shadow_update_particle(particle);
    /* A type change moves the particle into or out of a kept neighbour index's pool.  Becoming gas (a grain
     * promoted) is a member the gas index does not hold, so it is rebuilt on next use; leaving gas (a star
     * or a sink formed) is one the gas index may keep (gpu_sidx_notify_member_lost). */
    /* The device leaf mirror holds every slot's type, so it is told whether or not a standing tree needs its node
     * bits -- bounded by the tree's slots, not NumPart: a spawned child is inserted before NumPart counts it. */
    if(particle >= 0 && particle < All.TreeParticleSlots) {gizmo_mark_type_dirty(particle);}
    if(particle >= 0 && particle < NumPart && P[particle].Type != 0) {gpu_sidx_notify_member_lost(particle);}
    else {gpu_sidx_notify_owned_changed();}
    if(!force_tree_is_allocated() || particle < 0 || particle >= All.TreeParticleSlots) {return;}

    const int type = (int) P[particle].Type;
    if(type < 0 || type >= 6) {return;}
    const unsigned int bit = (1u << ((unsigned int) type + BITFLAG_TYPEPRESENT_SHIFT));
    gravity_note_retyped(particle);   /* the source-reach map's per-type reach for its top leaf */

    int no = Father[particle];
    if(no < 0)
    {
        /* The particle is in the tree's index range but hangs off nothing we can walk, so its type
         * cannot be recorded.  Rather than leave a node claiming a type is absent when it is not,
         * withdraw the prune until the next build or refresh rebuilds the bits exactly. */
        TypePresenceMaskTrusted = 0;
        return;
    }

    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();

    while(no >= 0)
    {
        /* Test each storage separately.  Short-circuiting on the AoS bit alone would turn a single
         * skipped mirror write into a permanent one: the AoS bit is set, so every later raise stops
         * here while the mirror the walks actually read still says the type is absent. */
        const int k_soa = gpu_gravity_tree_mirror_slot(no);
        const int has_mirror = (soa && soa->bitflags && k_soa >= 0);
        if(!(Nodes[no].u.d.bitflags & bit)) {Nodes[no].u.d.bitflags |= bit;}
        if(has_mirror && !(soa->bitflags[k_soa] & bit)) {soa->bitflags[k_soa] |= bit;}
        mode_b_host_tree_sync_node(no);
        no = Nodes[no].u.d.father;
    }
}

void force_add_element_to_tree(int iparent, int ichild)
{
    /* Both indices are written into the tree's particle-side arrays below, so both must be inside
     * them.  Creation sites already decline to make a particle the standing tree cannot carry, so
     * reaching this is a caller that skipped that test, not a tight fit -- stop rather than write
     * past Father[]/Nextnode[]. */
    if(!force_tree_is_allocated() || ichild >= All.TreeParticleSlots || iparent >= All.TreeParticleSlots)
    {
        printf("force_add_element_to_tree: task=%d asked to insert particle %d under %d, but the tree %s (particle slots=%d).\n",
               ThisTask, ichild, iparent, force_tree_is_allocated() ? "does not reach that far" : "is not standing", All.TreeParticleSlots);
        fflush(stdout);
        gizmo_request_controlled_stop(90000101, "force_add_element_to_tree: particle index outside the live tree's particle slots", __FILE__, __LINE__, __FUNCTION__);
        return;
    }
    host_walk_shadow_update_particle(iparent);

#ifndef MAINTAIN_TREE_IN_REARRANGE
    /* A rebuild is already required, so this tree will not be walked again.  Keep only what that
     * rebuild needs -- the new element belongs with its parent -- and leave the walk links alone: a
     * re-sequencing may have moved Father[] with the particles without moving them, and combining
     * the two would link this element into one node's traversal while growing another node's
     * bounds, which a neighbour search pruning on the first bound would then miss.
     *
     * This is a guard for a configuration rather than a repair of an observed fault.  Of the two
     * callers, the wind spawn inserts before its own routine asks for the rebuild, and star
     * formation reaches here only when GALSF_GENERATIONS exceeds one, since a single generation
     * converts the gas element in place instead of creating one.  So the case below arises for a
     * multi-generation star formation model running alongside spawned winds, and costs nothing to
     * carry until then.  The element is left for the rebuild to place, so when there is no record
     * to inherit the parent is set to the value a slot outside the tree carries, which every reader
     * of the whole array already skips. */
    if(TreeReconstructFlag)
    {
        Father[ichild] = g_force_global_topology_valid ? Father[iparent] : -1;
        mode_b_host_tree_invalidate();
        return;
    }
#endif
    int father = Father[iparent];
    int no = Nextnode[iparent];
    Nextnode[iparent] = ichild; // insert new particle into linked list
    Nextnode[ichild] = no; // order correctly
    Father[ichild] = father; // set parent node to be the same
    /* The child's speed bound goes up its whole chain, to the top-level node other ranks route by; the
     * parent's node alone would let it outrun every ancestor box until its first kick or the next build. */
    gravity_note_inserted_motion_bound(ichild);
    /* update parent node property [maximum softening] for opening criteria. The bound and the per-type band below are raised
       from the PARENT's radius and type, not the inserted child's: a spawned child's own band reaches the tree when it is
       next active (force_update_hmax) or at the next build. Known and accepted: measured on a FIRE galaxy run, no neighbour pair depended on the stale band
       (checks after 13 spawns, none locally or remotely); change this only if a missed pair is shown. */
    MyFloat new_hmax = DMAX(Extnodes[father].hmax, (MyFloat) moment_gas_hmax_from_kernelradius(P[iparent].KernelRadius, All.MaxKernelRadius));
    Extnodes[father].hmax = new_hmax;
    /* Mode B per-type incremental update -- the band of the parent's type, as for the bound above. */
    {
        int ptype = (int)P[iparent].Type;
        double htmp = force_hmax_per_type_particle_radius(iparent);
        if(htmp > Extnodes[father].hmax_per_type[ptype]) {
            Extnodes[father].hmax_per_type[ptype] = (MyFloat)htmp;
        }
        mode_b_host_tree_on_insert(iparent, ichild, no, father, ptype, htmp, (double) new_hmax);
    }
    /* Keep SoA walk-mirror coherent with the AoS Extnodes
     * change above.  hmax is read by the walk's opening criteria (vmax was
     * mirrored by the chain raise above).  Indexing matches the local-or-foreign convention from gpu_force_drift_nodes:
     * SoA slot k = father - All.TreeNodeIndexBase for both local nodes (k < MaxNodes) and
     * foreign nodes (MaxNodes <= k < MaxNodes + AllocatedForeignNodes) -- bounded by the mirror
     * that exists, not by the index range it sits in. */
    {
        struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
        const int k_soa = gpu_gravity_tree_mirror_slot(father);
        if(soa && k_soa >= 0) {
            if(soa->hmax) {soa->hmax[k_soa] = (MyGravFloat) new_hmax;}
            /* ⛔ node_ti is deliberately NOT written here. It must pair with the
               LENGTH it describes, and this site does not write soa->len: stamping a
               newer time onto an older length makes the walk widen by too little --
               silent under-inclusion. A fresher vmax is safe (running max, so it can
               only over-widen); a fresher time is not. */
        }
    }

    /* The child joins its parent's node, so that node and every node above it now hold a particle
     * of the child's type.  Its type may still be provisional here -- star formation copies the gas
     * element into the new slot and only settles the type further on -- so the sites that assign a
     * final type call this as well; the raise is monotone, so the repeat can only over-claim. */
    force_tree_note_type_presence(ichild);
    gizmo_mark_position_dirty_indices(&ichild, 1);   /* the child is now reachable at its position */
    gravity_note_set_positions(&ichild, 1);           /* placed beside its parent, not drifted there: its boxes must hold it */

    /* Each insertion stales the LET / pseudo-particle
     * moments shipped on the last full build.  Mass+CoM remain conserved at
     * the insertion site, but ancestor topnodes (and any rank's foreign view
     * of them) carry the pre-insertion moments until the next rebuild. */
    ForceAddElementToTree_CallsSinceBuild++;
}



/*! This routine computes the gravitational force for a given local
 *  particle, or for a particle in the communication buffer. Depending on
 *  the value of TypeOfOpeningCriterion, either the geometrical BH
 *  cell-opening criterion, or the `relative' opening criterion is used.
 */
/*! The modern version of this routine handles both the PM-grid and non-PM
 *  cases, unlike the previous version (which used two, redundant, algorithms)
 */
/*! In the TreePM algorithm, the tree is walked only locally around the
 *  target coordinate.  Tree nodes that fall outside a box of half
 *  side-length Rcut= PM_RCUT*PM_ASMTH*MeshSize can be discarded. The short-range
 *  potential is modified by a complementary error function, multiplied
 *  with the Newtonian form. The resulting short-range suppression compared
 *  to the Newtonian force is tabulated, because looking up from this table
 *  is faster than recomputing the corresponding factor, despite the
 *  memory-access panelty (which reduces cache performance) incurred by the
 *  table.
 */
/* Import-completeness record for the gravity walks.
 *
 * A walk that opens a foreign node the sender shipped multipole-only has outrun its import: the
 * force for that target is not computable from the nodes in hand.  The walk cannot report this
 * where it happens -- it runs threaded over targets, one incompleteness can involve many nodes,
 * and endrun() only REQUESTS a stop and returns, so the walk keeps going.  So every walk records
 * here instead, host and device, and the caller speaks once for the whole pass.
 *
 * The count is read before the pass is resolved, because whether this is repairable is a
 * collective question: gravity_tree() reduces it across ranks and only then decides between
 * rebuilding the tree and redoing the evaluation, or stopping.  The host walks also keep the first
 * case as an example; the device walks can only count, so an example is not guaranteed. */
static long long IncompleteImportCount = 0;
/* Counted separately because it answers a different question: not "is the import short" but "can a
 * rebuild fix it".  An essential subtree whose children the sender never owned is short for a
 * topological reason, so rebuilding reproduces it and the repair would only burn a build. */
static long long UnshippableImportCount = 0;
static int    IncompleteImportNode = -1, IncompleteImportType = -1;
static int    IncompleteImportHaveExample = 0;
static unsigned long long IncompleteImportID = 0;
static double IncompleteImportLen = 0, IncompleteImportMass = 0;
#define GRAVITY_SHORTFALL_NODE_CAP 512
static int    IncompleteImportNodes[GRAVITY_SHORTFALL_NODE_CAP];
static int    IncompleteImportNodeCount = 0;
static int    IncompleteImportNodeOverflow = 0;

static void gravity_record_shortfall_node_locked(int node)
{
    if(node < 0) {return;}
    for(int k = 0; k < IncompleteImportNodeCount; k++) {if(IncompleteImportNodes[k] == node) {return;}}
    if(IncompleteImportNodeCount < GRAVITY_SHORTFALL_NODE_CAP) {IncompleteImportNodes[IncompleteImportNodeCount++] = node;}
    else {IncompleteImportNodeOverflow = 1;}
}

void gravity_note_incomplete_import(int node, unsigned long long id, int ptype, double len, double mass)
{
#ifdef _OPENMP
#pragma omp critical(_incomplete_import_)
#endif
    {
        if(!IncompleteImportHaveExample)
        {
            IncompleteImportNode = node; IncompleteImportID = id; IncompleteImportType = ptype;
            IncompleteImportLen = len;   IncompleteImportMass = mass;
            IncompleteImportHaveExample = 1;
        }
        IncompleteImportCount++;
    }
}

/* For the device walks, which count inside the kernel and have no per-node detail to carry out. */
void gravity_note_incomplete_import_count(long long n)
{
    if(n <= 0) {return;}
#ifdef _OPENMP
#pragma omp critical(_incomplete_import_)
#endif
    {
        IncompleteImportCount += n;
    }
}

void gravity_note_incomplete_import_nodes(const int *nodes, int n, int overflow)
{
    if(n <= 0 && !overflow) {return;}
#ifdef _OPENMP
#pragma omp critical(_incomplete_import_)
#endif
    {
        if(overflow) {IncompleteImportNodeOverflow = 1;}
        for(int k = 0; k < n; k++) {gravity_record_shortfall_node_locked(nodes[k]);}
    }
}

int gravity_get_incomplete_import_nodes(int *out, int cap, int *overflow_out)
{
    int n = 0;
#ifdef _OPENMP
#pragma omp critical(_incomplete_import_)
#endif
    {
        if(overflow_out) {*overflow_out = IncompleteImportNodeOverflow;}
        n = (IncompleteImportNodeCount < cap) ? IncompleteImportNodeCount : cap;
        if(IncompleteImportNodeCount > cap && overflow_out) {*overflow_out = 1;}
        for(int k = 0; k < n; k++) {out[k] = IncompleteImportNodes[k];}
    }
    return n;
}

/* For both host and device walks: how many of the shortfalls were of the unrepairable kind. */
void gravity_note_unshippable_import(long long n)
{
    if(n <= 0) {return;}
#ifdef _OPENMP
#pragma omp critical(_incomplete_import_)
#endif
    {
        UnshippableImportCount += n;
    }
}

long long gravity_unshippable_import_count(void) {return UnshippableImportCount;}

long long gravity_incomplete_import_count(void) {return IncompleteImportCount;}

/* One example of what this rank could not descend, for the single line the caller prints.  Returns
 * whether there is one: the device walks can only count, so a rank may have a shortfall and no
 * example, and the caller picks a rank that has one. */
int gravity_incomplete_import_example(char *buf, int buflen)
{
    if(!IncompleteImportHaveExample || buflen <= 0) {return 0;}
    snprintf(buf, (size_t) buflen, "node %d, target ID=%llu type=%d, node size %g mass %g.",
             IncompleteImportNode, IncompleteImportID, IncompleteImportType,
             IncompleteImportLen, IncompleteImportMass);
    return 1;
}

void gravity_clear_incomplete_import(void)
{
    UnshippableImportCount = 0;
    IncompleteImportCount = 0;
    IncompleteImportHaveExample = 0;
    IncompleteImportNodeCount = 0;
    IncompleteImportNodeOverflow = 0;
}

/* How many accepted elements a walk holds between traversal and evaluation. The run lives
 * in the walking thread's workspace and is evaluated whenever it fills, so its size bounds
 * memory, never the number of interactions; a small run only evaluates sooner. */
#define GRAVTREE_WALK_RECORD_CHUNK 256

/* One target of a packet walk: its inputs to the opening decision and to the pair evaluation,
 * fixed for the walk, and everything the walk accumulates for it. The packet's members share
 * one traversal of the tree; each member keeps its own opening decisions, so its accepted
 * elements are exactly those its own walk would accept, in the same order. */
struct grav_walk_open_inputs_t {
    Vec3<double> pos; int ptype; double soft, aold;
#ifdef PMGRID
    double rcut, rcut2;
#endif
};
struct grav_walk_member_t {
    int target;                 /* particle index */
    int resume_at;              /* GRAV_WALK_MEMBER_IN_PLAY; the index at which this member re-joins the traversal; or GRAV_WALK_MEMBER_NEVER for a massless target that takes part in nothing and writes nothing */
    struct grav_walk_open_inputs_t open;   /* what the opening decision reads at every node */
    double pmass, zeta;
#if defined(SINGLE_STAR_TIMESTEPPING) || defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
    Vec3<double> vel;
#endif
    grav_pair_tgt_t tgt;
#ifdef RT_USE_GRAVTREE
    int valid_gas_particle_for_rt;
#if defined(RT_LEBRON) && !defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
    double fac_stellum[N_RT_FREQ_BINS];
#endif
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
    double r_for_total_menclosed, m_enc_in_rcrit;
#endif
    /* accumulators */
    grav_pair_acc_t out;
#ifdef RT_USE_TREECOL_FOR_NH
    double treecol_angular_bins[RT_USE_TREECOL_FOR_NH];
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    double treecol_pixel_column[TREECOL_PIXELS_N];
#endif
#ifdef COUNT_MASS_IN_GRAVTREE
    MyFloat tree_mass;
#endif
#ifdef CHIMES_STELLAR_FLUXES
    double chimes_flux_G0[CHIMES_LOCAL_UV_NBINS], chimes_flux_ion[CHIMES_LOCAL_UV_NBINS];
#endif
#ifdef RT_OTVET
    SymmetricTensor2<double> RT_ET[N_RT_FREQ_BINS];
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
    double incident_flux_uv, incident_flux_euv;
#endif
#ifdef SINK_COMPTON_HEATING
    double incident_flux_agn;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    double SubGrid_CosmicRayEnergyDensity;
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
    double Rad_E_gamma[N_RT_FREQ_BINS];
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
    Vec3<double> Rad_Flux[N_RT_FREQ_BINS];
#endif
#ifdef SINK_CALC_DISTANCES
    grav_sink_prox_accum_t sink_prox;
#endif
};
#ifdef GRAVTREE_STELLAR_SOURCE_CACHE
namespace {
constexpr unsigned stellar_source_cache_size = 4096;
struct StellarSourceCacheEntry {
    uint64_t epoch;
    int leaf;
    gravtree_source_inputs_t payload;
};
thread_local StellarSourceCacheEntry stellar_source_cache[stellar_source_cache_size]{};
uint64_t stellar_source_cache_epoch = 0;
}

void force_treewalk_begin_stellar_source_cache(void)
{
    /* Only the gravity driver advances the epoch, before the host threads run. */
    ++stellar_source_cache_epoch;
}
#endif

#define GRAV_WALK_MEMBER_IN_PLAY (-2)   /* resume_at value of a member taking part in the traversal (-1 is a valid tree index meaning "end of walk") */
#define GRAV_WALK_MEMBER_NEVER   (-3)   /* resume_at value of a member that never takes part */

struct GravWalkLeafState {
    const HostWalkShadowParticle *shadow;
    integertime time;
    int type;
};

struct GravWalkLeafSource {
    Vec3<double> pos, vel;
    double mass;
    GravWalkLeafState state;
};

/* Per-thread workspace of a packet walk: the members, the run of accepted records, and one
 * mask word set per record naming the members that accepted it. Members and masks are sized
 * from the packet capacity the caller chose, so a large configured packet size costs nothing
 * on a rank with one host target. */
#define GRAV_WALK_MASK_BITS 64
static inline int grav_walk_mask_words(int cap) {return (cap + GRAV_WALK_MASK_BITS - 1) / GRAV_WALK_MASK_BITS;}   /* per record: one bit per member the workspace can hold */
static inline size_t grav_walk_round64(size_t n) {return (n + 63) & ~((size_t) 63);}
size_t force_treewalk_workspace_bytes_per_thread(int cap)
{
    if(cap < 1) {cap = 1;}
    return grav_walk_round64(cap * sizeof(struct grav_walk_member_t))
         + grav_walk_round64(GRAVTREE_WALK_RECORD_CHUNK * sizeof(grav_walk_record_t))
         + grav_walk_round64(GRAVTREE_WALK_RECORD_CHUNK * sizeof(GravWalkLeafSource))
         + grav_walk_round64((size_t) GRAVTREE_WALK_RECORD_CHUNK * grav_walk_mask_words(cap) * sizeof(unsigned long long))
         + grav_walk_round64(2 * grav_walk_mask_words(cap) * sizeof(unsigned long long))
#if defined(RT_USE_GRAVTREE) || defined(COSMIC_RAY_SUBGRID_LEBRON)
         + grav_walk_round64(GRAVTREE_WALK_RECORD_CHUNK * sizeof(struct gravtree_source_inputs_t))
         + grav_walk_round64(GRAVTREE_WALK_RECORD_CHUNK)
#endif
         ;
}

namespace {
constexpr unsigned int TREE_LEAF_DRIFT_LOCKS = 1024;
struct alignas(64) TreeLeafDriftLock { std::mutex mtx; };
TreeLeafDriftLock tree_leaf_drift_locks[TREE_LEAF_DRIFT_LOCKS];

struct TreeLeafDirtyBatch {
    int indices[64];
    int count = 0;

    void flush()
    {
        if(count == 0) {return;}
#ifdef _OPENMP
#pragma omp critical(_gravity_leaf_dirty_batch_)
#endif
        {gizmo_mark_kernel_radius_dirty_indices(indices, count);}
        count = 0;
    }

    void add(int i)
    {
        indices[count++] = i;
        if(count == 64) {flush();}
    }

    ~TreeLeafDirtyBatch() {flush();}
};

#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#endif
void tree_leaf_bring_current(int i, integertime time, TreeLeafDirtyBatch &dirty)
{
    bool drifted = false;
    {
        std::lock_guard<std::mutex> guard(
            tree_leaf_drift_locks[(unsigned int)i & (TREE_LEAF_DRIFT_LOCKS - 1)].mtx);
        drifted = __atomic_load_n(&P[i].Ti_current, __ATOMIC_ACQUIRE) < time;
        if(drifted) {drift_particle(i, time);}
    }
    if(drifted) {dirty.add(i);}
}

/* Inspect each visited leaf before the target-specific acceptance test. An exceptional
 * drift repacks the shadow after publishing the live clock. Read that shadow only after
 * it publishes the walk time. */
inline GravWalkLeafState grav_walk_leaf_state(int i, integertime time, const HostWalkShadowParticle *shadow,
                                              TreeLeafDirtyBatch &dirty)
{
#if BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
    const bool may_repack = true;
#else
    const bool may_repack = false
#if (SINGLE_STAR_TIMESTEPPING > 0)
        || P[i].Type == 5
#endif
#if (defined(GENERAL_RELATIVITY) && defined(GR_DRIFT_REINVERTS)) || (defined(RT_USE_GRAVTREE) && defined(RT_FREEFREE))
        || P[i].Type == 0
#endif
        ;
#endif
    if(shadow && may_repack && __atomic_load_n(&shadow->Ti_current, __ATOMIC_ACQUIRE) != time) {shadow = nullptr;}
    if(shadow && (shadow->Flags & HOST_WALK_SHADOW_FLAG_GRAV_FALLBACK)) {shadow = nullptr;}
    integertime source_time = __atomic_load_n(shadow ? &shadow->Ti_current : &P[i].Ti_current, __ATOMIC_ACQUIRE);
    if(source_time > time) {endrun(90001051);}
    const int type = shadow ? shadow->Type : P[i].Type;
#if BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
    const bool needs_drift = source_time < time;
#else
    const bool needs_drift = source_time < time && (false
#if (SINGLE_STAR_TIMESTEPPING > 0)
        || (type == 5 && is_super_timestepped_sink(i, P))
#endif
#if defined(RT_USE_GRAVTREE) && defined(RT_FREEFREE)
        || type == 0
#elif defined(GENERAL_RELATIVITY) && defined(GR_DRIFT_REINVERTS)
        || (type == 0 && P[i].Mass > 0)
#endif
        );
#endif
    if(needs_drift) {
        tree_leaf_bring_current(i, time, dirty);
        source_time = time;
    }
    return {shadow, source_time, type};
}

template<bool need_velocity>
inline GravWalkLeafSource grav_walk_leaf_source(int i, const GravWalkLeafState &state, integertime time,
                                                const DriftKickTableView &tables)
{
    GravWalkLeafSource out = {};
    out.state = state;
    const auto *leaf = state.shadow;
    if(state.time >= time) {
        out.pos = leaf ? Vec3<double>{leaf->Pos[0], leaf->Pos[1], leaf->Pos[2]} : P[i].Pos;
        out.mass = leaf ? leaf->Mass : P[i].GravitatingMass();
        if constexpr (need_velocity) {
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
            out.vel = leaf ? Vec3<double>{leaf->Vel[0], leaf->Vel[1], leaf->Vel[2]} : P[i].Vel;
#else
            out.vel = P[i].Vel;
#endif
        }
        return out;
    }
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
    if(leaf && host_walk_shadow_has_straight_drift(*leaf)) {
        out.pos = host_walk_shadow_drift_position(*leaf, get_drift_factor_impl(state.time, time, 1.0, &tables));
        if constexpr (need_velocity) {out.vel = Vec3<double>{leaf->Vel[0], leaf->Vel[1], leaf->Vel[2]};}
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
        out.mass = leaf->Mass > 0 ? leaf->Mass : 0.0;
#else
        out.mass = leaf->Mass;
#endif
        return out;
    }
#endif
    particle_motion_prediction motion(P, CellP, i);
    predict_particle_motion(motion, time, &tables);
    out.pos = motion.pos_;
    if constexpr (need_velocity) {out.vel = motion.vel_;}
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
    const volatile int source_gravitates = P[i].GravitatingMass() > 0;
    out.mass = source_gravitates ? motion.mass_ : 0.0;
#else
    out.mass = motion.mass_;
#endif
    return out;
}
}

/* Walk the tree once for a packet of targets and accumulate every target's tree force.
 *
 * The traversal is shared: a node is descended when any member needs it opened. The
 * decisions are not shared: at every node each member still taking part applies its own
 * opening criterion (its own separation, softening, acceleration and type), and a member
 * that accepts or passes a node the packet then descends sits out until the traversal
 * reaches that node's sibling, which in this tree's depth-first order is the first index
 * visited after the node's subtree. Each member therefore judges exactly the nodes its
 * own walk would visit, in the same order, and its accepted elements are the same sequence
 * its own walk would accumulate. Terminal elements (particles, imported leaves, imported
 * aggregates that arrived without children) never descend and are judged per member as
 * before.
 *
 * Each accepted leaf record carries one prediction at the walk time, shared by every
 * member that accepted it. Nodes are brought to the walk time before acceptance.
 *
 * Nothing a packet of several targets produces reaches the particles, the cost counters or
 * the import diagnostics until the whole packet has completed. A packet that meets a
 * pseudo-particle returns 0 having written nothing, and the caller walks each of its
 * members alone: a packet of one records the pseudo-particle as before and returns 1, or -1
 * when the detector table is full (then, as before, nothing is written for that target but
 * the diagnostics it noted stand). On 1, ninter_out[m] holds each member's interaction count.
 * workspace is this thread's block of force_treewalk_workspace_bytes_per_thread(cap) bytes;
 * n_targets <= cap. */
/* Read-only node geometry/velocity prediction from compact host-DRAM GravHostNode.
 * Matches force_drift_node() and gpu_grav_node_motion_at() identically without
 * mutating device-resident Nodes[]/Extnodes[], taking drift locks, or dirtying
 * the device SoA mirror. Returns 0 on success, 1 if node_ti > ti_Current, or 2
 * if a kicked node behind ti_Current violates Ti_lastkicked == Ti_current. */
static inline int grav_host_predict_node(const GravHostNode &hn,
                                         integertime ti_Current,
                                         const DriftKickTableView &drift_tables,
                                         integertime &last_ti,
                                         double &last_dt_widen,
                                         node_motion_prediction &m)
{
    for(int j = 0; j < 3; j++) {
        m.s_[j]  = (MyFloat) hn.s[j];
        m.vs_[j] = (MyFloat) hn.vs[j];
        m.dp_[j] = 0;
    }
    m.len_  = (MyFloat) hn.len;
    m.mass_ = hn.mass;
    m.vmax_ = hn.vmax;
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    for(int j = 0; j < 3; j++) {
        m.rt_s_[j]  = hn.rt_source_lum_s[j];
        m.rt_vs_[j] = hn.rt_source_lum_vs[j];
        m.rt_dp_[j] = 0;
    }
    m.lum_tot_ = 0;
#endif
#ifdef DM_SCALARFIELD_SCREENING
    for(int j = 0; j < 3; j++) {
        m.s_dm_[j]  = hn.s_dm[j];
        m.vs_dm_[j] = hn.vs_dm[j];
        m.dp_dm_[j] = 0;
    }
    m.mass_dm_ = (double) hn.mass_dm;
#endif
#ifdef SINK_NODE_MOTION_TRACKED
    for(int j = 0; j < 3; j++) {
        m.sink_pos_[j] = hn.sink_pos[j];
        m.sink_vel_[j] = hn.sink_vel[j];
        m.sink_dp_[j]  = 0;
    }
    m.sink_mass_ = (double) hn.sink_mass;
#endif
    const integertime node_ti = hn.ti_current;
    if(node_ti == ti_Current) {return 0;}
    if(node_ti > ti_Current)  {return 1;}

    if(hn.bitflags & (1u << BITFLAG_NODEHASBEENKICKED)) {
        if(hn.ti_lastkicked != node_ti) {return 2;}
        for(int j = 0; j < 3; j++) {m.dp_[j] = (MyDouble) hn.dp[j];}
#ifdef RT_SEPARATELY_TRACK_LUMPOS
        for(int j = 0; j < 3; j++) {m.rt_dp_[j] = hn.rt_source_lum_dp[j];}
        {double l = 0; for(int b = 0; b < N_RT_FREQ_BINS; b++) {l += (double) hn.stellar_lum[b];} m.lum_tot_ = l;}
#endif
#ifdef DM_SCALARFIELD_SCREENING
        for(int j = 0; j < 3; j++) {m.dp_dm_[j] = hn.dp_dm[j];}
#endif
#ifdef SINK_NODE_MOTION_TRACKED
        for(int j = 0; j < 3; j++) {m.sink_dp_[j] = hn.sink_dp[j];}
#endif
        node_motion_fold_kick(m);
    }
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    const double dilation = node_timestep_dilation_factor_at(Vec3<double>{(double) m.s_[0], (double) m.s_[1], (double) m.s_[2]});
    double dt_drift, dt_widen;
    node_motion_intervals(node_ti, ti_Current, dilation, &drift_tables, dt_drift, dt_widen);
#else
    if(node_ti != last_ti) {
        last_ti = node_ti;
        last_dt_widen = get_drift_factor_impl(node_ti, ti_Current, 1.0, &drift_tables);
    }
    const double dt_drift = last_dt_widen;
    const double dt_widen = last_dt_widen;
#endif
    node_motion_advance(m, dt_drift, dt_widen);
    return 0;
}

int force_treeevaluate(const int *targets, int n_targets, int cap, int *ninter_out, void *workspace,
                       int *exportflag, int *exportnodecount, int *exportindex)
{
    struct NODE *nop = 0;
    int no, nexp, task, treeBase = All.TreeNodeIndexBase, treeSlots = All.TreeParticleSlots;
    long bunchSize = All.BunchSize; int maxNodes = MaxNodes; int maxForeignNodes = MaxForeignNodes; integertime ti_Current = All.Ti_Current;    /* maxForeignNodes shifts pseudo-particle range above the foreign-node range */
    const DriftKickTableView drift_tables = drift_kick_table_view_host();
    const int target = targets[0];   /* the target the import detector records for a packet of one (n_targets == 1 is the only case that reaches it) */
#ifdef RT_USE_TREECOL_FOR_NH
    double angular_bin_size = 4*M_PI / RT_USE_TREECOL_FOR_NH;
#endif
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    double gasmass;
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
    double center[3]={0};
#ifdef BOX_PERIODIC
    center[0] = 0.5 * boxSize_X; center[1] = 0.5 * boxSize_Y; center[2] = 0.5 * boxSize_Z;
#endif
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    double cr_injection = 0;
    /* per-call CR gate + max stream time, hoisted from the accumulation (the time helper is host-only; value is interaction-independent) */
    int cr_active_gate = (All.Time > All.TimeBegin) ? 1 : 0; double cr_t_max = 0;
    if(cr_active_gate) {cr_t_max = DMIN(1., evaluate_time_since_t_initial_in_Gyr(All.TimeBegin))/UNIT_TIME_IN_GYR;}
#endif
#ifdef RT_USE_GRAVTREE
    double mass_stellarlum[N_RT_FREQ_BINS]; int k_freq; for(k_freq=0;k_freq<N_RT_FREQ_BINS;k_freq++) {mass_stellarlum[k_freq]=0;}
#ifdef CHIMES_STELLAR_FLUXES
    double chimes_mass_stellarlum_G0[CHIMES_LOCAL_UV_NBINS]={0}, chimes_mass_stellarlum_ion[CHIMES_LOCAL_UV_NBINS]={0};
#endif
#endif

    /* the workspace: the members, the run of records and their masks, and where compiled the
       per-run payload cache */
    if(cap < 1) {cap = 1;}
    if(n_targets < 1 || n_targets > cap || cap > TREE_QUERY_PACKET_SIZE) {endrun(90001054); return -1;}
    /* the members taking part; with a packet size of one this is the constant 1, so every loop
       over members below collapses to its single iteration, and the per-record bookkeeping that
       only several members need (which members accepted a record; whether a leaf's payload has
       already been derived for another member) is left out at compile time */
    constexpr int packet_of_one = (TREE_QUERY_PACKET_SIZE == 1);
    const int n_members = packet_of_one ? 1 : n_targets;
    const int mask_words = packet_of_one ? 1 : grav_walk_mask_words(cap);   /* sized by what this call's workspace holds, not by the configured packet size */
    char *ws = (char *) workspace;
    struct grav_walk_member_t *members = (struct grav_walk_member_t *) ws; ws += grav_walk_round64(cap * sizeof(struct grav_walk_member_t));
    grav_walk_record_t *records = (grav_walk_record_t *) ws; ws += grav_walk_round64(GRAVTREE_WALK_RECORD_CHUNK * sizeof(grav_walk_record_t));
    GravWalkLeafSource *leaf_sources = (GravWalkLeafSource *) ws; ws += grav_walk_round64(GRAVTREE_WALK_RECORD_CHUNK * sizeof(GravWalkLeafSource));
    unsigned long long *masks = (unsigned long long *) ws; ws += grav_walk_round64((size_t) GRAVTREE_WALK_RECORD_CHUNK * mask_words * sizeof(unsigned long long));
    /* the node's scratch masks: one word each for a packet of one (a register), otherwise a word per
       64 members the workspace holds, kept in the workspace */
    unsigned long long single_accept_mask[1], single_opened_mask[1];
    unsigned long long *accept_mask = packet_of_one ? single_accept_mask : (unsigned long long *) ws;
    unsigned long long *opened_mask = packet_of_one ? single_opened_mask : (unsigned long long *) ws + mask_words;
    ws += grav_walk_round64(2 * mask_words * sizeof(unsigned long long));
#if defined(RT_USE_GRAVTREE) || defined(COSMIC_RAY_SUBGRID_LEBRON)
    /* a leaf's RT / sink / CR payload, derived once per run of records for the members that consume it */
    struct gravtree_source_inputs_t *payloads = (struct gravtree_source_inputs_t *) ws; ws += grav_walk_round64(GRAVTREE_WALK_RECORD_CHUNK * sizeof(struct gravtree_source_inputs_t));
    unsigned char *payload_loaded = (unsigned char *) ws;
#endif
    TreeLeafDirtyBatch dirty_leaves;
    int n_records = 0;
    const ModeBHostTreeView *hv_grav = mode_b_host_tree_view_if_ready();
    const GravHostTreeView  *gv_grav = grav_host_tree_view_if_ready();
    integertime ght_last_ti = -1;
    double ght_last_dt_widen = 0.0;
    int shadow_n = 0;
    const HostWalkShadowParticle *walk_shadow = host_walk_shadow_ptr(&shadow_n);
    const int *nextnode_host = (hv_grav && hv_grav->nextnode) ? hv_grav->nextnode : Nextnode;
#define GRAV_WALK_MASK_SET(mask, m)  ((mask)[(m) / GRAV_WALK_MASK_BITS] |= (1ULL << ((m) % GRAV_WALK_MASK_BITS)))
#define GRAV_WALK_MASK_TEST(mask, m) (((mask)[(m) / GRAV_WALK_MASK_BITS] >> ((m) % GRAV_WALK_MASK_BITS)) & 1ULL)

    /* Import-completeness notes are held here until the packet completes (a packet of several
     * that is abandoned for a pseudo-particle must leave no trace of the walk it did not
     * finish), then handed to the shared counters through the same calls as before. */
    struct {
        long long count, unshippable;
        int have_example, node, ptype;
        unsigned long long id;
        double len, mass;
        int nodes[64], n_nodes, overflow;
    } notes = {0, 0, 0, 0, 0, 0ULL, 0.0, 0.0, {0}, 0, 0};
    auto commit_notes = [&]()
    {
        if(notes.have_example) {gravity_note_incomplete_import(notes.node, notes.id, notes.ptype, notes.len, notes.mass);}
        gravity_note_incomplete_import_count(notes.count - (notes.have_example ? 1 : 0));
        if(notes.n_nodes > 0 || notes.overflow) {gravity_note_incomplete_import_nodes(notes.nodes, notes.n_nodes, notes.overflow);}
        gravity_note_unshippable_import(notes.unshippable);
    };

    /* the members: each target's inputs to the walk, and zeroed accumulators */
    for(int m = 0; m < n_members; m++)
    {
        struct grav_walk_member_t &mem = members[m];
        const int tm = targets[m];
        const auto *tleaf = (walk_shadow && tm >= 0 && tm < shadow_n) ? &walk_shadow[tm] : nullptr;
        if(tleaf && ((tleaf->Flags & HOST_WALK_SHADOW_FLAG_GRAV_FALLBACK) ||
                     __atomic_load_n(&tleaf->Ti_current, __ATOMIC_ACQUIRE) != ti_Current)) {tleaf = nullptr;}
        mem.target = tm; mem.resume_at = GRAV_WALK_MEMBER_IN_PLAY;
        mem.zeta = 0;
        mem.open.pos = tleaf ? Vec3<double>{tleaf->Pos[0], tleaf->Pos[1], tleaf->Pos[2]} : P[tm].Pos;
        mem.open.ptype = tleaf ? tleaf->Type : P[tm].Type;
        mem.open.soft = (tleaf && !(tleaf->Flags & HOST_WALK_SHADOW_FLAG_FORCE_SOFT_MISMATCH))
            ? tleaf->Softening : ForceSoftening_KernelRadius(tm);
        mem.open.aold = All.ErrTolForceAcc * P[tm].OldAcc;
        mem.pmass = tleaf ? tleaf->Mass : P[tm].Mass;
#if defined(SINGLE_STAR_TIMESTEPPING) || defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
        mem.vel = tleaf ? Vec3<double>{tleaf->Vel[0], tleaf->Vel[1], tleaf->Vel[2]} : P[tm].Vel;
#else
        mem.vel = P[tm].Vel;
#endif
#endif
        double sink_mass = 0; (void) sink_mass;
#if defined(SINK_DYNFRICTION_FROMTREE)
        if(mem.open.ptype == 5) {sink_mass = P[tm].Sink_Mass;}
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || defined(ADAPTIVE_GRAVSOFT_FORALL)
        grav_target_select_soft_and_zeta(mem.open.ptype, P[tm].AGS_zeta, mem.open.soft, mem.zeta);
#endif
#ifdef PMGRID
        double rcut = All.Rcut[0], asmth = All.Asmth[0];
#if defined(PM_PLACEHIGHRESREGION)
        if(pmforce_is_particle_high_res(mem.open.ptype, mem.open.pos)) {rcut = All.Rcut[1]; asmth = All.Asmth[1];}
#endif
        mem.open.rcut = rcut; mem.open.rcut2 = rcut * rcut;
#endif
        if(mem.pmass <= 0) {mem.resume_at = GRAV_WALK_MEMBER_NEVER;} /* a massless target: nothing to compute, nothing to write */
        int AGS_kernel_shared_BITFLAG = ags_gravity_kernel_shared_BITFLAG(mem.open.ptype); // determine allowed particle types for correction terms for adaptive gravitational softening terms
        /* read-only PM short-range config for the shared force helpers (empty when !PMGRID;
         * built once per target after the PM_PLACEHIGHRESREGION rcut/asmth override above). */
        grav_pm_shortrange_t pm{};
#ifdef PMGRID
        pm.rcut = rcut; pm.rcut2 = mem.open.rcut2; pm.asmthfac = grav_pm_asmthfac(asmth); pm.shortrange_tab = shortrange_table;
#ifdef EVALPOTENTIAL
        pm.shortrange_pot_tab = shortrange_table_potential;
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
        pm.shortrange_tidal_tab = shortrange_table_tidal;
#endif
#endif
        /* the target's inputs to the shared pair evaluation, fixed for this walk */
        grav_pair_tgt_t tgt{}; tgt.ptype = mem.open.ptype; tgt.pmass = mem.pmass; tgt.h = mem.open.soft; tgt.zeta = mem.zeta; tgt.ags_bitflag = AGS_kernel_shared_BITFLAG; tgt.pm = pm;
#ifdef STELLAR_DILATION_LOCAL_FRAME
        tgt.stellar_r_loc = (mem.open.ptype == 4) ? grav_stellar_effective_radius((double)P[tm].StellarDilationRadius, mem.open.soft) : 0.0;
#endif
#ifdef SINK_DYNFRICTION_FROMTREE
        tgt.sink_mass = sink_mass;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
        tgt.i_zeta_tidal_tensorps_prevstep = P[tm].tidal_tensorps_prevstep;
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
        tgt.pos = mem.open.pos; tgt.center[0] = center[0]; tgt.center[1] = center[1]; tgt.center[2] = center[2];
#endif
        mem.tgt = tgt;
#ifdef RT_USE_GRAVTREE
        mem.valid_gas_particle_for_rt = grav_target_valid_gas_for_rt(mem.open.ptype, mem.open.soft, mem.pmass);
#ifdef HYDRO_MULTIFLUID_DM
        if(mem.valid_gas_particle_for_rt && P[tm].FluidType == FLUID_DM) {mem.valid_gas_particle_for_rt = 0;} /* the dark fluid takes no baryonic radiation */
#endif
#if defined(RT_LEBRON) && !defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
        if(mem.valid_gas_particle_for_rt)
        {
            double kappa_eff[N_RT_FREQ_BINS]; int kf; for(kf=0;kf<N_RT_FREQ_BINS;kf++) {kappa_eff[kf] = rt_kappa(-1,kf, P, CellP);} // rt_kappa is in physical code units (needs the walk's particle pointers, so evaluated here)
            grav_target_rt_fac_stellum(mem.open.soft, mem.pmass, kappa_eff, mem.fac_stellum);
        }
#endif
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
        mem.m_enc_in_rcrit = 0; mem.r_for_total_menclosed = grav_target_menc_radius(mem.open.soft); /* baseline Rcrit_min applied in the helper, otherwise we get statistics that are very noisy */
#endif
        /* the accumulators the shared pair evaluation writes (acceleration, potential, interaction
           count, and the tidal / jerk / tidal-zeta terms where compiled), and the walker's own */
        grav_pair_acc_init(mem.out);
#ifdef RT_USE_TREECOL_FOR_NH
        {int k; for(k=0; k<RT_USE_TREECOL_FOR_NH; k++) {mem.treecol_angular_bins[k] = 0;}}
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
        for(int k = 0; k < TREECOL_PIXELS_N; k++) {mem.treecol_pixel_column[k] = 0;}
#endif
#ifdef COUNT_MASS_IN_GRAVTREE
        mem.tree_mass = 0;
#endif
#ifdef CHIMES_STELLAR_FLUXES
        {int kc; for(kc=0; kc<CHIMES_LOCAL_UV_NBINS; kc++) {mem.chimes_flux_G0[kc] = 0; mem.chimes_flux_ion[kc] = 0;}}
#endif
#ifdef RT_OTVET
        {int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {mem.RT_ET[kf] = {};}}
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
        mem.incident_flux_uv = 0; mem.incident_flux_euv = 0;
#endif
#ifdef SINK_COMPTON_HEATING
        mem.incident_flux_agn = 0;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
        mem.SubGrid_CosmicRayEnergyDensity = 0;
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
        {int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {mem.Rad_E_gamma[kf] = 0;}}
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
        {int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {mem.Rad_Flux[kf] = {};}}
#endif
#ifdef SINK_CALC_DISTANCES
        grav_sink_prox_accum_init(mem.sink_prox); /* nearest-sink + single-star timestep/binary accumulators (gravtree_force_kernel.h) */
#endif
    }


    /* Evaluate a run of accepted elements for every member that accepted each, member by member:
       a member's inputs and accumulators are held in locals for the whole run (the compiler keeps
       them in registers, which is what the pair evaluation's cost depends on), and each element
       it accepted is loaded again from the tree, from its index alone, in acceptance order: a
       particle leaf from P[], a node from Nodes[]/Extnodes[] and the foreign-leaf sidecars. A
       leaf's luminosity / cosmic-ray payload is derived once per run and shared by the members
       that consume it. Every source drift happened during the traversal that accepted the
       element, and drifting is idempotent within a step, so the state read here is the state
       the element had when it was accepted; a Hermite-owned source is predicted from that state,
       as it was before the traversal and the evaluation were separated. A source found not
       drifted, or a node whose classification no longer matches its record, is a broken
       invariant and stops the run. */
    auto evaluate_records = [&](const grav_walk_record_t *rec, const unsigned long long *rec_masks, int n_rec)
    {
#if defined(RT_USE_GRAVTREE) || defined(COSMIC_RAY_SUBGRID_LEBRON)
        if(!packet_of_one) {for(int irec = 0; irec < n_rec; irec++) {payload_loaded[irec] = 0;}}
#endif
        for(int m = 0; m < n_members; m++)
        {
            struct grav_walk_member_t &mem = members[m];
            if(mem.resume_at == GRAV_WALK_MEMBER_NEVER) {continue;}
            if(!packet_of_one)
            {   /* nothing in this run for a member that accepted none of it */
                unsigned long long any = 0;
                for(int irec = 0; irec < n_rec; irec++) {any |= rec_masks[(size_t) irec * mask_words + m / GRAV_WALK_MASK_BITS] & (1ULL << (m % GRAV_WALK_MASK_BITS));}
                if(!any) {continue;}
            }
            /* the member's inputs, fixed for the walk */
            const Vec3<double> pos = mem.open.pos; const int ptype = mem.open.ptype; const double soft = mem.open.soft, pmass = mem.pmass; (void) soft; (void) pmass;
#if defined(SINGLE_STAR_TIMESTEPPING) || defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
            const Vec3<double> vel = mem.vel;
#endif
            const grav_pair_tgt_t tgt = mem.tgt;
#ifdef RT_USE_GRAVTREE
            const int valid_gas_particle_for_rt = mem.valid_gas_particle_for_rt;
            Vec3<double> d_stellarlum = {};
#ifdef SINK_PHOTONMOMENTUM
            double mass_sinklumwt_forradfb=0; // convert bh luminosity to our tree units
#endif
#endif
#ifdef DM_SCALARFIELD_SCREENING
            Vec3<double> d_dm = {}; double mass_dm = 0;
#endif
            /* the member's accumulators, taken up for this run and put back after it */
            grav_pair_acc_t out = mem.out;
#ifdef COUNT_MASS_IN_GRAVTREE
            MyFloat tree_mass = mem.tree_mass;
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
            double m_enc_in_rcrit = mem.m_enc_in_rcrit; const double r_for_total_menclosed = mem.r_for_total_menclosed;
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
            double incident_flux_uv = mem.incident_flux_uv, incident_flux_euv = mem.incident_flux_euv;
#endif
#ifdef SINK_COMPTON_HEATING
            double incident_flux_agn = mem.incident_flux_agn;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
            double SubGrid_CosmicRayEnergyDensity = mem.SubGrid_CosmicRayEnergyDensity;
#endif
#ifdef SINK_CALC_DISTANCES
            grav_sink_prox_accum_t sink_prox = mem.sink_prox;
#endif

            for(int irec = 0; irec < n_rec; irec++)
            {
                if(!packet_of_one && !GRAV_WALK_MASK_TEST(rec_masks + (size_t) irec * mask_words, m)) {continue;}
                const int no = rec[irec].no;
                grav_pair_src_t src;   /* dr, r2, mass are assigned on every path that reaches the evaluation */
                Vec3<double> &dr = src.dr; double &r2 = src.r2, &mass = src.mass, &h_p = src.h_p, &zeta_sec = src.zeta_sec; int &ptype_sec = src.ptype_sec;
                h_p = -1; ptype_sec = -1; zeta_sec = 0;
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
                Vec3<double> &dv = src.dv;
#endif
#if defined(SINK_DYNFRICTION_FROMTREE)
                double &m_j_eff_for_df = src.m_j_eff_for_df;
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
                double &r_source = src.r_source;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
                SymmetricTensor2<double> &j_zeta_tidal_tensorps_prevstep = src.j_zeta_tidal_tensorps_prevstep;
#endif
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
                gasmass=0; /* reset per interaction: non-gas leaf sources carry NO gas mass. Without this, a
                            * non-gas leaf inherits the stale gasmass of an earlier source (or garbage before the
                            * first assignment) and the TREECOL column estimate fabricates contributions through
                            * dark-matter/star particles. Nodes assign unconditionally below; only gas leaves
                            * (and the sink alpha-disk reservoir, where enabled) carry gas mass. */
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
                double dustmass = 0;
#endif
                if(no < treeSlots) /* this is a particle, we will use it */
                {
                    const auto &source = leaf_sources[irec];
                    const auto *leaf = source.state.shadow;
                    const int src_type = source.state.type;
                    const Vec3<double> &src_pos = source.pos;
                    dr = src_pos - pos;
#ifdef STELLAR_DILATION_LOCAL_FRAME
                    src.is_stellar_source = (ptype == 4 && src_type == 4) ? 1 : 0;
                    if(src.is_stellar_source) {
                        src.stellar_velocity = source.vel;
#ifdef BOX_SHEARING
                        NGB_SHEARBOX_BOUNDARY_VELCORR_(pos, src_pos, src.stellar_velocity, -1);
#endif
                    }
#endif
                    GRAVITY_NEAREST_XYZ(dr[0],dr[1],dr[2],-1);
                    r2 = dr.norm_sq();
                    mass = source.mass;

#ifdef GRAVITY_SPHERICAL_SYMMETRY
                    r_source = grav_spherical_symmetry_r_from_center(src_pos[0],src_pos[1],src_pos[2],center[0],center[1],center[2]);
#endif
#if defined(COMPUTE_JERK_IN_GRAVTREE)
                    dv = source.vel - vel;
#elif defined(SINK_DYNFRICTION_FROMTREE)
                    if(ptype == 5) {dv = source.vel - vel;}
#endif
#if defined(SINK_DYNFRICTION_FROMTREE)
                    m_j_eff_for_df = mass;
#endif
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
                    if(src_type == 0) {gasmass = mass;}
#if defined(SINK_ALPHADISK_ACCRETION) && defined(RT_USE_TREECOL_FOR_NH)
                    if(src_type == 5) {gasmass = P[no].Sink_Mass_Reservoir;} // gas at the inner edge of a disk should not see a hole due to the sink
#endif
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
                    if(ptype == 0) {dustmass = treecol_pixels_dust_mass(no, P[no].Mass, P, CellP);}
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
                    j_zeta_tidal_tensorps_prevstep=P[no].tidal_tensorps_prevstep;
#endif

                    /* only proceed if the mass is positive and there is separation! */
                    if((r2 > 0) && (mass > 0))
                    {

#ifdef SINK_CALC_DISTANCES
                        /* nearest-sink + single-star timestep/binary tracking via the shared helper (gravtree_force_kernel.h) */
                        grav_sink_prox_target_t prox_target = {}; prox_target.ptype = ptype; prox_target.pmass = pmass; prox_target.soft = soft;
#if defined(SINGLE_STAR_TIMESTEPPING)
                        prox_target.vel = vel;
#endif
                        grav_sink_prox_leaf_src_t prox_src = {};
                        prox_src.src_type = src_type;
                        prox_src.src_mass = mass;
#if defined(SPECIAL_POINT_WEIGHTED_MOTION) || defined(SPECIAL_POINT_MOTION) || defined(SINGLE_STAR_TIMESTEPPING)
                        if(src_type == SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES
#ifdef SPECIAL_POINT_WEIGHTED_MOTION
                           || ptype == SPECIAL_POINT_TYPE_FOR_NODE_DISTANCES
#endif
                        ) {
                            prox_src.motion.vel = source.vel;
#if defined(SPECIAL_POINT_MOTION) || defined(SPECIAL_POINT_WEIGHTED_MOTION)
                            prox_src.motion.acc = P[no].Acc_Total_PrevStep;
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
                            prox_src.motion.max_feedback_vel = P[no].MaxFeedbackVel;
#endif
                        }
#endif
                        grav_sink_prox_leaf_accumulate(r2, dr, prox_target, prox_src, sink_prox);
#endif // SINK_CALC_DISTANCES

#if defined(RT_USE_GRAVTREE) || defined(COSMIC_RAY_SUBGRID_LEBRON)
                        /* The source's RT / sink / CR payload through the shared gates (gravtree_moment_sources.h),
                           derived once per run for the members that consume it, so a
                           target that is not a valid RT receiver does no luminosity work it never did */
                        int need_source_payload = 0;
#ifdef COSMIC_RAY_SUBGRID_LEBRON
                        need_source_payload = 1;
#else
                        need_source_payload = valid_gas_particle_for_rt;
#endif
                        const bool leaf_may_have_rt = !leaf || ((leaf->Flags & HOST_WALK_SHADOW_FLAG_RT_SOURCE) != 0);
                        const gravtree_source_inputs_t *payload = &payloads[irec];
                        if(leaf_may_have_rt && need_source_payload && (packet_of_one || !payload_loaded[irec])) {
#ifdef GRAVTREE_STELLAR_SOURCE_CACHE
                            /* The shadow is available only on coherent device-resident storage.
                             * Non-gas source inputs stay fixed through this walk.
                             * Gas emission is evaluated per run. */
                            if(leaf && src_type > 0) {
                                auto& entry = stellar_source_cache[(unsigned)no & (stellar_source_cache_size - 1)];
                                if(entry.epoch != stellar_source_cache_epoch || entry.leaf != no) {
                                    gravtree_fill_particle_source_inputs(no, P, CellP, &entry.payload);
                                    entry.leaf = no;
                                    entry.epoch = stellar_source_cache_epoch;
                                }
                                if(packet_of_one) {payload = &entry.payload;}
                                else {payloads[irec] = entry.payload;}
                            } else
#endif
                            {
                                gravtree_fill_particle_source_inputs(no, P, CellP, &payloads[irec]);
                            }
                            if(!packet_of_one) {payload_loaded[irec] = 1;}
                        }
                        const gravtree_source_inputs_t& source_payload = *payload;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
                        cr_injection = source_payload.cr_inject;
#endif

#ifdef RT_USE_GRAVTREE
                        if(valid_gas_particle_for_rt)    /* we have a (valid) gas particle as target */
                        {
                            d_stellarlum=dr;
                            int kf; for(kf=0;kf<N_RT_FREQ_BINS;kf++) {if(leaf_may_have_rt && source_payload.rt_active) {mass_stellarlum[kf]=source_payload.src_lum[kf];} else {mass_stellarlum[kf]=0;}}
#ifdef CHIMES_STELLAR_FLUXES
                            for(kf = 0; kf < CHIMES_LOCAL_UV_NBINS; kf++)
                            {
                                if(leaf_may_have_rt && source_payload.rt_active) {chimes_mass_stellarlum_G0[kf] = source_payload.src_lum_G0[kf]; chimes_mass_stellarlum_ion[kf] = source_payload.src_lum_ion[kf];} else {chimes_mass_stellarlum_G0[kf] = 0; chimes_mass_stellarlum_ion[kf] = 0;}
                            }
#endif
#ifdef SINK_PHOTONMOMENTUM
                            mass_sinklumwt_forradfb=0;
                            if(src_type == 5)
                            {
                                double bhlum_t = source_payload.bh_active ? (double) source_payload.bh_lum : 0.0;
                                Vec3<double> bh_angle = source_payload.bh_active ? Vec3<double>{(double) source_payload.bh_angle[0], (double) source_payload.bh_angle[1], (double) source_payload.bh_angle[2]} : Vec3<double>{0,0,0};
                                mass_sinklumwt_forradfb = sink_fb_angleweight(bhlum_t, bh_angle, dr[0],dr[1],dr[2]);
                            }
#endif
                        }
#endif // RT_USE_GRAVTREE

#ifdef DM_SCALARFIELD_SCREENING
                        if(ptype != 0) {if(src_type == 1) {d_dm = dr; mass_dm = mass;} else {d_dm = {}; mass_dm = 0;}} /* we have a dark matter particle as target */
#endif

                        h_p = leaf ? leaf->Softening : ForceSoftening_KernelRadius(no);
                        ptype_sec=src_type; zeta_sec=0; /* set secondary softening and zeta term */
#ifdef ADAPTIVE_GRAVSOFT_FORGAS
                        if(ptype_sec==0) {zeta_sec=leaf ? leaf->AgsZeta : P[no].AGS_zeta;}
#elif defined(ADAPTIVE_GRAVSOFT_FORALL)
                        zeta_sec=leaf ? leaf->AgsZeta : P[no].AGS_zeta;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FORALL
                        /* ags_density_isactive_P resets zeta for these types on a real drift. */
                        if(source.state.time < ti_Current && !((1u << src_type) & ADAPTIVE_GRAVSOFT_FORALL)
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
                           && !CBE_INTEGRATOR_RAD_DOES_TYPE(src_type)
#endif
                          ) {zeta_sec = 0;}
#endif
                    } // closes (if((r2 > 0) && (mass > 0))) check

                }
                else /* we have an internal node the traversal accepted */
                {
                    const GravHostNode *ghn = grav_host_node_ptr(gv_grav, no);
                    node_motion_prediction ght_pred;
                    struct NODE *nop = ghn ? NULL : &Nodes[no];
                    int in_foreign = (no >= treeBase + maxNodes && no < treeBase + maxNodes + maxForeignNodes);
                    int    fl_tag = 0, fl_type = -1;
                    double fl_zeta = 0.0, fl_soft = 0.0;
                    unsigned int node_bf = 0;
                    Vec3<double> node_s;
                    Vec3<double> node_vs_val{0, 0, 0};
                    double node_maxsoft = 0.0;
                    long node_npart = 0;
#ifdef RT_SEPARATELY_TRACK_LUMPOS
                    Vec3<double> node_rt_s{0, 0, 0};
#endif
#ifdef DM_SCALARFIELD_SCREENING
                    Vec3<double> node_s_dm{0, 0, 0};
                    double node_mass_dm = 0.0;
#endif
#ifdef SINK_CALC_DISTANCES
                    double node_sink_mass = 0.0;
                    Vec3<double> node_sink_pos{0, 0, 0};
#if defined(SINGLE_STAR_TIMESTEPPING) || defined(SPECIAL_POINT_MOTION)
                    Vec3<double> node_sink_vel{0, 0, 0};
#endif
#endif
                    if(ghn) {
                        const int pred_rc = grav_host_predict_node(*ghn, ti_Current, drift_tables, ght_last_ti, ght_last_dt_widen, ght_pred);
                        if(pred_rc == 1) {endrun(90001052);}
                        else if(pred_rc == 2) {endrun(90001007);}
                        fl_tag  = ghn->fl_tag;
                        fl_type = ghn->fl_type;
                        fl_zeta = ghn->fl_zeta;
                        fl_soft = ghn->fl_soft;
                        node_bf = ghn->bitflags;
                        if(fl_tag != rec[irec].leaf_tag || grav_classify_node(in_foreign, fl_tag, ghn->nextnode, node_bf) != rec[irec].kind) {endrun(90001053);}
                        mass         = ghn->mass;
                        node_s       = Vec3<double>{(double) ght_pred.s_[0], (double) ght_pred.s_[1], (double) ght_pred.s_[2]};
                        node_vs_val  = Vec3<double>{(double) ght_pred.vs_[0], (double) ght_pred.vs_[1], (double) ght_pred.vs_[2]};
                        node_maxsoft = ghn->maxsoft;
                        node_npart   = ghn->N_part;
#ifdef RT_SEPARATELY_TRACK_LUMPOS
                        node_rt_s    = Vec3<double>{(double) ght_pred.rt_s_[0], (double) ght_pred.rt_s_[1], (double) ght_pred.rt_s_[2]};
#endif
#ifdef DM_SCALARFIELD_SCREENING
                        node_s_dm    = Vec3<double>{(double) ght_pred.s_dm_[0], (double) ght_pred.s_dm_[1], (double) ght_pred.s_dm_[2]};
                        node_mass_dm = (double) ghn->mass_dm;
#endif
#ifdef SINK_CALC_DISTANCES
                        node_sink_mass = (double) ghn->sink_mass;
#ifdef SINK_NODE_MOTION_TRACKED
                        node_sink_pos  = Vec3<double>{(double) ght_pred.sink_pos_[0], (double) ght_pred.sink_pos_[1], (double) ght_pred.sink_pos_[2]};
#if defined(SINGLE_STAR_TIMESTEPPING) || defined(SPECIAL_POINT_MOTION)
                        node_sink_vel  = Vec3<double>{(double) ght_pred.sink_vel_[0], (double) ght_pred.sink_vel_[1], (double) ght_pred.sink_vel_[2]};
#endif
#else
                        node_sink_pos  = ghn->sink_pos;
#endif
#endif
                    } else {
                        if(nop->Ti_current != ti_Current) {endrun(90001052);}   /* accepted during traversal, which drifted it */
                        /* Foreign-leaf identity lookup (host sidecar; foreign_slot = no-(treeBase+maxNodes),
                         * EXPLICIT and bounds-checked -- not the node index no-treeBase). */
                        if(in_foreign && ForeignLeafTag) {
                            int fs = no - (treeBase + maxNodes);
                            if(fs >= 0 && fs < AllocatedForeignNodes) {
                                fl_tag  = ForeignLeafTag[fs];
                                fl_type = ForeignLeafType[fs];
                                fl_zeta = (double) ForeignLeafZeta[fs];
                                fl_soft = (double) ForeignLeafSoft[fs];
                            }
                        }
                        node_bf = nop->u.d.bitflags;
                        if(fl_tag != rec[irec].leaf_tag || grav_classify_node(in_foreign, fl_tag, nop->u.d.nextnode, node_bf) != rec[irec].kind) {endrun(90001053);}
                        mass         = nop->u.d.mass;
                        node_s       = nop->u.d.s;
                        node_maxsoft = nop->maxsoft;
                        node_npart   = nop->N_part;
#if defined(STELLAR_DILATION_LOCAL_FRAME) || defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE) || (defined(SINK_CALC_DISTANCES) && defined(SPECIAL_POINT_WEIGHTED_MOTION))
                        node_vs_val  = Extnodes[no].vs;
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
                        node_rt_s    = nop->rt_source_lum_s;
#endif
#ifdef DM_SCALARFIELD_SCREENING
                        node_s_dm    = nop->s_dm;
                        node_mass_dm = nop->mass_dm;
#endif
#ifdef SINK_CALC_DISTANCES
                        node_sink_mass = nop->sink_mass;
                        node_sink_pos  = nop->sink_pos;
#if defined(SINGLE_STAR_TIMESTEPPING) || defined(SPECIAL_POINT_MOTION)
                        node_sink_vel  = nop->sink_vel;
#endif
#endif
                    }

#ifdef SINGLE_STAR_DIRECT_GRAVITY
                    /* Remove the sinks from this node for a star target: star-star pairs come exactly from
                       star_direct_gravity_compute(), so taking them here too would double them. This tree
                       carries monopoles only (u.d.mass at u.d.s -- struct NODE has no quadrupole moments),
                       so the subtraction is exact rather than approximate: drop the sink mass and move the
                       center of mass to that of what remains. Both terms are on the same clock, since
                       SINK_NODE_MOTION_TRACKED drifts sink_pos with sink_vel exactly as u.d.s is drifted
                       with vs. The traversal judged the opening criteria on this reduced mass too. */
                    if((ptype == 5) && (node_sink_mass > 0))
                    {
                        double mass_nosink = mass - node_sink_mass;
                        dr = (node_s * mass - node_sink_pos * node_sink_mass) / mass_nosink - pos;
                        mass = mass_nosink;
                    }
                    else {dr = node_s - pos;}
#else
                    dr = node_s - pos;
#endif
                    GRAVITY_NEAREST_XYZ(dr[0],dr[1],dr[2],-1);
                    r2 = dr.norm_sq();

                    /* ok we will be using this node, can now set variables that depend on it */
                    h_p = node_maxsoft;
                    zeta_sec = 0; ptype_sec = -1; /* set secondary softening and zeta terms */
                    /* A tagged real foreign single-particle leaf is consumed with particle-leaf
                     * secondary semantics -- restore the Type + AGS_zeta the node moment cannot carry,
                     * via the shared seam (identical to the GPU walk). */
                    if(fl_tag == 1) { grav_apply_foreign_leaf_identity(fl_tag, fl_type, fl_zeta, fl_soft, &ptype_sec, &zeta_sec, &h_p); }
#ifdef STELLAR_DILATION_LOCAL_FRAME
                    {
                        const unsigned int bf = node_bf;
                        const bool local_pure_star = !(bf & (1u << BITFLAG_INTERNAL_TOPLEVEL)) &&
                            (NODE_TYPE_PRESENCE(bf) == (1u << 4));
                        const bool pure_star_node = (ptype_sec < 0) &&
                            (local_pure_star || (bf & (1u << BITFLAG_PURE_TYPE4_NODE)));
                        src.is_stellar_source = (ptype == 4 && (ptype_sec == 4 || pure_star_node)) ? 1 : 0;
                        if(src.is_stellar_source) {
                            src.stellar_velocity = node_vs_val;
#ifdef BOX_SHEARING
                            NGB_SHEARBOX_BOUNDARY_VELCORR_(pos, node_s, src.stellar_velocity, -1);
#endif
                        }
                    }
#endif
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
                    gasmass = ghn ? ghn->gasmass : nop->gasmass;
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
                    dustmass = nop->dustmass;
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
                    r_source = grav_spherical_symmetry_r_from_center(node_s[0],node_s[1],node_s[2],center[0],center[1],center[2]);
#endif
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
                    dv = node_vs_val - vel;
#endif
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                    int k_gh = -1;   /* owner-side Hermite state of a foreign leaf, when one replaces the snapshot */
                    /* A foreign real leaf of a Hermite type, on a Hermite pass: take the owner-side state
                       (hermite_ghost_entry) in place of the imported snapshot. */
                    if(fl_tag == 1 && HermiteGhostTab && (ghn || ForeignLeafID) && (HERMITE_INTEGRATION & (1 << fl_type)) && mass > 0)
                    {
                        /* A miss is a source whose owner zeroed it since the tree build (a sink merged away or
                           swallowed: the table skips Mass <= 0). Keep the snapshot, as the device walk does. */
                        const MyIDType fl_lookup_id = ghn ? ghn->fl_id : ForeignLeafID[no - (treeBase + maxNodes)];
                        k_gh = hermite_ghost_lookup(HermiteGhostTab, NHermiteGhost, fl_lookup_id);
                        if(k_gh >= 0)
                        {
                            dr = HermiteGhostTab[k_gh].pos - pos;
                            GRAVITY_NEAREST_XYZ(dr[0],dr[1],dr[2],-1);
                            r2 = dr.norm_sq();
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
                            dv = HermiteGhostTab[k_gh].vel - vel;
#endif
#ifdef STELLAR_DILATION_LOCAL_FRAME
                            if(ptype == 4 && ptype_sec == 4) {
                                src.stellar_velocity = HermiteGhostTab[k_gh].vel;
#ifdef BOX_SHEARING
                                NGB_SHEARBOX_BOUNDARY_VELCORR_(pos, HermiteGhostTab[k_gh].pos, src.stellar_velocity, -1);
#endif
                            }
#endif
                        }
                    }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
                    cr_injection = ghn ? ghn->cr_injection : nop->cr_injection;
#endif

#ifdef RT_USE_GRAVTREE
                    if(valid_gas_particle_for_rt)    /* we have a (valid) gas particle as target */
                    {
                        int kf; for(kf=0;kf<N_RT_FREQ_BINS;kf++) {mass_stellarlum[kf] = ghn ? ghn->stellar_lum[kf] : nop->stellar_lum[kf];}
#ifdef CHIMES_STELLAR_FLUXES
                        for(kf = 0; kf < CHIMES_LOCAL_UV_NBINS; kf++)
                        {
                            chimes_mass_stellarlum_G0[kf] = ghn ? ghn->chimes_stellar_lum_G0[kf] : nop->chimes_stellar_lum_G0[kf];
                            chimes_mass_stellarlum_ion[kf] = ghn ? ghn->chimes_stellar_lum_ion[kf] : nop->chimes_stellar_lum_ion[kf];
                        }
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
                        d_stellarlum = node_rt_s - pos;
                        GRAVITY_NEAREST_XYZ(d_stellarlum[0],d_stellarlum[1],d_stellarlum[2],-1);
#else
                        d_stellarlum = dr;
#endif
#ifdef SINK_PHOTONMOMENTUM
                        {
                            Vec3<double> sink_lum_grad_val = ghn ? ghn->sink_lum_grad : nop->sink_lum_grad;
                            mass_sinklumwt_forradfb = sink_fb_angleweight(ghn ? ghn->sink_lum : nop->sink_lum, sink_lum_grad_val, d_stellarlum[0],d_stellarlum[1],d_stellarlum[2]);
                        }
#endif
                    }
#endif // RT_USE_GRAVTREE

#ifdef DM_SCALARFIELD_SCREENING
                    if(ptype != 0) {d_dm = node_s_dm - pos; mass_dm = node_mass_dm;} else {d_dm = {}; mass_dm = 0;} /* we have a dark matter particle as target */
#endif
#if defined(SINK_DYNFRICTION_FROMTREE)
                    m_j_eff_for_df = (ghn ? ghn->mass : (double) nop->u.d.mass) / node_npart;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
                    j_zeta_tidal_tensorps_prevstep = ghn ? ghn->tidal_tensorps_prevstep : nop->tidal_tensorps_prevstep;
#endif

#ifdef SINK_CALC_DISTANCES // NOTE: moved this to AFTER the checks for node opening, because we only want to record BH positions from the nodes that actually get used for the force calculation - MYG
#ifdef SPECIAL_POINT_WEIGHTED_MOTION
                    grav_sink_prox_node_specialweighted(r2, node_vs_val, ptype, sink_prox);
#endif
                    if(node_sink_mass > 0)        /* found a node with non-zero BH mass */
                    {
                        Vec3<double> sink_dr = node_sink_pos - pos;  /* SHEA:  now using sink_pos instead of center */
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                        if(k_gh >= 0) {sink_dr = HermiteGhostTab[k_gh].pos - pos;}   /* the singleton sink IS the leaf: same state as the force */
#endif
                        GRAVITY_NEAREST_XYZ(sink_dr[0],sink_dr[1],sink_dr[2],-1);
                        grav_sink_prox_target_t prox_target = {}; prox_target.ptype = ptype; prox_target.pmass = pmass; prox_target.soft = soft;
#if defined(SINGLE_STAR_TIMESTEPPING)
                        prox_target.vel = vel;
#endif
                        grav_sink_prox_node_src_t prox_src = {}; prox_src.sink_mass = node_sink_mass;
#if defined(SINGLE_STAR_FIND_BINARIES)
                        prox_src.n_sink = (int)(ghn ? ghn->N_SINK : nop->N_SINK);
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) || defined(SPECIAL_POINT_MOTION)
                        prox_src.motion.vel = node_sink_vel;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
                        if(k_gh >= 0) {prox_src.motion.vel = HermiteGhostTab[k_gh].vel;}
#endif
#endif
#if defined(SPECIAL_POINT_MOTION)
                        prox_src.motion.acc = ghn ? ghn->sink_acc : nop->sink_acc;
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
                        prox_src.motion.max_feedback_vel = ghn ? ghn->MaxFeedbackVel : nop->MaxFeedbackVel;
#endif
                        grav_sink_prox_node_accumulate(r2, sink_dr, prox_src, prox_target, sink_prox);
                    }
#endif // SINK_CALC_DISTANCES

                } /* the node's inputs are loaded */


                if((r2 > 0) && (mass > 0)) // only go forward if mass positive and there is separation -- this is check for the whole block below, which should no include 'self' terms
                {
#if defined(EVALPOTENTIAL) && defined(BOX_PERIODIC) && !defined(GRAVITY_NOT_PERIODIC) && !defined(PMGRID)
                    /* periodic-image potential correction, from the separation before the shared
                       evaluation's spherical-symmetry override; added right after the pair potential */
                    double pot_periodic_image = mass * ewald_pot_corr(dr[0], dr[1], dr[2]);
#endif
                    /* pair-wise gravity, PM truncation, and the accumulations inside the PM short-range
                     * gate, via the shared evaluation (gravtree_force_kernel.h), the single home for the
                     * pair physics on both walks */
                    grav_pair_result_t res = grav_pair_evaluate_core(tgt, src, out.core, out.optional);
                    const double r = res.r, fac_accel = res.fac_accel; (void) r; (void) fac_accel;
#if defined(EVALPOTENTIAL) && defined(BOX_PERIODIC) && !defined(GRAVITY_NOT_PERIODIC) && !defined(PMGRID)
                    out.core.pot += pot_periodic_image;
#endif

#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
                    if(r < r_for_total_menclosed) {m_enc_in_rcrit += mass;}
#endif
#ifdef COUNT_MASS_IN_GRAVTREE
                    tree_mass += mass;
#endif
#ifdef RT_USE_TREECOL_FOR_NH
                    grav_treecol_accumulate(dr, r, fac_accel, gasmass, mass, angular_bin_size, mem.treecol_angular_bins);
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
                    if(ptype == 0) {treecol_pixels_accumulate(mem.treecol_pixel_column, dr, r, DMAX(tgt.h, src.h_p), dustmass);}
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
                    grav_cr_lebron_accumulate(ptype, r, soft, cr_injection, cr_active_gate, cr_t_max, tgt.pm, SubGrid_CosmicRayEnergyDensity);
#endif
#ifdef RT_USE_GRAVTREE
                    if(valid_gas_particle_for_rt)    /* we have a (valid) gas particle as target; payload formulas in the shared helper */
                    {
                        grav_rt_src_t rt_src = {}; rt_src.d_stellarlum = d_stellarlum; rt_src.soft = soft; rt_src.mass_stellarlum = mass_stellarlum;
#ifdef CHIMES_STELLAR_FLUXES
                        rt_src.chimes_mass_stellarlum_G0 = chimes_mass_stellarlum_G0; rt_src.chimes_mass_stellarlum_ion = chimes_mass_stellarlum_ion;
#endif
#ifdef SINK_PHOTONMOMENTUM
                        rt_src.mass_sinklumwt_forradfb = mass_sinklumwt_forradfb;
#endif
#if defined(RT_LEBRON) && !defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
                        rt_src.fac_stellum = mem.fac_stellum;
#endif
                        grav_rt_accum_t rt_accum = {};
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
                        rt_accum.Rad_E_gamma = mem.Rad_E_gamma;
#endif
#ifdef CHIMES_STELLAR_FLUXES
                        rt_accum.chimes_flux_G0 = mem.chimes_flux_G0; rt_accum.chimes_flux_ion = mem.chimes_flux_ion;
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
                        rt_accum.incident_flux_uv = &incident_flux_uv; rt_accum.incident_flux_euv = &incident_flux_euv;
#endif
#ifdef SINK_COMPTON_HEATING
                        rt_accum.incident_flux_agn = &incident_flux_agn;
#endif
#ifdef RT_OTVET
                        rt_accum.RT_ET = mem.RT_ET;
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
                        rt_accum.Rad_Flux = mem.Rad_Flux;
#endif
                        grav_rt_payload_accumulate(rt_src, rt_accum, out.core.acc);
                    } // closes if(valid_gas_particle_for_rt)

#endif // RT_USE_GRAVTREE


#ifdef DM_SCALARFIELD_SCREENING
                    if(ptype != 0)    /* we have a dark matter particle as target */
                    {
                        grav_dm_scalarfield_accumulate(d_dm, mass_dm, tgt.h, tgt.pm, out.core.acc);
                    } // closes if(ptype != 0)
#endif // DM_SCALARFIELD_SCREENING //

                } // closes (if((r2 > 0) && (mass > 0))) check
            } // closes the record loop

            /* put the member's accumulators back */
            mem.out = out;
#ifdef COUNT_MASS_IN_GRAVTREE
            mem.tree_mass = tree_mass;
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
            mem.m_enc_in_rcrit = m_enc_in_rcrit;
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
            mem.incident_flux_uv = incident_flux_uv; mem.incident_flux_euv = incident_flux_euv;
#endif
#ifdef SINK_COMPTON_HEATING
            mem.incident_flux_agn = incident_flux_agn;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
            mem.SubGrid_CosmicRayEnergyDensity = SubGrid_CosmicRayEnergyDensity;
#endif
#ifdef SINK_CALC_DISTANCES
            mem.sink_prox = sink_prox;
#endif
        } // closes the member loop
    };


    /* Traverse the tree once for the packet, recording each accepted element and the members
       that accepted it into a bounded run that is evaluated in acceptance order whenever it
       fills and once more when the traversal ends. The run is private to this call; nothing
       about it outlives the walk of one packet. */
    no = treeBase;        /* root node */
    /* A packet of one holds its member's opening inputs in a local for the whole traversal, so
       they stay in registers across the loop's calls; a packet of several reads each member's at
       the node. One loop body serves both: open_of(m) names whichever applies. */
    const struct grav_walk_open_inputs_t single_open = members[0].open;
    auto open_of = [&](int m) -> const struct grav_walk_open_inputs_t & {return (TREE_QUERY_PACKET_SIZE == 1) ? single_open : members[m].open;};
    int single_resume_at = members[0].resume_at;   /* likewise the member's standing in the traversal */
    auto resume_of = [&](int m) -> int & {return (TREE_QUERY_PACKET_SIZE == 1) ? single_resume_at : members[m].resume_at;};
#ifdef GRAVITY_HYBRID_OPENING_CRIT
    const int pred_is_first_step = (All.Ti_Current == 0 && RestartFlag != 1);
#else
    const int pred_is_first_step = 0;
#endif

    while(1)
    {
        /* one place evaluates the run: when it is full, and once more when the traversal ends */
        if(no < 0 || n_records == GRAVTREE_WALK_RECORD_CHUNK) {evaluate_records(records, masks, n_records); n_records = 0; if(no < 0) {break;}}
        /* a member that sat out a subtree re-joins the traversal at the index it named, before
           anything is decided about that index */
        for(int m = 0; m < n_members; m++) {int &resume_at = resume_of(m); if(resume_at == no) {resume_at = GRAV_WALK_MEMBER_IN_PLAY;}}

        if(no >= treeSlots && no < treeBase) {/* An index between the particle slots and the node base belongs to neither, so the tree is
         * malformed; stop rather than read a side array or Nodes[] out of bounds. */
            endrun(90001024); no = -1; continue;}
        if(no < treeSlots) /* this is a particle, we will use it */
        {
            /* the index of the node is the index of the particle */
            const auto *shadow = walk_shadow && no < shadow_n ? &walk_shadow[no] : nullptr;
            const auto state = grav_walk_leaf_state(no, ti_Current, shadow, dirty_leaves);
            for(int w = 0; w < mask_words; w++) {accept_mask[w] = 0;}
            int any_accept = 0;
            for(int m = 0; m < n_members; m++)
            {
                if(resume_of(m) != GRAV_WALK_MEMBER_IN_PLAY) {continue;}
#ifdef SINGLE_STAR_DIRECT_GRAVITY
                /* star-star pairs are summed exactly in star_direct_gravity_compute(); taking them
                   here as well would double every such force */
                if((open_of(m).ptype == 5) && (state.type == 5)) {continue;}
#endif
                GRAV_WALK_MASK_SET(accept_mask, m); any_accept = 1;
            }
            if(any_accept)
            {
#if defined(HERMITE_INTEGRATION) || defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE) || \
    defined(STELLAR_DILATION_LOCAL_FRAME) || (defined(SINK_CALC_DISTANCES) && \
    (defined(SPECIAL_POINT_WEIGHTED_MOTION) || defined(SPECIAL_POINT_MOTION) || defined(SINGLE_STAR_TIMESTEPPING)))
                constexpr bool need_velocity = true;
#else
                constexpr bool need_velocity = false;
#endif
                auto source = grav_walk_leaf_source<need_velocity>(no, state, ti_Current, drift_tables);
#ifdef HERMITE_INTEGRATION
                /* A Hermite-owned source outside the active set is evaluated from its own start-of-step state. */
                if(hermite_source_needs_prediction(no, P, HermiteWalk)) {
                    hermite_predict_source_state(no, P, HermiteWalk, &HermiteWalkTables, source.pos, source.vel);
                }
#endif
                new (&leaf_sources[n_records]) GravWalkLeafSource(source);
                records[n_records].no = no; records[n_records].kind = GRAV_NODE_LOCAL; records[n_records].leaf_tag = LET_LEAF_TAG_NODE;
                if(!packet_of_one) {for(int w = 0; w < mask_words; w++) {masks[(size_t) n_records * mask_words + w] = accept_mask[w];}}
                n_records++;
            }
        }
        else /* we have an  internal node */
        {
            if(no >= treeBase + maxNodes + maxForeignNodes) /* pseudo particle (foreign-node range below pseudos) -- this will not be used for calculations below, but needs to be parsed here */
            {
                /* A packet of several targets cannot record this per target; it stops here with
                 * nothing written, and the caller walks each member alone. */
                if(n_targets > 1) {return 0;}
                /* LET-incompleteness DETECTOR (not an export system: the MPI round-trip is
                 * retired). Reaching a non-empty pseudo means this target's gravity is not
                 * covered by the local LET; record it so Nexport>0 and gravity_tree() can
                 * raise a graceful controlled-stop. The DataIndexTable/DataNodeList entries
                 * are never shipped -- they only count. */
                if(exportflag[task = DomainTask[no - (treeBase + maxNodes + maxForeignNodes)]] != target)
                {
                    exportflag[task] = target;
                    exportnodecount[task] = NODELISTLENGTH;
                }
                if(exportnodecount[task] == NODELISTLENGTH)
                {
                    int exitFlag = 0;
#ifdef _OPENMP
#pragma omp critical(_nexportforce_)
#endif
                    {
                        if(Nexport >= bunchSize)
                        {
                            /* The table is full, so this target cannot even be recorded. That is the
                             * same failure as recording it -- its gravity is not covered by the local
                             * tree -- so ask for the same controlled stop here. Without this the walk
                             * would return below having silently dropped the targets it had already
                             * taken from the active list, since there is no longer a retry pass to
                             * pick them up again. */
                            BufferFullFlag = 1;
                            exitFlag = 1;
                            gizmo_request_controlled_stop(914040, "gravtree: the locally essential tree did not cover these targets' gravity, and there were too many of them to record", __FILE__, __LINE__, __FUNCTION__);
                        }
                        else
                        {
                            nexp = Nexport;
                            Nexport++;
                        }
                    }
                    if(exitFlag) {commit_notes(); return -1;} /* buffer has filled -- important that only this and other buffer-full conditions return the negative condition for the routine. The walk is abandoned: nothing accumulated for this target is written, whether already evaluated or still recorded. */
                    exportnodecount[task] = 0;
                    exportindex[task] = nexp;
                    DataIndexTable[nexp].Task = task;
                    DataIndexTable[nexp].Index = target;
                    DataIndexTable[nexp].IndexGet = nexp;
                }
                DataNodeList[exportindex[task]].NodeList[exportnodecount[task]++] =
                DomainNodeIndex[no - (treeBase + maxNodes + maxForeignNodes)];
                if(exportnodecount[task] < NODELISTLENGTH) {DataNodeList[exportindex[task]].NodeList[exportnodecount[task]] = -1;}
                no = nextnode_host[treeSlots + (no - treeBase - maxNodes - maxForeignNodes)];
                continue;
            }
            /* ok we have an internal node on the local processor, need to decide if we open it and go further or keep it */
            const GravHostNode *ghn = grav_host_node_ptr(gv_grav, no);
            nop = ghn ? NULL : &Nodes[no];
            int in_foreign = (no >= treeBase + maxNodes && no < treeBase + maxNodes + maxForeignNodes);
            /* Foreign-leaf identity lookup (host sidecar; foreign_slot = no-(treeBase+maxNodes),
             * EXPLICIT and bounds-checked -- not the node index no-treeBase). Only the tag is
             * needed here; the evaluation reads the identity fields again. */
            int fl_tag = 0;
            if(ghn) {
                fl_tag = ghn->fl_tag;
            } else if(in_foreign && ForeignLeafTag) {
                int fs = no - (treeBase + maxNodes);
                if(fs >= 0 && fs < AllocatedForeignNodes) {fl_tag = ForeignLeafTag[fs];}
            }

            const double node_mass        = ghn ? ghn->mass     : (double) nop->u.d.mass;
            const int node_sibling        = ghn ? ghn->sibling  : nop->u.d.sibling;
            const int node_nextnode       = ghn ? ghn->nextnode : nop->u.d.nextnode;
            const unsigned int node_bf    = ghn ? ghn->bitflags : nop->u.d.bitflags;
            if(node_mass <= 0) /* nothing in the node */
            {
                no = node_sibling;
                continue;
            }
            /* Classify BEFORE anything that could descend.  The wire tag is the authority on
             * whether this node's children were shipped; both the single-particle branch just
             * below and the acceptance predicate further down consult this one answer, so no
             * path can follow nextnode on a node whose children the sender never sent. */
            grav_node_kind_t node_kind = grav_classify_node(in_foreign, fl_tag, node_nextnode, node_bf);
            const int node_is_terminal = grav_node_is_terminal(node_kind);
            for(int w = 0; w < mask_words; w++) {accept_mask[w] = 0; opened_mask[w] = 0;}
            int any_accept = 0, any_open = 0;
#ifdef SINGLE_STAR_DIRECT_GRAVITY
            /* A star target must take no star mass from the tree, since star_direct_gravity_compute()
               supplies every star-star pair exactly. Nodes made entirely of stars therefore have
               nothing left for such a target; it is done with this node before the drift and the
               opening criteria below, whatever the packet's other members do with it. */
            const double node_sink_mass_t = ghn ? (double) ghn->sink_mass : (double) nop->sink_mass;
            const int node_is_pure_star = ((node_sink_mass_t > 0) && (node_mass - node_sink_mass_t <= 0));
#else
            const int node_is_pure_star = 0;
#endif
            //if(nop->N_part <= 1)
            if(!(node_bf & (1 << BITFLAG_MULTIPLEPARTICLES)))
            {
                if(node_mass) /* open cell: descend to the particle this node holds */
                {
                    /* Only a local node, or a foreign node shipped WITH its children, has
                     * anything below it here.  A foreign node that reaches this branch with the
                     * multi-particle bit clear was shipped multipole-only (the packer sets that
                     * bit on every leaf it does ship), so its nextnode is the continuation past
                     * the subtree, not a child -- following it would skip the node's mass. */
                    if(node_kind == GRAV_NODE_LOCAL || node_kind == GRAV_NODE_FOREIGN_OPENABLE)
                    {
                        /* descend only for a member that is not done with this node; a star member
                           looking at a pure-star node sits out the descent, and if no one else is
                           taking part the node is passed over as a single walk passes it */
                        int n_descending = 0;
                        for(int m = 0; m < n_members; m++)
                        {
                            int &resume_at = resume_of(m);
                            if(resume_at != GRAV_WALK_MEMBER_IN_PLAY) {continue;}
                            if(node_is_pure_star && open_of(m).ptype == 5) {resume_at = node_sibling;} else {n_descending++;}
                        }
                        if(n_descending == 0) {no = node_sibling; continue;}   /* the members sat out re-join there, at the loop head */
                        no = node_nextnode;
                        continue;
                    }
                }
            }
            Vec3<double> node_s_t;
            double node_len_t, node_center0, node_center1, node_center2, node_maxsoft_t;
#ifdef SINGLE_STAR_DIRECT_GRAVITY
            Vec3<double> node_sink_pos_t{0, 0, 0};
#endif
            if(ghn) {
                node_motion_prediction ght_pred;
                const int pred_rc = grav_host_predict_node(*ghn, ti_Current, drift_tables, ght_last_ti, ght_last_dt_widen, ght_pred);
                if(pred_rc == 1) {endrun(90001052);}
                else if(pred_rc == 2) {endrun(90001007);}
                node_s_t       = Vec3<double>{(double) ght_pred.s_[0], (double) ght_pred.s_[1], (double) ght_pred.s_[2]};
                node_len_t     = (double) ght_pred.len_;
                node_center0   = ghn->center[0];
                node_center1   = ghn->center[1];
                node_center2   = ghn->center[2];
                node_maxsoft_t = ghn->maxsoft;
#ifdef SINGLE_STAR_DIRECT_GRAVITY
#ifdef SINK_NODE_MOTION_TRACKED
                node_sink_pos_t = Vec3<double>{(double) ght_pred.sink_pos_[0], (double) ght_pred.sink_pos_[1], (double) ght_pred.sink_pos_[2]};
#else
                node_sink_pos_t = ghn->sink_pos;
#endif
#endif
            } else {
                tree_node_bring_current(no, ti_Current);   /* acquire fast path, per-node lock (force_node_drift_sync.h) */
                node_s_t       = nop->u.d.s;
                node_len_t     = (double) nop->len;
                node_center0   = (double) nop->center[0];
                node_center1   = (double) nop->center[1];
                node_center2   = (double) nop->center[2];
                node_maxsoft_t = (double) nop->maxsoft;
#ifdef SINGLE_STAR_DIRECT_GRAVITY
                node_sink_pos_t = nop->sink_pos;
#endif
            }

            for(int m = 0; m < n_members; m++)
            {
                if(resume_of(m) != GRAV_WALK_MEMBER_IN_PLAY) {continue;}
                const struct grav_walk_open_inputs_t &open = open_of(m);
                if(node_is_pure_star && open.ptype == 5) {continue;} /* done with this node (see above) */
                const int ptype = open.ptype; const Vec3<double> &pos = open.pos; const double soft = open.soft, h = open.soft, aold = open.aold;
                double mass = node_mass;
                /* the node's centre of mass and mass as the opening criteria judge them; the
                   evaluation loads both again the same way */
                Vec3<double> dr;
#ifdef SINGLE_STAR_DIRECT_GRAVITY
                /* Remove the sinks from this node for a star target (see the evaluation above for why
                   the subtraction is exact); this sits after force_drift_node so both terms are on the
                   same clock, and mass is reduced before the opening criteria below so they judge the
                   node on the mass actually being used. Pure-star nodes were already skipped above. */
                if((ptype == 5) && (node_sink_mass_t > 0))
                {
                    double mass_nosink = mass - node_sink_mass_t;
                    dr = (node_s_t * mass - node_sink_pos_t * node_sink_mass_t) / mass_nosink - pos;
                    mass = mass_nosink;
                }
                else {dr = node_s_t - pos;}
#else
                dr = node_s_t - pos;
#endif
                GRAVITY_NEAREST_XYZ(dr[0],dr[1],dr[2],-1);
                double r2 = dr.norm_sq();
                /* Acceptance geometry via the shared predicate (gravtree_opening.h), the single home
                 * for the node opening decision. The caller owns the wrapped dr/r2 and the
                 * foreign-multipole policy; the predicate is foreign-blind geometry. PM short-range
                 * cull, neighbour sphere-box / softening-open, the angular and relative opening
                 * criteria, and the sink-direct gate all live in the predicate. */
                double cen0 = node_center0 - pos[0];
                double cen1 = node_center1 - pos[1];
                double cen2 = node_center2 - pos[2];
#ifdef PMGRID
                double pred_rcut = open.rcut, pred_rcut2 = open.rcut2;
#else
                double pred_rcut = 0.0, pred_rcut2 = 0.0;
#endif
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
                int pred_n_sink = (int)(ghn ? ghn->N_SINK : nop->N_SINK);
#else
                int pred_n_sink = 0;
#endif
                gravtree_open_t pred = gravtree_open_decision_from_distances(
                    r2, cen0, cen1, cen2, soft, h, aold, ptype,
                    node_len_t, mass, node_maxsoft_t,
                    pred_rcut, pred_rcut2, pred_n_sink, pred_is_first_step);
                /* Foreign LET policy (mirrors the GPU walk exactly).  A terminal foreign node --
                 * a tagged single-particle leaf, or an aggregate the sender shipped multipole-only --
                 * has no children here: its nextnode is the continuation PAST the subtree, not a
                 * child.  So a predicate OPEN on one cannot mean "descend"; for a leaf it means
                 * "accept this already-leaf source with leaf semantics" (restored at evaluation), and for a
                 * truncated aggregate it means the import no longer covers what this walk asks of
                 * it.  Only a node shipped WITH its children takes nextnode. */
                if(pred == GRAV_SKIP_NODE) {continue;}
                if(pred == GRAV_OPEN_NODE && !node_is_terminal) {GRAV_WALK_MASK_SET(opened_mask, m); any_open = 1; continue;}
                /* Import-completeness guard.  Accepting this multipole would drop the sub-node
                 * structure the target resolves, silently and asymmetrically between ranks, so the
                 * walk notes it instead.  Counted rather than printed: this can fire per opened
                 * node per target from inside the threaded walk, and endrun() only REQUESTS a stop
                 * and returns, so printing here would bury the run in interleaved lines.  The count
                 * is reported once and drained after the walk (gravtree.cc). */
                if(pred == GRAV_OPEN_NODE && (node_kind == GRAV_NODE_FOREIGN_TRUNCATED
                                              || node_kind == GRAV_NODE_FOREIGN_UNSHIPPABLE))
                {
                    notes.count++;
                    if(!notes.have_example) {notes.have_example = 1; notes.node = no; notes.id = (unsigned long long) P[members[m].target].ID; notes.ptype = ptype; notes.len = node_len_t; notes.mass = node_mass;}
                    if(node_kind == GRAV_NODE_FOREIGN_TRUNCATED)
                    {
                        int dup = 0;
                        for(int k = 0; k < notes.n_nodes; k++) {if(notes.nodes[k] == no) {dup = 1; break;}}
                        if(!dup) {if(notes.n_nodes < 64) {notes.nodes[notes.n_nodes++] = no;} else {notes.overflow = 1;}}
                    }
                    if(node_kind == GRAV_NODE_FOREIGN_UNSHIPPABLE) {notes.unshippable++;}
                }
                /* ok this member will be using this node */
                GRAV_WALK_MASK_SET(accept_mask, m); any_accept = 1;
            }
            if(any_accept)
            {
                records[n_records].no = no; records[n_records].kind = node_kind; records[n_records].leaf_tag = fl_tag;
                if(!packet_of_one) {for(int w = 0; w < mask_words; w++) {masks[(size_t) n_records * mask_words + w] = accept_mask[w];}}
                n_records++;
            }
            if(any_open)
            {
                /* the packet descends for the members that opened; everyone else still taking part
                   is done with this node and sits out its subtree */
                for(int m = 0; m < n_members; m++)
                {
                    int &resume_at = resume_of(m);
                    if(resume_at != GRAV_WALK_MEMBER_IN_PLAY || GRAV_WALK_MASK_TEST(opened_mask, m)) {continue;}
                    resume_at = node_sibling;
                }
                no = node_nextnode;
                continue;
            }
            no = node_sibling;
            continue;
        } /* ok we've completed all the opening criteria -- we will keep this node or particle as-is */

        /* advance for particle leaves (internal nodes advanced above via node_sibling/node_nextnode) */
        no = nextnode_host[no];

    } // closes the traversal
#undef GRAV_WALK_MASK_SET
#undef GRAV_WALK_MASK_TEST

    /* the packet completed: its import notes and every member's results are committed now */
    if(TREE_QUERY_PACKET_SIZE == 1) {members[0].resume_at = single_resume_at;}
    commit_notes();
    for(int m = 0; m < n_members; m++)
    {
        const struct grav_walk_member_t &mem = members[m];
        const int target_m = mem.target;
        ninter_out[m] = 0;
        if(mem.resume_at == GRAV_WALK_MEMBER_NEVER) {continue;} /* nothing was computed, nothing is written */
        const grav_pair_acc_t &out = mem.out;
#ifdef SINK_CALC_DISTANCES
        const grav_sink_prox_accum_t &sink_prox = mem.sink_prox;
#endif
#ifdef RT_USE_GRAVTREE
        const int valid_gas_particle_for_rt = mem.valid_gas_particle_for_rt;
#endif
        /* store result at the proper place (local target only; the imported-particle export path is retired) */
        P[target_m].GravAccel = out.core.acc;
#ifdef RT_USE_TREECOL_FOR_NH
        int k; for(k=0; k < RT_USE_TREECOL_FOR_NH; k++) P[target_m].ColumnDensityBins[k] = mem.treecol_angular_bins[k];
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
        if(P[target_m].Type == 0) {for(int kp = 0; kp < TREECOL_PIXELS_N; kp++) {CellP[target_m].TreeColDustColumn[kp] = (float) mem.treecol_pixel_column[kp];}}
#endif
#ifdef COUNT_MASS_IN_GRAVTREE
        P[target_m].TreeMass = mem.tree_mass;
#endif
#ifdef RT_OTVET
        if(valid_gas_particle_for_rt) {int k; for(k=0;k<N_RT_FREQ_BINS;k++) {CellP[target_m].ET[k] = mem.RT_ET[k];}} else {if(P[target_m].Type==0) {int k; for(k=0;k<N_RT_FREQ_BINS;k++) {CellP[target_m].ET[k] = {};}}}
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
        if(valid_gas_particle_for_rt) {CellP[target_m].Rad_Flux_UV = mem.incident_flux_uv;}
        if(valid_gas_particle_for_rt) {CellP[target_m].Rad_Flux_EUV = mem.incident_flux_euv;}
#endif
#ifdef CHIMES_STELLAR_FLUXES
        if(valid_gas_particle_for_rt)
        {
            int kc; for (kc = 0; kc < CHIMES_LOCAL_UV_NBINS; kc++) {CellP[target_m].Chimes_G0[kc] = mem.chimes_flux_G0[kc]; CellP[target_m].Chimes_fluxPhotIon[kc] = mem.chimes_flux_ion[kc];}
        }
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
        P[target_m].MencInRcrit = mem.m_enc_in_rcrit;
#endif
#ifdef SINK_COMPTON_HEATING
        if(valid_gas_particle_for_rt) {CellP[target_m].Rad_Flux_AGN = mem.incident_flux_agn;}
#endif
#if defined(COSMIC_RAY_SUBGRID_LEBRON)
        if(P[target_m].Type==0) {CellP[target_m].SubGrid_CosmicRayEnergyDensity = mem.SubGrid_CosmicRayEnergyDensity;}
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
        if(valid_gas_particle_for_rt) {int kf; for(kf=0;kf<N_RT_FREQ_BINS;kf++) {CellP[target_m].Rad_E_gamma[kf] = mem.Rad_E_gamma[kf];}}
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
        if(valid_gas_particle_for_rt) {int kf; for(kf=0;kf<N_RT_FREQ_BINS;kf++) {CellP[target_m].Rad_Flux[kf] = mem.Rad_Flux[kf];}}
#endif
#ifdef EVALPOTENTIAL
        P[target_m].Potential = out.core.pot;
#endif
#ifdef STELLAR_DILATION_LOCAL_FRAME
        grav_publish_stellar_frame(target_m, P, mem.open.soft, out.core, out.optional);
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
        P[target_m].tidal_tensorps = out.optional.tidal_tensorps;
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
        P[target_m].tidal_zeta = out.optional.tidal_zeta;
#endif
#endif
#ifdef COMPUTE_JERK_IN_GRAVTREE
        P[target_m].GravJerk = out.optional.jerk;
#endif
#ifdef SINK_CALC_DISTANCES
        P[target_m].Min_Distance_to_Sink = sqrt( sink_prox.Min_Distance_to_Sink2 );
        P[target_m].Min_xyz_to_Sink = sink_prox.Min_xyz_to_Sink;   /* remember, dr = x_SINK - myx */
#ifdef SPECIAL_POINT_MOTION
        {
            P[target_m].vel_of_nearest_special = sink_prox.vel_of_nearest_special;
            P[target_m].acc_of_nearest_special = sink_prox.acc_of_nearest_special;
#ifdef SPECIAL_POINT_WEIGHTED_MOTION
            P[target_m].weight_sum_for_special_point_smoothing = sink_prox.weight_sum_for_special_point_smoothing; /* weighted sum needed */
#endif
        }
#endif
#ifdef SINGLE_STAR_FIND_BINARIES
        P[target_m].is_in_a_binary=0; P[target_m].Min_Sink_OrbitalTime=sink_prox.Min_Sink_OrbitalTime; //orbital time for binary
        if (sink_prox.Min_Sink_OrbitalTime<MAX_REAL_NUMBER)
        {
            P[target_m].is_in_a_binary=1; P[target_m].comp_Mass=sink_prox.comp_Mass; //mass of binary companion
            P[target_m].comp_dx = sink_prox.comp_dx; P[target_m].comp_dv = sink_prox.comp_dv;
        }
#endif
#ifdef SINGLE_STAR_TIMESTEPPING
        P[target_m].Min_Sink_Approach_Time = sqrt(sink_prox.Min_Sink_Approach_Time);
        P[target_m].Min_Sink_Freefall_time = sqrt(sqrt(sink_prox.Min_Sink_Freefall_time)/All.G);
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
        P[target_m].Min_Sink_FeedbackTime = sqrt(sink_prox.Min_Sink_FeedbackTime);
#endif
#endif
#endif // SINK_CALC_DISTANCES
        ninter_out[m] = out.core.ninter;
    }

    return 1;
}





#ifdef BOX_PERIODIC
/*! This function computes the Ewald correction, and is needed if periodic
 *  boundary conditions together with a pure tree algorithm are used. Note
 *  that the ordinary tree walk does not carry out this correction directly
 *  as it was done in Gadget-1.1. Instead, the tree is walked a second
 *  time. This is actually faster because the "Ewald-Treewalk" can use a
 *  different opening criterion than the normal tree walk. In particular,
 *  the Ewald correction is negligible for particles that are very close,
 *  but it is large for particles that are far away (this is quite
 *  different for the normal direct force). So we can here use a different
 *  opening criterion. Sufficient accuracy is usually obtained if the node
 *  length has dropped to a certain fraction ~< 0.25 of the
 *  BoxLength. However, we may only short-cut the interaction list of the
 *  normal full Ewald tree walk if we are sure that the whole node and all
 *  daughter nodes "lie on the same side" of the periodic boundary,
 *  i.e. that the real tree walk would not find a daughter node or particle
 *  that was mapped to a different nearest neighbour position when the tree
 *  walk would be further refined.
 */
int force_treeevaluate_ewald_correction(int target, int *exportflag, int *exportnodecount, int *exportindex)
{
    TreeLeafDirtyBatch dirty_leaves;
    const integertime ti_Current = All.Ti_Current;
    const DriftKickTableView drift_tables = drift_kick_table_view_host();
    int shadow_n = 0;
    const auto *walk_shadow = host_walk_shadow_ptr(&shadow_n);
    const auto *host_tree = mode_b_host_tree_view_if_ready();
    const GravHostTreeView *gv_ewald = grav_host_tree_view_if_ready();
    integertime ew_last_ti = -1;
    double ew_last_dt_widen = 0.0;
    const int *nextnode_host = host_tree && host_tree->nextnode ? host_tree->nextnode : Nextnode;
    struct NODE *nop = 0;
    int signx, signy, signz, nexp, openflag, task, no, cost;
    double mass, r2, u;   /* u: scratch in the periodic-boundary shortcut; interp locals now in the SSOT helper */
    double boxsize, boxhalf, aold, xtmp; xtmp=0;
    Vec3<double> pos, dr;
    Vec3<MyDouble> acc = {};

    boxsize = All.BoxSize;
    boxhalf = 0.5 * All.BoxSize;

    cost = 0;
    pos = P[target].Pos;
    aold = All.ErrTolForceAcc * P[target].OldAcc;

    no = All.TreeNodeIndexBase;        /* root node */

    while(no >= 0)   /* outer loop runs once: the mode-1 imported-NodeList iteration is retired */
    {
        while(no >= 0)
        {
            /* What the imported tree allows this walk to do with the node.  Set once per node, above
             * every branch that could descend it, exactly as the primary walk does: this walk runs on
             * the same installed tree and reaches the same imported nodes, so it owes the same
             * terminal-node contract (see let_data.h).  A particle leaf never reaches the branches
             * that read it, so a local node is the right default. */
            grav_node_kind_t node_kind = GRAV_NODE_LOCAL;
            double ew_len = 0.0, ew_center[3] = {0.0, 0.0, 0.0};
            int ew_nextnode = -1, ew_sibling = -1;
            if(no >= All.TreeParticleSlots && no < All.TreeNodeIndexBase) {/* An index between the particle slots and the node base belongs to neither, so the tree is
             * malformed; stop rather than read a side array or Nodes[] out of bounds. */
                endrun(90001024); no = -1; continue;}
            if(no < All.TreeParticleSlots)    /* single particle */
            {
                const auto *shadow = walk_shadow && no < shadow_n ? &walk_shadow[no] : nullptr;
                const auto state = grav_walk_leaf_state(no, ti_Current, shadow, dirty_leaves);
                const auto source = grav_walk_leaf_source<false>(no, state, ti_Current, drift_tables);
                dr = source.pos - pos;
                mass = source.mass;
            }
            else            /* we have an  internal node */
            {
                if(no >= All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes)    /* pseudo particle (foreign-node range below pseudos) */
                {
                    /* LET-incompleteness DETECTOR (the MPI export round-trip is retired): reaching a
                     * non-empty pseudo means this target's Ewald correction is not covered by the local
                     * LET; record it so Nexport>0 triggers gravity_tree()'s graceful controlled-stop. */
                    if(exportflag[task = DomainTask[no - (All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes)]] != target)
                    {
                        exportflag[task] = target;
                        exportnodecount[task] = NODELISTLENGTH;
                    }

                    if(exportnodecount[task] == NODELISTLENGTH)
                    {
                        int exitFlag = 0;
#ifdef _OPENMP
#pragma omp critical(_nexportewald_)
#endif
                        {
                            if(Nexport >= All.BunchSize)
                            {
                                /* Table full: same failure as recording the entry (see the primary walk),
                                 * and the dropped targets have no retry pass, so stop the run here too. */
                                BufferFullFlag = 1;
                                exitFlag = 1;
                                gizmo_request_controlled_stop(914040, "gravtree: the locally essential tree did not cover these targets' gravity, and there were too many of them to record", __FILE__, __LINE__, __FUNCTION__);
                            }
                            else
                            {
                                nexp = Nexport;
                                Nexport++;
                            }
                        }
                        if(exitFlag) {return -1;} /* buffer has filled -- important that only this and other buffer-full conditions return the negative condition for the routine */

                        exportnodecount[task] = 0;
                        exportindex[task] = nexp;
                        DataIndexTable[nexp].Task = task;
                        DataIndexTable[nexp].Index = target;
                        DataIndexTable[nexp].IndexGet = nexp;
                    }

                    DataNodeList[exportindex[task]].NodeList[exportnodecount[task]++] = DomainNodeIndex[no - (All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes)];

                    if(exportnodecount[task] < NODELISTLENGTH) {DataNodeList[exportindex[task]].NodeList[exportnodecount[task]] = -1;}
                    no = nextnode_host[All.TreeParticleSlots + (no - All.TreeNodeIndexBase - MaxNodes - MaxForeignNodes)];
                    continue;
                }

                const GravHostNode *ghn = grav_host_node_ptr(gv_ewald, no);
                nop = ghn ? NULL : &Nodes[no];
                unsigned int ew_bf = 0;
                /* The wire tag is the authority on whether this node's children were shipped.  Read
                 * it here, before either descent below, so neither can follow a continuation pointer
                 * into children that were never sent.  Only the tag is needed: the Ewald correction
                 * depends on mass and separation alone, so a foreign leaf carries no identity this
                 * walk has to restore. */
                {
                    int in_foreign = (no >= All.TreeNodeIndexBase + MaxNodes &&
                                      no <  All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes);
                    int fl_tag = 0;
                    if(ghn) {
                        fl_tag = ghn->fl_tag;
                        ew_nextnode = ghn->nextnode;
                        ew_sibling  = ghn->sibling;
                        ew_bf       = ghn->bitflags;
                    } else {
                        if(in_foreign && ForeignLeafTag)
                        {
                            int fs = no - (All.TreeNodeIndexBase + MaxNodes);
                            if(fs >= 0 && fs < AllocatedForeignNodes) {fl_tag = ForeignLeafTag[fs];}
                        }
                        ew_nextnode = nop->u.d.nextnode;
                        ew_sibling  = nop->u.d.sibling;
                        ew_bf       = nop->u.d.bitflags;
                    }
                    node_kind = grav_classify_node(in_foreign, fl_tag, ew_nextnode, ew_bf);
                }

                //if(nop->N_part <= 1) /* open cell */
                if(!(ew_bf & (1 << BITFLAG_MULTIPLEPARTICLES)))
                {
                    /* Only a local node, or a foreign one shipped WITH its children, has anything
                     * below it.  A terminal foreign node holds a single particle whose multipole is
                     * that particle exactly, so fall through and use it where it stands. */
                    if(node_kind == GRAV_NODE_LOCAL || node_kind == GRAV_NODE_FOREIGN_OPENABLE)
                    {
                        no = ew_nextnode;
                        continue;
                    }
                }
                if(ghn) {
                    node_motion_prediction ew_pred;
                    const int pred_rc = grav_host_predict_node(*ghn, ti_Current, drift_tables, ew_last_ti, ew_last_dt_widen, ew_pred);
                    if(pred_rc == 1) {endrun(90001052);}
                    else if(pred_rc == 2) {endrun(90001007);}
                    mass         = ghn->mass;
                    dr           = Vec3<double>{(double) ew_pred.s_[0], (double) ew_pred.s_[1], (double) ew_pred.s_[2]} - pos;
                    ew_len       = (double) ew_pred.len_;
                    ew_center[0] = ghn->center[0];
                    ew_center[1] = ghn->center[1];
                    ew_center[2] = ghn->center[2];
                } else {
                    tree_node_bring_current(no, All.Ti_Current);   /* acquire fast path, per-node lock (force_node_drift_sync.h) */
                    mass         = nop->u.d.mass;
                    dr           = nop->u.d.s - pos;
                    ew_len       = (double) nop->len;
                    ew_center[0] = (double) nop->center[0];
                    ew_center[1] = (double) nop->center[1];
                    ew_center[2] = (double) nop->center[2];
                }
            }
            GRAVITY_NEAREST_XYZ(dr[0],dr[1],dr[2],-1);

            if(no < All.TreeParticleSlots)
            {no = nextnode_host[no];}
            else            /* we have an internal node. Need to check opening criterion */
            {
                openflag = 0;
                r2 = dr.norm_sq();
                if(r2 <= 0) {r2=MIN_REAL_NUMBER;}
                if(All.ErrTolTheta)    /* check Barnes-Hut opening criterion */
                {
                    if(ew_len * ew_len > r2 * All.ErrTolTheta * All.ErrTolTheta)
                    {
                        openflag = 1;
                    }
                }
#ifndef GRAVITY_HYBRID_OPENING_CRIT
                else        /* check relative opening criterion */
#else
                    if(!(All.Ti_Current == 0 && RestartFlag != 1))
#endif
                    {
                        if(mass * ew_len * ew_len > r2 * r2 * aold)
                        {
                            openflag = 1;
                        }
                        else
                        {
                            if(GRAVITY_NGB_PERIODIC_BOX_LONG_X(ew_center[0] - pos[0], ew_center[1] - pos[1], ew_center[2] - pos[2], -1) < 0.60 * ew_len)
                            {
                                if(GRAVITY_NGB_PERIODIC_BOX_LONG_Y(ew_center[0] - pos[0], ew_center[1] - pos[1], ew_center[2] - pos[2], -1) < 0.60 * ew_len)
                                {
                                    if(GRAVITY_NGB_PERIODIC_BOX_LONG_Z(ew_center[0] - pos[0], ew_center[1] - pos[1], ew_center[2] - pos[2], -1) < 0.60 * ew_len)
                                    {
                                        openflag = 1;
                                    }
                                }
                            }
                        }
                    }

                if(openflag)
                {
                    /* The multipole may still stand in for the whole node, but only if the node lies
                     * wholly on one side of every periodic boundary -- otherwise its daughters map to
                     * different nearest images and the correction has to be resolved below it -- and
                     * only if it is small compared with the box. */
                    int must_refine = 0;
                    for(int kdim = 0; kdim < 3 && !must_refine; kdim++)
                    {
                        u = ew_center[kdim] - pos[kdim];
                        if(u > boxhalf) {u -= boxsize;}
                        if(u < -boxhalf) {u += boxsize;}
                        if(fabs(u) > 0.5 * (boxsize - ew_len)) {must_refine = 1;}
                    }
                    if(!must_refine && ew_len > 0.20 * boxsize) {must_refine = 1;} /* cell is too large */

                    if(must_refine)
                    {
                        /* Only a node shipped with its children can be resolved below.  A foreign
                         * leaf is a single particle, so refining it would change nothing and using
                         * it is exact.  A truncated aggregate is neither: the import no longer
                         * carries the structure this walk resolves, so record it -- the count is
                         * reported once and drained after the walk (gravtree.cc), for the same
                         * reason as the primary walk's, this one being threaded over targets too. */
                        if(!grav_node_is_terminal(node_kind)) {no = ew_nextnode; continue;}
                        if(node_kind == GRAV_NODE_FOREIGN_TRUNCATED || node_kind == GRAV_NODE_FOREIGN_UNSHIPPABLE)
                        {
                            gravity_note_incomplete_import(no, (unsigned long long) P[target].ID, P[target].Type,
                                                           ew_len, mass);
                            if(node_kind == GRAV_NODE_FOREIGN_TRUNCATED) {gravity_note_incomplete_import_nodes(&no, 1, 0);}
                            else {gravity_note_unshippable_import(1);}
                        }
                    }
                }

                no = ew_sibling;    /* ok, node can be used */
            }
            
            /* compute the Ewald correction force */

            if(dr[0] < 0)
            {
                dr[0] = -dr[0];
                signx = +1;
            }
            else
            {signx = -1;}
            if(dr[1] < 0)
            {
                dr[1] = -dr[1];
                signy = +1;
            }
            else
            {signy = -1;}
            if(dr[2] < 0)
            {
                dr[2] = -dr[2];
                signz = +1;
            }
            else
            {signz = -1;}
            /* trilinear interp of the Ewald force octant tables via the shared SSOT helper
             * (gravtree_ewald.h): the index + 8 weights are built once from |dr| and applied to
             * all three force tables; the odd-force per-component signs stay here. */
            grav_ewald_interp_weights ew = grav_ewald_interp_setup(dr[0], dr[1], dr[2], fac_intp);
            acc[0] += mass * signx * grav_ewald_interp_apply(&fcorrx[0][0][0], ew);
            acc[1] += mass * signy * grav_ewald_interp_apply(&fcorry[0][0][0], ew);
            acc[2] += mass * signz * grav_ewald_interp_apply(&fcorrz[0][0][0], ew);
            cost++;
        }
        
    }

    /* add the result at the proper place (local target only; the imported-particle export path is retired) */
    P[target].GravAccel += acc;

    return cost;
}
#endif // #ifdef BOX_PERIODIC //









#ifdef SUBFIND
/* Local-only Barnes-Hut potential walk for SUBFIND unbinding. Foreign-rank mass is
 * supplied by the locally-installed LET nodes (LET is mandatory and force_treebuild
 * hard-stops on an incomplete LET), so no export/import round-trip is needed: each
 * rank fully computes its own particles' DM_Potential. Reaching a pseudo-particle
 * would mean the LET is incomplete -- a hard correctness failure, since the export
 * fallback is retired -- so we request a controlled stop and abandon the walk
 * (return nonzero; the caller drains at its next collective poll before any
 * potential-derived logic). */
int subfind_force_treeevaluate_potential(int target)
{
    struct NODE *nop = 0;
    MyDouble pot = 0;
    int no = All.TreeNodeIndexBase;    /* root node */
    double r2, dx, dy, dz, mass, r, u, h, h_inv, pos_x, pos_y, pos_z;

    pos_x = P[target].Pos[0];
    pos_y = P[target].Pos[1];
    pos_z = P[target].Pos[2];
    h = ForceSoftening_KernelRadius(target); h_inv = 1.0 / h;

    while(no >= 0)
    {
        /* What the imported tree allows this walk to do with the node; set once per node, above every
         * branch that could descend it (see let_data.h).  Particle leaves never reach the branches
         * that read it, so a local node is the right default. */
        grav_node_kind_t node_kind = GRAV_NODE_LOCAL;
        if(no >= All.TreeParticleSlots && no < All.TreeNodeIndexBase) {/* An index between the particle slots and the node base belongs to neither, so the tree is
             * malformed; stop rather than read a side array or Nodes[] out of bounds. */
            endrun(90001024); no = -1; continue;}
        if(no < All.TreeParticleSlots)    /* single particle: node index is the particle index */
        {
            dx = P[no].Pos[0] - pos_x;
            dy = P[no].Pos[1] - pos_y;
            dz = P[no].Pos[2] - pos_z;
            mass = P[no].GravitatingMass();
        }
        else
        {
            if(no >= All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes)    /* pseudo particle */
            {
                /* LET supplies complete foreign coverage in all allowed builds; the
                 * export fallback is retired. A pseudo here means the LET is incomplete. */
                endrun(90000080);    /* graceful stop request; does NOT return -- abandon this walk */
                return 1;
            }

            nop = &Nodes[no];
            mass = nop->u.d.mass;
            /* Same terminal-node contract as the gravity walks: this walk runs on the same installed
             * tree, so the wire tag decides whether a node's children are here to descend into. */
            {
                int in_foreign = (no >= All.TreeNodeIndexBase + MaxNodes &&
                                  no <  All.TreeNodeIndexBase + MaxNodes + MaxForeignNodes);
                int fl_tag = 0;
                if(in_foreign && ForeignLeafTag)
                {
                    int fs = no - (All.TreeNodeIndexBase + MaxNodes);
                    if(fs >= 0 && fs < AllocatedForeignNodes) {fl_tag = ForeignLeafTag[fs];}
                }
                node_kind = grav_classify_node(in_foreign, fl_tag, nop->u.d.nextnode, nop->u.d.bitflags);
            }
            if(!(nop->u.d.bitflags & (1 << BITFLAG_MULTIPLEPARTICLES)))
            {
                /* A terminal foreign node holds one particle; its multipole is that particle, so use
                 * it where it stands rather than following a pointer past the subtree. */
                if(mass && (node_kind == GRAV_NODE_LOCAL || node_kind == GRAV_NODE_FOREIGN_OPENABLE))
                {no = nop->u.d.nextnode; continue;}    /* open cell */
            }

            dx = nop->u.d.s[0] - pos_x;
            dy = nop->u.d.s[1] - pos_y;
            dz = nop->u.d.s[2] - pos_z;
        }
        GRAVITY_NEAREST_XYZ(dx,dy,dz,-1);
        r2 = dx * dx + dy * dy + dz * dz;
        if(no < All.TreeParticleSlots)
        {
            no = Nextnode[no];
        }
        else            /* internal node: check Barnes-Hut opening criterion */
        {
            double ErrTolThetaSubfind = All.ErrTolTheta;
            if(nop->len * nop->len > r2 * ErrTolThetaSubfind * ErrTolThetaSubfind)
            {
                /* A terminal foreign node has nothing below it to resolve, so it is consumed where
                 * it stands: a leaf IS the single particle, and an aggregate the sender shipped
                 * multipole-only is used as that multipole.  Unlike the gravity walks, this does not
                 * stop the run.  This potential is an unbinding estimate, not a force the run
                 * integrates, and its opening test is not the one the import was pruned against, so
                 * the aggregate would be refused far more often than the import is genuinely short.
                 * Its multipole is bounded by the accuracy the sender pruned to, which is better
                 * than what following the continuation pointer would do -- leave the node's mass out
                 * of the potential altogether. */
                if(mass && !grav_node_is_terminal(node_kind)) {no = nop->u.d.nextnode; continue;}    /* open cell */
            }
            no = nop->u.d.sibling;    /* node can be used */
        }

        r = sqrt(r2);
        if(r >= h)
        {pot += (-mass / r);}
        else
        {
            u = r * h_inv;
            pot += ( mass * kernel_gravity(u, h_inv, 1, -1) );
        }
    }

    P[target].u.DM_Potential = pot;
    return 0;
}
#endif // SUBFIND //




struct retained_tree_pool_t {
    struct NODE    *nodes_base;
    struct extNODE *extnodes_base;
    long long       node_slots;
    int            *nextnode;
    long long       nextnode_slots;
    int            *father;
    int             father_slots;
    int            *foreign_tag;
    int            *foreign_type;
    MyFloat        *foreign_zeta;
    MyFloat        *foreign_soft;
    int             foreign_slots;
    int             has_retained;
};

static struct retained_tree_pool_t g_retained_tree_pool = {0};
static long long g_live_node_slots = 0;
static long long g_live_nextnode_slots = 0;
static int       g_live_father_slots = 0;
static int       g_live_foreign_sidecar_slots = 0;

static long long retained_pool_bytes(const struct retained_tree_pool_t *p)
{
    long long b = 0;
    if(p->nodes_base)    {b += p->node_slots * (long long) sizeof(struct NODE);}
    if(p->extnodes_base) {b += p->node_slots * (long long) sizeof(struct extNODE);}
    if(p->nextnode)      {b += p->nextnode_slots * (long long) sizeof(int);}
    if(p->father)        {b += (long long) p->father_slots * (long long) sizeof(int);}
    if(p->foreign_tag)   {b += (long long) p->foreign_slots * (long long) sizeof(int);}
    if(p->foreign_type)  {b += (long long) p->foreign_slots * (long long) sizeof(int);}
    if(p->foreign_zeta)  {b += (long long) p->foreign_slots * (long long) sizeof(MyFloat);}
    if(p->foreign_soft)  {b += (long long) p->foreign_slots * (long long) sizeof(MyFloat);}
    return b;
}

static void release_retained_pool_contents(struct retained_tree_pool_t *p)
{
    if(p->father) {gpu_father_free(p->father); p->father = NULL;}
    void *batch[7] = {
        p->nextnode, p->extnodes_base, p->nodes_base,
        p->foreign_tag, p->foreign_type, p->foreign_zeta, p->foreign_soft
    };
    p->nextnode = NULL; p->extnodes_base = NULL; p->nodes_base = NULL;
    p->foreign_tag = NULL; p->foreign_type = NULL; p->foreign_zeta = NULL; p->foreign_soft = NULL;
    gpu_tree_free_bytes_batch(batch, 7);
    p->node_slots = 0; p->nextnode_slots = 0; p->father_slots = 0; p->foreign_slots = 0;
    p->has_retained = 0;
}

static void tree_zero_foreign_sidecars_omp(int *tag, int *type, MyFloat *zeta, MyFloat *soft, size_t count)
{
    if(count == 0) {return;}
    const size_t chunk = 65536;
    const size_t nchunks = (count + chunk - 1) / chunk;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(count >= 65536)
#endif
    for(size_t ci = 0; ci < nchunks; ci++) {
        const size_t lo = ci * chunk;
        const size_t n = (lo + chunk < count) ? chunk : (count - lo);
        if(tag)  {memset(tag  + lo, 0, n * sizeof(int));}
        if(type) {memset(type + lo, 0, n * sizeof(int));}
        if(zeta) {memset(zeta + lo, 0, n * sizeof(MyFloat));}
        if(soft) {memset(soft + lo, 0, n * sizeof(MyFloat));}
    }
}

static void tree_copy_bytes_omp(void *dst, const void *src, size_t nbytes)
{
    if(!dst || !src || nbytes == 0) {return;}
    const size_t chunk = 1024ULL * 1024ULL;
    const size_t nchunks = (nbytes + chunk - 1) / chunk;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(nbytes >= 4ULL * 1024ULL * 1024ULL)
#endif
    for(size_t ci = 0; ci < nchunks; ci++) {
        const size_t lo = ci * chunk;
        const size_t n = (lo + chunk < nbytes) ? chunk : (nbytes - lo);
        memcpy((char *) dst + lo, (const char *) src + lo, n);
    }
}

void force_tree_release_retained(void)
{
    if(!g_retained_tree_pool.has_retained) {return;}
    release_retained_pool_contents(&g_retained_tree_pool);
    gpu_gravity_tree_release();
    if(!tree_allocated_flag) {gizmo_mem_account_set(GIZMO_MEM_TREE_NODES, 0);}
}

/*! This function allocates the memory used for storage of the tree and of
 *  auxiliary arrays needed for tree-walk and link-lists.  Usually,
 *  maxnodes approximately equal to 0.7*tree_particle_slots is sufficient to
 *  store the tree for up to tree_particle_slots particles.
 */
void force_treeallocate(int maxnodes, int tree_particle_slots, int foreign_node_slots_exact, int foreign_storage_slots)
{
    int i;
    size_t bytes;
    double allbytes = 0, allbytes_topleaves = 0;
    double u;
    struct retained_tree_pool_t retained = g_retained_tree_pool;
    memset(&g_retained_tree_pool, 0, sizeof(g_retained_tree_pool));
    const int had_retained_soa = retained.has_retained;
    auto abort_cleanup_retained = [&]() {
        release_retained_pool_contents(&retained);
        if(had_retained_soa) {gpu_gravity_tree_release();}
    };
    g_live_node_slots = 0;
    g_live_nextnode_slots = 0;
    g_live_father_slots = 0;
    g_live_foreign_sidecar_slots = 0;
    
    tree_allocated_flag = 1;
    /* Reset the tree-node byte total for a fresh tree. Every caller frees the prior
       tree before rebuilding (domain and subfind free first; the LET/tree retry frees
       inside its loop) or starts from a fresh state (restart), so the counter is
       already 0 here in normal flow; the reset additionally clears any stale total left
       by a prior partial-allocation controlled-stop. Bytes accumulate per successful
       UVM array below and zero again on free. DomainNodeIndex / TopNodeNodeIndex go
       through mymalloc (Base arena) and are not counted here, to avoid double-counting
       the Base total. */
    gizmo_mem_account_set(GIZMO_MEM_TREE_NODES, 0);
    DomainNodeIndex = (int *) mymalloc("DomainNodeIndex", bytes = NTopleaves * sizeof(int));
    allbytes_topleaves += bytes;
    /* Top-leaf-router geometry SSOT (allocated immediately after DomainNodeIndex
     * so the mymalloc LIFO free order in force_treefree is simply the reverse).
     * Sized for ALL topnodes (internal + leaf); populated in
     * force_create_empty_nodes. */
    TopNodeNodeIndex = (int *) mymalloc("TopNodeNodeIndex", bytes = (NTopnodes > 0 ? NTopnodes : 1) * sizeof(int));
    allbytes_topleaves += bytes;
    for(i = 0; i < NTopnodes; i++) TopNodeNodeIndex[i] = -1;  /* sentinel: post-build validation requires all populated */
    /* The tree's storage contract, enforced at the single point every caller passes through:
     *     NumPart  <=  tree_particle_slots  <=  All.TreeNodeIndexBase.
     * The upper leg keeps particle and node indices from ever overlapping (the base is fixed for
     * the run); the lower leg keeps every local particle index addressable in Father[] and
     * Nextnode[], whatever capacity a caller chooses. */
    if(tree_particle_slots > All.TreeNodeIndexBase)
    {
        printf("force_treeallocate: %d particle slots exceed the tree node index base %d, so particle and node indices would overlap.\n",
               tree_particle_slots, All.TreeNodeIndexBase);
        fflush(stdout);
        gizmo_request_controlled_stop(90001023, "force_treeallocate: particle slots exceed the tree node index base (restarting with a much larger PartAllocFactor is the usual cause; restart with the original value, or start a fresh run at the larger one)", __FILE__, __LINE__, __FUNCTION__);
        abort_cleanup_retained();
        return;
    }
    if(NumPart > tree_particle_slots)
    {
        printf("force_treeallocate: %d local particles exceed the %d particle slots this tree is being allocated for.\n",
               NumPart, tree_particle_slots);
        fflush(stdout);
        gizmo_request_controlled_stop(90001025, "force_treeallocate: local particle count exceeds the tree's particle slots", __FILE__, __LINE__, __FUNCTION__);
        abort_cleanup_retained();
        return;
    }
    All.TreeParticleSlots = tree_particle_slots;
    MaxNodes = maxnodes;
    /* LET: foreign-node headroom in Nodes_base/Extnodes_base/Nextnode.
     * Index map (single source of truth).  Write Base for All.TreeNodeIndexBase:
     *   [0,                              Base)                                      -> particles
     *   [Base,                           Base+MaxNodes)                             -> local tree nodes
     *   [Base+MaxNodes,                  Base+MaxNodes+MaxForeignNodes)             -> foreign tree nodes (LET unpack)
     *   [Base+MaxNodes+MaxForeignNodes,  Base+MaxNodes+MaxForeignNodes+NTopleaves)  -> pseudo-particles
     * SoA slot for any node index `no` (local OR foreign): idx = no - Base (same formula).
     * These are INDICES.  Storage is separate and follows real counts: Nextnode[]/Father[] hold
     * All.TreeParticleSlots particle slots (with Nextnode[] carrying the pseudo segment after them).
     * Nothing is ever sized from Base.
     * The foreign range is where index and storage part company, and the distinction is the whole
     * reason the arena is affordable.  MaxForeignNodes is a CEILING on the index range: it fixes
     * where the pseudo-particles start, so it must be identical on every rank, stable for the whole
     * tree epoch, and reproducible from a restart file.  What it costs to raise is arithmetic plus
     * four bytes per slot in Nextnode[] -- so it is set generously and left alone.  The NODES
     * themselves are the expensive part, and how many of them a rank receives is known only after
     * the import counts have been exchanged, long after this function runs.  So Nodes_base and
     * Extnodes_base are allocated here for the local tree plus the foreign storage the caller passes
     * (foreign_storage_slots: for the gravity tree, the reservation derived from this rank's past demand,
     * zero otherwise), and force_tree_grow_foreign_storage adds the rest once the exact count is in
     * hand -- see AllocatedForeignNodes.  Each rank sizes from its OWN past demand: sizing from the
     * ceiling instead would reserve every rank the worst rank's import, for the whole run.
     * MaxForeignNodes starts at MaxNodes + synth_overhead, where synth_overhead accounts
     * for synthesized particle leaves (one entry per particle that is a direct child of an essential
     * multi-particle node).  Synthesis overhead ≤ NumPart_per_rank per received rank; using
     * 2 × (All.MaxPartAssignable / PartAllocFactor) = 2 × TotNumPart / NTask as headroom covers NTask=2
     * worst case (both ranks overlap entirely) while staying modest for large NTask.  The
     * factor is fixed within a run, which is required: this term sets MaxForeignNodes and so
     * the pseudo-particle index base, which restart-serialized node pointers are written
     * against.  That is why the ASSIGNMENT cap appears here and not the storage capacity:
     * storage may be raised to hold an unusually large ghost import, on one rank and not
     * another, so deriving from it would make the index base differ between ranks and move
     * during a run.  The assignment cap is the same number everywhere and holds still for as long
     * as any tree does -- it is worked out again only at a restart, before that run builds a tree
     * of its own -- and it is brought up to date there rather than left at whatever the initial
     * conditions held.  The ratio is the balanced particle count on any run whose cap still tracks
     * that count.  It is only an approximation to it on a run that has grown past what it can
     * index, where the cap holds still instead of following: the term is then whatever the cap and
     * the factor in force imply, which errs HIGH if the factor was also lowered there, and high is
     * the safe direction -- this bounds an index range, not a storage size.  That run is at
     * the edge of its index space, and the runtime foreign floor (RuntimeMinLETForeignNodes), which
     * ratchets up when an import does not fit and travels in the restart file, is what covers it.
     * Do NOT re-base this on All.TotNumPart directly,
     * which splits/spawns/eliminations mutate mid-epoch and would move the pseudo range under
     * pointers already written against it.
     * The restart read does not derive at all: it passes the capacity stored in the file
     * (foreign_node_slots_exact), because inside the read window All.MaxPart is the WRITER's
     * (restored for the serialized Nextnode layout) while PartAllocFactor may already be a
     * reader-edited value, so a derivation there would mix provenance and move the pseudo range
     * out from under pointers that are already written.  Every later tree is built from scratch
     * and serializes nothing, so it derives normally.
     * Numforeignnodes (current count, <= AllocatedForeignNodes <= MaxForeignNodes) is reset on each
     * LET exchange.  The range is empty (MaxForeignNodes = 0) only before the first tree is
     * allocated, when a restart file carries none, or in a build that never imports
     * (TREE_IMPORTS_FOREIGN_SUBTREES undefined). */
    if(foreign_node_slots_exact >= 0)
    {
        /* Restart read: the index ceiling the file's node pointers were written against, not an
         * occupancy -- Numforeignnodes is the current count and is not serialized here, and neither
         * are the foreign nodes themselves, which the first tree build after the restart re-imports. */
        MaxForeignNodes = foreign_node_slots_exact;
    }
    else
    {
        double synth_overhead = 2.0 * (double)All.MaxPartAssignable / (double)All.PartAllocFactor;
        /* A starting guess only.  What a rank actually imports is not predictable from the size of
         * its own tree, so this is deliberately not tuned: the runtime floor below is raised to the
         * demand the first time an import does not fit, and that is what sizes the range from then
         * on.  Being wrong here costs one extra tree rebuild, and the range itself costs four bytes
         * per slot. */
        long long base = (long long) ceil((double)MaxNodes + synth_overhead);
        /* Take the larger of the starting guess and the runtime floor (raised by force_treebuild
         * when an import does not fit the index range). This is the SOLE place MaxForeignNodes is
         * derived. */
        long long want = (base > RuntimeMinLETForeignNodes) ? base : RuntimeMinLETForeignNodes;
#ifndef TREE_IMPORTS_FOREIGN_SUBTREES
        want = 0;   /* nothing is ever imported */
#endif
        if(want < 0) want = 0;
        if(want > (long long)INT_MAX)
        {
            printf("force_treeallocate: LET foreign-node capacity %lld exceeds INT_MAX "
                   "(MaxNodes=%d, RuntimeMinLETForeignNodes=%lld). Stopping.\n",
                   want, MaxNodes, RuntimeMinLETForeignNodes);
            fflush(stdout);
            endrun(90000082);   /* graceful drain; same family as the foreign-arena UVM OOM below */
            want = (long long)INT_MAX;
        }
        MaxForeignNodes = (int) want;
    }
    if(MaxForeignNodes < 0) {MaxForeignNodes = 0;}
    {
        long long index_space_top = (long long) All.TreeNodeIndexBase + (long long) MaxNodes
                                  + (long long) MaxForeignNodes + (long long) NTopleaves;
        if(index_space_top >= (long long) INT_MAX)
        {
            printf("force_treeallocate: tree index space %lld exceeds the int range (base=%d, MaxNodes=%d, MaxForeignNodes=%d, NTopleaves=%d).\n",
                   index_space_top, All.TreeNodeIndexBase, MaxNodes, MaxForeignNodes, NTopleaves);
            fflush(stdout);
            /* Return before allocating anything, the same shape the UVM-OOM paths below use: the
             * node pointers stay NULL from force_treefree, so every caller either polls the stop
             * or NULL-checks and skips its payload before touching the tree.  The base is fixed
             * for the run, so unlike the LET foreign arena this cannot be retried smaller. */
            gizmo_request_controlled_stop(90001022, "force_treeallocate: tree node index space exceeds the int range (add ranks/nodes, or lower PartAllocFactor so the tree index base is smaller)", __FILE__, __LINE__, __FUNCTION__);
            abort_cleanup_retained();
            return;
        }
    }
    Numforeignnodes = 0;
    int foreign_slots = (foreign_storage_slots > 0) ? foreign_storage_slots : 0;
    if(foreign_slots > MaxForeignNodes) {foreign_slots = MaxForeignNodes;}
    AllocatedForeignNodes = 0;   /* raised below once the storage for foreign_slots exists */
    /* FOF/SUBFIND/twopoint pseudo-particle threshold uses
     * `TreeNodeIndexBase+MaxNodes+MaxForeignNodes` (matches the
     * forcetree.cc/let_pack.cc convention).  Halo finding uses two different trees:
     * subfind_loctree builds a private one with no pseudo-particles and no LET, while
     * the group-subset walks go through force_treebuild, which does run
     * let_run_exchange().  The threshold is an index ceiling, not a count, so it is right in
     * both regimes whatever Numforeignnodes happens to be. */
    long long total_node_slots = (long long) MaxNodes + 1LL + (long long) foreign_slots;   /* the local tree, then the foreign storage asked for */
    node_arrays_foreign_slots = foreign_slots;
    /* Nodes_base / Extnodes_base live in SharedSpace (UVM) so GPU
     * kernels can read/write them directly.  Same pattern as Father[] and
     * Nextnode[] below.  Skip mymalloc accounting; kokkos_malloc has its
     * own. */
    if(retained.nodes_base && retained.extnodes_base
       && retained.node_slots >= total_node_slots
       && (retained.node_slots <= 2LL * total_node_slots
           || (retained.node_slots <= 4LL * total_node_slots
               && gizmo_tree_speculative_grow_fits((size_t)(retained.node_slots - total_node_slots) * (sizeof(struct NODE) + sizeof(struct extNODE)),
                                                   (size_t)(retained.node_slots - total_node_slots) * (sizeof(struct NODE) + sizeof(struct extNODE))))))
    {
        Nodes_base    = retained.nodes_base;    retained.nodes_base    = NULL;
        Extnodes_base = retained.extnodes_base; retained.extnodes_base = NULL;
        g_live_node_slots = retained.node_slots;
        retained.node_slots = 0;
        gizmo_mem_account_add(GIZMO_MEM_TREE_NODES, g_live_node_slots * (long long) sizeof(struct NODE));
        gizmo_mem_account_add(GIZMO_MEM_TREE_NODES, g_live_node_slots * (long long) sizeof(struct extNODE));
    }
    else
    {
        {
            void *ret_nodes[2] = {retained.extnodes_base, retained.nodes_base};
            retained.extnodes_base = NULL;
            retained.nodes_base    = NULL;
            gpu_tree_free_bytes_batch(ret_nodes, 2);
        }
        retained.node_slots = 0;
        /* Optional pre-reserved foreign slots must never turn a clean allocation into a
         * controlled stop: if the foreign-padded allocation fails, retry local-only (0 foreign
         * slots) and let force_tree_grow_foreign_storage size on demand after LET counting. */
        for(int alloc_try = 0; alloc_try < 2; alloc_try++)
        {
            if(alloc_try == 1)
            {
                if(foreign_slots <= 0) {break;}
                if(Nodes_base) {gpu_tree_free_bytes(Nodes_base); Nodes_base = NULL;}
                foreign_slots = 0;
                node_arrays_foreign_slots = 0;
                total_node_slots = (long long) MaxNodes + 1LL;
            }
            bytes = (size_t) total_node_slots * sizeof(struct NODE);
            Nodes_base = (struct NODE *) gpu_tree_alloc_host_built_bytes(bytes, "tree_nodes");
            if(!Nodes_base) {continue;}
            bytes = (size_t) total_node_slots * sizeof(struct extNODE);
            Extnodes_base = (struct extNODE *) gpu_tree_alloc_host_built_bytes(bytes, "tree_extnodes");
            if(Extnodes_base) {break;}
        }
        if(!Nodes_base)
        {
            printf("failed to allocate %d tree-nodes (%g MB) in SharedSpace.\n",
                   MaxNodes, ((double) total_node_slots * sizeof(struct NODE)) / (1024.0 * 1024.0));
            gizmo_request_controlled_stop(90000082, "force_treeallocate: tree Nodes UVM/SharedSpace OOM (add ranks/nodes or reduce tree/LET-foreign demand)", __FILE__, __LINE__, __FUNCTION__);
            abort_cleanup_retained();
            return;
        }
        gizmo_mem_account_add(GIZMO_MEM_TREE_NODES, total_node_slots * (long long) sizeof(struct NODE));   /* Nodes_base */
        if(!Extnodes_base)
        {
            printf("failed to allocate %d tree-extnodes (%g MB) in SharedSpace.\n",
                   MaxNodes, ((double) total_node_slots * sizeof(struct extNODE)) / (1024.0 * 1024.0));
            gizmo_request_controlled_stop(90000083, "force_treeallocate: tree Extnodes UVM/SharedSpace OOM (add ranks/nodes or reduce tree/LET-foreign demand)", __FILE__, __LINE__, __FUNCTION__);
            abort_cleanup_retained();
            return;
        }
        gizmo_mem_account_add(GIZMO_MEM_TREE_NODES, total_node_slots * (long long) sizeof(struct extNODE));   /* Extnodes_base */
        g_live_node_slots = total_node_slots;
    }
    Nodes = Nodes_base - All.TreeNodeIndexBase;
    Extnodes = Extnodes_base - All.TreeNodeIndexBase;
    /* Nextnode also in SharedSpace; soa->nextnode_aux is aliased to
     * this pointer (no separate buffer, no per-walk memcpy).
     * Pseudo-particles live at Nextnode[All.TreeParticleSlots + pseudo ordinal]
     * after the foreign range; foreign nodes carry their next-sibling pointers in NODE.u.d
     * directly so they don't consume Nextnode[] slots, but we extend the buffer so the
     * pseudo-particle range stays in bounds after the index shift. */
    long long nextnode_slots = (long long) tree_particle_slots + (long long) NTopnodes + (long long) MaxForeignNodes;
    if(retained.nextnode
       && retained.nextnode_slots >= nextnode_slots
       && retained.nextnode_slots <= 2LL * nextnode_slots)
    {
        Nextnode = retained.nextnode; retained.nextnode = NULL;
        g_live_nextnode_slots = retained.nextnode_slots;
        retained.nextnode_slots = 0;
        gpu_gravity_tree_alias_nextnode(Nextnode, (int) nextnode_slots);
        gizmo_mem_account_add(GIZMO_MEM_TREE_NODES, g_live_nextnode_slots * (long long) sizeof(int));
    }
    else
    {
        if(retained.nextnode) {gpu_tree_free_bytes(retained.nextnode); retained.nextnode = NULL; retained.nextnode_slots = 0;}
        bytes = (size_t) nextnode_slots * sizeof(int);
        Nextnode = (int *) gpu_tree_alloc_bytes(bytes, "tree_nextnode");
        if(!Nextnode)
        {
            printf("Failed to allocate %lld 'Nextnode' slots (%g MB) in SharedSpace\n",
                   nextnode_slots, bytes / (1024.0 * 1024.0));
            gizmo_request_controlled_stop(90000084, "force_treeallocate: tree Nextnode UVM/SharedSpace OOM (add ranks/nodes or reduce tree/LET-foreign demand)", __FILE__, __LINE__, __FUNCTION__);
            abort_cleanup_retained();
            return;
        }
        gpu_gravity_tree_alias_nextnode(Nextnode, (int) nextnode_slots);
        gizmo_mem_account_add(GIZMO_MEM_TREE_NODES, (long long) bytes);   /* Nextnode */
        g_live_nextnode_slots = nextnode_slots;
    }
    /* Father[] is UVM (SharedSpace) so the GPU father kernel can
     * write into it directly and host readers (setup_smoothinglengths etc.)
     * page-fault on touch.  No per-tree-build deep_copy needed.  Skip the
     * mymalloc accounting; the matching gpu_father_free lives in force_treefree. */
    if(retained.father
       && retained.father_slots >= tree_particle_slots
       && (long long) retained.father_slots <= 2LL * (long long) tree_particle_slots)
    {
        Father = retained.father; retained.father = NULL;
        g_live_father_slots = retained.father_slots;
        retained.father_slots = 0;
        gizmo_mem_account_add(GIZMO_MEM_TREE_NODES, (long long) g_live_father_slots * (long long) sizeof(int));
    }
    else
    {
        if(retained.father) {gpu_father_free(retained.father); retained.father = NULL; retained.father_slots = 0;}
        bytes = (size_t)tree_particle_slots * sizeof(int);
        Father = gpu_father_alloc(tree_particle_slots);
        if(!Father)
        {
            printf("Failed to allocate %d spaces for 'Father' array (%g MB) in SharedSpace\n",
                   tree_particle_slots, bytes / (1024.0 * 1024.0));
            gizmo_request_controlled_stop(90000085, "force_treeallocate: tree Father UVM/SharedSpace OOM (add ranks/nodes or reduce tree/LET-foreign demand)", __FILE__, __LINE__, __FUNCTION__);
            abort_cleanup_retained();
            return;
        }
        gizmo_mem_account_add(GIZMO_MEM_TREE_NODES, (long long) bytes);   /* Father */
        g_live_father_slots = tree_particle_slots;
    }
    /* The foreign-leaf identity sidecar follows the foreign node storage: one entry per foreign slot reserved above,
     * zeroed, so every slot reads as a plain node until the install writes it.  With no slots reserved, or if the
     * sidecar cannot be had, the pointers stay NULL (which every reader tests for), AllocatedForeignNodes stays 0,
     * and force_tree_grow_foreign_storage creates both together once the import count is known, reallocating the
     * node arrays at the exact count (their unused room is released then). */
    ForeignLeafTag = ForeignLeafType = NULL; ForeignLeafZeta = ForeignLeafSoft = NULL;
    if(foreign_slots > 0)
    {
        if(retained.foreign_tag && retained.foreign_type && retained.foreign_zeta && retained.foreign_soft
           && retained.foreign_slots >= foreign_slots
           && ((long long) retained.foreign_slots <= 2LL * (long long) foreign_slots
               || ((long long) retained.foreign_slots <= 4LL * (long long) foreign_slots
                   && gizmo_tree_speculative_grow_fits((size_t)(retained.foreign_slots - foreign_slots) * (2ULL * sizeof(int) + 2ULL * sizeof(MyFloat)),
                                                       (size_t)(retained.foreign_slots - foreign_slots) * (2ULL * sizeof(int) + 2ULL * sizeof(MyFloat))))))
        {
            ForeignLeafTag  = retained.foreign_tag;  retained.foreign_tag  = NULL;
            ForeignLeafType = retained.foreign_type; retained.foreign_type = NULL;
            ForeignLeafZeta = retained.foreign_zeta; retained.foreign_zeta = NULL;
            ForeignLeafSoft = retained.foreign_soft; retained.foreign_soft = NULL;
            g_live_foreign_sidecar_slots = retained.foreign_slots;
            retained.foreign_slots = 0;
            /* Preserve already-allocated retained headroom when BOTH host node arrays and the
             * retained GPU mirror already cover it, avoiding clamping alloc/used to 1.00 and
             * triggering immediate re-enabling/realloc on the next build. Zero the full enabled
             * range so no stale tags can ever be exposed. */
            int enable_foreign = foreign_slots;
            {
                const int soa_cap_now = gpu_gravity_tree_capacity();
                const int soa_fcap_now = gpu_gravity_tree_foreign_leaf_cap();
                if(soa_cap_now > 0 && soa_fcap_now > 0) {
                    const long long local_slots_now = (long long) MaxNodes + 1LL;
                    long long host_cap = g_live_node_slots - local_slots_now;
                    if(host_cap > (long long) g_live_foreign_sidecar_slots) {host_cap = (long long) g_live_foreign_sidecar_slots;}
                    if(host_cap > (long long) MaxForeignNodes) {host_cap = (long long) MaxForeignNodes;}
                    long long mirror_cap = (long long) soa_cap_now - local_slots_now;
                    if(mirror_cap > (long long) soa_fcap_now) {mirror_cap = (long long) soa_fcap_now;}
                    if(mirror_cap < host_cap) {host_cap = mirror_cap;}
                    if(host_cap > (long long) enable_foreign) {enable_foreign = (int) host_cap;}
                }
            }
            if(enable_foreign > 0)
            {
                memset(ForeignLeafTag,  0, (size_t) enable_foreign * sizeof(int));
                memset(ForeignLeafType, 0, (size_t) enable_foreign * sizeof(int));
                memset(ForeignLeafZeta, 0, (size_t) enable_foreign * sizeof(MyFloat));
                memset(ForeignLeafSoft, 0, (size_t) enable_foreign * sizeof(MyFloat));
            }
            gizmo_mem_account_add(GIZMO_MEM_TREE_NODES, (long long) g_live_foreign_sidecar_slots * (long long) (2 * sizeof(int) + 2 * sizeof(MyFloat)));
            AllocatedForeignNodes = enable_foreign;
            node_arrays_foreign_slots = enable_foreign;
        }
        else
        {
            {
                void *ret_f[4] = {retained.foreign_tag, retained.foreign_type, retained.foreign_zeta, retained.foreign_soft};
                retained.foreign_tag = NULL; retained.foreign_type = NULL; retained.foreign_zeta = NULL; retained.foreign_soft = NULL;
                gpu_tree_free_bytes_batch(ret_f, 4);
            }
            retained.foreign_slots = 0;
            ForeignLeafTag  = (int *)     gpu_tree_alloc_host_built_bytes((size_t) foreign_slots * sizeof(int),     "tree_foreign_tag");
            ForeignLeafType = (int *)     gpu_tree_alloc_host_built_bytes((size_t) foreign_slots * sizeof(int),     "tree_foreign_type");
            ForeignLeafZeta = (MyFloat *) gpu_tree_alloc_host_built_bytes((size_t) foreign_slots * sizeof(MyFloat), "tree_foreign_zeta");
            ForeignLeafSoft = (MyFloat *) gpu_tree_alloc_host_built_bytes((size_t) foreign_slots * sizeof(MyFloat), "tree_foreign_soft");
            if(ForeignLeafTag && ForeignLeafType && ForeignLeafZeta && ForeignLeafSoft)
            {
                tree_zero_foreign_sidecars_omp(ForeignLeafTag, ForeignLeafType, ForeignLeafZeta, ForeignLeafSoft, (size_t) foreign_slots);
                gizmo_mem_account_add(GIZMO_MEM_TREE_NODES, (long long) foreign_slots * (long long) (2 * sizeof(int) + 2 * sizeof(MyFloat)));
                AllocatedForeignNodes = foreign_slots;
                g_live_foreign_sidecar_slots = foreign_slots;
            }
            else
            {
                printf("force_treeallocate: rank %d could not allocate the foreign-leaf sidecars for %d reserved foreign slots; "
                       "this tree's import will be sized at the exchange instead.\n", ThisTask, foreign_slots);
                fflush(stdout);
                void *fail_f[4] = {ForeignLeafTag, ForeignLeafType, ForeignLeafZeta, ForeignLeafSoft};
                ForeignLeafTag = NULL; ForeignLeafType = NULL; ForeignLeafZeta = NULL; ForeignLeafSoft = NULL;
                gpu_tree_free_bytes_batch(fail_f, 4);
                g_live_foreign_sidecar_slots = 0;
            }
        }
    }
    release_retained_pool_contents(&retained);

    /* Don't add to allbytes — kokkos_malloc accounting is separate. */
    if(first_flag == 0)
    {
        first_flag = 1;
        if(ThisTask == 0)
        {
            printf
            ("Allocated %g MByte for tree, and %g Mbyte for top-leaves.  (presently allocated %g MB)\n",
             allbytes / (1024.0 * 1024.0), allbytes_topleaves / (1024.0 * 1024.0),
             AllocatedBytes / (1024.0 * 1024.0));
            /* Gravity-node sizing audit. Lists active payload #ifdefs
             * that inflate NODE/extNODE; informs the compact-node variants. */
            printf("Gravity tree node sizes: sizeof(NODE)=%zu B, sizeof(extNODE)=%zu B; "
                   "MyGravFloat=%zu B (mixed-precision gravity %s). Active payload flags:",
                   sizeof(struct NODE), sizeof(struct extNODE), sizeof(MyGravFloat),
#ifdef GRAVITY_MIXED_PRECISION
                   "ON"
#else
                   "OFF"
#endif
                   );
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
            printf(" GRAVTREE_CALCULATE_GAS_MASS_IN_NODE");
#endif
#ifdef RT_USE_GRAVTREE
            printf(" RT_USE_GRAVTREE");
#endif
#ifdef CHIMES_STELLAR_FLUXES
            printf(" CHIMES_STELLAR_FLUXES");
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
            printf(" RT_SEPARATELY_TRACK_LUMPOS");
#endif
#ifdef SINK_PHOTONMOMENTUM
            printf(" SINK_PHOTONMOMENTUM");
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
            printf(" COSMIC_RAY_SUBGRID_LEBRON");
#endif
#ifdef SINK_CALC_DISTANCES
            printf(" SINK_CALC_DISTANCES");
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
            printf(" ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION");
#endif
#ifdef DM_SCALARFIELD_SCREENING
            printf(" DM_SCALARFIELD_SCREENING");
#endif
            printf("\n");
        }
        for(i = 0; i < NTAB; i++)
        {
            u = 3.0 / NTAB * (i + 0.5);
            shortrange_table[i] = erfc(u) + 2.0 * u / sqrt(M_PI) * exp(-u * u);
            shortrange_table_potential[i] = erfc(u);
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
            shortrange_table_tidal[i] = 4.0 * u * u * u / sqrt(M_PI) * exp(-u * u);
#endif
        }
    }
}


/*! Give the foreign-node range the storage it needs, now that the LET exchange has counted
 *  exactly how many nodes this rank is about to receive.
 *
 *  force_treeallocate cannot know the count: it depends on the tree that has yet to be built,
 *  and on what every other rank decides to send.  For the gravity tree it reserves storage derived
 *  from this rank's past demand, so this returns at once unless the import has grown past that
 *  reservation; otherwise it reallocates the node arrays at the exact count and copies the local tree
 *  across.  Sizing from the index ceiling instead would hand every rank the worst rank's import
 *  for the whole run.
 *
 *  Called once per tree build, before the first foreign node is installed, on every rank
 *  (a rank importing nothing passes 0 and does nothing).  Growth is one-way within a build:
 *  the count is exact, so there is never a second ask.
 *
 *  Each array is replaced only once its successor is allocated and filled, so a failure here
 *  leaves the tree exactly as it was, with a status for the caller to reduce and report.
 *  Returns 0 on success, nonzero on failure. */
int force_tree_foreign_needs_physical_grow(long long foreign_needed)
{
    if(foreign_needed <= 0) {return 0;}
    if(foreign_needed > (long long) MaxForeignNodes) {return 0;}
    const long long local_slots = (long long) MaxNodes + 1LL;
    const long long req_slots   = local_slots + foreign_needed;
    const int host_fits = (g_live_node_slots >= req_slots
                           && (long long) g_live_foreign_sidecar_slots >= foreign_needed
                           && ForeignLeafTag && ForeignLeafType && ForeignLeafZeta && ForeignLeafSoft) ? 1 : 0;
    const int mirror_cap = gpu_gravity_tree_capacity();
    const int mirror_fcap = gpu_gravity_tree_foreign_leaf_cap();
    const int mirror_fits = (!gpu_gravity_tree_valid())
                            || ((long long) mirror_cap >= req_slots && (long long) mirror_fcap >= foreign_needed);
    return (host_fits && mirror_fits) ? 0 : 1;
}

static size_t force_tree_grow_host_bytes_for(long long total_slots, long long foreign_slots)
{
    const size_t node_b = (size_t) total_slots * (sizeof(struct NODE) + sizeof(struct extNODE));
    const size_t side_b = (size_t) foreign_slots * (2 * sizeof(int) + 2 * sizeof(MyFloat));
    return node_b + side_b;
}

int force_tree_grow_foreign_storage(long long foreign_needed, int sync_grow_any)
{
    if(foreign_needed <= 0) {return 0;}   /* nothing to add */
    if(foreign_needed > (long long) MaxForeignNodes)
    {
        /* The caller checks this against the ceiling first and retries the whole build with a
         * larger one, so reaching here means the two disagree.  Refuse rather than allocate
         * storage for indices the pseudo-particle range already occupies. */
        printf("force_tree_grow_foreign_storage: asked for %lld foreign nodes on rank %d, above the index ceiling %d.\n",
               foreign_needed, ThisTask, MaxForeignNodes);
        fflush(stdout);
        return 1;
    }
    const int n_foreign_req = (int) foreign_needed;
    /* Preferred capacity includes a 16,384-slot headroom above foreign_needed (clamped to
     * MaxForeignNodes) so targeted on-demand LET patches can append missing subtrees in place
     * without triggering a full rebuild. Exact foreign_needed remains the OOM fallback. */
    long long preferred_foreign_ll = foreign_needed + 16384LL;
    if(preferred_foreign_ll > (long long) MaxForeignNodes) {preferred_foreign_ll = (long long) MaxForeignNodes;}
    const int n_foreign_pref = (int) preferred_foreign_ll;

    const long long local_slots = (long long) MaxNodes + 1LL;   /* the +1 sentinel travels with the local tree */
    const long long req_slots   = local_slots + (long long) n_foreign_req;
    int old_foreign = AllocatedForeignNodes;
    const long long keep_slots = local_slots + (long long) Numforeignnodes;

    auto try_enable_retained = [&](int min_foreign, int allow_fallback_to_old) -> int {
        const long long min_slots = local_slots + (long long) min_foreign;
        if(!(g_live_node_slots >= min_slots && g_live_foreign_sidecar_slots >= min_foreign
             && ForeignLeafTag && ForeignLeafType && ForeignLeafZeta && ForeignLeafSoft))
        {
            return 0;
        }
        long long usable_foreign = g_live_node_slots - local_slots;
        if(usable_foreign > g_live_foreign_sidecar_slots) {usable_foreign = g_live_foreign_sidecar_slots;}
        if(usable_foreign > (long long) MaxForeignNodes) {usable_foreign = (long long) MaxForeignNodes;}
        const int n_foreign_use = (usable_foreign >= (long long) min_foreign) ? (int) usable_foreign : min_foreign;
        AllocatedForeignNodes = n_foreign_use;
        const int quiet_pref = (n_foreign_use > n_foreign_req || (allow_fallback_to_old && old_foreign >= n_foreign_req)) ? 1 : 0;
        int mirror_ok = gpu_gravity_tree_grow_foreign((int)(local_slots + (long long) n_foreign_use), (int) keep_slots, quiet_pref);
        if(!mirror_ok && n_foreign_use > n_foreign_req)
        {
            if(allow_fallback_to_old && old_foreign >= n_foreign_req)
            {
                AllocatedForeignNodes = old_foreign;
                return 1;
            }
            AllocatedForeignNodes = n_foreign_req;
            mirror_ok = gpu_gravity_tree_grow_foreign((int) req_slots, (int) keep_slots, 0);
        }
        if(!mirror_ok) {AllocatedForeignNodes = old_foreign; return -1;}
        gpu_node_dirty_grow_to((int)(local_slots + (long long) AllocatedForeignNodes));
        if(AllocatedForeignNodes > old_foreign)
        {
            const size_t extra = (size_t)(AllocatedForeignNodes - old_foreign);
            tree_zero_foreign_sidecars_omp(ForeignLeafTag  + old_foreign, ForeignLeafType + old_foreign,
                                           ForeignLeafZeta + old_foreign, ForeignLeafSoft + old_foreign, extra);
        }
        node_arrays_foreign_slots = AllocatedForeignNodes;
        return 1;
    };

    /* Fast path: already have full patch headroom, OR retained physical buffers already hold enough. */
    int already_fits_pref = (n_foreign_pref <= AllocatedForeignNodes) ? 1 : 0;
    if(!already_fits_pref)
    {
        const int rc_fast = try_enable_retained(n_foreign_pref, 1);
        if(rc_fast > 0) {already_fits_pref = 1; old_foreign = AllocatedForeignNodes;}
        else if(rc_fast < 0) {return 1;}
    }

    auto spec_grow_fits_checked = [&](long long slots_ll, long long foreign_ll) -> int {
        const size_t host_aos = force_tree_grow_host_bytes_for(slots_ll, foreign_ll);
        const size_t dev_soa  = gpu_gravity_tree_slab_bytes_for((int) slots_ll, (int) foreign_ll);
        if(dev_soa == SIZE_MAX) {return 0;}
        /* SharedSpace SoA + dirty sidecars (2 ints/slot) can be host-resident (including CPU
         * builds where device queries are unavailable): charge both to host RAM headroom. */
        const size_t dirty_b  = (size_t) slots_ll * (2ULL * sizeof(int));
        if(host_aos > SIZE_MAX - dev_soa || host_aos + dev_soa > SIZE_MAX - dirty_b) {return 0;}
        return gizmo_tree_speculative_grow_fits(host_aos + dev_soa + dirty_b, dev_soa);
    };

    /* Synchronized piggyback grow: when another rank is ALREADY stalling the grow barrier for
     * a physical reallocation, ranks whose headroom has narrowed below 1.40x (hysteresis)
     * proactively grow to ~1.75x (falling back cleanly through 1.35x -> skip if headroom is tight)
     * in parallel during the same barrier, subject to strict non-trimming host+device headroom check. */
    int speculative_only = 0;
    long long alloc_foreign_ll = 0;
    if(already_fits_pref)
    {
        if(!sync_grow_any) {return 0;}
        const long long tight_thresh = foreign_needed + (foreign_needed * 2LL) / 5LL; /* 1.40x hysteresis */
        if((long long) AllocatedForeignNodes >= tight_thresh) {return 0;}
        long long spec_175 = foreign_needed + (foreign_needed * 3LL) / 4LL;           /* 1.75x target */
        if((long long) n_foreign_pref > spec_175) {spec_175 = (long long) n_foreign_pref;}
        if(spec_175 > (long long) MaxForeignNodes) {spec_175 = (long long) MaxForeignNodes;}
        long long spec_ll = 0;
        if(spec_175 > (long long) AllocatedForeignNodes + 65536LL && spec_grow_fits_checked(local_slots + spec_175, spec_175)) {
            spec_ll = spec_175;
        } else {
            long long spec_135 = foreign_needed + (foreign_needed * 7LL) / 20LL;      /* 1.35x fallback */
            if((long long) n_foreign_pref > spec_135) {spec_135 = (long long) n_foreign_pref;}
            if(spec_135 > (long long) MaxForeignNodes) {spec_135 = (long long) MaxForeignNodes;}
            if(spec_135 > (long long) AllocatedForeignNodes + 65536LL && spec_grow_fits_checked(local_slots + spec_135, spec_135)) {
                spec_ll = spec_135;
            }
        }
        if(spec_ll == 0) {return 0;}
        speculative_only = 1;
        alloc_foreign_ll = spec_ll;
    }
    else
    {
        /* Step zero can import fewer nodes before the relative opening test turns on.
         * Reserve for the next build during this grow if both host RAM and HBM fit it. */
        const bool is_first_step = All.Ti_Current == 0 && RestartFlag != 1;
        const long long req = n_foreign_req;
        const long long live = g_live_foreign_sidecar_slots;
        const long long targets[] = {req * 5 / 2, req * 7 / 4, req * 27 / 20,
                                     IMAX(req * 5 / 4, live * 5 / 4)};
        alloc_foreign_ll = req;
        for(int i = is_first_step ? 0 : 1; i < 4; i++)
        {
            if(is_first_step && i == 2) {continue;}
            const long long target = IMIN((long long) MaxForeignNodes, IMAX(targets[i], (long long) n_foreign_pref));
            if(target > req && spec_grow_fits_checked(local_slots + target, target))
            {
                alloc_foreign_ll = target;
                break;
            }
        }
    }

    struct NODE    *new_nodes    = NULL;
    struct extNODE *new_extnodes = NULL;
    int     *new_tag  = NULL;
    int     *new_type = NULL;
    MyFloat *new_zeta = NULL;
    MyFloat *new_soft = NULL;
    int n_foreign = (int) alloc_foreign_ll;
    long long new_slots = local_slots + (long long) n_foreign;
    int mirror_grown = 0;

    for(int attempt = 0; attempt < 2 && !mirror_grown; attempt++)
    {
        if(attempt == 1)
        {
            if(speculative_only || old_foreign >= n_foreign_req) {return 0;}   /* required import already fits; optional headroom skipped */
            /* Before allocating replacement arrays at the exact size, enable the required slots
             * inside the retained host buffers if they already have room (growing only the mirror). */
            const int rc_ret = try_enable_retained(n_foreign_req, 0);
            if(rc_ret > 0) {return 0;}
            if(rc_ret < 0) {break;}
            if(n_foreign == n_foreign_req) {break;}
            n_foreign = n_foreign_req;
            new_slots = local_slots + (long long) n_foreign;
        }
        const int quiet_attempt = (speculative_only || n_foreign > n_foreign_req || old_foreign >= n_foreign_req) ? 1 : 0;
        new_nodes = (struct NODE *) gpu_tree_alloc_host_built_bytes((size_t) new_slots * sizeof(struct NODE), "tree_nodes");
        if(new_nodes) {tree_copy_bytes_omp(new_nodes, Nodes_base, (size_t) keep_slots * sizeof(struct NODE));}
        new_extnodes = (struct extNODE *) gpu_tree_alloc_host_built_bytes((size_t) new_slots * sizeof(struct extNODE), "tree_extnodes");
        if(new_extnodes) {tree_copy_bytes_omp(new_extnodes, Extnodes_base, (size_t) keep_slots * sizeof(struct extNODE));}
        new_tag  = (int *)     gpu_tree_alloc_host_built_bytes((size_t) n_foreign * sizeof(int),     "tree_foreign_tag");
        new_type = (int *)     gpu_tree_alloc_host_built_bytes((size_t) n_foreign * sizeof(int),     "tree_foreign_type");
        new_zeta = (MyFloat *) gpu_tree_alloc_host_built_bytes((size_t) n_foreign * sizeof(MyFloat), "tree_foreign_zeta");
        new_soft = (MyFloat *) gpu_tree_alloc_host_built_bytes((size_t) n_foreign * sizeof(MyFloat), "tree_foreign_soft");

        if(new_nodes && new_extnodes && new_tag && new_type && new_zeta && new_soft)
        {
            AllocatedForeignNodes = n_foreign;
            mirror_grown = gpu_gravity_tree_grow_foreign((int) new_slots, (int) keep_slots, quiet_attempt);
            if(!mirror_grown) {AllocatedForeignNodes = old_foreign;}
            if(mirror_grown) {gpu_node_dirty_grow_to((int) new_slots);}
        }
        if(!mirror_grown)
        {
            void *rb[6] = {new_soft, new_zeta, new_type, new_tag, new_extnodes, new_nodes};
            new_soft = NULL; new_zeta = NULL; new_type = NULL; new_tag = NULL; new_extnodes = NULL; new_nodes = NULL;
            gpu_tree_free_bytes_batch(rb, 6);
        }
    }
    if(!mirror_grown)
    {
        if(old_foreign >= n_foreign_req) {return 0;}
        printf("force_tree_grow_foreign_storage: rank %d could not find room for %d foreign nodes. "
               "Their node arrays alone are %g MB; the foreign-leaf sidecars and this rank's slice of "
               "the GPU node mirror are on top of that, and the mirror is usually the larger of the two. "
               "The ghost import this step does not fit in node memory; feasible: fewer ranks/node, or "
               "lower resolution.\n",
               ThisTask, n_foreign_req,
               (double)((size_t) n_foreign_req * (sizeof(struct NODE) + sizeof(struct extNODE))) / (1024.0 * 1024.0));
        fflush(stdout);
        return 1;
    }
    tree_zero_foreign_sidecars_omp(new_tag, new_type, new_zeta, new_soft, (size_t) n_foreign);

    /* Everything is in hand: swap, then release what was superseded behind ONE device sync. */
    {
        void *old_bufs[6] = {Nodes_base, Extnodes_base, ForeignLeafTag, ForeignLeafType, ForeignLeafZeta, ForeignLeafSoft};
        gpu_tree_free_bytes_batch(old_bufs, 6);
    }
    Nodes_base    = new_nodes;
    Extnodes_base = new_extnodes;
    Nodes    = Nodes_base    - All.TreeNodeIndexBase;
    Extnodes = Extnodes_base - All.TreeNodeIndexBase;
    ForeignLeafTag = new_tag; ForeignLeafType = new_type;
    ForeignLeafZeta = new_zeta; ForeignLeafSoft = new_soft;

    gizmo_mem_account_add(GIZMO_MEM_TREE_NODES,
                          (long long)((new_slots - g_live_node_slots) * (long long)(sizeof(struct NODE) + sizeof(struct extNODE))
                                      + (long long)(n_foreign - g_live_foreign_sidecar_slots) * (long long)(2 * sizeof(int) + 2 * sizeof(MyFloat))));
    g_live_node_slots = new_slots;
    g_live_foreign_sidecar_slots = n_foreign;
    node_arrays_foreign_slots = n_foreign;
    return 0;
}


/*! Memory-ledger provider (diagnostic): the CAPACITY / REQUESTED byte breakdown of
 *  the tree Kokkos allocations -- local node arrays vs foreign-LET node arrays (incl.
 *  foreign-leaf sidecars) vs Father/Nextnode aux -- plus foreign capacity, since-start
 *  used high-water, and the adaptive floor.
 *  The foreign figure is the storage that EXISTS (AllocatedForeignNodes), which is what the
 *  node is actually paying and what the ledger's totals have to add up to.  It is reported
 *  beside the index ceiling MaxForeignNodes, which costs only the Nextnode ints counted in the
 *  aux term: without both, a reader cannot tell a rank with a small import from a rank whose
 *  ceiling happens to be small.  The local term is DEMAND from MaxNodes, since
 *  `tree_allocated_flag` is set at the TOP of force_treeallocate, so on a partial-allocation
 *  controlled-stop this reports the capacity that could not be met -- exactly what is wanted
 *  at a stop.  Returns zeros when no tree is allocated. Called at ledger print time (host).
 *  Byte model mirrors force_treeallocate plus force_tree_grow_foreign_storage:
 *  Nodes_base/Extnodes_base span MaxNodes + AllocatedForeignNodes + 1 (the +1 sentinel folded
 *  into local), except after a failed sidecar allocation in force_treeallocate, when the node arrays
 *  hold reserved room this does not count until the exchange's growth replaces them; DomainNodeIndex/TopNodeNodeIndex are mymalloc (Base family), excluded here. */
void gizmo_tree_mem_breakdown(double *local_mb, double *foreign_cap_mb, double *aux_mb,
                              long long *foreign_alloc_nodes, long long *foreign_used_hw_nodes,
                              long long *foreign_floor_nodes, long long *foreign_ceiling_nodes)
{
    *local_mb = *foreign_cap_mb = *aux_mb = 0.0;
    *foreign_alloc_nodes = *foreign_used_hw_nodes = *foreign_floor_nodes = *foreign_ceiling_nodes = 0;
    const double MB = 1024.0 * 1024.0;
    const long long node_pair = (long long) sizeof(struct NODE) + (long long) sizeof(struct extNODE);
    const long long sidecar   = 2LL * (long long) sizeof(int) + 2LL * (long long) sizeof(MyFloat);  /* Tag+Type+Zeta+Soft */
    if(!tree_allocated_flag) {
        if(!g_retained_tree_pool.has_retained) {return;}
        const long long total_node_slots = (long long) g_retained_tree_pool.node_slots;
        const long long foreign_slots    = (long long) g_retained_tree_pool.foreign_slots;
        const long long local_slots      = (total_node_slots > foreign_slots) ? (total_node_slots - foreign_slots) : total_node_slots;
        *local_mb       = (double)(local_slots * node_pair) / MB;
        *foreign_cap_mb = (double)(foreign_slots * (node_pair + sidecar)) / MB;
        *aux_mb         = (double)(((long long) g_retained_tree_pool.father_slots + (long long) g_retained_tree_pool.nextnode_slots) * (long long) sizeof(int)) / MB;
        *foreign_alloc_nodes   = foreign_slots;
        *foreign_used_hw_nodes = Numforeignnodes_highwater;
        *foreign_floor_nodes   = RuntimeMinLETForeignNodes;
        *foreign_ceiling_nodes = MaxForeignNodes;
        return;
    }
    const long long phys_node_slots = (g_live_node_slots > 0) ? (long long) g_live_node_slots : ((long long) MaxNodes + 1LL + (long long) AllocatedForeignNodes);
    const long long phys_foreign_sidecar = (g_live_foreign_sidecar_slots > 0) ? (long long) g_live_foreign_sidecar_slots : (long long) AllocatedForeignNodes;
    const long long local_slots = ((long long) MaxNodes + 1LL <= phys_node_slots) ? ((long long) MaxNodes + 1LL) : phys_node_slots;
    const long long foreign_node_slots = (phys_node_slots > local_slots) ? (phys_node_slots - local_slots) : 0LL;
    *local_mb = (double)(local_slots * node_pair) / MB;
    *foreign_cap_mb = (double)(foreign_node_slots * node_pair + phys_foreign_sidecar * sidecar) / MB;
    const long long phys_father = (g_live_father_slots > 0) ? (long long) g_live_father_slots : (long long) All.TreeParticleSlots;
    const long long phys_nextnode = (g_live_nextnode_slots > 0) ? (long long) g_live_nextnode_slots : ((long long) All.TreeParticleSlots + (long long) NTopnodes + (long long) MaxForeignNodes);
    *aux_mb = (double)((phys_father + phys_nextnode) * (long long) sizeof(int)) / MB;
    *foreign_alloc_nodes   = AllocatedForeignNodes;
    *foreign_used_hw_nodes = Numforeignnodes_highwater;
    *foreign_floor_nodes   = RuntimeMinLETForeignNodes;
    *foreign_ceiling_nodes = MaxForeignNodes;
}

/*! This function frees the memory allocated for the tree, i.e. it frees
 *  the space allocated by the function force_treeallocate().
 */
void force_tree_retire_for_repartition(void)
{
    source_reach_map_invalidate();   /* the map describes the tree being retired */
    mode_b_host_tree_invalidate();   /* retain host-DRAM capacity across repartition */
    if(!tree_allocated_flag) {return;}

    gpu_gravity_tree_alias_nextnode(NULL, 0);
    gpu_gravity_tree_retire();
    gpu_leaf_mirror_release();
    nlr_mode_d_packet_workspace_release();
    gx_top_leaf_map_release();
    myfree(TopNodeNodeIndex);   /* LIFO: allocated right after DomainNodeIndex */
    myfree(DomainNodeIndex);

    if(g_retained_tree_pool.has_retained) {release_retained_pool_contents(&g_retained_tree_pool);}
    g_retained_tree_pool.nodes_base     = Nodes_base;    Nodes_base     = NULL; Nodes    = NULL;
    g_retained_tree_pool.extnodes_base  = Extnodes_base; Extnodes_base  = NULL; Extnodes = NULL;
    g_retained_tree_pool.node_slots     = g_live_node_slots;
    g_retained_tree_pool.nextnode       = Nextnode;      Nextnode       = NULL;
    g_retained_tree_pool.nextnode_slots = g_live_nextnode_slots;
    g_retained_tree_pool.father         = Father;        Father         = NULL;
    g_retained_tree_pool.father_slots   = g_live_father_slots;
    g_retained_tree_pool.foreign_tag    = ForeignLeafTag;  ForeignLeafTag  = NULL;
    g_retained_tree_pool.foreign_type   = ForeignLeafType; ForeignLeafType = NULL;
    g_retained_tree_pool.foreign_zeta   = ForeignLeafZeta; ForeignLeafZeta = NULL;
    g_retained_tree_pool.foreign_soft   = ForeignLeafSoft; ForeignLeafSoft = NULL;
    g_retained_tree_pool.foreign_slots  = g_live_foreign_sidecar_slots;
    g_retained_tree_pool.has_retained   = 1;

    g_live_node_slots = 0;
    g_live_nextnode_slots = 0;
    g_live_father_slots = 0;
    g_live_foreign_sidecar_slots = 0;
    AllocatedForeignNodes = 0;
    node_arrays_foreign_slots = 0;
    tree_allocated_flag = 0;
    g_force_global_topology_valid = 0;
    gizmo_mem_account_set(GIZMO_MEM_TREE_NODES, retained_pool_bytes(&g_retained_tree_pool));
}

void force_treefree(void)
{
    source_reach_map_invalidate();   /* the map describes the tree being freed */
    host_walk_shadow_invalidate();
    mode_b_host_tree_free();         /* release host-DRAM Mode-B mirror on full tree teardown */
    force_toptree_skel_cache_release();
    if(tree_allocated_flag)
    {
        /* SharedSpace (UVM) frees for GPU-addressable tree
         * storage.  Order is reverse-of-alloc (LIFO discipline preserved for
         * the residual mymalloc'd DomainNodeIndex). */
        if(Father)        {gpu_father_free(Father); Father = NULL;}
        gpu_gravity_tree_alias_nextnode(NULL, 0);  /* clear SoA alias before free */
        /* Freeing the tree invalidates every GPU representation derived from it: the
         * node mirror the device walk reads, the drift and moment-refresh state keyed
         * to that mirror, and the records saying the node geometry is current. Nothing
         * may still claim currency for nodes that are going away, so both records are
         * retired here rather than left for the next build's generation bump to mask;
         * release() reaches them through free_arrays_, and the explicit call keeps that
         * guarantee at this site even if the release path is restructured. */
        gpu_gravity_tree_invalidate_currency();
        gpu_gravity_tree_release();
        gpu_leaf_mirror_release();   /* the device leaf mirror lives and dies with the tree */
        nlr_mode_d_packet_workspace_release();   /* so does the packet walk's workspace (its top-level order is this tree's) */
        gx_top_leaf_map_release();               /* and Mode D's top-leaf map */
        {
            void *free_all[7] = {Nextnode, Extnodes_base, Nodes_base, ForeignLeafTag, ForeignLeafType, ForeignLeafZeta, ForeignLeafSoft};
            Nextnode = NULL; Extnodes_base = NULL; Nodes_base = NULL;
            ForeignLeafTag = NULL; ForeignLeafType = NULL; ForeignLeafZeta = NULL; ForeignLeafSoft = NULL;
            gpu_tree_free_bytes_batch(free_all, 7);
        }
        myfree(TopNodeNodeIndex);   /* LIFO: allocated right after DomainNodeIndex, so freed right before it */
        myfree(DomainNodeIndex);
        gizmo_mem_account_set(GIZMO_MEM_TREE_NODES, 0);   /* whole-family teardown */
        g_live_node_slots = 0;
        g_live_nextnode_slots = 0;
        g_live_father_slots = 0;
        g_live_foreign_sidecar_slots = 0;
        AllocatedForeignNodes = 0;   /* the foreign storage went with the arrays above */
        node_arrays_foreign_slots = 0;
        tree_allocated_flag = 0;
        /* Father[] went with the tree, so there is no attachment record left to consult. */
        g_force_global_topology_valid = 0;
    }
    if(g_retained_tree_pool.has_retained) {force_tree_release_retained();}
}





/*! This function dumps some of the basic particle data to a file. In case
 *  the tree construction fails, it is called just before the run
 *  terminates with an error message. Examination of the generated file may
 *  then give clues to what caused the problem.
 */
void dump_particles(void)
{
    FILE *fd;
    char buffer[DEFAULT_PATH_BUFFERSIZE_TOUSE];
    int i;
    
    snprintf(buffer, DEFAULT_PATH_BUFFERSIZE_TOUSE, "particles%d.dat", ThisTask);
    fd = fopen(buffer, "w");
    my_fwrite(&NumPart, 1, sizeof(int), fd);
    for(i = 0; i < NumPart; i++)
        my_fwrite(&P[i].Pos[0], 3, sizeof(MyFloat), fd);
    for(i = 0; i < NumPart; i++)
        my_fwrite(&P[i].Vel[0], 3, sizeof(MyFloat), fd);
    for(i = 0; i < NumPart; i++)
        my_fwrite(&P[i].ID, 1, sizeof(int), fd);
    fclose(fd);
}



#ifdef BOX_PERIODIC

/*! This function initializes tables with the correction force and the
 *  correction potential due to the periodic images of a point mass located
 *  at the origin. These corrections are obtained by Ewald summation. (See
 *  Hernquist, Bouchet, Suto, ApJS, 1991, 75, 231) The correction fields
 *  are used to obtain the full periodic force if periodic boundaries
 *  combined with the pure tree algorithm are used. For the TreePM
 *  algorithm, the Ewald correction is not used.
 *
 *  The correction fields are stored on disk once they are computed. If a
 *  corresponding file is found, they are loaded from disk to speed up the
 *  initialization.  The Ewald summation is done in parallel, i.e. the
 *  processors share the work to compute the tables if needed.
 */
void ewald_init(void)
{
#ifndef SELFGRAVITY_OFF
    int i, j, k, beg, len, size, n, task, count;
    double x[3], force[3];
    char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];
    FILE *fd;
    
    if(ThisTask == 0) {printf("Initializing Ewald correction...\n");}
    
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "ewald_spc_table_%d_dbl.dat", EN);
    if((fd = fopen(buf, "r")))
    {
        my_fread(&fcorrx[0][0][0], sizeof(MyFloat), (EN + 1) * (EN + 1) * (EN + 1), fd);
        my_fread(&fcorry[0][0][0], sizeof(MyFloat), (EN + 1) * (EN + 1) * (EN + 1), fd);
        my_fread(&fcorrz[0][0][0], sizeof(MyFloat), (EN + 1) * (EN + 1) * (EN + 1), fd);
        my_fread(&potcorr[0][0][0], sizeof(MyFloat), (EN + 1) * (EN + 1) * (EN + 1), fd);
        fclose(fd);
    }
    else
    {
        if(ThisTask == 0) {printf("\nNo Ewald tables in file `%s' found.\nRecomputing them...\n", buf);}
        
        /* ok, let's recompute things. Actually, we do that in parallel. */
        
        size = (EN + 1) * (EN + 1) * (EN + 1) / NTask;
        beg = ThisTask * size;
        len = size;
        if(ThisTask == (NTask - 1))
            len = (EN + 1) * (EN + 1) * (EN + 1) - beg;
        for(i = 0, count = 0; i <= EN; i++)
            for(j = 0; j <= EN; j++)
                for(k = 0; k <= EN; k++)
                {
                    n = (i * (EN + 1) + j) * (EN + 1) + k;
                    if(n >= beg && n < (beg + len))
                    {
                        if((count % (len / 20)) == 0) {PRINT_STATUS("%4.1f percent done", count / (len / 100.0));}
                        x[0] = 0.5 * ((double) i) / EN;
                        x[1] = 0.5 * ((double) j) / EN;
                        x[2] = 0.5 * ((double) k) / EN;
                        ewald_force(i, j, k, x, force);
                        fcorrx[i][j][k] = force[0];
                        fcorry[i][j][k] = force[1];
                        fcorrz[i][j][k] = force[2];
                        if(i + j + k == 0)
                            potcorr[i][j][k] = 2.8372975;
                        else
                            potcorr[i][j][k] = ewald_psi(x);
                        count++;
                    }
                }
        
        for(task = 0; task < NTask; task++)
        {
            beg = task * size;
            len = size;
            if(task == (NTask - 1))
                len = (EN + 1) * (EN + 1) * (EN + 1) - beg;
            MPI_Bcast(&fcorrx[0][0][beg], len * sizeof(MyFloat), MPI_BYTE, task, MPI_COMM_WORLD);
            MPI_Bcast(&fcorry[0][0][beg], len * sizeof(MyFloat), MPI_BYTE, task, MPI_COMM_WORLD);
            MPI_Bcast(&fcorrz[0][0][beg], len * sizeof(MyFloat), MPI_BYTE, task, MPI_COMM_WORLD);
            MPI_Bcast(&potcorr[0][0][beg], len * sizeof(MyFloat), MPI_BYTE, task, MPI_COMM_WORLD);
        }
        
        if(ThisTask == 0)
        {
            printf("\nwriting Ewald tables to file `%s'\n", buf);
            if((fd = fopen(buf, "w")))
            {
                my_fwrite(&fcorrx[0][0][0], sizeof(MyFloat), (EN + 1) * (EN + 1) * (EN + 1), fd);
                my_fwrite(&fcorry[0][0][0], sizeof(MyFloat), (EN + 1) * (EN + 1) * (EN + 1), fd);
                my_fwrite(&fcorrz[0][0][0], sizeof(MyFloat), (EN + 1) * (EN + 1) * (EN + 1), fd);
                my_fwrite(&potcorr[0][0][0], sizeof(MyFloat), (EN + 1) * (EN + 1) * (EN + 1), fd);
                fclose(fd);
            }
        }
    }
    
    fac_intp = 2 * EN / All.BoxSize;
    for(i = 0; i <= EN; i++)
        for(j = 0; j <= EN; j++)
            for(k = 0; k <= EN; k++)
            {
                potcorr[i][j][k] /= All.BoxSize;
                fcorrx[i][j][k] /= All.BoxSize * All.BoxSize;
                fcorry[i][j][k] /= All.BoxSize * All.BoxSize;
                fcorrz[i][j][k] /= All.BoxSize * All.BoxSize;
            }
    
    if(ThisTask == 0) {printf(" ..initialization of periodic boundaries finished.\n");}
#endif // #ifndef SELFGRAVITY_OFF
}


/*! This function looks up the correction potential due to the infinite
 *  number of periodic particle/node images. We here use tri-linear
 *  interpolation to get it from the precomputed table, which contains
 *  one octant around the target particle at the origin. The other
 *  octants are obtained from it by exploiting symmetry properties.
 */
double ewald_pot_corr(double dx, double dy, double dz)
{
    /* trilinear interp of the potential octant table via the shared SSOT helper (gravtree_ewald.h) */
    grav_ewald_interp_weights w = grav_ewald_interp_setup(dx, dy, dz, fac_intp);
    return grav_ewald_interp_apply(&potcorr[0][0][0], w);
}



/*! This function computes the potential correction term by means of Ewald
 *  summation.
 */
double ewald_psi(double x[3])
{
    double alpha, psi;
    double r, sum1, sum2, hdotx;
    double dx[3];
    int i, n[3], h[3], h2;
    
    alpha = 2.0;
    for(n[0] = -4, sum1 = 0; n[0] <= 4; n[0]++)
        for(n[1] = -4; n[1] <= 4; n[1]++)
            for(n[2] = -4; n[2] <= 4; n[2]++)
            {
                for(i = 0; i < 3; i++)
                    dx[i] = x[i] - n[i];
                r = sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
                sum1 += erfc(alpha * r) / r;
            }
    
    for(h[0] = -4, sum2 = 0; h[0] <= 4; h[0]++)
        for(h[1] = -4; h[1] <= 4; h[1]++)
            for(h[2] = -4; h[2] <= 4; h[2]++)
            {
                hdotx = x[0] * h[0] + x[1] * h[1] + x[2] * h[2];
                h2 = h[0] * h[0] + h[1] * h[1] + h[2] * h[2];
                if(h2 > 0)
                    sum2 += 1 / (M_PI * h2) * exp(-M_PI * M_PI * h2 / (alpha * alpha)) * cos(2 * M_PI * hdotx);
            }
    
    r = sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    psi = M_PI / (alpha * alpha) - sum1 - sum2 + 1 / r;
    return psi;
}


/*! This function computes the force correction term (difference between full
 *  force of infinite lattice and nearest image) by Ewald summation.
 */
void ewald_force(int iii, int jjj, int kkk, double x[3], double force[3])
{
    double alpha, r2;
    double r, val, hdotx, dx[3];
    int i, h[3], n[3], h2;
    
    alpha = 2.0;
    for(i = 0; i < 3; i++)
        force[i] = 0;
    if(iii == 0 && jjj == 0 && kkk == 0)
        return;
    r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    for(i = 0; i < 3; i++)
        force[i] += x[i] / (r2 * sqrt(r2));
    for(n[0] = -4; n[0] <= 4; n[0]++)
        for(n[1] = -4; n[1] <= 4; n[1]++)
            for(n[2] = -4; n[2] <= 4; n[2]++)
            {
                for(i = 0; i < 3; i++)
                    dx[i] = x[i] - n[i];
                r = sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
                val = erfc(alpha * r) + 2 * alpha * r / sqrt(M_PI) * exp(-alpha * alpha * r * r);
                for(i = 0; i < 3; i++)
                    force[i] -= dx[i] / (r * r * r) * val;
            }
    
    for(h[0] = -4; h[0] <= 4; h[0]++)
        for(h[1] = -4; h[1] <= 4; h[1]++)
            for(h[2] = -4; h[2] <= 4; h[2]++)
            {
                hdotx = x[0] * h[0] + x[1] * h[1] + x[2] * h[2];
                h2 = h[0] * h[0] + h[1] * h[1] + h[2] * h[2];
                if(h2 > 0)
                {
                    val = 2.0 / ((double) h2) * exp(-M_PI * M_PI * h2 / (alpha * alpha)) * sin(2 * M_PI * hdotx);
                    for(i = 0; i < 3; i++)
                        force[i] -= h[i] * val;
                }
            }
}
#endif // #ifdef BOX_PERIODIC //


/*! Refresh tree node moments without rebuilding the tree structure. Uses bottom-up accumulation
 *  via Father[] pointers instead of u.suns[] (which are destroyed after the initial tree build
 *  since they share a union with u.d). Nodes are processed from high to low index, which gives
 *  bottom-up order since children are always allocated with higher indices than parents.
 *  Use this when particle properties (mass, type, luminosity) have changed but particles haven't
 *  moved, e.g. after star formation or sink SN events. */
void force_refresh_node_moments(void)
{
    int i, k, no;
    mode_b_host_tree_invalidate(false);   /* node moments change independently of the particle rows */
    PRINT_STATUS("Refreshing tree node moments (presently allocated=%g MB)", AllocatedBytes / (1024.0 * 1024.0));

    /* GPU moment-refresh kernel computes local-tree node
     * moments + writes back to AoS. After this returns, Nodes[] /
     * Extnodes[] are in the same state CPU steps 1-4 below would
     * produce, so the CPU pseudo-particle path can run unchanged. */
    {
        /* Reset Ti_current/Flag/Ti_lastkicked/dp/dp_dm/dp_stellarlum
         * fields that the GPU kernel does not own. These mirror the
         * non-moment lines in CPU step 1 (forcetree.cc:3837..3848).
         *
         * A node that is behind the current time is drifted to it FIRST, by the one
         * routine that owns the lazy node drift: its length widens for the interval
         * since it was last drifted, its pending kick is applied.  Stamping it current
         * without that would erase the only record of that interval, and every later
         * widening would start from a length that no longer encloses the particles that
         * moved in it.  A build is preceded by a full drift, so there this is a no-op;
         * a refresh runs mid-step, where inactive particles and their nodes are behind. */
        for(no = All.TreeNodeIndexBase; no < All.TreeNodeIndexBase + Numnodestree; no++) {
            if(Nodes[no].Ti_current != All.Ti_Current) {force_drift_node(no, All.Ti_Current);}
            Nodes[no].Ti_current = All.Ti_Current;
            Extnodes[no].dp = {};
            Extnodes[no].Ti_lastkicked = All.Ti_Current;
            Extnodes[no].Flag = GlobFlag;
#ifdef RT_SEPARATELY_TRACK_LUMPOS
            Extnodes[no].rt_source_lum_dp = {};
#endif
#ifdef DM_SCALARFIELD_SCREENING
            Extnodes[no].dp_dm = {};
#endif
#ifdef SINK_NODE_MOTION_TRACKED
            Extnodes[no].sink_dp = {};   /* sink_pos/sink_vel are set fresh by the moment pass */
#endif
        }
        /* Rank-local GPU refresh steps: on failure set a soft bad-stop, skip
         * remaining local tree/device work, and fall through force_exchange_pseudodata
         * so every rank reaches its collective stop poll cleanly. */
        if(!gizmo_controlled_stop_local_reason() && gpu_moment_refresh(-1) != 0) {endrun(90000086);}
        /* Mode B: re-seed per-type bands; gpu_moment_refresh wrote scalar
         * hmax to AoS but not per-type. Without this, hmax_per_type[] are
         * left at zero by the GPU bypass and Mode B's SYMMETRIC walker
         * over-prunes (observed as lost neighbours). */
        if(!gizmo_controlled_stop_local_reason()) {force_refresh_hmax_per_type(Numnodestree);}
        int flag_failed = 0;
        if(!gizmo_controlled_stop_local_reason() && gpu_force_flag_localnodes() != 0) {endrun(90000087); flag_failed = 1;}
        int pseudo_status = force_exchange_pseudodata();
        /* skip dependent pseudo-update on an unmatched complete or a post stopped part-way (soft bad-stop set);
         * drains at gravtree:after_refresh_moments. */
        int pseudo_ok = (!pseudo_status && !flag_failed);
        if(pseudo_ok) {
            if(gpu_scatter_pseudo_to_soa() != 0)     {endrun(90000088); pseudo_ok = 0;}
            if(pseudo_ok && gpu_topnode_moment_resum() != 0) {endrun(90000089); pseudo_ok = 0;}
        }
        if(pseudo_ok) {mode_b_host_tree_build();}
        source_reach_map_build(pseudo_ok);   /* collective: members' radii and types may have changed (the lifetime margin
                                                     is the last build's, counted from now: its validity test keeps it exact) */
        PRINT_STATUS(" ..tree node moments refreshed (GPU).");
        return;
    }
}
