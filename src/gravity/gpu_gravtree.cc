/* gpu_gravtree.cc
 *
 * GPU gravity walk (mode=0 primary-tree path).  Core walk with
 * PMGRID, ADAPTIVE_GRAVSOFT_FORALL, SYMMETRIZE, EVALPOTENTIAL, plus
 * RT cluster payloads (RT_USE_GRAVTREE, GALSF_FB_FIRE_RT_LONGRANGE,
 * CHIMES_STELLAR_FLUXES, RT_USE_TREECOL_FOR_NH, GALSF_RESOLVEDISM_TREECOL_PIXELS).
 *
 * rt_get_source_luminosity() is not GPU-callable; it is pre-computed on CPU
 * for all local particles into a SharedSpace array (d_src_lum) before kernel
 * launch.  Node stellar luminosities come from the SoA extension.
 * rt_kappa() is KOKKOS_INLINE_FUNCTION and runs on device for RT_LEBRON
 * fac_stellum initialisation.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <vector>
#include <algorithm>
#include <type_traits>
#ifdef _OPENMP
#include <omp.h>
#endif

#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
/* This TU alone exposes the device-callable gravtree source-payload helpers
 * (rt_get_source_luminosity / sink_lum_bol_core / cr_get_source_injection_rate and
 * their stellar-evolution/cosmology leaves), so the source payload can be evaluated
 * on-device at each local particle-open. The compile-time capability predicate
 * GRAVTREE_SOURCE_LAZY_SUPPORTED gates body visibility; the runtime eager/lazy choice
 * is a separate active-count threshold. Must precede the source-helper header includes. */
#ifdef GRAVTREE_SOURCE_LAZY_SUPPORTED
#define GRAVTREE_SOURCE_DEVICE_TU
#endif
#include "../system/gpu_particles_arena.h"
#include "../core/timestep_functions.h"   /* Hermite source eligibility + prediction, shared verbatim with the host walk */
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"   /* the backend's lane count, which decides how lanes spread over targets */
#include "../mesh/device_packet_walk.h"               /* the packet traversal mechanics this walk shares with the neighbour walk */
#include "gpu_gravity_tree.h"
#include "gpu_topology_finalize.h"
#ifndef GPU_TREE_STORAGE_PLACEMENT
#define GPU_TREE_STORAGE_PLACEMENT 0
#endif
#include "../mesh/gpu_neighbor_list.h"            /* the particle touched set's epoch lifecycle (host side) */
#include "gpu_gravtree.h"
#include "forcetree.h"
#include "gravity_box_distance.h"   /* shared CPU/GPU gravity box-distance SSOT */
#include "gravtree_opening.h"       /* shared CPU/GPU primary-walk acceptance-geometry predicate (SSOT) */
#include "let_data.h"             /* LET_LEAF_TAG_* + grav_classify_node (import topology vocabulary) */

#include "../mesh/kernel.h"
#include "gravtree_force_kernel.h"  /* shared CPU/GPU accepted-source contribution physics (SSOT) */
#include "gravtree_ewald.h"         /* shared CPU/GPU Ewald image-correction trilinear interp (SSOT) */
#include "gravtree_moment_kernel.h" /* the node-motion arithmetic the drift runs, for predicting a node on read */
#include "pm_highres_region.h"      /* pmforce_is_particle_high_res SSOT (device-callable) */
#include "gravtree_treecol_pixels.h"
/* gravtree_moment_sources.h (the SSOT source-input fill helper) is included further
 * below, AFTER the device-callable source cores, so that in this DEVICE_TU the helper
 * binds its RT/sink/CR calls to the inline device bodies rather than the proto.h host
 * decls. See the source-core include block after the walk-data struct definitions. */


/* Single gate for the Ewald periodic-image POTENTIAL correction added in the
 * primary walk (item #11): pure-tree periodic gravity with potentials requested.
 * Mirrors the CPU gate at forcetree.cc:2299.  Defined once so the four-flag
 * condition lives in one place and is referenced (not re-spelled) at the
 * table-acquire site, the host helper, and the walk body. */
#if defined(EVALPOTENTIAL) && defined(BOX_PERIODIC) && !defined(GRAVITY_NOT_PERIODIC) && !defined(PMGRID)
#define GIZMO_GPU_EWALD_POT_CORRECTION
#endif

/* Globals that live at file-scope in gravtree.cc without a header declaration. */
extern int Ewald_iter;
extern double Costtotal;

#ifdef PMGRID
/* Short-range tables live as file-scope (non-static) globals in forcetree.cc.
 * Table length owned by gravtree_force_kernel.h (shared with the CPU walk). */
#define GIZMO_GPU_GRAVTREE_NTAB GRAVTREE_SHORTRANGE_NTAB
extern float shortrange_table[GIZMO_GPU_GRAVTREE_NTAB];
extern float shortrange_table_potential[GIZMO_GPU_GRAVTREE_NTAB];
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
extern float shortrange_table_tidal[GIZMO_GPU_GRAVTREE_NTAB];
#endif
#endif

/* GPU-callable accessor for the cached force-softening kernel radius. Always available
 * (Pp[p].ForceSoftening is populated for every build by compute_all_force_softening()), so the
 * walk can load a leaf's secondary softening unconditionally -- mirrors the CPU
 * ForceSoftening_KernelRadius(). The actual computation lives in
 * compute_force_softening_kernel_radius(p) in forcetree.cc; new softening physics goes there
 * and is picked up here with no GPU-side change. Pp[p].ForceSoftening is the single source of truth. */
static KOKKOS_INLINE_FUNCTION
double gpu_force_softening_kernel_radius(const struct particle_data *Pp, int p)
{
    return Pp[p].ForceSoftening;
}

/* AGS_zeta field is gated (particle_data.h:331) on
 * ADAPTIVE_GRAVSOFT_FORGAS || AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE
 * (the latter auto-defines under FORALL/CBE_INTEGRATOR/DM_FUZZY/SIDM).
 * The accessor must match the field gate — NOT include GALSF_MERGER_STARCLUSTER_PARTICLES
 * alone, which doesn't enable AGS_zeta. */
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || defined(AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE)
static KOKKOS_INLINE_FUNCTION
double gpu_get_ags_zeta(const struct particle_data *Pp, int p)
{
    return Pp[p].AGS_zeta;
}
#endif

/* Permanent invariant guard (always enforced).  A tree-node multipole must never stand in
 * for a particle leaf where any enabled leaf interaction (AGS softening/zeta, ...) distinguishes
 * them.  In the one-shot LET that risk is a foreign TERMINAL node the shared opening predicate wanted
 * to OPEN but cannot descend (nextnode<0): if it is a tagged real single-particle leaf it is routed
 * through particle-leaf secondary semantics below (legal); otherwise it is an unopenable aggregate
 * that would be silently downgraded to a multipole, which is ILLEGAL until an owner-continuation path
 * exists.  The host hard-surfaces (controlled stop) when g_inv_fterm_aggregate>0 after the walk. */
/* Device-written (Kokkos::atomic_add inside the walk) + host-read (report/reset/controlled-stop).
 * On a GPU compiler the storage MUST be device-addressable, so use the same `__managed__` idiom as
 * gpu_device_error_sentinel.h; on the Mac OpenMP build (no GPU compiler) a plain host static suffices
 * (the Kokkos lambda runs on host threads).  Plain `static long long` here built on Mac but failed the
 * Vista nvcc compile (#20096-D: address of a host variable in device code). */
#define GPU_GRAV_SHORTFALL_CAP 512
#if defined(GIZMO_GPU_COMPILER)
static __managed__ long long g_inv_fterm_aggregate = 0;   /* predicate-OPEN foreign terminal, NOT a leaf -> illegal */
static __managed__ long long g_unship_aggregate = 0;      /* ... of which the sender could never have shipped */
static __managed__ int g_shortfall_nodes[GPU_GRAV_SHORTFALL_CAP];
static __managed__ int g_shortfall_count = 0;
#else
static long long g_inv_fterm_aggregate = 0;
static long long g_unship_aggregate = 0;
static int g_shortfall_nodes[GPU_GRAV_SHORTFALL_CAP];
static int g_shortfall_count = 0;
#endif

static KOKKOS_INLINE_FUNCTION void gpu_grav_record_shortfall_node(int no)
{
    if(no < 0) {return;}
    unsigned int slot = ((unsigned int) no * 2654435761u) & (GPU_GRAV_SHORTFALL_CAP - 1);
    for(int probe = 0; probe < GPU_GRAV_SHORTFALL_CAP; probe++) {
        const int cur = Kokkos::atomic_load(&g_shortfall_nodes[slot]);
        if(cur == no) {return;}
        if(cur == -1) {
            const int prev = Kokkos::atomic_compare_exchange(&g_shortfall_nodes[slot], -1, no);
            if(prev == -1) {Kokkos::atomic_inc(&g_shortfall_count); return;}
            if(prev == no) {return;}
        }
        slot = (slot + 1u) & (GPU_GRAV_SHORTFALL_CAP - 1);
    }
    Kokkos::atomic_store(&g_shortfall_count, GPU_GRAV_SHORTFALL_CAP + 1);
}

static void gpu_grav_reset_shortfall_nodes(void)
{
    g_inv_fterm_aggregate = 0;
    g_unship_aggregate = 0;
    g_shortfall_count = 0;
    for(int s = 0; s < GPU_GRAV_SHORTFALL_CAP; s++) {g_shortfall_nodes[s] = -1;}
}

static void gpu_grav_flush_shortfall_nodes(void)
{
    gravity_note_incomplete_import_count(g_inv_fterm_aggregate);
    gravity_note_unshippable_import(g_unship_aggregate);
    if(g_shortfall_count > 0) {
        int compacted[GPU_GRAV_SHORTFALL_CAP];
        int n_rec = 0;
        for(int s = 0; s < GPU_GRAV_SHORTFALL_CAP; s++) {
            const int v = g_shortfall_nodes[s];
            if(v >= 0) {compacted[n_rec++] = v;}
        }
        gravity_note_incomplete_import_nodes(compacted, n_rec, (g_shortfall_count > GPU_GRAV_SHORTFALL_CAP) ? 1 : 0);
    }
}

/* The device replicas of weight_function_for_weighted_motion_smoothing and
 * ags_gravity_kernel_shared_BITFLAG were collapsed into gravtree_force_kernel.h
 * (grav_weight_function_for_weighted_motion_smoothing / gravtree_ags_kernel_shared_bitflag),
 * shared verbatim with the CPU walk. */

/* RT payload data passed to the GPU walk kernel.
 * src_lum[p * N_RT_FREQ_BINS + kf] = per-particle luminosity precomputed on
 * CPU via rt_get_source_luminosity().  Only populated when RT_USE_GRAVTREE is
 * active.  Sized for [NumPart * N_RT_FREQ_BINS] in SharedSpace. */
#ifdef RT_USE_GRAVTREE
#include "../radiation/rt_functions.h"
struct gpu_rt_walk_data_t {
    MyFloat *src_lum;             /* [NumPart * N_RT_FREQ_BINS] */
#ifdef CHIMES_STELLAR_FLUXES
    double  *src_lum_G0;          /* [NumPart * CHIMES_LOCAL_UV_NBINS] */
    double  *src_lum_ion;         /* [NumPart * CHIMES_LOCAL_UV_NBINS] */
#endif
};
#elif defined(RT_USE_TREECOL_FOR_NH)
#include "../eos/eos_functions.h"
#endif

/* Sink radiation payload.  Pre-computed on CPU before the kernel
 * launches because sink_lum_bol() (and, under SINGLE_STAR_SINK_DYNAMICS,
 * calculate_individual_stellar_luminosity()) are not GPU-callable.
 * bh_lum[p]   = sink_lum_bol(P[p].Sink_Mdot, P[p].Sink_Mass, p) when P[p]
 *               is a valid type-5 sink with Mdot>0, else 0.
 * bh_angle[p] = P[p].Sink_Specific_AngMom (if SINK_FOLLOW_ACCRETED_ANGMOM)
 *               or P[p].GradRho otherwise.  Used for angle-weighted
 *               luminosity at particle leafs.  Node-level sink_lum /
 *               sink_lum_grad already live in the SoA. */
/* COSMIC_RAY_SUBGRID_LEBRON payload.  cr_get_source_injection_rate
 * is not GPU-callable so per-particle injection is precomputed on host.
 * t_max_cr = DMIN(1., evaluate_time_since_t_initial_in_Gyr(All.TimeBegin))/
 * UNIT_TIME_IN_GYR, passed as scalar (independent of target). */
#ifdef COSMIC_RAY_SUBGRID_LEBRON
struct gpu_cr_walk_data_t {
    MyFloat *cr_inject;       /* [NumPart] */
    double   t_max_cr;        /* scalar, in code time units */
};
#endif

#ifdef SINK_PHOTONMOMENTUM
struct gpu_sink_walk_data_t {
    MyFloat       *bh_lum;    /* [NumPart] */
    Vec3<MyFloat> *bh_angle;  /* [NumPart] */
};

/* The device replica of sink_fb_angleweight was collapsed into gravtree_force_kernel.h
 * (grav_sink_fb_angleweight, component args), shared verbatim with the host function. */
#endif /* SINK_PHOTONMOMENTUM */

/* ---- Device-callable source cores for the lazy per-open source evaluation ----
 * This TU opens GRAVTREE_SOURCE_DEVICE_TU, so gravtree_moment_sources.h's fill helper is
 * KOKKOS_INLINE here and its RT/sink/CR calls must see the inline device bodies. Pull the
 * enabled families' *_functions.h cores in FIRST (rt_functions.h is already included above
 * under RT_USE_GRAVTREE and transitively carries the stellar-evolution/cosmology + sink
 * leaves; sink/CR are added here for the non-RT source configs). Host/default TUs compile
 * the helper as static-inline against the proto.h host wrappers and skip this block. */
#if defined(GRAVTREE_SOURCE_DEVICE_TU)
#ifdef SINK_PHOTONMOMENTUM
#include "../sinks/sink_functions.h"                       /* sink_lum_bol_core */
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
#include "../eos/cosmic_ray_fluid/cosmic_ray_functions.h"  /* cr_get_source_injection_rate */
#endif
#endif
#include "gravtree_moment_sources.h" /* SSOT per-particle source-input fill helper (static-inline host / KOKKOS_INLINE device) */

/* Ewald periodic-image POTENTIAL correction for the primary walk.  Under
 * pure-tree periodic gravity with EVALPOTENTIAL the CPU walk (forcetree.cc)
 * adds mass*ewald_pot_corr(dr) to the potential of every accepted interaction;
 * the GPU primary walk previously added only the short-range potential and left
 * the periodic-image term out (the seeded g_d_potcorr table was never read).
 * This POD carries the device mirror of that table + its interpolation scale
 * into the primary walk.  It is passed UNCONDITIONALLY (one struct, optional
 * fields gated once here) rather than as a stacked-#ifdef parameter; the walk
 * reads it only inside the matching compile gate.  In a healthy run 'active' is
 * always 1: an acquire failure hard-stops the primary walk (the build requires
 * the correction).  'active' is 0 only as a NULL-guard for the graceful drain
 * that follows that endrun. */
struct gpu_ewald_pot_data_t {
    const MyFloat *potcorr;   /* flat [(EN+1)^3] Ewald potential-correction table, or NULL */
    double         fac_intp;  /* table interpolation scale (= g_ewald_fac_intp) */
    int            active;    /* 1 iff potcorr is a valid acquired table */
};

/* Hermite pass state for the device walk. HermiteOnlyFlag and TimeBinActive[] are host
 * globals, so the walk cannot read them; the host snapshots them into a few words and
 * passes them by value (the prediction reads the walk's own drift/kick table view).
 * No device allocation and no per-particle array -- this is the few-body regime, where a
 * pass over the particles would cost more than the walk it serves. */
#ifdef HERMITE_INTEGRATION
struct gpu_hermite_walk_data_t {
    struct HermiteWalkState   state;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    const struct hermite_ghost_entry *ghost;   /* owner-side Hermite source table, NULL outside a multi-rank Hermite pass */
    int n_ghost;
    const MyIDType *foreign_leaf_id;           /* ForeignLeafID (SharedSpace), indexed by foreign slot */
#endif
};
#endif

/* A source the walk found standing AHEAD of the walk time.  No drift produces that state, so it is
 * not a case to route around: the walk reads the source as stored, counts it and keeps the first
 * offender, and the host stops the run once the kernel has finished. */
struct gpu_grav_time_fault_t {
    int n_particles, n_nodes;   /* sources found ahead, counted at every read */
    int claimed;                /* the first reader to raise this writes the offender below */
    int first_no;
    integertime first_ti;
};

static KOKKOS_INLINE_FUNCTION void
gpu_grav_note_source_ahead(struct gpu_grav_time_fault_t *fault, int is_node, int no, integertime ti_source)
{
    Kokkos::atomic_add(is_node ? &fault->n_nodes : &fault->n_particles, 1);
    if(Kokkos::atomic_fetch_add(&fault->claimed, 1) == 0) {fault->first_no = no; fault->first_ti = ti_source;}
}

/* Host, once the walk's kernels have finished: a source found ahead of the walk time means this pass
 * read a state no drift produces, so its forces are not valid.  Report the first offender and stop. */
static void gpu_grav_report_time_fault(const char *walk, const struct gpu_grav_time_fault_t *fault, integertime ti, int errorcode)
{
    if(fault->n_particles == 0 && fault->n_nodes == 0) {return;}
    printf("%s: task %d: %d particle and %d node reads found a source AHEAD of the walk time %lld (first: index %d at %lld); no drift produces that state\n",
           walk, ThisTask, fault->n_particles, fault->n_nodes, (long long) ti, fault->first_no, (long long) fault->first_ti);
    fflush(stdout);
    endrun(errorcode);
}

/* This translation unit's SharedSpace mirror of the drift/gravkick tables, allocated on first
 * use and reused.  Every device walk here reads it, to predict a source to the walk time and for
 * the Hermite source prediction.  One storage, because a device symbol cannot be shared across
 * translation units without relocatable device code and a second copy of the same 16 KB table
 * would have to be kept in step with this one.  Stays NULL on a non-cosmological run: the refresh returns an
 * elapsed-time view that reads no table at all. */
static double *tu_drift_kick_table_dev = NULL;
static char   *tu_grav_walk_scratch_buf = NULL;
static size_t  tu_grav_walk_scratch_cap = 0;

/* Pre-filtered ascending ActiveParticleList positions for the host walk when
 * gpu_gravtree_walk_primary() routes candidates to the host loop. Owned here
 * and cleared on every walk entry and in gpu_gravtree_tables_release(). */
static std::vector<int> g_grav_host_cand_pos;

extern "C" int gpu_gravtree_host_candidates(const int **pos_out)
{
    if(pos_out) {*pos_out = g_grav_host_cand_pos.empty() ? NULL : g_grav_host_cand_pos.data();}
    return (int) g_grav_host_cand_pos.size();
}

/* Per-particle last-walk interaction count predictor (GravityHostWalkMaxWork).
 * Epoch-stamped uint64_t entries (upper 32 bits = epoch, lower 32 bits = count)
 * avoid O(NumPart) zeroing on domain/rearrange/peano invalidations. Timebin means
 * survive invalidations as fallback estimates for newly moved particles. */
static std::vector<uint64_t> g_last_grav_ninter;
static uint32_t              g_last_grav_ninter_epoch = 1u;
static long long             g_last_mean_ia_by_bin[TIMEBINS] = {0};
static long long             g_last_max_known_mean_ia = 0;

static inline bool gravity_last_ninter_is_enabled(void)
{
    return (gizmo_gpu_default_space_is_host() == 0) &&
           (All.GravityHostWalkMaxWork > 0) &&
           (gizmo_gpu_offload_min_count(GPU_OFFLOAD_GRAVITY_WALK) > 0);
}

extern "C" void gravity_last_ninter_invalidate(void)
{
    g_last_grav_ninter_epoch++;
    if(g_last_grav_ninter_epoch == 0u) {
        std::fill(g_last_grav_ninter.begin(), g_last_grav_ninter.end(), 0ULL);
        g_last_grav_ninter_epoch = 1u;
    }
}

extern "C" void gravity_last_ninter_free(void)
{
    std::vector<uint64_t>().swap(g_last_grav_ninter);
    g_last_grav_ninter_epoch = 1u;
    for(int tb = 0; tb < TIMEBINS; tb++) {g_last_mean_ia_by_bin[tb] = 0;}
    g_last_max_known_mean_ia = 0;
}

extern "C" void gravity_last_ninter_prepare(int nslots)
{
    if(!gravity_last_ninter_is_enabled() || nslots <= 0) {
        if(g_last_grav_ninter.capacity() > 0) {gravity_last_ninter_free();}
        return;
    }
    const size_t need = (size_t) nslots;
    if(need > g_last_grav_ninter.size()) {
        try {
            if(need > g_last_grav_ninter.capacity()) {
                g_last_grav_ninter.reserve(need + need / 8u + 1024u);
            }
            g_last_grav_ninter.resize(need, 0ULL);
        } catch(const std::bad_alloc &) {
            gravity_last_ninter_free();
        }
    }
}

extern "C" void gravity_last_ninter_record(int target, int n_interactions)
{
    if((unsigned) target < g_last_grav_ninter.size()) {
        const uint32_t val = (n_interactions > 0) ? (uint32_t) n_interactions : 0u;
        g_last_grav_ninter[(size_t) target] = ((uint64_t) g_last_grav_ninter_epoch << 32) | (uint64_t) val;
    }
}

extern "C" unsigned int gravity_last_ninter_get(int target)
{
    if((unsigned) target >= g_last_grav_ninter.size()) {return 0u;}
    const uint64_t packed = g_last_grav_ninter[(size_t) target];
    return ((uint32_t) (packed >> 32) == g_last_grav_ninter_epoch) ? (unsigned int) (packed & 0xffffffffULL) : 0u;
}

extern "C" void gravity_last_ninter_note_active_means(const int *active_list, int n_active, const float *grav_work_start,
                                                       double *gravwork_delta_sum_out)
{
    if(gravwork_delta_sum_out) {*gravwork_delta_sum_out = 0.0;}
    if(!active_list || !grav_work_start || n_active <= 0) {return;}
    long long bin_sum[TIMEBINS] = {0};
    long long bin_cnt[TIMEBINS] = {0};
    bool reduced_on_gpu = false;
    if(gizmo_particle_storage_is_device_resident()
       && gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_active))
    {
        const size_t idx_b = (size_t) n_active * sizeof(int);
        const size_t wrk_b = (size_t) n_active * sizeof(float);
        const size_t red_b = (size_t) (2 * TIMEBINS) * sizeof(unsigned long long);
        if(gizmo_device_has_room(idx_b + wrk_b + red_b + sizeof(double) + 64u, 0.5)) {
            int *d_idx = (int *) gizmo_gpu_alloc_device(idx_b, "grav_means_idx");
            float *d_wrk = d_idx ? (float *) gizmo_gpu_alloc_device(wrk_b, "grav_means_wrk") : nullptr;
            unsigned long long *d_red = d_wrk ? (unsigned long long *) gizmo_gpu_alloc_device(red_b, "grav_means_red") : nullptr;
            double *d_sum = d_red ? (double *) gizmo_gpu_alloc_device(sizeof(double), "grav_means_sum") : nullptr;
            if(d_sum) {
                const Kokkos::DefaultExecutionSpace exec;
                unsigned long long h_red[2 * TIMEBINS] = {0};
                try {
                    GIZMO_GPU_ENSURE_ALL_FRESH();
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_idx, (size_t) n_active),
                                      Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(active_list, (size_t) n_active));
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<float*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_wrk, (size_t) n_active),
                                      Kokkos::View<const float*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(grav_work_start, (size_t) n_active));
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<unsigned long long*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_red, (size_t) (2 * TIMEBINS)),
                                      0ULL);
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<double, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_sum), 0.0);
                    double h_sum = 0.0;
                    const struct particle_data *kp = P;
                    const int team_sz = gizmo_gpu_default_space_is_host() ? 1 : 256;
                    const int n_teams = (n_active > 65536) ? 256 : ((n_active + 255) / 256);
                    using TeamPol = Kokkos::TeamPolicy<Kokkos::DefaultExecutionSpace>;
                    using ScratchView = Kokkos::View<unsigned long long*,
                        Kokkos::DefaultExecutionSpace::scratch_memory_space,
                        Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
                    using SumScratchView = Kokkos::View<double*,
                        Kokkos::DefaultExecutionSpace::scratch_memory_space,
                        Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
                    const size_t shmem_b = ScratchView::shmem_size(2 * TIMEBINS) + SumScratchView::shmem_size(1);
                    TeamPol pol(exec, n_teams, team_sz);
                    pol.set_scratch_size(0, Kokkos::PerTeam(shmem_b));
                    Kokkos::parallel_for("gpu_grav_note_active_means", pol,
                                         KOKKOS_LAMBDA(const TeamPol::member_type &team) {
                        ScratchView s_red(team.team_scratch(0), 2 * TIMEBINS);
                        SumScratchView s_sum(team.team_scratch(0), 1);
                        Kokkos::parallel_for(Kokkos::TeamThreadRange(team, 2 * TIMEBINS),
                                             [&](const int k) { s_red(k) = 0ULL; });
                        Kokkos::single(Kokkos::PerTeam(team), [&]() {s_sum(0) = 0.0;});
                        team.team_barrier();
                        const int tid = team.league_rank();
                        const int ntm = team.league_size();
                        const int lo = (int) (((long long) tid * (long long) n_active) / (long long) ntm);
                        const int hi = (int) (((long long) (tid + 1) * (long long) n_active) / (long long) ntm);
                        Kokkos::parallel_for(Kokkos::TeamThreadRange(team, lo, hi),
                                             [&](const int ii) {
                            const int i = d_idx[ii];
                            const double dw = (double) kp[i].GravWork - (double) d_wrk[ii];
                            Kokkos::atomic_add(&s_sum(0), dw);
                            if(dw > 0.0) {
                                const int tb = (int) kp[i].TimeBin;
                                if(tb >= 0 && tb < TIMEBINS) {
                                    Kokkos::atomic_add(&s_red(tb), (unsigned long long) (dw + 0.5));
                                    Kokkos::atomic_add(&s_red(TIMEBINS + tb), 1ULL);
                                }
                            }
                        });
                        team.team_barrier();
                        Kokkos::parallel_for(Kokkos::TeamThreadRange(team, 2 * TIMEBINS),
                                             [&](const int k) {
                            const unsigned long long v = s_red(k);
                            if(v) {Kokkos::atomic_add(&d_red[k], v);}
                        });
                        team.team_barrier();
                        Kokkos::single(Kokkos::PerTeam(team), [&]() {Kokkos::atomic_add(d_sum, s_sum(0));});
                    });
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<unsigned long long*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_red, (size_t) (2 * TIMEBINS)),
                                      Kokkos::View<const unsigned long long*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_red, (size_t) (2 * TIMEBINS)));
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<double, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(&h_sum),
                                      Kokkos::View<const double, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_sum));
                    exec.fence("gpu_grav_note_active_means");
                    if(!gizmo_gpu_check_last_error("gpu_grav_note_active_means", n_active, 0)) {
                        for(int tb = 0; tb < TIMEBINS; tb++) {
                            bin_sum[tb] = (long long) h_red[tb];
                            bin_cnt[tb] = (long long) h_red[TIMEBINS + tb];
                        }
                        reduced_on_gpu = true;
                        if(gravwork_delta_sum_out) {*gravwork_delta_sum_out = h_sum;}
                    }
                } catch(const std::exception &) {
                    try {exec.fence("gpu_grav_note_active_means_err");} catch(...) {}
                }
            }
            if(d_red) {gizmo_gpu_free_device(d_red);}
            if(d_sum) {gizmo_gpu_free_device(d_sum);}
            if(d_wrk) {gizmo_gpu_free_device(d_wrk);}
            if(d_idx) {gizmo_gpu_free_device(d_idx);}
        }
    }
    if(!reduced_on_gpu)
    {
#ifdef _OPENMP
    if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_active)) {
#pragma omp parallel
        {
            long long local_sum[TIMEBINS] = {0};
            long long local_cnt[TIMEBINS] = {0};
            double local_work = 0.0;
#pragma omp for schedule(static)
            /* Note: P[i].GravWork is a float accumulator, so incremental dw loses LSB
             * resolution once GravWork >= 2^24; acceptable here since this feeds routing only. */
            for(int ii = 0; ii < n_active; ii++) {
                const int i = active_list[ii];
                const double dw = (double) P[i].GravWork - (double) grav_work_start[ii];
                local_work += dw;
                if(dw > 0.0) {
                    const int tb = P[i].TimeBin;
                    if(tb >= 0 && tb < TIMEBINS) {
                        local_sum[tb] += (long long) (dw + 0.5);
                        local_cnt[tb] += 1;
                    }
                }
            }
#pragma omp critical(grav_last_ninter_bin_means)
            {
                for(int tb = 0; tb < TIMEBINS; tb++) {
                    bin_sum[tb] += local_sum[tb];
                    bin_cnt[tb] += local_cnt[tb];
                }
                if(gravwork_delta_sum_out) {*gravwork_delta_sum_out += local_work;}
            }
        }
    } else
#endif
    {
        for(int ii = 0; ii < n_active; ii++) {
            const int i = active_list[ii];
            const double dw = (double) P[i].GravWork - (double) grav_work_start[ii];
            if(gravwork_delta_sum_out) {*gravwork_delta_sum_out += dw;}
            if(dw > 0.0) {
                const int tb = P[i].TimeBin;
                if(tb >= 0 && tb < TIMEBINS) {
                    bin_sum[tb] += (long long) (dw + 0.5);
                    bin_cnt[tb] += 1;
                }
            }
        }
    }
    }
    if(!gravity_last_ninter_is_enabled()) {return;}
    long long max_mean = 0;
    for(int tb = 0; tb < TIMEBINS; tb++) {
        if(bin_cnt[tb] > 0) {
            const long long mean_tb = (bin_sum[tb] + bin_cnt[tb] - 1) / bin_cnt[tb];
            g_last_mean_ia_by_bin[tb] = (mean_tb > 0) ? mean_tb : 1;
        }
        if(g_last_mean_ia_by_bin[tb] > max_mean) {max_mean = g_last_mean_ia_by_bin[tb];}
    }
    g_last_max_known_mean_ia = max_mean;
}

static long long gravity_walk_estimate_work(const int *idx, int n_active, unsigned int *max_known_out)
{
    unsigned int max_known = 0u;
    long long est_total = 0;
    if(!gravity_last_ninter_is_enabled() || !idx || n_active <= 0) {
        if(max_known_out) {*max_known_out = 0u;}
        return 0;
    }
    for(int a = 0; a < n_active; a++) {
        const int i = idx[a];
        const unsigned int known = gravity_last_ninter_get(i);
        if(known > 0u) {
            if(known > max_known) {max_known = known;}
            est_total += (long long) known;
        } else {
            const int tb = P[i].TimeBin;
            const long long imp = (tb >= 0 && tb < TIMEBINS && g_last_mean_ia_by_bin[tb] > 0)
                                      ? g_last_mean_ia_by_bin[tb]
                                      : g_last_max_known_mean_ia;
            est_total += imp;
        }
    }
    if(max_known_out) {*max_known_out = max_known;}
    return est_total;
}

static int g_grav_active_ranks_on_gpu = 0;
static int g_grav_local_heavy_on_gpu  = 0;
static int g_grav_solo_comm_checked   = 0;
static int g_grav_solo_comm_enabled   = 0;

extern "C" void gpu_gravtree_reset_solo_comm_cache(void)
{
    g_grav_solo_comm_checked = 0;
    g_grav_solo_comm_enabled = 0;
}

/* Collective on GizmoGpuComm (every rank enters gpu_gravtree_walk_primary when Ewald_iter==0):
 * count sibling ranks sharing this physical GPU that actually demand GPU offload on this step
 * (either above GravityHostWalkBelowActive, or >= 256 candidates with estimated gravity work
 * >= 256 * GravityHostWalkMaxWork or single-element straggler >= 1024 * GravityHostWalkMaxWork).
 * Light sibling ranks that will run on host CPU in milliseconds do not cancel solo_gpu_step for
 * an overloaded galactic-core straggler sharing the GPU.
 * On first call, check collectively (MPI_LAND) whether every rank on this GPU is coherent and
 * device-resident; system-memory and discrete-GPU ranks then pay zero per-step collective cost. */
static void gpu_gravtree_sync_active_ranks_on_gpu(const int *idx, int num_active_cands)
{
    int active_on_gpu = 0;
    int local_heavy = 0;
    if(GizmoGpuComm != MPI_COMM_NULL && GizmoRanksPerGpu > 1) {
        if(!g_grav_solo_comm_checked) {
            int local_ok = (gizmo_gpu_memory_is_host_coherent() && gizmo_particle_storage_is_device_resident()) ? 1 : 0;
            int all_ok = 0;
            MPI_Allreduce(&local_ok, &all_ok, 1, MPI_INT, MPI_LAND, GizmoGpuComm);
            g_grav_solo_comm_enabled = all_ok;
            g_grav_solo_comm_checked = 1;
        }
        if(g_grav_solo_comm_enabled) {
            int local_will_gpu = 0;
            if(num_active_cands > 0) {
                if(!gravity_walk_route_to_host(num_active_cands)) {
                    local_will_gpu = 1;
                } else if(idx != nullptr && gravity_last_ninter_is_enabled()) {
                    const long long per_part_cap = (long long) All.GravityHostWalkMaxWork;
                    unsigned int max_known = 0u;
                    const long long est_total = gravity_walk_estimate_work(idx, num_active_cands, &max_known);
                    if((long long) max_known >= per_part_cap * 1024LL
                       || (num_active_cands >= 64 && est_total >= per_part_cap * 1800LL)
                       || (num_active_cands >= 256 && est_total >= per_part_cap * 256LL)) {
                        local_will_gpu = 1;
                    }
                }
            }
            local_heavy = (local_will_gpu && num_active_cands >= 256) ? 1 : 0;
            MPI_Allreduce(&local_will_gpu, &active_on_gpu, 1, MPI_INT, MPI_SUM, GizmoGpuComm);
        }
    }
    g_grav_active_ranks_on_gpu = active_on_gpu;
    g_grav_local_heavy_on_gpu  = local_heavy;
}

extern "C" int gravity_walk_should_override_host_to_gpu(const int *idx, int n_active)
{
    if(!gravity_last_ninter_is_enabled() || !idx || n_active <= 0) {return 0;}
    const long long per_part_cap = (long long) All.GravityHostWalkMaxWork;
    if(gizmo_gpu_memory_is_host_coherent()) {
        /* On coherent CPU+GPU machines (Grace-Hopper/Blackwell), tiny-N cooperative GPU
         * walks (< 64 actives) pay full-tree device node-drift + low-occupancy walk overhead
         * and run much slower than host OpenMP threads; keep MIN_ACTIVE=64 and high single_cap
         * for both system-memory and HBM modes. A lone heavy rank sharing a GPU uses a
         * lower rank work cap once it has at least 256 candidates (while light sibling ranks
         * keep min_active=64). With several heavy ranks sharing a GPU, use 768x (~12.6M
         * interactions/rank) at n_active >= 8192 (full GPU occupancy): small/mid-N bins
         * (< 8192 actives/rank, e.g. firebig 3^8..3^10) stay on host OpenMP at 1800x without
         * GPU oversubscription, while heavy aged-tree bins with >= 8192 actives/rank
         * (e.g. fire2ics 3^12, firebig 3^11..3^12) offload cleanly to GPU. */
        const long long rpg = (GizmoRanksPerGpu > 1) ? (long long) GizmoRanksPerGpu : 1LL;
        const bool dev_res = (gizmo_particle_storage_is_device_resident() != 0);
        const bool solo_gpu_step = (rpg > 1LL && dev_res &&
                                    g_grav_active_ranks_on_gpu == 1 && g_grav_local_heavy_on_gpu != 0);
        long long rank_mult;
        int min_active = 64;
        if(rpg == 1LL) {
            rank_mult = dev_res ? 256LL : 1800LL;
        } else if(solo_gpu_step) {
            rank_mult = 256LL;
            min_active = 256;
        } else {
            rank_mult = (n_active >= 8192) ? 768LL : 1800LL;
        }
        static constexpr long long GRAV_HOST_WALK_SINGLE_MULT = 1024LL;
        const long long rank_work_cap = per_part_cap * rank_mult;
        const long long single_cap    = per_part_cap * GRAV_HOST_WALK_SINGLE_MULT;
        unsigned int max_known = 0u;
        const long long est_total = gravity_walk_estimate_work(idx, n_active, &max_known);
        return ((long long) max_known >= single_cap ||
                (n_active >= min_active && est_total >= rank_work_cap)) ? 1 : 0;
    }
    /* Discrete-GPU rank-local work cap: 576 * GravityHostWalkMaxWork (~9.4M interactions at
     * default 16384), plus 4x recorded single-element straggler override. */
    static constexpr long long GRAV_HOST_WALK_RANK_WORK_MULT = 576LL;
    static constexpr long long GRAV_HOST_WALK_SINGLE_MULT    = 4LL;
    const long long rank_work_cap = per_part_cap * GRAV_HOST_WALK_RANK_WORK_MULT;
    const long long single_cap    = per_part_cap * GRAV_HOST_WALK_SINGLE_MULT;
    unsigned int max_known = 0u;
    const long long est_total = gravity_walk_estimate_work(idx, n_active, &max_known);
    return ((long long) max_known >= single_cap || est_total >= rank_work_cap) ? 1 : 0;
}

/* Compact device-HBM pre-drifted leaf cache for gpu_grav_evaluate_leaf().
 * Built only on GPU backends for large or heavy walks (num_active >= 4096 &&
 * (num_active * 64 >= NumPart || estimated_work >= 16 * NumPart)) so small-N
 * low-work steps stay strictly O(N_active). Populated via the SSOT
 * gpu_grav_particle_source_at() and gpu_force_softening_kernel_radius() helpers
 * in double precision for 0-ULP parity. */
#if !defined(ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION) && !defined(SPECIAL_POINT_MOTION) && !defined(SPECIAL_POINT_WEIGHTED_MOTION) && !defined(HERMITE_INTEGRATION) && !defined(DM_SCALARFIELD_SCREENING) && !defined(GRAVITY_SPHERICAL_SYMMETRY)
#define GIZMO_GPU_GRAV_LEAF_PACK_ENABLED 1
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE) || defined(SINK_CALC_DISTANCES) || defined(STELLAR_DILATION_LOCAL_FRAME)
#define GIZMO_GPU_GRAV_LEAF_PACK_WITH_VEL 1
struct alignas(32) gpu_grav_leaf_pack_t {
    double pos[3];
    double mass;
    double h_p;
    double zeta_sec;
    double vel[3];
    double max_feedback_vel;
    int    type;
    int    _pad0;
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    double dustmass;
#else
    double _pad1;
#endif
};
static_assert(sizeof(gpu_grav_leaf_pack_t) == 96, "gpu_grav_leaf_pack_t with velocity must span 96 bytes");
#else
struct alignas(64) gpu_grav_leaf_pack_t {
    double pos[3];
    double mass;
    double h_p;
    double zeta_sec;
    int    type;
    int    _pad0;
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    double dustmass;
#else
    double _pad1;
#endif
};
static_assert(sizeof(gpu_grav_leaf_pack_t) == 64, "gpu_grav_leaf_pack_t must span one 64-byte cache line");
#endif

static gpu_grav_leaf_pack_t *g_grav_leaf_pack = NULL;
static int                   g_grav_leaf_pack_cap = 0;
static int                   g_grav_leaf_pack_in_use = 0;

static void grav_leaf_pack_release_unfenced(void)
{
    if(g_grav_leaf_pack) {
        gizmo_gpu_free_device_unfenced(g_grav_leaf_pack);
        g_grav_leaf_pack = NULL;
    }
    g_grav_leaf_pack_cap = 0;
}

static gpu_grav_leaf_pack_t *grav_leaf_pack_acquire(int npart)
{
    if(npart <= 0) {return NULL;}
    if(g_grav_leaf_pack && npart <= g_grav_leaf_pack_cap) {return g_grav_leaf_pack;}
    Kokkos::fence("grav_leaf_pack_realloc");
    grav_leaf_pack_release_unfenced();
    const size_t bytes_exact = (size_t) npart * sizeof(gpu_grav_leaf_pack_t);
    int cap = npart + (npart >> 3) + 1024;
    if(cap < npart) {cap = npart;}
    size_t bytes_cap = (size_t) cap * sizeof(gpu_grav_leaf_pack_t);
    if(gizmo_device_has_room(bytes_cap, 0.75)) {
        g_grav_leaf_pack = (gpu_grav_leaf_pack_t *) gizmo_gpu_alloc_device(bytes_cap, "grav_leaf_pack");
        if(g_grav_leaf_pack) {g_grav_leaf_pack_cap = cap; return g_grav_leaf_pack;}
    }
    if(cap > npart && gizmo_device_has_room(bytes_exact, 0.75)) {
        g_grav_leaf_pack = (gpu_grav_leaf_pack_t *) gizmo_gpu_alloc_device(bytes_exact, "grav_leaf_pack");
        if(g_grav_leaf_pack) {g_grav_leaf_pack_cap = npart; return g_grav_leaf_pack;}
    }
    g_grav_leaf_pack_cap = 0;
    return NULL;
}
#endif

#if defined(GRAVTREE_SOURCE_DEVICE_TU) && (defined(RT_USE_GRAVTREE) || defined(SINK_PHOTONMOMENTUM) || defined(COSMIC_RAY_SUBGRID_LEBRON))
/* Persistent device-HBM source payload arrays (RT/sink/CR) for eager GPU walks.
 * Eliminates per-step SharedSpace alloc/free + host memset + NVLink-C2C reads inside
 * the gravity walk. Trimmed under device memory pressure and released at shutdown. */
static int            g_grav_src_cap    = 0;
static int            g_grav_src_in_use = 0;
#ifdef RT_USE_GRAVTREE
static MyFloat       *g_grav_src_lum     = NULL;
#ifdef CHIMES_STELLAR_FLUXES
static double        *g_grav_src_lum_G0  = NULL;
static double        *g_grav_src_lum_ion = NULL;
#endif
#endif
#ifdef SINK_PHOTONMOMENTUM
static MyFloat       *g_grav_bh_lum   = NULL;
static Vec3<MyFloat> *g_grav_bh_angle = NULL;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
static MyFloat       *g_grav_cr_inject = NULL;
#endif

static void grav_src_dev_release_unfenced(void)
{
#ifdef RT_USE_GRAVTREE
#ifdef CHIMES_STELLAR_FLUXES
    if(g_grav_src_lum_ion) {gizmo_gpu_free_device_unfenced(g_grav_src_lum_ion); g_grav_src_lum_ion = NULL;}
    if(g_grav_src_lum_G0)  {gizmo_gpu_free_device_unfenced(g_grav_src_lum_G0);  g_grav_src_lum_G0  = NULL;}
#endif
    if(g_grav_src_lum) {gizmo_gpu_free_device_unfenced(g_grav_src_lum); g_grav_src_lum = NULL;}
#endif
#ifdef SINK_PHOTONMOMENTUM
    if(g_grav_bh_angle) {gizmo_gpu_free_device_unfenced(g_grav_bh_angle); g_grav_bh_angle = NULL;}
    if(g_grav_bh_lum)   {gizmo_gpu_free_device_unfenced(g_grav_bh_lum);   g_grav_bh_lum   = NULL;}
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    if(g_grav_cr_inject) {gizmo_gpu_free_device_unfenced(g_grav_cr_inject); g_grav_cr_inject = NULL;}
#endif
    g_grav_src_cap = 0;
}

static bool grav_src_dev_has_bufs(void)
{
    return (g_grav_src_cap > 0);
}

static bool grav_src_dev_acquire(int npart)
{
    if(npart <= 0 || gizmo_gpu_default_space_is_host() != 0) {return false;}
    if(npart <= g_grav_src_cap && grav_src_dev_has_bufs()) {return true;}
    Kokkos::fence("grav_src_dev_realloc");
    grav_src_dev_release_unfenced();
    size_t per_part_bytes = 0;
#ifdef RT_USE_GRAVTREE
    per_part_bytes += (size_t) N_RT_FREQ_BINS * sizeof(MyFloat);
#ifdef CHIMES_STELLAR_FLUXES
    per_part_bytes += 2u * (size_t) CHIMES_LOCAL_UV_NBINS * sizeof(double);
#endif
#endif
#ifdef SINK_PHOTONMOMENTUM
    per_part_bytes += sizeof(MyFloat) + sizeof(Vec3<MyFloat>);
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    per_part_bytes += sizeof(MyFloat);
#endif
    int cap = npart + (npart >> 3) + 1024;
    if(cap < npart) {cap = npart;}
    if(!gizmo_device_has_room((size_t) cap * per_part_bytes, 0.75)) {
        cap = npart;
        if(!gizmo_device_has_room((size_t) cap * per_part_bytes, 0.75)) {return false;}
    }
    bool ok = true;
#ifdef RT_USE_GRAVTREE
    if(ok) {
        g_grav_src_lum = (MyFloat *) gizmo_gpu_alloc_device((size_t) cap * N_RT_FREQ_BINS * sizeof(MyFloat), "grav_src_lum");
        if(!g_grav_src_lum) {ok = false;}
    }
#ifdef CHIMES_STELLAR_FLUXES
    if(ok) {
        g_grav_src_lum_G0  = (double *) gizmo_gpu_alloc_device((size_t) cap * CHIMES_LOCAL_UV_NBINS * sizeof(double), "grav_src_lum_G0");
        g_grav_src_lum_ion = (double *) gizmo_gpu_alloc_device((size_t) cap * CHIMES_LOCAL_UV_NBINS * sizeof(double), "grav_src_lum_ion");
        if(!g_grav_src_lum_G0 || !g_grav_src_lum_ion) {ok = false;}
    }
#endif
#endif
#ifdef SINK_PHOTONMOMENTUM
    if(ok) {
        g_grav_bh_lum   = (MyFloat *)       gizmo_gpu_alloc_device((size_t) cap * sizeof(MyFloat), "grav_bh_lum");
        g_grav_bh_angle = (Vec3<MyFloat> *) gizmo_gpu_alloc_device((size_t) cap * sizeof(Vec3<MyFloat>), "grav_bh_angle");
        if(!g_grav_bh_lum || !g_grav_bh_angle) {ok = false;}
    }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    if(ok) {
        g_grav_cr_inject = (MyFloat *) gizmo_gpu_alloc_device((size_t) cap * sizeof(MyFloat), "grav_cr_inject");
        if(!g_grav_cr_inject) {ok = false;}
    }
#endif
    if(!ok) {
        grav_src_dev_release_unfenced();
        return false;
    }
    g_grav_src_cap = cap;
    return true;
}
#endif

static char  *tu_grav_replay_slab_buf = NULL;
static size_t tu_grav_replay_slab_cap = 0;
static int    tu_grav_replay_slab_in_use = 0;
static constexpr size_t GRAV_REPLAY_SLAB_RETAIN_CAP = 32ULL * 1024ULL * 1024ULL;

static char *gpu_grav_replay_slab_acquire(size_t bytes, bool &from_pool_out)
{
    from_pool_out = false;
    if(bytes == 0) {bytes = 64;}
    if(!tu_grav_replay_slab_in_use && bytes <= GRAV_REPLAY_SLAB_RETAIN_CAP) {
        if(tu_grav_replay_slab_buf && tu_grav_replay_slab_cap >= bytes) {
            tu_grav_replay_slab_in_use = 1;
            from_pool_out = true;
            return tu_grav_replay_slab_buf;
        }
        size_t want = bytes + (bytes >> 2);
        if(want > GRAV_REPLAY_SLAB_RETAIN_CAP) {want = bytes;}
        if(tu_grav_replay_slab_buf) {
            Kokkos::fence("grav_replay_slab_grow");
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(tu_grav_replay_slab_buf);
            tu_grav_replay_slab_buf = NULL;
            tu_grav_replay_slab_cap = 0;
        }
        char *fresh = (char *) gizmo_gpu_alloc_shared(want, "grav_pkt_replay_slab");
        if(!fresh && want != bytes) {
            want = bytes;
            fresh = (char *) gizmo_gpu_alloc_shared(want, "grav_pkt_replay_slab");
        }
        if(fresh) {
            tu_grav_replay_slab_buf = fresh;
            tu_grav_replay_slab_cap = want;
            tu_grav_replay_slab_in_use = 1;
            from_pool_out = true;
            return fresh;
        }
    }
    return (char *) gizmo_gpu_alloc_shared(bytes, "grav_pkt_replay_slab");
}

static void gpu_grav_replay_slab_release(char *slab, bool from_pool)
{
    if(!slab) {return;}
    if(from_pool) {
        tu_grav_replay_slab_in_use = 0;
    } else {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(slab);
    }
}

extern "C" int gpu_gravtree_hbm_trim_if_idle(void)
{
    int trimmed = 0;
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_ENABLED
    if(g_grav_leaf_pack_in_use == 0 && g_grav_leaf_pack != NULL) {
        Kokkos::fence("grav_leaf_pack_trim");
        grav_leaf_pack_release_unfenced();
        trimmed = 1;
    }
#endif
#if defined(GRAVTREE_SOURCE_DEVICE_TU) && (defined(RT_USE_GRAVTREE) || defined(SINK_PHOTONMOMENTUM) || defined(COSMIC_RAY_SUBGRID_LEBRON))
    if(g_grav_src_in_use == 0 && grav_src_dev_has_bufs()) {
        if(!trimmed) {Kokkos::fence("grav_src_dev_trim");}
        grav_src_dev_release_unfenced();
        trimmed = 1;
    }
#endif
    if(tu_grav_replay_slab_in_use == 0 && tu_grav_replay_slab_buf != NULL) {
        if(!trimmed) {Kokkos::fence("grav_replay_slab_trim");}
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(tu_grav_replay_slab_buf);
        tu_grav_replay_slab_buf = NULL;
        tu_grav_replay_slab_cap = 0;
        trimmed = 1;
    }
    return trimmed;
}

static char *gpu_grav_walk_scratch_acquire(size_t bytes)
{
    if(bytes == 0) {bytes = 64;}
    if(tu_grav_walk_scratch_buf && tu_grav_walk_scratch_cap >= bytes) {
        return tu_grav_walk_scratch_buf;
    }
    char *old_buf = tu_grav_walk_scratch_buf;
    if(old_buf) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(old_buf);
        tu_grav_walk_scratch_buf = NULL;
        tu_grav_walk_scratch_cap = 0;
    }
    size_t want = bytes;
    if(bytes < (size_t) (64ULL * 1024ULL * 1024ULL)) {
        size_t padded = bytes + (bytes >> 2);
        if(padded > want) {want = padded;}
    }
    char *fresh = (char *) gizmo_gpu_alloc_shared(want, "gravity_walk");
    if(!fresh && want != bytes) {
        want = bytes;
        fresh = (char *) gizmo_gpu_alloc_shared(want, "gravity_walk");
    }
    if(fresh) {
        tu_grav_walk_scratch_buf = fresh;
        tu_grav_walk_scratch_cap = want;
    }
    return fresh;
}

extern "C" void gpu_gravtree_tables_release(void)
{
    std::vector<int>().swap(g_grav_host_cand_pos);
    gravity_last_ninter_free();
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_ENABLED
    if(g_grav_leaf_pack) {
        Kokkos::fence("grav_leaf_pack_release");
        grav_leaf_pack_release_unfenced();
    }
#endif
#if defined(GRAVTREE_SOURCE_DEVICE_TU) && (defined(RT_USE_GRAVTREE) || defined(SINK_PHOTONMOMENTUM) || defined(COSMIC_RAY_SUBGRID_LEBRON))
    if(grav_src_dev_has_bufs()) {
        Kokkos::fence("grav_src_dev_release");
        grav_src_dev_release_unfenced();
    }
#endif
    if(tu_grav_replay_slab_buf) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(tu_grav_replay_slab_buf);
        tu_grav_replay_slab_buf = NULL;
        tu_grav_replay_slab_cap = 0;
        tu_grav_replay_slab_in_use = 0;
    }
    if(tu_grav_walk_scratch_buf) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(tu_grav_walk_scratch_buf);
        tu_grav_walk_scratch_buf = NULL;
        tu_grav_walk_scratch_cap = 0;
    }
    if(tu_drift_kick_table_dev) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(tu_drift_kick_table_dev);
        tu_drift_kick_table_dev = NULL;
    }
}

/* Host: acquire the Ewald tables (idempotent) and fill the potential POD.
 * Returns 0 on success (out->active=1), nonzero if the tables are not ready
 * (out->active=0); the caller treats a nonzero return as a hard stop. */
#ifdef GIZMO_GPU_EWALD_POT_CORRECTION
static int gpu_ewald_acquire_pot_data(struct gpu_ewald_pot_data_t *out);
#endif

/* -------------------------------------------------------------------------
 * Compile-time payload gates.
 * Everything not yet ported remains #error'd so wrong-physics on those
 * configs is caught at compile time rather than producing silent incorrect
 * results.
 * ---------------------------------------------------------------------- */
/* ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION: ported.
 * - Softening lookup: handled by P[i].ForceSoftening cache (single source of truth in
 *   compute_force_softening_kernel_radius()). Sphere-box opening criterion (mirrors
 *   forcetree.cc:2122-2130) handles NEIGHBORS_MUST_BE_COMPUTED auto-defined by this flag.
 * - Tree-node previous-step tidal tensor: SoA tidal_tensorps field (gpu_pseudo_update +
 *   gpu_moment_refresh + let_pack already populate it).
 * - Walk accumulators: tidal_zeta (scalar) + per-pair acc_corr_zeta correction (folded
 *   into acc).  Mirrors forcetree.cc:2481-2526. */
/* SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM: ported via the P[i].ForceSoftening cache.
 * The type-4 mass-based softening override lives in compute_force_softening_kernel_radius()
 * (forcetree.cc:67-69) and is read on GPU as Pp[p].ForceSoftening — single source of truth. */
/* GALSF_MERGER_STARCLUSTER_PARTICLES (type-4 star cluster softening via
 * StarParticleEffectiveSize) and ADAPTIVE_GRAVSOFT_MAX_SOFT_HARD_LIMIT (type-0 softening
 * cap): both live in compute_force_softening_kernel_radius(), and the walk reads the
 * result from the same P[i].ForceSoftening cache. */
/* COMPUTE_TIDAL_TENSOR_IN_GRAVTREE + COMPUTE_JERK_IN_GRAVTREE: ported (ATFU).
 * Tidal tensor accumulation + jerk both mirror forcetree.cc:2081-2292.
 * All sub-cases are ported; see the entries below for details. */
/* COMPUTE_TIDAL_TENSOR + PMGRID: ported.  shortrange_table_tidal is mirrored
 * to SharedSpace once per run by gpu_shortrange_tables_acquire() and consumed
 * in the tidal accumulation block (mirrors forcetree.cc:2538-2549). */
/* COMPUTE_TIDAL_TENSOR_IN_GRAVTREE + ADAPTIVE_GRAVSOFT_SYMMETRIZE_FORCE_BY_AVERAGING: ported.
 * The averaging branch in the inside-softening force-kernel section now sets fac_tidal
 * and averages fac2_tidal alongside fac_accel/fac_pot (mirrors forcetree.cc:2393-2394). */
/* COMPUTE_TIDAL_TENSOR_IN_GRAVTREE + ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION: ported via
 * the same walk-side block that handles ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION above. */
/* COMPUTE_TIDAL_TENSOR_IN_GRAVTREE + GRAVITY_SPHERICAL_SYMMETRY: ported.
 * The shell-theorem fac2_tidal override at the top of the tidal accumulation
 * block handles this case alongside the standard non-spherical formula. */
/* SINK_PHOTONMOMENTUM, SINK_COMPTON_HEATING, SINK_DYNFRICTION_FROMTREE:
 * ported. */
/* SPECIAL_POINT_MOTION + SPECIAL_POINT_WEIGHTED_MOTION: ported.
 * Walk-side accumulation of nearest-special-particle vel/acc lives in the
 * SINK_CALC_DISTANCES branches (leaf-particle and node paths). The Acc_Total_PrevStep
 * field is a member of particle_data and is automatically mirrored in P_dev.
 * Tree-node sink_acc lives in the GravitySoA + populated by gpu_pseudo_update +
 * gpu_moment_refresh.  The weighted variant uses the shared
 * grav_weight_function_for_weighted_motion_smoothing() (gravtree_force_kernel.h). */
/* SINK_CALC_DISTANCES, SINGLE_STAR_SINK_DYNAMICS, SINGLE_STAR_TIMESTEPPING,
 * SINGLE_STAR_FIND_BINARIES, SINGLE_STAR_FB_TIMESTEPLIMIT, SINGLE_STAR_STARFORGE_DEFAULTS:
 * ported. */
/* COSMIC_RAY_SUBGRID_LEBRON: ported. Reads SoA cr_injection at
 * node accepts + per-particle precomputed d_cr_inject at leaf nodes (since
 * cr_get_source_injection_rate is not GPU-callable). */
/* COUNT_MASS_IN_GRAVTREE: ported. tree_mass accumulator declared at function entry,
 * accumulated once per ACCEPTED interaction in the force kernel (r2>0, mass>0;
 * mirrors forcetree.cc -- excludes the target's own leaf), written to
 * P_dev[target].TreeMass at end of walk, scattered back to P[i].TreeMass.  The
 * post-loop +=P[i].Mass in gravtree.cc adds the target's own mass to finalize. */
/* DM_SCALARFIELD_SCREENING: ported. SoA tree-node fields mass_dm + s_dm are populated by
 * gpu_pseudo_update + gpu_moment_refresh + let_pack (already wired). The walk sets per-
 * interaction d_dm and mass_dm_local in both leaf and node branches, then accumulates the
 * Yukawa-screened scalar-field force on non-gas targets after the main force kernel. */
/* GRAVITY_SPHERICAL_SYMMETRY: ported. Box-center sph_center + r_target are computed
 * once at function entry; r_source is set per-interaction (leaf and node branches)
 * to the source distance from the box center. The shell-theorem force law overrides
 * fac_accel + dr right before the acc accumulation, and fac2_tidal at the start of
 * the tidal block (mirrors forcetree.cc:2446-2449 and :2534-2536). */
/* HERMITE_INTEGRATION + NEIGHBORS_MUST_BE_COMPUTED_EXPLICITLY_IN_FORCETREE: ported.
 * NEIGHBORS_MUST_BE_COMPUTED activates the sphere-box intersection opening criterion
 * in the walk loop above (mirrors forcetree.cc:2122-2130). HERMITE_INTEGRATION
 * additionally requires COMPUTE_JERK_IN_GRAVTREE which is auto-defined and already
 * ported: GravJerk written at line ~1155 and scattered back at line ~1478,
 * read by the Hermite predictor in core/kicks.cc:212 and gravtree.cc:571. */
/* ADAPTIVE_TREEFORCE_UPDATE: pre-walk skip-flag filtering in the
 * dispatcher + jerk accumulation in the walk kernel.  Skip-flag particles
 * (needs_new_treeforce()==0) bypass the GPU walk and use the CPU post-loop
 * jerk extrapolation path at gravtree.cc:512-520 (GravAccel += GravJerk*dt). */
/* Periodic boundary handling:
 *   BOX_PERIODIC + PMGRID   → TreePM.  Long-range forces come from PM; the tree
 *                             walk is short-range-only (rcut-truncated via the
 *                             shortrange-force tables already wired in).  The
 *                             CPU never calls force_treeevaluate_ewald_correction
 *                             in this case (see gravtree.cc:734 gate).  The GPU
 *                             primary walk is therefore already correct.
 *   BOX_PERIODIC + !PMGRID  → pure-tree periodic.  Requires the second Ewald-
 *                             correction walk; the GPU port of that walk lives
 *                             in gpu_ewald_walk_primary (dispatched from
 *                             gravtree.cc after the primary walk).
 *   GRAVITY_NOT_PERIODIC    → non-periodic box, Ewald not relevant. */
/* Pure-tree periodic gravity (BOX_PERIODIC && !GRAVITY_NOT_PERIODIC && !PMGRID)
 * is supported via the GPU Ewald walk (gpu_ewald_walk_primary), dispatched
 * from gravtree.cc on the Ewald_iter==1 pass. Implementation later in this
 * file. */
/* SELFGRAVITY_OFF: gravtree.cc wraps the entire tree dispatch (including GPU
 * dispatch) in #ifndef SELFGRAVITY_OFF, so this TU is never compiled into the
 * walk when gravity is disabled.  No guard needed here. */


/* -------------------------------------------------------------------------
 * The device walk, in units.
 *
 * A walk has a per-call context (the tree and the tables, read-only), a member
 * (one target: its fixed inputs to the opening decision and the pair evaluation,
 * and everything it accumulates), and per-element steps: a member-independent
 * node prelude, a per-member decision, and a per-member evaluation of an accepted
 * element through the SoA / P_dev adapter and the shared pair seam
 * (grav_pair_evaluate_core, gravtree_force_kernel.h -- the CPU walk uses the
 * same seam). gpu_gravtree_walk_one composes them for one target, evaluating each
 * accepted element at encounter; a packet walk composes the same units for several
 * targets sharing one traversal, recording elements and evaluating later. Every
 * unit has one call site per walk so the compiler keeps a member in registers.
 * ---------------------------------------------------------------------- */

/* Per-call inputs, captured by value into the kernel. */
struct gpu_grav_walk_ctx_t {
    int treeBase, treeParticleSlots, maxNodes, maxForeignNodes;   /* pseudos start at treeBase+maxNodes+maxForeignNodes */
    struct particle_data *P_dev;
    struct gas_cell_data *CellP_dev;
    integertime ti;   /* the walk time: every source is read as it stands at this time, predicted there if it is behind */
    struct gpu_gravity_tree_soa_t tree_soa;   /* the SoA handle set, by value (a struct of pointers into SharedSpace) */
    struct extNODE *Extnodes;   /* the node arrays (shifted like Nodes), read only for the pending momenta of a kicked node */
    struct DriftKickTableView tables;   /* the drift/kick factors a prediction reads */
    struct gpu_grav_time_fault_t *time_fault;   /* sources found ahead of the walk time (see its definition) */
#ifdef GRAVITY_HYBRID_OPENING_CRIT
    int is_first_step;   /* hybrid opening: relative criterion applies only after step 0 */
#endif
    grav_pm_shortrange_t pm;   /* PM short-range config (empty when !PMGRID); a member overrides its copy under PM_PLACEHIGHRESREGION */
#ifdef RT_USE_GRAVTREE
    struct gpu_rt_walk_data_t rt_data;
#endif
#ifdef SINK_PHOTONMOMENTUM
    struct gpu_sink_walk_data_t sink_data;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    struct gpu_cr_walk_data_t cr_data;
#endif
    bool use_lazy_source;   /* evaluate the source payload on-device at each local leaf (no dense eager arrays) */
#ifdef HERMITE_INTEGRATION
    struct gpu_hermite_walk_data_t hermite;   /* Hermite pass state, by value (a few words) */
#endif
    struct gpu_ewald_pot_data_t ewald_pot;   /* periodic-image potential correction (read only under the pure-tree-periodic EVALPOTENTIAL gate) */
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_ENABLED
    const gpu_grav_leaf_pack_t *d_leaf_pack; /* optional HBM pre-drifted leaf cache (NULL on small-N / host / OOM fallback) */
    int leaf_pack_count;                     /* valid prefix length of d_leaf_pack (0 when NULL) */
#endif
};

/* One target of a walk: its inputs to the opening decision and to the pair
 * evaluation, fixed for the walk, and everything the walk accumulates for it.
 * Mirrors the CPU walk's member (forcetree.cc). */
/* What the opening decision reads about a target at every node. A packet walk keeps a
 * copy of every member's in team scratch, where every walker reads them. */
struct gpu_grav_open_inputs_t {
    Vec3<double> pos; int ptype; double soft, aold;
#ifdef PMGRID
    double rcut, rcut2;
#endif
    int alive;   /* 0 for a massless target, which takes part in nothing */
};

/* A member is split in two.  The INPUTS are fixed for the walk: what the opening decision and the
 * pair evaluation read about the target.  The SUMS are everything the walk accumulates for it.  A
 * packet team holds one copy of a member's inputs and gives each of the lanes working on that member
 * its own sums, folded together when the packet commits (where the team keeps them is the packet
 * policy's sums_in_scratch); every field of the sums is listed, with the rule that combines it, in
 * gpu_grav_member_sums_combine below. */
struct gpu_grav_member_inputs_t {
    int target;
    struct gpu_grav_open_inputs_t open;
    /* pair evaluation inputs */
    double pmass, zeta;
    grav_pair_tgt_t tgt;
#if defined(SINGLE_STAR_TIMESTEPPING) || defined(SINK_DYNFRICTION_FROMTREE) || defined(COMPUTE_JERK_IN_GRAVTREE)
    Vec3<double> vel;
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
    double sph_center[3];
#endif
#ifdef RT_USE_GRAVTREE
    int valid_gas_particle_for_rt;   /* read into a volatile local at each use: nvc++ constant-propagates a plain gate inside the walk loop */
#if defined(RT_LEBRON) && !defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
    double fac_stellum[N_RT_FREQ_BINS];
#endif
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    int cr_active_gate;
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
    double r_for_total_menclosed;
#endif
};

struct gpu_grav_member_optional_sums_t {
#ifdef COUNT_MASS_IN_GRAVTREE
    double tree_mass;
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
    double m_enc_in_rcrit;
#endif
#ifdef RT_USE_TREECOL_FOR_NH
    double treecol_angular_bins[RT_USE_TREECOL_FOR_NH];
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    double treecol_pixel_column[TREECOL_PIXELS_N];
#endif
#ifdef SINK_COMPTON_HEATING
    double incident_flux_agn;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    double SubGrid_CosmicRayEnergyDensity;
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
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
    double Rad_E_gamma[N_RT_FREQ_BINS];
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
    Vec3<double> Rad_Flux[N_RT_FREQ_BINS];
#endif
#ifdef SINK_CALC_DISTANCES
    grav_sink_prox_accum_t sink_prox;   /* nearest-sink + single-star timestep/binary accumulators (shared with the CPU walk) */
#endif
};

/* Everything the walk accumulates for one member: the core every build has, and the optional
 * groups.  The evaluation takes the three parts separately, so a walk may keep them in different
 * places (see the packet policy's sums_in_scratch). */
struct gpu_grav_member_sums_t {
    grav_pair_core_acc_t core;
    [[no_unique_address]] grav_pair_optional_acc_t pair;   /* tidal tensor / jerk / tidal-zeta, under their flags; takes no space when empty */
    gpu_grav_member_optional_sums_t optional;
};

/* Every field of the sums, with the rule that combines two partial sums of the same member into one:
 * `a` takes in `b`.  THE single list for this member: a field added to gpu_grav_member_optional_sums_t
 * is added here in the same edit, or the packet engine's fold silently drops it (the pair and
 * sink-proximity accumulators carry their own rules beside their definitions).  Every rule is a sum, a minimum, or a
 * minimum carrying the fields that describe what attained it; on equal minima `a` keeps its own.
 * target_ptype is the member's type, which the sink-proximity rules need. */
KOKKOS_INLINE_FUNCTION void gpu_grav_member_sums_combine(gpu_grav_member_sums_t &member_a, const gpu_grav_member_sums_t &member_b, int target_ptype)
{
    grav_pair_core_acc_combine(member_a.core, member_b.core);
    grav_pair_optional_acc_combine(member_a.pair, member_b.pair);
    gpu_grav_member_optional_sums_t &a = member_a.optional; const gpu_grav_member_optional_sums_t &b = member_b.optional;
#ifdef COUNT_MASS_IN_GRAVTREE
    a.tree_mass += b.tree_mass;
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
    a.m_enc_in_rcrit += b.m_enc_in_rcrit;
#endif
#ifdef RT_USE_TREECOL_FOR_NH
    for(int k = 0; k < RT_USE_TREECOL_FOR_NH; k++) {a.treecol_angular_bins[k] += b.treecol_angular_bins[k];}
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    for(int k = 0; k < TREECOL_PIXELS_N; k++) {a.treecol_pixel_column[k] += b.treecol_pixel_column[k];}
#endif
#ifdef SINK_COMPTON_HEATING
    a.incident_flux_agn += b.incident_flux_agn;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    a.SubGrid_CosmicRayEnergyDensity += b.SubGrid_CosmicRayEnergyDensity;
#endif
#ifdef CHIMES_STELLAR_FLUXES
    for(int k = 0; k < CHIMES_LOCAL_UV_NBINS; k++) {a.chimes_flux_G0[k] += b.chimes_flux_G0[k]; a.chimes_flux_ion[k] += b.chimes_flux_ion[k];}
#endif
#ifdef RT_OTVET
    for(int f = 0; f < N_RT_FREQ_BINS; f++) {for(int k = 0; k < 6; k++) {a.RT_ET[f].data[k] += b.RT_ET[f].data[k];}}
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
    a.incident_flux_uv += b.incident_flux_uv; a.incident_flux_euv += b.incident_flux_euv;
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
    for(int f = 0; f < N_RT_FREQ_BINS; f++) {a.Rad_E_gamma[f] += b.Rad_E_gamma[f];}
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
    for(int f = 0; f < N_RT_FREQ_BINS; f++) {for(int k = 0; k < 3; k++) {a.Rad_Flux[f][k] += b.Rad_Flux[f][k];}}
#endif
#ifdef SINK_CALC_DISTANCES
    grav_sink_prox_accum_combine(a.sink_prox, b.sink_prox, target_ptype);
#endif
    (void) target_ptype;
}

/* What an accepted element carries from its load to the shared evaluation, beyond
 * the pair inputs in grav_pair_src_t: the payload values the walker-local blocks
 * consume. Set on every path that reaches the evaluation. */
struct gpu_grav_src_payload_t {
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    double gasmass;
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    double dustmass;
#endif
#ifdef DM_SCALARFIELD_SCREENING
    Vec3<double> d_dm;   /* displacement to the DM mass centre (= the total CoM only for a pure-DM leaf) */
    double mass_dm_local;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    double cr_injection;
#endif
#ifdef RT_USE_GRAVTREE
    double mass_stellarlum[N_RT_FREQ_BINS];
    Vec3<double> d_stellarlum;
#ifdef CHIMES_STELLAR_FLUXES
    double chimes_mass_stellarlum_G0[CHIMES_LOCAL_UV_NBINS];
    double chimes_mass_stellarlum_ion[CHIMES_LOCAL_UV_NBINS];
#endif
#ifdef SINK_PHOTONMOMENTUM
    double mass_sinklumwt_forradfb;
#endif
#endif
};

/* Everything one target contributes to an opening decision, and nothing it contributes to a
 * pair evaluation.  `zeta` and the per-target PM override come out with the inputs because the
 * member prologue below needs them in the same breath.
 * Returns 0 for a massless target, which takes part in nothing. */
static KOKKOS_INLINE_FUNCTION int
gpu_grav_open_inputs_init(const gpu_grav_walk_ctx_t &ctx, int target,
                          gpu_grav_open_inputs_t &open, double &pmass, double &zeta,
                          grav_pm_shortrange_t &pm)
{
    struct particle_data *P_dev = ctx.P_dev;
    open.pos = P_dev[target].Pos;
    open.ptype = P_dev[target].Type;
    open.alive = 0;
    pmass = P_dev[target].Mass;
    zeta = 0.0;
    pm = ctx.pm;
    if(pmass <= 0) {return 0;}
    open.alive = 1;
    const int ptype = open.ptype;

    double soft = gpu_force_softening_kernel_radius(P_dev, target);
    /* zeta is set unconditionally (matches CPU walk); passed to the shared pair kernel,
     * consumed there only under #if AGS */
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || defined(ADAPTIVE_GRAVSOFT_FORALL)
    grav_target_select_soft_and_zeta(ptype, gpu_get_ags_zeta(P_dev, target), soft, zeta);
#endif
    open.soft = soft;
    open.aold = All.ErrTolForceAcc * P_dev[target].OldAcc;

#if defined(PMGRID) && defined(PM_PLACEHIGHRESREGION)
    /* high-res zoom particles use the finer short-range PM cutoff (mirrors forcetree.cc target
     * prologue). The dispatcher passes the coarse-mesh rcut/asmthfac; override per target here. */
    if(pmforce_is_particle_high_res(ptype, open.pos)) {
        pm.rcut = All.Rcut[1]; pm.rcut2 = pm.rcut * pm.rcut; pm.asmthfac = grav_pm_asmthfac(All.Asmth[1]);
    }
#endif
#ifdef PMGRID
    open.rcut = pm.rcut; open.rcut2 = pm.rcut2;
#endif
    return 1;
}

/* Zero one member's sums: every field starts at the identity of the rule that folds it
 * (gpu_grav_member_sums_combine), so a partial that never evaluates anything folds in as nothing. */
static KOKKOS_INLINE_FUNCTION void
gpu_grav_member_optional_sums_init(gpu_grav_member_optional_sums_t &optional)
{
#ifdef COUNT_MASS_IN_GRAVTREE
    /* Diagnostic: total mass seen by this target during the walk, summed only
     * over accepted interactions (mirrors forcetree.cc). The walk excludes the
     * target's own leaf (r2==0); the post-loop +=P[i].Mass in gravtree.cc
     * finalizes the sum. */
    optional.tree_mass = 0.0;
#endif
#ifdef SINK_COMPTON_HEATING
    optional.incident_flux_agn = 0.0;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    optional.SubGrid_CosmicRayEnergyDensity = 0.0;
#endif
#ifdef SINK_CALC_DISTANCES
    grav_sink_prox_accum_init(optional.sink_prox);
#endif
#ifdef RT_USE_TREECOL_FOR_NH
    {int kb; for(kb=0; kb<RT_USE_TREECOL_FOR_NH; kb++) {optional.treecol_angular_bins[kb]=0.0;}}
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    for(int kp = 0; kp < TREECOL_PIXELS_N; kp++) {optional.treecol_pixel_column[kp] = 0;}
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
    optional.m_enc_in_rcrit = 0.0;
#endif
#ifdef CHIMES_STELLAR_FLUXES
    {int kc; for(kc=0; kc<CHIMES_LOCAL_UV_NBINS; kc++) {optional.chimes_flux_G0[kc]=0; optional.chimes_flux_ion[kc]=0;}}
#endif
#ifdef RT_OTVET
    {int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {optional.RT_ET[kf] = {};}}
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
    optional.incident_flux_uv = 0.0; optional.incident_flux_euv = 0.0;
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
    {int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {optional.Rad_E_gamma[kf]=0.0;}}
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
    {int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {optional.Rad_Flux[kf]={};}}
#endif
}

static KOKKOS_INLINE_FUNCTION void
gpu_grav_member_sums_init(gpu_grav_member_sums_t &sums)
{
    grav_pair_core_acc_init(sums.core);
    grav_pair_optional_acc_init(sums.pair);
    gpu_grav_member_optional_sums_init(sums.optional);
}

/* Set up one target's inputs for the walk (the CPU walk's target prologue).
 * Returns 0 for a massless target, which takes part in nothing and writes zeros. */
static KOKKOS_INLINE_FUNCTION int
gpu_grav_member_inputs_init(const gpu_grav_walk_ctx_t &ctx, int target, gpu_grav_member_inputs_t &in)
{
    struct particle_data *P_dev = ctx.P_dev;
    in.target = target;
    double zeta = 0.0; grav_pm_shortrange_t pm;
    if(!gpu_grav_open_inputs_init(ctx, target, in.open, in.pmass, zeta, pm)) {return 0;}
    in.zeta = zeta;
    const int ptype = in.open.ptype; const double pmass = in.pmass;
    const double soft = in.open.soft;

    /* fed unconditionally to the shared pair kernel (consumed there only under the
     * symmetrize-by-averaging #if); matches the CPU walk's unconditional precompute. */
    const int ags_bitflag_primary = gravtree_ags_kernel_shared_bitflag(ptype);

#if defined(SINGLE_STAR_TIMESTEPPING) || defined(SINK_DYNFRICTION_FROMTREE) || defined(COMPUTE_JERK_IN_GRAVTREE)
    in.vel = P_dev[target].Vel;
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
    /* Shell-theorem gravity: forces from any source at r_source > r_target
     * vanish; forces from r_source < r_target use a 1/r^3 enclosed-mass formula
     * pointed toward the box center. Mirrors forcetree.cc. */
    in.sph_center[0] = 0.0; in.sph_center[1] = 0.0; in.sph_center[2] = 0.0;
#ifdef BOX_PERIODIC
    in.sph_center[0] = 0.5 * boxSize_X;
    in.sph_center[1] = 0.5 * boxSize_Y;
    in.sph_center[2] = 0.5 * boxSize_Z;
#endif
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    /* per-target CR gate (the host precompute leaves t_max_cr=0 unless All.Time>All.TimeBegin,
     * mirroring the CPU walk's gate) */
    in.cr_active_gate = (ctx.cr_data.t_max_cr > 0) ? 1 : 0;
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
    in.r_for_total_menclosed = grav_target_menc_radius(soft); /* baseline Rcrit_min applied in the helper */
#endif
#ifdef RT_USE_GRAVTREE
    /* valid-gas RT gate via the shared helper */
    in.valid_gas_particle_for_rt = grav_target_valid_gas_for_rt(ptype, soft, pmass);
#ifdef HYDRO_MULTIFLUID_DM
    if(in.valid_gas_particle_for_rt && P_dev[target].FluidType == FLUID_DM) {in.valid_gas_particle_for_rt = 0;} /* the dark fluid takes no baryonic radiation */
#endif
#endif /* RT_USE_GRAVTREE */

    /* RT_LEBRON radiation-pressure coupling factor (forcetree.cc). Once per target, before
     * the walk, because it only depends on the target's properties. Skipped when save-flux
     * mode is active (flux is stored and converted to RP after the walk by the caller). */
#if defined(RT_USE_GRAVTREE) && defined(RT_LEBRON) && !defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
    {int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {in.fac_stellum[kf]=0.0;}}
    {
        volatile int valid_gas_particle_for_rt = in.valid_gas_particle_for_rt;
        if(valid_gas_particle_for_rt) {
            double kappa_eff[N_RT_FREQ_BINS]; int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {kappa_eff[kf] = rt_kappa(-1, kf, P_dev, ctx.CellP_dev);}
            grav_target_rt_fac_stellum(soft, pmass, kappa_eff, in.fac_stellum);
        }
    }
#endif

    /* the target's inputs to the shared pair evaluation, fixed for this walk */
    grav_pair_tgt_t tgt{}; tgt.ptype = ptype; tgt.pmass = pmass; tgt.h = soft; tgt.zeta = zeta; tgt.ags_bitflag = ags_bitflag_primary; tgt.pm = pm;
#ifdef STELLAR_DILATION_LOCAL_FRAME
    tgt.stellar_r_loc = (ptype == 4) ? grav_stellar_effective_radius((double)P_dev[target].StellarDilationRadius, soft) : 0.0;
#endif
#ifdef SINK_DYNFRICTION_FROMTREE
    tgt.sink_mass = (ptype == 5) ? P_dev[target].Sink_Mass : 0.0;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    {
        SymmetricTensor2<MyFloat> tmp = P_dev[target].tidal_tensorps_prevstep;
        for(int kk = 0; kk < 6; kk++) tgt.i_zeta_tidal_tensorps_prevstep.data[kk] = (double) tmp.data[kk];
    }
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
    tgt.pos = in.open.pos; tgt.center[0] = in.sph_center[0]; tgt.center[1] = in.sph_center[1]; tgt.center[2] = in.sph_center[2];
#endif
    in.tgt = tgt;
    return 1;
}

/* A particle source as a walk at `ti` reads it, with nothing written back: position, velocity and
 * mass predicted to the walk time by the step bodies the drift itself runs (predict_particle_motion,
 * core/timestep_functions.h); a source already at the walk time is read as stored. A source AHEAD of
 * the walk time, which no drift produces, is read as stored and reported. */
struct gpu_grav_particle_now_t { Vec3<double> pos, vel; double mass; };   /* what a walk keeps of a particle source */
static KOKKOS_INLINE_FUNCTION gpu_grav_particle_now_t
gpu_grav_particle_source_at(struct particle_data *P_dev, struct gas_cell_data *CellP_dev, int no, integertime ti,
                            const struct DriftKickTableView &tables, struct gpu_grav_time_fault_t *time_fault)
{
    gpu_grav_particle_now_t out;
    const integertime ti_source = P_dev[no].Ti_current;
    if(ti_source >= ti) {   /* read as stored, without building the predictor (which also loads the cell under MFV) */
        if(ti_source > ti && time_fault) {gpu_grav_note_source_ahead(time_fault, 0, no, ti_source);}
        out.pos = P_dev[no].Pos; out.vel = P_dev[no].Vel; out.mass = P_dev[no].GravitatingMass();
        return out;
    }
    struct particle_motion_prediction motion(P_dev, CellP_dev, no);
    predict_particle_motion(motion, ti, &tables);
    out.pos = motion.pos_; out.vel = motion.vel_;
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
    const volatile int source_gravitates = P_dev[no].GravitatingMass() > 0;
    out.mass = source_gravitates ? motion.mass_ : 0.0;
#else
    out.mass = motion.mass_;
#endif
    return out;
}

/* A node's motion as a walk at `ti` reads it, with nothing written back: the state the drift would
 * leave it in. A node at the walk time is read as stored, its pending kick left pending (a drift folds
 * a kick only when it moves the node forward). A node behind it has its kick folded and its centres
 * and length advanced by the node-motion arithmetic the drift runs (gravtree_moment_kernel.h), on the
 * same two clocks and with the dilation taken at the centre before the advance, as the drift takes
 * them. Everything is read from the mirror except the pending momenta, which live only in the node
 * arrays and are read there only when the mirror says the node was kicked. Returns 1 for a node AHEAD
 * of the walk time, which no drift produces: it is left as stored for the caller to report. */
static KOKKOS_INLINE_FUNCTION int
gpu_grav_node_motion_at(const struct gpu_gravity_tree_soa_t &soa, const struct extNODE *ext, int idx, int no,
                        integertime ti, const struct DriftKickTableView &tables, node_motion_prediction &m)
{
    for(int j = 0; j < 3; j++) {m.s_[j] = (MyFloat) soa.s[idx][j]; m.vs_[j] = (MyFloat) soa.node_vs[idx][j]; m.dp_[j] = 0;}
    m.len_ = soa.len[idx]; m.mass_ = (double) soa.mass[idx]; m.vmax_ = (double) soa.vmax[idx];
#ifdef RT_SEPARATELY_TRACK_LUMPOS
    for(int j = 0; j < 3; j++) {m.rt_s_[j] = (MyFloat) soa.rt_source_lum_s[idx][j]; m.rt_vs_[j] = (MyFloat) soa.rt_source_lum_vs[idx][j]; m.rt_dp_[j] = 0;}
    m.lum_tot_ = 0;
#endif
#ifdef DM_SCALARFIELD_SCREENING
    for(int j = 0; j < 3; j++) {m.s_dm_[j] = (MyFloat) soa.s_dm[idx][j]; m.vs_dm_[j] = (MyFloat) soa.vs_dm[idx][j]; m.dp_dm_[j] = 0;}
    m.mass_dm_ = (double) soa.mass_dm[idx];
#endif
#ifdef SINK_NODE_MOTION_TRACKED
    for(int j = 0; j < 3; j++) {m.sink_pos_[j] = (MyFloat) soa.sink_pos[idx][j]; m.sink_vel_[j] = (MyFloat) soa.sink_vel[idx][j]; m.sink_dp_[j] = 0;}
    m.sink_mass_ = (double) soa.sink_mass[idx];
#endif
    const integertime node_ti = soa.node_ti[idx];
    if(node_ti > ti) {return 1;}
    if(node_ti == ti) {return 0;}

    if(soa.bitflags[idx] & (1u << BITFLAG_NODEHASBEENKICKED))
    {
        for(int j = 0; j < 3; j++) {m.dp_[j] = ext[no].dp[j];}
#ifdef RT_SEPARATELY_TRACK_LUMPOS
        for(int j = 0; j < 3; j++) {m.rt_dp_[j] = ext[no].rt_source_lum_dp[j];}
        {double l = 0; for(int b = 0; b < N_RT_FREQ_BINS; b++) {l += (double) soa.stellar_lum[(long) idx * N_RT_FREQ_BINS + b];} m.lum_tot_ = l;}
#endif
#ifdef DM_SCALARFIELD_SCREENING
        for(int j = 0; j < 3; j++) {m.dp_dm_[j] = ext[no].dp_dm[j];}
#endif
#ifdef SINK_NODE_MOTION_TRACKED
        for(int j = 0; j < 3; j++) {m.sink_dp_[j] = ext[no].sink_dp[j];}
#endif
        node_motion_fold_kick(m);
    }
    double dilation = 1.0;
#ifdef USE_TIMESTEP_DILATION_FOR_ZOOMS
    dilation = node_timestep_dilation_factor_at(Vec3<double>{(double) m.s_[0], (double) m.s_[1], (double) m.s_[2]});
#endif
    double dt_drift, dt_widen;
    node_motion_intervals(node_ti, ti, dilation, &tables, dt_drift, dt_widen);
    node_motion_advance(m, dt_drift, dt_widen);
    return 0;
}

/* The member-independent view of a tree node: its moments as stored, its geometry at the
 * walk time (gpu_grav_node_motion_at), its import classification, and what the walk does
 * with it before any member decides. */
enum gpu_grav_node_step_t { GPU_GRAV_NODE_SKIP_TO_SIBLING, GPU_GRAV_NODE_DESCEND, GPU_GRAV_NODE_DECIDE };
struct gpu_grav_node_prelude_t {
    int idx;                        /* SoA index no - treeBase */
    Vec3<MyFloat> s_node;           /* centre of mass at the walk time (before any star-target subtraction) */
    MyFloat len_node, msoft_node, mass_node;
    Vec3<MyFloat> center_node;
    node_motion_prediction motion;  /* every moving field at the walk time; s_node and len_node are copied out of it */
    int in_foreign_n;
    int fl_tag, fl_type;            /* foreign-leaf identity (sidecar), or 0 / -1 */
    int fl_slot;                    /* foreign slot of the identity above, or -1 */
    double fl_zeta, fl_soft;
    grav_node_kind_t node_kind;
    int sibling, nextnode;
};

/* Load a node and decide what is member-independent about it: an empty node is
 * skipped; a single-particle local or openable-foreign node is descended for an
 * exact force; anything else goes to the per-member decision. Mirrors forcetree.cc. */
static KOKKOS_INLINE_FUNCTION gpu_grav_node_step_t
gpu_grav_node_prelude(const gpu_grav_walk_ctx_t &ctx, int no, gpu_grav_node_prelude_t &nd)
{
    const struct gpu_gravity_tree_soa_t *tree_soa = &ctx.tree_soa;
    const int idx = no - ctx.treeBase;
    nd.idx = idx;
    nd.msoft_node = tree_soa->maxsoft[idx];
    nd.mass_node = tree_soa->mass[idx];
    nd.center_node = tree_soa->center[idx];
    nd.sibling = tree_soa->sibling[idx];
    nd.nextnode = tree_soa->nextnode[idx];

    /* LET guard (mirrors forcetree.cc): a foreign node with nextnode < 0 (unreplaced -1
     * sentinel from unpack) must not be opened -- that would exit the walk and skip its force. */
    nd.in_foreign_n = (no >= ctx.treeBase + ctx.maxNodes);

    /* Foreign-leaf identity lookup.  foreign_slot = idx-maxNodes -- the foreign-only sidecar
     * index, EXPLICIT and bounds-checked so it can never be confused with the SoA index idx. */
    nd.fl_tag = 0; nd.fl_type = -1; nd.fl_zeta = 0.0; nd.fl_soft = 0.0; nd.fl_slot = -1;
    if(nd.in_foreign_n && tree_soa->foreign_leaf_tag) {
        int fs = idx - ctx.maxNodes;
        if(fs >= 0 && fs < tree_soa->foreign_leaf_cap) {
            nd.fl_slot = fs;
            nd.fl_tag  = tree_soa->foreign_leaf_tag[fs];
            nd.fl_type = tree_soa->foreign_leaf_type[fs];
            nd.fl_zeta = (double) tree_soa->foreign_leaf_zeta[fs];
            nd.fl_soft = (double) tree_soa->foreign_leaf_soft[fs];
        }
    }

    /* empty-node skip: a zero-mass node contributes no force -> the sibling. Never
     * converted to a forced multipole; also avoids descending empty nodes. */
    if(nd.mass_node <= 0) {return GPU_GRAV_NODE_SKIP_TO_SIBLING;}

    /* Classify BEFORE anything that could descend, so the wire tag is the one authority on
     * whether this node's children were shipped (mirrors forcetree.cc). */
    nd.node_kind = grav_classify_node(nd.in_foreign_n, nd.fl_tag, nd.nextnode, tree_soa->bitflags[idx]);

    /* single-particle node -> open to its leaf for an exact force.  Only a local node, or a
     * foreign node shipped WITH its children, has anything below it: a foreign node reaching
     * here with the multi-particle bit clear was shipped multipole-only, so its nextnode is
     * the continuation past the subtree and following it would skip the node's mass. */
    if(!(tree_soa->bitflags[idx] & (1 << BITFLAG_MULTIPLEPARTICLES))) {
        if(nd.node_kind == GRAV_NODE_LOCAL || nd.node_kind == GRAV_NODE_FOREIGN_OPENABLE) {return GPU_GRAV_NODE_DESCEND;}
    }

    /* Only a node some member judges needs its geometry, so only such a node is brought to the walk time. */
    if(gpu_grav_node_motion_at(*tree_soa, ctx.Extnodes, idx, no, ctx.ti, ctx.tables, nd.motion)) {
        gpu_grav_note_source_ahead(ctx.time_fault, 1, no, tree_soa->node_ti[idx]);
    }
    nd.s_node = Vec3<MyFloat>{nd.motion.s_[0], nd.motion.s_[1], nd.motion.s_[2]};
    nd.len_node = nd.motion.len_;
    return GPU_GRAV_NODE_DECIDE;
}

/* A node's centre of mass, mass and wrapped separation as ONE member judges and
 * evaluates them. A star target takes no star mass from the tree (star-star pairs are
 * summed exactly in star_direct_gravity_compute(); taking them here too would double
 * them): the tree carries monopoles only, so removing the sinks is exact -- drop their
 * mass and shift the centre of mass to what is left; both terms are on the same clock,
 * since SINK_NODE_MOTION_TRACKED drifts sink_pos with sink_vel exactly as s is drifted
 * with vs. Returns 0 for a pure-star node seen by a star member: nothing is left of it.
 * The decision and the evaluation both derive the geometry through this one function. */
static KOKKOS_INLINE_FUNCTION int
gpu_grav_node_member_geometry(const gpu_grav_walk_ctx_t &ctx, const gpu_grav_node_prelude_t &nd, const gpu_grav_open_inputs_t &open,
                              Vec3<MyFloat> &s_node, MyFloat &mass_node, Vec3<double> &dr, double &r2)
{
    s_node = nd.s_node; mass_node = nd.mass_node;
#ifdef SINGLE_STAR_DIRECT_GRAVITY
    if((open.ptype == 5) && (ctx.tree_soa.sink_mass[nd.idx] > 0))
    {
        MyFloat sm = (MyFloat) ctx.tree_soa.sink_mass[nd.idx];
        if(mass_node - sm <= 0) {return 0;} /* pure-star node */
        Vec3<MyFloat> sp = Vec3<MyFloat>{nd.motion.sink_pos_[0], nd.motion.sink_pos_[1], nd.motion.sink_pos_[2]};   /* on the walk's clock (SINGLE_STAR_DIRECT_GRAVITY tracks sink motion) */
        MyFloat mass_nosink = mass_node - sm;
        for(int k = 0; k < 3; k++) {s_node[k] = (s_node[k]*mass_node - sp[k]*sm) / mass_nosink;}
        mass_node = mass_nosink;
    }
#else
    (void) ctx;
#endif
    dr[0] = s_node[0] - open.pos[0];
    dr[1] = s_node[1] - open.pos[1];
    dr[2] = s_node[2] - open.pos[2];
    gravity_box_nearest_image(dr[0], dr[1], dr[2], -1);
    r2 = dr.norm_sq();
    return 1;
}

/* One member's opening decision at a node the prelude handed over, given the geometry
 * it derived: SKIP, OPEN (descend), or ACCEPT (evaluate as a multipole, or with leaf
 * semantics for a tagged foreign leaf). The predicate (gravtree_opening.h) is the single
 * home for the acceptance geometry: PM short-range cull, neighbour sphere-box /
 * softening-open, the angular and relative criteria, the sink-direct gate. The caller
 * owns the wrapped dr/r2 and the foreign LET policy applied here: a terminal foreign
 * node (a tagged single-particle leaf, or an aggregate shipped multipole-only) has no
 * children here, so a predicate OPEN on it means "accept" -- for a truncated aggregate
 * that is an import that no longer covers what this walk asks of it: reported through
 * `note` (0 none, 1 truncated, 2 unshippable) so the caller can count it at once or hold
 * it until its packet succeeds; the host reports the counts once after the walk. */
#define GPU_GRAV_NOTE_NONE 0
#define GPU_GRAV_NOTE_TRUNCATED 1
#define GPU_GRAV_NOTE_UNSHIPPABLE 2
static KOKKOS_INLINE_FUNCTION gravtree_open_t
gpu_grav_node_member_decide(const gpu_grav_walk_ctx_t &ctx, const gpu_grav_node_prelude_t &nd, const gpu_grav_open_inputs_t &open,
                            MyFloat mass_node, double r2, int &note)
{
    note = GPU_GRAV_NOTE_NONE;
    double cen0 = (double)nd.center_node[0] - open.pos[0];
    double cen1 = (double)nd.center_node[1] - open.pos[1];
    double cen2 = (double)nd.center_node[2] - open.pos[2];
#ifdef PMGRID
    double pred_rcut = open.rcut, pred_rcut2 = open.rcut2;
#else
    double pred_rcut = 0.0, pred_rcut2 = 0.0;
#endif
#ifdef GRAVITY_HYBRID_OPENING_CRIT
    int pred_is_first_step = ctx.is_first_step;
#else
    int pred_is_first_step = 0;
#endif
#if (defined(SINGLE_STAR_TIMESTEPPING) || defined(SINGLE_STAR_FIND_BINARIES)) && defined(SINGLE_STAR_DIRECT_GRAVITY_RADIUS)
    int pred_n_sink = (int)ctx.tree_soa.N_SINK[nd.idx];
#else
    int pred_n_sink = 0;
#endif
    gravtree_open_t pred = gravtree_open_decision_from_distances(
        r2, cen0, cen1, cen2, open.soft, open.soft, open.aold, open.ptype,
        (double)nd.len_node, (double)mass_node, (double)nd.msoft_node,
        pred_rcut, pred_rcut2, pred_n_sink, pred_is_first_step);
    if(pred == GRAV_SKIP_NODE) {return GRAV_SKIP_NODE;}
    if(pred == GRAV_OPEN_NODE && !grav_node_is_terminal(nd.node_kind)) {return GRAV_OPEN_NODE;}
    if(pred == GRAV_OPEN_NODE && nd.node_kind == GRAV_NODE_FOREIGN_TRUNCATED)   {note = GPU_GRAV_NOTE_TRUNCATED;}
    if(pred == GRAV_OPEN_NODE && nd.node_kind == GRAV_NODE_FOREIGN_UNSHIPPABLE) {note = GPU_GRAV_NOTE_UNSHIPPABLE;}
    return GRAV_ACCEPT_MULTIPOLE;
}

/* Count an import-completeness note in the shared per-walk ledger (the host reports it
 * once after the walk). A single-target walk counts at once; a packet holds its notes
 * and counts them only when it succeeds. */
static KOKKOS_INLINE_FUNCTION void
gpu_grav_note_commit(int n_truncated_or_unshippable, int n_unshippable)
{
    if(n_truncated_or_unshippable) {Kokkos::atomic_add(&g_inv_fterm_aggregate, (long long) n_truncated_or_unshippable);}
    if(n_unshippable) {Kokkos::atomic_add(&g_unship_aggregate, (long long) n_unshippable);}
}

/* Whether a member takes a particle leaf at all: star-star pairs are summed exactly in
 * star_direct_gravity_compute(), so a star member passes a star leaf. */
static KOKKOS_INLINE_FUNCTION int
gpu_grav_leaf_member_accepts(const gpu_grav_walk_ctx_t &ctx, int no, const gpu_grav_open_inputs_t &open)
{
#ifdef SINGLE_STAR_DIRECT_GRAVITY
    if(open.ptype == 5) {
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_ENABLED
        const int src_type = (ctx.d_leaf_pack && no < ctx.leaf_pack_count) ? ctx.d_leaf_pack[no].type : ctx.P_dev[no].Type;
#else
        const int src_type = ctx.P_dev[no].Type;
#endif
        if(src_type == 5) {return 0;}
    }
#else
    (void) ctx; (void) no; (void) open;
#endif
    return 1;
}

/* Evaluate one loaded element for a member: the shared pair seam and then the
 * walker-local payload blocks. The element's pair inputs are in src (dr wrapped,
 * r2, mass, secondary softening/type/zeta and the gated per-pair terms); its payload
 * values are in pl. */
static KOKKOS_INLINE_FUNCTION void
gpu_grav_evaluate_pair(const gpu_grav_walk_ctx_t &ctx, const gpu_grav_member_inputs_t &in, grav_pair_core_acc_t &core, grav_pair_optional_acc_t &pair, gpu_grav_member_optional_sums_t &optional_sums, grav_pair_src_t &src, const gpu_grav_src_payload_t &pl)
{
    if(!((src.r2 > 0.0) && (src.mass > 0.0))) {return;}
    /* pair-wise gravity, PM truncation, and the accumulations inside the PM short-range
     * gate, via the shared evaluation (gravtree_force_kernel.h), the single home for the
     * pair physics on both walks */
    grav_pair_result_t res = grav_pair_evaluate_core(in.tgt, src, core, pair);
    const double r = res.r, fac_accel = res.fac_accel;
    (void) r; (void) fac_accel;
#ifdef GIZMO_GPU_EWALD_POT_CORRECTION
    /* Ewald periodic-image potential correction (mirrors forcetree.cc), from dr as the
     * evaluation left it. Pure-tree periodic only; under PMGRID the long-range potential
     * comes from the PM solver.  active is 1 in a healthy run (acquire failure hard-stops
     * the caller); the guard only covers the post-endrun drain. */
    if(ctx.ewald_pot.active) {
        grav_ewald_interp_weights ew = grav_ewald_interp_setup(src.dr[0], src.dr[1], src.dr[2], ctx.ewald_pot.fac_intp);
        core.pot += src.mass * grav_ewald_interp_apply(ctx.ewald_pot.potcorr, ew);
    }
#endif
#ifdef COUNT_MASS_IN_GRAVTREE
    /* counted only for accepted interactions (r2>0, mass>0), mirroring forcetree.cc -- the
     * walk excludes the target's own (r2==0) leaf; gravtree.cc adds it back exactly once. */
    optional_sums.tree_mass += src.mass;
#endif

    /* RT cluster payloads.  Structure mirrors forcetree.cc: OUTSIDE the PM short-range
     * gate, so for an out-of-range source fac_accel is the raw un-truncated value here
     * (used by the TREECOL column estimate, which has no PM-side completion);
     * RT_USE_GRAVTREE computes its own fac_rt from d_stellarlum independently. */
#ifdef RT_USE_TREECOL_FOR_NH
    {
        const double angular_bin_size = 4.0 * M_PI / RT_USE_TREECOL_FOR_NH;
        grav_treecol_accumulate(src.dr, r, fac_accel, pl.gasmass, src.mass, angular_bin_size, optional_sums.treecol_angular_bins);
    }
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    if(in.open.ptype == 0) {treecol_pixels_accumulate(optional_sums.treecol_pixel_column, src.dr, r, DMAX(in.tgt.h, src.h_p), pl.dustmass);}
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
    /* per-interaction mass accumulation: each visited node contributes its multipole mass when within Rcrit */
    if(r < in.r_for_total_menclosed) {optional_sums.m_enc_in_rcrit += src.mass;}
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    grav_cr_lebron_accumulate(in.open.ptype, r, in.open.soft, pl.cr_injection, in.cr_active_gate, ctx.cr_data.t_max_cr, in.tgt.pm, optional_sums.SubGrid_CosmicRayEnergyDensity);
#endif
#ifdef RT_USE_GRAVTREE
    {
        volatile int valid_gas_particle_for_rt = in.valid_gas_particle_for_rt;
        if(valid_gas_particle_for_rt)
        {
            /* payload formulas in the shared helper; fac_rt computed there from d_stellarlum
             * (may differ from dr when RT_SEPARATELY_TRACK_LUMPOS; otherwise d_stellarlum == dr) */
            grav_rt_src_t rt_src = {}; rt_src.d_stellarlum = pl.d_stellarlum; rt_src.soft = in.open.soft; rt_src.mass_stellarlum = pl.mass_stellarlum;
#ifdef CHIMES_STELLAR_FLUXES
            rt_src.chimes_mass_stellarlum_G0 = pl.chimes_mass_stellarlum_G0; rt_src.chimes_mass_stellarlum_ion = pl.chimes_mass_stellarlum_ion;
#endif
#ifdef SINK_PHOTONMOMENTUM
            rt_src.mass_sinklumwt_forradfb = pl.mass_sinklumwt_forradfb;
#endif
#if defined(RT_LEBRON) && !defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
            rt_src.fac_stellum = in.fac_stellum;
#endif
            grav_rt_accum_t rt_accum = {};
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
            rt_accum.Rad_E_gamma = optional_sums.Rad_E_gamma;
#endif
#ifdef CHIMES_STELLAR_FLUXES
            rt_accum.chimes_flux_G0 = optional_sums.chimes_flux_G0; rt_accum.chimes_flux_ion = optional_sums.chimes_flux_ion;
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
            rt_accum.incident_flux_uv = &optional_sums.incident_flux_uv; rt_accum.incident_flux_euv = &optional_sums.incident_flux_euv;
#endif
#ifdef SINK_COMPTON_HEATING
            rt_accum.incident_flux_agn = &optional_sums.incident_flux_agn;
#endif
#ifdef RT_OTVET
            rt_accum.RT_ET = optional_sums.RT_ET;
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
            rt_accum.Rad_Flux = optional_sums.Rad_Flux;
#endif
            grav_rt_payload_accumulate(rt_src, rt_accum, core.acc);
        }
    }
#endif /* RT_USE_GRAVTREE */
#ifdef DM_SCALARFIELD_SCREENING
    /* Yukawa-screened scalar-field force on non-gas targets (shared helper;
     * own table gate keyed on the dm-center distance, outside the main PM gate) */
    if(in.open.ptype != 0)
    {
        Vec3<double> d_dm = pl.d_dm;   /* the helper takes the displacement by non-const reference */
        grav_dm_scalarfield_accumulate(d_dm, pl.mass_dm_local, in.open.soft, in.tgt.pm, core.acc);
    }
#endif
}

/* Load a particle leaf for a member through the P_dev adapter and evaluate it. The
 * source's position, velocity and mass are its state at the walk time
 * (gpu_grav_particle_source_at), except where the Hermite predictor replaces the position
 * and velocity; everything else is read as stored. */
static KOKKOS_INLINE_FUNCTION void
gpu_grav_evaluate_leaf(const gpu_grav_walk_ctx_t &ctx, int no, const gpu_grav_member_inputs_t &in, grav_pair_core_acc_t &core, grav_pair_optional_acc_t &pair, gpu_grav_member_optional_sums_t &optional_sums)
{
    struct particle_data *P_dev = ctx.P_dev;
    grav_pair_src_t src;
    gpu_grav_src_payload_t pl;
    src.h_p = -1.0; src.ptype_sec = -1; src.zeta_sec = 0.0;   /* unconditional, matching the CPU walk: consumed by the shared pair kernel */
#if defined(SINK_DYNFRICTION_FROMTREE) || defined(COMPUTE_JERK_IN_GRAVTREE)
    src.dv = Vec3<double>{0,0,0};
#endif
#ifdef SINK_DYNFRICTION_FROMTREE
    src.m_j_eff_for_df = 0.0;
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
    src.r_source = 0.0;
#endif

    Vec3<double> src_pos, src_vel;
    double src_mass_val = 0.0;
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
    double src_max_fb_vel = 0.0;
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    double src_dustmass = 0.0;
#endif
    bool leaf_pack_used = false;
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_ENABLED
    if(ctx.d_leaf_pack && no < ctx.leaf_pack_count) {
        const gpu_grav_leaf_pack_t lp = ctx.d_leaf_pack[no];
        if(lp._pad0 != 0 && ctx.time_fault) {gpu_grav_note_source_ahead(ctx.time_fault, 0, no, P_dev[no].Ti_current);}
        src_pos = Vec3<double>{lp.pos[0], lp.pos[1], lp.pos[2]};
        src_mass_val = lp.mass;
        src.h_p = lp.h_p;
        src.ptype_sec = lp.type;
        src.zeta_sec = lp.zeta_sec;
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
        src_dustmass = lp.dustmass;
#endif
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_WITH_VEL
        src_vel = Vec3<double>{lp.vel[0], lp.vel[1], lp.vel[2]};
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
        src_max_fb_vel = lp.max_feedback_vel;
#endif
#else
        src_vel = Vec3<double>{0, 0, 0};
#endif
        leaf_pack_used = true;
    }
#endif
    if(!leaf_pack_used) {
        const gpu_grav_particle_now_t motion = gpu_grav_particle_source_at(P_dev, ctx.CellP_dev, no, ctx.ti, ctx.tables, ctx.time_fault);
        src_pos = motion.pos;
        src_vel = motion.vel;   /* unconditional, mirroring forcetree.cc: the sink-proximity block reads it under SINK_CALC_DISTANCES, which several flags reach without the jerk or dynamical-friction terms */
        src_mass_val = motion.mass;
#ifdef HERMITE_INTEGRATION
        /* On a Hermite pass a source the Hermite integrator owns but is not advancing this
           step is second-order wrong where it stands; evaluate it from its own start-of-step
           state instead. Same helper and same conditions as the host walk, so the two agree
           whichever one a step routes to. Single sources only; nothing is written back. */
        if(hermite_source_needs_prediction(no, P_dev, ctx.hermite.state)) {
            hermite_predict_source_state(no, P_dev, ctx.hermite.state, &ctx.tables, src_pos, src_vel);
        }
#endif
    }
    src.dr = src_pos - in.open.pos;
    gravity_box_nearest_image(src.dr[0], src.dr[1], src.dr[2], -1);
    src.r2 = src.dr.norm_sq();
    src.mass = src_mass_val;
#if defined(GRAVTREE_SOURCE_DEVICE_TU)
    /* Lazy source payload for this local leaf: evaluate the SSOT helper on-device
     * (identical gates/formula to the eager prefill) instead of reading the dense
     * arrays. Only local particle leaves reach this branch -- foreign leaves and
     * nodes stay moment-backed. */
    struct gravtree_source_inputs_t lazy_src;
    if(ctx.use_lazy_source) { gravtree_fill_particle_source_inputs(no, P_dev, ctx.CellP_dev, &lazy_src); }
#endif
#ifdef DM_SCALARFIELD_SCREENING
    /* per-interaction DM state for this leaf particle (mirrors forcetree.cc) */
    if(in.open.ptype != 0 && P_dev[no].Type == 1) { pl.d_dm = src.dr; pl.mass_dm_local = src.mass; }
    else { pl.d_dm = Vec3<double>{0,0,0}; pl.mass_dm_local = 0; }
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
    src.r_source = grav_spherical_symmetry_r_from_center(src_pos[0],src_pos[1],src_pos[2],in.sph_center[0],in.sph_center[1],in.sph_center[2]);
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    /* the secondary's previous-step tidal tensor (mirrors forcetree.cc) */
    {
        SymmetricTensor2<MyFloat> tmp = P_dev[no].tidal_tensorps_prevstep;
        for(int kk = 0; kk < 6; kk++) src.j_zeta_tidal_tensorps_prevstep.data[kk] = (double) tmp.data[kk];
    }
#endif
#if defined(SINK_DYNFRICTION_FROMTREE) || defined(COMPUTE_JERK_IN_GRAVTREE)
    src.dv = src_vel - in.vel;
#endif
#ifdef SINK_DYNFRICTION_FROMTREE
    src.m_j_eff_for_df = src.mass;
#endif
    /* secondary (leaf) softening, loaded unconditionally so a pair whose source softening
     * exceeds the target's gets the symmetrized max(h,h_p) force (mirrors forcetree.cc).
     * ptype_sec/zeta_sec stay gated -- only the adaptive symmetrize-by-averaging path uses them. */
    if(!leaf_pack_used) {
        src.h_p = gpu_force_softening_kernel_radius(P_dev, no);
        src.ptype_sec = P_dev[no].Type;
#if defined(ADAPTIVE_GRAVSOFT_FORGAS)
        if(src.ptype_sec == 0) {src.zeta_sec = gpu_get_ags_zeta(P_dev, no);}
#elif defined(ADAPTIVE_GRAVSOFT_FORALL)
        src.zeta_sec = gpu_get_ags_zeta(P_dev, no);
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
        src_max_fb_vel = (double) P_dev[no].MaxFeedbackVel;
#endif
    }
#ifdef STELLAR_DILATION_LOCAL_FRAME
    src.is_stellar_source = (in.open.ptype == 4 && src.ptype_sec == 4) ? 1 : 0;
    if(src.is_stellar_source) {
        src.stellar_velocity = src_vel;
#ifdef BOX_SHEARING
        NGB_SHEARBOX_BOUNDARY_VELCORR_(in.open.pos, src_pos, src.stellar_velocity, -1);
#endif
    }
#endif
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    pl.gasmass = (src.ptype_sec == 0) ? src.mass : 0.0;
#if defined(SINK_ALPHADISK_ACCRETION) && defined(RT_USE_TREECOL_FOR_NH)
    /* gas at the inner edge of a sink's alpha-disk should not see a hole due to
     * the sink (mirrors forcetree.cc leaf branch + the node-moment kernel). */
    if(src.ptype_sec == 5) {pl.gasmass = (double) P_dev[no].Sink_Mass_Reservoir;}
#endif
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    pl.dustmass = (in.open.ptype == 0) ? (leaf_pack_used ? src_dustmass : treecol_pixels_dust_mass_readonly(no, src.mass, P_dev, ctx.CellP_dev)) : 0;
#endif
#ifdef RT_USE_GRAVTREE
    /* Load leaf luminosity only for valid gas targets (mirrors forcetree.cc; the RT
     * accumulation is gated the same way, so non-gas targets never read these and
     * skipping the loads avoids the wasted per-leaf table traffic). */
    {int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {pl.mass_stellarlum[kf]=0.0;}}
    pl.d_stellarlum = {};
#ifdef CHIMES_STELLAR_FLUXES
    {int kc; for(kc=0; kc<CHIMES_LOCAL_UV_NBINS; kc++) {pl.chimes_mass_stellarlum_G0[kc]=0; pl.chimes_mass_stellarlum_ion[kc]=0;}}
#endif
#ifdef SINK_PHOTONMOMENTUM
    pl.mass_sinklumwt_forradfb = 0.0;
#endif
    {
        volatile int valid_gas_particle_for_rt = in.valid_gas_particle_for_rt;
        if(valid_gas_particle_for_rt)
        {
            pl.d_stellarlum = src.dr;
            int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {
#if defined(GRAVTREE_SOURCE_DEVICE_TU)
                pl.mass_stellarlum[kf] = ctx.use_lazy_source ? (lazy_src.rt_active ? lazy_src.src_lum[kf] : (MyFloat)0)
                                                             : ctx.rt_data.src_lum[(long)no * N_RT_FREQ_BINS + kf];
#else
                pl.mass_stellarlum[kf] = ctx.rt_data.src_lum[(long)no * N_RT_FREQ_BINS + kf];
#endif
            }
#ifdef CHIMES_STELLAR_FLUXES
            for(kf=0; kf<CHIMES_LOCAL_UV_NBINS; kf++) {
#if defined(GRAVTREE_SOURCE_DEVICE_TU)
                pl.chimes_mass_stellarlum_G0[kf]  = ctx.use_lazy_source ? (lazy_src.rt_active ? lazy_src.src_lum_G0[kf]  : 0.0) : ctx.rt_data.src_lum_G0[(long)no * CHIMES_LOCAL_UV_NBINS + kf];
                pl.chimes_mass_stellarlum_ion[kf] = ctx.use_lazy_source ? (lazy_src.rt_active ? lazy_src.src_lum_ion[kf] : 0.0) : ctx.rt_data.src_lum_ion[(long)no * CHIMES_LOCAL_UV_NBINS + kf];
#else
                pl.chimes_mass_stellarlum_G0[kf] = ctx.rt_data.src_lum_G0[(long)no * CHIMES_LOCAL_UV_NBINS + kf];
                pl.chimes_mass_stellarlum_ion[kf] = ctx.rt_data.src_lum_ion[(long)no * CHIMES_LOCAL_UV_NBINS + kf];
#endif
            }
#endif
#ifdef SINK_PHOTONMOMENTUM
            /* per-sink-leaf angle-weighted luminosity (shared formula helper) */
            if(src.ptype_sec == 5) {
                double bhlum_t, bha0, bha1, bha2;
#if defined(GRAVTREE_SOURCE_DEVICE_TU)
                if(ctx.use_lazy_source) {
                    bhlum_t = lazy_src.bh_active ? (double)lazy_src.bh_lum : 0.0;
                    bha0 = lazy_src.bh_active ? (double)lazy_src.bh_angle[0] : 0.0;
                    bha1 = lazy_src.bh_active ? (double)lazy_src.bh_angle[1] : 0.0;
                    bha2 = lazy_src.bh_active ? (double)lazy_src.bh_angle[2] : 0.0;
                } else
#endif
                {
                    bhlum_t = (double) ctx.sink_data.bh_lum[no];
                    bha0 = (double) ctx.sink_data.bh_angle[no][0]; bha1 = (double) ctx.sink_data.bh_angle[no][1]; bha2 = (double) ctx.sink_data.bh_angle[no][2];
                }
                pl.mass_sinklumwt_forradfb = grav_sink_fb_angleweight(bhlum_t, bha0, bha1, bha2, src.dr[0], src.dr[1], src.dr[2]);
            }
#endif
        }
    }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    /* leaf CR source injection (mirrors forcetree.cc) */
#if defined(GRAVTREE_SOURCE_DEVICE_TU)
    pl.cr_injection = ctx.use_lazy_source ? (double) lazy_src.cr_inject : (double) ctx.cr_data.cr_inject[no];
#else
    pl.cr_injection = (double) ctx.cr_data.cr_inject[no];
#endif
#endif
    /* Sink-distance + single-star timestepping tracking on particle leafs via the
     * shared helper (gravtree_force_kernel.h) -- CPU-walk semantics verbatim. */
#ifdef SINK_CALC_DISTANCES
    if((src.r2 > 0) && (src.mass > 0))
    {
        grav_sink_prox_target_t prox_target = {}; prox_target.ptype = in.open.ptype; prox_target.pmass = in.pmass; prox_target.soft = in.open.soft;
#if defined(SINGLE_STAR_TIMESTEPPING)
        prox_target.vel = in.vel;
#endif
        grav_sink_prox_leaf_src_t prox_src = {}; prox_src.src_type = src.ptype_sec; prox_src.src_mass = src.mass; prox_src.motion.vel = src_vel;   /* the state this interaction was evaluated at, mirroring forcetree.cc, so (dr, vel) stays a consistent pair on a Hermite pass */
#if defined(SPECIAL_POINT_MOTION) || defined(SPECIAL_POINT_WEIGHTED_MOTION)
        prox_src.motion.acc = P_dev[no].Acc_Total_PrevStep;
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
        prox_src.motion.max_feedback_vel = src_max_fb_vel;
#endif
        grav_sink_prox_leaf_accumulate(src.r2, src.dr, prox_target, prox_src, optional_sums.sink_prox);
    }
#endif /* SINK_CALC_DISTANCES */

    gpu_grav_evaluate_pair(ctx, in, core, pair, optional_sums, src, pl);
}

/* Load an accepted node for a member through the SoA adapter and evaluate it, given
 * the node's geometry as this member derived it (gpu_grav_node_member_geometry). A
 * tagged real foreign single-particle leaf is consumed with particle-leaf secondary
 * semantics: the node payload supplies mass/h_p and the synthesized RT/sink/CR/tidal
 * terms (singleton-aggregate == particle value); the two leaf-identity fields the
 * moment cannot carry (Type + AGS_zeta) are restored via the shared seam so
 * grav_force_pair applies AGS symmetrization/zeta exactly as on the source's home rank. */
static KOKKOS_INLINE_FUNCTION void
gpu_grav_evaluate_node(const gpu_grav_walk_ctx_t &ctx, const gpu_grav_node_prelude_t &nd, const gpu_grav_member_inputs_t &in, grav_pair_core_acc_t &core, grav_pair_optional_acc_t &pair, gpu_grav_member_optional_sums_t &optional_sums,
                       const Vec3<MyFloat> &s_node, MyFloat mass_node, const Vec3<double> &dr, double r2)
{
    const struct gpu_gravity_tree_soa_t *tree_soa = &ctx.tree_soa;
    const int idx = nd.idx;
    grav_pair_src_t src;
    gpu_grav_src_payload_t pl;
    src.dr = dr; src.r2 = r2; src.mass = mass_node;
    src.h_p = nd.msoft_node; src.ptype_sec = -1; src.zeta_sec = 0.0;
#if defined(SINK_DYNFRICTION_FROMTREE) || defined(COMPUTE_JERK_IN_GRAVTREE)
    src.dv = Vec3<double>{0,0,0};
#endif
#ifdef SINK_DYNFRICTION_FROMTREE
    src.m_j_eff_for_df = 0.0;
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
    src.r_source = 0.0;
#endif
    if(nd.fl_tag == 1) {
        grav_apply_foreign_leaf_identity(nd.fl_tag, nd.fl_type, nd.fl_zeta, nd.fl_soft, &src.ptype_sec, &src.zeta_sec, &src.h_p);
    }
#ifdef STELLAR_DILATION_LOCAL_FRAME
    {
        const unsigned int bf = tree_soa->bitflags[idx];
        const bool local_pure_star = !(bf & (1u << BITFLAG_INTERNAL_TOPLEVEL)) &&
            (NODE_TYPE_PRESENCE(bf) == (1u << 4));
        const bool pure_star_node = (src.ptype_sec < 0) &&
            (local_pure_star || (bf & (1u << BITFLAG_PURE_TYPE4_NODE)));
        src.is_stellar_source = (in.open.ptype == 4 && (src.ptype_sec == 4 || pure_star_node)) ? 1 : 0;
        if(src.is_stellar_source) {
            src.stellar_velocity = {(double)nd.motion.vs_[0], (double)nd.motion.vs_[1], (double)nd.motion.vs_[2]};
#ifdef BOX_SHEARING
            NGB_SHEARBOX_BOUNDARY_VELCORR_(in.open.pos, s_node, src.stellar_velocity, -1);
#endif
        }
    }
#endif
#ifdef DM_SCALARFIELD_SCREENING
    /* per-interaction DM state for this accepted node (mirrors forcetree.cc): d_dm uses the
     * DM CoM s_dm, NOT the total CoM (s_node). */
    if(in.open.ptype != 0) {
        pl.d_dm[0] = (double)nd.motion.s_dm_[0] - in.open.pos[0];
        pl.d_dm[1] = (double)nd.motion.s_dm_[1] - in.open.pos[1];
        pl.d_dm[2] = (double)nd.motion.s_dm_[2] - in.open.pos[2];
        pl.mass_dm_local = (double)tree_soa->mass_dm[idx];
    } else { pl.d_dm = Vec3<double>{0,0,0}; pl.mass_dm_local = 0; }
#endif
#ifdef GRAVITY_SPHERICAL_SYMMETRY
    src.r_source = grav_spherical_symmetry_r_from_center(s_node[0],s_node[1],s_node[2],in.sph_center[0],in.sph_center[1],in.sph_center[2]);
#else
    (void) s_node;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    /* the node's previous-step tidal tensor from the SoA (mirrors forcetree.cc) */
    for(int kk = 0; kk < 6; kk++) {
        src.j_zeta_tidal_tensorps_prevstep.data[kk] = (double) tree_soa->tidal_tensorps[(long)idx * 6 + kk];
    }
#endif
#if defined(SINK_DYNFRICTION_FROMTREE) || defined(COMPUTE_JERK_IN_GRAVTREE)
    src.dv[0] = (double) nd.motion.vs_[0] - in.vel[0];
    src.dv[1] = (double) nd.motion.vs_[1] - in.vel[1];
    src.dv[2] = (double) nd.motion.vs_[2] - in.vel[2];
#endif
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    int k_gh = -1;   /* owner-side Hermite state of a foreign leaf, when one replaces the snapshot */
    /* A foreign real leaf of a Hermite type, on a Hermite pass: the owner-side state (hermite_ghost_entry)
       in place of the imported snapshot. Mirrors forcetree.cc. */
    if(nd.fl_tag == 1 && ctx.hermite.ghost && ctx.hermite.foreign_leaf_id && nd.fl_slot >= 0
       && (HERMITE_INTEGRATION & (1 << nd.fl_type)) && src.mass > 0)
    {
        k_gh = hermite_ghost_lookup(ctx.hermite.ghost, ctx.hermite.n_ghost, ctx.hermite.foreign_leaf_id[nd.fl_slot]);
        if(k_gh >= 0) {
            src.dr = ctx.hermite.ghost[k_gh].pos - in.open.pos;
            gravity_box_nearest_image(src.dr[0], src.dr[1], src.dr[2], -1);
            src.r2 = src.dr.norm_sq();
#if defined(SINK_DYNFRICTION_FROMTREE) || defined(COMPUTE_JERK_IN_GRAVTREE)
            src.dv = ctx.hermite.ghost[k_gh].vel - in.vel;
#endif
#ifdef STELLAR_DILATION_LOCAL_FRAME
            if(in.open.ptype == 4 && src.ptype_sec == 4) {
                src.stellar_velocity = ctx.hermite.ghost[k_gh].vel;
#ifdef BOX_SHEARING
                NGB_SHEARBOX_BOUNDARY_VELCORR_(in.open.pos, ctx.hermite.ghost[k_gh].pos, src.stellar_velocity, -1);
#endif
            }
#endif
        }
    }
#endif
#ifdef SINK_DYNFRICTION_FROMTREE
    {
        long np = tree_soa->N_part[idx];
        src.m_j_eff_for_df = (np > 0) ? (src.mass / (double)np) : 0.0;
    }
#endif
#ifdef GRAVTREE_CALCULATE_GAS_MASS_IN_NODE
    pl.gasmass = tree_soa->gasmass[idx];
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    pl.dustmass = tree_soa->dustmass[idx];
#endif
#ifdef RT_USE_GRAVTREE
    /* Load node stellar luminosity only for valid gas targets (mirrors forcetree.cc; the RT
     * accumulation is gated the same way). */
    {int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {pl.mass_stellarlum[kf]=0.0;}}
    pl.d_stellarlum = {};
#ifdef CHIMES_STELLAR_FLUXES
    {int kc; for(kc=0; kc<CHIMES_LOCAL_UV_NBINS; kc++) {pl.chimes_mass_stellarlum_G0[kc]=0; pl.chimes_mass_stellarlum_ion[kc]=0;}}
#endif
#ifdef SINK_PHOTONMOMENTUM
    pl.mass_sinklumwt_forradfb = 0.0;
#endif
    {
        volatile int valid_gas_particle_for_rt = in.valid_gas_particle_for_rt;
        if(valid_gas_particle_for_rt)
        {
            int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {
                pl.mass_stellarlum[kf] = tree_soa->stellar_lum[idx * N_RT_FREQ_BINS + kf];
            }
#ifdef CHIMES_STELLAR_FLUXES
            for(kf=0; kf<CHIMES_LOCAL_UV_NBINS; kf++) {
                pl.chimes_mass_stellarlum_G0[kf] = tree_soa->chimes_stellar_lum_G0[(long)idx * CHIMES_LOCAL_UV_NBINS + kf];
                pl.chimes_mass_stellarlum_ion[kf] = tree_soa->chimes_stellar_lum_ion[(long)idx * CHIMES_LOCAL_UV_NBINS + kf];
            }
#endif
#ifdef RT_SEPARATELY_TRACK_LUMPOS
            pl.d_stellarlum[0] = nd.motion.rt_s_[0] - in.open.pos[0];
            pl.d_stellarlum[1] = nd.motion.rt_s_[1] - in.open.pos[1];
            pl.d_stellarlum[2] = nd.motion.rt_s_[2] - in.open.pos[2];
            gravity_box_nearest_image(pl.d_stellarlum[0], pl.d_stellarlum[1], pl.d_stellarlum[2], -1);
#else
            pl.d_stellarlum = src.dr;
#endif
#ifdef SINK_PHOTONMOMENTUM
            /* node-aggregated sink angle-weighted luminosity (shared formula helper) */
            pl.mass_sinklumwt_forradfb = grav_sink_fb_angleweight((double) tree_soa->sink_lum[idx],
                                                                  (double) tree_soa->sink_lum_grad[idx][0], (double) tree_soa->sink_lum_grad[idx][1], (double) tree_soa->sink_lum_grad[idx][2],
                                                                  pl.d_stellarlum[0], pl.d_stellarlum[1], pl.d_stellarlum[2]);
#endif
        }
    }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    /* node-aggregated CR injection (mirrors forcetree.cc) */
    pl.cr_injection = (double) tree_soa->cr_injection[idx];
#endif
    /* Node-side sink distance + timestepping accumulators via the shared helper
     * (gravtree_force_kernel.h) -- CPU-walk semantics verbatim. The sink_vel/sink_acc
     * SoA fields are populated from Nodes[] by gpu_pseudo_update + gpu_moment_refresh. */
#ifdef SINK_CALC_DISTANCES
#ifdef SPECIAL_POINT_WEIGHTED_MOTION
    {
        Vec3<double> node_vs = Vec3<double>{(double)nd.motion.vs_[0], (double)nd.motion.vs_[1], (double)nd.motion.vs_[2]};
        grav_sink_prox_node_specialweighted(src.r2, node_vs, in.open.ptype, optional_sums.sink_prox);
    }
#endif
    if(tree_soa->sink_mass[idx] > 0)
    {
        Vec3<double> sink_dr;
#ifdef SINK_NODE_MOTION_TRACKED
        for(int k = 0; k < 3; k++) {sink_dr[k] = nd.motion.sink_pos_[k] - in.open.pos[k];}   /* moves with its sinks: at the walk time */
#else
        for(int k = 0; k < 3; k++) {sink_dr[k] = tree_soa->sink_pos[idx][k] - in.open.pos[k];}   /* not moved between builds */
#endif
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
        if(k_gh >= 0) {sink_dr = ctx.hermite.ghost[k_gh].pos - in.open.pos;}   /* the singleton sink IS the leaf: same state as the force */
#endif
        gravity_box_nearest_image(sink_dr[0], sink_dr[1], sink_dr[2], -1);
        grav_sink_prox_target_t prox_target = {}; prox_target.ptype = in.open.ptype; prox_target.pmass = in.pmass; prox_target.soft = in.open.soft;
#if defined(SINGLE_STAR_TIMESTEPPING)
        prox_target.vel = in.vel;
#endif
        grav_sink_prox_node_src_t prox_src = {}; prox_src.sink_mass = (double) tree_soa->sink_mass[idx];
#if defined(SINGLE_STAR_FIND_BINARIES)
        prox_src.n_sink = (int) tree_soa->N_SINK[idx];
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) || defined(SPECIAL_POINT_MOTION)
        prox_src.motion.vel = Vec3<double>{(double)nd.motion.sink_vel_[0], (double)nd.motion.sink_vel_[1], (double)nd.motion.sink_vel_[2]};
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
        if(k_gh >= 0) {prox_src.motion.vel = ctx.hermite.ghost[k_gh].vel;}
#endif
#endif
#if defined(SPECIAL_POINT_MOTION)
        prox_src.motion.acc = tree_soa->sink_acc[idx];
#endif
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
        prox_src.motion.max_feedback_vel = tree_soa->MaxFeedbackVel[idx];
#endif
        grav_sink_prox_node_accumulate(src.r2, sink_dr, prox_src, prox_target, optional_sums.sink_prox);
    }
#endif /* SINK_CALC_DISTANCES */

    gpu_grav_evaluate_pair(ctx, in, core, pair, optional_sums, src, pl);
}

/* Write a completed member's outputs to P_dev / CellP_dev (the host scatter loop in
 * gpu_gravtree_walk_primary copies them to P[] / CellP[]) and return the three the
 * caller collects directly. Mirrors forcetree.cc (mode=0). */
static KOKKOS_INLINE_FUNCTION void
gpu_grav_member_finish(const gpu_grav_walk_ctx_t &ctx, const gpu_grav_member_inputs_t &in, const grav_pair_core_acc_t &core, const grav_pair_optional_acc_t &pair, const gpu_grav_member_optional_sums_t &optional, Vec3<double> &acc_out, int &ninter_out, double &pot_out)
{
    struct particle_data *P_dev = ctx.P_dev; const int target = in.target;
#ifdef STELLAR_DILATION_LOCAL_FRAME
    grav_publish_stellar_frame(target, P_dev, in.tgt.h, core, pair);
#endif
#ifdef RT_USE_GRAVTREE
    struct gas_cell_data *CellP_dev = ctx.CellP_dev;
    volatile int valid_gas_particle_for_rt = in.valid_gas_particle_for_rt;   /* nvc++ miscompiles raw boolean gates in device code */
#endif
#ifdef RT_USE_TREECOL_FOR_NH
    {int k; for(k=0; k<RT_USE_TREECOL_FOR_NH; k++) {P_dev[target].ColumnDensityBins[k] = optional.treecol_angular_bins[k];}}
#endif
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
    if(in.open.ptype == 0) {for(int kp = 0; kp < TREECOL_PIXELS_N; kp++) {ctx.CellP_dev[target].TreeColDustColumn[kp] = (float) optional.treecol_pixel_column[kp];}}
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
    P_dev[target].MencInRcrit = optional.m_enc_in_rcrit;
#endif
#ifdef RT_USE_GRAVTREE
#ifdef RT_OTVET
    if(valid_gas_particle_for_rt) {
        int k; for(k=0; k<N_RT_FREQ_BINS; k++) {CellP_dev[target].ET[k] = optional.RT_ET[k];}
    } else if(in.open.ptype == 0) {
        int k; for(k=0; k<N_RT_FREQ_BINS; k++) {CellP_dev[target].ET[k] = {};}
    }
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
    if(valid_gas_particle_for_rt) {
        CellP_dev[target].Rad_Flux_UV  = optional.incident_flux_uv;
        CellP_dev[target].Rad_Flux_EUV = optional.incident_flux_euv;
    }
#endif
#ifdef CHIMES_STELLAR_FLUXES
    if(valid_gas_particle_for_rt) {
        int kc; for(kc=0; kc<CHIMES_LOCAL_UV_NBINS; kc++) {
            CellP_dev[target].Chimes_G0[kc]          = optional.chimes_flux_G0[kc];
            CellP_dev[target].Chimes_fluxPhotIon[kc] = optional.chimes_flux_ion[kc];
        }
    }
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
    if(valid_gas_particle_for_rt) {
        int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {CellP_dev[target].Rad_E_gamma[kf] = optional.Rad_E_gamma[kf];}
    }
#endif
#ifdef SINK_COMPTON_HEATING
    if(valid_gas_particle_for_rt) {
        CellP_dev[target].Rad_Flux_AGN = optional.incident_flux_agn;
    }
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
    if(valid_gas_particle_for_rt) {
        int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {CellP_dev[target].Rad_Flux[kf] = optional.Rad_Flux[kf];}
    }
#endif
#endif /* RT_USE_GRAVTREE */
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    if(in.open.ptype == 0) {ctx.CellP_dev[target].SubGrid_CosmicRayEnergyDensity = optional.SubGrid_CosmicRayEnergyDensity;}
#endif
#ifdef SINK_CALC_DISTANCES
    P_dev[target].Min_Distance_to_Sink = sqrt(optional.sink_prox.Min_Distance_to_Sink2);
    P_dev[target].Min_xyz_to_Sink = optional.sink_prox.Min_xyz_to_Sink;
#ifdef SINGLE_STAR_FIND_BINARIES
    P_dev[target].is_in_a_binary = 0;
    P_dev[target].Min_Sink_OrbitalTime = optional.sink_prox.Min_Sink_OrbitalTime;
    if(optional.sink_prox.Min_Sink_OrbitalTime < MAX_REAL_NUMBER) {
        P_dev[target].is_in_a_binary = 1;
        P_dev[target].comp_Mass = optional.sink_prox.comp_Mass;
        P_dev[target].comp_dx = optional.sink_prox.comp_dx;
        P_dev[target].comp_dv = optional.sink_prox.comp_dv;
    }
#endif
#ifdef SINGLE_STAR_TIMESTEPPING
    P_dev[target].Min_Sink_Approach_Time = sqrt(optional.sink_prox.Min_Sink_Approach_Time);
    P_dev[target].Min_Sink_Freefall_time = sqrt(sqrt(optional.sink_prox.Min_Sink_Freefall_time) / All.G);
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
    P_dev[target].Min_Sink_FeedbackTime = sqrt(optional.sink_prox.Min_Sink_FeedbackTime);
#endif
#endif
#endif /* SINK_CALC_DISTANCES */
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
    P_dev[target].tidal_tensorps = pair.tidal_tensorps;
#endif
#ifdef COMPUTE_JERK_IN_GRAVTREE
    P_dev[target].GravJerk = pair.jerk;
#endif
#ifdef COUNT_MASS_IN_GRAVTREE
    P_dev[target].TreeMass = optional.tree_mass;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
    P_dev[target].tidal_zeta = (MyFloat) pair.tidal_zeta;
#endif
#ifdef SPECIAL_POINT_MOTION
    P_dev[target].vel_of_nearest_special = Vec3<MyFloat>{(MyFloat)optional.sink_prox.vel_of_nearest_special[0],
                                                         (MyFloat)optional.sink_prox.vel_of_nearest_special[1],
                                                         (MyFloat)optional.sink_prox.vel_of_nearest_special[2]};
    P_dev[target].acc_of_nearest_special = Vec3<MyFloat>{(MyFloat)optional.sink_prox.acc_of_nearest_special[0],
                                                         (MyFloat)optional.sink_prox.acc_of_nearest_special[1],
                                                         (MyFloat)optional.sink_prox.acc_of_nearest_special[2]};
#ifdef SPECIAL_POINT_WEIGHTED_MOTION
    P_dev[target].weight_sum_for_special_point_smoothing = (MyFloat) optional.sink_prox.weight_sum_for_special_point_smoothing;
#endif
#endif
    acc_out = core.acc;
    ninter_out = core.ninter;
    pot_out = core.pot;
}

/* -------------------------------------------------------------------------
 * gpu_gravtree_walk_one -- the walk for a single target: the units above composed
 * with each accepted element evaluated at encounter.
 *
 * The target's inputs, core sums and payload sums are the walk's own; its pair-optional sums (tidal
 * tensor, jerk, tidal-zeta) live wherever the caller keeps them -- a local in the range launch, the
 * lane's slot of team scratch in the team launch.
 *
 * Returns 1 on success (outputs written), 0 on failure (pseudo-particle hit; host runs the CPU walk
 * for this target), or -1 when max_steps > 0 and the walk exceeded its per-target step cap (nothing
 * written to P_dev/CellP_dev; caller hands the target off to a cooperative team). Every source is
 * read at the walk time without being drifted (the leaf and node loads above). Mirrors force_treeevaluate().
 * ---------------------------------------------------------------------- */
static KOKKOS_INLINE_FUNCTION int
gpu_gravtree_walk_one(const gpu_grav_walk_ctx_t &ctx, int target, grav_pair_optional_acc_t &pair,
                      Vec3<double> &acc_out, int &ninter_out, double &pot_out, int max_steps = 0)
{
    gpu_grav_member_inputs_t in;
    grav_pair_core_acc_t core;
    gpu_grav_member_optional_sums_t optional;
    grav_pair_core_acc_init(core);
    grav_pair_optional_acc_init(pair);
    gpu_grav_member_optional_sums_init(optional);
    if(!gpu_grav_member_inputs_init(ctx, target, in)) {acc_out = Vec3<double>{0,0,0}; ninter_out = 0; pot_out = 0.0; return 1;}
    const struct gpu_gravity_tree_soa_t *tree_soa = &ctx.tree_soa;
    const int treeBase = ctx.treeBase, treeParticleSlots = ctx.treeParticleSlots;
    const int pseudo_start = treeBase + ctx.maxNodes + ctx.maxForeignNodes;   /* foreign-node range below the pseudos */

    int no = treeBase;   /* root */
    int steps = 0;
    while(no >= 0)
    {
        if(max_steps > 0 && ++steps > max_steps) {return -1;}
        if(no >= treeParticleSlots && no < treeBase) {return 0;} /* gap: malformed tree -- defer; the CPU walk's guard stops loudly */
        if(no < treeParticleSlots) /* particle leaf */
        {
            if(gpu_grav_leaf_member_accepts(ctx, no, in.open)) {gpu_grav_evaluate_leaf(ctx, no, in, core, pair, optional);}
            no = tree_soa->nextnode_aux[no];
            continue;
        }
        if(no >= pseudo_start) {return 0;} /* pseudo-particle -- remote: host runs the CPU walk for this target */

        gpu_grav_node_prelude_t nd;
        const gpu_grav_node_step_t step = gpu_grav_node_prelude(ctx, no, nd);
        if(step == GPU_GRAV_NODE_SKIP_TO_SIBLING) {no = nd.sibling; continue;}
        if(step == GPU_GRAV_NODE_DESCEND) {no = nd.nextnode; continue;}
        Vec3<MyFloat> s_node; MyFloat mass_node; Vec3<double> dr; double r2;
        if(!gpu_grav_node_member_geometry(ctx, nd, in.open, s_node, mass_node, dr, r2)) {no = nd.sibling; continue;} /* pure-star node, star target */
        int note;
        const gravtree_open_t pred = gpu_grav_node_member_decide(ctx, nd, in.open, mass_node, r2, note);
        if(note != GPU_GRAV_NOTE_NONE) {
            if(note == GPU_GRAV_NOTE_TRUNCATED) {gpu_grav_record_shortfall_node(no);}
            gpu_grav_note_commit(1, (note == GPU_GRAV_NOTE_UNSHIPPABLE) ? 1 : 0);
        }
        if(pred == GRAV_SKIP_NODE) {no = nd.sibling; continue;}
        if(pred == GRAV_OPEN_NODE) {no = nd.nextnode; continue;}
        gpu_grav_evaluate_node(ctx, nd, in, core, pair, optional, s_node, mass_node, dr, r2);
        no = nd.sibling;
    }

    gpu_grav_member_finish(ctx, in, core, pair, optional, acc_out, ninter_out, pot_out);
    return 1;
}


#ifdef GRAV_PAIR_HAS_OPTIONAL_ACC
static_assert(!std::is_empty<grav_pair_optional_acc_t>::value, "GRAV_PAIR_HAS_OPTIONAL_ACC must match grav_pair_optional_acc_t");
/* The single-target walk launched as teams: one target per lane, each lane walking the tree on its
 * own exactly as above, with its pair-optional sums (tidal tensor, jerk, tidal-zeta) in its own slot
 * of team scratch rather than in thread-private memory, which on a device spills to scratch once the
 * walk's registers are full.  Only that group goes to the slot: it is the one every pair evaluation
 * updates, and the slots of a team must stay small enough not to cap how many teams are resident.
 * No lane reads another lane's slot, so there is no barrier, fold or atomic; lanes past the last
 * target in the final team simply return. */
#define GRAV_FLAT_TEAM_SIZE 64
struct GravFlatTeamWalk {
    gpu_grav_walk_ctx_t ctx;
    const int *d_idx, *d_pos; int num_active; int filter_status; int max_steps;
    Vec3<double> *d_acc; int *d_ninter; double *d_pot; int *d_failed; int *d_strag_count;
    KOKKOS_INLINE_FUNCTION void operator()(const Kokkos::TeamPolicy<>::member_type &team) const
    {
        grav_pair_optional_acc_t *slots = (grav_pair_optional_acc_t *)
            team.team_scratch(0).get_shmem((size_t) team.team_size() * sizeof(grav_pair_optional_acc_t));
        const int k = team.league_rank() * team.team_size() + team.team_rank();
        if(k >= num_active) {return;}
        const int a = d_pos ? d_pos[k] : k;
        if(filter_status && d_failed[a] != filter_status) {return;}
        Vec3<double> acc; int ninter; double pot;
        const int ok = gpu_gravtree_walk_one(ctx, d_idx[a], slots[team.team_rank()], acc, ninter, pot, max_steps);
        if(ok == 1) {
            d_acc[a] = acc; d_ninter[a] = ninter; d_pot[a] = pot; d_failed[a] = 0;
        } else if(ok < 0) {
            d_failed[a] = 2;   /* straggler: exceeded step cap; hand off to cooperative teams */
            if(d_strag_count) {Kokkos::atomic_inc(d_strag_count);}
        } else {
            d_failed[a] = 1;   /* met a pseudo-particle */
        }
    }
};

/* Launch the team form. Returns the team size it ran with, or 0 when this backend cannot hold the
 * team's slots, in which case nothing ran and the caller takes the range launch instead; team_max_out
 * is the largest team the backend allows with those slots either way. */
static int gpu_gravtree_walk_flat_teams(const gpu_grav_walk_ctx_t &ctx, const int *d_idx, const int *d_pos,
                                        int num_active, int filter_status, int max_steps, Vec3<double> *d_acc, int *d_ninter, double *d_pot, int *d_failed,
                                        int *d_strag_count, int &team_max_out)
{
    GravFlatTeamWalk f;
    f.ctx = ctx; f.d_idx = d_idx; f.d_pos = d_pos; f.num_active = num_active; f.filter_status = filter_status; f.max_steps = max_steps;
    f.d_acc = d_acc; f.d_ninter = d_ninter; f.d_pot = d_pot; f.d_failed = d_failed; f.d_strag_count = d_strag_count;
    const int team = GRAV_FLAT_TEAM_SIZE;
    const size_t slot_bytes = (size_t) team * sizeof(grav_pair_optional_acc_t);
    Kokkos::TeamPolicy<> probe(1, 1, 1);
    probe.set_scratch_size(0, Kokkos::PerTeam(slot_bytes));
    team_max_out = probe.team_size_max(f, Kokkos::ParallelForTag());
    if(team_max_out < team) {return 0;}
    const int league = (num_active + team - 1) / team;
    if(league <= 0) {return team;}
    Kokkos::TeamPolicy<> policy(league, team, 1);
    policy.set_scratch_size(0, Kokkos::PerTeam(slot_bytes));
    Kokkos::parallel_for("gravtree_walk_primary_teams", policy, f);
    Kokkos::fence();
    gizmo_gpu_check_last_error("gravtree_walk_primary_teams", league);
    return team;
}
#else
static_assert(std::is_empty<grav_pair_optional_acc_t>::value, "GRAV_PAIR_HAS_OPTIONAL_ACC must match grav_pair_optional_acc_t");
/* The same sums without the pair member: the two must be the same size.  Not the sum of the members'
 * sizes, which an empty optional group (itself one byte, padded) never satisfies. */
struct gpu_grav_member_sums_without_pair_t {grav_pair_core_acc_t core; gpu_grav_member_optional_sums_t optional;};
static_assert(sizeof(gpu_grav_member_sums_t) == sizeof(gpu_grav_member_sums_without_pair_t),
              "an empty pair-optional group must take no space in the member sums (the packet engine sizes its scratch from them)");
#endif


/* -------------------------------------------------------------------------
 * The packet engine: one team of threads walks the tree once for a packet of
 * up to q_dev adjacent targets and evaluates every member's forces.
 *
 * Member m is thread m (m < q_eff). It publishes its opening inputs to team
 * scratch, where the walker reads them. Its full inputs and its sums are held in
 * registers exactly as the single-target walk does, or, under a policy with
 * sums_in_scratch, in team scratch: the inputs published once and read in place by
 * every lane evaluating the member, the sums in each lane's own slot, with the core
 * taken into registers only for one evaluation pass. The traversal is shared: the walker
 * carries one work item -- the next index, the first index NOT in the item, and
 * the members still taking part -- and at every node each member in the item
 * applies its own opening decision. Members that accept or skip a node the packet
 * then descends are absent from that subtree; they re-join through the
 * continuation (sibling, exit, mask) the walker stores when it descends, on its
 * bounded local stack or, when that is full, on the team frontier. Accepted
 * elements go to a bounded record chunk with the mask of the members that
 * accepted them; whenever it fills, and once more when the traversal ends, every
 * member evaluates its own records in append order through the same load and
 * evaluate units as the single-target walk. With one walker the traversal is that
 * walk's depth-first order, so each member's records are the sequence its own
 * walk would have accumulated, in the same order.
 *
 * A packet that meets a pseudo-particle, or a malformed index, or that has no room
 * left for a continuation, fails as a whole: nothing is written for any member. Its
 * members are then walked one at a time by the single-target device walk, which
 * leaves to the host loop exactly the targets that meet the pseudo-particle
 * themselves, as the flat route does. The packet's import notes are held in
 * scratch and counted only when it succeeds.
 *
 * Everything a team holds is in its level-0 scratch, sized for the launch shape
 * in one place (gpu_grav_packet_scratch_plan) so the legality check sees the whole
 * request; nothing here is sized by the configured packet size or by the tree.
 * ---------------------------------------------------------------------- */

#define GRAV_PACKET_Q_DEV_MAX 256               /* members per packet on the device; a larger configured packet size is walked as several packets */
#define GRAV_PACKET_LOCAL_STACK 16              /* continuations a walker keeps itself; the oldest moves to the frontier when full */

struct gpu_grav_packet_scratch_plan_t {
    size_t open_inputs, member_inputs, lane_sums, frontier, frontier_masks, records, record_masks, local, local_masks, walker_masks, counters, bytes;
};

/* The scratch a team needs for one launch shape: q_dev members, team_size threads,
 * a frontier of frontier_cap items, a chunk of chunk_cap records and a per-walker
 * continuation stack local_stack deep.
 *
 * The frontier is the caller's: only several walkers share continuations, so a single-walker
 * team asks for none.  Zero leaves the region empty rather than merely unused -- the scratch
 * request is what team_size_max is asked about, so an unused region is a real cost in
 * occupancy, not just in bytes. */
static struct gpu_grav_packet_scratch_plan_t
gpu_grav_packet_scratch_plan(int q_dev, int mask_words, int team_size, int frontier_cap, int chunk_cap, int local_stack, int shares_member_state, int sums_in_scratch)
{
    static_assert(alignof(gpu_grav_member_sums_t) <= 16,
                  "overlaying the post-walk fold buffer at scratch offset 0 requires <= 16-byte alignment");
    struct gpu_grav_packet_scratch_plan_t p;
    DevicePacketScratchLayout layout;
    p.open_inputs    = layout.take((size_t) q_dev * sizeof(gpu_grav_open_inputs_t), alignof(gpu_grav_open_inputs_t));
    /* a flavour whose whole team evaluates, or that keeps its sums in scratch, publishes each member's
       full inputs, which every lane working on that member reads.  When sums live in scratch throughout
       the walk (sums_in_scratch), lane_sums needs its own non-overlapping region; when sums stay in
       registers and team scratch is only needed for the final post-walk fold (!sums_in_scratch &&
       shares_member_state), the fold overlays the dead walk scratch at offset 0 using <= team_size/2
       slots, roughly halving dynamic shared memory and raising SM occupancy. */
    p.member_inputs  = layout.take(shares_member_state ? (size_t) q_dev * sizeof(gpu_grav_member_inputs_t) : 0, alignof(gpu_grav_member_inputs_t));
    p.lane_sums      = sums_in_scratch ? layout.take((size_t) team_size * sizeof(gpu_grav_member_sums_t), alignof(gpu_grav_member_sums_t)) : 0;
    p.frontier       = layout.take((size_t) frontier_cap * sizeof(device_packet_item_t), alignof(device_packet_item_t));
    p.frontier_masks = layout.take((size_t) frontier_cap * mask_words * sizeof(device_packet_mask_word_t), alignof(device_packet_mask_word_t));
    p.records        = layout.take((size_t) chunk_cap * sizeof(grav_walk_record_t), alignof(grav_walk_record_t));
    p.record_masks   = layout.take((size_t) chunk_cap * mask_words * sizeof(device_packet_mask_word_t), alignof(device_packet_mask_word_t));
    p.local          = layout.take((size_t) team_size * local_stack * sizeof(device_packet_item_t), alignof(device_packet_item_t));
    p.local_masks    = layout.take((size_t) team_size * local_stack * mask_words * sizeof(device_packet_mask_word_t), alignof(device_packet_mask_word_t));
    p.walker_masks   = layout.take((size_t) team_size * 3 * mask_words * sizeof(device_packet_mask_word_t), alignof(device_packet_mask_word_t));   /* a walker's item mask + its two scratch masks */
    p.counters       = layout.take(DEVICE_PACKET_COUNTER_SLOTS * sizeof(int), alignof(long long));
    const size_t fold_bytes = (!sums_in_scratch && shares_member_state)
                                  ? ((size_t) (team_size / 2) * sizeof(gpu_grav_member_sums_t))
                                  : 0;
    p.bytes = (layout.bytes > fold_bytes) ? layout.bytes : fold_bytes;
    return p;
}

/* Why a packet gave itself up.  These are NOT interchangeable, which is the whole reason they
 * are counted apart: meeting a pseudo-particle is the design working (the host owns those
 * targets), while running out of room for a continuation is the engine hitting its own budget on
 * a divergent traversal -- correctness is safe either way, but the second is a PERFORMANCE CLIFF
 * in exactly the deep clustered subtrees this engine exists to speed up, and a single total would
 * bury it under the ordinary pseudo replays. A malformed index is a broken tree. */
enum {
    GRAV_PACKET_FAIL_NONE = 0,
    GRAV_PACKET_FAIL_MALFORMED_INDEX,    /* an index in the gap between particle slots and the node base */
    GRAV_PACKET_FAIL_PSEUDO,             /* a pseudo-particle: the host walks every member */
    GRAV_PACKET_FAIL_NO_CONTINUATION,    /* local stack and frontier both full */
    GRAV_PACKET_FAIL_RECORD_UNUSABLE,    /* a record the flush could not reproduce */
    GRAV_PACKET_FAIL_NO_PROGRESS,        /* a round in which no walker advanced and none was waiting on the chunk */
    GRAV_PACKET_FAIL_REASONS
};

/* The gravity walk's own team counters, after the traversal's (mesh/device_packet_walk.h). */
enum {
    GRAV_PACKET_CTR_NOTE_INCOMPLETE = DEVICE_PACKET_CTR_CLIENT_BASE,   /* import-completeness notes, held until success */
    GRAV_PACKET_CTR_NOTE_UNSHIPPABLE,
    GRAV_PACKET_CTR_COUNT
};
static_assert(GRAV_PACKET_CTR_COUNT <= DEVICE_PACKET_COUNTER_SLOTS,
              "the gravity walk's counters must fit the team's counter block");

/* What a walker does when it reaches a node or a leaf: the per-node decision, and what
 * becomes of the elements that decision accepts.
 *
 * The traversal itself -- the (no, exit, mask) work item, the local LIFO and the frontier, the
 * give-up accounting -- is the same whatever is being decided, so it lives in
 * mesh/device_packet_walk.h, written for any tree walk to use, and the flavour is a template
 * parameter of the engine below.  One engine with a flavour parameter rather than one walk per
 * flavour is what stops a second device traversal growing up beside this one with its own copy of
 * the periodic-wrap convention and its own rule for which index classes a walk may follow
 * (mesh/device_tree_walk.h states the same invariant for the neighbour walk).
 *
 * A flavour returns YIELD to stop the walker for this round with its item intact; the engine
 * resumes at the same node afterwards, which is why a decision must be reproducible rather than
 * consumed.  CONTINUE means the walker advances as the traversal says.
 */
enum gpu_grav_packet_step_t {
    GRAV_PACKET_STEP_CONTINUE = 0,
    GRAV_PACKET_STEP_YIELD          /* chunk full, or the packet gave up; the engine returns */
};

/* The masked flavour: every member judges every node for
 * itself, and the elements it accepts are reserved in the record chunk for the member-major
 * flush.  Bitwise per member against the single-target walk at n_walkers = 1. */
struct GravPacketMaskedPolicy {
    /* One thread per member evaluates that member's records; see GravPacketMaskedTeamPolicy for the
       flavour that spreads them over a team wider than the packet. */
    static constexpr bool team_evaluates   = false;
    /* Where a member's inputs and a lane's sums live: in team scratch when the pair group carries the
       tidal tensor and the jerk, whose per-member state otherwise spills from registers to slower
       thread-private memory; in registers otherwise, which measured faster for the smaller state.
       Compile-time, for the layout reason given at GravPacketMaskedTeamPolicy. */
    static constexpr bool sums_in_scratch  = grav_pair_carries_tidal_tensor_and_jerk;
    /* Compile-time so the walker's ring index stays a mask rather than a division. */
    static constexpr int  local_stack      = GRAV_PACKET_LOCAL_STACK;
    /* Members share one traversal and then evaluate its records in parallel, so the packet is
       what makes that sharing worth having: the configured size. */
    static constexpr int  packet_size      = TREE_QUERY_PACKET_SIZE;

    /* Which members take this particle leaf, and the record that the flush evaluates. */
    template <class Engine>
    KOKKOS_INLINE_FUNCTION gpu_grav_packet_step_t
    visit_leaf(const Engine &e, int no, const gpu_grav_open_inputs_t *open,
               const device_packet_mask_word_t *mask, device_packet_mask_word_t *accept_mask,
               int *ctr, grav_walk_record_t *records, device_packet_mask_word_t *rmasks) const
    {
        const int W = e.trav.mask_words;
        device_packet_mask_clear(accept_mask, W);
        for(int m = 0; m < e.q_dev; m++) {
            if(!device_packet_mask_test(mask, m)) {continue;}
            if(gpu_grav_leaf_member_accepts(e.ctx, no, open[m])) {device_packet_mask_set(accept_mask, m);}
        }
        if(!device_packet_mask_any(accept_mask, W)) {return GRAV_PACKET_STEP_CONTINUE;}
        const int r = e.trav.record_reserve(ctr);
        if(r < 0) {return GRAV_PACKET_STEP_YIELD;}   /* chunk full: the flush follows; resume here */
        records[r].no = no; records[r].kind = GRAV_NODE_LOCAL; records[r].leaf_tag = LET_LEAF_TAG_NODE;
        device_packet_mask_copy(rmasks + (size_t) r * W, accept_mask, W);
        return GRAV_PACKET_STEP_CONTINUE;
    }

    /* Which members accept this node's multipole and which must descend into it, and the record
     * for the accepting ones.  `open_mask` is the engine's: it decides the continuation from it. */
    template <class Engine>
    KOKKOS_INLINE_FUNCTION gpu_grav_packet_step_t
    visit_node(const Engine &e, int no, const gpu_grav_node_prelude_t &nd, const gpu_grav_open_inputs_t *open,
               const device_packet_mask_word_t *mask, device_packet_mask_word_t *accept_mask,
               device_packet_mask_word_t *open_mask, int *ctr, grav_walk_record_t *records,
               device_packet_mask_word_t *rmasks, int &n_note, int &n_unship, int &has_trunc) const
    {
        const int W = e.trav.mask_words;
        device_packet_mask_clear(accept_mask, W); device_packet_mask_clear(open_mask, W);
        n_note = 0; n_unship = 0; has_trunc = 0;
        for(int m = 0; m < e.q_dev; m++) {
            if(!device_packet_mask_test(mask, m)) {continue;}
            Vec3<MyFloat> s_node; MyFloat mass_node; Vec3<double> dr; double r2;
            if(!gpu_grav_node_member_geometry(e.ctx, nd, open[m], s_node, mass_node, dr, r2)) {continue;}   /* a star member is done with a pure-star node */
            int note;
            const gravtree_open_t pred = gpu_grav_node_member_decide(e.ctx, nd, open[m], mass_node, r2, note);
            if(note != GPU_GRAV_NOTE_NONE) {
                n_note++;
                if(note == GPU_GRAV_NOTE_TRUNCATED) {has_trunc = 1;}
                if(note == GPU_GRAV_NOTE_UNSHIPPABLE) {n_unship++;}
            }
            if(pred == GRAV_SKIP_NODE) {continue;}
            if(pred == GRAV_OPEN_NODE) {device_packet_mask_set(open_mask, m); continue;}
            device_packet_mask_set(accept_mask, m);
        }
        if(device_packet_mask_any(accept_mask, W)) {
            const int r = e.trav.record_reserve(ctr);
            if(r < 0) {return GRAV_PACKET_STEP_YIELD;}   /* chunk full: resume at this node after the flush (its decisions are re-made identically) */
            records[r].no = no; records[r].kind = nd.node_kind; records[r].leaf_tag = nd.fl_tag;
            device_packet_mask_copy(rmasks + (size_t) r * W, accept_mask, W);
        }
        return GRAV_PACKET_STEP_CONTINUE;
    }
};

/* The same decisions and records, for a team WIDER than its packet (the cooperative schedule):
 * once the chunk is full every thread evaluates, the team divided into one group of lanes per
 * member, each lane holding a partial sum that is folded into the member's first lane when the
 * packet commits.
 *
 * It is a separate flavour, not a runtime switch, so that each schedule is compiled for the work it
 * actually does: a team of one thread per member never folds (with its sums in scratch it still
 * publishes its inputs and keeps a slot per thread), and the fold's code changes how the compiler lays
 * out the member state for the WHOLE kernel (one kernel serving both schedules ran a quarter slower per call
 * at large N under the FIRE physics). */
struct GravPacketMaskedTeamPolicy : GravPacketMaskedPolicy {
    static constexpr bool team_evaluates = true;
    /* Cooperative teams back up each walker's local ring with a shared frontier,
     * so a 4-deep local stack keeps total team scratch under 32 KiB (allowing
     * 2 resident teams per 64 KiB CU/SM) while overflowing excess continuations
     * directly to idle walkers via the full frontier. */
    static constexpr int  local_stack    = 4;
};

/* Single-target cooperative team policy (packet_size = 1): used when flat stragglers are sparse
 * enough that every straggler gets its own full cooperative team without union-bloat across
 * spatially distant compacted stragglers. */
struct GravPacketSingleTeamPolicy : GravPacketMaskedTeamPolicy {
    static constexpr int packet_size = 1;
};

template <class Policy>
struct GpuGravPacketWalk {
    using TeamMember = Kokkos::TeamPolicy<>::member_type;
    /* Member inputs published to team scratch: needed by a team whose lanes share a member's
       evaluation, and by a policy that keeps its sums out of registers (which also allocates one
       slot of sums per thread; register-sums team policies instead overlay <= team_size/2 post-walk
       fold slots at scratch offset 0). */
    static constexpr bool shares_member_state = Policy::team_evaluates || Policy::sums_in_scratch;
    gpu_grav_walk_ctx_t ctx;
    const int *d_idx;   /* candidates in ActiveParticleList order */
    int n_cand, q_dev;
    /* The shared traversal state: walkers, steps per round, frontier and chunk capacities, mask words.
     *
     * n_walkers = 1 is the single-walker traversal: the frontier publishes on the push and pops
     * from its top, which is depth-first order and bitwise against the single-target walk.
     * n_walkers = T is the cooperative traversal -- every thread walks, and an opened subtree is
     * offered to the others through the frontier.  Members are still threads 0..q_eff-1, so a wide
     * team with a narrow packet is a team where most threads only traverse, which is the shape a
     * step with few targets and a deep tree wants.  steps_per_round is a column of the launch table,
     * not a knob. */
    DevicePacketTraversal<Policy::local_stack> trav;
    struct gpu_grav_packet_scratch_plan_t plan;
    Vec3<double> *d_acc; int *d_ninter; double *d_pot; int *d_failed;
    int *d_fail_by_reason;   /* [GRAV_PACKET_FAIL_REASONS] packets given up, by reason */
    /* The flavour, by value; it carries no state, only the per-node decisions. */
    Policy policy;

    /* One member's evaluation of a recorded element: the leaf through the P_dev adapter,
     * a node re-derived from its index through the same prelude and geometry the walker
     * used (the same statements, so the same values), then the shared evaluation. */
    /* Returns 1 when the element was evaluated, 0 when the record cannot be reproduced.
     *
     * A record's accept mask is built only from members whose prelude reached the decision and
     * whose geometry resolved, so re-deriving here reaches the same two answers -- the node index
     * and the member's inputs are the same, and nothing between the decision and the flush moves
     * them. Both are still tested rather than assumed: the invariant lives seventy lines away in
     * the walker, and the cost of it being wrong is not a skipped contribution but an evaluation
     * on uninitialised geometry. Declining hands the whole packet to the replay chain that
     * already exists for every other reason a packet cannot be completed on the device. */
    KOKKOS_INLINE_FUNCTION int evaluate_record(int no, const gpu_grav_member_inputs_t &in, grav_pair_core_acc_t &core,
                                               grav_pair_optional_acc_t &pair, gpu_grav_member_optional_sums_t &optional_sums) const
    {
        if(no < ctx.treeParticleSlots) {gpu_grav_evaluate_leaf(ctx, no, in, core, pair, optional_sums); return 1;}
        gpu_grav_node_prelude_t nd;
        const gpu_grav_node_step_t step = gpu_grav_node_prelude(ctx, no, nd);
        if(step != GPU_GRAV_NODE_DECIDE) {return 0;}   /* an accepted node is one the prelude handed to the decision */
        Vec3<MyFloat> s_node; MyFloat mass_node; Vec3<double> dr; double r2;
        if(!gpu_grav_node_member_geometry(ctx, nd, in.open, s_node, mass_node, dr, r2)) {return 0;}   /* a member with the bit set is never a star seeing a pure-star node */
        gpu_grav_evaluate_node(ctx, nd, in, core, pair, optional_sums, s_node, mass_node, dr, r2);
        return 1;
    }

    /* The walker: advance its item until its step budget runs out, the chunk is full, it runs out
     * of work, or the packet fails. All of its state persists across the round boundary and the
     * flush that follows: the item in the caller's variables, the continuations in scratch.
     *
     * Running out of work is not the end of the traversal -- another walker may be about to
     * publish -- so the walker simply comes back idle and the round boundary decides. */
    static constexpr int PEND_SF_CAP = 8;

    KOKKOS_INLINE_FUNCTION void walk(int &no, int &exit, device_packet_mask_word_t *mask, int &item_live,
                                     device_packet_mask_word_t *accept_mask, device_packet_mask_word_t *open_mask,
                                     int &local_head, int &local_count,
                                     device_packet_item_t *local, device_packet_mask_word_t *lmasks,
                                     const gpu_grav_open_inputs_t *open,
                                     device_packet_item_t *frontier, device_packet_mask_word_t *fmasks,
                                     grav_walk_record_t *records, device_packet_mask_word_t *rmasks, int *ctr,
                                     int *pend_sf, int &n_pend_sf, int &pend_sf_ovf) const
    {
        const int W = trav.mask_words;
        const int treeBase = ctx.treeBase, treeParticleSlots = ctx.treeParticleSlots;
        const int pseudo_start = treeBase + ctx.maxNodes + ctx.maxForeignNodes;
        int budget = trav.steps_per_round, stepped = 0;

        while(1)
        {
            /* the item is complete: resume the newest continuation, else one the frontier has
               published, else come back idle and let the round boundary decide */
            if(!item_live || no == exit) {
                if(trav.next_item(no, exit, mask, item_live, local_head, local_count, local, lmasks, ctr, frontier, fmasks)) {continue;}
                break;
            }
            if(budget <= 0) {break;}   /* back to the round boundary, item intact */
            budget--; stepped++;
            if(no < 0) {item_live = 0; continue;}   /* the single-target walk's end-of-walk sentinel: nothing beyond it */
            if(no >= treeParticleSlots && no < treeBase) {trav.fail(ctr, GRAV_PACKET_FAIL_MALFORMED_INDEX); break;}   /* gap: malformed tree; the host walk stops loudly */
            if(no < treeParticleSlots) /* particle leaf: per member, the star-star pass */
            {
                if(policy.visit_leaf(*this, no, open, mask, accept_mask, ctr, records, rmasks) == GRAV_PACKET_STEP_YIELD) {break;}
                no = ctx.tree_soa.nextnode_aux[no];
                continue;
            }
            if(no >= pseudo_start) {trav.fail(ctr, GRAV_PACKET_FAIL_PSEUDO); break;}   /* pseudo-particle: the host walks every member */

            gpu_grav_node_prelude_t nd;
            const gpu_grav_node_step_t step = gpu_grav_node_prelude(ctx, no, nd);
            if(step == GPU_GRAV_NODE_SKIP_TO_SIBLING) {no = nd.sibling; continue;}
            if(step == GPU_GRAV_NODE_DESCEND) {no = nd.nextnode; continue;}

            /* the flavour judges the node and records what it accepts; the engine owns only
               what the resulting open mask means for the traversal */
            int n_note = 0, n_unship = 0, has_trunc = 0;
            if(policy.visit_node(*this, no, nd, open, mask, accept_mask, open_mask, ctr, records, rmasks,
                                 n_note, n_unship, has_trunc) == GRAV_PACKET_STEP_YIELD) {break;}
            if(n_note)   {trav.ctr_add(&ctr[GRAV_PACKET_CTR_NOTE_INCOMPLETE], n_note);}
            if(n_unship) {trav.ctr_add(&ctr[GRAV_PACKET_CTR_NOTE_UNSHIPPABLE], n_unship);}
            if(has_trunc && !pend_sf_ovf) {
                int seen = 0;
                for(int s = 0; s < n_pend_sf; s++) {if(pend_sf[s] == no) {seen = 1; break;}}
                if(!seen) {
                    if(n_pend_sf < PEND_SF_CAP) {pend_sf[n_pend_sf++] = no;}
                    else {pend_sf_ovf = 1;}
                }
            }
            if(!device_packet_mask_any(open_mask, W)) {no = nd.sibling; continue;}
            /* the packet descends for the openers; the others re-join at the node's sibling */
            if(!trav.descend(nd.nextnode, nd.sibling, no, exit, mask, open_mask, local_head, local_count, local, lmasks,
                             ctr, frontier, fmasks, GRAV_PACKET_FAIL_NO_CONTINUATION)) {break;}
        }
        if(stepped) {trav.ctr_add(&ctr[DEVICE_PACKET_CTR_STEPPED], stepped);}
    }

    KOKKOS_INLINE_FUNCTION void operator()(const TeamMember &team) const
    {
        const int W = trav.mask_words;
        const int p = team.league_rank();
        const int first = p * q_dev;
        const int q_eff = (n_cand - first < q_dev) ? (n_cand - first) : q_dev;
        const int t = team.team_rank();
        char *scratch = (char *) team.team_scratch(0).get_shmem(plan.bytes);
        gpu_grav_open_inputs_t    *open     = (gpu_grav_open_inputs_t *)    (scratch + plan.open_inputs);
        device_packet_item_t      *frontier = (device_packet_item_t *)      (scratch + plan.frontier);
        device_packet_mask_word_t *fmasks   = (device_packet_mask_word_t *) (scratch + plan.frontier_masks);
        grav_walk_record_t        *records  = (grav_walk_record_t *)        (scratch + plan.records);
        device_packet_mask_word_t *rmasks   = (device_packet_mask_word_t *) (scratch + plan.record_masks);
        device_packet_item_t      *local    = (device_packet_item_t *)      (scratch + plan.local) + (size_t) t * Policy::local_stack;
        device_packet_mask_word_t *lmasks   = (device_packet_mask_word_t *) (scratch + plan.local_masks) + (size_t) t * Policy::local_stack * W;
        device_packet_mask_word_t *wmasks   = (device_packet_mask_word_t *) (scratch + plan.walker_masks) + (size_t) t * 3 * W;
        int                       *ctr      = (int *)                       (scratch + plan.counters);

        /* the member this thread owns, if any; every thread publishes an entry so the
           walker's loop over q_dev members reads only initialised inputs */
        [[maybe_unused]] gpu_grav_member_inputs_t in;     /* used only when the sums are held in registers */
        [[maybe_unused]] gpu_grav_member_sums_t sums;     /* used only when the sums are held in registers */
        const int have_member = (t < q_eff);
        /* The lanes that EVALUATE a member are not the lanes that traverse.  In the flavour whose team
         * evaluates, every thread walks and, once the chunk is full, every thread also evaluates,
         * striping `q_eff` consecutive lanes across the same record (`member = t % q_eff`,
         * `sub_lane = t / q_eff`) so lanes evaluating the same record share cache lines and control
         * flow (with wavefront/warp broadcast when `q_eff <= warp_size`), while `sub_lane == 0` stays
         * on threads `0..q_eff-1` for commit.  Otherwise lanes == 1: one thread per member. */
        const int lanes    = (Policy::team_evaluates && q_eff > 0) ? (team.team_size() / q_eff) : 1;
        const int serves   = (q_eff > 0 && t < lanes * q_eff) ? 1 : 0;
        const int member   = serves ? (t % q_eff) : 0;   /* which member this thread evaluates for */
        const int sub_lane = serves ? (t / q_eff) : 0;   /* record-group index within each member */
        if(have_member) {
            if constexpr (shares_member_state) {   /* published, for every lane working on this member */
                gpu_grav_member_inputs_t *member_inputs = (gpu_grav_member_inputs_t *) (scratch + plan.member_inputs);
                (void) gpu_grav_member_inputs_init(ctx, d_idx[first + t], member_inputs[t]);
                open[t] = member_inputs[t].open;
            } else {               /* this thread is the member's only lane */
                (void) gpu_grav_member_inputs_init(ctx, d_idx[first + t], in);
                open[t] = in.open;
            }
        } else if(t < q_dev) {
            open[t].alive = 0;
        }
        /* Kept in scratch, a lane's sums start at the identity before the barrier below and so before
           anything is evaluated; a lane that then evaluates nothing still holds the identity, which is
           what the fold takes in from it.  The fold reads only the lanes of a member. */
        if constexpr (Policy::sums_in_scratch) {
            if(serves) {gpu_grav_member_sums_init(((gpu_grav_member_sums_t *) (scratch + plan.lane_sums))[t]);}
        }
        if(t == 0) {for(int c = 0; c < GRAV_PACKET_CTR_COUNT; c++) {ctr[c] = 0;}}
        team.team_barrier();
        /* otherwise every thread holds a partial sum, at the identity until it evaluates something,
           and a thread that evaluates holds its member's inputs */
        if constexpr (!Policy::sums_in_scratch) {
            gpu_grav_member_sums_init(sums);
            if constexpr (Policy::team_evaluates) {
                if(serves) {in = ((const gpu_grav_member_inputs_t *) (scratch + plan.member_inputs))[member];}
            }
        }

        /* Every thread below n_walkers traverses; the root item starts with one of them and the
         * rest join as subtrees are offered. Members are threads below q_eff, so a team wider than
         * the packet is a team whose extra threads only ever walk -- which is the point when a
         * rank has few targets and a deep tree. */
        const int is_walker = (t < trav.n_walkers);
        int no = ctx.treeBase, exit = -1;
        device_packet_mask_word_t *mask = wmasks, *accept_mask = wmasks + W, *open_mask = wmasks + 2 * W; device_packet_mask_clear(mask, W);
        for(int m = 0; m < q_dev; m++) {if(open[m].alive) {device_packet_mask_set(mask, m);}}
        int item_live = (t == 0) ? device_packet_mask_any(mask, W) : 0;   /* a packet of massless targets walks nothing */
        int local_head = 0, local_count = 0;
        int pend_sf[PEND_SF_CAP];
        int n_pend_sf = 0, pend_sf_ovf = 0;

        while(1)
        {
            if(is_walker && !ctr[DEVICE_PACKET_CTR_FAILED]) {
                walk(no, exit, mask, item_live, accept_mask, open_mask, local_head, local_count, local, lmasks, open, frontier, fmasks, records, rmasks, ctr, pend_sf, n_pend_sf, pend_sf_ovf);
                if(item_live || local_count > 0) {trav.ctr_add(&ctr[DEVICE_PACKET_CTR_WORKING], 1);}
            }
            /* the round boundary: the team meets, the frontier is compacted, the done verdict taken */
            const int chunk_full = trav.round_boundary(team, ctr, frontier, fmasks, GRAV_PACKET_FAIL_NO_PROGRESS);
            if(chunk_full < 0) {break;}   /* the packet gave up */

            /* the chunk is full, or the traversal has finished: every member evaluates its records */
            if(ctr[DEVICE_PACKET_CTR_RECORDS] > 0 && (chunk_full || ctr[DEVICE_PACKET_CTR_DONE])) {
                /* the member's lanes take its records in turn: lane k of the member takes
                   records k, k + lanes, k + 2*lanes, ... that carry the member's bit */
                /* A record this member cannot reproduce fails the whole packet, exactly as a
                   pseudo-particle does: nothing this team computed is committed, and the
                   replay walks every member again. */
                if constexpr (Policy::sums_in_scratch) {
                    /* inputs read in place; the core taken from the lane's slot for this pass only and
                       put back before the barrier below, the optional groups added to in the slot */
                    const gpu_grav_member_inputs_t &in_shared = ((const gpu_grav_member_inputs_t *) (scratch + plan.member_inputs))[member];
                    if(serves && in_shared.open.alive) {
                        gpu_grav_member_sums_t &slot = ((gpu_grav_member_sums_t *) (scratch + plan.lane_sums))[t];
                        grav_pair_core_acc_t core = slot.core;
                        const int n_rec = ctr[DEVICE_PACKET_CTR_RECORDS];
                        for(int r = sub_lane; r < n_rec; r += lanes) {
                            if(!device_packet_mask_test(rmasks + (size_t) r * W, member)) {continue;}
                            if(!evaluate_record(records[r].no, in_shared, core, slot.pair, slot.optional)) {trav.fail(ctr, GRAV_PACKET_FAIL_RECORD_UNUSABLE); break;}
                        }
                        slot.core = core;
                    }
                } else {
                    if(serves && in.open.alive) {
                        const int n_rec = ctr[DEVICE_PACKET_CTR_RECORDS];
                        for(int r = sub_lane; r < n_rec; r += lanes) {
                            if(!device_packet_mask_test(rmasks + (size_t) r * W, member)) {continue;}
                            if(!evaluate_record(records[r].no, in, sums.core, sums.pair, sums.optional)) {trav.fail(ctr, GRAV_PACKET_FAIL_RECORD_UNUSABLE); break;}
                        }
                    }
                }
                team.team_barrier();
                if(t == 0) {ctr[DEVICE_PACKET_CTR_RECORDS] = 0;}
                team.team_barrier();
            }
            /* trav.round_boundary() and the flush block above both end with team_barrier(),
             * so ctr[FAILED], ctr[DONE], and ctr[RECORDS] are already published to all lanes.
             * The trailing barrier is the required WAR guard before any lane re-enters walk()
             * and writes ctr[FAILED] / ctr[RECORDS] for the next round. */
            if(ctr[DEVICE_PACKET_CTR_FAILED]) {break;}
            if(ctr[DEVICE_PACKET_CTR_DONE]) {break;}
            team.team_barrier();
        }

        /* commit, or discard everything */
        if(ctr[DEVICE_PACKET_CTR_FAILED]) {
            /* Once per packet, not per member: the leader owns the tally, so the count is packets
             * given up rather than targets replayed, which is the quantity the budget question
             * asks.  d_failed is the replay's channel and is rewritten by it, so the reason needs
             * this one of its own. */
            if(t == 0 && d_fail_by_reason) {
                const int r = ctr[DEVICE_PACKET_CTR_FAIL_REASON];
                Kokkos::atomic_fetch_add(&d_fail_by_reason[(r > 0 && r < GRAV_PACKET_FAIL_REASONS) ? r : 0], 1);
            }
            if(have_member && d_failed) {d_failed[first + t] = 1;}
            return;
        }
        /* Commit import notes while ctr is still live; the post-walk fold below may overlay scratch. */
        if(t == 0) {gpu_grav_note_commit(ctr[GRAV_PACKET_CTR_NOTE_INCOMPLETE], ctr[GRAV_PACKET_CTR_NOTE_UNSHIPPABLE]);}
        /* Fold each member's partial sums into its first lane.  `lanes` is the same on every thread
           of the team, so the whole team takes this branch together or not at all. */
        if constexpr (Policy::team_evaluates) {
            if(lanes > 1) {
                if constexpr (Policy::sums_in_scratch) {
                    /* straight from the slots, with no barrier first: the loop above left through a
                       barrier every thread reached after the last pass, and every slot write -- the
                       initialisation, the pair and optional sums added during a pass, and each pass's
                       core store -- came before one of its barriers */
                    gpu_grav_member_sums_t *lane_sums = (gpu_grav_member_sums_t *) (scratch + plan.lane_sums);
                    const int ptype = serves ? ((const gpu_grav_member_inputs_t *) (scratch + plan.member_inputs))[member].open.ptype : 0;
                    /* Adjacent-pair ascending fold so every combine(left, right) has all lanes in
                     * left < all lanes in right (exact left-most tie-breaking matching register path). */
                    for(int stride = 1; stride < lanes; stride <<= 1) {
                        const int span = stride << 1;
                        if(serves && (sub_lane & (span - 1)) == 0 && (sub_lane + stride) < lanes) {
                            gpu_grav_member_sums_combine(lane_sums[t], lane_sums[t + stride * q_eff], ptype);
                        }
                        team.team_barrier();
                    }
                } else {
                    /* All walk scratch (including ctr, read above) is dead once every thread passes
                       this barrier; fold in O(log2(lanes)) steps using <= team_size/2 overlaid slots
                       in ascending adjacent-pair order so every combine(left, right) has all lanes in
                       left < all lanes in right (preserving exact left-most tie-breaking). */
                    team.team_barrier();
                    gpu_grav_member_sums_t *partials = (gpu_grav_member_sums_t *) (scratch + plan.lane_sums);
                    const int half_stride = lanes / 2;
                    for(int stride = 1; stride < lanes; stride <<= 1) {
                        const int span = stride << 1;
                        if(serves && (sub_lane & (span - 1)) == stride) {
                            partials[(size_t) member * half_stride + (sub_lane / span)] = sums;
                        }
                        team.team_barrier();
                        if(serves && (sub_lane & (span - 1)) == 0 && (sub_lane + stride) < lanes) {
                            gpu_grav_member_sums_combine(sums, partials[(size_t) member * half_stride + (sub_lane / span)], in.open.ptype);
                        }
                        team.team_barrier();
                    }
                }
            }
        }
        if(pend_sf_ovf) {Kokkos::atomic_store(&g_shortfall_count, GPU_GRAV_SHORTFALL_CAP + 1);}
        else {for(int s = 0; s < n_pend_sf; s++) {gpu_grav_record_shortfall_node(pend_sf[s]);}}
        if(serves && sub_lane == 0) {
            Vec3<double> acc = Vec3<double>{0,0,0}; int ninter = 0; double pot = 0.0;
            if constexpr (Policy::sums_in_scratch) {
                const gpu_grav_member_inputs_t &in_shared = ((const gpu_grav_member_inputs_t *) (scratch + plan.member_inputs))[member];
                gpu_grav_member_sums_t &slot = ((gpu_grav_member_sums_t *) (scratch + plan.lane_sums))[t];
                if(in_shared.open.alive) {gpu_grav_member_finish(ctx, in_shared, slot.core, slot.pair, slot.optional, acc, ninter, pot);}
            } else {
                if(in.open.alive) {gpu_grav_member_finish(ctx, in, sums.core, sums.pair, sums.optional, acc, ninter, pot);}
            }
            d_acc[first + member] = acc; d_ninter[first + member] = ninter; d_pot[first + member] = pot; d_failed[first + member] = 0;
        }
    }
};

/* The shape the last primary walk on this rank used, in full, so a pricing arm records what it
 * measured rather than what it asked for. */
static struct gpu_grav_packet_shape_t g_packet_shape = {GRAV_PACKET_MODE_NONE, 0, 0, 0, 0, 0, 0, -1, -1, 0, -1, 0};

/* gravity_tree() writes it into the per-call timings record, so a run's readout says what was
 * measured -- including the table row, which is how a backend that could not launch the requested
 * shape is seen instead of silently changing the experiment. */
extern "C" void gpu_gravtree_packet_shape(struct gpu_grav_packet_shape_t *out) {*out = g_packet_shape;}

/* Packets given up on the last primary walk, by reason, alongside the shape: a cliff shows up as
 * a NO_CONTINUATION count that grows while the shape stays put, which a total could not show. */
/* The public slot count and the engine's reason list must not drift apart: the report indexes
 * slots by hand, so a new reason added without widening the header would be counted and never
 * printed. */
static_assert(GRAV_PACKET_FAIL_REASONS == GRAV_PACKET_FAIL_REASON_SLOTS,
              "gpu_gravtree.h's GRAV_PACKET_FAIL_REASON_SLOTS must match the engine's reason count");
static long long g_packet_fail[GRAV_PACKET_FAIL_REASONS] = {0};
extern "C" void gpu_gravtree_packet_failures(long long *out, int n)
{
    for(int r = 0; r < n; r++) {out[r] = (r < GRAV_PACKET_FAIL_REASONS) ? g_packet_fail[r] : 0;}
}
extern "C" int gpu_gravtree_packet_failure_reasons(void) {return GRAV_PACKET_FAIL_REASONS;}

/* Host: choose the launch shape and run the packet engine over the candidates.
 * Returns 0 on success (outputs and d_failed filled per candidate), 1 if no legal shape exists
 * for this build, in which case the caller uses the single-target walk.
 *
 * Only the shape decides the scratch: the frontier exists only for several walkers, and the
 * team-evaluation regions only for the team flavour -- the scratch request is what the legality
 * bound reads, so a region left in "because it is unused anyway" would still cost occupancy.
 *
 * The team is NOT the packet width: it is the row's, and the members are the configured packet
 * size when that is narrower, a configured size above the team being walked as several packets of
 * team-many. That ceiling is deliberate -- every member owns a thread, so no thread carries
 * several complete target states across rounds -- and it does mean a row chosen for occupancy
 * caps how many targets can share one traversal, which is why both numbers are reported. */
/* HOW THE DEVICE SPREADS ITS LANES OVER THIS CALL'S TARGETS.
 *
 * ⛔ This decides NOTHING about whether the device is used. That decision is made upstream from
 * the rank's active count, exactly as it always has been, and nothing here is consulted for it or
 * may change it. Every path below ends on the device; none of them can route work to the host.
 *
 * The question here is only which device schedule fits the call:
 *
 *   A WHOLE TEAM PER TARGET IS AFFORDABLE -- the cooperative schedule. Giving each of a handful of
 *     targets one lane leaves almost the whole device idle while those few lanes each grind down a
 *     long serial traversal, which is the defect the cooperative walk exists to remove. So each
 *     target gets a TEAM, and that team's lanes share its descent.
 *
 *   OTHERWISE -- the ordinary schedule. Each lane takes a target and walks it alone, covering
 *     several targets in turn when there are more targets than lanes.
 *
 * The key is structural -- lanes the machine has, against targets THIS RANK must walk -- not a
 * tuned target count, so the same code chooses on a laptop thread pool and on a GPU three orders
 * of magnitude wider:
 *
 *     cooperative  iff  GRAV_COOP_MAX_LANES_PER_TARGET * ceil(n_targets / q_dev) <= GRAV_COOP_MAX_WAVES * lane_count
 *     team              = GRAV_COOP_MAX_LANES_PER_TARGET (=64), q_dev = min(TREE_QUERY_PACKET_SIZE, team, GRAV_PACKET_Q_DEV_MAX) targets per packet team
 *
 * The ordinary schedule is one independent pointer-chasing walk per lane, so a wavefront's lanes
 * diverge across unrelated paths, and with fewer targets than lanes a call lasts as long as its
 * slowest target's walk. Where that is the case the masked packet schedule below, several targets
 * sharing ONE traversal, is faster; once a rank's targets reach about half the device's lanes the
 * independent walks keep the device busy and the ordinary schedule is the faster one, so dense
 * calls take it from there (gpu_grav_dense_walks_flat).
 *
 * ⛔ Capacity exhaustion inside a cooperative team is a RARE, COUNTED safety valve and must never
 * be how an ordinary call gets handled: a packet that gives up is re-walked by the device
 * single-target walk, which is the ordinary schedule, so correctness is safe and the cost is the
 * traversal it threw away. The production schedules are therefore required to show zero
 * give-ups; a deliberately undersized capacity is a gate-only positive control. */
enum gpu_grav_sched_mode_t {
    GRAV_SCHED_FLAT = 0,      /* one lane per target, the target's own serial walk: the fallback, and the replay of a packet that gives up */
    GRAV_SCHED_PACKET,        /* one walker per team, members sharing its traversal: the dense schedule */
    GRAV_SCHED_COOPERATIVE    /* one target per team, the team's lanes sharing that target's traversal */
};

/* A schedule is the WHOLE shape, because its pieces are not independent: a wide team is what gives
 * a target with few companions more than one traversing lane, but it also multiplies the
 * per-walker continuation storage, and that scratch is paid for in teams resident per compute
 * unit. The capacities below are a starting bracket, not a measurement -- the B3 pricing campaign
 * sets them, and reads `steps_per_round` (how long a walker runs before what it published becomes
 * visible to an idle one) over {16, 32, 64, 128}. */
struct gpu_grav_sched_row_t {
    enum gpu_grav_sched_mode_t mode;
    int team;              /* threads in the team */
    int n_walkers;         /* of those, how many traverse */
    int frontier_mul;      /* frontier items per walker */
    int chunk;             /* records held between flushes */
    int steps_per_round;
};

/* The cooperative schedules, widest first.
 *
 * ⛔ ONLY THE FIRST ROW IS SELECTED IN PRODUCTION, and deliberately so: a partially wide team is
 * the shape that was MEASURED TO LOSE. On a 128-rank clustered zoom at the stock routing
 * threshold, ranks taking the device route hold ~1e4 targets against ~2e5 lanes -- about 20 lanes
 * per target, so a team of ~16 -- and on the six steps where that happened the imbalance row cost
 * 101.8 s where the same steps without it cost 2-4 s apiece. Cooperation there buys a little
 * traversal sharing on a device that was already fed, pays the barrier and frontier for it, and
 * gives up the packet sharing (q_dev drops to 1) into the bargain; and because the schedule is
 * chosen per rank, only the handful of ranks that qualify slow down, so the whole of it lands in
 * the imbalance row while the other hundred ranks wait.
 *
 * The narrower rows therefore stay here as the shape a MEASURED dispatch table would fill in, and
 * as the only way to exercise cooperation on a host backend whose lane count is its thread count.
 * They are not reachable from the production criterion, and a team the backend cannot launch falls
 * to GRAV_SCHED_FLAT -- still on the device -- rather than quietly narrowing, which would answer a
 * pricing arm with a shape nobody chose. */
static const struct gpu_grav_sched_row_t g_grav_coop_rows[] = {
    {GRAV_SCHED_COOPERATIVE, 64, 64, 4, 128, 32},
    {GRAV_SCHED_COOPERATIVE, 32, 32, 4, 256, 64},
    {GRAV_SCHED_COOPERATIVE, 16, 16, 4, 256, 64},
    {GRAV_SCHED_COOPERATIVE,  8,  8, 4, 256, 64},
    {GRAV_SCHED_COOPERATIVE,  4,  4, 4, 256, 64},
    {GRAV_SCHED_COOPERATIVE,  2,  2, 4, 256, 64},
};
static const int g_grav_coop_n_rows = (int) (sizeof(g_grav_coop_rows) / sizeof(g_grav_coop_rows[0]));

/* The most lanes worth putting on one target's traversal. Beyond some width the walkers spend
 * more of the round waiting at the barrier and contending for the frontier than they save on the
 * descent, and the shared frontier has to hold a continuation for every one of them. Internal,
 * and the pricing campaign's to set. */
#define GRAV_COOP_MAX_LANES_PER_TARGET 64

/* A DENSE call -- one where the device cannot give every target a whole team -- stays on a
 * packet schedule while the rank's targets are fewer than about half the device's lanes:
 * TREE_QUERY_PACKET_SIZE neighbouring targets share one traversal, each still judging every node
 * for itself. On host backends (or as the fallback if a team launch is refused on GPU), that
 * uses T=Q masked packets, which was 27-45% faster than independent per-lane walks at 1e2-1e4
 * targets a rank on a 128-rank zoom. On GPU backends, using T=64 full-wavefront cooperative teams
 * serving Q=8 packets across the entire sub-flat range eliminates the narrow 8-lane masked-packet
 * dead zone and beat T=8 masked packets on 128-rank FIRE zoom (MI250X: treewalk -4.28 s, -28.3%
 * in [0.1,0.3), -22.8% in [0.03,0.1), treeimbal -2.45 s) while preserving Q=8 packet sharing
 * (unlike the older q_dev=1 partially wide T=16 loss noted above).
 *
 * At or above half the lanes the call takes the single-target walk instead. Independent per-lane
 * walks then already keep the device busy, so sharing a traversal stops paying for its bookkeeping:
 * on a 128-rank FIRE zoom (MI250X) the single-target walk was 25-30% faster on fully active calls and
 * level with packets just below the threshold, where a call's time is set by its slowest target's
 * walk rather than by the number of targets. The single-target walk is also the schedule when a
 * packet row cannot be launched, and the replay for a packet that gives up. */
static int gpu_grav_dense_walks_flat(int n_cand)
{
    return device_packet_lanes_saturated(n_cand, 2, gizmo_gpu_lane_count());
}

/* The cooperative row this call takes, or -1 for the ordinary schedule.
 *
 * ⛔ The ratio is this RANK's, from its own target count, because the schedule is this rank's. A
 * global active count divided by the rank count is not this quantity and must not be substituted
 * for it: the ranks are precisely what is inhomogeneous here.
 *
 * On GPU backends, engage full-wavefront cooperative teams (row 0, T=64) across the sub-flat
 * range (!gpu_grav_dense_walks_flat) AND up to GRAV_COOP_MAX_WAVES waves so collapsed-core hot
 * ranks stay in cooperative mode without under-filled masked-packet dead zones or wasted flat
 * steps. On host backends, engage cooperation only when the host thread pool can assign a full
 * team per packet. */
static constexpr int GRAV_COOP_MAX_WAVES = 3;
static int gpu_grav_coop_packet_width(int team_width)
{
    int q = TREE_QUERY_PACKET_SIZE;
    if(q > GRAV_PACKET_Q_DEV_MAX) {q = GRAV_PACKET_Q_DEV_MAX;}
    if(team_width > 0 && q > team_width) {q = team_width;}
    return (q > 0) ? q : 1;
}
static int gpu_grav_coop_first_row(int n_cand)
{
    if(n_cand <= 0) {return -1;}
    const int q_dev = gpu_grav_coop_packet_width(g_grav_coop_rows[0].team);
    const int n_packets = (q_dev > 1) ? ((n_cand + q_dev - 1) / q_dev) : n_cand;
    if(!gizmo_gpu_default_space_is_host()) {
        if(!gpu_grav_dense_walks_flat(n_cand)) {return 0;}
        const long long budget_lanes = (long long) GRAV_COOP_MAX_WAVES * (long long) gizmo_gpu_lane_count();
        if(budget_lanes / (long long) n_packets >= (long long) GRAV_COOP_MAX_LANES_PER_TARGET) {return 0;}
        return -1;
    }
    if(gizmo_gpu_lane_count() / n_packets < GRAV_COOP_MAX_LANES_PER_TARGET) {return -1;}
    return 0;
}

/* Run one schedule row, or report that the backend cannot launch it.
 *
 * Returns 0 on success, 1 when this row is not launchable here -- which is a statement about the
 * row and the backend only. What the caller does about it (the next named row, then the ordinary
 * device schedule) is the caller's, and in no case is it to send work to the host. */
template <class Policy>
static int gpu_grav_packet_launch_row(GpuGravPacketWalk<Policy> &f, const struct gpu_grav_sched_row_t &r,
                                      int row_requested, int row_effective, const char *kernel_name,
                                      struct gpu_grav_packet_shape_t *shape_out)
{
    {
        int team = r.team;
        if(team > GRAV_PACKET_Q_DEV_MAX) {team = GRAV_PACKET_Q_DEV_MAX;}
        /* Members per packet: the configured packet size, or the team when that is narrower
         * (78b.1), for EVERY evaluating schedule including the cooperative one.
         *
         * The cooperative schedule is a team of walkers on a packet, not on a single target. Both
         * levels are wanted and they compose: the members share ONE traversal of the tree and then
         * evaluate its records in parallel, while the team's threads share the descent that
         * traversal makes. Forcing one member here -- which this did -- discards the first level
         * entirely, so the tree was walked once per target rather than once per packet and the
         * flush ran on a single lane of the team. */
        f.q_dev = (Policy::packet_size < team) ? Policy::packet_size : team;
        f.trav.n_walkers = (r.n_walkers < team) ? r.n_walkers : team;
        f.trav.steps_per_round = r.steps_per_round;
        f.trav.frontier_cap = (f.trav.n_walkers > 1)
                                  ? ((r.frontier_mul * team > 16) ? r.frontier_mul * team : 16) : 0;
        f.trav.chunk_cap    = r.chunk;
        f.trav.mask_words   = device_packet_mask_words(f.q_dev);
        f.plan = gpu_grav_packet_scratch_plan(f.q_dev, f.trav.mask_words, team, f.trav.frontier_cap, f.trav.chunk_cap,
                                              Policy::local_stack, GpuGravPacketWalk<Policy>::shares_member_state,
                                              Policy::sums_in_scratch ? 1 : 0);
        if(gizmo_gpu_team_size_max(f, f.plan.bytes) < team) {return 1;}   /* this row does not fit this backend */
        const int league = (f.n_cand + f.q_dev - 1) / f.q_dev;
        gizmo_gpu_team_kernel_launch(kernel_name, league, team, f.plan.bytes, f);
        if(shape_out) {
            shape_out->mode = (int) r.mode;
            shape_out->team = team; shape_out->q_dev = f.q_dev;
            shape_out->n_walkers = f.trav.n_walkers; shape_out->frontier = f.trav.frontier_cap;
            shape_out->chunk = f.trav.chunk_cap; shape_out->steps_per_round = f.trav.steps_per_round;
            shape_out->row_requested = row_requested; shape_out->row_effective = row_effective;
            shape_out->scratch_bytes = (long long) f.plan.bytes;
        }
        return 0;
    }
}

/* Choose and run a device schedule for this call's targets.
 *
 * Returns 0 when the engine ran and filled the outputs, 1 when the call should take the ORDINARY
 * device schedule -- the single-target walk the caller already has. ⛔ A 1 here never means "use
 * the host": the host/device decision was taken before this function was reached and is not
 * revisited by it. */
template <class Policy>
static int gpu_grav_packet_launch(GpuGravPacketWalk<Policy> &f, const char *kernel_name,
                                  struct gpu_grav_packet_shape_t *shape_out)
{
    if constexpr (Policy::team_evaluates) {
        /* The flavour for a team wider than its packet is taken only where the criterion gives
         * every target a whole team, so this is the cooperative row.  ONE attempt, at the row the
         * criterion chose. There is deliberately no step-down to a narrower cooperative team: a
         * partial team is the shape that was measured to lose, so a backend that cannot launch
         * the full one takes the ordinary device schedule instead. */
        const int first_row = gpu_grav_coop_first_row(f.n_cand);
        if(first_row < 0) {return 1;}
#if defined(KOKKOS_ENABLE_CUDA)
        /* On CUDA GPUs (>=164 KiB shared memory/SM on Hopper/Blackwell), widen row-0 cooperative
         * continuation frontier from 256 -> 512 (frontier_mul=8, ~40 KiB/block) to avoid deep-core
         * GRAV_PACKET_FAIL_NO_CONTINUATION give-ups and single-target replay passes, falling back
         * automatically to the 256-entry row if shared memory does not fit. */
        if(first_row == 0 && !gizmo_gpu_default_space_is_host()) {
            static const struct gpu_grav_sched_row_t wide_row0 = {GRAV_SCHED_COOPERATIVE, 64, 64, 8, 128, 32};
            if(gpu_grav_packet_launch_row(f, wide_row0, first_row, first_row, kernel_name, shape_out) == 0) {
                return 0;
            }
        }
#endif
        return gpu_grav_packet_launch_row(f, g_grav_coop_rows[first_row], first_row, first_row,
                                          kernel_name, shape_out);
    } else {
        /* Not enough lanes for a whole team per target, but fewer targets than half the lanes:
         * MASKED PACKETS, where TREE_QUERY_PACKET_SIZE targets adjacent in the active list, and
         * therefore adjacent in space, share ONE traversal while each still judges every node for
         * itself.  One independent traversal per lane instead has every lane chasing its own
         * pointer chain, so a wavefront's lanes diverge across unrelated paths and the node loads
         * they have in common are never shared.  From half the lanes up the call returns to the
         * ordinary schedule (gpu_grav_dense_walks_flat). */
        if(Policy::packet_size > 1 && !gpu_grav_dense_walks_flat(f.n_cand)) {
            const int t = (Policy::packet_size < GRAV_PACKET_Q_DEV_MAX) ? Policy::packet_size
                                                                        : GRAV_PACKET_Q_DEV_MAX;
            const struct gpu_grav_sched_row_t dense = {GRAV_SCHED_PACKET, t, 1, 0, 256, 64};
            return gpu_grav_packet_launch_row(f, dense, -1, -1, kernel_name, shape_out);
        }
        return 1;
    }
}

template <class Policy>
static int gpu_gravtree_walk_packets_as(const gpu_grav_walk_ctx_t &ctx, const int *d_idx, int n_cand,
                                        Vec3<double> *d_acc, int *d_ninter, double *d_pot, int *d_failed,
                                        int *d_fail_by_reason, const char *kernel_name)
{
    GpuGravPacketWalk<Policy> f;
    f.ctx = ctx; f.d_idx = d_idx; f.n_cand = n_cand;
    f.d_acc = d_acc; f.d_ninter = d_ninter; f.d_pot = d_pot; f.d_failed = d_failed;
    f.d_fail_by_reason = d_fail_by_reason;
    return gpu_grav_packet_launch(f, kernel_name, &g_packet_shape);
}

/* Where every target can be given a whole team, the team evaluates each member's records over
 * several lanes; elsewhere each member has one thread.  The two are separate kernels so that each
 * is compiled for the evaluation it does (GravPacketMaskedTeamPolicy says why). */
static int gpu_gravtree_walk_packets(const gpu_grav_walk_ctx_t &ctx, const int *d_idx, int n_cand,
                                     Vec3<double> *d_acc, int *d_ninter, double *d_pot, int *d_failed,
                                     int *d_fail_by_reason)
{
    if(gpu_grav_coop_first_row(n_cand) >= 0) {
        if(gpu_gravtree_walk_packets_as<GravPacketMaskedTeamPolicy>(ctx, d_idx, n_cand, d_acc, d_ninter, d_pot, d_failed,
                                                                    d_fail_by_reason, "gravtree_walk_packets_team") == 0) {
            return 0;
        }
    }
    return gpu_gravtree_walk_packets_as<GravPacketMaskedPolicy>(ctx, d_idx, n_cand, d_acc, d_ninter, d_pot, d_failed,
                                                                d_fail_by_reason, "gravtree_walk_packets");
}

#ifdef PMGRID
/* SharedSpace mirrors of the PM short-range lookup tables. Seeded once and kept
 * for the run: force_treeallocate() rebuilds the host tables from
 * u = 3.0/NTAB*(i+0.5) via erfc/exp, a pure function of the table index, so
 * every rebuild writes identical values and the device copy never goes stale.
 * Same acquire-once shape as gpu_ewald_tables_acquire() below. */
static float *g_d_shortrange_tab       = NULL;
static float *g_d_shortrange_pot_tab   = NULL;
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
static float *g_d_shortrange_tidal_tab = NULL;
#endif
static int    g_shortrange_tables_ready = 0;

static int gpu_shortrange_tables_acquire(void)
{
    if(g_shortrange_tables_ready) return 0;
    const size_t sz = GIZMO_GPU_GRAVTREE_NTAB * sizeof(float);
    g_d_shortrange_tab = (float *) gizmo_gpu_alloc_shared(sz, "gravity_walk");
    g_d_shortrange_pot_tab = (float *) gizmo_gpu_alloc_shared(sz, "gravity_walk");
    if(!g_d_shortrange_tab || !g_d_shortrange_pot_tab) {
        printf("gpu_shortrange_tables_acquire: shortrange table alloc failed\n");
        endrun(913205);
        return 1;   /* soft bad-stop: caller drains without walking */
    }
    memcpy(g_d_shortrange_tab,     shortrange_table,           sz);
    memcpy(g_d_shortrange_pot_tab, shortrange_table_potential, sz);
    gizmo_gpu_place_shared(g_d_shortrange_tab,     sz, GPU_TREE_STORAGE_PLACEMENT, "grav_shortrange_tab");
    gizmo_gpu_place_shared(g_d_shortrange_pot_tab, sz, GPU_TREE_STORAGE_PLACEMENT, "grav_shortrange_pot_tab");
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
    g_d_shortrange_tidal_tab = (float *) gizmo_gpu_alloc_shared(sz, "gravity_walk");
    if(!g_d_shortrange_tidal_tab) {
        printf("gpu_shortrange_tables_acquire: shortrange tidal table alloc failed\n");
        endrun(913206);
        return 1;
    }
    memcpy(g_d_shortrange_tidal_tab, shortrange_table_tidal, sz);
    gizmo_gpu_place_shared(g_d_shortrange_tidal_tab, sz, GPU_TREE_STORAGE_PLACEMENT, "grav_shortrange_tidal_tab");
#endif
    g_shortrange_tables_ready = 1;
    return 0;
}
#endif

/* Fused per-call scratch for the gravity walks.
 *
 * Both walks need several per-target arrays for the duration of one call.
 * Allocated separately, each array costs its own device allocation, free and
 * page advice on every call; carved from one block they cost a single set.
 * The lifetime is unchanged: the block is acquired at the top of the walk and
 * released before it returns.
 *
 * This plan is the only place the sizes and offsets are computed, so the
 * allocation size and the carved pointers cannot drift apart. Each offset is
 * aligned explicitly for its element type rather than relying on the field
 * order. `with_potential_and_interactions` selects the primary walk's full
 * set; the Ewald correction walk needs only the target index, the failure
 * flag and the acceleration. */
/* Offset value for a member this plan does not carry. */
#define GRAV_WALK_SCRATCH_ABSENT ((size_t) -1)

struct grav_walk_scratch_plan
{
    size_t bytes;
    size_t acc, pot, idx, failed, ninter;
    size_t fail_by_reason;   /* [GRAV_PACKET_FAIL_REASONS], written by the engine's team leaders */
    size_t strag_count;      /* [1] int: flat-walk targets that hit the per-target step cap */
    size_t time_fault;       /* [1] gpu_grav_time_fault_t: sources found ahead of the walk time */
};

static inline size_t grav_walk_scratch_align(size_t offset, size_t alignment)
{
    return ((offset + alignment - 1) / alignment) * alignment;
}

static struct grav_walk_scratch_plan
grav_walk_scratch_plan_for(int num_targets, int with_potential_and_interactions)
{
    struct grav_walk_scratch_plan plan;
    const size_t n = (size_t) num_targets;
    size_t offset = 0;

    offset = grav_walk_scratch_align(offset, alignof(Vec3<double>));
    plan.acc = offset;  offset += n * sizeof(Vec3<double>);

    /* Poison, not 0: zero is the valid offset of `acc`, so an absent member
     * carved by mistake would alias the acceleration array silently. */
    plan.pot = plan.ninter = GRAV_WALK_SCRATCH_ABSENT;
    if(with_potential_and_interactions) {
        offset = grav_walk_scratch_align(offset, alignof(double));
        plan.pot = offset;  offset += n * sizeof(double);
    }
    offset = grav_walk_scratch_align(offset, alignof(int));
    plan.idx = offset;  offset += n * sizeof(int);
    offset = grav_walk_scratch_align(offset, alignof(int));
    plan.failed = offset;  offset += n * sizeof(int);
    if(with_potential_and_interactions) {
        offset = grav_walk_scratch_align(offset, alignof(int));
        plan.ninter = offset;  offset += n * sizeof(int);
    }
    /* Not per target: one tally for the whole launch, carved from the same block so it needs no
     * allocation of its own and is host-readable the moment the kernel has been waited on. */
    offset = grav_walk_scratch_align(offset, alignof(int));
    plan.fail_by_reason = offset;  offset += (size_t) GRAV_PACKET_FAIL_REASONS * sizeof(int);
    offset = grav_walk_scratch_align(offset, alignof(int));
    plan.strag_count = offset;     offset += sizeof(int);
    offset = grav_walk_scratch_align(offset, alignof(struct gpu_grav_time_fault_t));
    plan.time_fault = offset;  offset += sizeof(struct gpu_grav_time_fault_t);
    plan.bytes = offset;
    return plan;
}

/* Flat-walk straggler step cap: targets exceeding this many tree-loop steps (~10x normal Step-0
 * interaction work) abort cleanly before gpu_grav_member_finish() and are handed off to 64-thread
 * cooperative teams so a handful of collapsed-core targets cannot stall an entire rank in flat mode. */
static constexpr int GRAV_FLAT_STRAGGLER_STEP_CAP = 8192;

/* Run one flat single-target walk pass (team-scratch form when GRAV_PAIR_HAS_OPTIONAL_ACC is set on
 * a GPU backend, otherwise RangePolicy). filter_status == 0 runs all candidates; > 0 runs only
 * candidates with d_failed[a] == filter_status. max_steps > 0 enables straggler handoff. */
static void gpu_gravtree_run_flat_pass(const gpu_grav_walk_ctx_t &ctx, const int *d_idx, const int *d_pos,
                                       int num_active, int filter_status, int max_steps,
                                       Vec3<double> *d_acc, int *d_ninter, double *d_pot, int *d_failed,
                                       int *d_strag_count,
                                       int *flat_team_out, int *flat_team_max_out, long long *flat_team_scratch_out)
{
    int flat_team = 0, flat_team_max = -1; long long flat_team_scratch = 0;
#ifdef GRAV_PAIR_HAS_OPTIONAL_ACC
    if(!gizmo_gpu_default_space_is_host()) {
        flat_team = gpu_gravtree_walk_flat_teams(ctx, d_idx, d_pos, num_active, filter_status, max_steps,
                                                 d_acc, d_ninter, d_pot, d_failed, d_strag_count, flat_team_max);
        flat_team_scratch = (long long) GRAV_FLAT_TEAM_SIZE * (long long) sizeof(grav_pair_optional_acc_t);
    }
#endif
    if(flat_team_out)         {*flat_team_out = flat_team;}
    if(flat_team_max_out)     {*flat_team_max_out = flat_team_max;}
    if(flat_team_scratch_out) {*flat_team_scratch_out = flat_team_scratch;}
    if(flat_team == 0) {
        /* Dynamic schedule, one target per iteration: per-target walk cost varies by orders of magnitude between dense and
           sparse regions (more so for the targets left after the packet walk), so on the OpenMP backend a static split of
           Peano-ordered targets leaves most threads waiting on the ones holding dense blocks. Chunk 1 also keeps every thread
           busy at small num_active, and is what nvc++ builds get whatever chunk is set (Kokkos omits the chunk from the
           pragma there). The CUDA and HIP backends ignore both the schedule and the chunk. */
        Kokkos::RangePolicy<Kokkos::Schedule<Kokkos::Dynamic>, Kokkos::IndexType<int>> walk_policy(0, num_active, Kokkos::ChunkSize(1));
        Kokkos::parallel_for("gravtree_walk_primary", walk_policy, KOKKOS_LAMBDA(int k) {
            const int a = d_pos ? d_pos[k] : k;
            if(filter_status && d_failed[a] != filter_status) {return;}
            const int target = d_idx[a];
            Vec3<double> acc;
            int ninter;
            double pot;
            grav_pair_optional_acc_t pair;
            const int ok = gpu_gravtree_walk_one(ctx, target, pair, acc, ninter, pot, max_steps);
            if(ok == 1) {
                d_acc[a] = acc;
                d_ninter[a] = ninter;
                d_pot[a] = pot;
                d_failed[a] = 0;
            } else if(ok < 0) {
                d_failed[a] = 2;   /* straggler: exceeded step cap; hand off to cooperative teams */
                if(d_strag_count) {Kokkos::atomic_inc(d_strag_count);}
            } else {
                d_failed[a] = 1;   /* met a pseudo-particle */
            }
        });
        Kokkos::fence();
        gizmo_gpu_check_last_error("gravtree_walk_primary", num_active);
    }
}

/* Every device walk predicts nodes from their MIRROR, so the mirror must describe each node's state
 * at that node's own time.  A host lazy drift advances a node and leaves its mirror behind, and
 * claims it; the claims are answered here, before every device walk, whatever else has certified
 * the tree -- O(claims), nothing when there are none.  When the claim record cannot say which nodes
 * they are (it overflowed, or its fail-safe fired) the full mirror refresh answers instead: the only
 * sweep that also rewrites nodes already at this time.  Never expected; reported.  Returns nonzero
 * when not even that succeeded, after requesting the stop: the caller must not walk. */
static int gpu_grav_answer_node_claims(integertime ti, const char *walk)
{
    if(gpu_node_dirty_bring_gravity_current(ti) == 0) {return 0;}
    static int reported_claim_fallback = 0;
    if(!reported_claim_fallback) {
        reported_claim_fallback = 1;
        printf("%s: task %d: the node claim record could not name the host-drifted nodes; refreshing every node mirror instead (reported once)\n", walk, ThisTask);
        fflush(stdout);
    }
    if(gpu_force_drift_nodes_ex(ti, /*refresh_mirrors_already_current=*/1) == 0) {return 0;}
    endrun(929702);
    return 1;
}

extern "C" int gpu_gravtree_walk_primary(int *host_candidates_left)
{
    GIZMO_GPU_ENSURE_ALL_FRESH();
    int num_active_total = (int) ActiveParticleList.size();
    /* Cleared before any early return, so the shape reported for THIS call is this call's: a
     * host-routed or empty call reports 0/0 rather than whatever the previous device call ran.
     * The give-up tally is cleared with it and for the same reason -- it was cleared only where
     * the engine runs, so a host-routed step re-reported, and re-reduced, the previous device
     * call's counts against gpu_gravtree.h's promise that they read zero on such a call. */
    {struct gpu_grav_packet_shape_t cleared = {GRAV_PACKET_MODE_NONE, 0, 0, 0, 0, 0, 0, -1, -1, 0, -1, 0}; g_packet_shape = cleared;}
    for(int r = 0; r < GRAV_PACKET_FAIL_REASONS; r++) {g_packet_fail[r] = 0;}
    g_grav_host_cand_pos.clear();
    /* How many candidates this walk leaves to the host loop: every active until this walk has
     * selected and taken some. The host loop sizes its per-thread packet workspace from it. */
    if(host_candidates_left) {*host_candidates_left = (num_active_total > 0) ? num_active_total : 0;}
    if(Ewald_iter > 0) {return 0;}
    if(num_active_total <= 0) {gpu_gravtree_sync_active_ranks_on_gpu(nullptr, 0); return 0;}

    /* The CPU walk (forcetree.cc) drifts a particle or a node whose Ti_current is stale at the
     * moment it opens it. This walk drifts nothing: the targets are the active set, drifted here
     * before the routing decision so that the candidacy test and both routes read current
     * targets, and every source it reaches -- particle or node -- is read as it stands at the walk
     * time, predicted there without being written back (gpu_grav_particle_source_at,
     * gpu_grav_node_motion_at). */
    /* Host-side wrapper in the GPU TU must use the out-of-line host accessor
     * `gizmo_host_ti_current()` (defined in core/predict.cc) rather than a
     * bare All.Ti_Current read, so the host-snapshot intent at this call
     * site stays correct even when the device-pass redirect is active. */
    integertime ti_curr_host = gizmo_host_ti_current();
    move_particles(ti_curr_host); /* drifts the ACTIVE set; every other particle is still at its own Ti_current */
    /* The SoA must exist before anything below reads or repairs the node mirror. */
    gpu_gravity_tree_acquire(MaxNodes + 1, Nodes_base, Extnodes_base);

    /* Select the particles this walk will actually cover BEFORE any device work: a step that
     * turns out to walk nothing, or that is small enough to be cheaper on the host, must not pay
     * for it.  The selection reads only particle state (ActiveParticleList, ProcessedFlag and the
     * candidacy predicate), all of which move_particles above has already brought to
     * ti_curr_host. Uses an ordered OpenMP prefix-sum compaction on large active sets so candidate
     * order stays strictly ascending in ActiveParticleList position `a`. */
    int *idx_host = (int *) mymalloc("gpu_grav_idx", num_active_total * sizeof(int));
    int num_active = 0;
    int cand_pos_ok = 0;
    /* Fast HBM-resident GPU candidate pre-filter: avoids host-fabric scans over P[]
     * (and TreeforceCandidateFrozen) on large active sets when P[] lives in device HBM.
     * Invariant: gravtree.cc zeroes ProcessedFlag[ActiveParticleList[a]] immediately before
     * calling gpu_gravtree_walk_primary() at Ewald_iter==0. */
    if(gizmo_particle_storage_is_device_resident()
       && gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) num_active_total))
    {
        int frozen_n = 0;
        const unsigned char *h_frozen = gravity_treeforce_candidate_frozen_data(&frozen_n);
        const bool have_frozen = (h_frozen != nullptr && frozen_n >= num_active_total);
        const size_t act_b = (size_t) num_active_total * sizeof(int);
        const size_t frz_b = have_frozen ? ((size_t) num_active_total * sizeof(unsigned char)) : 0u;
        const size_t flg_b = (size_t) num_active_total * sizeof(unsigned char);
        if(gizmo_device_has_room(3u * act_b + frz_b + flg_b + 64u, 0.5)) {
            int *d_act = (int *) gizmo_gpu_alloc_device(act_b, "grav_cand_act");
            int *d_out_idx = nullptr;
            int *d_out_pos = nullptr;
            int *d_ccnt = nullptr;
            int *d_coff = nullptr;
            unsigned char *d_keep = d_act ? (unsigned char *) gizmo_gpu_alloc_device(flg_b, "grav_cand_keep") : nullptr;
            unsigned char *d_frz = (d_keep && have_frozen) ? (unsigned char *) gizmo_gpu_alloc_device(frz_b, "grav_cand_frz") : nullptr;
            if(d_keep && (!have_frozen || d_frz)) {
                const Kokkos::DefaultExecutionSpace exec;
                int h_cnt = 0;
                try {
                    GIZMO_GPU_ENSURE_ALL_FRESH();
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_act, (size_t) num_active_total),
                                      Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(ActiveParticleList.data(), (size_t) num_active_total));
                    if(have_frozen) {
                        Kokkos::deep_copy(exec,
                                          Kokkos::View<unsigned char*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_frz, (size_t) num_active_total),
                                          Kokkos::View<const unsigned char*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_frozen, (size_t) num_active_total));
                    }
                    struct particle_data *kp = P;
                    const int k_hermite =
#ifdef HERMITE_INTEGRATION
                        HermiteOnlyFlag ? 1 : 0;
#else
                        0;
#endif
                    const bool k_have_frz = have_frozen;
                    Kokkos::parallel_reduce("gpu_grav_cand_mark", Kokkos::RangePolicy<>(exec, 0, num_active_total),
                                         KOKKOS_LAMBDA(const int a, int &kept) {
                        const int i = d_act[a];
                        unsigned char keep = 1u;
                        if(kp[i].Mass <= 0) {keep = 0u;}
#ifdef HERMITE_INTEGRATION
                        if(keep && k_hermite && !eligible_for_hermite(i, kp)) {keep = 0u;}
#endif
#ifdef ADAPTIVE_TREEFORCE_UPDATE
                        if(keep && k_have_frz && !d_frz[a]) {keep = 0u;}
#else
                        (void) k_have_frz;
#endif
                        d_keep[a] = keep;
                        kept += (int)keep;
                    }, h_cnt);
                    exec.fence("gpu_grav_cand_mark");
                    if(!gizmo_gpu_check_last_error("gpu_grav_cand_mark", num_active_total, 0)
                       && h_cnt >= 0 && h_cnt <= num_active_total)
                    {
                        bool compact_ok = true;
                        num_active = h_cnt;
                        if(num_active == num_active_total) {
                            memcpy(idx_host, ActiveParticleList.data(), (size_t)num_active * sizeof(int));
                            if(gravity_walk_route_to_host(num_active)) {
                                g_grav_host_cand_pos.resize((size_t)num_active);
                                for(int a = 0; a < num_active; a++) g_grav_host_cand_pos[(size_t)a] = a;
                            }
                        } else if(num_active > 0) {
                            const int chunk = 256;
                            const int n_chunks = (num_active_total + chunk - 1) / chunk;
                            d_ccnt = (int *)gizmo_gpu_alloc_device((size_t)n_chunks * sizeof(int), "grav_cand_ccnt");
                            d_coff = d_ccnt ? (int *)gizmo_gpu_alloc_device((size_t)(n_chunks + 1) * sizeof(int), "grav_cand_coff") : nullptr;
                            d_out_idx = d_coff ? (int *)gizmo_gpu_alloc_device(act_b, "grav_cand_idx") : nullptr;
                            d_out_pos = d_out_idx ? (int *)gizmo_gpu_alloc_device(act_b, "grav_cand_pos") : nullptr;
                            if(!d_out_pos) {
                                num_active = 0; compact_ok = false;
                            } else {
                                Kokkos::parallel_for("gpu_grav_cand_chunk_count", Kokkos::RangePolicy<>(exec, 0, n_chunks), KOKKOS_LAMBDA(const int c) {
                                    int n = 0;
                                    const int lo = c * chunk;
                                    const int hi = (lo + chunk < num_active_total) ? lo + chunk : num_active_total;
                                    for(int a = lo; a < hi; a++) n += (int)d_keep[a];
                                    d_ccnt[c] = n;
                                });
                                std::vector<int> h_ccnt((size_t)n_chunks), h_coff((size_t)n_chunks + 1, 0);
                                Kokkos::deep_copy(exec,
                                    Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_ccnt.data(), h_ccnt.size()),
                                    Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_ccnt, h_ccnt.size()));
                                exec.fence("gpu_grav_cand_chunk_counts");
                                for(int c = 0; c < n_chunks; c++) h_coff[(size_t)c + 1] = h_coff[(size_t)c] + h_ccnt[(size_t)c];
                                Kokkos::deep_copy(exec,
                                    Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_coff, h_coff.size()),
                                    Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_coff.data(), h_coff.size()));
                                Kokkos::parallel_for("gpu_grav_cand_chunk_place", Kokkos::RangePolicy<>(exec, 0, n_chunks), KOKKOS_LAMBDA(const int c) {
                                    int w = d_coff[c];
                                    const int lo = c * chunk;
                                    const int hi = (lo + chunk < num_active_total) ? lo + chunk : num_active_total;
                                    for(int a = lo; a < hi; a++) if(d_keep[a]) {d_out_idx[w] = d_act[a]; d_out_pos[w++] = a;}
                                });
                                Kokkos::deep_copy(exec,
                                    Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(idx_host, (size_t)num_active),
                                    Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_out_idx, (size_t)num_active));
                                if(gravity_walk_route_to_host(num_active)) {
                                    g_grav_host_cand_pos.resize((size_t)num_active);
                                    Kokkos::deep_copy(exec,
                                        Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(g_grav_host_cand_pos.data(), (size_t)num_active),
                                        Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_out_pos, (size_t)num_active));
                                }
                                exec.fence("gpu_grav_cand_chunked");
                                if(gizmo_gpu_check_last_error("gpu_grav_cand_chunked", num_active_total, 0)) {
                                    num_active = 0; compact_ok = false;
                                }
                            }
                        }
                        if(compact_ok) {cand_pos_ok = 1;}
                    }
                } catch(const std::exception &) {
                    try {exec.fence("gpu_grav_cand_err");} catch(...) {}
                    g_grav_host_cand_pos.clear();
                    num_active = 0;
                    cand_pos_ok = 0;
                }
            }
            if(d_frz)     {gizmo_gpu_free_device(d_frz);}
            if(d_keep)    {gizmo_gpu_free_device(d_keep);}
            if(d_coff)    {gizmo_gpu_free_device(d_coff);}
            if(d_ccnt)    {gizmo_gpu_free_device(d_ccnt);}
            if(d_out_pos) {gizmo_gpu_free_device(d_out_pos);}
            if(d_out_idx) {gizmo_gpu_free_device(d_out_idx);}
            if(d_act)     {gizmo_gpu_free_device(d_act);}
        }
    }
#ifdef _OPENMP
    if(!cand_pos_ok) {
        const int use_omp_cand = (num_active_total >= 8192) &&
            gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) num_active_total);
        if(use_omp_cand) {
            cand_pos_ok = 1;
            const int nthr = omp_get_max_threads();
            std::vector<std::vector<int>> thr_pos;
            try {
                thr_pos.resize((size_t) nthr);
                int omp_oom = 0;
                #pragma omp parallel
                {
                    const int tid = omp_get_thread_num();
                    const int nt  = omp_get_num_threads();
                    const int lo  = (int) (((long long) tid * num_active_total) / nt);
                    const int hi  = (int) (((long long) (tid + 1) * num_active_total) / nt);
                    auto &local = thr_pos[(size_t) tid];
                    try {
                        for(int a = lo; a < hi; a++) {
                            const int i = ActiveParticleList[a];
                            if(ProcessedFlag[i]) {continue;}
                            if(!gravity_treewalk_candidate_prewalk(i, a)) {continue;}
                            local.push_back(a);
                        }
                    } catch(const std::bad_alloc &) {
                        #pragma omp atomic write
                        omp_oom = 1;
                    }
                }
                if(omp_oom) {
                    cand_pos_ok = 0;
                } else {
                    std::vector<int> offsets((size_t) nthr + 1, 0);
                    for(int t = 0; t < nthr; t++) {offsets[(size_t) t + 1] = offsets[(size_t) t] + (int) thr_pos[(size_t) t].size();}
                    num_active = offsets[(size_t) nthr];
                    if(num_active > 0) {
                        g_grav_host_cand_pos.resize((size_t) num_active);
                        #pragma omp parallel for schedule(static)
                        for(int t = 0; t < nthr; t++) {
                            const auto &local = thr_pos[(size_t) t];
                            const int base = offsets[(size_t) t];
                            for(size_t k = 0; k < local.size(); k++) {
                                const int a = local[k];
                                g_grav_host_cand_pos[(size_t) (base + (int) k)] = a;
                                idx_host[base + (int) k] = ActiveParticleList[a];
                            }
                        }
                    }
                }
            } catch(const std::bad_alloc &) {
                cand_pos_ok = 0;
            }
        }
    }
#endif
    if(!cand_pos_ok) {
        g_grav_host_cand_pos.clear();
        num_active = 0;
        bool record_pos = true;
        for(int a = 0; a < num_active_total; a++) {
            int i = ActiveParticleList[a];
            if(ProcessedFlag[i]) {continue;}
            /* SSOT pre-walk candidacy (Mass>0 + Hermite eligibility + needs_new_treeforce):
             * the GPU pre-pass must use the same candidate set as the CPU primary walk +
             * finalization, or it leaves a non-candidate's GravAccel fresh-written but raw.
             * ProcessedFlag is intentionally left unset on a candidacy skip here (matches
             * the CPU primary walk: a cached/extrapolated particle is finalized later). */
            if(!gravity_treewalk_candidate_prewalk(i, a)) {continue;}
            idx_host[num_active++] = i;
            if(record_pos) {
                try {g_grav_host_cand_pos.push_back(a);}
                catch(const std::bad_alloc &) {g_grav_host_cand_pos.clear(); record_pos = false;}
            }
        }
    }
    if(host_candidates_left) {*host_candidates_left = num_active;}
    gpu_gravtree_sync_active_ranks_on_gpu(idx_host, num_active);
    if(num_active <= 0) {g_grav_host_cand_pos.clear(); myfree(idx_host); return 0;}

    /* Few enough candidates (and below GravityHostWalkMaxWork heavy-straggler override)
     * that the host walk is the cheaper route. Returning with ProcessedFlag untouched
     * and g_grav_host_cand_pos populated lets gravity_primary_loop walk only these
     * num_active candidates instead of rescanning all of ActiveParticleList. */
    if(gravity_walk_route_to_host_ex(idx_host, num_active)) {myfree(idx_host); return 0;}
    g_grav_host_cand_pos.clear();
    const long long grav_est_total_ia = gravity_walk_estimate_work(idx_host, num_active, NULL);

    /* Restore ascending particle-index (= Peano-Hilbert spatial) order for device walks so
     * adjacent GPU warp lanes share tree paths and L1/L2 cache lines without disturbing
     * host OpenMP ActiveParticleList load balance. */
    if(num_active > 1 && gizmo_gpu_default_space_is_host() == 0) {
        bool sorted = true;
        for(int k = 1; k < num_active; k++) {if(idx_host[k] < idx_host[k - 1]) {sorted = false; break;}}
        if(!sorted) {
            const int n_part = NumPart;
            const size_t n_words = (n_part > 0) ? (((size_t) n_part + 63u) >> 6) : 0u;
            bool done = false;
            if(n_words > 0 && (size_t) num_active >= n_words) {
                try {
                    static std::vector<uint64_t> bits;
                    if(bits.size() < n_words) {bits.resize(n_words);}
                    std::fill(bits.begin(), bits.begin() + n_words, 0ULL);
                    bool in_range = true;
                    for(int k = 0; k < num_active; k++) {
                        const int id = idx_host[k];
                        if(id < 0 || id >= n_part) {in_range = false; break;}
                        const uint64_t mask = 1ULL << (id & 63);
                        if(bits[(size_t) id >> 6] & mask) {in_range = false; break;}
                        bits[(size_t) id >> 6] |= mask;
                    }
                    if(in_range) {
                        int out = 0;
                        for(size_t w = 0; w < n_words; w++) {
                            uint64_t m = bits[w];
                            const int base = (int) (w << 6);
                            while(m) {
                                const int b = __builtin_ctzll(m);
                                idx_host[out++] = base + b;
                                m &= (m - 1ULL);
                            }
                        }
                        if(out == num_active) {done = true;}
                    }
                } catch(const std::bad_alloc &) {
                    done = false;
                }
            }
            if(!done) {std::sort(idx_host, idx_host + num_active);}
        }
    }

    /* Acquire the arena (P_dev + CellP_dev in SharedSpace) */
    gpu_particles_arena_set_site("gpu_gravtree_walk_primary");
    gpu_particles_arena_acquire(NumPart, P, CellP);
    struct particle_data    *P_dev    = gpu_particles_arena_P();
    struct gas_cell_data    *CellP_dev = gpu_particles_arena_CellP();

    int min_nodes = MaxNodes + 1;
    gpu_gravity_tree_acquire(min_nodes, Nodes_base, Extnodes_base);
    /* soa->nextnode_aux aliases UVM Nextnode[] (set by
     * force_treeallocate); no per-walk memcpy needed. */
    struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    /* CellP is legitimately NULL on a gas-free (DM-only) problem (TotN_gas==0).
     * Every CellP_dev use in this walk + post-walk scatter is gas-gated
     * (device: valid_gas_particle_for_rt / ptype==0; host scatter: Type==0),
     * so a null CellP_dev is safe there. Only require it when gas exists. */
    const bool need_cellp = (All.TotN_gas > 0);   /* host read; bare All.* is safe in GPU-TU host code (all-mirror) */
    if(!P_dev || !soa || (need_cellp && !CellP_dev)) {
        printf("gpu_gravtree_walk_primary: failed to acquire arena or tree SoA\n");
        endrun(913200);
        myfree(idx_host);   /* LIFO mymalloc cleanup before drain */
        return 1;
    }

    int treeBase = All.TreeNodeIndexBase;
    int treeParticleSlots_snap = All.TreeParticleSlots;
    int maxNodes_snap = MaxNodes;
    int maxForeignNodes_snap = MaxForeignNodes;    /* LET */
    const struct gpu_gravity_tree_soa_t soa_snap = *soa;
#ifdef GRAVITY_HYBRID_OPENING_CRIT
    /* host-evaluate the first-step predicate once; captured by value into the device walk */
    int is_first_step_snap = (All.Ti_Current == 0 && RestartFlag != 1);
#endif

#ifdef PMGRID
    double rcut_snap     = All.Rcut[0];
    double rcut2_snap    = rcut_snap * rcut_snap;
    double asmthfac_snap = 0.5 / All.Asmth[0] * (GIZMO_GPU_GRAVTREE_NTAB / 3.0);
    /* shortrange_table is a host global (forcetree.cc); the SharedSpace mirror the
     * kernel reads is seeded once per run, not per call. */
    if(gpu_shortrange_tables_acquire() != 0) {
        myfree(idx_host);
        return 1;
    }
#endif
    /* read-only PM short-range config captured by value into the device walk (empty when
     * !PMGRID; per-target PLACEHIGHRESREGION override happens inside the walk on its copy). */
    grav_pm_shortrange_t pm_snap{};
#ifdef PMGRID
    pm_snap.rcut = rcut_snap; pm_snap.rcut2 = rcut2_snap; pm_snap.asmthfac = asmthfac_snap;
    pm_snap.shortrange_tab = g_d_shortrange_tab;
#ifdef EVALPOTENTIAL
    pm_snap.shortrange_pot_tab = g_d_shortrange_pot_tab;
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
    pm_snap.shortrange_tidal_tab = g_d_shortrange_tidal_tab;
#endif
#endif

    /* Scratch arrays for per-target results, carved from a persistent grow-only SharedSpace block */
    const struct grav_walk_scratch_plan scratch = grav_walk_scratch_plan_for(num_active, 1);
    char *scratch_block = gpu_grav_walk_scratch_acquire(scratch.bytes);
    if(!scratch_block) {
        printf("gpu_gravtree_walk_primary: kokkos_malloc failed\n");
        endrun(913201);
        myfree(idx_host);   /* LIFO mymalloc cleanup before drain */
        return 1;
    }
    int          *d_idx    = (int *)          (scratch_block + scratch.idx);
    int          *d_failed = (int *)          (scratch_block + scratch.failed);
    Vec3<double> *d_acc    = (Vec3<double> *) (scratch_block + scratch.acc);
    int          *d_ninter = (int *)          (scratch_block + scratch.ninter);
    double       *d_pot    = (double *)       (scratch_block + scratch.pot);
    int          *d_fail_by_reason = (int *) (scratch_block + scratch.fail_by_reason);
    int          *d_strag_count    = (int *) (scratch_block + scratch.strag_count);
    memcpy(d_idx, idx_host, num_active * sizeof(int));
    memset(d_failed, 0, num_active * sizeof(int));
    memset(d_fail_by_reason, 0, GRAV_PACKET_FAIL_REASONS * sizeof(int));
    d_strag_count[0] = 0;
    for(int r = 0; r < GRAV_PACKET_FAIL_REASONS; r++) {g_packet_fail[r] = 0;}

    /* The tables a prediction reads, refreshed once for the call: every source is read at the walk
     * time from wherever it stands, and the Hermite source prediction shares them. */
    struct DriftKickTableView tables_snap;
    if(drift_kick_table_mirror_refresh(&tu_drift_kick_table_dev, &tables_snap) != 0) {
        myfree(idx_host);   /* soft bad-stop already requested: no launch without the tables a prediction reads */
        return 1;
    }
    struct gpu_grav_time_fault_t *time_fault = (struct gpu_grav_time_fault_t *) (scratch_block + scratch.time_fault);
    memset(time_fault, 0, sizeof(struct gpu_grav_time_fault_t));

    gpu_grav_walk_ctx_t ctx{};
    ctx.treeBase = treeBase; ctx.treeParticleSlots = treeParticleSlots_snap;
    ctx.maxNodes = maxNodes_snap; ctx.maxForeignNodes = maxForeignNodes_snap;
    ctx.P_dev = P_dev; ctx.CellP_dev = CellP_dev; ctx.ti = ti_curr_host; ctx.tree_soa = soa_snap;
    ctx.Extnodes = Extnodes; ctx.tables = tables_snap; ctx.time_fault = time_fault;
#ifdef GRAVITY_HYBRID_OPENING_CRIT
    ctx.is_first_step = is_first_step_snap;
#endif
    ctx.pm = pm_snap;

    if(gpu_grav_answer_node_claims(ti_curr_host, "gpu_gravtree_walk_primary") != 0) {
        myfree(idx_host);   /* LIFO mymalloc cleanup before drain */
        return 1;   /* soft bad-stop: never walk a mirror that could not be brought up to date; drains at next poll */
    }


    /* Per-particle gravity source inputs (RT luminosity / sink bolometric luminosity /
     * CR injection), evaluated via the shared SSOT helper gravtree_fill_particle_source_
     * inputs(). Two modes, same physics:
     *   EAGER: one host pass over all NumPart fills dense SharedSpace arrays the kernel
     *          reads by particle id.
     *   LAZY:  no dense arrays and no O(NumPart) pass -- the kernel evaluates the same
     *          helper on-device at each local particle-open, so the cost scales with the
     *          active set rather than NumPart.
     * Selected by the active-count threshold below; the result is identical either way. */
    const bool dev_res = (gizmo_particle_storage_is_device_resident() != 0);
    const int leaf_pack_min_active = dev_res ? 4096 : 257;
    const long long leaf_pack_work_mult = dev_res ? 16LL : 4LL;
    const bool want_leaf_pack =
        (gizmo_gpu_default_space_is_host() == 0 && num_active >= leaf_pack_min_active && NumPart > 0 &&
         (((long long) num_active * 64LL >= (long long) NumPart) ||
          (grav_est_total_ia >= leaf_pack_work_mult * (long long) NumPart)));

    bool use_lazy_source = false;
#if defined(GRAVTREE_SOURCE_LAZY_SUPPORTED) && (defined(RT_USE_GRAVTREE) || defined(SINK_PHOTONMOMENTUM) || defined(COSMIC_RAY_SUBGRID_LEBRON))
    /* Use lazy below the leaf-pack active-count floor or on sparse, low-work walks
     * where O(NumPart) prefill does not amortize. On larger walks, eager source arrays
     * avoid repeated per-leaf stellar/sink luminosity evaluations. */
    {
        const double GRAVTREE_SOURCE_LAZY_FRAC = 0.01;
        use_lazy_source = (num_active < leaf_pack_min_active) ||
                          (!want_leaf_pack && ((double)num_active < GRAVTREE_SOURCE_LAZY_FRAC * (double)NumPart));
    }
#endif

    bool using_dev_src_pool = false;
#if defined(GRAVTREE_SOURCE_DEVICE_TU) && (defined(RT_USE_GRAVTREE) || defined(SINK_PHOTONMOMENTUM) || defined(COSMIC_RAY_SUBGRID_LEBRON))
    struct GravSrcInUseGuard {
        int *flag;
        ~GravSrcInUseGuard() { if(flag) {*flag = 0;} }
    } grav_src_guard{&g_grav_src_in_use};
    if(!use_lazy_source && gizmo_gpu_default_space_is_host() == 0 && NumPart > 0) {
        if(grav_src_dev_acquire(NumPart)) {
            g_grav_src_in_use = 1;
            using_dev_src_pool = true;
        } else {
            /* Graceful OOM fallback: evaluate source payload lazily on-device instead of failing. */
            use_lazy_source = true;
        }
    }
#endif

#ifdef RT_USE_GRAVTREE
    MyFloat *d_src_lum = NULL;
#ifdef CHIMES_STELLAR_FLUXES
    double *d_src_lum_G0 = NULL, *d_src_lum_ion = NULL;
#endif
    if(!use_lazy_source) {
#if defined(GRAVTREE_SOURCE_DEVICE_TU)
        if(using_dev_src_pool) {
            d_src_lum = g_grav_src_lum;
#ifdef CHIMES_STELLAR_FLUXES
            d_src_lum_G0  = g_grav_src_lum_G0;
            d_src_lum_ion = g_grav_src_lum_ion;
#endif
        } else
#endif
        {
            long sz = (long)NumPart * N_RT_FREQ_BINS * sizeof(MyFloat);
            d_src_lum = (MyFloat *) gizmo_gpu_alloc_shared(sz, "gravity_walk");
            if(!d_src_lum) {printf("gpu_gravtree_walk_primary: d_src_lum alloc failed\n"); endrun(913202); myfree(idx_host); return 1;}
            memset(d_src_lum, 0, sz);
#ifdef CHIMES_STELLAR_FLUXES
            long szc = (long)NumPart * CHIMES_LOCAL_UV_NBINS * sizeof(double);
            d_src_lum_G0  = (double *) gizmo_gpu_alloc_shared(szc, "gravity_walk");
            d_src_lum_ion = (double *) gizmo_gpu_alloc_shared(szc, "gravity_walk");
            if(!d_src_lum_G0 || !d_src_lum_ion) {printf("gpu_gravtree_walk_primary: CHIMES lum alloc failed\n"); endrun(913203); myfree(idx_host); return 1;}
            memset(d_src_lum_G0,  0, szc);
            memset(d_src_lum_ion, 0, szc);
#endif
        }
    }
#endif /* RT_USE_GRAVTREE */

#ifdef SINK_PHOTONMOMENTUM
    MyFloat       *d_bh_lum   = NULL;
    Vec3<MyFloat> *d_bh_angle = NULL;
    if(!use_lazy_source) {
#if defined(GRAVTREE_SOURCE_DEVICE_TU)
        if(using_dev_src_pool) {
            d_bh_lum   = g_grav_bh_lum;
            d_bh_angle = g_grav_bh_angle;
        } else
#endif
        {
            long sz_lum  = (long)NumPart * sizeof(MyFloat);
            long sz_ang  = (long)NumPart * sizeof(Vec3<MyFloat>);
            d_bh_lum   = (MyFloat *)       gizmo_gpu_alloc_shared(sz_lum, "gravity_walk");
            d_bh_angle = (Vec3<MyFloat> *) gizmo_gpu_alloc_shared(sz_ang, "gravity_walk");
            if(!d_bh_lum || !d_bh_angle) {printf("gpu_gravtree_walk_primary: bh_lum alloc failed\n"); endrun(913210); myfree(idx_host); return 1;}
            memset(d_bh_lum,   0, sz_lum);
            memset(d_bh_angle, 0, sz_ang);
        }
    }
#endif /* SINK_PHOTONMOMENTUM */

#ifdef COSMIC_RAY_SUBGRID_LEBRON
    MyFloat *d_cr_inject = NULL;
    /* per-step CR-age scalar: needed by the walk's CR gate in BOTH modes (cr_active_gate
     * + grav_cr_lebron_accumulate), so it is computed unconditionally, NOT inside the
     * eager-only dense-array block. Lazy skips only the d_cr_inject ARRAY. */
    double   t_max_cr    = 0.0;
    if(All.Time > All.TimeBegin) {
        double t_gyr = evaluate_time_since_t_initial_in_Gyr(All.TimeBegin);
        if(t_gyr > 1.0) {t_gyr = 1.0;}
        t_max_cr = t_gyr / UNIT_TIME_IN_GYR;     /* per-step scalar; computed once, not per-particle */
    }
    if(!use_lazy_source) {
#if defined(GRAVTREE_SOURCE_DEVICE_TU)
        if(using_dev_src_pool) {
            d_cr_inject = g_grav_cr_inject;
        } else
#endif
        {
            long sz = (long)NumPart * sizeof(MyFloat);
            d_cr_inject = (MyFloat *) gizmo_gpu_alloc_shared(sz, "gravity_walk");
            if(!d_cr_inject) {printf("gpu_gravtree_walk_primary: cr_inject alloc failed\n"); endrun(913211); myfree(idx_host); return 1;}
            memset(d_cr_inject, 0, sz);
        }
    }
#endif /* COSMIC_RAY_SUBGRID_LEBRON */

    /* EAGER source payload arrays and compact leaf-pack array: fuse into a single
     * O(NumPart) sweep when both run on device so coherent host-ATS storage pays
     * one NVLink-C2C pass over P_dev[]/CellP_dev[] instead of two. */
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_ENABLED
    struct GravLeafPackInUseGuard {
        int *flag;
        ~GravLeafPackInUseGuard() { if(flag) {*flag = 0;} }
    } grav_leaf_pack_guard{&g_grav_leaf_pack_in_use};
    gpu_grav_leaf_pack_t *d_lp_fused = NULL;
    bool fused_src_and_lp = false;
    if(want_leaf_pack) {
        d_lp_fused = grav_leaf_pack_acquire(NumPart);
        if(d_lp_fused) {g_grav_leaf_pack_in_use = 1;}
    }
#endif
#if defined(RT_USE_GRAVTREE) || defined(SINK_PHOTONMOMENTUM) || defined(COSMIC_RAY_SUBGRID_LEBRON)
    if(!use_lazy_source) {
#if defined(GRAVTREE_SOURCE_DEVICE_TU)
        const int N_src_fill = NumPart;
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_ENABLED
        if(d_lp_fused) {
            const integertime ti_lp = ctx.ti;
            const struct DriftKickTableView tables_lp = ctx.tables;
            Kokkos::parallel_for("grav_fill_sources_and_leaf_pack", Kokkos::RangePolicy<>(0, N_src_fill),
                KOKKOS_LAMBDA(const int p) {
                    struct gravtree_source_inputs_t in;
                    gravtree_fill_particle_source_inputs(p, P_dev, CellP_dev, &in);
#ifdef RT_USE_GRAVTREE
                    if(in.rt_active) {
                        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {d_src_lum[(long)p * N_RT_FREQ_BINS + kf] = in.src_lum[kf];}
#ifdef CHIMES_STELLAR_FLUXES
                        for(int kf = 0; kf < CHIMES_LOCAL_UV_NBINS; kf++) {
                            d_src_lum_G0[(long)p * CHIMES_LOCAL_UV_NBINS + kf]  = in.src_lum_G0[kf];
                            d_src_lum_ion[(long)p * CHIMES_LOCAL_UV_NBINS + kf] = in.src_lum_ion[kf];
                        }
#endif
                    } else {
                        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {d_src_lum[(long)p * N_RT_FREQ_BINS + kf] = 0;}
#ifdef CHIMES_STELLAR_FLUXES
                        for(int kf = 0; kf < CHIMES_LOCAL_UV_NBINS; kf++) {
                            d_src_lum_G0[(long)p * CHIMES_LOCAL_UV_NBINS + kf]  = 0;
                            d_src_lum_ion[(long)p * CHIMES_LOCAL_UV_NBINS + kf] = 0;
                        }
#endif
                    }
#endif
#ifdef SINK_PHOTONMOMENTUM
                    if(in.bh_active) {
                        d_bh_lum[p]   = in.bh_lum;
                        d_bh_angle[p] = in.bh_angle;
                    } else {
                        d_bh_lum[p]   = 0;
                        d_bh_angle[p] = Vec3<MyFloat>{0, 0, 0};
                    }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
                    d_cr_inject[p] = in.cr_inject;
#endif
                    gpu_grav_leaf_pack_t lp{};
                    const gpu_grav_particle_now_t motion = gpu_grav_particle_source_at(P_dev, CellP_dev, p, ti_lp, tables_lp, nullptr);
                    lp.pos[0] = motion.pos[0];
                    lp.pos[1] = motion.pos[1];
                    lp.pos[2] = motion.pos[2];
                    lp.mass   = motion.mass;
                    lp.h_p    = gpu_force_softening_kernel_radius(P_dev, p);
                    lp.type   = P_dev[p].Type;
                    lp._pad0  = (P_dev[p].Ti_current > ti_lp) ? 1 : 0;
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
                    lp.dustmass = treecol_pixels_dust_mass_readonly(p, motion.mass, P_dev, CellP_dev);
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORGAS)
                    lp.zeta_sec = (lp.type == 0) ? gpu_get_ags_zeta(P_dev, p) : 0.0;
#elif defined(ADAPTIVE_GRAVSOFT_FORALL)
                    lp.zeta_sec = gpu_get_ags_zeta(P_dev, p);
#endif
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_WITH_VEL
                    lp.vel[0] = motion.vel[0];
                    lp.vel[1] = motion.vel[1];
                    lp.vel[2] = motion.vel[2];
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
                    lp.max_feedback_vel = (double) P_dev[p].MaxFeedbackVel;
#endif
#endif
                    d_lp_fused[p] = lp;
                });
            fused_src_and_lp = true;
        } else
#endif
        Kokkos::parallel_for("grav_fill_sources_eager", Kokkos::RangePolicy<>(0, N_src_fill),
            KOKKOS_LAMBDA(const int p) {
                struct gravtree_source_inputs_t in;
                gravtree_fill_particle_source_inputs(p, P_dev, CellP_dev, &in);
#ifdef RT_USE_GRAVTREE
                if(in.rt_active) {
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {d_src_lum[(long)p * N_RT_FREQ_BINS + kf] = in.src_lum[kf];}
#ifdef CHIMES_STELLAR_FLUXES
                    for(int kf = 0; kf < CHIMES_LOCAL_UV_NBINS; kf++) {
                        d_src_lum_G0[(long)p * CHIMES_LOCAL_UV_NBINS + kf]  = in.src_lum_G0[kf];
                        d_src_lum_ion[(long)p * CHIMES_LOCAL_UV_NBINS + kf] = in.src_lum_ion[kf];
                    }
#endif
                } else {
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {d_src_lum[(long)p * N_RT_FREQ_BINS + kf] = 0;}
#ifdef CHIMES_STELLAR_FLUXES
                    for(int kf = 0; kf < CHIMES_LOCAL_UV_NBINS; kf++) {
                        d_src_lum_G0[(long)p * CHIMES_LOCAL_UV_NBINS + kf]  = 0;
                        d_src_lum_ion[(long)p * CHIMES_LOCAL_UV_NBINS + kf] = 0;
                    }
#endif
                }
#endif
#ifdef SINK_PHOTONMOMENTUM
                if(in.bh_active) {
                    d_bh_lum[p]   = in.bh_lum;
                    d_bh_angle[p] = in.bh_angle;
                } else {
                    d_bh_lum[p]   = 0;
                    d_bh_angle[p] = Vec3<MyFloat>{0, 0, 0};
                }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
                d_cr_inject[p] = in.cr_inject;
#endif
            });
#else
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) NumPart))
#endif
        for(int p = 0; p < NumPart; p++) {
            struct gravtree_source_inputs_t in;
            gravtree_fill_particle_source_inputs(p, P, CellP, &in);
#ifdef RT_USE_GRAVTREE
            if(in.rt_active) {
                int kf;
                for(kf = 0; kf < N_RT_FREQ_BINS; kf++) {d_src_lum[(long)p * N_RT_FREQ_BINS + kf] = in.src_lum[kf];}
#ifdef CHIMES_STELLAR_FLUXES
                for(kf = 0; kf < CHIMES_LOCAL_UV_NBINS; kf++) {
                    d_src_lum_G0[(long)p * CHIMES_LOCAL_UV_NBINS + kf]  = in.src_lum_G0[kf];
                    d_src_lum_ion[(long)p * CHIMES_LOCAL_UV_NBINS + kf] = in.src_lum_ion[kf];
                }
#endif
            }
#endif
#ifdef SINK_PHOTONMOMENTUM
            if(in.bh_active) {
                d_bh_lum[p]   = in.bh_lum;
                d_bh_angle[p] = in.bh_angle;
            }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
            if(in.cr_inject != 0) {d_cr_inject[p] = in.cr_inject;}
#endif
        }
#endif
    }
#endif

#ifdef RT_USE_GRAVTREE
    struct gpu_rt_walk_data_t rt_data_snap;
    rt_data_snap.src_lum = d_src_lum;
#ifdef CHIMES_STELLAR_FLUXES
    rt_data_snap.src_lum_G0  = d_src_lum_G0;
    rt_data_snap.src_lum_ion = d_src_lum_ion;
#endif
#endif /* RT_USE_GRAVTREE */
#ifdef SINK_PHOTONMOMENTUM
    struct gpu_sink_walk_data_t sink_data_snap;
    sink_data_snap.bh_lum   = d_bh_lum;
    sink_data_snap.bh_angle = d_bh_angle;
#endif /* SINK_PHOTONMOMENTUM */
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    struct gpu_cr_walk_data_t cr_data_snap;
    cr_data_snap.cr_inject = d_cr_inject;
    cr_data_snap.t_max_cr  = t_max_cr;
#endif /* COSMIC_RAY_SUBGRID_LEBRON */

    /* Release optional per-call SharedSpace payload buffers (persistent HBM pool is retained
     * and reclaimed via gpu_gravtree_hbm_trim_if_idle / gpu_gravtree_tables_release). */
    auto release_payload_buffers = [&]() {
        if(using_dev_src_pool) {return;}
#ifdef RT_USE_GRAVTREE
#ifdef CHIMES_STELLAR_FLUXES
        if(d_src_lum_ion) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_src_lum_ion); d_src_lum_ion = NULL;}
        if(d_src_lum_G0)  {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_src_lum_G0);  d_src_lum_G0  = NULL;}
#endif
        if(d_src_lum) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_src_lum); d_src_lum = NULL;}
#endif
#ifdef SINK_PHOTONMOMENTUM
        if(d_bh_angle) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_bh_angle); d_bh_angle = NULL;}
        if(d_bh_lum)   {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_bh_lum);   d_bh_lum   = NULL;}
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
        if(d_cr_inject){Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_cr_inject); d_cr_inject = NULL;}
#endif
    };



#ifdef RT_USE_GRAVTREE
    const struct gpu_rt_walk_data_t rt_data_dev = rt_data_snap;
#endif
#ifdef SINK_PHOTONMOMENTUM
    const struct gpu_sink_walk_data_t sink_data_dev = sink_data_snap;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    const struct gpu_cr_walk_data_t cr_data_dev = cr_data_snap;
#endif

    /* Ewald periodic-image potential correction (pure-tree periodic + EVALPOTENTIAL).
     * Acquire the table once (idempotent). This build requires the correction, so a
     * missing table is a hard stop that aborts the primary walk -- never a silent
     * skip of the term. */
    struct gpu_ewald_pot_data_t ewald_pot_snap;
    ewald_pot_snap.potcorr = NULL; ewald_pot_snap.fac_intp = 0.0; ewald_pot_snap.active = 0;
#ifdef GIZMO_GPU_EWALD_POT_CORRECTION
    if(gpu_ewald_acquire_pot_data(&ewald_pot_snap) != 0) {
        printf("gpu_gravtree_walk_primary: Ewald potential-correction table unavailable; EVALPOTENTIAL periodic build requires it\n");
        endrun(913212);
        release_payload_buffers();
        myfree(idx_host);   /* LIFO mymalloc cleanup; do not launch the walk with the term disabled */
        return 1;
    }
#endif
    const struct gpu_ewald_pot_data_t ewald_pot_dev = ewald_pot_snap;

#ifdef HERMITE_INTEGRATION
    struct gpu_hermite_walk_data_t hermite_dev;
    hermite_dev.state = HermiteWalk;
#ifdef HERMITE_FOREIGN_SOURCE_TABLE
    hermite_dev.ghost = HermiteGhostTab;
    hermite_dev.n_ghost = NHermiteGhost;
    hermite_dev.foreign_leaf_id = ForeignLeafID;
#endif
#endif

    /* Invariant guard: reset the per-walk counter and deduplicated shortfall set. */
    gpu_grav_reset_shortfall_nodes();

    /* The rest of the context: the source payload arrays and the Hermite and Ewald state.  The
     * pointers it holds are SharedSpace / captured-snapshot addresses valid for the launch. */
#ifdef RT_USE_GRAVTREE
    ctx.rt_data = rt_data_dev;
#endif
#ifdef SINK_PHOTONMOMENTUM
    ctx.sink_data = sink_data_dev;
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
    ctx.cr_data = cr_data_dev;
#endif
    ctx.use_lazy_source = use_lazy_source;
#ifdef HERMITE_INTEGRATION
    ctx.hermite = hermite_dev;
#endif
    ctx.ewald_pot = ewald_pot_dev;
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_ENABLED
    ctx.d_leaf_pack = NULL;
    ctx.leaf_pack_count = 0;
    if(d_lp_fused) {
        const int n_lp = NumPart;
        if(!fused_src_and_lp) {
            const integertime ti_lp = ctx.ti;
            const struct DriftKickTableView tables_lp = ctx.tables;
            Kokkos::parallel_for("grav_fill_leaf_pack", Kokkos::RangePolicy<>(0, n_lp),
                KOKKOS_LAMBDA(const int p) {
                    gpu_grav_leaf_pack_t lp{};
                    const gpu_grav_particle_now_t motion = gpu_grav_particle_source_at(P_dev, CellP_dev, p, ti_lp, tables_lp, nullptr);
                    lp.pos[0] = motion.pos[0];
                    lp.pos[1] = motion.pos[1];
                    lp.pos[2] = motion.pos[2];
                    lp.mass   = motion.mass;
                    lp.h_p    = gpu_force_softening_kernel_radius(P_dev, p);
                    lp.type   = P_dev[p].Type;
                    lp._pad0  = (P_dev[p].Ti_current > ti_lp) ? 1 : 0; /* deferred to gpu_grav_evaluate_leaf so faults fire only for visited leaves */
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
                    lp.dustmass = treecol_pixels_dust_mass_readonly(p, motion.mass, P_dev, CellP_dev);
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORGAS)
                    lp.zeta_sec = (lp.type == 0) ? gpu_get_ags_zeta(P_dev, p) : 0.0;
#elif defined(ADAPTIVE_GRAVSOFT_FORALL)
                    lp.zeta_sec = gpu_get_ags_zeta(P_dev, p);
#endif
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_WITH_VEL
                    lp.vel[0] = motion.vel[0];
                    lp.vel[1] = motion.vel[1];
                    lp.vel[2] = motion.vel[2];
#if defined(SINGLE_STAR_TIMESTEPPING) && defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
                    lp.max_feedback_vel = (double) P_dev[p].MaxFeedbackVel;
#endif
#endif
                    d_lp_fused[p] = lp;
                });
        }
        ctx.d_leaf_pack = d_lp_fused;
        ctx.leaf_pack_count = n_lp;
    }
#endif

    /* Choose the device schedule for this call. The engine takes the call only when this rank has
     * so few targets that giving each one a lane would leave most of the device idle; otherwise
     * this returns nonzero and the ordinary single-target walk below takes every candidate, which
     * is exactly what this code did before the cooperative walk existed.
     *
     * ⛔ Neither branch is a routing decision. The host/device question was settled before this
     * point and is not reopened here: both of these run on the device. */
    int walked_as_packets = (gpu_gravtree_walk_packets(ctx, d_idx, num_active, d_acc, d_ninter, d_pot, d_failed,
                                                       d_fail_by_reason) == 0);
    long long packet_failures = 0;
    if(walked_as_packets) {
        /* The launcher has waited on the kernel, so the tally is complete and in shared space. */
        for(int r = 0; r < GRAV_PACKET_FAIL_REASONS; r++) {
            g_packet_fail[r] = d_fail_by_reason[r];
            packet_failures += g_packet_fail[r];
        }
    } else {
        /* Say so in the artifact rather than leaving the record empty: "the ordinary schedule ran"
           and "no device walk ran" are different facts and a pricing arm has to tell them apart. */
        g_packet_shape.mode = GRAV_PACKET_MODE_FLAT;
    }
    /* The single-target walk: every candidate when the engine did not run, otherwise only the
     * members of packets that failed. A packet fails as a whole when any member meets a
     * pseudo-particle, so its other members are walked here exactly as the flat route would
     * have walked them, and only a target that meets the pseudo-particle itself is left to the
     * host loop -- the same targets the flat route leaves it.
     *
     * When running the flat route directly on a GPU backend, cap per-target tree steps at
     * GRAV_FLAT_STRAGGLER_STEP_CAP so dense collapsed-core stragglers exit cleanly before
     * gpu_grav_member_finish() and are completed by 64-thread cooperative teams (q_dev=1 when
     * sparse enough that every straggler gets its own full team; q_dev=8 when densely clustered).
     * Any straggler whose cooperative packet gives up (or if scratch/team launch declines) is
     * replayed once by an unlimited flat pass, preserving exact completion and host-fallback semantics. */
    if(!walked_as_packets || packet_failures > 0) {
        if(walked_as_packets && packet_failures > 0 && !gizmo_gpu_default_space_is_host()) {
            /* Replay members of failed packets (typically GRAV_PACKET_FAIL_NO_CONTINUATION on
             * deep dense-core subtrees) with dedicated 64-walker single-target cooperative teams
             * (Q=1, F=512 fallback to F=256) before falling back to single-thread-per-target flat.
             * Preserves exact initial g_packet_fail[] census and ascending deterministic order. */
            int n_fail = 0;
            if(num_active >= 4096) {
                Kokkos::parallel_reduce("grav_pkt_fail_count", Kokkos::RangePolicy<>(0, num_active),
                    KOKKOS_LAMBDA(const int a, int &cnt) {
                        if(d_failed[a] == 1) {cnt++;}
                    }, n_fail);
                gizmo_gpu_check_last_error("grav_pkt_fail_count", num_active);
            } else {
                for(int a = 0; a < num_active; a++) {
                    if(d_failed[a] == 1) {n_fail++;}
                }
            }
            if(n_fail > 0) {
                const struct grav_walk_scratch_plan sp = grav_walk_scratch_plan_for(n_fail, 1);
                const size_t pos_off = grav_walk_scratch_align(sp.bytes, alignof(int));
                const size_t slab_bytes = pos_off + (size_t) n_fail * sizeof(int);
                bool replay_pooled = false;
                char *replay_slab = gpu_grav_replay_slab_acquire(slab_bytes, replay_pooled);
                if(replay_slab) {
                    Vec3<double> *s_acc    = (Vec3<double> *) (replay_slab + sp.acc);
                    double       *s_pot    = (double *)       (replay_slab + sp.pot);
                    int          *s_idx    = (int *)          (replay_slab + sp.idx);
                    int          *s_failed = (int *)          (replay_slab + sp.failed);
                    int          *s_ninter = (int *)          (replay_slab + sp.ninter);
                    int          *s_fbr    = (int *)          (replay_slab + sp.fail_by_reason);
                    int          *s_pos    = (int *)          (replay_slab + pos_off);
                    int n_compact = 0;
                    if(num_active >= 4096) {
                        Kokkos::parallel_scan("grav_pkt_fail_compact", Kokkos::RangePolicy<>(0, num_active),
                            KOKKOS_LAMBDA(const int a, int &before, const bool final_pass) {
                                const int hit = (d_failed[a] == 1) ? 1 : 0;
                                if(final_pass && hit && before < n_fail) {
                                    s_pos[before] = a;
                                    s_idx[before] = d_idx[a];
                                    s_failed[before] = 0;
                                }
                                before += hit;
                            }, n_compact);
                        gizmo_gpu_check_last_error("grav_pkt_fail_compact", num_active);
                        if(n_compact > n_fail) {n_compact = n_fail;}
                    } else {
                        int k = 0;
                        for(int a = 0; a < num_active && k < n_fail; a++) {
                            if(d_failed[a] == 1) {
                                s_pos[k] = a;
                                s_idx[k] = d_idx[a];
                                s_failed[k] = 0;
                                k++;
                            }
                        }
                        n_compact = k;
                    }
                    memset(s_fbr, 0, GRAV_PACKET_FAIL_REASONS * sizeof(int));
                    int coop_rc = 1;
                    if(n_compact > 0) {
                        static const struct gpu_grav_sched_row_t single_wide_row = {GRAV_SCHED_COOPERATIVE, 64, 64, 8, 128, 32};
                        GpuGravPacketWalk<GravPacketSingleTeamPolicy> f;
                        f.ctx = ctx; f.d_idx = s_idx; f.n_cand = n_compact;
                        f.d_acc = s_acc; f.d_ninter = s_ninter; f.d_pot = s_pot;
                        f.d_failed = s_failed; f.d_fail_by_reason = s_fbr;
                        coop_rc = gpu_grav_packet_launch_row(f, single_wide_row, 0, 0,
                                                             "gravtree_pkt_replay_coop_single_wide", nullptr);
                        if(coop_rc != 0) {
                            coop_rc = gpu_grav_packet_launch_row(f, g_grav_coop_rows[0], 0, 0,
                                                                 "gravtree_pkt_replay_coop_single", nullptr);
                        }
                    }
                    int n_still_failed = 0;
                    if(coop_rc == 0) {
                        Kokkos::parallel_reduce("grav_pkt_replay_scatter", Kokkos::RangePolicy<>(0, n_compact),
                            KOKKOS_LAMBDA(const int idx_s, int &nrem) {
                                const int a = s_pos[idx_s];
                                if(s_failed[idx_s] == 0) {
                                    d_acc[a] = s_acc[idx_s];
                                    d_ninter[a] = s_ninter[idx_s];
                                    d_pot[a] = s_pot[idx_s];
                                    d_failed[a] = 0;
                                } else {
                                    d_failed[a] = 3;   /* Q=1 give-up (e.g. pseudo): replay once via unlimited flat */
                                    nrem++;
                                }
                            }, n_still_failed);
                        gizmo_gpu_check_last_error("grav_pkt_replay_scatter", n_compact);
                    } else if(n_compact > 0) {
                        Kokkos::parallel_for("grav_pkt_replay_mark_flat", Kokkos::RangePolicy<>(0, n_compact),
                            KOKKOS_LAMBDA(const int idx_s) {
                                d_failed[s_pos[idx_s]] = 3;
                            });
                        Kokkos::fence("grav_pkt_replay_mark_flat");
                        n_still_failed = n_compact;
                    }
                    if(n_still_failed > 0) {
                        gpu_gravtree_run_flat_pass(ctx, d_idx, s_pos, n_compact, /*filter_status=*/3, /*max_steps=*/0,
                                                   d_acc, d_ninter, d_pot, d_failed, NULL, NULL, NULL, NULL);
                    }
                    gpu_grav_replay_slab_release(replay_slab, replay_pooled);
                } else {
                    gpu_gravtree_run_flat_pass(ctx, d_idx, NULL, num_active, /*filter_status=*/1, /*max_steps=*/0,
                                               d_acc, d_ninter, d_pot, d_failed, NULL, NULL, NULL, NULL);
                }
            }
        } else {
        const int filter_status = walked_as_packets ? 1 : 0;
        const int cap_steps = (!walked_as_packets && !gizmo_gpu_default_space_is_host())
                                  ? GRAV_FLAT_STRAGGLER_STEP_CAP : 0;
        int flat_team = 0, flat_team_max = -1; long long flat_team_scratch = 0;
        gpu_gravtree_run_flat_pass(ctx, d_idx, NULL, num_active, filter_status, cap_steps,
                                   d_acc, d_ninter, d_pot, d_failed,
                                   cap_steps > 0 ? d_strag_count : NULL,
                                   &flat_team, &flat_team_max, &flat_team_scratch);
        if(!walked_as_packets) {
            g_packet_shape.team = flat_team;
            g_packet_shape.team_max = flat_team_max;
            g_packet_shape.scratch_bytes = flat_team_scratch;
        }
        const int n_strag = (cap_steps > 0) ? d_strag_count[0] : 0;
        if(n_strag > 0) {
            g_packet_shape.stragglers = n_strag;
            /* Carve one contiguous cached SharedSpace slab for straggler compaction + cooperative walk. */
            const struct grav_walk_scratch_plan sp = grav_walk_scratch_plan_for(n_strag, 1);
            const size_t pos_off = grav_walk_scratch_align(sp.bytes, alignof(int));
            const size_t slab_bytes = pos_off + (size_t) n_strag * sizeof(int);
            bool strag_pooled = false;
            char *strag_slab = gpu_grav_replay_slab_acquire(slab_bytes, strag_pooled);
            if(strag_slab) {
                Vec3<double> *s_acc    = (Vec3<double> *) (strag_slab + sp.acc);
                double       *s_pot    = (double *)       (strag_slab + sp.pot);
                int          *s_idx    = (int *)          (strag_slab + sp.idx);
                int          *s_failed = (int *)          (strag_slab + sp.failed);
                int          *s_ninter = (int *)          (strag_slab + sp.ninter);
                int          *s_fbr    = (int *)          (strag_slab + sp.fail_by_reason);
                int          *s_pos    = (int *)          (strag_slab + pos_off);
                int n_compact = 0;
                if(num_active >= 4096) {
                    Kokkos::parallel_scan("grav_strag_compact", Kokkos::RangePolicy<>(0, num_active),
                        KOKKOS_LAMBDA(const int a, int &before, const bool final_pass) {
                            const int hit = (d_failed[a] == 2) ? 1 : 0;
                            if(final_pass && hit && before < n_strag) {
                                s_pos[before] = a;
                                s_idx[before] = d_idx[a];
                                s_failed[before] = 0;
                            }
                            before += hit;
                        }, n_compact);
                    gizmo_gpu_check_last_error("grav_strag_compact", num_active);
                    if(n_compact > n_strag) {n_compact = n_strag;}
                } else {
                    int k = 0;
                    for(int a = 0; a < num_active && k < n_strag; a++) {
                        if(d_failed[a] == 2) {
                            s_pos[k] = a;
                            s_idx[k] = d_idx[a];
                            s_failed[k] = 0;
                            k++;
                        }
                    }
                    n_compact = k;
                }
                memset(s_fbr, 0, GRAV_PACKET_FAIL_REASONS * sizeof(int));
                int coop_rc = 1;
                if(n_compact > 0) {
                    const bool single_per_team =
                        ((long long) n_compact * (long long) GRAV_COOP_MAX_LANES_PER_TARGET <= (long long) gizmo_gpu_lane_count());
                    if(single_per_team) {
                        GpuGravPacketWalk<GravPacketSingleTeamPolicy> f;
                        f.ctx = ctx; f.d_idx = s_idx; f.n_cand = n_compact;
                        f.d_acc = s_acc; f.d_ninter = s_ninter; f.d_pot = s_pot;
                        f.d_failed = s_failed; f.d_fail_by_reason = s_fbr;
                        coop_rc = gpu_grav_packet_launch_row(f, g_grav_coop_rows[0], 0, 0,
                                                             "gravtree_straggler_coop_single", nullptr);
                    } else {
                        GpuGravPacketWalk<GravPacketMaskedTeamPolicy> f;
                        f.ctx = ctx; f.d_idx = s_idx; f.n_cand = n_compact;
                        f.d_acc = s_acc; f.d_ninter = s_ninter; f.d_pot = s_pot;
                        f.d_failed = s_failed; f.d_fail_by_reason = s_fbr;
                        coop_rc = gpu_grav_packet_launch_row(f, g_grav_coop_rows[0], 0, 0,
                                                             "gravtree_straggler_coop_packet", nullptr);
                    }
                }
                int n_coop_failed = 0;
                if(coop_rc == 0) {
                    for(int r = 0; r < GRAV_PACKET_FAIL_REASONS; r++) {g_packet_fail[r] += (long long) s_fbr[r];}
                    Kokkos::parallel_reduce("grav_straggler_scatter", Kokkos::RangePolicy<>(0, n_compact),
                        KOKKOS_LAMBDA(const int idx_s, int &nfail) {
                            const int a = s_pos[idx_s];
                            if(s_failed[idx_s] == 0) {
                                d_acc[a] = s_acc[idx_s];
                                d_ninter[a] = s_ninter[idx_s];
                                d_pot[a] = s_pot[idx_s];
                                d_failed[a] = 0;
                            } else {
                                d_failed[a] = 3;   /* cooperative give-up: replay once via unlimited flat */
                                nfail++;
                            }
                        }, n_coop_failed);
                    gizmo_gpu_check_last_error("grav_straggler_scatter", n_compact);
                } else if(n_compact > 0) {
                    Kokkos::parallel_for("grav_straggler_mark_replay", Kokkos::RangePolicy<>(0, n_compact),
                        KOKKOS_LAMBDA(const int idx_s) {
                            d_failed[s_pos[idx_s]] = 3;
                        });
                    Kokkos::fence("grav_straggler_mark_replay");
                    n_coop_failed = n_compact;
                }
                if(n_coop_failed > 0) {
                    gpu_gravtree_run_flat_pass(ctx, d_idx, s_pos, n_compact, /*filter_status=*/3, /*max_steps=*/0,
                                               d_acc, d_ninter, d_pot, d_failed, NULL, NULL, NULL, NULL);
                }
                gpu_grav_replay_slab_release(strag_slab, strag_pooled);
            } else {
                int n_coop_failed = 0;
                Kokkos::parallel_reduce("grav_straggler_oom_replay", Kokkos::RangePolicy<>(0, num_active),
                    KOKKOS_LAMBDA(const int a, int &nfail) {
                        if(d_failed[a] == 2) {d_failed[a] = 3; nfail++;}
                    }, n_coop_failed);
                gizmo_gpu_check_last_error("grav_straggler_oom_replay", num_active);
                if(n_coop_failed > 0) {
                    gpu_gravtree_run_flat_pass(ctx, d_idx, NULL, num_active, /*filter_status=*/3, /*max_steps=*/0,
                                               d_acc, d_ninter, d_pot, d_failed, NULL, NULL, NULL, NULL);
                }
            }
        }
        }
    }
#ifdef GIZMO_GPU_GRAV_LEAF_PACK_ENABLED
    g_grav_leaf_pack_in_use = 0;
#endif
    gpu_grav_report_time_fault("gpu_gravtree_walk_primary", time_fault, ti_curr_host, 913213);
    /* Import-completeness record.  A foreign node the sender shipped as a childless multipole, which
     * this walk's predicate now wants to descend, means the import no longer covers what the walk
     * asks of it.  Counted in the kernel and folded into the shared ledger here; gravity_tree()
     * reduces it across ranks and decides collectively whether to rebuild and redo, or stop. */
    gpu_grav_flush_shortfall_nodes();

    /* Scatter successes back to host; copy RT/aux fields from device mirror only when
     * P_dev/CellP_dev do not alias host P[]/CellP[]. Uses integer reduction for deterministic
     * Costtotal accumulation across OpenMP threads. */
    int nsucceeded = 0;
    long long costtotal_added_ll = 0;
    const bool p_distinct    = (P_dev != P);
    const bool cell_distinct = (CellP_dev != CellP);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) reduction(+:nsucceeded, costtotal_added_ll) if(!dev_res && gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) num_active))
#endif
    for(int a = 0; a < num_active; a++) {
        int i = d_idx[a];
        if(!d_failed[a]) {
            P[i].GravAccel = d_acc[a];
#ifdef EVALPOTENTIAL
            P[i].Potential = d_pot[a];
#endif

            /* RT/aux scatter-back: copy outputs written into non-aliasing device mirrors
             * back to host P[]/CellP[]. Checked independently for P_dev and CellP_dev. */
            if(p_distinct) {
#ifdef RT_USE_TREECOL_FOR_NH
                {int k; for(k=0; k<RT_USE_TREECOL_FOR_NH; k++) {P[i].ColumnDensityBins[k] = P_dev[i].ColumnDensityBins[k];}}
#endif
#ifdef SINK_SEED_FROM_LOCALGAS_TOTALMENCCRITERIA
                P[i].MencInRcrit = P_dev[i].MencInRcrit;
#endif
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
                P[i].tidal_tensorps = P_dev[i].tidal_tensorps;
#endif
#ifdef COMPUTE_JERK_IN_GRAVTREE
                P[i].GravJerk = P_dev[i].GravJerk;
#endif
#ifdef COUNT_MASS_IN_GRAVTREE
                P[i].TreeMass = P_dev[i].TreeMass;
#endif
#ifdef ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION
                P[i].tidal_zeta = P_dev[i].tidal_zeta;
#endif
#ifdef SPECIAL_POINT_MOTION
                P[i].vel_of_nearest_special = P_dev[i].vel_of_nearest_special;
                P[i].acc_of_nearest_special = P_dev[i].acc_of_nearest_special;
#ifdef SPECIAL_POINT_WEIGHTED_MOTION
                P[i].weight_sum_for_special_point_smoothing = P_dev[i].weight_sum_for_special_point_smoothing;
#endif
#endif
#ifdef STELLAR_DILATION_LOCAL_FRAME
                if(P[i].Type == 4) {
                    P[i].vel_of_nearest_special = P_dev[i].vel_of_nearest_special;
                    P[i].acc_of_nearest_special = P_dev[i].acc_of_nearest_special;
                    P[i].StellarDilationCandidate = P_dev[i].StellarDilationCandidate;
                    P[i].StellarDilationRadius = P_dev[i].StellarDilationRadius;
                    P[i].StellarDilationCharAccel = P_dev[i].StellarDilationCharAccel;
                    P[i].StellarDilationBoundWeight = P_dev[i].StellarDilationBoundWeight;
                }
#endif
#ifdef SINK_CALC_DISTANCES
                P[i].Min_Distance_to_Sink = P_dev[i].Min_Distance_to_Sink;
                P[i].Min_xyz_to_Sink      = P_dev[i].Min_xyz_to_Sink;
#ifdef SINGLE_STAR_FIND_BINARIES
                P[i].is_in_a_binary       = P_dev[i].is_in_a_binary;
                P[i].Min_Sink_OrbitalTime = P_dev[i].Min_Sink_OrbitalTime;
                if(P[i].is_in_a_binary) {
                    P[i].comp_Mass = P_dev[i].comp_Mass;
                    P[i].comp_dx   = P_dev[i].comp_dx;
                    P[i].comp_dv   = P_dev[i].comp_dv;
                }
#endif
#ifdef SINGLE_STAR_TIMESTEPPING
                P[i].Min_Sink_Approach_Time = P_dev[i].Min_Sink_Approach_Time;
                P[i].Min_Sink_Freefall_time = P_dev[i].Min_Sink_Freefall_time;
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
                P[i].Min_Sink_FeedbackTime  = P_dev[i].Min_Sink_FeedbackTime;
#endif
#endif
#endif /* SINK_CALC_DISTANCES */
            }
            if(cell_distinct) {
#ifdef GALSF_RESOLVEDISM_TREECOL_PIXELS
                if(P[i].Type == 0) {for(int kp = 0; kp < TREECOL_PIXELS_N; kp++) {CellP[i].TreeColDustColumn[kp] = CellP_dev[i].TreeColDustColumn[kp];}}
#endif
#ifdef RT_USE_GRAVTREE
#ifdef RT_OTVET
                if(P[i].Type == 0) {
                    int k; for(k=0; k<N_RT_FREQ_BINS; k++) {CellP[i].ET[k] = CellP_dev[i].ET[k];}
                }
#endif
#ifdef GALSF_FB_FIRE_RT_LONGRANGE
                if(P[i].Type == 0 && P[i].Mass > 0) {
                    CellP[i].Rad_Flux_UV  = CellP_dev[i].Rad_Flux_UV;
                    CellP[i].Rad_Flux_EUV = CellP_dev[i].Rad_Flux_EUV;
                }
#endif
#ifdef CHIMES_STELLAR_FLUXES
                if(P[i].Type == 0 && P[i].Mass > 0) {
                    int kc; for(kc=0; kc<CHIMES_LOCAL_UV_NBINS; kc++) {
                        CellP[i].Chimes_G0[kc]          = CellP_dev[i].Chimes_G0[kc];
                        CellP[i].Chimes_fluxPhotIon[kc]  = CellP_dev[i].Chimes_fluxPhotIon[kc];
                    }
                }
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
                if(P[i].Type == 0 && P[i].Mass > 0) {
                    int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {CellP[i].Rad_E_gamma[kf] = CellP_dev[i].Rad_E_gamma[kf];}
                }
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
                if(P[i].Type == 0 && P[i].Mass > 0) {
                    int kf; for(kf=0; kf<N_RT_FREQ_BINS; kf++) {CellP[i].Rad_Flux[kf] = CellP_dev[i].Rad_Flux[kf];}
                }
#endif
#ifdef SINK_COMPTON_HEATING
                if(P[i].Type == 0 && P[i].Mass > 0) {
                    CellP[i].Rad_Flux_AGN = CellP_dev[i].Rad_Flux_AGN;
                }
#endif
#endif /* RT_USE_GRAVTREE */
#ifdef COSMIC_RAY_SUBGRID_LEBRON
                if(P[i].Type == 0 && P[i].Mass > 0) {
                    CellP[i].SubGrid_CosmicRayEnergyDensity = CellP_dev[i].SubGrid_CosmicRayEnergyDensity;
                }
#endif
            }

            ProcessedFlag[i] = 1;
            costtotal_added_ll += (long long) d_ninter[a];
            gravity_record_walk_work(i, d_ninter[a]);
            gravity_last_ninter_record(i, d_ninter[a]);

            /* No arena mirror-update here: under UVM-canonical
             * P_dev = arena_P aliases host P[], so the
             * struct copy P_dev[i] = P[i] would be self-assignment. */

            nsucceeded++;
        }
    }
    Costtotal += (double) costtotal_added_ll;

    /* mark_clean (not invalidate): the per-active-i
     * P_dev[i]=P[i] mirror in the scatter loop above keeps arena coherent
     * for the touched indices; untouched i's were unchanged from acquire-time
     * (kernel output went to d_* buffers, not arena). Verified safe with
     * GIZMO_GPU_ARENA_DEBUG=1. */
    gpu_particles_arena_mark_clean_after_scatter("gpu_gravtree_walk_primary");
    /* No SoA invalidate: the walk wrote nothing to the tree, and the next force_treebuild fully
     * repopulates the SoA via the build pipeline. */

    release_payload_buffers();
    myfree(idx_host);

    if(host_candidates_left) {*host_candidates_left = num_active - nsucceeded;}
    return nsucceeded;
}



/* ========================================================================= *
 * GPU Ewald-correction walk (pure-tree periodic gravity).                   *
 *                                                                            *
 * Mirrors force_treeevaluate_ewald_correction() mode=0 (forcetree.cc:2631).  *
 * Runs as a second pass over active targets when Ewald_iter==1, after the    *
 * primary walk has completed its Ewald_iter==0 pass. Adds the periodic-image *
 * correction to P[target].GravAccel via trilinear interpolation of the Ewald *
 * lookup tables (fcorrx/y/z), with the same opening criteria and            *
 * nearest-image wrapping as the CPU walk. No optional payloads (monopole     *
 * only), no softening kernel.                                                *
 * ========================================================================= */
#if defined(BOX_PERIODIC) && !defined(GRAVITY_NOT_PERIODIC)

/* SharedSpace mirrors of the four Ewald correction tables. Seeded once from
 * the CPU-side static tables in forcetree.cc via gizmo_get_ewald_tables().
 * Flat layout: index [i*(EN+1)^2 + j*(EN+1) + k] with EN = GIZMO_EWALD_EN. */
static MyFloat *g_d_fcorrx   = NULL;
static MyFloat *g_d_fcorry   = NULL;
static MyFloat *g_d_fcorrz   = NULL;
static MyFloat *g_d_potcorr  = NULL;
static double   g_ewald_fac_intp = 0.0;
static int      g_ewald_tables_ready = 0;

static int gpu_ewald_tables_acquire(void)
{
    if(g_ewald_tables_ready) return 0;
    const MyFloat *fx, *fy, *fz, *fp;
    double fi;
    gizmo_get_ewald_tables(&fx, &fy, &fz, &fp, &fi);
    long n  = (long)(GIZMO_EWALD_EN + 1) * (GIZMO_EWALD_EN + 1) * (GIZMO_EWALD_EN + 1);
    long sz = n * sizeof(MyFloat);
    g_d_fcorrx  = (MyFloat *) gizmo_gpu_alloc_shared(sz, "gravity_walk");
    g_d_fcorry  = (MyFloat *) gizmo_gpu_alloc_shared(sz, "gravity_walk");
    g_d_fcorrz  = (MyFloat *) gizmo_gpu_alloc_shared(sz, "gravity_walk");
    g_d_potcorr = (MyFloat *) gizmo_gpu_alloc_shared(sz, "gravity_walk");
    if(!g_d_fcorrx || !g_d_fcorry || !g_d_fcorrz || !g_d_potcorr) {
        printf("gpu_ewald_tables_acquire: kokkos_malloc failed\n");
        endrun(914101);
        return 1;   /* soft bad-stop: caller skips the Ewald walk on not-ready tables */
    }
    memcpy(g_d_fcorrx,  fx, sz);
    memcpy(g_d_fcorry,  fy, sz);
    memcpy(g_d_fcorrz,  fz, sz);
    memcpy(g_d_potcorr, fp, sz);
    gizmo_gpu_place_shared(g_d_fcorrx,  sz, GPU_TREE_STORAGE_PLACEMENT, "grav_ewald_fcorrx");
    gizmo_gpu_place_shared(g_d_fcorry,  sz, GPU_TREE_STORAGE_PLACEMENT, "grav_ewald_fcorry");
    gizmo_gpu_place_shared(g_d_fcorrz,  sz, GPU_TREE_STORAGE_PLACEMENT, "grav_ewald_fcorrz");
    gizmo_gpu_place_shared(g_d_potcorr, sz, GPU_TREE_STORAGE_PLACEMENT, "grav_ewald_potcorr");
    g_ewald_fac_intp = fi;
    g_ewald_tables_ready = 1;
    return 0;
}

#ifdef GIZMO_GPU_EWALD_POT_CORRECTION
static int gpu_ewald_acquire_pot_data(struct gpu_ewald_pot_data_t *out)
{
    out->potcorr = NULL; out->fac_intp = 0.0; out->active = 0;
    if(gpu_ewald_tables_acquire() != 0) return 1;   /* table acquire failed; caller hard-stops */
    out->potcorr  = g_d_potcorr;
    out->fac_intp = g_ewald_fac_intp;
    out->active   = 1;
    return 0;
}
#endif

/* Device-side Ewald walk for a single target. Returns 1 on success (acc
 * written), 0 if a pseudo-particle was encountered (defer to CPU). Every source
 * is read at the walk time without being drifted, through the same two readers
 * as the primary walk (position and mass only: the correction needs no more). */
static KOKKOS_INLINE_FUNCTION int
gpu_ewald_walk_one(int target,
                   int treeBase, int treeParticleSlots, int maxNodes, int maxForeignNodes,    /* LET */
                   struct particle_data *P_dev, struct gas_cell_data *CellP_dev, integertime ti,
                   const struct gpu_gravity_tree_soa_t *tree_soa, const struct extNODE *ext_nodes,
                   const struct DriftKickTableView &tables, struct gpu_grav_time_fault_t *time_fault,
#ifdef GRAVITY_HYBRID_OPENING_CRIT
                   int is_first_step,   /* hybrid opening: relative criterion applies only after step 0 */
#endif
                   const MyFloat *fcorrx, const MyFloat *fcorry, const MyFloat *fcorrz,
                   double fac_intp, double boxsize, double boxhalf,
                   double errtoltheta, double errtolforceacc,
                   Vec3<double> &acc_out)
{
    Vec3<double> pos = P_dev[target].Pos;
    double aold = errtolforceacc * P_dev[target].OldAcc;
    Vec3<double> acc = {0.0, 0.0, 0.0};

    int no = treeBase; /* root node */
    while(no >= 0)
    {
        double mass = 0.0, len_node = 0.0;
        Vec3<double> dr = {0.0, 0.0, 0.0};
        int is_leaf = 0;
        int idx = 0;
        /* What the imported tree allows this walk to do with the node; set once per node, above every
         * branch that could descend it, exactly as the primary walk does (see let_data.h).  Particle
         * leaves never reach the branches that read it, so a local node is the right default. */
        grav_node_kind_t node_kind = GRAV_NODE_LOCAL;
        if(no >= treeParticleSlots && no < treeBase) {return 0;} /* gap: malformed tree -- defer; the CPU Ewald walk's guard stops loudly */
        if(no < treeParticleSlots) /* particle leaf */
        {
            const gpu_grav_particle_now_t motion = gpu_grav_particle_source_at(P_dev, CellP_dev, no, ti, tables, time_fault);
            dr[0] = motion.pos[0] - pos[0];
            dr[1] = motion.pos[1] - pos[1];
            dr[2] = motion.pos[2] - pos[2];
            mass  = motion.mass;
            is_leaf = 1;
        }
        else if(no >= treeBase + maxNodes + maxForeignNodes) /* pseudo-particle — defer to CPU (foreign-node range below) */
        {
            return 0;
        }
        else /* internal node */
        {
            idx = no - treeBase;
            /* The wire tag is the authority on whether this node's children were shipped.  Read it
             * before either descent below.  Only the tag is needed: the Ewald correction depends on
             * mass and separation alone, so a foreign leaf carries no identity to restore. */
            {
                int in_foreign_n = (no >= treeBase + maxNodes);
                int fl_tag = 0;
                if(in_foreign_n && tree_soa->foreign_leaf_tag) {
                    int fs = idx - maxNodes;
                    if(fs >= 0 && fs < tree_soa->foreign_leaf_cap) {fl_tag = tree_soa->foreign_leaf_tag[fs];}
                }
                node_kind = grav_classify_node(in_foreign_n, fl_tag, tree_soa->nextnode[idx], tree_soa->bitflags[idx]);
            }
            /* skip single-particle node (open it to its daughter chain).  A terminal foreign node
             * holds one particle whose multipole is that particle exactly, and its nextnode is the
             * continuation past the subtree, so use it where it stands instead. */
            if(!(tree_soa->bitflags[idx] & (1 << BITFLAG_MULTIPLEPARTICLES))) {
                if(node_kind == GRAV_NODE_LOCAL || node_kind == GRAV_NODE_FOREIGN_OPENABLE) {
                    no = tree_soa->nextnode[idx];
                    continue;
                }
            }
            node_motion_prediction motion;
            if(gpu_grav_node_motion_at(*tree_soa, ext_nodes, idx, no, ti, tables, motion)) {
                gpu_grav_note_source_ahead(time_fault, 1, no, tree_soa->node_ti[idx]);
            }
            mass  = tree_soa->mass[idx];
            dr[0] = motion.s_[0] - pos[0];
            dr[1] = motion.s_[1] - pos[1];
            dr[2] = motion.s_[2] - pos[2];
            len_node = motion.len_;   /* the geometric centre does not move between builds; the length is widened */
        }

        /* nearest-image wrap on the displacement (shared SSOT helper) */
        gravity_box_nearest_image(dr[0], dr[1], dr[2], -1);

        if(is_leaf) {
            no = tree_soa->nextnode_aux[no];
        } else {
            /* Opening check + periodic-boundary skip (mirrors forcetree.cc:2769-2842) */
            double r2  = dr[0]*dr[0] + dr[1]*dr[1] + dr[2]*dr[2];
            if(r2 <= 0) r2 = 1e-300;
            double len = len_node;
            int openflag = 0;
            if(errtoltheta) {
                if(len * len > r2 * errtoltheta * errtoltheta) openflag = 1;
            }
#ifndef GRAVITY_HYBRID_OPENING_CRIT
            else {
#else
            /* hybrid: relative criterion only after step 0 (mirrors forcetree.cc:3489-3493) */
            if(!is_first_step) {
#endif
                if(mass * len * len > r2 * r2 * aold) {
                    openflag = 1;
                } else {
                    double ad0 = tree_soa->center[idx][0] - pos[0], ad1 = tree_soa->center[idx][1] - pos[1], ad2 = tree_soa->center[idx][2] - pos[2];
                    double adx = gravity_box_long_abs_x(ad0, ad1, ad2, -1);
                    double ady = gravity_box_long_abs_y(ad0, ad1, ad2, -1);
                    double adz = gravity_box_long_abs_z(ad0, ad1, ad2, -1);
                    if(adx < 0.60*len && ady < 0.60*len && adz < 0.60*len) openflag = 1;
                }
            }
            if(openflag) {
                /* The multipole may still stand in for the whole node, but only if the node lies
                 * wholly on one side of every periodic boundary -- otherwise its daughters map to
                 * different nearest images -- and only if it is small compared with the box. */
                int must_refine = 0;
                for(int kdim = 0; kdim < 3 && !must_refine; kdim++) {
                    double uk = tree_soa->center[idx][kdim] - pos[kdim];
                    if(uk >  boxhalf) {uk -= boxsize;} else if(uk < -boxhalf) {uk += boxsize;}
                    if(((uk < 0) ? -uk : uk) > 0.5*(boxsize - len)) { must_refine = 1; }
                }
                if(!must_refine && len > 0.20 * boxsize) { must_refine = 1; }  /* cell too large */
                if(must_refine) {
                    /* Only a node shipped with its children can be resolved below.  A foreign leaf is
                     * a single particle, so refining it would change nothing.  A truncated aggregate
                     * is neither: counted on device, reported once by the host after the walk. */
                    if(!grav_node_is_terminal(node_kind)) { no = tree_soa->nextnode[idx]; continue; }
                    if(node_kind == GRAV_NODE_FOREIGN_TRUNCATED || node_kind == GRAV_NODE_FOREIGN_UNSHIPPABLE) {
                        Kokkos::atomic_add(&g_inv_fterm_aggregate, 1LL);
                        if(node_kind == GRAV_NODE_FOREIGN_TRUNCATED) {gpu_grav_record_shortfall_node(no);}
                        if(node_kind == GRAV_NODE_FOREIGN_UNSHIPPABLE) {Kokkos::atomic_add(&g_unship_aggregate, 1LL);}
                    }
                }
            }
            no = tree_soa->sibling[idx];
        }

        /* Trilinear interp of the Ewald force octant tables via the shared SSOT helper
         * (gravtree_ewald.h): weights from |dr| once, applied to all three tables; the
         * odd-force per-component signs stay here. */
        double signx = (dr[0] < 0) ? +1.0 : -1.0;
        double signy = (dr[1] < 0) ? +1.0 : -1.0;
        double signz = (dr[2] < 0) ? +1.0 : -1.0;
        grav_ewald_interp_weights ew = grav_ewald_interp_setup(dr[0], dr[1], dr[2], fac_intp);
        acc[0] += mass * signx * grav_ewald_interp_apply(fcorrx, ew);
        acc[1] += mass * signy * grav_ewald_interp_apply(fcorry, ew);
        acc[2] += mass * signz * grav_ewald_interp_apply(fcorrz, ew);
    }

    acc_out = acc;
    return 1;
}

extern "C" int gpu_ewald_walk_primary(void)
{
    GIZMO_GPU_ENSURE_ALL_FRESH();
    if(Ewald_iter == 0) {return 0;}
#ifdef PMGRID
    return 0; /* Ewald walk not needed under TreePM (gravtree.cc:734 gate) */
#else
    int num_active_total = (int) ActiveParticleList.size();
    if(num_active_total <= 0) {return 0;}

    const integertime ti_curr_host = gizmo_host_ti_current();

    /* Re-acquire the tree SoA (cache-hit).  soa->nextnode_aux aliases UVM Nextnode[]; no per-walk
     * memcpy.  Sources are read at the walk time, as in the primary walk, so this pass runs whichever
     * route the primary took. */
    int min_nodes = MaxNodes + 1;
    gpu_gravity_tree_acquire(min_nodes, Nodes_base, Extnodes_base);
    const struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa) {return 0;}

    gpu_particles_arena_set_site("gpu_gravtree_walk_ewald");
    gpu_particles_arena_acquire(NumPart, P, CellP);
    struct particle_data *P_dev = gpu_particles_arena_P();
    struct gas_cell_data *CellP_dev = gpu_particles_arena_CellP();   /* NULL on a gas-free problem; read only for a gas source */
    if(!P_dev || ((All.TotN_gas > 0) && !CellP_dev)) {return 0;}

    if(gpu_ewald_tables_acquire() != 0) {return 1;}   /* soft bad-stop: tables not ready, skip walk (idx_host not yet alloc'd); drains at next poll */

    int *idx_host = (int *) mymalloc("gpu_ewald_idx", num_active_total * sizeof(int));
    int num_active = 0;
    for(int a = 0; a < num_active_total; a++) {
        int i = ActiveParticleList[a];
        if(ProcessedFlag[i]) continue;
        /* SSOT pre-walk candidacy (Mass>0 + Hermite eligibility + needs_new_treeforce):
         * parity with the CPU primary loop + finalization (see primary walk). */
        if(!gravity_treewalk_candidate_prewalk(i, a)) continue;
        idx_host[num_active++] = i;
    }
    if(num_active == 0) { myfree(idx_host); return 0; }

    if(gpu_grav_answer_node_claims(ti_curr_host, "gpu_ewald_walk_primary") != 0) {myfree(idx_host); return 1;}
    struct DriftKickTableView tables_snap;
    if(drift_kick_table_mirror_refresh(&tu_drift_kick_table_dev, &tables_snap) != 0) {myfree(idx_host); return 1;}   /* soft bad-stop already requested */

    const struct grav_walk_scratch_plan scratch = grav_walk_scratch_plan_for(num_active, 0);
    char *scratch_block = gpu_grav_walk_scratch_acquire(scratch.bytes);
    if(!scratch_block) {printf("gpu_ewald_walk_primary: kokkos_malloc failed\n"); endrun(914102); myfree(idx_host); return 1;}
    struct gpu_grav_time_fault_t *time_fault = (struct gpu_grav_time_fault_t *) (scratch_block + scratch.time_fault);
    memset(time_fault, 0, sizeof(struct gpu_grav_time_fault_t));
    const struct extNODE *Extnodes_snap = Extnodes;
    int          *d_idx    = (int *)          (scratch_block + scratch.idx);
    int          *d_failed = (int *)          (scratch_block + scratch.failed);
    Vec3<double> *d_acc    = (Vec3<double> *) (scratch_block + scratch.acc);
    memcpy(d_idx, idx_host, num_active * sizeof(int));
    memset(d_failed, 0, num_active * sizeof(int));

    /* snapshot scalars */
    const int treeBase            = All.TreeNodeIndexBase;
    const int treeParticleSlots_snap = All.TreeParticleSlots;
    const int maxNodes_snap      = MaxNodes;
    const int maxForeignNodes_sn = MaxForeignNodes;    /* LET */
    const double boxsize     = All.BoxSize;
    const double boxhalf     = 0.5 * All.BoxSize;
    const double fac_intp    = g_ewald_fac_intp;
    const double errtoltheta = All.ErrTolTheta;
    const double errtolforceacc = All.ErrTolForceAcc;
    const MyFloat *fcorrx_dev = g_d_fcorrx;
    const MyFloat *fcorry_dev = g_d_fcorry;
    const MyFloat *fcorrz_dev = g_d_fcorrz;
    const struct gpu_gravity_tree_soa_t soa_snap = *soa;
#ifdef GRAVITY_HYBRID_OPENING_CRIT
    /* host-evaluate the first-step predicate once; captured by value into the device walk */
    const int is_first_step_snap = (All.Ti_Current == 0 && RestartFlag != 1);
#endif

    /* Import-completeness guard: reset the per-walk counter (see the primary walk). */
    gpu_grav_reset_shortfall_nodes();

    Kokkos::RangePolicy<Kokkos::Schedule<Kokkos::Dynamic>, Kokkos::IndexType<int>> ewald_policy(0, num_active, Kokkos::ChunkSize(1));   /* as the tree walk: uneven per-target cost */
    Kokkos::parallel_for("gpu_ewald_walk_primary", ewald_policy, KOKKOS_LAMBDA(int a) {
        int target = d_idx[a];
        Vec3<double> acc;
        int ok = gpu_ewald_walk_one(target, treeBase, treeParticleSlots_snap, maxNodes_snap, maxForeignNodes_sn,
                                     P_dev, CellP_dev, ti_curr_host, &soa_snap, Extnodes_snap, tables_snap, time_fault,
#ifdef GRAVITY_HYBRID_OPENING_CRIT
                                     is_first_step_snap,
#endif
                                     fcorrx_dev, fcorry_dev, fcorrz_dev,
                                     fac_intp, boxsize, boxhalf,
                                     errtoltheta, errtolforceacc,
                                     acc);
        if(ok == 1) {d_acc[a] = acc; d_failed[a] = 0;}
        else        {d_failed[a] = 1;}   /* met a pseudo-particle */
    });
    Kokkos::fence();
    gizmo_gpu_check_last_error("gpu_ewald_walk_primary", num_active);
    gpu_grav_report_time_fault("gpu_ewald_walk_primary", time_fault, ti_curr_host, 914103);
    /* Import-completeness record, same contract and same ledger as the primary walk: a foreign node
     * the sender shipped as a childless multipole, which this walk has to resolve below, means the
     * import no longer covers what the walk asks of it. */
    gpu_grav_flush_shortfall_nodes();

    int nsucceeded = 0;
    for(int a = 0; a < num_active; a++) {
        if(!d_failed[a]) {
            int target = idx_host[a];
            P[target].GravAccel[0] += d_acc[a][0];
            P[target].GravAccel[1] += d_acc[a][1];
            P[target].GravAccel[2] += d_acc[a][2];
            ProcessedFlag[target] = 1;
            nsucceeded++;
        }
    }

    myfree(idx_host);
    return nsucceeded;
#endif /* !PMGRID */
}

#else /* !(BOX_PERIODIC && !GRAVITY_NOT_PERIODIC) */

extern "C" int gpu_ewald_walk_primary(void) {return 0;}

#endif

/* =========================================================================
 * HBM-resident gravity bookkeeping & finalization kernels
 * ========================================================================= */
extern "C" int gpu_refresh_old_acc(void)
{
    const int n = NumPart;
    if(n <= 0) {return 1;}
    if(!P || !gizmo_particle_storage_is_device_resident()
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n)) {return 0;}
    const Kokkos::DefaultExecutionSpace exec;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        struct particle_data *kp = P;
        Kokkos::parallel_for("gpu_refresh_old_acc", Kokkos::RangePolicy<>(exec, 0, n),
                             KOKKOS_LAMBDA(const int i) {
            kp[i].OldAcc = kp[i].OldAcc_LatestWalk;
        });
        exec.fence("gpu_refresh_old_acc");
        return gizmo_gpu_check_last_error("gpu_refresh_old_acc", n, 0) == 0 ? 1 : 0;
    } catch(const std::exception &) {
        try {exec.fence("gpu_refresh_old_acc_err");} catch(...) {}
        return 0;
    }
}

extern "C" int gpu_gravtree_prewalk_init(const int *active_list, int n_active, int hermite_only,
                                         unsigned char *frozen_cand_out,
                                         float *grav_work_out, signed char *grav_work_bin_out,
                                         MyFloat *feedback_time_out,
                                         MyFloat *stellar_r_out, MyFloat *stellar_cand_out)
{
    (void) hermite_only;
    if(n_active <= 0) {return 1;}
    if(!active_list || !P) {return 0;}
    if(!gizmo_particle_storage_is_device_resident()
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_active)) {return 0;}

    const bool want_frz = (frozen_cand_out != nullptr);
    const bool want_wrk = (grav_work_out != nullptr && grav_work_bin_out != nullptr);
    const bool want_fb  = (feedback_time_out != nullptr);
    const bool want_st  = (stellar_r_out != nullptr && stellar_cand_out != nullptr);
    const size_t n = (size_t) n_active;
    const size_t need_b = n * (sizeof(int)
                               + (want_frz ? sizeof(unsigned char) : 0u)
                               + (want_wrk ? (sizeof(float) + sizeof(signed char)) : 0u)
                               + (want_fb ? sizeof(MyFloat) : 0u)
                               + (want_st ? (2u * sizeof(MyFloat)) : 0u)) + 64u;
    if(!gizmo_device_has_room(need_b, 0.5)) {return 0;}

    int *d_act = (int *) gizmo_gpu_alloc_device(n * sizeof(int), "grav_pre_act");
    unsigned char *d_frz = (d_act && want_frz) ? (unsigned char *) gizmo_gpu_alloc_device(n * sizeof(unsigned char), "grav_pre_frz") : nullptr;
    float *d_wrk = (d_act && want_wrk) ? (float *) gizmo_gpu_alloc_device(n * sizeof(float), "grav_pre_wrk") : nullptr;
    signed char *d_bin = (d_wrk && want_wrk) ? (signed char *) gizmo_gpu_alloc_device(n * sizeof(signed char), "grav_pre_bin") : nullptr;
    MyFloat *d_fb = (d_act && want_fb) ? (MyFloat *) gizmo_gpu_alloc_device(n * sizeof(MyFloat), "grav_pre_fb") : nullptr;
    MyFloat *d_sr = (d_act && want_st) ? (MyFloat *) gizmo_gpu_alloc_device(n * sizeof(MyFloat), "grav_pre_sr") : nullptr;
    MyFloat *d_sc = (d_sr && want_st) ? (MyFloat *) gizmo_gpu_alloc_device(n * sizeof(MyFloat), "grav_pre_sc") : nullptr;
    const bool alloc_ok = (d_act != nullptr)
        && (!want_frz || d_frz != nullptr)
        && (!want_wrk || (d_wrk != nullptr && d_bin != nullptr))
        && (!want_fb  || d_fb  != nullptr)
        && (!want_st  || (d_sr != nullptr && d_sc != nullptr));

    int ok = 0;
    if(alloc_ok) {
        const Kokkos::DefaultExecutionSpace exec;
        try {
            GIZMO_GPU_ENSURE_ALL_FRESH();
            Kokkos::deep_copy(exec,
                              Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_act, n),
                              Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(active_list, n));
            struct particle_data *kp = P;
            Kokkos::parallel_for("gpu_gravtree_prewalk_init", Kokkos::RangePolicy<>(exec, 0, n_active),
                                 KOKKOS_LAMBDA(const int ii) {
                const int i = d_act[ii];
                if(want_wrk) {
                    d_wrk[ii] = kp[i].GravWork;
                    d_bin[ii] = kp[i].MinGravWorkBin;
                }
#ifdef ADAPTIVE_TREEFORCE_UPDATE
                if(want_frz) {
                    unsigned char need = 0u;
#ifdef STELLAR_DILATION_LOCAL_FRAME
                    if(kp[i].Type == 4
#ifdef HERMITE_INTEGRATION
                       && !eligible_for_hermite(i, kp)
#endif
                       && (timestep_dilation_factor(i, kp) < 1. || kp[i].StellarDilationCandidate < 1.)) {need = 1u;}
#endif
#ifdef SINGLE_STAR_SINK_DYNAMICS
                    if(!need && kp[i].Type == 5) {need = 1u;}
#endif
                    if(!need && kp[i].time_since_last_treeforce >= kp[i].tdyn_step_for_treeforce * ADAPTIVE_TREEFORCE_UPDATE) {need = 1u;}
#ifdef SINGLE_STAR_FB_TIMESTEPLIMIT
                    else if(!need && kp[i].Type == 0 && kp[i].time_since_last_treeforce >= kp[i].Min_Sink_FeedbackTime) {need = 1u;}
#endif
                    d_frz[ii] = need;
                }
#if defined(SINGLE_STAR_FB_TIMESTEPLIMIT)
                if(want_fb) {d_fb[ii] = kp[i].Min_Sink_FeedbackTime;}
#endif
#endif
#ifdef STELLAR_DILATION_LOCAL_FRAME
                if(want_st) {
                    d_sr[ii] = kp[i].StellarDilationRadius;
                    d_sc[ii] = kp[i].StellarDilationCandidate;
                }
#endif
            });
            if(want_frz) {
                Kokkos::deep_copy(exec,
                                  Kokkos::View<unsigned char*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(frozen_cand_out, n),
                                  Kokkos::View<const unsigned char*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_frz, n));
            }
            if(want_wrk) {
                Kokkos::deep_copy(exec,
                                  Kokkos::View<float*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(grav_work_out, n),
                                  Kokkos::View<const float*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_wrk, n));
                Kokkos::deep_copy(exec,
                                  Kokkos::View<signed char*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(grav_work_bin_out, n),
                                  Kokkos::View<const signed char*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_bin, n));
            }
            if(want_fb) {
                Kokkos::deep_copy(exec,
                                  Kokkos::View<MyFloat*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(feedback_time_out, n),
                                  Kokkos::View<const MyFloat*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_fb, n));
            }
            if(want_st) {
                Kokkos::deep_copy(exec,
                                  Kokkos::View<MyFloat*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(stellar_r_out, n),
                                  Kokkos::View<const MyFloat*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_sr, n));
                Kokkos::deep_copy(exec,
                                  Kokkos::View<MyFloat*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(stellar_cand_out, n),
                                  Kokkos::View<const MyFloat*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_sc, n));
            }
            exec.fence("gpu_gravtree_prewalk_init");
            if(!gizmo_gpu_check_last_error("gpu_gravtree_prewalk_init", n_active, 0)) {ok = 1;}
        } catch(const std::exception &) {
            try {exec.fence("gpu_gravtree_prewalk_init_err");} catch(...) {}
            ok = 0;
        }
    }
    if(d_sc)  {gizmo_gpu_free_device(d_sc);}
    if(d_sr)  {gizmo_gpu_free_device(d_sr);}
    if(d_fb)  {gizmo_gpu_free_device(d_fb);}
    if(d_bin) {gizmo_gpu_free_device(d_bin);}
    if(d_wrk) {gizmo_gpu_free_device(d_wrk);}
    if(d_frz) {gizmo_gpu_free_device(d_frz);}
    if(d_act) {gizmo_gpu_free_device(d_act);}
    return ok;
}

extern "C" int gpu_gravtree_finalize(const int *active_list, int n_active, int hermite_only,
                                     int update_old_acc, const unsigned char *frozen_cand,
                                     int *binary_replay_ii_out, int binary_replay_cap,
                                     int *n_binary_replay_out)
{
    if(n_binary_replay_out) {*n_binary_replay_out = 0;}
#if defined(SELFGRAVITY_OFF) || defined(COUNT_MASS_IN_GRAVTREE) || defined(SPECIAL_POINT_WEIGHTED_MOTION) \
    || (defined(COSMIC_RAY_SUBGRID_LEBRON) && !defined(GRAVTREE_SOURCE_LAZY_SUPPORTED))
    (void) active_list; (void) n_active; (void) hermite_only; (void) update_old_acc;
    (void) frozen_cand; (void) binary_replay_ii_out; (void) binary_replay_cap;
    return 0;
#else
    if(n_active <= 0) {return 1;}
    if(!active_list || !P) {return 0;}
    if(!gizmo_particle_storage_is_device_resident()
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_active)) {return 0;}
#if (SINGLE_STAR_TIMESTEPPING > 0)
    if(!binary_replay_ii_out || binary_replay_cap <= 0 || !n_binary_replay_out) {return 0;}
#else
    (void) binary_replay_ii_out; (void) binary_replay_cap;
#endif
    const bool have_frz = (frozen_cand != nullptr);
    const size_t n = (size_t) n_active;
    const size_t need_b = n * sizeof(int) + (have_frz ? n * sizeof(unsigned char) : 0u)
#if (SINGLE_STAR_TIMESTEPPING > 0)
        + (size_t) (binary_replay_cap + 1) * sizeof(int)
#endif
        + 64u;
    if(!gizmo_device_has_room(need_b, 0.5)) {return 0;}

    int *d_act = (int *) gizmo_gpu_alloc_device(n * sizeof(int), "grav_fin_act");
    unsigned char *d_frz = (d_act && have_frz) ? (unsigned char *) gizmo_gpu_alloc_device(n * sizeof(unsigned char), "grav_fin_frz") : nullptr;
#if (SINGLE_STAR_TIMESTEPPING > 0)
    int *d_bin_ii = (d_act && (!have_frz || d_frz)) ? (int *) gizmo_gpu_alloc_device((size_t) binary_replay_cap * sizeof(int), "grav_fin_bin") : nullptr;
    int *d_bin_cnt = d_bin_ii ? (int *) gizmo_gpu_alloc_device(sizeof(int), "grav_fin_bcnt") : nullptr;
    const bool alloc_ok = (d_bin_cnt != nullptr);
#else
    const bool alloc_ok = (d_act != nullptr) && (!have_frz || d_frz != nullptr);
#endif
    int ok = 0;
    if(alloc_ok) {
        const Kokkos::DefaultExecutionSpace exec;
        try {
            GIZMO_GPU_ENSURE_ALL_FRESH();
            Kokkos::deep_copy(exec,
                              Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_act, n),
                              Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(active_list, n));
            if(have_frz) {
                Kokkos::deep_copy(exec,
                                  Kokkos::View<unsigned char*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_frz, n),
                                  Kokkos::View<const unsigned char*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(frozen_cand, n));
            }
#if (SINGLE_STAR_TIMESTEPPING > 0)
            Kokkos::deep_copy(exec,
                              Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_bin_cnt, 1),
                              0);
#endif
            struct particle_data *kp = P;
            struct gas_cell_data *kc = CellP;
            const int k_hermite = hermite_only;
            const int k_upd_old = update_old_acc;
            const bool k_have_frz = have_frz;
#if (SINGLE_STAR_TIMESTEPPING > 0)
            const int k_bin_cap = binary_replay_cap;
#endif
            Kokkos::parallel_for("gpu_gravtree_finalize", Kokkos::RangePolicy<>(exec, 0, n_active),
                                 KOKKOS_LAMBDA(const int ii) {
                const int i = d_act[ii];
#ifdef HERMITE_INTEGRATION
                if(k_hermite && !eligible_for_hermite(i, kp)) {return;}
#else
                (void) k_hermite;
#endif
#if (SINGLE_STAR_TIMESTEPPING > 0)
                if(kp[i].Type == 5 && kp[i].is_in_a_binary == 1) {
                    const int slot = Kokkos::atomic_fetch_add(d_bin_cnt, 1);
                    if(slot < k_bin_cap) {d_bin_ii[slot] = ii;}
                    return;
                }
#endif
#ifdef ADAPTIVE_TREEFORCE_UPDATE
                const double dt = get_particle_timestep_in_physical(i, kp);
                if(k_have_frz && !d_frz[ii]) {
#ifdef HERMITE_INTEGRATION
                    if(k_hermite) {return;}
#endif
#ifdef GRAVACCEL_RETAINED_ON_SKIPPED_WALK
                    kp[i].GravAccel_Retained += kp[i].GravJerk * (dt * All.cf_a2inv);
                    kp[i].GravAccel = kp[i].GravAccel_Retained;
#else
                    kp[i].GravAccel += kp[i].GravJerk * (dt * All.cf_a2inv);
#endif
                    kp[i].time_since_last_treeforce += dt;
                    return;
                } else {
                    kp[i].time_since_last_treeforce = dt;
                }
#else
                (void) k_have_frz;
#endif
                kp[i].GravAccel *= All.G;
#ifdef STELLAR_DILATION_LOCAL_FRAME
                if(kp[i].Type == 4) {kp[i].acc_of_nearest_special *= All.G;}
#endif
#if (SINGLE_STAR_TIMESTEPPING > 0)
                kp[i].COM_GravAccel *= All.G;
#endif
#ifdef EVALPOTENTIAL
                kp[i].Potential *= All.G;
#ifdef BOX_PERIODIC
                if(All.ComovingIntegrationOn) {
                    kp[i].Potential -= All.G * 2.8372975 * pow(kp[i].Mass, 2.0 / 3)
                        * pow(All.OmegaMatter * 3 * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits / (8 * M_PI * All.G), 1.0 / 3);
                } else if(All.OmegaLambda > 0) {
                    kp[i].Potential -= 0.5 * All.OmegaLambda * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits * (kp[i].Pos.norm_sq());
                }
#endif
#ifdef PMGRID
                kp[i].Potential += kp[i].PM_Potential;
#endif
#endif
                if(k_upd_old) {
                    auto accel_for_opening = kp[i].GravAccel;
#ifdef PMGRID
                    accel_for_opening += kp[i].GravPM;
#endif
                    kp[i].OldAcc_LatestWalk = accel_for_opening.norm() / All.G;
                }
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
                kp[i].tidal_tensorps *= All.G;
#ifdef COMPUTE_JERK_IN_GRAVTREE
                kp[i].GravJerk *= All.G;
#endif
#if defined(PMGRID) && !defined(ADAPTIVE_GRAVSOFT_FROM_TIDAL_CRITERION)
                kp[i].tidal_tensorps += kp[i].tidal_tensorpsPM;
#endif
#endif
#if defined(RT_OTVET)
                if(kp[i].Type == 0) {
                    for(int k_freq = 0; k_freq < N_RT_FREQ_BINS; k_freq++) {
                        const double trace = kc[i].ET[k_freq].trace();
                        if(!(trace != trace) && (trace > 0)) {kc[i].ET[k_freq] /= trace;}
                        else {kc[i].ET[k_freq].set_isotropic(1. / 3.);}
                    }
                }
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
                if(kp[i].Type == 0) {
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                        kc[i].Rad_E_gamma[kf] *= kp[i].Mass / (kc[i].Density * All.cf_a3inv * C_LIGHT_CODE_REDUCED);
                    }
                }
#endif
#ifdef COSMIC_RAY_SUBGRID_LEBRON
                if(kp[i].Type == 0) {kc[i].SubGrid_CosmicRayEnergyDensity *= cr_get_source_shieldfac(i, kp, kc);}
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_FLUX)
                if(kp[i].Type == 0) {
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                        kc[i].Rad_Flux[kf] *= kp[i].Mass / (kc[i].Density * All.cf_a3inv);
                    }
                }
#if !defined(RT_DISABLE_RAD_PRESSURE)
                if((kp[i].Type == 0) && (kp[i].Mass > 0)
#ifdef HYDRO_MULTIFLUID_DM
                   && (kp[i].FluidType != FLUID_DM)
#endif
                  )
                {
                    const double vol_inv = kc[i].Density * All.cf_a3inv / kp[i].Mass;
                    const double h_i = kp[i].Get_Particle_Size() * All.cf_atime;
                    const double sigma_eff_i = kp[i].Mass / (h_i * h_i);
                    Vec3<double> radacc = {};
                    for(int kfreq = 0; kfreq < N_RT_FREQ_BINS; kfreq++) {
                        double f_slab = 1.0, erad_i = 0.0;
                        const double kappa_rad = rt_kappa(i, kfreq, kp, kc);
                        const double tau_eff = kappa_rad * sigma_eff_i;
                        if(tau_eff > 1.e-4) {f_slab = (1. - exp(-tau_eff)) / tau_eff;}
                        double acc_norm = kappa_rad * f_slab / C_LIGHT_CODE_REDUCED;
#if defined(RT_LEBRON)
                        acc_norm *= All.PhotonMomentum_Coupled_Fraction;
#endif
#if defined(RT_USE_GRAVTREE_SAVE_RAD_ENERGY)
                        erad_i = kc[i].Rad_E_gamma_Pred[kfreq] * vol_inv;
#endif
                        const Vec3<double> flux_i = kc[i].Rad_Flux_Pred[kfreq] * vol_inv;
                        const Vec3<double> vel_i = kc[i].VelPred * (1.0 / All.cf_atime);
                        const double flux_mag2 = flux_i.norm_sq() + MIN_REAL_NUMBER;
                        const double vdotflux = dot(vel_i, flux_i);
                        const Vec3<double> vdot_h = (vel_i + flux_i * (vdotflux / flux_mag2)) * erad_i;
                        radacc += (flux_i - vdot_h) * acc_norm;
                    }
#if defined(RT_RAD_PRESSURE_OUTPUT)
                    kc[i].Rad_Accel = radacc;
#else
                    kp[i].GravAccel += radacc * (1.0 / All.cf_a2inv);
#endif
                }
#endif
#endif
#ifdef RT_USE_TREECOL_FOR_NH
                {
                    double attenuation = 0.0, minimum_column = MAX_REAL_NUMBER;
                    const double kappa_photoelectric = 500. * DMAX(1e-4, (kp[i].Metallicity[0] / All.SolarAbundances[0]) * return_dust_to_metals_ratio_vs_solar(i, 0, kp, kc));
                    for(int kbin = 0; kbin < RT_USE_TREECOL_FOR_NH; kbin++) {
                        attenuation += exp(DMAX(-kp[i].ColumnDensityBins[kbin] * UNIT_SURFDEN_IN_CGS * kappa_photoelectric, -100));
                        minimum_column = DMIN(minimum_column, kp[i].ColumnDensityBins[kbin]);
                    }
                    kp[i].SigmaEff = -log(attenuation / RT_USE_TREECOL_FOR_NH) / (kappa_photoelectric * UNIT_SURFDEN_IN_CGS);
                    if(kp[i].SigmaEff < minimum_column) {kp[i].SigmaEff = minimum_column;}
                }
#endif
#if !defined(BOX_PERIODIC) && !defined(PMGRID)
                if(All.ComovingIntegrationOn) {kp[i].GravAccel += kp[i].Pos * (0.5 * All.OmegaMatter * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits);}
                if(All.ComovingIntegrationOn == 0) {kp[i].GravAccel += kp[i].Pos * (All.OmegaLambda * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits);}
#ifdef EVALPOTENTIAL
                if(All.ComovingIntegrationOn) {kp[i].Potential -= 0.5 * All.OmegaMatter * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits * kp[i].Pos.norm_sq();}
#endif
#endif
            });
#if (SINGLE_STAR_TIMESTEPPING > 0)
            int h_bin_cnt = 0;
            Kokkos::deep_copy(exec,
                              Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(&h_bin_cnt, 1),
                              Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_bin_cnt, 1));
            exec.fence("gpu_gravtree_finalize_bcnt");
            if(!gizmo_gpu_check_last_error("gpu_gravtree_finalize", n_active, 0)) {
                if(h_bin_cnt > 0 && h_bin_cnt <= binary_replay_cap) {
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(binary_replay_ii_out, (size_t) h_bin_cnt),
                                      Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_bin_ii, (size_t) h_bin_cnt));
                    exec.fence("gpu_gravtree_finalize_bin");
                    *n_binary_replay_out = h_bin_cnt;
                    ok = 1;
                } else if(h_bin_cnt == 0) {
                    *n_binary_replay_out = 0;
                    ok = 1;
                } else {
                    /* Overflow: binary sinks > binary_replay_cap; signal host to replay all Type==5 binaries. */
                    *n_binary_replay_out = -1;
                    ok = 1;
                }
            }
#else
            exec.fence("gpu_gravtree_finalize");
            if(!gizmo_gpu_check_last_error("gpu_gravtree_finalize", n_active, 0)) {ok = 1;}
#endif
        } catch(const std::exception &) {
            try {exec.fence("gpu_gravtree_finalize_err");} catch(...) {}
            ok = 0;
        }
    }
#if (SINGLE_STAR_TIMESTEPPING > 0)
    if(d_bin_cnt) {gizmo_gpu_free_device(d_bin_cnt);}
    if(d_bin_ii)  {gizmo_gpu_free_device(d_bin_ii);}
#endif
    if(d_frz) {gizmo_gpu_free_device(d_frz);}
    if(d_act) {gizmo_gpu_free_device(d_act);}
    return ok;
#endif
}


