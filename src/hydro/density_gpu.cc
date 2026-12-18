/* density_gpu.cc — GPU-accelerated hydro evaluator via Kokkos.
 *
 * GPU translation unit (Kokkos/nvcc_wrapper). Provides hydro_evaluate_gpu()
 * — Riemann/flux loop.
 *
 * The legacy density_evaluate_gpu / density_gpu_session_* path was retired
 * when density() migrated to the runner template (hydro/density_loop.cc).
 * The legacy gradient_evaluate_gpu walker was retired when gradients moved
 * to the runner Spec contract (GradientsSpec) — gradients now live in
 * hydro/gradients_loop.{h,cc}.
 *
 * Architecture follows the cooling.cc pattern:
 *   - declarations/gpu_all_mirror.h provides static __managed__ AllDeviceMirror
 *     per TU with device-pass `#define All AllDeviceMirror` redirect
 *   - Kokkos::kokkos_malloc<GIZMO_KOKKOS_SHARED_SPACE> for device-accessible data
 *   - CPU gather → GPU kernel → CPU scatter
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

/* Standard and Kokkos headers before global_data_all_struct.h
 * (its macros may conflict with stdlib names). */
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <vector>
#include <algorithm>
#include <type_traits>
#include <Kokkos_Core.hpp>

/* GPU All mirror: per-TU managed pointer to shared UVM allocation. */
#include "../declarations/gpu_all_mirror.h"

#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../core/timestep_functions.h"
#include "../mesh/kernel.h"
#include "../eos/eos_functions.h"
#ifdef RADTRANSFER
#include "../radiation/rt_functions.h"
#endif
#include "../declarations/multifluid_helpers.h"
#include "../mesh/neighbor_list.h"
#include "../mesh/ghost_writeback.h"
#include "../mesh/sfc_tiles.h"
#include "../mesh/sfc_tiles_functions.h"
#include "../system/gpu_particles_arena.h"
#include "gradient_functions.h"
#include "hydro_structs.h"
#include "cr_shock_finder.h"
#include "../declarations/gpu_numeric_macros.h"
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"
#ifndef HYDRO_SPH
#include "reimann.h"
#endif
/* Define xchange macro names so hydro_functions.h can reference the structs */
#define INPUT_STRUCT_NAME hydro_data_in
#define OUTPUT_STRUCT_NAME hydro_data_out
#include "hydro_functions.h"
#undef INPUT_STRUCT_NAME
#undef OUTPUT_STRUCT_NAME
#ifdef TRANSPORT_SUBCYCLE
#include "../core/transport_subcycle.h"
#endif


/* TILE_PERIODIC_X/Y/Z defined in sfc_tiles.h (included via gpu_neighbor_list.h) */

/* Per-TU init function: sets this TU's All_ptr to the shared UVM allocation */


/* ================================================================
   GPU neighbor list construction
   ================================================================
   Strategy:
   - Build tiles + BVH on CPU (recursive, serial — fine for ~100s of tiles)
   - Copy tiles, BVH, pool, active_indices to SharedSpace
   - Pass 1: Kokkos::parallel_for counting neighbors per particle
   - Exclusive prefix scan → CSR offsets
   - Pass 2: Kokkos::parallel_for filling neighbor indices
   ================================================================ */

/* Structs and build/free functions are in mesh/gpu_neighbor_list.h/.cc,
   shared with the symmetric neighbor list build in accel.cc. */
#include "../mesh/gpu_neighbor_list.h"

/* Density's spatial index is now the module-shared g_step_sidx
 * (mesh/gpu_neighbor_list.cc). */

/* gradient_evaluate_gpu retired in hydro corridor commit 7 (GradientsSpec) +
 * cleanup commit 7b. Gradients now run via the runner Spec contract — see
 * hydro/gradients_loop.{h,cc}. */

/* ================================================================
   Transport sub-step pair kernel (core/transport_subcycle.cc)
   ----------------------------------------------------------------
   substep_mode is HYDRO_PAIR_SUBSTEP_FIRST or HYDRO_PAIR_SUBSTEP_LATER
   (hydro_accumulate_neighbor). substep_vsig, when not NULL, holds one pair
   signal speed per CSR entry: the first sub-step writes it, later ones read
   it (it must then be non-NULL). Only the first sub-step raises wake-ups.
   levels: with per-cell sub-step levels, how many sub-steps each row's update
   covers (n_classes = 0: one).
   Kernel writes (host-visible, by index):
     i-side (active sources, indexed by aa->ii):
       kout[aa]                            — per-active output (flux deltas, MaxSignalVel, etc.)
     j-side (neighbors, indexed by j = neighbors[idx]):
       P_gpu[j].wakeup                     — HYDRO_ATOMIC_MAX
     (no MFV mass flux to j: the hydro pass already moved it this step)
     scalar:
       *NeedToWakeup                       — HYDRO_ATOMIC_STORE on wakeup trigger

   Sparse-scatter target: walk neighbors[0..csr_total_pairs] and scatter
   only the (deduplicated by idempotent assignment) j fields above. NEVER
   memcpy the full P/CellP arrays — those are populated host->arena once
   per arena cycle and not mutated by the hydro kernel.
   ================================================================ */

#ifdef TRANSPORT_SUBCYCLE
/* ================================================================
 * Step-scoped device cache for later transport sub-steps (s > 0):
 *  1) Frozen CSR prefix (offsets/neighbors/active) in device HBM
 *     (eliminates per-substep SharedSpace alloc/memcpy/free + XNACK reads);
 *  2) Under TRANSPORT_SUBSTEP_COMPACT_HBM (explicit M1 RT without CR),
 *     a compact device-resident cell snapshot (~312 B/cell vs ~3,336 B/cell
 *     for P+CellP) + device output buffer, eliminating all XNACK host<->GPU
 *     CellP page traffic during later sub-steps.
 * ================================================================ */
static int64_t *g_substep_dev_offsets   = nullptr;
static bool g_substep_dev_offsets_have_starts = false;
static const int64_t *g_substep_dev_pair_starts = nullptr;
static const int *g_substep_uploaded_neighbors = nullptr;
static int64_t g_substep_uploaded_pairs = 0;
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
static uint64_t *g_substep_level_stride = nullptr;
static int g_substep_level_stride_cap = 0;
static uint32_t g_substep_level_generation = 0;
static char *g_substep_level_scratch = nullptr;
static size_t g_substep_level_scratch_capacity = 0;
static int *g_substep_level_host_result = nullptr;
static size_t g_substep_level_host_capacity = 0;
static std::vector<int *> g_substep_level_retired_host_results;
void transport_level_gpu_end(const int *, int64_t);
#endif
static int     *g_substep_dev_neighbors = nullptr;
static int     *g_substep_dev_active    = nullptr;
static int      g_substep_dev_csr_rows  = 0;
static int64_t  g_substep_dev_csr_pairs = 0;
static int      g_substep_dev_csr_rows_cap  = 0;
static int64_t  g_substep_dev_csr_pairs_cap = 0;
static int      g_substep_dev_csr_active = 0;
static int      g_substep_dev_pool_acquiring = 0;
static constexpr size_t GIZMO_SUBSTEP_CSR_RETAIN_CAP_BYTES = 512ULL * 1024ULL * 1024ULL;
static std::string g_substep_dev_cache_release_lbl;
static std::string g_substep_release_recover_lbl;

static bool hydro_substep_dev_csr_has_storage(void)
{
    return g_substep_dev_offsets || g_substep_dev_neighbors || g_substep_dev_active
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
        || g_substep_level_stride || g_substep_level_scratch
#endif
        ;
}

static size_t hydro_substep_dev_csr_pool_bytes(void)
{
    size_t b = 0;
    if(g_substep_dev_offsets) {
        b += ((1u + g_substep_dev_offsets_have_starts) * (size_t)g_substep_dev_csr_rows_cap + 1u) * sizeof(int64_t);
    }
    if(g_substep_dev_neighbors) {b += (size_t)((g_substep_dev_csr_pairs_cap > 0) ? g_substep_dev_csr_pairs_cap : 1) * sizeof(int);}
    if(g_substep_dev_active)    {b += (size_t)g_substep_dev_csr_rows_cap * sizeof(int);}
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    b += (size_t)g_substep_level_stride_cap * sizeof(uint64_t);
    b += g_substep_level_scratch_capacity;
#endif
    return b;
}

void hydro_substep_dev_cache_clear_uploaded_csr(void)
{
    g_substep_dev_pair_starts = nullptr;
    g_substep_uploaded_neighbors = nullptr;
    g_substep_uploaded_pairs = 0;
}

static void hydro_substep_dev_csr_free_unfenced(void)
{
    if(g_substep_dev_active)    {gizmo_gpu_free_device_unfenced(g_substep_dev_active);    g_substep_dev_active = nullptr;}
    if(g_substep_dev_neighbors) {gizmo_gpu_free_device_unfenced(g_substep_dev_neighbors); g_substep_dev_neighbors = nullptr;}
    if(g_substep_dev_offsets)   {gizmo_gpu_free_device_unfenced(g_substep_dev_offsets);   g_substep_dev_offsets = nullptr;}
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    if(g_substep_level_stride) {gizmo_gpu_free_device_unfenced(g_substep_level_stride);}
    if(g_substep_level_scratch) {gizmo_gpu_free_device_unfenced(g_substep_level_scratch);}
    g_substep_level_scratch = nullptr;
    g_substep_level_scratch_capacity = 0;
    g_substep_level_stride = nullptr;
    g_substep_level_stride_cap = 0;
    g_substep_level_generation = 0;
#endif
    g_substep_dev_offsets_have_starts = false;
    hydro_substep_dev_cache_clear_uploaded_csr();
    g_substep_dev_csr_rows      = 0;
    g_substep_dev_csr_pairs     = 0;
    g_substep_dev_csr_rows_cap  = 0;
    g_substep_dev_csr_pairs_cap = 0;
    g_substep_dev_csr_active    = 0;
}

/* Fence before freeing transport device buffers: if the first fence throws (e.g. a
 * recoverable host exception), establish device completion with a pre-allocated recovery
 * fence and request a controlled stop rather than hard-exiting one rank prematurely.
 * Only hard-exit if the recovery fence itself fails to establish device completion. */
static void hydro_substep_release_fence_checked(const std::string &fence_lbl, const char *site)
{
    try {
        Kokkos::fence(fence_lbl);
    } catch(const std::exception &e) {
        try {
            Kokkos::fence(g_substep_release_recover_lbl);
        } catch(const std::exception &re) {
            char fmsg[256];
            snprintf(fmsg, sizeof(fmsg), "%s: recovery fence failed: %s", site, re.what());
            gizmo_fatal_hard_exit_reviewed(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009004, "hydro_substep_release_fence_checked: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        char fmsg[256];
        snprintf(fmsg, sizeof(fmsg), "%s: device fence failed: %s", site, e.what());
        gizmo_request_controlled_stop(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
    } catch(...) {
        try {
            Kokkos::fence(g_substep_release_recover_lbl);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009004, "hydro_substep_release_fence_checked: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        char fmsg[256];
        snprintf(fmsg, sizeof(fmsg), "%s: device fence failed", site);
        gizmo_request_controlled_stop(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
    }
}

#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
#if !defined(TRANSPORT_SUBCYCLE_COOLING) && !defined(CBE_INTEGRATOR_RADIATION) && !defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS) && defined(RT_INFRARED)
#define TRANSPORT_SUBSTEP_DYN_IR_KAPPA_ONLY 1
#endif
struct transport_substep_cell_dyn {
    int slot;
    MyDouble Rad_E_gamma_Pred[N_RT_FREQ_BINS];
    Vec3<MyDouble> Rad_Flux_Pred[N_RT_FREQ_BINS];
#ifdef TRANSPORT_SUBSTEP_DYN_IR_KAPPA_ONLY
    MyDouble Rad_Kappa_IR;
#else
    MyDouble Rad_Kappa[N_RT_FREQ_BINS];
#endif
#ifdef RT_FLUXLIMITER
    MyFloat Rad_Flux_Limiter[N_RT_FREQ_BINS];
#endif
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
    SymmetricTensor2<MyDouble> ET[N_RT_FREQ_BINS];
#endif
#ifdef RT_INFRARED
    MyDouble Radiation_Temperature;
#endif
};

static struct transport_substep_cell_compact *g_substep_dev_cells = nullptr;
static int g_substep_dev_cells_cap = 0;
static struct transport_substep_cell_compact *g_substep_host_full = nullptr;
static int g_substep_host_full_cap = 0;
static struct transport_substep_cell_dyn     *g_substep_dev_dyn   = nullptr;
static struct transport_substep_cell_dyn     *g_substep_host_dyn  = nullptr;
static int g_substep_dev_cells_slots  = 0;
static int g_substep_dev_dyn_cap      = 0;
static int g_substep_dev_dyn_alloc_cap = 0;
static int g_substep_host_dyn_cap     = 0;
static int g_substep_dev_cells_packed = 0;
static int g_substep_dev_cells_active = 0;
static int g_substep_allow_later_full_pack = 0;
static int g_substep_has_later_rows   = 0;
static int g_substep_dirty_prefix_max = 0;
static int g_substep_prepacked_act_rows = 0;
static int g_substep_ghost_sync_all   = 0;
static int g_substep_direct_ghost_recv_en = 0;
/* While g_substep_host_ghosts_stale == 1, g_substep_dev_cells holds the authoritative ghost
 * radiation state and host CellP[ghost] is stale; any host-driven unpack or sync_cells fallback
 * MUST first call hydro_substep_dev_cache_flush_ghosts_to_host() before reading/merging CellP. */
static int g_substep_ghost_direct_synced  = 0;
static int g_substep_host_ghosts_stale    = 0;
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
struct transport_substep_ghost_wire_dyn {
    int slot;
    MyFloat Rad_E_gamma_Pred[N_RT_FREQ_BINS];
    Vec3<MyFloat> Rad_Flux_Pred[N_RT_FREQ_BINS];
    MyFloat Rad_Kappa_IR;
    MyFloat Radiation_Temperature;
};
static_assert(sizeof(struct transport_substep_ghost_wire_dyn) <= sizeof(struct transport_substep_cell_dyn),
              "transport_substep_ghost_wire_dyn must fit inside g_substep_dev_dyn/host_dyn slots");
/* Open-addressed sparse set of unique ghost slots written by direct GPU unpack since the
 * last flush/pack: O(1) amortized insert with geometric growth, zero duplicates across
 * sub-steps, and zero O(NumPart)/full-halo allocation on tiny-N steps or fallback flush. */
struct SubstepDirectDirtySet {
    std::vector<int> slots;
    std::vector<uint32_t> buckets; /* occupied bucket index in ht for each inserted slot */
    std::vector<int> ht; /* power-of-2 table, -1 = empty */
    void clear() {
        for(uint32_t b : buckets) {ht[b] = -1;}
        slots.clear();
        buckets.clear();
    }
    void release() {
        std::vector<int>().swap(slots);
        std::vector<uint32_t>().swap(buckets);
        std::vector<int>().swap(ht);
    }
    void reserve_for(size_t add_n) {
        const size_t need = slots.size() + add_n;
        if(need == 0) {return;}
        if(need > slots.capacity()) {
            const size_t dbl = slots.capacity() * (size_t)2;
            const size_t cap = std::max(need, std::max((size_t)64, dbl));
            slots.reserve(cap);
        }
        if(need > buckets.capacity()) {
            const size_t dbl = buckets.capacity() * (size_t)2;
            const size_t cap = std::max(need, std::max((size_t)64, dbl));
            buckets.reserve(cap);
        }
        if(need * 2ULL > ht.size()) {
            size_t new_cap = ht.empty() ? 128ULL : (ht.size() * 2ULL);
            while(new_cap < need * 2ULL) {new_cap <<= 1;}
            std::vector<int> new_ht(new_cap, -1);
            const uint32_t mask = (uint32_t)(new_cap - 1);
            for(size_t i = 0; i < slots.size(); i++) {
                const int s = slots[i];
                uint32_t idx = gizmo_hash_slot_u32(s) & mask;
                while(new_ht[idx] != -1) {idx = (idx + 1u) & mask;}
                new_ht[idx] = s;
                buckets[i] = idx;
            }
            ht.swap(new_ht);
        }
    }
    void insert_unchecked(int s) {
        const uint32_t mask = (uint32_t)(ht.size() - 1);
        uint32_t idx = gizmo_hash_slot_u32(s) & mask;
        while(ht[idx] != -1) {
            if(ht[idx] == s) {return;}
            idx = (idx + 1u) & mask;
        }
        ht[idx] = s;
        slots.push_back(s);
        buckets.push_back(idx);
    }
};
static SubstepDirectDirtySet g_substep_direct_dirty_slots;
static uint16_t g_substep_direct_dirty_class_mask = 0u;
#endif
static std::vector<int> g_substep_ghost_idx_buf;
static std::vector<int> g_substep_touched_slots;
static std::vector<int> g_substep_touched_ghosts;
static std::vector<int> g_substep_touch_ht;
static uint32_t g_substep_touch_ht_mask  = 0u;
static uint32_t g_substep_touch_ht_probe = 0u;
static int g_substep_touch_active     = 0;
static struct transport_substep_out *g_substep_dev_out  = nullptr;
static struct transport_substep_out *g_substep_host_out = nullptr;
static int g_substep_dev_out_rows = 0;
static int g_substep_dev_out_alloc_cap = 0;
static int g_substep_host_out_cap = 0;
static int g_substep_host_out_pinned = 0;
static int g_substep_host_dyn_pinned = 0;
static int g_substep_host_dyn_inflight = 0;
static int g_substep_dev_recv_inflight = 0;
static int g_substep_dev_out_inflight = 0;
static int g_substep_defer_out_dl    = 0;
static std::string g_substep_cells_release_lbl;
static const std::string g_substep_cached_kernel_lbl("hydro_substep_cached_compact_kernel");
static const std::string g_substep_cached_fence_lbl("hydro_substep_cached_compact_fence");
static const std::string g_substep_out_dl_lbl("hydro_substep_out_dl");
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
extern int  transport_substep_kick_hbm_is_active(void);
extern void transport_substep_kick_hbm_copy_warn_async(void);
extern int  transport_substep_kick_hbm_check_warn_fenced(void);
static std::string g_substep_flush_gh_err_lbl;
static std::string g_substep_flush_gh_reuse_lbl;
static std::string g_substep_flush_gh_dl_lbl;
static std::string g_substep_direct_gh_reuse_lbl;
static std::string g_substep_direct_gh_err_lbl;
static std::string g_substep_pack_gh_dev_lbl;
static std::string g_substep_pack_gh_dev_fence_lbl;
static std::string g_substep_unpack_gh_dev_lbl;
static std::string g_substep_drain_gh_dev_lbl;
static int g_substep_direct_gh_labels_ready = 0;
#endif
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
static std::string g_substep_first_geom_release_lbl;
static std::string g_substep_first_wk_kernel_lbl;
static std::string g_substep_first_wk_fence_lbl;
static struct transport_substep_cell_geom *g_substep_dev_geom_cells = nullptr;
static int g_substep_dev_geom_cap = 0;
static struct transport_substep_cell_geom *g_substep_host_geom = nullptr;
static int g_substep_host_geom_cap = 0;
static int g_substep_first_geom_active = 0;
static int g_substep_first_geom_inflight = 0;
static int g_substep_first_sparse_only = 0;
static int g_substep_first_any_inactive_local = 0;
static int g_substep_first_wakeup_live = 0;
static int g_substep_first_wakeup_inflight = 0;
static int *g_substep_first_tb_active = nullptr;
static unsigned char *g_substep_first_row_wakeup = nullptr;
static int g_substep_first_row_wakeup_cap = 0;
static int *g_substep_first_any_wakeup = nullptr;
static int *g_substep_first_wk_rows = nullptr;
static int g_substep_first_wk_rows_cap = 0;
static int *g_substep_first_host_tb = nullptr;
static int g_substep_first_host_tb_pinned = 0;
static int *g_substep_first_host_any_wakeup = nullptr;
static int g_substep_first_host_any_wakeup_pinned = 0;
static unsigned char *g_substep_first_host_row_wakeup = nullptr;
static int g_substep_first_host_row_wakeup_cap = 0;
static int g_substep_first_host_row_wakeup_pinned = 0;
static constexpr size_t GIZMO_SUBSTEP_WAKEUP_RETAIN_CAP_BYTES = 16ULL * 1024ULL * 1024ULL;
#endif

static KOKKOS_INLINE_FUNCTION void pack_substep_cell_dyn(struct transport_substep_cell_dyn &dst, const struct gas_cell_data &c)
{
    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
        dst.Rad_E_gamma_Pred[k] = c.Rad_E_gamma_Pred[k];
        dst.Rad_Flux_Pred[k]    = c.Rad_Flux_Pred[k];
#ifndef TRANSPORT_SUBSTEP_DYN_IR_KAPPA_ONLY
        dst.Rad_Kappa[k]        = c.Rad_Kappa[k];
#endif
#ifdef RT_FLUXLIMITER
        dst.Rad_Flux_Limiter[k] = c.Rad_Flux_Limiter[k];
#endif
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        dst.ET[k]               = c.ET[k];
#endif
    }
#ifdef TRANSPORT_SUBSTEP_DYN_IR_KAPPA_ONLY
    dst.Rad_Kappa_IR = c.Rad_Kappa[RT_FREQ_BIN_INFRARED];
#endif
#ifdef RT_INFRARED
    dst.Radiation_Temperature = c.Radiation_Temperature;
#endif
}

static KOKKOS_INLINE_FUNCTION void pack_substep_cell_dyn_into_compact(struct transport_substep_cell_compact &dst, const struct gas_cell_data &c)
{
    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
        dst.Rad_E_gamma_Pred[k] = c.Rad_E_gamma_Pred[k];
        dst.Rad_Flux_Pred[k]    = c.Rad_Flux_Pred[k];
#ifndef TRANSPORT_SUBSTEP_DYN_IR_KAPPA_ONLY
        dst.Rad_Kappa[k]        = c.Rad_Kappa[k];
#endif
#ifdef RT_FLUXLIMITER
        dst.Rad_Flux_Limiter[k] = c.Rad_Flux_Limiter[k];
#endif
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        dst.ET[k]               = c.ET[k];
#endif
    }
#ifdef TRANSPORT_SUBSTEP_DYN_IR_KAPPA_ONLY
    dst.Rad_Kappa[RT_FREQ_BIN_INFRARED] = c.Rad_Kappa[RT_FREQ_BIN_INFRARED];
#endif
#ifdef RT_INFRARED
    dst.Radiation_Temperature = c.Radiation_Temperature;
#endif
}

static KOKKOS_INLINE_FUNCTION void pack_substep_cell_dyn_full(struct transport_substep_cell_compact &dst, const struct gas_cell_data &c)
{
    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
        dst.Rad_E_gamma_Pred[k] = c.Rad_E_gamma_Pred[k];
        dst.Rad_Flux_Pred[k]    = c.Rad_Flux_Pred[k];
        dst.Rad_Kappa[k]        = c.Rad_Kappa[k];
#ifdef RT_FLUXLIMITER
        dst.Rad_Flux_Limiter[k] = c.Rad_Flux_Limiter[k];
#endif
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        dst.ET[k]               = c.ET[k];
#endif
    }
#ifdef RT_INFRARED
    dst.Radiation_Temperature = c.Radiation_Temperature;
#endif
}

static KOKKOS_INLINE_FUNCTION void pack_substep_cell_full(struct transport_substep_cell_compact &dst,
                                                          int idx,
                                                          struct particle_data *P_host,
                                                          const struct gas_cell_data *CellP_host)
{
    const struct particle_data &p = P_host[idx];
    if(p.Type != 0 || !(p.Mass > 0)) {
        memset(&dst, 0, sizeof(dst));
        return;
    }
    const struct gas_cell_data &c = CellP_host[idx];
    dst.Mass    = p.Mass;
    dst.Density = c.Density;
    dst.dt_phys = get_particle_timestep_in_physical(idx, P_host);
    dst.VelPred = c.VelPred;
#ifdef SHEARING_BOX
    dst.Pos     = p.Pos;
#endif
#ifdef SINK_WIND_SPAWN
    dst.ID              = p.ID;
    dst.ConditionNumber = c.ConditionNumber;
#ifdef MHD_CONSTRAINED_GRADIENT
    if(c.FlagForConstrainedGradients == 0) {dst.ConditionNumber *= -1;}
#endif
#endif
    pack_substep_cell_dyn_full(dst, c);
}

#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
static KOKKOS_INLINE_FUNCTION void pack_substep_cell_geom(struct transport_substep_cell_geom &dst,
                                                          int idx,
                                                          const struct particle_data *P_host,
                                                          const struct gas_cell_data *CellP_host)
{
    const struct particle_data &p = P_host[idx];
    if(p.Type != 0 || !(p.Mass > 0)) {
        memset(&dst, 0, sizeof(dst));
        dst.TimeBin = 0;
        return;
    }
    const struct gas_cell_data &c = CellP_host[idx];
    dst.Pos             = p.Pos;
    dst.KernelRadius    = p.KernelRadius;
    dst.NV_T            = c.NV_T;
    dst.ConditionNumber = c.ConditionNumber;
#ifdef GALSF_SUBGRID_WINDS
    dst.DelayTime       = c.DelayTime;
#endif
#ifdef HYDRO_MULTIFLUID
    dst.FluidType       = p.FluidType;
#endif
    dst.TimeBin         = p.TimeBin;
}

static inline bool hydro_substep_first_sparse_eligible(int n_rows_all, int n_gas_slots)
{
    return (n_rows_all > 0 && n_gas_slots > 0 && (long long)n_rows_all * 4LL < (long long)n_gas_slots);
}

static size_t hydro_substep_first_wakeup_dev_bytes(void)
{
    size_t b = 0;
    if(g_substep_first_tb_active)  {b += (size_t)TIMEBINS * sizeof(int);}
    if(g_substep_first_any_wakeup) {b += sizeof(int);}
    if(g_substep_first_row_wakeup) {b += (size_t)g_substep_first_row_wakeup_cap * sizeof(unsigned char);}
    if(g_substep_first_wk_rows)    {b += (size_t)g_substep_first_wk_rows_cap * sizeof(int);}
    return b;
}

static bool hydro_substep_first_has_wakeup_dev_pool(void)
{
    return (g_substep_first_tb_active != nullptr
         || g_substep_first_any_wakeup != nullptr
         || g_substep_first_row_wakeup != nullptr
         || g_substep_first_wk_rows != nullptr);
}

static void hydro_substep_first_geom_release(bool keep_row_wakeup = false, bool already_fenced = false,
                                             bool free_dev_geom = true, bool free_wakeup = false)
{
    const bool do_free_wk_meta = free_wakeup;
    const bool do_free_wk_rows = free_wakeup && !keep_row_wakeup;
    const bool free_any = (do_free_wk_meta && (g_substep_first_any_wakeup != nullptr
                                            || g_substep_first_tb_active != nullptr
                                            || g_substep_first_wk_rows != nullptr))
                       || (do_free_wk_rows && g_substep_first_row_wakeup != nullptr)
                       || (free_dev_geom && g_substep_dev_geom_cells != nullptr);
    if(free_any && !already_fenced) {
        hydro_substep_release_fence_checked(g_substep_first_geom_release_lbl, "hydro_substep_first_geom_release");
        g_substep_first_geom_inflight = 0;
    }
    if(do_free_wk_meta) {
        if(g_substep_first_any_wakeup) {
            gizmo_gpu_free_device_unfenced(g_substep_first_any_wakeup);
            g_substep_first_any_wakeup = nullptr;
        }
        if(g_substep_first_tb_active) {
            gizmo_gpu_free_device_unfenced(g_substep_first_tb_active);
            g_substep_first_tb_active = nullptr;
        }
        if(g_substep_first_wk_rows) {
            gizmo_gpu_free_device_unfenced(g_substep_first_wk_rows);
            g_substep_first_wk_rows = nullptr;
            g_substep_first_wk_rows_cap = 0;
        }
    }
    if(do_free_wk_rows && g_substep_first_row_wakeup) {
        gizmo_gpu_free_device_unfenced(g_substep_first_row_wakeup);
        g_substep_first_row_wakeup = nullptr;
        g_substep_first_row_wakeup_cap = 0;
    }
    if(free_dev_geom && g_substep_dev_geom_cells) {
        gizmo_gpu_free_device_unfenced(g_substep_dev_geom_cells);
        g_substep_dev_geom_cells = nullptr;
        g_substep_dev_geom_cap = 0;
    }
    if(do_free_wk_meta && do_free_wk_rows) {
        g_substep_first_wakeup_live = 0;
        g_substep_first_wakeup_inflight = 0;
    }
    g_substep_first_geom_active = 0;
    g_substep_first_sparse_only = 0;
    g_substep_first_any_inactive_local = 0;
}
#endif

static constexpr size_t GIZMO_SUBSTEP_PINNED_RETAIN_CAP_BYTES = 128ULL * 1024ULL * 1024ULL;
static constexpr size_t GIZMO_SUBSTEP_HOST_RETAIN_CAP_BYTES   = 256ULL * 1024ULL * 1024ULL;
static constexpr size_t GIZMO_SUBSTEP_DEV_POOL_CAP_BYTES      = 1024ULL * 1024ULL * 1024ULL;

static void hydro_substep_host_buffers_free(void)
{
    if(g_substep_host_full) {free(g_substep_host_full); g_substep_host_full = nullptr; g_substep_host_full_cap = 0;}
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    if(g_substep_host_geom) {free(g_substep_host_geom); g_substep_host_geom = nullptr; g_substep_host_geom_cap = 0;}
    if(g_substep_first_host_tb) {
        if(g_substep_first_host_tb_pinned) {gizmo_gpu_free_pinned_host(g_substep_first_host_tb);}
        else                               {free(g_substep_first_host_tb);}
        g_substep_first_host_tb = nullptr; g_substep_first_host_tb_pinned = 0;
    }
    if(g_substep_first_host_any_wakeup) {
        if(g_substep_first_host_any_wakeup_pinned) {gizmo_gpu_free_pinned_host(g_substep_first_host_any_wakeup);}
        else                                       {free(g_substep_first_host_any_wakeup);}
        g_substep_first_host_any_wakeup = nullptr; g_substep_first_host_any_wakeup_pinned = 0;
    }
    if(g_substep_first_host_row_wakeup) {
        if(g_substep_first_host_row_wakeup_pinned) {gizmo_gpu_free_pinned_host(g_substep_first_host_row_wakeup);}
        else                                       {free(g_substep_first_host_row_wakeup);}
        g_substep_first_host_row_wakeup = nullptr; g_substep_first_host_row_wakeup_pinned = 0; g_substep_first_host_row_wakeup_cap = 0;
    }
#endif
    if(g_substep_host_out)  {
        if(g_substep_host_out_pinned) {gizmo_gpu_free_pinned_host(g_substep_host_out);}
        else                          {free(g_substep_host_out);}
        g_substep_host_out = nullptr;
    }
    g_substep_host_out_pinned = 0;
    g_substep_host_out_cap = 0;
    if(g_substep_host_dyn)  {
        if(g_substep_host_dyn_pinned) {gizmo_gpu_free_pinned_host(g_substep_host_dyn);}
        else                          {free(g_substep_host_dyn);}
        g_substep_host_dyn = nullptr;
    }
    g_substep_host_dyn_pinned = 0;
    g_substep_host_dyn_cap = 0;
    std::vector<int>().swap(g_substep_ghost_idx_buf);
    std::vector<int>().swap(g_substep_touched_slots);
    std::vector<int>().swap(g_substep_touched_ghosts);
    std::vector<int>().swap(g_substep_touch_ht);
    g_substep_touch_ht_mask = 0u;
    g_substep_touch_ht_probe = 0u;
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    g_substep_direct_dirty_slots.release();
    g_substep_direct_dirty_class_mask = 0u;
#endif
    g_substep_touch_active = 0;
}

static size_t hydro_substep_dev_pool_total_bytes(void)
{
    return (size_t)g_substep_dev_cells_cap * sizeof(struct transport_substep_cell_compact)
         + (size_t)g_substep_dev_dyn_alloc_cap * sizeof(struct transport_substep_cell_dyn)
         + (size_t)g_substep_dev_out_alloc_cap * sizeof(struct transport_substep_out)
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
         + (size_t)g_substep_dev_geom_cap * sizeof(struct transport_substep_cell_geom)
#endif
         ;
}

static void hydro_substep_cells_release(bool already_fenced = false, bool free_dev_pool = false)
{
    /* Retain g_substep_dev_{cells,geom_cells,dyn,out} up to GIZMO_SUBSTEP_DEV_POOL_CAP_BYTES
     * across non-decomp steps to avoid per-step raw hipMalloc/hipFree; always freed on
     * error/refused alloc, domain decomposition, and teardown. */
    const size_t dev_pool_b = hydro_substep_dev_pool_total_bytes();
    const bool drop_dev_pool = free_dev_pool || (dev_pool_b > GIZMO_SUBSTEP_DEV_POOL_CAP_BYTES);
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    const bool drop_wakeup_pool = drop_dev_pool || (hydro_substep_first_wakeup_dev_bytes() > GIZMO_SUBSTEP_WAKEUP_RETAIN_CAP_BYTES);
#endif
    const bool need_fence = !already_fenced && (
        g_substep_host_dyn_inflight || g_substep_dev_recv_inflight || g_substep_dev_out_inflight
        || (drop_dev_pool && (g_substep_dev_cells || g_substep_dev_dyn || g_substep_dev_out))
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        || g_substep_first_wakeup_inflight || g_substep_first_geom_inflight
        || (drop_wakeup_pool && hydro_substep_first_has_wakeup_dev_pool())
        || (drop_dev_pool && g_substep_dev_geom_cells)
#endif
    );
    if(need_fence) {
        hydro_substep_release_fence_checked(g_substep_cells_release_lbl, "hydro_substep_cells_release");
        already_fenced = true;
    }
    g_substep_host_dyn_inflight = 0;
    g_substep_dev_recv_inflight = 0;
    g_substep_dev_out_inflight = 0;
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    g_substep_first_wakeup_live = 0;
    g_substep_first_wakeup_inflight = 0;
    g_substep_first_geom_inflight = 0;
    hydro_substep_first_geom_release(false, already_fenced, drop_dev_pool, drop_wakeup_pool);
#endif
    if(drop_dev_pool && g_substep_dev_out) {
        gizmo_gpu_free_device_unfenced(g_substep_dev_out);
        g_substep_dev_out = nullptr;
        g_substep_dev_out_alloc_cap = 0;
    }
    g_substep_dev_out_rows = 0;
    g_substep_defer_out_dl = 0;
    if(drop_dev_pool && g_substep_dev_dyn) {
        gizmo_gpu_free_device_unfenced(g_substep_dev_dyn);
        g_substep_dev_dyn = nullptr;
        g_substep_dev_dyn_alloc_cap = 0;
    }
    g_substep_dev_dyn_cap = 0;
    if(drop_dev_pool && g_substep_dev_cells) {
        gizmo_gpu_free_device_unfenced(g_substep_dev_cells);
        g_substep_dev_cells = nullptr;
        g_substep_dev_cells_cap = 0;
    }
    g_substep_dev_cells_slots = 0;
    g_substep_dev_cells_packed = 0;
    g_substep_dev_cells_active = 0;
    g_substep_allow_later_full_pack = 0;
    g_substep_has_later_rows = 0;
    g_substep_dirty_prefix_max = 0;
    g_substep_prepacked_act_rows = 0;
    g_substep_ghost_sync_all = 0;
    g_substep_direct_ghost_recv_en = 0;
    g_substep_ghost_direct_synced = 0;
    g_substep_host_ghosts_stale = 0;
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    g_substep_direct_dirty_slots.release();
    g_substep_direct_dirty_class_mask = 0u;
#endif
    g_substep_touch_active = 0;
    std::vector<int>().swap(g_substep_ghost_idx_buf);
    const size_t dyn_b  = (size_t)g_substep_host_dyn_cap  * sizeof(struct transport_substep_cell_dyn);
    const size_t out_b  = (size_t)g_substep_host_out_cap  * sizeof(struct transport_substep_out);
    const size_t full_b = (size_t)g_substep_host_full_cap * sizeof(struct transport_substep_cell_compact);
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    const size_t geom_b = (size_t)g_substep_host_geom_cap * sizeof(struct transport_substep_cell_geom);
#else
    const size_t geom_b = 0;
#endif
    const size_t pinned_b = (g_substep_host_dyn_pinned ? dyn_b : 0) + (g_substep_host_out_pinned ? out_b : 0);
    if(pinned_b > GIZMO_SUBSTEP_PINNED_RETAIN_CAP_BYTES) {
        if(g_substep_host_dyn && g_substep_host_dyn_pinned) {
            gizmo_gpu_free_pinned_host(g_substep_host_dyn);
            g_substep_host_dyn = nullptr; g_substep_host_dyn_pinned = 0; g_substep_host_dyn_cap = 0;
        }
        if(g_substep_host_out && g_substep_host_out_pinned) {
            gizmo_gpu_free_pinned_host(g_substep_host_out);
            g_substep_host_out = nullptr; g_substep_host_out_pinned = 0; g_substep_host_out_cap = 0;
        }
    }
    const size_t cur_dyn_b = (size_t)g_substep_host_dyn_cap * sizeof(struct transport_substep_cell_dyn);
    const size_t cur_out_b = (size_t)g_substep_host_out_cap * sizeof(struct transport_substep_out);
    const size_t touch_b = (g_substep_touched_slots.capacity() + g_substep_touched_ghosts.capacity()
                          + g_substep_touch_ht.capacity()) * sizeof(int);
    if(full_b + geom_b + cur_dyn_b + cur_out_b + touch_b > GIZMO_SUBSTEP_HOST_RETAIN_CAP_BYTES) {
        if(g_substep_host_full) {
            free(g_substep_host_full); g_substep_host_full = nullptr; g_substep_host_full_cap = 0;
        }
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        if(g_substep_host_geom) {
            free(g_substep_host_geom); g_substep_host_geom = nullptr; g_substep_host_geom_cap = 0;
        }
#endif
        std::vector<int>().swap(g_substep_touched_slots);
        std::vector<int>().swap(g_substep_touched_ghosts);
        std::vector<int>().swap(g_substep_touch_ht);
        g_substep_touch_ht_mask = 0u;
        g_substep_touch_ht_probe = 0u;
        if(cur_dyn_b + cur_out_b > GIZMO_SUBSTEP_HOST_RETAIN_CAP_BYTES) {
            hydro_substep_host_buffers_free();
        }
    }
    g_substep_touch_active = 0;
    g_substep_touch_ht.clear();
    g_substep_touch_ht_mask = 0u;
    g_substep_touch_ht_probe = 0u;
}
#endif /* TRANSPORT_SUBSTEP_COMPACT_HBM */

int hydro_substep_dev_cache_can_prepack_kick(int n_act)
{
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    if(g_substep_dev_cells_active && g_substep_dev_cells_packed
       && g_substep_host_dyn != nullptr && g_substep_dirty_prefix_max == 0
       && n_act > 0 && n_act <= g_substep_dev_csr_rows && n_act <= g_substep_dev_dyn_cap) {
        return 1;
    }
#else
    (void)n_act;
#endif
    return 0;
}

void hydro_substep_dev_cache_prepack_row(int row, int cell_idx,
                                         const struct particle_data *p_cell,
                                         const struct gas_cell_data *c_cell)
{
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    if(p_cell != nullptr && c_cell != nullptr
       && cell_idx >= 0 && cell_idx < g_substep_dev_cells_slots
       && p_cell->Type == 0 && p_cell->Mass > 0) {
        g_substep_host_dyn[row].slot = cell_idx;
        pack_substep_cell_dyn(g_substep_host_dyn[row], *c_cell);
    } else {
        g_substep_host_dyn[row].slot = -1;
    }
#else
    (void)row; (void)cell_idx; (void)p_cell; (void)c_cell;
#endif
}

void hydro_substep_dev_cache_mark_cpu_kicked(int n_rows_kicked, int n_rows_prepacked)
{
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    if(g_substep_dev_cells_active && g_substep_dev_cells_packed) {
        if(n_rows_kicked > g_substep_dirty_prefix_max) {
            g_substep_dirty_prefix_max = n_rows_kicked;
        }
        if(n_rows_prepacked > 0 && n_rows_prepacked == n_rows_kicked && g_substep_dirty_prefix_max == n_rows_kicked) {
            g_substep_prepacked_act_rows = n_rows_prepacked;
        } else if(n_rows_kicked > 0) {
            g_substep_prepacked_act_rows = 0;
        }
    }
#else
    (void)n_rows_kicked; (void)n_rows_prepacked;
#endif
}

#ifdef TRANSPORT_SUBCYCLE
#if defined(KOKKOS_ENABLE_CUDA)
/* Grow-only device-HBM read mirror of P[] and CellP[] for non-cached transport substeps
 * on coherent unified-memory GPUs (e.g., COSMIC_RAY_FLUID or TRANSPORT_SUBCYCLE_COOLING
 * where HYDRO_PAIR_SUBSTEP_CACHED_GEOM is off). Mirrors P once per macro-step and active
 * gas + ghost CellP slices once per substep, skipping the non-gas particle hole [N_gas, num_local)
 * whenever the CSR is verified hole-free. */
static struct particle_data *g_tsub_hbm_p = nullptr;
static struct gas_cell_data *g_tsub_hbm_c = nullptr;
static size_t g_tsub_hbm_cap_p = 0;
static size_t g_tsub_hbm_cap_c = 0;
static size_t g_tsub_hbm_mirror_slots = 0;
static int g_tsub_hbm_n_p_total = 0;
static int g_tsub_hbm_n_local_gas = 0;
static int g_tsub_hbm_num_local = 0;
static int g_tsub_hbm_n_gas = 0;
static int g_tsub_hbm_n_ghost = 0;
static const struct particle_data *g_tsub_hbm_src_p = nullptr;
static const struct gas_cell_data *g_tsub_hbm_src_c = nullptr;
static int g_tsub_hbm_c_valid = 0;
static int g_tsub_hbm_hole_checked = 0;
static int g_tsub_hbm_hole_ok = 0;
static int g_tsub_hbm_hole_use_dev_csr = 0;
static int g_tsub_hbm_hole_act_n = 0;
static int64_t g_tsub_hbm_hole_pair_n = 0;
static int g_tsub_hbm_hole_n_gas = 0;
static int g_tsub_hbm_hole_num_local = 0;
static const int *g_tsub_hbm_hole_active = nullptr;
static const int *g_tsub_hbm_hole_neighbors = nullptr;
static int g_tsub_hbm_in_use = 0;
static std::vector<int> g_tsub_hbm_dirty_local;
static std::vector<unsigned char> g_tsub_hbm_dirty_flags;
static int *g_tsub_hbm_dirty_dev = nullptr;
static size_t g_tsub_hbm_dirty_dev_cap = 0;

struct alignas(16) TsubHbmChunk16 { uint64_t a, b; };

static void tsub_hbm_stream_copy(void *dst, const void *src, size_t bytes)
{
    if(bytes == 0 || !dst || !src) {return;}
    const uintptr_t ad = reinterpret_cast<uintptr_t>(dst);
    const uintptr_t as = reinterpret_cast<uintptr_t>(src);
    if(((ad | as) & 15u) == 0 && (bytes & 15u) == 0) {
        TsubHbmChunk16 *d16 = reinterpret_cast<TsubHbmChunk16 *>(dst);
        const TsubHbmChunk16 *s16 = reinterpret_cast<const TsubHbmChunk16 *>(src);
        const size_t n16 = bytes >> 4;
        Kokkos::parallel_for("tsub_hbm_copy16", Kokkos::RangePolicy<size_t>(0, n16),
            KOKKOS_LAMBDA(const size_t i) { d16[i] = s16[i]; });
    } else if(((ad | as) & 7u) == 0 && (bytes & 7u) == 0) {
        uint64_t *d8 = reinterpret_cast<uint64_t *>(dst);
        const uint64_t *s8 = reinterpret_cast<const uint64_t *>(src);
        const size_t n8 = bytes >> 3;
        Kokkos::parallel_for("tsub_hbm_copy8", Kokkos::RangePolicy<size_t>(0, n8),
            KOKKOS_LAMBDA(const size_t i) { d8[i] = s8[i]; });
    } else {
        unsigned char *d1 = reinterpret_cast<unsigned char *>(dst);
        const unsigned char *s1 = reinterpret_cast<const unsigned char *>(src);
        Kokkos::parallel_for("tsub_hbm_copy1", Kokkos::RangePolicy<size_t>(0, bytes),
            KOKKOS_LAMBDA(const size_t i) { d1[i] = s1[i]; });
    }
}

extern "C" void tsub_hbm_mirror_invalidate(void)
{
    g_tsub_hbm_c_valid = 0;
    g_tsub_hbm_hole_checked = 0;
    g_tsub_hbm_hole_ok = 0;
    for(const int i : g_tsub_hbm_dirty_local) {
        if(i >= 0 && (size_t)i < g_tsub_hbm_dirty_flags.size()) {g_tsub_hbm_dirty_flags[(size_t)i] = 0;}
    }
    g_tsub_hbm_dirty_local.clear();
}

extern "C" void tsub_hbm_mirror_mark_dirty(int index)
{
    if(!g_tsub_hbm_c_valid || index < 0 || index >= g_tsub_hbm_n_gas) {return;}
    try {
        if(g_tsub_hbm_dirty_flags.empty()) {g_tsub_hbm_dirty_flags.resize((size_t)g_tsub_hbm_n_local_gas, 0);}
        if(!g_tsub_hbm_dirty_flags[(size_t)index]) {
            g_tsub_hbm_dirty_flags[(size_t)index] = 1;
            g_tsub_hbm_dirty_local.push_back(index);
        }
    } catch(const std::bad_alloc &) {
        /* A failed dirty-list growth must never leave a stale read mirror in use. */
        tsub_hbm_mirror_invalidate();
    }
}

extern "C" void tsub_hbm_mirror_mark_dirty_list(const int *indices, int count)
{
    if(!g_tsub_hbm_c_valid || !indices || count <= 0) {return;}
    for(int n = 0; n < count; n++) {tsub_hbm_mirror_mark_dirty(indices[n]);}
}

static void tsub_hbm_free_unfenced(void)
{
    if(g_tsub_hbm_p) { gizmo_gpu_free_device_unfenced(g_tsub_hbm_p); g_tsub_hbm_p = nullptr; }
    if(g_tsub_hbm_c) { gizmo_gpu_free_device_unfenced(g_tsub_hbm_c); g_tsub_hbm_c = nullptr; }
    g_tsub_hbm_cap_p = 0;
    g_tsub_hbm_cap_c = 0;
    g_tsub_hbm_mirror_slots = 0;
    g_tsub_hbm_n_p_total = 0;
    g_tsub_hbm_n_local_gas = 0;
    g_tsub_hbm_num_local = 0;
    g_tsub_hbm_n_gas = 0;
    g_tsub_hbm_n_ghost = 0;
    g_tsub_hbm_src_p = nullptr;
    g_tsub_hbm_src_c = nullptr;
    if(g_tsub_hbm_dirty_dev) {gizmo_gpu_free_device_unfenced(g_tsub_hbm_dirty_dev); g_tsub_hbm_dirty_dev = nullptr;}
    g_tsub_hbm_dirty_dev_cap = 0;
    tsub_hbm_mirror_invalidate();
    g_tsub_hbm_dirty_flags.clear();
}

struct TsubHbmInUseGuard {
    int *flag;
    ~TsubHbmInUseGuard() { if(flag) {*flag = 0;} }
};

/* Refresh grow-only HBM read mirror of P[] and CellP[] for large-N transport substeps
 * (both cached-geometry and full/gradient sub-step kernels) on coherent unified-memory GPUs.
 * Callers MUST read through (*kp_out, *kc_out) and write through the original (P_gpu, CellP_gpu). */
static bool tsub_hbm_prepare_read_mirror(
    bool host_zero_copy, int num_total, int num_active, int64_t csr_total_pairs,
    int n_substeps, bool use_dev_csr, int full_act_n, int64_t full_pair_n,
    const int *active, const int *neighbors,
    struct particle_data *P_gpu, struct gas_cell_data *CellP_gpu,
    struct particle_data **kp_out, struct gas_cell_data **kc_out)
{
    if(host_zero_copy || num_total <= 0 || !gizmo_particle_storage_is_host_resident()) {return false;}
    constexpr int       TSUB_HBM_MIN_ACTIVE         = 4096;
    constexpr long long TSUB_HBM_MAX_COPY_RATIO     = 4;
    constexpr int64_t   TSUB_HBM_MIN_PAIRS_PER_COPY = 12;
    const int num_local   = ghost_get_num_local();
    const int n_ghost     = ghost_get_num_ghosts();
    const int n_local_gas = (N_gas > 0 && N_gas <= num_local) ? N_gas : num_local;
    const long long n_gas_copy = (long long)n_local_gas + (long long)n_ghost;
    if(!(num_active >= TSUB_HBM_MIN_ACTIVE &&
         (n_ghost == 0 || (num_local >= 0 && num_local + n_ghost <= num_total)) &&
         n_gas_copy > 0 &&
         n_substeps > 1 &&
         n_gas_copy <= (long long)num_active * TSUB_HBM_MAX_COPY_RATIO * (long long)n_substeps &&
         (int64_t)n_substeps * csr_total_pairs >= (int64_t)n_gas_copy * TSUB_HBM_MIN_PAIRS_PER_COPY)) {
        return false;
    }
    if(num_local < n_local_gas || num_local + n_ghost > num_total) {return false;}
    const size_t mirror_slots = (size_t)IMAX(n_local_gas, num_local + n_ghost);
    const bool identity_changed = !g_tsub_hbm_c_valid ||
        g_tsub_hbm_src_p != P_gpu || g_tsub_hbm_src_c != CellP_gpu ||
        g_tsub_hbm_n_p_total != num_total || g_tsub_hbm_n_gas != n_local_gas ||
        g_tsub_hbm_num_local != num_local || g_tsub_hbm_n_ghost != n_ghost ||
        g_tsub_hbm_mirror_slots != mirror_slots;
    if(identity_changed) {tsub_hbm_mirror_invalidate();}
    /* Hold in-use across every allocation below (caller owns TsubHbmInUseGuard) so an
     * allocation-retry pool trim can never evict the mirror while it is being refreshed. */
    g_tsub_hbm_in_use = 1;
    const size_t bytes_p = mirror_slots * sizeof(struct particle_data);
    const size_t bytes_c = mirror_slots * sizeof(struct gas_cell_data);
    const size_t need_bytes = bytes_p + bytes_c;
    if(g_tsub_hbm_p == nullptr || g_tsub_hbm_c == nullptr ||
       g_tsub_hbm_cap_p < bytes_p || g_tsub_hbm_cap_c < bytes_c) {
        Kokkos::fence("tsub_hbm_realloc");
        tsub_hbm_free_unfenced();
        if(gizmo_device_has_room(need_bytes, 0.75)) {
            g_tsub_hbm_p = (struct particle_data *) gizmo_gpu_alloc_device(bytes_p, "tsub_p_hbm");
            g_tsub_hbm_c = g_tsub_hbm_p
                ? (struct gas_cell_data *) gizmo_gpu_alloc_device(bytes_c, "tsub_cellp_hbm")
                : nullptr;
            if(g_tsub_hbm_p && g_tsub_hbm_c) {
                g_tsub_hbm_cap_p = bytes_p;
                g_tsub_hbm_cap_c = bytes_c;
            } else {
                tsub_hbm_free_unfenced();
            }
        }
    }
    if(!g_tsub_hbm_p || !g_tsub_hbm_c) {return false;}
    const bool hole_key_changed = !g_tsub_hbm_hole_checked ||
        g_tsub_hbm_hole_use_dev_csr != (use_dev_csr ? 1 : 0) ||
        g_tsub_hbm_hole_act_n != full_act_n ||
        g_tsub_hbm_hole_pair_n != full_pair_n ||
        g_tsub_hbm_hole_n_gas != n_local_gas ||
        g_tsub_hbm_hole_num_local != num_local ||
        g_tsub_hbm_hole_active != active ||
        g_tsub_hbm_hole_neighbors != neighbors;
    if(hole_key_changed) {
        int act_hit = 0;
        int ngb_hit = 0;
        const int lo = n_local_gas;
        const int hi = num_local;
        Kokkos::parallel_reduce("tsub_hbm_check_act", Kokkos::RangePolicy<>(0, full_act_n),
            KOKKOS_LAMBDA(const int a, int &bad) {
                const int idx = active[a];
                if(idx < 0 || idx >= num_total || (idx >= lo && idx < hi)) {bad = 1;}
            }, Kokkos::Max<int>(act_hit));
        if(act_hit <= 0 && full_pair_n > 0) {
            Kokkos::parallel_reduce("tsub_hbm_check_ngb", Kokkos::RangePolicy<int64_t>(0, full_pair_n),
                KOKKOS_LAMBDA(const int64_t n, int &bad) {
                    const int idx = neighbors[n];
                    if(idx < 0 || idx >= num_total || (idx >= lo && idx < hi)) {bad = 1;}
                }, Kokkos::Max<int>(ngb_hit));
        }
        g_tsub_hbm_hole_checked = 1;
        g_tsub_hbm_hole_ok = (act_hit <= 0 && ngb_hit <= 0) ? 1 : 0;
        g_tsub_hbm_hole_use_dev_csr = use_dev_csr ? 1 : 0;
        g_tsub_hbm_hole_act_n = full_act_n;
        g_tsub_hbm_hole_pair_n = full_pair_n;
        g_tsub_hbm_hole_n_gas = n_local_gas;
        g_tsub_hbm_hole_num_local = num_local;
        g_tsub_hbm_hole_active = active;
        g_tsub_hbm_hole_neighbors = neighbors;
    }
    if(!g_tsub_hbm_hole_ok) {return false;}
    if(identity_changed) {
        if(n_local_gas > 0) {
            tsub_hbm_stream_copy(g_tsub_hbm_p, P_gpu, (size_t)n_local_gas * sizeof(struct particle_data));
            tsub_hbm_stream_copy(g_tsub_hbm_c, CellP_gpu, (size_t)n_local_gas * sizeof(struct gas_cell_data));
        }
    } else if(!g_tsub_hbm_dirty_local.empty()) {
        const size_t dirty_n = g_tsub_hbm_dirty_local.size();
        if(dirty_n * 2 >= (size_t)n_local_gas) {
            /* Once half the local gas is dirty, a full contiguous transfer is
             * cheaper than an index gather and is fully coalesced by the
             * byte/chunk copy below.  P is refreshed too: the transport
             * kernel only scatters wakeup in the common path, but retaining a
             * complete read mirror is required if another enabled transport
             * option writes a particle field. */
            tsub_hbm_stream_copy(g_tsub_hbm_p, P_gpu,
                                 (size_t)n_local_gas * sizeof(struct particle_data));
            tsub_hbm_stream_copy(g_tsub_hbm_c, CellP_gpu,
                                 (size_t)n_local_gas * sizeof(struct gas_cell_data));
        } else {
        if(dirty_n > g_tsub_hbm_dirty_dev_cap) {
            int *old_dirty = g_tsub_hbm_dirty_dev;
            g_tsub_hbm_dirty_dev = nullptr;
            g_tsub_hbm_dirty_dev_cap = 0;
            if(old_dirty) {gizmo_gpu_free_device(old_dirty);}
            int *new_dirty = (int *)gizmo_gpu_alloc_device(dirty_n * sizeof(int), "tsub_hbm_dirty");
            if(!new_dirty) {tsub_hbm_mirror_invalidate(); return false;}
            g_tsub_hbm_dirty_dev = new_dirty;
            g_tsub_hbm_dirty_dev_cap = dirty_n;
        }
        try {
            using DInt = Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
            using HInt = Kokkos::View<const int *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
            Kokkos::deep_copy(DInt(g_tsub_hbm_dirty_dev, dirty_n), HInt(g_tsub_hbm_dirty_local.data(), dirty_n));
            const int *dirty = g_tsub_hbm_dirty_dev;
            struct particle_data *mirror_p = g_tsub_hbm_p;
            struct gas_cell_data *mirror_c = g_tsub_hbm_c;
            const size_t p_chunks = (sizeof(struct particle_data) + 15) / 16;
            const size_t c_chunks = (sizeof(struct gas_cell_data) + 15) / 16;
            const size_t total_chunks = dirty_n * (p_chunks + c_chunks);
            Kokkos::parallel_for("tsub_hbm_gather_dirty", Kokkos::RangePolicy<size_t>(0, total_chunks),
                KOKKOS_LAMBDA(const size_t tid) {
                    const size_t q = tid / (p_chunks + c_chunks);
                    const size_t local = tid - q * (p_chunks + c_chunks);
                    const int i = dirty[q];
                    const bool copy_p = local < p_chunks;
                    const size_t chunk = copy_p ? local : local - p_chunks;
                    const size_t bytes = copy_p ? sizeof(struct particle_data) : sizeof(struct gas_cell_data);
                    const unsigned char *src = copy_p
                        ? reinterpret_cast<const unsigned char *>(P_gpu + i)
                        : reinterpret_cast<const unsigned char *>(CellP_gpu + i);
                    unsigned char *dst = copy_p
                        ? reinterpret_cast<unsigned char *>(mirror_p + i)
                        : reinterpret_cast<unsigned char *>(mirror_c + i);
                    const size_t begin = chunk * 16;
                    const size_t end = (begin + 16 < bytes) ? begin + 16 : bytes;
                    for(size_t b = begin; b < end; b++) {dst[b] = src[b];}
                });
        } catch(const std::exception &) {tsub_hbm_mirror_invalidate(); return false;}
        }
    }
    if(n_ghost > 0) {
        tsub_hbm_stream_copy(g_tsub_hbm_p + num_local, P_gpu + num_local,
                             (size_t)n_ghost * sizeof(struct particle_data));
        tsub_hbm_stream_copy(g_tsub_hbm_c + num_local, CellP_gpu + num_local,
                             (size_t)n_ghost * sizeof(struct gas_cell_data));
    }
    g_tsub_hbm_mirror_slots = mirror_slots;
    g_tsub_hbm_n_p_total   = num_total;
    g_tsub_hbm_n_local_gas = n_local_gas;
    g_tsub_hbm_num_local   = num_local;
    g_tsub_hbm_n_gas       = n_local_gas;
    g_tsub_hbm_n_ghost     = n_ghost;
    g_tsub_hbm_src_p       = P_gpu;
    g_tsub_hbm_src_c       = CellP_gpu;
    g_tsub_hbm_c_valid     = 1;
    if(g_tsub_hbm_dirty_flags.size() != (size_t)n_local_gas) {
        try {g_tsub_hbm_dirty_flags.assign((size_t)n_local_gas, 0);}
        catch(const std::bad_alloc &) {tsub_hbm_mirror_invalidate(); return false;}
    }
    for(const int i : g_tsub_hbm_dirty_local) {g_tsub_hbm_dirty_flags[(size_t)i] = 0;}
    g_tsub_hbm_dirty_local.clear();
    g_tsub_hbm_in_use      = 1;
    *kp_out = g_tsub_hbm_p;
    *kc_out = g_tsub_hbm_c;
    return true;
}
#else
extern "C" void tsub_hbm_mirror_invalidate(void) {}
extern "C" void tsub_hbm_mirror_mark_dirty(int) {}
extern "C" void tsub_hbm_mirror_mark_dirty_list(const int *, int) {}
#endif
#endif

void hydro_substep_dev_cache_release(void)
{
    bool did_fence = false;
    const bool free_csr_pool = hydro_substep_dev_csr_has_storage() && !g_substep_dev_pool_acquiring
                            && !g_substep_uploaded_neighbors && hydro_substep_dev_csr_pool_bytes() > GIZMO_SUBSTEP_CSR_RETAIN_CAP_BYTES;
    /* Fence only when live/in-flight device work or buffers being freed exist; idle retained
     * pool storage (CSR / g_substep_dev_cells / g_substep_dev_geom_cells with active==0) must
     * not trigger a global Kokkos fence on subsequent host-only tiny steps. */
    const bool any_dev = (g_substep_dev_csr_active != 0 || free_csr_pool)
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
        || (g_substep_dev_cells_active != 0 || g_substep_host_dyn_inflight != 0 || g_substep_dev_recv_inflight != 0 || g_substep_dev_out_inflight != 0)
#endif
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        || (g_substep_first_wakeup_inflight != 0 || g_substep_first_geom_inflight != 0)
#endif
        ;
    if(any_dev) {
        hydro_substep_release_fence_checked(g_substep_dev_cache_release_lbl, "hydro_substep_dev_cache_release");
        did_fence = true;
    }
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    hydro_substep_cells_release(did_fence);
#endif
#if defined(TRANSPORT_SUBCYCLE) && defined(KOKKOS_ENABLE_CUDA)
    tsub_hbm_mirror_invalidate();
#endif
    (void)did_fence;
    if(free_csr_pool) {
        hydro_substep_dev_csr_free_unfenced();
    } else {
        g_substep_dev_csr_rows = 0;
        g_substep_dev_csr_pairs = 0;
        g_substep_dev_csr_active = 0;
    }
}

void hydro_substep_dev_pool_trim(void)
{
    (void) hydro_substep_dev_pool_trim_if_idle();
}

#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
static int hydro_substep_drop_idle_pool_checked(const char *tag)
{
    std::string fence_label, recover_label;
    try {
        fence_label.assign(tag ? tag : "hydro_substep_drop_idle_pool");
        recover_label.assign("hydro_substep_drop_idle_pool_recover");
    } catch(...) {
        return 0; /* host OOM preparing optional trim label: decline trim cleanly */
    }
    try {
        Kokkos::fence(fence_label);
    } catch(const std::exception &e) {
        try {
            Kokkos::fence(recover_label);
        } catch(const std::exception &re) {
            char fmsg[256];
            snprintf(fmsg, sizeof(fmsg), "%s: optional trim recovery fence failed: %s",
                     tag ? tag : "hydro_substep_drop_idle_pool", re.what());
            gizmo_fatal_hard_exit_reviewed(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009004, "hydro_substep_drop_idle_pool_checked: optional trim recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        char fmsg[256];
        snprintf(fmsg, sizeof(fmsg), "%s: optional idle-pool trim fence failed: %s",
                 tag ? tag : "hydro_substep_drop_idle_pool", e.what());
        gizmo_request_controlled_stop(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
        return 0; /* recovery fence established device health: leave idle pool intact, stop collectively */
    } catch(...) {
        try {
            Kokkos::fence(recover_label);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009004, "hydro_substep_drop_idle_pool_checked: optional trim recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009004, "hydro_substep_drop_idle_pool_checked: optional idle-pool trim fence failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 0;
    }
    try {
        hydro_substep_cells_release(/*already_fenced=*/true, /*free_dev_pool=*/true);
        if(g_substep_dev_csr_active == 0) {
            hydro_substep_dev_csr_free_unfenced();
        }
    } catch(const std::exception &e) {
        char fmsg[256];
        snprintf(fmsg, sizeof(fmsg), "%s: pool release failed: %s", tag ? tag : "hydro_substep_drop_idle_pool", e.what());
        gizmo_fatal_hard_exit_reviewed(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
    } catch(...) {
        gizmo_fatal_hard_exit_reviewed(90009004, "hydro_substep_drop_idle_pool_checked: pool release failed",
                                       __FILE__, __LINE__, __FUNCTION__);
    }
    return 1;
}
#endif

extern "C" int hydro_substep_dev_pool_trim_if_idle(void)
{
    if(g_substep_dev_pool_acquiring != 0) {return 0;}
    const bool have_idle_csr = g_substep_dev_csr_active == 0 && hydro_substep_dev_csr_has_storage();
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    if(g_substep_dev_cells_active != 0) {
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        /* Once the first-pass kernel has finished (g_substep_first_geom_active == 0),
         * g_substep_dev_geom_cells is idle even while g_substep_dev_cells stays live
         * for wakeup/substeps 1..N; reclaim it independently under HBM pressure. */
        if(g_substep_dev_geom_cells != nullptr && g_substep_first_geom_active == 0) {
            std::string fence_label, recover_label;
            try {
                fence_label.assign("hydro_substep_trim_idle_geom");
                recover_label.assign("hydro_substep_trim_idle_geom_recover");
            } catch(...) {
                return 0; /* host OOM preparing optional trim label: decline trim cleanly */
            }
            try {
                Kokkos::fence(fence_label);
            } catch(const std::exception &e) {
                try {
                    Kokkos::fence(recover_label);
                } catch(const std::exception &re) {
                    char fmsg[256];
                    snprintf(fmsg, sizeof(fmsg), "hydro_substep_trim_idle_geom: recovery fence failed: %s", re.what());
                    gizmo_fatal_hard_exit_reviewed(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
                } catch(...) {
                    gizmo_fatal_hard_exit_reviewed(90009004, "hydro_substep_trim_idle_geom: recovery fence failed",
                                                   __FILE__, __LINE__, __FUNCTION__);
                }
                char fmsg[256];
                snprintf(fmsg, sizeof(fmsg), "hydro_substep_trim_idle_geom: optional trim fence failed: %s", e.what());
                gizmo_request_controlled_stop(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
                return 0; /* recovery fence established device health: leave idle geom intact, stop collectively */
            } catch(...) {
                try {
                    Kokkos::fence(recover_label);
                } catch(...) {
                    gizmo_fatal_hard_exit_reviewed(90009004, "hydro_substep_trim_idle_geom: recovery fence failed",
                                                   __FILE__, __LINE__, __FUNCTION__);
                }
                gizmo_request_controlled_stop(90009004, "hydro_substep_trim_idle_geom: optional trim fence failed",
                                              __FILE__, __LINE__, __FUNCTION__);
                return 0;
            }
            gizmo_gpu_free_device_unfenced(g_substep_dev_geom_cells);
            g_substep_dev_geom_cells = nullptr;
            g_substep_dev_geom_cap = 0;
            g_substep_first_geom_inflight = 0;
            return 1;
        }
#endif
        return 0;
    }
    bool have_pool = have_idle_csr || (g_substep_dev_cells != nullptr)
                  || (g_substep_dev_dyn != nullptr) || (g_substep_dev_out != nullptr);
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    have_pool = have_pool || (g_substep_dev_geom_cells != nullptr)
                          || (!g_substep_first_wakeup_live && hydro_substep_first_has_wakeup_dev_pool());
#endif
#if defined(TRANSPORT_SUBCYCLE) && defined(KOKKOS_ENABLE_CUDA)
    const bool have_idle_tsub_hbm = (g_tsub_hbm_in_use == 0 && (g_tsub_hbm_p != nullptr || g_tsub_hbm_c != nullptr));
#else
    const bool have_idle_tsub_hbm = false;
#endif
    if(!have_pool && !have_idle_tsub_hbm) {return 0;}
    int rc_drop = 0;
    if(have_pool) {
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        if(g_substep_first_wakeup_live == 0)
#endif
        {
            rc_drop = hydro_substep_drop_idle_pool_checked("hydro_substep_dev_pool_trim_if_idle");
        }
    }
#if defined(TRANSPORT_SUBCYCLE) && defined(KOKKOS_ENABLE_CUDA)
    if(have_idle_tsub_hbm) {
        if(!rc_drop) {
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
            if(g_substep_first_wakeup_live != 0) {return 0;}
#endif
            if(!hydro_substep_drop_idle_pool_checked("hydro_substep_trim_idle_hbm")) {return 0;}
        }
        tsub_hbm_free_unfenced();
        rc_drop = 1;
    }
#endif
    return rc_drop;
#else
#if defined(TRANSPORT_SUBCYCLE) && defined(KOKKOS_ENABLE_CUDA)
    const bool have_idle_tsub_hbm = (g_tsub_hbm_in_use == 0 && (g_tsub_hbm_p != nullptr || g_tsub_hbm_c != nullptr));
#else
    const bool have_idle_tsub_hbm = false;
#endif
    if(!have_idle_csr && !have_idle_tsub_hbm) {return 0;}
    std::string fence_label, recover_label;
    try {
        fence_label.assign("hydro_substep_trim_idle_csr");
        recover_label.assign("hydro_substep_trim_idle_csr_recover");
    } catch(...) {
        return 0;
    }
    try {
        Kokkos::fence(fence_label);
    } catch(const std::exception &e) {
        try {
            Kokkos::fence(recover_label);
        } catch(const std::exception &re) {
            char fmsg[256];
            snprintf(fmsg, sizeof(fmsg), "hydro_substep_trim_idle_csr: recovery fence failed: %s", re.what());
            gizmo_fatal_hard_exit_reviewed(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009004, "hydro_substep_trim_idle_csr: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        char fmsg[256];
        snprintf(fmsg, sizeof(fmsg), "hydro_substep_trim_idle_csr: optional trim fence failed: %s", e.what());
        gizmo_request_controlled_stop(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
        return 0;
    } catch(...) {
        try {
            Kokkos::fence(recover_label);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009004, "hydro_substep_trim_idle_csr: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009004, "hydro_substep_trim_idle_csr: optional trim fence failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 0;
    }
    if(have_idle_csr) {hydro_substep_dev_csr_free_unfenced();}
#if defined(TRANSPORT_SUBCYCLE) && defined(KOKKOS_ENABLE_CUDA)
    if(have_idle_tsub_hbm) {tsub_hbm_free_unfenced();}
#endif
    return 1;
#endif
}

void hydro_substep_host_cache_release(void)
{
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    transport_level_gpu_end(nullptr, 0);
    gizmo_gpu_free_pinned_host(g_substep_level_host_result);
    g_substep_level_host_result = nullptr;
    g_substep_level_host_capacity = 0;
    for(int *buf : g_substep_level_retired_host_results) {gizmo_gpu_free_pinned_host(buf);}
    g_substep_level_retired_host_results.clear();
#endif
    hydro_substep_dev_cache_release();
    if(hydro_substep_dev_csr_has_storage()
#if defined(TRANSPORT_SUBCYCLE) && defined(KOKKOS_ENABLE_CUDA)
       || g_tsub_hbm_p || g_tsub_hbm_c
#endif
       ) {
        hydro_substep_release_fence_checked(g_substep_dev_cache_release_lbl, "hydro_substep_host_cache_release");
        hydro_substep_dev_csr_free_unfenced();
#if defined(TRANSPORT_SUBCYCLE) && defined(KOKKOS_ENABLE_CUDA)
        tsub_hbm_free_unfenced();
#endif
    }
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    hydro_substep_cells_release(false, /*free_dev_pool=*/true);
    hydro_substep_host_buffers_free();
#endif
}

int hydro_substep_default_space_is_host(void)
{
    return gizmo_gpu_default_space_is_host() ? 1 : 0;
}

void hydro_substep_dev_cache_set_defer_out_dl(int defer)
{
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    g_substep_defer_out_dl = (defer != 0) ? 1 : 0;
#else
    (void)defer;
#endif
}

int hydro_substep_dev_cache_check_deferred_error(void)
{
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    const int had_deferred = g_substep_dev_out_inflight
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
                          || g_substep_first_geom_inflight
#endif
                          ;
    if(had_deferred) {
        g_substep_dev_out_inflight = 0;
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        g_substep_first_geom_inflight = 0;
#endif
        return gizmo_gpu_check_last_error("hydro_substep_deferred_kernel", g_substep_dev_out_rows);
    }
#endif
    return 0;
}

int hydro_substep_dev_cache_note_stream_fenced(void)
{
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    ghost_plan_device_recv_fenced();
    g_substep_host_dyn_inflight = 0;
    g_substep_dev_recv_inflight = 0;
    return hydro_substep_dev_cache_check_deferred_error();
#else
    return 0;
#endif
}

int hydro_substep_dev_cache_is_cells_active(void)
{
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    return g_substep_dev_cells_active ? 1 : 0;
#else
    return 0;
#endif
}

#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
static inline bool hydro_substep_first_geom_pool_ready(int n_slots)
{
    return (g_substep_dev_geom_cells != nullptr && g_substep_dev_geom_cap >= n_slots);
}
static inline bool hydro_substep_first_amortizes_alloc_rule(int n_rows_all, int n_slots)
{
    return (n_slots > 0 && n_rows_all >= 2048 && (long long)n_rows_all * 4LL >= (long long)n_slots);
}
#endif

/* Conservative pre-acquire hint sharing hydro_substep_dev_cache_acquire()'s pool and
 * allocation predicates: returns 1 when this rank will not take first-compact HBM
 * (host backend, host-OpenMP small-step dispatch, or non-cell-level sparse step without
 * resident pools and without enough later-substep work to amortize fresh allocation). */
int hydro_substep_dev_cache_needs_full_ghosts_early(int n_rows_all, int64_t n_pairs_all, int n_slots, int n_sub_known)
{
    if(gizmo_gpu_default_space_is_host() != 0) {return 1;}
    if(n_rows_all <= 0) {return 0;}
    if(hydro_substep_use_host_omp(n_rows_all, n_pairs_all)) {return 1;}
#if defined(TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM) && !defined(TRANSPORT_SUBCYCLE_CELL_LEVELS)
    if(n_slots > 0) {
        const bool cells_ready = (g_substep_dev_cells != nullptr && g_substep_dev_cells_cap >= n_slots);
        const bool pool_ready  = (cells_ready && hydro_substep_first_geom_pool_ready(n_slots));
        const bool amortizes_alloc = hydro_substep_first_amortizes_alloc_rule(n_rows_all, n_slots);
        const long long later_rows = (n_sub_known > 1) ? (long long)n_rows_all * (long long)(n_sub_known - 1) : 0LL;
        const bool later_may_amortize = (n_rows_all >= 2048 && later_rows > 0
                                         && (cells_ready || later_rows * 2LL >= (long long)n_slots));
        if(!pool_ready && !amortizes_alloc && !later_may_amortize) {return 1;}
    }
#else
    (void)n_slots; (void)n_sub_known;
#endif
    return 0;
}

void hydro_substep_dev_cache_get_kick_views(int *n_csr_rows_out, int **dev_active_out,
                                            void **dev_out_out, int *dev_out_rows_out,
                                            void **dev_cells_out, int *dev_cells_slots_out,
                                            int *dev_cells_active_out,
                                            int *dev_cells_packed_out)
{
    if(n_csr_rows_out)      {*n_csr_rows_out      = g_substep_dev_csr_active ? g_substep_dev_csr_rows : 0;}
    if(dev_active_out)      {*dev_active_out      = g_substep_dev_csr_active ? g_substep_dev_active : nullptr;}
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    if(dev_out_out)         {*dev_out_out         = g_substep_dev_cells_active ? (void *)g_substep_dev_out : nullptr;}
    if(dev_out_rows_out)    {*dev_out_rows_out    = g_substep_dev_cells_active ? g_substep_dev_out_rows : 0;}
    if(dev_cells_out)       {*dev_cells_out       = g_substep_dev_cells_active ? (void *)g_substep_dev_cells : nullptr;}
    if(dev_cells_slots_out) {*dev_cells_slots_out = g_substep_dev_cells_active ? g_substep_dev_cells_slots : 0;}
    if(dev_cells_active_out){*dev_cells_active_out= g_substep_dev_cells_active ? 1 : 0;}
    if(dev_cells_packed_out){*dev_cells_packed_out= (g_substep_dev_cells_active && g_substep_dev_cells_packed) ? 1 : 0;}
#else
    if(dev_out_out)         {*dev_out_out         = nullptr;}
    if(dev_out_rows_out)    {*dev_out_rows_out    = 0;}
    if(dev_cells_out)       {*dev_cells_out       = nullptr;}
    if(dev_cells_slots_out) {*dev_cells_slots_out = 0;}
    if(dev_cells_active_out){*dev_cells_active_out= 0;}
    if(dev_cells_packed_out){*dev_cells_packed_out= 0;}
#endif
}

void hydro_substep_dev_cache_acquire(int n_slots, int num_ghosts, long long total_later_rows,
                                     int n_rows_all, int64_t n_pairs_all,
                                     int n_rows_later,
                                     const int *active_host,
                                     const int64_t *offsets_host,
                                     const int *neighbors_host,
                                     int64_t n_pairs_later,
                                     size_t prior_cache_bytes)
{
    hydro_substep_dev_cache_release();
    if(gizmo_gpu_default_space_is_host() != 0 || (n_rows_all <= 0 && n_rows_later <= 0)) {return;}
    /* Pre-allocate the outer release fence label before publishing any CSR or compact buffers
     * so teardown/controlled-stop release under host OOM never throws constructing a std::string. */
    try {
        if(g_substep_dev_cache_release_lbl.empty()) {
            g_substep_dev_cache_release_lbl.assign("hydro_substep_dev_cache_release");
        }
        if(g_substep_release_recover_lbl.empty()) {
            g_substep_release_recover_lbl.assign("hydro_substep_release_recover");
        }
    } catch(...) {
        return;
    }
    struct AcqGuard {
        int &flag;
        explicit AcqGuard(int &f) : flag(f) { flag = 1; }
        ~AcqGuard() { flag = 0; }
    } acq_guard(g_substep_dev_pool_acquiring);
    struct UploadedCsrGuard {
        ~UploadedCsrGuard() {g_substep_uploaded_neighbors = nullptr;}
    } uploaded_csr_guard;
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    /* Pre-allocate release fence labels before activating any device cache so cleanup
     * paths under host memory exhaustion never throw constructing a std::string. */
    try {
        if(g_substep_cells_release_lbl.empty()) {
            g_substep_cells_release_lbl.assign("hydro_substep_cells_release");
        }
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        if(g_substep_first_geom_release_lbl.empty()) {
            g_substep_first_geom_release_lbl.assign("hydro_substep_first_geom_release");
        }
        if(g_substep_first_wk_kernel_lbl.empty()) {
            g_substep_first_wk_kernel_lbl.assign("hydro_substep_wakeup_only_kernel");
        }
        if(g_substep_first_wk_fence_lbl.empty()) {
            g_substep_first_wk_fence_lbl.assign("hydro_substep_wakeup_only_fence");
        }
#endif
    } catch(...) {
        return;
    }
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    if(!g_substep_direct_gh_labels_ready) {
        try {
            g_substep_flush_gh_err_lbl.assign("hydro_substep_flush_gh_err");
            g_substep_flush_gh_reuse_lbl.assign("hydro_substep_flush_gh_reuse");
            g_substep_flush_gh_dl_lbl.assign("hydro_substep_flush_gh_dl");
            g_substep_direct_gh_reuse_lbl.assign("hydro_substep_direct_gh_reuse");
            g_substep_direct_gh_err_lbl.assign("hydro_substep_direct_gh_err");
            g_substep_pack_gh_dev_lbl.assign("hydro_substep_pack_ghost_wire_dev");
            g_substep_pack_gh_dev_fence_lbl.assign("hydro_substep_pack_ghost_wire_fence");
            g_substep_unpack_gh_dev_lbl.assign("hydro_substep_scatter_ghost_wire_dev");
            g_substep_drain_gh_dev_lbl.assign("hydro_substep_drain_ghost_recv_dev");
            g_substep_direct_gh_labels_ready = 1;
        } catch(...) {
            g_substep_direct_gh_labels_ready = 0;
        }
    }
#endif
#endif

    /* Stage 1 (rank-local, O(csr_rows + csr_pairs)): Frozen CSR in device HBM.
     * Prefer staging the full active CSR [0..n_rows_all) so sub-step 0 and all later
     * sub-steps (which consume the exact prefix [0..n_rows_later)) share one HBM copy;
     * fall back to the later-only prefix if full CSR does not fit in HBM. */
    const int64_t *pair_starts_host = transport_subcycle_pair_starts();
    g_substep_dev_pair_starts = nullptr;
    int csr_rows = n_rows_later;
    int64_t csr_pairs = n_pairs_later;
    auto has_room_or_trim_pool = [&](size_t need_b, double frac) -> bool {
        if(gizmo_device_has_room(need_b, frac)) {return true;}
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
        bool have_pool = (g_substep_dev_cells != nullptr);
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        have_pool = have_pool || (g_substep_dev_geom_cells != nullptr)
                              || (!g_substep_first_wakeup_live && hydro_substep_first_has_wakeup_dev_pool());
#endif
        if(have_pool && hydro_substep_drop_idle_pool_checked("hydro_substep_acquire_trim_pool")) {
            return (gizmo_device_has_room(need_b, frac) != 0);
        }
#endif
        return false;
    };
    const auto offsets_bytes = [pair_starts_host](int rows) {
        return ((1u + (pair_starts_host != nullptr)) * (size_t)rows + 1u) * sizeof(int64_t);
    };
    const auto need_csr_rows = [pair_starts_host](int rows) {
        return !g_substep_dev_offsets || !g_substep_dev_active || g_substep_dev_csr_rows_cap < rows
            || (pair_starts_host && !g_substep_dev_offsets_have_starts);
    };
    auto csr_inc_bytes = [&](int want_rows, int64_t want_pairs) -> size_t {
        size_t b = 0;
        if(need_csr_rows(want_rows)) {
            b += offsets_bytes(want_rows) + (size_t)want_rows * sizeof(int);
        }
        if(!g_substep_dev_neighbors || g_substep_dev_csr_pairs_cap < want_pairs) {
            b += (size_t)((want_pairs > 0) ? want_pairs : 1) * sizeof(int);
        }
        return b;
    };
    auto has_room_for_csr = [&](int want_rows, int64_t want_pairs, double frac) -> bool {
        size_t inc_b = csr_inc_bytes(want_rows, want_pairs);
        if(inc_b == 0 || gizmo_device_has_room(inc_b, frac)) {return true;}
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
        bool have_pool = (g_substep_dev_cells != nullptr);
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        have_pool = have_pool || (g_substep_dev_geom_cells != nullptr)
                              || (!g_substep_first_wakeup_live && hydro_substep_first_has_wakeup_dev_pool());
#endif
        if(have_pool && hydro_substep_drop_idle_pool_checked("hydro_substep_acquire_trim_pool")) {
            /* Trim also releases idle retained CSR arrays, so recompute incremental bytes post-trim. */
            inc_b = csr_inc_bytes(want_rows, want_pairs);
            return (inc_b == 0 || gizmo_device_has_room(inc_b, frac) != 0);
        }
#endif
        return false;
    };
    /* prior_cache_bytes are already allocated on device and reflected in live free HBM;
     * check only the incremental CSR allocation against available device headroom. */
    (void)prior_cache_bytes;
    if(n_rows_all > 0) {
        const bool worth_full_csr = (n_rows_later > 0) || !hydro_substep_use_host_omp(n_rows_all, n_pairs_all);
        if(worth_full_csr && has_room_for_csr(n_rows_all, n_pairs_all, 0.5)) {
            csr_rows  = n_rows_all;
            csr_pairs = n_pairs_all;
        }
    }
    if(csr_rows <= 0 || (pair_starts_host && csr_rows != n_rows_all)) {return;}

    const size_t off_bytes = ((size_t)csr_rows + 1u) * sizeof(int64_t);
    const size_t start_bytes = pair_starts_host ? (size_t)csr_rows * sizeof(int64_t) : 0;
    const size_t ngb_bytes = (size_t)((csr_pairs > 0) ? csr_pairs : 1) * sizeof(int);
    const size_t act_bytes = (size_t)csr_rows * sizeof(int);

    /* Reuse retained CSR device pool when capacity already suffices (eliminating per-step
     * hipMalloc/hipFree round-trips). Separate capacity checks for row vs pair arrays allow
     * independent grow-only retention capped at GIZMO_SUBSTEP_CSR_RETAIN_CAP_BYTES. */
    bool need_rows_alloc  = need_csr_rows(csr_rows);
    bool need_pairs_alloc = (!g_substep_dev_neighbors || g_substep_dev_csr_pairs_cap < csr_pairs);
    if(need_rows_alloc || need_pairs_alloc) {
        /* Previous hydro_substep_dev_cache_release() already fenced if CSR was active;
         * release any undersized arrays before checking headroom so their bytes count as free. */
        if(need_rows_alloc) {
            if(g_substep_dev_active)  {gizmo_gpu_free_device_unfenced(g_substep_dev_active);  g_substep_dev_active = nullptr;}
            if(g_substep_dev_offsets) {gizmo_gpu_free_device_unfenced(g_substep_dev_offsets); g_substep_dev_offsets = nullptr;}
            g_substep_dev_csr_rows_cap = 0;
        }
        if(need_pairs_alloc) {
            if(g_substep_dev_neighbors) {gizmo_gpu_free_device_unfenced(g_substep_dev_neighbors); g_substep_dev_neighbors = nullptr;}
            g_substep_uploaded_neighbors = nullptr;
            g_substep_dev_csr_pairs_cap = 0;
        }
        int alloc_rows_cap = csr_rows;
        int64_t alloc_pairs_cap = (csr_pairs > 0) ? csr_pairs : 1;
        if(need_rows_alloc) {
            const int64_t grow_r = (int64_t)csr_rows + ((int64_t)csr_rows >> 3);
            if(grow_r > csr_rows && grow_r <= (int64_t)INT_MAX) {alloc_rows_cap = (int)grow_r;}
        }
        if(need_pairs_alloc && csr_pairs > 0) {
            const int64_t grow_p = csr_pairs + (csr_pairs >> 3);
            if(grow_p > csr_pairs) {alloc_pairs_cap = grow_p;}
        }
        size_t alloc_off_b = offsets_bytes(alloc_rows_cap);
        size_t alloc_act_b = (size_t)alloc_rows_cap * sizeof(int);
        size_t alloc_ngb_b = (size_t)alloc_pairs_cap * sizeof(int);
        /* Do not push the retained pool over GIZMO_SUBSTEP_CSR_RETAIN_CAP_BYTES via headroom alone. */
        const size_t kept_b = hydro_substep_dev_csr_pool_bytes();
        const size_t grow_inc_b = (need_rows_alloc ? (alloc_off_b + alloc_act_b) : 0)
                                + (need_pairs_alloc ? alloc_ngb_b : 0);
        if(kept_b + grow_inc_b > GIZMO_SUBSTEP_CSR_RETAIN_CAP_BYTES) {
            alloc_rows_cap  = csr_rows;
            alloc_pairs_cap = (csr_pairs > 0) ? csr_pairs : 1;
            alloc_off_b = offsets_bytes(csr_rows);
            alloc_act_b = act_bytes;
            alloc_ngb_b = ngb_bytes;
        }
        if(!has_room_for_csr(alloc_rows_cap, alloc_pairs_cap, 0.5)) {
            /* Retry with exact non-overallocated size if headroom tipped over device room. */
            alloc_rows_cap  = csr_rows;
            alloc_pairs_cap = (csr_pairs > 0) ? csr_pairs : 1;
            alloc_off_b = offsets_bytes(csr_rows);
            alloc_act_b = act_bytes;
            alloc_ngb_b = ngb_bytes;
            if(!has_room_for_csr(alloc_rows_cap, alloc_pairs_cap, 0.5)) {return;}
        }
        /* Recompute exact byte sizes in case has_room_for_csr() trimmed an idle retained array. */
        need_rows_alloc  = need_csr_rows(csr_rows);
        need_pairs_alloc = (!g_substep_dev_neighbors || g_substep_dev_csr_pairs_cap < csr_pairs);
        if(!need_rows_alloc) {alloc_rows_cap = csr_rows; alloc_off_b = offsets_bytes(csr_rows); alloc_act_b = act_bytes;}
        if(!need_pairs_alloc) {alloc_pairs_cap = (csr_pairs > 0) ? csr_pairs : 1; alloc_ngb_b = ngb_bytes;}
        for(int attempt = 0; attempt < 2; attempt++) {
            const bool cur_need_rows  = need_csr_rows(csr_rows);
            const bool cur_need_pairs = (!g_substep_dev_neighbors || g_substep_dev_csr_pairs_cap < csr_pairs);
            if(cur_need_rows) {
                g_substep_dev_offsets = (int64_t *) gizmo_gpu_alloc_device(alloc_off_b, "tsub_dev_offsets");
                g_substep_dev_active  = (int *)     gizmo_gpu_alloc_device(alloc_act_b, "tsub_dev_active");
                g_substep_dev_offsets_have_starts = (pair_starts_host != nullptr);
                if(g_substep_dev_offsets && g_substep_dev_active) {g_substep_dev_csr_rows_cap = alloc_rows_cap;}
            }
            if(cur_need_pairs) {
                g_substep_dev_neighbors = (int *) gizmo_gpu_alloc_device(alloc_ngb_b, "tsub_dev_neighbors");
                if(g_substep_dev_neighbors) {g_substep_dev_csr_pairs_cap = alloc_pairs_cap;}
            }
            if(g_substep_dev_offsets && g_substep_dev_neighbors && g_substep_dev_active
               && g_substep_dev_csr_rows_cap >= csr_rows && g_substep_dev_csr_pairs_cap >= csr_pairs) {break;}
            hydro_substep_dev_csr_free_unfenced();
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
            bool have_idle_pool = (g_substep_dev_cells != nullptr);
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
            have_idle_pool = have_idle_pool || (g_substep_dev_geom_cells != nullptr)
                                            || (!g_substep_first_wakeup_live && hydro_substep_first_has_wakeup_dev_pool());
#endif
            if(attempt == 0 && have_idle_pool && hydro_substep_drop_idle_pool_checked("hydro_substep_csr_retry_trim_pool")) {
                alloc_rows_cap  = csr_rows;
                alloc_pairs_cap = (csr_pairs > 0) ? csr_pairs : 1;
                alloc_off_b = offsets_bytes(csr_rows);
                alloc_act_b = act_bytes;
                alloc_ngb_b = ngb_bytes;
                continue;
            }
#endif
            hydro_substep_dev_cache_release();
            return;
        }
    }
    {
        struct gizmo_gpu_copy_region csr_regions[4];
        int n_reg = 0;
        const bool reuse_neighbors = g_substep_uploaded_neighbors && g_substep_uploaded_neighbors == neighbors_host
                                  && g_substep_uploaded_pairs == csr_pairs;
        if(!reuse_neighbors || pair_starts_host) {
            csr_regions[n_reg++] = {g_substep_dev_offsets, offsets_host, off_bytes};
            csr_regions[n_reg++] = {g_substep_dev_active, active_host, act_bytes};
        }
        if(start_bytes > 0) {
            csr_regions[n_reg++] = {g_substep_dev_offsets + csr_rows + 1, pair_starts_host, start_bytes};
        }
        if(csr_pairs > 0 && !reuse_neighbors) {
            csr_regions[n_reg++] = {g_substep_dev_neighbors, neighbors_host, (size_t)csr_pairs * sizeof(int)};
        }
        if(!gizmo_gpu_copy_to_device_staged_batch(csr_regions, n_reg)) {
            hydro_substep_dev_cache_release();
            return;
        }
    }
    g_substep_uploaded_neighbors = nullptr;
    g_substep_dev_pair_starts = pair_starts_host ? g_substep_dev_offsets + csr_rows + 1 : nullptr;
    g_substep_dev_csr_rows   = csr_rows;
    g_substep_dev_csr_pairs  = csr_pairs;
    g_substep_dev_csr_active = 1;

#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    /* Stage 2 (rank-local, amortized O(n_gas_slots) gate): Compact HBM cell snapshot + pinned sparse-delta
     * staging + pinned output buffer. The initial pack only touches gas + ghosts (N_gas + num_ghosts),
     * not dark matter or stars, so gate against n_gas_slots instead of total NumPart-sized n_slots. */
    /* Gate full-slot dense compact allocation/packing on cumulative multi-round later work
     * (total_later_rows >= 0.5 * span, with n_rows_later >= 2048 so tiny-N steps never touch
     * device pools): a 30-substep step with 5-20% active gas cells does 1.5-6x N_gas row
     * evaluations and amortizes the one-time O(N_gas) dense pack many times over. */
    const int n_gas_slots_raw = N_gas + ((num_ghosts > 0) ? num_ghosts : 0);
    const int n_gas_slots = (n_gas_slots_raw > 0 && n_gas_slots_raw < n_slots) ? n_gas_slots_raw : n_slots;
    const bool cells_pool_ready = (g_substep_dev_cells != nullptr && g_substep_dev_cells_cap >= n_slots);
    /* Gate fresh O(n_slots) HBM allocation on the actual allocation span n_slots; once the pool
     * is already resident at >= n_slots, dense packing touches only gas+ghost slots (n_gas_slots). */
    const bool later_amortizes_alloc = (n_slots > 0 && n_rows_later >= 2048
                                        && total_later_rows * 2LL >= (long long)n_slots);
    const bool later_amortizes_pack  = (n_slots > 0 && n_rows_later >= 2048
                                        && total_later_rows * 2LL >= (long long)n_gas_slots);
    const bool want_later_compact = cells_pool_ready ? later_amortizes_pack : later_amortizes_alloc;
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    /* Classify sub-step 0 sparsity using distinct active rows (n_rows_all) when later
     * sub-steps do not independently amortize dense packing (!want_later_compact):
     * sparse steps only enter first-compact when both compact and geometry pools are
     * already retained (zero fresh O(n_slots) HBM allocation) and never fall through to
     * an O(N_gas) full pack. When want_later_compact is true, later sub-steps already
     * amortize dense packing so sub-step 0 packs both compact + geom once up front and
     * enables HBM kicks. */
    const bool geom_pool_ready = hydro_substep_first_geom_pool_ready(n_slots);
    const bool pool_ready_for_first = (cells_pool_ready && geom_pool_ready);
    const bool first_amortizes_alloc = hydro_substep_first_amortizes_alloc_rule(n_rows_all, n_slots);
    const bool first_amortizes_pack  = (n_slots > 0 && n_rows_all >= 2048
                                        && (long long)n_rows_all * 4LL >= (long long)n_gas_slots);
    const bool can_alloc_geom = geom_pool_ready || first_amortizes_alloc || want_later_compact;
    const bool first_amortizes_dense = pool_ready_for_first ? first_amortizes_pack : first_amortizes_alloc;
    const bool first_is_sparse = (!want_later_compact && !first_amortizes_dense);
    const int first_sparse_only = first_is_sparse ? 1 : 0;
    const bool want_first_compact = (n_slots > 0
                                     && n_rows_all > 0
                                     && !hydro_substep_use_host_omp(n_rows_all, n_pairs_all)
                                     && csr_rows >= n_rows_all && csr_pairs >= n_pairs_all
                                     && can_alloc_geom
                                     && (!first_is_sparse
                                         || (pool_ready_for_first && hydro_substep_first_sparse_eligible(n_rows_all, n_gas_slots))));
#else
    const bool want_first_compact = false;
    const int first_sparse_only = 0;
#endif
    if(!want_first_compact && !want_later_compact) {
        return;
    }
    const int out_rows = want_first_compact ? n_rows_all : n_rows_later;
    /* On sparse-only steps, bound ghost staging by touched pairs (capped at 16384) instead
     * of the full imported ghost pool; larger direct ghost batches chunk cleanly. */
    const int64_t gh_avail = (num_ghosts > 0) ? (int64_t)num_ghosts : 0;
    const int64_t later_pairs_lim = (n_pairs_later > 0) ? n_pairs_later : 0;
    const int64_t sparse_gh_lim = (gh_avail < later_pairs_lim) ? gh_avail : later_pairs_lim;
    const int gh_budget = first_sparse_only
        ? (int)((sparse_gh_lim < 16384) ? sparse_gh_lim : 16384)
        : (int)gh_avail;
    const int dyn_cap  = (n_rows_later > 0) ? (csr_rows + gh_budget) : 1;
    const size_t dyn_bytes   = (size_t)(dyn_cap > 0 ? dyn_cap : 1) * sizeof(struct transport_substep_cell_dyn);
    const size_t out_bytes   = (size_t)out_rows * sizeof(struct transport_substep_out);
    if(g_substep_dev_cells != nullptr && g_substep_dev_cells_cap < n_slots) {
        /* Free an undersized idle pool before the room check so we do not double-count it.
         * Already fenced at acquire entry; use unfenced free to avoid an unguarded fence throw. */
        gizmo_gpu_free_device_unfenced(g_substep_dev_cells);
        g_substep_dev_cells = nullptr;
        g_substep_dev_cells_cap = 0;
    }
    if(g_substep_dev_dyn != nullptr && g_substep_dev_dyn_alloc_cap < dyn_cap) {
        gizmo_gpu_free_device_unfenced(g_substep_dev_dyn);
        g_substep_dev_dyn = nullptr;
        g_substep_dev_dyn_alloc_cap = 0;
    }
    if(g_substep_dev_out != nullptr && g_substep_dev_out_alloc_cap < out_rows) {
        gizmo_gpu_free_device_unfenced(g_substep_dev_out);
        g_substep_dev_out = nullptr;
        g_substep_dev_out_alloc_cap = 0;
    }
    const bool reuse_cells   = (g_substep_dev_cells != nullptr && g_substep_dev_cells_cap >= n_slots);
    const bool reuse_dyn     = (g_substep_dev_dyn != nullptr && g_substep_dev_dyn_alloc_cap >= dyn_cap);
    const bool reuse_out     = (g_substep_dev_out != nullptr && g_substep_dev_out_alloc_cap >= out_rows);
    const size_t dyn_need_b  = reuse_dyn ? 0 : dyn_bytes;
    const size_t out_need_b  = reuse_out ? 0 : out_bytes;
    int cells_alloc_cap      = n_slots;
    if(!reuse_cells) {
        const int padded = (n_slots <= INT_MAX - (n_slots >> 4) - 256) ? (n_slots + (n_slots >> 4) + 256) : n_slots;
        const size_t padded_b = (size_t)padded * sizeof(struct transport_substep_cell_compact);
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        const size_t geom_reserve_b =
            (g_substep_dev_geom_cells != nullptr && g_substep_dev_geom_cap >= n_slots)
                ? ((size_t)g_substep_dev_geom_cap * sizeof(struct transport_substep_cell_geom))
                : (want_first_compact ? ((size_t)n_slots * sizeof(struct transport_substep_cell_geom)) : 0);
#else
        const size_t geom_reserve_b = 0;
#endif
        const size_t dyn_reserve_b = reuse_dyn
            ? ((size_t)g_substep_dev_dyn_alloc_cap * sizeof(struct transport_substep_cell_dyn)) : dyn_bytes;
        const size_t out_reserve_b = reuse_out
            ? ((size_t)g_substep_dev_out_alloc_cap * sizeof(struct transport_substep_out)) : out_bytes;
        if(padded_b + geom_reserve_b + dyn_reserve_b + out_reserve_b <= GIZMO_SUBSTEP_DEV_POOL_CAP_BYTES
           && gizmo_device_has_room(padded_b + dyn_need_b + out_need_b, 0.5)) {
            cells_alloc_cap = padded;
        }
    }
    const size_t cells_bytes = (size_t)cells_alloc_cap * sizeof(struct transport_substep_cell_compact);
    const size_t cells_need_b = reuse_cells ? 0 : cells_bytes;
    if(!gizmo_device_has_room(cells_need_b + dyn_need_b + out_need_b, 0.5)) {
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
        /* If an idle geometry pool is held from a prior step, try releasing it first before declining. */
        if(!want_first_compact && g_substep_dev_geom_cells != nullptr) {
            gizmo_gpu_free_device_unfenced(g_substep_dev_geom_cells);
            g_substep_dev_geom_cells = nullptr;
            g_substep_dev_geom_cap = 0;
        }
        if(!gizmo_device_has_room(cells_need_b + dyn_need_b + out_need_b, 0.5)) {
            hydro_substep_cells_release(false, /*free_dev_pool=*/true);
            return;
        }
#else
        hydro_substep_cells_release(false, /*free_dev_pool=*/true);
        return;
#endif
    }
    if(!reuse_cells) {
        g_substep_dev_cells = (struct transport_substep_cell_compact *) gizmo_gpu_alloc_device(cells_bytes, "tsub_dev_cells");
        if(g_substep_dev_cells) {
            g_substep_dev_cells_cap = cells_alloc_cap;
        } else if(cells_alloc_cap > n_slots) {
            const size_t exact_b = (size_t)n_slots * sizeof(struct transport_substep_cell_compact);
            g_substep_dev_cells = (struct transport_substep_cell_compact *) gizmo_gpu_alloc_device(exact_b, "tsub_dev_cells");
            if(g_substep_dev_cells) {g_substep_dev_cells_cap = n_slots;}
        }
    }
    if(!reuse_dyn) {
        g_substep_dev_dyn = (struct transport_substep_cell_dyn *) gizmo_gpu_alloc_device(dyn_bytes, "tsub_dev_dyn");
        if(g_substep_dev_dyn) {g_substep_dev_dyn_alloc_cap = dyn_cap;}
    }
    if(!reuse_out) {
        g_substep_dev_out = (struct transport_substep_out *) gizmo_gpu_alloc_device(out_bytes, "tsub_dev_out");
        if(g_substep_dev_out) {g_substep_dev_out_alloc_cap = out_rows;}
    }
    if(!g_substep_host_dyn || g_substep_host_dyn_cap < dyn_cap) {
        if(g_substep_host_dyn) {
            if(g_substep_host_dyn_pinned) {gizmo_gpu_free_pinned_host(g_substep_host_dyn);}
            else                          {free(g_substep_host_dyn);}
            g_substep_host_dyn = nullptr; g_substep_host_dyn_pinned = 0; g_substep_host_dyn_cap = 0;
        }
        g_substep_host_dyn = (struct transport_substep_cell_dyn *) gizmo_gpu_alloc_pinned_host(dyn_bytes, "tsub_host_dyn");
        if(g_substep_host_dyn) {g_substep_host_dyn_pinned = 1; g_substep_host_dyn_cap = dyn_cap;}
        else {
            g_substep_host_dyn = (struct transport_substep_cell_dyn *) malloc(dyn_bytes);
            if(g_substep_host_dyn) {g_substep_host_dyn_cap = dyn_cap;}
        }
    }
    if(!g_substep_host_out || g_substep_host_out_cap < out_rows) {
        if(g_substep_host_out) {
            if(g_substep_host_out_pinned) {gizmo_gpu_free_pinned_host(g_substep_host_out);}
            else                          {free(g_substep_host_out);}
            g_substep_host_out = nullptr; g_substep_host_out_pinned = 0; g_substep_host_out_cap = 0;
        }
        g_substep_host_out = (struct transport_substep_out *) gizmo_gpu_alloc_pinned_host(out_bytes, "tsub_host_out");
        if(g_substep_host_out) {g_substep_host_out_pinned = 1; g_substep_host_out_cap = out_rows;}
        else {
            g_substep_host_out = (struct transport_substep_out *) malloc(out_bytes);
            if(g_substep_host_out) {g_substep_host_out_cap = out_rows;}
        }
    }
    if(!g_substep_dev_cells || !g_substep_dev_dyn || !g_substep_dev_out || !g_substep_host_dyn || !g_substep_host_out) {
        hydro_substep_cells_release(false, /*free_dev_pool=*/true);
        return;
    }
    g_substep_dev_cells_slots  = n_slots;
    g_substep_dev_dyn_cap      = dyn_cap;
    g_substep_dev_out_rows     = out_rows;
    g_substep_dev_cells_packed = 0;
    g_substep_dirty_prefix_max = 0;
    g_substep_prepacked_act_rows = 0;
    g_substep_ghost_sync_all   = 0;
    g_substep_allow_later_full_pack = want_later_compact ? 1 : 0;
    g_substep_has_later_rows   = (n_rows_later > 0) ? 1 : 0;
    g_substep_dev_cells_active = 1;

#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    g_substep_first_sparse_only = first_sparse_only;
    if(want_first_compact) {
        if(g_substep_dev_geom_cells != nullptr && g_substep_dev_geom_cap < n_slots) {
            gizmo_gpu_free_device_unfenced(g_substep_dev_geom_cells);
            g_substep_dev_geom_cells = nullptr;
            g_substep_dev_geom_cap = 0;
        }
        const bool reuse_geom = (g_substep_dev_geom_cells != nullptr && g_substep_dev_geom_cap >= n_slots);
        int geom_alloc_cap = n_slots;
        if(!reuse_geom) {
            const int padded = (n_slots <= INT_MAX - (n_slots >> 4) - 256) ? (n_slots + (n_slots >> 4) + 256) : n_slots;
            const size_t cur_cells_b = (size_t)g_substep_dev_cells_cap * sizeof(struct transport_substep_cell_compact)
                                     + (size_t)g_substep_dev_dyn_alloc_cap * sizeof(struct transport_substep_cell_dyn)
                                     + (size_t)g_substep_dev_out_alloc_cap * sizeof(struct transport_substep_out);
            const size_t padded_b = (size_t)padded * sizeof(struct transport_substep_cell_geom);
            /* CSR, compact cells, dyn staging, outputs, and prior caches are already allocated and
             * reflected in current free HBM, so check only the incremental geometry allocation. */
            if(cur_cells_b + padded_b <= GIZMO_SUBSTEP_DEV_POOL_CAP_BYTES
               && gizmo_device_has_room(padded_b, 0.5)) {
                geom_alloc_cap = padded;
            }
        }
        const size_t geom_bytes = (size_t)geom_alloc_cap * sizeof(struct transport_substep_cell_geom);
        const size_t geom_need_b = reuse_geom ? 0 : geom_bytes;
        if(reuse_geom || gizmo_device_has_room(geom_need_b, 0.5)) {
            if(!reuse_geom) {
                g_substep_dev_geom_cells = (struct transport_substep_cell_geom *)
                    gizmo_gpu_alloc_device(geom_bytes, "tsub_dev_geom_cells");
                if(g_substep_dev_geom_cells) {
                    g_substep_dev_geom_cap = geom_alloc_cap;
                } else if(geom_alloc_cap > n_slots) {
                    const size_t exact_b = (size_t)n_slots * sizeof(struct transport_substep_cell_geom);
                    g_substep_dev_geom_cells = (struct transport_substep_cell_geom *)
                        gizmo_gpu_alloc_device(exact_b, "tsub_dev_geom_cells");
                    if(g_substep_dev_geom_cells) {g_substep_dev_geom_cap = n_slots;}
                }
            }
            if(g_substep_dev_geom_cells) {
                g_substep_first_geom_active = 1;
            }
        }
    }
    if(want_first_compact && first_sparse_only && !g_substep_first_geom_active) {
        hydro_substep_cells_release(false, /*free_dev_pool=*/true);
        return;
    }
#else
    (void)first_sparse_only;
#endif
#else
    (void)n_slots; (void)num_ghosts; (void)total_later_rows;
#endif
}

int hydro_substep_dev_cache_can_run_first_compact(int n_rows_now, int64_t n_pairs_now)
{
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    if(gizmo_gpu_default_space_is_host() == 0
       && g_substep_dev_csr_active && g_substep_dev_cells_active
       && g_substep_first_geom_active && !g_substep_dev_cells_packed
       && n_rows_now > 0 && n_rows_now <= g_substep_dev_csr_rows
       && n_pairs_now <= g_substep_dev_csr_pairs
       && n_rows_now <= g_substep_dev_out_rows) {
        return 1;
    }
#else
    (void)n_rows_now; (void)n_pairs_now;
#endif
    return 0;
}

#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
static void hydro_substep_scatter_first_chunk(const Kokkos::DefaultExecutionSpace &exec,
                                              struct transport_substep_cell_compact *cells,
                                              struct transport_substep_cell_geom *gcells,
                                              const int *d_slots,
                                              const struct transport_substep_cell_compact *d_full,
                                              const struct transport_substep_cell_geom *d_geom,
                                              int cnt, int max_slots)
{
    Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace> pol(exec, 0, cnt);
    Kokkos::parallel_for("hydro_substep_scatter_first", pol, KOKKOS_LAMBDA(int q) {
        const int s = d_slots[q];
        if(s >= 0 && s < max_slots) {
            cells[s]  = d_full[q];
            gcells[s] = d_geom[q];
        }
    });
}
#endif

int hydro_substep_dev_cache_pack_first(struct particle_data *P_host,
                                       struct gas_cell_data *CellP_host,
                                       int n_gas, int num_local, int num_ghosts,
                                       const int *active_host, int n_rows_all,
                                       const int64_t *offsets_host, const int *neighbors_host)
{
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    if(!g_substep_dev_cells_active || !g_substep_first_geom_active || g_substep_dev_cells_packed) {return 0;}
    if(n_gas > g_substep_dev_cells_slots || (num_local + num_ghosts) > g_substep_dev_cells_slots) {
        hydro_substep_cells_release();
        return 0;
    }
    g_substep_touch_active = 0;
    g_substep_touch_ht.clear();
    g_substep_touch_ht_mask = 0u;
    g_substep_touch_ht_probe = 0u;
    const int n_slots = g_substep_dev_cells_slots;
    const int n_gas_tot = n_gas + ((num_ghosts > 0) ? num_ghosts : 0);
    int any_inactive = 0;
    int used_sparse = 0;
    static_assert(TIMEBINS <= 64, "TimeBinActive bitmask requires TIMEBINS <= 64");
    uint64_t tb_active_mask = 0ULL;
    for(int b = 0; b < TIMEBINS; b++) {
        if(TimeBinActive[b]) {tb_active_mask |= (1ULL << b);}
    }
    const bool in_place_gpu = (gizmo_particle_storage_is_device_resident() != 0
                               && P_host == P && CellP_host == CellP);

    /* Sparse touched-slot fast path for medium steps (n_rows_all < n_gas_tot / 4):
     * Deduplicate unique slots in {active[0..n_rows_all)} U {neighbors[0..csr_pairs)} in
     * strictly O(n_rows_all + n_pairs_all) time and memory using a bounded lock-free open-addressing
     * hash set (<= 16 MiB, zero n_slots allocation or scan), collecting both touched_slots and
     * touched_ghosts (reused by later ghost delta syncs). */
    if(hydro_substep_first_sparse_eligible(n_rows_all, n_gas_tot)
       && active_host != nullptr && offsets_host != nullptr && neighbors_host != nullptr
       && n_slots > 0) {
        const int64_t n_pairs_all = offsets_host[n_rows_all];
        const uint64_t n_raw = (uint64_t)n_rows_all + (uint64_t)((n_pairs_all > 0) ? n_pairs_all : 0);
        const uint64_t max_u_lim = (uint64_t)(n_gas_tot / 2);
        const uint64_t target_u = (n_raw < max_u_lim) ? n_raw : max_u_lim;
        static constexpr uint32_t MAX_TOUCH_HT_SLOTS = (1u << 22); /* 4M ints = 16 MiB cap */
        uint32_t hash_cap = 64u;
        while(hash_cap < MAX_TOUCH_HT_SLOTS && (uint64_t)hash_cap < target_u * 2ULL) {
            hash_cap <<= 1;
        }
        const uint32_t hash_mask = hash_cap - 1u;
        const uint32_t probe_lim = (hash_cap < 256u) ? hash_cap : 256u;
        bool stamp_ok = true;
        try {
            g_substep_touch_ht.resize((size_t)hash_cap);
        } catch(const std::bad_alloc &) {
            std::vector<int>().swap(g_substep_touch_ht);
            stamp_ok = false;
        }
        if(stamp_ok) {
            int *ht = g_substep_touch_ht.data();
            const int init_thr = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)hash_cap);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(init_thr)
#endif
            for(uint32_t h = 0; h < hash_cap; h++) {ht[h] = -1;}
            const int stamp_thr = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_rows_all);
            int nthreads = 1;
#ifdef _OPENMP
            if(stamp_thr) {nthreads = omp_get_max_threads();}
#endif
            if(nthreads < 1) {nthreads = 1;}
            bool vec_ok = true;
            std::vector<std::vector<int>> tls_slots;
            std::vector<std::vector<int>> tls_ghosts;
            try {
                tls_slots.resize((size_t)nthreads);
                tls_ghosts.resize((size_t)nthreads);
            } catch(const std::bad_alloc &) {vec_ok = false;}
            if(vec_ok) {
                int any_oom = 0, ht_overflow = 0;
                const int ghost_hi = num_local + ((num_ghosts > 0) ? num_ghosts : 0);
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads) reduction(|:any_oom, ht_overflow) if(stamp_thr && nthreads > 1)
#endif
                {
                    int tid = 0, nt = 1;
#ifdef _OPENMP
                    tid = omp_get_thread_num(); nt = omp_get_num_threads();
#endif
                    const int slot_id = (tid < nthreads) ? tid : 0;
                    std::vector<int> &my_slots = tls_slots[(size_t)slot_id];
                    std::vector<int> &my_ghosts = tls_ghosts[(size_t)slot_id];
                    auto claim_slot = [&](int s) {
                        if(s < 0 || s >= n_slots) {return;}
                        if(s >= n_gas && (s < num_local || s >= ghost_hi)) {return;}
                        uint32_t idx = gizmo_hash_slot_u32(s) & hash_mask;
                        for(uint32_t probe = 0; probe < probe_lim; probe++) {
                            const int cur = (nt > 1) ? Kokkos::atomic_load(&ht[idx]) : ht[idx];
                            if(cur == s) {return;}
                            if(cur == -1) {
                                const int prev = (nt > 1)
                                    ? Kokkos::atomic_compare_exchange(&ht[idx], -1, s)
                                    : (ht[idx] = s, -1);
                                if(prev == -1) {
                                    my_slots.push_back(s);
                                    if(s >= num_local && s < ghost_hi) {my_ghosts.push_back(s);}
                                    return;
                                }
                                if(prev == s) {return;}
                            }
                            idx = (idx + 1u) & hash_mask;
                        }
                        ht_overflow = 1; /* probe limit reached -> fall back to sort+unique dedup */
                    };
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
                    for(int aa = 0; aa < n_rows_all; aa++) {
                        if(any_oom || ht_overflow) {continue;}
                        try {
                            claim_slot(active_host[aa]);
                            const int64_t q0 = offsets_host[aa], q1 = offsets_host[aa + 1];
                            for(int64_t q = q0; q < q1 && !ht_overflow; q++) {claim_slot(neighbors_host[q]);}
                        } catch(const std::bad_alloc &) {any_oom = 1;}
                    }
                }
                int n_touched = 0, n_touched_gh = 0, used_sort_dedup = 0;
                if(!any_oom && !ht_overflow) {
                    for(int t = 0; t < nthreads; t++) {
                        n_touched    += (int)tls_slots[(size_t)t].size();
                        n_touched_gh += (int)tls_ghosts[(size_t)t].size();
                    }
                } else if(!any_oom && ht_overflow) {
                    /* Already-claimed slots are all distinct, so their sum lower-bounds n_touched;
                     * only run the bounded sort+unique fallback when the CSR can still be sparse. */
                    int64_t n_claimed = 0;
                    for(int t = 0; t < nthreads; t++) {n_claimed += (int64_t)tls_slots[(size_t)t].size();}
                    static constexpr uint64_t MAX_SORT_RAW = 16ULL * 1024ULL * 1024ULL;
                    std::vector<std::vector<int>>().swap(tls_slots);
                    std::vector<std::vector<int>>().swap(tls_ghosts);
                    std::vector<int>().swap(g_substep_touch_ht);
                    if(n_claimed < (int64_t)(n_gas_tot / 2) && n_raw <= MAX_SORT_RAW) {
                        try {
                            std::vector<int> all_raw;
                            all_raw.reserve((size_t)n_raw);
                            auto push_valid = [&](int s) {
                                if(s >= 0 && s < n_slots && (s < n_gas || (s >= num_local && s < ghost_hi))) {
                                    all_raw.push_back(s);
                                }
                            };
                            for(int aa = 0; aa < n_rows_all; aa++) {
                                push_valid(active_host[aa]);
                                const int64_t q0 = offsets_host[aa], q1 = offsets_host[aa + 1];
                                for(int64_t q = q0; q < q1; q++) {push_valid(neighbors_host[q]);}
                            }
                            std::sort(all_raw.begin(), all_raw.end());
                            all_raw.erase(std::unique(all_raw.begin(), all_raw.end()), all_raw.end());
                            n_touched = (int)all_raw.size();
                            if(n_touched > 0 && n_touched < n_gas_tot / 2) {
                                g_substep_touched_slots.swap(all_raw);
                                g_substep_touched_ghosts.clear();
                                for(int s : g_substep_touched_slots) {
                                    if(s >= num_local && s < ghost_hi) {g_substep_touched_ghosts.push_back(s);}
                                }
                                n_touched_gh = (int)g_substep_touched_ghosts.size();
                                used_sort_dedup = 1;
                            }
                        } catch(const std::bad_alloc &) {any_oom = 1;}
                    }
                }
                void *pin_slots[2] = {NULL, NULL};
                size_t pin_slot_bytes = 0;
                const size_t full_sz = sizeof(struct transport_substep_cell_compact);
                const size_t geom_sz = sizeof(struct transport_substep_cell_geom);
                const size_t trip_sz = sizeof(int) + full_sz + geom_sz;
                const bool have_staged_sparse = (gizmo_gpu_copy_staging_get_slots(&pin_slots[0], &pin_slots[1], &pin_slot_bytes)
                    && pin_slot_bytes >= trip_sz + 192);
                if(!any_oom && n_touched > 0 && n_touched < n_gas_tot / 2
                   && (in_place_gpu || have_staged_sparse)) {
                    bool slots_ok = true;
                    if(!used_sort_dedup) {
                        try {
                            g_substep_touched_slots.resize((size_t)n_touched);
                            g_substep_touched_ghosts.resize((size_t)n_touched_gh);
                        } catch(const std::bad_alloc &) {slots_ok = false;}
                        if(slots_ok) {
                            int *tbuf = g_substep_touched_slots.data();
                            int *tgh  = g_substep_touched_ghosts.data();
                            int pos = 0, gpos = 0;
                            for(int t = 0; t < nthreads; t++) {
                                if(!tls_slots[(size_t)t].empty()) {
                                    memcpy(tbuf + pos, tls_slots[(size_t)t].data(), tls_slots[(size_t)t].size() * sizeof(int));
                                    pos += (int)tls_slots[(size_t)t].size();
                                }
                                if(!tls_ghosts[(size_t)t].empty()) {
                                    memcpy(tgh + gpos, tls_ghosts[(size_t)t].data(), tls_ghosts[(size_t)t].size() * sizeof(int));
                                    gpos += (int)tls_ghosts[(size_t)t].size();
                                }
                            }
                        }
                    }
                    if(slots_ok && in_place_gpu) {
                        /* Zero host-IF round-trip: upload only the int slot list (4 B/slot) and pack
                         * directly from HBM-resident P/CellP into g_substep_dev_cells + geom_cells. */
                        const size_t tslot_b = (size_t)n_touched * sizeof(int);
                        if(gizmo_device_has_room(tslot_b, 0.5)) {
                            int *d_tslots = (int *) gizmo_gpu_alloc_device(tslot_b, "tsub_pack_sp_idx");
                            if(d_tslots) {
                                Kokkos::DefaultExecutionSpace exec;
                                int sp_err = 0;
                                int sp_inact = 0;
                                if(!gizmo_gpu_copy_to_device_staged(d_tslots, g_substep_touched_slots.data(), tslot_b)) {
                                    sp_err = 1;
                                } else {
                                    try {
                                        GIZMO_GPU_ENSURE_ALL_FRESH();
                                        struct particle_data *P_d = P_host;
                                        const struct gas_cell_data *CellP_d = CellP_host;
                                        struct transport_substep_cell_compact *cells = g_substep_dev_cells;
                                        struct transport_substep_cell_geom *gcells = g_substep_dev_geom_cells;
                                        const int *d_idx = d_tslots;
                                        const int max_s = n_slots;
                                        const uint64_t tb_mask = tb_active_mask;
                                        Kokkos::parallel_reduce("hydro_substep_pack_first_sp_inplace",
                                            Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec, 0, n_touched),
                                            KOKKOS_LAMBDA(const int q, int &l_inact) {
                                                const int s = d_idx[q];
                                                if(s < 0 || s >= max_s) {return;}
                                                pack_substep_cell_full(cells[s], s, P_d, CellP_d);
                                                pack_substep_cell_geom(gcells[s], s, P_d, CellP_d);
                                                if(P_d[s].Type == 0 && P_d[s].Mass > 0) {
                                                    const int tb = (int)P_d[s].TimeBin;
                                                    if(tb < 0 || tb >= TIMEBINS || !(((tb_mask >> tb) & 1ULL) != 0ULL)) {
                                                        l_inact |= 1;
                                                    }
                                                }
                                            }, Kokkos::BOr<int>(sp_inact));
                                        if(gizmo_gpu_check_last_error("hydro_substep_pack_first_sp_inplace", n_touched, 0)) {
                                            sp_err = 1;
                                        }
                                    } catch(const std::exception &) {
                                        sp_err = 1;
                                    }
                                }
                                if(sp_err) {
                                    try { exec.fence(g_substep_release_recover_lbl); }
                                    catch(const std::exception &e) {
                                        char fmsg[256];
                                        snprintf(fmsg, sizeof(fmsg), "hydro_substep_dev_cache_pack_first: sparse in-place recovery fence failed: %s", e.what());
                                        gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
                                    } catch(...) {
                                        gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_pack_first: sparse in-place recovery fence failed",
                                                                       __FILE__, __LINE__, __FUNCTION__);
                                    }
                                    gizmo_gpu_free_device_unfenced(d_tslots);
                                    gizmo_request_controlled_stop(90009001, "hydro_substep_dev_cache_pack_first: sparse in-place pack failed",
                                                                  __FILE__, __LINE__, __FUNCTION__);
                                    hydro_substep_first_geom_release(false, true, /*free_dev_geom=*/true);
                                    hydro_substep_cells_release(true, /*free_dev_pool=*/true);
                                    return 0;
                                }
                                gizmo_gpu_free_device_unfenced(d_tslots);
                                any_inactive |= sp_inact;
                                if(!used_sort_dedup) {
                                    g_substep_touch_ht_mask = hash_mask;
                                    g_substep_touch_ht_probe = probe_lim;
                                } else {
                                    g_substep_touch_ht.clear();
                                    g_substep_touch_ht_mask = 0u;
                                    g_substep_touch_ht_probe = 0u;
                                }
                                g_substep_touch_active = 1;
                                used_sparse = 1;
                            }
                        }
                    }
                    if(slots_ok && !used_sparse && have_staged_sparse) {
                        int *tslots = g_substep_touched_slots.data();

                        size_t chunk_cap_bytes = (pin_slot_bytes > 192) ? (pin_slot_bytes - 192) : 0;
                        if(chunk_cap_bytes > 8ULL * 1024ULL * 1024ULL) {chunk_cap_bytes = 8ULL * 1024ULL * 1024ULL;}
                        int chunk_max = (int)(chunk_cap_bytes / trip_sz);
                        if(chunk_max > n_touched) {chunk_max = n_touched;}
                        if(chunk_max > 0) {
                            const size_t d_slot_b = ((size_t)chunk_max * sizeof(int) + 63u) & ~(size_t)63u;
                            const size_t d_full_b = ((size_t)chunk_max * full_sz + 63u) & ~(size_t)63u;
                            const size_t d_geom_b = ((size_t)chunk_max * geom_sz + 63u) & ~(size_t)63u;
                            const size_t d_one_b  = d_slot_b + d_full_b + d_geom_b;
                            if(gizmo_device_has_room(2 * d_one_b, 0.5)) {
                                char *d_chunk[2] = {nullptr, nullptr};
                                d_chunk[0] = (char *) gizmo_gpu_alloc_device(d_one_b, "tsub_pack_sp_0");
                                d_chunk[1] = (char *) gizmo_gpu_alloc_device(d_one_b, "tsub_pack_sp_1");
                                if(d_chunk[0] && d_chunk[1]) {
                                    Kokkos::DefaultExecutionSpace exec;
                                    GizmoGpuEvent ev[2];
                                    const int have_ev = (ev[0].create() == 0 && ev[1].create() == 0) ? 1 : 0;
                                    if(!have_ev) {ev[0].destroy(); ev[1].destroy();}
                                    int slot = 0, in_flight[2] = {0, 0}, ev_ok[2] = {0, 0}, sync_err = 0;
                                    for(int off = 0; off < n_touched && !sync_err; off += chunk_max) {
                                        const int cnt = (n_touched - off < chunk_max) ? (n_touched - off) : chunk_max;
                                        if(in_flight[slot]) {
                                            if(ev_ok[slot]) {
                                                if(ev[slot].synchronize() != 0) {sync_err = 1; break;}
                                            } else {
                                                try { exec.fence("tsub_pack_sp_chunk"); }
                                                catch(const std::exception &) { sync_err = 1; break; }
                                            }
                                            in_flight[slot] = 0; ev_ok[slot] = 0;
                                        }
                                        char *hb = (char *) pin_slots[slot];
                                        const size_t h_slot_b = ((size_t)cnt * sizeof(int) + 63u) & ~(size_t)63u;
                                        const size_t h_full_b = ((size_t)cnt * full_sz + 63u) & ~(size_t)63u;
                                        int *h_slots = (int *) hb;
                                        struct transport_substep_cell_compact *h_full = (struct transport_substep_cell_compact *)(hb + h_slot_b);
                                        struct transport_substep_cell_geom *h_geom = (struct transport_substep_cell_geom *)(hb + h_slot_b + h_full_b);
                                        int chunk_inact = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:chunk_inact) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, cnt))
#endif
                                        for(int q = 0; q < cnt; q++) {
                                            const int idx = tslots[off + q];
                                            h_slots[q] = idx;
                                            pack_substep_cell_full(h_full[q], idx, P_host, CellP_host);
                                            pack_substep_cell_geom(h_geom[q], idx, P_host, CellP_host);
                                            if(P_host[idx].Type == 0 && P_host[idx].Mass > 0 && !TimeBinActive[P_host[idx].TimeBin]) {
                                                chunk_inact |= 1;
                                            }
                                        }
                                        any_inactive |= chunk_inact;

                                        int *d_slots = (int *) d_chunk[slot];
                                        struct transport_substep_cell_compact *d_full = (struct transport_substep_cell_compact *)(d_chunk[slot] + d_slot_b);
                                        struct transport_substep_cell_geom *d_geom = (struct transport_substep_cell_geom *)(d_chunk[slot] + d_slot_b + d_full_b);
                                        try {
                                            Kokkos::deep_copy(exec,
                                                Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_slots, (size_t)cnt),
                                                Kokkos::View<const int*, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_slots, (size_t)cnt));
                                            Kokkos::deep_copy(exec,
                                                Kokkos::View<struct transport_substep_cell_compact*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_full, (size_t)cnt),
                                                Kokkos::View<const struct transport_substep_cell_compact*, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_full, (size_t)cnt));
                                            Kokkos::deep_copy(exec,
                                                Kokkos::View<struct transport_substep_cell_geom*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_geom, (size_t)cnt),
                                                Kokkos::View<const struct transport_substep_cell_geom*, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_geom, (size_t)cnt));
                                            hydro_substep_scatter_first_chunk(exec, g_substep_dev_cells, g_substep_dev_geom_cells,
                                                                              d_slots, d_full, d_geom, cnt, n_slots);
                                        } catch(const std::exception &) {
                                            sync_err = 1;
                                            break;
                                        }
                                        /* Record reuse event AFTER scatter so neither pin_slots nor d_chunk is overwritten in flight. */
                                        ev_ok[slot] = (have_ev && ev[slot].record(exec) == 0) ? 1 : 0;
                                        if(!ev_ok[slot]) {
                                            try { exec.fence("tsub_pack_sp_rec_fb"); }
                                            catch(const std::exception &) { sync_err = 1; break; }
                                        }
                                        in_flight[slot] = ev_ok[slot];
                                        slot ^= 1;
                                    }
                                    if(have_ev) {
                                        for(int s = 0; s < 2; s++) {
                                            if(!sync_err && in_flight[s] && ev_ok[s] && ev[s].synchronize() != 0) {sync_err = 1;}
                                        }
                                        ev[0].destroy(); ev[1].destroy();
                                    } else if(!sync_err && (in_flight[0] || in_flight[1])) {
                                        try { exec.fence("tsub_pack_sp_done"); }
                                        catch(const std::exception &) { sync_err = 1; }
                                    }
                                    if(sync_err) {
                                        try { exec.fence(g_substep_release_recover_lbl); }
                                        catch(const std::exception &e) {
                                            char fmsg[256];
                                            snprintf(fmsg, sizeof(fmsg), "hydro_substep_dev_cache_pack_first: sparse H2D recovery fence failed: %s", e.what());
                                            gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
                                        } catch(...) {
                                            gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_pack_first: sparse H2D recovery fence failed",
                                                                           __FILE__, __LINE__, __FUNCTION__);
                                        }
                                        gizmo_gpu_free_device_unfenced(d_chunk[1]);
                                        gizmo_gpu_free_device_unfenced(d_chunk[0]);
                                        gizmo_request_controlled_stop(90009001, "hydro_substep_dev_cache_pack_first: sparse H2D transfer failed",
                                                                      __FILE__, __LINE__, __FUNCTION__);
                                        hydro_substep_cells_release(true, /*free_dev_pool=*/true);
                                        return 0;
                                    }
                                    gizmo_gpu_free_device_unfenced(d_chunk[1]);
                                    gizmo_gpu_free_device_unfenced(d_chunk[0]);
                                    if(!used_sort_dedup) {
                                        g_substep_touch_ht_mask = hash_mask;
                                        g_substep_touch_ht_probe = probe_lim;
                                    } else {
                                        g_substep_touch_ht.clear();
                                        g_substep_touch_ht_mask = 0u;
                                        g_substep_touch_ht_probe = 0u;
                                    }
                                    g_substep_touch_active = 1;
                                    used_sparse = 1;
                                } else {
                                    if(d_chunk[1]) {gizmo_gpu_free_device_unfenced(d_chunk[1]);}
                                    if(d_chunk[0]) {gizmo_gpu_free_device_unfenced(d_chunk[0]);}
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if(!used_sparse && g_substep_first_sparse_only) {
        /* Sparse-only admission declined dense O(N_gas) fallback: release active first-pass state
         * while retaining the geometry HBM pool (free_dev_geom=false) so subsequent sparse steps
         * stay eligible; hydro_substep_cells_release still enforces the combined pool cap. */
        hydro_substep_first_geom_release(/*keep_row_wakeup=*/false, /*already_fenced=*/false, /*free_dev_geom=*/false);
        if(!g_substep_allow_later_full_pack) {hydro_substep_cells_release();}
        return 0;
    }
    const int need_cap = (n_gas > num_ghosts) ? n_gas : num_ghosts;
    if(!used_sparse && need_cap > 0 && in_place_gpu) {
        /* In-HBM GPU dense pack: zero host-IF reads, zero pinned staging, zero H2D copies. */
        const int n_gas_k = (n_gas > 0) ? n_gas : 0;
        const int n_gh_k  = (num_ghosts > 0) ? num_ghosts : 0;
        const int n_total_pack = n_gas_k + n_gh_k;
        if(n_total_pack > 0) {
            Kokkos::DefaultExecutionSpace exec;
            int dense_err = 0;
            int dense_inact = 0;
            try {
                GIZMO_GPU_ENSURE_ALL_FRESH();
                struct particle_data *P_d = P_host;
                const struct gas_cell_data *CellP_d = CellP_host;
                struct transport_substep_cell_compact *cells = g_substep_dev_cells;
                struct transport_substep_cell_geom *gcells = g_substep_dev_geom_cells;
                const int num_local_k = num_local;
                const uint64_t tb_mask = tb_active_mask;
                Kokkos::parallel_reduce("hydro_substep_pack_first_dense_inplace",
                    Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec, 0, n_total_pack),
                    KOKKOS_LAMBDA(const int q, int &l_inact) {
                        const int idx = (q < n_gas_k) ? q : (num_local_k + (q - n_gas_k));
                        pack_substep_cell_full(cells[idx], idx, P_d, CellP_d);
                        pack_substep_cell_geom(gcells[idx], idx, P_d, CellP_d);
                        if(P_d[idx].Type == 0 && P_d[idx].Mass > 0) {
                            const int tb = (int)P_d[idx].TimeBin;
                            if(tb < 0 || tb >= TIMEBINS || !(((tb_mask >> tb) & 1ULL) != 0ULL)) {
                                l_inact |= 1;
                            }
                        }
                    }, Kokkos::BOr<int>(dense_inact));
                if(gizmo_gpu_check_last_error("hydro_substep_pack_first_dense_inplace", n_total_pack, 0)) {
                    dense_err = 1;
                }
            } catch(const std::exception &) {
                dense_err = 1;
            }
            if(dense_err) {
                try { exec.fence(g_substep_release_recover_lbl); }
                catch(const std::exception &e) {
                    char fmsg[256];
                    snprintf(fmsg, sizeof(fmsg), "hydro_substep_dev_cache_pack_first: dense in-place recovery fence failed: %s", e.what());
                    gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
                } catch(...) {
                    gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_pack_first: dense in-place recovery fence failed",
                                                   __FILE__, __LINE__, __FUNCTION__);
                }
                gizmo_request_controlled_stop(90009001, "hydro_substep_dev_cache_pack_first: dense in-place pack failed",
                                              __FILE__, __LINE__, __FUNCTION__);
                hydro_substep_first_geom_release(false, true, /*free_dev_geom=*/true);
                hydro_substep_cells_release(true, /*free_dev_pool=*/true);
                return 0;
            }
            any_inactive |= dense_inact;
        }
    } else if(!used_sparse && need_cap > 0) {
        void *pin_slots[2] = {NULL, NULL};
        size_t pin_slot_bytes = 0;
        const size_t full_sz = sizeof(struct transport_substep_cell_compact);
        const size_t geom_sz = sizeof(struct transport_substep_cell_geom);
        const size_t pair_sz = full_sz + geom_sz;
        const int can_stream = gizmo_gpu_copy_staging_get_slots(&pin_slots[0], &pin_slots[1], &pin_slot_bytes)
                            && pin_slot_bytes >= pair_sz + 128;
        if(can_stream) {
            const int chunk_max = (int)((pin_slot_bytes - 128) / pair_sz);
            Kokkos::DefaultExecutionSpace exec;
            GizmoGpuEvent ev[2];
            const int have_ev = (ev[0].create() == 0 && ev[1].create() == 0) ? 1 : 0;
            if(!have_ev) {ev[0].destroy(); ev[1].destroy();}
            int slot = 0, in_flight[2] = {0, 0}, ev_ok[2] = {0, 0}, sync_err = 0;
            auto stream_range = [&](int src_base, int dst_base, int total_n) {
                for(int off = 0; off < total_n && !sync_err; off += chunk_max) {
                    const int cnt = (total_n - off < chunk_max) ? (total_n - off) : chunk_max;
                    if(in_flight[slot]) {
                        if(ev_ok[slot]) {
                            if(ev[slot].synchronize() != 0) {sync_err = 1; break;}
                        } else {
                            try { exec.fence("tsub_pack_first_chunk"); }
                            catch(const std::exception &) { sync_err = 1; break; }
                        }
                        in_flight[slot] = 0; ev_ok[slot] = 0;
                    }
                    char *base_p = (char *) pin_slots[slot];
                    struct transport_substep_cell_compact *h_full = (struct transport_substep_cell_compact *) base_p;
                    const size_t geom_off = ((size_t)cnt * full_sz + 63u) & ~(size_t)63u;
                    struct transport_substep_cell_geom *h_geom = (struct transport_substep_cell_geom *)(base_p + geom_off);
                    int chunk_inact = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:chunk_inact) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, cnt))
#endif
                    for(int q = 0; q < cnt; q++) {
                        const int idx = src_base + off + q;
                        pack_substep_cell_full(h_full[q], idx, P_host, CellP_host);
                        pack_substep_cell_geom(h_geom[q], idx, P_host, CellP_host);
                        if(P_host[idx].Type == 0 && P_host[idx].Mass > 0 && !TimeBinActive[P_host[idx].TimeBin]) {
                            chunk_inact |= 1;
                        }
                    }
                    any_inactive |= chunk_inact;
                    try {
                        Kokkos::deep_copy(exec,
                            Kokkos::View<struct transport_substep_cell_compact*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(g_substep_dev_cells + dst_base + off, (size_t)cnt),
                            Kokkos::View<const struct transport_substep_cell_compact*, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_full, (size_t)cnt));
                        Kokkos::deep_copy(exec,
                            Kokkos::View<struct transport_substep_cell_geom*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(g_substep_dev_geom_cells + dst_base + off, (size_t)cnt),
                            Kokkos::View<const struct transport_substep_cell_geom*, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_geom, (size_t)cnt));
                    } catch(const std::exception &) {
                        sync_err = 1;
                        break;
                    }
                    ev_ok[slot] = (have_ev && ev[slot].record(exec) == 0) ? 1 : 0;
                    if(!ev_ok[slot]) {
                        try { exec.fence("tsub_pack_first_rec_fb"); }
                        catch(const std::exception &) { sync_err = 1; break; }
                    }
                    in_flight[slot] = ev_ok[slot];
                    slot ^= 1;
                }
            };
            if(n_gas > 0)      {stream_range(0, 0, n_gas);}
            if(num_ghosts > 0 && !sync_err) {stream_range(num_local, num_local, num_ghosts);}
            if(have_ev) {
                for(int s = 0; s < 2; s++) {
                    if(!sync_err && in_flight[s] && ev_ok[s] && ev[s].synchronize() != 0) {sync_err = 1;}
                }
                ev[0].destroy(); ev[1].destroy();
            } else if(!sync_err && (in_flight[0] || in_flight[1])) {
                try { exec.fence("tsub_pack_first_done"); }
                catch(const std::exception &) { sync_err = 1; }
            }
            if(sync_err) {
                try { exec.fence(g_substep_release_recover_lbl); }
                catch(const std::exception &e) {
                    char fmsg[256];
                    snprintf(fmsg, sizeof(fmsg), "hydro_substep_dev_cache_pack_first: streamed H2D recovery fence failed: %s", e.what());
                    gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
                } catch(...) {
                    gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_pack_first: streamed H2D recovery fence failed",
                                                   __FILE__, __LINE__, __FUNCTION__);
                }
                gizmo_request_controlled_stop(90009001, "hydro_substep_dev_cache_pack_first: streamed H2D transfer failed",
                                              __FILE__, __LINE__, __FUNCTION__);
                hydro_substep_first_geom_release(false, true, /*free_dev_geom=*/true);
                hydro_substep_cells_release(true, /*free_dev_pool=*/true);
                return 0;
            }
        } else {
            if(!g_substep_host_full || g_substep_host_full_cap < need_cap) {
                free(g_substep_host_full);
                g_substep_host_full = (struct transport_substep_cell_compact *) malloc((size_t)need_cap * full_sz);
                g_substep_host_full_cap = g_substep_host_full ? need_cap : 0;
            }
            if(!g_substep_host_geom || g_substep_host_geom_cap < need_cap) {
                free(g_substep_host_geom);
                g_substep_host_geom = (struct transport_substep_cell_geom *) malloc((size_t)need_cap * geom_sz);
                g_substep_host_geom_cap = g_substep_host_geom ? need_cap : 0;
            }
            if(!g_substep_host_full || !g_substep_host_geom) {
                hydro_substep_first_geom_release();
                return 0;
            }
            if(n_gas > 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:any_inactive) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_gas))
#endif
                for(int i = 0; i < n_gas; i++) {
                    pack_substep_cell_full(g_substep_host_full[i], i, P_host, CellP_host);
                    pack_substep_cell_geom(g_substep_host_geom[i], i, P_host, CellP_host);
                    if(P_host[i].Type == 0 && P_host[i].Mass > 0 && !TimeBinActive[P_host[i].TimeBin]) {
                        any_inactive |= 1;
                    }
                }
                if(!gizmo_gpu_copy_to_device_staged(g_substep_dev_cells, g_substep_host_full,
                                                    (size_t)n_gas * full_sz)
                   || !gizmo_gpu_copy_to_device_staged(g_substep_dev_geom_cells, g_substep_host_geom,
                                                       (size_t)n_gas * geom_sz)) {
                    hydro_substep_first_geom_release(false, false, /*free_dev_geom=*/true);
                    hydro_substep_cells_release(false, /*free_dev_pool=*/true);
                    return 0;
                }
            }
            if(num_ghosts > 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:any_inactive) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, num_ghosts))
#endif
                for(int g = 0; g < num_ghosts; g++) {
                    const int idx = num_local + g;
                    pack_substep_cell_full(g_substep_host_full[g], idx, P_host, CellP_host);
                    pack_substep_cell_geom(g_substep_host_geom[g], idx, P_host, CellP_host);
                    if(P_host[idx].Type == 0 && P_host[idx].Mass > 0 && !TimeBinActive[P_host[idx].TimeBin]) {
                        any_inactive |= 1;
                    }
                }
                if(!gizmo_gpu_copy_to_device_staged(g_substep_dev_cells + num_local, g_substep_host_full,
                                                    (size_t)num_ghosts * full_sz)
                   || !gizmo_gpu_copy_to_device_staged(g_substep_dev_geom_cells + num_local, g_substep_host_geom,
                                                       (size_t)num_ghosts * geom_sz)) {
                    hydro_substep_first_geom_release(false, false, /*free_dev_geom=*/true);
                    hydro_substep_cells_release(false, /*free_dev_pool=*/true);
                    return 0;
                }
            }
        }
    }
    /* Pre-stage persistent wakeup marker buffers BEFORE committing to compact sub-step 0 dispatch,
     * so any allocation failure cleanly declines compact dispatch and falls back to the standard
     * evaluator without leaving flux outputs unwritten. */
    if(any_inactive && g_substep_dev_csr_rows > 0) {
        if(!g_substep_first_tb_active) {
            g_substep_first_tb_active = (int *) gizmo_gpu_alloc_device((size_t)TIMEBINS * sizeof(int), "tsub_first_tb");
        }
        if(!g_substep_first_any_wakeup) {
            g_substep_first_any_wakeup = (int *) gizmo_gpu_alloc_device(sizeof(int), "tsub_first_any_wk");
        }
        if(!g_substep_first_row_wakeup || g_substep_first_row_wakeup_cap < g_substep_dev_csr_rows) {
            if(g_substep_first_row_wakeup) {
                gizmo_gpu_free_device_unfenced(g_substep_first_row_wakeup);
                g_substep_first_row_wakeup = nullptr;
                g_substep_first_row_wakeup_cap = 0;
            }
            g_substep_first_row_wakeup = (unsigned char *) gizmo_gpu_alloc_device((size_t)g_substep_dev_csr_rows * sizeof(unsigned char), "tsub_first_row_wk");
            if(g_substep_first_row_wakeup) {g_substep_first_row_wakeup_cap = g_substep_dev_csr_rows;}
        }
        if(!g_substep_first_host_tb) {
            g_substep_first_host_tb = (int *) gizmo_gpu_alloc_pinned_host((size_t)TIMEBINS * sizeof(int), "tsub_first_htb");
            if(g_substep_first_host_tb) {g_substep_first_host_tb_pinned = 1;}
            else {
                g_substep_first_host_tb = (int *) malloc((size_t)TIMEBINS * sizeof(int));
                g_substep_first_host_tb_pinned = 0;
            }
        }
        if(!g_substep_first_host_any_wakeup) {
            g_substep_first_host_any_wakeup = (int *) gizmo_gpu_alloc_pinned_host(sizeof(int), "tsub_first_hany");
            if(g_substep_first_host_any_wakeup) {g_substep_first_host_any_wakeup_pinned = 1;}
            else {
                g_substep_first_host_any_wakeup = (int *) malloc(sizeof(int));
                g_substep_first_host_any_wakeup_pinned = 0;
            }
        }
        if(!g_substep_first_tb_active || !g_substep_first_row_wakeup || !g_substep_first_any_wakeup
           || !g_substep_first_host_tb || !g_substep_first_host_any_wakeup) {
            hydro_substep_first_geom_release(false, false, /*free_dev_geom=*/true, /*free_wakeup=*/true);
            if(!g_substep_allow_later_full_pack) {hydro_substep_cells_release();}
            return 0;
        }
        g_substep_first_wakeup_live = 1;
    } else {
        g_substep_first_wakeup_live = 0;
    }
    g_substep_dev_cells_packed = 1;
    g_substep_dirty_prefix_max = 0;
    g_substep_prepacked_act_rows = 0;
    g_substep_ghost_sync_all = 0;
    g_substep_ghost_direct_synced = 0;
    g_substep_host_ghosts_stale = 0;
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    g_substep_direct_dirty_slots.clear();
    g_substep_direct_dirty_class_mask = 0u;
#endif
    g_substep_first_any_inactive_local = any_inactive;
    return 1;
#else
    (void)P_host; (void)CellP_host; (void)n_gas; (void)num_local; (void)num_ghosts;
    (void)active_host; (void)n_rows_all; (void)offsets_host; (void)neighbors_host;
    return 0;
#endif
}

void hydro_substep_dev_cache_set_direct_ghost_recv(int enabled)
{
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    g_substep_direct_ghost_recv_en = (enabled && g_substep_direct_gh_labels_ready) ? 1 : 0;
#else
    g_substep_direct_ghost_recv_en = enabled ? 1 : 0;
#endif
    if(!g_substep_direct_ghost_recv_en) {g_substep_ghost_direct_synced = 0;}
#else
    (void)enabled;
#endif
}

int hydro_substep_dev_cache_flush_ghosts_to_host(struct gas_cell_data *CellP_host, int num_local, int num_ghosts)
{
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    g_substep_ghost_direct_synced = 0;
    if(!g_substep_host_ghosts_stale) {return 1;}
    if(num_ghosts <= 0) {
        g_substep_host_ghosts_stale = 0;
        g_substep_direct_dirty_slots.clear();
        g_substep_direct_dirty_class_mask = 0u;
        return 1;
    }
    if(!CellP_host || !g_substep_dev_cells_active || !g_substep_dev_cells_packed || !g_substep_dev_cells
       || !g_substep_dev_dyn || !g_substep_host_dyn || g_substep_dev_dyn_cap <= 0
       || num_local < 0 || (num_local + num_ghosts) > g_substep_dev_cells_slots) {
        gizmo_request_controlled_stop(7718, "hydro_substep_dev_cache_flush_ghosts_to_host: stale ghosts cannot be flushed without valid device cell cache",
                                      __FILE__, __LINE__, __FUNCTION__);
        hydro_substep_cells_release();
        return 0;
    }
    /* Compacts slots in place without moving buckets; every exit path below calls clear() or release() before any insert/rehash. */
    const int ghost_hi = num_local + num_ghosts;
    size_t write_pos = 0;
    for(size_t i = 0; i < g_substep_direct_dirty_slots.slots.size(); i++) {
        const int s = g_substep_direct_dirty_slots.slots[i];
        if(s >= num_local && s < ghost_hi) {g_substep_direct_dirty_slots.slots[write_pos++] = s;}
    }
    if(write_pos == 0) {
        g_substep_direct_dirty_slots.clear();
        g_substep_direct_dirty_class_mask = 0u;
        g_substep_host_ghosts_stale = 0;
        return 1;
    }
    Kokkos::DefaultExecutionSpace exec;
    auto fail_flush = [&](const char *msg) -> int {
        try { exec.fence(g_substep_flush_gh_err_lbl); }
        catch(const std::exception &e) {
            char fmsg[256];
            snprintf(fmsg, sizeof(fmsg), "%s (recovery fence failed: %s)", msg, e.what());
            gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_flush_ghosts_to_host: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        g_substep_host_dyn_inflight = 0;
        gizmo_request_controlled_stop(90009001, msg, __FILE__, __LINE__, __FUNCTION__);
        hydro_substep_cells_release(/*already_fenced=*/true);
        return 0;
    };
    if(g_substep_host_dyn_inflight) {
        try { exec.fence(g_substep_flush_gh_reuse_lbl); }
        catch(...) {
            return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: staging reuse fence failed");
        }
        g_substep_host_dyn_inflight = 0;
    }
    g_substep_prepacked_act_rows = 0; /* staging below reuses host_dyn; sync_cells repacks from CellP */
    struct transport_substep_ghost_wire_dyn *h_gh = (struct transport_substep_ghost_wire_dyn *)g_substep_host_dyn;
    struct transport_substep_ghost_wire_dyn *d_gh = (struct transport_substep_ghost_wire_dyn *)g_substep_dev_dyn;
    const struct transport_substep_cell_compact *cells = g_substep_dev_cells;
    const int max_slots = g_substep_dev_cells_slots;
    const size_t chunk_cap = (size_t)g_substep_dev_dyn_cap;
    const int *dirty = g_substep_direct_dirty_slots.slots.data();
    const bool flush_in_place_gpu = (gizmo_particle_storage_is_device_resident() != 0
                                     && CellP_host == CellP);
    if(flush_in_place_gpu) {
        const size_t idx_chunk_cap = ((size_t)g_substep_dev_dyn_cap * sizeof(struct transport_substep_cell_dyn)) / sizeof(int);
        int *h_idx = (int *)g_substep_host_dyn;
        int *d_idx = (int *)g_substep_dev_dyn;
        struct gas_cell_data *CellP_d = CellP_host;
        for(size_t off = 0; off < write_pos; off += idx_chunk_cap) {
            const int cnt = (int)((write_pos - off < idx_chunk_cap) ? (write_pos - off) : idx_chunk_cap);
            if(off > 0) {
                try { exec.fence(g_substep_flush_gh_reuse_lbl); }
                catch(...) { return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: in-place reuse fence failed"); }
            }
            memcpy(h_idx, dirty + off, (size_t)cnt * sizeof(int));
            if(g_substep_host_dyn_pinned) {
                try {
                    Kokkos::deep_copy(exec,
                        Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_idx, (size_t)cnt),
                        Kokkos::View<const int *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_idx, (size_t)cnt));
                } catch(const std::exception &) {
                    return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: in-place slot H2D failed");
                }
            } else {
                if(!gizmo_gpu_copy_to_device_staged(d_idx, h_idx, (size_t)cnt * sizeof(int))) {
                    return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: in-place staged slot H2D failed");
                }
            }
            try {
                const int *s_arr = d_idx;
                Kokkos::parallel_for("hydro_substep_flush_ghosts_inplace",
                    Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec, 0, cnt),
                    KOKKOS_LAMBDA(const int q) {
                        const int s = s_arr[q];
                        if(s < num_local || s >= ghost_hi || s >= max_slots) {return;}
                        const struct transport_substep_cell_compact &src = cells[s];
                        struct gas_cell_data &dst = CellP_d[s];
                        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                            dst.Rad_E_gamma_Pred[kf] = (MyFloat)src.Rad_E_gamma_Pred[kf];
                            dst.Rad_Flux_Pred[kf]    = Vec3<MyFloat>{(MyFloat)src.Rad_Flux_Pred[kf][0],
                                                                     (MyFloat)src.Rad_Flux_Pred[kf][1],
                                                                     (MyFloat)src.Rad_Flux_Pred[kf][2]};
                        }
                        dst.Rad_Kappa[RT_FREQ_BIN_INFRARED] = (MyFloat)src.Rad_Kappa[RT_FREQ_BIN_INFRARED];
                        dst.Radiation_Temperature           = (MyFloat)src.Radiation_Temperature;
                    });
            } catch(const std::exception &) {
                return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: in-place flush kernel failed");
            }
        }
        try { exec.fence(g_substep_flush_gh_dl_lbl); }
        catch(...) { return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: in-place completion fence failed"); }
        if(gizmo_gpu_check_last_error("hydro_substep_flush_ghosts_inplace", (int)write_pos, 0)) {
            return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: in-place kernel error");
        }
    } else {
    for(size_t off = 0; off < write_pos; off += chunk_cap) {
        const int cnt = (int)((write_pos - off < chunk_cap) ? (write_pos - off) : chunk_cap);
        for(int q = 0; q < cnt; q++) {h_gh[q].slot = dirty[off + (size_t)q];}
        if(g_substep_host_dyn_pinned) {
            try {
                Kokkos::View<struct transport_substep_ghost_wire_dyn *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> d_v(d_gh, (size_t)cnt);
                Kokkos::View<const struct transport_substep_ghost_wire_dyn *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_v(h_gh, (size_t)cnt);
                Kokkos::deep_copy(exec, d_v, h_v);
            } catch(const std::exception &) {
                return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: slot H2D failed");
            }
        } else {
            if(!gizmo_gpu_copy_to_device_staged(d_gh, h_gh, (size_t)cnt * sizeof(struct transport_substep_ghost_wire_dyn))) {
                return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: staged slot H2D failed");
            }
        }
        try {
            struct transport_substep_ghost_wire_dyn *gh = d_gh;
            Kokkos::parallel_for("hydro_substep_gather_ghost_wire", cnt, KOKKOS_LAMBDA(int q) {
                const int s = gh[q].slot;
                if(s < 0 || s >= max_slots) {return;}
                const struct transport_substep_cell_compact &src = cells[s];
                struct transport_substep_ghost_wire_dyn &dst = gh[q];
                for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                    dst.Rad_E_gamma_Pred[kf] = (MyFloat)src.Rad_E_gamma_Pred[kf];
                    dst.Rad_Flux_Pred[kf]    = Vec3<MyFloat>{(MyFloat)src.Rad_Flux_Pred[kf][0],
                                                             (MyFloat)src.Rad_Flux_Pred[kf][1],
                                                             (MyFloat)src.Rad_Flux_Pred[kf][2]};
                }
                dst.Rad_Kappa_IR          = (MyFloat)src.Rad_Kappa[RT_FREQ_BIN_INFRARED];
                dst.Radiation_Temperature = (MyFloat)src.Radiation_Temperature;
            });
        } catch(const std::exception &) {
            return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: gather kernel launch failed");
        }
        if(g_substep_host_dyn_pinned) {
            try {
                Kokkos::View<struct transport_substep_ghost_wire_dyn *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_v(h_gh, (size_t)cnt);
                Kokkos::View<const struct transport_substep_ghost_wire_dyn *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> d_v(d_gh, (size_t)cnt);
                Kokkos::deep_copy(exec, h_v, d_v);
                exec.fence(g_substep_flush_gh_dl_lbl);
            } catch(...) {
                return fail_flush("hydro_substep_dev_cache_flush_ghosts_to_host: pinned D2H failed");
            }
        } else {
            if(!gizmo_gpu_copy_from_device_staged(h_gh, d_gh, (size_t)cnt * sizeof(struct transport_substep_ghost_wire_dyn))) {
                hydro_substep_cells_release(/*already_fenced=*/true);
                return 0;
            }
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, cnt))
#endif
        for(int q = 0; q < cnt; q++) {
            const int s = h_gh[q].slot;
            if(s < num_local || s >= ghost_hi) {continue;}
            struct gas_cell_data &dst = CellP_host[s];
            const struct transport_substep_ghost_wire_dyn &src = h_gh[q];
            for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                dst.Rad_E_gamma_Pred[kf] = src.Rad_E_gamma_Pred[kf];
                dst.Rad_Flux_Pred[kf]    = src.Rad_Flux_Pred[kf];
            }
            dst.Rad_Kappa[RT_FREQ_BIN_INFRARED] = src.Rad_Kappa_IR;
            dst.Radiation_Temperature           = src.Radiation_Temperature;
        }
    }
    }
    g_substep_direct_dirty_slots.clear();
    g_substep_direct_dirty_class_mask = 0u;
    g_substep_host_ghosts_stale = 0;
    return 1;
#else
    (void)CellP_host; (void)num_local; (void)num_ghosts;
    return 1;
#endif
}

int hydro_substep_dev_cache_unpack_ghosts_direct(const int *slots, const char *buf, int n, size_t rb)
{
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    if(!g_substep_direct_ghost_recv_en || !g_substep_dev_cells_active || !g_substep_dev_cells_packed
       || !g_substep_has_later_rows || g_substep_ghost_sync_all || g_substep_prepacked_act_rows > 0
       || !g_substep_dev_dyn || !g_substep_host_dyn) {
        return 0;
    }
    if(rb != TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE_BYTES) {
        gizmo_request_controlled_stop(7718, "hydro_substep_dev_cache_unpack_ghosts_direct: wire record size mismatch",
                                      __FILE__, __LINE__, __FUNCTION__);
        g_substep_ghost_direct_synced = 1;
        return 1;
    }
    if(n < 0 || g_substep_dev_dyn_cap <= 0) {
        g_substep_ghost_direct_synced = 0;
        g_substep_ghost_sync_all = 1;
        return 0;
    }
    if(n == 0) {
        g_substep_ghost_direct_synced = 1;
        return 1;
    }
    if(!slots || !buf) {
        g_substep_ghost_direct_synced = 0;
        g_substep_ghost_sync_all = 1;
        return 0;
    }
    const int max_slots = g_substep_dev_cells_slots;
    const bool filter_touched = (g_substep_touch_active != 0);
    std::vector<int> touched_k;
    if(filter_touched) {
        if(g_substep_touched_ghosts.empty()) {
            /* No CSR-touched ghosts on this rank: unpack all incoming ghosts directly on host. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n))
#endif
            for(int k = 0; k < n; k++) {
                const int s = slots[k];
                if(s < 0 || s >= max_slots) {continue;}
                const char *p = buf + (size_t)k * TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE_BYTES;
                transport_substep_direct_ghost_unpack_wire(p, CellP[s].Rad_E_gamma_Pred,
                                                           &CellP[s].Rad_Kappa[RT_FREQ_BIN_INFRARED],
                                                           &CellP[s].Radiation_Temperature,
                                                           CellP[s].Rad_Flux_Pred);
            }
            g_substep_ghost_direct_synced = 1;
            return 1;
        }
        const size_t cap_hint = ((size_t)n < g_substep_touched_ghosts.size())
            ? (size_t)n : g_substep_touched_ghosts.size();
        try {
            touched_k.reserve(cap_hint);
        } catch(const std::bad_alloc &) {
            g_substep_ghost_direct_synced = 0;
            g_substep_ghost_sync_all = 1;
            return 0;
        }
        const bool use_ht = (!g_substep_touch_ht.empty() && g_substep_touch_ht_probe > 0u);
        const int *tht = g_substep_touch_ht.data();
        const uint32_t tmask = g_substep_touch_ht_mask;
        const uint32_t tprobe = g_substep_touch_ht_probe;
        const int *tg_beg = g_substep_touched_ghosts.data();
        const int *tg_end = tg_beg + g_substep_touched_ghosts.size();
        /* Classify and unpack non-CSR-touched ghosts in bounded stack chunks (zero O(n)
         * heap allocation): each incoming record is looked up ONCE in O(1), non-touched
         * ghosts unpack directly on host, and touched indices append to touched_k. */
        static constexpr int GH_CLASSIFY_CHUNK = 16384;
        unsigned char chunk_touched[GH_CLASSIFY_CHUNK];
        for(int base = 0; base < n; ) {
            const int cnt = ((n - base) < GH_CLASSIFY_CHUNK) ? (n - base) : GH_CLASSIFY_CHUNK;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, cnt))
#endif
            for(int c = 0; c < cnt; c++) {
                const int k = base + c;
                const int s = slots[k];
                if(s < 0 || s >= max_slots) {chunk_touched[c] = 0; continue;}
                bool hit = false;
                if(use_ht) {
                    uint32_t idx = gizmo_hash_slot_u32(s) & tmask;
                    for(uint32_t p = 0; p < tprobe; p++) {
                        const int cur = tht[idx];
                        if(cur == s) {hit = true; break;}
                        if(cur == -1) {break;}
                        idx = (idx + 1u) & tmask;
                    }
                } else if(tg_beg < tg_end) {
                    hit = std::binary_search(tg_beg, tg_end, s);
                }
                if(hit) {
                    chunk_touched[c] = 1;
                } else {
                    chunk_touched[c] = 0;
                    const char *p = buf + (size_t)k * TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE_BYTES;
                    transport_substep_direct_ghost_unpack_wire(p, CellP[s].Rad_E_gamma_Pred,
                                                               &CellP[s].Rad_Kappa[RT_FREQ_BIN_INFRARED],
                                                               &CellP[s].Radiation_Temperature,
                                                               CellP[s].Rad_Flux_Pred);
                }
            }
            for(int c = 0; c < cnt; c++) {
                if(chunk_touched[c]) {
                    try { touched_k.push_back(base + c); }
                    catch(const std::bad_alloc &) {
                        g_substep_ghost_direct_synced = 0;
                        g_substep_ghost_sync_all = 1;
                        return 0;
                    }
                }
            }
            base += cnt;
        }
        if(touched_k.empty()) {
            g_substep_ghost_direct_synced = 1;
            return 1;
        }
    }
    const int n_dev = filter_touched ? (int)touched_k.size() : n;
    if(n_dev > 0) {
        try { g_substep_direct_dirty_slots.reserve_for((size_t)n_dev); }
        catch(const std::bad_alloc &) {
            g_substep_ghost_direct_synced = 0;
            g_substep_ghost_sync_all = 1;
            return 0;
        }
    }
    Kokkos::DefaultExecutionSpace exec;
    auto fail_direct_recv = [&](const char *msg) -> int {
        try { exec.fence(g_substep_direct_gh_err_lbl); }
        catch(const std::exception &e) {
            char fmsg[256];
            snprintf(fmsg, sizeof(fmsg), "%s (recovery fence failed: %s)", msg, e.what());
            gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_unpack_ghosts_direct: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        g_substep_host_dyn_inflight = 0;
        gizmo_request_controlled_stop(90009001, msg, __FILE__, __LINE__, __FUNCTION__);
        g_substep_ghost_direct_synced = 1;
        return 1; /* handled via controlled stop; never throw across MPI P2P boundary */
    };
    struct transport_substep_ghost_wire_dyn *h_gh = (struct transport_substep_ghost_wire_dyn *)g_substep_host_dyn;
    struct transport_substep_ghost_wire_dyn *d_gh = (struct transport_substep_ghost_wire_dyn *)g_substep_dev_dyn;
    const int chunk_cap = g_substep_dev_dyn_cap;
    const int *tk_ptr = filter_touched ? touched_k.data() : nullptr;
    for(int off = 0; off < n_dev; ) {
        const int cnt = (n_dev - off < chunk_cap) ? (n_dev - off) : chunk_cap;
        if(g_substep_host_dyn_inflight || off > 0) {
            try { exec.fence(g_substep_direct_gh_reuse_lbl); }
            catch(...) {
                return fail_direct_recv("hydro_substep_dev_cache_unpack_ghosts_direct: staging reuse fence failed");
            }
            g_substep_host_dyn_inflight = 0;
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, cnt))
#endif
        for(int k = 0; k < cnt; k++) {
            const int src_k = tk_ptr ? tk_ptr[off + k] : (off + k);
            const int s = slots[src_k];
            h_gh[k].slot = (s >= 0 && s < max_slots) ? s : -1;
            if(h_gh[k].slot < 0) {continue;}
            const char *p = buf + (size_t)src_k * TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE_BYTES;
            transport_substep_direct_ghost_unpack_wire(p, h_gh[k].Rad_E_gamma_Pred, &h_gh[k].Rad_Kappa_IR,
                                                       &h_gh[k].Radiation_Temperature, h_gh[k].Rad_Flux_Pred);
        }
        if(g_substep_host_dyn_pinned) {
            try {
                Kokkos::View<struct transport_substep_ghost_wire_dyn *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> d_v(d_gh, (size_t)cnt);
                Kokkos::View<const struct transport_substep_ghost_wire_dyn *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_v(h_gh, (size_t)cnt);
                Kokkos::deep_copy(exec, d_v, h_v);
                g_substep_host_dyn_inflight = 1;
            } catch(const std::exception &) {
                return fail_direct_recv("hydro_substep_dev_cache_unpack_ghosts_direct: pinned H2D failed");
            }
        } else {
            if(!gizmo_gpu_copy_to_device_staged(d_gh, h_gh, (size_t)cnt * sizeof(struct transport_substep_ghost_wire_dyn))) {
                return fail_direct_recv("hydro_substep_dev_cache_unpack_ghosts_direct: staged H2D failed");
            }
            g_substep_host_dyn_inflight = 0;
        }
        try {
            struct transport_substep_cell_compact *cells = g_substep_dev_cells;
            const struct transport_substep_ghost_wire_dyn *gh = d_gh;
            Kokkos::parallel_for("hydro_substep_scatter_ghost_wire", cnt, KOKKOS_LAMBDA(int q) {
                const int s = gh[q].slot;
                if(s < 0 || s >= max_slots) {return;}
                struct transport_substep_cell_compact &dst = cells[s];
                const struct transport_substep_ghost_wire_dyn &src = gh[q];
                for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                    dst.Rad_E_gamma_Pred[kf] = src.Rad_E_gamma_Pred[kf];
                    dst.Rad_Flux_Pred[kf]    = src.Rad_Flux_Pred[kf];
                }
                dst.Rad_Kappa[RT_FREQ_BIN_INFRARED] = src.Rad_Kappa_IR;
                dst.Radiation_Temperature           = src.Radiation_Temperature;
            });
        } catch(const std::exception &) {
            return fail_direct_recv("hydro_substep_dev_cache_unpack_ghosts_direct: scatter kernel launch failed");
        }
        off += cnt;
    }
    for(int m = 0; m < n_dev; m++) {
        const int src_k = tk_ptr ? tk_ptr[m] : m;
        const int s = slots[src_k];
        if(s >= 0 && s < max_slots) {g_substep_direct_dirty_slots.insert_unchecked(s);}
    }
    g_substep_ghost_direct_synced = 1;
    g_substep_host_ghosts_stale   = 1;
    return 1;
#else
    (void)slots; (void)buf; (void)n; (void)rb;
    return 0;
#endif
}

int hydro_substep_dev_cache_can_pack_ghosts_device_pre_kick(void)
{
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    return (g_substep_direct_gh_labels_ready && g_substep_dev_cells_active && g_substep_dev_cells_packed
            && g_substep_dev_cells != nullptr && g_substep_has_later_rows
            && g_substep_prepacked_act_rows == 0) ? 1 : 0;
#else
    return 0;
#endif
}

int hydro_substep_dev_cache_can_pack_ghosts_device(void)
{
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    return (hydro_substep_dev_cache_can_pack_ghosts_device_pre_kick()
            && transport_substep_kick_hbm_is_active()) ? 1 : 0;
#else
    return 0;
#endif
}

int hydro_substep_dev_cache_pack_ghosts_device_enqueue(const Kokkos::DefaultExecutionSpace &exec,
                                                       const int *d_slots, char *d_buf, int n, size_t rb)
{
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    if(!hydro_substep_dev_cache_can_pack_ghosts_device()) {return 0;}
    if(rb != TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE_BYTES) {return 0;}
    if(n == 0) {return 1;}
    if(!d_slots || !d_buf || n < 0) {return 0;}
    const struct transport_substep_cell_compact *cells = g_substep_dev_cells;
    const int max_slots = g_substep_dev_cells_slots;
    struct transport_substep_direct_ghost_wire_rec *d_wire =
        (struct transport_substep_direct_ghost_wire_rec *)d_buf;
    try {
        Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace> policy(exec, 0, n);
        Kokkos::parallel_for(g_substep_pack_gh_dev_lbl, policy, KOKKOS_LAMBDA(int k) {
            const int s = d_slots[k];
            struct transport_substep_direct_ghost_wire_rec &dst = d_wire[k];
            if(s < 0 || s >= max_slots) {
                for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                    dst.Rad_E_gamma_Pred[kf] = (MyFloat)0.0;
                    dst.Rad_Flux_Pred[kf]    = Vec3<MyFloat>{(MyFloat)0.0, (MyFloat)0.0, (MyFloat)0.0};
                }
                dst.Rad_Kappa_IR          = (MyFloat)0.0;
                dst.Radiation_Temperature = (MyFloat)0.0;
                return;
            }
            const struct transport_substep_cell_compact &src = cells[s];
            for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                dst.Rad_E_gamma_Pred[kf] = (MyFloat)src.Rad_E_gamma_Pred[kf];
                dst.Rad_Flux_Pred[kf]    = Vec3<MyFloat>{(MyFloat)src.Rad_Flux_Pred[kf][0],
                                                         (MyFloat)src.Rad_Flux_Pred[kf][1],
                                                         (MyFloat)src.Rad_Flux_Pred[kf][2]};
            }
            dst.Rad_Kappa_IR          = (MyFloat)src.Rad_Kappa[RT_FREQ_BIN_INFRARED];
            dst.Radiation_Temperature = (MyFloat)src.Radiation_Temperature;
        });
    } catch(...) {
        return -1;
    }
    return 1;
#else
    (void)exec; (void)d_slots; (void)d_buf; (void)n; (void)rb;
    return 0;
#endif
}

int hydro_substep_dev_cache_pack_ghosts_device(const int *d_slots, char *d_buf, int n, size_t rb)
{
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    if(!hydro_substep_dev_cache_can_pack_ghosts_device()) {return 0;}
    /* Probe or call for a non-matching record layout declines cleanly to host-staged packing. */
    if(rb != TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE_BYTES) {return 0;}
    if(n == 0) {return 1;} /* probe: ready */
    if(!d_slots || !d_buf || n < 0) {return 0;}
    Kokkos::DefaultExecutionSpace exec;
    try {
        const int enq_rc = hydro_substep_dev_cache_pack_ghosts_device_enqueue(exec, d_slots, d_buf, n, rb);
        if(enq_rc <= 0) {
            if(enq_rc == 0) {return 0;}
            throw std::runtime_error("pack_ghosts_device_enqueue failed");
        }
        /* Piggyback the 8-byte kick warn-flag D2H behind the same single fence required before GPU-aware MPI_Isend. */
        transport_substep_kick_hbm_copy_warn_async();
        exec.fence(g_substep_pack_gh_dev_fence_lbl);
    } catch(...) {
        try { exec.fence(g_substep_direct_gh_err_lbl); }
        catch(const std::exception &e) {
            char fmsg[256];
            snprintf(fmsg, sizeof(fmsg), "hydro_substep_dev_cache_pack_ghosts_device: recovery fence failed: %s", e.what());
            gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
        } catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_pack_ghosts_device: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        hydro_substep_dev_cache_note_stream_fenced();
        gizmo_request_controlled_stop(90009001, "hydro_substep_dev_cache_pack_ghosts_device: device pack or fence failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    if(hydro_substep_dev_cache_note_stream_fenced() != 0) {
        return -1;
    }
    if(transport_substep_kick_hbm_check_warn_fenced() == 0) {
        return -1;
    }
    return 1;
#else
    (void)d_slots; (void)d_buf; (void)n; (void)rb;
    return 0;
#endif
}

int hydro_substep_dev_cache_unpack_ghosts_device(const int *d_slots, const char *d_buf, int n,
                                                 size_t rb, const int *h_slots, int class_id)
{
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    if(n == -2) {
        /* Drain any prior async device unpack reading d_recv_buf before MPI_Irecv overwrites it. */
        if(g_substep_dev_recv_inflight) {
            Kokkos::DefaultExecutionSpace exec;
            try {
                exec.fence(g_substep_drain_gh_dev_lbl);
            } catch(...) {
                try { exec.fence(g_substep_direct_gh_err_lbl); }
                catch(...) {
                    gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_unpack_ghosts_device: drain recovery fence failed",
                                                   __FILE__, __LINE__, __FUNCTION__);
                }
                gizmo_request_controlled_stop(90009001, "hydro_substep_dev_cache_unpack_ghosts_device: drain fence failed",
                                              __FILE__, __LINE__, __FUNCTION__);
            }
            hydro_substep_dev_cache_note_stream_fenced();
        }
        return 1;
    }
    if(!g_substep_direct_ghost_recv_en || !g_substep_direct_gh_labels_ready
       || !g_substep_dev_cells_active || !g_substep_dev_cells_packed
       || !g_substep_dev_cells || !g_substep_has_later_rows
       || g_substep_ghost_sync_all || g_substep_prepacked_act_rows > 0) {
        return 0;
    }
    if(rb != TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE_BYTES) {
        if(n == 0) {return 0;}
        gizmo_request_controlled_stop(7718, "hydro_substep_dev_cache_unpack_ghosts_device: wire record size mismatch",
                                      __FILE__, __LINE__, __FUNCTION__);
        g_substep_ghost_direct_synced = 1;
        return 1;
    }
    if(n == 0) {return 1;} /* probe: ready */
    if(!d_slots || !d_buf || !h_slots || n < 0) {
        g_substep_ghost_direct_synced = 0;
        g_substep_ghost_sync_all = 1;
        return 0;
    }
    const int max_slots = g_substep_dev_cells_slots;
    const bool need_dirty_reg = (class_id < 0 || class_id >= 16)
                             || ((g_substep_direct_dirty_class_mask & (uint16_t)(1u << class_id)) == 0u);
    if(need_dirty_reg) {
        try { g_substep_direct_dirty_slots.reserve_for((size_t)n); }
        catch(const std::bad_alloc &) {
            g_substep_ghost_direct_synced = 0;
            g_substep_ghost_sync_all = 1;
            return 0;
        }
    }
    Kokkos::DefaultExecutionSpace exec;
    struct transport_substep_cell_compact *cells = g_substep_dev_cells;
    const struct transport_substep_direct_ghost_wire_rec *d_wire =
        (const struct transport_substep_direct_ghost_wire_rec *)d_buf;
    try {
        Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace> policy(exec, 0, n);
        Kokkos::parallel_for(g_substep_unpack_gh_dev_lbl, policy, KOKKOS_LAMBDA(int k) {
            const int s = d_slots[k];
            if(s < 0 || s >= max_slots) {return;}
            struct transport_substep_cell_compact &dst = cells[s];
            const struct transport_substep_direct_ghost_wire_rec &src = d_wire[k];
            for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                dst.Rad_E_gamma_Pred[kf] = src.Rad_E_gamma_Pred[kf];
                dst.Rad_Flux_Pred[kf]    = src.Rad_Flux_Pred[kf];
            }
            dst.Rad_Kappa[RT_FREQ_BIN_INFRARED] = src.Rad_Kappa_IR;
            dst.Radiation_Temperature           = src.Radiation_Temperature;
        });
    } catch(...) {
        try { exec.fence(g_substep_direct_gh_err_lbl); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_unpack_ghosts_device: scatter recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        hydro_substep_dev_cache_note_stream_fenced();
        gizmo_request_controlled_stop(90009001, "hydro_substep_dev_cache_unpack_ghosts_device: scatter kernel launch failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        g_substep_ghost_direct_synced = 1;
        return 1;
    }
    if(need_dirty_reg) {
        for(int k = 0; k < n; k++) {
            const int s = h_slots[k];
            if(s >= 0 && s < max_slots) {g_substep_direct_dirty_slots.insert_unchecked(s);}
        }
        if(class_id >= 0 && class_id < 16) {
            g_substep_direct_dirty_class_mask |= (uint16_t)(1u << class_id);
        }
    }
    g_substep_dev_recv_inflight   = 1;
    g_substep_ghost_direct_synced = 1;
    g_substep_host_ghosts_stale   = 1;
    return 1;
#else
    (void)d_slots; (void)d_buf; (void)n; (void)rb; (void)h_slots; (void)class_id;
    return 0;
#endif
}

void hydro_substep_dev_cache_sync_cells(struct particle_data *P_host,
                                        struct gas_cell_data *CellP_host,
                                        int n_gas, int num_local, int num_ghosts,
                                        const int *active_indices,
                                        int n_rows_grad_dirty, int n_rows_now,
                                        int filter_active,
                                        const int *slot_stride, int slot_stride_len,
                                        int filter_s_a, int filter_s_b)
{
#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    if(!g_substep_dev_cells_active || g_substep_dev_cells_slots <= 0) {return;}
    if(n_gas > g_substep_dev_cells_slots || (num_local + num_ghosts) > g_substep_dev_cells_slots) {
        hydro_substep_cells_release();
        return;
    }
    const bool in_place_gpu = (gizmo_particle_storage_is_device_resident() != 0
                               && P_host == P && CellP_host == CellP);
    if(!g_substep_dev_cells_packed) {
        if(!g_substep_allow_later_full_pack) {
            hydro_substep_cells_release();
            return;
        }
        if(n_rows_now <= 0) {return;} /* defer initial full pack until this rank actually runs a later substep */
        /* Pack and upload ONLY [0, n_gas) and [num_local, num_local + num_ghosts) via a retained host
         * staging buffer of size max(n_gas, num_ghosts) — skipping the [n_gas, num_local) DM/star hole
         * and eliminating per-step 400 MB malloc/memset/munmap page-fault storms. */
        const int need_cap = (n_gas > num_ghosts) ? n_gas : num_ghosts;
        if(need_cap > 0 && in_place_gpu) {
            const int n_gas_k = (n_gas > 0) ? n_gas : 0;
            const int n_gh_k  = (num_ghosts > 0) ? num_ghosts : 0;
            const int n_total_pack = n_gas_k + n_gh_k;
            if(n_total_pack > 0) {
                Kokkos::DefaultExecutionSpace exec;
                int sync_full_err = 0;
                try {
                    GIZMO_GPU_ENSURE_ALL_FRESH();
                    struct particle_data *P_d = P_host;
                    const struct gas_cell_data *CellP_d = CellP_host;
                    struct transport_substep_cell_compact *cells = g_substep_dev_cells;
                    const int num_local_k = num_local;
                    Kokkos::parallel_for("hydro_substep_sync_full_inplace",
                        Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec, 0, n_total_pack),
                        KOKKOS_LAMBDA(const int q) {
                            const int idx = (q < n_gas_k) ? q : (num_local_k + (q - n_gas_k));
                            pack_substep_cell_full(cells[idx], idx, P_d, CellP_d);
                        });
                    if(gizmo_gpu_check_last_error("hydro_substep_sync_full_inplace", n_total_pack, 0)) {
                        sync_full_err = 1;
                    }
                } catch(const std::exception &) {
                    sync_full_err = 1;
                }
                if(sync_full_err) {
                    try { exec.fence(g_substep_release_recover_lbl); }
                    catch(const std::exception &e) {
                        char fmsg[256];
                        snprintf(fmsg, sizeof(fmsg), "hydro_substep_dev_cache_sync_cells: in-place full pack recovery fence failed: %s", e.what());
                        gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
                    } catch(...) {
                        gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_sync_cells: in-place full pack recovery fence failed",
                                                       __FILE__, __LINE__, __FUNCTION__);
                    }
                    gizmo_request_controlled_stop(90009001, "hydro_substep_dev_cache_sync_cells: in-place full pack failed",
                                                  __FILE__, __LINE__, __FUNCTION__);
                    hydro_substep_cells_release(true, /*free_dev_pool=*/true);
                    return;
                }
            }
        } else if(need_cap > 0) {
            void *pin_slots[2] = {NULL, NULL};
            size_t pin_slot_bytes = 0;
            const size_t full_sz = sizeof(struct transport_substep_cell_compact);
            const int can_stream = gizmo_gpu_copy_staging_get_slots(&pin_slots[0], &pin_slots[1], &pin_slot_bytes)
                                && pin_slot_bytes >= full_sz + 64;
            if(can_stream) {
                const int chunk_max = (int)(pin_slot_bytes / full_sz);
                Kokkos::DefaultExecutionSpace exec;
                GizmoGpuEvent ev[2];
                const int have_ev = (ev[0].create() == 0 && ev[1].create() == 0) ? 1 : 0;
                if(!have_ev) {ev[0].destroy(); ev[1].destroy();}
                int slot = 0, in_flight[2] = {0, 0}, ev_ok[2] = {0, 0}, sync_err = 0;
                auto stream_full = [&](int src_base, int dst_base, int total_n) {
                    for(int off = 0; off < total_n && !sync_err; off += chunk_max) {
                        const int cnt = (total_n - off < chunk_max) ? (total_n - off) : chunk_max;
                        if(in_flight[slot]) {
                            if(ev_ok[slot]) {
                                if(ev[slot].synchronize() != 0) {sync_err = 1; break;}
                            } else {
                                try { exec.fence("tsub_sync_full_chunk"); }
                                catch(const std::exception &) { sync_err = 1; break; }
                            }
                            in_flight[slot] = 0; ev_ok[slot] = 0;
                        }
                        struct transport_substep_cell_compact *h_full = (struct transport_substep_cell_compact *) pin_slots[slot];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, cnt))
#endif
                        for(int q = 0; q < cnt; q++) {
                            pack_substep_cell_full(h_full[q], src_base + off + q, P_host, CellP_host);
                        }
                        try {
                            Kokkos::deep_copy(exec,
                                Kokkos::View<struct transport_substep_cell_compact*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(g_substep_dev_cells + dst_base + off, (size_t)cnt),
                                Kokkos::View<const struct transport_substep_cell_compact*, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_full, (size_t)cnt));
                        } catch(const std::exception &) {
                            sync_err = 1;
                            break;
                        }
                        ev_ok[slot] = (have_ev && ev[slot].record(exec) == 0) ? 1 : 0;
                        if(!ev_ok[slot]) {
                            try { exec.fence("tsub_sync_full_rec_fb"); }
                            catch(const std::exception &) { sync_err = 1; break; }
                        }
                        in_flight[slot] = ev_ok[slot];
                        slot ^= 1;
                    }
                };
                if(n_gas > 0)      {stream_full(0, 0, n_gas);}
                if(num_ghosts > 0 && !sync_err) {stream_full(num_local, num_local, num_ghosts);}
                if(have_ev) {
                    for(int s = 0; s < 2; s++) {
                        if(!sync_err && in_flight[s] && ev_ok[s] && ev[s].synchronize() != 0) {sync_err = 1;}
                    }
                    ev[0].destroy(); ev[1].destroy();
                } else if(!sync_err && (in_flight[0] || in_flight[1])) {
                    try { exec.fence("tsub_sync_full_done"); }
                    catch(const std::exception &) { sync_err = 1; }
                }
                if(sync_err) {
                    try { exec.fence(g_substep_release_recover_lbl); }
                    catch(const std::exception &e) {
                        char fmsg[256];
                        snprintf(fmsg, sizeof(fmsg), "hydro_substep_dev_cache_sync_cells: streamed H2D recovery fence failed: %s", e.what());
                        gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
                    } catch(...) {
                        gizmo_fatal_hard_exit_reviewed(90009003, "hydro_substep_dev_cache_sync_cells: streamed H2D recovery fence failed",
                                                       __FILE__, __LINE__, __FUNCTION__);
                    }
                    gizmo_request_controlled_stop(90009001, "hydro_substep_dev_cache_sync_cells: streamed H2D transfer failed",
                                                  __FILE__, __LINE__, __FUNCTION__);
                    hydro_substep_cells_release(true, /*free_dev_pool=*/true);
                    return;
                }
            } else {
                if(!g_substep_host_full || g_substep_host_full_cap < need_cap) {
                    free(g_substep_host_full);
                    g_substep_host_full = (struct transport_substep_cell_compact *) malloc((size_t)need_cap * full_sz);
                    g_substep_host_full_cap = g_substep_host_full ? need_cap : 0;
                }
                if(!g_substep_host_full) {hydro_substep_cells_release(); return;}
                if(n_gas > 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_gas))
#endif
                    for(int i = 0; i < n_gas; i++) {
                        pack_substep_cell_full(g_substep_host_full[i], i, P_host, CellP_host);
                    }
                    if(!gizmo_gpu_copy_to_device_staged(g_substep_dev_cells, g_substep_host_full,
                                                        (size_t)n_gas * full_sz)) {
                        hydro_substep_cells_release();
                        return;
                    }
                }
                if(num_ghosts > 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, num_ghosts))
#endif
                    for(int g = 0; g < num_ghosts; g++) {
                        pack_substep_cell_full(g_substep_host_full[g], num_local + g, P_host, CellP_host);
                    }
                    if(!gizmo_gpu_copy_to_device_staged(g_substep_dev_cells + num_local, g_substep_host_full,
                                                        (size_t)num_ghosts * full_sz)) {
                        hydro_substep_cells_release();
                        return;
                    }
                }
            }
        }
        g_substep_dev_cells_packed = 1;
        g_substep_dirty_prefix_max = 0;
        g_substep_prepacked_act_rows = 0;
        g_substep_ghost_sync_all = 0;
        g_substep_ghost_direct_synced = 0;
        g_substep_host_ghosts_stale = 0;
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
        g_substep_direct_dirty_slots.clear();
        g_substep_direct_dirty_class_mask = 0u;
#endif
        return;
    }
    /* Local rows updated on CPU (e.g. gradient refresh or CPU-fallback kick) must be uploaded;
     * rows updated by transport_subcycle_kick_gpu were already written directly into g_substep_dev_cells. */
    const int direct_synced = g_substep_ghost_direct_synced;
    g_substep_ghost_direct_synced = 0;
    if(!direct_synced && g_substep_host_ghosts_stale) {
        if(!hydro_substep_dev_cache_flush_ghosts_to_host(CellP_host, num_local, num_ghosts)) {
            return;
        }
    }
    if(n_rows_grad_dirty > 0) {
        g_substep_prepacked_act_rows = 0;
        if(n_rows_grad_dirty > g_substep_dirty_prefix_max) {g_substep_dirty_prefix_max = n_rows_grad_dirty;}
    }
    if(n_rows_now <= 0) {
        if(num_ghosts > 0 && !direct_synced) {g_substep_ghost_sync_all = 1;}
        return;
    }

    const int n_act_up = (g_substep_dirty_prefix_max <= g_substep_dev_csr_rows)
        ? g_substep_dirty_prefix_max : g_substep_dev_csr_rows;
    const int n_act_pre = (g_substep_prepacked_act_rows <= n_act_up) ? g_substep_prepacked_act_rows : n_act_up;
    g_substep_dirty_prefix_max = 0;
    g_substep_prepacked_act_rows = 0;

    int n_gh_up = 0;
    const int *gh_src_list = nullptr;
    const bool use_touched_ghosts = (g_substep_touch_active != 0);
    const bool stride_filt = (num_ghosts > 0 && filter_active && !g_substep_ghost_sync_all
                              && slot_stride != nullptr && filter_s_a >= 0);
    bool use_ghost_filter = (num_ghosts > 0 && (stride_filt || use_touched_ghosts));
    if(direct_synced) {
        n_gh_up = 0;
        use_ghost_filter = false;
        g_substep_ghost_sync_all = 0;
    } else if(use_ghost_filter) {
        if(!stride_filt) {g_substep_ghost_sync_all = 0;}
        g_substep_ghost_idx_buf.clear();
        try {
            if(use_touched_ghosts) {
                /* O(n_touched_ghosts): iterate ONLY ghosts referenced by this step's CSR. */
                const int n_tg = (int)g_substep_touched_ghosts.size();
                const int *tg = g_substep_touched_ghosts.data();
                for(int q = 0; q < n_tg; q++) {
                    const int idx = tg[q];
                    if(idx < num_local || idx >= num_local + num_ghosts) {continue;}
                    if(stride_filt) {
                        const int st = (idx < slot_stride_len) ? slot_stride[idx] : 0;
                        if(st <= 0) {continue;}
                        if(!(((filter_s_a & (st - 1)) == 0) || (filter_s_b >= 0 && (filter_s_b & (st - 1)) == 0))) {continue;}
                    }
                    g_substep_ghost_idx_buf.push_back(idx);
                }
            } else {
                for(int g = 0; g < num_ghosts; g++) {
                    const int idx = num_local + g;
                    const int st = (idx >= 0 && idx < slot_stride_len) ? slot_stride[idx] : 0;
                    if(st <= 0) {continue;}
                    if(((filter_s_a & (st - 1)) == 0) || (filter_s_b >= 0 && (filter_s_b & (st - 1)) == 0)) {
                        g_substep_ghost_idx_buf.push_back(idx);
                    }
                }
            }
            gh_src_list = g_substep_ghost_idx_buf.data();
            n_gh_up = (int)g_substep_ghost_idx_buf.size();
        } catch(const std::bad_alloc &) {
            g_substep_ghost_idx_buf.clear();
            g_substep_ghost_sync_all = 0;
            if(use_touched_ghosts) {
                /* Zero-alloc sparse fallback: stream directly from existing touched-ghost list. */
                gh_src_list = g_substep_touched_ghosts.data();
                n_gh_up = (int)g_substep_touched_ghosts.size();
            } else {
                use_ghost_filter = false;
                n_gh_up = num_ghosts;
            }
        }
    } else {
        n_gh_up = (num_ghosts > 0) ? num_ghosts : 0;
        g_substep_ghost_sync_all = 0;
    }

    const int n_delta = n_act_up + n_gh_up;
    if(n_delta <= 0) {return;}
    const int chunk_cap = g_substep_dev_dyn_cap;
    if(chunk_cap <= 0 || n_act_up > chunk_cap) {
        hydro_substep_cells_release();
        return;
    }
    /* Pre-construct fence labels before submitting device work so no std::string allocation
     * can throw during recovery under memory pressure. */
    std::string sync_reuse_lbl, sync_err_lbl;
    try {
        sync_reuse_lbl.assign("hydro_substep_sync_dyn_reuse");
        sync_err_lbl.assign("hydro_substep_sync_dyn_err");
    } catch(...) {
        hydro_substep_cells_release();
        return;
    }
    Kokkos::DefaultExecutionSpace exec;
    auto fail_sync_cells = [&](const char *msg) {
        try { exec.fence(sync_err_lbl); }
        catch(const std::exception &e) {
            char fmsg[256];
            snprintf(fmsg, sizeof(fmsg), "%s (recovery fence failed: %s)", msg, e.what());
            gizmo_fatal_hard_exit_reviewed(90009003, fmsg, __FILE__, __LINE__, __FUNCTION__);
        }
        g_substep_host_dyn_inflight = 0;
        gizmo_request_controlled_stop(90009001, msg, __FILE__, __LINE__, __FUNCTION__);
        hydro_substep_cells_release(/*already_fenced=*/true);
    };
    auto upload_and_scatter = [&](int cnt) -> bool {
        if(cnt <= 0) {return true;}
        if(g_substep_host_dyn_pinned) {
            try {
                Kokkos::View<struct transport_substep_cell_dyn *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> d_v(g_substep_dev_dyn, (size_t)cnt);
                Kokkos::View<const struct transport_substep_cell_dyn *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_v(g_substep_host_dyn, (size_t)cnt);
                Kokkos::deep_copy(exec, d_v, h_v);
                g_substep_host_dyn_inflight = 1;
            } catch(const std::exception &) {
                fail_sync_cells("hydro_substep_dev_cache_sync_cells: pinned H2D upload failed");
                return false;
            }
        } else {
            if(!gizmo_gpu_copy_to_device_staged(g_substep_dev_dyn, g_substep_host_dyn, (size_t)cnt * sizeof(struct transport_substep_cell_dyn))) {
                hydro_substep_cells_release();
                return false;
            }
            g_substep_host_dyn_inflight = 0;
        }
        /* Fast in-HBM scatter into g_substep_dev_cells (~0.1-0.2 ms at HBM bandwidth). */
        try {
            struct transport_substep_cell_compact *cells = g_substep_dev_cells;
            const struct transport_substep_cell_dyn *dyn = g_substep_dev_dyn;
            const int max_slots = g_substep_dev_cells_slots;
            Kokkos::parallel_for("hydro_substep_scatter_dyn", Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec, 0, cnt), KOKKOS_LAMBDA(int q) {
                const int s = dyn[q].slot;
                if(s < 0 || s >= max_slots) {return;}
                struct transport_substep_cell_compact &dst = cells[s];
                const struct transport_substep_cell_dyn &src = dyn[q];
                for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                    dst.Rad_E_gamma_Pred[k] = src.Rad_E_gamma_Pred[k];
                    dst.Rad_Flux_Pred[k]    = src.Rad_Flux_Pred[k];
#ifndef TRANSPORT_SUBSTEP_DYN_IR_KAPPA_ONLY
                    dst.Rad_Kappa[k]        = src.Rad_Kappa[k];
#endif
#ifdef RT_FLUXLIMITER
                    dst.Rad_Flux_Limiter[k] = src.Rad_Flux_Limiter[k];
#endif
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                    dst.ET[k]               = src.ET[k];
#endif
                }
#ifdef TRANSPORT_SUBSTEP_DYN_IR_KAPPA_ONLY
                dst.Rad_Kappa[RT_FREQ_BIN_INFRARED] = src.Rad_Kappa_IR;
#endif
#ifdef RT_INFRARED
                dst.Radiation_Temperature = src.Radiation_Temperature;
#endif
            });
        } catch(const std::exception &) {
            fail_sync_cells("hydro_substep_dev_cache_sync_cells: scatter kernel launch failed");
            return false;
        }
        return true;
    };
    auto pack_ghost_slice = [&](int g_off, int g_cnt, int dst_base) {
        if(g_cnt <= 0) {return;}
        if(use_ghost_filter && gh_src_list != nullptr) {
            const int *gh_idx = gh_src_list;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, g_cnt))
#endif
            for(int q = 0; q < g_cnt; q++) {
                const int idx = gh_idx[g_off + q];
                const int dst = dst_base + q;
                if(idx >= num_local && idx < num_local + num_ghosts && P_host[idx].Type == 0 && P_host[idx].Mass > 0) {
                    g_substep_host_dyn[dst].slot = idx;
                    pack_substep_cell_dyn(g_substep_host_dyn[dst], CellP_host[idx]);
                } else {
                    g_substep_host_dyn[dst].slot = -1;
                }
            }
        } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, g_cnt))
#endif
            for(int q = 0; q < g_cnt; q++) {
                const int idx = num_local + g_off + q;
                const int dst = dst_base + q;
                if(P_host[idx].Type == 0 && P_host[idx].Mass > 0) {
                    g_substep_host_dyn[dst].slot = idx;
                    pack_substep_cell_dyn(g_substep_host_dyn[dst], CellP_host[idx]);
                } else {
                    g_substep_host_dyn[dst].slot = -1;
                }
            }
        }
    };

    /* Guard pinned host staging buffer against overwrite if the previous sub-step ran
     * asynchronously without a trailing stream fence (e.g. deferred HBM kick with n_exp_now==0). */
    if(in_place_gpu && n_act_pre == 0 && (n_act_up == 0 || g_substep_dev_active != nullptr)) {
        struct transport_substep_cell_compact *cells = g_substep_dev_cells;
        const struct particle_data *P_d = P_host;
        const struct gas_cell_data *CellP_d = CellP_host;
        const int max_slots = g_substep_dev_cells_slots;
        if(n_act_up > 0 && g_substep_dev_active != nullptr) {
            try {
                const int *d_act = g_substep_dev_active;
                Kokkos::parallel_for("hydro_substep_sync_act_inplace",
                    Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec, 0, n_act_up),
                    KOKKOS_LAMBDA(const int aa) {
                        const int i = d_act[aa];
                        if(i >= 0 && i < max_slots && P_d[i].Type == 0 && P_d[i].Mass > 0) {
                            pack_substep_cell_dyn_into_compact(cells[i], CellP_d[i]);
                        }
                    });
            } catch(const std::exception &) {
                fail_sync_cells("hydro_substep_dev_cache_sync_cells: in-place active sync kernel failed");
                return;
            }
        }
        if(n_gh_up > 0) {
            if(!use_ghost_filter || gh_src_list == nullptr) {
                try {
                    const int num_local_k = num_local;
                    Kokkos::parallel_for("hydro_substep_sync_gh_dense_inplace",
                        Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec, 0, n_gh_up),
                        KOKKOS_LAMBDA(const int q) {
                            const int idx = num_local_k + q;
                            if(idx >= 0 && idx < max_slots && P_d[idx].Type == 0 && P_d[idx].Mass > 0) {
                                pack_substep_cell_dyn_into_compact(cells[idx], CellP_d[idx]);
                            }
                        });
                } catch(const std::exception &) {
                    fail_sync_cells("hydro_substep_dev_cache_sync_cells: in-place dense ghost sync kernel failed");
                    return;
                }
            } else {
                const size_t idx_chunk_cap_sz = ((size_t)chunk_cap * sizeof(struct transport_substep_cell_dyn)) / sizeof(int);
                const int idx_chunk_cap = (idx_chunk_cap_sz > (size_t)INT_MAX) ? INT_MAX : (int)idx_chunk_cap_sz;
                int *h_idx = (int *)g_substep_host_dyn;
                int *d_idx = (int *)g_substep_dev_dyn;
                const int ghost_hi = num_local + num_ghosts;
                for(int g_off = 0; g_off < n_gh_up; g_off += idx_chunk_cap) {
                    const int cnt = (n_gh_up - g_off < idx_chunk_cap) ? (n_gh_up - g_off) : idx_chunk_cap;
                    if(g_substep_host_dyn_inflight || g_off > 0) {
                        try { exec.fence(sync_reuse_lbl); }
                        catch(const std::exception &) {
                            fail_sync_cells("hydro_substep_dev_cache_sync_cells: in-place ghost staging fence failed");
                            return;
                        }
                        g_substep_host_dyn_inflight = 0;
                    }
                    memcpy(h_idx, gh_src_list + g_off, (size_t)cnt * sizeof(int));
                    if(g_substep_host_dyn_pinned) {
                        try {
                            Kokkos::deep_copy(exec,
                                Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_idx, (size_t)cnt),
                                Kokkos::View<const int *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_idx, (size_t)cnt));
                            g_substep_host_dyn_inflight = 1;
                        } catch(const std::exception &) {
                            fail_sync_cells("hydro_substep_dev_cache_sync_cells: in-place ghost slot H2D failed");
                            return;
                        }
                    } else {
                        if(!gizmo_gpu_copy_to_device_staged(d_idx, h_idx, (size_t)cnt * sizeof(int))) {
                            hydro_substep_cells_release();
                            return;
                        }
                        g_substep_host_dyn_inflight = 0;
                    }
                    try {
                        const int *s_arr = d_idx;
                        const int num_local_k = num_local;
                        Kokkos::parallel_for("hydro_substep_sync_gh_filt_inplace",
                            Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(exec, 0, cnt),
                            KOKKOS_LAMBDA(const int q) {
                                const int idx = s_arr[q];
                                if(idx >= num_local_k && idx < ghost_hi && idx < max_slots
                                   && P_d[idx].Type == 0 && P_d[idx].Mass > 0) {
                                    pack_substep_cell_dyn_into_compact(cells[idx], CellP_d[idx]);
                                }
                            });
                    } catch(const std::exception &) {
                        fail_sync_cells("hydro_substep_dev_cache_sync_cells: in-place filtered ghost sync kernel failed");
                        return;
                    }
                }
            }
        }
        /* In-order default stream: hydro_substep_cached_compact_kernel follows on the same stream,
         * and any later host reuse of g_substep_host_dyn or kick flush fences exec first. */
        return;
    }

    if(g_substep_host_dyn_inflight) {
        try { exec.fence(sync_reuse_lbl); }
        catch(const std::exception &) {
            fail_sync_cells("hydro_substep_dev_cache_sync_cells: staging reuse fence failed");
            return;
        }
        g_substep_host_dyn_inflight = 0;
    }
    if(n_act_up > n_act_pre && active_indices != nullptr) {
        const int n_pack_rem = n_act_up - n_act_pre;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_pack_rem))
#endif
        for(int aa = n_act_pre; aa < n_act_up; aa++) {
            const int i = active_indices[aa];
            if(i >= 0 && i < g_substep_dev_cells_slots && P_host[i].Type == 0 && P_host[i].Mass > 0) {
                g_substep_host_dyn[aa].slot = i;
                pack_substep_cell_dyn(g_substep_host_dyn[aa], CellP_host[i]);
            } else {
                g_substep_host_dyn[aa].slot = -1;
            }
        }
    }
    /* First batch: active prefix (preserving prepacked [0..n_act_pre)) + as many ghosts as fit. */
    const int gh_room_first = chunk_cap - n_act_up;
    const int gh_first = (n_gh_up < gh_room_first) ? n_gh_up : gh_room_first;
    pack_ghost_slice(0, gh_first, n_act_up);
    if(!upload_and_scatter(n_act_up + gh_first)) {return;}
    /* Stream any remaining host-staged ghosts in bounded chunks so sparse-only staging caps
     * never discard the compact cache when direct wire receive declines. */
    for(int g_off = gh_first; g_off < n_gh_up; g_off += chunk_cap) {
        const int cnt = (n_gh_up - g_off < chunk_cap) ? (n_gh_up - g_off) : chunk_cap;
        if(g_substep_host_dyn_inflight) {
            try { exec.fence(sync_reuse_lbl); }
            catch(const std::exception &) {
                fail_sync_cells("hydro_substep_dev_cache_sync_cells: inter-chunk staging fence failed");
                return;
            }
            g_substep_host_dyn_inflight = 0;
        }
        pack_ghost_slice(g_off, cnt, 0);
        if(!upload_and_scatter(cnt)) {return;}
    }
    /* In-order default stream: hydro_substep_cached_compact_kernel follows immediately on the same stream. */
#else
    (void)P_host; (void)CellP_host; (void)n_gas; (void)num_local; (void)num_ghosts;
    (void)active_indices; (void)n_rows_grad_dirty; (void)n_rows_now;
    (void)filter_active; (void)slot_stride; (void)slot_stride_len; (void)filter_s_a; (void)filter_s_b;
#endif
}

extern "C" void hydro_substep_zero_ghost_wakeup_gpu(int num_local, int num_ghosts)
{
    if(num_ghosts <= 0) {return;}
    if(gizmo_particle_storage_is_device_resident() != 0
       && gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, num_ghosts)) {
        struct particle_data *P_d = P;
        const int base = num_local;
        try {
            Kokkos::parallel_for("hydro_substep_zero_ghost_wakeup",
                Kokkos::RangePolicy<>(0, num_ghosts),
                KOKKOS_LAMBDA(const int g) {
                    P_d[base + g].wakeup = 0;
                });
            Kokkos::fence("hydro_substep_zero_ghost_wakeup_fence");
            if(!gizmo_gpu_check_last_error("hydro_substep_zero_ghost_wakeup", num_ghosts, 0)) {
                return;
            }
        } catch(...) {
            try { Kokkos::fence("hydro_substep_zero_ghost_wakeup_recover"); }
            catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "hydro_substep_zero_ghost_wakeup_gpu: recovery fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
        }
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, num_ghosts))
#endif
    for(int g = 0; g < num_ghosts; g++) {P[num_local + g].wakeup = 0;}
}

#if defined(TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE) || defined(TRANSPORT_SUBCYCLE_CELL_LEVELS)
static bool g_transport_setup_pending = false;

void transport_subcycle_gpu_finish_setup(void)
{
    if(g_transport_setup_pending) {
        hydro_substep_release_fence_checked("tsub_setup_publish", "transport_subcycle_gpu_finish_setup");
        ghost_plan_device_recv_fenced();
        g_transport_setup_pending = false;
    }
}
#endif

extern "C" int transport_subcycle_check_active_subseq_gpu(const int *act_data, int n_act_list,
                                                          const int *sym_act, int n_sym,
                                                          int *ok_out, int *pruned_out)
{
    if(gizmo_particle_storage_is_device_resident() == 0
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n_act_list)
       || n_act_list <= 0 || !act_data || !ok_out || !pruned_out) {
        return 0;
    }
    if(n_sym > 0 && !sym_act) {return 0;}
    const size_t act_b = (size_t)n_act_list * sizeof(int);
    const size_t live_b = (size_t)n_act_list * sizeof(unsigned char);
    if(!gizmo_device_has_room(act_b + live_b, 0.5)) {return 0;}
    int *d_act = (int *) gizmo_gpu_alloc_device(act_b, "tsub_subseq_act");
    if(!d_act) {return 0;}
    if(!gizmo_gpu_copy_to_device_staged(d_act, act_data, act_b)) {
        gizmo_gpu_free_device_unfenced(d_act);
        return 0;
    }
    const struct particle_data *P_d = P;
    const int num_part_k = NumPart;

    /* Fast path: exact 1-to-1 match with gizmo_sym_active_indices (pure host memcmp + GPU check). */
    const bool same_list = n_act_list == n_sym && sym_act && memcmp(act_data, sym_act, act_b) == 0;
    if(same_list) {
        int any_bad = 0;
        bool ok_fast = true;
        try {
            Kokkos::parallel_reduce("tsub_subseq_fast_check",
                Kokkos::RangePolicy<>(0, n_act_list),
                KOKKOS_LAMBDA(const int k, int &l_bad) {
                    const int ii = d_act[k];
                    if(ii < 0 || ii >= num_part_k || P_d[ii].Type != 0 || P_d[ii].Mass <= 0) {l_bad |= 1;}
                }, Kokkos::BOr<int>(any_bad));
            if(gizmo_gpu_check_last_error("tsub_subseq_fast_check", n_act_list, 0)) {ok_fast = false;}
        } catch(...) {
            ok_fast = false;
        }
        if(!ok_fast) {
            try { Kokkos::fence("tsub_subseq_fast_recover"); }
            catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "transport_subcycle_check_active_subseq_gpu: fast-check recovery fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            gizmo_gpu_free_device_unfenced(d_act);
            return 0;
        }
        if(!any_bad) {
            gizmo_gpu_free_device_unfenced(d_act);
            *ok_out = 1;
            *pruned_out = 0;
            return 1;
        }
    }

    /* Classify the live active list and the prunable kept rows together.
     * The host compares canonical indices using one compact readback. */
    const size_t sym_b = (size_t)n_sym * sizeof(int);
    const size_t flags_b = live_b + (size_t)n_sym;
    std::vector<unsigned char> flags;
    try { flags.resize(flags_b); }
    catch(const std::bad_alloc &) {
        gizmo_gpu_free_device_unfenced(d_act);
        return 0;
    }
    if(!gizmo_device_has_room(flags_b + (same_list ? 0 : sym_b), 0.5)) {
        gizmo_gpu_free_device_unfenced(d_act);
        return 0;
    }
    int *d_sym = same_list ? d_act : (sym_b > 0 ? (int *)gizmo_gpu_alloc_device(sym_b, "tsub_subseq_sym") : nullptr);
    unsigned char *d_flags = (unsigned char *)gizmo_gpu_alloc_device(flags_b, "tsub_subseq_flags");
    bool ok_gen = d_flags && (n_sym == 0 || d_sym);
    if(ok_gen && !same_list && sym_b > 0) {
        ok_gen = gizmo_gpu_copy_to_device_staged(d_sym, sym_act, sym_b);
    }
    if(ok_gen) {
        try {
            Kokkos::RangePolicy<int64_t> policy(0, (int64_t)n_act_list + n_sym);
            Kokkos::parallel_for("tsub_subseq_classify", policy, KOKKOS_LAMBDA(int64_t q) {
                const bool kept = q >= n_act_list;
                const int i = kept ? d_sym[q - n_act_list] : d_act[q];
                const bool gas = i >= 0 && i < num_part_k && P_d[i].Type == 0;
                d_flags[q] = gas && (kept ? P_d[i].Mass <= 0 : !(P_d[i].Mass <= 0));
            });
            ok_gen = gizmo_gpu_copy_from_device_staged(flags.data(), d_flags, flags_b);
        } catch(...) {
            hydro_substep_release_fence_checked("tsub_subseq_recover", "transport_subcycle_check_active_subseq_gpu");
            ok_gen = false;
        }
    }
    if(d_flags) {gizmo_gpu_free_device_unfenced(d_flags);}
    if(d_sym && d_sym != d_act) {gizmo_gpu_free_device_unfenced(d_sym);}
    gizmo_gpu_free_device_unfenced(d_act);
    if(!ok_gen) {return 0;}
    const unsigned char *h_live = flags.data(), *h_dead = flags.data() + live_b;

    int ok_v = 1, pruned_v = 0, k = 0;
    for(int idx = 0; idx < n_act_list; idx++) {
        if(!h_live[(size_t)idx]) {continue;}
        const int ii = act_data[idx];
        while(k < n_sym && sym_act[k] != ii) {
            if(!h_dead[k]) {ok_v = 0; break;}
            pruned_v = 1;
            k++;
        }
        if(!ok_v || k >= n_sym) {ok_v = 0; break;}
        k++;
    }
    while(ok_v && k < n_sym) {
        if(!h_dead[k]) {ok_v = 0; break;}
        pruned_v = 1;
        k++;
    }
    *ok_out = ok_v;
    *pruned_out = pruned_v;
    return 1;
}

#ifdef TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE
int transport_restore_tier1_pack_device(const int *d_slots, char *d_buf, int n, size_t rb)
{
    if(rb != sizeof(struct transport_restore_tier1_payload)
       || gizmo_particle_storage_is_device_resident() == 0) {
        return 0;
    }
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    const struct particle_data *P_d = P;
    const struct gas_cell_data *C_d = CellP;
    const int ngas = N_gas;
    const int ntot = NumPart;
    auto *dst_arr = reinterpret_cast<struct transport_restore_tier1_payload *>(d_buf);
    try {
        Kokkos::DefaultExecutionSpace exec;
        Kokkos::parallel_for("tsub_restore_t1_pack_dev", Kokkos::RangePolicy<>(exec, 0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                if(s < 0 || s >= ntot) {memset(&dst_arr[k], 0, sizeof(dst_arr[k])); return;}
                struct transport_restore_tier1_payload rec;
                transport_restore_tier1_pack_one(P_d, C_d, ngas, s, rec);
                dst_arr[k] = rec;
            });
        exec.fence("tsub_restore_t1_pack_dev_fence");
        ghost_plan_device_recv_fenced();
        if(gizmo_gpu_check_last_error("tsub_restore_t1_pack_dev", n, 0)) {return -1;}
    } catch(...) {
        try { Kokkos::fence("tsub_restore_t1_pack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "transport_restore_tier1_pack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "transport_restore_tier1_pack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    return 1;
}

int transport_restore_tier1_unpack_device(const int *d_slots, const char *d_buf, int n, size_t rb,
                                          const int *h_slots, int /*class_id*/)
{
    if(rb != sizeof(struct transport_restore_tier1_payload)
       || gizmo_particle_storage_is_device_resident() == 0) {
        return 0;
    }
    if(n == -2) {return 1;}
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    struct particle_data *P_d = P;
    struct gas_cell_data *C_d = CellP;
    const int ntot = NumPart;
    const integertime ti_cur = All.Ti_Current;
    const auto *src_arr = reinterpret_cast<const struct transport_restore_tier1_payload *>(d_buf);
    try {
        Kokkos::parallel_for("tsub_restore_t1_unpack_dev", Kokkos::RangePolicy<>(0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                if(s < 0 || s >= ntot) {return;}
                transport_restore_tier1_unpack_one(P_d, C_d, ti_cur, s, src_arr[k]);
            });
        /* The unfiltered exchange drains the stream before freeing d_slots. */
        if(h_slots) {Kokkos::fence("tsub_restore_t1_unpack_dev_fence");}
        if(gizmo_gpu_check_last_error("tsub_restore_t1_unpack_dev", n, 0)) {return 1;}
    } catch(...) {
        try { Kokkos::fence("tsub_restore_t1_unpack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "transport_restore_tier1_unpack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "transport_restore_tier1_unpack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    return 1;
}

int transport_restore_tier2_pack_device(const int *d_slots, char *d_buf, int n, size_t rb)
{
    if(rb != sizeof(struct transport_restore_tier2_payload)
       || gizmo_particle_storage_is_device_resident() == 0) {
        return 0;
    }
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    const struct particle_data *P_d = P;
    const struct gas_cell_data *C_d = CellP;
    const int ngas = N_gas;
    const int ntot = NumPart;
    auto *dst_arr = reinterpret_cast<struct transport_restore_tier2_payload *>(d_buf);
    try {
        Kokkos::DefaultExecutionSpace exec;
        Kokkos::parallel_for("tsub_restore_t2_pack_dev", Kokkos::RangePolicy<>(exec, 0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                if(s < 0 || s >= ntot) {memset(&dst_arr[k], 0, sizeof(dst_arr[k])); return;}
                struct transport_restore_tier2_payload rec;
                transport_restore_tier2_pack_one(P_d, C_d, ngas, s, rec);
                dst_arr[k] = rec;
            });
        exec.fence("tsub_restore_t2_pack_dev_fence");
        g_transport_setup_pending = false;
        ghost_plan_device_recv_fenced();
        if(gizmo_gpu_check_last_error("tsub_restore_t2_pack_dev", n, 0)) {return -1;}
    } catch(...) {
        try { Kokkos::fence("tsub_restore_t2_pack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "transport_restore_tier2_pack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "transport_restore_tier2_pack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    return 1;
}

int transport_restore_tier2_unpack_device(const int *d_slots, const char *d_buf, int n, size_t rb,
                                          const int *h_slots, int /*class_id*/)
{
    if(rb != sizeof(struct transport_restore_tier2_payload)
       || gizmo_particle_storage_is_device_resident() == 0) {
        return 0;
    }
    if(n == -2) {transport_subcycle_gpu_finish_setup(); return 1;}
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    struct particle_data *P_d = P;
    struct gas_cell_data *C_d = CellP;
    const int ntot = NumPart;
    const auto *src_arr = reinterpret_cast<const struct transport_restore_tier2_payload *>(d_buf);
    try {
        Kokkos::parallel_for("tsub_restore_t2_unpack_dev", Kokkos::RangePolicy<>(0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                if(s < 0 || s >= ntot) {return;}
                transport_restore_tier2_unpack_one(P_d, C_d, s, src_arr[k]);
            });
        /* The generic unfiltered path owns its index-buffer fence. A
         * corridor receive can drain with the next setup consumer. */
        if(h_slots) {g_transport_setup_pending = true;}
        if(gizmo_gpu_check_last_error("tsub_restore_t2_unpack_dev", n, 0)) {return 1;}
    } catch(...) {
        try { Kokkos::fence("tsub_restore_t2_unpack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "transport_restore_tier2_unpack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        g_transport_setup_pending = false;
        gizmo_request_controlled_stop(90009001, "transport_restore_tier2_unpack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    return 1;
}
#endif /* TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE */

#ifdef TRANSPORT_SUBCYCLE
/* Generic device-side compact ghost pack/unpack directly against canonical HBM P[]/CellP[]
 * (eliminates host NVLink-C2C random scatter/gather of 4+ KB CellP structs during subcycle
 * ghost refreshes under TRANSPORT_SUBCYCLE_COOLING / CR / generic RT configs). */
int transport_substep_generic_ghost_pack_device(const int *d_slots, char *d_buf, int n, size_t rb)
{
    const size_t expected_rb = transport_substep_ghost_record_bytes_ssot();
    if(expected_rb == 0 || rb != expected_rb
       || gizmo_gpu_default_space_is_host()
       || gizmo_particle_storage_is_device_resident() == 0) {
        return 0;
    }
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    struct particle_data *P_d = P;
    struct gas_cell_data *C_d = CellP;
    const int ngas = N_gas;
    const int ntot = NumPart;
    try {
        Kokkos::DefaultExecutionSpace exec;
        Kokkos::parallel_for("tsub_ghost_pack_dev", Kokkos::RangePolicy<>(exec, 0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                char *dst = d_buf + (size_t)k * rb;
                if(s < 0 || s >= ntot || s >= ngas || P_d[s].Type != 0) {
                    memset(dst, 0, rb);
                    return;
                }
                transport_field_byte_packer packer{dst};
                transport_substep_ghost_fields(P_d[s], C_d[s], packer);
            });
        exec.fence("tsub_ghost_pack_dev_fence");
        ghost_plan_device_recv_fenced();
        if(gizmo_gpu_check_last_error("tsub_ghost_pack_dev", n, 0)) {return -1;}
    } catch(...) {
        try { Kokkos::fence("tsub_ghost_pack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "transport_substep_generic_ghost_pack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "transport_substep_generic_ghost_pack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    return 1;
}

int transport_substep_generic_ghost_unpack_device(const int *d_slots, const char *d_buf, int n, size_t rb,
                                                  const int * /*h_slots*/, int /*class_id*/)
{
    const size_t expected_rb = transport_substep_ghost_record_bytes_ssot();
    if(expected_rb == 0 || rb != expected_rb
       || gizmo_gpu_default_space_is_host()
       || gizmo_particle_storage_is_device_resident() == 0) {
        return 0;
    }
    if(n == -2) {return 1;}
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    struct particle_data *P_d = P;
    struct gas_cell_data *C_d = CellP;
    const int ntot = NumPart;
    try {
        Kokkos::DefaultExecutionSpace exec;
        Kokkos::parallel_for("tsub_ghost_unpack_dev", Kokkos::RangePolicy<>(exec, 0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                if(s < 0 || s >= ntot || P_d[s].Type != 0) {return;}
                transport_field_byte_unpacker unpacker{d_buf + (size_t)k * rb};
                transport_substep_ghost_fields(P_d[s], C_d[s], unpacker);
            });
        exec.fence("tsub_ghost_unpack_dev_fence");
        if(gizmo_gpu_check_last_error("tsub_ghost_unpack_dev", n, 0)) {return 1;}
    } catch(...) {
        try { Kokkos::fence("tsub_ghost_unpack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "transport_substep_generic_ghost_unpack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "transport_substep_generic_ghost_unpack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    return 1;
}

#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
int transport_gradient_ghost_pack_device(const int *d_slots, char *d_buf, int n, size_t rb)
{
    const size_t expected_rb = transport_gradient_ghost_record_bytes_ssot();
    if(expected_rb == 0 || rb != expected_rb
       || gizmo_gpu_default_space_is_host()
       || gizmo_particle_storage_is_device_resident() == 0) {
        return 0;
    }
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    const struct particle_data *P_d = P;
    struct gas_cell_data *C_d = CellP;
    const int ngas = N_gas;
    const int ntot = NumPart;
    try {
        Kokkos::DefaultExecutionSpace exec;
        Kokkos::parallel_for("tsub_grad_pack_dev", Kokkos::RangePolicy<>(exec, 0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                char *dst = d_buf + (size_t)k * rb;
                if(s < 0 || s >= ntot || s >= ngas || P_d[s].Type != 0) {
                    memset(dst, 0, rb);
                    return;
                }
                transport_field_byte_packer packer{dst};
                transport_gradient_ghost_fields(C_d[s], packer);
            });
        exec.fence("tsub_grad_pack_dev_fence");
        ghost_plan_device_recv_fenced();
        if(gizmo_gpu_check_last_error("tsub_grad_pack_dev", n, 0)) {return -1;}
    } catch(...) {
        try { Kokkos::fence("tsub_grad_pack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "transport_gradient_ghost_pack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "transport_gradient_ghost_pack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    return 1;
}

int transport_gradient_ghost_unpack_device(const int *d_slots, const char *d_buf, int n, size_t rb,
                                           const int * /*h_slots*/, int /*class_id*/)
{
    const size_t expected_rb = transport_gradient_ghost_record_bytes_ssot();
    if(expected_rb == 0 || rb != expected_rb
       || gizmo_gpu_default_space_is_host()
       || gizmo_particle_storage_is_device_resident() == 0) {
        return 0;
    }
    if(n == -2) {return 1;}
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    const struct particle_data *P_d = P;
    struct gas_cell_data *C_d = CellP;
    const int ntot = NumPart;
    try {
        Kokkos::DefaultExecutionSpace exec;
        Kokkos::parallel_for("tsub_grad_unpack_dev", Kokkos::RangePolicy<>(exec, 0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                if(s < 0 || s >= ntot || P_d[s].Type != 0) {return;}
                transport_field_byte_unpacker unpacker{d_buf + (size_t)k * rb};
                transport_gradient_ghost_fields(C_d[s], unpacker);
            });
        exec.fence("tsub_grad_unpack_dev_fence");
        if(gizmo_gpu_check_last_error("tsub_grad_unpack_dev", n, 0)) {return 1;}
    } catch(...) {
        try { Kokkos::fence("tsub_grad_unpack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "transport_gradient_ghost_unpack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "transport_gradient_ghost_unpack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    return 1;
}
#endif /* TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS */
#endif /* TRANSPORT_SUBCYCLE */

#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
static bool g_transport_level_gpu_active = false;
using TsubTdtWireType = decltype(gas_cell_data::Transport_Dt_Subcycle);

int transport_level_tdt_pack_device(const int *d_slots, char *d_buf, int n, size_t rb)
{
    if(rb != sizeof(TsubTdtWireType)
       || gizmo_particle_storage_is_device_resident() == 0) {
        return 0;
    }
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    const struct particle_data *P_d = P;
    const struct gas_cell_data *C_d = CellP;
    const int ngas = N_gas;
    const int ntot = NumPart;
    auto *dst_arr = reinterpret_cast<TsubTdtWireType *>(d_buf);
    try {
        Kokkos::DefaultExecutionSpace exec;
        Kokkos::parallel_for("tsub_tdt_pack_dev", Kokkos::RangePolicy<>(exec, 0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                if(s < 0 || s >= ntot || s >= ngas || P_d[s].Type != 0) {
                    dst_arr[k] = (TsubTdtWireType)0;
                } else {
                    dst_arr[k] = C_d[s].Transport_Dt_Subcycle;
                }
            });
        exec.fence("tsub_tdt_pack_dev_fence");
        g_transport_setup_pending = false;
        ghost_plan_device_recv_fenced();
        if(gizmo_gpu_check_last_error("tsub_tdt_pack_dev", n, 0)) {return -1;}
    } catch(...) {
        try { Kokkos::fence("tsub_tdt_pack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "transport_level_tdt_pack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "transport_level_tdt_pack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    return 1;
}

int transport_level_tdt_unpack_device(const int *d_slots, const char *d_buf, int n, size_t rb,
                                      const int *h_slots, int /*class_id*/)
{
    if(rb != sizeof(TsubTdtWireType)
       || gizmo_particle_storage_is_device_resident() == 0) {
        return 0;
    }
    if(n == -2) {transport_subcycle_gpu_finish_setup(); return 1;}
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    const struct particle_data *P_d = P;
    struct gas_cell_data *C_d = CellP;
    const int ntot = NumPart;
    const auto *src_arr = reinterpret_cast<const TsubTdtWireType *>(d_buf);
    try {
        Kokkos::parallel_for("tsub_tdt_unpack_dev", Kokkos::RangePolicy<>(0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                if(s < 0 || s >= ntot || P_d[s].Type != 0) {return;}
                C_d[s].Transport_Dt_Subcycle = src_arr[k];
            });
        if(h_slots && g_transport_level_gpu_active) {g_transport_setup_pending = true;}
        else if(h_slots) {Kokkos::fence("tsub_tdt_unpack_dev_fence");}
        if(gizmo_gpu_check_last_error("tsub_tdt_unpack_dev", n, 0)) {return 1;}
    } catch(...) {
        try { Kokkos::fence("tsub_tdt_unpack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "transport_level_tdt_unpack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "transport_level_tdt_unpack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    return 1;
}

/* Device-callable exact mirror of transport_level_own_step() / timestep.cc:416-575. */
static KOKKOS_INLINE_FUNCTION double tsub_own_step_device(
    int i, double dt_i, struct particle_data *pp, struct gas_cell_data *cell)
{
    const double tdt = cell[i].Transport_Dt_Subcycle;
    if(tdt > 0 && tdt < dt_i) {return tdt;}
    const double L_particle = pp[i].Get_Particle_Size();
    double tdt_now = MAX_REAL_NUMBER;
#if defined(COSMIC_RAY_FLUID) && !defined(SUPER_TIMESTEP_DIFFUSION)
    for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
        if(Get_Gas_CosmicRayPressure(i, k, cell) > 1.0e-20 && cell[i].CosmicRayEnergy[k] > 0) {
            double kappa_cr_eff = fabs(cell[i].CosmicRayDiffusionCoeff[k]) * cosmicrayfluid_rsol_corrfac(k);
            const double cr_m1_speed = CRFLUID_REDUCED_C_CODE(k);
            const double cr_speed = DMAX(DMIN(cr_m1_speed, (double)cell[i].MaxSignalVel),
                                         DMIN(cr_m1_speed, kappa_cr_eff / (L_particle * All.cf_atime)));
            const double dt_cr = 0.4 * (L_particle * All.cf_atime) / cr_speed;
            tdt_now = DMIN(tdt_now, dt_cr);
        }
    }
#endif
#ifdef RADTRANSFER
    const double csnd = 0.5 * cell[i].MaxSignalVel;
    double courant_fac = All.CourantFac;
#ifdef EOS_ELASTIC
#ifdef EOS_TYPES_DEFAULTGAS_AND_SOLIDS
    if(solid_material_is_elastic(cell[i].CompositionType) || cell[i].ElasticImpedanceNeighbour)
#endif
    courant_fac = DMIN(courant_fac, ELASTIC_IMPEDANCE_COURANT_MAX);
#endif
    double dt_courant = courant_fac * (L_particle * All.cf_atime) / csnd;
#if defined(SINK_WIND_SPAWN) && !defined(SINK_RIAF_SUBEDDINGTON_MODEL)
    if(pp[i].ID == All.SpawnedWindCellID) {dt_courant *= 0.5;}
#endif
    double dt_prefac_diffusion = 0.5;
#if (defined(GALSF) || defined(DIFFUSION_OPTIMIZERS)) && !defined(MHD_NON_IDEAL)
    dt_prefac_diffusion = 1.8;
#endif
    double dt_rad = 1.e10 * dt_i;
#if (defined(RT_OTVET) || defined(RT_FLUXLIMITEDDIFFUSION)) && defined(RT_COMPGRAD_EDDINGTON_TENSOR) && !defined(RT_EVOLVE_FLUX)
    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
#if defined(RT_SOLVER_EXPLICIT)
        double gradETmag = cell[i].Gradients.Rad_E_gamma_ET[kf].norm_sq();
        double L_ETgrad_inv = sqrt(gradETmag) / (1.e-37 + cell[i].Rad_E_gamma[kf] * cell[i].Density / pp[i].Mass);
        double L_RT_diffusion = DMIN(L_particle, 1. / (3. * L_ETgrad_inv)) * All.cf_atime;
        double dt_rt_diffusion = dt_prefac_diffusion * L_RT_diffusion * L_RT_diffusion / (MIN_REAL_NUMBER + rt_diffusion_coefficient(i, kf, cell));
        double dt_advective = dt_rt_diffusion * DMAX(1, DMAX(L_particle, 1. / (MIN_REAL_NUMBER + L_ETgrad_inv)) * All.cf_atime / L_RT_diffusion);
        double dt_rt_work = All.CourantFac * DMIN(L_RT_diffusion / csnd, L_particle * All.cf_atime / ((2. / 3.) * sqrt(cell[i].Rad_E_gamma[kf] / pp[i].Mass)));
#ifdef RT_FLUXLIMITER
        if(dt_advective > dt_rt_diffusion) {dt_rt_diffusion *= 1. + (1. - cell[i].Rad_Flux_Limiter[kf]) * DMAX(0, (dt_advective / dt_rt_diffusion - 1.));}
        dt_advective = All.CourantFac * 0.5 * (L_particle * All.cf_atime) / C_LIGHT_CODE_REDUCED;
        dt_rt_diffusion = DMAX(dt_rt_diffusion, dt_advective);
        dt_rt_work /= MIN_REAL_NUMBER + cell[i].Rad_Flux_Limiter[kf];
        if((cell[i].Rad_Flux_Limiter[kf] <= 0) || (dt_rt_diffusion <= 0)) {dt_rt_diffusion = 1.e9 * dt_i;}
#endif
        if((cell[i].Rad_E_gamma[kf] <= MIN_REAL_NUMBER) || (cell[i].Rad_E_gamma_Pred[kf] <= MIN_REAL_NUMBER)) {dt_rt_diffusion = dt_advective;}
#ifdef SUPER_TIMESTEP_DIFFUSION
        dt_advective = dt_rt_diffusion * DMAX(1, DMAX(L_particle, 1. / (MIN_REAL_NUMBER + L_ETgrad_inv)) * All.cf_atime / L_RT_diffusion);
        if(dt_advective < dt_rad) {dt_rad = dt_advective;}
#else
        if(dt_rt_diffusion < dt_rad) {dt_rad = dt_rt_diffusion;}
        if(dt_rt_work < dt_rad) {dt_rad = dt_rt_work;}
#endif
#endif /* RT_SOLVER_EXPLICIT */
#if defined(RT_RAD_PRESSURE_FORCES)
        double gradErad = cell[i].Gradients.Rad_E_gamma_ET[kf].norm_sq();
        double radacc = 0;
        if(cell[i].Density > 0) {radacc = cell[i].flux_limiter(kf) * (sqrt(gradErad) / cell[i].Density) / All.cf_atime;}
        if(gradErad > 0 && radacc > 0) {
            double dt_radacc = sqrt(2 * All.ErrTolIntAccuracy * All.cf_atime * KERNEL_CORE_SIZE * DMAX(ForceSoftening_KernelRadius_P(i, pp), (double)pp[i].KernelRadius) / radacc);
            if(dt_radacc < dt_rad) {dt_rad = dt_radacc;}
        }
#endif
    }
#endif /* FLD / OTVET */
#if defined(RT_M1) || defined(RT_LOCALRAYGRID)
    {
        double v_face_mag = 0;
#if defined(CBE_INTEGRATOR_RADIATION) && !defined(FREEZE_HYDRO)
        v_face_mag = pp[i].Vel.norm() / All.cf_atime;
#endif
        dt_courant = All.CourantFac * (L_particle * All.cf_atime) / (C_LIGHT_CODE_REDUCED + v_face_mag);
#if defined(SINGLE_STAR_STARFORGE_DEFAULTS)
        dt_courant = 0.4 * (L_particle * All.cf_atime) / (C_LIGHT_CODE_REDUCED + v_face_mag);
#ifdef SINK_WIND_SPAWN
        if((cell[i].MaxSignalVel > 0.5 * C_LIGHT_CODE_REDUCED) || (pp[i].ID == All.SpawnedWindCellID && pp[i].Type == 0)) {dt_courant *= 0.5;}
#endif
#endif
#if defined(GALSF) && !defined(SINGLE_STAR_SINK_DYNAMICS) && defined(GALSF_FB_FIRE_STELLAREVOLUTION)
        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
            double dt_rt_diffusion = dt_prefac_diffusion * (L_particle * All.cf_atime) * (L_particle * All.cf_atime) / (MIN_REAL_NUMBER + rt_diffusion_coefficient(i, kf, cell));
            if((cell[i].Rad_E_gamma[kf] <= MIN_REAL_NUMBER) || (cell[i].Rad_E_gamma_Pred[kf] <= MIN_REAL_NUMBER) || (cell[i].Rad_E_gamma[kf] < 1.e-5 * pp[i].Mass * cell[i].InternalEnergy)) {dt_rt_diffusion = 1.e10 * dt_i;}
            dt_rad = DMIN(dt_rad, dt_rt_diffusion);
        }
        dt_rad = DMAX(dt_rad, dt_courant);
        if(All.ComovingIntegrationOn) {dt_courant = DMAX(dt_courant, DMIN(dt_rad, 1.e3 * dt_courant));}
#endif
        if(dt_courant < dt_rad) {dt_rad = dt_courant;}
    }
#endif /* RT_M1 || RT_LOCALRAYGRID */
#if defined(RT_CHEM_PHOTOION) && defined(RT_TIMESTEP_LIMIT_RECOMBINATION)
    {
        double ne_cgs = (cell[i].Density * All.cf_a3inv * UNIT_DENSITY_IN_NHCGS);
        double dt_recombination = All.CourantFac * (3.3e12 / ne_cgs) / UNIT_TIME_IN_CGS;
        double dt_change = 1.e10 * dt_i;
        if((cell[i].Rad_E_gamma[RT_FREQ_BIN_H0] > 0) && (fabs(cell[i].Dt_Rad_E_gamma[RT_FREQ_BIN_H0]) > 0)) {
            dt_change = cell[i].Rad_E_gamma[RT_FREQ_BIN_H0] / fabs(cell[i].Dt_Rad_E_gamma[RT_FREQ_BIN_H0]);
        }
        dt_recombination = DMIN(DMAX(dt_recombination, dt_change), DMAX(dt_courant, dt_rad));
        if(dt_recombination < dt_rad) {dt_rad = dt_recombination;}
    }
#endif
    (void)csnd; (void)dt_prefac_diffusion;
    tdt_now = DMIN(tdt_now, dt_rad);
#endif /* RADTRANSFER */
    return tdt_now;
}

/* These views are live from the first timestep calculation to the last
 * stride exchange. Device work and staging use the same ordered stream. */
static struct {
    double *dt = nullptr;
    double *slot_tdt = nullptr;
    int *need = nullptr;
    int *next_stride = nullptr;
    int *send_slots = nullptr;
    int *halo = nullptr;
    int *host_result = nullptr;
    uint64_t stamp = 0;
    bool stride_pending = false;
    int rows = 0, slots = 0, sends = 0, ghosts = 0, ghost_base = 0, sweeps = 0;
} g_level_device;

void transport_level_gpu_end(const int *neighbors, int64_t pairs)
{
    if(g_level_device.rows == 0) {return;}
    transport_subcycle_gpu_finish_setup();
    g_transport_level_gpu_active = false;
    if(g_level_device.stride_pending) {
        hydro_substep_release_fence_checked("tsub_level_release", "transport_level_gpu_end");
    }
    g_level_device = {};
    if(hydro_substep_dev_csr_pool_bytes() > GIZMO_SUBSTEP_CSR_RETAIN_CAP_BYTES && g_substep_level_scratch) {
        gizmo_gpu_free_device_unfenced(g_substep_level_scratch);
        g_substep_level_scratch = nullptr;
        g_substep_level_scratch_capacity = 0;
    }
    g_substep_uploaded_neighbors = neighbors;
    g_substep_uploaded_pairs = pairs;
    g_substep_dev_pool_acquiring = 0;
}

static int transport_level_gpu_error(const char *reason)
{
    try { Kokkos::fence("tsub_level_recover"); }
    catch(...) {
        gizmo_fatal_hard_exit_reviewed(90009003, "transport level recovery fence failed",
                                      __FILE__, __LINE__, __FUNCTION__);
    }
    gizmo_request_controlled_stop(7716, reason, __FILE__, __LINE__, __FUNCTION__);
    return 0;
}

int transport_level_gpu_begin(const int *active, const int64_t *offsets, const int *neighbors,
                              int rows, int64_t pairs, int slots)
{
    hydro_substep_dev_cache_clear_uploaded_csr();
    if(rows <= 0 || slots <= 0
       || !gizmo_particle_storage_is_device_resident()
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, rows)) {return 0;}

    int sends = 0;
    const int *send_slots = ghost_get_send_home_idx(&sends);
    const int ghosts = ghost_get_num_ghosts(), ghost_base = ghost_get_num_local();
    const int gas_slots = N_gas + ghosts;
    const size_t row_int = (size_t)rows * sizeof(int);
    const size_t pair_bytes = (size_t)(pairs > 0 ? pairs : 1) * sizeof(int);
    const size_t offset_bytes = ((size_t)rows + 1) * sizeof(int64_t);
    const size_t stride_bytes = (size_t)slots * sizeof(uint64_t);
    const size_t send_bytes = (size_t)sends * sizeof(int);
    const size_t halo_bytes = (size_t)IMAX(sends, ghosts) * sizeof(int);
    const size_t tdt_bytes = pairs > gas_slots ? (size_t)gas_slots * sizeof(double) : 0;
    const bool grow_rows = !g_substep_dev_offsets || !g_substep_dev_active || g_substep_dev_csr_rows_cap < rows;
    const bool grow_pairs = !g_substep_dev_neighbors || g_substep_dev_csr_pairs_cap < pairs;
    const bool grow_strides = g_substep_level_stride_cap < slots;
    const size_t dt_bytes = 2 * (size_t)rows * sizeof(double);
    const size_t need_bytes = row_int + 3 * sizeof(int);
    const size_t scratch_bytes = dt_bytes + tdt_bytes + need_bytes + row_int + send_bytes + halo_bytes;
    const bool grow_scratch = g_substep_level_scratch_capacity < scratch_bytes;
    const size_t bytes = (grow_scratch ? scratch_bytes : 0)
        + (grow_rows ? offset_bytes + row_int : 0)
        + (grow_pairs ? pair_bytes : 0) + (grow_strides ? stride_bytes : 0);
    g_substep_dev_pool_acquiring = 1;  /* The headroom query can trim idle pools. */
    if(!gizmo_device_has_room(bytes, 0.5)) {
        g_substep_dev_pool_acquiring = 0;
        return 0;
    }
    g_level_device.rows = rows;
    g_level_device.slots = slots;
    g_level_device.sends = sends;
    g_level_device.ghosts = ghosts;
    g_level_device.ghost_base = ghost_base;
    if(grow_rows) {
        if(g_substep_dev_offsets) {gizmo_gpu_free_device_unfenced(g_substep_dev_offsets);}
        if(g_substep_dev_active) {gizmo_gpu_free_device_unfenced(g_substep_dev_active);}
        g_substep_dev_offsets = (int64_t *)gizmo_gpu_alloc_device(offset_bytes, "tsub_dev_offsets");
        g_substep_dev_offsets_have_starts = false;
        g_substep_dev_active = (int *)gizmo_gpu_alloc_device(row_int, "tsub_dev_active");
        g_substep_dev_csr_rows_cap = (g_substep_dev_offsets && g_substep_dev_active) ? rows : 0;
    }
    if(grow_pairs) {
        if(g_substep_dev_neighbors) {gizmo_gpu_free_device_unfenced(g_substep_dev_neighbors);}
        g_substep_dev_neighbors = (int *)gizmo_gpu_alloc_device(pair_bytes, "tsub_dev_neighbors");
        g_substep_dev_csr_pairs_cap = g_substep_dev_neighbors ? pairs : 0;
    }
    if(grow_strides) {
        if(g_substep_level_stride) {gizmo_gpu_free_device_unfenced(g_substep_level_stride);}
        g_substep_level_stride = (uint64_t *)gizmo_gpu_alloc_device(stride_bytes, "tsub_level_slot_stride");
        g_substep_level_stride_cap = g_substep_level_stride ? slots : 0;
        g_substep_level_generation = 0;
    }
    if(grow_scratch) {
        char *fresh = (char *)gizmo_gpu_alloc_device(scratch_bytes, "tsub_level_scratch");
        if(!fresh) {
            transport_level_gpu_end(nullptr, 0);
            return 0;
        }
        if(g_substep_level_scratch) {gizmo_gpu_free_device_unfenced(g_substep_level_scratch);}
        g_substep_level_scratch = fresh;
        g_substep_level_scratch_capacity = scratch_bytes;
    }
    /* The double arrays go first to preserve alignment for every row count. */
    char *scratch = g_substep_level_scratch;
    g_level_device.dt = (double *)scratch;
    scratch += dt_bytes;
    if(tdt_bytes) {g_level_device.slot_tdt = (double *)scratch;}
    scratch += tdt_bytes;
    g_level_device.need = (int *)scratch;
    scratch += need_bytes;
    g_level_device.next_stride = (int *)scratch;
    scratch += row_int;
    if(sends > 0) {g_level_device.send_slots = (int *)scratch;}
    scratch += send_bytes;
    if(halo_bytes) {g_level_device.halo = (int *)scratch;}
    const size_t host_count = std::max((size_t)IMAX(rows, ghosts), (size_t)sends + 1);
    if(host_count > g_substep_level_host_capacity) {
        /* Keep old pinned allocations until shutdown to avoid a HIP host-free
         * device sync. Doubling bounds the total capacity of retired buffers. */
        try {
            if(g_substep_level_host_result) {
                g_substep_level_retired_host_results.reserve(g_substep_level_retired_host_results.size() + 1);
            }
            const size_t capacity = std::max(host_count, 2 * g_substep_level_host_capacity);
            int *fresh = (int *)gizmo_gpu_alloc_pinned_host(capacity * sizeof(int), "tsub_level_host_stride");
            if(fresh) {
                if(g_substep_level_host_result) {
                    g_substep_level_retired_host_results.push_back(g_substep_level_host_result);
                }
                g_substep_level_host_result = fresh;
                g_substep_level_host_capacity = capacity;
            }
        } catch(const std::bad_alloc &) {}
    }
    if(host_count <= g_substep_level_host_capacity) {g_level_device.host_result = g_substep_level_host_result;}
    if(!g_substep_dev_csr_rows_cap || !g_substep_dev_neighbors || !g_substep_level_stride
       || !g_level_device.host_result) {
        transport_level_gpu_end(nullptr, 0);
        return 0;
    }
    const struct gizmo_gpu_copy_region regions[] = {
        {g_substep_dev_active, active, row_int},
        {g_substep_dev_offsets, offsets, offset_bytes},
        {g_substep_dev_neighbors, neighbors, (size_t)pairs * sizeof(int)},
        {g_level_device.send_slots, send_slots, send_bytes}
    };
    const int n_regions = sends > 0 ? 4 : 3;
    if(!gizmo_gpu_copy_to_device_staged_batch(regions, n_regions)) {
        transport_level_gpu_end(nullptr, 0);
        return 0;
    }
    g_transport_setup_pending = false;  /* The CSR upload drained any Tier-2 unpack. */
    ghost_plan_device_recv_fenced();
    const bool reset_stamps = (++g_substep_level_generation == 0 || g_substep_level_generation == 1);
    if(g_substep_level_generation == 0) {g_substep_level_generation = 1;}
    g_level_device.stamp = (uint64_t)g_substep_level_generation << 32;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        const int *d_active = g_substep_dev_active;
        double *dt = g_level_device.dt;
        struct particle_data *p = P;
        struct gas_cell_data *c = CellP;
        Kokkos::DefaultExecutionSpace exec;
        if(reset_stamps) {
            using StampView = Kokkos::View<uint64_t *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
            Kokkos::deep_copy(exec, StampView(g_substep_level_stride, (size_t)g_substep_level_stride_cap), uint64_t(0));
        }
        Kokkos::parallel_for("tsub_level_own_step", Kokkos::RangePolicy<>(exec, 0, rows),
            KOKKOS_LAMBDA(int aa) {
                const int i = d_active[aa];
                const double dt_i = get_particle_timestep_in_physical(i, p);
                dt[aa] = dt_i;
                const double own = tsub_own_step_device(i, dt_i, p, c);
                dt[rows + aa] = own;
                c[i].Transport_Dt_Subcycle = own;
            });
        g_transport_setup_pending = true;
        g_transport_level_gpu_active = true;
    } catch(...) {
        transport_level_gpu_error("transport level own timestep failed");
        transport_level_gpu_end(nullptr, 0);
        return 0;
    }
    return 1;
}

int transport_level_gpu_copy_steps(double *hydro_dt, double *own_dt)
{
    const int rows = g_level_device.rows;
    const size_t bytes = (size_t)rows * sizeof(double);
    return gizmo_gpu_copy_from_device_staged(hydro_dt, g_level_device.dt, bytes)
        && gizmo_gpu_copy_from_device_staged(own_dt, g_level_device.dt + rows, bytes);
}

int transport_level_gpu_needs(int n_cap, int *max_need)
{
    const int rows = g_level_device.rows, ngas = N_gas;
    const int ghost_base = g_level_device.ghost_base, nghost = g_level_device.ghosts;
    const int ghost_end = ghost_base + nghost;
    const int *neighbors = g_substep_dev_neighbors;
    const int64_t *offsets = g_substep_dev_offsets;
    const double *dt = g_level_device.dt;
    double *slot_tdt = g_level_device.slot_tdt;
    const struct particle_data *p = P;
    const struct gas_cell_data *c = CellP;
    int *need = g_level_device.need;
    int local_max = 1;
    try {
        Kokkos::DefaultExecutionSpace exec;
        if(slot_tdt) {
            Kokkos::parallel_for("tsub_level_gather_tdt", Kokkos::RangePolicy<>(exec, 0, ngas + nghost),
                KOKKOS_LAMBDA(int q) {
                    const int s = (q < ngas) ? q : ghost_base + q - ngas;
                    slot_tdt[q] = p[s].Type == 0 ? (double)c[s].Transport_Dt_Subcycle : 0.0;
                });
        }
        Kokkos::parallel_reduce("tsub_level_need", Kokkos::RangePolicy<>(exec, 0, rows),
            KOKKOS_LAMBDA(int aa, int &maximum) {
                double tdt = dt[rows + aa];
                for(int64_t q = offsets[aa]; q < offsets[aa + 1]; q++) {
                    const int j = neighbors[q];
                    const double cj = slot_tdt
                        ? (j < ngas ? slot_tdt[j] : (j >= ghost_base && j < ghost_end ? slot_tdt[ngas + j - ghost_base] : 0.0))
                        : (p[j].Type == 0 ? (double)c[j].Transport_Dt_Subcycle : 0.0);
                    if(cj > 0.0) {tdt = DMIN(tdt, cj);}
                }
                const int n = transport_subcycle_need(dt[aa], tdt, n_cap);
                need[aa] = n;
                if(n > maximum) {maximum = n;}
            }, Kokkos::Max<int>(local_max));
        g_transport_setup_pending = false;
        ghost_plan_device_recv_fenced();
    } catch(...) {return transport_level_gpu_error("transport level need reduction failed");}
    if(gizmo_gpu_check_last_error("tsub_level_need", rows)) {return 0;}
    *max_need = local_max;
    return 1;
}

int transport_level_gpu_init_strides(int n_sub, int sentinel, int sweeps)
{
    g_level_device.sweeps = sweeps;
    const int rows = g_level_device.rows;
    const int *active = g_substep_dev_active, *need = g_level_device.need;
    uint64_t *strides = g_substep_level_stride;
    const uint64_t stamp = g_level_device.stamp;
    try {
        g_level_device.stride_pending = true;
        Kokkos::parallel_for("tsub_level_init_stride", rows, KOKKOS_LAMBDA(int aa) {
            const int n = need[aa];
            int stride = sentinel;
            if(n > 1) {
                stride = 1;
                while(2LL * stride * n <= n_sub) {stride <<= 1;}
            }
            strides[active[aa]] = stamp | (uint32_t)stride;
        });
    } catch(...) {return transport_level_gpu_error("transport level stride initialization failed");}
    return 1;
}

int transport_level_gpu_export_strides(const int *slots, int *host_strides, bool all_rows)
{
    const int n = all_rows ? g_level_device.rows : g_level_device.sends;
    if(n == 0) {return 1;}
    const int *d_slots = all_rows ? g_substep_dev_active : g_level_device.send_slots;
    int *out = all_rows ? g_level_device.next_stride : g_level_device.halo;
    int *host = g_level_device.host_result;
    const uint64_t *strides = g_substep_level_stride;
    const uint64_t stamp = g_level_device.stamp;
    const int span = g_level_device.slots;
    try {
        Kokkos::DefaultExecutionSpace exec;
        Kokkos::parallel_for("tsub_level_gather_stride", Kokkos::RangePolicy<>(exec, 0, n),
            KOKKOS_LAMBDA(int q) {
                const int j = d_slots[q];
                const uint64_t tagged = (j >= 0 && j < span) ? strides[j] : 0;
                out[q] = (tagged >> 32) == (stamp >> 32) ? (uint32_t)tagged : 0;
            });
        using Host = Kokkos::View<int *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
        using Device = Kokkos::View<const int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
        Kokkos::deep_copy(exec, Host(host, (size_t)n), Device(out, (size_t)n));
        exec.fence("tsub_level_publish_stride");
        g_level_device.stride_pending = false;
    } catch(...) {return transport_level_gpu_error("transport level stride export failed");}
    /* Export provenance can repeat a sending slot once per peer. */
    for(int q = 0; q < n; q++) {
        if(slots[q] >= 0 && slots[q] < span) {host_strides[slots[q]] = host[q];}
    }
    return 1;
}

int transport_level_gpu_smooth(int *host_strides, const int *send_slots, int *changed)
{
    const int rows = g_level_device.rows, ng = g_level_device.ghosts, gb = g_level_device.ghost_base;
    const int sends = g_level_device.sends;
    const int *active = g_substep_dev_active, *neighbors = g_substep_dev_neighbors;
    const int *d_send_slots = g_level_device.send_slots;
    const int64_t *offsets = g_substep_dev_offsets;
    int *next = g_level_device.next_stride, *halo = g_level_device.halo;
    int *host = g_level_device.host_result, *flags = g_level_device.need + rows;
    uint64_t *strides = g_substep_level_stride;
    const uint64_t stamp = g_level_device.stamp;
    const int span = g_level_device.slots;
    using Host = Kokkos::View<int *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    using Device = Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    using DeviceScalar = Kokkos::View<int, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    try {
        Kokkos::DefaultExecutionSpace exec;
        g_level_device.stride_pending = true;
        if(ng > 0) {
            memcpy(host, host_strides + gb, (size_t)ng * sizeof(int));
            Kokkos::deep_copy(exec, Device(halo, (size_t)ng), Host(host, (size_t)ng));
            Kokkos::parallel_for("tsub_level_import_stride", Kokkos::RangePolicy<>(exec, 0, ng),
                KOKKOS_LAMBDA(int q) {strides[gb + q] = stamp | (uint32_t)halo[q];});
        }
        /* A constraint propagated along d edges is at least 2^d. Once
         * 2^d reaches the sentinel, longer paths cannot lower any stride.
         * Two device flags let later sweeps skip scanning pairs after local
         * convergence. The first flag is also the rank's MPI change vote. */
        const int *previous = nullptr;
        for(int iter = 0; iter < g_level_device.sweeps; iter++) {
            int *current = flags + (iter == 0 ? 0 : 1 + iter % 2);
            const int *prior = previous;
            DeviceScalar changed_count(current);
            Kokkos::parallel_reduce("tsub_level_stride_min", Kokkos::RangePolicy<>(exec, 0, rows),
                KOKKOS_LAMBDA(int aa, int &count) {
                    if(prior && *prior == 0) {return;}
                    const int cur = (uint32_t)strides[active[aa]];
                    int stride = cur;
                    for(int64_t q = offsets[aa]; q < offsets[aa + 1]; q++) {
                        const int j = neighbors[q];
                        const uint64_t tagged = (j >= 0 && j < span) ? strides[j] : 0;
                        const int k = (tagged >> 32) == (stamp >> 32) ? (uint32_t)tagged : 0;
                        if(k > 0 && stride > 2LL * k) {stride = 2 * k;}
                    }
                    next[aa] = stride;
                    count += (stride != cur);
                }, changed_count);
            Kokkos::parallel_for("tsub_level_commit_stride", Kokkos::RangePolicy<>(exec, 0, rows),
                KOKKOS_LAMBDA(int aa) {
                    if(*current) {strides[active[aa]] = stamp | (uint32_t)next[aa];}
                });
            previous = current;
        }
        if(sends > 0) {
            Kokkos::parallel_for("tsub_level_gather_boundary_stride", Kokkos::RangePolicy<>(exec, 0, sends),
                KOKKOS_LAMBDA(int q) {
                    const int j = d_send_slots[q];
                    const uint64_t tagged = (j >= 0 && j < span) ? strides[j] : 0;
                    halo[q] = (tagged >> 32) == (stamp >> 32) ? (uint32_t)tagged : 0;
                });
            Kokkos::deep_copy(exec, Host(host + 1, (size_t)sends), Device(halo, (size_t)sends));
        }
        Kokkos::deep_copy(exec, Host(host, 1), Device(flags, 1));
        exec.fence("tsub_level_smooth_boundary");
        g_level_device.stride_pending = false;
    } catch(...) {return transport_level_gpu_error("transport level stride smoothing failed");}
    if(gizmo_gpu_check_last_error("tsub_level_stride_min", rows)) {return 0;}
    *changed = (host[0] != 0);
    if(*changed) {
        for(int q = 0; q < sends; q++) {
            if(send_slots[q] >= 0 && send_slots[q] < span) {host_strides[send_slots[q]] = host[q + 1];}
        }
    }
    return 1;
}
#endif /* TRANSPORT_SUBCYCLE_CELL_LEVELS */
#else
extern "C" int hydro_substep_dev_pool_trim_if_idle(void) {return 0;}
#endif /* TRANSPORT_SUBCYCLE */

extern "C" int gizmo_gpu_fill_iota(int *d_out, int n, int base, bool fence)
{
    if(n <= 0 || !d_out) {return 1;}
    if(gizmo_gpu_default_space_is_host() != 0) {
        for(int k = 0; k < n; k++) {d_out[k] = base + k;}
        return 1;
    }
    try {
        Kokkos::parallel_for("gizmo_gpu_fill_iota", Kokkos::RangePolicy<>(0, n),
            KOKKOS_LAMBDA(const int k) {
                d_out[k] = base + k;
            });
        if(fence) {Kokkos::fence("gizmo_gpu_fill_iota_fence");}
        if(gizmo_gpu_check_last_error("gizmo_gpu_fill_iota", n, 0)) {return 0;}
    } catch(...) {
        try { Kokkos::fence("gizmo_gpu_fill_iota_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "gizmo_gpu_fill_iota: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        return 0;
    }
    return 1;
}

extern "C" int gizmo_gpu_send_list_any_behind(const int *home_idx, int n_slots, integertime t_now, int *any_behind_out)
{
    if(gizmo_particle_storage_is_device_resident() == 0
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n_slots)
       || n_slots <= 0 || !home_idx || !any_behind_out) {
        return 0;
    }
    const size_t idx_b = (size_t)n_slots * sizeof(int);
    if(!gizmo_device_has_room(idx_b, 0.5)) {return 0;}
    int *d_idx = (int *) gizmo_gpu_alloc_device(idx_b, "gx_cert_idx");
    if(!d_idx) {return 0;}
    bool ok = gizmo_gpu_copy_to_device_staged(d_idx, home_idx, idx_b) != 0;
    int any_beh = 0;
    if(ok) {
        try {
            const struct particle_data *P_d = P;
            const int num_part_k = NumPart;
            const integertime t_k = t_now;
            Kokkos::parallel_reduce("gx_send_list_any_behind", Kokkos::RangePolicy<>(0, n_slots),
                KOKKOS_LAMBDA(const int k, int &l_beh) {
                    const int j = d_idx[k];
                    if(j >= 0 && j < num_part_k && P_d[j].Ti_current != t_k) {l_beh |= 1;}
                }, Kokkos::BOr<int>(any_beh));
            if(gizmo_gpu_check_last_error("gx_send_list_any_behind", n_slots, 0)) {ok = false;}
        } catch(...) {
            try { Kokkos::fence("gx_send_list_any_behind_recover"); }
            catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "gizmo_gpu_send_list_any_behind: recovery fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            ok = false;
        }
    }
    gizmo_gpu_free_device_unfenced(d_idx);
    if(ok) {*any_behind_out = any_beh;}
    return ok ? 1 : 0;
}

extern "C" int gizmo_gpu_classify_corridor_slots(const int *send_home_idx, int send_count,
                                                 int num_local, int num_ghosts,
                                                 unsigned char *send_cls_out, unsigned char *recv_cls_out,
                                                 int *bad_out)
{
    const int sc = (send_count > 0) ? send_count : 0;
    const int rc = (num_ghosts > 0) ? num_ghosts : 0;
    const int64_t n_tot64 = (int64_t)sc + (int64_t)rc;
    if(gizmo_particle_storage_is_device_resident() == 0
       || n_tot64 <= 0 || n_tot64 > (int64_t)INT_MAX
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (int)n_tot64)
       || !bad_out || (sc > 0 && (!send_home_idx || !send_cls_out))
       || (rc > 0 && !recv_cls_out)) {
        return 0;
    }
    const int n_tot = (int)n_tot64;
    static_assert(TIMEBINS <= 64, "TimeBinActive bitmask requires TIMEBINS <= 64");
    uint64_t tb_active_mask = 0ULL;
    for(int b = 0; b < TIMEBINS; b++) {
        if(TimeBinActive[b]) {tb_active_mask |= (1ULL << b);}
    }
    const size_t sidx_b = (sc > 0) ? ((size_t)sc * sizeof(int)) : 0;
    const size_t cls_b  = (size_t)n_tot * sizeof(unsigned char);
    if(!gizmo_device_has_room(sidx_b + cls_b, 0.5)) {return 0;}
    int *d_sidx = (sc > 0) ? (int *) gizmo_gpu_alloc_device(sidx_b, "gx_corr_sidx") : nullptr;
    unsigned char *d_cls = (unsigned char *) gizmo_gpu_alloc_device(cls_b, "gx_corr_cls");
    if((sc > 0 && !d_sidx) || !d_cls) {
        if(d_cls)  {gizmo_gpu_free_device_unfenced(d_cls);}
        if(d_sidx) {gizmo_gpu_free_device_unfenced(d_sidx);}
        return 0;
    }
    bool ok = true;
    if(sc > 0 && !gizmo_gpu_copy_to_device_staged(d_sidx, send_home_idx, sidx_b)) {ok = false;}
    int any_bad = 0;
    if(ok) {
        try {
            const struct particle_data *P_d = P;
            const int num_local_k = num_local;
            const int npart_tot_k = NumPart;
            const uint64_t tb_mask = tb_active_mask;
            Kokkos::parallel_reduce("gx_corridor_classify_slots", Kokkos::RangePolicy<>(0, n_tot),
                KOKKOS_LAMBDA(const int q, int &l_bad) {
                    if(q < sc) {
                        const int j = d_sidx[q];
                        if(j < 0 || j >= num_local_k) {d_cls[q] = (unsigned char)255; l_bad |= 1; return;}
                        if(P_d[j].Type != 0) {d_cls[q] = (unsigned char)2; return;}
                        const int tb = (int)P_d[j].TimeBin;
                        if(tb < 0 || tb >= TIMEBINS) {d_cls[q] = (unsigned char)255; l_bad |= 1; return;}
                        d_cls[q] = (((tb_mask >> tb) & 1ULL) != 0ULL) ? (unsigned char)0 : (unsigned char)1;
                    } else {
                        const int g = num_local_k + (q - sc);
                        if(g < 0 || g >= npart_tot_k) {d_cls[q] = (unsigned char)255; l_bad |= 1; return;}
                        if(P_d[g].Type != 0) {d_cls[q] = (unsigned char)2; return;}
                        const int tb = (int)P_d[g].TimeBin;
                        if(tb < 0 || tb >= TIMEBINS) {d_cls[q] = (unsigned char)255; l_bad |= 1; return;}
                        d_cls[q] = (((tb_mask >> tb) & 1ULL) != 0ULL) ? (unsigned char)0 : (unsigned char)1;
                    }
                }, Kokkos::BOr<int>(any_bad));
            if(gizmo_gpu_check_last_error("gx_corridor_classify_slots", n_tot, 0)) {ok = false;}
        } catch(...) {
            try { Kokkos::fence("gx_corridor_classify_recover"); }
            catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "gizmo_gpu_classify_corridor_slots: recovery fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            ok = false;
        }
    }
    if(ok && sc > 0 && !gizmo_gpu_copy_from_device_staged(send_cls_out, d_cls, (size_t)sc)) {ok = false;}
    if(ok && rc > 0 && !gizmo_gpu_copy_from_device_staged(recv_cls_out, d_cls + sc, (size_t)rc)) {ok = false;}
    gizmo_gpu_free_device_unfenced(d_cls);
    if(d_sidx) {gizmo_gpu_free_device_unfenced(d_sidx);}
    if(ok) {*bad_out = any_bad;}
    return ok ? 1 : 0;
}

static KOKKOS_INLINE_FUNCTION int gx_query_nonfinite_dev(double v)
{
    unsigned long long b = 0;
    memcpy(&b, &v, sizeof(b));
    return (((b >> 52) & 0x7ffULL) == 0x7ffULL) ? 1 : 0;
}

namespace {
struct GxQbuildDevPool {
    int *d_act = nullptr;
    size_t act_cap = 0;
    int *d_pos = nullptr;
    size_t pos_cap = 0;
    struct gx_query_t *d_q = nullptr;
    size_t q_cap = 0;
    struct GxTopFilterNode *d_top = nullptr;
    size_t top_cap = 0;
    int in_use = 0;
    int closed = 0;
};
static GxQbuildDevPool g_gx_qbuild_pool;

static void gx_qbuild_pool_free_unfenced(void)
{
    if(g_gx_qbuild_pool.d_top) {gizmo_gpu_free_device_unfenced(g_gx_qbuild_pool.d_top); g_gx_qbuild_pool.d_top = nullptr; g_gx_qbuild_pool.top_cap = 0;}
    if(g_gx_qbuild_pool.d_q)   {gizmo_gpu_free_device_unfenced(g_gx_qbuild_pool.d_q);   g_gx_qbuild_pool.d_q = nullptr;   g_gx_qbuild_pool.q_cap = 0;}
    if(g_gx_qbuild_pool.d_pos) {gizmo_gpu_free_device_unfenced(g_gx_qbuild_pool.d_pos); g_gx_qbuild_pool.d_pos = nullptr; g_gx_qbuild_pool.pos_cap = 0;}
    if(g_gx_qbuild_pool.d_act) {gizmo_gpu_free_device_unfenced(g_gx_qbuild_pool.d_act); g_gx_qbuild_pool.d_act = nullptr; g_gx_qbuild_pool.act_cap = 0;}
}
} /* anonymous namespace */

extern "C" int gx_qbuild_pool_trim_if_idle(void)
{
    if(g_gx_qbuild_pool.in_use) {return 0;}
    if(!g_gx_qbuild_pool.d_act && !g_gx_qbuild_pool.d_pos && !g_gx_qbuild_pool.d_q && !g_gx_qbuild_pool.d_top) {return 0;}
    try { Kokkos::DefaultExecutionSpace().fence("gx_qbuild_pool_trim"); }
    catch(...) { return 0; }
    gx_qbuild_pool_free_unfenced();
    return 1;
}

extern "C" void gx_qbuild_pool_release(void)
{
    g_gx_qbuild_pool.closed = 1;
    gx_qbuild_pool_free_unfenced();
}

extern "C" int gizmo_gpu_build_queries_from_active(const int *active_list, int n_act,
                                                   unsigned int request_mask, double safety_factor,
                                                   struct gx_query_t **queries_out, int *n_queries_out,
                                                   int *q_bad_out,
                                                   const struct GxTopFilterNode *top_nodes,
                                                   int n_top_nodes,
                                                   double srm_root_half_len)
{
    if(gizmo_particle_storage_is_device_resident() == 0
       || n_act <= 0 || !active_list || !queries_out || !n_queries_out || !q_bad_out
       || g_gx_qbuild_pool.closed || g_gx_qbuild_pool.in_use
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long)n_act)) {
        return 0;
    }
    struct InUseGuard {
        int &f;
        explicit InUseGuard(int &flag) : f(flag) {f = 1;}
        ~InUseGuard() {f = 0;}
    } use_guard(g_gx_qbuild_pool.in_use);

    const size_t want_act = (size_t)n_act;
    const size_t act_b = want_act * sizeof(int);
    size_t add_b = 0;
    if(want_act > g_gx_qbuild_pool.act_cap) {add_b += act_b;}
    if(want_act > g_gx_qbuild_pool.pos_cap) {add_b += act_b;}
    if(add_b > 0 && !gizmo_device_has_room(add_b, 0.5)) {return 0;}
    if(want_act > g_gx_qbuild_pool.act_cap) {
        size_t grow = (g_gx_qbuild_pool.act_cap > 0 && want_act < g_gx_qbuild_pool.act_cap * 2)
                      ? (g_gx_qbuild_pool.act_cap * 2) : want_act;
        int *na = (int *) gizmo_gpu_alloc_device(grow * sizeof(int), "gx_qbuild_act");
        if(!na && grow > want_act) {grow = want_act; na = (int *) gizmo_gpu_alloc_device(grow * sizeof(int), "gx_qbuild_act");}
        if(!na) {return 0;}
        if(g_gx_qbuild_pool.d_act) {gizmo_gpu_free_device_unfenced(g_gx_qbuild_pool.d_act);}
        g_gx_qbuild_pool.d_act = na;
        g_gx_qbuild_pool.act_cap = grow;
    }
    if(want_act > g_gx_qbuild_pool.pos_cap) {
        size_t grow = (g_gx_qbuild_pool.pos_cap > 0 && want_act < g_gx_qbuild_pool.pos_cap * 2)
                      ? (g_gx_qbuild_pool.pos_cap * 2) : want_act;
        int *np = (int *) gizmo_gpu_alloc_device(grow * sizeof(int), "gx_qbuild_pos");
        if(!np && grow > want_act) {grow = want_act; np = (int *) gizmo_gpu_alloc_device(grow * sizeof(int), "gx_qbuild_pos");}
        if(!np) {return 0;}
        if(g_gx_qbuild_pool.d_pos) {gizmo_gpu_free_device_unfenced(g_gx_qbuild_pool.d_pos);}
        g_gx_qbuild_pool.d_pos = np;
        g_gx_qbuild_pool.pos_cap = grow;
    }
    int *d_act = g_gx_qbuild_pool.d_act;
    int *d_pos = g_gx_qbuild_pool.d_pos;
    bool ok = gizmo_gpu_copy_to_device_staged(d_act, active_list, act_b) != 0;
    const struct GxTopFilterNode *d_top_ptr = nullptr;
    int n_top_k = 0;
    if(ok && top_nodes != nullptr && n_top_nodes > 0) {
        const size_t want_top = (size_t)n_top_nodes;
        if(want_top > g_gx_qbuild_pool.top_cap) {
            if(gizmo_device_has_room(want_top * sizeof(struct GxTopFilterNode), 0.5)) {
                size_t grow = (g_gx_qbuild_pool.top_cap > 0 && want_top < g_gx_qbuild_pool.top_cap * 2)
                              ? (g_gx_qbuild_pool.top_cap * 2) : want_top;
                struct GxTopFilterNode *nt = (struct GxTopFilterNode *)
                    gizmo_gpu_alloc_device(grow * sizeof(struct GxTopFilterNode), "gx_qbuild_top");
                if(!nt && grow > want_top) {
                    grow = want_top;
                    nt = (struct GxTopFilterNode *)
                        gizmo_gpu_alloc_device(grow * sizeof(struct GxTopFilterNode), "gx_qbuild_top");
                }
                if(nt) {
                    if(g_gx_qbuild_pool.d_top) {gizmo_gpu_free_device_unfenced(g_gx_qbuild_pool.d_top);}
                    g_gx_qbuild_pool.d_top = nt;
                    g_gx_qbuild_pool.top_cap = grow;
                }
            }
        }
        if(g_gx_qbuild_pool.d_top && g_gx_qbuild_pool.top_cap >= want_top
           && gizmo_gpu_copy_to_device_staged(g_gx_qbuild_pool.d_top, top_nodes, want_top * sizeof(struct GxTopFilterNode)) != 0) {
            GIZMO_GPU_ENSURE_ALL_FRESH();
            d_top_ptr = g_gx_qbuild_pool.d_top;
            n_top_k = n_top_nodes;
        }
    }
    int n_q = 0;
    const struct particle_data *P_d = P;
    const int num_part_k = NumPart;
    const unsigned int req_mask = request_mask;
    const double sf_scan = safety_factor;
    const double srm_root_lim = (srm_root_half_len > 0.0) ? (srm_root_half_len * (1.0 - 1.0e-9)) : 0.0;
    if(ok) {
        try {
            Kokkos::parallel_scan("gx_query_scan_active", Kokkos::RangePolicy<>(0, n_act),
                KOKKOS_LAMBDA(const int k, int &update, const bool final_pass) {
                    const int i = d_act[k];
                    int pass = 0;
                    if(i >= 0 && i < num_part_k && P_d[i].Mass > 0) {
                        const int pt = (int)P_d[i].Type;
                        if(pt >= 0 && pt < 6 && ((req_mask & (1u << (unsigned)pt)) != 0u)) {
                            if(d_top_ptr == nullptr || n_top_k <= 0) {
                                pass = 1;
                            } else {
                                const double px = (double)P_d[i].Pos[0];
                                const double py = (double)P_d[i].Pos[1];
                                const double pz = (double)P_d[i].Pos[2];
                                const double hq = (double)P_d[i].KernelRadius * sf_scan;
                                if(gx_query_nonfinite_dev(px) || gx_query_nonfinite_dev(py)
                                   || gx_query_nonfinite_dev(pz) || gx_query_nonfinite_dev(hq)) {
                                    pass = 1;
                                } else {
                                    if(srm_root_lim > 0.0) {
                                        const struct GxTopFilterNode &root = d_top_ptr[0];
                                        Vec3<double> dr = {{px - root.center[0], py - root.center[1], pz - root.center[2]}};
                                        nearest_xyz(dr);
                                        if(fabs(dr[0]) >= srm_root_lim || fabs(dr[1]) >= srm_root_lim || fabs(dr[2]) >= srm_root_lim) {
                                            pass = 1;
                                        }
                                    }
                                    int no = pass ? -1 : 0;
                                    while(no >= 0) {
                                        const struct GxTopFilterNode &nd = d_top_ptr[no];
                                        const double ro = (nd.sym_h > hq) ? nd.sym_h : hq;
                                        const double hb = 0.5 * nd.len + ro + 1.0e-12 * (nd.len + ro);
                                        Vec3<double> dv = {{px - nd.center[0], py - nd.center[1], pz - nd.center[2]}};
                                        nearest_xyz(dv);
                                        if(fabs(dv[0]) <= hb && fabs(dv[1]) <= hb && fabs(dv[2]) <= hb) {
                                            if(nd.is_remote) {pass = 1; break;}
                                            no = nd.nextnode;
                                        } else {
                                            no = nd.sibling;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if(final_pass) {d_pos[k] = pass ? update : -1;}
                    update += pass;
                }, n_q);
            if(gizmo_gpu_check_last_error("gx_query_scan_active", n_act, 0)) {ok = false;}
        } catch(...) {
            try { Kokkos::fence("gx_query_scan_recover"); }
            catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "gizmo_gpu_build_queries_from_active: scan recovery fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            ok = false;
        }
    }
    if(!ok) {return 0;}
    struct gx_query_t *h_q = (struct gx_query_t *) malloc((size_t)(n_q > 0 ? n_q : 1) * sizeof(struct gx_query_t));
    if(!h_q) {return 0;}
    if(n_q == 0) {
        *queries_out = h_q;
        *n_queries_out = 0;
        *q_bad_out = -1;
        return 1;
    }
    const size_t want_q = (size_t)n_q;
    const size_t q_b = want_q * sizeof(struct gx_query_t);
    if(want_q > g_gx_qbuild_pool.q_cap) {
        if(!gizmo_device_has_room(q_b, 0.5)) {free(h_q); return 0;}
        size_t grow = (g_gx_qbuild_pool.q_cap > 0 && want_q < g_gx_qbuild_pool.q_cap * 2)
                      ? (g_gx_qbuild_pool.q_cap * 2) : want_q;
        struct gx_query_t *nq = (struct gx_query_t *) gizmo_gpu_alloc_device(grow * sizeof(struct gx_query_t), "gx_qbuild_out");
        if(!nq && grow > want_q) {grow = want_q; nq = (struct gx_query_t *) gizmo_gpu_alloc_device(grow * sizeof(struct gx_query_t), "gx_qbuild_out");}
        if(!nq) {free(h_q); return 0;}
        if(g_gx_qbuild_pool.d_q) {gizmo_gpu_free_device_unfenced(g_gx_qbuild_pool.d_q);}
        g_gx_qbuild_pool.d_q = nq;
        g_gx_qbuild_pool.q_cap = grow;
    }
    struct gx_query_t *d_q = g_gx_qbuild_pool.d_q;
    int any_nonfin = 0;
    const double sf = safety_factor;
    try {
        Kokkos::parallel_reduce("gx_query_fill_active", Kokkos::RangePolicy<>(0, n_act),
            KOKKOS_LAMBDA(const int k, int &l_nf) {
                const int q = d_pos[k];
                if(q < 0) {return;}
                const int i = d_act[k];
                struct gx_query_t rec;
                rec.pos[0] = (double)P_d[i].Pos[0];
                rec.pos[1] = (double)P_d[i].Pos[1];
                rec.pos[2] = (double)P_d[i].Pos[2];
                rec.h      = (double)P_d[i].KernelRadius * sf;
                rec.type   = (int)P_d[i].Type;
                rec._pad   = 0;
                d_q[q] = rec;
                if(gx_query_nonfinite_dev(rec.pos[0]) || gx_query_nonfinite_dev(rec.pos[1])
                   || gx_query_nonfinite_dev(rec.pos[2]) || gx_query_nonfinite_dev(rec.h)) {
                    l_nf |= 1;
                }
            }, Kokkos::BOr<int>(any_nonfin));
        if(gizmo_gpu_check_last_error("gx_query_fill_active", n_act, 0)) {ok = false;}
    } catch(...) {
        try { Kokkos::fence("gx_query_fill_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "gizmo_gpu_build_queries_from_active: fill recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        ok = false;
    }
    if(ok && !gizmo_gpu_copy_from_device_staged(h_q, d_q, q_b)) {ok = false;}
    if(!ok) {
        free(h_q);
        return 0;
    }
    int q_bad = -1;
    if(any_nonfin) {
        for(int q = 0; q < n_q; q++) {
            if(gx_query_nonfinite_dev(h_q[q].pos[0]) || gx_query_nonfinite_dev(h_q[q].pos[1])
               || gx_query_nonfinite_dev(h_q[q].pos[2]) || gx_query_nonfinite_dev(h_q[q].h)) {
                q_bad = q;
                break;
            }
        }
    }
    *queries_out = h_q;
    *n_queries_out = n_q;
    *q_bad_out = q_bad;
    return 1;
}

static int g_hydro_eval_last_call_had_wakeup = 1;
static const std::string g_hydro_eval_all_recover_lbl("hydro_eval_all_recover");

int hydro_evaluate_gpu_last_call_had_wakeup(void) {return g_hydro_eval_last_call_had_wakeup;}

static void hydro_copy_csr_neighbors(int *dst, const int *src, const int64_t *offsets,
                                     const int64_t *pair_starts, int rows, int64_t pairs)
{
    if(!pair_starts) {
        if(pairs > 0) {memcpy(dst, src, (size_t)pairs * sizeof(int));}
        return;
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, rows))
#endif
    for(int aa = 0; aa < rows; aa++) {
        const int64_t len = offsets[aa + 1] - offsets[aa];
        if(len > 0) {memcpy(dst + offsets[aa], src + pair_starts[aa], (size_t)len * sizeof(int));}
    }
}

#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
void hydro_substep_cached_launch_slice(const Kokkos::DefaultExecutionSpace &exec, int count,
                                       const int *row_map, const struct transport_level_rows klevels,
                                       const struct transport_substep_pair_geom *kgeom, int64_t kgeom_pairs)
{
    if(count <= 0) {return;}
    g_substep_dev_out_inflight = 1;
    const int64_t *offsets   = g_substep_dev_offsets;
    const int64_t *pair_starts = g_substep_dev_pair_starts;
    const int     *neighbors = g_substep_dev_neighbors;
    const int     *active    = g_substep_dev_active;
    struct transport_substep_cell_compact *cells = g_substep_dev_cells;
    struct transport_substep_out *kout_c = g_substep_dev_out;
    const double k_inv_a3inv = 1.0 / All.cf_a3inv;
    const double k_inv_atime = 1.0 / All.cf_atime;
    auto cached_body = KOKKOS_LAMBDA(int q) {
        const int aa = row_map ? row_map[q] : q;
        const int ii = active[aa];
        const struct transport_substep_cell_compact &ci = cells[ii];
        struct transport_substep_local local;
        local.Mass = ci.Mass;
        const bool valid_i = (local.Mass > 0 && ci.Density > 0);
        const double V_i = valid_i ? ((double)local.Mass / (double)ci.Density) : 0.0;
        const double V_i_phys = V_i * k_inv_a3inv;
        const double inv_V_i_phys = valid_i ? (All.cf_a3inv * (double)ci.Density / (double)local.Mass) : 0.0;
        local.dt_hydrostep_i = ci.dt_phys * (double)transport_level_span_of_row(klevels, aa);
#ifdef SHEARING_BOX
        local.Pos = ci.Pos;
#endif
        local.Vel = ci.VelPred;
#ifdef SINK_WIND_SPAWN
        local.ConditionNumber = ci.ConditionNumber;
#endif
        const double rho_i_phys = (double)ci.Density * All.cf_a3inv;
        for(int k = 0; k < N_RT_FREQ_BINS; k++) {
            local.Rad_E_gamma[k] = ci.Rad_E_gamma_Pred[k];
            local.RT_DiffusionCoeff[k] = ci.flux_limiter(k) * C_LIGHT_CODE_REDUCED
                / (1.e-45 + ci.Rad_Kappa[k] * rho_i_phys);
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
            local.ET[k] = ci.ET[k];
#endif
            local.Rad_Flux[k] = ci.Rad_Flux_Pred[k];
        }
#ifdef RT_INFRARED
        local.Radiation_Temperature = ci.Radiation_Temperature;
#endif
        struct transport_substep_out tout = {};
        if(valid_i) {
#if (NUMDIMS == 3)
            const double Particle_Size_i = cbrt(V_i) * All.cf_atime;
#elif (NUMDIMS == 2)
            const double Particle_Size_i = sqrt(V_i) * All.cf_atime;
#else
            const double Particle_Size_i = V_i * All.cf_atime;
#endif
            const int64_t pair_shift = pair_starts ? pair_starts[aa] - offsets[aa] : 0;
            for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++) {
                if(idx >= kgeom_pairs) {continue;}
                const struct transport_substep_pair_geom &g = kgeom[idx];
                if(!(g.Face_Area_Norm > 0.0)) {continue;}
                hydro_accumulate_neighbor_substep_cached(
                    local, tout, neighbors[idx + pair_shift], V_i, V_i_phys, inv_V_i_phys,
                    k_inv_a3inv, k_inv_atime, Particle_Size_i, g, cells, cells);
            }
        }
        kout_c[aa] = tout;
    };
#ifdef __HIPCC__
    Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::LaunchBounds<256, 2>> policy(exec, 0, count);
#else
    Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace> policy(exec, 0, count);
#endif
    Kokkos::parallel_for(g_substep_cached_kernel_lbl, policy, cached_body);
}
#endif

void hydro_evaluate_gpu(struct particle_data *P_host, struct gas_cell_data *CellP_host,
                        int num_total, int *active_indices_host, int num_active,
                        int64_t *csr_offsets_host, int *csr_neighbors_host, int64_t csr_total_pairs,
                        void *out_host_void, int substep_mode, double *substep_vsig,
                        struct transport_substep_pair_geom *substep_geom, int64_t substep_geom_pairs,
                        struct transport_level_rows levels, int direct_cellp_out, int run_on_host)
{
    const int64_t *host_pair_starts = nullptr;
#ifdef TRANSPORT_SUBCYCLE
    if(substep_mode != HYDRO_PAIR_HYDRO_PASS) {host_pair_starts = transport_subcycle_pair_starts();}
#endif
    const bool exec_on_host = (run_on_host != 0 && gizmo_gpu_default_space_is_host() == 0);
    if(!exec_on_host) {
        try {
            GIZMO_GPU_ENSURE_ALL_FRESH();
        } catch(...) {
            try {
                Kokkos::fence(g_hydro_eval_all_recover_lbl);
            } catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "hydro_evaluate_gpu: All-mirror sync recovery fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            gizmo_request_controlled_stop(7716,
                "hydro_evaluate_gpu: All-mirror synchronization failed",
                __FILE__, __LINE__, __FUNCTION__);
            return;
        }
    }
    g_hydro_eval_last_call_had_wakeup = 1;   /* conservative until this call confirms zero wakeups */
    struct hydro_data_out *out_host = (struct hydro_data_out *)out_host_void;
#if defined(HYDRO_PAIR_SUBSTEP_CACHED_GEOM) && defined(TRANSPORT_SUBCYCLE)
    const bool use_cached_kernel = (substep_mode == HYDRO_PAIR_SUBSTEP_LATER && substep_geom != nullptr && csr_total_pairs <= substep_geom_pairs);
#else
    const bool use_cached_kernel = false;
#endif
#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    const bool use_first_compact_kernel = (!exec_on_host
                                           && substep_mode == HYDRO_PAIR_SUBSTEP_FIRST
                                           && substep_vsig == nullptr
                                           && gizmo_gpu_default_space_is_host() == 0
                                           && g_substep_dev_csr_active
                                           && g_substep_dev_cells_active
                                           && g_substep_first_geom_active
                                           && g_substep_dev_cells_packed
                                           && num_active <= g_substep_dev_csr_rows
                                           && csr_total_pairs <= g_substep_dev_csr_pairs
                                           && num_active <= g_substep_dev_out_rows);
#else
    const bool use_first_compact_kernel = false;
#endif
    const bool use_direct_cellp = (direct_cellp_out != 0);
    const bool direct_cellp_allowed = use_cached_kernel || use_first_compact_kernel
        || (substep_mode != HYDRO_PAIR_HYDRO_PASS && (gizmo_particle_storage_device_reads_in_place() || exec_on_host));
    if(use_direct_cellp && !direct_cellp_allowed) {
        gizmo_request_controlled_stop(7716,
            "hydro_evaluate_gpu: direct_cellp_out requested without active cached-geometry or in-place substep kernel",
            __FILE__, __LINE__, __FUNCTION__);
        return;
    }
    if(!use_direct_cellp && out_host == nullptr && num_active > 0) {
        gizmo_request_controlled_stop(7716,
            "hydro_evaluate_gpu: null out_host on non-direct hydro evaluation path",
            __FILE__, __LINE__, __FUNCTION__);
        return;
    }

#ifdef TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM
    /* Fast path for sub-step 0 (HYDRO_PAIR_SUBSTEP_FIRST) under explicit M1 RT without CR:
     * computes exact face geometry + cached substep_geom + RT fluxes entirely in device HBM
     * without running the MHD Riemann solver over XNACK CellP. Only rows that actually touch
     * an inactive neighbor j (which can receive wakeups) run a sparse wakeup-only Riemann pass. */
    if(use_first_compact_kernel) {
        /* Pre-allocate all first-pass fence labels BEFORE any async wakeup fills, kernel
         * launch, or readbacks so OOM never frees in-flight buffers or throws during recovery. */
        std::string first_k_lbl, first_out_lbl, first_err_lbl;
        try {
            first_k_lbl.assign("hydro_substep_first_compact_kernel");
            first_out_lbl.assign("hydro_substep_first_out_dl");
            first_err_lbl.assign("hydro_substep_first_compact_recover");
        } catch(...) {
            gizmo_request_controlled_stop(90009001,
                "hydro_evaluate_gpu: could not allocate fence labels for first-pass compact pass",
                __FILE__, __LINE__, __FUNCTION__);
            hydro_substep_first_geom_release(false, /*already_fenced=*/false, /*free_dev_geom=*/true, /*free_wakeup=*/true);
            return;
        }
        auto fail_first_compact = [&](const char *msg) {
            try {
                Kokkos::fence(first_err_lbl);
            } catch(const std::exception &re) {
                char fmsg[256];
                snprintf(fmsg, sizeof(fmsg), "%s (recovery fence failed: %s)", msg, re.what());
                gizmo_fatal_hard_exit_reviewed(90009004, fmsg, __FILE__, __LINE__, __FUNCTION__);
            } catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009004, "hydro_substep_first_compact: recovery fence failed",
                                               __FILE__, __LINE__, __FUNCTION__);
            }
            gizmo_request_controlled_stop(90009001, msg, __FILE__, __LINE__, __FUNCTION__);
            hydro_substep_first_geom_release(false, /*already_fenced=*/true, /*free_dev_geom=*/true, /*free_wakeup=*/true);
        };
        auto finish_wakeup_cleanup = [&](bool force_free) {
            g_substep_first_wakeup_live = 0;
            g_substep_first_wakeup_inflight = 0;
            if(force_free || hydro_substep_first_wakeup_dev_bytes() > GIZMO_SUBSTEP_WAKEUP_RETAIN_CAP_BYTES) {
                hydro_substep_first_geom_release(false, /*already_fenced=*/true, /*free_dev_geom=*/false, /*free_wakeup=*/true);
            }
            if(g_substep_first_host_row_wakeup
               && (size_t)g_substep_first_host_row_wakeup_cap * sizeof(unsigned char) > GIZMO_SUBSTEP_WAKEUP_RETAIN_CAP_BYTES) {
                if(g_substep_first_host_row_wakeup_pinned) {gizmo_gpu_free_pinned_host(g_substep_first_host_row_wakeup);}
                else                                       {free(g_substep_first_host_row_wakeup);}
                g_substep_first_host_row_wakeup = nullptr;
                g_substep_first_host_row_wakeup_pinned = 0;
                g_substep_first_host_row_wakeup_cap = 0;
            }
        };
        int any_wakeup_host = 0;
        bool wakeup_all_rows_fallback = false;
        bool first_kernel_fenced = false;
        std::vector<int> wakeup_rows;
        if(num_active > 0) {
            const bool check_wakeup = (g_substep_first_any_inactive_local != 0);
            int *d_tb_active = g_substep_first_tb_active;
            unsigned char *d_row_wakeup = g_substep_first_row_wakeup;
            int *d_any_wakeup = g_substep_first_any_wakeup;
            if(check_wakeup) {
                memcpy(g_substep_first_host_tb, TimeBinActive, (size_t)TIMEBINS * sizeof(int));
            }

            const int64_t *offsets   = g_substep_dev_offsets;
            const int64_t *pair_starts = g_substep_dev_pair_starts;
            const int     *neighbors = g_substep_dev_neighbors;
            const int     *active    = g_substep_dev_active;
            struct transport_substep_cell_compact *cells = g_substep_dev_cells;
            const struct transport_substep_cell_geom *gcells = g_substep_dev_geom_cells;
            struct transport_substep_out *kout_c = g_substep_dev_out;
            struct transport_substep_pair_geom *kgeom = substep_geom;
            const int64_t kgeom_pairs = substep_geom_pairs;
            const struct transport_level_rows klevels = levels;
            const double k_inv_a3inv = 1.0 / All.cf_a3inv;
            const double k_inv_atime = 1.0 / All.cf_atime;
            const bool k_check_wakeup = check_wakeup;
            const int *kTimeBinActive = d_tb_active;
            unsigned char *k_row_wakeup = d_row_wakeup;
            int *k_any_wakeup = d_any_wakeup;

            auto first_body = KOKKOS_LAMBDA(int aa) {
                const int ii = active[aa];
                const struct transport_substep_cell_compact &ci = cells[ii];
                const struct transport_substep_cell_geom &gi = gcells[ii];
                struct transport_substep_local local;
                local.Mass = ci.Mass;
                const bool valid_i = (local.Mass > 0 && ci.Density > 0);
                const int64_t row_beg = offsets[aa], row_end = offsets[aa + 1];
                const int64_t pair_shift = pair_starts ? pair_starts[aa] - row_beg : 0;
                if(!valid_i) {
                    if(kgeom != nullptr) {
                        for(int64_t idx = row_beg; idx < row_end; idx++) {
                            if(idx < kgeom_pairs) {kgeom[idx].Face_Area_Norm = 0.0;}
                        }
                    }
                    struct transport_substep_out zero_out = {};
                    kout_c[aa] = zero_out;
                    return;
                }
                const double V_i = (double)local.Mass / (double)ci.Density;
                const double V_i_phys = V_i * k_inv_a3inv;
                const double inv_V_i_phys = All.cf_a3inv * (double)ci.Density / (double)local.Mass;
                local.dt_hydrostep_i = ci.dt_phys * (double)transport_level_span_of_row(klevels, aa);
#ifdef SHEARING_BOX
                local.Pos = ci.Pos;
#endif
                local.Vel = ci.VelPred;
#ifdef SINK_WIND_SPAWN
                local.ConditionNumber = ci.ConditionNumber;
#endif
                const double rho_i_phys = (double)ci.Density * All.cf_a3inv;
                for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                    local.Rad_E_gamma[k] = ci.Rad_E_gamma_Pred[k];
                    local.RT_DiffusionCoeff[k] = ci.flux_limiter(k) * C_LIGHT_CODE_REDUCED
                        / (1.e-45 + ci.Rad_Kappa[k] * rho_i_phys);
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                    local.ET[k] = ci.ET[k];
#endif
                    local.Rad_Flux[k] = ci.Rad_Flux_Pred[k];
                }
#ifdef RT_INFRARED
                local.Radiation_Temperature = ci.Radiation_Temperature;
#endif
#if (NUMDIMS == 3)
                const double Particle_Size_i = cbrt(V_i) * All.cf_atime;
#elif (NUMDIMS == 2)
                const double Particle_Size_i = sqrt(V_i) * All.cf_atime;
#else
                const double Particle_Size_i = V_i * All.cf_atime;
#endif
                const double h_i = gi.KernelRadius;
                const double h2_i = h_i * h_i;
                double hinv_i = 0.0, hinv3_i = 0.0, hinv4_i = 0.0;
                kernel_hinv(h_i, &hinv_i, &hinv3_i, &hinv4_i);
                const double cnumcrit2 = ((double)CONDITION_NUMBER_DANGER) * ((double)CONDITION_NUMBER_DANGER)
                                       - (double)gi.ConditionNumber * (double)gi.ConditionNumber;
                struct { SymmetricTensor2<MyDouble> NV_T; } face_local;
                face_local.NV_T = gi.NV_T;
                const Vec3<MyDouble> zero_pvel = {};

                struct transport_substep_out tout = {};
                int row_needs_wakeup = 0;
                for(int64_t idx = row_beg; idx < row_end; idx++) {
                    struct transport_substep_pair_geom *geom_slot =
                        (kgeom != nullptr && idx < kgeom_pairs) ? &kgeom[idx] : nullptr;
                    if(geom_slot) {geom_slot->Face_Area_Norm = 0.0;}
                    const int j = neighbors[idx + pair_shift];
                    const struct transport_substep_cell_compact &cj = cells[j];
                    const struct transport_substep_cell_geom &gj = gcells[j];
#ifdef HYDRO_MULTIFLUID
                    if(!same_lagrangian_fluid_id(gi.FluidType, gj.FluidType)) {continue;}
#endif
                    if(!(cj.Mass > 0 && cj.Density > 0)) {continue;}
#ifdef GALSF_SUBGRID_WINDS
                    if(gj.DelayTime > 0) {continue;}
#endif
                    struct kernel_hydra kernel;
                    kernel.dp = gi.Pos - gj.Pos;
                    nearest_xyz(kernel.dp);
                    const double r2 = kernel.dp.norm_sq();
                    const double h_j = gj.KernelRadius;
                    if((r2 >= h2_i) && (r2 >= h_j * h_j)) {continue;}
                    if(!(r2 > 0.0)) {continue;}
                    if(k_check_wakeup && !kTimeBinActive[(int)gj.TimeBin]) {row_needs_wakeup = 1;}

                    kernel.r = sqrt(r2);
                    const double rinv = 1.0 / kernel.r;
                    if(kernel.r < h_i) {
                        kernel_main(kernel.r * hinv_i, hinv3_i, hinv4_i, &kernel.wk_i, &kernel.dwk_i, 0);
                    } else {
                        kernel.wk_i = kernel.dwk_i = 0.0;
                    }
                    double hinv_j = 0.0, hinv3_j = 0.0, hinv4_j = 0.0;
                    kernel_hinv(h_j, &hinv_j, &hinv3_j, &hinv4_j);
                    if(kernel.r < h_j) {
                        kernel_main(kernel.r * hinv_j, hinv3_j, hinv4_j, &kernel.wk_j, &kernel.dwk_j, 0);
                    } else {
                        kernel.wk_j = kernel.dwk_j = 0.0;
                    }

                    const double V_j = (double)cj.Mass / (double)cj.Density;
#if (NUMDIMS == 3)
                    const double Particle_Size_j = cbrt(V_j) * All.cf_atime;
#elif (NUMDIMS == 2)
                    const double Particle_Size_j = sqrt(V_j) * All.cf_atime;
#else
                    const double Particle_Size_j = V_j * All.cf_atime;
#endif
                    Vec3<double> Face_Area_Vec = {};
                    double Face_Area_Norm = 0.0, Vi_inv_corr = 1.0, Vj_inv_corr = 1.0;
                    compute_finitevol_faces(face_local, gj, kernel, rinv, r2, V_i, V_j,
                                            Particle_Size_i, Particle_Size_j, cnumcrit2,
                                            Face_Area_Vec, Face_Area_Norm, Vi_inv_corr, Vj_inv_corr);
                    if(!(Face_Area_Norm > 0.0) || isnan(Face_Area_Norm)) {continue;}

                    Vec3<MyDouble> VelPred_j = cj.VelPred;
#ifdef SHEARING_BOX
                    NGB_SHEARBOX_BOUNDARY_VELCORR_(gi.Pos, gj.Pos, VelPred_j, -1);
#endif
                    const Vec3<double> n_unit = Face_Area_Vec / Face_Area_Norm;
                    const double face_vel_i = dot(local.Vel, n_unit) / All.cf_atime;
                    const double face_vel_j = dot(VelPred_j, n_unit) / All.cf_atime;
                    const double half_dfvel = 0.5 * fabs(face_vel_i - face_vel_j);

                    if(geom_slot) {
                        geom_slot->Face_Area_Vec[0] = Face_Area_Vec[0];
                        geom_slot->Face_Area_Vec[1] = Face_Area_Vec[1];
                        geom_slot->Face_Area_Vec[2] = Face_Area_Vec[2];
                        geom_slot->half_dfvel       = half_dfvel;
#ifndef HYDRO_PAIR_SUBSTEP_GEOM_RT_ONLY
                        geom_slot->vsig             = 0.0;
                        geom_slot->r                = kernel.r;
#endif
                        geom_slot->Particle_Size_j  = Particle_Size_j;
                        geom_slot->Face_Area_Norm   = Face_Area_Norm;
                    }

                    const double dt_hydrostep = DMAX((double)local.dt_hydrostep_i, cj.dt_phys) * All.Transport_Subcycle_dt_fraction;
                    const double inv_V_j = (double)cj.Density / (double)cj.Mass;
                    const double L_min = DMIN(Particle_Size_i, Particle_Size_j);
                    struct transport_pair_reciprocals pre;
                    pre.V_i_phys     = V_i_phys;
                    pre.V_j_phys     = V_j * k_inv_a3inv;
                    pre.inv_V_i_phys = inv_V_i_phys;
                    pre.inv_V_j_phys = All.cf_a3inv * inv_V_j;
                    pre.inv_dt       = (dt_hydrostep > 0.0) ? (1.0 / dt_hydrostep) : 0.0;
                    pre.L_min        = L_min;
                    pre.inv_L_min    = (L_min > 0.0) ? (1.0 / L_min) : 0.0;
                    pre.inv_atime    = k_inv_atime;
                    rt_diffusion_explicit_compute_pair_impl(
                        local, j, cells, cells, VelPred_j, zero_pvel,
                        nullptr, 0.0, Face_Area_Vec, Face_Area_Norm,
                        V_i, V_j, Particle_Size_i, Particle_Size_j,
                        half_dfvel, nullptr, dt_hydrostep, tout, &pre);
                }
                kout_c[aa] = tout;
                if(k_check_wakeup && row_needs_wakeup) {
                    k_row_wakeup[aa] = 1;
                    Kokkos::atomic_store(k_any_wakeup, 1);
                }
            };
            /* Guard async wakeup H2D/fills, kernel launch, async scalar/output D2H, single fence,
             * and error-check in one scope on all backends so exceptions never escape or free
             * in-flight wakeup buffers. */
            const bool defer_out_dl = (g_substep_defer_out_dl != 0 && use_direct_cellp);
            const bool out_dl_batched = (!defer_out_dl && g_substep_host_out_pinned != 0);
            const bool drop_geom_after = (hydro_substep_dev_pool_total_bytes() > GIZMO_SUBSTEP_DEV_POOL_CAP_BYTES);
            const bool can_defer_first_fence = (defer_out_dl && !check_wakeup && !drop_geom_after);
            int first_err = 0;
            try {
                Kokkos::DefaultExecutionSpace exec;
                if(check_wakeup) {
                    g_substep_first_wakeup_inflight = 1;
                    Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> v_tb(d_tb_active, (size_t)TIMEBINS);
                    if(g_substep_first_host_tb_pinned) {
                        Kokkos::View<const int *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_tb(g_substep_first_host_tb, (size_t)TIMEBINS);
                        Kokkos::deep_copy(exec, v_tb, h_tb);
                    } else {
                        Kokkos::View<const int *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_tb(g_substep_first_host_tb, (size_t)TIMEBINS);
                        Kokkos::deep_copy(exec, v_tb, h_tb);
                    }
                    Kokkos::View<unsigned char *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> v_rw(d_row_wakeup, (size_t)num_active);
                    Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> v_aw(d_any_wakeup, 1);
                    Kokkos::deep_copy(exec, v_rw, (unsigned char)0);
                    Kokkos::deep_copy(exec, v_aw, 0);
                }
#ifdef __HIPCC__
                Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::LaunchBounds<256, 2>> first_pol(exec, 0, num_active);
#else
                Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace> first_pol(exec, 0, num_active);
#endif
                Kokkos::parallel_for(first_k_lbl, first_pol, first_body);
                if(out_dl_batched) {
                    Kokkos::View<struct transport_substep_out *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_v(g_substep_host_out, (size_t)num_active);
                    Kokkos::View<const struct transport_substep_out *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> d_v(g_substep_dev_out, (size_t)num_active);
                    Kokkos::deep_copy(exec, h_v, d_v);
                }
                if(check_wakeup) {
                    Kokkos::View<const int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> v_aw_c(d_any_wakeup, 1);
                    if(g_substep_first_host_any_wakeup_pinned) {
                        Kokkos::View<int *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_aw(g_substep_first_host_any_wakeup, 1);
                        Kokkos::deep_copy(exec, h_aw, v_aw_c);
                    } else {
                        Kokkos::View<int *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_aw(g_substep_first_host_any_wakeup, 1);
                        Kokkos::deep_copy(exec, h_aw, v_aw_c);
                    }
                }
                if(can_defer_first_fence) {
                    /* Chain directly into HBM kick(0) on the same in-order stream; kick(0) / next fence
                     * owns device completion and calls hydro_substep_dev_cache_check_deferred_error()
                     * to consume this TU's device sentinel after execution finishes. Check only for an
                     * immediate launch error here without prematurely consuming the sentinel. */
                    g_substep_dev_out_inflight = 1;
                    g_substep_first_geom_inflight = 1;
                    if(GizmoGpuEvent::error_pending()) {
                        exec.fence(first_k_lbl);
                        first_kernel_fenced = true;
                        g_substep_dev_out_inflight = 0;
                        g_substep_first_geom_inflight = 0;
                        first_err = gizmo_gpu_check_last_error("hydro_substep_first_compact_kernel", num_active);
                    }
                } else {
                    exec.fence(first_k_lbl);
                    first_kernel_fenced = true;
                    g_substep_first_wakeup_inflight = 0;
                    g_substep_first_geom_inflight = 0;
                    g_substep_dev_out_inflight = 0;
                    first_err = gizmo_gpu_check_last_error("hydro_substep_first_compact_kernel", num_active);
                }
            } catch(const std::exception &e) {
                char msg[256];
                snprintf(msg, sizeof(msg), "hydro_substep_first_compact_kernel failed: %s", e.what());
                fail_first_compact(msg);
                return;
            } catch(...) {
                fail_first_compact("hydro_substep_first_compact_kernel raised an unknown exception");
                return;
            }
            if(first_err != 0 || gizmo_controlled_stop_local_reason() != NULL) {
                hydro_substep_first_geom_release(false, /*already_fenced=*/first_kernel_fenced, /*free_dev_geom=*/true, /*free_wakeup=*/true);
                return;
            }

            if(defer_out_dl || out_dl_batched) {
                /* Either deferred to HBM kick kernel, or already copied to pinned host above behind exec.fence. */
            } else {
                try {
                    gizmo_gpu_copy_to_host(g_substep_host_out, g_substep_dev_out,
                                           (size_t)num_active * sizeof(struct transport_substep_out));
                } catch(...) {
                    fail_first_compact("hydro_evaluate_gpu: first-pass output readback failed");
                    return;
                }
            }
            if(check_wakeup) {
                any_wakeup_host = *g_substep_first_host_any_wakeup;
                if(any_wakeup_host != 0) {
                    if(!g_substep_first_host_row_wakeup || g_substep_first_host_row_wakeup_cap < num_active) {
                        if(g_substep_first_host_row_wakeup) {
                            if(g_substep_first_host_row_wakeup_pinned) {gizmo_gpu_free_pinned_host(g_substep_first_host_row_wakeup);}
                            else                                       {free(g_substep_first_host_row_wakeup);}
                            g_substep_first_host_row_wakeup = nullptr;
                            g_substep_first_host_row_wakeup_pinned = 0;
                            g_substep_first_host_row_wakeup_cap = 0;
                        }
                        const size_t rw_bytes = (size_t)num_active * sizeof(unsigned char);
                        if(rw_bytes <= GIZMO_SUBSTEP_WAKEUP_RETAIN_CAP_BYTES) {
                            g_substep_first_host_row_wakeup = (unsigned char *) gizmo_gpu_alloc_pinned_host(rw_bytes, "tsub_first_hrow_wk");
                            if(g_substep_first_host_row_wakeup) {
                                g_substep_first_host_row_wakeup_pinned = 1;
                                g_substep_first_host_row_wakeup_cap = num_active;
                            }
                        }
                        if(!g_substep_first_host_row_wakeup) {
                            g_substep_first_host_row_wakeup = (unsigned char *) malloc(rw_bytes);
                            if(g_substep_first_host_row_wakeup) {
                                g_substep_first_host_row_wakeup_pinned = 0;
                                g_substep_first_host_row_wakeup_cap = num_active;
                            } else {
                                wakeup_rows.clear();
                                wakeup_all_rows_fallback = true;
                            }
                        }
                    }
                    if(!wakeup_all_rows_fallback) {
                        try {
                            Kokkos::DefaultExecutionSpace exec;
                            Kokkos::View<const unsigned char *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> d_rw(d_row_wakeup, (size_t)num_active);
                            if(g_substep_first_host_row_wakeup_pinned) {
                                Kokkos::View<unsigned char *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_rw(g_substep_first_host_row_wakeup, (size_t)num_active);
                                Kokkos::deep_copy(exec, h_rw, d_rw);
                            } else {
                                Kokkos::View<unsigned char *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_rw(g_substep_first_host_row_wakeup, (size_t)num_active);
                                Kokkos::deep_copy(exec, h_rw, d_rw);
                            }
                            exec.fence(first_out_lbl);
                        } catch(...) {
                            fail_first_compact("hydro_evaluate_gpu: first-pass wakeup row readback failed");
                            return;
                        }
                        try {
                            const unsigned char *h_rw_ptr = g_substep_first_host_row_wakeup;
                            wakeup_rows.reserve((size_t)num_active / 8 + 16);
                            for(int aa = 0; aa < num_active; aa++) {
                                if(h_rw_ptr[aa]) {wakeup_rows.push_back(aa);}
                            }
                        } catch(const std::bad_alloc &) {
                            wakeup_rows.clear();
                            wakeup_all_rows_fallback = true;
                        }
                    }
                }
            }
            if(g_substep_defer_out_dl && use_direct_cellp) {
                /* Deferred to HBM kick kernel */
            } else if(use_direct_cellp) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, num_active))
#endif
                for(int aa = 0; aa < num_active; aa++) {
                    const int ii = active_indices_host[aa];
                    if(P_host[ii].Type != 0 || !(P_host[ii].Mass > 0)) {continue;}
                    const struct transport_substep_out &tout = g_substep_host_out[aa];
#if defined(RT_EVOLVE_ENERGY)
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
#ifdef RT_RAD_PRESSURE_FORCES
                        CellP_host[ii].Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k] + CellP_host[ii].Dt_Rad_E_gamma_Work[k];
#else
                        CellP_host[ii].Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k];
#endif
                    }
#endif
#if defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {CellP_host[ii].Dt_Rad_Flux[k] = tout.Dt_Rad_Flux[k];}
#endif
#if defined(RT_INFRARED)
                    CellP_host[ii].Dt_Rad_E_gamma_T_weighted_IR = tout.Dt_Rad_E_gamma_T_weighted_IR;
#endif
                }
            } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, num_active))
#endif
                for(int aa = 0; aa < num_active; aa++) {
                    const struct transport_substep_out &tout = g_substep_host_out[aa];
                    struct hydro_data_out &dst = out_host[aa];
#if defined(RT_EVOLVE_ENERGY)
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {dst.Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k];}
#endif
#if defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {dst.Dt_Rad_Flux[k] = tout.Dt_Rad_Flux[k];}
#endif
#if defined(RT_INFRARED)
                    dst.Dt_Rad_E_gamma_T_weighted_IR = tout.Dt_Rad_E_gamma_T_weighted_IR;
#endif
                }
            }
        }
        /* Keep wakeup buffers live (trim-protected) across the sparse wakeup pass below;
         * only drop g_substep_dev_geom_cells here if the combined HBM pool exceeds its cap. */
        {
            const bool drop_geom_now = (hydro_substep_dev_pool_total_bytes() > GIZMO_SUBSTEP_DEV_POOL_CAP_BYTES);
            hydro_substep_first_geom_release(wakeup_all_rows_fallback, /*already_fenced=*/first_kernel_fenced,
                                             /*free_dev_geom=*/drop_geom_now, /*free_wakeup=*/false);
        }

        /* Sparse wakeup-only Riemann pass for rows that actually touched an inactive neighbor j.
         * Preserves bit-for-bit identical P[j].wakeup and NeedToWakeupParticles_local. */
        if(wakeup_all_rows_fallback || !wakeup_rows.empty()) {
            const int n_wake = wakeup_all_rows_fallback ? num_active : (int)wakeup_rows.size();
            auto eval_wakeup_row = KOKKOS_LAMBDA(int aa,
                                                 const int64_t *offsets, const int *neighbors, const int *active,
                                                 const int64_t *pair_starts,
                                                 struct particle_data *kp, struct gas_cell_data *kc,
                                                 int *kTimeBinActive, int *kNeedWakeup, const WakeupDirtyDeviceView &kWakeupDirty,
                                                 const struct transport_level_rows &klevels) {
                const int ii = active[aa];
                if(!(kp[ii].Mass > 0) || !(kc[ii].Density > 0)) {return;}
                struct hydro_data_in local;
                memset(&local, 0, sizeof(local));
                local.Pos = kp[ii].Pos;
                local.Vel = kc[ii].VelPred;
                local.KernelRadius = kp[ii].KernelRadius;
                local.Mass = kp[ii].Mass;
                local.Density = kc[ii].Density;
                local.Pressure = kc[ii].Pressure;
                local.ConditionNumber = kc[ii].ConditionNumber;
#ifdef MHD_CONSTRAINED_GRADIENT
                if(kc[ii].FlagForConstrainedGradients == 0) {local.ConditionNumber *= -1;}
#endif
                local.FaceClosureError = kc[ii].FaceClosureError;
                local.InternalEnergyPred = kc[ii].InternalEnergyPred;
                local.SoundSpeed = kc[ii].effective_soundspeed();
                local.dt_hydrostep_i = get_particle_timestep_in_physical(ii, kp)
                                     * (double)transport_level_span_of_row(klevels, aa);
                local.DrkernNgbFactor = kp[ii].DrkernNgbFactor;
#ifdef EOS_ANEOS
                local.Temperature = kc[ii].Temperature;
#endif
                local.Gradients.Density = kc[ii].Gradients.Density;
                local.Gradients.Pressure = kc[ii].Gradients.Pressure;
                local.Gradients.Velocity = kc[ii].Gradients.Velocity;
                local.NV_T = kc[ii].NV_T;
                local.TimeBin = kp[ii].TimeBin;
#ifdef MAGNETIC
                local.BPred = kc[ii].Bfield();
                local.Gradients.B = kc[ii].Gradients.B;
#ifdef DIVBCLEANING_DEDNER
                local.PhiPred = kc[ii].PhiPred / kp[ii].Mass;
                local.Gradients.Phi = kc[ii].Gradients.Phi;
#endif
#ifdef MHD_MODIFIED_GRADIENT
                local.MG_cgcoeff = kc[ii].MG_cgcoeff;
                local.MG_piece_token = kc[ii].MG_piece_token;
                local.MG_envelope = kc[ii].MG_envelope;
#endif
#endif
#ifdef DOGRAD_INTERNAL_ENERGY
                local.Gradients.InternalEnergy = kc[ii].Gradients.InternalEnergy;
#endif
#ifdef DOGRAD_SOUNDSPEED
                local.Gradients.SoundSpeed = kc[ii].Gradients.SoundSpeed;
#endif
#if defined(EOS_TILLOTSON) || defined(EOS_ANEOS)
                local.CompositionType = kc[ii].CompositionType;
#endif
#ifdef GALSF_SUBGRID_WINDS
                local.DelayTime = kc[ii].DelayTime;
#endif
                struct hydro_data_out out;
                memset(&out, 0, sizeof(out));
                struct kernel_hydra kernel;
                memset(&kernel, 0, sizeof(kernel));
                struct Conserved_var_Riemann Fluxes;
                kernel.h_i = local.KernelRadius;
                kernel.sound_i = local.SoundSpeed;
                kernel.spec_egy_u_i = local.InternalEnergyPred;
                out.MaxSignalVel = kernel.sound_i;
#ifdef MAGNETIC
                {
                    const double fac_magnetic_pressure_loc = 1.0 / All.cf_atime;
                    kernel.b2_i = local.BPred.norm_sq();
                    kernel.alfven2_i = kernel.b2_i * fac_magnetic_pressure_loc / local.Density;
                    kernel.alfven2_i = DMIN(kernel.alfven2_i, 1000. * kernel.sound_i * kernel.sound_i);
                }
#endif
                const struct hydro_row_precomp row_precomp = hydro_row_precomp_init(local);
                const int64_t pair_shift = pair_starts ? pair_starts[aa] - offsets[aa] : 0;
                for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++) {
                    const int j = neighbors[idx + pair_shift];
                    if(kTimeBinActive[kp[j].TimeBin]) {continue;}
#ifdef HYDRO_MULTIFLUID
                    if(!same_lagrangian_fluid_id(kp[ii].FluidType, kp[j].FluidType)) {continue;}
#endif
                    hydro_accumulate_neighbor<true>(local, out, kernel, Fluxes, j,
                                              local.dt_hydrostep_i, kp, kc,
                                              kTimeBinActive, kNeedWakeup, kWakeupDirty,
                                              HYDRO_PAIR_SUBSTEP_WAKEUP_ONLY, nullptr,
                                              row_precomp, nullptr);
                }
            };

            if(wakeup_all_rows_fallback) {
                int need_wakeup_host = 0;
                const struct transport_level_rows klevels = levels;
                constexpr int WK_CHUNK = 4096;
                unsigned char wk_chunk[WK_CHUNK];
                for(int base = 0; base < num_active; ) {
                    const int cnt = ((num_active - base) < WK_CHUNK) ? (num_active - base) : WK_CHUNK;
                    try {
                        gizmo_gpu_copy_to_host(wk_chunk, g_substep_first_row_wakeup + base, (size_t)cnt * sizeof(unsigned char));
                    } catch(...) {
                        fail_first_compact("hydro_evaluate_gpu: chunked wakeup row readback failed");
                        return;
                    }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(|:need_wakeup_host) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, cnt))
#endif
                    for(int k = 0; k < cnt; k++) {
                        if(!wk_chunk[k]) {continue;}
                        int local_nw = 0;
                        eval_wakeup_row(base + k, csr_offsets_host, csr_neighbors_host, active_indices_host, host_pair_starts,
                                        P_host, CellP_host, TimeBinActive, &local_nw, wakeup_sidecar_device_view(), klevels);
                        if(local_nw) {need_wakeup_host |= 1;}
                    }
                    base += cnt;
                }
                if(need_wakeup_host) {NeedToWakeupParticles_local = 1;}
                g_hydro_eval_last_call_had_wakeup = need_wakeup_host ? 1 : 0;
                finish_wakeup_cleanup(/*force_free=*/false);
            } else if(n_wake < 1024) {
                int need_wakeup_host = 0;
                const int *wk_ptr = wakeup_rows.data();
                const struct transport_level_rows klevels = levels;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(|:need_wakeup_host) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_wake))
#endif
                for(int w = 0; w < n_wake; w++) {
                    int local_nw = 0;
                    eval_wakeup_row(wk_ptr[w], csr_offsets_host, csr_neighbors_host, active_indices_host, host_pair_starts,
                                    P_host, CellP_host, TimeBinActive, &local_nw, wakeup_sidecar_device_view(), klevels);
                    if(local_nw) {need_wakeup_host |= 1;}
                }
                if(need_wakeup_host) {NeedToWakeupParticles_local = 1;}
                g_hydro_eval_last_call_had_wakeup = need_wakeup_host ? 1 : 0;
                finish_wakeup_cleanup(/*force_free=*/false);
            } else {
                gpu_particles_arena_set_site("density_gpu_hydro_wakeup");
                gpu_particles_arena_acquire(num_total, P_host, CellP_host);
                struct particle_data *P_gpu = gpu_particles_arena_P();
                struct gas_cell_data *CellP_gpu = gpu_particles_arena_CellP();
                /* Reuse persistent device TimeBinActive (already uploaded for substep 0),
                 * persistent device wakeup flag, and grow-only device row-index buffer —
                 * zero SharedSpace alloc/free per step. */
                if(!g_substep_first_wk_rows || g_substep_first_wk_rows_cap < n_wake) {
                    if(g_substep_first_wk_rows) {
                        gizmo_gpu_free_device_unfenced(g_substep_first_wk_rows);
                        g_substep_first_wk_rows = nullptr;
                        g_substep_first_wk_rows_cap = 0;
                    }
                    g_substep_first_wk_rows = (int *) gizmo_gpu_alloc_device((size_t)n_wake * sizeof(int), "tsub_wk_rows");
                    if(g_substep_first_wk_rows) {g_substep_first_wk_rows_cap = n_wake;}
                }
                int *d_wk_rows = g_substep_first_wk_rows;
                int *d_tb_s    = g_substep_first_tb_active;
                int *d_nw_s    = g_substep_first_any_wakeup;
                if(!d_wk_rows || !d_tb_s || !d_nw_s || !g_substep_first_host_any_wakeup) {
                    finish_wakeup_cleanup(/*force_free=*/true);
                    gpu_particles_arena_invalidate();
                    gizmo_request_controlled_stop(7717,
                        "hydro_evaluate_gpu: could not stage sparse sub-step 0 wakeup pass",
                        __FILE__, __LINE__, __FUNCTION__);
                    return;
                }
                if(!gizmo_gpu_copy_to_device_staged(d_wk_rows, wakeup_rows.data(), (size_t)n_wake * sizeof(int))) {
                    finish_wakeup_cleanup(/*force_free=*/true);
                    gpu_particles_arena_invalidate();
                    gizmo_request_controlled_stop(7717,
                        "hydro_evaluate_gpu: staged upload for sparse sub-step 0 wakeup pass failed",
                        __FILE__, __LINE__, __FUNCTION__);
                    return;
                }
                const int64_t *offsets   = g_substep_dev_offsets;
                const int64_t *pair_starts = g_substep_dev_pair_starts;
                const int     *neighbors = g_substep_dev_neighbors;
                const int     *active    = g_substep_dev_active;
                const int     *wk_rows   = d_wk_rows;
                const WakeupDirtyDeviceView kWakeupDirty = wakeup_sidecar_device_view();
                const struct transport_level_rows klevels = levels;
                int wk_launch_ok = 1;
                try {
                    GIZMO_GPU_ENSURE_ALL_FRESH();
                    Kokkos::DefaultExecutionSpace exec;
                    g_substep_first_wakeup_inflight = 1;
                    Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> v_nw(d_nw_s, 1);
                    Kokkos::deep_copy(exec, v_nw, 0);
                    Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace> wk_pol(exec, 0, n_wake);
                    Kokkos::parallel_for(g_substep_first_wk_kernel_lbl, wk_pol, KOKKOS_LAMBDA(int w) {
                        eval_wakeup_row(wk_rows[w], offsets, neighbors, active, pair_starts,
                                        P_gpu, CellP_gpu, d_tb_s, d_nw_s, kWakeupDirty, klevels);
                    });
                    Kokkos::View<const int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> v_nw_c(d_nw_s, 1);
                    if(g_substep_first_host_any_wakeup_pinned) {
                        Kokkos::View<int *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_nw(g_substep_first_host_any_wakeup, 1);
                        Kokkos::deep_copy(exec, h_nw, v_nw_c);
                    } else {
                        Kokkos::View<int *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_nw(g_substep_first_host_any_wakeup, 1);
                        Kokkos::deep_copy(exec, h_nw, v_nw_c);
                    }
                    exec.fence(g_substep_first_wk_fence_lbl);
                    g_substep_first_wakeup_inflight = 0;
                } catch(...) {
                    wk_launch_ok = 0;
                    try {
                        Kokkos::fence(g_substep_release_recover_lbl);
                    } catch(...) {
                        gizmo_fatal_hard_exit_reviewed(90009003,
                            "hydro_evaluate_gpu: wakeup pass recovery fence failed",
                            __FILE__, __LINE__, __FUNCTION__);
                    }
                }
                const int wk_dev_err = gizmo_gpu_check_last_error("hydro_substep_wakeup_only_kernel", n_wake);
                if(!wk_launch_ok || wk_dev_err != 0) {
                    finish_wakeup_cleanup(/*force_free=*/true);
                    gpu_particles_arena_invalidate();
                    if(!wk_launch_ok) {
                        gizmo_request_controlled_stop(7717,
                            "hydro_evaluate_gpu: sparse sub-step 0 wakeup kernel launch/fence failed",
                            __FILE__, __LINE__, __FUNCTION__);
                    }
                    return;
                }
                const int nw_host = *g_substep_first_host_any_wakeup;
                if(nw_host) {NeedToWakeupParticles_local = 1;}
                g_hydro_eval_last_call_had_wakeup = (nw_host != 0) ? 1 : 0;
                if(P_gpu != P_host) {
                    for(int w = 0; w < n_wake; w++) {
                        const int aa = wakeup_rows[w];
                        const int64_t len = csr_offsets_host[aa + 1] - csr_offsets_host[aa];
                        const int64_t start = host_pair_starts ? host_pair_starts[aa] : csr_offsets_host[aa];
                        for(int64_t idx = start; idx < start + len; idx++) {
                            const int j = csr_neighbors_host[idx];
                            if(!TimeBinActive[P_host[j].TimeBin]) {P_host[j].wakeup = P_gpu[j].wakeup;}
                        }
                    }
                }
                finish_wakeup_cleanup(/*force_free=*/false);
                gpu_particles_arena_invalidate();
            }
        } else {
            g_hydro_eval_last_call_had_wakeup = 0;
            finish_wakeup_cleanup(/*force_free=*/false);
        }
        return;
    }
#endif /* TRANSPORT_SUBSTEP_FIRST_COMPACT_HBM */

#ifdef TRANSPORT_SUBSTEP_COMPACT_HBM
    /* Fast path for later cached-geometry transport sub-steps: reads ONLY device HBM
     * (frozen CSR + compact ~312 B cell snapshot + cached 48/64 B pair geometry) and writes
     * ONLY compact outputs in HBM, avoiding all arena acquisition and CellP XNACK traffic. */
    if(!exec_on_host && use_cached_kernel && gizmo_gpu_default_space_is_host() == 0
       && g_substep_dev_csr_active && g_substep_dev_cells_active && g_substep_dev_cells_packed
       && num_active <= g_substep_dev_csr_rows && csr_total_pairs <= g_substep_dev_csr_pairs
       && num_active <= g_substep_dev_out_rows) {
        if(num_active > 0) {
            const bool defer_dl = (g_substep_defer_out_dl != 0 && use_direct_cellp);
            auto recover_cached_substep = [&](const char *reason) {
                try {
                    Kokkos::fence(g_substep_release_recover_lbl);
                } catch(...) {
                    gizmo_fatal_hard_exit_reviewed(90009003,
                        "hydro_evaluate_gpu: cached substep recovery fence failed",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                g_substep_host_dyn_inflight = 0;
                gizmo_request_controlled_stop(7716, reason, __FILE__, __LINE__, __FUNCTION__);
            };
            if(defer_dl) {
                /* The next kick owns the stream fence and device-error check. */
                try {
                    hydro_substep_cached_launch_slice(Kokkos::DefaultExecutionSpace(), num_active, nullptr,
                                                      levels, substep_geom, substep_geom_pairs);
                } catch(...) {
                    recover_cached_substep("hydro_evaluate_gpu: deferred cached substep kernel launch failed");
                }
                return;
            }
            try {
                hydro_substep_cached_launch_slice(Kokkos::DefaultExecutionSpace(), num_active, nullptr,
                                                  levels, substep_geom, substep_geom_pairs);
                Kokkos::fence(g_substep_cached_fence_lbl);
                g_substep_dev_out_inflight = 0;
            } catch(...) {
                recover_cached_substep("hydro_evaluate_gpu: cached substep kernel launch/fence failed");
                return;
            }
            g_substep_host_dyn_inflight = 0;
            if(gizmo_gpu_check_last_error("hydro_substep_cached_compact_kernel", num_active) != 0) {return;}
            try {
                if(g_substep_host_out_pinned) {
                    Kokkos::View<struct transport_substep_out *, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_v(g_substep_host_out, (size_t)num_active);
                    Kokkos::View<const struct transport_substep_out *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> d_v(g_substep_dev_out, (size_t)num_active);
                    Kokkos::DefaultExecutionSpace exec;
                    Kokkos::deep_copy(exec, h_v, d_v);
                    exec.fence(g_substep_out_dl_lbl);
                } else {
                    gizmo_gpu_copy_to_host(g_substep_host_out, g_substep_dev_out,
                                           (size_t)num_active * sizeof(struct transport_substep_out));
                }
            } catch(...) {
                recover_cached_substep("hydro_evaluate_gpu: cached substep output readback failed");
                return;
            }
            if(use_direct_cellp) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, num_active))
#endif
                for(int aa = 0; aa < num_active; aa++) {
                    const int ii = active_indices_host[aa];
                    if(P_host[ii].Type != 0 || !(P_host[ii].Mass > 0)) {continue;}
                    const struct transport_substep_out &tout = g_substep_host_out[aa];
#if defined(RT_EVOLVE_ENERGY)
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
#ifdef RT_RAD_PRESSURE_FORCES
                        CellP_host[ii].Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k] + CellP_host[ii].Dt_Rad_E_gamma_Work[k];
#else
                        CellP_host[ii].Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k];
#endif
                    }
#endif
#if defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {CellP_host[ii].Dt_Rad_Flux[k] = tout.Dt_Rad_Flux[k];}
#endif
#if defined(RT_INFRARED)
                    CellP_host[ii].Dt_Rad_E_gamma_T_weighted_IR = tout.Dt_Rad_E_gamma_T_weighted_IR;
#endif
                }
            } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, num_active))
#endif
                for(int aa = 0; aa < num_active; aa++) {
                    const struct transport_substep_out &tout = g_substep_host_out[aa];
                    struct hydro_data_out &dst = out_host[aa];
#if defined(RT_EVOLVE_ENERGY)
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {dst.Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k];}
#endif
#if defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {dst.Dt_Rad_Flux[k] = tout.Dt_Rad_Flux[k];}
#endif
#if defined(RT_INFRARED)
                    dst.Dt_Rad_E_gamma_T_weighted_IR = tout.Dt_Rad_E_gamma_T_weighted_IR;
#endif
                }
            }
        }
        return;
    }
#endif /* TRANSPORT_SUBSTEP_COMPACT_HBM */

    /* Persistent decomp-scoped arena (skipped when executing directly on host CPU). */
    struct particle_data *P_gpu = P_host;
    struct gas_cell_data *CellP_gpu = CellP_host;
    if(!exec_on_host) {
        gpu_particles_arena_set_site("density_gpu_hydro");
        gpu_particles_arena_acquire(num_total, P_host, CellP_host);
        P_gpu = gpu_particles_arena_P();
        CellP_gpu = gpu_particles_arena_CellP();
    }

#if defined(GALSF_ISMDUSTCHEM_MODEL)
    /* Pre-compute ISMDustChem passive scalar diffusion values on host.
     * return_ismdustchem_species_of_interest_for_diffusion_and_yields() reads
     * All.* grain tables not mirrored to All_dev, so it is not device-callable.
     * Staged before the neighbour list so that a refusal here has nothing to
     * release. The kernel reads it per active particle, so there is no version
     * of this call that proceeds without it. */
    double *d_ismdc = nullptr;
    const int n_ismdc = NUM_ISMDUSTCHEM_PASSIVE_SCALARS;
    if(n_ismdc > 0 && num_active > 0) {
        double *ismdc_host = new double[(size_t)num_active * n_ismdc];
        for(int aa = 0; aa < num_active; aa++) {
            int ii = active_indices_host[aa];
            for(int ki = 0; ki < n_ismdc; ki++) {
                ismdc_host[aa * n_ismdc + ki] =
                    return_ismdustchem_species_of_interest_for_diffusion_and_yields(
                        ii, ISMDUSTCHEM_SPECIES_OFFSET_IN_METALLICITY + ki, 0, CellP_host);
            }
        }
        const size_t d_ismdc_bytes = (size_t)num_active * n_ismdc * sizeof(double);
        d_ismdc = (double *) gizmo_gpu_alloc_shared(d_ismdc_bytes, NULL);
        if(d_ismdc) {memcpy(d_ismdc, ismdc_host, d_ismdc_bytes);}
        delete[] ismdc_host;
        if(!d_ismdc) {
            char msg[256];
            snprintf(msg, sizeof(msg),
                     "hydro_evaluate_gpu: could not stage the dust-chemistry diffusion "
                     "species (%.1f MB) for %d active particles; the hydro forces are "
                     "not computed",
                     (double) d_ismdc_bytes / (1024.0 * 1024.0), num_active);
            gizmo_request_controlled_stop(7714, msg, __FILE__, __LINE__, __FUNCTION__);
            return;
        }
    }
#endif

    /* Copy CSR neighbor list to SharedSpace (offsets 64-bit; neighbor values int),
     * plus TimeBinActive, the wakeup flag and the output array. On host-default
     * execution spaces (OpenMP / Serial), Kokkos::parallel_for executes directly
     * on host pointers so we zero-copy alias the caller arrays and avoid 6
     * SharedSpace allocations + memcpys per sub-step. */
    const bool host_zero_copy = (gizmo_gpu_default_space_is_host() != 0) || exec_on_host;
    const bool need_wakeup_stage = (substep_mode != HYDRO_PAIR_SUBSTEP_LATER);
#ifdef TRANSPORT_SUBCYCLE
    const bool use_dev_csr = (!host_zero_copy && (substep_mode == HYDRO_PAIR_SUBSTEP_LATER || substep_mode == HYDRO_PAIR_SUBSTEP_FIRST || substep_mode == HYDRO_PAIR_SUBSTEP_COOLING_REPLAY)
                              && g_substep_dev_csr_active
                              && num_active <= g_substep_dev_csr_rows
                              && csr_total_pairs <= g_substep_dev_csr_pairs);
#else
    const bool use_dev_csr = false;
#endif
    const int64_t *pair_starts = nullptr;
    int64_t *d_offsets = nullptr;
    int *d_neighbors = nullptr;
    int *d_active = nullptr;
    int *d_TimeBinActive = nullptr;
    int *d_NeedToWakeup = nullptr;
    struct hydro_data_out *d_out = nullptr;
    int need_wakeup_host = 0;

    if(host_zero_copy) {
        pair_starts = host_pair_starts;
        d_offsets = csr_offsets_host;
        d_neighbors = csr_neighbors_host;
        d_active = active_indices_host;
        d_TimeBinActive = need_wakeup_stage ? TimeBinActive : nullptr;
        d_NeedToWakeup = need_wakeup_stage ? &need_wakeup_host : nullptr;
        d_out = use_direct_cellp ? nullptr : out_host;
    } else {
        const size_t d_offsets_bytes   = (size_t)(num_active + 1) * sizeof(int64_t);
        const size_t d_neighbors_bytes = (size_t)((csr_total_pairs > 0) ? csr_total_pairs : 1) * sizeof(int);
        const size_t d_active_bytes    = (size_t)((num_active > 0) ? num_active : 1) * sizeof(int);
        const size_t d_timebin_bytes   = (size_t) TIMEBINS * sizeof(int);
        const size_t d_out_bytes       = use_direct_cellp ? 0 : (size_t)((num_active > 0) ? num_active : 1) * sizeof(struct hydro_data_out);
#ifdef TRANSPORT_SUBCYCLE
        if(use_dev_csr) {
            pair_starts = g_substep_dev_pair_starts;
            d_offsets   = g_substep_dev_offsets;
            d_neighbors = g_substep_dev_neighbors;
            d_active    = g_substep_dev_active;
        } else
#endif
        {
            d_offsets   = (int64_t *) gizmo_gpu_alloc_shared(d_offsets_bytes, NULL);
            d_neighbors = (int *)     gizmo_gpu_alloc_shared(d_neighbors_bytes, NULL);
            d_active    = (int *)     gizmo_gpu_alloc_shared(d_active_bytes, NULL);
        }
        if(need_wakeup_stage) {
            d_TimeBinActive = (int *) gizmo_gpu_alloc_shared(d_timebin_bytes, NULL);
            d_NeedToWakeup = (int *) gizmo_gpu_alloc_shared(sizeof(int), NULL);
        }
        if(!use_direct_cellp) {
            d_out = (struct hydro_data_out *) gizmo_gpu_alloc_shared(d_out_bytes, NULL);
        }
        if((!use_dev_csr && (!d_offsets || !d_neighbors || !d_active)) || (!use_direct_cellp && !d_out)
           || (need_wakeup_stage && (!d_TimeBinActive || !d_NeedToWakeup))) {
            if(d_out)           {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_out);}
            if(d_NeedToWakeup)  {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_NeedToWakeup);}
            if(d_TimeBinActive) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_TimeBinActive);}
            if(!use_dev_csr) {
                if(d_active)        {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_active);}
                if(d_neighbors)     {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_neighbors);}
                if(d_offsets)       {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_offsets);}
            }
#if defined(GALSF_ISMDUSTCHEM_MODEL)
            if(d_ismdc)         {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_ismdc);}
#endif
            char msg[256];
            snprintf(msg, sizeof(msg),
                     "hydro_evaluate_gpu: could not stage the neighbour list and outputs "
                     "(%.1f MB) for %d active particles; the hydro forces are not computed",
                     (double)((use_dev_csr ? 0 : (d_offsets_bytes + d_neighbors_bytes + d_active_bytes))
                              + (need_wakeup_stage ? (d_timebin_bytes + sizeof(int)) : 0)
                              + d_out_bytes) / (1024.0 * 1024.0),
                     num_active);
            gizmo_request_controlled_stop(7714, msg, __FILE__, __LINE__, __FUNCTION__);
            return;
        }
        if(!use_dev_csr) {
            memcpy(d_offsets, csr_offsets_host, (size_t)(num_active + 1) * sizeof(int64_t));
            hydro_copy_csr_neighbors(d_neighbors, csr_neighbors_host, csr_offsets_host,
                                     host_pair_starts, num_active, csr_total_pairs);
            if(num_active > 0) {memcpy(d_active, active_indices_host, (size_t)num_active * sizeof(int));}
        }
        if(need_wakeup_stage) {
            memcpy(d_TimeBinActive, TimeBinActive, TIMEBINS * sizeof(int));
            *d_NeedToWakeup = 0;
        }
    }

    PRINT_STATUS("  GPU hydro: %d active, %lld pairs", num_active, (long long)csr_total_pairs);

    /* GPU hydro force kernel */
    {
        int64_t *offsets = d_offsets;
        int *neighbors = d_neighbors;
        int *active = d_active;
        struct particle_data *kp = P_gpu;
        struct gas_cell_data *kc = CellP_gpu;
        struct particle_data *kp_write = P_gpu;
        struct gas_cell_data *kc_write = CellP_gpu;
        struct hydro_data_out *kout = d_out;
        int *kTimeBinActive = d_TimeBinActive;
        int *kNeedWakeup = d_NeedToWakeup;
        const int kmode = substep_mode;
        double *kvsig = substep_vsig;
        struct transport_substep_pair_geom *kgeom = substep_geom;
        const int64_t kgeom_pairs = substep_geom_pairs;
        const struct transport_level_rows klevels = levels;
        const WakeupDirtyDeviceView kWakeupDirty = wakeup_sidecar_device_view();   /* global UVM sidecar; kernel marks on wakeup */
#if defined(GALSF_ISMDUSTCHEM_MODEL)
        double *ismdc = d_ismdc;
        const int ismdc_n = n_ismdc;
#endif

#if defined(TRANSPORT_SUBCYCLE) && defined(KOKKOS_ENABLE_CUDA)
        TsubHbmInUseGuard tsub_hbm_guard{&g_tsub_hbm_in_use};
        if(substep_mode != HYDRO_PAIR_HYDRO_PASS) {
            const int full_act_n = use_dev_csr ? g_substep_dev_csr_rows : num_active;
            const int64_t full_pair_n = use_dev_csr ? g_substep_dev_csr_pairs : csr_total_pairs;
            tsub_hbm_prepare_read_mirror(host_zero_copy, num_total, num_active, csr_total_pairs,
                                         All.Transport_Subcycle_N,
                                         use_dev_csr, full_act_n, full_pair_n,
                                         d_active, d_neighbors,
                                         P_gpu, CellP_gpu, &kp, &kc);
        }
#endif

#if defined(HYDRO_PAIR_SUBSTEP_CACHED_GEOM) && defined(TRANSPORT_SUBCYCLE)
        if(use_cached_kernel) {
            const bool kdirect_out = use_direct_cellp;
            const double k_inv_a3inv = 1.0 / All.cf_a3inv;
            const double k_inv_atime = 1.0 / All.cf_atime;
            const bool host_dynamic = (gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)num_active) != 0);
            auto cached_body_host = KOKKOS_LAMBDA(int aa) {
                int ii = active[aa];
                struct transport_substep_local local;
                local.Mass = kp[ii].Mass;
                const bool valid_i = (local.Mass > 0 && kc[ii].Density > 0);
                const double V_i = valid_i ? ((double)local.Mass / (double)kc[ii].Density) : 0.0;
                const double V_i_phys = V_i * k_inv_a3inv;
                const double inv_V_i_phys = valid_i ? (All.cf_a3inv * (double)kc[ii].Density / (double)local.Mass) : 0.0;
                local.dt_hydrostep_i = get_particle_timestep_in_physical(ii, kp);
                local.dt_hydrostep_i *= (double)transport_level_span_of_row(klevels, aa);
#if defined(RT_SOLVER_EXPLICIT) && (defined(SHEARING_BOX) || !defined(RT_EVOLVE_FLUX))
                local.Pos = kp[ii].Pos;
#endif
#ifdef RT_SOLVER_EXPLICIT
                local.Vel = kc[ii].VelPred;
#if !defined(RT_EVOLVE_FLUX)
                local.Density = kc[ii].Density;
#endif
#ifdef SINK_WIND_SPAWN
                local.ConditionNumber = kc[ii].ConditionNumber;
#ifdef MHD_CONSTRAINED_GRADIENT
                if(kc[ii].FlagForConstrainedGradients == 0) {local.ConditionNumber *= -1;}
#endif
#endif
                for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                    local.Rad_E_gamma[k] = kc[ii].Rad_E_gamma_Pred[k];
                    local.RT_DiffusionCoeff[k] = rt_diffusion_coefficient(ii, k, kc);
#if !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                    local.ET[k] = kc[ii].ET[k];
#endif
#ifdef RT_EVOLVE_FLUX
                    local.Rad_Flux[k] = kc[ii].Rad_Flux_Pred[k];
#else
                    local.Rad_Kappa[k] = kc[ii].Rad_Kappa[k];
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
                    local.Gradients.Rad_E_gamma_ET[k] = kc[ii].Gradients.Rad_E_gamma_ET[k];
#endif
#endif
                }
#ifdef RT_INFRARED
                local.Radiation_Temperature = kc[ii].Radiation_Temperature;
#endif
#endif
#ifdef COSMIC_RAY_FLUID
                for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
                    local.CosmicRayScalar[k] = Get_Gas_CosmicRayPressure(ii, k, kc) * All.cf_a3inv;
                    local.CosmicRayDiffusionCoeff[k] = kc[ii].CosmicRayDiffusionCoeff[k];
                    local.CosmicRayFluxPhys[k] = kc[ii].CosmicRayFluxPred[k] * inv_V_i_phys;
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                    for(int ka = 0; ka < 2; ka++) {
                        local.CosmicRayAlfvenEnergy[k][ka] = kc[ii].CosmicRayAlfvenEnergyPred[k][ka];
                    }
#endif
#ifdef CRFLUID_EVOLVE_SPECTRUM
                    local.CR_inv_gamma_m1[k] = 1.0 / (GAMMA_COSMICRAY(k) - 1.);
                    local.CR_number_to_energy_ratio[k] = CR_return_flux_number_to_energy_ratio(ii, k, kc);
#endif
                }
#endif

                struct transport_substep_out tout = {};
                if(valid_i) {
#if (NUMDIMS == 3)
                    const double Particle_Size_i = cbrt(V_i) * All.cf_atime;
#elif (NUMDIMS == 2)
                    const double Particle_Size_i = sqrt(V_i) * All.cf_atime;
#else
                    const double Particle_Size_i = V_i * All.cf_atime;
#endif
#if defined(RT_SOLVER_EXPLICIT) && !defined(RT_EVOLVE_FLUX)
                    const double rho_a3inv_i = Particle_Size_i * local.Density * All.cf_a3inv;
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                        local.tau_c_i[k] = rho_a3inv_i * local.Rad_Kappa[k];
                    }
#endif
                    const int64_t pair_shift = pair_starts ? pair_starts[aa] - offsets[aa] : 0;
                    for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++) {
                        if(idx >= kgeom_pairs) {continue;}
                        const struct transport_substep_pair_geom &g = kgeom[idx];
                        if(!(g.Face_Area_Norm > 0.0)) {continue;}
                        hydro_accumulate_neighbor_substep_cached(
                            local, tout, neighbors[idx + pair_shift], V_i, V_i_phys, inv_V_i_phys,
                            k_inv_a3inv, k_inv_atime, Particle_Size_i, g, kp, kc);
                    }
                }

                /* Store only the transport rate outputs consumed by transport_subcycle.cc */
                if(kdirect_out) {
                    if(kp[ii].Type == 0 && kp[ii].Mass > 0) {
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_ENERGY)
                        for(int k = 0; k < N_RT_FREQ_BINS; k++) {
#ifdef RT_RAD_PRESSURE_FORCES
                            kc_write[ii].Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k] + kc[ii].Dt_Rad_E_gamma_Work[k];
#else
                            kc_write[ii].Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k];
#endif
                        }
#elif defined(RT_RAD_PRESSURE_FORCES) && defined(RT_EVOLVE_ENERGY)
                        for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                            kc_write[ii].Dt_Rad_E_gamma[k] = kc[ii].Dt_Rad_E_gamma_Work[k];
                        }
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                        for(int k = 0; k < N_RT_FREQ_BINS; k++) {kc_write[ii].Dt_Rad_Flux[k] = tout.Dt_Rad_Flux[k];}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_INFRARED)
                        kc_write[ii].Dt_Rad_E_gamma_T_weighted_IR = tout.Dt_Rad_E_gamma_T_weighted_IR;
#endif
#ifdef COSMIC_RAY_FLUID
                        for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && !defined(CRFLUID_EVOLVE_SPECTRUM)
                            kc_write[ii].DtCosmicRayEnergy[k] = tout.DtCosmicRayEnergy[k] + kc[ii].DtCosmicRayEnergy_StreamingLoss[k];
#else
                            kc_write[ii].DtCosmicRayEnergy[k] = tout.DtCosmicRayEnergy[k];
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                            for(int ka = 0; ka < 2; ka++) {
                                kc_write[ii].DtCosmicRayAlfvenEnergy[k][ka] = tout.DtCosmicRayAlfvenEnergy[k][ka];
                            }
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
                            kc_write[ii].DtCosmicRay_Number_in_Bin[k] = tout.DtCosmicRay_Number_in_Bin[k];
#endif
                        }
#endif
                    }
                } else {
                    struct hydro_data_out &dst = kout[aa];
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_ENERGY)
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {dst.Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k];}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {dst.Dt_Rad_Flux[k] = tout.Dt_Rad_Flux[k];}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_INFRARED)
                    dst.Dt_Rad_E_gamma_T_weighted_IR = tout.Dt_Rad_E_gamma_T_weighted_IR;
#endif
#ifdef COSMIC_RAY_FLUID
                    for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
                        dst.DtCosmicRayEnergy[k] = tout.DtCosmicRayEnergy[k];
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                        for(int ka = 0; ka < 2; ka++) {
                            dst.DtCosmicRayAlfvenEnergy[k][ka] = tout.DtCosmicRayAlfvenEnergy[k][ka];
                        }
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
                        dst.DtCosmicRay_Number_in_Bin[k] = tout.DtCosmicRay_Number_in_Bin[k];
#endif
                    }
#endif
                    (void)dst;
                }
                (void)tout;
            };
            if(exec_on_host) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) if(host_dynamic)
#endif
                for(int aa = 0; aa < num_active; aa++) {cached_body_host(aa);}
            } else {
                gizmo_gpu_kernel_launch_host_dynamic("hydro_substep_cached_kernel", num_active, host_dynamic, cached_body_host);
            }
        } else
#endif /* HYDRO_PAIR_SUBSTEP_CACHED_GEOM */
        {
        const bool kdirect_out = use_direct_cellp;
        if(substep_mode != HYDRO_PAIR_HYDRO_PASS) {
            /* Dedicated transport sub-step kernel: compiles hydro_accumulate_neighbor<true>
             * to dead-code-eliminate conduction, viscosity, non-ideal MHD, elastic stress,
             * turbulent diffusion, hydro flux projections, and entropic EOS, while skipping
             * hydro-only local field loads (Metallicity, Gradients.Metallicity, diffusion coeffs). */
            auto hydro_substep_body = KOKKOS_LAMBDA(int aa) {
                int ii = active[aa];
                if(kdirect_out) {
                    if(kp[ii].Type != 0) {return;}
                    if(kp[ii].Mass <= 0) {
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_ENERGY)
                        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[ii].Dt_Rad_E_gamma[kf] = 0;}
#elif defined(RT_RAD_PRESSURE_FORCES) && defined(RT_EVOLVE_ENERGY)
                        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[ii].Dt_Rad_E_gamma[kf] = 0;}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[ii].Dt_Rad_Flux[kf] = {};}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_INFRARED)
                        kc_write[ii].Dt_Rad_E_gamma_T_weighted_IR = 0;
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_INTENSITIES)
                        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {for(int k_dir = 0; k_dir < N_RT_INTENSITY_BINS; k_dir++) {kc_write[ii].Dt_Rad_Intensity[kf][k_dir] = 0;}}
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
                        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) for(int km = 0; km < 9; km++) {kc_write[ii].CBE_Rad_moments_dt[kf][kb][km] = 0;}
#ifdef RT_INFRARED
                        for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) {kc_write[ii].CBE_Rad_IR_S_dt[kb] = 0;}
#endif
#endif
#ifdef COSMIC_RAY_FLUID
                        for(int kb = 0; kb < N_CR_PARTICLE_BINS; kb++) {
                            kc_write[ii].DtCosmicRayEnergy[kb] = 0;
#if defined(CRFLUID_EVOLVE_SPECTRUM)
                            kc_write[ii].DtCosmicRay_Number_in_Bin[kb] = 0;
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                            for(int kAlf = 0; kAlf < 2; kAlf++) {kc_write[ii].DtCosmicRayAlfvenEnergy[kb][kAlf] = 0;}
#endif
                        }
#endif
                        return;
                    }
                }

                struct hydro_data_in local;
                memset(&local, 0, sizeof(local));
                local.Pos = kp[ii].Pos;
                local.Vel = kc[ii].VelPred;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
                local.ParticleVel = kc[ii].ParticleVel;
#endif
                local.KernelRadius = kp[ii].KernelRadius;
                local.Mass = kp[ii].Mass;
                local.Density = kc[ii].Density;
                local.Pressure = kc[ii].Pressure;
                local.ConditionNumber = kc[ii].ConditionNumber;
#ifdef MHD_CONSTRAINED_GRADIENT
                if(kc[ii].FlagForConstrainedGradients == 0) {local.ConditionNumber *= -1;}
#endif
                local.FaceClosureError = kc[ii].FaceClosureError;
                local.InternalEnergyPred = kc[ii].InternalEnergyPred;
                local.SoundSpeed = kc[ii].effective_soundspeed();
                local.dt_hydrostep_i = get_particle_timestep_in_physical(ii, kp);
                local.dt_hydrostep_i *= (double)transport_level_span_of_row(klevels, aa);
                local.DrkernNgbFactor = kp[ii].DrkernNgbFactor;
#ifdef EOS_ANEOS
                local.Temperature = kc[ii].Temperature;
#endif
                local.Gradients.Density = kc[ii].Gradients.Density;
                local.Gradients.Pressure = kc[ii].Gradients.Pressure;
                local.Gradients.Velocity = kc[ii].Gradients.Velocity;
                local.NV_T = kc[ii].NV_T;
                local.TimeBin = kp[ii].TimeBin;
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
                local.CBE_Rad_dt_face=get_particle_timestep_in_physical(ii,kp);
                for(int kf=0;kf<N_RT_FREQ_BINS;kf++) {
                    local.Rad_Kappa[kf]=kc[ii].Rad_Kappa[kf];
                    for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++)
                        local.CBE_Rad_moments_pred[kf][kb][km]=kc[ii].CBE_Rad_moments_pred[kf][kb][km];
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
                    for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++) for(int kd=0;kd<3;kd++)
                        local.CBE_Rad_gradients[kf][kb][km][kd]=kc[ii].CBE_Rad_gradients[kf][kb][km][kd];
#endif
                }
#ifdef RT_INFRARED
                for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
                    local.CBE_Rad_IR_S_pred[kb]=kc[ii].CBE_Rad_IR_S_pred[kb];
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
                    for(int kd=0;kd<3;kd++) local.CBE_Rad_IR_S_gradients[kb][kd]=kc[ii].CBE_Rad_IR_S_gradients[kb][kd];
#endif
                }
#endif
#endif
#ifdef MAGNETIC
                local.BPred = kc[ii].Bfield();
                local.Gradients.B = kc[ii].Gradients.B;
#ifdef DIVBCLEANING_DEDNER
                local.PhiPred = kc[ii].PhiPred / kp[ii].Mass;
                local.Gradients.Phi = kc[ii].Gradients.Phi;
#endif
#ifdef MHD_MODIFIED_GRADIENT
                local.MG_cgcoeff = kc[ii].MG_cgcoeff;
                local.MG_piece_token = kc[ii].MG_piece_token;
                local.MG_envelope = kc[ii].MG_envelope;
#endif
#endif
#ifdef DOGRAD_INTERNAL_ENERGY
                local.Gradients.InternalEnergy = kc[ii].Gradients.InternalEnergy;
#endif
#ifdef DOGRAD_SOUNDSPEED
                local.Gradients.SoundSpeed = kc[ii].Gradients.SoundSpeed;
#endif
#ifdef COSMIC_RAY_FLUID
                for(int k=0;k<N_CR_PARTICLE_BINS;k++) {local.CosmicRayPressure[k] = Get_Gas_CosmicRayPressure(ii, k, kc);}
#endif
#if defined(KERNEL_CRK_FACES)
                for(int k=0;k<16;k++) {local.Tensor_CRK_Face_Corrections[k] = kc[ii].Tensor_CRK_Face_Corrections[k];}
#endif
#ifdef HYDRO_SPH
                local.DrkernHydroSumFactor = kc[ii].DrkernHydroSumFactor;
#if defined(SPHAV_CD10_VISCOSITY_SWITCH)
                local.alpha = kc[ii].alpha_limiter * kc[ii].alpha;
#else
                local.alpha = kc[ii].alpha_limiter;
#endif
#endif
#ifdef HYDRO_PRESSURE_SPH
                local.EgyWtRho = kc[ii].EgyWtDensity;
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
                for(int k=0;k<N_RT_FREQ_BINS;k++) {local.Gradients.Rad_E_gamma_ET[k] = kc[ii].Gradients.Rad_E_gamma_ET[k];}
#endif
#if defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX)
                for(int k=0;k<N_RT_FREQ_BINS;k++) {
                    for(int k2=0;k2<3;k2++) {local.Gradients.Rad_E_gamma_Grad[k][k2] = kc[ii].Gradients.Rad_E_gamma_Grad[k][k2];}
                    for(int k2=0;k2<3;k2++) {for(int k3=0;k3<3;k3++) {local.Gradients.Rad_Flux_Grad[k][k2][k3] = kc[ii].Gradients.Rad_Flux_Grad[k][k2][k3];}}
                }
#endif
#ifdef RT_SOLVER_EXPLICIT
                for(int k=0;k<N_RT_FREQ_BINS;k++) {
                    local.Rad_E_gamma[k] = kc[ii].Rad_E_gamma_Pred[k];
                    local.Rad_Kappa[k] = kc[ii].Rad_Kappa[k];
                    local.RT_DiffusionCoeff[k] = rt_diffusion_coefficient(ii, k, kc);
#if defined(RT_EVOLVE_FLUX) || defined(HYDRO_SPH)
                    local.ET[k] = kc[ii].ET[k];
#endif
#ifdef RT_EVOLVE_FLUX
                    local.Rad_Flux[k] = kc[ii].Rad_Flux_Pred[k];
#endif
#if defined(RT_EVOLVE_INTENSITIES)
                    for(int k2=0;k2<N_RT_INTENSITY_BINS;k2++) {local.Rad_Intensity_Pred[k][k2] = kc[ii].Rad_Intensity_Pred[k][k2];}
#endif
                }
#ifdef RT_INFRARED
                local.Radiation_Temperature = kc[ii].Radiation_Temperature;
#endif
#endif
#ifdef COSMIC_RAY_FLUID
                for(int k=0;k<N_CR_PARTICLE_BINS;k++) {
                    local.CosmicRayDiffusionCoeff[k] = kc[ii].CosmicRayDiffusionCoeff[k];
                    local.CosmicRayFlux[k] = kc[ii].CosmicRayFluxPred[k];
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                    for(int k2=0;k2<2;k2++) {local.CosmicRayAlfvenEnergy[k][k2] = kc[ii].CosmicRayAlfvenEnergyPred[k][k2];}
#endif
#ifdef CRFLUID_EVOLVE_SPECTRUM
                    local.CR_number_to_energy_ratio[k] = CR_return_flux_number_to_energy_ratio(ii, k, kc);
#endif
                }
#endif
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)
                local.CompositionType = kc[ii].CompositionType;
#endif
#ifdef EOS_ELASTIC
                local.RecentYieldMemory = kc[ii].RecentYieldMemory;
#endif
#ifdef GALSF_SUBGRID_WINDS
                local.DelayTime = kc[ii].DelayTime;
#endif

                struct hydro_data_out out;
                memset(&out, 0, sizeof(out));
                struct kernel_hydra kernel;
                memset(&kernel, 0, sizeof(kernel));
                struct Conserved_var_Riemann Fluxes;

                kernel.h_i = local.KernelRadius;
                kernel.sound_i = local.SoundSpeed;
                kernel.spec_egy_u_i = local.InternalEnergyPred;
                out.MaxSignalVel = kernel.sound_i;
#ifdef MAGNETIC
                {
                    double fac_magnetic_pressure_loc = 1.0 / All.cf_atime;
                    kernel.b2_i = local.BPred.norm_sq();
                    kernel.alfven2_i = kernel.b2_i * fac_magnetic_pressure_loc / local.Density;
                    kernel.alfven2_i = DMIN(kernel.alfven2_i, 1000. * kernel.sound_i * kernel.sound_i);
                }
#endif
                const struct hydro_row_precomp row_precomp = hydro_row_precomp_init(local);
                const int64_t pair_shift = pair_starts ? pair_starts[aa] - offsets[aa] : 0;
                for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++)
                {
                    struct transport_substep_pair_geom *geom_slot =
                        ((kmode == HYDRO_PAIR_SUBSTEP_FIRST || kmode == HYDRO_PAIR_SUBSTEP_COOLING_REPLAY)
                         && kgeom != nullptr && idx < kgeom_pairs)
                        ? &kgeom[idx] : nullptr;
                    if(kmode == HYDRO_PAIR_SUBSTEP_FIRST && geom_slot) {
#ifdef HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE
                        geom_slot->Face_Area_Norm = -1.0; /* early-skip sentinel before any possible skip */
#else
                        geom_slot->Face_Area_Norm = 0.0;  /* sentinel before any possible skip */
#endif
                    }
                    int j = neighbors[idx + pair_shift];
#ifdef HYDRO_MULTIFLUID
                    if(!same_lagrangian_fluid_id(kp[ii].FluidType, kp[j].FluidType)) {continue;}
#endif
                    hydro_accumulate_neighbor<true>(local, out, kernel, Fluxes, j,
                                                    local.dt_hydrostep_i, kp, kc,
                                                    kTimeBinActive, kNeedWakeup, kWakeupDirty,
                                                    kmode, kvsig ? &kvsig[idx] : nullptr,
                                                    row_precomp, geom_slot, kp_write);
                }

                if(kdirect_out) {
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_ENERGY)
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                        double val = out.Dt_Rad_E_gamma[kf];
#if defined(TRANSPORT_SUBCYCLE) && defined(RT_RAD_PRESSURE_FORCES)
                        val += kc_write[ii].Dt_Rad_E_gamma_Work[kf];
#endif
                        kc_write[ii].Dt_Rad_E_gamma[kf] = val;
                    }
#elif defined(TRANSPORT_SUBCYCLE) && defined(RT_RAD_PRESSURE_FORCES) && defined(RT_EVOLVE_ENERGY)
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[ii].Dt_Rad_E_gamma[kf] = kc_write[ii].Dt_Rad_E_gamma_Work[kf];}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[ii].Dt_Rad_Flux[kf] = out.Dt_Rad_Flux[kf];}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_INFRARED)
                    kc_write[ii].Dt_Rad_E_gamma_T_weighted_IR = out.Dt_Rad_E_gamma_T_weighted_IR;
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_INTENSITIES)
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {for(int k_dir = 0; k_dir < N_RT_INTENSITY_BINS; k_dir++) {kc_write[ii].Dt_Rad_Intensity[kf][k_dir] = out.Dt_Rad_Intensity[kf][k_dir];}}
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) for(int km = 0; km < 9; km++) {kc_write[ii].CBE_Rad_moments_dt[kf][kb][km] = out.CBE_Rad_moments_dt[kf][kb][km];}
#ifdef RT_INFRARED
                    for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) {kc_write[ii].CBE_Rad_IR_S_dt[kb] = out.CBE_Rad_IR_S_dt[kb];}
#endif
#endif
#ifdef COSMIC_RAY_FLUID
                    for(int kb = 0; kb < N_CR_PARTICLE_BINS; kb++) {
                        double cr_dt = out.DtCosmicRayEnergy[kb];
#if defined(TRANSPORT_SUBCYCLE) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && !defined(CRFLUID_EVOLVE_SPECTRUM)
                        cr_dt += kc_write[ii].DtCosmicRayEnergy_StreamingLoss[kb];
#endif
                        kc_write[ii].DtCosmicRayEnergy[kb] = cr_dt;
#if defined(CRFLUID_EVOLVE_SPECTRUM)
                        kc_write[ii].DtCosmicRay_Number_in_Bin[kb] = out.DtCosmicRay_Number_in_Bin[kb];
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                        for(int kAlf = 0; kAlf < 2; kAlf++) {kc_write[ii].DtCosmicRayAlfvenEnergy[kb][kAlf] = out.DtCosmicRayAlfvenEnergy[kb][kAlf];}
#endif
                    }
#endif
                } else {
                    kout[aa] = out;
                }
            };
            const bool host_dynamic = (gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)num_active) != 0);
            if(exec_on_host) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) if(host_dynamic)
#endif
                for(int aa = 0; aa < num_active; aa++) {hydro_substep_body(aa);}
            } else {
                gizmo_gpu_kernel_launch_host_dynamic("hydro_substep_kernel", num_active, host_dynamic, hydro_substep_body);
            }
        } else {
        auto hydro_body = KOKKOS_LAMBDA(int aa) {
            int ii = active[aa];
            if(kdirect_out) {
                if(kp[ii].Type != 0) {return;} /* non-gas slots have no CellP entry */
                if(kp[ii].Mass <= 0) {
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_ENERGY)
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[ii].Dt_Rad_E_gamma[kf] = 0;}
#elif defined(RT_RAD_PRESSURE_FORCES) && defined(RT_EVOLVE_ENERGY)
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[ii].Dt_Rad_E_gamma[kf] = 0;}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[ii].Dt_Rad_Flux[kf] = {};}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_INFRARED)
                    kc_write[ii].Dt_Rad_E_gamma_T_weighted_IR = 0;
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_INTENSITIES)
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {for(int k_dir = 0; k_dir < N_RT_INTENSITY_BINS; k_dir++) {kc_write[ii].Dt_Rad_Intensity[kf][k_dir] = 0;}}
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
                    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) for(int km = 0; km < 9; km++) {kc_write[ii].CBE_Rad_moments_dt[kf][kb][km] = 0;}
#ifdef RT_INFRARED
                    for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) {kc_write[ii].CBE_Rad_IR_S_dt[kb] = 0;}
#endif
#endif
#ifdef COSMIC_RAY_FLUID
                    for(int kb = 0; kb < N_CR_PARTICLE_BINS; kb++) {
                        kc_write[ii].DtCosmicRayEnergy[kb] = 0;
#if defined(CRFLUID_EVOLVE_SPECTRUM)
                        kc_write[ii].DtCosmicRay_Number_in_Bin[kb] = 0;
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                        for(int kAlf = 0; kAlf < 2; kAlf++) {kc_write[ii].DtCosmicRayAlfvenEnergy[kb][kAlf] = 0;}
#endif
                    }
#endif
                    return;
                }
            }

            /* particle2in equivalent: load searching particle data */
            struct hydro_data_in local;
            memset(&local, 0, sizeof(local));
            local.Pos = kp[ii].Pos;
            local.Vel = kc[ii].VelPred;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            local.ParticleVel = kc[ii].ParticleVel; /* the faces move with the mesh-generating points, not with the fluid */
#endif
            local.KernelRadius = kp[ii].KernelRadius;
            local.Mass = kp[ii].Mass;
            local.Density = kc[ii].Density;
            local.Pressure = kc[ii].Pressure;
            local.ConditionNumber = kc[ii].ConditionNumber;
#ifdef MHD_CONSTRAINED_GRADIENT
            if(kc[ii].FlagForConstrainedGradients == 0) {local.ConditionNumber *= -1;} /* sign encodes gradient flag status, matching particle2in_hydra */
#endif
            local.FaceClosureError = kc[ii].FaceClosureError;
            local.InternalEnergyPred = kc[ii].InternalEnergyPred;
            local.SoundSpeed = kc[ii].effective_soundspeed();
            local.dt_hydrostep_i = get_particle_timestep_in_physical(ii, kp);
            local.dt_hydrostep_i *= (double)transport_level_span_of_row(klevels, aa);   /* the face limiters act over the sub-steps this row's update covers */
            local.DrkernNgbFactor = kp[ii].DrkernNgbFactor;
#ifdef EOS_ANEOS
            local.Temperature = kc[ii].Temperature;
#endif
            local.Gradients.Density = kc[ii].Gradients.Density;
            local.Gradients.Pressure = kc[ii].Gradients.Pressure;
            local.Gradients.Velocity = kc[ii].Gradients.Velocity;
            local.NV_T = kc[ii].NV_T;
            local.TimeBin = kp[ii].TimeBin;
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
            local.CBE_Rad_dt_face=get_particle_timestep_in_physical(ii,kp);
            for(int kf=0;kf<N_RT_FREQ_BINS;kf++) {
                local.Rad_Kappa[kf]=kc[ii].Rad_Kappa[kf];
                for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++)
                    local.CBE_Rad_moments_pred[kf][kb][km]=kc[ii].CBE_Rad_moments_pred[kf][kb][km];
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
                for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++) for(int kd=0;kd<3;kd++)
                    local.CBE_Rad_gradients[kf][kb][km][kd]=kc[ii].CBE_Rad_gradients[kf][kb][km][kd];
#endif
            }
#ifdef RT_INFRARED
            for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
                local.CBE_Rad_IR_S_pred[kb]=kc[ii].CBE_Rad_IR_S_pred[kb];
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
                for(int kd=0;kd<3;kd++) local.CBE_Rad_IR_S_gradients[kb][kd]=kc[ii].CBE_Rad_IR_S_gradients[kb][kd];
#endif
            }
#endif
#endif
#ifdef MAGNETIC
            local.BPred = kc[ii].Bfield(); /* Bfield() = BPred * Density/Mass: convert from mass-weighted storage to physical B */
            local.Gradients.B = kc[ii].Gradients.B;
#ifdef MHD_BATTERY_MECHANISMS
#if (MHD_BATTERY_MECHANISMS & 1)
            local.Gradients.ElectronNumberDensity = kc[ii].Gradients.ElectronNumberDensity;
            local.Gradients.ElectronTemperature = kc[ii].Gradients.ElectronTemperature;
#endif
#endif
#ifdef DIVBCLEANING_DEDNER
            local.PhiPred = kc[ii].PhiPred / kp[ii].Mass;
            local.Gradients.Phi = kc[ii].Gradients.Phi;
#endif
#ifdef MHD_MODIFIED_GRADIENT
            local.MG_cgcoeff = kc[ii].MG_cgcoeff;
            local.MG_piece_token = kc[ii].MG_piece_token;
            local.MG_envelope = kc[ii].MG_envelope;
#endif
#endif
#ifdef DOGRAD_INTERNAL_ENERGY
            local.Gradients.InternalEnergy = kc[ii].Gradients.InternalEnergy;
#endif
#ifdef DOGRAD_SOUNDSPEED
            local.Gradients.SoundSpeed = kc[ii].Gradients.SoundSpeed;
#endif
#if defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME))
            for(int k=0;k<NUM_METAL_SPECIES;k++) {local.Metallicity[k] = kp[ii].Metallicity[k];}
#endif
#ifdef COSMIC_RAY_FLUID
            for(int k=0;k<N_CR_PARTICLE_BINS;k++) {local.CosmicRayPressure[k] = Get_Gas_CosmicRayPressure(ii, k, kc);}
#endif
#ifdef CONDUCTION
            local.Kappa_Conduction = kc[ii].Kappa_Conduction;
#endif
#ifdef VISCOSITY
            local.Eta_ShearViscosity = kc[ii].Eta_ShearViscosity;
            local.Zeta_BulkViscosity = kc[ii].Zeta_BulkViscosity;
#endif
#ifdef TURB_DIFFUSION
            local.TD_DiffCoeff = kc[ii].TD_DiffCoeff;
#endif
#if defined(KERNEL_CRK_FACES)
            for(int k=0;k<16;k++) {local.Tensor_CRK_Face_Corrections[k] = kc[ii].Tensor_CRK_Face_Corrections[k];}
#endif
#ifdef HYDRO_SPH
            local.DrkernHydroSumFactor = kc[ii].DrkernHydroSumFactor;
#if defined(SPHAV_CD10_VISCOSITY_SWITCH)
            local.alpha = kc[ii].alpha_limiter * kc[ii].alpha;
#else
            local.alpha = kc[ii].alpha_limiter;
#endif
#endif
#ifdef HYDRO_PRESSURE_SPH
            local.EgyWtRho = kc[ii].EgyWtDensity;
#endif
#ifdef MHD_NON_IDEAL
            local.Eta_MHD_OhmicResistivity_Coeff = kc[ii].Eta_MHD_OhmicResistivity_Coeff;
            local.Eta_MHD_HallEffect_Coeff = kc[ii].Eta_MHD_HallEffect_Coeff;
            local.Eta_MHD_AmbiPolarDiffusion_Coeff = kc[ii].Eta_MHD_AmbiPolarDiffusion_Coeff;
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
            local.NonIdealMHDFlux = kc[ii].NonIdealMHDFluxPred;
#endif
#endif
#if defined(SPH_TP12_ARTIFICIAL_RESISTIVITY)
            local.Balpha = kc[ii].Balpha;
#endif
#if defined(TURB_DIFF_METALS) && !defined(TURB_DIFF_METALS_LOWORDER)
            for(int k=0;k<NUM_METAL_SPECIES;k++) {local.Gradients.Metallicity[k] = kc[ii].Gradients.Metallicity[k];}
#endif
#if defined(GALSF_ISMDUSTCHEM_MODEL) && (defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME)))
            /* local.Metallicity field gated by TURB_DIFF_METALS||(METALS&&MFV)
             * in hydro_structs.h:129 — original bare ISMDUSTCHEM gate here
             * was over-broad and never compiled for METALS+MFM+ISMDC. */
            for(int ki=0;ki<ismdc_n;ki++) {local.Metallicity[ISMDUSTCHEM_SPECIES_OFFSET_IN_METALLICITY+ki] = ismdc[aa*ismdc_n+ki];}
#endif
#ifdef CHIMES_TURB_DIFF_IONS
            for(int k=0;k<All.ChimesNumSpecies;k++) {local.ChimesNIons[k] = kc[ii].ChimesNIons[k];}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
            for(int k=0;k<N_RT_FREQ_BINS;k++) {local.Gradients.Rad_E_gamma_ET[k] = kc[ii].Gradients.Rad_E_gamma_ET[k];}
#endif
#if defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX)
            for(int k=0;k<N_RT_FREQ_BINS;k++) {
                for(int k2=0;k2<3;k2++) {local.Gradients.Rad_E_gamma_Grad[k][k2] = kc[ii].Gradients.Rad_E_gamma_Grad[k][k2];}
                for(int k2=0;k2<3;k2++) {for(int k3=0;k3<3;k3++) {local.Gradients.Rad_Flux_Grad[k][k2][k3] = kc[ii].Gradients.Rad_Flux_Grad[k][k2][k3];}}
            }
#endif
#ifdef RT_SOLVER_EXPLICIT
            for(int k=0;k<N_RT_FREQ_BINS;k++) {
                local.Rad_E_gamma[k] = kc[ii].Rad_E_gamma_Pred[k];
                local.Rad_Kappa[k] = kc[ii].Rad_Kappa[k];
                local.RT_DiffusionCoeff[k] = rt_diffusion_coefficient(ii, k, kc);
#if defined(RT_EVOLVE_FLUX) || defined(HYDRO_SPH)
                local.ET[k] = kc[ii].ET[k];
#endif
#ifdef RT_EVOLVE_FLUX
                local.Rad_Flux[k] = kc[ii].Rad_Flux_Pred[k];
#endif
#if defined(RT_EVOLVE_INTENSITIES)
                for(int k2=0;k2<N_RT_INTENSITY_BINS;k2++) {local.Rad_Intensity_Pred[k][k2] = kc[ii].Rad_Intensity_Pred[k][k2];}
#endif
            }
#ifdef RT_INFRARED
            local.Radiation_Temperature = kc[ii].Radiation_Temperature;
#endif
#endif
#ifdef COSMIC_RAY_FLUID
            for(int k=0;k<N_CR_PARTICLE_BINS;k++) {
                local.CosmicRayDiffusionCoeff[k] = kc[ii].CosmicRayDiffusionCoeff[k];
                local.CosmicRayFlux[k] = kc[ii].CosmicRayFluxPred[k];
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                for(int k2=0;k2<2;k2++) {local.CosmicRayAlfvenEnergy[k][k2] = kc[ii].CosmicRayAlfvenEnergyPred[k][k2];}
#endif
#ifdef CRFLUID_EVOLVE_SPECTRUM
                local.CR_number_to_energy_ratio[k] = CR_return_flux_number_to_energy_ratio(ii, k, kc);
#endif
            }
#endif
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)
            local.CompositionType = kc[ii].CompositionType;
#endif
#ifdef EOS_ELASTIC
            for(int k=0;k<3;k++) {for(int k2=0;k2<3;k2++) {local.Elastic_Stress_Tensor[k][k2] = kc[ii].Elastic_Stress_Tensor_Pred[k][k2];}}
            local.RecentYieldMemory = kc[ii].RecentYieldMemory;
#ifdef EOS_ELASTIC_MELT
            local.StrengthFraction = kc[ii].StrengthFractionPred;
#endif
#endif
#if defined(EOS_DAMAGE_POROSITY) && ((EOS_DAMAGE_POROSITY) & 1)
            local.Damage = kc[ii].Damage;
#endif
#ifdef GALSF_SUBGRID_WINDS
            local.DelayTime = kc[ii].DelayTime;
#endif

            /* Initialize output and workspace */
            struct hydro_data_out out;
            memset(&out, 0, sizeof(out));
            struct kernel_hydra kernel;
            memset(&kernel, 0, sizeof(kernel));
            struct Conserved_var_Riemann Fluxes;

            kernel.h_i = local.KernelRadius;
            kernel.sound_i = local.SoundSpeed;
            kernel.spec_egy_u_i = local.InternalEnergyPred;
            out.MaxSignalVel = kernel.sound_i; /* must match hydro_evaluate.h line 82 */
#ifdef MAGNETIC
            {
                double fac_magnetic_pressure_loc = 1.0 / All.cf_atime; /* B*B*fac = pressure units */
                kernel.b2_i = local.BPred.norm_sq(); /* raw B^2, without fac_magnetic_pressure */
                kernel.alfven2_i = kernel.b2_i * fac_magnetic_pressure_loc / local.Density;
                kernel.alfven2_i = DMIN(kernel.alfven2_i, 1000. * kernel.sound_i * kernel.sound_i);
            }
#endif

            /* Precompute row-invariant geometry once per active particle */
            const struct hydro_row_precomp row_precomp = hydro_row_precomp_init(local);

            const int64_t pair_shift = pair_starts ? pair_starts[aa] - offsets[aa] : 0;
            /* Accumulate over symmetric neighbors */
            for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++)
            {
                struct transport_substep_pair_geom *geom_slot =
                    (kmode == HYDRO_PAIR_SUBSTEP_FIRST && kgeom != nullptr && idx < kgeom_pairs)
                    ? &kgeom[idx] : nullptr;
                if(geom_slot) {geom_slot->Face_Area_Norm = 0.0;} /* sentinel before any possible skip */
                int j = neighbors[idx + pair_shift];
#ifdef HYDRO_MULTIFLUID
                if(!same_lagrangian_fluid_id(kp[ii].FluidType, kp[j].FluidType)) {continue;} /* different fluids exchange no fluxes, as in the hydro pass */
#endif
                hydro_accumulate_neighbor<false>(local, out, kernel, Fluxes, j,
                                          local.dt_hydrostep_i, kp, kc,
                                          kTimeBinActive, kNeedWakeup, kWakeupDirty,
                                          kmode, kvsig ? &kvsig[idx] : nullptr,
                                          row_precomp, geom_slot, kp_write);
            }

            /* Store output for this particle */
            if(kdirect_out) {
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_ENERGY)
                for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
                    double val = out.Dt_Rad_E_gamma[kf];
#if defined(TRANSPORT_SUBCYCLE) && defined(RT_RAD_PRESSURE_FORCES)
                    val += kc_write[ii].Dt_Rad_E_gamma_Work[kf];
#endif
                    kc_write[ii].Dt_Rad_E_gamma[kf] = val;
                }
#elif defined(TRANSPORT_SUBCYCLE) && defined(RT_RAD_PRESSURE_FORCES) && defined(RT_EVOLVE_ENERGY)
                for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[ii].Dt_Rad_E_gamma[kf] = kc_write[ii].Dt_Rad_E_gamma_Work[kf];}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[ii].Dt_Rad_Flux[kf] = out.Dt_Rad_Flux[kf];}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_INFRARED)
                kc_write[ii].Dt_Rad_E_gamma_T_weighted_IR = out.Dt_Rad_E_gamma_T_weighted_IR;
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_INTENSITIES)
                for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {for(int k_dir = 0; k_dir < N_RT_INTENSITY_BINS; k_dir++) {kc_write[ii].Dt_Rad_Intensity[kf][k_dir] = out.Dt_Rad_Intensity[kf][k_dir];}}
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
                for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) for(int km = 0; km < 9; km++) {kc_write[ii].CBE_Rad_moments_dt[kf][kb][km] = out.CBE_Rad_moments_dt[kf][kb][km];}
#ifdef RT_INFRARED
                for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) {kc_write[ii].CBE_Rad_IR_S_dt[kb] = out.CBE_Rad_IR_S_dt[kb];}
#endif
#endif
#ifdef COSMIC_RAY_FLUID
                for(int kb = 0; kb < N_CR_PARTICLE_BINS; kb++) {
                    double cr_dt = out.DtCosmicRayEnergy[kb];
#if defined(TRANSPORT_SUBCYCLE) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && !defined(CRFLUID_EVOLVE_SPECTRUM)
                    cr_dt += kc_write[ii].DtCosmicRayEnergy_StreamingLoss[kb];
#endif
                    kc_write[ii].DtCosmicRayEnergy[kb] = cr_dt;
#if defined(CRFLUID_EVOLVE_SPECTRUM)
                    kc_write[ii].DtCosmicRay_Number_in_Bin[kb] = out.DtCosmicRay_Number_in_Bin[kb];
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                    for(int kAlf = 0; kAlf < 2; kAlf++) {kc_write[ii].DtCosmicRayAlfvenEnergy[kb][kAlf] = out.DtCosmicRayAlfvenEnergy[kb][kAlf];}
#endif
                }
#endif
            } else {
                kout[aa] = out;
            }
        }; /* end KOKKOS_LAMBDA */
        if(exec_on_host) {
            const bool host_dynamic = (gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)num_active) != 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) if(host_dynamic)
#endif
            for(int aa = 0; aa < num_active; aa++) {hydro_body(aa);}
        } else {
            gizmo_gpu_kernel_launch("hydro_kernel", num_active, hydro_body);
        }
        } /* end else hydro pass */
#if defined(TRANSPORT_SUBCYCLE) && defined(KOKKOS_ENABLE_CUDA)
        g_tsub_hbm_in_use = 0;
#endif
        }
    }

    /* Copy output back to host (already written in place on host zero-copy or direct CellP path) */
    if(!host_zero_copy && !use_direct_cellp && num_active > 0) {
        memcpy(out_host, d_out, (size_t)num_active * sizeof(struct hydro_data_out));
    }

    /* Copy wakeup flag back (Kokkos::fence() above guarantees visibility before read/return) */
    if(d_NeedToWakeup) {
        if(*d_NeedToWakeup) {NeedToWakeupParticles_local = 1;}
        g_hydro_eval_last_call_had_wakeup = (*d_NeedToWakeup != 0) ? 1 : 0;
    }

    /* SPARSE scatter (replaces former full-num_total loop). The kernel writes
     * only P_gpu[j].wakeup (atomic_max) — and only for j's that appear in the CSR neighbors[].
     * Skip when P_gpu aliases P_host directly (already updated in place). */
    if((substep_mode == HYDRO_PAIR_SUBSTEP_FIRST || substep_mode == HYDRO_PAIR_SUBSTEP_COOLING_REPLAY) && P_gpu != P_host) {   /* later sub-steps raise no wake-ups */
        for(int aa = 0; aa < num_active; aa++) {
            const int64_t len = csr_offsets_host[aa + 1] - csr_offsets_host[aa];
            const int64_t start = host_pair_starts ? host_pair_starts[aa] : csr_offsets_host[aa];
            for(int64_t idx = start; idx < start + len; idx++) {
                const int j = csr_neighbors_host[idx];
                P_host[j].wakeup = P_gpu[j].wakeup;
            }
        }
    }

    /* Cleanup SharedSpace (P/CellP owned by arena — do NOT free here). */
#if defined(GALSF_ISMDUSTCHEM_MODEL)
    if(d_ismdc) { Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_ismdc); }
#endif
    if(!host_zero_copy) {
        if(d_out)           {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_out);}
        if(d_NeedToWakeup)  {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_NeedToWakeup);}
        if(d_TimeBinActive) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_TimeBinActive);}
        if(!use_dev_csr) {
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_active);
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_neighbors);
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_offsets);
        }
    }
    if(!exec_on_host) {gpu_particles_arena_invalidate();}

}

#ifdef TRANSPORT_GRADIENTS_DIRECT_FASTPATH
#ifdef TRANSPORT_GRADIENTS_FUSE_RT_KAPPAS_GPU
KOKKOS_INLINE_FUNCTION
static void transport_grad_rt_update_kappas_sync(int cell_idx, int update_gas_and_ir_kappas,
                                                 struct particle_data *kp,
                                                 struct gas_cell_data *kc,
                                                 struct gas_cell_data *kc_write)
{
    rt_update_kappas_for_cell(cell_idx, update_gas_and_ir_kappas, kp, kc);
    if(kc != kc_write) {
        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {kc_write[cell_idx].Rad_Kappa[kf] = kc[cell_idx].Rad_Kappa[kf];}
#ifdef RT_INFRARED
        kc_write[cell_idx].Dust_Temperature      = kc[cell_idx].Dust_Temperature;
        kc_write[cell_idx].Radiation_Temperature = kc[cell_idx].Radiation_Temperature;
#endif
    }
}
#endif

/* Direct fused Kokkos kernel for transported-fields-only gradient refresh
 * (TRANSPORT_SUBCYCLE_REFRESH_GRADIENTS across CR, M1, FLD, and OTVET).
 * Replaces Mode-A ActiveData / AccumData staging and replays cached 24-byte
 * pair weights (plus 1-byte pair mask & MyFloat MaxDistance when slope-limited)
 * on s > 0 for the later-active prefix, writing normalized + slope-limited
 * gradients, flux limiters, and simple CR diffusion coefficients directly into CellP[i]. */
void transport_gradients_evaluate_gpu(
    struct particle_data *P_host, struct gas_cell_data *CellP_host,
    int num_total, int *active_indices_host, int num_active,
    int64_t *csr_offsets_host, int *csr_neighbors_host, int64_t csr_total_pairs,
    int transport_sub, struct transport_grad_pair_weight *grad_weights, int64_t grad_weight_pairs,
    int run_on_host, int update_gas_and_ir_kappas,
    unsigned char *grad_mask, MyFloat *grad_maxdist, int grad_maxdist_rows)
{
    (void)update_gas_and_ir_kappas;
    (void)grad_mask; (void)grad_maxdist; (void)grad_maxdist_rows;
    if(num_active <= 0) {return;}
    const bool exec_on_host = (run_on_host != 0 && gizmo_gpu_default_space_is_host() == 0);
    struct particle_data *P_gpu = P_host;
    struct gas_cell_data *CellP_gpu = CellP_host;
    if(!exec_on_host) {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        gpu_particles_arena_set_site("density_gpu_transport_grad");
        gpu_particles_arena_acquire(num_total, P_host, CellP_host);
        P_gpu = gpu_particles_arena_P();
        CellP_gpu = gpu_particles_arena_CellP();
    }

    const bool host_zero_copy = (gizmo_gpu_default_space_is_host() != 0) || exec_on_host;
    const int64_t *host_pair_starts = transport_subcycle_pair_starts();
    const int64_t *pair_starts = nullptr;
    const bool use_dev_csr = !host_zero_copy && g_substep_dev_csr_active
                          && num_active <= g_substep_dev_csr_rows && csr_total_pairs <= g_substep_dev_csr_pairs;
    int64_t *d_offsets = nullptr;
    int *d_neighbors = nullptr;
    int *d_active = nullptr;

    if(host_zero_copy) {
        pair_starts = host_pair_starts;
        d_offsets = csr_offsets_host;
        d_neighbors = csr_neighbors_host;
        d_active = active_indices_host;
    } else if(use_dev_csr) {
        pair_starts = g_substep_dev_pair_starts;
        d_offsets = g_substep_dev_offsets;
        d_neighbors = g_substep_dev_neighbors;
        d_active = g_substep_dev_active;
    } else {
        const size_t d_offsets_bytes   = (size_t)(num_active + 1) * sizeof(int64_t);
        const size_t d_neighbors_bytes = (size_t)((csr_total_pairs > 0) ? csr_total_pairs : 1) * sizeof(int);
        const size_t d_active_bytes    = (size_t)num_active * sizeof(int);
        d_offsets   = (int64_t *) gizmo_gpu_alloc_shared(d_offsets_bytes, NULL);
        d_neighbors = (int *)     gizmo_gpu_alloc_shared(d_neighbors_bytes, NULL);
        d_active    = (int *)     gizmo_gpu_alloc_shared(d_active_bytes, NULL);
        if(!d_offsets || !d_neighbors || !d_active) {
            if(d_active)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_active);}
            if(d_neighbors) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_neighbors);}
            if(d_offsets)   {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_offsets);}
            char msg[256];
            snprintf(msg, sizeof(msg),
                     "transport_gradients_evaluate_gpu: could not stage CSR (%.1f MB) for %d active cells",
                     (double)(d_offsets_bytes + d_neighbors_bytes + d_active_bytes) / (1024.0 * 1024.0),
                     num_active);
            gizmo_request_controlled_stop(7715, msg, __FILE__, __LINE__, __FUNCTION__);
            return;
        }
        memcpy(d_offsets, csr_offsets_host, d_offsets_bytes);
        hydro_copy_csr_neighbors(d_neighbors, csr_neighbors_host, csr_offsets_host,
                                 host_pair_starts, num_active, csr_total_pairs);
        memcpy(d_active, active_indices_host, d_active_bytes);
    }

    {
        int64_t *offsets = d_offsets;
        int *neighbors = d_neighbors;
        int *active = d_active;
        struct particle_data *kp = P_gpu;
        struct gas_cell_data *kc = CellP_gpu;
        struct gas_cell_data *kc_write = CellP_gpu;
        const int ksub = transport_sub;
        const int k_update_ir_kappas = update_gas_and_ir_kappas;
        (void)k_update_ir_kappas;
        struct transport_grad_pair_weight *kweights = grad_weights;
        const int64_t kweight_pairs = grad_weight_pairs;
        unsigned char *kmask = grad_mask;
        MyFloat *kmaxdist = grad_maxdist;
        const int kmaxdist_rows = grad_maxdist_rows;
        (void)kmask; (void)kmaxdist; (void)kmaxdist_rows;

#if defined(TRANSPORT_SUBCYCLE) && defined(KOKKOS_ENABLE_CUDA)
        TsubHbmInUseGuard tsub_hbm_guard{&g_tsub_hbm_in_use};
        {
            const int full_act_n = use_dev_csr ? g_substep_dev_csr_rows : num_active;
            const int64_t full_pair_n = use_dev_csr ? g_substep_dev_csr_pairs : csr_total_pairs;
            tsub_hbm_prepare_read_mirror(host_zero_copy, num_total, num_active, csr_total_pairs,
                                         All.Transport_Subcycle_N,
                                         use_dev_csr, full_act_n, full_pair_n,
                                         d_active, d_neighbors,
                                         P_gpu, CellP_gpu, &kp, &kc);
        }
#endif

        const bool host_dynamic = (gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)num_active) != 0);
        auto grad_body = KOKKOS_LAMBDA(int aa) {
            const int i = active[aa];
            const bool enabled = (kp[i].Mass > 0 && kc[i].Density > 0);
            if(!enabled) {
#ifdef COSMIC_RAY_FLUID
                for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {kc_write[i].Gradients.CosmicRayPressure[k] = {};}
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && defined(CRFLUID_DIFFUSION_DEVICE_SUPPORTED)
                for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {kc_write[i].CosmicRayDiffusionCoeff[k] = 0;}
#endif
#endif
#ifdef RT_COMPGRAD_EDDINGTON_TENSOR
                for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                    kc_write[i].Gradients.Rad_E_gamma_ET[k] = {};
#ifdef RT_FLUXLIMITER
                    kc_write[i].Rad_Flux_Limiter[k] = 1.0;
#endif
                }
#endif
#ifdef TRANSPORT_GRADIENTS_FUSE_RT_KAPPAS_GPU
                transport_grad_rt_update_kappas_sync(i, k_update_ir_kappas, kp, kc, kc_write);
#endif
                if(ksub == 0 && kweights != nullptr) {
                    for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++) {
                        if(idx < kweight_pairs) {
                            kweights[idx].w[0] = kweights[idx].w[1] = kweights[idx].w[2] = 0.0;
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
                            if(kmask != nullptr) {kmask[idx] = 0;}
#endif
                        }
                    }
                }
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
                if(ksub == 0 && kmaxdist != nullptr && aa < kmaxdist_rows) {kmaxdist[aa] = 0;}
#endif
                return;
            }

            const Vec3<MyDouble> pos_i = kp[i].Pos;
            const double h_i = kp[i].KernelRadius;
            const double h2_i = h_i * h_i;
            const int sph_gradients_flag_i = SHOULD_I_USE_SPH_GRADIENTS(kc[i].ConditionNumber);
            const int kernel_mode_i = sph_gradients_flag_i ? 0 : -1;
            double hinv = 0, hinv3 = 0, hinv4 = 0;
            const int64_t row_beg = offsets[aa], row_end = offsets[aa + 1];
            const int64_t pair_shift = pair_starts ? pair_starts[aa] - row_beg : 0;
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
            const bool use_cached_grad = (ksub > 0 && kweights != nullptr && kmask != nullptr && kmaxdist != nullptr && aa < kmaxdist_rows && row_end <= kweight_pairs);
            const bool need_geom = !use_cached_grad;
            MyFloat max_dist_i = use_cached_grad ? kmaxdist[aa] : (MyFloat)0;
#else
            const bool use_cached_grad = (ksub > 0 && kweights != nullptr && row_end <= kweight_pairs);
            const bool need_geom = !use_cached_grad;
#endif
            if(need_geom && h_i > 0) {kernel_hinv(h_i, &hinv, &hinv3, &hinv4);}

#ifdef COSMIC_RAY_FLUID
            double local_pCR[N_CR_PARTICLE_BINS];
            double g_cr[N_CR_PARTICLE_BINS][3];
            const double cr_inv_vol_i = (kc[i].Mass > 0 && kc[i].Density > 0) ? (kc[i].Density / kc[i].Mass) : 0.0;
            for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
                double ecr_i = kc[i].CosmicRayEnergyPred[k];
                local_pCR[k] = (ecr_i > 0) ? ((GAMMA_COSMICRAY(k) - 1.) * ecr_i * cr_inv_vol_i) : 0.0;
                g_cr[k][0] = g_cr[k][1] = g_cr[k][2] = 0.0;
            }
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
            const double V_i = (MyFloat)kp[i].Mass / (MyDouble)kc[i].Density;
            const double V_i_inv = 1.0 / V_i;
            double local_rad_n[N_RT_FREQ_BINS];
            double g_rt[N_RT_FREQ_BINS][3];
#ifdef RT_COMPGRAD_ET_IN_NGB_LOOP
            SymmetricTensor2<MyFloat> local_et[N_RT_FREQ_BINS];
            SymmetricTensor2<MyFloat> g_rt_et[N_RT_FREQ_BINS][3];
#endif
            struct TransportGradDirectPasser {
                Vec3<MyDouble> Gradients_Rad_E_gamma[N_RT_FREQ_BINS];
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
                struct {
                    MyFloat Rad_E_gamma[N_RT_FREQ_BINS];
                } Maxima, Minima;
#endif
            } pass = {};
            for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                local_rad_n[k] = kc[i].Rad_E_gamma_Pred[k] * V_i_inv;
                g_rt[k][0] = g_rt[k][1] = g_rt[k][2] = 0.0;
#ifdef RT_COMPGRAD_ET_IN_NGB_LOOP
                local_et[k] = kc[i].ET[k];
                for(int c = 0; c < 3; c++) {g_rt_et[k][c] = {};}
#endif
            }
#endif

            for(int64_t idx = row_beg; idx < row_end; idx++) {
                const int j = neighbors[idx + pair_shift];
                double wx = 0.0, wy = 0.0, wz = 0.0;
                bool do_weight = true;
                if(use_cached_grad) {
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
                    const unsigned char m = kmask[idx];
                    if(m == 0) {continue;}
                    do_weight = (m == 1);
                    if(do_weight) {
                        wx = kweights[idx].w[0];
                        wy = kweights[idx].w[1];
                        wz = kweights[idx].w[2];
                    }
#else
                    wx = kweights[idx].w[0];
                    wy = kweights[idx].w[1];
                    wz = kweights[idx].w[2];
                    if(wx == 0.0 && wy == 0.0 && wz == 0.0) {continue;}
#endif
                } else {
                    const bool store_w = (ksub == 0 && kweights != nullptr && idx < kweight_pairs);
                    if(store_w) {
                        kweights[idx].w[0] = kweights[idx].w[1] = kweights[idx].w[2] = 0.0;
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
                        if(kmask != nullptr) {kmask[idx] = 0;}
#endif
                    }
#ifdef HYDRO_MULTIFLUID
                    if(!same_lagrangian_fluid_id(kp[i].FluidType, kp[j].FluidType)) {continue;}
#endif
                    struct kernel_GasGrad kernel;
                    kernel.h_i = h_i;
                    double r2 = 0, h_j = 0;
                    if(!gradient_pair_separation(pos_i, &kernel, j, kp, kc, &r2, &h_j)) {continue;}
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
                    if(!gradient_pair_kernels<false>(&kernel, r2, h_j, hinv, hinv3, hinv4, kernel_mode_i)) {continue;}
                    if(kernel.r > max_dist_i) {max_dist_i = (MyFloat)kernel.r;}
                    if(kernel.r < h_i) {
                        const double wk = gradient_pair_weight(&kernel, sph_gradients_flag_i, kp[j].Mass);
                        wx = -wk * kernel.dp[0];
                        wy = -wk * kernel.dp[1];
                        wz = -wk * kernel.dp[2];
                        do_weight = true;
                        if(store_w) {
                            kweights[idx].w[0] = wx;
                            kweights[idx].w[1] = wy;
                            kweights[idx].w[2] = wz;
                            if(kmask != nullptr) {kmask[idx] = 1;}
                        }
                    } else {
                        do_weight = false;
                        if(store_w && kmask != nullptr) {kmask[idx] = 2;}
                    }
#else
                    if(r2 >= h2_i) {continue;}
                    kernel.r = sqrt(r2);
                    double u = kernel.r * hinv;
                    kernel_main(u, hinv3, hinv4, &kernel.wk_i, &kernel.dwk_i, kernel_mode_i);
                    const double wk = gradient_pair_weight(&kernel, sph_gradients_flag_i, kp[j].Mass);
                    wx = -wk * kernel.dp[0];
                    wy = -wk * kernel.dp[1];
                    wz = -wk * kernel.dp[2];
                    if(store_w) {
                        kweights[idx].w[0] = wx;
                        kweights[idx].w[1] = wy;
                        kweights[idx].w[2] = wz;
                    }
                    if(wx == 0.0 && wy == 0.0 && wz == 0.0) {continue;}
#endif
                }

#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
                const double V_j_inv = kc[j].Density / kp[j].Mass;
#endif
#ifdef COSMIC_RAY_FLUID
                if(do_weight) {
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
                    const double cr_inv_vol_j = (kc[j].Mass > 0 && kc[j].Density > 0)
                                                ? ((kc[j].Mass == kp[j].Mass) ? V_j_inv : (kc[j].Density / kc[j].Mass))
                                                : 0.0;
#else
                    const double cr_inv_vol_j = (kc[j].Mass > 0 && kc[j].Density > 0) ? (kc[j].Density / kc[j].Mass) : 0.0;
#endif
                    for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
                        const double ecr_j = kc[j].CosmicRayEnergyPred[k];
                        const double pcr_j = (ecr_j > 0) ? ((GAMMA_COSMICRAY(k) - 1.) * ecr_j * cr_inv_vol_j) : 0.0;
                        const double d = pcr_j - local_pCR[k];
                        g_cr[k][0] += wx * d;
                        g_cr[k][1] += wy * d;
                        g_cr[k][2] += wz * d;
                    }
                }
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
                {
                    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                        const double rad_n_j = kc[j].Rad_E_gamma_Pred[k] * V_j_inv;
                        const double d = rad_n_j - local_rad_n[k];
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
                        MINMAX_CHECK(d, pass.Minima.Rad_E_gamma[k], pass.Maxima.Rad_E_gamma[k]);
#endif
                        if(do_weight) {
                            g_rt[k][0] += wx * d;
                            g_rt[k][1] += wy * d;
                            g_rt[k][2] += wz * d;
#ifdef RT_COMPGRAD_ET_IN_NGB_LOOP
                            const SymmetricTensor2<double> dnET = rad_n_j * kc[j].ET[k] - local_rad_n[k] * local_et[k];
                            g_rt_et[k][0] += wx * dnET;
                            g_rt_et[k][1] += wy * dnET;
                            g_rt_et[k][2] += wz * dnET;
#endif
                        }
                    }
                }
#endif
            }

#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
            if(ksub == 0 && kmaxdist != nullptr && aa < kmaxdist_rows) {kmaxdist[aa] = max_dist_i;}
#endif

            /* Fused NV_T / SPH gradient normalization + RT flux limiter / OTVET / slope limiter + simple CR diffusivity */
            const double sph_fac = (sph_gradients_flag_i && kc[i].Density > 0) ? ((double)kp[i].DrkernNgbFactor / (double)kc[i].Density) : 1.0;
#ifdef COSMIC_RAY_FLUID
            for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
                Vec3<MyDouble> gv = {{g_cr[k][0], g_cr[k][1], g_cr[k][2]}};
                if(sph_gradients_flag_i) {gv *= sph_fac;} else {gv = kc[i].NV_T.matvec(gv);}
                kc_write[i].Gradients.CosmicRayPressure[k] = gv;
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && defined(CRFLUID_DIFFUSION_DEVICE_SUPPORTED)
                if(kc != kc_write) {kc[i].Gradients.CosmicRayPressure[k] = gv;}
#endif
            }
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && defined(CRFLUID_DIFFUSION_DEVICE_SUPPORTED)
            CalculateAndAssign_CosmicRay_DiffusionAndStreamingCoefficients(i, kp, kc);
            if(kc != kc_write) {
                for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {kc_write[i].CosmicRayDiffusionCoeff[k] = kc[i].CosmicRayDiffusionCoeff[k];}
            }
#endif
#endif
#ifdef TRANSPORT_GRADIENTS_FUSE_RT_KAPPAS_GPU
            transport_grad_rt_update_kappas_sync(i, k_update_ir_kappas, kp, kc, kc_write);
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
            for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                Vec3<MyDouble> gv = {{(MyDouble)(MyFloat)g_rt[k][0], (MyDouble)(MyFloat)g_rt[k][1], (MyDouble)(MyFloat)g_rt[k][2]}};
                if(sph_gradients_flag_i) {gv *= sph_fac;} else {gv = kc[i].NV_T.matvec(gv);}
                pass.Gradients_Rad_E_gamma[k] = gv;
#ifdef RT_COMPGRAD_ET_IN_NGB_LOOP
                Vec3<MyDouble> g_et = {};
                for(int k_xyz = 0; k_xyz < 3; k_xyz++) {
                    double sum = 0.0;
                    for(int j_xyz = 0; j_xyz < 3; j_xyz++) {
                        for(int i_xyz = 0; i_xyz < 3; i_xyz++) {
                            sum += (double)kc[i].NV_T[j_xyz][i_xyz] * (double)g_rt_et[k][i_xyz][k_xyz][j_xyz];
                        }
                    }
                    g_et[k_xyz] = sum;
                }
                kc_write[i].Gradients.Rad_E_gamma_ET[k] = g_et;
#endif
            }
#if defined(GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED) || defined(RT_FLUXLIMITER) || defined(RT_OTVET)
            {
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
                const struct gradient_slope_limiter_settings limiter =
                    gradient_slope_limiter_settings_for_vals(kp[i].KernelRadius, kc[i].ConditionNumber, (double)max_dist_i);
#else
                const struct gradient_slope_limiter_settings limiter = {0, 0, 0, 0, 0};
#endif
                Vec3<MyFloat> dummy_flux[1] = {};
                SymmetricTensor2<MyFloat> dummy_et[1] = {};
                MyFloat dummy_flim[1] = {0};
                const SymmetricTensor2<MyFloat> *et_arg = dummy_et;
                MyFloat *rad_flux_lim_arg = dummy_flim;
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && !defined(RT_OTVET)
                et_arg = kc[i].ET;
#endif
#if defined(RT_FLUXLIMITER) && defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                rad_flux_lim_arg = kc_write[i].Rad_Flux_Limiter;
#endif
                gradient_transport_finalize_rt_impl(
                    kc_write[i].Gradients, pass, limiter,
                    kp[i].Mass, kc[i].Density, kp[i].Get_Particle_Size(),
                    kc[i].Rad_E_gamma_Pred, dummy_flux, et_arg,
                    kc_write[i].Rad_Kappa, rad_flux_lim_arg);
            }
#else
            for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                kc_write[i].Gradients.Rad_E_gamma_ET[k] = kc[i].ET[k].matvec(pass.Gradients_Rad_E_gamma[k]);
            }
#endif
#endif
            (void)sph_fac;
        };
        if(exec_on_host) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4) if(host_dynamic)
#endif
            for(int aa = 0; aa < num_active; aa++) {grad_body(aa);}
        } else {
            gizmo_gpu_kernel_launch_host_dynamic("transport_grad_direct_kernel", num_active, host_dynamic, grad_body);
        }
    }

    if(!host_zero_copy && !use_dev_csr) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_active);
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_neighbors);
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_offsets);
    }
    if(!exec_on_host) {gpu_particles_arena_invalidate();}
}
#endif /* TRANSPORT_GRADIENTS_DIRECT_FASTPATH */

#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
int cr_shock_prefilter_candidates_gpu(const int *active, int n_active,
                                      double compression_floor,
                                      std::vector<int> &cand_rows_out)
{
    cand_rows_out.clear();
    if(gizmo_particle_storage_is_device_resident() == 0
       || gizmo_gpu_default_space_is_host()
       || n_active <= 0 || !active
       || g_gx_qbuild_pool.closed || g_gx_qbuild_pool.in_use
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_active)) {
        return 0;
    }
    struct InUseGuard {
        int &f;
        explicit InUseGuard(int &x) : f(x) {f = 1;}
        ~InUseGuard() {f = 0;}
    } guard(g_gx_qbuild_pool.in_use);

    const size_t need = (size_t) n_active;
    if(g_gx_qbuild_pool.act_cap < need) {
        if(!gizmo_device_has_room(need * sizeof(int), 0.75)) {return 0;}
        int *nb = (int *) gizmo_gpu_alloc_device(need * sizeof(int), "cr_shock_act");
        if(!nb) {return 0;}
        if(g_gx_qbuild_pool.d_act) {gizmo_gpu_free_device(g_gx_qbuild_pool.d_act);}
        g_gx_qbuild_pool.d_act = nb;
        g_gx_qbuild_pool.act_cap = need;
    }
    if(g_gx_qbuild_pool.pos_cap < need) {
        if(!gizmo_device_has_room(need * sizeof(int), 0.75)) {return 0;}
        int *nb = (int *) gizmo_gpu_alloc_device(need * sizeof(int), "cr_shock_pos");
        if(!nb) {return 0;}
        if(g_gx_qbuild_pool.d_pos) {gizmo_gpu_free_device(g_gx_qbuild_pool.d_pos);}
        g_gx_qbuild_pool.d_pos = nb;
        g_gx_qbuild_pool.pos_cap = need;
    }

    const Kokkos::DefaultExecutionSpace ex;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        using UmDevInt  = Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
        using UmHostCInt = Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
        using UmHostInt  = Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

        int *d_act = g_gx_qbuild_pool.d_act;
        int *d_pos = g_gx_qbuild_pool.d_pos;
        Kokkos::deep_copy(ex, UmDevInt(d_act, need), UmHostCInt(active, need));

        const struct particle_data *kp = P;
        const struct gas_cell_data *kc = CellP;
        const double cf_a2inv = All.cf_a2inv;
        const double cf_atime = All.cf_atime;
        const double cf_hubble_a = All.cf_hubble_a;
        const int comoving = All.ComovingIntegrationOn;
        int n_cand = 0;
        Kokkos::parallel_scan("cr_shock_prefilter", Kokkos::RangePolicy<>(ex, 0, n_active),
            KOKKOS_LAMBDA(const int row, int &update, const bool final_pass) {
                const int i = d_act[row];
                int pass = 0;
                const struct particle_data &particle = kp[i];
                const struct gas_cell_data &cell = kc[i];
                if(cr_shock_gas_state(particle, cell)) {
                    const Vec3<double> grad_p = cell.Gradients.Pressure;
                    const double grad_p2 = grad_p.norm_sq();
                    const Vec3<double> grad_rho = cell.Gradients.Density;
                    double div_v = cell.Gradients.Velocity.trace() * cf_a2inv;
                    if(comoving) {div_v += NUMDIMS * cf_hubble_a;}
                    const double cs = cell.effective_soundspeed();
                    const double h_phys = particle.KernelRadius * cf_atime;
                    if((grad_p2 > 0.) && isfinite(grad_p2) && (cs > 0.) && (h_phys > 0.) && (div_v < 0.)) {
                        const double aligned_gradient = dot(grad_p, grad_rho);
                        if((aligned_gradient > 0.) && isfinite(aligned_gradient)) {
                            const double comp_est = (-div_v) * h_phys / cs;
                            if((comp_est >= compression_floor) && isfinite(comp_est)) {
                                pass = 1;
                            }
                        }
                    }
                }
                if(final_pass && pass) {d_pos[update] = row;}
                update += pass;
            }, n_cand);
        if(gizmo_gpu_check_last_error("cr_shock_prefilter", n_active, 0) != 0) {return 0;}
        if(n_cand > 0) {
            cand_rows_out.resize((size_t) n_cand);
            Kokkos::deep_copy(ex, UmHostInt(cand_rows_out.data(), (size_t) n_cand),
                              UmDevInt(d_pos, (size_t) n_cand));
            ex.fence("cr_shock_prefilter_d2h");
        }
        return 1;
    } catch(...) {
        try { ex.fence("cr_shock_prefilter_err"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "cr_shock_prefilter_candidates_gpu: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        cand_rows_out.clear();
        return 0;
    }
}

int cr_shock_clear_expired_gpu(const int *active, int n_active)
{
    if(gizmo_particle_storage_is_device_resident() == 0
       || gizmo_gpu_default_space_is_host()
       || n_active <= 0 || !active
       || g_gx_qbuild_pool.closed || g_gx_qbuild_pool.in_use
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_active)) {
        return 0;
    }
    struct InUseGuard {
        int &f;
        explicit InUseGuard(int &x) : f(x) {f = 1;}
        ~InUseGuard() {f = 0;}
    } guard(g_gx_qbuild_pool.in_use);

    const size_t need = (size_t) n_active;
    if(g_gx_qbuild_pool.act_cap < need) {
        if(!gizmo_device_has_room(need * sizeof(int), 0.75)) {return 0;}
        int *nb = (int *) gizmo_gpu_alloc_device(need * sizeof(int), "cr_shock_act");
        if(!nb) {return 0;}
        if(g_gx_qbuild_pool.d_act) {gizmo_gpu_free_device(g_gx_qbuild_pool.d_act);}
        g_gx_qbuild_pool.d_act = nb;
        g_gx_qbuild_pool.act_cap = need;
    }
    const Kokkos::DefaultExecutionSpace ex;
    try {
        using UmDevInt   = Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
        using UmHostCInt = Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
        int *d_act = g_gx_qbuild_pool.d_act;
        Kokkos::deep_copy(ex, UmDevInt(d_act, need), UmHostCInt(active, need));
        struct gas_cell_data *kc = CellP;
        const integertime ti_now = All.Ti_Current;
        Kokkos::parallel_for("cr_shock_clear_expired", Kokkos::RangePolicy<>(ex, 0, n_active),
            KOKKOS_LAMBDA(const int row) {
                auto &crossing = kc[d_act[row]].CRShock;
                if(crossing.expiry > 0 && ti_now >= crossing.expiry) {crossing.clear_balance();}
            });
        ex.fence("cr_shock_clear_expired");
        if(gizmo_gpu_check_last_error("cr_shock_clear_expired", n_active, 0) != 0) {return 0;}
        return 1;
    } catch(...) {
        try { ex.fence("cr_shock_clear_expired_err"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "cr_shock_clear_expired_gpu: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        return 0;
    }
}
#endif

