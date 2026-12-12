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
#include "../declarations/multifluid_helpers.h"
#include "../mesh/neighbor_list.h"
#include "../mesh/ghost_writeback.h"
#include "../mesh/sfc_tiles.h"
#include "../mesh/sfc_tiles_functions.h"
#include "../system/gpu_particles_arena.h"
#include "gradient_functions.h"
#include "hydro_structs.h"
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

static size_t hydro_substep_dev_csr_pool_bytes(void)
{
    size_t b = 0;
    if(g_substep_dev_offsets)   {b += ((size_t)g_substep_dev_csr_rows_cap + 1u) * sizeof(int64_t);}
    if(g_substep_dev_neighbors) {b += (size_t)((g_substep_dev_csr_pairs_cap > 0) ? g_substep_dev_csr_pairs_cap : 1) * sizeof(int);}
    if(g_substep_dev_active)    {b += (size_t)g_substep_dev_csr_rows_cap * sizeof(int);}
    return b;
}

static void hydro_substep_dev_csr_free_unfenced(void)
{
    if(g_substep_dev_active)    {gizmo_gpu_free_device_unfenced(g_substep_dev_active);    g_substep_dev_active = nullptr;}
    if(g_substep_dev_neighbors) {gizmo_gpu_free_device_unfenced(g_substep_dev_neighbors); g_substep_dev_neighbors = nullptr;}
    if(g_substep_dev_offsets)   {gizmo_gpu_free_device_unfenced(g_substep_dev_offsets);   g_substep_dev_offsets = nullptr;}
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

static inline void pack_substep_cell_dyn(struct transport_substep_cell_dyn &dst, const struct gas_cell_data &c)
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

static inline void pack_substep_cell_dyn_full(struct transport_substep_cell_compact &dst, const struct gas_cell_data &c)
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

static inline void pack_substep_cell_full(struct transport_substep_cell_compact &dst,
                                          int idx,
                                          struct particle_data *P_host,
                                          const struct gas_cell_data *CellP_host)
{
    const struct particle_data &p = P_host[idx];
    if(p.Type != 0 || !(p.Mass > 0)) {
        dst = {};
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
static inline void pack_substep_cell_geom(struct transport_substep_cell_geom &dst,
                                          int idx,
                                          const struct particle_data *P_host,
                                          const struct gas_cell_data *CellP_host)
{
    const struct particle_data &p = P_host[idx];
    if(p.Type != 0 || !(p.Mass > 0)) {
        dst = {};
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
#if defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
/* Grow-only device-HBM read mirror of P[] and CellP[] for non-cached transport substeps
 * on coherent unified-memory GPUs (e.g., COSMIC_RAY_FLUID or TRANSPORT_SUBCYCLE_COOLING
 * where HYDRO_PAIR_SUBSTEP_CACHED_GEOM is off). Mirrors P once per macro-step and active
 * gas + ghost CellP slices once per substep, skipping the non-gas particle hole [N_gas, num_local)
 * whenever the CSR is verified hole-free. */
static struct particle_data *g_tsub_hbm_p = nullptr;
static struct gas_cell_data *g_tsub_hbm_c = nullptr;
static size_t g_tsub_hbm_cap_p = 0;
static size_t g_tsub_hbm_cap_c = 0;
static int g_tsub_hbm_num_total = 0;
static int g_tsub_hbm_n_local_gas = 0;
static int g_tsub_hbm_num_local = 0;
static int g_tsub_hbm_p_valid = 0;
static int g_tsub_hbm_hole_checked = 0;
static int g_tsub_hbm_hole_ok = 0;
static int g_tsub_hbm_copy_contiguous = 0;
static int g_tsub_hbm_in_use = 0;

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

static void tsub_hbm_invalidate(void)
{
    g_tsub_hbm_p_valid = 0;
    g_tsub_hbm_hole_checked = 0;
    g_tsub_hbm_hole_ok = 0;
    g_tsub_hbm_copy_contiguous = 0;
}

static void tsub_hbm_free_unfenced(void)
{
    if(g_tsub_hbm_p) { gizmo_gpu_free_device_unfenced(g_tsub_hbm_p); g_tsub_hbm_p = nullptr; }
    if(g_tsub_hbm_c) { gizmo_gpu_free_device_unfenced(g_tsub_hbm_c); g_tsub_hbm_c = nullptr; }
    g_tsub_hbm_cap_p = 0;
    g_tsub_hbm_cap_c = 0;
    g_tsub_hbm_num_total = 0;
    g_tsub_hbm_n_local_gas = 0;
    g_tsub_hbm_num_local = 0;
    tsub_hbm_invalidate();
}
#endif
#endif

void hydro_substep_dev_cache_release(void)
{
    bool did_fence = false;
    const bool has_csr_ptrs = (g_substep_dev_active != nullptr || g_substep_dev_neighbors != nullptr || g_substep_dev_offsets != nullptr);
    const bool free_csr_pool = has_csr_ptrs && (hydro_substep_dev_csr_pool_bytes() > GIZMO_SUBSTEP_CSR_RETAIN_CAP_BYTES);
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
#if defined(TRANSPORT_SUBCYCLE) && defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
    tsub_hbm_invalidate();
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
    const bool have_idle_csr = (g_substep_dev_csr_active == 0
                                && (g_substep_dev_offsets != nullptr || g_substep_dev_neighbors != nullptr || g_substep_dev_active != nullptr));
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
#if defined(TRANSPORT_SUBCYCLE) && defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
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
#if defined(TRANSPORT_SUBCYCLE) && defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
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
#if defined(TRANSPORT_SUBCYCLE) && defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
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
#if defined(TRANSPORT_SUBCYCLE) && defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
    if(have_idle_tsub_hbm) {tsub_hbm_free_unfenced();}
#endif
    return 1;
#endif
}

void hydro_substep_host_cache_release(void)
{
    hydro_substep_dev_cache_release();
    if(g_substep_dev_offsets || g_substep_dev_neighbors || g_substep_dev_active
#if defined(TRANSPORT_SUBCYCLE) && defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
       || g_tsub_hbm_p || g_tsub_hbm_c
#endif
       ) {
        hydro_substep_release_fence_checked(g_substep_dev_cache_release_lbl, "hydro_substep_host_cache_release");
        hydro_substep_dev_csr_free_unfenced();
#if defined(TRANSPORT_SUBCYCLE) && defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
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
    auto csr_inc_bytes = [](int want_rows, int64_t want_pairs) -> size_t {
        size_t b = 0;
        if(!g_substep_dev_offsets || !g_substep_dev_active || g_substep_dev_csr_rows_cap < want_rows) {
            b += ((size_t)want_rows + 1u) * sizeof(int64_t) + (size_t)want_rows * sizeof(int);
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
    if(csr_rows <= 0) {return;}

    const size_t off_bytes = ((size_t)csr_rows + 1u) * sizeof(int64_t);
    const size_t ngb_bytes = (size_t)((csr_pairs > 0) ? csr_pairs : 1) * sizeof(int);
    const size_t act_bytes = (size_t)csr_rows * sizeof(int);

    /* Reuse retained CSR device pool when capacity already suffices (eliminating per-step
     * hipMalloc/hipFree round-trips). Separate capacity checks for row vs pair arrays allow
     * independent grow-only retention capped at GIZMO_SUBSTEP_CSR_RETAIN_CAP_BYTES. */
    bool need_rows_alloc  = (!g_substep_dev_offsets || !g_substep_dev_active || g_substep_dev_csr_rows_cap < csr_rows);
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
        size_t alloc_off_b = ((size_t)alloc_rows_cap + 1u) * sizeof(int64_t);
        size_t alloc_act_b = (size_t)alloc_rows_cap * sizeof(int);
        size_t alloc_ngb_b = (size_t)alloc_pairs_cap * sizeof(int);
        /* Do not push the retained pool over GIZMO_SUBSTEP_CSR_RETAIN_CAP_BYTES via headroom alone. */
        const size_t kept_b = hydro_substep_dev_csr_pool_bytes();
        const size_t grow_inc_b = (need_rows_alloc ? (alloc_off_b + alloc_act_b) : 0)
                                + (need_pairs_alloc ? alloc_ngb_b : 0);
        if(kept_b + grow_inc_b > GIZMO_SUBSTEP_CSR_RETAIN_CAP_BYTES) {
            alloc_rows_cap  = csr_rows;
            alloc_pairs_cap = (csr_pairs > 0) ? csr_pairs : 1;
            alloc_off_b = off_bytes;
            alloc_act_b = act_bytes;
            alloc_ngb_b = ngb_bytes;
        }
        if(!has_room_for_csr(alloc_rows_cap, alloc_pairs_cap, 0.5)) {
            /* Retry with exact non-overallocated size if headroom tipped over device room. */
            alloc_rows_cap  = csr_rows;
            alloc_pairs_cap = (csr_pairs > 0) ? csr_pairs : 1;
            alloc_off_b = off_bytes;
            alloc_act_b = act_bytes;
            alloc_ngb_b = ngb_bytes;
            if(!has_room_for_csr(alloc_rows_cap, alloc_pairs_cap, 0.5)) {return;}
        }
        /* Recompute exact byte sizes in case has_room_for_csr() trimmed an idle retained array. */
        need_rows_alloc  = (!g_substep_dev_offsets || !g_substep_dev_active || g_substep_dev_csr_rows_cap < csr_rows);
        need_pairs_alloc = (!g_substep_dev_neighbors || g_substep_dev_csr_pairs_cap < csr_pairs);
        if(!need_rows_alloc) {alloc_rows_cap = csr_rows; alloc_off_b = off_bytes; alloc_act_b = act_bytes;}
        if(!need_pairs_alloc) {alloc_pairs_cap = (csr_pairs > 0) ? csr_pairs : 1; alloc_ngb_b = ngb_bytes;}
        for(int attempt = 0; attempt < 2; attempt++) {
            const bool cur_need_rows  = (!g_substep_dev_offsets || !g_substep_dev_active || g_substep_dev_csr_rows_cap < csr_rows);
            const bool cur_need_pairs = (!g_substep_dev_neighbors || g_substep_dev_csr_pairs_cap < csr_pairs);
            if(cur_need_rows) {
                g_substep_dev_offsets = (int64_t *) gizmo_gpu_alloc_device(alloc_off_b, "tsub_dev_offsets");
                g_substep_dev_active  = (int *)     gizmo_gpu_alloc_device(alloc_act_b, "tsub_dev_active");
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
                alloc_off_b = off_bytes;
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
        struct gizmo_gpu_copy_region csr_regions[3];
        int n_reg = 0;
        csr_regions[n_reg++] = {g_substep_dev_offsets, offsets_host, off_bytes};
        if(csr_pairs > 0) {csr_regions[n_reg++] = {g_substep_dev_neighbors, neighbors_host, (size_t)csr_pairs * sizeof(int)};}
        csr_regions[n_reg++] = {g_substep_dev_active, active_host, act_bytes};
        if(!gizmo_gpu_copy_to_device_staged_batch(csr_regions, n_reg)) {
            hydro_substep_dev_cache_release();
            return;
        }
    }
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
                if(!any_oom && n_touched > 0 && n_touched < n_gas_tot / 2
                   && gizmo_gpu_copy_staging_get_slots(&pin_slots[0], &pin_slots[1], &pin_slot_bytes)
                   && pin_slot_bytes >= trip_sz + 192) {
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
                    if(slots_ok) {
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
    if(!used_sparse && need_cap > 0) {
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
        if(need_cap > 0) {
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
#else
extern "C" int hydro_substep_dev_pool_trim_if_idle(void) {return 0;}
#endif /* TRANSPORT_SUBCYCLE */

static int g_hydro_eval_last_call_had_wakeup = 1;
static const std::string g_hydro_eval_all_recover_lbl("hydro_eval_all_recover");

int hydro_evaluate_gpu_last_call_had_wakeup(void) {return g_hydro_eval_last_call_had_wakeup;}

void hydro_evaluate_gpu(struct particle_data *P_host, struct gas_cell_data *CellP_host,
                        int num_total, int *active_indices_host, int num_active,
                        int64_t *csr_offsets_host, int *csr_neighbors_host, int64_t csr_total_pairs,
                        void *out_host_void, int substep_mode, double *substep_vsig,
                        struct transport_substep_pair_geom *substep_geom, int64_t substep_geom_pairs,
                        struct transport_level_rows levels, int direct_cellp_out, int run_on_host)
{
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
                    const int j = neighbors[idx];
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
                for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++) {
                    const int j = neighbors[idx];
                    if(kTimeBinActive[kp[j].TimeBin]) {continue;}
#ifdef HYDRO_MULTIFLUID
                    if(!same_lagrangian_fluid_id(kp[ii].FluidType, kp[j].FluidType)) {continue;}
#endif
                    hydro_accumulate_neighbor(local, out, kernel, Fluxes, j,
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
                        eval_wakeup_row(base + k, csr_offsets_host, csr_neighbors_host, active_indices_host,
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
                    eval_wakeup_row(wk_ptr[w], csr_offsets_host, csr_neighbors_host, active_indices_host,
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
                        eval_wakeup_row(wk_rows[w], offsets, neighbors, active,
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
                        for(int64_t idx = csr_offsets_host[aa]; idx < csr_offsets_host[aa + 1]; idx++) {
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
            const int64_t *offsets   = g_substep_dev_offsets;
            const int     *neighbors = g_substep_dev_neighbors;
            const int     *active    = g_substep_dev_active;
            struct transport_substep_cell_compact *cells = g_substep_dev_cells;
            struct transport_substep_out *kout_c = g_substep_dev_out;
            const struct transport_substep_pair_geom *kgeom = substep_geom;
            const int64_t kgeom_pairs = substep_geom_pairs;
            const struct transport_level_rows klevels = levels;
            const double k_inv_a3inv = 1.0 / All.cf_a3inv;
            const double k_inv_atime = 1.0 / All.cf_atime;
            const bool defer_dl = (g_substep_defer_out_dl != 0 && use_direct_cellp);
            auto cached_body = KOKKOS_LAMBDA(int aa) {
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
                    for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++) {
                        if(idx >= kgeom_pairs) {continue;}
                        const struct transport_substep_pair_geom &g = kgeom[idx];
                        if(!(g.Face_Area_Norm > 0.0)) {continue;}
                        hydro_accumulate_neighbor_substep_cached(
                            local, tout, neighbors[idx], V_i, V_i_phys, inv_V_i_phys,
                            k_inv_a3inv, k_inv_atime, Particle_Size_i, g, cells, cells);
                    }
                }
                kout_c[aa] = tout;
            };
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
                /* Enqueue asynchronously on default in-order stream; the HBM kick kernel
                 * runs next on the same stream and owns the fence + device error check. */
                g_substep_dev_out_inflight = 1;
                try {
#ifdef __HIPCC__
                    Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::LaunchBounds<256, 2>> cached_pol(0, num_active);
                    Kokkos::parallel_for(g_substep_cached_kernel_lbl, cached_pol, cached_body);
#else
                    Kokkos::parallel_for(g_substep_cached_kernel_lbl, num_active, cached_body);
#endif
                } catch(...) {
                    recover_cached_substep("hydro_evaluate_gpu: deferred cached substep kernel launch failed");
                }
                return;
            }
            try {
#ifdef __HIPCC__
                Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::LaunchBounds<256, 2>> cached_pol(0, num_active);
                Kokkos::parallel_for(g_substep_cached_kernel_lbl, cached_pol, cached_body);
#else
                Kokkos::parallel_for(g_substep_cached_kernel_lbl, num_active, cached_body);
#endif
                Kokkos::fence(g_substep_cached_fence_lbl);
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
    const bool use_dev_csr = (!host_zero_copy && (substep_mode == HYDRO_PAIR_SUBSTEP_LATER || substep_mode == HYDRO_PAIR_SUBSTEP_FIRST)
                              && g_substep_dev_csr_active
                              && num_active <= g_substep_dev_csr_rows
                              && csr_total_pairs <= g_substep_dev_csr_pairs);
#else
    const bool use_dev_csr = false;
#endif
    int64_t *d_offsets = nullptr;
    int *d_neighbors = nullptr;
    int *d_active = nullptr;
    int *d_TimeBinActive = nullptr;
    int *d_NeedToWakeup = nullptr;
    struct hydro_data_out *d_out = nullptr;
    int need_wakeup_host = 0;

    if(host_zero_copy) {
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
            if(csr_total_pairs > 0) {memcpy(d_neighbors, csr_neighbors_host, (size_t)csr_total_pairs * sizeof(int));}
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
#if defined(RT_SOLVER_EXPLICIT) && defined(SHEARING_BOX)
                local.Pos = kp[ii].Pos;
#endif
#ifdef RT_SOLVER_EXPLICIT
                local.Vel = kc[ii].VelPred;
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
                    local.Rad_Flux[k] = kc[ii].Rad_Flux_Pred[k];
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
#ifdef CRFLUID_EVOLVE_SPECTRUM
                    local.CR_inv_gamma_m1[k] = 1.0 / (GAMMA_COSMICRAY(k) - 1.);
                    local.CR_number_to_energy_ratio[k] = kc[ii].CosmicRay_Number_in_Bin[k] / (kc[ii].CosmicRayEnergy[k] + MIN_REAL_NUMBER);
                    local.CR_number_to_energy_ratio[k] *= kc[ii].Flux_Number_to_Energy_Correction_Factor[k];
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
                    for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++) {
                        if(idx >= kgeom_pairs) {continue;}
                        const struct transport_substep_pair_geom &g = kgeom[idx];
                        if(!(g.Face_Area_Norm > 0.0)) {continue;}
                        hydro_accumulate_neighbor_substep_cached(
                            local, tout, neighbors[idx], V_i, V_i_phys, inv_V_i_phys,
                            k_inv_a3inv, k_inv_atime, Particle_Size_i, g, kp, kc);
                    }
                }

                /* Store only the transport rate outputs consumed by transport_subcycle.cc */
                if(kdirect_out) {
                    if(kp[ii].Type == 0 && kp[ii].Mass > 0) {
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_ENERGY)
                        for(int k = 0; k < N_RT_FREQ_BINS; k++) {
#ifdef RT_RAD_PRESSURE_FORCES
                            kc[ii].Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k] + kc[ii].Dt_Rad_E_gamma_Work[k];
#else
                            kc[ii].Dt_Rad_E_gamma[k] = tout.Dt_Rad_E_gamma[k];
#endif
                        }
#elif defined(RT_RAD_PRESSURE_FORCES) && defined(RT_EVOLVE_ENERGY)
                        for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                            kc[ii].Dt_Rad_E_gamma[k] = kc[ii].Dt_Rad_E_gamma_Work[k];
                        }
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                        for(int k = 0; k < N_RT_FREQ_BINS; k++) {kc[ii].Dt_Rad_Flux[k] = tout.Dt_Rad_Flux[k];}
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_INFRARED)
                        kc[ii].Dt_Rad_E_gamma_T_weighted_IR = tout.Dt_Rad_E_gamma_T_weighted_IR;
#endif
#ifdef COSMIC_RAY_FLUID
                        for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && !defined(CRFLUID_EVOLVE_SPECTRUM)
                            kc[ii].DtCosmicRayEnergy[k] = tout.DtCosmicRayEnergy[k] + kc[ii].DtCosmicRayEnergy_StreamingLoss[k];
#else
                            kc[ii].DtCosmicRayEnergy[k] = tout.DtCosmicRayEnergy[k];
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
                            kc[ii].DtCosmicRay_Number_in_Bin[k] = tout.DtCosmicRay_Number_in_Bin[k];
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
#if defined(TRANSPORT_SUBCYCLE) && defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
        struct TsubHbmInUseGuard {
            int *flag;
            ~TsubHbmInUseGuard() { if(flag) {*flag = 0;} }
        } tsub_hbm_guard{&g_tsub_hbm_in_use};
        if(!host_zero_copy && substep_mode != HYDRO_PAIR_HYDRO_PASS && num_total > 0) {
            constexpr int       TSUB_HBM_MIN_ACTIVE         = 4096;
            constexpr long long TSUB_HBM_MAX_COPY_RATIO     = 4;
            constexpr int64_t   TSUB_HBM_MIN_PAIRS_PER_COPY = 12;
            const int num_local   = ghost_get_num_local();
            const int n_ghost     = ghost_get_num_ghosts();
            const int n_local_gas = (N_gas > 0 && N_gas <= num_local) ? N_gas : num_local;
            const long long n_gas_copy = (long long)n_local_gas + (long long)n_ghost;
            if(num_active >= TSUB_HBM_MIN_ACTIVE &&
               (n_ghost == 0 || (num_local >= 0 && num_local + n_ghost <= num_total)) &&
               n_gas_copy > 0 &&
               n_gas_copy <= (long long)num_active * TSUB_HBM_MAX_COPY_RATIO &&
               csr_total_pairs >= (int64_t)n_gas_copy * TSUB_HBM_MIN_PAIRS_PER_COPY) {
                const bool copy_contiguous = (n_local_gas >= num_local) ||
                    ((n_ghost > 0 || num_total <= All.MaxPartGas) &&
                     ((long long)(num_local - n_local_gas) * 10LL <= n_gas_copy));
                const int full_act_n = use_dev_csr ? g_substep_dev_csr_rows : num_active;
                const int64_t full_pair_n = use_dev_csr ? g_substep_dev_csr_pairs : csr_total_pairs;
                const bool topo_changed = (!use_dev_csr ||
                                           !g_tsub_hbm_hole_checked ||
                                           g_tsub_hbm_num_total != num_total ||
                                           g_tsub_hbm_n_local_gas != n_local_gas ||
                                           g_tsub_hbm_num_local != num_local);
                if(topo_changed) {
                    int hole_hit = 0;
                    if(!copy_contiguous) {
                        const int lo = n_local_gas, hi = num_local, ntot = num_total;
                        int act_hit = 0, ngb_hit = 0;
                        Kokkos::parallel_reduce("tsub_hbm_check_act", Kokkos::RangePolicy<>(0, full_act_n),
                            KOKKOS_LAMBDA(const int a, int &bad) {
                                const int idx = active[a];
                                if(idx < 0 || idx >= ntot || (idx >= lo && idx < hi)) {bad = 1;}
                            }, Kokkos::Max<int>(act_hit));
                        if(act_hit <= 0 && full_pair_n > 0) {
                            Kokkos::parallel_reduce("tsub_hbm_check_ngb", Kokkos::RangePolicy<int64_t>(0, full_pair_n),
                                KOKKOS_LAMBDA(const int64_t nn, int &bad) {
                                    const int idx = neighbors[nn];
                                    if(idx < 0 || idx >= ntot || (idx >= lo && idx < hi)) {bad = 1;}
                                }, Kokkos::Max<int>(ngb_hit));
                        }
                        hole_hit = (act_hit > 0 || ngb_hit > 0) ? 1 : 0;
                    }
                    g_tsub_hbm_hole_checked    = 1;
                    g_tsub_hbm_hole_ok         = hole_hit ? 0 : 1;
                    g_tsub_hbm_copy_contiguous = copy_contiguous ? 1 : 0;
                }
                if(g_tsub_hbm_hole_ok) {
                    const size_t bytes_p = (size_t)num_total * sizeof(struct particle_data);
                    const size_t bytes_c = (size_t)num_total * sizeof(struct gas_cell_data);
                    const size_t need_bytes = bytes_p + bytes_c;
                    if(g_tsub_hbm_p == nullptr || g_tsub_hbm_c == nullptr ||
                       g_tsub_hbm_cap_p < bytes_p || g_tsub_hbm_cap_c < bytes_c) {
                        Kokkos::fence("tsub_hbm_realloc");
                        tsub_hbm_free_unfenced();
                        g_tsub_hbm_hole_checked = 1;
                        g_tsub_hbm_hole_ok = 1;
                        g_tsub_hbm_copy_contiguous = copy_contiguous ? 1 : 0;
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
                    if(g_tsub_hbm_p && g_tsub_hbm_c) {
                        const bool p_stale = (!g_tsub_hbm_p_valid ||
                                              g_tsub_hbm_num_total != num_total ||
                                              g_tsub_hbm_n_local_gas != n_local_gas ||
                                              g_tsub_hbm_num_local != num_local);
                        if(g_tsub_hbm_copy_contiguous) {
                            if(p_stale) {tsub_hbm_stream_copy(g_tsub_hbm_p, P_gpu, bytes_p);}
                            tsub_hbm_stream_copy(g_tsub_hbm_c, CellP_gpu, bytes_c);
                        } else {
                            if(n_local_gas > 0) {
                                if(p_stale) {tsub_hbm_stream_copy(g_tsub_hbm_p, P_gpu, (size_t)n_local_gas * sizeof(struct particle_data));}
                                tsub_hbm_stream_copy(g_tsub_hbm_c, CellP_gpu, (size_t)n_local_gas * sizeof(struct gas_cell_data));
                            }
                            if(n_ghost > 0 && num_local + n_ghost <= num_total) {
                                if(p_stale) {tsub_hbm_stream_copy(g_tsub_hbm_p + num_local, P_gpu + num_local, (size_t)n_ghost * sizeof(struct particle_data));}
                                tsub_hbm_stream_copy(g_tsub_hbm_c + num_local, CellP_gpu + num_local, (size_t)n_ghost * sizeof(struct gas_cell_data));
                            }
                        }
                        g_tsub_hbm_num_total   = num_total;
                        g_tsub_hbm_n_local_gas = n_local_gas;
                        g_tsub_hbm_num_local   = num_local;
                        g_tsub_hbm_p_valid     = 1;
                        g_tsub_hbm_in_use      = 1;
                        kp = g_tsub_hbm_p;
                        kc = g_tsub_hbm_c;
                    }
                }
            }
        }
#endif
        const bool kdirect_out = use_direct_cellp;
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
                local.CR_number_to_energy_ratio[k] = kc[ii].CosmicRay_Number_in_Bin[k] / (kc[ii].CosmicRayEnergy[k] + MIN_REAL_NUMBER);
                local.CR_number_to_energy_ratio[k] *= kc[ii].Flux_Number_to_Energy_Correction_Factor[k];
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

            /* Accumulate over symmetric neighbors */
            for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++)
            {
                struct transport_substep_pair_geom *geom_slot =
                    (kmode == HYDRO_PAIR_SUBSTEP_FIRST && kgeom != nullptr && idx < kgeom_pairs)
                    ? &kgeom[idx] : nullptr;
                if(geom_slot) {geom_slot->Face_Area_Norm = 0.0;} /* sentinel before any possible skip */
                int j = neighbors[idx];
#ifdef HYDRO_MULTIFLUID
                if(!same_lagrangian_fluid_id(kp[ii].FluidType, kp[j].FluidType)) {continue;} /* different fluids exchange no fluxes, as in the hydro pass */
#endif
                hydro_accumulate_neighbor(local, out, kernel, Fluxes, j,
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
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && !defined(CRFLUID_EVOLVE_SPECTRUM)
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
        } else if(substep_mode != HYDRO_PAIR_HYDRO_PASS) {
            /* Transport sub-step rows are level-sorted with uneven per-row work;
             * dynamic host scheduling balances them while the Morton-ordered
             * hydro pass keeps static scheduling for L1/L2 spatial locality. */
            const bool host_dynamic = (gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)num_active) != 0);
            gizmo_gpu_kernel_launch_host_dynamic("hydro_kernel", num_active, host_dynamic, hydro_body);
        } else {
            gizmo_gpu_kernel_launch("hydro_kernel", num_active, hydro_body);
        }
#if defined(TRANSPORT_SUBCYCLE) && defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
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
    if(substep_mode == HYDRO_PAIR_SUBSTEP_FIRST && P_gpu != P_host) {   /* later sub-steps raise no wake-ups */
        for(int64_t idx = 0; idx < csr_total_pairs; idx++) {
            int j = csr_neighbors_host[idx];
            P_host[j].wakeup = P_gpu[j].wakeup;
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
/* Direct fused Kokkos kernel for transported-fields-only gradient refresh
 * (TRANSPORT_SUBCYCLE_REFRESH_GRADIENTS when neither slope-limiter extrema nor
 * in-loop Eddington-tensor differencing is active). Replaces Mode-A ActiveData /
 * AccumData staging and replays cached 24-byte pair weights on s > 0 for the
 * later-active prefix, writing normalized gradients (and simple CR diffusion
 * coefficients) directly into CellP[i] (which no neighbor read touches). */
void transport_gradients_evaluate_gpu(
    struct particle_data *P_host, struct gas_cell_data *CellP_host,
    int num_total, int *active_indices_host, int num_active,
    int64_t *csr_offsets_host, int *csr_neighbors_host, int64_t csr_total_pairs,
    int transport_sub, struct transport_grad_pair_weight *grad_weights, int64_t grad_weight_pairs,
    int run_on_host)
{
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
    int64_t *d_offsets = nullptr;
    int *d_neighbors = nullptr;
    int *d_active = nullptr;

    if(host_zero_copy) {
        d_offsets = csr_offsets_host;
        d_neighbors = csr_neighbors_host;
        d_active = active_indices_host;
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
        if(csr_total_pairs > 0) {memcpy(d_neighbors, csr_neighbors_host, (size_t)csr_total_pairs * sizeof(int));}
        memcpy(d_active, active_indices_host, d_active_bytes);
    }

    {
        int64_t *offsets = d_offsets;
        int *neighbors = d_neighbors;
        int *active = d_active;
        struct particle_data *kp = P_gpu;
        struct gas_cell_data *kc = CellP_gpu;
        const int ksub = transport_sub;
        struct transport_grad_pair_weight *kweights = grad_weights;
        const int64_t kweight_pairs = grad_weight_pairs;

        const bool host_dynamic = (gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)num_active) != 0);
        auto grad_body = KOKKOS_LAMBDA(int aa) {
            const int i = active[aa];
            const bool enabled = (kp[i].Mass > 0 && kc[i].Density > 0);
            if(!enabled) {
#ifdef COSMIC_RAY_FLUID
                for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {kc[i].Gradients.CosmicRayPressure[k] = {};}
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && defined(CRFLUID_DIFFUSION_SIMPLE_DEVICE)
                for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {kc[i].CosmicRayDiffusionCoeff[k] = 0;}
#endif
#endif
#ifdef RT_COMPGRAD_EDDINGTON_TENSOR
                for(int k = 0; k < N_RT_FREQ_BINS; k++) {kc[i].Gradients.Rad_E_gamma_ET[k] = {};}
#endif
                if(ksub == 0 && kweights != nullptr) {
                    for(int64_t idx = offsets[aa]; idx < offsets[aa + 1]; idx++) {
                        if(idx < kweight_pairs) {kweights[idx].w[0] = kweights[idx].w[1] = kweights[idx].w[2] = 0.0;}
                    }
                }
                return;
            }

            const Vec3<MyDouble> pos_i = kp[i].Pos;
            const double h_i = kp[i].KernelRadius;
            const double h2_i = h_i * h_i;
            const int sph_gradients_flag_i = SHOULD_I_USE_SPH_GRADIENTS(kc[i].ConditionNumber);
            const int kernel_mode_i = sph_gradients_flag_i ? 0 : -1;
            double hinv = 0, hinv3 = 0, hinv4 = 0;
            const int64_t row_beg = offsets[aa], row_end = offsets[aa + 1];
            const bool need_geom = (ksub == 0) || (kweights == nullptr) || (row_end > kweight_pairs);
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
            for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                local_rad_n[k] = kc[i].Rad_E_gamma_Pred[k] * V_i_inv;
                g_rt[k][0] = g_rt[k][1] = g_rt[k][2] = 0.0;
            }
#endif

            for(int64_t idx = row_beg; idx < row_end; idx++) {
                const int j = neighbors[idx];
                double wx = 0.0, wy = 0.0, wz = 0.0;
                if(ksub > 0 && kweights != nullptr && idx < kweight_pairs) {
                    wx = kweights[idx].w[0];
                    wy = kweights[idx].w[1];
                    wz = kweights[idx].w[2];
                    if(wx == 0.0 && wy == 0.0 && wz == 0.0) {continue;}
                } else {
                    const bool store_w = (ksub == 0 && kweights != nullptr && idx < kweight_pairs);
                    if(store_w) {kweights[idx].w[0] = kweights[idx].w[1] = kweights[idx].w[2] = 0.0;}
#ifdef HYDRO_MULTIFLUID
                    if(!same_lagrangian_fluid_id(kp[i].FluidType, kp[j].FluidType)) {continue;}
#endif
                    struct kernel_GasGrad kernel;
                    kernel.h_i = h_i;
                    double r2 = 0, h_j = 0;
                    if(!gradient_pair_separation(pos_i, &kernel, j, kp, kc, &r2, &h_j)) {continue;}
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
                }

#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
                const double V_j_inv = kc[j].Density / kp[j].Mass;
#endif
#ifdef COSMIC_RAY_FLUID
                {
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
                        const double d = kc[j].Rad_E_gamma_Pred[k] * V_j_inv - local_rad_n[k];
                        g_rt[k][0] += wx * d;
                        g_rt[k][1] += wy * d;
                        g_rt[k][2] += wz * d;
                    }
                }
#endif
            }

            /* Fused NV_T / SPH gradient normalization + ET projection + simple CR diffusivity */
            const double sph_fac = (sph_gradients_flag_i && kc[i].Density > 0) ? ((double)kp[i].DrkernNgbFactor / (double)kc[i].Density) : 1.0;
#ifdef COSMIC_RAY_FLUID
            for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
                Vec3<MyDouble> gv = {{g_cr[k][0], g_cr[k][1], g_cr[k][2]}};
                if(sph_gradients_flag_i) {gv *= sph_fac;} else {gv = kc[i].NV_T.matvec(gv);}
                kc[i].Gradients.CosmicRayPressure[k] = gv;
            }
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && defined(CRFLUID_DIFFUSION_SIMPLE_DEVICE)
            CR_assign_diffusion_coeff_simple(i, kp, kc);
#endif
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
            for(int k = 0; k < N_RT_FREQ_BINS; k++) {
                Vec3<MyDouble> gv = {{(MyDouble)(MyFloat)g_rt[k][0], (MyDouble)(MyFloat)g_rt[k][1], (MyDouble)(MyFloat)g_rt[k][2]}};
                if(sph_gradients_flag_i) {gv *= sph_fac;} else {gv = kc[i].NV_T.matvec(gv);}
                kc[i].Gradients.Rad_E_gamma_ET[k] = kc[i].ET[k].matvec(gv);
            }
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

    if(!host_zero_copy) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_active);
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_neighbors);
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(d_offsets);
    }
    if(!exec_on_host) {gpu_particles_arena_invalidate();}
}
#endif /* TRANSPORT_GRADIENTS_DIRECT_FASTPATH */

