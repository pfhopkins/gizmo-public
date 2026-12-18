/* gpu_neighbor_list.cc — GPU-accelerated neighbor list construction.
 *
 * Extracted from hydro/density_gpu.cc for reuse by any code that needs
 * a GPU-built CSR neighbor list (density, symmetric list, future loops).
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <cstdio>
#include <cstring>
#include <cstdint>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <memory>
#include <new>
#include <vector>
#include <algorithm>
#include <iterator>
#include <Kokkos_Core.hpp>

/* GPU All mirror: per-TU managed pointer to shared UVM allocation. */
#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../system/gpu_particles_arena.h"
#include "../core/timestep_functions.h"   /* DriftKickTableView for the walk widening */


/* The drift-factor interpolator the walk's widening uses.
 *
 * Refreshed once per call rather than per node: it is the same table the node
 * sweep mirrors (gpu_force_drift.cc), and a walk that built its own would be a
 * second interpolator answering the same question. Null on failure, which simply
 * disables widening -- the walk then opens on the stored length, and the caller's
 * certification is what makes that legal. */

static struct DriftKickTableView g_walk_drift_tables;
static double *g_walk_drift_storage = NULL;
static int g_walk_drift_tables_ok = 0;

/* Refresh once per preparation. Shares drift_kick_table_mirror_refresh with the
   particle drift and the node sweep -- same table, same units, one owner. */
static void gx_walk_drift_tables_refresh(void)
{
    g_walk_drift_tables_ok =
        (drift_kick_table_mirror_refresh(&g_walk_drift_storage, &g_walk_drift_tables) == 0);
}

#include "../core/proto.h"
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"   /* GizmoGpuEvent */

#include "sfc_tiles.h"
#include "sfc_tiles_functions.h"
#include "gpu_neighbor_list.h"
#include "mode_b_local_walker.h"
#include "gpu_dirty_tracker.h"
#include "neighbor_list.h"
#include "ghost_writeback.h"  /* ghost_write_detector_resnapshot_after_lazy_drift, ghost_get_num_local */
#include "ghost_exchange_functions.h"   /* the shared accept predicates (canonical box wrap) */
#include "device_tree_walk.h"          /* the one device tree traversal */
#include "../gravity/forcetree.h"       /* BITFLAG_TOPLEVEL, force_host_lazy_drift_ti */
#include "../gravity/gpu_gravity_tree.h" /* node SoA + drift certification */
#include "../gravity/gpu_peano_walk.h"   /* the domain mirrors the top-leaf map reads */
#include "../gravity/gpu_topology_finalize.h"   /* gpu_tree_node_arrays_on_device */
#include "../gravity/gpu_morton_functions.h" /* Morton128 keys for the index build */
#include "../domain/domain_key_functions.h"  /* the one position -> integer coordinate mapping */
#include "../gravity/ags_functions.h"        /* the AGS inputs of the after-drift reach rule */
#include "../core/predict_functions.h"       /* box_wrap_position_to_primary_image */
#include <Kokkos_Sort.hpp>
#include <type_traits>
#include <cstdarg>
#include <stdexcept>

KOKKOS_INLINE_FUNCTION
static int mode_b_gpu_raw_query(const int *off, int nq, size_t k)
{
    int lo = 0, hi = nq;
    while(lo + 1 < hi) {
        const int mid = lo + (hi - lo) / 2;
        if(k < (size_t)off[mid]) hi = mid; else lo = mid;
    }
    return lo;
}

KOKKOS_INLINE_FUNCTION
static int mode_b_gpu_leaf_accept(const ModeBDeviceQuery &q, int j,
                                  unsigned int type_mask, int search_mode,
                                  mode_b_radius_policy_t policy, double jscale,
                                  double growth_fac, double min_kr,
                                  const struct particle_data *pp,
                                  const struct gas_cell_data *cell,
                                  integertime ti_now,
                                  const struct DriftKickTableView *tables,
                                  int envelope)
{
    const struct particle_data &p = pp[j];
    if(!(type_mask & (1u << p.Type)) || !(p.Mass > 0)) return 0;
    if(envelope && !particle_is_current(j, pp, ti_now)) {
        double center[3], hw = 0.0;
        const int motion = particle_motion_envelope(j, pp, cell, ti_now, tables, center, &hw);
        if(motion == PARTICLE_MOTION_UNBOUNDED) return 1;
        double reach = q.h_search;
        if(search_mode == MODE_B_SEARCH_SYMMETRIC) {
            const double hj = nlr_particle_symmetric_radius_after_drift_P(
                j, pp, growth_fac, min_kr, policy) * jscale;
            if(hj > reach) reach = hj;
        }
        const double w = hw + motion_envelope_test_slack(center, q.pos, reach);
        return gx_boxpair_overlap_wrap_and_test(center[0] - q.pos[0], center[1] - q.pos[1],
                                                center[2] - q.pos[2], w, w, w, reach, reach * reach);
    }
    const double hj = (search_mode == MODE_B_SEARCH_SYMMETRIC)
        ? nlr_particle_symmetric_radius(p, policy) * jscale : 0.0;
    return gx_pair_accept_wrap_and_test((double)p.Pos[0] - q.pos[0],
                                        (double)p.Pos[1] - q.pos[1],
                                        (double)p.Pos[2] - q.pos[2], q.h_search, hj, search_mode);
}

namespace {

struct ModeBFilterPool {
    ModeBDeviceQuery *q = nullptr;          size_t q_cap = 0;
    int              *ro = nullptr;         size_t ro_cap = 0;
    int              *leaves = nullptr;     size_t raw_cap = 0;
    unsigned char    *keep = nullptr;
    unsigned char    *stale_flag = nullptr;
    int              *counts = nullptr;
    int              *out = nullptr;        size_t out_cap = 0; /* reused for pre-drift stale gather & post-drift compaction */
    std::vector<int>  stale_h;
    std::vector<int>  drifted;
    std::vector<int>  hc;
    int               in_use = 0;
    int               closed = 0;
};

static ModeBFilterPool g_modeb_filter_pool;

static void mode_b_filter_pool_free_unfenced(void)
{
    auto &p = g_modeb_filter_pool;
    if(p.q)          {gizmo_gpu_free_device_unfenced(p.q);          p.q = nullptr;          p.q_cap = 0;}
    if(p.counts)     {gizmo_gpu_free_device_unfenced(p.counts);     p.counts = nullptr;}
    if(p.ro)         {gizmo_gpu_free_device_unfenced(p.ro);         p.ro = nullptr;         p.ro_cap = 0;}
    if(p.leaves)     {gizmo_gpu_free_device_unfenced(p.leaves);     p.leaves = nullptr;     p.raw_cap = 0;}
    if(p.keep)       {gizmo_gpu_free_device_unfenced(p.keep);       p.keep = nullptr;}
    if(p.stale_flag) {gizmo_gpu_free_device_unfenced(p.stale_flag); p.stale_flag = nullptr;}
    if(p.out)        {gizmo_gpu_free_device_unfenced(p.out);        p.out = nullptr;        p.out_cap = 0;}
    std::vector<int>().swap(p.stale_h);
    std::vector<int>().swap(p.drifted);
    std::vector<int>().swap(p.hc);
}

static int mode_b_filter_pool_trim_if_idle(void)
{
    auto &p = g_modeb_filter_pool;
    if(p.in_use) {return 0;}
    const bool has_dev = (p.q || p.ro || p.leaves || p.out);
    const bool has_host = (p.stale_h.capacity() > 0 || p.drifted.capacity() > 0 || p.hc.capacity() > 0);
    if(!has_dev && !has_host) {return 0;}
    if(has_dev) {
        try { Kokkos::DefaultExecutionSpace().fence("modeb_filter_pool_trim"); }
        catch(...) { return 0; }
    }
    mode_b_filter_pool_free_unfenced();
    return has_dev ? 1 : 0;
}

static void mode_b_filter_pool_release(void)
{
    g_modeb_filter_pool.closed = 1;
    mode_b_filter_pool_free_unfenced();
}

struct NglScopedDevFree {
    void *ptr = nullptr;
    ~NglScopedDevFree() { if(ptr) { gizmo_gpu_free_device_unfenced(ptr); } }
    void *release() { void *p = ptr; ptr = nullptr; return p; }
};

static inline size_t ngl_alloc_rounded_bytes(size_t b)
{
    if(b == 0) return 0;
    if(b <= 65536ULL) return 65536ULL;
    if(b <= 33554432ULL) {
        size_t cls = 65536ULL;
        while(cls < b) {cls <<= 1;}
        return cls;
    }
    return b;
}

template <typename T>
static bool mode_b_pool_grow_measured(T *&ptr, size_t &cap, size_t need, const char *lbl)
{
    if(ptr && cap >= need) {return true;}
    try {
        size_t want = (cap > 0 && need < cap * 2) ? (cap * 2) : need;
        /* Reclaim undersized idle buffer first so it never blocks admission of its replacement. */
        if(ptr) {
            Kokkos::DefaultExecutionSpace().fence("modeb_pool_reclaim");
            gizmo_gpu_free_device_unfenced(ptr);
            ptr = nullptr;
            cap = 0;
        }
        if(!gizmo_device_has_room(ngl_alloc_rounded_bytes(want * sizeof(T)), 0.5)) {want = need;}
        if(!gizmo_device_has_room(ngl_alloc_rounded_bytes(want * sizeof(T)), 0.5)) {return false;}
        NglScopedDevFree np;
        np.ptr = gizmo_gpu_alloc_device(want * sizeof(T), lbl);
        if(!np.ptr && want > need) {
            want = need;
            np.ptr = gizmo_gpu_alloc_device(want * sizeof(T), lbl);
        }
        if(!np.ptr) {return false;}
        ptr = (T *) np.release();
        cap = want;
        return true;
    } catch(...) {
        return false;
    }
}

} /* anonymous namespace */

int mode_b_gpu_filter_drift_filter(const ModeBDeviceQuery *queries_host, int n_queries,
                                   const int *raw_row_off_host, const int *raw_leaves_host,
                                   size_t n_raw, unsigned int type_mask, int search_mode,
                                   mode_b_radius_policy_t radius_policy, double j_reach_scale,
                                   std::vector<int>& out_row_off, std::vector<int>& out_cands)
{
    if(!queries_host || !raw_row_off_host || !raw_leaves_host || n_queries <= 0 ||
       n_raw < 4096 || n_raw > (256ULL * 1024ULL * 1024ULL / 16ULL) ||
       !gizmo_particle_storage_is_device_resident() || gizmo_gpu_default_space_is_host()) return 0;
    auto &pool = g_modeb_filter_pool;
    if(pool.closed || pool.in_use) return 0;
    GIZMO_GPU_ENSURE_ALL_FRESH();
    if(!gpu_particles_arena_valid()) gpu_particles_arena_acquire(NumPart, P, CellP);
    struct particle_data *pp = gpu_particles_arena_P();
    struct gas_cell_data *cell = gpu_particles_arena_CellP();
    if(!pp || (All.TotN_gas > 0 && !cell)) return 0;
    gx_walk_drift_tables_refresh();
    if(!g_walk_drift_tables_ok) return 0;

    struct ModeBFilterBorrow {
        int &flag;
        bool held = false;
        explicit ModeBFilterBorrow(int &f) : flag(f) {}
        void engage() { if(!held) { flag = 1; held = true; } }
        ~ModeBFilterBorrow() { if(held) { flag = 0; } }
    } borrow_guard(pool.in_use);

    try {
        using Dev = GIZMO_KOKKOS_DEVICE_SPACE;
        using UV = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
        using HQ = Kokkos::View<const ModeBDeviceQuery*, Kokkos::HostSpace, UV>;
        using HI = Kokkos::View<const int*, Kokkos::HostSpace, UV>;
        using HIm = Kokkos::View<int*, Kokkos::HostSpace, UV>;
        using DQ = Kokkos::View<ModeBDeviceQuery*, Dev, UV>;
        using DI = Kokkos::View<int*, Dev, UV>;

        const size_t nq = (size_t)n_queries;

        /* Preflight combined growth across the 3 filter+count buffer groups (rounded per buffer
         * to the device allocator's 64 KiB..32 MiB cache size classes) BEFORE borrowing pool.in_use
         * so HBM pressure can reclaim stale pool buffers. Compaction storage (pool.out, shared
         * across disjoint stale-gather and final-compact phases) is budgeted from measured counts. */
        bool need_q = false, need_ro = false, need_raw = false;
        size_t q_want = 0, ro_want = 0, r_want = 0;
        auto compute_modeb_plan = [&](bool exact_only) -> size_t {
            need_q   = (!pool.q || pool.q_cap < nq || !pool.counts);
            need_ro  = (!pool.ro || pool.ro_cap < nq + 1);
            need_raw = (!pool.leaves || pool.raw_cap < n_raw || !pool.keep || !pool.stale_flag);
            q_want   = need_q   ? ((!exact_only && pool.q_cap     > 0 && nq    < pool.q_cap     * 2) ? (pool.q_cap     * 2) : nq)    : pool.q_cap;
            ro_want  = need_ro  ? ((!exact_only && pool.ro_cap    > 0 && nq+1  < pool.ro_cap    * 2) ? (pool.ro_cap    * 2) : nq+1)  : pool.ro_cap;
            r_want   = need_raw ? ((!exact_only && pool.raw_cap   > 0 && n_raw < pool.raw_cap   * 2) ? (pool.raw_cap   * 2) : n_raw) : pool.raw_cap;
            size_t tot = 0;
            if(need_q)   tot += ngl_alloc_rounded_bytes(q_want * sizeof(ModeBDeviceQuery)) + ngl_alloc_rounded_bytes(q_want * sizeof(int));
            if(need_ro)  tot += ngl_alloc_rounded_bytes(ro_want * sizeof(int));
            if(need_raw) tot += ngl_alloc_rounded_bytes(r_want * sizeof(int)) + ngl_alloc_rounded_bytes(r_want) + ngl_alloc_rounded_bytes(r_want);
            return tot;
        };
        bool exact_only = false;
        size_t grow_bytes = compute_modeb_plan(/*exact_only=*/false);
        if(grow_bytes > 0) {
            if(!gizmo_device_has_room(grow_bytes, 0.5)) {
                exact_only = true;
                grow_bytes = compute_modeb_plan(/*exact_only=*/true);
                if(!gizmo_device_has_room(grow_bytes, 0.5)) return 0;
            }
            /* Recompute in case gizmo_device_has_room trimmed idle Mode-B buffers. */
            const size_t post_bytes = compute_modeb_plan(exact_only);
            if(post_bytes > grow_bytes) {
                if(!gizmo_device_has_room(post_bytes, 0.5)) {
                    exact_only = true;
                    const size_t post_exact = compute_modeb_plan(/*exact_only=*/true);
                    if(!gizmo_device_has_room(post_exact, 0.5)) return 0;
                }
            }
        }
        borrow_guard.engage();

        /* Ensure pooled device buffers (zero cudaMalloc/cudaFree on steady-state calls). */
        if(need_q) {
            NglScopedDevFree nq_p, nc_p;
            nq_p.ptr = gizmo_gpu_alloc_device(q_want * sizeof(ModeBDeviceQuery), "modeb_pool_q");
            if(nq_p.ptr) nc_p.ptr = gizmo_gpu_alloc_device(q_want * sizeof(int), "modeb_pool_counts");
            if(!nq_p.ptr || !nc_p.ptr) return 0;
            if(pool.q || pool.counts) {
                Kokkos::DefaultExecutionSpace().fence("modeb_pool_grow_q");
                if(pool.q) gizmo_gpu_free_device_unfenced(pool.q);
                if(pool.counts) gizmo_gpu_free_device_unfenced(pool.counts);
            }
            pool.q = (ModeBDeviceQuery *) nq_p.release();
            pool.counts = (int *) nc_p.release();
            pool.q_cap = q_want;
        }
        if(need_ro) {
            NglScopedDevFree nro;
            nro.ptr = gizmo_gpu_alloc_device(ro_want * sizeof(int), "modeb_pool_ro");
            if(!nro.ptr) return 0;
            if(pool.ro) {
                Kokkos::DefaultExecutionSpace().fence("modeb_pool_grow_ro");
                gizmo_gpu_free_device_unfenced(pool.ro);
            }
            pool.ro = (int *) nro.release();
            pool.ro_cap = ro_want;
        }
        if(need_raw) {
            NglScopedDevFree nl, nk, ns;
            nl.ptr = gizmo_gpu_alloc_device(r_want * sizeof(int), "modeb_pool_leaves");
            if(nl.ptr) nk.ptr = gizmo_gpu_alloc_device(r_want, "modeb_pool_keep");
            if(nk.ptr) ns.ptr = gizmo_gpu_alloc_device(r_want, "modeb_pool_stale_f");
            if(!nl.ptr || !nk.ptr || !ns.ptr) return 0;
            if(pool.leaves || pool.keep || pool.stale_flag) {
                Kokkos::DefaultExecutionSpace().fence("modeb_pool_grow_raw");
                if(pool.leaves) gizmo_gpu_free_device_unfenced(pool.leaves);
                if(pool.keep) gizmo_gpu_free_device_unfenced(pool.keep);
                if(pool.stale_flag) gizmo_gpu_free_device_unfenced(pool.stale_flag);
            }
            pool.leaves = (int *) nl.release();
            pool.keep = (unsigned char *) nk.release();
            pool.stale_flag = (unsigned char *) ns.release();
            pool.raw_cap = r_want;
        }
        const Kokkos::DefaultExecutionSpace exec;
        DQ q(pool.q, nq);
        DI ro(pool.ro, nq + 1);
        DI leaves(pool.leaves, n_raw);
        DI counts(pool.counts, nq);
        unsigned char *d_keep = pool.keep;
        unsigned char *d_stale_flag = pool.stale_flag;
        int *d_counts = pool.counts;
        const int *d_ro = pool.ro;
        const ModeBDeviceQuery *d_q = pool.q;
        const int *d_leaves = pool.leaves;

        Kokkos::deep_copy(exec, q, HQ(queries_host, nq));
        Kokkos::deep_copy(exec, ro, HI(raw_row_off_host, nq + 1));
        Kokkos::deep_copy(exec, leaves, HI(raw_leaves_host, n_raw));

        const integertime ti_now = All.Ti_Current;
        const double growth_fac = kernel_radius_drift_max_growth_factor();
        const double min_kr = All.MinKernelRadius;
        const DriftKickTableView tables = g_walk_drift_tables;
        int64_t n_stale_ll = 0;
        Kokkos::parallel_reduce("modeb_raw_filter", Kokkos::RangePolicy<size_t>(exec, 0, n_raw),
            KOKKOS_LAMBDA(const size_t k, int64_t &l_stale) {
                const int aa = mode_b_gpu_raw_query(d_ro, n_queries, k);
                const int j = d_leaves[k];
                const unsigned char keep = (unsigned char)mode_b_gpu_leaf_accept(d_q[aa], j, type_mask, search_mode,
                                                                                 radius_policy, j_reach_scale,
                                                                                 growth_fac, min_kr, pp, cell,
                                                                                 ti_now, &tables, 1);
                d_keep[k] = keep;
                const unsigned char stale = (unsigned char)(keep && !particle_is_current(j, pp, ti_now));
                d_stale_flag[k] = stale;
                l_stale += stale;
            }, n_stale_ll);
        if(gizmo_gpu_check_last_error("modeb_raw_filter", (int)((n_raw > 2000000000ULL) ? 2000000000ULL : n_raw), 0) != 0) {
            out_row_off.clear(); out_cands.clear(); return 0;
        }
        auto &stale_h = pool.stale_h;
        auto &drifted = pool.drifted;
        auto &hc = pool.hc;
        if(n_stale_ll < 0 || (uint64_t)n_stale_ll > (uint64_t)n_raw) {
            out_row_off.clear(); out_cands.clear(); return 0;
        }
        const int n_stale = (int)n_stale_ll;
        if(n_stale > 0) {
            if(!mode_b_pool_grow_measured(pool.out, pool.out_cap, (size_t)n_stale, "modeb_pool_out")) return 0;
            DI stale(pool.out, (size_t)n_stale);
            int *d_stale = pool.out;
            int64_t scanned_stale = 0;
            Kokkos::parallel_scan("modeb_raw_stale_compact", Kokkos::RangePolicy<size_t>(exec, 0, n_raw),
                KOKKOS_LAMBDA(const size_t k, int64_t &pos, const bool final) {
                    const int64_t hit = d_stale_flag[k] ? 1 : 0;
                    if(final && hit && pos < n_stale_ll) {d_stale[pos] = d_leaves[k];}
                    pos += hit;
                }, scanned_stale);
            if(gizmo_gpu_check_last_error("modeb_raw_stale_compact", n_stale, 0) != 0 || scanned_stale != n_stale_ll) {
                out_row_off.clear(); out_cands.clear(); return 0;
            }
            stale_h.resize((size_t)n_stale);
            Kokkos::deep_copy(exec, HIm(stale_h.data(), (size_t)n_stale), stale);
            exec.fence("modeb_raw_filter_pre_drift");
            if(gizmo_gpu_check_last_error("modeb_raw_stale_d2h", n_stale, 0) != 0) {
                out_row_off.clear(); out_cands.clear(); return 0;
            }
            std::sort(stale_h.begin(), stale_h.end());
            stale_h.erase(std::unique(stale_h.begin(), stale_h.end()), stale_h.end());
            drifted.resize(stale_h.size());
            int n_drifted = 0;
            if(drift_particles_batch(stale_h.data(), (int)stale_h.size(), ti_now, drifted.data(), &n_drifted) != 0) return 0;
            if(n_drifted > 0) gizmo_mark_kernel_radius_dirty_indices(drifted.data(), n_drifted);
        }
        if(n_stale > 0) {
            Kokkos::parallel_for("modeb_raw_filter_post_drift", Kokkos::RangePolicy<size_t>(exec, 0, n_raw), KOKKOS_LAMBDA(size_t k) {
                if(!d_keep[k]) return;
                const int aa = mode_b_gpu_raw_query(d_ro, n_queries, k);
                d_keep[k] = (unsigned char)mode_b_gpu_leaf_accept(d_q[aa], d_leaves[k], type_mask,
                                                                  search_mode, radius_policy,
                                                                  j_reach_scale, growth_fac, min_kr,
                                                                  pp, cell, ti_now, &tables, 0);
            });
        }
        using CountTeamPol = Kokkos::TeamPolicy<Kokkos::DefaultExecutionSpace>;
        Kokkos::parallel_for("modeb_raw_counts", CountTeamPol(exec, n_queries, Kokkos::AUTO),
            KOKKOS_LAMBDA(const CountTeamPol::member_type &team) {
                const int aa = team.league_rank();
                const int lo = d_ro[aa];
                const int hi = d_ro[aa + 1];
                int sum = 0;
                Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team, lo, hi),
                                        [&](const int k, int &acc) { acc += d_keep[k] ? 1 : 0; }, sum);
                if(team.team_rank() == 0) d_counts[aa] = sum;
            });
        hc.resize(nq);
        Kokkos::deep_copy(exec, HIm(hc.data(), nq), counts);
        exec.fence("modeb_raw_counts_d2h");
        if(gizmo_gpu_check_last_error("modeb_raw_counts", n_queries, 0) != 0) {
            out_row_off.clear(); out_cands.clear(); return 0;
        }
        out_row_off.assign(nq + 1, 0);
        for(int aa = 0; aa < n_queries; aa++) {
            if(hc[(size_t)aa] < 0) {out_row_off.clear(); out_cands.clear(); return 0;}
            out_row_off[(size_t)aa + 1] = out_row_off[(size_t)aa] + hc[(size_t)aa];
        }
        const int n_out = out_row_off.back();
        if(n_out < 0 || (size_t)n_out > n_raw) {
            out_row_off.clear(); out_cands.clear(); return 0;
        }
        out_cands.resize((size_t)n_out);
        if(n_out > 0) {
            if(!mode_b_pool_grow_measured(pool.out, pool.out_cap, (size_t)n_out, "modeb_pool_out")) {
                out_row_off.clear(); out_cands.clear(); return 0;
            }
            DI out(pool.out, (size_t)n_out);
            int *d_out = pool.out;
            const int64_t n_out_ll = (int64_t)n_out;
            int64_t scanned_out = 0;
            Kokkos::parallel_scan("modeb_raw_keep_compact", Kokkos::RangePolicy<size_t>(exec, 0, n_raw),
                KOKKOS_LAMBDA(const size_t k, int64_t &pos, const bool final) {
                    const int64_t keep = d_keep[k] ? 1 : 0;
                    if(final && keep && pos < n_out_ll) {d_out[pos] = d_leaves[k];}
                    pos += keep;
                }, scanned_out);
            if(gizmo_gpu_check_last_error("modeb_raw_keep_compact", n_out, 0) != 0 || scanned_out != n_out_ll) {
                out_row_off.clear(); out_cands.clear(); return 0;
            }
            Kokkos::deep_copy(exec, HIm(out_cands.data(), (size_t)n_out), out);
            exec.fence("modeb_raw_compact_done");
            if(gizmo_gpu_check_last_error("modeb_raw_compact_d2h", n_out, 0) != 0) {
                out_row_off.clear(); out_cands.clear(); return 0;
            }
        }
        return 1;
    } catch(...) {
        try { Kokkos::fence("modeb_raw_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "mode_b_gpu_filter_drift_filter: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        out_row_off.clear(); out_cands.clear(); return 0;
    }
}

/* TILE_PERIODIC_X/Y/Z defined in sfc_tiles.h (included via gpu_neighbor_list.h) */

/* The kept indexes (gpu_neighbor_list.h): the gas index, whose owned segment is kept across sync points,
 * and the all-types index, released at every sync point.  Both are built lazily by the first list build
 * that uses them. */
static gpu_spatial_index_t g_step_sidx{};
static gpu_spatial_index_t g_step_sidx_alltypes{};


gpu_spatial_index_t *gpu_step_sidx_ptr(void) { return &g_step_sidx; }
gpu_spatial_index_t *gpu_step_sidx_alltypes_ptr(void) { return &g_step_sidx_alltypes; }


/* A particle moved or its reach changed (gpu_neighbor_list.h).  Each kept owned segment registers its
 * source range with the dirty tracker, so a mark reaches every segment that holds the particle, and the
 * leaf mirror takes the position from it; the ghost-exchange supply cache holds membership only and
 * needs none. */
void gizmo_mark_kernel_radius_dirty_indices(const int *indices, int n)
{
    if(!indices || n <= 0) return;
    gpu_dirty_tracker_mark_indices(indices, n, GPU_DIRTY_FIELD_SPATIAL);
}
void gizmo_mark_kernel_radius_dirty_range(int start, int end)
{
    if(end <= start) return;
    gpu_dirty_tracker_mark_range(start, end, GPU_DIRTY_FIELD_SPATIAL);
}
void gizmo_mark_kernel_radius_only_dirty_indices(const int *indices, int n)
{
    if(!indices || n <= 0) return;
    gpu_dirty_tracker_mark_indices(indices, n, GPU_DIRTY_FIELD_RADIUS);
    nlr_mode_b_sym_step_cache_invalidate();
}
void gizmo_mark_position_dirty_indices(const int *indices, int n)
{
    if(!indices || n <= 0) return;
    gpu_dirty_tracker_mark_indices(indices, n, GPU_DIRTY_FIELD_POSITION);
    nlr_mode_b_sym_step_cache_invalidate();
}
void gizmo_mark_type_dirty(int particle)
{
    if(particle >= 0) {
        gpu_dirty_tracker_mark_indices(&particle, 1, GPU_DIRTY_FIELD_TYPE);
        nlr_mode_b_sym_step_cache_invalidate();
    }
}

/* ---- The device leaf mirror (neighbor_list.h).  Position and type of every tree particle slot, indexed by
 * particle index, sized to the slots a walk can reach (with headroom, and grown -- then filled whole -- when a
 * later walk can reach further, which is also how a live insertion past the end is taken in).  One dirty-tracker
 * registration on POSITION|TYPE feeds it (drifts mark it through the spatial marks; non-drift position writers
 * and type changes mark it explicitly), and a slots-moved count forces a whole fill after a decomposition or a
 * rearrangement, steps which already pay O(N).  Every other refresh is O(marked slots), and nothing here runs
 * until a device walk asks for the mirror, so a step whose walks all stay on the host never touches it. ---- */
static Vec3<MyDouble>     *g_leaf_pos = nullptr;
static unsigned char      *g_leaf_type = nullptr;
static int                 g_leaf_capacity = 0;
static gpu_dirty_handle_t  g_leaf_dirty = -1;
static int                 g_leaf_unavailable = 0;      /* setup failed: not retried until the tree is released */
static unsigned long long  g_leaf_slots_moved = 1;          /* bumped whenever particles change slots */
static unsigned long long  g_leaf_slots_moved_filled = 0;   /* its value at the last whole fill */
/* Marked slots above which the next use fills the mirror whole instead of slot by slot.  This is the value
 * the mirror's performance was measured with end to end (upkeep well under 1% of the walk it serves); the
 * crossover between the two refresh forms has not been priced on its own. */
#define LEAF_MIRROR_WHOLE_FILL_THRESHOLD (1 << 18)

void gpu_leaf_mirror_note_slots_moved(void)
{
    g_leaf_slots_moved++;
    nlr_mode_b_sym_step_cache_invalidate();
}

void gpu_leaf_mirror_release(void)
{
    if(g_leaf_pos || g_leaf_type) {
        Kokkos::fence("gpu_leaf_mirror_release");
        if(g_leaf_pos)  {gizmo_gpu_free_device_unfenced(g_leaf_pos);  g_leaf_pos = nullptr;}
        if(g_leaf_type) {gizmo_gpu_free_device_unfenced(g_leaf_type); g_leaf_type = nullptr;}
    }
    gpu_dirty_tracker_unregister(g_leaf_dirty); g_leaf_dirty = -1;
    g_leaf_capacity = 0;
    g_leaf_slots_moved_filled = 0;
    g_leaf_unavailable = 0;
}

struct LeafMirrorCollect {std::vector<int> *list; int limit;};
static void leaf_mirror_collect_cb(int j, void *userdata)
{
    LeafMirrorCollect *c = (LeafMirrorCollect *) userdata;
    if(j >= 0 && j < c->limit) {c->list->push_back(j);}
}

GxLeafMirrorView gx_leaf_mirror_current(int n_reachable)
{
    const GxLeafMirrorView none;
    const int slots = All.TreeParticleSlots;
    if(g_leaf_unavailable || slots <= 0 || n_reachable <= 0 || n_reachable > slots || n_reachable > NumPart) {return none;}
    if(g_leaf_capacity < n_reachable) {
        const int capacity = (n_reachable + n_reachable / 8 + 1 < slots) ? (n_reachable + n_reachable / 8 + 1) : slots;
        /* Both arrays and the registration, or none of them: nothing partial is ever published.  A refusal
         * (device memory, or no free tracker slot) leaves this rank on the particle records until the tree
         * is next released, rather than retrying the same allocation on every batch. */
        gpu_leaf_mirror_release();
        Vec3<MyDouble> *pos  = (Vec3<MyDouble> *) gizmo_gpu_alloc_device((size_t)capacity * sizeof(Vec3<MyDouble>), "leaf_mirror_pos");
        unsigned char  *type = (unsigned char *) gizmo_gpu_alloc_device((size_t)capacity * sizeof(unsigned char), "leaf_mirror_type");
        const gpu_dirty_handle_t dirty = (pos && type) ?
            gpu_dirty_tracker_register(0, capacity, 0, GPU_DIRTY_FIELD_POSITION | GPU_DIRTY_FIELD_TYPE, LEAF_MIRROR_WHOLE_FILL_THRESHOLD) : -1;
        if(dirty < 0) {
            if(pos)  {gizmo_gpu_free_device(pos);}
            if(type) {gizmo_gpu_free_device(type);}
            g_leaf_unavailable = 1;
            return none;
        }
        g_leaf_pos = pos; g_leaf_type = type; g_leaf_dirty = dirty; g_leaf_capacity = capacity;
        g_leaf_slots_moved_filled = 0;
    }
    struct particle_data *Pd = P;
    Vec3<MyDouble> *lp = g_leaf_pos;
    unsigned char  *lt = g_leaf_type;
    const int n_live = (NumPart < g_leaf_capacity) ? NumPart : g_leaf_capacity;
    if(g_leaf_slots_moved_filled != g_leaf_slots_moved || gpu_dirty_tracker_is_all_dirty(g_leaf_dirty)) {
        Kokkos::parallel_for("leaf_mirror_fill", n_live, KOKKOS_LAMBDA(int j) {lp[j] = Pd[j].Pos; lt[j] = (unsigned char)Pd[j].Type;});
        Kokkos::fence();
        gpu_dirty_tracker_clear(g_leaf_dirty);
        g_leaf_slots_moved_filled = g_leaf_slots_moved;
    } else if(gpu_dirty_tracker_popcount(g_leaf_dirty) > 0) {
        static std::vector<int> marked; marked.clear();
        LeafMirrorCollect collect = {&marked, n_live};
        gpu_dirty_tracker_consume(g_leaf_dirty, leaf_mirror_collect_cb, &collect);
        const int n_marked = (int) marked.size();
        if(n_marked > 0) {
            int *idx = (int *) gizmo_gpu_alloc_shared((size_t)n_marked * sizeof(int), "leaf_mirror_marked");
            if(!idx) {g_leaf_slots_moved_filled = 0; return none;}   /* the marks are consumed: the next use fills whole */
            for(int k = 0; k < n_marked; k++) {idx[k] = marked[k];}
            Kokkos::parallel_for("leaf_mirror_refresh", n_marked, KOKKOS_LAMBDA(int k) {
                const int j = idx[k]; lp[j] = Pd[j].Pos; lt[j] = (unsigned char)Pd[j].Type;});
            Kokkos::fence();
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(idx);
        }
    }
    GxLeafMirrorView view;
    view.pos = g_leaf_pos; view.type = g_leaf_type;
    return view;
}

/* The owned particles' epoch: bumped whenever an index's rows over the owned
 * particles stop describing them in a way the particle count cannot show (see
 * gpu_sidx_notify_owned_changed). gpu_ngb_list_build stamps it into each index at
 * build and requires it to still match before reusing it. The imported particles
 * need no counter here: the ghost exchange already records whether a pool is live
 * and which import produced it (ghost_pool_is_live, ghost_provenance_epoch). */
static uint64_t g_sidx_owned_epoch = 0;

/* Deferred motion-bound raise records for g_step_sidx: computed on the host when velocities
 * change (preserving the peak motion range and immediate non-finite check), then uploaded and
 * applied in one batch only if g_step_sidx is actually queried by a GPU neighbour-list build. */
struct SidxRaiseRecord;
static std::vector<SidxRaiseRecord> *g_step_sidx_pending_motion = nullptr;
static constexpr size_t SIDX_PENDING_MOTION_CAP = 262144;
static void sidx_clear_pending_motion(void);

void gpu_sidx_notify_owned_changed(void)
{
    g_sidx_owned_epoch++;
    sidx_clear_pending_motion();
}

/* Particles that stopped being gas in place, counted; see gpu_sidx_notify_member_lost. */
static uint64_t g_sidx_member_loss_epoch = 0;

void gpu_sidx_notify_member_lost(int particle)
{
    g_sidx_member_loss_epoch++;
    gpu_dirty_tracker_mark_indices(&particle, 1, GPU_DIRTY_FIELD_ALL);   /* the gas index retires its slot at its next maintenance */
}

/* The order peano_hilbert_order last left the rank's particles in, recorded with the layout change that
 * followed it (gpu_sidx_notify_owned_changed): it holds while the owned epoch, the time and the particle
 * count are the ones recorded, and the next layout change of any kind advances the epoch. */
static struct {int valid; uint64_t owned_epoch; integertime ti; int num_part;} g_sidx_particles_ordered = {0, 0, 0, 0};

void gpu_sidx_notify_owned_reordered(void)
{
    gpu_sidx_notify_owned_changed();
    g_sidx_particles_ordered.valid = 1;
    g_sidx_particles_ordered.owned_epoch = g_sidx_owned_epoch;
    g_sidx_particles_ordered.ti = gizmo_host_ti_current();
    g_sidx_particles_ordered.num_part = NumPart;
}

/* Whether the particles [0, owned_end) are still in the order that decomposition left them in, at this
 * time.  That decomposition drifted every particle to this time, wrapped them into the box and measured
 * the extent around them before ordering them, so each is current and inside the key extent: a segment
 * built over them now needs no keys and no sort.  Order is a performance property of the tiles, never a
 * correctness one. */
static int sidx_particles_still_ordered(int owned_end, integertime t_now)
{
    return g_sidx_particles_ordered.valid && g_sidx_particles_ordered.owned_epoch == g_sidx_owned_epoch &&
           g_sidx_particles_ordered.ti == t_now && g_sidx_particles_ordered.num_part == owned_end;
}


/* A new sync point.  The gas index is KEPT: it describes its members as of its reference time, and
 * every walk reads it at the time of the search (sfc_tiles.h), so a drift needs nothing here.  The
 * all-types index is not kept -- only the gas index has its bounds raised when its members are kicked
 * or their motion is written -- so it is released, and the first sink call of the sync point rebuilds it. */
void gpu_step_sidx_invalidate(void)
{
    gpu_spatial_index_free(&g_step_sidx_alltypes);
}

void gpu_step_sidx_invalidate_full(void)
{
    gpu_spatial_index_free(&g_step_sidx_alltypes);
    gpu_spatial_index_free(&g_step_sidx);
}


/* How far a tile's box can grow per unit drift interval, relative to its own size or reach.  Once that
 * growth times the interval since the index was built passes SIDX_MAX_BOX_GROWTH, searching the kept
 * index costs more than rebuilding it.  Performance only: a value that lags a raise delays a rebuild and
 * never admits a wrong answer. */
static constexpr double SIDX_MAX_BOX_GROWTH = 1.0;

/* The search size, as a fraction of the segment's source particles (the rank's own particles it is built
 * over, owned_end; the 1% was measured with this denominator), above which a segment whose members are all
 * current is rebuilt rather than read in its drifted frame.  A drifted-frame walk costs several times an
 * exact one per query (a motion envelope per node and per candidate), while a build costs per member;
 * measured, the two balance near a search of one percent of the source range.  An internal performance
 * heuristic: either choice gives the same list. */
static constexpr double SIDX_FRESH_SEARCH_FRACTION = 0.01;

KOKKOS_INLINE_FUNCTION
static double sidx_tile_looseness_eval(const double lo[3], const double hi[3],
                                       const double u_min[3], const double u_max[3],
                                       double rho, double hmax)
{
    double w = 0;
    for(int k = 0; k < 3; k++) {
        const double growth = (u_max[k] - u_min[k]) + 2.0 * rho;
        if(!(growth > 0)) {continue;}
        double size = hi[k] - lo[k];
        if(hmax > size) {size = hmax;}
        const double r = (size > 0) ? growth / size : MAX_REAL_NUMBER;
        if(r > w) {w = r;}
    }
    return w;
}

KOKKOS_INLINE_FUNCTION
double sidx_tile_looseness(const sfc_tile_t &tile)
{
    return sidx_tile_looseness_eval(tile.lo, tile.hi, tile.u_min, tile.u_max, tile.rho, tile.hmax);
}

/* Concurrent-writer variant: reads mutable motion/reach bounds atomically while other threads
 * may be widening the same tile via sidx_widen(). tile->lo/hi are immutable after build. */
KOKKOS_INLINE_FUNCTION
double sidx_tile_looseness_atomic(sfc_tile_t *tile)
{
    double u_min[3], u_max[3];
    for(int k = 0; k < 3; k++) {
        u_min[k] = Kokkos::atomic_load(&tile->u_min[k]);
        u_max[k] = Kokkos::atomic_load(&tile->u_max[k]);
    }
    return sidx_tile_looseness_eval(tile->lo, tile->hi, u_min, u_max,
                                    Kokkos::atomic_load(&tile->rho),
                                    Kokkos::atomic_load(&tile->hmax));
}

/* Release one segment.  Its own dirty-tracker registration goes with it, so releasing one segment never
 * touches another's. */
static void sidx_segment_free(gpu_index_segment_t *seg)
{
    /* Ordering, not cleanup. kokkos_free does not synchronize, so releasing a
     * device allocation while a kernel may still be reading it is a
     * use-after-free. The fence lives HERE, with the release, so that no caller
     * can omit it -- this function is reached from the step loop, the
     * decomposition boundary, the ghost cleanup and the cached-index staleness
     * guard, and putting the rule in any one of those leaves the next caller free
     * to reintroduce the hazard. Skipped when there is nothing device-side to release. */
    if(seg->d_compact_xyzh || seg->d_pool || seg->d_bvh || seg->d_tiles || seg->d_slot_of || seg->d_level_nodes ||
       seg->d_shear_folds || seg->looseness) {
        Kokkos::fence();
    }
    if(seg->d_compact_xyzh) {gizmo_gpu_free_device_unfenced(seg->d_compact_xyzh);}
    if(seg->d_pool) {gizmo_gpu_free_device_unfenced(seg->d_pool);}
    if(seg->d_bvh) {gizmo_gpu_free_device_unfenced(seg->d_bvh);}
    if(seg->d_tiles) {gizmo_gpu_free_device_unfenced(seg->d_tiles);}
    if(seg->d_slot_of) {gizmo_gpu_free_device_unfenced(seg->d_slot_of);}
    if(seg->d_level_nodes) {gizmo_gpu_free_device_unfenced(seg->d_level_nodes);}
    if(seg->d_shear_folds) {gizmo_gpu_free_device_unfenced(seg->d_shear_folds);}
    if(seg->h_level_offsets) {Kokkos::kokkos_free<Kokkos::HostSpace>(seg->h_level_offsets);}
    if(seg->looseness) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(seg->looseness);}
    if(seg == &g_step_sidx.owned) {sidx_clear_pending_motion();}
    if(seg->dirty_handle >= 0) {gpu_dirty_tracker_unregister(seg->dirty_handle);}
    *seg = gpu_index_segment_t{};
}

void gpu_spatial_index_free(gpu_spatial_index_t *idx)
{
    sidx_segment_free(&idx->ghost);
    sidx_segment_free(&idx->owned);
    idx->cache_tbm = -1;
    idx->cache_radius_policy = MODE_B_RADIUS_DEFAULT;
}

void gpu_sidx_ghost_pool_cleanup(void)
{
    sidx_segment_free(&g_step_sidx.ghost);
    gpu_spatial_index_free(&g_step_sidx_alltypes);
}


/* Exhaustion is reported by returning NULL, so the checks below are live code and
 * the run stops cleanly instead of aborting mid-flight. A zero-byte request is
 * treated as nothing to allocate, which the callers here read as a refusal. */
static void *ngl_alloc_shared(size_t bytes, const char *label)
{
    if(bytes == 0) {return NULL;}
    return gizmo_gpu_alloc_shared(bytes, label);
}
static void *ngl_alloc_device(size_t bytes, const char *label)
{
    if(bytes == 0) {return NULL;}
    return gizmo_gpu_alloc_device(bytes, label);
}


/* ---- Keeping the kept index's bounds true (sfc_tiles.h) ----------------------------------------
 * A member's velocity range is re-read when its velocity changes, and its reach when its radius does;
 * the tile and the nodes above it are widened to cover the new value.  Bounds only ever widen.  A
 * raise costs the members it is handed and the paths from their tiles to the root -- or, when those
 * paths together cost more than one sweep of the index, one sweep of it, level by level. */

/* What one member contributes to the bounds of its tile and of the nodes above it. */
struct SidxRaise {
    double u_min[3], u_max[3];
    double rho;
    double hmax;
    double hmax_by_type[TILE_NUM_PTYPES];
};

/* Widen the bounds of a tile or node to cover `m` (a member, a tile or a node).  Called concurrently
 * -- members of one tile, walks up shared ancestors -- so each field is checked with an atomic load
 * and raised atomically; skips the atomic RMW when the bound already covers the value.  Returns 1 if a bound moved. */
template <class Box, class Src>
KOKKOS_INLINE_FUNCTION
int sidx_widen(Box *b, const Src &m)
{
    int moved = 0;
    for(int k = 0; k < 3; k++) {
        if(m.u_min[k] < Kokkos::atomic_load(&b->u_min[k]) && Kokkos::atomic_fetch_min(&b->u_min[k], m.u_min[k]) > m.u_min[k]) {moved = 1;}
        if(m.u_max[k] > Kokkos::atomic_load(&b->u_max[k]) && Kokkos::atomic_fetch_max(&b->u_max[k], m.u_max[k]) < m.u_max[k]) {moved = 1;}
    }
    if(m.rho  > Kokkos::atomic_load(&b->rho)  && Kokkos::atomic_fetch_max(&b->rho,  m.rho)  < m.rho)  {moved = 1;}
    if(m.hmax > Kokkos::atomic_load(&b->hmax) && Kokkos::atomic_fetch_max(&b->hmax, m.hmax) < m.hmax) {moved = 1;}
    for(int t = 0; t < TILE_NUM_PTYPES; t++) {
        if(m.hmax_by_type[t] > Kokkos::atomic_load(&b->hmax_by_type[t]) &&
           Kokkos::atomic_fetch_max(&b->hmax_by_type[t], m.hmax_by_type[t]) < m.hmax_by_type[t]) {moved = 1;}
    }
    return moved;
}

/* The same widening by a single writer: each bound is raised in place, with no atomics. */
template <class Box, class Src>
KOKKOS_INLINE_FUNCTION
void sidx_widen_plain(Box *b, const Src &m)
{
    for(int k = 0; k < 3; k++) {
        if(m.u_min[k] < b->u_min[k]) {b->u_min[k] = m.u_min[k];}
        if(m.u_max[k] > b->u_max[k]) {b->u_max[k] = m.u_max[k];}
    }
    if(m.rho  > b->rho)  {b->rho  = m.rho;}
    if(m.hmax > b->hmax) {b->hmax = m.hmax;}
    for(int t = 0; t < TILE_NUM_PTYPES; t++) {if(m.hmax_by_type[t] > b->hmax_by_type[t]) {b->hmax_by_type[t] = m.hmax_by_type[t];}}
}

/* Re-establish, level by level from the leaves, that every node covers its children.  Each node of a
 * level has one writer, and its children were finished at the level before, so the union is plain.
 * Returns 0 on success, 1 if any level reported a GPU error (segment is marked rebuild_needed). */
static int sidx_widen_all_levels(gpu_index_segment_t *seg)
{
    const sfc_tile_t *tiles = seg->d_tiles;
    tile_bvh_node_t *bvh = seg->d_bvh;
    const int *level_nodes = seg->d_level_nodes;
    /* Pre-construct fence labels before submitting work so recovery fencing cannot allocate. */
    std::string fence_label, recover_label;
    try {
        fence_label.assign("sidx_widen_all_levels");
        recover_label.assign("sidx_widen_all_levels_recover");
    } catch(...) {
        seg->rebuild_needed = 1;
        sidx_clear_pending_motion();
        gizmo_request_controlled_stop(7711, "GPU neighbor-index BVH widen could not allocate fence labels",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    /* Each level reads the one below it.  The levels are launched in order on one execution space instance, which runs
     * them in order, so the host waits once, after the last. */
    try {
        for(int L = 0; L < seg->nlevels; L++) {
            Kokkos::parallel_for("sidx_widen_level",
                                 Kokkos::RangePolicy<>(seg->h_level_offsets[L], seg->h_level_offsets[L + 1]),
                                 KOKKOS_LAMBDA(int q) {
                tile_bvh_node_t *node = &bvh[level_nodes[q]];
                if(node->left < 0) {sidx_widen_plain(node, tiles[-(node->left + 1)]);}
                else {sidx_widen_plain(node, bvh[node->left]); sidx_widen_plain(node, bvh[node->right]);}
            });
        }
        Kokkos::fence(fence_label);
    } catch(...) {
        try { Kokkos::fence(recover_label); }
        catch(...) {
            gizmo_fatal_fast_exit(7711, "sidx_widen_all_levels: recovery fence failed after Kokkos exception");
        }
        seg->rebuild_needed = 1;
        sidx_clear_pending_motion();
        gizmo_request_controlled_stop(7711, "GPU neighbor-index BVH widen raised a device exception",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    if(gizmo_gpu_check_last_error("sidx_widen_level", seg->nlevels)) {
        seg->rebuild_needed = 1;
        return 1;
    }
    return 0;
}

/* ======================================================================================================
 * Building a segment of the index.
 *
 * One builder for every route, templated on where it runs: the host (its working space in the memory
 * arena, then one copy of the finished index to the device) or the device (built in place).  The steps:
 *   1. the members of the source range, compacted in particle order by a prefix sum;
 *   2. one key per member: its position at the reference time, in its primary-box image, on the Morton
 *      curve, with members outside the key extent in a class of their own after the rest;
 *   3. members and keys sorted together (only the 16-byte key and the member index move);
 *   4. one team per tile folds its members, recomputing each from the particle data, into the rows, the
 *      membership pool and the tile bounds;
 *   5. the BVH: its shape depends only on the number of tiles (midpoint split of the tile range), and its
 *      bounds are the union of its children, level by level from the leaves.
 * Two positions per member, for two jobs.  The ROW is where the drift puts it, unwrapped -- the position
 * the pair test reads, so an exact frame's list is exact.  The tile and BVH boxes hold its primary-box
 * IMAGE, so a tile stays compact however many of its members have crossed a box face since the last
 * wrapping; the walk tests boxes and rows through the canonical wrap either way.  Members outside the
 * key extent start at a fresh tile, so they never widen the tile of a member inside it.
 * ====================================================================================================== */

/* Where member j is at the reference time ti_ref, unwrapped: the drift's position (particle_motion_envelope)
 * and how far from it the member can be.  A member the envelope will not predict because a reflecting or
 * outflow wall may turn it round is bounded instead by its speed from where it stands.  Returns 1 when its
 * clock cannot be advanced to ti_ref or its position is not finite: no search can bound it. */
KOKKOS_INLINE_FUNCTION
int sidx_member_position(int j, const struct particle_data *P, const struct gas_cell_data *cells, integertime ti_ref,
                         const struct DriftKickTableView &tables, double center[3], double *hw, int *current)
{
    const integertime ti_j = P[j].Ti_current;
    if(ti_j < 0 || ti_j > ti_ref) {return 1;}
    const int motion = particle_motion_envelope(j, P, cells, ti_ref, &tables, center, hw);
    if(motion == PARTICLE_MOTION_UNBOUNDED) {
        const double dl = motion_bound_widening(particle_motion_speed_bound(j, P, cells), ti_j, ti_ref, &tables);
        if(!motion_bound_widening_is_valid(dl)) {return 1;}
        for(int k = 0; k < 3; k++) {center[k] = (double)P[j].Pos[k];}
        *hw = 0.5 * dl + motion_envelope_rounding_floor(center, 0.5 * dl);
    }
    for(int k = 0; k < 3; k++) {if(!(center[k] - center[k] == 0.0)) {return 1;}}   /* NaN or Inf, fast-math safe */
    *current = (motion == PARTICLE_MOTION_CURRENT);
    return 0;
}

/* The primary-box image of a member's unwrapped position, and the half-width its box needs there: its own,
 * plus the rounding of the fold, at the largest scale the fold worked at -- the unwrapped and the folded
 * coordinates, the box lengths and the shearing offset -- never at the folded result alone, which can be
 * tiny where the fold rounded at the box length. */
KOKKOS_INLINE_FUNCTION
void sidx_member_image(const double center[3], double hw, double image[3], double *box_hw, int *folds_up, int *folds_down)
{
    Vec3<MyDouble> img = {{center[0], center[1], center[2]}};
    const struct box_wrap_x_folds folds = box_wrap_position_to_primary_image(img);
    *folds_up = folds.up_from_below; *folds_down = folds.down_from_above;
    int moved = 0;
    for(int k = 0; k < 3; k++) {image[k] = img[k]; if(image[k] != center[k]) {moved = 1;}}
    *box_hw = hw;
    if(moved) {
        double scale = hw;
        for(int k = 0; k < 3; k++) {if(fabs(center[k]) > scale) {scale = fabs(center[k]);}}
#if defined(BOX_PERIODIC)
        if(boxSize_X > scale) {scale = boxSize_X;}
        if(boxSize_Y > scale) {scale = boxSize_Y;}
        if(boxSize_Z > scale) {scale = boxSize_Z;}
#endif
#if defined(BOX_SHEARING) && (BOX_SHEARING > 1)
        if(fabs(Shearing_Box_Pos_Offset) > scale) {scale = fabs(Shearing_Box_Pos_Offset);}
#endif
        *box_hw += motion_envelope_rounding_floor(image, scale);
    }
}

/* A member's velocity range must hold its motion in both frames the index reads it in: unwrapped, where the
 * leaf moves its row, and in its primary-box image, where its tile's box moves.  The two differ only in a
 * shearing box with a position offset (BOX_SHEARING > 1): there the image of a member folded across an x face
 * moves, along the shearing coordinate, at its velocity shifted by the shearing velocity offset once per fold,
 * up folds first -- the shift the box wrapping gives the velocity itself (do_box_wrapping).  So the range is
 * widened to cover the shifted velocity as well. */
KOKKOS_INLINE_FUNCTION
void sidx_image_velocity_union(double u_lo[3], double u_hi[3], int folds_up, int folds_down)
{
#if defined(BOX_SHEARING) && (BOX_SHEARING > 1)
    const int k = BOX_SHEARING_PHI_COORDINATE;
    double lo = u_lo[k], hi = u_hi[k];
    for(int f = 0; f < folds_up; f++) {lo -= Shearing_Box_Vel_Offset; hi -= Shearing_Box_Vel_Offset;}
    for(int f = 0; f < folds_down; f++) {lo += Shearing_Box_Vel_Offset; hi += Shearing_Box_Vel_Offset;}
    if(lo < u_lo[k]) {u_lo[k] = lo;}
    if(hi > u_hi[k]) {u_hi[k] = hi;}
#else
    (void)u_lo; (void)u_hi; (void)folds_up; (void)folds_down;
#endif
}

/* What the index holds about one member at its reference time ti_ref. */
struct SidxMember {
    double center[3];       /* the row: unwrapped, where the drift puts it at ti_ref */
    double hw;              /* how far from there it can be */
    double image[3];        /* its primary-box image, which its tile's box holds */
    double box_hw;          /* the half-width its box needs at the image */
    double u_lo[3], u_hi[3];/* the velocity range it can advance at, in both frames (sidx_image_velocity_union) */
    double rho;             /* its residual speed */
    double r, r_drifted;    /* its reach at its own clock, and the most it can be once drifted */
    int type;
    int current;            /* already at ti_ref */
    int folds_up, folds_down;
};

/* Member j's reach at its own clock, and the most it can be once drifted (never below the reach). */
KOKKOS_INLINE_FUNCTION
void sidx_member_reaches(int j, struct particle_data *P, mode_b_radius_policy_t policy, double growth, double kernel_floor,
                         double *r, double *r_drifted)
{
    *r = nlr_particle_symmetric_radius(P[j], policy);
    *r_drifted = nlr_particle_symmetric_radius_after_drift_P(j, P, growth, kernel_floor, policy);
    if(*r_drifted < *r) {*r_drifted = *r;}
}

/* What the index holds about a member that is read only at its reference time: an imported particle, which
 * is at that time when it arrives and whose segment never outlives it.  Its position (and the half-width the
 * envelope gave it, zero for a particle already at that time), its primary-box image with the rounding of
 * the fold, its reaches and its type -- and no motion: a search at the reference time moves nothing. */
KOKKOS_INLINE_FUNCTION
void sidx_describe_exact_member(const double center[3], double hw, int current, double r, double r_drifted, int type,
                                struct SidxMember &m)
{
    for(int k = 0; k < 3; k++) {m.center[k] = center[k]; m.u_lo[k] = 0.0; m.u_hi[k] = 0.0;}
    m.hw = hw;
    m.rho = 0.0;
    sidx_member_image(m.center, m.hw, m.image, &m.box_hw, &m.folds_up, &m.folds_down);
    m.r = r;
    m.r_drifted = (r_drifted < r) ? r : r_drifted;
    m.type = type;
    m.current = current;
}

/* The one rule for what the index holds about member j; exact: it is read only at the reference time
 * (sidx_describe_exact_member).  Returns 1 when no search can bound it. */
KOKKOS_INLINE_FUNCTION
int sidx_describe_member(int j, struct particle_data *P, const struct gas_cell_data *cells,
                         mode_b_radius_policy_t policy, integertime ti_ref,
                         const struct DriftKickTableView &tables, double growth, double kernel_floor, int exact,
                         struct SidxMember &m)
{
    double center[3], hw = 0.0, r, r_drifted;
    int current = 0;
    if(sidx_member_position(j, P, cells, ti_ref, tables, center, &hw, &current)) {return 1;}
    /* A member whose motion cannot be bounded is refused whether or not the index reads its motion. */
    if(sfc_member_motion_range(j, P, cells, m.u_lo, m.u_hi, &m.rho)) {return 1;}
    sidx_member_reaches(j, P, policy, growth, kernel_floor, &r, &r_drifted);
    if(exact) {sidx_describe_exact_member(center, hw, current, r, r_drifted, (int)P[j].Type, m); return 0;}
    for(int k = 0; k < 3; k++) {m.center[k] = center[k];}
    m.hw = hw; m.current = current;
    sidx_member_image(m.center, m.hw, m.image, &m.box_hw, &m.folds_up, &m.folds_down);
    sidx_image_velocity_union(m.u_lo, m.u_hi, m.folds_up, m.folds_down);
    m.r = r; m.r_drifted = r_drifted;
    m.type = (int)P[j].Type;
    return 0;
}

/* Where an index's members come from: the particles [base, base + count) of P[], read where they live.  A
 * member is named by its ordinal o in that range -- the slot map is indexed by ordinal -- and by its global
 * particle index base + o everywhere else (the pool, the neighbour lists).  Particles below owned_end are the
 * rank's own.  exact: the members are read only at the reference time (the imported particles).  as_stored:
 * an array of the caller's own (group finding), searched where its particles stand, as the caller tests them:
 * no clock, no motion and no cell data are read (cells is then NULL). */
struct SidxParticleSource {
    struct particle_data *P;
    const struct gas_cell_data *cells;
    int base, count, owned_end, type_bitmask, exact, as_stored;
    KOKKOS_INLINE_FUNCTION int global(int o) const {return base + o;}
    KOKKOS_INLINE_FUNCTION int is_member(int o) const {return sfc_pool_member(&P[base + o], type_bitmask);}
    KOKKOS_INLINE_FUNCTION int is_owned(int o) const {return base + o < owned_end;}
    KOKKOS_INLINE_FUNCTION int position(int o, integertime ti_ref, const struct DriftKickTableView &tables,
                                        double center[3], double *hw, int *current) const
    {
        if(!as_stored) {return sidx_member_position(base + o, P, cells, ti_ref, tables, center, hw, current);}
        for(int k = 0; k < 3; k++) {center[k] = (double)P[base + o].Pos[k];}
        for(int k = 0; k < 3; k++) {if(!(center[k] - center[k] == 0.0)) {return 1;}}   /* NaN or Inf, fast-math safe */
        *hw = 0.0; *current = 1;
        return 0;
    }
    KOKKOS_INLINE_FUNCTION int describe(int o, mode_b_radius_policy_t policy, integertime ti_ref,
                                        const struct DriftKickTableView &tables, double growth, double kernel_floor,
                                        struct SidxMember &m) const
    {
        if(!as_stored) {return sidx_describe_member(base + o, P, cells, policy, ti_ref, tables, growth, kernel_floor, exact, m);}
        double center[3], hw, r, r_drifted;
        int current;
        if(position(o, ti_ref, tables, center, &hw, &current)) {return 1;}
        sidx_member_reaches(base + o, P, policy, growth, kernel_floor, &r, &r_drifted);
        sidx_describe_exact_member(center, hw, current, r, r_drifted, (int)P[base + o].Type, m);
        return 0;
    }
};

/* The most tiles num_members members can fill: the members inside the key extent fill tiles from the first,
 * and those outside start a fresh one. */
static int sidx_tiles_bound(int num_members)
{
    return num_members / TILE_TARGET_SIZE + (num_members % TILE_TARGET_SIZE != 0) + 1;
}

/* A BVH over at most INT_MAX tiles has at most this many levels (sidx_bvh_levels). */
static constexpr int SIDX_BVH_MAX_LEVELS = 32;

/* The levels of the BVH over ntiles tiles (sidx_bvh_shape: a midpoint split, so ceil(log2(ntiles)) + 1). */
static int sidx_bvh_levels(int ntiles)
{
    int levels = 1;
    while(((long long)1 << (levels - 1)) < (long long)ntiles) {levels++;}
    return levels;
}

/* The compact records of count imported particles (SidxRecordSource), at least one: rows, types, states. */
static void sidx_record_bytes(int count, size_t *rows, size_t *types, size_t *states)
{
    const size_t n = (size_t)(count > 0 ? count : 1);
    *rows = n * SIDX_ROW_WIDTH * sizeof(double); *types = n * sizeof(signed char); *states = n * sizeof(signed char);
}

/* Every allocation one index build makes, in bytes: what the segment keeps (on the device), the build's
 * working space, and the compact records of a build that reads the imported particles away from the particle
 * arrays.  The builder takes each size from here, so what is projected is what is taken.  Sized for ntiles
 * tiles: sidx_tiles_bound(num_members) before the members are sorted into tiles, the exact count after. */
struct SidxBuildMemoryPlan {
    int fits;   /* 0: the counts exceed what one segment can index, and no size below is set */
    int ntiles, nnodes, nslots, nlevels;
    /* kept by the segment: what a walk reads, then what keeps a maintained segment's bounds true */
    size_t tiles, bvh, pool, rows, level_nodes, slot_of, shear_folds, level_offsets, looseness;
    /* the build's working space; bvh_shape is on the host on either route (sidx_bvh_shape) */
    size_t members, keys, leaf_of_tile, bvh_shape;
    /* one record per imported particle: its row, its type, its state */
    size_t record_rows, record_types, record_states;
};

static struct SidxBuildMemoryPlan sidx_build_memory_plan(int num_source, int num_members, int ntiles,
                                                         int maintained, int presorted)
{
    struct SidxBuildMemoryPlan m = {};
    const size_t n_source = (size_t)(num_source > 0 ? num_source : 1);
    const size_t n_mem = (size_t)(num_members > 0 ? num_members : 1);
    /* Node and slot counts are ints throughout the index; every size below is such a count, or the source
     * count, times a structure size, so none overflows once these fit. */
    if(ntiles < 1 || 2LL * ntiles - 1 > INT_MAX || (long long)ntiles * TILE_TARGET_SIZE > INT_MAX) {return m;}
    m.fits = 1;
    m.ntiles = ntiles; m.nnodes = 2 * ntiles - 1; m.nslots = ntiles * TILE_TARGET_SIZE; m.nlevels = sidx_bvh_levels(ntiles);
    m.tiles = (size_t)m.ntiles * sizeof(sfc_tile_t);
    m.bvh = (size_t)m.nnodes * sizeof(tile_bvh_node_t);
    m.pool = (size_t)m.nslots * sizeof(int);
    m.rows = (size_t)m.nslots * SIDX_ROW_WIDTH * sizeof(double);
    m.level_nodes = (size_t)m.nnodes * sizeof(int);
    if(maintained) {
        m.slot_of = n_source * sizeof(int);
#if defined(BOX_SHEARING) && (BOX_SHEARING > 1)
        m.shear_folds = (size_t)m.nslots * 2 * sizeof(int);
#endif
        m.level_offsets = (size_t)(m.nlevels + 1) * sizeof(int);
        m.looseness = sizeof(double);
    }
    m.members = n_mem * sizeof(int);
    m.keys = presorted ? 0 : n_mem * sizeof(Morton128);
    m.leaf_of_tile = (size_t)m.ntiles * sizeof(int);
    m.bvh_shape = (size_t)m.nnodes * sizeof(tile_bvh_node_t) + ((size_t)m.ntiles + 2 * (size_t)m.nnodes + (size_t)m.nlevels) * sizeof(int);
    sidx_record_bytes(num_source, &m.record_rows, &m.record_types, &m.record_states);
    return m;
}

/* The imported particles [base, base + count) as compact records, for a build that runs where the particle
 * arrays are not.  Per particle a row (position at the reference time, reach, drifted reach), its type (-1: not
 * a member under the index's mask) and its state, all packed on the host by the particle source's own rule
 * (sidx_describe_member, exact): so the build refuses a member exactly when it would refuse the particle, and
 * reports a member not at the reference time as the particle build does.  Exact members only. */
enum { SIDX_RECORD_CURRENT = 0, SIDX_RECORD_NOT_CURRENT = 1, SIDX_RECORD_REFUSED = 2 };
struct SidxRecordSource {
    const double *row;
    const signed char *type;
    const signed char *state;
    int base, count;
    KOKKOS_INLINE_FUNCTION int global(int o) const {return base + o;}
    KOKKOS_INLINE_FUNCTION int is_member(int o) const {return type[o] >= 0;}
    KOKKOS_INLINE_FUNCTION int is_owned(int) const {return 0;}
    KOKKOS_INLINE_FUNCTION int position(int o, integertime, const struct DriftKickTableView &,
                                        double center[3], double *hw, int *current) const
    {
        if(state[o] == SIDX_RECORD_REFUSED) {return 1;}
        for(int k = 0; k < 3; k++) {center[k] = row[(size_t)o * SIDX_ROW_WIDTH + k];}
        *hw = 0.0; *current = (state[o] == SIDX_RECORD_CURRENT);
        return 0;
    }
    KOKKOS_INLINE_FUNCTION int describe(int o, mode_b_radius_policy_t, integertime ti_ref,
                                        const struct DriftKickTableView &tables, double, double,
                                        struct SidxMember &m) const
    {
        double center[3], hw; int current;
        if(position(o, ti_ref, tables, center, &hw, &current)) {return 1;}
        const double *x = &row[(size_t)o * SIDX_ROW_WIDTH];
        sidx_describe_exact_member(center, hw, current, x[3], x[4], (int)type[o], m);
        return 0;
    }
};

/* The sort's own working space, per member sorted: an allowance for projecting a build's peak, and the size
 * reported, as an estimate, when the sort is refused its memory.  The sort allocates it internally; it is
 * measured only on the OpenMP backend (20 bytes), and device backends are allowed 64.  A device sort refused
 * its memory as an allocation failure is retried on the host; any other failure of the sort stops the run. */
static constexpr size_t SIDX_SORT_BYTES_PER_MEMBER = 64;

/* What a build reports besides the index itself. */
struct SidxBuildReport {
    int refused;          /* a member no search can bound: the index is left unbuilt */
    int all_current;      /* every member was at ti_ref: the rows are positions, not predictions */
    int n_outside;        /* members outside the key extent */
    int n_outside_owned;  /* of those, the rank's own particles */
    size_t bytes_failed;  /* the request that could not be had, when one could not */
    int failed_memory;    /* where that request was made (SidxMemory) */
    int failed_estimated; /* bytes_failed is an estimate (the sort sizes its own request) */
    int failed_kept;      /* that request was for the arrays the segment keeps, which every route places on the device */
    char failure[160];    /* what failed, when it was not a request of known size */
};

/* How a build ended.  An allocation refused is a request of the build's own that an allocator positively
 * declined: the arena's preflight, or an allocator that returns null.  That is not proof the memory was
 * exhausted (the device allocator returns null for any error it meets), only that the request was not had.
 * Anything else that goes wrong is a failure. */
enum SidxBuildStatus {SIDX_BUILT = 0, SIDX_REFUSED_MEMBER = 1, SIDX_ALLOCATION_REFUSED = 2, SIDX_FAILED = 3};

/* Where a build's request is made. */
enum SidxMemory {SIDX_MEM_DEVICE = 0, SIDX_MEM_ARENA = 1, SIDX_MEM_HOST = 2, SIDX_MEM_SHARED = 3};
static const char *sidx_memory_name(int memory)
{
    return memory == SIDX_MEM_ARENA ? "the memory arena" : memory == SIDX_MEM_HOST ? "host memory"
         : memory == SIDX_MEM_SHARED ? "shared memory" : "device memory";
}

/* Thrown by the build when a request of its own is refused; the build then returns SIDX_ALLOCATION_REFUSED. */
struct SidxAllocationRefused {
    size_t bytes; int memory; int estimated = 0;
    /* constructed, not brace-initialised: nvcc's front end fails an internal assertion on a two-member aggregate
     * thrown here */
    SidxAllocationRefused(size_t b, int mem, int est = 0) : bytes(b), memory(mem), estimated(est) {}
};

/* The build's working space, released when the build returns, on every path.  On the host it comes from
 * the memory arena (so the memory ledger and the arena sizing see it, as they saw the host build this
 * replaces) and is released in reverse; on the device, from the device allocator. */
template <bool kStageOnHost>
struct SidxScratch {
    static constexpr int CAPACITY = 16;   /* more than the build ever holds at once */
    void *held[CAPACITY];
    int n = 0;
    void *take(size_t bytes, const char *label) {
        if(n >= CAPACITY) {throw std::runtime_error("index build working space: more blocks than it holds");}
        if(bytes == 0) {bytes = 1;}
        void *p;
        /* Every request asks the arena first, so a build that does not fit stops cleanly instead of failing
         * inside the allocator; what it already holds is given back on the way out. */
        if(kStageOnHost && !gizmo_alloc_fits_this_rank(gizmo_mymalloc_rounded_size(bytes), 1)) {throw SidxAllocationRefused(bytes, SIDX_MEM_ARENA);}
        if(kStageOnHost) {p = mymalloc(label, bytes);}
        else if(!(p = gizmo_gpu_alloc_device(bytes, label))) {throw SidxAllocationRefused(bytes, SIDX_MEM_DEVICE);}
        held[n++] = p;
        return p;
    }
    int mark() const {return n;}
    void release_to(int m) {
        if(!kStageOnHost && n > m) {Kokkos::fence();}   /* no kernel may still read what is given back (sidx_segment_free) */
        while(n > m) {
            void *p = held[--n];
            if(kStageOnHost) {myfree(p);} else {gizmo_gpu_free_device(p);}
        }
    }
    ~SidxScratch() {release_to(0);}
};

/* The records of SidxRecordSource, on the device: pack() reads P[] on the host, staging the records in the
 * memory arena, and copies them once; the device memory is given back by release() or when the object goes.
 * pack returns 0; 1 when a request could not be had (the report says which). */
struct SidxGhostRecords {
    double *d_row = NULL;
    signed char *d_type = NULL, *d_state = NULL;
    int base = 0, count = 0;
    SidxGhostRecords() = default;
    SidxGhostRecords(const SidxGhostRecords &) = delete;
    SidxGhostRecords &operator=(const SidxGhostRecords &) = delete;
    ~SidxGhostRecords() {release();}
    int pack(const struct SidxParticleSource &src, mode_b_radius_policy_t policy, integertime ti_ref,
             const struct DriftKickTableView &tables, struct SidxBuildReport *report)
    {
        release();
        base = src.base; count = src.count;
        const size_t n = (size_t)(count > 0 ? count : 1);   /* one record per particle, at least one */
        size_t row_bytes, type_bytes, state_bytes;
        sidx_record_bytes(count, &row_bytes, &type_bytes, &state_bytes);
        try {
            SidxScratch<true> stage;   /* given back to the arena, in reverse, on every way out */
            double *h_row = (double *) stage.take(row_bytes, "ngl_sidx_ghost_stage_rows");
            signed char *h_type = (signed char *) stage.take(type_bytes, "ngl_sidx_ghost_stage_types");
            signed char *h_state = (signed char *) stage.take(state_bytes, "ngl_sidx_ghost_stage_states");
            const double growth = kernel_radius_drift_max_growth_factor(), kernel_floor = All.MinKernelRadius;
#pragma omp parallel for
            for(size_t o = 0; o < n; o++) {
                double *x = &h_row[o * SIDX_ROW_WIDTH];
                for(int k = 0; k < SIDX_ROW_WIDTH; k++) {x[k] = 0.0;}
                h_type[o] = (signed char)-1; h_state[o] = (signed char)SIDX_RECORD_REFUSED;
                const int j = src.base + (int)o;
                if((int)o >= count || !sfc_pool_member(&src.P[j], src.type_bitmask)) {continue;}
                h_type[o] = (signed char)src.P[j].Type;
                struct SidxMember m;
                if(sidx_describe_member(j, src.P, src.cells, policy, ti_ref, tables, growth, kernel_floor, 1, m)) {continue;}
                x[0] = m.center[0]; x[1] = m.center[1]; x[2] = m.center[2]; x[3] = m.r; x[4] = m.r_drifted;
                h_state[o] = (signed char)(m.current ? SIDX_RECORD_CURRENT : SIDX_RECORD_NOT_CURRENT);
            }
            using UV = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
            if(!(d_row = (double *) gizmo_gpu_alloc_device(row_bytes, "ngl_sidx_ghost_record_rows"))) {throw SidxAllocationRefused(row_bytes, SIDX_MEM_DEVICE);}
            if(!(d_type = (signed char *) gizmo_gpu_alloc_device(type_bytes, "ngl_sidx_ghost_record_types"))) {throw SidxAllocationRefused(type_bytes, SIDX_MEM_DEVICE);}
            if(!(d_state = (signed char *) gizmo_gpu_alloc_device(state_bytes, "ngl_sidx_ghost_record_states"))) {throw SidxAllocationRefused(state_bytes, SIDX_MEM_DEVICE);}
            const Kokkos::DefaultExecutionSpace cp_ex;
            try {
                Kokkos::deep_copy(cp_ex, Kokkos::View<double*, GIZMO_KOKKOS_DEVICE_SPACE, UV>(d_row, n * SIDX_ROW_WIDTH),
                                  Kokkos::View<const double*, Kokkos::HostSpace, UV>(h_row, n * SIDX_ROW_WIDTH));
                Kokkos::deep_copy(cp_ex, Kokkos::View<signed char*, GIZMO_KOKKOS_DEVICE_SPACE, UV>(d_type, n),
                                  Kokkos::View<const signed char*, Kokkos::HostSpace, UV>(h_type, n));
                Kokkos::deep_copy(cp_ex, Kokkos::View<signed char*, GIZMO_KOKKOS_DEVICE_SPACE, UV>(d_state, n),
                                  Kokkos::View<const signed char*, Kokkos::HostSpace, UV>(h_state, n));
                cp_ex.fence("sidx_ghost_records_pack");
            } catch(...) {
                try { cp_ex.fence("sidx_ghost_records_pack_err"); }
                catch(...) {
                    gizmo_fatal_hard_exit_reviewed(90009003,
                        "SidxGhostRecords::pack: recovery fence failed while staging buffers live",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                throw;
            }
        } catch(const SidxAllocationRefused &e) {
            report->bytes_failed = e.bytes; report->failed_memory = e.memory; report->failed_estimated = e.estimated;
            release();
            return 1;
        }
        return 0;
    }
    struct SidxRecordSource source() const {return {d_row, d_type, d_state, base, count};}
    void release()
    {
        base = 0; count = 0;   /* nothing to read, whether or not anything was allocated */
        if(!d_row && !d_type && !d_state) {return;}
        Kokkos::fence("sidx_ghost_records_release");   /* no kernel may still read them */
        if(d_row) {gizmo_gpu_free_device_unfenced(d_row); d_row = NULL;}
        if(d_type) {gizmo_gpu_free_device_unfenced(d_type); d_type = NULL;}
        if(d_state) {gizmo_gpu_free_device_unfenced(d_state); d_state = NULL;}
    }
};

/* Widen a box (a tile or a node) to cover `s`, its position bounds as well as what sidx_widen_plain covers,
 * by a single writer. */
template <class Box, class Src>
KOKKOS_INLINE_FUNCTION
void sidx_union_plain(Box *b, const Src &s)
{
    for(int k = 0; k < 3; k++) {
        if(s.lo[k] < b->lo[k]) {b->lo[k] = s.lo[k];}
        if(s.hi[k] > b->hi[k]) {b->hi[k] = s.hi[k];}
    }
    sidx_widen_plain(b, s);
}

/* A tile or node that covers nothing: bounds inverted, so a union is neutral and a gap test always fails. */
template <class Box>
KOKKOS_INLINE_FUNCTION
void sidx_box_empty(Box *b)
{
    for(int k = 0; k < 3; k++) {
        b->lo[k] = MAX_REAL_NUMBER; b->hi[k] = -MAX_REAL_NUMBER;
        b->u_min[k] = MAX_REAL_NUMBER; b->u_max[k] = -MAX_REAL_NUMBER;
    }
    b->rho = 0; b->hmax = 0;
    for(int t = 0; t < TILE_NUM_PTYPES; t++) {b->hmax_by_type[t] = 0;}
}

/* A tile's bounds as its members' team builds them: each member contributes its own, the team joins them,
 * and one lane writes the result into the tile.  Also counts what the build reports about the members. */
struct SidxTileSummary {
    double lo[3], hi[3], u_min[3], u_max[3], rho, hmax, hmax_by_type[TILE_NUM_PTYPES], hw;
    int refused;       /* members no search can bound */
    int not_current;   /* members not at the reference time */
};

/* The join of tile summaries, as a Kokkos reducer: the union of the bounds, the sum of the counts. */
struct SidxTileJoin {
    using reducer = SidxTileJoin;
    using value_type = SidxTileSummary;
    using result_view_type = Kokkos::View<value_type, Kokkos::AnonymousSpace, Kokkos::MemoryUnmanaged>;
    /* The lanes exchange the summary by shuffles of int-sized pieces (sizeof / sizeof(int), truncating), so a
     * summary that is not a whole number of them would lose its tail on the device only (NlrAccumReducer). */
    static_assert(sizeof(value_type) % sizeof(int) == 0, "SidxTileSummary must be a whole number of int-sized pieces");
    value_type &value;
    KOKKOS_INLINE_FUNCTION SidxTileJoin(value_type &v) : value(v) {}
    KOKKOS_INLINE_FUNCTION void join(value_type &dst, const value_type &src) const
    {
        sidx_union_plain(&dst, src);
        if(src.hw > dst.hw) {dst.hw = src.hw;}
        dst.refused += src.refused;
        dst.not_current += src.not_current;
    }
    KOKKOS_INLINE_FUNCTION void init(value_type &v) const {sidx_box_empty(&v); v.hw = 0; v.refused = 0; v.not_current = 0;}
    KOKKOS_INLINE_FUNCTION value_type &reference() const {return value;}
    KOKKOS_INLINE_FUNCTION result_view_type view() const {return result_view_type(&value);}
    KOKKOS_INLINE_FUNCTION bool references_scalar() const {return true;}
};

/* Add one member's bounds to a tile summary: its box at its primary-box image, its velocity range and residual
 * speed, its drifted reach (overall and for its type) and its half-width. */
KOKKOS_INLINE_FUNCTION
void sidx_summary_add_member(struct SidxTileSummary &b, const struct SidxMember &m)
{
    for(int d = 0; d < 3; d++) {
        if(m.image[d] - m.box_hw < b.lo[d]) {b.lo[d] = m.image[d] - m.box_hw;}
        if(m.image[d] + m.box_hw > b.hi[d]) {b.hi[d] = m.image[d] + m.box_hw;}
        if(m.u_lo[d] < b.u_min[d]) {b.u_min[d] = m.u_lo[d];}
        if(m.u_hi[d] > b.u_max[d]) {b.u_max[d] = m.u_hi[d];}
    }
    if(m.rho > b.rho) {b.rho = m.rho;}
    if(m.r_drifted > b.hmax) {b.hmax = m.r_drifted;}
    if(m.type >= 0 && m.type < TILE_NUM_PTYPES && m.r_drifted > b.hmax_by_type[m.type]) {b.hmax_by_type[m.type] = m.r_drifted;}
    if(m.hw > b.hw) {b.hw = m.hw;}
}

/* What a build counts about its members, summed over the members of a pass. */
struct SidxBuildTally {
    int refused, not_current, outside, outside_owned;
    KOKKOS_INLINE_FUNCTION SidxBuildTally() : refused(0), not_current(0), outside(0), outside_owned(0) {}
    KOKKOS_INLINE_FUNCTION SidxBuildTally &operator+=(const SidxBuildTally &o)
    {refused += o.refused; not_current += o.not_current; outside += o.outside; outside_owned += o.outside_owned; return *this;}
};
namespace Kokkos {
template <> struct reduction_identity<SidxBuildTally> {
    KOKKOS_FORCEINLINE_FUNCTION static SidxBuildTally sum() {return SidxBuildTally();}
};
}

/* The class bit: members outside the key extent sort after every member inside it. */
static constexpr uint64_t SIDX_KEY_OUTSIDE = (uint64_t)1 << 63;

/* The extent keys are measured against: a cube from `corner` with side `len`. */
struct SidxKeyFrame {
    double corner[3];
    double len;
};

/* A member's key, from its primary-box image.  In a periodic box every image lies inside the box, so no
 * member is outside; otherwise outside means outside the extent the domain was built on, by the same
 * test the drift and the decomposition use (position_outside_domain_extent). */
KOKKOS_INLINE_FUNCTION
Morton128 sidx_member_key(const double image[3], const struct SidxKeyFrame &frame)
{
#if defined(BOX_PERIODIC)
    const int outside = 0;
#else
    const int outside = position_outside_domain_extent(image[0], image[1], image[2],
                                                       frame.corner[0], frame.corner[1], frame.corner[2], frame.len);
#endif
    uint64_t q[3];
    domain_key_integer_coordinates(image[0], image[1], image[2], frame.corner[0], frame.corner[1], frame.corner[2], frame.len, BITS_PER_DIMENSION, q);
    Morton128 key = gpu_morton_encode128(q[0], q[1], q[2]);
    if(outside) {key.hi |= SIDX_KEY_OUTSIDE;}
    return key;
}

/* The shape of the BVH over ntiles tiles: a midpoint split of the tile range, nodes numbered children
 * first so the root is last.  Depends only on ntiles, so it is set out on the host: the nodes with their
 * links and empty bounds, which tile each leaf holds, and the nodes level by level.  Its arrays live in one
 * block (SidxBuildMemoryPlan::bvh_shape) laid out by sidx_bvh_shape; its level offsets are held here, since
 * the build reads them after the block is given back. */
struct SidxBvhShape {
    tile_bvh_node_t *nodes;
    int *leaf_of_tile, *level_nodes, *height, *cursor;
    int level_offsets[SIDX_BVH_MAX_LEVELS + 1];
    int nnodes, nlevels;
};

static int sidx_bvh_shape_recursive(SidxBvhShape &s, int t0, int t1)
{
    if(t1 - t0 == 1) {
        const int nd = s.nnodes++;
        sidx_box_empty(&s.nodes[nd]);
        s.nodes[nd].left = -(t0 + 1); s.nodes[nd].right = -(t0 + 1); s.nodes[nd].parent = -1; s.height[nd] = 0;
        s.leaf_of_tile[t0] = nd;
        return nd;
    }
    const int mid = (t0 + t1) / 2;
    const int l = sidx_bvh_shape_recursive(s, t0, mid);
    const int r = sidx_bvh_shape_recursive(s, mid, t1);
    const int nd = s.nnodes++;
    sidx_box_empty(&s.nodes[nd]);
    s.nodes[nd].left = l; s.nodes[nd].right = r; s.nodes[nd].parent = -1;
    s.nodes[l].parent = nd; s.nodes[r].parent = nd;
    s.height[nd] = 1 + std::max(s.height[l], s.height[r]);
    return nd;
}

/* Set out the shape for plan.ntiles tiles in block, of plan.bvh_shape bytes. */
static_assert(sizeof(tile_bvh_node_t) % alignof(int) == 0, "the shape's int arrays follow its nodes in one block");
static void sidx_bvh_shape(SidxBvhShape &s, const struct SidxBuildMemoryPlan &plan, void *block)
{
    const int ntiles = plan.ntiles, nnodes = plan.nnodes;
    s.nodes = (tile_bvh_node_t *)block;
    s.leaf_of_tile = (int *)(s.nodes + nnodes);
    s.level_nodes = s.leaf_of_tile + ntiles;
    s.height = s.level_nodes + nnodes;
    s.cursor = s.height + nnodes;
    s.nnodes = 0;
    sidx_bvh_shape_recursive(s, 0, ntiles);
    s.nlevels = 0;
    for(int nd = 0; nd < s.nnodes; nd++) {if(s.height[nd] + 1 > s.nlevels) {s.nlevels = s.height[nd] + 1;}}
    if(s.nnodes != nnodes || s.nlevels != plan.nlevels) {throw std::runtime_error("index build: BVH shape differs from its memory plan");}
    for(int L = 0; L <= s.nlevels; L++) {s.level_offsets[L] = 0;}
    for(int nd = 0; nd < s.nnodes; nd++) {s.level_offsets[s.height[nd] + 1]++;}
    for(int L = 0; L < s.nlevels; L++) {s.level_offsets[L + 1] += s.level_offsets[L];}
    for(int L = 0; L < s.nlevels; L++) {s.cursor[L] = s.level_offsets[L];}
    for(int nd = 0; nd < s.nnodes; nd++) {s.level_nodes[s.cursor[s.height[nd]]++] = nd;}
}

/* Device memory the segment a build keeps takes, on either route (sidx_alloc_kept allocates exactly this). */
static size_t sidx_kept_device_bytes(const struct SidxBuildMemoryPlan &m, int maintained)
{
    return m.tiles + m.bvh + m.pool + m.rows + (maintained ? m.slot_of + m.level_nodes + m.shear_folds : 0);
}

/* Allocate the arrays the segment keeps, on the device: what every segment needs to be walked, and, for a
 * maintained segment, what keeps its bounds true while it is kept.  Returns 0; 1 when one could not be had
 * (the segment is then released and the report names the request). */
static int sidx_alloc_kept(gpu_index_segment_t *seg, int maintained, const struct SidxBuildMemoryPlan &m,
                           struct SidxBuildReport *report)
{
    struct {void **dst; size_t bytes; const char *label; int maintenance;} kept[] = {
        {(void **)&seg->d_tiles, m.tiles, "ngl_sidx_dev_tiles", 0},
        {(void **)&seg->d_bvh, m.bvh, "ngl_sidx_dev_bvh", 0},
        {(void **)&seg->d_pool, m.pool, "ngl_sidx_dev_pool", 0},
        {(void **)&seg->d_compact_xyzh, m.rows, "ngl_sidx_dev_rows", 0},
        {(void **)&seg->d_slot_of, m.slot_of, "ngl_sidx_dev_slot_of", 1},
        {(void **)&seg->d_level_nodes, m.level_nodes, "ngl_sidx_dev_level_nodes", 1}};
    size_t device_bytes = 0;
    for(auto &k : kept) {
        if(k.maintenance && !maintained) {continue;}
        *k.dst = gizmo_gpu_alloc_device(k.bytes, k.label);
        if(!*k.dst) {report->bytes_failed = k.bytes; report->failed_memory = SIDX_MEM_DEVICE; report->failed_kept = 1; sidx_segment_free(seg); return 1;}
        device_bytes += k.bytes;
    }
    if(maintained && m.shear_folds > 0) {
        seg->d_shear_folds = (int *) gizmo_gpu_alloc_device(m.shear_folds, "ngl_sidx_dev_shear_folds");
        if(!seg->d_shear_folds) {report->bytes_failed = m.shear_folds; report->failed_memory = SIDX_MEM_DEVICE; report->failed_kept = 1; sidx_segment_free(seg); return 1;}
        device_bytes += m.shear_folds;
    }
    /* what the route selector projects for the kept segment is what is allocated here */
    if(device_bytes != sidx_kept_device_bytes(m, maintained)) {throw std::logic_error("index build: kept segment differs from its projection");}
    if(!maintained) {return 0;}
    seg->h_level_offsets = (int *) gizmo_gpu_alloc_host(m.level_offsets, "ngl_sidx_host_level_offsets");
    if(!seg->h_level_offsets) {report->bytes_failed = m.level_offsets; report->failed_memory = SIDX_MEM_HOST; report->failed_kept = 1; sidx_segment_free(seg); return 1;}
    seg->looseness = (double *) gizmo_gpu_alloc_shared(m.looseness, "ngl_sidx_looseness");
    if(!seg->looseness) {report->bytes_failed = m.looseness; report->failed_memory = SIDX_MEM_SHARED; report->failed_kept = 1; sidx_segment_free(seg); return 1;}
    return 0;
}

/* At most how many members a build of src has, read without touching a particle (defined with the route
 * selector, which compares count), and whether that count is close enough to size the build's arrays
 * without counting the members first: so for the gas index over the rank's own particles, not for a source
 * whose bound is only how many particles it holds (a sparse mask, imported particles, a caller's array). */
struct SidxMemberBound {int count, can_size_without_count;};
static struct SidxMemberBound sidx_member_bound(const struct SidxParticleSource &src);
static struct SidxMemberBound sidx_member_bound(const struct SidxRecordSource &src) {return {src.count, 0};}

/* Build a segment over the members of src into seg.  kStageOnHost: run on the host with the working
 * space in the memory arena, then copy the segment to the device once; otherwise run on the device and
 * build it in place.  maintained: keep what raises need (the slot map, the level schedule, the shear folds,
 * the looseness); a segment that is never raised keeps only what a walk reads.  presorted: the source is
 * already in a spatially coherent order with every member current and inside the key extent
 * (sidx_particles_still_ordered), so the members are tiled in source order with no keys and no sort; the
 * fold still refuses a member no search can bound.  Returns a SidxBuildStatus (report->failure says how a
 * build failed); on anything but SIDX_BUILT the segment is left invalid and nothing the build took is held. */
template <class Exec, bool kStageOnHost, class Source>
static int sidx_build_segment(const Source &src, mode_b_radius_policy_t policy, integertime ti_ref,
                              const struct DriftKickTableView &tables, const struct SidxKeyFrame &frame,
                              int maintained, int presorted, gpu_index_segment_t *seg, struct SidxBuildReport *report)
{
    using Mem = typename std::conditional<kStageOnHost, Kokkos::HostSpace, GIZMO_KOKKOS_DEVICE_SPACE>::type;
    using UV = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
    const double growth = kernel_radius_drift_max_growth_factor(), kernel_floor = All.MinKernelRadius;
    const int num_source = src.count;
    report->refused = 0; report->all_current = 1; report->n_outside = 0; report->n_outside_owned = 0;
    SidxScratch<kStageOnHost> scratch;
    try {
        /* Sized from the most members the source can have, so that on the host the index can be staged at its
         * largest possible size BEFORE the build's transients: the arena is a stack, and the transients (above
         * the stage) are then released before the index is allocated on the device.  That bound is read without
         * touching a particle where it is close (sidx_member_bound), and counted exactly otherwise.  The tiles
         * are bounded the same way until the members are sorted into them, exact after. */
        const struct SidxMemberBound source_bound = sidx_member_bound(src);
        int members_bound = source_bound.count;
        if(!source_bound.can_size_without_count) {
            members_bound = 0;
            Kokkos::parallel_reduce("sidx_build_count", Kokkos::RangePolicy<Exec>(0, num_source),
                                    KOKKOS_LAMBDA(int o, int &c) {if(src.is_member(o)) {c++;}}, members_bound);
        }
        const struct SidxBuildMemoryPlan bound = sidx_build_memory_plan(num_source, members_bound,
                                                                        sidx_tiles_bound(members_bound), maintained, presorted);
        if(!bound.fits) {throw std::runtime_error("index build: more members than one segment can index");}
        const size_t n_slot_of = bound.slot_of / sizeof(int);
        void *p_tiles = NULL, *p_bvh = NULL, *p_pool = NULL, *p_rows = NULL, *p_slot = NULL, *p_level = NULL, *p_folds = NULL;
        if(kStageOnHost) {
            p_tiles = scratch.take(bound.tiles, "ngl_sidx_stage_tiles");
            p_bvh = scratch.take(bound.bvh, "ngl_sidx_stage_bvh");
            p_pool = scratch.take(bound.pool, "ngl_sidx_stage_pool");
            p_rows = scratch.take(bound.rows, "ngl_sidx_stage_rows");
            if(bound.slot_of > 0) {p_slot = scratch.take(bound.slot_of, "ngl_sidx_stage_slot_of");}
            p_level = scratch.take(bound.level_nodes, "ngl_sidx_stage_level_nodes");
            if(bound.shear_folds > 0) {p_folds = scratch.take(bound.shear_folds, "ngl_sidx_stage_shear_folds");}
        }
        const int transients = scratch.mark();
        /* 1. members, compacted in source order, as ordinals: one scan writes each member's ordinal at its place
         * and returns how many there are */
        const size_t n_mem = bound.members / sizeof(int);
        Exec ex;
        Kokkos::View<int*, Mem, UV> member((int *)scratch.take(bound.members, "ngl_sidx_build_members"), n_mem);
        const int member_capacity = (int)n_mem;
        int num_members = 0;
        Kokkos::parallel_scan("sidx_build_members", Kokkos::RangePolicy<Exec>(ex, 0, num_source),
                              KOKKOS_LAMBDA(int o, int &acc, const bool final) {
            if(src.is_member(o)) {
                if(final && acc < member_capacity) {member(acc) = o;}
                acc++;
            }
        }, num_members);
        gizmo_gpu_check_last_error("sidx_build_members", num_source);
        if(num_members > members_bound) {throw std::runtime_error("index build: more members than it was sized for (the source's bound, or its count before the scan)");}
        if(!presorted) {
            Kokkos::View<Morton128*, Mem, UV> key((Morton128 *)scratch.take(bound.keys, "ngl_sidx_build_keys"), n_mem);
            /* 2. keys: only the position is needed here */
            SidxBuildTally keys_tally;
            Kokkos::parallel_reduce("sidx_build_keys", Kokkos::RangePolicy<Exec>(ex, 0, num_members),
                                    KOKKOS_LAMBDA(int s, SidxBuildTally &c) {
                const int o = member(s);
                double center[3], hw = 0.0, image[3], box_hw;
                int current = 0, folds_up = 0, folds_down = 0;
                if(src.position(o, ti_ref, tables, center, &hw, &current)) {
                    c.refused++; key(s).hi = 0; key(s).lo = 0; return;
                }
                sidx_member_image(center, hw, image, &box_hw, &folds_up, &folds_down);
                key(s) = sidx_member_key(image, frame);
                if(key(s).hi & SIDX_KEY_OUTSIDE) {c.outside++; if(src.is_owned(o)) {c.outside_owned++;}}
            }, Kokkos::Sum<SidxBuildTally>(keys_tally));
            gizmo_gpu_check_last_error("sidx_build_keys", num_members);
            report->n_outside = keys_tally.outside; report->n_outside_owned = keys_tally.outside_owned;
            if(keys_tally.refused > 0) {report->refused = 1; sidx_segment_free(seg); return SIDX_REFUSED_MEMBER;}
            /* 3. sort: only the key and the member ordinal move */
            if(num_members > 1) {
                /* The sort allocates its own working space; a refusal of it is a refused allocation like any other
                 * (a typed one, std::bad_alloc), its size known only by the allowance. */
                try {
                    Kokkos::Experimental::sort_by_key(ex, Kokkos::subview(key, std::make_pair(0, num_members)),
                                                      Kokkos::subview(member, std::make_pair(0, num_members)), Morton128Less{});
                } catch(const std::bad_alloc &) {
                    throw SidxAllocationRefused((size_t)num_members * SIDX_SORT_BYTES_PER_MEMBER,
                                                kStageOnHost ? SIDX_MEM_HOST : SIDX_MEM_DEVICE, 1);
                }
            }
        }
        /* 4. tiles: members inside the extent fill tiles from slot 0; the rest start at a fresh tile */
        const int n_inside = num_members - report->n_outside;
        const int tiles_inside = (n_inside + TILE_TARGET_SIZE - 1) / TILE_TARGET_SIZE;
        const int tiles_outside = (report->n_outside + TILE_TARGET_SIZE - 1) / TILE_TARGET_SIZE;
        const int ntiles = (tiles_inside + tiles_outside > 0) ? tiles_inside + tiles_outside : 1;
        const struct SidxBuildMemoryPlan plan = sidx_build_memory_plan(num_source, num_members, ntiles, maintained, presorted);
        if(!plan.fits) {throw std::runtime_error("index build: more members than one segment can index");}
        const int nslots = plan.nslots;
        const size_t n_folds = plan.shear_folds / sizeof(int);
        /* What the index keeps: on the device route allocated now and built in place; on the host route
         * already staged above, and copied once below. */
        if(!kStageOnHost) {
            if(sidx_alloc_kept(seg, maintained, plan, report)) {return SIDX_ALLOCATION_REFUSED;}
            p_tiles = seg->d_tiles; p_bvh = seg->d_bvh; p_pool = seg->d_pool; p_rows = seg->d_compact_xyzh;
            p_slot = seg->d_slot_of; p_folds = seg->d_shear_folds;
            /* the level schedule is kept by a maintained segment, a working array of the build otherwise */
            p_level = maintained ? (void *)seg->d_level_nodes : scratch.take(plan.level_nodes, "ngl_sidx_build_level_nodes");
        }
        Kokkos::View<sfc_tile_t*, Mem, UV> tiles((sfc_tile_t *)p_tiles, (size_t)ntiles);
        Kokkos::View<tile_bvh_node_t*, Mem, UV> bvh((tile_bvh_node_t *)p_bvh, (size_t)plan.nnodes);
        Kokkos::View<int*, Mem, UV> pool((int *)p_pool, (size_t)nslots);
        Kokkos::View<double*, Mem, UV> rows((double *)p_rows, (size_t)nslots * SIDX_ROW_WIDTH);
        Kokkos::View<int*, Mem, UV> slot_of((int *)p_slot, n_slot_of);
        Kokkos::View<int*, Mem, UV> level_nodes((int *)p_level, (size_t)plan.nnodes);
        Kokkos::View<int*, Mem, UV> shear_folds((int *)p_folds, p_folds ? n_folds : 0);
        Kokkos::deep_copy(ex, pool, -1);
        Kokkos::deep_copy(ex, slot_of, -1);
        /* One team per tile.  Each lane writes its member's row and pool slot and contributes its bounds; the
         * team joins them (SidxTileJoin) and one lane writes the tile, so the tile has a single writer.  The
         * counts the build reports are summed over the tiles the same way.  On the device at most one lane per
         * member (a team of TILE_TARGET_SIZE lanes); on the host one lane per team, since the tiles alone keep every thread busy there and a
         * team of host threads would only add a rendezvous per tile. */
        SidxBuildTally fold_tally;
        const auto fold = KOKKOS_LAMBDA(const typename Kokkos::TeamPolicy<Exec>::member_type &team, SidxBuildTally &c) {
            const int t = team.league_rank();
            const int k0 = (t < tiles_inside) ? t * TILE_TARGET_SIZE : n_inside + (t - tiles_inside) * TILE_TARGET_SIZE;
            const int k_end = (t < tiles_inside) ? n_inside : num_members;
            const int k1 = (k0 + TILE_TARGET_SIZE < k_end) ? k0 + TILE_TARGET_SIZE : k_end;
            struct SidxTileSummary sum;
            Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team, k0, (k1 > k0) ? k1 : k0), [&](int k, struct SidxTileSummary &b) {
                const int o = member(k), slot = t * TILE_TARGET_SIZE + (k - k0);
                struct SidxMember m;
                if(src.describe(o, policy, ti_ref, tables, growth, kernel_floor, m)) {
                    b.refused++;   /* its position or its motion cannot be bounded */
                    return;
                }
                if(!m.current) {b.not_current++;}
                double *row = &rows((size_t)slot * SIDX_ROW_WIDTH);
                row[0] = m.center[0]; row[1] = m.center[1]; row[2] = m.center[2]; row[3] = m.r; row[4] = m.r_drifted;
                pool(slot) = src.global(o);
                if(slot_of.extent(0) > 0) {slot_of(o) = slot;}
                if(shear_folds.extent(0) > 0) {
                    shear_folds(2 * (size_t)slot) = m.folds_up; shear_folds(2 * (size_t)slot + 1) = m.folds_down;
                }
                sidx_summary_add_member(b, m);
            }, SidxTileJoin(sum));
            Kokkos::single(Kokkos::PerTeam(team), [&]() {
                sfc_tile_t *tile = &tiles(t);
                tile->first = t * TILE_TARGET_SIZE; tile->count = (k1 > k0) ? k1 - k0 : 0; tile->bvh_leaf = -1;
                sidx_box_empty(tile);
                sidx_union_plain(tile, sum);
                tile->hw = sum.hw;
                c.refused += sum.refused; c.not_current += sum.not_current;
            });
        };
        const int fold_team = Kokkos::SpaceAccessibility<Exec, Kokkos::HostSpace>::accessible ? 1 : TILE_TARGET_SIZE;
        Kokkos::parallel_reduce("sidx_build_fold", Kokkos::TeamPolicy<Exec>(ex, ntiles, fold_team),
                                fold, Kokkos::Sum<SidxBuildTally>(fold_tally));
        gizmo_gpu_check_last_error("sidx_build_fold", ntiles);
        /* whether every member was already at ti_ref, and any member the fold could not bound */
        report->all_current = (fold_tally.not_current == 0);
        if(fold_tally.refused > 0) {report->refused = 1; sidx_segment_free(seg); return SIDX_REFUSED_MEMBER;}
        /* 5. the BVH: its shape set out on the host, its bounds level by level from the leaves.  The shape's
         * block is taken last (above leaf_of_tile) and given back right before scratch.release_to(transients),
         * after the trailing fence/looseness reduction below, preserving strict LIFO mymalloc order while
         * avoiding an extra mid-build ex.fence(). */
        SidxBvhShape shape;
        double looseness = 0;
        {
            Kokkos::View<int*, Mem, UV> leaf_of_tile((int *)scratch.take(plan.leaf_of_tile, "ngl_sidx_build_leaf_of_tile"), (size_t)ntiles);
            SidxScratch<true> host_side;
            sidx_bvh_shape(shape, plan, host_side.take(plan.bvh_shape, "ngl_sidx_build_bvh_shape"));
            Kokkos::deep_copy(ex, bvh, Kokkos::View<const tile_bvh_node_t*, Kokkos::HostSpace, UV>(shape.nodes, (size_t)shape.nnodes));
            Kokkos::deep_copy(ex, level_nodes, Kokkos::View<const int*, Kokkos::HostSpace, UV>(shape.level_nodes, (size_t)shape.nnodes));
            Kokkos::deep_copy(ex, leaf_of_tile, Kokkos::View<const int*, Kokkos::HostSpace, UV>(shape.leaf_of_tile, (size_t)ntiles));
            Kokkos::parallel_for("sidx_build_tile_leaf", Kokkos::RangePolicy<Exec>(ex, 0, ntiles), KOKKOS_LAMBDA(int t) {
                tiles(t).bvh_leaf = leaf_of_tile(t);
            });
            /* One writer per node, and its children were finished at the level before: plain unions.
             * Levels execute in-order on the same execution space, so one fence/reduction after the loop suffices
             * before host_side goes out of scope. */
            for(int L = 0; L < shape.nlevels; L++) {
                Kokkos::parallel_for("sidx_build_bvh_level",
                                     Kokkos::RangePolicy<Exec>(ex, shape.level_offsets[L], shape.level_offsets[L + 1]),
                                     KOKKOS_LAMBDA(int q) {
                    tile_bvh_node_t *node = &bvh(level_nodes(q));
                    if(node->left < 0) {sidx_union_plain(node, tiles(-(node->left + 1)));}
                    else {sidx_union_plain(node, bvh(node->left)); sidx_union_plain(node, bvh(node->right));}
                });
            }
            if(maintained) {
                Kokkos::parallel_reduce("sidx_build_looseness", Kokkos::RangePolicy<Exec>(ex, 0, ntiles),
                                        KOKKOS_LAMBDA(int t, double &w) {const double x = sidx_tile_looseness(tiles(t)); if(x > w) {w = x;}},
                                        Kokkos::Max<double>(looseness));
                gizmo_gpu_check_last_error("sidx_build_bvh_level", shape.nlevels);
            } else {
                ex.fence();
                gizmo_gpu_check_last_error("sidx_build_bvh_level", shape.nlevels);
            }
        }
        /* The build's transients go now; on the host route, before the index is allocated on the device and
         * the stage copied to it once (the stage goes when this returns). */
        scratch.release_to(transients);
        if(kStageOnHost) {
            if(sidx_alloc_kept(seg, maintained, plan, report)) {return SIDX_ALLOCATION_REFUSED;}
            const Kokkos::DefaultExecutionSpace dev_ex;
            Kokkos::deep_copy(dev_ex, Kokkos::View<sfc_tile_t*, GIZMO_KOKKOS_DEVICE_SPACE, UV>(seg->d_tiles, (size_t)ntiles), tiles);
            Kokkos::deep_copy(dev_ex, Kokkos::View<tile_bvh_node_t*, GIZMO_KOKKOS_DEVICE_SPACE, UV>(seg->d_bvh, (size_t)shape.nnodes), bvh);
            Kokkos::deep_copy(dev_ex, Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, UV>(seg->d_pool, (size_t)nslots), pool);
            Kokkos::deep_copy(dev_ex, Kokkos::View<double*, GIZMO_KOKKOS_DEVICE_SPACE, UV>(seg->d_compact_xyzh, (size_t)nslots * SIDX_ROW_WIDTH), rows);
            if(maintained) {
                Kokkos::deep_copy(dev_ex, Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, UV>(seg->d_slot_of, n_slot_of), slot_of);
                Kokkos::deep_copy(dev_ex, Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, UV>(seg->d_level_nodes, (size_t)shape.nnodes), level_nodes);
            }
            if(seg->d_shear_folds) {
                Kokkos::deep_copy(dev_ex, Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, UV>(seg->d_shear_folds, n_folds), shear_folds);
            }
            dev_ex.fence();
        }
        if(maintained) {
            memcpy(seg->h_level_offsets, shape.level_offsets, (size_t)(shape.nlevels + 1) * sizeof(int));
            *seg->looseness = looseness;
            seg->nlevels = shape.nlevels;
        }
        seg->ntiles = ntiles;
        seg->bvh_nnodes = shape.nnodes;
        seg->bvh_root = shape.nnodes - 1;
        seg->num_pool = nslots;
        seg->source_base = src.base;
        seg->source_count = num_source;
    } catch(const SidxAllocationRefused &e) {
        report->bytes_failed = e.bytes; report->failed_memory = e.memory; report->failed_estimated = e.estimated;
        sidx_segment_free(seg);
        return SIDX_ALLOCATION_REFUSED;
    } catch(const std::exception &e) {
        /* A failure inside the sort (whose own working space Kokkos allocates) or a copy: not known to be
         * memory, so not retried elsewhere.  Its own text says what. */
        snprintf(report->failure, sizeof(report->failure), "%s", e.what());
        sidx_segment_free(seg);
        return SIDX_FAILED;
    }
    return SIDX_BUILT;
}

/* Where a build runs: on the host, its working space in the memory arena, the segment then copied to the
 * device once; or on the device, built in place -- the rank's own particles read where they live (the
 * particle storage is shared with the device), the imported ones from compact records. */
enum SidxBuildRoute {SIDX_ROUTE_HOST = 0, SIDX_ROUTE_DEVICE = 1};

/* The shapes of build whose device cost differs: the rank's own members already in order (no keys, no sort),
 * the rank's own members sorted, and the imported members, sorted, from their compact records. */
enum SidxBuildShape {SIDX_SHAPE_OWNED_PRESORTED = 0, SIDX_SHAPE_OWNED_SORTED = 1, SIDX_SHAPE_IMPORTED = 2};

/* The size from which a build of each shape takes the device route, in the units sidx_member_bound gives:
 * gas cells for the gas index over the rank's own particles, else the particles in the source (for an
 * imported segment, every particle in the ghost range).  Each is a spatial-index offload count, resolved from
 * the parameter file (gizmo_gpu_offload_min_count, core/begrun.cc, which also gives what they were measured at). */
static int sidx_device_route_takes(int shape, int members)
{
    switch(shape) {
        case SIDX_SHAPE_OWNED_PRESORTED: return gizmo_gpu_offload_takes(GPU_OFFLOAD_SIDX_OWNED_PRESORTED, members);
        case SIDX_SHAPE_OWNED_SORTED:    return gizmo_gpu_offload_takes(GPU_OFFLOAD_SIDX_OWNED_SORTED, members);
        default:
            if(gizmo_particle_storage_device_reads_in_place() && !gizmo_gpu_default_space_is_host()
               && members >= 512 && gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, members)) {return 1;}
            return gizmo_gpu_offload_takes(GPU_OFFLOAD_SIDX_IMPORTED, members);
    }
}

/* The share of the device's free memory a build may plan on: ranks sharing a device allocate between the query
 * and the build.  The projection does not count the particle storage, which the device route reads where it lives
 * and whose placement is decided where it is allocated (gpu_particles_arena). */
static constexpr double SIDX_DEVICE_FREE_FRACTION = 0.8;

/* At most how many members a build of src has, without reading a particle: for the gas index over all of the
 * rank's own particles, its gas cells -- the gas block, and any grains promoted to gas since it was last
 * rearranged (an import never changes N_gas; split and spawned gas cells are folded in by the rearrangement
 * that follows them, before any build) -- which is close enough to size a build by; else the particles in the
 * source, which is not. */
static struct SidxMemberBound sidx_member_bound(const struct SidxParticleSource &src)
{
    if(src.P == P && src.type_bitmask == 1 && src.base == 0 && src.count == src.owned_end) {
        long long gas = N_gas;
#if defined(GRAIN_FLUID) && defined(GRAIN_FLUID_PROMOTION)
        gas += Grains_promoted;
#endif
        return {(gas < src.count) ? (int)gas : src.count, 1};
    }
    return {src.count, 0};
}

/* The device route's peak in device memory: while sorting, the working space, the sort's own and the records;
 * after it, the working space, the records and the kept segment. */
static size_t sidx_device_route_peak(const struct SidxBuildMemoryPlan &m, int num_members, int maintained, int presorted,
                                     int imported)
{
    const size_t records = imported ? m.record_rows + m.record_types + m.record_states : 0;
    const size_t working = m.members + m.keys + records;
    const size_t sorting = working + (presorted ? 0 : (size_t)num_members * SIDX_SORT_BYTES_PER_MEMBER);
    const size_t building = working + m.leaf_of_tile + (maintained ? 0 : m.level_nodes) + sidx_kept_device_bytes(m, maintained);
    return (sorting > building) ? sorting : building;
}

/* The route a build takes: the device route when there is a device apart from the host, the source is the
 * particle storage the device shares (the device route reads members where they live, so never an array of a
 * caller's own), the build is of a size at which that route is the faster, its projected peak fits the device's
 * free memory, and the drift tables are on the device; otherwise the host route.  O(1); below the size, no query
 * of the device at all.  An unknown free memory does not refuse the route: a refused allocation then sends the
 * build to the host. */
static int sidx_build_route(const struct SidxParticleSource &src, int maintained, int presorted)
{
    if(std::is_same<Kokkos::DefaultExecutionSpace, Kokkos::DefaultHostExecutionSpace>::value) {return SIDX_ROUTE_HOST;}
    if(src.P != P) {return SIDX_ROUTE_HOST;}
    const int shape = src.exact ? SIDX_SHAPE_IMPORTED : (presorted ? SIDX_SHAPE_OWNED_PRESORTED : SIDX_SHAPE_OWNED_SORTED);
    const int members = sidx_member_bound(src).count;
    if(!sidx_device_route_takes(shape, members)) {return SIDX_ROUTE_HOST;}
    const struct SidxBuildMemoryPlan m = sidx_build_memory_plan(src.count, members, sidx_tiles_bound(members), maintained, presorted);
    if(!m.fits) {return SIDX_ROUTE_HOST;}
    if(!gizmo_device_has_room(sidx_device_route_peak(m, members, maintained, presorted, src.exact), SIDX_DEVICE_FREE_FRACTION)) {
        return SIDX_ROUTE_HOST;
    }
    gx_walk_drift_tables_refresh();
    return g_walk_drift_tables_ok ? SIDX_ROUTE_DEVICE : SIDX_ROUTE_HOST;
}

/* Whether the host route has room for a build of src: its peak in the memory arena -- the staged segment, the
 * working space and the BVH shape, held together -- and, where the device's free memory is known, all of that
 * memory still covers the segment it keeps (which the host route places on the device too; no margin here,
 * since a no is final).  A projection only; every request the build makes is checked again when it is made. */
static int sidx_host_route_fits(const struct SidxParticleSource &src, int maintained, int presorted)
{
    const int members = sidx_member_bound(src).count;
    const struct SidxBuildMemoryPlan m = sidx_build_memory_plan(src.count, members, sidx_tiles_bound(members), maintained, presorted);
    if(!m.fits) {return 0;}
    if(!std::is_same<Kokkos::DefaultExecutionSpace, Kokkos::DefaultHostExecutionSpace>::value &&
       !gizmo_device_has_room(sidx_kept_device_bytes(m, maintained), 1.0)) {return 0;}
    const size_t always[] = {m.tiles, m.bvh, m.pool, m.rows, m.level_nodes, m.members, m.leaf_of_tile, m.bvh_shape};
    const size_t when_sized[] = {m.slot_of, m.shear_folds, m.keys};
    size_t bytes = 0; int blocks = 0;
    for(size_t b : always) {bytes += gizmo_mymalloc_rounded_size(b); blocks++;}
    for(size_t b : when_sized) {if(b > 0) {bytes += gizmo_mymalloc_rounded_size(b); blocks++;}}
    return gizmo_alloc_fits_this_rank(bytes, blocks);
}

/* One attempt to build seg over src on one route.  On return nothing it took is held but, on SIDX_BUILT,
 * the segment. */
static int sidx_build_attempt(int route, const struct SidxParticleSource &src, mode_b_radius_policy_t policy,
                              integertime ti_ref, const struct DriftKickTableView &host_tables,
                              const struct SidxKeyFrame &frame, int maintained, int presorted,
                              gpu_index_segment_t *seg, struct SidxBuildReport *report)
{
    *report = SidxBuildReport{};
    if(route == SIDX_ROUTE_HOST) {
        return sidx_build_segment<Kokkos::DefaultHostExecutionSpace, true>(src, policy, ti_ref, host_tables, frame,
                                                                           maintained, presorted, seg, report);
    }
    const struct DriftKickTableView device_tables = g_walk_drift_tables;   /* refreshed when the route was chosen */
    if(!src.exact || (gizmo_particle_storage_device_reads_in_place() && src.P == P)) {
        return sidx_build_segment<Kokkos::DefaultExecutionSpace, false>(src, policy, ti_ref, device_tables, frame,
                                                                        maintained, presorted, seg, report);
    }
    /* the imported particles (the exact source) */
    try {
        struct SidxGhostRecords records;
        if(records.pack(src, policy, ti_ref, host_tables, report)) {return SIDX_ALLOCATION_REFUSED;}
        return sidx_build_segment<Kokkos::DefaultExecutionSpace, false>(records.source(), policy, ti_ref, device_tables, frame,
                                                                        maintained, presorted, seg, report);
    } catch(const std::exception &e) {
        snprintf(report->failure, sizeof(report->failure), "%s", e.what());
        return SIDX_FAILED;
    }
}

/* Build seg over the members of src, described at the current time, on the route sidx_build_route chooses.
 * A device build refused for memory, and only that, is tried once on the host, when the host route has room
 * and this rank has not already asked to stop.  maintained: the segment will be kept and raised, so it keeps
 * what raises need and registers its source range with the dirty tracker.  Returns SIDX_BUILT; otherwise the
 * segment is left invalid and the controlled stop has been requested here, naming the cause. */
static int sidx_build_segment_now(const struct SidxParticleSource &src, int maintained, int presorted,
                                  mode_b_radius_policy_t radius_policy, const char *caller_label,
                                  gpu_index_segment_t *seg, struct SidxBuildReport *report)
{
    GIZMO_GPU_ENSURE_ALL_FRESH();

#if defined(BOX_PERIODIC)
    /* Hard guard on the box lengths the wrap depends on.  The device predicates
     * image through the canonical macros, which read the boxSize_ and boxHalf_
     * lengths from
     * this TU's AllDeviceMirror; if that mirror is unsynced they read zero,
     * every wrapped separation collapses, the per-axis prunes go dead and the
     * BVH silently degenerates into an exhaustive scan.  Fail loud at the call
     * site so a regression in the mirror sync can never quietly cost the index.
     * (Previously this checked the per-axis flags/box_sizes copies; those are
     * gone with that API, but the failure mode belongs to the globals and is
     * unchanged, so the guard now reads them directly.) */
    {
        const double box_len[3] = { boxSize_X, boxSize_Y, boxSize_Z };
        const int    wraps[3]   = { TILE_PERIODIC_X, TILE_PERIODIC_Y, TILE_PERIODIC_Z };
        for(int k = 0; k < 3; k++) {
            if(wraps[k] && !(box_len[k] > 0.0)) {
                printf("spatial index build: axis %d is periodic but its box length is %g "
                       "(caller='%s'). Likely cause: this TU's AllDeviceMirror not synced from "
                       "host All. Confirm gizmo_gpu_sync_all() has run for this timestep.\n",
                       k, box_len[k], caller_label ? caller_label : "?");
                fflush(stdout);
                endrun(913004);
            }
        }
    }
#endif
    const integertime ti_ref = gizmo_host_ti_current();
    const struct DriftKickTableView host_tables = drift_kick_table_view_host();
    /* The extent keys are measured against: the box when periodic (every image lies inside it), else the
     * padded extent of the last domain decomposition. */
    struct SidxKeyFrame frame;
#if defined(BOX_PERIODIC)
    frame.corner[0] = frame.corner[1] = frame.corner[2] = 0.0;
    frame.len = DMAX(boxSize_X, DMAX(boxSize_Y, boxSize_Z));
#else
    for(int k = 0; k < 3; k++) {frame.corner[k] = DomainCorner[k];}
    frame.len = DomainLen;
#endif
    const int route = sidx_build_route(src, maintained, presorted);
    int rc = sidx_build_attempt(route, src, radius_policy, ti_ref, host_tables, frame, maintained, presorted, seg, report);
    /* A device build refused an allocation is tried on the host -- unless what was refused is the segment
     * itself, which every route needs, or the host route has no room, or a stop is already asked. */
    const struct SidxBuildReport first = *report;
    const char *no_retry = NULL;
    int retried = 0;
    if(rc == SIDX_ALLOCATION_REFUSED && route == SIDX_ROUTE_DEVICE) {
        if(first.failed_kept) {no_retry = "what was refused is the index itself, which the host route needs too";}
        else if(!sidx_host_route_fits(src, maintained, presorted)) {no_retry = "the host route has no room (the memory arena, or the device for the index it keeps)";}
        else if(gizmo_controlled_stop_local_reason()) {no_retry = "a stop is already requested";}
        else {
            retried = 1;
            rc = sidx_build_attempt(SIDX_ROUTE_HOST, src, radius_policy, ti_ref, host_tables, frame, maintained, presorted, seg, report);
        }
    }
    if(rc != SIDX_BUILT) {
        char msg[520], earlier[200] = "";
        const char *who = caller_label ? caller_label : "?";
        const char *where = retried ? "on the host route (after the device route)" : (route == SIDX_ROUTE_DEVICE ? "on the device route" : "on the host route");
        if(retried) {snprintf(earlier, sizeof(earlier), "; the device route had been refused %s%.1f MB of %s", first.failed_estimated ? "about " : "",
                              (double)first.bytes_failed / (1024.0 * 1024.0), sidx_memory_name(first.failed_memory));}
        else if(no_retry) {snprintf(earlier, sizeof(earlier), "; not tried on the host route: %s", no_retry);}
        if(rc == SIDX_REFUSED_MEMBER) {
            snprintf(msg, sizeof(msg), "spatial index build (caller '%s') %s: a member's clock is outside [0, now] or its "
                     "position or velocity is not finite, so no search can bound where it is%s; spatial index left unbuilt", who, where, earlier);
            gizmo_request_controlled_stop(7740, msg, __FILE__, __LINE__, __FUNCTION__);
        } else if(rc == SIDX_ALLOCATION_REFUSED) {
            snprintf(msg, sizeof(msg), "spatial index build (caller '%s'): %s was refused %s%.1f MB of %s for %d particles%s; "
                     "spatial index left unbuilt", who, where, report->failed_estimated ? "about " : "", (double)report->bytes_failed / (1024.0 * 1024.0),
                     sidx_memory_name(report->failed_memory), src.count, earlier);
            gizmo_request_controlled_stop(7712, msg, __FILE__, __LINE__, __FUNCTION__);
        } else {
            snprintf(msg, sizeof(msg), "spatial index build (caller '%s'): the build %s failed (%s) for %d particles%s; "
                     "spatial index left unbuilt", who, where, report->failure, src.count, earlier);
            gizmo_request_controlled_stop(7712, msg, __FILE__, __LINE__, __FUNCTION__);
        }
        return rc;
    }
    /* A member of the rank's own outside the extent the domain was built on: the next step decomposes
     * (the drift latch), and meanwhile its own tile bounds it exactly. */
    if(report->n_outside_owned > 0) {DomainExtentOutgrownLocal = 1;}

    seg->ti_ref = ti_ref;
    seg->rows_are_positions = report->all_current;
    seg->rebuild_needed = 0;
    seg->valid = 1;
    /* Register the source range with the dirty tracker. The rows were written from
     * the live P[] under this index's radius policy, and nothing between there and
     * here can mutate it, so the range starts clean: the first refresh would
     * recompute values it already holds. */
    if(maintained) {
        /* Rows are computed from positions and radii; a lost member arrives as an all-fields mark. */
        seg->dirty_handle = gpu_dirty_tracker_register(src.base, src.count, 1, GPU_DIRTY_FIELD_SPATIAL, 0);
        if(seg->dirty_handle < 0) {seg->rebuild_needed = 1;}   /* untracked, it cannot be kept: rebuilt on its next use */
    }
    return SIDX_BUILT;
}


enum { SIDX_RAISE_MOTION = 1, SIDX_RAISE_REACH = 2, SIDX_REFIT_REACH = 4 };
/* A raise record's type for a particle that left the pool in place: its slot is retired. */
static constexpr int SIDX_RAISE_LEFT_POOL = -2;
/* Raise records staged per round: a bounded buffer beside the segment, whatever the member count. */
static constexpr int SIDX_RAISE_CHUNK = 1 << 18; /* 262144 records (~20 MiB device + ~20 MiB pinned host max; grown geometrically from 4096) */
static_assert(SIDX_PENDING_MOTION_CAP <= (size_t) SIDX_RAISE_CHUNK,
              "SIDX_PENDING_MOTION_CAP must not exceed SIDX_RAISE_CHUNK");

/* The ratio of the two ways to widen the nodes above n touched members: walking each member's path, or
 * one sweep of the index.  The walk is taken while it costs at most this times the sweep. */
static constexpr double SIDX_PATH_WALK_FACTOR = 1.0;

/* What one particle contributes to the index.  Computed on the host, which reads P[] and CellP[] where
 * their pages live -- a device kernel reading them faults the pages across -- and applied on the device,
 * which owns the bounds.  j < 0 marks a particle that contributes nothing; type < 0, no reach. */
struct SidxRaiseRecord {
    int j, type;
    double r, r_drifted;
    double u_min[3], u_max[3], rho;
};

/* Persistent grow-only staging buffers for sidx_raise_members (capped at SIDX_RAISE_CHUNK).
 * Eliminates ~10,000+ per-call hipMalloc/hipFree pairs and pageable bounce copies across
 * tiny-N kicks, mechanical feedback, radiation-pressure winds, and density radius updates.
 * Released before Kokkos::finalize() via sidx_raise_workspace_release(). */
struct SidxRaiseWorkspace {
    SidxRaiseRecord *d_rec = nullptr;
    SidxRaiseRecord *h_rec = nullptr;
    int              h_pinned = 0;
    int              cap = 0;
    int             *d_idx = nullptr;
    int              idx_cap = 0;
};
static SidxRaiseWorkspace g_sidx_raise_ws;

static void sidx_raise_ws_free(int already_fenced = 0)
{
    if(g_sidx_raise_ws.d_rec) {
        if(already_fenced) {gizmo_gpu_free_device_unfenced(g_sidx_raise_ws.d_rec);}
        else               {gizmo_gpu_free_device(g_sidx_raise_ws.d_rec);}
        g_sidx_raise_ws.d_rec = nullptr;
    }
    if(g_sidx_raise_ws.d_idx) {
        if(already_fenced) {gizmo_gpu_free_device_unfenced(g_sidx_raise_ws.d_idx);}
        else               {gizmo_gpu_free_device(g_sidx_raise_ws.d_idx);}
        g_sidx_raise_ws.d_idx = nullptr;
    }
    if(g_sidx_raise_ws.h_rec) {
        if(g_sidx_raise_ws.h_pinned) {gizmo_gpu_free_pinned_host(g_sidx_raise_ws.h_rec);}
        else                         {delete[] g_sidx_raise_ws.h_rec;}
        g_sidx_raise_ws.h_rec = nullptr;
    }
    g_sidx_raise_ws.h_pinned = 0;
    g_sidx_raise_ws.cap = 0;
    g_sidx_raise_ws.idx_cap = 0;
}

void sidx_raise_workspace_release(void)
{
    if(g_sidx_raise_ws.d_rec || g_sidx_raise_ws.d_idx) {Kokkos::fence();}
    sidx_raise_ws_free(/*already_fenced=*/1);
    delete g_step_sidx_pending_motion;
    g_step_sidx_pending_motion = nullptr;
}

static int sidx_raise_ws_ensure_idx(int want)
{
    if(want <= 0) {return 1;}
    if(want > SIDX_RAISE_CHUNK) {want = SIDX_RAISE_CHUNK;}
    if(g_sidx_raise_ws.idx_cap >= want && g_sidx_raise_ws.d_idx) {return 1;}
    try {
        int new_cap = (g_sidx_raise_ws.idx_cap > 0) ? g_sidx_raise_ws.idx_cap : 4096;
        while(new_cap < want && new_cap < SIDX_RAISE_CHUNK) {new_cap *= 2;}
        if(new_cap > SIDX_RAISE_CHUNK) {new_cap = SIDX_RAISE_CHUNK;}
        NglScopedDevFree ni_g;
        ni_g.ptr = ngl_alloc_device((size_t)new_cap * sizeof(int), "sidx_raise_idx");
        if(!ni_g.ptr && new_cap > want) {
            new_cap = want;
            ni_g.ptr = ngl_alloc_device((size_t)new_cap * sizeof(int), "sidx_raise_idx");
        }
        if(!ni_g.ptr) {return 0;}
        if(g_sidx_raise_ws.d_idx) {
            Kokkos::DefaultExecutionSpace().fence("sidx_raise_ws_idx_grow");
            gizmo_gpu_free_device_unfenced(g_sidx_raise_ws.d_idx);
        }
        g_sidx_raise_ws.d_idx = (int *) ni_g.release();
        g_sidx_raise_ws.idx_cap = new_cap;
        return 1;
    } catch(...) {
        return 0;
    }
}

static int sidx_raise_ws_ensure(int want)
{
    if(want <= 0) {return 1;}
    if(want > SIDX_RAISE_CHUNK) {want = SIDX_RAISE_CHUNK;}
    if(g_sidx_raise_ws.cap >= want && g_sidx_raise_ws.d_rec && g_sidx_raise_ws.h_rec) {return 1;}
    int new_cap = (g_sidx_raise_ws.cap > 0) ? g_sidx_raise_ws.cap : 4096;
    while(new_cap < want && new_cap < SIDX_RAISE_CHUNK) {new_cap *= 2;}
    if(new_cap > SIDX_RAISE_CHUNK) {new_cap = SIDX_RAISE_CHUNK;}
    if(g_sidx_raise_ws.d_rec) {
        /* Fence any prior in-flight use with pre-allocated labels before releasing old workspace. */
        std::string ws_lbl, ws_rec_lbl;
        try {
            ws_lbl.assign("sidx_raise_ws_grow");
            ws_rec_lbl.assign("sidx_raise_ws_grow_recover");
        } catch(...) {
            return 0; /* host OOM preparing fence label: leave old workspace intact and fall back */
        }
        try {
            Kokkos::fence(ws_lbl);
        } catch(...) {
            try { Kokkos::fence(ws_rec_lbl); }
            catch(...) {
                gizmo_fatal_fast_exit(7711, "sidx_raise_ws_ensure: recovery fence failed before workspace release");
            }
            gizmo_request_controlled_stop(7711, "GPU neighbor-index motion workspace fence failed",
                                          __FILE__, __LINE__, __FUNCTION__);
            return 0;
        }
        sidx_raise_ws_free(/*already_fenced=*/1);
    } else {
        sidx_raise_ws_free(/*already_fenced=*/1);
    }
    for(int attempt = 0; attempt < 2; attempt++) {
        const int try_cap = (attempt == 0) ? new_cap : want;
        if(attempt == 1 && try_cap >= new_cap) {break;}
        SidxRaiseRecord *d_rec = (SidxRaiseRecord *) ngl_alloc_device((size_t) try_cap * sizeof(SidxRaiseRecord), "sidx_raise_records");
        if(!d_rec) {continue;}
        int pinned = 1;
        SidxRaiseRecord *h_rec = (SidxRaiseRecord *) gizmo_gpu_alloc_pinned_host((size_t) try_cap * sizeof(SidxRaiseRecord), "sidx_raise_records_h");
        if(!h_rec) {
            pinned = 0;
            try {h_rec = new SidxRaiseRecord[(size_t) try_cap];}
            catch(const std::bad_alloc &) {h_rec = nullptr;}
        }
        if(!h_rec) {
            /* Never used on any stream: unfenced release avoids allocating a fence label under host OOM. */
            gizmo_gpu_free_device_unfenced(d_rec);
            continue;
        }
        g_sidx_raise_ws.d_rec    = d_rec;
        g_sidx_raise_ws.h_rec    = h_rec;
        g_sidx_raise_ws.h_pinned = pinned;
        g_sidx_raise_ws.cap      = try_cap;
        return 1;
    }
    return 0;
}

/* Raise the kept owned segment of idx over particles list[0..n) (host indices; the first n particles of its
 * source range when list is null).  Only an owned segment is raised: an imported particle's motion and
 * radius do not change while it is imported.
 * MOTION re-reads each member's velocity range, after its velocity changed; REACH rewrites its row's reaches
 * from its current radius and raises the reach bands, after its radius changed.  REFIT (with REACH, over the
 * whole source range: list null) recomputes the reach bands of every tile and node from its members instead
 * of raising them, after every radius changed; the boxes, motion ranges and membership stay as they are.  A
 * particle that left the pool in place (another type now; gpu_sidx_notify_member_lost) has its slot retired,
 * so no walk returns it; one with no mass (no pair kernel takes it) is skipped.
 * Returns 0; 1 when a member's motion is not finite, so nothing can bound it (the run is stopped); 2 when
 * the raise could not be staged.  Either way the segment no longer bounds its members and is marked to be
 * rebuilt by the next list build, which releases it. */
static int sidx_raise_members(gpu_spatial_index_t *idx, const int *list, int n, int what, int defer_bvh_sweep = 0)
{
    gpu_index_segment_t *seg = &idx->owned;
    if(n <= 0 || !seg->valid) {return 0;}
    if((what & SIDX_REFIT_REACH) && (list || n != seg->source_count)) {seg->rebuild_needed = 1; return 2;}   /* a refit takes every member */
    const int source_base = seg->source_base, source_end = seg->source_base + seg->source_count;
    const int type_bitmask = idx->cache_tbm;
    const mode_b_radius_policy_t policy = idx->cache_radius_policy;
    const int refit = (what & SIDX_REFIT_REACH) != 0;
    const double touched_tiles = (n < seg->ntiles) ? (double) n : (double) seg->ntiles;
    const int walk_paths = !refit && !defer_bvh_sweep && (touched_tiles * seg->nlevels <= SIDX_PATH_WALK_FACTOR * (double)(seg->ntiles + seg->bvh_nnodes));
    /* The records are staged in chunks through one persistent host and one device buffer, so a raise or refit
     * over every member costs a bounded amount of memory beside the segment without per-call hipMalloc/hipFree. */
    const int chunk = (n < SIDX_RAISE_CHUNK) ? n : SIDX_RAISE_CHUNK;
    sfc_tile_t *tiles = seg->d_tiles;
    tile_bvh_node_t *bvh = seg->d_bvh;
    const int *slot_of = seg->d_slot_of;
    double *rows = seg->d_compact_xyzh;
    double *looseness = seg->looseness;
    const int *shear_folds = seg->d_shear_folds;
    int *pool = seg->d_pool;
    if(refit) {
        /* every member is about to contribute its reach again, so the bands start from nothing */
        Kokkos::parallel_for("sidx_refit_tiles", seg->ntiles, KOKKOS_LAMBDA(int t) {
            tiles[t].hmax = 0;
            for(int y = 0; y < TILE_NUM_PTYPES; y++) {tiles[t].hmax_by_type[y] = 0;}
        });
        Kokkos::parallel_for("sidx_refit_nodes", seg->bvh_nnodes, KOKKOS_LAMBDA(int q) {
            bvh[q].hmax = 0;
            for(int y = 0; y < TILE_NUM_PTYPES; y++) {bvh[q].hmax_by_type[y] = 0;}
        });
        Kokkos::fence();
    }
    /* When P/CellP live in device HBM and n is non-trivial, evaluate motion/reach directly
     * on device instead of reading HBM over C2C from CPU and staging 88-byte SidxRaiseRecords. */
    const bool use_gpu_raise = (!gizmo_gpu_default_space_is_host() &&
                                gizmo_particle_storage_is_device_resident() &&
                                n >= 256);
    if(use_gpu_raise) {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        if(!gpu_particles_arena_valid()) {gpu_particles_arena_acquire(NumPart, P, CellP);}
        struct particle_data *P_dev = gpu_particles_arena_P();
        const struct gas_cell_data *CellP_dev = gpu_particles_arena_CellP();
        if(P_dev && (All.TotN_gas == 0 || CellP_dev) && (!list || sidx_raise_ws_ensure_idx(chunk))) {
            const double growth = kernel_radius_drift_max_growth_factor();
            const double kernel_floor = All.MinKernelRadius;
            const int *d_idx = g_sidx_raise_ws.d_idx;
            const Kokkos::DefaultExecutionSpace raise_ex;
            const int do_motion = (what & SIDX_RAISE_MOTION) ? 1 : 0;
            const int do_reach  = (what & SIDX_RAISE_REACH)  ? 1 : 0;
            try {
                for(long long k0 = 0; k0 < (long long)n; k0 += (long long)chunk) {
                    const int nk = ((long long)n - k0 < (long long)chunk) ? (int)((long long)n - k0) : chunk;
                    const int k0_i = (int)k0;
                    const int use_list = (list != nullptr) ? 1 : 0;
                    if(use_list) {
                        Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> dv(g_sidx_raise_ws.d_idx, (size_t)nk);
                        Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> hv(list + k0, (size_t)nk);
                        Kokkos::deep_copy(raise_ex, dv, hv);
                    }
                    int fault = 0;
                    Kokkos::parallel_reduce("sidx_raise_members_gpu", Kokkos::RangePolicy<>(raise_ex, 0, nk),
                        KOKKOS_LAMBDA(int k, int &l_fault) {
                            const int j = use_list ? d_idx[k] : (source_base + k0_i + k);
                            if(j < source_base || j >= source_end) {return;}
                            const int slot = slot_of[j - source_base];
                            if(slot < 0) {return;}
                            const int type = (int)P_dev[j].Type;
                            if(type < 0 || type >= TILE_NUM_PTYPES || !((1 << type) & type_bitmask)) {pool[slot] = -1; return;}
                            if(!sfc_pool_member(&P_dev[j], type_bitmask)) {return;}
                            struct SidxRaise m;
                            for(int d = 0; d < 3; d++) {m.u_min[d] = MAX_REAL_NUMBER; m.u_max[d] = -MAX_REAL_NUMBER;}
                            m.rho = 0; m.hmax = 0;
                            for(int t = 0; t < TILE_NUM_PTYPES; t++) {m.hmax_by_type[t] = 0;}
                            if(do_motion && sfc_member_motion_range(j, P_dev, CellP_dev, m.u_min, m.u_max, &m.rho)) {
                                l_fault |= 1;
                                return;
                            }
                            if(do_reach) {
                                double r_val = 0.0, r_drifted = 0.0;
                                sidx_member_reaches(j, P_dev, policy, growth, kernel_floor, &r_val, &r_drifted);
                                rows[(size_t)slot * SIDX_ROW_WIDTH + 3] = r_val;
                                rows[(size_t)slot * SIDX_ROW_WIDTH + 4] = r_drifted;
                                m.hmax = r_drifted;
                                m.hmax_by_type[type] = r_drifted;
                            }
                            if(shear_folds && m.u_min[0] <= m.u_max[0]) {
                                sidx_image_velocity_union(m.u_min, m.u_max, shear_folds[2 * (size_t)slot], shear_folds[2 * (size_t)slot + 1]);
                            }
                            sfc_tile_t *tile = &tiles[slot / TILE_TARGET_SIZE];
                            if(!sidx_widen(tile, m)) {return;}
                            if(refit) {return;}
                            Kokkos::atomic_max(looseness, sidx_tile_looseness_atomic(tile));
                            if(!walk_paths) {return;}
                            for(int node = tile->bvh_leaf; node >= 0 && sidx_widen(&bvh[node], m); node = bvh[node].parent) {}
                        }, Kokkos::BOr<int>(fault));
                    if(gizmo_gpu_check_last_error("sidx_raise_members_gpu", nk)) {
                        seg->rebuild_needed = 1;
                        return 1;
                    }
                    if(fault) {
                        seg->rebuild_needed = 1;
                        gizmo_request_controlled_stop(7740, "a particle kept in the neighbour index has a velocity that is not finite, "
                                                      "so no search can bound where it is", __FILE__, __LINE__, __FUNCTION__);
                        return 1;
                    }
                }
                if(!walk_paths && !defer_bvh_sweep) {if(sidx_widen_all_levels(seg)) {return 1;}}
                if(refit) {
                    double w = 0;
                    Kokkos::parallel_reduce("sidx_refit_looseness", seg->ntiles,
                                            KOKKOS_LAMBDA(int t, double &x) {const double y = sidx_tile_looseness(tiles[t]); if(y > x) {x = y;}},
                                            Kokkos::Max<double>(w));
                    if(gizmo_gpu_check_last_error("sidx_refit_looseness", seg->ntiles)) {
                        seg->rebuild_needed = 1;
                        return 1;
                    }
                    *looseness = w;
                }
                return 0;
            } catch(...) {
                try { Kokkos::fence("sidx_raise_members_gpu_recover"); }
                catch(...) {
                    gizmo_fatal_hard_exit_reviewed(90009003,
                        "sidx_raise_members_gpu: recovery fence failed",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                seg->rebuild_needed = 1;
                if(gizmo_controlled_stop_local_reason() == NULL) {
                    gizmo_request_controlled_stop(90009001, "sidx_raise_members_gpu: device raise failed",
                                                  __FILE__, __LINE__, __FUNCTION__);
                }
                return 1;
            }
        }
    }
    if(!sidx_raise_ws_ensure(chunk)) {seg->rebuild_needed = 1; return 2;}
    SidxRaiseRecord *rec = g_sidx_raise_ws.h_rec;
    SidxRaiseRecord *d_rec = g_sidx_raise_ws.d_rec;
    const int rec_pinned = g_sidx_raise_ws.h_pinned;
    for(long long k0 = 0; k0 < (long long)n; k0 += (long long)chunk) {
        const int nk = ((long long)n - k0 < (long long)chunk) ? (int)((long long)n - k0) : chunk;
        const int k0_i = (int)k0;
        int fault = 0;
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(|:fault)
#endif
        for(int k = 0; k < nk; k++) {
            SidxRaiseRecord &r = rec[(size_t)k];
            const int j = list ? list[k0_i + k] : source_base + k0_i + k;
            r.j = -1; r.type = -1; r.r = 0; r.r_drifted = 0; r.rho = 0;
            for(int d = 0; d < 3; d++) {r.u_min[d] = MAX_REAL_NUMBER; r.u_max[d] = -MAX_REAL_NUMBER;}
            if(j < source_base || j >= source_end) {continue;}
            const int type = (int)P[j].Type;
            if(type < 0 || type >= TILE_NUM_PTYPES || !((1 << type) & type_bitmask)) {r.j = j; r.type = SIDX_RAISE_LEFT_POOL; continue;}
            if(!sfc_pool_member(&P[j], type_bitmask)) {continue;}
            if((what & SIDX_RAISE_MOTION) && sfc_member_motion_range(j, P, CellP, r.u_min, r.u_max, &r.rho)) {fault |= 1; continue;}
            if(what & SIDX_RAISE_REACH) {
                r.r = nlr_particle_symmetric_radius(P[j], policy);
                r.r_drifted = nlr_particle_symmetric_radius_after_drift(j, P, policy);
                if(r.r_drifted < r.r) {r.r_drifted = r.r;}
                r.type = type;
            }
            r.j = j;
        }
        if(fault) {
            seg->rebuild_needed = 1;
            gizmo_request_controlled_stop(7740, "a particle kept in the neighbour index has a velocity that is not finite, "
                                          "so no search can bound where it is", __FILE__, __LINE__, __FUNCTION__);
            return 1;
        }
        const Kokkos::DefaultExecutionSpace raise_ex;
        {
            Kokkos::View<SidxRaiseRecord*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> dv(d_rec, (size_t) nk);
            if(rec_pinned) {
                Kokkos::View<const SidxRaiseRecord*, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> hv(rec, (size_t) nk);
                Kokkos::deep_copy(raise_ex, dv, hv);
            } else {
                Kokkos::View<const SidxRaiseRecord*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> hv(rec, (size_t) nk);
                Kokkos::deep_copy(raise_ex, dv, hv);
            }
        }
        Kokkos::parallel_for("sidx_raise_members", Kokkos::RangePolicy<>(raise_ex, 0, nk), KOKKOS_LAMBDA(int k) {
            const SidxRaiseRecord &r = d_rec[k];
            if(r.j < 0) {return;}
            const int slot = slot_of[r.j - source_base];
            if(slot < 0) {return;}
            if(r.type == SIDX_RAISE_LEFT_POOL) {pool[slot] = -1; return;}
            struct SidxRaise m;
            for(int d = 0; d < 3; d++) {m.u_min[d] = r.u_min[d]; m.u_max[d] = r.u_max[d];}
            /* the range must hold the member's motion in its tile's image frame as well (sidx_image_velocity_union) */
            if(shear_folds && m.u_min[0] <= m.u_max[0]) {sidx_image_velocity_union(m.u_min, m.u_max, shear_folds[2 * (size_t)slot], shear_folds[2 * (size_t)slot + 1]);}
            m.rho = r.rho; m.hmax = 0;
            for(int t = 0; t < TILE_NUM_PTYPES; t++) {m.hmax_by_type[t] = 0;}
            if(r.type >= 0) {
                /* the row holds the reaches themselves, which may fall; the bands only rise */
                rows[(size_t)slot * SIDX_ROW_WIDTH + 3] = r.r;
                rows[(size_t)slot * SIDX_ROW_WIDTH + 4] = r.r_drifted;
                m.hmax = r.r_drifted; m.hmax_by_type[r.type] = r.r_drifted;
            }
            sfc_tile_t *tile = &tiles[slot / TILE_TARGET_SIZE];
            /* A tile that already covers the member needs nothing above it either: whoever raised it is
             * raising its ancestors too, or they were covering it already. */
            if(!sidx_widen(tile, m)) {return;}
            if(refit) {return;}
            Kokkos::atomic_max(looseness, sidx_tile_looseness_atomic(tile));
            if(!walk_paths) {return;}
            for(int node = tile->bvh_leaf; node >= 0 && sidx_widen(&bvh[node], m); node = bvh[node].parent) {}
        });
        raise_ex.fence();
        if(gizmo_gpu_check_last_error("sidx_raise_members", nk)) {
            seg->rebuild_needed = 1;
            return 1;
        }
    }
    if(!walk_paths && !defer_bvh_sweep) {if(sidx_widen_all_levels(seg)) {return 1;}}
    if(refit) {
        /* a band that fell makes a tile's size floor smaller, so its looseness is taken again */
        double w = 0;
        try {
            Kokkos::parallel_reduce("sidx_refit_looseness", seg->ntiles,
                                    KOKKOS_LAMBDA(int t, double &x) {const double y = sidx_tile_looseness(tiles[t]); if(y > x) {x = y;}},
                                    Kokkos::Max<double>(w));
            if(gizmo_gpu_check_last_error("sidx_refit_looseness", seg->ntiles)) {
                seg->rebuild_needed = 1;
                return 1;
            }
        } catch(...) {
            try { Kokkos::fence("sidx_refit_looseness_recover"); }
            catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "sidx_raise_members: sidx_refit_looseness recovery fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            seg->rebuild_needed = 1;
            if(gizmo_controlled_stop_local_reason() == NULL) {
                gizmo_request_controlled_stop(90009001, "sidx_raise_members: sidx_refit_looseness failed",
                                              __FILE__, __LINE__, __FUNCTION__);
            }
            return 1;
        }
        *looseness = w;
    }
    return 0;
}

static void sidx_clear_pending_motion(void)
{
    if(g_step_sidx_pending_motion) {g_step_sidx_pending_motion->clear();}
}

/* Upload and apply already-computed SidxRaiseRecord[0..n) onto seg in bounded chunks.
 * When defer_bvh_sweep != 0, tile bounds are updated without ancestor path walks or a full
 * BVH sweep so a multi-chunk caller can issue one sidx_widen_all_levels(seg) at the end.
 * Returns 0 on success, 2 if device staging or kernel execution failed. */
static int sidx_apply_records(gpu_index_segment_t *seg, const SidxRaiseRecord *records, int n, int defer_bvh_sweep = 0, int src_is_pinned = 0)
{
    if(n <= 0 || !seg->valid) {return 0;}
    const int source_base = seg->source_base;
    const double touched_tiles = (n < seg->ntiles) ? (double) n : (double) seg->ntiles;
    const int walk_paths = !defer_bvh_sweep
                        && (touched_tiles * seg->nlevels <= SIDX_PATH_WALK_FACTOR * (double)(seg->ntiles + seg->bvh_nnodes));
    const int max_chunk = SIDX_RAISE_CHUNK;
    const int chunk = (n < max_chunk) ? n : max_chunk;
    if(!sidx_raise_ws_ensure(chunk)) {seg->rebuild_needed = 1; return 2;}
    SidxRaiseRecord *d_rec = g_sidx_raise_ws.d_rec;
    sfc_tile_t *tiles = seg->d_tiles;
    tile_bvh_node_t *bvh = seg->d_bvh;
    const int *slot_of = seg->d_slot_of;
    double *rows = seg->d_compact_xyzh;
    double *looseness = seg->looseness;
    const int *shear_folds = seg->d_shear_folds;
    int *pool = seg->d_pool;
    std::string fence_label, recover_label;
    try {
        fence_label.assign("sidx_raise_members");
        recover_label.assign("sidx_raise_members_recover");
    } catch(...) {
        seg->rebuild_needed = 1;
        sidx_clear_pending_motion();
        gizmo_request_controlled_stop(7711, "GPU neighbor-index motion staging could not allocate fence labels",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 2;
    }
    Kokkos::DefaultExecutionSpace exec;
    for(int k0 = 0; k0 < n; k0 += chunk) {
        const int nk = (n - k0 < chunk) ? n - k0 : chunk;
        try {
            if(k0 == 0) {GIZMO_GPU_ENSURE_ALL_FRESH();}
            if(src_is_pinned) {
                Kokkos::View<const SidxRaiseRecord*, GIZMO_KOKKOS_PINNED_HOST_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> hv(records + k0, (size_t) nk);
                Kokkos::View<SidxRaiseRecord*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> dv(d_rec, (size_t) nk);
                Kokkos::deep_copy(exec, dv, hv);
            } else if(!gizmo_gpu_copy_to_device_staged(d_rec, records + k0, (size_t) nk * sizeof(SidxRaiseRecord))) {
                seg->rebuild_needed = 1;
                return 2;
            }
            Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace> pol(exec, 0, nk);
            Kokkos::parallel_for("sidx_raise_members", pol, KOKKOS_LAMBDA(int k) {
                const SidxRaiseRecord &r = d_rec[k];
                if(r.j < 0) {return;}
                const int slot = slot_of[r.j - source_base];
                if(slot < 0) {return;}
                if(r.type == SIDX_RAISE_LEFT_POOL) {Kokkos::atomic_store(&pool[slot], -1); return;}
                struct SidxRaise m;
                for(int d = 0; d < 3; d++) {m.u_min[d] = r.u_min[d]; m.u_max[d] = r.u_max[d];}
                if(shear_folds && m.u_min[0] <= m.u_max[0]) {sidx_image_velocity_union(m.u_min, m.u_max, shear_folds[2 * (size_t)slot], shear_folds[2 * (size_t)slot + 1]);}
                m.rho = r.rho; m.hmax = 0;
                for(int t = 0; t < TILE_NUM_PTYPES; t++) {m.hmax_by_type[t] = 0;}
                if(r.type >= 0) {
                    rows[(size_t)slot * SIDX_ROW_WIDTH + 3] = r.r;
                    rows[(size_t)slot * SIDX_ROW_WIDTH + 4] = r.r_drifted;
                    m.hmax = r.r_drifted; m.hmax_by_type[r.type] = r.r_drifted;
                }
                sfc_tile_t *tile = &tiles[slot / TILE_TARGET_SIZE];
                if(!sidx_widen(tile, m)) {return;}
                Kokkos::atomic_max(looseness, sidx_tile_looseness_atomic(tile));
                if(!walk_paths) {return;}
                for(int node = tile->bvh_leaf; node >= 0 && sidx_widen(&bvh[node], m); node = bvh[node].parent) {}
            });
            /* Only fence between chunks when reusing the single d_rec buffer for a subsequent chunk, or at the end when not deferring. */
            if(k0 + chunk < n || !defer_bvh_sweep) {
                exec.fence(fence_label);
                if(gizmo_gpu_check_last_error("sidx_raise_members", nk) != 0) {
                    seg->rebuild_needed = 1;
                    return 2;
                }
            }
        } catch(...) {
            try { exec.fence(recover_label); }
            catch(...) {
                gizmo_fatal_fast_exit(7711, "sidx_apply_records: recovery fence failed after Kokkos exception");
            }
            seg->rebuild_needed = 1;
            sidx_clear_pending_motion();
            gizmo_request_controlled_stop(7711, "GPU neighbor-index motion staging raised a device exception",
                                          __FILE__, __LINE__, __FUNCTION__);
            return 2;
        }
    }
    if(!walk_paths && !defer_bvh_sweep && sidx_widen_all_levels(seg) != 0) {
        seg->rebuild_needed = 1;
        return 2;
    }
    return 0;
}

static int sidx_flush_pending_motion(gpu_spatial_index_t *idx, int defer_bvh_sweep = 0)
{
    if(idx != &g_step_sidx || !g_step_sidx_pending_motion || g_step_sidx_pending_motion->empty()) {return 0;}
    gpu_index_segment_t *seg = &idx->owned;
    if(!seg->valid || seg->rebuild_needed) {g_step_sidx_pending_motion->clear(); return 0;}
    const int rc = sidx_apply_records(seg, g_step_sidx_pending_motion->data(), (int) g_step_sidx_pending_motion->size(), defer_bvh_sweep);
    g_step_sidx_pending_motion->clear();
    return rc;
}

/* Shared motion-record preparation (SSOT for both bulk and queued motion raises).
 * Only current pool members are staged here; particles that actually leave the pool
 * are retired through gpu_sidx_notify_member_lost -> GPU_DIRTY_FIELD_ALL -> sidx_raise_members,
 * so non-gas (star/DM) kick batches never stage dummy retirement records or trigger BVH sweeps.
 * Returns 1 if the particle's velocity is non-finite (caller stops), 0 otherwise. */
static inline int sidx_motion_index_valid(int j, int source_base, int source_end, int type_bitmask)
{
    if(j < source_base || j >= source_end) {return 0;}
    const int type = (int) P[j].Type;
    if(type < 0 || type >= TILE_NUM_PTYPES || !((1 << type) & type_bitmask)) {return 0;}
    return sfc_pool_member(&P[j], type_bitmask) ? 1 : 0;
}

static inline int sidx_prepare_motion_record(SidxRaiseRecord &r, int j,
                                             int source_base, int source_end, int type_bitmask)
{
    r.j = -1; r.type = -1; r.r = 0; r.r_drifted = 0; r.rho = 0;
    for(int d = 0; d < 3; d++) {r.u_min[d] = MAX_REAL_NUMBER; r.u_max[d] = -MAX_REAL_NUMBER;}
    if(!sidx_motion_index_valid(j, source_base, source_end, type_bitmask)) {return 0;}
    if(sfc_member_motion_range(j, P, CellP, r.u_min, r.u_max, &r.rho)) {return 1;}
    r.j = j;
    return 0;
}

/* The kept gas index follows the velocities of its members: particles idx_host[0..n) (host indices)
 * just had their velocity changed.  Called after the kick of the active set, and by every other writer
 * of a particle's velocity through gizmo_motion_bound_raise.  Motion bounds are captured immediately on
 * the host (preserving peak velocities and non-finite checks) and uploaded in one batch only if the gas
 * index is later queried by a GPU neighbour-list build. */
void gpu_step_sidx_raise_motion(const int *idx_host, int n)
{
    gpu_spatial_index_t *idx = &g_step_sidx;
    gpu_index_segment_t *seg = &idx->owned;
    if(!seg->valid || seg->rebuild_needed || seg->owned_epoch_when_built != g_sidx_owned_epoch || n <= 0 || !idx_host) {return;}
    const int source_base = seg->source_base, source_end = seg->source_base + seg->source_count;
    const int type_bitmask = idx->cache_tbm;

    /* Count actual kept-index members before sizing bulk upload or BVH-sweep cost so large
     * star/DM-only kick batches do zero GPU staging and zero sweeps. Mixed batches compact
     * valid indices in bounded chunks (<= SIDX_RAISE_CHUNK) without allocating O(n_valid) scratch. */
    int n_valid = 0;
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) reduction(+:n_valid) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n))
#endif
    for(int k = 0; k < n; k++) {
        n_valid += sidx_motion_index_valid(idx_host[k], source_base, source_end, type_bitmask);
    }
    if(n_valid <= 0) {return;}

    auto validate_and_rebuild = [&]() {
        int fault = 0;
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(|:fault) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n))
#endif
        for(int k = 0; k < n; k++) {
            SidxRaiseRecord r_chk;
            fault |= sidx_prepare_motion_record(r_chk, idx_host[k], source_base, source_end, type_bitmask);
        }
        seg->rebuild_needed = 1;
        sidx_clear_pending_motion();
        if(fault) {
            gizmo_request_controlled_stop(7740, "a particle kept in the neighbour index has a velocity that is not finite, "
                                          "so no search can bound where it is", __FILE__, __LINE__, __FUNCTION__);
        }
    };

    /* When a large fraction of the kept segment moves in a single kick batch, rebuilding
     * the index on the next query is cheaper than staging and raising per-member motion
     * bounds; still validate finiteness so controlled stop 7740 is never skipped.
     * On coherent/in-place particle storage (e.g. GB200 NVLink-C2C), >=25% wins cleanly;
     * on discrete-HBM host-preferred storage, a full rebuild streams all N positions over
     * host interconnect, so require >=75% moved before discarding the kept index. */
    const long long rebuild_num = gizmo_particle_storage_device_reads_in_place() ? 1LL : 3LL;
    if(seg->source_count >= 16384 && (long long) n_valid * 4LL >= (long long) seg->source_count * rebuild_num) {
        validate_and_rebuild();
        return;
    }

    if(!g_step_sidx_pending_motion) {
        g_step_sidx_pending_motion = new (std::nothrow) std::vector<SidxRaiseRecord>();
        if(!g_step_sidx_pending_motion) {validate_and_rebuild(); return;}
    }
    const int chunk_max = (n_valid < SIDX_RAISE_CHUNK) ? n_valid : SIDX_RAISE_CHUNK;
    const size_t total_expected = g_step_sidx_pending_motion->size() + (size_t) n_valid;
    /* Bulk fast path (total_expected >= SIDX_PENDING_MOTION_CAP): flush any queued pending
     * records first (which may grow g_sidx_raise_ws), then size g_sidx_raise_ws (~20 MiB max
     * device + ~20 MiB pinned host) and stream valid records in bounded chunks. Use the
     * touched-tiles vs BVH-size cost model to choose between per-chunk ancestor walks and a
     * deferred full-BVH sweep so a small spill over the pending cap never sweeps the whole BVH. */
    if(total_expected >= SIDX_PENDING_MOTION_CAP) {
        std::string bulk_pre_label, bulk_reuse_label, bulk_done_label, bulk_recover_label;
        try {
            bulk_pre_label.assign("sidx_raise_bulk_pre");
            bulk_reuse_label.assign("sidx_raise_bulk_reuse");
            bulk_done_label.assign("sidx_raise_bulk_done");
            bulk_recover_label.assign("sidx_raise_bulk_recover");
        } catch(...) {
            seg->rebuild_needed = 1;
            sidx_clear_pending_motion();
            gizmo_request_controlled_stop(7711, "GPU neighbor-index bulk motion could not allocate fence labels",
                                          __FILE__, __LINE__, __FUNCTION__);
            return;
        }
        try {
            GIZMO_GPU_ENSURE_ALL_FRESH();
        } catch(...) {
            try { Kokkos::fence(bulk_recover_label); }
            catch(...) {
                gizmo_fatal_fast_exit(7711, "gpu_step_sidx_raise_motion: recovery fence failed after All sync exception");
            }
            seg->rebuild_needed = 1;
            sidx_clear_pending_motion();
            gizmo_request_controlled_stop(7711, "GPU neighbor-index bulk motion raised an All-mirror sync exception",
                                          __FILE__, __LINE__, __FUNCTION__);
            return;
        }
        const double touched_tiles = (total_expected < (size_t) seg->ntiles) ? (double) total_expected : (double) seg->ntiles;
        const int use_bvh_sweep = (touched_tiles * seg->nlevels > SIDX_PATH_WALK_FACTOR * (double)(seg->ntiles + seg->bvh_nnodes)) ? 1 : 0;
        auto checked_bulk_fence = [&](const std::string &label, int count) -> int {
            try {
                Kokkos::fence(label);
            } catch(...) {
                try { Kokkos::fence(bulk_recover_label); }
                catch(...) {
                    gizmo_fatal_fast_exit(7711, "gpu_step_sidx_raise_motion: recovery fence failed after Kokkos exception");
                }
                seg->rebuild_needed = 1;
                sidx_clear_pending_motion();
                gizmo_request_controlled_stop(7711, "GPU neighbor-index bulk motion fence raised a device exception",
                                              __FILE__, __LINE__, __FUNCTION__);
                return 1;
            }
            if(gizmo_gpu_check_last_error("sidx_raise_members", count) != 0) {seg->rebuild_needed = 1; return 1;}
            return 0;
        };
        if(!g_step_sidx_pending_motion->empty()) {
            if(sidx_flush_pending_motion(idx, /*defer_bvh_sweep=*/use_bvh_sweep) != 0) {
                if(!gizmo_controlled_stop_local_reason()) {validate_and_rebuild();}
                return;
            }
            if(use_bvh_sweep && checked_bulk_fence(bulk_pre_label, chunk_max) != 0) {
                if(!gizmo_controlled_stop_local_reason()) {validate_and_rebuild();}
                return;
            }
        }
        if(!sidx_raise_ws_ensure(chunk_max)) {
            validate_and_rebuild();
            return;
        }
        SidxRaiseRecord *h_rec = g_sidx_raise_ws.h_rec;
        const int h_pinned = g_sidx_raise_ws.h_pinned;
        std::vector<int> chunk_idx;
        if(n_valid < n) {
            try { chunk_idx.resize((size_t) chunk_max); }
            catch(const std::bad_alloc &) { std::vector<int>().swap(chunk_idx); }
        }
        int any_applied = 0;
        int pos = 0;
        while(pos < n) {
            if(any_applied && use_bvh_sweep && checked_bulk_fence(bulk_reuse_label, chunk_max) != 0) {
                if(!gizmo_controlled_stop_local_reason()) {validate_and_rebuild();}
                return;
            }
            int nc = 0;
            int fault = 0;
            if(n_valid == n) {
                nc = (n - pos < chunk_max) ? (n - pos) : chunk_max;
                const int base = pos;
                pos += nc;
#ifdef _OPENMP
                #pragma omp parallel for schedule(static) reduction(|:fault) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) nc))
#endif
                for(int k = 0; k < nc; k++) {
                    fault |= sidx_prepare_motion_record(h_rec[k], idx_host[base + k], source_base, source_end, type_bitmask);
                }
            } else if(!chunk_idx.empty()) {
                int *cptr = chunk_idx.data();
                while(pos < n && nc < chunk_max) {
                    const int j = idx_host[pos++];
                    if(sidx_motion_index_valid(j, source_base, source_end, type_bitmask)) {
                        cptr[nc++] = j;
                    }
                }
                if(nc <= 0) {break;}
#ifdef _OPENMP
                #pragma omp parallel for schedule(static) reduction(|:fault) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) nc))
#endif
                for(int k = 0; k < nc; k++) {
                    fault |= sidx_prepare_motion_record(h_rec[k], cptr[k], source_base, source_end, type_bitmask);
                }
            } else {
                while(pos < n && nc < chunk_max) {
                    const int j = idx_host[pos++];
                    if(sidx_motion_index_valid(j, source_base, source_end, type_bitmask)) {
                        fault |= sidx_prepare_motion_record(h_rec[nc++], j, source_base, source_end, type_bitmask);
                    }
                }
                if(nc <= 0) {break;}
            }
            if(fault) {
                seg->rebuild_needed = 1;
                sidx_clear_pending_motion();
                gizmo_request_controlled_stop(7740, "a particle kept in the neighbour index has a velocity that is not finite, "
                                              "so no search can bound where it is", __FILE__, __LINE__, __FUNCTION__);
                return;
            }
            if(sidx_apply_records(seg, h_rec, nc, /*defer_bvh_sweep=*/use_bvh_sweep, h_pinned) != 0) {
                if(!gizmo_controlled_stop_local_reason()) {validate_and_rebuild();}
                return;
            }
            any_applied = 1;
        }
        if(any_applied && use_bvh_sweep && checked_bulk_fence(bulk_done_label, n_valid) != 0) {return;}
        if(any_applied && use_bvh_sweep && sidx_widen_all_levels(seg) != 0) {seg->rebuild_needed = 1;}
        return;
    }

    std::vector<SidxRaiseRecord> tmp;
    try {tmp.resize((size_t) chunk_max);} catch(const std::bad_alloc &) {validate_and_rebuild(); return;}
    int fault = 0;
    int nc = 0;
    if(n_valid == n) {
        nc = n_valid;
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(|:fault) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) nc))
#endif
        for(int k = 0; k < nc; k++) {
            fault |= sidx_prepare_motion_record(tmp[(size_t) k], idx_host[k], source_base, source_end, type_bitmask);
        }
    } else {
        std::vector<int> chunk_idx;
        try { chunk_idx.reserve((size_t) chunk_max); }
        catch(const std::bad_alloc &) { std::vector<int>().swap(chunk_idx); }
        if(chunk_idx.capacity() >= (size_t) chunk_max) {
            for(int k = 0; k < n && nc < chunk_max; k++) {
                const int j = idx_host[k];
                if(sidx_motion_index_valid(j, source_base, source_end, type_bitmask)) {
                    chunk_idx.push_back(j);
                    nc++;
                }
            }
            const int *cptr = chunk_idx.data();
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) reduction(|:fault) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) nc))
#endif
            for(int k = 0; k < nc; k++) {
                fault |= sidx_prepare_motion_record(tmp[(size_t) k], cptr[k], source_base, source_end, type_bitmask);
            }
        } else {
            for(int k = 0; k < n && nc < chunk_max; k++) {
                const int j = idx_host[k];
                if(sidx_motion_index_valid(j, source_base, source_end, type_bitmask)) {
                    fault |= sidx_prepare_motion_record(tmp[(size_t) nc++], j, source_base, source_end, type_bitmask);
                }
            }
        }
    }
    if(fault) {
        seg->rebuild_needed = 1;
        sidx_clear_pending_motion();
        gizmo_request_controlled_stop(7740, "a particle kept in the neighbour index has a velocity that is not finite, "
                                      "so no search can bound where it is", __FILE__, __LINE__, __FUNCTION__);
        return;
    }
    try {
        for(int k = 0; k < nc; k++) {
            if(tmp[(size_t) k].j >= 0) {g_step_sidx_pending_motion->push_back(tmp[(size_t) k]);}
        }
    } catch(const std::bad_alloc &) {
        seg->rebuild_needed = 1;
        sidx_clear_pending_motion();
        return;
    }
}

/* Per-call state for streamed chunked motion updates (e.g. mechfb fallback): stays on
 * direct ancestor walks while cumulative kicked count fits the path-walk cost model, and
 * switches to deferred single-sweep BVH propagation once the cumulative count exceeds it. */
static long long s_motion_chunk_total = 0;
static int       s_motion_chunk_needs_sweep = 0;

void gpu_step_sidx_raise_motion_chunk(const int *idx_host, int n)
{
    gpu_spatial_index_t *idx = &g_step_sidx;
    if(!idx->owned.valid || idx->owned.rebuild_needed || n <= 0 || !idx_host) {return;}
    GIZMO_GPU_ENSURE_ALL_FRESH();
    const gpu_index_segment_t *seg = &idx->owned;
    s_motion_chunk_total += (long long) n;
    const double touched_tiles = (s_motion_chunk_total < (long long) seg->ntiles)
                                     ? (double) s_motion_chunk_total : (double) seg->ntiles;
    const int use_walk = !s_motion_chunk_needs_sweep
                      && (touched_tiles * (double) seg->nlevels <= SIDX_PATH_WALK_FACTOR * (double)(seg->ntiles + seg->bvh_nnodes));
    if(!use_walk) {s_motion_chunk_needs_sweep = 1;}
    sidx_raise_members(idx, idx_host, n, SIDX_RAISE_MOTION, /*defer_bvh_sweep=*/use_walk ? 0 : 1);
}

void gpu_step_sidx_finish_motion_raise(void)
{
    gpu_spatial_index_t *idx = &g_step_sidx;
    const int do_sweep = s_motion_chunk_needs_sweep;
    s_motion_chunk_total = 0;
    s_motion_chunk_needs_sweep = 0;
    if(!do_sweep || !idx->owned.valid || idx->owned.rebuild_needed) {return;}
    (void) sidx_widen_all_levels(&idx->owned);
}

/* Hand back a list with no pairs, after a stop has already been requested.  It
 * requests nothing itself, so the first error stays the one reported.  d_active
 * may be left null: the runner reads that as "a stop is pending, return". */
static void ngl_leave_csr_empty(gpu_neighbor_list_t *gnl, int num_active)
{
    /* The row offsets are what makes the empty list readable: every consumer walks
     * offsets[aa]..offsets[aa+1] unconditionally, and only reaches the neighbour
     * array when total_pairs > 0. So when the build fails before the offsets exist,
     * this allocates them here rather than handing back a null row index. The
     * request is (num_active+1) 8-byte slots -- orders of magnitude below the walk
     * scratchpad and the pair list whose failure brings us here -- so it is served
     * from what those releases just returned. Should even that fail, the consumer
     * reads a null row index and dies where it would have died anyway; there is no
     * smaller allocation left to fall back to. */
    if(!gnl->offsets) {
        gnl->offsets = (int64_t *) ngl_alloc_shared((size_t)(num_active + 1) * sizeof(int64_t),
                                                    "ngl_pairs_offsets");
    }
    if(gnl->offsets) {for(int aa = 0; aa <= num_active; aa++) {gnl->offsets[aa] = 0;}}
    gnl->total_pairs = 0;
}

/* Hand back the empty list under a controlled stop this call requests itself, its message formatted
 * from fmt.  The first stop requested stays the one reported. */
static void ngl_stop_empty(gpu_neighbor_list_t *gnl, int num_active, int code, int line, const char *fmt, ...)
{
    char msg[400];
    va_list args;
    va_start(args, fmt);
    vsnprintf(msg, sizeof(msg), fmt, args);
    va_end(args);
    gizmo_request_controlled_stop(code, msg, __FILE__, line, "gpu_ngb_list_build");
    ngl_leave_csr_empty(gnl, num_active);
}

/* The per-active and per-pair arrays are the largest transients this loop asks for --
 * the walk scratchpad alone is 512 int slots per active particle. When one cannot be
 * had, the node is out of memory at the size this loop needs. Release the transients,
 * leave a VALID EMPTY list (every active with zero neighbours) so that whatever runs
 * between here and the stop draining walks nothing rather than reading a half-built
 * list, and name the buffer that could not be had. */
static void ngl_shared_pool_release(void *p, bool unfenced = false);

static void ngl_build_leave_empty(gpu_neighbor_list_t *gnl, int num_active,
                                  double *d_radii, double *d_source_pos,
                                  int *d_scratch, int *d_counts,
                                  const char *what, size_t bytes)
{
    if(d_counts)     {gizmo_gpu_free_device(d_counts);}
    if(d_scratch)    {gizmo_gpu_free_device(d_scratch);}
    if(d_source_pos) {ngl_shared_pool_release(d_source_pos, false);}
    if(d_radii)      {ngl_shared_pool_release(d_radii, false);}
    ngl_leave_csr_empty(gnl, num_active);
    char msg[256];
    snprintf(msg, sizeof(msg),
             "gpu_ngb_list_build: could not allocate %s (%.1f MB) for %d active particles; "
             "neighbour list left empty",
             what, (double) bytes / (1024.0 * 1024.0), num_active);
    gizmo_request_controlled_stop(7711, msg, __FILE__, __LINE__, __FUNCTION__);
}

/* Keep, in each row, exactly the candidates the loop's pair test accepts: a member of the list's types
 * within R_i of query aa for ONEWAY, within max(R_i, j_radius_scale * r_j) for
 * SYMMETRIC, r_j being the member's reach under the loop's radius policy.  Every candidate must already
 * be current.  Candidates from first_exact on (the imported particles) were found by an exact search, so
 * they are kept as they are.  Rows keep their order and their members' order.  The compaction runs in
 * place in the host copy `ngb`: each row is trimmed on its own, then the kept prefixes move down in row
 * order, which never overwrites a row that has not moved yet; the result replaces the front of the device
 * list. */
static void ngl_trim_rows_to_exact(gpu_neighbor_list_t *gnl, std::vector<int> &ngb, int num_active,
                                   const double *q_pos, const double *q_radius, double radius_factor,
                                   int search_mode, int type_bitmask, mode_b_radius_policy_t radius_policy,
                                   double j_radius_scale, const struct particle_data *Pp, int first_exact)
{
    int64_t *off = gnl->offsets;
    std::vector<int64_t> kept((size_t)num_active);
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 64)
#endif
    for(int aa = 0; aa < num_active; aa++) {
        const double R = q_radius[aa] * radius_factor;
        int64_t w = off[aa];
        for(int64_t n = off[aa]; n < off[aa + 1]; n++) {
            const int j = ngb[(size_t)n];
            if(j >= first_exact) {ngb[(size_t)w++] = j; continue;}
            const struct particle_data &pj = Pp[j];
            if(!((1 << pj.Type) & type_bitmask)) {continue;}
            const double h_j = (search_mode == NGB_SEARCH_ONEWAY) ? 0.0
                             : nlr_particle_symmetric_radius(pj, radius_policy) * j_radius_scale;
            if(!gx_pair_accept_wrap_and_test(q_pos[aa*3+0] - (double)pj.Pos[0], q_pos[aa*3+1] - (double)pj.Pos[1],
                                             q_pos[aa*3+2] - (double)pj.Pos[2], R, h_j, search_mode)) {continue;}
            ngb[(size_t)w++] = j;
        }
        kept[aa] = w - off[aa];
    }
    int64_t total = 0;
    for(int aa = 0; aa < num_active; aa++) {
        const int64_t start = off[aa];
        off[aa] = total;
        if(total != start && kept[aa] > 0) {memmove(&ngb[(size_t)total], &ngb[(size_t)start], (size_t)kept[aa] * sizeof(int));}
        total += kept[aa];
    }
    off[num_active] = total;
    gnl->total_pairs = total;
    if(total > 0) {
        Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h(ngb.data(), (size_t)total);
        Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> d(gnl->neighbors, (size_t)total);
        Kokkos::deep_copy(d, h);
    }
}

/* What a walk reads of one segment, and the frame it reads it in.  root < 0: the walk skips it. */
struct SidxSegmentView {
    const double *rows;
    const sfc_tile_t *tiles;
    int ntiles;
    const int *pool;
    const tile_bvh_node_t *bvh;
    int root;
    struct sfc_walk_frame frame;
};

static struct SidxSegmentView sidx_segment_view(const gpu_index_segment_t &seg, const struct sfc_walk_frame &frame, int walk)
{
    struct SidxSegmentView v;
    v.rows = seg.d_compact_xyzh; v.tiles = seg.d_tiles; v.ntiles = seg.ntiles; v.pool = seg.d_pool; v.bvh = seg.d_bvh;
    v.root = (walk && seg.valid) ? seg.bvh_root : -1;
    v.frame = frame;
    return v;
}

/* The one search of an index: the owned segment, then the ghost segment, each in its own frame, into one
 * output.  Returns the TRUE number of neighbours; stores at most `capacity` of them, the owned ones first
 * (the ghost search stores after them, into what capacity they left), so a list whose true count exceeds
 * the capacity is re-searched in the same order into a larger output. */
KOKKOS_INLINE_FUNCTION
int sidx_search_segments(const struct SidxSegmentView &own, const struct SidxSegmentView &ghost,
                         const double pos[3], double h, double j_radius_scale, int search_mode,
                         int *store, int capacity, size_t out_stride = 1)
{
    const int n_own = (own.root < 0) ? 0
                    : search_neighbors_sfc_gpu(own.rows, pos, h, j_radius_scale, own.tiles, own.ntiles, own.pool,
                                               search_mode, own.bvh, own.root, own.frame, store, capacity,
                                               nullptr, nullptr, nullptr, nullptr, nullptr, ((1u << 6) - 1u), out_stride);
    const int stored = (n_own < capacity) ? n_own : capacity;
    int *ghost_store = (store && stored < capacity) ? (store + (size_t)stored * out_stride) : nullptr;
    const int rem_cap = (store && stored < capacity) ? (capacity - stored) : 0;
    const int n_ghost = (ghost.root < 0) ? 0
                      : search_neighbors_sfc_gpu(ghost.rows, pos, h, j_radius_scale, ghost.tiles, ghost.ntiles, ghost.pool,
                                                 search_mode, ghost.bvh, ghost.root, ghost.frame,
                                                 ghost_store, rem_cap,
                                                 nullptr, nullptr, nullptr, nullptr, nullptr, ((1u << 6) - 1u), out_stride);
    return n_own + n_ghost;
}

/* The same search with several lanes per query.  Each query is one row of a team (a team holds several queries, so
 * a block stays full whatever the lanes per query); the row's lanes all walk the tile index the same way (the walk is
 * deterministic, so they visit the same tiles in the same order), divide each tile's members, and a prefix sum over
 * the row places the accepted ones at the positions the one-lane walk would give them, so the list is identical, order
 * included.  This is the second level of parallelism for a call with fewer queries than lanes: one lane per query
 * leaves most of the device idle on mid-size steps.  Nothing passes between the row's lanes but the prefix sum, so the
 * form needs no synchronisation beyond what Kokkos guarantees for a vector-level scan on every backend. */
template <class Member>
struct TileCandidateStoreTeam {
    const Member &team;
    const double *rows;
    const double *pos_i;
    double h_i, h2_i, j_radius_scale;
    const sfc_tile_t *tiles;
    const int *pool;
    int search_mode;
    struct sfc_walk_frame frame;
    int *store_neighbors;
    int max_store;
    int count;
    size_t out_stride;

    KOKKOS_INLINE_FUNCTION
    void operator()(int tile_idx)
    {
        const sfc_tile_t *tile = &tiles[tile_idx];
        const int base = count;
        int added = 0;
        /* One vector prefix sum over the tile's members, its body testing each member: a member is stored at the count of the
           accepted members before it, as the one-lane walk stores it.  The sum may call its body more than once per member
           (it computes the same test each time); nothing passes between lanes but the sum itself. */
        Kokkos::parallel_scan(Kokkos::ThreadVectorRange(team, tile->count), [&](const int s, int &before, const bool final) {
            const int j = tile_member_accepted(rows, pos_i, h_i, h2_i, j_radius_scale, tile, pool, s, search_mode, frame,
                                               nullptr, (1u << 6) - 1u);
            if(j >= 0)
            {
                if(final && store_neighbors && base + before < max_store) {store_neighbors[(size_t)(base + before) * out_stride] = j;}
                before++;
            }
        }, added);
        count = base + added;
    }
};

template <class Member>
KOKKOS_INLINE_FUNCTION
int sidx_search_segment_team(const Member &team, const struct SidxSegmentView &seg, const double pos[3], double h,
                             double j_radius_scale, int search_mode, int *store, int capacity, size_t out_stride = 1)
{
    if(seg.root < 0) return 0;
    TileCandidateStoreTeam<Member> visit{team, seg.rows, pos, h, h * h, j_radius_scale, seg.tiles, seg.pool, search_mode,
                                         seg.frame, store, capacity, 0, out_stride};
    bvh_walk_tiles(pos, h, j_radius_scale, search_mode, seg.bvh, seg.root, nullptr, (1u << 6) - 1u, nullptr, nullptr,
                   visit, seg.frame);
    return visit.count;
}

/* sidx_search_segments with a row of lanes per query: the owned segment, then the ghost segment, as the one-lane form. */
template <class Member>
KOKKOS_INLINE_FUNCTION
int sidx_search_segments_team(const Member &team, const struct SidxSegmentView &own, const struct SidxSegmentView &ghost,
                              const double pos[3], double h, double j_radius_scale, int search_mode, int *store, int capacity,
                              size_t out_stride = 1)
{
    const int n_own = sidx_search_segment_team(team, own, pos, h, j_radius_scale, search_mode, store, capacity, out_stride);
    const int stored = (n_own < capacity) ? n_own : capacity;
    int *ghost_store = (store && stored < capacity) ? (store + (size_t)stored * out_stride) : nullptr;
    const int rem_cap = (store && stored < capacity) ? (capacity - stored) : 0;
    const int n_ghost = sidx_search_segment_team(team, ghost, pos, h, j_radius_scale, search_mode, ghost_store, rem_cap, out_stride);
    return n_own + n_ghost;
}

/* Lanes per query for the fused neighbour-list walk: as many as the device has lanes to spare for this many
 * queries (a power of two), at most 32 (a vector width every GPU backend supports); 1 -- the one-lane walk -- on a
 * host backend or when the queries alone fill the device. */
static int ngl_walk_lanes_per_query(int num_active)
{
    if(gizmo_gpu_default_space_is_host() || num_active <= 0) {return 1;}
    const long long spare = (long long) gizmo_gpu_lane_count() / (long long) num_active;
    int w = 1;
    while(2 * w <= 32 && 2 * w <= spare) {w *= 2;}
    return w;
}

/* Internal list-builder implementation; max_pairs/fit_sources bound is used by batched group search. */
static void ngl_build_impl(struct particle_data *P_shared, int num_total, int *active_indices_host, int num_active,
                           int search_mode, int type_bitmask, gpu_neighbor_list_t *gnl, gpu_spatial_index_t *cached_idx,
                           double search_radius_factor, const double *search_radii_host, const double *source_positions_host,
                           const char *caller_label, double j_kernel_radius_scale, mode_b_radius_policy_t radius_policy,
                           int64_t max_pairs, int *fit_sources, bool raw_query_kernel_radius = false);
/* =========================================================================
 * Persistent device scratch/query pool for ngl_build_impl() (GPU NGL builds).
 *
 * Eliminates per-call cudaMalloc/cudaFree (>32 MiB device_cache ceiling) for
 * d_scratch, d_counts, d_radii, and d_source_pos across repeated sub-step NGL
 * builds (turb256, FIF, STARFORGE, m13). Strictly capped at <= 262,144 active
 * rows (~521 MiB/rank max) and guarded by gizmo_device_has_room(..., 0.35) +
 * an in_use borrow guard so OOM trim never reclaims live buffers. Larger full-
 * step spikes fall back transparently to transient device allocation.
 * ========================================================================= */
namespace {

static constexpr size_t NGL_SCRATCH_POOL_MAX_ACTIVE = 1048576ULL;
static inline size_t ngl_scratch_pool_max_active(void) { return NGL_SCRATCH_POOL_MAX_ACTIVE; }
static constexpr int NGL_SCRATCH_STRIDE = 128;
static const std::string g_ngl_pool_fence_lbl("ngl_scratch_pool_trim");

struct NglBuildScratchPool {
    int    *scratch     = nullptr;
    size_t  scratch_cap = 0;   /* ints */
    int    *counts      = nullptr;
    size_t  counts_cap  = 0;   /* ints */
    double *radii       = nullptr;
    size_t  radii_cap   = 0;   /* doubles */
    double *src_pos     = nullptr;
    size_t  src_pos_cap = 0;   /* doubles */
    /* GPU-native lazy-drift + exact-trim scratch buffers (eliminates host D2H/H2D CSR bounces). */
    unsigned int *drift_seen     = nullptr;
    size_t        drift_seen_cap = 0;
    unsigned int  drift_seen_gen = 0;
    int          *drift_behind     = nullptr;
    size_t        drift_behind_cap = 0;
    int          *drift_cnt        = nullptr;
    int64_t      *trim_kept        = nullptr;
    size_t        trim_kept_cap    = 0;
    unsigned char *trim_keep       = nullptr;
    size_t         trim_keep_cap   = 0;
    std::vector<int> drift_behind_host;
    int     query_in_use      = 0;
    int     scratch_in_use    = 0;
    int     drift_in_use      = 0;
    int     drift_host_in_use = 0;
    int     trim_in_use       = 0;
    int     acquiring         = 0;
    int     closed            = 0;
};

static NglBuildScratchPool g_ngl_scratch_pool;

static void ngl_scratch_pool_free_scratch_unfenced(void)
{
    if(g_ngl_scratch_pool.scratch) {gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.scratch); g_ngl_scratch_pool.scratch = nullptr; g_ngl_scratch_pool.scratch_cap = 0;}
    if(g_ngl_scratch_pool.counts)  {gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.counts);  g_ngl_scratch_pool.counts  = nullptr; g_ngl_scratch_pool.counts_cap  = 0;}
}

static void ngl_scratch_pool_free_query_unfenced(void)
{
    if(g_ngl_scratch_pool.src_pos) {gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.src_pos); g_ngl_scratch_pool.src_pos = nullptr; g_ngl_scratch_pool.src_pos_cap = 0;}
    if(g_ngl_scratch_pool.radii)   {gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.radii);   g_ngl_scratch_pool.radii   = nullptr; g_ngl_scratch_pool.radii_cap   = 0;}
}

static void ngl_scratch_pool_free_drift_unfenced(void)
{
    if(g_ngl_scratch_pool.drift_seen)   {gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.drift_seen);   g_ngl_scratch_pool.drift_seen   = nullptr; g_ngl_scratch_pool.drift_seen_cap   = 0; g_ngl_scratch_pool.drift_seen_gen = 0;}
    if(g_ngl_scratch_pool.drift_behind) {gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.drift_behind); g_ngl_scratch_pool.drift_behind = nullptr; g_ngl_scratch_pool.drift_behind_cap = 0;}
    if(g_ngl_scratch_pool.drift_cnt)    {gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.drift_cnt);    g_ngl_scratch_pool.drift_cnt    = nullptr;}
}

static void ngl_scratch_pool_free_trim_unfenced(void)
{
    if(g_ngl_scratch_pool.trim_kept)    {gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.trim_kept);    g_ngl_scratch_pool.trim_kept    = nullptr; g_ngl_scratch_pool.trim_kept_cap    = 0;}
    if(g_ngl_scratch_pool.trim_keep)    {gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.trim_keep);    g_ngl_scratch_pool.trim_keep    = nullptr; g_ngl_scratch_pool.trim_keep_cap    = 0;}
}

static void ngl_scratch_pool_free_unfenced(void)
{
    ngl_scratch_pool_free_scratch_unfenced();
    ngl_scratch_pool_free_query_unfenced();
    ngl_scratch_pool_free_drift_unfenced();
    std::vector<int>().swap(g_ngl_scratch_pool.drift_behind_host);
    ngl_scratch_pool_free_trim_unfenced();
}

static bool ngl_scratch_pool_ensure_query(size_t na, double **radii_out, double **src_pos_out)
{
    const size_t max_active = ngl_scratch_pool_max_active();
    if(g_ngl_scratch_pool.closed || g_ngl_scratch_pool.query_in_use || na == 0 || na > max_active) {return false;}
    struct AcqGuard {
        int &f;
        explicit AcqGuard(int &flag) : f(flag) {f = 1;}
        ~AcqGuard() {f = 0;}
    } acq(g_ngl_scratch_pool.acquiring);

    const size_t want_r = na;
    const size_t want_p = na * 3ULL;
    size_t add_bytes = 0;
    size_t grow_r = g_ngl_scratch_pool.radii_cap;
    size_t grow_p = g_ngl_scratch_pool.src_pos_cap;
    if(want_r > grow_r || !g_ngl_scratch_pool.radii) {
        grow_r = (grow_r > 0 && want_r < grow_r * 2) ? (grow_r * 2) : want_r;
        if(grow_r > max_active) {grow_r = max_active;}
        add_bytes += grow_r * sizeof(double);
    }
    if(want_p > grow_p || !g_ngl_scratch_pool.src_pos) {
        grow_p = (grow_p > 0 && want_p < grow_p * 2) ? (grow_p * 2) : want_p;
        if(grow_p > max_active * 3ULL) {grow_p = max_active * 3ULL;}
        add_bytes += grow_p * sizeof(double);
    }
    if(add_bytes > 0 && !gizmo_device_has_room(add_bytes, 0.35)) {return false;}

    if(want_r > g_ngl_scratch_pool.radii_cap || !g_ngl_scratch_pool.radii) {
        double *nr = (double *) gizmo_gpu_alloc_device(grow_r * sizeof(double), "ngl_pool_radii");
        if(!nr && grow_r > want_r) {
            grow_r = want_r;
            nr = (double *) gizmo_gpu_alloc_device(grow_r * sizeof(double), "ngl_pool_radii");
        }
        if(!nr) {return false;}
        if(g_ngl_scratch_pool.radii) {gizmo_gpu_free_device(g_ngl_scratch_pool.radii);}
        g_ngl_scratch_pool.radii = nr;
        g_ngl_scratch_pool.radii_cap = grow_r;
    }
    if(want_p > g_ngl_scratch_pool.src_pos_cap || !g_ngl_scratch_pool.src_pos) {
        double *np = (double *) gizmo_gpu_alloc_device(grow_p * sizeof(double), "ngl_pool_src_pos");
        if(!np && grow_p > want_p) {
            grow_p = want_p;
            np = (double *) gizmo_gpu_alloc_device(grow_p * sizeof(double), "ngl_pool_src_pos");
        }
        if(!np) {return false;}
        if(g_ngl_scratch_pool.src_pos) {gizmo_gpu_free_device(g_ngl_scratch_pool.src_pos);}
        g_ngl_scratch_pool.src_pos = np;
        g_ngl_scratch_pool.src_pos_cap = grow_p;
    }
    *radii_out   = g_ngl_scratch_pool.radii;
    *src_pos_out = g_ngl_scratch_pool.src_pos;
    return true;
}

static bool ngl_scratch_pool_ensure_scratch(size_t na, int **scratch_out, int **counts_out)
{
    const size_t max_active = ngl_scratch_pool_max_active();
    if(g_ngl_scratch_pool.closed || g_ngl_scratch_pool.scratch_in_use || na == 0 || na > max_active) {return false;}
    struct AcqGuard {
        int &f;
        explicit AcqGuard(int &flag) : f(flag) {f = 1;}
        ~AcqGuard() {f = 0;}
    } acq(g_ngl_scratch_pool.acquiring);

    const size_t want_s = na * (size_t) NGL_SCRATCH_STRIDE;
    const size_t want_c = na;
    size_t add_bytes = 0;
    size_t grow_s = g_ngl_scratch_pool.scratch_cap;
    size_t grow_c = g_ngl_scratch_pool.counts_cap;
    if(want_s > grow_s || !g_ngl_scratch_pool.scratch) {
        grow_s = (grow_s > 0 && want_s < grow_s * 2) ? (grow_s * 2) : want_s;
        if(grow_s > max_active * (size_t) NGL_SCRATCH_STRIDE) {
            grow_s = max_active * (size_t) NGL_SCRATCH_STRIDE;
        }
        add_bytes += grow_s * sizeof(int);
    }
    if(want_c > grow_c || !g_ngl_scratch_pool.counts) {
        grow_c = (grow_c > 0 && want_c < grow_c * 2) ? (grow_c * 2) : want_c;
        if(grow_c > max_active) {grow_c = max_active;}
        add_bytes += grow_c * sizeof(int);
    }
    if(g_ngl_scratch_pool.scratch && g_ngl_scratch_pool.scratch_cap > want_s) {
        /* If an oversized retained scratchpad sits in tight HBM, release it before borrowing so
         * the smaller build uses exact-size scratch and leaves headroom for the CSR allocation. */
        const size_t excess_bytes = (g_ngl_scratch_pool.scratch_cap - want_s) * sizeof(int);
        if(!gizmo_device_has_room(excess_bytes, 0.35)) {
            try { Kokkos::DefaultExecutionSpace().fence(g_ngl_pool_fence_lbl); } catch(...) { return false; }
            ngl_scratch_pool_free_scratch_unfenced();
            return false;
        }
    }
    if(add_bytes > 0 && !gizmo_device_has_room(add_bytes, 0.35)) {
        /* Free idle undersized scratch/counts before re-checking headroom so a retained
         * smaller scratchpad never blocks a larger build that fits once reclaimed. */
        if(g_ngl_scratch_pool.scratch || g_ngl_scratch_pool.counts) {
            try { Kokkos::DefaultExecutionSpace().fence(g_ngl_pool_fence_lbl); } catch(...) { return false; }
            ngl_scratch_pool_free_scratch_unfenced();
            if(!gizmo_device_has_room(add_bytes, 0.35)) {return false;}
        } else {
            return false;
        }
    }

    if(want_s > g_ngl_scratch_pool.scratch_cap || !g_ngl_scratch_pool.scratch) {
        int *ns = (int *) gizmo_gpu_alloc_device(grow_s * sizeof(int), "ngl_pool_scratch");
        if(!ns && grow_s > want_s) {
            grow_s = want_s;
            ns = (int *) gizmo_gpu_alloc_device(grow_s * sizeof(int), "ngl_pool_scratch");
        }
        if(!ns) {return false;}
        if(g_ngl_scratch_pool.scratch) {gizmo_gpu_free_device(g_ngl_scratch_pool.scratch);}
        g_ngl_scratch_pool.scratch = ns;
        g_ngl_scratch_pool.scratch_cap = grow_s;
    }
    if(want_c > g_ngl_scratch_pool.counts_cap || !g_ngl_scratch_pool.counts) {
        int *nc = (int *) gizmo_gpu_alloc_device(grow_c * sizeof(int), "ngl_pool_counts");
        if(!nc && grow_c > want_c) {
            grow_c = want_c;
            nc = (int *) gizmo_gpu_alloc_device(grow_c * sizeof(int), "ngl_pool_counts");
        }
        if(!nc) {
            ngl_scratch_pool_free_scratch_unfenced();
            return false;
        }
        if(g_ngl_scratch_pool.counts) {gizmo_gpu_free_device(g_ngl_scratch_pool.counts);}
        g_ngl_scratch_pool.counts = nc;
        g_ngl_scratch_pool.counts_cap = grow_c;
    }
    *scratch_out = g_ngl_scratch_pool.scratch;
    *counts_out  = g_ngl_scratch_pool.counts;
    return true;
}

} /* anonymous namespace */

/* Bounded 2-slot pointer-keyed pool for gnl->neighbors device buffers.
 * Eliminates per-call gizmo_gpu_alloc_device + fencing gizmo_gpu_free_device across
 * thousands of sub-step NGL builds while staying safe under pointer transfer (*keep_device),
 * shallow copies, and ngb_trim replacement. Capped at 512 MiB total; trimmed when idle. */
static constexpr int    NGL_NGB_POOL_SLOTS = 2;
static constexpr size_t NGL_NGB_POOL_MAX_BYTES = 512ULL * 1024ULL * 1024ULL;
struct NglNeighborsPoolSlot {
    void  *ptr    = nullptr;
    size_t cap    = 0;
    int    in_use = 0;
};
static NglNeighborsPoolSlot g_ngl_ngb_pool[NGL_NGB_POOL_SLOTS];

/* Bounded 8-slot pointer-keyed SharedSpace pool for gnl->d_active, gnl->offsets,
 * and host-staging query radii/positions (same 96 MiB total cap).
 * Eliminates thousands of raw cudaMallocManaged + fencing cudaFree calls per run. */
static constexpr int    NGL_SHARED_POOL_SLOTS = 8;
static constexpr size_t NGL_SHARED_POOL_MAX_BYTES = 96ULL * 1024ULL * 1024ULL;
static NglNeighborsPoolSlot g_ngl_shared_pool[NGL_SHARED_POOL_SLOTS];

static size_t ngl_shared_pool_total_bytes(void)
{
    size_t tot = 0;
    for(int s = 0; s < NGL_SHARED_POOL_SLOTS; s++) {tot += g_ngl_shared_pool[s].cap;}
    return tot;
}

static void *ngl_shared_pool_acquire(size_t bytes, const char *label)
{
    if(bytes == 0) {bytes = sizeof(int64_t);}
    if(!g_ngl_scratch_pool.closed && !gizmo_gpu_default_space_is_host() && bytes <= NGL_SHARED_POOL_MAX_BYTES) {
        int best = -1;
        for(int s = 0; s < NGL_SHARED_POOL_SLOTS; s++) {
            if(!g_ngl_shared_pool[s].in_use && g_ngl_shared_pool[s].ptr && g_ngl_shared_pool[s].cap >= bytes) {
                if(best < 0 || g_ngl_shared_pool[s].cap < g_ngl_shared_pool[best].cap) {best = s;}
            }
        }
        if(best >= 0) {
            g_ngl_shared_pool[best].in_use = 1;
            return g_ngl_shared_pool[best].ptr;
        }
        int idle = -1;
        for(int s = 0; s < NGL_SHARED_POOL_SLOTS; s++) {
            if(!g_ngl_shared_pool[s].in_use) {
                if(idle < 0 || g_ngl_shared_pool[s].cap < g_ngl_shared_pool[idle].cap) {idle = s;}
            }
        }
        if(idle >= 0) {
            size_t grow = bytes + (bytes >> 2);
            if(grow < 4096ULL) {grow = 4096ULL;}
            const size_t other_bytes = ngl_shared_pool_total_bytes() - g_ngl_shared_pool[idle].cap;
            if(other_bytes + grow > NGL_SHARED_POOL_MAX_BYTES) {grow = bytes;}
            if(other_bytes + grow <= NGL_SHARED_POOL_MAX_BYTES) {
                if(g_ngl_shared_pool[idle].ptr) {
                    Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_ngl_shared_pool[idle].ptr);
                    g_ngl_shared_pool[idle].ptr = nullptr;
                    g_ngl_shared_pool[idle].cap = 0;
                }
                void *p = ngl_alloc_shared(grow, label);
                if(p) {
                    g_ngl_shared_pool[idle].ptr = p;
                    g_ngl_shared_pool[idle].cap = grow;
                    g_ngl_shared_pool[idle].in_use = 1;
                    return p;
                }
            }
        }
    }
    return ngl_alloc_shared(bytes, label);
}

static void ngl_shared_pool_release(void *p, bool unfenced)
{
    if(!p) {return;}
    for(int s = 0; s < NGL_SHARED_POOL_SLOTS; s++) {
        if(g_ngl_shared_pool[s].ptr == p) {
            if(!unfenced && !gizmo_gpu_default_space_is_host()) {
                try { Kokkos::fence("ngl_shared_pool_release"); }
                catch(...) { return; }
            }
            g_ngl_shared_pool[s].in_use = 0;
            if(g_ngl_scratch_pool.closed) {
                Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(p);
                g_ngl_shared_pool[s].ptr = nullptr;
                g_ngl_shared_pool[s].cap = 0;
            }
            return;
        }
    }
    Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(p);
}

static int ngl_shared_pool_trim_if_idle(void)
{
    bool any = false;
    for(int s = 0; s < NGL_SHARED_POOL_SLOTS; s++) {
        if(!g_ngl_shared_pool[s].in_use && g_ngl_shared_pool[s].ptr) {any = true; break;}
    }
    if(!any) {return 0;}
    try { Kokkos::DefaultExecutionSpace().fence(g_ngl_pool_fence_lbl); }
    catch(...) { return 0; }
    for(int s = 0; s < NGL_SHARED_POOL_SLOTS; s++) {
        if(!g_ngl_shared_pool[s].in_use && g_ngl_shared_pool[s].ptr) {
            Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_ngl_shared_pool[s].ptr);
            g_ngl_shared_pool[s].ptr = nullptr;
            g_ngl_shared_pool[s].cap = 0;
        }
    }
    return 1;
}

static size_t ngl_ngb_pool_total_bytes(void)
{
    size_t tot = 0;
    for(int s = 0; s < NGL_NGB_POOL_SLOTS; s++) {tot += g_ngl_ngb_pool[s].cap;}
    return tot;
}

static int *ngl_ngb_pool_acquire(size_t bytes, const char *label)
{
    if(bytes == 0) {bytes = sizeof(int);}
    if(!g_ngl_scratch_pool.closed && !gizmo_gpu_default_space_is_host() && bytes <= NGL_NGB_POOL_MAX_BYTES) {
        int best = -1;
        for(int s = 0; s < NGL_NGB_POOL_SLOTS; s++) {
            if(!g_ngl_ngb_pool[s].in_use && g_ngl_ngb_pool[s].ptr && g_ngl_ngb_pool[s].cap >= bytes) {
                if(best < 0 || g_ngl_ngb_pool[s].cap < g_ngl_ngb_pool[best].cap) {best = s;}
            }
        }
        if(best >= 0) {
            g_ngl_ngb_pool[best].in_use = 1;
            return (int *) g_ngl_ngb_pool[best].ptr;
        }
        int idle = -1;
        for(int s = 0; s < NGL_NGB_POOL_SLOTS; s++) {
            if(!g_ngl_ngb_pool[s].in_use) {
                if(idle < 0 || g_ngl_ngb_pool[s].cap < g_ngl_ngb_pool[idle].cap) {idle = s;}
            }
        }
        if(idle >= 0) {
            size_t grow = bytes + (bytes >> 2);
            if(grow < 65536ULL) {grow = 65536ULL;}
            const size_t other_bytes = ngl_ngb_pool_total_bytes() - g_ngl_ngb_pool[idle].cap;
            if(other_bytes + grow > NGL_NGB_POOL_MAX_BYTES) {grow = bytes;}
            if(other_bytes + grow <= NGL_NGB_POOL_MAX_BYTES) {
                if(g_ngl_ngb_pool[idle].ptr) {
                    gizmo_gpu_free_device(g_ngl_ngb_pool[idle].ptr);
                    g_ngl_ngb_pool[idle].ptr = nullptr;
                    g_ngl_ngb_pool[idle].cap = 0;
                }
                if(gizmo_device_has_room(grow, 0.35)) {
                    void *p = gizmo_gpu_alloc_device(grow, label);
                    if(p) {
                        g_ngl_ngb_pool[idle].ptr = p;
                        g_ngl_ngb_pool[idle].cap = grow;
                        g_ngl_ngb_pool[idle].in_use = 1;
                        return (int *) p;
                    }
                }
            }
        }
    }
    return (int *) ngl_alloc_device(bytes, label);
}

static void ngl_ngb_pool_release(void *p, bool unfenced)
{
    if(!p) {return;}
    for(int s = 0; s < NGL_NGB_POOL_SLOTS; s++) {
        if(g_ngl_ngb_pool[s].ptr == p) {
            if(!unfenced) {
                try { Kokkos::fence("ngl_ngb_pool_release"); }
                catch(...) {}
            }
            g_ngl_ngb_pool[s].in_use = 0;
            if(g_ngl_scratch_pool.closed) {
                if(unfenced) {gizmo_gpu_free_device_unfenced(p);}
                else {gizmo_gpu_free_device(p);}
                g_ngl_ngb_pool[s].ptr = nullptr;
                g_ngl_ngb_pool[s].cap = 0;
            }
            return;
        }
    }
    if(unfenced) {gizmo_gpu_free_device_unfenced(p);}
    else {gizmo_gpu_free_device(p);}
}

static int ngl_ngb_pool_trim_if_idle(void)
{
    bool any = false;
    for(int s = 0; s < NGL_NGB_POOL_SLOTS; s++) {
        if(!g_ngl_ngb_pool[s].in_use && g_ngl_ngb_pool[s].ptr) {any = true; break;}
    }
    if(!any) {return 0;}
    try { Kokkos::DefaultExecutionSpace().fence(g_ngl_pool_fence_lbl); }
    catch(...) { return 0; }
    for(int s = 0; s < NGL_NGB_POOL_SLOTS; s++) {
        if(!g_ngl_ngb_pool[s].in_use && g_ngl_ngb_pool[s].ptr) {
            gizmo_gpu_free_device_unfenced(g_ngl_ngb_pool[s].ptr);
            g_ngl_ngb_pool[s].ptr = nullptr;
            g_ngl_ngb_pool[s].cap = 0;
        }
    }
    return 1;
}

extern "C" int gpu_ngb_build_scratch_trim_if_idle(void)
{
    int trimmed = mode_b_filter_pool_trim_if_idle();
    trimmed |= ngl_ngb_pool_trim_if_idle();
    trimmed |= ngl_shared_pool_trim_if_idle();
    const bool trim_scratch   = !g_ngl_scratch_pool.acquiring && !g_ngl_scratch_pool.scratch_in_use
                             && (g_ngl_scratch_pool.scratch || g_ngl_scratch_pool.counts);
    const bool trim_query     = !g_ngl_scratch_pool.acquiring && !g_ngl_scratch_pool.query_in_use
                             && (g_ngl_scratch_pool.radii   || g_ngl_scratch_pool.src_pos);
    const bool trim_drift_dev = !g_ngl_scratch_pool.drift_in_use
                             && (g_ngl_scratch_pool.drift_seen || g_ngl_scratch_pool.drift_behind || g_ngl_scratch_pool.drift_cnt);
    const bool trim_drift_host= !g_ngl_scratch_pool.drift_host_in_use && (g_ngl_scratch_pool.drift_behind_host.capacity() > 0);
    const bool trim_trim_dev  = !g_ngl_scratch_pool.trim_in_use  && (g_ngl_scratch_pool.trim_kept || g_ngl_scratch_pool.trim_keep);
    const bool any_dev = (trim_scratch || trim_query || trim_drift_dev || trim_trim_dev);
    if(!any_dev && !trim_drift_host) {return trimmed;}
    if(any_dev) {
        try {
            Kokkos::DefaultExecutionSpace().fence(g_ngl_pool_fence_lbl);
        } catch(...) {
            return trimmed;
        }
        if(trim_scratch)    {ngl_scratch_pool_free_scratch_unfenced();}
        if(trim_query)      {ngl_scratch_pool_free_query_unfenced();}
        if(trim_drift_dev)  {ngl_scratch_pool_free_drift_unfenced();}
        if(trim_drift_host) {std::vector<int>().swap(g_ngl_scratch_pool.drift_behind_host);}
        if(trim_trim_dev)   {ngl_scratch_pool_free_trim_unfenced();}
        return 1;
    }
    if(trim_drift_host) {std::vector<int>().swap(g_ngl_scratch_pool.drift_behind_host);}
    return trimmed;
}

extern "C" void gpu_ngb_build_scratch_release(void)
{
    mode_b_filter_pool_release();
    g_ngl_scratch_pool.closed = 1;
    (void) ngl_ngb_pool_trim_if_idle();
    (void) ngl_shared_pool_trim_if_idle();
    ngl_scratch_pool_free_unfenced();
}

void gpu_ngb_list_build(struct particle_data *P_shared, int num_total,
                        int *active_indices_host, int num_active,
                        int search_mode, int type_bitmask,
                        gpu_neighbor_list_t *gnl,
                        gpu_spatial_index_t *cached_idx,
                        double search_radius_factor,
                        const double *search_radii_host,
                        const double *source_positions_host,
                        const char *caller_label,
                        double j_kernel_radius_scale,
                        mode_b_radius_policy_t radius_policy,
                        bool raw_query_kernel_radius)
{
    ngl_build_impl(P_shared, num_total, active_indices_host, num_active, search_mode, type_bitmask, gnl, cached_idx,
                   search_radius_factor, search_radii_host, source_positions_host, caller_label, j_kernel_radius_scale,
                   radius_policy, -1, NULL, raw_query_kernel_radius);
}

static void ngl_build_impl(struct particle_data *P_shared, int num_total,
                           int *active_indices_host, int num_active,
                           int search_mode, int type_bitmask,
                           gpu_neighbor_list_t *gnl,
                           gpu_spatial_index_t *cached_idx,
                           double search_radius_factor,
                           const double *search_radii_host,
                           const double *source_positions_host,
                           const char *caller_label,
                           double j_kernel_radius_scale,
                           mode_b_radius_policy_t radius_policy,
                           int64_t max_pairs,
                           int *fit_sources,
                           bool raw_query_kernel_radius)
{
    if(fit_sources) {*fit_sources = num_active;}

    gnl->num_active = num_active;
    /* Everything this function hands back starts null, so a failure part-way through
     * leaves a list whose unbuilt parts are recognisable rather than whatever the
     * caller's struct happened to contain. Several callers declare it uninitialised. */
    gnl->d_active = NULL; gnl->offsets = NULL; gnl->neighbors = NULL; gnl->total_pairs = 0;
    double t_entry = my_second(); /* DIAG: entry */
    const double cpu_rows_child0 = CPU_ChildCharged;
    /* A cached index holds only the types it was built for. Walked under a
     * different type_bitmask it would return neighbours outside the caller's
     * mask (e.g. DM in a gas-only density walk, whose lazy drift then stops on
     * Type=1). Refuse it here with a clear message, so a Spec routed to the
     * wrong cache fails at the right layer: request the stop, hand back the
     * empty list and return without walking. The companion warning in
     * gpu_neighbor_list.h on gpu_step_sidx_alltypes_ptr documents this
     * invariant. */
    if (cached_idx && (cached_idx->owned.valid || cached_idx->ghost.valid) &&
        cached_idx->cache_tbm != type_bitmask) {
        fprintf(stderr,
            "gpu_ngb_list_build FATAL: caller='%s' type_bitmask=0x%x but cached "
            "SIDX was built with tbm=0x%x. The cached compact_xyzh / pool only "
            "contains the originally-built types — walking it under a different "
            "mask returns wrong-type neighbors and triggers downstream aborts "
            "(e.g. drift_particle 'no prediction into past allowed' on Type=1 "
            "during a gas-only density walk). Spec author: declare "
            "sidx_cache_kind matching your neighbor_type_mask, or rebuild "
            "the cache. See gpu_neighbor_list.h docstring on "
            "gpu_step_sidx_alltypes_ptr.\n",
            caller_label ? caller_label : "?", type_bitmask, cached_idx->cache_tbm);
        fflush(stderr);
        endrun(913005);
        ngl_leave_csr_empty(gnl, num_active);
        return;
    }
    /* The same refusal for a radius_policy mismatch: a cached row's reach is the
     * build-time policy's, so walking it under another policy would use the
     * wrong leaf-side reach and miss valid pairs. */
    if (cached_idx && (cached_idx->owned.valid || cached_idx->ghost.valid) &&
        cached_idx->cache_radius_policy != radius_policy) {
        fprintf(stderr,
            "gpu_ngb_list_build FATAL: caller='%s' radius_policy=0x%x but cached "
            "SIDX was built with radius_policy=0x%x. The cached compact_xyzh[j*4+3] "
            "encodes the build-time policy's per-particle pair-search reach; "
            "walking it under a different policy returns wrong leaf-h_j values "
            "and silently misses valid pairs.  Spec author: ensure Spec::radius_policy "
            "matches the cache's owner (or declare SidxCacheKind::None to rebuild "
            "per call).\n",
            caller_label ? caller_label : "?",
            (unsigned)radius_policy, (unsigned)cached_idx->cache_radius_policy);
        fflush(stderr);
        endrun(913006);
        ngl_leave_csr_empty(gnl, num_active);
        return;
    }
    /* Early-out: with no active particles there is nothing to search.
     * Skip GIZMO_GPU_ENSURE_ALL_FRESH(), the SIDX build/refresh, and all kernel launches.
     * Only offsets[0]=0 is allocated (neighbors stays NULL since total_pairs==0 and every
     * consumer/free checks total_pairs>0 / neighbors!=NULL), avoiding per-step device stub
     * alloc/free fences on zero-active ranks. */
    if(num_active == 0) {
        gnl->d_active  = NULL;
        gnl->offsets   = (int64_t *) ngl_shared_pool_acquire(sizeof(int64_t), "ngl_pairs_offsets_stub");
        gnl->neighbors = NULL;
        if(!gnl->offsets) {
            ngl_build_leave_empty(gnl, num_active, NULL, NULL, NULL, NULL,
                                  "the empty-list placeholders", sizeof(int64_t));
            cpu_charge_child(CPU_NGB_BUILD, cpu_minus_children(timediff(t_entry, my_second()), cpu_rows_child0));
            return;
        }
        gnl->offsets[0] = 0;
        gnl->total_pairs = 0;
        cpu_charge_child(CPU_NGB_BUILD, cpu_minus_children(timediff(t_entry, my_second()), cpu_rows_child0));
        return;
    }

    GIZMO_GPU_ENSURE_ALL_FRESH();

    /* Use cached spatial index if available, otherwise build fresh.
     * If caller provided a cached_idx but it's not yet built, populate it (this
     * enables persistent caching across calls — caller controls invalidation). */
    /* Value-initialise: the positional form listed fewer entries than the struct has members and
     * put them in the wrong slots, so it overrode the members that carry a non-zero default --
     * dirty_handle (-1 = not registered), cache_tbm (-1 = no build yet) and cache_radius_policy.
     * A zero dirty_handle passes the `>= 0` test that guards gpu_dirty_tracker_unregister, so an
     * index that had never registered anything would unregister handle 0, which belongs to
     * whoever did register first. */
    gpu_spatial_index_t local_idx = {};
    /* An index built for this call alone is released on every way out of it; the
     * list it produced holds no part of it. Freeing an index that was never built
     * (the cached route) does nothing. */
    struct ngl_call_index_release {
        gpu_spatial_index_t *owned;
        ~ngl_call_index_release() {gpu_spatial_index_free(owned);}
    } local_idx_release = {&local_idx};
    gpu_spatial_index_t *idx = cached_idx ? cached_idx : &local_idx;
    const int maintained = (cached_idx != NULL);   /* a kept index is raised; one built for this call is not */
    const integertime t_now = gizmo_host_ti_current();
    const struct DriftKickTableView host_tables = drift_kick_table_view_host();
    /* The particles this call searches: the rank's own, [0, owned_end), and, while an import is live, the
     * imported ones, [ghost_base, ghost_end).  A caller takes the imported particles by passing the whole
     * count, or leaves them out by passing the count of its own (hii_fb searches only the rank's own gas,
     * and the imported segment it leaves out stays as it is for the next caller).  ghost_base cannot move
     * during this call: every layout change refuses a live import.  Only the particle storage holds
     * imported particles: a caller searching an array of its own (group finding) has none, and is searched where
     * its particles stand, as it tests them: nothing global -- clock, certificate, cell data, drift -- describes it. */
    const int callers_array = (P_shared != P);
    const int pool_live = ghost_pool_is_live() && !callers_array;
    const int ghost_base = pool_live ? ghost_get_num_local() : num_total;
    const int ghost_end = pool_live ? ghost_base + ghost_get_num_ghosts() : num_total;
    const int owned_end = (num_total < ghost_base) ? num_total : ghost_base;
    const int walk_ghosts = pool_live && (num_total > ghost_base);
    if(walk_ghosts && num_total != ghost_end) {
        ngl_stop_empty(gnl, num_active, 7741, __LINE__, "gpu_ngb_list_build (caller '%s'): asked for %d of the %d imported "
                       "particles; a neighbour list covers all of them or none", caller_label ? caller_label : "?",
                       num_total - ghost_base, ghost_end - ghost_base);
        return;
    }
    /* Whether the members are already at the time of this search.  The rank's own
     * particles by the full-drift certificate (move_particles drifts only the active
     * set, so it does not advance it, which is what makes it a proof rather than a
     * convention); the imported ones by their owners having advanced them before
     * packing.  A new timestep advances All.Ti_Current, so a certificate from an
     * earlier time simply stops matching.  A caller's own array is read as it stands, so it is current by definition. */
    const int owned_current = callers_array || (gizmo_full_drift_ti() == t_now);
    const int ghosts_current = (ghost_pool_current_ti() == t_now);
    const int pool_current = owned_current && (!walk_ghosts || ghosts_current);
    struct SidxBuildReport report;

    /* The owned segment.  Released unless it still describes the rank's own particles: the
     * same range, and the owned epoch (a change of membership or a position written outside
     * a drift, which no count can show).  A drift changes neither: the segment is read at the
     * time of the search (sfc_tiles.h), so reuse across a drift is the common path, and an
     * import or its cleanup does not touch it. */
    gpu_index_segment_t *own = &idx->owned;
    /* The all-types index holds sinks, stars and dark matter, whose positions and membership can be
     * written in place between two of its searches (sink repositioning, accretion, mergers) without
     * advancing the owned epoch; its owned segment is therefore rebuilt at every import, as the whole
     * index was before it was split. */
    const int owned_follows_import = (idx == &g_step_sidx_alltypes);
    if(own->valid && (own->source_count != owned_end || own->owned_epoch_when_built != g_sidx_owned_epoch ||
                      own->ti_ref > t_now || own->rebuild_needed ||
                      (owned_follows_import && (own->ghost_provenance_when_built != ghost_provenance_epoch() ||
                                                own->member_loss_epoch_when_built != g_sidx_member_loss_epoch)))) {
        sidx_segment_free(own);
    }
    /* A kept segment is rebuilt instead when its boxes can have grown by more than their
     * own size, or when every member is current and the search is large enough to repay a
     * fresh segment, which it reads exactly.  A small search reads the kept one in its
     * drifted frame and the trim makes its list exact, for far less than a build. */
    if(own->valid && own->ti_ref < t_now) {
        const int fresh_repays = owned_current && (double)num_active >= SIDX_FRESH_SEARCH_FRACTION * (double)owned_end;
        if(fresh_repays) {
            sidx_segment_free(own);
        }
    }
    if(own->valid && sidx_flush_pending_motion(idx) != 0) {
        sidx_segment_free(own);
    }
    if(own->valid && own->ti_ref < t_now) {
        const double D_kept = get_drift_factor_impl(own->ti_ref, t_now, 1.0, &host_tables);
        if(!(*own->looseness * D_kept <= SIDX_MAX_BOX_GROWTH)) {
            sidx_segment_free(own);
        }
    }
    /* Bring a kept segment's reaches up to date.  Every particle whose radius changed
     * since was marked dirty (gizmo_mark_kernel_radius_dirty_*); its row takes its
     * current reach and the bands above it are raised to cover it.  All-dirty refits
     * every reach and band in place: the boxes, motion ranges and membership do not
     * depend on the radii.  A refresh that cannot be staged rebuilds the segment
     * instead: a fresh segment starts current.  Per-segment state means consuming-and-
     * clearing this segment's bits leaves the other registered segments' bitsets untouched. */
    if(own->valid && own->dirty_handle >= 0) {
        const int handle = own->dirty_handle;
        if(2 * (long)gpu_dirty_tracker_popcount(handle) >= (long)own->source_count && own->source_count > 0) {
            /* most members changed: one refit, whose bands may also fall, rather than a raise per member */
            const int rc = sidx_raise_members(idx, NULL, own->source_count, SIDX_RAISE_REACH | SIDX_REFIT_REACH);
            if(rc == 0) {
                gpu_dirty_tracker_clear(handle);
                /* a fallen band shrinks a tile's size floor, so the box growth is judged again */
                if(own->ti_ref < t_now && !(*own->looseness * get_drift_factor_impl(own->ti_ref, t_now, 1.0, &host_tables) <= SIDX_MAX_BOX_GROWTH)) {
                    sidx_segment_free(own);
                }
            } else {
                sidx_segment_free(own);
                if(rc == 1) {ngl_leave_csr_empty(gnl, num_active); return;}
            }
        } else if(gpu_dirty_tracker_popcount(handle) > 0) {
            /* Drain bitset -> host list -> raise. */
            std::vector<int> dirty_host;
            dirty_host.reserve(gpu_dirty_tracker_popcount(handle));
            gpu_dirty_tracker_consume(handle,
                [](int j, void *ud){ ((std::vector<int> *)ud)->push_back(j); },
                &dirty_host);
            const int rc = sidx_raise_members(idx, dirty_host.data(), (int)dirty_host.size(), SIDX_RAISE_REACH);
            if(rc) {
                sidx_segment_free(own);
                if(rc == 1) {ngl_leave_csr_empty(gnl, num_active); return;}
            }
        }
    }
    if(!own->valid) {
        /* A build that is refused an allocation, or meets a member no search can bound, leaves
         * the segment invalid and has already asked for the stop, naming the cause.
         * There is nothing to walk, so hand back the same empty list any other
         * exhausted allocation here produces. */
        /* none of a caller's own array is the rank's own particles, so none can outgrow the domain's extent */
        const struct SidxParticleSource src = {P_shared, callers_array ? NULL : CellP, 0, owned_end, callers_array ? 0 : owned_end,
                                               type_bitmask, 0, callers_array};
        /* Only the gas index takes the order as it stands: every in-place write of a gas particle's
         * position, and every particle that becomes gas, advances the owned epoch, which is not so for the
         * other types.  (A particle that stops being gas leaves its slot to be retired, not the order.) */
        const int presorted = (P_shared == P) && (type_bitmask == 1) && sidx_particles_still_ordered(owned_end, t_now);
        if(sidx_build_segment_now(src, maintained, presorted, radius_policy, caller_label, own, &report)) {
            ngl_leave_csr_empty(gnl, num_active);
            return;
        }
        own->owned_epoch_when_built = g_sidx_owned_epoch;
        own->member_loss_epoch_when_built = g_sidx_member_loss_epoch;
        own->ghost_provenance_when_built = ghost_provenance_epoch();
        idx->cache_tbm = type_bitmask;
        idx->cache_radius_policy = radius_policy;
    }

    /* The ghost segment: the imported particles, exact.  An imported particle is current
     * when it arrives and stays so for as long as it is imported (Ti_Current advances only
     * between sync points, and its owner writes its values back, not its position, radius
     * or type), so the segment needs no raises and is released with the import
     * (gpu_sidx_ghost_pool_cleanup).  Rebuilt when the import it was built over is not
     * the live one, or the time is not the one it was built at. */
    gpu_index_segment_t *ghost = &idx->ghost;
    if(ghost->valid && (!pool_live || ghost->ghost_provenance_when_built != ghost_provenance_epoch() ||
                        ghost->source_base != ghost_base || ghost->source_count != ghost_end - ghost_base ||
                        ghost->ti_ref != t_now)) {
        sidx_segment_free(ghost);
    }
    /* Searched exactly only while its owners' certificate holds; otherwise there is no exact
     * search of the imported particles, kept or fresh. */
    if(walk_ghosts && !ghosts_current) {
        ngl_stop_empty(gnl, num_active, 7742, __LINE__, "gpu_ngb_list_build (caller '%s'): the imported particles are "
                       "not certified to be at the time of this search, so no exact search of them exists; neighbour "
                       "list left empty", caller_label ? caller_label : "?");
        return;
    }
    if(walk_ghosts && !ghost->valid) {
        /* Built aside and published only whole: a build that fails leaves no part of a
         * segment visible, and the owned segment untouched. */
        gpu_index_segment_t fresh;
        const struct SidxParticleSource src = {P_shared, CellP, ghost_base, ghost_end - ghost_base, ghost_base, type_bitmask, 1, 0};
        if(sidx_build_segment_now(src, 0, 0, radius_policy, caller_label, &fresh, &report)) {
            ngl_leave_csr_empty(gnl, num_active);
            return;
        }
        if(!fresh.rows_are_positions) {
            sidx_segment_free(&fresh);
            ngl_stop_empty(gnl, num_active, 7742, __LINE__, "gpu_ngb_list_build (caller '%s'): an imported particle is "
                           "not at the time of this search although its import was certified current; neighbour list "
                           "left empty", caller_label ? caller_label : "?");
            return;
        }
        fresh.ghost_provenance_when_built = ghost_provenance_epoch();
        *ghost = fresh;
        idx->cache_tbm = type_bitmask;
        idx->cache_radius_policy = radius_policy;
    }

    /* How this search reads each segment (sfc_walk_frame).  The owned segment: exact when
     * nothing can have moved since its rows were written -- built at this time from members
     * that were all current then, and all current now; each member's reach is its stored
     * one when they are current (the rows were brought up to date above), otherwise its
     * drifted reach.  The ghost segment is always read exactly. */
    struct sfc_walk_frame own_frame;
    own_frame.D = (own->ti_ref < t_now) ? get_drift_factor_impl(own->ti_ref, t_now, 1.0, &host_tables) : 0.0;
    own_frame.exact = (own->ti_ref == t_now) && owned_current && own->rows_are_positions;
    own_frame.reach_current = owned_current;
    struct sfc_walk_frame ghost_frame;
    ghost_frame.D = 0.0;
    ghost_frame.exact = 1;
    ghost_frame.reach_current = 1;
    if(!(own_frame.D >= 0.0 && own_frame.D < 1.0e30)) {
        ngl_stop_empty(gnl, num_active, 7740, __LINE__, "gpu_ngb_list_build (caller '%s'): the drift interval since the "
                       "neighbour index was built is %g, which bounds nothing; neighbour list left empty",
                       caller_label ? caller_label : "?", own_frame.D);
        return;
    }
    const struct SidxSegmentView own_view = sidx_segment_view(*own, own_frame, 1);
    const struct SidxSegmentView ghost_view = sidx_segment_view(*ghost, ghost_frame, walk_ghosts);

    /* Active indices: always re-uploaded (changes per call) */
    size_t active_bytes = (size_t)((num_active > 0) ? num_active : 1) * sizeof(int);
    gnl->d_active = (int *) ngl_shared_pool_acquire(active_bytes, "ngl_pairs_active");
    if(!gnl->d_active) {ngl_build_leave_empty(gnl, num_active, NULL, NULL, NULL, NULL, "the active-index list", active_bytes); return;}
    memcpy(gnl->d_active, active_indices_host, num_active * sizeof(int));

    /* Each query's radius and position.  A caller may supply either (a loop with a
     * different kernel than the particle's own, e.g. KernelRadiusDM or AGS_Hsml; a
     * source not backed by a P[] entry, e.g. a grid cell).  Otherwise they are the
     * query particle's own -- its reach under the loop's policy, its stored position,
     * which must be at the time of the search (checked below) -- and never the index's
     * rows, which describe members at the index's reference time.  Positions:
     * [aa*3 + k] for axis k. */
    size_t radii_bytes = (size_t)((num_active > 0) ? num_active : 1) * sizeof(double);
    size_t srcpos_bytes = (size_t)((num_active > 0) ? num_active : 1) * 3 * sizeof(double);
    const bool has_caller_radii = (search_radii_host != nullptr);
    const bool gpu_gather_queries = (!gizmo_gpu_default_space_is_host()
                                     && !callers_array
                                     && gizmo_particle_storage_is_device_resident()
                                     && !has_caller_radii
                                     && !source_positions_host
                                     && num_active >= 512);
    double *d_radii = nullptr;
    double *d_source_pos = nullptr;
    bool query_bufs_on_device = false;
    bool query_bufs_pooled = false;
    struct NglPoolBorrowGuard {
        int &flag;
        bool active;
        explicit NglPoolBorrowGuard(int &f) : flag(f), active(false) {}
        void engage() {if(!active) {flag = 1; active = true;}}
        void release() {if(active) {flag = 0; active = false;}}
        ~NglPoolBorrowGuard() {
            if(active) {
                try {
                    Kokkos::fence("ngl_pool_borrow_recover");
                } catch(...) {
                    gizmo_fatal_hard_exit_reviewed(90009003,
                        "gpu_ngb_list_build: pool borrow recovery fence failed",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                release();
            }
        }
    } query_pool_guard(g_ngl_scratch_pool.query_in_use),
      scratch_pool_guard(g_ngl_scratch_pool.scratch_in_use);
    auto free_query_bufs = [&](double *&r, double *&sp) {
        if(query_bufs_pooled) {
            sp = nullptr;
            r  = nullptr;
        } else if(query_bufs_on_device) {
            if(sp) {gizmo_gpu_free_device_unfenced(sp); sp = nullptr;}
            if(r)  {gizmo_gpu_free_device_unfenced(r);  r  = nullptr;}
        } else {
            if(sp) {ngl_shared_pool_release(sp, false); sp = nullptr;}
            if(r)  {ngl_shared_pool_release(r,  false); r  = nullptr;}
        }
    };
    if(gpu_gather_queries) {
        if(ngl_scratch_pool_ensure_query((size_t)((num_active > 0) ? num_active : 1), &d_radii, &d_source_pos)) {
            query_pool_guard.engage();
            query_bufs_on_device = true;
            query_bufs_pooled    = true;
        } else {
            d_radii = (double *) ngl_alloc_device(radii_bytes, "ngl_pairs_radii_dev");
            d_source_pos = d_radii ? (double *) ngl_alloc_device(srcpos_bytes, "ngl_pairs_source_pos_dev") : nullptr;
            if(d_radii && d_source_pos) {
                query_bufs_on_device = true;
            } else {
                if(d_source_pos) {gizmo_gpu_free_device(d_source_pos); d_source_pos = nullptr;}
                if(d_radii)      {gizmo_gpu_free_device(d_radii);      d_radii      = nullptr;}
            }
        }
    }
    if(!query_bufs_on_device) {
        d_radii = (double *) ngl_shared_pool_acquire(radii_bytes, "ngl_pairs_radii");
        if(!d_radii) {ngl_build_leave_empty(gnl, num_active, NULL, NULL, NULL, NULL, "the per-active search radii", radii_bytes); return;}
        d_source_pos = (double *) ngl_shared_pool_acquire(srcpos_bytes, "ngl_pairs_source_pos");
        if(!d_source_pos) {ngl_build_leave_empty(gnl, num_active, d_radii, NULL, NULL, NULL, "the per-active source positions", srcpos_bytes); return;}
    }
    long queries_not_current = 0;
    if(query_bufs_on_device) {
        const int *d_act = gnl->d_active;
        const struct particle_data *P_dev = P_shared;
        double *r_out = d_radii;
        double *sp_out = d_source_pos;
        const mode_b_radius_policy_t pol = radius_policy;
        const bool use_raw_kr = raw_query_kernel_radius;
        const integertime t_check = t_now;
        long long bad_ti_cnt = 0;
        bool gather_ok = true;
        try {
            const Kokkos::DefaultExecutionSpace q_ex;
            Kokkos::parallel_reduce("ngb_gather_queries", Kokkos::RangePolicy<>(q_ex, 0, num_active),
                KOKKOS_LAMBDA(const int aa, long long &l_bad) {
                    const int i = d_act[aa];
                    const struct particle_data &pi = P_dev[i];
                    r_out[aa] = use_raw_kr ? (double)pi.KernelRadius : nlr_particle_symmetric_radius(pi, pol);
                    if(pi.Ti_current != t_check) {l_bad += 1;}
                    sp_out[aa * 3 + 0] = (double)pi.Pos[0];
                    sp_out[aa * 3 + 1] = (double)pi.Pos[1];
                    sp_out[aa * 3 + 2] = (double)pi.Pos[2];
                }, bad_ti_cnt);
            if(gizmo_gpu_check_last_error("ngb_gather_queries", num_active, 0)) {gather_ok = false;}
        } catch(...) {
            try { Kokkos::fence("ngb_gather_queries_recover"); }
            catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "gpu_ngb_list_build: ngb_gather_queries recovery fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            gather_ok = false;
        }
        if(!gather_ok) {
            free_query_bufs(d_radii, d_source_pos);
            ngl_stop_empty(gnl, num_active, 90009001, __LINE__,
                           "gpu_ngb_list_build (caller '%s'): device query gather failed; neighbour list left empty",
                           caller_label ? caller_label : "?");
            return;
        }
        queries_not_current = (long)bad_ti_cnt;
    } else {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) reduction(+:queries_not_current)
#endif
        for(int aa = 0; aa < num_active; aa++) {
            const int i = active_indices_host[aa];
            d_radii[aa] = search_radii_host ? search_radii_host[aa]
                        : (raw_query_kernel_radius ? (double)P_shared[i].KernelRadius : nlr_particle_symmetric_radius(P_shared[i], radius_policy));
            if(source_positions_host) {
                for(int k = 0; k < 3; k++) {d_source_pos[aa*3 + k] = source_positions_host[aa*3 + k];}
            } else {
                if(!callers_array && P_shared[i].Ti_current != t_now) {queries_not_current++;}
                for(int k = 0; k < 3; k++) {d_source_pos[aa*3 + k] = (double)P_shared[i].Pos[k];}
            }
        }
    }
    if(queries_not_current > 0) {
        free_query_bufs(d_radii, d_source_pos);
        ngl_stop_empty(gnl, num_active, 7743, __LINE__, "gpu_ngb_list_build (caller '%s'): %ld of %d queries named by "
                       "particle index are not at the time of the search, so they have no position the rest of the step "
                       "agrees on; neighbour list left empty", caller_label ? caller_label : "?", queries_not_current, num_active);
        return;
    }

    /* Allocate CSR offsets (64-bit row pointers) */
    size_t offsets_bytes = (size_t)(num_active + 1) * sizeof(int64_t);
    gnl->offsets = (int64_t *) ngl_shared_pool_acquire(offsets_bytes, "ngl_pairs_offsets");
    if(!gnl->offsets) {
        free_query_bufs(d_radii, d_source_pos);
        ngl_build_leave_empty(gnl, num_active, NULL, NULL, NULL, NULL, "the CSR row offsets", offsets_bytes);
        return;
    }

    /* Per-particle scratchpad for fused single-pass build.
     * On CPU (HostSpace), avoid allocating/freeing num_active * 512 * 4 bytes (0.5-2 GB)
     * per call and 2 KB strided writes: use persistent per-thread dense std::vector<int>
     * buffers with an L1-hot stack staging buffer, then scatter into exact-size gnl->neighbors.
     * Produces the exact same CSR offsets and neighbor order as the GPU path. */
    /* NGL_SCRATCH_STRIDE (= 512) defined at file scope above for both build and scratch pool. */
    size_t na_safe = (size_t)((num_active > 0) ? num_active : 1);
    if(gizmo_gpu_default_space_is_host()) {
        int n_threads = 1;
#ifdef _OPENMP
        n_threads = omp_get_max_threads();
        if(n_threads < 1) {n_threads = 1;}
#endif
        static std::vector<std::vector<int>> tls_ngb;
        static std::vector<int> host_counts, host_src_tid;
        static std::vector<int64_t> host_src_off;
        if((int)tls_ngb.size() < n_threads) {tls_ngb.resize((size_t)n_threads);}
        if(host_counts.size() < na_safe) {
            host_counts.resize(na_safe);
            host_src_tid.resize(na_safe);
            host_src_off.resize(na_safe);
        }
        const int smode = search_mode;
        const double sr_fac = search_radius_factor;
        const double j_rad_scale = j_kernel_radius_scale;
        const double *radii = d_radii;
        const double *src_pos = d_source_pos;
        const struct SidxSegmentView own_walk = own_view, ghost_walk = ghost_view;
        const int ngb_threaded = gizmo_host_threads_take(HOST_THREAD_NEIGHBOUR_WORK, num_active);
        const int base_chunk = gizmo_omp_particle_chunk(num_active);
        const int ngb_chunk = (base_chunk < 1) ? 1 : ((base_chunk > 64) ? 64 : base_chunk);
        (void)ngb_threaded;
        (void)ngb_chunk;
        if(max_pairs >= 0 && fit_sources && num_active > 1) {
#ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic, ngb_chunk) if(ngb_threaded)
#endif
            for(int aa = 0; aa < num_active; aa++) {
                const double h_i = radii[aa] * sr_fac;
                const double pos_i[3] = {src_pos[aa*3+0], src_pos[aa*3+1], src_pos[aa*3+2]};
                host_counts[(size_t)aa] = sidx_search_segments(own_walk, ghost_walk, pos_i, h_i, j_rad_scale, smode,
                                                               nullptr, 0);
            }
            int64_t pre_total = 0;
            for(int aa = 0; aa < num_active; aa++) {
                gnl->offsets[aa] = pre_total;
                pre_total += (int64_t)host_counts[(size_t)aa];
            }
            gnl->offsets[num_active] = pre_total;
            if(pre_total > max_pairs) {
                int k = 1;
                while(k < num_active && gnl->offsets[k + 1] <= max_pairs) {k++;}
                *fit_sources = k;
                free_query_bufs(d_radii, d_source_pos);
                ngl_leave_csr_empty(gnl, num_active);
                cpu_charge_child(CPU_NGB_BUILD, cpu_minus_children(timediff(t_entry, my_second()), cpu_rows_child0));
                return;
            }
        }
        int host_oom = 0;
#ifdef _OPENMP
        #pragma omp parallel if(ngb_threaded)
#endif
        {
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            std::vector<int> &buf = tls_ngb[(size_t)tid];
            buf.clear();
            int local_buf[NGL_SCRATCH_STRIDE];
#ifdef _OPENMP
            #pragma omp for schedule(dynamic, ngb_chunk)
#endif
            for(int aa = 0; aa < num_active; aa++) {
                if(__atomic_load_n(&host_oom, __ATOMIC_RELAXED)) {
                    host_counts[(size_t)aa] = 0;
                    host_src_tid[(size_t)aa] = tid;
                    host_src_off[(size_t)aa] = 0;
                    continue;
                }
                const double h_i = radii[aa] * sr_fac;
                const double pos_i[3] = {src_pos[aa*3+0], src_pos[aa*3+1], src_pos[aa*3+2]};
                const int cnt = sidx_search_segments(own_walk, ghost_walk, pos_i, h_i, j_rad_scale, smode,
                                                     local_buf, NGL_SCRATCH_STRIDE);
                host_counts[(size_t)aa] = cnt;
                host_src_tid[(size_t)aa] = tid;
                const size_t base = buf.size();
                host_src_off[(size_t)aa] = (int64_t)base;
                if(cnt > 0) {
                    try {
                        if(cnt <= NGL_SCRATCH_STRIDE) {
                            buf.insert(buf.end(), local_buf, local_buf + cnt);
                        } else {
                            buf.resize(base + (size_t)cnt);
                            sidx_search_segments(own_walk, ghost_walk, pos_i, h_i, j_rad_scale, smode,
                                                 buf.data() + base, cnt);
                        }
                    } catch(const std::bad_alloc &) {
                        host_counts[(size_t)aa] = 0;
                        buf.resize(base);
                        __atomic_store_n(&host_oom, 1, __ATOMIC_RELAXED);
                    }
                }
            }
        }
        if(host_oom) {
            gizmo_request_controlled_stop(913008, "NGL host build: neighbor scratch allocation failed",
                                          __FILE__, __LINE__, __FUNCTION__);
            for(auto &b : tls_ngb) {std::vector<int>().swap(b);}
            free_query_bufs(d_radii, d_source_pos);
            ngl_leave_csr_empty(gnl, num_active);
            cpu_charge_child(CPU_NGB_BUILD, cpu_minus_children(timediff(t_entry, my_second()), cpu_rows_child0));
            return;
        }
        int64_t total = 0;
        for(int aa = 0; aa < num_active; aa++) {
            gnl->offsets[aa] = total;
            total += (int64_t)host_counts[(size_t)aa];
        }
        if(total < 0 || (uint64_t)total > (uint64_t)(SIZE_MAX / sizeof(int))) {
            fprintf(stderr,
                "[NGL FATAL rank=%d] CSR total_pairs implausible: caller=%s num_active=%d "
                "total_pairs=%lld  search_radius_factor=%g j_kernel_radius_scale=%g\n",
                ThisTask, caller_label ? caller_label : "?", num_active, (long long)total,
                search_radius_factor, j_kernel_radius_scale);
            fflush(stderr);
            endrun(915100);
        }
        gnl->offsets[num_active] = total;
        gnl->total_pairs = total;

        /* Mirror the device path's bounded-list contract (max_pairs >= 0, fit_sources set) for batched group search. */
        if(max_pairs >= 0 && fit_sources && total > max_pairs && num_active > 1) {
            int k = 1;
            while(k < num_active && gnl->offsets[k + 1] <= max_pairs) {k++;}
            *fit_sources = k;
            constexpr size_t NGL_TLS_MAX_RETAINED_INTS = (size_t)4 * 1024 * 1024;
            for(auto &b : tls_ngb) {
                if(b.capacity() > NGL_TLS_MAX_RETAINED_INTS) {std::vector<int>().swap(b);}
            }
            free_query_bufs(d_radii, d_source_pos);
            ngl_leave_csr_empty(gnl, num_active);
            cpu_charge_child(CPU_NGB_BUILD, cpu_minus_children(timediff(t_entry, my_second()), cpu_rows_child0));
            return;
        }

        size_t neighbors_bytes = (size_t)((total > 0) ? total : 1) * sizeof(int);
        gnl->neighbors = ngl_ngb_pool_acquire(neighbors_bytes, "ngl_pairs_neighbors");
        if(!gnl->neighbors) {
            for(auto &b : tls_ngb) {std::vector<int>().swap(b);}
            std::vector<int>().swap(host_counts);
            std::vector<int>().swap(host_src_tid);
            std::vector<int64_t>().swap(host_src_off);
            ngl_build_leave_empty(gnl, num_active, d_radii, d_source_pos, NULL, NULL, "the CSR neighbour list", neighbors_bytes);
            return;
        }
        int *neighbors = gnl->neighbors;
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) if(num_active > 1024)
#endif
        for(int aa = 0; aa < num_active; aa++) {
            const int cnt = host_counts[(size_t)aa];
            if(cnt > 0) {
                const int *src = tls_ngb[(size_t)host_src_tid[(size_t)aa]].data() + host_src_off[(size_t)aa];
                memcpy(neighbors + gnl->offsets[aa], src, (size_t)cnt * sizeof(int));
            }
        }
        /* Bound persistent per-thread scratch capacity so a one-off spike never stays resident. */
        constexpr size_t NGL_TLS_MAX_RETAINED_INTS = (size_t)4 * 1024 * 1024;
        for(auto &b : tls_ngb) {
            if(b.capacity() > NGL_TLS_MAX_RETAINED_INTS) {std::vector<int>().swap(b);}
        }
    } else {
    /* size_t cast required: int * int overflows for num_active > ~4.19M (e.g. fire_m11i
     * gas-per-rank), wrapping to negative int -> ~UINT64_MAX after promotion to size_t. */
    size_t scratch_bytes = na_safe * (size_t)NGL_SCRATCH_STRIDE * sizeof(int);
    size_t counts_bytes  = na_safe * sizeof(int);
    int *d_scratch = nullptr;
    int *d_counts  = nullptr;
    bool scratch_pooled = false;
    if(ngl_scratch_pool_ensure_scratch(na_safe, &d_scratch, &d_counts)) {
        scratch_pool_guard.engage();
        scratch_pooled = true;
    } else {
        d_scratch = (int *) ngl_alloc_device(scratch_bytes, "ngl_pairs_scratch");
        if(!d_scratch) {
            free_query_bufs(d_radii, d_source_pos);
            ngl_build_leave_empty(gnl, num_active, NULL, NULL, NULL, NULL, "the neighbour-walk scratchpad", scratch_bytes);
            return;
        }
        d_counts  = (int *) ngl_alloc_device(counts_bytes, "ngl_pairs_counts");
        if(!d_counts) {
            free_query_bufs(d_radii, d_source_pos);
            ngl_build_leave_empty(gnl, num_active, NULL, NULL, d_scratch, NULL, "the per-active neighbour counts", counts_bytes);
            return;
        }
    }

    /* Drain any prior async GPU work before the passes below. When query_bufs_on_device is
     * true, ngb_gather_queries (parallel_reduce into host scalar bad_ti_cnt) already
     * synchronized the default execution space immediately above. */
    if(!query_bufs_on_device) {Kokkos::fence();}
    /* Fused single pass: BVH walk + write neighbors into per-particle scratchpad.
     * Submitted on the same default execution space as ngb_offsets_scan below; the scan's
     * host scalar reduction synchronizes both passes without an extra mid-build fence. */
    {
        int *scratch = d_scratch;
        int *counts = d_counts;
        int smode = search_mode;
        double sr_fac = search_radius_factor;
        double j_rad_scale = j_kernel_radius_scale;
        const double *radii = d_radii;
        const double *src_pos = d_source_pos;
        const struct SidxSegmentView own_walk = own_view, ghost_walk = ghost_view;
        /* Lanes per query, and queries per team so that a team (one block) holds about 128 lanes. */
        const int lanes_per_query = ngl_walk_lanes_per_query(num_active);
        const int queries_per_team = (lanes_per_query > 1) ? ((128 / lanes_per_query > 1) ? 128 / lanes_per_query : 1) : 1;
        const int n_active_q = num_active;
        const size_t scratch_stride_q = na_safe;
        const auto fused_rows = KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &team) {
            const int aa = team.league_rank() * team.team_size() + team.team_rank();
            if(aa >= n_active_q) {return;}   /* the last team's spare rows (every lane of a row leaves together) */
            double h_i = radii[aa] * sr_fac;
            double pos_i[3] = {src_pos[aa*3+0], src_pos[aa*3+1], src_pos[aa*3+2]};
            int cnt = sidx_search_segments_team(team, own_walk, ghost_walk, pos_i, h_i, j_rad_scale, smode,
                                                &scratch[aa], NGL_SCRATCH_STRIDE, scratch_stride_q);
            Kokkos::single(Kokkos::PerThread(team), [&]() {counts[aa] = cnt;});
        };
        int rows = queries_per_team;
        if(lanes_per_query > 1) {
            const int rows_max = gizmo_gpu_team_size_max_rows(fused_rows, lanes_per_query, 0);
            if(rows > rows_max) {rows = rows_max;}
        }
        if(lanes_per_query > 1 && rows >= 1) {
            const int league = (num_active + rows - 1) / rows;
            Kokkos::parallel_for("ngb_fused_rows", Kokkos::TeamPolicy<>(league, rows, lanes_per_query), fused_rows);
        } else {
            Kokkos::parallel_for("ngb_fused", num_active, KOKKOS_LAMBDA(int aa) {
                double h_i = radii[aa] * sr_fac;
                double pos_i[3] = {src_pos[aa*3+0], src_pos[aa*3+1], src_pos[aa*3+2]};
                int cnt = sidx_search_segments(own_walk, ghost_walk, pos_i, h_i, j_rad_scale, smode,
                                               &scratch[aa], NGL_SCRATCH_STRIDE, scratch_stride_q);
                counts[aa] = cnt;
            });
        }
    }

    /* GPU exclusive prefix scan: counts -> offsets, returning total (synchronizes stream). */
    int64_t total_ll = 0;
    {
        int *counts = d_counts;
        int64_t *offsets = gnl->offsets;
        Kokkos::parallel_scan("ngb_offsets_scan", num_active,
            KOKKOS_LAMBDA(int aa, int64_t &update, const bool final) {
                int64_t v = (int64_t)counts[aa];
                if(final) offsets[aa] = update;
                update += v;
            }, total_ll);
    }
    if(gizmo_gpu_check_last_error("ngb_fused_and_scan", num_active) != 0) {
        if(!scratch_pooled) {
            gizmo_gpu_free_device_unfenced(d_counts);
            gizmo_gpu_free_device_unfenced(d_scratch);
        }
        free_query_bufs(d_radii, d_source_pos);
        ngl_leave_csr_empty(gnl, num_active);
        return;
    }
    if(total_ll < 0 || (uint64_t)total_ll > (uint64_t)(SIZE_MAX / sizeof(int))) {
        fprintf(stderr,
            "[NGL FATAL rank=%d] CSR total_pairs implausible: caller=%s num_active=%d "
            "total_pairs=%lld  search_radius_factor=%g j_kernel_radius_scale=%g\n",
            ThisTask, caller_label ? caller_label : "?", num_active, (long long)total_ll,
            search_radius_factor, j_kernel_radius_scale);
        fflush(stderr);
        endrun(915100);
    }
    int64_t total = total_ll;
    const bool defer_tail_offset_write = (max_pairs < 0 && num_active > 0);
    if(!defer_tail_offset_write) {
        gnl->offsets[num_active] = total;
    }
    gnl->total_pairs = total;

    if(max_pairs >= 0 && fit_sources && total > max_pairs && num_active > 1) {
        int k = 1;
        while(k < num_active && gnl->offsets[k + 1] <= max_pairs) {k++;}
        *fit_sources = k;
        if(!scratch_pooled) {
            gizmo_gpu_free_device_unfenced(d_counts);
            gizmo_gpu_free_device_unfenced(d_scratch);
        }
        scratch_pool_guard.release();
        free_query_bufs(d_radii, d_source_pos);
        query_pool_guard.release();
        ngl_leave_csr_empty(gnl, num_active);
        cpu_charge_child(CPU_NGB_BUILD, cpu_minus_children(timediff(t_entry, my_second()), cpu_rows_child0));
        return;
    }

    /* Allocate CSR neighbors array (length is 64-bit; element type stays int).
     * If allocation fails while borrowing persistent scratch/query pools, release the
     * borrowed pools (offsets[] and total are already finalized) and retry; on success,
     * fill neighbors[] directly via the BVH search (reading P_shared directly if the
     * pooled query buffers were also reclaimed). */
    size_t neighbors_bytes = (size_t)((total > 0) ? total : 1) * sizeof(int);
    gnl->neighbors = ngl_ngb_pool_acquire(neighbors_bytes, "ngl_pairs_neighbors");
    bool direct_rewalk_csr = false;
    if(!gnl->neighbors && (scratch_pooled || (query_bufs_pooled && !has_caller_radii))) {
        if(scratch_pooled) {
            scratch_pool_guard.release();
            d_scratch = nullptr;
            d_counts  = nullptr;
            direct_rewalk_csr = true;
        }
        gpu_ngb_build_scratch_trim_if_idle();
        gnl->neighbors = ngl_ngb_pool_acquire(neighbors_bytes, "ngl_pairs_neighbors");
        if(!gnl->neighbors && query_bufs_pooled && !has_caller_radii) {
            query_pool_guard.release();
            d_radii = nullptr;
            d_source_pos = nullptr;
            query_bufs_on_device = false;
            query_bufs_pooled = false;
            direct_rewalk_csr = true;
            gpu_ngb_build_scratch_trim_if_idle();
            gnl->neighbors = ngl_ngb_pool_acquire(neighbors_bytes, "ngl_pairs_neighbors");
        }
    }
    if(!gnl->neighbors) {
        free_query_bufs(d_radii, d_source_pos);
        ngl_build_leave_empty(gnl, num_active, NULL, NULL,
                              scratch_pooled ? NULL : d_scratch,
                              scratch_pooled ? NULL : d_counts,
                              "the CSR neighbour list", neighbors_bytes);
        return;
    }

    /* Compact: copy from per-particle scratchpad into dense CSR neighbors[], or re-walk directly
     * if the pooled scratchpad (and optionally query buffers) was reclaimed above for neighbors[]. */
    {
        int *scratch = d_scratch;
        int *counts = d_counts;
        int64_t *offsets = gnl->offsets;
        int *neighbors = gnl->neighbors;
        int smode = search_mode;
        double sr_fac = search_radius_factor;
        double j_rad_scale = j_kernel_radius_scale;
        const double *radii = d_radii;
        const double *src_pos = d_source_pos;
        const int *d_act_k = gnl->d_active;
        const struct particle_data *P_dev_k = P_shared;
        const mode_b_radius_policy_t pol_k = radius_policy;
        const struct SidxSegmentView own_walk = own_view, ghost_walk = ghost_view;
        const bool rewalk_all = direct_rewalk_csr;
        const size_t scratch_stride_c = na_safe;
        const int n_act_c = num_active;
        const int64_t total_c = total;
        int compact_err = 0;
        try {
            Kokkos::parallel_for("ngb_compact", num_active, KOKKOS_LAMBDA(int aa) {
                if(aa == 0 && defer_tail_offset_write) {offsets[n_act_c] = total_c;}
                int64_t dst = offsets[aa];
                int n = rewalk_all ? (int)(((aa + 1 < n_act_c) ? offsets[aa + 1] : total_c) - dst) : counts[aa];
                if(!rewalk_all && n <= NGL_SCRATCH_STRIDE) {
                    for(int k = 0; k < n; k++) neighbors[dst + k] = scratch[(size_t)k * scratch_stride_c + (size_t)aa];
                } else if(n > 0) {
                    /* Overflow or reclaimed-pool path: re-walk BVH writing directly into neighbors[] */
                    double h_i, pos_i[3];
                    if(radii && src_pos) {
                        h_i = radii[aa] * sr_fac;
                        pos_i[0] = src_pos[aa*3+0]; pos_i[1] = src_pos[aa*3+1]; pos_i[2] = src_pos[aa*3+2];
                    } else {
                        const int i = d_act_k[aa];
                        h_i = (raw_query_kernel_radius ? (double)P_dev_k[i].KernelRadius : nlr_particle_symmetric_radius(P_dev_k[i], pol_k)) * sr_fac;
                        pos_i[0] = (double) P_dev_k[i].Pos[0];
                        pos_i[1] = (double) P_dev_k[i].Pos[1];
                        pos_i[2] = (double) P_dev_k[i].Pos[2];
                    }
                    sidx_search_segments(own_walk, ghost_walk, pos_i, h_i, j_rad_scale, smode, &neighbors[dst], n);
                }
            });
            Kokkos::fence();
            compact_err = gizmo_gpu_check_last_error("ngb_compact", num_active);
        } catch(...) {
            try { Kokkos::fence("ngb_compact_recover"); }
            catch(...) {
                gizmo_fatal_hard_exit_reviewed(90009003,
                    "ngl_build_impl: ngb_compact recovery fence failed",
                    __FILE__, __LINE__, __FUNCTION__);
            }
            if(gizmo_controlled_stop_local_reason() == NULL) {
                gizmo_request_controlled_stop(90009001, "ngl_build_impl: ngb_compact failed",
                                              __FILE__, __LINE__, __FUNCTION__);
            }
            compact_err = 1;
        }
        if(compact_err != 0) {
            if(!scratch_pooled) {
                gizmo_gpu_free_device_unfenced(d_scratch);
                gizmo_gpu_free_device_unfenced(d_counts);
            }
            scratch_pool_guard.release();
            free_query_bufs(d_radii, d_source_pos);
            if(gnl->offsets) {
                for(int aa = 0; aa <= num_active; aa++) {gnl->offsets[aa] = 0;}
            }
            gnl->total_pairs = 0;
            return;
        }
    }

    /* Free temporaries (stream already fenced above) and release scratch borrow cleanly. */
    if(!scratch_pooled) {
        gizmo_gpu_free_device_unfenced(d_scratch);
        gizmo_gpu_free_device_unfenced(d_counts);
    }
    scratch_pool_guard.release();
    }


    /* Two things may remain to be done to the walk's list, both on one host copy of it.
     *
     * The members it found that are behind the time of this search are drifted to it
     * (Attack C: lazy drift).  A kernel reads each neighbour's predicted state --
     * CellP[j].VelPred / Density / InternalEnergyPred / KernelRadius -- at this time,
     * and drift_particle(j, time1) provides all of it.  Not needed when the pool is
     * already current (pool_current above): every drift would return at once.
     * MEASURED on a production run: on fulldrift steps this sweep was 92.0 billion
     * pool visits with zero members behind, at ~97 s per rank.
     *
     * Then, unless the walk read the index exactly, its list is a superset -- every
     * member the pair test can accept once drifted -- and each row is trimmed to the
     * members that test accepts at their current positions and reaches. */
    struct NglQueryStagingGuard {
        double *radii;
        double *src_pos;
        bool on_device;
        bool pooled;
        void release() {
            if(pooled) {
                src_pos = NULL;
                radii   = NULL;
            } else if(on_device) {
                if(src_pos) {gizmo_gpu_free_device_unfenced(src_pos); src_pos = NULL;}
                if(radii)   {gizmo_gpu_free_device_unfenced(radii);   radii   = NULL;}
            } else {
                if(src_pos) {ngl_shared_pool_release(src_pos, true); src_pos = NULL;}
                if(radii)   {ngl_shared_pool_release(radii,   true); radii   = NULL;}
            }
        }
        ~NglQueryStagingGuard() {release();}
    } query_staging_guard{d_radii, d_source_pos, query_bufs_on_device, query_bufs_pooled};
    const integertime time1 = t_now;
    const int need_drift = !pool_current;
    const int need_trim = !own_frame.exact;
    if(gnl->total_pairs > 0 && gnl->neighbors && (need_drift || need_trim)) {
        bool drift_done_on_gpu = !need_drift;
        bool trim_done_on_gpu  = !need_trim;
        const bool try_gpu_dt = (!gizmo_gpu_default_space_is_host() &&
                                 !callers_array &&
                                 P_shared == P &&
                                 gizmo_particle_storage_is_device_resident() &&
                                 !g_ngl_scratch_pool.closed &&
                                 !g_ngl_scratch_pool.drift_in_use &&
                                 !g_ngl_scratch_pool.trim_in_use);
        if(try_gpu_dt) {
            struct ScopedDevIntBuf {
                int *ptr = nullptr;
                ~ScopedDevIntBuf() { if(ptr) { gizmo_gpu_free_device_unfenced(ptr); } }
                int *release() { int *p = ptr; ptr = nullptr; return p; }
            };
            ScopedDevIntBuf new_ngb_guard;
            NglScopedDevFree ns_g;
            int n_behind = 0;
            const Kokkos::DefaultExecutionSpace dt_ex;
            const struct particle_data *P_dev = P_shared;
            try {
            /* Gate O(num_total) GPU lazy-drift scratch on non-sparse pair work so tiny-N
             * queries stay strictly O(total_pairs) without allocating/clearing num_total HBM. */
            const bool allow_gpu_drift = (gnl->total_pairs >= 4096 && gnl->total_pairs * 8 >= (int64_t)num_total);
            if(need_drift && allow_gpu_drift && num_total > 0) {
                NglPoolBorrowGuard drift_pool_guard(g_ngl_scratch_pool.drift_in_use);
                const size_t nt = (size_t)num_total;
                bool seen_ok = false, beh_ok = false, cnt_ok = false;
                auto compute_drift_need = [&]() -> size_t {
                    seen_ok = (g_ngl_scratch_pool.drift_seen && g_ngl_scratch_pool.drift_seen_cap >= nt);
                    beh_ok  = (g_ngl_scratch_pool.drift_behind && g_ngl_scratch_pool.drift_behind_cap >= nt);
                    cnt_ok  = (g_ngl_scratch_pool.drift_cnt != nullptr);
                    size_t b = 0;
                    if(!seen_ok) b += ngl_alloc_rounded_bytes(nt * sizeof(unsigned int));
                    if(!beh_ok)  b += ngl_alloc_rounded_bytes(nt * sizeof(int));
                    if(!cnt_ok)  b += ngl_alloc_rounded_bytes(sizeof(int));
                    return b;
                };
                /* Preflight while drift_in_use == 0 so undersized prior drift arrays can be
                 * reclaimed under HBM pressure; recompute reuse state before borrowing. */
                size_t add_b = compute_drift_need();
                bool room_ok = (add_b == 0);
                if(add_b > 0) {
                    room_ok = (gizmo_device_has_room(add_b, 0.25) != 0);
                    if(room_ok) {
                        const size_t post_b = compute_drift_need();
                        if(post_b > add_b) {room_ok = (gizmo_device_has_room(post_b, 0.25) != 0);}
                        add_b = post_b;
                    }
                }
                if(room_ok) {
                    drift_pool_guard.engage();
                    if(add_b > 0) {
                        if(!seen_ok) {
                            ns_g.ptr = gizmo_gpu_alloc_device(nt * sizeof(unsigned int), "ngl_drift_seen");
                            if(ns_g.ptr) {
                                unsigned int *ns = (unsigned int *) ns_g.ptr;
                                /* Zero and check BEFORE publishing into the pool so a failed launch
                                 * never leaves an uninitialized stamp table published. ns_g lives
                                 * outside the try block so any thrown exception runs recovery fence
                                 * before ns_g frees the buffer. */
                                Kokkos::parallel_for("ngb_drift_seen_zero", Kokkos::RangePolicy<size_t>(dt_ex, 0, nt),
                                    KOKKOS_LAMBDA(size_t k) { ns[k] = 0u; });
                                dt_ex.fence();
                                if(gizmo_gpu_check_last_error("ngb_drift_seen_zero", (int)((nt > 2000000000ULL) ? 2000000000ULL : nt), 0) == 0) {
                                    if(g_ngl_scratch_pool.drift_seen) {
                                        gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.drift_seen);
                                    }
                                    g_ngl_scratch_pool.drift_seen = (unsigned int *) ns_g.release();
                                    g_ngl_scratch_pool.drift_seen_cap = nt;
                                    g_ngl_scratch_pool.drift_seen_gen = 0;
                                    seen_ok = true;
                                } else {
                                    gizmo_gpu_free_device_unfenced(ns_g.release());
                                }
                            }
                        }
                        if(seen_ok && !beh_ok) {
                            NglScopedDevFree nb_g;
                            nb_g.ptr = gizmo_gpu_alloc_device(nt * sizeof(int), "ngl_drift_behind");
                            if(nb_g.ptr) {
                                if(g_ngl_scratch_pool.drift_behind) {
                                    dt_ex.fence("ngl_drift_behind_grow");
                                    gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.drift_behind);
                                }
                                g_ngl_scratch_pool.drift_behind = (int *) nb_g.release();
                                g_ngl_scratch_pool.drift_behind_cap = nt;
                                beh_ok = true;
                            }
                        }
                        if(seen_ok && beh_ok && !cnt_ok) {
                            g_ngl_scratch_pool.drift_cnt = (int *) gizmo_gpu_alloc_device(sizeof(int), "ngl_drift_cnt");
                            cnt_ok = (g_ngl_scratch_pool.drift_cnt != nullptr);
                        }
                    }
                }
                if(seen_ok && beh_ok && cnt_ok) {
                    unsigned int *d_seen = g_ngl_scratch_pool.drift_seen;
                    int *d_behind = g_ngl_scratch_pool.drift_behind;
                    int *d_cnt = g_ngl_scratch_pool.drift_cnt;
                    if(++g_ngl_scratch_pool.drift_seen_gen == 0u) {
                        const size_t cap = g_ngl_scratch_pool.drift_seen_cap;
                        Kokkos::parallel_for("ngb_drift_seen_wrap", Kokkos::RangePolicy<size_t>(dt_ex, 0, cap),
                            KOKKOS_LAMBDA(size_t k) { d_seen[k] = 0u; });
                        g_ngl_scratch_pool.drift_seen_gen = 1u;
                    }
                    const unsigned int gen = g_ngl_scratch_pool.drift_seen_gen;
                    Kokkos::deep_copy(dt_ex,
                        Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_cnt, 1), 0);
                    const int *d_ngb = gnl->neighbors;
                    const int64_t npairs = gnl->total_pairs;
                    const int gh_curr = ghosts_current;
                    const int gh_base = ghost_base;
                    const int ntot = num_total;
                    Kokkos::parallel_for("ngb_collect_behind_gpu", Kokkos::RangePolicy<int64_t>(dt_ex, 0, npairs),
                        KOKKOS_LAMBDA(int64_t idx_n) {
                            const int j = d_ngb[idx_n];
                            if(j < 0 || j >= ntot) return;
                            if(gh_curr && j >= gh_base) return;
                            if(P_dev[j].Ti_current == time1) return;
                            if(Kokkos::atomic_exchange(&d_seen[j], gen) != gen) {
                                const int pos = Kokkos::atomic_fetch_add(d_cnt, 1);
                                d_behind[pos] = j;
                            }
                        });
                    n_behind = 0;
                    Kokkos::deep_copy(dt_ex,
                        Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(&n_behind, 1),
                        Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_cnt, 1));
                    dt_ex.fence("ngb_collect_behind_cnt");
                    if(gizmo_gpu_check_last_error("ngb_collect_behind_gpu", (int)((npairs > 2000000000LL) ? 2000000000LL : npairs), 0) == 0) {
                        if(n_behind > 0) {
                            NglPoolBorrowGuard drift_host_guard(g_ngl_scratch_pool.drift_host_in_use);
                            drift_host_guard.engage();
                            auto &pool_behind_gpu = g_ngl_scratch_pool.drift_behind_host;
                            pool_behind_gpu.resize((size_t)n_behind);
                            Kokkos::deep_copy(dt_ex,
                                Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(pool_behind_gpu.data(), (size_t)n_behind),
                                Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_behind, (size_t)n_behind));
                            dt_ex.fence("ngb_collect_behind_idx");
                            /* Device collection buffers are now idle; unpin them before drift_particles_batch
                             * so HBM pressure can reclaim them while drift_behind_host stays pinned. */
                            drift_pool_guard.release();
                            if(drift_particles_batch(pool_behind_gpu.data(), n_behind, time1) != 0) {
                                if(gizmo_controlled_stop_local_reason() == NULL) {
                                    gizmo_request_controlled_stop(90009001, "ngb_collect_behind_gpu: drift_particles_batch failed",
                                                                  __FILE__, __LINE__, __FUNCTION__);
                                }
                                if(gnl->offsets) {
                                    for(int aa = 0; aa <= num_active; aa++) {gnl->offsets[aa] = 0;}
                                }
                                gnl->total_pairs = 0;
                                drift_done_on_gpu = true;
                                trim_done_on_gpu  = true;
                            } else {
                                gizmo_mark_kernel_radius_dirty_indices(pool_behind_gpu.data(), n_behind);
                                ghost_write_detector_resnapshot_after_lazy_drift();
                                drift_done_on_gpu = true;
                            }
                        } else {
                            ghost_write_detector_resnapshot_after_lazy_drift();
                            drift_done_on_gpu = true;
                        }
                    }
                }
            }
            if(need_trim && !trim_done_on_gpu && drift_done_on_gpu && num_active > 0) {
                NglPoolBorrowGuard trim_pool_guard(g_ngl_scratch_pool.trim_in_use);
                const size_t na_p1 = (size_t)num_active + 1;
                const int64_t old_total = gnl->total_pairs;
                const size_t kept_b = ngl_alloc_rounded_bytes(na_p1 * sizeof(int64_t));
                const size_t mask_b = ngl_alloc_rounded_bytes((size_t)old_total);
                bool kept_ok = (g_ngl_scratch_pool.trim_kept && g_ngl_scratch_pool.trim_kept_cap >= na_p1);
                bool mask_ok = (g_ngl_scratch_pool.trim_keep && g_ngl_scratch_pool.trim_keep_cap >= (size_t)old_total);
                /* Preflight both required trim_kept and optional trim_keep BEFORE engaging
                 * trim_pool_guard so an idle undersized trim_keep/trim_kept never blocks its own
                 * replacement under HBM pressure; recompute both after reclamation. */
                bool admit_kept = kept_ok;
                bool admit_mask = mask_ok;
                const size_t need_both_b = (kept_ok ? 0 : kept_b) + (mask_ok ? 0 : mask_b);
                if(need_both_b > 0) {
                    if(gizmo_device_has_room(need_both_b, 0.25)) {
                        kept_ok = (g_ngl_scratch_pool.trim_kept && g_ngl_scratch_pool.trim_kept_cap >= na_p1);
                        mask_ok = (g_ngl_scratch_pool.trim_keep && g_ngl_scratch_pool.trim_keep_cap >= (size_t)old_total);
                        const size_t post_both_b = (kept_ok ? 0 : kept_b) + (mask_ok ? 0 : mask_b);
                        if(post_both_b <= need_both_b || gizmo_device_has_room(post_both_b, 0.25)) {
                            admit_kept = true;
                            admit_mask = true;
                        } else {
                            admit_kept = kept_ok || (gizmo_device_has_room(kept_b, 0.25) != 0);
                            admit_mask = mask_ok;
                        }
                    } else {
                        kept_ok = (g_ngl_scratch_pool.trim_kept && g_ngl_scratch_pool.trim_kept_cap >= na_p1);
                        mask_ok = (g_ngl_scratch_pool.trim_keep && g_ngl_scratch_pool.trim_keep_cap >= (size_t)old_total);
                        admit_kept = kept_ok || (gizmo_device_has_room(kept_b, 0.25) != 0);
                        admit_mask = mask_ok;
                    }
                }
                if(admit_kept) {
                    trim_pool_guard.engage();
                    kept_ok = (g_ngl_scratch_pool.trim_kept && g_ngl_scratch_pool.trim_kept_cap >= na_p1);
                    if(!kept_ok) {
                        NglScopedDevFree nk_g;
                        nk_g.ptr = gizmo_gpu_alloc_device(na_p1 * sizeof(int64_t), "ngl_trim_kept");
                        if(nk_g.ptr) {
                            if(g_ngl_scratch_pool.trim_kept) {
                                dt_ex.fence("ngl_trim_kept_grow");
                                gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.trim_kept);
                            }
                            g_ngl_scratch_pool.trim_kept = (int64_t *) nk_g.release();
                            g_ngl_scratch_pool.trim_kept_cap = na_p1;
                            kept_ok = true;
                        }
                    }
                }
                if(kept_ok) {
                    unsigned char *d_keep_mask = nullptr;
                    if(g_ngl_scratch_pool.trim_keep && g_ngl_scratch_pool.trim_keep_cap >= (size_t)old_total) {
                        d_keep_mask = g_ngl_scratch_pool.trim_keep;
                    } else if(admit_mask) {
                        NglScopedDevFree nm_g;
                        nm_g.ptr = gizmo_gpu_alloc_device((size_t)old_total, "ngl_trim_keep");
                        if(nm_g.ptr) {
                            if(g_ngl_scratch_pool.trim_keep) {
                                dt_ex.fence("ngl_trim_keep_grow");
                                gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.trim_keep);
                            }
                            unsigned char *nm = (unsigned char *) nm_g.release();
                            g_ngl_scratch_pool.trim_keep = nm;
                            g_ngl_scratch_pool.trim_keep_cap = (size_t)old_total;
                            d_keep_mask = nm;
                        }
                    }
                    int64_t *d_kept = g_ngl_scratch_pool.trim_kept;
                    int64_t *old_off = gnl->offsets;
                    const int *old_ngb = gnl->neighbors;
                    const double *radii_t = d_radii;
                    const double *src_pos_t = d_source_pos;
                    const int *d_act_t = gnl->d_active;
                    const double rfac_t = search_radius_factor;
                    const int smode_t = search_mode;
                    const int tbm_t = type_bitmask;
                    const mode_b_radius_policy_t pol_t = radius_policy;
                    const double jscale_t = j_kernel_radius_scale;
                    const int first_ex = walk_ghosts ? ghost_base : num_total;
                    const int na_t = num_active;
                    const int lanes_t = ngl_walk_lanes_per_query(num_active);
                    const int rows_t = (lanes_t > 1) ? ((128 / lanes_t > 1) ? 128 / lanes_t : 1) : 1;

                    if(lanes_t > 1) {
                        const int league_t = (num_active + rows_t - 1) / rows_t;
                        Kokkos::parallel_for("ngb_trim_count_team", Kokkos::TeamPolicy<>(dt_ex, league_t, rows_t, lanes_t),
                            KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &team) {
                                const int aa = team.league_rank() * team.team_size() + team.team_rank();
                                if(aa >= na_t) return;
                                const int64_t lo = old_off[aa];
                                const int64_t hi = old_off[aa + 1];
                                const int len = (int)(hi - lo);
                                double R, qx, qy, qz;
                                if(radii_t && src_pos_t) {
                                    R = radii_t[aa] * rfac_t;
                                    qx = src_pos_t[aa*3+0]; qy = src_pos_t[aa*3+1]; qz = src_pos_t[aa*3+2];
                                } else {
                                    const int i = d_act_t[aa];
                                    R = (raw_query_kernel_radius ? (double)P_dev[i].KernelRadius : nlr_particle_symmetric_radius(P_dev[i], pol_t)) * rfac_t;
                                    qx = (double)P_dev[i].Pos[0]; qy = (double)P_dev[i].Pos[1]; qz = (double)P_dev[i].Pos[2];
                                }
                                int kept_cnt = 0;
                                Kokkos::parallel_reduce(Kokkos::ThreadVectorRange(team, len),
                                    [&](const int s, int &l_cnt) {
                                        const int j = old_ngb[lo + s];
                                        int ok = 1;
                                        if(j < first_ex) {
                                            const struct particle_data &pj = P_dev[j];
                                            if(!((1 << pj.Type) & tbm_t)) {
                                                ok = 0;
                                            } else {
                                                const double h_j = (smode_t == NGB_SEARCH_ONEWAY) ? 0.0
                                                                 : nlr_particle_symmetric_radius(pj, pol_t) * jscale_t;
                                                ok = gx_pair_accept_wrap_and_test(qx - (double)pj.Pos[0],
                                                                                  qy - (double)pj.Pos[1],
                                                                                  qz - (double)pj.Pos[2],
                                                                                  R, h_j, smode_t) ? 1 : 0;
                                            }
                                        }
                                        if(d_keep_mask) d_keep_mask[lo + s] = (unsigned char)ok;
                                        l_cnt += ok;
                                    }, kept_cnt);
                                Kokkos::single(Kokkos::PerThread(team), [&]() { d_kept[aa] = (int64_t)kept_cnt; });
                            });
                    } else {
                        Kokkos::parallel_for("ngb_trim_count_gpu", Kokkos::RangePolicy<>(dt_ex, 0, num_active),
                            KOKKOS_LAMBDA(int aa) {
                                const int64_t lo = old_off[aa];
                                const int64_t hi = old_off[aa + 1];
                                double R, qx, qy, qz;
                                if(radii_t && src_pos_t) {
                                    R = radii_t[aa] * rfac_t;
                                    qx = src_pos_t[aa*3+0]; qy = src_pos_t[aa*3+1]; qz = src_pos_t[aa*3+2];
                                } else {
                                    const int i = d_act_t[aa];
                                    R = (raw_query_kernel_radius ? (double)P_dev[i].KernelRadius : nlr_particle_symmetric_radius(P_dev[i], pol_t)) * rfac_t;
                                    qx = (double)P_dev[i].Pos[0]; qy = (double)P_dev[i].Pos[1]; qz = (double)P_dev[i].Pos[2];
                                }
                                int64_t kept_cnt = 0;
                                for(int64_t n = lo; n < hi; n++) {
                                    const int j = old_ngb[n];
                                    int ok = 1;
                                    if(j < first_ex) {
                                        const struct particle_data &pj = P_dev[j];
                                        if(!((1 << pj.Type) & tbm_t)) {
                                            ok = 0;
                                        } else {
                                            const double h_j = (smode_t == NGB_SEARCH_ONEWAY) ? 0.0
                                                             : nlr_particle_symmetric_radius(pj, pol_t) * jscale_t;
                                            ok = gx_pair_accept_wrap_and_test(qx - (double)pj.Pos[0],
                                                                              qy - (double)pj.Pos[1],
                                                                              qz - (double)pj.Pos[2],
                                                                              R, h_j, smode_t) ? 1 : 0;
                                        }
                                    }
                                    if(d_keep_mask) d_keep_mask[n] = (unsigned char)ok;
                                    kept_cnt += ok;
                                }
                                d_kept[aa] = kept_cnt;
                            });
                    }
                    int64_t new_total = 0;
                    Kokkos::parallel_scan("ngb_trim_scan_gpu", Kokkos::RangePolicy<>(dt_ex, 0, num_active),
                        KOKKOS_LAMBDA(int aa, int64_t &update, const bool final) {
                            const int64_t v = d_kept[aa];
                            if(final) d_kept[aa] = update;
                            update += v;
                        }, new_total);
                    if(gizmo_gpu_check_last_error("ngb_trim_count_scan", num_active, 0) == 0) {
                        if(new_total == old_total) {
                            /* 0-copy fast path: every pair survived exact trim! */
                            trim_done_on_gpu = true;
                        } else if(new_total == 0) {
                            for(int aa = 0; aa <= num_active; aa++) old_off[aa] = 0;
                            gnl->total_pairs = 0;
                            trim_done_on_gpu = true;
                        } else {
                            new_ngb_guard.ptr = (int *) ngl_alloc_device((size_t)new_total * sizeof(int), "ngl_pairs_trimmed");
                            if(!new_ngb_guard.ptr && g_ngl_scratch_pool.trim_keep) {
                                /* Release optional keep mask (already idle after ngb_trim_scan_gpu)
                                 * and retry compaction using the predicate-recompute fallback. */
                                dt_ex.fence("ngb_trim_release_mask");
                                gizmo_gpu_free_device_unfenced(g_ngl_scratch_pool.trim_keep);
                                g_ngl_scratch_pool.trim_keep = nullptr;
                                g_ngl_scratch_pool.trim_keep_cap = 0;
                                d_keep_mask = nullptr;
                                new_ngb_guard.ptr = (int *) ngl_alloc_device((size_t)new_total * sizeof(int), "ngl_pairs_trimmed");
                            }
                            int *new_ngb = new_ngb_guard.ptr;
                            if(new_ngb) {
                                if(lanes_t > 1) {
                                    const int league_t = (num_active + rows_t - 1) / rows_t;
                                    Kokkos::parallel_for("ngb_trim_compact_team", Kokkos::TeamPolicy<>(dt_ex, league_t, rows_t, lanes_t),
                                        KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &team) {
                                            const int aa = team.league_rank() * team.team_size() + team.team_rank();
                                            if(aa >= na_t) return;
                                            const int64_t lo = old_off[aa];
                                            const int64_t hi = old_off[aa + 1];
                                            const int len = (int)(hi - lo);
                                            const int64_t dst = d_kept[aa];
                                            double R = 0.0, qx = 0.0, qy = 0.0, qz = 0.0;
                                            if(!d_keep_mask) {
                                                if(radii_t && src_pos_t) {
                                                    R = radii_t[aa] * rfac_t;
                                                    qx = src_pos_t[aa*3+0]; qy = src_pos_t[aa*3+1]; qz = src_pos_t[aa*3+2];
                                                } else {
                                                    const int i = d_act_t[aa];
                                                    R = (raw_query_kernel_radius ? (double)P_dev[i].KernelRadius : nlr_particle_symmetric_radius(P_dev[i], pol_t)) * rfac_t;
                                                    qx = (double)P_dev[i].Pos[0]; qy = (double)P_dev[i].Pos[1]; qz = (double)P_dev[i].Pos[2];
                                                }
                                            }
                                            Kokkos::parallel_scan(Kokkos::ThreadVectorRange(team, len),
                                                [&](const int s, int &before, const bool final) {
                                                    const int j = old_ngb[lo + s];
                                                    int ok = 1;
                                                    if(d_keep_mask) {
                                                        ok = d_keep_mask[lo + s] ? 1 : 0;
                                                    } else if(j < first_ex) {
                                                        const struct particle_data &pj = P_dev[j];
                                                        if(!((1 << pj.Type) & tbm_t)) {
                                                            ok = 0;
                                                        } else {
                                                            const double h_j = (smode_t == NGB_SEARCH_ONEWAY) ? 0.0
                                                                             : nlr_particle_symmetric_radius(pj, pol_t) * jscale_t;
                                                            ok = gx_pair_accept_wrap_and_test(qx - (double)pj.Pos[0],
                                                                                              qy - (double)pj.Pos[1],
                                                                                              qz - (double)pj.Pos[2],
                                                                                              R, h_j, smode_t) ? 1 : 0;
                                                        }
                                                    }
                                                    if(ok) {
                                                        if(final) new_ngb[dst + before] = j;
                                                        before++;
                                                    }
                                                });
                                        });
                                } else {
                                    Kokkos::parallel_for("ngb_trim_compact_gpu", Kokkos::RangePolicy<>(dt_ex, 0, num_active),
                                        KOKKOS_LAMBDA(int aa) {
                                            const int64_t lo = old_off[aa];
                                            const int64_t hi = old_off[aa + 1];
                                            int64_t w = d_kept[aa];
                                            double R = 0.0, qx = 0.0, qy = 0.0, qz = 0.0;
                                            if(!d_keep_mask) {
                                                if(radii_t && src_pos_t) {
                                                    R = radii_t[aa] * rfac_t;
                                                    qx = src_pos_t[aa*3+0]; qy = src_pos_t[aa*3+1]; qz = src_pos_t[aa*3+2];
                                                } else {
                                                    const int i = d_act_t[aa];
                                                    R = (raw_query_kernel_radius ? (double)P_dev[i].KernelRadius : nlr_particle_symmetric_radius(P_dev[i], pol_t)) * rfac_t;
                                                    qx = (double)P_dev[i].Pos[0]; qy = (double)P_dev[i].Pos[1]; qz = (double)P_dev[i].Pos[2];
                                                }
                                            }
                                            for(int64_t n = lo; n < hi; n++) {
                                                const int j = old_ngb[n];
                                                int ok = 1;
                                                if(d_keep_mask) {
                                                    ok = d_keep_mask[n] ? 1 : 0;
                                                } else if(j < first_ex) {
                                                    const struct particle_data &pj = P_dev[j];
                                                    if(!((1 << pj.Type) & tbm_t)) {
                                                        ok = 0;
                                                    } else {
                                                        const double h_j = (smode_t == NGB_SEARCH_ONEWAY) ? 0.0
                                                                         : nlr_particle_symmetric_radius(pj, pol_t) * jscale_t;
                                                        ok = gx_pair_accept_wrap_and_test(qx - (double)pj.Pos[0],
                                                                                          qy - (double)pj.Pos[1],
                                                                                          qz - (double)pj.Pos[2],
                                                                                          R, h_j, smode_t) ? 1 : 0;
                                                    }
                                                }
                                                if(ok) new_ngb[w++] = j;
                                            }
                                        });
                                }
                                dt_ex.fence("ngb_trim_compact_done");
                                if(gizmo_gpu_check_last_error("ngb_trim_compact_gpu", num_active, 0) == 0) {
                                    /* Commit offsets only AFTER compaction kernel succeeded cleanly so a
                                     * compaction failure never leaves live CSR offsets mismatched. */
                                    Kokkos::deep_copy(dt_ex,
                                        Kokkos::View<int64_t*, GIZMO_KOKKOS_SHARED_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(old_off, (size_t)num_active),
                                        Kokkos::View<const int64_t*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_kept, (size_t)num_active));
                                    dt_ex.fence("ngb_trim_off_done");
                                    if(gizmo_gpu_check_last_error("ngb_trim_off_d2h", num_active, 0) == 0) {
                                        old_off[num_active] = new_total;
                                        ngl_ngb_pool_release(gnl->neighbors, true);
                                        gnl->neighbors = new_ngb_guard.release();
                                        gnl->total_pairs = new_total;
                                        trim_done_on_gpu = true;
                                    } else {
                                        if(gizmo_controlled_stop_local_reason() == NULL) {
                                            gizmo_request_controlled_stop(90009001, "ngb_trim_off_d2h: offset commit failed",
                                                                          __FILE__, __LINE__, __FUNCTION__);
                                        }
                                        for(int aa = 0; aa <= num_active; aa++) {old_off[aa] = 0;}
                                        gnl->total_pairs = 0;
                                        trim_done_on_gpu = true;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            } catch(...) {
                try { Kokkos::fence("ngb_drift_trim_gpu_recover"); }
                catch(...) {
                    gizmo_fatal_hard_exit_reviewed(90009003,
                        "ngl_build_impl: GPU drift/trim recovery fence failed",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                if(gizmo_controlled_stop_local_reason() == NULL) {
                    gizmo_request_controlled_stop(90009001, "ngl_build_impl: GPU drift/trim failed",
                                                  __FILE__, __LINE__, __FUNCTION__);
                }
                if(gnl->offsets) {
                    for(int aa = 0; aa <= num_active; aa++) {gnl->offsets[aa] = 0;}
                }
                gnl->total_pairs = 0;
                drift_done_on_gpu = true;
                trim_done_on_gpu  = true;
            }
        }
        if(!drift_done_on_gpu || !trim_done_on_gpu) {
        std::vector<int> ngb_host;
        const int *ngb_read = NULL;
        bool host_copy_ok = true;
        if(gizmo_gpu_default_space_is_host() && trim_done_on_gpu) {
            ngb_read = gnl->neighbors;
        } else {
            try {
                ngb_host.resize((size_t)gnl->total_pairs);
                gpu_ngb_copy_neighbors_to_host(gnl, ngb_host.data());
                ngb_read = ngb_host.data();
            } catch(const std::bad_alloc &) {
                host_copy_ok = false;
                if(gizmo_controlled_stop_local_reason() == NULL) {
                    gizmo_request_controlled_stop(90009001,
                        "gpu_ngb_list_build: host OOM copying neighbor list for lazy-drift/trim fallback",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                if(gnl->offsets) {
                    for(int aa = 0; aa <= num_active; aa++) {gnl->offsets[aa] = 0;}
                }
                gnl->total_pairs = 0;
                drift_done_on_gpu = true;
                trim_done_on_gpu  = true;
            }
        }
        if(host_copy_ok && !drift_done_on_gpu) {
            /* Ghosts imported for this step were advanced to the current time by
             * their owners before being packed, so the whole imported segment is
             * already current and there is nothing to confirm per ghost. The pool's
             * stamp is compared against the time THIS call needs rather than trusted
             * on its own, so a pool carried over from an earlier time still gets
             * checked particle by particle.  The imported particles start at
             * ghost_base whatever count the caller passed. */
            /* Collect the distinct members that are behind, then advance them in one
             * threaded pass, rather than calling drift_particle once per visit.
             *
             * The drift is real per-particle work -- it runs the implicit
             * thermochemistry solve through set_eos_pressure -- so it must not be
             * strictly serial. A member appears once per PAIR, and two threads
             * testing one particle's Ti_current before either writes would advance
             * it twice, so the distinct set is established first. The stamp is
             * generation-counted and never needs clearing between calls.
             *
             * MEASURED on a production run: this leaves the loop's own rank skew at
             * a tenth of what the per-visit form generated, and that skew was being
             * absorbed by the convergence barrier downstream. */
            static std::vector<unsigned int> pool_seen;
            static unsigned int pool_seen_gen = 0;
            static std::vector<int> pool_behind;
            pool_behind.clear();
            /* Keep sparse tiny-N lazy-drift strictly O(total_pairs) instead of zero-initializing
             * an O(num_total) host stamp table on first use or growth. */
            const bool sparse_host_dedup = (gnl->total_pairs * 8 < (int64_t)num_total);
            if(sparse_host_dedup) {
                bool sparse_ok = false;
                try {
                    for(int64_t idx_n = 0; idx_n < gnl->total_pairs; idx_n++) {
                        int j = ngb_read[idx_n];
                        if(j < 0 || j >= num_total) continue;
                        if(ghosts_current && j >= ghost_base) continue;
                        if(P[j].Ti_current != time1) {pool_behind.push_back(j);}
                    }
                    /* Deterministic worst-case O(B) 4-pass 8-bit LSD radix deduplication
                     * on non-negative particle indices (B <= total_pairs). */
                    const size_t n_raw_b = pool_behind.size();
                    if(n_raw_b > 1) {
                        std::vector<int> tmp_b(n_raw_b);
                        int *src_b = pool_behind.data();
                        int *dst_b = tmp_b.data();
                        for(int pass = 0; pass < 4; pass++) {
                            const int shift = pass * 8;
                            size_t cnt[256] = {};
                            for(size_t k = 0; k < n_raw_b; k++) {cnt[((unsigned int)src_b[k] >> shift) & 0xFFu]++;}
                            size_t sum = 0;
                            for(int b = 0; b < 256; b++) {const size_t c = cnt[b]; cnt[b] = sum; sum += c;}
                            for(size_t k = 0; k < n_raw_b; k++) {
                                const int v = src_b[k];
                                dst_b[cnt[((unsigned int)v >> shift) & 0xFFu]++] = v;
                            }
                            int *sw = src_b; src_b = dst_b; dst_b = sw;
                        }
                        /* 4 passes leave sorted output in pool_behind.data(). */
                        size_t w = 1;
                        for(size_t k = 1; k < n_raw_b; k++) {
                            if(pool_behind[k] != pool_behind[w - 1]) {pool_behind[w++] = pool_behind[k];}
                        }
                        pool_behind.resize(w);
                    }
                    sparse_ok = true;
                } catch(const std::bad_alloc &) {
                    pool_behind.clear();
                    if(gizmo_controlled_stop_local_reason() == NULL) {
                        gizmo_request_controlled_stop(90009001,
                            "gpu_ngb_list_build: host OOM during sparse lazy-drift dedup",
                            __FILE__, __LINE__, __FUNCTION__);
                    }
                    if(gnl->offsets) {
                        for(int aa = 0; aa <= num_active; aa++) {gnl->offsets[aa] = 0;}
                    }
                    gnl->total_pairs = 0;
                    trim_done_on_gpu = true;
                }
                if(!sparse_ok) {pool_behind.clear();}
            } else {
                try {
                    if((int)pool_seen.size() < num_total) {pool_seen.assign((size_t)num_total, 0u);}
                    if(++pool_seen_gen == 0u) {std::fill(pool_seen.begin(), pool_seen.end(), 0u); pool_seen_gen = 1u;}
                    for(int64_t idx_n = 0; idx_n < gnl->total_pairs; idx_n++) {
                        int j = ngb_read[idx_n];
                        if(j < 0 || j >= num_total) continue;
                        if(ghosts_current && j >= ghost_base) continue;
                        if(pool_seen[(size_t)j] == pool_seen_gen) continue;
                        pool_seen[(size_t)j] = pool_seen_gen;
                        if(P[j].Ti_current != time1) {pool_behind.push_back(j);}
                    }
                } catch(const std::bad_alloc &) {
                    pool_behind.clear();
                    if(gizmo_controlled_stop_local_reason() == NULL) {
                        gizmo_request_controlled_stop(90009001,
                            "gpu_ngb_list_build: host OOM during dense lazy-drift dedup",
                            __FILE__, __LINE__, __FUNCTION__);
                    }
                    if(gnl->offsets) {
                        for(int aa = 0; aa <= num_active; aa++) {gnl->offsets[aa] = 0;}
                    }
                    gnl->total_pairs = 0;
                    trim_done_on_gpu = true;
                }
            }
            {
                const int n_behind = (int)pool_behind.size();
                const int *behind_idx = pool_behind.data();
                if(n_behind > 0 && drift_particles_batch(behind_idx, n_behind, time1) != 0) {
                    if(gizmo_controlled_stop_local_reason() == NULL) {
                        gizmo_request_controlled_stop(90009001, "ngl_build_impl: host lazy-drift drift_particles_batch failed",
                                                      __FILE__, __LINE__, __FUNCTION__);
                    }
                    if(gnl->offsets) {
                        for(int aa = 0; aa <= num_active; aa++) {gnl->offsets[aa] = 0;}
                    }
                    gnl->total_pairs = 0;
                    trim_done_on_gpu = true;
                } else {
                    /* The drift moved the KernelRadius of exactly the members it advanced, so
                     * those are the radii to mark dirty; a member it left alone kept its own. */
                    gizmo_mark_kernel_radius_dirty_indices(pool_behind.data(), n_behind);
                    /* Move detector baseline past the lazy drift's Ti_current/Pos updates
                     * — those are predicted-state setup, not kernel writes that need
                     * writeback. Subsequent kernel-side writes to ghost particles will
                     * still be flagged by ghost_write_detector_end(). No-op when
                     * GIZMO_GPU_ARENA_DEBUG is undefined or detector is inactive. */
                    ghost_write_detector_resnapshot_after_lazy_drift();
                }
            }
        }
        if(!trim_done_on_gpu) {
            std::vector<double> trim_r_host, trim_sp_host;
            const double *trim_r  = d_radii;
            const double *trim_sp = d_source_pos;
            if(!trim_r || !trim_sp || query_bufs_on_device) {
                trim_r_host.resize((size_t) num_active);
                trim_sp_host.resize((size_t) num_active * 3ULL);
                for(int aa = 0; aa < num_active; aa++) {
                    const int i = active_indices_host[aa];
                    trim_r_host[(size_t) aa] = search_radii_host ? search_radii_host[aa]
                                             : (raw_query_kernel_radius ? (double)P[i].KernelRadius : nlr_particle_symmetric_radius(P[i], radius_policy));
                    trim_sp_host[(size_t) aa * 3ULL + 0] = (double) P[i].Pos[0];
                    trim_sp_host[(size_t) aa * 3ULL + 1] = (double) P[i].Pos[1];
                    trim_sp_host[(size_t) aa * 3ULL + 2] = (double) P[i].Pos[2];
                }
                trim_r  = trim_r_host.data();
                trim_sp = trim_sp_host.data();
            }
            ngl_trim_rows_to_exact(gnl, ngb_host, num_active, trim_sp, trim_r, search_radius_factor,
                                   search_mode, type_bitmask, radius_policy, j_kernel_radius_scale, P_shared,
                                   walk_ghosts ? ghost_base : num_total);
        }
        }
    }
    query_staging_guard.release();
    query_pool_guard.release();

    /* Release this call's own index now, so its fence and frees are charged to this
     * build (the release at scope exit then finds nothing to do). */
    gpu_spatial_index_free(&local_idx);

    /* Charge list-build wall, less any kernel time already charged inside it,
     * so the two rows never overlap. */
    cpu_charge_child(CPU_NGB_BUILD, cpu_minus_children(timediff(t_entry, my_second()), cpu_rows_child0));
}


void gpu_ngb_list_free(gpu_neighbor_list_t *gnl)
{
    const bool any = (gnl->neighbors || gnl->offsets || gnl->d_active);
    if(any && !gizmo_gpu_default_space_is_host()) {
        try { Kokkos::fence("ngl_list_free"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "gpu_ngb_list_free: fence failed before releasing neighbor list buffers",
                __FILE__, __LINE__, __FUNCTION__);
        }
    }
    if(gnl->neighbors) ngl_ngb_pool_release(gnl->neighbors, true);
    if(gnl->offsets)   ngl_shared_pool_release(gnl->offsets, true);
    if(gnl->d_active)  ngl_shared_pool_release(gnl->d_active, true);
    gnl->neighbors = NULL;
    gnl->offsets = NULL;
    gnl->d_active = NULL;
    gnl->num_active = 0;
    gnl->total_pairs = 0;
}

/* Copy gnl->neighbors (DEVICE_SPACE) into a host buffer. Caller owns host_dest.
   For host-side per-source loops (radfb_local, merge_split, density.cc:868
   HYDRO_VOLUME_CORRECTIONS path, turb_powerspectra, twopoint) that index
   neighbors[] from CPU code. */
void gpu_ngb_copy_neighbors_to_host(const gpu_neighbor_list_t *gnl, int *host_dest)
{
    if(!host_dest || !gnl || gnl->total_pairs <= 0 || !gnl->neighbors) {return;}
    Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
        h(host_dest, (size_t)gnl->total_pairs);
    Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
        d(gnl->neighbors, (size_t)gnl->total_pairs);
    Kokkos::deep_copy(h, d);
}

#if defined(GALSF_FB_FIRE_RT_HIIHEATING)
namespace {
template<typename T>
using HiiDeviceBuffer = Kokkos::View<T*, GIZMO_KOKKOS_DEVICE_SPACE>;

template<typename T, typename Space>
using HiiBufferSpan = Kokkos::View<T*, Space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

struct {
    HiiDeviceBuffer<double> src_pos, src_r2;
    HiiDeviceBuffer<int64_t> counts, out_offsets;
    HiiDeviceBuffer<uint8_t> kept_mask;
    HiiDeviceBuffer<gpu_hii_cand_t> out_cands;
    HiiDeviceBuffer<signed char> row_status;
    HiiDeviceBuffer<int> host_candidate_indices;
    Kokkos::View<HIIHostCandData*, GIZMO_KOKKOS_PINNED_HOST_SPACE> host_candidates;
    Kokkos::View<int64_t*, GIZMO_KOKKOS_PINNED_HOST_SPACE> host_offsets;
    Kokkos::View<gpu_hii_cand_t*, GIZMO_KOKKOS_PINNED_HOST_SPACE> host_cands;
    Kokkos::View<signed char*, GIZMO_KOKKOS_PINNED_HOST_SPACE> host_row_status;
    std::vector<double> host_r2;
} hii_buffers;
bool hii_buffers_in_use = false;

int gpu_ngb_filter_hii_trim_if_idle_(void)
{
    if(hii_buffers_in_use) {return 0;}
    const bool has_any = hii_buffers.src_pos.extent(0) > 0 || hii_buffers.src_r2.extent(0) > 0 ||
                         hii_buffers.counts.extent(0) > 0 || hii_buffers.out_offsets.extent(0) > 0 ||
                         hii_buffers.kept_mask.extent(0) > 0 || hii_buffers.out_cands.extent(0) > 0 ||
                         hii_buffers.row_status.extent(0) > 0 ||
                         hii_buffers.host_candidate_indices.extent(0) > 0 || hii_buffers.host_candidates.extent(0) > 0 ||
                         hii_buffers.host_offsets.extent(0) > 0 || hii_buffers.host_cands.extent(0) > 0 ||
                         hii_buffers.host_row_status.extent(0) > 0 || !hii_buffers.host_r2.empty();
    if(!has_any) {return 0;}
    Kokkos::fence("gpu_ngb_filter_hii_trim");
    hii_buffers = {};
    return 1;
}

template<typename T>
HiiBufferSpan<T, GIZMO_KOKKOS_DEVICE_SPACE>
hii_buffer_span(HiiDeviceBuffer<T>& buffer, size_t count, const char *label)
{
    if(buffer.extent(0) < count) {
        buffer = HiiDeviceBuffer<T>(Kokkos::view_alloc(Kokkos::WithoutInitializing, std::string(label)), count);
    }
    return HiiBufferSpan<T, GIZMO_KOKKOS_DEVICE_SPACE>(buffer.data(), count);
}
}

HIIHostCandData *gpu_ngb_gather_hii_host_candidates(const int *indices, int n)
{
    using Exec = Kokkos::DefaultExecutionSpace;
    if constexpr (Kokkos::SpaceAccessibility<Exec, GIZMO_KOKKOS_PINNED_HOST_SPACE>::accessible) {
        if(!indices || n <= 0 || !gizmo_particle_storage_is_device_resident() ||
           !gizmo_gpu_memory_is_host_coherent() || gizmo_gpu_default_space_is_host()) {return nullptr;}
        if(hii_buffers.host_candidate_indices.extent(0) < (size_t)n &&
           !gizmo_device_has_room((size_t)n * sizeof(int), 0.5)) {return nullptr;}
        hii_buffers_in_use = true;
        HIIHostCandData *result = nullptr;
        try {
            auto d_indices = hii_buffer_span(hii_buffers.host_candidate_indices, n, "hii_host_candidate_indices");
            if(hii_buffers.host_candidates.extent(0) < (size_t)n) {
                hii_buffers.host_candidates = decltype(hii_buffers.host_candidates)(
                    Kokkos::view_alloc(Kokkos::WithoutInitializing, "hii_host_candidates"), n);
            }
            HIIHostCandData *dst = hii_buffers.host_candidates.data();
            const particle_data *particles = P;
            const gas_cell_data *cells = CellP;
            Kokkos::deep_copy(d_indices, HiiBufferSpan<const int, Kokkos::HostSpace>(indices, n));
            Kokkos::parallel_for("hii_host_candidate_gather", Kokkos::RangePolicy<Exec, Kokkos::IndexType<int>>(0, n),
                KOKKOS_LAMBDA(int k) {
                    const int j = d_indices(k);
                    const auto& p = particles[j];
                    auto& out = dst[k];
                    out.Type = p.Type;
                    if(p.Type != 0) {return;}
                    out.Mass = p.Mass;
                    if(p.Mass <= 0) {return;}
                    out.Pos = p.Pos;
#ifdef HYDRO_MULTIFLUID_DM
                    out.FluidType = p.FluidType;
#endif
                    const auto& gas = cells[j];
                    out.Density = gas.Density;
                    out.DelayTimeHII = gas.DelayTimeHII;
#ifndef CHIMES_HII_REGIONS
                    out.InternalEnergy = gas.InternalEnergy;
                    out.InternalEnergyPred = gas.InternalEnergyPred;
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
                    out.Ne = gas.Ne;
#endif
#endif
                });
            Kokkos::fence("hii_host_candidate_gather");
            if(gizmo_gpu_check_last_error("hii_host_candidate_gather", n, 0) == 0) {result = dst;}
        } catch(const std::exception &) {
            try {Kokkos::fence("hii_host_candidate_gather_recover");}
            catch(const std::exception &) {}
        }
        hii_buffers_in_use = false;
        return result;
    }
    return nullptr;
}

void gpu_ngb_filter_hii_release(void)
{
    hii_buffers = {};
}

void gpu_ngb_filter_hii_free(gpu_hii_filtered_cands_t *out)
{
    if(!out) {return;}
    if(out->borrowed_pool) {
        hii_buffers_in_use = false;
    } else {
        std::free(out->offsets);
        std::free(out->cands);
        std::free(out->row_status);
    }
    *out = {};
}

int gpu_ngb_filter_hii_candidates(const gpu_neighbor_list_t *gnl,
                                 const struct particle_data *P_shared,
                                 const struct gas_cell_data *CellP_shared,
                                 int local_count,
                                 const double *src_pos_host,
                                 const double *src_radii_host,
                                 int num_src,
                                 double uion,
                                 gpu_hii_filtered_cands_t *out)
{
    if(!out) {return 0;}
    *out = {};
    if(!gnl || !gnl->offsets || !gnl->neighbors || gnl->total_pairs < 4096 ||
       num_src <= 0 || num_src != gnl->num_active || !P_shared || !CellP_shared ||
       !src_pos_host || !src_radii_host || gizmo_gpu_default_space_is_host() ||
       (!gizmo_particle_storage_is_device_resident() && !gizmo_gpu_memory_is_host_coherent()) ||
       hii_buffers_in_use) {return 0;}

    auto fallback = [&]() {
        gpu_ngb_filter_hii_free(out);
        hii_buffers_in_use = false;
        gpu_ngb_filter_hii_release();
        return 0;
    };
    const size_t nsrc = (size_t)num_src, npairs = (size_t)gnl->total_pairs;
    const size_t growth_bytes =
        (hii_buffers.src_pos.extent(0) < 3 * nsrc ? 3 * nsrc * sizeof(double) : 0) +
        (hii_buffers.src_r2.extent(0) < nsrc ? nsrc * sizeof(double) : 0) +
        (hii_buffers.counts.extent(0) < nsrc ? nsrc * sizeof(int64_t) : 0) +
        (hii_buffers.out_offsets.extent(0) < nsrc + 1 ? (nsrc + 1) * sizeof(int64_t) : 0) +
        (hii_buffers.row_status.extent(0) < nsrc ? nsrc * sizeof(signed char) : 0) +
        (hii_buffers.kept_mask.extent(0) < npairs ? npairs * sizeof(uint8_t) : 0);
    if(growth_bytes && !gizmo_device_has_room(growth_bytes, 0.5)) {return fallback();}

    struct HiiBusyGuard {
        bool& flag;
        bool release_on_exit = true;
        explicit HiiBusyGuard(bool& f) : flag(f) {flag = true;}
        ~HiiBusyGuard() {if(release_on_exit) {flag = false;}}
    } busy_guard(hii_buffers_in_use);

    const Kokkos::DefaultExecutionSpace exec;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        using Host = Kokkos::HostSpace;
        auto d_src_pos = hii_buffer_span(hii_buffers.src_pos, 3 * nsrc, "hii_src_pos");
        auto d_src_r2 = hii_buffer_span(hii_buffers.src_r2, nsrc, "hii_src_r2");
        auto d_counts = hii_buffer_span(hii_buffers.counts, nsrc, "hii_counts");
        auto d_kept_mask = hii_buffer_span(hii_buffers.kept_mask, npairs, "hii_kept_mask");
        if(hii_buffers.host_r2.size() < nsrc) {hii_buffers.host_r2.resize(nsrc);}
        for(size_t aa = 0; aa < nsrc; ++aa) {
            const double r = src_radii_host[aa];
            hii_buffers.host_r2[aa] = r * r;
        }
        Kokkos::deep_copy(exec, d_src_pos, HiiBufferSpan<const double, Host>(src_pos_host, 3 * nsrc));
        Kokkos::deep_copy(exec, d_src_r2, HiiBufferSpan<const double, Host>(hii_buffers.host_r2.data(), nsrc));

        const int64_t *offsets = gnl->offsets;
        const int *neighbors = gnl->neighbors;
        using TeamPolicy = Kokkos::TeamPolicy<Kokkos::DefaultExecutionSpace>;
        using Member = TeamPolicy::member_type;
        /* A row length fits in an int. Reserve the high bits of the reduction for
         * exceptional input that must go through the original host CSR. */
        constexpr int64_t invalid_input = int64_t{1} << 32;
        Kokkos::parallel_for("hii_filter_pack", TeamPolicy(exec, num_src, Kokkos::AUTO()),
            KOKKOS_LAMBDA(const Member& team) {
                const int aa = team.league_rank();
                const int64_t begin = offsets[aa];
                const int count = (int)(offsets[aa + 1] - begin);
                const Vec3<double> pos{d_src_pos(3 * (size_t)aa), d_src_pos(3 * (size_t)aa + 1),
                                       d_src_pos(3 * (size_t)aa + 2)};
                const double r2_exact = d_src_r2(aa);
                const double r2_check = r2_exact * (1.0 + 1.0e-12);
                int64_t kept = 0;
                Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team, count),
                    [&](int k, int64_t& sum) {
                        const int64_t slot = begin + k;
                        d_kept_mask(slot) = 0;
                        const int j = neighbors[slot];
                        if(j < 0 || j >= local_count || P_shared[j].Type != 0) {return;}
                        const double mass = P_shared[j].Mass;
                        if(mass <= 0) {return;}
                        Vec3<double> dr = pos - P_shared[j].Pos;
                        nearest_xyz(dr, 1);
                        const double r2 = hii_distance_squared(dr);
                        if(!isfinite(r2)) {sum += invalid_input; return;}
                        if(r2 > r2_check) {return;}
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
                        /* The raw per-iteration sort checks even ineligible gas for non-finite density. */
                        const double rho = CellP_shared[j].Density;
                        if(!isfinite(rho)) {sum += invalid_input; return;}
#endif
                        if(r2 > r2_exact) {return;}
                        if(!hii_cell_is_eligible_and_un_ionized_impl(j, uion, P_shared, CellP_shared, mass)) {return;}
                        d_kept_mask(slot) = 1;
                        ++sum;
                    }, kept);
                Kokkos::single(Kokkos::PerTeam(team), [&]() {d_counts(aa) = kept;});
            });

        if(hii_buffers.host_offsets.extent(0) < nsrc + 1) {
            hii_buffers.host_offsets = decltype(hii_buffers.host_offsets)(
                Kokkos::view_alloc(Kokkos::WithoutInitializing, "hii_host_offsets"), nsrc + 1);
        }
        if(hii_buffers.host_row_status.extent(0) < nsrc) {
            hii_buffers.host_row_status = decltype(hii_buffers.host_row_status)(
                Kokkos::view_alloc(Kokkos::WithoutInitializing, "hii_host_row_status"), nsrc);
        }
        auto h_counts = HiiBufferSpan<int64_t, Host>(hii_buffers.host_offsets.data(), nsrc);
        Kokkos::deep_copy(exec, h_counts, d_counts);
        exec.fence("hii_filter_counts");
        if(gizmo_gpu_check_last_error("hii_filter_pack", num_src, 0) != 0) {return fallback();}
        for(size_t aa = 0; aa < nsrc; ++aa) {
            if(h_counts(aa) >= invalid_input) {return fallback();}
        }

        int64_t total = 0;
        for(size_t aa = 0; aa < nsrc; ++aa) {
            const int64_t c = h_counts(aa);
            hii_buffers.host_offsets(aa) = total;
            total += c;
        }
        hii_buffers.host_offsets(nsrc) = total;
        out->offsets = hii_buffers.host_offsets.data();
        out->row_status = hii_buffers.host_row_status.data();
        out->borrowed_pool = 1;
        if(total == 0) {
            for(size_t aa = 0; aa < nsrc; ++aa) {out->row_status[aa] = 1;}
            busy_guard.release_on_exit = false;
            return 1;
        }

        if(hii_buffers.out_cands.extent(0) < (size_t)total &&
           !gizmo_device_has_room((size_t)total * sizeof(gpu_hii_cand_t), 0.5)) {return fallback();}
        if(hii_buffers.host_cands.extent(0) < (size_t)total) {
            hii_buffers.host_cands = decltype(hii_buffers.host_cands)(
                Kokkos::view_alloc(Kokkos::WithoutInitializing, "hii_host_cands"), (size_t)total);
        }
        out->cands = hii_buffers.host_cands.data();
        auto d_out_offsets = hii_buffer_span(hii_buffers.out_offsets, nsrc + 1, "hii_out_offsets");
        auto d_out_cands = hii_buffer_span(hii_buffers.out_cands, (size_t)total, "hii_out_cands");
        auto d_row_status = hii_buffer_span(hii_buffers.row_status, nsrc, "hii_row_status");
        Kokkos::deep_copy(exec, d_out_offsets, HiiBufferSpan<const int64_t, Host>(out->offsets, nsrc + 1));
        constexpr int HII_GPU_SORT_MAX_ROW = 512;
        Kokkos::parallel_for("hii_filter_compact", TeamPolicy(exec, num_src, Kokkos::AUTO()),
            KOKKOS_LAMBDA(const Member& team) {
                const int aa = team.league_rank();
                const int n_kept = (int)d_counts(aa);
                if(n_kept <= 0) {
                    Kokkos::single(Kokkos::PerTeam(team), [&]() {d_row_status(aa) = 1;});
                    return;
                }
                const int64_t begin = offsets[aa], base = d_out_offsets(aa);
                const int count = (int)(offsets[aa + 1] - begin);
                const Vec3<double> pos{d_src_pos(3 * (size_t)aa), d_src_pos(3 * (size_t)aa + 1),
                                       d_src_pos(3 * (size_t)aa + 2)};
                Kokkos::parallel_scan(Kokkos::TeamThreadRange(team, count),
                    [&](int k, int& prefix, bool final_pass) {
                        const int64_t slot = begin + k;
                        if(d_kept_mask(slot)) {
                            if(final_pass) {
                                const int j = neighbors[slot];
                                Vec3<double> dr = pos - P_shared[j].Pos;
                                nearest_xyz(dr, 1);
                                d_out_cands(base + prefix) = {hii_distance_squared(dr),
                                                              (double)CellP_shared[j].Density,
                                                              (double)P_shared[j].Mass, j, 0};
                            }
                            ++prefix;
                        }
                    });
                team.team_barrier();
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
                if(n_kept == 1) {
                    Kokkos::single(Kokkos::PerTeam(team), [&]() {d_row_status(aa) = 1;});
                } else if(n_kept <= HII_GPU_SORT_MAX_ROW) {
                    /* Batcher odd-even mergesort (ascending compare-exchange only: exact for any n_kept). */
                    for(int p = 1; p < n_kept; p <<= 1) {
                        for(int k = p; k >= 1; k >>= 1) {
                            const int j0 = k % p;
                            const int two_k = k << 1;
                            const int two_p = p << 1;
                            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, n_kept),
                                [&](int a) {
                                    if(a < j0) {return;}
                                    const int rel = a - j0;
                                    const int blk = rel / two_k;
                                    if(rel - blk * two_k >= k) {return;}
                                    const int b = a + k;
                                    if(b < n_kept && (a / two_p) == (b / two_p)) {
                                        const gpu_hii_cand_t ca = d_out_cands(base + a);
                                        const gpu_hii_cand_t cb = d_out_cands(base + b);
                                        if(ca.rho > cb.rho) {
                                            d_out_cands(base + a) = cb;
                                            d_out_cands(base + b) = ca;
                                        }
                                    }
                                });
                            team.team_barrier();
                        }
                    }
                    int has_tie = 0;
                    Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team, n_kept - 1),
                        [&](int k, int& acc) {
                            if(d_out_cands(base + k).rho == d_out_cands(base + k + 1).rho) {acc = 1;}
                        }, Kokkos::Max<int>(has_tie));
                    Kokkos::single(Kokkos::PerTeam(team), [&]() {
                        d_row_status(aa) = (has_tie > 0) ? (signed char)-1 : (signed char)1;
                    });
                } else {
                    Kokkos::single(Kokkos::PerTeam(team), [&]() {d_row_status(aa) = 0;});
                }
#else
                Kokkos::single(Kokkos::PerTeam(team), [&]() {d_row_status(aa) = 1;});
#endif
            });
        Kokkos::deep_copy(exec, HiiBufferSpan<gpu_hii_cand_t, Host>(out->cands, (size_t)total), d_out_cands);
        Kokkos::deep_copy(exec, HiiBufferSpan<signed char, Host>(out->row_status, nsrc), d_row_status);
        exec.fence("hii_filter_compact_d2h");
        if(gizmo_gpu_check_last_error("hii_filter_compact", num_src, 0) != 0) {return fallback();}
        out->total_cands = total;
        busy_guard.release_on_exit = false;
        return 1;
    } catch(const std::exception &) {
        try {
            exec.fence("hii_filter_recover");
        } catch(const std::exception &) {
            gizmo_fatal_hard_exit_reviewed(90001012,
                "gpu_ngb_filter_hii_candidates: recovery fence failed; terminating without freeing in-flight buffers",
                __FILE__, __LINE__, __FUNCTION__);
        }
        return fallback();
    }
}

#endif


/* Build a symmetric neighbor list on GPU and return it in the mymalloc-based
   neighbor_list_t format expected by gradient/hydro (declared in gpu_neighbor_list.h).
   search_radius_factor: multiplier on KernelRadius (default 1.0; >1 for TURB_DIFF_DYNAMIC).
   With try_heap, the host copy goes on the plain heap (out->on_heap = 1) instead of the
   working pool, so it can outlive the pool's last-in-first-out scope -- but only when every node
   can hold it (gizmo_node_headroom_admits) and every rank's allocation succeeds; otherwise every
   rank uses the pool, as without it.  Collective when try_heap is set. */
void gpu_build_symmetric_neighbor_list(struct particle_data *P_host, int num_total,
                                       int *active_indices, int num_active,
                                       neighbor_list_t *out,
                                       double search_radius_factor, int try_heap,
                                       gpu_neighbor_list_t *keep_device,
                                       int copy_host_neighbors)
{
    /* Use the per-step particle arena instead of a dedicated full-NumPart memcpy.
     * The arena's fast path is a no-op when valid (e.g. when gradient/hydro
     * already populated it earlier in the step), avoiding ~2.3s of redundant
     * P-copy on small-N symlist invocations.  Pass the global CellP so the
     * arena's "valid" state remains consistent across mixed P/CellP consumers. */
    gpu_particles_arena_set_site("gpu_build_symmetric_neighbor_list");
    gpu_particles_arena_acquire(num_total, P_host, CellP);
    struct particle_data *P_shared = gpu_particles_arena_P();

    /* Build GPU CSR — share gas-only SIDX with density via the step-persistent cache.
     *
     * search_radius_factor is applied to BOTH the i-side query radius and the
     * j-side kernel radius — a genuinely symmetric scaled search. This repairs
     * the j-side under-search in the shared symlist (hydro-gradient Velocity_hat
     * wide filter under TURB_DIFF_DYNAMIC).
     *
     * RADIUS SEMANTICS: pass EXPLICIT raw per-active radii (P[i].KernelRadius)
     * so search_radius_factor multiplies the RAW kernel radius, as the runner
     * Spec path does with its explicit fac*raw radii. */
    /* When P_shared is device-resident and num_active >= 4096, let gpu_ngb_list_build
     * gather raw P[i].KernelRadius on device (default MODE_B_RADIUS_LEGACY_KERNEL_ALLTYPES
     * returns (double)P[i].KernelRadius identically for every type) instead of reading
     * device HBM over C2C on CPU. */
    const bool symlist_gpu_radii = (!gizmo_gpu_default_space_is_host() &&
                                    gizmo_particle_storage_is_device_resident() &&
                                    num_active >= 512);
    std::vector<double> symlist_raw_radii;
    if(!symlist_gpu_radii) {
        symlist_raw_radii.resize((num_active > 0) ? (size_t)num_active : 1);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, num_active))
#endif
        for(int aa = 0; aa < num_active; aa++) {
            symlist_raw_radii[aa] = (double) P_shared[active_indices[aa]].KernelRadius;
        }
    }
    gpu_neighbor_list_t gpu_nl;
    gpu_ngb_list_build(P_shared, num_total, active_indices, num_active,
                       NGB_SEARCH_SYMMETRIC, 1 /* gas only */, &gpu_nl, gpu_step_sidx_ptr(),
                       search_radius_factor, symlist_gpu_radii ? NULL : symlist_raw_radii.data(), NULL, "symlist",
                       search_radius_factor /* j_kernel_radius_scale */,
                       MODE_B_RADIUS_DEFAULT,
                       symlist_gpu_radii /* raw_query_kernel_radius */);


    /* Copy CSR into the host neighbor_list_t.  When copy_host_neighbors == 0 and a device
     * twin is kept (without try_heap), omit host neighbors allocation and D2H transfer. */
    const int alloc_host_neighbors = (copy_host_neighbors || keep_device == NULL || try_heap || gizmo_gpu_default_space_is_host()) ? 1 : 0;
    out->num_active = num_active;
    out->total_pairs = gpu_nl.total_pairs;
    out->on_heap = 0;
    out->offsets = NULL;
    out->neighbors = NULL;
    const size_t offsets_bytes = (size_t)(num_active + 1) * sizeof(int64_t);
    const size_t neighbors_bytes = (size_t)(gpu_nl.total_pairs > 0 ? gpu_nl.total_pairs : 1) * sizeof(int);
    /* What keeping costs in all: this list plus the active-index array that is kept with it. */
    const long long kept_bytes = (long long)(offsets_bytes + neighbors_bytes) + (long long)(num_active > 0 ? num_active : 1) * (long long)sizeof(int);
    if(try_heap && gizmo_node_headroom_admits(kept_bytes)) {
        out->offsets = (int64_t *) malloc(offsets_bytes);
        out->neighbors = (int *) malloc(neighbors_bytes);
        int got = (out->offsets && out->neighbors) ? 1 : 0, all_got = 0;
        MPI_Allreduce(&got, &all_got, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if(all_got) {out->on_heap = 1; gizmo_kept_list_grow((long long)(offsets_bytes + neighbors_bytes)); gizmo_kept_list_note_refused(0);}
        else {free(out->offsets); free(out->neighbors); out->offsets = NULL; out->neighbors = NULL; gizmo_kept_list_note_refused(kept_bytes);}
    } else if(try_heap) {gizmo_kept_list_note_refused(kept_bytes);}
    if(!out->on_heap) {
        out->offsets = (int64_t *) mymalloc("ngb_offsets", offsets_bytes);
        if(alloc_host_neighbors) {
            out->neighbors = (int *) mymalloc("ngb_neighbors", neighbors_bytes);
        }
    }
    /* gpu_nl.offsets is SharedSpace (UVM) → host memcpy is fine.
     * gpu_nl.neighbors is DEVICE_SPACE (CudaSpace/HIPSpace) → must use staged D2H copy. */
    memcpy(out->offsets, gpu_nl.offsets, (size_t)(num_active + 1) * sizeof(int64_t));
    if(alloc_host_neighbors && gpu_nl.total_pairs > 0) {
        if(!gizmo_gpu_copy_from_device_staged(out->neighbors, gpu_nl.neighbors,
                                              (size_t)gpu_nl.total_pairs * sizeof(int))) {
            /* Staged D2H already drained the stream and requested controlled stop 90009001;
             * release the heap neighbors block with zero fallback allocation and debit its full
             * kept-list ledger charge immediately (free_neighbor_list skips debit when NULL). */
            if(out->on_heap) {
                free(out->neighbors);
                out->neighbors = NULL;
                gizmo_kept_list_grow(-(long long)neighbors_bytes);
            }
            memset(out->offsets, 0, (size_t)(num_active + 1) * sizeof(int64_t));
            out->total_pairs = 0;
            gpu_ngb_list_free(&gpu_nl);
            if(keep_device) {gpu_ngb_list_free(keep_device);}
            return;
        }
    }


    /* Keep the device list for the caller, or free it (the kept gas index is not the list's).
     * Arena is intentionally not released — subsequent gradient/hydro callers
     * benefit from the fast-path skip. */
    if(keep_device) {
        gpu_ngb_list_free(keep_device);
        *keep_device = gpu_nl;
    } else {
        gpu_ngb_list_free(&gpu_nl);
    }

}


/* Cross-type variant: i-side is the caller's active_indices (any type), j-side
   is filtered by j_type_bitmask. Caller supplies per-active search radii (so
   e.g. KernelRadiusDM or AGS_Hsml can be used instead of P[i].KernelRadius).
   Returns a neighbor_list_t in the mymalloc format, same as the symmetric
   variant — consumers look identical. */
void gpu_build_cross_type_neighbor_list(struct particle_data *P_host, int num_total,
                                        int *i_active_indices, int num_active,
                                        const double *i_search_radii_host,
                                        int j_type_bitmask, int search_mode,
                                        neighbor_list_t *out)
{
    gpu_build_cross_type_neighbor_list(P_host, num_total, i_active_indices, num_active, i_search_radii_host,
                                       j_type_bitmask, search_mode, out, NULL, -1, NULL);
}

void gpu_build_cross_type_neighbor_list(struct particle_data *P_host, int num_total,
                                        int *i_active_indices, int num_active,
                                        const double *i_search_radii_host,
                                        int j_type_bitmask, int search_mode,
                                        neighbor_list_t *out,
                                        gpu_spatial_index_t *cached_idx,
                                        int64_t max_pairs,
                                        int *fit_sources)
{
    /* The caller's own array (group finding), searched where its particles stand; the particle arena describes
     * the particle storage and is left pointing there. */
    gpu_neighbor_list_t gpu_nl;
    ngl_build_impl(P_host, num_total, i_active_indices, num_active,
                   search_mode, j_type_bitmask, &gpu_nl, cached_idx,
                   1.0 /* search_radius_factor */, i_search_radii_host, NULL, "xtype",
                   1.0,
                   (search_mode == NGB_SEARCH_SYMMETRIC) ? MODE_B_RADIUS_LEGACY_KERNEL_ALLTYPES : MODE_B_RADIUS_DEFAULT,
                   max_pairs, fit_sources);

    /* Copy CSR into mymalloc neighbor_list_t */
    out->num_active = num_active;
    out->total_pairs = gpu_nl.total_pairs;
    out->on_heap = 0;
    out->offsets = (int64_t *) mymalloc("ngb_offsets", (size_t)(num_active + 1) * sizeof(int64_t));
    out->neighbors = (int *) mymalloc("ngb_neighbors", (size_t)(gpu_nl.total_pairs > 0 ? gpu_nl.total_pairs : 1) * sizeof(int));
    /* See gpu_build_symmetric_neighbor_list for why neighbors needs deep_copy. */
    memcpy(out->offsets, gpu_nl.offsets, (size_t)(num_active + 1) * sizeof(int64_t));
    if(gpu_nl.total_pairs > 0) {
        if(!gizmo_gpu_copy_from_device_staged(out->neighbors, gpu_nl.neighbors,
                                              (size_t)gpu_nl.total_pairs * sizeof(int))) {
            memset(out->offsets, 0, (size_t)(num_active + 1) * sizeof(int64_t));
            out->total_pairs = 0;
            gpu_ngb_list_free(&gpu_nl);
            return;
        }
    }

    /* Free GPU temporaries. */
    gpu_ngb_list_free(&gpu_nl);
}


/* ===================================================================== */
/* Device receiver traversal for request-driven ghost discovery.          */
/* ===================================================================== */
/* The supply-rank half: each received envelope carries a peer's query plus the
 * start nodes that peer's walk reached in THIS rank's tree, and the answer is
 * the set of local particles the query admits.  This is the device form of
 * mode_b_walk_from_start_nodes: it finds the particles that may be neighbours once
 * drifted, and both backends hand those to the same accept
 * (gx_send_set_accept_rows), which drifts them and keeps the exact set.
 *
 * The one-way walk uses the certified-current SoA geometry. The symmetric
 * walk gathers the current or predicted box length and per-mask radius band
 * from the canonical nodes once, then uses the SoA's centres and links. Both
 * walks stage compact leaf records before starting the batched traversal. */

/* Per-leaf staged record.  `type` is negative for a particle the receiver can never
 * send -- no mass, or not in the supply pool -- so the kernel tests one integer where
 * the host tests three conditions across two arrays.  `pos` is where the particle is
 * once drifted to the current time, and `half_width` how far from there it can be
 * along any axis (particle_motion_envelope). `motion` distinguishes a current
 * point, a bounded stale position, and an unbounded one. */
struct gx_recv_leaf_t {
    double pos[3];
    double half_width;
    double h;               /* policy radius, or its after-drift bound */
    int    type;
    int    motion;
};

struct GxRecvNodeBounds {
    MyFloat len;
    MyFloat hmax;           /* max per-type band over the supply mask, before scaling */
};

/* The same read-only node prediction as mode_b_predict_node_bounds. The
 * canonical length, clock and bands are read together, including host lazy
 * drifts that may not have published a new SoA length. */
KOKKOS_INLINE_FUNCTION
static GxRecvNodeBounds gx_recv_predict_node(const struct NODE &node, const struct extNODE &ext,
                                             unsigned int supply_mask, integertime ti_now,
                                             const struct DriftKickTableView &tables, double max_kr)
{
    const bool stale = node.Ti_current != ti_now;
    const double dt = stale ? get_drift_factor_impl(node.Ti_current, ti_now, 1.0, &tables) : 0.0;
    GxRecvNodeBounds bounds{node.len, 0};
    if(stale) {bounds.len = (MyFloat)((double)node.len + TREE_NODE_WIDENING_DELTA((double)ext.vmax, dt));}
    int invalid = 0;
    for(int t = 0; t < 6; t++) {
        if(!(supply_mask & (1u << t))) {continue;}
        MyFloat h = ext.hmax_per_type[t];
        if(stale) {
            if(!(h >= 0)) {invalid = 1; h = (MyFloat)max_kr;}
#ifdef GENERAL_RELATIVITY
            else if(t == 0 && h > 0) {h = (MyFloat)max_kr;}
#endif
            else if(h > 0) {h = (MyFloat)aggregate_radius_bound((double)h, (double)ext.divVmax, dt, max_kr, &invalid);}
        }
        if(h > bounds.hmax) {bounds.hmax = h;}
    }
    if(invalid) {bounds.hmax = -1;}
    return bounds;
}

/* The leaf half of the receiver walk: record a locally-owned particle that may be a
 * neighbour of the query once drifted to the current time: kept if the box round the
 * position the drift will give it reaches the query sphere; one whose motion cannot be bounded is kept.  This is
 * discovery only -- the candidates go to gx_send_set_accept_rows, which drifts them
 * and makes the exact decision -- so the walk may over-include but never decides.
 *
 * Candidates past `cap` are counted but not written, so the caller can re-run the
 * row against a buffer sized to the true count. */
struct GxRecvCandidates {
    const struct gx_recv_leaf_t *leaves;
    unsigned int supply_mask;
    bool symmetric;
    int         *out;
    int          cap;
    int          n_found;

    KOKKOS_INLINE_FUNCTION
    void visit(int j, double qx, double qy, double qz, double reach)
    {
        const struct gx_recv_leaf_t &lf = leaves[j];
        if(lf.type < 0) {return;}
        if(!(supply_mask & (1u << lf.type))) {return;}
        int keep = 1;
        if(symmetric && lf.h > reach) {reach = lf.h;}
        if(symmetric && lf.motion == PARTICLE_MOTION_CURRENT) {
            const double q[3] = {qx, qy, qz};
            /* Keep boundary candidates when device and host round the distance differently. */
            const double reach_with_slack = reach + motion_envelope_test_slack(lf.pos, q, reach);
            double dx = lf.pos[0] - qx, dy = lf.pos[1] - qy, dz = lf.pos[2] - qz;
            NEAREST_XYZ(dx, dy, dz, 1);
            keep = dx*dx + dy*dy + dz*dz < reach_with_slack * reach_with_slack;
        } else if(lf.motion != PARTICLE_MOTION_UNBOUNDED) {
            const double q[3] = {qx, qy, qz};
            const double hw = lf.half_width + motion_envelope_test_slack(lf.pos, q, reach);
            keep = gx_boxpair_overlap_wrap_and_test(lf.pos[0] - qx, lf.pos[1] - qy, lf.pos[2] - qz,
                                                    hw, hw, hw, reach, reach * reach);
        }
        if(keep) {
            if(n_found < cap) {out[n_found] = j;}
            n_found++;
        }
    }
};

/* The shared traversal takes one opening radius for the whole row. Symmetric
 * resume uses a separate opening radius at every node and the query radius
 * again at the leaf. The index classes and start-node checks are the same as
 * gx_device_tree_walk and the host resume walk. */
KOKKOS_INLINE_FUNCTION
static void gx_recv_walk_symmetric(const struct gx_export_envelope_t &env, const GxDeviceTreeView &tree,
                                    const GxRecvNodeBounds *node_bounds, int n_local_nodes, int n_topleaves,
                                    double j_reach_scale, GxRecvCandidates &emit, int *anomaly)
{
    for(int k = 0; k < env.n_nodes; k++) {
        const int start = env.nodes[k];
        const GxStartNode cls = gx_classify_start_node(start, tree);
        if(cls == GxStartNode::EndOfList) {break;}
        if(cls == GxStartNode::Skip) {continue;}
        if(cls == GxStartNode::Malformed || start - tree.node_base >= n_local_nodes) {
            Kokkos::atomic_store(anomaly, GX_WALK_ANOMALY_MALFORMED_TREE);
            return;
        }
        int no = tree.node_nextnode[start - tree.node_base];
        while(no >= 0) {
            if(no < tree.particle_slots) {
                if(no < tree.local_particle_slots) {emit.visit(no, env.pos[0], env.pos[1], env.pos[2], env.h);}
                no = tree.nextnode_aux[no];
                continue;
            }
            if(no >= tree.pseudo_start && no - tree.pseudo_start < n_topleaves) {
                no = tree.nextnode_aux[tree.particle_slots + (no - tree.pseudo_start)];
                continue;
            }
            const int kn = no - tree.node_base;
            /* Foreign children are skipped below. Any other route into foreign slots is malformed. */
            if(kn < 0 || kn >= n_local_nodes) {
                Kokkos::atomic_store(anomaly, GX_WALK_ANOMALY_MALFORMED_TREE);
                return;
            }
            if(tree.node_bitflags[kn] & (1u << BITFLAG_TOPLEVEL)) {break;}
            const int sibling = tree.node_sibling[kn];
            const GxRecvNodeBounds bounds = node_bounds[kn];
            if(bounds.hmax < 0) {
                Kokkos::atomic_store(anomaly, GX_WALK_ANOMALY_MALFORMED_TREE);
                return;
            }
            const double node_h = (double)bounds.hmax * j_reach_scale;
            const double reach = (node_h > env.h) ? node_h : env.h;
            const double hw = 0.5 * (double)bounds.len;
            const Vec3<MyFloat> &center = tree.node_center[kn];
            const int child = tree.node_nextnode[kn];
            const bool foreign_child = child >= tree.foreign_base && child < tree.pseudo_start;
            const int do_open = gx_extended_overlap_wrap_and_test((double)center[0] - env.pos[0],
                                   (double)center[1] - env.pos[1], (double)center[2] - env.pos[2], hw, hw, hw, reach);
            no = (do_open && !foreign_child) ? child : sibling;
        }
    }
}

/* One envelope's traversal.  Returns the number of candidates, writing the first
 * `cap` of them to `out` (the caller re-runs with the true count when a row
 * overflows its scratch slot).  Mirrors mode_b_walk_impl's three index classes
 * exactly; see mesh/mode_b_local_walker.cc for the host original.
 *
 * `anomaly` reports malformed tree data, such as an index in the gap between
 * the particle slots and the node base. The caller stops the run instead of
 * accepting a truncated envelope. */
KOKKOS_INLINE_FUNCTION
static int gx_recv_walk_one(const struct gx_export_envelope_t &env,
                            const GxDeviceTreeView &tree, unsigned int supply_mask,
                            const GxRecvNodeBounds *node_bounds, int n_local_nodes, int n_topleaves,
                            double j_reach_scale,
                            const struct gx_recv_leaf_t *leaves,
                            int *anomaly, int *out, int cap)
{
    GxRecvCandidates emit{leaves, supply_mask, node_bounds != nullptr, out, cap, 0};
    if(node_bounds) {
        gx_recv_walk_symmetric(env, tree, node_bounds, n_local_nodes, n_topleaves, j_reach_scale, emit, anomaly);
    }
    else {gx_device_tree_walk(env, tree, emit, anomaly, supply_mask);}
    return emit.n_found;
}

/* Envelopes are processed in fixed-size batches, and each batch's accepted pairs
 * are emitted through one buffer of a fixed size, so neither the scratch nor the
 * output footprint is set by however many envelopes arrived or how many pairs
 * they admit.  Rows are independent and the answer is a set, so splitting
 * changes nothing about the result. */
static const long GX_RECV_BATCH  = 4096;   /* envelopes per walk launch */
static const int  GX_RECV_STRIDE = 512;    /* per-row scratch slots before a re-walk */
/* One budget serves the scratch and the emission buffer; a batch whose pairs do
 * not fit is emitted in several passes rather than abandoned, because declining
 * on a dense batch would send exactly the large-N case this exists to serve back
 * to the host. */
static const long GX_RECV_PAIR_FLOOR = GX_RECV_BATCH * (long)GX_RECV_STRIDE;

/* Exhaustion is reported by returning NULL, so the caller's NULL check decides
   what to do. */
template <class T>
static int gx_recv_grow(T *&ptr, size_t &cap, size_t count, const char *label)
{
    if(count == 0 || (ptr && cap >= count)) {return 1;}
    const size_t bytes = count * sizeof(T);
    if(ptr) {
        gizmo_gpu_fence_device();
        gizmo_gpu_free_device_unfenced(ptr);
        ptr = nullptr; cap = 0;
    }
    if(!gizmo_device_has_room(bytes, 0.5)) {return 0;}
    ptr = (T *)gizmo_gpu_alloc_device(bytes, label);
    cap = ptr ? count : 0;
    return ptr != nullptr;
}

struct GxReceiverPool {
    struct gx_recv_leaf_t *leaf_d = nullptr;
    size_t leaf_cap = 0;
    GxRecvNodeBounds *node_bounds_d = nullptr;
    size_t node_bounds_cap = 0;
    struct gx_export_envelope_t *env_d = nullptr;
    size_t env_cap = 0;
    int *scratch_d = nullptr;
    size_t scratch_cap = 0;
    int *counts_d = nullptr;
    size_t counts_cap = 0;
    int64_t *offsets_d = nullptr;
    size_t offsets_cap = 0;
    int *pairs_d = nullptr;
    size_t pairs_cap = 0;
    int *anomaly_d = nullptr;
    size_t anomaly_cap = 0;

    std::unique_ptr<GxRecvNodeBounds[]> node_bounds_h;
    size_t node_bounds_h_cap = 0;
    std::vector<struct gx_recv_leaf_t> leaf_h;
    std::vector<struct gx_export_envelope_t> env_h;
    std::vector<int> counts_h;
    std::vector<int64_t> offsets_h;
    std::vector<int> pairs_h;
    std::vector<struct gx_candidate_row> rows_h;
};

static GxReceiverPool g_receiver_pool;
static int g_receiver_pool_in_use = 0;

struct GxReceiverPoolUse {
    GxReceiverPoolUse() {++g_receiver_pool_in_use;}
    ~GxReceiverPoolUse() {--g_receiver_pool_in_use;}
};


/* Describe this rank's tree to the device walk, or say why it cannot be
 * described.  Returns 0 with `out` filled, or 1 with `out` untouched.
 *
 * Every caller of the device traversal needs the same answer to the same two
 * questions -- is there a mirror, and does it cover everything a walk can reach
 * -- and the index arithmetic that separates the three index classes is the same
 * arithmetic in every case.  Written once, because a second copy would be a
 * second place for the class boundaries to be got wrong, and a walk that reads
 * one boundary wrong does not fail, it answers short.
 *
 * `local_particle_slots` is the CALLER's, and it is the one thing here that is
 * genuinely per-caller: a walk answering for this rank alone passes the owned
 * count, while one meant to see imported ghosts too passes the full slot count.
 * See mesh/device_tree_walk.h.
 *
 * What this does NOT decide is whether the geometry is CURRENT.  That is a
 * policy question -- who is expected to have drifted the nodes, and what to do
 * when nobody has -- and the answer differs by caller, so each one settles it at
 * its own site rather than inheriting a rule written for another. */
static int gx_device_tree_view_build_impl(struct GxDeviceTreeView *out, int local_particle_slots,
                                         const char *caller, bool widen_on_open)
{
    /* A tree mirror is required, and it exists whenever a tree does: the build
     * pipeline that fills it runs inside force_treebuild, which every
     * configuration performs because neighbour search needs the tree. */
    const struct gpu_gravity_tree_soa_t *soa = gpu_gravity_tree_soa();
    if(!soa || !soa->center || !soa->len || !soa->sibling || !soa->nextnode ||
       !soa->bitflags || !soa->nextnode_aux ||
       All.TreeNodeIndexBase <= 0 || Numnodestree <= 0) {
        static int reported = 0;
        if(!reported) {
            reported = 1;
            printf("%s: task %d has no usable tree mirror; answering on the host\n",
                   caller, ThisTask);
            fflush(stdout);
        }
        return 1;
    }

    const int tree_base     = All.TreeNodeIndexBase;
    const int tree_slots    = All.TreeParticleSlots;
    const int node_capacity = gpu_gravity_tree_capacity();
    const int foreign_base  = tree_base + MaxNodes;
    const int pseudo_start  = tree_base + MaxNodes + MaxForeignNodes;
    /* The walk may reach any foreign node that was installed, so the mirror has to
     * cover the foreign slots that have storage behind them -- AllocatedForeignNodes,
     * this rank's own reserved or imported extent, which is what the mirror is sized to.  NOT
     * MaxForeignNodes: that is the shared INDEX ceiling used above to place the
     * pseudo-particle region, it is the worst rank's import rather than this one's,
     * and no node is ever installed in the gap between the two, so nothing points
     * there.  Testing the ceiling would decline on every rank whose import is
     * smaller than the largest, which is nearly all of them.  A short mirror is a
     * precondition failure, not a malformed tree: decline, and the host answers --
     * but say so, because a run that quietly answered everything on the host would
     * otherwise look exactly like a run where the device did the work.  This says
     * nothing about whether the geometry is current; that is the caller's. */
    if(node_capacity < MaxNodes + AllocatedForeignNodes ||
       soa->nextnode_aux_size < tree_slots + NTopleaves) {
        static int reported = 0;
        if(!reported) {
            reported = 1;
            printf("%s: task %d tree mirror covers %d nodes and %d particle links, short of the %d nodes and %d links the walk can reach; answering on the host\n",
                   caller, ThisTask, node_capacity, soa->nextnode_aux_size,
                   MaxNodes + AllocatedForeignNodes, tree_slots + NTopleaves);
            fflush(stdout);
        }
        return 1;
    }

    /* WIDEN-ON-OPEN inputs (landing 4). The walk re-bounds each node it opens from
       the pair (len, node_ti) plus vmax, instead of requiring a sweep to have
       advanced every node first. Left null if the mirror does not carry them, in
       which case the walk opens on the stored length alone. */
    out->node_vmax            = soa->vmax;
    out->node_ti              = soa->node_ti;
    out->ti_now               = All.Ti_Current;
    out->drift_tables_ok      = 0;
    if(widen_on_open) {
        gx_walk_drift_tables_refresh();
        out->drift_tables_ok = g_walk_drift_tables_ok;
        if(g_walk_drift_tables_ok) {out->drift_tables = g_walk_drift_tables;}
    }
    out->node_center          = soa->center;
    out->node_len             = soa->len;
    out->node_sibling         = soa->sibling;
    out->node_nextnode        = soa->nextnode;
    out->node_bitflags        = soa->bitflags;
    out->nextnode_aux         = soa->nextnode_aux;
    out->node_base            = tree_base;
    out->particle_slots       = tree_slots;
    out->local_particle_slots = local_particle_slots;
    out->node_capacity        = node_capacity;
    out->foreign_base         = foreign_base;
    out->pseudo_start         = pseudo_start;
    out->n_topleaves          = NTopleaves;
    out->type_mask_trusted    = TypePresenceMaskTrusted;
    return 0;
}

int gx_device_tree_view_build(struct GxDeviceTreeView *out, int local_particle_slots, const char *caller)
{
    return gx_device_tree_view_build_impl(out, local_particle_slots, caller, /*widen_on_open=*/true);
}

/* ---- The touched-set workspace ------------------------------------------
 *
 * Rank-local and persistent, so a call that reaches a thousand leaves pays for a
 * thousand rather than for the whole rank.  The contract is in the header; what
 * follows is the storage and the three operations that use it.
 *
 * The generation stamp is the same one the Mode A neighbour-list hook uses a few
 * hundred lines above (`pool_seen` / `pool_seen_gen`) -- allocated once, never
 * cleared, a wrap re-zeroing it -- moved onto the device because the recorder is
 * a kernel.  Nothing scans it: entries are touched only for leaves a walk
 * actually reaches, which is what keeps this inside the rule that a step with a
 * handful of active particles does no work proportional to the rank. */
static struct GxTouchedSet g_touched_set;

/* The mass verdicts (GX_MASS_VERDICT_NONE) live in device memory, beside the touched set and with
 * its lifetime, because every visit of a fused device walk may read one.  They are cleared only when
 * allocated and when the generation wraps; a new generation retires every verdict in O(1). */
static void touched_mass_verdict_clear(void)
{
    if(!g_touched_set.mass_verdict) {return;}
    unsigned int *verdict = g_touched_set.mass_verdict;
    Kokkos::parallel_for("touched_mass_verdict_clear", Kokkos::RangePolicy<>(0, g_touched_set.capacity),
                         KOKKOS_LAMBDA(int k) {verdict[k] = 0u;});
    Kokkos::fence();
}

static void touched_mass_verdict_free(void)
{
    if(g_touched_set.mass_verdict) {gizmo_gpu_free_device(g_touched_set.mass_verdict);}
    g_touched_set.mass_verdict = nullptr;
}

int gx_touched_set_ensure(int local_particle_slots)
{
    if(local_particle_slots <= 0) {return 1;}
    if(g_touched_set.capacity >= local_particle_slots && g_touched_set.seen) {return 0;}

    /* Grown, not resized in place: the stamps say which slots a PREVIOUS
     * generation claimed, and the slots have been re-indexed underneath them by
     * whatever grew the rank.  Re-zeroing and restarting the generation is the
     * honest response; carrying stamps across would let a stale one suppress a
     * particle that genuinely needs drifting. */
    /* Ordering, not cleanup -- the same rule gpu_spatial_index_free states above:
       kokkos_free does not synchronize, so releasing storage a kernel may still
       be reading is a use-after-free. The recording kernels are fenced by
       drift_and_mark before this is ever reached, but the fence belongs WITH the
       release so no future caller has to know that. Skipped when there is
       nothing to release. */
    if(g_touched_set.seen || g_touched_set.list || g_touched_set.counter || g_touched_set.mass_verdict) {Kokkos::fence();}
    if(g_touched_set.seen)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_touched_set.seen);}
    if(g_touched_set.list)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_touched_set.list);}
    if(g_touched_set.counter) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_touched_set.counter);}
    touched_mass_verdict_free();
    g_touched_set = GxTouchedSet{};

    unsigned int *seen    = (unsigned int *) ngl_alloc_shared((size_t)local_particle_slots * sizeof(unsigned int), "touched_set_seen");
    int          *list    = (int *)          ngl_alloc_shared((size_t)local_particle_slots * sizeof(int),          "touched_set_list");
    int          *counter = (int *)          ngl_alloc_shared(sizeof(int),                                         "touched_set_counter");
    if(!seen || !list || !counter) {
        if(seen)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(seen);}
        if(list)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(list);}
        if(counter) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(counter);}
        return 1;
    }
    for(int k = 0; k < local_particle_slots; k++) {seen[k] = 0u;}
    *counter = 0;

    g_touched_set.seen     = seen;
    g_touched_set.list     = list;
    g_touched_set.counter  = counter;
    g_touched_set.capacity = local_particle_slots;
    g_touched_set.gen      = 0u;

    /* The verdicts only save reads, so a rank that cannot hold them answers the same without them and
     * nothing needs to decline.  Said once, because the walk is then slower on a host-linked GPU. */
    g_touched_set.mass_verdict = (unsigned int *) ngl_alloc_device((size_t)local_particle_slots * sizeof(unsigned int), "ngl_mass_verdict");
    if(!g_touched_set.mass_verdict) {
        static int reported = 0;
        if(!reported) {
            reported = 1;
            printf("touched set: task %d could not hold the mass verdicts for %d local particles; fused walks read Mass from the particle records at every visit\n",
                   ThisTask, local_particle_slots);
            fflush(stdout);
        }
    }
    touched_mass_verdict_clear();
    return 0;
}

/* Lifecycle faults, counted per rank.  A caller that is permanently declining to its own safe
 * route, or a retire that found work nobody drained, is otherwise indistinguishable from the
 * mechanism simply working. */
static long long g_touched_refused_epochs  = 0;
static long long g_touched_retire_faults   = 0;
/* Whether this epoch's claims have already been waited for.  A consume fences; retire needs to
 * know so it does not fence a second time on every successful call. */
static int       g_touched_consumed_this_epoch = 0;

/* Each fault owns its latch.  One shared latch let the first report -- typically the benign
 * "another phase still holds it" refusal -- silence the serious one for the rest of the run,
 * so a recorder retired with claims nobody consumed could pass unmentioned. */
static void touched_report_once_(int *latch, const char *what)
{
    if(!latch || *latch) {return;}
    *latch = 1;
    printf("touched set: task %d: %s\n", ThisTask, what);
    fflush(stdout);
}

/* Open an epoch for `owner`.  Returns 0 when the recorder is now this owner's, nonzero when it
 * could not be handed over -- and a refusal leaves the generation, the cursor and the owner
 * exactly as they were, because the whole point is not to disturb whoever still holds them.
 *
 * THE ADMISSION CONDITION IS THAT NOBODY HOLDS THE RECORDER, and nothing else.  The cursor
 * cannot serve: a consume resets it while the generation deliberately lives on across the
 * remaining passes of the same call, so a zero cursor mid-call means "this pass is drained",
 * never "the recorder is free".  Admitting on a zero cursor would let a second owner take the
 * generation between two passes of a live call, and the first owner's next claim would then
 * arrive out of phase -- which is why the holder, not the cursor, is the question.
 *
 * ⚠ A refusal is NOT self-healing.  The generation is deliberately not advanced, so the
 * previous epoch's stamps still stand and the particles carrying them can no longer re-enter
 * the list.  Every caller therefore has to ACT on a refusal -- the fused walk declines the
 * whole call collectively -- and none of them may
 * proceed as if the epoch had opened. */
int gx_touched_set_begin_epoch_owned(int owner)
{
    if(!g_touched_set.seen || !g_touched_set.list || !g_touched_set.counter) {
        g_touched_refused_epochs++;
        return 1;
    }
    if(g_touched_set.owner != GX_TOUCHED_OWNER_NONE) {
        g_touched_refused_epochs++;
        static int latch_busy = 0;
        touched_report_once_(&latch_busy,
                             "an epoch was requested while another phase still held the recorder; "
                             "the requester takes its own fallback");
        return 1;
    }
    /* Zero is the never-claimed value, so a wrap has to skip it AND clear the
     * stamps -- otherwise a slot still carrying the old maximum would read as
     * claimed by the new generation and its particle would silently go
     * undrifted.  The generation wraps below GX_MASS_VERDICT_NONE, the bit a
     * mass verdict uses to say "no mass", and the verdicts are cleared with the
     * rest for the same reason. */
    if(++g_touched_set.gen >= GX_MASS_VERDICT_NONE) {
        for(int k = 0; k < g_touched_set.capacity; k++) {g_touched_set.seen[k] = 0u;}
        touched_mass_verdict_clear();
        g_touched_set.gen = 1u;
    }
    *g_touched_set.counter = 0;
    g_touched_set.owner    = owner;
    g_touched_consumed_this_epoch = 0;
    Kokkos::memory_fence();   /* the epoch is open before any claim in it is visible */
    return 0;
}

/* The fused walk's entry point.  It holds the recorder for its whole call, across every
 * discovery pass, and retires at the end of that call.  It reports rather than swallows,
 * because its caller (the walk preparation) already has the collective decline that a
 * refusal needs. */
int gx_touched_set_begin_call(void)
{
    return gx_touched_set_begin_epoch_owned(GX_TOUCHED_OWNER_FUSED_WALK);
}

/* End an epoch.  MUST be called after the owner's last consume, which is also what fences the
 * recording kernel -- retiring with a kernel still in flight would leave claims arriving into
 * an epoch that no longer exists.
 *
 * Both faults are loud.  Retiring someone else's epoch means two phases disagree about who is
 * running, and returning quietly would leave the real holder's epoch closed underneath it.  A
 * nonzero cursor means claims were recorded and never drained, i.e. particles the walk reached
 * were never drifted -- the silent staleness this recorder exists to prevent, so it is
 * reported rather than cleared quietly. */
void gx_touched_set_retire(int owner)
{
    if(g_touched_set.owner != owner) {
        g_touched_retire_faults++;
        static int latch_wrong_owner = 0;
        touched_report_once_(&latch_wrong_owner, "a phase tried to retire a recorder epoch it does not hold");
        return;
    }
    /* Wait for the recording kernel before reading the cursor -- but only when nothing else
     * already has.  A consume fences, so after one the cursor is readable and a second wait
     * would be a host-side device synchronize on the critical path of every fused call.  It is
     * the path with NO consume that the check below exists for, and there nothing has waited,
     * so reading the cursor would report the epoch clean whenever the kernel's writes were
     * merely not visible yet -- blind in exactly the case it is for.  A full fence, not a
     * memory fence: the kernel may still be running, so ordering the accesses is not enough. */
    if(!g_touched_consumed_this_epoch) {Kokkos::fence();}
    if(g_touched_set.counter && *g_touched_set.counter != 0) {
        g_touched_retire_faults++;
        static int latch_undrained = 0;
        touched_report_once_(&latch_undrained,
                             "a recorder epoch retired with claims nobody consumed; "
                             "the particles they name were never drifted");
        *g_touched_set.counter = 0;
    }
    g_touched_set.owner = GX_TOUCHED_OWNER_NONE;
    Kokkos::memory_fence();   /* the epoch is closed before the next one can open */
}

long long gx_touched_set_refused_epochs(void) {return g_touched_refused_epochs;}
long long gx_touched_set_retire_faults(void)  {return g_touched_retire_faults;}

struct GxTouchedSet gx_touched_set_view(void) {return g_touched_set;}

/* Mode D's persistent pinned staging (see gpu_neighbor_list.h).  Pinning is paid once:
   page-locking is far too slow to repeat per call (about half a second for 3 GB on Frontier). */
static char *gx_mode_d_staging_base = NULL;
static int   gx_mode_d_staging_refused = 0;
/* The exchange's copy queue, made with the staging and kept with it: its own stream on a device backend, so staging copies
   proceed beside the evaluation's work; the default instance on a host backend. */
static Kokkos::DefaultExecutionSpace *gx_mode_d_copy_instance = NULL;
/* The exchange's evaluation queue, made with the copy queue, and the completion event of each evaluation buffer. */
static Kokkos::DefaultExecutionSpace *gx_mode_d_eval_instance = NULL;
static GizmoGpuEvent gx_mode_d_eval_events[MODE_D_EVAL_EVENTS];
static GizmoGpuEvent gx_mode_d_copy_events[MODE_D_COPY_EVENTS];
static size_t gx_mode_d_staging_slab_sz = 0;

void gx_mode_d_staging_init_slab_bytes(void)
{
    if(gx_mode_d_staging_slab_sz != 0) {return;}
    const int local_coh = gizmo_gpu_memory_is_host_coherent() ? 1 : 0;
    int global_coh = local_coh;
    if(NTask > 1) {
        MPI_Allreduce(&local_coh, &global_coh, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    }
    gx_mode_d_staging_slab_sz = global_coh
        ? GX_MODE_D_STAGING_SLAB_BYTES_COHERENT
        : GX_MODE_D_STAGING_SLAB_BYTES_DISCRETE;
}

size_t gx_mode_d_staging_slab_bytes(void)
{
    if(gx_mode_d_staging_slab_sz == 0) {
        return gizmo_gpu_memory_is_host_coherent()
            ? GX_MODE_D_STAGING_SLAB_BYTES_COHERENT
            : GX_MODE_D_STAGING_SLAB_BYTES_DISCRETE;
    }
    return gx_mode_d_staging_slab_sz;
}

size_t gx_mode_d_staging_bytes(void)
{
    return gx_mode_d_staging_slab_bytes() * (size_t) GX_MODE_D_STAGING_SLABS_PER_ROLE * (size_t) GX_MODE_D_STAGING_ROLES;
}

size_t gx_mode_d_staging_max_message_bytes(void)
{
    return gx_mode_d_staging_slab_bytes() / 4;
}

int gx_mode_d_staging_acquire(void)
{
    if(gx_mode_d_staging_base) {return 0;}
    if(gx_mode_d_staging_refused) {return 1;}
    const size_t slab_bytes = gx_mode_d_staging_slab_bytes();
    const size_t total_bytes = slab_bytes * (size_t) GX_MODE_D_STAGING_SLABS_PER_ROLE * (size_t) GX_MODE_D_STAGING_ROLES;
    const size_t alloc_bytes = total_bytes + 64;
    gx_mode_d_staging_base = (char *) gizmo_gpu_alloc_pinned_host(alloc_bytes, "ngl_moded_staging");
    if(!gx_mode_d_staging_base) {return 1;}
    gx_mode_d_staging_slab_sz = slab_bytes;
    gizmo_mem_account_add(GIZMO_MEM_PINNED_HOST, (long long) alloc_bytes);
    try {
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
        const auto instances = Kokkos::Experimental::partition_space(Kokkos::DefaultExecutionSpace(), 1, 1);
        gx_mode_d_copy_instance = new Kokkos::DefaultExecutionSpace(instances[0]);
        gx_mode_d_eval_instance = new Kokkos::DefaultExecutionSpace(instances[1]);
#else
        gx_mode_d_copy_instance = new Kokkos::DefaultExecutionSpace();
        gx_mode_d_eval_instance = new Kokkos::DefaultExecutionSpace();
#endif
    } catch(...) {delete gx_mode_d_copy_instance; gx_mode_d_copy_instance = NULL; gx_mode_d_eval_instance = NULL;}
    if(gx_mode_d_copy_instance && gx_mode_d_eval_instance) {
        timing_breakdown_register_instance(*gx_mode_d_copy_instance);
        timing_breakdown_register_instance(*gx_mode_d_eval_instance);
    }
    int events_made = 0, copy_events_made = 0;
    if(gx_mode_d_copy_instance && gx_mode_d_eval_instance) {
        for(; events_made < MODE_D_EVAL_EVENTS; events_made++) {if(gx_mode_d_eval_events[events_made].create() != 0) {break;}}
        if(events_made == MODE_D_EVAL_EVENTS) {
            for(; copy_events_made < MODE_D_COPY_EVENTS; copy_events_made++) {if(gx_mode_d_copy_events[copy_events_made].create() != 0) {break;}}
        }
    }
    if(events_made < MODE_D_EVAL_EVENTS || copy_events_made < MODE_D_COPY_EVENTS) {
        for(int k = 0; k < copy_events_made; k++) {gx_mode_d_copy_events[k].destroy();}
        for(int k = 0; k < events_made; k++) {gx_mode_d_eval_events[k].destroy();}
        delete gx_mode_d_copy_instance; gx_mode_d_copy_instance = NULL;
        delete gx_mode_d_eval_instance; gx_mode_d_eval_instance = NULL;
        gizmo_gpu_free_pinned_host(gx_mode_d_staging_base); gx_mode_d_staging_base = NULL;
        gx_mode_d_staging_slab_sz = 0;
        gizmo_mem_account_add(GIZMO_MEM_PINNED_HOST, -(long long) alloc_bytes); return 1;
    }
    *(int *)(gx_mode_d_staging_base + total_bytes) = 0;
    return 0;
}

const Kokkos::DefaultExecutionSpace &gx_mode_d_copy_space(void) {return *gx_mode_d_copy_instance;}
const Kokkos::DefaultExecutionSpace &gx_mode_d_eval_space(void) {return *gx_mode_d_eval_instance;}
GizmoGpuEvent &gx_mode_d_eval_event(int k) {return gx_mode_d_eval_events[k];}
GizmoGpuEvent &gx_mode_d_copy_event(int role, int slot) {return gx_mode_d_copy_events[role * GX_MODE_D_SLOTS_PER_ROLE + slot];}
GizmoGpuEvent &gx_mode_d_batch_fill_event(int batch) {return gx_mode_d_copy_events[GX_MODE_D_STAGING_ROLES * GX_MODE_D_SLOTS_PER_ROLE + batch];}
int *gx_mode_d_walk_word_host(void) {return gx_mode_d_staging_base ? (int *)(gx_mode_d_staging_base + gx_mode_d_staging_bytes()) : NULL;}

void gx_mode_d_staging_mark_unavailable(void)
{
    gx_mode_d_staging_release();
    gx_mode_d_staging_refused = 1;
}

int gx_mode_d_staging_unavailable(void) {return gx_mode_d_staging_refused;}

char *gx_mode_d_staging_slab(int role, int which)
{
    if(!gx_mode_d_staging_base) {return NULL;}
    return gx_mode_d_staging_base + ((size_t) role * GX_MODE_D_STAGING_SLABS_PER_ROLE + (size_t) which) * gx_mode_d_staging_slab_bytes();
}

void gx_mode_d_staging_release(void)
{
    if(!gx_mode_d_staging_base) {return;}
    const size_t alloc_bytes = gx_mode_d_staging_bytes() + 64;
    Kokkos::fence("gx_mode_d_staging_release");   /* copies from or into it may still be enqueued */
    for(int k = 0; k < MODE_D_COPY_EVENTS; k++) {gx_mode_d_copy_events[k].destroy();}
    for(int k = 0; k < MODE_D_EVAL_EVENTS; k++) {gx_mode_d_eval_events[k].destroy();}
    delete gx_mode_d_copy_instance; gx_mode_d_copy_instance = NULL;
    delete gx_mode_d_eval_instance; gx_mode_d_eval_instance = NULL;
    gizmo_gpu_free_pinned_host(gx_mode_d_staging_base);
    gx_mode_d_staging_base = NULL;
    gx_mode_d_staging_slab_sz = 0;
    gizmo_mem_account_add(GIZMO_MEM_PINNED_HOST, -(long long) alloc_bytes);
}

/* The top-leaf map (see gpu_neighbor_list.h): one device array per tree, built on first use after a build. */
static int *gx_top_leaf_map       = NULL;
static int  gx_top_leaf_map_cap   = 0;   /* entries allocated */
static int  gx_top_leaf_map_span  = 0;   /* entries describing the current tree */
static int  gx_top_leaf_map_built = 0;   /* describes the current tree */
static int  gx_top_leaf_map_given_up = 0;   /* refused or discarded for the current tree */

void gx_top_leaf_map_release(void)
{
    if(gx_top_leaf_map) {Kokkos::fence("gx_top_leaf_map_release"); gizmo_gpu_free_device_unfenced(gx_top_leaf_map);}
    gx_top_leaf_map = NULL; gx_top_leaf_map_cap = 0; gx_top_leaf_map_span = 0; gx_top_leaf_map_built = 0;
}

void gx_top_leaf_map_tree_rebuilt(void)
{
    gx_top_leaf_map_built = 0;
    gx_top_leaf_map_given_up = 0;
}

void gx_top_leaf_map_discard_for_tree(void)
{
    gx_top_leaf_map_release();
    gx_top_leaf_map_given_up = 1;
}

int gx_top_leaf_map_acquire(const struct GxDeviceTreeView *tree, struct GxTopLeafMapView *out)
{
    *out = GxTopLeafMapView{};
    if(gx_top_leaf_map_given_up) {return GX_TOP_LEAF_MAP_REFUSED;}
    const int *dni = gpu_peano_walk_domain_node_index(), *dtask = gpu_peano_walk_domain_task();
    const int n_leaves = NTopleaves;
    if(!dni || !dtask || n_leaves <= 0) {return GX_TOP_LEAF_MAP_MALFORMED;}
    if(!gx_top_leaf_map_built) {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        const int node_base = tree->node_base, node_capacity = tree->node_capacity, ntask = NTask;
        const unsigned int *flags = tree->node_bitflags;
        /* the span is the largest top-leaf offset; a leaf outside the node range is the first defect */
        int max_off = -1, outside = 0;
        Kokkos::parallel_reduce("gx_top_leaf_map_span", Kokkos::RangePolicy<>(0, n_leaves), KOKKOS_LAMBDA(int i, int &mx, int &bad) {
            const int off = dni[i] - node_base;
            if(off < 0 || off >= node_capacity || dtask[i] < 0 || dtask[i] >= ntask) {bad = 1; return;}
            if(!(flags[off] & (1u << BITFLAG_TOPLEVEL)) || (flags[off] & (1u << BITFLAG_INTERNAL_TOPLEVEL))) {bad = 1; return;}
            if(off > mx) {mx = off;}
        }, Kokkos::Max<int>(max_off), Kokkos::Max<int>(outside));
        /* a Max reduction starts from the type's lowest value, so a flag no lane raised reads below zero */
        if(outside > 0 || max_off < 0) {return GX_TOP_LEAF_MAP_MALFORMED;}
        const int span = max_off + 1;
        if(span > gx_top_leaf_map_cap) {
            gx_top_leaf_map_release();
            gx_top_leaf_map = (int *) gizmo_gpu_alloc_device((size_t) span * sizeof(int), "ngl_moded_top_leaf_map");
            if(!gx_top_leaf_map) {gx_top_leaf_map_given_up = 1; return GX_TOP_LEAF_MAP_REFUSED;}
            gx_top_leaf_map_cap = span;
        }
        gx_top_leaf_map_span = span;
        int *map = gx_top_leaf_map;
        Kokkos::parallel_for("gx_top_leaf_map_clear", Kokkos::RangePolicy<>(0, span), KOKKOS_LAMBDA(int k) {map[k] = -1;});
        int twice = 0;
        Kokkos::parallel_reduce("gx_top_leaf_map_fill", Kokkos::RangePolicy<>(0, n_leaves), KOKKOS_LAMBDA(int i, int &dup) {
            if(Kokkos::atomic_compare_exchange(&map[dni[i] - node_base], -1, i) != -1) {dup = 1;}
        }, Kokkos::Max<int>(twice));
        if(twice > 0) {gx_top_leaf_map_release(); return GX_TOP_LEAF_MAP_MALFORMED;}
        gx_top_leaf_map_built = 1;
    }
    out->leaf_of_node = gx_top_leaf_map; out->span = gx_top_leaf_map_span;
    out->domain_task = dtask; out->domain_node_index = dni; out->n_topleaves = n_leaves;
    return GX_TOP_LEAF_MAP_OK;
}

/* Give the workspace back.  Called once, at shutdown, before Kokkos is
 * finalized -- Kokkos must not be torn down while an allocation it is tracking
 * is still owned.  Deliberately NOT hung off the tree epoch or the domain
 * decomposition: this storage is persistent on purpose, and freeing it there
 * would turn a once-per-run allocation into per-rebuild churn, which is the
 * cost the generation stamp exists to avoid. */
void gx_touched_set_release(void)
{
    /* Ordering, not cleanup (gpu_spatial_index_free states the rule): kokkos_free
       does not synchronize. This runs on the controlled-stop path as well as the
       normal one, where a kernel may well still be in flight, so incidental
       completion is not an ownership contract. Fence once if anything is held. */
    if(g_touched_set.seen || g_touched_set.list || g_touched_set.counter || g_touched_set.mass_verdict) {Kokkos::fence();}
    if(g_touched_set.seen)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_touched_set.seen);}
    if(g_touched_set.list)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_touched_set.list);}
    if(g_touched_set.counter) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_touched_set.counter);}
    touched_mass_verdict_free();
    g_touched_set = GxTouchedSet{};
}

/* ============================================================================
 * The motion-target set and the raise it feeds (declared in gpu_neighbor_list.h).
 * ========================================================================== */
static struct GxMotionTargetSet g_motion_targets;
static int g_motion_targets_armed = 0;
static bool g_motion_targets_refresh_shadow = false;

int gx_motion_target_ensure(int local_particle_slots)
{
    if(local_particle_slots <= 0) {return 1;}
    if(g_motion_targets.capacity >= local_particle_slots && g_motion_targets.seen) {return 0;}
    gx_motion_target_release();
    unsigned int *seen    = (unsigned int *) ngl_alloc_shared((size_t)local_particle_slots * sizeof(unsigned int), "motion_target_seen");
    int          *list    = (int *)          ngl_alloc_shared((size_t)local_particle_slots * sizeof(int),          "motion_target_list");
    int          *counter = (int *)          ngl_alloc_shared(sizeof(int),                                         "motion_target_counter");
    if(!seen || !list || !counter) {
        if(seen)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(seen);}
        if(list)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(list);}
        if(counter) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(counter);}
        return 1;
    }
    for(int k = 0; k < local_particle_slots; k++) {seen[k] = 0u;}
    *counter = 0;
    g_motion_targets.seen = seen; g_motion_targets.list = list; g_motion_targets.counter = counter;
    g_motion_targets.capacity = local_particle_slots; g_motion_targets.gen = 0u;
    return 0;
}

void gx_motion_target_begin_call(bool refresh_shadow)
{
    g_motion_targets_refresh_shadow = refresh_shadow;
    if(++g_motion_targets.gen == 0u) {
        for(int k = 0; k < g_motion_targets.capacity; k++) {g_motion_targets.seen[k] = 0u;}
        g_motion_targets.gen = 1u;
    }
    if(g_motion_targets.counter) {*g_motion_targets.counter = 0;}
}

bool gx_motion_target_tracks_shadow(void) {return g_motion_targets_refresh_shadow;}

struct GxMotionTargetSet gx_motion_target_view(void) {return g_motion_targets;}

void gx_motion_target_mark_host(int j)
{
    /* Serial host callers only (the writeback apply loop, a host module's own
     * loop); the device mark is the atomic form. */
    struct GxMotionTargetSet &ts = g_motion_targets;
    if(!ts.seen || j < 0 || j >= ts.capacity) {return;}
    if(ts.seen[j] == ts.gen) {return;}
    ts.seen[j] = ts.gen;
    const int slot = (*ts.counter)++;
    if(slot < ts.capacity) {ts.list[slot] = j;}
}

void gx_motion_target_set_armed(int armed) {g_motion_targets_armed = armed;}
int  gx_motion_target_armed(void) {return g_motion_targets_armed;}

void gx_motion_target_consume(int need_device_fence, bool raise_motion)
{
    if(!g_motion_targets.counter || !g_motion_targets.list) {
        g_motion_targets_refresh_shadow = false;
        return;
    }
    /* Only device callers write through GPU atomics; host-only Mode B callers
     * pass need_device_fence = 0 so they skip an unnecessary device fence. */
    if(need_device_fence) {Kokkos::fence();}
    const int claimed = *g_motion_targets.counter;
    const int n = (claimed < g_motion_targets.capacity) ? claimed : g_motion_targets.capacity;
    if(g_motion_targets_refresh_shadow) {
        host_walk_shadow_update_indices(g_motion_targets.list, n);
        g_motion_targets_refresh_shadow = false;
    }
    if(n > 0 && raise_motion) {gizmo_motion_bound_raise(g_motion_targets.list, n);}
    *g_motion_targets.counter = 0;
}

void gx_motion_target_release(void)
{
    if(g_motion_targets.seen || g_motion_targets.list || g_motion_targets.counter) {Kokkos::fence();}
    if(g_motion_targets.seen)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_motion_targets.seen);}
    if(g_motion_targets.list)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_motion_targets.list);}
    if(g_motion_targets.counter) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_motion_targets.counter);}
    g_motion_targets = GxMotionTargetSet{};
    g_motion_targets_refresh_shadow = false;
}

void gizmo_motion_bound_raise(const int *idx, int n)
{
    if(n <= 0 || !idx) {return;}
    /* The tree records which top-level nodes changed, for the exchange after
     * the step's kick. */
    gravity_note_motion_bound(idx, n);
    /* The kept gas neighbour index follows the same velocities. */
    gpu_step_sidx_raise_motion(idx, n);
}

void gx_touched_set_drift_and_mark(integertime time1,
                                   void (*on_drifted)(const int *, int, void *),
                                   void *on_drifted_ctx)
{
    if(!g_touched_set.counter || !g_touched_set.list) {return;}

    /* The recorder is a device kernel writing into shared space, so its writes
     * are not visible to the loop below until it has finished.  Without this the
     * count reads as whatever was there when the launch returned. */
    Kokkos::fence();

    /* The cursor counts every claim, including any the list had no room for, so
     * it is what the append attempted rather than what the list holds.  The two
     * agree unless the generation stamp and the list disagree about how many
     * owned slots there are, which the ensure makes impossible -- but the
     * consequence of trusting the cursor if they ever did is a read past the
     * allocation, here, several kernel launches before the anomaly that records
     * the overflow is ever looked at.  So the allocation bounds the read, and the
     * anomaly stays the thing that reports it. */
    g_touched_consumed_this_epoch = 1;   /* the fence above has waited for this epoch's claims */
    const int claimed = *g_touched_set.counter;
    const int n = (claimed < g_touched_set.capacity) ? claimed : g_touched_set.capacity;
    /* First claims for THIS pass. Reported separately from the pass and call
       counts so a reduction factor is read rather than inferred from a quotient
       whose denominator has to be guessed. */
    if(n <= 0) {return;}

    /* Which of these are actually behind is drift_particles_batch's question and
     * it already answers it -- deciding it here as well would be a second place
     * owning the same test.  So it is asked to hand its compaction back, in
     * place: the recorded list becomes the advanced list, and `n_drifted` is how
     * much of it is live.  The status it returns says only that a controlled stop
     * is pending somewhere, so nothing branches on it. */
    int n_drifted = 0;
    (void) drift_particles_batch(g_touched_set.list, n, time1,
                                 g_touched_set.list, &n_drifted);

    /* drift_particle rescales KernelRadius, so a particle it ADVANCED owes a
     * dirty mark -- and only those.  Marking everything the walk recorded would
     * mark the already-current majority too: measured on a mixed-timebin vehicle,
     * only 19.3% of recorded particles were behind, so that is several times the
     * cache invalidation the work actually justifies, and it can push the dirty
     * tracker over its promote-to-all threshold for nothing. */
    if(n_drifted > 0) {
        gizmo_mark_kernel_radius_dirty_indices(g_touched_set.list, n_drifted);
        if(on_drifted) {on_drifted(g_touched_set.list, n_drifted, on_drifted_ctx);}
    }

#if BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
    /* A drift through an outflow face removes the particle (its Mass becomes 0), so the mass verdicts the
     * recording walk left for the particles just advanced may no longer hold: they are retired, and the next
     * visit reads Mass again.  Without such faces a drift cannot change whether a mass is positive. */
    if(n_drifted > 0 && g_touched_set.mass_verdict) {
        unsigned int *verdict = g_touched_set.mass_verdict;
        const int *advanced = g_touched_set.list;
        const int capacity = g_touched_set.capacity;
        Kokkos::parallel_for("touched_mass_verdict_retire", Kokkos::RangePolicy<>(0, n_drifted),
                             KOKKOS_LAMBDA(int k) {const int j = advanced[k]; if(j >= 0 && j < capacity) {verdict[j] = 0u;}});
        /* Finished before anything else runs: the next pass may walk on the host, which would
         * otherwise rewrite the list this kernel reads. */
        Kokkos::fence();
    }
#endif

    *g_touched_set.counter = 0;
}


/* Put this rank into the state a fused device walk needs, and describe its tree.
 * Returns 0 with `out` filled, or 1 with the walk declined and the host to answer.
 *
 * A fused walk evaluates the pair kernel at the leaf it just reached, so unlike
 * a discovery walk it reads particle fields, and unlike the host walker it
 * cannot drift a stale one when it gets there -- that needs a lock.  So both the
 * particles and the node geometry have to be current BEFORE the launch, and this
 * is where that is arranged, once, ahead of any discovery round.
 *
 * The particle half is NOT arranged here.  It used to be a full-rank drift, on
 * the argument that discovering the reached set first would mean doing the walk
 * twice and buy nothing.  Both halves of that were wrong at small active counts:
 * a call below ten thousand actives reaches on the order of a thousand leaves
 * while the drift advanced essentially the entire local pool, and the second
 * traversal costs a small fraction of the drift it removes.  Discovery is now
 * what decides which particles are brought current, per pass, at the three
 * evaluation sites in mesh/neighbor_loop_runner.cc -- the two shapes this rank's
 * own self walk takes, and the queries its peers sent.
 *
 * What this preparation still owes the walk is everything that cannot be
 * discovered: the node geometry, which decides where the walk goes and so cannot
 * be repaired from what it reached.  It sweeps the whole tree when nothing else
 * has.  The receiver walk declines instead of sweeping when gravity is compiled
 * in, on the ground that it would drift the entire tree on behalf of a walk that
 * touches part of it; that reasoning applies here too, and the only thing
 * standing against it is that a fused walk cannot take the lock a host walk uses
 * to drift a node when it arrives.  Closing that gap is a separate piece of
 * work.  The one state a sweep cannot repair is a host lazy drift that has
 * already advanced nodes at this time: a sweep skips nodes that are current, so
 * their mirrors stay behind, and the host has to answer. */
int gx_device_fused_walk_prepare(struct GxDeviceTreeView *out, const char *caller)
{
    GIZMO_GPU_ENSURE_ALL_FRESH();

    const int num_local = ghost_get_num_local();
    if(num_local <= 0) {
        static int reported = 0;
        if(!reported) {
            reported = 1;
            printf("%s: task %d owns no local particles, so it cannot answer on the device; this call falls back for every rank\n",
                   caller, ThisTask);
            fflush(stdout);
        }
        return 1;
    }

    if(gx_device_tree_view_build(out, num_local, caller) != 0) {return 1;}

    /* A walk from the root dereferences the root node before it tests anything,
     * so an empty or half-built tree is not a walk that returns nothing -- it is
     * an unbounded read.  The node capacity cannot catch it, because that is the
     * mirror's allocation rather than the number of nodes actually built, so a
     * built count of zero passes every bound test in the traversal.  Test the
     * built count itself, here, where declining is still free. */
    if(Numnodestree <= 0 || out->node_base >= out->pseudo_start) {
        static int reported = 0;
        if(!reported) {
            reported = 1;
            printf("%s: task %d has %d built tree nodes; a walk from the root has nothing to enter, answering on the host\n",
                   caller, ThisTask, Numnodestree);
            fflush(stdout);
        }
        return 1;
    }

    /* ---- Everything above is a CAPABILITY question, answered from state that
     * already exists: does this rank own particles, is there a mirror, does it
     * cover what a walk can reach, is there a root to enter.  Everything below
     * REPAIRS state and is the expensive half.
     *
     * The order matters and is not incidental.  A rank that cannot describe its
     * tree declines, and under the collective vote that decision pulls the WHOLE
     * call off Mode D -- so any repair performed before the checks is work
     * paid for an answer that is then thrown away, on every rank.  Ask first,
     * repair second.
     *
     * Nothing below invalidates the view built above: the drift neither creates
     * nor destroys particles, and the node sweep writes through the mirror
     * arrays the view already points at rather than reallocating them. */

    /* The walk reads particle fields and cannot drift a stale one when it gets
     * there.  It does NOT follow that the whole rank has to be current: what the
     * walk reads is the leaves it reaches, and a call below ten thousand actives
     * reaches on the order of a thousand of them out of half a million.  So the
     * particles are brought current per discovery pass, against the set that pass
     * actually recorded, at mesh/neighbor_loop_runner.cc's three evaluation sites --
     * which is the same three-stage shape the host backend at those sites has
     * always had, and the same one move_particles, the neighbour-list hook, the
     * Mode B walker and the ghost send-list certify already use.
     *
     * Nothing is voted on here for the particles, and that is deliberate.  Every
     * rank carries the same obligation and discharges it the same way; the drift
     * enters no collective and its only failure report is that a controlled stop
     * is already pending, which is a property of the run rather than of this
     * rank.  A vote would create the divergence it was meant to prevent.
     *
     * The workspace the recording writes into IS a capability, and is arranged
     * here for exactly that reason: it can fail rank-locally, so it belongs where
     * declining is still collective. */
    if(gx_touched_set_ensure(out->local_particle_slots) != 0) {
        static int reported = 0;
        if(!reported) {
            reported = 1;
            printf("%s: task %d could not hold the touched-set workspace for %d local particles; this call falls back for every rank\n",
                   caller, ThisTask, out->local_particle_slots);
            fflush(stdout);
        }
        return 1;
    }
    /* The epoch is a capability too, and it is refused only when another phase still holds the
     * recorder.  Declining here routes it through the same collective vote as a workspace that
     * could not be allocated, so every rank falls back together -- and a refusal must never be
     * walked past, because it leaves the previous epoch's stamps standing. */
    if(gx_touched_set_begin_call() != 0) {
        static int reported = 0;
        if(!reported) {
            reported = 1;
            printf("%s: task %d could not open a touched-set epoch; this call falls back for every rank\n",
                   caller, ThisTask);
            fflush(stdout);
        }
        return 1;
    }
    /* From here the epoch is OPEN, and this function owns it until it reports success.  The
     * caller arms its own guard only once we return 0, so anything that leaves by another door
     * has to close the epoch itself -- otherwise the recorder stays held, every later call is
     * refused, and the run is pinned to its fallback while looking exactly like the mechanism
     * working.  That is the failure the caller's guard was added to prevent, and it reappears
     * here because opening and closing sat with different owners.  Holding it in a scope guard
     * puts both with whoever opened it, so a return added below cannot reintroduce it. */
    struct FusedPrepareEpoch {
        int held = 1;
        ~FusedPrepareEpoch() {if(held) {gx_touched_set_retire(GX_TOUCHED_OWNER_FUSED_WALK);}}
    } prepare_epoch;

    const int nodes_already_current = gpu_gravity_tree_nodes_current_at(All.Ti_Current) ? 1 : 0;
    /* Nothing dirtied them, so the span the census measures starts here. */
    if(!nodes_already_current) {
        /* A host lazy drift already advanced nodes at this time.  The sweep skips
         * nodes that are current, so their mirrors would stay behind it, and that
         * state cannot be repaired here.  Expected on some calls rather than
         * exceptional -- but reported, because the fallback is collective and an
         * unexplained absence of the device path is indistinguishable from a
         * device path that ran. */
        /* A host lazy drift may have advanced nodes at this time without writing
         * their mirrors, and the ordinary sweep skips exactly those.  Mode-D used
         * to answer that by forcing the variant that rewrites EVERY mirror --
         * ~1.99M of them, to serve a walk that opens a few thousand nodes.
         *
         * It no longer needs to, because the walk now carries its own answer to
         * both classes of staleness:
         *   (a) advanced-but-unmirrored -- the node dirty set recorded exactly
         *       which nodes those are, and repairing them is O(Ndirty), measured
         *       at ~9,200 per rank per span against ~1.99M mirrors;
         *   (b) never-advanced -- widen-on-open re-bounds the node from
         *       (len, node_ti, vmax), so it needs no advancement at all.
         * The two are one design: (b) is what makes (a) sufficient.
         *
         * ⛔ This is NOT "delete the sweep".  Mode-D stops FORCING one; the sweep
         * survives for its other three callers, and the sibling device receiver
         * walk already declines for this exact reason and says so in code
         * (gpu_neighbor_list.cc, "Gravity owns the sweep").  Mode-D is adopting
         * the policy its sibling already has.
         *
         * Any doubt falls back to the old behaviour: an unsafe or overflowed
         * dirty epoch, or a mirror that cannot carry the widening inputs, makes
         * gpu_node_dirty_bring_gravity_current() return nonzero and the full sweep runs.
         * Its claims are nodes the host drifted, so bringing them current is publishing them:
         * the same routine gravity uses, one consumer of the claim list. */
        int sweep_rc = 0;
        int _sweep_needed  = 1;
        /* ⛔ Widening needs its inputs. Without them the walk would open on the
         * stored length alone, which is only legal when something else certified
         * the geometry -- so a missing table or mirror DECLINES to the old sweep
         * rather than quietly narrowing the bound. */
        const int widen_armed = (out->drift_tables_ok && out->node_ti && out->node_vmax);
        if(gpu_gravity_tree_nodes_current_at(All.Ti_Current)) {
            _sweep_needed = 0;                       /* fully certified: widening not needed */
        } else if(!widen_armed) {
            _sweep_needed = 1;                       /* cannot widen -> must sweep */
        } else if(gpu_gravity_tree_oneway_safe_at(All.Ti_Current)) {
            _sweep_needed = 0;                       /* already safe to walk */
        } else if(gpu_node_dirty_bring_gravity_current(All.Ti_Current) == 0) {
            _sweep_needed = 0;                       /* O(Ndirty) repair sufficed */
        }
        if(_sweep_needed) {
            { sweep_rc = gpu_force_drift_nodes_ex(All.Ti_Current, /*refresh_mirrors_already_current=*/1); }

            if(sweep_rc != 0) {
                static int reported = 0;
                if(!reported) {
                    reported = 1;
                    printf("%s: task %d could not sweep the node geometry current; this call falls back for every rank\n",
                           caller, ThisTask);
                    fflush(stdout);
                }
                return 1;
            }
            /* The sweep has just rewritten every mirror, so whatever the lazy drift
             * had accumulated is answered and the census span restarts. ⛔ Only on
             * the path that actually swept: the repair path leaves the span alone,
             * because it answered the dirty set rather than the whole tree. */
        }
    }

    prepare_epoch.held = 0;   /* success: the epoch passes to the caller's guard, which retires it */
    return 0;
}

int gx_device_receiver_walk(const struct gx_export_envelope_t *envelopes, long n_env,
                            const int *envelope_peer,
                            unsigned int supply_mask, int search_mode,
                            mode_b_radius_policy_t radius_policy,
                            double j_radius_scale, double safety_factor,
                            const int *j_to_pool, int npart_bound,
                            int num_pool, struct ghost_send_set *send_set)
try {
    const bool symmetric = search_mode == NGB_SEARCH_SYMMETRIC;
    if(!symmetric && search_mode != NGB_SEARCH_ONEWAY) {return GX_RECEIVER_DECLINED;}
    if(n_env <= 0 || num_pool <= 0 || !send_set) {return GX_RECEIVER_DECLINED;}

    const int num_local = ghost_get_num_local();
    if(num_local <= 0) {return GX_RECEIVER_DECLINED;}

    /* Both staging passes must scale with the received queries. Check before
     * refreshing device state or allocating workspace, even on a sparse rank. */
    constexpr long GX_RECV_ITEMS_PER_ENVELOPE = 32;
    constexpr long GX_RECV_SYMMETRIC_MIN_ENVELOPES = 32;
    const int n_local_nodes = Numnodestree;
    const long nstage = symmetric ? (long)num_local + n_local_nodes : num_local;
    if(n_env < (nstage + GX_RECV_ITEMS_PER_ENVELOPE - 1) / GX_RECV_ITEMS_PER_ENVELOPE ||
       (symmetric && n_env < GX_RECV_SYMMETRIC_MIN_ENVELOPES)) {return GX_RECEIVER_DECLINED;}
    if(symmetric && (!Nodes_base || !Extnodes_base || !P || n_local_nodes <= 0 || n_local_nodes > MaxNodes)) {
        return GX_RECEIVER_DECLINED;
    }

    GIZMO_GPU_ENSURE_ALL_FRESH();
    struct GxDeviceTreeView tree_view;
    if(gx_device_tree_view_build_impl(&tree_view, num_local, "gx_device_receiver_walk", /*widen_on_open=*/false) != 0) {
        return GX_RECEIVER_DECLINED;
    }
    const int n_topleaves = NTopleaves;
    const double j_reach_scale = j_radius_scale * safety_factor;

    /* The traversal reads node geometry, which drifts, so the nodes have to be
     * current before it runs -- the host walk achieves that by drifting each
     * stale node as it reaches it, under a lock, which a kernel cannot do.
     *
     * Requiring some earlier caller to have swept them is not enough: the sweep
     * lives on the gravity path, so with self-gravity disabled nothing would
     * ever perform it and this traversal could never run at all, on problems
     * whose tree and mirror are perfectly valid.  Perform the sweep here when
     * nothing else has.  It is the same work the host walk would do node by
     * node, done once for the whole tree, and it is rank-local.
     *
     * The one case it cannot repair is a host lazy drift that has already
     * advanced nodes to this time: the sweep skips nodes that are already
     * current and so would leave their mirrors behind. Then, and only then, the
     * host answers. */
    if(!symmetric && !gpu_gravity_tree_nodes_current_at(All.Ti_Current)) {
        /* The geometry is current by neither route -- no sweep certified it and
         * this tree was not built at this time.  A host lazy drift at this time
         * advanced nodes without their mirrors, and a sweep skips already-current
         * nodes, so that state is unrepairable here and the host answers.
         * A tree BUILT after such a drift never reaches this branch: the build
         * rewrites every node and every mirror, and no later host walk can re-arm
         * the latch at this time because force_drift_node returns early on a node
         * that is already current. */
        if(force_host_lazy_drift_ti() == All.Ti_Current) {return GX_RECEIVER_DECLINED;}
#ifdef SELFGRAVITY_OFF
        /* No gravity walk exists to sweep the nodes in this build, so without
         * this the traversal could never run at all, however valid the tree and
         * its mirror are. */
        if(gpu_force_drift_nodes(All.Ti_Current) != 0) {return GX_RECEIVER_DECLINED;}
#else
        /* Gravity owns the sweep. Sweeping here instead would drift the whole
         * tree eagerly where the walks drift only what they touch, so leave the
         * geometry alone and let the host answer. */
        return GX_RECEIVER_DECLINED;
#endif
    }
    using DevSp = GIZMO_KOKKOS_DEVICE_SPACE;
    if(symmetric) {
        gx_walk_drift_tables_refresh();
        if(!g_walk_drift_tables_ok) {return GX_RECEIVER_DECLINED;}
    }
    const bool stage_nodes_on_host = symmetric && !gpu_tree_node_arrays_on_device() && !gizmo_gpu_default_space_is_host();

    /* One envelope's accepted pairs are distinct local particles, so a row can
     * never exceed num_local.  Sizing the emission buffer to at least that lets
     * every row fit whole, so no batch is ever abandoned for being dense and the
     * decline paths all sit before anything is written. */
    const long pair_cap = (GX_RECV_PAIR_FLOOR > (long)num_local) ? GX_RECV_PAIR_FLOOR : (long)num_local;

    /* Device buffers are persistent and grow on demand.  A failure here is
     * reported as a decline, not an abort: the caller runs the host walk, and
     * this window holds no collectives so no other rank needs to agree. */
    const GxReceiverPoolUse receiver_pool_use;
    /* Host buffers first: std::vector throws rather than returning null, and a
     * throw escaping this function would take the rank down between the envelope
     * exchange and the caller's reduction.  Reserving them here turns that into
     * the same decline every other resource failure produces. */
    try {
        if(stage_nodes_on_host && (!g_receiver_pool.node_bounds_h || g_receiver_pool.node_bounds_h_cap < (size_t)n_local_nodes)) {
            g_receiver_pool.node_bounds_h.reset(new GxRecvNodeBounds[n_local_nodes]);
            g_receiver_pool.node_bounds_h_cap = (size_t)n_local_nodes;
        }
        if(!symmetric && g_receiver_pool.leaf_h.size() < (size_t)num_local) {g_receiver_pool.leaf_h.resize((size_t)num_local);}
        if(g_receiver_pool.env_h.size() < (size_t)GX_RECV_BATCH) {g_receiver_pool.env_h.resize((size_t)GX_RECV_BATCH);}
        if(g_receiver_pool.counts_h.size() < (size_t)GX_RECV_BATCH) {g_receiver_pool.counts_h.resize((size_t)GX_RECV_BATCH);}
        if(g_receiver_pool.offsets_h.size() < (size_t)GX_RECV_BATCH) {g_receiver_pool.offsets_h.resize((size_t)GX_RECV_BATCH);}
        if(g_receiver_pool.pairs_h.size() < (size_t)pair_cap) {g_receiver_pool.pairs_h.resize((size_t)pair_cap);}
        if(g_receiver_pool.rows_h.size() < (size_t)GX_RECV_BATCH) {g_receiver_pool.rows_h.resize((size_t)GX_RECV_BATCH);}
    } catch(const std::bad_alloc &) {
        gx_device_receiver_release();
        printf("gx_device_receiver_walk: task %d could not reserve host staging for %d local leaves; answering on the host\n",
               ThisTask, num_local);
        fflush(stdout);
        return GX_RECEIVER_DECLINED;
    }

    bool dev_ok;
    try {
        dev_ok = gx_recv_grow(g_receiver_pool.leaf_d, g_receiver_pool.leaf_cap, (size_t)num_local, "gx_recv_leaf")
            && (!symmetric || gx_recv_grow(g_receiver_pool.node_bounds_d, g_receiver_pool.node_bounds_cap, (size_t)n_local_nodes, "gx_recv_node_bounds"))
            && gx_recv_grow(g_receiver_pool.env_d, g_receiver_pool.env_cap, (size_t)GX_RECV_BATCH, "gx_recv_env")
            && gx_recv_grow(g_receiver_pool.scratch_d, g_receiver_pool.scratch_cap, (size_t)GX_RECV_BATCH * GX_RECV_STRIDE, "gx_recv_scratch")
            && gx_recv_grow(g_receiver_pool.counts_d, g_receiver_pool.counts_cap, (size_t)GX_RECV_BATCH, "gx_recv_counts")
            && gx_recv_grow(g_receiver_pool.offsets_d, g_receiver_pool.offsets_cap, (size_t)GX_RECV_BATCH, "gx_recv_offsets")
            && gx_recv_grow(g_receiver_pool.pairs_d, g_receiver_pool.pairs_cap, (size_t)pair_cap, "gx_recv_pairs")
            && gx_recv_grow(g_receiver_pool.anomaly_d, g_receiver_pool.anomaly_cap, 1, "gx_recv_anomaly");
    } catch(const std::exception &) {
        dev_ok = false;
    }

    if(!dev_ok) {
        gx_device_receiver_release();
        printf("gx_device_receiver_walk: task %d could not reserve device buffers for %d local leaves; answering on the host\n",
               ThisTask, num_local);
        fflush(stdout);
        return GX_RECEIVER_DECLINED;
    }

    struct gx_recv_leaf_t *leaf_d = g_receiver_pool.leaf_d;
    GxRecvNodeBounds *node_bounds_d = symmetric ? g_receiver_pool.node_bounds_d : nullptr;
    struct gx_export_envelope_t *env_d = g_receiver_pool.env_d;
    int *scratch_d = g_receiver_pool.scratch_d;
    int *counts_d = g_receiver_pool.counts_d;
    int64_t *offsets_d = g_receiver_pool.offsets_d;
    int *pairs_d = g_receiver_pool.pairs_d;
    int *anomaly_d = g_receiver_pool.anomaly_d;
    std::vector<struct gx_recv_leaf_t> &leaf_h = g_receiver_pool.leaf_h;
    std::vector<struct gx_export_envelope_t> &env_h = g_receiver_pool.env_h;
    std::vector<int> &counts_h = g_receiver_pool.counts_h;
    std::vector<int64_t> &offsets_h = g_receiver_pool.offsets_h;
    std::vector<int> &pairs_h = g_receiver_pool.pairs_h;
    std::vector<struct gx_candidate_row> &rows_h = g_receiver_pool.rows_h;

    using UmHostI   = Kokkos::View<int*,     Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    using UmHostI64 = Kokkos::View<int64_t*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    using UmDevI    = Kokkos::View<int*,     DevSp, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    using UmDevI64  = Kokkos::View<int64_t*, DevSp, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;

    int status_staging_failed = 0;
    if(symmetric) {
        const struct NODE *nodes = Nodes_base;
        const struct extNODE *ext = Extnodes_base;
        struct particle_data *pp = P;
        const struct gas_cell_data *cell = CellP;
        const integertime ti_now = All.Ti_Current;
        const double max_kr = (double)All.MaxKernelRadius;
        const double min_kr = (double)All.MinKernelRadius;
        const double growth = kernel_radius_drift_max_growth_factor();
        const struct DriftKickTableView tables = g_walk_drift_tables;
        if(stage_nodes_on_host) {
            /* Read the canonical nodes where they reside and upload only the compact bounds. */
            const struct DriftKickTableView host_tables = drift_kick_table_view_host();
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_local_nodes))
            for(int k = 0; k < n_local_nodes; k++) {
                g_receiver_pool.node_bounds_h[k] = gx_recv_predict_node(nodes[k], ext[k], supply_mask, ti_now, host_tables, max_kr);
            }
            gizmo_gpu_copy_to_device(node_bounds_d, g_receiver_pool.node_bounds_h.get(), (size_t)n_local_nodes * sizeof(GxRecvNodeBounds));
        } else {
            Kokkos::parallel_for("gx_recv_node_bounds", n_local_nodes, KOKKOS_LAMBDA(int k) {
                node_bounds_d[k] = gx_recv_predict_node(nodes[k], ext[k], supply_mask, ti_now, tables, max_kr);
            });
        }
        Kokkos::parallel_for("gx_recv_leaf_bounds", num_local, KOKKOS_LAMBDA(int j) {
            struct gx_recv_leaf_t rec{};
            rec.type = -1;
            const int type = (int)pp[j].Type;
            if(type >= 0 && type < 6 && (supply_mask & (1u << type)) && pp[j].Mass > 0) {
                rec.type = type;
                rec.motion = particle_motion_envelope(j, pp, cell, ti_now, &tables, rec.pos, &rec.half_width);
#ifdef GENERAL_RELATIVITY
                if(type == 0 && rec.motion != PARTICLE_MOTION_CURRENT) {rec.motion = PARTICLE_MOTION_UNBOUNDED;}
#endif
                if(rec.motion == PARTICLE_MOTION_CURRENT) {
                    rec.h = nlr_particle_symmetric_radius(pp[j], radius_policy) * j_reach_scale;
                } else if(rec.motion == PARTICLE_MOTION_BOUNDED) {
                    rec.h = nlr_particle_symmetric_radius_after_drift_P(j, pp, growth, min_kr, radius_policy) * j_reach_scale;
                }
            }
            leaf_d[j] = rec;
        });
        Kokkos::fence();
        if(gizmo_gpu_check_last_error("gx_recv_symmetric_bounds", num_local) != 0) {
            status_staging_failed = 1;
        }
    } else {
        /* The one-way path stages leaves on the host. The symmetric leaf kernel
         * lets the shared accept validate each candidate's pool slot. */
        const integertime ti_now = All.Ti_Current;
        const struct DriftKickTableView drift_tables = drift_kick_table_view_host();
        long n_unmapped = 0;
#pragma omp parallel for schedule(static) reduction(+:n_unmapped)
        for(int j = 0; j < num_local; j++) {
            struct gx_recv_leaf_t rec{};
            int in_pool = 0;
            if(j_to_pool && j < npart_bound) {
                const int pp = j_to_pool[j];
                in_pool = (pp >= 0 && pp < num_pool);
            }
            /* The pool holds every particle of positive mass (gx_send_set_accept_rows), so one
               missing from it is a stale or corrupt map, stopped below rather than hidden. */
            if(P[j].Mass > 0 && !in_pool) {n_unmapped++;}
            rec.type = (P[j].Mass > 0 && in_pool) ? (int)P[j].Type : -1;
            rec.pos[0] = (double)P[j].Pos[0]; rec.pos[1] = (double)P[j].Pos[1]; rec.pos[2] = (double)P[j].Pos[2];
            rec.half_width = 0.0;
            if(rec.type >= 0) {
                rec.motion = particle_motion_envelope(j, P, CellP, ti_now, &drift_tables, rec.pos, &rec.half_width);
            }
            leaf_h[(size_t)j] = rec;
        }
        if(n_unmapped > 0) {
            printf("gx_device_receiver_walk: task %d has %ld particles of positive mass with no supply-pool slot\n",
                   ThisTask, n_unmapped);
            fflush(stdout);
            gizmo_request_controlled_stop(7738, "gx_device_receiver_walk: supply map missing particles of positive mass",
                                          __FILE__, __LINE__, __FUNCTION__);
            status_staging_failed = 1;
        }
        Kokkos::View<struct gx_recv_leaf_t*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
            lh(leaf_h.data(), (size_t)num_local);
        Kokkos::View<struct gx_recv_leaf_t*, DevSp, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
            ld(leaf_d, (size_t)num_local);
        Kokkos::deep_copy(ld, lh);
    }

    {   /* clear the malformed-tree report */
        int zero = 0;
        Kokkos::View<const int, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> zh(&zero);
        Kokkos::View<int, DevSp, Kokkos::MemoryTraits<Kokkos::Unmanaged>> zd(anomaly_d);
        Kokkos::deep_copy(zd, zh);
    }

    int status = status_staging_failed ? GX_RECEIVER_FAILED : GX_RECEIVER_COMPLETED;

    for(long base = 0; base < n_env && status == GX_RECEIVER_COMPLETED; base += GX_RECV_BATCH) {
        const int nb = (int)((n_env - base < GX_RECV_BATCH) ? (n_env - base) : GX_RECV_BATCH);
        for(int b = 0; b < nb; b++) {env_h[(size_t)b] = envelopes[base + b];}
        {
            Kokkos::View<struct gx_export_envelope_t*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
                eh(env_h.data(), (size_t)nb);
            Kokkos::View<struct gx_export_envelope_t*, DevSp, Kokkos::MemoryTraits<Kokkos::Unmanaged>>
                ed(env_d, (size_t)nb);
            Kokkos::deep_copy(ed, eh);
        }

        /* Walk: bounded write into the row's scratch slot, true count returned. */
        {
            const struct gx_export_envelope_t *env_v = env_d;
            const struct gx_recv_leaf_t *leaf_v = leaf_d;
            int *scratch_v = scratch_d; int *counts_v = counts_d; int *anom_v = anomaly_d;
            const int stride = GX_RECV_STRIDE;
            Kokkos::parallel_for("gx_recv_walk", nb, KOKKOS_LAMBDA(int b) {
                counts_v[b] = gx_recv_walk_one(env_v[b], tree_view, supply_mask, node_bounds_d,
                                               n_local_nodes, n_topleaves, j_reach_scale, leaf_v, anom_v,
                                               &scratch_v[(size_t)b * stride], stride);
            });
            Kokkos::fence();
            if(gizmo_gpu_check_last_error("gx_recv_walk", nb) != 0) {
                status = GX_RECEIVER_FAILED; break;
            }
        }

        int64_t batch_total = 0;
        {
            int *counts_v = counts_d; int64_t *offsets_v = offsets_d;
            Kokkos::parallel_scan("gx_recv_scan", nb,
                KOKKOS_LAMBDA(int b, int64_t &update, const bool final) {
                    const int64_t v = (int64_t)counts_v[b];
                    if(final) {offsets_v[b] = update;}
                    update += v;
                }, batch_total);
            Kokkos::fence();
        }
        if(batch_total < 0) {
            printf("gx_device_receiver_walk: task %d prefix sum over %d envelopes produced a negative pair count (%lld)\n",
                   ThisTask, nb, (long long)batch_total);
            fflush(stdout);
            endrun(90001025);
            status = GX_RECEIVER_FAILED; break;
        }
        if(batch_total == 0) {continue;}

        Kokkos::deep_copy(UmHostI(counts_h.data(), (size_t)nb),  UmDevI(counts_d, (size_t)nb));
        Kokkos::deep_copy(UmHostI64(offsets_h.data(), (size_t)nb), UmDevI64(offsets_d, (size_t)nb));

        /* Emit in as many passes as the fixed output buffer needs.  Split points
         * are row boundaries chosen from the counts already in hand, so every
         * pass fits by construction and no batch is ever abandoned for being
         * dense. */
        int r0 = 0;
        while(r0 < nb && status == GX_RECEIVER_COMPLETED) {
            int r1 = r0; int64_t sub_total = 0;
            while(r1 < nb && sub_total + (int64_t)counts_h[(size_t)r1] <= pair_cap) {
                sub_total += (int64_t)counts_h[(size_t)r1];
                r1++;
            }
            if(r1 == r0) {
                /* The buffer holds num_local, and one envelope cannot admit a
                 * local particle twice -- the exported subtrees are disjoint --
                 * so a row this large means the traversal emitted a duplicate. */
                printf("gx_device_receiver_walk: task %d envelope %ld admits %d pairs against %d local particles; the traversal has emitted a duplicate\n",
                       ThisTask, base + r0, counts_h[(size_t)r0], num_local);
                fflush(stdout);
                endrun(90001026);
                status = GX_RECEIVER_FAILED; break;
            }
            const int64_t sub_base = offsets_h[(size_t)r0];
            {
                const struct gx_export_envelope_t *env_v = env_d;
                const struct gx_recv_leaf_t *leaf_v = leaf_d;
                int *scratch_v = scratch_d; int *counts_v = counts_d;
                int64_t *offsets_v = offsets_d; int *pairs_v = pairs_d; int *anom_v = anomaly_d;
                const int stride = GX_RECV_STRIDE;
                const int rr0 = r0;
                Kokkos::parallel_for("gx_recv_compact", r1 - r0, KOKKOS_LAMBDA(int t) {
                    const int b = rr0 + t;
                    const int n = counts_v[b];
                    if(n <= 0) {return;}
                    const int64_t dst = offsets_v[b] - sub_base;
                    if(n <= stride) {
                        const size_t src = (size_t)b * stride;
                        for(int c = 0; c < n; c++) {pairs_v[dst + c] = scratch_v[src + c];}
                    } else {
                        /* Overflowed its scratch slot: re-walk straight into the
                         * final position. */
                        gx_recv_walk_one(env_v[b], tree_view, supply_mask, node_bounds_d,
                                         n_local_nodes, n_topleaves, j_reach_scale, leaf_v,
                                         anom_v, &pairs_v[dst], n);
                    }
                });
                Kokkos::fence();
                if(gizmo_gpu_check_last_error("gx_recv_compact", r1 - r0) != 0) {
                    status = GX_RECEIVER_FAILED; break;
                }
            }

            Kokkos::deep_copy(UmHostI(pairs_h.data(), (size_t)sub_total),
                              UmDevI(pairs_d, (size_t)sub_total));
            /* Hand each row's candidates to the shared accept, which drifts them and
             * keeps the exact set.  Envelopes arrive grouped by peer in ascending
             * order, so a peer that spans a pass or a batch boundary simply carries
             * on in the next call. */
            long n_rows = 0;
            for(int b = r0; b < r1; b++) {
                const int t = envelope_peer[base + b];
                if(t < 0 || t >= NTask) {
                    /* Every envelope's sender is known; one that is not would have
                     * its candidates silently dropped, so stop rather than under-include. */
                    printf("gx_device_receiver_walk: task %d envelope %ld names sender %d, outside 0..%d\n",
                           ThisTask, base + b, t, NTask - 1);
                    fflush(stdout);
                    gizmo_request_controlled_stop(7737, "gx_device_receiver_walk: envelope with no valid sender",
                                                  __FILE__, __LINE__, __FUNCTION__);
                    status = GX_RECEIVER_FAILED;
                    break;
                }
                if(t == ThisTask || counts_h[(size_t)b] == 0) {continue;}   /* an envelope that found nothing has no row */
                const int64_t off = offsets_h[(size_t)b] - sub_base;
                struct gx_candidate_row row = {&env_h[(size_t)b], t, &pairs_h[(size_t)off], counts_h[(size_t)b]};
                rows_h[(size_t)n_rows++] = row;
            }
            if(status == GX_RECEIVER_COMPLETED &&
               gx_send_set_accept_rows(send_set, rows_h.data(), n_rows, search_mode,
                                       radius_policy, j_radius_scale, safety_factor) != 0) {
                status = GX_RECEIVER_FAILED;
            }
            r0 = r1;
        }
    }

    int anomaly = 0;
    {
        Kokkos::View<int, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> ah(&anomaly);
        Kokkos::View<const int, DevSp, Kokkos::MemoryTraits<Kokkos::Unmanaged>> ad(anomaly_d);
        Kokkos::deep_copy(ah, ad);
    }

    /* Stop on a malformed tree, including any walk link into an unstaged node. */
    if(anomaly) {
        printf("gx_device_receiver_walk: task %d encountered an invalid tree index or node bound\n",
               ThisTask);
        fflush(stdout);
        endrun(90001024);
        return GX_RECEIVER_FAILED;
    }
    /* A pass that gave up reports FAILED rather than declining: what it already
     * handed to the send set cannot be taken back by a host rerun. */
    return status;
} catch(const std::exception &) {
    try {gizmo_gpu_fence_device();} catch(...) {}
    if(send_set && gx_send_set_can_decline(send_set)) {return GX_RECEIVER_DECLINED;}
    gizmo_request_controlled_stop(7711, "gx_device_receiver_walk: exception after send-set emission",
                                  __FILE__, __LINE__, __FUNCTION__);
    return GX_RECEIVER_FAILED;
}

static int gx_device_receiver_free_device_buffers(void)
{
    const int had_dev = (g_receiver_pool.leaf_d || g_receiver_pool.node_bounds_d || g_receiver_pool.env_d ||
                         g_receiver_pool.scratch_d || g_receiver_pool.counts_d || g_receiver_pool.offsets_d ||
                         g_receiver_pool.pairs_d || g_receiver_pool.anomaly_d) ? 1 : 0;
    if(!had_dev) {return 0;}
    try {gizmo_gpu_fence_device();}
    catch(...) {
        gizmo_request_controlled_stop(7711, "gx_device_receiver_free_device_buffers: device fence failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    if(g_receiver_pool.leaf_d) {gizmo_gpu_free_device_unfenced(g_receiver_pool.leaf_d); g_receiver_pool.leaf_d = nullptr; g_receiver_pool.leaf_cap = 0;}
    if(g_receiver_pool.node_bounds_d) {gizmo_gpu_free_device_unfenced(g_receiver_pool.node_bounds_d); g_receiver_pool.node_bounds_d = nullptr; g_receiver_pool.node_bounds_cap = 0;}
    if(g_receiver_pool.env_d) {gizmo_gpu_free_device_unfenced(g_receiver_pool.env_d); g_receiver_pool.env_d = nullptr; g_receiver_pool.env_cap = 0;}
    if(g_receiver_pool.scratch_d) {gizmo_gpu_free_device_unfenced(g_receiver_pool.scratch_d); g_receiver_pool.scratch_d = nullptr; g_receiver_pool.scratch_cap = 0;}
    if(g_receiver_pool.counts_d) {gizmo_gpu_free_device_unfenced(g_receiver_pool.counts_d); g_receiver_pool.counts_d = nullptr; g_receiver_pool.counts_cap = 0;}
    if(g_receiver_pool.offsets_d) {gizmo_gpu_free_device_unfenced(g_receiver_pool.offsets_d); g_receiver_pool.offsets_d = nullptr; g_receiver_pool.offsets_cap = 0;}
    if(g_receiver_pool.pairs_d) {gizmo_gpu_free_device_unfenced(g_receiver_pool.pairs_d); g_receiver_pool.pairs_d = nullptr; g_receiver_pool.pairs_cap = 0;}
    if(g_receiver_pool.anomaly_d) {gizmo_gpu_free_device_unfenced(g_receiver_pool.anomaly_d); g_receiver_pool.anomaly_d = nullptr; g_receiver_pool.anomaly_cap = 0;}
    return 1;
}

extern "C" int gx_device_receiver_trim_if_idle(void)
{
    int trimmed = 0;
#if defined(GALSF_FB_FIRE_RT_HIIHEATING)
    trimmed |= gpu_ngb_filter_hii_trim_if_idle_();
#endif
    if(!g_receiver_pool_in_use && gx_device_receiver_free_device_buffers() > 0) {trimmed = 1;}
    return trimmed;
}

void gx_device_receiver_release(void)
{
    if(gx_device_receiver_free_device_buffers() < 0) {return;}
    g_receiver_pool = GxReceiverPool{};
}


/* The ghost supply pool and its reverse map, selected where P[] lives (see gpu_neighbor_list.h).  The kernels read only
 * Type and Mass (sfc_pool_member) and no All.* field.  Declines (-1) before touching the outputs' contents in any way the
 * host path would not overwrite. */
int gizmo_gpu_build_supply_pool(int num_total, int type_bitmask, int **pool_out, int *j_to_pool_out)
{
    if(!pool_out || !j_to_pool_out || num_total <= 0 || !P) {return -1;}
    *pool_out = NULL;
    if(!gizmo_particle_storage_is_device_resident() ||
       !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) num_total)) {return -1;}
    const size_t map_b = (size_t) num_total * sizeof(int);
    if(!gizmo_device_has_room(2 * map_b, 0.5)) {return -1;}   /* the map, and the pool at its largest */
    int *d_map = (int *) gizmo_gpu_alloc_device(map_b, "gx_supply_map");
    if(!d_map) {return -1;}
    const struct particle_data *P_d = P;
    const int mask = type_bitmask;
    int n_pool = 0, *d_pool = NULL, *h_pool = NULL;
    bool ok = true;
    try {
        /* exclusive scan in index order: the slot a member gets is the one the host's ordered selection gives it */
        Kokkos::parallel_scan("gx_supply_pool_scan", Kokkos::RangePolicy<>(0, num_total),
            KOKKOS_LAMBDA(const int i, int &before, const bool final_pass) {
                const int member = sfc_pool_member(&P_d[i], mask);
                if(final_pass) {d_map[i] = member ? before : -1;}
                before += member;
            }, n_pool);
        if(n_pool > 0) {
            d_pool = (int *) gizmo_gpu_alloc_device((size_t) n_pool * sizeof(int), "gx_supply_pool");
            if(d_pool) {
                Kokkos::parallel_for("gx_supply_pool_fill", Kokkos::RangePolicy<>(0, num_total),
                    KOKKOS_LAMBDA(const int i) {const int s = d_map[i]; if(s >= 0) {d_pool[s] = i;}});
                Kokkos::fence("gx_supply_pool_fill");
            } else {ok = false;}
        }
    } catch(...) {
        try { Kokkos::fence("gx_supply_pool_recover"); }
        catch(...) {gizmo_fatal_fast_exit(7740, "gizmo_gpu_build_supply_pool: recovery fence failed after Kokkos exception");}
        ok = false;
    }
    if(ok && gizmo_gpu_check_last_error("gx_supply_pool", num_total)) {ok = false;}
    if(ok) {
        h_pool = (int *) malloc((size_t) (n_pool > 0 ? n_pool : 1) * sizeof(int));
        if(!h_pool) {ok = false;}
    }
    if(ok && !gizmo_gpu_copy_from_device_staged(j_to_pool_out, d_map, map_b)) {ok = false;}
    if(ok && n_pool > 0 && !gizmo_gpu_copy_from_device_staged(h_pool, d_pool, (size_t) n_pool * sizeof(int))) {ok = false;}
    if(d_pool) {gizmo_gpu_free_device_unfenced(d_pool);}
    gizmo_gpu_free_device_unfenced(d_map);
    if(!ok) {free(h_pool); return -1;}
    *pool_out = h_pool;
    return n_pool;
}


/* Per-TU init function: sets this TU's All_ptr to the shared UVM allocation */
