/* gpu_drift.cc
 *
 * Batched device drift. The bulk drift sites hand an index list to
 * drift_particles_batch, which compacts it to the particles that actually need
 * advancing and, when there are enough of them, runs the drift body on the device
 * over compact staged copies instead of walking P[] and CellP[] on the host.
 *
 * The body is the same one the host runs: drift_particle_impl in
 * core/drift_particle_functions.h. There is no second copy of the physics, and no
 * device-only approximation of any part of it.
 *
 * Routing is on the number of particles needing a drift, against the drift's own
 * offload count (GPU_OFFLOAD_DRIFT: a quarter of GPUElementOffloadMinCount unless
 * GPUDriftOffloadMinCount says otherwise). Below it the caller's work is done by the
 * ordinary host loop, so a step with few active particles pays nothing: no staging
 * buffers, no device memory, no copies.
 *
 * A drift that does not happen is a wrong position, not a missing improvement, so
 * every path that cannot reach the device -- no staging memory, no table mirror --
 * falls back to the host loop and still drifts every particle it was given.
 *
 * There are two device routes.  In-place runs the body over the canonical arrays
 * themselves and is used wherever those arrays are device-visible; the staged route
 * copies compact batches across and answers where they are not.  Both run the same
 * body on the same particles, and the choice is a property of the allocation model,
 * not a tuning knob.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../core/timestep_functions.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../system/gpu_particles_arena.h"
#include "drift_particle_functions.h"
#include "predict_functions.h"
#include "kick_functions.h"
#include "../mesh/mode_b_local_walker.h"

/* Device-visible copy of the drift and gravkick tables for this translation unit.
   Per-TU because a device symbol cannot be shared across TUs without relocatable
   device code; the allocate-and-fill policy is shared, in the arena. */
static double *drift_kick_table_dev_ = NULL;
static int    *g_drift_inplace_idx   = NULL;
static size_t  g_drift_inplace_cap   = 0;
static const size_t DRIFT_INPLACE_IDX_RETAIN_CAP = 1024ULL * 1024ULL; /* 4 MiB retention cap */
static const size_t DRIFT_DEV_IDX_RETAIN_CAP     = 2ULL * 1024ULL * 1024ULL; /* 8 MiB retention cap */
static int    *g_drift_in_idx_dev    = NULL;
static size_t  g_drift_in_idx_cap    = 0;
static int    *g_drift_need_idx_dev  = NULL;
static size_t  g_drift_need_idx_cap  = 0;

static void gpu_drift_trim_oversized_scratch_(void)
{
    if(gizmo_controlled_stop_local_reason() != NULL) {return;}
    try {
        if(g_drift_in_idx_dev && g_drift_in_idx_cap > DRIFT_DEV_IDX_RETAIN_CAP) {
            gizmo_gpu_free_device(g_drift_in_idx_dev);
            g_drift_in_idx_dev = NULL;
            g_drift_in_idx_cap = 0;
        }
        if(g_drift_need_idx_dev && g_drift_need_idx_cap > DRIFT_DEV_IDX_RETAIN_CAP) {
            gizmo_gpu_free_device(g_drift_need_idx_dev);
            g_drift_need_idx_dev = NULL;
            g_drift_need_idx_cap = 0;
        }
    } catch(const std::exception &) {
        gizmo_request_controlled_stop(7739, "gpu_drift_trim_oversized_scratch_: device free failed",
                                      __FILE__, __LINE__, __FUNCTION__);
    }
}

void gpu_drift_workspace_release(void)
{
    if(g_drift_inplace_idx || g_drift_in_idx_dev || g_drift_need_idx_dev) {
        Kokkos::fence();
    }
    if(g_drift_inplace_idx) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_drift_inplace_idx);
        g_drift_inplace_idx = NULL;
        g_drift_inplace_cap = 0;
    }
    if(g_drift_in_idx_dev) {
        gizmo_gpu_free_device(g_drift_in_idx_dev);
        g_drift_in_idx_dev = NULL;
        g_drift_in_idx_cap = 0;
    }
    if(g_drift_need_idx_dev) {
        gizmo_gpu_free_device(g_drift_need_idx_dev);
        g_drift_need_idx_dev = NULL;
        g_drift_need_idx_cap = 0;
    }
}

/* Batch size, the same cap the cooling loop uses. What it buys is a bounded staging
   footprint: the helper holds this many compact structs on the host and again on the
   device while a call runs. Device stack depth is not the binding reason here -- the
   drift's equation-of-state call reads a cached composition rather than running
   cooling's iterative solve, so this chain is the shallower of the two, and a cap that
   is safe for cooling is safe for it. */
static const int GPU_DRIFT_BATCH_SIZE = 32768;

/* Drift idx[0..n_idx) to time1 on the host, the way the callers did before this
   entry existed. Threaded because all four bulk sites already threaded their loops
   and routing through here must not quietly serialise them; the body acts on one
   particle with no pair coupling and no random draws, so the indices being distinct
   is the whole of the argument. */
static void drift_particles_host_impl_(const int *idx, int n_idx, integertime time1, bool filter_ti)
{
    struct DriftKickTableView tables = drift_kick_table_view(DriftTable, GravKickTable,
            DriftTable_logTimeBegin, DriftTable_logTimeMax, All.Timebase_interval, All.ComovingIntegrationOn);
    struct EosTableView eos_tables = eos_tables_view();
    const double dc0 = DomainCorner[0], dc1 = DomainCorner[1], dc2 = DomainCorner[2], dlen = DomainLen;
    const bool update_shadow = (host_walk_shadow_is_populated() != 0);
    int any_outside = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 256) reduction(|:any_outside) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_idx))
#endif
    for(int k = 0; k < n_idx; k++) {
        const int i = idx ? idx[k] : k;
        if(filter_ti && P[i].Ti_current == time1) {continue;}
        drift_particle_impl(i, time1, P, CellP, &tables, &eos_tables);
        if(update_shadow) {host_walk_shadow_update_particle(i);}
        if(position_outside_domain_extent(P[i].Pos[0], P[i].Pos[1], P[i].Pos[2], dc0, dc1, dc2, dlen)) {
            any_outside = 1;
        }
    }
    if(any_outside) {DomainExtentOutgrownLocal = 1;}
    gpu_particles_arena_invalidate();
}

static void drift_particles_host_(const int *idx, int n_idx, integertime time1)
{
    drift_particles_host_impl_(idx, n_idx, time1, /*filter_ti=*/false);
}

/* The status every exit below reports. A controlled stop is first-set-wins and is
   never cleared, so a request raised anywhere in this call -- a trapped or failed
   kernel consumed by gizmo_gpu_check_last_error, a staging buffer or table mirror
   that could not be served -- is still standing here, and so is one that was
   already pending when the call began. Both mean the same thing to a caller: the
   run is draining and nothing about this particle set may be published.
   Deliberately conservative in the one harmless direction -- an unrelated pending
   stop reports failure, which costs a fallback on a run that is already ending. */
static int drift_batch_status_(void)
{
    return (gizmo_controlled_stop_local_reason() != NULL) ? 1 : 0;
}

#if defined(RADTRANSFER) || defined(COSMIC_RAY_FLUID) || defined(GENERAL_RELATIVITY) || \
    defined(EOS_ELASTIC) || defined(MHD_NON_IDEAL_EVOLVED_FLUX)
#define GIZMO_DRIFT_USE_HBM_SLABS 1
#else
#define GIZMO_DRIFT_USE_HBM_SLABS 0
#endif

#if GIZMO_DRIFT_USE_HBM_SLABS
/* Chunked HBM slab streaming for heavy multi-field drift bodies under system-memory particle
 * storage (131k slots = ~380 MB transient HBM, allocated via gizmo_gpu_alloc_device and released
 * on return). Lightweight physics builds touch only a small fraction of P/CellP and stay in-place
 * over coherent C2C; multi-field physics (RT/CR/GR/elastic/non-ideal MHD) touch broad swaths of
 * CellP where coalesced 16-byte HBM streaming is ~1.7-2x faster. */
static const int DRIFT_HBM_SLAB_N = 131072;
static const int DRIFT_HBM_MIN_N  = 65536;

struct alignas(16) DriftHbmCopy16 { uint64_t a, b; };

template <typename T>
struct DriftHbmStreamCopyFunctor {
    T       *dst;
    const T *src;
    KOKKOS_INLINE_FUNCTION void operator()(const size_t i) const { dst[i] = src[i]; }
};

static inline void drift_stream_copy_hbm_(void *dst, const void *src, size_t nbytes)
{
    if(nbytes == 0) {return;}
    const uintptr_t align_mask =
        (reinterpret_cast<uintptr_t>(dst) |
         reinterpret_cast<uintptr_t>(src) |
         static_cast<uintptr_t>(nbytes));
    if((align_mask & 15u) == 0u) {
        Kokkos::parallel_for("drift_hbm_copy16",
            Kokkos::RangePolicy<size_t>(0, nbytes >> 4),
            DriftHbmStreamCopyFunctor<DriftHbmCopy16>{
                static_cast<DriftHbmCopy16 *>(dst),
                static_cast<const DriftHbmCopy16 *>(src)});
    } else if((align_mask & 7u) == 0u) {
        Kokkos::parallel_for("drift_hbm_copy8",
            Kokkos::RangePolicy<size_t>(0, nbytes >> 3),
            DriftHbmStreamCopyFunctor<uint64_t>{
                static_cast<uint64_t *>(dst),
                static_cast<const uint64_t *>(src)});
    } else {
        Kokkos::parallel_for("drift_hbm_copy1",
            Kokkos::RangePolicy<size_t>(0, nbytes),
            DriftHbmStreamCopyFunctor<unsigned char>{
                static_cast<unsigned char *>(dst),
                static_cast<const unsigned char *>(src)});
    }
}

static int drift_particles_hbm_slabs_(const int *needs_data, int n_need,
                                      integertime time1,
                                      const struct DriftKickTableView &tables,
                                      const struct EosTableView &eos_tables)
{
    if(gizmo_gpu_default_space_is_host() || n_need < DRIFT_HBM_MIN_N) {return 0;}
    int min_i = needs_data[0], max_i = needs_data[0];
    for(int k = 1; k < n_need; k++) {
        const int idx = needs_data[k];
        if(idx < min_i) {min_i = idx;}
        if(idx > max_i) {max_i = idx;}
    }
    const long long span = (long long) max_i - (long long) min_i + 1LL;
    if(span <= 0 || (long long) n_need * 2LL < span) {return 0;}

    const int has_gas_storage = (All.MaxPartGas > 0 && CellP != NULL) ? 1 : 0;
    const size_t bytes_per_slot = sizeof(struct particle_data) + (has_gas_storage ? sizeof(struct gas_cell_data) : 0);
    const size_t max_slab_by_mem = (384ULL * 1024ULL * 1024ULL) / (bytes_per_slot > 0 ? bytes_per_slot : 1);
    int max_slab_n = (max_slab_by_mem < (size_t)DRIFT_HBM_SLAB_N) ? (int)max_slab_by_mem : DRIFT_HBM_SLAB_N;
    if(max_slab_n < 4096) {max_slab_n = 4096;}
    const int slab_n = (span < (long long) max_slab_n) ? (int) span : max_slab_n;
    const int n_slabs = (int) ((span + (long long) slab_n - 1LL) / (long long) slab_n);
    const int contiguous_span = (span == (long long) n_need) ? 1 : 0;
    std::vector<int> slab_counts;
    std::vector<int> slab_offs;
    std::vector<int> local_idx;
    int max_sparse_k = 0;
    if(!contiguous_span) {
        try {
            slab_counts.assign((size_t) n_slabs, 0);
            slab_offs.assign((size_t) n_slabs + 1u, 0);
            for(int k = 0; k < n_need; k++) {slab_counts[(size_t) ((needs_data[k] - min_i) / slab_n)]++;}
            for(int s = 0; s < n_slabs; s++) {slab_offs[(size_t) s + 1u] = slab_offs[(size_t) s] + slab_counts[(size_t) s];}
            local_idx.resize((size_t) n_need);
            std::vector<int> cur = slab_offs;
            for(int k = 0; k < n_need; k++) {
                const int i = needs_data[k];
                const int s = (i - min_i) / slab_n;
                local_idx[(size_t) cur[(size_t) s]++] = i - (min_i + s * slab_n);
            }
        } catch(const std::bad_alloc &) {
            return 0;
        }
        for(int s = 0; s < n_slabs; s++) {
            const int lo = min_i + s * slab_n;
            const int cnt = ((max_i + 1) - lo < slab_n) ? ((max_i + 1) - lo) : slab_n;
            if(slab_counts[(size_t) s] < cnt && slab_counts[(size_t) s] > max_sparse_k) {
                max_sparse_k = slab_counts[(size_t) s];
            }
        }
    }
    const size_t need_dev_bytes = (size_t) slab_n * bytes_per_slot + (size_t) max_sparse_k * sizeof(int);
    if(!gizmo_device_has_room(need_dev_bytes, 0.5)) {return 0;}
    struct particle_data *slab_p = (struct particle_data *) gizmo_gpu_alloc_device(
        (size_t) slab_n * sizeof(struct particle_data), "drift_hbm_P");
    if(!slab_p) {return 0;}
    struct gas_cell_data *slab_c = NULL;
    if(has_gas_storage) {
        slab_c = (struct gas_cell_data *) gizmo_gpu_alloc_device(
            (size_t) slab_n * sizeof(struct gas_cell_data), "drift_hbm_CellP");
        if(!slab_c) {gizmo_gpu_free_device(slab_p); return 0;}
    }
    int *idx_dev = NULL;
    if(max_sparse_k > 0) {
        idx_dev = (int *) gizmo_gpu_alloc_device((size_t) max_sparse_k * sizeof(int), "drift_hbm_idx");
        if(!idx_dev) {
            if(slab_c) {gizmo_gpu_free_device(slab_c);}
            gizmo_gpu_free_device(slab_p);
            return 0;
        }
    }

    const double dc0 = DomainCorner[0], dc1 = DomainCorner[1], dc2 = DomainCorner[2], dlen = DomainLen;
    int any_outside = 0;
    for(int s = 0; s < n_slabs; s++) {
        const int lo = min_i + s * slab_n;
        const int cnt = ((max_i + 1) - lo < slab_n) ? ((max_i + 1) - lo) : slab_n;
        const int nk = contiguous_span ? cnt : slab_counts[(size_t) s];
        if(nk <= 0) {continue;}
        drift_stream_copy_hbm_(slab_p, P + lo, (size_t) cnt * sizeof(struct particle_data));

        int gas_cnt = 0;
        if(has_gas_storage && lo < All.MaxPartGas) {
            const int gas_cap = ((All.MaxPartGas - lo) < cnt) ? (All.MaxPartGas - lo) : cnt;
            struct particle_data *kp_scan = slab_p;
            int max_gas_j = -1;
            Kokkos::parallel_reduce("drift_hbm_max_gas", Kokkos::RangePolicy<int>(0, gas_cap),
                KOKKOS_LAMBDA(int j, int &lmax) {
                    if(kp_scan[j].Type == 0 && j > lmax) {lmax = j;}
                }, Kokkos::Max<int>(max_gas_j));
            if(max_gas_j >= 0) {
                gas_cnt = max_gas_j + 1;
                drift_stream_copy_hbm_(slab_c, CellP + lo, (size_t) gas_cnt * sizeof(struct gas_cell_data));
            }
        }

        struct particle_data *kp = slab_p;
        struct gas_cell_data *kc = (gas_cnt > 0) ? slab_c : NULL;
        const int base_lo = lo;
        int n_outside = 0;
        if(nk == cnt) {
            n_outside = gizmo_gpu_kernel_launch_count("drift_particles_hbm_slab", cnt,
                KOKKOS_LAMBDA(int j, int &out_cnt) {
                    drift_particle_impl(j, time1, kp, kc, &tables, &eos_tables, base_lo + j);
                    if(position_outside_domain_extent(kp[j].Pos[0], kp[j].Pos[1], kp[j].Pos[2], dc0, dc1, dc2, dlen)) {
                        out_cnt++;
                    }
                }, lo);
        } else {
            Kokkos::View<const int *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_v(
                local_idx.data() + slab_offs[(size_t) s], (size_t) nk);
            Kokkos::View<int *, Kokkos::DefaultExecutionSpace::memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>> d_v(
                idx_dev, (size_t) nk);
            Kokkos::deep_copy(d_v, h_v);
            const int *kidx = idx_dev;
            n_outside = gizmo_gpu_kernel_launch_count("drift_particles_hbm_idx_slab", nk,
                KOKKOS_LAMBDA(int k, int &out_cnt) {
                    const int j = kidx[k];
                    drift_particle_impl(j, time1, kp, kc, &tables, &eos_tables, base_lo + j);
                    if(position_outside_domain_extent(kp[j].Pos[0], kp[j].Pos[1], kp[j].Pos[2], dc0, dc1, dc2, dlen)) {
                        out_cnt++;
                    }
                }, slab_offs[(size_t) s]);
        }
        if(n_outside > 0) {any_outside = 1;}
        drift_stream_copy_hbm_(P + lo, slab_p, (size_t) cnt * sizeof(struct particle_data));
        if(gas_cnt > 0) {
            drift_stream_copy_hbm_(CellP + lo, slab_c, (size_t) gas_cnt * sizeof(struct gas_cell_data));
        }
    }
    Kokkos::fence("drift_particles_hbm_done");
    gizmo_gpu_check_last_error("drift_particles_hbm_copyback", n_need, 0);
    if(any_outside) {DomainExtentOutgrownLocal = 1;}
    if(idx_dev) {gizmo_gpu_free_device(idx_dev);}
    if(slab_c) {gizmo_gpu_free_device(slab_c);}
    gizmo_gpu_free_device(slab_p);
    /* Mirror the staged route's post-condition check: if any device kernel failed,
     * finish any particle whose Ti_current did not reach time1 on the host. */
    int n_undrifted = 0;
    for(int k = 0; k < n_need; k++) {
        if(P[needs_data[k]].Ti_current != time1) {n_undrifted++;}
    }
    if(n_undrifted > 0) {
        std::vector<int> undrifted;
        undrifted.reserve((size_t) n_undrifted);
        for(int k = 0; k < n_need; k++) {
            if(P[needs_data[k]].Ti_current != time1) {undrifted.push_back(needs_data[k]);}
        }
        drift_particles_host_(undrifted.data(), (int) undrifted.size(), time1);
    }
    host_walk_shadow_update_indices(needs_data, n_need);
    gpu_particles_arena_invalidate();
    return 1;
}
#endif

/* A null idx means the contiguous range [0, n_idx), which is what the full-drift
   site hands over: materialising an identity array there would be an extra
   allocation and an extra pass to say nothing. */
int drift_particles_batch(const int *idx, int n_idx, integertime time1,
                          int *out_drifted, int *out_n_drifted)
{
    if(out_n_drifted) {*out_n_drifted = 0;}
    if(n_idx <= 0) {return drift_batch_status_();}

    /* Fast GPU stable compaction + in-place drift path for device-resident particle storage:
     * eliminates host reads of P[i].Ti_current (which would cross Infinity Fabric / trigger
     * XNACK faults on discrete HIP) while preserving exact input order for out_drifted and
     * routing tiny survivor sets back to host OpenMP. */
    if(gizmo_particle_storage_is_device_resident()
       && Kokkos::SpaceAccessibility<Kokkos::DefaultExecutionSpace, GIZMO_KOKKOS_SHARED_SPACE>::accessible
       && gizmo_gpu_offload_takes(GPU_OFFLOAD_DRIFT, n_idx))
    {
        const size_t want = (size_t)n_idx;
        try {
            if(idx != NULL && (g_drift_in_idx_cap < want || !g_drift_in_idx_dev)) {
                int *nb = (int *) gizmo_gpu_alloc_device(want * sizeof(int), "drift_in_idx_dev");
                if(nb) {
                    if(g_drift_in_idx_dev) {gizmo_gpu_free_device(g_drift_in_idx_dev);}
                    g_drift_in_idx_dev = nb;
                    g_drift_in_idx_cap = want;
                }
            }
            if(g_drift_need_idx_cap < want || !g_drift_need_idx_dev) {
                int *nb = (int *) gizmo_gpu_alloc_device(want * sizeof(int), "drift_need_idx_dev");
                if(nb) {
                    if(g_drift_need_idx_dev) {gizmo_gpu_free_device(g_drift_need_idx_dev);}
                    g_drift_need_idx_dev = nb;
                    g_drift_need_idx_cap = want;
                }
            }
        } catch(const std::exception &) {
            gizmo_request_controlled_stop(7739, "drift_particles_batch: scratch growth free failed",
                                          __FILE__, __LINE__, __FUNCTION__);
            return drift_batch_status_();
        }
        const int in_ok = (idx == NULL) || (g_drift_in_idx_dev && g_drift_in_idx_cap >= want);
        if(in_ok && g_drift_need_idx_dev && g_drift_need_idx_cap >= want) {
            const Kokkos::DefaultExecutionSpace exec;
            using UmDevInt   = Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
            using UmHostCInt = Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
            int n_need = 0;
            int scan_ok = 0;
            struct particle_data *kp = P;
            try {
                if(idx != NULL) {
                    Kokkos::deep_copy(exec, UmDevInt(g_drift_in_idx_dev, want), UmHostCInt(idx, want));
                }
                const int *d_in = idx ? g_drift_in_idx_dev : NULL;
                int *d_need     = g_drift_need_idx_dev;
                Kokkos::parallel_scan("drift_compact_scan_gpu", Kokkos::RangePolicy<>(exec, 0, n_idx),
                    KOKKOS_LAMBDA(const int k, int &running_pos, const bool final_pass) {
                        const int i = d_in ? d_in[k] : k;
                        const int take = (kp[i].Ti_current != time1) ? 1 : 0;
                        if(final_pass && take) {
                            d_need[running_pos] = i;
                        }
                        running_pos += take;
                    }, n_need);
                exec.fence("drift_compact_scan");
                if(out_drifted && n_need > 0) {
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(out_drifted, (size_t)n_need),
                                      Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(g_drift_need_idx_dev, (size_t)n_need));
                    exec.fence("drift_compact_out");
                }
                scan_ok = 1;
            } catch(const std::exception &) {
                try {
                    exec.fence("drift_compact_err");
                } catch(const std::exception &) {
                    gizmo_fatal_hard_exit_reviewed(90001016,
                        "drift_particles_batch: compaction recovery fence failed; terminating without reusing/freeing in-flight scratch",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                gpu_drift_trim_oversized_scratch_();
                scan_ok = 0;
            }

            if(scan_ok) {
                if(out_n_drifted) {*out_n_drifted = n_need;}
                if(n_need <= 0) {
                    gpu_drift_trim_oversized_scratch_();
                    return drift_batch_status_();
                }

                auto fallback_host_drifted = [&]() -> int {
                    if(out_drifted) {
                        drift_particles_host_(out_drifted, n_need, time1);
                        return 1;
                    }
                    std::vector<int> host_need;
                    try {
                        host_need.resize((size_t)n_need);
                        Kokkos::deep_copy(exec,
                                          Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(host_need.data(), (size_t)n_need),
                                          Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(g_drift_need_idx_dev, (size_t)n_need));
                        exec.fence("drift_compact_fb");
                    } catch(const std::exception &) {
                        try {
                            exec.fence("drift_compact_fb_err");
                        } catch(const std::exception &) {
                            gizmo_fatal_hard_exit_reviewed(90001018,
                                "drift_particles_batch: host fallback copy recovery fence failed",
                                __FILE__, __LINE__, __FUNCTION__);
                        }
                        return 0;
                    }
                    drift_particles_host_(host_need.data(), n_need, time1);
                    return 1;
                };

                /* Tiny survivor set: run host OpenMP instead of launching a tiny GPU drift kernel. */
                if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_DRIFT, n_need)) {
                    if(fallback_host_drifted()) {
                        gpu_drift_trim_oversized_scratch_();
                        return drift_batch_status_();
                    }
                }

                struct EosTableView eos_tables = eos_tables_view();
                struct DriftKickTableView tables;
                if(drift_kick_table_mirror_refresh(&drift_kick_table_dev_, &tables) != 0) {
                    if(!fallback_host_drifted()) {
                        gizmo_request_controlled_stop(7739, "drift_particles_batch: host fallback allocation failed",
                                                      __FILE__, __LINE__, __FUNCTION__);
                    }
                    gpu_drift_trim_oversized_scratch_();
                    return drift_batch_status_();
                }

                struct gas_cell_data *kc = CellP;
                const int *kidx = g_drift_need_idx_dev;
                const double dc0 = DomainCorner[0], dc1 = DomainCorner[1], dc2 = DomainCorner[2], dlen = DomainLen;
                int n_outside_extent = 0;
                bool inplace_ok = false;
                bool inplace_launched = false;
                try {
                    GIZMO_GPU_ENSURE_ALL_FRESH();
                    inplace_launched = true;
                    n_outside_extent = gizmo_gpu_kernel_launch_count("drift_particles_inplace", n_need, KOKKOS_LAMBDA(int k, int &n_outside) {
                        const int i = kidx[k];
                        drift_particle_impl(i, time1, kp, kc, &tables, &eos_tables);
                        if(position_outside_domain_extent(kp[i].Pos[0], kp[i].Pos[1], kp[i].Pos[2], dc0, dc1, dc2, dlen)) {n_outside++;}
                    });
                    inplace_ok = true;
                } catch(const std::exception &) {
                    try {
                        exec.fence("drift_inplace_err");
                    } catch(const std::exception &) {
                        if(inplace_launched) {
                            gizmo_fatal_hard_exit_reviewed(90001017,
                                "drift_particles_batch: in-place drift recovery fence failed with writes in flight",
                                __FILE__, __LINE__, __FUNCTION__);
                        }
                    }
                    gizmo_request_controlled_stop(7739, "drift_particles_batch: in-place drift exception",
                                                  __FILE__, __LINE__, __FUNCTION__);
                }
                if(!inplace_ok) {
                    /* Already stopping via controlled stop 7739; skip scratch trim so a throwing
                     * device-free fence cannot bypass the caller's collective stop poll. */
                    gpu_particles_arena_invalidate();
                    return drift_batch_status_();
                }
                if(n_outside_extent > 0) {DomainExtentOutgrownLocal = 1;}
                host_walk_shadow_update_device_indices(kidx, n_need);
                gpu_drift_trim_oversized_scratch_();
                gpu_particles_arena_invalidate();
                return drift_batch_status_();
            }
        }
        gpu_drift_trim_oversized_scratch_();
    }

    /* Compact to the particles that are not already at time1. The drift body returns
       immediately for the rest, so staging them would be copying a whole struct each
       way to do nothing. At the full-drift site this pass is O(NumPart) at a site that
       is already O(NumPart) by definition; the other sites filter a list they hold. */
    /* The one allocation is made before the scan and caught: a caller may be inside a window with no
       collectives, where an allocation failure has to become a controlled stop taken by every rank
       rather than an exception that ends this one.  Each index writes its own slot -- the particle, or
       -1 when it is already current -- so nothing grows inside the parallel region, whatever team size
       OpenMP provides; a stable compaction then keeps the list in index order at any thread count. */
    /* When the resolved drift policy routes the full input set to host OpenMP and the
     * caller does not request the compacted drifted list, avoid allocating or serially
     * compacting needs_drift by filtering Ti_current inline inside the host OMP loop. */
    if(out_drifted == NULL && out_n_drifted == NULL && !gizmo_gpu_offload_takes(GPU_OFFLOAD_DRIFT, n_idx)) {
        drift_particles_host_impl_(idx, n_idx, time1, /*filter_ti=*/true);
        return drift_batch_status_();
    }

    std::vector<int> needs_drift;
    try {needs_drift.resize((size_t) n_idx);}
    catch(const std::bad_alloc &) {
        printf("drift_particles_batch: task %d could not reserve the work list for %d particles\n", ThisTask, n_idx);
        fflush(stdout);
        gizmo_request_controlled_stop(7739, "drift_particles_batch: could not allocate its work list",
                                      __FILE__, __LINE__, __FUNCTION__);
        return drift_batch_status_();
    }
    int *slot = needs_drift.data();
    /* Threaded above a handful of indices: the full-drift site hands over every particle, and reading
       Ti_current out of the particle array is a strided pass over the whole of it, which is a large part
       of what running the drift in bulk is meant to remove. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_idx))
#endif
    for(int k = 0; k < n_idx; k++)
    {
        const int i = idx ? idx[k] : k;
        slot[k] = (P[i].Ti_current != time1) ? i : -1;
    }
    int n_kept = 0;
    for(int k = 0; k < n_idx; k++) {if(slot[k] >= 0) {slot[n_kept++] = slot[k];}}
    needs_drift.resize((size_t) n_kept);
    const int n_need = (int) needs_drift.size();
    /* Hand back the compaction this routine already had to perform, so a caller
       with per-advanced-particle follow-up does not recompute it. memmove, not
       memcpy: the caller is allowed to point this at its own input array, and the
       compaction is a leftward move within it. */
    if(out_n_drifted) {*out_n_drifted = n_need;}
    if(out_drifted && n_need > 0) {
        memmove(out_drifted, needs_drift.data(), (size_t) n_need * sizeof(int));
    }
    if(n_need <= 0) {return drift_batch_status_();}

    /* Tiny-N and everything below the resolved drift offload threshold run directly on host OpenMP.
       (On non-in-place particle storage where neither GPUDriftOffloadMinCount nor
       GPUElementOffloadMinCount is set, gpu_offload_resolve defaults GPU_OFFLOAD_DRIFT to INT_MAX
       so host-placed storage stays on OpenMP while honoring any explicit user threshold or 0.) */
    if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_DRIFT, n_need)) {
        drift_particles_host_(needs_drift.data(), n_need, time1);
        return drift_batch_status_();
    }

    try {
    GIZMO_GPU_ENSURE_ALL_FRESH();

    /* Built on the host, captured by value: the owners are host globals and a
       kernel that reached for one would read host memory silently. */
    struct EosTableView eos_tables = eos_tables_view();

    struct DriftKickTableView tables;
    if(drift_kick_table_mirror_refresh(&drift_kick_table_dev_, &tables) != 0) {
        drift_particles_host_(needs_drift.data(), n_need, time1);
        return drift_batch_status_();
    }

    /* Drift the canonical arrays where they already live.  Same body, same particles,
       same physics as the staged route below -- the difference is that nothing is
       copied: the index list crosses at 4 bytes per particle instead of a full
       particle_data + gas_cell_data round trip each way.  Measured on Frontier, the
       staged round trip is dominated by the host-side gather and scatter of whole
       structs, which this removes outright rather than making cheaper.

       Legal only under the allocation model that makes the canonical arrays
       device-visible: allocate.cc serves P and CellP from gpu_particles_uvm_alloc,
       which allocates in GIZMO_KOKKOS_SHARED_SPACE, and the arena holds an alias of
       them rather than a copy.  The test is on that model rather than on a pointer,
       because a pointer carries no record of the space it came from.  Where the model
       does not hold this block is not entered and the staged route answers, out of
       buffers it owns. */
    if(Kokkos::SpaceAccessibility<Kokkos::DefaultExecutionSpace,
                                  GIZMO_KOKKOS_SHARED_SPACE>::accessible)
    {
#if GIZMO_DRIFT_USE_HBM_SLABS
        if(gizmo_particle_storage_is_host_resident() &&
           drift_particles_hbm_slabs_(needs_drift.data(), n_need, time1, tables, eos_tables)) {
            return drift_batch_status_();
        }
#endif
        int *idx_dev = NULL;
        int idx_owned = 0;
        const size_t want_idx = (size_t)n_need;
        if(want_idx <= DRIFT_INPLACE_IDX_RETAIN_CAP) {
            if(g_drift_inplace_cap < want_idx || !g_drift_inplace_idx) {
                size_t new_cap = (g_drift_inplace_cap > 0) ? g_drift_inplace_cap : 4096ULL;
                while(new_cap < want_idx && new_cap < DRIFT_INPLACE_IDX_RETAIN_CAP) {new_cap *= 2ULL;}
                if(new_cap > DRIFT_INPLACE_IDX_RETAIN_CAP) {new_cap = DRIFT_INPLACE_IDX_RETAIN_CAP;}
                int *nb = (int *) gizmo_gpu_alloc_shared(new_cap * sizeof(int), "drift_inplace_idx");
                if(!nb && new_cap > want_idx) {
                    new_cap = want_idx;
                    nb = (int *) gizmo_gpu_alloc_shared(new_cap * sizeof(int), "drift_inplace_idx");
                }
                if(nb) {
                    if(g_drift_inplace_idx) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_drift_inplace_idx);}
                    g_drift_inplace_idx = nb;
                    g_drift_inplace_cap = new_cap;
                }
            }
            if(g_drift_inplace_cap >= want_idx && g_drift_inplace_idx) {idx_dev = g_drift_inplace_idx;}
        } else {
            idx_dev = (int *) gizmo_gpu_alloc_shared(want_idx * sizeof(int), "drift_inplace_idx");
            if(idx_dev) {idx_owned = 1;}
        }
        if(!idx_dev) {   /* no shared memory for the index list: the particles still
                            have to be drifted, so the host loop takes them. */
            drift_particles_host_(needs_drift.data(), n_need, time1);
            return drift_batch_status_();
        }
        memcpy(idx_dev, needs_drift.data(), want_idx * sizeof(int));
        /* Captured by value: a lambda reaching for the P/CellP globals would read
           host memory silently on device. */
        struct particle_data *kp = P;
        struct gas_cell_data *kc = CellP;
        const int *kidx = idx_dev;
        const double dc0 = DomainCorner[0], dc1 = DomainCorner[1], dc2 = DomainCorner[2], dlen = DomainLen;
        /* Counts the particles this drift moved outside the domain extent, the same test the host
           drift makes; returned by the reduction, so no device flag has to be read back. */
        const int n_outside_extent = gizmo_gpu_kernel_launch_count("drift_particles_inplace", n_need, KOKKOS_LAMBDA(int k, int &n_outside) {
            drift_particle_impl(kidx[k], time1, kp, kc, &tables, &eos_tables);
            const int i = kidx[k];
            if(position_outside_domain_extent(kp[i].Pos[0], kp[i].Pos[1], kp[i].Pos[2], dc0, dc1, dc2, dlen)) {n_outside++;}
        });
        if(n_outside_extent > 0) {DomainExtentOutgrownLocal = 1;}
        host_walk_shadow_update_device_indices(kidx, n_need);
        if(idx_owned) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(idx_dev);}
        gpu_particles_arena_invalidate();   /* P/CellP mutated in place; arena stale */
        return drift_batch_status_();
    }

    const int batch_cap = (n_need < GPU_DRIFT_BATCH_SIZE) ? n_need : GPU_DRIFT_BATCH_SIZE;
    struct ParticleStagingBatch batch = {};
    if(!particle_staging_acquire(&batch, batch_cap)) {
        drift_particles_host_(needs_drift.data(), n_need, time1);
        return drift_batch_status_();
    }

    for(int batch_start = 0; batch_start < n_need; batch_start += GPU_DRIFT_BATCH_SIZE)
    {
        int batch_n = n_need - batch_start;
        if(batch_n > GPU_DRIFT_BATCH_SIZE) {batch_n = GPU_DRIFT_BATCH_SIZE;}

        if(!particle_staging_gather(&batch, needs_drift.data() + batch_start, batch_n, P, CellP)) {
            /* The gather staged nothing. These particles still have to be drifted:
               leaving them behind is a wrong position, and the sites that early-return
               on Ti_current would then never revisit them. */
            drift_particles_host_(needs_drift.data() + batch_start, n_need - batch_start, time1);
            break;
        }

        /* Slot j holds a particle, and holds a cell exactly while j < gas_count --
           the same condition the drift body's own Type==0 guard already expresses,
           so the kernel needs no extra gating for the non-gas slots. */
        struct particle_data *kp = batch.dev_P;
        struct gas_cell_data *kc = batch.dev_Cell;
        const double dc0 = DomainCorner[0], dc1 = DomainCorner[1], dc2 = DomainCorner[2], dlen = DomainLen;
        const int n_outside_extent = gizmo_gpu_kernel_launch_count("drift_particles", batch.count, KOKKOS_LAMBDA(int j, int &n_outside) {
            drift_particle_impl(j, time1, kp, kc, &tables, &eos_tables);
            if(position_outside_domain_extent(kp[j].Pos[0], kp[j].Pos[1], kp[j].Pos[2], dc0, dc1, dc2, dlen)) {n_outside++;}
        }, batch_start);
        if(n_outside_extent > 0) {DomainExtentOutgrownLocal = 1;}

        /* Synchronous by construction: the results are home before this returns, so
           the lazy-drift sites that early-return on Ti_current can never observe a
           particle whose Ti_current has advanced while its fields have not. On a
           scatter failure, fall back to host drift for this and remaining batches
           and do not reuse the slot for further staged batches. */
        if(!particle_staging_scatter(&batch, P, CellP)) {
            drift_particles_host_(needs_drift.data() + batch_start, n_need - batch_start, time1);
            break;
        }

        /* Assert the work product, not a return code: the launch wrapper reports a
           device failure by requesting a controlled stop, which drains at the next
           phase boundary, and returns nothing to its caller; a failed kernel would
           otherwise have its pre-drift staging scattered straight back. Ti_current is what says whether the body ran on a particle, and any
           that is still short of time1 is drifted here on the host. Without this the
           full-drift site would go on to certify the neighbour pool as current over
           positions that were never advanced, and the sweep that would have caught it
           is the one that certification suppresses. Costs one integer compare per
           staged slot on the path where nothing went wrong. */
        int n_undrifted = 0;
        for(int j = 0; j < batch.count; j++) {
            if(P[batch.index[j]].Ti_current != time1) {n_undrifted++;}
        }
        if(n_undrifted > 0) {
            std::vector<int> undrifted;
            undrifted.reserve((size_t) n_undrifted);
            for(int j = 0; j < batch.count; j++) {
                if(P[batch.index[j]].Ti_current != time1) {undrifted.push_back(batch.index[j]);}
            }
            drift_particles_host_(undrifted.data(), (int) undrifted.size(), time1);
        }
    }

    host_walk_shadow_update_indices(needs_drift.data(), n_need);
    gpu_particles_arena_invalidate();   /* host P/CellP scattered; arena stale */
    particle_staging_release(&batch);
    return drift_batch_status_();
    } catch(const std::exception &) {
        try {
            Kokkos::fence("drift_batch_err");
        } catch(const std::exception &) {
            gizmo_fatal_hard_exit_reviewed(90001019,
                "drift_particles_batch: GPU dispatch recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(7739, "drift_particles_batch: GPU dispatch exception",
                                      __FILE__, __LINE__, __FUNCTION__);
        gpu_particles_arena_invalidate();
        return drift_batch_status_();
    }
}

/* ======================================================================================== */
/* ===== DEVICE KICKS (FIRST/SECOND HALF-STEP AND PM LONG-RANGE) ========================== */
/* ======================================================================================== */

static int *g_kick_active_dev = NULL;
static int  g_kick_active_cap = 0;

void gpu_kicks_release(void)
{
    if(g_kick_active_dev) {
        gizmo_gpu_free_device(g_kick_active_dev);
        g_kick_active_dev = NULL;
    }
    g_kick_active_cap = 0;
}

static int gpu_kicks_stage_indices_(const Kokkos::DefaultExecutionSpace &exec,
                                    const int *active_list, int n_active)
{
    if(n_active <= 0 || !active_list) {return 0;}
    if(n_active > g_kick_active_cap) {
        gpu_kicks_release();
        g_kick_active_dev = (int *) gizmo_gpu_alloc_device((size_t)n_active * sizeof(int), "gpu_kick_active");
        if(!g_kick_active_dev) {return 0;}
        g_kick_active_cap = n_active;
    }
    Kokkos::View<const int *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> h_v(active_list, (size_t)n_active);
    Kokkos::View<int *, Kokkos::DefaultExecutionSpace::memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>> d_v(g_kick_active_dev, (size_t)n_active);
    Kokkos::deep_copy(exec, d_v, h_v);
    return 1;
}

struct KickTimeBinActiveCopy {
    int active[TIMEBINS];
};

int gpu_kicks_run(const int *active_list, int n_active, int mode)
{
#if defined(CBE_INTEGRATOR_ON_GAS_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    /* Gas-mesh/packet CBE kicks invoke host-side moment bridges and run on host OpenMP. */
    (void)active_list; (void)n_active; (void)mode;
    return 0;
#else
    /* On coherent host-resident storage, host OpenMP over local DRAM outperforms both
     * strided C2C in-place kicks and full-struct HBM slab copies. */
    if(gizmo_particle_storage_is_host_resident()) {return 0;}
    if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_DRIFT, n_active)) {return 0;}
    if(gizmo_gpu_default_space_is_host()) {return 0;}
    if(!gizmo_particle_storage_device_reads_in_place()) {return 0;}
    if(!Kokkos::SpaceAccessibility<Kokkos::DefaultExecutionSpace, GIZMO_KOKKOS_SHARED_SPACE>::accessible) {return 0;}

    GIZMO_GPU_ENSURE_ALL_FRESH();

    struct EosTableView eos_tables = eos_tables_view();
    struct DriftKickTableView tables;
    if(drift_kick_table_mirror_refresh(&drift_kick_table_dev_, &tables) != 0) {return 0;}

    KickTimeBinActiveCopy ktb = {};
    for(int b = 0; b < TIMEBINS; b++) {ktb.active[b] = TimeBinActive[b];}

    const Kokkos::DefaultExecutionSpace exec;
    const int *kidx = NULL;
    if(active_list != NULL) {
        if(!gpu_kicks_stage_indices_(exec, active_list, n_active)) {return 0;}
        kidx = g_kick_active_dev;
    }

    struct particle_data *kp = P;
    struct gas_cell_data *kc = CellP;
    const int kmode = mode;
    const bool kregular_closing = (mode != 0);
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) || defined(GENERAL_RELATIVITY) || defined(DM_FUZZY) || BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE || defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
    int shadow_n = 0;
    HostWalkShadowParticle *shadow_d = nullptr;
    if constexpr (Kokkos::SpaceAccessibility<Kokkos::DefaultExecutionSpace, GIZMO_KOKKOS_PINNED_HOST_SPACE>::accessible) {
        shadow_d = host_walk_shadow_writable_ptr(&shadow_n);
    }
#endif

    Kokkos::parallel_for(
        (kmode == 0) ? "gpu_kick_first_half" : "gpu_kick_second_half",
        Kokkos::RangePolicy<>(exec, 0, n_active),
        KOKKOS_LAMBDA(int k) {
            const int i = kidx ? kidx[k] : k;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            if(!(ktb.active[kp[i].TimeBin] || kp[i].Type == 0)) {return;}
#endif
            if(kp[i].Mass <= 0) {return;}
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) || defined(GENERAL_RELATIVITY) || defined(DM_FUZZY) || BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
            const double old_mass = kp[i].Mass;
#if defined(DM_FUZZY) || BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
            const bool track_pos = ktb.active[kp[i].TimeBin] != 0;
            const double old_p0 = track_pos ? kp[i].Pos[0] : 0.0;
            const double old_p1 = track_pos ? kp[i].Pos[1] : 0.0;
            const double old_p2 = track_pos ? kp[i].Pos[2] : 0.0;
#endif
#endif
            const integertime ti_step = kp[i].integertime_step();
            const integertime tstart = (kmode == 0) ? kp[i].Ti_begstep : (kp[i].Ti_begstep + ti_step / 2);
            const integertime tend   = (kmode == 0) ? (kp[i].Ti_begstep + ti_step / 2) : (kp[i].Ti_begstep + ti_step);
            do_the_kick_impl(i, tstart, tend, kp[i].Ti_current, kmode, kp, kc, ktb.active, &tables, &eos_tables, kregular_closing);
            if(kmode != 0) {
                set_predicted_quantities_for_extra_physics_impl(i, kp, kc, &eos_tables);
            }
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
            if(shadow_d && i < shadow_n) {
                for(int k = 0; k < 3; ++k) {shadow_d[i].Vel[k] = kp[i].Vel[k];}
            }
#endif
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) || defined(GENERAL_RELATIVITY) || defined(DM_FUZZY) || BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
            if(shadow_d && i < shadow_n) {
                const bool mass_changed = (kp[i].Mass != old_mass);
#if defined(DM_FUZZY) || BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE
                const bool pos_changed = track_pos && (kp[i].Pos[0] != old_p0 || kp[i].Pos[1] != old_p1 || kp[i].Pos[2] != old_p2);
#else
                const bool pos_changed = false;
#endif
                if(mass_changed || pos_changed) {
                    shadow_d[i].Mass = kp[i].Mass;
                    if(pos_changed) {
                        shadow_d[i].Pos[0] = kp[i].Pos[0];
                        shadow_d[i].Pos[1] = kp[i].Pos[1];
                        shadow_d[i].Pos[2] = kp[i].Pos[2];
                    }
                    if(kp[i].Mass != kp[i].GravitatingMass()) {shadow_d[i].Flags |= HOST_WALK_SHADOW_FLAG_GRAV_FALLBACK;}
                }
            }
#endif
        });
    exec.fence("gpu_kicks_done");
    gizmo_gpu_check_last_error((kmode == 0) ? "gpu_kick_first_half" : "gpu_kick_second_half", n_active, 0);
    return 1;
#endif
}

#ifdef PMGRID
int gpu_pm_kick_run(int n_part, double dt_gravkick, int mode)
{
#if defined(CBE_INTEGRATOR_ON_GAS_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH) || defined(STELLAR_DILATION_LOCAL_FRAME)
    (void)n_part; (void)dt_gravkick; (void)mode;
    return 0;
#else
    if(gizmo_particle_storage_is_host_resident()) {return 0;}
    if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_DRIFT, n_part)) {return 0;}
    if(gizmo_gpu_default_space_is_host()) {return 0;}
    if(!gizmo_particle_storage_device_reads_in_place()) {return 0;}
    if(!Kokkos::SpaceAccessibility<Kokkos::DefaultExecutionSpace, GIZMO_KOKKOS_SHARED_SPACE>::accessible) {return 0;}

    struct particle_data *kp = P;
    struct gas_cell_data *kc = CellP;
    KickTimeBinActiveCopy ktb = {};
    for(int b = 0; b < TIMEBINS; b++) {ktb.active[b] = TimeBinActive[b];}
    (void)kc; (void)ktb;
    const double kdt = dt_gravkick;
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
    int shadow_n = 0;
    HostWalkShadowParticle *shadow_d = host_walk_shadow_writable_ptr(&shadow_n);
#endif
    const int kmode = mode;
    (void)kmode;
    Kokkos::parallel_for(
        "gpu_pm_kick",
        Kokkos::RangePolicy<int>(0, n_part),
        KOKKOS_LAMBDA(int i) {
            if(kp[i].Mass > 0) {
                const Vec3<double> dvel = kp[i].GravPM * kdt;
                kp[i].Vel += dvel;
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
                if(shadow_d && i < shadow_n) {
                    for(int k = 0; k < 3; ++k) {shadow_d[i].Vel[k] = kp[i].Vel[k];}
                }
#endif
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) && (HYDRO_FIX_MESH_MOTION >= 5)
                if((kp[i].Type == 0) && ((kmode == 0) || !ktb.active[kp[i].TimeBin])) {kc[i].ParticleVel += dvel;}
#endif
                kp[i].dp += dvel * kp[i].Mass;
            }
        });
    Kokkos::fence("gpu_pm_kick_done");
    gizmo_gpu_check_last_error("gpu_pm_kick", n_part, 0);
    return 1;
#endif
}
#else
int gpu_pm_kick_run(int n_part, double dt_gravkick, int mode)
{
    (void)n_part; (void)dt_gravkick; (void)mode;
    return 0;
}
#endif

/* =========================================================================
 * gizmo_gpu_sfr_filter_active — GPU fast-filter for star_formation_parent_routine().
 *
 * When P[]/CellP[] live in device HBM, evaluates the exact early-exit density
 * thresholds of evaluate_sf_particle() on the GPU, clears CellP[idx].Sfr = 0
 * for every active gas cell with Mass > 0, and stably compacts ONLY the tiny
 * subset of cells that can pass the threshold (or require DelayTimeCoolingSNe
 * decay under GALSF_FB_TURNOFF_COOLING) into *candidates_out (caller frees
 * with free()). Preserves 100% bitwise parity across all GALSF_* configs while
 * eliminating ~99% of host Infinity Fabric reads.
 *
 * Excluded under GALSF_SUBGRID_WINDS because non-comoving runs call
 * assign_wind_kick_from_sf_routine() even when flag == 1.
 * ========================================================================= */
int gizmo_gpu_sfr_filter_active(const int *active_list, int n_active, int **candidates_out, int *n_candidates_out)
{
    if(candidates_out) {*candidates_out = NULL;}
    if(n_candidates_out) {*n_candidates_out = 0;}
#if defined(GALSF) && !defined(GALSF_SUBGRID_WINDS)
    if(!active_list || n_active <= 0 || !candidates_out || !n_candidates_out || !P || !CellP) {return 0;}
    if(!gizmo_particle_storage_is_device_resident()) {return 0;}
    if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_active)) {return 0;}

    int *d_in = (int *) gizmo_gpu_alloc_device((size_t) n_active * sizeof(int), "sfr_filt_in");
    int *d_out = d_in ? (int *) gizmo_gpu_alloc_device((size_t) n_active * sizeof(int), "sfr_filt_out") : NULL;
    unsigned char *d_flags = d_out ? (unsigned char *) gizmo_gpu_alloc_device((size_t) n_active * sizeof(unsigned char), "sfr_filt_flags") : NULL;
    int *d_count = d_flags ? (int *) gizmo_gpu_alloc_device(sizeof(int), "sfr_filt_cnt") : NULL;
    if(!d_count) {
        if(d_flags) {gizmo_gpu_free_device(d_flags);}
        if(d_out)   {gizmo_gpu_free_device(d_out);}
        if(d_in)    {gizmo_gpu_free_device(d_in);}
        return 0;
    }

    const Kokkos::DefaultExecutionSpace exec;
    const struct particle_data *kp = P;
    struct gas_cell_data *kc = CellP;
    const double k_cf_a3inv = All.cf_a3inv;
    const double k_phys_dens_thresh = All.PhysDensThresh;
    const int k_comoving = All.ComovingIntegrationOn;
    const double k_over_dens_thresh = All.OverDensThresh;
    int *h_cands = NULL;
    int h_count = 0;
    bool ok = false;
    try {
        Kokkos::deep_copy(exec,
                          Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_in, (size_t) n_active),
                          Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(active_list, (size_t) n_active));
        Kokkos::parallel_for("gpu_sfr_filter_eval", Kokkos::RangePolicy<>(exec, 0, n_active),
                             KOKKOS_LAMBDA(const int k) {
            const int idx = d_in[k];
            unsigned char keep = 0;
            if((kp[idx].Type == 0) && (kp[idx].Mass > 0)) {
                if(kc[idx].Sfr != 0) {kc[idx].Sfr = 0;}
                int flag = 1;
                if(kc[idx].Density * k_cf_a3inv >= k_phys_dens_thresh) {flag = 0;}
                if(k_comoving && (kc[idx].Density < k_over_dens_thresh)) {flag = 1;}
                if(flag == 0) {keep = 1;}
#ifdef GALSF_FB_TURNOFF_COOLING
                if(kc[idx].DelayTimeCoolingSNe > 0) {keep = 1;}
#endif
#ifdef GALSF_RESOLVEDISM_SF_CRITERION
                if((kc[idx].SingleStarSFCooldown > 0) || kc[idx].SingleStarSpawnBlock) {keep = 1;} /* the cool-down clock and spawn block advance at every density */
#endif
            }
            d_flags[k] = keep;
        });
        Kokkos::parallel_scan("gpu_sfr_filter_compact", Kokkos::RangePolicy<>(exec, 0, n_active),
                              KOKKOS_LAMBDA(const int k, int &before, const bool final_pass) {
            const int f = (int) d_flags[k];
            if(final_pass) {
                if(f) {d_out[before] = d_in[k];}
                if(k == n_active - 1) {d_count[0] = before + f;}
            }
            before += f;
        });
        Kokkos::deep_copy(exec,
                          Kokkos::View<int, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(&h_count),
                          Kokkos::View<const int, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_count));
        exec.fence("gpu_sfr_filter_count");
        if(h_count >= 0 && h_count <= n_active) {
            if(h_count > 0) {
                h_cands = (int *) malloc((size_t) h_count * sizeof(int));
                if(h_cands) {
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_cands, (size_t) h_count),
                                      Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_out, (size_t) h_count));
                    exec.fence("gpu_sfr_filter_d2h");
                    if(!gizmo_gpu_check_last_error("gpu_sfr_filter", n_active, 0)) {
                        ok = true;
                    }
                }
            } else if(!gizmo_gpu_check_last_error("gpu_sfr_filter", n_active, 0)) {
                ok = true;
            }
        }
    } catch(const std::exception &) {
        try { exec.fence("gpu_sfr_filter_err"); }
        catch(const std::exception &) {}
        ok = false;
    }

    gizmo_gpu_free_device(d_count);
    gizmo_gpu_free_device(d_flags);
    gizmo_gpu_free_device(d_out);
    gizmo_gpu_free_device(d_in);

    if(!ok) {
        free(h_cands);
        return 0;
    }
    *candidates_out = h_cands;
    *n_candidates_out = h_count;
    return 1;
#else
    (void)active_list; (void)n_active;
    return 0;
#endif
}

/* =========================================================================
 * gizmo_gpu_filter_active_sinks — GPU active-sink filter for sink_start().
 *
 * When P[] lives in device HBM, evaluates the exact sink_isactive() predicate
 * on GPU and stably compacts the small subset of active sinks in exact
 * ActiveParticleList order, avoiding host-fabric sweeps over millions of P[].
 * ========================================================================= */
int gizmo_gpu_filter_active_sinks(const int *active_list, int n_active, int **sinks_out, int *n_sinks_out)
{
    if(sinks_out) {*sinks_out = NULL;}
    if(n_sinks_out) {*n_sinks_out = 0;}
#ifdef SINK_PARTICLES
    if(!active_list || n_active <= 0 || !sinks_out || !n_sinks_out || !P) {return 0;}
    if(!gizmo_particle_storage_is_device_resident()) {return 0;}
    if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_active)) {return 0;}

    int *d_in = (int *) gizmo_gpu_alloc_device((size_t) n_active * sizeof(int), "sink_filt_in");
    int *d_out = d_in ? (int *) gizmo_gpu_alloc_device((size_t) n_active * sizeof(int), "sink_filt_out") : NULL;
    unsigned char *d_flags = d_out ? (unsigned char *) gizmo_gpu_alloc_device((size_t) n_active * sizeof(unsigned char), "sink_filt_flags") : NULL;
    int *d_count = d_flags ? (int *) gizmo_gpu_alloc_device(sizeof(int), "sink_filt_cnt") : NULL;
    if(!d_count) {
        if(d_flags) {gizmo_gpu_free_device(d_flags);}
        if(d_out)   {gizmo_gpu_free_device(d_out);}
        if(d_in)    {gizmo_gpu_free_device(d_in);}
        return 0;
    }

    const Kokkos::DefaultExecutionSpace exec;
    const struct particle_data *kp = P;
    int *h_sinks = NULL;
    int h_count = 0;
    bool ok = false;
    try {
        Kokkos::deep_copy(exec,
                          Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_in, (size_t) n_active),
                          Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(active_list, (size_t) n_active));
        Kokkos::parallel_for("gpu_sink_filter_eval", Kokkos::RangePolicy<>(exec, 0, n_active),
                             KOKKOS_LAMBDA(const int k) {
            const int i = d_in[k];
            unsigned char keep = 0;
            if(kp[i].Type == 5 && kp[i].KernelRadius > 0 && kp[i].Mass > 0
#ifdef SINK_INTERACT_ON_GAS_TIMESTEP
               && kp[i].do_gas_search_this_timestep
#endif
              ) {
                keep = 1;
            }
            d_flags[k] = keep;
        });
        Kokkos::parallel_scan("gpu_sink_filter_compact", Kokkos::RangePolicy<>(exec, 0, n_active),
                              KOKKOS_LAMBDA(const int k, int &before, const bool final_pass) {
            const int f = (int) d_flags[k];
            if(final_pass) {
                if(f) {d_out[before] = d_in[k];}
                if(k == n_active - 1) {d_count[0] = before + f;}
            }
            before += f;
        });
        Kokkos::deep_copy(exec,
                          Kokkos::View<int, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(&h_count),
                          Kokkos::View<const int, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_count));
        exec.fence("gpu_sink_filter_count");
        if(h_count >= 0 && h_count <= n_active) {
            if(h_count > 0) {
                h_sinks = (int *) malloc((size_t) h_count * sizeof(int));
                if(h_sinks) {
                    Kokkos::deep_copy(exec,
                                      Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_sinks, (size_t) h_count),
                                      Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_out, (size_t) h_count));
                    exec.fence("gpu_sink_filter_d2h");
                    if(!gizmo_gpu_check_last_error("gpu_sink_filter", n_active, 0)) {
                        ok = true;
                    }
                }
            } else if(!gizmo_gpu_check_last_error("gpu_sink_filter", n_active, 0)) {
                ok = true;
            }
        }
    } catch(const std::exception &) {
        try { exec.fence("gpu_sink_filter_err"); }
        catch(const std::exception &) {}
        ok = false;
    }

    gizmo_gpu_free_device(d_count);
    gizmo_gpu_free_device(d_flags);
    gizmo_gpu_free_device(d_out);
    gizmo_gpu_free_device(d_in);

    if(!ok) {
        free(h_sinks);
        return 0;
    }
    *sinks_out = h_sinks;
    *n_sinks_out = h_count;
    return 1;
#else
    (void)active_list; (void)n_active;
    return 0;
#endif
}

#if defined(SINK_PARTICLES) && defined(SINK_WIND_SPAWN)
int gizmo_gpu_filter_spawn_candidates(const int *active_list, int n_active, int **cands_out, int *n_cands_out)
{
    if(cands_out) {*cands_out = NULL;} if(n_cands_out) {*n_cands_out = 0;}
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4)
    (void)active_list; (void)n_active; return 0;
#else
    if(!active_list || n_active <= 0 || !cands_out || !n_cands_out || !P || !gizmo_particle_storage_is_device_resident() ||
       !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long)n_active)) {return 0;}
    int *d_in = (int *)gizmo_gpu_alloc_device((size_t)n_active*sizeof(int), "spawn_filt_in");
    int *d_out = d_in ? (int *)gizmo_gpu_alloc_device((size_t)n_active*sizeof(int), "spawn_filt_out") : NULL;
    unsigned char *d_flags = d_out ? (unsigned char *)gizmo_gpu_alloc_device((size_t)n_active, "spawn_filt_flags") : NULL;
    int *d_count = d_flags ? (int *)gizmo_gpu_alloc_device(sizeof(int), "spawn_filt_count") : NULL;
    if(!d_count) {gizmo_gpu_free_device(d_flags); gizmo_gpu_free_device(d_out); gizmo_gpu_free_device(d_in); return 0;}
    const Kokkos::DefaultExecutionSpace exec; const struct particle_data *kp = P; int *h_out = NULL, h_count = 0; bool ok = false;
    try {
        Kokkos::deep_copy(exec, Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_in, n_active),
                          Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(active_list, n_active));
        Kokkos::parallel_for("gpu_spawn_filter_eval", Kokkos::RangePolicy<>(exec, 0, n_active), KOKKOS_LAMBDA(const int k) {
            const int i = d_in[k];
            unsigned char keep = (kp[i].Type == 5) ? 1 : 0;
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
            if(kp[i].Type == 4) {keep = 1;}
#endif
            d_flags[k] = keep;
        });
        Kokkos::parallel_scan("gpu_spawn_filter_compact", Kokkos::RangePolicy<>(exec, 0, n_active), KOKKOS_LAMBDA(const int k, int &before, const bool final_pass) {
            const int f = (int)d_flags[k]; if(final_pass) {if(f) d_out[before] = d_in[k]; if(k == n_active-1) d_count[0] = before + f;} before += f;
        });
        Kokkos::deep_copy(exec, Kokkos::View<int, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(&h_count),
                          Kokkos::View<const int, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_count));
        exec.fence("gpu_spawn_filter_count");
        if(h_count >= 0 && h_count <= n_active) {
            if(h_count > 0) {h_out = (int *)malloc((size_t)h_count*sizeof(int)); if(h_out) Kokkos::deep_copy(exec, Kokkos::View<int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(h_out, h_count), Kokkos::View<const int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_out, h_count));}
            exec.fence("gpu_spawn_filter_d2h"); ok = (h_count == 0 || h_out) && !gizmo_gpu_check_last_error("gpu_spawn_filter", n_active, 0);
        }
    } catch(...) {ok = false;}
    gizmo_gpu_free_device(d_count); gizmo_gpu_free_device(d_flags); gizmo_gpu_free_device(d_out); gizmo_gpu_free_device(d_in);
    if(!ok) {free(h_out); return 0;} *cands_out = h_out; *n_cands_out = h_count; return 1;
#endif
}
#else
int gizmo_gpu_filter_spawn_candidates(const int *active_list, int n_active, int **cands_out, int *n_cands_out)
{(void)active_list; (void)n_active; if(cands_out) {*cands_out = NULL;} if(n_cands_out) {*n_cands_out = 0;} return 0;}
#endif

#if defined(SINK_PARTICLES) && defined(SINK_WIND_SPAWN)
struct NearestGasMinReducer {
    using reducer = NearestGasMinReducer;
    using value_type = SinkWindTemplate;
    using result_view_type = Kokkos::View<value_type, Kokkos::HostSpace>;
    value_type *val;
    KOKKOS_INLINE_FUNCTION NearestGasMinReducer(value_type &v) : val(&v) {}
    KOKKOS_INLINE_FUNCTION void join(value_type &dst, const value_type &src) const {
        if(src.better_than(dst)) {
            dst = src;
        }
    }
    KOKKOS_INLINE_FUNCTION void init(value_type &v) const { v = {}; }
    KOKKOS_INLINE_FUNCTION value_type &reference() const { return *val; }
    KOKKOS_INLINE_FUNCTION result_view_type view() const { return result_view_type(val); }
};
#endif

int gizmo_gpu_find_nearest_gas(double px, double py, double pz, int n_gas, MyIDType wind_template_id, int *best_j_out)
{
#if defined(SINK_PARTICLES) && defined(SINK_WIND_SPAWN)
    if(!best_j_out || n_gas <= 0 || !P || !CellP) {return 0;}
    if(!gizmo_particle_storage_is_device_resident()) {return 0;}
    if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_gas)) {return 0;}
    GIZMO_GPU_ENSURE_ALL_FRESH();

    const Kokkos::DefaultExecutionSpace exec;
    const struct particle_data *kp = P;
    const struct gas_cell_data *kc = CellP;
    SinkWindTemplate res;
    bool ok = false;
    try {
        Kokkos::parallel_reduce("gpu_find_nearest_gas", Kokkos::RangePolicy<>(exec, 0, n_gas),
                                KOKKOS_LAMBDA(const int j, SinkWindTemplate &best) {
            if(kp[j].Type == 0 && kp[j].Mass > 0 && kc[j].Density > 0 && kc[j].recent_refinement_flag == 0) {
                Vec3<double> separation{kp[j].Pos[0] - px, kp[j].Pos[1] - py, kp[j].Pos[2] - pz};
                nearest_xyz(separation, -1);
                const SinkWindTemplate candidate{separation.norm_sq(), j, wind_template_id != 0 && kp[j].ID == wind_template_id};
                if(candidate.better_than(best)) {best = candidate;}
            }
        }, NearestGasMinReducer(res));
        if(!gizmo_gpu_check_last_error("gpu_find_nearest_gas", n_gas, 0)) {
            ok = true;
        }
    } catch(const std::exception &) {
        try { exec.fence("gpu_find_nearest_gas_err"); }
        catch(const std::exception &) {}
        ok = false;
    }
    if(!ok) {return 0;}
    *best_j_out = res.index;
    return 1;
#else
    (void)px; (void)py; (void)pz; (void)n_gas; (void)wind_template_id; (void)best_j_out;
    return 0;
#endif
}

int gizmo_gpu_do_box_wrapping(void)
{
#if defined(BOX_PERIODIC) && !defined(BOX_SHEARING)
    if(NumPart <= 0 || !P) {return 0;}
    if(gizmo_gpu_default_space_is_host() || !gizmo_particle_storage_is_device_resident()) {return 0;}
    if(host_walk_shadow_is_populated()) {return 0;}
    if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_DRIFT, NumPart)) {return 0;}
    const Kokkos::DefaultExecutionSpace exec;
    struct particle_data *kp = P;
    bool ok = false;
    bool launched = false;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        launched = true;
        Kokkos::parallel_for("gpu_do_box_wrapping", Kokkos::RangePolicy<>(exec, 0, NumPart),
            KOKKOS_LAMBDA(const int i) {
                const Vec3<MyDouble> pos_before_wrap = kp[i].Pos;
                struct box_wrap_x_folds folds = box_wrap_position_to_primary_image(kp[i].Pos);
#if defined(HERMITE_INTEGRATION)
                if((1 << kp[i].Type) & HERMITE_INTEGRATION) {kp[i].OldPos += kp[i].Pos - pos_before_wrap;}
#else
                (void)pos_before_wrap;
#endif
                (void)folds;
            });
        exec.fence("gpu_do_box_wrapping");
        if(!gizmo_gpu_check_last_error("gpu_do_box_wrapping", NumPart, 0)) {
            ok = true;
        }
    } catch(const std::exception &) {
        try {
            exec.fence("gpu_do_box_wrapping_err");
        } catch(const std::exception &) {
            if(launched) {
                gizmo_fatal_hard_exit_reviewed(90001013,
                    "gizmo_gpu_do_box_wrapping: recovery fence failed with writes in flight",
                    __FILE__, __LINE__, __FUNCTION__);
            }
        }
        ok = false;
    }
    if(launched && !ok) {
        /* Kernel may have partially folded Pos in place without completing OldPos; do not
         * re-run host wrapping on partially mutated state. Drain cleanly via controlled stop. */
        gizmo_request_controlled_stop(90001013, "gizmo_gpu_do_box_wrapping: post-launch failure",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    return ok ? 1 : 0;
#else
    return 0;
#endif
}

struct MergeSplitActiveBins {
    unsigned char active[TIMEBINS];
};

int gizmo_gpu_merge_split_has_any_candidate(int *out_has_cand)
{
    if(!out_has_cand) {return 0;}
#ifdef PREVENT_PARTICLE_MERGE_SPLIT
    *out_has_cand = 0;
    return 1;
#elif !defined(PARTICLE_MERGE_SPLIT_TRUELOVE_REFINEMENT) && \
      !defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM) && \
      !defined(FIRE_SUPERLAGRANGIAN_JEANS_REFINEMENT)
    if(NumPart <= 0) {*out_has_cand = 0; return 1;}
    if(!P || (N_gas > 0 && !CellP)) {return 0;}
    if(gizmo_gpu_default_space_is_host() || !gizmo_particle_storage_is_device_resident()) {return 0;}
    if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_DRIFT, NumPart)) {return 0;}

    MergeSplitActiveBins ab = {};
    int any_active_bin = 0;
    for(int b = 0; b < TIMEBINS; b++) {
        ab.active[b] = TimeBinActive[b] ? 1u : 0u;
        if(ab.active[b]) {any_active_bin = 1;}
    }
    if(!any_active_bin) {*out_has_cand = 0; return 1;}

    const Kokkos::DefaultExecutionSpace exec;
    const struct particle_data *kp = P;
    const struct gas_cell_data *kc = CellP;
    const int n_gas_loc = N_gas;
    const double min_mass = All.MinMassForParticleMerger;
    const double max_mass = All.MaxMassForParticleSplit;
#ifdef SINK_WIND_SPAWN
    const MyIDType spawn_id = All.SpawnedWindCellID;
#endif
    int has_cand = 0;
    bool ok = false;
    bool launched = false;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        launched = true;
        Kokkos::parallel_reduce("gpu_merge_split_cand_scan", Kokkos::RangePolicy<>(exec, 0, NumPart),
            KOKKOS_LAMBDA(const int i, int &lmax) {
                const int tb = kp[i].TimeBin;
                if(tb < 0 || tb >= TIMEBINS || !ab.active[tb]) {return;}
                const double m = kp[i].Mass;
                if(m <= 0) {return;}
                const int type = kp[i].Type;
#if defined(GALSF)
                if(type != 0 && type != 4) {return;}
#else
                if(type != 0) {return;}
#endif
                if(kp[i].KernelRadius <= 0) {return;}
                if(type == 0 && i < n_gas_loc && kc != NULL && kc[i].recent_refinement_flag == 1) {return;}
                int cand = 0;
#if !defined(PREVENT_PARTICLE_MERGE) && !defined(GRAIN_RDI_TESTPROBLEM)
#ifdef GALSF_RESOLVEDISM_RECORDS
                const int star_no_merge = (type == 4 && kp[i].StarIdx > 0) ? 1 : 0;
#else
                const int star_no_merge = 0;
#endif
                if(!star_no_merge) {
#ifdef GALSF_MERGER_STARCLUSTER_PARTICLES
                    if(type == 4) {cand = 1;}
                    else
#endif
                    {
#ifdef SINK_WIND_SPAWN
                        if(type == 0 && kp[i].ID == spawn_id) {cand = 1;}
#endif
                        if(type > 0) {
                            if(!(m > 0.5 * min_mass) && (m <= min_mass)) {cand = 1;}
                        } else {
                            if(m <= min_mass) {cand = 1;}
                        }
                    }
                }
#endif
                if(type == 0 && m >= max_mass) {cand = 1;}
                if(cand && lmax < 1) {lmax = 1;}
            }, Kokkos::Max<int>(has_cand));
        if(!gizmo_gpu_check_last_error("gpu_merge_split_cand_scan", NumPart, 0)) {
            ok = true;
        }
    } catch(const std::exception &) {
        try {
            exec.fence("gpu_merge_split_cand_scan_err");
        } catch(const std::exception &) {
            if(launched) {
                gizmo_fatal_hard_exit_reviewed(90001014,
                    "gizmo_gpu_merge_split_has_any_candidate: recovery fence failed with reads in flight",
                    __FILE__, __LINE__, __FUNCTION__);
            }
        }
        ok = false;
    }
    if(!ok) {return 0;}
    *out_has_cand = (has_cand > 0) ? 1 : 0;
    return 1;
#else
    return 0;
#endif
}

int gizmo_gpu_merge_split_max_star_softening(double *out_max_eps)
{
    if(!out_max_eps) {return 0;}
#ifdef GALSF_MERGER_STARCLUSTER_PARTICLES
    if(NumPart <= 0) {*out_max_eps = 0.0; return 1;}
    if(!P) {return 0;}
    if(gizmo_gpu_default_space_is_host() || !gizmo_particle_storage_is_device_resident()) {return 0;}
    if(!gizmo_gpu_offload_takes(GPU_OFFLOAD_DRIFT, NumPart)) {return 0;}

    const Kokkos::DefaultExecutionSpace exec;
    const struct particle_data *kp = P;
    double max_eps = 0.0;
    bool ok = false;
    bool launched = false;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
        launched = true;
        Kokkos::parallel_reduce("gpu_merge_split_max_star_eps", Kokkos::RangePolicy<>(exec, 0, NumPart),
            KOKKOS_LAMBDA(const int ip, double &lmax) {
                if(kp[ip].Type == 4) {
                    const double eps = ForceSoftening_KernelRadius_P(ip, kp);
                    if(eps > lmax) {lmax = eps;}
                }
            }, Kokkos::Max<double>(max_eps));
        if(!gizmo_gpu_check_last_error("gpu_merge_split_max_star_eps", NumPart, 0)) {
            ok = true;
        }
    } catch(const std::exception &) {
        try {
            exec.fence("gpu_merge_split_max_star_eps_err");
        } catch(const std::exception &) {
            if(launched) {
                gizmo_fatal_hard_exit_reviewed(90001015,
                    "gizmo_gpu_merge_split_max_star_softening: recovery fence failed with reads in flight",
                    __FILE__, __LINE__, __FUNCTION__);
            }
        }
        ok = false;
    }
    if(!ok) {return 0;}
    *out_max_eps = (max_eps > 0.0) ? max_eps : 0.0;
    return 1;
#else
    return 0;
#endif
}
