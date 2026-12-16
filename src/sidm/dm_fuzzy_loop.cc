/* sidm/dm_fuzzy_loop.cc — DMGradSpec host hooks + the toplevel
 * DMGrad_gradient_calc, for the runner-template port of the DM_FUZZY
 * higher-order density-gradient estimator (legacy DMGrad_evaluate /
 * dmgrad_evaluate_gpu).
 *
 * Device-callable hooks (pair_kernel, zero_accum, load_active, load_neighbor)
 * live in dm_fuzzy_loop.h so the runner instantiates them from GPU TUs. This
 * file owns: is_active, search_radius, populate_call_scalars,
 * apply_active_writeback, merge_accum, the construct_dmgrad_gradient
 * post-process helper, and DMGrad_gradient_calc.
 *
 * Replaces sidm/dm_fuzzy_gpu.cc (retired in this commit). The unrelated
 * host-only routines (do_dm_fuzzy_drift_kick, do_dm_fuzzy_initialization)
 * stay in sidm/dm_fuzzy.cc — runner-port checklist §5.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */
#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <map>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"  /* MUST precede allvars.h: installs device-pass `#define All AllDeviceMirror` redirect before cell_data.h is parsed */
#include "../declarations/allvars.h"
#include "../declarations/gpu_dispatch_templates.h"   /* gizmo_gpu_default_space_is_host */
#include "../declarations/gpu_error_check.h"
#include "../core/proto.h"
#include "../system/gpu_particles_arena.h"
#include "../mesh/kernel.h"            /* MUST precede dm_fuzzy_loop.h */
#include "dm_fuzzy_loop.h"

#ifdef DM_FUZZY


/* construct_dmgrad_gradient — apply the NV_T tensor M = P[i].NV_T to a
 * gradient vector in place.
 *
 * This is the legacy construct_gradient_DMGrad (gizmo-cpp/sidm/dm_fuzzy.cc:370):
 * the NV_T matrix-based gradient estimator, applied UNCONDITIONALLY. It must
 * NOT be replaced by the hydro construct_gradient (hydro/gradients.cc) — that
 * reads CellP[i].ConditionNumber/Density/NV_T (gas-cell state), which is the
 * documented garbage trap for non-gas particles. DMGrad runs on Type-1 DM;
 * P[i].NV_T is the correct tensor.
 *
 * Templated on the row type so it accepts both Vec3<MyFloat>& (AGS_Gradients_*)
 * and a Mat3 row (AGS_Gradients2_*[k]). KOKKOS_INLINE_FUNCTION: the GPU
 * post-process kernel and the OpenMP host fallback share this ONE body. The
 * row dot product is rounded explicitly (no FMA contraction on either
 * backend; same idiom as hii_distance_squared in mesh/gpu_neighbor_list.h) so
 * device and host results are bitwise identical.
 * ========================================================================== */
namespace {

KOKKOS_INLINE_FUNCTION
double dmgrad_dot3_rn(double a0, double b0, double a1, double b1, double a2, double b2)
{
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
    KOKKOS_IF_ON_DEVICE((
        return __dadd_rn(__dadd_rn(__dmul_rn(a0, b0), __dmul_rn(a1, b1)), __dmul_rn(a2, b2));
    ))
    KOKKOS_IF_ON_HOST((
#endif
        const volatile double p0 = a0 * b0;
        const volatile double p1 = a1 * b1;
        const volatile double p2 = a2 * b2;
        const volatile double s01 = p0 + p1;
        return s01 + p2;
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
    ))
#endif
}

template <typename RowT>
KOKKOS_INLINE_FUNCTION
void construct_dmgrad_gradient(RowT&& grad, const Mat3<MyDouble>& M) {
    const double v0 = (double)grad[0], v1 = (double)grad[1], v2 = (double)grad[2];
    for (int k = 0; k < 3; k++) {
        grad[k] = (MyFloat)dmgrad_dot3_rn((double)M[k][0], v0, (double)M[k][1], v1,
                                          (double)M[k][2], v2);
    }
}

/* Per-pass pre-zero of the pass's target fields (one particle). */
KOKKOS_INLINE_FUNCTION
void dmgrad_prezero_one(struct particle_data& Pi, int pass) {
    if (pass == 0) {
        for (int k = 0; k < 3; k++) Pi.AGS_Gradients_Density[k] = 0;
#if (DM_FUZZY > 0)
        for (int k = 0; k < 3; k++) {
            Pi.AGS_Gradients_Psi_Re[k] = 0;
            Pi.AGS_Gradients_Psi_Im[k] = 0;
        }
#endif
    } else {
        for (int k = 0; k < 3; k++)
            for (int k2 = 0; k2 < 3; k2++) Pi.AGS_Gradients2_Density[k2][k] = 0;
#if (DM_FUZZY > 0)
        for (int k = 0; k < 3; k++)
            for (int k2 = 0; k2 < 3; k2++) {
                Pi.AGS_Gradients2_Psi_Re[k2][k] = 0;
                Pi.AGS_Gradients2_Psi_Im[k2][k] = 0;
            }
#endif
    }
}

/* Per-pass post-process (one particle): NV_T matrix-gradient estimator on
 * the raw accumulated sums, plus (pass 1) symmetrization of the
 * gradient-of-gradient tensors (legacy sidm/dm_fuzzy.cc:266-277, verbatim). */
KOKKOS_INLINE_FUNCTION
void dmgrad_postprocess_one(struct particle_data& Pi, int pass) {
    const Mat3<MyDouble>& M = Pi.NV_T;
    if (pass == 0) {
        construct_dmgrad_gradient(Pi.AGS_Gradients_Density, M);
#if (DM_FUZZY > 0)
        construct_dmgrad_gradient(Pi.AGS_Gradients_Psi_Re, M);
        construct_dmgrad_gradient(Pi.AGS_Gradients_Psi_Im, M);
#endif
    } else {
        for (int k = 0; k < 3; k++) {
            construct_dmgrad_gradient(Pi.AGS_Gradients2_Density[k], M);
#if (DM_FUZZY > 0)
            construct_dmgrad_gradient(Pi.AGS_Gradients2_Psi_Re[k], M);
            construct_dmgrad_gradient(Pi.AGS_Gradients2_Psi_Im[k], M);
#endif
        }
        const int k0[3] = {0, 0, 1}, k1[3] = {1, 2, 2};
        for (int k = 0; k < 3; k++) {
            double tmp = 0.5 * ((double)Pi.AGS_Gradients2_Density[k0[k]][k1[k]]
                              + (double)Pi.AGS_Gradients2_Density[k1[k]][k0[k]]);
            Pi.AGS_Gradients2_Density[k0[k]][k1[k]] = (MyFloat)tmp;
            Pi.AGS_Gradients2_Density[k1[k]][k0[k]] = (MyFloat)tmp;
#if (DM_FUZZY > 0)
            tmp = 0.5 * ((double)Pi.AGS_Gradients2_Psi_Re[k0[k]][k1[k]]
                       + (double)Pi.AGS_Gradients2_Psi_Re[k1[k]][k0[k]]);
            Pi.AGS_Gradients2_Psi_Re[k0[k]][k1[k]] = (MyFloat)tmp;
            Pi.AGS_Gradients2_Psi_Re[k1[k]][k0[k]] = (MyFloat)tmp;
            tmp = 0.5 * ((double)Pi.AGS_Gradients2_Psi_Im[k0[k]][k1[k]]
                       + (double)Pi.AGS_Gradients2_Psi_Im[k1[k]][k0[k]]);
            Pi.AGS_Gradients2_Psi_Im[k0[k]][k1[k]] = (MyFloat)tmp;
            Pi.AGS_Gradients2_Psi_Im[k1[k]][k0[k]] = (MyFloat)tmp;
#endif
        }
    }
}

/* Whether an O(n) per-row loop over canonical P[] runs as a Kokkos kernel:
 * only when device kernels can touch P in place (coherent sysmem, HBM3e,
 * device-preferred storage — never host-allocated P on a discrete GPU) on a
 * GPU backend. HBM-resident P takes the device for any non-trivial n (a host
 * sweep would cross the fabric); coherent sysmem defers to the particle-loop
 * offload threshold. */
bool dmgrad_rows_on_device(long long n)
{
    if (n <= 0) return false;
    if (gizmo_gpu_default_space_is_host()) return false;
    if (!gizmo_particle_storage_device_reads_in_place()) return false;
    const struct global_data_all_processes *host_all = gizmo_host_all_ptr();
    const bool hbm_default =
        (host_all->GPUParticleLoopOffloadMinCount < 0 && host_all->GPUElementOffloadMinCount < 0 && n >= 64);
    return (gizmo_particle_storage_is_device_resident() && hbm_default)
           || (gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n) != 0);
}

/* Device copy of a host index list; freed (after a fence) on scope exit,
 * including exceptional exits. */
struct DmgradDeviceIndexList {
    int *d = nullptr;
    int  n = 0;
    DmgradDeviceIndexList() = default;
    DmgradDeviceIndexList(const DmgradDeviceIndexList&) = delete;
    DmgradDeviceIndexList& operator=(const DmgradDeviceIndexList&) = delete;
    bool upload(const int *h, int count, const char *label) {
        if (count <= 0 || h == nullptr) return false;
        int *buf = (int *) gizmo_gpu_alloc_device((size_t)count * sizeof(int), label);
        if (buf == nullptr) return false;
        if (!gizmo_gpu_copy_to_device_staged(buf, h, (size_t)count * sizeof(int))) {
            gizmo_gpu_free_device(buf);
            return false;
        }
        d = buf; n = count;
        return true;
    }
    ~DmgradDeviceIndexList() {
        if (d != nullptr) {
            try { Kokkos::fence("dmgrad_idx_free"); }
            catch (...) {
                gizmo_fatal_hard_exit_reviewed(7711, "DmgradDeviceIndexList: recovery fence failed before free",
                                               __FILE__, __LINE__, __FUNCTION__);
            }
            gizmo_gpu_free_device(d);
            d = nullptr;
        }
    }
};

enum DmgradRowOp : int {
    DMGRAD_ROW_ZERO_QPOT    = 0,   /* AGS_Numerical_QuantumPotential = 0 */
    DMGRAD_ROW_PREZERO      = 1,   /* dmgrad_prezero_one(pass)          */
    DMGRAD_ROW_POSTPROCESS  = 2    /* dmgrad_postprocess_one(pass)      */
};

/* Run one per-row op over P[d_idx[0..n)] on the device, in place.
 * Returns  1: done on the device;
 *          0: refused before submission -> caller runs the host loop;
 *         -1: device failure after submission (controlled stop requested) ->
 *             caller must NOT re-run on the host (post-process is not
 *             idempotent). Any failed recovery fence uses hard-exit so the
 *             buffer is never freed while a kernel may still be live. */
int dmgrad_rows_device(const char *label, const int *d_idx, int n, int pass, int op)
{
    if (n <= 0 || d_idx == nullptr) return 0;
    try {
        GIZMO_GPU_ENSURE_ALL_FRESH();
    } catch (...) {
        return 0;
    }
    struct particle_data *kp = P;
    const Kokkos::DefaultExecutionSpace exec;
    try {
        Kokkos::parallel_for(label, Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::IndexType<int>>(exec, 0, n),
            KOKKOS_LAMBDA(const int s) {
                struct particle_data& Pi = kp[d_idx[s]];
                if (op == DMGRAD_ROW_ZERO_QPOT)      { Pi.AGS_Numerical_QuantumPotential = 0; }
                else if (op == DMGRAD_ROW_PREZERO)   { dmgrad_prezero_one(Pi, pass); }
                else                                 { dmgrad_postprocess_one(Pi, pass); }
            });
        exec.fence(label);
    } catch (const std::exception&) {
        try { exec.fence("dmgrad_rows_recover"); }
        catch (...) {
            gizmo_fatal_hard_exit_reviewed(7711, "DMGrad_gradient_calc: recovery fence failed",
                                           __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_fatal_hard_exit_reviewed(7711, "DMGrad_gradient_calc: device row kernel failed",
                                       __FILE__, __LINE__, __FUNCTION__);
    }
    if (gizmo_gpu_check_last_error(label, n, 0) != 0) {
        gizmo_fatal_hard_exit_reviewed(7711, "DMGrad_gradient_calc: device row kernel error",
                                       __FILE__, __LINE__, __FUNCTION__);
    }
    return 1;
}

} /* anonymous namespace */

/* ============================================================================
 * DMGradSpec host hooks.
 * ========================================================================== */

/* is_active — legacy CONDITIONFUNCTION_FOR_EVALUATION (DMGrad_evaluate):
 * ags_density_isactive(i). NOT a hand-rolled Type==1 check — under combined
 * options (ADAPTIVE_GRAVSOFT_FORALL, DM_SIDM) the predicate legitimately spans
 * more types. The bm!=0 filter is applied in the toplevel partition. */
bool DMGradSpec::is_active(int i)
{
    return ags_density_isactive(i) ? true : false;
}

/* search_radius — fixed per-active radius: P[i].AGS_KernelRadius (no per-iter
 * mutation; DMGrad is non-iterative). */
double DMGradSpec::search_radius(const neighbor_loop_args& args,
                                 int /*active_slot*/, int i)
{
    return (double)args.P[i].AGS_KernelRadius;
}

DMGradSpec::CallScalars
DMGradSpec::populate_call_scalars(const neighbor_loop_args& args)
{
    CallScalars s;
    s.common         = nlr_common_scalars_from_all();
    s.loop_iteration = static_cast<const Aux*>(args.aux)->loop_iteration;
    return s;
}

/* apply_active_writeback — scatter the per-active accumulator into P[i],
 * gated on the external gradient-pass index. The toplevel pre-zeroes the
 * target fields per pass, so += is correct (matches legacy out2particle_DMGrad
 * ASSIGN_ADD_PRESET semantics after the host preloop zero). */
void DMGradSpec::apply_active_writeback(const neighbor_loop_args& args,
                                        int /*active_slot*/, int i,
                                        const AccumData& accum)
{
    const int pass = static_cast<const Aux*>(args.aux)->loop_iteration;
    scatter_accum(args.P[i], accum, pass);
}

bool DMGradSpec::device_writeback_enabled(const neighbor_loop_args& /*args*/, int num_active)
{
    return !gizmo_gpu_default_space_is_host() &&
           gizmo_particle_storage_device_reads_in_place() &&
           num_active > 0;
}

void DMGradSpec::apply_active_writeback_device(const neighbor_loop_args& args,
                                               const int *d_active_chunk,
                                               int /*chunk_offset*/,
                                               int chunk_count,
                                               const AccumData *d_accums,
                                               struct particle_data *P_canon,
                                               struct gas_cell_data * /*CellP_canon*/)
{
    if (chunk_count <= 0 || !d_active_chunk || !d_accums || !P_canon) { return; }
    const int pass = static_cast<const Aux*>(args.aux)->loop_iteration;
    GIZMO_GPU_ENSURE_ALL_FRESH();
    const Kokkos::DefaultExecutionSpace exec;
    Kokkos::parallel_for("dmgrad_writeback_device",
        Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::IndexType<int>>(exec, 0, chunk_count),
        KOKKOS_LAMBDA(const int s) {
            const int i = d_active_chunk[s];
            DMGradSpec::scatter_accum(P_canon[i], d_accums[s], pass);
        });
    exec.fence("dmgrad_writeback_device");
    gizmo_gpu_check_last_error("dmgrad_writeback_device", chunk_count);
}


/* ============================================================================
 * DMGrad_gradient_calc — toplevel. Two external gradient passes; within each,
 * one runner call per neighbor-type-bitmask group. Replaces the legacy
 * DMGrad_gradient_calc in sidm/dm_fuzzy.cc.
 * ========================================================================== */
void DMGrad_gradient_calc(void)
{
    cpu_charge(CPU_MISC, measure_time());
    const double t00 = my_second();  const double child0_span = CPU_ChildCharged;
    PRINT_STATUS(" ..calculating higher-order gradients for DM density field\n");

    const struct global_data_all_processes *host_all = gizmo_host_all_ptr();
    const int n_act = (int)ActiveParticleList.size();
    const int *act_ptr = ActiveParticleList.data();

    /* Initialize the numerical quantum potential at the very first step
     * (legacy sidm/dm_fuzzy.cc:145). */
    if (host_all->Time == host_all->TimeBegin && n_act > 0) {
        int qpot_rc = 0;
        if (dmgrad_rows_on_device(n_act)) {
            DmgradDeviceIndexList d_act;
            if (d_act.upload(act_ptr, n_act, "dmgrad_qpot_idx")) {
                qpot_rc = dmgrad_rows_device("dmgrad_zero_qpot", d_act.d, n_act, 0, DMGRAD_ROW_ZERO_QPOT);
            }
        }
        if (qpot_rc == 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)n_act))
#endif
            for (int k = 0; k < n_act; k++) {
                P[act_ptr[k]].AGS_Numerical_QuantumPotential = 0;
            }
        }
    }

    /* Partition local actives by shared AGS neighbor-type bitmask in deterministic
     * ActiveParticleList order. bm==0 particles (not AGS-kernel-sharing) are dropped. */
    std::map<int, std::vector<int>> bm_groups;
#ifdef _OPENMP
    if (gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)n_act)) {
        const int nthr = omp_get_max_threads();
        std::vector<std::vector<int>> t_buckets((size_t)nthr * 64u);
        std::vector<uint64_t> t_mask((size_t)nthr, 0ULL);
#pragma omp parallel num_threads(nthr)
        {
            const int tid = omp_get_thread_num();
            uint64_t lm = 0ULL;
            auto *tb = &t_buckets[(size_t)tid * 64u];
#pragma omp for schedule(static)
            for (int k = 0; k < n_act; k++) {
                const int i = act_ptr[k];
                if (ags_density_isactive(i)) {
                    const int bm = ags_gravity_kernel_shared_BITFLAG(P[i].Type);
                    if (bm > 0 && bm < 64) {
                        tb[bm].push_back(i);
                        lm |= (1ULL << bm);
                    }
                }
            }
            t_mask[(size_t)tid] = lm;
        }
        uint64_t merged_mask = 0ULL;
        for (int t = 0; t < nthr; t++) { merged_mask |= t_mask[(size_t)t]; }
        for (int bm = 1; bm < 64; bm++) {
            if (!(merged_mask & (1ULL << bm))) continue;
            size_t tot = 0;
            for (int t = 0; t < nthr; t++) { tot += t_buckets[(size_t)t * 64u + (size_t)bm].size(); }
            auto &dst = bm_groups[bm];
            dst.reserve(tot);
            for (int t = 0; t < nthr; t++) {
                const auto &src = t_buckets[(size_t)t * 64u + (size_t)bm];
                dst.insert(dst.end(), src.begin(), src.end());
            }
        }
    } else
#endif
    {
        for (int k = 0; k < n_act; k++) {
            const int i = act_ptr[k];
            if (ags_density_isactive(i)) {
                const int bm = ags_gravity_kernel_shared_BITFLAG(P[i].Type);
                if (bm > 0 && bm < 64) { bm_groups[bm].push_back(i); }
            }
        }
    }

    /* Global bm-presence union (collective). Every rank must iterate the same
     * bm set in the same order so the per-bm run_neighbor_loop calls — which
     * are collective — stay synchronized. Mirrors ags_density_loop.cc. */
    uint64_t local_bm_presence = 0;
    for (const auto& kv : bm_groups) { local_bm_presence |= (1ULL << kv.first); }
    uint64_t global_bm_presence = local_bm_presence;
    if (NTask > 1) {
        MPI_Allreduce(&local_bm_presence, &global_bm_presence, 1,
                      MPI_UINT64_T, MPI_BOR, MPI_COMM_WORLD);
    }
    if (global_bm_presence == 0) {
        { const double t_end = my_second();
          cpu_charge(CPU_AGSDENSMISC, cpu_minus_children(timediff(t00, t_end), child0_span));
          cpu_chain_sync(t_end); }
        return;   /* no DMGrad-active particles anywhere — collective short-circuit */
    }

    /* Local union active list — used for the per-pass pre-zero and the
     * post-process (once over the union, NOT per bm group). Upload once for
     * both passes when running on GPU. */
    std::vector<int> union_actives;
    for (const auto& kv : bm_groups) {
        union_actives.insert(union_actives.end(), kv.second.begin(), kv.second.end());
    }
    const int n_union = (int)union_actives.size();
    DmgradDeviceIndexList d_union;
    if (dmgrad_rows_on_device(n_union)) {
        d_union.upload(union_actives.data(), n_union, "dmgrad_union_idx");
    }

    /* Two passes: 0 = gradient of AGS_Density (+psi); 1 = gradient-of-gradient
     * tensor. Each pass is a fresh set of runner calls → fresh ghost import,
     * so pass 1 sees pass-0's post-processed P[j].AGS_Gradients_* on ghosts
     * (fixes the legacy import-once staleness bug — design §2(b)). */
    for (int pass = 0; pass < 2; pass++) {
        /* Pre-zero the pass's target fields once over the local union. */
        if (n_union > 0) {
            int pre_rc = 0;
            if (d_union.d != nullptr) {
                pre_rc = dmgrad_rows_device("dmgrad_prezero", d_union.d, n_union, pass, DMGRAD_ROW_PREZERO);
            }
            if (pre_rc == 0) {
                const int *uptr = union_actives.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)n_union))
#endif
                for (int s = 0; s < n_union; s++) {
                    dmgrad_prezero_one(P[uptr[s]], pass);
                }
            }
        }

        /* One runner call per bm in the GLOBAL union, ascending order. A rank
         * with no local actives for a bm still enters with num_active=0 —
         * run_neighbor_loop is collective (unconditional MPI_Allreduce at
         * dispatch entry) and handles an empty local active set. */
        for (int bm = 1; bm < 64; bm++) {
            if (!(global_bm_presence & (1ULL << bm))) { continue; }
            auto it = bm_groups.find(bm);
            std::vector<int>* lst = (it != bm_groups.end()) ? &it->second : nullptr;

            DMGradSpec::Aux aux;
            aux.loop_iteration = pass;

            neighbor_loop_args args = nlr_default_args();
            args.active_list = (lst && !lst->empty()) ? lst->data() : nullptr;
            args.num_active  = lst ? (int)lst->size() : 0;
            args.aux         = &aux;
            args.neighbor_type_mask_override = (unsigned int)bm;
            run_neighbor_loop<DMGradSpec>(args);
        }

        /* Post-process once over the local union: NV_T matrix-gradient
         * estimator (+ symmetrization on pass 1) on the raw accumulated sums. */
        if (n_union > 0) {
            int post_rc = 0;
            if (d_union.d != nullptr) {
                post_rc = dmgrad_rows_device("dmgrad_postprocess", d_union.d, n_union, pass, DMGRAD_ROW_POSTPROCESS);
            }
            if (post_rc == 0) {
                const int *uptr = union_actives.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)n_union))
#endif
                for (int s = 0; s < n_union; s++) {
                    dmgrad_postprocess_one(P[uptr[s]], pass);
                }
            }
        }
    } /* end of pass loop */

    { const double t_end = my_second();
          cpu_charge(CPU_AGSDENSMISC, cpu_minus_children(timediff(t00, t_end), child0_span));
          cpu_chain_sync(t_end); }
}

#endif /* DM_FUZZY */
