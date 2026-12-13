/* gpu_dispatch_templates.h — inline helpers for GPU kernel dispatch.
 *
 * gizmo_gpu_kernel_launch wraps the `Kokkos::parallel_for + Kokkos::fence +
 * gizmo_gpu_check_last_error` trio that appears after every Kokkos::parallel_for
 * in the GPU TUs.  Condenses 3 lines per call site to 1 and provides a single
 * place to add profiling / logging hooks later.
 *
 * Usage:
 *     gizmo_gpu_kernel_launch("density_kernel", N, KOKKOS_LAMBDA(int aa) {
 *         // per-particle work
 *     });
 *
 * For batched dispatches that want to log the batch range on error:
 *     gizmo_gpu_kernel_launch("cooling_loop", batch_n, KOKKOS_LAMBDA(int j) {
 *         do_the_cooling_for_particle(j, kp, kc);
 *     }, batch_start);
 *
 * Include AFTER <Kokkos_Core.hpp>.
 */
#ifndef GIZMO_GPU_DISPATCH_TEMPLATES_H
#define GIZMO_GPU_DISPATCH_TEMPLATES_H


#include <stdexcept>
#include <utility>
#include <type_traits>
#include "gpu_error_check.h"

template<typename F>
inline void gizmo_gpu_kernel_launch(const char *tag, int N, F&& f, int batch_start = -1)
{
    Kokkos::parallel_for(tag, N, std::forward<F>(f));
    Kokkos::fence();
    gizmo_gpu_check_last_error(tag, N, batch_start);
}

/* Host-dynamic sibling of gizmo_gpu_kernel_launch for variable-work per-item
 * loops (neighbor walks, hydro/transport pair loops): on Kokkos::OpenMP uses
 * dynamic scheduling when use_dynamic is true and runs serially without
 * OpenMP team overhead when false (tiny-N); on CUDA/HIP/Serial delegates
 * unchanged to gizmo_gpu_kernel_launch. */
template<typename F>
inline void gizmo_gpu_kernel_launch_host_dynamic(const char *tag, int N, bool use_dynamic, F&& f, int batch_start = -1)
{
#ifdef KOKKOS_ENABLE_OPENMP
    if constexpr (std::is_same_v<Kokkos::DefaultExecutionSpace, Kokkos::OpenMP>) {
        if(N <= 0) {return;}
        if(use_dynamic) {
            Kokkos::parallel_for(tag,
                Kokkos::RangePolicy<Kokkos::OpenMP, Kokkos::Schedule<Kokkos::Dynamic>>(0, N),
                std::forward<F>(f));
            Kokkos::fence();
            gizmo_gpu_check_last_error(tag, N, batch_start);
        } else {
            for(int i = 0; i < N; i++) {f(i);}
        }
        return;
    }
#endif
    (void)use_dynamic;
    gizmo_gpu_kernel_launch(tag, N, std::forward<F>(f), batch_start);
}


/* Sibling of gizmo_gpu_kernel_launch for a kernel that also counts something: the functor takes
 * (i, int &count) and increments count; the total over all items is returned. */
template<typename F>
inline int gizmo_gpu_kernel_launch_count(const char *tag, int N, F&& f, int batch_start = -1)
{
    int total = 0;
    Kokkos::parallel_reduce(tag, N, std::forward<F>(f), total);
    Kokkos::fence();
    gizmo_gpu_check_last_error(tag, N, batch_start);
    return total;
}


/* Team-policy sibling of gizmo_gpu_kernel_launch, for kernels whose per-item
 * work is itself parallel (a neighbor-list row, a node's children, a frequency
 * bin sweep). `league` teams of `team_size` lanes each; the functor receives the
 * team member, takes its item index from member.league_rank(), and divides the
 * item's work with TeamThreadRange.
 *
 * vector_length is fixed at 1, which is a portability requirement rather than a
 * preference: Kokkos caps vector_length at the backend warp size -- 32 on CUDA,
 * 64 on HIP -- and SILENTLY clamps an over-request, so a width carried on the
 * vector dimension cannot express a 64-lane division on NVIDIA. Carrying it on
 * the team dimension expresses both widths on both backends, and makes the
 * nested reduction single-level. It also keeps the item's memory stream
 * coalesced: with vector_length 1 the team rank is the fastest-varying thread
 * index, so lane t of a team reads element t of the item's contiguous run.
 *
 * gizmo_gpu_team_size_max reports the largest LAUNCHABLE team size for a
 * functor. It is an occupancy/register-derived legality bound and nothing more
 * -- in particular it does NOT shrink when the functor's reduction value grows,
 * so it must not be used as a memory or spill budget.
 */
template<typename F>
inline void gizmo_gpu_team_kernel_launch(const char *tag, int league, int team_size, F&& f)
{
    Kokkos::TeamPolicy<> policy(league, team_size, 1);
    Kokkos::parallel_for(tag, policy, std::forward<F>(f));
    Kokkos::fence();
    gizmo_gpu_check_last_error(tag, league, -1);
}

template<typename F>
inline int gizmo_gpu_team_size_max(const F& f)
{
    Kokkos::TeamPolicy<> probe(1, 1, 1);
    return probe.team_size_max(f, Kokkos::ParallelForTag());
}

/* The same pair for a team kernel whose teams never have more than MaxLanes threads, launched with that
 * bound declared to the compiler (one team per workgroup).  Without a declared bound the backend compiles
 * every kernel for its largest workgroup (1024 threads on HIP), which on AMD GPUs caps a thread at 128
 * vector registers; a kernel needing more then spills to scratch memory.  With the bound the compiler may
 * give each thread as many registers as MaxLanes-thread workgroups allow, trading occupancy for spills.
 * The probe uses the same bounded policy as the launch, because the bound is part of what the backend
 * reports as launchable.  What the kernel computes is unchanged. */
template<int MaxLanes, typename F>
inline void gizmo_gpu_bounded_team_kernel_launch(const char *tag, int league, int team_size, F&& f)
{
    Kokkos::TeamPolicy<Kokkos::LaunchBounds<MaxLanes, 1> > policy(league, team_size, 1);
    Kokkos::parallel_for(tag, policy, std::forward<F>(f));
    Kokkos::fence();
    gizmo_gpu_check_last_error(tag, league, -1);
}

template<int MaxLanes, typename F>
inline int gizmo_gpu_bounded_team_size_max(const F& f)
{
    Kokkos::TeamPolicy<Kokkos::LaunchBounds<MaxLanes, 1> > probe(1, 1, 1);
    const int hw = probe.team_size_max(f, Kokkos::ParallelForTag());
    return (hw < MaxLanes) ? hw : MaxLanes;
}

template<int MaxLanes, typename F>
inline void gizmo_gpu_bounded_team_vec_kernel_launch(const char *tag, int league, int team_size, int vec_len, F&& f)
{
    Kokkos::TeamPolicy<Kokkos::LaunchBounds<MaxLanes, 1> > policy(league, team_size, vec_len);
    Kokkos::parallel_for(tag, policy, std::forward<F>(f));
    Kokkos::fence();
    gizmo_gpu_check_last_error(tag, league, -1);
}

template<int MaxLanes, typename F>
inline int gizmo_gpu_bounded_team_vec_size_max(const F& f, int vec_len)
{
    Kokkos::TeamPolicy<Kokkos::LaunchBounds<MaxLanes, 1> > probe(1, 1, vec_len);
    const int hw = probe.team_size_max(f, Kokkos::ParallelForTag());
    const int cap = (vec_len > 0) ? (MaxLanes / vec_len) : MaxLanes;
    return (hw < cap) ? hw : cap;
}

template<typename F>
inline void gizmo_gpu_team_vec_kernel_launch(const char *tag, int league, int team_size, int vec_len, F&& f)
{
    Kokkos::TeamPolicy<> policy(league, team_size, vec_len);
    Kokkos::parallel_for(tag, policy, std::forward<F>(f));
    Kokkos::fence();
    gizmo_gpu_check_last_error(tag, league, -1);
}

template<typename F>
inline int gizmo_gpu_team_vec_size_max(const F& f, int vec_len)
{
    Kokkos::TeamPolicy<> probe(1, 1, vec_len);
    return probe.team_size_max(f, Kokkos::ParallelForTag());
}

/* The same pair for a kernel whose teams ask for level-0 scratch.  The bound is asked of a probe
 * carrying the same scratch request as the launch, because that request is part of what limits the
 * team: a probe without it reports a team the launch cannot have.  (A policy constructed at an
 * illegal team size throws before it can be asked anything, hence the probe.) */
template<typename F>
inline void gizmo_gpu_team_kernel_launch(const char *tag, int league, int team_size, size_t scratch_bytes, F&& f)
{
    Kokkos::TeamPolicy<> policy(league, team_size, 1);
    policy.set_scratch_size(0, Kokkos::PerTeam(scratch_bytes));
    Kokkos::parallel_for(tag, policy, std::forward<F>(f));
    Kokkos::fence();
    gizmo_gpu_check_last_error(tag, league, -1);
}

template<typename F>
inline int gizmo_gpu_team_size_max(const F& f, size_t scratch_bytes)
{
    Kokkos::TeamPolicy<> probe(1, 1, 1);
    probe.set_scratch_size(0, Kokkos::PerTeam(scratch_bytes));
    /* When no team size fits the request, Kokkos 5 on HIP throws instead of returning 0; both mean "this
     * does not fit this backend".  (Comparing against scratch_size_max(0) instead would refuse requests
     * CUDA launches today: that bound is the default per-block shared memory, not the opt-in maximum.) */
    try {return probe.team_size_max(f, Kokkos::ParallelForTag());}
    catch(const std::runtime_error &) {return 0;}
}

/* The same bound for a kernel of rows of vector lanes (vector_length lanes per row) whose rows each ask for
 * per_row_bytes of level-0 scratch. */
template<typename F>
inline int gizmo_gpu_team_size_max_rows(const F& f, int vector_length, size_t per_row_bytes)
{
    try
    {
        Kokkos::TeamPolicy<> probe(1, 1, vector_length);
        probe.set_scratch_size(0, Kokkos::PerThread(per_row_bytes));
        return probe.team_size_max(f, Kokkos::ParallelForTag());
    }
    catch(const std::runtime_error &) {return 0;}
}

/* How many work items the default execution space can have in flight at once:
 * the hardware's lane count, as Kokkos reports it for the backend in use.
 *
 * It answers one question -- are there more lanes than there are items to give
 * them -- which is what decides whether a loop should divide ONE item's work
 * among several lanes instead of giving each lane its own. Keyed on the machine
 * rather than on a tuned item count, so the same code makes the right choice on
 * a laptop's thread pool and on a GPU three orders of magnitude wider. */
inline int gizmo_gpu_lane_count()
{
    const int n = (int) Kokkos::DefaultExecutionSpace().concurrency();
    return (n > 0) ? n : 1;
}

/* True when the default execution space runs on the host, where a kernel's
 * items are already spread across the available threads and there are no SIMT
 * lanes left to divide an item's work among. Team-per-item policies are a
 * device idiom; on a host backend the flat launch above is the right shape. */
inline constexpr bool gizmo_gpu_default_space_is_host()
{
    return std::is_same<Kokkos::DefaultExecutionSpace::memory_space,
                        Kokkos::HostSpace>::value;
}


/* Work that runs on its own execution-space instance while the host carries on, and the means to learn
 * when it has finished.
 *
 * gizmo_gpu_kernel_launch_async enqueues a kernel on `space` and returns at once: no fence.  Whether the
 * launch itself was accepted is checked at once; a refused launch means the device can no longer be
 * trusted, so the run stops through the reviewed hard exit (no further launches, copies or fences).
 *
 * GizmoGpuEvent marks a point in an instance's queue.  record() places it after the work enqueued so far and
 * returns nonzero if the runtime refused (an event never recorded would read as complete, so the caller must
 * not carry on); query() reports NOT_READY, COMPLETE, or ERROR -- any backend status other than those two,
 * which is how a fault in the device work behind it surfaces (it never turns into an endless wait).  A
 * not-ready answer is cleared from the runtime's last-error state, so later launch checks do not read it as
 * a failure.  Created once and kept; destroyed before Kokkos is finalized.
 * An event made with create_timed() also carries a timestamp, for the optional cpu.txt timing breakdown only:
 * elapsed_seconds(start, stop) is the device time between two such events once both are complete (negative if the
 * runtime refused).  error_pending() says whether the runtime holds an error it has not yet reported, without clearing it:
 * the timing code never clears an error, it stops the run on any failure of its own calls.
 *
 * This is the one place GIZMO calls the CUDA / HIP runtime directly: Kokkos has no portable query of whether an
 * instance's work has finished, only a blocking fence.  It covers completion and that optional timing --
 * allocation, copies and kernels still go through Kokkos.  Host backends run every launch to completion
 * before it returns, so there an event is always COMPLETE. */
[[noreturn]] void gizmo_fatal_hard_exit_reviewed(int code, const char *reason, const char *file, int line, const char *func);

template<typename F>
inline void gizmo_gpu_kernel_launch_async(const Kokkos::DefaultExecutionSpace &space, const char *tag, int N, F&& f,
                                          const char *file, int line)
{
    Kokkos::parallel_for(tag, Kokkos::RangePolicy<>(space, 0, N), std::forward<F>(f));
#if defined(__CUDACC__)
    if(cudaPeekAtLastError() != cudaSuccess) {gizmo_fatal_hard_exit_reviewed(90009002, "an asynchronous kernel launch was refused", file, line, tag);}
#elif defined(__HIPCC__)
    if(hipPeekAtLastError() != hipSuccess) {gizmo_fatal_hard_exit_reviewed(90009002, "an asynchronous kernel launch was refused", file, line, tag);}
#endif
}

enum GizmoGpuEventStatus {GIZMO_GPU_EVENT_NOT_READY = 0, GIZMO_GPU_EVENT_COMPLETE = 1, GIZMO_GPU_EVENT_ERROR = 2};

struct GizmoGpuEvent {
#if defined(KOKKOS_ENABLE_CUDA)
    cudaEvent_t event = nullptr;
    int create() {return (cudaEventCreateWithFlags(&event, cudaEventDisableTiming) == cudaSuccess) ? 0 : 1;}
    int record(const Kokkos::DefaultExecutionSpace &space) {return (cudaEventRecord(event, space.cuda_stream()) == cudaSuccess) ? 0 : 1;}
    int query() const {
        const cudaError_t e = cudaEventQuery(event);
        if(e == cudaSuccess) {return GIZMO_GPU_EVENT_COMPLETE;}
        if(e != cudaErrorNotReady) {return GIZMO_GPU_EVENT_ERROR;}
        const cudaError_t last = cudaGetLastError();
        return (last == cudaSuccess || last == cudaErrorNotReady) ? GIZMO_GPU_EVENT_NOT_READY : GIZMO_GPU_EVENT_ERROR;
    }
    int synchronize() const {return (event && cudaEventSynchronize(event) != cudaSuccess) ? 1 : 0;}
    void destroy() {if(event) {cudaEventDestroy(event); event = nullptr;}}
    int create_timed() {return (cudaEventCreate(&event) == cudaSuccess) ? 0 : 1;}
    static int error_pending() {return cudaPeekAtLastError() != cudaSuccess;}
    static double elapsed_seconds(const GizmoGpuEvent &start, const GizmoGpuEvent &stop) {
        float ms = 0; return (cudaEventElapsedTime(&ms, start.event, stop.event) == cudaSuccess) ? 1.0e-3 * ms : -1.0;
    }
#elif defined(KOKKOS_ENABLE_HIP)
    hipEvent_t event = nullptr;
    int create() {return (hipEventCreateWithFlags(&event, hipEventDisableTiming) == hipSuccess) ? 0 : 1;}
    int record(const Kokkos::DefaultExecutionSpace &space) {return (hipEventRecord(event, space.hip_stream()) == hipSuccess) ? 0 : 1;}
    int query() const {
        const hipError_t e = hipEventQuery(event);
        if(e == hipSuccess) {return GIZMO_GPU_EVENT_COMPLETE;}
        if(e != hipErrorNotReady) {return GIZMO_GPU_EVENT_ERROR;}
        const hipError_t last = hipGetLastError();
        return (last == hipSuccess || last == hipErrorNotReady) ? GIZMO_GPU_EVENT_NOT_READY : GIZMO_GPU_EVENT_ERROR;
    }
    int synchronize() const {return (event && hipEventSynchronize(event) != hipSuccess) ? 1 : 0;}
    void destroy() {if(event) {(void) hipEventDestroy(event); event = nullptr;}}
    int create_timed() {return (hipEventCreate(&event) == hipSuccess) ? 0 : 1;}
    static int error_pending() {return hipPeekAtLastError() != hipSuccess;}
    static double elapsed_seconds(const GizmoGpuEvent &start, const GizmoGpuEvent &stop) {
        float ms = 0; return (hipEventElapsedTime(&ms, start.event, stop.event) == hipSuccess) ? 1.0e-3 * ms : -1.0;
    }
#else
    int create() {return 0;}
    int record(const Kokkos::DefaultExecutionSpace &) {return 0;}
    int query() const {return GIZMO_GPU_EVENT_COMPLETE;}
    int synchronize() const {return 0;}
    void destroy() {}
    int create_timed() {return 0;}
    static int error_pending() {return 0;}
    static double elapsed_seconds(const GizmoGpuEvent &, const GizmoGpuEvent &) {return 0.0;}
#endif
};

/* OUTPUT_TIMING_BREAKDOWN (system/timing_breakdown.cc) times each device kernel with a pair of timed events in the
 * queue of the instance that ran it.  The default instance is known to it; any other instance a module creates is
 * registered here when it is made, or its kernels are counted but not timed. */
void timing_breakdown_register_instance(const Kokkos::DefaultExecutionSpace &space);   /* a no-op without the flag */


#endif /* GIZMO_GPU_DISPATCH_TEMPLATES_H */
