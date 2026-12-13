/* Nuclear reaction network driver, initialization, and EOS coupling for GIZMO.
   Follows the cooling gather-dispatch-scatter pattern for GPU compatibility.
   All per-particle work operates on compact arrays — never touches P[]/CellP[] globals.

   Contents:
     - InitNuclearNetwork(): one-time setup (called from begrun.cc)
     - nuclear_parent_routine(): main driver (called from run.cc)
     - CallNuclearNetwork(): dispatcher to selected solver
     - nuclear_compute_ye_abar(): composition -> Ye, Abar
     - nuclear_update_ye_abar(): write Ye/Abar to cell data
     - nuclear_fixup_mass_fractions(): post-hydro clamp+renormalize
*/

#include <mpi.h>
#include <cstdio>
#include <cmath>
#include <cstring>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <Kokkos_Core.hpp>

/* GPU All mirror: per-TU managed pointer to shared UVM allocation. */
#include "../declarations/gpu_all_mirror.h"

#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../core/timestep_functions.h"
#include "nuclear.h"

#include "../declarations/gpu_numeric_macros.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../system/gpu_particles_arena.h"

/* Header-only device-callable physics — same pattern as cooling/cooling_functions.h.
   Each TU including this header gets its own KOKKOS_INLINE_FUNCTION copies; no
   cross-TU device-call linking and no Makefile-level GPU/CPU split needed. */
#include "nuclear_physics_functions.h"

#ifdef NUCLEAR_NETWORK


/* Update Ye and Abar in compact cell data from network output. */
KOKKOS_FUNCTION void nuclear_update_ye_abar(int j, const struct nuclear_output *out,
                            struct particle_data *pp, struct gas_cell_data *cell)
{
#ifdef EOS_CARRIES_YE
    cell[j].Ye = out->Ye;
#endif
#ifdef EOS_CARRIES_ABAR
    cell[j].Abar = out->Abar;
#endif
}


/* =========================================================================
   Initialization (called once from core/begrun.cc)
   ========================================================================= */
void InitNuclearNetwork(void)
{
    if (ThisTask == 0) {
        printf("Initializing nuclear reaction network (solver=%d, nspecies=%d)\n",
               NUCLEAR_NETWORK_SOLVER, NUM_NUCLEAR_SPECIES);
    }
    /* set defaults for parameters not specified in the paramfile */
    if (All.NuclearBurningFloor_T <= 0) All.NuclearBurningFloor_T = 1.0e8;
    if (All.NuclearNSE_T_threshold <= 0) All.NuclearNSE_T_threshold = 6.0e9;

#if !defined(NUCLEAR_NETWORK_SOLVER) || (NUCLEAR_NETWORK_SOLVER == 0)
    if (ThisTask == 0) {
        printf("  Built-in aprox13 alpha-chain (%d species)\n", NUM_NUCLEAR_SPECIES);
        printf("  T_burn_floor = %.2e K, T_NSE = %.2e K\n",
               All.NuclearBurningFloor_T, All.NuclearNSE_T_threshold);
    }
#elif (NUCLEAR_NETWORK_SOLVER == 1)
    nuclear_skynet_init();
#elif (NUCLEAR_NETWORK_SOLVER == 2)
    nuclear_torch_init();
#endif

    MPI_Barrier(MPI_COMM_WORLD);
    if (ThisTask == 0) printf("Nuclear network initialization complete.\n");
}


/* =========================================================================
   CallNuclearNetwork — dispatch to the selected solver.
   The built-in solver has no global state; solver 1 runs on the host, serialised by its wrapper.
   ========================================================================= */
NUCLEAR_NETWORK_CALLABLE int CallNuclearNetwork(const struct nuclear_input *in, struct nuclear_output *out)
{
    memset(out, 0, sizeof(*out));
#if !defined(NUCLEAR_NETWORK_SOLVER) || (NUCLEAR_NETWORK_SOLVER == 0)
    return nuclear_aprox13_solve(in, out);
#elif (NUCLEAR_NETWORK_SOLVER == 1)
    return nuclear_skynet_solve(in, out);
#elif (NUCLEAR_NETWORK_SOLVER == 2)
    return nuclear_torch_solve(in, out);
#else
    return -1;
#endif
}


/* =========================================================================
   Pack / unpack helpers for the gather-dispatch-scatter pattern.
   These operate only on compact_P[j] / compact_Cell[j].
   ========================================================================= */
KOKKOS_FUNCTION static inline struct nuclear_input pack_nuclear_input(int j,
        struct particle_data *pp, struct gas_cell_data *cell)
{
    struct nuclear_input in;
    in.rho = cell[j].Density * All.cf_a3inv;
    in.T   = cell[j].Temperature;
    in.dt  = get_particle_timestep_in_physical(j, pp);
#ifdef EOS_CARRIES_YE
    in.Ye  = cell[j].Ye;
#else
    in.Ye  = 0.5;
#endif
    for (int k = 0; k < NUM_NUCLEAR_SPECIES; k++) {
        in.X[k] = pp[j].Metallicity[NUCLEAR_SPECIES_OFFSET_IN_METALLICITY + k];
    }
    return in;
}

KOKKOS_FUNCTION static inline void unpack_nuclear_output(int j, const struct nuclear_output *out,
        struct particle_data *pp, struct gas_cell_data *cell)
{
    for (int k = 0; k < NUM_NUCLEAR_SPECIES; k++) {
        pp[j].Metallicity[NUCLEAR_SPECIES_OFFSET_IN_METALLICITY + k] = out->X[k];
    }
    nuclear_update_ye_abar(j, out, pp, cell);
    if (out->de != 0.0) {
        double u_current = DMAX(cell[j].InternalEnergy, All.MinEgySpec);
        double de_max = 0.25 * u_current;
        double de_apply = out->de;
        if (de_apply > de_max) de_apply = de_max;
        if (de_apply < -0.9 * u_current) de_apply = -0.9 * u_current;
        cell[j].InternalEnergy     += de_apply;
        cell[j].InternalEnergyPred += de_apply;
        cell[j].InternalEnergy      = DMAX(cell[j].InternalEnergy, All.MinEgySpec);
        cell[j].InternalEnergyPred  = DMAX(cell[j].InternalEnergyPred, All.MinEgySpec);
    }
    cell[j].NuclearEnergyGenerationRate = out->edot;
    cell[j].NuclearBurningTimescale     = out->burning_timescale;
#ifdef NUCLEAR_NETWORK_NEUTRINOS
    for (int f = 0; f < 3; f++) {
        cell[j].NeutrinoLuminosity[f] = out->nu_lum[f];
        cell[j].NeutrinoMeanEnergy[f] = out->nu_emean[f];
    }
#endif
}


/* =========================================================================
   nuclear_fixup_mass_fractions — clamp negatives and renormalize.
   Can operate on compact arrays (pp[j]) or global P[j].
   ========================================================================= */
KOKKOS_FUNCTION void nuclear_fixup_mass_fractions(int j, struct particle_data *pp, struct gas_cell_data *cell)
{
    double sum = 0;
    for (int k = 0; k < NUM_NUCLEAR_SPECIES; k++) {
        double Xk = pp[j].Metallicity[NUCLEAR_SPECIES_OFFSET_IN_METALLICITY + k];
        if (Xk < 0) Xk = 0;
        if (Xk > 1) Xk = 1;
        pp[j].Metallicity[NUCLEAR_SPECIES_OFFSET_IN_METALLICITY + k] = Xk;
        sum += Xk;
    }
    if (sum > 0 && sum != 1.0) {
        double inv_sum = 1.0 / sum;
        for (int k = 0; k < NUM_NUCLEAR_SPECIES; k++) {
            pp[j].Metallicity[NUCLEAR_SPECIES_OFFSET_IN_METALLICITY + k] *= inv_sum;
        }
    }
}


#if !defined(CHIMES) && (!defined(NUCLEAR_NETWORK_SOLVER) || (NUCLEAR_NETWORK_SOLVER == 0))
#ifndef GPU_NUCLEAR_IN_PLACE_BATCH_CELLS
#define GPU_NUCLEAR_IN_PLACE_BATCH_CELLS 32768
#endif
#if GPU_NUCLEAR_IN_PLACE_BATCH_CELLS <= 0
#error "GPU_NUCLEAR_IN_PLACE_BATCH_CELLS must be a positive number of cells"
#endif
static int *g_nuclear_map_buf = NULL;
static size_t g_nuclear_map_cap = 0;
#endif

void nuclear_gpu_buffers_release(void)
{
#if !defined(CHIMES) && (!defined(NUCLEAR_NETWORK_SOLVER) || (NUCLEAR_NETWORK_SOLVER == 0))
    if (g_nuclear_map_buf) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_nuclear_map_buf);
        g_nuclear_map_buf = NULL;
        g_nuclear_map_cap = 0;
    }
#endif
}

/* =========================================================================
   nuclear_parent_routine — main driver, called from core/run.cc.
   Gather-dispatch-scatter pattern identical to cooling_parent_routine.
   ========================================================================= */
void nuclear_parent_routine(void)
{
    PRINT_STATUS("Nuclear burning update");

    /* Step 1: determine active gas particles eligible for burning */
    const double T_threshold = (All.NuclearBurningFloor_T > 0) ? All.NuclearBurningFloor_T : 1.0e8;
    std::vector<int> burn_indices;
    const size_t n_act_all = ActiveParticleList.size();
#ifdef _OPENMP
    if (n_act_all >= 8192) {
        const int nthr = omp_get_max_threads();
        std::vector<size_t> thr_cnt;
        try {
            burn_indices.resize(n_act_all);
            thr_cnt.assign((size_t) nthr, 0);
        } catch (const std::bad_alloc &) {
            gizmo_request_controlled_stop(7720, "nuclear burning: failed to allocate burn_indices",
                                          __FILE__, __LINE__, __FUNCTION__);
            return;
        }
        int *bi_ptr = burn_indices.data();
        const int *act_ptr = ActiveParticleList.data();
#pragma omp parallel for schedule(static, 1) num_threads(nthr)
        for (int t = 0; t < nthr; t++) {
            const size_t b0 = (n_act_all * (size_t) t) / (size_t) nthr;
            const size_t b1 = (n_act_all * (size_t) (t + 1)) / (size_t) nthr;
            size_t w = 0;
            for (size_t k = b0; k < b1; k++) {
                const int i = act_ptr[k];
                if (P[i].Type != 0 || P[i].Mass <= 0) continue;
                if (CellP[i].Temperature < T_threshold) continue;
                bi_ptr[b0 + w++] = i;
            }
            thr_cnt[(size_t) t] = w;
        }
        size_t tot = 0;
        for (int t = 0; t < nthr; t++) {
            const size_t b0 = (n_act_all * (size_t) t) / (size_t) nthr;
            const size_t w = thr_cnt[(size_t) t];
            if (w > 0 && tot != b0) {
                memmove(bi_ptr + tot, bi_ptr + b0, w * sizeof(int));
            }
            tot += w;
        }
        burn_indices.resize(tot);
    } else
#endif
    {
        try {
            burn_indices.reserve(n_act_all);
        } catch (const std::bad_alloc &) {
            gizmo_request_controlled_stop(7720, "nuclear burning: failed to reserve burn_indices",
                                          __FILE__, __LINE__, __FUNCTION__);
            return;
        }
        for (int i : ActiveParticleList) {
            if (P[i].Type != 0 || P[i].Mass <= 0) continue;
            if (CellP[i].Temperature < T_threshold) continue;
            burn_indices.push_back(i);
        }
    }
    int N_active = (int) burn_indices.size();
    if (N_active == 0) return;

    /* Steps 2-4: Gather / Dispatch / Scatter — batched for GPU, same as cooling */
#if !defined(CHIMES) && (!defined(NUCLEAR_NETWORK_SOLVER) || (NUCLEAR_NETWORK_SOLVER == 0)) /* the external solvers are host libraries */
  if(gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, N_active)) {
    GIZMO_GPU_ENSURE_ALL_FRESH(); /* device nuclear network reads All mirrors; tiny-N CPU path reads host All directly */
    static const int GPU_BURN_STAGED_BATCH_SIZE = 32768;
    const int in_place = gizmo_particle_storage_device_reads_in_place();
    const int batch_limit = in_place ? GPU_NUCLEAR_IN_PLACE_BATCH_CELLS : GPU_BURN_STAGED_BATCH_SIZE;

    int batch_cap = (N_active < batch_limit) ? N_active : batch_limit;
    int *burn_map = NULL;
    struct particle_data *compact_P    = NULL;
    struct gas_cell_data *compact_Cell = NULL;
    int buffers_ready = 1;
    if(in_place) {
        if ((size_t) N_active > g_nuclear_map_cap) {
            Kokkos::fence();
            if (g_nuclear_map_buf) {
                Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_nuclear_map_buf);
                g_nuclear_map_buf = NULL;
                g_nuclear_map_cap = 0;
            }
            size_t want_cap = (size_t) N_active;
            int *nb = (int *) gizmo_gpu_alloc_shared(want_cap * sizeof(int), NULL);
            if (nb) {
                g_nuclear_map_buf = nb;
                g_nuclear_map_cap = want_cap;
            }
        }
        burn_map = g_nuclear_map_buf;
        if(burn_map) {memcpy(burn_map, burn_indices.data(), (size_t) N_active * sizeof(int));} else {buffers_ready = 0;}
    } else {
        compact_P    = (struct particle_data *) gizmo_gpu_alloc_shared((size_t) batch_cap * sizeof(struct particle_data), NULL);
        compact_Cell = (struct gas_cell_data *) gizmo_gpu_alloc_shared((size_t) batch_cap * sizeof(struct gas_cell_data), NULL);
        if(!compact_P || !compact_Cell) {buffers_ready = 0;}
    }
    if(!buffers_ready) {
        /* No batch buffers means this rank burns nothing this step. The count is
         * zeroed rather than returning, so the loop below runs zero batches and
         * any collective past it is still reached by every rank. */
        char msg[256];
        const size_t wanted = in_place ? ((size_t) N_active * sizeof(int))
                                       : ((size_t) batch_cap * (sizeof(struct particle_data) + sizeof(struct gas_cell_data)));
        snprintf(msg, sizeof(msg),
                 "nuclear burning: could not stage a batch of %d cells (%.1f MB); "
                 "no burning is applied on this rank",
                 batch_cap,
                 (double) wanted / (1024.0 * 1024.0));
        gizmo_request_controlled_stop(7720, msg, __FILE__, __LINE__, __FUNCTION__);
        N_active = 0;
    }

    for (int batch_start = 0; batch_start < N_active; batch_start += batch_limit) {
        int batch_n = N_active - batch_start;
        if (batch_n > batch_limit) batch_n = batch_limit;

        struct particle_data *kp = in_place ? P : compact_P;
        struct gas_cell_data *kc = in_place ? CellP : compact_Cell;
        const int *kmap = in_place ? burn_map + batch_start : NULL;

        if (!in_place) {
            /* Gather + fixup */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, batch_n))
#endif
            for (int j = 0; j < batch_n; j++) {
                const int i = burn_indices[batch_start + j];
                compact_P[j]    = P[i];
                compact_Cell[j] = CellP[i];
                nuclear_fixup_mass_fractions(j, compact_P, compact_Cell);
            }
        }

        /* GPU dispatch */
        gizmo_gpu_kernel_launch("nuclear_burn", batch_n, KOKKOS_LAMBDA(int jslot) {
            const int j = kmap ? kmap[jslot] : jslot;
            if (kmap) { nuclear_fixup_mass_fractions(j, kp, kc); }
            if (kp[j].Type != 0 || kc[j].Mass <= 0) return;
            struct nuclear_input  in  = pack_nuclear_input(j, kp, kc);
            if (in.dt <= 0) return;
            struct nuclear_output out;
            int ierr = CallNuclearNetwork(&in, &out);
            if (ierr == 0) { unpack_nuclear_output(j, &out, kp, kc); }
        }, batch_start);

        /* Scatter */
        if (!in_place) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, batch_n))
#endif
            for (int j = 0; j < batch_n; j++) {
                int i = burn_indices[batch_start + j];
                CellP[i] = compact_Cell[j];
                P[i]     = compact_P[j];
            }
        }
    }
    gpu_particles_arena_invalidate(); /* host P/CellP scattered or written in place; arena stale */

    if(compact_Cell) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(compact_Cell);}
    if(compact_P)    {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(compact_P);}

  } else
#endif
  { /* CPU path: in-place OpenMP-parallel dispatch (also used as fallback for small N on GPU builds) */
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int j = 0; j < N_active; j++) {
        const int i = burn_indices[j];
        nuclear_fixup_mass_fractions(i, P, CellP);
        if (P[i].Type != 0 || CellP[i].Mass <= 0) continue;
        struct nuclear_input  in  = pack_nuclear_input(i, P, CellP);
        if (in.dt <= 0) continue;
        struct nuclear_output out;
        int ierr = CallNuclearNetwork(&in, &out);
        if (ierr == 0) { unpack_nuclear_output(i, &out, P, CellP); }
    }
  } /* end CPU/GPU path selection */
}


/* Per-TU init function: sets this TU's All_ptr to the shared UVM allocation */

#endif /* NUCLEAR_NETWORK */
