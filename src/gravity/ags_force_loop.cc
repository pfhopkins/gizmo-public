/* gravity/ags_force_loop.cc — host hooks + ghost-writeback bundle +
 * toplevel AGSForce_calc() for AgsForceSpec.
 *
 * KOKKOS_INLINE_FUNCTION hooks (load_active, load_neighbor, pair_kernel,
 * zero_accum) and the inline pair body (ags_force_pair_kernel_body) live
 * in ags_force_loop.h so they inline from device kernels (Mode A) and
 * host walkers (Mode B). This TU carries the host-only
 * hooks, the generic ghost-writeback bundle (PARTICLE_ADD_VEC3 on
 * Vel/dp, PARTICLE_ADD on NInteractions, PARTICLE_MAX on wakeup), the
 * host-side wakeup pre-zero + arena invalidate that gives the generic
 * MAX op the same event semantics as the retired snapshot-based
 * ghost_writeback_agsforce, and the toplevel caller that builds the
 * MPI-collective global-union subgroup list (mirrors ags_density_loop.cc:828-865).
 *
 * Replaces gravity/ags_force_gpu.cc and the agsforce block in
 * mesh/ghost_writeback.cc (the latter retired in the cleanup commit).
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

#include "../declarations/gpu_all_mirror.h"     /* MUST precede allvars.h */
#include "../declarations/allvars.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../declarations/gpu_numeric_macros.h"
#include "../declarations/gpu_error_check.h"
#include "../core/proto.h"
#include "../core/timestep_functions.h"
#include "../mesh/kernel.h"                     /* MUST precede ags_force_loop.h */
#include "../mesh/ghost_writeback.h"
#include "../mesh/ghost_writeback_ops.h"
#include "../mesh/ghost_symlist_lifecycle.h"
#include "../system/gpu_particles_arena.h"
#include "../sidm/sidm_gpu_decls.h"

/* Flux helper templates are now included by ags_force_loop.h itself, so the
 * Spec header is self-sufficient (required because neighbor_loop_runner.cc
 * explicitly instantiates run_neighbor_loop_iterative<AgsForceSpec> and the
 * runner template body transitively references the flux helpers). */
#include "ags_force_loop.h"

#ifdef AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE

#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
/* Grain coagulation is claim-then-consume, like sink accretion: the force pass
 * records claims (merged home through the ghost writeback), and a second pass of
 * this Spec over the grains that claimed something moves the mass. The flag
 * selects that second pass; the list is filled by the first pass's writeback. */
static int              ags_force_coag_consume_pass = 0;
static std::vector<int> ags_force_coag_claimants;
#endif


/* ============================================================================
 * HOST HOOKS
 * ========================================================================== */

double AgsForceSpec::search_radius(const neighbor_loop_args& /*args*/,
                                    int /*active_slot*/, int i)
{
    /* The pair terms all vanish at r >= max(h_i,h_j), so the search radius is
     * the particle's own reach: the symmetric walk supplies the h_j > h_i side. */
    return (double)P[i].AGS_KernelRadius;
}

AgsForceSpec::CallScalars
AgsForceSpec::populate_call_scalars(const neighbor_loop_args& /*args*/)
{
    CallScalars scalars;
    scalars.common = nlr_common_scalars_from_all();
    for(int k = 0; k < TIMEBINS; k++) scalars.TimeBinActive[k] = TimeBinActive[k];
    scalars.rng_salt = AGS_FORCE_RNG_SALT;
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    scalars.this_task    = ThisTask;
    scalars.coag_consume = ags_force_coag_consume_pass;
#endif
    return scalars;
}

void AgsForceSpec::populate_device_context(const neighbor_loop_args& args,
                                            DeviceContext& ctx)
{
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
    ctx.cbe_rad_scratch=cbe_rad_packet_scratch_host();
    ctx.cbe_rad_scratch_capacity=cbe_rad_packet_scratch_capacity();
#endif

    /* Sticky single-int wakeup flag, lives across all subgroups of one
     * toplevel call. Lifecycle matches ags_density's need_wakeup_uvm. */
    ctx.need_wakeup_uvm = NULL;
#if defined(DM_SIDM)
#endif
    ctx.wakeup_dirty = wakeup_sidecar_device_view();   /* global UVM sidecar; kernel marks on wakeup */
    ctx.need_wakeup_uvm = (int *) gizmo_gpu_alloc_shared(sizeof(int), NULL);
    /* Zeroed the moment it exists: cleanup_device_context reads it on every exit
     * path, including the failure return below. */
    if(ctx.need_wakeup_uvm) { *ctx.need_wakeup_uvm = 0; }
    if(!ctx.need_wakeup_uvm || ctx.populate_failed) {
        ctx.populate_failed = 1;
        gizmo_request_controlled_stop(7723,
            "adaptive-softening forces: could not stage the wakeup flag; "
            "the forces are not computed",
            __FILE__, __LINE__, __FUNCTION__);
        return;
    }

    /* CBE gradients are persistent on P[i].Gradients_CBE_basis_moments and
     * ghost-transported naturally by standard P[] import — no scratch
     * pointer to plumb through the DeviceContext. */
    (void)args;
}

void AgsForceSpec::cleanup_device_context(const neighbor_loop_args& /*args*/,
                                           DeviceContext& ctx)
{
    if(ctx.need_wakeup_uvm) {
        if(*ctx.need_wakeup_uvm) NeedToWakeupParticles_local = 1;
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(ctx.need_wakeup_uvm);
        ctx.need_wakeup_uvm = nullptr;
    }
#if defined(DM_SIDM)
#endif
}

/* apply_active_writeback — verbatim translation of the i-side scatter at
 * gravity/ags_rkern.cc:278-336 (legacy AGSForce_calc body). Each block is
 * exactly the legacy block reformatted into Spec-hook form. */
void AgsForceSpec::apply_active_writeback(const neighbor_loop_args& /*args*/,
                                           int /*active_slot*/, int i,
                                           const AccumData& accum)
{
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    if(ags_force_coag_consume_pass) {
        /* The consume pass carries nothing but the absorbed mass. */
        if(P[i].Mass > 0 && accum.Grain_DeltaCoagMass > 0) {
            double M_old = (double)P[i].Mass;
            double M_new = M_old + accum.Grain_DeltaCoagMass;
            for(int s = 0; s < GRAIN_NUM_SPECIES; s++) {
                double M_species_s = M_old * (double)P[i].Composition[s]
                                     + accum.Grain_DeltaCoag_CompositionMass[s];
                if(M_species_s < 0) M_species_s = 0;
                P[i].Composition[s] = (MyFloat)(M_species_s / M_new);
            }
            P[i].Grain_Size = (MyFloat)((double)P[i].Grain_Size * pow(M_new / M_old, 1.0 / 3.0));
            P[i].Mass       = (MyDouble)M_new;
            host_walk_shadow_update_particle(i);
        }
        return;
    }
    /* Each claimant is listed once: this writeback runs serially and once per active (one pass, and a particle
       sits in one subgroup). Listing one twice would let it absorb the same grain twice in the consume pass. */
    static_assert(AgsForceSpec::max_iters == 1, "the coagulation claimant list assumes one writeback per active");
    static_assert(!nlr_spec_writeback_writes_only_own_particle_v<AgsForceSpec>,
                  "the coagulation claimant list is filled from a serial writeback");
    if(accum.Grain_CoagClaims > 0) { ags_force_coag_claimants.push_back(i); }
#endif
#ifdef AGS_ZETA_IN_FORCE
    /* ags_density stored the normalization for this step; this is the pair sum */
    P[i].AGS_zeta *= accum.AGS_zeta;
    host_walk_shadow_update_particle(i);
#endif
#if defined(DM_SIDM)
    for(int k = 0; k < 3; k++) {
        P[i].Vel[k] += accum.sidm_kick[k];
        P[i].dp[k]  += accum.sidm_kick[k] * P[i].Mass;
    }
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
    host_walk_shadow_update_particle(i);
#endif
    /* MIN-merge against the AGSForce_calc preamble seed
     * (P[i].dtime_sidm = 10*get_particle_timestep_in_physical(i)). */
    if(accum.dtime_sidm < P[i].dtime_sidm) P[i].dtime_sidm = accum.dtime_sidm;
    P[i].NInteractions += accum.si_count;
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7)
    if(P[i].Mass > 0) {
        if(accum.Grain_DeltaErosionFrac != 1.0 && accum.Grain_DeltaErosionFrac > 0.0) {
            P[i].Grain_Size = (MyFloat)((double)P[i].Grain_Size * accum.Grain_DeltaErosionFrac);
        }
    }
#endif
#ifdef DM_FUZZY
    for(int k = 0; k < 3; k++) P[i].GravAccel[k] += accum.acc[k];
    P[i].AGS_Dt_Numerical_QuantumPotential += accum.AGS_Dt_Numerical_QuantumPotential;
#if (DM_FUZZY > 0)
    P[i].AGS_Dt_Psi_Re   += accum.AGS_Dt_Psi_Re;
    P[i].AGS_Dt_Psi_Im   += accum.AGS_Dt_Psi_Im;
    P[i].AGS_Dt_Psi_Mass += accum.AGS_Dt_Psi_Mass;
#endif
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    if(accum.AGS_vsig > P[i].AGS_vsig) P[i].AGS_vsig = accum.AGS_vsig;
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH)
    if(CBE_INTEGRATOR_MASSIVE_DOES_TYPE(P[i].Type)) {
        for(int k1 = 0; k1 < CBE_INTEGRATOR_NBASIS; k1++) {
            for(int k2 = 0; k2 < CBE_INTEGRATOR_NMOMENTS; k2++) {
                P[i].CBE_basis_moments_dt[k1][k2]  += accum.CBE_basis_moments_dt[k1][k2];
                P[i].CBE_basis_out_rate_dt[k1][k2] += accum.CBE_basis_out_rate_dt[k1][k2];
            }
        }
#if defined(OUTPUT_ADDITIONAL_RUNINFO) || defined(CBE_INTEGRATOR_OUTPUT_MOREINFO)
        cbe_step_diagnostics_observe_face(accum.cbe_face_residual_max,
                                           accum.cbe_face_residual_sum,
                                           accum.cbe_bracket_fail_count);
        cbe_step_diagnostics_observe_recon(accum.cbe_recon_rho_clamp_count,
                                            accum.cbe_recon_S_clamp_count);
        cbe_step_diagnostics_observe_pairing_free_slot(accum.cbe_pairing_free_slot_count);
#if defined(CBE_INTEGRATOR_WITHGRADIENTS)
        cbe_step_diagnostics_observe_grad_nonfinite(accum.cbe_grad_nonfinite_count);
#endif
#endif
    }
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    if(CBE_INTEGRATOR_RAD_DOES_TYPE(P[i].Type)) {
        for(int kf=0;kf<N_RT_FREQ_BINS;kf++)
            for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++)
                for(int km=0;km<9;km++)
                    P[i].CBE_Rad_moments_dt[kf][kb][km] += accum.CBE_Rad_moments_dt[kf][kb][km];
#ifdef RT_INFRARED
        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) P[i].CBE_Rad_IR_S_dt[kb] += accum.CBE_Rad_IR_S_dt[kb];
#endif
    }
#endif
    (void)accum; (void)i;
}


/* ============================================================================
 * GHOST-WRITEBACK BUNDLE (generic ops; replaces the 164-line bespoke
 * ghost_writeback_{zero_,}agsforce in mesh/ghost_writeback.cc).
 *
 * Coverage:
 *   P[j].Vel             — DM_SIDM scatter kicks       (PARTICLE_ADD_VEC3)
 *   P[j].dp              — DM_SIDM scatter kicks       (PARTICLE_ADD_VEC3)
 *   P[j].NInteractions   — DM_SIDM scatter counter     (PARTICLE_ADD)
 *   P[j].wakeup          — DM_SIDM/CBE wakeup writes   (PARTICLE_MAX)
 *   P[j].Grain_CoagClaim — coagulation claims          (PARTICLE_MAX: one winner per grain)
 *   P[j].Grain_Size      — fragmentation/shattering    (PARTICLE_MUL: the factors compose)
 *
 * The coagulation consume pass has its own bundle: the winner clears the claim
 * and zeroes the absorbed grain's Mass and Grain_Size (PARTICLE_MIN to 0).
 *
 * The wakeup-event semantics needs a host-side pre-zero of ghost
 * P[j].wakeup BEFORE the bundle snapshot — see ghost_writeback_begin
 * below. Without that, an imported ghost wakeup ≥ what the pair body
 * writes would let the snapshot-diff op (post>snap) silently drop the
 * event, where legacy ghost_writeback_zero_agsforce + the post-kernel
 * `wakeup != 0` predicate would have sent it.
 * ========================================================================== */

GHOST_WRITEBACK_BUNDLE_BEGIN(ags_force)
#if defined(DM_SIDM)
    GHOST_WRITEBACK_PARTICLE_ADD_VEC3(Vel)
    GHOST_WRITEBACK_PARTICLE_ADD_VEC3(dp)
    GHOST_WRITEBACK_PARTICLE_ADD(NInteractions)
#endif
#if defined(DM_SIDM) || defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    GHOST_WRITEBACK_PARTICLE_MAX(wakeup)
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    GHOST_WRITEBACK_PARTICLE_MAX(Grain_CoagClaim)
#endif
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & (2|4))
    GHOST_WRITEBACK_PARTICLE_MUL(Grain_Size)
#endif
GHOST_WRITEBACK_BUNDLE_END(ags_force)

#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
GHOST_WRITEBACK_BUNDLE_BEGIN(ags_force_coag_consume)
    GHOST_WRITEBACK_PARTICLE_MIN(Grain_CoagClaim)
    GHOST_WRITEBACK_PARTICLE_MIN(Mass)
    GHOST_WRITEBACK_PARTICLE_MIN(Grain_Size)
GHOST_WRITEBACK_BUNDLE_END(ags_force_coag_consume)
#endif


/* ghost_write_detector_begin/end: runner default (loop_name = "ags_force"). */

static inline bool ags_use_device_prepass(int n)
{
    if(n <= 0 || gizmo_gpu_default_space_is_host() || !gizmo_particle_storage_device_reads_in_place()) {return false;}
    const struct global_data_all_processes *host_all = gizmo_host_all_ptr();
    const bool hbm_default =
        (host_all->GPUParticleLoopOffloadMinCount < 0 && host_all->GPUElementOffloadMinCount < 0 && n >= 64);
    return (gizmo_particle_storage_is_device_resident() && hbm_default)
        || (gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long)n) != 0);
}

void AgsForceSpec::ghost_writeback_begin(const neighbor_loop_args& args,
                                           const NeighborLoopPlan& /*plan*/)
{
    (void)args;   /* may be unused depending on physics flags below */
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    if(ags_force_coag_consume_pass) {
        ghost_writeback_begin_bundle(ags_force_coag_consume_ghost_writeback_bundle_ptr());
        return;
    }
#endif
#if defined(DM_SIDM) || defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    /* Pre-zero ghost P[j].wakeup BEFORE the bundle snapshot. Restores the
     * event semantics of the retired ghost_writeback_zero_agsforce: any
     * nonzero wakeup written by the pair body to an imported ghost ships
     * home regardless of whether the home rank's wakeup is already higher
     * (home then MAX-merges, so a no-op home update is fine; the missing
     * case was a kernel write that didn't trip post>snap because the
     * ghost was imported with an already-larger wakeup). */
    int num_ghosts = ghost_get_num_ghosts();
    int num_local  = ghost_get_num_local();
    if(num_ghosts > 0) {
        bool zeroed_on_device = false;
        if(ags_use_device_prepass(num_ghosts)) {
            struct particle_data *kp = P;
            const int base = num_local;
            const Kokkos::DefaultExecutionSpace exec;
            try {
                GIZMO_GPU_ENSURE_ALL_FRESH();
                Kokkos::parallel_for("ags_force_zero_ghost_wakeup",
                    Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::IndexType<int>>(exec, 0, num_ghosts),
                    KOKKOS_LAMBDA(const int g) { kp[base + g].wakeup = 0; });
                exec.fence("ags_force_zero_ghost_wakeup");
                if(gizmo_gpu_check_last_error("ags_force_zero_ghost_wakeup", num_ghosts, 0) == 0) {
                    zeroed_on_device = true;
                }
            } catch(...) {
                try { exec.fence("ags_force_zero_ghost_wakeup_err"); }
                catch(...) {
                    gizmo_fatal_hard_exit_reviewed(7711, "ags_force_zero_ghost_wakeup: recovery fence failed",
                                                   __FILE__, __LINE__, __FUNCTION__);
                }
                zeroed_on_device = false;
            }
        }
        if(!zeroed_on_device) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)num_ghosts))
#endif
            for(int g = 0; g < num_ghosts; g++) {
                P[num_local + g].wakeup = 0;
            }
        }
    }
    /* Host/device mutated ghost particles; force the next arena acquire to re-
     * stage P. Mirrors the legacy invalidate at the end of
     * the retired ghost_writeback_zero_agsforce path (now deleted). */
    gpu_particles_arena_invalidate();
#endif
    /* CBE gradients are persistent on P[i].Gradients_CBE_basis_moments,
     * so the standard P[] ghost import (driven by the runner's ghost
     * lifecycle, not this hook) carries them onto ghost slots
     * automatically. No custom CBE import call lives here under the v5
     * corrective architecture. */
    ghost_writeback_begin_bundle(ags_force_ghost_writeback_bundle_ptr());
}

void AgsForceSpec::ghost_writeback_end(const neighbor_loop_args& /*args*/,
                                         const NeighborLoopPlan& /*plan*/)
{
#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    if(ags_force_coag_consume_pass) {
        ghost_writeback_end_bundle(ags_force_coag_consume_ghost_writeback_bundle_ptr());
        return;
    }
#endif
    ghost_writeback_end_bundle(ags_force_ghost_writeback_bundle_ptr());
}


/* Partition `candidates` by neighbour type mask (same rule as legacy gravity/ags_rkern.cc:224-234),
 * keeping only AGS-force actives when `only_ags_actives` is set. The global presence of each mask is
 * a collective, so every rank gets the same subgroup list, and an empty list on every rank means no
 * call at all. */
template <typename Container>
static void ags_force_partition_of(const Container &candidates, int only_ags_actives, AgsForcePartition &part)
{
    std::map<int, std::vector<int>> by_mask;
    uint64_t local_presence = 0;
    const int n_cand = (int)candidates.size();
#ifdef _OPENMP
    if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)n_cand)) {
        const int nthr = omp_get_max_threads();
        std::vector<std::vector<int>> t_buckets((size_t)nthr * 64u);
        std::vector<uint64_t> t_mask((size_t)nthr, 0ULL);
#pragma omp parallel num_threads(nthr)
        {
            const int tid = omp_get_thread_num();
            uint64_t lm = 0ULL;
            auto *tb = &t_buckets[(size_t)tid * 64u];
#pragma omp for schedule(static)
            for(int k = 0; k < n_cand; k++) {
                const int i = candidates[(size_t)k];
                if(!only_ags_actives || AGSForce_isactive(i)) {
                    const int bm = ags_gravity_kernel_shared_BITFLAG(P[i].Type);
                    if(bm > 0 && bm < 64) {
                        tb[bm].push_back(i);
                        lm |= (1ULL << bm);
                    }
                }
            }
            t_mask[(size_t)tid] = lm;
        }
        for(int t = 0; t < nthr; t++) { local_presence |= t_mask[(size_t)t]; }
        for(int bm = 1; bm < 64; bm++) {
            if(!(local_presence & (1ULL << bm))) continue;
            size_t tot = 0;
            for(int t = 0; t < nthr; t++) { tot += t_buckets[(size_t)t * 64u + (size_t)bm].size(); }
            auto &dst = by_mask[bm];
            dst.reserve(tot);
            for(int t = 0; t < nthr; t++) {
                const auto &src = t_buckets[(size_t)t * 64u + (size_t)bm];
                dst.insert(dst.end(), src.begin(), src.end());
            }
        }
    } else
#endif
    {
        for(int i : candidates) {
            if(!only_ags_actives || AGSForce_isactive(i)) {
                const int bm = ags_gravity_kernel_shared_BITFLAG(P[i].Type);
                if(bm > 0 && bm < 64) {
                    by_mask[bm].push_back(i);
                    local_presence |= (1ULL << bm);
                }
            }
        }
    }
    uint64_t global_presence = local_presence;
    if(NTask > 1) {
        MPI_Allreduce(&local_presence, &global_presence, 1, MPI_UINT64_T, MPI_BOR, MPI_COMM_WORLD);
    }
    part.masks.clear();
    part.actives.clear();
    for(int bm = 1; bm < 64; bm++) {
        if(!(global_presence & (1ULL << bm))) continue;
        part.masks.push_back((unsigned int)bm);
        auto it = by_mask.find(bm);
        part.actives.push_back((it != by_mask.end()) ? std::move(it->second) : std::vector<int>());
    }
}

void ags_force_partition_actives(AgsForcePartition &part)
{
    ags_force_partition_of(ActiveParticleList, 1, part);
}

/* One runner call over a partition. ALL ranks enter with the same subgroup ordering; a rank with no
 * actives for a mask contributes an empty entry (collective-symmetry filler). `via_corridor`: the CBE
 * neighbour corridor supplies the lists and owns the ghost pool for this call. */
static void ags_force_run_partition(AgsForcePartition &part, int via_corridor)
{
    std::vector<NlrSubgroup> subgroups;
    std::vector<int> active_list_concat;
    for(size_t s = 0; s < part.masks.size(); s++) {
        NlrSubgroup sg{};
        sg.j_type_bitmask   = part.masks[s];
        sg.num_active_local = (int)part.actives[s].size();
        sg.active_indices   = (sg.num_active_local > 0) ? part.actives[s].data() : nullptr;
#ifdef CBE_NEIGHBOUR_CORRIDOR
        if(via_corridor) {sg.external_csr = cbe_corridor_list((int)s);}
#endif
        subgroups.push_back(sg);
        /* Concatenated active list across subgroups (runner's union view). */
        active_list_concat.insert(active_list_concat.end(), part.actives[s].begin(), part.actives[s].end());
    }
    const int total_active_local = (int)active_list_concat.size();

    /* CBE gradients (when CBE_INTEGRATOR_WITHGRADIENTS is on) are refreshed
     * pre-force by CBEGrad_gradient_calc() (called from core/accel.cc
     * before this toplevel), with persistent storage on
     * P[i].Gradients_CBE_basis_moments. AGSForce_calc itself owns no
     * gradient scratch; the flux body reads the persistent field via
     * load_active's by-value snapshot (i side) and direct P[j] access
     * (j side, naturally ghost-imported). */
    AgsForceSpec::Aux aux{};

    neighbor_loop_args_iterative args{};
    static_cast<neighbor_loop_args&>(args) = nlr_default_args();
    args.P                   = P;
    args.CellP               = (All.TotN_gas > 0) ? CellP : nullptr;
    args.num_total           = NumPart;
    args.active_list         = (total_active_local > 0)
                               ? active_list_concat.data() : nullptr;
    args.num_active          = total_active_local;
    args.aux                 = &aux;
#ifdef CBE_INTEGRATOR_RAD_OWN_MESH
    args.extra_ghost_record  = cbe_rad_scratch_record_ptr();
#endif
    args.num_subgroups       = (int)subgroups.size();
    args.subgroups           = subgroups.data();
    args.ghost_safety_factor = gizmo_ghost_safety_factor();
#ifdef CBE_NEIGHBOUR_CORRIDOR
    if(via_corridor && cbe_corridor_serves()) {args.dispatch_override = cbe_corridor_mode();}
#endif
    (void)via_corridor;

    run_neighbor_loop_iterative<AgsForceSpec>(args);
}


/* ============================================================================
 * TOPLEVEL CALLER — AGSForce_calc()
 *
 * Replaces the body that used to live in gravity/ags_rkern.cc:204-350.
 * Builds the MPI-collective global-union subgroup partition by Allreduce-BOR
 * of local bitmask presence, mirroring gravity/ags_density_loop.cc:828-865.
 * All ranks enter run_neighbor_loop_iterative<AgsForceSpec> with the SAME
 * subgroup list ordering; ranks with no actives for a bm contribute an
 * empty subgroup entry (num_active_local=0, active_indices=nullptr) so
 * the collective is symmetric.
 *
 * Iterative-shaped wrapper (max_iters=1, after_iter always Converged) is
 * a fit-the-runner pattern; physics is single-pass per subgroup. Same
 * idiom mechfb / radfb_rp / dm_dispersion use.
 * ========================================================================== */

#if defined(DM_SIDM)
KOKKOS_INLINE_FUNCTION
static int ags_force_isactive_P(int i, const struct particle_data *kp)
{
    if(kp[i].TimeBin < 0) return 0;
    if((1 << kp[i].Type) & (DM_SIDM)) return 1;
#if defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    if(CBE_INTEGRATOR_MASSIVE_DOES_TYPE(kp[i].Type) || CBE_INTEGRATOR_RAD_DOES_TYPE(kp[i].Type)) return 1;
#elif defined(DM_FUZZY)
    if(kp[i].Type == 1) return 1;
#endif
    return 0;
}
#endif

void AGSForce_calc(void)
{
    cpu_charge(CPU_MISC, measure_time());
    double t00_truestart = my_second(); double child0_span = CPU_ChildCharged;
    PRINT_STATUS(" ..entering AGS-Force calculation [as hydro loop for non-gas elements]\n");

    double timecomp = 0, timecomm = 0, timewait = 0;
    double t0 = my_second(); const double child0_timecomp = CPU_ChildCharged;

    /* SIDM preamble (legacy gravity/ags_rkern.cc:209-211): seed
     * P[i].dtime_sidm with 10*dt so the in-loop MIN reduce pulls it down
     * only on real scatter events. zero_accum uses MAX_REAL_NUMBER as the
     * MIN-merge sentinel; apply_active_writeback MIN-applies accum into
     * the seeded P[i].dtime_sidm. */
#if defined(DM_SIDM)
    {
        const int n_act_sidm = (int)ActiveParticleList.size();
        bool sidm_seeded_gpu = false;
        if(ags_use_device_prepass(n_act_sidm)) {
            int *d_act = (int *)gizmo_gpu_alloc_device((size_t)n_act_sidm * sizeof(int), "ags_sidm_seed_act");
            if(d_act) {
                struct particle_data *kp = P;
                const Kokkos::DefaultExecutionSpace exec;
                using Mem = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
                try {
                    GIZMO_GPU_ENSURE_ALL_FRESH();
                    Kokkos::deep_copy(exec,
                        Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Mem>(d_act, (size_t)n_act_sidm),
                        Kokkos::View<const int*, Kokkos::HostSpace, Mem>(ActiveParticleList.data(), (size_t)n_act_sidm));
                    Kokkos::parallel_for("ags_force_seed_dtime_sidm",
                        Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::IndexType<int>>(exec, 0, n_act_sidm),
                        KOKKOS_LAMBDA(const int k) {
                            const int i = d_act[k];
                            if(ags_force_isactive_P(i, kp)) {
                                kp[i].dtime_sidm = 10. * get_particle_timestep_in_physical(i, kp);
                            }
                        });
                    exec.fence("ags_force_seed_dtime_sidm");
                    if(gizmo_gpu_check_last_error("ags_force_seed_dtime_sidm", n_act_sidm, 0) == 0) {
                        sidm_seeded_gpu = true;
                    }
                } catch(...) {
                    try { exec.fence("ags_force_seed_dtime_sidm_err"); }
                    catch(...) {
                        gizmo_fatal_hard_exit_reviewed(7711, "ags_force_seed_dtime_sidm: recovery fence failed",
                                                       __FILE__, __LINE__, __FUNCTION__);
                    }
                    sidm_seeded_gpu = false;
                }
                gizmo_gpu_free_device(d_act);
            }
        }
        if(!sidm_seeded_gpu) {
            const int *act_ptr = ActiveParticleList.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)n_act_sidm))
#endif
            for(int k = 0; k < n_act_sidm; k++) {
                const int i = act_ptr[k];
                if(AGSForce_isactive(i)) {
                    P[i].dtime_sidm = 10. * get_particle_timestep_in_physical(i, P);
                }
            }
        }
    }
#endif

    /* The step's subgroup partition (ags_force_partition_actives): under the
     * CBE neighbour corridor its partition, shared with CBEGrad; else this
     * call's own. */
#ifdef CBE_NEIGHBOUR_CORRIDOR
    AgsForcePartition &part = cbe_corridor_partition();
#else
    AgsForcePartition part;
    ags_force_partition_actives(part);
#endif

    /* Zero per-call i-side ASSIGN-mode accumulators on local actives
     * (legacy gravity/ags_rkern.cc:236-256). These match OUTPUT fields the
     * pair body writes via ASSIGN, not via ACCUM_ADD — they MUST be zeroed
     * before the kernel so the post-kernel scatter is well-defined. */
#if defined(DM_FUZZY) || defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
    for(const std::vector<int> &acts : part.actives) {
        const int n_sub = (int)acts.size();
        if(n_sub <= 0) {continue;}
        bool prezero_gpu = false;
        if(ags_use_device_prepass(n_sub)) {
            int *d_sub = (int *)gizmo_gpu_alloc_device((size_t)n_sub * sizeof(int), "ags_prezero_idx");
            if(d_sub) {
                struct particle_data *kp = P;
                const Kokkos::DefaultExecutionSpace exec;
                using Mem = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
                try {
                    GIZMO_GPU_ENSURE_ALL_FRESH();
                    Kokkos::deep_copy(exec,
                        Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Mem>(d_sub, (size_t)n_sub),
                        Kokkos::View<const int*, Kokkos::HostSpace, Mem>(acts.data(), (size_t)n_sub));
                    Kokkos::parallel_for("ags_force_prezero_actives",
                        Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace, Kokkos::IndexType<int>>(exec, 0, n_sub),
                        KOKKOS_LAMBDA(const int s) {
                            const int ii = d_sub[s];
#ifdef DM_FUZZY
                            kp[ii].AGS_Dt_Numerical_QuantumPotential = 0;
#if (DM_FUZZY > 0)
                            kp[ii].AGS_Dt_Psi_Re = kp[ii].AGS_Dt_Psi_Im = kp[ii].AGS_Dt_Psi_Mass = 0;
#endif
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
                            kp[ii].AGS_vsig = 0;
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH)
                            if(CBE_INTEGRATOR_MASSIVE_DOES_TYPE(kp[ii].Type)) {
                                for(int k1 = 0; k1 < CBE_INTEGRATOR_NBASIS; k1++) {
                                    for(int k2 = 0; k2 < CBE_INTEGRATOR_NMOMENTS; k2++) {
                                        kp[ii].CBE_basis_moments_dt[k1][k2]  = 0;
                                        kp[ii].CBE_basis_out_rate_dt[k1][k2] = 0;
                                    }
                                }
                            }
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
                            if(CBE_INTEGRATOR_RAD_DOES_TYPE(kp[ii].Type)) {
                                for(int kf=0;kf<N_RT_FREQ_BINS;kf++)
                                    for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
                                        for(int km=0;km<9;km++) kp[ii].CBE_Rad_moments_dt[kf][kb][km] = 0;
#ifdef RT_INFRARED
                                        if(kf == RT_FREQ_BIN_INFRARED) kp[ii].CBE_Rad_IR_S_dt[kb] = 0;
#endif
                                    }
                            }
#endif
                            (void)ii;
                        });
                    exec.fence("ags_force_prezero_actives");
                    if(gizmo_gpu_check_last_error("ags_force_prezero_actives", n_sub, 0) == 0) {
                        prezero_gpu = true;
                    }
                } catch(...) {
                    try { exec.fence("ags_force_prezero_actives_err"); }
                    catch(...) {
                        gizmo_fatal_hard_exit_reviewed(7711, "ags_force_prezero_actives: recovery fence failed",
                                                       __FILE__, __LINE__, __FUNCTION__);
                    }
                    prezero_gpu = false;
                }
                gizmo_gpu_free_device(d_sub);
            }
        }
        if(!prezero_gpu) {
            const int *sub_ptr = acts.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)n_sub))
#endif
            for(int s = 0; s < n_sub; s++) {
                const int ii = sub_ptr[s];
#ifdef DM_FUZZY
                P[ii].AGS_Dt_Numerical_QuantumPotential = 0;
#if (DM_FUZZY > 0)
                P[ii].AGS_Dt_Psi_Re = P[ii].AGS_Dt_Psi_Im = P[ii].AGS_Dt_Psi_Mass = 0;
#endif
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH) || defined(CBE_INTEGRATOR_RAD_OWN_MESH)
                P[ii].AGS_vsig = 0;
#endif
#if defined(CBE_INTEGRATOR_OWN_MESH)
                if(CBE_INTEGRATOR_MASSIVE_DOES_TYPE(P[ii].Type)) {
                    for(int k1 = 0; k1 < CBE_INTEGRATOR_NBASIS; k1++) {
                        for(int k2 = 0; k2 < CBE_INTEGRATOR_NMOMENTS; k2++) {
                            P[ii].CBE_basis_moments_dt[k1][k2]  = 0;
                            P[ii].CBE_basis_out_rate_dt[k1][k2] = 0;
                        }
                    }
                }
#endif
#if defined(CBE_INTEGRATOR_RAD_OWN_MESH)
                if(CBE_INTEGRATOR_RAD_DOES_TYPE(P[ii].Type)) {
                    for(int kf=0;kf<N_RT_FREQ_BINS;kf++)
                        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) {
                            for(int km=0;km<9;km++) P[ii].CBE_Rad_moments_dt[kf][kb][km] = 0;
#ifdef RT_INFRARED
                            if(kf == RT_FREQ_BIN_INFRARED) P[ii].CBE_Rad_IR_S_dt[kb] = 0;
#endif
                        }
                }
#endif
                (void)ii;
            }
        }
    }
#endif

    if(part.masks.empty()) {
        /* No globally-active AGS particles anywhere. Skip the runner call. */
#ifdef CBE_NEIGHBOUR_CORRIDOR
        cbe_corridor_end();
#endif
        double t1 = my_second(); cpu_chain_sync(t1);
        cpu_charge(CPU_AGSDENSMISC, cpu_minus_children(timediff(t00_truestart, t1), child0_span));
        return;
    }

#ifdef CBE_NEIGHBOUR_CORRIDOR
    /* The corridor's ghosts now take the values just zeroed above, as an import
     * made here would have carried them. */
    cbe_corridor_refresh();
#endif

    /* The runner owns the ghost lifecycle (see ags_density), unless the CBE
     * corridor handed every subgroup its list: then the corridor imported the
     * pool and tears it down below. */
    ags_force_run_partition(part, 1);

#ifdef CBE_NEIGHBOUR_CORRIDOR
    cbe_corridor_end();   /* the corridor's span ends here: it tears down the ghost pool */
#else
    if(NTask > 1) ghost_exchange_cleanup();
#endif

#if defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 1)
    /* Coagulation consume pass, over the grains that made a claim: a fresh call, so its ghost import
     * carries the claims as merged home. Every rank takes part or none does (the partition's presence
     * reduction), and a rank with no claimants enters with empty subgroups. */
    {
        AgsForcePartition coag_part;
        ags_force_partition_of(ags_force_coag_claimants, 0, coag_part);
        if(!coag_part.masks.empty()) {
            ags_force_coag_consume_pass = 1;
            ags_force_run_partition(coag_part, 0);
            if(NTask > 1) ghost_exchange_cleanup();
            ags_force_coag_consume_pass = 0;
        }
        ags_force_coag_claimants.clear();
    }
#endif
    timecomp += cpu_minus_children(timediff(t0, my_second()), child0_timecomp);
    cpu_charge(CPU_AGSDENSCOMPUTE, timecomp);   /* when the span ends, so it takes that span's device events */

    /* Apply massive-CBE mass closure only to the active types carrying those moments. */
#ifdef CBE_INTEGRATOR_OWN_MESH
    std::vector<int> cbe_massive_actives;
    for(int i : ActiveParticleList) if(CBE_INTEGRATOR_MASSIVE_DOES_TYPE(P[i].Type)) cbe_massive_actives.push_back(i);
    cbe_postgravity_evaluate_gpu(P, cbe_massive_actives.data(), (int)cbe_massive_actives.size());
#endif

    double t1 = my_second(); cpu_chain_sync(t1);
    double timeall = cpu_minus_children(timediff(t00_truestart, t1), child0_span);
    cpu_charge(CPU_AGSDENSMISC, timeall - (timecomp + timewait + timecomm));   /* first: the span from t00_truestart is its own */
    cpu_charge(CPU_AGSDENSWAIT, timewait);
    cpu_charge(CPU_AGSDENSCOMM, timecomm);
}


/* Explicit instantiation lives in mesh/neighbor_loop_runner.cc alongside
 * the template definition (per project convention — see the explicit-
 * instantiation block near the end of that file). */

#endif /* AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE */
