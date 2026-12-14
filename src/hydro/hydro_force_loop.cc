/* hydro/hydro_force_loop.cc — host hooks + toplevel for HydroForceSpec.
 *
 * Ports the legacy GPU walker hydro_evaluate_gpu (hydro/density_gpu.cc,
 * still alive for core/transport_subcycle.cc) to the runner Spec contract,
 * plus rewrites the toplevel hydro_force() (formerly in
 * hydro/hydro_toplevel.cc) to dispatch via run_neighbor_loop<HydroForceSpec>.
 * Final consumer of the hydro corridor's shared symmetric gas topology
 * (see hydro_corridor.h).
 *
 * Owns:
 *   - GHOST_WRITEBACK_BUNDLE(hydro_force) manifest (PARTICLE_MAX(wakeup) +
 *     MFV GAS_ADD(dMass))
 *   - DeviceContext extension lifecycle (UVM int[TIMEBINS] for
 *     TimeBinActive, UVM int for need_wakeup)
 *   - Ghost lifecycle (ghost_writeback_begin pre-zeros ghost-region
 *     wakeup + MFV dMass before bundle snapshot; ghost_writeback_end
 *     calls bundle's reverse-comm; ghost_write_detector_begin/end forward
 *     to the mesh helpers)
 *   - apply_active_writeback (the body from the retired out2particle_hydra
 *     in hydro/hydro_toplevel.cc:115-295, with the MaxSignalVel floor
 *     restored via fmax(out->MaxSignalVel, effective_soundspeed()))
 *   - merge_accum (field-wise per #ifdef, mirroring the GradientsSpec pattern)
 *   - hydro_force() toplevel
 *
 * Written by Philip F. Hopkins (phopkins@caltech.edu) for GIZMO. */

#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <cmath>
#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"  /* MUST precede allvars.h: installs device-pass `#define All AllDeviceMirror` redirect before cell_data.h is parsed */
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../system/gpu_particles_arena.h"
#include "../mesh/kernel.h"                   /* MUST precede hydro_force_loop.h
                                                * — kernel.h has no include guards */
#include "../eos/eos_functions.h"
#ifdef RADTRANSFER
#include "../radiation/rt_functions.h"
#endif
#include "../core/predict_functions.h"
#include "../mesh/neighbor_loop_runner.h"
#include "../mesh/neighbor_list.h"            /* gizmo_sym_* globals */
#include "../mesh/ghost_symlist_lifecycle.h"  /* gizmo_hydro_cleanup_symlist_and_ghosts */
#include "../mesh/ghost_writeback.h"
#include "../mesh/ghost_writeback_ops.h"      /* GHOST_WRITEBACK_BUNDLE_* macros */
#include "hydro_corridor.h"
#include "cr_shock_finder.h"
#include "hydro_force_loop.h"


/* External symbol exposed by the legacy hydro_force toplevel that the new
 * toplevel below replaces. NeedToWakeupParticles_local is the global
 * call-level event flag; cleanup_device_context OR's the device-side
 * accumulator into this. */
extern int NeedToWakeupParticles_local;

extern void hydro_force_initial_operations_preloop(void);
extern void hydro_final_operations_and_cleanup(void);

/* ============================================================================
 * Ghost-writeback manifest.
 *
 * Mode A imported-ghost lifecycle: the runner's snapshot-diff scaffold
 * (mesh/ghost_writeback.cc) generates snapshot / change-predicate / pack /
 * exchange / apply / cleanup machinery from each manifest line. ONE LINE per
 * (op, field) under the appropriate physics flag #ifdef.
 *
 * Mode B (single-rank local OR multi-rank remote): the runner skips
 * ghost-writeback hooks because Mode B doesn't import ghosts — j-side writes
 * land directly on the j-owning rank via request-driven peer evaluation
 * (same architecture as sink_feed multi-rank, sinks/sink_feed_loop.cc:178).
 *
 * Operations available: see mesh/ghost_writeback_ops.h.
 * ========================================================================== */

GHOST_WRITEBACK_BUNDLE_BEGIN(hydro_force)
    GHOST_WRITEBACK_PARTICLE_MAX(wakeup)
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    GHOST_WRITEBACK_GAS_ADD(dMass)
#endif
GHOST_WRITEBACK_BUNDLE_END(hydro_force)

/* ============================================================================
 * DeviceContext lifecycle.
 *
 * populate_device_context: acquire pooled UVM TimeBinActive_uvm[TIMEBINS] +
 *   single-int need_wakeup_uvm (safe because HydroForceSpec calls never nest
 *   concurrently on a rank); copy host TimeBinActive[] and init need_wakeup=0.
 *
 * cleanup_device_context: OR the device-set wakeup flag into the global
 *   NeedToWakeupParticles_local (the AGS pattern — call-level event
 *   propagation lives here, not in apply_active_writeback or the
 *   toplevel caller). Keep pooled UVM slots for reuse (released before
 *   Kokkos::finalize() via hydro_force_device_ctx_pool_release()).
 * ========================================================================== */

/* Persistent tiny SharedSpace pool for TimeBinActive_uvm[TIMEBINS] + need_wakeup_uvm[1]
 * plus persistent DeviceSpace active-index staging for GPU preloop/final passes
 * (released before Kokkos::finalize() via hydro_force_device_ctx_pool_release()). */
static int *g_hf_tb_uvm  = nullptr;
static int *g_hf_nw_uvm  = nullptr;
static int *g_hf_act_dev = nullptr;
static int  g_hf_act_cap = 0;
static const int HF_ACT_DEV_RETAIN_CAP = 2 * 1024 * 1024; /* 8 MiB retention cap */
static int  g_hf_last_call_had_wakeup = 1;   /* conservative default; cleared by cleanup_device_context when *need_wakeup_uvm==0 */

static void hf_trim_oversized_act_dev(void)
{
    if(g_hf_act_dev && g_hf_act_cap > HF_ACT_DEV_RETAIN_CAP) {
        gizmo_gpu_free_device(g_hf_act_dev);
        g_hf_act_dev = nullptr;
        g_hf_act_cap = 0;
    }
}

void hydro_force_device_ctx_pool_release(void)
{
    if(g_hf_act_dev) { gizmo_gpu_free_device(g_hf_act_dev); g_hf_act_dev = nullptr; g_hf_act_cap = 0; }
    if(g_hf_nw_uvm) { Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_hf_nw_uvm); g_hf_nw_uvm = nullptr; }
    if(g_hf_tb_uvm) { Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_hf_tb_uvm); g_hf_tb_uvm = nullptr; }
}

void HydroForceSpec::populate_device_context(const neighbor_loop_args& args,
                                              DeviceContext& ctx)
{
    /* All owned pointers null before the first request, so a failure part-way
     * leaves nothing indeterminate for cleanup_device_context to release. */
    ctx.TimeBinActive_uvm = NULL; ctx.need_wakeup_uvm = NULL;
#if defined(GALSF_ISMDUSTCHEM_MODEL) && (defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME)))
    ctx.ismdc_uvm = nullptr;
#endif
    ctx.wakeup_dirty = wakeup_sidecar_device_view();   /* global UVM sidecar; kernel marks on wakeup */
    if(ctx.host_only) {
        ctx.TimeBinActive_uvm = new (std::nothrow) int[TIMEBINS];
        ctx.need_wakeup_uvm = new (std::nothrow) int[1];
    } else {
        if(!g_hf_tb_uvm) { g_hf_tb_uvm = (int *) gizmo_gpu_alloc_shared(TIMEBINS * sizeof(int), "hf_timebin_uvm"); }
        if(!g_hf_nw_uvm) { g_hf_nw_uvm = (int *) gizmo_gpu_alloc_shared(sizeof(int), "hf_wakeup_uvm"); }
        ctx.TimeBinActive_uvm = g_hf_tb_uvm;
        ctx.need_wakeup_uvm   = g_hf_nw_uvm;
    }
    if(!ctx.TimeBinActive_uvm || !ctx.need_wakeup_uvm) {
        ctx.populate_failed = 1;
        gizmo_request_controlled_stop(7722,
            "hydro forces: could not stage the timebin table; the forces are not computed",
            __FILE__, __LINE__, __FUNCTION__);
        return;
    }
    for(int k = 0; k < TIMEBINS; k++) { ctx.TimeBinActive_uvm[k] = TimeBinActive[k]; }
    *ctx.need_wakeup_uvm = 0;

#if defined(GALSF_ISMDUSTCHEM_MODEL) && (defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME)))
    /* Host-precompute per-active ISMDustChem passive-scalar diffusion values.
     * `return_ismdustchem_species_of_interest_for_diffusion_and_yields` reads
     * All.* grain tables that are not mirrored to All_dev — host-only. Pattern
     * matches legacy density_gpu.cc:169-188. Gate matches DeviceContext field
     * gating + load_active write reachability. */
    const int n_ismdc = NUM_ISMDUSTCHEM_PASSIVE_SCALARS;
    if(n_ismdc > 0 && args.num_active > 0) {
        double *ismdc_host = new double[(size_t)args.num_active * n_ismdc];
        for(int aa = 0; aa < args.num_active; aa++) {
            int ii = args.active_list[aa];
            for(int ki = 0; ki < n_ismdc; ki++) {
                ismdc_host[aa * n_ismdc + ki] =
                    return_ismdustchem_species_of_interest_for_diffusion_and_yields(
                        ii, ISMDUSTCHEM_SPECIES_OFFSET_IN_METALLICITY + ki, 0, CellP);
            }
        }
        const size_t ismdc_bytes = (size_t)args.num_active * n_ismdc * sizeof(double);
        if(ctx.host_only) {
            ctx.ismdc_uvm = ismdc_host;
        } else {
            ctx.ismdc_uvm = (double *) gizmo_gpu_alloc_shared(ismdc_bytes, NULL);
            if(ctx.ismdc_uvm) { memcpy(ctx.ismdc_uvm, ismdc_host, ismdc_bytes); }
            delete[] ismdc_host;
        }
        if(!ctx.ismdc_uvm) {
            ctx.populate_failed = 1;
            char msg[256];
            snprintf(msg, sizeof(msg),
                     "hydro forces: could not stage the dust-chemistry diffusion species "
                     "(%.1f MB) for %d active cells; the forces are not computed",
                     (double) ismdc_bytes / (1024.0 * 1024.0), args.num_active);
            gizmo_request_controlled_stop(7722, msg, __FILE__, __LINE__, __FUNCTION__);
            return;
        }
    }
#endif
}

void HydroForceSpec::cleanup_device_context(const neighbor_loop_args& /*args*/,
                                             DeviceContext& ctx)
{
#if defined(GALSF_ISMDUSTCHEM_MODEL) && (defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME)))
    /* Allocated by populate_device_context on this same ctx; freed here. */
    if(ctx.ismdc_uvm) {
        if(ctx.host_only) { delete[] ctx.ismdc_uvm; }
        else              { Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(ctx.ismdc_uvm); }
        ctx.ismdc_uvm = nullptr;
    }
#endif
    if(ctx.need_wakeup_uvm) {
        if(*ctx.need_wakeup_uvm) {
            NeedToWakeupParticles_local = 1;
            g_hf_last_call_had_wakeup = 1;
        } else if(!ctx.populate_failed) {
            g_hf_last_call_had_wakeup = 0;
        }
        if(ctx.host_only) { delete[] ctx.need_wakeup_uvm; }
        else if(ctx.need_wakeup_uvm != g_hf_nw_uvm) { Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(ctx.need_wakeup_uvm); }
        ctx.need_wakeup_uvm = nullptr;
    }
    if(ctx.TimeBinActive_uvm) {
        if(ctx.host_only) { delete[] ctx.TimeBinActive_uvm; }
        else if(ctx.TimeBinActive_uvm != g_hf_tb_uvm) { Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(ctx.TimeBinActive_uvm); }
        ctx.TimeBinActive_uvm = nullptr;
    }
}

/* ============================================================================
 * Ghost-region pre-zero + lifecycle hooks (Mode A only).
 *
 * ghost_writeback_begin zeros ONLY the ghost region (j in
 * [num_local, num_local+num_ghosts)) — NOT home-rank — because home-rank
 * accumulators are zeroed by hydro_force_initial_operations_preloop()
 * upstream. Then call gpu_particles_arena_invalidate() so the next kernel
 * acquire re-reads the zeroed host state, and engage the bundle's snapshot.
 *
 * ghost_writeback_end engages the bundle's snapshot-diff + reverse-comm
 * + apply machinery. The runner gates these hooks on
 * nlr_path_uses_imported_ghosts(plan.path), which is true only for Mode A —
 * Mode B paths skip this entirely (j-writes already on the right rank).
 * ========================================================================== */

/* ghost_write_detector_begin/end: runner default (loop_name = "hydro_force"). */

void HydroForceSpec::ghost_writeback_begin(const neighbor_loop_args& args,
                                            const NeighborLoopPlan& /*plan*/)
{
    /* Conservative default for this call: zero-active ranks cannot wake any ghost,
     * while active ranks stay at 1 until cleanup_device_context confirms *need_wakeup_uvm==0. */
    g_hf_last_call_had_wakeup = (args.num_active > 0) ? 1 : 0;
    int num_ghosts = ghost_get_num_ghosts();
    int num_local  = ghost_get_num_local();
    if(num_ghosts > 0) {
        bool zero_done_gpu = false;
        if(gizmo_particle_storage_is_device_resident()
           && gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, num_ghosts))
        {
            struct particle_data *kp = P;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            struct gas_cell_data *kc = CellP;
#endif
            const int nl = num_local;
            const Kokkos::DefaultExecutionSpace exec;
            try {
                Kokkos::parallel_for("hf_ghost_wb_zero", Kokkos::RangePolicy<>(exec, 0, num_ghosts), KOKKOS_LAMBDA(int g) {
                    const int j = nl + g;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
                    kc[j].dMass = 0;
#endif
                    kp[j].wakeup = 0;
                });
                exec.fence("hf_ghost_wb_zero");
                gizmo_gpu_check_last_error("hf_ghost_wb_zero", num_ghosts, 0);
                zero_done_gpu = true;
            } catch(const std::exception &) {
                try { exec.fence("hf_ghost_wb_zero_err"); }
                catch(const std::exception &) {}
                zero_done_gpu = false;
            }
        }
        if(!zero_done_gpu) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, num_ghosts))
#endif
            for(int g = 0; g < num_ghosts; g++) {
                int j = num_local + g;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
                CellP[j].dMass = 0;
#endif
                P[j].wakeup = 0;
            }
        }
    }
    /* ghost_writeback_begin_bundle snapshots the pre-zeroed ghosts and calls
     * gpu_particles_arena_invalidate() once when num_ghosts > 0. */
    ghost_writeback_begin_bundle(hydro_force_ghost_writeback_bundle_ptr());
}

void HydroForceSpec::ghost_writeback_end(const neighbor_loop_args& /*args*/,
                                          const NeighborLoopPlan& /*plan*/)
{
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    /* MFV bundle also carries CellP[j].dMass, which can be non-zero without any wakeup. */
    const int skip_local_scan = 0;
#else
    const int skip_local_scan = (g_hf_last_call_had_wakeup == 0) ? 1 : 0;
#endif
    ghost_writeback_end_bundle_ex(hydro_force_ghost_writeback_bundle_ptr(), skip_local_scan);
}

/* ============================================================================
 * apply_active_writeback — replays the legacy out2particle_hydra body
 * (hydro/hydro_toplevel.cc:115-295 in the pre-port code). With the addition
 * of a MaxSignalVel floor at end: legacy seeded `out.MaxSignalVel =
 * kernel.sound_i` BEFORE the pair loop, so a zero-neighbor row ended with
 * MaxSignalVel = sound_i (not zero, which would crash CFL). The runner's
 * zero_accum can't see sound_i, so the seed happens here at writeback,
 * via fmax(accum.MaxSignalVel, CellP[i].effective_soundspeed()).
 *
 * `out->Var += ...` semantics retained: legacy zeroes the targets at
 * hydro_force_initial_operations_preloop() entry, so per-active += correctly
 * accumulates the runner's per-active reduced contribution.
 * ========================================================================== */

void HydroForceSpec::apply_active_writeback(const neighbor_loop_args& /*args*/,
                                             int /*active_slot*/, int i,
                                             const AccumData& accum_in)
{
    /* Legacy used non-const out2particle_hydra(struct hydro_data_out *out, ...);
     * the body only reads accum but uses non-const access for some macro
     * helpers. const_cast to reuse the legacy body verbatim. */
    struct hydro_data_out *out = const_cast<struct hydro_data_out*>(&accum_in);
    int k;

#if defined(MAGNETIC) && defined(MHD_BATTERY_MECHANISMS)
    {
        Vec3<double> dBdt_battery_total = {};
        /* The battery EMFs are built in physical cgs, and everything added to DtB is a physical
           d(B*V)/dt, so only the unit system is converted here: the comoving factors are applied
           once, on the field and the volume together, where the contribution is accumulated. */
        const double dBdt_phys_to_code = UNIT_TIME_IN_CGS / UNIT_B_IN_GAUSS;
#if (MHD_BATTERY_MECHANISMS & 1)
        {
            const double n_e_cgs = CellP[i].n_e();
            const double T_e_cgs = CellP[i].T_e();
            if((n_e_cgs > 0) && (T_e_cgs > 0)) {
                const Vec3<double> g_Te_code = CellP[i].Gradients.ElectronTemperature;
                const Vec3<double> g_ne_code = CellP[i].Gradients.ElectronNumberDensity;
                const double inv_L_cgs = 1.0 / (UNIT_LENGTH_IN_CGS * All.cf_atime);
                const Vec3<double> g_Te_phys = g_Te_code * inv_L_cgs;
                const Vec3<double> g_ne_phys = g_ne_code * inv_L_cgs;
                const double prefac = C_LIGHT_CGS * BOLTZMANN_CGS
                    / (ELECTRONCHARGE_CGS * DMAX(n_e_cgs, MIN_REAL_NUMBER));
                const Vec3<double> dBdt_Bier_phys_cgs = prefac * cross(g_Te_phys, g_ne_phys);
                dBdt_battery_total += dBdt_Bier_phys_cgs * dBdt_phys_to_code;
            }
        }
#endif
#if (MHD_BATTERY_MECHANISMS & (2|4|8))
        {
            const double inv_L_cgs = 1.0 / (UNIT_LENGTH_IN_CGS * All.cf_atime);
            Mat3<double> gradE_phys_cgs;
            for(int kr = 0; kr < 3; kr++) {
                for(int kc = 0; kc < 3; kc++) {
                    gradE_phys_cgs[kr][kc] = ((double)CellP[i].Gradients.E_battery_T2[kr][kc]) * inv_L_cgs;
                }
            }
            const Vec3<double> curl_E_phys_cgs = gradE_phys_cgs.curl();
            const Vec3<double> dBdt_T2_phys_cgs = -C_LIGHT_CGS * curl_E_phys_cgs;
            dBdt_battery_total += dBdt_T2_phys_cgs * dBdt_phys_to_code;
        }
#endif
        const double dt_code   = get_particle_timestep_in_physical(i, P);
        const double V_code    = P[i].Mass / DMAX(CellP[i].Density, MIN_REAL_NUMBER);
        const Vec3<double> B_phys_codeunits = CellP[i].Bfield() * All.cf_a2inv;
        const Vec3<double> dB_step          = dBdt_battery_total * dt_code;
        const double dEmag_cell = fabs(dot(B_phys_codeunits, dB_step)) * V_code;
        const double E_internal_cell = P[i].Mass * CellP[i].InternalEnergyPred;
        const double P_thermal_phys  = CellP[i].Pressure * All.cf_a3inv;
        const double P_mag_phys      = 0.5 * B_phys_codeunits.norm_sq();
        const double E_pressure_cell = (P_thermal_phys + P_mag_phys) * V_code;
        const double eps = 0.1;
        const double allowed = eps * DMIN(DMAX(E_internal_cell, MIN_REAL_NUMBER),
                                          DMAX(E_pressure_cell, MIN_REAL_NUMBER));
        if((dEmag_cell > allowed) && (dEmag_cell > 0)) {
            const double scale = allowed / dEmag_cell;
            dBdt_battery_total *= scale;
        }
        /* The field rate the battery is imposing, kept for the timestep criterion. Recorded
           after the energy limiter above has had its say, so it describes what is actually
           applied, and before the volume factor, since the criterion compares it against the
           field itself rather than against the volume-integrated quantity. */
        CellP[i].DtB_battery_magnitude = (MyFloat) sqrt(dBdt_battery_total.norm_sq());
        /* V_code is a comoving volume; the physical one the flux convention wants is larger by
           a^3, which is what dividing by cf_a3inv supplies. The rate above is already physical. */
        out->DtB += dBdt_battery_total * (V_code / DMAX(All.cf_a3inv, MIN_REAL_NUMBER));
    }
#endif

    CellP[i].HydroAccel       += out->Acc;
    CellP[i].DtInternalEnergy += out->DtInternalEnergy;
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
    for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++) {
        for(int km = 0; km < CBE_INTEGRATOR_NMOMENTS; km++)
            CellP[i].CBE_basis_moments_dt[kb][km] += out->CBE_basis_moments_dt[kb][km];
        CellP[i].CBE_basis_out_mass_dt[kb] += out->CBE_basis_out_mass_dt[kb];
    }
    CellP[i].CBE_MaxSignalVel = DMAX(CellP[i].CBE_MaxSignalVel, out->CBE_MaxSignalVel);
#ifdef CBE_INTEGRATOR_DUST
    CellP[i].CBE_GrainNumber_dt += out->CBE_GrainNumber_dt;
#ifdef GRAIN_EVOLUTION
    for(int gs=0;gs<GRAIN_NUM_SPECIES;gs++)
        CellP[i].CBE_DustSpeciesMass_dt[gs] += out->CBE_DustSpeciesMass_dt[gs];
#endif
#endif
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
    for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++)
        CellP[i].CBE_Rad_moments_dt[kf][kb][km] += out->CBE_Rad_moments_dt[kf][kb][km];
#ifdef RT_INFRARED
    for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) CellP[i].CBE_Rad_IR_S_dt[kb] += out->CBE_Rad_IR_S_dt[kb];
#endif
#endif
#ifdef GENERAL_RELATIVITY
    CellP[i].DtVolume += out->DtVolume;
#endif
#if defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
    CellP[i].DtInternalEnergy_FromConduction += out->DtInternalEnergy_FromConduction;
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    CellP[i].DtMass       += out->DtMass;
    CellP[i].dMass        += out->dMass;
    CellP[i].GravWorkTerm += out->GravWorkTerm;
#endif
    /* MaxSignalVel — legacy seeded `out.MaxSignalVel = kernel.sound_i`
     * before the pair loop. Replicate by flooring with effective_soundspeed
     * so zero-neighbor actives don't end with MaxSignalVel = 0. */
    {
        double max_sig = fmax((double)out->MaxSignalVel, CellP[i].effective_soundspeed());
        if(CellP[i].MaxSignalVel < max_sig) { CellP[i].MaxSignalVel = (MyFloat)max_sig; }
    }
#ifdef OUTPUT_SHOCK_MACH_NUMBER
    if(CellP[i].ShockMachNumber < out->MaxShockMachNumber) { CellP[i].ShockMachNumber = out->MaxShockMachNumber; }
#endif
#ifdef ENERGY_ENTROPY_SWITCH_IS_ACTIVE
    if(CellP[i].MaxKineticEnergyNgb < out->MaxKineticEnergyNgb) { CellP[i].MaxKineticEnergyNgb = out->MaxKineticEnergyNgb; }
#endif
#if defined(EOS_ELASTIC) && defined(EOS_TYPES_DEFAULTGAS_AND_SOLIDS)
    if(out->ElasticImpedanceNeighbour) { CellP[i].ElasticImpedanceNeighbour = 1; }
#endif
#ifdef EOS_ELASTIC
    {
        double face_signal_sum = out->ElasticFaceSignalSum;
        if(!(face_signal_sum >= 0) || !isfinite(face_signal_sum)) {PRINT_WARNING("cell ID %llu: invalid face signal-speed sum %g for the finite-volume step limit", (unsigned long long) P[i].ID, face_signal_sum); endrun(1158);}
        CellP[i].ElasticFiniteVolumeTimestep = (face_signal_sum > 0) ? P[i].Mass / CellP[i].Density * All.cf_atime*All.cf_atime*All.cf_atime / face_signal_sum : 0;
    }
#endif
#if defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME))
    for(k = 0; k < NUM_METAL_SPECIES; k++) { CellP[i].Dyield[k] += out->Dyield[k]; }
#endif
#ifdef CHIMES_TURB_DIFF_IONS
    for(k = 0; k < All.ChimesNumSpecies; k++) {
        CellP[i].ChimesNIons[k] = DMAX(CellP[i].ChimesNIons[k] + out->ChimesIonsYield[k],
                                       0.5 * CellP[i].ChimesNIons[k]);
    }
#endif
#if defined(RT_SOLVER_EXPLICIT)
#if defined(RT_EVOLVE_ENERGY)
    for(k = 0; k < N_RT_FREQ_BINS; k++) { CellP[i].Dt_Rad_E_gamma[k] += out->Dt_Rad_E_gamma[k]; }
#endif
#if defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
    for(k = 0; k < N_RT_FREQ_BINS; k++) { CellP[i].Dt_Rad_Flux[k] += out->Dt_Rad_Flux[k]; }
#endif
#if defined(RT_INFRARED)
    CellP[i].Dt_Rad_E_gamma_T_weighted_IR += out->Dt_Rad_E_gamma_T_weighted_IR;
#endif
#if defined(RT_EVOLVE_INTENSITIES)
    for(k = 0; k < N_RT_FREQ_BINS; k++) {
        for(int k_dir = 0; k_dir < N_RT_INTENSITY_BINS; k_dir++) {
            CellP[i].Dt_Rad_Intensity[k][k_dir] += out->Dt_Rad_Intensity[k][k_dir];
        }
    }
#endif
#endif
#if defined(MAGNETIC)
    CellP[i].DtB       += out->DtB;
    CellP[i].Face_Area += out->Face_Area;
    CellP[i].divB      += out->divB;
#if defined(DIVBCLEANING_DEDNER)
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
    CellP[i].DtPhi += out->DtPhi;
#endif
    CellP[i].DtB_PhiCorr += out->DtB_PhiCorr;
#endif
#endif
#ifdef COSMIC_RAY_FLUID
    CellP[i].Face_DivVel_ForAdOps += out->Face_DivVel_ForAdOps;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 1)
    CellP[i].DtCREgyNewInjectionFromShocks += out->DtCREgyNewInjectionFromShocks;
#endif
    for(k = 0; k < N_CR_PARTICLE_BINS; k++) {
        CellP[i].DtCosmicRayEnergy[k] += out->DtCosmicRayEnergy[k];
#if defined(CRFLUID_EVOLVE_SPECTRUM)
        CellP[i].DtCosmicRay_Number_in_Bin[k] += out->DtCosmicRay_Number_in_Bin[k];
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
        for(int kAlf = 0; kAlf < 2; kAlf++) { CellP[i].DtCosmicRayAlfvenEnergy[k][kAlf] += out->DtCosmicRayAlfvenEnergy[k][kAlf]; }
#endif
    }
#endif
}

/* ============================================================================
 * GPU-resident active pipeline for HydroForceSpec (writeback, preloop, final)
 * plus corridor active-gas counting. Excludes host-only physics modules cleanly.
 * ========================================================================== */
#if !defined(CHIMES_TURB_DIFF_IONS) \
    && !defined(GALSF_ISMDUSTCHEM_MODEL) \
    && !defined(MHD_NON_IDEAL_EVOLVED_FLUX) \
    && !defined(CBE_INTEGRATOR_ON_GAS_MESH)
#define HYDRO_FORCE_GPU_ACTIVE_SUPPORTED 1
#else
#define HYDRO_FORCE_GPU_ACTIVE_SUPPORTED 0
#endif

bool HydroForceSpec::device_writeback_enabled(const neighbor_loop_args& /*args*/, int num_active)
{
#if HYDRO_FORCE_GPU_ACTIVE_SUPPORTED
    return (num_active > 0
            && gizmo_particle_storage_is_device_resident());
#else
    (void)num_active;
    return false;
#endif
}

void HydroForceSpec::apply_active_writeback_device(const neighbor_loop_args& /*args*/,
                                                   const int *d_active_chunk,
                                                   int /*chunk_offset*/,
                                                   int chunk_count,
                                                   const AccumData *d_accums,
                                                   struct particle_data *P_canon,
                                                   struct gas_cell_data *CellP_canon)
{
#if HYDRO_FORCE_GPU_ACTIVE_SUPPORTED
    if(chunk_count <= 0) { return; }
    GIZMO_GPU_ENSURE_ALL_FRESH();
    struct particle_data *kp = P_canon;
    struct gas_cell_data *kc = CellP_canon;
#ifdef EOS_ELASTIC
    const double cf_atime3 = All.cf_atime * All.cf_atime * All.cf_atime;
    int invalid_face_sum_count = 0;
    Kokkos::parallel_reduce("hf_dev_wb", Kokkos::RangePolicy<>(0, chunk_count), KOKKOS_LAMBDA(const int kk, int &l_invalid) {
#else
    Kokkos::parallel_for("hf_dev_wb", chunk_count, KOKKOS_LAMBDA(const int kk) {
#endif
        const int i = d_active_chunk[kk];
        const struct hydro_data_out &out = d_accums[kk];

#if defined(MAGNETIC)
        Vec3<double> dtb_add = out.DtB;
#if defined(MHD_BATTERY_MECHANISMS)
        {
            Vec3<double> dBdt_battery_total = {};
            const double dBdt_phys_to_code = UNIT_TIME_IN_CGS / UNIT_B_IN_GAUSS;
#if (MHD_BATTERY_MECHANISMS & 1)
            {
                const double n_e_cgs = kc[i].n_e();
                const double T_e_cgs = kc[i].T_e();
                if((n_e_cgs > 0) && (T_e_cgs > 0)) {
                    const Vec3<double> g_Te_code = kc[i].Gradients.ElectronTemperature;
                    const Vec3<double> g_ne_code = kc[i].Gradients.ElectronNumberDensity;
                    const double inv_L_cgs = 1.0 / (UNIT_LENGTH_IN_CGS * All.cf_atime);
                    const Vec3<double> g_Te_phys = g_Te_code * inv_L_cgs;
                    const Vec3<double> g_ne_phys = g_ne_code * inv_L_cgs;
                    const double prefac = C_LIGHT_CGS * BOLTZMANN_CGS
                        / (ELECTRONCHARGE_CGS * DMAX(n_e_cgs, MIN_REAL_NUMBER));
                    const Vec3<double> dBdt_Bier_phys_cgs = prefac * cross(g_Te_phys, g_ne_phys);
                    dBdt_battery_total += dBdt_Bier_phys_cgs * dBdt_phys_to_code;
                }
            }
#endif
#if (MHD_BATTERY_MECHANISMS & (2|4|8))
            {
                const double inv_L_cgs = 1.0 / (UNIT_LENGTH_IN_CGS * All.cf_atime);
                Mat3<double> gradE_phys_cgs;
                for(int kr = 0; kr < 3; kr++) {
                    for(int kc_i = 0; kc_i < 3; kc_i++) {
                        gradE_phys_cgs[kr][kc_i] = ((double)kc[i].Gradients.E_battery_T2[kr][kc_i]) * inv_L_cgs;
                    }
                }
                const Vec3<double> curl_E_phys_cgs = gradE_phys_cgs.curl();
                const Vec3<double> dBdt_T2_phys_cgs = -C_LIGHT_CGS * curl_E_phys_cgs;
                dBdt_battery_total += dBdt_T2_phys_cgs * dBdt_phys_to_code;
            }
#endif
            const double dt_code   = get_particle_timestep_in_physical(i, kp);
            const double V_code    = kp[i].Mass / DMAX(kc[i].Density, MIN_REAL_NUMBER);
            const Vec3<double> B_phys_codeunits = kc[i].Bfield() * All.cf_a2inv;
            const Vec3<double> dB_step          = dBdt_battery_total * dt_code;
            const double dEmag_cell = fabs(dot(B_phys_codeunits, dB_step)) * V_code;
            const double E_internal_cell = kp[i].Mass * kc[i].InternalEnergyPred;
            const double P_thermal_phys  = kc[i].Pressure * All.cf_a3inv;
            const double P_mag_phys      = 0.5 * B_phys_codeunits.norm_sq();
            const double E_pressure_cell = (P_thermal_phys + P_mag_phys) * V_code;
            const double eps = 0.1;
            const double allowed = eps * DMIN(DMAX(E_internal_cell, MIN_REAL_NUMBER),
                                              DMAX(E_pressure_cell, MIN_REAL_NUMBER));
            if((dEmag_cell > allowed) && (dEmag_cell > 0)) {
                const double scale = allowed / dEmag_cell;
                dBdt_battery_total *= scale;
            }
            kc[i].DtB_battery_magnitude = (MyFloat) sqrt(dBdt_battery_total.norm_sq());
            dtb_add += dBdt_battery_total * (V_code / DMAX(All.cf_a3inv, MIN_REAL_NUMBER));
        }
#endif
#endif

        kc[i].HydroAccel       += out.Acc;
        kc[i].DtInternalEnergy += out.DtInternalEnergy;
#ifdef GENERAL_RELATIVITY
        kc[i].DtVolume         += out.DtVolume;
#endif
#if defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
        kc[i].DtInternalEnergy_FromConduction += out.DtInternalEnergy_FromConduction;
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        kc[i].DtMass       += out.DtMass;
        kc[i].dMass        += out.dMass;
        kc[i].GravWorkTerm += out.GravWorkTerm;
#endif
        {
            const double max_sig = fmax((double)out.MaxSignalVel, kc[i].effective_soundspeed());
            if(kc[i].MaxSignalVel < max_sig) { kc[i].MaxSignalVel = (MyFloat)max_sig; }
        }
#ifdef OUTPUT_SHOCK_MACH_NUMBER
        if(kc[i].ShockMachNumber < out.MaxShockMachNumber) { kc[i].ShockMachNumber = out.MaxShockMachNumber; }
#endif
#ifdef ENERGY_ENTROPY_SWITCH_IS_ACTIVE
        if(kc[i].MaxKineticEnergyNgb < out.MaxKineticEnergyNgb) { kc[i].MaxKineticEnergyNgb = out.MaxKineticEnergyNgb; }
#endif
#if defined(EOS_ELASTIC) && defined(EOS_TYPES_DEFAULTGAS_AND_SOLIDS)
        if(out.ElasticImpedanceNeighbour) { kc[i].ElasticImpedanceNeighbour = 1; }
#endif
#ifdef EOS_ELASTIC
        {
            const double face_signal_sum = out.ElasticFaceSignalSum;
            if(!(face_signal_sum >= 0) || !isfinite(face_signal_sum)) {
                l_invalid = 1;
                kc[i].ElasticFiniteVolumeTimestep = 0;
            } else {
                kc[i].ElasticFiniteVolumeTimestep = (face_signal_sum > 0) ? (kp[i].Mass / kc[i].Density * cf_atime3 / face_signal_sum) : 0;
            }
        }
#endif
#if defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME))
        for(int k = 0; k < NUM_METAL_SPECIES; k++) { kc[i].Dyield[k] += out.Dyield[k]; }
#endif
#if defined(RT_SOLVER_EXPLICIT)
#if defined(RT_EVOLVE_ENERGY)
        for(int k = 0; k < N_RT_FREQ_BINS; k++) { kc[i].Dt_Rad_E_gamma[k] += out.Dt_Rad_E_gamma[k]; }
#endif
#if defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        for(int k = 0; k < N_RT_FREQ_BINS; k++) { kc[i].Dt_Rad_Flux[k] += out.Dt_Rad_Flux[k]; }
#endif
#if defined(RT_INFRARED)
        kc[i].Dt_Rad_E_gamma_T_weighted_IR += out.Dt_Rad_E_gamma_T_weighted_IR;
#endif
#if defined(RT_EVOLVE_INTENSITIES)
        for(int k = 0; k < N_RT_FREQ_BINS; k++) {
            for(int k_dir = 0; k_dir < N_RT_INTENSITY_BINS; k_dir++) {
                kc[i].Dt_Rad_Intensity[k][k_dir] += out.Dt_Rad_Intensity[k][k_dir];
            }
        }
#endif
#endif
#if defined(MAGNETIC)
        kc[i].DtB       += dtb_add;
        kc[i].Face_Area += out.Face_Area;
        kc[i].divB      += out.divB;
#if defined(DIVBCLEANING_DEDNER)
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        kc[i].DtPhi += out.DtPhi;
#endif
        kc[i].DtB_PhiCorr += out.DtB_PhiCorr;
#endif
#endif
#ifdef COSMIC_RAY_FLUID
        kc[i].Face_DivVel_ForAdOps += out.Face_DivVel_ForAdOps;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 1)
        kc[i].DtCREgyNewInjectionFromShocks += out.DtCREgyNewInjectionFromShocks;
#endif
        for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
            kc[i].DtCosmicRayEnergy[k] += out.DtCosmicRayEnergy[k];
#if defined(CRFLUID_EVOLVE_SPECTRUM)
            kc[i].DtCosmicRay_Number_in_Bin[k] += out.DtCosmicRay_Number_in_Bin[k];
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
            for(int kAlf = 0; kAlf < 2; kAlf++) { kc[i].DtCosmicRayAlfvenEnergy[k][kAlf] += out.DtCosmicRayAlfvenEnergy[k][kAlf]; }
#endif
        }
#endif
#ifdef EOS_ELASTIC
    }, invalid_face_sum_count);
    if(invalid_face_sum_count != 0) {
        PRINT_WARNING("invalid face signal-speed sum in hf_dev_wb for the finite-volume step limit");
        endrun(1158);
    }
#else
    });
#endif
#else
    (void)d_active_chunk; (void)chunk_count; (void)d_accums; (void)P_canon; (void)CellP_canon;
#endif
}

static int *hf_stage_active_list_dev(const Kokkos::DefaultExecutionSpace &exec, const int *src, int n)
{
    if(n <= 0 || !src) { return nullptr; }
    if(n > g_hf_act_cap || !g_hf_act_dev) {
        int *nb = (int *) gizmo_gpu_alloc_device((size_t)n * sizeof(int), "hf_active_idx_dev");
        if(!nb) { return nullptr; }
        if(g_hf_act_dev) { gizmo_gpu_free_device(g_hf_act_dev); }
        g_hf_act_dev = nb;
        g_hf_act_cap = n;
    }
    try {
        Kokkos::deep_copy(exec,
                          Kokkos::View<int*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(g_hf_act_dev, (size_t)n),
                          Kokkos::View<const int*, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(src, (size_t)n));
    } catch(const std::exception &) {
        try { exec.fence("hf_stage_act_err"); }
        catch(const std::exception &) {}
        hf_trim_oversized_act_dev();
        return nullptr;
    }
    return g_hf_act_dev;
}

int hydro_force_preloop_gpu(void)
{
#if HYDRO_FORCE_GPU_ACTIVE_SUPPORTED
    const int n_act = (int)ActiveParticleList.size();
    if(n_act <= 0) { return 1; }
    if(!gizmo_particle_storage_is_device_resident()
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n_act)) {
        return 0;
    }
    const Kokkos::DefaultExecutionSpace exec;
    const int *d_act = hf_stage_active_list_dev(exec, ActiveParticleList.data(), n_act);
    if(!d_act) { return 0; }
    GIZMO_GPU_ENSURE_ALL_FRESH();
    struct particle_data *kp = P;
    struct gas_cell_data *kc = CellP;
    try {
    Kokkos::parallel_for("hf_preloop_gpu", Kokkos::RangePolicy<>(exec, 0, n_act), KOKKOS_LAMBDA(const int idx) {
        const int i = d_act[idx];
        if(kp[i].Type != 0) { return; }
        kc[i].MaxSignalVel = MIN_REAL_NUMBER;
#ifdef OUTPUT_SHOCK_MACH_NUMBER
        kc[i].ShockMachNumber = 0;
#endif
#ifdef ENERGY_ENTROPY_SWITCH_IS_ACTIVE
        kc[i].MaxKineticEnergyNgb = MIN_REAL_NUMBER;
#endif
        kc[i].DtInternalEnergy = 0;
#ifdef GENERAL_RELATIVITY
        kc[i].DtMomentum = {};
        kc[i].DtEnergy = 0;
        kc[i].DtVolume = 0;
#endif
#if defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
        kc[i].DtInternalEnergy_FromConduction = 0;
#endif
        kc[i].HydroAccel = {};
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        kc[i].DtMass = 0; kc[i].dMass = 0; kc[i].GravWorkTerm = {};
#endif
#if defined(EOS_ELASTIC) && defined(EOS_TYPES_DEFAULTGAS_AND_SOLIDS)
        kc[i].ElasticImpedanceNeighbour = 0;
#endif
#if defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME))
        for(int k = 0; k < NUM_METAL_SPECIES; k++) { kc[i].Dyield[k] = 0; }
#endif
#if defined(RT_SOLVER_EXPLICIT)
#if defined(RT_EVOLVE_ENERGY)
        for(int k = 0; k < N_RT_FREQ_BINS; k++) { kc[i].Dt_Rad_E_gamma[k] = 0; }
#if defined(TRANSPORT_SUBCYCLE) && defined(RT_RAD_PRESSURE_FORCES)
        for(int k = 0; k < N_RT_FREQ_BINS; k++) { kc[i].Dt_Rad_E_gamma_Work[k] = 0; }
#endif
#endif
#if defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        for(int k = 0; k < N_RT_FREQ_BINS; k++) { kc[i].Dt_Rad_Flux[k] = {}; }
#endif
#if defined(RT_INFRARED)
        kc[i].Dt_Rad_E_gamma_T_weighted_IR = 0;
#endif
#if defined(RT_EVOLVE_INTENSITIES)
        for(int k = 0; k < N_RT_FREQ_BINS; k++) {
            for(int k_dir = 0; k_dir < N_RT_INTENSITY_BINS; k_dir++) { kc[i].Dt_Rad_Intensity[k][k_dir] = 0; }
        }
#endif
#endif
#ifdef MAGNETIC
        kc[i].divB = 0; kc[i].Face_Area = {};
#ifdef DIVBCLEANING_DEDNER
        kc[i].DtB_PhiCorr = {};
#endif
#ifndef HYDRO_SPH
        kc[i].DtB = {};
#ifdef DIVBCLEANING_DEDNER
        kc[i].DtPhi = 0;
#endif
#endif
#endif
#ifdef COSMIC_RAY_FLUID
        kc[i].Face_DivVel_ForAdOps = 0;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 1)
        kc[i].DtCREgyNewInjectionFromShocks = 0;
#endif
        for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
            kc[i].DtCosmicRayEnergy[k] = 0;
#if defined(TRANSPORT_SUBCYCLE) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && !defined(CRFLUID_EVOLVE_SPECTRUM)
            kc[i].DtCosmicRayEnergy_StreamingLoss[k] = 0;
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
            kc[i].DtCosmicRay_Number_in_Bin[k] = 0;
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
            for(int kAlf = 0; kAlf < 2; kAlf++) { kc[i].DtCosmicRayAlfvenEnergy[k][kAlf] = 0; }
#endif
        }
#endif
        kp[i].wakeup = 0;
    });
    exec.fence("hf_preloop_gpu");
    gizmo_gpu_check_last_error("hf_preloop_gpu", n_act, 0);
    hf_trim_oversized_act_dev();
    return 1;
    } catch(const std::exception &) {
        try { exec.fence("hf_preloop_gpu_err"); }
        catch(const std::exception &) {}
        hf_trim_oversized_act_dev();
        return 0;
    }
#else
    return 0;
#endif
}

int hydro_force_final_gpu(void)
{
#if HYDRO_FORCE_GPU_ACTIVE_SUPPORTED
    const int n_act = (int)ActiveParticleList.size();
    if(n_act <= 0) { return 1; }
    if(!gizmo_particle_storage_is_device_resident()
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n_act)) {
        return 0;
    }
    const Kokkos::DefaultExecutionSpace exec;
    const int *d_act = hf_stage_active_list_dev(exec, ActiveParticleList.data(), n_act);
    if(!d_act) { return 0; }
    GIZMO_GPU_ENSURE_ALL_FRESH();
    struct particle_data *kp = P;
    struct gas_cell_data *kc = CellP;
    try {
    Kokkos::parallel_for("hf_final_gpu", Kokkos::RangePolicy<>(exec, 0, n_act), KOKKOS_LAMBDA(const int idx) {
        const int i = d_act[idx];
        if(kp[i].Type != 0 || !(kp[i].Mass > 0)) { return; }
        const double dt = get_particle_timestep_in_physical(i, kp);
        const double k_fac_mu = 1.0 / All.cf_atime;
        (void)dt;
        (void)k_fac_mu;

#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        {
#ifdef GENERAL_RELATIVITY
            kc[i].MaxSignalVel *= kc[i].gr.alpha;
#endif
            double v2_p = kc[i].MaxSignalVel * kc[i].MaxSignalVel + (kc[i].VelPred - kc[i].ParticleVel).norm_sq();
            kc[i].MaxSignalVel = sqrt(v2_p);
#ifdef GENERAL_RELATIVITY
            kc[i].MaxSignalVel /= kc[i].gr.alpha;
#endif
        }
#endif

#if defined(MAGNETIC)
        {
            Vec3<double> Bi = kc[i].Bfield() * All.cf_a2inv;
#ifndef HYDRO_SPH
            kc[i].DtB -= kc[i].divB * (kc[i].VelPred / All.cf_atime);
#endif
            kc[i].HydroAccel -= kc[i].divB * Bi;
            kc[i].DtInternalEnergy -= kc[i].divB * dot(kc[i].VelPred / All.cf_atime, Bi);
        }
        double magnorm_closure = Get_DtB_FaceArea_Limiter_impl(i, dt, kp, kc);

#if defined(DIVBCLEANING_DEDNER) && !defined(HYDRO_SPH)
        {
            double tolerance_for_correction = 10.0;
            double db_vsig_h_norm = 0.1;
            double DtB_PhiCorr = 0, DtB_UnCorr = 0, db_vsig_h = 0, PhiCorr_Norm = 1.0;
            for(int k = 0; k < 3; k++) {
                DtB_UnCorr += kc[i].DtB[k] * kc[i].DtB[k];
                db_vsig_h = db_vsig_h_norm * (kc[i].BPred[k] * All.cf_atime) * (0.5 * kc[i].MaxSignalVel) / (kp[i].Get_Particle_Size() * All.cf_atime);
                DtB_UnCorr += db_vsig_h * db_vsig_h;
                DtB_PhiCorr += kc[i].DtB_PhiCorr[k] * kc[i].DtB_PhiCorr[k];
            }
            DtB_UnCorr *= DtB_UnCorr; DtB_PhiCorr *= DtB_PhiCorr; tolerance_for_correction *= tolerance_for_correction;
            if((DtB_PhiCorr > 0) && (!isnan(DtB_PhiCorr)) && (DtB_UnCorr > 0) && (!isnan(DtB_UnCorr)) && (tolerance_for_correction > 0) && (!isnan(tolerance_for_correction))) {
                if(DtB_PhiCorr > tolerance_for_correction * DtB_UnCorr) { PhiCorr_Norm *= tolerance_for_correction * DtB_UnCorr / DtB_PhiCorr; }
                kc[i].DtB += PhiCorr_Norm * kc[i].DtB_PhiCorr;
                kc[i].DtInternalEnergy += PhiCorr_Norm * dot(kc[i].DtB_PhiCorr, kc[i].Bfield() * All.cf_a2inv);
            }
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            kc[i].DtPhi *= magnorm_closure;
#else
            kc[i].DtPhi = 0;
#endif
            if((!isnan(kc[i].divB)) && (kp[i].KernelRadius > 0) && (kc[i].divB != 0) && (kc[i].Density > 0)) {
                double tmp_ded = 0.5 * kc[i].MaxSignalVel / (k_fac_mu * All.cf_atime);
                Vec3<double> Bfield_i = kc[i].BPred * (kc[i].Density / kp[i].Mass);
                double b2_max = Bfield_i.norm_sq();
                b2_max = 100.0 * fabs(sqrt(b2_max) * All.cf_a2inv * kp[i].Mass / (kc[i].Density * All.cf_a3inv) * 1.0 / (kp[i].KernelRadius * All.cf_atime));
                if(fabs(kc[i].divB) > b2_max) { kc[i].divB *= b2_max / fabs(kc[i].divB); }
                kc[i].DtPhi -= tmp_ded * tmp_ded * All.DivBcleanHyperbolicSigma * kc[i].divB * kc[i].Density * All.cf_a3inv;
            }
        }
#endif
#endif /* MAGNETIC */

#ifdef GENERAL_RELATIVITY
        kc[i].DtMomentum = kc[i].HydroAccel;
        kc[i].DtEnergy = kc[i].DtInternalEnergy;
#else
        {
            Vec3<double> vel_phys = kc[i].VelPred / All.cf_atime;
            kc[i].DtInternalEnergy -= dot(vel_phys, kc[i].HydroAccel);
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            kc[i].DtInternalEnergy += 0.5 * vel_phys.norm_sq() * kc[i].DtMass;
            kc[i].HydroAccel -= vel_phys * kc[i].DtMass;
#endif
            kc[i].HydroAccel /= kp[i].Mass;
        }
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        kc[i].DtInternalEnergy -= kc[i].InternalEnergyPred * kc[i].DtMass;
#endif
#ifdef MAGNETIC
#ifndef HYDRO_SPH
        kc[i].DtInternalEnergy -= dot(kc[i].Bfield() * All.cf_a2inv, kc[i].DtB);
#endif
        kc[i].DtB *= magnorm_closure;
#endif
        kc[i].DtInternalEnergy /= kp[i].Mass;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2) && defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
        kc[i].DtInternalEnergy_FromConduction /= kp[i].Mass;
#endif
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        kc[i].GravWorkTerm /= kp[i].Mass;
#endif

        if(kp[i].KernelRadius >= 0.99 * All.MaxKernelRadius) {
            kc[i].DtInternalEnergy = 0;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2) && defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
            kc[i].DtInternalEnergy_FromConduction = 0;
#endif
        }

        if(All.ComovingIntegrationOn) { kc[i].DtInternalEnergy -= 3 * (kc[i].Gamma - 1) * kc[i].InternalEnergyPred * All.cf_hubble_a; }

#if defined(RT_RAD_PRESSURE_FORCES) && defined(RT_EVOLVE_FLUX) && !defined(RT_RADPRESSURE_IN_HYDRO) && !defined(CBE_INTEGRATOR_RADIATION)
        {
            Vec3<double> radacc = {};
            double dt_rt = dt;
#ifdef TRANSPORT_SUBCYCLE
            if(All.Transport_Subcycle_dt_fraction > 0) { dt_rt *= All.Transport_Subcycle_dt_fraction; }
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
            dt_rt = DMAX(dt_rt, DMIN(dt, (double)kc[i].Transport_Dt_Subcycle));
#endif
#endif
            for(int kfreq = 0; kfreq < N_RT_FREQ_BINS; kfreq++) {
#ifdef HYDRO_MULTIFLUID_DM
                if(kp[i].FluidType == FLUID_DM) { break; }
#endif
                double vol_inv = kc[i].Density * All.cf_a3inv / kp[i].Mass, f_kappa_abs = rt_absorb_frac_albedo(i, kfreq, kp, kc), flux_mag = 0, erad_i = 0, flux_corr = 0, work_band = 0, rmag = 0;
                Vec3<double> vel_i = {}, vdot_h = {}, flux_i = {}, radacc_thisband = {};
                erad_i = kc[i].Rad_E_gamma_Pred[kfreq] * vol_inv;
                flux_i = kc[i].Rad_Flux_Pred[kfreq] * vol_inv;
                vel_i = kc[i].VelPred * (RSOL_CORRECTION_FACTOR_FOR_VELOCITY_TERMS / All.cf_atime);
                flux_mag = flux_i.norm_sq();
                vdot_h = (RSOL_CORRECTION_FACTOR_FOR_VELOCITY_TERMS * C_LIGHT_CODE / C_LIGHT_CODE_REDUCED) * erad_i * (vel_i + kc[i].ET[kfreq].matvec(vel_i));
                double flux_thin = erad_i * C_LIGHT_CODE_REDUCED;
                if(flux_mag > 0) { flux_mag = sqrt(flux_mag); } else { flux_mag = 1.e-20 * flux_thin; }
                if(flux_mag > 0) {
                    flux_corr = DMIN(1., flux_thin / flux_mag);
#if defined(RT_ENABLE_R15_GRADIENTFIX)
                    flux_corr = flux_thin / flux_mag;
#endif
                }
                double L_particle = kp[i].Get_Particle_Size() * All.cf_atime, Sigma_particle = kp[i].Mass / (M_PI * L_particle * L_particle), abs_per_kappa_dt = C_LIGHT_CODE_REDUCED * (kc[i].Density * All.cf_a3inv) * dt_rt;
                int checker_int = 1;
                double slabfac_rp = 1;
                if(check_if_absorbed_photons_can_be_reemitted_into_same_band(kfreq) <= checker_int) {
                    slabfac_rp = slab_averaging_function(f_kappa_abs * kc[i].Rad_Kappa[kfreq] * Sigma_particle)
                               * slab_averaging_function(f_kappa_abs * kc[i].Rad_Kappa[kfreq] * abs_per_kappa_dt);
                }
                radacc_thisband = (slabfac_rp * (kc[i].Rad_Kappa[kfreq] / C_LIGHT_CODE_REDUCED)) * (flux_corr * flux_i - vdot_h);
                rmag = radacc_thisband.norm_sq();
                if(check_if_absorbed_photons_can_be_reemitted_into_same_band(kfreq) <= checker_int && f_kappa_abs > MIN_REAL_NUMBER && rmag > MIN_REAL_NUMBER && dt_rt > 0 && kp[i].Mass > 0) {
                    rmag = sqrt(rmag);
                    double r_from_abs = f_kappa_abs * rmag, abs_dt = rt_absorption_rate(i, kfreq, kp, kc) * dt_rt, dE_abs = erad_i * (1. - exp(-abs_dt));
                    if(abs_dt < 0.01) { dE_abs = erad_i * abs_dt; }
                    double rmag_max_abs = dE_abs / (vol_inv * kp[i].Mass * C_LIGHT_CODE_REDUCED * dt_rt);
                    if(rmag_max_abs < r_from_abs) {
                        double cfac = 1. + (rmag_max_abs - r_from_abs) / rmag;
                        if(cfac > 0 && cfac < 1) { radacc_thisband *= cfac; }
                    }
                }
                radacc += radacc_thisband;
                work_band = dot(radacc_thisband, vel_i) * kp[i].Mass;
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES
                f_kappa_abs = 0;
#endif
                kc[i].Dt_Rad_E_gamma[kfreq] += (2. * f_kappa_abs - 1.) * work_band;
#ifdef TRANSPORT_SUBCYCLE
                kc[i].Dt_Rad_E_gamma_Work[kfreq] += (2. * f_kappa_abs - 1.) * work_band;
#endif
                double du_radwork = (C_LIGHT_CODE / C_LIGHT_CODE_REDUCED) * 2. * f_kappa_abs * work_band / kp[i].Mass;
                kc[i].DtInternalEnergy -= du_radwork;
            }
#ifdef RT_RAD_PRESSURE_OUTPUT
            kc[i].Rad_Accel = radacc;
#else
            kc[i].HydroAccel += radacc;
#endif
        }
#endif

#if defined(RT_RADPRESSURE_IN_HYDRO) && !defined(CBE_INTEGRATOR_RADIATION)
        for(int kfreq = 0; kfreq < N_RT_FREQ_BINS; kfreq++) {
#ifdef HYDRO_MULTIFLUID_DM
            if(kp[i].FluidType == FLUID_DM) { break; }
#endif
            double fac = (1. / 3.) * kc[i].flux_limiter(kfreq) * kc[i].Rad_E_gamma_Pred[kfreq] * kp[i].Particle_DivVel * All.cf_a2inv * (1. - 2. * rt_absorb_frac_albedo(i, kfreq, kp, kc));
            kc[i].Dt_Rad_E_gamma[kfreq] -= (C_LIGHT_CODE_REDUCED / C_LIGHT_CODE) * fac;
            kc[i].DtInternalEnergy += fac / kp[i].Mass;
        }
#endif

#if defined(TURB_DIFF_METALS) || (defined(METALS) && defined(HYDRO_MESHLESS_FINITE_VOLUME))
        for(int k = 0; k < NUM_METAL_SPECIES; k++) { kp[i].Metallicity[k] = DMAX(kp[i].Metallicity[k] + kc[i].Dyield[k] / kp[i].Mass, 0.01 * kp[i].Metallicity[k]); }
#endif

#if (defined(COSMIC_RAY_FLUID) && !defined(COOLING_OPERATOR_SPLIT) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES)) || defined(COSMIC_RAY_SUBGRID_LEBRON)
#ifdef COSMIC_RAY_SUBGRID_LEBRON
        {
            double P_cr_spec = (1. / 3.) * kc[i].SubGrid_CosmicRayEnergyDensity / kc[i].Density, P_tot_spec = P_cr_spec + (2. / 3.) * kc[i].InternalEnergyPred + (1. / 2.) * pow(kc[i].Alfven_speed(), 2);
            kc[i].DtInternalEnergy *= (1. - P_cr_spec / P_tot_spec);
        }
#else
        {
            double gamma_minus_eCR_tmp = 0;
            for(int k = 0; k < N_CR_PARTICLE_BINS; k++) { gamma_minus_eCR_tmp += (GAMMA_COSMICRAY(k) - 1.) * kc[i].CosmicRayEnergyPred[k]; }
            double dCR_div = CR_calculate_adiabatic_gasCR_exchange_term(i, dt, gamma_minus_eCR_tmp, 1, kp, kc);
            double u0 = DMAX(kc[i].InternalEnergyPred, All.MinEgySpec), uf = DMAX(u0 - dCR_div / kp[i].Mass, All.MinEgySpec);
            kc[i].DtInternalEnergy += (uf - u0) / (dt + MIN_REAL_NUMBER);
#if !defined(CRFLUID_EVOLVE_SPECTRUM) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES)
            if(gamma_minus_eCR_tmp > 0) {
                for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
                    kc[i].DtCosmicRayEnergy[k] += ((GAMMA_COSMICRAY(k) - 1.) * kc[i].CosmicRayEnergyPred[k] / gamma_minus_eCR_tmp) * (u0 - uf) * kp[i].Mass / (dt + MIN_REAL_NUMBER);
                }
            }
#endif
        }
#endif
#endif

#if defined(COSMIC_RAY_FLUID)
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES)
        for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
            double raw_streamfac = CR_get_streaming_loss_rate_coefficient(i, k, kp, kc);
            if(!isfinite(raw_streamfac)) { raw_streamfac = 0.; }
            /* Only positive streaming losses heat gas; negative values represent CR reacceleration and must not also heat gas.
               Saturate the linear rate to match exponential CR depletion (-expm1(-rate*dt)/dt) so gas heating never exceeds Ecr. */
            double streamfac = DMAX(0.0, raw_streamfac);
            double heat_rate = streamfac;
            if(dt > 0. && streamfac * dt > 1.e-6) { heat_rate = -expm1(-DMIN(streamfac * dt, 60.)) / dt; }
            kc[i].DtInternalEnergy += kc[i].CosmicRayEnergyPred[k] * heat_rate / kp[i].Mass;
#if !defined(CRFLUID_EVOLVE_SPECTRUM)
            double cr_loss_rate = cosmicrayfluid_rsol_corrfac(k) * streamfac;
            if(dt > 0. && cr_loss_rate * dt > 1.e-6) { cr_loss_rate = -expm1(-DMIN(cr_loss_rate * dt, 60.)) / dt; }
            kc[i].DtCosmicRayEnergy[k] -= kc[i].CosmicRayEnergyPred[k] * cr_loss_rate;
#ifdef TRANSPORT_SUBCYCLE
            kc[i].DtCosmicRayEnergy_StreamingLoss[k] = -kc[i].CosmicRayEnergyPred[k] * cr_loss_rate;
#endif
#endif
        }
#endif
#if defined(MAGNETIC)
        {
            double vA_eff = Get_Gas_ion_Alfven_speed_i(i, kp, kc), vol_i = kc[i].Density * All.cf_a3inv / kp[i].Mass;
            Vec3<double> bhat = kc[i].BPred;
            double Bmag = bhat.norm_sq();
            if(Bmag > 0) { Bmag = sqrt(Bmag); bhat /= Bmag; }
            if(Bmag > 0) {
                for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
                    const int target_for_cr_betagamma = -1;
                    double three_chi = return_cosmic_ray_anisotropic_closure_function_threechi(i, k, kc);
                    double e0_cr = kc[i].CosmicRayEnergyPred[k] * vol_i, p0_cr = (GAMMA_COSMICRAY(k) - 1.) * e0_cr;
                    double vA_k = DMIN(DMAX(vA_eff, 0.), CRFLUID_REDUCED_C_CODE(k)) * return_CRbin_nuplusminus_asymmetry(i, k, kc);
                    double beta_fac = return_CRbin_beta_factor(target_for_cr_betagamma, k, kc);
                    Vec3<double> gradpcr = kc[i].Gradients.CosmicRayPressure[k] * (All.cf_a3inv / All.cf_atime);
                    double grad_P_dot_B = dot(bhat, gradpcr), F_dot_B = dot(bhat, kc[i].CosmicRayFluxPred[k]) * vol_i;
                    if(F_dot_B < 0) { vA_k *= -1; }
                    double gamma_0 = return_CRbin_gamma_factor(target_for_cr_betagamma, k, kc), gamma_fac = gamma_0 / (gamma_0 - 1.);
                    if(beta_fac < 0.1) { gamma_fac = 2. / (beta_fac * beta_fac) - 0.5 - 0.125 * beta_fac * beta_fac; }
                    double scattering_term = 0;
                    if(kc[i].CosmicRayDiffusionCoeff[k] > 0) {
                        scattering_term = (gamma_fac * (F_dot_B / cosmicrayfluid_rsol_corrfac(k)) - three_chi * vA_k * (gamma_fac * e0_cr + p0_cr)) * (beta_fac * beta_fac) / (3. * kc[i].CosmicRayDiffusionCoeff[k]);
                    }
                    Vec3<double> fcorr = bhat * (grad_P_dot_B + scattering_term) / (kc[i].Density * All.cf_a3inv);
                    fcorr += (1. - three_chi) * (gradpcr - bhat * grad_P_dot_B) / (kc[i].Density * All.cf_a3inv);
                    kc[i].HydroAccel += fcorr;
                }
            }
        }
#endif
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 1)
        if((kc[i].DtCREgyNewInjectionFromShocks <= 0) || (kc[i].DtInternalEnergy <= 0) || (kp[i].Mass <= 0)) { kc[i].DtCREgyNewInjectionFromShocks = 0; }
        if(kc[i].DtCREgyNewInjectionFromShocks > 0) {
            double dtThermal = kc[i].DtInternalEnergy * kp[i].Mass;
            kc[i].DtCREgyNewInjectionFromShocks = DMIN(kc[i].DtCREgyNewInjectionFromShocks, 0.5 * dtThermal);
            kc[i].DtInternalEnergy = (dtThermal - kc[i].DtCREgyNewInjectionFromShocks) / kp[i].Mass;
        }
#endif
#endif /* COSMIC_RAY_FLUID */

#ifdef GALSF_SUBGRID_WINDS
        if(kc[i].DelayTime > 0) {
            kc[i].HydroAccel = {};
            kc[i].DtInternalEnergy = 0;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2) && defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
            kc[i].DtInternalEnergy_FromConduction = 0;
#endif
            double windspeed = sqrt(2 * All.WindEnergyFraction * All.FactorSN * All.EgySpecSN / (1 - All.FactorSN) / All.WindEfficiency) * All.Time;
            windspeed *= k_fac_mu;
            double rkern_c = pow(All.WindFreeTravelDensFac * All.PhysDensThresh / (kc[i].Density * All.cf_a3inv), (1. / 3.));
            kc[i].MaxSignalVel = rkern_c * DMAX((2 * windspeed), kc[i].MaxSignalVel);
        }
#endif

#ifdef BOX_BND_PARTICLES
        if(kp[i].ID == 0) {
#ifdef GENERAL_RELATIVITY
            kc[i].DtMomentum = {};
            kc[i].DtEnergy = 0;
            kc[i].DtVolume = 0;
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
            kc[i].DtMass = 0;
            kc[i].dMass = 0;
            kc[i].GravWorkTerm = {};
#endif
            kc[i].DtInternalEnergy = 0;
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2) && defined(TWO_TEMPERATURE_PLASMA) && (TWO_TEMPERATURE_PLASMA & 4) && defined(CONDUCTION)
            kc[i].DtInternalEnergy_FromConduction = 0;
#endif
            kc[i].HydroAccel = {};
#ifdef MAGNETIC
            kc[i].DtB = {};
#ifdef DIVBCLEANING_DEDNER
            kc[i].DtB_PhiCorr = {};
            kc[i].DtPhi = 0;
#endif
#endif
#ifdef SPH_BND_BFLD
            kc[i].B = {};
#endif
        }
#endif
    });
    exec.fence("hf_final_gpu");
    gizmo_gpu_check_last_error("hf_final_gpu", n_act, 0);
    hf_trim_oversized_act_dev();
    return 1;
    } catch(const std::exception &) {
        try { exec.fence("hf_final_gpu_err"); }
        catch(const std::exception &) {}
        hf_trim_oversized_act_dev();
        gizmo_request_controlled_stop(90009001, "hf_final_gpu: kernel launch or fence failed", __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
#else
    return 0;
#endif
}

int hydro_corridor_count_active_gas_gpu(const int *active_list, int n_act,
                                        long long *out_gas_with_mass,
                                        long long *out_gas_all)
{
    if(n_act <= 0 || !active_list || !out_gas_with_mass || !out_gas_all) { return 0; }
    if(!gizmo_particle_storage_is_device_resident()
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n_act)) {
        return 0;
    }
    const Kokkos::DefaultExecutionSpace exec;
    const int *d_act = hf_stage_active_list_dev(exec, active_list, n_act);
    if(!d_act) { return 0; }
    const struct particle_data *kp = P;
    uint64_t packed = 0;
    try {
        Kokkos::parallel_reduce("corridor_active_gas_cnt", Kokkos::RangePolicy<>(exec, 0, n_act),
            KOKKOS_LAMBDA(const int k, uint64_t &sum) {
                const int ii = d_act[k];
                if(kp[ii].Type == 0) {
                    sum += (1ULL << 32) + ((kp[ii].Mass > 0) ? 1ULL : 0ULL);
                }
            }, packed);
        exec.fence("corridor_active_gas_cnt");
    } catch(const std::exception &) {
        try { exec.fence("corridor_active_gas_cnt_err"); }
        catch(const std::exception &) {}
        hf_trim_oversized_act_dev();
        return 0;
    }
    hf_trim_oversized_act_dev();
    *out_gas_with_mass = (long long)(packed & 0xFFFFFFFFULL);
    *out_gas_all       = (long long)(packed >> 32);
    return 1;
}

int hydro_corridor_gather_query_radii_gpu(const int *active_list, const int *dev_active,
                                          int n_rows, double safety, double *out_radii)
{
    if(n_rows <= 0 || !out_radii || (!active_list && !dev_active)) { return 0; }
    if(!gizmo_particle_storage_is_device_resident()
       || !gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n_rows)) {
        return 0;
    }
    const Kokkos::DefaultExecutionSpace exec;
    const size_t rad_b = (size_t)n_rows * sizeof(double);
    if(!gizmo_device_has_room(rad_b, 0.5)) { return 0; }
    double *d_rad = (double *) gizmo_gpu_alloc_device(rad_b, "corridor_qrad_dev");
    if(!d_rad) { return 0; }
    const int *d_act = dev_active ? dev_active : hf_stage_active_list_dev(exec, active_list, n_rows);
    if(!d_act) {
        gizmo_gpu_free_device_unfenced(d_rad);
        return 0;
    }
    const struct particle_data *kp = P;
    bool ok = true;
    try {
        Kokkos::parallel_for("corridor_gather_qrad", Kokkos::RangePolicy<>(exec, 0, n_rows),
            KOKKOS_LAMBDA(const int aa) {
                d_rad[aa] = safety * (double)kp[d_act[aa]].KernelRadius;
            });
        exec.fence("corridor_gather_qrad_fence");
        if(gizmo_gpu_check_last_error("corridor_gather_qrad", n_rows, 0)) { ok = false; }
    } catch(...) {
        try { exec.fence("corridor_gather_qrad_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "hydro_corridor_gather_query_radii_gpu: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        ok = false;
    }
    if(ok && !gizmo_gpu_copy_from_device_staged(out_radii, d_rad, rad_b)) { ok = false; }
    gizmo_gpu_free_device_unfenced(d_rad);
    if(!dev_active) { hf_trim_oversized_act_dev(); }
    return ok ? 1 : 0;
}

#ifdef HYDRO_CORRIDOR_COMPACT_IMPORT
int corridor_import_pack_device(const int *d_slots, char *d_buf, int n, size_t rb)
{
    const bool piggyback_home = (rb == sizeof(int) + sizeof(struct corridor_import_payload));
    if((rb != sizeof(struct corridor_import_payload) && !piggyback_home)
       || !gizmo_particle_storage_is_device_resident()) {
        return 0;
    }
    if(!d_slots && !d_buf && n == 0) { return 1; }
    if(n <= 0) { return 1; }
    const struct particle_data *P_d = P;
    const struct gas_cell_data *C_d = CellP;
    const int ngas = N_gas;
    const int ntot = NumPart;
    try {
        Kokkos::parallel_for("corridor_import_pack_dev", Kokkos::RangePolicy<>(0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                struct corridor_import_payload rec;
                char *dst = d_buf + (size_t)k * rb;
                if(piggyback_home) {
                    memcpy(dst, &s, sizeof(int));
                    if(s < 0 || s >= ntot) { memset(dst + sizeof(int), 0, sizeof(rec)); return; }
                    corridor_import_pack_one(P_d, C_d, ngas, s, rec);
                    memcpy(dst + sizeof(int), &rec, sizeof(rec));
                } else {
                    if(s < 0 || s >= ntot) { memset(dst, 0, sizeof(rec)); return; }
                    corridor_import_pack_one(P_d, C_d, ngas, s, rec);
                    memcpy(dst, &rec, sizeof(rec));
                }
            });
        Kokkos::fence("corridor_import_pack_dev_fence");
        if(gizmo_gpu_check_last_error("corridor_import_pack_dev", n, 0)) { return -1; }
    } catch(...) {
        try { Kokkos::fence("corridor_import_pack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "corridor_import_pack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "corridor_import_pack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    return 1;
}

int corridor_import_unpack_device(const int *d_slots, const char *d_buf, int n, size_t rb,
                                  const int * /*h_slots*/, int /*class_id*/)
{
    const bool piggyback_home = (rb == sizeof(int) + sizeof(struct corridor_import_payload));
    if((rb != sizeof(struct corridor_import_payload) && !piggyback_home)
       || !gizmo_particle_storage_is_device_resident()) {
        return 0;
    }
    if(n == -2) { return 1; }
    if(!d_slots && !d_buf && n == 0) { return 1; }
    if(n <= 0) { return 1; }
    struct particle_data *P_d = P;
    struct gas_cell_data *C_d = CellP;
    /* Note: during fresh ghost import, NumPart has not yet been incremented by total_recv,
     * so destination slots live in [NumPart_before_ghost, All.MaxPart) (already capacity-checked). */
    const int max_p = All.MaxPart;
    const int max_c = All.MaxPartGas;
    try {
        Kokkos::parallel_for("corridor_import_unpack_dev", Kokkos::RangePolicy<>(0, n),
            KOKKOS_LAMBDA(const int k) {
                const int s = d_slots[k];
                if(s < 0 || s >= max_p) { return; }
                struct corridor_import_payload rec;
                const char *src = d_buf + (size_t)k * rb;
                memcpy(&rec, src + (piggyback_home ? sizeof(int) : 0), sizeof(rec));
                corridor_import_unpack_one(P_d, C_d, max_c, s, rec);
            });
        Kokkos::fence("corridor_import_unpack_dev_fence");
        if(gizmo_gpu_check_last_error("corridor_import_unpack_dev", n, 0)) { return -1; }
    } catch(...) {
        try { Kokkos::fence("corridor_import_unpack_dev_recover"); }
        catch(...) {
            gizmo_fatal_hard_exit_reviewed(90009003,
                "corridor_import_unpack_device: recovery fence failed",
                __FILE__, __LINE__, __FUNCTION__);
        }
        gizmo_request_controlled_stop(90009001, "corridor_import_unpack_device: kernel failed",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    return 1;
}
#endif /* HYDRO_CORRIDOR_COMPACT_IMPORT */

/* ============================================================================
 * merge_accum — peer-rank accum reduction (Mode B remote). Additive for
 * Acc / DtInternalEnergy / DtMass / dMass / GravWorkTerm / Dyield /
 * Dt_Rad_* / DtB / Face_Area / divB / CR fields. MAX for MaxSignalVel /
 * MaxShockMachNumber / MaxKineticEnergyNgb. Mirrors apply_active_writeback's
 * #ifdef coverage exactly so the runner's "merge across peers then apply"
 * fold composes correctly.
 * ========================================================================== */


/* ============================================================================
 * Toplevel: hydro_force
 *
 * Sequence:
 *   1. hydro_force_initial_operations_preloop()  (verbatim host pre-processing)
 *   2. corridor ghost-value refresh, then consume the corridor CSR when
 *      published (Mode A, any rank count — see hydro_corridor.h) OR reuse
 *      gizmo_sym_active_indices (built upstream in gradients toplevel)
 *   3. run_neighbor_loop<HydroForceSpec>(args)  (runner handles ghost
 *      lifecycle bundle + apply_active_writeback + cleanup_device_context's
 *      need_wakeup OR-into-global)
 *   4. hydro_final_operations_and_cleanup()  (verbatim host post-processing)
 *   5. gizmo_hydro_cleanup_symlist_and_ghosts()  (corridor CSR teardown)
 *
 * Empty-globally case: if no active gas anywhere and corridor didn't
 * pre-build a CSR, skip the runner call but still run pre/post + cleanup
 * — same shape as gradients toplevel's nothing_to_do path. The legacy
 * walker also called these even on empty steps.
 * ========================================================================== */

/* Compact ghost record for pre_hydro_force corridor refresh: carries only the
 * fields written between the post-corridor-begin/pre_gradients sync and the
 * hydro_force pair kernel (gradients, diffusion/viscosity/conduction/non-ideal
 * MHD coefficients, RT kappa/flux-limiter, UV self-shielding, MaxSignalVel,
 * wakeup). Builds with exotic post-gradient writers fall back to the full
 * particle+cell refresh. */
#if !defined(MHD_MODIFIED_GRADIENT) && !defined(TURB_DIFF_DYNAMIC) \
    && !defined(HYDRO_SPH) && !defined(COSMIC_RAY_FLUID) \
    && !defined(SOLID_OWN_VELOCITY_GRADIENT) \
    && !defined(KERNEL_CRK_FACES) \
    && !(defined(RADTRANSFER) && defined(GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION)) \
    && !(defined(HYDRO_MESHLESS_FINITE_VOLUME) && (HYDRO_FIX_MESH_MOTION == 6)) \
    && !(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4)
#define HYDRO_CORRIDOR_COMPACT_PRE_HYDRO_REFRESH
struct pre_hydro_force_ghost_payload {
    decltype(CellP[0].Gradients) Gradients;
#ifdef GENERAL_RELATIVITY
    decltype(CellP[0].gr) gr;
#endif
    MyFloat MaxSignalVel;
    int     wakeup;
#ifdef EOS_ELASTIC
    decltype(CellP[0].Elastic_Stress_Tensor_Pred) Elastic_Stress_Tensor_Pred;
    decltype(CellP[0].RecentYieldMemory) RecentYieldMemory;
#ifdef EOS_ELASTIC_MELT
    decltype(CellP[0].StrengthFractionPred) StrengthFractionPred;
#endif
#ifdef EOS_DAMAGE_POROSITY
    decltype(CellP[0].Damage) Damage;
    decltype(CellP[0].Distention) Distention;
    decltype(CellP[0].ActiveCracks) ActiveCracks;
#endif
#endif
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
    MyDouble CBE_MaxSignalVel;
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    MyDouble Gradients_CBE_basis_moments[CBE_INTEGRATOR_NBASIS][CBE_INTEGRATOR_NMOMENTS][3];
    MyDouble Gradients_CBE_prev_rho[CBE_INTEGRATOR_NBASIS][3];
#endif
#endif
#ifdef MHD_CONSTRAINED_GRADIENT
    int     FlagForConstrainedGradients;
    Vec3<MyDouble> Face_Area;
#endif
#ifdef TURB_DIFFUSION
    MyFloat TD_DiffCoeff;
#endif
#if defined(CONDUCTION) || defined(TURB_DIFF_ENERGY)
    MyFloat Kappa_Conduction;
#endif
#if defined(VISCOSITY) || defined(TURB_DIFF_VELOCITY)
    MyFloat Eta_ShearViscosity;
    MyFloat Zeta_BulkViscosity;
#endif
#ifdef MHD_NON_IDEAL
    MyFloat Eta_MHD_OhmicResistivity_Coeff;
    MyFloat Eta_MHD_HallEffect_Coeff;
    MyFloat Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    Vec3<MyFloat> NonIdealMHDFluxPred;
#endif
#ifdef RADTRANSFER
    MyFloat Rad_Kappa[N_RT_FREQ_BINS];
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
    MyFloat CBE_Rad_moments_pred[N_RT_FREQ_BINS][CBE_INTEGRATOR_NBASIS][9];
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    float CBE_Rad_gradients[N_RT_FREQ_BINS][CBE_INTEGRATOR_NBASIS][9][3];
#endif
#ifdef RT_INFRARED
    MyFloat CBE_Rad_IR_S_pred[CBE_INTEGRATOR_NBASIS];
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    float CBE_Rad_IR_S_gradients[CBE_INTEGRATOR_NBASIS][3];
#endif
#endif
#endif
#if defined(RT_FLUXLIMITER) && defined(RT_COMPGRAD_EDDINGTON_TENSOR)
    MyFloat Rad_Flux_Limiter[N_RT_FREQ_BINS];
#endif
#ifdef RT_INFRARED
    MyFloat Radiation_Temperature;
    MyFloat Dust_Temperature;
#endif
#endif
#if defined(COOLING) && defined(GALSF_FB_FIRE_RT_LONGRANGE)
    MyFloat Rad_Flux_UV;
    MyFloat Rad_Flux_EUV;
#endif
#ifdef DO_DENSITY_AROUND_NONGAS_PARTICLES
    Vec3<MyFloat> GradRho;
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || (ADAPTIVE_GRAVSOFT_FORALL & 1)
    MyFloat AGS_zeta;
#endif
#if defined(TURB_DRIVING) || defined(OUTPUT_VORTICITY)
    Vec3<MyFloat> Vorticity;
#endif
#ifdef SPH_TP12_ARTIFICIAL_RESISTIVITY
    MyFloat Balpha;
#endif
#if (SINGLE_STAR_SINK_FORMATION & 4)
    MyFloat Density_Relative_Maximum_in_Kernel;
#endif
};

KOKKOS_INLINE_FUNCTION
static void pre_hydro_force_pack_one(const struct particle_data *P_d, const struct gas_cell_data *C_d,
                                     int ngas, int index, struct pre_hydro_force_ghost_payload &p)
{
    if(P_d[index].Type != 0 || index >= ngas) {
        p = {};
    } else {
        p.Gradients    = C_d[index].Gradients;
#ifdef GENERAL_RELATIVITY
        p.gr           = C_d[index].gr;
#endif
        p.MaxSignalVel = C_d[index].MaxSignalVel;
        p.wakeup       = P_d[index].wakeup;
#ifdef EOS_ELASTIC
        p.Elastic_Stress_Tensor_Pred = C_d[index].Elastic_Stress_Tensor_Pred;
        p.RecentYieldMemory = C_d[index].RecentYieldMemory;
#ifdef EOS_ELASTIC_MELT
        p.StrengthFractionPred = C_d[index].StrengthFractionPred;
#endif
#ifdef EOS_DAMAGE_POROSITY
        p.Damage = C_d[index].Damage; p.Distention = C_d[index].Distention; p.ActiveCracks = C_d[index].ActiveCracks;
#endif
#endif
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
        p.CBE_MaxSignalVel = C_d[index].CBE_MaxSignalVel;
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
        memcpy(p.Gradients_CBE_basis_moments, C_d[index].Gradients_CBE_basis_moments,
               sizeof(p.Gradients_CBE_basis_moments));
        memcpy(p.Gradients_CBE_prev_rho, C_d[index].Gradients_CBE_prev_rho,
               sizeof(p.Gradients_CBE_prev_rho));
#endif
#endif
#ifdef MHD_CONSTRAINED_GRADIENT
        p.FlagForConstrainedGradients = C_d[index].FlagForConstrainedGradients;
        p.Face_Area = C_d[index].Face_Area;
#endif
#ifdef TURB_DIFFUSION
        p.TD_DiffCoeff = C_d[index].TD_DiffCoeff;
#endif
#if defined(CONDUCTION) || defined(TURB_DIFF_ENERGY)
        p.Kappa_Conduction = C_d[index].Kappa_Conduction;
#endif
#if defined(VISCOSITY) || defined(TURB_DIFF_VELOCITY)
        p.Eta_ShearViscosity = C_d[index].Eta_ShearViscosity;
        p.Zeta_BulkViscosity = C_d[index].Zeta_BulkViscosity;
#endif
#ifdef MHD_NON_IDEAL
        p.Eta_MHD_OhmicResistivity_Coeff   = C_d[index].Eta_MHD_OhmicResistivity_Coeff;
        p.Eta_MHD_HallEffect_Coeff         = C_d[index].Eta_MHD_HallEffect_Coeff;
        p.Eta_MHD_AmbiPolarDiffusion_Coeff = C_d[index].Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
        p.NonIdealMHDFluxPred = C_d[index].NonIdealMHDFluxPred;
#endif
#ifdef RADTRANSFER
        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) { p.Rad_Kappa[kf] = C_d[index].Rad_Kappa[kf]; }
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
        memcpy(p.CBE_Rad_moments_pred,C_d[index].CBE_Rad_moments_pred,sizeof(p.CBE_Rad_moments_pred));
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
        memcpy(p.CBE_Rad_gradients,C_d[index].CBE_Rad_gradients,sizeof(p.CBE_Rad_gradients));
#endif
#ifdef RT_INFRARED
        memcpy(p.CBE_Rad_IR_S_pred,C_d[index].CBE_Rad_IR_S_pred,sizeof(p.CBE_Rad_IR_S_pred));
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
        memcpy(p.CBE_Rad_IR_S_gradients,C_d[index].CBE_Rad_IR_S_gradients,sizeof(p.CBE_Rad_IR_S_gradients));
#endif
#endif
#endif
#if defined(RT_FLUXLIMITER) && defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) { p.Rad_Flux_Limiter[kf] = C_d[index].Rad_Flux_Limiter[kf]; }
#endif
#ifdef RT_INFRARED
        p.Radiation_Temperature = C_d[index].Radiation_Temperature;
        p.Dust_Temperature      = C_d[index].Dust_Temperature;
#endif
#endif
#if defined(COOLING) && defined(GALSF_FB_FIRE_RT_LONGRANGE)
        p.Rad_Flux_UV  = C_d[index].Rad_Flux_UV;
        p.Rad_Flux_EUV = C_d[index].Rad_Flux_EUV;
#endif
#ifdef DO_DENSITY_AROUND_NONGAS_PARTICLES
        p.GradRho = P_d[index].GradRho;
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || (ADAPTIVE_GRAVSOFT_FORALL & 1)
        p.AGS_zeta = P_d[index].AGS_zeta;
#endif
#if defined(TURB_DRIVING) || defined(OUTPUT_VORTICITY)
        p.Vorticity = C_d[index].Vorticity;
#endif
#ifdef SPH_TP12_ARTIFICIAL_RESISTIVITY
        p.Balpha = C_d[index].Balpha;
#endif
#if (SINGLE_STAR_SINK_FORMATION & 4)
        p.Density_Relative_Maximum_in_Kernel = C_d[index].Density_Relative_Maximum_in_Kernel;
#endif
    }
}

KOKKOS_INLINE_FUNCTION
static void pre_hydro_force_unpack_one(struct particle_data *P_d, struct gas_cell_data *C_d,
                                       int max_gas, int index, const struct pre_hydro_force_ghost_payload &p)
{
    if(index < 0 || index >= max_gas || P_d[index].Type != 0) { return; }
    C_d[index].Gradients    = p.Gradients;
#ifdef GENERAL_RELATIVITY
    C_d[index].gr           = p.gr;
#endif
    C_d[index].MaxSignalVel = p.MaxSignalVel;
    P_d[index].wakeup       = p.wakeup;
#ifdef EOS_ELASTIC
    C_d[index].Elastic_Stress_Tensor_Pred = p.Elastic_Stress_Tensor_Pred;
    C_d[index].RecentYieldMemory = p.RecentYieldMemory;
#ifdef EOS_ELASTIC_MELT
    C_d[index].StrengthFractionPred = p.StrengthFractionPred;
#endif
#ifdef EOS_DAMAGE_POROSITY
    C_d[index].Damage = p.Damage; C_d[index].Distention = p.Distention; C_d[index].ActiveCracks = p.ActiveCracks;
#endif
#endif
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
    C_d[index].CBE_MaxSignalVel = p.CBE_MaxSignalVel;
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    memcpy(C_d[index].Gradients_CBE_basis_moments, p.Gradients_CBE_basis_moments,
           sizeof(p.Gradients_CBE_basis_moments));
    memcpy(C_d[index].Gradients_CBE_prev_rho, p.Gradients_CBE_prev_rho,
           sizeof(p.Gradients_CBE_prev_rho));
#endif
#endif
#ifdef MHD_CONSTRAINED_GRADIENT
    C_d[index].FlagForConstrainedGradients = p.FlagForConstrainedGradients;
    C_d[index].Face_Area = p.Face_Area;
#endif
#ifdef TURB_DIFFUSION
    C_d[index].TD_DiffCoeff = p.TD_DiffCoeff;
#endif
#if defined(CONDUCTION) || defined(TURB_DIFF_ENERGY)
    C_d[index].Kappa_Conduction = p.Kappa_Conduction;
#endif
#if defined(VISCOSITY) || defined(TURB_DIFF_VELOCITY)
    C_d[index].Eta_ShearViscosity = p.Eta_ShearViscosity;
    C_d[index].Zeta_BulkViscosity = p.Zeta_BulkViscosity;
#endif
#ifdef MHD_NON_IDEAL
    C_d[index].Eta_MHD_OhmicResistivity_Coeff   = p.Eta_MHD_OhmicResistivity_Coeff;
    C_d[index].Eta_MHD_HallEffect_Coeff         = p.Eta_MHD_HallEffect_Coeff;
    C_d[index].Eta_MHD_AmbiPolarDiffusion_Coeff = p.Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    C_d[index].NonIdealMHDFluxPred = p.NonIdealMHDFluxPred;
#endif
#ifdef RADTRANSFER
    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) { C_d[index].Rad_Kappa[kf] = p.Rad_Kappa[kf]; }
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
    memcpy(C_d[index].CBE_Rad_moments_pred,p.CBE_Rad_moments_pred,sizeof(p.CBE_Rad_moments_pred));
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    memcpy(C_d[index].CBE_Rad_gradients,p.CBE_Rad_gradients,sizeof(p.CBE_Rad_gradients));
#endif
#ifdef RT_INFRARED
    memcpy(C_d[index].CBE_Rad_IR_S_pred,p.CBE_Rad_IR_S_pred,sizeof(p.CBE_Rad_IR_S_pred));
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    memcpy(C_d[index].CBE_Rad_IR_S_gradients,p.CBE_Rad_IR_S_gradients,sizeof(p.CBE_Rad_IR_S_gradients));
#endif
#endif
#endif
#if defined(RT_FLUXLIMITER) && defined(RT_COMPGRAD_EDDINGTON_TENSOR)
    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) { C_d[index].Rad_Flux_Limiter[kf] = p.Rad_Flux_Limiter[kf]; }
#endif
#ifdef RT_INFRARED
    C_d[index].Radiation_Temperature = p.Radiation_Temperature;
    C_d[index].Dust_Temperature      = p.Dust_Temperature;
#endif
#endif
#if defined(COOLING) && defined(GALSF_FB_FIRE_RT_LONGRANGE)
    C_d[index].Rad_Flux_UV  = p.Rad_Flux_UV;
    C_d[index].Rad_Flux_EUV = p.Rad_Flux_EUV;
#endif
#ifdef DO_DENSITY_AROUND_NONGAS_PARTICLES
    P_d[index].GradRho = p.GradRho;
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || (ADAPTIVE_GRAVSOFT_FORALL & 1)
    P_d[index].AGS_zeta = p.AGS_zeta;
#endif
#if defined(TURB_DRIVING) || defined(OUTPUT_VORTICITY)
    C_d[index].Vorticity = p.Vorticity;
#endif
#ifdef SPH_TP12_ARTIFICIAL_RESISTIVITY
    C_d[index].Balpha = p.Balpha;
#endif
#if (SINGLE_STAR_SINK_FORMATION & 4)
    C_d[index].Density_Relative_Maximum_in_Kernel = p.Density_Relative_Maximum_in_Kernel;
#endif
}

static void pre_hydro_force_ghost_pack(int index, char *dst)
{
    struct pre_hydro_force_ghost_payload p;
    pre_hydro_force_pack_one(P, CellP, N_gas, index, p);
    memcpy(dst, &p, sizeof(p));
}

static void pre_hydro_force_ghost_unpack(int index, const char *src)
{
    struct pre_hydro_force_ghost_payload p;
    memcpy(&p, src, sizeof(p));
    pre_hydro_force_unpack_one(P, CellP, All.MaxPartGas, index, p);
}

static int pre_hydro_force_ghost_pack_device(const int *d_slots, char *d_buf, int n, size_t rb)
{
    if(rb != sizeof(struct pre_hydro_force_ghost_payload) || !gizmo_particle_storage_is_device_resident()) {return 0;}
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    const struct particle_data *P_d = P;
    const struct gas_cell_data *C_d = CellP;
    const int ngas = N_gas;
    auto *dst_arr = reinterpret_cast<struct pre_hydro_force_ghost_payload *>(d_buf);
    try {
        Kokkos::parallel_for("pre_hydro_force_pack_dev", Kokkos::RangePolicy<>(0, n),
            KOKKOS_LAMBDA(const int k) {
                struct pre_hydro_force_ghost_payload rec;
                pre_hydro_force_pack_one(P_d, C_d, ngas, d_slots[k], rec);
                dst_arr[k] = rec;
            });
        Kokkos::fence();
    } catch(...) {
        gizmo_request_controlled_stop(90009001, "pre_hydro_force_ghost_pack_device: kernel failed", __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    return 1;
}

static int pre_hydro_force_ghost_unpack_device(const int *d_slots, const char *d_buf, int n, size_t rb,
                                               const int * /*h_slots*/, int /*class_id*/)
{
    if(rb != sizeof(struct pre_hydro_force_ghost_payload) || !gizmo_particle_storage_is_device_resident()) {return 0;}
    if(n == -2) {return 1;} /* unpack_device fences before returning, so no async work remains */
    if(!d_slots && !d_buf && n == 0) {return 1;}
    if(n <= 0) {return 1;}
    struct particle_data *P_d = P;
    struct gas_cell_data *C_d = CellP;
    const int max_gas = All.MaxPartGas;
    const auto *src_arr = reinterpret_cast<const struct pre_hydro_force_ghost_payload *>(d_buf);
    try {
        Kokkos::parallel_for("pre_hydro_force_unpack_dev", Kokkos::RangePolicy<>(0, n),
            KOKKOS_LAMBDA(const int k) {
                pre_hydro_force_unpack_one(P_d, C_d, max_gas, d_slots[k], src_arr[k]);
            });
        Kokkos::fence();
    } catch(...) {
        gizmo_request_controlled_stop(90009001, "pre_hydro_force_ghost_unpack_device: kernel failed", __FILE__, __LINE__, __FUNCTION__);
        return 1;
    }
    return 1;
}
#endif /* compact pre_hydro_force guard */

size_t hydro_corridor_pre_hydro_force_payload_bytes(void)
{
#ifdef HYDRO_CORRIDOR_COMPACT_PRE_HYDRO_REFRESH
    return sizeof(struct pre_hydro_force_ghost_payload);
#else
    return 0;
#endif
}

void hydro_force(void)
{
    cpu_charge(CPU_MISC, measure_time());
    double t00_truestart = my_second();
    double t_preloop_start = my_second();
    hydro_force_initial_operations_preloop();
    double t_preloop = timediff(t_preloop_start, my_second());
    (void)t_preloop;

    /* Corridor ghost refresh FIRST, view fetch AFTER: owner-side values
     * changed since the last corridor refresh (gradients results, MG
     * gradient correction, dynamic-diffusion calc), and intervening loops'
     * own runner import+cleanup may have torn the corridor pool down — the
     * refresh re-imports and republishes the CSR view, so a fetch before it
     * would be stale. No-op on Mode B / unpublished corridor. */
#ifdef HYDRO_CORRIDOR_COMPACT_PRE_HYDRO_REFRESH
    {
        static const struct ghost_compact_record pre_hydro_rec = {
            sizeof(struct pre_hydro_force_ghost_payload),
            pre_hydro_force_ghost_pack,
            pre_hydro_force_ghost_unpack,
            NULL, NULL,
            pre_hydro_force_ghost_pack_device,
            pre_hydro_force_ghost_unpack_device
        };
        gizmo_hydro_corridor_refresh_ghost_values_compact_active_gas("pre_hydro_force", &pre_hydro_rec);
    }
#else
    gizmo_hydro_corridor_refresh_ghost_values("pre_hydro_force");
#endif
    const nlr_external_csr        *corridor_csr  = gizmo_hydro_corridor_external_csr();
    const GizmoHydroCorridorMode   corridor_mode = gizmo_hydro_corridor_get_mode();

    const bool nothing_to_do =
        (corridor_csr == nullptr) && (!gizmo_sym_any_active_global);

    if(!nothing_to_do) {
        neighbor_loop_args args = nlr_default_args();
        if(corridor_csr != nullptr) {
            args.active_list       = corridor_csr->active_indices;
            args.num_active        = corridor_csr->num_active;
            args.external_csr      = corridor_csr;
            args.dispatch_override = NlrForceMode::A;
        } else {
            /* Mode B (request-driven, no corridor CSR): corridor-built
             * active list. Mode A always publishes a view when there is
             * active gas; reaching here in Mode A is a corridor sequencing
             * bug — fail loudly, never quietly rebuild (dual path retired). */
            if(corridor_mode == GizmoHydroCorridorMode::MODE_A) {
                printf("FATAL: hydro_force in Mode A with active gas but no published corridor CSR on task %d.\n", ThisTask);
                fflush(stdout);
                endrun(7317);
            }
            args.active_list = gizmo_sym_active_indices;
            args.num_active  = gizmo_sym_num_active;
            if(corridor_mode == GizmoHydroCorridorMode::MODE_B) {
                args.dispatch_override = NlrForceMode::B;
                args.global_active_known_nonempty = true;
            }
        }
        run_neighbor_loop<HydroForceSpec>(args);
    }

    /* Model 2 requests authoritative shock endpoints to estimate crossing
     * balances. The closing kick and cooling pay them from applied heat. */
    cr_shock_surface_reconstruction();

    double t_postloop_start = my_second();
    hydro_final_operations_and_cleanup();
    double t_postloop = timediff(t_postloop_start, my_second());
    (void)t_postloop;

    gizmo_hydro_cleanup_symlist_and_ghosts();

    double t1 = my_second(); cpu_chain_sync(t1);
    (void)t1; (void)t00_truestart;
}
