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
#include "../system/gpu_particles_arena.h"
#include "../mesh/kernel.h"                   /* MUST precede hydro_force_loop.h
                                                * — kernel.h has no include guards */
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
 * (released before Kokkos::finalize() via hydro_force_device_ctx_pool_release()). */
static int *g_hf_tb_uvm = nullptr;
static int *g_hf_nw_uvm = nullptr;
static int  g_hf_last_call_had_wakeup = 1;   /* conservative default; cleared by cleanup_device_context when *need_wakeup_uvm==0 */

void hydro_force_device_ctx_pool_release(void)
{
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
    && !defined(SOLID_OWN_VELOCITY_GRADIENT) && !defined(EOS_ELASTIC) \
    && !defined(KERNEL_CRK_FACES) \
    && !(defined(RADTRANSFER) && defined(GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION)) \
    && !(defined(HYDRO_MESHLESS_FINITE_VOLUME) && (HYDRO_FIX_MESH_MOTION == 6)) \
    && !(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4)
#define HYDRO_CORRIDOR_COMPACT_PRE_HYDRO_REFRESH
struct pre_hydro_force_ghost_payload {
    decltype(CellP[0].Gradients) Gradients;
    MyFloat MaxSignalVel;
    int     wakeup;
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

static void pre_hydro_force_ghost_pack(int index, char *dst)
{
    struct pre_hydro_force_ghost_payload p;
    if(P[index].Type != 0 || index >= N_gas) {
        memset(&p, 0, sizeof(p));
    } else {
        p.Gradients    = CellP[index].Gradients;
        p.MaxSignalVel = CellP[index].MaxSignalVel;
        p.wakeup       = P[index].wakeup;
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
        p.CBE_MaxSignalVel = CellP[index].CBE_MaxSignalVel;
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
        memcpy(p.Gradients_CBE_basis_moments, CellP[index].Gradients_CBE_basis_moments,
               sizeof(p.Gradients_CBE_basis_moments));
        memcpy(p.Gradients_CBE_prev_rho, CellP[index].Gradients_CBE_prev_rho,
               sizeof(p.Gradients_CBE_prev_rho));
#endif
#endif
#ifdef MHD_CONSTRAINED_GRADIENT
        p.FlagForConstrainedGradients = CellP[index].FlagForConstrainedGradients;
        p.Face_Area = CellP[index].Face_Area;
#endif
#ifdef TURB_DIFFUSION
        p.TD_DiffCoeff = CellP[index].TD_DiffCoeff;
#endif
#if defined(CONDUCTION) || defined(TURB_DIFF_ENERGY)
        p.Kappa_Conduction = CellP[index].Kappa_Conduction;
#endif
#if defined(VISCOSITY) || defined(TURB_DIFF_VELOCITY)
        p.Eta_ShearViscosity = CellP[index].Eta_ShearViscosity;
        p.Zeta_BulkViscosity = CellP[index].Zeta_BulkViscosity;
#endif
#ifdef MHD_NON_IDEAL
        p.Eta_MHD_OhmicResistivity_Coeff   = CellP[index].Eta_MHD_OhmicResistivity_Coeff;
        p.Eta_MHD_HallEffect_Coeff         = CellP[index].Eta_MHD_HallEffect_Coeff;
        p.Eta_MHD_AmbiPolarDiffusion_Coeff = CellP[index].Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
        p.NonIdealMHDFluxPred = CellP[index].NonIdealMHDFluxPred;
#endif
#ifdef RADTRANSFER
        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) { p.Rad_Kappa[kf] = CellP[index].Rad_Kappa[kf]; }
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
        memcpy(p.CBE_Rad_moments_pred,CellP[index].CBE_Rad_moments_pred,sizeof(p.CBE_Rad_moments_pred));
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
        memcpy(p.CBE_Rad_gradients,CellP[index].CBE_Rad_gradients,sizeof(p.CBE_Rad_gradients));
#endif
#ifdef RT_INFRARED
        memcpy(p.CBE_Rad_IR_S_pred,CellP[index].CBE_Rad_IR_S_pred,sizeof(p.CBE_Rad_IR_S_pred));
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
        memcpy(p.CBE_Rad_IR_S_gradients,CellP[index].CBE_Rad_IR_S_gradients,sizeof(p.CBE_Rad_IR_S_gradients));
#endif
#endif
#endif
#if defined(RT_FLUXLIMITER) && defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) { p.Rad_Flux_Limiter[kf] = CellP[index].Rad_Flux_Limiter[kf]; }
#endif
#ifdef RT_INFRARED
        p.Radiation_Temperature = CellP[index].Radiation_Temperature;
        p.Dust_Temperature      = CellP[index].Dust_Temperature;
#endif
#endif
#if defined(COOLING) && defined(GALSF_FB_FIRE_RT_LONGRANGE)
        p.Rad_Flux_UV  = CellP[index].Rad_Flux_UV;
        p.Rad_Flux_EUV = CellP[index].Rad_Flux_EUV;
#endif
#ifdef DO_DENSITY_AROUND_NONGAS_PARTICLES
        p.GradRho = P[index].GradRho;
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || (ADAPTIVE_GRAVSOFT_FORALL & 1)
        p.AGS_zeta = P[index].AGS_zeta;
#endif
#if defined(TURB_DRIVING) || defined(OUTPUT_VORTICITY)
        p.Vorticity = CellP[index].Vorticity;
#endif
#ifdef SPH_TP12_ARTIFICIAL_RESISTIVITY
        p.Balpha = CellP[index].Balpha;
#endif
#if (SINGLE_STAR_SINK_FORMATION & 4)
        p.Density_Relative_Maximum_in_Kernel = CellP[index].Density_Relative_Maximum_in_Kernel;
#endif
    }
    memcpy(dst, &p, sizeof(p));
}

static void pre_hydro_force_ghost_unpack(int index, const char *src)
{
    if(P[index].Type != 0) { return; }
    struct pre_hydro_force_ghost_payload p;
    memcpy(&p, src, sizeof(p));
    CellP[index].Gradients    = p.Gradients;
    CellP[index].MaxSignalVel = p.MaxSignalVel;
    P[index].wakeup           = p.wakeup;
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
    CellP[index].CBE_MaxSignalVel = p.CBE_MaxSignalVel;
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    memcpy(CellP[index].Gradients_CBE_basis_moments, p.Gradients_CBE_basis_moments,
           sizeof(p.Gradients_CBE_basis_moments));
    memcpy(CellP[index].Gradients_CBE_prev_rho, p.Gradients_CBE_prev_rho,
           sizeof(p.Gradients_CBE_prev_rho));
#endif
#endif
#ifdef MHD_CONSTRAINED_GRADIENT
    CellP[index].FlagForConstrainedGradients = p.FlagForConstrainedGradients;
    CellP[index].Face_Area = p.Face_Area;
#endif
#ifdef TURB_DIFFUSION
    CellP[index].TD_DiffCoeff = p.TD_DiffCoeff;
#endif
#if defined(CONDUCTION) || defined(TURB_DIFF_ENERGY)
    CellP[index].Kappa_Conduction = p.Kappa_Conduction;
#endif
#if defined(VISCOSITY) || defined(TURB_DIFF_VELOCITY)
    CellP[index].Eta_ShearViscosity = p.Eta_ShearViscosity;
    CellP[index].Zeta_BulkViscosity = p.Zeta_BulkViscosity;
#endif
#ifdef MHD_NON_IDEAL
    CellP[index].Eta_MHD_OhmicResistivity_Coeff   = p.Eta_MHD_OhmicResistivity_Coeff;
    CellP[index].Eta_MHD_HallEffect_Coeff         = p.Eta_MHD_HallEffect_Coeff;
    CellP[index].Eta_MHD_AmbiPolarDiffusion_Coeff = p.Eta_MHD_AmbiPolarDiffusion_Coeff;
#endif
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
    CellP[index].NonIdealMHDFluxPred = p.NonIdealMHDFluxPred;
#endif
#ifdef RADTRANSFER
    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) { CellP[index].Rad_Kappa[kf] = p.Rad_Kappa[kf]; }
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
    memcpy(CellP[index].CBE_Rad_moments_pred,p.CBE_Rad_moments_pred,sizeof(p.CBE_Rad_moments_pred));
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    memcpy(CellP[index].CBE_Rad_gradients,p.CBE_Rad_gradients,sizeof(p.CBE_Rad_gradients));
#endif
#ifdef RT_INFRARED
    memcpy(CellP[index].CBE_Rad_IR_S_pred,p.CBE_Rad_IR_S_pred,sizeof(p.CBE_Rad_IR_S_pred));
#ifdef CBE_INTEGRATOR_WITHGRADIENTS
    memcpy(CellP[index].CBE_Rad_IR_S_gradients,p.CBE_Rad_IR_S_gradients,sizeof(p.CBE_Rad_IR_S_gradients));
#endif
#endif
#endif
#if defined(RT_FLUXLIMITER) && defined(RT_COMPGRAD_EDDINGTON_TENSOR)
    for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) { CellP[index].Rad_Flux_Limiter[kf] = p.Rad_Flux_Limiter[kf]; }
#endif
#ifdef RT_INFRARED
    CellP[index].Radiation_Temperature = p.Radiation_Temperature;
    CellP[index].Dust_Temperature      = p.Dust_Temperature;
#endif
#endif
#if defined(COOLING) && defined(GALSF_FB_FIRE_RT_LONGRANGE)
    CellP[index].Rad_Flux_UV  = p.Rad_Flux_UV;
    CellP[index].Rad_Flux_EUV = p.Rad_Flux_EUV;
#endif
#ifdef DO_DENSITY_AROUND_NONGAS_PARTICLES
    P[index].GradRho = p.GradRho;
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || (ADAPTIVE_GRAVSOFT_FORALL & 1)
    P[index].AGS_zeta = p.AGS_zeta;
#endif
#if defined(TURB_DRIVING) || defined(OUTPUT_VORTICITY)
    CellP[index].Vorticity = p.Vorticity;
#endif
#ifdef SPH_TP12_ARTIFICIAL_RESISTIVITY
    CellP[index].Balpha = p.Balpha;
#endif
#if (SINGLE_STAR_SINK_FORMATION & 4)
    CellP[index].Density_Relative_Maximum_in_Kernel = p.Density_Relative_Maximum_in_Kernel;
#endif
}
#endif /* compact pre_hydro_force guard */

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
            pre_hydro_force_ghost_unpack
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
