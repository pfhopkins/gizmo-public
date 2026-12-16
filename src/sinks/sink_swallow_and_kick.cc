/*! \file sink_swallow_and_kick.c
*  \brief routines for gas accretion onto sink particles, and sink particle mergers
*/
/* Stdlib + Kokkos must precede any project header (allvars.h macros may
 * conflict with stdlib names). */
#include <mpi.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"  /* MUST precede allvars.h: installs device-pass `#define All AllDeviceMirror` redirect before cell_data.h is parsed */
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../system/gpu_particles_arena.h"
#include "../mesh/kernel.h"
#include "../mesh/mode_b_local_walker.h"
#include "../mesh/ghost_writeback.h"
#include "../mesh/ghost_symlist_lifecycle.h"
#include "../mesh/neighbor_loop_runner.h"
#include "../mesh/gpu_neighbor_list.h" /* gizmo_mark_kernel_radius_dirty_* */
#include "../core/wakeup_sidecar.h"
#include "../core/predict_functions.h"
#include "sink_functions.h"
#include "sink_swk_loop.h"
#include "../declarations/gpu_rng.h"
#if defined(COSMIC_RAY_FLUID) && defined(CR_DYNAMICAL_INJECTION_IN_SNE) && defined(GALSF_FB_MECHANICAL_SNE_SPAWN)
#include "../eos/cosmic_ray_fluid/cosmic_ray_functions.h"
#endif
/*
* This file is largely written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
* see notes in sink.c for details on code history.
*/


#ifdef SINK_PARTICLES // top-level flag [needs to be here to prevent compiler breaking when this is not active] //


static int N_gas_swallowed, N_star_swallowed, N_dm_swallowed, N_sink_swallowed;

#ifdef SINK_ALPHADISK_ACCRETION
#define out_accreted_Sink_Mass_alphaornot out.accreted_Sink_Mass_reservoir
#else
#define out_accreted_Sink_Mass_alphaornot out.accreted_Sink_Mass
#endif





/* Host-side fill of SinkSwallowLocalIn for source particle i. Mirrors
 * legacy sink_swallow_local_fill from sinks/sink_swallow_and_kick_gpu.cc:47-87,
 * with one addition: precomputed mom_budget under SINK_CALC_LOCAL_ANGLEWEIGHTS
 * (sink_lum_bol is host-only). */
static void sink_swk_fill_local(int i, struct SinkSwallowLocalIn *loc)
{
    int j_tempinfo = sink_tempinfo_index(i, __FUNCTION__);
    loc->Pos             = P[i].Pos;
    loc->Vel             = P[i].Vel;
    loc->KernelRadius    = P[i].KernelRadius;
    loc->Mass            = P[i].Mass;
    loc->Sink_Mass       = P[i].Sink_Mass;
    loc->ID              = P[i].ID;
    loc->claim_token     = gizmo_claim_token(ThisTask, i);
    loc->ID_child_number = P[i].ID_child_number;
    loc->ID_generation   = P[i].ID_generation;
    loc->Mdot            = P[i].Sink_Mdot;
#if defined(SINK_CALC_LOCAL_ANGLEWEIGHTS) || defined(SINK_WIND_KICK)
#if defined(SINK_FOLLOW_ACCRETED_ANGMOM)
    loc->Jgas_in_Kernel = P[i].Sink_Specific_AngMom;
#else
    loc->Jgas_in_Kernel = SinkTempInfo[j_tempinfo].Jgas_in_Kernel;
#endif
#endif
#ifdef SINK_ALPHADISK_ACCRETION
    loc->Sink_Mass_Reservoir = P[i].Sink_Mass_Reservoir;
#endif
#if defined(SINK_CALC_LOCAL_ANGLEWEIGHTS)
    loc->Sink_angle_weighted_kernel_sum = SinkTempInfo[j_tempinfo].Sink_angle_weighted_kernel_sum;
#endif
    loc->Dt = (MyFloat)get_particle_feedback_timestep_in_physical(i, P);
#ifdef SINK_INTERACT_ON_GAS_TIMESTEP
    loc->Dt = P[i].dt_since_last_gas_search;
#endif
#if defined(SINK_RETURN_ANGMOM_TO_GAS)
    loc->Sink_Specific_AngMom = P[i].Sink_Specific_AngMom;
    loc->angmom_norm_topass_in_swallowloop = SinkTempInfo[j_tempinfo].angmom_norm_topass_in_swallowloop;
#endif
#if defined(SINK_RETURN_BFLUX)
    loc->B = P[i].B;
    loc->kernel_norm_topass_in_swallowloop = SinkTempInfo[j_tempinfo].kernel_norm_topass_in_swallowloop;
#endif
#ifdef SINGLE_STAR_FB_LOCAL_RP
    loc->Luminosity = (MyFloat)sink_lum_bol(loc->Mdot, loc->Sink_Mass, i);
#endif
#if defined(SINK_CALC_LOCAL_ANGLEWEIGHTS)
#if defined(SINGLE_STAR_FB_LOCAL_RP)
    loc->mom_budget = (MyFloat)((double)loc->Luminosity * (double)loc->Dt / C_LIGHT_CODE);
#else
    /* The particle index is required, not optional: with a protostellar-evolution
     * model the luminosity is a cached per-star quantity read from the particle,
     * and the accretion rate and mass arguments are not used at all. */
    loc->mom_budget = (MyFloat)(sink_lum_bol((double)loc->Mdot, (double)loc->Sink_Mass, i)
                                 * (double)loc->Dt / C_LIGHT_CODE);
#endif
#endif
}


/* Caller-side scatter from per-active accum into SinkTempInfo + globals.
 * Mirrors legacy sink_swallow_apply_out (sink_swallow_and_kick_gpu.cc:92-132)
 * including the StellarAge MIN-replace from out.Accreted_Age. */
static void sink_swk_scatter(const int *active_list, int num_active,
                              const struct SinkSwallowOut *per_active_accum,
                              int *N_gas_sw, int *N_sink_sw,
                              int *N_star_sw, int *N_dm_sw)
{
    *N_gas_sw = *N_sink_sw = *N_star_sw = *N_dm_sw = 0;
    for(int a = 0; a < num_active; a++) {
        int i = active_list[a];
        const struct SinkSwallowOut& out = per_active_accum[a];
        int t = sink_tempinfo_index(i, __FUNCTION__);

#define SCATTER_ADD(dst, src)        dst += out.src;
#define SCATTER_ADD_VEC3(dst, src)   for(int k = 0; k < 3; k++) dst[k] += out.src[k];
#define SCATTER_MIN(dst, src)        if(out.src < (dst)) (dst) = out.src;

        SCATTER_ADD(SinkTempInfo[t].accreted_Mass,                   accreted_Mass)
        SCATTER_ADD(SinkTempInfo[t].accreted_Sink_Mass,              accreted_Sink_Mass)
        SCATTER_ADD(SinkTempInfo[t].accreted_Sink_Mass_reservoir,    accreted_Sink_Mass_reservoir)
#if defined(SINK_SWALLOWGAS) && !defined(SINK_GRAVCAPTURE_GAS)
        SCATTER_ADD(SinkTempInfo[t].Sink_AccretionDeficit,           Sink_AccretionDeficit)
#endif
#ifdef GRAIN_FLUID
        SCATTER_ADD(SinkTempInfo[t].accreted_dust_Mass,              accreted_dust_Mass)
#endif
#ifdef RT_REINJECT_ACCRETED_PHOTONS
        SCATTER_ADD(SinkTempInfo[t].accreted_photon_energy,          accreted_photon_energy)
#endif
#if defined(SINK_FOLLOW_ACCRETED_MOMENTUM)
        SCATTER_ADD_VEC3(SinkTempInfo[t].accreted_momentum,          accreted_momentum)
#endif
#if defined(SINK_FOLLOW_ACCRETED_COM)
        SCATTER_ADD_VEC3(SinkTempInfo[t].accreted_centerofmass,      accreted_centerofmass)
#endif
#if defined(SINK_RETURN_BFLUX)
        SCATTER_ADD_VEC3(SinkTempInfo[t].accreted_B,                 accreted_B)
#endif
#if defined(SINK_FOLLOW_ACCRETED_ANGMOM)
        SCATTER_ADD_VEC3(SinkTempInfo[t].accreted_J,                 accreted_J)
#endif
#ifdef SINK_COUNTPROGS
        P[i].Sink_CountProgs += out.Sink_CountProgs;
#endif
#if defined(GALSF) && !defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION) /* with protostellar evolution StellarAge is the survivor's own stage clock (the time it entered its current stage), not a formation time to inherit */
        SCATTER_MIN(P[i].StellarAge, Accreted_Age)
#endif
        if(out.swallowed_sink_GravWork > P[i].GravWork) {P[i].GravWork = out.swallowed_sink_GravWork;}
        P[i].MinGravWorkBin = min_work_bin(P[i].MinGravWorkBin, out.swallowed_sink_MinGravWorkBin);
#if defined(GALSF) && !defined(CHIMES)
        if(out.swallowed_sink_ExtraWorkEstimate > P[i].ExtraWorkEstimate) {P[i].ExtraWorkEstimate = out.swallowed_sink_ExtraWorkEstimate;}
        P[i].MinExtraWorkBin = min_work_bin(P[i].MinExtraWorkBin, out.swallowed_sink_MinExtraWorkBin);
#endif
        for(int b = 0; b < TIMEBINS; b++) {
            TimeBin_Sink_mass[b]          += out.delta_TimeBin_Sink_mass[b];
            TimeBin_Sink_dynamicalmass[b] += out.delta_TimeBin_Sink_dynamicalmass[b];
            TimeBin_Sink_Mdot[b]          += out.delta_TimeBin_Sink_Mdot[b];
            TimeBin_Sink_Medd[b]          += out.delta_TimeBin_Sink_Medd[b];
        }

        *N_gas_sw  += out.n_gas_swallowed;
        *N_sink_sw += out.n_sink_swallowed;
        *N_star_sw += out.n_star_swallowed;
        *N_dm_sw   += out.n_dm_swallowed;

#undef SCATTER_ADD
#undef SCATTER_ADD_VEC3
#undef SCATTER_MIN
        (void)t;
    }
}




void sink_swallow_and_kick_loop(void)
{
    cpu_charge(CPU_SINK_FEEDSWK, measure_time());
    (void)N_gas_swallowed; (void)N_star_swallowed; (void)N_dm_swallowed; (void)N_sink_swallowed;
    /* D1 GPU path — atomic j-writes + ghost writeback; per-source output scatter
     * and MPI_Reduce of swallow counters handled inside the launcher. */
    /* engine: build active list */
    int *active_list = nullptr;
    int  num_active = 0;
    if(!sink_build_active_list(SinkSwkSpec::is_active,
                               &active_list, &num_active,
                               "sinkswk_active_list")) {
        cpu_charge(CPU_SINK_FEEDSWK, measure_time());
        return;
    }

    /* physics: per-active accumulator + per-active host-fill */
    int alloc_n = (num_active > 0) ? num_active : 1;
    struct SinkSwallowOut *per_active_accum = (struct SinkSwallowOut *)
        mymalloc("sinkswk_per_active_accum", alloc_n * sizeof(struct SinkSwallowOut));
    struct SinkSwallowLocalIn *host_locals = (struct SinkSwallowLocalIn *)
        mymalloc("sinkswk_host_locals", alloc_n * sizeof(struct SinkSwallowLocalIn));

    for(int a = 0; a < num_active; a++) {
        sink_swk_fill_local(active_list[a], &host_locals[a]);
    }

    SinkSwkSpec::Aux aux;
    aux.per_active_accum = per_active_accum;
    aux.host_locals      = host_locals;

    /* engine: hand off to runner */
    neighbor_loop_args args = nlr_default_args();
    args.active_list = active_list;
    args.num_active  = num_active;
    args.aux         = &aux;
    run_neighbor_loop<SinkSwkSpec>(args);

    /* physics: caller scatter + MPI_Reduce of swallow counters */
    int N_gas_sw = 0, N_sink_sw = 0, N_star_sw = 0, N_dm_sw = 0;
    sink_swk_scatter(active_list, num_active, per_active_accum,
                     &N_gas_sw, &N_sink_sw, &N_star_sw, &N_dm_sw);
    /* Swallowed gas keeps its slot with zero mass until compaction; anything that kept the gas
       topology from before this must know (counted on the sink's rank; consumers decide collectively). */
    if(N_gas_sw > 0) {ghost_exchange_gas_eligibility_changed("sink_swallow_and_kick_loop");}
    /* Swallowed particles keep their slot, at zero mass and still linked in the tree, until the next rearrange or build,
       and the node moments are deliberately not refreshed for them: a refresh is an all-node pass, and swallows happen on
       the smallest steps (see the moment-refresh note in gravtree.cc). */

    int loc_sw[4] = {N_gas_sw, N_sink_sw, N_star_sw, N_dm_sw};
    int tot_sw[4] = {0, 0, 0, 0};
    MPI_Reduce(loc_sw, tot_sw, 4, MPI_INT, MPI_SUM, 0, MPI_COMM_WORLD);
    int Ntot_gas = tot_sw[0], Ntot_sink = tot_sw[1], Ntot_star = tot_sw[2], Ntot_dm = tot_sw[3];
    if(ThisTask == 0 && (Ntot_gas || Ntot_sink || Ntot_star || Ntot_dm)) {
        printf("Accretion done: swallowed %d gas, %d star, %d dm, and %d sink particles\n",
               Ntot_gas, Ntot_star, Ntot_dm, Ntot_sink);
        fflush(stdout);
    }

    /* engine: free + return */
    myfree(host_locals);
    myfree(per_active_accum);
    nlr_free_active_list(active_list);

    cpu_charge(CPU_SINK_FEEDSWK, measure_time());
}





#ifdef SINK_WIND_SPAWN
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
/* Avoid turning a floating-point residual into two vanishing-mass cells. */
static constexpr double fire_sn_spawn_mass_roundoff = 1.e-12;

static bool fire_snia_balance_can_spawn(int i, double cell_mass)
{
    return DMIN(P[i].Mass, P[i].unspawned_snia_mass) > fire_sn_spawn_mass_roundoff * cell_mass;
}

bool fire_sn_spawn_ready(int i)
{
    if(P[i].Type != 4 || !(P[i].Mass > 0)) {return false;}
    const double cell_mass = target_mass_for_wind_spawning(i);
    if(fire_snia_balance_can_spawn(i, cell_mass)) {return true;}
    const double batch_mass = DMAX(2, (SINK_WIND_SPAWN)) * cell_mass;
    const double pending_cc = DMIN(P[i].Mass, P[i].unspawned_wind_mass);
    return pending_cc >= batch_mass ||
           (pending_cc > fire_sn_spawn_mass_roundoff * cell_mass && SNe_are_type_Ia(evaluate_stellar_age_Gyr(i)));
}
#endif

double sink_spawnable_wind_mass(int i)
{
    const double bank = *active_unspawned_mass_ptr(i);
#ifndef SINGLE_STAR_SINK_DYNAMICS
    if(P[i].Type == 5) {
        // Only dynamical mass already present on the sink can be ejected.
        double spendable = P[i].Mass;
#if defined(SINK_SWALLOWGAS) || defined(SINK_GRAVCAPTURE_GAS)
        spendable -= P[i].Sink_Mass;
#ifdef SINK_ALPHADISK_ACCRETION
        spendable -= P[i].Sink_Mass_Reservoir;
#endif
#endif
        return DMIN(bank, DMAX(0., spendable));
    }
#endif
    return bank;
}

#if defined(SINK_TEST_WIND_MIXED_FASTSLOW) || defined(SINK_RIAF_SUBEDDINGTON_MODEL)
struct SinkWindMix {
    double jet_fraction;
    double wind_mass;
    double jet_mass;
    double jet_velocity;
};

static SinkWindMix sink_wind_mix(int i, double target_mass)
{
    double fraction_to_spawn_in_jet = 0.1;
    double masscorrfac_fast = 100.; /* ratio of spawned non-jet cell mass to jet cell mass */
    double frac_clight_jet = 0.1; /* default fraction of C for jet speed */
#ifdef SINK_TEST_WIND_MIXED_FASTSLOW
    frac_clight_jet = (SINK_TEST_WIND_MIXED_FASTSLOW/UNIT_VEL_IN_KMS) / C_LIGHT_CODE;
#endif
#ifdef SINK_RIAF_SUBEDDINGTON_MODEL
    double frac_clight_jet_max = 0.10; //1.0; // don't let the jet be too fast, for physical (superluminal) or numerical (timestep) reasons
    double frac_clight_jet_min = 0.03; //0.1; // don't let the jet be too slow, or it won't behave like a jet; lower jet mass to compensate
    double f_jet_kinetic = 0.1; // kinetic power given to the jet cells relative to the raw jet power: reduced since very fast jets are difficult to follow, and can lose kinetic energy on un-resolved scales. does not change the CR power
    //f_jet_kinetic = 1.; // uncomment to couple the full raw jet power as kinetic energy
    double Mdot_wind = P[i].Sink_Mdot_ROI - P[i].Sink_Mdot;
    if(Mdot_wind > 0 && P[i].Sink_Mdot > 0)
    {
        double eff_jet = f_jet_kinetic * evaluate_sink_jet_efficiency(P[i].Sink_Mdot,P[i].Sink_Mass);
        if(!(eff_jet > MIN_REAL_NUMBER) || !isfinite(eff_jet)) {
            fraction_to_spawn_in_jet = 0.;
        } else {
            double Mdot_jet = Mdot_wind * fraction_to_spawn_in_jet / (masscorrfac_fast*(1.-fraction_to_spawn_in_jet) + fraction_to_spawn_in_jet);
            double eta_jet = Mdot_jet / P[i].Sink_Mdot;
            frac_clight_jet = sqrt(2.*eff_jet/eta_jet); /* scaling so that KE of jet = desired */
            if(frac_clight_jet > frac_clight_jet_max || frac_clight_jet < frac_clight_jet_min) { /* outside the allowed speeds: set to the limit, and adjust mass ratio / jet spawn fraction to preserve exact jet mass flux & power */
                frac_clight_jet = DMAX(frac_clight_jet_min , DMIN(frac_clight_jet_max , frac_clight_jet));
                const double masscorrfac_fast_min = 1.0, masscorrfac_fast_max = 100.0;
                const double inv_R_minus_1 = (frac_clight_jet*frac_clight_jet / (2.*eff_jet)) * (Mdot_wind / P[i].Sink_Mdot) - 1.;
                if(!isfinite(inv_R_minus_1)) {
                    fraction_to_spawn_in_jet = 0.;
                } else if(inv_R_minus_1 <= 0.) {
                    /* Even converting the entire outflow at frac_clight_jet cannot exceed target power: make all cells jet cells at m_default (no reservoir overdraw). */
                    masscorrfac_fast = masscorrfac_fast_min;
                    fraction_to_spawn_in_jet = 1.;
                } else {
                    masscorrfac_fast = (fraction_to_spawn_in_jet / (1. - fraction_to_spawn_in_jet)) * inv_R_minus_1;
                    if(masscorrfac_fast > masscorrfac_fast_max) {
                        /* Keep jet cell mass >= m_wind/100 and lower jet spawn frequency f = M_max / (X + M_max) to conserve exact Mdot_jet, v_jet, and E_jet. */
                        masscorrfac_fast = masscorrfac_fast_max;
                        fraction_to_spawn_in_jet = masscorrfac_fast_max / (inv_R_minus_1 + masscorrfac_fast_max);
                    } else if(masscorrfac_fast < masscorrfac_fast_min) {
                        /* Symmetric lower cap: keep m_jet <= m_wind (m0 = m_default, preventing reservoir overdraw) and raise f = 1 / (X + 1). */
                        masscorrfac_fast = masscorrfac_fast_min;
                        fraction_to_spawn_in_jet = masscorrfac_fast_min / (inv_R_minus_1 + masscorrfac_fast_min);
                    }
                }
            }
        }
    } else {fraction_to_spawn_in_jet = 0;} // no accretion, no jet
#endif
    const double wind_mass = target_mass / (1. - fraction_to_spawn_in_jet * (1. - 1. / masscorrfac_fast));
    return {fraction_to_spawn_in_jet, wind_mass, wind_mass / masscorrfac_fast, frac_clight_jet * C_LIGHT_CODE};
}
#endif

double sink_wind_spawn_threshold(int i, double spendable_mass)
{
    const double target_mass = target_mass_for_wind_spawning(i);
    const double nominal_threshold = SINK_WIND_SPAWN * target_mass;
#if !defined(SINGLE_STAR_SINK_DYNAMICS) && (defined(SINK_TEST_WIND_MIXED_FASTSLOW) || defined(SINK_RIAF_SUBEDDINGTON_MODEL))
    if(P[i].Type == 5 && spendable_mass >= nominal_threshold && target_mass > 0.) {
#ifdef SINK_RIAF_SUBEDDINGTON_MODEL
        if(P[i].Sink_Mdot_ROI <= P[i].Sink_Mdot) {return MAX_REAL_NUMBER;}
#endif
        // Match the first packet's worst-case draw before searching for a template.
        const int packet_size = spendable_mass >= 2. * target_mass ? 2 : 1;
        return DMAX(nominal_threshold, packet_size * sink_wind_mix(i, target_mass).wind_mass);
    }
#else
    (void)spendable_mass;
#endif
    return nominal_threshold;
}

void spawn_sink_wind_feedback(void)
{
    if(ghost_require_no_live_pool_for_layout_change("spawn_sink_wind_feedback")) {return;}
    int n_particles_split = 0, MPI_n_particles_split;
    const size_t original_active_count = ActiveParticleList.size();
    int shadow_n = 0;
    const HostWalkShadowParticle *walk_shadow = host_walk_shadow_ptr(&shadow_n);
    int *gpu_spawn_candidates = nullptr;
    int n_gpu_spawn_candidates = 0;
    const size_t gpu_spawn_min = walk_shadow ? 4096u : 512u;
    const bool use_gpu_spawn_cands =
        (original_active_count >= gpu_spawn_min && gizmo_particle_storage_is_device_resident() &&
         gizmo_gpu_filter_spawn_candidates(ActiveParticleList.data(), (int)original_active_count,
                                           &gpu_spawn_candidates, &n_gpu_spawn_candidates));
    if(use_gpu_spawn_cands) { walk_shadow = nullptr; }
    const int *scan_list = use_gpu_spawn_cands ? gpu_spawn_candidates : ActiveParticleList.data();
    const size_t scan_count = use_gpu_spawn_cands ? (size_t)n_gpu_spawn_candidates : original_active_count;
    for (size_t active_index = 0; active_index < scan_count; ++active_index)
    {
        const int i = scan_list[active_index];
        long nmax = (int)(0.99*All.MaxPart); if(All.MaxPart-20 < nmax) nmax=All.MaxPart-20; int ptype_can_spawn = 0;
        const int ptype_i = (walk_shadow && i >= 0 && i < shadow_n) ? (int)walk_shadow[i].Type : (int)P[i].Type;
        if(ptype_i == 5) {ptype_can_spawn = 1;}
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
        if(ptype_i == 4) {ptype_can_spawn = 1;}
#endif
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4)
        if(!ptype_can_spawn && is_particle_a_special_zoom_target(i)) {ptype_can_spawn = 1;}
#endif
        if((NumPart+n_particles_split+(int)(2.*(SINK_WIND_SPAWN+0.1)) < nmax) && (ptype_can_spawn==1)) // basic condition: particle is a 'spawner' (sink), and code can handle the event safely without crashing.
        {
            int sink_eligible_to_spawn = 0; // flag to check eligibility for spawning
            const double spendable_mass = sink_spawnable_wind_mass(i);
            const double threshold = sink_wind_spawn_threshold(i, spendable_mass);
            if(threshold > 0. && spendable_mass >= threshold) {sink_eligible_to_spawn=1;}
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
            if(P[i].Type == 4) {sink_eligible_to_spawn = fire_sn_spawn_ready(i);}
#endif
#if defined(SINK_RIAF_SUBEDDINGTON_MODEL) && !defined(SINGLE_STAR_SINK_DYNAMICS)
            if(P[i].Type==5) {if(P[i].Sink_Mdot_ROI <= P[i].Sink_Mdot) {sink_eligible_to_spawn=0;}} // no outflow now to define the launch speed, so the mass banked for spawning waits until there is
#endif
#if defined(SINGLE_STAR_SINK_DYNAMICS)
            if(P[i].Type==5) {if((P[i].Mass <= 3.5*P[i].Sink_Formation_Mass) || (P[i].Sink_Mass*UNIT_MASS_IN_SOLAR < 0.01)) {sink_eligible_to_spawn=0;}}  // spawning causes problems in these modules for low-mass sinks, so arbitrarily restrict to this, since it's roughly a criterion on the minimum particle mass. and for <0.01 Msun, in pre-collapse phase, no jets
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
            if(P[i].Type==5) {if((P[i].ProtoStellarStage == 6) && (P[i].Mass > 0)) {sink_eligible_to_spawn=1;}} // spawn the SNe ejecta no matter what the sink or 'unspawned' mass flag actually is; a sink merged away this step (mass 0) spawns nothing: the survivor took its unspawned mass
#endif
#endif
            if(sink_eligible_to_spawn)
            {
                int dummy_gas_tag = -1;
                const Vec3<double> sink_position = P[i].Pos;
                const int ng = N_gas;
                MyIDType wind_template_id = 0;
#ifndef SINGLE_STAR_SINK_DYNAMICS
                if(P[i].Type == 5) {wind_template_id = All.SpawnedWindCellID;}
#endif
                if(!gizmo_gpu_find_nearest_gas(sink_position[0], sink_position[1], sink_position[2],
                                               ng, wind_template_id, &dummy_gas_tag))
                {
                    // Prefer ambient gas. If this rank has none, a wind cell
                    // supplies storage only, never the fallback launch scale.
                    const auto candidate = [&](int j) -> SinkWindTemplate {
                        if(P[j].Type != 0 || P[j].Mass <= 0 || CellP[j].Density <= 0 ||
                           CellP[j].recent_refinement_flag != 0) {return {};}
                        Vec3<double> separation = P[j].Pos - sink_position;
                        nearest_xyz(separation, -1);
                        return {separation.norm_sq(), j, wind_template_id != 0 && P[j].ID == wind_template_id};
                    };
                    SinkWindTemplate best;
#ifdef _OPENMP
                    if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) ng))
                    {
                        const int nthr = omp_get_max_threads();
                        std::vector<SinkWindTemplate> thread_best((size_t)nthr);
#pragma omp parallel num_threads(nthr)
                        {
                            SinkWindTemplate local;
#pragma omp for schedule(static)
                            for(int j = 0; j < ng; j++) {
                                const auto c = candidate(j);
                                if(c.better_than(local)) {local = c;}
                            }
                            thread_best[(size_t)omp_get_thread_num()] = local;
                        }
                        for(const auto& c : thread_best) {
                            if(c.better_than(best)) {best = c;}
                        }
                    } else
#endif
                    {
                        for(int j = 0; j < ng; j++) {
                            const auto c = candidate(j);
                            if(c.better_than(best)) {best = c;}
                        }
                    }
                    dummy_gas_tag = best.index;
                }
                if(dummy_gas_tag >= 0)
                {
                    n_particles_split += sink_spawn_particle_wind_shell( i , dummy_gas_tag, n_particles_split);
                }
            }
        }
    }
    if(gpu_spawn_candidates) {free(gpu_spawn_candidates); gpu_spawn_candidates = nullptr;}
    MPI_Allreduce(&n_particles_split, &MPI_n_particles_split, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if(MPI_n_particles_split>0) {
#ifdef MAINTAIN_TREE_IN_REARRANGE
        All.NumForcesSinceLastTreeBuild +=  0.0001 * All.TreeRebuild_ActiveFraction * All.TotNumPart; // we can insert spawned particles in the tree, but still a good idea to rebuild the tree every now and then, so we bring the next treebuild a bit sooner; additional cost should be small
#else
        TreeReconstructFlag = 1; // otherwise just wipe and rebuild the tree next chance you get - more expensive but more accurate
#endif
        if(ThisTask == 0) {printf(" ..Sink-Spawn Event: %d particles spawned \n", MPI_n_particles_split);}
    }

    /* rearrange_particle_sequence -must- be called immediately after this routine! */
    All.TotNumPart += (long long)MPI_n_particles_split;
    All.TotN_gas   += (long long)MPI_n_particles_split;
    /* The wind spawner refreshed the donor and tree insertion parents. */
    if(n_particles_split) {host_walk_shadow_update_or_grow_indices(nullptr, 0, NumPart + n_particles_split);}
    Gas_split       = n_particles_split;                    // specific to the local processor //
}


/* random orthonormal basis drawn for particle i: site_salt names the call site, event says when (All.Ti_Current, or 0 at initialization) */
void get_random_orthonormal_basis(int i, uint64_t site_salt, uint64_t event, Vec3<double>& nx, Vec3<double>& ny, Vec3<double>& nz)
{
    double phi, cos_theta, sin_theta, sin_phi, cos_phi; uint64_t draw = 0;
    phi=2.*M_PI*particle_random_number(i, site_salt, event, draw++), cos_theta=2.*(particle_random_number(i, site_salt, event, draw++)-0.5); sin_theta=sqrt(1-cos_theta*cos_theta), sin_phi=sin(phi), cos_phi=cos(phi);
    /* velocities (determined by wind velocity direction) */
    nz = {sin_theta*cos_phi, sin_theta*sin_phi, cos_theta}; // random z axis

    double norm=0;
    while(norm==0){ // necessary in case ny is parallel to nz - believe it or not this happened once!
        phi=2.*M_PI*particle_random_number(i, site_salt, event, draw++), cos_theta=2.*(particle_random_number(i, site_salt, event, draw++)-0.5); sin_theta=sqrt(1-cos_theta*cos_theta), sin_phi=sin(phi), cos_phi=cos(phi);
        ny = {sin_theta*cos_phi, sin_theta*sin_phi, cos_theta}; // random y axis, needs to have its z component deprojected
        // do Gram-Schmidt to get an orthonormal basis
        ny -= nz * dot(ny, nz); // deproject component along z
        norm = ny.norm_sq();
        if(norm==0) continue;
        ny *= 1./sqrt(norm);
    }
    nx = cross(ny, nz);
    return;
}

/* Convenience function to compute the direction to launch a wind particle                                      */
/*                                                                                                              */
/* i - index of particle doing the spawning                                                                     */
/* num_spawned_this_call - how many we have already spawned in this call of sink_spawn_particle_wind_shell */
/* mode - 0 for random, 1 for collimated, 2 for isotropized random, 3 for angular grid                          */
/* ny, nz - shape (3,) arrays containing 2 vectors in the fixed orthonormal basis - for collimated winds, nz    */
/*          is the axis                                                                                         */
/* dir - shape (3,) array containing the direction - pass as an input to remember the previous direction        */

void get_wind_spawn_direction(int i, int num_spawned_this_call, int mode, Vec3<double>& ny, Vec3<double>& nz, Vec3<double>& veldir, Vec3<double>& dpdir)
{
    int k;
    if((mode != 3) && (num_spawned_this_call % 2)) { // every second particle is spawned in the opposite direction to the last, conserving momentum and COM
        veldir = -veldir; dpdir = -dpdir;
        return; // we're done
    }
    Vec3<double> nx = cross(ny, nz);
    // now do the actual direction based on the mode we're in
    double phi, cos_theta, sin_theta, sin_phi, cos_phi;
    static constexpr uint64_t SPAWN_DIRECTION_RNG_SALT = gizmo_loop_rng_salt("spawned_cell_direction");
    const uint64_t draw0 = 4 * (uint64_t) num_spawned_this_call; /* the source's key already changes with every cell it spawns (its generation); the index keeps the draws apart regardless */
    if(mode==0){ // fully random
        phi=2.*M_PI*particle_random_number(i, SPAWN_DIRECTION_RNG_SALT, (uint64_t)All.Ti_Current, draw0), cos_theta=2.*(particle_random_number(i, SPAWN_DIRECTION_RNG_SALT, (uint64_t)All.Ti_Current, draw0+1)-0.5); sin_theta=sqrt(1-cos_theta*cos_theta), sin_phi=sin(phi), cos_phi=cos(phi);
        veldir = {sin_theta*cos_phi, sin_theta*sin_phi, cos_theta}; dpdir = veldir;
    } else if (mode==1){ // collimated according to a conical velocity field
        double theta0=0.01, thetamax=30.*(M_PI/180.); // "flattening parameter" and max opening angle of jet velocity distribution from Matzner & McKee 1999, sets the collimation of the jets
#if !defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
        theta0=1.e-4; thetamax=10.*(M_PI/180.); // narrower opening angle distribution for agn jets
#endif
        double s_mm=sqrt(1+theta0*theta0), mu_min=cos(thetamax), F_min=log((s_mm+mu_min)/(s_mm-mu_min)), F_max=log((s_mm+1.)/(s_mm-1.)); // cells have equal mass and speed, so their number per unit solid angle is the momentum distribution 1/(theta0^2+sin^2(theta)), cut off at thetamax: its cumulative distribution in mu=cos(theta) is F(mu)=ln[(s+mu)/(s-mu)], s^2=1+theta0^2
        cos_theta = DMIN(1., s_mm*tanh(0.5*(F_min + particle_random_number(i, SPAWN_DIRECTION_RNG_SALT, (uint64_t)All.Ti_Current, draw0+2)*(F_max-F_min)))); // biased sampling to get collimation
        phi=2.*M_PI*particle_random_number(i, SPAWN_DIRECTION_RNG_SALT, (uint64_t)All.Ti_Current, draw0+3);
        sin_theta=sqrt(1-cos_theta*cos_theta), sin_phi=sin(phi), cos_phi=cos(phi);
        veldir = nx*(sin_theta*cos_phi) + ny*(sin_theta*sin_phi) + nz*cos_theta; dpdir = veldir; //converted from angular momentum relative to into standard coordinates
    }
#if defined(SINGLE_STAR_FB_WINDS) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    else if (mode==2){ //random 3-axis isotropized - spawn along z axis, then y, then x
        int wind_axis = ((P[i].ID_generation-1) / 2) % 3; // counts spawned pairs, so the three axes are cycled whatever the parity of the generation counter
        if(wind_axis == 0) { // need to generate a brand new coordinate frame
            static constexpr uint64_t ISOTROPIZED_WIND_BASIS_RNG_SALT = gizmo_loop_rng_salt("isotropized_wind_basis");
            get_random_orthonormal_basis(i, ISOTROPIZED_WIND_BASIS_RNG_SALT, (uint64_t)All.Ti_Current, nx, ny, nz);
            veldir = nz; for(k=0; k<3; k++) {P[i].Wind_direction[k]=nx[k]; P[i].Wind_direction[k+3]=ny[k];} dpdir = veldir;
        }
        else if(wind_axis == 1) {for(k=0; k<3; k++) {veldir[k] = P[i].Wind_direction[k];} dpdir = veldir;}
        else {for(k=0; k<3; k++) {veldir[k] = P[i].Wind_direction[k+3];} dpdir = veldir;}
    }
#endif
#if (defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)) || defined(SINGLE_STAR_FB_SNE_N_EJECTA_QUADRANT)
    else if (mode==3) { // spawn on a specific angular grid
        int dir_ind = num_spawned_this_call % SINGLE_STAR_FB_SNE_N_EJECTA;
        veldir = nx*All.SN_Ejecta_Direction[dir_ind][0] + ny*All.SN_Ejecta_Direction[dir_ind][1] + nz*All.SN_Ejecta_Direction[dir_ind][2]; //use directions pre-computed to isotropically cover a sphere with SINGLE_STAR_FB_SNE_N_EJECTA particles
        dpdir = veldir;
    }
#endif
    return;
}


/* return desired cell launch speed for spawned cells, in physical (not comoving) units */
static double get_spawned_cell_launch_speed(int i, struct particle_data *pp, double ssp_ejecta_age,
                                            double &sne_cr_source_speed)
{
#ifndef GALSF_FB_MECHANICAL_SNE_SPAWN
    (void)ssp_ejecta_age;
#endif
    sne_cr_source_speed = 0.;
    double v_magnitude = All.Sink_outflow_velocity; // velocity of the jet: default mode is to set this manually to a specific value in physical units

#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES == 3)
    if(is_particle_a_special_zoom_target(i)) {return 1.e5/UNIT_VEL_IN_KMS;} // need an initial velocity for launch here //
#endif
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4)
    if(is_particle_a_special_zoom_target(i)) {return 3.e4/UNIT_VEL_IN_KMS;} // need an initial velocity for launch here //
#endif
    
#if defined(GALSF_FB_MECHANICAL_SNE_SPAWN) && defined(GALSF_FB_FIRE_STELLAREVOLUTION)
    if(pp[i].Type == 4) {
        const double t_gyr = ssp_ejecta_age; const int SNeIaFlag = SNe_are_type_Ia(t_gyr);
        double Msne=10.5; if(SNeIaFlag) {Msne=1.4;} // average ejecta mass for single event in solar, where not set by the yields below
#ifdef METALS
        double yields[NUM_METAL_SPECIES]={0}; get_SNe_yields(yields,i,t_gyr,SNeIaFlag,&Msne); // same ejecta mass per event as for the directly-coupled ejecta
#endif
        double v_ej = sqrt(2.0*SNe_energy_per_event(i,SNeIaFlag)/(Msne/UNIT_MASS_IN_SOLAR)); // v_ej in code units
#if defined(CR_DYNAMICAL_INJECTION_IN_SNE)
        if(v_ej > 1000./UNIT_VEL_IN_KMS && All.CosmicRay_SNeFraction > 0.) {
            sne_cr_source_speed = v_ej;
            v_ej *= sqrt(1. - All.CosmicRay_SNeFraction); // energy going into CRs, as for the directly-coupled ejecta
        }
#endif
        return v_ej;
    }
#endif

#ifdef SINK_RIAF_SUBEDDINGTON_MODEL
    double Mdot_wind = pp[i].Sink_Mdot_ROI - pp[i].Sink_Mdot;
    if(Mdot_wind <= 0) {v_magnitude = MIN_REAL_NUMBER;} else { // no wind here to launch, unless one of the single-star modes below sets its own velocity
    double mdot = pp[i].Sink_Mdot / sink_eddington_mdot(pp[i].Sink_Mass);
    double L_over_c = evaluate_sink_radiative_efficiency(pp[i].Sink_Mdot,pp[i].Sink_Mass,i) * pp[i].Sink_Mdot * C_LIGHT_CODE;
    double Pdot_rad = 0.;
    if(mdot > (SINK_RIAF_SUBEDDINGTON_MODEL)) {Pdot_rad = L_over_c * DMIN(DMAX(mdot,1.),10.);}
    double sigma_ROI = sqrt(All.G * pp[i].Sink_Mass / pp[i].Sink_ROI);
    double Pdot_turb = 3. * Mdot_wind * sigma_ROI;
    double Pdot_wind = Pdot_rad + Pdot_turb;
    v_magnitude = Pdot_wind / Mdot_wind;
    }
    /* // (older deprecated model here)
    double MSINK_4 = pp[i].Sink_Mass * UNIT_MASS_IN_SOLAR / 1.e4; // sink mass in 1e4 Msun to scale
    double lambda_edd_eff = DMAX( pp[i].Sink_Mdot / sink_eddington_mdot(pp[i].Sink_Mass) , 1.e-10 ); // eddington ratio, with floor just to prevent unphysical behaviors
    if(lambda_edd_eff > (SINK_RIAF_SUBEDDINGTON_MODEL))
    {
        double v_eff_esc_BLR = 270. * sqrt(sqrt(MSINK_4 / lambda_edd_eff)) / UNIT_VEL_IN_KMS; // escape velocity from BLR in km/s, using canonical RBLR ~ 20 light-days * (L_bol/1e45)^(1/2)-ish scaling
        v_magnitude = DMIN(v_magnitude , v_eff_esc_BLR); // the input Sink_outflow_velocity parameter now sets the maximum efficiency/velocity this is allowed to reach, but it can be arbitrarily lower
    } else {
        v_magnitude = DMAX(v_magnitude , 1.e5 / UNIT_VEL_IN_KMS); // fast jet speed
    }
    */
#endif
    
#ifdef SINGLE_STAR_FB_JETS
    v_magnitude = single_star_jet_velocity(i); // get velocity from our more detailed function
#endif
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION) && defined(SINGLE_STAR_FB_WINDS)
    if((pp[i].ProtoStellarStage == 5) && (pp[i].wind_mode==1)) {v_magnitude = single_star_wind_velocity(i);} // only MS stars launch winds: get velocity from fancy model
#endif
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION) && defined(SINGLE_STAR_FB_SNE)
    if(pp[i].ProtoStellarStage == 6) {v_magnitude = single_star_SN_velocity(i);} // this star is about to go SNe: get velocity from fancy model
#endif
    return v_magnitude;
}


#ifdef MAGNETIC
void get_wind_spawn_magnetic_field(int j, int template_index, int mode, Vec3<double>& ny, Vec3<double>& nz, Vec3<double>& dpdir, double d_r)
{
    CellP[j].divB = 0; CellP[j].DtB = {};
#ifdef DIVBCLEANING_DEDNER
    CellP[j].DtPhi = CellP[j].PhiPred = CellP[j].Phi = 0; CellP[j].DtB_PhiCorr = {};
#endif

    double volume_for_BtoVB = P[j].Mass / CellP[j].Density;
#ifdef SINK_WIND_SPAWN_SET_BFIELD_POLTOR /* user manually sets the poloidal and toroidal components here */
    (void)template_index;
    double inj_scale=All.Sink_spawn_injectionradius/All.cf_atime; Vec3<double> Bfield={}, nx=cross(ny,nz);
    double cos_theta=dot(nz,dpdir), sin_theta=sqrt(1-cos_theta*cos_theta), cos_phi=dot(nx,dpdir)/sin_theta, sin_phi=dot(ny,dpdir)/sin_theta;
    /* initialize poloidal component, in the nx,ny,nz coordinate frame */
    Bfield[0]+= All.B_spawn_pol*d_r*cos_theta*d_r*sin_theta/inj_scale/inj_scale*cos_phi*exp(-1.0*d_r*d_r/inj_scale/inj_scale)/exp(-1.0);
    Bfield[1]+= All.B_spawn_pol*d_r*cos_theta*d_r*sin_theta/inj_scale/inj_scale*sin_phi*exp(-1.0*d_r*d_r/inj_scale/inj_scale)/exp(-1.0);
    Bfield[2]+= All.B_spawn_pol*(1-d_r*cos_theta*d_r*sin_theta/inj_scale/inj_scale)    *exp(-1.0*d_r*d_r/inj_scale/inj_scale)/exp(-1.0);
    /* initialize toroidal component, in the nx,ny,nz coordinate frame */
    Bfield[0]+= -1*All.B_spawn_tor*(d_r/inj_scale)*sin_theta*sin_phi*exp(-1.0*d_r*d_r/inj_scale/inj_scale)/exp(-1.0);
    Bfield[1]+=    All.B_spawn_tor*(d_r/inj_scale)*sin_theta*cos_phi*exp(-1.0*d_r*d_r/inj_scale/inj_scale)/exp(-1.0);
    /* assign it back to the actual evolved B in the lab/simulation coordinate frame */
    CellP[j].IniB = nx*Bfield[0] + ny*Bfield[1] + nz*Bfield[2]; CellP[j].DtB = {};
    CellP[j].BPred = CellP[j].B = CellP[j].IniB * ((All.UnitMagneticField_in_gauss/UNIT_B_IN_GAUSS)*(volume_for_BtoVB/All.cf_a2inv));
    
#else /* set B-fields to be weak relative to local ISM values */

    /* The template stores B times its own volume. Decode that field before
     * converting the seed to the newborn's conserved magnetic variable. */
    const auto& source = CellP[template_index];
    const double template_flux = source.B.norm();
    const double template_field = template_flux * All.cf_a2inv * source.Density / source.Mass;
    double Bmag_low_rel_to_progenitor = 1.e-10 * template_field;
    double u_internal_new_cell = All.Sink_outflow_temperature / (  MEAN_MOLECULAR_WEIGHT_DEFAULT * (GAMMA_DEFAULT-1.) * U_TO_TEMP_UNITS ); // internal energy of new wind cell
    double Bmag_low_rel_to_pressure = 1.e-3 * sqrt(2.*CellP[j].Density*All.cf_a3inv * u_internal_new_cell); // set to beta = 1e6
    double Bmag = DMAX(Bmag_low_rel_to_progenitor , Bmag_low_rel_to_pressure); // pick the larger of these (still small) B-field values
#ifdef MHD_B_SET_IN_PARAMS
    double Bmag_IC = sqrt(All.BiniX*All.BiniX + All.BiniY*All.BiniY + All.BiniZ*All.BiniZ) * All.UnitMagneticField_in_gauss / UNIT_B_IN_GAUSS; // IC B-field sets floor as well
    Bmag = DMAX(Bmag , 0.1 * Bmag_IC);
#endif
#if defined(SINGLE_STAR_FB_SNE)
    if(P[j].Type==5) {if(P[j].ProtoStellarStage == 6) {Bmag *= 1.e-3;}} // No need to have flux in SN ejecta - note that this assumes we inherited this attribute from the spawning sink before calling this routine
#endif
    Bmag = DMAX(Bmag, MIN_REAL_NUMBER); // floor to prevent underflow errors
    /* add magnetic flux here to 'Bmag' if desired */
    Bmag *= volume_for_BtoVB / All.cf_a2inv; // convert back to code units
    CellP[j].B = template_flux > 0 ? source.B * (Bmag / template_flux) : Vec3<double>{0., 0., Bmag};
    CellP[j].BPred=CellP[j].B; CellP[j].DtB={}; // set predicted = actual, derivative to null
#endif
    CellP[j].BField_prerefinement = CellP[j].B * (1.0 / volume_for_BtoVB); /* record the real value of B pre-split to know what we need to correctly re-initialize to once the volume partition can be recomputed */
    CellP[j].BPred = CellP[j].B; /* set predicted/drifted equal to the value above */
    return;
}
#endif


/*! this code copies what was used in merge_split.c for the gas particle split case */
int sink_spawn_particle_wind_shell( int i, int dummy_cell_i_to_clone, int num_already_spawned )
{
    if(ghost_require_no_live_pool_for_layout_change("sink_spawn_particle_wind_shell")) {return 0;}
    double *unspawned_mass_ptr = active_unspawned_mass_ptr(i); // whichever reservoir currently holds the discrete-spawn channel for this particle
    double total_mass_in_winds = sink_spawnable_wind_mass(i);
#ifndef SINGLE_STAR_SINK_DYNAMICS
    const bool bh_wind = P[i].Type == 5;
    const bool wind_only_template = bh_wind && P[dummy_cell_i_to_clone].ID == All.SpawnedWindCellID;
#endif
    bool spawning_snia = false;
    bool distribute_ssp_balance = false;
    double ssp_ejecta_age = 0;
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
    if(P[i].Type == 4) {
        if(!fire_sn_spawn_ready(i)) {return 0;}
        spawning_snia = fire_snia_balance_can_spawn(i, target_mass_for_wind_spawning(i));
        if(spawning_snia) {unspawned_mass_ptr = &P[i].unspawned_snia_mass;}
        total_mass_in_winds = DMIN(*unspawned_mass_ptr, P[i].Mass);
        ssp_ejecta_age = evaluate_stellar_age_Gyr(i);
        const double cc_max_age = SNe_core_collapse_max_age_Gyr();
        const double batch_mass = DMAX(2, (SINK_WIND_SPAWN)) * target_mass_for_wind_spawning(i);
        /* Once the core-collapse epoch ends, its remaining mass cannot rely
           on a later Ia to complete a pair. Keep its core-collapse yields. */
        distribute_ssp_balance = spawning_snia || (ssp_ejecta_age > cc_max_age && total_mass_in_winds < batch_mass);
        if(spawning_snia) {ssp_ejecta_age = DMAX(ssp_ejecta_age, std::nextafter(cc_max_age, 1.));}
        else {ssp_ejecta_age = DMIN(ssp_ejecta_age, std::nextafter(cc_max_age, 0.));}
    }
#endif

    const double requested_wind_cells = floor(total_mass_in_winds / target_mass_for_wind_spawning(i));
    int n_particles_split = (requested_wind_cells >= 1)
        ? (int) DMIN(requested_wind_cells, (double)std::numeric_limits<int>::max()) : 0;
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
    if(P[i].Type == 4) {
        if(distribute_ssp_balance) {n_particles_split = 2 * (int)ceil(total_mass_in_winds / (2. * target_mass_for_wind_spawning(i)));}
        else {n_particles_split -= n_particles_split % 2;}
    }
#endif
    int k=0, j;   /* j is a particle index bounded by NumPart, so int, matching gizmo_mark_kernel_radius_dirty_indices(const int*) */

#if defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    if(P[i].Type==5) {
        if(P[i].ProtoStellarStage == 6) {
            n_particles_split = (int) floor( total_mass_in_winds / (P[i].Sink_Formation_Mass) );
            double m_relic = single_star_relic_SN_mass(i); // get the intended relic mass //
            if(P[i].Sink_Mass <= m_relic) { // last batch to be spawned
                n_particles_split = SINGLE_STAR_FB_SNE_N_EJECTA; // we are going to spawn a bunch of low mass particles to take the last bit of mass away
                printf("Spawning last SN ejecta of star %llu with %g mass and %d particles \n",(unsigned long long) P[i].ID,total_mass_in_winds,n_particles_split);
                P[i].Mass = DMAX(0, m_relic); // set mass to zero so that this sink will get cleaned up (TreeReconstructFlag = 1 should be already set in sink.c) if(P[i].Type==0) {CellP[i].Mass = P[i].Mass;}
                host_walk_shadow_update_particle(i);
#ifdef SINK_ALPHADISK_ACCRETION
                P[i].Sink_Mass_Reservoir = 0; // just to be safe
#endif
                if(P[i].Sink_Mass > 0 && P[i].Sink_Mass > P[i].Sink_Formation_Mass) {P[i].ProtoStellarStage = 7;} // this is a relic now, move it to the next stage
	    }
	}
    }
#if (defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)) || defined(SINGLE_STAR_FB_SNE_N_EJECTA_QUADRANT)
    if(P[i].Type==5) {if(P[i].ProtoStellarStage == 6)
    {
        if (n_particles_split<SINGLE_STAR_FB_SNE_N_EJECTA) {return 0;} // we have to wait until we get a full shell
        else {n_particles_split = n_particles_split - (n_particles_split % SINGLE_STAR_FB_SNE_N_EJECTA);} // we only eject full shells, in practice this will be one shell at a time
    }}
#endif
#endif
    if((((int)SINK_WIND_SPAWN) % 2) == 0) {if(( n_particles_split % 2 ) != 0) {n_particles_split -= 1;}} /* n_particles_split was not even. we'll wait to spawn this last particle, to keep an even number, rather than do it right now and break momentum conservation */	
    if(n_particles_split < 1) {return 0;}
    int n0max = DMAX(20 , (int)(3.*(SINK_WIND_SPAWN)+0.1));
#if defined(GALSF_FB_MECHANICAL_SNE_SPAWN)
    n0max = DMAX(6 , (int)(3.*(SINK_WIND_SPAWN)+0.1)); // more conservative to spread over more timesteps to avoid nasty overlaps //
#if (defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)) || defined(SINGLE_STAR_FB_SNE_N_EJECTA_QUADRANT)
    n0max = DMAX(SINGLE_STAR_FB_SNE_N_EJECTA , (int)(3.*(SINK_WIND_SPAWN)+0.1)); if((n0max % 2) != 0) {n0max += 1;} // should ensure n0max is always an even number //
#endif
#endif
    if((n0max % 2) != 0) {n0max += 1;} // should ensure n0max is always an even number //
#if defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    if(P[i].Type==5) {if(P[i].ProtoStellarStage == 6) {n0max = DMAX(n0max, SINGLE_STAR_FB_SNE_N_EJECTA);}} // so that we can spawn the number of wind particles we want, by setting SINK_WIND_SPAWN high it ispossible to spawn multitudes of SINGLE_STAR_FB_SNE_N_EJECTA, but in practice we usually spawn just one
#endif
    const int n_particles_requested = n_particles_split;
    if(n_particles_split > n0max) {n_particles_split = n0max;}


    /* here is where the details of the split are coded, the rest is bookkeeping */
    //double mass_of_new_particle = total_mass_in_winds / n_particles_split; /* don't do this, as can produce particles with extremely large masses; instead wait to spawn */
    double mass_of_new_particle = target_mass_for_wind_spawning(i); double mass_of_new_particle_default,mass_of_new_particle_prev; mass_of_new_particle_default=mass_of_new_particle; mass_of_new_particle_prev=mass_of_new_particle;
    const bool drain_ssp_batch = distribute_ssp_balance && n_particles_split == n_particles_requested;
    const bool drain_ssp_balance = drain_ssp_batch && total_mass_in_winds == *unspawned_mass_ptr;
    const bool drain_ssp_source = drain_ssp_batch && total_mass_in_winds == P[i].Mass;
    /* Size each pair using the full batch so a capped call leaves whole
       pairs in the balance for the next launch. */
    if(distribute_ssp_balance) {mass_of_new_particle = total_mass_in_winds / n_particles_requested;}
#if defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    if(P[i].Type==5) {if(P[i].ProtoStellarStage == 6) {mass_of_new_particle = total_mass_in_winds/(double) n_particles_split;}} // ejecta will have the gas mass resolution except the last batch which will lower masses
#endif
    printf("Task %d wants to create %g mass in wind with %d new particles each of mass %g \n .. splitting sink %d using hydro element %d\n", ThisTask,total_mass_in_winds, n_particles_split, mass_of_new_particle, i, dummy_cell_i_to_clone);

    /* the spawned wind elements are gas, taking a slot in both P[] and CellP[] at the same index, so
       both capacities have to hold them */
    if(!gizmo_particle_index_fits_live_tree(NumPart + num_already_spawned + n_particles_split))
    {
        /* Storage has room; the tree standing right now does not reach these slots, and spawned wind
         * elements are inserted into it.  Decline this spawn the way the routine already declines
         * when it is out of room -- the wind is spawned after the next rebuild instead. */
        printf("On Task=%d we skip spawning %d wind elements from sink %d: the standing tree has only %d particle slots. They can spawn after the next tree rebuild.\n", ThisTask, n_particles_split, i, All.TreeParticleSlots);
        fflush(stdout);
        return 0;
    }
    if(NumPart + num_already_spawned + n_particles_split >= All.MaxPart ||
       NumPart + num_already_spawned + n_particles_split >= All.MaxPartGas)
    {
        printf("On Task=%d there is no room to spawn a wind element: %d particles are here (+%d already spawned this step) and this rank holds %d particle and %d gas slots. Raise ParticleNumberMemoryImbalance_Limit (PartAllocFactor) so a rank may be assigned more of them, or spread the run over more ranks.\n", ThisTask, NumPart, num_already_spawned, All.MaxPart, All.MaxPartGas);
        fflush(stdout); endrun(8888);
        return 0;   /* no space left: honor the no-split contract (return 0) instead of spawning past MaxPart */
    }
    double launch_kernel = P[i].KernelRadius;
#ifndef SINGLE_STAR_SINK_DYNAMICS
    if(bh_wind) {
        /* A rank-local template can be far away. Use the sink's own physical
         * resolution as the ceiling, even when the hydro kernel fills with
         * ejecta or the rank has no ambient gas. */
        const double source_scale = DMAX(launch_kernel, ForceSoftening_KernelRadius(i));
        launch_kernel = wind_only_template ? source_scale :
            DMAX(launch_kernel, DMIN(source_scale, P[dummy_cell_i_to_clone].KernelRadius));
    }
#endif
    double d_r = 0.25 * KERNEL_CORE_SIZE * launch_kernel;
    Vec3<double> template_separation = P[dummy_cell_i_to_clone].Pos - P[i].Pos;
    nearest_xyz(template_separation, -1);
    const double r2 = template_separation.norm_sq();
    double radius_limit = 0.5 * sqrt(r2);
#ifndef SINGLE_STAR_SINK_DYNAMICS
    /* A single close ambient cell must not shrink the shell below the
     * resolution of the gas that supplies its initial fluid state. */
    if(bh_wind) {
        radius_limit = wind_only_template ? d_r :
            DMAX(radius_limit, 0.25 * P[dummy_cell_i_to_clone].Get_Particle_Size());
    }
#endif
    d_r = DMIN(d_r, radius_limit);
#ifndef SELFGRAVITY_OFF
    d_r = DMAX(d_r , 2.0*EPSILON_FOR_TREERND_SUBNODE_SPLITTING * All.ForceSoftening[0]);
#endif
#ifdef SINK_WIND_SPAWN_SET_BFIELD_POLTOR
    d_r = DMIN(d_r , All.Sink_spawn_injectionradius/All.cf_atime); /* KYSu: sets spawn scale manually */
#endif
#ifdef SINK_GRAVCAPTURE_FIXEDSINKRADIUS
    d_r = DMIN(P[i].SinkRadius, d_r); //launch close to the sink
#endif
#if (defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM) && defined(PARTICLE_EXCISION)) || defined(GALSF_FB_MECHANICAL_SNE_SPAWN)
    static constexpr uint64_t SPAWN_RADIUS_RNG_SALT = gizmo_loop_rng_salt("spawn_radius");
#endif
#if defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM) && defined(PARTICLE_EXCISION)
    if(is_particle_a_special_zoom_target(i)) {double rmin=All.ForceSoftening[3], r=sqrt(r2), r0=0.5*(rmin+r)*(1.+0.1*particle_random_number(i, SPAWN_RADIUS_RNG_SALT, (uint64_t)All.Ti_Current, 0)); d_r=r0;} // make sure to spawn OUTSIDE of the excision radius!
#endif
#if defined(GALSF_FB_MECHANICAL_SNE_SPAWN)
    if(P[i].Type == 4) {double rmin=All.ForceSoftening[4], r=sqrt(r2), r0=0.5*(rmin+r)*(0.5+1.5*particle_random_number(i, SPAWN_RADIUS_RNG_SALT, (uint64_t)All.Ti_Current, 1)); d_r=r0;} // need a generous padding to ensure no overlaps
#endif
    long bin, bin_0; for(bin = 0; bin < TIMEBINS; bin++) {if(TimeBinCount[bin] > 0) break;} /* gives minimum active timebin of any particle */
    bin_0 = bin; int i0 = i; /* save minimum timebin, also save ID of sink particle for use below */
    bin = P[i0].TimeBin; /* make this particle active on the BH/star timestep */
    Vec3<double> veldir, dpdir; // velocity direction to spawn in - declare outside the loop so we remember it from the last iteration
    int mode = 0; // 0 if doing totally random directions, 1 if collimated, 2 for 3-axis isotropized, and 3 if using an angular grid,  4 old collimatation script, position isotropic velicity coliminated within certain open angle (might be useful to still keep this option owing to the free open angle choice and better sampling the magnetic field geometry)
#if defined(SINGLE_STAR_FB_JETS) || defined(JET_DIRECTION_FROM_KERNEL_AND_SINK) || defined(SINK_FB_COLLIMATED)
    mode = 1; // collimated mode
#endif
#ifdef SINK_RIAF_SUBEDDINGTON_MODEL
    mode=0; // broad-angle default, but will modify below
#endif
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    mode = 0;
#if defined(SINGLE_STAR_FB_JETS)
    mode = 1; // launch polar jets
#endif
#if defined(SINGLE_STAR_FB_WINDS)
    if(P[i].Type==5) {if(P[i].ProtoStellarStage == 5) {
        mode = 2; // winds use 3-axis isotropized directions
#if defined(SINGLE_STAR_FB_JETS)
        if(P[i].wind_mode == 2) {mode = 1;} // we inject winds with the FIRE module, we only spawn polar jets here
#endif
    }}
#endif
#if defined(SINGLE_STAR_FB_SNE)
    if(P[i].Type==5) {if(P[i].ProtoStellarStage == 6) {mode = 3;}} // SNe use an angular grid
#endif
#endif // single-star evolution clause
    if(P[i].Type==3) {mode = 1;} // special particle spawn is collimated
    if(P[i].Type==4) {mode = 0;} // FIRE batches use whole antipodal pairs, including in hybrid builds

    // based on the mode we're in, let's pick a fixed orthonormal basis that all spawned elements are aware of
    Vec3<double> jz={0,0,1},jy={0,1,0},jx={1,0,0};  /* set up a coordinate system [xyz if we don't have any other information */
#ifndef SINGLE_STAR_FB_JETS_TEST_FIXED_Z  /* TESTING ONLY: pin the launch axis to +/-z by keeping the default
                                  basis, skipping the angular-momentum reorientation and the
                                  precession below, so a launch geometry can be checked against a
                                  known axis. Real jets follow the disk/spin axis, so this is not
                                  physical for production. */
#ifdef SINK_FOLLOW_ACCRETED_ANGMOM  /* use local angular momentum to estimate preferred directions/coordinates for spawning */
    int set_axis_from_angmom = (mode==1);
#if defined(SINK_RIAF_SUBEDDINGTON_MODEL) || defined(SINK_TEST_WIND_MIXED_FASTSLOW)
    if(P[i].Type==5) {set_axis_from_angmom = 1;} // the mode set above can be isotropic here, but the jet pairs chosen below are collimated and need the axis
#endif
    if(set_axis_from_angmom){ // set up so that the z axis is the angular momentum vector
#ifdef JET_DIRECTION_FROM_KERNEL_AND_SINK // Jgas stores total angmom in COM frame of sink-gas system; use this for direction
        double Jtot=P[i].Jgas_in_Kernel.norm_sq();
        if(Jtot>0) {Jtot=1/sqrt(Jtot); jz = P[i].Jgas_in_Kernel * Jtot;}
#else
        double Jtot=P[i].Sink_Specific_AngMom.norm_sq();
        if(Jtot>0) {Jtot=1/sqrt(Jtot); jz = P[i].Sink_Specific_AngMom * Jtot;}
#endif
        Jtot=jz[1]*jz[1]+jz[2]*jz[2]; if(Jtot>0) {Jtot=1/sqrt(Jtot); jy={0, jz[2]*Jtot, -jz[1]*Jtot};} else {jy={0, 1, 0};}
        jx = cross(jz, jy);
    }
#endif
    if(mode == 3){ // if doing an angular grid, need some fixed coordinates to orient it, but want to switch em up each time to avoid artifacts
        static constexpr uint64_t EJECTA_GRID_BASIS_RNG_SALT = gizmo_loop_rng_salt("ejecta_grid_basis");
        get_random_orthonormal_basis(i, EJECTA_GRID_BASIS_RNG_SALT, (uint64_t)All.Ti_Current, jx, jy, jz);
    }
#ifdef SINK_WIND_SPAWN_SET_JET_PRECESSION /* rotate the jet angle according to the explicitly-included precession parameters */
    double degree = All.Sink_jet_precess_degree, period = All.Sink_jet_precess_period/UNIT_TIME_IN_GYR; Vec3<double> new_dir;
    new_dir[0]= jx[0]*cos(degree/180.*M_PI)-jx[2]*sin(degree/180.*M_PI); new_dir[1]= 1.0*jx[1]; new_dir[2]= jx[0]*sin(degree/180.*M_PI)+jx[2]*cos(degree/180.*M_PI);
    jx[0]= new_dir[0]*cos(2.*M_PI/period*All.Time)-new_dir[1]*sin(2.*M_PI/period*All.Time); jx[1]= new_dir[0]*sin(2.*M_PI/period*All.Time)+new_dir[1]*cos(2.*M_PI/period*All.Time); jx[2]= new_dir[2];

    new_dir[0]= jy[0]*cos(degree/180.*M_PI)-jy[2]*sin(degree/180.*M_PI); new_dir[1]= 1.0*jy[1]; new_dir[2]= jy[0]*sin(degree/180.*M_PI)+jy[2]*cos(degree/180.*M_PI);
    jy[0]= new_dir[0]*cos(2.*M_PI/period*All.Time)-new_dir[1]*sin(2.*M_PI/period*All.Time); jy[1]= new_dir[0]*sin(2.*M_PI/period*All.Time)+new_dir[1]*cos(2.*M_PI/period*All.Time); jy[2]= new_dir[2];

    new_dir[0]= jz[0]*cos(degree/180.*M_PI)-jz[2]*sin(degree/180.*M_PI); new_dir[1]= 1.0*jz[1]; new_dir[2]= jz[0]*sin(degree/180.*M_PI)+jz[2]*cos(degree/180.*M_PI);
    jz[0]= new_dir[0]*cos(2.*M_PI/period*All.Time)-new_dir[1]*sin(2.*M_PI/period*All.Time); jz[1]= new_dir[0]*sin(2.*M_PI/period*All.Time)+new_dir[1]*cos(2.*M_PI/period*All.Time); jz[2]= new_dir[2];
#endif    
#endif  /* closes !SINGLE_STAR_FB_JETS_TEST_FIXED_Z */

    /* create the  new particles to be added to the end of the particle list :
        i is the sink particle tag, j is the new "spawed" particle's location, dummy_cell_i_to_clone is a dummy gas cell's tag to be used to init the wind particle */
    int mode_default = mode, mode_prev = mode;
    double sne_cr_source_speed;
    const double v_magnitude_physical_default = get_spawned_cell_launch_speed(i, P, ssp_ejecta_age, sne_cr_source_speed);
    double v_magnitude_physical = v_magnitude_physical_default, v_magnitude_physical_prev = v_magnitude_physical;
    
#if defined(SINK_TEST_WIND_MIXED_FASTSLOW) || defined(SINK_RIAF_SUBEDDINGTON_MODEL)
    const SinkWindMix mix = P[i].Type == 5 ? sink_wind_mix(i, mass_of_new_particle_default) : SinkWindMix{};
#endif
    for(j = NumPart + num_already_spawned; j < NumPart + num_already_spawned + n_particles_split; j++)
    {
#ifndef SINGLE_STAR_SINK_DYNAMICS
        double maximum_cell_mass = mass_of_new_particle_default;
#endif
#if defined(SINK_TEST_WIND_MIXED_FASTSLOW) || defined(SINK_RIAF_SUBEDDINGTON_MODEL)
        const double fraction_to_spawn_in_jet = P[i].Type == 5 ? mix.jet_fraction : 0.;
        if(P[i].Type == 5) {
            const double m0_newparticlemass_for_target_spawnedmass = mix.wind_mass;
#ifndef SINGLE_STAR_SINK_DYNAMICS
            maximum_cell_mass = m0_newparticlemass_for_target_spawnedmass;
#endif
            mode = mode_default; mass_of_new_particle=m0_newparticlemass_for_target_spawnedmass; v_magnitude_physical=v_magnitude_physical_default;
            if((j - (NumPart + num_already_spawned)) % 2) {mode=mode_prev; v_magnitude_physical=v_magnitude_physical_prev; mass_of_new_particle=mass_of_new_particle_prev;  /* for every-other particle, need to match previous for conservation */
            } else { /* collimated jet */
                static constexpr uint64_t JET_OR_WIND_RNG_SALT = gizmo_loop_rng_salt("spawn_jet_or_wind");
                if(particle_random_number(i, JET_OR_WIND_RNG_SALT, (uint64_t)All.Ti_Current, (uint64_t)(j - (NumPart + num_already_spawned))) < fraction_to_spawn_in_jet) {
                    mode=1; mass_of_new_particle=mix.jet_mass; v_magnitude_physical = mix.jet_velocity;
                } else { /* isotropic/broad-angle wind */
                    mode=0; mass_of_new_particle=m0_newparticlemass_for_target_spawnedmass; v_magnitude_physical=v_magnitude_physical_default; /* isotropic slow wind */
                }
            }
        }
#endif
#ifndef SINGLE_STAR_SINK_DYNAMICS
        /* Admit a pair only when either draw is affordable. Then debit the
         * sampled mass, so admission cannot favor the light jet pairs. */
        const int launched = j - (NumPart + num_already_spawned);
        if(bh_wind && launched % 2 == 0) {
            const int packet_size = IMIN(2, n_particles_split - launched);
            if(packet_size * maximum_cell_mass > total_mass_in_winds) {
                n_particles_split = launched;
                break;
            }
            total_mass_in_winds -= packet_size * mass_of_new_particle;
        }
#endif
        v_magnitude_physical_prev = v_magnitude_physical; mode_prev = mode; mass_of_new_particle_prev=mass_of_new_particle;

        /* Clone the 'dummy' particle so various fields are set appropriately */
        P[j] = P[dummy_cell_i_to_clone]; CellP[j] = CellP[dummy_cell_i_to_clone]; /* set the pointers equal to one another -- all quantities get copied, we only have to modify what needs changing */
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
        cbe_on_gas_cell_destroy(j);
#endif
        domain_clear_work_history(j);   /* a new cell, not a copy of the template's work */
        wakeup_sidecar_mark(j);   /* whole-struct clone inherits the template particle's wakeup into the spawned slot */
#ifdef MHD_MODIFIED_GRADIENT
        CellP[j].MG_cgcoeff = 0; CellP[j].MG_piece_token = 0; CellP[j].MG_envelope = 0;   /* a new cell has no MG state (the template's belongs to another place) */
#endif
#if defined(RT_INFRARED) && defined(COOLING) && !defined(COOLING_OPERATOR_SPLIT)
        CellP[j].InternalEnergy_FromIR_Pending = 0; /* a new cell has absorbed no IR yet (the template's belongs to another place) */
#endif

        /* now we need to make sure everything is correctly placed in timebins for the tree */
        P[j].TimeBin = bin; // get the timebin, and put this particle into the appropriate timebin
        ActiveParticleList.push_back(j);
        NumForceUpdate++;
        TimeBinCount[bin]++; TimeBinCountGas[bin]++; PrevInTimeBin[j] = i0; /* likewise add it to the counters that register how many particles are in each timebin */
        NextInTimeBin[j] = NextInTimeBin[i0]; if(NextInTimeBin[i0] >= 0) {PrevInTimeBin[NextInTimeBin[i0]] = j;} NextInTimeBin[i0] = j; if(LastInTimeBin[bin] == i0) {LastInTimeBin[bin] = j;}
        /* the new cell joins the active list, so like every particle in it the step it carries must end now: find_timesteps
           starts its next step at that end (at the start of the run the carried step has zero length) */
        P[j].dt_step = IMIN(GET_INTEGERTIME_FROM_TIMEBIN(bin), All.Ti_Current);
        P[j].Ti_begstep = All.Ti_Current - P[j].dt_step; P[j].Ti_current = All.Ti_Current;
        P[j].wakeup = -1; wakeup_sidecar_mark(j);
        NeedToWakeupParticles_local = 1;
        /* this is a giant pile of variables to zero out. dont need everything here because we cloned a valid particle, but handy anyways */
        P[j].Particle_DivVel = 0; CellP[j].DtInternalEnergy = 0; CellP[j].HydroAccel = {}; P[j].GravAccel = {};
        P[j].SwallowID = 0;
        CellP[j].Gradients = {};
#ifdef COSMIC_RAY_FLUID
        CellP[j].Face_DivVel_ForAdOps = 0;
#endif
#ifdef TRANSPORT_SUBCYCLE
        CellP[j].Transport_Dt_Subcycle = 0;
#endif
        P[j].NumNgb=cbrt(All.DesNumNgb); // this gets cube rooted at the end of the density loop, so take cbrt here
#ifdef PMGRID
        P[j].GravPM = {};
#endif
#ifdef ENERGY_ENTROPY_SWITCH_IS_ACTIVE
        CellP[j].MaxKineticEnergyNgb = 0;
#endif
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        CellP[j].dMass = 0; CellP[j].DtMass = 0; CellP[j].MassTrue = P[j].Mass; CellP[j].GravWorkTerm = {};
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || defined(ADAPTIVE_GRAVSOFT_FORALL)
        P[j].AGS_zeta = 0;
#ifdef ADAPTIVE_GRAVSOFT_FORALL
        P[j].AGS_KernelRadius = P[j].KernelRadius;
#endif
#endif
#ifdef ADAPTIVE_TREEFORCE_UPDATE
        P[j].tdyn_step_for_treeforce = 0; P[j].time_since_last_treeforce = MAX_REAL_NUMBER; // make sure we get a new tree force right off the bat
#endif
#ifdef CONDUCTION
        CellP[j].Kappa_Conduction = 0;
#endif
#ifdef MHD_NON_IDEAL
        CellP[j].Eta_MHD_OhmicResistivity_Coeff = 0; CellP[j].Eta_MHD_HallEffect_Coeff = 0; CellP[j].Eta_MHD_AmbiPolarDiffusion_Coeff = 0;
#ifdef MHD_NON_IDEAL_EVOLVED_FLUX
        CellP[j].NonIdealMHDFlux = {}; CellP[j].NonIdealMHDFluxPred = {};
#endif
#endif
#ifdef VISCOSITY
        CellP[j].Eta_ShearViscosity = 0; CellP[j].Zeta_BulkViscosity = 0;
#endif
#ifdef TURB_DIFFUSION
        CellP[j].TD_DiffCoeff = 0;
#endif
#if defined(GALSF_SUBGRID_WINDS)
#if (GALSF_SUBGRID_WIND_SCALING==1)
        CellP[j].HostHaloMass = 0;
#endif
#endif
#if defined(GALSF_FB_FIRE_RT_HIIHEATING)
        CellP[j].DelayTimeHII = 0;
#endif
#ifdef GALSF_FB_TURNOFF_COOLING
        CellP[j].DelayTimeCoolingSNe = 0;
#endif
#ifdef GALSF
        CellP[j].Sfr = 0;
#endif
#ifdef SPHAV_CD10_VISCOSITY_SWITCH
        CellP[j].alpha = 0.0;
#endif
#if defined(SINK_THERMALFEEDBACK)
        CellP[j].Injected_Sink_Energy = 0;
#endif
#ifdef RT_RAD_PRESSURE_OUTPUT
        CellP[j].Rad_Accel = {};
#endif
#ifdef RADTRANSFER
        for(k=0;k<N_RT_FREQ_BINS;k++)
        {
            CellP[j].Rad_Je[k] = 0;
            CellP[j].Rad_E_gamma[k] = 0;
#if defined(RT_EVOLVE_ENERGY)
            CellP[j].Rad_E_gamma_Pred[k] = 0; CellP[j].Dt_Rad_E_gamma[k] = 0;
#endif
#if defined(RT_EVOLVE_FLUX) || defined(CBE_INTEGRATOR_RADIATION)
            CellP[j].Rad_Flux[k] = CellP[j].Rad_Flux_Pred[k] = {};
#ifndef RT_COMPGRAD_EDDINGTON_TENSOR
            CellP[j].Dt_Rad_Flux[k] = {};
#endif
#endif
#ifdef RT_EVOLVE_INTENSITIES
            for(int direction = 0; direction < N_RT_INTENSITY_BINS; direction++) {
                CellP[j].Rad_Intensity[k][direction] = CellP[j].Rad_Intensity_Pred[k][direction] =
                    CellP[j].Dt_Rad_Intensity[k][direction] = 0;
            }
#endif
#if defined(TRANSPORT_SUBCYCLE) && defined(RT_RAD_PRESSURE_FORCES) && defined(RT_EVOLVE_ENERGY)
            CellP[j].Dt_Rad_E_gamma_Work[k] = 0;
#endif
        }
#ifdef RT_INFRARED
        CellP[j].Dt_Rad_E_gamma_T_weighted_IR = 0;
#endif
#endif
#if defined(GALSF)
        P[j].StellarAge = All.Time; // use this attibute to save the gas cell's formation time for possible subsequent checks for special behavior on its first timestep
#endif

        /* now set the real hydro variables. */
        /* set the particle ID */ // unsigned int bits; int SPLIT_GENERATIONS = 4; for(bits = 0; SPLIT_GENERATIONS > (1 << bits); bits++); /* the particle needs an ID: we give it a bit-flip from the original particle to signify the split */
        P[j].ID = All.SpawnedWindCellID; /* update:  We are using a fixed wind ID, to allow for trivial wind particle identification */
#if defined(SINGLE_STAR_SINK_DYNAMICS)
        if(P[i].Type == 5 && mass_of_new_particle >= 0.5*P[i].Sink_Formation_Mass) {P[j].ID = All.SpawnedWindCellID + 1;} // nominal-resolution single-star ejecta need no special treatment
#endif
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
        CellP[j].SpawnedEjectaOrigin = (P[j].ID == All.SpawnedWindCellID) ? (P[i].Type == 4 ? 1 : 2) : 0;
#endif
        P[j].ID_child_number = P[i].ID_child_number + P[i].ID_generation; P[i].ID_generation++; P[j].ID_generation = P[i].ID; // this allows us to track spawned particles by giving them unique sub-IDs. Remember we MUST NEVER alter an existing particle ID OR ID_child_number!
        P[j].Mass = mass_of_new_particle; /* assign masses to both particles (so they sum correctly) */ if(P[j].Type==0) {CellP[j].Mass = P[j].Mass;}
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        CellP[j].MassTrue = P[j].Mass;
#endif
        P[i].dp -= P[j].Mass * P[i].Vel; /* track momentum change from mass loss for tree node update */
        P[i].Mass -= P[j].Mass; /* make sure the operation is mass conserving! */ if(P[i].Type==0) {CellP[i].Mass = P[i].Mass;}
        *unspawned_mass_ptr -= P[j].Mass; /* remove the mass successfully spawned, to update the remaining unspawned mass in whichever reservoir is active */

#if defined(METALS) && (defined(SINGLE_STAR_FB_JETS) || defined(SINGLE_STAR_FB_WINDS) || defined(SINGLE_STAR_FB_SNE) || defined(GALSF_FB_MECHANICAL_SNE_SPAWN) || (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4))
        double yields[NUM_METAL_SPECIES]={0};
#ifdef GALSF_FB_MECHANICAL_SNE_SPAWN
        if(P[i].Type == 4) {
            double ejecta_mass = spawning_snia ? 1.4 : 10.5;
            get_SNe_yields(yields, i, ssp_ejecta_age, spawning_snia, &ejecta_mass);
        } else
#endif
        {get_jet_yields(yields,i);}
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION) && defined(SINGLE_STAR_FB_WINDS)
        if(P[i].Type==5) {if((P[i].ProtoStellarStage == 5) && (P[i].wind_mode==1)) {get_wind_yields(yields,i);}} // get abundances in wind
#endif
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION) && defined(SINGLE_STAR_FB_SNE)
        if(P[i].Type==5) {if(P[i].ProtoStellarStage == 6) {double Msne; get_SNe_yields(yields,i,stellar_lifetime_in_Gyr(i),0,&Msne);}} // get sne yields
#endif
        for(k=0;k<NUM_METAL_SPECIES;k++) {P[j].Metallicity[k]=yields[k];}  // update metallicity of spawned cell modules
#endif
        
        // actually lay down position and velocities using coordinate basis
        get_wind_spawn_direction(i, j - (NumPart + num_already_spawned), mode, jy, jz, veldir, dpdir);
        P[j].Pos = P[i].Pos + dpdir * d_r;
        P[j].Vel = P[i].Vel + veldir * (v_magnitude_physical * All.cf_atime);
        P[j].dp = {};
        const auto folds = box_wrap_position_to_primary_image(P[j].Pos);
#ifdef BOX_SHEARING
        for(int fold = 0; fold < folds.up_from_below; fold++) {
            P[j].Vel[BOX_SHEARING_PHI_COORDINATE] -= Shearing_Box_Vel_Offset;
        }
        for(int fold = 0; fold < folds.down_from_above; fold++) {
            P[j].Vel[BOX_SHEARING_PHI_COORDINATE] += Shearing_Box_Vel_Offset;
        }
#else
        (void)folds;
#endif
        CellP[j].VelPred = P[j].Vel;
#ifdef HYDRO_MESHLESS_FINITE_VOLUME
        CellP[j].ParticleVel = P[j].Vel;
#endif
#if defined(USE_TIMESTEP_DILATION_FOR_ZOOMS)
        /* the clone inherited the template cell's factor, which belongs to a different position; this
           cell was assigned a timebin and Ti_begstep of its own above, so freeze its factor here at
           the position just laid down, as any other timestep assignment would */
        P[j].TimestepDilationFactor = return_timestep_dilation_factor(j, P);
#endif
#ifdef TURB_DRIVING
        turb_accel_refresh_for_new_step(j, -1);
#endif

        /* condition number, smoothing length, and density */
        CellP[j].ConditionNumber *= 100.0; /* boost the condition number to be conservative, so we don't trigger madness in the kernel */
#ifndef SINGLE_STAR_SINK_DYNAMICS
        if(bh_wind) {
            /* Transport can see a newborn before its first density pass.
             * Select the kernel-gradient face until it has its own matrix. */
            CellP[j].NV_T = {};
            CellP[j].NV_T_face_weights = {};
            CellP[j].FaceClosureError = 0;
            CellP[j].ConditionNumber = 2. * DMAX(1.e6, CONDITION_NUMBER_DANGER);
#ifdef KERNEL_CRK_FACES
            for(auto& correction : CellP[j].Tensor_CRK_Face_Corrections) {correction = 0;}
#endif
#ifdef MAGNETIC
            CellP[j].Face_Area = {};
#ifdef MHD_CONSTRAINED_GRADIENT
            CellP[j].FlagForConstrainedGradients = 0;
#endif
#endif
        }
#endif
        CellP[j].recent_refinement_flag = 1; /* tag the newly-created cell as recently-refined for all purposes */
#if defined(GALSF_FB_MECHANICAL_SNE_SPAWN) && !defined(SINGLE_STAR_SINK_DYNAMICS)
        if(P[i].Type == 4) {CellP[j].MaxSignalVel = 2. * DMAX(v_magnitude_physical, CellP[j].MaxSignalVel);}
#endif
#if defined(SINGLE_STAR_SINK_DYNAMICS)
        CellP[j].MaxSignalVel = 2.*DMAX(v_magnitude_physical, CellP[j].MaxSignalVel); // need this to satisfy the Courant condition in the first timestep after spawn; note here MaxSignalVel is now defined in physical code units
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
        if(P[i].Type == 5) {P[j].ProtoStellarStage = P[i].ProtoStellarStage;}
        // need to initialize the gas density and search radius so that we get sensible CFL timesteps (which happens before density() is called and we recalculate these self-consistently)
        if(n_particles_split > All.DesNumNgb) { // we are spawning a whole "shell" together, so initialize search radii/densities assuming kernels are confined to the region of spawned material.
            CellP[j].Density = mass_of_new_particle / (4 * M_PI * d_r*d_r*d_r);
            P[j].KernelRadius = P[j].NumNgb * 2.32489404843 * d_r;
        } else { // we are spawning in the jet/wind piecemeal, so use the local density estimator around the star
            CellP[j].Density = P[i].DensityAroundParticle;
            P[j].KernelRadius = P[i].KernelRadius;
        }
        /* New particle's KernelRadius was just initialized. Mark h-dirty for
         * all caches that survive across this spawn (caches whose range covers
         * j). The new particle is appended, so a kept index built before it
         * fails its particle-count check and is rebuilt; this h-dirty mark keeps
         * the compact_xyzh.h slot fresh-on-next-build. */
        gizmo_mark_kernel_radius_only_dirty_indices(&j, 1);   /* its position and type are announced when it is inserted */
#endif
#endif
#ifndef SINGLE_STAR_SINK_DYNAMICS
        if(bh_wind) {
            // Give the first drift a scale consistent with the launch shell.
            P[j].KernelRadius = DMIN(launch_kernel, d_r / (0.25 * KERNEL_CORE_SIZE));
#ifdef ADAPTIVE_GRAVSOFT_FORALL
            P[j].AGS_KernelRadius = P[j].KernelRadius;
#endif
            if(wind_only_template) {CellP[j].Density = 0;} // use the isolated-cell seed below
            gizmo_mark_kernel_radius_only_dirty_indices(&j, 1);
        }
#endif
        /* The density above is only a guess for the single timestep before this cell's first density
           pass, but it has to be positive and finite: a zero seed -- which is what the spawning sink
           hands over whenever no gas lies inside its own kernel, so its density estimator is empty --
           gives zero pressure, a 0/0 sound speed, zero conduction and viscosity timesteps, and an
           infinite cell volume in the magnetic field seed below. Fall back to, and keep a loose floor
           well below, the density the density loop itself assigns an element with no neighbors in its
           kernel. The floor is deliberately far under that value because the seeded kernel radius can
           badly under-estimate the converged one, which would over-estimate the density. */
        double rho_alone_in_kernel = 0;
        if((P[j].KernelRadius > 0) && isfinite(P[j].KernelRadius)) {rho_alone_in_kernel = P[j].Mass / (VOLUME_NORM_COEFF_FOR_NDIMS * pow((double)P[j].KernelRadius, (double)NUMDIMS));}
        if(!(rho_alone_in_kernel > 0) || !isfinite(rho_alone_in_kernel)) {rho_alone_in_kernel = CellP[dummy_cell_i_to_clone].Density;} /* the cloned element always has positive density */
        if(!(CellP[j].Density > 0) || !isfinite(CellP[j].Density)) {CellP[j].Density = rho_alone_in_kernel;}
        CellP[j].Density = DMAX(CellP[j].Density , 0.01 * rho_alone_in_kernel);
#ifdef HYDRO_EXPLICITLY_INTEGRATE_VOLUME
        CellP[j].Density_ExplicitInt = 0; /* unset: the first density pass starts it from this cell's own kernel density, not the clone's or the seed guess above */
        CellP[j].KernelDensityForVolumeRelaxation = 0; /* set by this cell's first density pass */
#endif

        /* note, if you want to use this routine to inject magnetic flux or cosmic rays, do this below */
#if defined(SINK_WIND_SPAWN_SET_BFIELD_POLTOR)
        CellP[j].IniDen = -1. * CellP[j].Density; /* this is essentially acting like a bitflag, to signal to the code that the density needs to be recalculated because a spawn event just occurred */
#endif
#ifdef MAGNETIC
        get_wind_spawn_magnetic_field(j, dummy_cell_i_to_clone, mode, jy, jz, dpdir, d_r);
#endif
#ifdef COSMIC_RAY_FLUID
#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 1)
        CellP[j].DtCREgyNewInjectionFromShocks=0;
#elif defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
        CellP[j].CRShock = {};
#if defined(COOLING) && !defined(COOLING_OPERATOR_SPLIT)
        CellP[j].CRShockCoolingPayment = 0.;
#endif
#endif
        int k_CRegy; for(k_CRegy=0;k_CRegy<N_CR_PARTICLE_BINS;k_CRegy++) /* initialize CR energy and other related terms to nil */
        {
            CellP[j].CosmicRayEnergyPred[k_CRegy]=CellP[j].CosmicRayEnergy[k_CRegy]=CellP[j].DtCosmicRayEnergy[k_CRegy]=0;
#if defined(TRANSPORT_SUBCYCLE) && !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && !defined(CRFLUID_EVOLVE_SPECTRUM)
            CellP[j].DtCosmicRayEnergy_StreamingLoss[k_CRegy]=0;
#endif
#ifdef CRFLUID_EVOLVE_SPECTRUM
            CellP[j].CosmicRay_Number_in_Bin[k_CRegy]=CellP[j].DtCosmicRay_Number_in_Bin[k_CRegy]=0;
#endif
            CellP[j].CosmicRayFlux[k_CRegy] = {}; CellP[j].CosmicRayFluxPred[k_CRegy] = {};
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
            for(int kAlf = 0; kAlf < 2; kAlf++) {CellP[j].CosmicRayAlfvenEnergy[k_CRegy][kAlf] = CellP[j].CosmicRayAlfvenEnergyPred[k_CRegy][kAlf] = CellP[j].DtCosmicRayAlfvenEnergy[k_CRegy][kAlf] = 0;}
#endif
        } /* complete CR initialization to null */
#endif
        CellP[j].InternalEnergy = All.Sink_outflow_temperature / (  MEAN_MOLECULAR_WEIGHT_DEFAULT * (GAMMA_DEFAULT-1.) * U_TO_TEMP_UNITS ); /* internal energy, determined by desired wind temperature (assume fully ionized primordial gas with gamma=5/3) */
#ifdef SINK_RIAF_SUBEDDINGTON_MODEL
        CellP[j].InternalEnergy = 0.01 * (0.5*v_magnitude_physical*v_magnitude_physical); /* set to be 1% of the kinetic energy of the ejecta, here */
#endif
#if defined(SINGLE_STAR_FB_SNE) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
        double sne_energy_fraction_in_thermal = 1.e-3;
        if(P[i].Type==5) {if(P[i].ProtoStellarStage == 6) {CellP[j].InternalEnergy = All.MinGasTemp / (  MEAN_MOLECULAR_WEIGHT_MOLECULAR * (1.4-1.) * U_TO_TEMP_UNITS ) + sne_energy_fraction_in_thermal/(1.-sne_energy_fraction_in_thermal) * pow(single_star_SN_velocity(i),2.0);}}
#endif
        CellP[j].InternalEnergyPred = CellP[j].InternalEnergy;
        CellP[j].MeanMolecularWeight = MEAN_MOLECULAR_WEIGHT_DEFAULT; CellP[j].Gamma = GAMMA_DEFAULT; /* the ionized ideal gas assumed when the energy above was set from a desired temperature */
        CellP[j].Temperature = CellP[j].gas_temperature_from_u(CellP[j].InternalEnergy);
        set_eos_pressure(j, P, CellP); /* the clone carries the template's cached pressure: recompute it for this cell's own energy and density */
#ifndef SINGLE_STAR_SINK_DYNAMICS
        if(bh_wind) {
            // The first drift precedes the newborn's first hydro signal estimate.
            const double signal = DMAX(CellP[j].effective_soundspeed(), CellP[j].fast_MHD_wavespeed());
            CellP[j].MaxSignalVel = 2. * DMAX(v_magnitude_physical, signal);
        }
#endif
#ifdef CHIMES
        /* the new cell's own CHIMES state, as a split makes one: the clone's solver settings, arrays of its own (never the clone's), and
           abundances for new material in the state every cell of the run starts in (InitIonState), with this cell's elements; its next
           cooling step evolves them */
        ChimesGasVars[j] = ChimesGasVars[dummy_cell_i_to_clone];
        allocate_gas_abundances_memory(&(ChimesGasVars[j]), &ChimesGlobalVars);
#ifdef COOL_METAL_LINES_BY_SPECIES
        chimes_update_element_abundances(j, P, CellP);
#endif
        ChimesGasVars[j].InitIonState = ChimesInitIonState;
        initialise_gas_abundances(&(ChimesGasVars[j]), &ChimesGlobalVars);
        chimes_cache_solved_state(j, CellP[j].InternalEnergy, CellP);
#ifdef CHIMES_TURB_DIFF_IONS
        chimes_update_turbulent_abundances(j, 1, P, CellP); /* the abundance-times-mass of this cell, not the clone's */
#endif
#endif
#ifdef EOS_ANCHOR_INTERNALENERGY_IN_DRIFTS
        CellP[j].u_anchor = CellP[j].InternalEnergy;
#endif

#if defined(COSMIC_RAY_FLUID) && defined(SINK_COSMIC_RAYS) /* inject cosmic rays alongside wind injection */
        double eps_cr = evaluate_sink_cosmicray_efficiency(P[i].Sink_Mdot,P[i].Sink_Mass,i);
        double fac_wind_corr = All.Sink_accreted_fraction / (1.-All.Sink_accreted_fraction); /* ratio of accretion to outflow rate */
#ifdef SINK_RIAF_SUBEDDINGTON_MODEL
        /* here eps_cr is relative to the raw jet power set by the physical model. this is not the kinetic energy of the spawned cells, which can be launched slower and does not limit it */
        if(P[i].Type==5) {
            double Mdot_wind = P[i].Sink_Mdot_ROI - P[i].Sink_Mdot; fac_wind_corr = 0;
            if(Mdot_wind > 0) {fac_wind_corr = evaluate_sink_jet_efficiency(P[i].Sink_Mdot,P[i].Sink_Mass) * P[i].Sink_Mdot / Mdot_wind;}
        } else {fac_wind_corr = 0.5 * v_magnitude_physical*v_magnitude_physical / (C_LIGHT_CODE*C_LIGHT_CODE);} /* no accretion model for other sources: relative to the kinetic energy */
#endif
        double dEcr = eps_cr * P[j].Mass * fac_wind_corr * C_LIGHT_CODE*C_LIGHT_CODE;
#if defined(SINK_RIAF_SUBEDDINGTON_MODEL) || defined(SINK_TEST_WIND_MIXED_FASTSLOW)
        if(mode != 1) {dEcr=0;} else if(P[i].Type==5) {dEcr = (fraction_to_spawn_in_jet > 0. && P[j].Mass > 0.) ? (dEcr * mass_of_new_particle_default / (fraction_to_spawn_in_jet * P[j].Mass)) : 0.;} /* only the jet cells carry CR energy: weight by their mass and number fraction so the total over the outflow is preserved */
#endif
        if(P[i].Type==4) {dEcr=0;} /* stellar ejecta are not powered by accretion: their CRs are injected below */
#if defined(SINK_CR_INJECTION_AT_TERMINATION)
        CellP[j].Sink_CR_Energy_Available_For_Injection = dEcr;     /* store energy for later injection */
#else
        inject_cosmic_rays(dEcr, v_magnitude_physical, 5, j, veldir.data, P, CellP, -1); /* inject directly */
#endif
#endif
#if defined(COSMIC_RAY_FLUID) && defined(CR_DYNAMICAL_INJECTION_IN_SNE) && defined(GALSF_FB_MECHANICAL_SNE_SPAWN) /* CRs from SNe carried by the spawned ejecta: same fraction of the initial ejecta energy as for the directly-coupled ejecta */
        if(sne_cr_source_speed > 0.) {
            const double energy = 0.5 * All.CosmicRay_SNeFraction * P[j].Mass * sne_cr_source_speed * sne_cr_source_speed;
            inject_cosmic_rays(energy, sne_cr_source_speed, 0, j, veldir.data, P, CellP, -1);
        }
#endif
        /* Note: New tree construction can be avoided because of  `force_add_element_to_tree()' */
        force_add_element_to_tree(i0, j);// (buggy) /* we solve this by only calling the merge/split algorithm when we're doing the new domain decomposition */
    }
    if(drain_ssp_source) {P[i].Mass = 0;}
    host_walk_shadow_update_particle(i);
    if(drain_ssp_source || drain_ssp_balance || *unspawned_mass_ptr < 0) {*unspawned_mass_ptr=0;}
    return n_particles_split;
}
#endif



#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4)
/* routine for injection from sink boundary around 'special' particle types */
void special_rt_feedback_injection(void)
{
    double L0_cgs = 7.e45, MdotJetMsunYr=1., mspecial_tot=0; int iBH0=-1, k;
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES == 3)
    L0_cgs = 1.e43; MdotJetMsunYr = 1.e-3;
#endif
    for(k=0;k<SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM;k++) {mspecial_tot += All.Mass_of_SpecialParticle[k];}
    if(mspecial_tot <= 0) {return;}
    double delta_wt_sum = 0, delta_wt_sumsum, r_min = All.ForceSoftening[3] * All.cf_atime, r_max = 5. * r_min, dt = All.TimeStep, subgrid_lum = L0_cgs / (UNIT_ENERGY_IN_CGS/UNIT_TIME_IN_CGS), de_00 = subgrid_lum * dt; if(dt <= 0) {return;}
    /* Owner-only scans: bound by the LOCAL particle count, not NumPart. A live
       ghost pool (hydro-corridor span / TRANSPORT_SUBCYCLE) extends NumPart with
       ghost COPIES of remote particles: including them here double-counts the
       MPI-summed weight normalization below (owner rank + ghost-holding rank),
       and a ghost copy of the target BH would absorb the reservoir update into
       a discarded slot. ghost_get_num_local()==NumPart when no pool is live. */
    int n_local_real = ghost_get_num_local();
    int n_wt = 0, i; for(i=0;i<n_local_real;i++) {
        if(is_particle_a_special_zoom_target(i)) {iBH0=i;}
        if(P[i].Type != 0) {continue;}
        Vec3<double> dp{All.cf_atime*(double)P[i].Pos[0], All.cf_atime*(double)P[i].Pos[1], All.cf_atime*(double)P[i].Pos[2]};
        double r2 = dp.norm_sq(), wt, wt_new=0, r;
        r = sqrt(r2); if(r < r_min || r >= r_max) {continue;}
        double vol = P[i].Mass / (CellP[i].Density*All.cf_a3inv), cos_t = dp[0] / r;
        wt = 1.e-5 * pow(fabs(cos_t),8) * vol * (r_max*r_max/(r*r)-1.); delta_wt_sum += wt;
    }
    MPI_Allreduce(&delta_wt_sum, &delta_wt_sumsum, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD); // collect the information on weight sums
    if(All.Time <= All.TimeBegin) {return;}
    if(delta_wt_sumsum <= 0) {return;}
    for(i=0;i<n_local_real;i++) {   /* owner-only: see bound rationale above */
        if(P[i].Type != 0) {continue;}
        Vec3<double> dp{All.cf_atime*(double)P[i].Pos[0], All.cf_atime*(double)P[i].Pos[1], All.cf_atime*(double)P[i].Pos[2]};
        double r2 = dp.norm_sq(), wt, wt_new=0, r, de;
        r = sqrt(r2); if(r < r_min || r >= r_max) {continue;}
        double vol = P[i].Mass / (CellP[i].Density*All.cf_a3inv), cos_t = dp[0] / r;
        wt = 1.e-5 * pow(fabs(cos_t),8) * vol * (r_max*r_max/(r*r)-1.); de = de_00 * wt / delta_wt_sumsum;
        if(de <= 0 || !isfinite(de)) {continue;}
        k=RT_FREQ_BIN_INFRARED; double T00 = 1.e5, f0 = de * C_LIGHT_CODE / r;
        if(CellP[i].Radiation_Temperature > 0 && CellP[i].Rad_E_gamma[k] > 0) {CellP[i].Radiation_Temperature = (CellP[i].Rad_E_gamma[k] + de)/(CellP[i].Rad_E_gamma[k]/CellP[i].Radiation_Temperature + de/T00);} else {CellP[i].Radiation_Temperature = T00;}
        CellP[i].Rad_E_gamma[k] += de; CellP[i].Rad_E_gamma_Pred[k] += de;
        int j; for(j=0;j<3;j++) {CellP[i].Rad_Flux[k][j] += f0 * dp[j]; CellP[i].Rad_Flux_Pred[k][j] += f0 * dp[j];}
    }
    if(iBH0 >= 0) {
        P[iBH0].unspawned_wind_mass += MdotJetMsunYr * dt * (6.304e25 * UNIT_TIME_IN_CGS/UNIT_MASS_IN_CGS); // will sent to jets subroutine, for spawning, alongside radiation injection //
        double n_unspawned = P[iBH0].unspawned_wind_mass / ((SINK_WIND_SPAWN)*target_mass_for_wind_spawning(iBH0)); // number of spawned gas cells that can be made from the mass in the reservoir
        if(n_unspawned> Max_Unspawned_MassUnits_fromSink) {Max_Unspawned_MassUnits_fromSink = n_unspawned;} // track the maximum integer number of elements this sink could spawn
        P[iBH0].Sink_Specific_AngMom[0]=1; P[iBH0].Sink_Specific_AngMom[1]=0; P[iBH0].Sink_Specific_AngMom[2]=0; // placeholder direction; not yet set to the desired physical direction
    }
    return;
}
#endif


#ifdef SINK_WIND_SPAWN
/* Which reservoir currently feeds discrete spawning. This must agree with the channel that
   target_mass_for_wind_spawning() below prices cells for, or mass banks at one resolution and spawns at
   another. Only the STARFORGE accretion-jet channel banks into unspawned_jet_mass: that is a type-5 sink
   in a build that compiles the jets, and it is the same eligibility single_star_jet_mdot() applies. SNe
   ejecta always uses unspawned_wind_mass, and at main sequence the winds use it while they hold the
   channel. The black-hole outflow producer also writes unspawned_wind_mass; the jets ARE compiled in that
   build, but it deposits onto a special zoom target, which is type 3, so it never addresses a particle this
   function routes to the jet reservoir. Keep that in mind if the special-target type ever changes. */
double* active_unspawned_mass_ptr(int i)
{
#ifdef SINGLE_STAR_FB_JETS
    if(P[i].Type == 5) {
#if defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
        if(P[i].ProtoStellarStage >= 6) {return &P[i].unspawned_wind_mass;} // supernova ejecta, and anything folded in on the way past it. This must not require SINGLE_STAR_FB_WINDS: a jets+SNe build still reaches stage 6, and routing it to the jet reservoir would bank the ejecta in one reservoir and drain the other
#endif
#if defined(SINGLE_STAR_FB_WINDS) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
        if((P[i].ProtoStellarStage == 5) && (P[i].wind_mode == 1)) {return &P[i].unspawned_wind_mass;} // main-sequence winds hold the channel
#endif
        return &P[i].unspawned_jet_mass; // jets are the only, or the currently dominant, discrete-spawn channel
    }
#endif
    return &P[i].unspawned_wind_mass;
}
#endif


/* simple routine that evaluates the target cell mass for the spawning subroutine */
double target_mass_for_wind_spawning(int i)
{
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES == 3) // replace later as needed //
    if(is_particle_a_special_zoom_target(i)) {return 1.e-9/UNIT_MASS_IN_SOLAR;} //
#endif
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4) // replace later as needed //
    if(is_particle_a_special_zoom_target(i)) {return 1.e-6/UNIT_MASS_IN_SOLAR;} //
#endif

#if defined(GALSF_FB_MECHANICAL_SNE_SPAWN)
    if(P[i].Type==4) {return 0.5 / UNIT_MASS_IN_SOLAR;} // replace later as needed //
#endif
    
#ifdef SINK_WIND_SPAWN

#if defined(SINGLE_STAR_FB_WINDS) && defined(SINGLE_STAR_STARFORGE_PROTOSTELLAR_EVOLUTION)
    if(P[i].Type==5) {
#if defined(SINGLE_STAR_AND_SSP_HYBRID_MODEL) || defined(SINK_SCALE_SPAWNINGMASS_WITH_INITIALMASS) // we specify the value relative to Sink_Formation_Mass
        if((All.Cell_Spawn_Mass_ratio_MS>0.0)&&(P[i].ProtoStellarStage == 5)&&(P[i].wind_mode==1)) {return All.Cell_Spawn_Mass_ratio_MS * P[i].Sink_Formation_Mass;} //use different (probably lower) mass for winds than for jets (will also reduce it for MS jets, but that should be fine)
        else {return All.Sink_outflow_particlemass * P[i].Sink_Formation_Mass;}
#else // we specify the absolute value
        if((P[i].ProtoStellarStage == 5) && (P[i].wind_mode == 1)) {return (All.Cell_Spawn_Mass_ratio_MS > 0) ? All.Cell_Spawn_Mass_ratio_MS : All.Sink_outflow_particlemass;} // the winds hold the discrete-spawn channel: use their specified absolute mass resolution, falling back to the outflow particle mass if it is not set. If the jets hold the channel instead, even at main sequence, fall through below to the jet mass
        else if(P[i].ProtoStellarStage == 6) {return P[i].Sink_Formation_Mass;} // If supernova, use the nominal "average" mass resolution
#endif
    }
#endif // single-star if above 

#if defined(SINK_SCALE_SPAWNINGMASS_WITH_INITIALMASS)
    return All.Sink_outflow_particlemass * P[i].Sink_Formation_Mass;
#else
    return All.Sink_outflow_particlemass;
#endif

#endif // SINK_WIND_SPAWN clause
    return 0; // no well-defined answer, this shouldn't be called in this instance
}


#endif // top-level flag
