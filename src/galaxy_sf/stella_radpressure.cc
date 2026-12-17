/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* Radiation pressure on dust of single stars (GALSF_RESOLVEDISM_RADPRESSURE): each star of at least 2 Msun on its main sequence absorbs
   its table light in its own kernel column and hands the momentum L_abs dt / c (1 + tau_IR) to the gas in its kernel (stella_radpressure_
   loop.h). L_abs = Sum_b (1 - exp(-sigma_b DGR N_H)) L_b over the FUV (6-13.6 eV), NUV (3.4-6 eV) and optical (0.4-3.4 eV) bands, at most
   L_bol; tau_IR = kappa_IR Sigma: the infrared re-emission of the absorbed light, trapped in the column. N_H and Sigma: the density around
   the star times its kernel radius. */
#include <mpi.h>
#include <cstdio>
#include <cstring>
#include <cmath>
#include <vector>
#include <Kokkos_Core.hpp>
#include "../declarations/gpu_all_mirror.h"  /* before allvars.h, as in every runner TU */
#include "../declarations/allvars.h"
#include "../declarations/constants.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"                  /* before the loop header */
#include "../mesh/ghost_writeback.h"
#include "../mesh/ghost_writeback_ops.h"
#include "../mesh/ghost_symlist_lifecycle.h"   /* gizmo_ghost_safety_factor */
#include "../system/gpu_particles_arena.h"
#include "../gravity/cosmology_functions.h"
#include "../gravity/forcetree.h"
#include "single_star_record.h"
#include "stellar_evolution_tables.h"
#include "stella_radpressure_loop.h"

#ifdef GALSF_RESOLVEDISM_RADPRESSURE

#define STELLA_RADP_MSTAR_MIN 2.0          /* [Msun] lighter stars do not push */
#define STELLA_RADP_SIGMA_FUV 2.0e-21      /* dust cross-sections per H at DGR 1 [cm^2], as the tree attenuation */
#define STELLA_RADP_SIGMA_NUV 1.3e-21
#define STELLA_RADP_SIGMA_OPT 0.5e-21
#define STELLA_RADP_KAPPA_IR 5.0           /* [cm^2/g] at DGR 1, no dust-temperature dependence */
#define STELLA_RADP_DGR_MAX 10.0

/* star i shines this step: a record, at least the minimum mass, past its pre-main sequence and alive; fills the table cell at its age */
static int stella_radp_shines(int i, StellarTablesView *T, StblCell *c)
{
    if(P[i].Type != 4 || P[i].StarIdx <= 0 || !(P[i].Mass > 0)) {return 0;}
    const int s = P[i].StarIdx - 1; const double M = SingleStars.M_drawn[s];
    if(!(M >= STELLA_RADP_MSTAR_MIN)) {return 0;}
    *T = stellar_tables_host_view();
    stbl_idx_ZM(*T, log10(M), log10(DMAX(SingleStars.Z_birth[s], 1.e-10)), &c->iz, &c->fz, &c->im, &c->fm);
    const double t_ms = evaluate_time_since_t_initial_in_Gyr_core(P[i].StellarAge) * 1.e9 - stbl_interp2d_at(T->t_PMS, *c); /* [yr] since the main sequence */
    if(!(t_ms > 0) || t_ms >= stbl_interp2d_at(T->lifetime_yr, *c)) {return 0;}
    stbl_idx_bsearch(T->log_age, STBL_NAGE, log10(DMAX(t_ms, 100.)), &c->ia, &c->fa);
    return 1;
}
int stella_radp_star_shines(int i) {StellarTablesView T; StblCell c; return stella_radp_shines(i, &T, &c);}

/* the star's momentum this step [code]; 0 if it does not push */
static double stella_radp_budget(int i)
{
    StellarTablesView T; StblCell c;
    if(!stella_radp_shines(i, &T, &c) || !(P[i].KernelRadius > 0) || !(P[i].NumNgb > 0) || !(P[i].DensityAroundParticle > 0)) {return 0;}
    const double dt = get_particle_feedback_timestep_in_physical(i, P);
    if(!(dt > 0)) {return 0;}
    double DGR = 1;
#ifdef METALS
    DGR = P[i].Metallicity[0] / All.SolarAbundances[0]; /* the star's metallicity */
#endif
    DGR = DMIN(DMAX(DGR, 0.), STELLA_RADP_DGR_MAX);
    const double rho = P[i].DensityAroundParticle * All.cf_a3inv, h = P[i].KernelRadius * All.cf_atime; /* physical */
    const double NH = rho * UNIT_DENSITY_IN_NHCGS * h * UNIT_LENGTH_IN_CGS, Sigma = rho * UNIT_DENSITY_IN_CGS * h * UNIT_LENGTH_IN_CGS;
    const double L_FUV = stbl_unlog(stbl_interp3d_at(T.log_L_FUV_total, c)); /* table: 6-13.6 eV */
    const double L_NUV = DMAX(0., stbl_unlog(stbl_interp3d_at(T.log_L_NUV, c)) - (L_FUV - stbl_unlog(stbl_interp3d_at(T.log_L_FUV_M1, c)))); /* 3.4-6 eV */
    const double L_OPT = stbl_unlog(stbl_interp3d_at(T.log_L_OPT_NIR, c)), L_bol = stbl_unlog(stbl_interp3d_at(T.log_L_bol, c));
    double L_abs = (1 - exp(-STELLA_RADP_SIGMA_FUV * DGR * NH)) * L_FUV + (1 - exp(-STELLA_RADP_SIGMA_NUV * DGR * NH)) * L_NUV
                 + (1 - exp(-STELLA_RADP_SIGMA_OPT * DGR * NH)) * L_OPT; /* [erg/s] */
    L_abs = DMIN(L_abs, L_bol);
    if(!(L_abs > 0)) {return 0;}
    const double tau_IR = STELLA_RADP_KAPPA_IR * DGR * Sigma;
    return L_abs * dt * UNIT_TIME_IN_CGS / C_LIGHT_CGS * (1 + tau_IR) / (UNIT_MASS_IN_CGS * All.UnitVelocity_in_cm_per_s);
}

bool StellaRadpSpec::is_active(int i) {return P[i].Type == 4 && P[i].StarIdx > 0;}
double StellaRadpSpec::search_radius(const neighbor_loop_args& args, int slot, int)
{
    Aux *aux = nlr_aux<StellaRadpSpec>(args);
    return (aux && aux->host_locals) ? (double)aux->host_locals[slot].KernelRadius : 0.0;
}

void StellaRadpSpec::populate_device_context(const neighbor_loop_args& args, DeviceContext& ctx)
{
    ctx.wakeup_dirty = wakeup_sidecar_device_view(); ctx.iter_index_snapshot = 0; ctx.per_active_local = nullptr;
    Aux *aux = nlr_aux<StellaRadpSpec>(args);
    const int N = args.num_active;
    if(N <= 0 || aux == nullptr || aux->host_locals == nullptr) {return;}
    StellaRadpLocalIn *loc = (StellaRadpLocalIn *)gizmo_gpu_alloc_shared((size_t)N * sizeof(StellaRadpLocalIn), NULL);
    if(!loc) {
        ctx.populate_failed = 1; char msg[200];
        snprintf(msg, sizeof(msg), "radiation pressure of single stars: could not stage %d stars; no momentum is deposited", N);
        gizmo_request_controlled_stop(7729, msg, __FILE__, __LINE__, __FUNCTION__); return;
    }
    std::memcpy(loc, aux->host_locals, (size_t)N * sizeof(StellaRadpLocalIn));
    ctx.per_active_local = loc;
}
void StellaRadpSpec::cleanup_device_context(const neighbor_loop_args&, DeviceContext& ctx)
{
    if(ctx.per_active_local) {Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(ctx.per_active_local);}
    ctx.per_active_local = nullptr;
}
void StellaRadpSpec::reset_per_iter_device_context(const neighbor_loop_args_iterative& args, DeviceContext& ctx, int iter_index)
{
    ctx.iter_index_snapshot = iter_index;
    Aux *aux = nlr_aux<StellaRadpSpec>(static_cast<const neighbor_loop_args&>(args));
    if(aux != nullptr) {aux->iter_index = iter_index;}
}
/* the star recoils by what its kicks did not cancel (non-zero only when its gas lies on one ray) */
void StellaRadpSpec::apply_active_writeback(const neighbor_loop_args&, int, int i, const AccumData& a)
{
    if(!(P[i].Mass > 0) || (a.dp[0] == 0 && a.dp[1] == 0 && a.dp[2] == 0)) {return;}
    for(int k = 0; k < 3; k++) {P[i].Vel[k] -= a.dp[k] * All.cf_atime / P[i].Mass; P[i].dp[k] -= a.dp[k] * All.cf_atime;} /* dp: the momentum the tree nodes carry, as for the kicked cells */
    gravity_note_motion_bound(&i, 1);
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
    host_walk_shadow_update_particle(i); /* in these builds the host walks' copy holds the velocity */
#endif
}

GHOST_WRITEBACK_BUNDLE_BEGIN(stellaradp)
    GHOST_WRITEBACK_PARTICLE_ADD_VEC3(Vel)
    GHOST_WRITEBACK_PARTICLE_ADD_VEC3(dp)
    GHOST_WRITEBACK_GAS_ADD_VEC3(VelPred)
    GHOST_WRITEBACK_PARTICLE_MAX(wakeup)
GHOST_WRITEBACK_BUNDLE_END(stellaradp)

static int stella_radp_kick_pass(const neighbor_loop_args& args) {StellaRadpSpec::Aux *aux = nlr_aux<StellaRadpSpec>(args); return aux != nullptr && aux->iter_index == 2;}
void StellaRadpSpec::ghost_write_detector_begin(const neighbor_loop_args& args, const NeighborLoopPlan&) {if(stella_radp_kick_pass(args)) {::ghost_write_detector_begin("stellaradp");}}
void StellaRadpSpec::ghost_write_detector_end(const neighbor_loop_args& args, const NeighborLoopPlan&) {if(stella_radp_kick_pass(args)) {::ghost_write_detector_end();}}
void StellaRadpSpec::ghost_writeback_begin(const neighbor_loop_args& args, const NeighborLoopPlan&)
{
    if(!stella_radp_kick_pass(args)) {return;}
    const int ng = ghost_get_num_ghosts(), nl = ghost_get_num_local();
    for(int g = 0; g < ng; g++) {P[nl + g].wakeup = 0;} /* the max op sends only what this loop raises */
    gpu_particles_arena_invalidate();
    ghost_writeback_begin_bundle(stellaradp_ghost_writeback_bundle_ptr());
}
void StellaRadpSpec::ghost_writeback_end(const neighbor_loop_args& args, const NeighborLoopPlan&)
{
    if(stella_radp_kick_pass(args)) {ghost_writeback_end_bundle(stellaradp_ghost_writeback_bundle_ptr());}
}

void stella_radiation_pressure(void)
{
    std::vector<int> src; std::vector<StellaRadpLocalIn> loc;
    for(int i : ActiveParticleList) {
        const double p = stella_radp_budget(i);
        if(!(p > 0)) {continue;}
        StellaRadpLocalIn s{}; s.Pos = P[i].Pos; s.KernelRadius = P[i].KernelRadius; s.p = p; s.TimeBin = P[i].TimeBin;
        src.push_back(i); loc.push_back(s);
    }
    long long n = (long long)src.size(), ntot = 0;
    MPI_Allreduce(&n, &ntot, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    if(ntot == 0) {return;}
    StellaRadpSpec::Aux aux{}; aux.iter_index = -1; aux.host_locals = loc.data();
    NlrSubgroup sg{}; sg.j_type_bitmask = (1u << 0); sg.active_indices = src.data(); sg.num_active_local = (int)n;
    neighbor_loop_args_iterative args{};
    static_cast<neighbor_loop_args&>(args) = nlr_default_args();
    args.P = P; args.CellP = CellP; args.num_total = NumPart; args.active_list = src.data(); args.num_active = (int)n; args.aux = &aux;
    args.num_subgroups = 1; args.subgroups = &sg; args.ghost_safety_factor = gizmo_ghost_safety_factor();
    run_neighbor_loop_iterative<StellaRadpSpec>(args);
    NeedToWakeupParticles_local = 1; /* the kicked cells are woken */
}

#endif /* GALSF_RESOLVEDISM_RADPRESSURE */
