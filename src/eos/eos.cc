/* Standard/Kokkos headers before global_data_all_struct.h (its macros may
 * conflict with stdlib names). */
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <Kokkos_Core.hpp>

/* GPU All mirror: per-TU managed pointer to shared UVM allocation.
 * Must precede allvars.h so #define All suppresses the extern declaration. */
#include "../declarations/gpu_all_mirror.h"

#include "../declarations/allvars.h"
#include "../declarations/multifluid_helpers.h"
#include "../core/proto.h"
#include "../system/gpu_particles_arena.h"
#include "../sidm/dm_fluid_functions.h"   /* EOS-only; cooling chain lives in dm_cooling_functions.h, owned by cooling.cc */
#include "../mesh/kernel.h"

#include "../declarations/gpu_numeric_macros.h"
#include "composition_registry.h"

/*! Routines for gas equation-of-state terms (collects things like calculation of gas pressure)
 * This file was written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

/*! 'return_user_desired_target_density' and 'return_user_desired_target_pressure',
 used together with 'HYDRO_GENERATE_TARGET_MESH', are the USER EDIT POINT for the
 target profile the mesh and mass are driven towards. Their bodies are now in
 eos/eos_functions.h so set_eos_pressure_impl can call them from the device pass;
 edit them there. The host symbols are still emitted from this file, by the
 #undef KOKKOS_INLINE_FUNCTION block below. */

/* ---- BEGIN device-compilable EOS functions (for GPU cooling loop) ---- */
#ifdef KOKKOS_ENABLE_OPENMPTARGET
#pragma omp begin declare target
#endif

/*!
    Updates the thermodynamic quantities determined by the current internal
    energy, density, and chemistry: pressure, and potentially adiabatic index
    and temperature if those are getting cached.

    this subroutine needs to set the value of the 'press' variable (pressure), which you can see from the
    templates below can follow an arbitrary equation-of-state. for more general equations-of-state you want to specifically set the soundspeed
    variable as well. */
/* set_eos_pressure: the host symbol is defined further down in this file; its body is
   set_eos_pressure_impl in eos/eos_functions.h. See the note beside the definition for why
   the two are separate and must stay that way. */


/* Get_Gas_Ionized_Fraction: definition now in eos_functions.h */


/* returns the dust-to-metals ratio normalized to the canonical solar value of 1/2: i.e. for 'standard' conditions, should = 1, but if e.g. all dust is sublimated, = 0;
    explicit dust formation-destruction modules should plug in here, to communicate to relevant opacity and other routines in heating/cooling/molecular chemistry cross-code
 T_dust_manual_override here designates whether we want to pass a specific dust temp or allow the code to call one itself here, to avoid creating circular dependencies and to
    allow for self-consistent coupling to various other dust dynamics/formation/chemistry modules. if you just want 'default' behavior and aren't worried about this, call with this parameter set to 0
 */
/* Pre-include cosmic_ray_functions.h with inline semantics so #pragma once
   prevents re-inclusion in the non-inline block below (avoids duplicate symbols
   with cosmic_ray_utilities.o which also provides non-inline versions). */
#if defined(COSMIC_RAY_FLUID) || defined(MHD_NON_IDEAL)
#include "cosmic_ray_fluid/cosmic_ray_functions.h"
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & (4|8))
#include "../solids/dust_battery_functions.h"
#endif
#ifdef MHD_NON_IDEAL
#include "../solids/grain_charge_functions.h"
/* rt_functions.h normally includes eos_functions.h. Defer that include so
   this TU still owns the out-of-line EOS symbols below. */
#define EOS_FUNCTIONS_HOST_OWNER_TU
#include "../radiation/rt_functions.h"
#undef EOS_FUNCTIONS_HOST_OWNER_TU
#endif
/* Function bodies now in _functions.h headers (single source of truth).
   Define KOKKOS_INLINE_FUNCTION as empty so functions are non-inline here,
   providing externally-visible symbols for other TUs that link via proto.h.
   Every branch of set_eos_pressure_impl is device-callable now, so there is
   nothing for this TU to enable that others must not see. */
#undef KOKKOS_INLINE_FUNCTION
#ifdef GIZMO_GPU_COMPILER
/* HD (not host-only): these eos_functions.h symbols are also called from device
 * kernels, and clang rejects an HD proto.h decl re-declared host-only here (nvcc
 * merged silently). Same pattern cooling.cc uses.
 * Non-GPU builds keep the plain host strong symbol. */
#define KOKKOS_INLINE_FUNCTION __host__ __device__
#else
#define KOKKOS_INLINE_FUNCTION
#endif
#include "eos_functions.h"

#ifdef KOKKOS_ENABLE_OPENMPTARGET
#pragma omp end declare target
#endif

/* set_eos_pressure — the host symbol. Its body is set_eos_pressure_impl in
   eos/eos_functions.h, and the two are deliberately separate.

   DO NOT COLLAPSE THEM INTO ONE. The body reads All in fifteen places, and in a GPU
   translation unit All resolves to that unit's own managed mirror. Keeping one
   non-inline host symbol here means every host caller shares a single mirror, while
   the translation units that genuinely need the body on the device instantiate the
   inline form themselves. Merging the two would inline it against a different mirror
   in each unit, which links cleanly and returns wrong temperatures only on CUDA -- a
   build with no device pass cannot see it.

   For the same reason, do NOT include cooling_functions.h in this file: that creates
   non-inline host symbols for ThermalProperties/convert_u_to_temp/
   find_abundances_and_rates which override cooling.cc's at link time, with the same
   silent CUDA-only result. Both were bisected empirically. */
void set_eos_pressure(int i, struct particle_data *pp, struct gas_cell_data *cell)
{
    struct EosTableView eos_tables = eos_tables_view();
    set_eos_pressure_impl(i, pp, cell, &eos_tables);
}

/* refresh_eos_and_project -- the host entry for every ACCEPTED state change (kick, density pass and its final operations, cooling, star
   formation, merge/split, grain promotion): the equation of state, then the projection of the deviatoric stress copies that state
   stands for onto the material's strength at the refreshed state (solids/elastic_physics_functions.h), so the stress the forces read is
   consistent with the pressure they read. Trial evaluations (root finding, tables) use the equation of state alone. The device paths
   (drift, cooling) do the same two calls in their own kernels. */
void refresh_eos_and_project(int i, int state_copies)
{
    set_eos_pressure(i, P, CellP);
#ifdef ELASTIC_STATE_DEPENDENT_STRENGTH
    elastic_project_after_eos(i, state_copies);
#else
    (void)state_copies;
#endif
}


/* subroutine to calculate and assign the Spitzer-Braginskii conduction and viscosity coefficients, with appropriate limiters for high-beta plasmas, saturated behaviors, and optional practical numerical limiters when in extreme regimes */
void calculate_and_assign_conduction_and_viscosity_coefficients(int i, struct particle_data *pp, struct gas_cell_data *cell)
{
#if defined(CONDUCTION) || defined(VISCOSITY)
    double ion_frac = 1.0, cs = 0.0, cs_therm = 0.0;
#if (defined(CONDUCTION_SPITZER) || defined(VISCOSITY_BRAGINSKII))
#if defined(COOLING) /* get the ionized fraction. NOTE we CANNOT call 'ThermalProperties' or functions like 'Get_Ionized_Fraction' here in gradients.c, as we have not done self-shielding steps yet and most modules will yield unphysical answers! */
    ion_frac = cell[i].Ne / (1. + 2. * yhelium(i, pp));
#endif
    cs = cell[i].effective_soundspeed();
    cs_therm = cell[i].thermal_soundspeed();
#endif
    const Vec3<double> vel_pred = cell[i].VelPred;
    Vec3<double> bfield_val{};
#ifdef MAGNETIC
    bfield_val = cell[i].Bfield();
#endif
    Vec3<MyDouble> grad_u_val{};
#ifdef DOGRAD_INTERNAL_ENERGY
    grad_u_val = cell[i].Gradients.InternalEnergy;
#endif
    double kappa_c = 0.0, eta_v = 0.0, zeta_v = 0.0;
    compute_conduction_and_viscosity_coeffs_impl(
        cell[i].Density, cell[i].InternalEnergyPred, ion_frac, cs, cs_therm,
        pp[i].Get_Particle_Size(), vel_pred, bfield_val, grad_u_val, cell[i].Gradients.Velocity,
        &kappa_c, &eta_v, &zeta_v);
#ifdef CONDUCTION
    cell[i].Kappa_Conduction = kappa_c;
#endif
#ifdef VISCOSITY
    cell[i].Eta_ShearViscosity = eta_v;
    cell[i].Zeta_BulkViscosity = zeta_v;
#endif
#else
    (void)i; (void)pp; (void)cell;
#endif
}


#ifdef TURB_DIFFUSION
void calculate_and_assign_turbulent_diffusion_coefficients(int i, struct particle_data *pp, struct gas_cell_data *cell)
{
#ifndef TURB_DIFF_DYNAMIC
    double td_diff = 0.0;
#ifdef CONDUCTION
    double kappa_c = cell[i].Kappa_Conduction;
    double *kappa_ptr = &kappa_c;
#else
    double *kappa_ptr = NULL;
#endif
#ifdef VISCOSITY
    double eta_v = cell[i].Eta_ShearViscosity;
    double zeta_v = cell[i].Zeta_BulkViscosity;
    double *eta_ptr = &eta_v;
    double *zeta_ptr = &zeta_v;
#else
    double *eta_ptr = NULL;
    double *zeta_ptr = NULL;
#endif
    const Vec3<double> vel_pred = cell[i].VelPred;
    compute_turb_diff_coeffs_impl(cell[i].Density, pp[i].Get_Particle_Size(), vel_pred,
                                  cell[i].Gradients.Velocity, &td_diff, kappa_ptr, eta_ptr, zeta_ptr);
    cell[i].TD_DiffCoeff = td_diff;
#ifdef TURB_DIFF_ENERGY
    cell[i].Kappa_Conduction = kappa_c;
#endif
#ifdef TURB_DIFF_VELOCITY
    cell[i].Eta_ShearViscosity = eta_v;
    cell[i].Zeta_BulkViscosity = zeta_v;
#endif
#else
    /* estimate local turbulent diffusion coefficient from velocity gradients using Smagorinsky mixing model:
     we do this after slope-limiting to prevent the estimated velocity gradients from being unphysically large */
    double h_turb = pp[i].Get_Particle_Size() * All.cf_atime; // physical
    if(h_turb > 0)
    {
        // overall normalization //
        double C_Smagorinsky_Lilly = 0.15; // this is the standard Smagorinsky-Lilly constant, calculated from Kolmogorov theory: should be 0.1-0.2 //
        double turb_prefactor = 0.25 * All.TurbDiffusion_Coefficient * C_Smagorinsky_Lilly*C_Smagorinsky_Lilly * sqrt(2.0);
        // then scale with inter-particle spacing //
        turb_prefactor *= h_turb*h_turb;
        // calculate frobenius norm of symmetric shear velocity gradient tensor //
        double shear_factor = sqrt((1./2.)*((cell[i].Gradients.Velocity[1][0]+cell[i].Gradients.Velocity[0][1]) *
                                            (cell[i].Gradients.Velocity[1][0]+cell[i].Gradients.Velocity[0][1]) +
                                            (cell[i].Gradients.Velocity[2][0]+cell[i].Gradients.Velocity[0][2]) *
                                            (cell[i].Gradients.Velocity[2][0]+cell[i].Gradients.Velocity[0][2]) +
                                            (cell[i].Gradients.Velocity[2][1]+cell[i].Gradients.Velocity[1][2]) *
                                            (cell[i].Gradients.Velocity[2][1]+cell[i].Gradients.Velocity[1][2])) +
                                   (2./3.)*((cell[i].Gradients.Velocity[0][0]*cell[i].Gradients.Velocity[0][0] +
                                             cell[i].Gradients.Velocity[1][1]*cell[i].Gradients.Velocity[1][1] +
                                             cell[i].Gradients.Velocity[2][2]*cell[i].Gradients.Velocity[2][2]) -
                                            (cell[i].Gradients.Velocity[1][1]*cell[i].Gradients.Velocity[2][2] +
                                             cell[i].Gradients.Velocity[0][0]*cell[i].Gradients.Velocity[1][1] +
                                             cell[i].Gradients.Velocity[0][0]*cell[i].Gradients.Velocity[2][2])));
        // slope-limit and convert to physical units //
        double shearfac_max = 0.5 * sqrt(cell[i].VelPred[0]*cell[i].VelPred[0]+cell[i].VelPred[1]*cell[i].VelPred[1]+cell[i].VelPred[2]*cell[i].VelPred[2]) / h_turb;
        shear_factor = DMIN(shear_factor , shearfac_max * All.cf_atime) * All.cf_a2inv; // physical
        int u, v; double trace = 0;
        shearfac_max = 0.5 * sqrt(cell[i].Velocity_bar[0] * cell[i].Velocity_bar[0] + cell[i].Velocity_bar[1] * cell[i].Velocity_bar[1]+cell[i].Velocity_bar[2] * cell[i].Velocity_bar[2]) * All.cf_atime / h_turb;
        for (u = 0; u < 3; u++) {
            for (v = 0; v < 3; v++) {
                if (cell[i].VelShear_bar[u][v] < 0) {cell[i].VelShear_bar[u][v] = DMAX(cell[i].VelShear_bar[u][v], -shearfac_max);}
                else {cell[i].VelShear_bar[u][v] = DMIN(cell[i].VelShear_bar[u][v], shearfac_max);}
                if (u == v) {trace += cell[i].VelShear_bar[u][u];}}}
        /* If it was already trace-free, don't zero out the diagonal components */
        if (trace != 0 && NUMDIMS > 1) {for (u = 0; u < NUMDIMS; u++) {cell[i].VelShear_bar[u][u] -= 1.0 / NUMDIMS * trace;}}
        for (u = 0; u < 3; u++) { /* Don't want to recalculate these a bunch later on, so save them */
            cell[i].Velocity_hat[u] *= All.TurbDynamicDiffSmoothing;
            for (v = 0; v < 3; v++) {cell[i].MagShear_bar += cell[i].VelShear_bar[u][v] * cell[i].VelShear_bar[u][v];}}
        cell[i].MagShear = sqrt(2.0) * shear_factor / All.cf_a2inv; // Don't want this physical
        cell[i].MagShear_bar = DMIN(sqrt(2.0 * cell[i].MagShear_bar), shearfac_max); turb_prefactor /= 0.25;
        // ok, combine to get the diffusion coefficient //
        cell[i].TD_DiffCoeff = turb_prefactor * shear_factor; // physical
    } else {
        cell[i].TD_DiffCoeff = 0;
    }
#ifdef TURB_DIFF_ENERGY
#if !defined(CONDUCTION_SPITZER)
    cell[i].Kappa_Conduction = 0;
#endif
    cell[i].Kappa_Conduction += All.ConductionCoeff * cell[i].TD_DiffCoeff * cell[i].Density * All.cf_a3inv; // physical
#endif
#ifdef TURB_DIFF_VELOCITY
#if !defined(VISCOSITY_BRAGINSKII)
    cell[i].Eta_ShearViscosity = 0; cell[i].Zeta_BulkViscosity = 0;
#endif
    cell[i].Eta_ShearViscosity += All.ShearViscosityCoeff * cell[i].TD_DiffCoeff * cell[i].Density * All.cf_a3inv; // physical
    cell[i].Zeta_BulkViscosity += All.BulkViscosityCoeff * cell[i].TD_DiffCoeff * cell[i].Density * All.cf_a3inv; // physical
#endif
#endif /* !TURB_DIFF_DYNAMIC */
}
#endif

#if defined(EOS_TILLOTSON) || defined(EOS_ANEOS)
/* eos_limits.txt: how often the solid / tabulated equations of state limited a state, per material. Each rank adds to two blocks
   -- one in host memory (host loops), one in device memory (device kernels; the same memory as the host's in a build without a
   device) -- so no counter memory moves between host and device except here, at an emit. */
struct eos_limit_counts *EosLimitsHost = NULL, *EosLimitsDevice = NULL;
static struct eos_limit_counts *EosLimitsSinceStart = NULL; /* rank 0: the reduced counts since this run started (or resumed) */
static FILE *FdEosLimits = NULL;

void eos_limits_init(void)
{
    const size_t n = sizeof(struct eos_limit_counts);
    EosLimitsHost = (struct eos_limit_counts *) calloc(1, n);
    EosLimitsSinceStart = (struct eos_limit_counts *) calloc(1, n);
    EosLimitsDevice = (struct eos_limit_counts *) gizmo_gpu_alloc_device(n, "eos_limit_counts");
    if(!EosLimitsHost || !EosLimitsSinceStart || !EosLimitsDevice) {printf("could not allocate the %zu-byte eos_limits.txt counters\n", n); endrun(1); return;}
    gizmo_gpu_copy_to_device(EosLimitsDevice, EosLimitsHost, n); /* zeroed */
}

void eos_limits_record_host(int composition_type, int counter, int energy_index, double energy)
{
    if(!EosLimitsHost) {return;}
    struct eos_limit_slot *slot = &EosLimitsHost->slot[eos_limit_slot_of(composition_type)];
    eos_limit_atomic_count(&slot->count[counter], 1);
    if(energy_index >= 0) {eos_limit_atomic_energy(&slot->energy[energy_index], energy);}
}

void eos_limits_count_cell_updates(void)
{
    if(!EosLimitsHost) {return;}
    const int n_active = (int)ActiveParticleList.size();
    unsigned long long n_by_slot[EOS_LIMIT_SLOTS] = {0};
    if(gizmo_particle_storage_is_device_resident() && gizmo_gpu_is_host_backend() == 0 && n_active >= 4096) {
        int *d_act = (int *)gizmo_gpu_alloc_device((size_t)n_active * sizeof(int), "eos_limit_active");
        unsigned long long *d_counts = (unsigned long long *)gizmo_gpu_alloc_device((size_t)EOS_LIMIT_SLOTS * sizeof(unsigned long long), "eos_limit_counts");
        if(d_act && d_counts) {
            try {
                Kokkos::DefaultExecutionSpace exec;
                using DInt = Kokkos::View<int *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
                using DCount = Kokkos::View<unsigned long long *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
                using HInt = Kokkos::View<const int *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
                DInt act(d_act, (size_t)n_active); DCount counts(d_counts, (size_t)EOS_LIMIT_SLOTS);
                Kokkos::deep_copy(exec, act, HInt(ActiveParticleList.data(), (size_t)n_active));
                Kokkos::deep_copy(exec, counts, 0ULL);
                struct particle_data *kp = P; struct gas_cell_data *kc = CellP;
                const int ntot = NumPart; const int ngas = All.MaxPartGas;
                const int n_teams = DMIN((n_active + 255) / 256, 256);
                Kokkos::TeamPolicy<> policy(exec, n_teams, Kokkos::AUTO);
                policy.set_scratch_size(0, Kokkos::PerTeam((size_t)EOS_LIMIT_SLOTS * sizeof(unsigned long long)));
                Kokkos::parallel_for("eos_limit_cell_updates", policy, KOKKOS_LAMBDA(const Kokkos::TeamPolicy<>::member_type &team) {
                    Kokkos::View<unsigned long long *, Kokkos::DefaultExecutionSpace::scratch_memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>> local(team.team_scratch(0), EOS_LIMIT_SLOTS);
                    Kokkos::parallel_for(Kokkos::TeamThreadRange(team, EOS_LIMIT_SLOTS), [&](const int s) { local(s) = 0; });
                    team.team_barrier();
                    const int league_rank = team.league_rank();
                    const int league_size = team.league_size();
                    const int k_beg = (int)(((long long)n_active * league_rank) / league_size);
                    const int k_end = (int)(((long long)n_active * (league_rank + 1)) / league_size);
                    Kokkos::parallel_for(Kokkos::TeamThreadRange(team, k_beg, k_end), [&](const int k) {
                        const int i = act(k);
                        if(i >= 0 && i < ntot && i < ngas && kp[i].Type == 0 && kp[i].Mass > 0) {
                            Kokkos::atomic_inc(&local(eos_limit_slot_of(kc[i].CompositionType)));
                        }
                    });
                    team.team_barrier();
                    Kokkos::parallel_for(Kokkos::TeamThreadRange(team, EOS_LIMIT_SLOTS), [&](const int s) {
                        if(local(s) > 0) { Kokkos::atomic_add(&counts(s), local(s)); }
                    });
                });
                exec.fence("eos_limit_cell_updates_fence");
                Kokkos::View<unsigned long long *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> host_counts(n_by_slot, EOS_LIMIT_SLOTS);
                Kokkos::deep_copy(host_counts, counts);
                gizmo_gpu_free_device(d_act); gizmo_gpu_free_device(d_counts);
                for(int s = 0; s < EOS_LIMIT_SLOTS; s++) {EosLimitsHost->slot[s].count[EOS_LIMIT_CELL_UPDATES] += n_by_slot[s];}
                return;
            } catch(...) {}
        }
        if(d_act) {gizmo_gpu_free_device(d_act);} if(d_counts) {gizmo_gpu_free_device(d_counts);}
    }
#pragma omp parallel if(n_active >= 2048)
    {
        unsigned long long local_slot[EOS_LIMIT_SLOTS] = {0};
#pragma omp for
        for(int k = 0; k < n_active; k++) {int i = ActiveParticleList[k]; if(P[i].Type == 0 && P[i].Mass > 0) {local_slot[eos_limit_slot_of(CellP[i].CompositionType)]++;}}
#pragma omp critical(eos_limits_cell_updates)
        for(int s = 0; s < EOS_LIMIT_SLOTS; s++) {n_by_slot[s] += local_slot[s];}
    }
    for(int s = 0; s < EOS_LIMIT_SLOTS; s++) {EosLimitsHost->slot[s].count[EOS_LIMIT_CELL_UPDATES] += n_by_slot[s];}
}

static const char *eos_limit_count_names[EOS_LIMIT_N_COUNTS] = {"active cell-updates (the denominator)", "density below the table",
    "density above the table", "energy below the lowest valid temperature's (state taken there)", "energy above the hottest row's (state taken there)",
    "plateau: u(T) flat to the solve tolerance, T undetermined", "inversion did not converge, recovered by the full-column search (one root)",
    "kick: energy update halved", "kick: energy raised to the table floor",
    "kick: energy raised to MinEgySpec", "drift: predicted energy halved", "drift: predicted energy raised to the table floor", "drift: predicted energy raised to MinEgySpec",
    "kick or drift: energy floor held by drawing on radiation"};
static const char *eos_limit_energy_names[EOS_LIMIT_N_ENERGIES] = {"energy added by the kick halving", "energy added by the kick table floor", "energy added by the kick MinEgySpec floor"};

static void eos_limits_open_file(void)
{
    char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];
    snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s%s", All.OutputDir, "eos_limits.txt");
    if(!(FdEosLimits = fopen(buf, (RestartFlag == 0) ? "w" : "a"))) {printf("error in opening file '%s'\n", buf); endrun(1); return;}
    fseek(FdEosLimits, 0, SEEK_END);
    if(ftell(FdEosLimits) > 0) {return;} /* resuming a file that already has its header */
    int c = 1;
    fprintf(FdEosLimits, "### Equation-of-state limits per material (User Guide: eos_limits.txt). One line per material with any count, at every energy-statistics\n");
    fprintf(FdEosLimits, "### output and at every restart write (also those of a wall-time or stop-file stop). 'Interval' = since the previous line set; 'since start' = since this run started or resumed (sum the\n");
    fprintf(FdEosLimits, "### intervals over restarts for the whole run). Rates are events per active cell-update; the equation of state is evaluated a different\n");
    fprintf(FdEosLimits, "### number of times per update on different paths and configurations, so they are not rates per evaluation. Kick counts are of active cells, both half-kicks; drift counts are of every drifted cell.\n");
    fprintf(FdEosLimits, "###   (%d) simulation time  (%d) system step  (%d) 0 = startup (before the first step), 1 = run  (%d) CompositionType  (%d) equation of state (0 gas, 1 Tillotson, 2 table)\n", c, c+1, c+2, c+3, c+4); c += 5;
    for(int k = 0; k < EOS_LIMIT_N_COUNTS; k++) {fprintf(FdEosLimits, "###   (%d) interval: %s\n", c++, eos_limit_count_names[k]);}
    for(int k = 0; k < EOS_LIMIT_N_ENERGIES; k++) {fprintf(FdEosLimits, "###   (%d) interval: %s [code units]\n", c++, eos_limit_energy_names[k]);}
    fprintf(FdEosLimits, "###   (%d) interval: widest plateau met, T_hot / T_cold - 1\n", c++);
    fprintf(FdEosLimits, "###   (%d) interval: largest plateau pressure spread, |P_hot - P_cold| / max\n", c++);
    for(int k = 0; k < EOS_LIMIT_N_COUNTS; k++) {fprintf(FdEosLimits, "###   (%d) since start: %s\n", c++, eos_limit_count_names[k]);}
    for(int k = 0; k < EOS_LIMIT_N_ENERGIES; k++) {fprintf(FdEosLimits, "###   (%d) since start: %s [code units]\n", c++, eos_limit_energy_names[k]);}
}

void eos_limits_emit(int startup)
{
    if(!EosLimitsHost) {return;}
    const size_t n = sizeof(struct eos_limit_counts);
    struct eos_limit_counts interval;
    gizmo_gpu_copy_to_host(&interval, EosLimitsDevice, n);
    unsigned long long counts[EOS_LIMIT_SLOTS * EOS_LIMIT_N_COUNTS], counts_all[EOS_LIMIT_SLOTS * EOS_LIMIT_N_COUNTS];
    double energies[EOS_LIMIT_SLOTS * EOS_LIMIT_N_ENERGIES], energies_all[EOS_LIMIT_SLOTS * EOS_LIMIT_N_ENERGIES];
    double maxima[EOS_LIMIT_SLOTS * EOS_LIMIT_N_MAXIMA], maxima_all[EOS_LIMIT_SLOTS * EOS_LIMIT_N_MAXIMA];
    for(int s = 0; s < EOS_LIMIT_SLOTS; s++)
    {
        const struct eos_limit_slot *d = &interval.slot[s], *h = &EosLimitsHost->slot[s];
        for(int k = 0; k < EOS_LIMIT_N_COUNTS; k++) {counts[s * EOS_LIMIT_N_COUNTS + k] = d->count[k] + h->count[k];}
        for(int k = 0; k < EOS_LIMIT_N_ENERGIES; k++) {energies[s * EOS_LIMIT_N_ENERGIES + k] = d->energy[k] + h->energy[k];}
        for(int k = 0; k < EOS_LIMIT_N_MAXIMA; k++) {maxima[s * EOS_LIMIT_N_MAXIMA + k] = DMAX(d->maximum[k], h->maximum[k]);}
    }
    memset(EosLimitsHost, 0, n); memset(&interval, 0, n);
    gizmo_gpu_copy_to_device(EosLimitsDevice, &interval, n); /* the next interval starts at zero */
    MPI_Reduce(counts, counts_all, EOS_LIMIT_SLOTS * EOS_LIMIT_N_COUNTS, MPI_UNSIGNED_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(energies, energies_all, EOS_LIMIT_SLOTS * EOS_LIMIT_N_ENERGIES, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(maxima, maxima_all, EOS_LIMIT_SLOTS * EOS_LIMIT_N_MAXIMA, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    if(ThisTask != 0) {return;}
    if(!FdEosLimits) {eos_limits_open_file(); if(!FdEosLimits) {return;}}
    for(int s = 0; s < EOS_LIMIT_SLOTS; s++)
    {
        struct eos_limit_slot *since = &EosLimitsSinceStart->slot[s];
        int any = 0;
        for(int k = 0; k < EOS_LIMIT_N_COUNTS; k++) {since->count[k] += counts_all[s * EOS_LIMIT_N_COUNTS + k]; if(since->count[k]) {any = 1;}}
        for(int k = 0; k < EOS_LIMIT_N_ENERGIES; k++) {since->energy[k] += energies_all[s * EOS_LIMIT_N_ENERGIES + k];}
        if(!any) {continue;}
        fprintf(FdEosLimits, "%.16g %lld %d %d %d", All.Time, (long long) All.NumCurrentTiStep, startup ? 0 : 1, s, (int) eos_branch_of(s));
        for(int k = 0; k < EOS_LIMIT_N_COUNTS; k++) {fprintf(FdEosLimits, " %llu", counts_all[s * EOS_LIMIT_N_COUNTS + k]);}
        for(int k = 0; k < EOS_LIMIT_N_ENERGIES; k++) {fprintf(FdEosLimits, " %.8g", energies_all[s * EOS_LIMIT_N_ENERGIES + k]);}
        fprintf(FdEosLimits, " %.6g %.6g", pow(10.0, maxima_all[s * EOS_LIMIT_N_MAXIMA + EOS_LIMIT_MAX_PLATEAU_LOGT_WIDTH]) - 1.0,
                maxima_all[s * EOS_LIMIT_N_MAXIMA + EOS_LIMIT_MAX_PLATEAU_PRESSURE_SPREAD]);
        for(int k = 0; k < EOS_LIMIT_N_COUNTS; k++) {fprintf(FdEosLimits, " %llu", since->count[k]);}
        for(int k = 0; k < EOS_LIMIT_N_ENERGIES; k++) {fprintf(FdEosLimits, " %.8g", since->energy[k]);}
        fprintf(FdEosLimits, "\n");
    }
    fflush(FdEosLimits);
}
#endif


/* Per-TU init function: sets this TU's All_ptr to the shared UVM allocation */
