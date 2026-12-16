/* cbe_collisions.cc -- top-level CBE collision-operator driver (GPU + OpenMP).
 *
 * Operator-split, run-level routine analogous to cooling_parent_routine: called
 * once per timestep from calculate_non_standard_physics() (core/run.cc), it loops
 * over active CBE particles and applies the enabled local (intra-cell) collision
 * operator to each cell's velocity basis functions. The per-cell physics lives in
 * the device-callable worker cbe_collision_apply (sidm/cbe_collisions_functions.h).
 *
 * Fully gated: a no-op unless CBE_INTEGRATOR_COLLISIONS is compiled AND the
 * cross-section parameter CBECollisionCrossSection > 0.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <Kokkos_Core.hpp>

/* GPU All mirror: per-TU managed pointer to shared UVM allocation. */
#include "../declarations/gpu_all_mirror.h"

#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../core/timestep_functions.h"
#include "../gravity/ags_functions.h"
#include "../declarations/gpu_numeric_macros.h"
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../system/gpu_particles_arena.h"

#if defined(CBE_INTEGRATOR) && defined(CBE_INTEGRATOR_COLLISIONS)
#include "cbe_collisions_functions.h"
#include "../solids/grain_helper_functions.h"

static int *g_cbe_coll_map_buf = NULL;
static size_t g_cbe_coll_map_cap = 0;

void cbe_collisions_gpu_buffers_release(void)
{
    if(g_cbe_coll_map_buf) {
        Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_cbe_coll_map_buf);
        g_cbe_coll_map_buf = NULL;
        g_cbe_coll_map_cap = 0;
    }
}

KOKKOS_FUNCTION
static void cbe_collision_cell(int i, struct particle_data *pp, struct gas_cell_data *cellp)
{
    if(!(pp[i].Mass > 0)) return;

    const double dt_phys = get_particle_timestep_in_physical(i, pp);
    if(!(dt_phys > 0)) return;
#ifdef CBE_INTEGRATOR_OWN_MESH
    bool use_own_mesh = CBE_INTEGRATOR_MASSIVE_DOES_TYPE(pp[i].Type);
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
    use_own_mesh = use_own_mesh && pp[i].Type != 0;
#endif
    if(use_own_mesh) {
        const double V_a = get_particle_volume_ags_P(i, pp);
        if(!(V_a > 0)) return;
        double cbe_mass = 0;
        for(int b = 0; b < CBE_INTEGRATOR_NBASIS; b++) cbe_mass += DMAX(pp[i].CBE_basis_moments[b][0], 0.0);
        double collision_mass = pp[i].Mass;
#ifdef CBE_INTEGRATOR_DUST
        const bool dust_carrier = IS_DUST_GRAIN(pp[i].Type);
        const double sigma_over_mu = dust_carrier
            ? grain_cross_section_per_unit_mass(pp[i].Grain_Size, All.CBEGrainCrossSectionRenorm)
            : All.CBECollisionCrossSection;
        const double restitution = dust_carrier ? All.CBEGrainRestitution : 1.0;
        if(dust_carrier) collision_mass = cbe_mass;
#else
        const double sigma_over_mu = All.CBECollisionCrossSection;
        const double restitution = 1.0;
#endif
        if(!(sigma_over_mu > 0)) return;
        const double rho_phys = (collision_mass / V_a) * All.cf_a3inv;
#if defined(CBE_INTEGRATOR_DUST) && defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7)
        if(dust_carrier) {
            pp[i].Grain_Size = (MyFloat)cbe_grain_evolution_collision_step(pp[i].CBE_basis_moments,
                rho_phys, pp[i].Grain_Size, All.CBEGrainCrossSectionRenorm, All.cf_atime,
                dt_phys, All.Grain_Size_Min, CBE_COLLISION_MODEL, restitution);
        } else
#endif
            cbe_collision_apply(pp[i].CBE_basis_moments, rho_phys, sigma_over_mu,
                                All.cf_atime, dt_phys, CBE_COLLISION_MODEL, restitution);
    }
#endif
#ifdef CBE_INTEGRATOR_ON_GAS_MESH
    if(pp[i].Type == 0 && cellp[i].Density > 0) {
        double m_cbe = 0;
        for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++)
            m_cbe += DMAX(cellp[i].CBE_basis_moments[kb][0], 0.0);
        if(m_cbe > 0) {
            const double V_com = pp[i].Mass / cellp[i].Density;
            const double rho_phys = m_cbe * All.cf_a3inv / V_com;
            const double sigma_over_mu =
#ifdef CBE_INTEGRATOR_DUST
                grain_cross_section_per_unit_mass((pp[i].Grain_Size > 0) ? pp[i].Grain_Size : All.Grain_Size_Min,
                                                  All.CBEGrainCrossSectionRenorm);
#else
                All.CBECollisionCrossSection;
#endif
            if(!(sigma_over_mu > 0)) return;
            const double restitution =
#ifdef CBE_INTEGRATOR_DUST
                All.CBEGrainRestitution;
#else
                1.0;
#endif
#if defined(CBE_INTEGRATOR_DUST) && defined(GRAIN_EVOLUTION) && (GRAIN_EVOLUTION & 7)
            pp[i].Grain_Size = (MyFloat)cbe_grain_evolution_collision_step(cellp[i].CBE_basis_moments,
                rho_phys, pp[i].Grain_Size, All.CBEGrainCrossSectionRenorm, All.cf_atime,
                dt_phys, All.Grain_Size_Min, CBE_COLLISION_MODEL, restitution);
            cellp[i].CBE_GrainNumber = m_cbe / (pp[i].Grain_Size * pp[i].Grain_Size * pp[i].Grain_Size);
#else
            cbe_collision_apply(cellp[i].CBE_basis_moments, rho_phys,
                                sigma_over_mu, All.cf_atime, dt_phys,
                                CBE_COLLISION_MODEL, restitution);
#endif
            for(int kb = 0; kb < CBE_INTEGRATOR_NBASIS; kb++)
                for(int km = 0; km < CBE_INTEGRATOR_NMOMENTS; km++)
                    cellp[i].CBE_basis_moments_pred[kb][km] =
                        cellp[i].CBE_basis_moments[kb][km];
        }
    }
#endif
}

/* Top-level collision driver: dispatches in-place on GPU for large active counts on
 * device-accessible storage, with OpenMP host parallelism otherwise. */
void cbe_collision_parent_routine(void)
{
    const int n_act = (int) ActiveParticleList.size();
    if(n_act <= 0) {return;}
    const int *act_ptr = ActiveParticleList.data();

    if(!gizmo_gpu_default_space_is_host() &&
       gizmo_particle_storage_device_reads_in_place() &&
       gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n_act))
    {
        if((size_t) n_act > g_cbe_coll_map_cap) {
            Kokkos::fence();
            if(g_cbe_coll_map_buf) {
                Kokkos::kokkos_free<GIZMO_KOKKOS_SHARED_SPACE>(g_cbe_coll_map_buf);
                g_cbe_coll_map_buf = NULL;
                g_cbe_coll_map_cap = 0;
            }
            int *nb = (int *) gizmo_gpu_alloc_shared((size_t) n_act * sizeof(int), NULL);
            if(nb) {
                g_cbe_coll_map_buf = nb;
                g_cbe_coll_map_cap = (size_t) n_act;
            }
        }
        if(g_cbe_coll_map_buf) {
            memcpy(g_cbe_coll_map_buf, act_ptr, (size_t) n_act * sizeof(int));
            GIZMO_GPU_ENSURE_ALL_FRESH();
            struct particle_data *kp = P;
            struct gas_cell_data *kc = CellP;
            const int *kmap = g_cbe_coll_map_buf;
            gizmo_gpu_kernel_launch("cbe_collisions", n_act, KOKKOS_LAMBDA(int k) {
                cbe_collision_cell(kmap[k], kp, kc);
            });
            gpu_particles_arena_invalidate();
            return;
        }
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n_act))
#endif
    for(int k = 0; k < n_act; k++) {
        cbe_collision_cell(act_ptr[k], P, CellP);
    }
}

#else

void cbe_collisions_gpu_buffers_release(void) {}
void cbe_collision_parent_routine(void) {}   /* gated-off stub */

#endif  /* CBE_INTEGRATOR && CBE_INTEGRATOR_COLLISIONS */
