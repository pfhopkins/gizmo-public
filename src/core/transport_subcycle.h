/* transport_subcycle.h - data structures and declarations for transport subcycling
 *
 * When TRANSPORT_SUBCYCLE is enabled, RT and/or CR transport can take multiple smaller
 * sub-steps per hydro step. Each sub-step does a full MPI-aware flux exchange
 * (code_block_xchange pattern) to correctly handle cross-domain interactions.
 *
 * Written by Mike Grudic for GIZMO.
 */

#ifndef TRANSPORT_SUBCYCLE_H
#define TRANSPORT_SUBCYCLE_H

#ifdef TRANSPORT_SUBCYCLE

/* function declarations */
void transport_subcycle_exchange_fluxes(int transport_sub);  /* recompute the RT + CR transport rates for sub-step transport_sub */
void transport_subcycle_kick(int transport_sub);
void transport_subcycle_prepare_topology(void); /* build active list + ghost pool + shared CSR just before the subcycle loop (run.cc) */
#if defined(GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY) && (GPU_PARTICLE_STORAGE_IN_SYSTEM_MEMORY == 1)
extern "C" void tsub_hbm_mirror_invalidate(void);
extern "C" void tsub_hbm_mirror_mark_dirty(int index);
extern "C" void tsub_hbm_mirror_mark_dirty_list(const int *indices, int count);
#else
static inline void tsub_hbm_mirror_invalidate(void) {}
static inline void tsub_hbm_mirror_mark_dirty(int) {}
static inline void tsub_hbm_mirror_mark_dirty_list(const int *, int) {}
#endif
int transport_subcycle_round_step(void);        /* the sub-step loop advances by this (> 1 only with per-cell levels, where the skipped sub-steps update no cell on any rank) */

/* the number of sub-steps of length <= tdt that a step dt_hydro needs, at most n_cap (1 if tdt is unset or >= dt_hydro) */
#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif
static KOKKOS_INLINE_FUNCTION int transport_subcycle_need(double dt_hydro, double tdt, int n_cap)
{
    if(!(tdt > 0) || tdt >= dt_hydro) {return 1;}
    const double need = ceil(dt_hydro / tdt);
    return (need < (double)n_cap) ? (int)need : n_cap;
}
#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
struct transport_grad_pair_weight;
void hydro_transport_gradients_refresh(int n_rows, int transport_sub,
                                       struct transport_grad_pair_weight *grad_weights,
                                       int64_t grad_weight_pairs,
                                       int run_on_host = 0);   /* the transported-field gradients of the first n_rows rows of the sub-steps' active gas, from the current values (hydro/gradients_loop.cc) */
void hydro_transport_gradients_release(void);   /* free its row scratch after the last sub-step */
#endif

#endif // TRANSPORT_SUBCYCLE
#endif // TRANSPORT_SUBCYCLE_H
