/* transport_subcycle.cc - implementation of transport (RT + CR) subcycling
 *
 * Flux exchange uses the standard code_block_xchange pattern with a transport-only
 * core function. This correctly handles cross-domain interactions via MPI.
 * The tree walk is repeated each sub-step (future optimization: cache neighbor lists).
 *
 * Written by Mike Grudic for GIZMO.
 */

#include <mpi.h>
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <limits>
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../mesh/kernel.h"
#include "../mesh/neighbor_list.h"
#include "../hydro/hydro_structs.h"
#include "../hydro/compute_finitevol_faces_functions.h"
#include "../hydro/hydro_pair_types.h"
#ifdef CBE_INTEGRATOR_RADIATION
#include "../radiation/rt_functions.h"
#endif
extern void hydro_evaluate_gpu(struct particle_data *, struct gas_cell_data *,
                               int, int *, int, int64_t *, int *, int64_t, void *, int, double *,
                               struct transport_substep_pair_geom *, int64_t, struct transport_level_rows,
                               int, int);
extern int  hydro_substep_default_space_is_host(void);
extern void hydro_substep_dev_cache_acquire(int, int, long long, int, int64_t, int, const int *, const int64_t *, const int *, int64_t, size_t);
extern int  hydro_substep_dev_cache_can_run_first_compact(int, int64_t);
extern int  hydro_substep_dev_cache_pack_first(struct particle_data *, struct gas_cell_data *, int, int, int,
                                               const int *, int, const int64_t *, const int *);
extern void hydro_substep_dev_cache_sync_cells(struct particle_data *, struct gas_cell_data *,
                                               int, int, int, const int *, int, int,
                                               int, const int *, int, int, int);
extern int  hydro_substep_dev_cache_can_prepack_kick(int);
extern void hydro_substep_dev_cache_prepack_row(int, int, const struct particle_data *, const struct gas_cell_data *);
extern void hydro_substep_dev_cache_mark_cpu_kicked(int, int);
extern void hydro_substep_dev_cache_release(void);
extern void hydro_substep_dev_cache_clear_uploaded_csr(void);
extern int  hydro_substep_dev_cache_is_cells_active(void);
extern int  hydro_substep_dev_cache_needs_full_ghosts_early(int, int64_t, int, int);
extern void hydro_substep_dev_cache_set_direct_ghost_recv(int);
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
extern int  hydro_substep_dev_cache_can_pack_ghosts_device(void);
#endif
extern int  hydro_substep_dev_cache_unpack_ghosts_direct(const int *, const char *, int, size_t);
extern int  hydro_substep_dev_cache_pack_ghosts_device(const int *, char *, int, size_t);
extern int  hydro_substep_dev_cache_unpack_ghosts_device(const int *, const char *, int, size_t, const int *, int);
extern int  hydro_substep_dev_cache_flush_ghosts_to_host(struct gas_cell_data *, int, int);
extern "C" void hydro_substep_zero_ghost_wakeup_gpu(int, int);
extern "C" int  transport_subcycle_check_active_subseq_gpu(const int *, int, const int *, int, int *, int *);
#ifdef TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE
extern int  transport_restore_tier1_pack_device(const int *, char *, int, size_t);
extern int  transport_restore_tier1_unpack_device(const int *, const char *, int, size_t, const int *, int);
extern int  transport_restore_tier2_pack_device(const int *, char *, int, size_t);
extern int  transport_restore_tier2_unpack_device(const int *, const char *, int, size_t, const int *, int);
#endif
extern int  transport_substep_generic_ghost_pack_device(const int *, char *, int, size_t);
extern int  transport_substep_generic_ghost_unpack_device(const int *, const char *, int, size_t, const int *, int);
#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
extern int  transport_gradient_ghost_pack_device(const int *, char *, int, size_t);
extern int  transport_gradient_ghost_unpack_device(const int *, const char *, int, size_t, const int *, int);
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
extern int  transport_level_tdt_pack_device(const int *, char *, int, size_t);
extern int  transport_level_tdt_unpack_device(const int *, const char *, int, size_t, const int *, int);
extern int transport_level_gpu_begin(const int *, const int64_t *, const int *, int, int64_t, int);
extern int transport_level_gpu_needs(int, int *);
extern int transport_level_gpu_copy_steps(double *, double *);
extern int transport_level_gpu_init_strides(int, int, int);
extern int transport_level_gpu_export_strides(const int *, int *, bool);
extern int transport_level_gpu_smooth(int *, const int *, int *);
extern void transport_level_gpu_end(const int *, int64_t);
#endif
#if defined(TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE) || defined(TRANSPORT_SUBCYCLE_CELL_LEVELS)
extern void transport_subcycle_gpu_finish_setup(void);
#endif
extern int  transport_substep_kick_hbm_is_active(void);
extern int  transport_substep_kick_hbm_prepare(struct particle_data *, struct gas_cell_data *, const int *, int);
extern int  transport_substep_kick_hbm_run(struct particle_data *, struct gas_cell_data *, int, double, struct transport_level_rows, int, int, int overlap_c_max = -1);
extern int  transport_substep_kick_prepare_round(int, int, int, const struct transport_substep_pair_geom *, int64_t);
extern int  transport_substep_kick_hbm_flush_and_release(struct particle_data *, struct gas_cell_data *);
extern int  transport_substep_kick_hbm_try_pack_ghost(int, char *, size_t);
extern void transport_substep_kick_hbm_ensure_host_export(void);
#ifdef TRANSPORT_SUBSTEP_KICK_INPLACE_GPU
extern int transport_substep_kick_inplace_gpu_prepare(const int *, int);
extern int transport_subcycle_kick_inplace_gpu(int, double, struct transport_level_rows, int);
extern void transport_substep_kick_inplace_gpu_invalidate(void);
#endif

#ifdef TRANSPORT_SUBCYCLE

#include "transport_subcycle.h"
#include "../mesh/ghost_symlist_lifecycle.h"   /* gizmo_gradients_prep_symlist (topology build) */
#include "../mesh/ghost_writeback.h"
#include "../mesh/ghost_writeback_ops.h"

/* The first sub-step's pair evaluation can raise wake-ups on neighbours that are ghost
   copies; their owners take the largest, as after the hydro pass. */
GHOST_WRITEBACK_BUNDLE_BEGIN(transport_substep)
    GHOST_WRITEBACK_PARTICLE_MAX(wakeup)
GHOST_WRITEBACK_BUNDLE_END(transport_substep)

/* The sub-steps run on the topology the hydro pass already built -- its active-gas list, its
 * gas ghost pool and its shared symmetric list -- whenever nothing between the end of
 * hydro_force and the sub-step loop could have changed it.
 *
 * What runs in that window, and what each may change:
 *   second half-kick, DM heating ............ values only (positions and h do not move)
 *   sink accretion .......................... values; a swallow zeroes gas mass in place
 *                                             (ghost_exchange_gas_eligibility_changed)
 *   wind spawning, rearrange_particle_sequence  particle membership/order (supply identity
 *                                             epoch, and NumPart)
 *   FoF ..................................... reorders particles: never kept on a FoF step
 *   RT source injection, RT chemistry ....... values; may import and clean up a pool of
 *                                             its own, which the parked one is immune to
 *   special (reflecting/outflow) boundaries and GR excision move or remove particles in the
 *   window, so those builds never keep; non-GR apply_excision only zeroes mass in place and
 *   signals ghost_exchange_gas_eligibility_changed when a gas cell is actually excised.
 * A new routine placed in that window must be added here and signalled, or the kept topology
 * is unsafe.
 *
 * The list lives on the plain heap (it must outlive the working pool's last-in-first-out
 * scope), admitted only when every node has the headroom; otherwise everything behaves as
 * before: freed after hydro_force, rebuilt here. */
static struct {
    int kept, parked, num_local, num_gas_local;
    long long identity_epoch, eligibility_epoch;
} g_kept_topology = {0, 0, 0, 0, 0, 0};

/* Logical CSR offsets index pair caches. The optional row starts index the
 * unchanged canonical neighbor array. */
static std::vector<int64_t> g_transport_pair_starts;

const int64_t *transport_subcycle_pair_starts(void)
{
    return g_transport_pair_starts.empty() ? nullptr : g_transport_pair_starts.data();
}

static int g_substep_ghosts_compact_only = 0;

#ifdef TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE
/* Two-tier compact ghost restore for transport_subcycle_reuse_kept_topology():
 * SSOT POD payload structs and KOKKOS_INLINE_FUNCTION pack/unpack helpers live in
 * hydro/hydro_pair_types.h so host staging and GPU-direct MPI share bit-identical wire layouts. */
static size_t transport_restore_tier1_bytes(void)
{
    return sizeof(struct transport_restore_tier1_payload);
}

static void transport_restore_tier1_pack(int index, char *dst)
{
    struct transport_restore_tier1_payload rec;
    transport_restore_tier1_pack_one(P, CellP, N_gas, index, rec);
    memcpy(dst, &rec, sizeof(rec));
}

static void transport_restore_tier1_unpack(int index, const char *src)
{
    struct transport_restore_tier1_payload rec;
    memcpy(&rec, src, sizeof(rec));
    transport_restore_tier1_unpack_one(P, CellP, All.Ti_Current, index, rec);
}

static size_t transport_restore_tier2_bytes(void)
{
    return sizeof(struct transport_restore_tier2_payload);
}

static void transport_restore_tier2_pack(int index, char *dst)
{
    struct transport_restore_tier2_payload rec;
    transport_restore_tier2_pack_one(P, CellP, N_gas, index, rec);
    memcpy(dst, &rec, sizeof(rec));
}

static void transport_restore_tier2_unpack(int index, const char *src)
{
    struct transport_restore_tier2_payload rec;
    memcpy(&rec, src, sizeof(rec));
    transport_restore_tier2_unpack_one(P, CellP, index, rec);
}

static int transport_restore_inactive_filter(int slot, const void *vctx)
{
    (void)vctx;
    if(slot < 0 || slot >= NumPart || P[slot].Type != 0) {return 0;}
    const int tb = P[slot].TimeBin;
    if(tb < 0 || tb >= TIMEBINS) {return 0;}
    return !TimeBinActive[tb] ? 1 : 0;
}
#endif /* TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE */

int transport_subcycle_keep_wanted(void)
{
#if defined(BOX_DEFINED_SPECIAL_XYZ_BOUNDARY_CONDITIONS_ARE_ACTIVE) || (defined(PARTICLE_EXCISION) && defined(GENERAL_RELATIVITY))
    return 0;
#endif
#if (defined(SINK_PARTICLES) || defined(GALSF_SUBGRID_WINDS)) && defined(FOF)
    if(All.Time >= All.TimeNextOnTheFlyFoF) {return 0;}
#endif
    return 1;
}

/* End of hydro_force: take over the shared list and the pool instead of freeing them.
 * Collective (every rank reaches the hydro epilogue). Returns 1 if kept. */
int transport_subcycle_keep_topology(void)
{
    if(!gizmo_sym_neighbor_list.on_heap) {return 0;}   /* admission is collective, so this is too */
    /* Ghosts are expected wherever the corridor imported (NTask > 1 with active gas anywhere);
       then every rank must hold a live pool to park, or none keeps. The active list was built in
       the working pool; it moves to the heap with the list. One collective decides both. */
    const int need_pool = (NTask > 1 && gizmo_sym_any_active_global) ? 1 : 0;
    const size_t active_bytes = (size_t)(gizmo_sym_num_active > 0 ? gizmo_sym_num_active : 1) * sizeof(int);
    int *active_heap = (int *) malloc(active_bytes);
    int got = (active_heap && (!need_pool || ghost_pool_is_live())) ? 1 : 0, all_got = 0;
    MPI_Allreduce(&got, &all_got, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!all_got) {
        free(active_heap);
        gizmo_kept_list_note_refused((long long)((size_t)(gizmo_sym_neighbor_list.num_active + 1) * sizeof(int64_t)
            + (size_t)(gizmo_sym_neighbor_list.total_pairs > 0 ? gizmo_sym_neighbor_list.total_pairs : 1) * sizeof(int)) + (long long)active_bytes);
        return 0;
    }
    if(gizmo_sym_num_active > 0) {memcpy(active_heap, gizmo_sym_active_indices, (size_t)gizmo_sym_num_active * sizeof(int));}
    if(gizmo_sym_active_indices_on_heap) {free(gizmo_sym_active_indices);} else {myfree(gizmo_sym_active_indices);}
    gizmo_sym_active_indices = active_heap; gizmo_sym_active_indices_on_heap = 1;
    gizmo_kept_list_grow((long long)active_bytes);
    if(need_pool) {ghost_pool_park();}   /* every rank has a live pool here, so every rank parks */
    g_kept_topology.parked = need_pool;
    g_kept_topology.num_local = NumPart; g_kept_topology.num_gas_local = N_gas;
    ghost_exchange_topology_stamp(&g_kept_topology.identity_epoch, &g_kept_topology.eligibility_epoch);
    g_kept_topology.kept = 1;
    return 1;
}

/* Collective. 1 = the kept topology is live again with current ghost values; 0 = it was
 * dropped (or there was none) and the caller builds a fresh one.
 *
 * Eligibility-only changes (gas mass zeroed in place by apply_excision or sink_swallow_and_kick_loop,
 * with identity_epoch / NumPart / N_gas unchanged) only shrink the eligible gas set and never move or
 * add particles. Instead of throwing away the kept ghost pool and rebuilding the symmetric neighbor
 * list from scratch, we verify that the surviving active gas cells form an exact subsequence of the
 * kept active list, refresh ghost values (bringing P[j].Mass == 0 to ghosts), and compact out dead
 * (Mass <= 0) rows and neighbor entries in place — bit-for-bit identical to a fresh rebuild. */
static int transport_subcycle_reuse_kept_topology(void)
{
    if(!g_kept_topology.kept) {return 0;}   /* same on every rank: keeping was collective */
    g_kept_topology.kept = 0;
    long long identity = 0, eligibility = 0;
    ghost_exchange_topology_stamp(&identity, &eligibility);
    int ok = (identity == g_kept_topology.identity_epoch)
          && (NumPart == g_kept_topology.num_local) && (N_gas == g_kept_topology.num_gas_local) && !ghost_pool_is_live();
    int local_pruned = 0;
    if(ok) {   /* surviving active gas rows must be an exact subsequence of gizmo_sym_active_indices, with only Mass<=0 rows dropped */
        const long n_act_list = (long)ActiveParticleList.size();
        const int *act_data = ActiveParticleList.data();
        int gpu_subseq_done = 0;
        if(n_act_list > 0 && n_act_list <= (long)INT_MAX) {
            gpu_subseq_done = transport_subcycle_check_active_subseq_gpu(
                act_data, (int)n_act_list, gizmo_sym_active_indices, gizmo_sym_num_active,
                &ok, &local_pruned);
        }
        if(!gpu_subseq_done) {
            int fast_matched = 0;
            if(n_act_list == (long)gizmo_sym_num_active && gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_act_list)) {
                /* Fast parallel check when every active particle is still present 1-to-1 in gizmo_sym_active_indices. */
                int all_match = 1;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(&:all_match)
#endif
                for(long k = 0; k < n_act_list; k++) {
                    const int ii = act_data[k];
                    if(ii != gizmo_sym_active_indices[k] || P[ii].Type != 0 || P[ii].Mass <= 0) {all_match = 0;}
                }
                fast_matched = all_match;
            }
            if(!fast_matched) {
                int k = 0;
                for(long idx = 0; idx < n_act_list; idx++) {
                    const int ii = act_data[idx];
                    if(P[ii].Type != 0 || P[ii].Mass <= 0) {continue;}
                    while(k < gizmo_sym_num_active && gizmo_sym_active_indices[k] != ii) {
                        const int skipped = gizmo_sym_active_indices[k];
                        if(skipped < 0 || skipped >= NumPart || P[skipped].Type != 0 || P[skipped].Mass > 0) {ok = 0; break;}
                        local_pruned = 1;
                        k++;
                    }
                    if(!ok || k >= gizmo_sym_num_active) {ok = 0; break;}
                    k++;
                }
                while(ok && k < gizmo_sym_num_active) {
                    const int skipped = gizmo_sym_active_indices[k];
                    if(skipped < 0 || skipped >= NumPart || P[skipped].Type != 0 || P[skipped].Mass > 0) {ok = 0; break;}
                    local_pruned = 1;
                    k++;
                }
            }
        }
    }
    int restored = 0;
    if(ok && g_kept_topology.parked) {restored = ghost_pool_restore(); ok = restored;}
    const int local_elig_changed = (eligibility != g_kept_topology.eligibility_epoch || local_pruned) ? 1 : 0;
#ifdef TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE
    const int local_has_inactive = (gizmo_sym_num_active < g_kept_topology.num_gas_local) ? 1 : 0;
    const int n_slots_est = IMAX(NumPart, ghost_get_num_local() + ghost_get_num_ghosts());
    const int local_need_full = hydro_substep_dev_cache_needs_full_ghosts_early(
        gizmo_sym_num_active, gizmo_sym_neighbor_list.total_pairs, n_slots_est, All.Transport_Subcycle_N);
    int flags_in[4] = {ok ? 0 : 1, local_elig_changed, local_has_inactive, local_need_full};
    int flags_out[4] = {0, 0, 0, 0};
    MPI_Allreduce(flags_in, flags_out, 4, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    int all_ok = (flags_out[0] == 0);
    const int any_elig_changed = flags_out[1];
    const int any_has_inactive = flags_out[2];
    const int any_need_full    = flags_out[3];
    if(all_ok && g_kept_topology.parked) {
        if(any_need_full) {
            if(ghost_refresh_values() != GHOST_REFRESH_OK) {all_ok = 0;}
        } else {
            static struct ghost_compact_record restore_t1 = {
                transport_restore_tier1_bytes(), transport_restore_tier1_pack, transport_restore_tier1_unpack,
                NULL, NULL,
                transport_restore_tier1_pack_device, transport_restore_tier1_unpack_device
            };
            if(ghost_refresh_values_compact_restore(&restore_t1) != GHOST_REFRESH_OK) {
                all_ok = 0;
            } else {
                if(any_has_inactive) {
                    static struct ghost_compact_record restore_t2 = {
                        transport_restore_tier2_bytes(), transport_restore_tier2_pack, transport_restore_tier2_unpack,
                        NULL, NULL,
                        transport_restore_tier2_pack_device, transport_restore_tier2_unpack_device
                    };
                    const size_t plan_max = (restore_t2.bytes > 64) ? restore_t2.bytes : 64;
                    if(ghost_corridor_plan_build(plan_max)
                       && ghost_corridor_plan_run(&restore_t2, GHOST_CORRIDOR_INACTIVE_GAS)) {
                        /* pure P2P inactive-gas restore succeeded */
                    } else if(ghost_refresh_values_compact_filtered(&restore_t2, transport_restore_inactive_filter, NULL) != GHOST_REFRESH_OK) {
                        all_ok = 0;
                    }
                }
                if(all_ok) {g_substep_ghosts_compact_only = 1;}
            }
        }
    }
#else
    int flags_in[2] = {ok ? 0 : 1, local_elig_changed};
    int flags_out[2] = {0, 0};
    MPI_Allreduce(flags_in, flags_out, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    int all_ok = (flags_out[0] == 0);
    const int any_elig_changed = flags_out[1];
    if(all_ok && g_kept_topology.parked && ghost_refresh_values() != GHOST_REFRESH_OK) {all_ok = 0;}   /* collective outcome */
#endif
    if(!all_ok) {
        g_substep_ghosts_compact_only = 0;
        if(restored) {ghost_exchange_cleanup();} else {ghost_pool_discard_parked();}
        gizmo_sym_neighbor_list_free();
        return 0;
    }
    if(any_elig_changed) {
        /* Only ranks that lost a local gas cell or hold a ghost slot whose refreshed owner became
         * non-gas / Mass<=0 can have dead entries in gizmo_sym_*; unaffected ranks skip the full
         * pair compaction scan in O(N_ghost) instead of O(total_pairs). */
        int need_local_prune = local_elig_changed;
        if(!need_local_prune && ghost_pool_is_live()) {
            const int g0 = ghost_get_num_local();
            const int g1 = g0 + ghost_get_num_ghosts();
            for(int j = g0; j < g1; j++) {
                if(P[j].Type != 0 || P[j].Mass <= 0) {need_local_prune = 1; break;}
            }
        }
        int new_n_act = gizmo_sym_num_active;
        if(need_local_prune) {
            const int old_n_act = gizmo_sym_num_active;
            const int64_t old_pairs = gizmo_sym_neighbor_list.total_pairs;
            new_n_act = 0;
            int64_t new_pairs = 0;
            int64_t *offsets = gizmo_sym_neighbor_list.offsets;
            int *neighbors = gizmo_sym_neighbor_list.neighbors;
            if(old_n_act > 0 && offsets && neighbors) {
                for(int aa = 0; aa < old_n_act; aa++) {
                    const int i = gizmo_sym_active_indices[aa];
                    const int64_t q0 = offsets[aa], q1 = offsets[aa + 1];
                    if(i < 0 || i >= NumPart || P[i].Type != 0 || P[i].Mass <= 0) {continue;}
                    gizmo_sym_active_indices[new_n_act] = i;
                    offsets[new_n_act] = new_pairs;
                    for(int64_t q = q0; q < q1; q++) {
                        const int j = neighbors[q];
                        if(j >= 0 && j < NumPart && P[j].Type == 0 && P[j].Mass > 0) {
                            neighbors[new_pairs++] = j;
                        }
                    }
                    new_n_act++;
                }
                offsets[new_n_act] = new_pairs;
            }
            /* Keep memory_ledger kept-list accounting exact against free_neighbor_list / gizmo_sym_neighbor_list_free */
            if(gizmo_sym_neighbor_list.on_heap) {
                const long long old_csr_bytes = (long long)((size_t)(old_n_act + 1) * sizeof(int64_t)
                                                + (size_t)(old_pairs > 0 ? old_pairs : 1) * sizeof(int));
                const long long new_csr_bytes = (long long)((size_t)(new_n_act + 1) * sizeof(int64_t)
                                                + (size_t)(new_pairs > 0 ? new_pairs : 1) * sizeof(int));
                if(new_csr_bytes != old_csr_bytes) {gizmo_kept_list_grow(new_csr_bytes - old_csr_bytes);}
            }
            if(gizmo_sym_active_indices_on_heap) {
                const long long old_act_bytes = (long long)((size_t)(old_n_act > 0 ? old_n_act : 1) * sizeof(int));
                const long long new_act_bytes = (long long)((size_t)(new_n_act > 0 ? new_n_act : 1) * sizeof(int));
                if(new_act_bytes != old_act_bytes) {gizmo_kept_list_grow(new_act_bytes - old_act_bytes);}
            }
            gizmo_sym_num_active = new_n_act;
            gizmo_sym_neighbor_list.num_active = new_n_act;
            gizmo_sym_neighbor_list.total_pairs = new_pairs;
        }
        int has_act = (new_n_act > 0) ? 1 : 0;
        MPI_Allreduce(&has_act, &gizmo_sym_any_active_global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
    return 1;
}

/* The topology the sub-step loop consumes (active-index list + gas ghost pool + shared
 * symmetric gas list, gizmo_sym_*): the hydro pass's, when it was kept and is still valid,
 * else built here, after every particle-set mutation of the window above. Freed after the
 * loop (run.cc: gizmo_sym_neighbor_list_free + ghost_exchange_cleanup). */
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
static void transport_level_assign(void);   /* per-cell sub-step levels: below */
#endif
void transport_subcycle_prepare_topology(void)
{
    cpu_charge(CPU_MISC, measure_time());
    tsub_hbm_mirror_invalidate();
    g_substep_ghosts_compact_only = 0;
    g_transport_pair_starts.clear();
    if(!transport_subcycle_reuse_kept_topology())
    {
        if(gizmo_controlled_stop_local_reason() != NULL) {return;}
        const double gsl_safety = gizmo_ghost_safety_factor();
        gizmo_gradients_prep_symlist(gsl_safety, gsl_safety, false, 0, NULL);   /* the sub-steps read only the host list */
    }
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    if(gizmo_controlled_stop_local_reason() == NULL) {transport_level_assign();}
#endif
#if defined(TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE) || defined(TRANSPORT_SUBCYCLE_CELL_LEVELS)
    transport_subcycle_gpu_finish_setup();
#endif
    cpu_charge(CPU_TRANSPORT_TOPO, measure_time());
}

void transport_subcycle_finish_topology(void)
{
    tsub_hbm_mirror_invalidate();
    g_transport_pair_starts.clear();
    hydro_substep_dev_cache_clear_uploaded_csr();
    gizmo_sym_neighbor_list_free();
    ghost_exchange_cleanup();
}

/* ======================================================================================== */
/* GPU dispatcher (transport_subcycle_exchange_fluxes below) consumes hydro_data_out
   directly. The legacy CPU-tree scaffolding (particle2in_transport,
   out2particle_transport, transport_flux_evaluate, and the old code_block_xchange
   headers) is retired. */


/* ===== INITIAL OPERATIONS (zero rate arrays) ===== */
/* n_rows: the cells updating at this sub-step are the first n_rows rows of the shared list (with per-cell levels;
   otherwise every active gas cell) */
void transport_flux_initial_operations(int n_rows)
{
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_rows))
#endif
    for(int aa = 0; aa < n_rows; aa++) {
        int i = gizmo_sym_active_indices[aa];
#else
    (void)n_rows;
    const int n_act = (int)ActiveParticleList.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
    for(int aa = 0; aa < n_act; aa++) {
        int i = ActiveParticleList[aa];
#endif
        int k;
        if(P[i].Type != 0 || P[i].Mass <= 0) continue;
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_ENERGY)
        for(k=0; k<N_RT_FREQ_BINS; k++) CellP[i].Dt_Rad_E_gamma[k] = 0;
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        for(k=0; k<N_RT_FREQ_BINS; k++) CellP[i].Dt_Rad_Flux[k] = {};
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_INFRARED)
        CellP[i].Dt_Rad_E_gamma_T_weighted_IR = 0;
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_INTENSITIES)
        for(k=0; k<N_RT_FREQ_BINS; k++) {for(int k_dir=0; k_dir<N_RT_INTENSITY_BINS; k_dir++) {CellP[i].Dt_Rad_Intensity[k][k_dir] = 0;}}
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
        for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++) CellP[i].CBE_Rad_moments_dt[kf][kb][km]=0;
#ifdef RT_INFRARED
        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) CellP[i].CBE_Rad_IR_S_dt[kb]=0;
#endif
#endif
#ifdef COSMIC_RAY_FLUID
        for(k=0; k<N_CR_PARTICLE_BINS; k++) {
            CellP[i].DtCosmicRayEnergy[k] = 0;
#if defined(CRFLUID_EVOLVE_SPECTRUM)
            CellP[i].DtCosmicRay_Number_in_Bin[k] = 0;
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
            for(int kAlf=0; kAlf<2; kAlf++) {CellP[i].DtCosmicRayAlfvenEnergy[k][kAlf] = 0;}
#endif
        }
#endif
    }
}


static int g_transport_substep_flush_failed = 0;

/* The gas-cell fields a sub-step's kick (and, under TRANSPORT_SUBCYCLE_COOLING,
   the in-substep cooling/EOS/chemistry update) changes that a neighbour's pair
   evaluation or gradient refresh reads are defined SSOT in hydro_pair_types.h
   (transport_substep_ghost_fields / transport_gradient_ghost_fields) so host
   packing and device HBM packing/unpacking stay bit-identical. */
static size_t transport_substep_ghost_record_bytes(void)
{
    return transport_substep_ghost_record_bytes_ssot();
}
static void transport_substep_ghost_pack(int index, char *dst)
{
    const size_t rb = transport_substep_ghost_record_bytes();
    if(P[index].Type != 0 || index >= N_gas) {memset(dst, 0, rb); return;}
    if(transport_substep_kick_hbm_try_pack_ghost(index, dst, rb)) {return;}
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    transport_substep_direct_ghost_pack_wire(dst, CellP[index].Rad_E_gamma_Pred,
                                             CellP[index].Rad_Kappa[RT_FREQ_BIN_INFRARED],
                                             CellP[index].Radiation_Temperature,
                                             CellP[index].Rad_Flux_Pred);
#else
    transport_field_byte_packer packer{dst};
    transport_substep_ghost_fields(P[index], CellP[index], packer);
#endif
}
static void transport_substep_ghost_unpack(int index, const char *src)
{
    if(g_transport_substep_flush_failed || P[index].Type != 0) {return;}
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    transport_substep_direct_ghost_unpack_wire(src, CellP[index].Rad_E_gamma_Pred,
                                               &CellP[index].Rad_Kappa[RT_FREQ_BIN_INFRARED],
                                               &CellP[index].Radiation_Temperature,
                                               CellP[index].Rad_Flux_Pred);
#else
    transport_field_byte_unpacker unpacker{src};
    transport_substep_ghost_fields(P[index], CellP[index], unpacker);
#endif
}
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
static int transport_substep_ghost_unpack_batch(const int *slots, const char *buf, int n, size_t rb)
{
    if(g_transport_substep_flush_failed) {return 1;}
    if(n < 0) {
        if(!hydro_substep_dev_cache_flush_ghosts_to_host(CellP, ghost_get_num_local(), ghost_get_num_ghosts())) {
            /* Flush failed (controlled stop requested, cell cache released): latch failure and skip host unpack on this rank. */
            g_transport_substep_flush_failed = 1;
            return 1;
        }
        return 0;
    }
    if(hydro_substep_dev_cache_unpack_ghosts_direct(slots, buf, n, rb)) {return 1;}
    /* Direct unpack declined: flush any device-resident ghost state back to CellP before host unpack runs. */
    if(!hydro_substep_dev_cache_flush_ghosts_to_host(CellP, ghost_get_num_local(), ghost_get_num_ghosts())) {
        /* Flush failed (controlled stop requested, cell cache released): latch failure and skip host unpack on this rank. */
        g_transport_substep_flush_failed = 1;
        return 1;
    }
    return 0;
}
static int transport_substep_ghost_pack_device(const int *d_slots, char *d_buf, int n, size_t rb)
{
    if(g_transport_substep_flush_failed) {return 0;}
    return hydro_substep_dev_cache_pack_ghosts_device(d_slots, d_buf, n, rb);
}
static int transport_substep_ghost_unpack_device(const int *d_slots, const char *d_buf, int n,
                                                 size_t rb, const int *h_slots, int class_id)
{
    if(g_transport_substep_flush_failed) {return (n == 0) ? 0 : 1;}
    return hydro_substep_dev_cache_unpack_ghosts_device(d_slots, d_buf, n, rb, h_slots, class_id);
}
#else
static int transport_substep_generic_pack_device_guarded(const int *d_slots, char *d_buf, int n, size_t rb)
{
    if(g_transport_substep_flush_failed || hydro_substep_dev_cache_is_cells_active()
       || transport_substep_kick_hbm_is_active()) {return 0;}
    return transport_substep_generic_ghost_pack_device(d_slots, d_buf, n, rb);
}
static int transport_substep_generic_unpack_device_guarded(const int *d_slots, const char *d_buf, int n,
                                                           size_t rb, const int *h_slots, int class_id)
{
    if(g_transport_substep_flush_failed) {return (n == 0) ? 0 : 1;}
    if(hydro_substep_dev_cache_is_cells_active() || transport_substep_kick_hbm_is_active()) {return 0;}
    return transport_substep_generic_ghost_unpack_device(d_slots, d_buf, n, rb, h_slots, class_id);
}
#endif

#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
static size_t transport_gradient_ghost_record_bytes(void)
{
    return transport_gradient_ghost_record_bytes_ssot();
}
static void transport_gradient_ghost_pack(int index, char *dst)
{
    if(P[index].Type != 0 || index >= N_gas) {memset(dst, 0, transport_gradient_ghost_record_bytes()); return;}
    transport_field_byte_packer packer{dst};
    transport_gradient_ghost_fields(CellP[index], packer);
}
static void transport_gradient_ghost_unpack(int index, const char *src)
{
    if(P[index].Type != 0) {return;}
    transport_field_byte_unpacker unpacker{src};
    transport_gradient_ghost_fields(CellP[index], unpacker);
}
static int transport_gradient_pack_device_guarded(const int *d_slots, char *d_buf, int n, size_t rb)
{
    if(g_transport_substep_flush_failed) {return 0;}
    return transport_gradient_ghost_pack_device(d_slots, d_buf, n, rb);
}
static int transport_gradient_unpack_device_guarded(const int *d_slots, const char *d_buf, int n,
                                                    size_t rb, const int *h_slots, int class_id)
{
    if(g_transport_substep_flush_failed) {return (n == 0) ? 0 : 1;}
    return transport_gradient_ghost_unpack_device(d_slots, d_buf, n, rb, h_slots, class_id);
}
#endif

/* Per-pair cache held in device memory while the sub-steps of one step run:
   - Under HYDRO_PAIR_SUBSTEP_CACHED_GEOM: g_substep_geom stores the 64-byte frozen
     face geometry + signal speed for ONLY the prefix of CSR pairs that execute on
     later sub-steps (s > 0).
   - Fallback (or when HYDRO_PAIR_SUBSTEP_CACHED_GEOM is off): g_substep_vsig stores
     one pair signal speed per CSR entry under GALSF.
   hydro_evaluate_gpu() always calls Kokkos::fence() before returning, so no device
   kernel references these buffers when release() runs. */
static double *g_substep_vsig = NULL;
static struct transport_substep_pair_geom *g_substep_geom = NULL;
static struct transport_substep_pair_geom *g_substep_geom_dev_pool = NULL;
static int64_t g_substep_geom_dev_cap = 0;
static int g_substep_geom_pool_acquiring = 0;
static constexpr size_t GIZMO_SUBSTEP_GEOM_DEV_RETAIN_CAP_BYTES = 2048ULL * 1024ULL * 1024ULL;
static int64_t g_substep_geom_pairs = 0;
static int g_substep_geom_active = 0;
static struct transport_grad_pair_weight *g_substep_grad_weights = NULL;
static int64_t g_substep_grad_weight_pairs = 0;
static unsigned char *g_substep_grad_mask = NULL;
static MyFloat *g_substep_grad_maxdist = NULL;
static int g_substep_grad_maxdist_rows = 0;
static int g_substep_run_on_host = 0;
#if defined(TRANSPORT_SUBCYCLE_CELL_LEVELS) && defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS) && !defined(TRANSPORT_GRADIENTS_DIRECT_FASTPATH)
static int *g_level_gradient_neighbors = nullptr;
static size_t g_level_gradient_neighbors_cap = 0;
static constexpr size_t GIZMO_LEVEL_SORT_RETAIN_CAP_BYTES = 256ULL * 1024ULL * 1024ULL;
#endif

extern "C" int transport_substep_geom_pool_trim_if_idle(void)
{
    if(g_substep_geom_pool_acquiring || (g_substep_geom_active && g_substep_geom == g_substep_geom_dev_pool)) {return 0;}
    if(!g_substep_geom_dev_pool) {return 0;}
    gizmo_gpu_free_device_unfenced(g_substep_geom_dev_pool);
    g_substep_geom_dev_pool = NULL;
    g_substep_geom_dev_cap = 0;
    return 1;
}

void transport_substep_geom_pool_release_all(void)
{
#if defined(TRANSPORT_SUBCYCLE_CELL_LEVELS) && defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS) && !defined(TRANSPORT_GRADIENTS_DIRECT_FASTPATH)
    free(g_level_gradient_neighbors);
    g_level_gradient_neighbors = nullptr;
    g_level_gradient_neighbors_cap = 0;
#endif
    if(g_substep_geom_dev_pool) {
        gizmo_gpu_fence_device();
        gizmo_gpu_free_device_unfenced(g_substep_geom_dev_pool);
        g_substep_geom_dev_pool = NULL;
        g_substep_geom_dev_cap = 0;
    }
    if(!g_substep_run_on_host) {
        g_substep_geom = NULL;
        g_substep_geom_active = 0;
        g_substep_geom_pairs = 0;
    }
}

static void transport_substep_cache_release(void)
{
    if(ghost_refresh_stride_plan_has_pending_async()) {
        (void)ghost_refresh_stride_plan_finish_async(NULL);
    }
    if(!transport_substep_kick_hbm_flush_and_release(P, CellP)) {g_transport_substep_flush_failed = 1;}
    hydro_substep_dev_cache_release();
    if(g_substep_run_on_host) {
        if(g_substep_grad_weights) {free(g_substep_grad_weights); g_substep_grad_weights = NULL;}
        if(g_substep_grad_mask)    {free(g_substep_grad_mask);    g_substep_grad_mask = NULL;}
        if(g_substep_grad_maxdist) {free(g_substep_grad_maxdist); g_substep_grad_maxdist = NULL;}
        if(g_substep_geom) {free(g_substep_geom); g_substep_geom = NULL;}
        if(g_substep_vsig) {free(g_substep_vsig); g_substep_vsig = NULL;}
    } else {
        if(g_substep_grad_weights || g_substep_grad_mask || g_substep_grad_maxdist || (g_substep_geom_active && g_substep_geom) || g_substep_vsig) {
            gizmo_gpu_fence_device();
        }
        if(g_substep_grad_weights) {gizmo_gpu_free_device_unfenced(g_substep_grad_weights); g_substep_grad_weights = NULL;}
        if(g_substep_grad_mask)    {gizmo_gpu_free_device_unfenced(g_substep_grad_mask);    g_substep_grad_mask = NULL;}
        if(g_substep_grad_maxdist) {gizmo_gpu_free_device_unfenced(g_substep_grad_maxdist); g_substep_grad_maxdist = NULL;}
        g_substep_geom = NULL;
        if(g_substep_geom_dev_pool &&
           (size_t)g_substep_geom_dev_cap * sizeof(struct transport_substep_pair_geom) > GIZMO_SUBSTEP_GEOM_DEV_RETAIN_CAP_BYTES) {
            gizmo_gpu_free_device_unfenced(g_substep_geom_dev_pool);
            g_substep_geom_dev_pool = NULL;
            g_substep_geom_dev_cap = 0;
        }
        if(g_substep_vsig) {gizmo_gpu_free_device_unfenced(g_substep_vsig); g_substep_vsig = NULL;}
    }
    g_substep_grad_weight_pairs = 0;
    g_substep_grad_maxdist_rows = 0;
    g_substep_geom_pairs = 0;
    g_substep_geom_active = 0;
    g_substep_run_on_host = 0;
}

static int transport_substep_later_row_limit(long long *total_rows_out);

#if defined(HYDRO_PAIR_SUBSTEP_REUSES_RIEMANN) && defined(GALSF)
static void transport_substep_vsig_acquire(void)
{
    const size_t pairs = (size_t)(gizmo_sym_neighbor_list.total_pairs > 0 ? gizmo_sym_neighbor_list.total_pairs : 1);
    const size_t n_act = (size_t)(gizmo_sym_num_active > 0 ? gizmo_sym_num_active : 1);
    const size_t nbytes = pairs * sizeof(double);
    const size_t substep_staging = pairs * sizeof(int) + (n_act + 1) * sizeof(int64_t) + n_act * (sizeof(int) + sizeof(struct hydro_data_out));
    if(g_substep_run_on_host) {
        g_substep_vsig = (double *) malloc(nbytes);
    } else if(gizmo_device_has_room(nbytes + substep_staging, 0.5)) {
        g_substep_vsig = (double *) gizmo_gpu_alloc_device(nbytes, "transport_substep_vsig");
    }
    int got = g_substep_vsig ? 1 : 0, all_got = 0;
    MPI_Allreduce(&got, &all_got, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if(!all_got) {
        if(g_substep_vsig) {
            if(g_substep_run_on_host) {free(g_substep_vsig);}
            else                      {gizmo_gpu_free_device(g_substep_vsig);}
            g_substep_vsig = NULL;
        }
        static int reported = 0;
        if(!reported && !got) {
            reported = 1;
            printf("Transport sub-steps (task %d): no %s room for the stored pair signal speeds (%.1f MB); "
                   "every sub-step solves its Riemann problems (reported once)\n",
                   ThisTask, g_substep_run_on_host ? "host" : "device", (double) nbytes / (1024. * 1024.));
        }
    }
}
#endif

/* Collective (every rank runs the same sub-steps). Acquires prefix-only pair
 * caches when eligible:
 *  1) g_substep_geom (48 B/pair RT-only, 64 B/pair under COSMIC_RAY_FLUID) under
 *     HYDRO_PAIR_SUBSTEP_CACHED_GEOM, falling back collectively to g_substep_vsig
 *     under GALSF if any rank lacks room;
 *  2) g_substep_grad_weights (24 B/pair) under TRANSPORT_GRADIENTS_DIRECT_FASTPATH
 *     (optional acceleration; direct kernel computes weights on the fly if NULL). */
static void transport_substep_cache_acquire(void)
{
    transport_substep_cache_release();
    /* Per-step rank-local host dispatch for small active sets: shares the SSOT predicate
     * (hydro_substep_use_host_omp in proto.h, including dust-chemistry exclusion) with GPU
     * compact HBM admission. Ranks above this cutoff with < 25% active cells use sparse
     * compact HBM when the retained device pools are already resident, and fall back to
     * standard GPU evaluation after a pool trim until a denser step repopulates the pools. */
    g_substep_run_on_host = (hydro_substep_default_space_is_host() == 0
                             && hydro_substep_use_host_omp(gizmo_sym_num_active, gizmo_sym_neighbor_list.total_pairs)) ? 1 : 0;
    long long total_later_rows = 0;
    const int n_rows_later = transport_substep_later_row_limit(&total_later_rows);
    const int64_t n_pairs_later = (n_rows_later > 0) ? gizmo_sym_neighbor_list.offsets[n_rows_later] : 0;
    const size_t pairs = (size_t)(gizmo_sym_neighbor_list.total_pairs > 0 ? gizmo_sym_neighbor_list.total_pairs : 1);
    const size_t n_act = (size_t)(gizmo_sym_num_active > 0 ? gizmo_sym_num_active : 1);
    const size_t max_sz = std::numeric_limits<size_t>::max();
    const size_t per_act_bytes = sizeof(int) + sizeof(struct hydro_data_out);
    int staging_overflow = 0;
    size_t substep_staging = 0;
    if(pairs > max_sz / sizeof(int) ||
       n_act > (max_sz / sizeof(int64_t)) - 1 ||
       n_act > max_sz / per_act_bytes) {
        staging_overflow = 1;
    } else {
        const size_t b_pairs = pairs * sizeof(int);
        const size_t b_off = (n_act + 1) * sizeof(int64_t);
        const size_t b_act = n_act * per_act_bytes;
        if(b_pairs > max_sz - b_off || b_pairs + b_off > max_sz - b_act) {
            staging_overflow = 1;
        } else {
            substep_staging = b_pairs + b_off + b_act;
        }
    }
    size_t prior_cache_bytes = 0;
    (void)n_pairs_later; (void)staging_overflow; (void)substep_staging; (void)prior_cache_bytes;

#if defined(HYDRO_PAIR_SUBSTEP_CACHED_GEOM) || defined(HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE)
    if(All.Transport_Subcycle_N > 1) {
        struct GeomAcqGuard {
            int &flag;
            explicit GeomAcqGuard(int &f) : flag(f) { flag = 1; }
            ~GeomAcqGuard() { flag = 0; }
        } geom_acq_guard(g_substep_geom_pool_acquiring);
        const size_t max_pairs_geom = max_sz / sizeof(struct transport_substep_pair_geom);
        int overflow = (staging_overflow || n_pairs_later < 0 || (size_t)n_pairs_later > max_pairs_geom) ? 1 : 0;
        const size_t nbytes = overflow ? 0 : ((size_t)n_pairs_later * sizeof(struct transport_substep_pair_geom));
        if(!overflow && nbytes > max_sz - substep_staging) {overflow = 1;}

        int got = 0;
        if(!overflow) {
            if(n_pairs_later == 0) {
                got = 1; /* zero-byte prefix is valid and needs no allocation */
            } else if(g_substep_run_on_host) {
                g_substep_geom = (struct transport_substep_pair_geom *) malloc(nbytes);
                got = (g_substep_geom != NULL) ? 1 : 0;
            } else if(g_substep_geom_dev_pool && g_substep_geom_dev_cap >= n_pairs_later) {
                if(gizmo_device_has_room(substep_staging, 0.5)) {
                    g_substep_geom = g_substep_geom_dev_pool;
                    got = 1;
                }
            } else {
                if(g_substep_geom_dev_pool) {
                    gizmo_gpu_free_device_unfenced(g_substep_geom_dev_pool);
                    g_substep_geom_dev_pool = NULL;
                    g_substep_geom_dev_cap = 0;
                }
                if(gizmo_device_has_room(nbytes + substep_staging, 0.5)) {
                    g_substep_geom_dev_pool = (struct transport_substep_pair_geom *)
                        gizmo_gpu_alloc_device(nbytes, "transport_substep_geom");
                    if(g_substep_geom_dev_pool) {
                        g_substep_geom_dev_cap = n_pairs_later;
                        g_substep_geom = g_substep_geom_dev_pool;
                        got = 1;
                    }
                }
            }
        }
        int all_got = 0;
        MPI_Allreduce(&got, &all_got, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if(all_got) {
            g_substep_geom_pairs = n_pairs_later;
            g_substep_geom_active = 1;
            prior_cache_bytes = g_substep_run_on_host ? 0 : nbytes;
        } else {
            if(g_substep_run_on_host) {
                if(g_substep_geom) {free(g_substep_geom); g_substep_geom = NULL;}
            } else {
                g_substep_geom = NULL;
                if(g_substep_geom_dev_pool) {
                    gizmo_gpu_free_device_unfenced(g_substep_geom_dev_pool);
                    g_substep_geom_dev_pool = NULL;
                    g_substep_geom_dev_cap = 0;
                }
            }
            static int geom_reported = 0;
            if(!geom_reported && !got) {
                geom_reported = 1;
                printf("Transport sub-steps (task %d): no %s room for cached pair geometry (%.1f MB for %lld prefix pairs); "
                       "falling back to standard sub-step path (reported once)\n",
                       ThisTask, g_substep_run_on_host ? "host" : "device", (double) nbytes / (1024. * 1024.), (long long) n_pairs_later);
            }
        }
    }
#endif
#if defined(HYDRO_PAIR_SUBSTEP_REUSES_RIEMANN) && defined(GALSF)
    if(All.Transport_Subcycle_N > 1 && !g_substep_geom_active) {
        transport_substep_vsig_acquire();
        if(g_substep_vsig && !g_substep_run_on_host && pairs <= max_sz / sizeof(double)) {
            prior_cache_bytes = pairs * sizeof(double);
        }
    }
#endif

#ifdef TRANSPORT_GRADIENTS_DIRECT_FASTPATH
    if(All.Transport_Subcycle_N > 1) {
        const size_t max_pairs_w = max_sz / sizeof(struct transport_grad_pair_weight);
        int overflow = (staging_overflow || n_pairs_later < 0 || (size_t)n_pairs_later > max_pairs_w) ? 1 : 0;
        const size_t nbytes_w = overflow ? 0 : ((size_t)n_pairs_later * sizeof(struct transport_grad_pair_weight));
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
        const size_t nbytes_m = overflow ? 0 : (size_t)n_pairs_later;
        const size_t nbytes_d = (n_rows_later > 0) ? ((size_t)n_rows_later * sizeof(MyFloat)) : 0;
#else
        const size_t nbytes_m = 0;
        const size_t nbytes_d = 0;
#endif
        size_t nbytes = nbytes_w;
        if(!overflow && (nbytes_m > max_sz - nbytes || nbytes_d > max_sz - (nbytes + nbytes_m))) {
            overflow = 1;
        } else {
            nbytes += nbytes_m + nbytes_d;
        }
        size_t req_bytes = 0;
        if(!overflow) {
            if(nbytes > max_sz - substep_staging || nbytes + substep_staging > max_sz - prior_cache_bytes) {
                overflow = 1;
            } else {
                req_bytes = nbytes + substep_staging + prior_cache_bytes;
            }
        }

        int got = 0;
        if(!overflow) {
            if(n_pairs_later == 0) {
                got = 1;
            } else if(g_substep_run_on_host) {
                g_substep_grad_weights = (struct transport_grad_pair_weight *) malloc(nbytes_w);
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
                if(g_substep_grad_weights) {g_substep_grad_mask = (unsigned char *) malloc(nbytes_m);}
                if(g_substep_grad_mask && nbytes_d > 0) {g_substep_grad_maxdist = (MyFloat *) malloc(nbytes_d);}
                got = (g_substep_grad_weights != NULL && g_substep_grad_mask != NULL && (nbytes_d == 0 || g_substep_grad_maxdist != NULL)) ? 1 : 0;
#else
                got = (g_substep_grad_weights != NULL) ? 1 : 0;
#endif
            } else if(gizmo_device_has_room(req_bytes, 0.5)) {
                g_substep_grad_weights = (struct transport_grad_pair_weight *)
                    gizmo_gpu_alloc_device(nbytes_w, "transport_grad_weights");
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
                if(g_substep_grad_weights) {
                    g_substep_grad_mask = (unsigned char *) gizmo_gpu_alloc_device(nbytes_m, "transport_grad_mask");
                }
                if(g_substep_grad_mask && nbytes_d > 0) {
                    g_substep_grad_maxdist = (MyFloat *) gizmo_gpu_alloc_device(nbytes_d, "transport_grad_maxdist");
                }
                got = (g_substep_grad_weights != NULL && g_substep_grad_mask != NULL && (nbytes_d == 0 || g_substep_grad_maxdist != NULL)) ? 1 : 0;
#else
                got = (g_substep_grad_weights != NULL) ? 1 : 0;
#endif
            }
        }
        int all_got = 0;
        MPI_Allreduce(&got, &all_got, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if(all_got) {
            g_substep_grad_weight_pairs = n_pairs_later;
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
            g_substep_grad_maxdist_rows = (n_pairs_later > 0) ? n_rows_later : 0;
#endif
            if(!g_substep_run_on_host) {prior_cache_bytes += nbytes;}
        } else {
            if(g_substep_run_on_host) {
                if(g_substep_grad_weights) {free(g_substep_grad_weights); g_substep_grad_weights = NULL;}
                if(g_substep_grad_mask)    {free(g_substep_grad_mask);    g_substep_grad_mask = NULL;}
                if(g_substep_grad_maxdist) {free(g_substep_grad_maxdist); g_substep_grad_maxdist = NULL;}
            } else {
                if(g_substep_grad_weights) {gizmo_gpu_free_device(g_substep_grad_weights); g_substep_grad_weights = NULL;}
                if(g_substep_grad_mask)    {gizmo_gpu_free_device(g_substep_grad_mask);    g_substep_grad_mask = NULL;}
                if(g_substep_grad_maxdist) {gizmo_gpu_free_device(g_substep_grad_maxdist); g_substep_grad_maxdist = NULL;}
            }
        }
    }
#endif
    if(!g_substep_run_on_host) {
        const int n_slots = IMAX(NumPart, ghost_get_num_local() + ghost_get_num_ghosts());
        hydro_substep_dev_cache_acquire(n_slots, ghost_get_num_ghosts(), total_later_rows,
                                        gizmo_sym_num_active, gizmo_sym_neighbor_list.total_pairs,
                                        n_rows_later,
                                        gizmo_sym_active_indices,
                                        gizmo_sym_neighbor_list.offsets,
                                        gizmo_sym_neighbor_list.neighbors,
                                        n_pairs_later, prior_cache_bytes);
    }
}

/* Collective. The ghost pool could not be refreshed in place: re-import it and rebuild the shared
   list (charged to the topology), which also drops the stored pair caches. The rows keep their
   order (the list is rebuilt from gizmo_sym_active_indices), so per-cell levels stay valid. */
static void transport_substep_rebuild_topology(void)
{
    tsub_hbm_mirror_invalidate();
    g_substep_ghosts_compact_only = 0;
    g_transport_pair_starts.clear();
#if defined(TRANSPORT_SUBSTEP_COMPACT_GHOST_RESTORE) || defined(TRANSPORT_SUBCYCLE_CELL_LEVELS)
    transport_subcycle_gpu_finish_setup();
#endif
    /* Flush any GPU-resident HBM kick state into P/CellP BEFORE re-importing ghosts,
     * and poll collectively so a flush failure stops cleanly before exporting partial state. */
    if(!transport_substep_kick_hbm_flush_and_release(P, CellP)) {g_transport_substep_flush_failed = 1;}
    gizmo_exit_bad_stop_if_requested("transport_substep:after_kick_flush");
    const double gsl_safety = gizmo_ghost_safety_factor();
    gizmo_gradients_refresh_symlist(gsl_safety, gsl_safety, false, 0, NULL);
    transport_substep_cache_release();   /* the rebuilt list indexes different pairs */
    cpu_charge(CPU_TRANSPORT_TOPO, measure_time());   /* a rebuilt topology, not a refresh */
}

/* Collective safety net when transport_subcycle_reuse_kept_topology() used two-tier compact
 * ghost restore: if any rank takes a non-compact path (host dispatch, geom fallback, or
 * declined pack_first), refresh full ghost values before hydro_evaluate_gpu() executes.
 * Returns 1 if a full topology rebuild was required (caller must drop cached/direct flags). */
static int transport_substep_ensure_full_ghosts_if_needed(int need_full_local)
{
    if(NTask <= 1 || !g_substep_ghosts_compact_only) {return 0;}
    int any_need = 0;
    MPI_Allreduce(&need_full_local, &any_need, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(!any_need) {return 0;}
    g_substep_ghosts_compact_only = 0;
    if(ghost_refresh_values() != GHOST_REFRESH_OK) {
        transport_substep_rebuild_topology();
        return 1;
    }
    return 0;
}

#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
/* ===== PER-CELL SUB-STEP LEVELS (TRANSPORT_SUBCYCLE_PER_CELL_LEVELS) =====================================
   Each active gas cell updates once every k_i sub-steps (k_i a power of two), each update covering k_i
   sub-steps of its own hydro step (fewer at the end of the step). k_i follows from the smallest transport
   step of the cell and its neighbours in the shared list, and neighbouring active cells differ by at most a
   factor 2. The rows of the shared list are sorted by k_i, so the cells updating at sub-step s (s = 0: all)
   are the first transport_level_rows_at(s) rows, and every consumer of the list takes that prefix. A cell that
   does not update at s presents the values of its last update, as a hydro-inactive neighbour does. N is the
   step's number of sub-steps (run.cc, set before the hydro pass); the sub-steps at which no cell on any rank
   updates (those that are not multiples of the smallest k_i anywhere) are skipped. */
static std::vector<int> g_level_slot_stride;   /* k_i by particle slot (local and ghost) across the sub-step loop; zero otherwise */
static std::vector<int> g_level_touched_rows;
static int g_level_ghost_begin = 0, g_level_ghost_end = 0;
static int g_level_ghost_strides_valid = 0;    /* 1 iff g_level_slot_stride matches on owner & ghost for g_level_ghost_epoch */
static unsigned long long g_level_ghost_epoch = 0;
static struct transport_level_rows g_level_rows = {0, 1, {0}};
static int g_level_round_step = 1;
static unsigned int g_level_overlap_class_mask = 0u; /* bit c set iff global max active rows in classes <= c meets overlap threshold */
static constexpr int TSUB_OVERLAP_MIN_ROWS_PER_RANK = 8192;

static void transport_level_clear_strides(void)
{
    int *strides = g_level_slot_stride.data();
    const int *touched = g_level_touched_rows.data();
    const int n_rows = (int)g_level_touched_rows.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_rows))
#endif
    for(int aa = 0; aa < n_rows; aa++) {strides[touched[aa]] = 0;}
    if(g_level_ghost_end > g_level_ghost_begin) {
        std::fill(strides + g_level_ghost_begin, strides + g_level_ghost_end, 0);
    }
    g_level_touched_rows.clear();
    g_level_ghost_begin = g_level_ghost_end = 0;
    g_level_ghost_strides_valid = 0;
    g_level_overlap_class_mask = 0u;
    ghost_refresh_stride_plan_clear();
}

struct transport_level_ghost_filter_ctx {
    int s_a;   /* >= 0: include cells with stride > 0 && (s_a & (stride - 1)) == 0 */
    int s_b;   /* >= 0: OR (s_b & (stride - 1)) == 0; < 0: unused */
};

static int transport_level_ghost_filter(int slot, const void *vctx)
{
    const struct transport_level_ghost_filter_ctx *ctx = (const struct transport_level_ghost_filter_ctx *)vctx;
    const int stride = (slot >= 0 && slot < (int)g_level_slot_stride.size()) ? g_level_slot_stride[slot] : 0;
    if(stride <= 0) {return 0;}
    if((ctx->s_a & (stride - 1)) == 0) {return 1;}
    if(ctx->s_b >= 0 && (ctx->s_b & (stride - 1)) == 0) {return 1;}
    return 0;
}

int transport_subcycle_round_step(void) {return g_level_round_step;}
static int transport_subcycle_last_round(int transport_sub) {return transport_sub + g_level_round_step >= All.Transport_Subcycle_N;}

static int transport_level_floor_log2(int k) {int l = 0; while(k > 1) {k >>= 1; l++;} return l;}

/* Shared stride-plan class index for the cells that updated on producing round s
 * (s == 0: all classes; s > 0: floor_log2(s & -s)). Used identically by both the
 * synchronous refresh and the single-stream boundary-first overlap. */
static inline int transport_level_stride_class_for_round(int s)
{
    return (s <= 0) ? (g_level_rows.n_classes - 1) : transport_level_floor_log2(s & (-s));
}

static int transport_level_overlap_class(int transport_sub)
{
#if defined(TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE) && !defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS)
    if(!transport_subcycle_last_round(transport_sub) && NTask > 1 && g_level_ghost_strides_valid
       && ghost_provenance_epoch() == g_level_ghost_epoch
       && transport_substep_ghost_record_bytes() == TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE_BYTES) {
        const int c = transport_level_stride_class_for_round(transport_sub);
        const int c_chk = (c >= g_level_rows.n_classes) ? (g_level_rows.n_classes - 1) : c;
        if(c_chk >= 0 && c_chk < TRANSPORT_LEVEL_MAX_CLASSES && (g_level_overlap_class_mask & (1u << c_chk))) {
            return c;
        }
    }
#else
    (void)transport_sub;
#endif
    return -1;
}

/* the number of rows updating at sub-step s: every row at s = 0, else the rows with k_i <= the largest power of two dividing s */
static int transport_level_rows_at(int transport_sub)
{
    if(g_level_rows.n_classes <= 0 || transport_sub <= 0) {return gizmo_sym_num_active;}
    const int c = transport_level_floor_log2(transport_sub & (-transport_sub));
    return (c < g_level_rows.n_classes) ? g_level_rows.row_end[c] : gizmo_sym_num_active;
}

/* the row table for sub-step s (how many sub-steps each row's update covers) */
static struct transport_level_rows transport_level_rows_for(int transport_sub)
{
    struct transport_level_rows rows = g_level_rows;
    rows.sub_steps_left = All.Transport_Subcycle_N - transport_sub;
    return rows;
}

/* Stable stride-class permutation. Keep logical pair indices contiguous for
 * prefix-sized geometry/signal caches while resolving each row's physical
 * start separately. The external gradient CSR requires contiguous rows. */
static void transport_level_sort_rows(int n_classes, int *row_order,
                                      const int *old_active, int64_t *old_offsets,
                                      int *gradient_neighbors)
{
    const int n_rows = gizmo_sym_num_active;
    int n_class[TRANSPORT_LEVEL_MAX_CLASSES] = {0};
    int nblk = 1;
    const int row_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_rows);
#ifdef _OPENMP
    if(row_threaded) {nblk = omp_get_max_threads();}
#endif
    if(nblk < 1) {nblk = 1;}
    if(nblk > 128) {nblk = 128;}

    int blk_class[128][TRANSPORT_LEVEL_MAX_CLASSES];
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nblk) if(row_threaded && nblk > 1)
#endif
    for(int blk = 0; blk < nblk; blk++) {
        int local_cnt[TRANSPORT_LEVEL_MAX_CLASSES] = {0};
        const int lo = (int)((long long)n_rows * blk / nblk);
        const int hi = (int)((long long)n_rows * (blk + 1) / nblk);
        for(int aa = lo; aa < hi; aa++) {
            local_cnt[transport_level_floor_log2(g_level_slot_stride[gizmo_sym_active_indices[aa]])]++;
        }
        for(int c = 0; c < n_classes; c++) {blk_class[blk][c] = local_cnt[c];}
    }
    for(int blk = 0; blk < nblk; blk++) {
        for(int c = 0; c < n_classes; c++) {n_class[c] += blk_class[blk][c];}
    }

    int first_of_class[TRANSPORT_LEVEL_MAX_CLASSES], sum = 0, n_occupied = 0;
    for(int c = 0; c < n_classes; c++) {first_of_class[c] = sum; sum += n_class[c]; g_level_rows.row_end[c] = sum; if(n_class[c] > 0) {n_occupied++;}}
    g_level_rows.n_classes = n_classes;
    if(n_occupied <= 1) {return;}   /* one class: already in order */

    /* Each block owns disjoint positions and preserves its canonical row order. */
    for(int c = 0; c < n_classes; c++) {
        int cur = first_of_class[c];
        for(int blk = 0; blk < nblk; blk++) {
            const int cnt = blk_class[blk][c];
            blk_class[blk][c] = cur;
            cur += cnt;
        }
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nblk) if(row_threaded && nblk > 1)
#endif
    for(int blk = 0; blk < nblk; blk++) {
        int cur[TRANSPORT_LEVEL_MAX_CLASSES];
        for(int c = 0; c < n_classes; c++) {cur[c] = blk_class[blk][c];}
        const int lo = (int)((long long)n_rows * blk / nblk);
        const int hi = (int)((long long)n_rows * (blk + 1) / nblk);
        for(int aa = lo; aa < hi; aa++) {
            const int c = transport_level_floor_log2(g_level_slot_stride[gizmo_sym_active_indices[aa]]);
            row_order[cur[c]++] = aa;
        }
    }

    int64_t *offsets = gizmo_sym_neighbor_list.offsets;
    int *neighbors = gizmo_sym_neighbor_list.neighbors;
    memcpy(old_offsets, offsets, ((size_t)n_rows + 1) * sizeof(int64_t));
    int64_t block_pairs[129] = {};
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nblk) if(row_threaded && nblk > 1)
#endif
    for(int blk = 0; blk < nblk; blk++) {
        const int lo = (int)((long long)n_rows * blk / nblk);
        const int hi = (int)((long long)n_rows * (blk + 1) / nblk);
        int64_t sum = 0;
        for(int r = lo; r < hi; r++) {
            const int aa = row_order[r];
            sum += old_offsets[aa + 1] - old_offsets[aa];
        }
        block_pairs[blk + 1] = sum;
    }
    for(int blk = 1; blk <= nblk; blk++) {block_pairs[blk] += block_pairs[blk - 1];}
    offsets[0] = 0;
    int64_t *pair_starts = g_transport_pair_starts.empty() ? nullptr : g_transport_pair_starts.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nblk) if(row_threaded && nblk > 1)
#endif
    for(int blk = 0; blk < nblk; blk++) {
        const int lo = (int)((long long)n_rows * blk / nblk);
        const int hi = (int)((long long)n_rows * (blk + 1) / nblk);
        int64_t cur = block_pairs[blk];
        for(int r = lo; r < hi; r++) {
            const int aa = row_order[r];
            const int64_t begin = old_offsets[aa], len = old_offsets[aa + 1] - begin;
            gizmo_sym_active_indices[r] = old_active[aa];
            if(pair_starts) {pair_starts[r] = begin;}
            if(gradient_neighbors && len > 0) {
                memcpy(gradient_neighbors + cur, neighbors + begin, (size_t)len * sizeof(int));
            }
            cur += len;
            offsets[r + 1] = cur;
        }
    }
    if(gradient_neighbors) {
        memcpy(neighbors, gradient_neighbors, (size_t)offsets[n_rows] * sizeof(int));
    }
}

/* ghost records: a cell's transport step, and its stride */
static size_t transport_level_tdt_bytes(void) {return sizeof(CellP[0].Transport_Dt_Subcycle);}
static void transport_level_tdt_pack(int index, char *dst)
{
    if(P[index].Type != 0 || index >= N_gas) {memset(dst, 0, transport_level_tdt_bytes()); return;}
    memcpy(dst, &CellP[index].Transport_Dt_Subcycle, transport_level_tdt_bytes());
}
static void transport_level_tdt_unpack(int index, const char *src)
{
    if(P[index].Type != 0) {return;}
    memcpy(&CellP[index].Transport_Dt_Subcycle, src, transport_level_tdt_bytes());
}
static void transport_level_stride_pack(int index, char *dst)
{
    int k = (index >= 0 && index < (int)g_level_slot_stride.size()) ? g_level_slot_stride[index] : 0;
    memcpy(dst, &k, sizeof(int));
}
static void transport_level_stride_unpack(int index, const char *src)
{
    int k; memcpy(&k, src, sizeof(int));
    if(index >= 0 && index < (int)g_level_slot_stride.size()) {g_level_slot_stride[index] = k;}
}

/* Collective: send one record to the ghosts. Returns 0 if the pool had to be re-imported (whole cells: the
   transport steps travel with them; the strides do not). */
static int transport_level_ghost_send(const struct ghost_compact_record *rec)
{
    if(NTask == 1) {return 1;}
    if(ghost_corridor_plan_is_valid() && ghost_corridor_plan_run(rec, GHOST_CORRIDOR_ALL_GAS)) {return 1;}
    if(rec->prepare_host_pack) {
        /* The compact fallback can use GPU-direct once its host fallback
         * is safe. The generic exchange otherwise treats this as host-only. */
        rec->prepare_host_pack();
        struct ghost_compact_record ready = *rec;
        ready.prepare_host_pack = nullptr;
        if(ghost_refresh_values_compact(&ready) == GHOST_REFRESH_OK) {return 1;}
    } else if(ghost_refresh_values_compact(rec) == GHOST_REFRESH_OK) {
        return 1;
    }
    transport_substep_rebuild_topology();
    return 0;
}

/* The per-slot strides cover every local and ghost slot (the pool may have been re-imported by a ghost send) */
static void transport_level_fit_slots(void)
{
    const int n_slots = IMAX(NumPart, ghost_get_num_local() + ghost_get_num_ghosts());
    if((int)g_level_slot_stride.size() < n_slots) {g_level_slot_stride.resize((size_t)n_slots, 0);}
}

/* The transport step of active gas cell i (step dt_i), from the values after the source injection that follows the timestep
   pass: the step recorded then, or, where none was recorded (it exceeded the cell's step, or the cell carried no CR /
   radiation energy then), the step the timestep pass would record from the values now (same formulas and conditions). */
static double transport_level_own_step(int i, double dt_i)
{
    double tdt = CellP[i].Transport_Dt_Subcycle;
    if(tdt > 0 && tdt < dt_i) {return tdt;}
    double L_particle = P[i].Get_Particle_Size(), tdt_now = MAX_REAL_NUMBER;
#if defined(COSMIC_RAY_FLUID) && !defined(SUPER_TIMESTEP_DIFFUSION)   /* with super-timestepping the timestep pass records no CR transport step */
    for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
        if(Get_Gas_CosmicRayPressure(i, k, CellP) > 1.0e-20 && CellP[i].CosmicRayEnergy[k] > 0) {tdt_now = DMIN(tdt_now, cosmic_ray_transport_dt(i, k, L_particle));}
    }
#endif
#ifdef RADTRANSFER
    double dt_courant = gas_courant_dt(i, L_particle), dt_superstep = MAX_REAL_NUMBER;
    tdt_now = DMIN(tdt_now, radiation_transport_dt(i, dt_i, L_particle, 0.5 * CellP[i].MaxSignalVel, diffusion_timestep_prefactor(), &dt_courant, &dt_superstep));
#endif
    return tdt_now;
}

/* Collective. Per active cell: its transport step (own and neighbours'), the sub-steps it needs (at most N), its stride, the
   2:1 smoothing over the list, the rows sorted by stride, and the smallest stride on any rank. Work O(rows + their pairs + ghosts). */
static void transport_level_assign(void)
{
    transport_level_clear_strides();
    g_level_rows.n_classes = 0; g_level_round_step = 1;
    if(!gizmo_sym_any_active_global) {return;}   /* no active gas anywhere (the same on every rank) */
    const int n_rows = gizmo_sym_num_active;
    transport_level_fit_slots();

    const int64_t n_pairs = gizmo_sym_neighbor_list.total_pairs;
    int gpu_levels = transport_level_gpu_begin(gizmo_sym_active_indices,
        gizmo_sym_neighbor_list.offsets, gizmo_sym_neighbor_list.neighbors, n_rows, n_pairs,
        IMAX(NumPart, ghost_get_num_local() + ghost_get_num_ghosts()));
    std::vector<double> own_step, hydro_dt;
    if(!gpu_levels) {
        own_step.resize((size_t)n_rows);
        hydro_dt.resize((size_t)n_rows);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_rows))
#endif
        for(int aa = 0; aa < n_rows; aa++) {
            const int i = gizmo_sym_active_indices[aa];
            hydro_dt[aa] = get_particle_timestep_in_physical(i, P);
            own_step[aa] = transport_level_own_step(i, hydro_dt[aa]);
            CellP[i].Transport_Dt_Subcycle = own_step[aa];
        }
    }
    if(NTask > 1 && !ghost_corridor_plan_is_valid()) {(void)ghost_corridor_plan_build(64);}
    static struct ghost_compact_record tdt_record = {
        transport_level_tdt_bytes(), transport_level_tdt_pack, transport_level_tdt_unpack,
        NULL, transport_subcycle_gpu_finish_setup,
        transport_level_tdt_pack_device, transport_level_tdt_unpack_device
    };
    const int same_topology = transport_level_ghost_send(&tdt_record);
    transport_level_fit_slots();

    std::vector<int> need;
    int need_max_local = 1;
    int need_failed = 0;
    if(gpu_levels && same_topology) {
        need_failed = !transport_level_gpu_needs(TRANSPORT_SUBCYCLE, &need_max_local);
    } else {
        transport_subcycle_gpu_finish_setup();
        if(gpu_levels) {
            /* Reimport replaced the CSR, while the original double-precision
             * own/hydro steps still belong to the same local rows. */
            own_step.resize((size_t)n_rows);
            hydro_dt.resize((size_t)n_rows);
            need_failed = !transport_level_gpu_copy_steps(hydro_dt.data(), own_step.data());
            transport_level_gpu_end(nullptr, 0);
            gpu_levels = 0;
        }
        need.resize((size_t)n_rows);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max:need_max_local) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_rows))
#endif
        for(int aa = 0; aa < n_rows; aa++) {
            double tdt = own_step[aa];
            for(int64_t q = gizmo_sym_neighbor_list.offsets[aa]; q < gizmo_sym_neighbor_list.offsets[aa + 1]; q++) {
                const int j = gizmo_sym_neighbor_list.neighbors[q];
                if(P[j].Type == 0 && CellP[j].Transport_Dt_Subcycle > 0) {
                    tdt = DMIN(tdt, CellP[j].Transport_Dt_Subcycle);
                }
            }
            need[aa] = transport_subcycle_need(hydro_dt[aa], tdt, TRANSPORT_SUBCYCLE);
            if(need[aa] > need_max_local) {need_max_local = need[aa];}
        }
    }
    int touched_oom = 0;
    try {g_level_touched_rows.resize((size_t)n_rows);}
    catch(const std::bad_alloc &) {touched_oom = 1;}
    int need_in[3] = {need_max_local, need_failed || gizmo_controlled_stop_local_reason() != nullptr, touched_oom};
    int need_out[3] = {1, 0, 0};
    MPI_Allreduce(need_in, need_out, 3, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(need_out[1]) {
        g_level_touched_rows.clear();
        transport_level_gpu_end(nullptr, 0);
        return;
    }
    const int need_max = need_out[0];
    if(need_max > All.Transport_Subcycle_N) {
        if(ThisTask == 0) {printf("Transport subcycling: %d sub-steps (raised from %d by a cell's need after source injection)\n", need_max, All.Transport_Subcycle_N);}
        All.Transport_Subcycle_N = need_max; All.Transport_Subcycle_dt_fraction = 1.0 / (double)need_max;
    }
    const int n_sub = All.Transport_Subcycle_N;
    bool keep_gpu_csr = !hydro_substep_use_host_omp(n_rows, n_pairs);
    if(n_sub <= 1 || need_out[2]) {
        g_level_touched_rows.clear();
        transport_level_gpu_end(keep_gpu_csr ? gizmo_sym_neighbor_list.neighbors : nullptr, n_pairs);
        if(need_out[2] && n_sub > 1 && ThisTask == 0) {
            printf("Transport sub-step levels: touched-row scratch OOM; every cell takes every sub-step this step\n");
        }
        return;
    }
    int sentinel = 1, n_classes = 1; while(sentinel < n_sub && n_classes < TRANSPORT_LEVEL_MAX_CLASSES) {sentinel <<= 1; n_classes++;}   /* a cell needing one update takes it at s = 0 only */
    if(n_rows > 0) {
        std::copy_n(gizmo_sym_active_indices, n_rows, g_level_touched_rows.data());
    }
    g_level_ghost_begin = ghost_get_num_local();
    g_level_ghost_end = g_level_ghost_begin + ghost_get_num_ghosts();
    const int *send_slots = ghost_get_send_home_idx(nullptr);
    if(gpu_levels) {
        if(transport_level_gpu_init_strides(n_sub, sentinel, n_classes - 1)) {
            (void)transport_level_gpu_export_strides(send_slots, g_level_slot_stride.data(), false);
        }
    } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_rows))
#endif
        for(int aa = 0; aa < n_rows; aa++) {
            int stride = sentinel;
            if(need[aa] > 1) {stride = 1; while(2LL * stride * need[aa] <= n_sub) {stride <<= 1;}}
            g_level_slot_stride[gizmo_sym_active_indices[aa]] = stride;
        }
    }

    /* 2:1 smoothing: a row's stride at most twice the smallest stride among its active neighbours, to convergence.
       Because the 2:1 contraction is monotone decreasing on powers of two, converging locally via race-free Jacobi
       sweeps before each MPI ghost round reaches the exact same unique greatest fixed point in fewer MPI rounds.
       Non-throwing malloc falls back seamlessly to in-place Gauss-Seidel on this rank if memory is tight, keeping
       every rank in lockstep on the collective below. */
    static struct ghost_compact_record stride_record = {sizeof(int), transport_level_stride_pack, transport_level_stride_unpack};
    int strides_ok = transport_level_ghost_send(&stride_record), converged = 0;
    int *next_stride = (!gpu_levels && n_rows > 0) ? (int *)malloc((size_t)n_rows * sizeof(int)) : NULL;
    for(int pass = 0; pass < 32 && strides_ok; pass++) {
        int changed = 0;
        const int stride_len = (int)g_level_slot_stride.size();
        const int *stride_ro = g_level_slot_stride.data();
        int *stride_rw = g_level_slot_stride.data();
        const int *act_p = gizmo_sym_active_indices;
        const int64_t *off_p = gizmo_sym_neighbor_list.offsets;
        const int *ngb_p = gizmo_sym_neighbor_list.neighbors;
        if(gpu_levels) {
            (void)transport_level_gpu_smooth(stride_rw, send_slots, &changed);
        } else if(next_stride != NULL) {
            for(int local_iter = 0; local_iter < 32; local_iter++) {
                int local_changed = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:local_changed) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_rows))
#endif
                for(int aa = 0; aa < n_rows; aa++) {
                    const int i = act_p[aa];
                    const int cur = stride_ro[i];
                    int stride = cur;
                    for(int64_t q = off_p[aa]; q < off_p[aa + 1]; q++) {
                        const int j = ngb_p[q];
                        const int k_j = (j >= 0 && j < stride_len) ? stride_ro[j] : 0;
                        if(k_j > 0 && stride > 2LL * k_j) {stride = 2 * k_j;}
                    }
                    next_stride[aa] = stride;
                    if(stride != cur) {local_changed |= 1;}
                }
                if(!local_changed) {break;}
                changed = 1;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_rows))
#endif
                for(int aa = 0; aa < n_rows; aa++) {stride_rw[act_p[aa]] = next_stride[aa];}
            }
        } else {
            for(int local_iter = 0; local_iter < 32; local_iter++) {
                int local_changed = 0;
                for(int aa = 0; aa < n_rows; aa++) {
                    const int i = act_p[aa];
                    int stride = stride_rw[i];
                    for(int64_t q = off_p[aa]; q < off_p[aa + 1]; q++) {
                        const int j = ngb_p[q];
                        const int k_j = (j >= 0 && j < stride_len) ? stride_rw[j] : 0;
                        if(k_j > 0 && stride > 2LL * k_j) {stride = 2 * k_j;}
                    }
                    if(stride != stride_rw[i]) {stride_rw[i] = stride; local_changed = 1;}
                }
                if(!local_changed) {break;}
                changed = 1;
            }
        }
        int smooth_in[2] = {changed, gizmo_controlled_stop_local_reason() != nullptr};
        int smooth_out[2] = {};
        MPI_Allreduce(smooth_in, smooth_out, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(smooth_out[1]) {
            free(next_stride);
            transport_level_gpu_end(nullptr, 0);
            transport_level_clear_strides();
            return;
        }
        if(!smooth_out[0]) {converged = 1; break;}
        strides_ok = transport_level_ghost_send(&stride_record);
        transport_level_fit_slots();
    }
    free(next_stride);
    int stride_download_ok = 1;
    if(gpu_levels && strides_ok && converged) {
        stride_download_ok = transport_level_gpu_export_strides(gizmo_sym_active_indices,
                                                               g_level_slot_stride.data(), true);
    }
    int sort_alloc_ok = stride_download_ok;
    int k_min_local = sentinel;
    const int n_rows_now = gizmo_sym_num_active;
    std::vector<int> row_order;
    std::vector<int64_t> old_offsets;
    int *gradient_neighbors = nullptr;
    int class_counts[TRANSPORT_LEVEL_MAX_CLASSES] = {0};
    if(strides_ok && converged && stride_download_ok) {
        unsigned int class_mask = 0;
#ifdef _OPENMP
        if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_rows_now)) {
#pragma omp parallel
            {
                int k_min_t = sentinel;
                unsigned int mask_t = 0;
                int lc[TRANSPORT_LEVEL_MAX_CLASSES] = {0};
#pragma omp for schedule(static) nowait
                for(int aa = 0; aa < n_rows_now; aa++) {
                    const int ks = g_level_slot_stride[gizmo_sym_active_indices[aa]];
                    if(ks < k_min_t) {k_min_t = ks;}
                    int c = transport_level_floor_log2(ks);
                    if(c >= n_classes) {c = n_classes - 1;}
                    mask_t |= 1u << c;
                    lc[c]++;
                }
#pragma omp critical
                {
                    if(k_min_t < k_min_local) {k_min_local = k_min_t;}
                    class_mask |= mask_t;
                    for(int c = 0; c < n_classes; c++) {class_counts[c] += lc[c];}
                }
            }
        } else
#endif
        {
            for(int aa = 0; aa < n_rows_now; aa++) {
                const int ks = g_level_slot_stride[gizmo_sym_active_indices[aa]];
                if(ks < k_min_local) {k_min_local = ks;}
                int c = transport_level_floor_log2(ks);
                if(c >= n_classes) {c = n_classes - 1;}
                class_mask |= 1u << c;
                class_counts[c]++;
            }
        }
        if((class_mask & (class_mask - 1u)) != 0u) {
            try {
                row_order.resize((size_t)n_rows_now);
                old_offsets.resize((size_t)n_rows_now + 1);
#if defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS) && !defined(TRANSPORT_GRADIENTS_DIRECT_FASTPATH)
                /* The external gradient consumer still accepts a contiguous CSR. */
                keep_gpu_csr = false;
                const size_t n_pairs = (size_t)gizmo_sym_neighbor_list.total_pairs;
                if(n_pairs > 0) {
                    if(n_pairs <= g_level_gradient_neighbors_cap) {
                        gradient_neighbors = g_level_gradient_neighbors;
                    } else {
                        const size_t bytes = n_pairs * sizeof(int);
                        gradient_neighbors = (int *)malloc(bytes);
                        if(gradient_neighbors && bytes <= GIZMO_LEVEL_SORT_RETAIN_CAP_BYTES) {
                            free(g_level_gradient_neighbors);
                            g_level_gradient_neighbors = gradient_neighbors;
                            g_level_gradient_neighbors_cap = n_pairs;
                        }
                    }
                    sort_alloc_ok = (gradient_neighbors != nullptr);
                }
#else
                g_transport_pair_starts.resize((size_t)n_rows_now);
#endif
            } catch(const std::bad_alloc &) {sort_alloc_ok = 0;}
        }
    }
    /* Piggyback negated cumulative row counts per stride class onto the existing MPI_MIN
     * collective (zero extra collectives) so every rank agrees on which classes carry
     * enough interior work to justify two-phase boundary-first overlap. */
    int min_in[2 + TRANSPORT_LEVEL_MAX_CLASSES];
    int min_out[2 + TRANSPORT_LEVEL_MAX_CLASSES];
    min_in[0] = k_min_local;
    min_in[1] = sort_alloc_ok;
    {
        int cum = 0;
        for(int c = 0; c < n_classes; c++) {
            cum += class_counts[c];
            min_in[2 + c] = -cum;
        }
    }
    min_out[0] = sentinel;
    min_out[1] = 1;
    for(int c = 0; c < n_classes; c++) {min_out[2 + c] = 0;}
    MPI_Allreduce(min_in, min_out, 2 + n_classes, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    const int all_sort_ok = min_out[1];
    if(!strides_ok || !converged || !all_sort_ok) {   /* pool re-imported, no convergence, or sort OOM (agreed globally): every cell updates on every sub-step */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_rows_now))
#endif
        for(int aa = 0; aa < n_rows_now; aa++) {g_level_slot_stride[gizmo_sym_active_indices[aa]] = 1;}
        n_classes = 1;
        g_level_round_step = 1;
        if(ThisTask == 0) {
            printf("Transport sub-step levels: %s; every cell takes every sub-step this step\n",
                   !strides_ok ? "ghost pool re-imported" : (!converged ? "smoothing did not converge" : "row-sort scratch OOM"));
        }
        g_transport_pair_starts.clear();
        transport_level_sort_rows(1, nullptr, nullptr, nullptr, nullptr);
        transport_level_clear_strides();
    } else {
        g_level_round_step = min_out[0];
        transport_level_sort_rows(n_classes, row_order.data(), g_level_touched_rows.data(), old_offsets.data(), gradient_neighbors);
        unsigned int ov_mask = 0u;
        for(int c = 0; c < n_classes; c++) {
            const int global_max_rows = -min_out[2 + c];
            if(global_max_rows >= TSUB_OVERLAP_MIN_ROWS_PER_RANK) {ov_mask |= (1u << c);}
        }
        g_level_overlap_class_mask = ov_mask;
        g_level_ghost_strides_valid = 1;
        g_level_ghost_epoch = ghost_provenance_epoch();
        if(NTask > 1) {
            size_t max_rb = transport_substep_ghost_record_bytes();
#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
            const size_t grad_rb = transport_gradient_ghost_record_bytes();
            if(grad_rb > max_rb) {max_rb = grad_rb;}
#endif
            if(max_rb > 0) {
                ghost_refresh_stride_plan_build(g_level_slot_stride.data(), (int)g_level_slot_stride.size(),
                                                n_classes, max_rb);
            }
        }
    }
    transport_level_gpu_end(keep_gpu_csr && strides_ok && !gradient_neighbors ? gizmo_sym_neighbor_list.neighbors : nullptr, n_pairs);
#if defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS) && !defined(TRANSPORT_GRADIENTS_DIRECT_FASTPATH)
    if(gradient_neighbors != g_level_gradient_neighbors) {free(gradient_neighbors);}
#endif
}
#endif /* TRANSPORT_SUBCYCLE_CELL_LEVELS */
#ifndef TRANSPORT_SUBCYCLE_CELL_LEVELS
int transport_subcycle_round_step(void) {return 1;}
static int transport_subcycle_last_round(int transport_sub) {return transport_sub == All.Transport_Subcycle_N - 1;}
#endif

/* Exact upper bound on rows that will execute in any later sub-step (s > 0) of
 * the current step, clamped to [0, gizmo_sym_num_active], plus the exact sum of
 * later-round row evaluations in *total_rows_out (when non-null). */
static int transport_substep_later_row_limit(long long *total_rows_out)
{
    const int n_act = gizmo_sym_num_active;
    if(total_rows_out) {*total_rows_out = 0;}
    if(n_act <= 0 || All.Transport_Subcycle_N <= 1) {return 0;}
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    const int step = (g_level_round_step > 0) ? g_level_round_step : 1;
    int max_rows = 0;
    long long sum_rows = 0;
    for(int s = step; s < All.Transport_Subcycle_N; s += step) {
        int r = transport_level_rows_at(s);
        if(r < 0) {r = 0;}
        if(r > n_act) {r = n_act;}
        if(r > max_rows) {max_rows = r;}
        sum_rows += (long long)r;
    }
    if(total_rows_out) {*total_rows_out = sum_rows;}
    return max_rows;
#else
    if(total_rows_out) {*total_rows_out = (long long)n_act * (long long)(All.Transport_Subcycle_N - 1);}
    return n_act;
#endif
}

/* ===== PUBLIC ENTRY POINT ===== */
void transport_subcycle_exchange_fluxes(int transport_sub)
{
    cpu_charge(CPU_MISC, measure_time());
    /* The previous sub-step's kick moved the owners' transported fields; the
       topology is unchanged (nothing drifts inside the loop), so bring the ghost
       copies current in place. If the pool cannot be refreshed, rebuild it and
       the shared CSR collectively rather than flux against stale values. */
    /* Every sub-step is a first one unless the later ones can reuse its Riemann solve; with
       MFM+GALSF that needs the stored pair signal speeds of the current list. */
    int substep_mode = HYDRO_PAIR_SUBSTEP_FIRST, later_ok = 0;
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    /* the cells updating at this sub-step; the gradient refresh also covers the cells that updated at the previous one */
    const int n_rows_now = transport_level_rows_at(transport_sub);
    const int n_rows_grad = (transport_sub == 0) ? n_rows_now : IMAX(n_rows_now, transport_level_rows_at(transport_sub - g_level_round_step));
    const struct transport_level_rows levels_now = transport_level_rows_for(transport_sub);
#else
    const int n_rows_now = gizmo_sym_num_active, n_rows_grad = gizmo_sym_num_active;
    const struct transport_level_rows levels_now = {0, 1, {0}};
#endif
#ifdef HYDRO_PAIR_SUBSTEP_REUSES_RIEMANN
    later_ok = 1;
#endif
    if(transport_sub == 0) {g_transport_substep_flush_failed = 0;}
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
    static struct ghost_compact_record transport_record = {
        transport_substep_ghost_record_bytes(),
        transport_substep_ghost_pack,
        transport_substep_ghost_unpack,
        transport_substep_ghost_unpack_batch,
        transport_substep_kick_hbm_ensure_host_export,
        transport_substep_ghost_pack_device,
        transport_substep_ghost_unpack_device
    };
#else
    static struct ghost_compact_record transport_record = {
        transport_substep_ghost_record_bytes(),
        transport_substep_ghost_pack,
        transport_substep_ghost_unpack,
        NULL,
#ifdef TRANSPORT_SUBSTEP_KICK_COMPACT_HBM
        transport_substep_kick_hbm_ensure_host_export,
#else
        NULL,
#endif
        transport_substep_generic_pack_device_guarded,
        transport_substep_generic_unpack_device_guarded
    };
#endif
    /* Always complete any overlapped GPU-direct ghost exchange launched by the previous
     * round's kick BEFORE any stop/flush/release branch so in-flight MPI requests are
     * drained exactly once and received wire payloads unpack into g_substep_dev_cells. */
    int async_ghost_completed = 0;
    if(ghost_refresh_stride_plan_has_pending_async()) {
        const double t_async_ov0 = my_second();
        async_ghost_completed = ghost_refresh_stride_plan_finish_async(&transport_record);
        /* Credit the overlapped GPU interior flux+kick window executed concurrently with
         * async ghost exchange so the adaptive placement timer does not undercount GPU work. */
        if(async_ghost_completed && !g_substep_run_on_host) {
            gizmo_particle_storage_note_consumer_time(1, timediff(t_async_ov0, my_second()));
        }
    }
    if(gizmo_controlled_stop_local_reason() != NULL) {g_transport_substep_flush_failed = 1;}
    if(transport_sub == 0) {transport_substep_cache_acquire();}
    if(transport_sub == 0) {cpu_charge(CPU_TRANSPORT_FLUX1, measure_time());}   /* the pair signal-speed store the later sub-steps read */
    int refreshed = GHOST_REFRESH_OK;
    if(transport_sub > 0 && NTask > 1 && !async_ghost_completed) {
        if(transport_record.bytes > 0) {
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
            if(g_level_ghost_strides_valid && ghost_provenance_epoch() == g_level_ghost_epoch) {
                const int s_prev = transport_sub - g_level_round_step;
                const int c_max = transport_level_stride_class_for_round(s_prev);
                if(ghost_refresh_stride_plan_run(&transport_record, c_max)) {
                    refreshed = GHOST_REFRESH_OK;
                } else {
                    if(!hydro_substep_dev_cache_flush_ghosts_to_host(CellP, ghost_get_num_local(), ghost_get_num_ghosts())) {g_transport_substep_flush_failed = 1;}
                    const struct transport_level_ghost_filter_ctx fctx = {s_prev, -1};
                    refreshed = ghost_refresh_values_compact_filtered(&transport_record, transport_level_ghost_filter, &fctx);
                }
            } else {
                if(!hydro_substep_dev_cache_flush_ghosts_to_host(CellP, ghost_get_num_local(), ghost_get_num_ghosts())) {g_transport_substep_flush_failed = 1;}
                refreshed = ghost_refresh_values_compact(&transport_record);
            }
#else
            if(!hydro_substep_dev_cache_flush_ghosts_to_host(CellP, ghost_get_num_local(), ghost_get_num_ghosts())) {g_transport_substep_flush_failed = 1;}
            refreshed = ghost_refresh_values_compact(&transport_record);
#endif
        }   /* nothing to carry: nothing to refresh */
    }
    if(gizmo_controlled_stop_local_reason() != NULL) {g_transport_substep_flush_failed = 1;}
    if(refreshed != GHOST_REFRESH_OK) {
        cpu_charge(CPU_TRANSPORT_GHOST, measure_time());
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
        transport_level_clear_strides();
#endif
        transport_substep_rebuild_topology();
        later_ok = 0;
    }
    cpu_charge(CPU_TRANSPORT_GHOST, measure_time());
#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
    /* Gradients from the values this sub-step starts from (sub-step 0: the main pass's are stale by
       the source injection and chemistry since), then what the neighbours read of them to the ghosts. */
    if(!g_transport_substep_flush_failed) {
        hydro_transport_gradients_refresh(n_rows_grad, transport_sub,
                                          g_substep_grad_weights, g_substep_grad_weight_pairs,
                                          g_substep_run_on_host,
                                          g_substep_grad_mask, g_substep_grad_maxdist,
                                          g_substep_grad_maxdist_rows);
        tsub_hbm_mirror_mark_dirty_list(gizmo_sym_active_indices, n_rows_grad);
        if(gizmo_controlled_stop_local_reason() != NULL) {g_transport_substep_flush_failed = 1;}
    }
    if(transport_subcycle_last_round(transport_sub)) {hydro_transport_gradients_release();}
    cpu_charge((transport_sub == 0) ? CPU_TRANSPORT_FLUX1 : CPU_TRANSPORT_FLUXN, measure_time());   /* part of the sub-step's flux evaluation */
    if(NTask > 1 && gizmo_sym_any_active_global) {   /* the same on every rank: the refresh is collective */
        static struct ghost_compact_record gradient_record = {
            transport_gradient_ghost_record_bytes(),
            transport_gradient_ghost_pack,
            transport_gradient_ghost_unpack,
            NULL,
            NULL,
            transport_gradient_pack_device_guarded,
            transport_gradient_unpack_device_guarded
        };
        if(gradient_record.bytes > 0) {
            int grad_refreshed = GHOST_REFRESH_OK;
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
            if(g_level_ghost_strides_valid && ghost_provenance_epoch() == g_level_ghost_epoch) {
                const int s_prev = (transport_sub > 0) ? (transport_sub - g_level_round_step) : -1;
                const int c_a = (transport_sub <= 0) ? (g_level_rows.n_classes - 1)
                                                     : transport_level_floor_log2(transport_sub & (-transport_sub));
                const int c_b = (s_prev < 0) ? -1
                              : ((s_prev == 0) ? (g_level_rows.n_classes - 1)
                                               : transport_level_floor_log2(s_prev & (-s_prev)));
                const int c_max = (c_a > c_b) ? c_a : c_b;
                if(ghost_refresh_stride_plan_run(&gradient_record, c_max)) {
                    grad_refreshed = GHOST_REFRESH_OK;
                } else {
                    const struct transport_level_ghost_filter_ctx fctx = {transport_sub, s_prev};
                    grad_refreshed = ghost_refresh_values_compact_filtered(&gradient_record, transport_level_ghost_filter, &fctx);
                }
            } else {
                grad_refreshed = ghost_refresh_values_compact(&gradient_record);
            }
#else
            grad_refreshed = ghost_refresh_values_compact(&gradient_record);
#endif
            if(grad_refreshed != GHOST_REFRESH_OK) {
                cpu_charge(CPU_TRANSPORT_GHOST, measure_time());
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
                transport_level_clear_strides();
#endif
                transport_substep_rebuild_topology();   /* re-imports whole cells, refreshed gradients with them */
                later_ok = 0;
            }
        }
    }
    cpu_charge(CPU_TRANSPORT_GHOST, measure_time());
#endif
    int64_t csr_pairs_now = (n_rows_now == gizmo_sym_num_active)
        ? gizmo_sym_neighbor_list.total_pairs
        : gizmo_sym_neighbor_list.offsets[n_rows_now];
#ifdef HYDRO_PAIR_SUBSTEP_REUSES_RIEMANN
    if(g_substep_geom_active && transport_sub > 0 && csr_pairs_now > g_substep_geom_pairs) {later_ok = 0;}
#ifdef GALSF
    if(!g_substep_geom_active && !g_substep_vsig) {later_ok = 0;}
#endif
#endif
    if(transport_sub > 0 && later_ok) {substep_mode = HYDRO_PAIR_SUBSTEP_LATER;}
#ifdef HYDRO_PAIR_SUBSTEP_COOLING_CACHED_FACE
    else if(transport_sub > 0 && g_substep_geom_active && csr_pairs_now <= g_substep_geom_pairs) {
        substep_mode = HYDRO_PAIR_SUBSTEP_COOLING_REPLAY;
    }
#endif
#ifdef HYDRO_PAIR_SUBSTEP_REUSES_RIEMANN
    else if(transport_sub > 0) {
        if(!hydro_substep_dev_cache_flush_ghosts_to_host(CellP, ghost_get_num_local(), ghost_get_num_ghosts())) {g_transport_substep_flush_failed = 1;}
        if(!transport_substep_kick_hbm_flush_and_release(P, CellP)) {g_transport_substep_flush_failed = 1;}
        hydro_substep_dev_cache_release();
    }
#endif
#ifdef HYDRO_PAIR_SUBSTEP_CACHED_GEOM
    int direct_substep_out = (substep_mode == HYDRO_PAIR_SUBSTEP_LATER && g_substep_geom_active && csr_pairs_now <= g_substep_geom_pairs) ? 1 : 0;
#else
    int direct_substep_out = 0;
#endif
    if(!g_transport_substep_flush_failed && substep_mode == HYDRO_PAIR_SUBSTEP_FIRST && n_rows_now > 0
       && g_substep_vsig == NULL
       && hydro_substep_dev_cache_can_run_first_compact(n_rows_now, csr_pairs_now)) {
        if(hydro_substep_dev_cache_pack_first(P, CellP, N_gas, ghost_get_num_local(), ghost_get_num_ghosts(),
                                              gizmo_sym_active_indices, n_rows_now,
                                              gizmo_sym_neighbor_list.offsets,
                                              gizmo_sym_neighbor_list.neighbors)) {
            direct_substep_out = 1;
            /* Prepare pure-HBM GPU kick state (O(n_rows_now)) when multi-substep loop runs in HBM;
             * sets defer_out_dl=1 so Dt_Rad_* stays in HBM across all sub-steps. */
            if(All.Transport_Subcycle_N >= 2 && g_substep_geom_active) {
                transport_substep_kick_hbm_prepare(P, CellP, gizmo_sym_active_indices, n_rows_now);
                const int enable_direct_gh = (!g_substep_run_on_host && hydro_substep_dev_cache_is_cells_active()
                                              && transport_substep_kick_hbm_is_active()) ? 1 : 0;
                hydro_substep_dev_cache_set_direct_ghost_recv(enable_direct_gh);
#ifdef TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE
                if(enable_direct_gh && ghost_refresh_stride_plan_gpu_direct_ready()
                   && hydro_substep_dev_cache_can_pack_ghosts_device()) {
                    ghost_refresh_stride_plan_preupload_device();
                }
#endif
            }
        }
        if(gizmo_controlled_stop_local_reason() != NULL) {g_transport_substep_flush_failed = 1;}
    }
    if(transport_sub == 0 && g_substep_ghosts_compact_only) {
        const int need_full_local = (g_substep_run_on_host
                                     || (All.Transport_Subcycle_N > 1 && !g_substep_geom_active)
                                     || (n_rows_now > 0 && !direct_substep_out)) ? 1 : 0;
        if(transport_substep_ensure_full_ghosts_if_needed(need_full_local)) {
            direct_substep_out = 0;
            later_ok = 0;
            csr_pairs_now = (n_rows_now == gizmo_sym_num_active)
                ? gizmo_sym_neighbor_list.total_pairs
                : gizmo_sym_neighbor_list.offsets[n_rows_now];
        }
    }
    /* On unified-memory GPU or host-default builds where CellP_gpu aliases CellP_host,
     * the non-cached substep kernel can write transport Dt_* directly into CellP[ii],
     * eliminating full hydro_data_out allocation, staging copy, and host scatter on
     * configs without HYDRO_PAIR_SUBSTEP_CACHED_GEOM (e.g., TRANSPORT_SUBCYCLE_COOLING
     * or COSMIC_RAY_FLUID). Discrete-HBM builds keep direct_substep_out=0 here. */
    if(!direct_substep_out && !g_transport_substep_flush_failed
       && substep_mode != HYDRO_PAIR_HYDRO_PASS
       && (gizmo_particle_storage_device_reads_in_place() || g_substep_run_on_host)) {
        direct_substep_out = 1;
    }
    if(!g_transport_substep_flush_failed && !direct_substep_out) {
        transport_flux_initial_operations(n_rows_now);
    }
    (void)n_rows_grad;

    /* GPU/neighbor-list path: reuse the hydro GPU kernel with the symmetric CSR list.
       The hydro kernel computes face geometry + RT fluxes (via rt_diffusion_explicit.h);
       we scatter only the RT output fields and discard the hydro force outputs.
       On compact HBM sub-steps (direct_substep_out=1), the kernel writes transport Dt_*
       directly into CellP[ii] (skipping hydro_out alloc/copy and serial scatter loops). */
    {
        struct hydro_data_out *hydro_out = direct_substep_out
            ? NULL
            : (struct hydro_data_out *) mymalloc("transport_hydro_out",
                (n_rows_now > 0 ? n_rows_now : 1) * sizeof(struct hydro_data_out));

        if(substep_mode == HYDRO_PAIR_SUBSTEP_FIRST || substep_mode == HYDRO_PAIR_SUBSTEP_COOLING_REPLAY) {
            const int num_local = ghost_get_num_local();
            const int num_ghosts_wb = ghost_get_num_ghosts();
            hydro_substep_zero_ghost_wakeup_gpu(num_local, num_ghosts_wb);
            ghost_writeback_begin_bundle(transport_substep_ghost_writeback_bundle_ptr());
        }
        if(substep_mode == HYDRO_PAIR_SUBSTEP_LATER) {
            const int n_grad_dirty =
#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
                n_rows_grad;
#else
                0;
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
            const int gh_filt_ok = (g_level_ghost_strides_valid && ghost_provenance_epoch() == g_level_ghost_epoch) ? 1 : 0;
            const int *gh_strides = gh_filt_ok ? g_level_slot_stride.data() : NULL;
            const int gh_stride_len = gh_filt_ok ? (int)g_level_slot_stride.size() : 0;
            const int gh_s_a = transport_sub - g_level_round_step;
            const int gh_s_b =
#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
                transport_sub;
#else
                -1;
#endif
#else
            const int gh_filt_ok = 0, gh_stride_len = 0, gh_s_a = -1, gh_s_b = -1;
            const int *gh_strides = NULL;
#endif
            if(!g_transport_substep_flush_failed) {
                hydro_substep_dev_cache_sync_cells(P, CellP, N_gas,
                                                   ghost_get_num_local(), ghost_get_num_ghosts(),
                                                   gizmo_sym_active_indices, n_grad_dirty, n_rows_now,
                                                   gh_filt_ok, gh_strides, gh_stride_len, gh_s_a, gh_s_b);
                if(gizmo_controlled_stop_local_reason() != NULL) {g_transport_substep_flush_failed = 1;}
            }
            if(transport_substep_kick_hbm_is_active() && !hydro_substep_dev_cache_is_cells_active()) {
                if(!transport_substep_kick_hbm_flush_and_release(P, CellP)) {g_transport_substep_flush_failed = 1;}
            }
        }
        bool queued_with_kick = false;
#if defined(TRANSPORT_SUBCYCLE_CELL_LEVELS) && defined(TRANSPORT_SUBSTEP_DIRECT_GHOST_WIRE)
        if(!g_transport_substep_flush_failed && substep_mode == HYDRO_PAIR_SUBSTEP_LATER
           && direct_substep_out && !g_substep_run_on_host) {
            queued_with_kick = transport_substep_kick_prepare_round(n_rows_now,
                transport_level_overlap_class(transport_sub), transport_subcycle_last_round(transport_sub),
                g_substep_geom, g_substep_geom_pairs);
        }
#endif
        if(!g_transport_substep_flush_failed && !queued_with_kick && n_rows_now > 0) {   /* nothing to evaluate on a rank with no updating cell (no collectives inside) */
            const double t_tsub_eval0 = my_second();
            hydro_evaluate_gpu(P, CellP, NumPart,
                               gizmo_sym_active_indices, n_rows_now,
                               gizmo_sym_neighbor_list.offsets,
                               gizmo_sym_neighbor_list.neighbors,
                               csr_pairs_now,
                               (void *)hydro_out, substep_mode, g_substep_vsig,
                               g_substep_geom_active ? g_substep_geom : NULL,
                               g_substep_geom_active ? g_substep_geom_pairs : 0,
                               levels_now, direct_substep_out, g_substep_run_on_host);
            gizmo_particle_storage_note_consumer_time(g_substep_run_on_host ? 0 : 1, timediff(t_tsub_eval0, my_second()));
            tsub_hbm_mirror_mark_dirty_list(gizmo_sym_active_indices, n_rows_now);
            if(gizmo_controlled_stop_local_reason() != NULL) {g_transport_substep_flush_failed = 1;}
        }
        if(substep_mode == HYDRO_PAIR_SUBSTEP_FIRST || substep_mode == HYDRO_PAIR_SUBSTEP_COOLING_REPLAY) {
            const int skip_local_scan = (g_transport_substep_flush_failed || n_rows_now <= 0 || !hydro_evaluate_gpu_last_call_had_wakeup()) ? 1 : 0;
            ghost_writeback_end_bundle_ex(transport_substep_ghost_writeback_bundle_ptr(), skip_local_scan);
        }

        if(!direct_substep_out) {
            /* Scatter only the transport (RT and cosmic-ray) rate outputs; discard the hydro forces */
            if(!g_transport_substep_flush_failed) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_rows_now))
#endif
            for(int aa = 0; aa < n_rows_now; aa++) {
                int ii = gizmo_sym_active_indices[aa];
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_ENERGY)
                for(int kf=0; kf<N_RT_FREQ_BINS; kf++)
                    CellP[ii].Dt_Rad_E_gamma[kf] += hydro_out[aa].Dt_Rad_E_gamma[kf];
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_FLUX) && !defined(RT_COMPGRAD_EDDINGTON_TENSOR)
                for(int kf=0; kf<N_RT_FREQ_BINS; kf++)
                    CellP[ii].Dt_Rad_Flux[kf] += hydro_out[aa].Dt_Rad_Flux[kf];
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_INFRARED)
                CellP[ii].Dt_Rad_E_gamma_T_weighted_IR += hydro_out[aa].Dt_Rad_E_gamma_T_weighted_IR;
#endif
#if defined(RT_SOLVER_EXPLICIT) && defined(RT_EVOLVE_INTENSITIES)
                for(int kf=0; kf<N_RT_FREQ_BINS; kf++) {for(int k_dir=0; k_dir<N_RT_INTENSITY_BINS; k_dir++) {CellP[ii].Dt_Rad_Intensity[kf][k_dir] += hydro_out[aa].Dt_Rad_Intensity[kf][k_dir];}}
#endif
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
                for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++)
                    CellP[ii].CBE_Rad_moments_dt[kf][kb][km]+=hydro_out[aa].CBE_Rad_moments_dt[kf][kb][km];
#ifdef RT_INFRARED
                for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) CellP[ii].CBE_Rad_IR_S_dt[kb]+=hydro_out[aa].CBE_Rad_IR_S_dt[kb];
#endif
#endif
#ifdef COSMIC_RAY_FLUID
                for(int kb=0; kb<N_CR_PARTICLE_BINS; kb++) {
                    CellP[ii].DtCosmicRayEnergy[kb] += hydro_out[aa].DtCosmicRayEnergy[kb];
#if defined(CRFLUID_EVOLVE_SPECTRUM)
                    CellP[ii].DtCosmicRay_Number_in_Bin[kb] += hydro_out[aa].DtCosmicRay_Number_in_Bin[kb];
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                    for(int kAlf=0; kAlf<2; kAlf++) {CellP[ii].DtCosmicRayAlfvenEnergy[kb][kAlf] += hydro_out[aa].DtCosmicRayAlfvenEnergy[kb][kAlf];}
#endif
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && !defined(CRFLUID_EVOLVE_SPECTRUM)
                    CellP[ii].DtCosmicRayEnergy[kb] += CellP[ii].DtCosmicRayEnergy_StreamingLoss[kb]; /* hydro-pass streaming loss, held over the step like its gas-heating counterpart */
#endif
                }
#endif
            }
            }

            myfree(hydro_out);
        }
    }

    /* add back the radiation pressure work terms saved during the hydro pass.
       The flux exchange zeroed Dt_Rad_E_gamma and recomputed only transport fluxes;
       the work terms must be re-added so each sub-step's kick includes them.
       (Already fused into the direct writeback when direct_later_out=1.) */
#if defined(RT_RAD_PRESSURE_FORCES) && defined(RT_EVOLVE_ENERGY)
    if(!direct_substep_out && !g_transport_substep_flush_failed) {
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_rows_now))
#endif
        for(int aa = 0; aa < n_rows_now; aa++) {
            int i = gizmo_sym_active_indices[aa];
#else
        const int n_act = (int)ActiveParticleList.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
        for(int aa = 0; aa < n_act; aa++) {
            int i = ActiveParticleList[aa];
#endif
            if(P[i].Type != 0 || P[i].Mass <= 0) continue;
            for(int kf=0; kf<N_RT_FREQ_BINS; kf++)
                CellP[i].Dt_Rad_E_gamma[kf] += CellP[i].Dt_Rad_E_gamma_Work[kf];
        }
    }
#endif

    if(transport_subcycle_last_round(transport_sub) && !transport_substep_kick_hbm_is_active()) {
        transport_substep_cache_release();
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
        transport_level_clear_strides();
#endif
    }
    cpu_charge((transport_sub == 0) ? CPU_TRANSPORT_FLUX1 : CPU_TRANSPORT_FLUXN, measure_time());
}


/* ======================================================================================== */
/* ===== KICK ============================================================================= */
/* ======================================================================================== */

void transport_subcycle_kick(int transport_sub)
{
    cpu_charge(CPU_MISC, measure_time());
    const double t_tsub_kick0 = my_second();
    double sub_frac = All.Transport_Subcycle_dt_fraction;
    const int is_last = transport_subcycle_last_round(transport_sub);
    if(gizmo_controlled_stop_local_reason() != NULL) {g_transport_substep_flush_failed = 1;}
    if(g_transport_substep_flush_failed) {
        if(is_last) {
#ifdef TRANSPORT_SUBSTEP_KICK_INPLACE_GPU
            transport_substep_kick_inplace_gpu_invalidate();
#endif
            transport_substep_cache_release();
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
            transport_level_clear_strides();
#endif
        }
        cpu_charge(CPU_TRANSPORT_KICK, measure_time());
        return;
    }
    const int was_hbm_active = transport_substep_kick_hbm_is_active();
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    /* the cells updating at this sub-step (the first rows of the list), each over the sub-steps its update covers */
    const int n_act = transport_level_rows_at(transport_sub);
    const struct transport_level_rows levels_now = transport_level_rows_for(transport_sub);
#ifdef TRANSPORT_SUBSTEP_KICK_INPLACE_GPU
    if(!was_hbm_active && transport_sub == 0) {
        (void)transport_substep_kick_inplace_gpu_prepare(gizmo_sym_active_indices, gizmo_sym_num_active);
    }
    if(!was_hbm_active && transport_subcycle_kick_inplace_gpu(n_act, sub_frac, levels_now, 1)) {
        if(gizmo_controlled_stop_local_reason() != NULL) {
            g_transport_substep_flush_failed = 1;
        } else {
#if defined(RADTRANSFER) && (defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE))
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
            for(int _a = 0; _a < n_act; _a++) {
                int i = gizmo_sym_active_indices[_a];
                if(P[i].Type == 0 && P[i].Mass > 0) {host_walk_shadow_update_particle(i);}
            }
#endif
        }
        hydro_substep_dev_cache_mark_cpu_kicked(n_act, 0);
        tsub_hbm_mirror_mark_dirty_list(gizmo_sym_active_indices, n_act);
        if(is_last) {
            transport_substep_kick_inplace_gpu_invalidate();
            transport_substep_cache_release();
            transport_level_clear_strides();
        }
        gizmo_particle_storage_note_consumer_time(1, timediff(t_tsub_kick0, my_second()));
        cpu_charge(CPU_TRANSPORT_KICK, measure_time());
        return;
    }
#endif
    if(was_hbm_active) {
        const int overlap_c_max = transport_level_overlap_class(transport_sub);
        const int hbm_ok = transport_substep_kick_hbm_run(P, CellP, n_act, sub_frac, levels_now, 1, is_last, overlap_c_max);
        tsub_hbm_mirror_mark_dirty_list(gizmo_sym_active_indices, n_act);
        if(gizmo_controlled_stop_local_reason() != NULL) {g_transport_substep_flush_failed = 1;}
        if(is_last) {
            transport_substep_cache_release();
            transport_level_clear_strides();
        }
        if(hbm_ok) {
            gizmo_particle_storage_note_consumer_time(1, timediff(t_tsub_kick0, my_second()));
            cpu_charge(CPU_TRANSPORT_KICK, measure_time());
            return;
        }
    }
#if !defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS)
    const int prepack_kick = (!is_last && hydro_substep_dev_cache_can_prepack_kick(n_act)) ? 1 : 0;
#else
    const int prepack_kick = 0;
#endif
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
    for(int _a = 0; _a < n_act; _a++) {
        int i = gizmo_sym_active_indices[_a];
        if(P[i].Type != 0 || P[i].Mass <= 0) {
            if(prepack_kick) {hydro_substep_dev_cache_prepack_row(_a, -1, NULL, NULL);}
            continue;
        }
        const int span = transport_level_span_of_row(levels_now, _a);
        double sub_dt = get_particle_timestep_in_physical(i, P) * sub_frac;
        if(sub_dt <= 0) {
            if(prepack_kick) {hydro_substep_dev_cache_prepack_row(_a, i, &P[i], &CellP[i]);}
            continue;
        }
#else
    (void)transport_sub;
    const int n_act = (int)ActiveParticleList.size();
    {
        const struct transport_level_rows no_levels = {0, 1, {0}};
        if(was_hbm_active) {
            const int hbm_ok = transport_substep_kick_hbm_run(P, CellP, gizmo_sym_num_active, sub_frac, no_levels, 0, is_last);
            tsub_hbm_mirror_mark_dirty_list(ActiveParticleList.data(), n_act);
            if(gizmo_controlled_stop_local_reason() != NULL) {g_transport_substep_flush_failed = 1;}
            if(is_last) {transport_substep_cache_release();}
            if(hbm_ok) {
                gizmo_particle_storage_note_consumer_time(1, timediff(t_tsub_kick0, my_second()));
                cpu_charge(CPU_TRANSPORT_KICK, measure_time());
                return;
            }
        }
    }
#ifdef TRANSPORT_SUBSTEP_KICK_INPLACE_GPU
    if(!was_hbm_active && transport_sub == 0) {
        (void)transport_substep_kick_inplace_gpu_prepare(ActiveParticleList.data(), n_act);
    }
    if(!was_hbm_active) {
        const struct transport_level_rows no_levels = {0, 1, {0}};
        if(transport_subcycle_kick_inplace_gpu(n_act, sub_frac, no_levels, 0)) {
            if(gizmo_controlled_stop_local_reason() != NULL) {
                g_transport_substep_flush_failed = 1;
            } else {
#if defined(RADTRANSFER) && (defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE))
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
                for(int _a = 0; _a < n_act; _a++) {
                    int i = ActiveParticleList[_a];
                    if(P[i].Type == 0 && P[i].Mass > 0) {host_walk_shadow_update_particle(i);}
                }
#endif
            }
            hydro_substep_dev_cache_mark_cpu_kicked(n_act, 0);
            tsub_hbm_mirror_mark_dirty_list(ActiveParticleList.data(), n_act);
            if(is_last) {
                transport_substep_kick_inplace_gpu_invalidate();
                transport_substep_cache_release();
            }
            gizmo_particle_storage_note_consumer_time(1, timediff(t_tsub_kick0, my_second()));
            cpu_charge(CPU_TRANSPORT_KICK, measure_time());
            return;
        }
    }
#endif
#if !defined(TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS)
    const int prepack_kick = (!is_last && hydro_substep_dev_cache_can_prepack_kick(n_act)) ? 1 : 0;
#else
    const int prepack_kick = 0;
#endif
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
    for(int _a = 0; _a < n_act; _a++) {
        int idx = ActiveParticleList[_a];
        if(P[idx].Type != 0 || P[idx].Mass <= 0) {
            if(prepack_kick) {hydro_substep_dev_cache_prepack_row(_a, -1, NULL, NULL);}
            continue;
        }
        int i = idx;
        double sub_dt = get_particle_timestep_in_physical(i, P) * sub_frac;
        if(sub_dt <= 0) {
            if(prepack_kick) {hydro_substep_dev_cache_prepack_row(_a, i, &P[i], &CellP[i]);}
            continue;
        }
        const int span = 1; (void)span;
#endif

#ifdef RADTRANSFER
        /* the IR energy the gas absorbs in each sub-step is held per unsplit cell until its next cooling call */
#if defined(RT_INFRARED) && !(defined(TRANSPORT_SUBCYCLE_COOLING) && defined(COOLING))
        /* Fuse final Rad_Kappa[RT_FREQ_BIN_INFRARED] refresh into rt_update_driftkick so the
         * cell-invariant IR gas state and Trad cache are evaluated once per cell per sub-step. */
        CellP[i].Rad_Kappa[RT_FREQ_BIN_INFRARED] = rt_update_driftkick_and_ir_kappa(i, sub_dt * span, P, CellP);
        rt_eddington_update_calculation(i, P, CellP);
#else
        rt_update_driftkick(i, sub_dt * span, 0, P, CellP); /* kick: advance conserved variables over the sub-steps this update covers (exact absorption over the interval) */
        rt_eddington_update_calculation(i, P, CellP);
        /* update opacities — without in-sub-step cooling, gas state (Ne, HI, HeI, Z, dust-to-metals,
           T_gas) is invariant across sub-steps and only RT_FREQ_BIN_INFRARED depends on Radiation_Temperature. */
#if defined(TRANSPORT_SUBCYCLE_COOLING) && defined(COOLING)
        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {CellP[i].Rad_Kappa[kf] = rt_kappa(i, kf, P, CellP);}
#elif defined(RT_INFRARED)
        CellP[i].Rad_Kappa[RT_FREQ_BIN_INFRARED] = rt_kappa(i, RT_FREQ_BIN_INFRARED, P, CellP);
#endif
#endif
#if defined(COMPUTE_JERK_IN_GRAVTREE) || defined(SINK_DYNFRICTION_FROMTREE)
        host_walk_shadow_update_particle(i);
#endif
        /* sync Pred = conserved for the next sub-step's flux exchange */
        for(int kf = 0; kf < N_RT_FREQ_BINS; kf++) {
            CellP[i].Rad_E_gamma_Pred[kf] = CellP[i].Rad_E_gamma[kf];
#ifdef RT_EVOLVE_FLUX
            CellP[i].Rad_Flux_Pred[kf] = CellP[i].Rad_Flux[kf];
#endif
#ifdef RT_EVOLVE_INTENSITIES
            for(int ka = 0; ka < N_RT_INTENSITY_BINS; ka++)
                CellP[i].Rad_Intensity_Pred[kf][ka] = CellP[i].Rad_Intensity[kf][ka];
#endif
        }
#if defined(CBE_INTEGRATOR_RADIATION) && defined(CBE_INTEGRATOR_ON_GAS_MESH)
        for(int kf=0;kf<N_RT_FREQ_BINS;kf++) for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) for(int km=0;km<9;km++)
            CellP[i].CBE_Rad_moments_pred[kf][kb][km]=CellP[i].CBE_Rad_moments[kf][kb][km];
#ifdef RT_INFRARED
        for(int kb=0;kb<CBE_INTEGRATOR_NBASIS;kb++) CellP[i].CBE_Rad_IR_S_pred[kb]=CellP[i].CBE_Rad_IR_S[kb];
#endif
        cbe_rad_publish_bridge(i,P,CellP);
#endif
#endif

#ifdef COSMIC_RAY_FLUID
        for(int s_cov = 0; s_cov < span; s_cov++) {   /* once per covered sub-step, each from the values the previous one left (its flux relaxation is capped per call) */
            CosmicRay_Update_DriftKick(i, sub_dt, 0, P, CellP);
            for(int kb = 0; kb < N_CR_PARTICLE_BINS; kb++) {
                CellP[i].CosmicRayEnergyPred[kb] = CellP[i].CosmicRayEnergy[kb];
                CellP[i].CosmicRayFluxPred[kb] = CellP[i].CosmicRayFlux[kb];
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                for(int kAlf = 0; kAlf < 2; kAlf++) {CellP[i].CosmicRayAlfvenEnergyPred[kb][kAlf] = CellP[i].CosmicRayAlfvenEnergy[kb][kAlf];}
#endif
            }
        }
#endif
        if(prepack_kick) {hydro_substep_dev_cache_prepack_row(_a, i, &P[i], &CellP[i]);}
    }
    if(gizmo_controlled_stop_local_reason() != NULL) {g_transport_substep_flush_failed = 1;}
#ifdef TRANSPORT_SUBSTEP_KICK_INPLACE_GPU
    if(is_last) {transport_substep_kick_inplace_gpu_invalidate();}
#endif
    hydro_substep_dev_cache_mark_cpu_kicked(n_act, prepack_kick ? n_act : 0);
    tsub_hbm_mirror_mark_dirty_list(ActiveParticleList.data(), n_act);
    gizmo_particle_storage_note_consumer_time(0, timediff(t_tsub_kick0, my_second()));
    cpu_charge(CPU_TRANSPORT_KICK, measure_time());
}


#else
extern "C" int transport_substep_geom_pool_trim_if_idle(void) {return 0;}
void transport_substep_geom_pool_release_all(void) {}
#endif // TRANSPORT_SUBCYCLE
