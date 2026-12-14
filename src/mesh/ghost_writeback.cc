/* ghost_writeback.cc — reverse communication of ghost particle modifications.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <new>
#include <algorithm>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "ghost_writeback.h"
#include "../core/transport_subcycle.h"
#include "gpu_neighbor_list.h"   /* the motion-target set the apply loop marks into */
#include "../system/gpu_particles_arena.h"
#include "../system/mpi_alltoallv_typed.h"

static inline void ghost_writeback_mark_tsub_mirror(const void *record)
{
#ifdef TRANSPORT_SUBCYCLE
    /* Every transport writeback record begins with its owning local index. */
    tsub_hbm_mirror_mark_dirty(*(const int *)record);
#else
    (void)record;
#endif
}


/* ============================================================================
 * Generic ghost-writeback scaffold (bundle-level exchange).
 *
 * begin_bundle: per-callback snapshot when num_ghosts>0; exactly-once
 *               arena_invalidate when num_ghosts>0. Strict no-op when
 *               n_callbacks==0 (no snapshot, no invalidate, no MPI, no
 *               cleanup).
 *
 * end_bundle:   exactly-once register_writeback (always, when bundle
 *               non-empty); BUNDLE-LEVEL single-pass count + pack +
 *               ONE Alltoall + ONE Alltoallv + apply (NTask>1 only);
 *               per-callback cleanup; exactly-once arena_invalidate
 *               (NTask>1 only). Strict no-op when n_callbacks==0.
 *
 * MPI-call invariant: total MPI calls per non-trivial end_bundle is O(1)
 * in the number of callbacks, NOT O(n_callbacks). All callbacks in a bundle
 * share one Alltoall (count exchange) and one gizmo_mpi_alltoallv_typed
 * (data exchange); the receiver demultiplexes by canonical callback order.
 * This makes it safe to put dozens-to-hundreds of writeback fields in one
 * Spec's manifest (mechFB, chemistry, etc.) without ballooning MPI cost.
 *
 * Per-rank send-buffer layout (rank-major, callback-minor):
 *
 *     [rank 0 segment][rank 1 segment]...[rank NTask-1 segment]
 *
 *     each rank-t segment = concatenation in canonical bundle order:
 *       [ cb0 records to t | cb1 records to t | ... | cb(N-1) records to t ]
 *
 * Both sender and receiver derive offsets from the per-callback per-rank
 * count matrix (exchanged by the count Alltoall). Canonical bundle order
 * is identical across ranks because every rank assembles the same
 * manifest; the per-process bundle pointer addresses differ but the
 * ordered list of callbacks they describe is the same.
 *
 * Mode B paths (local + remote): bundle hooks are NOT called by the runner
 * — j-side writes happen on the rank that owns j (Mode B local: same rank
 * as walker; Mode B remote: peer rank running the walker on its own pool),
 * so no reverse-comm is needed. The runner's nlr_path_uses_imported_ghosts
 * predicate gates the begin_bundle/end_bundle calls to Mode A only.
 *
 * Legacy invalidation timing preserved (with zero-record short-circuit):
 *   begin: arena_invalidate only when num_ghosts > 0
 *   end:   arena_invalidate when NTask > 1 and at least one rank sends a record
 *   end:   register_writeback always (when bundle non-empty)
 * ========================================================================== */

void ghost_writeback_begin_bundle(const struct ghost_writeback_bundle *bundle)
{
    if (!bundle || bundle->n_callbacks == 0) return;  /* strict no-op */
    int num_ghosts = ghost_get_num_ghosts();
    int num_local  = ghost_get_num_local();
    if (num_ghosts <= 0) return;                       /* legacy gate */
    for (int c = 0; c < bundle->n_callbacks; c++) {
        const ghost_writeback_callback *cb = bundle->callbacks[c];
        cb->snapshot(cb->ctx, num_ghosts, num_local);
    }
    gpu_particles_arena_invalidate();
}

void ghost_writeback_end_bundle(const struct ghost_writeback_bundle *bundle)
{
    ghost_writeback_end_bundle_ex(bundle, 0);
}

void ghost_writeback_end_bundle_ex(const struct ghost_writeback_bundle *bundle, int skip_local_scan)
{
    if (!bundle || bundle->n_callbacks == 0) return;  /* strict no-op */

    /* Always register the writeback when the bundle is non-empty, even on
     * the NTask<=1 short-circuit, so the ghost-write detector counts it. */
    ghost_write_detector_register_writeback();

    int num_ghosts = ghost_get_num_ghosts();
    int num_local  = ghost_get_num_local();
    const int N = bundle->n_callbacks;

    if (NTask <= 1) {
        /* No reverse-comm needed; still let each callback free its snap. */
        for (int c = 0; c < N; c++) {
            const ghost_writeback_callback *cb = bundle->callbacks[c];
            cb->cleanup(cb->ctx);
        }
        return;  /* NO arena_invalidate on NTask<=1 (matches legacy). */
    }

    int *home_rank  = ghost_get_home_rank();
    int *home_index = ghost_get_home_index();
    (void)home_index;  /* used by callbacks; some need it indirectly */

    /* ---- ZERO-ALLREDUCE SPARSE PEER-SCOPED FAST PATH ----
     * Because ghost pool creation/park/restore/cleanup are strictly collective across
     * MPI_COMM_WORLD, ghost_wb_peer_topology() returns the same active/inactive answer on
     * every rank. Reverse writeback can ONLY travel from B -> A when fwd_recv_cnt[A] > 0 on B
     * (equivalently fwd_send_cnt[B] > 0 on A). Using exact peer P2P eliminates BOTH
     * MPI_Allreduce calls, the dense N*NTask MPI_Alltoall, and all O(NTask) allocations/loops. */
    const int *wb_peers = nullptr, *fwd_send_cnt = nullptr, *fwd_recv_cnt = nullptr;
    int n_wb_peers = 0;
    if (ghost_wb_peer_topology(&wb_peers, &n_wb_peers, &fwd_send_cnt, &fwd_recv_cnt)) {
        static unsigned int wb_p2p_seq = 0;
        const int tag_cnt = 27528 + (int)((wb_p2p_seq & 31u) * 2u);
        const int tag_dat = tag_cnt + 1;
        wb_p2p_seq++;

        auto find_peer_slot = [wb_peers, n_wb_peers](int rank) -> int {
            int lo = 0, hi = n_wb_peers - 1;
            while (lo <= hi) {
                int mid = lo + ((hi - lo) >> 1);
                int v = wb_peers[mid];
                if (v == rank) return mid;
                if (v < rank) lo = mid + 1; else hi = mid - 1;
            }
            return -1;
        };

        long long local_records_sent = 0;
        if (n_wb_peers == 0) {
            for (int c = 0; c < N; c++) { bundle->callbacks[c]->cleanup(bundle->callbacks[c]->ctx); }
            if (bundle->loop_name != nullptr && PRINT_STATUS_THIS_STEP) {
                long long global_records = 0;
                MPI_Reduce(&local_records_sent, &global_records, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
                if (global_records > 0) {
                    PRINT_STATUS("  Ghost writeback (%s): %lld records exchanged (global, sent==received)",
                                 bundle->loop_name, global_records);
                }
            }
            return;
        }

        struct WritebackPeerHit { int g; int c; int p; };
        std::vector<std::vector<WritebackPeerHit>> p_thread_hits;
        std::vector<int> p_send_cnt, p_recv_cnt, p_send_bytes, p_recv_bytes;
        std::vector<size_t> p_send_disp, p_recv_disp, p_cb_off;
        std::vector<MPI_Request> reqs;
        std::vector<MPI_Status> statuses;
        try {
            p_send_cnt.assign((size_t)n_wb_peers * (size_t)N, 0);
            p_recv_cnt.assign((size_t)n_wb_peers * (size_t)N, 0);
            p_send_bytes.assign((size_t)n_wb_peers, 0);
            p_recv_bytes.assign((size_t)n_wb_peers, 0);
            p_send_disp.assign((size_t)n_wb_peers, 0);
            p_recv_disp.assign((size_t)n_wb_peers, 0);
            p_cb_off.assign((size_t)n_wb_peers * (size_t)N, 0);
            reqs.resize((size_t)2 * (size_t)n_wb_peers);
            statuses.resize((size_t)2 * (size_t)n_wb_peers);
        } catch (const std::bad_alloc &) {
            for (int c = 0; c < N; c++) { bundle->callbacks[c]->cleanup(bundle->callbacks[c]->ctx); }
            gizmo_fatal_hard_exit_reviewed(7741,
                "REVIEWED_HARD_MID_PROTOCOL: ghost_writeback P2P metadata OOM",
                __FILE__, __LINE__, __FUNCTION__);
        }
        bool p_compact = (skip_local_scan != 0);
        int send_layout_ok = 1;

        if (!skip_local_scan && num_ghosts > 0) {
#ifdef _OPENMP
            const int use_omp_p = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long)num_ghosts);
#else
            const int use_omp_p = 0;
#endif
            if (use_omp_p) {
#ifdef _OPENMP
                const int max_thr = omp_get_max_threads();
                int actual_nthr = 0;
                int omp_oom = 0;
                int bad_peer = 0;
                try {
                    p_thread_hits.resize((size_t)max_thr);
                    std::vector<std::vector<int>> t_cnt((size_t)max_thr, std::vector<int>((size_t)n_wb_peers * (size_t)N, 0));
#pragma omp parallel num_threads(max_thr) reduction(|:omp_oom, bad_peer)
                    {
                        const int tid = omp_get_thread_num();
                        const int nt  = omp_get_num_threads();
                        if (tid == 0) { actual_nthr = nt; }
                        const int g0 = (int)(((long long)tid * num_ghosts) / nt);
                        const int g1 = (int)(((long long)(tid + 1) * num_ghosts) / nt);
                        int *lc = t_cnt[(size_t)tid].data();
                        auto &lh = p_thread_hits[(size_t)tid];
                        int last_r = -1, last_p = -1;
                        try {
                            for (int g = g0; g < g1; g++) {
                                const int r = home_rank[g];
                                const int p = (r == last_r) ? last_p : find_peer_slot(r);
                                last_r = r; last_p = p;
                                if (p < 0) { bad_peer |= 1; break; }
                                for (int c = 0; c < N; c++) {
                                    if (bundle->callbacks[c]->delta_for_ghost(bundle->callbacks[c]->ctx, g, num_local)) {
                                        lc[(size_t)p * (size_t)N + (size_t)c]++;
                                        lh.push_back({g, c, p});
                                    }
                                }
                            }
                        } catch (const std::bad_alloc &) {
                            omp_oom = 1;
                            lh.clear();
                        }
                    }
                    if (bad_peer) {
                        send_layout_ok = 0;
                        p_thread_hits.clear();
                    } else if (!omp_oom && actual_nthr > 0 && actual_nthr <= max_thr) {
                        p_thread_hits.resize((size_t)actual_nthr);
                        for (int tid = 0; tid < actual_nthr; tid++) {
                            const int *lc = t_cnt[(size_t)tid].data();
                            for (size_t k = 0; k < p_send_cnt.size(); k++) {
                                p_send_cnt[k] += lc[k];
                                local_records_sent += lc[k];
                            }
                        }
                        p_compact = true;
                    } else {
                        p_thread_hits.clear();
                        std::fill(p_send_cnt.begin(), p_send_cnt.end(), 0);
                        local_records_sent = 0;
                    }
                } catch (const std::bad_alloc &) {
                    p_thread_hits.clear();
                    std::fill(p_send_cnt.begin(), p_send_cnt.end(), 0);
                    local_records_sent = 0;
                }
#endif
            }
            if (!p_compact && send_layout_ok) {
                try {
                    p_thread_hits.resize(1);
                    auto &lh = p_thread_hits[0];
                    int last_r = -1, last_p = -1;
                    for (int g = 0; g < num_ghosts; g++) {
                        const int r = home_rank[g];
                        const int p = (r == last_r) ? last_p : find_peer_slot(r);
                        last_r = r; last_p = p;
                        if (p < 0) { send_layout_ok = 0; break; }
                        for (int c = 0; c < N; c++) {
                            if (bundle->callbacks[c]->delta_for_ghost(bundle->callbacks[c]->ctx, g, num_local)) {
                                p_send_cnt[(size_t)p * (size_t)N + (size_t)c]++;
                                local_records_sent++;
                                lh.push_back({g, c, p});
                            }
                        }
                    }
                    if (send_layout_ok) { p_compact = true; }
                } catch (const std::bad_alloc &) {
                    p_thread_hits.clear();
                    std::fill(p_send_cnt.begin(), p_send_cnt.end(), 0);
                    local_records_sent = 0;
                    int last_r = -1, last_p = -1;
                    for (int g = 0; g < num_ghosts; g++) {
                        const int r = home_rank[g];
                        const int p = (r == last_r) ? last_p : find_peer_slot(r);
                        last_r = r; last_p = p;
                        if (p < 0) { send_layout_ok = 0; break; }
                        for (int c = 0; c < N; c++) {
                            if (bundle->callbacks[c]->delta_for_ghost(bundle->callbacks[c]->ctx, g, num_local)) {
                                p_send_cnt[(size_t)p * (size_t)N + (size_t)c]++;
                                local_records_sent++;
                            }
                        }
                    }
                }
            }
        }

        size_t total_send_bytes = 0;
        for (int p = 0; p < n_wb_peers && send_layout_ok; p++) {
            size_t running = 0;
            for (int c = 0; c < N; c++) {
                const size_t ds = bundle->callbacks[c]->delta_size;
                const size_t cnt = (size_t)p_send_cnt[(size_t)p * (size_t)N + (size_t)c];
                if (ds > 0 && cnt > ((size_t)INT_MAX - running) / ds) { send_layout_ok = 0; break; }
                p_cb_off[(size_t)p * (size_t)N + (size_t)c] = running;
                running += cnt * ds;
            }
            if (!send_layout_ok || running > (size_t)INT_MAX - total_send_bytes) { send_layout_ok = 0; break; }
            p_send_bytes[(size_t)p] = (int)running;
            p_send_disp[(size_t)p] = total_send_bytes;
            total_send_bytes += running;
        }

        char *send_buf = (send_layout_ok && total_send_bytes > 0) ? (char *)malloc(total_send_bytes) : NULL;
        if (send_layout_ok && total_send_bytes > 0 && !send_buf) { send_layout_ok = 0; }
        if (!send_layout_ok) {
            for (int p = 0; p < n_wb_peers; p++) { p_send_cnt[(size_t)p * (size_t)N] = -1; }
        }

        /* Round 1: sparse P2P count exchange over active peers ONLY (0 Allreduce, 0 Alltoall). */
        int n_req = 0;
        for (int p = 0; p < n_wb_peers; p++) {
            const int t = wb_peers[p];
            if (fwd_send_cnt[t] > 0) {
                MPI_Irecv(&p_recv_cnt[(size_t)p * (size_t)N], N, MPI_INT, t, tag_cnt, MPI_COMM_WORLD, &reqs[(size_t)n_req++]);
            }
        }
        for (int p = 0; p < n_wb_peers; p++) {
            const int t = wb_peers[p];
            if (fwd_recv_cnt[t] > 0) {
                MPI_Isend(&p_send_cnt[(size_t)p * (size_t)N], N, MPI_INT, t, tag_cnt, MPI_COMM_WORLD, &reqs[(size_t)n_req++]);
            }
        }
        if (n_req > 0) { MPI_Waitall(n_req, reqs.data(), statuses.data()); }

        int peer_aborted = 0;
        int recv_layout_ok = 1;
        size_t total_recv_bytes = 0;
        for (int p = 0; p < n_wb_peers; p++) {
            if (p_recv_cnt[(size_t)p * (size_t)N] < 0) { peer_aborted = 1; break; }
            size_t running = 0;
            for (int c = 0; c < N; c++) {
                const size_t ds = bundle->callbacks[c]->delta_size;
                const size_t cnt = (size_t)p_recv_cnt[(size_t)p * (size_t)N + (size_t)c];
                if (ds > 0 && cnt > ((size_t)INT_MAX - running) / ds) { recv_layout_ok = 0; break; }
                running += cnt * ds;
            }
            if (!recv_layout_ok || running > (size_t)INT_MAX - total_recv_bytes) { recv_layout_ok = 0; break; }
            p_recv_bytes[(size_t)p] = (int)running;
            p_recv_disp[(size_t)p] = total_recv_bytes;
            total_recv_bytes += running;
        }
        char *recv_buf = (!peer_aborted && recv_layout_ok && total_recv_bytes > 0) ? (char *)malloc(total_recv_bytes) : NULL;
        if (!peer_aborted && recv_layout_ok && total_recv_bytes > 0 && !recv_buf) { recv_layout_ok = 0; }

        if (!send_layout_ok || peer_aborted || !recv_layout_ok) {
            free(recv_buf); free(send_buf);
            p_thread_hits.clear();
            for (int c = 0; c < N; c++) { bundle->callbacks[c]->cleanup(bundle->callbacks[c]->ctx); }
            gizmo_fatal_hard_exit_reviewed(7741,
                "REVIEWED_HARD_MID_PROTOCOL: ghost_writeback P2P layout overflow or OOM",
                __FILE__, __LINE__, __FUNCTION__);
        }

        if (total_send_bytes > 0 || total_recv_bytes > 0) {
            /* Pack only non-empty sends */
            if (total_send_bytes > 0) {
                std::vector<int> p_prog;
                try {
                    p_prog.assign((size_t)n_wb_peers * (size_t)N, 0);
                } catch (const std::bad_alloc &) {
                    free(recv_buf); free(send_buf);
                    p_thread_hits.clear();
                    for (int c = 0; c < N; c++) { bundle->callbacks[c]->cleanup(bundle->callbacks[c]->ctx); }
                    gizmo_fatal_hard_exit_reviewed(7741,
                        "REVIEWED_HARD_MID_PROTOCOL: ghost_writeback P2P pack progress OOM",
                        __FILE__, __LINE__, __FUNCTION__);
                }
                if (p_compact) {
                    for (size_t th = 0; th < p_thread_hits.size(); th++) {
                        const auto &hits = p_thread_hits[th];
                        for (size_t hi = 0; hi < hits.size(); hi++) {
                            const int g = hits[hi].g, c = hits[hi].c, p = hits[hi].p;
                            const ghost_writeback_callback *cb = bundle->callbacks[c];
                            const int idx_p = p_prog[(size_t)p * (size_t)N + (size_t)c]++;
                            const size_t offset = p_send_disp[(size_t)p] + p_cb_off[(size_t)p * (size_t)N + (size_t)c] + (size_t)idx_p * cb->delta_size;
                            cb->pack_delta(cb->ctx, g, num_local, send_buf + offset);
                        }
                    }
                } else {
                    int last_r = -1, last_p = -1;
                    for (int g = 0; g < num_ghosts; g++) {
                        const int r = home_rank[g];
                        const int p = (r == last_r) ? last_p : find_peer_slot(r);
                        last_r = r; last_p = p;
                        if (p < 0) continue;
                        for (int c = 0; c < N; c++) {
                            const ghost_writeback_callback *cb = bundle->callbacks[c];
                            if (cb->delta_for_ghost(cb->ctx, g, num_local)) {
                                const int idx_p = p_prog[(size_t)p * (size_t)N + (size_t)c]++;
                                const size_t offset = p_send_disp[(size_t)p] + p_cb_off[(size_t)p * (size_t)N + (size_t)c] + (size_t)idx_p * cb->delta_size;
                                cb->pack_delta(cb->ctx, g, num_local, send_buf + offset);
                            }
                        }
                    }
                }
            }
            p_thread_hits.clear();

            /* Round 2: sparse P2P payload exchange ONLY for non-zero peer segments. */
            n_req = 0;
            for (int p = 0; p < n_wb_peers; p++) {
                if (p_recv_bytes[(size_t)p] > 0) {
                    MPI_Irecv(recv_buf + p_recv_disp[(size_t)p], p_recv_bytes[(size_t)p], MPI_BYTE,
                              wb_peers[p], tag_dat, MPI_COMM_WORLD, &reqs[(size_t)n_req++]);
                }
            }
            for (int p = 0; p < n_wb_peers; p++) {
                if (p_send_bytes[(size_t)p] > 0) {
                    MPI_Isend(send_buf + p_send_disp[(size_t)p], p_send_bytes[(size_t)p], MPI_BYTE,
                              wb_peers[p], tag_dat, MPI_COMM_WORLD, &reqs[(size_t)n_req++]);
                }
            }
            if (n_req > 0) { MPI_Waitall(n_req, reqs.data(), statuses.data()); }

            /* Canonical ascending-rank apply loop (wb_peers is sorted ascending). */
            if (total_recv_bytes > 0) {
                for (int p = 0; p < n_wb_peers; p++) {
                    if (p_recv_bytes[(size_t)p] == 0) continue;
                    size_t cb_base = p_recv_disp[(size_t)p];
                    for (int c = 0; c < N; c++) {
                        const ghost_writeback_callback *cb = bundle->callbacks[c];
                        const size_t ds = cb->delta_size;
                        const int n_records = p_recv_cnt[(size_t)p * (size_t)N + (size_t)c];
                        for (int r = 0; r < n_records; r++) {
                            const void *rec = recv_buf + cb_base + (size_t)r * ds;
                            cb->apply_delta(cb->ctx, rec);
                            ghost_writeback_mark_tsub_mirror(rec);
                            if (gx_motion_target_armed()) { gx_motion_target_mark_host(*(const int *)rec); }
                        }
                        cb_base += (size_t)n_records * ds;
                    }
                }
                gpu_particles_arena_invalidate();
            }
        }
        free(recv_buf); free(send_buf);
        for (int c = 0; c < N; c++) { bundle->callbacks[c]->cleanup(bundle->callbacks[c]->ctx); }

        if (bundle->loop_name != nullptr && PRINT_STATUS_THIS_STEP) {
            long long global_records = 0;
            MPI_Reduce(&local_records_sent, &global_records, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
            if (global_records > 0) {
                PRINT_STATUS("  Ghost writeback (%s): %lld records exchanged (global, sent==received)",
                             bundle->loop_name, global_records);
            }
        }
        return;
    }

    /* ---- Per-callback per-rank count matrix.
     * send_count[c * NTask + t] = number of cb-c records to send to rank t.
     * Checked collectively in the single send-layout vote below so no extra
     * global synchronization is added on the successful writeback path. */
    int *send_count = (int *) calloc((size_t)N * NTask, sizeof(int));

    /* ---- SINGLE COUNT + RECORD PASS over ghosts.
     * Recording compact (g, c) hits avoids calling delta_for_ghost a second time
     * and avoids scanning untouched ghosts during pack. When num_ghosts is large,
     * partition [0, num_ghosts) into explicit contiguous per-thread ranges so
     * concatenating thread-local hit lists preserves exact ascending (g, c) order
     * (bit-for-bit identical MPI wire layout). Any allocation failure inside an
     * OpenMP thread is caught in-region and falls back cleanly to the serial pass. */
    struct WritebackHit { int g; int c; };
    std::vector<std::vector<WritebackHit>> thread_hits;
    bool have_compact_hits = (skip_local_scan != 0);

#ifdef _OPENMP
    const int use_omp = (!skip_local_scan && send_count != NULL && num_ghosts > 0
                         && gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) num_ghosts));
#else
    const int use_omp = 0;
#endif
    if (use_omp) {
#ifdef _OPENMP
        const int nthr = omp_get_max_threads();
        int actual_nthr = 0;
        int oom = 0;
        std::vector<std::vector<int>> t_counts;
        try {
            thread_hits.resize((size_t) nthr);
            t_counts.resize((size_t) nthr);
            for (int th = 0; th < nthr; th++) {t_counts[(size_t) th].assign((size_t) N * (size_t) NTask, 0);}
        } catch (const std::bad_alloc &) {
            oom = 1;
        }
        if (!oom) {
#pragma omp parallel num_threads(nthr)
            {
                const int tid = omp_get_thread_num();
                const int nact = omp_get_num_threads();
                if (tid == 0) {actual_nthr = nact;}
                if (tid < nthr) {
                    const int g_lo = (int)(((long long) tid * (long long) num_ghosts) / (long long) nact);
                    const int g_hi = (int)(((long long) (tid + 1) * (long long) num_ghosts) / (long long) nact);
                    auto &my_hits = thread_hits[(size_t) tid];
                    int *my_cnt = t_counts[(size_t) tid].data();
                    for (int g = g_lo; g < g_hi; g++) {
                        if (__atomic_load_n(&oom, __ATOMIC_RELAXED)) {break;}
                        const int t = home_rank[g];
                        for (int c = 0; c < N; c++) {
                            const ghost_writeback_callback *cb = bundle->callbacks[c];
                            if (cb->delta_for_ghost(cb->ctx, g, num_local)) {
                                my_cnt[c * NTask + t]++;
                                try {
                                    my_hits.push_back(WritebackHit{g, c});
                                } catch (const std::bad_alloc &) {
                                    __atomic_store_n(&oom, 1, __ATOMIC_RELAXED);
                                    break;
                                }
                            }
                        }
                    }
                } else {
                    __atomic_store_n(&oom, 1, __ATOMIC_RELAXED);
                }
            }
            if (!oom && actual_nthr > 0 && actual_nthr <= nthr) {
                thread_hits.resize((size_t) actual_nthr);
                for (int th = 0; th < actual_nthr; th++) {
                    const int *tc = t_counts[(size_t) th].data();
                    for (int k = 0; k < N * NTask; k++) {send_count[k] += tc[k];}
                }
                have_compact_hits = true;
            } else {
                thread_hits.clear();
            }
        }
#endif
    }
    if (send_count && !have_compact_hits && num_ghosts > 0) {
        try {
            thread_hits.resize(1);
            auto &hits = thread_hits[0];
            for (int g = 0; g < num_ghosts; g++) {
                const int t = home_rank[g];
                for (int c = 0; c < N; c++) {
                    const ghost_writeback_callback *cb = bundle->callbacks[c];
                    if (cb->delta_for_ghost(cb->ctx, g, num_local)) {
                        send_count[c * NTask + t]++;
                        hits.push_back(WritebackHit{g, c});
                    }
                }
            }
            have_compact_hits = true;
        } catch (const std::bad_alloc &) {
            thread_hits.clear();
            memset(send_count, 0, (size_t) N * (size_t) NTask * sizeof(int));
            for (int g = 0; g < num_ghosts; g++) {
                const int t = home_rank[g];
                for (int c = 0; c < N; c++) {
                    const ghost_writeback_callback *cb = bundle->callbacks[c];
                    if (cb->delta_for_ghost(cb->ctx, g, num_local)) {
                        send_count[c * NTask + t]++;
                    }
                }
            }
        }
    }

    /* Local record count = total records this rank will send. Captured here
     * (before send_count is freed below) for the optional rank-0 traffic
     * print after the apply pass. Global SUM == global received (matter
     * conservation in the alltoallv), so one MPI_Reduce gives both numbers. */
    long long local_records_sent = 0;
    if (send_count) {
        for (int c = 0; c < N; c++) {
            for (int t = 0; t < NTask; t++) {
                local_records_sent += send_count[c * NTask + t];
            }
        }
    }

    /* ---- Per-rank send byte counts, displacements, and count-exchange buffers
     * (all checked collectively in one MPI_Allreduce so the happy path pays zero
     * extra global synchronizations). */
    int *send_bytes     = send_count ? (int *) calloc(NTask, sizeof(int)) : NULL;
    int *send_byte_disp = send_count ? (int *) malloc(NTask * sizeof(int)) : NULL;
    size_t *cb_off      = send_count ? (size_t *) calloc((size_t)N * NTask, sizeof(size_t)) : NULL;
    int *alltoall_send  = send_count ? (int *) malloc((size_t)NTask * N * sizeof(int)) : NULL;
    int *alltoall_recv  = send_count ? (int *) malloc((size_t)NTask * N * sizeof(int)) : NULL;
    int *recv_count     = send_count ? (int *) calloc((size_t)N * NTask, sizeof(int)) : NULL;
    int send_layout_ok  = (send_count && send_bytes && send_byte_disp && cb_off
                           && alltoall_send && alltoall_recv && recv_count) ? 1 : 0;
    size_t total_send_bytes = 0;
    if (send_layout_ok) {
        for (int t = 0; t < NTask; t++) {
            size_t running = 0;
            for (int c = 0; c < N; c++) {
                const size_t ds = bundle->callbacks[c]->delta_size;
                const size_t cnt = (size_t)send_count[c * NTask + t];
                if (ds > 0 && cnt > ((size_t)INT_MAX - running) / ds) {send_layout_ok = 0; break;}
                cb_off[c * NTask + t] = running;
                running += cnt * ds;
            }
            if (!send_layout_ok || running > (size_t)INT_MAX - total_send_bytes) {send_layout_ok = 0; break;}
            send_bytes[t] = (int)running;
            send_byte_disp[t] = (int)total_send_bytes;
            total_send_bytes += running;
        }
    }
    char *send_buf = send_layout_ok ? (char *) malloc(total_send_bytes > 0 ? total_send_bytes : 1) : NULL;
    int *pack_progress = send_layout_ok ? (int *) calloc((size_t)N * NTask, sizeof(int)) : NULL;
    if (!send_buf || !pack_progress) {send_layout_ok = 0;}
    {
        int wb_flags_local[2]  = {send_layout_ok ? 0 : 1, (local_records_sent > 0) ? 1 : 0};
        int wb_flags_global[2] = {0, 0};
        MPI_Allreduce(wb_flags_local, wb_flags_global, 2, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (wb_flags_global[0]) {
            if (!send_layout_ok) {
                fprintf(stderr, "ghost_writeback_end_bundle: rank %d send/count layout overflow or OOM (total_send_bytes=%zu)\n",
                        ThisTask, total_send_bytes);
                fflush(stderr);
            }
            free(pack_progress); free(send_buf); free(recv_count); free(alltoall_recv); free(alltoall_send);
            free(cb_off); free(send_byte_disp); free(send_bytes); free(send_count);
            thread_hits.clear(); thread_hits.shrink_to_fit();
            endrun(7741);
            gizmo_exit_bad_stop_if_requested("ghost_writeback:send_layout");
            return;
        }
        if (!wb_flags_global[1]) {
            /* Zero ghost modifications on every rank: skip Alltoall, 2nd Allreduce,
             * Alltoallv, apply pass, arena_invalidate, and status MPI_Reduce. */
            free(pack_progress); free(send_buf); free(recv_count); free(alltoall_recv); free(alltoall_send);
            free(cb_off); free(send_byte_disp); free(send_bytes); free(send_count);
            thread_hits.clear(); thread_hits.shrink_to_fit();
            for (int c = 0; c < N; c++) {
                const ghost_writeback_callback *cb = bundle->callbacks[c];
                cb->cleanup(cb->ctx);
            }
            return;
        }
    }

    /* ---- SINGLE PACK PASS over recorded hits (or full scan fallback on OOM).
     * Per-(c, t) progress counters track how many cb-c records have already been
     * packed for rank t inside its segment. */
    if (have_compact_hits) {
        for (size_t th = 0; th < thread_hits.size(); th++) {
            const auto &hits = thread_hits[th];
            for (size_t hi = 0; hi < hits.size(); hi++) {
                const int g = hits[hi].g;
                const int c = hits[hi].c;
                const int t = home_rank[g];
                const ghost_writeback_callback *cb = bundle->callbacks[c];
                const size_t ds = cb->delta_size;
                const int p = pack_progress[c * NTask + t]++;
                const size_t offset = (size_t)send_byte_disp[t]
                                    + cb_off[c * NTask + t]
                                    + (size_t)p * ds;
                cb->pack_delta(cb->ctx, g, num_local, send_buf + offset);
            }
        }
    } else {
        for (int g = 0; g < num_ghosts; g++) {
            int t = home_rank[g];
            for (int c = 0; c < N; c++) {
                const ghost_writeback_callback *cb = bundle->callbacks[c];
                if (cb->delta_for_ghost(cb->ctx, g, num_local)) {
                    const size_t ds = cb->delta_size;
                    int p = pack_progress[c * NTask + t]++;
                    size_t offset = (size_t)send_byte_disp[t]
                                  + cb_off[c * NTask + t]
                                  + (size_t)p * ds;
                    cb->pack_delta(cb->ctx, g, num_local, send_buf + offset);
                }
            }
        }
    }
    /* Release per-thread hit lists before allocating receive buffers. */
    thread_hits.clear();
    thread_hits.shrink_to_fit();
    free(pack_progress);
    free(cb_off);

    /* ---- ONE MPI_Alltoall on the count matrix (buffers already allocated and
     * collectively verified above). Each rank sends N integers (one per callback)
     * to every other rank; receiver gets the per-cb counts arriving FROM each rank. */
    for (int t = 0; t < NTask; t++) {
        for (int c = 0; c < N; c++) {
            alltoall_send[t * N + c] = send_count[c * NTask + t];
        }
    }
    MPI_Alltoall(alltoall_send, N, MPI_INT, alltoall_recv, N, MPI_INT, MPI_COMM_WORLD);
    /* Untranspose to recv_count[c * NTask + t] = # cb-c records arriving from rank t. */
    for (int t = 0; t < NTask; t++) {
        for (int c = 0; c < N; c++) {
            recv_count[c * NTask + t] = alltoall_recv[t * N + c];
        }
    }
    free(alltoall_send); free(alltoall_recv);

    /* ---- Per-rank recv byte counts and displacements (checked in size_t against INT_MAX). */
    int *recv_bytes     = (int *) calloc(NTask, sizeof(int));
    int *recv_byte_disp = (int *) malloc(NTask * sizeof(int));
    int recv_layout_ok = (recv_count && recv_bytes && recv_byte_disp) ? 1 : 0;
    size_t total_recv_bytes = 0;
    if (recv_layout_ok) {
        for (int t = 0; t < NTask; t++) {
            size_t running = 0;
            for (int c = 0; c < N; c++) {
                const size_t ds = bundle->callbacks[c]->delta_size;
                const size_t cnt = (size_t)recv_count[c * NTask + t];
                if (ds > 0 && cnt > ((size_t)INT_MAX - running) / ds) {recv_layout_ok = 0; break;}
                running += cnt * ds;
            }
            if (!recv_layout_ok || running > (size_t)INT_MAX - total_recv_bytes) {recv_layout_ok = 0; break;}
            recv_bytes[t] = (int)running;
            recv_byte_disp[t] = (int)total_recv_bytes;
            total_recv_bytes += running;
        }
    }
    char *recv_buf = recv_layout_ok ? (char *) malloc(total_recv_bytes > 0 ? total_recv_bytes : 1) : NULL;
    if (!recv_buf) {recv_layout_ok = 0;}
    {
        int recv_ok_all = 0;
        MPI_Allreduce(&recv_layout_ok, &recv_ok_all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
        if (!recv_ok_all) {
            if (!recv_layout_ok) {
                fprintf(stderr, "ghost_writeback_end_bundle: rank %d recv byte layout overflow or OOM (total_recv_bytes=%zu)\n",
                        ThisTask, total_recv_bytes);
                fflush(stderr);
            }
            free(recv_buf); free(recv_byte_disp); free(recv_bytes); free(recv_count);
            free(send_buf); free(send_bytes); free(send_byte_disp); free(send_count);
            endrun(7741);
            gizmo_exit_bad_stop_if_requested("ghost_writeback:recv_layout");
            return;
        }
    }

    /* ---- ONE sparse P2P Alltoallv on the byte stream (size = 1). */
    gizmo_mpi_alltoallv_p2p(send_buf, send_bytes, send_byte_disp,
                            recv_buf, recv_bytes, recv_byte_disp,
                            1, MPI_COMM_WORLD);
    free(send_buf); free(send_bytes); free(send_byte_disp); free(send_count);

    /* ---- SINGLE APPLY PASS over received bytes. For each rank-t segment
     * (in canonical rank order), demultiplex by callback in canonical
     * bundle order using the per-cb-per-rank recv_count. */
    for (int t = 0; t < NTask; t++) {
        size_t cb_base = (size_t)recv_byte_disp[t];
        for (int c = 0; c < N; c++) {
            const ghost_writeback_callback *cb = bundle->callbacks[c];
            const size_t ds = cb->delta_size;
            int n_records = recv_count[c * NTask + t];
            for (int r = 0; r < n_records; r++) {
                const void *rec = recv_buf + cb_base + (size_t)r * ds;
                cb->apply_delta(cb->ctx, rec);
                ghost_writeback_mark_tsub_mirror(rec);
                /* A loop that changes its neighbours' velocities has the runner
                 * arm the motion-target set for its writeback: the owner this
                 * delta landed on is then a particle whose bound must be raised.
                 * Every delta record begins with its home index (the callbacks'
                 * contract, ghost_writeback.h). */
                if(gx_motion_target_armed()) {gx_motion_target_mark_host(*(const int *)rec);}
            }
            cb_base += (size_t)n_records * ds;
        }
    }

    free(recv_buf); free(recv_bytes); free(recv_byte_disp); free(recv_count);

    /* Per-callback cleanup, then exactly-once arena_invalidate. */
    for (int c = 0; c < N; c++) {
        const ghost_writeback_callback *cb = bundle->callbacks[c];
        cb->cleanup(cb->ctx);
    }
    gpu_particles_arena_invalidate();

    /* Rank-0 traffic print, on status steps only (the reduction exists only to feed it, and the
     * gate is the same on every task). Bundles without a loop_name stay silent. The record count
     * is summed over tasks so rank 0 reports total traffic, not just its own share. */
    if (bundle->loop_name != nullptr && PRINT_STATUS_THIS_STEP) {
        long long global_records = 0;
        MPI_Reduce(&local_records_sent, &global_records, 1, MPI_LONG_LONG,
                   MPI_SUM, 0, MPI_COMM_WORLD);
        if (global_records > 0) {
            PRINT_STATUS("  Ghost writeback (%s): %lld records exchanged (global, sent==received)",
                         bundle->loop_name, global_records);
        }
    }
}



/* --- AGSForce variant (RETIRED) -----------------------------------------
 * The standalone ghost_writeback_{zero_,}agsforce path was retired when
 * AgsForceSpec migrated to the generic ghost_writeback bundle scaffold
 * (PARTICLE_ADD_VEC3 on Vel/dp, PARTICLE_ADD on NInteractions, PARTICLE_MAX
 * on wakeup) wired up directly in gravity/ags_force_loop.cc. Deleted once
 * migrated; no callers remained. */




/* --- SwallowTime variant (RETIRED) --------------------------------------
 * The ghost_writeback_{zero_,}swallowtime compatibility wrappers were
 * retired once SinkEnv1Spec migrated to the generic bundle scaffold:
 * sinks/sink_env1_loop.cc reverse-communicates SwallowTime via a
 * PARTICLE_MIN(particle_data::SwallowTime) manifest op. No callers
 * remained; the singleton-bundle wrappers and their ghost_writeback_ops.h
 * include were deleted with them. */


/* ThermalFB snapshot-based ghost_writeback_thermalfb / ghost_writeback_zero_thermalfb
 * retired; replaced by generic bundle in thermal_fb_loop.cc. */




/* --- MechFB variant (RETIRED) -------------------------------------------
 * The ghost_writeback_mechfb compatibility wrapper was retired once the
 * legacy galaxy_sf/mechanical_fb_gpu.cc evaluator was deleted: MechFBSpec
 * in galaxy_sf/mechfb_loop.cc owns the per-gas MechFBGasDelta reverse-comm
 * via its mechfb_writeback_detail custom generic-bundle callback. No
 * callers remained. */


    /* --- Grain backreaction variant (RETIRED) --------------------------------
     * The ghost_writeback_{zero_,}grainbackrx compatibility wrappers were
     * retired once GrainBackrxSpec migrated to the generic bundle scaffold:
     * solids/grain_physics_loop.cc reverse-communicates the grain_backrx
     * j-writes (Vel/VelPred/dp + Grain_AccelTimeMin min-update, plus the
     * GRAIN_EVOLUTION COND/SUBL fields) via the generic ghost-writeback
     * bundle. The multifluid GRAIN_FLUID-gate removal is captured upstream
     * via DO_FLUID_ALTSPECIES_DRAG_CALCULATION on grain_physics_loop.{cc,h}. */



/* RadFBRP variant retired.
 * RadFBRPSpec in galaxy_sf/radfb_rp_loop.{h,cc} now owns the j-side
 * reverse-comm via the generic ghost-writeback bundle (PARTICLE_ADD_VEC3
 * on Vel/dp + GAS_ADD_VEC3 on VelPred). */

/* RT source injection variant retired.
 * RtSrcInjectionSpec in
 * radiation/rt_source_injection_loop.{h,cc} now owns the j-side
 * reverse-comm via the generic ghost-writeback bundle. Three new
 * generic ops added at the same time to mesh/ghost_writeback_ops.h
 * (GAS_ADD_ARRAY, GAS_ADD_2D, GAS_ADD_VEC3_ARRAY) cover the field
 * shapes the legacy bespoke snapshot-diff handled: Rad_Je / Rad_E_gamma /
 * Rad_E_gamma_Pred (gas-side 1D), Rad_Intensity[/Pred] (gas-side 2D),
 * Rad_Flux[/Pred] (gas-side array-of-Vec3). */


/* --- Ghost-write detector (debug builds only) ----------------------------- */

#ifdef GIZMO_GPU_ARENA_DEBUG

static struct particle_data *gwd_P_snap = NULL;
static struct gas_cell_data *gwd_CellP_snap = NULL;
static int gwd_n_snap = 0;
static int gwd_local_at_snap = 0;
static int gwd_wb_count_at_snap = 0;
static int gwd_wb_count = 0;
static const char *gwd_kernel = "(none)";
static int gwd_active = 0;

void ghost_write_detector_register_writeback(void) { gwd_wb_count++; }

/* Re-snapshot ghost P/CellP at the current state. Called by gpu_ngb_list_build
 * after its lazy-drift loop updates Ti_current + Pos on touched ghost slots —
 * those updates are NOT a "kernel write" the detector should flag (they're
 * caller-side predicted-state setup), so we move the comparison baseline to
 * the post-drift state. The remaining detector window (kernel + scatter) then
 * catches any genuine kernel-side writes that need a writeback.
 *
 * CellP may be NULL when this fires for a DM/sidm/CBE-only run with no gas
 * particles allocated (AgsDensity opted into the detector via the default
 * runner hook, and AgsDensity is the first detector
 * client that can run with CellP unallocated). Skip the CellP snapshot in
 * that case; the gwd_CellP_snap pointer stays NULL from begin(). */
void ghost_write_detector_resnapshot_after_lazy_drift(void)
{
    if(!gwd_active) return;
    if(gwd_n_snap <= 0) return;
    int local = ghost_get_num_local();
    int n = ghost_get_num_ghosts();
    /* If layout changed mid-window we already can't compare — leave the
     * snapshot alone; the original alarm logic handles it. */
    if(local != gwd_local_at_snap || n != gwd_n_snap) return;
    memcpy(gwd_P_snap,    P     + local, n * sizeof(struct particle_data));
    if(CellP != NULL && gwd_CellP_snap != NULL) {
        memcpy(gwd_CellP_snap, CellP + local, n * sizeof(struct gas_cell_data));
    }
}

void ghost_write_detector_begin(const char *kernel_name)
{
    if(NTask <= 1) return;
    int n = ghost_get_num_ghosts();
    if(n <= 0) return;
    int local = ghost_get_num_local();
    if(gwd_active) {
        /* Nested begin without an end — programmer error. */
        fprintf(stderr, "[ghost_write_detector] nested begin('%s') while '%s' still active\n",
                kernel_name ? kernel_name : "(null)", gwd_kernel);
        endrun(91234);
    }
    /* new[], not malloc: particle_data is over-aligned (32 bytes) and malloc
     * cannot honour that. These cross function boundaries, so the LIFO arena is
     * not an option; new[] aligns an over-aligned type on its own. */
    gwd_P_snap = new struct particle_data[n];
    memcpy(gwd_P_snap, P + local, n * sizeof(struct particle_data));
    /* CellP=NULL guard: DM-only / sidm-only / CBE-only runs have no gas
     * particles and no CellP backing. The detector was added via the
     * default runner hook for AgsDensity, which is the first
     * detector client that can fire with CellP unallocated. Leave
     * gwd_CellP_snap=NULL in that case; end() skips the CellP memcmp. */
    if(CellP != NULL) {
        gwd_CellP_snap = new struct gas_cell_data[n];
        memcpy(gwd_CellP_snap, CellP + local, n * sizeof(struct gas_cell_data));
    } else {
        gwd_CellP_snap = NULL;
    }
    gwd_n_snap = n;
    gwd_local_at_snap = local;
    gwd_wb_count_at_snap = gwd_wb_count;
    gwd_kernel = kernel_name ? kernel_name : "(unnamed)";
    gwd_active = 1;
}

void ghost_write_detector_end(void)
{
    if(!gwd_active) return;
    int wb_ran = (gwd_wb_count > gwd_wb_count_at_snap);
    if(!wb_ran) {
        /* Use the local count captured at begin(); if it changed, ghost layout
         * was rebuilt mid-window — treat as a write-detection failure. */
        int local_now = ghost_get_num_local();
        int n_now = ghost_get_num_ghosts();
        int n_diff = 0, first_diff = -1;
        if(local_now == gwd_local_at_snap && n_now == gwd_n_snap) {
            /* CellP comparison skipped when CellP wasn't allocated at begin()
             * (DM/sidm/CBE-only runs); the gwd_CellP_snap pointer is NULL
             * in that case and there is nothing to diff. */
            int cellp_ok = (CellP != NULL && gwd_CellP_snap != NULL);
            for(int g = 0; g < gwd_n_snap; g++) {
                int p_diff = (memcmp(&P[gwd_local_at_snap + g], &gwd_P_snap[g], sizeof(struct particle_data)) != 0);
                int c_diff = cellp_ok &&
                             (memcmp(&CellP[gwd_local_at_snap + g], &gwd_CellP_snap[g], sizeof(struct gas_cell_data)) != 0);
                if(p_diff || c_diff) { n_diff++; if(first_diff < 0) first_diff = g; }
            }
        } else {
            n_diff = -1; /* layout changed — can't compare */
        }
        if(n_diff != 0) {
            fprintf(stderr, "[ghost_write_detector] kernel '%s' modified ghost particles "
                    "but no ghost_writeback_* was called.\n"
                    "  ghost_count_at_begin=%d, local_at_begin=%d, ghost_count_now=%d, local_now=%d, "
                    "first_differing_ghost_index=%d, n_diff=%d\n"
                    "  → either add a ghost_writeback call, or confirm this kernel is read-only on j.\n",
                    gwd_kernel, gwd_n_snap, gwd_local_at_snap, n_now, local_now,
                    first_diff, n_diff);
            /* Byte-level diff for the first differing slot — narrows down
             * which struct field the kernel mutated. */
            if(first_diff >= 0) {
                const unsigned char *cur_P = (const unsigned char *) &P[gwd_local_at_snap + first_diff];
                const unsigned char *snap_P = (const unsigned char *) &gwd_P_snap[first_diff];
                size_t sz = sizeof(struct particle_data);
                size_t first_byte = (size_t)-1, last_byte = 0, diff_bytes = 0;
                for(size_t b = 0; b < sz; b++) {
                    if(cur_P[b] != snap_P[b]) {
                        if(first_byte == (size_t)-1) first_byte = b;
                        last_byte = b; diff_bytes++;
                    }
                }
                fprintf(stderr, "  P[]: diff at bytes [%zu..%zu], %zu bytes total within sizeof(particle_data)=%zu\n",
                        first_byte, last_byte, diff_bytes, sz);
                if(first_byte != (size_t)-1) {
                    fprintf(stderr, "  P[].first_byte = 0x%02x → 0x%02x (snap → now)\n",
                            snap_P[first_byte], cur_P[first_byte]);
                }
                if(CellP != NULL && gwd_CellP_snap != NULL) {
                    const unsigned char *cur_C = (const unsigned char *) &CellP[gwd_local_at_snap + first_diff];
                    const unsigned char *snap_C = (const unsigned char *) &gwd_CellP_snap[first_diff];
                    size_t sc = sizeof(struct gas_cell_data);
                    size_t first_byteC = (size_t)-1, last_byteC = 0, diff_bytesC = 0;
                    for(size_t b = 0; b < sc; b++) {
                        if(cur_C[b] != snap_C[b]) {
                            if(first_byteC == (size_t)-1) first_byteC = b;
                            last_byteC = b; diff_bytesC++;
                        }
                    }
                    fprintf(stderr, "  CellP[]: diff at bytes [%zu..%zu], %zu bytes total within sizeof(gas_cell_data)=%zu\n",
                            first_byteC, last_byteC, diff_bytesC, sc);
                }
            }
            endrun(91234);
        }
    }
    delete[] gwd_P_snap;     gwd_P_snap = NULL;
    delete[] gwd_CellP_snap; gwd_CellP_snap = NULL;
    gwd_n_snap = 0;
    gwd_active = 0;
}

#endif /* GIZMO_GPU_ARENA_DEBUG */
