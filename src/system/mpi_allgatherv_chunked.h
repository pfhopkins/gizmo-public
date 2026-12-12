/* mpi_allgatherv_chunked.h — overflow-safe wrapper around MPI_Allgatherv.
 *
 * Small calls (<= 64 KiB), dense calls on non-power-of-2 communicators (within
 * INT_MAX bytes), and medium dense calls (<= 4 MiB) use a single native
 * MPI_Allgatherv with MPI_BYTE whenever byte counts and displacements fit in
 * 32-bit int, falling back lazily to a contiguous derived datatype only when a
 * byte offset exceeds INT_MAX (or a rank-local scratch allocation fails at
 * >2048 ranks; n * elem_size entries of MPI_BYTE have the same MPI type
 * signature as n entries of MPI_Type_contiguous(elem_size, MPI_BYTE)).
 *
 * Larger dense power-of-2 calls (> 4 MiB), sparse calls (> 64 KiB with any
 * zero-count rank), and > INT_MAX-byte calls use byte-chunked point-to-point /
 * broadcast paths over MPI_BYTE: single-contributor and <= 4-contributor
 * MPI_Bcast, log2(P)-step in-place MPI_Sendrecv recursive doubling for
 * power-of-2 communicators with contiguous prefix-sum layouts, and a
 * zero-scratch ring fallback for arbitrary communicators or non-contiguous
 * layouts. This avoids Cray MPICH 9.1.0's MPI_Allgatherv regressions on
 * zero-count/large exchanges while matching optimal O(log P) latency and full
 * NIC bandwidth, with transparent 1 GiB chunking past INT_MAX bytes. */

#ifndef MPI_ALLGATHERV_CHUNKED_H
#define MPI_ALLGATHERV_CHUNKED_H

#include <limits.h>
#include <mpi.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "tags.h"

/* Fail-fast SSOT (core/gizmo_fatal.{h,cc}); matches mpi_alltoallv_typed.h and
 * core/gizmo_fatal.cc:128-146 (never touch MPI again after an MPI error). */
[[noreturn]] void gizmo_fatal_fast_exit(int code, const char *reason_static);

/* Node-lane communicators initialized once at startup by gizmo_node_comm_init() (system/mpi_util.cc),
 * and collective node host-memory headroom admission check (system/memory_ledger.cc). */
extern MPI_Comm GizmoNodeComm;
extern MPI_Comm GizmoNodeLaneComm;
extern int GizmoUniformNodeSize;
extern int GizmoNodeCount;
extern int GizmoNodeStripeAllgatherOk;
int gizmo_node_headroom_admits(long long bytes_this_rank);

static constexpr uint64_t GIZMO_ALLGATHERV_P2P_DENSE_BYTES  = 4ULL * 1024ULL * 1024ULL;
static constexpr uint64_t GIZMO_ALLGATHERV_P2P_SPARSE_BYTES = 64ULL * 1024ULL;
static constexpr uint64_t GIZMO_ALLGATHERV_P2P_CHUNK_BYTES  = 1ULL << 30; /* 1 GiB <= INT_MAX */
/* Striped Allgatherv trades log2(P) flat hops for log2(K)+log2(N)+K-1 hops while cutting off-node
 * wire traffic by Kx across all node NICs; only profitable at >= 16 nodes and >= 32 MiB payloads
 * (e.g. 128N g_cluster_all ~140 MiB), keeping smaller/8N calls on flat recursive doubling. */
static constexpr uint64_t GIZMO_ALLGATHERV_STRIPE_MIN_BYTES = 32ULL * 1024ULL * 1024ULL;
static constexpr int      GIZMO_ALLGATHERV_STRIPE_MIN_NODES = 16;

static inline void gizmo_mpi_allgatherv_ensure_elem_type(MPI_Datatype *elem_type, size_t elem_size)
{
    if(*elem_type != MPI_DATATYPE_NULL) {return;}
    int rc = MPI_SUCCESS;
    if((rc = MPI_Type_contiguous((int) elem_size, MPI_BYTE, elem_type)) != MPI_SUCCESS)
        gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Type_contiguous failed");
    if((rc = MPI_Type_commit(elem_type)) != MPI_SUCCESS)
        gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Type_commit failed");
}

static inline void gizmo_mpi_bcast_bytes(char *buf, uint64_t len, int root, MPI_Comm comm)
{
    uint64_t done = 0;
    int rc = MPI_SUCCESS;
    while(done < len)
    {
        const uint64_t rem = len - done;
        const int bc = (rem > GIZMO_ALLGATHERV_P2P_CHUNK_BYTES) ? (int) GIZMO_ALLGATHERV_P2P_CHUNK_BYTES : (int) rem;
        if((rc = MPI_Bcast(buf + (size_t) done, bc, MPI_BYTE, root, comm)) != MPI_SUCCESS)
            gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Bcast failed");
        done += (uint64_t) bc;
    }
}

static inline void gizmo_mpi_sendrecv_bytes(const char *sbuf,
                                            uint64_t    slen,
                                            int         dst,
                                            char       *rbuf,
                                            uint64_t    rlen,
                                            int         src,
                                            int         tag,
                                            MPI_Comm    comm)
{
    uint64_t sent = 0, recvd = 0;
    int rc = MPI_SUCCESS;
    while(sent < slen || recvd < rlen)
    {
        const uint64_t srem = slen - sent;
        const uint64_t rrem = rlen - recvd;
        const int sc = (srem > GIZMO_ALLGATHERV_P2P_CHUNK_BYTES) ? (int) GIZMO_ALLGATHERV_P2P_CHUNK_BYTES : (int) srem;
        const int rcnt = (rrem > GIZMO_ALLGATHERV_P2P_CHUNK_BYTES) ? (int) GIZMO_ALLGATHERV_P2P_CHUNK_BYTES : (int) rrem;
        if(sc > 0 && rcnt > 0)
        {
            if((rc = MPI_Sendrecv((void *) (sbuf + (size_t) sent), sc, MPI_BYTE, dst, tag,
                                  rbuf + (size_t) recvd, rcnt, MPI_BYTE, src, tag,
                                  comm, MPI_STATUS_IGNORE)) != MPI_SUCCESS)
                gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Sendrecv failed");
        }
        else if(sc > 0)
        {
            if((rc = MPI_Send((void *) (sbuf + (size_t) sent), sc, MPI_BYTE, dst, tag, comm)) != MPI_SUCCESS)
                gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Send failed");
        }
        else if(rcnt > 0)
        {
            if((rc = MPI_Recv(rbuf + (size_t) recvd, rcnt, MPI_BYTE, src, tag, comm, MPI_STATUS_IGNORE)) != MPI_SUCCESS)
                gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Recv failed");
        }
        sent += (uint64_t) sc;
        recvd += (uint64_t) rcnt;
    }
}

static inline void gizmo_mpi_allgatherv_typed(const void *sendbuf,
                                              int         sendcount,
                                              void       *recvbuf,
                                              const int  *recvcounts,
                                              const int  *recvdispls,
                                              size_t      elem_size,
                                              MPI_Comm    comm)
{
    if(elem_size == 0) {return;}
    if(elem_size > (size_t) INT_MAX)
        gizmo_fatal_fast_exit(90009101, "gizmo_mpi_allgatherv_typed: elem_size exceeds INT_MAX");

    int ntask = 0, my_rank = 0, rc = MPI_SUCCESS;
    if((rc = MPI_Comm_size(comm, &ntask)) != MPI_SUCCESS)
        gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Comm_size failed");
    if((rc = MPI_Comm_rank(comm, &my_rank)) != MPI_SUCCESS)
        gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Comm_rank failed");
    if(ntask <= 0) {return;}

    const int in_place = (sendbuf == MPI_IN_PLACE);
    if(!in_place && sendcount < 0)
        gizmo_fatal_fast_exit(90009102, "gizmo_mpi_allgatherv_typed: negative sendcount");

    const uint64_t elem_u64 = (uint64_t) elem_size;
    uint64_t total_elems = 0;
    uint64_t max_byte_end = 0;
    int any_zero = 0;
    int nonzero_ranks = 0;
    int only_rank = -1;
    for(int r = 0; r < ntask; r++)
    {
        if(recvcounts[r] < 0 || (recvcounts[r] > 0 && recvdispls[r] < 0))
            gizmo_fatal_fast_exit(90009103, "gizmo_mpi_allgatherv_typed: negative count or displacement");
        if(recvcounts[r] == 0)
        {
            any_zero = 1;
        }
        else
        {
            nonzero_ranks++;
            only_rank = r;
            total_elems += (uint64_t) recvcounts[r];
            const uint64_t end_elem = (uint64_t) recvdispls[r] + (uint64_t) recvcounts[r];
            const uint64_t end_byte = (end_elem > UINT64_MAX / elem_u64) ? UINT64_MAX : (end_elem * elem_u64);
            if(end_byte > max_byte_end) {max_byte_end = end_byte;}
        }
    }
    if(!in_place && sendcount != recvcounts[my_rank])
        gizmo_fatal_fast_exit(90009104, "gizmo_mpi_allgatherv_typed: sendcount != recvcounts[my_rank]");
    if(total_elems == 0) {return;}

    const uint64_t total_bytes = (total_elems > UINT64_MAX / elem_u64) ? UINT64_MAX : (total_elems * elem_u64);
    const int is_pow2 = ((ntask & (ntask - 1)) == 0);
    /* Routing depends strictly on recvcounts[] and ntask, which MPI requires all ranks to agree on.
     * Dense non-power-of-2 calls within INT_MAX stay on native MPI_Allgatherv to avoid O(P) ring fallback. */
    const int use_p2p = (ntask > 1) && ((any_zero && total_bytes > GIZMO_ALLGATHERV_P2P_SPARSE_BYTES)
                                        || (is_pow2 && total_bytes > GIZMO_ALLGATHERV_P2P_DENSE_BYTES)
                                        || (total_bytes > (uint64_t) INT_MAX));

    static const char dummy_byte = 0;

    if(!use_p2p)
    {
        MPI_Datatype elem_type = MPI_DATATYPE_NULL;
        int stack_buf[4096];
        int *heap_buf = NULL;
        int *sc_counts = NULL;
        int *sc_displs = NULL;

        if(elem_size > 1 && max_byte_end <= (uint64_t) INT_MAX)
        {
            if(ntask <= 2048)
            {
                sc_counts = stack_buf;
                sc_displs = stack_buf + ntask;
            }
            else
            {
                heap_buf = (int *) malloc(2 * (size_t) ntask * sizeof(int));
                if(heap_buf != NULL)
                {
                    sc_counts = heap_buf;
                    sc_displs = heap_buf + ntask;
                }
            }
        }

        if(elem_size == 1)
        {
            if(in_place)
            {
                if((rc = MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL,
                                        recvbuf, (int *) recvcounts, (int *) recvdispls,
                                        MPI_BYTE, comm)) != MPI_SUCCESS)
                    gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Allgatherv(in_place, byte) failed");
            }
            else
            {
                const void *sb = (sendcount > 0) ? sendbuf : &dummy_byte;
                if((rc = MPI_Allgatherv((void *) sb, sendcount, MPI_BYTE,
                                        recvbuf, (int *) recvcounts, (int *) recvdispls,
                                        MPI_BYTE, comm)) != MPI_SUCCESS)
                    gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Allgatherv(byte) failed");
            }
        }
        else if(sc_counts != NULL)
        {
            for(int r = 0; r < ntask; r++)
            {
                sc_counts[r] = (int) ((uint64_t) recvcounts[r] * elem_u64);
                sc_displs[r] = (recvcounts[r] > 0) ? (int) ((uint64_t) recvdispls[r] * elem_u64) : 0;
            }
            if(in_place)
            {
                if((rc = MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL,
                                        recvbuf, sc_counts, sc_displs,
                                        MPI_BYTE, comm)) != MPI_SUCCESS)
                    gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Allgatherv(in_place, byte) failed");
            }
            else
            {
                const int send_bytes = (int) ((uint64_t) sendcount * elem_u64);
                const void *sb = (send_bytes > 0) ? sendbuf : &dummy_byte;
                if((rc = MPI_Allgatherv((void *) sb, send_bytes, MPI_BYTE,
                                        recvbuf, sc_counts, sc_displs,
                                        MPI_BYTE, comm)) != MPI_SUCCESS)
                    gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Allgatherv(byte) failed");
            }
        }
        else
        {
            gizmo_mpi_allgatherv_ensure_elem_type(&elem_type, elem_size);
            if(in_place)
            {
                if((rc = MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL,
                                        recvbuf, (int *) recvcounts, (int *) recvdispls,
                                        elem_type, comm)) != MPI_SUCCESS)
                    gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Allgatherv(in_place) failed");
            }
            else
            {
                const void *sb = (sendcount > 0) ? sendbuf : &dummy_byte;
                if((rc = MPI_Allgatherv((void *) sb, sendcount, elem_type,
                                        recvbuf, (int *) recvcounts, (int *) recvdispls,
                                        elem_type, comm)) != MPI_SUCCESS)
                    gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Allgatherv failed");
            }
        }

        free(heap_buf);
        if(elem_type != MPI_DATATYPE_NULL)
        {
            if((rc = MPI_Type_free(&elem_type)) != MPI_SUCCESS)
                gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: MPI_Type_free failed");
        }
        return;
    }

    /* Seed own slice into recvbuf for the chosen flat/broadcast/ring route. */
    auto seed_own_slice = [&]() {
        if(!in_place && recvcounts[my_rank] > 0)
        {
            const uint64_t my_bytes = (uint64_t) recvcounts[my_rank] * elem_u64;
            char *my_dst = (char *) recvbuf + (size_t) ((uint64_t) recvdispls[my_rank] * elem_u64);
            memmove(my_dst, sendbuf, (size_t) my_bytes);
        }
    };

    /* Single-contributor fast path: one byte-chunked MPI_Bcast avoids all ring/doubling hops. */
    if(nonzero_ranks == 1)
    {
        seed_own_slice();
        const uint64_t r_bytes = (uint64_t) recvcounts[only_rank] * elem_u64;
        char *dst = (char *) recvbuf + (size_t) ((uint64_t) recvdispls[only_rank] * elem_u64);
        gizmo_mpi_bcast_bytes(dst, r_bytes, only_rank, comm);
        return;
    }

    /* Power-of-2 communicators with contiguous prefix-sum layouts run in log2(P) in-place steps. */
    if(is_pow2)
    {
        int is_contig_local = (total_bytes != UINT64_MAX) ? 1 : 0;
        if(is_contig_local)
        {
            uint64_t run_elems = 0;
            for(int r = 0; r < ntask; r++)
            {
                if(recvcounts[r] > 0 && (uint64_t) recvdispls[r] != run_elems)
                {
                    is_contig_local = 0;
                    break;
                }
                run_elems += (uint64_t) recvcounts[r];
            }
        }

        uint64_t stack_prefix[2049];
        uint64_t *heap_prefix = NULL;
        uint64_t *prefix_bytes = NULL;
        if(is_contig_local)
        {
            if(ntask <= 2048)
            {
                prefix_bytes = stack_prefix;
            }
            else
            {
                heap_prefix = (uint64_t *) malloc((size_t) (ntask + 1) * sizeof(uint64_t));
                prefix_bytes = heap_prefix;
            }
        }

        int can_rd_local = (is_contig_local && prefix_bytes != NULL) ? 1 : 0;
        int can_rd_all = 0;
        if((rc = MPI_Allreduce(&can_rd_local, &can_rd_all, 1, MPI_INT, MPI_LAND, comm)) != MPI_SUCCESS)
            gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: rd check MPI_Allreduce failed");

        if(can_rd_all)
        {
            prefix_bytes[0] = 0;
            for(int r = 0; r < ntask; r++)
                prefix_bytes[r + 1] = prefix_bytes[r] + (uint64_t) recvcounts[r] * elem_u64;

            seed_own_slice();

            /* Multi-NIC K-lane byte-striped hierarchical recursive doubling on MPI_COMM_WORLD
             * (host-accessible recvbuf only):
             * Phase 1 gathers each node's K local ranks over GizmoNodeComm (log2 K SHM hops),
             * Phase 2 runs log2(N_nodes) recursive doubling on GizmoNodeLaneComm where each lane
             * moves only 1/K of every node's block (cutting off-node network traffic by Kx while
             * engaging all node NICs concurrently), and Phase 3 stitches the K stripes across
             * GizmoNodeComm into recvbuf. Gated collectively by gizmo_node_headroom_admits()
             * before malloc to prevent Linux overcommit OOM-kills, falling back cleanly to flat RD. */
            if(comm == MPI_COMM_WORLD && GizmoNodeStripeAllgatherOk
               && GizmoNodeCount >= GIZMO_ALLGATHERV_STRIPE_MIN_NODES
               && total_bytes >= GIZMO_ALLGATHERV_STRIPE_MIN_BYTES
               && GizmoNodeComm != MPI_COMM_NULL && GizmoNodeLaneComm != MPI_COMM_NULL
               && GizmoUniformNodeSize > 1
               && ntask == GizmoNodeCount * GizmoUniformNodeSize)
            {
                const int K = GizmoUniformNodeSize;
                const int N = GizmoNodeCount;
                const int my_node = my_rank / K;
                const int lane = my_rank % K;

                uint64_t max_lane_bytes = 0;
                for(int n = 0; n < N; n++)
                {
                    const uint64_t nlen = prefix_bytes[(n + 1) * K] - prefix_bytes[n * K];
                    max_lane_bytes += (nlen + (uint64_t) K - 1ULL) / (uint64_t) K;
                }

                const int headroom_ok = (max_lane_bytes > 0 && max_lane_bytes <= (uint64_t)(LLONG_MAX / 2))
                                            ? gizmo_node_headroom_admits((long long)(2ULL * max_lane_bytes))
                                            : 0;
                if(headroom_ok)
                {
                uint64_t stack_lane_prefix[2049];
                uint64_t *heap_lane_prefix = NULL;
                uint64_t *lane_prefix = NULL;
                if(N <= 2048) {lane_prefix = stack_lane_prefix;}
                else {
                    heap_lane_prefix = (uint64_t *) malloc((size_t)(N + 1) * sizeof(uint64_t));
                    lane_prefix = heap_lane_prefix;
                }

                char *lane_buf = (lane_prefix != NULL) ? (char *) malloc((size_t) max_lane_bytes) : NULL;
                char *peer_buf = (lane_buf != NULL) ? (char *) malloc((size_t) max_lane_bytes) : NULL;
                int stripe_ok_local = (lane_prefix != NULL && lane_buf != NULL && peer_buf != NULL) ? 1 : 0;
                int stripe_ok_all = 0;
                if((rc = MPI_Allreduce(&stripe_ok_local, &stripe_ok_all, 1, MPI_INT, MPI_LAND, comm)) != MPI_SUCCESS)
                    gizmo_fatal_fast_exit(rc, "gizmo_mpi_allgatherv_typed: stripe alloc check failed");

                if(stripe_ok_all)
                {
                    /* Phase 1: intra-node log2(K) gather into recvbuf[node_off[my_node]..node_end[my_node]). */
                    const int node_base = my_node * K;
                    for(unsigned int mask = 1U; mask < (unsigned int) K; mask <<= 1)
                    {
                        const int peer = (int)((unsigned int) lane ^ mask);
                        const int my_lo = (int)((unsigned int) lane & ~(mask - 1U));
                        const int my_hi = my_lo + (int) mask;
                        const int peer_lo = (int)((unsigned int) peer & ~(mask - 1U));
                        const int peer_hi = peer_lo + (int) mask;
                        const uint64_t send_off = prefix_bytes[node_base + my_lo];
                        const uint64_t send_len = prefix_bytes[node_base + my_hi] - send_off;
                        const uint64_t recv_off = prefix_bytes[node_base + peer_lo];
                        const uint64_t recv_len = prefix_bytes[node_base + peer_hi] - recv_off;
                        const char *sptr = (send_len > 0) ? ((const char *) recvbuf + (size_t) send_off) : &dummy_byte;
                        char *rptr = (recv_len > 0) ? ((char *) recvbuf + (size_t) recv_off) : NULL;
                        gizmo_mpi_sendrecv_bytes(sptr, send_len, peer, rptr, recv_len, peer, TAG_ALLGATHERV_P2P, GizmoNodeComm);
                    }

                    /* Build this lane's per-node stripe prefix and seed my_node's stripe into lane_buf. */
                    lane_prefix[0] = 0;
                    for(int n = 0; n < N; n++)
                    {
                        const uint64_t nlen = prefix_bytes[(n + 1) * K] - prefix_bytes[n * K];
                        const uint64_t q = nlen / (uint64_t) K;
                        const uint64_t r = nlen % (uint64_t) K;
                        const uint64_t slen = q + (((uint64_t) lane < r) ? 1ULL : 0ULL);
                        lane_prefix[n + 1] = lane_prefix[n] + slen;
                    }
                    {
                        const uint64_t my_noff = prefix_bytes[node_base];
                        const uint64_t my_nlen = prefix_bytes[node_base + K] - my_noff;
                        const uint64_t q = my_nlen / (uint64_t) K;
                        const uint64_t r = my_nlen % (uint64_t) K;
                        const uint64_t soff = (uint64_t) lane * q + (((uint64_t) lane < r) ? (uint64_t) lane : r);
                        const uint64_t slen = q + (((uint64_t) lane < r) ? 1ULL : 0ULL);
                        if(slen > 0)
                        {
                            memcpy(lane_buf + (size_t) lane_prefix[my_node],
                                   (const char *) recvbuf + (size_t)(my_noff + soff), (size_t) slen);
                        }
                    }

                    /* Phase 2: inter-node log2(N) recursive doubling on GizmoNodeLaneComm (1/K wire volume, all NICs active). */
                    for(unsigned int mask = 1U; mask < (unsigned int) N; mask <<= 1)
                    {
                        const int peer = (int)((unsigned int) my_node ^ mask);
                        const int my_lo = (int)((unsigned int) my_node & ~(mask - 1U));
                        const int my_hi = my_lo + (int) mask;
                        const int peer_lo = (int)((unsigned int) peer & ~(mask - 1U));
                        const int peer_hi = peer_lo + (int) mask;
                        const uint64_t send_off = lane_prefix[my_lo];
                        const uint64_t send_len = lane_prefix[my_hi] - send_off;
                        const uint64_t recv_off = lane_prefix[peer_lo];
                        const uint64_t recv_len = lane_prefix[peer_hi] - recv_off;
                        const char *sptr = (send_len > 0) ? (lane_buf + (size_t) send_off) : &dummy_byte;
                        char *rptr = (recv_len > 0) ? (lane_buf + (size_t) recv_off) : NULL;
                        gizmo_mpi_sendrecv_bytes(sptr, send_len, peer, rptr, recv_len, peer, TAG_ALLGATHERV_P2P, GizmoNodeLaneComm);
                    }

                    /* Phase 3: scatter own lane_buf and exchange remaining K-1 stripes over GizmoNodeComm. */
                    auto scatter_lane_stripes = [&](int src_lane, const char *sbuf) {
                        uint64_t off = 0;
                        for(int n = 0; n < N; n++)
                        {
                            const uint64_t noff = prefix_bytes[n * K];
                            const uint64_t nlen = prefix_bytes[(n + 1) * K] - noff;
                            const uint64_t q = nlen / (uint64_t) K;
                            const uint64_t r = nlen % (uint64_t) K;
                            const uint64_t slen = q + (((uint64_t) src_lane < r) ? 1ULL : 0ULL);
                            if(n != my_node && slen > 0)
                            {
                                const uint64_t soff = (uint64_t) src_lane * q + (((uint64_t) src_lane < r) ? (uint64_t) src_lane : r);
                                memcpy((char *) recvbuf + (size_t)(noff + soff), sbuf + (size_t) off, (size_t) slen);
                            }
                            off += slen;
                        }
                    };

                    scatter_lane_stripes(lane, lane_buf);
                    const uint64_t my_lane_bytes = lane_prefix[N];
                    for(int step = 1; step < K; step++)
                    {
                        const int dst = (lane + step) % K;
                        const int src = (lane - step + K) % K;
                        uint64_t src_lane_bytes = 0;
                        for(int n = 0; n < N; n++)
                        {
                            const uint64_t nlen = prefix_bytes[(n + 1) * K] - prefix_bytes[n * K];
                            src_lane_bytes += (nlen / (uint64_t) K) + (((uint64_t) src < (nlen % (uint64_t) K)) ? 1ULL : 0ULL);
                        }
                        const char *sptr = (my_lane_bytes > 0) ? lane_buf : &dummy_byte;
                        char *rptr = (src_lane_bytes > 0) ? peer_buf : NULL;
                        gizmo_mpi_sendrecv_bytes(sptr, my_lane_bytes, dst, rptr, src_lane_bytes, src, TAG_ALLGATHERV_P2P, GizmoNodeComm);
                        scatter_lane_stripes(src, peer_buf);
                    }

                    free(peer_buf);
                    free(lane_buf);
                    free(heap_lane_prefix);
                    free(heap_prefix);
                    return;
                }
                free(peer_buf);
                free(lane_buf);
                free(heap_lane_prefix);
                }
            }

            for(unsigned int mask = 1U; mask < (unsigned int) ntask; mask <<= 1)
            {
                const int peer = (int) ((unsigned int) my_rank ^ mask);
                const int my_lo = (int) ((unsigned int) my_rank & ~(mask - 1U));
                const int my_hi = my_lo + (int) mask;
                const int peer_lo = (int) ((unsigned int) peer & ~(mask - 1U));
                const int peer_hi = peer_lo + (int) mask;
                const uint64_t send_off = prefix_bytes[my_lo];
                const uint64_t send_len = prefix_bytes[my_hi] - send_off;
                const uint64_t recv_off = prefix_bytes[peer_lo];
                const uint64_t recv_len = prefix_bytes[peer_hi] - recv_off;
                const char *sptr = (send_len > 0) ? ((const char *) recvbuf + (size_t) send_off) : &dummy_byte;
                char *rptr = (recv_len > 0) ? ((char *) recvbuf + (size_t) recv_off) : NULL;
                gizmo_mpi_sendrecv_bytes(sptr, send_len, peer, rptr, recv_len, peer, TAG_ALLGATHERV_P2P, comm);
            }
            free(heap_prefix);
            return;
        }
        free(heap_prefix);
    }

    /* Few-contributor sparse fallback: bounded broadcasts beat P-1 ring hops on large non-pow2 comms. */
    seed_own_slice();
    if(nonzero_ranks <= 4)
    {
        for(int r = 0; r < ntask; r++)
        {
            if(recvcounts[r] <= 0) {continue;}
            const uint64_t r_bytes = (uint64_t) recvcounts[r] * elem_u64;
            char *dst = (char *) recvbuf + (size_t) ((uint64_t) recvdispls[r] * elem_u64);
            gizmo_mpi_bcast_bytes(dst, r_bytes, r, comm);
        }
        return;
    }

    /* General zero-scratch ring for arbitrary communicators or non-contiguous receive layouts. */
    const int next_rank = (my_rank + 1) % ntask;
    const int prev_rank = (my_rank + ntask - 1) % ntask;
    for(int step = 0; step < ntask - 1; step++)
    {
        const int send_idx = (my_rank - step + ntask) % ntask;
        const int recv_idx = (my_rank - step - 1 + ntask) % ntask;
        const uint64_t send_len = (uint64_t) recvcounts[send_idx] * elem_u64;
        const uint64_t recv_len = (uint64_t) recvcounts[recv_idx] * elem_u64;
        const char *sptr = (send_len > 0)
                               ? ((const char *) recvbuf + (size_t) ((uint64_t) recvdispls[send_idx] * elem_u64))
                               : &dummy_byte;
        char *rptr = (recv_len > 0)
                         ? ((char *) recvbuf + (size_t) ((uint64_t) recvdispls[recv_idx] * elem_u64))
                         : NULL;
        gizmo_mpi_sendrecv_bytes(sptr, send_len, next_rank, rptr, recv_len, prev_rank, TAG_ALLGATHERV_P2P, comm);
    }
}

#endif /* MPI_ALLGATHERV_CHUNKED_H */
