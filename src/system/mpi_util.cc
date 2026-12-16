/** \file
    MPI utility functions.
*/
/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * in part (cleaned up, some routines re-organized and consolidated and a 
 * couple others added, and updated in various places to properly interact with newer
 * libraries and compilers) by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#if defined(OPEN_MPI) && defined(__has_include)
#if __has_include(<mpi-ext.h>)
#include <mpi-ext.h>
#endif
#endif
#include <string.h>
#include <limits.h>
#include <stdlib.h>
#include <stdio.h>
#include "../declarations/allvars.h"
#include "../core/proto.h"


/* Persistent node-local (shared-memory) communicator and the counts derived from
   it. MPI_COMM_WORLD is split once by shared-memory node and the result is kept for
   the run, so anything that needs node-scoped grouping (node count, per-node memory
   aggregation) uses the same single communicator rather than re-splitting. */
MPI_Comm GizmoNodeComm       = MPI_COMM_NULL;
MPI_Comm GizmoGpuComm        = MPI_COMM_NULL;
MPI_Comm GizmoNodeLeaderComm = MPI_COMM_NULL;
MPI_Comm GizmoNodeLaneComm   = MPI_COMM_NULL; /* cross-node communicator linking identical intra-node rank lanes across uniform nodes */
int      GizmoNodeRankOfTask = 0;   /* this task's rank within its node */
int      GizmoRanksThisNode  = 1;   /* MPI tasks sharing this node */
int      GizmoRanksPerGpu    = 1;   /* MPI tasks sharing this rank's physical GPU/GCD */
int      GizmoNodeCount      = 1;   /* number of distinct shared-memory nodes */
int      GizmoHierCommEnabled = 0;  /* communicator-wide: >1 nodes AND >1 rank on at least one node */
int      GizmoUniformNodeSize = 0;  /* >1 iff all nodes have identical rank count K and GizmoNodeLaneComm is ready */
int      GizmoNodeStripeAllgatherOk = 0; /* 1 iff uniform K>1, pow2 GizmoNodeCount>1, and contiguous ThisTask==node*K+lane */
int      GizmoMpiGpuDirectEnabled = 0; /* communicator-wide: discrete GPU backend + verified GPU-aware MPI runtime */

/** Build the persistent node-local communicator and its derived counts. The first
    (initializing) call is COLLECTIVE over MPI_COMM_WORLD -- it does an Allreduce to
    count nodes -- so it must run on all ranks; it is invoked once at startup. Later
    calls are local no-ops. Not for arbitrary subset-of-ranks use. */
void gizmo_node_comm_init(void)
{
    if(GizmoNodeComm != MPI_COMM_NULL) {return;}
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &GizmoNodeComm);
    gizmo_mpi_set_failfast_errhandler(GizmoNodeComm);  /* fail-fast, not MPI's default wedge-prone abort */
    MPI_Comm_rank(GizmoNodeComm, &GizmoNodeRankOfTask);
    MPI_Comm_size(GizmoNodeComm, &GizmoRanksThisNode);
    int is_node_lead = (GizmoNodeRankOfTask == 0) ? 1 : 0;
    MPI_Allreduce(&is_node_lead, &GizmoNodeCount, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Comm_split(MPI_COMM_WORLD, is_node_lead ? 0 : MPI_UNDEFINED, ThisTask, &GizmoNodeLeaderComm);
    if(GizmoNodeLeaderComm != MPI_COMM_NULL) {
        gizmo_mpi_set_failfast_errhandler(GizmoNodeLeaderComm);
    }
    GizmoHierCommEnabled = (GizmoNodeCount > 1 && NTask > GizmoNodeCount) ? 1 : 0;

    /* Detect uniform multi-rank nodes and build K-lane cross-node communicators so multi-NIC
     * collectives (Allreduce and Allgatherv) engage all node NICs concurrently instead of
     * funneling through rank-0 node leaders. */
    int rpn_min = 0, rpn_max = 0;
    MPI_Allreduce(&GizmoRanksThisNode, &rpn_min, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(&GizmoRanksThisNode, &rpn_max, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(GizmoNodeCount > 1 && rpn_min == rpn_max && rpn_min > 1) {
        MPI_Comm_split(MPI_COMM_WORLD, GizmoNodeRankOfTask, ThisTask, &GizmoNodeLaneComm);
        if(GizmoNodeLaneComm != MPI_COMM_NULL) {
            gizmo_mpi_set_failfast_errhandler(GizmoNodeLaneComm);
        }
        int lane_size = 0, my_node_idx = 0;
        if(GizmoNodeLaneComm != MPI_COMM_NULL) {
            MPI_Comm_size(GizmoNodeLaneComm, &lane_size);
            MPI_Comm_rank(GizmoNodeLaneComm, &my_node_idx);
        }
        int lane_ok_local = (GizmoNodeLaneComm != MPI_COMM_NULL && lane_size == GizmoNodeCount) ? 1 : 0;
        int lane_ok_all = 0;
        MPI_Allreduce(&lane_ok_local, &lane_ok_all, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
        if(lane_ok_all) {
            GizmoUniformNodeSize = rpn_min;
            const int contig_local = (ThisTask == my_node_idx * rpn_min + GizmoNodeRankOfTask) ? 1 : 0;
            int contig_all = 0;
            MPI_Allreduce(&contig_local, &contig_all, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD);
            if(contig_all && ((GizmoNodeCount & (GizmoNodeCount - 1)) == 0)
               && ((rpn_min & (rpn_min - 1)) == 0)
               && (NTask == GizmoNodeCount * rpn_min)) {
                GizmoNodeStripeAllgatherOk = 1;
            }
        }
    }

    int local_gpu_mpi = 0;
    if(gizmo_gpu_is_host_backend() == 0) {
#if defined(CRAY_MPICH_VERSION)
        const char *env = getenv("MPICH_GPU_SUPPORT_ENABLED");
        if(env && env[0] == '1' && env[1] == '\0') {local_gpu_mpi = 1;}
#elif defined(MPIX_CUDA_AWARE_SUPPORT) && MPIX_CUDA_AWARE_SUPPORT
        if(MPIX_Query_cuda_support() == 1) {local_gpu_mpi = 1;}
#endif
    }
    MPI_Allreduce(&local_gpu_mpi, &GizmoMpiGpuDirectEnabled, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
}

int gizmo_mpi_gpu_direct_enabled(void)
{
    return GizmoMpiGpuDirectEnabled;
}

/** Group the MPI ranks sharing each physical GPU/GCD on this node.
    Must be called collectively AFTER both gizmo_node_comm_init() and
    gizmo_kokkos_initialize() so each rank is already bound to its device.
    Sets GizmoRanksPerGpu = -1 when node topology could not be determined
    collectively (any rank failed allocation or PCI bus ID query), signaling
    callers to decline automatic discrete-HIP DEVICE placement. */
void gizmo_init_gpu_topology(void)
{
    if(GizmoGpuComm != MPI_COMM_NULL) {return;}
    GizmoRanksPerGpu = 1;
    if(GizmoNodeComm == MPI_COMM_NULL || GizmoRanksThisNode <= 1) {return;}
    char my_bus[32];
    memset(my_bus, 0, sizeof(my_bus));
    const int have_bus = gizmo_gpu_get_pci_bus_id(my_bus, (int)sizeof(my_bus));
    if(!have_bus) {my_bus[0] = '\0';}
    char *all_bus = (char *) calloc((size_t)GizmoRanksThisNode, sizeof(my_bus));
    int local_ok = (have_bus && my_bus[0] != '\0' && all_bus != NULL) ? 1 : 0;
    int node_ok = 0;
    MPI_Allreduce(&local_ok, &node_ok, 1, MPI_INT, MPI_MIN, GizmoNodeComm);
    if(!node_ok) {
        free(all_bus);
        GizmoRanksPerGpu = -1;
        return;
    }
    MPI_Allgather(my_bus, (int)sizeof(my_bus), MPI_CHAR,
                  all_bus, (int)sizeof(my_bus), MPI_CHAR, GizmoNodeComm);
    int count = 0, first_r = MPI_UNDEFINED;
    for(int r = 0; r < GizmoRanksThisNode; r++) {
        if(strncmp(my_bus, all_bus + (size_t)r * sizeof(my_bus), sizeof(my_bus)) == 0) {
            if(count == 0) {first_r = r;}
            count++;
        }
    }
    GizmoRanksPerGpu = (count > 1) ? count : 1;
    free(all_bus);
    MPI_Comm_split(GizmoNodeComm, first_r, GizmoNodeRankOfTask, &GizmoGpuComm);
    if(GizmoGpuComm != MPI_COMM_NULL) {gizmo_mpi_set_failfast_errhandler(GizmoGpuComm);}
}

template <typename T>
static void gizmo_mpi_allreduce_sum_hier_inplace_impl(T *buf, size_t count, MPI_Datatype mpi_type)
{
    if(count == 0) {return;}
    const size_t max_chunk = (size_t)INT_MAX;
    if(!GizmoHierCommEnabled || GizmoNodeComm == MPI_COMM_NULL || count < 16384u) {
        for(size_t off = 0; off < count; ) {
            const size_t rem = count - off;
            const int chunk = (int)((rem > max_chunk) ? max_chunk : rem);
            MPI_Allreduce(MPI_IN_PLACE, buf + off, chunk, mpi_type, MPI_SUM, MPI_COMM_WORLD);
            off += (size_t)chunk;
        }
        return;
    }
    /* Zero-allocation K-lane multi-NIC striped hierarchical Allreduce on uniform nodes
     * (K <= 256): Reduce_scatter on GizmoNodeComm -> concurrent K-lane Allreduce on
     * GizmoNodeLaneComm (saturating all node NICs with 1x per-node wire traffic) ->
     * in-place memmove -> intra-node Allgatherv. Falls back cleanly to single-leader
     * hierarchical Allreduce for heterogeneous nodes, K > 256, or tail chunks < K. */
    const int k_lanes = GizmoUniformNodeSize;
    const int can_stripe = (k_lanes > 1 && k_lanes <= 256 && GizmoNodeLaneComm != MPI_COMM_NULL) ? 1 : 0;
    for(size_t off = 0; off < count; ) {
        const size_t rem = count - off;
        const int chunk = (int)((rem > max_chunk) ? max_chunk : rem);
        if(can_stripe && chunk >= k_lanes) {
            int counts[256], displs[256];
            const int base = chunk / k_lanes;
            const int extra = chunk % k_lanes;
            int disp = 0;
            for(int l = 0; l < k_lanes; l++) {
                counts[l] = base + ((l < extra) ? 1 : 0);
                displs[l] = disp;
                disp += counts[l];
            }
            const int lane = GizmoNodeRankOfTask;
            MPI_Reduce_scatter(MPI_IN_PLACE, buf + off, counts, mpi_type, MPI_SUM, GizmoNodeComm);
            MPI_Allreduce(MPI_IN_PLACE, buf + off, counts[lane], mpi_type, MPI_SUM, GizmoNodeLaneComm);
            if(lane > 0) {
                memmove(buf + off + displs[lane], buf + off, (size_t)counts[lane] * sizeof(T));
            }
            MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, buf + off, counts, displs, mpi_type, GizmoNodeComm);
        } else {
            if(GizmoNodeRankOfTask == 0) {
                MPI_Reduce(MPI_IN_PLACE, buf + off, chunk, mpi_type, MPI_SUM, 0, GizmoNodeComm);
                MPI_Allreduce(MPI_IN_PLACE, buf + off, chunk, mpi_type, MPI_SUM, GizmoNodeLeaderComm);
            } else {
                MPI_Reduce(buf + off, NULL, chunk, mpi_type, MPI_SUM, 0, GizmoNodeComm);
            }
            MPI_Bcast(buf + off, chunk, mpi_type, 0, GizmoNodeComm);
        }
        off += (size_t)chunk;
    }
}

/** Node-hierarchical in-place MPI_SUM allreduce for int arrays (zero scratch, bit-exact
    integer sum, K-lane multi-NIC striped on uniform nodes with safe heterogeneous fallback,
    size_t-chunked <= INT_MAX). */
void gizmo_mpi_allreduce_sum_hier_int_inplace(int *buf, size_t count)
{
    gizmo_mpi_allreduce_sum_hier_inplace_impl(buf, count, MPI_INT);
}

/** Node-hierarchical in-place MPI_SUM allreduce for float arrays (zero scratch, K-lane
    multi-NIC striped on uniform nodes with safe heterogeneous fallback, size_t-chunked <= INT_MAX).
    Cuts inter-node collective traffic by RanksPerNode x while engaging all node NICs. */
void gizmo_mpi_allreduce_sum_hier_float_inplace(float *buf, size_t count)
{
    gizmo_mpi_allreduce_sum_hier_inplace_impl(buf, count, MPI_FLOAT);
}

/** Number of unique -nodes- (shared memory machine structures), not MPI tasks, on
    which we are running. Machine-independent internal check for memory allocation
    purposes; derived from the persistent node-local communicator. */
int getNodeCount(void)
{
    gizmo_node_comm_init();
    return GizmoNodeCount;
}



int MPI_Sizelimited_Sendrecv(void *sendbuf0, size_t sendcount, MPI_Datatype sendtype,
                             int dest, int sendtag, void *recvbuf0, size_t recvcount,
                             MPI_Datatype recvtype, int source, int recvtag, MPI_Comm comm,
                             MPI_Status *status)
{
    int iter = 0, size_sendtype, size_recvtype, send_now, recv_now;
    char *sendbuf = (char *)sendbuf0;
    char *recvbuf = (char *)recvbuf0;

    if(dest != source) gizmo_fatal_hard_exit_reviewed(90002004, "REVIEWED_HARD_MID_PROTOCOL: mpi_util dest!=source invariant (mid-collective exchange, no symmetric poll)", __FILE__, __LINE__, __FUNCTION__);
    
    MPI_Type_size(sendtype, &size_sendtype);
    MPI_Type_size(recvtype, &size_recvtype);
    
    if(dest == ThisTask)
    {
        memcpy(recvbuf, sendbuf, recvcount * size_recvtype);
        return 0;
    }
    
    size_t count_limit = comm_chunk_bytes() / size_sendtype;
    size_t count_limit_intmax = INT_MAX;
    if(count_limit_intmax < count_limit) {count_limit = count_limit_intmax;}
    
    while(sendcount > 0 || recvcount > 0)
    {
        if(sendcount > count_limit)
        {
            send_now = count_limit;
            iter++;
        }
        else
            send_now = sendcount;
        
        if(recvcount > count_limit)
            recv_now = count_limit;
        else
            recv_now = recvcount;
        
        MPI_Sendrecv(sendbuf, send_now, sendtype, dest, sendtag,
                     recvbuf, recv_now, recvtype, source, recvtag, comm, status);
        
        sendcount -= send_now;
        recvcount -= recv_now;
        
        sendbuf += send_now * size_sendtype;
        recvbuf += recv_now * size_recvtype;
    }
    return 0;
}


/* MPI must not receive directly into the particle storage (P, CellP) where that storage is CUDA managed memory
 * (gizmo_particle_storage_needs_staged_mpi_receive): such writes can be lost.  There, receives meant for the
 * particle storage land in one host buffer, allocated once at start-up, and are copied in from it, a chunk of at
 * most PARTICLE_RECEIVE_STAGING_BYTES at a time.  Everywhere else nothing is allocated and each call makes
 * exactly the call it replaces.  Only for receives into the particle storage; other buffers keep their own
 * MPI calls. */
#define PARTICLE_RECEIVE_STAGING_BYTES ((size_t)64 * 1024 * 1024)
static char *ParticleReceiveStaging = NULL;

void particle_receive_staging_init(void)
{
    if(ParticleReceiveStaging || !gizmo_particle_storage_needs_staged_mpi_receive()) {return;}
    ParticleReceiveStaging = (char *) malloc(PARTICLE_RECEIVE_STAGING_BYTES);
    if(!ParticleReceiveStaging) {
        printf("task %d: could not allocate the %g MB host buffer that particle-storage receives are staged through\n",
               ThisTask, (double) PARTICLE_RECEIVE_STAGING_BYTES / (1024.0 * 1024.0));
        fflush(stdout);
        gizmo_request_controlled_stop(7744, "particle_receive_staging_init: no host buffer for staged particle-storage receives",
                                      __FILE__, __LINE__, __FUNCTION__);
    }
}

/* A pairwise exchange whose receive buffer is in the particle storage.  size_limited selects which call it stands
 * in for where no staging is needed: MPI_Sizelimited_Sendrecv (1) or a plain MPI_Sendrecv (0).  Where staging is
 * needed both partners run this same staged loop, so their chunks match. */
int MPI_Sendrecv_into_particle_storage(void *sendbuf0, size_t sendcount, MPI_Datatype sendtype,
                                       int dest, int sendtag, void *recvbuf0, size_t recvcount,
                                       MPI_Datatype recvtype, int source, int recvtag, MPI_Comm comm,
                                       MPI_Status *status, int size_limited)
{
    if(!gizmo_particle_storage_needs_staged_mpi_receive()) {
        if(size_limited) {
            return MPI_Sizelimited_Sendrecv(sendbuf0, sendcount, sendtype, dest, sendtag, recvbuf0, recvcount,
                                            recvtype, source, recvtag, comm, status);
        }
        return MPI_Sendrecv(sendbuf0, (int) sendcount, sendtype, dest, sendtag, recvbuf0, (int) recvcount,
                            recvtype, source, recvtag, comm, status);
    }
    if(dest == ThisTask) {   /* a copy within this rank: host memcpy, no MPI write into the storage */
        return MPI_Sizelimited_Sendrecv(sendbuf0, sendcount, sendtype, dest, sendtag, recvbuf0, recvcount,
                                        recvtype, source, recvtag, comm, status);
    }
    if(!ParticleReceiveStaging) {
        gizmo_fatal_hard_exit_reviewed(90002040, "REVIEWED_HARD_MID_PROTOCOL: staged particle-storage receive without its "
                                       "host buffer (particle_receive_staging_init did not run)", __FILE__, __LINE__, __FUNCTION__);
    }
    int size_sendtype, size_recvtype;
    MPI_Type_size(sendtype, &size_sendtype);
    MPI_Type_size(recvtype, &size_recvtype);
    if(size_sendtype != size_recvtype) {   /* both partners chunk by one count, which must mean the same bytes */
        gizmo_fatal_hard_exit_reviewed(90002041, "REVIEWED_HARD_MID_PROTOCOL: staged particle-storage receive with send and "
                                       "receive types of different sizes", __FILE__, __LINE__, __FUNCTION__);
    }
    size_t count_limit = comm_chunk_bytes() / size_sendtype;
    if(count_limit > (size_t) INT_MAX) {count_limit = INT_MAX;}
    const size_t staging_limit = PARTICLE_RECEIVE_STAGING_BYTES / (size_t) size_recvtype;
    if(count_limit > staging_limit) {count_limit = staging_limit;}
    if(count_limit < 1) {count_limit = 1;}
    char *sendbuf = (char *) sendbuf0;
    char *recvbuf = (char *) recvbuf0;
    while(sendcount > 0 || recvcount > 0)
    {
        const int send_now = (int) ((sendcount > count_limit) ? count_limit : sendcount);
        const int recv_now = (int) ((recvcount > count_limit) ? count_limit : recvcount);
        MPI_Sendrecv(sendbuf, send_now, sendtype, dest, sendtag,
                     ParticleReceiveStaging, recv_now, recvtype, source, recvtag, comm, status);
        if(recv_now > 0) {memcpy(recvbuf, ParticleReceiveStaging, (size_t) recv_now * (size_t) size_recvtype);}
        sendcount -= send_now;
        recvcount -= recv_now;
        sendbuf += (size_t) send_now * (size_t) size_sendtype;
        recvbuf += (size_t) recv_now * (size_t) size_recvtype;
    }
    return 0;
}
