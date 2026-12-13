/* gpu_let_pack.h
 *
 * GPU-native Locally Essential Tree (LET) cover classification (Wave 1) and
 * 2-pass deterministic pack / closed-form relabel / direct wire encode (Wave 2).
 *
 * Host-safe header: contains no Kokkos headers so host-only TUs (let_pack.cc)
 * can include it directly.  Device-callable helpers carry a guarded
 * KOKKOS_INLINE_FUNCTION annotation.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */
#ifndef GIZMO_GPU_LET_PACK_H
#define GIZMO_GPU_LET_PACK_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>

#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif

struct LETPerRankPayload;
struct LETClusterWire;
struct LETOrphanRecord;
struct LETSubtreeHeader;

/* Cover-tree BVH node (shared SSOT layout between host let_pack.cc and device
 * gpu_let_pack.cc).  Carries both box geometry (center/half-widths) and conservative
 * per-subtree target opening scalar bounds. */
struct LETCoverNode {
    double cen[3], half[3];
    int c0, c1;                     /* c0 < 0 => leaf cover box */
    double max_soft;                /* relsoft:  max over subtree and over types */
    double aold_min;                /* min_OldAcc scaled by All.ErrTolForceAcc */
    double min_soft;                /* node-softening open: min over subtree */
    int    has_sink;                /* sink-direct: OR over subtree */
};

/* Bit-exact IEEE-754 binary64 octave extraction (zero transcendentals, zero libm log2
 * ULP drift across CPU/HIP/CUDA).
 *   - Non-finite (NaN or +/-Inf, biased exponent 0x7FF) -> +2000000000
 *   - Values <= 1e-300 (includes 0, negatives, subnormals) -> -2000000000
 *   - Finite positive normals > 1e-300 -> exact floor(log2(x)) == biased_exp - 1023
 * Shared by host let_pack.cc and device gpu_let_pack.cc so cluster bucketing is
 * strictly bit-identical across all backends. */
KOKKOS_INLINE_FUNCTION int let_octave_ieee754(double x)
{
    uint64_t bits = 0;
    memcpy(&bits, &x, sizeof(bits));
    const uint64_t exp_bits = (bits >> 52) & 0x7FFULL;
    if(exp_bits == 0x7FFULL) {return 2000000000;}
    if(!(x > 1e-300)) {return -2000000000;}
    return (int) exp_bits - 1023;
}

/* IEEE-754 finiteness test immune to -ffast-math / device math quirks. */
KOKKOS_INLINE_FUNCTION int let_isfinite_ieee754(double x)
{
    uint64_t bits = 0;
    memcpy(&bits, &x, sizeof(bits));
    return (((bits >> 52) & 0x7FFULL) != 0x7FFULL) ? 1 : 0;
}

/* Canonicalize IEEE-754 negative zero (-0.0 -> +0.0) so order-independent parallel
 * min/max reductions produce identical bit patterns regardless of reduction order. */
KOKKOS_INLINE_FUNCTION double let_canon_zero(double v)
{
    return (v == 0.0) ? 0.0 : v;
}

/* Compact raw drift-orphan record compacted on the GPU and returned in ascending
 * particle_idx order so host let_my_orphan_for_topleaf() / let_orphan_merge()
 * produces bit-identical LETOrphanRecord entries and ordering. */
struct GpuLetOrphanRaw {
    int    particle_idx;
    int    topleaf;
    int    type;
    int    _pad;
    double oa;
    double soft;
    double disp;
};

/* Tallies and diagnostics returned by Wave 2 gpu_let_pack_all_destinations(),
 * matching the per-worker fields reduced in host let_run_exchange(). */
struct GpuLetPackStats {
    long long leaves_plain;
    long long leaves_rt;
    long long leaves_compact;
    long long leaves_full;
    long long malformed_singleton;
    int       malformed_singleton_first;
    int       kicked_records_first;
    long long kicked_records;
    long long wire_peak_bytes;
    long long wire_live_bytes;
    long long wire_failed_bytes;
};

#ifdef __cplusplus
extern "C" {
#endif

/* Wave 1: Compute local LETPerRankPayload, rule-1 LETClusterWire array, and compact
 * raw drift-orphan records on the GPU.
 *
 * Returns:
 *   1 : succeeded on GPU.  *out, *unbucketable_out, *unbucketable_first_id_out are
 *       populated.  *clusters_out (malloc'd, length *clusters_n_out) and *orphans_out
 *       (malloc'd, length *orphans_n_out, sorted ascending by particle_idx) are owned
 *       by the caller and must be free()'d or adopted.
 *   0 : declined (CPU backend, subset/mp!=NULL build, empty rank, host Father[], or
 *       HBM allocation declined).  Caller falls back to host let_compute_local_payload().
 *  -1 : host malloc failure allocating output arrays (caller treats as LET_COVER_OOM). */
int gpu_let_compute_local_payload(struct LETPerRankPayload *out,
                                  struct LETClusterWire **clusters_out,
                                  int *clusters_n_out,
                                  struct GpuLetOrphanRaw **orphans_out,
                                  int *orphans_n_out,
                                  long long *unbucketable_out,
                                  long long *unbucketable_first_id_out);

/* Wave 3 split Pass 1 / Pass 2 API:
 *   1. gpu_let_pack_pass1_prepare() runs Pass 1 (wire-kind pre-pass, bucket aggregate,
 *      cover essentiality, heavy-topleaf split, deterministic Pass-1 count + chain validation,
 *      exact prefix scan & subtree headers) with ZERO host payload allocation and ZERO D2H
 *      payload copy, retaining the compact Pass-2 device plan (~30-50 MB HBM) across the
 *      count Alltoall and foreign storage growth.
 *   2. gpu_let_pack_encode_window_device() runs Pass 2 on demand for a batch of XOR-window
 *      peers directly into a caller-provided contiguous DeviceSpace send buffer (zero D2H!),
 *      laying out each peer as [kinds | payload | zero-pad] (send_units[peer]*64 bytes).
 *   3. gpu_let_pack_materialize_host_from_plan() encodes all peers from the live plan into
 *      host malloc'd send_kinds_per_rank / send_per_rank (used for LET_GPU_VERIFY_BITWISE
 *      Wave 2 check and rare asymmetric host-exchange fallback).
 *   4. gpu_let_pack_release_plan() releases all retained Pass-2 plan device buffers (must be
 *      called before gpu_topology_build_release_leaf_chain() / tree free). */
int gpu_let_pack_pass1_prepare(const struct LETCoverNode *cover_nodes,
                               const int *cover_off,
                               const int *cover_max_depth,
                               const unsigned char *dest_has_cover,
                               const int *own_topleaves, int n_own,
                               double rcut, double rcut2, int is_first_step,
                               size_t *send_payload_bytes,
                               int *send_count,
                               int *send_units,
                               struct LETSubtreeHeader **send_hdr_per_rank,
                               int *send_hdr_count,
                               struct GpuLetPackStats *stats_out,
                               const char **decline_reason_out);

int gpu_let_pack_plan_active(void);

int gpu_let_pack_encode_window_device(const int *peers,
                                      const size_t *peer_byte_off,
                                      int n_peers,
                                      unsigned char *d_send_buf,
                                      size_t send_buf_cap);

int gpu_let_pack_materialize_host_from_plan(unsigned char **send_per_rank,
                                            unsigned char **send_kinds_per_rank,
                                            const size_t *send_payload_bytes,
                                            const int *send_count,
                                            struct GpuLetPackStats *stats_out);

void gpu_let_pack_release_plan(void);

/* Convenience wrapper calling pass1_prepare + materialize_host_from_plan + release_plan. */
int gpu_let_pack_all_destinations(const struct LETCoverNode *cover_nodes,
                                  const int *cover_off,
                                  const int *cover_max_depth,
                                  const unsigned char *dest_has_cover,
                                  const int *own_topleaves, int n_own,
                                  double rcut, double rcut2, int is_first_step,
                                  unsigned char **send_per_rank,
                                  unsigned char **send_kinds_per_rank,
                                  size_t *send_payload_bytes,
                                  int *send_count,
                                  int *send_units,
                                  struct LETSubtreeHeader **send_hdr_per_rank,
                                  int *send_hdr_count,
                                  struct GpuLetPackStats *stats_out);

/* Release any persistent GPU LET pack scratch buffers.  Called from
 * gpu_gravity_tree_release() (before tree free and before Kokkos::finalize()).
 * Idempotent. */
void gpu_let_pack_release(void);

#ifdef __cplusplus
}
#endif

#endif /* GIZMO_GPU_LET_PACK_H */
