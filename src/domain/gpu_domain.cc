/* gpu_domain.cc
 *
 * Device data plane of the domain decomposition: the passes over P[]/CellP[] that domain.cc would
 * otherwise make from the host across the CPU-GPU fabric, run where the particle records live.
 *
 *   - Peano keys of every particle, the local extent and the extent-validity test;
 *   - the per-particle costing record (domain_cost_functions.h), gathered once per decomposition so
 *     every costing / histogram loop on the host reads 32 host-local bytes per particle;
 *   - the export flags (Type |= 32 / |= 16) and the per-destination counts;
 *   - the export pack (bucketed by destination, gas first, ascending slot within a bucket -- the
 *     host packing order exactly), the compaction moves and the non-gas shift of domain_exchange.
 *
 * Bit parity: every result is either an integer, a copy, a min/max, or a per-particle value with
 * no order-dependent rounding.  The order-dependent float sums of the decomposition stay on the host
 * (over the gathered records), in the exact order they always ran in.
 *
 * Every entry point returns 1 when the device did the work and 0 when it declined -- host backend,
 * coherent host/device memory (the host reads the records at full speed there), particle storage
 * the device cannot read in place, fewer particles than the offload threshold, or no device memory.
 * A decline leaves P[]/CellP[] untouched; the caller then runs its host loop.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <type_traits>
#include <vector>

#include <Kokkos_Core.hpp>
#include <Kokkos_Sort.hpp>

#include "../declarations/gpu_all_mirror.h"
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/gpu_error_check.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../system/gpu_particles_arena.h"
#include "../core/timestep_functions.h"
#include "../gravity/gpu_peano_walk_functions.h"   /* gpu_peano_and_morton_key: the device copy of the key the host forms */
#include "domain_key_functions.h"
#include "domain_cost_functions.h"

#if defined(__clang__)
#pragma clang fp contract(off)   /* nothing here may fuse a multiply into an add the host keeps separate */
#endif

namespace {

using DdExec  = Kokkos::DefaultExecutionSpace;
using DdIdx64 = Kokkos::RangePolicy<DdExec, Kokkos::IndexType<int64_t>>;

/* Persistent grow-only device scratch retained across decompositions up to a bounded
 * 256 MiB cap (trimmed under device pressure via gpu_domain_trim_if_idle() when idle,
 * and fully freed at shutdown via gpu_domain_release()). */
static constexpr size_t GPU_DOMAIN_SCRATCH_RETAIN_CAP = 256ULL * 1024ULL * 1024ULL;
struct DdBuf {void *p = nullptr; size_t cap = 0;};
static DdBuf g_bulk;    /* keys / records / export order */
static DdBuf g_dest;    /* destination task of every particle */
static DdBuf g_small;   /* per-destination counts, move lists */
static DdBuf g_pack;    /* staged export records (non-direct sends) */
static int   g_dest_n = -1;   /* particles g_dest describes; -1 when it describes none */
static int   g_domain_scratch_in_use = 0;
static std::vector<uint16_t> g_timebin_tags;

struct DdBusyGuard {
    DdBusyGuard()  { ++g_domain_scratch_in_use; }
    ~DdBusyGuard() { --g_domain_scratch_in_use; }
};

static void dd_buf_free(DdBuf &b) {if(b.p) {gizmo_gpu_free_device(b.p);} b.p = nullptr; b.cap = 0;}
static void dd_buf_free_unfenced(DdBuf &b) {if(b.p) {gizmo_gpu_free_device_unfenced(b.p);} b.p = nullptr; b.cap = 0;}

static void *dd_buf_reserve(DdBuf &b, size_t bytes, const char *label)
{
    if(bytes == 0) {bytes = 8;}
    if(b.p && b.cap >= bytes) {return b.p;}
    DdBusyGuard busy;
    dd_buf_free(b);
    if(!gizmo_device_has_room(bytes, 0.5)) {return nullptr;}
    b.p = gizmo_gpu_alloc_device(bytes, label);
    b.cap = b.p ? bytes : 0;
    return b.p;
}

/* A failed launch or fence: drain what is in flight; a device that cannot even fence is not to be trusted further. */
static void dd_recover(void)
{
    try {Kokkos::fence("gpu_domain_recover");}
    catch(...) {gizmo_fatal_hard_exit_reviewed(90032001, "gpu_domain: recovery fence failed", __FILE__, __LINE__, __FUNCTION__);}
}

template <class Policy, class F>
static bool dd_for_async(const char *tag, const Policy &policy, const F &f)
{
    try {Kokkos::parallel_for(tag, policy, f);}
    catch(...) {dd_recover(); return false;}
    return true;
}

static bool dd_fence(const char *tag, long long n)
{
    try {Kokkos::fence(tag);}
    catch(...) {dd_recover(); return false;}
    return gizmo_gpu_check_last_error(tag, (int) (n < INT_MAX ? n : INT_MAX)) == 0;
}

template <class Policy, class F>
static bool dd_for(const char *tag, const Policy &policy, const F &f, long long n)
{
    return dd_for_async(tag, policy, f) && dd_fence(tag, n);
}

template <class F, class R>
static bool dd_reduce(const char *tag, int n, const F &f, const R &reducer)
{
    try {Kokkos::parallel_reduce(tag, Kokkos::RangePolicy<DdExec>(0, n), f, reducer); Kokkos::fence(tag);}
    catch(...) {dd_recover(); return false;}
    return gizmo_gpu_check_last_error(tag, n) == 0;
}

/* Record copies as whole machine words, one word per lane, so a warp moves consecutive words.  The
 * word is the widest the record's size and alignment allow. */
template <class Rec> struct DdWord {
    using type = typename std::conditional<(sizeof(Rec) % 8 == 0 && alignof(Rec) >= 8), uint64_t,
                 typename std::conditional<(sizeof(Rec) % 4 == 0 && alignof(Rec) >= 4), uint32_t, unsigned char>::type>::type;
    static constexpr int64_t count = (int64_t) (sizeof(Rec) / sizeof(type));
};

/* dst[j] = src[ord ? (ord[j] & 0xFFFFFFFF) : j] for j < n, word by word via strict-aliasing-safe memcpy. */
template <class Rec>
static bool dd_gather_records_async(const char *tag, Rec *dst, const Rec *src, int64_t n, const unsigned long long *ord)
{
    using W = typename DdWord<Rec>::type;
    constexpr int64_t NW = DdWord<Rec>::count;
    unsigned char *d = (unsigned char *) dst;
    const unsigned char *s = (const unsigned char *) src;
    return dd_for_async(tag, DdIdx64(0, n * NW), KOKKOS_LAMBDA(const int64_t t) {
        const int64_t j = t / NW, w = t - j * NW;
        const int64_t k = ord ? (int64_t) (ord[j] & 0xFFFFFFFFull) : j;
        W tmp;
        memcpy(&tmp, s + (k * NW + w) * (int64_t) sizeof(W), sizeof(W));
        memcpy(d + (j * NW + w) * (int64_t) sizeof(W), &tmp, sizeof(W));
    });
}

template <class Rec>
static bool dd_gather_records(const char *tag, Rec *dst, const Rec *src, int64_t n, const unsigned long long *ord)
{
    constexpr int64_t NW = DdWord<Rec>::count;
    return dd_gather_records_async(tag, dst, src, n, ord) && dd_fence(tag, n * NW);
}

/* P[dst(j)] = P[src(j)] (and CellP), word by word; dst and src slots must be disjoint. */
template <class Rec>
static bool dd_move_records_async(const char *tag, Rec *base, const int *dst, const int *src, int64_t n)
{
    using W = typename DdWord<Rec>::type;
    constexpr int64_t NW = DdWord<Rec>::count;
    unsigned char *b = (unsigned char *) base;
    return dd_for_async(tag, DdIdx64(0, n * NW), KOKKOS_LAMBDA(const int64_t t) {
        const int64_t j = t / NW, w = t - j * NW;
        W tmp;
        memcpy(&tmp, b + ((int64_t) src[j] * NW + w) * (int64_t) sizeof(W), sizeof(W));
        memcpy(b + ((int64_t) dst[j] * NW + w) * (int64_t) sizeof(W), &tmp, sizeof(W));
    });
}

template <class Rec>
static bool dd_move_records(const char *tag, Rec *base, const int *dst, const int *src, int64_t n)
{
    constexpr int64_t NW = DdWord<Rec>::count;
    return dd_move_records_async(tag, base, dst, src, n) && dd_fence(tag, n * NW);
}

/* Swap P[a(j)] <-> P[b(j)] (and CellP), word by word; a and b slots must be disjoint. */
template <class Rec>
static bool dd_swap_records_async(const char *tag, Rec *base, const int *a, const int *b, int64_t n)
{
    using W = typename DdWord<Rec>::type;
    constexpr int64_t NW = DdWord<Rec>::count;
    unsigned char *ptr = (unsigned char *) base;
    return dd_for_async(tag, DdIdx64(0, n * NW), KOKKOS_LAMBDA(const int64_t t) {
        const int64_t j = t / NW, w = t - j * NW;
        const int64_t oa = ((int64_t) a[j] * NW + w) * (int64_t) sizeof(W);
        const int64_t ob = ((int64_t) b[j] * NW + w) * (int64_t) sizeof(W);
        W ta, tb;
        memcpy(&ta, ptr + oa, sizeof(W));
        memcpy(&tb, ptr + ob, sizeof(W));
        memcpy(ptr + oa, &tb, sizeof(W));
        memcpy(ptr + ob, &ta, sizeof(W));
    });
}

/* Single-pass scan for dead particles (Mass <= 0 || !isfinite(Mass)):
 * v[0] = smallest dead index (init n), v[1] = dead count in [0, ngas), v[2] = dead count in [ngas, n). */
struct DdDeadScan
{
    using value_type = int64_t[];
    const unsigned value_count = 3;
    const struct particle_data *pp;
    int n;
    int ngas;
    KOKKOS_INLINE_FUNCTION void operator()(const int k, value_type v) const
    {
        const double m = (double) pp[k].Mass;
        if(m <= 0.0 || !isfinite(m)) {
            if((int64_t) k < v[0]) {v[0] = (int64_t) k;}
            if(k < ngas) {v[1] += 1;} else {v[2] += 1;}
        }
    }
    KOKKOS_INLINE_FUNCTION void join(value_type dst, const value_type src) const
    {
        if(src[0] < dst[0]) {dst[0] = src[0];}
        dst[1] += src[1];
        dst[2] += src[2];
    }
    KOKKOS_INLINE_FUNCTION void init(value_type v) const {v[0] = (int64_t) n; v[1] = 0; v[2] = 0;}
};

/* Local extent as six minima: (x, y, z) and (-x, -y, -z).  Each starts where the host's does (MAX_REAL_NUMBER, and
 * -MAX_REAL_NUMBER for the maxima) and takes the same strict comparison, so a NaN coordinate is ignored as there. */
struct DdExtent
{
    using value_type = double[];
    const unsigned value_count = 6;
    const struct particle_data *pp;
    int grnr;
    KOKKOS_INLINE_FUNCTION void operator()(const int i, value_type v) const
    {
#ifdef SUBFIND
        if(grnr >= 0 && pp[i].GrNr != grnr) {return;}
#endif
        for(int k = 0; k < 3; k++) {
            const double x = pp[i].Pos[k];
            if(x < v[k]) {v[k] = x;}
            if(-x < v[3 + k]) {v[3 + k] = -x;}
        }
    }
    KOKKOS_INLINE_FUNCTION void join(value_type dst, const value_type src) const
    {
        for(int k = 0; k < 6; k++) {if(src[k] < dst[k]) {dst[k] = src[k];}}
    }
    KOKKOS_INLINE_FUNCTION void init(value_type v) const {for(int k = 0; k < 6; k++) {v[k] = MAX_REAL_NUMBER;}}
};

} // namespace


int gpu_domain_device_storage_active(void)
{
    return gizmo_particle_storage_is_device_resident() ? 1 : 0;
}


int gpu_domain_takes(long long n)
{
    if(!gpu_domain_device_storage_active()) {return 0;}
    if(n <= 0 || n > (long long) INT_MAX) {return 0;}
    return gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, n) ? 1 : 0;
}


int gpu_domain_peano_keys(peanokey *key_out, int n)
{
    if(!key_out || !gpu_domain_takes(n)) {return 0;}
    DdBusyGuard busy;
    peanokey *keys = (peanokey *) dd_buf_reserve(g_bulk, (size_t) n * sizeof(peanokey), "gpu_domain_bulk");
    if(!keys) {return 0;}
    const struct particle_data *pp = P;
    const double c0 = DomainCorner[0], c1 = DomainCorner[1], c2 = DomainCorner[2], len = DomainLen;
    if(!dd_for("gpu_domain_peano_keys", Kokkos::RangePolicy<DdExec>(0, n), KOKKOS_LAMBDA(const int i) {
        uint64_t c[3];
        domain_key_integer_coordinates(pp[i].Pos[0], pp[i].Pos[1], pp[i].Pos[2], c0, c1, c2, len, BITS_PER_DIMENSION, c);
        Morton128 m;
        keys[i] = gpu_peano_and_morton_key(c[0], c[1], c[2], BITS_PER_DIMENSION, &m);
    }, n)) {return 0;}
    return gizmo_gpu_copy_from_device_staged(key_out, keys, (size_t) n * sizeof(peanokey)) ? 1 : 0;
}


int gpu_domain_extent_outgrown(int n, int *outgrown_out)
{
    if(!outgrown_out || !gpu_domain_takes(n)) {return 0;}
    const struct particle_data *pp = P;
    const double c0 = DomainCorner[0], c1 = DomainCorner[1], c2 = DomainCorner[2], len = DomainLen;
    int any = 0;
    if(!dd_reduce("gpu_domain_extent_outgrown", n, KOKKOS_LAMBDA(const int i, int &acc) {
        if(position_outside_domain_extent(pp[i].Pos[0], pp[i].Pos[1], pp[i].Pos[2], c0, c1, c2, len)) {acc |= 1;}
    }, Kokkos::BOr<int>(any))) {return 0;}
    *outgrown_out = any;
    return 1;
}


int gpu_domain_local_extent(int n, int grnr, double xmin_out[3], double xmax_out[3])
{
    if(!gpu_domain_takes(n)) {return 0;}
    DdExtent f; f.pp = P; f.grnr = grnr;
    double v[6];
    try {
        Kokkos::View<double *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> rv(v, 6);
        Kokkos::parallel_reduce("gpu_domain_local_extent", Kokkos::RangePolicy<DdExec>(0, n), f, rv);
        Kokkos::fence("gpu_domain_local_extent");
    }
    catch(...) {dd_recover(); return 0;}
    if(gizmo_gpu_check_last_error("gpu_domain_local_extent", n)) {return 0;}
    for(int k = 0; k < 3; k++) {xmin_out[k] = v[k]; xmax_out[k] = -v[3 + k];}
    return 1;
}


int gpu_domain_first_bad_type(int n, int *first_bad_out)
{
    if(!first_bad_out || !gpu_domain_takes(n)) {return 0;}
    const struct particle_data *pp = P;
    int first = n;
    if(!dd_reduce("gpu_domain_first_bad_type", n, KOKKOS_LAMBDA(const int i, int &acc) {
        if((pp[i].Type > 5 || pp[i].Type < 0) && i < acc) {acc = i;}
    }, Kokkos::Min<int>(first))) {return 0;}
    *first_bad_out = (first < n) ? first : n;
    return 1;
}


int gpu_domain_particle_records(struct domain_particle_record *rec_out, int n, int grnr)
{
    if(!rec_out || !gpu_domain_takes(n)) {return 0;}
    DdBusyGuard busy;
    struct domain_particle_record *rec = (struct domain_particle_record *)
        dd_buf_reserve(g_bulk, (size_t) n * sizeof(struct domain_particle_record), "gpu_domain_bulk");
    if(!rec) {return 0;}
    try {GIZMO_GPU_ENSURE_ALL_FRESH();} catch(...) {dd_recover(); return 0;}   /* the gas weight reads All.DesNumNgb and the unit/timestep fields */
    struct particle_data *pp = P;
    struct gas_cell_data *cp = CellP;
    if(!dd_for("gpu_domain_particle_records", Kokkos::RangePolicy<DdExec>(0, n), KOKKOS_LAMBDA(const int i) {
        domain_particle_record_fill(&rec[i], i, pp, cp, grnr);
    }, n)) {return 0;}
    return gizmo_gpu_copy_from_device_staged(rec_out, rec, (size_t) n * sizeof(struct domain_particle_record)) ? 1 : 0;
}


int gpu_domain_set_dest(const int *dest, int n)
{
    g_dest_n = -1;
    if(!dest || !gpu_domain_takes(n)) {return 0;}
    DdBusyGuard busy;
    int *d = (int *) dd_buf_reserve(g_dest, (size_t) n * sizeof(int), "gpu_domain_dest");
    if(!d || !gizmo_gpu_copy_to_device_staged(d, dest, (size_t) n * sizeof(int))) {return 0;}
    g_dest_n = n;
    return 1;
}

void gpu_domain_dest_invalidate(void) {g_dest_n = -1;}


int gpu_domain_flag_exports(int n, int this_task, int grnr, uint64_t p_bytes, uint64_t g_bytes, uint64_t *bytes_out)
{
    if(!bytes_out || g_dest_n != n || !gpu_domain_takes(n)) {return 0;}
    DdBusyGuard busy;
    struct particle_data *pp = P;
    const int *dest = (const int *) g_dest.p;
    uint64_t bytes = 0;
    if(!dd_reduce("gpu_domain_flag_exports", n, KOKKOS_LAMBDA(const int k, uint64_t &acc) {
#ifdef SUBFIND
        if(grnr >= 0 && pp[k].GrNr != grnr) {return;}
#endif
        const int d = dest[k];
        if(d >= 0 && d != this_task) {
            pp[k].Type |= 32;
            acc += p_bytes + (((pp[k].Type & 15) == 0) ? g_bytes : (uint64_t) 0);
        }
    }, Kokkos::Sum<uint64_t>(bytes))) {
        /* A failed launch may have flagged some particles: the host pass that follows sets the same flags
           on the same particles (|= is idempotent), so whatever landed is consistent with it. */
        return 0;
    }
    (void) grnr;
    *bytes_out = bytes;
    return 1;
}


int gpu_domain_count_togo(int n, int this_task, int ntask, int grnr, int *togo, int *togo_gas)
{
    if(!togo || !togo_gas || ntask <= 0 || g_dest_n != n || !gpu_domain_takes(n)) {return 0;}
    DdBusyGuard busy;
    int *cnt = (int *) dd_buf_reserve(g_small, 2 * (size_t) ntask * sizeof(int), "gpu_domain_small");
    if(!cnt) {return 0;}
    struct particle_data *pp = P;
    const int *dest = (const int *) g_dest.p;
    if(!dd_for_async("gpu_domain_togo_zero", Kokkos::RangePolicy<DdExec>(0, 2 * ntask), KOKKOS_LAMBDA(const int t) {cnt[t] = 0;})) {return 0;}
    if(!dd_for("gpu_domain_count_togo", Kokkos::RangePolicy<DdExec>(0, n), KOKKOS_LAMBDA(const int k) {
#ifdef SUBFIND
        if(grnr >= 0 && pp[k].GrNr != grnr) {return;}
#endif
        if(pp[k].Type & 32) {
            const int d = dest[k];
            if(d >= 0 && d != this_task) {
                Kokkos::atomic_add(&cnt[d], 1);
                if((pp[k].Type & 15) == 0) {Kokkos::atomic_add(&cnt[ntask + d], 1);}
                pp[k].Type |= 16;    /* flag this particle for export */
            }
        }
    }, n)) {
        /* As for the flags above: a partial |= 16 is the subset of what the host pass sets. */
        return 0;
    }
    (void) grnr;
    std::vector<int> h;
    try { h.resize((size_t) 2 * ntask); }
    catch(const std::bad_alloc &) { return 0; }
    if(!gizmo_gpu_copy_from_device_staged(h.data(), cnt, 2 * (size_t) ntask * sizeof(int))) {return 0;}
    for(int t = 0; t < ntask; t++) {togo[t] = h[(size_t) t]; togo_gas[t] = h[(size_t) ntask + t];}
    return 1;
}

/* Persistent, grow-only GPU-direct MPI send/recv buffers (raw hipMalloc + VA-quarantine retirement
 * via gizmo_gpu_grow_mpi_direct). Never freed mid-run so Cray GTL intra-node IPC mappings
 * stay valid; released only at shutdown via gpu_domain_release_mpi_direct().
 * Dedicated raw device recv buffers also prevent mixing raw hipMalloc sends with hipMallocManaged
 * P[]/CellP[] receives, which triggers Cray GTL HIP IPC faults when MPICH_GPU_IPC_ENABLED=1. */
static char  *g_mpi_send_part     = nullptr;
static size_t g_mpi_send_part_cap = 0;
static char  *g_mpi_send_gas      = nullptr;
static size_t g_mpi_send_gas_cap  = 0;
static char  *g_mpi_recv_part     = nullptr;
static size_t g_mpi_recv_part_cap = 0;
static char  *g_mpi_recv_gas      = nullptr;
static size_t g_mpi_recv_gas_cap  = 0;


int gpu_domain_pack_exports(int n, int ntask, const int *togo, const int *togo_gas, long count_togo, long count_togo_gas,
                            int direct, unsigned long long *order_out,
                            struct particle_data *part_host, struct gas_cell_data *gas_host,
                            struct particle_data **part_dev_out, struct gas_cell_data **gas_dev_out)
{
    if(part_dev_out) {*part_dev_out = nullptr;}
    if(gas_dev_out) {*gas_dev_out = nullptr;}
    if(!order_out || !togo || !togo_gas || count_togo <= 0 || count_togo > (long) n || count_togo_gas < 0 || count_togo_gas > count_togo) {return 0;}
    if(direct ? (!part_dev_out || !gas_dev_out) : (!part_host || (count_togo_gas > 0 && !gas_host))) {return 0;}
    if((long long) ntask >= (1LL << 30) || g_dest_n != n || !gpu_domain_takes(n)) {return 0;}
    DdBusyGuard busy;
    const int m = (int) count_togo, m_gas = (int) count_togo_gas;
    unsigned long long *order = (unsigned long long *) dd_buf_reserve(g_bulk, (size_t) m * sizeof(unsigned long long), "gpu_domain_bulk");
    if(!order) {return 0;}
    struct particle_data *pp = P;
    struct gas_cell_data *cp = CellP;
    const int *dest = (const int *) g_dest.p;

    /* 1. The flagged particles, as (bucket << 32 | slot): bucket = destination for gas, ntask + destination otherwise,
     *    so ascending order is the host packing order -- gas before non-gas, by destination, by slot. */
    int64_t total = 0;
    try {
        Kokkos::parallel_scan("gpu_domain_export_list", Kokkos::RangePolicy<DdExec>(0, n), KOKKOS_LAMBDA(const int k, int64_t &before, const bool last) {
            if((pp[k].Type & (32 + 16)) != (32 + 16)) {return;}
            const int d = dest[k];
            const bool ok = (d >= 0 && d < ntask);
            if(last && ok && before < (int64_t) m) {
                const unsigned long long b = (unsigned long long) (((pp[k].Type & 15) == 0) ? d : ntask + d);
                order[before] = (b << 32) | (unsigned long long) (unsigned int) k;
            }
            before += ok ? (int64_t) 1 : ((int64_t) 1 << 40);   /* a flagged particle with no destination spoils the count: decline */
        }, total);
        Kokkos::fence("gpu_domain_export_list");
    } catch(...) {dd_recover(); return 0;}
    if(gizmo_gpu_check_last_error("gpu_domain_export_list", n) || total != (int64_t) m) {return 0;}

    /* 2. Sort.  Keys are distinct, so any sort yields the one order. */
    try {
        Kokkos::View<unsigned long long *, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>> v(order, (size_t) m);
        Kokkos::sort(DdExec(), v);
        Kokkos::fence("gpu_domain_export_sort");
    } catch(...) {dd_recover(); return 0;}
    if(gizmo_gpu_check_last_error("gpu_domain_export_sort", m)) {return 0;}
    if(!gizmo_gpu_copy_from_device_staged(order_out, order, (size_t) m * sizeof(unsigned long long))) {return 0;}

    /* 3. The buckets must hold exactly what domain_countToGo allotted, or the send offsets do not describe them. */
    {
        std::vector<long> nb;
        try { nb.assign((size_t) 2 * ntask, 0); }
        catch(const std::bad_alloc &) { return 0; }
        for(int j = 0; j < m; j++) {
            const unsigned long long b = order_out[j] >> 32;
            if(b >= (unsigned long long) (2 * ntask)) {return 0;}
            nb[(size_t) b]++;
        }
        long n_gas = 0;
        for(int t = 0; t < ntask; t++) {
            if(nb[(size_t) t] != (long) togo_gas[t] || nb[(size_t) ntask + t] != (long) togo[t] - (long) togo_gas[t]) {return 0;}
            n_gas += nb[(size_t) t];
        }
        if(n_gas != (long) m_gas) {return 0;}
    }

    /* 4. Gather the records into the send buffers (persistent grow-only MPI-direct device buffers,
     *    or transient staging for host copy). */
    const size_t pb = (size_t) m * sizeof(struct particle_data), gb = (size_t) m_gas * sizeof(struct gas_cell_data);
    struct particle_data *pbuf = nullptr;
    struct gas_cell_data *gbuf = nullptr;
    if(direct) {
        const size_t need_grow = (pb > g_mpi_send_part_cap ? pb : 0)
                               + ((m_gas > 0 && gb > g_mpi_send_gas_cap) ? gb : 0);
        if(need_grow > 0 && !gizmo_device_has_room(need_grow, 0.5)) {return 0;}
        if(!gizmo_gpu_grow_mpi_direct(g_mpi_send_part, g_mpi_send_part_cap, pb, "gpu_domain_send_part")) {return 0;}
        if(m_gas > 0 && !gizmo_gpu_grow_mpi_direct(g_mpi_send_gas, g_mpi_send_gas_cap, gb, "gpu_domain_send_gas")) {return 0;}
        pbuf = (struct particle_data *) g_mpi_send_part;
        gbuf = (m_gas > 0) ? (struct gas_cell_data *) g_mpi_send_gas : nullptr;
    } else {
        const size_t gb_al = (gb + 255) & ~(size_t) 255;
        char *s = (char *) dd_buf_reserve(g_pack, gb_al + pb, "gpu_domain_pack");
        if(!s) {return 0;}
        gbuf = (m_gas > 0) ? (struct gas_cell_data *) s : nullptr;
        pbuf = (struct particle_data *) (s + gb_al);
    }
    auto fail_unmutated = [&]() {dd_recover(); return 0;};
    const unsigned long long *ord = order;
    if(!dd_gather_records_async("gpu_domain_pack_part", pbuf, (const struct particle_data *) pp, (int64_t) m, ord)) {return fail_unmutated();}
    /* the record leaves with its flags cleared, as the host pass clears them before it copies */
    if(!dd_for_async("gpu_domain_pack_unflag", Kokkos::RangePolicy<DdExec>(0, m), KOKKOS_LAMBDA(const int j) {pbuf[j].Type &= 15;})) {return fail_unmutated();}
    if(m_gas > 0 && !dd_gather_records_async("gpu_domain_pack_gas", gbuf, (const struct gas_cell_data *) cp, (int64_t) m_gas, ord)) {return fail_unmutated();}
    if(!dd_fence("gpu_domain_pack_all", m)) {return 0;}
    if(!direct) {
        if(!gizmo_gpu_copy_from_device_staged(part_host, pbuf, pb)) {return 0;}
        if(m_gas > 0 && !gizmo_gpu_copy_from_device_staged(gas_host, gbuf, gb)) {return 0;}
    }

    /* 5. Only now, with the send buffers complete, clear the flags in place.  Past this point the host pass cannot run
     *    (it finds particles by these flags), so a failure here stops the run. */
    if(!dd_for("gpu_domain_unflag", Kokkos::RangePolicy<DdExec>(0, m), KOKKOS_LAMBDA(const int j) {
        pp[(int) (ord[j] & 0xFFFFFFFFull)].Type &= 15;
    }, m)) {gizmo_fatal_hard_exit_reviewed(90032002, "gpu_domain: clearing the export flags failed after packing", __FILE__, __LINE__, __FUNCTION__);}
    if(direct) {*part_dev_out = pbuf; *gas_dev_out = gbuf;}
    return 1;
}


int gpu_domain_acquire_recv_buffers(long count_get, long count_get_gas,
                                    struct particle_data **part_dev_out, struct gas_cell_data **gas_dev_out)
{
    if(part_dev_out) {*part_dev_out = nullptr;}
    if(gas_dev_out) {*gas_dev_out = nullptr;}
    if(!part_dev_out || !gas_dev_out || count_get < 0 || count_get_gas < 0 || count_get_gas > count_get) {return 0;}
    if(!gpu_domain_device_storage_active()) {return 0;}
    if(count_get == 0) {return 1;}
    const size_t pb = (size_t) count_get * sizeof(struct particle_data);
    const size_t gb = (size_t) count_get_gas * sizeof(struct gas_cell_data);
    const size_t need_grow = (pb > g_mpi_recv_part_cap ? pb : 0)
                           + ((count_get_gas > 0 && gb > g_mpi_recv_gas_cap) ? gb : 0);
    if(need_grow > 0 && !gizmo_device_has_room(need_grow, 0.5)) {return 0;}
    if(!gizmo_gpu_grow_mpi_direct(g_mpi_recv_part, g_mpi_recv_part_cap, pb, "gpu_domain_recv_part")) {return 0;}
    if(count_get_gas > 0 && !gizmo_gpu_grow_mpi_direct(g_mpi_recv_gas, g_mpi_recv_gas_cap, gb, "gpu_domain_recv_gas")) {return 0;}
    *part_dev_out = (struct particle_data *) g_mpi_recv_part;
    *gas_dev_out  = (count_get_gas > 0) ? (struct gas_cell_data *) g_mpi_recv_gas : nullptr;
    return 1;
}


int gpu_domain_unpack_received(const struct particle_data *part_dev, const struct gas_cell_data *gas_dev,
                               int gas_dst_start, long count_get_gas,
                               int other_dst_start, long count_get_other)
{
    if(count_get_gas < 0 || count_get_other < 0) {return 0;}
    if(count_get_gas == 0 && count_get_other == 0) {return 1;}
    if(!part_dev || (count_get_gas > 0 && !gas_dev)) {return 0;}
    if(count_get_gas > 0) {
        if(!dd_gather_records("gpu_domain_recv_part_gas", P + gas_dst_start, part_dev, (int64_t) count_get_gas,
                              (const unsigned long long *) nullptr)) {
            if(!gizmo_gpu_copy_from_device_staged(P + gas_dst_start, part_dev,
                                                  (size_t) count_get_gas * sizeof(struct particle_data))) {return 0;}
        }
        if(!dd_gather_records("gpu_domain_recv_gas", CellP + gas_dst_start, gas_dev, (int64_t) count_get_gas,
                              (const unsigned long long *) nullptr)) {
            if(!gizmo_gpu_copy_from_device_staged(CellP + gas_dst_start, gas_dev,
                                                  (size_t) count_get_gas * sizeof(struct gas_cell_data))) {return 0;}
        }
    }
    if(count_get_other > 0) {
        if(!dd_gather_records("gpu_domain_recv_part_oth", P + other_dst_start, part_dev + count_get_gas,
                              (int64_t) count_get_other, (const unsigned long long *) nullptr)) {
            if(!gizmo_gpu_copy_from_device_staged(P + other_dst_start, part_dev + count_get_gas,
                                                  (size_t) count_get_other * sizeof(struct particle_data))) {return 0;}
        }
    }
    return 1;
}


void gpu_domain_free_send_buffers(struct particle_data *part_dev, struct gas_cell_data *gas_dev)
{
    /* Persistent MPI-direct send buffers are retained across exchanges to preserve
     * Cray GTL intra-node IPC handle validity; freed at shutdown in gpu_domain_release_mpi_direct(). */
    (void) part_dev;
    (void) gas_dev;
}

void gpu_domain_release_mpi_direct(void)
{
    if(g_mpi_send_part) {gizmo_gpu_free_mpi_direct(g_mpi_send_part); g_mpi_send_part = nullptr; g_mpi_send_part_cap = 0;}
    if(g_mpi_send_gas)  {gizmo_gpu_free_mpi_direct(g_mpi_send_gas);  g_mpi_send_gas  = nullptr; g_mpi_send_gas_cap  = 0;}
    if(g_mpi_recv_part) {gizmo_gpu_free_mpi_direct(g_mpi_recv_part); g_mpi_recv_part = nullptr; g_mpi_recv_part_cap = 0;}
    if(g_mpi_recv_gas)  {gizmo_gpu_free_mpi_direct(g_mpi_recv_gas);  g_mpi_recv_gas  = nullptr; g_mpi_recv_gas_cap  = 0;}
}


int gpu_domain_move_records(const int *dst, const int *src, int n_moves, int with_cells)
{
    if(n_moves <= 0) {return 1;}
    if(!dst || !src || !gpu_domain_takes(NumPart)) {return 0;}
    DdBusyGuard busy;
    int *lists = (int *) dd_buf_reserve(g_small, 2 * (size_t) n_moves * sizeof(int), "gpu_domain_small");
    if(!lists) {return 0;}
    struct gizmo_gpu_copy_region regs[2] = {
        {lists, dst, (size_t) n_moves * sizeof(int)},
        {lists + n_moves, src, (size_t) n_moves * sizeof(int)}
    };
    if(!gizmo_gpu_copy_to_device_staged_batch(regs, 2)) {return 0;}
    /* Once any mutating kernel is submitted, host fallback cannot safely replay potentially
     * overwritten slots: report -1 and request controlled stop on post-launch error. */
    if(!dd_move_records_async("gpu_domain_move_part", P, lists, lists + n_moves, (int64_t) n_moves)
       || (with_cells && !dd_move_records_async("gpu_domain_move_gas", CellP, lists, lists + n_moves, (int64_t) n_moves))
       || !dd_fence("gpu_domain_move_all", n_moves)) {
        gizmo_request_controlled_stop(90032003, "gpu_domain_move_records failed after mutating launch",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    return 1;
}


int gpu_domain_swap_records(const int *a, const int *b, int n_swaps, int with_cells)
{
    if(n_swaps <= 0) {return 1;}
    if(!a || !b || !gpu_domain_takes(NumPart)) {return 0;}
    DdBusyGuard busy;
    int *lists = (int *) dd_buf_reserve(g_small, 2 * (size_t) n_swaps * sizeof(int), "gpu_domain_small");
    if(!lists) {return 0;}
    struct gizmo_gpu_copy_region regs[2] = {
        {lists, a, (size_t) n_swaps * sizeof(int)},
        {lists + n_swaps, b, (size_t) n_swaps * sizeof(int)}
    };
    if(!gizmo_gpu_copy_to_device_staged_batch(regs, 2)) {return 0;}
    if(!dd_swap_records_async("gpu_domain_swap_part", P, lists, lists + n_swaps, (int64_t) n_swaps)
       || (with_cells && !dd_swap_records_async("gpu_domain_swap_gas", CellP, lists, lists + n_swaps, (int64_t) n_swaps))
       || !dd_fence("gpu_domain_swap_all", n_swaps)) {
        gizmo_request_controlled_stop(90032004, "gpu_domain_swap_records failed after mutating launch",
                                      __FILE__, __LINE__, __FUNCTION__);
        return -1;
    }
    return 1;
}


int gpu_domain_move_records_two_phase(const int *gas_dst, const int *gas_src, int n_gas_moves,
                                      const int *ng_dst, const int *ng_src, int n_ng_moves)
{
    if(n_gas_moves <= 0 && n_ng_moves <= 0) {return 1;}
    if((n_gas_moves > 0 && (!gas_dst || !gas_src)) || (n_ng_moves > 0 && (!ng_dst || !ng_src))) {return 0;}
    if(!gpu_domain_takes(NumPart)) {return 0;}
    DdBusyGuard busy;
    const size_t n_gas = (n_gas_moves > 0) ? (size_t) n_gas_moves : 0;
    const size_t n_ng  = (n_ng_moves  > 0) ? (size_t) n_ng_moves  : 0;
    const size_t total_ints = 2 * (n_gas + n_ng);
    /* Stage BOTH index sets before launching any mutating kernel so a pre-launch decline
     * leaves P[]/CellP[] completely untouched. */
    int *lists = (int *) dd_buf_reserve(g_small, total_ints * sizeof(int), "gpu_domain_small");
    if(!lists) {return 0;}
    struct gizmo_gpu_copy_region regs[4];
    int n_regs = 0;
    int *d_gas_dst = lists;
    int *d_gas_src = d_gas_dst + n_gas;
    int *d_ng_dst  = d_gas_src + n_gas;
    int *d_ng_src  = d_ng_dst  + n_ng;
    if(n_gas > 0) {
        regs[n_regs++] = {d_gas_dst, gas_dst, n_gas * sizeof(int)};
        regs[n_regs++] = {d_gas_src, gas_src, n_gas * sizeof(int)};
    }
    if(n_ng > 0) {
        regs[n_regs++] = {d_ng_dst, ng_dst, n_ng * sizeof(int)};
        regs[n_regs++] = {d_ng_src, ng_src, n_ng * sizeof(int)};
    }
    if(!gizmo_gpu_copy_to_device_staged_batch(regs, n_regs)) {return 0;}

    if(n_gas > 0) {
        if(!dd_move_records_async("gpu_domain_rearrange_gas_p", P, d_gas_dst, d_gas_src, (int64_t) n_gas)
           || !dd_move_records_async("gpu_domain_rearrange_gas_c", CellP, d_gas_dst, d_gas_src, (int64_t) n_gas)
           || !dd_fence("gpu_domain_rearrange_gas_fence", (long long) n_gas)) {
            gizmo_request_controlled_stop(90032005, "gpu_domain_move_records_two_phase gas phase failed",
                                          __FILE__, __LINE__, __FUNCTION__);
            return -1;
        }
    }
    if(n_ng > 0) {
        if(!dd_move_records_async("gpu_domain_rearrange_ng_p", P, d_ng_dst, d_ng_src, (int64_t) n_ng)
           || !dd_fence("gpu_domain_rearrange_ng_fence", (long long) n_ng)) {
            gizmo_request_controlled_stop(90032006, "gpu_domain_move_records_two_phase non-gas phase failed",
                                          __FILE__, __LINE__, __FUNCTION__);
            return -1;
        }
    }
    return 1;
}


int gpu_domain_rearrange_find_type_swaps(int ngas, int n, int *gas_bad_out, int *nongas_gas_out,
                                         int max_swaps, int *n_gas_bad_out, int *n_nongas_gas_out)
{
    if(!n_gas_bad_out || !n_nongas_gas_out || ngas <= 0 || ngas >= n || max_swaps < 0 || !gpu_domain_takes(n)) {return 0;}
    const struct particle_data *pp = P;
    uint64_t packed = 0;
    if(!dd_reduce("gpu_domain_type_swap_count", n, KOKKOS_LAMBDA(const int k, uint64_t &acc) {
        if(k < ngas) {
            if(pp[k].Type != 0) {acc += 1ull;}
        } else {
            if(pp[k].Type == 0) {acc += (1ull << 32);}
        }
    }, Kokkos::Sum<uint64_t>(packed))) {return 0;}
    const int n_gas_bad = (int) (packed & 0xFFFFFFFFull);
    const int n_ng_gas  = (int) (packed >> 32);
    *n_gas_bad_out    = n_gas_bad;
    *n_nongas_gas_out = n_ng_gas;
    if(n_gas_bad == 0) {return 1;}
    if(!gas_bad_out || !nongas_gas_out || n_gas_bad > max_swaps || n_ng_gas > max_swaps) {return 2;}

    const size_t total_ints = (size_t) n_gas_bad + (size_t) n_ng_gas;
    DdBusyGuard busy;
    int *d_buf = (int *) dd_buf_reserve(g_small, total_ints * sizeof(int), "gpu_domain_small");
    if(!d_buf) {return 0;}
    int *d_gas_bad = d_buf;
    int *d_ng_gas  = d_buf + n_gas_bad;

    int64_t tot_gb = 0, tot_ng = 0;
    try {
        Kokkos::parallel_scan("gpu_domain_type_swap_gas", Kokkos::RangePolicy<DdExec>(0, ngas),
            KOKKOS_LAMBDA(const int i, int64_t &before, const bool last) {
                if(pp[i].Type != 0) {
                    if(last && before < (int64_t) n_gas_bad) {d_gas_bad[before] = i;}
                    before += 1;
                }
            }, tot_gb);
        if(n_ng_gas > 0) {
            const int n_rest = n - ngas;
            Kokkos::parallel_scan("gpu_domain_type_swap_ng", Kokkos::RangePolicy<DdExec>(0, n_rest),
                KOKKOS_LAMBDA(const int s, int64_t &before, const bool last) {
                    const int j = ngas + s;
                    if(pp[j].Type == 0) {
                        if(last && before < (int64_t) n_ng_gas) {d_ng_gas[before] = j;}
                        before += 1;
                    }
                }, tot_ng);
        }
        Kokkos::fence("gpu_domain_type_swap_scan");
    } catch(...) {dd_recover(); return 0;}
    if(gizmo_gpu_check_last_error("gpu_domain_type_swap_scan", n)) {return 0;}
    if(tot_gb != (int64_t) n_gas_bad || tot_ng != (int64_t) n_ng_gas) {return 0;}

    if(!gizmo_gpu_copy_from_device_staged(gas_bad_out, d_gas_bad, (size_t) n_gas_bad * sizeof(int))) {return 0;}
    if(n_ng_gas > 0 && !gizmo_gpu_copy_from_device_staged(nongas_gas_out, d_ng_gas, (size_t) n_ng_gas * sizeof(int))) {return 0;}
    return 1;
}


int gpu_domain_rearrange_scan_dead(int n, int ngas, int *first_bad_out,
                                   long long *n_dead_gas_out, long long *n_dead_nongas_out)
{
    if(!first_bad_out || !n_dead_gas_out || !n_dead_nongas_out || !gpu_domain_takes(n)) {return 0;}
    DdDeadScan f;
    f.pp = P;
    f.n = n;
    f.ngas = ngas;
    int64_t v[3] = {(int64_t) n, 0, 0};
    try {
        Kokkos::View<int64_t *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged>> rv(v, 3);
        Kokkos::parallel_reduce("gpu_domain_rearrange_scan_dead", Kokkos::RangePolicy<DdExec>(0, n), f, rv);
        Kokkos::fence("gpu_domain_rearrange_scan_dead");
    } catch(...) {dd_recover(); return 0;}
    if(gizmo_gpu_check_last_error("gpu_domain_rearrange_scan_dead", n)) {return 0;}
    *first_bad_out     = (v[0] < (int64_t) n) ? (int) v[0] : n;
    *n_dead_gas_out    = (long long) v[1];
    *n_dead_nongas_out = (long long) v[2];
    return 1;
}


int gpu_domain_rearrange_gather_dead(int first_bad, int n, struct GpuDeadMeta *meta_out,
                                     int max_meta, int *n_meta_out)
{
    if(!meta_out || !n_meta_out || first_bad < 0 || first_bad >= n || max_meta <= 0 || !gpu_domain_takes(n)) {return 0;}
    DdBusyGuard busy;
    struct GpuDeadMeta *d_meta = (struct GpuDeadMeta *)
        dd_buf_reserve(g_bulk, (size_t) max_meta * sizeof(struct GpuDeadMeta), "gpu_domain_bulk");
    if(!d_meta) {return 0;}
    const struct particle_data *pp = P;
    const int span = n - first_bad;
    int64_t total = 0;
    try {
        Kokkos::parallel_scan("gpu_domain_rearrange_gather_dead", Kokkos::RangePolicy<DdExec>(0, span),
            KOKKOS_LAMBDA(const int s, int64_t &before, const bool last) {
                const int k = first_bad + s;
                const double m = (double) pp[k].Mass;
                if(m <= 0.0 || !isfinite(m)) {
                    if(last && before < (int64_t) max_meta) {
                        struct GpuDeadMeta rec;
                        rec.idx      = k;
                        rec.type     = (short) pp[k].Type;
                        rec.timebin  = (short) pp[k].TimeBin;
#ifdef GALSF_RESOLVEDISM_RECORDS
                        rec.star_idx = pp[k].StarIdx;
#else
                        rec.star_idx = 0;
#endif
                        d_meta[before] = rec;
                    }
                    before += 1;
                }
            }, total);
        Kokkos::fence("gpu_domain_rearrange_gather_dead");
    } catch(...) {dd_recover(); return 0;}
    if(gizmo_gpu_check_last_error("gpu_domain_rearrange_gather_dead", span) || total != (int64_t) max_meta) {return 0;}
    if(!gizmo_gpu_copy_from_device_staged(meta_out, d_meta, (size_t) total * sizeof(struct GpuDeadMeta))) {return 0;}
    *n_meta_out = (int) total;
    return 1;
}


int gpu_domain_timebin_compact(int n, uint16_t **tags_out, double *sfr_by_bin,
                               double *sink_mass_by_bin, double *sink_dynmass_by_bin,
                               double *sink_mdot_by_bin, double *sink_medd_by_bin)
{
    if(tags_out) {*tags_out = nullptr;}
    if(!tags_out || n <= 0 || !gpu_domain_takes(n)) {return 0;}
    DdBusyGuard busy;
    try {if(g_timebin_tags.size() < (size_t)n) {g_timebin_tags.resize((size_t)n);}}
    catch(const std::bad_alloc &) {return 0;}
    uint16_t *d_tags = (uint16_t *) dd_buf_reserve(g_bulk, (size_t)n * sizeof(uint16_t), "gpu_domain_timebin_tags");
    double *d_sum = (double *) dd_buf_reserve(g_small, (size_t)5 * TIMEBINS * sizeof(double), "gpu_domain_timebin_sums");
    if(!d_tags || !d_sum) {return 0;}
    double h_sum[5 * TIMEBINS] = {0};
    const int team_size = gizmo_gpu_default_space_is_host() ? 1 : 256;
    const int n_teams = (n < 256) ? n : 256;
    const struct particle_data *pp = P;
    const struct gas_cell_data *cp = CellP;
    using TeamPol = Kokkos::TeamPolicy<DdExec>;
    using Scratch = Kokkos::View<double*, Kokkos::DefaultExecutionSpace::scratch_memory_space, Kokkos::MemoryTraits<Kokkos::Unmanaged>>;
    const size_t scratch_bytes = Scratch::shmem_size((size_t)5 * TIMEBINS);
    try {
        Kokkos::deep_copy(Kokkos::View<double*, GIZMO_KOKKOS_DEVICE_SPACE, Kokkos::MemoryTraits<Kokkos::Unmanaged>>(d_sum, (size_t)5 * TIMEBINS), 0.0);
        TeamPol pol(DdExec(), n_teams, team_size);
        pol.set_scratch_size(0, Kokkos::PerTeam(scratch_bytes));
        Kokkos::parallel_for("gpu_domain_timebin_compact", pol, KOKKOS_LAMBDA(const TeamPol::member_type &team) {
            Scratch s(team.team_scratch(0), (size_t)5 * TIMEBINS);
            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, 5 * TIMEBINS), [&](int k) {s(k) = 0.0;});
            team.team_barrier();
            const int lo = (int)(((long long)team.league_rank() * n) / n_teams);
            const int hi = (int)(((long long)(team.league_rank() + 1) * n) / n_teams);
            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, lo, hi), [&](int i) {
        const short tp = (short) pp[i].Type;
                const int tb = (int) pp[i].TimeBin;
                const bool mass_pos = pp[i].Mass > 0;
                d_tags[i] = (uint16_t)((tb & 0xFF) | (tp == 0 ? 0x100u : 0u) | (mass_pos ? 0x200u : 0u));
#ifdef GALSF
                if(tp == 0 && tb >= 0 && tb < TIMEBINS) {Kokkos::atomic_add(&s(tb), (double)cp[i].Sfr);}
#endif
#ifdef SINK_PARTICLES
                if(tp == 5 && tb >= 0 && tb < TIMEBINS) {
                    const double sm = (double)pp[i].Sink_Mass;
                    const double smd = (double)pp[i].Sink_Mdot;
                    Kokkos::atomic_add(&s[TIMEBINS + tb], sm);
                    Kokkos::atomic_add(&s[2 * TIMEBINS + tb], (double)pp[i].Mass);
                    Kokkos::atomic_add(&s[3 * TIMEBINS + tb], smd);
                    if(sm > 0.0) {Kokkos::atomic_add(&s[4 * TIMEBINS + tb], smd / sm);}
                }
#endif
            });
            team.team_barrier();
            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, 5 * TIMEBINS), [&](int k) {
                if(s(k) != 0.0) {Kokkos::atomic_add(&d_sum[k], s(k));}
            });
        });
        Kokkos::fence("gpu_domain_timebin_compact");
        if(gizmo_gpu_check_last_error("gpu_domain_timebin_compact", n)) {return 0;}
        if(!gizmo_gpu_copy_from_device_staged(g_timebin_tags.data(), d_tags, (size_t)n * sizeof(uint16_t))) {return 0;}
        if(!gizmo_gpu_copy_from_device_staged(h_sum, d_sum, sizeof(h_sum))) {return 0;}
    } catch(...) {dd_recover(); return 0;}
    if(sfr_by_bin) {for(int b=0;b<TIMEBINS;b++) sfr_by_bin[b]=h_sum[b];}
    if(sink_mass_by_bin) {for(int b=0;b<TIMEBINS;b++) sink_mass_by_bin[b]=h_sum[TIMEBINS+b];}
    if(sink_dynmass_by_bin) {for(int b=0;b<TIMEBINS;b++) sink_dynmass_by_bin[b]=h_sum[2*TIMEBINS+b];}
    if(sink_mdot_by_bin) {for(int b=0;b<TIMEBINS;b++) sink_mdot_by_bin[b]=h_sum[3*TIMEBINS+b];}
    if(sink_medd_by_bin) {for(int b=0;b<TIMEBINS;b++) sink_medd_by_bin[b]=h_sum[4*TIMEBINS+b];}
    *tags_out = g_timebin_tags.data();
    return 1;
}


int gpu_domain_filter_positive_mass(const int *cand, int n_cand, unsigned char *keep_out)
{
    if(n_cand <= 0) {return 1;}
    if(!cand || !keep_out || !gpu_domain_takes(n_cand)) {return 0;}
    DdBusyGuard busy;
    const size_t idx_bytes  = (size_t) n_cand * sizeof(int);
    const size_t keep_off   = (idx_bytes + 15ULL) & ~15ULL;
    const size_t total_bytes = keep_off + (size_t) n_cand * sizeof(unsigned char);
    char *d_buf = (char *) dd_buf_reserve(g_small, total_bytes, "gpu_domain_small");
    if(!d_buf) {return 0;}
    int *d_cand = (int *) d_buf;
    unsigned char *d_keep = (unsigned char *) (d_buf + keep_off);
    if(!gizmo_gpu_copy_to_device_staged(d_cand, cand, idx_bytes)) {return 0;}
    const struct particle_data *pp = P;
    if(!dd_for("gpu_domain_filter_positive_mass", Kokkos::RangePolicy<DdExec>(0, n_cand), KOKKOS_LAMBDA(const int k) {
        d_keep[k] = (pp[d_cand[k]].Mass > 0) ? (unsigned char) 1 : (unsigned char) 0;
    }, n_cand)) {return 0;}
    return gizmo_gpu_copy_from_device_staged(keep_out, d_keep, (size_t) n_cand * sizeof(unsigned char)) ? 1 : 0;
}

#ifdef SINK_PARTICLES
int gpu_domain_zero_swallow_id(int n)
{
    if(n <= 0 || !gpu_domain_takes(n)) {return 0;}
    struct particle_data *pp = P;
    if(!dd_for("gpu_domain_zero_swallow_id", Kokkos::RangePolicy<DdExec>(0, n), KOKKOS_LAMBDA(const int i) {
        pp[i].SwallowID = 0;
    }, n)) {return 0;}
    return 1;
}
#endif


int gpu_domain_move_range(int dst_start, int src_start, int n)
{
    if(n <= 0 || dst_start == src_start) {return 1;}
    const long long gap = (long long) dst_start - (long long) src_start;
    if((gap < 0 ? -gap : gap) < (long long) n || !gpu_domain_takes(NumPart)) {return 0;}
    struct particle_data *pp = P;
    return dd_gather_records("gpu_domain_move_range", pp + dst_start, (const struct particle_data *) (pp + src_start), (int64_t) n,
                             (const unsigned long long *) nullptr) ? 1 : 0;
}


void gpu_domain_end_decomp(void)
{
    g_dest_n = -1;
    g_timebin_tags.clear();
    const size_t total = g_bulk.cap + g_dest.cap + g_small.cap + g_pack.cap;
    if(total <= GPU_DOMAIN_SCRATCH_RETAIN_CAP) {return;}
    /* Only release buffers when retained scratch exceeds the 256 MiB cap; use a single fence. */
    DdBuf *bufs[4] = {&g_pack, &g_bulk, &g_dest, &g_small};
    size_t keep = total;
    bool fenced = false;
    for(int i = 0; i < 4 && keep > GPU_DOMAIN_SCRATCH_RETAIN_CAP; i++) {
        if(bufs[i]->p) {
            if(!fenced) {
                try { Kokkos::fence("gpu_domain_end_decomp_trim"); }
                catch(...) { return; }
                fenced = true;
            }
            keep -= bufs[i]->cap;
            dd_buf_free_unfenced(*bufs[i]);
        }
    }
}

extern "C" int gpu_domain_trim_if_idle(void)
{
    if(g_domain_scratch_in_use > 0 || g_dest_n >= 0) {return 0;}
    if(!g_bulk.p && !g_dest.p && !g_small.p && !g_pack.p) {return 0;}
    try { Kokkos::fence("gpu_domain_trim_if_idle"); }
    catch(...) { return 0; }
    dd_buf_free_unfenced(g_bulk);
    dd_buf_free_unfenced(g_dest);
    dd_buf_free_unfenced(g_small);
    dd_buf_free_unfenced(g_pack);
    return 1;
}

void gpu_domain_release(void)
{
    if(g_bulk.p || g_dest.p || g_small.p || g_pack.p) {
        try { Kokkos::fence("gpu_domain_release"); }
        catch(...) {}
        dd_buf_free_unfenced(g_bulk);
        dd_buf_free_unfenced(g_dest);
        dd_buf_free_unfenced(g_small);
        dd_buf_free_unfenced(g_pack);
    }
    g_dest_n = -1;
    std::vector<uint16_t>().swap(g_timebin_tags);
}
