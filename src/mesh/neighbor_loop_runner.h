/* mesh/neighbor_loop_runner.h — generic neighbor-loop runner for GIZMO.
 *
 * Single source of truth for the neighbor-loop interface every GIZMO physics
 * loop is migrated onto. The interface is the binding contract; new patterns
 * (write modes, iterative loops, identity sidecars) are DECLARED in the
 * interface so callers don't reshape when their needs are added; runtime
 * policy on unsupported features is documented below (TL;DR: Mode A fallback
 * in production; abort when Mode B is required; static_assert only for internally
 * inconsistent specs).
 *
 * The user-facing copy-pasteable Spec skeleton is below ("NeighborLoopSpec —
 * copy-pasteable skeleton for a new physics loop"). For a worked example,
 * read sinks/sink_env1_loop.h.
 *
 * ============================================================================
 * Three-epoch host/device staging contract
 * ============================================================================
 *
 *   The runner separates per-active staging into three timing points so a
 *   spec can match the byte-exact state epoch the legacy device kernel saw.
 *   For sink_env1 these epochs reproduce the prior sink_environment.cc /
 *   sink_environment_gpu.cc timing exactly.
 *
 *   (1) HOST, pre-arena:
 *         search_radius(args, slot, i) -> double
 *       Reads external state (e.g. P[i].KernelRadius) BEFORE arena_acquire
 *       / drift / freshness. Equivalent to the radii staging that legacy
 *       callers performed in their host loop just after building the
 *       active-particle list. Result is staged into a UVM radii[num_active]
 *       array; Mode A's gpu_ngb_list_build receives it directly, Mode B's
 *       walker reads it per-query.
 *
 *   (2) HOST, pre-arena:
 *         populate_call_scalars(args) -> CallScalars
 *       Captures per-call scalar globals (cosmology factors, gravity
 *       constant, kernel radii, etc.) into a typed POD struct. Captured
 *       once per call; replicated by-value into the device-side lambda
 *       capture so the kernel never reaches into globals. CallScalars
 *       must be std::is_trivially_copyable_v.
 *
 *   (3) DEVICE (or host for Mode B walker), post-NGL-build:
 *         KOKKOS_INLINE_FUNCTION
 *         load_active(ctx, slot, i, h_search, cs) -> ActiveData
 *       Reads ctx.P[i] / ctx.CellP[i] (UVM-resident, post-arena/drift)
 *       and combines with the host-staged h_search and CallScalars.
 *       `slot` is the position of particle i in the CALLER's active_list --
 *       the layout populate_device_context staged per-active state in -- on
 *       every path and every iteration, whatever compaction or subgroup the
 *       runner is working through (neighbor_loop_args::active_call_slot).
 *       Runner launches a tiny Kokkos parallel_for that fills
 *       ActiveData[num_active]. Mode A's pair-kernel launch reads this
 *       array; the Mode B walker calls the SAME function host-side per
 *       query. Same KOKKOS_INLINE_FUNCTION on both paths.
 *       ⚠ In Mode A that array is DEVICE-RESIDENT, not host-readable: it is
 *       written by the staging kernel and read by the pair kernel, both on
 *       the device. A Spec must not add host reads of it (a finite check, a
 *       debug dump) -- those compile everywhere and work on a host-only
 *       backend, where the device and shared spaces are the same type, then
 *       fault on CUDA/HIP. Host-visible per-active state belongs in
 *       AccumData, which stays host-readable for the writeback.
 *
 *   NeighborData is DEVICE-CALLABLE (and host-callable in Mode B):
 *     KOKKOS_INLINE_FUNCTION
 *     load_neighbor(ctx, j, id, active) -> NeighborData
 *       Optional cache_mode_b_neighbor = true declares that load_neighbor is
 *       side-effect-free, depends only on ctx and j, and that its loaded fields
 *       remain stable throughout host pair evaluation (including self-pairs).
 *     Receives a DeviceContext containing UVM-resident pointers (P, CellP,
 *     plus spec-specific extension if Spec::DeviceContext extends the
 *     base). Same function called from device (Mode A) and host (Mode B,
 *     Brute) — KOKKOS_INLINE_FUNCTION compiles to inline on both.
 *     Implementation must use only device-safe constructs (no std:: I/O,
 *     no host-only helpers); same constraint as the pair_kernel.
 *
 *   Accumulator zeroing:
 *     KOKKOS_INLINE_FUNCTION zero_accum(AccumData& out)
 *     Spec-owned. Generic runner does NOT bake in memset on AccumData;
 *     the spec decides (e.g. memset for POD, structured zeroing for
 *     non-trivial members).
 *
 *   Writebacks are HOST-ONLY:
 *     apply_active_writeback(args, slot, i, accum)
 *     apply_neighbor_writeback(args, j, scatter)   // scatter modes only
 *     After dispatch returns, the runner copies AccumData back to host
 *     (no-op for Mode B/Brute; UVM-coherent for Mode A) and applies
 *     writebacks on the host. Spec is responsible for any further state
 *     scatter (e.g. SinkTempInfo population).
 *
 *   pair_kernel signature (single-source-of-truth lever; contract §"Pair kernel signature"):
 *     KOKKOS_INLINE_FUNCTION
 *     static void pair_kernel(const ActiveData& a,
 *                             const NeighborData& nb,
 *                             AccumData&  active_out,
 *                             ScatterData& nb_out,
 *                             const CallScalars& cs);
 *   Both outputs ALWAYS in the signature. `cs` is the per-call snapshot,
 *   passed once rather than carried on every active (see TRAP 1). ScatterData=NoScatter for
 *   ActiveReduceOnly compiles to zero-cost. Kernel writes both sides of
 *   any pair interaction in ONE place — never split into "active-side
 *   kernel" + "neighbor-side kernel" (the duplicate-logic trap this
 *   design explicitly avoids).
 *
 *   No `int j` parameter. The kernel cannot tell whether nb came from local
 *   P[j], a Mode A ghost, a Mode B remote reply, or brute. Identity arrives
 *   via the spec's NeighborData (ordinary fields) or via the runner-
 *   populated IdentitySidecar passed to load_neighbor (only fields the
 *   spec's IdentityFields opts in to are valid; others are zero).
 *
 *   Self-skip on identity: physics-meaningful fields like P[j].ID for "is
 *   this the same particle I'm asking about?" SHOULD live as a normal field
 *   on NeighborData, loaded by load_neighbor — they're physics, not
 *   identity in the contract sense. IdentityFields is reserved for
 *   transport-aware metadata (owner_rank, local_index for ownership/
 *   tie-breaking when the same i can be reached from multiple paths).
 *
 * ============================================================================
 * Dispatch policy (the three behaviors)
 * ============================================================================
 *
 *   1. Internally inconsistent spec (compile-time): static_assert at the
 *      top of run_neighbor_loop<Spec> rejects (e.g. ActiveReduceOnly with
 *      non-empty ScatterData; iterative loop without after_iter; etc.).
 *      Caller must fix the spec.
 *
 *   2. Force-Mode-B + unimplemented Mode B feature (runtime abort): when
 *      args.dispatch_override = B OR Spec::force_modeb_required = true, and
 *      the dispatch chooses Mode B but the runner doesn't yet implement
 *      that combination, the runner aborts loudly. This is the gate for
 *      unit-test suites forcing the tiny-N path.
 *
 *   3. Default production with unimplemented Mode B feature (runtime
 *      fallback): dispatch falls through to Mode A and logs a one-time
 *      warning identifying the (loop_name, missing-feature) pair. Lets
 *      callers adopt the runner immediately and pick up Mode B as the
 *      runner gains coverage.
 *
 *   args.dispatch_override = A forces Mode A for that call regardless of
 *   spec or threshold (regression baseline / sanity).
 *
 * ============================================================================
 * Per-loop spec carries:
 *
 *     - identifier:       loop_name (drives env gates / PHASE0 labels)
 *     - typed payloads:   ActiveData, NeighborData, AccumData, ScatterData
 *     - device context:   DeviceContext (defaults to base; spec extends if needed)
 *     - search spec:      search_mode, neighbor_type_mask, radius_policy,
 *                         search_radius(active)
 *     - writeback spec:   write_pattern + reduction ops via apply_*_writeback
 *     - identity opt-in:  IdentityFields (defaults NoIdentity)
 *     - iter driver:      IterControl after_iter() (defaults NotIterative)
 *     - hooks (host):     search_radius, populate_call_scalars,
 *                         apply_active_writeback,
 *                         apply_neighbor_writeback (scatter only),
 *                         populate_device_context (optional extension)
 *     - hooks (device):   load_neighbor, pair_kernel
 *
 * Generic runner does:
 *     - dispatch:  Mode A vs Mode B vs Brute — the caller's per-call
 *                  override, else Allreduce'd Nactive vs threshold
 *     - search:    coarse predicate, type mask + per-type hmax pruning
 *     - transport: ghost (Mode A) or peer-to-peer (Mode B)
 *     - drift:     lazy drift_particle on j candidates pre-kernel
 *     - timing:    PHASE0 instrumentation per loop_name
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */
#ifndef GIZMO_NEIGHBOR_LOOP_RUNNER_H
#define GIZMO_NEIGHBOR_LOOP_RUNNER_H

#include <cstdint>
#include <vector>
#include <type_traits>
#include "../declarations/constants.h"  /* NODELISTLENGTH (NlrQueryEnvelope start-node list) */
#include "mode_b_local_walker.h"  /* SearchMode, RadiusPolicy already declared */

/* NLR_INLINE_FUNCTION — private host+device-callable macro for runner-owned
 * accessors (currently just NeighborLoopDeviceContextBase::particle_type).
 *
 * Aliases to KOKKOS_INLINE_FUNCTION when the consuming TU has already
 * included <Kokkos_Core.hpp> (true of all GPU TUs in this codebase: they
 * include Kokkos_Core.hpp before any header chain that pulls runner.h);
 * otherwise falls back to plain `inline` (host-only).
 *
 * Why NOT a fallback `#define KOKKOS_INLINE_FUNCTION inline` (footgun): defining the global Kokkos macro to plain `inline` from this
 * header poisons future includes of <Kokkos_Core.hpp> — Kokkos guards its
 * own definition with `#ifndef`, so a misordered include (runner.h first,
 * then Kokkos_Core.hpp) leaves KOKKOS_INLINE_FUNCTION permanently
 * mis-defined as plain inline for the rest of compilation. Every Kokkos-
 * style accessor in that TU would silently become host-only. The
 * NLR_INLINE_FUNCTION indirection avoids the global poisoning: only
 * runner-tagged accessors are affected by the fallback, and only in TUs
 * that include runner.h before Kokkos (i.e., currently never).
 *
 * Audit invariant: every GPU TU including this header MUST include
 * <Kokkos_Core.hpp> first. Verified true for all 7 current GPU consumers
 * (gravity/ags_density_gpu.cc, gravity/ags_force_gpu.cc, hydro/density_gpu.cc,
 * sinks/sink_feed_loop.cc, sinks/sink_env2_loop.cc, sinks/sink_swk_loop.cc,
 * mesh/neighbor_loop_runner.cc).
 */
#ifdef KOKKOS_INLINE_FUNCTION
#define NLR_INLINE_FUNCTION KOKKOS_INLINE_FUNCTION
#else
#define NLR_INLINE_FUNCTION inline
#endif
#include "gpu_neighbor_list.h"    /* gpu_neighbor_list_t (NlrIterDriver Mode A fields) */
#include "neighbor_list.h"        /* GxDeviceTreeView (plain data; NOT the device traversal header, which pulls in Kokkos and breaks host TUs) */

/* ============================================================================
 * Reused enums:
 *   SearchMode:    MODE_B_SEARCH_ONEWAY, MODE_B_SEARCH_SYMMETRIC
 *   RadiusPolicy:  mode_b_radius_policy_t (MODE_B_RADIUS_GAS_KERNEL, …)
 * ========================================================================== */

/* ============================================================================
 * Writeback specification
 * ========================================================================== */

/* WritePattern describes the runner-managed accum/scatter buffers ONLY.
 * It is ORTHOGONAL to whether the pair_kernel does direct j-side writes
 * (which is governed by `uses_ghost_writeback` and the bundle manifest in
 * the Spec's .cc). A Spec may declare `ActiveReduceOnly` and still write
 * to neighbor_particle.field / neighbor_cell->field from the kernel, as
 * long as it sets `uses_ghost_writeback = true` and supplies a bundle.
 * Mode A's bundle handles reverse-comm of those writes to home ranks;
 * Mode B local + Mode B remote skip the bundle (j-side writes are local
 * on the rank that owns j). sink_feed is the first port to
 * combine `ActiveReduceOnly` with a non-empty ghost-writeback bundle. */
enum class WritePattern : int {
    ActiveReduceOnly       = 0,  /* AccumData filled; ScatterData == NoScatter.
                                    Direct j-side writes still allowed via
                                    uses_ghost_writeback bundle (orthogonal). */
    SymmetricPairScatter   = 1,  /* both filled */
    NeighborScatter        = 2,  /* AccumData == NoAccum; ScatterData filled */
    GhostWritebackRequired = 3,  /* j may live on remote rank; writeback channel */
};

/* ============================================================================
 * Per-field reduction ops
 * ========================================================================== */

enum class ReductionOp : int {
    AssignAdd = 0, Assign = 1, Max = 2, Min = 3,
    AtomicAdd = 4, AtomicMax = 5, AtomicMin = 6, AtomicCAS = 7,
};

/* ============================================================================
 * RemoteEvalMode (Mode B comm strategy)
 * ========================================================================== */

enum class RemoteEvalMode : int {
    RemoteComputesAccum             = 0,
    ReturnNeighborData              = 1,
    ReturnNeighborDataWithWriteback = 2,
};

/* ============================================================================
 * Identity sidecar
 * ========================================================================== */

struct NoIdentity {};
struct IdField_ID {};
struct IdField_LocalIndex {};
struct IdField_OwnerRank {};

template <typename... Tags>
struct WithFields {};

struct IdentitySidecar {
    unsigned long long id;        /* valid iff IdField_ID requested */
    int                local_idx;  /* valid iff IdField_LocalIndex requested */
    int                owner_rank;/* valid iff IdField_OwnerRank requested.
                                   * Mode A ghost-import metadata MUST carry
                                   * owner_rank if any spec declares this. */
};

/* ============================================================================
 * SidxCacheKind — Mode A SIDX (spatial-index cache) selection
 *
 * Each spec declares which step-persistent SIDX cache its NGL build should
 * reuse. Caches are step-scoped and shared across cooperating callers
 * (e.g. sink_env1, sink_feed, sink_swk all share the all-types cache to
 * amortize the pool/tile construction + BVH build). The runner resolves
 * the kind to a
 * gpu_spatial_index_t* internally; specs never name the global accessor.
 *
 * AllTypes implemented; GasOnly added for the density port. Specs
 * with per-subgroup variable masks use None so each CSR build gets a local
 * SIDX with exactly that subgroup's mask.
 *
 * Type-mask invariant: the chosen cache's recorded
 * type_bitmask MUST match the Spec's neighbor_type_mask. A mismatch
 * (e.g. gas-only Spec routing to the all-types cache) lets the walker
 * return wrong-type neighbors and triggers downstream drift/lazy-drift
 * aborts. gpu_ngb_list_build refuses a mismatch via cache_tbm (controlled
 * stop, empty list).
 * ========================================================================== */

enum class SidxCacheKind : int {
    AllTypes = 0,   /* gpu_step_sidx_alltypes_ptr — sink_env1/feed/swk shared (tbm=0x3f) */
    GasOnly  = 1,   /* gpu_step_sidx_ptr — gas-only callers (tbm=1), density */
    None     = 2,   /* no step-persistent cache; required for variable subgroup masks */
    /* future: PerSpecMask — implement if variable-mask callers need cache reuse. */
};

/* ============================================================================
 * ModeBEvalOMP — per-Spec eval-threading tier for Mode-B pair-kernel evaluation.
 *
 * The Mode-B discovery/collection walks are threaded by the runner for every
 * Spec above a work threshold (a runner property, not a per-spec knob). The
 * pair-kernel EVAL is classified per-spec here because only it can write
 * neighbor (j-side) state, so its thread-safety depends on the physics:
 *
 *   BitwiseReadonly — pair_kernel writes ONLY the i-side AccumData; no j-side
 *                     scatter. Threaded eval is bit-identical (per-active
 *                     candidate order is fixed). Requires uses_ghost_writeback
 *                     == false.
 *   EpsilonAtomic   — pair_kernel scatters to j via atomic ops. Threaded eval
 *                     reorders the same atomic updates -> ulp-class
 *                     nondeterminism (the class Mode-A Kokkos kernels already
 *                     exhibit). Validated by ID-sort epsilon, not bitwise.
 *   SerialOnly      — evaluated on one thread and withheld from lane division
 *                     and from Mode D. No loop carries it; see the enum for
 *                     what it would take to justify one.
 *
 * Every Spec declares its tier; omitting it does not compile.
 * ========================================================================== */

enum class ModeBEvalOMP : int {
    BitwiseReadonly = 0,
    EpsilonAtomic   = 1,
    /* No loop in the code is SerialOnly, and none may become one without a
       demonstrated physical necessity that Phil has approved: a serial tier
       withholds a loop from the threaded host walker, from lane division on the
       device and from Mode D, while the device kernel already evaluates every
       row concurrently, so it protects nothing a device path does not already
       do. Order dependence of neighbour-side writes at the level of the
       integration error is accepted; a genuine read-then-write hazard is
       resolved with the right atomic (a max for a claim, a clamped subtraction
       for a drain), not by serialising the loop. */
    SerialOnly      = 2,
};

/* ============================================================================
 * DeviceContext base
 *
 * Specs may extend by typedef-ing `DeviceContext` to a struct that publicly
 * inherits NeighborLoopDeviceContextBase and adds spec-specific UVM pointers.
 * If extension is used, the spec MUST also provide:
 *
 *   static void populate_device_context(const neighbor_loop_args& args,
 *                                       DeviceContext& ctx);
 *
 * The runner detects extension via type-trait check on Spec::DeviceContext
 * and conditionally invokes populate_device_context.
 * ========================================================================== */

struct NeighborLoopDeviceContextBase {
    struct particle_data *P;
    struct gas_cell_data *CellP;
    struct particle_data *P_write = nullptr;   /* canonical live P when P/CellP point to a read-only HBM mirror */
    int                   num_total;

    /* Set by a Spec's populate_device_context when it could not obtain one of
     * its buffers (the hook has already requested a controlled stop naming it,
     * and left every pointer it owns null, which cleanup_device_context
     * tolerates). The runner then skips this call's kernel work; the failing
     * hook cannot do that itself, because it does not know which dispatch
     * path is executing it. */
    int populate_failed = 0;

    /* Set to 1 by the runner on host-walker (Mode B) calls that never launch a
     * device kernel; Specs may stage their per-call context buffers in plain
     * host memory instead of SharedSpace when this is set. */
    int host_only = 0;

    /* Path-correct accessor for particle Type. Reads through the ctx's own
     * P pointer (Mode A: arena-resident P_gpu; Mode B: request-driven local
     * slab — both assigned to ctx.P by the path-specific init paths).
     * NEVER reads global P (preserves guideline #3: no globals on Mode B
     * tiny-N path).
     *
     * host+device callable via NLR_INLINE_FUNCTION, which
     * aliases to KOKKOS_INLINE_FUNCTION when Kokkos is available. The
     * partition-key assertion in run_neighbor_loop_iterative calls this
     * from host driver code, and future Specs may call it from device-side
     * helpers via Spec::active_subgroup_key. */
    NLR_INLINE_FUNCTION
    short int particle_type(int i) const { return P[i].Type; }
};

/* ============================================================================
 * NlrCommonScalars — cosmology + gravity scalars almost every Spec needs.
 *
 * Specs include this by composition in their CallScalars struct:
 *
 *     struct MyLoopCallScalars {
 *         NlrCommonScalars common;
 *         double           my_loop_specific_scalar;
 *     };
 *
 *     static MyLoopCallScalars populate_call_scalars(...) {
 *         MyLoopCallScalars s;
 *         s.common = nlr_common_scalars_from_all();
 *         s.my_loop_specific_scalar = ...;
 *         return s;
 *     }
 *
 * Trivially copyable — rides the device lambda capture and any cross-rank
 * transport without special handling. Not opt-out: missing-when-needed is
 * silent floating-point corruption, so the cost of always populating these
 * (a few doubles per call) is the safer default.
 *
 * Slightly overcomplete by design: includes fields not strictly needed by
 * every loop, so a new Spec author copying this template gets the obvious
 * cosmology factors without remembering to re-derive them.
 *
 * Unit conversion factors (All.UnitMass_in_g, UnitLength_in_cm, etc.) are
 * NOT in this struct. They are invariant for the run, so a parallel
 * NlrUnitScalars helper can be added when the first loop needs them in a
 * device-side gas-physics helper. Until then, host-side code reads
 * All.Unit* directly.
 * ========================================================================== */
struct NlrCommonScalars {
    double cf_atime;
    double cf_a2inv;
    double cf_a3inv;
    double cf_hubble_a;
    double newton_G;                /* All.G — Newton's gravitational constant in code units */
    double hubble;                  /* All.HubbleParam */
    int    comoving_integration_on;
};

NlrCommonScalars nlr_common_scalars_from_all(void);

/* Canonical host-side accessor for the global `All` struct.
 *
 * Under the per-TU AllDeviceMirror scheme the device-pass-only macro
 * makes bare `All.*` in host code of a GPU TU safe (reads the host
 * extern), but Spec::populate_call_scalars() and similar host hooks
 * are still encouraged to route through this accessor for
 * explicit-intent and as documentation of the host-snapshot semantics.
 * (The "must use this — NEVER bare All" requirement from the old All_dev
 * trap era is retired; the recommendation now is stylistic.) */
struct global_data_all_processes; /* forward decl — full struct in allvars.h */
const struct global_data_all_processes * nlr_host_all_ptr(void);

/* Forward declaration — full struct neighbor_loop_args is defined later in
 * this header. The DeviceContext trait helpers below need it as a parameter
 * type only (no member access), so the forward decl is sufficient. */
struct neighbor_loop_args;

/* ============================================================================
 * DeviceContext extension trait
 *
 * Detects whether a Spec extends DeviceContext beyond NeighborLoopDeviceContextBase.
 * When true, the runner invokes Spec::populate_device_context(args, ctx) after
 * the base members (P, CellP, num_total) are initialised, letting the Spec
 * stash UVM-resident pointers (e.g., per-active host-staged input buffers)
 * into the extended ctx for device-side load_active / load_neighbor / pair_kernel.
 * After the runner's evaluate phase completes, the runner invokes
 * Spec::cleanup_device_context(args, ctx) on every path so the Spec can free
 * any UVM allocations made during populate. cleanup is also detected
 * conditionally — if the Spec doesn't define it (e.g., a derived ctx that only
 * caches an externally-owned pointer), the runner emits no call.
 *
 * When DeviceContext == base (sink_env1 and any Spec that uses base ctx
 * unmodified), the runner skips both populate and cleanup — no behavior change
 * vs. pre-4.A.0.
 *
 * Spec contract: every Spec MUST declare `using DeviceContext = ...;` (either
 * the base or its own derived type). Specs whose DeviceContext derives MUST
 * also provide `static void populate_device_context(const neighbor_loop_args&,
 * DeviceContext&);` and SHOULD provide
 * `static void cleanup_device_context(const neighbor_loop_args&, DeviceContext&);`
 * if populate_device_context allocated owning resources. populate without
 * cleanup is allowed when populate only caches pointers to memory whose
 * lifetime is externally guaranteed (e.g., args.aux-rooted host buffers).
 *
 * Compile-time DeviceContext invariants:
 *   - Spec::DeviceContext MUST publicly derive from NeighborLoopDeviceContextBase
 *     (or BE the base) so the helper templates can pass it as `const Base&`
 *     when convenient.
 *   - Spec::DeviceContext MUST be trivially copyable: the runner captures it
 *     by value into Kokkos device lambdas. No std::vector, no owning smart
 *     pointers, no objects with non-trivial copy / dtor.
 * Both invariants are checked by static_assert at the runner call sites.
 * ========================================================================== */
template <typename Spec>
struct nlr_spec_has_extended_device_context {
    static constexpr bool value =
        !std::is_same<typename Spec::DeviceContext,
                      NeighborLoopDeviceContextBase>::value;
};

template <typename Spec>
constexpr bool nlr_spec_has_extended_device_context_v =
    nlr_spec_has_extended_device_context<Spec>::value;

/* SFINAE detection of optional Spec::cleanup_device_context. Returns false
 * for Specs that don't define it; the runner uses if constexpr to skip the
 * call when absent. */
template <typename Spec, typename = void>
struct nlr_spec_has_cleanup_device_context : std::false_type {};

template <typename Spec>
struct nlr_spec_has_cleanup_device_context<
    Spec,
    std::void_t<decltype(Spec::cleanup_device_context(
        std::declval<const neighbor_loop_args&>(),
        std::declval<typename Spec::DeviceContext&>()))>>
    : std::true_type {};

template <typename Spec>
constexpr bool nlr_spec_has_cleanup_device_context_v =
    nlr_spec_has_cleanup_device_context<Spec>::value;

/* Detection + resolution of the per-Spec eval tier Spec::modeb_eval_omp
 * (ModeBEvalOMP). Omitting it is a compile error. */
template <typename Spec, typename = void>
struct nlr_spec_has_modeb_eval_omp : std::false_type {};

template <typename Spec>
struct nlr_spec_has_modeb_eval_omp<
    Spec, std::void_t<decltype(Spec::modeb_eval_omp)>> : std::true_type {};

template <typename Spec, typename = void>
struct nlr_spec_modeb_envelope_iter_cache : std::false_type {};

template <typename Spec>
struct nlr_spec_modeb_envelope_iter_cache<
    Spec, std::enable_if_t<Spec::modeb_envelope_iter_cache>> : std::true_type {};

template <typename Spec>
inline constexpr bool nlr_spec_modeb_envelope_iter_cache_v =
    nlr_spec_modeb_envelope_iter_cache<Spec>::value;

template <typename Spec>
constexpr ModeBEvalOMP nlr_spec_modeb_eval_omp() {
    static_assert(nlr_spec_has_modeb_eval_omp<Spec>::value,
                  "every Spec declares its eval tier; a loop is never serialised by omission");
    return Spec::modeb_eval_omp;
}

/* Opt-in Mode-B Round-0 self-evaluation overlap: always permitted for
 * BitwiseReadonly Specs, and also for EpsilonAtomic Specs (e.g. HydroForceSpec)
 * whose j-writes are write-only atomics and declare modeb_allow_self_overlap = true. */
template <typename Spec, typename = void>
struct nlr_spec_modeb_allow_self_overlap_opt : std::false_type {};

template <typename Spec>
struct nlr_spec_modeb_allow_self_overlap_opt<
    Spec, std::enable_if_t<Spec::modeb_allow_self_overlap>> : std::true_type {};

template <typename Spec>
inline constexpr bool nlr_spec_modeb_allow_self_overlap_v =
    (nlr_spec_modeb_eval_omp<Spec>() == ModeBEvalOMP::BitwiseReadonly) ||
    nlr_spec_modeb_allow_self_overlap_opt<Spec>::value;

/* Opt-in Mode-A read-only HBM gas mirror: when true and particle storage is
 * confirmed host-resident on a GPU build (CUDA system memory or confirmed HOST
 * managed placement), run_mode_a may stage the live gas slices of P[] and CellP[]
 * into device HBM for the duration of the pair kernel while keeping ctx.P_write
 * bound to canonical P[] for any side-channel particle writes (e.g. wakeup). */
enum class ModeAHbmMirrorPatch : int {
    Full           = 0,  /* refresh both P[] and CellP[] slices into HBM */
    MhdCgIter      = 1,  /* reuse P[] and CellP[] in HBM; patch only MHD-CG between-iter fields */
    KeepPCopyCellP = 2,  /* reuse P[] in HBM (unchanged since grad_iter=0); stream CellP[] only */
};

template <typename Spec, typename = void>
struct nlr_spec_mode_a_hbm_ro_mirror : std::false_type {};

template <typename Spec>
struct nlr_spec_mode_a_hbm_ro_mirror<
    Spec, std::enable_if_t<Spec::mode_a_hbm_ro_mirror>> : std::true_type {};

template <typename Spec>
inline constexpr bool nlr_spec_mode_a_hbm_ro_mirror_v =
    nlr_spec_mode_a_hbm_ro_mirror<Spec>::value;

template <typename Spec, typename = void>
struct nlr_spec_mode_a_hbm_mirror_patch {
    static constexpr ModeAHbmMirrorPatch value = ModeAHbmMirrorPatch::Full;
};

template <typename Spec>
struct nlr_spec_mode_a_hbm_mirror_patch<Spec, std::void_t<decltype(Spec::mode_a_hbm_mirror_patch)>> {
    static constexpr ModeAHbmMirrorPatch value = Spec::mode_a_hbm_mirror_patch;
};

template <typename Spec>
inline constexpr ModeAHbmMirrorPatch nlr_spec_mode_a_hbm_mirror_patch_v =
    nlr_spec_mode_a_hbm_mirror_patch<Spec>::value;

/* ============================================================================
 * ModeAPairAssignment — how a Mode-A pair kernel divides one CSR row.
 *
 *   RowSerial      — one work item per active particle; that single work item
 *                    walks the whole row. The original assignment.
 *   TeamRowReduce  — one team per active particle; the team's lanes stride the
 *                    row in parallel and combine their partial accumulators
 *                    through Spec::merge_accum.
 *
 * The default is derived from ModeBEvalOMP, because both ask the same question
 * of the pair kernel: can two workers evaluate different neighbors of the same
 * active particle concurrently? SerialOnly -> RowSerial; BitwiseReadonly and
 * EpsilonAtomic -> TeamRowReduce.
 *
 * The mapping is conservative in the right direction. modeb_eval_omp audits
 * ACROSS-row threading while this is WITHIN-row lane parallelism, and a CSR row
 * contains each neighbor exactly once, so two lanes of one team can never
 * contend on the same j -- whereas cross-row contention already occurs today.
 * SerialOnly -> RowSerial is therefore stricter than parity.
 *
 * A Spec may override with `static constexpr ModeAPairAssignment
 * mode_a_pair_assignment`; an override MUST carry a comment naming the
 * structural reason, matching the convention modeb_eval_omp declarations follow.
 *
 * The reduction invokes Spec::merge_accum WHOLESALE on the accumulator. It must
 * never be decomposed field-wise: SinkFeedSpec merges a coupled
 * min-with-payload (it takes the peer's position only when the peer's potential
 * is lower), and a field-wise reducer would silently decouple value from
 * payload.
 * ========================================================================== */

enum class ModeAPairAssignment : int {
    RowSerial     = 0,
    TeamRowReduce = 1,
};

template <typename Spec, typename = void>
struct nlr_spec_has_mode_a_pair_assignment : std::false_type {};

template <typename Spec>
struct nlr_spec_has_mode_a_pair_assignment<
    Spec, std::void_t<decltype(Spec::mode_a_pair_assignment)>> : std::true_type {};

template <typename Spec>
constexpr ModeAPairAssignment nlr_mode_a_pair_policy() {
    if constexpr (nlr_spec_has_mode_a_pair_assignment<Spec>::value) {
        return Spec::mode_a_pair_assignment;
    } else if constexpr (nlr_spec_modeb_eval_omp<Spec>() == ModeBEvalOMP::SerialOnly) {
        return ModeAPairAssignment::RowSerial;
    } else {
        return ModeAPairAssignment::TeamRowReduce;
    }
}

/* Team widths for TeamRowReduce, in lanes per row.
 *
 * The two targets are properties of the neighbor-count physics, not of any
 * device: a measured row-length census over FIRE, FIF and evrard put the
 * symmetric corridor at a median of 102-144 neighbors per row with under 1% of
 * rows below 64, and put 92.8% (FIRE) / 99.5% (FIF) of one-way density pair work
 * in rows of at least 32.
 *
 * The fat-accumulator cap is a different kind of number and is deliberately not
 * dressed up as anything else: it is a SPILL HEURISTIC, and a blunt one. A lane
 * holds a private copy of AccumData for the duration of its strided walk, so a
 * kilobyte-scale accumulator puts hundreds of registers per lane under pressure
 * and spills to local memory.
 *
 * Be precise about what narrowing the team does and does not buy, because the
 * obvious reading is wrong in two ways. Per-lane register footprint is
 * sizeof(AccumData) whatever the width, so a narrower team does not reduce it.
 * The team reduction's shared memory is four slots of sizeof(AccumData) -- it
 * scales with the accumulator but NOT with the team size, so a narrower team
 * does not reduce that either. What the cap actually bounds is the number of
 * simultaneously-live private copies per team, and with it the whole-struct
 * shuffle traffic the reduction performs. team_size_max cannot substitute for
 * any of this: it is a launch-legality bound that does not move with
 * sizeof(AccumData) at all.
 *
 * 16 lanes still cuts a 102-neighbor row from 102 sequential steps to 7.
 *
 * All four are internal compile-time constants. None is a physics knob, a
 * parameterfile parameter, or an environment variable; changing one means
 * editing this line and re-measuring. */
#define NLR_TEAM_WIDTH_ONEWAY        32
#define NLR_TEAM_WIDTH_SYMMETRIC     64
#define NLR_TEAM_WIDTH_FAT_ACCUM     16
#define NLR_TEAM_FAT_ACCUM_BYTES    512

/* Below three dimensions a row is a handful of neighbours, not a hundred: the
 * neighbour count a kernel radius encloses falls with the dimensionality, so
 * the widths above -- fitted to three-dimensional censuses -- would be wider
 * than the rows they divide. One narrow width covers both cases, with no
 * one-way/symmetric split, because at these lengths the distinction between 32
 * and 64 lanes is meaningless. Reduced geometries are test-problem shapes
 * rather than the large-N production target, so there is nothing to win here
 * and no reason to run a team wider than the work. */
#define NLR_TEAM_WIDTH_LOWDIM         2

/* Optional Spec::needs_live_neighbours (bool). A kernel that reads a
 * neighbour's state -- its mass, density, composition -- while it and other
 * sources are changing that state needs the owner's live particle: evaluated
 * on an imported ghost copy, the reads lag whatever the owner and the other
 * ranks have deposited since the copy was taken, and the deltas shipped home
 * are then applied to a particle in a different state from the one they were
 * computed for. Such a loop is never routed to Mode A; it is answered by the
 * host walker or by Mode D, both of which evaluate where the neighbour lives.
 * Absent means false. */
template <typename Spec, typename = void>
struct nlr_spec_needs_live_neighbours : std::false_type {};
template <typename Spec>
struct nlr_spec_needs_live_neighbours<Spec, std::void_t<decltype(Spec::needs_live_neighbours)>>
    : std::integral_constant<bool, Spec::needs_live_neighbours> {};
template <typename Spec>
constexpr bool nlr_spec_needs_live_neighbours_v = nlr_spec_needs_live_neighbours<Spec>::value;

/* Optional Spec::writes_neighbour_motion: the pair kernel changes a
 * NEIGHBOUR's velocity (or another input of particle_motion_speed_bound).
 * Every index that bounds particle motion -- the tree's nodes, the owned tile
 * indexes -- must then be raised for the neighbours the loop wrote, on every
 * path.  The runner marks each neighbour handed to the pair kernel (and each
 * owner a reverse-writeback delta lands on) and raises the marked set once the
 * loop is done.  Absent means false. */
template <typename Spec, typename = void>
struct nlr_spec_writes_neighbour_motion : std::false_type {};
template <typename Spec>
struct nlr_spec_writes_neighbour_motion<Spec, std::void_t<decltype(Spec::writes_neighbour_motion)>>
    : std::integral_constant<bool, Spec::writes_neighbour_motion> {};
template <typename Spec>
constexpr bool nlr_spec_writes_neighbour_motion_v = nlr_spec_writes_neighbour_motion<Spec>::value;

/* Whether the existing motion-target list must also refresh shadow masses. */
template <typename Spec, typename = void>
struct nlr_spec_writes_neighbour_mass : std::false_type {};
template <typename Spec>
struct nlr_spec_writes_neighbour_mass<Spec, std::void_t<decltype(Spec::writes_neighbour_mass)>>
    : std::integral_constant<bool, Spec::writes_neighbour_mass> {};

/* Optional Spec::marks_motion_targets_inline: when true alongside
 * writes_neighbour_motion, pair_kernel calls gx_motion_target_mark itself only
 * on neighbours whose velocity actually changed, so the runner skips blind
 * pre-kernel marking of every candidate. */
template <typename Spec, typename = void>
struct nlr_spec_marks_motion_targets_inline : std::false_type {};
template <typename Spec>
struct nlr_spec_marks_motion_targets_inline<Spec, std::void_t<decltype(Spec::marks_motion_targets_inline)>>
    : std::integral_constant<bool, Spec::marks_motion_targets_inline> {};
template <typename Spec>
constexpr bool nlr_spec_marks_motion_targets_inline_v = nlr_spec_marks_motion_targets_inline<Spec>::value;

/* Optional Spec::modeb_omp_work_per_active: work-weight multiplier per active
 * for Mode-B OpenMP admission on heavy all-types loops (e.g. sink walks). */
template <typename Spec, typename = void>
struct nlr_spec_modeb_omp_work_per_active_trait : std::integral_constant<int, 1> {};
template <typename Spec>
struct nlr_spec_modeb_omp_work_per_active_trait<Spec, std::void_t<decltype(Spec::modeb_omp_work_per_active)>>
    : std::integral_constant<int, (Spec::modeb_omp_work_per_active > 1 ? Spec::modeb_omp_work_per_active : 1)> {};
template <typename Spec>
constexpr int nlr_spec_modeb_omp_work_per_active_v = nlr_spec_modeb_omp_work_per_active_trait<Spec>::value;

/* Optional Mode-D device-mirror lifecycle hooks on Spec (e.g. DensitySpec's
 * compact HBM gas neighbor cache): prepare once when Mode D enters, scatter-
 * patch after every nlr_record_and_drift batch, and clear on Mode D -> Mode B
 * mid-call handover. */
template <typename Spec, typename = void>
struct nlr_spec_has_mode_d_prepare : std::false_type {};
template <typename Spec>
struct nlr_spec_has_mode_d_prepare<Spec, std::void_t<decltype(Spec::mode_d_prepare(
    std::declval<typename Spec::DeviceContext&>(), std::declval<int>()))>> : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_mode_d_prepare_v = nlr_spec_has_mode_d_prepare<Spec>::value;

template <typename Spec, typename = void>
struct nlr_spec_has_mode_d_on_drifted : std::false_type {};
template <typename Spec>
struct nlr_spec_has_mode_d_on_drifted<Spec, std::void_t<decltype(Spec::mode_d_on_drifted(
    std::declval<const typename Spec::DeviceContext&>(), std::declval<const int*>(), std::declval<int>()))>> : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_mode_d_on_drifted_v = nlr_spec_has_mode_d_on_drifted<Spec>::value;

template <typename Spec, typename = void>
struct nlr_spec_has_mode_d_release : std::false_type {};
template <typename Spec>
struct nlr_spec_has_mode_d_release<Spec, std::void_t<decltype(Spec::mode_d_release(
    std::declval<typename Spec::DeviceContext&>()))>> : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_mode_d_release_v = nlr_spec_has_mode_d_release<Spec>::value;

/* Whether the pair kernel never takes a neighbour's mass to zero or below.  A fused
 * device walk tests a candidate's type, position and mass; type and position come
 * from the leaf mirror, which is exact for every loop because no pair kernel writes
 * a neighbour's position or type (a "neighbour motion" write is a velocity kick).
 * Mass is the one test a pair kernel can change, so when this holds the walk keeps
 * each reached particle's answer for the rest of the call (gx_candidate_has_mass)
 * instead of re-reading the particle record on every visit.
 *
 * A BitwiseReadonly loop writes no neighbour at all, so it holds by definition.
 * A loop that does write its neighbours declares it with
 * Spec::keeps_neighbour_mass_positive, after checking each of its neighbour
 * writes: one that only ADDS mass keeps it, since that cannot change whether the
 * mass is positive, and so does one that changes only velocities.  Otherwise the
 * walk reads Mass from the particle record at every visit. */
template <typename Spec, typename = void>
struct nlr_spec_keeps_neighbour_mass_positive : std::false_type {};
template <typename Spec>
struct nlr_spec_keeps_neighbour_mass_positive<Spec, std::void_t<decltype(Spec::keeps_neighbour_mass_positive)>>
    : std::integral_constant<bool, Spec::keeps_neighbour_mass_positive> {};
template <typename Spec>
constexpr bool nlr_spec_keeps_neighbour_mass_positive_v =
    nlr_spec_keeps_neighbour_mass_positive<Spec>::value ||
    (nlr_spec_modeb_eval_omp<Spec>() == ModeBEvalOMP::BitwiseReadonly);

/* SFINAE detection of optional Spec::bind_active_to_eval_context.
 *
 * A Spec whose ActiveData carries rank-local context fields (rank-local
 * pointers like P_base / CellP_base, rank-local index bounds, gas-delta
 * write targets — anything that depends on which eval pass / which rank is
 * doing the walk) MUST define this hook. The
 * runner invokes it for every active right before pair_kernel inside
 * evaluate_pairs_post_drift, so the active's rank-local + eval-pass-local
 * snapshots are refreshed to the eval ctx in use.
 *
 * Signature: static void Spec::bind_active_to_eval_context(
 *                                  const DeviceContext& eval_ctx,
 *                                  ActiveData& active);
 *
 * Why per-eval-pass (not just per-flatten on the receiver):
 *   - PEER-eval correctness on a remote rank: ActiveData arrived via MPI
 *     envelope carrying the SENDER's rank-local snapshots; receiver must
 *     overwrite with its own values.
 *   - Any eval pass that runs against a ctx other than the one load_active
 *     snapshotted: the snapshot carries the OLD context's rank-local fields,
 *     so without per-eval-pass binding the pair kernel reads stale values.
 *
 * Specs whose ActiveData is purely physical (pos/vel/mass and similar
 * per-particle values only) do
 * NOT need this hook; the trait returns false and the runner skips the call.
 *
 * Incident: MechFBActiveState (galaxy_sf/mechfb_loop.h:54) embeds P_base,
 * CellP_base, LocalGasMechFBInfoTemp, d_gas_iter, num_local_gas,
 * num_local_particles — all rank-local or eval-pass-local.
 * Ship-then-deref on the peer caused np=2 wind_singlestar SIGSEGV in
 * mechanical_fb_pair_kernel during PEER eval. */
template <typename Spec, typename = void>
struct nlr_spec_has_bind_active_to_eval_context : std::false_type {};

template <typename Spec>
struct nlr_spec_has_bind_active_to_eval_context<
    Spec,
    std::void_t<decltype(Spec::bind_active_to_eval_context(
        std::declval<const typename Spec::DeviceContext&>(),
        std::declval<typename Spec::ActiveData&>()))>>
    : std::true_type {};

template <typename Spec>
constexpr bool nlr_spec_has_bind_active_to_eval_context_v =
    nlr_spec_has_bind_active_to_eval_context<Spec>::value;


/* nlr_spec_symmetric_j_radius_scale — optional Spec hook.
 *
 * A Spec whose SYMMETRIC search must reach scaled-j neighbors (effective
 * pair support max(h_i, scale*h_j)) declares:
 *
 *   static double symmetric_neighbor_radius_scale();
 *
 * Absent ⇒ 1.0 (plain symmetric search — every pre-existing Spec). The runner
 * threads the returned value into the Mode A NGL build (j_kernel_radius_scale)
 * AND the Mode B local walk (j_radius_scale), so Mode A and Mode B
 * agree on neighbor inclusion. Used by the TURB_DIFF_DYNAMIC wide-filter
 * Specs, which return All.TurbDynamicDiffFac. */
template <typename Spec, typename = void>
struct nlr_spec_has_symmetric_radius_scale : std::false_type {};

template <typename Spec>
struct nlr_spec_has_symmetric_radius_scale<
    Spec,
    std::void_t<decltype(Spec::symmetric_neighbor_radius_scale())>>
    : std::true_type {};

template <typename Spec>
double nlr_spec_symmetric_j_radius_scale() {
    if constexpr (nlr_spec_has_symmetric_radius_scale<Spec>::value) {
        return Spec::symmetric_neighbor_radius_scale();
    } else {
        return 1.0;
    }
}

/* Optional Spec::accepts_wider_neighbor_list: the loop may consume a
 * caller-built list (struct nlr_external_csr) searched wider than it needs --
 * a larger neighbour-radius scale, larger per-row radii -- because its pair
 * kernel rejects every pair outside its own support.  Set it only after reading
 * that test in the kernel.  Absent means false: the list must match exactly. */
template <typename Spec, typename = void>
struct nlr_spec_accepts_wider_neighbor_list : std::false_type {};
template <typename Spec>
struct nlr_spec_accepts_wider_neighbor_list<Spec, std::void_t<decltype(Spec::accepts_wider_neighbor_list)>>
    : std::integral_constant<bool, Spec::accepts_wider_neighbor_list> {};
template <typename Spec>
constexpr bool nlr_spec_accepts_wider_neighbor_list_v = nlr_spec_accepts_wider_neighbor_list<Spec>::value;

/* Optional Spec::writeback_writes_only_own_particle: apply_active_writeback(args, slot, i, accum) (or its iterative
 * form) writes nothing but particle i's own fields, its own row of any caller-owned per-particle array, and its own
 * accumulator, and reads no other particle's state that another active's writeback writes.  The large-N host
 * writeback can then run on several threads, and in any order, since no two actives touch the same memory.  Set it
 * only after reading every write in the writeback body.  Absent means false: the writeback runs serially in active
 * order. */
template <typename Spec, typename = void>
struct nlr_spec_writeback_writes_only_own_particle : std::false_type {};
template <typename Spec>
struct nlr_spec_writeback_writes_only_own_particle<Spec, std::void_t<decltype(Spec::writeback_writes_only_own_particle)>>
    : std::integral_constant<bool, Spec::writeback_writes_only_own_particle> {};
template <typename Spec>
constexpr bool nlr_spec_writeback_writes_only_own_particle_v = nlr_spec_writeback_writes_only_own_particle<Spec>::value;

/* Optional Spec device-direct writeback hook for Mode A:
 *
 *   static bool device_writeback_enabled(const neighbor_loop_args& args, int num_active);
 *   static void apply_active_writeback_device(const neighbor_loop_args& args,
 *                                             const int *d_active_chunk,
 *                                             int chunk_offset,
 *                                             int chunk_count,
 *                                             const AccumData *d_accums,
 *                                             struct particle_data *P_canon,
 *                                             struct gas_cell_data *CellP_canon);
 *
 * When a Spec supplies both hooks and device_writeback_enabled(args, N) returns
 * true on a GPU backend, run_mode_a keeps d_accums in Device HBM (no host/pinned
 * accum mirror and no D2H streaming), invokes apply_active_writeback_device() on
 * each chunk with canonical P_canon/CellP_canon (never a read-only HBM mirror),
 * and fences before d_accums is reused or freed. Requires
 * writeback_writes_only_own_particle = true. */
template <typename Spec, typename = void>
struct nlr_spec_has_device_writeback : std::false_type {};
template <typename Spec>
struct nlr_spec_has_device_writeback<
    Spec,
    std::void_t<
        decltype(Spec::device_writeback_enabled(
            std::declval<const neighbor_loop_args&>(), 0)),
        decltype(Spec::apply_active_writeback_device(
            std::declval<const neighbor_loop_args&>(),
            std::declval<const int *>(), 0, 0,
            std::declval<const typename Spec::AccumData *>(),
            std::declval<struct particle_data *>(),
            std::declval<struct gas_cell_data *>()))>>
    : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_device_writeback_v = nlr_spec_has_device_writeback<Spec>::value;

/* Optional Spec device-direct iterative writeback hook for Mode D:
 *
 *   static bool device_iterative_writeback_enabled(const neighbor_loop_args& args, int num_active);
 *   static int  apply_active_writeback_iterative_device(
 *                   const neighbor_loop_args& args,
 *                   const DeviceContext& ctx,
 *                   const int *d_index,
 *                   const AccumData *d_accum,
 *                   const double *d_radius,
 *                   const IterScratch *d_scratch,
 *                   const int *d_still_iterating,
 *                   int n_all);
 *
 * When supplied and enabled in nlr_mode_d_iteration_end() with in-place device-readable
 * particle storage, finalized slots (d_still_iterating == nullptr || d_still_iterating[s] == 0)
 * are written directly into canonical HBM particle/cell storage on device with zero D2H of
 * accum/radius/scratch. Return codes:
 *   > 0 : converged slots finalized on device (caller marks them written back and skips their D2H);
 *     0 : declined before modifying particle state (caller falls back to standard D2H + host writeback);
 *   < 0 : fatal finalize failure after device launch (controlled stop already requested). */
template <typename Spec, typename = void>
struct nlr_spec_has_device_iterative_writeback : std::false_type {};
template <typename Spec>
struct nlr_spec_has_device_iterative_writeback<
    Spec,
    std::void_t<
        decltype(Spec::device_iterative_writeback_enabled(
            std::declval<const neighbor_loop_args&>(), 0)),
        decltype(Spec::apply_active_writeback_iterative_device(
            std::declval<const neighbor_loop_args&>(),
            std::declval<const typename Spec::DeviceContext&>(),
            std::declval<const int *>(),
            std::declval<const typename Spec::AccumData *>(),
            std::declval<const double *>(),
            std::declval<const typename Spec::IterScratch *>(),
            std::declval<const int *>(),
            0))>>
    : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_device_iterative_writeback_v =
    nlr_spec_has_device_iterative_writeback<Spec>::value;

/* Optional device-callable search_radius hook for Mode D:
 *   KOKKOS_INLINE_FUNCTION static double search_radius_device(
 *       const DeviceContext& ctx, int active_slot, int i, const CallScalars& cs);
 * When present on a device-iterating Spec with in-place device-readable particle storage,
 * NlrIterDriver skips the host search_radius pass and nlr_mode_d_iteration_begin seeds
 * L.iter_slot_radius directly on the GPU. */
template <typename Spec, typename = void>
struct nlr_spec_has_search_radius_device : std::false_type {};
template <typename Spec>
struct nlr_spec_has_search_radius_device<
    Spec,
    std::void_t<decltype(Spec::search_radius_device(
        std::declval<const typename Spec::DeviceContext&>(),
        0, 0,
        std::declval<const typename Spec::CallScalars&>()))>>
    : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_search_radius_device_v =
    nlr_spec_has_search_radius_device<Spec>::value;

/* Optional host writeback preparation hook invoked once on the host thread before any
 * parallel apply_active_writeback[_iterative] loop, allowing Specs that normally finalize
 * directly on device to lazily allocate host Aux buffers only when host writeback runs.
 * Returns bool (true if host writeback buffers are ready, false on OOM with controlled stop). */
template <typename Spec, typename = void>
struct nlr_spec_has_prepare_host_writeback : std::false_type {};
template <typename Spec>
struct nlr_spec_has_prepare_host_writeback<
    Spec,
    std::void_t<decltype(static_cast<bool>(Spec::prepare_host_writeback(
        std::declval<const neighbor_loop_args&>(), 0)))>>
    : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_prepare_host_writeback_v =
    nlr_spec_has_prepare_host_writeback<Spec>::value;

/* Optional Spec::after_iter_host_parallel_safe: Spec::after_iter writes nothing
 * outside this active's own per-active scratch / radius / slot / particle i fields
 * and performs no cross-active reads/writes. When true, the host-side iterative
 * runner evaluates after_iter across OpenMP threads above the particle-loop
 * threshold and compacts active_set deterministically in slot order. */
template <typename Spec, typename = void>
struct nlr_spec_after_iter_host_parallel_safe : std::false_type {};
template <typename Spec>
struct nlr_spec_after_iter_host_parallel_safe<Spec, std::void_t<decltype(Spec::after_iter_host_parallel_safe)>>
    : std::integral_constant<bool, Spec::after_iter_host_parallel_safe> {};
template <typename Spec>
constexpr bool nlr_spec_after_iter_host_parallel_safe_v = nlr_spec_after_iter_host_parallel_safe<Spec>::value;

/* RAII cleanup guard for the runner's DeviceContext. Construct one right
 * after Spec::populate_device_context returns; destruction at function exit
 * (any path) conditionally invokes Spec::cleanup_device_context if the Spec
 * defined one. No-op for base-ctx Specs. */
template <typename Spec>
struct NlrDeviceContextCleanupGuard {
    const neighbor_loop_args& args;
    typename Spec::DeviceContext& ctx;
    NlrDeviceContextCleanupGuard(const neighbor_loop_args& a,
                                  typename Spec::DeviceContext& c)
        : args(a), ctx(c) {}
    NlrDeviceContextCleanupGuard(const NlrDeviceContextCleanupGuard&) = delete;
    NlrDeviceContextCleanupGuard& operator=(const NlrDeviceContextCleanupGuard&) = delete;
    ~NlrDeviceContextCleanupGuard() {
        if constexpr (nlr_spec_has_cleanup_device_context_v<Spec>) {
            Spec::cleanup_device_context(args, ctx);
        }
    }
};

/* ============================================================================
 * Partition-by-subgroup contract
 *
 * Two value-traits + one SFINAE method-detector that together implement the
 * "actives_partition_by_subgroup" contract.
 *
 * Value-trait `actives_partition_by_subgroup` (default false): when true, the
 * runner promises that each active belongs to exactly ONE subgroup (the
 * subgroup it was placed into at iter-0). The Spec MUST also provide
 * `active_subgroup_key(ctx, i, scalars)` returning the bm key (= the
 * subgroup's `j_type_bitmask`) so the runner can assert no drift. Used by
 * ags_density (Type-fixed → bm-fixed); the harness Specs default to false
 * (existing union-merge semantics unchanged).
 *
 * Method-detector `active_subgroup_key`: detected via SFINAE on the 3-arg
 * signature (const DeviceContext&, int, const CallScalars&) returning int.
 * Required when actives_partition_by_subgroup=true; ignored otherwise.
 *
 * Value-trait `mode_a_rebuild_csr_every_iter` (default false): correctness
 * fallback for Specs whose CSR-buffer-reuse semantics can't be validated
 * against legacy. When true, the runner unconditionally invalidates
 * the cached Mode A CSR at the start of every iter > 0 (bypassing the
 * buffer-exceedance trigger entirely). `Spec::mode_a_csr_buffer_factor`
 * remains required (>1.0 static_assert) but is not consulted on this path.
 * ========================================================================== */

template <typename Spec, typename = void>
struct nlr_spec_actives_partition_by_subgroup : std::false_type {};

template <typename Spec>
struct nlr_spec_actives_partition_by_subgroup<
    Spec, std::void_t<decltype(Spec::actives_partition_by_subgroup)>>
    : std::integral_constant<bool, Spec::actives_partition_by_subgroup> {};

template <typename Spec>
constexpr bool nlr_spec_actives_partition_by_subgroup_v =
    nlr_spec_actives_partition_by_subgroup<Spec>::value;

template <typename Spec, typename = void>
struct nlr_spec_has_active_subgroup_key : std::false_type {};

template <typename Spec>
struct nlr_spec_has_active_subgroup_key<
    Spec,
    std::void_t<decltype(Spec::active_subgroup_key(
        std::declval<const typename Spec::DeviceContext&>(),
        int{},
        std::declval<const typename Spec::CallScalars&>()))>>
    : std::true_type {};

template <typename Spec>
constexpr bool nlr_spec_has_active_subgroup_key_v =
    nlr_spec_has_active_subgroup_key<Spec>::value;

template <typename Spec, typename = void>
struct nlr_spec_mode_a_rebuild_csr_every_iter : std::false_type {};

template <typename Spec>
struct nlr_spec_mode_a_rebuild_csr_every_iter<
    Spec, std::void_t<decltype(Spec::mode_a_rebuild_csr_every_iter)>>
    : std::integral_constant<bool, Spec::mode_a_rebuild_csr_every_iter> {};

template <typename Spec>
constexpr bool nlr_spec_mode_a_rebuild_csr_every_iter_v =
    nlr_spec_mode_a_rebuild_csr_every_iter<Spec>::value;

/* Explicit opt-in traits for the cross-call Mode-B symmetric neighborhood cache
 * (NlrModeBSymStepCache, neighbor_loop_runner.cc). Audited symmetric Specs opt in
 * as producers and/or consumers; consumer-only Specs read cached lists in read-only
 * mode and invalidate the cache on scope exit via RAII. */
template <typename Spec, typename = void>
struct nlr_spec_modeb_sym_step_cache_producer : std::false_type {};

template <typename Spec>
struct nlr_spec_modeb_sym_step_cache_producer<
    Spec, std::void_t<decltype(Spec::mode_b_sym_step_cache_producer)>>
    : std::integral_constant<bool, Spec::mode_b_sym_step_cache_producer> {};

template <typename Spec>
constexpr bool nlr_spec_modeb_sym_step_cache_producer_v =
    nlr_spec_modeb_sym_step_cache_producer<Spec>::value;

template <typename Spec, typename = void>
struct nlr_spec_modeb_sym_step_cache_consumer : std::false_type {};

template <typename Spec>
struct nlr_spec_modeb_sym_step_cache_consumer<
    Spec, std::void_t<decltype(Spec::mode_b_sym_step_cache_consumer)>>
    : std::integral_constant<bool, Spec::mode_b_sym_step_cache_consumer> {};

template <typename Spec>
constexpr bool nlr_spec_modeb_sym_step_cache_consumer_v =
    nlr_spec_modeb_sym_step_cache_consumer<Spec>::value;

template <typename Spec, typename = void>
struct nlr_spec_modeb_sym_step_cache_topology_invariant : std::false_type {};

template <typename Spec>
struct nlr_spec_modeb_sym_step_cache_topology_invariant<
    Spec, std::void_t<decltype(Spec::mode_b_sym_step_cache_topology_invariant)>>
    : std::integral_constant<bool, Spec::mode_b_sym_step_cache_topology_invariant> {};

template <typename Spec>
constexpr bool nlr_spec_modeb_sym_step_cache_topology_invariant_v =
    nlr_spec_modeb_sym_step_cache_topology_invariant<Spec>::value;

template <typename Spec, typename = void>
struct nlr_spec_modeb_sym_step_cache_policy {
    static constexpr mode_b_radius_policy_t value = Spec::radius_policy;
};

template <typename Spec>
struct nlr_spec_modeb_sym_step_cache_policy<
    Spec, std::void_t<decltype(Spec::mode_b_sym_step_cache_policy)>> {
    static constexpr mode_b_radius_policy_t value = Spec::mode_b_sym_step_cache_policy;
};

template <typename Spec>
constexpr mode_b_radius_policy_t nlr_spec_modeb_sym_step_cache_policy_v =
    nlr_spec_modeb_sym_step_cache_policy<Spec>::value;

/* Optional per-iteration active-filter hook for iterative multi-mode Specs
 * (e.g. MechFBSpec, where a superset of stars shares one CSR/cache across
 * 3-6 modes, while sparse modes activate only a small fraction of stars).
 * Signature: static bool is_active_for_iter(const neighbor_loop_args_iterative&, int i, int iter_index); */
struct neighbor_loop_args_iterative;
template <typename Spec, typename = void>
struct nlr_spec_has_is_active_for_iter : std::false_type {};

template <typename Spec>
struct nlr_spec_has_is_active_for_iter<
    Spec,
    std::void_t<decltype(Spec::is_active_for_iter(
        std::declval<const neighbor_loop_args_iterative&>(),
        int{},
        int{}))>>
    : std::true_type {};

template <typename Spec>
constexpr bool nlr_spec_has_is_active_for_iter_v =
    nlr_spec_has_is_active_for_iter<Spec>::value;

/* ============================================================================
 * Iteration driver contract
 *
 * Spec opts in by declaring `using IterControl = Iterative;`. NotIterative
 * Specs (every existing sink loop today) declare nothing extra and the runner's
 * iteration machinery is compile-time elided.
 *
 * ALL EXISTING SPECS DECLARE `using IterControl = NotIterative;` AND ARE
 * UNCHANGED. The Iterative path is greenfield for iterative ports.
 * ========================================================================== */

struct NotIterative {};                /* default marker; existing Specs */
struct Iterative   {};                 /* opt-in marker for h-iteration loops */

/* Per-active iteration outcome returned by Spec::after_iter (host-side, post
 * AccumData reduction, before apply_active_writeback). */
enum class IterStatus : int {
    Converged    = 0,                  /* this active is done; runner removes from active_set */
    NeedsMore    = 1,                  /* re-iterate; do NOT change radius */
    AdjustRadius = 2,                  /* re-iterate WITH the new radius below */
};

struct IterResult {
    IterStatus status;
    double     new_h_search;           /* honored only when status == AdjustRadius */
};

/* Empty marker for Specs that don't carry per-active state across iterations.
 * Iterative Specs MUST declare `using IterScratch = ...;` explicitly — there
 * is no magic default — but the empty form is `using IterScratch = NoIterScratch;`. */
struct NoIterScratch {};

/* SupportsSubgroups (EXPLICIT trait):
 *
 * Multi-subgroup-using Specs (ags_density partitions actives by j_type_bitmask
 * and runs one kernel per bm group within each iter; preserves legacy nesting
 * `for iter` outer / `for bm` inner) declare `using SupportsSubgroups = std::true_type;`
 * in the Spec body. Single-subgroup Specs (density, harness) declare nothing —
 * default is `std::false_type`. The CALLER passes a 1-element `subgroups[]`
 * list whose `j_type_bitmask` matches the loop's natural neighbor type mask.
 * (If a future helper synthesizes the 1-element list from base
 * `neighbor_loop_args` for callers who don't want to hand-fill it, that's a
 * separate API.)
 *
 * Runner runtime check (in the iterative driver):
 * if `args.num_subgroups > 1 && !Spec::SupportsSubgroups::value`, hard-abort
 * with a loud message naming the loop. This prevents silent contract drift
 * (a Spec accidentally entering with multi-subgroup args without intending
 * to support the legacy bm-loop semantics). */

/* NlrSubgroup — one entry per j_type_bitmask group within an iterative call.
 *
 * Caller-filled (mirrors legacy gravity/ags_rkern.cc:115-145 partition + line
 * 128 Allreduce-BOR on global_bm_presence). For single-subgroup loops
 * (density, synthetic harness), caller passes a 1-element list with the
 * loop's natural neighbor_type_mask.
 *
 * Collective-symmetry invariant: subgroups[] length and
 * ordering — meaning each subgroups[i].j_type_bitmask value at each index i —
 * MUST be identical across all ranks. A rank may have num_active_local = 0
 * for some entries (its empty bm keys), but the entry MUST be present so the
 * per-iter `for sg in subgroups[]` loop fires the same number of
 * ghost_writeback_* collectives on every rank. Caller-side empty short-
 * circuit: if the global active total across the union is 0, caller MUST
 * skip run_neighbor_loop_iterative entirely; entering with num_subgroups = 0
 * is a caller bug (runner asserts num_subgroups >= 1 at entry). */
struct nlr_external_csr;
struct NlrSubgroup {
    unsigned int j_type_bitmask;       /* per-subgroup neighbor type mask */
    int         *active_indices;       /* host-staged; sub_actives for this bm */
    int          num_active_local;     /* may be 0 on this rank */
    /* Caller-built neighbour list for this subgroup (see struct nlr_external_csr),
     * or nullptr for the runner to build its own. All or none: either every
     * subgroup carries one -- a zero-row list on a rank with no actives in it --
     * or none does, on every rank. Accepted only by a single-pass loop
     * (Spec::max_iters == 1): an iterating loop changes its radii between
     * passes, which a list built once cannot follow. With lists the call runs
     * Mode A on the caller's ghost pool: the caller must also pass
     * dispatch_override = A, and the runner neither imports nor cleans up. */
    const nlr_external_csr *external_csr;
    /* args.active_list is the ordered concatenation of the subgroups'
     * active_indices: entry k of subgroup sg is entry (sum of the earlier
     * subgroups' num_active_local) + k of the call's list. That is the slot a
     * Spec's call-level staging (populate_device_context, after_iter_global)
     * is laid out by and the one load_active receives. The driver checks the
     * identity at construction and stops the run if a caller breaks it. */
    /* Runner-derived per call (filled by NlrIterDriver, NOT by the caller):
     *   per-sub_active radii UVM, active_set UVM, per-subgroup CSR cache
     *   on Mode A. Out-of-band from this struct. */
};

/* ============================================================================
 * Empty marker types — required to be DISTINCT named types (not just any
 * empty struct) so static_asserts can verify exact intent.
 * ========================================================================== */

struct NoScatter {};
struct NoAccum   {};

/* ============================================================================
 * DispatchPath — runtime choice
 * ========================================================================== */

enum class DispatchPath : int {
    ModeA_GPU_NGL    = 0,
    ModeB_HostWalker = 1,
    /* Walk and evaluate in one device pass, moving the seeker to the particles
     * instead of importing the particles to the seeker.  Available only to loops
     * whose pair kernel reduces into the seeker's own accumulator and whose
     * search uses the query's reach alone; both are declared Spec traits and are
     * asserted where the kernel is launched, so no loop is named. */
    ModeD_DeviceFused = 2,
};

/* ============================================================================
 * NeighborLoopSpec — copy-pasteable skeleton for a new physics loop
 *
 * Copy this block verbatim into your loop's <loop_name>_loop.h, replace the
 * physics, and you're done. The runner contract is what's below; everything
 * else is engine. See sinks/sink_env1_loop.h for a worked example.
 *
 * Per-spec layout convention (mirrors sink_env1_loop.h):
 *   PHYSICS BLOCK   — edit when changing the loop's physics
 *   ENGINE APPARATUS — touch only when changing the runner contract itself
 *
 *   struct MyLoopSpec {
 *     // ============ PHYSICS BLOCK ============
 *
 *     // (1) Loop identity (diagnostic labels)
 *     static constexpr const char *loop_name = "my_loop";
 *
 *     // (2) Search policy
 *     static constexpr int                     search_mode        = MODE_B_SEARCH_SYMMETRIC;
 *     static constexpr unsigned int            neighbor_type_mask = (1u<<0);
 *     static constexpr mode_b_radius_policy_t  radius_policy      = MODE_B_RADIUS_DEFAULT;
 *
 *     // (3) Writeback policy
 *     static constexpr WritePattern   write_pattern   = WritePattern::ActiveReduceOnly;
 *     static constexpr SidxCacheKind  sidx_cache_kind = SidxCacheKind::AllTypes;
 *
 *     // (4) Active-particle predicate. Caller passes this to nlr_build_active_list.
 *     static bool is_active(int particle_index);
 *
 *     // (5) Per-pair physics types (all trivially copyable; see TRAP 5)
 *     struct CallScalars   { NlrCommonScalars common; ... };
 *     struct ActiveData    { ... };   // per-PARTICLE state only; see TRAP 1
 *     struct NeighborData  { const struct particle_data* neighbor_particle; ... };
 *     using  AccumData     = my_loop_accum_t;
 *     using  ScatterData   = NoScatter;        // or your scatter type
 *     using  IdentityFields = NoIdentity;      // see runner header for non-default
 *     using  IterControl   = NotIterative;
 *
 *     // (6b) DeviceContext — REQUIRED. Most Specs declare base unchanged:
 *     using  DeviceContext = NeighborLoopDeviceContextBase;
 *     // To extend (e.g., Specs that need host-staged per-active UVM input
 *     // arrays visible inside load_active / load_neighbor on device):
 *     //   struct MyLoopDeviceContext : NeighborLoopDeviceContextBase {
 *     //       const my_per_active_t *per_active_local;  // UVM
 *     //   };
 *     //   using DeviceContext = MyLoopDeviceContext;
 *     // Then provide:
 *     //   static void populate_device_context(const neighbor_loop_args& args,
 *     //                                       DeviceContext& ctx);
 *     //   static void cleanup_device_context (const neighbor_loop_args& args,
 *     //                                       DeviceContext& ctx);   // optional;
 *     //                                       only required if populate
 *     //                                       allocated owning resources.
 *     // Compile-time invariants enforced by static_assert in the runner:
 *     //   - DeviceContext publicly derives from (or IS) NeighborLoopDeviceContextBase
 *     //   - DeviceContext is trivially copyable (captured by value into Kokkos lambdas)
 *
 *     // (6) Per-active aux passed by caller through neighbor_loop_args::aux
 *     struct Aux { my_loop_accum_t *out_buffer; };
 *
 *     // (7) Per-pair physics body. Forward to a header-inline single-source-of-truth helper if
 *     //     you want the same body callable from device (Mode A) and host
 *     //     (Mode B walker). See TRAP 3.
 *     KOKKOS_INLINE_FUNCTION
 *     static void pair_kernel(const ActiveData& active, const NeighborData& neighbor,
 *                             AccumData& accum, ScatterData& scatter,
 *                             const CallScalars& cs);
 *
 *     // (8) Per-active and per-call hooks
 *     // Two slot namespaces. The host hooks that take an args view
 *     // (search_radius, apply_active_writeback) receive a slot into THAT
 *     // view's active_list, which for an iterative Spec is one subgroup's
 *     // list; the view does not rebase the Spec's aux arrays. load_active
 *     // has no args view: its slot indexes the call-level staging.
 *     static double      search_radius(const neighbor_loop_args& args,
 *                                      int active_slot, int i);
 *     static CallScalars populate_call_scalars(const neighbor_loop_args& args);
 *     KOKKOS_INLINE_FUNCTION
 *     static ActiveData  load_active(const NeighborLoopDeviceContextBase& ctx,
 *                                    int active_slot, int i,
 *                                    double h_search, const CallScalars& scalars);
 *     KOKKOS_INLINE_FUNCTION
 *     static NeighborData load_neighbor(const NeighborLoopDeviceContextBase& ctx,
 *                                       int j, const IdentitySidecar& id,
 *                                       const ActiveData& active);
 *     KOKKOS_INLINE_FUNCTION static void zero_accum(AccumData& accum);
 *     static void apply_active_writeback(const neighbor_loop_args& args,
 *                                        int active_slot, int i,
 *                                        const AccumData& accum);
 *     static void merge_accum(AccumData& local_accum,
 *                             const AccumData& peer_accum);
 *
 *     // (9) Ghost-side writeback hooks (often empty). Trait-gated.
 *     static constexpr bool uses_ghost_write_detector = true;
 *     static constexpr bool uses_ghost_writeback      = false;
 *     static void ghost_write_detector_begin(const neighbor_loop_args&,
 *                                             const NeighborLoopPlan&);
 *     static void ghost_write_detector_end  (const neighbor_loop_args&,
 *                                             const NeighborLoopPlan&);
 *     // ...writeback variants as needed
 *
 *     // ============ ITERATIVE BLOCK (only when IterControl = Iterative) ============
 *     //
 *     // ALL of the following REQUIRED for `using IterControl = Iterative;` Specs;
 *     // ALL of the following ABSENT for `using IterControl = NotIterative;` Specs.
 *     //
 *     // using IterScratch — per-active POD that PERSISTS across iterations of a
 *     //   single iterative call. Empty form: `using IterScratch = NoIterScratch;`
 *     //   (no magic default; explicit declaration required). See TRAP 8.
 *     using  IterScratch = NoIterScratch;       // or struct IterScratch { ...; };
 *
 *     // max_iters — hard cap. Runner default behavior on exceedance is
 *     //   endrun(1155) + diagnostic. Override via on_max_iter_exceeded if a
 *     //   port's legacy policy differs (rare; density / ags_density already
 *     //   endrun in legacy).
 *     static constexpr int max_iters = 64;
 *
 *     // mode_a_csr_buffer_factor — Mode A oversized-CSR buffer factor for
 *     //   h-iteration reuse. REQUIRED (no default magic); each port states
 *     //   explicitly. Density legacy = 1.3 (DENSITY_H_BUFFER_FACTOR). Synthetic
 *     //   harness uses 1.05 to force rebuild paths. Static_assert > 1.0.
 *     static constexpr double mode_a_csr_buffer_factor = 1.3;
 *
 *     // SupportsSubgroups (OPTIONAL, default std::false_type) — declare
 *     //   `std::true_type` if the loop legitimately partitions actives by
 *     //   j_type_bitmask (ags_density). Single-subgroup loops (density,
 *     //   harness) omit this. Runner runtime check: num_subgroups > 1
 *     //   without this trait = hard abort.
 *     // using SupportsSubgroups = std::true_type;          // ags_density only
 *
 *     // after_iter — REQUIRED. Runs HOST-side per active after AccumData
 *     //   reduction, before apply_active_writeback. Returns IterResult to
 *     //   tell the runner what to do next for this active.
 *     static IterResult after_iter(const AfterIterContext<MyLoopSpec>& ctx,
 *                                   const AccumData& accum);
 *
 *     // after_iter_global — OPTIONAL. Per-rank post-iter side-effect hook.
 *     //   ===== HOST-ONLY, NO-MPI, LOCAL-RANK-ONLY (TRAP 7) =====
 *     //   Use case: ags_density's NeedToWakeupParticles_local OR-from-counter.
 *     //   Default if absent: runner-supplied no-op.
 *     // static void after_iter_global(const neighbor_loop_args& args,
 *     //                               const NlrIterDriver<MyLoopSpec>& drv);
 *
 *     // on_max_iter_exceeded — OPTIONAL. Default = runner-supplied
 *     //   endrun(1155) + diagnostic. Override only when port's legacy policy
 *     //   differs and Phil has approved.
 *     // static void on_max_iter_exceeded(const NlrIterDriver<MyLoopSpec>& drv);
 *
 *     // ============ ENGINE APPARATUS ============
 *     // (DeviceContext declaration is part of the REQUIRED block above —
 *     //  see (6b) earlier in this skeleton.)
 *
 *     // Optional: per-loop dispatch-threshold constants. These are
 *     // code-level dispatch policy for the loop (chosen alongside the
 *     // physics), NOT user-tunable runtime parameters. Default 64/64
 *     // when omitted. The only runtime override is the parameterfile pair
 *     // NeighborLoopModeBThreshold{Sum,Max}; see runner.cc.
 *     // static constexpr int modeb_threshold_sum = 64;
 *     // static constexpr int modeb_threshold_max = 64;
 *
 *   };
 *
 * ============================================================================
 * TRAPS — invariants a new Spec author will silently violate without these
 * ============================================================================
 *
 *   TRAP 1: populate_call_scalars is host->device VALUE CAPTURE, not
 *           inter-rank sync. Globals enter the kernel via this function only
 *           — the pair_kernel must NEVER read All.* directly. ONE snapshot
 *           per call, taken on the host and passed to every hook that needs
 *           it, is what makes Mode A and Mode B bit-identical (single source
 *           of truth for per-call state).
 *
 *           It is passed as its OWN argument, not carried on ActiveData.
 *           ActiveData is per-particle state and is also the record shipped
 *           to peers, so a per-call constant living there was replicated once
 *           per active particle in the query buffer and once more on the
 *           wire. The invariant is the single snapshot, never its carriage.
 *
 *           REQUIREMENT ON THE SPEC AUTHOR, load-bearing on the peer path:
 *           CallScalars must hold ONLY state that is identical on every rank
 *           at a sync point -- global integration state, parameterfile
 *           values, compile-time constants, and quantities derived from
 *           those. A receiver answering a peer's query evaluates it with its
 *           OWN snapshot, so a rank-local value here does not travel with the
 *           query and the two ranks would compute different physics for the
 *           same pair. Rank-local per-active state belongs in ActiveData,
 *           which IS shipped. Anything derived from a collective (Ti_Current
 *           and everything downstream of it) satisfies this by construction;
 *           anything read from a rank's own particle pool, task id, or local
 *           counts does not.
 *
 *   TRAP 2: load_active runs on the device. KOKKOS_INLINE_FUNCTION is the
 *           contract: no std::, no host-only helpers. Same for load_neighbor,
 *           pair_kernel, zero_accum.
 *
 *   TRAP 3: pair_kernel body MUST be header-inlined (in <loop>_loop.h). A
 *           definition in the .cc breaks Kokkos device compilation with
 *           obscure linkage errors.
 *
 *   TRAP 4: merge_accum per-field op MUST match the per-field op pair_kernel
 *           writes. Sum for additive fields, MAX for max-reduced fields.
 *           Mismatch = silent multi-rank corruption, with no compile error:
 *           it surfaces only as a physics difference between rank counts.
 *
 *   TRAP 5: CallScalars, ActiveData, NeighborData, AccumData must all be
 *           std::is_trivially_copyable_v. Adding a std::vector member compiles
 *           fine and breaks transport silently in Mode B remote. Runner
 *           static_asserts at the explicit-instantiation site.
 *
 *   (TRAP 6 described the diagnostic neighbor-list dump hook and was retired
 *   with it. The remaining numbers are unchanged because they are cited from
 *   several other files.)
 *
 *   TRAP 7: after_iter_global is HOST-ONLY, NO-MPI, LOCAL-RANK-ONLY. NEVER
 *           issue MPI inside it (no MPI_Allreduce / Bcast / Send / Recv /
 *           collective of any kind) — the runner issues the per-iter
 *           Allreduce AFTER the hook returns. Calling MPI inside risks
 *           deadlock and breaks the runner's collective-symmetry contract.
 *           Doc-only enforcement (no static check possible).
 *           Cross-rank iter symmetry IS preserved:
 *           every rank enters the same outer iter count for the call,
 *           INCLUDING empty ranks, until the runner's Allreduce on total
 *           active count breaks the loop. The hook fires once per outer
 *           iter on every rank. What VARIES per rank is the local active
 *           count and which slots are still in the active_set — NOT the
 *           iter count itself. Read those local-only quantities freely;
 *           don't broadcast / Allreduce them inside the hook.
 *
 *   TRAP 8: IterScratch is the ONLY per-active state that PERSISTS across
 *           iterations of a single iterative call. AccumData is byte-zeroed
 *           pre-each-iter via Spec::zero_accum (same channel as today).
 *           radii[slot] is mutated by the runner only (from Spec::search_radius
 *           at iter 0 / from IterResult::new_h_search on AdjustRadius);
 *           Specs MUST NOT touch radii directly. IterScratch is host-only,
 *           visible inside after_iter and after_iter_global; NOT inside
 *           pair_kernel. Conflating AccumData and IterScratch is the classic
 *           density-iteration quiet bug; the type system prevents it here.
 *
 *   TRAP 9: SupportsSubgroups is OPT-IN EXPLICIT (default false_type).
 *           Multi-subgroup Specs (ags_density partitions actives by
 *           j_type_bitmask) MUST declare `using SupportsSubgroups = std::true_type;`
 *           — the runner runtime-aborts loudly if it sees num_subgroups > 1
 *           without the trait. Single-subgroup Specs (density, harness)
 *           omit the trait; the CALLER passes a 1-element subgroups[] list
 *           with the loop's natural neighbor type mask.
 *           Caller-side: subgroups[] length AND ordering MUST match across
 *           ranks; per-rank num_active_local = 0 for some entries is OK
 *           (collective-symmetry filler), but the entry MUST be present.
 *           Caller-side empty short-circuit: if global active total = 0,
 *           caller MUST skip the runner entirely.
 * ========================================================================== */

/* ============================================================================
 * Public runner entry point
 *
 * Linking contract: function template; implementation in
 * neighbor_loop_runner.cc with EXPLICIT INSTANTIATION per migrated caller:
 *   template void run_neighbor_loop<MyLoopSpec>(const neighbor_loop_args&);
 * Forgetting the instantiation = clean linker error (not silent template bloat).
 * ========================================================================== */

/* ============================================================================
 * neighbor_loop_args — physics inputs to run_neighbor_loop<Spec>.
 *
 * The caller fills these with PHYSICS facts ONLY. The caller does not pick
 * the dispatch path, run any prep, or know which substrate (Mode A GPU NGL,
 * Mode B local, Mode B remote, future paths) will execute. The runner owns
 * all of that.
 *
 * Field semantics:
 *   P, CellP        — particle data view at call time. The runner takes a
 *                     local working copy; on paths that mutate the global
 *                     particle arrays (today: only Mode A's ghost-import
 *                     prep), the runner refreshes its working copy after
 *                     mutation. Callers MUST NOT pass pointers that go
 *                     stale across the call.
 *   num_total       — = NumPart at call time. The runner refreshes this
 *                     internally on paths that grow NumPart via ghost
 *                     import (Mode A).
 *   active_list     — caller-owned active-particle indices, valid for the
 *                     duration of the call. args.active_list[slot] =
 *                     particle index.
 *   num_active      — length of active_list.
 *   aux             — Spec-defined POD pointer for per-active side arrays
 *                     (e.g. SinkEnv1Spec::Aux::per_active_accum). Recover
 *                     the typed pointer with nlr_aux<Spec>(args).
 *   ghost_safety_factor — caller fills unconditionally from
 *                     gizmo_ghost_safety_factor(); the runner uses it only
 *                     on paths that import ghosts (Mode A today). Mode B
 *                     paths ignore it.
 *
 * The caller does NOT compute or stage per-active radii. The runner stages
 * radii once via Spec::search_radius and reuses them for any prep
 * (Mode A) and the chosen walker.
 * ========================================================================== */
/* NlrForceMode — A/B dispatch override values. Defined here (early in the
 * header) rather than near the env-var doc block below because struct
 * neighbor_loop_args' in-class default initializer for `dispatch_override`
 * needs the enum to be visible at that point. */
enum class NlrForceMode { None = 0, A = 1, B = 2 };

/* Caller-built neighbour list (a "corridor": several loops in a row that search
 * the same neighbours share one ghost import and one list -- the hydro corridor's
 * gas list, the CBE corridor's per-subgroup lists).  The caller builds the list
 * once and hands it to each loop instead of letting the runner rebuild it per
 * call. The runner stages the host CSR into Kokkos memory but does NOT free the
 * caller's host buffers; the caller owns the list across the whole corridor.
 *
 * WHAT THE LIST WAS BUILT FOR travels with it, and the runner checks it against
 * the search the consuming loop would have made itself (UNCONDITIONALLY, at
 * run time; a mismatch is a controlled stop, never a silent wrong neighbour set):
 *   - type_mask      == the loop's effective neighbour-type mask          (7300)
 *   - search_mode    == Spec::search_mode                                 (7300)
 *   - radius_policy and Spec::radius_policy agree on that mask
 *     (nlr_radius_policy_for_mask)                                        (7300)
 *   - neighbor_radius_scale == the loop's neighbour-radius scale          (7300)
 *   - query_radii[aa] == the loop's own search radius for row aa          (7300)
 *   - pool_epoch == ghost_provenance_epoch() at NTask>1: the list indexes
 *     the ghost import it was built against, and no other                 (7313)
 * A loop whose pair kernel re-applies its own support test may take a list
 * built WIDER than it needs (larger scale, larger query radii): it declares
 * Spec::accepts_wider_neighbor_list (see nlr_spec_accepts_wider_neighbor_list).
 * The rows themselves:
 *   - num_active equals the loop's active count                           (7301)
 *   - active_indices / offsets / query_radii non-null; neighbors non-null
 *     iff total_pairs>0                                     (7302/7303/7304/7305)
 *   - offsets[0] == 0 and offsets[num_active] == total_pairs         (7306/7307)
 *   - active_indices[] equals the loop's active list elementwise: the kernel
 *     accumulates for active_indices[aa] but the writeback applies row aa to
 *     the loop's own entry aa                                             (7308)
 *   - offsets monotonic non-decreasing per row                            (7309)
 *   - Symmetric pair structure: for every (a -> j), there exists (b -> i)
 *     where b is the home slot of j and i is in j's neighbor list
 *     (not runtime-checkable -- caller-asserted invariant)
 *
 * GHOST-POOL OWNERSHIP (load-bearing): a non-null list means its neighbour
 * indices refer to the CALLER'S live particle+ghost pool -- the caller imported
 * those ghosts and owns their lifetime. The runner therefore does NOT run its
 * own ghost import (a fresh import could renumber ghost slots, leaving the list
 * pointing at wrong particles) and does NOT run ghost_exchange_cleanup (the pool
 * outlives this call; the caller tears it down at the end of its span). Ghost
 * writeback + write-detector hooks still run normally -- they read the caller's
 * live provenance maps. Enforced at runtime (endrun) at NTask>1:
 * ghost_pool_is_live() + non-null home_rank/home_index provenance +
 * args.num_total == NumPart (args must be built AFTER the caller's import).
 *
 * A caller-built list is a Mode-A input: dispatch to a Mode B path with one
 * supplied is a caller error (rejected at runtime). Non-iterative loops take it
 * as args.external_csr; iterative ones, one per subgroup, as
 * NlrSubgroup::external_csr. */
struct nlr_external_csr {
    int        *active_indices;  /* len num_active; MUST equal the loop's active list */
    int         num_active;
    int64_t    *offsets;         /* len (num_active+1); 64-bit row pointers */
    int        *neighbors;       /* len total_pairs; 32-bit local indices */
    int64_t     total_pairs;
    const char *owner_name;      /* diagnostic, e.g. "corridor:gradients" */
    /* The search the list answers (checked against each consumer, above). */
    unsigned int           type_mask;
    int                    search_mode;
    mode_b_radius_policy_t radius_policy;
    double                 neighbor_radius_scale;  /* j-side scale of a SYMMETRIC search */
    const double          *query_radii;            /* len num_active; row aa's search radius */
    unsigned long long     pool_epoch;             /* ghost_provenance_epoch() it was built against */
    const gpu_neighbor_list_t *device = nullptr;
                                 /* optional: the same CSR already in device memory. Borrowed, read
                                  * in place and never freed by the runner; nullptr => the runner
                                  * uploads the host arrays above for the call. */
};

struct neighbor_loop_args {
    struct particle_data *P;
    struct gas_cell_data *CellP;
    int    num_total;
    int   *active_list;          /* args.active_list[k] = particle index */
    int    num_active;
    /* Which entry of the CALLER's active_list each entry of this list is.
     * The per-active state a Spec stages in populate_device_context and reads
     * back in load_active is laid out in the caller's order, so a list that
     * is a compaction or a subgroup of the caller's carries its entries'
     * original positions here; load_active is handed active_call_slot[k], never
     * k. nullptr means this list IS the caller's list and position k is slot k.
     * Set by the runner when it narrows a list; a caller leaves it null. */
    const int *active_call_slot;
    void  *aux;                  /* spec-defined POD for per-active side arrays;
                                  * recover the typed pointer with nlr_aux<Spec>(args). */
    const struct ghost_compact_record *extra_ghost_record = nullptr;
                                 /* Optional sidecar values refreshed into a live
                                  * iterative Mode-A ghost pool before device staging. */
    double ghost_safety_factor;  /* caller fills via gizmo_ghost_safety_factor()
                                  * unconditionally; runner uses ONLY on paths
                                  * that call gizmo_request_filtered_ghost_import. */
    unsigned int neighbor_type_mask_override;
                                 /* 0 (default — set by nlr_default_args) => the
                                  * non-iterative runner uses Spec::neighbor_type_mask.
                                  * Non-zero => that mask is used for THIS call instead.
                                  * Lets a non-iterative caller supply a runtime
                                  * neighbor-type mask without the iterative runner's
                                  * subgroup machinery (dm_fuzzy DMGrad: per-bm calls
                                  * with bm = ags_gravity_kernel_shared_BITFLAG). The
                                  * iterative runner is unaffected — it uses
                                  * NlrSubgroup::j_type_bitmask. */
    const nlr_external_csr *external_csr = nullptr;
                                 /* nullptr (default) => runner builds its own CSR
                                  * via gpu_ngb_list_build AND owns its own ghost
                                  * import + cleanup (legacy behavior).
                                  * non-null => Mode A skips the build, stages the
                                  * provided host CSR into Kokkos memory, and the
                                  * CALLER OWNS THE GHOST POOL: the runner skips
                                  * its ghost import and cleanup (see the
                                  * GHOST-POOL OWNERSHIP contract on struct
                                  * nlr_external_csr above). */
    NlrForceMode dispatch_override = NlrForceMode::None;
                                 /* None (default) => adaptive threshold
                                  * dispatch. Non-None => per-call
                                  * override winning ABOVE the threshold (corridor mode
                                  * decision in hydro/hydro_corridor.cc uses this
                                  * to enforce coherent Mode A/B across all
                                  * corridor consumers — cellcorrections/gradients/
                                  * hydro_force as they are runner-ported). */
    bool global_active_known_nonempty = false;
                                 /* Collective-symmetric caller guarantee that at least
                                  * one rank has num_active > 0. When dispatch_override
                                  * forces Mode B, lets the runner skip its redundant
                                  * global-zero-active Allreduce while keeping the
                                  * exact same non-empty execution path. */
};

/* Effective neighbor-type mask for a non-iterative run_neighbor_loop call:
 * args.neighbor_type_mask_override when set, else the Spec constexpr. MUST be
 * used at EVERY non-iterative mask site (ghost import, Mode A CSR build, Mode B
 * candidate collection, remote eval) so every path
 * agree on the neighbor set. */
static inline unsigned int
nlr_effective_neighbor_type_mask(const neighbor_loop_args& args,
                                 unsigned int spec_mask)
{
    return args.neighbor_type_mask_override ? args.neighbor_type_mask_override
                                            : spec_mask;
}

/* Iterative-call args — extends neighbor_loop_args with subgroup batch.
 *
 * Used only for `using IterControl = Iterative;` Specs. NotIterative loops
 * pass plain `neighbor_loop_args` and the runner never sees a subgroups list.
 *
 * The caller (e.g., the gravity/ags_rkern.cc port) builds subgroups[]
 * from the global_bm_presence union via Allreduce-BOR, mirroring legacy
 * gravity/ags_rkern.cc:115-128 exactly. For loops without bm partitioning
 * (the hydro/density.cc port; the synthetic harness), the caller
 * passes a 1-element subgroup list whose j_type_bitmask matches the loop's
 * natural neighbor_type_mask.
 *
 * active_list / num_active in the base struct are the UNION across all
 * subgroups — used for caller-side helpers (nlr_build_active_list etc.).
 * Per-subgroup actives live inside subgroups[i].active_indices /
 * num_active_local. The runner does NOT use the union list for dispatch;
 * it walks the subgroups list. */
struct neighbor_loop_args_iterative : neighbor_loop_args {
    NlrSubgroup *subgroups;          /* host array, length num_subgroups */
    int          num_subgroups;      /* >= 1; caller short-circuits if 0 globally */
    /* Optional output flag (nullptr = ignored): set true iff the call ran to
     * completion and executed final writeback for every subgroup with actives. */
    bool        *completed_out;
};

/* ============================================================================
 * Caller-side helpers (collapse boilerplate; physics stays visible)
 *
 * Pattern for the caller of run_neighbor_loop<Spec>:
 *
 *   int *active_list, num_active;
 *   if (!nlr_build_active_list(MyLoopSpec::is_active, &active_list,
 *                              &num_active, "myloop_active")) {
 *       return;                                       // no active particles anywhere
 *   }
 *   MyLoopAccum *out_buffer = (MyLoopAccum*)mymalloc("myloop_out", ...);
 *   MyLoopSpec::Aux aux{out_buffer};
 *
 *   neighbor_loop_args args = nlr_default_args();
 *   args.active_list = active_list;
 *   args.num_active  = num_active;
 *   args.aux         = &aux;
 *   run_neighbor_loop<MyLoopSpec>(args);
 *
 *   // ...physics scatter from out_buffer into your per-loop temp struct...
 *
 *   myfree(out_buffer);
 *   nlr_free_active_list(active_list);
 * ========================================================================== */

/* Recover the typed Spec::Aux* from neighbor_loop_args.aux, replacing
 * hand-written reinterpret_cast at every hook site. */
template <typename Spec>
typename Spec::Aux *nlr_aux(const neighbor_loop_args& args)
{
    return reinterpret_cast<typename Spec::Aux*>(args.aux);
}

/* Collect this rank's active particles via predicate, malloc + fill.
 * Returns false when no rank has any (one collective decides it, so every
 * rank returns alike; caller should early-return); otherwise *list_out is
 * mymalloc'd and must be released via nlr_free_active_list. malloc_label is
 * forwarded to mymalloc. */
template <typename ActivePredicate>
bool nlr_build_active_list(ActivePredicate is_active,
                           int **list_out,
                           int  *num_local_active_out,
                           const char *malloc_label);

void nlr_free_active_list(int *active_list);

/* Fills the engine fields of neighbor_loop_args from current globals
 * (P, CellP, NumPart, ghost_safety_factor). Caller fills active_list,
 * num_active, aux. Out-of-line so changes to global plumbing are
 * caller-invisible. */
neighbor_loop_args nlr_default_args(void);

/* ============================================================================
 * NeighborLoopPlan — runner-internal execution policy descriptor.
 *
 * `path` is the single-source-of-truth. Properties (needs imported ghosts, may acquire GPU
 * arena, may mutate NumPart, etc.) are derived via the nlr_path_*() helpers
 * below — never stored as separate boolean fields on the plan, so a new
 * path adds cases to the helpers and never new fields to this struct.
 * ========================================================================== */
struct NeighborLoopPlan {
    enum class Path {
        ModeA_GpuNgl,    /* GPU NGL pipeline. Current substrate uses imported
                          * ghosts; freshness is satisfied by today's import
                          * helper (gizmo_request_filtered_ghost_import). The
                          * substrate is what the path REQUIRES; the helper is
                          * one (current) way of satisfying that requirement
                          * — future work may swap helpers without changing
                          * the path. Do not equate Mode A with "global drift". */
        ModeB_Local,     /* Host walker on local pool; no global mutation. */
        ModeB_Remote,    /* peer-to-peer request/reply; no global mutation. */
        ModeD_DeviceFused /* the request/reply transport with the owner's walk
                          * and evaluation fused on the device; reads the
                          * arena, drifts only what the walk touches, imports
                          * nothing. Chosen by nlr_select_mode. */
        /* Future paths: add cases here AND to nlr_path_*() predicates below. */
    };
    Path path;

};

/* Path-derived predicate helpers. Single source of truth: keyed on path. */
bool nlr_path_uses_imported_ghosts(NeighborLoopPlan::Path path);
bool nlr_path_uses_gpu_arena(NeighborLoopPlan::Path path);
bool nlr_path_permits_global_numpart_mutation(NeighborLoopPlan::Path path);
bool nlr_path_uses_lazy_drift(NeighborLoopPlan::Path path);

/* Stable string label for diagnostics (PHASE0_NLR `path=...` field).
 * Stable across the runner's lifetime; future path cases extend this. */
const char *nlr_path_label(NeighborLoopPlan::Path path);

/* ============================================================================
 * run_neighbor_loop<Spec>(args) — the runner.
 *
 * Numerical execution policy single-source-of-truth for one neighbor loop. The caller hands
 * over physics; the runner picks the substrate and runs it.
 *
 *   CALLER OWNS                       RUNNER OWNS
 *   -----------                       -----------
 *   Active set                        Selected execution path
 *   Search predicate (Spec traits)    Whether ghost import runs
 *   Per-loop physics data (Spec)      Drift strategy
 *   Write pattern (Spec trait)        Transport strategy
 *   Ghost safety factor (args field)  Per-active radii staging
 *                                     Lifecycle hooks (detector, writeback)
 *                                     Hard-corridor invariant enforcement
 *
 * Execution path is chosen by the runner from a small enum (Mode A GPU NGL,
 * Mode B local, Mode B remote, Mode D, future paths). Selection precedence:
 * args.dispatch_override > threshold dispatch on the global active count vs the
 * parameterfile NeighborLoopModeBThreshold pair > Spec::modeb_threshold_*,
 * then Mode D against the NeighborLoopModeDThreshold pair (nlr_select_mode).
 * Future paths add a case to the dispatch + the path-predicate helpers
 * (nlr_path_uses_imported_ghosts, nlr_path_uses_gpu_arena, etc.) and never
 * add fields to the plan struct itself — path is the single-source-of-truth.
 *
 * Tiny-N hard-corridor invariants (HARD ABORT on violation, always-on,
 * every build, enforced via global lifecycle counters):
 *
 *   On Mode B (local OR remote) paths, from runner entry to runner exit:
 *     - NO move_particles call (g_global_drift_counter unchanged)
 *     - NO ghost_exchange_impl call (g_ghost_import_counter unchanged)
 *     - NO gpu_particles_arena_acquire call
 *       (g_gpu_arena_acquire_counter unchanged)
 *     - NO change to NumPart
 *
 *   These invariants protect the lazy-drift architecture: Mode B reads
 *   owner-local args.P[j] / args.CellP[j] freely during evaluation and
 *   drifts only touched candidates via mode_b_drift_and_filter_candidates. The
 *   invariant is NO GLOBAL MUTATION, not no read. A full global drift in
 *   the prep layer would defeat lazy drift; the corridor enforcement
 *   prevents that regression.
 *
 *   Mode A path retains ghost import + global drift (today's substrate).
 *   That cost is appropriate for large-N where the import + drift amortizes
 *   over millions of pair evaluations. Forced Mode A on tiny-N is
 *   tester/baseline territory: expensive but correct.
 *
 * Path -> required-data matrix (today; future paths extend by adding cases
 * to nlr_path_*() predicates):
 *
 *   ModeA_GpuNgl       : may move_particles, may ghost_exchange_impl,
 *                        may grow NumPart, may acquire GPU arena
 *   ModeB_Local        : none of the above
 *   ModeB_Remote       : none of the above (uses peer-to-peer request/reply
 *                        substrate; peer-local walks; lazy drift on
 *                        touched candidates)
 *
 * Lazy-drift contract inside Mode B:
 *   collect candidates pre-drift (every eligible particle under the opened
 *   nodes) -> mode_b_drift_and_filter_candidates (drift, then keep exactly the
 *   neighbours at current positions) -> evaluate pairs post-drift.
 *   drift_particle is per-particle and short-circuits on time1 == time0, so
 *   repeat candidates between queries in the same call are a fast no-op.
 *
 * radii lifetime: the runner stages a std::vector<double> radii of size
 * args.num_active and passes radii.data() to path-specific functions and
 * (on Mode A) to gizmo_request_filtered_ghost_import_fresh. The pointer
 * is RUNNER-CALL-LIFETIME ONLY. Callees MUST NOT store the pointer; if a
 * callee needs to retain values, it copies. The vector goes out of scope
 * at the end of run_neighbor_loop.
 *
 * Spec lifecycle hooks (two channels, optional, SFINAE-detected;
 * default no-op; per-Spec gating decided per-channel by audit):
 *   detector  : Spec::ghost_write_detector_begin/end<Spec> — audit/debug.
 *   writeback : Spec::ghost_writeback_begin/end<Spec> — physics state
 *               propagation. Spec body is the per-flag #ifdef union of
 *               all enabled physics-flag writebacks for that loop.
 * Whether each channel fires on all paths or only on imported-ghost paths
 * is a per-Spec decision settled by reading the underlying call's actual
 * semantics; no blanket rule.
 *
 * For the full Spec contract (load_active, load_neighbor, pair_kernel,
 * accum/scatter writeback, optional iterative loop semantics), see the
 * Spec-shape comment block above this declaration.
 * ========================================================================== */
template <typename Spec>
void run_neighbor_loop(const neighbor_loop_args& args);

/* ============================================================================
 * Iterative entry point (only for `using IterControl = Iterative;`)
 *
 * Caller fills `neighbor_loop_args_iterative` (extends neighbor_loop_args with
 * subgroups[] + num_subgroups). Caller is responsible for the per-iter
 * collective symmetry of subgroups[] across ranks (length + ordering match;
 * see TRAP 9). NotIterative Specs MUST NOT call this entry;
 * they call run_neighbor_loop above.
 *
 * Definition in neighbor_loop_runner.cc.
 * ========================================================================== */
template <typename Spec>
void run_neighbor_loop_iterative(const neighbor_loop_args_iterative& args);

/* ============================================================================
 * NlrIterDriver<Spec> — runner-internal iterative state owner.
 *
 * Owns ALL per-call state for one `run_neighbor_loop_iterative<Spec>` call:
 *
 *   ============ LIFETIME / ZEROING CONTRACT ============
 *
 *   Per-active arrays are keyed by (subgroup_index, subgroup_slot). Every
 *   active particle belongs to exactly ONE subgroup; that subgroup's
 *   `active_set` and per-active arrays are the only place its state lives.
 *
 *   IterScratch (per-active POD)
 *       - Allocated ONCE per call, at iter 0, before any subgroup dispatch.
 *       - Byte-zeroed ONCE before iter 0.
 *       - PERSISTS across iterations — the runner NEVER zeros it between
 *         iters. Spec::after_iter mutates it freely; that's the carry-
 *         forward channel for bisection state, history, etc.
 *       - Freed at end of call.
 *
 *   AccumData (per-active POD)
 *       - Same key shape as IterScratch (subgroup_index, subgroup_slot).
 *       - Zeroed via `Spec::zero_accum` BEFORE EACH iteration's pair_kernel
 *         dispatch (NOT once per call). Resets per iter so each iter's
 *         pair_kernel sees a fresh accumulator. This is the classic
 *         density-iteration contract — stale AccumData across iters is
 *         the quiet bug the type system prevents.
 *       - Lives until end of call (final iter's contents are what
 *         apply_active_writeback reads).
 *
 *   radii (per-active double, UVM)
 *       - Initialized at iter 0 from Spec::search_radius.
 *       - Mutated by RUNNER ONLY, ONLY in response to a Spec::after_iter
 *         returning IterStatus::AdjustRadius with new_h_search. Specs
 *         MUST NOT touch radii directly. h_search_current in
 *         AfterIterContext is a value-snapshot read FROM radii at hook
 *         entry — NOT a reference, NOT mutable through the context.
 *
 *   active_set (per-subgroup int array, UVM)
 *       - Initialized at iter 0 to {0..num_active_local-1} for each subgroup.
 *       - Compacted (Converged slots removed) AFTER each iter's
 *         after_iter pass. Slot identity preserved: the int values are
 *         the subgroup-local slot indices, never re-keyed.
 *
 *   CallScalars (per-call POD)
 *       - Captured ONCE via `Spec::populate_call_scalars(args)` at call
 *         entry. The DRIVER OWNS the CallScalars value for the whole
 *         iterative call (NOT a stack temporary inside any subgroup
 *         loop). All hooks (pair_kernel via load_active, after_iter via
 *         AfterIterContext, after_iter_global via NlrIterDriver const&)
 *         see the SAME object lifetime.
 *
 *   ============ Mode-A-only fields (NOT touched on Mode B paths) ============
 *
 *   csr_cache       — per-subgroup cached oversized CSR + offset_lookup +
 *                     buffered_h. Built at iter 0; rebuilt on h-exceeds-buffer
 *                     trigger (mirrors hydro/density_gpu.cc:152-188 legacy).
 *
 * ========================================================================== */
template <typename Spec>
struct NlrIterDriver {
    /* THE call's live argument view, owned by run_neighbor_loop_iterative and shared with
     * it by reference: the runner's local copy and this member are two names for ONE object.
     * A ghost import can move P[]/CellP[] mid-call (the particle capacity may be raised to
     * fit an import), so the cached base pointers and count are refreshed HERE, in place,
     * at the two points they can change.  There is deliberately no second, unrefreshed copy:
     * a hook that reads a stale P[] reads freed storage, which is a machine-dependent crash
     * on one path and a silent wrong answer on another.
     * (Binding by reference makes the driver non-assignable, which it already is -- it is
     * constructed once per call and never copied.) */
    neighbor_loop_args_iterative& args;
    typename Spec::CallScalars          cs;          /* value-owned, NOT a reference */

    int iter_index;                                  /* 0-based; shared across all subgroups */
    int local_active_total;                          /* sum of local_active_per_sg; refreshed per iter */
    long long global_active_total;                   /* sum of global_active_per_sg; -1 = "not populated yet" */

    /* Per-subgroup activity tracking:
     * legacy ags re-partitions bm_groups each outer iter; with fixed
     * subgroups[] we instead Allreduce-SUM per-subgroup local counts to get
     * global activity per subgroup. Globally-converged subgroups skip the
     * per-iter dispatch + collective. Single-subgroup case: length-1
     * vectors; behavior unchanged. */
    std::vector<long long>            local_active_per_sg;        /* [num_subgroups]; per-rank, post-compaction; 64-bit so it reduces directly */
    std::vector<long long>            global_active_per_sg;       /* [num_subgroups]; Allreduce-SUM each iter */

    /* Driver-owned DeviceContext.
     *
     * `ctx` is a host-side trivially-copyable VALUE. Members may point to
     * UVM/device-visible storage (e.g., per-active host-staged UVM arrays
     * from Spec::populate_device_context, or arena-resident P/CellP set by
     * Mode A). The struct ITSELF is captured by VALUE into Kokkos device
     * lambdas, exactly like the per-call DeviceCtx in run_mode_a /
     * run_mode_b_*. `ctx` is NOT UVM-resident.
     *
     * Population is path-dependent and happens AFTER path selection:
     *   Mode B: initialize_device_context_mode_b() at iter-0 entry binds
     *           ctx.P = args.P, ctx.CellP = args.CellP, num_total = args.num_total.
     *   Mode A: initialize_device_context_mode_a_after_arena() AFTER
     *           gpu_particles_arena_acquire binds ctx.P = arena_P(),
     *           ctx.CellP = arena_CellP(). Body lands in step 2c.2.
     * Both methods call Spec::populate_device_context(args, ctx) if extended,
     * then set ctx_initialized = true.
     *
     * `ctx_initialized` guards destructor cleanup:
     * if init was stubbed/hard-aborted before populate_device_context ran,
     * destructor must NOT call cleanup_device_context. Only fire cleanup
     * when init actually completed. */
    typename Spec::DeviceContext ctx;
    bool                         ctx_initialized = false;

    /* Mode D: this rank's tree as the device walk sees it, established ONCE per
     * call before any discovery round and reused by every iteration.
     *
     * Once, not per iteration, because nothing it certifies can go stale within
     * the call: no particles are imported on this path, and the loop's own
     * writeback runs after the last iteration rather than between them.  Once
     * also because it is the only honest place for it -- whether the device can
     * answer decides WHICH PATH the call takes, every rank has to reach the same
     * verdict, and by the time a subgroup is being dispatched that decision has
     * already been acted on. */
    GxDeviceTreeView mode_d_tree{};
    struct ModeDCallLease *mode_d_lease = nullptr;   /* the call's Mode D storage, when the call was admitted */

    /* Per-subgroup state (DYNAMICALLY SIZED to args.num_subgroups).
     *
     * Each std::vector<...> is host-side, sized at construction to
     * args.num_subgroups. The pointers it holds reference per-subgroup
     * UVM-allocated arrays; pair_kernel / Mode B walker paths see
     * the right addresses through these pointers.
     *
     * Lifetime: allocated by NlrIterDriver constructor, freed by destructor.
     * No fixed cap — global_bm_presence can span up to 64 bitmask values.
     *
     * Mode A iterative-specific fields (cached CSR + arena/session) are
     * declared further below. */
    std::vector<typename Spec::IterScratch *> scratch_uvm;     /* [num_subgroups][num_active_local] */
    std::vector<typename Spec::AccumData   *> accum_uvm;       /* [num_subgroups][num_active_local] */
    std::vector<double *>                     radii_uvm;       /* [num_subgroups][num_active_local] */
    std::vector<int    *>                     active_set_uvm;  /* [num_subgroups][num_active_local], compacted */
    std::vector<int>                          active_set_size; /* [num_subgroups], shrinks on Converged compaction */
    std::vector<int>                          call_slot_base;  /* [num_subgroups]: position of the subgroup's
                                                                 * entry 0 in the call's active_list (NlrSubgroup) */

    /* Mode A iterative cached CSR/session state.
     * Allocated lazily on first Mode A iter dispatch; left empty on Mode B paths.
     * Lifecycle: arena_acquire ONCE per call (via acquire_arena_and_init_ctx_mode_a),
     * CSR built once per subgroup at iter 0, rebuilt on h-exceeds-buffer trigger,
     * all freed in driver destructor (the lists hold no index memory, so the
     * step-persistent SIDX cache survives).
     *
     * CSR row-key invariant: mode_a_csr_offset_lookup[sg][slot]
     * is keyed on subgroup-slot-AT-BUILD-TIME, NOT on the (possibly compacted)
     * current active_set position. Compaction (Converged-slot removal) NEVER
     * rewrites old row identity; rebuild creates a new lookup and discards
     * the old one. */
    bool                              arena_acquired       = false;
    bool                              ghost_import_done    = false;     /* Mode A only; cleaned in destructor */
    bool                              radii_active_on_host = false;     /* true on Mode B / Mode D where device never reads radii_uvm / active_set_uvm */
    bool                              host_radii_seeded    = true;      /* false when Mode D will seed L.iter_slot_radius directly on device */
    bool                              host_buffers_deferred = false;    /* true when large Mode D defers host scratch/accum/radii/active_set allocation unless a host fallback fires */
    std::vector<gpu_neighbor_list_t>  mode_a_cached_gnl;             /* [num_subgroups] */
    std::vector<int    *>             mode_a_csr_offset_lookup;      /* [num_subgroups][num_active_local]; UVM */
    std::vector<double *>             mode_a_csr_buffered_h;         /* [num_subgroups][num_active_local]; UVM */
    std::vector<bool>                 mode_a_csr_valid;              /* [num_subgroups] */
    typename Spec::ActiveData        *mode_a_d_actives;              /* single staging buffer reused across serial Mode A subgroups/iters */
    int                               mode_a_d_actives_cap;
    int                              *mode_a_iter_slots;             /* single filtered per-iter active-slot buffer (is_active_for_iter) */
    int                               mode_a_iter_slots_cap;



    /* Constructor (runner-private; only invoked inside run_neighbor_loop_iterative<Spec>):
     *   - Resizes per-subgroup vectors to args.num_subgroups.
     *   - Allocates per-subgroup UVM arrays sized to subgroups[sg].num_active_local.
     *   - Initializes radii from Spec::search_radius for every active in every subgroup.
     *   - Byte-zeros IterScratch ONCE at construction (persists across iters).
     *   - Fills active_set with {0..num_active_local-1} per subgroup; active_set_size = num_active_local.
     *   - AccumData NOT zeroed here — runner zeros via Spec::zero_accum at the start of each iter.
     *   - DOES NOT touch ctx (path-dependent init via initialize_device_context_*).
     * Definition in mesh/neighbor_loop_runner.cc. */
    explicit NlrIterDriver(neighbor_loop_args_iterative& a,
                           const typename Spec::CallScalars& s,
                           bool device_radii_active = true,
                           bool skip_host_radii_seed = false,
                           bool defer_host_buffers = false);

    /* Materialize deferred host per-subgroup arrays lazily before any Mode-B or host fallback. */
    bool ensure_host_buffers(bool seed_radii_and_active);

    /* Destructor frees all UVM allocations + cleans DeviceContext IF
     * ctx_initialized. */
    ~NlrIterDriver();

    /* Path-specific DeviceContext init. Called AFTER path
     * selection; binds ctx.P/CellP/num_total + runs Spec::populate_device_context
     * (if extended) + sets ctx_initialized = true.
     *
     * Mode B: caller P/CellP pointers (lazy-drift contract — Mode B reads
     *         args.P[j]/CellP[j] directly).
     * Mode A: arena-resident P_gpu/CellP_gpu (must run
     *         AFTER gpu_particles_arena_acquire).
     *
     * Both methods are runner-private — only called by run_neighbor_loop_iterative
     * after path selection. */
    void initialize_device_context_mode_b();
    void initialize_device_context_mode_a_after_arena();

    /* Single combined Mode A iter-0 init.
     *   1. gpu_particles_arena_acquire ONCE per call (arena_acquired = true).
     *   2. initialize_device_context_mode_a_after_arena() — binds ctx.P/CellP
     *      to arena-resident pointers + populates extended DeviceContext.
     * Driver destructor matches: if arena_acquired, mark_clean once on exit. */
    void acquire_arena_and_init_ctx_mode_a();
    /* Mode D: same device-resident arrays, WITHOUT the collective ghost import.
     * A fused walk never sees a ghost, so importing one is fetched-and-discarded
     * work; skipping it is safe because the path decision was collective. */
    void acquire_arena_and_init_ctx_mode_d();

    /* Self-sufficient rebuild
     * method. NO PARAMETERS. Driver builds the union from its own subgroup
     * state — current active_set per subgroup, oversized radii via
     * mode_a_csr_buffer_factor, mask = OR of all globally-active subgroups'
     * j_type_bitmask. As part of the lifecycle, invalidates ALL subgroup
     * CSR caches (pitfall 2: any rebuild makes cross-subgroup neighbor
     * indices stale). */
    void rebuild_mode_a_arena_and_ctx_for_current_active_union();

    /* Driver owns Kokkos shared allocations — no copy/move. */
    NlrIterDriver(const NlrIterDriver&) = delete;
    NlrIterDriver& operator=(const NlrIterDriver&) = delete;
};

/* ============================================================================
 * AfterIterContext<Spec> — passed to Spec::after_iter (host-side per active,
 * post-AccumData reduction, pre-apply_active_writeback).
 *
 * Slot identity: subgroup-local slots ARE the runner execution
 * slots. IterScratch / radii / AccumData / final writeback
 * all keyed by (subgroup_index, subgroup_slot). Particle index `i` always
 * available. Every active belongs to exactly ONE subgroup (legacy invariant
 * — actives partitioned by `j_type_bitmask`). If a future port needs a
 * union-slot key across subgroups, that's an explicit `union_slot_indices`
 * map at port time, NOT inferred.
 *
 * Field semantics (lifetime constraints):
 *   - h_search_current is a VALUE SNAPSHOT of radii_uvm[subgroup_index]
 *     [subgroup_slot] read at hook-entry time. NOT a reference, NOT mutable.
 *     Radius mutation happens ONLY through the IterResult the hook returns;
 *     the runner stages new_h_search into radii_uvm before the next iter.
 *   - scratch is a MUTABLE REFERENCE — the hook is the place it's mutated.
 *   - scalars is a CONST REFERENCE to the driver-owned CallScalars (whole-
 *     call lifetime; never a stack temporary).
 *   - args is the driver's same-call neighbor_loop_args_iterative reference.
 *   - call_slot is the active's position in the call's active_list (the subgroup's
 *     first position plus subgroup_slot): the index of any call-level per-active
 *     table the Spec stages in its DeviceContext.
 *   - device_ctx is the driver's DeviceContext (whole-call lifetime).
 * ========================================================================== */
template <typename Spec>
struct AfterIterContext {
    const neighbor_loop_args_iterative& args;
    int    subgroup_index;                           /* 0 .. args.num_subgroups - 1 */
    int    subgroup_slot;                            /* 0 .. subgroups[subgroup_index].num_active_local - 1 */
    int    call_slot;                                /* position in args.active_list */
    int    i;                                        /* particle_data index */
    int    iter_index;                               /* shared across all subgroups in this iter */
    double h_search_current;                         /* value snapshot; mutate via IterResult only */
    const typename Spec::CallScalars& scalars;       /* driver-owned; whole-call lifetime */
    typename Spec::IterScratch&       scratch;       /* mutable; PERSISTS across iters (allocated/zeroed once at iter 0) */
    const typename Spec::DeviceContext& device_ctx;  /* driver-owned; whole-call lifetime */
};

/* NlrDeviceIterContext<Spec> -- the device twin of AfterIterContext, passed to Spec::after_iter_device when a Mode D call
 * keeps its iteration on the device.  The same identity and lifetimes, with the particle arrays in place of the host
 * argument view.  A condition that must stop the run is reported through stop_code (non-zero), which every rank agrees
 * on after the iteration: a device body never calls endrun. */
template <typename Spec>
struct NlrDeviceIterContext {
    struct particle_data *P;
    struct gas_cell_data *CellP;
    int    subgroup_index;
    int    call_slot;
    int    i;
    int    iter_index;
    double h_search_current;
    const typename Spec::CallScalars&   scalars;
    typename Spec::IterScratch&         scratch;
    const typename Spec::DeviceContext& device_ctx;
    int    this_task;
    int   &stop_code;
};

/*! The argument view a loop is about to hand to a Spec hook or to a device context must
 *  describe the storage that exists NOW.  A ghost import can raise the particle capacity
 *  and move P[]/CellP[] part way through a call, and a view captured before that points at
 *  released memory: reading it faults where the old pages were returned to the system and
 *  quietly returns pre-import values where they were not, so the same defect shows up as a
 *  crash on one machine and a wrong answer on another.  This is one comparison at a loop
 *  boundary, never per particle.  CellP is absent by design in a run with no gas, and a
 *  count above the live one is legal only after the ghost pool is released, so this belongs
 *  before that point.
 *  Reads the particle globals, so it relies on the caller's TU having pulled in
 *  declarations/allvars.h -- the same dependency this header already carries. */
static inline int nlr_args_view_is_live(const neighbor_loop_args& a)
{
    if(a.P != P) {return 0;}
    if(a.num_total != NumPart) {return 0;}
    if(a.CellP != nullptr && a.CellP != CellP) {return 0;}
    return 1;
}

/* ============================================================================
 * SFINAE detectors for iterative Spec hooks.
 *
 * Each detector returns a `_v` constexpr bool used by the runner via
 * `if constexpr (...) { ... }` to fire optional Spec hooks only when declared,
 * and by `static_assert` at run_neighbor_loop_iterative entry to require the
 * mandatory ones for Iterative Specs.
 *
 * `nlr_spec_has_after_iter_v<Spec>`:
 *   REQUIRED for IterControl = Iterative. Detector lets the runner emit a
 *   clean diagnostic naming the missing member (instead of the deeper
 *   "no matching call" error from inside the driver body) when an Iterative
 *   Spec forgets to declare `static IterResult after_iter(...)`.
 *
 * `nlr_spec_has_after_iter_global_v<Spec>`:
 *   OPTIONAL hook. Runner uses if constexpr; default
 *   absent = no-op.
 *
 * `nlr_spec_has_on_max_iter_exceeded_v<Spec>`:
 *   OPTIONAL hook. Runner default = endrun(1155) +
 *   diagnostic; Spec override only when port's legacy policy differs and
 *   Phil approved.
 * ========================================================================== */

template <typename Spec, typename = void>
struct nlr_spec_has_after_iter : std::false_type {};
template <typename Spec>
struct nlr_spec_has_after_iter<
    Spec,
    std::void_t<decltype(Spec::after_iter(
        std::declval<const AfterIterContext<Spec>&>(),
        std::declval<const typename Spec::AccumData&>()))>>
    : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_after_iter_v = nlr_spec_has_after_iter<Spec>::value;

template <typename Spec, typename = void>
struct nlr_spec_has_after_iter_global : std::false_type {};
template <typename Spec>
struct nlr_spec_has_after_iter_global<
    Spec,
    std::void_t<decltype(Spec::after_iter_global(
        std::declval<const neighbor_loop_args&>(),
        std::declval<const NlrIterDriver<Spec>&>()))>>
    : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_after_iter_global_v = nlr_spec_has_after_iter_global<Spec>::value;

/* `nlr_spec_has_apply_active_writeback_iterative_v<Spec>`:
 *   OPTIONAL hook. When declared, the runner calls this hook INSTEAD OF
 *   apply_active_writeback in the iterative post-iter-loop writeback,
 *   passing the converged radius
 *   and per-active IterScratch alongside the converged AccumData.
 *
 *   Rationale: density needs the converged radius for its post-runner
 *   finalize. after_iter cannot supply it — the runner may call after_iter
 *   more than once per active, so a write to args.aux there is not
 *   single-valued. The final writeback loop runs exactly once per active,
 *   which makes this the well-defined channel for a converged quantity.
 *
 *   Specs that don't declare this hook continue to use the original
 *   apply_active_writeback path (AGS, all sink Specs). */
template <typename Spec, typename = void>
struct nlr_spec_has_apply_active_writeback_iterative : std::false_type {};
template <typename Spec>
struct nlr_spec_has_apply_active_writeback_iterative<
    Spec,
    std::void_t<decltype(Spec::apply_active_writeback_iterative(
        std::declval<const neighbor_loop_args&>(),
        std::declval<int>(),
        std::declval<int>(),
        std::declval<const typename Spec::AccumData&>(),
        std::declval<double>(),
        std::declval<const typename Spec::IterScratch&>()))>>
    : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_apply_active_writeback_iterative_v =
    nlr_spec_has_apply_active_writeback_iterative<Spec>::value;

template <typename Spec, typename = void>
struct nlr_spec_has_on_max_iter_exceeded : std::false_type {};
template <typename Spec>
struct nlr_spec_has_on_max_iter_exceeded<
    Spec,
    std::void_t<decltype(Spec::on_max_iter_exceeded(
        std::declval<const NlrIterDriver<Spec>&>()))>>
    : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_on_max_iter_exceeded_v = nlr_spec_has_on_max_iter_exceeded<Spec>::value;

/* `nlr_spec_has_reset_per_iter_device_context_v<Spec>`:
 *   OPTIONAL host-side hook called once per outer iter BEFORE per-subgroup
 *   dispatch. Use case: ags_density's `per_iter_wakeup_detected` counter
 *   (zeros it in DeviceContext at start of each iter). For Specs that
 *   don't extend DeviceContext (synthetic harness without per-iter UVM
 *   counters; sink loops which are NotIterative anyway), the hook is
 *   undeclared → runner skips the call. Signature includes iter_index
 *   for diagnostic / harness-validation use. */
template <typename Spec, typename = void>
struct nlr_spec_has_reset_per_iter_device_context : std::false_type {};
template <typename Spec>
struct nlr_spec_has_reset_per_iter_device_context<
    Spec,
    std::void_t<decltype(Spec::reset_per_iter_device_context(
        std::declval<const neighbor_loop_args_iterative&>(),
        std::declval<typename Spec::DeviceContext&>(),
        std::declval<int>()))>>
    : std::true_type {};
template <typename Spec>
constexpr bool nlr_spec_has_reset_per_iter_device_context_v =
    nlr_spec_has_reset_per_iter_device_context<Spec>::value;

/* ============================================================================
 * Compile-time spec consistency checks (used at the top of run_neighbor_loop
 * and run_neighbor_loop_iterative):
 *
 *   ActiveReduceOnly       requires std::is_same_v<ScatterData, NoScatter>
 *   NeighborScatter        requires std::is_same_v<AccumData,   NoAccum>
 *   SymmetricPairScatter   requires both non-empty (NOT NoScatter / NoAccum)
 *   GhostWritebackRequired requires both non-empty
 *
 *   IterControl == NotIterative          requires Spec NOT call run_neighbor_loop_iterative
 *                                          (verified by SFINAE on after_iter availability —
 *                                           NotIterative Specs don't declare it; calling
 *                                           run_neighbor_loop_iterative<NotIterative-Spec>
 *                                           is a clean compile error).
 *   IterControl == Iterative             requires:
 *                                          - `using IterScratch = ...;` declared
 *                                            (NoIterScratch is the explicit empty form;
 *                                             no magic default)
 *                                          - `static constexpr int max_iters >= 1;`
 *                                          - `static constexpr double mode_a_csr_buffer_factor > 1.0;`
 *                                          - `static IterResult after_iter(...)` callable
 *                                          - std::is_trivially_copyable_v<IterScratch>
 *   IterControl == Iterative AND
 *     args.num_subgroups > 1              requires `using SupportsSubgroups = std::true_type;`
 *                                          (RUNTIME check inside run_neighbor_loop_iterative;
 *                                           hard-aborts loudly on mismatch)
 *
 *   ScatterData != NoScatter              requires apply_neighbor_writeback,
 *                                                  compare_scatter
 *   DeviceContext != NeighborLoopDeviceContextBase
 *                                          requires populate_device_context
 *
 *   POD/device-copy contract (enforced at the top of run_neighbor_loop<Spec>):
 *     std::is_trivially_copyable_v<Spec::CallScalars>  (lambda-captured by value)
 *     std::is_trivially_copyable_v<Spec::ActiveData>   (UVM-staged)
 *     std::is_trivially_copyable_v<Spec::NeighborData> (built per-pair on device)
 *     std::is_trivially_copyable_v<Spec::AccumData>    (UVM-staged)
 * ========================================================================== */

/* ============================================================================
 * Dispatch threshold accessors
 *
 * The built-in Mode-B thresholds depend on the loop's search mode
 * (nlr_default_modeb_thresholds); a Spec may override them with constexpr
 * Spec::modeb_threshold_{sum,max}.  The runtime overrides are the parameterfile
 * pairs NeighborLoopModeBThreshold{Sum,Max} and NeighborLoopModeDThreshold{Sum,Max};
 * the resolved values are printed at startup.  See the dispatch-policy block in
 * mesh/neighbor_loop_runner.cc.
 *
 * Resolution precedence (parameterfile > Spec constexpr > search-mode default)
 * is applied by the _for() lookups and nlr_select_mode.
 * ========================================================================== */

int  gizmo_nlr_modeb_threshold_sum_for(const char *loop_name, int spec_default);
int  gizmo_nlr_modeb_threshold_max_for(const char *loop_name, int spec_default);
/* The Mode-B rule at these GLOBAL active counts (summed, per-rank max), with
 * the given defaults standing in where the parameterfile pair is unset: Mode B
 * iff any rank has work and both counts are within the thresholds.  Shared by
 * the runner and the corridors. */
bool nlr_mode_b_rule(long long sum_active, int max_active, int default_sum, int default_max);
/* The built-in Mode-B thresholds (summed, per-rank max) for a loop of this
 * search mode (MODE_B_SEARCH_ONEWAY / _SYMMETRIC), used where neither the
 * parameterfile nor the Spec sets one.  The symmetric sum scales with NTask. */
void nlr_default_modeb_thresholds(int search_mode, int *threshold_sum, int *threshold_max);
/* The Mode-D lower bounds (summed, rank-local) from the parameterfile pair
 * NeighborLoopModeDThreshold{Sum,Max}; unset, 0 summed and a placement-dependent rank bound.
 * Either output may be null. */
void gizmo_nlr_moded_thresholds(int *threshold_sum, int *threshold_max);
/* The local Mode-D bound, including the offload batch floor. Reduce with MPI_MAX before routing. */
int nlr_mode_d_rank_bound(void);

/* The three ways the runner answers a neighbour query. */
enum class NlrMode { A, B, D };
/* The runner's adaptive mode for Spec at these GLOBAL active counts (summed,
 * per-rank max): B by the Mode-B rule; else D when the loop can be answered by
 * the fused device walk and both Mode-D lower bounds are met, with the rank
 * bound agreed across ranks by MPI_MAX; else A.  D is a
 * request: the caller still needs every rank able to walk on the device, and
 * answers A otherwise.  The one rule both runner entries use; a caller
 * deciding for a span of loops at once (a corridor) asks it for the loop whose
 * choice it stands in for.  Instantiated in neighbor_loop_runner.cc for the
 * Specs a caller asks about. */
template <typename Spec>
NlrMode nlr_select_mode(long long sum_active, int max_active, int agreed_d_rank_bound);
/* The union ghost import a subgrouped Mode-A call of Spec makes (actives and
 * their unpadded search radii, the OR of the subgroup masks); collective.  The
 * iterative driver's recipe, for a caller importing in Spec's place.
 * Instantiated in neighbor_loop_runner.cc for the Specs a caller imports for. */
template <typename Spec>
void nlr_import_union_ghosts(unsigned int mask_union, const std::vector<int> &actives,
                             const std::vector<double> &radii, double ghost_safety_factor);

/* NlrForceMode is defined above struct neighbor_loop_args because its
 * in-class default initializer for the dispatch_override field needs
 * the enum to be fully visible. See declaration above near line 1030. */


/* ============================================================================
 * NlrQueryEnvelope — runner-owned transport wrapper for cross-rank queries.
 *
 * Wraps Spec::ActiveData with origin metadata so reply merge does NOT depend
 * on transport ordering (symmetric query/reply envelopes). Invariant:
 * carrying origin_slot prevents a nasty future silent bug even
 * though current transport (mode_b_p2p_transport) preserves order — the
 * runner's contract is robust to any future transport substitution.
 *
 * origin_rank kept for diagnostics + sanity asserts (reply receiver can
 * verify envelope.origin_rank == ThisTask).
 *
 * Trivially-copyable iff Spec::ActiveData is — already enforced at the top
 * of run_neighbor_loop<Spec>.
 * ========================================================================== */
template <typename ActiveData>
struct NlrQueryEnvelope {
    int        origin_slot;   /* active_slot on the origin rank (== aa) */
    int        origin_rank;   /* ThisTask of origin rank; for diagnostics */
    /* Targeted-export start-node list (legacy DataNodeList[...].NodeList).
     * n_nodes valid entries in [1, NODELISTLENGTH]; the receiver resumes its walk
     * from these exported nodes and stops at the top-level boundary instead of
     * full-walking from root. A (query,peer) needing more than NODELISTLENGTH
     * nodes is split across multiple envelopes (disjoint subtrees; the slot-keyed
     * reply merge sums them). n_nodes==0 = broadcast query (full local walk on
     * the receiver: uncovered-policy loops). */
    int        n_nodes;
    /* Receiver-side cache key slot (>= 0 for cached queries; -1 otherwise).
     * 64-bit so (particle_or_subgroup_slot << 12) | chunk_idx supports up to
     * 4096 chunks per peer without truncating large particle indices. */
    int64_t    cache_slot;
    int        NodeList[NODELISTLENGTH];
    ActiveData active;
};

/* Symmetric reply envelope: peer copies {origin_slot, origin_rank} back from
 * the received query envelope into its reply, so the active rank can merge
 * by slot WITHOUT relying on transport ordering. Receive-side asserts
 * origin_rank == ThisTask as a sanity check. Trivially-copyable iff
 * AccumData is — already enforced at the top of run_neighbor_loop<Spec>. */
template <typename AccumData>
struct NlrReplyEnvelope {
    int       origin_slot;
    int       origin_rank;
    AccumData accum;
};


/* ============================================================================
 * nlr_build_active_list inline definition.
 *
 * Header-defined because the predicate is templated. Instantiated in the
 * caller's TU, which already pulls in declarations/allvars.h (NumPart,
 * ActiveParticleList) and core/proto.h (mymalloc) via the loop's spec
 * header.
 * ========================================================================== */
template <typename ActivePredicate>
bool nlr_build_active_list(ActivePredicate is_active,
                           int **list_out,
                           int  *num_local_active_out,
                           const char *malloc_label)
{
    const long n_act = (long) ActiveParticleList.size();
    const int *act = ActiveParticleList.data();
    auto pred = [act, &is_active](long k) { return is_active(act[k]) != 0; };
    GizmoOrderedSelection sel;
    const int num_local = (int) sel.count(n_act, HOST_THREAD_BOOKKEEPING, pred);
    int any_local = (num_local > 0) ? 1 : 0, any_global = 0;
    MPI_Allreduce(&any_local, &any_global, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    *num_local_active_out = num_local;
    if(!any_global) { *list_out = nullptr; return false; }

    int alloc_n = (num_local > 0) ? num_local : 1;
    int *out_buf = (int *) mymalloc(malloc_label, alloc_n * sizeof(int));
    *list_out = out_buf;
    if(num_local > 0) {
        sel.fill(pred, [act, out_buf](long k, long out) {
            out_buf[out] = act[k];
            return false;
        });
    }
    return true;
}

#endif /* GIZMO_NEIGHBOR_LOOP_RUNNER_H */
