#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../declarations/allvars.h"
#include "../declarations/multifluid_helpers.h"
#include "../core/proto.h"
#include "../declarations/gpu_rng.h"
#include "../mesh/kernel.h"

/* this file handles the FIRE short-range radiation-pressure and
    photo-ionization terms. written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

/* radiation_pressure_winds_consolidated lives in galaxy_sf/radfb_rp_loop.cc
 * (alongside RadFBRPSpec) — the toplevel runner-template caller belongs in
 * the same two-file module as the Spec. This file stays HOST-ONLY
 * (STARFORM_OBJS) to keep HII_heating_singledomain + do_the_local_ionization
 * out of GPU_OBJS — the HII physics is serial-greedy singledomain and
 * doesn't belong in a GPU TU. accel.cc:203 calls
 * `radiation_pressure_winds_consolidated()` via core/proto.h's forward
 * decl; the linker resolves it from radfb_rp_loop.o. */

#if defined(GALSF_FB_FIRE_RT_HIIHEATING)
#include <algorithm>
#include <utility>
#include <unordered_set>
#include <type_traits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "../mesh/gpu_neighbor_list.h"
#include "../mesh/ghost_writeback.h"
#include "../mesh/ghost_symlist_lifecycle.h"
#include "../mesh/mode_b_local_walker.h"
#include "../mesh/neighbor_loop_runner.h"
#include "../system/gpu_particles_arena.h"
#endif

/* radiation_pressure_winds_consolidated moved → radfb_rp_loop.cc (see
 * header comment block above). */





#if defined(GALSF_FB_FIRE_RT_HIIHEATING)
/* Routines for simple FIRE local photo-ionization heating feedback model. This file was written by Phil Hopkins (phopkins@caltech.edu) for GIZMO. */
/*!   -- this subroutine is not openmp parallelized at present, so there's not any issue about conflicts over shared memory. if you make it openmp, make sure you protect the writes to shared memory here! -- */


/* NOTE: HII_heating_singledomain outer loop cannot be wrapped in Kokkos::parallel_for
 * because the inner greedy search calls ngb_treefind_variable_targeted, which writes
 * to the global Ngblist buffer.  Making Ngblist thread_local in allvars.cc would
 * unblock this; deferred until that change is made. */

/* SINGLEDOMAIN SEMANTIC — DO NOT add a ghost_writeback for this routine, and do
 * NOT instrument it with ghost_write_detector_begin/end (the detector would
 * abort because no writeback is registered).
 *
 * By design (matching the legacy CPU path), HII heating only ionizes gas
 * particles owned by THIS rank — never ghosts. It accepts a small accuracy loss
 * at domain boundaries in exchange for speed: cross-domain ionization is
 * intentionally outside this routine's semantics. The pre-walk filter at
 * `if(j_cand >= local_count) continue;` enforces local-only.
 *
 * THEREFORE THIS ROUTINE MUST NOT IMPORT GHOSTS. The GPU candidate builder
 * (hii_gpu_path) searches the LOCAL gas pool only (num_all = local_count). A
 * prior version imported a broad all-types ghost pool via gizmo_density_prep_ghosts
 * and then discarded every ghost here — pure wasted work that dominated the FIRE
 * "HII" wall (the all_types ghost-discovery elephant). Removed 2026-06-29.
 * Radiation-pressure feedback is a SEPARATE loop (radfb_rp_loop.cc) that
 * legitimately uses ghosts/writeback — do not conflate the two.
 *
 * If you find yourself thinking "shouldn't we add ghost_writeback_hii?" — NO. */

/* ============================================================================
 * Tiny-N surgical refactor (2026-05-17): HII_heating_singledomain now dispatches
 * between two candidate-list providers based on global source count, then funnels
 * every source through one greedy-ionization helper (SSOT for the per-source
 * physics — RHII expansion, per-iter radius filter, do_the_local_ionization).
 *
 * Why this is NOT a Spec port onto the runner template:
 *   - The per-source body is serial-greedy: later sources observe DelayTimeHII /
 *     InternalEnergy set by earlier sources within the same step. The runner
 *     template's parallel-for kernel shape cannot preserve this ordering.
 *   - Singledomain semantic: ghosts are filtered out post-NL build. No ghost
 *     writeback. The runner contract assumes per-pair work into accumulators +
 *     writeback — wrong shape here.
 *
 * Why two providers:
 *   - On tiny-N steps with 1–2 ionizing sources, the GPU-NL path's unconditional
 *     gizmo_density_prep_ghosts + gpu_particles_arena_acquire(num_all,...) +
 *     gpu_ngb_list_build pay O(Ntot) for O(num_active) work — violates the
 *     "never touch globals on tiny-N path" directive.
 *   - hii_local_path uses mode_b_local_neighbor_walk (tree walk on the existing
 *     Nodes[]) per source: zero arena acquire, zero ghost import.
 *   - hii_gpu_path is the existing GPU-NL machinery, unchanged in this commit.
 *     Threshold dispatch picks per-step based on gizmo_nlr_modeb_threshold_sum_for
 *     ("hii", default 256), overridable from the parameterfile via
 *     NeighborLoopModeBThresholdSum.
 *
 * Tree-validity invariant for hii_local_path (verified 2026-05-17): every step
 * driver branch in core/run.cc:185-192 produces a valid Nodes[] for this step
 * (domain_decomp / domain_decomp_treerebuild / force_update_tree). Then
 * core/accel.cc:75-82 runs density()/ags_density()/force_update_hmax() before
 * compute_stellar_feedback at accel.cc:102 → HII_heating_singledomain. No
 * merge_split occurs between tree-build and HII. The local walker reads
 * Nodes[] which is fresh + h-refreshed at the HII call site. ========================================================================== */

/* Per-source state staged in the pre-pass and consumed by both candidate-list
 * providers + the greedy helper. Separates "which sources fire this step" from
 * "how do we collect each source's candidate gas list" from "the greedy
 * ionization physics." */
struct HIISourcePrep {
    int    i;            /* source particle index */
    Vec3<double> pos;    /* cached P[i].Pos (avoids HBM C2C re-reads in prep/greedy loops) */
    double rho;          /* cached P[i].DensityAroundParticle */
    double h_i;          /* cached P[i].KernelRadius */
    double dt;           /* per-source physical timestep */
    double mionizable;   /* gas mass this source can ionize this step */
    double RHII_initial; /* starting Stromgren radius, limited to [0.3 h, RHIIMAX] */
    double RHIIMAX;      /* maximum search radius, limited to [2 h, 10 h] */
    double prandom;      /* the source's one random number: the gate below and the partial-ionization draws */
    double R_for_NL;     /* per-source max search radius (1.26·RHIIMAX, h-clamped) */
};

/* Fills the per-source HII quantities, in the order of the original algorithm: the ionizable mass comes from the
 * unlimited Stromgren radius, the radius is limited afterwards. Draws the source's single random number and
 * returns whether the source can ionize anything of interest this step. */
static int hii_prepare_source(int i, double dt, double stellum, HIISourcePrep& src)
{
    double rho = P[i].DensityAroundParticle, h_i = P[i].KernelRadius;
    double RHII = 4.78e-9 * pow(stellum, 0.333) * pow(rho*All.cf_a3inv*UNIT_DENSITY_IN_CGS, -0.66667);
    RHII /= All.cf_atime * UNIT_LENGTH_IN_CGS;
    double RHIIMAX = 2. * 240.0 * pow(stellum, 0.5) / (All.cf_atime*UNIT_LENGTH_IN_CGS);
    if(RHIIMAX < 2.0*h_i)  RHIIMAX = 2.0*h_i;
    if(RHIIMAX > 10.0*h_i) RHIIMAX = 10.0*h_i;
    double mionizable = VOLUME_NORM_COEFF_FOR_NDIMS * rho * RHII*RHII*RHII;
    double M_ionizing_emitted = (3.05e10 * PROTONMASS_CGS) * stellum * (dt * UNIT_TIME_IN_CGS);
    mionizable = DMIN(mionizable, M_ionizing_emitted/UNIT_MASS_IN_CGS);
    if(RHII > RHIIMAX)   RHII = RHIIMAX;
    if(RHII < 0.3*h_i)   RHII = 0.3*h_i;

    src.i = i; src.pos = P[i].Pos; src.rho = rho; src.h_i = h_i; src.dt = dt;
    src.mionizable = mionizable; src.RHII_initial = RHII; src.RHIIMAX = RHIIMAX;
    static constexpr uint64_t HII_SOURCE_RNG_SALT = gizmo_loop_rng_salt("hii_region_source");
    src.prandom = particle_random_number(i, HII_SOURCE_RNG_SALT, (uint64_t)All.Ti_Current, 0);
    src.R_for_NL = 1.26 * RHIIMAX; /* covers the full RHII expansion */
    if(src.R_for_NL < 0.5*h_i) src.R_for_NL = 0.5*h_i;
    return (src.prandom < 5.0*mionizable/P[i].Mass); /* above this the source cannot ionize anything of interest */
}

/* Output counters. Filled by the pre-pass (census fields) + the greedy helper
 * (ionization fields). Top-level MPI_Reduce reads this. */
struct HIIStats {
    double total_N_ionizing_part;
    double total_Ndot_ionizing;
    double total_m_ionized;
    double total_N_ionized;
    double avg_RHII;
};

struct HIIGreedyScratch {
    std::vector<int> ngb;
    std::unordered_set<int> *ionized = nullptr;
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
    std::vector<std::pair<double, int>> dens;
#endif
};

namespace {
struct HIIHostCandidateMirror {
    struct Slot {
        uint32_t epoch;
        int index;
        int offset;
    };
    std::vector<Slot> table;
    std::vector<int> indices;
    uint32_t epoch = 0;
    HIIHostCandData *data = nullptr;

    size_t lookup(int j) const
    {
        const size_t mask = table.size() - 1;
        size_t h = ((uint32_t)j * 2654435761u) & mask;
        while(table[h].epoch == epoch && table[h].index != j) {h = (h + 1) & mask;}
        return h;
    }

    HIIHostCandData& at(int j) const {return data[table[lookup(j)].offset];}

    bool build(const std::vector<std::vector<int>>& rows, int local_count)
    {
        constexpr size_t max_pairs = 1u << 20;
        data = nullptr;
        size_t pairs = 0;
        for(const auto& row : rows) {
            if(row.size() > max_pairs - pairs) {return false;}
            pairs += row.size();
        }
        if(pairs < 64 || local_count <= 0) {return false;}

        const size_t max_unique = std::min(pairs, (size_t)local_count);
        size_t capacity = 16;
        while(capacity < 2 * max_unique) {capacity <<= 1;}
        try {
            if(capacity > table.size()) {
                table.assign(capacity, Slot{});
                epoch = 1;
            } else if(++epoch == 0) {
                for(auto& slot : table) {slot.epoch = 0;}
                epoch = 1;
            }
            indices.clear();
            for(const auto& row : rows) {
                for(int j : row) {
                    if(j < 0 || j >= local_count) {return false;}
                    Slot& slot = table[lookup(j)];
                    if(slot.epoch != epoch) {
                        slot = {epoch, j, (int)indices.size()};
                        indices.push_back(j);
                    }
                }
            }
        } catch(const std::bad_alloc &) {return false;}
        data = gpu_ngb_gather_hii_host_candidates(indices.data(), (int)indices.size());
        return data != nullptr;
    }
};

HIIHostCandidateMirror hii_host_mirror;

#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
/* Keep the original int array and qsort comparator semantics for density ties. */
int hii_compare_mirrored_densities(const void *a, const void *b)
{
    const double x = hii_host_mirror.at(*static_cast<const int *>(a)).Density;
    const double y = hii_host_mirror.at(*static_cast<const int *>(b)).Density;
    if(x < y) {return -1;}
    if(x > y) {return 1;}
    return 0;
}
#endif

bool hii_candidate_eligible(int j, double uion, const HIIHostCandData *entry)
{
    if(!entry) {return hii_cell_is_eligible_and_un_ionized_impl(j, uion, P, CellP);}
    return entry->Type == 0 && hii_candidate_is_eligible(uion, *entry, *entry, entry->Mass);
}
}

static int hii_ionize_cell(int target, double dt, int source, HIIHostCandData *entry);

struct HIIPreparedCand {
    double r2;
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
    double rho;
#endif
    int j;
};

#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
template<typename Cand>
static bool hii_sort_unique_density(Cand *begin, Cand *end)
{
    std::sort(begin, end, [](const Cand& a, const Cand& b) {return a.rho < b.rho;});
    return std::adjacent_find(begin, end, [](const Cand& a, const Cand& b) {return a.rho == b.rho;}) == end;
}
#endif

struct HIIPreparedSpan {
    int    tid;
    size_t off;
    int    count;
    int    valid; /* 1 when cands are pre-filtered (and uniquely density-sorted if FIRE>2); 0 falls back to raw hii_greedy_ionize_source */
};

/* Parallel-safe candidate preparation for one source: appends surviving cells into the
 * calling thread's flat HIIPreparedCand arena (zero per-source heap churn), pre-filters
 * cells already ineligible before the serial greedy sweep (ionization is monotonic, so cells
 * excluded here can never become eligible later), computes periodic r2 once,
 * and under FIRE>2 sorts by CellP[j].Density only when all densities are finite
 * and strictly distinct (so every R_search subset has a unique ascending order
 * matching per-iteration sorting). Any non-finite density or equal-density tie
 * sets span.valid = 0 so the serial pass executes hii_greedy_ionize_source on
 * the raw candidate slice (preserving exact stop-7745 R_search scope and qsort
 * tie order). */
static void hii_prepare_source_cands_flat(const HIISourcePrep& src,
                                          const int *raw_cands, int num_cand,
                                          int local_count, double uion,
                                          int tid,
                                          std::vector<HIIPreparedCand>& arena,
                                          HIIPreparedSpan& span,
                                          const HIIHostCandidateMirror *mirror = nullptr)
{
    span.tid = tid;
    span.off = arena.size();
    span.count = 0;
    span.valid = 0;
    if(num_cand <= 0) {
        span.valid = 1;
        return;
    }
    const Vec3<double> pos = src.pos;
    const double R_for_NL_2 = src.R_for_NL * src.R_for_NL;
    const size_t base_off = arena.size();
    try {
        for(int nn = 0; nn < num_cand; nn++) {
            const int j = raw_cands[nn];
            if(j < 0 || j >= local_count) {continue;}
            const auto *entry = mirror ? &mirror->at(j) : nullptr;
            if((entry ? entry->Type : P[j].Type) != 0 || (entry ? entry->Mass : P[j].Mass) <= 0) {continue;}
            Vec3<double> dr = pos - (entry ? entry->Pos : P[j].Pos); nearest_xyz(dr, 1);
            const double r2 = hii_distance_squared(dr);
            if(r2 > R_for_NL_2) {continue;}
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
            /* Check density finiteness before eligibility filtering so any NaN gas cell
             * within R_for_NL falls back to the raw path (preserving exact stop-7745 scope). */
            const double dj = entry ? entry->Density : CellP[j].Density;
            if(!isfinite(dj)) {
                arena.resize(base_off);
                span.valid = 0;
                return;
            }
#endif
            if(!hii_candidate_eligible(j, uion, entry)) {continue;}
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
            arena.push_back({r2, dj, j});
#else
            arena.push_back({r2, j});
#endif
        }
        const size_t n = arena.size() - base_off;
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
        if(n > 1 && !hii_sort_unique_density(arena.data() + base_off, arena.data() + arena.size())) {
            arena.resize(base_off);
            return;
        }
#endif
        span.off = base_off;
        span.count = (int)n;
        span.valid = 1;
    } catch(const std::bad_alloc &) {
        arena.resize(base_off);
        span.valid = 0;
    }
}

/* Compact and order each transferred row in place in host DRAM. The original
 * CSR remains available if a tie requires the legacy per-iteration sort. */
static int hii_prepare_source_cands_flat(const HIISourcePrep& src, gpu_hii_cand_t *row, int count)
{
    const double rmax2 = src.R_for_NL * src.R_for_NL;
    int kept = 0;
    for(int k = 0; k < count; ++k) {
        if(row[k].r2 <= rmax2) {
            if(k != kept) {row[kept] = row[k];}
            ++kept;
        }
    }
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
    if(kept > 1 && !hii_sort_unique_density(row, row + kept)) {return -1;}
#endif
    return kept;
}

/* SSOT for per-source greedy ionization. Walks either a pre-filtered/pre-sorted
 * HIIPreparedCand slice (when prepared_count >= 0) or a raw candidate slice,
 * running the exact same RHII-expansion do/while, eligibility re-check, ionization,
 * nearest-cell backstop, and stats accumulation in one implementation. */
template<typename PreparedCand = HIIPreparedCand>
static int hii_greedy_ionize_source(const HIISourcePrep& src,
                                    const int *candidates, int num_cand,
                                    double uion,
                                    HIIGreedyScratch& scratch,
                                    HIIStats& s,
                                    const PreparedCand *prepared_cands = nullptr,
                                    int prepared_count = -1,
                                    const HIIHostCandidateMirror *mirror = nullptr)
{
    constexpr bool packed = std::is_same<PreparedCand, gpu_hii_cand_t>::value;
    const int MAX_N_ITERATIONS_HIIFB = 5;
    int    i        = src.i;
    double dt       = src.dt;
    Vec3<double> pos = packed ? Vec3<double>{} : src.pos;
    double rho      = src.rho;
    double h_i      = src.h_i;
    const double mionizable = src.mionizable, RHIIMAX = src.RHIIMAX, RHII_initial = src.RHII_initial, prandom = src.prandom;
    double RHII = RHII_initial;

    double mionized = 0.0, mion_actual = 0.0;
    int    jnearest = -1; double rnearest = MAX_REAL_NUMBER;
    int    NITER_HIIFB = 0;

    auto ionize = [&](int j, HIIHostCandData *entry) {
        const int changed = hii_ionize_cell(j, dt, i, entry);
        if(scratch.ionized) {scratch.ionized->insert(j);}
        return changed;
    };

    /* Per-iter filtered candidate buffer (caller-owned scratch, reused across
     * sources within one provider call to avoid per-source allocation churn on
     * the GPU path with many HII sources). */
    const bool has_prepared = (prepared_count >= 0);
    std::vector<int>& ngb_list_touse = scratch.ngb;
    if(!has_prepared && (int)ngb_list_touse.capacity() < num_cand) ngb_list_touse.reserve(num_cand > 0 ? num_cand : 1);

    int more_iters = 1;
    do {
        double RHII_2 = RHII*RHII;
        double R_search = RHII;
        if(h_i > 0.5*R_search) R_search = 0.5*h_i;
        double R_search_2 = R_search * R_search;
        const double r_eff_2 = (R_search_2 < RHII_2) ? R_search_2 : RHII_2;
        jnearest = -1; rnearest = MAX_REAL_NUMBER;
        double nearest_mass = 0., nearest_density = 0., nearest_r2 = 0.;
        int numngb = 0;

        if(has_prepared) {
            numngb = prepared_count;
        } else {
            /* Per-iter radius filter over the provider's candidate slice.
             * Provider guarantees: candidates are local real particle indices
             * (j < num_local; ghosts already filtered upstream). Gas type, positive
             * mass, and per-iter radius are RECHECKED here as defense-in-depth —
             * do not delete these checks even if some provider seems to imply them. */
            ngb_list_touse.resize(num_cand > 0 ? num_cand : 0);
            for(int nn = 0; nn < num_cand; nn++) {
                int j_cand = candidates[nn];
                const auto *entry = mirror ? &mirror->at(j_cand) : nullptr;
                if((entry ? entry->Type : P[j_cand].Type) != 0 || (entry ? entry->Mass : P[j_cand].Mass) <= 0) continue;
                Vec3<double> dpc = pos - (entry ? entry->Pos : P[j_cand].Pos); nearest_xyz(dpc, 1);
                if(hii_distance_squared(dpc) > R_search_2) continue;
                ngb_list_touse[numngb++] = j_cand;
            }

            if(numngb > 0) {
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
                /* Pre-extract CellP[j].Density once per candidate before sorting (avoids O(N log N)
                 * scattered SharedSpace lookups inside qsort's indirect comparator). Check finiteness
                 * first so strict weak ordering holds for every entry; if any equal densities occur or
                 * scratch allocation fails, fall back to qsort on the untouched candidate list so
                 * equal-density tie ordering matches the platform qsort exactly. */
                int bad_density = 0;
                int sorted_fast = 0;
                try {
                    scratch.dens.resize((size_t) numngb);
                    for(int n = 0; n < numngb; n++) {
                        const int j = ngb_list_touse[n];
                        const double dj = mirror ? mirror->at(j).Density : CellP[j].Density;
                        if(!isfinite(dj)) {bad_density = 1;}
                        scratch.dens[(size_t) n] = std::make_pair(dj, j);
                    }
                    if(bad_density) {
                        gizmo_request_controlled_stop(7745, "HII feedback: non-finite gas density in candidate list",
                                                      __FILE__, __LINE__, __FUNCTION__);
                        return 0;
                    }
                    std::sort(scratch.dens.begin(), scratch.dens.end(),
                              [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
                                  return a.first < b.first;
                              });
                    int has_tie = 0;
                    for(int n = 1; n < numngb; n++) {
                        if(scratch.dens[(size_t) n].first == scratch.dens[(size_t) (n - 1)].first) {has_tie = 1; break;}
                    }
                    if(!has_tie) {
                        for(int n = 0; n < numngb; n++) {ngb_list_touse[n] = scratch.dens[(size_t) n].second;}
                        sorted_fast = 1;
                    }
                } catch(const std::bad_alloc &) {
                    for(int n = 0; n < numngb; n++) {
                        const int j = ngb_list_touse[n];
                        if(!isfinite((double)(mirror ? mirror->at(j).Density : CellP[j].Density))) {bad_density = 1; break;}
                    }
                    if(bad_density) {
                        gizmo_request_controlled_stop(7745, "HII feedback: non-finite gas density in candidate list",
                                                      __FILE__, __LINE__, __FUNCTION__);
                        return 0;
                    }
                    sorted_fast = 0;
                }
                if(!sorted_fast) {
                    qsort(ngb_list_touse.data(), numngb, sizeof(int),
                          mirror ? hii_compare_mirrored_densities : compare_densities_for_sort);
                }
#endif
            }
        }

        if(numngb > 0) {
            for(int n = 0; n < numngb; n++) {
                if(mionized >= mionizable) break;
                int j;
                double r2;
                HIIHostCandData *entry = nullptr;
                if(has_prepared) {
                    const PreparedCand& c = prepared_cands[n];
                    if(c.r2 > r_eff_2) continue;
                    j = c.j;
                    if constexpr (packed) {
                        if(scratch.ionized->count(j)) {continue;}
                    } else {
                        entry = mirror ? &mirror->at(j) : nullptr;
                        if(!hii_candidate_eligible(j, uion, entry)) {continue;}
                    }
                    r2 = c.r2;
                } else {
                    j = ngb_list_touse[n];
                    entry = mirror ? &mirror->at(j) : nullptr;
                    if(!hii_candidate_eligible(j, uion, entry)) continue;
                    Vec3<double> dr = pos - (entry ? entry->Pos : P[j].Pos); nearest_xyz(dr, 1);
                    r2 = hii_distance_squared(dr);
                    if(r2 > RHII_2) continue;
                }
                double mass, density;
                if constexpr (packed) {
                    mass = prepared_cands[n].mass;
                    density = prepared_cands[n].rho;
                }
                double r = sqrt(r2);
                int already_ionized = 0;
                int do_ionize = 0; double prob = 0;
                if((r <= RHII) && (mionized < mionizable)) {
                    if constexpr (!packed) {
                        mass = entry ? entry->Mass : P[j].Mass;
                        density = entry ? entry->Density : CellP[j].Density;
                    }
                    double m_effective = mass*(density/rho);
                    double m_available = mionizable - mionized;
                    if(m_effective <= m_available) { do_ionize = 1; prob = 1.001; }
                    else { prob = m_available/m_effective; if(prandom < prob) do_ionize = 1; }
                    if(do_ionize == 1) {
                        already_ionized = ionize(j, entry);
                        s.total_N_ionized += 1;
                        mion_actual += mass;
                        s.avg_RHII += mass*r*All.cf_atime*UNIT_LENGTH_IN_KPC;
                    }
                    mionized += prob*m_effective;
                }
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
                if constexpr (!packed) {density = entry ? entry->Density : CellP[j].Density;}
                const double nearest_key = density;
#else
                const double nearest_key = r;
#endif
                if(nearest_key < rnearest && already_ionized == 0) {
                    rnearest = nearest_key;
                    jnearest = j;
                    if constexpr (packed) {
                        nearest_mass = mass;
                        nearest_density = density;
                        nearest_r2 = r2;
                    }
                }
            }
        }

        /* Backstop: ionize jnearest if still photons available. */
        if((mionized < mionizable) && (jnearest >= 0)) {
            int j = jnearest;
            auto *entry = mirror ? &mirror->at(j) : nullptr;
            const double mass = packed ? nearest_mass : (entry ? entry->Mass : P[j].Mass);
            const double density = packed ? nearest_density : (entry ? entry->Density : CellP[j].Density);
            double m_effective = mass*(density/rho);
            double m_available = mionizable - mionized;
            double prob = m_available/m_effective;
            int do_ionize = 0;
            if(prandom < prob) do_ionize = 1;
            if(do_ionize == 1) {
                (void)ionize(j, entry);
                s.total_N_ionized += 1;
                mion_actual += mass;
                double r2;
                if constexpr (packed) {
                    r2 = nearest_r2;
                } else {
                    Vec3<double> dr = pos - (entry ? entry->Pos : P[j].Pos); nearest_xyz(dr, 1); r2 = hii_distance_squared(dr);
                }
                s.avg_RHII += mass*sqrt(r2)*All.cf_atime*UNIT_LENGTH_IN_KPC;
            }
            mionized += prob*m_effective;
        }

        /* RHII expansion (mirrors legacy logic exactly) */
        double RHIImultiplier = 1.10;
        more_iters = 0;
        if(mionized < 0.95*mionizable) {
            if((RHII >= DMAX(30.0*RHII_initial, RHIIMAX)) || (NITER_HIIFB >= MAX_N_ITERATIONS_HIIFB)) {
                mionized = 1.001*mionizable;
            } else {
                if(mionized <= 0) RHIImultiplier = 2.0;
                else {
                    RHIImultiplier = pow(mionized/mionizable, -0.333);
                    if(RHIImultiplier > 5.0)  RHIImultiplier = 5.0;
                    if(RHIImultiplier < 1.26) RHIImultiplier = 1.26;
                }
                RHII *= RHIImultiplier;
                if(RHII > 1.26*RHIIMAX) RHII = 1.26*RHIIMAX;
                more_iters = 1;
            }
        }
        NITER_HIIFB++;
    } while(more_iters && mionized < mionizable);

    if(mion_actual > 0) s.total_m_ionized += mion_actual;
    return 1;
}

/* Large-N path: existing GPU NL machinery (ghost-import + arena acquire +
 * gpu_ngb_list_build over num_all). Structural change funnels the per-source
 * body through hii_greedy_ionize_source; behavior otherwise unchanged.
 * Redundant-ghost-import drop deferred pending periodic-wrap candidate-counter
 * pre-validation. */
static void hii_gpu_path(const std::vector<HIISourcePrep>& src,
                         double uion,
                         HIIStats& s)
{
    const int num_src = (int)src.size();
    if(num_src == 0) {return;}

    /* SINGLEDOMAIN: no ghost import (see file-top NOTE).  The GPU candidate
     * builder searches LOCAL gas only; any ghosts present from an earlier loop
     * lie at [local_count, NumPart) and are excluded by num_all = local_count
     * (and re-checked by the j_cand >= local_count filter below).  No MPI
     * collective here, so no cross-rank deadlock risk.  Particles are already
     * drifted to the current time by density()/force_update before this call
     * (core/accel.cc), so no re-drift is needed (matches hii_local_path). */
    int local_count = ghost_get_num_local();
    int num_all = local_count;   /* singledomain: LOCAL pool only.  ghost_get_num_local()
                                  * already returns NumPart when no ghost pool is present;
                                  * never fall back to a ghost-inclusive count (would
                                  * re-admit ghosts, violating the local-only invariant). */

    /* Build flat index + radius arrays for the GPU NL builder, build the CSR,
     * and run the sequential greedy ionization loop inside one allocation handler
     * so any OOM cleans up acquired CSR/arena state and still reaches the MPI
     * reductions in HII_heating_singledomain(). */
    gpu_neighbor_list_t gnl = {};
    gpu_hii_filtered_cands_t hii_filtered = {};
    struct HiiFilteredGuard {
        gpu_hii_filtered_cands_t *ptr;
        ~HiiFilteredGuard() { gpu_ngb_filter_hii_free(ptr); }
    } hii_filtered_guard{&hii_filtered};
    int used_gpu_filter = 0;
    int arena_acquired = 0;
    try {
        std::vector<int>    src_idx_flat;     src_idx_flat.reserve(num_src);
        std::vector<double> src_radii_flat;   src_radii_flat.reserve(num_src);
        /* hii_fb sources are non-gas (Type 4/5/...) searching the gas-only cached SIDX
         * (gpu_step_sidx_ptr): pass their current positions explicitly, as the radii are. */
        std::vector<double> src_pos_flat;     src_pos_flat.reserve((size_t)num_src * 3);
        for(int aa = 0; aa < num_src; aa++) {
            src_idx_flat.push_back(src[aa].i);
            src_radii_flat.push_back(src[aa].R_for_NL);
            src_pos_flat.push_back((double)P[src[aa].i].Pos[0]);
            src_pos_flat.push_back((double)P[src[aa].i].Pos[1]);
            src_pos_flat.push_back((double)P[src[aa].i].Pos[2]);
        }

        std::vector<int> gnl_neighbors_host;
        if(num_src > 0) {
            gpu_particles_arena_acquire(num_all, P, CellP);
            arena_acquired = 1;
            struct particle_data *P_gpu = gpu_particles_arena_P();
            struct gas_cell_data *CellP_gpu = gpu_particles_arena_CellP();
            gpu_ngb_list_build(P_gpu, num_all,
                               src_idx_flat.data(), num_src,
                               NGB_SEARCH_ONEWAY, 1 /* gas only */,
                               &gnl, gpu_step_sidx_ptr(), 1.0, src_radii_flat.data(), src_pos_flat.data(), "hii_fb");
            /* Filter ineligible/already-ionized gas on device before D2H transfer so
             * host code only copies and walks surviving candidates. Falls back cleanly
             * to raw D2H copy for tiny pair counts or host-only Kokkos builds. */
            /* Tracking an ionized cell is equivalent to the shared eligibility check
             * when the stored delay is positive, including in CHIMES. */
            if(gnl.total_pairs >= 4096 &&
               (gizmo_particle_storage_is_device_resident() || gizmo_gpu_memory_is_host_coherent())) {
                const double delay_cap = 10. / UNIT_TIME_IN_MYR;
                const bool positive_delays = std::all_of(src.begin(), src.end(), [delay_cap](const HIISourcePrep& a) {
                    return (MyFloat)DMIN(a.dt, delay_cap) > 0;
                });
                if(positive_delays) {
                    used_gpu_filter = gpu_ngb_filter_hii_candidates(&gnl, P_gpu, CellP_gpu, local_count,
                                                                    src_pos_flat.data(), src_radii_flat.data(),
                                                                    num_src, uion, &hii_filtered);
                }
            }
        }
        const int64_t *cand_offsets = used_gpu_filter ? hii_filtered.offsets : gnl.offsets;
        int64_t        cand_total   = used_gpu_filter ? hii_filtered.total_cands : gnl.total_pairs;
        if(!used_gpu_filter && cand_total > 0) {
            if(gizmo_controlled_stop_local_reason() != NULL) {
                /* Filter requested a controlled stop on a faulted GPU context; do not issue a new
                 * raw CSR device-to-host copy that could throw before the collective HII reduction. */
                cand_total = 0;
            } else {
                try {
                    gnl_neighbors_host.resize((size_t)gnl.total_pairs);
                    gpu_ngb_copy_neighbors_to_host(&gnl, gnl_neighbors_host.data());
                } catch(const std::exception &) {
                    gizmo_request_controlled_stop(90001021, "hii_gpu_path: raw CSR copy failed",
                                                  __FILE__, __LINE__, __FUNCTION__);
                    cand_total = 0;
                }
            }
        }

        /* Prepare per-source candidates in parallel across OpenMP threads into per-thread
         * flat arenas (avoiding num_src heap allocations), then run the sequential greedy
         * ionization sweep in exact source order. Sources with equal-density ties, non-finite
         * densities, or allocation fallback execute hii_greedy_ionize_source on their raw slice. */
        if(cand_total > 0 && cand_offsets) {
            std::vector<int> cand_buf;
            std::unordered_set<int> ionized;
            HIIGreedyScratch scratch;
            if(used_gpu_filter) {scratch.ionized = &ionized;}
            std::vector<HIIPreparedSpan> prepared;
            std::vector<std::vector<HIIPreparedCand>> thr_arenas;
            int use_prepared = 0;
#ifdef _OPENMP
            const int use_omp_prep = (num_src >= 4) &&
                (gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) cand_total) ||
                 gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) num_src * 8LL));
            const int prep_nthr = use_omp_prep ? std::min(omp_get_max_threads(), num_src) : 1;
#else
            const int use_omp_prep = 0;
            const int prep_nthr = 1;
#endif
            {
                try {
                    prepared.resize((size_t) num_src);
                    if(!used_gpu_filter) {thr_arenas.resize((size_t) prep_nthr);}
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if(use_omp_prep) num_threads(prep_nthr)
#endif
                    for(int aa = 0; aa < num_src; aa++) {
#ifdef _OPENMP
                        const int tid = use_omp_prep ? omp_get_thread_num() : 0;
#else
                        const int tid = 0;
#endif
                        const int64_t nl_start = cand_offsets[aa], nl_end = cand_offsets[aa + 1];
                        const int nl_n = (int) (nl_end - nl_start);
                        auto& span = prepared[(size_t) aa];
                        if(used_gpu_filter) {
                            const signed char st = hii_filtered.row_status ? hii_filtered.row_status[aa] : (signed char)0;
                            if(st > 0) {
                                span.count = nl_n;
                                span.valid = 1;
                            } else if(st < 0) {
                                span.count = -1;
                                span.valid = 0;
                            } else {
                                span.count = hii_prepare_source_cands_flat(src[aa], hii_filtered.cands + nl_start, nl_n);
                                span.valid = span.count >= 0;
                            }
                        } else {
                            hii_prepare_source_cands_flat(src[aa], gnl_neighbors_host.data() + nl_start, nl_n,
                                                          local_count, uion, tid, thr_arenas[(size_t) tid], span);
                        }
                    }
                    use_prepared = 1;
                } catch(const std::bad_alloc &) {
                    prepared.clear();
                    thr_arenas.clear();
                    use_prepared = 0;
                }
            }
            for(int aa = 0; aa < num_src; aa++) {
                if(use_prepared && prepared[(size_t) aa].valid) {
                    const HIIPreparedSpan& sp = prepared[(size_t) aa];
                    if(used_gpu_filter) {
                        const gpu_hii_cand_t *row = hii_filtered.cands + cand_offsets[aa];
                        if(!hii_greedy_ionize_source(src[aa], nullptr, 0, uion, scratch, s, row, sp.count)) {break;}
                    } else {
                        const HIIPreparedCand *row = sp.count > 0 ? thr_arenas[(size_t) sp.tid].data() + sp.off : nullptr;
                        if(!hii_greedy_ionize_source(src[aa], nullptr, 0, uion, scratch, s, row, sp.count)) {break;}
                    }
                    continue;
                }
                /* Supply the untouched CSR row for qsort ties and the legacy non-finite-density
                 * check. Copy the raw CSR only when preparation actually needs that fallback. */
                if(gnl_neighbors_host.empty()) {
                    if(gizmo_controlled_stop_local_reason() != NULL) {break;}
                    try {
                        gnl_neighbors_host.resize((size_t)gnl.total_pairs);
                        gpu_ngb_copy_neighbors_to_host(&gnl, gnl_neighbors_host.data());
                    } catch(const std::exception &) {
                        gizmo_request_controlled_stop(90001021, "hii_gpu_path: fallback raw CSR copy failed",
                                                      __FILE__, __LINE__, __FUNCTION__);
                        break;
                    }
                }
                const int64_t begin = gnl.offsets[aa], end = gnl.offsets[aa + 1];
                cand_buf.clear();
                cand_buf.reserve((size_t)(end - begin));
                for(int64_t k = begin; k < end; ++k) {
                    const int j = gnl_neighbors_host[k];
                    if(j >= 0 && j < local_count) {cand_buf.push_back(j);}
                }
                if(!hii_greedy_ionize_source(src[aa], cand_buf.data(), (int)cand_buf.size(),
                                             uion, scratch, s)) {break;}
            }
        }
    } catch(const std::bad_alloc &) {
        gizmo_request_controlled_stop(7746, "HII feedback: out of memory staging candidates",
                                      __FILE__, __LINE__, __FUNCTION__);
    }

    gpu_ngb_filter_hii_free(&hii_filtered);
    gpu_ngb_list_free(&gnl);
    if(arena_acquired) {gpu_particles_arena_invalidate();}
    /* No ghost import (singledomain) -> nothing to clean up here. */
}

/* Tiny-N path: per-source tree walk on the existing Nodes[] (valid + h-refreshed
 * at this call site — see invariant note above). Touches NO globals beyond the
 * tree itself: no gizmo_density_prep_ghosts, no gpu_particles_arena_acquire,
 * no gpu_ngb_list_build. When multiple sources are active, walks run in parallel
 * across OpenMP threads, drift+filter is deduplicated safely via
 * mode_b_drift_and_filter_candidates_batch, and greedy ionization runs serially
 * in exact source order. */
static void hii_local_path(const std::vector<HIISourcePrep>& src,
                           double uion,
                           HIIStats& s)
{
    const int nsrc = (int)src.size();
    if(nsrc <= 0) {return;}
    const int local_count = ghost_get_num_local();
    HIIGreedyScratch scratch;

#ifdef _OPENMP
    const int prep_nthr = std::min(omp_get_max_threads(), nsrc);
    const int use_parallel_walks = (nsrc > 1) &&
        gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) nsrc * 64LL);
#else
    const int use_parallel_walks = 0;
#endif

    const bool use_host_mirror = gizmo_particle_storage_is_device_resident() &&
                                 gizmo_gpu_memory_is_host_coherent();
    if(use_parallel_walks || use_host_mirror) {
        try {
            std::vector<double> queries_4xN((size_t)nsrc * 4);
            for(int a = 0; a < nsrc; a++) {
                queries_4xN[(size_t)a * 4 + 0] = src[a].pos[0];
                queries_4xN[(size_t)a * 4 + 1] = src[a].pos[1];
                queries_4xN[(size_t)a * 4 + 2] = src[a].pos[2];
                queries_4xN[(size_t)a * 4 + 3] = src[a].R_for_NL;
            }
            std::vector<std::vector<int>> per_src_cands(nsrc);
            int walk_oom = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if(use_parallel_walks) num_threads(prep_nthr)
#endif
            for(int a = 0; a < nsrc; a++) {
                try {
                    mode_b_local_neighbor_walk(&queries_4xN[(size_t)a * 4], queries_4xN[(size_t)a * 4 + 3],
                                               1u << 0, /* gas-only type mask */
                                               MODE_B_SEARCH_ONEWAY,
                                               MODE_B_RADIUS_DEFAULT,
                                               per_src_cands[a]);
                    if(!use_parallel_walks) {
                        /* Keep the serial walk and drift in source order. Ionization
                         * only changes thermal/chemistry fields on current cells. */
                        mode_b_drift_and_filter_candidates(&queries_4xN[(size_t)a * 4],
                                                           queries_4xN[(size_t)a * 4 + 3],
                                                           1u << 0, MODE_B_SEARCH_ONEWAY,
                                                           MODE_B_RADIUS_DEFAULT, 1.0, per_src_cands[a]);
                    }
                } catch(const std::bad_alloc &) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                    walk_oom = 1;
                }
            }
            if(walk_oom) {
                if(!use_parallel_walks) {throw std::bad_alloc();}
                gizmo_request_controlled_stop(7746, "HII feedback: out of memory staging local candidates",
                                              __FILE__, __LINE__, __FUNCTION__);
                return;
            }
            if(use_parallel_walks) {
                mode_b_drift_and_filter_candidates_batch(queries_4xN.data(), nsrc,
                                                         1u << 0, MODE_B_SEARCH_ONEWAY,
                                                         MODE_B_RADIUS_DEFAULT, 1.0, per_src_cands);
            }
            const auto *mirror = use_host_mirror && hii_host_mirror.build(per_src_cands, local_count)
                ? &hii_host_mirror : nullptr;
            std::vector<HIIPreparedSpan> prepared;
            std::vector<std::vector<HIIPreparedCand>> thr_arenas;
            int use_prepared = 0;
            if((use_parallel_walks && nsrc >= 4) || (mirror != nullptr && nsrc >= 1)) {
                try {
                    prepared.resize(nsrc);
#ifdef _OPENMP
                    thr_arenas.resize((size_t)(use_parallel_walks ? prep_nthr : 1));
#else
                    thr_arenas.resize(1);
#endif
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if(use_parallel_walks) num_threads(prep_nthr)
#endif
                    for(int a = 0; a < nsrc; a++) {
#ifdef _OPENMP
                        const int tid = omp_get_thread_num();
#else
                        const int tid = 0;
#endif
                        hii_prepare_source_cands_flat(src[a], per_src_cands[a].data(),
                                                      (int) per_src_cands[a].size(),
                                                      local_count, uion, tid,
                                                      thr_arenas[(size_t) tid], prepared[a], mirror);
                    }
                    use_prepared = 1;
                } catch(const std::bad_alloc &) {
                    prepared.clear();
                    thr_arenas.clear();
                    use_prepared = 0;
                }
            }
            /* Reserve raw-row scratch before the first write so an allocation
             * failure cannot retry sources that have already ionized gas. */
            size_t max_raw_count = 0;
            for(int a = 0; a < nsrc; a++) {
                if(!use_prepared || !prepared[a].valid) {
                    max_raw_count = std::max(max_raw_count, per_src_cands[a].size());
                }
            }
            scratch.ngb.reserve(max_raw_count);
            for(int a = 0; a < nsrc; a++) {
                if(use_prepared && prepared[a].valid) {
                    const HIIPreparedSpan& sp = prepared[a];
                    const HIIPreparedCand *p_ptr = (sp.count > 0) ? (thr_arenas[(size_t) sp.tid].data() + sp.off) : nullptr;
                    if(!hii_greedy_ionize_source(src[a], nullptr, 0, uion, scratch, s, p_ptr, sp.count, mirror)) {return;}
                } else {
                    if(!hii_greedy_ionize_source<HIIPreparedCand>(src[a], per_src_cands[a].data(),
                                                                 (int)per_src_cands[a].size(),
                                                                 uion, scratch, s, nullptr, -1, mirror)) {return;}
                }
            }
            return;
        } catch(const std::bad_alloc &) {
            /* Fall back cleanly to non-batch serial path below if batch vectors fail to allocate. */
        }
    }

    std::vector<int> candidates;
    for(int a = 0; a < nsrc; a++) {
        const double R = src[a].R_for_NL;
        double pos_arr[3] = { src[a].pos[0], src[a].pos[1], src[a].pos[2] };
        try {
            candidates.clear();
            mode_b_local_neighbor_walk(pos_arr, R,
                                       1u << 0,                 /* gas-only type mask */
                                       MODE_B_SEARCH_ONEWAY,
                                       MODE_B_RADIUS_DEFAULT,
                                       candidates);
            mode_b_drift_and_filter_candidates(pos_arr, R, 1u << 0, MODE_B_SEARCH_ONEWAY,
                                               MODE_B_RADIUS_DEFAULT, 1.0, candidates);
            if(!hii_greedy_ionize_source(src[a], candidates.data(), (int)candidates.size(),
                                         uion, scratch, s)) {return;}
        } catch(const std::bad_alloc &) {
            gizmo_request_controlled_stop(7746, "HII feedback: out of memory staging local candidates",
                                          __FILE__, __LINE__, __FUNCTION__);
            return;
        }
    }
}

void HII_heating_singledomain(void)    /* this version of the HII routine only communicates with particles on the same processor */
{
#ifdef RT_CHEM_PHOTOION
    return; // the work here is done in the actual RT routines if this switch is enabled //
#endif
    if(All.HIIRegion_fLum_Coupled<=0) {return;}
    if(All.Time<=0) {return;}
    PRINT_STATUS("Local HII-Region photo-heating/ionization calculation");
    double uion = HIIRegion_Temp / (MEAN_MOLECULAR_WEIGHT_IONIZED * (GAMMA_DEFAULT-1.) * U_TO_TEMP_UNITS); /* assume fully-ionized gas with gamma=5/3 */

    HIIStats stats = {};
    std::vector<HIISourcePrep> src;

    /* Pre-pass: identify candidate sources, accumulate census diagnostics for
     * ALL ionizing candidates (preserves total_N_ionizing_part semantics as a
     * source-population census, not a stochastic sample count), keep the
     * sources that pass the prandom<5*mionizable/Mass gate, and stage their
     * quantities (hii_prepare_source) for the provider + helper. Parallelized
     * across OpenMP threads with per-thread buffers merged in deterministic
     * thread order so source ordering and census sums are reproducible. */
    try {
        const size_t n_act = ActiveParticleList.size();
        const int *act_data = ActiveParticleList.data();
        int shadow_n = 0;
        const HostWalkShadowParticle *walk_shadow = host_walk_shadow_ptr(&shadow_n);
        const int comoving_on = All.ComovingIntegrationOn;
        auto hii_type_eligible = [&](int ip) -> bool {
            const int tp = (walk_shadow && ip >= 0 && ip < shadow_n) ? (int)walk_shadow[ip].Type : (int)P[ip].Type;
#ifdef SINK_HII_HEATING
            return (tp == 5) || is_galsf_stellar_candidate_type(tp, comoving_on);
#else
            return is_galsf_stellar_candidate_type(tp, comoving_on);
#endif
        };
#ifdef _OPENMP
        const int use_omp_pre = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n_act);
#else
        const int use_omp_pre = 0;
#endif
        if(use_omp_pre) {
#ifdef _OPENMP
            const int nthr = omp_get_max_threads();
#else
            const int nthr = 1;
#endif
            std::vector<std::vector<HIISourcePrep>> t_src((size_t) nthr);
            std::vector<double> t_N_ion((size_t) nthr, 0.0);
            std::vector<double> t_Ndot((size_t) nthr, 0.0);
            int pre_oom = 0;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthr) reduction(|:pre_oom)
#endif
            {
#ifdef _OPENMP
                const int tid = omp_get_thread_num();
#else
                const int tid = 0;
#endif
                std::vector<HIISourcePrep>& lsrc = t_src[(size_t) tid];
                double l_N = 0.0, l_Ndot = 0.0;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                for(size_t k = 0; k < n_act; k++) {
                    const int ip = act_data[k];
                    if(!hii_type_eligible(ip)) continue;
                    if(P[ip].Mass <= 0 || !isfinite(P[ip].Mass)) continue;
                    double dt_i = get_particle_feedback_timestep_in_physical(ip, P);
#ifdef SINK_INTERACT_ON_GAS_TIMESTEP
                    if(P[ip].Type == 5) dt_i = P[ip].dt_since_last_gas_search;
#endif
                    if(dt_i <= 0) continue;
                    double stellum_i = All.HIIRegion_fLum_Coupled * particle_ionizing_luminosity_in_cgs(ip);
#ifdef CHIMES_HII_REGIONS
                    stellum_i = chimes_ion_luminosity(evaluate_stellar_age_Gyr(ip)*1000., P[ip].Mass*UNIT_MASS_IN_SOLAR) * 4.68e-11;
#endif
                    if(stellum_i <= 0) continue;
                    if(P[ip].KernelRadius <= 0 || P[ip].DensityAroundParticle <= 0) continue;

                    l_N    += 1.0;
                    l_Ndot += stellum_i * (3.05e10/HYDROGEN_MASSFRAC);

                    HIISourcePrep pp;
                    if(!hii_prepare_source(ip, dt_i, stellum_i, pp)) continue;
                    try {
                        lsrc.push_back(pp);
                    } catch(const std::bad_alloc &) {
                        pre_oom = 1;
                    }
                }
                t_N_ion[(size_t) tid] = l_N;
                t_Ndot[(size_t) tid]  = l_Ndot;
            }
            if(pre_oom) {throw std::bad_alloc();}
            size_t total_src = 0;
            for(int t = 0; t < nthr; t++) {
                stats.total_N_ionizing_part += t_N_ion[(size_t) t];
                stats.total_Ndot_ionizing   += t_Ndot[(size_t) t];
                total_src += t_src[(size_t) t].size();
            }
            if(total_src > 0) {
                src.reserve(total_src);
                for(int t = 0; t < nthr; t++) {
                    src.insert(src.end(), t_src[(size_t) t].begin(), t_src[(size_t) t].end());
                }
            }
        } else {
            for(size_t k = 0; k < n_act; k++) {
                const int ip = act_data[k];
                if(!hii_type_eligible(ip)) continue;
                if(P[ip].Mass <= 0 || !isfinite(P[ip].Mass)) continue;
                double dt_i = get_particle_feedback_timestep_in_physical(ip, P);
#ifdef SINK_INTERACT_ON_GAS_TIMESTEP
                if(P[ip].Type == 5) dt_i = P[ip].dt_since_last_gas_search;
#endif
                if(dt_i <= 0) continue;
                double stellum_i = All.HIIRegion_fLum_Coupled * particle_ionizing_luminosity_in_cgs(ip);
#ifdef CHIMES_HII_REGIONS
                stellum_i = chimes_ion_luminosity(evaluate_stellar_age_Gyr(ip)*1000., P[ip].Mass*UNIT_MASS_IN_SOLAR) * 4.68e-11;
#endif
                if(stellum_i <= 0) continue;
                if(P[ip].KernelRadius <= 0 || P[ip].DensityAroundParticle <= 0) continue;

                /* Census diagnostics for ALL ionizing candidates (before stochastic gate). */
                stats.total_N_ionizing_part += 1;
                stats.total_Ndot_ionizing   += stellum_i * (3.05e10/HYDROGEN_MASSFRAC);

                /* Sources that cannot ionize anything of interest contribute no work; their quantities and their one
                 * random number are carried to the ionization step, which uses them unchanged. */
                HIISourcePrep pp;
                if(!hii_prepare_source(ip, dt_i, stellum_i, pp)) continue;
                src.push_back(pp);
            }
        }
    } catch(const std::bad_alloc &) {
        src.clear();
        gizmo_request_controlled_stop(7746, "HII feedback: out of memory staging source list",
                                      __FILE__, __LINE__, __FUNCTION__);
    }

    /* Collective dispatch + pre-work census in one Allreduce: all ranks agree
     * on global_num_src (exact in IEEE-754 double up to 2^53), and on quiet
     * steps with zero firing sources the post-work diagnostic Reduce is skipped
     * because total_m_ionized / total_N_ionized / avg_RHII are identically 0. */
    const double loc_pre[3] = {(double)src.size(), stats.total_N_ionizing_part, stats.total_Ndot_ionizing};
    double glob_pre[3] = {0.0, 0.0, 0.0};
    MPI_Allreduce(loc_pre, glob_pre, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    const long long global_num_src = (long long)glob_pre[0];

    double totMPI_N_ionizing_part = glob_pre[1], totMPI_Ndot_ionizing = glob_pre[2];
    double totMPI_m_ionized = 0.0, totMPI_N_ionized = 0.0, totMPI_avg_RHII = 0.0;
    if(global_num_src > 0) {
        int threshold = gizmo_nlr_modeb_threshold_sum_for("hii", /*spec_default=*/256);
        if(!src.empty()) {
            const double t_hii_adapt0 = my_second();
            if(global_num_src <= threshold) {
                hii_local_path(src, uion, stats);
            } else {
                hii_gpu_path(src, uion, stats);
            }
            gizmo_particle_storage_note_consumer_time(0, timediff(t_hii_adapt0, my_second()));
        }
        double loc_post[3] = {stats.total_m_ionized, stats.total_N_ionized, stats.avg_RHII};
        double glob_post[3] = {0.0, 0.0, 0.0};
        MPI_Reduce(loc_post, glob_post, 3, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        totMPI_m_ionized = glob_post[0];
        totMPI_N_ionized = glob_post[1];
        totMPI_avg_RHII  = glob_post[2];
    }

    if(ThisTask == 0)
    {
        if(totMPI_N_ionizing_part>0)
        {
            if(totMPI_m_ionized>0) {totMPI_avg_RHII /= totMPI_m_ionized;}
            PRINT_STATUS(" ..Nsources=%g with dN/dt=%g/s ionized N=%g (M=%g sol) cells in <R_HII>=%g kpc",totMPI_N_ionizing_part,totMPI_Ndot_ionizing,totMPI_N_ionized,totMPI_m_ionized*UNIT_MASS_IN_SOLAR,totMPI_avg_RHII);
            fprintf(FdHIIHeating,"%.16g %g %g %g %g %g \n",All.Time,totMPI_N_ionizing_part,totMPI_Ndot_ionizing,totMPI_N_ionized,totMPI_m_ionized*UNIT_MASS_IN_SOLAR,totMPI_avg_RHII);
        }
        if(All.HighestActiveTimeBin == All.HighestOccupiedTimeBin) {fflush(FdHIIHeating);}
    } // ThisTask == 0
    cpu_charge(CPU_HIIHEATING, measure_time());
} // void HII_heating_singledomain(void)



static int hii_ionize_cell(int target, double dt, int source, HIIHostCandData *entry)
{
#if defined(CHIMES_HII_REGIONS) // set a number of chimes-specific quantities here //
    int k,age_bin=0; double stellar_age_myr=1000.*evaluate_stellar_age_Gyr(source), log_age_Myr=log10(stellar_age_myr); // determine stellar age bin
    if(log_age_Myr<CHIMES_LOCAL_UV_AGE_LOW) {age_bin=0;} else if(log_age_Myr < CHIMES_LOCAL_UV_AGE_MID) {age_bin = (int) floor(((log_age_Myr - CHIMES_LOCAL_UV_AGE_LOW) / CHIMES_LOCAL_UV_DELTA_AGE_LOW) + 1);}
    else {age_bin = (int) floor((((log_age_Myr - CHIMES_LOCAL_UV_AGE_MID) / CHIMES_LOCAL_UV_DELTA_AGE_HI) + ((CHIMES_LOCAL_UV_AGE_MID - CHIMES_LOCAL_UV_AGE_LOW) / CHIMES_LOCAL_UV_DELTA_AGE_LOW)) + 1); if(age_bin > CHIMES_LOCAL_UV_NBINS - 1) {age_bin = CHIMES_LOCAL_UV_NBINS - 1;}}
    // reset all of the HII-region chimes quantities to null
    for(k=0;k<CHIMES_LOCAL_UV_NBINS;k++) {CellP[target].Chimes_fluxPhotIon_HII[k]=0; CellP[target].Chimes_G0_HII[k]=0;}
    // set the quantities desired for this age bin specifically: need a softened radius, for use here //
    double stellar_mass=P[source].Mass*UNIT_MASS_IN_SOLAR; Vec3<double> dp = P[source].Pos - (entry ? entry->Pos : P[target].Pos);
    nearest_xyz(dp); dp *= All.cf_atime*UNIT_LENGTH_IN_CGS; double r2 = dp.norm_sq(); // separation in cgs
    double eps_cgs=KERNEL_FAC_FROM_FORCESOFT_TO_PLUMMER*ForceSoftening_KernelRadius(source)*All.cf_atime*UNIT_LENGTH_IN_CGS; // plummer equivalent softening
    r2+=eps_cgs*eps_cgs; // gravitational Softening (cgs units)
    CellP[target].Chimes_fluxPhotIon_HII[age_bin] = (1.0 - All.Chimes_f_esc_ion) * chimes_ion_luminosity(stellar_age_myr, stellar_mass) / r2; // cgs flux of H-ionising photons per second seen by the star particle
    CellP[target].Chimes_G0_HII[age_bin] = (1.0 - All.Chimes_f_esc_G0) * chimes_G0_luminosity(stellar_age_myr, stellar_mass) / r2; // cgs flux in the 6-13.6 eV band

#else

#if (GALSF_FB_FIRE_STELLAREVOLUTION <= 2) 
    const auto u_final = static_cast<decltype(CellP[target].InternalEnergy)>(DMAX((entry ? entry->InternalEnergy : CellP[target].InternalEnergy), HIIRegion_Temp / (MEAN_MOLECULAR_WEIGHT_IONIZED * (GAMMA_DEFAULT-1.) * U_TO_TEMP_UNITS))); /* assume fully-ionized gas with gamma=5/3 */
    CellP[target].InternalEnergy = u_final;
    CellP[target].InternalEnergyPred = u_final; /* full reset of the internal energy */
#else
    double delta_U_of_ionization = (20.-13.6) * ((ELECTRONVOLT_IN_ERGS / PROTONMASS_CGS) / UNIT_SPECEGY_IN_CGS) * (1.-DMAX(0.,DMIN(1.,(entry ? entry->Ne : CellP[target].Ne)/1.5))); /* energy injected per unit mass, in code units, by ionization, assuming each atom absorbs, and mean energy of absorbed photons is given by x=18 eV here (-13.6 for energy of ionization) */
    double Theat_star = 1.38 * 3.2, Z_sol = 1.; // typical IMF-averaged temp of ionizing star=32,000 K, with effective ionization temperature parameter psi=1.38 (temp of ionized e's in units of stellar temp). Then metallicity in solar units.
#ifdef METALS
    Z_sol = P[target].Metallicity[0]/All.SolarAbundances[0]; // set metallicity
#if defined(GALSF_ISMDUSTCHEM_MODEL) 
    Z_sol = (P[target].Metallicity[4]-CellP[target].ISMDustChem_Dust_Metal[4])/All.SolarAbundances[4]; // cooling for HII equilibrium depends predominantly on gas-phase O so need to account for any locked up in dust
#endif
#endif
    double t4_eqm = DMIN( 1.5*Theat_star , 3.85/DMAX(log(DMAX(390.*Z_sol/Theat_star,1.001)),0.01) ); // equilibrium H2 region temperature in 1e4 K: 1.5*Theat = eqm temp for pure-H region, while second expression assumes eqm cooling with O+C, etc, but breaks down at low-Z when metals don't dominate cooling.
    double u_eqm = (t4_eqm * HIIRegion_Temp) / (MEAN_MOLECULAR_WEIGHT_IONIZED * (GAMMA_DEFAULT-1.) * U_TO_TEMP_UNITS); // converted to specific internal energy, assuming full ionization
    double u_post_ion_no_cooling = (entry ? entry->InternalEnergy : CellP[target].InternalEnergy) + delta_U_of_ionization; // energy after ionization, before any cooling
    double u_final = DMIN( u_post_ion_no_cooling , u_eqm ); // don't heat to higher temperature than intial energy of ionization allows
    CellP[target].InternalEnergy = u_final; CellP[target].InternalEnergyPred = u_final; /* add it */
    /* assign typical strong HII region flux + enough flux to maintain cell fully-ionized, regardless (x'safety-factor'): note this is repeated in the 'self-shield' routine but has to be in both because otherwise this wont appear on the first timestep after which a gas cell is flagged as ionized by this subroutine */
    double n1000 = (entry ? entry->Density : CellP[target].Density)*All.cf_a3inv*UNIT_DENSITY_IN_NHCGS / 1000.; // density in 1000 cm^-3
    double flux_compactHII = DMAX(0.85*pow(n1000,1./3.) , 1) * 2.6e5*n1000; // set to typical value in HII region or minimum needed to maintain f_neutral < 1e-5-ish, whichever is larger
    CellP[target].Rad_Flux_UV += flux_compactHII; CellP[target].Rad_Flux_EUV += flux_compactHII;
#endif
    const auto ne = static_cast<decltype(CellP[target].Ne)>(1.0 + 2.0*yhelium(target, P));
    CellP[target].Ne = ne; /* set the cell to fully ionized */
    if(entry) {
        entry->InternalEnergy = entry->InternalEnergyPred = u_final;
#if (GALSF_FB_FIRE_STELLAREVOLUTION > 2)
        entry->Ne = ne;
#endif
    }

#endif

    const auto delay = static_cast<decltype(CellP[target].DelayTimeHII)>(DMIN(dt, 10./UNIT_TIME_IN_MYR));
    CellP[target].DelayTimeHII = delay; /* tell the code to flag this in the cooling subroutine */
    if(entry) {entry->DelayTimeHII = delay;}
    return 1;
}

int do_the_local_ionization(int target, double dt, int source)
{
    return hii_ionize_cell(target, dt, source, nullptr);
}

#endif
