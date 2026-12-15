#include <algorithm>
#include <atomic>
#include <math.h>
#include <new>
#include <vector>

#include "../../declarations/allvars.h"
#include "../../core/proto.h"
#include "../../mesh/kernel.h"
#include "../../mesh/neighbor_list.h"
#include "../fof.h"
#include "../group_search.h"
#include "subfind.h"

#ifdef SUBFIND

struct subfind_modern_ngb_t
{
  double r2;
  int index;
};

static int subfind_modern_ngb_r2_less(const subfind_modern_ngb_t &a, const subfind_modern_ngb_t &b)
{
  if(a.r2 < b.r2) return 1;
  if(a.r2 > b.r2) return 0;
  return a.index < b.index;
}

#ifdef FOF_DENSITY_SPLIT_TYPES
/* The collective halo searches use every group member. */
static constexpr int subfind_link_mask = 63;
#else
static constexpr int subfind_link_mask = FOF_PRIMARY_LINK_TYPES;
#endif

static double subfind_modern_max_radius(const std::vector<int> &indices)
{
  double max_radius = 0;
  for(size_t a = 0; a < indices.size(); a++)
    if(P[indices[a]].DM_KernelRadius > max_radius)
      max_radius = P[indices[a]].DM_KernelRadius;
  return max_radius;
}

static void subfind_modern_select_neighbors(const group_search_import_pool_t &pool, const neighbor_list_t &nl,
                                            int row, int source, int group_filter, int max_count,
                                            std::vector<subfind_modern_ngb_t> &selected)
{
  selected.clear();
  for(int64_t n = nl.offsets[row]; n < nl.offsets[row + 1]; n++)
    {
      const int j = nl.neighbors[n];
      if(group_filter >= 0 && pool.particles[j].GrNr != group_filter) continue;
      selected.push_back({group_search_distance2_particles(pool.particles[source], pool.particles[j]), j});
    }
  if(max_count > 0 && selected.size() > (size_t)max_count)
    {
      std::nth_element(selected.begin(), selected.begin() + max_count, selected.end(), subfind_modern_ngb_r2_less);
      selected.resize(max_count);
    }
  std::sort(selected.begin(), selected.end(), subfind_modern_ngb_r2_less);
}

void subfind_density_modern(int j_in, int supply_mask)
{
#ifdef FOF_DENSITY_SPLIT_TYPES
  const bool cross_species = j_in < 0;
  const int target_mask = 1 << (cross_species ? -j_in - 1 : j_in);
  const int neighbor_mask = supply_mask;
#else
  const bool cross_species = false;
  const int target_mask = FOF_PRIMARY_LINK_TYPES;
  const int neighbor_mask = FOF_PRIMARY_LINK_TYPES;
#endif
  auto keep_target = [&](long i) {return P[i].Mass > 0 && ((1 << P[i].Type) & target_mask);};
  GizmoOrderedSelection selection;
  std::vector<int> active(selection.count(NumPart, HOST_THREAD_BOOKKEEPING, keep_target)), next_active;
  selection.fill(keep_target, [&](long i, long slot) {active[slot] = i; return 0;});

  long long tot_supply = 0;
  for(int i = 0; i < NumPart; i++)
    if(P[i].Mass > 0 && ((1 << P[i].Type) & neighbor_mask)) tot_supply++;
  if(NTask > 1) MPI_Allreduce(MPI_IN_PLACE, &tot_supply, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  const int target_ngb = (tot_supply < (long long)All.DesLinkNgb) ? (int)tot_supply : All.DesLinkNgb;
  if(!cross_species && target_ngb <= 0) return;

  double max_supply_h = 0;
#ifdef FOF_DENSITY_SPLIT_TYPES
  if(cross_species)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NumPart)) reduction(max:max_supply_h)
#endif
      for(int i = 0; i < NumPart; i++)
        if(P[i].Mass > 0 && ((1 << P[i].Type) & neighbor_mask))
          max_supply_h = std::max(max_supply_h, P[i].DM_KernelRadius);
      if(max_supply_h > 0) max_supply_h = nextafter(max_supply_h, INFINITY);
    }
#endif

  std::vector<MyFloat> left(cross_species ? 0 : NumPart, 0), right(left.size(), 0);
  std::vector<unsigned char> todo(active.size(), 0);
  std::vector<double> radii(active.size(), 0.0);
  std::vector<std::vector<subfind_modern_ngb_t>> scratch(gizmo_host_thread_count());
  group_search_cached_pool_t cache;
  long long ntot = 0;
  int iter = 0;
  do
    {
      const long long n_active = (long long)active.size();
      double max_radius = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_active)) reduction(max:max_radius)
#endif
      for(long long a = 0; a < n_active; a++)
        {
          double h = P[active[a]].DM_KernelRadius;
          /* The historical cross-species pair count includes the boundary
           * at max(h_i, h_j). The density uses only r < h_j. */
          radii[a] = cross_species ? nextafter(h, INFINITY) : h;
          max_radius = std::max(max_radius, radii[a]);
        }
      cache.ensure_radius(target_mask, neighbor_mask, std::max(max_radius, max_supply_h));
      if(cross_species)
        {
          /* The symmetric GPU walk reads KernelRadius. This is a private,
           * single-pass snapshot, so it can carry each supplier's DM reach. */
          const long long n_pool = (long long)cache.pool.particles.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, n_pool))
#endif
          for(long long p = 0; p < n_pool; p++)
            {
              auto &pj = cache.pool.particles[p];
              if((1 << pj.Type) & neighbor_mask) pj.KernelRadius = nextafter(pj.DM_KernelRadius, INFINITY);
            }
        }

      std::atomic<bool> scratch_oom{false};
      const int search_mode = cross_species ? NGB_SEARCH_SYMMETRIC : NGB_SEARCH_ONEWAY;
      const long long batch_cap = 16384;
      for(long long b0 = 0; b0 < n_active && !scratch_oom.load(std::memory_order_relaxed);)
        {
          long long pair_bound = (long long)(FreeBytes / 64);
          if(pair_bound > 32000000LL) pair_bound = 32000000LL;
          if(pair_bound < 1) pair_bound = 1;
          int na = (int)std::min(batch_cap, n_active - b0);
          int fit = na;
          neighbor_list_t nl{};
          group_search_build_cross_type_nl(cache.pool.particles, active.data() + b0, na, radii.data() + b0,
                                           neighbor_mask, &nl, &cache.index, pair_bound, &fit, nullptr,
                                           search_mode);
          if(fit < na && !gizmo_controlled_stop_local_reason())
            {
              free_neighbor_list(&nl);
              na = (fit > 0) ? fit : 1;
              group_search_build_cross_type_nl(cache.pool.particles, active.data() + b0, na, radii.data() + b0,
                                               neighbor_mask, &nl, &cache.index, -1, NULL, nullptr,
                                               search_mode);
            }
          if(gizmo_controlled_stop_local_reason())
            {
              free_neighbor_list(&nl);
              break;
            }

#ifdef _OPENMP
          const int chunk = gizmo_omp_particle_chunk(na);
#pragma omp parallel if(gizmo_host_threads_take(HOST_THREAD_NEIGHBOUR_WORK, nl.total_pairs))
#endif
          {
#ifdef _OPENMP
            auto &selected = scratch[omp_get_thread_num()];
#pragma omp for schedule(dynamic, chunk)
#else
            auto &selected = scratch[0];
#endif
            for(long long ba = 0; ba < (long long)na; ba++)
              {
                if(scratch_oom.load(std::memory_order_relaxed)) continue;
                const long long a = b0 + ba;
                int i = active[a];
                auto &pi = P[i];
                try
                  {
                    subfind_modern_select_neighbors(cache.pool, nl, ba, i, -1, cross_species ? 0 : target_ngb, selected);
                  }
                catch(const std::bad_alloc &)
                  {
                    scratch_oom.store(true, std::memory_order_relaxed);
                    continue;
                  }
                if(!cross_species)
                  {
                    pi.DM_NumNgb = selected.size();
                    if(pi.DM_NumNgb >= target_ngb && selected[target_ngb - 1].r2 > 0)
                      pi.DM_KernelRadius = sqrt(selected[target_ngb - 1].r2);
                  }

                double rho = 0, vx = 0, vy = 0, vz = 0, v2 = 0;
                double h = pi.DM_KernelRadius;
                double hinv, hinv3, hinv4;
                kernel_hinv(h, &hinv, &hinv3, &hinv4);
                if(cross_species) pi.DM_NumNgb = 0;
                for(const auto &entry : selected)
                  {
                    const particle_data &pj = cache.pool.particles[entry.index];
                    if(cross_species)
                      {
                        double hj = pj.DM_KernelRadius, reach = std::max(h, hj);
                        if(entry.r2 <= reach * reach) pi.DM_NumNgb++;
                        if(entry.r2 >= hj * hj) continue;
                        kernel_hinv(hj, &hinv, &hinv3, &hinv4);
                      }
                    double r = sqrt(entry.r2);
                    double wk, dwk;
                    kernel_main(r * hinv, hinv3, hinv4, &wk, &dwk, -1);
                    rho += pj.Mass * wk;
                    if(cross_species) continue;
                    vx += pj.Vel[0];
                    vy += pj.Vel[1];
                    vz += pj.Vel[2];
                    v2 += pj.Vel[0] * pj.Vel[0] + pj.Vel[1] * pj.Vel[1] + pj.Vel[2] * pj.Vel[2];
                  }
                pi.u.DM_Density = rho;
                todo[a] = 0;
                if(cross_species) continue;

                pi.v.DM_VelDisp = v2;
                if(pi.DM_NumNgb > 0)
                  {
                    vx /= pi.DM_NumNgb;
                    vy /= pi.DM_NumNgb;
                    vz /= pi.DM_NumNgb;
                    pi.v.DM_VelDisp /= pi.DM_NumNgb;
                    double sig2 = pi.v.DM_VelDisp - vx * vx - vy * vy - vz * vz;
                    pi.v.DM_VelDisp = (All.ComovingIntegrationOn ? 1.0 / All.Time : 1.0) * sqrt(DMAX(sig2, 0));
                  }

                if(pi.DM_NumNgb != target_ngb &&
                   ((right[i] - left[i]) > 1.0e-4 * left[i] || left[i] == 0 || right[i] == 0))
                  {
                    todo[a] = 1;
                    if(pi.DM_NumNgb < target_ngb)
                      left[i] = DMAX(pi.DM_KernelRadius, left[i]);
                    else if(right[i] != 0)
                      right[i] = DMIN(pi.DM_KernelRadius, right[i]);
                    else
                      right[i] = pi.DM_KernelRadius;

                    if(right[i] > 0 && left[i] > 0)
                      pi.DM_KernelRadius = pow(0.5 * (pow(left[i], 3) + pow(right[i], 3)), 1.0 / 3);
                    else if(right[i] == 0 && left[i] > 0)
                      pi.DM_KernelRadius *= 1.26;
                    else if(right[i] > 0 && left[i] == 0)
                      pi.DM_KernelRadius /= 1.26;
                    else
                      endrun(8187);
                  }
              }
          }
          free_neighbor_list(&nl);
          b0 += na;
        }

      if(scratch_oom.load(std::memory_order_relaxed))
        gizmo_request_controlled_stop(990519, "SUBFIND: density neighbor scratch allocation failed",
                                      __FILE__, __LINE__, __FUNCTION__);
      else
        try
          {
            auto needs_more = [&](long a) {return todo[a] != 0;};
            next_active.resize(selection.count(active.size(), HOST_THREAD_BOOKKEEPING, needs_more));
            selection.fill(needs_more, [&](long a, long slot) {next_active[slot] = active[a]; return 0;});
            active.swap(next_active);
          }
        catch(const std::bad_alloc &)
          {
            gizmo_request_controlled_stop(990519, "SUBFIND: density active-list compaction allocation failed",
                                          __FILE__, __LINE__, __FUNCTION__);
          }
      int counts[2] = {(int)active.size(), gizmo_controlled_stop_local_reason() != NULL};
      long long totals[2];
      sumup_large_ints(2, counts, totals);
      if(totals[1])
        {
          gpu_spatial_index_free(&cache.index);
          gizmo_exit_bad_stop_if_requested("subfind:density_search");
        }
      ntot = totals[0];
      if(ntot > 0 && ++iter > MAXITER)
        {
          printf("modern SUBFIND density failed to converge\n");
          fflush(stdout);
          endrun(990506);
          break;
        }
    }
  while(ntot > 0);
}

void subfind_find_linkngb_modern(void)
{
  if(ThisTask == 0) printf("Start modern find_linkngb (%d particles on task=%d)\n", NumPartGroup, ThisTask);

  long long tot_group_part = 0;
  for(int i = 0; i < NumPartGroup; i++)
    if(P[i].Mass > 0 && ((1 << P[i].Type) & subfind_link_mask)) tot_group_part++;
  if(NTask > 1) MPI_Allreduce(MPI_IN_PLACE, &tot_group_part, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  const int target_link_ngb = (tot_group_part < (long long)All.DesLinkNgb) ? (int)tot_group_part : All.DesLinkNgb;
  if(target_link_ngb <= 0) return;

  std::vector<MyFloat> left(NumPartGroup, 0), right(NumPartGroup, 0);
  std::vector<unsigned char> todo(NumPartGroup, 1);
  group_search_cached_pool_t cache;
  long long ntot = 0;
  int iter = 0;
  do
    {
      std::vector<int> active;
      active.reserve(NumPartGroup);
      for(int i = 0; i < NumPartGroup; i++)
        if(todo[i])
          {
            P[i].DM_NumNgb = 0;
            active.push_back(i);
          }

      double max_radius = subfind_modern_max_radius(active);
      cache.ensure_radius(63, subfind_link_mask, max_radius, GrNr);
      std::vector<double> radii(active.size());
      for(size_t a = 0; a < active.size(); a++) radii[a] = P[active[a]].DM_KernelRadius;
      neighbor_list_t nl = {NULL, NULL, 0, 0};
      if(!active.empty())
        group_search_build_cross_type_nl(cache.pool.particles, active.data(), active.size(), radii.data(),
                                         subfind_link_mask, &nl, &cache.index, -1, NULL);

      std::vector<subfind_modern_ngb_t> selected;
      for(size_t a = 0; a < active.size(); a++)
        {
          int i = active[a];
          subfind_modern_select_neighbors(cache.pool, nl, a, i, GrNr, target_link_ngb, selected);
          P[i].DM_NumNgb = selected.size();
          if(P[i].DM_NumNgb >= target_link_ngb)
            P[i].DM_KernelRadius = sqrt(selected[target_link_ngb - 1].r2);
        }
      if(!active.empty()) free_neighbor_list(&nl);

      int nleft = 0;
      for(int i = 0; i < NumPartGroup; i++)
        if(todo[i])
          {
            if(P[i].DM_NumNgb != target_link_ngb &&
               ((right[i] - left[i]) > 1.0e-3 * left[i] || left[i] == 0 || right[i] == 0))
              {
                nleft++;
                if(P[i].DM_NumNgb < target_link_ngb)
                  left[i] = DMAX(P[i].DM_KernelRadius, left[i]);
                else if(right[i] != 0)
                  right[i] = DMIN(P[i].DM_KernelRadius, right[i]);
                else
                  right[i] = P[i].DM_KernelRadius;

                if(right[i] > 0 && left[i] > 0)
                  P[i].DM_KernelRadius = pow(0.5 * (pow(left[i], 3) + pow(right[i], 3)), 1.0 / 3);
                else if(right[i] == 0 && left[i] > 0)
                  P[i].DM_KernelRadius *= 1.26;
                else if(right[i] > 0 && left[i] == 0)
                  P[i].DM_KernelRadius /= 1.26;
                else
                  endrun(8189);
              }
            else
              todo[i] = 0;
          }

      int counts[2] = {nleft, gizmo_controlled_stop_local_reason() != NULL};
      long long totals[2];
      sumup_large_ints(2, counts, totals);
      if(totals[1])
        {
          gpu_spatial_index_free(&cache.index);
          gizmo_exit_bad_stop_if_requested("subfind:link_search");
        }
      ntot = totals[0];
      if(ntot > 0 && ++iter > MAXITER)
        {
          printf("modern SUBFIND find_linkngb failed to converge\n");
          fflush(stdout);
          endrun(990507);
          break;	/* MAXITER: ntot is symmetric (from sumup_large_ints), all ranks break together; avoids an infinite loop */
        }
    }
  while(ntot > 0);
}

void subfind_find_nearesttwo_modern(void)
{
  if(ThisTask == 0) printf("Start modern finding nearest two (%d particles on task=%d)\n", NumPartGroup, ThisTask);
  for(int i = 0; i < NumPartGroup; i++) NgbLoc[i].count = 0;

  std::vector<int> active;
  active.reserve(NumPartGroup);
  for(int i = 0; i < NumPartGroup; i++) active.push_back(i);
  double max_radius = subfind_modern_max_radius(active);
  if(max_radius > 0) max_radius = nextafter(max_radius, INFINITY);

  group_search_import_pool_t pool;
  group_search_import_particles(63, subfind_link_mask, max_radius, NULL, NULL, pool, GrNr);
  std::vector<double> radii(active.size());
  for(size_t a = 0; a < active.size(); a++)
    {
      const double h = P[active[a]].DM_KernelRadius;
      radii[a] = (h > 0) ? nextafter(h, INFINITY) : h;
    }

  neighbor_list_t nl = {NULL, NULL, 0, 0};
  if(!active.empty())
    group_search_build_cross_type_nl(pool.particles, active.data(), active.size(), radii.data(), subfind_link_mask, &nl);

  for(size_t a = 0; a < active.size(); a++)
    {
      int i = active[a];
      double best_dist[2] = {MAX_REAL_NUMBER, MAX_REAL_NUMBER};
      long long best_index[2] = {-1, -1};
      int count = 0;
      double h2 = radii[a] * radii[a];
      for(int64_t n = nl.offsets[a]; n < nl.offsets[a + 1]; n++)
        {
          int j = nl.neighbors[n];
          const particle_data &pj = pool.particles[j];
          if(pj.Mass <= 0) continue;
          if(!((1 << pj.Type) & subfind_link_mask)) continue;
          if(pj.GrNr != GrNr) continue;
          if(pj.u.DM_Density <= P[i].u.DM_Density) continue;
          double r2 = group_search_distance2_particles(pool.particles[i], pj);
          /* Identity is a separation of zero, not a matching identifier: IDs are not unique (every
           * spawned wind cell shares one, and an input can hold duplicates), so excluding on the ID
           * discarded genuine distinct neighbours that happened to share it. */
          if(!(r2 > 0)) continue;
          if(r2 > h2) continue;

          int slot = -1;
          if(count < 2)
            slot = count++;
          else
            {
              slot = (best_dist[0] > best_dist[1]) ? 0 : 1;
              if(r2 >= best_dist[slot]) continue;
            }
          best_dist[slot] = r2;
          if(j < NumPart)
            best_index[slot] = (((long long)ThisTask) << 32) + j;
          else
            {
              int g = j - NumPart;
              best_index[slot] = (((long long)pool.ghost_home_task[g]) << 32) + pool.ghost_home_index[g];
            }
        }

      NgbLoc[i].count = count;
      for(int k = 0; k < count; k++)
        {
          R2Loc[i].dist[k] = best_dist[k];
          NgbLoc[i].index[k] = best_index[k];
        }
    }
  if(!active.empty()) free_neighbor_list(&nl);
}

#endif /* SUBFIND */
