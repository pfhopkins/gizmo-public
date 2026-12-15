#include <algorithm>
#include <atomic>
#include <cfloat>
#include <climits>
#include <memory>
#include <new>
#include <numeric>
#include <math.h>
#include <mpi.h>
#include <string.h>
#include <vector>

#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../mesh/sfc_tiles.h"
#include "group_search.h"
#include "../mesh/gpu_neighbor_list.h"
#include "../system/mpi_alltoallv_typed.h"

static double group_search_aabb_distance2(const double alo[3], const double ahi[3], const double blo[3], const double bhi[3],
                                          double max_gap)
{
#if (BOX_SHEARING > 1) && TILE_PERIODIC_Y
  const double box[3] = {boxSize_X, boxSize_Y, boxSize_Z};
  double delta[3], extent[3];
  for(int k = 0; k < 3; k++)
    {
      delta[k] = (0.5 * alo[k] + 0.5 * ahi[k]) - (0.5 * blo[k] + 0.5 * bhi[k]);
      double ha = 0.5 * ahi[k] - 0.5 * alo[k], hb = 0.5 * bhi[k] - 0.5 * blo[k];
      double scale = std::max({fabs(alo[k]), fabs(ahi[k]), fabs(blo[k]), fabs(bhi[k]), box[k]});
      if(k == 1) scale = std::max(scale, fabs(Shearing_Box_Pos_Offset));
      extent[k] = (ha + hb) + ((32 * DBL_EPSILON) * scale + 32 * DBL_MIN);
    }

  const double dz = TILE_PERIODIC_Z ? remainder(delta[2], box[2]) : delta[2];
  const double gz = std::max(0.0, fabs(dz) - extent[2]);
  double best2 = INFINITY;
  /* An AABB can straddle the radial wrap threshold. Bound all three choices
   * from NEAREST_XYZ, which selects the azimuthal shift from the raw radial
   * displacement even if the radial axis itself is non-periodic. */
  for(int image = -1; image <= 1; image++)
    {
      const double dx = delta[0] - (TILE_PERIODIC_X ? image * box[0] : 0.0);
      const double dy = remainder(delta[1] + image * Shearing_Box_Pos_Offset, box[1]);
      const double gx = std::max(0.0, fabs(dx) - extent[0]);
      const double gy = std::max(0.0, fabs(dy) - extent[1]);
      if(gx > max_gap || gy > max_gap || gz > max_gap) continue;
      best2 = std::min(best2, gx * gx + gy * gy + gz * gz);
    }
  return best2;
#else
  double dist2 = 0;
  for(int k = 0; k < 3; k++)
    {
      int is_periodic = (k == 0) ? TILE_PERIODIC_X : ((k == 1) ? TILE_PERIODIC_Y : TILE_PERIODIC_Z);
      double bsize = (k == 0) ? boxSize_X : ((k == 1) ? boxSize_Y : boxSize_Z);
      double ca = 0.5 * (alo[k] + ahi[k]);
      double cb = 0.5 * (blo[k] + bhi[k]);
      double ha = 0.5 * (ahi[k] - alo[k]);
      double hb = 0.5 * (bhi[k] - blo[k]);
      double dx = fabs(ca - cb);
      if(is_periodic && dx > 0.5 * bsize) dx = bsize - dx;
      double scale = std::max({fabs(alo[k]), fabs(ahi[k]), fabs(blo[k]), fabs(bhi[k]), is_periodic ? bsize : 0.0});
      double gap = dx - ((ha + hb) + ((32 * DBL_EPSILON) * scale + 32 * DBL_MIN));
      if(gap <= 0) continue;
      if(gap > max_gap) return INFINITY;
      dist2 += gap * gap;
    }
  return dist2;
#endif
}

namespace
{
class TileBvh
{
  struct Node
  {
    double lo[3], hi[3];
    int first, count, right;
  };
  const group_search_tile_meta_t *tiles = nullptr;
  std::vector<int> order;
  std::vector<Node> nodes;

  void build_node(int first, int end)
  {
    const auto &tile = tiles[order[first]];
    Node node{{tile.lo[0], tile.lo[1], tile.lo[2]}, {tile.hi[0], tile.hi[1], tile.hi[2]}, first, end - first, 0};
    for(int i = first + 1; i < end; i++)
      for(int k = 0; k < 3; k++)
        {
          node.lo[k] = std::min(node.lo[k], tiles[order[i]].lo[k]);
          node.hi[k] = std::max(node.hi[k], tiles[order[i]].hi[k]);
        }
    int here = nodes.size();
    nodes.push_back(node);
    if(end - first <= 8) return;

    int axis = 0;
    for(int k = 1; k < 3; k++)
      if(node.hi[k] - node.lo[k] > node.hi[axis] - node.lo[axis]) axis = k;
    double midpoint = 0.5 * node.lo[axis] + 0.5 * node.hi[axis];
    auto split = std::partition(order.begin() + first, order.begin() + end, [&](int i) {
      return 0.5 * tiles[i].lo[axis] + 0.5 * tiles[i].hi[axis] < midpoint;
    });
    int mid = split - order.begin();
    /* Bound the depth even when most tile centers lie on one side of the split. */
    if(std::min(mid - first, end - mid) < (end - first + 7) / 8) mid = first + (end - first) / 2;
    nodes[here].count = 0;
    build_node(first, mid);
    nodes[here].right = nodes.size();
    build_node(mid, end);
  }

  bool overlaps(int here, const group_search_tile_meta_t &query, double radius, double r2,
                bool point_boxes) const
  {
    const Node &node = nodes[here];
#if (BOX_SHEARING > 1) && TILE_PERIODIC_Y
    const double lower2 = group_search_aabb_distance2(query.lo, query.hi, node.lo, node.hi, radius);
    if(point_boxes ? lower2 > 0 : lower2 >= r2) return false;
#else
    const int periodic[3] = {TILE_PERIODIC_X, TILE_PERIODIC_Y, TILE_PERIODIC_Z};
    const double box[3] = {boxSize_X, boxSize_Y, boxSize_Z};
    double lower2 = 0;
    for(int k = 0; k < 3; k++)
      {
        double gap = std::max(query.lo[k] - node.hi[k], node.lo[k] - query.hi[k]);
        if(periodic[k])
          {
            /* Bound the same single wrap as the leaf test, including boxes
             * which extend beyond the periodic domain. */
            double span = std::max(query.hi[k] - node.lo[k], node.hi[k] - query.lo[k]);
            gap = std::min(gap, box[k] - span);
          }
        double scale = std::max(std::max(fabs(query.lo[k]), fabs(query.hi[k])),
                                std::max(fabs(node.lo[k]), fabs(node.hi[k])));
        if(periodic[k]) scale = std::max(scale, fabs(box[k]));
        if(scale > DBL_MAX / 4) continue;
        /* Allow for rounding in the leaf's center/half-width arithmetic.
         * Only leaves apply the original strict comparison. */
        gap -= (32 * DBL_EPSILON) * scale + 32 * DBL_MIN;
        if(gap > 0)
          {
            if(gap > radius) return false;
            lower2 += gap * gap;
          }
      }
    if(lower2 > r2 * (1 + 8 * DBL_EPSILON)) return false;
#endif

    if(node.count == 0)
      return overlaps(here + 1, query, radius, r2, point_boxes) ||
             overlaps(node.right, query, radius, r2, point_boxes);
    for(int i = node.first; i < node.first + node.count; i++)
      {
        const auto &tile = tiles[order[i]];
        double d2 = group_search_aabb_distance2(query.lo, query.hi, tile.lo, tile.hi, radius);
        if(point_boxes ? d2 == 0 : d2 < r2) return true;
      }
    return false;
  }

public:
  void build(const group_search_tile_meta_t *input, int count)
  {
    tiles = input;
    order.resize(count);
    std::iota(order.begin(), order.end(), 0);
    nodes.reserve(count);
    if(count > 0) build_node(0, count);
  }

  bool any(const group_search_tile_meta_t &query, double radius, double r2, bool point_boxes) const
  {
    return !nodes.empty() && overlaps(0, query, radius, r2, point_boxes);
  }
};
}

static void group_search_build_tiles_from_indices(const std::vector<int> &indices, std::vector<group_search_tile_meta_t> &tiles)
{
  tiles.clear();
  if(indices.empty()) return;
  int ntiles = (indices.size() + TILE_TARGET_SIZE - 1) / TILE_TARGET_SIZE;
  tiles.resize(ntiles);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)ntiles * TILE_TARGET_SIZE))
#endif
  for(int t = 0; t < ntiles; t++)
    {
      int first = t * TILE_TARGET_SIZE;
      int count = TILE_TARGET_SIZE;
      if(first + count > (int)indices.size()) count = indices.size() - first;
      group_search_tile_meta_t &tile = tiles[t];
      tile.first = first;
      tile.count = count;
      int j0 = indices[first];
      for(int k = 0; k < 3; k++) tile.lo[k] = tile.hi[k] = P[j0].Pos[k];
      for(int s = 1; s < count; s++)
        {
          int j = indices[first + s];
          for(int k = 0; k < 3; k++)
            {
              if(P[j].Pos[k] < tile.lo[k]) tile.lo[k] = P[j].Pos[k];
              if(P[j].Pos[k] > tile.hi[k]) tile.hi[k] = P[j].Pos[k];
            }
        }
    }
}

static void group_search_build_tiles_from_points(const std::vector<double> &centers, const std::vector<double> &radii,
                                                 std::vector<group_search_tile_meta_t> &tiles)
{
  tiles.clear();
  int npoints = radii.size();
  if(npoints <= 0) return;
  int ntiles = (npoints + TILE_TARGET_SIZE - 1) / TILE_TARGET_SIZE;
  tiles.resize(ntiles);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)ntiles * TILE_TARGET_SIZE))
#endif
  for(int t = 0; t < ntiles; t++)
    {
      int first = t * TILE_TARGET_SIZE;
      int count = TILE_TARGET_SIZE;
      if(first + count > npoints) count = npoints - first;
      group_search_tile_meta_t &tile = tiles[t];
      tile.first = first;
      tile.count = count;
      for(int k = 0; k < 3; k++)
        {
          tile.lo[k] = centers[3 * first + k] - radii[first];
          tile.hi[k] = centers[3 * first + k] + radii[first];
        }
      for(int s = 1; s < count; s++)
        {
          int p = first + s;
          for(int k = 0; k < 3; k++)
            {
              double lo = centers[3 * p + k] - radii[p];
              double hi = centers[3 * p + k] + radii[p];
              if(lo < tile.lo[k]) tile.lo[k] = lo;
              if(hi > tile.hi[k]) tile.hi[k] = hi;
            }
        }
    }
}

static void group_search_allgather_tiles(const std::vector<group_search_tile_meta_t> &local_tiles,
                                         std::vector<group_search_tile_meta_t> &all_tiles,
                                         std::vector<int> &tile_counts, std::vector<int> &tile_offsets)
{
  tile_counts.assign(NTask, 0);
  tile_offsets.assign(NTask, 0);
  int local_count = local_tiles.size();
  MPI_Allgather(&local_count, 1, MPI_INT, tile_counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
  int total = 0;
  for(int task = 0; task < NTask; task++)
    {
      tile_offsets[task] = total;
      total += tile_counts[task];
    }
  all_tiles.resize(total);
  /* counted in tiles, not bytes: a byte count passes 2^31 long before the tile count does */
  MPI_Datatype tile_type;
  MPI_Type_contiguous((int)sizeof(group_search_tile_meta_t), MPI_BYTE, &tile_type);
  MPI_Type_commit(&tile_type);
  MPI_Allgatherv((void *)(local_tiles.empty() ? NULL : local_tiles.data()), local_count, tile_type,
                 (void *)(all_tiles.empty() ? NULL : all_tiles.data()), tile_counts.data(), tile_offsets.data(), tile_type, MPI_COMM_WORLD);
  MPI_Type_free(&tile_type);
}

static int group_search_particle_matches_group(const int i, const int group_filter)
{
  if(group_filter < 0) return 1;
#ifdef SUBFIND
  return P[i].GrNr == group_filter;
#else
  if(ThisTask == 0)
    printf("group_search_import_particles received group_filter=%d but SUBFIND is not enabled.\n", group_filter);
  fflush(stdout);
  endrun(990511);
  return 0;
#endif
}

static void group_search_prepare_pool(group_search_import_pool_t &pool, bool import_cells, bool reuse_local)
{
  pool.particles.resize(NumPart);
  if(!reuse_local)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NumPart))
#endif
      for(int i = 0; i < NumPart; i++) pool.particles[i] = P[i];
    }
  pool.cells.resize(import_cells ? N_gas : 0);
  if(import_cells && !reuse_local)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, N_gas))
#endif
      for(int i = 0; i < N_gas; i++) pool.cells[i] = CellP[i];
    }
  pool.ghost_home_task.clear();
  pool.ghost_home_index.clear();
  pool.ghost_label_id.clear();
  pool.ghost_label_owner.clear();
}

static void group_search_collect_tiles(int mask, int group_filter, std::vector<int> &indices,
                                       std::vector<group_search_tile_meta_t> &tiles)
{
  auto keep = [&](long i) {
    return P[i].Mass > 0 && ((1 << P[i].Type) & mask) && group_search_particle_matches_group(i, group_filter);
  };
  GizmoOrderedSelection selection;
  indices.resize(selection.count(NumPart, HOST_THREAD_BOOKKEEPING, keep));
  selection.fill(keep, [&](long i, long slot) {indices[slot] = i; return 0;});
  group_search_build_tiles_from_indices(indices, tiles);
}

static void group_search_exchange(const std::vector<int> &import_indices,
                                  const std::vector<group_search_tile_meta_t> &import_tiles,
                                  const std::vector<group_search_tile_meta_t> &all_query_tiles,
                                  const std::vector<int> &query_counts, const std::vector<int> &query_offsets,
                                  double radius, bool point_boxes, const MyIDType *label_id,
                                  const MyIDType *label_owner, group_search_import_pool_t &pool, bool import_cells)
{
  const int ntiles = import_tiles.size();
  const double r2 = radius * radius;
  std::vector<int> send_count(NTask, 0), recv_count(NTask, 0), send_disp(NTask, 0), recv_disp(NTask, 0);
  struct SendTile {int tile, offset;};
  std::vector<std::vector<SendTile>> send_lists;
  std::atomic<bool> allocation_failed{false};
  try
    {
      if(ntiles > 0 && !all_query_tiles.empty())
        {
          std::vector<TileBvh> query_bvhs(NTask);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, all_query_tiles.size()))
#endif
          for(int task = 0; task < NTask; task++)
            if(task != ThisTask && query_counts[task] > 0)
              try
                {
                  query_bvhs[task].build(all_query_tiles.data() + query_offsets[task], query_counts[task]);
                }
              catch(const std::bad_alloc &)
                {
                  allocation_failed.store(true, std::memory_order_relaxed);
                }

          if(!allocation_failed.load(std::memory_order_relaxed))
            {
              const long long total_checks = (long long)NTask * (long long)ntiles;
              std::vector<unsigned char> send_tile((size_t)total_checks);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_NEIGHBOUR_WORK, total_checks))
#endif
              for(long long idx = 0; idx < total_checks; idx++)
                {
                  const int task = (int)(idx / ntiles), t = (int)(idx % ntiles);
                  send_tile[(size_t)idx] = query_bvhs[task].any(import_tiles[t], radius, r2, point_boxes);
                }

              send_lists.resize(NTask);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long)NTask * ntiles))
#endif
              for(int task = 0; task < NTask; task++)
                if(task != ThisTask)
                  try
                    {
                      for(int t = 0; t < ntiles; t++)
                        if(send_tile[(size_t)task * ntiles + t])
                          {
                            send_lists[task].push_back({t, send_count[task]});
                            send_count[task] += import_tiles[t].count;
                          }
                    }
                  catch(const std::bad_alloc &)
                    {
                      allocation_failed.store(true, std::memory_order_relaxed);
                    }
            }
        }
    }
  catch(const std::bad_alloc &)
    {
      allocation_failed.store(true, std::memory_order_relaxed);
    }
  if(allocation_failed.load(std::memory_order_relaxed))
    {
      gizmo_request_controlled_stop(990515, "group search: tile export allocation failed", __FILE__, __LINE__, __FUNCTION__);
      std::fill(send_count.begin(), send_count.end(), 0);
    }
  /* The sender's packing counts determine every receive buffer, including on ranks with no exports. */
  MPI_Alltoall(send_count.data(), 1, MPI_INT, recv_count.data(), 1, MPI_INT, MPI_COMM_WORLD);

  long long total_send_ll = 0, total_recv_ll = 0;
  for(int task = 0; task < NTask; task++)
    {
      send_disp[task] = (int)total_send_ll;
      recv_disp[task] = (int)total_recv_ll;
      total_send_ll += send_count[task];
      total_recv_ll += recv_count[task];
    }
  if(total_send_ll > INT_MAX || total_recv_ll > INT_MAX)
    gizmo_request_controlled_stop(990513, "group search: more than INT_MAX particles sent or received by one task", __FILE__, __LINE__, __FUNCTION__);

  /* Flatten the packing work in peer/tile order and pre-allocate every send
   * and receive payload buffer before the collective stop poll so no rank can
   * throw std::bad_alloc while peers enter MPI_Alltoallv. */
  const int total_send = (total_send_ll <= INT_MAX) ? (int)total_send_ll : 0;
  const int total_recv = (total_recv_ll <= INT_MAX) ? (int)total_recv_ll : 0;
  std::vector<SendTile> work;
  std::vector<particle_data> send_particles;
  std::vector<gas_cell_data> send_cells;
  std::vector<int> send_home_index;
  std::vector<MyIDType> send_label_id, send_label_owner;
  if(!gizmo_controlled_stop_local_reason())
    try
      {
        size_t work_size = 0;
        for(const auto &list : send_lists) work_size += list.size();
        work.reserve(work_size);
        for(int task = 0; task < (int)send_lists.size(); task++)
          for(const auto &entry : send_lists[task])
            work.push_back({entry.tile, send_disp[task] + entry.offset});
        send_particles.resize((size_t)std::max(total_send, 1));
        if(import_cells) send_cells.resize((size_t)std::max(total_send, 1));
        send_home_index.resize((size_t)std::max(total_send, 1));
        if(!point_boxes)
          {
            send_label_id.resize((size_t)std::max(total_send, 1));
            send_label_owner.resize((size_t)std::max(total_send, 1));
          }
        pool.particles.resize((size_t)NumPart + (size_t)total_recv);
        if(import_cells) pool.cells.resize((size_t)N_gas + (size_t)total_recv);
        pool.ghost_home_index.resize((size_t)total_recv);
        pool.ghost_home_task.resize((size_t)total_recv);
        if(!point_boxes)
          {
            pool.ghost_label_id.resize((size_t)total_recv);
            pool.ghost_label_owner.resize((size_t)total_recv);
          }
      }
    catch(const std::bad_alloc &)
      {
        gizmo_request_controlled_stop(990515, "group search: tile export allocation failed", __FILE__, __LINE__, __FUNCTION__);
      }
  gizmo_exit_bad_stop_if_requested("group_search:exchange_size");

  const long long n_work = (long long)work.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, total_send))
#endif
  for(long long w = 0; w < n_work; w++)
    {
      const auto &tile = import_tiles[work[w].tile];
      for(int s = 0; s < tile.count; s++)
        {
          int idx = import_indices[tile.first + s], off = work[w].offset + s;
          send_particles[off] = P[idx];
          if(import_cells && idx < N_gas) send_cells[off] = CellP[idx];
          send_home_index[off] = idx;
          if(!point_boxes)
            {
              send_label_id[off] = label_id ? label_id[idx] : P[idx].ID;
              send_label_owner[off] = label_owner ? label_owner[idx] : group_search_owner_key(ThisTask, idx);
            }
        }
    }

  gizmo_mpi_alltoallv_typed(send_particles.data(), send_count.data(), send_disp.data(),
                            total_recv ? &pool.particles[NumPart] : NULL, recv_count.data(), recv_disp.data(), sizeof(particle_data), MPI_COMM_WORLD);
  if(import_cells)
    {
      gizmo_mpi_alltoallv_typed(send_cells.data(), send_count.data(), send_disp.data(),
                                total_recv ? &pool.cells[N_gas] : NULL, recv_count.data(), recv_disp.data(), sizeof(gas_cell_data), MPI_COMM_WORLD);
    }
  gizmo_mpi_alltoallv_typed(send_home_index.data(), send_count.data(), send_disp.data(),
                            total_recv ? pool.ghost_home_index.data() : NULL, recv_count.data(), recv_disp.data(), sizeof(int), MPI_COMM_WORLD);
  for(int task = 0; task < NTask; task++)
    if(recv_count[task] > 0)
      std::fill_n(pool.ghost_home_task.data() + recv_disp[task], recv_count[task], task);

  if(!point_boxes)
    {
      gizmo_mpi_alltoallv_typed(send_label_id.data(), send_count.data(), send_disp.data(),
                               total_recv ? pool.ghost_label_id.data() : NULL, recv_count.data(), recv_disp.data(), sizeof(MyIDType), MPI_COMM_WORLD);
      gizmo_mpi_alltoallv_typed(send_label_owner.data(), send_count.data(), send_disp.data(),
                               total_recv ? pool.ghost_label_owner.data() : NULL, recv_count.data(), recv_disp.data(), sizeof(MyIDType), MPI_COMM_WORLD);
    }
}

static double group_search_global_radius(double radius)
{
  if(NTask > 1) MPI_Allreduce(MPI_IN_PLACE, &radius, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  return radius;
}

void group_search_import_particles(int source_type_mask, int import_type_mask, double search_radius,
                                   const MyIDType *label_id, const MyIDType *label_owner,
                                   group_search_import_pool_t &pool, int group_filter, bool import_cells)
{
  group_search_prepare_pool(pool, import_cells, false);
  if(NTask <= 1) return;
  double radius = group_search_global_radius(search_radius);
  if(radius <= 0) return;

  std::vector<int> source_indices, import_indices;
  std::vector<group_search_tile_meta_t> source_tiles, import_tiles, all_source_tiles;
  std::vector<int> source_counts, source_offsets;
  group_search_collect_tiles(source_type_mask, group_filter, source_indices, source_tiles);
  group_search_collect_tiles(import_type_mask, group_filter, import_indices, import_tiles);
  group_search_allgather_tiles(source_tiles, all_source_tiles, source_counts, source_offsets);
  if(all_source_tiles.empty()) return;
  group_search_exchange(import_indices, import_tiles, all_source_tiles, source_counts, source_offsets,
                        radius, false, label_id, label_owner, pool, import_cells);
}

void group_search_cached_pool_t::ensure_radius(int source_type_mask, int import_type_mask, double local_radius,
                                               int group_filter)
{
  const double radius = group_search_global_radius(local_radius);
  if(imported_radius >= 0 && (NTask <= 1 || radius <= imported_radius)) return;
  const bool reuse_local = imported_radius >= 0;
  gpu_spatial_index_free(&index);
  group_search_prepare_pool(pool, false, reuse_local);
  imported_radius = radius;
  if(NTask <= 1 || radius <= 0) return;

  if(source_counts.empty())
    {
      std::vector<int> source_indices;
      std::vector<group_search_tile_meta_t> source_tiles;
      group_search_collect_tiles(source_type_mask, group_filter, source_indices, source_tiles);
      group_search_collect_tiles(import_type_mask, group_filter, import_indices, import_tiles);
      group_search_allgather_tiles(source_tiles, all_source_tiles, source_counts, source_offsets);
    }
  if(all_source_tiles.empty()) return;
  group_search_exchange(import_indices, import_tiles, all_source_tiles, source_counts, source_offsets,
                        radius, false, NULL, NULL, pool, false);
}

void group_search_import_particles_around_points(int import_type_mask, const std::vector<double> &centers,
                                                 const std::vector<double> &radii,
                                                 group_search_import_pool_t &pool, bool import_cells)
{
  group_search_prepare_pool(pool, import_cells, false);
  if(centers.size() != 3 * radii.size())
    {
      printf("group_search_import_particles_around_points received inconsistent center/radius arrays: centers=%zu radii=%zu task=%d\n",
             centers.size(), radii.size(), ThisTask);
      fflush(stdout);
      endrun(990512);
    }
  gizmo_exit_bad_stop_if_requested("group_search_import_particles_around_points:size_mismatch");
  if(NTask <= 1) return;

  std::vector<int> import_indices;
  std::vector<group_search_tile_meta_t> query_tiles, import_tiles, all_query_tiles;
  std::vector<int> query_counts, query_offsets;
  group_search_build_tiles_from_points(centers, radii, query_tiles);
  group_search_collect_tiles(import_type_mask, -1, import_indices, import_tiles);
  group_search_allgather_tiles(query_tiles, all_query_tiles, query_counts, query_offsets);
  if(all_query_tiles.empty()) return;
  group_search_exchange(import_indices, import_tiles, all_query_tiles, query_counts, query_offsets,
                        0.0, true, NULL, NULL, pool, import_cells);
}

static double group_search_distance2(const Vec3<MyDouble> &a, const Vec3<MyDouble> &b)
{
  Vec3<double> dr = {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
  nearest_xyz(dr, 1);
  return dr.norm_sq();
}

void group_search_build_cross_type_nl(std::vector<particle_data> &particles, int *sources, int nsources,
                                      double *radii, int j_type_mask, neighbor_list_t *nl)
{
  group_search_build_cross_type_nl(particles, sources, nsources, radii, j_type_mask, nl, NULL, -1, NULL);
}

void group_search_build_cross_type_nl(std::vector<particle_data> &particles, int *sources, int nsources,
                                      double *radii, int j_type_mask, neighbor_list_t *nl,
                                      gpu_spatial_index_t *cached_idx, int64_t max_pairs, int *fit_sources,
                                      const double *source_positions, int search_mode)
{
  if(fit_sources) *fit_sources = nsources;
  const int npool = particles.size();
  auto valid_source = [&](int a) {return source_positions || (sources[a] >= 0 && sources[a] < npool);};
  int *query_sources = sources;
  std::vector<int> repaired_sources;
  for(int a = 0; a < nsources; a++)
    if(!valid_source(a))
      {
        printf("group_search_build_cross_type_nl received invalid source index=%d n_particles=%d row=%d task=%d\n",
               sources[a], npool, a, ThisTask);
        fflush(stdout);
        endrun(990510);
        if(repaired_sources.empty()) repaired_sources.assign(sources, sources + nsources);
        repaired_sources[a] = 0;
      }
  if(!repaired_sources.empty()) query_sources = repaired_sources.data();

  *nl = {};
  nl->num_active = nsources;
  gpu_neighbor_list_t device{};
  std::unique_ptr<int[]> staged_neighbors;
  const int64_t *raw_offsets = nullptr;
  const int *raw_neighbors = nullptr;
  int64_t raw_pairs = 0;
  auto make_empty_list = [&]() {
    nl->offsets = (int64_t *) mymalloc("ngb_offsets", ((size_t)nsources + 1) * sizeof(int64_t));
    nl->neighbors = (int *) mymalloc("ngb_neighbors", sizeof(int));
    std::fill_n(nl->offsets, nsources + 1, 0);
  };
  /* The bounded GPU entry point accepts particle-index queries. */
  const bool bounded = !source_positions && fit_sources && max_pairs >= 0;
  const bool symmetric = search_mode == NGB_SEARCH_SYMMETRIC;
  bool has_supplier = false;
  if(nsources > 0 && npool > 0 && j_type_mask)
    {
      for(int i = 0; i < npool; i++)
        {
          const int t = particles[i].Type;
          if(t >= 0 && t < 6 && ((1 << t) & j_type_mask))
            {
              has_supplier = true;
              break;
            }
        }
    }
  if(has_supplier)
    {
      if(bounded)
        {
          gpu_build_cross_type_neighbor_list(particles.data(), npool, query_sources, nsources, radii,
                                             j_type_mask, search_mode, nl, cached_idx, max_pairs, fit_sources);
          if(*fit_sources < nsources) return;
          raw_offsets = nl->offsets;
          raw_neighbors = nl->neighbors;
          raw_pairs = nl->total_pairs;
        }
      else
        {
          gpu_ngb_list_build(particles.data(), npool, query_sources, nsources, search_mode,
                             j_type_mask, &device, cached_idx, 1.0, radii, source_positions, "group_search",
                             1.0, symmetric ? MODE_B_RADIUS_LEGACY_KERNEL_ALLTYPES : MODE_B_RADIUS_DEFAULT);
          raw_offsets = device.offsets;
          raw_neighbors = device.neighbors;
          raw_pairs = device.total_pairs;
          if(raw_pairs > 0 && !gizmo_gpu_is_host_backend())
            {
              try
                {
                  staged_neighbors.reset(new int[raw_pairs]);
                }
              catch(const std::bad_alloc &)
                {
                  gizmo_request_controlled_stop(990516, "group search: device neighbor staging allocation failed",
                                                __FILE__, __LINE__, __FUNCTION__);
                  raw_pairs = 0;
                }
              if(raw_pairs > 0)
                {
                  raw_neighbors = staged_neighbors.get();
                  if(!gizmo_gpu_copy_from_device_staged(staged_neighbors.get(), device.neighbors, (size_t)raw_pairs * sizeof(int)))
                    raw_pairs = 0;
                }
            }
        }
    }

  if(raw_pairs == 0 || nsources <= 0)
    {
      gpu_ngb_list_free(&device);
      if(!nl->offsets) make_empty_list();
      return;
    }

  auto visit_row = [&](int a, int *output, int64_t &invalid_entries) {
    int64_t count = 0;
    if(!valid_source(a)) return count;
    const Vec3<MyDouble> pos = source_positions ?
      Vec3<MyDouble>{source_positions[3 * (size_t)a], source_positions[3 * (size_t)a + 1], source_positions[3 * (size_t)a + 2]} :
      particles[sources[a]].Pos;
    const double h2 = radii[a] * radii[a];
    for(int64_t n = raw_offsets[a]; n < raw_offsets[a + 1]; n++)
      {
        const int j = raw_neighbors[n];
        if(j < 0 || j >= npool) {invalid_entries++; continue;}
        const auto &pj = particles[j];
        if(pj.Mass <= 0 || !((1 << pj.Type) & j_type_mask)) continue;
        const double reach2 = symmetric ? std::max(h2, pj.KernelRadius * pj.KernelRadius) : h2;
        if(group_search_distance2(pos, pj.Pos) >= reach2) continue;
        if(output) output[count] = j;
        count++;
      }
    return count;
  };

  std::unique_ptr<int64_t[]> bounded_offsets;
  int64_t *offsets;
  if(bounded)
    {
      try
        {
          bounded_offsets.reset(new int64_t[(size_t)nsources + 1]);
        }
      catch(const std::bad_alloc &)
        {
          free_neighbor_list(nl);
          gizmo_request_controlled_stop(990517, "group search: bounded neighbor compaction allocation failed",
                                        __FILE__, __LINE__, __FUNCTION__);
          make_empty_list();
          return;
        }
      offsets = bounded_offsets.get();
    }
  else
    offsets = (int64_t *) mymalloc("ngb_offsets", ((size_t)nsources + 1) * sizeof(int64_t));
  offsets[0] = 0;
  int64_t invalid_entries = 0;
#ifdef _OPENMP
  const bool threaded = gizmo_host_threads_take(HOST_THREAD_NEIGHBOUR_WORK, raw_pairs);
  const int chunk = gizmo_omp_particle_chunk(nsources);
#pragma omp parallel for schedule(dynamic, chunk) if(threaded) reduction(+:invalid_entries)
#endif
  for(int a = 0; a < nsources; a++) offsets[a + 1] = visit_row(a, nullptr, invalid_entries);
  for(int a = 0; a < nsources; a++) offsets[a + 1] += offsets[a];
  if(invalid_entries > 0 && ThisTask == 0)
    printf("group_search_build_cross_type_nl pruned %lld invalid raw neighbor-list entries on task=%d\n",
           (long long)invalid_entries, ThisTask);

  if(bounded && offsets[nsources] == raw_pairs) return;
  std::unique_ptr<int64_t[]> staged_offsets;
  if(bounded)
    {
      /* The bounded builder owns working-pool blocks. Release those before
       * allocating the compact result so callers retain the usual LIFO layout. */
      try
        {
          staged_offsets.reset(new int64_t[(size_t)nsources + 1]);
          staged_neighbors.reset(new int[raw_pairs]);
        }
      catch(const std::bad_alloc &)
        {
          free_neighbor_list(nl);
          gizmo_request_controlled_stop(990517, "group search: bounded neighbor compaction allocation failed",
                                        __FILE__, __LINE__, __FUNCTION__);
          make_empty_list();
          return;
        }
      std::copy_n(raw_offsets, nsources + 1, staged_offsets.get());
      std::copy_n(raw_neighbors, raw_pairs, staged_neighbors.get());
      raw_offsets = staged_offsets.get();
      raw_neighbors = staged_neighbors.get();
      free_neighbor_list(nl);
      nl->offsets = (int64_t *) mymalloc("ngb_offsets", ((size_t)nsources + 1) * sizeof(int64_t));
      std::copy_n(offsets, nsources + 1, nl->offsets);
    }
  else nl->offsets = offsets;

  nl->total_pairs = offsets[nsources];
  nl->neighbors = (int *) mymalloc("ngb_neighbors", (size_t)std::max<int64_t>(nl->total_pairs, 1) * sizeof(int));
  if(nl->total_pairs == raw_pairs)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
      for(int64_t n = 0; n < raw_pairs; n++) nl->neighbors[n] = raw_neighbors[n];
    }
  else
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, chunk) if(threaded)
#endif
      for(int a = 0; a < nsources; a++)
        if(offsets[a] != offsets[a + 1])
          {
            int64_t ignored = 0;
            visit_row(a, nl->neighbors + offsets[a], ignored);
          }
    }
  gpu_ngb_list_free(&device);
}

double group_search_distance2_particles(const particle_data &a, const particle_data &b)
{
  return group_search_distance2(a.Pos, b.Pos);
}
