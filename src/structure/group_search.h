#ifndef GROUP_SEARCH_H
#define GROUP_SEARCH_H

#include <vector>
#include <cstdint>

#include "../declarations/allvars.h"
#include "../mesh/neighbor_list.h"
#include "../mesh/gpu_neighbor_list.h"

struct group_search_tile_meta_t
{
  double lo[3], hi[3];
  int first, count;
};

struct group_search_import_pool_t
{
  std::vector<particle_data> particles;
  std::vector<gas_cell_data> cells;  /* local gas [0, N_gas), then one slot per ghost */
  std::vector<int> ghost_home_task;
  std::vector<int> ghost_home_index;
  std::vector<MyIDType> ghost_label_id;
  std::vector<MyIDType> ghost_label_owner;
};

/* A snapshot for repeated one-way searches with fixed positions, membership and masks.
 * Only the import horizon and the per-query radii may change during its lifetime. */
struct group_search_cached_pool_t
{
  group_search_cached_pool_t() = default;
  ~group_search_cached_pool_t() {gpu_spatial_index_free(&index);}
  group_search_cached_pool_t(const group_search_cached_pool_t &) = delete;
  group_search_cached_pool_t &operator=(const group_search_cached_pool_t &) = delete;

  void ensure_radius(int source_type_mask, int import_type_mask, double local_radius, int group_filter = -1);

  group_search_import_pool_t pool;
  gpu_spatial_index_t index{};

private:
  double imported_radius = -1;
  std::vector<int> import_indices;
  std::vector<group_search_tile_meta_t> import_tiles, all_source_tiles;
  std::vector<int> source_counts, source_offsets;
};

/* the (task, local index) of a particle in one 64-bit key: a unique name for it within one group search */
inline MyIDType group_search_owner_key(int task, int index) {return ((MyIDType)(uint32_t)task << 32) | (MyIDType)(uint32_t)index;}
inline int group_search_owner_task(MyIDType owner) {return (int)(owner >> 32);}

void group_search_import_particles(int source_type_mask, int import_type_mask, double search_radius,
                                   const MyIDType *label_id, const MyIDType *label_owner,
                                   group_search_import_pool_t &pool, int group_filter = -1,
                                   bool import_cells = false);

void group_search_import_particles_around_points(int import_type_mask, const std::vector<double> &centers,
                                                 const std::vector<double> &radii,
                                                 group_search_import_pool_t &pool,
                                                 bool import_cells = false);

void group_search_build_cross_type_nl(std::vector<particle_data> &particles, int *sources, int nsources,
                                      double *radii, int j_type_mask, neighbor_list_t *nl);

void group_search_build_cross_type_nl(std::vector<particle_data> &particles, int *sources, int nsources,
                                      double *radii, int j_type_mask, neighbor_list_t *nl,
                                      gpu_spatial_index_t *cached_idx, int64_t max_pairs, int *fit_sources,
                                      const double *source_positions = nullptr,
                                      int search_mode = NGB_SEARCH_ONEWAY);

double group_search_distance2_particles(const particle_data &a, const particle_data &b);

#endif
