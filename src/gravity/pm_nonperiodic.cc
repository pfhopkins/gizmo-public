#include <mpi.h>
#include <memory>
#include <vector>
#include <stdint.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>


/*! \file pm_nonperiodic.c
 *  \brief code for non-periodic FFT to compute long-range PM force
 */

/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * significantly by Phil Hopkins (phopkins@caltech.edu) for GIZMO, and rewritten for new libraries.
 * Mike Grudic has also made major revisions to code the Hermitian calculations and binary timestepping.
 */


#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../system/mpi_alltoallv_typed.h"
#include "pm_highres_region.h"   /* pmforce_is_particle_high_res SSOT (shared with the gravity tree walks) */

#ifdef PMGRID
#if !defined (BOX_PERIODIC) || defined (PM_PLACEHIGHRESREGION)

#include "myfftw3.h"

#ifndef GRIDBOOST
#define GRIDBOOST 2
#endif
#define  GRID  (GRIDBOOST*PMGRID)
#define  GRID2 (2*(GRID/2 + 1))


#if (GRID > 1024)
typedef long long large_array_offset;
#else
typedef unsigned int large_array_offset;
#endif

#define d_fftw_real fftw_real

static fftw_plan fft_forward_plan, fft_inverse_plan;
static fftw_plan fft_forward_kernel1_plan;
static int slab_to_task[GRID];
static ptrdiff_t *slabs_per_task;
static ptrdiff_t *first_slab_of_task;
static ptrdiff_t slabstart_x, nslab_x, slabstart_y, nslab_y;
static ptrdiff_t fftsize, maxfftsize;
static MPI_Datatype MPI_TYPE_PTRDIFF; 
static fftw_real *kernel[2], *rhogrid, *forcegrid, *workspace;
static fftw_complex *fft_of_kernel[2], *fft_of_rhogrid;
static d_fftw_real *d_rhogrid, *d_forcegrid, *d_workspace;
void pm_nonperiodic_transposeA(fftw_real * field, fftw_real * scratch);
void pm_nonperiodic_transposeB(fftw_real * field, fftw_real * scratch);
int pm_nonperiodic_compare_sortindex(const void *a, const void *b);

#if !defined(BOX_PERIODIC)
static fftw_plan fft_forward_kernel0_plan;
#endif
#ifdef DM_SCALARFIELD_SCREENING
static fftw_plan fft_forward_kernel_scalarfield0_plan, fft_forward_kernel_scalarfield1_plan;
#endif

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
static fftw_real *tidal_workspace;
static fftw_real *d_tidal_workspace;
static int pm_nonperiodic_potential_valid_grnr = -1;
#endif

#ifdef DM_SCALARFIELD_SCREENING
static fftw_real *kernel_scalarfield[2];
static fftw_complex *fft_of_kernel_scalarfield[2];
#endif

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
void pm_nonperiodic_transposeAz(fftw_real * field, fftw_real * scratch);
void pm_nonperiodic_transposeBz(fftw_real * field, fftw_real * scratch);
#endif

static struct part_slab_data
{
  large_array_offset globalindex;
  int partindex;
  int localindex;
} *part;

static int *part_sortindex;

/*! The unique mesh cells of the sorted cell list. part_sortindex orders the num_on_grid entries by cell; a new field point
 *  starts at every entry whose cell differs from the previous one. */
static inline int pm_nonperiodic_new_cell(int i)
{
  return (i == 0) || (part[part_sortindex[i]].globalindex != part[part_sortindex[i - 1]].globalindex);
}
/*! How many field points (unique cells) the sorted cell list holds. */
static long pm_nonperiodic_count_field_points(long num_on_grid)
{
  const int threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) num_on_grid / 8);
  long long n = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:n) if(threaded)
#endif
  for(long i = 0; i < num_on_grid; i++) {n += pm_nonperiodic_new_cell((int) i);}
  return (long) n;
}
/*! Link every cell-list entry to its field point (part[].localindex = the field point's index in cell order), record each
 *  field point's cell, and count the field points on each rank's slabs (localfield_count) with each rank's first one
 *  (localfield_first, set only where the count is nonzero). Returns the number of field points. The same result as one
 *  serial scan: the index of entry i is the number of new cells in (0, i], a prefix sum over contiguous thread blocks;
 *  field points are in cell order and slabs belong to ranks in order, so each rank's field points are one run. */
static constexpr int PM_NONPERIODIC_MAX_BLOCKS = 256;

static long pm_nonperiodic_link_field_points(long num_on_grid, large_array_offset *localfield_globalindex,
                                         int *localfield_first, int *localfield_count)
{
  for(int t = 0; t < NTask; t++) {localfield_first[t] = 0; localfield_count[t] = 0;}
  if(num_on_grid <= 0) {return 0;}
  const int threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) num_on_grid / 8);
  int nthreads = 1;
#ifdef _OPENMP
  if(threaded) {nthreads = omp_get_max_threads();}
#endif
  if(nthreads < 1) {nthreads = 1;}
  if(nthreads > PM_NONPERIODIC_MAX_BLOCKS) {nthreads = PM_NONPERIODIC_MAX_BLOCKS;}
  long long block_new[PM_NONPERIODIC_MAX_BLOCKS + 1] = {0};
  int nthreads_used = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads) if(threaded)
#endif
  {
    int tid = 0, nt = 1;
#ifdef _OPENMP
    tid = omp_get_thread_num(); nt = omp_get_num_threads();
#endif
    const long long lo = (long long) num_on_grid * tid / nt, hi = (long long) num_on_grid * (tid + 1) / nt;
    long long c = 0;
    for(long long i = lo; i < hi; i++) {if(i > 0 && pm_nonperiodic_new_cell((int) i)) {c++;}}
    block_new[tid + 1] = c;
#ifdef _OPENMP
#pragma omp barrier
#pragma omp single
#endif
    {for(int b = 1; b <= nt; b++) {block_new[b] += block_new[b - 1];} nthreads_used = nt;}
    long long k = block_new[tid];   /* new cells in (0, lo) */
    for(long long i = lo; i < hi; i++)
      {
        const int is_new = pm_nonperiodic_new_cell((int) i);
        if(i > 0 && is_new) {k++;}
        part[part_sortindex[i]].localindex = (int) k;
        if(is_new) {localfield_globalindex[k] = part[part_sortindex[i]].globalindex;}
      }
  }
  const long num_field_points = (long) block_new[nthreads_used] + 1;
  for(long f = 0; f < num_field_points; f++)
    {
      const int task = slab_to_task[localfield_globalindex[f] / (GRID * GRID2)];
      if(localfield_count[task] == 0) {localfield_first[task] = f;}
      localfield_count[task]++;
    }
  return num_field_points;
}

/*! Zero n elements of a non-periodic mesh array on all threads when large. */
static void pm_nonperiodic_zero(d_fftw_real *a, ptrdiff_t n)
{
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(ptrdiff_t k = 0; k < n; k++) {a[k] = 0;}
}

/*! Copy n mesh elements between non-periodic slab arrays on all threads when large. */
static void pm_nonperiodic_copy_grid(fftw_real *dst, const fftw_real *src, ptrdiff_t n)
{
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(ptrdiff_t k = 0; k < n; k++) {dst[k] = src[k];}
}

/*! Scatter one peer's deduplicated field values into the local FFT slab (distinct offsets within one peer list). */
static void pm_nonperiodic_scatter_into_slab(d_fftw_real *grid, const d_fftw_real *data,
                                             const large_array_offset *globalindex, int n)
{
  const large_array_offset base = first_slab_of_task[ThisTask] * GRID * ((large_array_offset) GRID2);
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(int k = 0; k < n; k++) {grid[globalindex[k] - base] += data[k];}
}

/*! Scatter one peer's deduplicated field values into the local FFT slab using pre-subtracted offsets. */
static void pm_nonperiodic_scatter_into_slab_off(d_fftw_real *grid, const d_fftw_real *data,
                                                 const large_array_offset *slab_off, int n)
{
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(int k = 0; k < n; k++) {grid[slab_off[k]] += data[k];}
}

/*! Gather one peer's requested mesh cells from the local FFT slab into `dst`. */
static void pm_nonperiodic_gather_from_slab(fftw_real *dst, const fftw_real *grid,
                                            const large_array_offset *globalindex, int n)
{
  const large_array_offset base = first_slab_of_task[ThisTask] * GRID * ((large_array_offset) GRID2);
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(int k = 0; k < n; k++) {dst[k] = grid[globalindex[k] - base];}
}

/*! Parallel bounds check that every required local particle lies within [Xmintot, Xmaxtot].
 *  Prints the lowest-index offending particle deterministically and returns 1 if any rank fails. */
static int pm_nonperiodic_check_bounds(int grnr)
{
  /* Collective 32-bit cell-list representability check: part_sortindex and localfield_offset are int,
   * so 8*NumPart must fit in INT_MAX on every rank before allocating or filling part[]. */
  int idx_overflow = (NumPart < 0 || (long long) NumPart > (long long) (INT_MAX / 8)) ? 1 : 0;
  int any_idx_overflow = 0;
  MPI_Allreduce(&idx_overflow, &any_idx_overflow, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  if(any_idx_overflow)
    {
      if(idx_overflow)
        {
          char msg[256];
          snprintf(msg, sizeof(msg),
                   "pm_nonperiodic_check_bounds: task %d NumPart=%d exceeds 8*NumPart <= INT_MAX cell-list limit",
                   ThisTask, NumPart);
          gizmo_request_controlled_stop(90000006, msg, __FILE__, __LINE__, __FUNCTION__);
        }
      gizmo_exit_bad_stop_if_requested("pm_nonperiodic_check_bounds:index_range");
      return 1;
    }

  long flag = 0;
  int first_bad = INT_MAX;
  if(!gpu_pm_check_bounds(grnr, &flag, &first_bad))
    {
      flag = 0;
      first_bad = INT_MAX;
      const int threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) NumPart);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:flag) reduction(min:first_bad) if(threaded)
#endif
      for(int i = 0; i < NumPart; i++)
        {
#ifdef PM_PLACEHIGHRESREGION
          if(grnr == 0 || (grnr == 1 && pmforce_is_particle_high_res(P[i].Type, P[i].Pos)))
#endif
          {
            for(int j = 0; j < 3; j++)
              {
                if(P[i].Pos[j] < All.Xmintot[grnr][j] || P[i].Pos[j] > All.Xmaxtot[grnr][j])
                  {
                    if(i < first_bad) {first_bad = i;}
                    flag++;
                    break;
                  }
              }
          }
        }
    }
  if(flag > 0 && first_bad < NumPart)
    {
      printf("Particle Id=%llu on task=%d with coordinates (%g|%g|%g) lies outside PM mesh.\nStopping\n",
             (unsigned long long) P[first_bad].ID, ThisTask,
             P[first_bad].Pos[0], P[first_bad].Pos[1], P[first_bad].Pos[2]);
      fflush(stdout);
    }
  long flagsum = 0;
  MPI_Allreduce(&flag, &flagsum, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  if(flagsum > 0)
    {
      if(ThisTask == 0)
	{
	  printf("In total %ld particles were outside allowed range.\n", flagsum);
	  fflush(stdout);
	}
      return 1;
    }
  return 0;
}

/*! Build the 8-corner CIC cell list `part[0..num_on_grid)` in exact particle order, deduplicate into
 *  strictly-increasing `globalindex` order (`localfield_globalindex`), and link `part[].localindex`
 *  + `localfield_{first,count,offset}`.
 *  Fast path: when the rank's integer cell bounding box is compact (<= 8M cells and <= 2*num_on_grid),
 *  marks touched corners directly in L2/L3 cache with atomic byte writes and prefix-sums in
 *  lexicographic (x, y, z) order — identical bit-for-bit to sorting `part_sortindex`, bypassing the
 *  O(N log N) indirect mergesort completely. Falls back cleanly to `mysort_pmnonperiodic` otherwise. */
static void pm_nonperiodic_build_and_link_cells(int grnr, int skip_type0, double to_slab_fac,
                                                long *num_on_grid_out, long *num_field_points_out,
                                                large_array_offset **localfield_globalindex_out,
                                                d_fftw_real **localfield_d_data_out,
                                                int **localfield_first_out, int **localfield_count_out,
                                                int **localfield_offset_out, int **localfield_recv_out,
                                                const GpuPmMesh *gpu_mesh = NULL)
{
  const double c0 = All.Corner[grnr][0], c1 = All.Corner[grnr][1], c2 = All.Corner[grnr][2];
  const double u0 = All.UpperCorner[grnr][0], u1 = All.UpperCorner[grnr][1], u2 = All.UpperCorner[grnr][2];
  const int threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) NumPart);
  int nblk = 1;
#ifdef _OPENMP
  if(threaded) {nblk = omp_get_max_threads();}
#endif
  if(nblk < 1) {nblk = 1;}
  if(nblk > PM_NONPERIODIC_MAX_BLOCKS) {nblk = PM_NONPERIODIC_MAX_BLOCKS;}

  long blk_off[PM_NONPERIODIC_MAX_BLOCKS + 1] = {0};
  int ix_min = INT_MAX, iy_min = INT_MAX, iz_min = INT_MAX;
  int ix_max = -1, iy_max = -1, iz_max = -1;

  /* Fixed logical block partitioning [0..nblk): immune to OpenMP dynamic team-size changes between passes. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nblk) reduction(min:ix_min,iy_min,iz_min) reduction(max:ix_max,iy_max,iz_max) if(!gpu_mesh && threaded && nblk > 1)
#endif
  for(int blk = 0; blk < (gpu_mesh ? 0 : nblk); blk++)
    {
      const int lo = (int)((long long) NumPart * blk / nblk);
      const int hi = (int)((long long) NumPart * (blk + 1) / nblk);
      long cnt = 0;
      for(int i = lo; i < hi; i++)
        {
          if(skip_type0 && P[i].Type == 0) {continue;}
          const double px = P[i].Pos[0], py = P[i].Pos[1], pz = P[i].Pos[2];
          if(px < c0 || px >= u0 || py < c1 || py >= u1 || pz < c2 || pz >= u2) {continue;}
          const int sx = (int) (to_slab_fac * (px - c0));
          const int sy = (int) (to_slab_fac * (py - c1));
          const int sz = (int) (to_slab_fac * (pz - c2));
          if(sx < ix_min) {ix_min = sx;} if(sx > ix_max) {ix_max = sx;}
          if(sy < iy_min) {iy_min = sy;} if(sy > iy_max) {iy_max = sy;}
          if(sz < iz_min) {iz_min = sz;} if(sz > iz_max) {iz_max = sz;}
          cnt++;
        }
      blk_off[(size_t)blk + 1] = cnt;
    }
  for(int b = 1; b <= nblk; b++) {blk_off[(size_t)b] += blk_off[(size_t)b - 1];}

  const long npart_grid = blk_off[(size_t)nblk];
  const long num_on_grid = 8L * npart_grid;
  *num_on_grid_out = num_on_grid;

  int use_bbox = 0;
  int64_t dx_box = 0, dy_box = 0, dz_box = 0, bbox_vol = 0;
  uint8_t *mark = NULL;
  int *cell_id = NULL;
  if(npart_grid > 0 && ix_min >= 0 && iy_min >= 0 && iz_min >= 0
     && ix_max + 1 < GRID && iy_max + 1 < GRID && iz_max + 1 < GRID)
    {
      dx_box = (int64_t)ix_max - (int64_t)ix_min + 2;
      dy_box = (int64_t)iy_max - (int64_t)iy_min + 2;
      dz_box = (int64_t)iz_max - (int64_t)iz_min + 2;
      if(dx_box > 0 && dy_box > 0 && dz_box > 0 && dx_box <= GRID && dy_box <= GRID && dz_box <= GRID)
        {
          bbox_vol = dx_box * dy_box * dz_box;
          if(bbox_vol <= 8388608LL && bbox_vol <= 2LL * (int64_t)num_on_grid)
            {
              mark = (uint8_t *) calloc((size_t)bbox_vol, sizeof(uint8_t));
              cell_id = (int *) malloc((size_t)bbox_vol * sizeof(int));
              if(mark && cell_id) {use_bbox = 1;}
              else {free(mark); free(cell_id); mark = NULL; cell_id = NULL;}
            }
        }
    }

  /* Collective arena preflight for mysort_pmnonperiodic's scratch buffer on non-bbox ranks. */
  {
    const size_t sort_need = (gpu_mesh || use_bbox) ? 0 : gizmo_mymalloc_rounded_size((size_t) num_on_grid * sizeof(int));
    const int sort_blocks = (gpu_mesh || use_bbox) ? 0 : 1;
    if(!gizmo_alloc_fits_all_ranks(sort_need, sort_blocks))
      {
        free(cell_id);
        free(mark);
        char pm_oom[384];
        snprintf(pm_oom, sizeof(pm_oom),
                 "pm_nonperiodic_build_and_link_cells: sort scratch arena preflight failed (OOM): "
                 "num_on_grid=%ld, rounded=%g MB, blocks=%d",
                 num_on_grid, (double) sort_need / (1024.0 * 1024.0), sort_blocks);
        gizmo_request_controlled_stop(90000093, pm_oom, __FILE__, __LINE__, __FUNCTION__);
        gizmo_exit_bad_stop_if_requested("pm_nonperiodic:sort_arena");
      }
  }

  long num_field_points = 0;
  const int64_t yz_stride = use_bbox ? (dy_box * dz_box) : 0;
  int box_threaded = 0, bblk = 1;
  long box_off[PM_NONPERIODIC_MAX_BLOCKS + 1] = {0};

  if(gpu_mesh)
    {
      num_field_points = gpu_pm_mesh_count(gpu_mesh);
    }
  else if(use_bbox)
    {
      const int use_atomics = (threaded && nblk > 1) ? 1 : 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nblk) if(use_atomics)
#endif
      for(int blk = 0; blk < nblk; blk++)
        {
          const int lo = (int)((long long) NumPart * blk / nblk);
          const int hi = (int)((long long) NumPart * (blk + 1) / nblk);
          long out_idx = 8L * blk_off[(size_t)blk];
          for(int i = lo; i < hi; i++)
            {
              if(skip_type0 && P[i].Type == 0) {continue;}
              const double px = P[i].Pos[0], py = P[i].Pos[1], pz = P[i].Pos[2];
              if(px < c0 || px >= u0 || py < c1 || py >= u1 || pz < c2 || pz >= u2) {continue;}
              const int sx = (int) (to_slab_fac * (px - c0));
              const int sy = (int) (to_slab_fac * (py - c1));
              const int sz = (int) (to_slab_fac * (pz - c2));
              const int64_t bx0 = (int64_t)(sx - ix_min);
              const int64_t by0 = (int64_t)(sy - iy_min);
              const int64_t bz0 = (int64_t)(sz - iz_min);
              for(int xx = 0; xx < 2; xx++)
                {
                  const int slab_xx = sx + xx;
                  const int64_t bx_off = (bx0 + xx) * yz_stride;
                  for(int yy = 0; yy < 2; yy++)
                    {
                      const int slab_yy = sy + yy;
                      const int64_t bxy_off = bx_off + (by0 + yy) * dz_box;
                      const large_array_offset g_xy = ((large_array_offset) GRID2)
                                                    * ((large_array_offset) GRID * (large_array_offset) slab_xx
                                                       + (large_array_offset) slab_yy);
                      for(int zz = 0; zz < 2; zz++)
                        {
                          const int slab_zz = sz + zz;
                          part[out_idx].partindex = (i << 3) + (xx << 2) + (yy << 1) + zz;
                          part[out_idx].globalindex = g_xy + (large_array_offset) slab_zz;
                          out_idx++;
                          const int64_t b = bxy_off + (bz0 + zz);
                          if(use_atomics)
                            {
#ifdef _OPENMP
#pragma omp atomic write
#endif
                              mark[b] = 1;
                            }
                          else {mark[b] = 1;}
                        }
                    }
                }
            }
        }

      /* Prefix sum over bbox_vol in lexicographic (x, y, z) order == sorted globalindex order. */
      box_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) bbox_vol);
#ifdef _OPENMP
      if(box_threaded) {bblk = omp_get_max_threads();}
#endif
      if(bblk < 1) {bblk = 1;}
      if(bblk > PM_NONPERIODIC_MAX_BLOCKS) {bblk = PM_NONPERIODIC_MAX_BLOCKS;}
      for(int q = 0; q <= bblk; q++) {box_off[q] = 0;}
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(bblk) if(box_threaded && bblk > 1)
#endif
      for(int blk = 0; blk < bblk; blk++)
        {
          const int64_t lo = bbox_vol * blk / bblk, hi = bbox_vol * (blk + 1) / bblk;
          long c = 0;
          for(int64_t b = lo; b < hi; b++) {c += (long)mark[b];}
          box_off[(size_t)blk + 1] = c;
        }
      for(int q = 1; q <= bblk; q++) {box_off[(size_t)q] += box_off[(size_t)q - 1];}
      num_field_points = box_off[(size_t)bblk];
    }
  else
    {
      /* Fallback: fixed-block parallel build of part[] + part_sortindex[], then mysort_pmnonperiodic + count. */
      if(npart_grid > 0)
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nblk) if(threaded && nblk > 1)
#endif
          for(int blk = 0; blk < nblk; blk++)
            {
              const int lo = (int)((long long) NumPart * blk / nblk);
              const int hi = (int)((long long) NumPart * (blk + 1) / nblk);
              long out_idx = 8L * blk_off[(size_t)blk];
              for(int i = lo; i < hi; i++)
                {
                  if(skip_type0 && P[i].Type == 0) {continue;}
                  const double px = P[i].Pos[0], py = P[i].Pos[1], pz = P[i].Pos[2];
                  if(px < c0 || px >= u0 || py < c1 || py >= u1 || pz < c2 || pz >= u2) {continue;}
                  const int sx = (int) (to_slab_fac * (px - c0));
                  const int sy = (int) (to_slab_fac * (py - c1));
                  const int sz = (int) (to_slab_fac * (pz - c2));
                  for(int xx = 0; xx < 2; xx++)
                    for(int yy = 0; yy < 2; yy++)
                      for(int zz = 0; zz < 2; zz++)
                        {
                          const large_array_offset slab_xx = (large_array_offset)(sx + xx);
                          const large_array_offset slab_yy = (large_array_offset)(sy + yy);
                          const large_array_offset slab_zz = (large_array_offset)(sz + zz);
                          part[out_idx].partindex = (i << 3) + (xx << 2) + (yy << 1) + zz;
                          part[out_idx].globalindex = ((large_array_offset) GRID2) * ((large_array_offset) GRID * slab_xx + slab_yy) + slab_zz;
                          part_sortindex[out_idx] = (int) out_idx;
                          out_idx++;
                        }
                }
            }
        }
      mysort_pmnonperiodic(part_sortindex, num_on_grid, sizeof(int), pm_nonperiodic_compare_sortindex);
      num_field_points = pm_nonperiodic_count_field_points(num_on_grid);
    }

  /* Collective arena preflight for the 6 localfield_* buffers on all ranks (bbox and sort paths). */
  {
    const size_t lf_need = gizmo_mymalloc_rounded_size((size_t) num_field_points * sizeof(large_array_offset))
                         + gizmo_mymalloc_rounded_size((size_t) num_field_points * sizeof(d_fftw_real))
                         + 4 * gizmo_mymalloc_rounded_size((size_t) NTask * sizeof(int));
    if(!gizmo_alloc_fits_all_ranks(lf_need, 6))
      {
        free(cell_id);
        free(mark);
        char pm_oom[384];
        snprintf(pm_oom, sizeof(pm_oom),
                 "pm_nonperiodic_build_and_link_cells: localfield arena preflight failed (OOM): "
                 "num_field_points=%ld, NTask=%d, rounded=%g MB, blocks=6",
                 num_field_points, NTask, (double) lf_need / (1024.0 * 1024.0));
        gizmo_request_controlled_stop(90000093, pm_oom, __FILE__, __LINE__, __FUNCTION__);
        gizmo_exit_bad_stop_if_requested("pm_nonperiodic:localfield_arena");
      }
  }

  large_array_offset *lf_gidx = (large_array_offset *) mymalloc("localfield_globalindex",
                                num_field_points * sizeof(large_array_offset));
  d_fftw_real *lf_data = (d_fftw_real *) mymalloc("localfield_d_data", num_field_points * sizeof(d_fftw_real));
  int *lf_first  = (int *) mymalloc("localfield_first", NTask * sizeof(int));
  int *lf_count  = (int *) mymalloc("localfield_count", NTask * sizeof(int));
  int *lf_offset = (int *) mymalloc("localfield_offset", NTask * sizeof(int));
  int *lf_recv   = (int *) mymalloc("localfield_recv", NTask * sizeof(int));

  if(gpu_mesh)
    {
      gpu_pm_mesh_export(gpu_mesh, lf_gidx, sizeof(*lf_gidx), lf_data, slab_to_task, lf_first, lf_count);
    }
  else if(use_bbox)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(bblk) if(box_threaded && bblk > 1)
#endif
      for(int blk = 0; blk < bblk; blk++)
        {
          const int64_t lo = bbox_vol * blk / bblk, hi = bbox_vol * (blk + 1) / bblk;
          long k = box_off[(size_t)blk];
          for(int64_t b = lo; b < hi; b++)
            {
              if(!mark[b]) {continue;}
              cell_id[b] = (int) k;
              const int64_t sx_rel = b / yz_stride;
              const int64_t rem    = b - sx_rel * yz_stride;
              const int64_t sy_rel = rem / dz_box;
              const int64_t sz_rel = rem - sy_rel * dz_box;
              const large_array_offset gx = (large_array_offset)(ix_min + (int)sx_rel);
              const large_array_offset gy = (large_array_offset)(iy_min + (int)sy_rel);
              const large_array_offset gz = (large_array_offset)(iz_min + (int)sz_rel);
              lf_gidx[k] = ((large_array_offset) GRID2) * ((large_array_offset) GRID * gx + gy) + gz;
              k++;
            }
        }

      for(int t = 0; t < NTask; t++) {lf_first[t] = 0; lf_count[t] = 0;}
      for(long f = 0; f < num_field_points; f++)
        {
          const int task = slab_to_task[lf_gidx[f] / ((large_array_offset) GRID * (large_array_offset) GRID2)];
          if(lf_count[task] == 0) {lf_first[task] = (int) f;}
          lf_count[task]++;
        }

      /* Write part[].localindex directly from cell_id[] in parallel. */
      const int link_threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) npart_grid);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(link_threaded)
#endif
      for(long p = 0; p < npart_grid; p++)
        {
          const long base_k = 8L * p;
          const int pid = (part[base_k].partindex >> 3);
          const int sx = (int) (to_slab_fac * (P[pid].Pos[0] - c0));
          const int sy = (int) (to_slab_fac * (P[pid].Pos[1] - c1));
          const int sz = (int) (to_slab_fac * (P[pid].Pos[2] - c2));
          const int64_t bx0 = (int64_t)(sx - ix_min);
          const int64_t by0 = (int64_t)(sy - iy_min);
          const int64_t bz0 = (int64_t)(sz - iz_min);
          for(int xx = 0; xx < 2; xx++)
            {
              const int64_t bx_off = (bx0 + xx) * yz_stride;
              for(int yy = 0; yy < 2; yy++)
                {
                  const int64_t bxy_off = bx_off + (by0 + yy) * dz_box;
                  for(int zz = 0; zz < 2; zz++)
                    {
                      part[base_k + (xx << 2) + (yy << 1) + zz].localindex = cell_id[bxy_off + (bz0 + zz)];
                    }
                }
            }
        }
      free(cell_id);
      free(mark);
    }
  else
    {
      num_field_points = pm_nonperiodic_link_field_points(num_on_grid, lf_gidx, lf_first, lf_count);
    }

  lf_offset[0] = 0;
  for(int t = 1; t < NTask; t++) {lf_offset[t] = lf_offset[t - 1] + lf_count[t - 1];}

  *num_field_points_out       = num_field_points;
  *localfield_globalindex_out = lf_gidx;
  *localfield_d_data_out      = lf_data;
  *localfield_first_out       = lf_first;
  *localfield_count_out       = lf_count;
  *localfield_offset_out      = lf_offset;
  *localfield_recv_out        = lf_recv;
}

/*! Persistent sparse P2P exchange plan for one PM pass: exchanges `localfield_globalindex` ONCE via
 *  `gizmo_mpi_alltoallv_p2p_with_reqs` (skipping zero-count peers and auto-chunking past 1 GiB),
 *  pre-subtracts the local slab base offset, and reuses the offsets across density scatter and all
 *  subsequent potential / force / tidal gathers. Falls back cleanly to the hypercube schedule if
 *  total element counts exceed INT_MAX or non-throwing host allocation fails on any rank. */
struct pm_nonperiodic_p2p_plan {
  int active;
  int total_recv;
  int *recv_displs;
  large_array_offset *import_slab_off;
  d_fftw_real *import_buf;
  MPI_Request *reqs;
  size_t reqs_cap;
};

static void pm_nonperiodic_p2p_plan_free(struct pm_nonperiodic_p2p_plan *pl)
{
  free(pl->reqs);
  free(pl->import_buf);
  free(pl->import_slab_off);
  free(pl->recv_displs);
  pl->reqs = NULL;
  pl->import_buf = NULL;
  pl->import_slab_off = NULL;
  pl->recv_displs = NULL;
  pl->reqs_cap = 0;
  pl->total_recv = 0;
  pl->active = 0;
}

static void pm_nonperiodic_p2p_plan_init(struct pm_nonperiodic_p2p_plan *pl,
                                         const large_array_offset *localfield_globalindex,
                                         const int *localfield_count,
                                         const int *localfield_offset,
                                         const int *localfield_recv)
{
  pl->active = 0;
  pl->total_recv = 0;
  pl->recv_displs = NULL;
  pl->import_slab_off = NULL;
  pl->import_buf = NULL;
  pl->reqs = NULL;
  pl->reqs_cap = 0;
  if(NTask <= 1) {return;}

  uint64_t tot_send = 0, tot_recv = 0;
  int ok = 1;
  for(int t = 0; t < NTask; t++)
    {
      if(localfield_count[t] < 0 || localfield_recv[t] < 0) {ok = 0; break;}
      tot_send += (uint64_t) localfield_count[t];
      tot_recv += (uint64_t) localfield_recv[t];
    }
  static constexpr uint64_t PM_NONPERIODIC_P2P_CAP_BYTES = 256ULL * 1024ULL * 1024ULL;
  const uint64_t per_recv_bytes = (uint64_t) sizeof(large_array_offset) + (uint64_t) sizeof(d_fftw_real);
  if(tot_send > (uint64_t) INT_MAX || tot_recv > (uint64_t) INT_MAX
     || tot_recv > PM_NONPERIODIC_P2P_CAP_BYTES / per_recv_bytes) {ok = 0;}

  uint64_t reqs_idx = 0, reqs_val = 0, max_reqs = 0;
  if(ok)
    {
      reqs_idx = gizmo_mpi_alltoallv_p2p_req_count(localfield_count, localfield_recv,
                                                   sizeof(large_array_offset), MPI_COMM_WORLD);
      reqs_val = gizmo_mpi_alltoallv_p2p_req_count(localfield_count, localfield_recv,
                                                   sizeof(d_fftw_real), MPI_COMM_WORLD);
      if(reqs_idx == UINT64_MAX || reqs_val == UINT64_MAX) {ok = 0;}
      else
        {
          max_reqs = (reqs_idx > reqs_val) ? reqs_idx : reqs_val;
          if(max_reqs > (uint64_t) INT_MAX) {ok = 0;}
        }
    }

  if(ok)
    {
      pl->recv_displs = (int *) malloc((size_t) NTask * sizeof(int));
      if(!pl->recv_displs) {ok = 0;}
      if(ok && tot_recv > 0)
        {
          pl->import_slab_off = (large_array_offset *) malloc((size_t) tot_recv * sizeof(large_array_offset));
          pl->import_buf      = (d_fftw_real *) malloc((size_t) tot_recv * sizeof(d_fftw_real));
          if(!pl->import_slab_off || !pl->import_buf) {ok = 0;}
        }
      if(ok && max_reqs > 2048ULL)
        {
          pl->reqs = (MPI_Request *) malloc((size_t) max_reqs * sizeof(MPI_Request));
          if(!pl->reqs) {ok = 0;}
          else {pl->reqs_cap = (size_t) max_reqs;}
        }
    }

  int all_ok = 0;
  MPI_Allreduce(&ok, &all_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  if(!all_ok)
    {
      pm_nonperiodic_p2p_plan_free(pl);
      /* Collective arena preflight for the pairwise hypercube fallback's two mymalloc buffers. */
      size_t max_peer_recv = 0;
      for(int t = 0; t < NTask; t++)
        {
          if(t != ThisTask && localfield_recv[t] > 0 && (size_t) localfield_recv[t] > max_peer_recv)
            {max_peer_recv = (size_t) localfield_recv[t];}
        }
      const size_t val_elem = (sizeof(d_fftw_real) > sizeof(fftw_real)) ? sizeof(d_fftw_real) : sizeof(fftw_real);
      const size_t fallback_need = gizmo_mymalloc_rounded_size(max_peer_recv * val_elem)
                                 + gizmo_mymalloc_rounded_size(max_peer_recv * sizeof(large_array_offset));
      if(!gizmo_alloc_fits_all_ranks(fallback_need, 2))
        {
          char pm_oom[384];
          snprintf(pm_oom, sizeof(pm_oom),
                   "pm_nonperiodic_p2p_plan_init: pairwise fallback arena preflight failed (OOM): "
                   "max_peer_recv=%zu, rounded=%g MB, blocks=2",
                   max_peer_recv, (double) fallback_need / (1024.0 * 1024.0));
          gizmo_request_controlled_stop(90000093, pm_oom, __FILE__, __LINE__, __FUNCTION__);
          gizmo_exit_bad_stop_if_requested("pm_nonperiodic:fallback_arena");
        }
      return;
    }

  pl->total_recv = (int) tot_recv;
  for(int t = 0, off = 0; t < NTask; t++)
    {
      pl->recv_displs[t] = off;
      off += localfield_recv[t];
    }

  gizmo_mpi_alltoallv_p2p_with_reqs(localfield_globalindex, localfield_count, localfield_offset,
                                    pl->import_slab_off, localfield_recv, pl->recv_displs,
                                    sizeof(large_array_offset), MPI_COMM_WORLD, pl->reqs, pl->reqs_cap);

  if(pl->total_recv > 0)
    {
      const large_array_offset base = first_slab_of_task[ThisTask] * ((large_array_offset) GRID) * ((large_array_offset) GRID2);
      const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) pl->total_recv);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
      for(int k = 0; k < pl->total_recv; k++) {pl->import_slab_off[k] -= base;}
    }
  pl->active = 1;
}

/*! Overflow-safe chunked pairwise MPI_Sendrecv for the hypercube fallback path (never narrows count*elem_size to int). */
static void pm_nonperiodic_sendrecv_chunked(const void *sendbuf, int sendcount,
                                            void *recvbuf, int recvcount,
                                            size_t elem_size, int peer, int tag)
{
  const uint64_t max_chunk = GIZMO_ALLTOALLV_P2P_CHUNK_BYTES;
  uint64_t srem = (sendcount > 0) ? ((uint64_t) sendcount * (uint64_t) elem_size) : 0ULL;
  uint64_t rrem = (recvcount > 0) ? ((uint64_t) recvcount * (uint64_t) elem_size) : 0ULL;
  const char *sp = (const char *) sendbuf;
  char *rp = (char *) recvbuf;
  MPI_Status status;
  while(srem > 0ULL || rrem > 0ULL)
    {
      const int schunk = (srem > max_chunk) ? (int) max_chunk : (int) srem;
      const int rchunk = (rrem > max_chunk) ? (int) max_chunk : (int) rrem;
      MPI_Sendrecv((void *) sp, schunk, MPI_BYTE, peer, tag,
                   (void *) rp, rchunk, MPI_BYTE, peer, tag,
                   MPI_COMM_WORLD, &status);
      sp += (size_t) schunk; srem -= (uint64_t) schunk;
      rp += (size_t) rchunk; rrem -= (uint64_t) rchunk;
    }
}

/*! Exchange local CIC densities and accumulate into `d_rhogrid` in exact `ThisTask ^ level` XOR order. */
static void pm_nonperiodic_scatter_density(const struct pm_nonperiodic_p2p_plan *pl,
                                           d_fftw_real *dst_grid,
                                           const d_fftw_real *localfield_d_data,
                                           const large_array_offset *localfield_globalindex,
                                           const int *localfield_count,
                                           const int *localfield_offset,
                                           const int *localfield_recv)
{
  if(pl && pl->active)
    {
      gizmo_mpi_alltoallv_p2p_with_reqs(localfield_d_data, localfield_count, localfield_offset,
                                        pl->import_buf, localfield_recv, pl->recv_displs,
                                        sizeof(d_fftw_real), MPI_COMM_WORLD, pl->reqs, pl->reqs_cap);
      for(int level = 0; level < (1 << PTask); level++)
        {
          const int recvTask = ThisTask ^ level;
          if(recvTask < NTask && localfield_recv[recvTask] > 0)
            {
              const int rdisp = pl->recv_displs[recvTask];
              pm_nonperiodic_scatter_into_slab_off(dst_grid, pl->import_buf + rdisp,
                                                   pl->import_slab_off + rdisp, localfield_recv[recvTask]);
            }
        }
      return;
    }

  for(int level = 0; level < (1 << PTask); level++)
    {
      const int recvTask = ThisTask ^ level;
      if(recvTask < NTask)
        {
          d_fftw_real *import_d_data;
          large_array_offset *import_globalindex;
          if(level > 0)
            {
              import_d_data = (d_fftw_real *) mymalloc("import_d_data", (size_t) localfield_recv[recvTask] * sizeof(d_fftw_real));
              import_globalindex = (large_array_offset *) mymalloc("import_globalindex",
                                   (size_t) localfield_recv[recvTask] * sizeof(large_array_offset));
              if(localfield_count[recvTask] > 0 || localfield_recv[recvTask] > 0)
                {
                  pm_nonperiodic_sendrecv_chunked(localfield_d_data + localfield_offset[recvTask],
                                                  localfield_count[recvTask], import_d_data,
                                                  localfield_recv[recvTask], sizeof(d_fftw_real),
                                                  recvTask, TAG_NONPERIOD_A);
                  pm_nonperiodic_sendrecv_chunked(localfield_globalindex + localfield_offset[recvTask],
                                                  localfield_count[recvTask], import_globalindex,
                                                  localfield_recv[recvTask], sizeof(large_array_offset),
                                                  recvTask, TAG_NONPERIOD_B);
                }
            }
          else
            {
              import_d_data = (d_fftw_real *)(localfield_d_data + localfield_offset[ThisTask]);
              import_globalindex = (large_array_offset *)(localfield_globalindex + localfield_offset[ThisTask]);
            }
          pm_nonperiodic_scatter_into_slab(dst_grid, import_d_data, import_globalindex, localfield_recv[recvTask]);
          if(level > 0)
            {
              myfree(import_globalindex);
              myfree(import_d_data);
            }
        }
    }
}

/*! Gather requested mesh cells from `src_grid` back to each requesting rank into `localfield_data`. */
static void pm_nonperiodic_gather_field(const struct pm_nonperiodic_p2p_plan *pl,
                                        const fftw_real *src_grid,
                                        fftw_real *localfield_data,
                                        const large_array_offset *localfield_globalindex,
                                        const int *localfield_count,
                                        const int *localfield_offset,
                                        const int *localfield_recv)
{
  if(pl && pl->active)
    {
      if(pl->total_recv > 0)
        {
          const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) pl->total_recv);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
          for(int k = 0; k < pl->total_recv; k++) {pl->import_buf[k] = src_grid[pl->import_slab_off[k]];}
        }
      gizmo_mpi_alltoallv_p2p_with_reqs(pl->import_buf, localfield_recv, pl->recv_displs,
                                        localfield_data, localfield_count, localfield_offset,
                                        sizeof(fftw_real), MPI_COMM_WORLD, pl->reqs, pl->reqs_cap);
      return;
    }

  for(int level = 0; level < (1 << PTask); level++)
    {
      const int recvTask = ThisTask ^ level;
      if(recvTask < NTask)
        {
          fftw_real *import_data;
          large_array_offset *import_globalindex;
          if(level > 0)
            {
              import_data = (fftw_real *) mymalloc("import_data", (size_t) localfield_recv[recvTask] * sizeof(fftw_real));
              import_globalindex = (large_array_offset *) mymalloc("import_globalindex",
                                   (size_t) localfield_recv[recvTask] * sizeof(large_array_offset));
              if(localfield_count[recvTask] > 0 || localfield_recv[recvTask] > 0)
                {
                  pm_nonperiodic_sendrecv_chunked(localfield_globalindex + localfield_offset[recvTask],
                                                  localfield_count[recvTask], import_globalindex,
                                                  localfield_recv[recvTask], sizeof(large_array_offset),
                                                  recvTask, TAG_NONPERIOD_C);
                }
            }
          else
            {
              import_data = localfield_data + localfield_offset[ThisTask];
              import_globalindex = (large_array_offset *)(localfield_globalindex + localfield_offset[ThisTask]);
            }
          pm_nonperiodic_gather_from_slab(import_data, src_grid, import_globalindex, localfield_recv[recvTask]);
          if(level > 0)
            {
              if(localfield_count[recvTask] > 0 || localfield_recv[recvTask] > 0)
                {
                  pm_nonperiodic_sendrecv_chunked(import_data, localfield_recv[recvTask],
                                                  localfield_data + localfield_offset[recvTask],
                                                  localfield_count[recvTask], sizeof(fftw_real),
                                                  recvTask, TAG_NONPERIOD_A);
                }
              myfree(import_globalindex);
              myfree(import_data);
            }
        }
    }
}

/*! Pack one gathered scalar component into slot `slot` of an interleaved `stride`-component array. */
static void pm_nonperiodic_pack_interleaved(fftw_real *dst_interleaved, int stride, int slot,
                                            const fftw_real *src, long n)
{
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(long f = 0; f < n; f++) {dst_interleaved[(size_t)f * (size_t)stride + (size_t)slot] = src[f];}
}

/*! Single-source-of-truth 4-point force stencil evaluator (preserves exact fftw_real difference before double scaling). */
static inline fftw_real pm_nonperiodic_stencil_force4(fftw_real pm1, fftw_real pp1,
                                                      fftw_real pm2, fftw_real pp2, double fac)
{
  return (fftw_real) (fac * ((4.0 / 3.0) * (pm1 - pp1) - (1.0 / 6.0) * (pm2 - pp2)));
}

/*! Single-source-of-truth 2nd-order diagonal tidal stencil evaluator (preserves exact fftw_real sum before double subtraction). */
static inline fftw_real pm_nonperiodic_stencil_tidal_diag(fftw_real pm1, fftw_real pp1,
                                                          fftw_real p0, double diag_prefac)
{
  return (fftw_real) (diag_prefac * (pm1 + pp1 - 2.0 * p0));
}

/*! Single-source-of-truth 2nd-order mixed tidal stencil evaluator (preserves exact left-to-right fftw_real sum/diff order). */
static inline fftw_real pm_nonperiodic_stencil_tidal_offdiag(fftw_real pmm, fftw_real ppp,
                                                             fftw_real pmp, fftw_real ppm, double offdiag_prefac)
{
  return (fftw_real) (offdiag_prefac * (pmm + ppp - pmp - ppm));
}

/*! 4-point finite-difference force stencil for dimension `dim` reading `pot_grid` into `out_grid`. */
static void pm_nonperiodic_diff_force(int dim, const fftw_real *pot_grid, fftw_real *out_grid, double fac)
{
  const long xx_lo = (slabstart_x > 2) ? (long) slabstart_x : 2;
  const long xx_hi = ((slabstart_x + nslab_x) < (GRID / 2 - 2)) ? (long) (slabstart_x + nslab_x) : (long) (GRID / 2 - 2);
  if(xx_hi <= xx_lo) {return;}
  const long long stencil_work = (long long) (xx_hi - xx_lo) * (GRID / 2 - 4) * (GRID / 2 - 4);
  const int stencil_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, stencil_work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(stencil_threaded)
#endif
  for(long xx_i = xx_lo; xx_i < xx_hi; xx_i++)
    for(long y = 2; y < GRID / 2 - 2; y++)
      {
        const long x = xx_i - slabstart_x;
        if(dim == 0)
          {
            const size_t base_y   = (size_t) (GRID / 2) * (x + y * nslab_x);
            const size_t base_yl  = (size_t) (GRID / 2) * (x + (y - 1) * nslab_x);
            const size_t base_yr  = (size_t) (GRID / 2) * (x + (y + 1) * nslab_x);
            const size_t base_yll = (size_t) (GRID / 2) * (x + (y - 2) * nslab_x);
            const size_t base_yrr = (size_t) (GRID / 2) * (x + (y + 2) * nslab_x);
            for(long z = 2; z < GRID / 2 - 2; z++)
              out_grid[base_y + z] = pm_nonperiodic_stencil_force4(pot_grid[base_yl + z], pot_grid[base_yr + z],
                                                                   pot_grid[base_yll + z], pot_grid[base_yrr + z], fac);
          }
        else if(dim == 1)
          {
            const size_t base_y   = (size_t) GRID2 * ((size_t) GRID * x + y);
            const size_t base_yl  = (size_t) GRID2 * ((size_t) GRID * x + (y - 1));
            const size_t base_yr  = (size_t) GRID2 * ((size_t) GRID * x + (y + 1));
            const size_t base_yll = (size_t) GRID2 * ((size_t) GRID * x + (y - 2));
            const size_t base_yrr = (size_t) GRID2 * ((size_t) GRID * x + (y + 2));
            for(long z = 2; z < GRID / 2 - 2; z++)
              out_grid[base_y + z] = pm_nonperiodic_stencil_force4(pot_grid[base_yl + z], pot_grid[base_yr + z],
                                                                   pot_grid[base_yll + z], pot_grid[base_yrr + z], fac);
          }
        else
          {
            const size_t base_y = (size_t) GRID2 * ((size_t) GRID * x + y);
            for(long z = 2; z < GRID / 2 - 2; z++)
              out_grid[base_y + z] = pm_nonperiodic_stencil_force4(pot_grid[base_y + z - 1], pot_grid[base_y + z + 1],
                                                                   pot_grid[base_y + z - 2], pot_grid[base_y + z + 2], fac);
          }
      }
}

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
/*! 2nd-order finite-difference tidal tensor stencil for component `dim` reading `pot_grid` into `out_grid`. */
static void pm_nonperiodic_diff_tidal(int dim, const fftw_real *pot_grid, fftw_real *out_grid,
                                      double diag_prefac, double offdiag_prefac)
{
  const long xx_lo = (slabstart_x > 2) ? (long) slabstart_x : 2;
  const long xx_hi = ((slabstart_x + nslab_x) < (GRID / 2 - 2)) ? (long) (slabstart_x + nslab_x) : (long) (GRID / 2 - 2);
  if(xx_hi <= xx_lo) {return;}
  const long long stencil_work = (long long) (xx_hi - xx_lo) * (GRID / 2 - 4) * (GRID / 2 - 4);
  const int stencil_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, stencil_work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(stencil_threaded)
#endif
  for(long xx = xx_lo; xx < xx_hi; xx++)
    for(long y = 2; y < GRID / 2 - 2; y++)
      {
        const long x = xx - slabstart_x;
        const long yl = y - 1, yr = y + 1;
        if(dim == 0)
          {
            const size_t base_y  = (size_t) (GRID / 2) * (x + y * nslab_x);
            const size_t base_yl = (size_t) (GRID / 2) * (x + yl * nslab_x);
            const size_t base_yr = (size_t) (GRID / 2) * (x + yr * nslab_x);
            for(long z = 2; z < GRID / 2 - 2; z++)
              out_grid[base_y + z] = pm_nonperiodic_stencil_tidal_diag(pot_grid[base_yl + z], pot_grid[base_yr + z],
                                                                       pot_grid[base_y + z], diag_prefac);
          }
        else if(dim == 1)
          {
            for(long z = 2; z < GRID / 2 - 2; z++)
              {
                const long zl = z - 1, zr = z + 1;
                out_grid[(size_t) nslab_x * (y + z * (GRID / 2)) + x] =
                  pm_nonperiodic_stencil_tidal_offdiag(
                    pot_grid[(size_t) nslab_x * (yl + zl * (GRID / 2)) + x],
                    pot_grid[(size_t) nslab_x * (yr + zr * (GRID / 2)) + x],
                    pot_grid[(size_t) nslab_x * (yl + zr * (GRID / 2)) + x],
                    pot_grid[(size_t) nslab_x * (yr + zl * (GRID / 2)) + x],
                    offdiag_prefac);
              }
          }
        else if(dim == 2)
          {
            const size_t base_y  = (size_t) (GRID / 2) * (x + y * nslab_x);
            const size_t base_yl = (size_t) (GRID / 2) * (x + yl * nslab_x);
            const size_t base_yr = (size_t) (GRID / 2) * (x + yr * nslab_x);
            for(long z = 2; z < GRID / 2 - 2; z++)
              {
                const long zl = z - 1, zr = z + 1;
                out_grid[base_y + z] =
                  pm_nonperiodic_stencil_tidal_offdiag(pot_grid[base_yl + zl], pot_grid[base_yr + zr],
                                                       pot_grid[base_yl + zr], pot_grid[base_yr + zl],
                                                       offdiag_prefac);
              }
          }
        else if(dim == 3)
          {
            const size_t base_y  = (size_t) GRID2 * ((size_t) GRID * x + y);
            const size_t base_yl = (size_t) GRID2 * ((size_t) GRID * x + yl);
            const size_t base_yr = (size_t) GRID2 * ((size_t) GRID * x + yr);
            for(long z = 2; z < GRID / 2 - 2; z++)
              out_grid[base_y + z] = pm_nonperiodic_stencil_tidal_diag(pot_grid[base_yl + z], pot_grid[base_yr + z],
                                                                       pot_grid[base_y + z], diag_prefac);
          }
        else if(dim == 4)
          {
            const size_t base_y  = (size_t) GRID2 * (y  + (size_t) x * GRID);
            const size_t base_yl = (size_t) GRID2 * (yl + (size_t) x * GRID);
            const size_t base_yr = (size_t) GRID2 * (yr + (size_t) x * GRID);
            for(long z = 2; z < GRID / 2 - 2; z++)
              {
                const long zl = z - 1, zr = z + 1;
                out_grid[base_y + z] =
                  pm_nonperiodic_stencil_tidal_offdiag(pot_grid[base_yl + zl], pot_grid[base_yr + zr],
                                                       pot_grid[base_yl + zr], pot_grid[base_yr + zl],
                                                       offdiag_prefac);
              }
          }
        else if(dim == 5)
          {
            const size_t base_y = (size_t) GRID2 * ((size_t) GRID * x + y);
            for(long z = 2; z < GRID / 2 - 2; z++)
              out_grid[base_y + z] = pm_nonperiodic_stencil_tidal_diag(pot_grid[base_y + z - 1], pot_grid[base_y + z + 1],
                                                                       pot_grid[base_y + z], diag_prefac);
          }
      }
}
#endif

/*! Shared +/-2-slab x-halo eligibility helper (single source of truth for both senders and receivers).
 *  Every finite-difference stencil reads/writes [2, GRID/2 - 2)^3, so only ranks owning slabs below GRID/2
 *  need halo slabs in [0, GRID/2) for offsets {-2, -1, +nslab_x, +nslab_x+1} (slots 0..3). */
static inline int pm_nonperiodic_task_wants_halo_slab(int t, int slot, int *glob_slab_out)
{
  if(t < 0 || t >= NTask || slabs_per_task[t] <= 0 || first_slab_of_task[t] >= GRID / 2) {return 0;}
  int gs = -1;
  if(slot == 0)      {gs = (int) first_slab_of_task[t] - 2;}
  else if(slot == 1) {gs = (int) first_slab_of_task[t] - 1;}
  else if(slot == 2) {gs = (int) (first_slab_of_task[t] + slabs_per_task[t]);}
  else if(slot == 3) {gs = (int) (first_slab_of_task[t] + slabs_per_task[t] + 1);}
  if(gs < 0 || gs >= GRID / 2) {return 0;}
  if(glob_slab_out) {*glob_slab_out = gs;}
  return 1;
}

enum PmNonperiodicEvalMode {
  PM_NP_EVAL_FORCE3 = 0,
  PM_NP_EVAL_TIDAL6 = 1,
  PM_NP_EVAL_FUSED9 = 2
};

/*! Evaluate 3 force, 6 tidal, or all 9 fused derivative components at one interior point
 *  (gx = slabstart_x + lx, y, z) in [2, GRID/2 - 2)^3 directly from untransposed `pot_grid` + 4 x-halo slabs,
 *  preserving exact legacy finite-difference operand order (bit-for-bit identical to transposed passes). */
static inline void pm_nonperiodic_eval_point_multi(enum PmNonperiodicEvalMode mode,
                                                   const fftw_real *pot_grid,
                                                   const fftw_real *const halo[4],
                                                   long lx, long y, long z,
                                                   double fac, double diag_prefac, double offdiag_prefac,
                                                   fftw_real *out)
{
  const size_t half = (size_t) (GRID / 2);
  /* Return fftw_real (matching pot_grid[] element type) so initial sums/differences execute in
   * fftw_real before promotion to double prefactors, matching pm_nonperiodic_diff_{force,tidal} bit-for-bit. */
  auto pot = [&](int dx, long yy, long zz) -> fftw_real {
    const long lxn = lx + dx;
    if(lxn >= 0 && lxn < (long) nslab_x)
      {
        return pot_grid[(size_t) GRID2 * ((size_t) GRID * (size_t) lxn + (size_t) yy) + (size_t) zz];
      }
    const int hslot = (lxn == -2) ? 0 : (lxn == -1) ? 1 : (lxn == (long) nslab_x) ? 2 : 3;
    return halo[hslot][(size_t) yy * half + (size_t) zz];
  };

  int off = 0;
  if(mode == PM_NP_EVAL_FORCE3 || mode == PM_NP_EVAL_FUSED9)
    {
      out[0] = pm_nonperiodic_stencil_force4(pot(-1, y, z), pot(1, y, z), pot(-2, y, z), pot(2, y, z), fac);
      out[1] = pm_nonperiodic_stencil_force4(pot(0, y - 1, z), pot(0, y + 1, z), pot(0, y - 2, z), pot(0, y + 2, z), fac);
      out[2] = pm_nonperiodic_stencil_force4(pot(0, y, z - 1), pot(0, y, z + 1), pot(0, y, z - 2), pot(0, y, z + 2), fac);
      off = 3;
    }
  if(mode == PM_NP_EVAL_TIDAL6 || mode == PM_NP_EVAL_FUSED9)
    {
      const fftw_real p0 = pot(0, y, z);
      out[off + 0] = pm_nonperiodic_stencil_tidal_diag(pot(-1, y, z), pot(1, y, z), p0, diag_prefac);
      /* Matches pm_nonperiodic_diff_tidal(1) in Az layout (y_Az = orig_y, z_Az = orig_x). */
      out[off + 1] = pm_nonperiodic_stencil_tidal_offdiag(pot(-1, y - 1, z), pot(1, y + 1, z),
                                                          pot(1, y - 1, z), pot(-1, y + 1, z), offdiag_prefac);
      /* Matches pm_nonperiodic_diff_tidal(2) in A layout (y_A = orig_x, z_A = orig_z). */
      out[off + 2] = pm_nonperiodic_stencil_tidal_offdiag(pot(-1, y, z - 1), pot(1, y, z + 1),
                                                          pot(-1, y, z + 1), pot(1, y, z - 1), offdiag_prefac);
      out[off + 3] = pm_nonperiodic_stencil_tidal_diag(pot(0, y - 1, z), pot(0, y + 1, z), p0, diag_prefac);
      out[off + 4] = pm_nonperiodic_stencil_tidal_offdiag(pot(0, y - 1, z - 1), pot(0, y + 1, z + 1),
                                                          pot(0, y - 1, z + 1), pot(0, y + 1, z - 1), offdiag_prefac);
      out[off + 5] = pm_nonperiodic_stencil_tidal_diag(pot(0, y, z - 1), pot(0, y, z + 1), p0, diag_prefac);
    }
}

static constexpr size_t PM_NONPERIODIC_BATCHED_CAP_BYTES = 256ULL * 1024ULL * 1024ULL;

/*! Collective +/-2-slab x-halo exchange + single-pass sparse stencil evaluation + single batched
 *  multi-component P2P gather directly into `*recv_multi_out` (caller frees with `free()`).
 *  Leaves `pot_grid` (`rhogrid`) completely unmodified (eliminating all 3D transposes and grid copies).
 *  Returns 1 on collective success (all ranks), 0 on collective fallback to legacy transpose+gather. */
static int pm_nonperiodic_halo_eval_and_gather(enum PmNonperiodicEvalMode mode,
                                               const fftw_real *pot_grid,
                                               double fac, double diag_prefac, double offdiag_prefac,
                                               long num_field_points,
                                               const struct pm_nonperiodic_p2p_plan *pl,
                                               const large_array_offset *localfield_globalindex,
                                               const int *localfield_count,
                                               const int *localfield_offset,
                                               const int *localfield_recv,
                                               fftw_real **recv_multi_out)
{
  *recv_multi_out = NULL;
  const int stride = (mode == PM_NP_EVAL_FUSED9) ? 9 : ((mode == PM_NP_EVAL_TIDAL6) ? 6 : 3);
  const size_t elem_bytes = (size_t) stride * sizeof(fftw_real);

  /* Single-rank fast path: zero MPI halo exchange or Alltoallv needed. */
  if(NTask == 1)
    {
      if(num_field_points < 0) {return 0;}
      const size_t recv_bytes = (size_t) num_field_points * elem_bytes;
      if(recv_bytes > PM_NONPERIODIC_BATCHED_CAP_BYTES) {return 0;}
      int out_of_stencil = 0;
      const int chk_thr = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) num_field_points);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|: out_of_stencil) if(chk_thr)
#endif
      for(long k = 0; k < num_field_points; k++)
        {
          const large_array_offset off = localfield_globalindex[k];
          const long z = (long) (off % (large_array_offset) GRID2);
          const large_array_offset tmp = off / (large_array_offset) GRID2;
          const long y = (long) (tmp % (large_array_offset) GRID);
          const long x = (long) (tmp / (large_array_offset) GRID);
          if(x < 2 || x >= GRID / 2 - 2 || y < 2 || y >= GRID / 2 - 2 || z < 2 || z >= GRID / 2 - 2)
            {out_of_stencil = 1;}
        }
      if(out_of_stencil) {return 0;}
      fftw_real *recv_multi = NULL;
      if(num_field_points > 0)
        {
          recv_multi = (fftw_real *) malloc(recv_bytes);
          if(!recv_multi) {return 0;}
          const fftw_real *null_halo[4] = {NULL, NULL, NULL, NULL};
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(chk_thr)
#endif
          for(long k = 0; k < num_field_points; k++)
            {
              const large_array_offset off = localfield_globalindex[k];
              const long z = (long) (off % (large_array_offset) GRID2);
              const large_array_offset tmp = off / (large_array_offset) GRID2;
              const long y = (long) (tmp % (large_array_offset) GRID);
              const long x = (long) (tmp / (large_array_offset) GRID);
              pm_nonperiodic_eval_point_multi(mode, pot_grid, null_halo, x, y, z,
                                              fac, diag_prefac, offdiag_prefac,
                                              recv_multi + (size_t) k * (size_t) stride);
            }
        }
      *recv_multi_out = recv_multi;
      return 1;
    }

  const size_t half = (size_t) (GRID / 2);
  const uint64_t half_slab_elems_u64 = (uint64_t) half * (uint64_t) half;
  const uint64_t half_slab_bytes_u64 = half_slab_elems_u64 * (uint64_t) sizeof(fftw_real);

  int ok = (pl && pl->active && num_field_points >= 0 && num_field_points <= INT_MAX
            && half_slab_bytes_u64 > 0ULL && half_slab_bytes_u64 <= (uint64_t) INT_MAX) ? 1 : 0;

  /* Verify every requested cell lies strictly inside the [2, GRID/2 - 2)^3 stencil domain so
   * outputs are bit-for-bit identical to the legacy transpose+stencil path (no stale-cell divergence). */
  if(ok && pl->total_recv > 0)
    {
      int out_of_stencil = 0;
      const int chk_thr = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) pl->total_recv);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|: out_of_stencil) if(chk_thr)
#endif
      for(int k = 0; k < pl->total_recv; k++)
        {
          const large_array_offset off = pl->import_slab_off[k];
          const long z = (long) (off % (large_array_offset) GRID2);
          const large_array_offset tmp = off / (large_array_offset) GRID2;
          const long y = (long) (tmp % (large_array_offset) GRID);
          const long lx = (long) (tmp / (large_array_offset) GRID);
          const long gx = (long) slabstart_x + lx;
          if(lx < 0 || lx >= (long) nslab_x || gx < 2 || gx >= GRID / 2 - 2
             || y < 2 || y >= GRID / 2 - 2 || z < 2 || z >= GRID / 2 - 2)
            {out_of_stencil = 1;}
        }
      if(out_of_stencil) {ok = 0;}
    }

  /* Count exact halo recvs and unique owned half-slabs needed by peer tasks using the shared eligibility helper. */
  int n_recv_slots = 0;
  int recv_slot_owner[4] = {-1, -1, -1, -1};
  int n_send_msgs = 0;
  std::vector<int> owned_slab_slot;
  int n_owned_packed = 0;
  const int own_hi = ((int) (slabstart_x + nslab_x) < GRID / 2) ? (int) (slabstart_x + nslab_x) : (GRID / 2);
  const int own_cnt = (nslab_x > 0 && slabstart_x < GRID / 2) ? (own_hi - (int) slabstart_x) : 0;

  if(ok)
    {
      for(int slot = 0; slot < 4; slot++)
        {
          int gs = -1;
          if(pm_nonperiodic_task_wants_halo_slab(ThisTask, slot, &gs))
            {
              const int owner = slab_to_task[gs];
              if(owner < 0 || owner >= NTask || owner == ThisTask) {ok = 0; break;}
              recv_slot_owner[slot] = owner;
              n_recv_slots++;
            }
        }
    }
  if(ok && own_cnt > 0)
    {
      try
        {
          owned_slab_slot.assign((size_t) own_cnt, -1);
          for(int t = 0; t < NTask; t++)
            {
              if(t == ThisTask) {continue;}
              for(int slot = 0; slot < 4; slot++)
                {
                  int gs = -1;
                  if(pm_nonperiodic_task_wants_halo_slab(t, slot, &gs) && gs >= slabstart_x && gs < own_hi)
                    {
                      const int lx = gs - (int) slabstart_x;
                      if(owned_slab_slot[(size_t) lx] < 0) {owned_slab_slot[(size_t) lx] = n_owned_packed++;}
                      n_send_msgs++;
                    }
                }
            }
        }
      catch(const std::bad_alloc &) {ok = 0;}
    }

  /* Size batched Alltoallv requests for stride * sizeof(fftw_real) and check total byte budget before collective admit. */
  uint64_t need_reqs = 0;
  if(ok)
    {
      need_reqs = gizmo_mpi_alltoallv_p2p_req_count(localfield_recv, localfield_count, elem_bytes, MPI_COMM_WORLD);
      if(need_reqs == UINT64_MAX || need_reqs > (uint64_t) INT_MAX) {ok = 0;}
    }

  const uint64_t halo_bytes = ((uint64_t) n_recv_slots + (uint64_t) n_owned_packed) * half_slab_bytes_u64;
  const uint64_t send_bytes = (ok && pl->total_recv > 0) ? ((uint64_t) pl->total_recv * (uint64_t) elem_bytes) : 0ULL;
  const uint64_t recv_bytes = (ok && num_field_points > 0) ? ((uint64_t) num_field_points * (uint64_t) elem_bytes) : 0ULL;
  if(ok)
    {
      if(halo_bytes > PM_NONPERIODIC_BATCHED_CAP_BYTES
         || send_bytes > PM_NONPERIODIC_BATCHED_CAP_BYTES - halo_bytes
         || recv_bytes > PM_NONPERIODIC_BATCHED_CAP_BYTES - halo_bytes - send_bytes)
        {ok = 0;}
    }

  fftw_real *halo_recv_buf = NULL;
  fftw_real *halo_send_buf = NULL;
  fftw_real *send_multi = NULL;
  fftw_real *recv_multi = NULL;
  MPI_Request *halo_reqs = NULL;
  MPI_Request *extra_reqs = NULL;
  size_t extra_reqs_cap = 0;

  if(ok)
    {
      const size_t total_halo_reqs = (size_t) n_recv_slots + (size_t) n_send_msgs;
      if(n_recv_slots > 0)
        {
          halo_recv_buf = (fftw_real *) malloc((size_t) n_recv_slots * (size_t) half_slab_bytes_u64);
          if(!halo_recv_buf) {ok = 0;}
        }
      if(ok && n_owned_packed > 0)
        {
          halo_send_buf = (fftw_real *) malloc((size_t) n_owned_packed * (size_t) half_slab_bytes_u64);
          if(!halo_send_buf) {ok = 0;}
        }
      if(ok && total_halo_reqs > 0)
        {
          halo_reqs = (MPI_Request *) malloc(total_halo_reqs * sizeof(MPI_Request));
          if(!halo_reqs) {ok = 0;}
        }
      if(ok && send_bytes > 0)
        {
          send_multi = (fftw_real *) malloc((size_t) send_bytes);
          if(!send_multi) {ok = 0;}
        }
      if(ok && recv_bytes > 0)
        {
          recv_multi = (fftw_real *) malloc((size_t) recv_bytes);
          if(!recv_multi) {ok = 0;}
        }
      if(ok && need_reqs > 2048ULL && need_reqs > pl->reqs_cap)
        {
          extra_reqs = (MPI_Request *) malloc((size_t) need_reqs * sizeof(MPI_Request));
          if(!extra_reqs) {ok = 0;}
          else {extra_reqs_cap = (size_t) need_reqs;}
        }
    }

  int all_ok = 0;
  MPI_Allreduce(&ok, &all_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  if(!all_ok)
    {
      free(extra_reqs);
      free(recv_multi);
      free(send_multi);
      free(halo_reqs);
      free(halo_send_buf);
      free(halo_recv_buf);
      return 0;
    }

  /* Pack each unique owned half-slab requested by any peer once into contiguous (GRID/2)x(GRID/2) storage. */
  const size_t half_slab_elems = (size_t) half_slab_elems_u64;
  const int half_slab_bytes_int = (int) half_slab_bytes_u64;
  if(n_owned_packed > 0)
    {
      const int pack_thr = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n_owned_packed * (long long) half_slab_elems);
      for(int lx = 0; lx < own_cnt; lx++)
        {
          const int pslot = owned_slab_slot[(size_t) lx];
          if(pslot < 0) {continue;}
          fftw_real *dst = halo_send_buf + (size_t) pslot * half_slab_elems;
          const fftw_real *src_slab = pot_grid + (size_t) lx * (size_t) GRID * (size_t) GRID2;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(pack_thr)
#endif
          for(size_t y = 0; y < half; y++)
            {
              memcpy(dst + y * half, src_slab + y * (size_t) GRID2, half * sizeof(fftw_real));
            }
        }
    }

  /* Post non-blocking halo recvs and sends, then wait once. */
  const fftw_real *halo_ptr[4] = {NULL, NULL, NULL, NULL};
  int nreq = 0;
  int ridx = 0;
  for(int slot = 0; slot < 4; slot++)
    {
      if(recv_slot_owner[slot] >= 0)
        {
          fftw_real *rbuf = halo_recv_buf + (size_t) (ridx++) * half_slab_elems;
          halo_ptr[slot] = rbuf;
          MPI_Irecv(rbuf, half_slab_bytes_int, MPI_BYTE, recv_slot_owner[slot],
                    TAG_NONPERIOD_HALO_BASE + slot, MPI_COMM_WORLD, &halo_reqs[nreq++]);
        }
    }
  if(n_send_msgs > 0)
    {
      for(int t = 0; t < NTask; t++)
        {
          if(t == ThisTask) {continue;}
          for(int slot = 0; slot < 4; slot++)
            {
              int gs = -1;
              if(pm_nonperiodic_task_wants_halo_slab(t, slot, &gs) && gs >= slabstart_x && gs < own_hi)
                {
                  const int pslot = owned_slab_slot[(size_t) (gs - (int) slabstart_x)];
                  const fftw_real *sbuf = halo_send_buf + (size_t) pslot * half_slab_elems;
                  MPI_Isend((void *) sbuf, half_slab_bytes_int, MPI_BYTE, t,
                            TAG_NONPERIOD_HALO_BASE + slot, MPI_COMM_WORLD, &halo_reqs[nreq++]);
                }
            }
        }
    }
  if(nreq > 0) {MPI_Waitall(nreq, halo_reqs, MPI_STATUSES_IGNORE);}
  free(halo_reqs);
  free(halo_send_buf);

  /* Single-pass OpenMP sparse stencil evaluation directly into send_multi. */
  if(pl->total_recv > 0)
    {
      const int eval_thr = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) pl->total_recv * (long long) stride);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(eval_thr)
#endif
      for(int k = 0; k < pl->total_recv; k++)
        {
          const large_array_offset off = pl->import_slab_off[k];
          const long z = (long) (off % (large_array_offset) GRID2);
          const large_array_offset tmp = off / (large_array_offset) GRID2;
          const long y = (long) (tmp % (large_array_offset) GRID);
          const long lx = (long) (tmp / (large_array_offset) GRID);
          pm_nonperiodic_eval_point_multi(mode, pot_grid, halo_ptr, lx, y, z,
                                          fac, diag_prefac, offdiag_prefac,
                                          send_multi + (size_t) k * (size_t) stride);
        }
    }
  free(halo_recv_buf);

  /* Single batched stride-component P2P Alltoallv gather directly into recv_multi. */
  MPI_Request *use_reqs = extra_reqs ? extra_reqs : pl->reqs;
  const size_t use_reqs_cap = extra_reqs ? extra_reqs_cap : pl->reqs_cap;
  gizmo_mpi_alltoallv_p2p_with_reqs(send_multi, localfield_recv, pl->recv_displs,
                                    recv_multi, localfield_count, localfield_offset,
                                    elem_bytes, MPI_COMM_WORLD, use_reqs, use_reqs_cap);

  free(extra_reqs);
  free(send_multi);
  *recv_multi_out = recv_multi;
  return 1;
}

/*! CIC mass assignment of particles in `part[0..num_on_grid)` (8 consecutive entries per particle;
 *  `mysort_pmnonperiodic` sorts `part_sortindex`, leaving `part[]` in particle order). */
static void pm_nonperiodic_cic_bin(int grnr, double to_slab_fac, d_fftw_real *field,
                                   long num_field_points, long num_on_grid)
{
  const long npart_grid = num_on_grid / 8;
  const int zero_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) num_field_points);
  const int bin_threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) npart_grid);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(zero_threaded)
#endif
  for(long k = 0; k < num_field_points; k++) {field[k] = 0;}

#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(bin_threaded)
#endif
  for(long p = 0; p < npart_grid; p++)
    {
      const long k = 8 * p;
      const int pindex = (part[k].partindex >> 3);
      if(P[pindex].GravitatingMass() <= 0) {continue;}
      const long slab_x = (long) (to_slab_fac * (P[pindex].Pos[0] - All.Corner[grnr][0]));
      const long slab_y = (long) (to_slab_fac * (P[pindex].Pos[1] - All.Corner[grnr][1]));
      const long slab_z = (long) (to_slab_fac * (P[pindex].Pos[2] - All.Corner[grnr][2]));
      const double dx = to_slab_fac * (P[pindex].Pos[0] - All.Corner[grnr][0]) - slab_x;
      const double dy = to_slab_fac * (P[pindex].Pos[1] - All.Corner[grnr][1]) - slab_y;
      const double dz = to_slab_fac * (P[pindex].Pos[2] - All.Corner[grnr][2]) - slab_z;
      const double m = P[pindex].GravitatingMass();
      const double term[8] = {
        m * (1.0 - dx) * (1.0 - dy) * (1.0 - dz), m * (1.0 - dx) * (1.0 - dy) * dz,
        m * (1.0 - dx) * dy * (1.0 - dz),         m * (1.0 - dx) * dy * dz,
        m * (dx) * (1.0 - dy) * (1.0 - dz),       m * (dx) * (1.0 - dy) * dz,
        m * (dx) * dy * (1.0 - dz),               m * (dx) * dy * dz
      };
      if(bin_threaded)
        {
          for(int c = 0; c < 8; c++)
            {
#ifdef _OPENMP
#pragma omp atomic
#endif
              field[part[k + c].localindex] += term[c];
            }
        }
      else
        {
          for(int c = 0; c < 8; c++) {field[part[k + c].localindex] += term[c];}
        }
    }
}

static constexpr size_t PM_NONPERIODIC_FUSED_READOUT_CAP_BYTES = 64ULL * 1024ULL * 1024ULL;

/*! Bounded allocation for an interleaved `ncomp`-component CIC readout buffer (rank-local; returns NULL above cap). */
static inline fftw_real *pm_nonperiodic_alloc_fused_readout(long num_field_points, int ncomp)
{
  if(num_field_points <= 0 || ncomp <= 0) {return NULL;}
  const size_t max_pts = PM_NONPERIODIC_FUSED_READOUT_CAP_BYTES / ((size_t) ncomp * sizeof(fftw_real));
  if((size_t) num_field_points > max_pts) {return NULL;}
  return (fftw_real *) malloc((size_t) num_field_points * (size_t) ncomp * sizeof(fftw_real));
}

/*! Shared CIC interpolation for `NCOMP` interleaved components at particle `i = part[k].partindex >> 3`,
 *  preserving exact baseline corner and floating-point multiplication order `((val*(1-dx))*(1-dy))*(1-dz)`. */
template <int NCOMP>
static inline void pm_nonperiodic_cic_readout_interleaved(long k, int i, int grnr, double to_slab_fac,
                                                          const fftw_real *field, double out[NCOMP])
{
  const long slab_x = (long) (to_slab_fac * (P[i].Pos[0] - All.Corner[grnr][0]));
  const long slab_y = (long) (to_slab_fac * (P[i].Pos[1] - All.Corner[grnr][1]));
  const long slab_z = (long) (to_slab_fac * (P[i].Pos[2] - All.Corner[grnr][2]));
  const double dx = to_slab_fac * (P[i].Pos[0] - All.Corner[grnr][0]) - slab_x;
  const double dy = to_slab_fac * (P[i].Pos[1] - All.Corner[grnr][1]) - slab_y;
  const double dz = to_slab_fac * (P[i].Pos[2] - All.Corner[grnr][2]) - slab_z;
  const fftw_real *c0 = field + (size_t) part[k + 0].localindex * (size_t) NCOMP;
  const fftw_real *c1 = field + (size_t) part[k + 1].localindex * (size_t) NCOMP;
  const fftw_real *c2 = field + (size_t) part[k + 2].localindex * (size_t) NCOMP;
  const fftw_real *c3 = field + (size_t) part[k + 3].localindex * (size_t) NCOMP;
  const fftw_real *c4 = field + (size_t) part[k + 4].localindex * (size_t) NCOMP;
  const fftw_real *c5 = field + (size_t) part[k + 5].localindex * (size_t) NCOMP;
  const fftw_real *c6 = field + (size_t) part[k + 6].localindex * (size_t) NCOMP;
  const fftw_real *c7 = field + (size_t) part[k + 7].localindex * (size_t) NCOMP;
  for(int d = 0; d < NCOMP; d++)
    {
      out[d] = +c0[d] * (1.0 - dx) * (1.0 - dy) * (1.0 - dz)
               + c1[d] * (1.0 - dx) * (1.0 - dy) * dz
               + c2[d] * (1.0 - dx) * dy * (1.0 - dz)
               + c3[d] * (1.0 - dx) * dy * dz
               + c4[d] * (dx) * (1.0 - dy) * (1.0 - dz)
               + c5[d] * (dx) * (1.0 - dy) * dz
               + c6[d] * (dx) * dy * (1.0 - dz)
               + c7[d] * (dx) * dy * dz;
    }
}

/*! CIC interpolation of `field` at particle `i = part[k].partindex >> 3` using its 8 corners `part[k..k+7]`. */
static inline double pm_nonperiodic_cic_readout_entry(long k, int i, int grnr, double to_slab_fac,
                                                      const fftw_real *field)
{
  double v[1];
  pm_nonperiodic_cic_readout_interleaved<1>(k, i, grnr, to_slab_fac, field, v);
  return v[0];
}

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
/*! Compute all 6 finite-difference tidal tensor components from the non-periodic potential
 *  currently in `rhogrid`, reusing `part[]`, `localfield_*`, and optional `p2p_plan`.
 *  Dimension order {5, 4, 3, 2, 0, 1} evaluates dim=2 and dim=0 consecutively while `rhogrid`
 *  is in transposeA layout, keeping transpose transitions minimal across the 6 components. */
static void pm_nonperiodic_eval_tidal_diff_from_potential(int grnr, int phase, double fac, double to_slab_fac,
                                                          long num_on_grid, long num_field_points,
                                                          const struct pm_nonperiodic_p2p_plan *p2p_plan,
                                                          large_array_offset *localfield_globalindex,
                                                          int *localfield_count,
                                                          int *localfield_offset,
                                                          int *localfield_recv,
                                                          fftw_real *localfield_data)
{
#ifndef DM_SCALARFIELD_SCREENING
  (void)phase;
#endif
  const int dim_order[6] = {5, 4, 3, 2, 0, 1};
  const long npart_grid = num_on_grid / 8;
  const int readout_threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) npart_grid);
  const double grid_inv_size = (double) GRID / All.TotalMeshSize[grnr];
  const double diag_prefac = -2.0 * grid_inv_size * fac;
  const double offdiag_prefac = -0.5 * fac * grid_inv_size;

  fftw_real *fused_tid = NULL;
  const int halo_tid_ok = pm_nonperiodic_halo_eval_and_gather(
      PM_NP_EVAL_TIDAL6, rhogrid, fac, diag_prefac, offdiag_prefac,
      num_field_points, p2p_plan, localfield_globalindex,
      localfield_count, localfield_offset, localfield_recv, &fused_tid);

  if(!halo_tid_ok)
    {
      fused_tid = pm_nonperiodic_alloc_fused_readout(num_field_points, 6);

      for(int di = 0; di < 6; di++)
        {
          const int dim = dim_order[di];
          if(dim == 2)
            pm_nonperiodic_transposeA(rhogrid, tidal_workspace);
          if(dim == 1)
            {
              pm_nonperiodic_transposeB(rhogrid, tidal_workspace);
              pm_nonperiodic_transposeAz(rhogrid, tidal_workspace);
            }

          pm_nonperiodic_diff_tidal(dim, rhogrid, forcegrid, diag_prefac, offdiag_prefac);

          if((dim == 0) || (dim == 2))
            pm_nonperiodic_transposeB(forcegrid, tidal_workspace);
          if(dim == 1)
            pm_nonperiodic_transposeBz(forcegrid, tidal_workspace);

          pm_nonperiodic_gather_field(p2p_plan, forcegrid, localfield_data,
                                      localfield_globalindex, localfield_count, localfield_offset, localfield_recv);

          if(fused_tid)
            {
              pm_nonperiodic_pack_interleaved(fused_tid, 6, dim, localfield_data, num_field_points);
            }
          else
            {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(readout_threaded)
#endif
              for(long p = 0; p < npart_grid; p++)
                {
                  const long k = 8 * p;
                  const int i = (part[k].partindex >> 3);
#ifdef DM_SCALARFIELD_SCREENING
                  if(phase == 1 && P[i].Type == 0) {continue;}
#endif
#ifdef PM_PLACEHIGHRESREGION
                  if(grnr == 1 && !pmforce_is_particle_high_res(P[i].Type, P[i].Pos)) {continue;}
#endif
                  const double acc_dim = pm_nonperiodic_cic_readout_entry(k, i, grnr, to_slab_fac, localfield_data);
                  switch(dim)
                    {
                    case 0: P[i].tidal_tensorpsPM[0][0] += acc_dim; break;
                    case 1: P[i].tidal_tensorpsPM[0][1] += acc_dim; break;
                    case 2: P[i].tidal_tensorpsPM[0][2] += acc_dim; break;
                    case 3: P[i].tidal_tensorpsPM[1][1] += acc_dim; break;
                    case 4: P[i].tidal_tensorpsPM[1][2] += acc_dim; break;
                    case 5: P[i].tidal_tensorpsPM[2][2] += acc_dim; break;
                    default: break;
                    }
                }
            }
        }
    }

  if(fused_tid)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(readout_threaded)
#endif
      for(long p = 0; p < npart_grid; p++)
        {
          const long k = 8 * p;
          const int i = (part[k].partindex >> 3);
#ifdef DM_SCALARFIELD_SCREENING
          if(phase == 1 && P[i].Type == 0) {continue;}
#endif
#ifdef PM_PLACEHIGHRESREGION
          if(grnr == 1 && !pmforce_is_particle_high_res(P[i].Type, P[i].Pos)) {continue;}
#endif
          double tval[6];
          pm_nonperiodic_cic_readout_interleaved<6>(k, i, grnr, to_slab_fac, fused_tid, tval);
          P[i].tidal_tensorpsPM[0][0] += tval[0];
          P[i].tidal_tensorpsPM[0][1] += tval[1];
          P[i].tidal_tensorpsPM[0][2] += tval[2];
          P[i].tidal_tensorpsPM[1][1] += tval[3];
          P[i].tidal_tensorpsPM[1][2] += tval[4];
          P[i].tidal_tensorpsPM[2][2] += tval[5];
        }
      free(fused_tid);
    }
}
#endif /* COMPUTE_TIDAL_TENSOR_IN_GRAVTREE */



/*! Memory this module will want from the arena, worked out before the arena exists so that it can
 *  be sized to hold it. The real allocations are still checked when they happen, against the true
 *  grid size the FFT library reports; this is only an estimate made early, and errs high.
 *
 *  Split the same way as the periodic case, but the mesh is GRIDBOOST times finer and more of it
 *  is permanent: the convolution kernels are built once at setup and used for the rest of the run,
 *  one per region that has one, doubled again when screening is compiled in.
 */
void pm_nonperiodic_estimated_arena_bytes(long long npart_per_rank, size_t *held_always, size_t *held_per_force)
{
  long long slabs = ((long long) GRID + (long long) NTask - 1) / (long long) NTask;
  if(slabs < 1) {slabs = 1;}
  long long gridcells = slabs * (long long) GRID * 2 * ((long long) GRID / 2 + 1);
  size_t grid_bytes = (size_t) gridcells * sizeof(d_fftw_real);

  int n_permanent_grids = 1;             /* rhogrid */
#if !defined(BOX_PERIODIC)
  n_permanent_grids += 1;                /* kernel[0] */
#ifdef DM_SCALARFIELD_SCREENING
  n_permanent_grids += 1;                /* kernel_scalarfield[0] */
#endif
#endif
#if defined(PM_PLACEHIGHRESREGION)
  n_permanent_grids += 1;                /* kernel[1] */
#ifdef DM_SCALARFIELD_SCREENING
  n_permanent_grids += 1;                /* kernel_scalarfield[1] */
#endif
#endif

  if(npart_per_rank < 0) {npart_per_rank = 0;}

  *held_always = (size_t) n_permanent_grids * grid_bytes + (size_t) NTask * 2 * sizeof(ptrdiff_t);

  *held_per_force = grid_bytes           /* forcegrid */
                  + (size_t) (8 * npart_per_rank) * (sizeof(struct part_slab_data) + sizeof(int))
                  + (size_t) (8 * npart_per_rank) * (sizeof(large_array_offset) + sizeof(d_fftw_real))
                  + (size_t) NTask * (size_t) NTask * sizeof(int)
                  + (size_t) NTask * sizeof(int);
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  *held_per_force += grid_bytes;         /* tidal_workspace */
#endif
}


/*! This function determines the particle extension of all particles, and for
 *  those types selected with PM_PLACEHIGHRESREGION if this is used, and then
 *  determines the boundaries of the non-periodic FFT-mesh that can be placed
 *  on this region. Note that a sufficient buffer region at the rim of the
 *  occupied part of the mesh needs to be reserved in order to allow a correct
 *  finite differencing using a 4-point formula. In addition, to allow
 *  non-periodic boundaries, the actual FFT mesh used is twice as large in
 *  each dimension compared with PMGRID.
 */
void pm_init_regionsize(void)
{
  double meshinner[2], xmin[2][3], xmax[2][3];
  int i, j;

  /* find enclosing rectangle */

  for(j = 0; j < 3; j++)
    {
      xmin[0][j] = xmin[1][j] = 1.0e36;
      xmax[0][j] = xmax[1][j] = -1.0e36;
    }

  if(!gpu_pm_region_extent(xmin, xmax))
    for(i = 0; i < NumPart; i++)
    for(j = 0; j < 3; j++)
      {
	if(P[i].Pos[j] > xmax[0][j])
	  xmax[0][j] = P[i].Pos[j];
	if(P[i].Pos[j] < xmin[0][j])
	  xmin[0][j] = P[i].Pos[j];

#ifdef PM_PLACEHIGHRESREGION
	if(((1 << P[i].Type) & (PM_PLACEHIGHRESREGION)))
	  {
	    if(P[i].Pos[j] > xmax[1][j])
	      xmax[1][j] = P[i].Pos[j];
	    if(P[i].Pos[j] < xmin[1][j])
	      xmin[1][j] = P[i].Pos[j];
	  }
#endif
      }

  MPI_Allreduce(xmin, All.Xmintot, 6, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(xmax, All.Xmaxtot, 6, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

  for(j = 0; j < 2; j++)
    {
      All.TotalMeshSize[j] = All.Xmaxtot[j][0] - All.Xmintot[j][0];
      All.TotalMeshSize[j] = DMAX(All.TotalMeshSize[j], All.Xmaxtot[j][1] - All.Xmintot[j][1]);
      All.TotalMeshSize[j] = DMAX(All.TotalMeshSize[j], All.Xmaxtot[j][2] - All.Xmintot[j][2]);
      All.TotalMeshSize[j] *= 1.1; /* hard-coded expansion of PMGRID region as simulation evolves */

      /* symmetrize the box onto the center */
      for(i = 0; i < 3; i++)
	{
	  All.Xmintot[j][i] = (All.Xmintot[j][i] + All.Xmaxtot[j][i]) / 2 - All.TotalMeshSize[j] / 2;
	  All.Xmaxtot[j][i] = All.Xmintot[j][i] + All.TotalMeshSize[j];
	}
    }

  /* this will produce enough room for zero-padding and buffer region to
     allow finite differencing of the potential  */

  for(j = 0; j < 2; j++)
    {
      meshinner[j] = All.TotalMeshSize[j];
      All.TotalMeshSize[j] *= 2.001 * (GRID) / ((double) (GRID - 2 - 8));
    }

  /* move lower left corner by two cells to allow finite differencing of the potential by a 4-point function */

  for(j = 0; j < 2; j++)
    for(i = 0; i < 3; i++)
      {
	All.Corner[j][i] = All.Xmintot[j][i] - 2.0005 * All.TotalMeshSize[j] / GRID;
	All.UpperCorner[j][i] = All.Corner[j][i] + (GRID / 2 - 1) * (All.TotalMeshSize[j] / GRID);
      }


#ifndef BOX_PERIODIC
  All.Asmth[0] = PM_ASMTH * All.TotalMeshSize[0] / GRID;
  All.Rcut[0] = PM_RCUT * All.Asmth[0];
#endif

#ifdef PM_PLACEHIGHRESREGION
  All.Asmth[1] = PM_ASMTH * All.TotalMeshSize[1] / GRID;
  All.Rcut[1] = PM_RCUT * All.Asmth[1];
#endif

#ifdef PM_PLACEHIGHRESREGION
  if(2 * All.TotalMeshSize[1] / GRID < All.Rcut[0])
    {
      All.TotalMeshSize[1] = 2 * (meshinner[1] + 2 * All.Rcut[0]) * (GRID) / ((double) (GRID - 2));

      for(i = 0; i < 3; i++)
	{
	  All.Corner[1][i] = All.Xmintot[1][i] - 1.0001 * All.Rcut[0];
	  All.UpperCorner[1][i] = All.Corner[1][i] + (GRID / 2 - 1) * (All.TotalMeshSize[1] / GRID);
	}

      if(2 * All.TotalMeshSize[1] / GRID > All.Rcut[0])
	{
	  All.TotalMeshSize[1] = 2 * (meshinner[1] + 2 * All.Rcut[0]) * (GRID) / ((double) (GRID - 10));

	  for(i = 0; i < 3; i++)
	    {
	      All.Corner[1][i] = All.Xmintot[1][i] - 1.0001 * (All.Rcut[0] + 2 * All.TotalMeshSize[1] / GRID);
	      All.UpperCorner[1][i] = All.Corner[1][i] + (GRID / 2 - 1) * (All.TotalMeshSize[1] / GRID);
	    }
	}

      All.Asmth[1] = PM_ASMTH * All.TotalMeshSize[1] / GRID;
      All.Rcut[1] = PM_RCUT * All.Asmth[1];
    }
#endif

  if(ThisTask == 0)
    {
#ifndef BOX_PERIODIC
      printf("Allowed region for isolated PM mesh (coarse):\n");
      printf("(%g|%g|%g)  -> (%g|%g|%g)   ext=%g  totmeshsize=%g  meshsize=%g\n\n",
	     All.Xmintot[0][0], All.Xmintot[0][1], All.Xmintot[0][2],
	     All.Xmaxtot[0][0], All.Xmaxtot[0][1], All.Xmaxtot[0][2], meshinner[0], All.TotalMeshSize[0],
	     All.TotalMeshSize[0] / GRID);
#endif
#ifdef PM_PLACEHIGHRESREGION
      printf("Allowed region for isolated PM mesh (high-res):\n");
      printf("(%g|%g|%g)  -> (%g|%g|%g)   ext=%g  totmeshsize=%g  meshsize=%g\n\n",
	     All.Xmintot[1][0], All.Xmintot[1][1], All.Xmintot[1][2],
	     All.Xmaxtot[1][0], All.Xmaxtot[1][1], All.Xmaxtot[1][2],
	     meshinner[1], All.TotalMeshSize[1], All.TotalMeshSize[1] / GRID);
#endif
    }

}

/*! Initialization of the non-periodic PM routines. The plan-files for FFTW
 *  are created. Finally, the routine to set-up the non-periodic Greens
 *  function is called.
 */
void pm_init_nonperiodic(void)
{
  int i, slab_to_task_local[GRID];
  double bytes_tot = 0;
  size_t bytes;
  // define MPI_TYPE_PTRDIFF */
  if (sizeof(ptrdiff_t) == sizeof(long long)) {
    MPI_TYPE_PTRDIFF = MPI_LONG_LONG; 
  } else if (sizeof(ptrdiff_t) == sizeof(long)) {
    MPI_TYPE_PTRDIFF = MPI_LONG; 
  } else if (sizeof(ptrdiff_t) == sizeof(int)) {
    MPI_TYPE_PTRDIFF = MPI_INT; 
  }

  /* get local data size and allocate */
  fftsize = fftw_mpi_local_size_3d_transposed(GRID, GRID, GRID2, MPI_COMM_WORLD,
	  &nslab_x, &slabstart_x, &nslab_y, &slabstart_y);

  for(i = 0; i < GRID; i++)
    slab_to_task_local[i] = 0;

  for(i = 0; i < nslab_x; i++)
    slab_to_task_local[slabstart_x + i] = ThisTask;

  MPI_Allreduce(slab_to_task_local, slab_to_task, GRID, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

  slabs_per_task = (ptrdiff_t *) mymalloc("slabs_per_task", NTask * sizeof(ptrdiff_t));
  MPI_Allgather(&nslab_x, 1, MPI_TYPE_PTRDIFF, slabs_per_task, 1, MPI_TYPE_PTRDIFF, MPI_COMM_WORLD);

  first_slab_of_task = (ptrdiff_t *) mymalloc("first_slab_of_task", NTask * sizeof(ptrdiff_t));
  MPI_Allgather(&slabstart_x, 1, MPI_TYPE_PTRDIFF, first_slab_of_task, 1, MPI_TYPE_PTRDIFF, MPI_COMM_WORLD);

  MPI_Allreduce(&fftsize, &maxfftsize, 1, MPI_TYPE_PTRDIFF, MPI_MAX, MPI_COMM_WORLD);

  /* Caller-side collective OOM preflight (graceful, no MPI_Abort) for the FFT buffers allocated
   * below. fftsize/maxfftsize come from the collective fftw_mpi_local_size + Allreduce above, so
   * this is an all-rank symmetric boundary: check the kernel/scalarfield/rhogrid arena fits on
   * EVERY rank before the mymalloc + FFTW-plan deref. On failure, request a soft controlled-stop and
   * drain immediately. Scope is only the FFT buffers that follow (slabs_per_task/first_slab_of_task
   * above are tiny NTask arrays). The local if(!ptr) backstops below stay as belt-and-suspenders. */
  {
    size_t pm_kern_need   = 0;
    int    pm_kern_blocks = 0;
#if !defined(BOX_PERIODIC)
    pm_kern_need   += gizmo_mymalloc_rounded_size(fftsize * sizeof(fftw_real));   /* kernel[0] */
    pm_kern_blocks += 1;
#ifdef DM_SCALARFIELD_SCREENING
    pm_kern_need   += gizmo_mymalloc_rounded_size(fftsize * sizeof(fftw_real));   /* kernel_scalarfield[0] */
    pm_kern_blocks += 1;
#endif
#endif
#if defined(PM_PLACEHIGHRESREGION)
    pm_kern_need   += gizmo_mymalloc_rounded_size(fftsize * sizeof(fftw_real));   /* kernel[1] */
    pm_kern_blocks += 1;
#ifdef DM_SCALARFIELD_SCREENING
    pm_kern_need   += gizmo_mymalloc_rounded_size(fftsize * sizeof(fftw_real));   /* kernel_scalarfield[1] */
    pm_kern_blocks += 1;
#endif
#endif
    pm_kern_need   += gizmo_mymalloc_rounded_size(maxfftsize * sizeof(d_fftw_real)); /* rhogrid */
    pm_kern_blocks += 1;
    if(!gizmo_alloc_fits_all_ranks(pm_kern_need, pm_kern_blocks))
      {
        char pm_oom[512];
        snprintf(pm_oom, sizeof(pm_oom),
                 "pm_init_nonperiodic: FFT kernel/rhogrid arena preflight failed (OOM): total rounded=%g MB, blocks=%d",
                 (double) pm_kern_need / (1024.0 * 1024.0), pm_kern_blocks);
        gizmo_request_controlled_stop(90000092, pm_oom, __FILE__, __LINE__, __FUNCTION__);
        gizmo_exit_bad_stop_if_requested("pm_init_nonperiodic:kernels");
        return;
      }
  }


  /* now allocate memory to hold the FFT fields */

#if !defined(BOX_PERIODIC)
  if(!(kernel[0] = (fftw_real *) mymalloc("kernel[0]", bytes = fftsize * sizeof(fftw_real))))
    {
      printf("failed to allocate memory for `FFT-kernel[0]' (%g MB).\n", bytes / (1024.0 * 1024.0));
      endrun(1);
    }
  bytes_tot += bytes;
  fft_of_kernel[0] = (fftw_complex *) kernel[0];

  fft_forward_kernel0_plan = fftw_mpi_plan_dft_r2c_3d(GRID, GRID, GRID, kernel[0], fft_of_kernel[0],
	  MPI_COMM_WORLD, FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT); 

#ifdef DM_SCALARFIELD_SCREENING
  if(!
     (kernel_scalarfield[0] =
      (fftw_real *) mymalloc("kernel_scalarfield[0]", bytes = fftsize * sizeof(fftw_real))))
    {
      printf("failed to allocate memory for `FFT-kernel_scalarfield[0]' (%g MB).\n",
	     bytes / (1024.0 * 1024.0));
      endrun(1);
    }
  bytes_tot += bytes;
  fft_of_kernel_scalarfield[0] = (fftw_complex *) kernel_scalarfield[0];

  fft_forward_kernel_scalarfield0_plan = fftw_mpi_plan_dft_r2c_3d(GRID, GRID, GRID,
	  kernel_scalarfield[0], fft_of_kernel_scalarfield[0], 
	  MPI_COMM_WORLD, FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT); 

#endif
#endif

#if defined(PM_PLACEHIGHRESREGION)
  if(!(kernel[1] = (fftw_real *) mymalloc("kernel[1]", bytes = fftsize * sizeof(fftw_real))))
    {
      printf("failed to allocate memory for `FFT-kernel[1]' (%g MB).\n", bytes / (1024.0 * 1024.0));
      endrun(1);
    }
  bytes_tot += bytes;
  fft_of_kernel[1] = (fftw_complex *) kernel[1];

  fft_forward_kernel1_plan = fftw_mpi_plan_dft_r2c_3d(GRID, GRID, GRID, kernel[1], fft_of_kernel[1],
	  MPI_COMM_WORLD, FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT); 
 
#ifdef DM_SCALARFIELD_SCREENING
  if(!
     (kernel_scalarfield[1] =
      (fftw_real *) mymalloc("kernel_scalarfield[1]", bytes = fftsize * sizeof(fftw_real))))
    {
      printf("failed to allocate memory for `FFT-kernel_scalarfield[1]' (%g MB).\n",
	     bytes / (1024.0 * 1024.0));
      endrun(1);
    }
  bytes_tot += bytes;
  fft_of_kernel_scalarfield[1] = (fftw_complex *) kernel_scalarfield[1];

  fft_forward_kernel_scalarfield1_plan = fftw_mpi_plan_dft_r2c_3d(GRID, GRID, GRID,
	  kernel_scalarfield[1], fft_of_kernel_scalarfield[1], 
	  MPI_COMM_WORLD, FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT); 

#endif
#endif

  if(!(rhogrid = (fftw_real *) mymalloc("rhogrid", bytes = maxfftsize * sizeof(d_fftw_real))))
    {
      printf("failed to allocate memory for `FFT-rhogrid' (%g MB).\n", bytes / (1024.0 * 1024.0));
      endrun(1);
    }
  bytes_tot += bytes;

  if(ThisTask == 0)
    printf("Allocated %g MByte for FFT kernel(s) and rhogrid.\n", bytes_tot / (1024.0 * 1024.0));

  fft_of_rhogrid = (fftw_complex *) rhogrid;

  fft_forward_plan = fftw_mpi_plan_dft_r2c_3d(GRID, GRID, GRID, rhogrid, fft_of_rhogrid, 
	  MPI_COMM_WORLD, FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT); 

  fft_inverse_plan = fftw_mpi_plan_dft_c2r_3d(GRID, GRID, GRID, fft_of_rhogrid, rhogrid, 
	  MPI_COMM_WORLD, FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_IN); 

}


/*! This function allocates the workspace needed for the non-periodic FFT
 *  algorithm. Three fields are used, one for the density/potential fields,
 *  one to hold the force field obtained by finite differencing, and finally
 *  an additional workspace which is used both in the parallel FFT itself, and
 *  as a buffer for the communication algorithm.
 */
static void pm_init_nonperiodic_allocate_impl(bool particle_list)
{
  double bytes_tot = 0;
  size_t bytes;

  /* Caller-side collective OOM preflight (graceful, no MPI_Abort), mirroring pm_init_periodic_allocate.
   * Called from the inherently-collective pmforce_nonperiodic FFT path, so this is all-rank symmetric:
   * check the whole per-force PM arena fits the FreeBytes + block table on EVERY rank before any
   * mymalloc + FFTW-plan deref. On failure, request a soft controlled-stop and drain immediately. The
   * local if(!ptr) backstops below stay as belt-and-suspenders. */
  {
    size_t b_forcegrid  = maxfftsize * sizeof(d_fftw_real);
    size_t b_part       = particle_list ? (size_t) 8 * NumPart * sizeof(struct part_slab_data) : 0;
    size_t b_sortindex  = particle_list ? (size_t) 8 * NumPart * sizeof(int) : 0;
    size_t pm_arena_need = gizmo_mymalloc_rounded_size(b_forcegrid)
                         + (particle_list ? gizmo_mymalloc_rounded_size(b_part)
                                          + gizmo_mymalloc_rounded_size(b_sortindex) : 0);
    int    pm_arena_blocks = particle_list ? 3 : 1;
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
    size_t b_tidal      = maxfftsize * sizeof(d_fftw_real);
    pm_arena_need      += gizmo_mymalloc_rounded_size(b_tidal);
    pm_arena_blocks    += 1;
#endif
    if(!gizmo_alloc_fits_all_ranks(pm_arena_need, pm_arena_blocks))
      {
        char pm_oom[512];
        snprintf(pm_oom, sizeof(pm_oom),
                 "pm_init_nonperiodic_allocate: PM per-force arena preflight failed (OOM): "
                 "forcegrid=%g MB, part=%g MB, part_sortindex=%g MB"
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
                 ", tidal_workspace=%g MB"
#endif
                 ", total rounded=%g MB, blocks=%d",
                 b_forcegrid / (1024.0 * 1024.0), b_part / (1024.0 * 1024.0), b_sortindex / (1024.0 * 1024.0),
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
                 b_tidal / (1024.0 * 1024.0),
#endif
                 (double) pm_arena_need / (1024.0 * 1024.0), pm_arena_blocks);
        gizmo_request_controlled_stop(90000093, pm_oom, __FILE__, __LINE__, __FUNCTION__);
        gizmo_exit_bad_stop_if_requested("pm_init_nonperiodic_allocate");
        return;
      }
  }

  if(!(forcegrid = (fftw_real *) mymalloc("forcegrid", bytes = maxfftsize * sizeof(d_fftw_real))))
    {
      printf("failed to allocate memory for `FFT-forcegrid' (%g MB).\n", bytes / (1024.0 * 1024.0));
      endrun(1);
    }
  bytes_tot += bytes;

  part = NULL;
  part_sortindex = NULL;
  if(particle_list)
    {
      if(!
         (part = (struct part_slab_data *) mymalloc("part", bytes = 8 * NumPart * sizeof(struct part_slab_data))))
        {
          printf("failed to allocate memory for `part' (%g MB).\n", bytes / (1024.0 * 1024.0));
          endrun(1);
        }
      bytes_tot += bytes;

      if(!(part_sortindex = (int *) mymalloc("part_sortindex", bytes = 8 * NumPart * sizeof(int))))
        {
          printf("failed to allocate memory for `part_sortindex' (%g MB).\n", bytes / (1024.0 * 1024.0));
          endrun(1);
        }
      bytes_tot += bytes;
    }

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  if(!(tidal_workspace = (fftw_real *) mymalloc("tidal_workspace", bytes = maxfftsize * sizeof(d_fftw_real))))
    {
      printf("failed to allocate memory for `FFT-tidal_workspace' (%g MB).\n", bytes / (1024.0 * 1024.0));
      endrun(1);
    }
#endif

  if(ThisTask == 0)
    printf(" ..using %g MByte for non-periodic FFT computation. (presently allocated %g MB)\n",
	   bytes_tot / (1024.0 * 1024.0), AllocatedBytes / (1024.0 * 1024.0));

  workspace = forcegrid;

  d_rhogrid = (d_fftw_real *) rhogrid;
  d_forcegrid = (d_fftw_real *) forcegrid;
  d_workspace = (d_fftw_real *) workspace;
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  d_tidal_workspace = (d_fftw_real *) tidal_workspace;
#endif
}


void pm_init_nonperiodic_allocate(void) {pm_init_nonperiodic_allocate_impl(true);}

/*! This function frees the memory allocated for the non-periodic FFT
 *  computation. (With the exception of the Greens function(s), which are kept
 *  statically in memory for the next force computation.)
 */
void pm_init_nonperiodic_free(void)
{
  /* deallocate memory */
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  myfree(tidal_workspace);
#endif
  if(part_sortindex) {myfree(part_sortindex);}
  if(part) {myfree(part);}
  myfree(forcegrid);
}


/*! This function sets-up the Greens function for the non-periodic potential
 *  in real space, and then converts it to Fourier space by means of a FFT.
 */
void pm_setup_nonperiodic_kernel(void)
{
  long i, j, k, x, y, z, ip;
  double xx, yy, zz, r, u, fac;
  double kx, ky, kz, k2, fx, fy, fz, ff;

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  pm_nonperiodic_potential_valid_grnr = -1;
#endif

  if(ThisTask == 0)
    printf("Setting up non-periodic PM kernel (GRID=%d)  presently allocated=%g MB).\n", (int) GRID,
	   AllocatedBytes / (1024.0 * 1024.0));

  /* now set up kernel and its Fourier transform */

  pm_init_nonperiodic_allocate();

#if !defined(BOX_PERIODIC)
    for(i = 0; i < fftsize; i++) {kernel[0][i] = 0;}	/* clear local density field */
#ifdef DM_SCALARFIELD_SCREENING
    for(i = 0; i < fftsize; i++) {kernel_scalarfield[0][i] = 0;}	/* clear local density field */
#endif

  for(i = slabstart_x; i < (slabstart_x + nslab_x); i++)
    for(j = 0; j < GRID; j++)
      for(k = 0; k < GRID; k++)
	{
	  xx = ((double) i) / GRID;
	  yy = ((double) j) / GRID;
	  zz = ((double) k) / GRID;

	  if(xx >= 0.5) {xx -= 1.0;}
	  if(yy >= 0.5) {yy -= 1.0;}
	  if(zz >= 0.5) {zz -= 1.0;}

	  r = sqrt(xx * xx + yy * yy + zz * zz);
	  u = 0.5 * r / (((double) PM_ASMTH) / GRID);
	  fac = 1 - erfc(u);

	  if(r > 0)
	    {kernel[0][GRID * GRID2 * (i - slabstart_x) + GRID2 * j + k] = -fac / r;}
	  else
	    {kernel[0][GRID * GRID2 * (i - slabstart_x) + GRID2 * j + k] = -1 / (sqrt(M_PI) * (((double) PM_ASMTH) / GRID));}
#ifdef DM_SCALARFIELD_SCREENING
	  if(r > 0)
	    {kernel_scalarfield[0][GRID * GRID2 * (i - slabstart_x) + GRID2 * j + k] = -fac * All.ScalarBeta * exp(-r / All.ScalarScreeningLength) / r;}
	  else
	    {kernel_scalarfield[0][GRID * GRID2 * (i - slabstart_x) + GRID2 * j + k] = -1 / (sqrt(M_PI) * (((double) PM_ASMTH) / GRID));}
#endif
	}

  /* do the forward transform of the kernel */
  fftw_execute(fft_forward_kernel0_plan);
#ifdef DM_SCALARFIELD_SCREENING
  fftw_execute(fft_forward_kernel_scalarfield0_plan); 
#endif
#endif


#if defined(PM_PLACEHIGHRESREGION)
  for(i = 0; i < fftsize; i++)	/* clear local density field */
    kernel[1][i] = 0;
#ifdef DM_SCALARFIELD_SCREENING
  for(i = 0; i < fftsize; i++)	/* clear local density field */
    kernel_scalarfield[1][i] = 0;
#endif
  for(i = slabstart_x; i < (slabstart_x + nslab_x); i++)
    for(j = 0; j < GRID; j++)
      for(k = 0; k < GRID; k++)
	{
	  xx = ((double) i) / GRID;
	  yy = ((double) j) / GRID;
	  zz = ((double) k) / GRID;

	  if(xx >= 0.5)
	    xx -= 1.0;
	  if(yy >= 0.5)
	    yy -= 1.0;
	  if(zz >= 0.5)
	    zz -= 1.0;

	  r = sqrt(xx * xx + yy * yy + zz * zz);

	  u = 0.5 * r / (((double) PM_ASMTH) / GRID);

	  fac = erfc(u * All.Asmth[1] / All.Asmth[0]) - erfc(u);

	  if(r > 0)
	    kernel[1][GRID * GRID2 * (i - slabstart_x) + GRID2 * j + k] = -fac / r;
	  else
	    {
	      fac = 1 - All.Asmth[1] / All.Asmth[0];
	      kernel[1][GRID * GRID2 * (i - slabstart_x) + GRID2 * j + k] =
		-fac / (sqrt(M_PI) * (((double) PM_ASMTH) / GRID));
	    }
#ifdef DM_SCALARFIELD_SCREENING
	  if(r > 0)
	    kernel_scalarfield[1][GRID * GRID2 * (i - slabstart_x) + GRID2 * j + k] =
	      -fac * All.ScalarBeta * exp(-r / All.ScalarScreeningLength) / r;
	  else
	    {
	      fac = 1 - All.Asmth[1] / All.Asmth[0];
	      kernel_scalarfield[1][GRID * GRID2 * (i - slabstart_x) + GRID2 * j + k] =
		-fac / (sqrt(M_PI) * (((double) PM_ASMTH) / GRID));
	    }
#endif
	}

  report_memory_usage(&HighMark_pmnonperiodic, "PM_NONPERIODIC_SETUP");

  /* do the forward transform of the kernel */
  fftw_execute(fft_forward_kernel1_plan);
#ifdef DM_SCALARFIELD_SCREENING
  fftw_execute(fft_forward_kernel_scalarfield1_plan); 
#endif
#endif

  /* deconvolve the Greens function twice with the CIC kernel */

  for(y = slabstart_y; y < slabstart_y + nslab_y; y++)
    for(x = 0; x < GRID; x++)
      for(z = 0; z < GRID / 2 + 1; z++)
	{
	  if(x > GRID / 2)
	    kx = x - GRID;
	  else
	    kx = x;
	  if(y > GRID / 2)
	    ky = y - GRID;
	  else
	    ky = y;
	  if(z > GRID / 2)
	    kz = z - GRID;
	  else
	    kz = z;

	  k2 = kx * kx + ky * ky + kz * kz;

	  if(k2 > 0)
	    {
	      fx = fy = fz = 1;
	      if(kx != 0)
		{
		  fx = (M_PI * kx) / GRID;
		  fx = sin(fx) / fx;
		}
	      if(ky != 0)
		{
		  fy = (M_PI * ky) / GRID;
		  fy = sin(fy) / fy;
		}
	      if(kz != 0)
		{
		  fz = (M_PI * kz) / GRID;
		  fz = sin(fz) / fz;
		}
	      ff = 1 / (fx * fy * fz);
	      ff = ff * ff * ff * ff;

	      ip = GRID * (GRID / 2 + 1) * (y - slabstart_y) + (GRID / 2 + 1) * x + z;
#if !defined(BOX_PERIODIC)
	      cmplx_re(fft_of_kernel[0][ip]) *= ff;
	      cmplx_im(fft_of_kernel[0][ip]) *= ff;
#ifdef DM_SCALARFIELD_SCREENING
	      cmplx_re(fft_of_kernel_scalarfield[0][ip]) *= ff;
	      cmplx_im(fft_of_kernel_scalarfield[0][ip]) *= ff;
#endif
#endif
#if defined(PM_PLACEHIGHRESREGION)
	      cmplx_re(fft_of_kernel[1][ip]) *= ff;
	      cmplx_im(fft_of_kernel[1][ip]) *= ff;
#ifdef DM_SCALARFIELD_SCREENING
	      cmplx_re(fft_of_kernel_scalarfield[1][ip]) *= ff;
	      cmplx_im(fft_of_kernel_scalarfield[1][ip]) *= ff;
#endif
#endif
	    }
	}
  /* end deconvolution */

  pm_init_nonperiodic_free();
}

/* pmforce_is_particle_high_res() moved verbatim to gravity/pm_highres_region.h (now device-callable,
 * shared with the gravity tree walks). */

/*! Calculates the long-range non-periodic forces using the PM method.  The
 *  potential is Gaussian filtered with Asmth, given in mesh-cell units. The
 *  potential is finite differenced using a 4-point finite differencing
 *  formula to obtain the force fields, which are then interpolated to the
 *  particle positions. We carry out a CIC charge assignment, and compute the
 *  potenial by Fourier transform methods. The CIC kernel is deconvolved.
 */
static int pmforce_nonperiodic_impl(int grnr, int with_tidal)
{
  double fac, to_slab_fac;
  long num_on_grid, num_field_points;
  int *localfield_count, *localfield_first, *localfield_offset, *localfield_recv;
  large_array_offset *localfield_globalindex;
  d_fftw_real *localfield_d_data;
  fftw_real *localfield_data;
#if !defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE) || defined(DM_SCALARFIELD_SCREENING)
  (void)with_tidal;
#endif

#ifdef DM_SCALARFIELD_SCREENING
  int phase; double kscreening2;
  kscreening2 = pow(All.BoxSize / All.ScalarScreeningLength / (2 * M_PI), 2);
#endif

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  pm_nonperiodic_potential_valid_grnr = -1;
#endif

  if(ThisTask == 0) {printf("Starting non-periodic PM calculation (grid=%d , presently allocated=%g MB).\n", grnr, AllocatedBytes / (1024.0 * 1024.0));}
  fac = All.G / pow(All.TotalMeshSize[grnr], 4) * pow(All.TotalMeshSize[grnr] / GRID, 3);	/* to get potential */
  fac *= 1 / (2 * All.TotalMeshSize[grnr] / GRID);	/* for finite differencing */

  to_slab_fac = GRID / All.TotalMeshSize[grnr];

  /* first, check whether all particles lie in the allowed region */
  if(pm_nonperiodic_check_bounds(grnr)) {return 1;}

  std::unique_ptr<GpuPmMesh, decltype(&gpu_pm_mesh_release)> gpu_mesh(NULL, gpu_pm_mesh_release);
#ifndef DM_SCALARFIELD_SCREENING
  gpu_mesh.reset(gpu_pm_mesh_prepare(GRID, grnr, to_slab_fac, with_tidal ? 9 : 3));
#endif
  pm_init_nonperiodic_allocate_impl(!gpu_mesh);

#ifdef DM_SCALARFIELD_SCREENING
  for(phase = 0; phase < 2; phase++)
    {
      const int skip_type0 = (phase == 1) ? 1 : 0;
#else
      const int skip_type0 = 0;
#endif
      pm_nonperiodic_build_and_link_cells(grnr, skip_type0, to_slab_fac,
                                          &num_on_grid, &num_field_points,
                                          &localfield_globalindex, &localfield_d_data,
                                          &localfield_first, &localfield_count,
                                          &localfield_offset, &localfield_recv, gpu_mesh.get());
      localfield_data = (fftw_real *) localfield_d_data;

      /* now bin the local particle data onto the mesh list (OpenMP atomic when large) */
      if(!gpu_mesh) {pm_nonperiodic_cic_bin(grnr, to_slab_fac, localfield_d_data, num_field_points, num_on_grid);}

      /* clear local FFT-mesh density field */
      pm_nonperiodic_zero(d_rhogrid, fftsize);

      /* exchange counts and build persistent sparse P2P exchange plan (exchanges globalindex ONCE) */
      MPI_Alltoall(localfield_count, 1, MPI_INT, localfield_recv, 1, MPI_INT, MPI_COMM_WORLD);
      struct pm_nonperiodic_p2p_plan p2p_plan;
      pm_nonperiodic_p2p_plan_init(&p2p_plan, localfield_globalindex, localfield_count, localfield_offset, localfield_recv);

      /* exchange density contributions and scatter in exact ThisTask ^ level XOR order */
      pm_nonperiodic_scatter_density(&p2p_plan, d_rhogrid, localfield_d_data,
                                     localfield_globalindex, localfield_count, localfield_offset, localfield_recv);

      report_memory_usage(&HighMark_pmnonperiodic, "PM_NONPERIODIC");

      /* Do the FFT of the density field */
      fftw_execute(fft_forward_plan);

      /* multiply with the Fourier transform of the Green's function (kernel) */
      {
	const long long kspace_work = (long long) nslab_y * (long long) GRID * (long long) (GRID / 2 + 1);
	const int kspace_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, kspace_work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(kspace_threaded)
#endif
	for(long y = 0; y < (long) nslab_y; y++)
	  for(long x = 0; x < GRID; x++)
	    {
	      const size_t row_base = (size_t) GRID * (GRID / 2 + 1) * y + (size_t) (GRID / 2 + 1) * x;
	      for(long z = 0; z < GRID / 2 + 1; z++)
		{
		  const size_t ip = row_base + z;
		  double re, im;
#ifdef DM_SCALARFIELD_SCREENING
		  if(phase == 1)
		    {
		      re = cmplx_re(fft_of_rhogrid[ip]) * cmplx_re(fft_of_kernel_scalarfield[grnr][ip]) -
		           cmplx_im(fft_of_rhogrid[ip]) * cmplx_im(fft_of_kernel_scalarfield[grnr][ip]);
		      im = cmplx_re(fft_of_rhogrid[ip]) * cmplx_im(fft_of_kernel_scalarfield[grnr][ip]) +
		           cmplx_im(fft_of_rhogrid[ip]) * cmplx_re(fft_of_kernel_scalarfield[grnr][ip]);
		    }
		  else
#endif
		    {
		      re = cmplx_re(fft_of_rhogrid[ip]) * cmplx_re(fft_of_kernel[grnr][ip]) -
		           cmplx_im(fft_of_rhogrid[ip]) * cmplx_im(fft_of_kernel[grnr][ip]);
		      im = cmplx_re(fft_of_rhogrid[ip]) * cmplx_im(fft_of_kernel[grnr][ip]) +
		           cmplx_im(fft_of_rhogrid[ip]) * cmplx_re(fft_of_kernel[grnr][ip]);
		    }
		  cmplx_re(fft_of_rhogrid[ip]) = re;
		  cmplx_im(fft_of_rhogrid[ip]) = im;
		}
	    }
      }

      /* get the potential by inverse FFT */
      fftw_execute(fft_inverse_plan);

      /* Now rhogrid holds the potential */

#ifdef EVALPOTENTIAL		/* get the potential if desired (before any transpose) */
      pm_nonperiodic_gather_field(&p2p_plan, rhogrid, localfield_data,
                                  localfield_globalindex, localfield_count, localfield_offset, localfield_recv);

      /* read out the potential values which all have been assembled in localfield_data */
      const double pot_fac = fac * (2.0 * All.TotalMeshSize[grnr] / GRID);
      if(gpu_mesh) {gpu_pm_mesh_readout(gpu_mesh.get(), localfield_data, 1, -1, pot_fac);}
      else
      {
	const long npart_grid = num_on_grid / 8;
	const int pot_threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) npart_grid);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(pot_threaded)
#endif
	for(long p = 0; p < npart_grid; p++)
	  {
	    const long k = 8 * p;
	    const int pid = (part[k].partindex >> 3);
#ifdef DM_SCALARFIELD_SCREENING
	    if(phase == 1 && P[pid].Type == 0) {continue;}
#endif
#ifdef PM_PLACEHIGHRESREGION
	    if(grnr == 1 && !pmforce_is_particle_high_res(P[pid].Type, P[pid].Pos)) {continue;}
#endif
	    P[pid].PM_Potential += pm_nonperiodic_cic_readout_entry(k, pid, grnr, to_slab_fac, localfield_data) * pot_fac;
	  }
      }
#endif

      /* get the force components (and fused tidal tensor when requested) by finite differencing
         the potential for each dimension, and send back the results to the right CPUs */
      {
	const long npart_grid = num_on_grid / 8;
	const int readout_threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) npart_grid);

#if defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE) && !defined(DM_SCALARFIELD_SCREENING)
	if(with_tidal)
	  {
	    /* Streamlined 3-grid fused force + tidal sequence:
	     *  - Copy untransposed potential rhogrid -> tidal_workspace ONCE.
	     *  - Evaluate all untransposed components (force dim=2,1; tidal dim=5,4,3) from rhogrid.
	     *  - transposeAz(rhogrid, forcegrid) -> tidal dim=1 -> transposeBz(forcegrid, rhogrid).
	     *  - transposeA(tidal_workspace, forcegrid) -> tidal_workspace holds A-transposed potential,
	     *    rhogrid is dead scratch for transposeB -> evaluate force dim=0 and tidal dim=2,0!
	     * Eliminates 1 transposeA + 1 transposeB(rhogrid) + 1 full grid copy, and fuses all 9
	     * CIC particle readouts into a single interleaved pass over NumPart. */
	    pm_nonperiodic_potential_valid_grnr = -1;
	    if(ThisTask == 0)
	      printf("Starting non-periodic PM-TIDAL calculation (grid=%d, fused with force).\n", grnr);
	    const double grid_inv_size = (double) GRID / All.TotalMeshSize[grnr];
	    const double diag_prefac = -2.0 * grid_inv_size * fac;
	    const double offdiag_prefac = -0.5 * fac * grid_inv_size;

	    fftw_real *fused9 = NULL;
	    const int halo_batched_ok = pm_nonperiodic_halo_eval_and_gather(
	        PM_NP_EVAL_FUSED9, rhogrid, fac, diag_prefac, offdiag_prefac,
	        num_field_points, &p2p_plan, localfield_globalindex,
	        localfield_count, localfield_offset, localfield_recv, &fused9);

	    if(!halo_batched_ok)
	      {
	        fused9 = pm_nonperiodic_alloc_fused_readout(num_field_points, 9);

	        auto store_or_readout = [&](int slot, int is_tidal, int comp) {
	          if(fused9)
	            {
	              pm_nonperiodic_pack_interleaved(fused9, 9, slot, localfield_data, num_field_points);
	              return;
	            }
                  if(gpu_mesh)
                    {
                      gpu_pm_mesh_readout(gpu_mesh.get(), localfield_data, 1, slot);
                      return;
                    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(readout_threaded)
#endif
	          for(long p = 0; p < npart_grid; p++)
	            {
	              const long k = 8 * p;
	              const int pid = (part[k].partindex >> 3);
#ifdef PM_PLACEHIGHRESREGION
	              if(grnr == 1 && !pmforce_is_particle_high_res(P[pid].Type, P[pid].Pos)) {continue;}
#endif
	              const double val = pm_nonperiodic_cic_readout_entry(k, pid, grnr, to_slab_fac, localfield_data);
	              if(!is_tidal) {P[pid].GravPM[comp] += val;}
	              else
	                {
	                  switch(comp)
	                    {
	                    case 0: P[pid].tidal_tensorpsPM[0][0] += val; break;
	                    case 1: P[pid].tidal_tensorpsPM[0][1] += val; break;
	                    case 2: P[pid].tidal_tensorpsPM[0][2] += val; break;
	                    case 3: P[pid].tidal_tensorpsPM[1][1] += val; break;
	                    case 4: P[pid].tidal_tensorpsPM[1][2] += val; break;
	                    case 5: P[pid].tidal_tensorpsPM[2][2] += val; break;
	                    default: break;
	                    }
	                }
	            }
	        };

	        pm_nonperiodic_copy_grid(tidal_workspace, rhogrid, maxfftsize);

	        /* Untransposed forces (dim=2, 1) */
	        for(int dim = 2; dim >= 1; dim--)
	          {
	            pm_nonperiodic_diff_force(dim, rhogrid, forcegrid, fac);
	            pm_nonperiodic_gather_field(&p2p_plan, forcegrid, localfield_data,
	                                        localfield_globalindex, localfield_count, localfield_offset, localfield_recv);
	            store_or_readout(dim, 0, dim);
	          }
	        /* Untransposed tidal components (dim=5, 4, 3) */
	        const int unt_tid[3] = {5, 4, 3};
	        for(int ti = 0; ti < 3; ti++)
	          {
	            const int td = unt_tid[ti];
	            pm_nonperiodic_diff_tidal(td, rhogrid, forcegrid, diag_prefac, offdiag_prefac);
	            pm_nonperiodic_gather_field(&p2p_plan, forcegrid, localfield_data,
	                                        localfield_globalindex, localfield_count, localfield_offset, localfield_recv);
	            store_or_readout(3 + td, 1, td);
	          }

	        /* Az-transposed tidal component (dim=1: xy); rhogrid is overwritten and then dead scratch */
	        pm_nonperiodic_transposeAz(rhogrid, forcegrid);
	        pm_nonperiodic_diff_tidal(1, rhogrid, forcegrid, diag_prefac, offdiag_prefac);
	        pm_nonperiodic_transposeBz(forcegrid, rhogrid);
	        pm_nonperiodic_gather_field(&p2p_plan, forcegrid, localfield_data,
	                                    localfield_globalindex, localfield_count, localfield_offset, localfield_recv);
	        store_or_readout(3 + 1, 1, 1);

	        /* Single transposeA of potential in tidal_workspace; rhogrid serves as dead scratch for transposeB */
	        pm_nonperiodic_transposeA(tidal_workspace, forcegrid);

	        /* A-transposed force dim=0 (x) */
	        pm_nonperiodic_diff_force(0, tidal_workspace, forcegrid, fac);
	        pm_nonperiodic_transposeB(forcegrid, rhogrid);
	        pm_nonperiodic_gather_field(&p2p_plan, forcegrid, localfield_data,
	                                    localfield_globalindex, localfield_count, localfield_offset, localfield_recv);
	        store_or_readout(0, 0, 0);

	        /* A-transposed tidal dim=2 (xz) and dim=0 (xx) */
	        const int tr_tid[2] = {2, 0};
	        for(int ti = 0; ti < 2; ti++)
	          {
	            const int td = tr_tid[ti];
	            pm_nonperiodic_diff_tidal(td, tidal_workspace, forcegrid, diag_prefac, offdiag_prefac);
	            pm_nonperiodic_transposeB(forcegrid, rhogrid);
	            pm_nonperiodic_gather_field(&p2p_plan, forcegrid, localfield_data,
	                                        localfield_globalindex, localfield_count, localfield_offset, localfield_recv);
	            store_or_readout(3 + td, 1, td);
	          }
	      }

	    /* Single fused interleaved CIC readout for all 3 force + 6 tidal components */
	    if(fused9)
	      {
                if(gpu_mesh) {gpu_pm_mesh_readout(gpu_mesh.get(), fused9, 9, 0);}
                else
                  {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(readout_threaded)
#endif
	        for(long p = 0; p < npart_grid; p++)
	          {
	            const long k = 8 * p;
	            const int pid = (part[k].partindex >> 3);
#ifdef PM_PLACEHIGHRESREGION
	            if(grnr == 1 && !pmforce_is_particle_high_res(P[pid].Type, P[pid].Pos)) {continue;}
#endif
	            double v[9];
	            pm_nonperiodic_cic_readout_interleaved<9>(k, pid, grnr, to_slab_fac, fused9, v);
	            P[pid].GravPM[0] += v[0];
	            P[pid].GravPM[1] += v[1];
	            P[pid].GravPM[2] += v[2];
	            P[pid].tidal_tensorpsPM[0][0] += v[3];
	            P[pid].tidal_tensorpsPM[0][1] += v[4];
	            P[pid].tidal_tensorpsPM[0][2] += v[5];
	            P[pid].tidal_tensorpsPM[1][1] += v[6];
	            P[pid].tidal_tensorpsPM[1][2] += v[7];
	            P[pid].tidal_tensorpsPM[2][2] += v[8];
	          }
                  }
	        free(fused9);
	      }
	    if(ThisTask == 0)
	      printf(" ..done PM-TIDAL.\n");
	  }
	else
#endif
	  {
	    fftw_real *fused3 = NULL;
	    const int halo_batched_f3 = pm_nonperiodic_halo_eval_and_gather(
	        PM_NP_EVAL_FORCE3, rhogrid, fac, 0.0, 0.0,
	        num_field_points, &p2p_plan, localfield_globalindex,
	        localfield_count, localfield_offset, localfield_recv, &fused3);

	    if(halo_batched_f3)
	      {
#if defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE) && !defined(DM_SCALARFIELD_SCREENING)
	        /* rhogrid was never transposed or overwritten: potential remains valid directly! */
	        pm_nonperiodic_potential_valid_grnr = grnr;
#endif
	      }
	    else
	      {
	        fused3 = pm_nonperiodic_alloc_fused_readout(num_field_points, 3);

	        for(int dim = 2; dim >= 0; dim--)	/* Calculate each component of the force. */
	          {
	            if(dim == 0)
	              {
#if defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE) && !defined(DM_SCALARFIELD_SCREENING)
	                pm_nonperiodic_copy_grid(tidal_workspace, rhogrid, maxfftsize);
#endif
	                pm_nonperiodic_transposeA(rhogrid, forcegrid);
	              }

	            pm_nonperiodic_diff_force(dim, rhogrid, forcegrid, fac);

	            if(dim == 0)
	              {
	                pm_nonperiodic_transposeB(forcegrid, rhogrid);
#if defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE) && !defined(DM_SCALARFIELD_SCREENING)
	                pm_nonperiodic_copy_grid(rhogrid, tidal_workspace, maxfftsize);
	                pm_nonperiodic_potential_valid_grnr = grnr;
#endif
	              }

	            pm_nonperiodic_gather_field(&p2p_plan, forcegrid, localfield_data,
	                                        localfield_globalindex, localfield_count, localfield_offset, localfield_recv);

	            if(fused3)
	              {
	                pm_nonperiodic_pack_interleaved(fused3, 3, dim, localfield_data, num_field_points);
	              }
                    else if(gpu_mesh)
                      {
                        gpu_pm_mesh_readout(gpu_mesh.get(), localfield_data, 1, dim);
                      }
	            else
	              {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(readout_threaded)
#endif
	                for(long p = 0; p < npart_grid; p++)
	                  {
	                    const long k = 8 * p;
	                    const int pid = (part[k].partindex >> 3);
#ifdef DM_SCALARFIELD_SCREENING
	                    if(phase == 1 && P[pid].Type == 0) {continue;}
#endif
#ifdef PM_PLACEHIGHRESREGION
	                    if(grnr == 1 && !pmforce_is_particle_high_res(P[pid].Type, P[pid].Pos)) {continue;}
#endif
	                    P[pid].GravPM[dim] += pm_nonperiodic_cic_readout_entry(k, pid, grnr, to_slab_fac, localfield_data);
	                  }
	              }
	          }
	      }

	    if(fused3)
	      {
                if(gpu_mesh) {gpu_pm_mesh_readout(gpu_mesh.get(), fused3, 3, 0);}
                else
                  {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(readout_threaded)
#endif
	        for(long p = 0; p < npart_grid; p++)
	          {
	            const long k = 8 * p;
	            const int pid = (part[k].partindex >> 3);
#ifdef DM_SCALARFIELD_SCREENING
	            if(phase == 1 && P[pid].Type == 0) {continue;}
#endif
#ifdef PM_PLACEHIGHRESREGION
	            if(grnr == 1 && !pmforce_is_particle_high_res(P[pid].Type, P[pid].Pos)) {continue;}
#endif
	            double v[3];
	            pm_nonperiodic_cic_readout_interleaved<3>(k, pid, grnr, to_slab_fac, fused3, v);
	            for(int d = 0; d < 3; d++) {P[pid].GravPM[d] += v[d];}
	          }
                  }
	        free(fused3);
	      }
	  }
      }

      pm_nonperiodic_p2p_plan_free(&p2p_plan);

      /* free locallist */
      myfree(localfield_recv);
      myfree(localfield_offset);
      myfree(localfield_count);
      myfree(localfield_first);
      myfree(localfield_d_data);
      myfree(localfield_globalindex);
#ifdef DM_SCALARFIELD_SCREENING
    }
#endif

  pm_init_nonperiodic_free();

  if(ThisTask == 0)
    printf(" ..done PM.\n");

  return 0;
}

int pmforce_nonperiodic(int grnr)
{
  return pmforce_nonperiodic_impl(grnr, 0);
}

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
int pmforce_nonperiodic_with_tidal(int grnr)
{
#ifndef DM_SCALARFIELD_SCREENING
  return pmforce_nonperiodic_impl(grnr, 1);
#else
  int rc = pmforce_nonperiodic(grnr);
  if(rc == 0) {pmtidaltensor_nonperiodic_diff(grnr);}
  return rc;
#endif
}
#endif


/* The unit a transpose trades in: one row of GRID/2 values.  Counting rows rather than bytes keeps every count far inside MPI's int
   even where the byte count would not be (e.g. PMGRID 1024 on two ranks).  Made once per transpose and reused for every peer. */
static MPI_Datatype pm_nonperiodic_transpose_row_type(void)
{
  MPI_Datatype row;
  MPI_Type_contiguous((int) ((GRID / 2) * sizeof(fftw_real)), MPI_BYTE, &row);
  MPI_Type_commit(&row);
  return row;
}

/* One transpose trade with task: nslab_x x slabs_per_task[task] rows each way, from and to the block that starts at task's first slab. */
static void pm_nonperiodic_transpose_trade(fftw_real *send, fftw_real *recv, int task, MPI_Datatype row)
{
  const ptrdiff_t offset = (ptrdiff_t) (GRID / 2) * first_slab_of_task[task] * nslab_x;
  const int rows = (int) (nslab_x * slabs_per_task[task]);
  MPI_Sendrecv(send + offset, rows, row, task, TAG_KEY, recv + offset, rows, row, task, TAG_KEY, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
}

void pm_nonperiodic_transposeA(fftw_real * field, fftw_real * scratch)
{
  if(nslab_x == 0) {return;}   /* no slab here: every partner skips this rank too, and there is nothing to pack or unpack */
  const long long work = (long long) nslab_x * (long long) GRID * (long long) (GRID / 2);
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(threaded)
#endif
  for(int task = 0; task < NTask; task++)
    for(int x = 0; x < (int) nslab_x; x++)
      for(int y = (int) first_slab_of_task[task]; y < (int) (first_slab_of_task[task] + slabs_per_task[task]); y++)
	for(int z = 0; z < GRID / 2; z++)
	  {
	    scratch[(size_t) (GRID / 2) * ((size_t) first_slab_of_task[task] * nslab_x +
				(size_t) x * slabs_per_task[task] + (y - first_slab_of_task[task])) + z] =
	      field[(size_t) GRID2 * ((size_t) GRID * x + y) + z];
	  }

  MPI_Datatype row = pm_nonperiodic_transpose_row_type();
  int ngrp;
  for(ngrp = 0; ngrp < (1 << PTask); ngrp++)
    {
      int task = ThisTask ^ ngrp;

      if(task < NTask && (task == ThisTask || slabs_per_task[task] > 0))   /* a pair trades (slabs here) x (slabs there) rows each way, so nothing with a rank holding no slab; that rank skips the trade too */
	{
	  /* Self-send via MPI_Sendrecv would overflow int count for PMGRID >= 512
	   * single-rank (GRID/2 * nslab_x * slabs_per_task * sizeof(fftw_real) >= 2^31).
	   * Use memcpy for the self-send case (count promoted to size_t). */
	  if(task == ThisTask) {
	    memcpy(field + (size_t)(GRID / 2) * first_slab_of_task[task] * nslab_x,
		   scratch + (size_t)(GRID / 2) * first_slab_of_task[task] * nslab_x,
		   (size_t)(GRID / 2) * nslab_x * slabs_per_task[task] * sizeof(fftw_real));
	  } else {
	    pm_nonperiodic_transpose_trade(scratch, field, task, row);
	  }
	}
    }
  MPI_Type_free(&row);
}



void pm_nonperiodic_transposeB(fftw_real * field, fftw_real * scratch)
{
  if(nslab_x == 0) {return;}   /* no slab here: every partner skips this rank too, and there is nothing to pack or unpack */
  int task;
  MPI_Datatype row = pm_nonperiodic_transpose_row_type();
  int ngrp;
  for(ngrp = 0; ngrp < (1 << PTask); ngrp++)
    {
      task = ThisTask ^ ngrp;

      if(task < NTask && (task == ThisTask || slabs_per_task[task] > 0))   /* a pair trades (slabs here) x (slabs there) rows each way, so nothing with a rank holding no slab; that rank skips the trade too */
	{
	  /* Self-send: memcpy avoids int-count overflow for PMGRID >= 512 single-rank. */
	  if(task == ThisTask) {
	    memcpy(scratch + (size_t)(GRID / 2) * first_slab_of_task[task] * nslab_x,
		   field   + (size_t)(GRID / 2) * first_slab_of_task[task] * nslab_x,
		   (size_t)(GRID / 2) * nslab_x * slabs_per_task[task] * sizeof(fftw_real));
	  } else {
	    pm_nonperiodic_transpose_trade(field, scratch, task, row);
	  }
	}
    }
  MPI_Type_free(&row);

  const long long work = (long long) nslab_x * (long long) GRID * (long long) (GRID / 2);
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(threaded)
#endif
  for(int task = 0; task < NTask; task++)
    for(int x = 0; x < (int) nslab_x; x++)
      for(int y = (int) first_slab_of_task[task]; y < (int) (first_slab_of_task[task] + slabs_per_task[task]); y++)
	for(int z = 0; z < GRID / 2; z++)
	  {
	    field[(size_t) GRID2 * ((size_t) GRID * x + y) + z] =
	      scratch[(size_t) (GRID / 2) * ((size_t) first_slab_of_task[task] * nslab_x +
				  (size_t) x * slabs_per_task[task] + (y - first_slab_of_task[task])) + z];
	  }
}

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
void pm_nonperiodic_transposeAz(fftw_real * field, fftw_real * scratch)
{
  if(nslab_x == 0) {return;}   /* no slab here: every partner skips this rank too, and there is nothing to pack or unpack */
  int uniform_slabs = 1;
  for(int t = 0; t < NTask; t++) {if(slabs_per_task[t] != nslab_x) {uniform_slabs = 0; break;}}
  const long long work = (long long) nslab_x * (long long) (GRID / 2) * (long long) GRID;
  const int threaded = uniform_slabs && gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(threaded)
#endif
  for(int task = 0; task < NTask; task++)
    for(int x = 0; x < (int) nslab_x; x++)
      for(int y = 0; y < GRID / 2; y++)
	for(int z = (int) first_slab_of_task[task]; z < (int) (first_slab_of_task[task] + slabs_per_task[task]); z++)
	  {
	    scratch[(size_t) nslab_x * ((size_t) first_slab_of_task[task] * (GRID / 2) +
			       (size_t) x * (GRID / 2) + y) + (z - first_slab_of_task[task])] =
	      field[(size_t) GRID2 * ((size_t) GRID * x + y) + z];
	  }

  MPI_Datatype row = pm_nonperiodic_transpose_row_type();
  int ngrp;
  for(ngrp = 0; ngrp < (1 << PTask); ngrp++)
    {
      int task = ThisTask ^ ngrp;

      if(task < NTask && (task == ThisTask || slabs_per_task[task] > 0))   /* a pair trades (slabs here) x (slabs there) rows each way, so nothing with a rank holding no slab; that rank skips the trade too */
	{
	  /* Self-send via MPI_Sendrecv would overflow int count for PMGRID >= 512
	   * single-rank (GRID/2 * nslab_x * slabs_per_task * sizeof(fftw_real) >= 2^31).
	   * Use memcpy for the self-send case (count promoted to size_t). */
	  if(task == ThisTask) {
	    memcpy(field + (size_t)(GRID / 2) * first_slab_of_task[task] * nslab_x,
		   scratch + (size_t)(GRID / 2) * first_slab_of_task[task] * nslab_x,
		   (size_t)(GRID / 2) * nslab_x * slabs_per_task[task] * sizeof(fftw_real));
	  } else {
	    pm_nonperiodic_transpose_trade(scratch, field, task, row);
	  }
	}
    }
  MPI_Type_free(&row);
}



void pm_nonperiodic_transposeBz(fftw_real * field, fftw_real * scratch)
{
  if(nslab_x == 0) {return;}   /* no slab here: every partner skips this rank too, and there is nothing to pack or unpack */
  int task;
  MPI_Datatype row = pm_nonperiodic_transpose_row_type();
  int ngrp;
  for(ngrp = 0; ngrp < (1 << PTask); ngrp++)
    {
      task = ThisTask ^ ngrp;

      if(task < NTask && (task == ThisTask || slabs_per_task[task] > 0))   /* a pair trades (slabs here) x (slabs there) rows each way, so nothing with a rank holding no slab; that rank skips the trade too */
	{
	  /* Self-send: memcpy avoids int-count overflow for PMGRID >= 512 single-rank. */
	  if(task == ThisTask) {
	    memcpy(scratch + (size_t)(GRID / 2) * first_slab_of_task[task] * nslab_x,
		   field   + (size_t)(GRID / 2) * first_slab_of_task[task] * nslab_x,
		   (size_t)(GRID / 2) * nslab_x * slabs_per_task[task] * sizeof(fftw_real));
	  } else {
	    pm_nonperiodic_transpose_trade(field, scratch, task, row);
	  }
	}
    }
  MPI_Type_free(&row);

  int uniform_slabs = 1;
  for(int t = 0; t < NTask; t++) {if(slabs_per_task[t] != nslab_x) {uniform_slabs = 0; break;}}
  const long long work = (long long) nslab_x * (long long) (GRID / 2) * (long long) GRID;
  const int threaded = uniform_slabs && gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(threaded)
#endif
  for(int task = 0; task < NTask; task++)
    for(int x = 0; x < (int) nslab_x; x++)
      for(int y = 0; y < GRID / 2; y++)
	for(int z = (int) first_slab_of_task[task]; z < (int) (first_slab_of_task[task] + slabs_per_task[task]); z++)
	  {
	    field[(size_t) GRID2 * ((size_t) GRID * x + y) + z] =
	      scratch[(size_t) nslab_x * ((size_t) first_slab_of_task[task] * (GRID / 2) +
				 (size_t) x * (GRID / 2) + y) + (z - first_slab_of_task[task])];
	  }
}

#endif

/* a full transpose */
/*
void pm_nonperiodic_transpose(fftw_real *field, fftw_real *scratch)
{
  MPI_Request *requests;
  int x, y, z, k, task;
  int nrequests = 0;


requests =  (MPI_Request *)  mymalloc("requests", 2 * NTask * sizeof(MPI_Request));

  for(task = 0; task < NTask; task++)
    for(x = 0; x < nslab_x; x++)
      for(y = first_slab_of_task[task]; y < first_slab_of_task[task] + slabs_per_task[task]; y++)
	for(z = 0; z < GRID2; z++)
	  {
	    scratch[GRID2 *  (first_slab_of_task[task] * nslab_x   +
			      x *  slabs_per_task[task] + (y - first_slab_of_task[task])) + z] =
	      field[GRID2 * (GRID * x + y) + z];
	  }


  for(task = 0; task < NTask; task++)
    {
      MPI_Isend(scratch + GRID2 * first_slab_of_task[task] * nslab_x,
		GRID2 * nslab_x * slabs_per_task[task] * sizeof(fftw_real),
		MPI_BYTE, task, TAG_KEY, MPI_COMM_WORLD,
		&requests[nrequests++]);

      MPI_Irecv(field + GRID2 * first_slab_of_task[task] * nslab_x,
		GRID2 * nslab_x * slabs_per_task[task] * sizeof(fftw_real),
		MPI_BYTE, task, TAG_KEY, MPI_COMM_WORLD,
		&requests[nrequests++]);
    }


  MPI_Waitall(nrequests, requests, MPI_STATUSES_IGNORE);


  memcpy(scratch, field, GRID2*GRID*nslab_x *sizeof(fftw_real));

  for(x = 0; x < nslab_x; x++)
    for(y = 0; y < GRID; y++)
      for(z = 0; z < GRID; z++)
	{
	  field[GRID2 * (GRID * x + y) + z] =
	    scratch[GRID2 * (x + y * nslab_x) + z];
	}

  myfree(requests);
}
*/



/*! Calculates the long-range non-periodic potential using the PM method.  The
 *  potential is Gaussian filtered with Asmth, given in mesh-cell units.  We
 *  carry out a CIC charge assignment, and compute the potenial by Fourier
 *  transform methods. The CIC kernel is deconvolved.
 */
int pmpotential_nonperiodic(int grnr)
{
  double fac, to_slab_fac;
  long num_on_grid, num_field_points;
  int *localfield_count, *localfield_first, *localfield_offset, *localfield_recv;
  large_array_offset *localfield_globalindex;
  d_fftw_real *localfield_d_data;
  fftw_real *localfield_data;

  if(ThisTask == 0)
    printf("Starting non-periodic PM-potential calculation (grid=%d , presently allocated=%g MB).\n", grnr,
	   AllocatedBytes / (1024.0 * 1024.0));

  fac = All.G / pow(All.TotalMeshSize[grnr], 4) * pow(All.TotalMeshSize[grnr] / GRID, 3);	/* to get potential */

  to_slab_fac = GRID / All.TotalMeshSize[grnr];

  /* first, check whether all particles lie in the allowed region */
  if(pm_nonperiodic_check_bounds(grnr)) {return 1;}

  pm_init_nonperiodic_allocate();
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  pm_nonperiodic_potential_valid_grnr = -1;
#endif

  pm_nonperiodic_build_and_link_cells(grnr, 0, to_slab_fac,
                                      &num_on_grid, &num_field_points,
                                      &localfield_globalindex, &localfield_d_data,
                                      &localfield_first, &localfield_count,
                                      &localfield_offset, &localfield_recv);
  localfield_data = (fftw_real *) localfield_d_data;

  /* now bin the local particle data onto the mesh list */
  pm_nonperiodic_cic_bin(grnr, to_slab_fac, localfield_d_data, num_field_points, num_on_grid);

  /* clear local FFT-mesh density field */
  pm_nonperiodic_zero(d_rhogrid, fftsize);

  /* exchange data and add contributions to the local mesh-path */
  MPI_Alltoall(localfield_count, 1, MPI_INT, localfield_recv, 1, MPI_INT, MPI_COMM_WORLD);
  struct pm_nonperiodic_p2p_plan p2p_plan;
  pm_nonperiodic_p2p_plan_init(&p2p_plan, localfield_globalindex, localfield_count, localfield_offset, localfield_recv);
  pm_nonperiodic_scatter_density(&p2p_plan, d_rhogrid, localfield_d_data,
                                 localfield_globalindex, localfield_count, localfield_offset, localfield_recv);

  report_memory_usage(&HighMark_pmnonperiodic, "PM_NONPERIODIC_POTENTIAL");

  /* Do the FFT of the density field */
  fftw_execute(fft_forward_plan);

  /* multiply with the Fourier transform of the Green's function (kernel) */
  {
    const long long kspace_work = (long long) nslab_y * (long long) GRID * (long long) (GRID / 2 + 1);
    const int kspace_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, kspace_work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(kspace_threaded)
#endif
    for(long y = 0; y < (long) nslab_y; y++)
      for(long x = 0; x < GRID; x++)
        {
          const size_t row_base = (size_t) GRID * (GRID / 2 + 1) * y + (size_t) (GRID / 2 + 1) * x;
          for(long z = 0; z < GRID / 2 + 1; z++)
            {
              const size_t ip = row_base + z;
              const double re = cmplx_re(fft_of_rhogrid[ip]) * cmplx_re(fft_of_kernel[grnr][ip]) -
                                cmplx_im(fft_of_rhogrid[ip]) * cmplx_im(fft_of_kernel[grnr][ip]);
              const double im = cmplx_re(fft_of_rhogrid[ip]) * cmplx_im(fft_of_kernel[grnr][ip]) +
                                cmplx_im(fft_of_rhogrid[ip]) * cmplx_re(fft_of_kernel[grnr][ip]);
              cmplx_re(fft_of_rhogrid[ip]) = re;
              cmplx_im(fft_of_rhogrid[ip]) = im;
            }
        }
  }

  /* get the potential by inverse FFT */
  fftw_execute(fft_inverse_plan);

  /* Now rhogrid holds the potential: send the potential components to the right processors */
  pm_nonperiodic_gather_field(&p2p_plan, rhogrid, localfield_data,
                              localfield_globalindex, localfield_count, localfield_offset, localfield_recv);

  /* read out the potential values which all have been assembled in localfield_data */
  {
    const long npart_grid = num_on_grid / 8;
    const int pot_threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) npart_grid);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(pot_threaded)
#endif
    for(long p = 0; p < npart_grid; p++)
      {
        const long k = 8 * p;
        const int pid = (part[k].partindex >> 3);
#ifdef PM_PLACEHIGHRESREGION
        if(grnr == 1 && !pmforce_is_particle_high_res(P[pid].Type, P[pid].Pos)) {continue;}
#endif
        const double pot = pm_nonperiodic_cic_readout_entry(k, pid, grnr, to_slab_fac, localfield_data);
#if defined(EVALPOTENTIAL) || defined(COMPUTE_POTENTIAL_ENERGY) || defined(OUTPUT_POTENTIAL)
        P[pid].Potential += fac * pot;
#else
        (void)pot;
#endif
      }
  }

  pm_nonperiodic_p2p_plan_free(&p2p_plan);

  /* free locallist */
  myfree(localfield_recv);
  myfree(localfield_offset);
  myfree(localfield_count);
  myfree(localfield_first);
  myfree(localfield_d_data);
  myfree(localfield_globalindex);

  pm_init_nonperiodic_free();

  if(ThisTask == 0)
    printf(" ..done PM potential.\n");

  return 0;
}


int pm_nonperiodic_compare_sortindex(const void *a, const void *b)
{
  if(part[*(int *) a].globalindex < part[*(int *) b].globalindex) {return -1;}
  if(part[*(int *) a].globalindex > part[*(int *) b].globalindex) {return +1;}
  return 0;
}

/* Stable merge sort of the cell-list index by mesh offset. `depth` > 0 sorts the two halves as concurrent OpenMP tasks, each
 * with its own half of the scratch array; the merges are the same, so the order is identical to the serial sort. */
static void msort_pmnonperiodic_with_tmp(int *b, size_t n, int *t, int depth)
{
  int *tmp;
  int *b1, *b2;
  size_t n1, n2;

  if(n <= 1)
    return;

  n1 = n / 2;
  n2 = n - n1;
  b1 = b;
  b2 = b + n1;

  if(depth > 0 && n > 65536)
    {
#ifdef _OPENMP
#pragma omp task
#endif
      msort_pmnonperiodic_with_tmp(b1, n1, t, depth - 1);
      msort_pmnonperiodic_with_tmp(b2, n2, t + n1, depth - 1);
#ifdef _OPENMP
#pragma omp taskwait
#endif
    }
  else
    {
      msort_pmnonperiodic_with_tmp(b1, n1, t, 0);
      msort_pmnonperiodic_with_tmp(b2, n2, t, 0);
    }

  tmp = t;

  while(n1 > 0 && n2 > 0)
    {
      if(part[*b1].globalindex <= part[*b2].globalindex)
	{
	  --n1;
	  *tmp++ = *b1++;
	}
      else
	{
	  --n2;
	  *tmp++ = *b2++;
	}
    }

  if(n1 > 0)
    memcpy(tmp, b1, n1 * sizeof(int));

  memcpy(b, t, (n - n2) * sizeof(int));
}

/* Note: `cmp` is always `pm_nonperiodic_compare_sortindex` (ordering by `part[idx].globalindex`),
 * matching `msort_pmnonperiodic_with_tmp` above. Both radix and merge paths preserve stable order. */
void mysort_pmnonperiodic(void *b, size_t n, size_t s, int (*cmp) (const void *, const void *))
{
  (void) cmp;
  int *arr = (int *) b;
  if(n <= 1) {return;}

  /* Parallel 8-bit stable LSD radix sort over non-negative part[idx].globalindex keys:
   * O(N) linear time across all OpenMP threads with zero serial top merge and bounded scratch
   * (<= 512 MiB; falls back cleanly to merge sort on negative key, cap exceed, or OOM). */
  if(s == sizeof(int) && n >= 4096)
    {
      struct PmRadixItem { uint64_t key; int idx; };
      static constexpr size_t PM_RADIX_CAP_BYTES = 512ULL * 1024ULL * 1024ULL;
      int nblk = 1;
      const int threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n);
#ifdef _OPENMP
      if(threaded) {nblk = omp_get_max_threads();}
#endif
      if(nblk < 1) {nblk = 1;}
      if(nblk > PM_NONPERIODIC_MAX_BLOCKS) {nblk = PM_NONPERIODIC_MAX_BLOCKS;}
      const size_t hist_bytes = (size_t) nblk * 256ULL * sizeof(size_t);
      const size_t item_budget = (PM_RADIX_CAP_BYTES > hist_bytes) ? (PM_RADIX_CAP_BYTES - hist_bytes) : 0ULL;
      const size_t max_items = item_budget / (2ULL * sizeof(PmRadixItem));
      if(n <= max_items)
        {
          PmRadixItem *buf0 = (PmRadixItem *) malloc(n * sizeof(PmRadixItem));
          PmRadixItem *buf1 = buf0 ? (PmRadixItem *) malloc(n * sizeof(PmRadixItem)) : NULL;
          if(buf0 && buf1)
            {
              uint64_t max_key = 0;
              int neg_key = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max: max_key) reduction(|: neg_key) num_threads(nblk) if(threaded && nblk > 1)
#endif
              for(size_t k = 0; k < n; k++)
                {
                  const int id = arr[k];
                  const long long gk = (long long) part[id].globalindex;
                  if(gk < 0) {neg_key = 1;}
                  const uint64_t uk = (uint64_t) gk;
                  buf0[k].key = uk;
                  buf0[k].idx = id;
                  if(uk > max_key) {max_key = uk;}
                }

              if(!neg_key)
                {
                  size_t *hist = (size_t *) malloc((size_t) nblk * 256ULL * sizeof(size_t));
                  if(hist)
                    {
                      PmRadixItem *src = buf0, *dst = buf1;
                      for(unsigned shift = 0; shift < 64 && (max_key >> shift) != 0ULL; shift += 8)
                        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nblk) if(threaded && nblk > 1)
#endif
                          for(int blk = 0; blk < nblk; blk++)
                            {
                              size_t *h = hist + (size_t) blk * 256ULL;
                              memset(h, 0, 256ULL * sizeof(size_t));
                              const size_t lo = n * (size_t) blk / (size_t) nblk;
                              const size_t hi = n * (size_t) (blk + 1) / (size_t) nblk;
                              for(size_t k = lo; k < hi; k++)
                                {
                                  h[(src[k].key >> shift) & 0xFFULL]++;
                                }
                            }

                          /* Stable exclusive prefix sum in (bucket, block) order. */
                          size_t running = 0;
                          for(size_t bkt = 0; bkt < 256ULL; bkt++)
                            {
                              for(int blk = 0; blk < nblk; blk++)
                                {
                                  size_t &cell = hist[(size_t) blk * 256ULL + bkt];
                                  const size_t c = cell;
                                  cell = running;
                                  running += c;
                                }
                            }

#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(nblk) if(threaded && nblk > 1)
#endif
                          for(int blk = 0; blk < nblk; blk++)
                            {
                              size_t *h = hist + (size_t) blk * 256ULL;
                              const size_t lo = n * (size_t) blk / (size_t) nblk;
                              const size_t hi = n * (size_t) (blk + 1) / (size_t) nblk;
                              for(size_t k = lo; k < hi; k++)
                                {
                                  const unsigned bkt = (unsigned) ((src[k].key >> shift) & 0xFFULL);
                                  dst[h[bkt]++] = src[k];
                                }
                            }
                          PmRadixItem *sw = src; src = dst; dst = sw;
                        }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nblk) if(threaded && nblk > 1)
#endif
                      for(size_t k = 0; k < n; k++) {arr[k] = src[k].idx;}

                      free(hist);
                      free(buf1);
                      free(buf0);
                      return;
                    }
                }
            }
          free(buf1);
          free(buf0);
        }
    }

  const size_t size = n * s;

  int *tmp = (int *) mymalloc("int *tmp", size);

  int depth = 0;
#ifdef _OPENMP
  if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) n))
    {for(int nt = omp_get_max_threads(); nt > 1; nt >>= 1) {depth++;} depth += 2;}   /* a few more tasks than threads, for balance */
#endif
  if(depth > 0)
    {
#ifdef _OPENMP
#pragma omp parallel
#pragma omp single
#endif
      msort_pmnonperiodic_with_tmp((int *) b, n, tmp, depth);
    }
  else {msort_pmnonperiodic_with_tmp((int *) b, n, tmp, 0);}

  myfree(tmp);
}


#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
/*! Calculates the long-range tidal field using the PM method.  The potential is
 *  Gaussian filtered with Asmth, given in mesh-cell units. We carry out a CIC
 *  charge assignment, and compute the potenial by Fourier transform
 *  methods. The CIC kernel is deconvolved.
 *  Like the forces the derivatives are calculated by finite differences
 *  of the potential on the grid.
 */

int pmtidaltensor_nonperiodic_diff(int grnr)
{
  double fac, to_slab_fac;
  long num_on_grid, num_field_points;
  int *localfield_count, *localfield_first, *localfield_offset, *localfield_recv;
  large_array_offset *localfield_globalindex;
  d_fftw_real *localfield_d_data;
  fftw_real *localfield_data;

#ifdef DM_SCALARFIELD_SCREENING
  int phase;
  double kscreening2;

  kscreening2 = pow(All.BoxSize / All.ScalarScreeningLength / (2 * M_PI), 2);
#endif

  if(ThisTask == 0)
    printf("Starting non-periodic PM-TIDAL calculation (grid=%d , presently allocated=%g MB).\n", grnr,
	   AllocatedBytes / (1024.0 * 1024.0));

  fac = All.G / pow(All.TotalMeshSize[grnr], 4) * pow(All.TotalMeshSize[grnr] / GRID, 3);	/* to get potential */
  fac *= 1 / (2 * All.TotalMeshSize[grnr] / GRID);	/* for finite differencing */

  to_slab_fac = GRID / All.TotalMeshSize[grnr];

  /* first, check whether all particles lie in the allowed region */
  if(pm_nonperiodic_check_bounds(grnr)) {return 1;}

  pm_init_nonperiodic_allocate();

  int reuse_potential = 0;
#ifndef DM_SCALARFIELD_SCREENING
  if(pm_nonperiodic_potential_valid_grnr == grnr)
    {
      reuse_potential = 1;
      pm_nonperiodic_potential_valid_grnr = -1;
    }
#endif

#ifdef DM_SCALARFIELD_SCREENING
  for(phase = 0; phase < 2; phase++)
    {
      const int skip_type0 = (phase == 1) ? 1 : 0;
#else
      const int skip_type0 = 0;
#endif
      pm_nonperiodic_build_and_link_cells(grnr, skip_type0, to_slab_fac,
                                          &num_on_grid, &num_field_points,
                                          &localfield_globalindex, &localfield_d_data,
                                          &localfield_first, &localfield_count,
                                          &localfield_offset, &localfield_recv);
      localfield_data = (fftw_real *) localfield_d_data;

      MPI_Alltoall(localfield_count, 1, MPI_INT, localfield_recv, 1, MPI_INT, MPI_COMM_WORLD);
      struct pm_nonperiodic_p2p_plan p2p_plan;
      pm_nonperiodic_p2p_plan_init(&p2p_plan, localfield_globalindex, localfield_count, localfield_offset, localfield_recv);

      if(reuse_potential)
	{
	  report_memory_usage(&HighMark_pmnonperiodic, "PM_NONPERIODIC");
	}
      else
	{
	  /* now bin the local particle data onto the mesh list */
	  pm_nonperiodic_cic_bin(grnr, to_slab_fac, localfield_d_data, num_field_points, num_on_grid);

	  /* clear local FFT-mesh density field */
	  pm_nonperiodic_zero(d_rhogrid, fftsize);

	  /* exchange data and add contributions to the local mesh-path */
	  pm_nonperiodic_scatter_density(&p2p_plan, d_rhogrid, localfield_d_data,
	                                 localfield_globalindex, localfield_count, localfield_offset, localfield_recv);

	  report_memory_usage(&HighMark_pmnonperiodic, "PM_NONPERIODIC");

	  /* Do the FFT of the density field */
	  fftw_execute(fft_forward_plan);

	  /* multiply with the Fourier transform of the Green's function (kernel) */
	  {
	    const long long kspace_work = (long long) nslab_y * (long long) GRID * (long long) (GRID / 2 + 1);
	    const int kspace_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, kspace_work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(kspace_threaded)
#endif
	    for(long y_i = 0; y_i < (long) nslab_y; y_i++)
	      for(long x_i = 0; x_i < GRID; x_i++)
		{
		  const size_t row_base = (size_t) GRID * (GRID / 2 + 1) * y_i + (size_t) (GRID / 2 + 1) * x_i;
		  for(long z_i = 0; z_i < GRID / 2 + 1; z_i++)
		    {
		      const size_t ip_i = row_base + z_i;
		      double re_i, im_i;
#ifdef DM_SCALARFIELD_SCREENING
		      if(phase == 1)
			{
			  re_i = cmplx_re(fft_of_rhogrid[ip_i]) * cmplx_re(fft_of_kernel_scalarfield[grnr][ip_i]) -
			         cmplx_im(fft_of_rhogrid[ip_i]) * cmplx_im(fft_of_kernel_scalarfield[grnr][ip_i]);
			  im_i = cmplx_re(fft_of_rhogrid[ip_i]) * cmplx_im(fft_of_kernel_scalarfield[grnr][ip_i]) +
			         cmplx_im(fft_of_rhogrid[ip_i]) * cmplx_re(fft_of_kernel_scalarfield[grnr][ip_i]);
			}
		      else
#endif
			{
			  re_i = cmplx_re(fft_of_rhogrid[ip_i]) * cmplx_re(fft_of_kernel[grnr][ip_i]) -
			         cmplx_im(fft_of_rhogrid[ip_i]) * cmplx_im(fft_of_kernel[grnr][ip_i]);
			  im_i = cmplx_re(fft_of_rhogrid[ip_i]) * cmplx_im(fft_of_kernel[grnr][ip_i]) +
			         cmplx_im(fft_of_rhogrid[ip_i]) * cmplx_re(fft_of_kernel[grnr][ip_i]);
			}
		      cmplx_re(fft_of_rhogrid[ip_i]) = re_i;
		      cmplx_im(fft_of_rhogrid[ip_i]) = im_i;
		    }
		}
	  }

	  /* get the potential by inverse FFT */
	  fftw_execute(fft_inverse_plan);
	}

      /* Now rhogrid holds the potential: compute all 6 tidal components via shared OpenMP helper */
      int tidal_phase = 0;
#ifdef DM_SCALARFIELD_SCREENING
      tidal_phase = phase;
#endif
      pm_nonperiodic_eval_tidal_diff_from_potential(grnr, tidal_phase, fac, to_slab_fac, num_on_grid,
                                                    num_field_points, &p2p_plan,
                                                    localfield_globalindex, localfield_count,
                                                    localfield_offset, localfield_recv, localfield_data);

      pm_nonperiodic_p2p_plan_free(&p2p_plan);

      /* free locallist */
      myfree(localfield_recv);
      myfree(localfield_offset);
      myfree(localfield_count);
      myfree(localfield_first);
      myfree(localfield_d_data);
      myfree(localfield_globalindex);
#ifdef DM_SCALARFIELD_SCREENING
    }
#endif

  pm_init_nonperiodic_free();

  if(ThisTask == 0)
    printf(" ..done PM-TIDAL.\n");

  return 0;
}


/*! Calculates the long-range tidal field using the PM method.  The potential is
 *  Gaussian filtered with Asmth, given in mesh-cell units. We carry out a CIC
 *  charge assignment, and compute the potenial by Fourier transform
 *  methods. The CIC kernel is deconvolved.
 *  Note that the k's need a pre-factor of 2 M_PI / All.BoxSize.
 *  The procedure calculates the second derivates of the gravitational potential by "pulling" down k's in fourier space.
 *  Component specifies the entry in the tidal field tensor that should be calculated:
 *  0=xx 1=xy 2=xz 3=yy 4=yz 5=zz
 */
int pmtidaltensor_nonperiodic_fourier(int grnr, int component)
{
  double dx, dy, dz;
  double kx, ky, kz;
  double fac, to_slab_fac;
  double re, im, tidal;
  int i, j, level, sendTask, recvTask;
  long flag, flagsum;
  int x, y, z, ip;
  int xx, yy, zz, pindex;
  int slab_x, slab_y, slab_z;
  int slab_xx, slab_yy, slab_zz;
  int num_on_grid, num_field_points;
  int *localfield_count, *localfield_first, *localfield_offset, *localfield_recv;
  large_array_offset offset, *localfield_globalindex, *import_globalindex;
  d_fftw_real *localfield_d_data, *import_d_data;
  fftw_real *localfield_data, *import_data;
  MPI_Status status;

  PRINT_STATUS("Starting non-periodic PM-Tidaltensor (component=%d) calculation (grid=%d , presently allocated=%g MB).", component, grnr, AllocatedBytes / (1024.0 * 1024.0));
  fac = All.G / pow(All.TotalMeshSize[grnr], 4) * pow(All.TotalMeshSize[grnr] / GRID, 3);	/* to get potential */
  to_slab_fac = GRID / All.TotalMeshSize[grnr];


  /* first, check whether all particles lie in the allowed region */

  for(i = 0, flag = 0; i < NumPart; i++)
    {
#ifdef PM_PLACEHIGHRESREGION
      if(grnr == 0 || (grnr == 1 && pmforce_is_particle_high_res(P[i].Type, P[i].Pos)))
#endif
	{
	  for(j = 0; j < 3; j++)
	    {
	      if(P[i].Pos[j] < All.Xmintot[grnr][j] || P[i].Pos[j] > All.Xmaxtot[grnr][j])
		{
		  if(flag == 0)
		    {
		      printf
			("Particle Id=%llu on task=%d with coordinates (%g|%g|%g) lies outside PM mesh.\nStopping\n",
			 (unsigned long long) P[i].ID, ThisTask, P[i].Pos[0], P[i].Pos[1], P[i].Pos[2]);
		      fflush(stdout);
		    }
		  flag++;
		  break;
		}
	    }
	}
    }

  MPI_Allreduce(&flag, &flagsum, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  if(flagsum > 0)
    {
      if(ThisTask == 0)
	{
	  printf("In total %ld particles were outside allowed range.\n", flagsum);
	  fflush(stdout);
	}
      return 1;			/* error - need to return because particles were outside allowed range */
    }

  if(component < -1 || component > 5) { endrun(68689); return 0; }
  int comp_begin = component, comp_end = component;
  if(component < 0)
    {
      comp_begin = 0;
      comp_end = 5;
    }

  pm_init_nonperiodic_allocate();
  pm_nonperiodic_potential_valid_grnr = -1;

  /* determine the cells each particles accesses, and how many particles lie on the grid patch */
  for(i = 0, num_on_grid = 0; i < NumPart; i++)
    {
      if(P[i].Pos[0] < All.Corner[grnr][0] || P[i].Pos[0] >= All.UpperCorner[grnr][0])
	continue;
      if(P[i].Pos[1] < All.Corner[grnr][1] || P[i].Pos[1] >= All.UpperCorner[grnr][1])
	continue;
      if(P[i].Pos[2] < All.Corner[grnr][2] || P[i].Pos[2] >= All.UpperCorner[grnr][2])
	continue;

      slab_x = (int) (to_slab_fac * (P[i].Pos[0] - All.Corner[grnr][0]));
      slab_y = (int) (to_slab_fac * (P[i].Pos[1] - All.Corner[grnr][1]));
      slab_z = (int) (to_slab_fac * (P[i].Pos[2] - All.Corner[grnr][2]));

      for(xx = 0; xx < 2; xx++)
	for(yy = 0; yy < 2; yy++)
	  for(zz = 0; zz < 2; zz++)
	    {
	      slab_xx = slab_x + xx;
	      slab_yy = slab_y + yy;
	      slab_zz = slab_z + zz;

	      offset = GRID2 * (GRID * slab_xx + slab_yy) + slab_zz;

	      part[num_on_grid].partindex = (i << 3) + (xx << 2) + (yy << 1) + zz;
	      part[num_on_grid].globalindex = offset;
	      part_sortindex[num_on_grid] = num_on_grid;
	      num_on_grid++;
	    }
    }

  /* note: num_on_grid can be up to 8 times larger than the particle number,  
     but num_field_points will generally be much smaller */

  /* bring the part-field into the order of the accessed cells. This allow the removal of duplicates */
  mysort_pmnonperiodic(part_sortindex, num_on_grid, sizeof(int), pm_nonperiodic_compare_sortindex);

  /* determine the number of unique field points */
  num_field_points = pm_nonperiodic_count_field_points(num_on_grid);

  /* allocate the local field */
  localfield_globalindex =
    (large_array_offset *) mymalloc("localfield_globalindex", num_field_points * sizeof(large_array_offset));
  localfield_d_data = (d_fftw_real *) mymalloc("localfield_d_data", num_field_points * sizeof(d_fftw_real));
  localfield_data = (fftw_real *) localfield_d_data;
  localfield_first = (int *) mymalloc("localfield_first", NTask * sizeof(int));
  localfield_count = (int *) mymalloc("localfield_count", NTask * sizeof(int));
  localfield_offset = (int *) mymalloc("localfield_offset", NTask * sizeof(int));
  localfield_recv = (int *) mymalloc("localfield_recv", NTask * sizeof(int));   /* what each rank sends this one */



  /* establish the cross link between the part[] array and the local list of 
     mesh points. Also, count on which CPU how many of the needed field points are stored */
  num_field_points = pm_nonperiodic_link_field_points(num_on_grid, localfield_globalindex, localfield_first, localfield_count);


  for(i = 1, localfield_offset[0] = 0; i < NTask; i++)
    localfield_offset[i] = localfield_offset[i - 1] + localfield_count[i - 1];


  /* now bin the local particle data onto the mesh list */

  for(i = 0; i < num_field_points; i++)
    localfield_d_data[i] = 0;

  for(i = 0; i < num_on_grid; i += 8)
    {
      pindex = (part[i].partindex >> 3);
        if(P[pindex].GravitatingMass()<=0) continue;

      slab_x = (int) (to_slab_fac * (P[pindex].Pos[0] - All.Corner[grnr][0]));
      slab_y = (int) (to_slab_fac * (P[pindex].Pos[1] - All.Corner[grnr][1]));
      slab_z = (int) (to_slab_fac * (P[pindex].Pos[2] - All.Corner[grnr][2]));

      dx = to_slab_fac * (P[pindex].Pos[0] - All.Corner[grnr][0]) - slab_x;
      dy = to_slab_fac * (P[pindex].Pos[1] - All.Corner[grnr][1]) - slab_y;
      dz = to_slab_fac * (P[pindex].Pos[2] - All.Corner[grnr][2]) - slab_z;

      localfield_d_data[part[i + 0].localindex] += P[pindex].GravitatingMass() * (1.0 - dx) * (1.0 - dy) * (1.0 - dz);
      localfield_d_data[part[i + 1].localindex] += P[pindex].GravitatingMass() * (1.0 - dx) * (1.0 - dy) * dz;
      localfield_d_data[part[i + 2].localindex] += P[pindex].GravitatingMass() * (1.0 - dx) * dy * (1.0 - dz);
      localfield_d_data[part[i + 3].localindex] += P[pindex].GravitatingMass() * (1.0 - dx) * dy * dz;
      localfield_d_data[part[i + 4].localindex] += P[pindex].GravitatingMass() * (dx) * (1.0 - dy) * (1.0 - dz);
      localfield_d_data[part[i + 5].localindex] += P[pindex].GravitatingMass() * (dx) * (1.0 - dy) * dz;
      localfield_d_data[part[i + 6].localindex] += P[pindex].GravitatingMass() * (dx) * dy * (1.0 - dz);
      localfield_d_data[part[i + 7].localindex] += P[pindex].GravitatingMass() * (dx) * dy * dz;
    }


  /* clear local FFT-mesh density field */
  for(i = 0; i < fftsize; i++)
    d_rhogrid[i] = 0;

  /* exchange data and add contributions to the local mesh-path */

  MPI_Alltoall(localfield_count, 1, MPI_INT, localfield_recv, 1, MPI_INT, MPI_COMM_WORLD);

  for(level = 0; level < (1 << PTask); level++)	/* note: for level=0, target is the same task */
    {
      sendTask = ThisTask;
      recvTask = ThisTask ^ level;

      if(recvTask < NTask)
	{
	  if(level > 0)
	    {
	      import_d_data =
		(d_fftw_real *) mymalloc("import_d_data",
					 localfield_recv[recvTask] * sizeof(d_fftw_real));
	      import_globalindex =
		(large_array_offset *) mymalloc("import_globalindex",
						localfield_recv[recvTask] * sizeof(large_array_offset));

	      if(localfield_count[recvTask] > 0
		 || localfield_recv[recvTask] > 0)
		{
		  MPI_Sendrecv(localfield_d_data + localfield_offset[recvTask],
			       localfield_count[recvTask] * sizeof(d_fftw_real), MPI_BYTE,
			       recvTask, TAG_NONPERIOD_A,
			       import_d_data,
			       localfield_recv[recvTask] * sizeof(d_fftw_real), MPI_BYTE,
			       recvTask, TAG_NONPERIOD_A, MPI_COMM_WORLD, &status);

		  MPI_Sendrecv(localfield_globalindex + localfield_offset[recvTask],
			       localfield_count[recvTask] * sizeof(large_array_offset),
			       MPI_BYTE, recvTask, TAG_NONPERIOD_B, import_globalindex,
			       localfield_recv[recvTask] * sizeof(large_array_offset),
			       MPI_BYTE, recvTask, TAG_NONPERIOD_B, MPI_COMM_WORLD, &status);
		}
	    }
	  else
	    {
	      import_d_data = localfield_d_data + localfield_offset[ThisTask];
	      import_globalindex = localfield_globalindex + localfield_offset[ThisTask];
	    }

	  for(i = 0; i < localfield_recv[recvTask]; i++)
	    {
	      /* determine offset in local FFT slab */
	      offset =
		import_globalindex[i] - first_slab_of_task[ThisTask] * GRID * ((large_array_offset) GRID2);

	      d_rhogrid[offset] += import_d_data[i];
	    }

	  if(level > 0)
	    {
	      myfree(import_globalindex);
	      myfree(import_d_data);
	    }
	}
    }

  /* Do the FFT of the density field ONCE and preserve spectrum in tidal_workspace across components */
  fftw_execute(fft_forward_plan);
  if(comp_begin < comp_end)
    memcpy(tidal_workspace, fft_of_rhogrid, maxfftsize * sizeof(d_fftw_real));

  for(int cur_comp = comp_begin; cur_comp <= comp_end; cur_comp++)
    {
      if(cur_comp > comp_begin)
	memcpy(fft_of_rhogrid, tidal_workspace, maxfftsize * sizeof(d_fftw_real));

      /* multiply with the Fourier transform of the Green's function (kernel) */

      for(y = 0; y < nslab_y; y++)
	for(x = 0; x < GRID; x++)
	  for(z = 0; z < GRID / 2 + 1; z++)
	    {
	      ip = GRID * (GRID / 2 + 1) * y + (GRID / 2 + 1) * x + z;

	      re =
		cmplx_re(fft_of_rhogrid[ip]) * cmplx_re(fft_of_kernel[grnr][ip]) -
		cmplx_im(fft_of_rhogrid[ip]) * cmplx_im(fft_of_kernel[grnr][ip]);

	      im =
		cmplx_re(fft_of_rhogrid[ip]) * cmplx_im(fft_of_kernel[grnr][ip]) +
		cmplx_im(fft_of_rhogrid[ip]) * cmplx_re(fft_of_kernel[grnr][ip]);

	      cmplx_re(fft_of_rhogrid[ip]) = re;
	      cmplx_im(fft_of_rhogrid[ip]) = im;

	      if(x > PMGRID / 2)
		kx = x - PMGRID;
	      else
		kx = x;
	      if(y > PMGRID / 2)
		ky = y - PMGRID;
	      else
		ky = y;
	      if(z > PMGRID / 2)
		kz = z - PMGRID;
	      else
		kz = z;


	      /* modify greens function to get second derivatives of potential ("pulling" down k's) */
	      if(cur_comp == 0)
		{
		  cmplx_re(fft_of_rhogrid[ip]) *= kx * kx;
		  cmplx_im(fft_of_rhogrid[ip]) *= kx * kx;
		}
	      if(cur_comp == 1)
		{
		  cmplx_re(fft_of_rhogrid[ip]) *= kx * ky;
		  cmplx_im(fft_of_rhogrid[ip]) *= kx * ky;
		}
	      if(cur_comp == 2)
		{
		  cmplx_re(fft_of_rhogrid[ip]) *= kx * kz;
		  cmplx_im(fft_of_rhogrid[ip]) *= kx * kz;
		}
	      if(cur_comp == 3)
		{
		  cmplx_re(fft_of_rhogrid[ip]) *= ky * ky;
		  cmplx_im(fft_of_rhogrid[ip]) *= ky * ky;
		}
	      if(cur_comp == 4)
		{
		  cmplx_re(fft_of_rhogrid[ip]) *= ky * kz;
		  cmplx_im(fft_of_rhogrid[ip]) *= ky * kz;
		}
	      if(cur_comp == 5)
		{
		  cmplx_re(fft_of_rhogrid[ip]) *= kz * kz;
		  cmplx_im(fft_of_rhogrid[ip]) *= kz * kz;
		}

	      /* pre factor = (2*M_PI) / All.BoxSize */
	      /* note: tidal tensor = - d^2 Phi/ dx_i dx_j  -- make sure the sign is correct here -- */
	      cmplx_re(fft_of_rhogrid[ip]) *= (2 * M_PI) * (2 * M_PI) / (All.TotalMeshSize[grnr] * All.TotalMeshSize[grnr]);
	      cmplx_im(fft_of_rhogrid[ip]) *= (2 * M_PI) * (2 * M_PI) / (All.TotalMeshSize[grnr] * All.TotalMeshSize[grnr]);

	    }

      /* get the tidalfield by inverse FFT */
      fftw_execute(fft_inverse_plan);

      /* Now rhogrid holds the tidalfield */

      /* send the tidalfield components to the right processors */

      for(level = 0; level < (1 << PTask); level++)	/* note: for level=0, target is the same task */
	{
	  sendTask = ThisTask;
	  recvTask = ThisTask ^ level;

	  if(recvTask < NTask)
	    {
	      if(level > 0)
		{
		  import_data =
		    (fftw_real *) mymalloc("import_data",
					   localfield_recv[recvTask] * sizeof(fftw_real));
		  import_globalindex =
		    (large_array_offset *) mymalloc("import_globalindex",
						    localfield_recv[recvTask] * sizeof(large_array_offset));

		  if(localfield_count[recvTask] > 0
		     || localfield_recv[recvTask] > 0)
		    {
		      MPI_Sendrecv(localfield_globalindex + localfield_offset[recvTask],
				   localfield_count[recvTask] * sizeof(large_array_offset),
				   MPI_BYTE, recvTask, TAG_NONPERIOD_C, import_globalindex,
				   localfield_recv[recvTask] * sizeof(large_array_offset),
				   MPI_BYTE, recvTask, TAG_NONPERIOD_C, MPI_COMM_WORLD, &status);
		    }
		}
	      else
		{
		  import_data = localfield_data + localfield_offset[ThisTask];
		  import_globalindex = localfield_globalindex + localfield_offset[ThisTask];
		}

	      for(i = 0; i < localfield_recv[recvTask]; i++)
		{
		  /* determine offset in local FFT slab */
		  offset =
		    import_globalindex[i] - first_slab_of_task[ThisTask] * GRID * ((large_array_offset) GRID2);
		  import_data[i] = rhogrid[offset];
		}

	      if(level > 0)
		{
		  MPI_Sendrecv(import_data,
			       localfield_recv[recvTask] * sizeof(fftw_real), MPI_BYTE,
			       recvTask, TAG_NONPERIOD_A,
			       localfield_data + localfield_offset[recvTask],
			       localfield_count[recvTask] * sizeof(fftw_real), MPI_BYTE,
			       recvTask, TAG_NONPERIOD_A, MPI_COMM_WORLD, &status);

		  myfree(import_globalindex);
		  myfree(import_data);
		}
	    }
	}

      /* read out the potential values which all have been assembled in localfield_data */

      for(i = 0, j = 0; i < NumPart; i++)
	{
#ifdef PM_PLACEHIGHRESREGION
	  if(grnr == 1)
	    if(!(pmforce_is_particle_high_res(P[i].Type, P[i].Pos)))
	      continue;
#endif
	  while(j < num_on_grid && (part[j].partindex >> 3) != i)
	    j++;

	  slab_x = (int) (to_slab_fac * (P[i].Pos[0] - All.Corner[grnr][0]));
	  dx = to_slab_fac * (P[i].Pos[0] - All.Corner[grnr][0]) - slab_x;

	  slab_y = (int) (to_slab_fac * (P[i].Pos[1] - All.Corner[grnr][1]));
	  dy = to_slab_fac * (P[i].Pos[1] - All.Corner[grnr][1]) - slab_y;

	  slab_z = (int) (to_slab_fac * (P[i].Pos[2] - All.Corner[grnr][2]));
	  dz = to_slab_fac * (P[i].Pos[2] - All.Corner[grnr][2]) - slab_z;

	  tidal =
	    +localfield_data[part[j + 0].localindex] * (1.0 - dx) * (1.0 - dy) * (1.0 - dz)
	    + localfield_data[part[j + 1].localindex] * (1.0 - dx) * (1.0 - dy) * dz
	    + localfield_data[part[j + 2].localindex] * (1.0 - dx) * dy * (1.0 - dz)
	    + localfield_data[part[j + 3].localindex] * (1.0 - dx) * dy * dz
	    + localfield_data[part[j + 4].localindex] * (dx) * (1.0 - dy) * (1.0 - dz)
	    + localfield_data[part[j + 5].localindex] * (dx) * (1.0 - dy) * dz
	    + localfield_data[part[j + 6].localindex] * (dx) * dy * (1.0 - dz)
	    + localfield_data[part[j + 7].localindex] * (dx) * dy * dz;

	  tidal *= fac;
	  if(cur_comp == 0)
	    {
	      P[i].tidal_tensorpsPM[0][0] += tidal;
	    }
	  if(cur_comp == 1)
	    {
	      P[i].tidal_tensorpsPM[0][1] += tidal;
	    }
	  if(cur_comp == 2)
	    {
	      P[i].tidal_tensorpsPM[0][2] += tidal;
	    }
	  if(cur_comp == 3)
	    {
	      P[i].tidal_tensorpsPM[1][1] += tidal;
	    }
	  if(cur_comp == 4)
	    {
	      P[i].tidal_tensorpsPM[1][2] += tidal;
	    }
	  if(cur_comp == 5)
	    {
	      P[i].tidal_tensorpsPM[2][2] += tidal;
	    }

	}
    }

  /* free locallist */
  myfree(localfield_recv);
  myfree(localfield_offset);
  myfree(localfield_count);
  myfree(localfield_first);
  myfree(localfield_d_data);
  myfree(localfield_globalindex);

  pm_init_nonperiodic_free();
  PRINT_STATUS(" ..done PM-Tidaltensor (component=%d)", component);
    return 0;
}

#endif /*COMPUTE_TIDAL_TENSOR_IN_GRAVTREE*/
#endif
#endif
