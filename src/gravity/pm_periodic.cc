#include <mpi.h>
#include <memory>
#include <vector>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>


/*! \file pm_periodic.c
 *  \brief routines for periodic PM-force computation
 */
/*!
 * This file was originally part of the GADGET3 code developed by
 * Volker Springel. The code has been modified
 * significantly by Phil Hopkins (phopkins@caltech.edu) for GIZMO, and rewritten for new libraries.
 * Mike Grudic has also made major revisions to code the Hermitian calculations and binary timestepping.
 */

#include "../declarations/allvars.h"
#include "../core/proto.h"

#ifdef PMGRID
#ifdef BOX_PERIODIC

#include "myfftw3.h"

#define  PMGRID2 (2*(PMGRID/2 + 1))

#if (PMGRID > 1024)
typedef long long large_array_offset;
#else
typedef unsigned int large_array_offset;
#endif

#define d_fftw_real fftw_real

static fftw_plan fft_forward_plan, fft_inverse_plan;
static int slab_to_task[PMGRID];
static ptrdiff_t *slabs_per_task;
static ptrdiff_t *first_slab_of_task;
static ptrdiff_t slabstart_x, nslab_x, slabstart_y, nslab_y; 
static ptrdiff_t fftsize, maxfftsize;
static MPI_Datatype MPI_TYPE_PTRDIFF; 
static fftw_real *rhogrid, *forcegrid, *workspace;
static d_fftw_real *d_rhogrid, *d_forcegrid, *d_workspace;
static fftw_complex *fft_of_rhogrid;
static MyFloat to_slab_fac;
void pm_periodic_transposeA(fftw_real * field, fftw_real * scratch);
void pm_periodic_transposeB(fftw_real * field, fftw_real * scratch);
int pm_periodic_compare_sortindex(const void *a, const void *b);

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
static fftw_real *tidal_workspace;
static fftw_real *d_tidal_workspace;
#endif

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
void pm_periodic_transposeAz(fftw_real * field, fftw_real * scratch);
void pm_periodic_transposeBz(fftw_real * field, fftw_real * scratch);
#endif

static struct part_slab_data
{
  large_array_offset globalindex;
  int partindex;
  int localindex;
} *part;

static int *part_sortindex;

/*! The cell list when every local particle is on the grid: entries 8i..8i+7 are particle i's eight CIC cells, in the order
 *  (xx,yy,zz) the per-particle loops have always used, so the list is identical to the serial build. Each particle writes only
 *  its own eight entries, so the build runs on all threads when there are enough particles. Returns the list length. */
static int pm_periodic_build_cell_list_all(void)
{
  const int threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) NumPart);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(int i = 0; i < NumPart; i++)
    {
      MyDouble pp[3];
      for(int k = 0; k < 3; k++) {pp[k] = P[i].Pos[k]; pp[k] = WRAP_POSITION_UNIFORM_BOX(pp[k]);}   /* box-wrapped, as in the loops */
      int slab_x = (int) (to_slab_fac * pp[0]), slab_y = (int) (to_slab_fac * pp[1]), slab_z = (int) (to_slab_fac * pp[2]);
      if(slab_x >= PMGRID) slab_x -= PMGRID;
      if(slab_y >= PMGRID) slab_y -= PMGRID;
      if(slab_z >= PMGRID) slab_z -= PMGRID;
      for(int xx = 0; xx < 2; xx++)
        for(int yy = 0; yy < 2; yy++)
          for(int zz = 0; zz < 2; zz++)
            {
              int slab_xx = slab_x + xx, slab_yy = slab_y + yy, slab_zz = slab_z + zz;
              if(slab_xx >= PMGRID) slab_xx -= PMGRID;
              if(slab_yy >= PMGRID) slab_yy -= PMGRID;
              if(slab_zz >= PMGRID) slab_zz -= PMGRID;
              const int n = 8 * i + (xx << 2) + (yy << 1) + zz;
              part[n].partindex = (i << 3) + (xx << 2) + (yy << 1) + zz;
              part[n].globalindex = ((large_array_offset) PMGRID2) * (PMGRID * slab_xx + slab_yy) + slab_zz;
              part_sortindex[n] = n;
            }
    }
  return 8 * NumPart;
}

/*! The unique mesh cells of the sorted cell list. part_sortindex orders the num_on_grid entries by cell; a new field point
 *  starts at every entry whose cell differs from the previous one. */
static inline int pm_periodic_new_cell(int i)
{
  return (i == 0) || (part[part_sortindex[i]].globalindex != part[part_sortindex[i - 1]].globalindex);
}
/*! How many field points (unique cells) the sorted cell list holds. */
static int pm_periodic_count_field_points(int num_on_grid)
{
  const int threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) num_on_grid / 8);
  long long n = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:n) if(threaded)
#endif
  for(int i = 0; i < num_on_grid; i++) {n += pm_periodic_new_cell(i);}
  return (int) n;
}
/*! Link every cell-list entry to its field point (part[].localindex = the field point's index in cell order), record each
 *  field point's cell, and count the field points on each rank's slabs (localfield_count) with each rank's first one
 *  (localfield_first, set only where the count is nonzero). Returns the number of field points. The same result as one
 *  serial scan: the index of entry i is the number of new cells in (0, i], a prefix sum over contiguous thread blocks;
 *  field points are in cell order and slabs belong to ranks in order, so each rank's field points are one run. */
static int pm_periodic_link_field_points(int num_on_grid, large_array_offset *localfield_globalindex,
                                         int *localfield_first, int *localfield_count)
{
  for(int t = 0; t < NTask; t++) {localfield_first[t] = 0; localfield_count[t] = 0;}
  if(num_on_grid <= 0) {return 0;}
  const int threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) num_on_grid / 8);
  int nthreads = 1;
#ifdef _OPENMP
  if(threaded) {nthreads = omp_get_max_threads();}
#endif
  std::vector<long long> block_new(nthreads + 1, 0);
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
    for(long long i = lo; i < hi; i++) {if(i > 0 && pm_periodic_new_cell((int) i)) {c++;}}
    block_new[tid + 1] = c;
#ifdef _OPENMP
#pragma omp barrier
#pragma omp single
#endif
    {for(int b = 1; b <= nt; b++) {block_new[b] += block_new[b - 1];} nthreads_used = nt;}
    long long k = block_new[tid];   /* new cells in (0, lo) */
    for(long long i = lo; i < hi; i++)
      {
        const int is_new = pm_periodic_new_cell((int) i);
        if(i > 0 && is_new) {k++;}
        part[part_sortindex[i]].localindex = (int) k;
        if(is_new) {localfield_globalindex[k] = part[part_sortindex[i]].globalindex;}
      }
  }
  const int num_field_points = (int) block_new[nthreads_used] + 1;
  for(int f = 0; f < num_field_points; f++)
    {
      const int task = slab_to_task[localfield_globalindex[f] / (PMGRID * PMGRID2)];
      if(localfield_count[task] == 0) {localfield_first[task] = f;}
      localfield_count[task]++;
    }
  return num_field_points;
}

/*! CIC mass assignment of every local particle onto its cell-list cells (every particle on the grid: entries 8i..8i+7), into
 *  `field`, which is zeroed first. Each term is the serial code's expression, in the same particle order on one thread. On all
 *  threads the per-cell sums are atomic adds, so a cell shared by several particles sums its terms in the order the threads reach
 *  it: the same terms, rounded in a different order. */
static void pm_periodic_cic_bin_all(d_fftw_real *field, int num_field_points)
{
  const int threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) NumPart);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(int k = 0; k < num_field_points; k++) {field[k] = 0;}
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(int i = 0; i < NumPart; i++)
    {
      if(P[i].GravitatingMass() <= 0) {continue;}
      MyDouble pp[3];
      for(int k = 0; k < 3; k++) {pp[k] = P[i].Pos[k]; pp[k] = WRAP_POSITION_UNIFORM_BOX(pp[k]);}
      int slab_x = (int) (to_slab_fac * pp[0]), slab_y = (int) (to_slab_fac * pp[1]), slab_z = (int) (to_slab_fac * pp[2]);
      if(slab_x >= PMGRID) slab_x -= PMGRID;   /* as the serial assignment: a wrapped position that rounds onto the far edge */
      if(slab_y >= PMGRID) slab_y -= PMGRID;
      if(slab_z >= PMGRID) slab_z -= PMGRID;
      const double dx = to_slab_fac * pp[0] - slab_x, dy = to_slab_fac * pp[1] - slab_y, dz = to_slab_fac * pp[2] - slab_z;
      const double term[8] = {P[i].GravitatingMass() * (1.0 - dx) * (1.0 - dy) * (1.0 - dz), P[i].GravitatingMass() * (1.0 - dx) * (1.0 - dy) * dz,
                              P[i].GravitatingMass() * (1.0 - dx) * dy * (1.0 - dz),         P[i].GravitatingMass() * (1.0 - dx) * dy * dz,
                              P[i].GravitatingMass() * (dx) * (1.0 - dy) * (1.0 - dz),       P[i].GravitatingMass() * (dx) * (1.0 - dy) * dz,
                              P[i].GravitatingMass() * (dx) * dy * (1.0 - dz),               P[i].GravitatingMass() * (dx) * dy * dz};
      const int j = 8 * i;
      if(threaded)
        {
          for(int c = 0; c < 8; c++)
            {
#ifdef _OPENMP
#pragma omp atomic
#endif
              field[part[j + c].localindex] += term[c];
            }
        }
      else {for(int c = 0; c < 8; c++) {field[part[j + c].localindex] += term[c];}}
    }
}

/*! Zero n elements of a mesh array, on all threads when it is large. */
static void pm_periodic_zero(d_fftw_real *a, ptrdiff_t n)
{
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(ptrdiff_t k = 0; k < n; k++) {a[k] = 0;}
}

/*! Add one received list of field values into the local slab grid. The entries of one list are distinct mesh cells, so
 *  the adds are independent and the result is exactly the serial one, on any number of threads. */
static void pm_periodic_scatter_into_slab(d_fftw_real *grid, const d_fftw_real *data, const large_array_offset *globalindex, int n)
{
  const large_array_offset base = first_slab_of_task[ThisTask] * PMGRID * ((large_array_offset) PMGRID2);
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(int k = 0; k < n; k++) {grid[globalindex[k] - base] += data[k];}
}

/*! CIC interpolation of a mesh field (assembled per cell-list entry in `field`) back to particle i, whose eight cells are
 *  cell-list entries 8i..8i+7 (every particle on the grid); the same sum, in the same order, as the per-particle readout loops. */
static double pm_periodic_cic_readout(int i, const fftw_real *field)
{
  MyDouble pp[3];
  for(int k = 0; k < 3; k++) {pp[k] = P[i].Pos[k]; pp[k] = WRAP_POSITION_UNIFORM_BOX(pp[k]);}
  const int slab_x = (int) (to_slab_fac * pp[0]), slab_y = (int) (to_slab_fac * pp[1]), slab_z = (int) (to_slab_fac * pp[2]);
  const double dx = to_slab_fac * pp[0] - slab_x, dy = to_slab_fac * pp[1] - slab_y, dz = to_slab_fac * pp[2] - slab_z;
  const int j = 8 * i;
  return +field[part[j + 0].localindex] * (1.0 - dx) * (1.0 - dy) * (1.0 - dz)
         + field[part[j + 1].localindex] * (1.0 - dx) * (1.0 - dy) * dz
         + field[part[j + 2].localindex] * (1.0 - dx) * dy * (1.0 - dz)
         + field[part[j + 3].localindex] * (1.0 - dx) * dy * dz
         + field[part[j + 4].localindex] * (dx) * (1.0 - dy) * (1.0 - dz)
         + field[part[j + 5].localindex] * (dx) * (1.0 - dy) * dz
         + field[part[j + 6].localindex] * (dx) * dy * (1.0 - dz)
         + field[part[j + 7].localindex] * (dx) * dy * dz;
}


/*! Precompute 1D CIC deconvolution (1 / sinc^4) and 1D Gaussian exp(-k^2 * asmth2) tables
 *  for periodic PM Green's-function multiplication. Eliminates inner-loop exp()/sin() calls. */
static void pm_periodic_build_1d_greens(double asmth2, double *fx4_tab, double *expx_tab,
                                        double *fz4_tab, double *expz_tab)
{
  for(int x = 0; x < PMGRID; x++)
    {
      const double kx = (x > PMGRID / 2) ? (double) (x - PMGRID) : (double) x;
      double fx = 1.0;
      if(kx != 0.0)
        {
          const double arg = (M_PI * kx) / PMGRID;
          fx = sin(arg) / arg;
        }
      const double inv_fx = 1.0 / fx;
      const double inv_fx2 = inv_fx * inv_fx;
      fx4_tab[x] = inv_fx2 * inv_fx2;
      expx_tab[x] = exp(-kx * kx * asmth2);
    }
  for(int z = 0; z < PMGRID / 2 + 1; z++)
    {
      const double kz = (double) z;
      double fz = 1.0;
      if(kz != 0.0)
        {
          const double arg = (M_PI * kz) / PMGRID;
          fz = sin(arg) / arg;
        }
      const double inv_fz = 1.0 / fz;
      const double inv_fz2 = inv_fz * inv_fz;
      fz4_tab[z] = inv_fz2 * inv_fz2;
      expz_tab[z] = exp(-kz * kz * asmth2);
    }
}

/*! Copy n mesh elements between slab arrays on all threads when large. */
static void pm_periodic_copy_grid(fftw_real *dst, const fftw_real *src, ptrdiff_t n)
{
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(ptrdiff_t k = 0; k < n; k++) {dst[k] = src[k];}
}

/*! Gather one peer's requested mesh cells from the local slab grid into `dst`. */
static void pm_periodic_gather_from_slab(fftw_real *dst, const fftw_real *grid,
                                         const large_array_offset *globalindex, int n)
{
  const large_array_offset base = first_slab_of_task[ThisTask] * PMGRID * ((large_array_offset) PMGRID2);
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, (long long) n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threaded)
#endif
  for(int k = 0; k < n; k++) {dst[k] = grid[globalindex[k] - base];}
}

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
/*! Evaluate Fourier tidal tensor components [comp_begin..comp_end] from a pre-filtered
 *  k-space potential spectrum `smth_spec` (which already holds smth * FFT(rho)), reusing
 *  the active cell list and localfield exchange metadata. */
static void pm_periodic_eval_tidal_from_smth_spectrum(int comp_begin, int comp_end,
                                                      const fftw_complex *smth_spec,
                                                      double fac_tidal,
                                                      large_array_offset *localfield_globalindex,
                                                      int *localfield_count,
                                                      int *localfield_offset,
                                                      int *localfield_recv,
                                                      fftw_real *localfield_data,
                                                      const GpuPmMesh *gpu_mesh = NULL)
{
  MPI_Status status;
  const double kprefac = (2.0 * M_PI) * (2.0 * M_PI) / (All.BoxSize * All.BoxSize);
  const long long slab_pts = (long long) nslab_y * (long long) PMGRID * (long long) (PMGRID / 2 + 1);
  const int kspace_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, slab_pts);
  const int tidal_threaded = gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) NumPart);

  for(int cur_comp = comp_begin; cur_comp <= comp_end; cur_comp++)
    {
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(kspace_threaded)
#endif
      for(int y = (int) slabstart_y; y < (int) (slabstart_y + nslab_y); y++)
        for(int x = 0; x < PMGRID; x++)
          {
            const double kx = (x > PMGRID / 2) ? (double) (x - PMGRID) : (double) x;
            const double ky = (y > PMGRID / 2) ? (double) (y - PMGRID) : (double) y;
            const long long row_base = (long long) PMGRID * (PMGRID / 2 + 1) * (y - slabstart_y)
                                     + (long long) (PMGRID / 2 + 1) * x;
            for(int z = 0; z < PMGRID / 2 + 1; z++)
              {
                const double kz = (double) z;
                double kk = 0.0;
                switch(cur_comp)
                  {
                  case 0: kk = kx * kx; break;
                  case 1: kk = kx * ky; break;
                  case 2: kk = kx * kz; break;
                  case 3: kk = ky * ky; break;
                  case 4: kk = ky * kz; break;
                  case 5: kk = kz * kz; break;
                  default: kk = 0.0; break;
                  }
                const double scale = kprefac * kk;
                const long long ip = row_base + z;
                cmplx_re(fft_of_rhogrid[ip]) = cmplx_re(smth_spec[ip]) * scale;
                cmplx_im(fft_of_rhogrid[ip]) = cmplx_im(smth_spec[ip]) * scale;
              }
          }

      if(slabstart_y == 0)
        cmplx_re(fft_of_rhogrid[0]) = cmplx_im(fft_of_rhogrid[0]) = 0.0;

      /* Do the inverse FFT to get the tidal tensor component */
      fftw_execute(fft_inverse_plan);

      /* send the tidal tensor component to the right processors */
      for(int level = 0; level < (1 << PTask); level++)
        {
          int recvTask = ThisTask ^ level;
          if(recvTask < NTask)
            {
              fftw_real *import_data;
              large_array_offset *import_globalindex;
              if(level > 0)
                {
                  import_data = (fftw_real *) mymalloc("import_data", localfield_recv[recvTask] * sizeof(fftw_real));
                  import_globalindex = (large_array_offset *) mymalloc("import_globalindex",
                                       localfield_recv[recvTask] * sizeof(large_array_offset));
                  if(localfield_count[recvTask] > 0 || localfield_recv[recvTask] > 0)
                    {
                      MPI_Sendrecv(localfield_globalindex + localfield_offset[recvTask],
                                   localfield_count[recvTask] * sizeof(large_array_offset),
                                   MPI_BYTE, recvTask, TAG_PERIODIC_C, import_globalindex,
                                   localfield_recv[recvTask] * sizeof(large_array_offset),
                                   MPI_BYTE, recvTask, TAG_PERIODIC_C, MPI_COMM_WORLD, &status);
                    }
                }
              else
                {
                  import_data = localfield_data + localfield_offset[ThisTask];
                  import_globalindex = localfield_globalindex + localfield_offset[ThisTask];
                }

              pm_periodic_gather_from_slab(import_data, rhogrid, import_globalindex, localfield_recv[recvTask]);

              if(level > 0)
                {
                  MPI_Sendrecv(import_data,
                               localfield_recv[recvTask] * sizeof(fftw_real), MPI_BYTE,
                               recvTask, TAG_PERIODIC_A,
                               localfield_data + localfield_offset[recvTask],
                               localfield_count[recvTask] * sizeof(fftw_real), MPI_BYTE,
                               recvTask, TAG_PERIODIC_A, MPI_COMM_WORLD, &status);
                  myfree(import_globalindex);
                  myfree(import_data);
                }
            }
        }

      if(gpu_mesh)
        {
          gpu_pm_mesh_readout(gpu_mesh, localfield_data, 1, 3 + cur_comp, fac_tidal);
          continue;
        }
      /* particle i's eight cells are entries 8i..8i+7 (cell list above), so every particle reads out independently */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(tidal_threaded)
#endif
      for(int i = 0; i < NumPart; i++)
        {
          const double tidal = fac_tidal * pm_periodic_cic_readout(i, localfield_data);
          switch(cur_comp)
            {
            case 0: P[i].tidal_tensorpsPM[0][0] += tidal; break;
            case 1: P[i].tidal_tensorpsPM[0][1] += tidal; break;
            case 2: P[i].tidal_tensorpsPM[0][2] += tidal; break;
            case 3: P[i].tidal_tensorpsPM[1][1] += tidal; break;
            case 4: P[i].tidal_tensorpsPM[1][2] += tidal; break;
            case 5: P[i].tidal_tensorpsPM[2][2] += tidal; break;
            default: break;
            }
        }
    }
}
#endif /* COMPUTE_TIDAL_TENSOR_IN_GRAVTREE */

/*! Memory this module will want from the arena, worked out before the arena exists so that it can
 *  be sized to hold it. The real allocations are still checked when they happen, against the true
 *  grid size the FFT library reports; this is only an estimate made early, and errs high.
 *
 *  Reported in two parts, because they behave differently. What pm_init_periodic() takes is held
 *  for the rest of the run -- pm_init_periodic_free() releases the force grid and the per-particle
 *  scratch but not the density grid or the slab tables -- so it is occupied during every other
 *  phase too. What a single force takes is released again at the end of that force.
 */
void pm_periodic_estimated_arena_bytes(long long npart_per_rank, size_t *held_always, size_t *held_per_force)
{
  long long slabs = ((long long) PMGRID + (long long) NTask - 1) / (long long) NTask;
  if(slabs < 1) {slabs = 1;}
  long long gridcells = slabs * (long long) PMGRID * 2 * ((long long) PMGRID / 2 + 1);
  size_t grid_bytes = (size_t) gridcells * sizeof(d_fftw_real);

  if(npart_per_rank < 0) {npart_per_rank = 0;}

  /* rhogrid, plus the two small per-rank slab tables */
  *held_always = grid_bytes + (size_t) NTask * 2 * sizeof(ptrdiff_t);

  /* forcegrid, the per-particle scratch, and the rank-pair exchange tables. The last is small
     until the rank count is large, where it grows as its square and eventually dominates. */
  *held_per_force = grid_bytes
                  + (size_t) (8 * npart_per_rank) * (sizeof(struct part_slab_data) + sizeof(int))
                  /* the mesh points those particles touch: at most eight per particle, before
                     duplicates between neighbours are removed, which is the bound rather than
                     the usual count */
                  + (size_t) (8 * npart_per_rank) * (sizeof(large_array_offset) + sizeof(d_fftw_real))
                  + (size_t) NTask * (size_t) NTask * sizeof(int)
                  + (size_t) NTask * sizeof(int);
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  *held_per_force += grid_bytes;   /* tidal_workspace */
#endif
}


/*! This routines generates the FFTW-plans to carry out the parallel FFTs
 *  later on. Some auxiliary variables are also initialized.
 */
void pm_init_periodic(void)
{
  int i, slab_to_task_local[PMGRID];
  double bytes_tot; bytes_tot = 0; size_t bytes;
    
  All.Asmth[0] = PM_ASMTH * All.BoxSize / PMGRID; /* note that these routines REQUIRE a uniform (BOX_LONG_X=BOX_LONG_Y=BOX_LONG_Z=1) box, so we can just use 'BoxSize' */
  All.Rcut[0] = PM_RCUT * All.Asmth[0];

  /* define MPI_TYPE_PTRDIFF */
  if (sizeof(ptrdiff_t) == sizeof(long long)) {
    MPI_TYPE_PTRDIFF = MPI_LONG_LONG; 
  } else if (sizeof(ptrdiff_t) == sizeof(long)) {
    MPI_TYPE_PTRDIFF = MPI_LONG; 
  } else if (sizeof(ptrdiff_t) == sizeof(int)) {
    MPI_TYPE_PTRDIFF = MPI_INT; 
  }

  /* get local data size and allocate */
  fftsize = fftw_mpi_local_size_3d_transposed(PMGRID, PMGRID, PMGRID2, MPI_COMM_WORLD,
	  &nslab_x, &slabstart_x, &nslab_y, &slabstart_y); 

  for(i = 0; i < PMGRID; i++)
    slab_to_task_local[i] = 0;

  for(i = 0; i < nslab_x; i++)
    slab_to_task_local[slabstart_x + i] = ThisTask;

  MPI_Allreduce(slab_to_task_local, slab_to_task, PMGRID, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

  slabs_per_task = (ptrdiff_t *) mymalloc("slabs_per_task", NTask * sizeof(ptrdiff_t));
  MPI_Allgather(&nslab_x, 1, MPI_TYPE_PTRDIFF, slabs_per_task, 1, MPI_TYPE_PTRDIFF, MPI_COMM_WORLD);

  first_slab_of_task = (ptrdiff_t *) mymalloc("first_slab_of_task", NTask * sizeof(ptrdiff_t));
  MPI_Allgather(&slabstart_x, 1, MPI_TYPE_PTRDIFF, first_slab_of_task, 1, MPI_TYPE_PTRDIFF, MPI_COMM_WORLD);

  to_slab_fac = PMGRID / All.BoxSize;

  MPI_Allreduce(&fftsize, &maxfftsize, 1, MPI_TYPE_PTRDIFF, MPI_MAX, MPI_COMM_WORLD);

  /* Caller-side collective OOM preflight (graceful, no MPI_Abort). pm_init_periodic is
   * all-rank symmetric (maxfftsize is the Allreduce(MAX) above, identical on every rank),
   * so check the arena fits on EVERY rank before the mymalloc + FFT-plan deref. On failure,
   * request a soft controlled-stop and drain immediately at this all-rank PM-setup boundary. */
  bytes = maxfftsize * sizeof(d_fftw_real);
  if(!gizmo_alloc_fits_all_ranks(gizmo_mymalloc_rounded_size(bytes), 1))
    {
      char pm_oom[512];
      snprintf(pm_oom, sizeof(pm_oom),
               "pm_init_periodic: FFT-rhogrid arena preflight failed (OOM): rhogrid=%g MB (rounded=%g MB), blocks=1",
               bytes / (1024.0 * 1024.0), (double) gizmo_mymalloc_rounded_size(bytes) / (1024.0 * 1024.0));
      gizmo_request_controlled_stop(90000001, pm_oom, __FILE__, __LINE__, __FUNCTION__);
      gizmo_exit_bad_stop_if_requested("pm_init_periodic:rhogrid");
      return;
    }
  rhogrid = (fftw_real *) mymalloc("rhogrid", bytes);
  bytes_tot += bytes;


  if(ThisTask == 0)
    printf("Allocated %g MByte for rhogrid.\n", bytes_tot / (1024.0 * 1024.0));

  fft_of_rhogrid = (fftw_complex *) rhogrid;

  fft_forward_plan = fftw_mpi_plan_dft_r2c_3d(PMGRID, PMGRID, PMGRID, rhogrid, fft_of_rhogrid, 
	  MPI_COMM_WORLD, FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT); 

  fft_inverse_plan = fftw_mpi_plan_dft_c2r_3d(PMGRID, PMGRID, PMGRID, fft_of_rhogrid, rhogrid, 
	  MPI_COMM_WORLD, FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_IN);
}


/*! This function allocates the memory neeed to compute the long-range PM
 *  force. Three fields are used, one to hold the density (and its FFT, and
 *  then the real-space potential), one to hold the force field obtained by
 *  finite differencing, and finally a workspace field, which is used both as
 *  workspace for the parallel FFT, and as buffer for the communication
 *  algorithm used in the force computation.
 */
static void pm_init_periodic_allocate_impl(bool particle_list)
{
  double bytes_tot = 0;
  size_t bytes;

  /* Caller-side collective OOM preflight (graceful, no MPI_Abort). pm_init_periodic_allocate
   * is all-rank symmetric (called from the inherently-collective pmforce_periodic FFT path),
   * so check that the whole per-force PM arena fits the FreeBytes + block table on EVERY rank
   * before any mymalloc. On failure, request a soft controlled-stop and drain immediately at
   * this all-rank PM-setup boundary. ONE preflight subsumes the former per-site holds
   * 90000002 (forcegrid), 90000003 (part), 90000004 (part_sortindex), 90000005 (tidal_workspace)
   * -- avoids 4 extra collectives in the PM path; can be split later under code-uniquification. */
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
                 "pm_init_periodic_allocate: PM per-force arena preflight failed (OOM; subsumes 90000002-05): "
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
        gizmo_request_controlled_stop(90000002, pm_oom, __FILE__, __LINE__, __FUNCTION__);
        gizmo_exit_bad_stop_if_requested("pm_init_periodic_allocate");
        return;
      }
  }

  /* allocate the memory to hold the FFT fields */
  forcegrid = (fftw_real *) mymalloc("forcegrid", bytes = maxfftsize * sizeof(d_fftw_real));
  bytes_tot += bytes;

  part = NULL;
  part_sortindex = NULL;
  if(particle_list)
    {
      part = (struct part_slab_data *) mymalloc("part", bytes = 8 * NumPart * sizeof(struct part_slab_data));
      bytes_tot += bytes;

      part_sortindex = (int *) mymalloc("part_sortindex", bytes = 8 * NumPart * sizeof(int));
      bytes_tot += bytes;
    }

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  tidal_workspace = (fftw_real *) mymalloc("tidal_workspace", bytes = maxfftsize * sizeof(d_fftw_real));
#endif
  bytes_tot += bytes;


  if(ThisTask == 0)
    printf(" ..using %g MByte for periodic FFT computation. (presently allocated=%g MB)\n",
	   bytes_tot / (1024.0 * 1024.0), AllocatedBytes / (1024.0 * 1024.0));

  workspace = forcegrid;

  d_rhogrid = (d_fftw_real *) rhogrid;
  d_forcegrid = (d_fftw_real *) forcegrid;
  d_workspace = (d_fftw_real *) workspace;
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  d_tidal_workspace = (d_fftw_real *) tidal_workspace;
#endif
}


void pm_init_periodic_allocate(void) {pm_init_periodic_allocate_impl(true);}


/*! This routine frees the space allocated for the parallel FFT algorithm.
 */
void pm_init_periodic_free(void)
{
  /* allocate the memory to hold the FFT fields */
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
  myfree(tidal_workspace);
#endif
  if(part_sortindex) {myfree(part_sortindex);}
  if(part) {myfree(part);}
  myfree(forcegrid);
}

#ifdef ALT_QSORT
#define KEY_TYPE int
#define KEY_BASE_TYPE large_array_offset
#define KEY_GETVAL(pk) (part[*(pk)].globalindex)
#define KEY_COPY(pk1,pk2)       \
{                               \
  *(pk2) = *(pk1);      \
}
#define QSORT qsort_pm_periodic
#include "../system/myqsort.h"
#endif

/*! Calculates the long-range periodic force given the particle positions
 *  using the PM method.  The force is Gaussian filtered with Asmth, given in
 *  mesh-cell units. We carry out a CIC charge assignment, and compute the
 *  potenial by Fourier transform methods. The potential is finite differenced
 *  using a 4-point finite differencing formula, and the forces are
 *  interpolated tri-linearly to the particle positions. The CIC kernel is
 *  deconvolved. Note that the particle distribution is not in the slab
 *  decomposition that is used for the FFT. Instead, overlapping patches
 *  between local domains and FFT slabs are communicated as needed.
 *
 *  For mode=0, normal force calculation, mode=1, only PS calculation.
 */
static void pmforce_periodic_impl(int mode, int *typelist, int with_tidal)
{
  double dx, dy, dz;
  double asmth2, fac, acc_dim;
  int i, j, level, sendTask, recvTask;
  int x, y, z, yl, zl, yr, zr, yll, zll, yrr, zrr, dim;
  int slab_x, slab_y, slab_z;
  int slab_xx, slab_yy, slab_zz;
  int num_on_grid, num_field_points, pindex, xx, yy, zz;
  MPI_Status status;
  int *localfield_count, *localfield_first, *localfield_offset, *localfield_recv;
  MyDouble pp[3], *pos;
  large_array_offset offset, *localfield_globalindex, *import_globalindex;
  d_fftw_real *localfield_d_data, *import_d_data;
  fftw_real *localfield_data, *import_data;
#if !defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE) || defined(DM_SCALARFIELD_SCREENING)
  (void)with_tidal;
#endif

#ifdef DM_SCALARFIELD_SCREENING
  int phase;
  double kscreening2;

  kscreening2 = pow(All.BoxSize / All.ScalarScreeningLength / (2 * M_PI), 2);
#endif
 
  PRINT_STATUS("Starting periodic PM calculation.  (presently allocated=%g MB)", AllocatedBytes / (1024.0 * 1024.0));
  asmth2 = (2 * M_PI) * All.Asmth[0] / All.BoxSize;
  asmth2 *= asmth2;

  const double fac_pot = All.G / (M_PI * All.BoxSize);	/* to get potential */
  fac = fac_pot * (1 / (2 * All.BoxSize / PMGRID));	/* for finite differencing */

  std::unique_ptr<GpuPmMesh, decltype(&gpu_pm_mesh_release)> gpu_mesh(NULL, gpu_pm_mesh_release);
#ifndef DM_SCALARFIELD_SCREENING
  if(mode == 0) {gpu_mesh.reset(gpu_pm_mesh_prepare(PMGRID, -1, to_slab_fac, 1));}
#endif
  pm_init_periodic_allocate_impl(!gpu_mesh);

#ifdef DM_SCALARFIELD_SCREENING
  for(phase = 0; phase < 2; phase++)
    {
#endif

      /* determine the cells each particles accesses */
      /* the force pass puts every particle on the grid, so its cell list builds on all threads (identical list) */
#ifndef DM_SCALARFIELD_SCREENING
      if(gpu_mesh) {num_on_grid = 0;}
      else if(mode == 0) {num_on_grid = pm_periodic_build_cell_list_all();} else
#endif
      {
      for(i = 0, num_on_grid = 0; i < NumPart; i++)
	{
	  if(mode)
	    {
	      /* only power spectrum calculation */
	      if(typelist[P[i].Type] == 0)
		continue;
	    }

#ifdef DM_SCALARFIELD_SCREENING
	  if(phase == 1)
	    if(P[i].Type == 0)	/* don't bin baryonic mass in this phase */
	      continue;
#endif

        /* possible bugfix: Y.Feng:  (was if(mode)) */
	  if(mode > -1)
	    {
	      /* make sure that particles are properly box-wrapped */
	      for(j = 0; j < 3; j++)
		{
		  pp[j] = P[i].Pos[j]; 
		  pp[j] = WRAP_POSITION_UNIFORM_BOX(pp[j]);
		}
	      pos = pp;
	    }
	  else
	    pos = P[i].Pos.data_ptr();

	  slab_x = (int) (to_slab_fac * pos[0]);
	  slab_y = (int) (to_slab_fac * pos[1]);
	  slab_z = (int) (to_slab_fac * pos[2]);

        if(slab_x >= PMGRID) slab_x -= PMGRID;
        if(slab_y >= PMGRID) slab_y -= PMGRID;
        if(slab_z >= PMGRID) slab_z -= PMGRID;

	  for(xx = 0; xx < 2; xx++)
	    for(yy = 0; yy < 2; yy++)
	      for(zz = 0; zz < 2; zz++)
		{
		  slab_xx = slab_x + xx;
		  slab_yy = slab_y + yy;
		  slab_zz = slab_z + zz;

		  if(slab_xx >= PMGRID)
		    slab_xx -= PMGRID;
		  if(slab_yy >= PMGRID)
		    slab_yy -= PMGRID;
		  if(slab_zz >= PMGRID)
		    slab_zz -= PMGRID;

		  offset = ((large_array_offset) PMGRID2) * (PMGRID * slab_xx + slab_yy) + slab_zz;

		  part[num_on_grid].partindex = (i << 3) + (xx << 2) + (yy << 1) + zz;
		  part[num_on_grid].globalindex = offset;
		  part_sortindex[num_on_grid] = num_on_grid;
		  num_on_grid++;
		}
	}
      } /* serial cell list */
      /* note: num_on_grid will be  8 times larger than the particle number,
         but num_field_points will generally be much smaller */

      /* bring the part-field into the order of the accessed cells. This allow the removal of duplicates */
      if(!gpu_mesh) {mysort_pmperiodic(part_sortindex, num_on_grid, sizeof(int), pm_periodic_compare_sortindex);}

      /* determine the number of unique field points */
      num_field_points = gpu_mesh ? gpu_pm_mesh_count(gpu_mesh.get()) : pm_periodic_count_field_points(num_on_grid);

      /* allocate the local field */
      localfield_globalindex =
	(large_array_offset *) mymalloc("localfield_globalindex",
					num_field_points * sizeof(large_array_offset));
      localfield_d_data =
	(d_fftw_real *) mymalloc("localfield_d_data", num_field_points * sizeof(d_fftw_real));
      localfield_data = (fftw_real *) localfield_d_data;
      localfield_first = (int *) mymalloc("localfield_first", NTask * sizeof(int));
      localfield_count = (int *) mymalloc("localfield_count", NTask * sizeof(int));
      localfield_offset = (int *) mymalloc("localfield_offset", NTask * sizeof(int));
      localfield_recv = (int *) mymalloc("localfield_recv", NTask * sizeof(int));   /* what each rank sends this one */



      /* establish the cross link between the part[] array and the local list of
         mesh points. Also, count on which CPU how many of the needed field points are stored */
      if(gpu_mesh)
        {
          gpu_pm_mesh_export(gpu_mesh.get(), localfield_globalindex, sizeof(*localfield_globalindex),
                             localfield_d_data, slab_to_task, localfield_first, localfield_count);
        }
      else {num_field_points = pm_periodic_link_field_points(num_on_grid, localfield_globalindex, localfield_first, localfield_count);}

      for(i = 1, localfield_offset[0] = 0; i < NTask; i++)
	localfield_offset[i] = localfield_offset[i - 1] + localfield_count[i - 1];

      if(mode != 0)
	{
	  foldonitself(typelist);
	  powerspec(0, typelist);
	}

      /* now bin the local particle data onto the mesh list */

      /* every particle is on the grid: bin all of them on all threads (atomic per-cell sums) */
#ifndef DM_SCALARFIELD_SCREENING
      if(gpu_mesh) {/* density was deposited during mesh preparation */}
      else if(mode == 0) {pm_periodic_cic_bin_all(localfield_d_data, num_field_points);} else
#endif
      {
      for(i = 0; i < num_field_points; i++)
	localfield_d_data[i] = 0;

      for(i = 0; i < num_on_grid; i += 8)
	{
	  pindex = (part[i].partindex >> 3);
        if(P[pindex].GravitatingMass()<=0) continue;

        /* possible bugfix: Y.Feng:  (was if(mode)) */
	  if(mode > -1)
	    {
	      /* make sure that particles are properly box-wrapped */
	      for(j = 0; j < 3; j++)
		{
		  pp[j] = P[pindex].Pos[j];
            pp[j] = WRAP_POSITION_UNIFORM_BOX(pp[j]);
		}
	      pos = pp;
	    }
	  else
	    pos = P[pindex].Pos.data_ptr();

	  slab_x = (int) (to_slab_fac * pos[0]);
	  slab_y = (int) (to_slab_fac * pos[1]);
	  slab_z = (int) (to_slab_fac * pos[2]);
        /* possible bugfix: Y.Feng:  */
        if(slab_x >= PMGRID) slab_x -= PMGRID;
        if(slab_y >= PMGRID) slab_y -= PMGRID;
        if(slab_z >= PMGRID) slab_z -= PMGRID;

	  dx = to_slab_fac * pos[0] - slab_x;
	  dy = to_slab_fac * pos[1] - slab_y;
	  dz = to_slab_fac * pos[2] - slab_z;

	  localfield_d_data[part[i + 0].localindex] += P[pindex].GravitatingMass() * (1.0 - dx) * (1.0 - dy) * (1.0 - dz);
	  localfield_d_data[part[i + 1].localindex] += P[pindex].GravitatingMass() * (1.0 - dx) * (1.0 - dy) * dz;
	  localfield_d_data[part[i + 2].localindex] += P[pindex].GravitatingMass() * (1.0 - dx) * dy * (1.0 - dz);
	  localfield_d_data[part[i + 3].localindex] += P[pindex].GravitatingMass() * (1.0 - dx) * dy * dz;
	  localfield_d_data[part[i + 4].localindex] += P[pindex].GravitatingMass() * (dx) * (1.0 - dy) * (1.0 - dz);
	  localfield_d_data[part[i + 5].localindex] += P[pindex].GravitatingMass() * (dx) * (1.0 - dy) * dz;
	  localfield_d_data[part[i + 6].localindex] += P[pindex].GravitatingMass() * (dx) * dy * (1.0 - dz);
	  localfield_d_data[part[i + 7].localindex] += P[pindex].GravitatingMass() * (dx) * dy * dz;
	}
      } /* serial binning */

      /* clear local FFT-mesh density field */
      pm_periodic_zero(d_rhogrid, fftsize);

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
		    (d_fftw_real *) mymalloc("import_d_data", localfield_recv[recvTask] *
					     sizeof(d_fftw_real));
		  import_globalindex =
		    (large_array_offset *) mymalloc("import_globalindex",
						    localfield_recv[recvTask] * sizeof(large_array_offset));

		  if(localfield_count[recvTask] > 0
		     || localfield_recv[recvTask] > 0)
		    {
		      MPI_Sendrecv(localfield_d_data + localfield_offset[recvTask],
				   localfield_count[recvTask] * sizeof(d_fftw_real),
				   MPI_BYTE, recvTask, TAG_PERIODIC_A, import_d_data,
				   localfield_recv[recvTask] * sizeof(d_fftw_real),
				   MPI_BYTE, recvTask, TAG_PERIODIC_A, MPI_COMM_WORLD, &status);

		      MPI_Sendrecv(localfield_globalindex + localfield_offset[recvTask],
				   localfield_count[recvTask] * sizeof(large_array_offset),
				   MPI_BYTE, recvTask, TAG_PERIODIC_B, import_globalindex,
				   localfield_recv[recvTask] * sizeof(large_array_offset),
				   MPI_BYTE, recvTask, TAG_PERIODIC_B, MPI_COMM_WORLD, &status);
		    }
		}
	      else
		{
		  import_d_data = localfield_d_data + localfield_offset[ThisTask];
		  import_globalindex = localfield_globalindex + localfield_offset[ThisTask];
		}

	      pm_periodic_scatter_into_slab(d_rhogrid, import_d_data, import_globalindex, localfield_recv[recvTask]);

	      if(level > 0)
		{
		  myfree(import_globalindex);
		  myfree(import_d_data);
		}
	    }
	}

      /* Do the FFT of the density field */

      report_memory_usage(&HighMark_pmperiodic, "PM_PERIODIC");
      fftw_execute(fft_forward_plan);

      if(mode != 0)
	{
	  powerspec(1, typelist);
	}

      if(mode == 0)		/* only carry out this part for the ordinary force calculation */
	{
	  /* multiply with Green's function for the potential (1D precomputed sinc^4 + Gaussian tables) */
	  std::vector<double> fx4_tab(PMGRID), expx_tab(PMGRID), fz4_tab(PMGRID / 2 + 1), expz_tab(PMGRID / 2 + 1);
	  pm_periodic_build_1d_greens(asmth2, fx4_tab.data(), expx_tab.data(), fz4_tab.data(), expz_tab.data());
	  const long long slab_pts = (long long) nslab_y * (long long) PMGRID * (long long) (PMGRID / 2 + 1);
	  const int kspace_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, slab_pts);

#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(kspace_threaded)
#endif
	  for(int yy_i = (int) slabstart_y; yy_i < (int) (slabstart_y + nslab_y); yy_i++)
	    for(int xx_i = 0; xx_i < PMGRID; xx_i++)
	      {
		const double kx = (xx_i > PMGRID / 2) ? (double) (xx_i - PMGRID) : (double) xx_i;
		const double ky = (yy_i > PMGRID / 2) ? (double) (yy_i - PMGRID) : (double) yy_i;
		const double kxy2 = kx * kx + ky * ky;
		const double fxy4 = fx4_tab[xx_i] * fx4_tab[yy_i];
		const double expxy = expx_tab[xx_i] * expx_tab[yy_i];
		const long long row_base = (long long) PMGRID * (PMGRID / 2 + 1) * (yy_i - slabstart_y)
		                         + (long long) (PMGRID / 2 + 1) * xx_i;
		for(int zz_i = 0; zz_i < PMGRID / 2 + 1; zz_i++)
		  {
		    const double kz = (double) zz_i;
		    const double k2 = kxy2 + kz * kz;
		    if(k2 > 0.0)
		      {
			const double exp_k2 = expxy * expz_tab[zz_i];
			double smth;
#ifdef DM_SCALARFIELD_SCREENING
			if(phase == 1)
			  smth = -All.ScalarBeta * exp_k2 / (k2 + kscreening2);
			else
#endif
			  smth = -exp_k2 / k2;
			smth *= fxy4 * fz4_tab[zz_i];

			const long long ip = row_base + zz_i;
			cmplx_re(fft_of_rhogrid[ip]) *= smth;
			cmplx_im(fft_of_rhogrid[ip]) *= smth;
		      }
		  }
	      }

	  if(slabstart_y == 0)
	    cmplx_re(fft_of_rhogrid[0]) = cmplx_im(fft_of_rhogrid[0]) = 0.0;

#if defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE) && !defined(DM_SCALARFIELD_SCREENING)
	  if(with_tidal)
	    pm_periodic_copy_grid(tidal_workspace, rhogrid, maxfftsize);
#endif

	  /* Do the inverse FFT to get the potential */
	  fftw_execute(fft_inverse_plan);

	  /* Now rhogrid holds the potential */

#ifdef EVALPOTENTIAL		/* now read out the potential */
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
							localfield_recv[recvTask] *
							sizeof(large_array_offset));

		      if(localfield_count[recvTask] > 0
			 || localfield_recv[recvTask] > 0)
			{
			  MPI_Sendrecv(localfield_globalindex + localfield_offset[recvTask],
				       localfield_count[recvTask] * sizeof(large_array_offset), MPI_BYTE,
				       recvTask, TAG_PERIODIC_C, import_globalindex,
				       localfield_recv[recvTask] * sizeof(large_array_offset), MPI_BYTE,
				       recvTask, TAG_PERIODIC_C, MPI_COMM_WORLD, &status);
			}
		    }
		  else
		    {
		      import_data = localfield_data + localfield_offset[ThisTask];
		      import_globalindex = localfield_globalindex + localfield_offset[ThisTask];
		    }

		  for(i = 0; i < localfield_recv[recvTask]; i++)
		    {
		      offset =
			import_globalindex[i] -
			first_slab_of_task[ThisTask] * PMGRID * ((large_array_offset) PMGRID2);
		      import_data[i] = rhogrid[offset];
		    }

		  if(level > 0)
		    {
		      MPI_Sendrecv(import_data,
				   localfield_recv[recvTask] * sizeof(fftw_real), MPI_BYTE,
				   recvTask, TAG_PERIODIC_A,
				   localfield_data + localfield_offset[recvTask],
				   localfield_count[recvTask] * sizeof(fftw_real), MPI_BYTE,
				   recvTask, TAG_PERIODIC_A, MPI_COMM_WORLD, &status);

		      myfree(import_globalindex);
		      myfree(import_data);
		    }
		}
	    }

	  /* read out the potential values, which all have been assembled in localfield_data */

          if(gpu_mesh)
            {
              gpu_pm_mesh_readout(gpu_mesh.get(), localfield_data, 1, -1, fac, 2 * All.BoxSize / PMGRID);
            }
          else
            {
          double pot;

          for(i = 0, j = 0; i < NumPart; i++)
            {
              while(j < num_on_grid && (part[j].partindex >> 3) != i)
                  j++;

                /* possible bugfix: Y.Feng:  (otherwise just pp[xx]=Pos[xx]) */
                /* make sure that particles are properly box-wrapped */
                for(xx = 0; xx < 3; xx++)
                {
                    pp[xx] = P[i].Pos[xx];
                    pp[xx] = WRAP_POSITION_UNIFORM_BOX(pp[xx]);
                }
                slab_x = (int) (to_slab_fac * pp[0]);
                slab_y = (int) (to_slab_fac * pp[1]);
                slab_z = (int) (to_slab_fac * pp[2]);
                dx = to_slab_fac * pp[0] - slab_x;
                dy = to_slab_fac * pp[1] - slab_y;
                dz = to_slab_fac * pp[2] - slab_z;

                pot =
                +localfield_data[part[j + 0].localindex] * (1.0 - dx) * (1.0 - dy) * (1.0 - dz)
                + localfield_data[part[j + 1].localindex] * (1.0 - dx) * (1.0 - dy) * dz
                + localfield_data[part[j + 2].localindex] * (1.0 - dx) * dy * (1.0 - dz)
                + localfield_data[part[j + 3].localindex] * (1.0 - dx) * dy * dz
                + localfield_data[part[j + 4].localindex] * (dx) * (1.0 - dy) * (1.0 - dz)
                + localfield_data[part[j + 5].localindex] * (dx) * (1.0 - dy) * dz
                + localfield_data[part[j + 6].localindex] * (dx) * dy * (1.0 - dz)
                + localfield_data[part[j + 7].localindex] * (dx) * dy * dz;

              P[i].PM_Potential += pot * fac * (2 * All.BoxSize / PMGRID);
              /* compensate the finite differencing factor */ ;
            }
            }

#endif


	  /* get the force components by finite differencing the potential for each dimension,
	     and send back the results to the right CPUs */

	  for(dim = 2; dim >= 0; dim--)	/* Calculate each component of the force. */
	    {			/* we do the x component last, because for differencing the potential in the x-direction, we need to contruct the transpose */
	      if(dim == 0)
		pm_periodic_transposeA(rhogrid, forcegrid);	/* compute the transpose of the potential field */

#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) \
  private(x,z,yl,yr,yll,yrr,zl,zr,zll,zrr)
#endif
	      for(xx = slabstart_x; xx < (slabstart_x + nslab_x); xx++)
		for(y = 0; y < PMGRID; y++)
		  for(z = 0; z < PMGRID; z++)
		    {
		      x = xx - slabstart_x;

		      yrr = yll = yr = yl = y;
		      zrr = zll = zr = zl = z;

		      switch (dim)
			{
			case 0:	/* note: for the x-direction, we difference the transposed direction (y) */
			case 1:
			  yr = y + 1;
			  yl = y - 1;
			  yrr = y + 2;
			  yll = y - 2;
			  if(yr >= PMGRID)
			    yr -= PMGRID;
			  if(yrr >= PMGRID)
			    yrr -= PMGRID;
			  if(yl < 0)
			    yl += PMGRID;
			  if(yll < 0)
			    yll += PMGRID;
			  break;
			case 2:
			  zr = z + 1;
			  zl = z - 1;
			  zrr = z + 2;
			  zll = z - 2;
			  if(zr >= PMGRID)
			    zr -= PMGRID;
			  if(zrr >= PMGRID)
			    zrr -= PMGRID;
			  if(zl < 0)
			    zl += PMGRID;
			  if(zll < 0)
			    zll += PMGRID;
			  break;
			}

		      if(dim == 0)
			{
			  forcegrid[PMGRID * (x + y * nslab_x) + z]
			    =
			    fac * ((4.0 / 3) *
				   (rhogrid[PMGRID * (x + yl * nslab_x) + zl] -
				    rhogrid[PMGRID * (x + yr * nslab_x) + zr]) -
				   (1.0 / 6) * (rhogrid[PMGRID * (x + yll * nslab_x) + zll] -
						rhogrid[PMGRID * (x + yrr * nslab_x) + zrr]));
			}
		      else
			forcegrid[PMGRID2 * (PMGRID * x + y) + z]
			  =
			  fac * ((4.0 / 3) *
				 (rhogrid[PMGRID2 * (PMGRID * x + yl) + zl] -
				  rhogrid[PMGRID2 * (PMGRID * x + yr) + zr]) -
				 (1.0 / 6) * (rhogrid[PMGRID2 * (PMGRID * x + yll) + zll] -
					      rhogrid[PMGRID2 * (PMGRID * x + yrr) + zrr]));
		    }

	      if(dim == 0)
		pm_periodic_transposeB(forcegrid, rhogrid);	/* compute the transpose of the potential field */

	      /* send the force components to the right processors */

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
							    localfield_recv[recvTask] *
							    sizeof(large_array_offset));

			  if(localfield_count[recvTask] > 0
			     || localfield_recv[recvTask] > 0)
			    {
			      MPI_Sendrecv(localfield_globalindex + localfield_offset[recvTask],
					   localfield_count[recvTask] * sizeof(large_array_offset), MPI_BYTE,
					   recvTask, TAG_PERIODIC_C, import_globalindex,
					   localfield_recv[recvTask] * sizeof(large_array_offset), MPI_BYTE,
					   recvTask, TAG_PERIODIC_C, MPI_COMM_WORLD, &status);
			    }
			}
		      else
			{
			  import_data = localfield_data + localfield_offset[ThisTask];
			  import_globalindex = localfield_globalindex + localfield_offset[ThisTask];
			}

		      pm_periodic_gather_from_slab(import_data, forcegrid, import_globalindex, localfield_recv[recvTask]);

		      if(level > 0)
			{
			  MPI_Sendrecv(import_data,
				       localfield_recv[recvTask] * sizeof(fftw_real),
				       MPI_BYTE, recvTask, TAG_PERIODIC_A,
				       localfield_data + localfield_offset[recvTask],
				       localfield_count[recvTask] * sizeof(fftw_real),
				       MPI_BYTE, recvTask, TAG_PERIODIC_A, MPI_COMM_WORLD, &status);

			  myfree(import_globalindex);
			  myfree(import_data);
			}
		    }
		}

	      /* read out the forces, which all have been assembled in localfield_data */

	      /* every particle is on the grid in the force pass, so each reads out its own eight cells, on all threads */
#ifndef DM_SCALARFIELD_SCREENING
	      if(gpu_mesh) {gpu_pm_mesh_readout(gpu_mesh.get(), localfield_data, 1, dim);}
              else if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, (long long) NumPart))
	        {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
	          for(int ip = 0; ip < NumPart; ip++) {P[ip].GravPM[dim] += pm_periodic_cic_readout(ip, localfield_data);}
	        } else
#endif
	      {
	      for(i = 0, j = 0; i < NumPart; i++)
		{
#ifdef DM_SCALARFIELD_SCREENING
		  if(phase == 1)
		    if(P[i].Type == 0)	/* baryons don't get an extra scalar force */
		      continue;
#endif
            while(j < num_on_grid && (part[j].partindex >> 3) != i)
                j++;

            /* possible bugfix: Y.Feng:  (otherwise just pp[xx]=Pos[xx]) */
            /* make sure that particles are properly box-wrapped */
            for(xx = 0; xx < 3; xx++)
            {
                pp[xx] = P[i].Pos[xx];
                pp[xx] = WRAP_POSITION_UNIFORM_BOX(pp[xx]);
            }
            slab_x = (int) (to_slab_fac * pp[0]);
            slab_y = (int) (to_slab_fac * pp[1]);
            slab_z = (int) (to_slab_fac * pp[2]);
            dx = to_slab_fac * pp[0] - slab_x;
            dy = to_slab_fac * pp[1] - slab_y;
            dz = to_slab_fac * pp[2] - slab_z;

            acc_dim =
		    +localfield_data[part[j + 0].localindex] * (1.0 - dx) * (1.0 - dy) * (1.0 - dz)
		    + localfield_data[part[j + 1].localindex] * (1.0 - dx) * (1.0 - dy) * dz
		    + localfield_data[part[j + 2].localindex] * (1.0 - dx) * dy * (1.0 - dz)
		    + localfield_data[part[j + 3].localindex] * (1.0 - dx) * dy * dz
		    + localfield_data[part[j + 4].localindex] * (dx) * (1.0 - dy) * (1.0 - dz)
		    + localfield_data[part[j + 5].localindex] * (dx) * (1.0 - dy) * dz
		    + localfield_data[part[j + 6].localindex] * (dx) * dy * (1.0 - dz)
		    + localfield_data[part[j + 7].localindex] * (dx) * dy * dz;
            
		  P[i].GravPM[dim] += acc_dim;
		}
	      } /* serial force readout */

	    }			/* end of if(mode==0) block */

#if defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE) && !defined(DM_SCALARFIELD_SCREENING)
	  if(with_tidal)
	    {
	      PRINT_STATUS("Starting periodic PM-Tidaltensor (fused with force) calculation.");
	      pm_periodic_eval_tidal_from_smth_spectrum(0, 5, (const fftw_complex *) tidal_workspace, fac_pot,
	                                                localfield_globalindex, localfield_count,
	                                                localfield_offset, localfield_recv, localfield_data, gpu_mesh.get());
	      PRINT_STATUS(" ..done PM-Tidaltensor (fused).");
	    }
#endif

	}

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

  pm_init_periodic_free();
}

void pmforce_periodic(int mode, int *typelist)
{
  pmforce_periodic_impl(mode, typelist, 0);
}

#if defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE)
void pmforce_periodic_with_tidal(void)
{
#ifndef DM_SCALARFIELD_SCREENING
  pmforce_periodic_impl(0, NULL, 1);
#else
  pmforce_periodic(0, NULL);
  pmtidaltensor_periodic_fourier(-1);
#endif
}
#endif


/*! Calculates the long-range potential using the PM method.  The potential is
 *  Gaussian filtered with Asmth, given in mesh-cell units. We carry out a CIC
 *  charge assignment, and compute the potenial by Fourier transform
 *  methods. The CIC kernel is deconvolved.
 */
void pmpotential_periodic(void)
{
  double k2, kx, ky, kz, smth;
  double dx, dy, dz;
  double fx, fy, fz, ff;
  double asmth2, fac, pot;
  int i, j, level, sendTask, recvTask;
  int x, y, z, ip;
  int slab_x, slab_y, slab_z;
  int slab_xx, slab_yy, slab_zz;
  int num_on_grid, num_field_points, pindex, xx, yy, zz;
  MyDouble pp[3];
  MPI_Status status;
  int *localfield_count, *localfield_first, *localfield_offset, *localfield_recv;
  large_array_offset offset, *localfield_globalindex, *import_globalindex;
  d_fftw_real *localfield_d_data, *import_d_data;
  fftw_real *localfield_data, *import_data;

  PRINT_STATUS("Starting periodic PM-potential calculation.  (presently allocated=%g MB)", AllocatedBytes / (1024.0 * 1024.0));
  asmth2 = (2 * M_PI) * All.Asmth[0] / All.BoxSize;
  asmth2 *= asmth2;

  fac = All.G / (M_PI * All.BoxSize);	/* to get potential */

  pm_init_periodic_allocate();


  /* determine the cells each particles accesses */
  for(i = 0, num_on_grid = 0; i < NumPart; i++)
    {
        /* possible bugfix: Y.Feng:  (otherwise just pp[xx]=Pos[xx]) */
        /* make sure that particles are properly box-wrapped */
        for(xx = 0; xx < 3; xx++)
        {
            pp[xx] = P[i].Pos[xx];
            pp[xx] = WRAP_POSITION_UNIFORM_BOX(pp[xx]);
        }
        slab_x = (int) (to_slab_fac * pp[0]);
        slab_y = (int) (to_slab_fac * pp[1]);
        slab_z = (int) (to_slab_fac * pp[2]);
        if(slab_x >= PMGRID) slab_x -= PMGRID;
        if(slab_y >= PMGRID) slab_y -= PMGRID;
        if(slab_z >= PMGRID) slab_z -= PMGRID;

      for(xx = 0; xx < 2; xx++)
	for(yy = 0; yy < 2; yy++)
	  for(zz = 0; zz < 2; zz++)
	    {
	      slab_xx = slab_x + xx;
	      slab_yy = slab_y + yy;
	      slab_zz = slab_z + zz;

	      if(slab_xx >= PMGRID)
		slab_xx -= PMGRID;
	      if(slab_yy >= PMGRID)
		slab_yy -= PMGRID;
	      if(slab_zz >= PMGRID)
		slab_zz -= PMGRID;

	      offset = ((large_array_offset) PMGRID2) * (PMGRID * slab_xx + slab_yy) + slab_zz;

	      part[num_on_grid].partindex = (i << 3) + (xx << 2) + (yy << 1) + zz;
	      part[num_on_grid].globalindex = offset;
	      part_sortindex[num_on_grid] = num_on_grid;
	      num_on_grid++;
	    }
    }

  /* note: num_on_grid will be  8 times larger than the particle number,
     but num_field_points will generally be much smaller */

  /* bring the part-field into the order of the accessed cells. This allow the removal of duplicates */
  mysort_pmperiodic(part_sortindex, num_on_grid, sizeof(int), pm_periodic_compare_sortindex);

  /* determine the number of unique field points */
  num_field_points = pm_periodic_count_field_points(num_on_grid);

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
  num_field_points = pm_periodic_link_field_points(num_on_grid, localfield_globalindex, localfield_first, localfield_count);

  for(i = 1, localfield_offset[0] = 0; i < NTask; i++)
    localfield_offset[i] = localfield_offset[i - 1] + localfield_count[i - 1];

  /* now bin the local particle data onto the mesh list */

  for(i = 0; i < num_field_points; i++)
    localfield_d_data[i] = 0;

  for(i = 0; i < num_on_grid; i += 8)
    {
      pindex = (part[i].partindex >> 3);
        if(P[pindex].GravitatingMass()<=0) continue;

        /* possible bugfix: Y.Feng:  (otherwise just pp[xx]=Pos[xx]) */
        /* make sure that particles are properly box-wrapped */
        for(xx = 0; xx < 3; xx++)
        {
            pp[xx] = P[pindex].Pos[xx];
            pp[xx] = WRAP_POSITION_UNIFORM_BOX(pp[xx]);
        }
        slab_x = (int) (to_slab_fac * pp[0]);
        slab_y = (int) (to_slab_fac * pp[1]);
        slab_z = (int) (to_slab_fac * pp[2]);
        dx = to_slab_fac * pp[0] - slab_x;
        dy = to_slab_fac * pp[1] - slab_y;
        dz = to_slab_fac * pp[2] - slab_z;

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
			       recvTask, TAG_PERIODIC_A,
			       import_d_data,
			       localfield_recv[recvTask] * sizeof(d_fftw_real), MPI_BYTE,
			       recvTask, TAG_PERIODIC_A, MPI_COMM_WORLD, &status);

		  MPI_Sendrecv(localfield_globalindex + localfield_offset[recvTask],
			       localfield_count[recvTask] * sizeof(large_array_offset),
			       MPI_BYTE, recvTask, TAG_PERIODIC_B, import_globalindex,
			       localfield_recv[recvTask] * sizeof(large_array_offset),
			       MPI_BYTE, recvTask, TAG_PERIODIC_B, MPI_COMM_WORLD, &status);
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
		import_globalindex[i] -
		first_slab_of_task[ThisTask] * PMGRID * ((large_array_offset) PMGRID2);

	      d_rhogrid[offset] += import_d_data[i];
	    }

	  if(level > 0)
	    {
	      myfree(import_globalindex);
	      myfree(import_d_data);
	    }
	}
    }

  report_memory_usage(&HighMark_pmperiodic, "PM_PERIODIC_POTENTIAL");

  /* Do the FFT of the density field */
  fftw_execute(fft_forward_plan);

  /* multiply with Green's function for the potential */
  for(y = slabstart_y; y < slabstart_y + nslab_y; y++)
    for(x = 0; x < PMGRID; x++)
      for(z = 0; z < PMGRID / 2 + 1; z++)
	{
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

	  k2 = kx * kx + ky * ky + kz * kz;

	  if(k2 > 0)
	    {
	      smth = -exp(-k2 * asmth2) / k2 * fac;

	      /* do deconvolution */

	      fx = fy = fz = 1;
	      if(kx != 0)
		{
		  fx = (M_PI * kx) / PMGRID;
		  fx = sin(fx) / fx;
		}
	      if(ky != 0)
		{
		  fy = (M_PI * ky) / PMGRID;
		  fy = sin(fy) / fy;
		}
	      if(kz != 0)
		{
		  fz = (M_PI * kz) / PMGRID;
		  fz = sin(fz) / fz;
		}
	      ff = 1 / (fx * fy * fz);
	      smth *= ff * ff * ff * ff;

	      /* end deconvolution */

	      ip = PMGRID * (PMGRID / 2 + 1) * (y - slabstart_y) + (PMGRID / 2 + 1) * x + z;
	      cmplx_re(fft_of_rhogrid[ip]) *= smth;
	      cmplx_im(fft_of_rhogrid[ip]) *= smth;
	    }
	}

  if(slabstart_y == 0)
    cmplx_re(fft_of_rhogrid[0]) = cmplx_im(fft_of_rhogrid[0]) = 0.0;

  /* Do the inverse FFT to get the potential */
  fftw_execute(fft_inverse_plan);
  /* Now rhogrid holds the potential */

    /* now read out the potential */

  /* send the force components to the right processors */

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
			       MPI_BYTE, recvTask, TAG_PERIODIC_C, import_globalindex,
			       localfield_recv[recvTask] * sizeof(large_array_offset),
			       MPI_BYTE, recvTask, TAG_PERIODIC_C, MPI_COMM_WORLD, &status);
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
		import_globalindex[i] -
		first_slab_of_task[ThisTask] * PMGRID * ((large_array_offset) PMGRID2);
	      import_data[i] = rhogrid[offset];
	    }

	  if(level > 0)
	    {
	      MPI_Sendrecv(import_data,
			   localfield_recv[recvTask] * sizeof(fftw_real), MPI_BYTE,
			   recvTask, TAG_PERIODIC_A,
			   localfield_data + localfield_offset[recvTask],
			   localfield_count[recvTask] * sizeof(fftw_real), MPI_BYTE,
			   recvTask, TAG_PERIODIC_A, MPI_COMM_WORLD, &status);

	      myfree(import_globalindex);
	      myfree(import_data);
	    }
	}
    }

  /* read out the potential values, which all have been assembled in localfield_data */

  for(i = 0, j = 0; i < NumPart; i++)
    {
        while(j < num_on_grid && (part[j].partindex >> 3) != i)
            j++;

        /* possible bugfix: Y.Feng:  (otherwise just pp[xx]=Pos[xx]) */
        /* make sure that particles are properly box-wrapped */
        for(xx = 0; xx < 3; xx++)
        {
            pp[xx] = P[i].Pos[xx];
            pp[xx] = WRAP_POSITION_UNIFORM_BOX(pp[xx]);
        }
        slab_x = (int) (to_slab_fac * pp[0]);
        slab_y = (int) (to_slab_fac * pp[1]);
        slab_z = (int) (to_slab_fac * pp[2]);
        dx = to_slab_fac * pp[0] - slab_x;
        dy = to_slab_fac * pp[1] - slab_y;
        dz = to_slab_fac * pp[2] - slab_z;

        pot =
        +localfield_data[part[j + 0].localindex] * (1.0 - dx) * (1.0 - dy) * (1.0 - dz)
        + localfield_data[part[j + 1].localindex] * (1.0 - dx) * (1.0 - dy) * dz
        + localfield_data[part[j + 2].localindex] * (1.0 - dx) * dy * (1.0 - dz)
        + localfield_data[part[j + 3].localindex] * (1.0 - dx) * dy * dz
        + localfield_data[part[j + 4].localindex] * (dx) * (1.0 - dy) * (1.0 - dz)
        + localfield_data[part[j + 5].localindex] * (dx) * (1.0 - dy) * dz
        + localfield_data[part[j + 6].localindex] * (dx) * dy * (1.0 - dz)
        + localfield_data[part[j + 7].localindex] * (dx) * dy * dz;

#if defined(EVALPOTENTIAL) || defined(COMPUTE_POTENTIAL_ENERGY) || defined(OUTPUT_POTENTIAL)
      P[i].Potential += pot;
#endif
    }

  /* free locallist */
  myfree(localfield_recv);
  myfree(localfield_offset);
  myfree(localfield_count);
  myfree(localfield_first);
  myfree(localfield_d_data);
  myfree(localfield_globalindex);

  pm_init_periodic_free();
  PRINT_STATUS(" ..done PM-Potential");
}



int pm_periodic_compare_sortindex(const void *a, const void *b)
{
  if(part[*(int *) a].globalindex < part[*(int *) b].globalindex) {return -1;}
  if(part[*(int *) a].globalindex > part[*(int *) b].globalindex) {return +1;}
  return 0;
}

/* Stable merge sort of the cell-list index by mesh offset. `depth` > 0 sorts the two halves as concurrent OpenMP tasks, each
 * with its own half of the scratch array; the merges are the same, so the order is identical to the serial sort. */
static void msort_pmperiodic_with_tmp(int *b, size_t n, int *t, int depth)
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
      msort_pmperiodic_with_tmp(b1, n1, t, depth - 1);
      msort_pmperiodic_with_tmp(b2, n2, t + n1, depth - 1);
#ifdef _OPENMP
#pragma omp taskwait
#endif
    }
  else
    {
      msort_pmperiodic_with_tmp(b1, n1, t, 0);
      msort_pmperiodic_with_tmp(b2, n2, t, 0);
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

void mysort_pmperiodic(void *b, size_t n, size_t s, int (*cmp) (const void *, const void *))
{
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
      msort_pmperiodic_with_tmp((int *) b, n, tmp, depth);
    }
  else {msort_pmperiodic_with_tmp((int *) b, n, tmp, 0);}

  myfree(tmp);
}

void pm_periodic_transposeA(fftw_real * field, fftw_real * scratch)
{
  const long long work = (long long) nslab_x * (long long) PMGRID * (long long) PMGRID;
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(threaded)
#endif
  for(int task = 0; task < NTask; task++)
    for(int x = 0; x < (int) nslab_x; x++)
      for(int y = (int) first_slab_of_task[task]; y < (int) (first_slab_of_task[task] + slabs_per_task[task]); y++)
	for(int z = 0; z < PMGRID; z++)
	  {
	    scratch[(size_t) PMGRID * ((size_t) first_slab_of_task[task] * nslab_x +
			      (size_t) x * slabs_per_task[task] + (y - first_slab_of_task[task])) + z] =
	      field[(size_t) PMGRID2 * ((size_t) PMGRID * x + y) + z];
	  }

  int ngrp;
  for(ngrp = 0; ngrp < (1 << PTask); ngrp++)
    {
      int task = ThisTask ^ ngrp;

      if(task < NTask)
	{
	  /* Self-send: memcpy avoids int-count overflow for PMGRID >= 1024 single-rank. */
	  if(task == ThisTask) {
	    memcpy(field + (size_t)PMGRID * first_slab_of_task[task] * nslab_x,
		   scratch + (size_t)PMGRID * first_slab_of_task[task] * nslab_x,
		   (size_t)PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real));
	  } else {
	    MPI_Sendrecv(scratch + PMGRID * first_slab_of_task[task] * nslab_x,
		         PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real),
		         MPI_BYTE, task, TAG_KEY,
		         field + PMGRID * first_slab_of_task[task] * nslab_x,
		         PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real),
		         MPI_BYTE, task, TAG_KEY, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	  }
	}
    }
}



void pm_periodic_transposeB(fftw_real * field, fftw_real * scratch)
{
  int task;
  int ngrp;
  for(ngrp = 0; ngrp < (1 << PTask); ngrp++)
    {
      task = ThisTask ^ ngrp;

      if(task < NTask)
	{
	  /* Self-send: memcpy avoids int-count overflow for PMGRID >= 1024 single-rank. */
	  if(task == ThisTask) {
	    memcpy(scratch + (size_t)PMGRID * first_slab_of_task[task] * nslab_x,
		   field   + (size_t)PMGRID * first_slab_of_task[task] * nslab_x,
		   (size_t)PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real));
	  } else {
	    MPI_Sendrecv(field + PMGRID * first_slab_of_task[task] * nslab_x,
		         PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real),
		         MPI_BYTE, task, TAG_KEY,
		         scratch + PMGRID * first_slab_of_task[task] * nslab_x,
		         PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real),
		         MPI_BYTE, task, TAG_KEY, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	  }
	}
    }

  const long long work = (long long) nslab_x * (long long) PMGRID * (long long) PMGRID;
  const int threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, work);
#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(threaded)
#endif
  for(int task = 0; task < NTask; task++)
    for(int x = 0; x < (int) nslab_x; x++)
      for(int y = (int) first_slab_of_task[task]; y < (int) (first_slab_of_task[task] + slabs_per_task[task]); y++)
	for(int z = 0; z < PMGRID; z++)
	  {
	    field[(size_t) PMGRID2 * ((size_t) PMGRID * x + y) + z] =
	      scratch[(size_t) PMGRID * ((size_t) first_slab_of_task[task] * nslab_x +
				(size_t) x * slabs_per_task[task] + (y - first_slab_of_task[task])) + z];
	  }

}

#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
void pm_periodic_transposeAz(fftw_real * field, fftw_real * scratch)
{
  int x, y, z, task;

  for(task = 0; task < NTask; task++)
    for(x = 0; x < nslab_x; x++)
      for(y = 0; y < PMGRID; y++)
	for(z = first_slab_of_task[task]; z < first_slab_of_task[task] + slabs_per_task[task]; z++)
	  {
	    scratch[nslab_x * (first_slab_of_task[task] * PMGRID +
			       x * PMGRID + y) + (z - first_slab_of_task[task])] =
	      field[PMGRID2 * (PMGRID * x + y) + z];
	  }

  int ngrp;
  for(ngrp = 0; ngrp < (1 << PTask); ngrp++)
    {
      task = ThisTask ^ ngrp;

      if(task < NTask)
	{
	  /* Self-send: memcpy avoids int-count overflow for PMGRID >= 1024 single-rank. */
	  if(task == ThisTask) {
	    memcpy(field + (size_t)PMGRID * first_slab_of_task[task] * nslab_x,
		   scratch + (size_t)PMGRID * first_slab_of_task[task] * nslab_x,
		   (size_t)PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real));
	  } else {
	    MPI_Sendrecv(scratch + PMGRID * first_slab_of_task[task] * nslab_x,
		         PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real),
		         MPI_BYTE, task, TAG_KEY,
		         field + PMGRID * first_slab_of_task[task] * nslab_x,
		         PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real),
		         MPI_BYTE, task, TAG_KEY, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	  }
	}
    }
}



void pm_periodic_transposeBz(fftw_real * field, fftw_real * scratch)
{
  int x, y, z, task;
  int ngrp;
  for(ngrp = 0; ngrp < (1 << PTask); ngrp++)
    {
      task = ThisTask ^ ngrp;

      if(task < NTask)
	{
	  /* Self-send: memcpy avoids int-count overflow for PMGRID >= 1024 single-rank. */
	  if(task == ThisTask) {
	    memcpy(scratch + (size_t)PMGRID * first_slab_of_task[task] * nslab_x,
		   field   + (size_t)PMGRID * first_slab_of_task[task] * nslab_x,
		   (size_t)PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real));
	  } else {
	    MPI_Sendrecv(field + PMGRID * first_slab_of_task[task] * nslab_x,
		         PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real),
		         MPI_BYTE, task, TAG_KEY,
		         scratch + PMGRID * first_slab_of_task[task] * nslab_x,
		         PMGRID * nslab_x * slabs_per_task[task] * sizeof(fftw_real),
		         MPI_BYTE, task, TAG_KEY, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	  }
	}
    }
  for(task = 0; task < NTask; task++)
    for(x = 0; x < nslab_x; x++)
      for(y = 0; y < PMGRID; y++)
	for(z = first_slab_of_task[task]; z < first_slab_of_task[task] + slabs_per_task[task]; z++)
	  {
	    field[PMGRID2 * (PMGRID * x + y) + z] =
	      scratch[nslab_x * (first_slab_of_task[task] * PMGRID +
				 x * PMGRID + y) + (z - first_slab_of_task[task])];
	  }

}
#endif


#endif
#endif







#ifdef PMGRID
#ifdef BOX_PERIODIC



#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
/*! Calculates the long-range tidal field using the PM method.  The potential is
 *  Gaussian filtered with Asmth, given in mesh-cell units. We carry out a CIC
 *  charge assignment, and compute the potenial by Fourier transform
 *  methods. The CIC kernel is deconvolved.
 *  Like the forces the derivatives are calculated by finite differences
 *  of the potential on the grid.
 */

void pmtidaltensor_periodic_diff(void)
{
  double k2, kx, ky, kz, smth;
  double dx, dy, dz;
  double fx, fy, fz, ff;
  double asmth2, fac, tidal_dim;
  MyDouble pp[3];
  int i, j, level, sendTask, recvTask;
  int x, y, z, yl, zl, yr, zr, yll, zll, yrr, zrr, ip, dim;
  int slab_x, slab_y, slab_z;
  int slab_xx, slab_yy, slab_zz;
  int num_on_grid, num_field_points, pindex, xx, yy, zz;
  MPI_Status status;
  int *localfield_count, *localfield_first, *localfield_offset, *localfield_recv;
  large_array_offset offset, *localfield_globalindex, *import_globalindex;
  d_fftw_real *localfield_d_data, *import_d_data;
  fftw_real *localfield_data, *import_data;

#ifdef DM_SCALARFIELD_SCREENING
  int phase;
  double kscreening2;

  kscreening2 = pow(All.BoxSize / All.ScalarScreeningLength / (2 * M_PI), 2);
#endif
 
  PRINT_STATUS("Starting periodic PM-TIDAL calculation.  (presently allocated=%g MB)", AllocatedBytes / (1024.0 * 1024.0));
  asmth2 = (2 * M_PI) * All.Asmth[0] / All.BoxSize;
  asmth2 *= asmth2;

  fac = All.G / (M_PI * All.BoxSize);	/* to get potential */
  fac *= 1 / (2 * All.BoxSize / PMGRID);	/* for finite differencing */


  pm_init_periodic_allocate();

#ifdef DM_SCALARFIELD_SCREENING
  for(phase = 0; phase < 2; phase++)
    {
#endif

      /* determine the cells each particles accesses */
      for(i = 0, num_on_grid = 0; i < NumPart; i++)
	{
#ifdef DM_SCALARFIELD_SCREENING
	  if(phase == 1)
	    if(P[i].Type == 0)	/* don't bin baryonic mass in this phase */
	      continue;
#endif

        /* possible bugfix: Y.Feng:  (otherwise just pp[xx]=Pos[xx]) */
        /* make sure that particles are properly box-wrapped */
        for(xx = 0; xx < 3; xx++)
        {
            pp[xx] = P[i].Pos[xx];
            pp[xx] = WRAP_POSITION_UNIFORM_BOX(pp[xx]);
        }
        slab_x = (int) (to_slab_fac * pp[0]);
        slab_y = (int) (to_slab_fac * pp[1]);
        slab_z = (int) (to_slab_fac * pp[2]);
        if(slab_x >= PMGRID) slab_x -= PMGRID;
        if(slab_y >= PMGRID) slab_y -= PMGRID;
        if(slab_z >= PMGRID) slab_z -= PMGRID;

	  for(xx = 0; xx < 2; xx++)
	    for(yy = 0; yy < 2; yy++)
	      for(zz = 0; zz < 2; zz++)
		{
		  slab_xx = slab_x + xx;
		  slab_yy = slab_y + yy;
		  slab_zz = slab_z + zz;

		  if(slab_xx >= PMGRID)
		    slab_xx -= PMGRID;
		  if(slab_yy >= PMGRID)
		    slab_yy -= PMGRID;
		  if(slab_zz >= PMGRID)
		    slab_zz -= PMGRID;

		  offset = ((large_array_offset) PMGRID2) * (PMGRID * slab_xx + slab_yy) + slab_zz;

		  part[num_on_grid].partindex = (i << 3) + (xx << 2) + (yy << 1) + zz;
		  part[num_on_grid].globalindex = offset;
		  part_sortindex[num_on_grid] = num_on_grid;
		  num_on_grid++;
		}
	}
      /* note: num_on_grid will be  8 times larger than the particle number,
         but num_field_points will generally be much smaller */

      /* bring the part-field into the order of the accessed cells. This allow the removal of duplicates */
      mysort_pmperiodic(part_sortindex, num_on_grid, sizeof(int), pm_periodic_compare_sortindex);

      /* determine the number of unique field points */
      num_field_points = pm_periodic_count_field_points(num_on_grid);

      /* allocate the local field */
      localfield_globalindex =
	(large_array_offset *) mymalloc("localfield_globalindex",
					num_field_points * sizeof(large_array_offset));
      localfield_d_data =
	(d_fftw_real *) mymalloc("localfield_d_data", num_field_points * sizeof(d_fftw_real));
      localfield_data = (fftw_real *) localfield_d_data;
      localfield_first = (int *) mymalloc("localfield_first", NTask * sizeof(int));
      localfield_count = (int *) mymalloc("localfield_count", NTask * sizeof(int));
      localfield_offset = (int *) mymalloc("localfield_offset", NTask * sizeof(int));
      localfield_recv = (int *) mymalloc("localfield_recv", NTask * sizeof(int));   /* what each rank sends this one */



      /* establish the cross link between the part[] array and the local list of
         mesh points. Also, count on which CPU how many of the needed field points are stored */
      num_field_points = pm_periodic_link_field_points(num_on_grid, localfield_globalindex, localfield_first, localfield_count);

      for(i = 1, localfield_offset[0] = 0; i < NTask; i++)
	localfield_offset[i] = localfield_offset[i - 1] + localfield_count[i - 1];


      /* now bin the local particle data onto the mesh list */

      for(i = 0; i < num_field_points; i++)
	localfield_d_data[i] = 0;

      for(i = 0; i < num_on_grid; i += 8) 
	{
	  pindex = (part[i].partindex >> 3); 
	  if(P[pindex].GravitatingMass()<=0) continue;
	  
	  /* possible bugfix: Y.Feng:  (otherwise just pp[xx]=Pos[xx]) */ 
	  /* make sure that particles are properly box-wrapped */ 
	  for(xx = 0; xx < 3; xx++) 
	  { 
	      pp[xx] = P[pindex].Pos[xx]; 
	      pp[xx] = WRAP_POSITION_UNIFORM_BOX(pp[xx]); 
	  } 
	  slab_x = (int) (to_slab_fac * pp[0]); 
	  slab_y = (int) (to_slab_fac * pp[1]); 
	  slab_z = (int) (to_slab_fac * pp[2]); 
	  dx = to_slab_fac * pp[0] - slab_x; 
	  dy = to_slab_fac * pp[1] - slab_y; 
	  dz = to_slab_fac * pp[2] - slab_z;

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
        for(i = 0; i < fftsize; i++) {d_rhogrid[i] = 0;}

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
		    (d_fftw_real *) mymalloc("import_d_data", localfield_recv[recvTask] *
					     sizeof(d_fftw_real));
		  import_globalindex =
		    (large_array_offset *) mymalloc("import_globalindex",
						    localfield_recv[recvTask] * sizeof(large_array_offset));

		  if(localfield_count[recvTask] > 0
		     || localfield_recv[recvTask] > 0)
		    {
		      MPI_Sendrecv(localfield_d_data + localfield_offset[recvTask],
				   localfield_count[recvTask] * sizeof(d_fftw_real),
				   MPI_BYTE, recvTask, TAG_PERIODIC_A, import_d_data,
				   localfield_recv[recvTask] * sizeof(d_fftw_real),
				   MPI_BYTE, recvTask, TAG_PERIODIC_A, MPI_COMM_WORLD, &status);

		      MPI_Sendrecv(localfield_globalindex + localfield_offset[recvTask],
				   localfield_count[recvTask] * sizeof(large_array_offset),
				   MPI_BYTE, recvTask, TAG_PERIODIC_B, import_globalindex,
				   localfield_recv[recvTask] * sizeof(large_array_offset),
				   MPI_BYTE, recvTask, TAG_PERIODIC_B, MPI_COMM_WORLD, &status);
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
		    import_globalindex[i] -
		    first_slab_of_task[ThisTask] * PMGRID * ((large_array_offset) PMGRID2);

		  d_rhogrid[offset] += import_d_data[i];
		}

	      if(level > 0)
		{
		  myfree(import_globalindex);
		  myfree(import_d_data);
		}
	    }
	}

      /* Do the FFT of the density field */

      report_memory_usage(&HighMark_pmperiodic, "PM_PERIODIC");
      fftw_execute(fft_forward_plan);

      /* multiply with Green's function for the potential */
      for(y = slabstart_y; y < slabstart_y + nslab_y; y++)
	for(x = 0; x < PMGRID; x++)
	  for(z = 0; z < PMGRID / 2 + 1; z++)
	    {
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

	      k2 = kx * kx + ky * ky + kz * kz;

	      if(k2 > 0)
		{
#ifdef DM_SCALARFIELD_SCREENING
		  if(phase == 1)
		    smth = -All.ScalarBeta * exp(-k2 * asmth2) / (k2 + kscreening2);
		  else
#endif
		    smth = -exp(-k2 * asmth2) / k2;

		  /* do deconvolution */

		  fx = fy = fz = 1;
		  if(kx != 0)
		    {
		      fx = (M_PI * kx) / PMGRID;
		      fx = sin(fx) / fx;
		    }
		  if(ky != 0)
		    {
		      fy = (M_PI * ky) / PMGRID;
		      fy = sin(fy) / fy;
		    }
		  if(kz != 0)
		    {
		      fz = (M_PI * kz) / PMGRID;
		      fz = sin(fz) / fz;
		    }
		  ff = 1 / (fx * fy * fz);
		  smth *= ff * ff * ff * ff;

		  /* end deconvolution */

		  ip = PMGRID * (PMGRID / 2 + 1) * (y - slabstart_y) + (PMGRID / 2 + 1) * x + z;
		  cmplx_re(fft_of_rhogrid[ip]) *= smth;
		  cmplx_im(fft_of_rhogrid[ip]) *= smth;
		}
	    }

      if(slabstart_y == 0)
	cmplx_re(fft_of_rhogrid[0]) = cmplx_im(fft_of_rhogrid[0]) = 0.0;

      /* Do the inverse FFT to get the potential */
      fftw_execute(fft_inverse_plan);
      /* Now rhogrid holds the potential */


      /* get the force components by finite differencing the potential for each dimension,
         and send back the results to the right CPUs */

      for(dim = 5; dim >= 0; dim--)	/* Calculate each component of the force. */
	{			/* we do the x component last, because for differencing the potential in the x-direction, we need to contruct the transpose */

	  /* compute the transpose of the potential field */
	  if(dim == 2)
	    pm_periodic_transposeA(rhogrid, tidal_workspace);

	  if(dim == 1)
	    {
	      pm_periodic_transposeB(rhogrid, tidal_workspace);
	      pm_periodic_transposeAz(rhogrid, tidal_workspace);
	    }

	  if(dim == 0)
	    {
	      pm_periodic_transposeBz(rhogrid, tidal_workspace);
	      pm_periodic_transposeA(rhogrid, tidal_workspace);
	    }

	  for(xx = slabstart_x; xx < (slabstart_x + nslab_x); xx++)
	    for(y = 0; y < PMGRID; y++)
	      for(z = 0; z < PMGRID; z++)
		{
		  x = xx - slabstart_x;

		  yrr = yll = yr = yl = y;
		  zrr = zll = zr = zl = z;


		  switch (dim)
		    {
		    case 0:
		    case 3:
		      yr = y + 1;
		      yl = y - 1;
		      yrr = y + 2;
		      yll = y - 2;
		      if(yr >= PMGRID)
			yr -= PMGRID;
		      if(yrr >= PMGRID)
			yrr -= PMGRID;
		      if(yl < 0)
			yl += PMGRID;
		      if(yll < 0)
			yll += PMGRID;
		      break;
		    case 2:
		    case 1:
		    case 4:
		      yr = y + 1;
		      yl = y - 1;
		      yrr = y + 2;
		      yll = y - 2;
		      if(yr >= PMGRID)
			yr -= PMGRID;
		      if(yrr >= PMGRID)
			yrr -= PMGRID;
		      if(yl < 0)
			yl += PMGRID;
		      if(yll < 0)
			yll += PMGRID;
		      zr = z + 1;
		      zl = z - 1;
		      zrr = z + 2;
		      zll = z - 2;
		      if(zr >= PMGRID)
			zr -= PMGRID;
		      if(zrr >= PMGRID)
			zrr -= PMGRID;
		      if(zl < 0)
			zl += PMGRID;
		      if(zll < 0)
			zll += PMGRID;
		      break;
		    case 5:
		      zr = z + 1;
		      zl = z - 1;
		      zrr = z + 2;
		      zll = z - 2;
		      if(zr >= PMGRID)
			zr -= PMGRID;
		      if(zrr >= PMGRID)
			zrr -= PMGRID;
		      if(zl < 0)
			zl += PMGRID;
		      if(zll < 0)
			zll += PMGRID;
		      break;
		    }
		  if(dim == 0)
		    {
		      forcegrid[PMGRID * (x + y * nslab_x) + z] =
			-2.0 * PMGRID / All.BoxSize * (rhogrid[PMGRID * (x + yl * nslab_x) + z] +
						       rhogrid[PMGRID * (x + yr * nslab_x) + z] -
						       2.0 * rhogrid[PMGRID * (x + y * nslab_x) + z]) * fac;

		    }
		  if(dim == 1)
		    {
		      forcegrid[nslab_x * (y + z * PMGRID) + x] =
			-0.5 * fac * PMGRID / All.BoxSize * (rhogrid[nslab_x * (yl + zl * PMGRID) + x] +
							     rhogrid[nslab_x * (yr + zr * PMGRID) + x] -
							     rhogrid[nslab_x * (yl + zr * PMGRID) + x] -
							     rhogrid[nslab_x * (yr + zl * PMGRID) + x]);
		    }

		  if(dim == 2)
		    {
		      forcegrid[PMGRID * (x + y * nslab_x) + z] =
			-0.5 * fac * PMGRID / All.BoxSize * (rhogrid[PMGRID * (x + yl * nslab_x) + zl] +
							     rhogrid[PMGRID * (x + yr * nslab_x) + zr] -
							     rhogrid[PMGRID * (x + yl * nslab_x) + zr] -
							     rhogrid[PMGRID * (x + yr * nslab_x) + zl]);
		    }

		  if(dim == 3)
		    {
		      forcegrid[PMGRID2 * (PMGRID * x + y) + z] =
			-2.0 * PMGRID / All.BoxSize * (rhogrid[PMGRID2 * (PMGRID * x + yl) + zl] +
						       rhogrid[PMGRID2 * (PMGRID * x + yr) + zr] -
						       2.0 * rhogrid[PMGRID2 * (PMGRID * x + y) + z]) * fac;
		    }
		  if(dim == 4)
		    {
		      forcegrid[PMGRID2 * (y + x * PMGRID) + z] =
			-0.5 * fac * PMGRID / All.BoxSize * (rhogrid[PMGRID2 * (yl + x * PMGRID) + zl] +
							     rhogrid[PMGRID2 * (yr + x * PMGRID) + zr] -
							     rhogrid[PMGRID2 * (yl + x * PMGRID) + zr] -
							     rhogrid[PMGRID2 * (yr + x * PMGRID) + zl]);

		    }
		  if(dim == 5)
		    {
		      forcegrid[PMGRID2 * (PMGRID * x + y) + z] =
			-2.0 * PMGRID / All.BoxSize * (rhogrid[PMGRID2 * (PMGRID * x + yl) + zl] +
						       rhogrid[PMGRID2 * (PMGRID * x + yr) + zr] -
						       2.0 * rhogrid[PMGRID2 * (PMGRID * x + y) + z]) * fac;
		    }

		}

	  if((dim == 0) || (dim == 2))
	    pm_periodic_transposeB(forcegrid, tidal_workspace);

	  if(dim == 1)
	    pm_periodic_transposeBz(forcegrid, tidal_workspace);

	  /* send the force components to the right processors */

	  for(level = 0; level < (1 << PTask); level++)	/* note: for level=0, target is the same task */
	    {
	      sendTask = ThisTask;
	      recvTask = ThisTask ^ level;

	      if(recvTask < NTask)
		{
		  if(level > 0)
		    {
		      import_data =
			(fftw_real *) mymalloc("import_data", localfield_recv[recvTask] *
					       sizeof(fftw_real));
		      import_globalindex =
			(large_array_offset *) mymalloc("import_globalindex",
							localfield_recv[recvTask] *
							sizeof(large_array_offset));

		      if(localfield_count[recvTask] > 0
			 || localfield_recv[recvTask] > 0)
			{
			  MPI_Sendrecv(localfield_globalindex + localfield_offset[recvTask],
				       localfield_count[recvTask] * sizeof(large_array_offset), MPI_BYTE,
				       recvTask, TAG_PERIODIC_C, import_globalindex,
				       localfield_recv[recvTask] * sizeof(large_array_offset), MPI_BYTE,
				       recvTask, TAG_PERIODIC_C, MPI_COMM_WORLD, &status);
			}
		    }
		  else
		    {
		      import_data = localfield_data + localfield_offset[ThisTask];
		      import_globalindex = localfield_globalindex + localfield_offset[ThisTask];
		    }

            /* PFH: I'm getting bugs/crashes in this step below in some runs. works fine for the
                first few dims, but when the dims gets down to dim=1, some task or tasks
                seem to segfault in the operation below. can't isolate it yet. using Fourier
                method instead for this step, as its cheap in our cosmological runs */
		  for(i = 0; i < localfield_recv[recvTask]; i++)
		    {
		      /* determine offset in local FFT slab */
		      offset =
			import_globalindex[i] -
			first_slab_of_task[ThisTask] * PMGRID * ((large_array_offset) PMGRID2);
		      import_data[i] = forcegrid[offset];
		    }

		  if(level > 0)
		    {
		      MPI_Sendrecv(import_data,
				   localfield_recv[recvTask] * sizeof(fftw_real), MPI_BYTE,
				   recvTask, TAG_PERIODIC_A,
				   localfield_data + localfield_offset[recvTask],
				   localfield_count[recvTask] * sizeof(fftw_real), MPI_BYTE,
				   recvTask, TAG_PERIODIC_A, MPI_COMM_WORLD, &status);

		      myfree(import_globalindex);
		      myfree(import_data);
		    }
		}
	    }


	  /* read out the forces, which all have been assembled in localfield_data */

	  for(i = 0, j = 0; i < NumPart; i++)
	    {
#ifdef DM_SCALARFIELD_SCREENING
	      if(phase == 1)
		if(P[i].Type == 0)	/* baryons don't get an extra scalar force */
		  continue;
#endif
	      while(j < num_on_grid && (part[j].partindex >> 3) != i)
		j++; 
	      
	      /* possible bugfix: Y.Feng:  (otherwise just pp[xx]=Pos[xx]) */ 
	      /* make sure that particles are properly box-wrapped */ 
	      for(xx = 0; xx < 3; xx++) 
	      {
		  pp[xx] = P[i].Pos[xx]; 
		  pp[xx] = WRAP_POSITION_UNIFORM_BOX(pp[xx]); 
	      } 
	      slab_x = (int) (to_slab_fac * pp[0]); 
	      slab_y = (int) (to_slab_fac * pp[1]); 
	      slab_z = (int) (to_slab_fac * pp[2]); 
	      dx = to_slab_fac * pp[0] - slab_x; 
	      dy = to_slab_fac * pp[1] - slab_y; 
	      dz = to_slab_fac * pp[2] - slab_z; 
	      tidal_dim = + localfield_data[part[j + 0].localindex] * (1.0 - dx) * (1.0 - dy) * (1.0 - dz)
		+ localfield_data[part[j + 1].localindex] * (1.0 - dx) * (1.0 - dy) * dz
		+ localfield_data[part[j + 2].localindex] * (1.0 - dx) * dy * (1.0 - dz)
		+ localfield_data[part[j + 3].localindex] * (1.0 - dx) * dy * dz
		+ localfield_data[part[j + 4].localindex] * (dx) * (1.0 - dy) * (1.0 - dz)
		+ localfield_data[part[j + 5].localindex] * (dx) * (1.0 - dy) * dz
		+ localfield_data[part[j + 6].localindex] * (dx) * dy * (1.0 - dz)
		+ localfield_data[part[j + 7].localindex] * (dx) * dy * dz;

	      if(dim == 0)
		{
		  P[i].tidal_tensorpsPM[0][0] += tidal_dim;
		}
	      if(dim == 1)
		{
		  P[i].tidal_tensorpsPM[0][1] += tidal_dim;
		}
	      if(dim == 2)
		{
		  P[i].tidal_tensorpsPM[0][2] += tidal_dim;
		}
	      if(dim == 3)
		{
		  P[i].tidal_tensorpsPM[1][1] += tidal_dim;
		}
	      if(dim == 4)
		{
		  P[i].tidal_tensorpsPM[1][2] += tidal_dim;
		}
	      if(dim == 5)
		{
		  P[i].tidal_tensorpsPM[2][2] += tidal_dim;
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
#ifdef DM_SCALARFIELD_SCREENING
    }
#endif

  pm_init_periodic_free();
  PRINT_STATUS(" ..done PM-TIDAL");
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
/* NOTES:
   this procedure is not yet  optimized:
   ->the FFT is done in both directions for all components
 */
void pmtidaltensor_periodic_fourier(int component)
{
  if(component < -1 || component > 5) { endrun(68689); return; }
  const int comp_begin = (component < 0) ? 0 : component;
  const int comp_end   = (component < 0) ? 5 : component;
  double asmth2, fac;
  int i, level, sendTask, recvTask;
  int num_on_grid, num_field_points;
  MPI_Status status;
  int *localfield_count, *localfield_first, *localfield_offset, *localfield_recv;
  large_array_offset *localfield_globalindex, *import_globalindex;
  d_fftw_real *localfield_d_data, *import_d_data;
  fftw_real *localfield_data;
 
  PRINT_STATUS("Starting periodic PM-Tidaltensor (component=%d) calculation.  (presently allocated=%g MB)",component, AllocatedBytes / (1024.0 * 1024.0));
  asmth2 = (2 * M_PI) * All.Asmth[0] / All.BoxSize;
  asmth2 *= asmth2;

  fac = All.G / (M_PI * All.BoxSize);	/* to get potential */

  pm_init_periodic_allocate();


  /* determine the cells each particles accesses */
  /* every particle is on the grid here, so particle i's eight cells are entries 8i..8i+7 and the list builds on all threads */
  num_on_grid = pm_periodic_build_cell_list_all();
  
  /* note: num_on_grid will be  8 times larger than the particle number, 
     but num_field_points will generally be much smaller */

  /* bring the part-field into the order of the accessed cells. This allow the removal of duplicates */
  mysort_pmperiodic(part_sortindex, num_on_grid, sizeof(int), pm_periodic_compare_sortindex);

  /* determine the number of unique field points */
  num_field_points = pm_periodic_count_field_points(num_on_grid);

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
  num_field_points = pm_periodic_link_field_points(num_on_grid, localfield_globalindex, localfield_first, localfield_count);

  for(i = 1, localfield_offset[0] = 0; i < NTask; i++)
    localfield_offset[i] = localfield_offset[i - 1] + localfield_count[i - 1];

  /* now bin the local particle data onto the mesh list */

  /* every particle is on the grid: bin all of them on all threads (atomic per-cell sums) */
  pm_periodic_cic_bin_all(localfield_d_data, num_field_points);

  /* clear local FFT-mesh density field */
  pm_periodic_zero(d_rhogrid, fftsize);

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
			       recvTask, TAG_PERIODIC_A,
			       import_d_data,
			       localfield_recv[recvTask] * sizeof(d_fftw_real), MPI_BYTE,
			       recvTask, TAG_PERIODIC_A, MPI_COMM_WORLD, &status);

		  MPI_Sendrecv(localfield_globalindex + localfield_offset[recvTask],
			       localfield_count[recvTask] * sizeof(large_array_offset),
			       MPI_BYTE, recvTask, TAG_PERIODIC_B, import_globalindex,
			       localfield_recv[recvTask] * sizeof(large_array_offset),
			       MPI_BYTE, recvTask, TAG_PERIODIC_B, MPI_COMM_WORLD, &status);
		}
	    }
	  else
	    {
	      import_d_data = localfield_d_data + localfield_offset[ThisTask];
	      import_globalindex = localfield_globalindex + localfield_offset[ThisTask];
	    }

	  pm_periodic_scatter_into_slab(d_rhogrid, import_d_data, import_globalindex, localfield_recv[recvTask]);

	  if(level > 0)
	    {
	      myfree(import_globalindex);
	      myfree(import_d_data);
	    }
	}
    }

  /* Do the FFT of the density field ONCE, apply isotropic smth once into tidal_workspace */
  fftw_execute(fft_forward_plan);

  {
    std::vector<double> fx4_tab(PMGRID), expx_tab(PMGRID), fz4_tab(PMGRID / 2 + 1), expz_tab(PMGRID / 2 + 1);
    pm_periodic_build_1d_greens(asmth2, fx4_tab.data(), expx_tab.data(), fz4_tab.data(), expz_tab.data());
    const long long slab_pts = (long long) nslab_y * (long long) PMGRID * (long long) (PMGRID / 2 + 1);
    const int kspace_threaded = gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, slab_pts);
    fftw_complex *smth_spec = (fftw_complex *) tidal_workspace;

#ifdef _OPENMP
#pragma omp parallel for collapse(2) schedule(static) if(kspace_threaded)
#endif
    for(int yy_i = (int) slabstart_y; yy_i < (int) (slabstart_y + nslab_y); yy_i++)
      for(int xx_i = 0; xx_i < PMGRID; xx_i++)
        {
          const double kx = (xx_i > PMGRID / 2) ? (double) (xx_i - PMGRID) : (double) xx_i;
          const double ky = (yy_i > PMGRID / 2) ? (double) (yy_i - PMGRID) : (double) yy_i;
          const double kxy2 = kx * kx + ky * ky;
          const double fxy4 = fx4_tab[xx_i] * fx4_tab[yy_i];
          const double expxy = expx_tab[xx_i] * expx_tab[yy_i];
          const long long row_base = (long long) PMGRID * (PMGRID / 2 + 1) * (yy_i - slabstart_y)
                                   + (long long) (PMGRID / 2 + 1) * xx_i;
          for(int zz_i = 0; zz_i < PMGRID / 2 + 1; zz_i++)
            {
              const double kz = (double) zz_i;
              const double k2 = kxy2 + kz * kz;
              const long long ip = row_base + zz_i;
              if(k2 > 0.0)
                {
                  const double smth = -(expxy * expz_tab[zz_i]) / k2 * (fxy4 * fz4_tab[zz_i]);
                  cmplx_re(smth_spec[ip]) = cmplx_re(fft_of_rhogrid[ip]) * smth;
                  cmplx_im(smth_spec[ip]) = cmplx_im(fft_of_rhogrid[ip]) * smth;
                }
              else
                {
                  cmplx_re(smth_spec[ip]) = 0.0;
                  cmplx_im(smth_spec[ip]) = 0.0;
                }
            }
        }
  }

  pm_periodic_eval_tidal_from_smth_spectrum(comp_begin, comp_end, (const fftw_complex *) tidal_workspace, fac,
                                            localfield_globalindex, localfield_count,
                                            localfield_offset, localfield_recv, localfield_data);

  /* free locallist */
  myfree(localfield_recv);
  myfree(localfield_offset);
  myfree(localfield_count);
  myfree(localfield_first);
  myfree(localfield_d_data);
  myfree(localfield_globalindex);

  pm_init_periodic_free();

  PRINT_STATUS(" ..done PM-Tidaltensor (component=%d).", component);
}

#endif /*COMPUTE_TIDAL_TENSOR_IN_GRAVTREE*/

/*           Here comes code for the power-spectrum computation.
 */
#define BINS_PS  2000		/* number of bins for power spectrum computation */
#define POWERSPEC_FOLDFAC 32
static long long CountModes[2][BINS_PS];
static double SumPower[2][BINS_PS];
static double SumPowerUncorrected[2][BINS_PS];	/* without binning correction (as for shot noise) */
static double Power[2][BINS_PS];
static double PowerUncorrected[2][BINS_PS];	/* without binning correction */
static double Delta[2][BINS_PS];
static double DeltaUncorrected[2][BINS_PS];	/* without binning correction */
static double ShotLimit[2][BINS_PS];
static double Kbin[BINS_PS];
static double K0, K1;
static double binfac;
static char power_spec_fname[DEFAULT_PATH_BUFFERSIZE_TOUSE];
static long long power_spec_totnumpart;
static double power_spec_totmass;


void powerspec(int flag, int *typeflag)
{
  int i, n, x, y, z, kx, ky, kz, bin, ip, rep, zz;
  double k, k2, po, ponorm, smth, fac;
  double fx, fy, fz, ff, mass;
  double *powerbuf;
  long long *countbuf;
  double tstart, tend;

  PRINT_STATUS("begin power spectrum. (step=%d)  POWERSPEC_FOLDFAC=%d", flag, POWERSPEC_FOLDFAC);
  tstart = my_second();

  for(i = 0, mass = 0; i < NumPart; i++)
    if(typeflag[P[i].Type] && (P[i].GravitatingMass()>0))
      mass += P[i].GravitatingMass();

  MPI_Allreduce(&mass, &power_spec_totmass, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

  fac = 1.0 / power_spec_totmass;

  K0 = 2 * M_PI / All.BoxSize;	/* minimum k */
  K1 = K0 * All.BoxSize / (All.ForceSoftening[1] / 3.);	/* maximum k */
  binfac = BINS_PS / (log(K1) - log(K0));

  if(flag == 0)
    {
      for(rep = 0; rep < 2; rep++)
	for(i = 0; i < BINS_PS; i++)
	  {
	    SumPower[rep][i] = 0;
	    SumPowerUncorrected[rep][i] = 0;
	    CountModes[rep][i] = 0;
	  }
    }

  for(y = slabstart_y; y < slabstart_y + nslab_y; y++)
    for(x = 0; x < PMGRID; x++)
      for(z = 0; z < PMGRID; z++)
	{
	  zz = z;
	  if(z >= PMGRID / 2 + 1)
	    zz = PMGRID - z;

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

	  k2 = kx * kx + ky * ky + kz * kz;

	  if(k2 > 0)
	    {
	      if(k2 < (PMGRID / 2.0) * (PMGRID / 2.0))
		{
		  /* do deconvolution */

		  fx = fy = fz = 1;
		  if(kx != 0)
		    {
		      fx = (M_PI * kx) / PMGRID;
		      fx = sin(fx) / fx;
		    }
		  if(ky != 0)
		    {
		      fy = (M_PI * ky) / PMGRID;
		      fy = sin(fy) / fy;
		    }
		  if(kz != 0)
		    {
		      fz = (M_PI * kz) / PMGRID;
		      fz = sin(fz) / fz;
		    }
		  ff = 1 / (fx * fy * fz);
		  smth = ff * ff * ff * ff;

		  /* end deconvolution */

		  ip = PMGRID * (PMGRID / 2 + 1) * (y - slabstart_y) + (PMGRID / 2 + 1) * x + zz;

		  po = (cmplx_re(fft_of_rhogrid[ip]) * cmplx_re(fft_of_rhogrid[ip])
			+ cmplx_im(fft_of_rhogrid[ip]) * cmplx_im(fft_of_rhogrid[ip]));

		  po *= fac * fac * smth;

		  k = sqrt(k2) * 2 * M_PI / All.BoxSize;

		  if(flag == 0)
		    k *= POWERSPEC_FOLDFAC;

		  if(k >= K0 && k < K1)
		    {
		      bin = log(k / K0) * binfac;

		      ponorm = po / PowerSpec_Efstathiou(k);

		      SumPower[flag][bin] += ponorm;
		      SumPowerUncorrected[flag][bin] += po;


		      CountModes[flag][bin] += 1;

#ifdef RAYLEIGH_BINS
		      if(flag == 1)	/* only for course grid */
			{
			  ratio = sqrt(ponorm * RayleighFactor[bin]);

			  if(ratio > RayleighMax[bin])
			    RayleighMax[bin] = ratio;

			  if(ratio >= 10.0)
			    RayleighCountAbove[bin]++;
			  else
			    {
			      i = RAYLEIGH_BINS * ratio / 10.0;
			      RayleighCountModes[bin][i]++;
			    }
			}
#endif
		    }
		}
	    }
	}

  /* Now compute the power spectrum */

  countbuf = (long long int *) mymalloc("countbuf", NTask * BINS_PS * sizeof(long long));
  powerbuf = (double *) mymalloc("powerbuf", NTask * BINS_PS * sizeof(double));

  MPI_Allgather(CountModes[flag], BINS_PS * sizeof(long long), MPI_BYTE,
		countbuf, BINS_PS * sizeof(long long), MPI_BYTE, MPI_COMM_WORLD);

  for(i = 0; i < BINS_PS; i++)
    {
      CountModes[flag][i] = 0;
      for(n = 0; n < NTask; n++)
	CountModes[flag][i] += countbuf[n * BINS_PS + i];
    }

  MPI_Allgather(SumPower[flag], BINS_PS * sizeof(double), MPI_BYTE,
		powerbuf, BINS_PS * sizeof(double), MPI_BYTE, MPI_COMM_WORLD);

  for(i = 0; i < BINS_PS; i++)
    {
      SumPower[flag][i] = 0;
      for(n = 0; n < NTask; n++)
	SumPower[flag][i] += powerbuf[n * BINS_PS + i];
    }

  MPI_Allgather(SumPowerUncorrected[flag], BINS_PS * sizeof(double), MPI_BYTE,
		powerbuf, BINS_PS * sizeof(double), MPI_BYTE, MPI_COMM_WORLD);

  for(i = 0; i < BINS_PS; i++)
    {
      SumPowerUncorrected[flag][i] = 0;
      for(n = 0; n < NTask; n++)
	SumPowerUncorrected[flag][i] += powerbuf[n * BINS_PS + i];
    }

  myfree(powerbuf);
  myfree(countbuf);


  for(i = 0; i < BINS_PS; i++)
    {
      Kbin[i] = exp((i + 0.5) / binfac + log(K0));

      if(CountModes[flag][i] > 0)
	{
	  Power[flag][i] = PowerSpec_Efstathiou(Kbin[i]) * SumPower[flag][i] / CountModes[flag][i];
	  PowerUncorrected[flag][i] = SumPowerUncorrected[flag][i] / CountModes[flag][i];
	}
      else
	{
	  Power[flag][i] = 0;
	  PowerUncorrected[flag][i] = 0;
	}

      Delta[flag][i] = 4 * M_PI * pow(Kbin[i], 3) / pow(2 * M_PI / All.BoxSize, 3) * Power[flag][i];

      DeltaUncorrected[flag][i] = 4 * M_PI * pow(Kbin[i], 3) /
	pow(2 * M_PI / All.BoxSize, 3) * PowerUncorrected[flag][i];

      ShotLimit[flag][i] = 4 * M_PI * pow(Kbin[i], 3) /
	pow(2 * M_PI / All.BoxSize, 3) * (1.0 / power_spec_totnumpart);
    }

  if(flag == 1)
    {
      powerspec_save();
#ifdef RAYLEIGH_BINS
      rayleigh_save();
#endif
    }

  tend = my_second();
  PRINT_STATUS("end power spectrum. (step=%d) took %g seconds", flag, timediff(tstart, tend));

  gizmo_exit_bad_stop_if_requested("powerspec:save_io");  /* drain a rank-0 powerspec_save() file-open failure; all ranks reach here regardless of flag */
}

double PowerSpec_Efstathiou(double k)
{
  double AA, BB, CC, nu, ShapeGamma;

  ShapeGamma = 0.21;
  AA = 6.4 / ShapeGamma * (1000. / UNIT_LENGTH_IN_KPC);
  BB = 3.0 / ShapeGamma * (1000. / UNIT_LENGTH_IN_KPC);
  CC = 1.7 / ShapeGamma * (1000. / UNIT_LENGTH_IN_KPC);
  nu = 1.13;


  return k / pow(1 + pow(AA * k + pow(BB * k, 1.5) + CC * CC * k * k, nu), 2 / nu);
}



void calculate_power_spectra(int num, long long *ntot_type_all)
{
  int i, typeflag[6];

  power_spec_totnumpart = 0;

  for(i = 0; i < 6; i++)
    {
      typeflag[i] = 1;
      power_spec_totnumpart += ntot_type_all[i];
    }

  snprintf(power_spec_fname, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/powerspec_%03d.txt", All.OutputDir, num);

  pmforce_periodic(1, typeflag);	/* calculate power spectrum for all particle types */

#ifdef OUTPUT_POWERSPEC_EACH_TYPE
  if(ntot_type_all)
    for(i = 0; i < 6; i++)
      {
	if(ntot_type_all[i] > 0)
	  {
	    int j;
	    for(j = 0; j < 6; j++)
	      typeflag[j] = 0;

	    typeflag[i] = 1;
	    power_spec_totnumpart = ntot_type_all[i];

	    snprintf(power_spec_fname, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/powerspec_type%d_%03d.txt", All.OutputDir, i, num);

	    pmforce_periodic(1, typeflag);	/* calculate power spectrum for type i */
	  }
      }
#endif
}

void powerspec_save(void)
{
  FILE *fd;
  char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];
  int i, flag;

  if(ThisTask == 0)
    {
      if(!(fd = fopen(power_spec_fname, "w")))
	{
	  snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "can't open file `%s`\n", power_spec_fname);
	  printf("%s", buf); fflush(stdout); endrun(90001015); return;   /* rank-0 only; bad-stop drained by the all-rank poll at the end of powerspec() */
	}

      for(flag = 0; flag < 2; flag++)
	{
	  fprintf(fd, "%.16g\n", All.Time);
	  i = BINS_PS;
	  fprintf(fd, "%d\n", i);
	  fprintf(fd, "%g\n", power_spec_totmass);
	  fprintf(fd, "%d%09d\n", (int) (power_spec_totnumpart / 1000000000),
		  (int) (power_spec_totnumpart % 1000000000));

	  for(i = 0; i < BINS_PS; i++)
	    {
	      fprintf(fd, "%g %g %g %g %g %g %g %g %g %g\n", Kbin[i], Delta[flag][i], ShotLimit[flag][i],
		      Power[flag][i], (double) CountModes[flag][i], DeltaUncorrected[flag][i],
		      PowerUncorrected[flag][i], PowerSpec_Efstathiou(Kbin[i]), SumPower[flag][i],
		      4 * M_PI * pow(Kbin[i], 3) / pow(2 * M_PI / All.BoxSize, 3));
	    }
	}
      fclose(fd);
    }
}



void foldonitself(int *typelist)
{
  int i, j, level, sendTask, recvTask, istart, nbuf, n, rest, iter = 0;
  int slab_x, slab_xx, slab_y, slab_yy, slab_z, slab_zz;
  int *nsend_local, *nsend_offset, *nsend_recv, count, buf_capacity;
  double to_slab_fac_folded, dx, dy, dz;
  double tstart0, tstart, tend, t0, t1;
  MyDouble pp[3];
  MyFloat *pos_sendbuf, *pos_recvbuf, *pos;
  MPI_Status status;

  PRINT_STATUS("begin folding for power spectrum estimation...");
  tstart0 = tstart = my_second();

  nsend_local = (int *) mymalloc("nsend_local", NTask * sizeof(int));
  nsend_offset = (int *) mymalloc("nsend_offset", NTask * sizeof(int));
  nsend_recv = (int *) mymalloc("nsend_recv", NTask * sizeof(int));   /* what each rank sends this one */

  buf_capacity = (maxfftsize * sizeof(d_fftw_real)) / (4 * sizeof(MyFloat));
  buf_capacity /= 2;

  pos_sendbuf = (MyFloat *) forcegrid;
  pos_recvbuf = pos_sendbuf + 4 * buf_capacity;

  to_slab_fac_folded = to_slab_fac * POWERSPEC_FOLDFAC;

  for(i = 0; i < fftsize; i++)	/* clear local density field */
    rhogrid[i] = 0;

  istart = 0;

  do
    {
      t0 = my_second();

      for(i = 0; i < NTask; i++)
	nsend_local[i] = 0;

      for(i = istart, nbuf = 0; i < NumPart; i++)
	{
	  if(typelist[P[i].Type] == 0)
	    continue;

	  if(nbuf + 1 >= buf_capacity)
	    break;


	  /* make sure that particles are properly box-wrapped */
	  pp[0] = P[i].Pos[0]; 
	  pp[0] = WRAP_POSITION_UNIFORM_BOX(pp[0]);

	  slab_x = to_slab_fac_folded * pp[0];
	  slab_xx = slab_x + 1;
	  slab_x %= PMGRID;
	  slab_xx %= PMGRID;

	  nsend_local[slab_to_task[slab_x]]++;
	  nbuf++;

	  if(slab_to_task[slab_x] != slab_to_task[slab_xx])
	    {
	      nsend_local[slab_to_task[slab_xx]]++;
	      nbuf++;
	    }
	}

      for(i = 1, nsend_offset[0] = 0; i < NTask; i++)
	nsend_offset[i] = nsend_offset[i - 1] + nsend_local[i - 1];

      for(i = 0; i < NTask; i++)
	nsend_local[i] = 0;

      for(i = istart, nbuf = 0; i < NumPart; i++)
	{
	  if(typelist[P[i].Type] == 0) continue;
        if(P[i].GravitatingMass() <= 0) continue;

	  if(nbuf + 1 >= buf_capacity)
	    break;

	  /* make sure that particles are properly box-wrapped */
	  pp[0] = P[i].Pos[0]; 
	  pp[0] = WRAP_POSITION_UNIFORM_BOX(pp[0]);

	  slab_x = to_slab_fac_folded * pp[0];
	  slab_xx = slab_x + 1;
	  slab_x %= PMGRID;
	  slab_xx %= PMGRID;

	  for(j = 0; j < 3; j++)
	    pos_sendbuf[4 * (nsend_offset[slab_to_task[slab_x]] + nsend_local[slab_to_task[slab_x]]) + j] =
	      P[i].Pos[j];

	  pos_sendbuf[4 * (nsend_offset[slab_to_task[slab_x]] + nsend_local[slab_to_task[slab_x]]) + 3] =
	    P[i].GravitatingMass();

	  nsend_local[slab_to_task[slab_x]]++;
	  nbuf++;

	  if(slab_to_task[slab_x] != slab_to_task[slab_xx])
	    {
	      for(j = 0; j < 3; j++)
		pos_sendbuf[4 * (nsend_offset[slab_to_task[slab_xx]] + nsend_local[slab_to_task[slab_xx]]) +
			    j] = P[i].Pos[j];

	      pos_sendbuf[4 * (nsend_offset[slab_to_task[slab_xx]] + nsend_local[slab_to_task[slab_xx]]) +
			  3] = P[i].GravitatingMass();


	      nsend_local[slab_to_task[slab_xx]]++;
	      nbuf++;
	    }
	}

      istart = i;


      MPI_Alltoall(nsend_local, 1, MPI_INT, nsend_recv, 1, MPI_INT, MPI_COMM_WORLD);

      t1 = my_second();
	  PRINT_STATUS("buffer filled (took %g sec)", timediff(t0, t1));
      t0 = my_second();
      for(level = 0; level < (1 << PTask); level++)	/* note: for level=0, target is the same task */
	{
	  sendTask = ThisTask;
	  recvTask = ThisTask ^ level;

	  if(recvTask < NTask)
	    {
	      if(recvTask != sendTask)
		{
		  MPI_Sendrecv(&pos_sendbuf[4 * nsend_offset[recvTask]],
			       4 * nsend_local[recvTask] * sizeof(MyFloat), MPI_BYTE,
			       recvTask, TAG_PM_FOLD,
			       &pos_recvbuf[0],
			       4 * nsend_recv[recvTask] * sizeof(MyFloat), MPI_BYTE,
			       recvTask, TAG_PM_FOLD, MPI_COMM_WORLD, &status);

		  pos = &pos_recvbuf[0];
		  count = nsend_recv[recvTask];
		}
	      else
		{
		  pos = &pos_sendbuf[4 * nsend_offset[ThisTask]];
		  count = nsend_local[ThisTask];
		}

	      for(n = 0; n < count; n++, pos += 4)
		{
		  /* make sure that particles are properly box-wrapped */
		  for(j = 0; j < 3; j++)
		    {
		      pp[j] = pos[j]; 
		      pp[j] = WRAP_POSITION_UNIFORM_BOX(pp[j]);
		    }

		  slab_x = to_slab_fac_folded * pp[0];
		  dx = to_slab_fac_folded * pp[0] - slab_x;
		  slab_xx = slab_x + 1;
		  slab_x %= PMGRID;
		  slab_xx %= PMGRID;

		  slab_y = to_slab_fac_folded * pp[1];
		  dy = to_slab_fac_folded * pp[1] - slab_y;
		  slab_yy = slab_y + 1;
		  slab_y %= PMGRID;
		  slab_yy %= PMGRID;

		  slab_z = to_slab_fac_folded * pp[2];
		  dz = to_slab_fac_folded * pp[2] - slab_z;
		  slab_zz = slab_z + 1;
		  slab_z %= PMGRID;
		  slab_zz %= PMGRID;

		  float mass = pos[3];

		  if(slab_to_task[slab_x] == ThisTask)
		    {
		      slab_x -= first_slab_of_task[ThisTask];

		      rhogrid[(slab_x * PMGRID + slab_y) * PMGRID2 + slab_z] +=
			mass * (1.0 - dx) * (1.0 - dy) * (1.0 - dz);
		      rhogrid[(slab_x * PMGRID + slab_yy) * PMGRID2 + slab_z] +=
			mass * (1.0 - dx) * dy * (1.0 - dz);
		      rhogrid[(slab_x * PMGRID + slab_y) * PMGRID2 + slab_zz] +=
			mass * (1.0 - dx) * (1.0 - dy) * dz;
		      rhogrid[(slab_x * PMGRID + slab_yy) * PMGRID2 + slab_zz] += mass * (1.0 - dx) * dy * dz;
		    }

		  if(slab_to_task[slab_xx] == ThisTask)
		    {
		      slab_xx -= first_slab_of_task[ThisTask];

		      rhogrid[(slab_xx * PMGRID + slab_y) * PMGRID2 + slab_z] +=
			mass * (dx) * (1.0 - dy) * (1.0 - dz);
		      rhogrid[(slab_xx * PMGRID + slab_yy) * PMGRID2 + slab_z] +=
			mass * (dx) * dy * (1.0 - dz);
		      rhogrid[(slab_xx * PMGRID + slab_y) * PMGRID2 + slab_zz] +=
			mass * (dx) * (1.0 - dy) * dz;
		      rhogrid[(slab_xx * PMGRID + slab_yy) * PMGRID2 + slab_zz] += mass * (dx) * dy * dz;
		    }

		}
	    }
	}

      count = NumPart - istart;	/* local remaining particles */
      MPI_Allreduce(&count, &rest, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      iter++;

      t1 = my_second();
	  PRINT_STATUS("particles exchanged and binned. (took %g sec) max-rest=%d", timediff(t0, t1), rest);
    }
  while(rest > 0);

  tend = my_second();
  PRINT_STATUS("folded density field assembled (took %g seconds, iter=%d)", timediff(tstart, tend), iter);
  tstart = my_second();

  /* Do the FFT of the self-folded density field */
  fftw_execute(fft_forward_plan);

  tend = my_second();

  PRINT_STATUS("FFT for folded density done (took %g seconds)", timediff(tstart, tend));
  myfree(nsend_recv);
  myfree(nsend_offset);
  myfree(nsend_local);

  tend = my_second();
}


#endif
#endif
