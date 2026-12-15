#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <sys/stat.h>
#include <sys/types.h>
#include "../../declarations/allvars.h"
#include "../../core/proto.h"
#include "../../mesh/kernel.h"
/*!
* This file was originally part of the GADGET3 code developed by Volker Springel.
* It has been updated significantly by PFH for basic compatibility with GIZMO,
* as well as code cleanups, and accommodating new GIZMO functionality for various
* other operations. See notes in subfind.c and GIZMO User Guide for details.
*/


#ifdef SUBFIND

#include "../fof.h"
#include "subfind.h"


static long long Ntotal;

void subfind_density(int target_type, int supply_mask)
{
  subfind_density_modern(target_type, supply_mask);
}

void subfind_setup_smoothinglengths(int type_mask)
{
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, NumPart))
#endif
  for(int i = 0; i < NumPart; i++)
    {
      auto &p = P[i];
      if(p.Mass <= 0 || !((1 << p.Type) & type_mask)) continue;
#ifdef FOF_DENSITY_SPLIT_TYPES
      if(p.Type == 0 && ((FOF_DENSITY_SPLIT_TYPES) & 1) && p.KernelRadius > 0)
        {
          p.DM_KernelRadius = p.KernelRadius * pow(1.0 * All.DesLinkNgb / All.DesNumNgb, 1.0 / 3);
          continue;
        }
#endif
      int no = Father[i];
      if(no < 0) no = All.TreeNodeIndexBase;
      while(10 * All.DesLinkNgb * p.Mass > Nodes[no].u.d.mass)
        {
          int parent = Nodes[no].u.d.father;
          if(parent < 0) break;
          no = parent;
        }

      p.DM_KernelRadius = pow(3.0 / (4 * M_PI) * All.DesLinkNgb * p.Mass / Nodes[no].u.d.mass, 1.0 / 3) * Nodes[no].len;
    }
}


static int Nrkern;
static long long Nrkern_in_previous_files;   /* written by lower ranks: the file header field */

static struct rkern_data
{
  float KernelRadius;
  float Density;
  float VelDisp;
  MyIDType ID;
}
 *KernelRadius_list;

int subfind_compare_rkern_data(const void *a, const void *b)
{
  if(((struct rkern_data *) a)->ID < ((struct rkern_data *) b)->ID) {return -1;}
  if(((struct rkern_data *) a)->ID > ((struct rkern_data *) b)->ID) {return +1;}
  return 0;
}


void subfind_save_densities(int num)
{
  int i, nprocgroup, primaryTask, groupTask;
  char buf[DEFAULT_PATH_BUFFERSIZE_TOUSE];
  double t0, t1;

  if(ThisTask == 0)
    {
      printf("start saving smoothing lengths and densities\n");
      fflush(stdout);
    }

  for(i = 0, Nrkern = 0; i < NumPart; i++)
#ifdef FOF_DENSITY_SPLIT_TYPES
    if(((1 << P[i].Type) & (FOF_DENSITY_SPLIT_TYPES)))
#else
    if(((1 << P[i].Type) & (FOF_PRIMARY_LINK_TYPES)))
#endif
      Nrkern++;

  MPI_Allgather(&Nrkern, 1, MPI_INT, Send_count, 1, MPI_INT, MPI_COMM_WORLD);
  for(i = 0, Nrkern_in_previous_files = 0; i < ThisTask; i++)
    Nrkern_in_previous_files += Send_count[i];

  sumup_large_ints(1, &Nrkern, &Ntotal);

  KernelRadius_list = (struct rkern_data *)mymalloc("KernelRadius_list", Nrkern * sizeof(struct rkern_data));

  for(i = 0, Nrkern = 0; i < NumPart; i++)
#ifdef FOF_DENSITY_SPLIT_TYPES
    if(((1 << P[i].Type) & (FOF_DENSITY_SPLIT_TYPES)))
#else
    if(((1 << P[i].Type) & (FOF_PRIMARY_LINK_TYPES)))
#endif
      {
	KernelRadius_list[Nrkern].KernelRadius = P[i].DM_KernelRadius;
	KernelRadius_list[Nrkern].Density = P[i].u.DM_Density;
	KernelRadius_list[Nrkern].VelDisp = P[i].v.DM_VelDisp;
	KernelRadius_list[Nrkern].ID = P[i].ID;
	Nrkern++;
      }

  t0 = my_second();
  parallel_sort(KernelRadius_list, Nrkern, sizeof(struct rkern_data), subfind_compare_rkern_data);
  t1 = my_second();

  if(ThisTask == 0)
    {
      printf("Sorting of densities in ID sequence took = %g sec\n", timediff(t0, t1));
      fflush(stdout);
    }

  if(ThisTask == 0)
    {
      snprintf(buf, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/rkerndir_%03d", All.OutputDir, num);
      mkdir(buf, 02755);
    }
  MPI_Barrier(MPI_COMM_WORLD);

  if(NTask < All.NumFilesWrittenInParallel)
    {
      printf
	("Fatal error.\nNumber of processors must be a smaller or equal than `NumFilesWrittenInParallel'.\n");
      endrun(241931);
    }
  /* this is a global configuration condition (identical on every rank): drain immediately (all-rank) */
  gizmo_exit_bad_stop_if_requested("subfind_save_densities:numfiles_config");

  nprocgroup = NTask / All.NumFilesWrittenInParallel;
  if((NTask % All.NumFilesWrittenInParallel))
    nprocgroup++;
  primaryTask = (ThisTask / nprocgroup) * nprocgroup;
  for(groupTask = 0; groupTask < nprocgroup; groupTask++)
    {
      if(ThisTask == (primaryTask + groupTask))	/* ok, it's this processor's turn */
	subfind_save_local_densities(num);
      MPI_Barrier(MPI_COMM_WORLD);	/* wait inside the group */
    }
  /* a per-rank-turn IO failure (open) only sets the soft-stop flag on the active rank; all ranks have
     completed their turns and barriers here, so drain at this all-rank boundary. */
  gizmo_exit_bad_stop_if_requested("subfind_save_densities:density_io");

  myfree(KernelRadius_list);

}

void subfind_save_local_densities(int num)
{
  char fname[DEFAULT_PATH_BUFFERSIZE_TOUSE];
  int i;
  float *tmp;
  FILE *fd;


  snprintf(fname, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/rkerndir_%03d/%s_%03d.%d", All.OutputDir, num, "rkern", num, ThisTask);
  if(!(fd = fopen(fname, "w")))
    {
      printf("can't open file `%s`\n", fname);
      endrun(1183);
      return;	/* per-rank IO: skip writes on open failure (avoids null fd use); drains at the post-turn poll */
    }

  my_fwrite(&Nrkern, sizeof(int), 1, fd);
  my_fwrite(&Nrkern_in_previous_files, sizeof(long long), 1, fd);	/* this is the number of IDs in previous files */
  my_fwrite(&Ntotal, sizeof(long long), 1, fd);
  my_fwrite(&NTask, sizeof(int), 1, fd);

  tmp = (float *)mymalloc("tmp", Nrkern * sizeof(float));

  for(i = 0; i < Nrkern; i++)
    tmp[i] = KernelRadius_list[i].KernelRadius;
  my_fwrite(tmp, sizeof(float), Nrkern, fd);

  for(i = 0; i < Nrkern; i++)
    tmp[i] = KernelRadius_list[i].Density;
  my_fwrite(tmp, sizeof(float), Nrkern, fd);

  for(i = 0; i < Nrkern; i++)
    tmp[i] = KernelRadius_list[i].VelDisp;
  my_fwrite(tmp, sizeof(float), Nrkern, fd);

  myfree(tmp);

  fclose(fd);
}


#endif
