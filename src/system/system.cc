#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <sys/time.h>
#include <sys/resource.h>
#include <unistd.h>
#include <signal.h>


#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../declarations/gpu_rng.h"

/*! various routines are collected here, needed to communicate with the 
 *  actual system, stdin/out, abort runs, etc
 */

/*!
 * This file (and the relevant routines) were originally part of the GADGET3
 * code developed by Volker Springel. Some routines
 * have been collected and re-arranged a bit, but not substantially modified, by 
 * Phil Hopkins (phopkins@caltech.edu) for GIZMO. Many others have been written from
 * scratch by PFH, particularly any that deal with the new modular memory allocation,
 * parallelization, neighbor communication, and multi-threading methods.
 */


/* random-number key of particle i at the current instant (gizmo_rng_particle_event_key) */
uint64_t particle_event_rng_key(int i)
{
    return gizmo_rng_particle_event_key(P[i]);
}

/* uniform random number in [0,1) for one random event of particle i: site_salt names the kind of event, event says when it
   happens (All.Ti_Current, or 0 at initialization), draw_index which of the event's numbers this is. It depends only on the
   particle's state (identity and single-precision position), never on which rank or thread draws it: runs with different rank
   counts draw the same numbers for as long as that state agrees. */
double particle_random_number(int i, uint64_t site_salt, uint64_t event, uint64_t draw_index)
{
    return gizmo_gpu_rand_double(particle_event_rng_key(i), gizmo_rng_event_counter(site_salt, event, draw_index));
}

/* key of a single-star model draw: with GALSF_RESOLVEDISM the identity key, so runs on any rank count share the draws; else the event key */
uint64_t single_star_draw_rng_key(int i)
{
#ifdef GALSF_RESOLVEDISM
    return gizmo_rng_particle_identity_key(P[i]);
#else
    return gizmo_rng_particle_event_key(P[i]);
#endif
}

/* particle_random_number on single_star_draw_rng_key */
double single_star_random_number(int i, uint64_t site_salt, uint64_t event, uint64_t draw_index)
{
    return gizmo_gpu_rand_double(single_star_draw_rng_key(i), gizmo_rng_event_counter(site_salt, event, draw_index));
}

/* returns the number of cpu-ticks in seconds that have elapsed. (or the wall-clock time) */
double my_second(void)
{
  return MPI_Wtime();

  /* note: on AIX and presumably many other 32bit systems,
   * clock() has only a resolution of 10ms=0.01sec
   */
}

/* A negative residual means a child bucket was charged time its parent span did
 * not own. Report once per rank 0 rather than per step: the condition repeats
 * every step once it occurs, and an unthrottled per-rank message floods the log
 * on large runs. */
static void cpu_report_negative_residual(const char *where, double dt)
{
  static int reported = 0;
  if(reported || ThisTask != 0) {return;}
  reported = 1;
  printf("WARNING: %s residual %g s is negative (child buckets over-charged); "
         "timing attribution for this span is unreliable\n", where, dt);
  fflush(stdout);
}

/* Charge a sub-interval to its own CPU_Step bucket and record that it has been
 * charged. Timed spans that enclose it (measure_time below, or an explicit
 * bracket via cpu_minus_children) subtract what is recorded here, so a second
 * of wall time is charged to exactly one bucket. Use this -- not a bare
 * CPU_Step[b] += dt -- for any bucket accumulated inside an enclosing span. */
void cpu_charge_child(int bucket, double dt)
{
  CPU_Step[bucket] += dt;
  CPU_ChildCharged += dt;
#ifdef OUTPUT_TIMING_BREAKDOWN
  timing_breakdown_charge(bucket, dt);
#endif
}

/* Charge a span that ends now to its CPU_Step bucket: a measure_time() chain interval, or a bracket that is not
 * itself inside an enclosing timed span (those use cpu_charge_child).  Charge each span when it ends: with
 * OUTPUT_TIMING_BREAKDOWN the bucket also takes the device and threading events of that span. */
void cpu_charge(int bucket, double dt)
{
  CPU_Step[bucket] += dt;
#ifdef OUTPUT_TIMING_BREAKDOWN
  timing_breakdown_charge(bucket, dt);
#endif
}

/* Elapsed time of a bracket-timed span, less whatever was charged to child
 * buckets inside it. child0 is CPU_ChildCharged sampled when the span opened.
 * A materially negative residual means the span's child bookkeeping is wrong
 * (a child charged time it did not own), so report it rather than hide it. */
double cpu_minus_children(double elapsed, double child0)
{
#ifdef OUTPUT_TIMING_BREAKDOWN
  timing_breakdown_note_span_start(my_second() - elapsed);   /* the bracket ends now: its start, for the charge that follows */
#endif
  double dt = elapsed - (CPU_ChildCharged - child0);
  if(dt < -1.0e-6) {cpu_report_negative_residual("timing span", dt);}
  return (dt > 0.0) ? dt : 0.0;
}

/* Close the measure_time() chain at time t WITHOUT charging the interval: the
 * caller accounts for its own span with an explicit bracket instead. Syncing
 * the child marker here is what keeps the next chain call from subtracting
 * children that the caller's bracket already subtracted. Every direct
 * assignment to WallclockTime must go through this. */
void cpu_chain_sync(double t)
{
  WallclockTime = t;
  CPU_ChildCharged_at_sync = CPU_ChildCharged;
}

double measure_time(void)	/* strategy: call this at end of functions to account for time in this function, and before another (nontrivial) function is called */
{
  double t, dt;

  t = my_second();
#ifdef OUTPUT_TIMING_BREAKDOWN
  timing_breakdown_note_span_start(WallclockTime);   /* the chain interval, for the charge that follows */
#endif
  dt = t - WallclockTime - (CPU_ChildCharged - CPU_ChildCharged_at_sync);
  WallclockTime = t;
  CPU_ChildCharged_at_sync = CPU_ChildCharged;

  if(dt < -1.0e-6) {cpu_report_negative_residual("measure_time", dt);}
  return (dt > 0.0) ? dt : 0.0;
}

double report_time(void)       /* strategy: call this to measure sub-times of functions*/
{
  double t, dt;

  t = my_second();
  dt = t - WallclockTime;

  return dt;
}


/* returns the time difference between two measurements
 * obtained with my_second(). The routine takes care of the
 * possible overflow of the tick counter on 32bit systems.
 */
double timediff(double t0, double t1)
{
  double dt;

  dt = t1 - t0;

  if(dt < 0)			/* overflow has occured (for systems with 32bit tick counter) */
    {
      dt = 0;
    }

  return dt;
}




#ifdef X86FIX

#define _FPU_SETCW(x) asm volatile ("fldcw %0": :"m" (x));
#define _FPU_GETCW(x) asm volatile ("fnstcw %0":"=m" (x));
#define _FPU_EXTENDED 0x0300
#define _FPU_DOUBLE   0x0200

void x86_fix(void)
{
  unsigned short dummy, new_cw;
  unsigned short *old_cw;

  old_cw = &dummy;

  _FPU_GETCW(*old_cw);
  new_cw = (*old_cw & ~_FPU_EXTENDED) | _FPU_DOUBLE;
  _FPU_SETCW(new_cw);
}

#endif


void minimum_large_ints(int n, long long *src, long long *res)   /* src may be res */
{
  if(src == res) {MPI_Allreduce(MPI_IN_PLACE, res, n, MPI_LONG_LONG, MPI_MIN, MPI_COMM_WORLD);}
  else {MPI_Allreduce(src, res, n, MPI_LONG_LONG, MPI_MIN, MPI_COMM_WORLD);}
}

/* Sums over ranks of per-rank integers, at 64 bits: one reduction, with no buffer or scan sized by the rank count. */
void sumup_large_ints(int n, int *src, long long *res)
{
  for(int j = 0; j < n; j++) {res[j] = src[j];}   /* widened in place: nothing is allocated before the collective */
  MPI_Allreduce(MPI_IN_PLACE, res, n, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
}

void sumup_longs(int n, long long *src, long long *res)   /* src may be res */
{
  if(src == res) {MPI_Allreduce(MPI_IN_PLACE, res, n, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);}
  else {MPI_Allreduce(src, res, n, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);}
}

size_t sizemax(size_t a, size_t b)
{
  if(a < b)
    return b;
  else
    return a;
}


/* Parse a sysfs NUMA node list ("0-1", "0,2-3") into a membership mask over node ids 0..maxnodes-1. Returns 1 when read. */
static int read_numa_node_list(const char *path, unsigned char *mask, int maxnodes)
{
  char list[1024];
  memset(mask, 0, (size_t) maxnodes);
  FILE *fd = fopen(path, "r");
  if(!fd) {return 0;}
  const int got = (fgets(list, sizeof(list), fd) == list);
  fclose(fd);
  if(!got) {return 0;}
  char *save = NULL;
  for(char *tok = strtok_r(list, ",\n", &save); tok; tok = strtok_r(NULL, ",\n", &save))
    {
      int lo = -1, hi = -1;
      const int nread = sscanf(tok, "%d-%d", &lo, &hi);
      if(nread < 1 || lo < 0) {continue;}
      if(nread < 2) {hi = lo;}
      for(int n = lo; n <= hi && n < maxnodes; n++) {mask[n] = 1;}
    }
  return 1;
}

/* Memory on this node's MEMORY-ONLY NUMA nodes (nodes with memory and no CPUs), in kB: total and free. On Grace + GPU
   nodes the GPUs' HBM is exposed that way, and /proc/meminfo's MemTotal and MemAvailable include it -- Horizon (GB200):
   2 CPU nodes of 477.5 + 479.2 GB and 4 memory-only nodes of 184 GB, MemTotal 1.69 TiB -- although host allocations
   cannot use it (such a node swaps with its HBM free). The /proc/meminfo readers below subtract it, so they describe
   host memory. Where every NUMA node has CPUs, or there is no sysfs NUMA information, both are zero and nothing changes. */
static void report_memory_only_numa_kb(long long *total_kb, long long *free_kb)
{
  enum {MAX_NUMA = 1024};
  static unsigned char has_mem[MAX_NUMA], has_cpu[MAX_NUMA];
  *total_kb = 0; *free_kb = 0;
  if(!read_numa_node_list("/sys/devices/system/node/has_memory", has_mem, MAX_NUMA)) {return;}
  if(!read_numa_node_list("/sys/devices/system/node/has_cpu", has_cpu, MAX_NUMA)) {return;}
  for(int n = 0; n < MAX_NUMA; n++)
    {
      if(!has_mem[n] || has_cpu[n]) {continue;}
      char path[128], buf[256];
      snprintf(path, sizeof(path), "/sys/devices/system/node/node%d/meminfo", n);
      FILE *m = fopen(path, "r");
      if(!m) {continue;}
      long long node_total = -1, node_free = -1;
      while(fgets(buf, sizeof(buf), m))
        {
          const char *q;
          if((q = strstr(buf, "MemTotal:"))) {node_total = atoll(q + 9);}
          if((q = strstr(buf, "MemFree:")))  {node_free  = atoll(q + 8);}
        }
      fclose(m);
      if(node_total > 0 && node_free >= 0) {*total_kb += node_total; *free_kb += node_free;}
    }
}

long long report_comittable_memory(long long *MemTotal,
				   long long *Committed_AS, long long *SwapTotal, long long *SwapFree)
{
  FILE *fd;
  char buf[1024];

  /* Every value is reported in kB, and every one starts at zero: on a platform with no
   * /proc/meminfo nothing below is read, and a caller must be able to tell "not available" from a
   * real figure rather than inherit whatever its variables happened to hold. */
  *MemTotal = 0; *Committed_AS = 0; *SwapTotal = 0; *SwapFree = 0;

  if((fd = fopen("/proc/meminfo", "r")))
    {
      while(1)
	{
	  if(fgets(buf, 500, fd) != buf)
	    break;

	  if(bcmp(buf, "MemTotal", 8) == 0)
	    {
	      *MemTotal = atoll(buf + 10);
	    }
	  if(strncmp(buf, "Committed_AS", 12) == 0)
	    {
	      *Committed_AS = atoll(buf + 14);
	    }
	  if(strncmp(buf, "SwapTotal", 9) == 0)
	    {
	      *SwapTotal = atoll(buf + 11);
	    }
	  if(strncmp(buf, "SwapFree", 8) == 0)
	    {
	      *SwapFree = atoll(buf + 10);
	    }
	}
      fclose(fd);
    }
  if(*MemTotal > 0)
    {
      long long gpu_total_kb = 0, gpu_free_kb = 0;
      report_memory_only_numa_kb(&gpu_total_kb, &gpu_free_kb);
      if(gpu_total_kb < *MemTotal) {*MemTotal -= gpu_total_kb;}   /* host memory: the memory-only (GPU HBM) NUMA nodes left out */
    }

  return (*MemTotal - *Committed_AS);
}

/* Node memory headroom from /proc/meminfo, in kB: physical (MemAvailable) and commit
   (CommitLimit - Committed_AS). Returns 1 only when all three were read; 0 elsewhere. */
int report_node_memory_headroom(long long *avail_kb, long long *commit_headroom_kb)
{
  long long mem_available = -1, commit_limit = -1, committed = -1;
  char buf[1024];
  FILE *fd = fopen("/proc/meminfo", "r");
  *avail_kb = 0; *commit_headroom_kb = 0;
  if(!fd) {return 0;}
  while(fgets(buf, sizeof(buf), fd) == buf)
    {
      if(strncmp(buf, "MemAvailable:", 13) == 0) {mem_available = atoll(buf + 13);}
      if(strncmp(buf, "CommitLimit:", 12) == 0)  {commit_limit = atoll(buf + 12);}
      if(strncmp(buf, "Committed_AS:", 13) == 0) {committed = atoll(buf + 13);}
    }
  fclose(fd);
  if(mem_available < 0 || commit_limit < 0 || committed < 0) {return 0;}
  /* Host memory only: the memory-only (GPU HBM) NUMA nodes' free memory is inside MemAvailable but no host allocation can
     use it. Their page cache is negligible (Horizon, mid-run: FilePages 0.0-0.1 GB per 184 GB HBM node), so their free
     memory is all but that much of their part of MemAvailable; the remainder is left in, which errs generous by at most it. */
  long long gpu_total_kb = 0, gpu_free_kb = 0;
  report_memory_only_numa_kb(&gpu_total_kb, &gpu_free_kb);
  mem_available = (gpu_free_kb < mem_available) ? mem_available - gpu_free_kb : 0;
  *avail_kb = mem_available; *commit_headroom_kb = commit_limit - committed;
  return 1;
}

/* task to assess available memory and print it. also returns an estimate of the maximum available memory for an MPI task (assuming equal numbers of tasks per node) */
double mpi_report_comittable_memory(long long BaseMem, int verbose)
{
    long long *sizelist, maxsize[6], minsize[6], Mem[6];
    int i, imem, mintask[6], maxtask[6];
    double avgsize[6];
    char label[DEFAULT_PATH_BUFFERSIZE_TOUSE];
    
    Mem[0] = report_comittable_memory(&Mem[1], &Mem[2], &Mem[3], &Mem[4]);
    Mem[5] = Mem[1] - Mem[0];

    for(imem = 0; imem < 6; imem++)
    {
        sizelist = (long long *) malloc(NTask * sizeof(long long));
        MPI_Allgather(&Mem[imem], sizeof(long long), MPI_BYTE, sizelist, sizeof(long long), MPI_BYTE, MPI_COMM_WORLD);
        
        for(i = 1, mintask[imem] = 0, maxtask[imem] = 0, maxsize[imem] = minsize[imem] =
            sizelist[0], avgsize[imem] = sizelist[0]; i < NTask; i++)
        {
            if(sizelist[i] > maxsize[imem])
            {
                maxsize[imem] = sizelist[i];
                maxtask[imem] = i;
            }
            if(sizelist[i] < minsize[imem])
            {
                minsize[imem] = sizelist[i];
                mintask[imem] = i;
            }
            avgsize[imem] += sizelist[i];
        }
        free(sizelist);
    }

    if(verbose) /* print outputs for the user */
    {
        if(ThisTask == 0)
        {
            printf("-------------------------------------------------------------------------------------------\n");
            for(imem = 0; imem < 6; imem++)
            {
                switch (imem)
                {
                    case 0:
                        snprintf(label,DEFAULT_PATH_BUFFERSIZE_TOUSE,  "AvailMem");
                        break;
                    case 1:
                        snprintf(label, DEFAULT_PATH_BUFFERSIZE_TOUSE, "Total Mem");
                        break;
                    case 2:
                        snprintf(label, DEFAULT_PATH_BUFFERSIZE_TOUSE, "Committed_AS");
                        break;
                    case 3:
                        snprintf(label, DEFAULT_PATH_BUFFERSIZE_TOUSE, "SwapTotal");
                        break;
                    case 4:
                        snprintf(label, DEFAULT_PATH_BUFFERSIZE_TOUSE, "SwapFree");
                        break;
                    case 5:
                        snprintf(label, DEFAULT_PATH_BUFFERSIZE_TOUSE, "AllocMem");
                        break;
                }
                printf
                ("%s:\t Largest = %10.2f Mb (on task=%d), Smallest = %10.2f Mb (on task=%d), Average = %10.2f Mb\n",
                 label, maxsize[imem] / (1024.), maxtask[imem], minsize[imem] / (1024.), mintask[imem],
                 avgsize[imem] / (1024. * NTask));
            }
            printf("-------------------------------------------------------------------------------------------\n");
        }
        if(ThisTask == maxtask[2])
        {
            /* One complete line, written through the same stream as everything
             * else. Reporting the host by handing stdout to a shell put the
             * hostname on the file descriptor directly while this text stayed
             * in the buffer, so the two arrived out of order and an abnormal
             * stop left the sentence dangling with nothing after it. The shell
             * also had to be right about $HOST, which it is not under a plain
             * sh. */
            char hostname[256];
            if(gethostname(hostname, sizeof(hostname)) != 0) {snprintf(hostname, sizeof(hostname), "unknown");}
            hostname[sizeof(hostname) - 1] = '\0';
            printf("Task with the maximum commited memory: task=%d on %s\n", maxtask[2], hostname);
        }
        fflush(stdout);
    }

    /* do some quick checks on estimating available memory to be safe */
    int number_of_shared_memory_nodes = getNodeCount();
    int number_of_mpi_tasks_per_node = NTask / number_of_shared_memory_nodes;
    double min_memory_mb_in_single_node = minsize[0]/(1024.);
    double safe_memory_mb_per_mpitask_nobuffer = min_memory_mb_in_single_node / number_of_mpi_tasks_per_node;
    double safe_memory_mb_per_mpitask_withbuffer = safe_memory_mb_per_mpitask_nobuffer - All.CommChunkSize;
    return safe_memory_mb_per_mpitask_withbuffer;
}
