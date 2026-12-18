/** \file
    Runtime memory ledger -- node-scoped reporting of per-family memory use, so the
    true per-node footprint is visible rather than only the central Base arena.
    Node-scoped sums use the persistent node-local communicator (GizmoNodeComm);
    each node's lead task prints one line.
*/

#include <mpi.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <limits.h>
#include <errno.h>
#include <sys/stat.h>
#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../core/wakeup_sidecar.h"
#include "../gravity/gpu_topology_build.h"   /* the optional device memory reported by the preflight */

/* Size of the working memory pool when the run's particle count cannot be read up front, which
   normally means the input is missing or unreadable and the run is about to stop and say so. Large
   enough to reach that message on any machine, and to serve a modest run whose input simply could
   not be inspected early. */
#define ARENA_MEGABYTES_WHEN_INPUT_UNREADABLE 1024

/* Per-family byte counters, updated at each family's own allocation seam. These are
   rank-local running totals of logical (requested) bytes; the report sums them across
   the node. Allocation seams are outside OpenMP-parallel regions, so plain integer
   updates are sufficient. */
static long long g_family_bytes[GIZMO_MEM_NFAMILY] = {0};
static int g_family_neg_warned[GIZMO_MEM_NFAMILY] = {0};
static int g_badid_warned = 0;

/* A bad family id or a negative running total is an instrumentation bug (an alloc
   seam left unaccounted, or a free double-counted): surface it loudly once rather
   than let the ledger report a plausible wrong number. The total is clamped to 0 so
   the printed value is never negative. */
static void mem_ledger_flag_bad_family(int family)
{
    if(!g_badid_warned) {g_badid_warned = 1;
        printf("MEMORY LEDGER WARNING: bad allocation-family id %d (task=%d); update ignored.\n", family, ThisTask);
        fflush(stdout);}
}

static void mem_ledger_clamp_if_negative(int family)
{
    if(g_family_bytes[family] < 0) {
        if(!g_family_neg_warned[family]) {g_family_neg_warned[family] = 1;
            printf("MEMORY LEDGER WARNING: family %d total went negative (%lld B) on task=%d -- freed more than tracked; clamping to 0.\n",
                   family, g_family_bytes[family], ThisTask);
            fflush(stdout);}
        g_family_bytes[family] = 0;
    }
}

void gizmo_mem_account_add(int family, long long delta_bytes)
{
    if(family < 0 || family >= GIZMO_MEM_NFAMILY) {mem_ledger_flag_bad_family(family); return;}
    g_family_bytes[family] += delta_bytes;
    mem_ledger_clamp_if_negative(family);
}

void gizmo_mem_account_set(int family, long long value_bytes)
{
    if(family < 0 || family >= GIZMO_MEM_NFAMILY) {mem_ledger_flag_bad_family(family); return;}
    g_family_bytes[family] = value_bytes;
    mem_ledger_clamp_if_negative(family);
}

/* LET wire transport buffers are transient (allocated during an exchange, freed at
   its end), so they are tracked as a HIGH-WATER rather than a persistent current-byte
   family: grow() raises the running total and the peak; reset() zeroes the running
   total after the whole exchange's buffers are freed; note_failed() records bytes a
   realloc could not satisfy. LET packing is serial per rank, so plain counters suffice. */
static long long g_let_wire_current = 0, g_let_wire_highwater = 0, g_let_wire_failed = 0;

void gizmo_let_wire_grow(long long delta_bytes)
{
    g_let_wire_current += delta_bytes;
    if(g_let_wire_current > g_let_wire_highwater) {g_let_wire_highwater = g_let_wire_current;}
}
void gizmo_let_wire_reset(void)            {g_let_wire_current = 0;}
void gizmo_let_wire_note_failed(long long bytes) {g_let_wire_failed += bytes;}

/* The shared gas neighbour list kept on the heap from the hydro pass to the transport
   sub-steps (core/transport_subcycle.cc) is transient in the same sense: tracked as
   current / high-water bytes, not as a persistent family, plus the size of the last list it
   could not keep (0 when the last one was kept). */
static long long g_kept_list_current = 0, g_kept_list_highwater = 0, g_kept_list_refused = 0;
void gizmo_kept_list_grow(long long delta_bytes)
{
    g_kept_list_current += delta_bytes;
    if(g_kept_list_current < 0) {
        static int warned = 0;
        if(!warned) {warned = 1;
            printf("MEMORY LEDGER WARNING: kept sub-step list total went negative (%lld B) on task=%d -- freed more than tracked; clamping to 0.\n",
                   g_kept_list_current, ThisTask);
            fflush(stdout);}
        g_kept_list_current = 0;
    }
    if(g_kept_list_current > g_kept_list_highwater) {g_kept_list_highwater = g_kept_list_current;}
}
void gizmo_kept_list_note_refused(long long bytes) {g_kept_list_refused = bytes;}

/* Whether every node can hold this many more bytes outside the working pool, for an optional
   allocation whose only fallback is the path the run takes without it. Collective. Each node's
   total must fit in a quarter of the smaller of its physical headroom (MemAvailable), its commit
   headroom (CommitLimit - Committed_AS, where vm.overcommit_memory = 2 enforces strict commit),
   and any cgroup v1/v2 memory limit above this task (with reclaimable inactive file pages counted
   as free). A heap allocation can be granted under overcommit and fail only when its pages are
   touched, so physical and cgroup headrooms always bound it. Unknown memory answers no. */
static int gizmo_csv_has_token(const char *s, size_t len, const char *tok)
{
    const size_t tlen = strlen(tok);
    size_t i = 0;
    while(i < len) {
        size_t j = i;
        while(j < len && s[j] != ',') {j++;}
        if(j - i == tlen && memcmp(s + i, tok, tlen) == 0) {return 1;}
        i = j + 1;
    }
    return 0;
}

static int gizmo_unescape_mountinfo_path(const char *src, char *dst, size_t cap)
{
    size_t out = 0;
    for(size_t i = 0; src[i] != '\0'; ) {
        if(out + 1 >= cap) {return 0;}
        if(src[i] == '\\' && src[i + 1] >= '0' && src[i + 1] <= '7'
           && src[i + 2] >= '0' && src[i + 2] <= '7'
           && src[i + 3] >= '0' && src[i + 3] <= '7') {
            dst[out++] = (char)(((src[i + 1] - '0') << 6) | ((src[i + 2] - '0') << 3) | (src[i + 3] - '0'));
            i += 4;
        } else {
            dst[out++] = src[i++];
        }
    }
    dst[out] = '\0';
    return 1;
}

/* Walk visible cgroup ancestors under one resolved mount point `mp` starting at relative path `rel`.
   Sets `*resolved_out = 1` if at least one ancestor limit file opened cleanly; returns >= 0 if a
   finite limit was found, -1 if every readable ancestor is unbounded, or -2 on truncation/read error. */
static long long gizmo_cgroup_walk_mount(const char *mp, const char *rel_in, int v2, int *resolved_out)
{
    *resolved_out = 0;
    char rel[4096], fpath[4200], line[4096];
    const int rn = snprintf(rel, sizeof(rel), "%s", rel_in);
    if(rn < 0 || (size_t)rn >= sizeof(rel)) {return -2;}
    size_t rlen = (size_t)rn;
    while(rlen > 0 && rel[rlen - 1] == '/') {rel[--rlen] = '\0';}

    long long min_free = -1;
    for(;;) {
        const int fn = snprintf(fpath, sizeof(fpath), "%s%s/%s", mp, rel, v2 ? "memory.max" : "memory.limit_in_bytes");
        if(fn < 0 || (size_t)fn >= sizeof(fpath)) {return -2;}
        errno = 0;
        FILE *fs = fopen(fpath, "r");
        if(fs) {
            *resolved_out = 1;
            double mx = -1.0;
            const int got_mx = (fgets(line, sizeof(line), fs) != NULL) ? 1 : 0;
            fclose(fs);
            if(!got_mx) {return -2;}
            if(strncmp(line, "max", 3) != 0) {
                char *endp = NULL;
                mx = strtod(line, &endp);
                if(endp == line) {return -2;}
            }
            if(mx >= 1e18) {mx = -1.0;}
            if(mx >= 0.0) {
                const int un = snprintf(fpath, sizeof(fpath), "%s%s/%s", mp, rel, v2 ? "memory.current" : "memory.usage_in_bytes");
                if(un < 0 || (size_t)un >= sizeof(fpath)) {return -2;}
                double cur = -1.0, inact = 0.0;
                if((fs = fopen(fpath, "r"))) {
                    if(fgets(line, sizeof(line), fs)) {
                        char *endp = NULL;
                        const double v = strtod(line, &endp);
                        if(endp != line) {cur = v;}
                    }
                    fclose(fs);
                }
                if(cur < 0.0) {return -2;}   /* finite limit exists but usage could not be read */
                const char *ik = v2 ? "inactive_file " : "total_inactive_file ";
                const size_t il = strlen(ik);
                const int sn = snprintf(fpath, sizeof(fpath), "%s%s/memory.stat", mp, rel);
                if(sn > 0 && (size_t)sn < sizeof(fpath) && (fs = fopen(fpath, "r"))) {
                    while(fgets(line, sizeof(line), fs)) {
                        if(strncmp(line, ik, il) == 0) {inact = atof(line + il);}
                    }
                    fclose(fs);
                }
                const double rem = mx - cur + inact;
                const long long rem_ll = (rem <= 0.0) ? 0LL : ((rem >= (double)LLONG_MAX) ? LLONG_MAX : (long long)rem);
                if(min_free < 0 || rem_ll < min_free) {min_free = rem_ll;}
            }
        } else {
            const int open_err = errno;
            if(open_err != ENOENT) {return -2;}   /* unreadable limit (e.g. EACCES) must never fall back to a looser ancestor */
            /* Confirm the cgroup directory itself exists in this mount view before accepting ENOENT
             * on the limit file: if the task's cgroup is missing/masked here, abort this mount
             * unresolved rather than climbing to a looser ancestor or hierarchy root. */
            const int cn = snprintf(fpath, sizeof(fpath), "%s%s/%s", mp, rel, v2 ? "cgroup.procs" : "tasks");
            if(cn < 0 || (size_t)cn >= sizeof(fpath)) {return -2;}
            errno = 0;
            if((fs = fopen(fpath, "r"))) {
                fclose(fs);
                if(v2 && rel[0] == '\0') {*resolved_out = 1;}
            } else {
                const int dir_err = errno;
                if(dir_err != ENOENT) {return -2;}
                *resolved_out = 0;
                return -1;   /* path absent in this mount view -> try other mounts or fail unresolved */
            }
        }
        if(rel[0] == '\0') {break;}
        char *sl = strrchr(rel, '/');
        if(!sl) {rel[0] = '\0';}
        else {*sl = '\0';}
    }
    return min_free;
}

/* Verify that a mounted cgroup root directory is the true host hierarchy root rather than
 * the "/" root of a private cgroup namespace (which could hide tighter ancestor limits). */
static int gizmo_cgroup_mount_is_host_root(const char *mp, int v2)
{
    char fpath[4096];
    struct stat st;
    if(v2) {
        /* Linux cgroup v2 marks cgroup.events CFTYPE_NOT_ON_ROOT (controller-independent):
         * absent (ENOENT) on the true host root, present on every non-root / private-ns root. */
        const int n1 = snprintf(fpath, sizeof(fpath), "%s/cgroup.procs", mp);
        if(n1 < 0 || (size_t)n1 >= sizeof(fpath) || stat(fpath, &st) != 0) {return 0;}
        const int n2 = snprintf(fpath, sizeof(fpath), "%s/cgroup.events", mp);
        if(n2 < 0 || (size_t)n2 >= sizeof(fpath)) {return 0;}
        errno = 0;
        return (stat(fpath, &st) != 0 && errno == ENOENT) ? 1 : 0;
    } else {
        /* Linux cgroup v1 marks release_agent CFTYPE_ONLY_ON_ROOT: present only on the true
         * host hierarchy root, absent on non-root / private-cgroup-namespace roots. */
        const int n1 = snprintf(fpath, sizeof(fpath), "%s/release_agent", mp);
        if(n1 < 0 || (size_t)n1 >= sizeof(fpath)) {return 0;}
        return (stat(fpath, &st) == 0) ? 1 : 0;
    }
}

/* Stack-only (non-throwing) cgroup v1/v2 headroom in bytes along /proc/self/cgroup, matching
   component-aligned mount roots from /proc/self/mountinfo (with octal unescaping). Shared SSOT
   for gizmo_node_physical_headroom_ok() and hbt_node_free_bytes().
   Returns: >= 0 bounded bytes, -1 unbounded / no cgroup controller, -2 lookup/truncation failure. */
long long gizmo_cgroup_headroom_bytes(void)
{
    errno = 0;
    FILE *fs = fopen("/proc/self/cgroup", "r");
    if(!fs) {return (errno == ENOENT) ? -1 : -2;}
    char line[4096], cg1[4096], cg2[4096];
    cg1[0] = '\0'; cg2[0] = '\0';
    int has1 = 0, has2 = 0;
    while(fgets(line, sizeof(line), fs)) {
        if(!strchr(line, '\n') && !feof(fs)) {fclose(fs); return -2;}
        const char *c1 = strchr(line, ':');
        const char *c2 = c1 ? strchr(c1 + 1, ':') : NULL;
        if(!c2) {continue;}
        if(strncmp(line, "0::", 3) == 0) {
            const int n = snprintf(cg2, sizeof(cg2), "%s", c2 + 1);
            if(n < 0 || (size_t)n >= sizeof(cg2)) {fclose(fs); return -2;}
            has2 = 1;
        } else if(gizmo_csv_has_token(c1 + 1, (size_t)(c2 - (c1 + 1)), "memory")) {
            const int n = snprintf(cg1, sizeof(cg1), "%s", c2 + 1);
            if(n < 0 || (size_t)n >= sizeof(cg1)) {fclose(fs); return -2;}
            has1 = 1;
        }
    }
    const int cg_io_err = ferror(fs);
    fclose(fs);
    if(cg_io_err) {return -2;}
    if(!has2 && !has1) {return -1;}

    const int v2 = (has2 && !has1) ? 1 : 0;   /* hybrid hosts: memory controller is in v1 */
    char p[4096];
    const int pn = snprintf(p, sizeof(p), "%s", v2 ? cg2 : cg1);
    if(pn < 0 || (size_t)pn >= sizeof(p)) {return -2;}
    size_t plen = (size_t)pn;
    while(plen > 0 && (p[plen - 1] == '\n' || p[plen - 1] == '\r' || p[plen - 1] == '/')) {p[--plen] = '\0';}

    long long min_free = -1;
    int any_resolved = 0;
    int any_error = 0;

    errno = 0;
    if((fs = fopen("/proc/self/mountinfo", "r"))) {
        char mroot_raw[4096], mp_raw[4096], mroot[4096], mp[4096], sopts[4096];
        char fstype[64], msrc[256], f0[32], f1[32], f2[32];
        while(fgets(line, sizeof(line), fs)) {
            if(!strchr(line, '\n') && !feof(fs)) {
                /* Drain the rest of an overlong mountinfo line; only skip when a complete,
                 * whitespace-terminated filesystem-type token proves it is not the active cgroup mount. */
                int ch;
                while((ch = fgetc(fs)) != '\n' && ch != EOF) {}
                const char *sep_t = strstr(line, " - ");
                if(!sep_t) {
                    any_error = 1;
                } else {
                    char ft_t[64];
                    int nread = 0;
                    const char *after = sep_t + 3;
                    if(sscanf(after, "%63s%n", ft_t, &nread) != 1
                       || (after[nread] != ' ' && after[nread] != '\t')
                       || strcmp(ft_t, v2 ? "cgroup2" : "cgroup") == 0) {
                        any_error = 1;
                    }
                }
                continue;
            }
            const char *sep = strstr(line, " - ");
            if(!sep) {continue;}
            if(sscanf(sep + 3, "%63s %255s %4095s", fstype, msrc, sopts) < 3) {continue;}
            const int match = v2 ? (strcmp(fstype, "cgroup2") == 0)
                                 : (strcmp(fstype, "cgroup") == 0 && gizmo_csv_has_token(sopts, strlen(sopts), "memory"));
            if(!match) {continue;}
            if(sscanf(line, "%31s %31s %31s %4095s %4095s", f0, f1, f2, mroot_raw, mp_raw) != 5) {continue;}
            if(!gizmo_unescape_mountinfo_path(mroot_raw, mroot, sizeof(mroot))
               || !gizmo_unescape_mountinfo_path(mp_raw, mp, sizeof(mp))) {
                any_error = 1;
                continue;
            }
            size_t mrlen = strlen(mroot);
            while(mrlen > 1 && mroot[mrlen - 1] == '/') {mroot[--mrlen] = '\0';}
            size_t mplen = strlen(mp);
            while(mplen > 1 && mp[mplen - 1] == '/') {mp[--mplen] = '\0';}

            const int is_root_mount = (strcmp(mroot, "/") == 0);
            const char *rel = NULL;
            if(is_root_mount) {
                rel = p;
            } else if(strncmp(p, mroot, mrlen) == 0 && (p[mrlen] == '\0' || p[mrlen] == '/')) {
                rel = p + mrlen;
            } else {
                continue;
            }

            int res = 0;
            const long long val = gizmo_cgroup_walk_mount(mp, rel, v2, &res);
            if(val == -2) {any_error = 1;}
            else if(res) {
                if(is_root_mount && gizmo_cgroup_mount_is_host_root(mp, v2)) {any_resolved = 1;}
                if(val >= 0 && (min_free < 0 || val < min_free)) {min_free = val;}
            }
        }
        if(ferror(fs)) {any_error = 1;}
        fclose(fs);
    } else {
        if(errno != ENOENT) {return -2;}
        const char *fallback_mp = v2 ? "/sys/fs/cgroup" : "/sys/fs/cgroup/memory";
        int res = 0;
        const long long val = gizmo_cgroup_walk_mount(fallback_mp, p, v2, &res);
        if(val == -2) {any_error = 1;}
        else if(res && gizmo_cgroup_mount_is_host_root(fallback_mp, v2)) {any_resolved = 1; min_free = val;}
    }

    if(any_error || !any_resolved) {return -2;}
    return min_free;
}

static int gizmo_node_physical_headroom_ok_frac(long long node_bytes, double max_fraction)
{
    if(node_bytes <= 0) {return 1;}
    if(!(max_fraction > 0.0) || max_fraction > 1.0) {return 0;}
    long long avail_kb = 0, commit_headroom_kb = 0;
    int ok = report_node_memory_headroom(&avail_kb, &commit_headroom_kb);
    if(ok) {
        int strict_commit = -1;
        FILE *fd = fopen("/proc/sys/vm/overcommit_memory", "r");
        if(fd) {if(fscanf(fd, "%d", &strict_commit) != 1) {strict_commit = -1;} fclose(fd);}
        if(strict_commit < 0 || strict_commit > 2) {ok = 0;}   /* the policy cannot be read: unknown, so no */
        long long headroom_kb = avail_kb;
        if(strict_commit == 2 && commit_headroom_kb < headroom_kb) {headroom_kb = commit_headroom_kb;}
        long long headroom_bytes = (headroom_kb > 0) ? (1024LL * headroom_kb) : 0LL;
        const long long cg_bytes = gizmo_cgroup_headroom_bytes();
        if(cg_bytes == -2) {ok = 0;}   /* cgroup controller present but unreadable/truncated -> decline safely */
        else if(cg_bytes >= 0 && cg_bytes < headroom_bytes) {headroom_bytes = cg_bytes;}
        ok = ok && (headroom_bytes > 0) && ((double) node_bytes <= max_fraction * (double) headroom_bytes);
    }
    return ok;
}

int gizmo_node_physical_headroom_ok(long long node_bytes)
{
    return gizmo_node_physical_headroom_ok_frac(node_bytes, 0.25);
}

int gizmo_node_headroom_admits_frac(long long bytes_this_rank, double max_fraction)
{
    long long node_bytes = 0;
    MPI_Allreduce(&bytes_this_rank, &node_bytes, 1, MPI_LONG_LONG, MPI_SUM, GizmoNodeComm);
    int ok = gizmo_node_physical_headroom_ok_frac(node_bytes, max_fraction);
    int all_ok = 0;
    MPI_Allreduce(&ok, &all_ok, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    return all_ok;
}

int gizmo_node_headroom_admits(long long bytes_this_rank)
{
    return gizmo_node_headroom_admits_frac(bytes_this_rank, 0.25);
}

/* Whether bytes fit within fraction of this rank's device's free memory: 1 when they do, or when that
   memory is not known (a refused allocation is then the backstop). Advisory -- ranks sharing a device
   can allocate between this and their own use. */
int gizmo_device_has_room(size_t bytes, double fraction)
{
    size_t free_bytes = 0, total_bytes = 0;
    if(!gizmo_gpu_device_memory(&free_bytes, &total_bytes)) {return 1;}
    free_bytes += gizmo_gpu_device_cache_bytes();   /* kept for reuse, returned on demand */
    if((double) bytes <= fraction * (double) free_bytes) {return 1;}
    /* Reclaim any idle retained transport-substep or Mode-A HBM mirror pools before
     * declining so preflight callers (Mode D, cooling, neighbor list, treebuild) never
     * fall back due to idle pools. */
    int trimmed = hydro_substep_dev_pool_trim_if_idle();
    trimmed |= nlr_mode_a_hbm_mirror_trim_if_idle();
    trimmed |= transport_substep_kick_pool_trim_if_idle();
    trimmed |= transport_substep_geom_pool_trim_if_idle();
    trimmed |= gradients_dev_pool_trim_if_idle();
    trimmed |= gpu_let_install_ring_trim_if_idle();
    trimmed |= gpu_ngb_build_scratch_trim_if_idle();
    trimmed |= gpu_gravtree_hbm_trim_if_idle();
    trimmed |= gpu_pm_pool_trim_if_idle();
    trimmed |= star_direct_gravity_gpu_trim_if_idle();
    trimmed |= gpu_domain_trim_if_idle();
    trimmed |= gx_device_receiver_trim_if_idle();
    trimmed |= gx_qbuild_pool_trim_if_idle();
    trimmed |= ghost_device_staging_trim_if_idle();
    if(trimmed) {
        free_bytes = 0; total_bytes = 0;
        if(!gizmo_gpu_device_memory(&free_bytes, &total_bytes)) {return 1;}
        free_bytes += gizmo_gpu_device_cache_bytes();
        return (double) bytes <= fraction * (double) free_bytes;
    }
    return 0;
}

/* Non-trimming headroom query for speculative foreign-node growth during a synchronized
   grow barrier: checks BOTH device free HBM (without evicting idle transport/corridor pools)
   AND node-level host physical/strict-overcommit RAM scaled by ranks on this node so
   concurrent grows on a node cannot induce host or device OOM. */
int gizmo_tree_speculative_grow_fits(size_t host_bytes, size_t dev_bytes)
{
    if(dev_bytes > 0) {
        size_t free_bytes = 0, total_bytes = 0;
        if(gizmo_gpu_device_memory(&free_bytes, &total_bytes)) {
            if((double) dev_bytes > 0.50 * (double) free_bytes) {return 0;}
        }
    }
    if(host_bytes > 0) {
        const long long n_ranks_node = (GizmoRanksThisNode > 0) ? (long long) GizmoRanksThisNode : 1LL;
        if(host_bytes > (size_t)(LLONG_MAX / n_ranks_node)) {return 0;}
        const long long node_bytes = (long long) host_bytes * n_ranks_node;
        if(!gizmo_node_physical_headroom_ok(node_bytes)) {return 0;}
    }
    return 1;
}

/* Per-process virtual and resident size from /proc/self/status (Linux; 0 elsewhere).
   VIRTUAL/committed (VmSize) is what mmap reserved -- the quantity strict-overcommit
   nodes (Frontera) fail on -- and can far exceed RESIDENT (VmRSS), the pages actually
   touched. The family counters above are LOGICAL requested bytes; these two are the
   commit/physical categories the Base-reserved-vs-used divergence lives in. */
static void read_self_vm_kb(long long *vmsize_kb, long long *vmrss_kb)
{
    *vmsize_kb = 0; *vmrss_kb = 0;
    FILE *fd = fopen("/proc/self/status", "r");
    if(!fd) {return;}
    char buf[256];
    while(fgets(buf, sizeof(buf), fd)) {
        if(strncmp(buf, "VmSize:", 7) == 0) {*vmsize_kb = atoll(buf + 7);}
        else if(strncmp(buf, "VmRSS:", 6) == 0) {*vmrss_kb = atoll(buf + 6);}
    }
    fclose(fd);
}

/* Shared body. This is an extra-run-info diagnostic: without OUTPUT_ADDITIONAL_RUNINFO it does
   nothing at all -- no collectives, no output, no cost -- so a production run never pays for it
   and never has its stdout diluted by it.

   With the flag on, the node-scoped reduces are collective and ALWAYS run on every rank (safe
   only at symmetric all-rank call points); when `always` is 0 the report is emitted only if some
   node's memory footprint has grown since the last one, so a per-domain-decomposition call does
   not spam. Growth is decided AFTER the reduce -- never gate the collective itself.

   ONE report is emitted per call, describing the node using the most memory, because node memory
   is the binding pool and the worst node is the one that decides whether the run fits. Every node
   lead still tracks its own history so the growth test stays per-node; the spread across nodes
   rides the header rather than costing a block each.

   Reading the figures: every high-water is the SUM of per-rank peaks, so it is a conservative
   upper bound rather than a time-coincident node peak. The pool figures are logical requested
   bytes; "commit" is what the OS sees. "kokkos" is a SUPERSET of the pools -- never add it to
   them; its residual against them is neighbour/ghost/scratch plus Kokkos internal caching. */
static void report_memory_ledger_impl(const char *when, int always)
{
#ifndef OUTPUT_ADDITIONAL_RUNINFO
    (void) when; (void) always;
#else
    gizmo_node_comm_init();

    /* Base arena: size reserved per task vs. the central allocator's high-water use. */
    double base_reserved_mb  = (double) All.WorkingMemoryPoolSize;
    double base_highwater_mb = HighMarkBytes / (1024.0 * 1024.0);

    /* Sum the Base arena high-water and the per-family byte counters across the tasks
       sharing this node. Collective on GizmoNodeComm: every task must call
       report_memory_ledger(). */
    double node_base_highwater_mb = 0.0;
    MPI_Reduce(&base_highwater_mb, &node_base_highwater_mb, 1, MPI_DOUBLE, MPI_SUM, 0, GizmoNodeComm);
    long long node_family_bytes[GIZMO_MEM_NFAMILY];
    MPI_Reduce(g_family_bytes, node_family_bytes, GIZMO_MEM_NFAMILY, MPI_LONG_LONG, MPI_SUM, 0, GizmoNodeComm);

    /* Kokkos allocation telemetry: a SUPERSET of the UVM families above (all
       Kokkos-managed memory), reported separately -- never summed with the families. */
    long long kok_cur = gizmo_kokkos_mem_current_bytes(), kok_hw = gizmo_kokkos_mem_highwater_bytes();
    long long node_kok_cur = 0, node_kok_hw = 0;
    MPI_Reduce(&kok_cur, &node_kok_cur, 1, MPI_LONG_LONG, MPI_SUM, 0, GizmoNodeComm);
    MPI_Reduce(&kok_hw,  &node_kok_hw,  1, MPI_LONG_LONG, MPI_SUM, 0, GizmoNodeComm);

    /* LET wire transient buffers: report the high-water (and failed bytes). */
    long long let_in[6] = {g_let_wire_highwater, g_let_wire_current, g_let_wire_failed,
                           g_kept_list_highwater, g_kept_list_current, g_kept_list_refused}, node_let[6] = {0, 0, 0, 0, 0, 0};
    MPI_Reduce(let_in, node_let, 6, MPI_LONG_LONG, MPI_SUM, 0, GizmoNodeComm);

    /* Label-classified Kokkos buckets (current, bucket x space) -> node sums, so the
       "Kokkos observed" superset is decomposed into SoA / tree / tree-build scratch /
       moment scratch / NGL / unclassified, split by memory-space class. */
    const int NCELL = GIZMO_KOKCELL_COUNT;
    long long bkt_cur[NCELL], bkt_hw[NCELL], node_bkt[NCELL], node_bkt_hw[NCELL];
    gizmo_kokkos_mem_buckets(bkt_cur, bkt_hw);
    MPI_Reduce(bkt_cur, node_bkt, NCELL, MPI_LONG_LONG, MPI_SUM, 0, GizmoNodeComm);
    MPI_Reduce(bkt_hw, node_bkt_hw, NCELL, MPI_LONG_LONG, MPI_SUM, 0, GizmoNodeComm);   /* summed rank peaks: transient buckets read 0 when current */

    /* Tree byte breakdown (local vs foreign-LET vs aux) + foreign capacity/used-HW/floor.
       MB totals sum over the node; the node-count fields take the per-rank MAX (the
       biggest single rank -- the one that trips force_treeallocate first). */
    double tb_local = 0, tb_foreign = 0, tb_aux = 0;
    long long tb_falloc = 0, tb_fused = 0, tb_ffloor = 0, tb_fceil = 0;
    gizmo_tree_mem_breakdown(&tb_local, &tb_foreign, &tb_aux, &tb_falloc, &tb_fused, &tb_ffloor, &tb_fceil);
    double tb_mb_in[3] = {tb_local, tb_foreign, tb_aux}, node_tb_mb[3] = {0, 0, 0};
    long long tb_n_in[4] = {tb_falloc, tb_fused, tb_ffloor, tb_fceil}, node_tb_n[4] = {0, 0, 0, 0};
    MPI_Reduce(tb_mb_in, node_tb_mb, 3, MPI_DOUBLE,   MPI_SUM, 0, GizmoNodeComm);
    MPI_Reduce(tb_n_in,  node_tb_n,  4, MPI_LONG_LONG, MPI_MAX, 0, GizmoNodeComm);
    /* Rank-PAIRED foreign-LET stat: find the node-comm rank with the peak foreign
       used high-water, then read THAT rank's capacity+floor -- so slack is a single
       coherent rank, not node-max-capacity vs node-max-used mixed across ranks. */
    struct { double val; int rank; } fu_in = {(double) tb_fused, GizmoNodeRankOfTask}, fu_out = {0, 0};
    MPI_Allreduce(&fu_in, &fu_out, 1, MPI_DOUBLE_INT, MPI_MAXLOC, GizmoNodeComm);
    long long wf_mask[2] = { (GizmoNodeRankOfTask == fu_out.rank) ? tb_falloc : -1LL,
                             (GizmoNodeRankOfTask == fu_out.rank) ? tb_ffloor : -1LL };
    long long wf_pair[2] = {0, 0};
    MPI_Reduce(wf_mask, wf_pair, 2, MPI_LONG_LONG, MPI_MAX, 0, GizmoNodeComm);
    long long wf_used = (long long) fu_out.val;   /* the peak rank's used high-water */

    /* Byte categories: per-process VIRTUAL/committed and RESIDENT, summed over the node,
       so the commit-vs-physical gap (e.g. Base reserved 56 GB / resident 33 GB) is visible. */
    long long self_vmsize_kb = 0, self_vmrss_kb = 0;
    read_self_vm_kb(&self_vmsize_kb, &self_vmrss_kb);
    long long vm_in[2] = {self_vmsize_kb, self_vmrss_kb}, node_vm[2] = {0, 0};
    MPI_Reduce(vm_in, node_vm, 2, MPI_LONG_LONG, MPI_SUM, 0, GizmoNodeComm);

    /* Growth test, evaluated by every node lead on its OWN node so the history stays continuous
       whichever node ends up being the one reported. Each DISTINCT pool is tracked separately and
       any >10% rise counts: a single summed metric would hide growth in a small pool (the
       transient LET-wire buffers) behind a large one (Base arena / Kokkos). */
    int grew_local = 0;
    double node_resident_mb = 0.0;
    if(GizmoNodeRankOfTask == 0)
    {
        static double last_base = -1.0, last_mid = -1.0, last_let = -1.0;
        double base_m = node_base_highwater_mb;
        double mid_m  = (gizmo_kokkos_mem_available()
                         ? node_kok_hw / (1024.0 * 1024.0)
                         : (double)(node_family_bytes[GIZMO_MEM_PARTICLE_SOA]
                                    + node_family_bytes[GIZMO_MEM_TREE_NODES]
                                    + node_family_bytes[GIZMO_MEM_STL_TIMEBIN]
                                    + node_family_bytes[GIZMO_MEM_PINNED_HOST]) / (1024.0 * 1024.0));
        double let_m  = node_let[0] / (1024.0 * 1024.0);
        grew_local = (last_base < 0.0) || (base_m > 1.1 * last_base)
                     || (mid_m > 1.1 * last_mid) || (let_m > 1.1 * last_let);
        last_base = base_m; last_mid = mid_m; last_let = let_m;
        node_resident_mb = node_vm[1] / 1024.0;
    }

    /* Pick the node to report: the one holding the most resident memory, since node memory is the
       binding pool and the worst node decides whether the run fits. ONE all-rank reduce, which
       also carries that node's resident total back, so nothing else has to be gathered -- the node
       COUNT is already cached by gizmo_node_comm_init, and whether to report at all is decided by
       the chosen node from its own history (every lead updates that history on every call, so
       whichever one wins holds a current one). Non-leads sit it out with a sentinel.

       A consequence worth knowing: growth on a node that is NOT the busiest passes unreported, since
       the busiest node's own history is what decides. That is deliberate -- the busiest node is the
       one that decides whether the run fits -- but if a reason ever appears to want "report whenever
       ANY node grows, showing the busiest one that did", it costs nothing and needs no extra reduce:
       have a lead enter the selection only when it has something to say,
           sel_in.val = (GizmoNodeRankOfTask == 0 && (always || grew_local)) ? node_resident_mb : -1.0;
       and then report on a winner that actually entered,
           if(ThisTask == sel_out.rank && sel_out.val >= 0.0)
       so that a round where nobody grew elects nobody. */
    struct { double val; int rank; } sel_in, sel_out;
    sel_in.val  = (GizmoNodeRankOfTask == 0) ? node_resident_mb : -1.0;
    sel_in.rank = ThisTask;
    MPI_Allreduce(&sel_in, &sel_out, 1, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM_WORLD);

    if(ThisTask == sel_out.rank && (always || grew_local))
    {

        /* Node physical memory from /proc/meminfo. Absent on platforms without it
           (e.g. macOS); report "unavailable" rather than a misleading 0. */
        long long mem_total_kb = 0, committed_kb = 0, swaptot_kb = 0, swapfree_kb = 0;
        (void) report_comittable_memory(&mem_total_kb, &committed_kb, &swaptot_kb, &swapfree_kb);
        char node_phys[32];
        if(mem_total_kb > 0) {snprintf(node_phys, sizeof(node_phys), "%.1f MB", mem_total_kb / 1024.0);}
        else {snprintf(node_phys, sizeof(node_phys), "unavailable");}

        /* Base reservation accumulates per rank on the node -- WorkingMemoryPoolSize is the same
           on every rank, so the node total is simply the per-rank size times the count. */
        double node_base_reserved_mb = base_reserved_mb * GizmoRanksThisNode;

        /* Build the whole report into one buffer and emit it with a single write so it cannot
           interleave with other output. Figures are node totals in MB unless labelled otherwise.
           What each pool IS belongs in this file's comments, not in prose reprinted every time. */
        char buf[4096];
        int n = 0;
        n += snprintf(buf + n, (n < (int) sizeof(buf)) ? sizeof(buf) - n : 0,
                      "MEMORY LEDGER [%s] busiest of %d nodes (task=%d, %d ranks/node, physical %s)\n"
                      "  pools: base %.0f res / %.0f hw | SoA %.0f | tree %.0f | timebin %.0f | pinned %.0f |"
                      " LET-wire hw %.0f (cur %.0f, fail %.0f) | sub-step list kept hw %.0f (cur %.0f, last refused %.0f)\n",
                      when, GizmoNodeCount, ThisTask, GizmoRanksThisNode, node_phys,
                      node_base_reserved_mb, node_base_highwater_mb,
                      node_family_bytes[GIZMO_MEM_PARTICLE_SOA] / (1024.0 * 1024.0),
                      node_family_bytes[GIZMO_MEM_TREE_NODES] / (1024.0 * 1024.0),
                      node_family_bytes[GIZMO_MEM_STL_TIMEBIN] / (1024.0 * 1024.0),
                      node_family_bytes[GIZMO_MEM_PINNED_HOST] / (1024.0 * 1024.0),
                      node_let[0] / (1024.0 * 1024.0), node_let[1] / (1024.0 * 1024.0), node_let[2] / (1024.0 * 1024.0),
                      node_let[3] / (1024.0 * 1024.0), node_let[4] / (1024.0 * 1024.0), node_let[5] / (1024.0 * 1024.0));
#if defined(GALSF_RESOLVEDISM_RECORDS) || defined(GALSF_RESOLVEDISM_STELLAR_TABLES)
        n += snprintf(buf + n, (n < (int) sizeof(buf)) ? sizeof(buf) - n : 0, "  single stars: %.3f\n",
                      node_family_bytes[GIZMO_MEM_SINGLE_STARS] / (1024.0 * 1024.0));
#endif
        /* Tree-node breakdown: split the "Tree nodes" total into local vs foreign-LET vs
           Father/Nextnode aux, and report the foreign storage that exists vs the since-start
           used high-water (rank-max). "used" is NOT current-at-print: force_treeallocate resets
           Numforeignnodes=0 before a controlled-stop ledger, so current would read 0.
           "index ceiling" is the range the storage sits in, not memory: it buys only its
           Nextnode ints, already inside the aux term. Allocated far below it is the design
           working, not a shortfall. */
        /* Tree detail: the node MB split, then the per-rank-max foreign-node counts. The counts are
           what force_treeallocate and the LET grow act on; "used" is the since-start high-water,
           because force_treeallocate resets the live count before a controlled-stop report. The
           index ceiling is range, not memory (it buys only its Nextnode ints, already in aux), so
           allocated sitting far below it is the sizing working rather than a shortfall. */
        n += snprintf(buf + n, (n < (int) sizeof(buf)) ? sizeof(buf) - n : 0,
                      "  tree: local %.0f | foreign-LET %.0f | aux %.0f;  foreign nodes rank-max:"
                      " alloc %lld used-hw %lld floor %lld ceiling %lld",
                      node_tb_mb[0], node_tb_mb[1], node_tb_mb[2], node_tb_n[0], node_tb_n[1], node_tb_n[2], node_tb_n[3]);
        if(wf_used > 0)
            n += snprintf(buf + n, (n < (int) sizeof(buf)) ? sizeof(buf) - n : 0,
                          "  [peak-used rank: alloc %lld used %lld, alloc/used %.2f]",
                          wf_pair[0], wf_used, (double) wf_pair[0] / (double) wf_used);
        n += snprintf(buf + n, (n < (int) sizeof(buf)) ? sizeof(buf) - n : 0, "\n");
        /* The pool figures above are LOGICAL requested bytes; these are what the OS sees, which is
           where the reserved-vs-touched gap shows up. */
        if(node_vm[0] > 0 || node_vm[1] > 0)
            n += snprintf(buf + n, (n < (int) sizeof(buf)) ? sizeof(buf) - n : 0,
                          "  commit: virtual %.0f | summed-rank-RSS %.0f (shared pages counted per mapping rank) | Committed_AS %.0f of %.0f physical\n",
                          node_vm[0] / 1024.0, node_vm[1] / 1024.0, committed_kb / 1024.0, mem_total_kb / 1024.0);
        /* Kokkos observed is a SUPERSET of the pools above and is never summed with them; the
           residual against them is neighbour/ghost/scratch plus Kokkos internal caching. */
        if(!gizmo_kokkos_mem_available())
            n += snprintf(buf + n, (n < (int) sizeof(buf)) ? sizeof(buf) - n : 0,
                          "  kokkos: unavailable (callback API not compiled on this backend)\n");
        if(gizmo_kokkos_mem_available()) {
            /* Per-bucket totals (sum over space class) and per-space totals (sum over
               buckets) from the classified node array. */
            double bkt_mb[GIZMO_KOKBUCKET_COUNT] = {0}, bkt_hw_mb[GIZMO_KOKBUCKET_COUNT] = {0}, spc_mb[GIZMO_KOKSPACE_COUNT] = {0};
            for(int b = 0; b < GIZMO_KOKBUCKET_COUNT; b++)
                for(int s = 0; s < GIZMO_KOKSPACE_COUNT; s++) {
                    double mb = node_bkt[b * GIZMO_KOKSPACE_COUNT + s] / (1024.0 * 1024.0);
                    bkt_mb[b] += mb; spc_mb[s] += mb;
                    bkt_hw_mb[b] += node_bkt_hw[b * GIZMO_KOKSPACE_COUNT + s] / (1024.0 * 1024.0);
                }
            n += snprintf(buf + n, (n < (int) sizeof(buf)) ? sizeof(buf) - n : 0,
                          "  kokkos %.0f cur / %.0f hw: SoA %.0f tree-AoS %.0f tree-SoA %.0f walk %.0f runner %.0f sidecar %.0f"
                          " tscratch-b %.0f tscratch-m %.0f ngl-sidx %.0f ngl-pairs %.0f ngl-packet %.0f (peak %.0f) ngl-moded %.0f (peak %.0f) ngl-other %.0f"
                          " mg-graph %.0f (peak %.0f) mg-insert %.0f (peak %.0f; HYPRE's own memory is not observed) dev-cache %.0f (peak %.0f)"
                          " unclass %.0f\n",
                          node_kok_cur / (1024.0 * 1024.0), node_kok_hw / (1024.0 * 1024.0),
                          bkt_mb[GIZMO_KOKBUCKET_PARTICLE_SOA], bkt_mb[GIZMO_KOKBUCKET_TREE_ARRAYS],
                          bkt_mb[GIZMO_KOKBUCKET_GRAVITY_TREE_SOA], bkt_mb[GIZMO_KOKBUCKET_GRAVITY_WALK],
                          bkt_mb[GIZMO_KOKBUCKET_MODEA_RUNNER], bkt_mb[GIZMO_KOKBUCKET_FINE_SIDECAR],
                          bkt_mb[GIZMO_KOKBUCKET_TREESCRATCH_BUILD], bkt_mb[GIZMO_KOKBUCKET_TREESCRATCH_MOMENT],
                          bkt_mb[GIZMO_KOKBUCKET_NGL_SIDX], bkt_mb[GIZMO_KOKBUCKET_NGL_PAIRS],
                          bkt_mb[GIZMO_KOKBUCKET_NGL_PACKET], bkt_hw_mb[GIZMO_KOKBUCKET_NGL_PACKET],
                          bkt_mb[GIZMO_KOKBUCKET_NGL_MODE_D_CALL], bkt_hw_mb[GIZMO_KOKBUCKET_NGL_MODE_D_CALL],
                          bkt_mb[GIZMO_KOKBUCKET_NGL],
                          bkt_mb[GIZMO_KOKBUCKET_MG_GRAPH], bkt_hw_mb[GIZMO_KOKBUCKET_MG_GRAPH],
                          bkt_mb[GIZMO_KOKBUCKET_MG_INSERT], bkt_hw_mb[GIZMO_KOKBUCKET_MG_INSERT],
                          bkt_mb[GIZMO_KOKBUCKET_DEVICE_CACHE], bkt_hw_mb[GIZMO_KOKBUCKET_DEVICE_CACHE],
                          bkt_mb[GIZMO_KOKBUCKET_UNCLASSIFIED]);
            /* Space split only when more than one space class is nonzero (on a CPU/OpenMP
               backend everything is host/shared, so this line is suppressed). */
            int nspace_nz = 0;
            for(int s = 0; s < GIZMO_KOKSPACE_COUNT; s++) if(spc_mb[s] > 0.0) nspace_nz++;
            if(nspace_nz > 1)
                n += snprintf(buf + n, (n < (int) sizeof(buf)) ? sizeof(buf) - n : 0,
                              "  by space: host %.0f | shared/UVM %.0f | device %.0f | unknown %.0f\n",
                              spc_mb[GIZMO_KOKSPACE_HOST], spc_mb[GIZMO_KOKSPACE_SHARED],
                              spc_mb[GIZMO_KOKSPACE_DEVICE], spc_mb[GIZMO_KOKSPACE_UNKNOWN]);
            const char *unk = gizmo_kokkos_mem_unknown_space_name();
            if(unk)
                (void) snprintf(buf + n, (n < (int) sizeof(buf)) ? sizeof(buf) - n : 0,
                                "  unrecognized Kokkos space '%s' -> counted as unknown\n", unk);
        }
        fputs(buf, stdout);
        fflush(stdout);
    }
#endif
}

/* Always print (sparse, high-value call points: startup, controlled stop). */
void report_memory_ledger(const char *when) {report_memory_ledger_impl(when, 1);}

/* Print only on memory growth. For collective points reached every so often (domain
   decomposition) where an unconditional print would be too chatty. */
void report_memory_ledger_on_growth(const char *when) {report_memory_ledger_impl(when, 0);}

/* How large a chunk to send particle data in, when the parameter file does not say.

   Everything that ships data between tasks in pieces -- reading and writing snapshots, handing
   particles over during a decomposition, and the request-driven neighbour loops -- works through
   as many passes as the chunk size requires. The bytes moved are the same either way, so the
   chunk only has to be big enough that the per-pass costs stop mattering, which a hundred
   megabytes has been on every run to date.

   The one thing that can change that is running a neighbour loop in the request-driven mode with
   far more active particles than it is allowed today. That mode sends a query and receives a
   reply per active particle per neighbouring rank, and the count below is what the heaviest loop
   costs, measured on a full-size galaxy run: about 2.3 kB per query-and-reply pair and about four
   and a half pairs per active particle. So if a run raises the limit on how many active particles
   may take that path, the chunk is raised with it -- enough for a couple of passes -- rather than
   leaving it to discover the cost as a great many of them. Below roughly twenty thousand active
   particles per task this makes no difference and the long-standing size is used.

   Both limits have to be raised for that path to widen, since a loop takes it only when the total
   active count and the largest single task's are each under their own limit. The smaller of the
   two is therefore what a task can actually be asked to carry, and either one left alone keeps the
   run where it is today. The result is held to a ceiling as well: past it the loop simply takes
   more passes, which costs little, whereas a chunk sized for an enormous limit would be a
   correspondingly enormous block to find room for -- and a run that wants one can say so. */
double comm_chunk_megabytes_default(void)
{
    const double customary_megabytes = 100.0;
    const double most_worth_taking   = 400.0;     /* the largest that has ever been worth having */
    const double bytes_per_active    = 10400.0;   /* see above; the heaviest loop, measured */
    const double passes_to_aim_for   = 2.0;

    /* A limit left unset carries whatever each loop was built with, which is small; the run is
       then where it has always been and there is nothing to raise.

       "Unset" is deliberately read as ANY value that is not a positive count, not as the -1 the
       parameter reader writes for a missing tag.  That is what makes this independent of when it
       is called: the reader marks a missing limit in a later pass than the one that asks for this
       size, so at that moment a missing limit is still zero.  Zero is also what a user writes to
       turn Mode B off outright, and all three want the same answer -- there is no widening to do
       -- so they share the one branch.  A limit that ever gained a positive "unset" marker would
       break that, and this is the line to fix if it does. */
    const int limit_total   = All.NeighborLoopModeBThresholdSum;
    const int limit_largest = All.NeighborLoopModeBThresholdMax;
    if(limit_total <= 0 || limit_largest <= 0) {return customary_megabytes;}

    const double per_task = (limit_total < limit_largest) ? (double) limit_total
                                                          : (double) limit_largest;
    double raised = (per_task * bytes_per_active / passes_to_aim_for) / (1024.0 * 1024.0);
    if(raised > most_worth_taking) {raised = most_worth_taking;}
    return (raised > customary_megabytes) ? raised : customary_megabytes;
}

/* The communication chunk in bytes.  CommChunkSize is a floating-point number of megabytes and is not always a whole
   one (the default above is not), so the conversion is done in floating point; truncating it to whole megabytes first
   turns 0.5 into 0.  Every byte conversion of the parameter goes through here. */
size_t comm_chunk_bytes(void)
{
    const double bytes = All.CommChunkSize * 1024.0 * 1024.0;
    const double largest = (double) ((size_t) 1 << 60);   /* far past any message, and leaves room to multiply */
    if(!(bytes >= 1.0)) {return 1;}
    return (bytes > largest) ? ((size_t) 1 << 60) : (size_t) bytes;
}

/* How big to make the memory arena when the parameter file does not say. Called once, before the
   arena is created, which is the only moment early enough: the arena is the first thing built and
   everything else is allocated out of it.

   This is a sensible default, not a guarantee. The arena holds working space, not the run's bulk
   storage -- particles, cells and tree nodes live outside it and size themselves -- and most of
   what is left adapts to whatever the arena turns out to be. The transport of tree nodes between
   ranks, and the handing of particles from rank to rank during a decomposition, both work through
   as many rounds as it takes and simply use shorter rounds when there is less room. For those,
   more arena buys speed, not correctness, and sizing the arena to the largest they could ever want
   would reserve enormous amounts of memory on every node to avoid a few extra rounds -- which is
   the very thing the round-based transport was written to avoid.

   So only what genuinely has to fit is counted. Anything that adapts gets a fixed allowance to
   work in, and anything that is both rare and enormous -- group finding, a chemistry step in which
   every cell is active -- is left out entirely: if such a run does not fit it stops cleanly and
   says so, and the parameter file is there to give it more.

   Returns megabytes, matching the units the arena and the parameter file use. */
static int arena_megabytes_from_tenants(long long total_particles, const char **largest_tenant)
{
    /* What a rank may be asked to hold. The same expression the particle storage itself uses, so
       the working space that scales with it is sized against the same number. */
    long long maxpart = (long long) (All.PartAllocFactor * ((double) total_particles / (double) NTask));
    if(maxpart < 1) {maxpart = 1;}

    /* Held from setup until the run ends, so it sits underneath everything below. */
    long long always_held = 0;

    /* The largest that any one thing which must fit whole ever gets. These do not overlap: each is
       taken and given back before the next begins. */
    long long must_fit = 0;
    const char *largest = "nothing that has to fit whole";

#ifdef PMGRID
    {
        /* The long-range mesh. Its grids and per-particle working space are taken in one piece and
           there is no smaller way to do it, so the whole of it has to fit. */
        size_t mesh_always = 0, mesh_per_force = 0;
        long_range_estimated_arena_bytes(maxpart, &mesh_always, &mesh_per_force);
        always_held += (long long) mesh_always;
        if((long long) mesh_per_force > must_fit) {must_fit = (long long) mesh_per_force; largest = "the long-range mesh";}
    }
#endif

    /* A step: the communication buffer, the gravity walk's record of anything the local tree
       could not supply, and a per-particle array or two. The buffer belongs to reading and
       writing files and so is never held at the same time as the walk's tables, but the tables
       are small enough now that counting both costs nothing and saves an argument.

       Note that the communication buffer is usually the largest of these, so asking for a bigger
       one enlarges the pool by rather more than the buffer itself -- it is a size the run must
       find room for whole, and the quarter added at the end applies to it too. That is a real
       coupling between a communication setting and the run's memory footprint, and the report at
       the end of this file names whichever tenant set the figure so it is visible rather than
       surprising. */
    long long step = (long long) comm_chunk_bytes()
                   + (long long) GRAVITY_LET_DETECTOR_ENTRIES
                     * (long long) (sizeof(struct data_index) + sizeof(struct data_nodelist))
                   + maxpart * (long long) (2 * sizeof(MyFloat));
    if(step > must_fit) {must_fit = step; largest = "a step, mostly its communication buffer";}

    /* Sorting particles into their new owners: a key and a sort record for each, two cost arrays,
       and per-rank bookkeeping. The buffers that then carry them across are not counted here --
       those are sized from whatever the arena has free and take more rounds when it is less. */
    long long decomposition = maxpart * (long long) (sizeof(peanokey)
                                                     + sizeof(peanokey) + sizeof(int)
                                                     + 2 * sizeof(float))
                            + 16LL * (long long) NTask * (long long) sizeof(long long);
    if(decomposition > must_fit) {must_fit = decomposition; largest = "sorting particles into their new owners";}

#if defined(FOF)
    /* Finding groups, where that is compiled in. Half a dozen lists the length of the particle
       count are held together while groups are assembled, and there is no smaller way to do it.
       Modest per particle, and only present in runs that look for groups at all. */
    long long group_finding = maxpart * (long long) (3 * sizeof(MyIDType) + 10 * sizeof(int));
    if(group_finding > must_fit) {must_fit = group_finding; largest = "finding groups";}
#endif

    /* Room for everything that works in rounds, so that it can use long ones. This is the whole
       performance side of the number: more would mean fewer rounds, less would mean more of them,
       and neither is a question of the run working.

       What these transports carry grows with the particles a rank holds -- the tree nodes it ships,
       the particles a decomposition hands over, the ghosts its neighbours ask for -- so the room to
       work in is counted per particle rather than fixed. A fixed figure is generous on a small run
       and cramped on a large one, which is the wrong way round: it was 512 MB, and a large run's
       ghost exchange alone wanted twice that for one step, so it paid in rounds on exactly the runs
       that could least afford them. The floor keeps small runs where they were. */
    long long room_to_work_in = maxpart * 512LL;
    if(room_to_work_in < 512LL * 1024 * 1024) {room_to_work_in = 512LL * 1024 * 1024;}

    /* And a margin for the many small things not worth naming. */
    long long total = always_held + must_fit + room_to_work_in;
    total += total / 4;

    if(largest_tenant) {*largest_tenant = largest;}

    long long mb = total / (1024 * 1024);
    if(mb < 256) {mb = 256;}   /* never so small that ordinary working space cannot be served */

    return (int) ((mb > (long long) INT_MAX) ? (long long) INT_MAX : mb);
}


/* Set the arena size for this run, unless the user asked for a specific one.

   A value in the parameter file is taken as given: it is how an expert overrides this, and how a
   run that has been tuned by hand keeps its tuning. Otherwise the size comes from the tenants,
   which needs the particle count, and the only place to get it this early is the header of the
   file the run is about to read. If that cannot be read -- the file is missing, or a restart set
   is incomplete -- nothing is reported here, because the reader will report it properly a moment
   later; a conservative size is used so that the run gets far enough to do so. */
void gizmo_size_memory_arena(void)
{
    long long total_particles = -1;
    int user_asked = (All.WorkingMemoryPoolSize > 0);

    if(user_asked)
    {
        if(ThisTask == 0)
        {
            printf("Memory: using the requested %d MB per task for the working memory pool.\n",
                   All.WorkingMemoryPoolSize);
            fflush(stdout);
        }
    }
    else
    {
        if(RestartFlag == 1)
        {
            total_particles = peek_total_particles_in_restart();
        }
        else
        {
            char fname[MAX_PATH_BUFFERSIZE_TOUSE];
            input_source_filename(fname, MAX_PATH_BUFFERSIZE_TOUSE);
            total_particles = peek_total_particles_in_input(fname);
        }

        if(total_particles > 0)
        {
            const char *largest_tenant = NULL;
            All.WorkingMemoryPoolSize = arena_megabytes_from_tenants(total_particles, &largest_tenant);
            if(ThisTask == 0)
            {
                printf("Memory: sized the working memory pool at %d MB per task, for %lld particles "
                       "over %d tasks; the largest thing that has to fit whole is %s.\n",
                       All.WorkingMemoryPoolSize, total_particles, NTask, largest_tenant);
                fflush(stdout);
            }
        }
        else
        {
            All.WorkingMemoryPoolSize = ARENA_MEGABYTES_WHEN_INPUT_UNREADABLE;
            if(ThisTask == 0)
            {
                printf("Memory: could not read the particle count from the input, so the working "
                       "memory pool is set to %d MB per task. If the input is missing or unreadable "
                       "the message about that follows shortly.\n", All.WorkingMemoryPoolSize);
                fflush(stdout);
            }
        }
    }

    /* Whatever the size came from, hold it against what this machine can actually give a task,
       found by asking the system how much it can allocate and dividing it among the tasks sharing
       a node. This is the only place that comparison is made, for a size from either source.

       A size the code chose itself is brought down to what the machine can back, and says so: the
       pool is working space that adapts to how much of it there is, so a smaller one costs extra
       rounds rather than correctness, whereas reserving more than the node has invites the run to
       be killed partway through with nothing to explain it. A size the user asked for is never
       overridden -- it is their machine and their judgement -- but it is still reported. */
    {
        double safe_per_task = mpi_report_comittable_memory(0, 0);
        if(safe_per_task > 0 && (double) All.WorkingMemoryPoolSize > safe_per_task)
        {
            if(user_asked)
            {
                if(ThisTask == 0)
                {
                    printf("WARNING: the requested working memory pool (%d MB per task) is larger "
                           "than this machine can safely give each task (%g MB). The run may still "
                           "work, but it will fail if enough tasks on a node use their full share "
                           "at once. Lower Working_Mem_Pool_Per_Task_in_MB, or run fewer tasks per "
                           "node.\n", All.WorkingMemoryPoolSize, safe_per_task);
                    fflush(stdout);
                }
            }
            else
            {
                int wanted = All.WorkingMemoryPoolSize;
                /* Not the whole share: the particle arrays and the tree are allocated OUTSIDE this
                   pool, so handing it everything a task has leaves them nothing and the rank is
                   killed rather than stopped.  Leave a fraction of the share for them and for the
                   system, as the advice this replaced did. */
                All.WorkingMemoryPoolSize = (int) (ARENA_SHARE_OF_TASK_MEMORY * safe_per_task);
                if(ThisTask == 0)
                {
                    printf("Memory: this run would have taken %d MB per task for its working "
                           "memory pool, which is more than this machine can safely give each task "
                           "(%g MB), so it is using %d MB instead. If it then stops for lack of "
                           "working memory, run fewer tasks per node or more nodes, or set "
                           "Working_Mem_Pool_Per_Task_in_MB explicitly.\n",
                           wanted, safe_per_task, All.WorkingMemoryPoolSize);
                    fflush(stdout);
                }
            }
        }
    }
}


/* Startup persistent-memory preflight -- a user-info aid, run before the big allocations.
   Projects the per-node reserve that is fixed once the run starts -- the Base arena, the
   particle and cell storage, and the gravity tree with the node mirror the walk reads -- and
   compares it to detected node memory. If the projection PROVABLY exceeds node memory the run
   cannot load, so it requests a graceful controlled-stop and prints what would fit instead (a
   clean stop rather than a part-allocated crash); if it is merely tight it only warns; if node
   memory is unknown (no /proc/meminfo) or there is headroom it is silent. Every term is a
   conservative under-estimate -- the tree factor is the pre-ratchet one, the mirror counts only
   its always-present fields, and memory a run needs only while running is left out entirely --
   so the stop fires only when the run is infeasible beyond doubt. Collective on GizmoNodeComm --
   call only on the all-rank allocation path. Returns nonzero iff a stop was requested. */
int gizmo_memory_preflight(void)
{
    gizmo_node_comm_init();

    /* The reserve a rank makes regardless of how many particles it holds. */
    long long arena_per_rank = (long long) All.WorkingMemoryPoolSize * 1024 * 1024;

    /* Storage for the particles and cells a rank may be given. */
    long long particles_per_rank =
                         (long long) All.MaxPart    * (long long) sizeof(struct particle_data)   /* P */
                       + (long long) All.MaxPart    * (long long) sizeof(unsigned char)          /* WakeupDirty */
                       + (long long) wakeup_sidecar_block_count(All.MaxPart) * (long long) sizeof(unsigned int) /* WakeupDirtyBlock */
                       + (long long)(2 + wakeup_sidecar_block_count(All.MaxPart)) * (long long) sizeof(int)     /* WakeupDirtyBlockQueue */
                       + (long long) All.MaxPartGas * (long long) sizeof(struct gas_cell_data)   /* CellP */
                       + 3LL * (long long) All.MaxPart * (long long) sizeof(int)                 /* STL timebin lists */
                       + (long long) All.MaxPart    * (long long) sizeof(unsigned char)          /* ProcessedFlag (host, outside the Base arena) */
#ifdef CHIMES
                       + (long long) All.MaxPartGas * (long long) sizeof(struct gasVariables)    /* ChimesGasVars (host, outside the Base arena) */
#endif
                       + (long long) All.MaxPart    * (long long) (2 * sizeof(unsigned int) + sizeof(int))  /* the fused walk's touched set: stamps + list + mass verdicts */
                       + (long long) All.MaxPart    * (long long) (3 * sizeof(MyDouble) + sizeof(unsigned char))  /* the device leaf mirror: position + type */
#if defined(GALSF_FB_FIRE_RT_LOCALRP) || defined(GRAIN_BACKREACTION)
                       + (long long) All.MaxPart    * (long long) (sizeof(unsigned int) + sizeof(int))  /* the motion-target set of a loop that kicks its neighbours: stamps + list */
#endif
                       ;
    /* The gravity tree built over them: the node arrays, and the mirror of those nodes the
     * gravity walk reads. Both are sized from the same node count. The foreign nodes imported
     * from other ranks are deliberately absent: that storage is sized to each rank's actual
     * import when the import arrives, so nothing is reserved for it here.
     * The node count uses the startup tree factor rather than All.TreeAllocFactor, which init()
     * does not assign until after the read this runs inside; reading it here would multiply the
     * whole term by zero. It is the value the run is about to start from, and the run ratchets
     * it upward from there, so this stays an under-estimate. */
    long long tree_per_rank = (long long)(TREE_ALLOC_FACTOR_START * All.MaxPart)
                            * ((long long) sizeof(struct NODE) + (long long) sizeof(struct extNODE)
                               + (long long) gpu_gravity_tree_bytes_per_node());

    long long per_rank = arena_per_rank + particles_per_rank + tree_per_rank;
    long long node_persistent = 0;
    MPI_Allreduce(&per_rank, &node_persistent, 1, MPI_LONG_LONG, MPI_SUM, GizmoNodeComm);

    long long mem_total_kb = 0, committed_kb = 0, swaptot_kb = 0, swapfree_kb = 0;
    (void) report_comittable_memory(&mem_total_kb, &committed_kb, &swaptot_kb, &swapfree_kb);
    long long node_phys = mem_total_kb * 1024;
    if(node_phys <= 0) {return 0;}   /* node memory unknown (e.g. no /proc/meminfo) -- no preflight */

    /* How much of a node this projection may fill before the run is in trouble. It is well below
     * all of it because the projection covers only what is reserved up front: a run also needs
     * memory while it is running -- imported neighbours, tree nodes from other ranks, message
     * buffers -- and none of that is counted here. Both the advice and the warning use it, so a
     * configuration this reports as fitting is not one it would immediately warn about. */
    const double safe_fraction = 0.85;
    const long long node_safe = (long long)(safe_fraction * (double) node_phys);

    if(node_persistent > node_phys)
    {
        if(GizmoNodeRankOfTask == 0) {
            /* Say what would fit, computed from the same figures rather than offered as a guess.
             *
             * THE RULE FOR EVERY OPTION BELOW, and for any option added later: a value is offered
             * only if it would survive every OTHER limit the code applies to it, not merely the
             * memory arithmetic here. Fitting node memory is one constraint among several, and a
             * suggestion that satisfies this one while failing another just moves the user from
             * this stop to the next. Each option therefore carries the test for the limit it
             * would meet next: the settings are offered only BELOW the value in use (raising
             * either would not be a fix); a particle factor must stay above what the domain
             * decomposition can accept at all, since its own margin means a factor near one can
             * never hold even a perfectly balanced share; and a workspace size must still hold
             * the communication buffer, which is drawn from that same workspace as the run
             * starts. Printed values round the way that keeps them satisfying the test they were
             * chosen for. */
            char options[320]; int no = 0;
            const int olen = (int) sizeof(options);
            const int maxopt = 4;                  /* one slot per option offered below */
            char optbuf[maxopt][64]; int nopt = 0;
            long long ranks_that_fit = (per_rank > 0) ? node_safe / per_rank : 0;
            long long share = node_safe / (GizmoRanksThisNode > 0 ? GizmoRanksThisNode : 1);
            if(ranks_that_fit >= 1 && nopt + 1 < maxopt)
            {
                snprintf(optbuf[nopt], sizeof(optbuf[0]), "%lld rank%s/node", ranks_that_fit,
                         (ranks_that_fit == 1) ? "" : "s"); nopt++;
                long long nodes_that_fit = (NTask + ranks_that_fit - 1) / ranks_that_fit;
                snprintf(optbuf[nopt], sizeof(optbuf[0]), "%lld node%s", nodes_that_fit,
                         (nodes_that_fit == 1) ? "" : "s"); nopt++;
            }
            if(All.PartAllocFactor > 0 && share > arena_per_rank && nopt < maxopt)
            {
                double per_unit = (double)(particles_per_rank + tree_per_rank) / All.PartAllocFactor;
                double fits = (per_unit > 0) ? (double)(share - arena_per_rank) / per_unit : 0;
                fits = (double)(long long)(fits * 100.0) / 100.0;   /* print no more than what was shown to fit */
                if(fits > 1.0 / REDUC_FAC_FOR_MEMORY_IN_DOMAIN && fits < All.PartAllocFactor)
                    {snprintf(optbuf[nopt], sizeof(optbuf[0]), "PartAllocFactor %.2f", fits); nopt++;}
            }
            if(share > particles_per_rank + tree_per_rank && nopt < maxopt)
            {
                long long fits_mb = (share - particles_per_rank - tree_per_rank) / (1024 * 1024);
                if((double) fits_mb > All.CommChunkSize && fits_mb < All.WorkingMemoryPoolSize)
                    {snprintf(optbuf[nopt], sizeof(optbuf[0]), "WorkingMemoryPoolSize %lld", fits_mb); nopt++;}
            }
            for(int k = 0; k < nopt; k++)
                no += snprintf(options + no, (no < olen) ? olen - no : 0, "%s%s",
                               (k == 0) ? "" : ((k == nopt - 1) ? ", or " : ", "), optbuf[k]);

            printf("MEMORY PREFLIGHT: this run cannot load. Node memory %.1f GB; %d ranks/node need %.1f GB\n"
                   "  (per rank: %.2f GB particles and cells, %.2f GB workspace, %.2f GB gravity tree).\n",
                   node_phys / 1.0e9, GizmoRanksThisNode, node_persistent / 1.0e9,
                   particles_per_rank / 1.0e9, arena_per_rank / 1.0e9, tree_per_rank / 1.0e9);
            if(no > 0) {printf("  It would fit with any of: %s.\n", options);}
            else       {printf("  One rank alone does not fit this node; use nodes with more memory.\n");}
            fflush(stdout);
        }
        gizmo_request_controlled_stop(830, "memory preflight: projected persistent reserve exceeds node physical memory",
                                      __FILE__, __LINE__, __FUNCTION__);
        return 830;
    }
    if(node_persistent > node_safe && GizmoNodeRankOfTask == 0)
    {
        printf("MEMORY PREFLIGHT: %d ranks/node need %.1f GB of %.1f GB node memory (%.0f%%), leaving little\n"
               "  room for the memory a run needs while running. Consider fewer ranks/node or more nodes.\n",
               GizmoRanksThisNode, node_persistent / 1.0e9, node_phys / 1.0e9,
               100.0 * (double) node_persistent / (double) node_phys);
        fflush(stdout);
    }
    /* Device memory taken only when there is room at the time, so it is reported, never required. */
    long long sort_buffers = 0, sort_workspace_estimate = 0;
    gpu_topology_build_optional_device_bytes((long long) All.MaxPart, &sort_buffers, &sort_workspace_estimate);
    if(sort_buffers > 0 && ThisTask == 0)
    {
        printf("MEMORY PREFLIGHT: optional device memory, outside the reserve above, to sort a tree build's top-leaf ranges in one pass:\n"
               "  %.1f MB per rank of sort keys and values, plus an estimated %.1f MB for the GPU library's own working space (not\n"
               "  accounted by GIZMO); taken for each build only when the device has room, otherwise the ranges are sorted one by one.\n",
               sort_buffers / 1.0e6, sort_workspace_estimate / 1.0e6);
        fflush(stdout);
    }
    return 0;
}
