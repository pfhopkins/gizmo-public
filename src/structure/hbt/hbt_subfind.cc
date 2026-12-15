/* SUBFIND_HBT inside GIZMO: subhaloes of every FOF group from the previous catalogue's subhaloes (history-based
   tracking, after GADGET-4's SUBFIND-HBT), written with the groups to groups_NNN/fof_subhalo_tab_NNN.hdf5 in
   GADGET-4's dataset names. Called from fof_save_groups at every FOF output (snapshot times, RestartFlag 3).
   The finder works on copies of the group members (collected in fof_save_groups); P[] and CellP[] are neither changed
   nor reordered, so there is no particle layout to restore.
   Task 0 gathers the members in global (group, type, key) order, matches their keys against the previous catalogue
   and sends every group whole to one task (largest first, to the task with the least work so far); every task
   processes its groups with the kernels (hbt_group_core.h, hbt_unbind_core.h, hbt_tree_potential.h); task 0 collects
   the subhaloes and the member order and writes the file. A group above HBT_LARGE_GROUP_FACTOR x particles / tasks is
   large (GADGET-4's GroupSizeThresholdFactor): after the others, the task holding it processes it together with the tasks
   whose node memory holds the replicated potential sources (hbt_collective_mpi.h: candidates spread over them, the large
   sets unbound by them together; in a CPU build bitwise the one-task result for any number of tasks). Task 0 holds all group members
   once (about 0.3 kB per member).
   History lives in the last catalogue on disk: the nearest earlier catalogue with subhaloes is the previous one;
   without one every group becomes one subhalo (seed).
   endrun() requests a controlled stop and returns. A failure sets hbt_sf_err and unwinds; the collective calls still run
   (with empty data) and all tasks leave through gizmo_exit_bad_stop_if_requested at the end of the stage.
   The potential and the binding energies of large sets run as Kokkos kernels (hbt_kokkos.h; host or device). */
#include <mpi.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <limits.h>
#include <math.h>
#include <vector>
#include <string>
#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <errno.h>
#include "../../declarations/allvars.h"
#include "../../core/proto.h"

#if defined(FOF) && defined(SUBFIND_HBT)
#include <hdf5.h>
#include "../../mesh/kernel.h"
#include "../../declarations/box_distance.h"
#include "hbt_catalogue.h"
#include "hbt_unbind_core.h"
#include "hbt_kernel_gizmo.h"
#include "hbt_kokkos.h"
#define HBT_GIZMO_DEVICE_POTENTIAL hbt_gizmo_offload_potential
#define HBT_GROUP_POTENTIAL HBT_GIZMO_DEVICE_POTENTIAL
#include "hbt_group_core.h"
#include "hbt_collective_mpi.h"
#include "hbt_so_core.h"

#define HBT_RANK_TYPES 62             /* types whose members carry a rank for the merger trees: all but gas (gas cells change identity) */
#define HBT_TREE_THETA 0.5            /* opening angle of the tree of the unbinding potential */
#define HBT_LARGE_GROUP_FACTOR 0.9    /* large group: more members than this times (particles / tasks) (GADGET-4 subfind.cc GroupSizeThresholdFactor) */
#define HBT_COLL_BYTES_PER_MEMBER 200. /* memory of a task taking part in a large set: replicated sources, lists and tree (measured ~170 B) */
#define HBT_COLL_MEM_FRACTION 0.6     /* share of a node's free memory the tasks taking part may fill */

static int hbt_sf_err = 0;   /* first failure of this call (0: none) */
#define HBT_SF_FAIL(code) do {if(hbt_sf_err == 0) {hbt_sf_err = (code);} endrun(code);} while(0)

/* free memory of this node in bytes: the node headroom of report_node_memory_headroom (MemAvailable; the commit headroom where
   the node enforces strict commit, as gizmo_node_headroom_admits), capped by the room under every cgroup memory limit above this
   task (v2 memory.max, else the v1 memory controller; reclaimable inactive file pages counted as free), which /proc/meminfo does
   not show: a batch job's limit can lie well below the node's free memory; -1 if unknown */
static double hbt_node_free_bytes(void)
{
    double fr = -1; FILE *fs;
    {
        long long avail_kb = 0, commit_kb = 0; int strict = 0;
        if(report_node_memory_headroom(&avail_kb, &commit_kb))
        {
            if((fs = fopen("/proc/sys/vm/overcommit_memory", "r"))) {if(fscanf(fs, "%d", &strict) != 1) {strict = 0;} fclose(fs);}
            fr = 1024. * (double)((strict == 2 && commit_kb < avail_kb) ? commit_kb : avail_kb);
        }
    }
    const long long cg = gizmo_cgroup_headroom_bytes();
    if(cg == -2) {return 0.0;}   /* cgroup controller present but unreadable: decline optional replication safely */
    if(cg >= 0 && (fr < 0 || (double) cg < fr)) {fr = (double) cg;}
    return fr;
}

/* does this task take part in the collective processing of a set of n members held by task own? Per node as many tasks as fit
   HBT_COLL_MEM_FRACTION of the node's free memory at HBT_COLL_BYTES_PER_MEMBER per member (owner always, then the lowest node
   ranks); a set too large for int MPI counts stays with its owner. In a CPU build the result does not depend on the number of
   tasks taking part. */
static bool hbt_coll_takes_part(long long n, int own)
{
    const int nr = GizmoNodeRankOfTask, nn = GizmoRanksThisNode;
    double fr = (nr == 0) ? hbt_node_free_bytes() : 0; MPI_Bcast(&fr, 1, MPI_DOUBLE, 0, GizmoNodeComm);
    int ownr = (ThisTask == own) ? nr : -1, on; MPI_Allreduce(&ownr, &on, 1, MPI_INT, MPI_MAX, GizmoNodeComm);
    double k = (fr < 0) ? nn : floor((HBT_COLL_MEM_FRACTION) * fr / ((HBT_COLL_BYTES_PER_MEMBER) * (double)n));
    if(n > HBT_COLL_MAX_MEMBERS) {k = 0;}
    if(ThisTask == own) {return true;}
    const int i = nr - ((on >= 0 && on < nr) ? 1 : 0);   /* index among this node's tasks other than the owner */
    return (double)i < k - (on >= 0 ? 1 : 0);
}

static int hbt_sf_member_cmp(const void *a, const void *b)
{
    const hbt_member_t *x = (const hbt_member_t *)a, *y = (const hbt_member_t *)b;
    if(x->GrNr != y->GrNr) {return (x->GrNr < y->GrNr) ? -1 : 1;}
    if(x->Type != y->Type) {return (x->Type < y->Type) ? -1 : 1;}
    if(x->ID != y->ID) {return (x->ID < y->ID) ? -1 : 1;}
    if(x->Child != y->Child) {return (x->Child < y->Child) ? -1 : 1;}
    return 0;
}

/* all tasks' items on task 0, in task order; count per task below 2^31 items */
static void hbt_sf_gather(const void *local, long nitems, size_t itemsize, std::vector<char> &out)
{
    std::vector<long long> nb(NTask); long long nloc = nitems;
    MPI_Gather(&nloc, 1, MPI_LONG_LONG, nb.data(), 1, MPI_LONG_LONG, 0, MPI_COMM_WORLD);
    std::vector<int> cnt(NTask), dsp(NTask); int bad = 0;
    if(ThisTask == 0)
    {
        long long tot = 0;
        for(int t = 0; t < NTask; t++) {cnt[t] = (int)nb[t]; dsp[t] = (int)tot; tot += nb[t];}
        if(tot > INT_MAX) {bad = 1;}
        else {try {out.resize((size_t)(tot > 0 ? tot : 1) * itemsize);} catch(const std::bad_alloc &) {out.clear(); bad = 2;}}
    }
    MPI_Bcast(&bad, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if(bad) {if(ThisTask == 0) {printf(bad == 2 ? "SUBFIND_HBT: out of memory gathering group members on task 0\n" : "SUBFIND_HBT: more than 2^31 items (group members in total) for task 0\n");} HBT_SF_FAIL(1192); out.clear(); return;}
    MPI_Datatype item; MPI_Type_contiguous((int)itemsize, MPI_BYTE, &item); MPI_Type_commit(&item);
    MPI_Gatherv((void *)local, (int)nitems, item, ThisTask == 0 ? out.data() : NULL, cnt.data(), dsp.data(), item, 0, MPI_COMM_WORLD);
    MPI_Type_free(&item);
}

static void hbt_sf_wr(hid_t g, const char *name, hid_t type, const void *data, hsize_t n, hsize_t ncol)
{
    hsize_t dims[2] = {n, ncol};
    const hid_t space = H5Screate_simple(ncol > 1 ? 2 : 1, dims, NULL), ds = H5Dcreate2(g, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if(space < 0 || ds < 0 || (n > 0 && H5Dwrite(ds, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) < 0)) {printf("SUBFIND_HBT: cannot write dataset %s\n", name); HBT_SF_FAIL(1193);}
    if(ds >= 0) {H5Dclose(ds);}
    if(space >= 0) {H5Sclose(space);}
}
static void hbt_sf_attr(hid_t g, const char *name, hid_t type, const void *v)
{
    const hid_t space = H5Screate(H5S_SCALAR), at = (space >= 0 && g >= 0) ? H5Acreate2(g, name, type, space, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if(at < 0 || H5Awrite(at, type, v) < 0) {printf("SUBFIND_HBT: cannot write attribute %s\n", name); HBT_SF_FAIL(1193);}
    if(at >= 0) {H5Aclose(at);}
    if(space >= 0) {H5Sclose(space);}
}
static hid_t hbt_sf_grp(hid_t loc, const char *name)
{
    const hid_t g = (loc >= 0) ? H5Gcreate2(loc, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if(g < 0) {printf("SUBFIND_HBT: cannot create group %s\n", name); HBT_SF_FAIL(1193);}
    return g;
}
static void hbt_sf_gclose(hid_t g) {if(g >= 0) {H5Gclose(g);}}
static void hbt_sf_fclose(hid_t f, const char *name) {if(H5Fclose(f) < 0) {printf("SUBFIND_HBT: cannot close %s\n", name); HBT_SF_FAIL(1193);}}
/* reads a whole dataset group/name with ncol columns if it exists; returns the number of rows, -1 if absent or on a failure (then hbt_sf_err is set) */
template <typename T> static long long hbt_sf_rd(hid_t file, const char *group, const char *dset, hid_t type, std::vector<T> &out, hsize_t ncol, int required)
{
    char name[300]; snprintf(name, 300, "%s/%s", group, dset);
    if(H5Lexists(file, group, H5P_DEFAULT) <= 0 || H5Lexists(file, name, H5P_DEFAULT) <= 0)
    {
        if(required) {printf("SUBFIND_HBT: previous catalogue has no dataset %s\n", name); HBT_SF_FAIL(1194);}
        return -1;
    }
    const hid_t ds = H5Dopen2(file, name, H5P_DEFAULT), space = (ds >= 0) ? H5Dget_space(ds) : -1; hsize_t dims[2] = {0, 1};
    if(ds < 0 || space < 0) {printf("SUBFIND_HBT: cannot open dataset %s\n", name); HBT_SF_FAIL(1194); if(ds >= 0) {H5Dclose(ds);} return -1;}
    const int rank = H5Sget_simple_extent_dims(space, dims, NULL);
    if(rank != (ncol > 1 ? 2 : 1) || (ncol > 1 && dims[1] != ncol)) {printf("SUBFIND_HBT: dataset %s does not have %d columns\n", name, (int)ncol); HBT_SF_FAIL(1194); H5Sclose(space); H5Dclose(ds); return -1;}
    out.resize((size_t)(dims[0] * ncol) + 1);
    if(dims[0] > 0 && H5Dread(ds, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data()) < 0) {printf("SUBFIND_HBT: cannot read dataset %s\n", name); HBT_SF_FAIL(1194); H5Sclose(space); H5Dclose(ds); return -1;}
    H5Sclose(space); H5Dclose(ds);
    return (long long)dims[0];
}

/* two ranks in one table column: rank over the type mask (low 32 bits) and over all members (high 32 bits), each + 1, 0 = none */
static inline long long hbt_sf_pack_ranks(long long mask_rank, long long all_rank) {return ((all_rank < 0 ? 0 : all_rank + 1) << 32) | (mask_rank < 0 ? 0 : mask_rank + 1);}
static inline long long hbt_sf_mask_rank(long long packed) {return (packed & 0xffffffffLL) - 1;}
static inline long long hbt_sf_all_rank(long long packed) {return (packed >> 32) - 1;}

/* History table from a catalogue in our layout: every member key of every group with its subhalo number (HBT_NONE
   for members bound to no subhalo: they stop the lineage walk) and ranks (hbt_sf_pack_ranks); sublen = SubhaloLen. Returns the number of
   subhaloes, 0 if the catalogue holds none (then the table is empty). */
static long long hbt_sf_read_previous(const char *fname, double time_now, std::vector<hbt_key_t> &tk, std::vector<long long> &tsub, std::vector<long long> &trank, std::vector<long long> &sublen)
{
    tk.clear(); tsub.clear(); trank.clear(); sublen.clear();
    const hid_t file = H5Fopen(fname, H5F_ACC_RDONLY, H5P_DEFAULT);
    if(file < 0) {printf("SUBFIND_HBT: cannot open %s\n", fname); HBT_SF_FAIL(1195); return 0;}
    /* a catalogue that is not earlier than now (e.g. left from another run) is not a previous catalogue */
    if(H5Lexists(file, "/Header", H5P_DEFAULT) > 0 && H5Aexists_by_name(file, "/Header", "Time", H5P_DEFAULT) > 0)
    {
        double tprev = 0; const hid_t hd = H5Gopen2(file, "/Header", H5P_DEFAULT), at = (hd >= 0) ? H5Aopen(hd, "Time", H5P_DEFAULT) : -1;
        const int bad = (at < 0 || H5Aread(at, H5T_NATIVE_DOUBLE, &tprev) < 0);
        if(at >= 0) {H5Aclose(at);}
        if(hd >= 0) {hbt_sf_gclose(hd);}
        if(bad) {printf("SUBFIND_HBT: cannot read the time of %s\n", fname); HBT_SF_FAIL(1195); H5Fclose(file); return 0;}
        if(!(tprev < time_now)) {H5Fclose(file); return 0;}
    }
    std::vector<long long> slt, sot, glt, got; std::vector<long long> slen;
    const long long nsub = hbt_sf_rd(file, "/Subhalo", "SubhaloLenType", H5T_NATIVE_LLONG, slt, 6, 0), ng = hbt_sf_rd(file, "/Group", "GroupLenType", H5T_NATIVE_LLONG, glt, 6, 0);
    if(nsub <= 0 || ng <= 0 || hbt_sf_err) {H5Fclose(file); return 0;}
    const long long n1 = hbt_sf_rd(file, "/Subhalo", "SubhaloOffsetType", H5T_NATIVE_LLONG, sot, 6, 1), n2 = hbt_sf_rd(file, "/Group", "GroupOffsetType", H5T_NATIVE_LLONG, got, 6, 1);
    const long long n3 = hbt_sf_rd(file, "/Subhalo", "SubhaloLen", H5T_NATIVE_LLONG, slen, 1, 1);
    if(hbt_sf_err) {H5Fclose(file); return 0;}
    if(n1 != nsub || n3 != nsub || n2 != ng) {printf("SUBFIND_HBT: %s: inconsistent numbers of rows\n", fname); HBT_SF_FAIL(1195); H5Fclose(file); return 0;}
    sublen.assign(slen.begin(), slen.begin() + nsub);
    for(int t = 0; t < 6; t++)
    {
        char grp[64]; std::vector<unsigned long long> id, ch; std::vector<long long> rk;
        snprintf(grp, 64, "/IDs/PartType%d", t);
        const long long n = hbt_sf_rd(file, grp, "ParticleIDs", H5T_NATIVE_ULLONG, id, 1, 0);
        if(hbt_sf_err) {break;}
        if(n <= 0) {continue;}
        if(hbt_sf_rd(file, grp, "ParticleChildIDsNumber", H5T_NATIVE_ULLONG, ch, 1, 1) != n) {printf("SUBFIND_HBT: %s: key lists of type %d differ in length\n", fname, t); HBT_SF_FAIL(1195); break;}
        const long long nr = hbt_sf_rd(file, grp, "SubhaloRank", H5T_NATIVE_LLONG, rk, 1, 0);
        std::vector<long long> rka; const long long nra = hbt_sf_rd(file, grp, "SubhaloRankAll", H5T_NATIVE_LLONG, rka, 1, 0);
        if(hbt_sf_err) {break;}
        std::vector<long long> sub((size_t)n, HBT_NONE), rank((size_t)n, HBT_NONE); std::vector<char> ingroup((size_t)n, 0);
        int outside = 0;
        for(long long g = 0; g < ng && !outside; g++) {if(got[6 * g + t] < 0 || glt[6 * g + t] < 0 || got[6 * g + t] + glt[6 * g + t] > n) {printf("SUBFIND_HBT: %s: group range outside the key list of type %d\n", fname, t); outside = 1;}}
        for(long long s = 0; s < nsub && !outside; s++) {if(sot[6 * s + t] < 0 || slt[6 * s + t] < 0 || sot[6 * s + t] + slt[6 * s + t] > n) {printf("SUBFIND_HBT: %s: subhalo range outside the key list of type %d\n", fname, t); outside = 1;}}
        if(outside) {HBT_SF_FAIL(1195); break;}
        for(long long g = 0; g < ng; g++) {for(long long j = got[6 * g + t]; j < got[6 * g + t] + glt[6 * g + t]; j++) {ingroup[j] = 1;}}
        for(long long s = 0; s < nsub; s++) {for(long long j = sot[6 * s + t]; j < sot[6 * s + t] + slt[6 * s + t]; j++) {sub[j] = s; rank[j] = hbt_sf_pack_ranks((nr == n) ? rk[j] : ((((HBT_RANK_TYPES) >> t) & 1) ? j - sot[6 * s + t] : HBT_NONE), (nra == n) ? rka[j] : j - sot[6 * s + t]);}}
        /* without rank datasets (seed from another code): the position within the type, for the types of the rank mask only; the all-member rank is then per type too */
        for(long long j = 0; j < n; j++) {if(ingroup[j]) {tk.push_back(hbt_key_make(id[j], ch[j])); tsub.push_back(sub[j]); trank.push_back(rank[j]);}}
    }
    H5Fclose(file);
    if(hbt_sf_err) {tk.clear(); tsub.clear(); trank.clear(); sublen.clear(); return 0;}
    std::vector<long> work(tk.size() + 1);
    const long ndup = hbt_history_build(tk.data(), tsub.data(), trank.data(), (long)tk.size(), work.data());
    if(ndup != 0) {printf("SUBFIND_HBT: %ld member keys occur twice in %s\n", ndup, fname); HBT_SF_FAIL(1196); tk.clear(); tsub.clear(); trank.clear(); sublen.clear(); return 0;}
    return nsub;
}

/* number -> time of the catalogues listed in OutputDir/hbt_catalogues.txt (task 0) */
static void hbt_sf_read_index(std::vector<std::pair<int, double> > &list)
{
    list.clear(); char name[DEFAULT_PATH_BUFFERSIZE_TOUSE]; snprintf(name, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/hbt_catalogues.txt", All.OutputDir);
    FILE *fd = fopen(name, "r"); if(!fd) {return;}
    int k; double t;
    while(fscanf(fd, "%d %lg", &k, &t) == 2)
    {
        size_t i = 0; while(i < list.size() && list[i].first != k) {i++;}
        if(i < list.size()) {list[i].second = t;} else {list.push_back(std::make_pair(k, t));}
    }
    fclose(fd);
}

static int hbt_sf_exists(const std::string &p) {struct stat st; return stat(p.c_str(), &st) == 0;}
/* flush a file or a directory to disk; 0 = done (a file system that cannot sync a directory, EINVAL, counts as done) */
static int hbt_sf_sync(const std::string &p, int dir)
{
    const int fd = open(p.c_str(), dir ? O_RDONLY | O_DIRECTORY : O_RDONLY); if(fd < 0) {return 1;}
    const int bad = (fsync(fd) != 0) && !(dir && errno == EINVAL); return (close(fd) != 0) || bad;
}

/* one line appended with a single write, flushed to disk (with its directory); on a failure the file is cut back to its previous
   length; 0 = written */
int hbt_register_catalogue(int num)
{
    char name[DEFAULT_PATH_BUFFERSIZE_TOUSE], line[128]; snprintf(name, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/hbt_catalogues.txt", All.OutputDir);
    const int len = snprintf(line, sizeof(line), "%d %.17g\n", num, All.Time);
    FILE *fd = fopen(name, "a"); if(!fd) {printf("SUBFIND_HBT: cannot append to %s\n", name); return 1;}
    long before = (fseek(fd, 0, SEEK_END) == 0) ? ftell(fd) : -1;
    int bad = (before < 0) || (fwrite(line, 1, (size_t)len, fd) != (size_t)len) || (fflush(fd) != 0) || (fsync(fileno(fd)) != 0);
    bad |= (fclose(fd) != 0);
    if(!bad) {bad = hbt_sf_sync(std::string(All.OutputDir), 1);}   /* the index file itself may be new */
    if(bad) {printf("SUBFIND_HBT: cannot append to %s\n", name); if(before >= 0 && truncate(name, (off_t)before) != 0) {printf("SUBFIND_HBT: cannot cut %s back to %ld bytes\n", name, before);}}
    return bad;
}

/* install a catalogue: every path in sw is first backed up (if it exists), then replaced by its temporary file (or left removed if it
   has none), then the index line is added; at the first failure everything installed is removed and every backup restored.
   Returns 0 when the catalogue is complete and registered. Task 0. If a restore itself fails (a second failure), the file stays as
   <path>.bak, the run stops with a message naming it, and the next commit of that path takes the backup as the current copy. */
struct hbt_sf_swap {std::string path, tmp; int backed;};
static int hbt_sf_commit(std::vector<hbt_sf_swap> &sw, int num)
{
    size_t nb = 0, ni = 0; int bad = 0;
    for(; nb < sw.size() && !bad; nb++)
    {
        const std::string bak = sw[nb].path + ".bak"; sw[nb].backed = 0;
        if(!hbt_sf_exists(sw[nb].path) && hbt_sf_exists(bak))   /* an interrupted earlier commit left only the backup: it is the current copy */
            {if(rename(bak.c_str(), sw[nb].path.c_str()) != 0) {printf("SUBFIND_HBT: cannot restore %s from its backup\n", sw[nb].path.c_str()); bad = 1; break;}}
        if(hbt_sf_exists(sw[nb].path)) {if(rename(sw[nb].path.c_str(), bak.c_str()) != 0) {printf("SUBFIND_HBT: cannot back up %s\n", sw[nb].path.c_str()); bad = 1; break;} sw[nb].backed = 1;}
        else {remove(bak.c_str());}
    }
    for(; ni < sw.size() && !bad; ni++)
    {
        if(sw[ni].tmp.empty()) {continue;}
        if(rename(sw[ni].tmp.c_str(), sw[ni].path.c_str()) != 0) {printf("SUBFIND_HBT: cannot rename %s\n", sw[ni].tmp.c_str()); bad = 1; break;}
    }
    for(size_t k = 0; k < sw.size() && !bad; k++)   /* the new files and their directories on disk before the index line names them */
    {
        if(sw[k].tmp.empty()) {continue;}
        const std::string dir = sw[k].path.substr(0, sw[k].path.rfind('/'));
        if(hbt_sf_sync(sw[k].path, 0) || hbt_sf_sync(dir, 1)) {printf("SUBFIND_HBT: cannot flush %s to disk\n", sw[k].path.c_str()); bad = 1;}
    }
    if(!bad) {bad = hbt_register_catalogue(num);}
    if(!bad) {for(auto &x : sw) {if(x.backed) {remove((x.path + ".bak").c_str());}} return 0;}
    for(size_t k = 0; k < sw.size(); k++) {if(!sw[k].tmp.empty()) {if(k < ni) {remove(sw[k].path.c_str());} remove(sw[k].tmp.c_str());}}
    for(size_t k = 0; k < sw.size(); k++)
    {
        if(!sw[k].backed) {continue;}
        if(rename((sw[k].path + ".bak").c_str(), sw[k].path.c_str()) != 0) {printf("SUBFIND_HBT: cannot restore %s from %s.bak: restore it by hand\n", sw[k].path.c_str(), sw[k].path.c_str());}
    }
    return 1;
}

/* start of a run (RestartFlag 0, 1, 2; task 0): catalogues listed with a time after now belong to an abandoned continuation of an
   earlier run in this directory; they leave the index, so none of them becomes a previous catalogue and the catalogue-only numbers
   continue from the kept ones (their files are overwritten when the run reaches them) */
void hbt_index_drop_later_than(double now)
{
    std::vector<std::pair<int, double> > list; hbt_sf_read_index(list);
    std::vector<std::pair<int, double> > keep;
    for(const auto &e : list) {if(e.second <= now * (1. + 1e-12)) {keep.push_back(e);}}
    if(keep.size() == list.size()) {return;}
    char name[DEFAULT_PATH_BUFFERSIZE_TOUSE]; snprintf(name, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/hbt_catalogues.txt", All.OutputDir);
    const std::string tmp = std::string(name) + ".tmp"; FILE *fd = fopen(tmp.c_str(), "w"); int bad = !fd;
    if(fd) {for(const auto &e : keep) {bad |= (fprintf(fd, "%d %.17g\n", e.first, e.second) < 0);} bad |= (fflush(fd) != 0) || (fsync(fileno(fd)) != 0); bad |= (fclose(fd) != 0);}
    if(!bad) {bad = (rename(tmp.c_str(), name) != 0) || hbt_sf_sync(std::string(All.OutputDir), 1);}
    if(bad) {printf("SUBFIND_HBT: cannot rewrite %s (the catalogues listed after the start time must leave it)\n", name); remove(tmp.c_str()); HBT_SF_FAIL(1203); return;}
    printf("SUBFIND_HBT: %d catalogues listed after the start time %g dropped from %s\n", (int)(list.size() - keep.size()), now, name);
}

void hbt_index_start(void)
{
    if(ThisTask == 0 && RestartFlag <= 2) {hbt_index_drop_later_than(All.Time);}
    gizmo_exit_bad_stop_if_requested("begrun:hbt_index");   /* all tasks: a failed rewrite stops the run here, before run() */
}

std::vector<int> hbt_previous_catalogues(int num)
{
    std::vector<std::pair<int, double> > list; hbt_sf_read_index(list);
    std::vector<std::pair<double, int> > earlier; std::vector<char> listed(HBT_CATALOGUE_ONLY_FIRST, 0);
    for(const auto &e : list) {if(e.first >= 0 && e.first < HBT_CATALOGUE_ONLY_FIRST) {listed[e.first] = 1;} if(e.first != num && e.second < All.Time) {earlier.push_back(std::make_pair(e.second, e.first));}}
    std::sort(earlier.begin(), earlier.end()); std::vector<int> out;
    for(size_t i = earlier.size(); i > 0; i--) {out.push_back(earlier[i - 1].second);}
    for(int k = (num < HBT_CATALOGUE_ONLY_FIRST ? num : HBT_CATALOGUE_ONLY_FIRST) - 1; k >= 0; k--) {if(!listed[k]) {out.push_back(k);}}
    return out;
}

/* the catalogue-only outputs earlier than now keep their numbers; the next one follows them (also after a restart from an earlier time) */
int hbt_next_catalogue_only_number(double scheduled)
{
    int n = HBT_CATALOGUE_ONLY_FIRST;
    if(All.SnapshotFileCount >= HBT_CATALOGUE_ONLY_FIRST)
    {if(ThisTask == 0) {printf("SUBFIND_HBT: snapshot numbers reach %d, where the catalogue-only outputs of TimeBetOnTheFlySubfind start; switch the cadence off\n", HBT_CATALOGUE_ONLY_FIRST);} endrun(1233); gizmo_exit_bad_stop_if_requested("hbt_subfind:cadence"); return -1;}   /* the same on every task */
    if(ThisTask == 0)
    {
        std::vector<std::pair<int, double> > list; hbt_sf_read_index(list);
        for(const auto &e : list) {if(e.first >= HBT_CATALOGUE_ONLY_FIRST && e.second < All.Time && e.first + 1 > n) {n = e.first + 1;}}
        for(const auto &e : list) {if(e.second >= scheduled * (1. - 1e-12) && e.second <= All.Time * (1. + 1e-12)) {n = -1;}}   /* a snapshot drifted to its output time can sit a few ulp after All.Time */
    }
    MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if(All.Ti_nextoutput >= 0)
    {   /* a snapshot due at this time to round-off is written after this step and carries the catalogue (same on every task) */
        const double tout = All.ComovingIntegrationOn ? All.TimeBegin * exp(All.Ti_nextoutput * All.Timebase_interval) : All.TimeBegin + All.Ti_nextoutput * All.Timebase_interval;
        if(fabs(tout - All.Time) <= 1e-12 * fabs(tout)) {n = -1;}
    }
    return n;
}

/* Spherical-overdensity masses (collective): for every group position gpos (3 per group, valid on task 0; sent to all) the radius at
   which the mean density of ALL particles inside equals rho[d] (comoving; <= 0: not computed), and the mass inside it. Every task
   builds a tree of its particles; the radii of all groups are searched together: masses of all tasks are added, then every task takes
   the same search step (hbt_so_core.h: GADGET-4's bisection and final rules). guess: group mass for GADGET-4's first bracket, 0 = not
   computed (GADGET-4: a group without subhalo); mfloor: 5 mean particle masses of the group (task 0). Results on task 0: som, sor[nd * g + d]. */
static void hbt_sf_overdensity(long long ng, std::vector<double> &gpos, std::vector<double> &guess, std::vector<double> &mfloor, const double *rho, int nd, double box, std::vector<double> &som, std::vector<double> &sor, long long *nrounds)
{
    *nrounds = 0;
    if(ng <= 0) {return;}
    MPI_Bcast(gpos.data(), (int)(3 * ng), MPI_DOUBLE, 0, MPI_COMM_WORLD); MPI_Bcast(guess.data(), (int)ng, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(mfloor.data(), (int)ng, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    hbt_tree_storage T;
    std::vector<hbt_so_state> st; std::vector<double> mloc, mtot;
    {
        int so_err = 0, so_err_all = 0;
        try {
            {
                const size_t n = (size_t)NumPart; std::vector<double> x(3 * n + 3), m(n + 1), zero(n + 1, 0.); std::vector<long> idx(n + 1);
                for(size_t i = 0; i < n; i++)   /* masses summed in double, in the tree's fixed order on each task, then over tasks */
                {
                    for(int k = 0; k < 3; k++) {double y = P[i].Pos[k]; if(box > 0) {y -= box * floor(y / box); if(y >= box) {y = 0;}} x[3 * i + k] = y;}
                    m[i] = P[i].Mass; idx[i] = (long)i;
                }
                hbt_particles q; q.pos = x.data(); q.vel = x.data(); q.mass = m.data(); q.h = zero.data(); q.utherm = zero.data();
                T.build(q, 0., idx.data(), (long)n, 8);
            }
            st.resize((size_t)(nd * ng)); mloc.resize(st.size()); mtot.resize(st.size());
        } catch(const std::bad_alloc &) {
            so_err = 1;
        }
        MPI_Allreduce(&so_err, &so_err_all, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(so_err_all) {if(ThisTask == 0) {printf("SUBFIND_HBT: out of memory preparing spherical-overdensity search\n");} HBT_SF_FAIL(1208); return;}
    }
    const hbt_tree_view tv = T.view();
    const double rmax = (box > 0) ? 0.49 * box : 1e30, h0 = All.Hubble_H0_CodeUnits;
    long long active = 0;
    for(long long g = 0; g < ng; g++) {for(int d = 0; d < nd; d++)
    {
        const double rg = (rho[d] > 0 && guess[g] > 0 && h0 > 0) ? cbrt(All.G * guess[g] / (100. * h0 * h0)) : 0;   /* GADGET-4: comoving, with H0 */
        st[nd * g + d] = hbt_so_start(rg, rmax);
        active += st[nd * g + d].phase == 0;
    }}
    const long nquery = (long)st.size();
    constexpr long device_min_queries = 256, device_min_nodes = 4096;
    hbt_gizmo_so_batch so_device;
    bool device = active >= device_min_queries && tv.nnodes >= device_min_nodes && hbt_gizmo_device_enabled()
        && so_device.init(tv, NumPart, gpos.data(), (long)ng, nd);
    for(active = std::max(1LL, active); active > 0;)
    {
        if(device && active < device_min_queries) {device = false; so_device.reset();}
        if(device) {device = so_device.sum(st.data(), box, mloc.data());}
        if(!device || std::any_of(mloc.begin(), mloc.end(), [](double m) {return isnan(m);}))
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) if(active > 16)
#endif
            for(long long i = 0; i < nquery; i++)
            {
                if(!device || isnan(mloc[i])) {mloc[i] = hbt_so_query(tv, gpos.data() + 3 * (i / nd), st[i], box);}
            }
        }
        MPI_Allreduce(mloc.data(), mtot.data(), (int)st.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        active = 0;
        for(size_t i = 0; i < st.size(); i++) {active += hbt_so_bisect_step(&st[i], mtot[i], rho[i % nd]);}
        (*nrounds)++;
    }
    long long nunconv = 0;
    for(size_t i = 0; i < st.size(); i++) {hbt_so_result(&st[i], rho[i % nd], mfloor[i / nd], &som[i], &sor[i]); nunconv += (st[i].phase == 3 && guess[i / nd] > 0);}
    if(nunconv > 0) {if(ThisTask == 0) {printf("SUBFIND_HBT: %lld spherical-overdensity searches did not converge in 10000 steps: the run stops, no catalogue is written (as GADGET-4)\n", nunconv);} HBT_SF_FAIL(1205);}   /* nunconv is the same on every task */
}

void hbt_subfind(int num, group_properties *Grp, int ngroups, hbt_member_t *mem, long nmem)
{
    const double t0 = my_second();
    hbt_sf_err = 0;
#ifdef BOX_PERIODIC
    const double box = All.BoxSize;
#else
    const double box = 0;
#endif
    parallel_sort(mem, nmem, sizeof(hbt_member_t), hbt_sf_member_cmp);   /* global (group, type, key) order: task order = group order */
    std::vector<char> gmem, gsfr; std::vector<float> sfr(ngroups > 0 ? ngroups : 1, 0.f);
#ifdef GALSF
    for(int g = 0; g < ngroups; g++) {sfr[g] = (float)Grp[g].Sfr;}
#endif
    hbt_sf_gather(mem, nmem, sizeof(hbt_member_t), gmem);
    hbt_sf_gather(sfr.data(), ngroups, sizeof(float), gsfr);
    long long ngtot = 0, nloc = ngroups;
    MPI_Allreduce(&nloc, &ngtot, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    if(hbt_sf_err) {gizmo_exit_bad_stop_if_requested("hbt_subfind:gather"); return;}   /* set on every task (hbt_sf_gather) */

    /* parameters of the kernels (all tasks) */
    hbt_unbind_params up = hbt_unbind_params_default();
    up.G = All.G; up.box = box;
    if(All.ComovingIntegrationOn) {up.fac_vel_to_phys = 1. / All.Time; up.fac_hubbleflow = hubble_function(All.Time); up.fac_comov_to_phys = All.Time;}
    hbt_group_params gp = hbt_group_params_default(); gp.min_len = All.DesLinkNgb;
    hbt_tree_params tp = hbt_tree_params_default(); tp.theta = HBT_TREE_THETA;
    const hbt_gizmo_pair_potential phi{};   /* the Kokkos backend of hbt_kokkos.cc is compiled for this kernel and no other */
    hbt_history_params hp = hbt_history_params_default();

    /* task 0: members in global order, previous subhalo of every member, target task of every group */
    const hbt_member_t *M = (const hbt_member_t *)gmem.data(); const float *SFR = (const float *)gsfr.data();
    long long nm = 0, nprev = 0, nlarge = 0; int prevnum = -1; char fname[DEFAULT_PATH_BUFFERSIZE_TOUSE];
    std::vector<double> pos, vel, mass; std::vector<int> type; std::vector<long long> gfirst;
    long long n_exact = 0, n_lineage = 0, n_unbound = 0, n_stopped = 0, n_new = 0;
    struct xmem {double pos[3], vel[3], mass, h, u; long long psub, psize; int type, grnr;};   /* what the processing task needs of a member */
    std::vector<xmem> sendbuf; std::vector<int> target, cnt(NTask, 0), dsp(NTask, 0);
    std::vector<hbt_key_t> tk; std::vector<long long> tsub, trank, sublen; std::vector<long> pidxv;   /* previous catalogue's table; table entry of every member with a previous subhalo (task 0) */
    auto setup = [&]() -> void
    {
        nm = (ngtot > 0) ? (long long)(gmem.size() / sizeof(hbt_member_t)) : 0;
        /* gfirst[g] = first member of group g (0-based; group numbers in the members are 1-based) */
        pos.resize(3 * (size_t)nm + 3); vel.resize(3 * (size_t)nm + 3); mass.resize((size_t)nm + 1); type.resize((size_t)nm + 1); gfirst.assign((size_t)ngtot + 2, 0);
        for(long long i = 0; i < nm; i++)
        {
            for(int k = 0; k < 3; k++) {pos[3 * i + k] = M[i].Pos[k]; vel[3 * i + k] = M[i].Vel[k];}
            mass[i] = M[i].Mass; type[i] = M[i].Type;
            if(M[i].GrNr < 1 || M[i].GrNr > ngtot || (i > 0 && M[i].GrNr < M[i - 1].GrNr) || M[i].Type < 0 || M[i].Type > 5) {printf("SUBFIND_HBT: members not in group order\n"); HBT_SF_FAIL(1198); return;}
            gfirst[M[i].GrNr]++;   /* count of group g = GrNr - 1 in slot g + 1 */
        }
        for(long long g = 0; g < ngtot; g++) {gfirst[g + 1] += gfirst[g];}   /* exclusive prefix sums: gfirst[0] = 0, gfirst[ngtot] = nm */

        /* previous catalogue: the nearest earlier one that has subhaloes (a FOF-only or a later-time file is passed over) */
        for(int k : hbt_previous_catalogues(num))
        {
            if(prevnum >= 0) {break;}
            snprintf(fname, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/groups_%03d/fof_subhalo_tab_%03d.hdf5", All.OutputDir, k, k);
            FILE *fd = fopen(fname, "r"); if(!fd) {continue;}
            fclose(fd);
            nprev = hbt_sf_read_previous(fname, All.Time, tk, tsub, trank, sublen);
            if(hbt_sf_err) {return;}
            if(nprev > 0) {prevnum = k;}
        }
        /* every member is one of: previous subhalo by its own key / through an ancestor; itself unbound in a previous group; ancestor unbound
           in a previous group; not in the previous groups (new, or it or its ancestors were outside all groups) */
        std::vector<long long> psub((size_t)nm + 1, HBT_NONE), psize((size_t)nm + 1, 0); pidxv.assign((size_t)nm + 1, -1);
        for(long long i = 0; i < nm; i++)
        {
            int exact = 0; const long idx = (nprev > 0) ? hbt_history_lookup(tk.data(), (long)tk.size(), hbt_key_make((uint64_t)M[i].ID, (uint64_t)M[i].Child), hp.lineage, &exact) : -1;
            if(idx < 0) {n_new++; continue;}
            if(tsub[idx] == HBT_NONE) {if(exact) {n_unbound++;} else {n_stopped++;} continue;}
            psub[i] = tsub[idx]; psize[i] = sublen[tsub[idx]]; pidxv[i] = idx; if(exact) {n_exact++;} else {n_lineage++;}
        }
        /* every group goes whole to one task: largest first, each to the task with the least work so far (work ~ n log n);
           a group above HBT_LARGE_GROUP_FACTOR x particles / tasks is "large" (counted here) */
        target.assign((size_t)ngtot + 1, 0);
        std::vector<long long> order((size_t)ngtot);
        for(long long g = 0; g < ngtot; g++) {order[g] = g;}
        std::sort(order.begin(), order.end(), [&gfirst](long long a, long long b) {const long long la = gfirst[a + 1] - gfirst[a], lb = gfirst[b + 1] - gfirst[b]; return (la != lb) ? (la > lb) : (a < b);});
        std::vector<std::pair<double, int> > heap(NTask);
        for(int t = 0; t < NTask; t++) {heap[t] = std::make_pair(0., t);}
        auto worse = [](const std::pair<double, int> &a, const std::pair<double, int> &b) {return (a.first != b.first) ? (a.first > b.first) : (a.second > b.second);};
        std::make_heap(heap.begin(), heap.end(), worse);
        const double large = (HBT_LARGE_GROUP_FACTOR) * (double)All.TotNumPart / NTask;
        for(long long j = 0; j < ngtot; j++)
        {
            const long long g = order[j]; const double len = (double)(gfirst[g + 1] - gfirst[g]);
            if(len > large) {nlarge++;}
            std::pop_heap(heap.begin(), heap.end(), worse); std::pair<double, int> &b = heap.back();
            target[g] = b.second; b.first += len * log2(len + 2.); cnt[b.second] += (int)len;
            std::push_heap(heap.begin(), heap.end(), worse);
        }
        long long run = 0; for(int t = 0; t < NTask; t++) {dsp[t] = (int)run; run += cnt[t];}
        std::vector<int> cur(dsp); sendbuf.resize((size_t)nm + 1);
        for(long long g = 0; g < ngtot; g++)   /* each task receives its groups in increasing group number */
        {
            for(long long i = gfirst[g]; i < gfirst[g + 1]; i++)
            {
                xmem &x = sendbuf[cur[target[g]]++];
                for(int k = 0; k < 3; k++) {x.pos[k] = M[i].Pos[k]; x.vel[k] = M[i].Vel[k];}
                x.mass = M[i].Mass; x.h = M[i].H; x.u = M[i].U; x.psub = psub[i]; x.psize = psize[i]; x.type = M[i].Type; x.grnr = M[i].GrNr;
            }
        }
    };
    if(ThisTask == 0)
    {
        try {setup();}
        catch(const std::bad_alloc &) {printf("SUBFIND_HBT: out of memory on task 0 during setup\n"); HBT_SF_FAIL(1208);}
    }
    {   /* a failure of the set-up on task 0 stops all tasks here, before any of them waits for its groups */
        int err = hbt_sf_err; MPI_Bcast(&err, 1, MPI_INT, 0, MPI_COMM_WORLD);
        if(err) {if(hbt_sf_err == 0) {hbt_sf_err = err;} gizmo_exit_bad_stop_if_requested("hbt_subfind:setup"); return;}
    }
    int mycnt = 0;
    MPI_Scatter(cnt.data(), 1, MPI_INT, &mycnt, 1, MPI_INT, 0, MPI_COMM_WORLD);
    std::vector<xmem> my;
    std::vector<long long> myord, myrank, lps, lpz;
    std::vector<double> lp, lv, lm, lh, lu;
    std::vector<int> lt;
    {
        int alloc_err = 0, alloc_err_all = 0;
        try {
            my.resize((size_t)mycnt + 1);
            myord.resize((size_t)mycnt + 1);
            myrank.assign((size_t)mycnt + 1, HBT_NONE);
            lp.resize(3 * (size_t)mycnt + 3); lv.resize(3 * (size_t)mycnt + 3);
            lm.resize((size_t)mycnt + 1); lh.resize((size_t)mycnt + 1); lu.resize((size_t)mycnt + 1);
            lt.resize((size_t)mycnt + 1); lps.resize((size_t)mycnt + 1); lpz.resize((size_t)mycnt + 1);
        } catch(const std::bad_alloc &) {
            alloc_err = 1;
            my.clear(); myord.clear(); myrank.clear();
            lp.clear(); lv.clear(); lm.clear(); lh.clear(); lu.clear(); lt.clear(); lps.clear(); lpz.clear();
        }
        MPI_Allreduce(&alloc_err, &alloc_err_all, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(alloc_err_all) {
            if(ThisTask == 0) {printf("SUBFIND_HBT: out of memory allocating per-task group buffers\n");}
            HBT_SF_FAIL(1208);
            gizmo_exit_bad_stop_if_requested("hbt_subfind:scatter_alloc");
            return;
        }
    }
    MPI_Datatype xtype; MPI_Type_contiguous((int)sizeof(xmem), MPI_BYTE, &xtype); MPI_Type_commit(&xtype);
    MPI_Scatterv(sendbuf.data(), cnt.data(), dsp.data(), xtype, my.data(), mycnt, xtype, 0, MPI_COMM_WORLD);
    MPI_Type_free(&xtype);
    std::vector<xmem>().swap(sendbuf);
    const double t1 = my_second();

    /* every task: its groups, one after the other */
    struct subrow {long long group, rank, prev; int from_pool; hbt_subhalo_props p; unsigned long long mbid, mbchild; long long off[6];};
    std::vector<subrow> mysubs;
    long long cnts[5] = {0, 0, 0, 0, 0};   /* candidates, too short, dissolved, failed unbindings, bound members */
    {
        for(int i = 0; i < mycnt; i++)
        {
            for(int k = 0; k < 3; k++) {lp[3 * i + k] = my[i].pos[k]; lv[3 * i + k] = my[i].vel[k];}
            lm[i] = my[i].mass; lh[i] = my[i].h; lu[i] = my[i].u; lt[i] = my[i].type; lps[i] = my[i].psub; lpz[i] = my[i].psize;
        }
        std::vector<long> idx;
        /* large groups: processed after the others by the task holding the group with the tasks taking part (hbt_coll_takes_part),
           which serve it (hbt_collective_mpi.h; in a CPU build bitwise the one-task result) */
        const double large = (HBT_LARGE_GROUP_FACTOR) * (double)All.TotNumPart / NTask;
        hbt_coll_params cpar; cpar.up = up; cpar.gp = gp; cpar.tp = tp; cpar.coll_min = (long)large;
        /* one group: members [f, f + n) of this task's arrays; collective: with the other tasks serving */
        auto process = [&](long f, long n, long long grnr, bool collective, MPI_Comm ccomm)
        {
            hbt_particles q; q.pos = lp.data() + 3 * f; q.vel = lv.data() + 3 * f; q.mass = lm.data() + f; q.h = lh.data() + f; q.utherm = lu.data() + f;
            hbt_group_result r; hbt_group_runner runner;
            try {
                if((long)idx.size() < n) {const long o = (long)idx.size(); idx.resize(n); for(long i = o; i < n; i++) {idx[i] = i;}}
                if(collective) {runner = hbt_coll_owner(ccomm, cpar, phi, q);}
            } catch(const std::bad_alloc &) {
                if(collective) {
                    int owner; MPI_Comm_rank(ccomm, &owner);
                    const std::vector<std::vector<long> > sets;
                    std::vector<hbt_set_outcome> out;
                    hbt_coll_cands(ccomm, owner, cpar, phi, &q, &sets, &out);
                    const std::vector<long> pool;
                    hbt_set_outcome pool_out;
                    hbt_coll_set(ccomm, owner, cpar, phi, &q, &pool, &pool_out);
                }
                r.nfail = 1;
            }
            if(r.nfail == 0) {hbt_process_group(gp, up, tp, q, idx.data(), n, lps.data() + f, lpz.data() + f, phi, n, r, collective ? &runner : nullptr);}
            cnts[0] += r.ncand; cnts[1] += r.ncand_short; cnts[2] += r.ncand_lost; cnts[3] += r.nfail;
            try {
                for(long s = 0; s < r.nsub(); s++)
                {
                    subrow row; memset(&row, 0, sizeof(row)); row.group = grnr - 1; row.rank = s; row.prev = r.prev_nr[s]; row.from_pool = r.from_pool[s];
                    hbt_subhalo_properties(up, q, idx.data(), lt.data() + f, r.order.data() + r.first[s], r.len[s], r.pot.data(), r.energy.data(), row.p);
                    long long rk = 0;
                    for(long j = r.first[s]; j < r.first[s] + r.len[s]; j++) {if((1 << lt[f + r.order[j]]) & (HBT_RANK_TYPES)) {myrank[f + j] = rk++;}}
                    cnts[4] += r.len[s]; mysubs.push_back(row);
                }
            } catch(const std::bad_alloc &) {cnts[3]++;}
            if(r.order.empty()) {for(long j = 0; j < n; j++) {myord[f + j] = j;}}
            else {for(long j = 0; j < n; j++) {myord[f + j] = r.order[j];}}
        };
        std::vector<long long> lgr;   /* group numbers (1-based) of the large groups, in increasing order */
        if(NTask > 1)
        {
            long long nl = 0;
            if(ThisTask == 0)
            {
                for(long long g = 0; g < ngtot; g++) {if((double)(gfirst[g + 1] - gfirst[g]) > large) {lgr.push_back(g + 1);}}
                nl = (long long)lgr.size();
            }
            MPI_Bcast(&nl, 1, MPI_LONG_LONG, 0, MPI_COMM_WORLD); lgr.resize(nl);
            if(nl > 0) {MPI_Bcast(lgr.data(), (int)nl, MPI_LONG_LONG, 0, MPI_COMM_WORLD);}
        }
        auto is_large = [&lgr](long long g) {return std::binary_search(lgr.begin(), lgr.end(), g);};
        std::vector<std::pair<long, long> > mylarge;   /* this task's large groups: first member, length */
        for(long f = 0; f < mycnt;)
        {
            long e = f; while(e < mycnt && my[e].grnr == my[f].grnr) {e++;}
            if(is_large(my[f].grnr)) {mylarge.push_back(std::make_pair(f, e - f));}
            else {process(f, e - f, my[f].grnr, false, MPI_COMM_NULL);}
            f = e;
        }
        size_t k = 0;
        for(long long g : lgr)
        {
            /* owner: the task holding the group */
            long long info[3] = {-1, 0, 0};   /* owner, first member there, length */
            if(k < mylarge.size() && my[mylarge[k].first].grnr == g) {info[0] = ThisTask; info[1] = mylarge[k].first; info[2] = mylarge[k].second;}
            long long inf[3]; MPI_Allreduce(info, inf, 3, MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
            const int own = (int)inf[0];
            /* the tasks whose node memory holds the replicated sources (owner always) */
            const bool part = hbt_coll_takes_part(inf[2], own);
            MPI_Comm sub; MPI_Comm_split(MPI_COMM_WORLD, part ? 0 : MPI_UNDEFINED, ThisTask, &sub);
            if(!part) {continue;}
            int srank, ssize, sown, mine = -1; MPI_Comm_rank(sub, &srank); MPI_Comm_size(sub, &ssize);
            if(own == ThisTask) {mine = srank;}
            MPI_Allreduce(&mine, &sown, 1, MPI_INT, MPI_MAX, sub);
            if(own == ThisTask)
            {
                printf("SUBFIND_HBT: large group %lld with %lld members on %d of %d tasks\n", g, inf[2], ssize, NTask); fflush(stdout);
                k++; process((long)inf[1], (long)inf[2], g, ssize > 1, sub);
            }
            else {hbt_coll_serve(sub, sown, cpar, phi);}
            MPI_Comm_free(&sub);
        }
    }
    const double t2 = my_second();
    /* results to task 0 */
    std::vector<long long> allord, allrank; std::vector<char> gsubs; long long tot[5] = {0, 0, 0, 0, 0}; double tmine = timediff(t1, t2), tmaxall = 0, tsumall = 0;
    if(ThisTask == 0) {allord.resize((size_t)nm + 1); allrank.resize((size_t)nm + 1);}
    MPI_Gatherv(myord.data(), mycnt, MPI_LONG_LONG, allord.data(), cnt.data(), dsp.data(), MPI_LONG_LONG, 0, MPI_COMM_WORLD);
    MPI_Gatherv(myrank.data(), mycnt, MPI_LONG_LONG, allrank.data(), cnt.data(), dsp.data(), MPI_LONG_LONG, 0, MPI_COMM_WORLD);
    hbt_sf_gather(mysubs.data(), (long)mysubs.size(), sizeof(subrow), gsubs);
    MPI_Reduce(cnts, tot, 5, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&tmine, &tmaxall, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD); MPI_Reduce(&tmine, &tsumall, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

    /* task 0: results back into global member order (each task's block holds its groups in increasing group number) */
    const long long ncand = tot[0], nshort = tot[1], nlost = tot[2], nfail = tot[3], nbound = tot[4];
    std::vector<long long> outorder((size_t)nm + 1), outrank((size_t)nm + 1, HBT_NONE);
    if(ThisTask == 0)
    {
        std::vector<long long> cur(NTask); for(int t = 0; t < NTask; t++) {cur[t] = dsp[t];}
        for(long long g = 0; g < ngtot; g++)
        {
            const long long f = gfirst[g], n = gfirst[g + 1] - f; long long &c = cur[target[g]];
            for(long long j = 0; j < n; j++) {outorder[f + j] = f + allord[c + j]; outrank[f + j] = allrank[c + j];}
            c += n;
        }
    }
    std::vector<subrow> subs; std::vector<long long> gfirstsub((size_t)ngtot + 1, -1), gnsub((size_t)ngtot + 1, 0);
    if(ThisTask == 0)
    {
        const long long nsall = (nbound > 0) ? (long long)(gsubs.size() / sizeof(subrow)) : 0;
        const subrow *S = (const subrow *)gsubs.data();
        subs.assign(S, S + nsall);
        std::sort(subs.begin(), subs.end(), [](const subrow &a, const subrow &b) {return (a.group != b.group) ? (a.group < b.group) : (a.rank < b.rank);});
        for(size_t s = 0; s < subs.size(); s++)
        {
            const long long g = subs[s].group; if(gnsub[g]++ == 0) {gfirstsub[g] = (long long)s;}
            const long long f = gfirst[g];
            subs[s].mbid = (unsigned long long)M[f + subs[s].p.mostbound].ID; subs[s].mbchild = (unsigned long long)M[f + subs[s].p.mostbound].Child;
        }
    }
    /* task 0: group properties in double from the members; GroupVel is the mean internal velocity, as GADGET-4 writes it (fof/fof.cc: no conversion) */
    const size_t ng = (size_t)ngtot;
    std::vector<long long> len, first, nsubs;
    std::vector<double> gm, gmt, cm, gv;
    std::vector<float> gs;
    enum {HBT_NSO = 4};
    std::vector<double> som, sor, gpos;
    long long so_rounds = 0; double so_rho[HBT_NSO] = {0, 0, 0, 0};
    if(3 * ngtot > INT_MAX / 2)
    {
        if(ThisTask == 0) {printf("SUBFIND_HBT: %lld groups exceed MPI int-count limit for spherical-overdensity search\n", ngtot);}
        HBT_SF_FAIL(1207);
        gizmo_exit_bad_stop_if_requested("hbt_subfind:so_count");
        return;
    }
    {
        std::vector<double> guess, mfloor;
        int so_err = 0, so_err_all = 0;
        try {
            len.resize(ng + 1); first.resize(ng + 1); nsubs.resize(ng + 1);
            gm.resize(ng + 1); gmt.resize(6 * ng + 6);
            cm.resize(3 * ng + 3); gv.resize(3 * ng + 3); gs.resize(ng + 1);
            som.resize(HBT_NSO * ng + 1); sor.resize(HBT_NSO * ng + 1);
            gpos.resize(3 * ng + 3); guess.resize(ng + 1); mfloor.resize(ng + 1);
        } catch(const std::bad_alloc &) {so_err = 1;}
        MPI_Allreduce(&so_err, &so_err_all, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if(so_err_all)
        {
            if(ThisTask == 0) {printf("SUBFIND_HBT: out of memory allocating group property or spherical-overdensity buffers\n");}
            HBT_SF_FAIL(1208);
            gizmo_exit_bad_stop_if_requested("hbt_subfind:so_alloc");
            return;
        }
        if(ThisTask == 0)
        {
            for(size_t g = 0; g < ng; g++)
            {
                const long long f = gfirst[g], e = gfirst[g + 1]; double m = 0, sx[3] = {0, 0, 0}, sv[3] = {0, 0, 0};
                for(long long i = f; i < e; i++)
                {
                    m += mass[i]; gmt[6 * g + type[i]] += mass[i];
                    double dx[3]; for(int k = 0; k < 3; k++) {dx[k] = pos[3 * i + k] - pos[3 * f + k];}
                    box_nearest_image(dx[0], dx[1], dx[2], -1);
                    for(int k = 0; k < 3; k++) {sx[k] += mass[i] * dx[k]; sv[k] += mass[i] * vel[3 * i + k];}
                }
                len[g] = e - f; first[g] = gfirstsub[g]; nsubs[g] = gnsub[g]; gm[g] = m; gs[g] = SFR[g];
                for(int k = 0; k < 3; k++)
                {
                    double c = pos[3 * f + k] + sx[k] / m; if(box > 0) {if(c < 0) {c += box;} else if(c >= box) {c -= box;}}
                    cm[3 * g + k] = c; gv[3 * g + k] = sv[k] / m; gpos[3 * g + k] = (gnsub[g] > 0) ? subs[gfirstsub[g]].p.pos[k] : c;
                }
            }
        }
        /* Spherical-overdensity masses about the group positions (comoving densities). */
        const double pi = 3.14159265358979323846, hub = All.ComovingIntegrationOn ? hubble_function(All.Time) : All.Hubble_H0_CodeUnits, a3 = All.ComovingIntegrationOn ? All.Time * All.Time * All.Time : 1.;
        const double rhocrit = 3. * hub * hub / (8. * pi * All.G) * a3, rhomean = All.OmegaMatter * 3. * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits / (8. * pi * All.G);
        if(rhocrit > 0) {so_rho[0] = 200. * rhocrit; so_rho[3] = 500. * rhocrit;}
        if(rhomean > 0) {so_rho[1] = 200. * rhomean;}
        if(rhocrit > 0 && rhomean > 0)
        {
            const double x = rhomean / rhocrit - 1.;   /* Omega_matter(z) - 1 */
            so_rho[2] = (18. * pi * pi + 82. * x - 39. * x * x) * rhocrit;
        }
        /* GADGET-4: groups without subhalo get 0; floor 5 mean particle masses */
        for(size_t g = 0; g < ng; g++) {if(nsubs[g] > 0) {guess[g] = gm[g];} if(len[g] > 0) {mfloor[g] = 5. * gm[g] / (double)len[g];}}
        hbt_sf_overdensity(ngtot, gpos, guess, mfloor, so_rho, HBT_NSO, box, som, sor, &so_rounds);
    }
    const double t3 = my_second();
    auto finish = [&]() -> void
    {
    printf("SUBFIND_HBT: spherical-overdensity masses of %lld groups over all particles: %lld rounds, %g s\n", ngtot, so_rounds, timediff(t2, t3));
    printf("SUBFIND_HBT: %lld groups on %d tasks, %lld above %g members (factor %g x particles / tasks); unbinding: longest task %g s, sum over tasks %g s; set-up on task 0 %g s\n",
           ngtot, NTask, nlarge, (HBT_LARGE_GROUP_FACTOR) * (double)All.TotNumPart / NTask, (double)(HBT_LARGE_GROUP_FACTOR), tmaxall, tsumall, timediff(t0, t1));

    /* per-type lists in output order, offsets of groups and subhaloes into them */
    const size_t ns = subs.size();
    std::vector<std::vector<unsigned long long> > lid(6), lch(6); std::vector<std::vector<long long> > lrank(6), lrankall(6);   /* rank over the type mask; rank over all members of the subhalo */
    std::vector<long long> goff(6 * ng + 6, 0), glen(6 * ng + 6, 0), run(6, 0);
    {
        size_t s = 0;
        for(size_t g = 0; g < ng; g++)
        {
            for(int t = 0; t < 6; t++) {goff[6 * g + t] = run[t];}
            long long j = gfirst[g];
            for(long long k = 0; k < gnsub[g]; k++, s++)
            {
                for(int t = 0; t < 6; t++) {subs[s].off[t] = run[t];}
                for(long long c = 0; c < subs[s].p.len; c++, j++) {const hbt_member_t &m = M[outorder[j]]; lid[m.Type].push_back(m.ID); lch[m.Type].push_back(m.Child); lrank[m.Type].push_back(outrank[j]); lrankall[m.Type].push_back(c); run[m.Type]++;}
            }
            for(; j < gfirst[g + 1]; j++) {const hbt_member_t &m = M[outorder[j]]; lid[m.Type].push_back(m.ID); lch[m.Type].push_back(m.Child); lrank[m.Type].push_back(HBT_NONE); lrankall[m.Type].push_back(HBT_NONE); run[m.Type]++;}
            for(int t = 0; t < 6; t++) {glen[6 * g + t] = run[t] - goff[6 * g + t];}
        }
    }

    /* link files of an earlier catalogue with this number no longer fit its numbering: replaced or removed at the commit below */
    char dnn[DEFAULT_PATH_BUFFERSIZE_TOUSE], pnn[DEFAULT_PATH_BUFFERSIZE_TOUSE];
    snprintf(dnn, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/groups_%03d/subhalo_desc_%03d.hdf5", All.OutputDir, num, num);
    snprintf(pnn, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/groups_%03d/subhalo_prog_%03d.hdf5", All.OutputDir, num, num);
    snprintf(fname, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/groups_%03d/fof_subhalo_tab_%03d.hdf5", All.OutputDir, num, num);
    /* every file goes to <name>.tmp first; when the catalogue and both link files are complete they are renamed, then the index
       line is added; a failure removes the temporary files and leaves the earlier state (an overwritten link file is restored) */
    std::string tcat = std::string(fname) + ".tmp", lfin[2], ltmp[2];
    const hid_t file = H5Fcreate(tcat.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if(file < 0) {printf("SUBFIND_HBT: cannot create %s\n", fname); HBT_SF_FAIL(1199); return;}
    {
        const hid_t hd = hbt_sf_grp(file, "/Header");
        long long one = 1, nsl = (long long)ns, pn = prevnum, mask = HBT_RANK_TYPES, dl = All.DesLinkNgb; double redshift = All.ComovingIntegrationOn ? 1. / All.Time - 1. : 0, theta = tp.theta;
        hbt_sf_attr(hd, "Ngroups_ThisFile", H5T_NATIVE_LLONG, &ngtot); hbt_sf_attr(hd, "Ngroups_Total", H5T_NATIVE_LLONG, &ngtot);
        hbt_sf_attr(hd, "Nsubhalos_ThisFile", H5T_NATIVE_LLONG, &nsl); hbt_sf_attr(hd, "Nsubhalos_Total", H5T_NATIVE_LLONG, &nsl);
        hbt_sf_attr(hd, "Nids_ThisFile", H5T_NATIVE_LLONG, &nm); hbt_sf_attr(hd, "Nids_Total", H5T_NATIVE_LLONG, &nm); hbt_sf_attr(hd, "NumFiles", H5T_NATIVE_LLONG, &one);
        hbt_sf_attr(hd, "Time", H5T_NATIVE_DOUBLE, &All.Time); hbt_sf_attr(hd, "Redshift", H5T_NATIVE_DOUBLE, &redshift);
        hbt_sf_attr(hd, "BoxSize", H5T_NATIVE_DOUBLE, &All.BoxSize); hbt_sf_attr(hd, "HubbleParam", H5T_NATIVE_DOUBLE, &All.HubbleParam);
        hbt_sf_attr(hd, "PreviousCatalogueNumber", H5T_NATIVE_LLONG, &pn); hbt_sf_attr(hd, "SubhaloRankTypeMask", H5T_NATIVE_LLONG, &mask);
        hbt_sf_attr(hd, "DesLinkNgb", H5T_NATIVE_LLONG, &dl); hbt_sf_attr(hd, "TreeTheta", H5T_NATIVE_DOUBLE, &theta);
        {   /* the largest gravitational kernel radius (comoving) of the members of each type, as the unbinding used it */
            double hmax[6] = {0, 0, 0, 0, 0, 0}; for(long long i = 0; i < nm; i++) {if(M[i].H > hmax[M[i].Type]) {hmax[M[i].Type] = M[i].H;}}
            const hsize_t six = 6; const hid_t sp6 = H5Screate_simple(1, &six, NULL), at = (sp6 >= 0) ? H5Acreate2(hd, "SofteningMaxType", H5T_NATIVE_DOUBLE, sp6, H5P_DEFAULT, H5P_DEFAULT) : -1;
            if(at < 0 || H5Awrite(at, H5T_NATIVE_DOUBLE, hmax) < 0) {printf("SUBFIND_HBT: cannot write attribute SofteningMaxType\n"); HBT_SF_FAIL(1193);}
            if(at >= 0) {H5Aclose(at);}
            if(sp6 >= 0) {H5Sclose(sp6);}
        }
        const long long n_with = n_exact + n_lineage;
        hbt_sf_attr(hd, "MembersWithPreviousSubhalo", H5T_NATIVE_LLONG, &n_with); hbt_sf_attr(hd, "MembersWithPreviousSubhaloByLineage", H5T_NATIVE_LLONG, &n_lineage);
        hbt_sf_attr(hd, "MembersPreviouslyUnbound", H5T_NATIVE_LLONG, &n_unbound); hbt_sf_attr(hd, "MembersLineageStoppedAtUnboundAncestor", H5T_NATIVE_LLONG, &n_stopped);
        hbt_sf_attr(hd, "MembersNotInPreviousGroups", H5T_NATIVE_LLONG, &n_new);
        hbt_sf_attr(hd, "Candidates", H5T_NATIVE_LLONG, &ncand); hbt_sf_attr(hd, "CandidatesTooShort", H5T_NATIVE_LLONG, &nshort); hbt_sf_attr(hd, "CandidatesDissolved", H5T_NATIVE_LLONG, &nlost);
        hbt_sf_attr(hd, "FailedUnbindings", H5T_NATIVE_LLONG, &nfail);   /* always 0: a failed unbinding stops the run before the write */
        const char *gv = "GroupVel: mass-weighted mean of the internal velocity (as GADGET-4's GroupVel); SubhaloVel, SubhaloVelDisp: physical; positions comoving; SubhaloHalfmassRad(Type): physical (as GADGET-4)";
        {const hid_t st = H5Tcopy(H5T_C_S1); H5Tset_size(st, strlen(gv) + 1); hbt_sf_attr(hd, "VelocityConvention", st, gv); H5Tclose(st);}
        hbt_sf_gclose(hd);
    }
    {
        const hid_t gg = hbt_sf_grp(file, "/Group");
        hbt_sf_wr(gg, "GroupLen", H5T_NATIVE_LLONG, len.data(), ng, 1); hbt_sf_wr(gg, "GroupLenType", H5T_NATIVE_LLONG, glen.data(), ng, 6); hbt_sf_wr(gg, "GroupOffsetType", H5T_NATIVE_LLONG, goff.data(), ng, 6);
        hbt_sf_wr(gg, "GroupMass", H5T_NATIVE_DOUBLE, gm.data(), ng, 1); hbt_sf_wr(gg, "GroupMassType", H5T_NATIVE_DOUBLE, gmt.data(), ng, 6);
        hbt_sf_wr(gg, "GroupCM", H5T_NATIVE_DOUBLE, cm.data(), ng, 3); hbt_sf_wr(gg, "GroupPos", H5T_NATIVE_DOUBLE, gpos.data(), ng, 3); hbt_sf_wr(gg, "GroupVel", H5T_NATIVE_DOUBLE, gv.data(), ng, 3);
        hbt_sf_wr(gg, "GroupSFR", H5T_NATIVE_FLOAT, gs.data(), ng, 1);
        {
            const char *nm_[HBT_NSO] = {"Crit200", "Mean200", "TopHat200", "Crit500"}; std::vector<double> col(ng + 1);
            for(int d = 0; d < HBT_NSO; d++)
            {
                char name[64];
                for(size_t g = 0; g < ng; g++) {col[g] = som[HBT_NSO * g + d];}
                snprintf(name, 64, "Group_M_%s", nm_[d]); hbt_sf_wr(gg, name, H5T_NATIVE_DOUBLE, col.data(), ng, 1);
                for(size_t g = 0; g < ng; g++) {col[g] = sor[HBT_NSO * g + d];}
                snprintf(name, 64, "Group_R_%s", nm_[d]); hbt_sf_wr(gg, name, H5T_NATIVE_DOUBLE, col.data(), ng, 1);   /* comoving */
            }
        }
        hbt_sf_wr(gg, "GroupFirstSub", H5T_NATIVE_LLONG, first.data(), ng, 1); hbt_sf_wr(gg, "GroupNsubs", H5T_NATIVE_LLONG, nsubs.data(), ng, 1);
        hbt_sf_gclose(gg);
    }
    {
        std::vector<long long> i1(ns + 1), i6(6 * ns + 6), o6(6 * ns + 6), gr(ns + 1), rk(ns + 1), pr(ns + 1), fp(ns + 1), par(ns + 1, 0); std::vector<unsigned long long> mb(ns + 1), mc(ns + 1);
        std::vector<double> d1(ns + 1), d6(6 * ns + 6), p3(3 * ns + 3), c3(3 * ns + 3), v3(3 * ns + 3), vd(ns + 1), hr(ns + 1), h6(6 * ns + 6);
        for(size_t s = 0; s < ns; s++)
        {
            const subrow &r = subs[s]; i1[s] = r.p.len; d1[s] = r.p.mass; gr[s] = r.group; rk[s] = r.rank; pr[s] = r.prev; fp[s] = r.from_pool; mb[s] = r.mbid; mc[s] = r.mbchild; vd[s] = r.p.veldisp; hr[s] = up.fac_comov_to_phys * r.p.halfmassrad;   /* half-mass radii physical, as GADGET-4 writes them */
            for(int t = 0; t < 6; t++) {i6[6 * s + t] = r.p.lentype[t]; o6[6 * s + t] = r.off[t]; d6[6 * s + t] = r.p.masstype[t]; h6[6 * s + t] = up.fac_comov_to_phys * r.p.halfmassradtype[t];}
            for(int k = 0; k < 3; k++) {p3[3 * s + k] = r.p.pos[k]; c3[3 * s + k] = r.p.cm[k]; v3[3 * s + k] = r.p.vel[k];}
        }
        const hid_t sg = hbt_sf_grp(file, "/Subhalo");
        hbt_sf_wr(sg, "SubhaloLen", H5T_NATIVE_LLONG, i1.data(), ns, 1); hbt_sf_wr(sg, "SubhaloLenType", H5T_NATIVE_LLONG, i6.data(), ns, 6); hbt_sf_wr(sg, "SubhaloOffsetType", H5T_NATIVE_LLONG, o6.data(), ns, 6);
        hbt_sf_wr(sg, "SubhaloMass", H5T_NATIVE_DOUBLE, d1.data(), ns, 1); hbt_sf_wr(sg, "SubhaloMassType", H5T_NATIVE_DOUBLE, d6.data(), ns, 6);
        hbt_sf_wr(sg, "SubhaloPos", H5T_NATIVE_DOUBLE, p3.data(), ns, 3); hbt_sf_wr(sg, "SubhaloCM", H5T_NATIVE_DOUBLE, c3.data(), ns, 3); hbt_sf_wr(sg, "SubhaloVel", H5T_NATIVE_DOUBLE, v3.data(), ns, 3);
        hbt_sf_wr(sg, "SubhaloVelDisp", H5T_NATIVE_DOUBLE, vd.data(), ns, 1); hbt_sf_wr(sg, "SubhaloHalfmassRad", H5T_NATIVE_DOUBLE, hr.data(), ns, 1); hbt_sf_wr(sg, "SubhaloHalfmassRadType", H5T_NATIVE_DOUBLE, h6.data(), ns, 6);
        hbt_sf_wr(sg, "SubhaloIDMostbound", H5T_NATIVE_ULLONG, mb.data(), ns, 1); hbt_sf_wr(sg, "SubhaloChildIDMostbound", H5T_NATIVE_ULLONG, mc.data(), ns, 1);
        hbt_sf_wr(sg, "SubhaloGroupNr", H5T_NATIVE_LLONG, gr.data(), ns, 1); hbt_sf_wr(sg, "SubhaloRankInGr", H5T_NATIVE_LLONG, rk.data(), ns, 1); hbt_sf_wr(sg, "SubhaloParentRank", H5T_NATIVE_LLONG, par.data(), ns, 1);
        hbt_sf_wr(sg, "SubhaloNrPrev", H5T_NATIVE_LLONG, pr.data(), ns, 1); hbt_sf_wr(sg, "SubhaloFromBackground", H5T_NATIVE_LLONG, fp.data(), ns, 1);
        hbt_sf_gclose(sg);
    }
    {
        const hid_t gi = hbt_sf_grp(file, "/IDs");
        for(int t = 0; t < 6; t++)
        {
            if(lid[t].empty()) {continue;}
            char name[64]; snprintf(name, 64, "PartType%d", t);
            const hid_t gt = hbt_sf_grp(gi, name);
            hbt_sf_wr(gt, "ParticleIDs", H5T_NATIVE_ULLONG, lid[t].data(), lid[t].size(), 1); hbt_sf_wr(gt, "ParticleChildIDsNumber", H5T_NATIVE_ULLONG, lch[t].data(), lch[t].size(), 1);
            hbt_sf_wr(gt, "SubhaloRank", H5T_NATIVE_LLONG, lrank[t].data(), lrank[t].size(), 1); hbt_sf_wr(gt, "SubhaloRankAll", H5T_NATIVE_LLONG, lrankall[t].data(), lrankall[t].size(), 1);
            hbt_sf_gclose(gt);
        }
        hbt_sf_gclose(gi);
    }
    hbt_sf_fclose(file, fname);
    if(hbt_sf_err) {remove(tcat.c_str()); return;}   /* an incomplete catalogue is neither kept nor registered */

    /* descendant and progenitor links between the previous catalogue and this one (GADGET-4's mergertree step and file names): the same
       code and rank definition on the fly and in a snapshot run; equal scores go to the pair sharing more mass, then to the lower number */
    long long nwithdesc = 0, nwithprog = 0, ndescfb = 0, nprogfb = 0, nrows = 0;
    if(nprev > 0)
    {
        std::vector<long long> ps, pr, cs, cr, pra, cra; std::vector<double> ms; std::vector<long> ridx;
        for(size_t g = 0; g < ng; g++)
        {
            long long j = gfirst[g];
            for(long long k = 0; k < gnsub[g]; k++)
            {
                const long long sn = gfirstsub[g] + k;
                for(long long c = 0; c < subs[sn].p.len; c++, j++)
                {
                    const long long i = outorder[j]; const long ix = pidxv[i];
                    if(ix < 0) {continue;}
                    ps.push_back(tsub[ix]); pr.push_back(hbt_sf_mask_rank(trank[ix])); pra.push_back(hbt_sf_all_rank(trank[ix]));
                    cs.push_back(sn); cr.push_back(outrank[j]); cra.push_back(c); ms.push_back(M[i].Mass); ridx.push_back(ix);
                }
            }
        }
        nrows = (long long)ps.size();
        std::vector<long long> carriers(ps.size() + 1), count(tk.size() + 1); std::vector<long> work(ps.size() + 1);
        hbt_history_carrier_counts(ridx.data(), (long)ridx.size(), (long)tk.size(), count.data(), carriers.data());
        std::vector<long long> desc(nprev + 1), fdesc(nprev + 1), nxprog(nprev + 1), prog(ns + 1), fprog(ns + 1), nxdesc(ns + 1), pnr(nprev + 1), cnr(ns + 1), dfl(nprev + 1), pfl(ns + 1);
        std::vector<char> dfb(nprev + 1, 0), pfb(ns + 1, 0);
        if(hbt_descendant_links_ext(hp, ps.data(), pr.data(), cs.data(), cr.data(), carriers.data(), ms.data(), pra.data(), cra.data(), (long)ps.size(), nprev, (long long)ns,
                                    desc.data(), fdesc.data(), nxprog.data(), prog.data(), fprog.data(), nxdesc.data(), dfb.data(), pfb.data(), work.data()) != 0)
        {printf("SUBFIND_HBT: descendant links: subhalo number out of range\n"); HBT_SF_FAIL(1200); remove(tcat.c_str()); return;}
        for(long long q = 0; q < nprev; q++) {pnr[q] = q; dfl[q] = dfb[q]; nwithdesc += (desc[q] != HBT_NONE); ndescfb += dfb[q];}
        for(size_t q = 0; q < ns; q++) {cnr[q] = (long long)q; pfl[q] = pfb[q]; nwithprog += (prog[q] != HBT_NONE); nprogfb += pfb[q];}
        for(int which = 0; which < 2; which++)
        {
            char lname[DEFAULT_PATH_BUFFERSIZE_TOUSE]; const int nn = which ? num : prevnum; const long long nobj = which ? (long long)ns : nprev, other = which ? prevnum : num;
            snprintf(lname, DEFAULT_PATH_BUFFERSIZE_TOUSE, "%s/groups_%03d/subhalo_%s_%03d.hdf5", All.OutputDir, nn, which ? "prog" : "desc", nn);
            lfin[which] = lname; ltmp[which] = lfin[which] + ".tmp";
            const hid_t lf = H5Fcreate(ltmp[which].c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
            if(lf < 0) {printf("SUBFIND_HBT: cannot create %s\n", lname); HBT_SF_FAIL(1201); remove(tcat.c_str()); if(which) {remove(ltmp[0].c_str());} return;}
            const hid_t lh = hbt_sf_grp(lf, "/Header"); long long one = 1, mask = HBT_RANK_TYPES, ntr = hp.ntrack, fb = hp.fallback;
            hbt_sf_attr(lh, "Nsubhalos_ThisFile", H5T_NATIVE_LLONG, &nobj); hbt_sf_attr(lh, "Nsubhalos_Total", H5T_NATIVE_LLONG, &nobj); hbt_sf_attr(lh, "NumFiles", H5T_NATIVE_LLONG, &one);
            hbt_sf_attr(lh, which ? "ProgenitorCatalogueNumber" : "DescendantCatalogueNumber", H5T_NATIVE_LLONG, &other);
            hbt_sf_attr(lh, "SubhaloRankTypeMask", H5T_NATIVE_LLONG, &mask); hbt_sf_attr(lh, "NumMostBoundTracked", H5T_NATIVE_LLONG, &ntr); hbt_sf_attr(lh, "Fallback", H5T_NATIVE_LLONG, &fb);
            hbt_sf_gclose(lh);
            const hid_t lg = hbt_sf_grp(lf, "/Subhalo");
            if(which == 0)
            {
                hbt_sf_wr(lg, "SubhaloNr", H5T_NATIVE_LLONG, pnr.data(), nprev, 1); hbt_sf_wr(lg, "DescSubhaloNr", H5T_NATIVE_LLONG, desc.data(), nprev, 1);
                hbt_sf_wr(lg, "FirstDescSubhaloNr", H5T_NATIVE_LLONG, fdesc.data(), nprev, 1); hbt_sf_wr(lg, "NextProgSubhaloNr", H5T_NATIVE_LLONG, nxprog.data(), nprev, 1);
                hbt_sf_wr(lg, "DescByFallback", H5T_NATIVE_LLONG, dfl.data(), nprev, 1);
            }
            else
            {
                hbt_sf_wr(lg, "SubhaloNr", H5T_NATIVE_LLONG, cnr.data(), ns, 1); hbt_sf_wr(lg, "ProgSubhaloNr", H5T_NATIVE_LLONG, prog.data(), ns, 1);
                hbt_sf_wr(lg, "FirstProgSubhaloNr", H5T_NATIVE_LLONG, fprog.data(), ns, 1); hbt_sf_wr(lg, "NextDescSubhaloNr", H5T_NATIVE_LLONG, nxdesc.data(), ns, 1);
                hbt_sf_wr(lg, "ProgByFallback", H5T_NATIVE_LLONG, pfl.data(), ns, 1);
            }
            hbt_sf_gclose(lg); hbt_sf_fclose(lf, lname);
            if(hbt_sf_err) {remove(ltmp[which].c_str()); if(which) {remove(ltmp[0].c_str());} remove(tcat.c_str()); return;}
        }
        printf("SUBFIND_HBT: links %03d -> %03d: %lld of %lld previous subhaloes have a descendant (%lld by fallback), %lld of %lld current ones a progenitor (%lld by fallback); %lld shared members\n",
               prevnum, num, nwithdesc, nprev, ndescfb, nwithprog, (long long)ns, nprogfb, nrows);
    }
    {   /* commit: the catalogue, this catalogue's link files (new or stale) and the previous catalogue's descendant file together */
        std::vector<hbt_sf_swap> sw;
        sw.push_back({std::string(fname), tcat, 0});
        sw.push_back({std::string(pnn), lfin[1].empty() ? std::string() : ltmp[1], 0});
        sw.push_back({std::string(dnn), std::string(), 0});
        if(!lfin[0].empty()) {sw.push_back({lfin[0], ltmp[0], 0});}
        if(hbt_sf_commit(sw, num)) {printf("SUBFIND_HBT: cannot complete %s; the earlier files are restored\n", fname); HBT_SF_FAIL(1202); return;}
    }
    printf("SUBFIND_HBT: %s: %lld groups, %lld subhaloes (%lld bound of %lld members), previous catalogue %d with %lld subhaloes\n", fname, ngtot, (long long)ns, nbound, nm, prevnum, nprev);
    printf("SUBFIND_HBT: members with previous subhalo %lld (by lineage %lld), previously unbound %lld, lineage stopped at an unbound ancestor %lld, not in the previous groups %lld\n", n_exact + n_lineage, n_lineage, n_unbound, n_stopped, n_new);
    printf("SUBFIND_HBT: candidates %lld, too short %lld, dissolved %lld; %g s on task 0\n", ncand, nshort, nlost, timediff(t0, my_second()));
    };
    if(ThisTask == 0 && hbt_sf_err == 0 && nfail > 0) {printf("SUBFIND_HBT: %lld failures during group preparation or unbinding: the run stops, no catalogue is written\n", nfail); HBT_SF_FAIL(1206);}
    const int write_err = hbt_sf_err != 0 || nfail > 0 || gizmo_controlled_stop_local_reason() != NULL;
    int write_err_all = 0;
    MPI_Allreduce(&write_err, &write_err_all, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(ThisTask == 0 && write_err_all == 0)
    {
        try {finish();}
        catch(const std::bad_alloc &) {printf("SUBFIND_HBT: out of memory writing catalogue\n"); HBT_SF_FAIL(1208);}
    }
    if(ThisTask == 0) {fflush(stdout);}
    gizmo_exit_bad_stop_if_requested("hbt_subfind:write");   /* all tasks: a failure of the output on task 0 ends the run here */
}

/* ---------- entry points called from begrun, init, run, read_ic and fof (declared in proto.h) ---------- */

/* read_parameter_file: DesLinkNgb and the catalogue-only cadence */
void hbt_check_parameters(void)
{
    if(All.DesLinkNgb > FOF_GROUP_MIN_SIZE || All.DesLinkNgb < 1) /* a subhalo is never smaller than DesLinkNgb, a group never smaller than FOF_GROUP_MIN_SIZE */
    {
        if(ThisTask == 0) {printf("DesLinkNgb = %d must be between 1 and FOF_GROUP_MIN_SIZE = %d (SUBFIND_HBT) \n", All.DesLinkNgb, (int)(FOF_GROUP_MIN_SIZE));} endrun(1);
    }
    if(All.TimeBetOnTheFlySubfind < 0 || (All.ComovingIntegrationOn && All.TimeBetOnTheFlySubfind > 0 && All.TimeBetOnTheFlySubfind <= 1))
    {
        if(ThisTask == 0) {printf("TimeBetOnTheFlySubfind = %g: use 0 (off) or, in a comoving run, a scale-factor ratio above 1 \n", All.TimeBetOnTheFlySubfind);} endrun(1);
    }
}

/* restart from restart files: a changed (or newly switched on) cadence starts one interval from now */
void hbt_restart_parameters(double time_between_catalogues)
{
    if(time_between_catalogues == All.TimeBetOnTheFlySubfind) {return;}
    All.TimeBetOnTheFlySubfind = time_between_catalogues;
    All.TimeNextOnTheFlySubfind = All.ComovingIntegrationOn ? All.Time * All.TimeBetOnTheFlySubfind : All.Time + All.TimeBetOnTheFlySubfind;
}

/* calculate_non_standard_physics: catalogue-only output between snapshots (a denser history than the snapshots give) */
void hbt_run_cadence(void)
{
    if(!(All.TimeBetOnTheFlySubfind > (All.ComovingIntegrationOn ? 1. : 0.) && All.Time >= All.TimeNextOnTheFlySubfind)) {return;}
    const int nr = hbt_next_catalogue_only_number(All.TimeNextOnTheFlySubfind);   /* -1: a snapshot's catalogue was written since the scheduled time */
    if(nr >= 0) {gizmo_full_drift_to(All.Ti_Current); fof_fof(nr);}
    while(All.Time >= All.TimeNextOnTheFlySubfind) {if(All.ComovingIntegrationOn) {All.TimeNextOnTheFlySubfind *= All.TimeBetOnTheFlySubfind;} else {All.TimeNextOnTheFlySubfind += All.TimeBetOnTheFlySubfind;}}
    gizmo_exit_bad_stop_if_requested("run:after_hbt_catalogue");
}

/* snapshot run (RestartFlag 3): the softening each particle had in the run, computed as on the fly (compute_force_softening_kernel_radius)
   from the snapshot's adaptive radii: stage 0 (before init's gas loop resets the adaptive radii of gas) keeps the snapshot's
   AGS radius, stage 1 (after set_softenings, before density() recomputes kernel radii) evaluates the softening with it */
void hbt_snapshot_softening(int stage)
{
    if(RestartFlag != 3) {return;}
#ifdef PMGRID
    if(stage == 1 && All.Asmth[0] <= 0)
    {   /* a snapshot run skips long_range_init: the scales of the TreePM split, which cap the softening at 0.5 Asmth as in the run,
           set as pm_init_periodic (pm_periodic.cc) and long_range_init_regionsize do, without any PM work or allocation */
#ifdef BOX_PERIODIC
        All.Asmth[0] = PM_ASMTH * All.BoxSize / PMGRID; All.Rcut[0] = PM_RCUT * All.Asmth[0];   /* as pm_periodic.cc:305-306, before the region (its enlargement reads Rcut[0]) */
#endif
#if defined(PM_PLACEHIGHRESREGION) || !defined(BOX_PERIODIC)
        pm_init_regionsize();   /* collective; the high-resolution region (Asmth[1]) from the snapshot's positions, not the run's (begrun's or its last recompute) */
#endif
    }
#endif
    for(int i = 0; i < NumPart; i++)
    {
#if defined(AGS_KERNELRADIUS_CALCULATION_IS_ACTIVE)
        if(stage == 0) {P[i].HBTSnapSoftening = P[i].AGS_KernelRadius; continue;}
        const MyDouble ags = P[i].AGS_KernelRadius; P[i].AGS_KernelRadius = P[i].HBTSnapSoftening;
        P[i].HBTSnapSoftening = compute_force_softening_kernel_radius(i); P[i].AGS_KernelRadius = ags;
#else
        if(stage == 1) {P[i].HBTSnapSoftening = compute_force_softening_kernel_radius(i);}
#endif
    }
}

/* every FOF call that writes a catalogue: stop unless the particle key (ID, child number) is unique, since the subhalo history and the
   merger-tree links follow particles by it. As test_id_uniqueness: keys sorted over all tasks, neighbours compared, also across task
   boundaries (tasks without particles skipped) */
static int hbt_key_compare_qsort(const void *a, const void *b) {return hbt_key_cmp(*(const hbt_key_t *)a, *(const hbt_key_t *)b);}
struct hbt_key_ends {hbt_key_t first, last; int n;};
void hbt_fof_check_keys(void)
{
    hbt_key_t *keys = (hbt_key_t *) mymalloc("hbt_keys", (NumPart > 0 ? NumPart : 1) * sizeof(hbt_key_t));
    hbt_key_ends *ends = (hbt_key_ends *) mymalloc("hbt_key_ends", NTask * sizeof(hbt_key_ends));
    for(int i = 0; i < NumPart; i++) {keys[i] = hbt_key_make((uint64_t)P[i].ID, (uint64_t)P[i].ID_child_number);}
    parallel_sort(keys, NumPart, sizeof(hbt_key_t), hbt_key_compare_qsort);
    long long ndup = 0, ndup_all = 0;
    for(int i = 1; i < NumPart; i++) {ndup += hbt_key_equal(keys[i - 1], keys[i]);}
    hbt_key_ends me; memset(&me, 0, sizeof(me)); me.n = NumPart;
    if(NumPart > 0) {me.first = keys[0]; me.last = keys[NumPart - 1];}
    MPI_Allgather(&me, sizeof(me), MPI_BYTE, ends, sizeof(me), MPI_BYTE, MPI_COMM_WORLD);
    if(NumPart > 0) {for(int t = ThisTask + 1; t < NTask; t++) {if(ends[t].n > 0) {ndup += hbt_key_equal(me.last, ends[t].first); break;}}}
    MPI_Allreduce(&ndup, &ndup_all, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    myfree(ends); myfree(keys);
    if(ThisTask == 0) {printf("FOF: particle keys (ID, child number): %lld duplicates among %lld particles\n", ndup_all, (long long)All.TotNumPart);}
    if(ndup_all != 0) {if(ThisTask == 0) {printf("FOF: particle keys are not unique; SUBFIND_HBT needs unique keys\n");} endrun(1186); gizmo_exit_bad_stop_if_requested("fof:hbt_keys");}
}

/* fof_save_groups: this task's group members (copies; P[] is not changed), then the finder on all tasks */
static std::vector<hbt_member_t> hbt_fof_members;
void hbt_fof_members_begin(void) {hbt_fof_members.clear();}
void hbt_fof_member(int p, long long grnr)
{
    hbt_member_t m; m.GrNr = (int)grnr; m.Type = (int)P[p].Type; m.ID = P[p].ID; m.Child = P[p].ID_child_number; m.Mass = P[p].Mass;
    for(int k = 0; k < 3; k++) {m.Pos[k] = P[p].Pos[k]; m.Vel[k] = P[p].Vel[k];}
    /* the softening computed from the current state (not the cache of the last active step), so a snapshot run (HBTSnapSoftening,
       computed the same way from the snapshot) gets the same value */
    m.H = (RestartFlag == 3) ? P[p].HBTSnapSoftening : compute_force_softening_kernel_radius(p);
    m.U = (P[p].Type == 0) ? CellP[p].InternalEnergyPred : 0;
    hbt_fof_members.push_back(m);
}
void hbt_fof_subfind(int num, void *groups, int ngroups)
{
    if(DumpFlag != 2 || num >= HBT_CATALOGUE_ONLY_FIRST)   /* as SUBFIND: no subhaloes at a snapshot written with DumpFlag 2 (a catalogue-only output is not one) */
        {hbt_subfind(num, (group_properties *)groups, ngroups, hbt_fof_members.data(), (long)hbt_fof_members.size());}
    std::vector<hbt_member_t>().swap(hbt_fof_members);
}

#endif
