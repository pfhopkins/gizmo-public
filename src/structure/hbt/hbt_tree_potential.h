#ifndef HBT_TREE_POTENTIAL_H
#define HBT_TREE_POTENTIAL_H
/* Tree potential provider for hbt_unbind (sum(tgt, ntgt, src, nsrc, out)), for sets too large for the direct sum.
   Build (host, per call): source coordinates unwrapped around the first source (with a period the set must span less
   than half of it per axis), Morton order, octree in preorder as flat arrays.
   Walk (device-callable: no recursion, no stack, flat arrays): a node counts as a point mass at its centre of mass if
   it is seen under less than theta (edge / distance), its nearest possible particle (distance minus the node's
   bounding radius about the centre of mass) lies farther than the larger of the target's and the node's largest
   kernel radius, and the target is outside the node's cube widened by 20%; otherwise it is opened, and leaves are
   summed particle by particle with the pair kernel radius max(h_i, h_j). The softened part of the potential is
   therefore always exact; the error is the monopole truncation (as GADGET-4's default order) and grows with theta
   (a negative theta counts as 0; above about 0.57 only the cube test separates target and node).
   The direct sum of hbt_unbind_core.h is used when sources x targets <= direct_below^2 (small sets, and small update
   passes of small sets), and when sources and targets together span half a period or more on an axis (unwrapping
   would not be unique; the direct sum takes the nearest image of every pair).
   The target loop has independent iterations (OpenMP here; the Kokkos provider of hbt_kokkos.h runs it as a kernel). */
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <vector>
#include <algorithm>
#include "hbt_unbind_core.h"

typedef struct
{
    double theta;      /* opening angle: node edge / distance */
    int leaf_size;     /* largest number of particles in a leaf */
    long direct_below; /* direct sum when sources x targets <= direct_below^2 */
} hbt_tree_params;

/* theta: opening angle; direct_below: below this many sources x targets (squared) the direct sum is cheaper than building a tree */
static inline hbt_tree_params hbt_tree_params_default(void) {hbt_tree_params p; p.theta = 0.5; p.leaf_size = 8; p.direct_below = 2000; return p;}

/* flat tree: nodes in preorder (first child = node + 1, skip = node after the subtree), leaf particles in Morton order */
typedef struct
{
    long nnodes;
    const double *com, *cen;        /* 3 per node: centre of mass, cube centre */
    const double *mass, *hmax, *len; /* per node: mass, largest kernel radius, cube edge */
    const double *rmax;             /* per node: upper bound of the distance of its particles from its centre of mass */
    const long *skip, *first, *count; /* count < 0: internal node; else leaf with particles first .. first + count - 1 */
    const long *npart;              /* per node: particles in its subtree, first .. first + npart - 1 */
    const double *x, *m, *h;        /* per source in Morton order: unwrapped position (3), mass, kernel radius */
    const long *id;                 /* per source in Morton order: particle index */
    double ref[3];                  /* positions above are relative to this point (the first source) */
} hbt_tree_view;

/* A device comparison this close to the boundary can change under FP contraction. */
KOKKOS_INLINE_FUNCTION bool hbt_near_walk_boundary(double delta, double scale)
{
    return !(fabs(delta) > 16. * DBL_EPSILON * scale + DBL_MIN);
}

/* 1: accept the point mass; 0: open the node; -1: recheck on the host. */
template <bool CheckBoundary = false>
KOKKOS_INLINE_FUNCTION int hbt_tree_accept(const hbt_tree_view &t, long i, const double *xt, double ht, double theta2, double *r2)
{
    const double dx = xt[0] - t.com[3 * i], dy = xt[1] - t.com[3 * i + 1], dz = xt[2] - t.com[3 * i + 2];
    *r2 = dx * dx + dy * dy + dz * dz;
    const double l = t.len[i], reach = ((ht > t.hmax[i]) ? ht : t.hmax[i]) + t.rmax[i];
    const int inside = (fabs(xt[0] - t.cen[3 * i]) < 0.6 * l) && (fabs(xt[1] - t.cen[3 * i + 1]) < 0.6 * l) && (fabs(xt[2] - t.cen[3 * i + 2]) < 0.6 * l);
    if(inside) {return 0;}
    const double l2 = l * l, open2 = theta2 * (*r2), reach2 = reach * reach;
    if constexpr (CheckBoundary)
    {
        if(theta2 > 0 && (hbt_near_walk_boundary(l2 - open2, l2 + open2) ||
                          hbt_near_walk_boundary(*r2 - reach2, *r2 + reach2))) {return -1;}
    }
    return l2 < open2 && *r2 > reach2;
}

/* sum over the tree's sources s != self of mass_s * phi(r, pair radius) at the unwrapped position xt; a node is a point mass only
   beyond every kernel radius involved */
template <bool CheckBoundary = false, typename Kernel>
KOKKOS_INLINE_FUNCTION double hbt_tree_walk(const hbt_tree_view &t, const double *xt, double ht, long self, double theta2, const Kernel &phi)
{
    double sum = 0;
    long i = 0;
    while(i < t.nnodes)
    {
        double r2;
        const int accept = hbt_tree_accept<CheckBoundary>(t, i, xt, ht, theta2, &r2);
        if constexpr (CheckBoundary) {if(accept < 0) {return NAN;}}
        if(accept > 0)
        {
            sum += t.mass[i] * phi(sqrt(r2), (ht > t.hmax[i]) ? ht : t.hmax[i]);
            i = t.skip[i];
        }
        else if(t.count[i] >= 0)
        {
            for(long j = t.first[i]; j < t.first[i] + t.count[i]; j++)
            {
                if(t.id[j] == self) {continue;}
                const double ex = xt[0] - t.x[3 * j], ey = xt[1] - t.x[3 * j + 1], ez = xt[2] - t.x[3 * j + 2];
                sum += t.m[j] * phi(sqrt(ex * ex + ey * ey + ez * ez), hbt_pair_radius(ht, t.h[j]));
            }
            i = t.skip[i];
        }
        else {i++;}
    }
    return sum;
}

#define HBT_TREE_BITS 21

KOKKOS_INLINE_FUNCTION uint64_t hbt_tree_spread(uint64_t v)
{
    v &= 0x1fffffULL;
    v = (v | (v << 32)) & 0x1f00000000ffffULL; v = (v | (v << 16)) & 0x1f0000ff0000ffULL; v = (v | (v << 8)) & 0x100f00f00f00f00fULL;
    v = (v | (v << 4)) & 0x10c30c30c30c30c3ULL; v = (v | (v << 2)) & 0x1249249249249249ULL;
    return v;
}

/* host storage and build of the flat tree */
struct hbt_tree_storage
{
    std::vector<double> com, cen, mass, hmax, len, rmax, x, m, h;
    std::vector<long> skip, first, count, npart, id, parent;
    std::vector<int> depth;
    double ref[3], lo[3], hi[3];   /* reference point of the unwrapping; extent of the unwrapped sources */

    hbt_tree_view view() const
    {
        hbt_tree_view t; t.nnodes = (long)mass.size(); t.com = com.data(); t.cen = cen.data(); t.mass = mass.data(); t.hmax = hmax.data(); t.len = len.data();
        t.rmax = rmax.data(); t.npart = npart.data();
        t.skip = skip.data(); t.first = first.data(); t.count = count.data(); t.x = x.data(); t.m = m.data(); t.h = h.data(); t.id = id.data();
        for(int k = 0; k < 3; k++) {t.ref[k] = ref[k];}
        return t;
    }

    void build(const hbt_particles &q, double box, const long *src, long n, int leaf_size)
    {
        com.clear(); cen.clear(); mass.clear(); hmax.clear(); len.clear(); rmax.clear(); skip.clear(); first.clear(); count.clear(); npart.clear(); parent.clear(); depth.clear();
        x.resize(3 * n); m.resize(n); h.resize(n); id.resize(n);
        for(int k = 0; k < 3; k++) {ref[k] = lo[k] = hi[k] = 0;}
        if(n <= 0) {return;}
        if(leaf_size < 1) {leaf_size = 1;}
        for(int k = 0; k < 3; k++) {ref[k] = q.pos[3 * src[0] + k];}
        /* unwrapped coordinates (recomputed where needed, not stored) and their cube */
        auto u = [&q, src, box, this](long i, int k) {return hbt_nearest(q.pos[3 * src[i] + k] - ref[k], box);};
        for(int k = 0; k < 3; k++) {lo[k] = hi[k] = u(0, k);}
        /* Merge contiguous blocks in source order with strict comparisons, retaining the first equal extremum. */
        constexpr long block_size = 4096;
        const long nblocks = 1 + (n - 1) / block_size;
        struct bounds {double lo[3], hi[3];};
        std::vector<bounds> blocks(nblocks);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n > block_size)
#endif
        for(long long b = 0; b < nblocks; b++)
        {
            bounds bb;
            for(int k = 0; k < 3; k++) {bb.lo[k] = lo[k]; bb.hi[k] = hi[k];}
            const long begin = b * block_size, end = begin + std::min(block_size, n - begin);
            for(long i = begin; i < end; i++) {for(int k = 0; k < 3; k++)
            {
                const double v = u(i, k);
                if(v < bb.lo[k]) {bb.lo[k] = v;}
                if(v > bb.hi[k]) {bb.hi[k] = v;}
            }}
            blocks[b] = bb;
        }
        for(const bounds &bb : blocks) {for(int k = 0; k < 3; k++)
        {
            if(bb.lo[k] < lo[k]) {lo[k] = bb.lo[k];}
            if(bb.hi[k] > hi[k]) {hi[k] = bb.hi[k];}
        }}
        double edge = 0, c0[3];
        for(int k = 0; k < 3; k++) {if(hi[k] - lo[k] > edge) {edge = hi[k] - lo[k];} c0[k] = 0.5 * (lo[k] + hi[k]);}
        edge = (edge > 0) ? edge * (1 + 1e-9) : 1.;
        /* Morton keys (x bit highest within a level) and order: (key, source position) */
        std::vector<std::pair<uint64_t, long> > ko(n);
        const double scale = (double)(1ULL << HBT_TREE_BITS) / edge;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n > block_size)
#endif
        for(long long i = 0; i < n; i++)
        {
            uint64_t c[3];
            for(int k = 0; k < 3; k++)
            {
                double f = (u(i, k) - (c0[k] - 0.5 * edge)) * scale;
                if(f < 0) {f = 0;}
                c[k] = (uint64_t)f; if(c[k] > (1ULL << HBT_TREE_BITS) - 1) {c[k] = (1ULL << HBT_TREE_BITS) - 1;}
            }
            ko[i] = std::make_pair((hbt_tree_spread(c[0]) << 2) | (hbt_tree_spread(c[1]) << 1) | hbt_tree_spread(c[2]), i);
        }
        std::sort(ko.begin(), ko.end());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n > block_size)
#endif
        for(long long j = 0; j < n; j++)
        {
            const long i = ko[j].second; id[j] = src[i]; m[j] = q.mass[src[i]]; h[j] = q.h[src[i]];
            for(int k = 0; k < 3; k++) {x[3 * j + k] = u(i, k);}
        }
        /* nodes in preorder with an explicit stack */
        struct item {long start, end, parent; int level; double c[3], l;};
        std::vector<item> stack;
        item root; root.start = 0; root.end = n; root.parent = -1; root.level = 0; root.l = edge; for(int k = 0; k < 3; k++) {root.c[k] = c0[k];}
        stack.push_back(root);
        while(!stack.empty())
        {
            const item it = stack.back(); stack.pop_back();
            const long node = (long)mass.size();
            mass.push_back(0); hmax.push_back(0); len.push_back(it.l); parent.push_back(it.parent); depth.push_back(it.level); skip.push_back(0);
            rmax.push_back(0); npart.push_back(it.end - it.start);
            for(int k = 0; k < 3; k++) {cen.push_back(it.c[k]); com.push_back(0);}
            if(it.end - it.start <= leaf_size || it.level >= HBT_TREE_BITS)
            {
                first.push_back(it.start); count.push_back(it.end - it.start);
                double ms = 0, cs[3] = {0, 0, 0}, hm = 0;
                for(long j = it.start; j < it.end; j++) {ms += m[j]; for(int k = 0; k < 3; k++) {cs[k] += m[j] * x[3 * j + k];} if(h[j] > hm) {hm = h[j];}}
                mass[node] = ms; hmax[node] = hm; for(int k = 0; k < 3; k++) {com[3 * node + k] = cs[k];}
                continue;
            }
            first.push_back(it.start); count.push_back(-1);
            const int shift = 3 * (HBT_TREE_BITS - 1 - it.level);
            long bound[9]; bound[0] = it.start; bound[8] = it.end;
            for(uint64_t o = 1; o < 8; o++)
            {
                const uint64_t prefix = ((ko[it.start].first >> shift) & ~7ULL) | o;
                bound[o] = std::lower_bound(ko.begin() + it.start, ko.begin() + it.end, prefix, [shift](const std::pair<uint64_t, long> &a, uint64_t b) {return (a.first >> shift) < b;}) - ko.begin();
            }
            for(int o = 7; o >= 0; o--)
            {
                if(bound[o + 1] <= bound[o]) {continue;}
                item ch; ch.start = bound[o]; ch.end = bound[o + 1]; ch.parent = node; ch.level = it.level + 1; ch.l = 0.5 * it.l;
                ch.c[0] = it.c[0] + ((o & 4) ? 0.25 : -0.25) * it.l; ch.c[1] = it.c[1] + ((o & 2) ? 0.25 : -0.25) * it.l; ch.c[2] = it.c[2] + ((o & 1) ? 0.25 : -0.25) * it.l;
                stack.push_back(ch);
            }
        }
        const long nn = (long)mass.size();
        /* moments upward: children have larger indices than their parent */
        for(long i = nn - 1; i > 0; i--)
        {
            const long p = parent[i];
            mass[p] += mass[i]; if(hmax[i] > hmax[p]) {hmax[p] = hmax[i];}
            for(int k = 0; k < 3; k++) {com[3 * p + k] += com[3 * i + k];}
        }
        for(long i = 0; i < nn; i++) {for(int k = 0; k < 3; k++) {com[3 * i + k] = (mass[i] > 0) ? com[3 * i + k] / mass[i] : cen[3 * i + k];}}
        /* bounding radius about the centre of mass: exact for leaves, child bound plus centre offset for internal nodes */
        for(long i = 0; i < nn; i++)
        {
            if(count[i] < 0) {continue;}
            double r2max = 0;
            for(long j = first[i]; j < first[i] + count[i]; j++)
            {
                const double ex = x[3 * j] - com[3 * i], ey = x[3 * j + 1] - com[3 * i + 1], ez = x[3 * j + 2] - com[3 * i + 2], r2 = ex * ex + ey * ey + ez * ez;
                if(r2 > r2max) {r2max = r2;}
            }
            rmax[i] = sqrt(r2max);
        }
        for(long i = nn - 1; i > 0; i--)
        {
            const long p = parent[i];
            const double ex = com[3 * i] - com[3 * p], ey = com[3 * i + 1] - com[3 * p + 1], ez = com[3 * i + 2] - com[3 * p + 2], r = sqrt(ex * ex + ey * ey + ez * ez) + rmax[i];
            if(r > rmax[p]) {rmax[p] = r;}
        }
        /* skip pointer: the next node in preorder that is not deeper */
        long next_at[HBT_TREE_BITS + 2];
        for(int d = 0; d < HBT_TREE_BITS + 2; d++) {next_at[d] = nn;}
        for(long i = nn - 1; i >= 0; i--)
        {
            long s = nn;
            for(int d = 0; d <= depth[i]; d++) {if(next_at[d] < s) {s = next_at[d];}}
            skip[i] = s; next_at[depth[i]] = i;
        }
        std::vector<long>().swap(parent); std::vector<int>().swap(depth);   /* needed by the build only */
    }
};

template <typename Kernel>
struct hbt_tree_potential
{
    hbt_particles q; double box; Kernel phi; hbt_tree_params par;
    void sum(const long *tgt, long ntgt, const long *src, long nsrc, double *out) const {sum_part(tgt, ntgt, src, nsrc, out, 0, ntgt, 0);}

    bool use_direct(long ntgt, long nsrc) const
    {
        return nsrc <= 0 || (double)nsrc * (double)ntgt <= (double)par.direct_below * (double)par.direct_below;
    }

    bool build_tree(const long *tgt, long ntgt, const long *src, long nsrc, hbt_tree_storage &store) const
    {
        store.build(q, box, src, nsrc, par.leaf_size);
        if(!(box > 0)) {return true;}
        double lo[3], hi[3];
        for(int k = 0; k < 3; k++) {lo[k] = store.lo[k]; hi[k] = store.hi[k];}
        for(long i = 0; i < ntgt; i++) {for(int k = 0; k < 3; k++)
        {
            const double v = hbt_nearest(q.pos[3 * tgt[i] + k] - store.ref[k], box);
            if(v < lo[k]) {lo[k] = v;}
            if(v > hi[k]) {hi[k] = v;}
        }}
        for(int k = 0; k < 3; k++) {if(hi[k] - lo[k] >= 0.5 * box) {return false;}}
        return true;
    }

    double theta_squared() const {return (par.theta > 0) ? par.theta * par.theta : 0.;}

    void sum_direct_part(const long *tgt, const long *src, long nsrc, double *out, long i0, long i1, long off) const
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) if(i1 - i0 > 64)
#endif
        for(long long i = i0; i < i1; i++) {out[tgt[i] - off] = hbt_potential_row(tgt[i], src, nsrc, q, box, phi);}
    }

    void sum_tree_part(const hbt_tree_view &t, const long *tgt, double *out, long i0, long i1, long off) const
    {
        const double theta2 = theta_squared();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 256) if(i1 - i0 > 256)
#endif
        for(long long i = i0; i < i1; i++)
        {
            const long p = tgt[i]; double xt[3];
            for(int k = 0; k < 3; k++) {xt[k] = hbt_nearest(q.pos[3 * p + k] - t.ref[k], box);}
            out[p - off] = hbt_tree_walk(t, xt, q.h[p], p, theta2, phi);
        }
    }

    /* Tree selection uses the full source and target lists even when this rank owns only a slice. */
    void sum_part(const long *tgt, long ntgt, const long *src, long nsrc, double *out, long i0, long i1, long off) const
    {
        if(i1 <= i0) {return;}
        hbt_tree_storage store;
        if(use_direct(ntgt, nsrc) || !build_tree(tgt, ntgt, src, nsrc, store)) {sum_direct_part(tgt, src, nsrc, out, i0, i1, off);}
        else {sum_tree_part(store.view(), tgt, out, i0, i1, off);}
    }
};

#endif
