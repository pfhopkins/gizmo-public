#ifndef HBT_UNBIND_DIST_H
#define HBT_UNBIND_DIST_H
/* Unbinding of one set by several ranks together, bitwise the result of hbt_unbind (tree provider, no external term) on the
   whole set on one rank. Members are numbered 0 .. n-1 in the one-rank order (increasing particle index).
   Replicated on every rank: positions, masses, kernel radii (the potential sources; every rank builds the same tree from them)
   and the member and removed lists. Distributed: rank r owns the members of whole blocks [o0, o1) (hbt_dist_own_range; blocks of
   HBT_UNBIND_BLOCK members as in hbt_block_sum) with their velocities, thermal energies, potentials and energies.
   The steps are those of hbt_unbind:
   - potential: each rank evaluates its own targets (the value of a target does not depend on
     which other targets are evaluated);
   - potential minimum: the first minimum in list order (first minima per rank, combined in rank order = list order);
   - frame: mass and position sums from the replicated data in list order; velocity sums per block on the owning rank, the block
     sums exchanged and added in block order on every rank (hbt_block_sum: the same bits as on one rank);
   - energy limit: the energy of rank j from the top, selected exactly by a radix search over order-preserving 64-bit keys of
     the energies (8 rounds of 256 counts summed over the ranks): the value nth_element finds on the whole set;
   - removal: each rank decides for its own members; the removed lists are exchanged in rank order (= list order).
   Communication through hbt_dist_comm (MPI from the caller, hbt_collective_mpi.h). */
#include <vector>
#include <functional>
#include <new>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include "hbt_tree_potential.h"

struct hbt_dist_comm
{
    int rank = 0, size = 1;
    std::function<int(int)> max_status;
    std::function<void(std::vector<long long> &)> sum;   /* element-wise sum over the ranks, in place (same length on all ranks) */
    /* Concatenate in rank order on every rank, using preallocated receive and count/displacement storage. */
    std::function<void(const std::vector<double> &, std::vector<double> &, int *, int *)> gather_d;
    std::function<void(const std::vector<long long> &, std::vector<long long> &, int *, int *)> gather_ll;
};

/* The max-status vote gives host allocation failure priority over GPU fallback. */
enum {hbt_dist_gpu_fallback = hbt_unbind_retry_cpu, hbt_dist_host_alloc_failure = 4};

/* members owned by a rank: whole blocks, contiguous, in rank order */
static inline void hbt_dist_own_range(long n, int rank, int size, long *o0, long *o1)
{
    const long nb = (n + HBT_UNBIND_BLOCK - 1) / HBT_UNBIND_BLOCK, b0 = (long)((long long)nb * rank / size), b1 = (long)((long long)nb * (rank + 1) / size);
    *o0 = (b0 * HBT_UNBIND_BLOCK < n) ? b0 * HBT_UNBIND_BLOCK : n; *o1 = (b1 * HBT_UNBIND_BLOCK < n) ? b1 * HBT_UNBIND_BLOCK : n;
}

/* order-preserving key of a double (ascending keys = ascending values for non-NaN; -0 just below +0) and back */
static inline uint64_t hbt_dist_key(double x) {uint64_t u; memcpy(&u, &x, 8); return (u >> 63) ? ~u : (u | 0x8000000000000000ULL);}
static inline double hbt_dist_unkey(uint64_t k) {const uint64_t u = (k >> 63) ? (k & 0x7fffffffffffffffULL) : ~k; double x; memcpy(&x, &u, 8); return x;}

/* value of ascending rank k (0-based) among the keys of all ranks */
static inline double hbt_dist_select(const std::vector<uint64_t> &key, long long k, const hbt_dist_comm &c, std::vector<long long> &h)
{
    uint64_t prefix = 0; long long rem = k;
    for(int sh = 56; sh >= 0; sh -= 8)
    {
        const uint64_t hi = (sh == 56) ? 0ULL : (~0ULL << (sh + 8));
        std::fill(h.begin(), h.end(), 0);
        for(uint64_t x : key) {if((x & hi) == prefix) {h[(x >> sh) & 255]++;}}
        c.sum(h);
        int dg = 0;
        while(dg < 255 && rem >= h[dg]) {rem -= h[dg]; dg++;}
        prefix |= (uint64_t)dg << sh;
    }
    return hbt_dist_unkey(prefix);
}

/* Unbinds the set 0 .. n-1. rq: replicated pos, mass, h indexed 0 .. n-1 (vel, utherm unused); [o0, o1): own range
   (hbt_dist_own_range); vel (3 per member), uth: own members from o0; sum_part evaluates the owned targets and returns false
   on GPU failure. On success d holds the bound members in increasing order; pot, energy (own members, indexed from o0)
   are as hbt_unbind leaves them. Potential failures return a common status before any potential update. */
template <typename SumPart>
static inline long hbt_unbind_dist(const hbt_unbind_params &par, const hbt_particles &rq, long n, long o0, long o1, const double *vel, const double *uth,
                                   const SumPart &sum_part, const hbt_dist_comm &c, std::vector<long> &d, double *pot, double *energy, hbt_unbind_info *info)
{
    info->status = 0; info->iterations = 0; info->last_removed = 0;
    if(n <= 0) {d.clear(); return 0;}
    std::vector<long> removed;
    std::vector<double> work, mine, all;
    std::vector<uint64_t> key;
    std::vector<long long> rmine, rall, nbad, histogram;
    std::vector<int> counts, displacements;
    int alloc_status = 0;
    try {
        const long local = o1 - o0;
        const long local_blocks = (local + HBT_UNBIND_BLOCK - 1) / HBT_UNBIND_BLOCK;
        const long blocks = (n + HBT_UNBIND_BLOCK - 1) / HBT_UNBIND_BLOCK;
        const long max_removed = hbt_unbind_limit_rank(par, n);
        d.resize(n);
        work.resize(std::max(1L, local));
        key.reserve(local);
        /* The receive buffers include the MPI gather's trailing element. */
        mine.reserve(std::max(2L, 4 * local_blocks));
        all.reserve(std::max(2L * c.size, 4 * blocks) + 1);
        rmine.reserve(std::min(local, max_removed));
        rall.reserve(max_removed + 1);
        nbad.resize(2);
        histogram.resize(256);
        counts.resize(c.size); displacements.resize(c.size);
    } catch(const std::bad_alloc &) {alloc_status = hbt_dist_host_alloc_failure;}
    info->status = c.max_status(alloc_status);
    if(info->status != 0) {return 0;}
    for(long i = 0; i < n; i++) {d[i] = i;}
    const double potfac = par.G / par.fac_comov_to_phys;
    long num = n, num_removed = 0, totremoved = 0; int recompute_all = 1, iter = 0;
    long i0 = 0, i1 = 0;
    auto own = [&]() {i0 = (long)(std::lower_bound(d.begin(), d.begin() + num, o0) - d.begin()); i1 = (long)(std::lower_bound(d.begin(), d.begin() + num, o1) - d.begin());};
    do
    {
        own();
        int status = 0;
        const long *sources = recompute_all ? d.data() : removed.data();
        const long nsrc = recompute_all ? num : num_removed;
        try {
            if(!sum_part(d.data(), num, sources, nsrc, work.data(), i0, i1, o0)) {status = hbt_dist_gpu_fallback;}
        } catch(const std::bad_alloc &) {status = hbt_dist_host_alloc_failure;}
        info->status = c.max_status(status);
        if(info->status != 0) {return 0;}
        if(recompute_all)
        {
            for(long i = i0; i < i1; i++) {pot[d[i] - o0] = potfac * work[d[i] - o0];}
        }
        else
        {
            for(long i = i0; i < i1; i++) {pot[d[i] - o0] -= potfac * work[d[i] - o0];}
        }
        long pmin = -1;
        {
            mine.clear();
            if(i1 > i0) {long pl = d[i0]; for(long i = i0 + 1; i < i1; i++) {if(pot[d[i] - o0] < pot[pl - o0]) {pl = d[i];}} mine.push_back(pot[pl - o0]); mine.push_back((double)pl);}
            c.gather_d(mine, all, counts.data(), displacements.data());
            double pv = 0;
            for(size_t t = 0; t + 1 < all.size(); t += 2) {if(pmin < 0 || all[t] < pv) {pv = all[t]; pmin = (long)all[t + 1];}}
        }
        num_removed = 0; removed.clear();
        long unbound;
        do
        {
            double mass = 0, s[3] = {0, 0, 0}, v[3];
            for(long i = 0; i < num; i++)
            {
                const long p = d[i]; const double m = rq.mass[p];
                mass += m;
                for(int k = 0; k < 3; k++) {s[k] += m * hbt_nearest(rq.pos[3 * p + k] - rq.pos[3 * pmin + k], par.box);}
            }
            {   /* velocity sums of the own blocks, then all blocks in order */
                mine.clear(); hbt_block_sum vs; long b = -1;
                for(long i = i0; i < i1; i++)
                {
                    const long p = d[i]; const double m = rq.mass[p];
                    if(p / HBT_UNBIND_BLOCK != b)
                    {
                        if(vs.open) {mine.push_back((double)b); for(int k = 0; k < 3; k++) {mine.push_back(vs.part[k]); vs.part[k] = 0;} vs.open = 0;}
                        b = p / HBT_UNBIND_BLOCK;
                    }
                    for(int k = 0; k < 3; k++) {vs.part[k] += m * vel[3 * (p - o0) + k];}
                    vs.open = 1;
                }
                if(vs.open) {mine.push_back((double)b); for(int k = 0; k < 3; k++) {mine.push_back(vs.part[k]);}}
                c.gather_d(mine, all, counts.data(), displacements.data());
                hbt_block_sum tot;
                for(size_t t = 0; t + 3 < all.size(); t += 4) {tot.add_block(&all[t + 1]);}
                for(int k = 0; k < 3; k++) {v[k] = tot.tot[k];}
            }
            double cm[3];
            unbound = 0;
            if(!(mass > 0)) {info->status = 2; break;}
            for(int k = 0; k < 3; k++) {cm[k] = rq.pos[3 * pmin + k] + s[k] / mass; v[k] /= mass;}
            const long j = hbt_unbind_limit_rank(par, num);
            nbad[0] = nbad[1] = 0; key.clear();
            /* Vote on removed-list growth in the same reduction as nonfinite energies. */
            const size_t need = removed.size() + j;
            if(need > removed.capacity())
            {
                try {
                    removed.reserve(std::min((size_t)n, std::max(need, 2 * removed.capacity())));
                } catch(const std::bad_alloc &) {nbad[1] = 1;}
            }
            for(long i = i0; i < i1; i++)
            {
                const long p = d[i];
                const double e = hbt_binding_energy_at(rq.pos + 3 * p, vel + 3 * (p - o0), uth[p - o0], pot[p - o0], cm, v, par);
                energy[p - o0] = e;
                if(!isfinite(e)) {nbad[0]++;} else {key.push_back(hbt_dist_key(e));}
            }
            c.sum(nbad);
            if(nbad[1] > 0) {info->status = hbt_dist_host_alloc_failure; return 0;}
            if(nbad[0] > 0) {info->status = 2; break;}
            /* energy of rank j from the top: at most j members leave in this pass */
            const double energy_limit = hbt_dist_select(key, (long long)(num - 1 - j), c, histogram);
            rmine.clear();
            for(long i = i0; i < i1; i++) {const long p = d[i]; const double e = energy[p - o0]; if(e > 0 && e > energy_limit) {rmine.push_back(p);}}
            c.gather_ll(rmine, rall, counts.data(), displacements.data());
            unbound = (long)rall.size();
            if(unbound > 0)
            {
                long keep = 0; size_t r = 0;
                for(long i = 0; i < num; i++)
                {
                    if(r < rall.size() && d[i] == (long)rall[r]) {removed.push_back(d[i]); r++;} else {d[keep++] = d[i];}
                }
                num_removed += unbound; num = keep;
                own();
            }
        }
        while(unbound > 0 && num >= par.min_len && num_removed < par.frac_potential_update * num);
        totremoved = num_removed; info->last_removed = num_removed; info->iterations = ++iter;
        if(info->status != 0) {break;}
        if(iter > par.max_iter) {info->status = 1; break;}
        if(recompute_all) {if(totremoved > 0) {recompute_all = 0;}}
        else if(totremoved == 0) {recompute_all = 1; totremoved = 1;}
    }
    while(totremoved > 0 && num >= par.min_len);
    d.resize(num);
    return num;
}

#endif
