#ifndef HBT_UNBIND_CORE_H
#define HBT_UNBIND_CORE_H
/* Gravitational unbinding of one particle set, after GADGET-4 subfind/subfind_unbind.cc: the full potential of the
   set, then passes that drop the least-bound positive-energy members and recompute the frame (centre of mass and
   bulk velocity; the centre for the centre-of-mass offset is the potential minimum). The potential is corrected by
   the removed members alone and recomputed in full once a correction pass removes nothing.
   Differences from GADGET-4:
   - the member list stays in index order (stable removal), so the result does not depend on the order of the input
     list; sums run in index order (a parallel reduction has to keep that order for bit-identical results, and a
     different storage order of the particles changes results at roundoff); the velocity sum of the frame runs in
     fixed blocks of the initial list (hbt_block_sum), so that a set distributed over ranks gives the same bits;
   - the self term is skipped instead of subtracted;
   - the rank of the energy limit is capped at the last member (GADGET-4 assumes more than 5 members);
   - utherm is added for every particle (the caller sets 0 for non-gas);
   - failures are returned as a status (1 iteration limit, 2 invalid input: total mass not positive or an energy not
     finite) where GADGET-4 terminates.
   Input: no index twice in the list; with a period, coordinates within one period (single wrap).
   Device-safe parts: hbt_nearest, hbt_potential_row, hbt_binding_energy (flat arrays, no STL, no recursion, no MPI).
   hbt_unbind is the host driver; its loops over members have independent iterations (parallel_for / parallel_reduce),
   the selection of the energy limit and the final rank sort are host sorts.
   Units: positions and kernel radii comoving, pot = G * sum / fac_comov_to_phys and energies physical per unit mass. */
#include <math.h>
#include <algorithm>
#include <vector>
#include <functional>
#include <type_traits>
#include <stdio.h>

#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif

typedef struct
{
    double G;                     /* gravitational constant, code units */
    double fac_vel_to_phys;       /* physical peculiar velocity = fac * vel (1/a for a^2 dx/dt, else 1) */
    double fac_hubbleflow;        /* H(a), 0 if not comoving */
    double fac_comov_to_phys;     /* a, 1 if not comoving */
    double box;                   /* period of the coordinates, 0 if not periodic */
    double frac_frame_update;     /* largest fraction of the set removed before centre of mass and bulk velocity are recomputed */
    double frac_potential_update; /* removed fraction after which the potential is corrected */
    long min_removed_per_pass;    /* lower limit of the per-pass removal count (values below 1 count as 1) */
    long min_len;                 /* unbinding stops below this length (the caller discards such sets) */
    int max_iter;                 /* potential evaluations before giving up (status 1) */
} hbt_unbind_params;

/* Local status: 0 done, 1 iteration limit, 2 invalid input, 3 retry on CPU.
   last_removed counts entries of removed[] taken out in the last pass
   (with status 1, pot[] of the returned members still includes them). */
typedef struct {int status; int iterations; long last_removed;} hbt_unbind_info;
enum {hbt_unbind_retry_cpu = 3};

/* GADGET-4's constants (subfind_unbind.cc:40-41, :231; subfind.h:23; DesLinkNgb 20); frame factors for a static, open box */
static inline hbt_unbind_params hbt_unbind_params_default(void)
{
    hbt_unbind_params p;
    p.G = 1; p.fac_vel_to_phys = 1; p.fac_hubbleflow = 0; p.fac_comov_to_phys = 1; p.box = 0;
    p.frac_frame_update = 0.02; p.frac_potential_update = 0.20; p.min_removed_per_pass = 5; p.min_len = 20; p.max_iter = 500;
    return p;
}

/* particle data as flat arrays; pos and vel hold 3 values per particle; h = kernel radius of compact support (0: Newtonian);
   utherm = thermal energy per unit mass (0 for non-gas); a pair interacts with the larger of its two kernel radii */
struct hbt_particles {const double *pos, *vel, *mass, *h, *utherm;};

/* kernel radius of the pair (a, b) */
KOKKOS_INLINE_FUNCTION double hbt_pair_radius(double ha, double hb) {return (ha > hb) ? ha : hb;}

KOKKOS_INLINE_FUNCTION double hbt_nearest(double dx, double box)
{
    if(box > 0) {if(dx > 0.5 * box) {dx -= box;} else if(dx < -0.5 * box) {dx += box;}}
    return dx;
}

/* sum over sources s != p of mass_s * phi(r_ps, max(h_p, h_s)); phi(r, h) = potential of a unit mass for G = 1 (negative) */
template <typename Kernel>
KOKKOS_INLINE_FUNCTION double hbt_potential_row(long p, const long *src, long nsrc, const hbt_particles &q, double box, const Kernel &phi)
{
    double sum = 0;
    const double x = q.pos[3 * p], y = q.pos[3 * p + 1], z = q.pos[3 * p + 2], hp = q.h[p];
    for(long j = 0; j < nsrc; j++)
    {
        const long s = src[j];
        if(s == p) {continue;}
        const double dx = hbt_nearest(x - q.pos[3 * s], box), dy = hbt_nearest(y - q.pos[3 * s + 1], box), dz = hbt_nearest(z - q.pos[3 * s + 2], box);
        sum += q.mass[s] * phi(sqrt(dx * dx + dy * dy + dz * dz), hbt_pair_radius(hp, q.h[s]));
    }
    return sum;
}

/* binding energy per unit mass in the frame (cm, vcm) of a particle at x with velocity w and thermal energy u: potential + kinetic (peculiar + Hubble flow) + thermal */
KOKKOS_INLINE_FUNCTION double hbt_binding_energy_at(const double *x, const double *w, double u, double pot, const double *cm, const double *vcm, const hbt_unbind_params &par)
{
    double v2 = 0;
    for(int k = 0; k < 3; k++)
    {
        const double dv = par.fac_vel_to_phys * (w[k] - vcm[k]) + par.fac_hubbleflow * par.fac_comov_to_phys * hbt_nearest(x[k] - cm[k], par.box);
        v2 += dv * dv;
    }
    return pot + 0.5 * v2 + u;
}
KOKKOS_INLINE_FUNCTION double hbt_binding_energy(long p, const hbt_particles &q, double pot, const double *cm, const double *vcm, const hbt_unbind_params &par)
{
    return hbt_binding_energy_at(q.pos + 3 * p, q.vel + 3 * p, q.utherm[p], pot, cm, vcm, par);
}

/* Velocity sums of the frame in fixed blocks of HBT_UNBIND_BLOCK members of the set's initial (index-ordered) list: within a block in
   list order, the block sums in block order, the first non-empty block starting the total. A set split over ranks in whole blocks
   gives the same bits for any number of ranks (hbt_unbind_dist.h); a set within one block gives the plain sequential sum. */
#define HBT_UNBIND_BLOCK 4096
struct hbt_block_sum
{
    double tot[3] = {0, 0, 0}, part[3] = {0, 0, 0}; int any = 0, open = 0;
    void add_block(const double *b) {for(int k = 0; k < 3; k++) {tot[k] = any ? tot[k] + b[k] : b[k];} any = 1;}
    void flush() {if(open) {add_block(part); for(int k = 0; k < 3; k++) {part[k] = 0;} open = 0;}}
};

/* rank (from the top) of the energy limit of a removal pass over num members: at most this many leave */
static inline long hbt_unbind_limit_rank(const hbt_unbind_params &par, long num)
{
    long j = (long)(par.frac_frame_update * num);
    if(j < par.min_removed_per_pass) {j = par.min_removed_per_pass;}
    if(j < 1) {j = 1;}
    if(j > num - 1) {j = num - 1;}
    return j;
}

/* binding energies of the members d[0..num) in the frame (cm, vcm): energy[d[i]] and work[i]; returns the number of values that are not finite */
static inline long hbt_energy_pass_host(const hbt_unbind_params &par, const hbt_particles &q, const long *d, long num, const double *pot, const double *cm, const double *vcm, double *energy, double *work)
{
    long nbad = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:nbad) if(num > 4096)
#endif
    for(long i = 0; i < num; i++) {energy[d[i]] = hbt_binding_energy(d[i], q, pot[d[i]], cm, vcm, par); work[i] = energy[d[i]]; if(!isfinite(work[i])) {nbad++;}}
    return nbad;
}

/* the same, chosen by the provider type: a provider that runs its kernels elsewhere overloads it (hbt_kokkos.h) */
template <typename Provider>
static inline long hbt_energy_pass(const Provider &, const hbt_unbind_params &par, const hbt_particles &q, const long *d, long num, const double *pot, const double *cm, const double *vcm, double *energy, double *work)
{
    return hbt_energy_pass_host(par, q, d, num, pot, cm, vcm, energy, work);
}

/* Unbinds the set d[0..num). Returns the number of bound members, left in d[0..) in index order.
   pot, energy, work: indexed by particle (as the arrays in q); removed: room for num entries.
   On return pot and energy hold, for the bound members, the potential and binding energy of the last frame.
   With status 2 the set is returned as it stood and must be discarded.
   Provider: sum(tgt, ntgt, src, nsrc, out) sets out[tgt[i]] = sum over src (self excluded) of mass * phi.
   A provider returning false requests a CPU retry of the original set (status hbt_unbind_retry_cpu). */
template <typename Provider>
static inline long hbt_unbind(const hbt_unbind_params &par, const hbt_particles &q, const Provider &prov, long *d, long num,
                              double *pot, double *energy, long *removed, double *work, hbt_unbind_info *info)
{
    info->status = 0; info->iterations = 0; info->last_removed = 0;
    if(num <= 0) {return 0;}
    std::sort(d, d + num);
    const double potfac = par.G / par.fac_comov_to_phys;
    long num_removed = 0, totremoved = 0; int recompute_all = 1, iter = 0;
    std::vector<long> bstart;   /* first particle of every block of the initial list */
    for(long i = 0; i < num; i += HBT_UNBIND_BLOCK) {bstart.push_back(d[i]);}
    const long nblk = (long)bstart.size();
    do
    {
        const long *sources = recompute_all ? d : removed;
        const long nsrc = recompute_all ? num : num_removed;
        if constexpr(std::is_void_v<decltype(prov.sum(d, num, sources, nsrc, work))>)
        {
            prov.sum(d, num, sources, nsrc, work);
        }
        else if(!prov.sum(d, num, sources, nsrc, work))
        {
            info->status = hbt_unbind_retry_cpu;
            return 0;
        }
        if(recompute_all)
        {
            for(long i = 0; i < num; i++) {pot[d[i]] = potfac * work[d[i]];}
        }
        else
        {
            for(long i = 0; i < num; i++) {pot[d[i]] -= potfac * work[d[i]];}
        }
        long pmin = d[0];
        for(long i = 1; i < num; i++) {if(pot[d[i]] < pot[pmin]) {pmin = d[i];}}
        num_removed = 0;
        long unbound;
        do
        {
            double mass = 0, s[3] = {0, 0, 0}, v[3];
            hbt_block_sum vs; long b = 0;
            for(long i = 0; i < num; i++)
            {
                const long p = d[i]; const double m = q.mass[p];
                mass += m;
                for(int k = 0; k < 3; k++) {s[k] += m * hbt_nearest(q.pos[3 * p + k] - q.pos[3 * pmin + k], par.box);}
                while(b + 1 < nblk && p >= bstart[b + 1]) {vs.flush(); b++;}
                for(int k = 0; k < 3; k++) {vs.part[k] += m * q.vel[3 * p + k];}
                vs.open = 1;
            }
            vs.flush();
            for(int k = 0; k < 3; k++) {v[k] = vs.tot[k];}
            double cm[3];
            unbound = 0;
            if(!(mass > 0)) {info->status = 2; break;}
            for(int k = 0; k < 3; k++) {cm[k] = q.pos[3 * pmin + k] + s[k] / mass; v[k] /= mass;}
            const long nbad = hbt_energy_pass(prov, par, q, d, num, pot, cm, v, energy, work);
            if(nbad > 0) {info->status = 2; break;}
            /* energy of rank j from the top: at most j members leave in this pass */
            const long j = hbt_unbind_limit_rank(par, num);
            std::nth_element(work, work + j, work + num, std::greater<double>());
            const double energy_limit = work[j];
            long keep = 0;
            for(long i = 0; i < num; i++)
            {
                const long p = d[i];
                if(energy[p] > 0 && energy[p] > energy_limit) {removed[num_removed++] = p; unbound++;} else {d[keep++] = p;}
            }
            num = keep;
        }
        while(unbound > 0 && num >= par.min_len && num_removed < par.frac_potential_update * num);
        totremoved = num_removed; info->last_removed = num_removed; info->iterations = ++iter;
        if(info->status != 0) {break;}
        if(iter > par.max_iter) {info->status = 1; break;}
        if(recompute_all) {if(totremoved > 0) {recompute_all = 0;}}
        else if(totremoved == 0) {recompute_all = 1; totremoved = 1;}
    }
    while(totremoved > 0 && num >= par.min_len);
    return num;
}

#endif
