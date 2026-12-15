#ifndef HBT_KOKKOS_H
#define HBT_KOKKOS_H
/* Potential provider for hbt_unbind whose hot loops run in a backend (Kokkos kernels on the host or on a device):
   the tree walk over the targets, the direct sum over large sets, and the binding energies of the members.
   This header needs no Kokkos: the provider prepares compact arrays on the host (tree build, target positions, member
   data) and hands them to the backend, which owns the transfer to its memory and the parallel loop.
   Backends: hbt_kokkos_backend<Kernel, ExecutionSpace> (hbt_kokkos_kernels.h; any Kokkos execution space) and
   hbt_gizmo_kokkos_backend (GIZMO: the run's pair potential on Kokkos::DefaultExecutionSpace, compiled in hbt_kokkos.cc
   with the device compiler).
   Every target and every member is evaluated by the same sequential function as on the plain host path
   (hbt_tree_walk; hbt_potential_row_compact = hbt_potential_row on compact arrays; hbt_binding_energy), and the sums
   over members that set the frame stay on the host in index order. A host backend therefore gives bitwise the result
   of hbt_tree_potential when both are compiled with the same floating-point contraction; a device differs by its own
   contraction and math library.
   Sets with sources x targets <= direct_below^2 are summed on the host (a transfer would cost more than the sum). */
#include <vector>
#include "hbt_tree_potential.h"

/* hbt_potential_row on compact arrays: target at xt (as stored, not unwrapped) with kernel radius ht and particle index self;
   sources j with position sx[3j..], mass sm[j], kernel radius sh[j], particle index sid[j] */
template <typename Kernel>
KOKKOS_INLINE_FUNCTION double hbt_potential_row_compact(const double *xt, double ht, long self, const double *sx, const double *sm, const double *sh, const long *sid, long nsrc, double box, const Kernel &phi)
{
    double sum = 0;
    const double x = xt[0], y = xt[1], z = xt[2];
    for(long j = 0; j < nsrc; j++)
    {
        if(sid[j] == self) {continue;}
        const double dx = hbt_nearest(x - sx[3 * j], box), dy = hbt_nearest(y - sx[3 * j + 1], box), dz = hbt_nearest(z - sx[3 * j + 2], box);
        const double hs = sh[j];
        sum += sm[j] * phi(sqrt(dx * dx + dy * dy + dz * dz), (ht > hs) ? ht : hs);
    }
    return sum;
}

/* Backend interface (all pointers are host memory):
     void tree_sum(const hbt_tree_view &t, long nsrc, const double *xt, const double *ht, const long *self, long ntgt, double theta2, double *res) const;
       res[i] = hbt_tree_walk(t, xt + 3 i, ht[i], self[i], theta2, phi); t holds nsrc sources (xt unwrapped as the tree)
     void direct_sum(const double *sx, const double *sm, const double *sh, const long *sid, long nsrc,
                     const double *xt, const double *ht, const long *self, long ntgt, double box, double *res) const;
       res[i] = hbt_potential_row_compact(xt + 3 i, ht[i], self[i], sx, sm, sh, sid, nsrc, box, phi)
     long energies(const double *pos, const double *vel, const double *utherm, const double *pot, long n,
                   const double *cm, const double *vcm, const hbt_unbind_params &par, double *energy) const;
       energy[i] = hbt_binding_energy of member i (compact arrays); returns the number of values that are not finite */
template <typename Backend, typename Kernel>
struct hbt_offload_potential
{
    hbt_particles q; double box; Kernel phi; hbt_tree_params par;
    Backend be;
    long energy_offload_min = 65536;   /* member sets below this size get their binding energies from the host loop */

    void sum(const long *tgt, long ntgt, const long *src, long nsrc, double *out) const
    {
        if(ntgt <= 0) return;
        int direct = (nsrc <= 0) || ((double)nsrc * (double)ntgt <= (double)par.direct_below * (double)par.direct_below);
        if(direct)
        {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64)
#endif
            for(long i = 0; i < ntgt; i++) {out[tgt[i]] = hbt_potential_row(tgt[i], src, nsrc, q, box, phi);}
            return;
        }
        hbt_tree_storage store;
        store.build(q, box, src, nsrc, par.leaf_size);
        if(box > 0)
        {   /* sources and targets together must span less than half a period (as hbt_tree_potential) */
            double lo[3], hi[3];
            for(int k = 0; k < 3; k++) {lo[k] = store.lo[k]; hi[k] = store.hi[k];}
            for(long i = 0; i < ntgt; i++) {for(int k = 0; k < 3; k++) {const double v = hbt_nearest(q.pos[3 * tgt[i] + k] - store.ref[k], box); if(v < lo[k]) {lo[k] = v;} if(v > hi[k]) {hi[k] = v;}}}
            for(int k = 0; k < 3; k++) {if(hi[k] - lo[k] >= 0.5 * box) {direct = 1;}}
        }
        std::vector<double> xt(3 * (size_t)ntgt + 3), ht((size_t)ntgt + 1), res((size_t)ntgt + 1);
        std::vector<long> self((size_t)ntgt + 1);
        for(long i = 0; i < ntgt; i++) {self[i] = tgt[i]; ht[i] = q.h[tgt[i]];}
        if(direct)
        {
            std::vector<double> sx(3 * (size_t)nsrc + 3), sm((size_t)nsrc + 1), sh((size_t)nsrc + 1); std::vector<long> sid((size_t)nsrc + 1);
            for(long j = 0; j < nsrc; j++) {const long s = src[j]; sid[j] = s; sm[j] = q.mass[s]; sh[j] = q.h[s]; for(int k = 0; k < 3; k++) {sx[3 * j + k] = q.pos[3 * s + k];}}
            for(long i = 0; i < ntgt; i++) {for(int k = 0; k < 3; k++) {xt[3 * i + k] = q.pos[3 * tgt[i] + k];}}
            be.direct_sum(sx.data(), sm.data(), sh.data(), sid.data(), nsrc, xt.data(), ht.data(), self.data(), ntgt, box, res.data());
        }
        else
        {
            for(long i = 0; i < ntgt; i++) {for(int k = 0; k < 3; k++) {xt[3 * i + k] = hbt_nearest(q.pos[3 * tgt[i] + k] - store.ref[k], box);}}
            const double theta2 = (par.theta > 0) ? par.theta * par.theta : 0.;
            be.tree_sum(store.view(), nsrc, xt.data(), ht.data(), self.data(), ntgt, theta2, res.data());
        }
        for(long i = 0; i < ntgt; i++) {out[tgt[i]] = res[i];}
    }
};

/* binding energies through the backend (overload of hbt_unbind_core.h's hbt_energy_pass for this provider) */
template <typename Backend, typename Kernel>
static inline long hbt_energy_pass(const hbt_offload_potential<Backend, Kernel> &prov, const hbt_unbind_params &par, const hbt_particles &q, const long *d, long num, const double *pot, const double *cm, const double *vcm, double *energy, double *work)
{
    if(num < prov.energy_offload_min) {return hbt_energy_pass_host(par, q, d, num, pot, cm, vcm, energy, work);}
    std::vector<double> mp(3 * (size_t)num + 3), mv(3 * (size_t)num + 3), mu((size_t)num + 1), mpot((size_t)num + 1);
    for(long i = 0; i < num; i++)
    {
        const long p = d[i];
        for(int k = 0; k < 3; k++) {mp[3 * i + k] = q.pos[3 * p + k]; mv[3 * i + k] = q.vel[3 * p + k];}
        mu[i] = q.utherm[p]; mpot[i] = pot[p];
    }
    const long nbad = prov.be.energies(mp.data(), mv.data(), mu.data(), mpot.data(), num, cm, vcm, par, work);
    for(long i = 0; i < num; i++) {energy[d[i]] = work[i];}
    return nbad;
}

/* GIZMO: the run's pair potential (hbt_kernel_gizmo.h) on Kokkos::DefaultExecutionSpace; defined in hbt_kokkos.cc.
   The backend's kernel is fixed: use hbt_gizmo_offload_potential with Kernel = hbt_gizmo_pair_potential only (small sets
   are summed on the host with the provider's phi, which must be the same function). */
struct hbt_gizmo_kokkos_backend
{
    void tree_sum(const hbt_tree_view &t, long nsrc, const double *xt, const double *ht, const long *self, long ntgt, double theta2, double *res) const;
    void direct_sum(const double *sx, const double *sm, const double *sh, const long *sid, long nsrc, const double *xt, const double *ht, const long *self, long ntgt, double box, double *res) const;
    long energies(const double *pos, const double *vel, const double *utherm, const double *pot, long n, const double *cm, const double *vcm, const hbt_unbind_params &par, double *energy) const;
};
template <typename Kernel> using hbt_gizmo_offload_potential = hbt_offload_potential<hbt_gizmo_kokkos_backend, Kernel>;

#endif
