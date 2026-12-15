#ifndef HBT_KOKKOS_H
#define HBT_KOKKOS_H
/* Host-side potential provider and device dispatch declarations. The device kernels are instantiated in hbt_kokkos.cc. */
#include <memory>
#include <new>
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

template <typename Backend, typename Kernel>
struct hbt_kokkos_potential : hbt_tree_potential<Kernel>
{
    Backend be;
    mutable bool offload = be.enabled();
    mutable std::vector<double> xt, ht, res;
    mutable std::vector<long> self;

    bool sum(const long *tgt, long ntgt, const long *src, long nsrc, double *out) const {return sum_part(tgt, ntgt, src, nsrc, out, 0, ntgt, 0);}

    bool sum_part(const long *tgt, long ntgt, const long *src, long nsrc, double *out, long i0, long i1, long off) const
    {
        if(!offload || this->use_direct(ntgt, nsrc))
        {
            hbt_tree_potential<Kernel>::sum_part(tgt, ntgt, src, nsrc, out, i0, i1, off);
            return true;
        }

        const long n = i1 - i0;
        hbt_tree_storage store;
        bool tree = false;
        bool ok = true;
        try {
            tree = n > 0 && this->build_tree(tgt, ntgt, src, nsrc, store);
            if(tree)
            {
                xt.resize(3 * (size_t)n); ht.resize(n); self.resize(n); res.resize(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n > 1024)
#endif
                for(long long j = 0; j < n; j++)
                {
                    const long p = tgt[i0 + j];
                    self[j] = p; ht[j] = this->q.h[p];
                    for(int k = 0; k < 3; k++) {xt[3 * j + k] = hbt_nearest(this->q.pos[3 * p + k] - store.ref[k], this->box);}
                }
                ok = be.try_tree_sum(store.view(), nsrc, xt.data(), ht.data(), self.data(), n, this->theta_squared(), res.data());
            }
        } catch(...) {ok = false;}
        if(!ok)
        {
            offload = false; be.reset();
            std::vector<double>().swap(xt); std::vector<double>().swap(ht); std::vector<double>().swap(res);
            std::vector<long>().swap(self);
            return false;
        }
        if(n <= 0) {return true;}
        if(!tree) {this->sum_direct_part(tgt, src, nsrc, out, i0, i1, off); return true;}
        const hbt_tree_view t = store.view();
        const double theta2 = this->theta_squared();
        /* A NaN from the device marks a walk to evaluate in host arithmetic. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(n > 1024)
#endif
        for(long long j = 0; j < n; j++)
        {
            out[self[j] - off] = isnan(res[j]) ? hbt_tree_walk(t, xt.data() + 3 * j, ht[j], self[j], theta2, this->phi) : res[j];
        }
        return true;
    }
};

/* Use the same host binding-energy pass for the Kokkos potential provider. */
template <typename Backend, typename Kernel>
static inline long hbt_energy_pass(const hbt_kokkos_potential<Backend, Kernel> &, const hbt_unbind_params &par, const hbt_particles &q, const long *d, long num, const double *pot, const double *cm, const double *vcm, double *energy, double *work)
{
    return hbt_energy_pass_host(par, q, d, num, pot, cm, vcm, energy, work);
}

/* The GIZMO backend uses the run's hbt_gizmo_pair_potential and owns its device workspace. */
bool hbt_gizmo_device_enabled();

struct hbt_gizmo_kokkos_backend
{
    bool enabled() const {return hbt_gizmo_device_enabled();}
    bool try_tree_sum(const hbt_tree_view &t, long nsrc, const double *xt, const double *ht, const long *self, long ntgt, double theta2, double *res) const;
    void reset() const {scratch.reset();}
    void tree_sum(const hbt_tree_view &t, long nsrc, const double *xt, const double *ht, const long *self, long ntgt, double theta2, double *res) const;
    void direct_sum(const double *sx, const double *sm, const double *sh, const long *sid, long nsrc, const double *xt, const double *ht, const long *self, long ntgt, double box, double *res) const;
    long energies(const double *pos, const double *vel, const double *utherm, const double *pot, long n, const double *cm, const double *vcm, const hbt_unbind_params &par, double *energy) const;

private:
    struct workspace;
    struct destroy {void operator()(workspace *p) const;};
    mutable std::unique_ptr<workspace, destroy> scratch;
};
template <typename Kernel> using hbt_gizmo_offload_potential = hbt_kokkos_potential<hbt_gizmo_kokkos_backend, Kernel>;

struct hbt_so_state;
struct hbt_gizmo_so_batch
{
    bool init(const hbt_tree_view &t, long nsrc, const double *gpos, long ng, int nd);
    bool sum(const hbt_so_state *st, double box, double *mass);
    void reset() {scratch.reset();}

private:
    struct workspace;
    struct destroy {void operator()(workspace *p) const;};
    std::unique_ptr<workspace, destroy> scratch;
};

#endif
