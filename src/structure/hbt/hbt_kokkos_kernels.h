#ifndef HBT_KOKKOS_KERNELS_H
#define HBT_KOKKOS_KERNELS_H
/* Kokkos kernels and reusable device storage for HBT. */
#include <Kokkos_Core.hpp>
#include <math.h>
#include "hbt_kokkos.h"

/* read-only host array as seen by the kernels of Exec; ok is set false on allocation/copy failure */
template <typename T, typename Exec>
struct hbt_kk_in
{
    Kokkos::View<T *, typename Exec::memory_space> v;
    const T *p;
    bool ok;
    hbt_kk_in(const T *host, long n, const char *label) : p(host), ok(true)
    {
        if(Kokkos::SpaceAccessibility<Exec, Kokkos::HostSpace>::accessible || n <= 0) {return;}
        try {
            v = Kokkos::View<T *, typename Exec::memory_space>(Kokkos::view_alloc(std::string(label), Kokkos::WithoutInitializing), (size_t)n);
            Kokkos::View<const T *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged> > h(host, (size_t)n);
            Kokkos::deep_copy(v, h);
            p = v.data();
        } catch(...) {
            v = Kokkos::View<T *, typename Exec::memory_space>();
            p = nullptr;
            ok = false;
        }
    }
};

/* host result array the kernels of Exec write; fetch() after the loop; ok is set false on failure */
template <typename T, typename Exec>
struct hbt_kk_out
{
    Kokkos::View<T *, typename Exec::memory_space> v;
    T *p, *host; long n;
    bool ok;
    hbt_kk_out(T *host_, long n_, const char *label) : p(host_), host(host_), n(n_), ok(true)
    {
        if(Kokkos::SpaceAccessibility<Exec, Kokkos::HostSpace>::accessible || n <= 0) {return;}
        try {
            v = Kokkos::View<T *, typename Exec::memory_space>(Kokkos::view_alloc(std::string(label), Kokkos::WithoutInitializing), (size_t)n);
            p = v.data();
        } catch(...) {
            v = Kokkos::View<T *, typename Exec::memory_space>();
            p = nullptr;
            ok = false;
        }
    }
    bool fetch()
    {
        if(!ok) {return false;}
        if(p == host || n <= 0) {return true;}
        try {
            Kokkos::View<T *, Kokkos::HostSpace, Kokkos::MemoryTraits<Kokkos::Unmanaged> > h(host, (size_t)n);
            Kokkos::deep_copy(h, v);
            return true;
        } catch(...) {
            ok = false;
            return false;
        }
    }
};

template <typename T, typename Exec>
struct hbt_kk_buffer
{
    using space = typename Exec::memory_space;
    using unmanaged = Kokkos::MemoryTraits<Kokkos::Unmanaged>;
    Kokkos::View<T *, space> v;

    size_t growth_bytes(size_t n) const {return n > v.extent(0) ? n * sizeof(T) : 0;}
    void reserve(size_t n, const char *label)
    {
        if(n <= v.extent(0)) {return;}
        v = {};
        v = Kokkos::View<T *, space>(Kokkos::view_alloc(std::string(label), Kokkos::WithoutInitializing), n);
    }

    T *put(const T *src, size_t n, size_t off = 0) const
    {
        T *dst = v.data() + off;
        Kokkos::deep_copy(Kokkos::View<T *, space, unmanaged>(dst, n),
                          Kokkos::View<const T *, Kokkos::HostSpace, unmanaged>(src, n));
        return dst;
    }

    void get(T *dst, size_t n, size_t off = 0) const
    {
        Kokkos::deep_copy(Kokkos::View<T *, Kokkos::HostSpace, unmanaged>(dst, n),
                          Kokkos::View<const T *, space, unmanaged>(v.data() + off, n));
    }
};

/* The SO walk only needs geometry, masses and traversal offsets. */
template <typename Exec>
struct hbt_kk_tree
{
    hbt_kk_buffer<double, Exec> values;
    hbt_kk_buffer<long, Exec> indices;

    size_t growth_bytes(size_t nn, size_t ns, bool so) const
    {
        return values.growth_bytes((so ? 5 : 10) * nn + (so ? 4 : 5) * ns)
            + indices.growth_bytes(3 * nn + (so ? 0 : ns));
    }

    hbt_tree_view upload(const hbt_tree_view &t, size_t ns, bool so)
    {
        const size_t nn = t.nnodes;
        values.reserve((so ? 5 : 10) * nn + (so ? 4 : 5) * ns, "hbt_tree_values");
        indices.reserve(3 * nn + (so ? 0 : ns), "hbt_tree_indices");
        hbt_tree_view d{};
        d.nnodes = t.nnodes;
        for(int k = 0; k < 3; k++) {d.ref[k] = t.ref[k];}
        d.com = values.put(t.com, 3 * nn);
        d.mass = values.put(t.mass, nn, 3 * nn);
        d.rmax = values.put(t.rmax, nn, 4 * nn);
        d.x = values.put(t.x, 3 * ns, 5 * nn);
        d.m = values.put(t.m, ns, 5 * nn + 3 * ns);
        d.skip = indices.put(t.skip, nn);
        d.first = indices.put(t.first, nn, nn);
        d.count = indices.put(t.count, nn, 2 * nn);
        if(!so)
        {
            const size_t off = 5 * nn + 4 * ns;
            d.cen = values.put(t.cen, 3 * nn, off);
            d.hmax = values.put(t.hmax, nn, off + 3 * nn);
            d.len = values.put(t.len, nn, off + 4 * nn);
            d.h = values.put(t.h, ns, off + 5 * nn);
            d.id = indices.put(t.id, ns, 3 * nn);
        }
        return d;
    }
};

struct hbt_kk_frame {double cm[3], vcm[3];};

template <typename Kernel, typename Exec = Kokkos::DefaultExecutionSpace>
struct hbt_kokkos_backend
{
    Kernel phi;
    using range = Kokkos::RangePolicy<Exec, Kokkos::IndexType<long>>;
    mutable hbt_kk_tree<Exec> tree;
    mutable hbt_kk_buffer<double, Exec> targets;
    mutable hbt_kk_buffer<long, Exec> ids;
    bool (*has_room)(size_t) = nullptr;
    bool (*check_error)(const char *, long) = nullptr;

    bool enabled() const {return Kokkos::is_initialized();}
    void reset() const {tree = {}; targets = {}; ids = {};}

    bool try_tree_sum(const hbt_tree_view &t, long nsrc, const double *xt, const double *ht, const long *self, long ntgt, double theta2, double *res) const
    {
        if(ntgt <= 0) {return true;}
        if(t.nnodes <= 0) {std::fill_n(res, ntgt, 0.); return true;}
        const size_t n = ntgt;
        const size_t grow = tree.growth_bytes(t.nnodes, nsrc, false) + targets.growth_bytes(5 * n) + ids.growth_bytes(n);
        if(grow && has_room && !has_room(grow)) {return false;}
        try {
            targets.reserve(5 * n, "hbt_tree_targets"); ids.reserve(n, "hbt_tree_target_ids");
            const hbt_tree_view d = tree.upload(t, nsrc, false);
            const double *xp = targets.put(xt, 3 * n), *hp = targets.put(ht, n, 3 * n);
            const long *sp = ids.put(self, n);
            double *rp = targets.v.data() + 4 * n;
            const Kernel k = phi;
            const Exec exec;
            Kokkos::parallel_for("hbt_tree_sum", range(exec, 0, ntgt), KOKKOS_LAMBDA(const long i) {
                rp[i] = hbt_tree_walk<true>(d, xp + 3 * i, hp[i], sp[i], theta2, k);
            });
            if(check_error && !check_error("hbt_tree_sum", ntgt)) {return false;}
            exec.fence();
            if(check_error && !check_error("hbt_tree_sum", ntgt)) {return false;}
            targets.get(res, n, 4 * n);
        } catch(...) {return false;}
        return true;
    }

    void tree_sum(const hbt_tree_view &t, long nsrc, const double *xt, const double *ht, const long *self, long ntgt, double theta2, double *res) const
    {
        if(!try_tree_sum(t, nsrc, xt, ht, self, ntgt, theta2, res)) {std::fill_n(res, ntgt, NAN); return;}
        for(long i = 0; i < ntgt; i++)
        {
            if(isnan(res[i])) {res[i] = hbt_tree_walk(t, xt + 3 * i, ht[i], self[i], theta2, phi);}
        }
    }

    void direct_sum(const double *sx, const double *sm, const double *sh, const long *sid, long nsrc, const double *xt, const double *ht, const long *self, long ntgt, double box, double *res) const
    {
        if(ntgt <= 0) {return;}
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) if(ntgt > 64)
#endif
        for(long long i = 0; i < ntgt; i++)
        {
            res[i] = hbt_potential_row_compact(xt + 3 * i, ht[i], self[i], sx, sm, sh, sid, nsrc, box, phi);
        }
    }

    long energies(const double *pos, const double *vel, const double *utherm, const double *pot, long n, const double *cm, const double *vcm, const hbt_unbind_params &par, double *energy) const
    {
        if(n <= 0) {return 0;}
        if(has_room && !has_room((size_t)9 * n * sizeof(double))) {return n;}
        hbt_kk_in<double, Exec> x(pos, 3 * n, "hbt_epos"), v(vel, 3 * n, "hbt_evel"), u(utherm, n, "hbt_eu"), w(pot, n, "hbt_epot");
        hbt_kk_out<double, Exec> out(energy, n, "hbt_energy");
        if(!(x.ok && v.ok && u.ok && w.ok && out.ok)) {printf("SUBFIND_HBT: Kokkos device allocation failed in energies\n"); return n;}
        hbt_particles qq; qq.pos = x.p; qq.vel = v.p; qq.mass = 0; qq.h = 0; qq.utherm = u.p;
        hbt_kk_frame fr; for(int j = 0; j < 3; j++) {fr.cm[j] = cm[j]; fr.vcm[j] = vcm[j];}
        const hbt_unbind_params pp = par; const double *wp = w.p; double *ep = out.p;
        long nbad = 0;
        try {
            Kokkos::parallel_reduce("hbt_energies", range(0, n), KOKKOS_LAMBDA(const long i, long &bad)
            {
                const double e = hbt_binding_energy(i, qq, wp[i], fr.cm, fr.vcm, pp);
                ep[i] = e; if(!Kokkos::isfinite(e)) {bad++;}
            }, nbad);
            Exec().fence();
        } catch(...) {
            return n;
        }
        if(!out.fetch()) {return n;}
        return nbad;
    }
};

/* GIZMO's device translation unit includes gpu_all_mirror.h and the pair kernel before this header. */
#if defined(GIZMO_GPU_ENSURE_ALL_FRESH) && defined(FOF) && defined(SUBFIND_HBT)
#include "../../declarations/gpu_error_check.h"
#include "hbt_so_core.h"

static bool hbt_device_has_room(size_t bytes)
{
    size_t free_bytes = 0, total_bytes = 0;
    return !gizmo_gpu_device_memory(&free_bytes, &total_bytes) || bytes <= free_bytes / 2;
}

bool hbt_gizmo_device_enabled()
{
    return Kokkos::is_initialized() && !gizmo_gpu_is_host_backend();
}

struct hbt_gizmo_kokkos_backend::workspace : hbt_kokkos_backend<hbt_gizmo_pair_potential>
{
    workspace()
    {
        has_room = hbt_device_has_room;
        check_error = [](const char *k, long n) {return gizmo_gpu_check_last_error(k, n, 0) == 0;};
    }
};

void hbt_gizmo_kokkos_backend::destroy::operator()(workspace *p) const {delete p;}

bool hbt_gizmo_kokkos_backend::try_tree_sum(const hbt_tree_view &t, long nsrc, const double *xt, const double *ht, const long *self, long ntgt, double theta2, double *res) const
{
    if(!scratch) {scratch.reset(new workspace);}
    GIZMO_GPU_ENSURE_ALL_FRESH();
    return scratch->try_tree_sum(t, nsrc, xt, ht, self, ntgt, theta2, res);
}

struct hbt_gizmo_so_batch::workspace
{
    using exec = Kokkos::DefaultExecutionSpace;
    hbt_kk_tree<exec> tree;
    hbt_tree_view view;
    hbt_kk_buffer<double, exec> positions, masses;
    hbt_kk_buffer<hbt_so_state, exec> states;
    long n;
    int nd;
};

void hbt_gizmo_so_batch::destroy::operator()(workspace *p) const {delete p;}

bool hbt_gizmo_so_batch::init(const hbt_tree_view &t, long nsrc, const double *gpos, long ng, int nd)
{
    const long n = ng * nd;
    try {
        scratch.reset(new workspace);
        const size_t bytes = scratch->tree.growth_bytes(t.nnodes, nsrc, true)
            + scratch->positions.growth_bytes(3 * (size_t)ng) + scratch->masses.growth_bytes(n) + scratch->states.growth_bytes(n);
        if(!hbt_device_has_room(bytes)) {reset(); return false;}
        GIZMO_GPU_ENSURE_ALL_FRESH();
        scratch->view = scratch->tree.upload(t, nsrc, true);
        scratch->positions.reserve(3 * (size_t)ng, "hbt_so_positions");
        scratch->positions.put(gpos, 3 * (size_t)ng);
        scratch->masses.reserve(n, "hbt_so_masses");
        scratch->states.reserve(n, "hbt_so_states");
        scratch->n = n; scratch->nd = nd;
    } catch(...) {reset(); return false;}
    return true;
}

bool hbt_gizmo_so_batch::sum(const hbt_so_state *st, double box, double *mass)
{
    try {
        using exec = workspace::exec;
        const long n = scratch->n;
        const int nd = scratch->nd;
        const hbt_tree_view view = scratch->view;
        const hbt_so_state *state = scratch->states.put(st, n);
        const double *pos = scratch->positions.v.data();
        double *out = scratch->masses.v.data();
        const exec ex;
        Kokkos::parallel_for("hbt_so_sum", Kokkos::RangePolicy<exec, Kokkos::IndexType<long>>(ex, 0, n), KOKKOS_LAMBDA(const long i) {
            out[i] = hbt_so_query<true>(view, pos + 3 * (i / nd), state[i], box);
        });
        if(gizmo_gpu_check_last_error("hbt_so_sum", n, 0) != 0) {reset(); return false;}
        ex.fence();
        if(gizmo_gpu_check_last_error("hbt_so_sum", n, 0) != 0) {reset(); return false;}
        scratch->masses.get(mass, n);
    } catch(...) {reset(); return false;}
    return true;
}
#endif

#endif
