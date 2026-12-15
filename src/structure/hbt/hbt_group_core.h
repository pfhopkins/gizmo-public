#ifndef HBT_GROUP_CORE_H
#define HBT_GROUP_CORE_H
/* SUBFIND-HBT processing of one FOF group, after GADGET-4 subfind/subfind_history.cc (subfind_hbt_single_group, serial
   path): candidates are the previous subhaloes present in the group; short candidates are dropped; the candidate with
   the largest summed previous length is the background; every other candidate is unbound on its own and is a subhalo
   if enough members stay bound; everything else (never bound before, dropped, removed, the background) is unbound
   last as one set. Subhaloes are ranked by length (rank 0: main), members by binding energy.
   Without previous information every group becomes one subhalo (the seed).
   Ties: equal summed previous lengths go to the candidate with more members here (as GADGET-4, which sorts by length
   first), then to the lower previous number; equal subhalo lengths keep candidate order in the rank (stable sort).
   Differences from GADGET-4: previous sizes are exact (GADGET-4 stores them in 2 bytes, relative error 1.2e-4, so
   near-ties of the sums can differ); the pool subhalo reports the background candidate's previous number as its own
   (GADGET-4 gives it a fiducial number; it is not a progenitor link); a failed unbinding drops the set and is counted
   in nfail (GADGET-4 terminates), the caller has to look at nfail.
   Host code over the group's flat arrays (hbt_particles + member list); no GIZMO globals, no MPI. The unbinding runs
   through hbt_unbind with the tree / direct potential provider; loops over members are parallel_for / reductions. */
#include <vector>
#include <algorithm>
#include <new>
#include "hbt_tree_potential.h"
#include "hbt_history_core.h"

#define HBT_NTYPES_GROUP 6

/* potential provider of the group processing: a template over the kernel with members q, box, phi, par and sum() (default: the host tree) */
#ifndef HBT_GROUP_POTENTIAL
#define HBT_GROUP_POTENTIAL hbt_tree_potential
#endif

typedef struct
{
    long min_len;             /* smallest subhalo (GADGET-4 DesLinkNgb) */
    int background_by_prevlen; /* 1: background = candidate with the largest summed previous length (GADGET-4); 0: with the most members here */
} hbt_group_params;

static inline hbt_group_params hbt_group_params_default(void) {hbt_group_params p; p.min_len = 20; p.background_by_prevlen = 1; return p;}

/* outcome of the unbinding of one set: st 0 too short or dissolved, 1 a subhalo, 2 failed unbinding; the bound members (list
   positions, increasing) with potential and binding energy */
struct hbt_set_outcome {int st = 0; std::vector<long> mem; std::vector<double> pot, en;};

/* Optional evaluation of the sets elsewhere (collective processing of a large group by several ranks, hbt_collective_mpi.h):
   cands(sets, out): every candidate except the background, in candidate order (called once per group, also with no sets);
   pool(set, out): the background set (called once per group). Each must give the outcome of hbt_process_group's own unbinding of
   that set, which holds for a set unbound on its own compact copy (hbt_unbind_compact) when idx is increasing in the list position. */
struct hbt_group_runner
{
    std::function<void(const std::vector<std::vector<long> > &, std::vector<hbt_set_outcome> &)> cands;
    std::function<void(const std::vector<long> &, hbt_set_outcome &)> pool;
};

/* Unbinding of a set held as its own particle arrays q (members 0 .. m-1 in increasing particle index of the original set):
   the outcome hbt_process_group's unbinding gives for that set, with members as positions 0 .. m-1 (renumbering keeps the
   order, and with it every sum, tie and block of the unbinding). par.min_len: the group's smallest subhalo. */
template <typename Kernel>
static inline void hbt_unbind_compact(const hbt_unbind_params &par, const hbt_tree_params &tp, const hbt_particles &q, long m, const Kernel &phi, hbt_set_outcome &o)
{
    o = hbt_set_outcome();
    if(m < par.min_len) {return;}
    std::vector<long> d(m), removed(m); std::vector<double> pot(m), energy(m), work(m);
    for(long i = 0; i < m; i++) {d[i] = i;}
    HBT_GROUP_POTENTIAL<Kernel> prov; prov.q = q; prov.box = par.box; prov.phi = phi; prov.par = tp;
    hbt_unbind_info info;
    long nb = hbt_unbind(par, q, prov, d.data(), m, pot.data(), energy.data(), removed.data(), work.data(), &info);
    if(info.status == hbt_unbind_retry_cpu)
    {
        for(long i = 0; i < m; i++) {d[i] = i;}
        hbt_tree_potential<Kernel> cpu; cpu.q = q; cpu.box = par.box; cpu.phi = phi; cpu.par = tp;
        nb = hbt_unbind(par, q, cpu, d.data(), m, pot.data(), energy.data(), removed.data(), work.data(), &info);
    }
    if(info.status != 0) {o.st = 2; return;}
    if(nb < par.min_len) {return;}
    o.st = 1;
    for(long k = 0; k < nb; k++) {o.mem.push_back(d[k]); o.pot.push_back(pot[d[k]]); o.en.push_back(energy[d[k]]);}
}

struct hbt_group_result
{
    /* per member (list position) */
    std::vector<long> sub;             /* subhalo rank in the group, -1: bound to none */
    std::vector<double> pot, energy;   /* potential and binding energy from the unbinding that bound it (physical; undefined if sub = -1) */
    /* per subhalo, by rank */
    std::vector<long> len, first;      /* members: order[first .. first + len) */
    std::vector<long long> prev_nr;    /* previous subhalo number; for the pool subhalo that of the background candidate, HBT_NONE if none */
    std::vector<char> from_pool;       /* 1: the subhalo of the pool (background) */
    std::vector<long> order;           /* list positions: subhalo by subhalo in rank order, most bound first; then the unbound members in list order */
    /* counts */
    long ncand = 0, ncand_short = 0, ncand_lost = 0; /* candidates (without background), dropped as too short, dissolved by the unbinding */
    long nfail = 0;                    /* failed unbinding calls or collective group preparation */
    long nsub() const {return (long)len.size();}
};

/* Subhaloes of the group whose members are the particles idx[0..n); prev_sub[i], prev_size[i]: previous subhalo number
   (HBT_NONE: none) and previous size of that subhalo for member i. q's arrays are indexed by particle. */
template <typename Kernel>
static inline void hbt_process_group(const hbt_group_params &gp, const hbt_unbind_params &up, const hbt_tree_params &tp, const hbt_particles &q, const long *idx, long n,
                                     const long long *prev_sub, const long long *prev_size, const Kernel &phi, long npart_arrays, hbt_group_result &res,
                                     const hbt_group_runner *runner = nullptr)
{
    res = hbt_group_result();
    enum { candidates_pending, pool_pending, in_collective, collectives_done } phase = candidates_pending;
    try {
        res.sub.assign(n, -1); res.pot.assign(n, 0.); res.energy.assign(n, 0.);
        if(n <= 0 && !runner) {return;}
        /* candidates: runs of equal previous number among the members sorted by it */
        std::vector<long> byprev(n);
        for(long i = 0; i < n; i++) {byprev[i] = i;}
        std::sort(byprev.begin(), byprev.end(), [prev_sub](long a, long b) {return (prev_sub[a] != prev_sub[b]) ? (prev_sub[a] < prev_sub[b]) : (a < b);});
        struct cand {long long prev, sumprev; long first, len;};
        std::vector<cand> cands;
        for(long i = 0; i < n;)
        {
            long e = i; long long sp = 0;
            while(e < n && prev_sub[byprev[e]] == prev_sub[byprev[i]]) {sp += prev_size[byprev[e]]; e++;}
            if(prev_sub[byprev[i]] != HBT_NONE)
            {
                if(e - i < gp.min_len) {res.ncand_short++;}
                else {cand c; c.prev = prev_sub[byprev[i]]; c.sumprev = sp; c.first = i; c.len = e - i; cands.push_back(c);}
            }
            i = e;
        }
        /* background: the largest candidate (cands are in increasing previous number, so the first maximum is the lowest number) */
        long bg = -1;
        for(size_t c = 0; c < cands.size(); c++)
        {
            if(bg < 0) {bg = (long)c; continue;}
            const long long x = gp.background_by_prevlen ? cands[c].sumprev : (long long)cands[c].len, y = gp.background_by_prevlen ? cands[bg].sumprev : (long long)cands[bg].len;
            if(x > y || (x == y && cands[c].len > cands[bg].len)) {bg = (long)c;}   /* equal sums: the one with more members here (GADGET-4 sorts by length first) */
        }
        const long long bg_prev = (bg >= 0) ? cands[bg].prev : HBT_NONE;
        res.ncand = (long)cands.size() - (bg >= 0 ? 1 : 0);
        /* work arrays indexed by particle, as hbt_unbind wants them */
        const long na = runner ? 0 : npart_arrays;   /* not needed when the sets are unbound elsewhere */
        std::vector<double> pot(na), energy(na), work(na);
        std::vector<long> d, removed(runner ? 0 : n);
        HBT_GROUP_POTENTIAL<Kernel> prov; prov.q = q; prov.box = up.box; prov.phi = phi; prov.par = tp;
        hbt_unbind_params par = up; par.min_len = gp.min_len;
        struct sub {long long prev; std::vector<long> mem; char pool;};
        std::vector<sub> subs;
        std::vector<char> assigned(n, 0);
        /* outcome of one set: st 0 too short or dissolved, 1 a subhalo, 2 failed unbinding; members (list positions) with potential and energy */
        typedef hbt_set_outcome outcome;
        auto run_set = [&](const std::vector<long> &set, const auto &pv) -> outcome
        {
            outcome o;
            if((long)set.size() < gp.min_len) {return o;}
            d.resize(set.size());
            std::vector<std::pair<long, long> > map(set.size());
            for(size_t k = 0; k < set.size(); k++) {d[k] = idx[set[k]]; map[k] = std::make_pair(idx[set[k]], set[k]);}
            std::sort(map.begin(), map.end());
            hbt_unbind_info info;
            long nb = hbt_unbind(par, q, pv, d.data(), (long)d.size(), pot.data(), energy.data(), removed.data(), work.data(), &info);
            if(info.status == hbt_unbind_retry_cpu)
            {
                for(size_t k = 0; k < map.size(); k++) {d[k] = map[k].first;}
                hbt_tree_potential<Kernel> cpu; cpu.q = q; cpu.box = par.box; cpu.phi = phi; cpu.par = tp;
                nb = hbt_unbind(par, q, cpu, d.data(), (long)d.size(), pot.data(), energy.data(), removed.data(), work.data(), &info);
            }
            if(info.status != 0) {o.st = 2; return o;}
            if(nb < gp.min_len) {return o;}
            o.st = 1;
            for(long k = 0; k < nb; k++)
            {
                o.mem.push_back(std::lower_bound(map.begin(), map.end(), std::make_pair(d[k], (long)-1))->second); o.pot.push_back(pot[d[k]]); o.en.push_back(energy[d[k]]);
            }
            return o;
        };
        auto apply = [&](const outcome &o, long long prevnr, char pool) -> int
        {
            if(o.st == 2) {res.nfail++;}
            if(o.st != 1) {return 0;}
            sub s; s.prev = prevnr; s.pool = pool;
            for(size_t k = 0; k < o.mem.size(); k++) {const long i = o.mem[k]; s.mem.push_back(i); assigned[i] = 1; res.pot[i] = o.pot[k]; res.energy[i] = o.en[k];}
            subs.push_back(s);
            return 1;
        };
        std::vector<outcome> oc(cands.size());
        if(runner)
        {
            std::vector<std::vector<long> > sets; std::vector<size_t> which; std::vector<outcome> out;
            for(size_t c = 0; c < cands.size(); c++)
            {
                if((long)c == bg) {continue;}
                sets.push_back(std::vector<long>(byprev.begin() + cands[c].first, byprev.begin() + cands[c].first + cands[c].len)); which.push_back(c);
            }
            out.resize(sets.size());
            phase = in_collective;
            runner->cands(sets, out);
            phase = pool_pending;
            for(size_t t = 0; t < which.size(); t++) {oc[which[t]] = std::move(out[t]);}
        }
        else
        {
            for(size_t c = 0; c < cands.size(); c++)
            {
                if((long)c == bg) {continue;}
                std::vector<long> set(byprev.begin() + cands[c].first, byprev.begin() + cands[c].first + cands[c].len);
                oc[c] = run_set(set, prov);
            }
        }
        for(size_t c = 0; c < cands.size(); c++)
        {
            if((long)c == bg) {continue;}
            if(!apply(oc[c], cands[c].prev, 0)) {res.ncand_lost++;}
        }
        std::vector<outcome>().swap(oc);
        std::vector<long> pool;
        for(long i = 0; i < n; i++) {if(!assigned[i]) {pool.push_back(i);}}
        if(runner)
        {
            outcome o;
            phase = in_collective;
            runner->pool(pool, o);
            phase = collectives_done;
            apply(o, bg_prev, 1);
        }
        else {apply(run_set(pool, prov), bg_prev, 1);}
        /* rank by length (stable: equal lengths keep candidate order), members by binding energy */
        std::vector<long> rank(subs.size());
        for(size_t s = 0; s < subs.size(); s++) {rank[s] = (long)s;}
        std::stable_sort(rank.begin(), rank.end(), [&subs](long a, long b) {return subs[a].mem.size() > subs[b].mem.size();});
        for(size_t r = 0; r < rank.size(); r++)
        {
            sub &s = subs[rank[r]];
            std::sort(s.mem.begin(), s.mem.end(), [&res](long a, long b) {return (res.energy[a] != res.energy[b]) ? (res.energy[a] < res.energy[b]) : (a < b);});
            res.first.push_back((long)res.order.size()); res.len.push_back((long)s.mem.size()); res.prev_nr.push_back(s.prev); res.from_pool.push_back(s.pool);
            for(long i : s.mem) {res.sub[i] = (long)r; res.order.push_back(i);}
        }
        for(long i = 0; i < n; i++) {if(res.sub[i] < 0) {res.order.push_back(i);}}
    } catch(const std::bad_alloc &) {
        if(phase == in_collective) {throw;}
        res = hbt_group_result();
        res.nfail = 1;
        if(!runner || phase == collectives_done) {return;}
        if(phase == candidates_pending)
        {
            std::vector<hbt_set_outcome> empty_out;
            runner->cands({}, empty_out);
        }
        hbt_set_outcome dummy;
        runner->pool({}, dummy);
    }
}

struct hbt_subhalo_props
{
    long len, lentype[HBT_NTYPES_GROUP], mostbound, posmember; /* mostbound, posmember: list positions of the most bound member and of the one at the potential minimum */
    double mass, masstype[HBT_NTYPES_GROUP], pos[3], cm[3], vel[3], veldisp, halfmassrad, halfmassradtype[HBT_NTYPES_GROUP];
};

/* Properties of the subhalo with members mem[0..len) (list positions into idx); type[i]: particle type of member i.
   pos, cm, halfmassrad: comoving (cm wrapped into the period); vel: physical peculiar, mass-weighted mean;
   veldisp: physical, 1D, with the Hubble term about cm (GADGET-4 subfind_properties.cc). */
static inline void hbt_subhalo_properties(const hbt_unbind_params &up, const hbt_particles &q, const long *idx, const int *type, const long *mem, long len,
                                          const double *pot, const double *energy, hbt_subhalo_props &p)
{
    p = hbt_subhalo_props(); p.len = len;
    if(len <= 0) {return;}
    long imin = mem[0], ebest = mem[0];
    for(long k = 0; k < len; k++) {const long i = mem[k]; if(pot[i] < pot[imin]) {imin = i;} if(energy[i] < energy[ebest]) {ebest = i;}}
    p.posmember = imin; p.mostbound = ebest;
    double s[3] = {0, 0, 0}, v[3] = {0, 0, 0};
    for(long k = 0; k < len; k++)
    {
        const long i = mem[k], pp = idx[i]; const double m = q.mass[pp]; const int t = type[i];
        p.mass += m; if(t >= 0 && t < HBT_NTYPES_GROUP) {p.masstype[t] += m; p.lentype[t]++;}
        for(int j = 0; j < 3; j++) {s[j] += m * hbt_nearest(q.pos[3 * pp + j] - q.pos[3 * idx[imin] + j], up.box); v[j] += m * q.vel[3 * pp + j];}
    }
    double cmrel[3];
    for(int j = 0; j < 3; j++)
    {
        cmrel[j] = s[j] / p.mass; v[j] /= p.mass; p.pos[j] = q.pos[3 * idx[imin] + j]; p.vel[j] = up.fac_vel_to_phys * v[j];
        double c = p.pos[j] + cmrel[j];
        if(up.box > 0) {if(c < 0) {c += up.box;} else if(c >= up.box) {c -= up.box;}}
        p.cm[j] = c;
    }
    double disp = 0; std::vector<std::pair<double, long> > rad(len);
    for(long k = 0; k < len; k++)
    {
        const long i = mem[k], pp = idx[i]; double r2 = 0;
        for(int j = 0; j < 3; j++)
        {
            const double dx = hbt_nearest(q.pos[3 * pp + j] - p.pos[j], up.box), dv = up.fac_vel_to_phys * (q.vel[3 * pp + j] - v[j]) + up.fac_hubbleflow * up.fac_comov_to_phys * (dx - cmrel[j]);
            r2 += dx * dx; disp += q.mass[pp] * dv * dv;
        }
        rad[k] = std::make_pair(sqrt(r2), i);
    }
    p.veldisp = sqrt(disp / (3. * p.mass));
    std::sort(rad.begin(), rad.end());
    /* half-mass radius as GADGET-4 (subfind_properties.cc:451-452, 482-484 for all members; 607-608, 617-620 per type): midpoint
       between the radius of the last member below half the mass and that of the member reaching it; the sentinel ends the list,
       so if the innermost member already holds half the mass no pair qualifies and the radius is 0 */
    double acc = 0, acct[HBT_NTYPES_GROUP] = {0, 0, 0, 0, 0, 0}, rprev = 0, rprevt[HBT_NTYPES_GROUP] = {0, 0, 0, 0, 0, 0};
    int done = 0, donet[HBT_NTYPES_GROUP] = {0, 0, 0, 0, 0, 0}; long cnt = 0, cntt[HBT_NTYPES_GROUP] = {0, 0, 0, 0, 0, 0};
    for(long k = 0; k < len; k++)
    {
        const long i = rad[k].second; const double m = q.mass[idx[i]], r = rad[k].first; const int t = type[i];
        acc += m; if(!done && acc >= 0.5 * p.mass) {p.halfmassrad = (cnt > 0) ? 0.5 * (rprev + r) : 0.; done = 1;}
        rprev = r; cnt++;
        if(t >= 0 && t < HBT_NTYPES_GROUP)
        {
            acct[t] += m; if(!donet[t] && acct[t] >= 0.5 * p.masstype[t]) {p.halfmassradtype[t] = (cntt[t] > 0) ? 0.5 * (rprevt[t] + r) : 0.; donet[t] = 1;}
            rprevt[t] = r; cntt[t]++;
        }
    }
}

#endif
