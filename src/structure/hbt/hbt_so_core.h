#ifndef HBT_SO_CORE_H
#define HBT_SO_CORE_H
/* Spherical-overdensity masses (GADGET-4's Group_M_Crit200 and relatives): mass of ALL particles inside a sphere about
   the group position, and the radius at which the mean enclosed density equals a threshold.
   hbt_so_mass_within: mass inside a sphere from the flat tree of hbt_tree_potential.h built with box = 0 (coordinates as
   they are, inside [0, box)); nodes wholly inside add their mass, nodes wholly outside are skipped, leaves that are cut
   are summed particle by particle, so the result is the exact sum (up to the summation order). Periodic boxes: the
   images of the sphere that reach into the box are added (radius below half the box).
   hbt_so_bisect_step: one step of GADGET-4's bisection of the radius, the same on every task once the masses of all
   tasks are added, so a distributed caller iterates: masses (all tasks) -> sum -> step.
   Device-callable (no recursion, flat arrays). No MPI, no GIZMO globals. */
#include <math.h>
#include "hbt_tree_potential.h"

/* mass of the tree's sources within distance R of c (one image) */
template <bool CheckBoundary = false>
KOKKOS_INLINE_FUNCTION double hbt_so_mass_within_image(const hbt_tree_view &t, const double *c, double R)
{
    double sum = 0; long i = 0;
    while(i < t.nnodes)
    {
        const double dx = c[0] - t.com[3 * i], dy = c[1] - t.com[3 * i + 1], dz = c[2] - t.com[3 * i + 2];
        const double d2 = dx * dx + dy * dy + dz * dz, d = sqrt(d2), r = t.rmax[i];
        if constexpr (CheckBoundary)
        {
            if(d2 < DBL_MIN && (dx != 0 || dy != 0 || dz != 0)) {return NAN;}
            const double scale = d + r + R;
            if(hbt_near_walk_boundary((d - r) - R, scale) || hbt_near_walk_boundary((d + r) - R, scale)) {return NAN;}
        }
        if(d - r > R) {i = t.skip[i];}                       /* wholly outside */
        else if(d + r <= R) {sum += t.mass[i]; i = t.skip[i];} /* wholly inside */
        else if(t.count[i] >= 0)
        {
            for(long j = t.first[i]; j < t.first[i] + t.count[i]; j++)
            {
                const double ex = c[0] - t.x[3 * j], ey = c[1] - t.x[3 * j + 1], ez = c[2] - t.x[3 * j + 2];
                const double r2 = ex * ex + ey * ey + ez * ez, R2 = R * R;
                if constexpr (CheckBoundary)
                {
                    if(hbt_near_walk_boundary(r2 - R2, r2 + R2)) {return NAN;}
                }
                if(r2 <= R2) {sum += t.m[j];}
            }
            i = t.skip[i];
        }
        else {i++;}
    }
    return sum;
}

/* the same with the periodic images of the sphere (box = 0: none); R must be below half the box */
template <bool CheckBoundary = false>
KOKKOS_INLINE_FUNCTION double hbt_so_mass_within(const hbt_tree_view &t, const double *c_abs, double R, double box)
{
    const double c[3] = {c_abs[0], c_abs[1], c_abs[2]};
    if(!(box > 0)) {const double s[3] = {c[0] - t.ref[0], c[1] - t.ref[1], c[2] - t.ref[2]}; return hbt_so_mass_within_image<CheckBoundary>(t, s, R);}
    int lo[3], hi[3];
    for(int k = 0; k < 3; k++) {lo[k] = (c[k] + R >= box) ? -1 : 0; hi[k] = (c[k] - R < 0) ? 1 : 0;}
    double sum = 0;
    for(int a = lo[0]; a <= hi[0]; a++) {for(int b = lo[1]; b <= hi[1]; b++) {for(int d = lo[2]; d <= hi[2]; d++)
    {
        const double s[3] = {c[0] + a * box - t.ref[0], c[1] + b * box - t.ref[1], c[2] + d * box - t.ref[2]};   /* the tree's frame (built with box 0: x - ref) */
        const double mass = hbt_so_mass_within_image<CheckBoundary>(t, s, R);
        if constexpr (CheckBoundary) {if(isnan(mass)) {return mass;}}
        sum += mass;
    }}}
    return sum;
}

/* Radius search for one sphere, GADGET-4's rule (src/subfind/subfind_so.cc): bisection of [0, 3 r_guess] with
   r_guess = (G M_group / (100 H0^2))^(1/3) (right end capped at rmax), first radius the midpoint; after each evaluation
   the bracket is updated (mean density > rho: left = r, else right = r) while right - left > 1e-4 left, else the search
   stops with radius s.r and the mass inside it s.m (the last evaluation). More than 10000 evaluations: failed (phase 3).
   hbt_so_start(rguess, rmax); hbt_so_bisect_step(state, m, rho): m = mass inside state.r; returns 1 while more
   evaluations are needed. hbt_so_result: GADGET-4's final rules: 0 for a group without subhalo, a search that did not
   converge, a mean density above 1.1 rho at the end (no crossing inside the bracket) or a mass below 5 mean particle
   masses of the group (mfloor). */
struct hbt_so_state {double left, right, r, m; int phase, iter;};

template <bool CheckBoundary = false>
KOKKOS_INLINE_FUNCTION double hbt_so_query(const hbt_tree_view &t, const double *c, const hbt_so_state &s, double box)
{
    return (s.phase == 0) ? hbt_so_mass_within<CheckBoundary>(t, c, s.r, box) : 0.;
}

KOKKOS_INLINE_FUNCTION hbt_so_state hbt_so_start(double rguess, double rmax)
{
    hbt_so_state s; s.left = 0; s.right = 3. * rguess; if(s.right > rmax) {s.right = rmax;}
    s.r = 0.5 * (s.left + s.right); s.m = 0; s.iter = 0; s.phase = (rguess > 0 && s.right > 0) ? 0 : 3; return s;
}

KOKKOS_INLINE_FUNCTION int hbt_so_bisect_step(hbt_so_state *s, double m, double rho)
{
    if(s->phase != 0) {return 0;}
    const double pi = 3.14159265358979323846;
    s->m = m; s->iter++;
    if(!(s->right - s->left > 1e-4 * s->left)) {s->phase = 2; return 0;}
    if(m / (4. * pi / 3. * s->r * s->r * s->r) > rho) {s->left = s->r;} else {s->right = s->r;}
    s->r = 0.5 * (s->left + s->right);
    if(s->iter > 10000) {s->phase = 3; return 0;}
    return 1;
}

KOKKOS_INLINE_FUNCTION void hbt_so_result(const hbt_so_state *s, double rho, double mfloor, double *mass, double *radius)
{
    const double pi = 3.14159265358979323846;
    *mass = 0; *radius = 0;
    if(s->phase != 2 || !(s->r > 0)) {return;}
    const double dens = s->m / (4. * pi / 3. * s->r * s->r * s->r);
    if(dens - rho > 0.1 * rho || s->m < mfloor) {return;}
    *mass = s->m; *radius = s->r;
}

#endif
