/* SGChem chemistry: the spline through which the cooling tables are interpolated. Host code. Origin and terms: NOTICE in this directory. */
#ifndef CHEM_SPLINE_H
#define CHEM_SPLINE_H

#include <vector>

/* Cubic spline through v[n] at the ascending points x[n], evaluated at m points; 0 outside x[0]..x[n-1].
   As in the SGChem Fortran the slopes are those of a natural spline through EQUALLY spaced points, whatever the spacing of x:
   the result passes through every point, but its slope jumps there where the spacing changes. */
static inline void chem_spline(int n, const double *x, const double *v, int m, const double *at, double *out)
{
    std::vector<double> diagonal(n), rhs(n), slope(n);
    diagonal[0] = 2; rhs[0] = 3 * (v[1] - v[0]);
    for(int i = 1; i < n; i++)
    {
        const bool last = (i == n - 1);
        const double f = 1 / diagonal[i-1];
        diagonal[i] = (last ? 2 : 4) - f;
        rhs[i] = 3 * (v[last ? i : i+1] - v[i-1]) - f * rhs[i-1];
    }
    slope[n-1] = rhs[n-1] / diagonal[n-1];
    for(int i = n - 2; i >= 0; i--) {slope[i] = (rhs[i] - slope[i+1]) / diagonal[i];}
    for(int k = 0; k < m; k++)
    {
        const double p = at[k];
        if(!(p >= x[0] && p <= x[n-1])) {out[k] = 0; continue;}
        if(p == x[n-1]) {out[k] = v[n-1]; continue;}
        int i = 0;
        while(p >= x[i+1]) {i++;}
        const double t = (p - x[i]) / (x[i+1] - x[i]);
        const double c = 3 * (v[i+1] - v[i]) - 2 * slope[i] - slope[i+1];
        const double d = 2 * (v[i] - v[i+1]) + slope[i] + slope[i+1];
        out[k] = v[i] + slope[i] * t + c * (t * t) + d * (t * t * t);
    }
}

#endif
