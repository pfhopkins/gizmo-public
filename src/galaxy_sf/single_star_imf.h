/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* IMF draws for single stars: one initial mass from the mass-weighted Kroupa IMF (M dN/dM, slopes -0.3 below 0.5 Msun and
   -1.3 above, on [IMFSampleMinMass, IMFSampleMaxMass], checked at start-up in begrun.cc), by the exact inverse of its
   cumulative distribution (one uniform), on the keyed counter-based generator of gpu_rng.h. With the star-formation acceptance probability M_cell/M_star the formed
   stars follow the number-weighted Kroupa IMF. Host and device. */
#ifndef GALSF_RESOLVEDISM_IMF_H
#define GALSF_RESOLVEDISM_IMF_H
#include <math.h>
#include <stdint.h>
#include "../declarations/gpu_rng.h"

static constexpr double SINGLE_STAR_IMF_MASS_MIN = 0.08;  /* smallest lower end of the sampled IMF, the hydrogen-burning limit [Msun] */
static constexpr double SINGLE_STAR_IMF_MASS_MAX_DEFAULT = 350.; /* default upper end of the sampled IMF [Msun] */
static constexpr double SINGLE_STAR_IMF_MASS_BREAK = 0.5; /* Kroupa break [Msun] */
static constexpr uint64_t SINGLE_STAR_IMF_RNG_SALT = gizmo_loop_rng_salt("single_star_imf_mass");

/* cumulative mass-weighted IMF from 0, unnormalised (continuous at the break: 2 m^-0.3 below, m^-1.3 above) */
GIZMO_RNG_INLINE double single_star_imf_cumulative(double m)
{
    const double b = SINGLE_STAR_IMF_MASS_BREAK, G_b = 2.0 * pow(b, 0.7) / 0.7;
    return (m <= b) ? 2.0 * pow(m, 0.7) / 0.7 : G_b + (pow(b, -0.3) - pow(m, -0.3)) / 0.3;
}

/* its inverse */
GIZMO_RNG_INLINE double single_star_imf_inverse_cumulative(double G)
{
    const double b = SINGLE_STAR_IMF_MASS_BREAK, G_b = 2.0 * pow(b, 0.7) / 0.7;
    return (G <= G_b) ? pow(0.35 * G, 1.0 / 0.7) : pow(pow(b, -0.3) - 0.3 * (G - G_b), -1.0 / 0.3);
}

/* one mass [Msun] in [m_min, m_max] (the validated IMFSampleMinMass, IMFSampleMaxMass); key = the particle's event key, event = the integer time of the draw */
GIZMO_RNG_INLINE double single_star_imf_draw_massweighted(double m_min, double m_max, uint64_t key, uint64_t event)
{
    double M_max = m_max, M_min = m_min;
    double G0 = single_star_imf_cumulative(M_min), G1 = single_star_imf_cumulative(M_max);
    double u = gizmo_gpu_rand_double(key, gizmo_rng_event_counter(SINGLE_STAR_IMF_RNG_SALT, event, 0));
    double M = single_star_imf_inverse_cumulative(G0 + u * (G1 - G0));
    return (M < M_min) ? M_min : ((M > M_max) ? M_max : M);
}
#endif
