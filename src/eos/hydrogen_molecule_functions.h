/* hydrogen_molecule_functions.h — Canonical KOKKOS_INLINE_FUNCTION implementations
 * of H2 partition function routines.  Single source of truth for both CPU and GPU.
 *
 * Include order: after allvars.h (for BOLTZMANN_CGS). */
#pragma once

#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif

#ifdef EOS_SUBSTELLAR_ISM

template <bool NeedZ0>
KOKKOS_INLINE_FUNCTION
void hydrogen_molecule_zrot_mixture_impl(double temp, double result[3]) {
    if (!(temp > 0.0) || !isfinite(temp)) {
        result[0] = NeedZ0 ? 1.0 : 0.0;
        result[1] = 0.0;
        result[2] = 0.0;
        return;
    }
    const double THETA_ROT = 85.4;  // in K
    const double ortho_frac = 0.75; // 3:1 mixture
    const double para_frac = 1.0 - ortho_frac;
    if (temp < 12.5) {
        /* Below 12.5 K, excited rotational states contribute < DBL_EPSILON;
           ground-state 3:1 mixture has Z_rot = 1^0.25 * 9^0.75 = 3*sqrt(3). */
        result[0] = NeedZ0 ? 5.196152422706632 : 0.0;
        result[1] = 0.0;
        result[2] = 0.0;
        return;
    }
    const double x = THETA_ROT / temp;
    if (temp >= 5000.0) {
        /* Five-term Euler-Maclaurin asymptotic expansion in x = THETA_ROT / T
           (rel. error <= 3.8e-12 for E_rot, <= 1.5e-11 for cv_rot, <= 7.3e-13 for Z_rot at 5000 K;
            avoids 47-200 loop iterations and the 200-term truncation error at high T). */
        const double x2 = x * x;
        const double x3 = x2 * x;
        const double x4 = x2 * x2;
        if constexpr (NeedZ0) {
            const double ln_zp = -log(2.0 * x) + x / 3.0 + x2 / 90.0 + (8.0 / 2835.0) * x3 + (59.0 / 56700.0) * x4;
            const double ln_zo = log(3.0) + 2.0 * x + ln_zp;
            result[0] = exp(para_frac * ln_zp + ortho_frac * ln_zo);
        } else {
            result[0] = 0.0;
        }
        result[1] = BOLTZMANN_CGS * temp * (1.0 - (11.0 / 6.0) * x - x2 / 45.0 - (8.0 / 945.0) * x3 - (59.0 / 14175.0) * x4);
        result[2] = BOLTZMANN_CGS * (1.0 + x2 / 45.0 + (16.0 / 945.0) * x3 + (59.0 / 4725.0) * x4);
        return;
    }

    if constexpr (!NeedZ0) {
        if (temp >= 80.0) {
            /* Five-panel degree-14 Chebyshev polynomial in x = THETA_ROT / T on [80 K, 5000 K]
               for dimensionless E_rot/(k_B T) and cv_rot/k_B (verified max rel. error <= 7.4e-12
               for cv_rot and <= 5.8e-13 for E_rot across 50,000 points and all seams; eliminates
               the 6-47 iteration divergent loop on GPU and CPU identically). */
            static constexpr double panel_a[5] = {
                85.4 / 120.0, 85.4 / 200.0, 85.4 / 380.0, 85.4 / 900.0, 85.4 / 5000.0
            };
            static constexpr double panel_b[5] = {
                85.4 / 80.0,  85.4 / 120.0, 85.4 / 200.0, 85.4 / 380.0, 85.4 / 900.0
            };
            static constexpr double cheb_e[5][15] = {
                {0.040013756345859124, -0.032296119160283708, 0.0066263461166464616, -0.00085067239890315575, 6.9047835882542671e-05, -2.3519901919817131e-06, -2.418843957417242e-07, 4.3186620117710878e-08, -1.8412060522633259e-09, -3.7661538001518262e-10, 8.6356429646050612e-11, -8.0152322279715802e-12, -8.6757106128783807e-14, 1.6251377391210418e-13, -3.1197093519619304e-14},
                {0.16749474709762738, -0.10025584608374624, 0.013503135579458999, -0.00089716438907175007, 1.0646539831376164e-05, 2.8857110267635381e-06, -5.4399815712693105e-07, 1.8564072404209745e-07, -4.3889824120439219e-08, 5.293750048065351e-09, 1.3867042699307792e-11, -1.3422550281776977e-10, 2.784917990661384e-11, -2.966928330535468e-12, 8.2142163441526836e-14},
                {0.4262292530761867, -0.15330516527405075, 0.0088736234183621823, 0.00049026485218722218, -0.00013719838515240945, 4.616213160076096e-06, 3.0809305710569982e-06, -6.2310072961107404e-07, 1.0457593867715016e-08, 1.6063092606416241e-08, -3.0994347384923533e-09, 1.455426304419132e-10, 4.943266536846143e-11, -1.29906409192315e-11, 1.4717842685326351e-12},
                {0.70658811972069335, -0.11912963131036471, 0.00019033042519574493, 0.00010217521671289797, 2.6541578536955676e-05, 2.7349765363779441e-06, -4.9673250507309419e-07, -1.3538978643353088e-07, 1.5014917496373552e-08, 4.9826805770365081e-09, -8.3638667103258517e-10, -1.2820509229899919e-10, 4.723161491545132e-11, -1.0711670482721058e-12, -1.7697204812705536e-12},
                {0.89727271377204332, -0.071425250841644847, -1.7961459073860079e-05, -1.3948372697907508e-07, -1.2827957955134177e-09, 6.9837577795915323e-11, 5.0436255172314762e-11, 2.6066009140887761e-11, 1.1722280553646177e-11, 4.4970366838284858e-12, 1.409613166932407e-12, 3.2655285321170194e-13, 3.7503333771837789e-14, -8.2293157968501748e-15, -7.0092080288001549e-15}
            };
            static constexpr double cheb_cv[5][15] = {
                {0.20078432532872989, -0.13014722739507759, 0.018458984712843844, -0.0010229946577610565, -8.9601958191629772e-05, 2.3462038582023606e-05, -1.7511509150219818e-06, -1.134929681667221e-07, 4.5919661112447943e-08, -5.4358853728147767e-09, 8.5755960665956368e-11, 9.0653879918970818e-11, -1.984277418302464e-11, 2.3679435756945407e-12, -1.3953722436769549e-13},
                {0.55217576473906982, -0.21101050348031677, 0.0078246733512917898, 0.0014510082347401342, -0.00015090370781539465, 1.4682997359928956e-05, -7.3436343532925125e-06, 1.5990557192909237e-06, -6.2753006802955075e-08, -4.3111180082895322e-08, 1.1320768182147371e-08, -1.2625212913481804e-09, -4.2445195506483435e-12, 2.7219925492877529e-11, -5.2059440092122598e-12},
                {0.89819555595584777, -0.11393326930268778, -0.017413144640585559, 0.0023989363871749765, 0.00025294066096578173, -0.00012950611341951165, 1.1656665770398699e-05, 3.1032487996254122e-06, -9.5332926812371119e-07, 6.4422408219253437e-08, 1.743947883880992e-08, -5.0676851413008641e-09, 5.0451811247261469e-10, 2.8707024357272527e-11, -1.7600752337069518e-11},
                {0.99856037008446763, -0.0030211601741198368, -0.0019688467555821487, -0.00073843665918674911, -0.00013675908317370238, 4.9885646457358662e-06, 6.7110242514193768e-06, 1.7263851099625232e-07, -3.0324434692012109e-07, 1.4833412726284744e-09, 1.3430899044782525e-08, -1.3696668292185518e-09, -4.2529250491677811e-10, 1.2356408735479056e-10, -2.8437419086202455e-12},
                {1.0000919207840615, 0.00010423724720540468, 1.917356598398201e-05, 2.9140153291333045e-07, 1.370020663582494e-09, -1.9146898620949291e-09, -1.1203288815172149e-09, -5.558624873133422e-10, -2.3750939178353764e-10, -8.4600030151921118e-11, -2.3454009105231912e-11, -4.1420765847767196e-12, 4.8568556583935179e-14, 3.1252288567624796e-13, 9.6152715419369397e-14}
            };
            const int p = (temp < 120.0) ? 0 : (temp < 200.0) ? 1 : (temp < 380.0) ? 2 : (temp < 900.0) ? 3 : 4;
            const double t = (2.0 * x - (panel_a[p] + panel_b[p])) / (panel_b[p] - panel_a[p]);
            const double t2 = 2.0 * t;
            double eb0 = 0.0, eb1 = 0.0, cb0 = 0.0, cb1 = 0.0;
            for (int k = 14; k >= 1; --k) {
                const double eb2 = eb1; eb1 = eb0; eb0 = t2 * eb1 - eb2 + cheb_e[p][k];
                const double cb2 = cb1; cb1 = cb0; cb0 = t2 * cb1 - cb2 + cheb_cv[p][k];
            }
            const double e_dim  = t * eb0 - eb1 + cheb_e[p][0];
            const double cv_dim = t * cb0 - cb1 + cheb_cv[p][0];
            result[0] = 0.0;
            result[1] = BOLTZMANN_CGS * temp * e_dim;
            result[2] = BOLTZMANN_CGS * cv_dim;
            return;
        }
    }

    const double EPSILON = 2.220446049250313e-16;
    const double expmx = exp(-x);
    const double expmx2 = expmx * expmx;
    const double expmx4 = expmx2 * expmx2;

    /* Para (even j) and ortho (odd j) are kept in separate named scalars rather than z[s]/zterm[s]
       indexed by the loop-variant s = j % 2. Intel icpx at -O2 and above miscompiles the indexed form
       (the ortho update is dropped, its error term stays pinned at 1 and the loop never exits). */
    double error = 1e100;
    double z_para = 1.0, z_ortho = 9.0;          // partition function sums
    double zterm_para = 1.0, zterm_ortho = 9.0;  // current term
    double dz_para = 0, dz_ortho = 0, d2z_para = 0, d2z_ortho = 0;
    double expterm = expmx4 * expmx2;

    int j = 2;
    /* Bounded. EPSILON is DBL_EPSILON, so the exit test asks the series to converge to machine
       precision; if the terms stagnate at FP granularity the loop never terminates. This body is
       device-callable and reached from the offloaded cooling chain, where that hangs the kernel
       rather than one rank. Below 5000 K the series converges in <= 47 terms. */
    const int max_partition_terms = 200;
    for (int iter = 0; error > EPSILON && iter < max_partition_terms; ++iter) {
        int jjplusone = j * (j + 1);
        if (j & 1) { // ortho (odd j)
            zterm_ortho *= (2 * j + 1) * expterm / (2 * j - 3);
            double dzterm = (jjplusone - 2) * x * zterm_ortho;
            const double d2zterm = ((jjplusone - 2) * x - 2) * dzterm; /* its own statement, as before: a compiler that contracts only within a statement then keeps the old rounding */
            z_ortho += zterm_ortho; dz_ortho += dzterm; d2z_ortho += d2zterm;
        } else { // para (even j)
            zterm_para *= (2 * j + 1) * expterm / (2 * j - 3);
            double dzterm = jjplusone * x * zterm_para;
            const double d2zterm = (jjplusone * x - 2) * dzterm;
            z_para += zterm_para; dz_para += dzterm; d2z_para += d2zterm;
        }
        double err_para = zterm_para / z_para;
        double err_ortho = zterm_ortho / z_ortho;
        error = (err_ortho > err_para) ? err_ortho : err_para;
        expterm *= expmx4;
        j++;
    }

    if constexpr (NeedZ0) {
        result[0] = exp(para_frac * log(z_para) + ortho_frac * log(z_ortho));
    } else {
        result[0] = 0.0;
    }
    result[1] = BOLTZMANN_CGS * temp * (para_frac * dz_para / z_para + ortho_frac * dz_ortho / z_ortho);
    result[2] = BOLTZMANN_CGS * (ortho_frac * (2 * dz_ortho + d2z_ortho - dz_ortho * dz_ortho / z_ortho) / z_ortho +
                                 para_frac * (2 * dz_para + d2z_para - dz_para * dz_para / z_para) / z_para);
}

KOKKOS_INLINE_FUNCTION
void hydrogen_molecule_zrot_mixture(double temp, double result[3]) {
    hydrogen_molecule_zrot_mixture_impl<true>(temp, result);
}

KOKKOS_INLINE_FUNCTION
void hydrogen_molecule_zvib(double temp, double result[3]) {
    if (!(temp > 0.0) || !isfinite(temp)) {
        result[0] = 1.0;
        result[1] = 0.0;
        result[2] = 0.0;
        return;
    }
    const double THETA_VIB = 6140;
    const double x = THETA_VIB / temp;
    result[0] = -1.0 / expm1(-x);
    result[1] = BOLTZMANN_CGS * THETA_VIB / expm1(x);
    result[2] = THETA_VIB * result[0] * result[1] / (temp * temp);
}

KOKKOS_INLINE_FUNCTION
void hydrogen_molecule_partitionfunc(double temp, double result[3]) {
    double zrot[3], zvib[3];
    hydrogen_molecule_zrot_mixture_impl<false>(temp, zrot);
    hydrogen_molecule_zvib(temp, zvib);
    double etot = 1.5 * BOLTZMANN_CGS * temp;
    double cv = 1.5 * BOLTZMANN_CGS;
    etot += zrot[1];
    cv += zrot[2];
    etot += zvib[1];
    cv += zvib[2];
    double gamma = (cv / BOLTZMANN_CGS + 1) / (cv / BOLTZMANN_CGS);
    result[0] = etot;
    result[1] = cv;
    result[2] = gamma;
}

KOKKOS_INLINE_FUNCTION
double hydrogen_molecule_energy(double temp) {
    if (temp < 12.5) {
        return 1.5 * BOLTZMANN_CGS * temp; // only translation
    } else if (temp > 1e5) {
        return 3.5 * BOLTZMANN_CGS * temp; // all DOF excited
    }
    double zrot[3], zvib[3];
    hydrogen_molecule_zrot_mixture_impl<false>(temp, zrot);
    hydrogen_molecule_zvib(temp, zvib);
    double etot = 1.5 * BOLTZMANN_CGS * temp; // translation
    etot += zrot[1];                          // rotation
    etot += zvib[1];                          // vibration
    return etot;
}

KOKKOS_INLINE_FUNCTION
double hydrogen_molecule_gamma(double temp) {
    if (temp < 12.5) { return 5. / 3; }
    else if (temp > 1e5) { return 9. / 7; }
    double zrot[3], zvib[3];
    hydrogen_molecule_zrot_mixture_impl<false>(temp, zrot);
    hydrogen_molecule_zvib(temp, zvib);
    double cv = 1.5 + zrot[2] / BOLTZMANN_CGS + zvib[2] / BOLTZMANN_CGS;
    return (cv + 1) / cv;
}

#endif /* EOS_SUBSTELLAR_ISM */
