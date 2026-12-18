/* cosmic_ray_diffusion_functions.h -- per-pair cosmic-ray fluid
 * diffusion / streaming / Alfven / shock-injection fluxes.
 *
 * Replaces the fragment eos/cosmic_ray_fluid/cosmic_ray_diffusion.h. Body
 * guarded by COSMIC_RAY_FLUID so callers invoke unconditionally.
 *
 * Pure i-accumulation into:
 *   - Fluxes.CosmicRayPressure / CosmicRayAlfvenEnergy (Riemann workspace)
 *   - out.DtCosmicRayEnergy / DtCosmicRayAlfvenEnergy /
 *     DtCosmicRay_Number_in_Bin / Face_DivVel_ForAdOps /
 *     DtCREgyNewInjectionFromShocks
 *
 * j-side writes removed with the j_is_active_for_fluxes sweep.
 *
 * Called from the hydro pair kernel, on the hydro pass and on each transport
 * sub-step (both through hydro_data_in), so the local struct is fixed as
 * hydro_data_in.
 *
 * Requires allvars.h, kernel.h, hydro_structs.h, hydro_pair_types.h.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#ifndef COSMIC_RAY_DIFFUSION_FUNCTIONS_H
#define COSMIC_RAY_DIFFUSION_FUNCTIONS_H

#include "../../hydro/hydro_pair_types.h"

/* Core per-pair CR diffusion/streaming flux loop, templated on LocalT/OutT so
 * both hydro_data_in/out (CachedMode=false) and the narrow cached transport
 * sub-step structs (CachedMode=true) share one implementation with compile-time
 * field checking. */
template <bool CachedMode, typename LocalT, typename OutT>
KOKKOS_INLINE_FUNCTION
void cosmic_ray_diffusion_compute_pair_impl(
    const LocalT &local,
    int j,
    struct particle_data *P,
    struct gas_cell_data *CellP,
    const Vec3<MyDouble> &VelPred_j,
    double kernel_r,
    double kernel_vsig,
    double kernel_vdotr2,
    double kernel_alfven2_i,
    double kernel_alfven2_j,
    const Vec3<double> &Face_Area_Vec,
    double Face_Area_Norm,
    double V_i, double V_j,
    double Particle_Size_i, double Particle_Size_j,
    double half_dfvel,
    double face_vel_diff,
    double face_area_dot_vel,
    double Riemann_S_M,
    const double *CosmicRayPressure_j,
    const Vec3<double> &bhat,
    double dt_hydrostep,
    struct Conserved_var_Riemann *Fluxes_ptr,
    OutT &out,
    const double *cr_inv_gamma_m1 = nullptr,
    const struct transport_pair_reciprocals *pre = nullptr)
{
#ifdef COSMIC_RAY_FLUID
    (void)VelPred_j; (void)kernel_vdotr2; (void)kernel_alfven2_i; (void)kernel_alfven2_j;
    (void)face_vel_diff; (void)face_area_dot_vel; (void)Riemann_S_M; (void)bhat;
    const double sqrtthreeinv = 1. / sqrt(3.0);
    const double cosmo_unit = All.cf_a3inv;
    const bool pair_valid = (local.Mass > 0) && (P[j].Mass > 0)
                         && (dt_hydrostep > MIN_REAL_NUMBER) && (Face_Area_Norm > MIN_REAL_NUMBER);
    double V_i_phys, V_j_phys, inv_V_i_phys, inv_V_j_phys, inv_dt, L_min, inv_L_min;
    if(pre != nullptr) {
        V_i_phys = pre->V_i_phys;
        V_j_phys = pre->V_j_phys;
        inv_V_i_phys = pre->inv_V_i_phys;
        inv_V_j_phys = pre->inv_V_j_phys;
        inv_dt = (dt_hydrostep > MIN_REAL_NUMBER) ? pre->inv_dt : 0.0;
        L_min = pre->L_min;
        inv_L_min = pre->inv_L_min;
    } else {
        const double inv_cosmo_unit = 1.0 / cosmo_unit;
        V_i_phys = V_i * inv_cosmo_unit;
        V_j_phys = V_j * inv_cosmo_unit;
        inv_V_i_phys = (V_i_phys > 0) ? (1.0 / V_i_phys) : 0.0;
        inv_V_j_phys = (V_j_phys > 0) ? (1.0 / V_j_phys) : 0.0;
        inv_dt = (dt_hydrostep > MIN_REAL_NUMBER) ? (1.0 / dt_hydrostep) : 0.0;
        L_min = DMIN(Particle_Size_i, Particle_Size_j);
        inv_L_min = (L_min > 0) ? (1.0 / L_min) : 0.0;
    }
    const double Face_Area_Norm_sq = Face_Area_Norm * Face_Area_Norm;
    const double two_vsig = 2. * kernel_vsig;
    const double r_phys = kernel_r * All.cf_atime;
    const double f_direct_max_prefac = 0.25 * DMIN(V_i_phys, V_j_phys) * inv_dt;
#if !defined(CRFLUID_EVOLVE_SCATTERINGWAVES) && defined(CRFLUID_ALT_RSOL_FORM)
    const double inv_c_light = 1.0 / C_LIGHT_CODE;
#endif
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
    double A_dot_bhat_mag = 0;
    int k_j_to_i = 0, k_i_to_j = 1;
    double wave_flux_j_to_i = 0, wave_flux_i_to_j = 0;
    if(pair_valid) {
        double A_dot_bhat, sqrt_alfven_i, sqrt_alfven_j;
        if constexpr (CachedMode) {
            A_dot_bhat = pre->A_dot_bhat;
            sqrt_alfven_i = pre->alfven_i;
            sqrt_alfven_j = pre->alfven_j;
        } else {
            A_dot_bhat = Face_Area_Vec[0] * bhat[0] + Face_Area_Vec[1] * bhat[1] + Face_Area_Vec[2] * bhat[2];
            sqrt_alfven_i = sqrt(kernel_alfven2_i);
            sqrt_alfven_j = sqrt(kernel_alfven2_j);
        }
        if(A_dot_bhat < 0) { k_j_to_i = 1; k_i_to_j = 0; }
        A_dot_bhat_mag = fabs(A_dot_bhat);
        wave_flux_j_to_i = +A_dot_bhat_mag * sqrt_alfven_j * inv_V_j_phys;
        wave_flux_i_to_j = -A_dot_bhat_mag * sqrt_alfven_i * inv_V_i_phys;
        if(wave_flux_j_to_i * dt_hydrostep > +0.5) { wave_flux_j_to_i = +0.5 * inv_dt; }
        if(wave_flux_i_to_j * dt_hydrostep < -0.5) { wave_flux_i_to_j = -0.5 * inv_dt; }
    }
#endif

    for(int k_CRegy=0; k_CRegy<N_CR_PARTICLE_BINS; k_CRegy++)
    {
        double cr_flux_k = 0.0;
        if constexpr (!CachedMode) {
            cr_flux_k = Fluxes_ptr->CosmicRayPressure[k_CRegy];
        }
        if(pair_valid)
        {
            double kappa_i = fabs(local.CosmicRayDiffusionCoeff[k_CRegy]);
            double kappa_j = fabs(CellP[j].CosmicRayDiffusionCoeff[k_CRegy]);
            if((kappa_i > MIN_REAL_NUMBER) || (kappa_j > MIN_REAL_NUMBER))
            {
                double scalar_i;
                if constexpr (CachedMode) {
                    scalar_i = local.CosmicRayScalar[k_CRegy];
                } else {
                    scalar_i = local.CosmicRayPressure[k_CRegy] * cosmo_unit;
                }
                double scalar_j;
                if constexpr (CachedMode) {
                    const double ecr_j = CellP[j].CosmicRayEnergyPred[k_CRegy];
                    if(pre != nullptr) {
                        scalar_j = (ecr_j > 0) ? ((GAMMA_COSMICRAY(k_CRegy) - 1.) * ecr_j * pre->cr_inv_vol_j_phys) : 0.0;
                    } else if(CosmicRayPressure_j != nullptr) {
                        scalar_j = CosmicRayPressure_j[k_CRegy] * cosmo_unit;
                    } else {
                        scalar_j = 0.0;
                    }
                } else {
                    scalar_j = CosmicRayPressure_j[k_CRegy] * cosmo_unit;
                }
                double d_scalar = scalar_i - scalar_j;
                double inv_gamma_cr_m1 = (cr_inv_gamma_m1 != nullptr)
                                         ? cr_inv_gamma_m1[k_CRegy]
                                         : (1.0 / (GAMMA_COSMICRAY(k_CRegy) - 1.));

                double cmag = 0., flux_norm_sq = 0.;
                for(int k=0; k<3; k++) {
                    double flux_i_k;
                    if constexpr (CachedMode) {
                        flux_i_k = local.CosmicRayFluxPhys[k_CRegy][k];
                    } else {
                        flux_i_k = local.CosmicRayFlux[k_CRegy][k] * inv_V_i_phys;
                    }
                    double flux_ij = 0.5 * (flux_i_k
                                          + CellP[j].CosmicRayFluxPred[k_CRegy][k] * inv_V_j_phys); /* predicted, like local.CosmicRayFlux: both sides of the face must see the same pair */
                    flux_norm_sq += flux_ij * flux_ij;
                    cmag += Face_Area_Vec[k] * flux_ij;
                }

                double cr_m1_speed_touse = CRFLUID_REDUCED_C_CODE(k_CRegy);
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                double cos2_face_flux = 0.0;
                if(flux_norm_sq > 1e-60) {
                    const double denom_sq = Face_Area_Norm_sq * flux_norm_sq;
                    const double num_sq = cmag * cmag;
                    if(isfinite(denom_sq) && denom_sq > 0 && isfinite(num_sq)) {
                        cos2_face_flux = DMIN(1.0, num_sq / denom_sq);
                    } else {
                        double cos_t = cmag / (Face_Area_Norm * (sqrt(flux_norm_sq) + MIN_REAL_NUMBER));
                        if(cos_t < -1) { cos_t = -1; } else if(cos_t > 1) { cos_t = 1; }
                        cos2_face_flux = cos_t * cos_t;
                    }
                } else if(flux_norm_sq > 0) {
                    double cos_t = cmag / (Face_Area_Norm * (sqrt(flux_norm_sq) + MIN_REAL_NUMBER));
                    if(cos_t < -1) { cos_t = -1; } else if(cos_t > 1) { cos_t = 1; }
                    cos2_face_flux = cos_t * cos_t;
                }
                double c_hll = half_dfvel + cr_m1_speed_touse;
                double renormerFAC = cos2_face_flux;
#else
#if defined(CRFLUID_ALT_RSOL_FORM)
                double rsol_fac = cr_m1_speed_touse * inv_c_light;
#else
                double rsol_fac = 1.0;
#endif
                double kappa_ij = rsol_fac * 0.5 * (kappa_i + kappa_j);
                double inv_kappa_ij = 1.0 / kappa_ij;
                double CRopticaldepth = L_min * cr_m1_speed_touse * inv_kappa_ij;
                double reductionfactor = (4. + CRopticaldepth * (4. + 3. * CRopticaldepth))
                                       / (4. + CRopticaldepth * (4. + CRopticaldepth * (4. + 3. * CRopticaldepth)));
                double reducedcM1 = reductionfactor * cr_m1_speed_touse * sqrtthreeinv;
                double c_light_eff = DMAX(two_vsig, reducedcM1);
                double v_eff_touse = (L_min > 0) ? DMIN(c_light_eff, kappa_ij * inv_L_min) : c_light_eff;
                double c_hll = half_dfvel + v_eff_touse;
                double renormerFAC = 0.0;
                if(flux_norm_sq > 0.0 && kappa_i > 0.0 && kappa_j > 0.0) {
                    /* For kappa_ij > 1e-18, MIN_REAL_NUMBER (1e-37) + kappa_ij == kappa_ij
                     * in IEEE-754 double, so reusing inv_kappa_ij matches to roundoff. */
                    const double q_raw = (kappa_ij > 1.e-18)
                                         ? (0.5 * c_hll * r_phys * inv_kappa_ij)
                                         : (0.5 * c_hll * r_phys / (MIN_REAL_NUMBER + kappa_ij));
                    const double q_num = 0.2 + q_raw;
                    const double q_den = q_num + q_raw * q_raw;
                    const bool use_j = (Particle_Size_j * kappa_i > Particle_Size_i * kappa_j);
                    const double hll_num = use_j ? kappa_j : kappa_i;
                    const double hll_den = hll_num + 1.5 * c_light_eff * (use_j ? Particle_Size_j : Particle_Size_i);
                    const double num_sq = cmag * cmag;
                    const double denom_sq = Face_Area_Norm_sq * flux_norm_sq;
                    if(flux_norm_sq > 1e-60 && num_sq > 0.0 && denom_sq > 0.0 && isfinite(denom_sq) && isfinite(num_sq)) {
                        const double num_sq_clamped = (num_sq < denom_sq) ? num_sq : denom_sq;
                        const double prod_num = num_sq_clamped * q_num * hll_num;
                        const double prod_den = denom_sq * q_den * hll_den;
                        /* Fuse the 3 multiplicative divisions into 1 only when neither product
                         * underflowed or overflowed (avoids silent underflow to 0). */
                        if(prod_num > 1.e-200 && prod_den > 1.e-200 && isfinite(prod_num) && isfinite(prod_den)) {
                            renormerFAC = DMIN(1.0, prod_num / prod_den);
                        } else {
                            const double cos2_face_flux = num_sq_clamped / denom_sq;
                            const double q = q_num / q_den;
                            const double hll_corr = hll_num / hll_den;
                            renormerFAC = DMIN(1.0, cos2_face_flux * q * hll_corr);
                        }
                    } else if(cmag != 0.0) {
                        double cos_t = cmag / (Face_Area_Norm * (sqrt(flux_norm_sq) + MIN_REAL_NUMBER));
                        if(cos_t < -1) { cos_t = -1; } else if(cos_t > 1) { cos_t = 1; }
                        const double q = q_num / q_den;
                        const double hll_corr = hll_num / hll_den;
                        renormerFAC = DMIN(1.0, (cos_t * cos_t) * q * hll_corr);
                    }
                }
#endif

                double f_direct = -Face_Area_Norm * c_hll * (d_scalar * inv_gamma_cr_m1) * renormerFAC;
                double f_direct_max = fabs(d_scalar) * f_direct_max_prefac;
                if(fabs(f_direct) > f_direct_max) { f_direct = (f_direct > 0) ? f_direct_max : -f_direct_max; }
                double sign_c0 = f_direct * cmag;
                if((sign_c0 < 0) && (fabs(f_direct) > fabs(cmag))) { cmag = 0; }
                if(cmag != 0) {
                    if(f_direct != 0) {
                        double thold_hll = fabs(cmag);
                        if(fabs(f_direct) > thold_hll) { f_direct = (f_direct > 0) ? thold_hll : -thold_hll; }
                        cmag += f_direct;
                    }
                    cmag *= dt_hydrostep;
                    double sVi = scalar_i * V_i_phys * inv_gamma_cr_m1;
                    double sVj = scalar_j * V_j_phys * inv_gamma_cr_m1;
                    double thold_hll = DMAX(DMIN(fabs(sVi), fabs(sVj)), DMIN(fabs(sVi - sVj), DMAX(fabs(sVi), fabs(sVj))));
                    if(sign_c0 < 0) { thold_hll *= 0.001; }
                    // The symmetric HLL cap can exceed the donor's pressure-derived bin energy.
                    // Cap the combined M1+direct face transfer so an empty donor sends no energy.
                    const double donor_energy = (cmag > 0.) ? sVj : sVi;
                    thold_hll = DMIN(thold_hll, DMAX(donor_energy, 0.));
                    if(fabs(cmag) > thold_hll) { cmag = (cmag > 0) ? thold_hll : -thold_hll; }
                    cmag *= inv_dt;
                    cr_flux_k += cmag;
                    if constexpr (!CachedMode) {
                        Fluxes_ptr->CosmicRayPressure[k_CRegy] = cr_flux_k; /* on top of any advective flux from the Riemann solution (MFV) */
                    }
                }

#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                if constexpr (CachedMode) {
                    out.DtCosmicRayAlfvenEnergy[k_CRegy][k_j_to_i] += wave_flux_j_to_i * CellP[j].CosmicRayAlfvenEnergyPred[k_CRegy][k_j_to_i];
                    out.DtCosmicRayAlfvenEnergy[k_CRegy][k_i_to_j] += wave_flux_i_to_j * local.CosmicRayAlfvenEnergy[k_CRegy][k_i_to_j];
                } else {
                    Fluxes_ptr->CosmicRayAlfvenEnergy[k_CRegy][k_j_to_i] += wave_flux_j_to_i * CellP[j].CosmicRayAlfvenEnergyPred[k_CRegy][k_j_to_i];
                    Fluxes_ptr->CosmicRayAlfvenEnergy[k_CRegy][k_i_to_j] += wave_flux_i_to_j * local.CosmicRayAlfvenEnergy[k_CRegy][k_i_to_j];
                }
#endif
            }
        }

        out.DtCosmicRayEnergy[k_CRegy] += cr_flux_k;
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
        if constexpr (!CachedMode) {
            for(int k=0; k<2; k++) { out.DtCosmicRayAlfvenEnergy[k_CRegy][k] += Fluxes_ptr->CosmicRayAlfvenEnergy[k_CRegy][k]; }
        }
#endif
#if defined(CRFLUID_EVOLVE_SPECTRUM)
        if(cr_flux_k != 0) {
            double CR_number_to_energy_ratio = 0;
            if(cr_flux_k > 0) {
                CR_number_to_energy_ratio = CR_return_flux_number_to_energy_ratio(j, k_CRegy, CellP);
            } else {
                CR_number_to_energy_ratio = local.CR_number_to_energy_ratio[k_CRegy];
            }
            out.DtCosmicRay_Number_in_Bin[k_CRegy] += cr_flux_k * CR_number_to_energy_ratio;
        }
#endif
    }

    if constexpr (!CachedMode) {
        out.Face_DivVel_ForAdOps += -(All.cf_a3inv / V_i) * Face_Area_Norm * (Riemann_S_M + face_area_dot_vel) / All.cf_a2inv;

#if defined(CRFLUID_INJECTION_AT_SHOCKS) && ((CRFLUID_INJECTION_AT_SHOCKS) == 1)
        {
            double min_shockvel_for_accel = 100., min_machnum_for_accel = 5.;
            double min_machnum_for_pressurecrit = 1.3;
            constexpr double saturation_fraction_for_craccel = 0.1;
            double vdotf2_phys = face_vel_diff;
            double vdotr2_phys = kernel_vdotr2 / (kernel_r * All.cf_atime);
            if(All.ComovingIntegrationOn) { vdotr2_phys -= All.cf_hubble_a2 * kernel_r / All.cf_atime; }
            if(vdotr2_phys < 0 && vdotf2_phys < 0
               && (DMAX(fabs(vdotf2_phys), fabs(vdotr2_phys)) * UNIT_VEL_IN_KMS > min_shockvel_for_accel)) {
                if((local.InternalEnergyPred - CellP[j].InternalEnergyPred) * (local.Density - CellP[j].Density) > 0) {
                    if((local.Pressure - CellP[j].Pressure) * (local.InternalEnergyPred - CellP[j].InternalEnergyPred) > 0) {
                        double gamma_touse = 5./3.;
                        double m2 = min_machnum_for_accel * min_machnum_for_accel;
                        double gplus = gamma_touse + 1., gminus = gamma_touse - 1.;
                        double pjump_crit = (2. * gamma_touse * min_machnum_for_pressurecrit * min_machnum_for_pressurecrit - gminus) / gplus;
                        double tjump_crit = (2. * gamma_touse * m2 - gminus) * (gminus * m2 + 2.) / (gplus * gplus * m2);
                        double tjump = local.InternalEnergyPred / CellP[j].InternalEnergyPred;
                        double pjump = local.Pressure / CellP[j].Pressure;
                        if(tjump < 1.) { tjump = 1. / tjump; pjump = 1. / pjump; }
                        if((tjump > tjump_crit) && (pjump > pjump_crit)) {
                            double m2_guess = (16./5.) * tjump;
                            double dissipation_fac = (0.5625 - 2.9607 / m2_guess);
                            double upwind_density = DMIN(local.Density, CellP[j].Density);
                            double zeta_obliquity_fac = 1.;
                            double velforflux = fabs(vdotf2_phys);
#ifdef MAGNETIC
                            double cos_t = 0, dvmag = 0, bmag = 0;
                            for(int k=0; k<3; k++) {
                                double dv = local.Vel[k] - VelPred_j[k];
                                cos_t += bhat[k] * dv;
                                dvmag += dv * dv;
                                bmag  += bhat[k] * bhat[k];
                            }
                            if(dvmag > 0 && bmag > 0) { cos_t /= sqrt(dvmag * bmag); } else { cos_t = 0; }
                            double q = (1. - fabs(cos_t)) / 0.34;
                            zeta_obliquity_fac = exp(-q * q * q);
#endif
                            double DtCREgyNewInjection = saturation_fraction_for_craccel * zeta_obliquity_fac
                                                       * dissipation_fac * 0.5 * upwind_density
                                                       * velforflux * velforflux * velforflux * Face_Area_Norm;
                            if(local.InternalEnergyPred > CellP[j].InternalEnergyPred) {
                                out.DtCREgyNewInjectionFromShocks += DtCREgyNewInjection;
                            }
                        }
                    }
                }
            }
        }
#endif
    }
#else
    (void)local; (void)j; (void)P; (void)CellP; (void)VelPred_j;
    (void)kernel_r; (void)kernel_vsig; (void)kernel_vdotr2;
    (void)kernel_alfven2_i; (void)kernel_alfven2_j;
    (void)Face_Area_Vec; (void)Face_Area_Norm; (void)V_i; (void)V_j;
    (void)Particle_Size_i; (void)Particle_Size_j; (void)half_dfvel; (void)face_vel_diff;
    (void)face_area_dot_vel; (void)Riemann_S_M; (void)CosmicRayPressure_j;
    (void)bhat; (void)dt_hydrostep; (void)Fluxes_ptr; (void)out;
    (void)cr_inv_gamma_m1; (void)pre;
#endif /* COSMIC_RAY_FLUID */
}

KOKKOS_INLINE_FUNCTION
void cosmic_ray_diffusion_compute_pair(
    const struct hydro_data_in &local,
    int j,
    struct particle_data *P,
    struct gas_cell_data *CellP,
    const Vec3<MyDouble> &VelPred_j,
    const struct kernel_hydra &kernel,
    const Vec3<double> &Face_Area_Vec,
    double Face_Area_Norm,
    double V_i, double V_j,
    double Particle_Size_i, double Particle_Size_j,
    double face_vel_i, double face_vel_j,
    double face_area_dot_vel,
    double Riemann_S_M,
    const double *CosmicRayPressure_j,
    const Vec3<double> &bhat,
    double dt_hydrostep,
    struct Conserved_var_Riemann &Fluxes,
    struct hydro_data_out &out,
    const double *cr_inv_gamma_m1 = nullptr)
{
    double alfven2_i = 0.0, alfven2_j = 0.0;
#ifdef MAGNETIC
    alfven2_i = kernel.alfven2_i;
    alfven2_j = kernel.alfven2_j;
#endif
    cosmic_ray_diffusion_compute_pair_impl<false>(
        local, j, P, CellP, VelPred_j,
        kernel.r, kernel.vsig, kernel.vdotr2, alfven2_i, alfven2_j,
        Face_Area_Vec, Face_Area_Norm, V_i, V_j,
        Particle_Size_i, Particle_Size_j,
        0.5 * fabs(face_vel_i - face_vel_j), face_vel_i - face_vel_j,
        face_area_dot_vel, Riemann_S_M,
        CosmicRayPressure_j, bhat, dt_hydrostep, &Fluxes, out, cr_inv_gamma_m1);
}

#endif /* COSMIC_RAY_DIFFUSION_FUNCTIONS_H */
