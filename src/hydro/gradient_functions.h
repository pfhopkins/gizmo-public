/* gradient_functions.h — GPU-callable gradient kernel functions (AthenaK pattern).
 *
 * Contains: struct Quantities_for_Gradients, struct kernel_GasGrad,
 *   struct GasGraddata_in_, struct GasGraddata_out_,
 *   GasGrad_isactive_gpu(), gradient_accumulate_neighbor().
 *
 * These are the per-neighbor-pair accumulation functions extracted from
 * GasGrad_evaluate() in gradients.cc. The tree walk, MPI dispatch,
 * post-processing (slope limiting, NV_T inversion) remain in gradients.cc.
 *
 * For CPU builds: gradients.cc includes this header with KOKKOS_INLINE_FUNCTION
 * redefined to empty, providing externally-visible symbols.
 *
 * For GPU builds: the GPU TU includes this header with KOKKOS_INLINE_FUNCTION
 * as __device__ __host__ inline, making these functions callable from kernels.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

#ifndef GRADIENT_FUNCTIONS_H
#define GRADIENT_FUNCTIONS_H

/* Requires: allvars.h, proto.h, kernel.h included before this header. */
#ifdef COSMIC_RAY_FLUID
#include "../eos/cosmic_ray_fluid/cosmic_ray_functions.h"
#endif
#include "hydro_pair_types.h"
#include "compute_finitevol_faces_functions.h"

#ifndef MINMAX_CHECK
#define MINMAX_CHECK(x,xmin,xmax) ((x<xmin)?(xmin=x):((x>xmax)?(xmax=x):(1)))
#endif
#ifndef SHOULD_I_USE_SPH_GRADIENTS
#if defined(COOLING)
#define SHOULD_I_USE_SPH_GRADIENTS(condition_number) ((condition_number > CONDITION_NUMBER_DANGER) ? (1):(0))
#else
#define SHOULD_I_USE_SPH_GRADIENTS(condition_number) ((condition_number > CONDITION_NUMBER_DANGER) ? (0):(0))
#endif
#endif
#ifndef NV_MYSIGN
#define NV_MYSIGN(x) (( x > 0 ) - ( x < 0 ))
#endif


/* the transported fields (cosmic rays, radiation) we take derivatives of: the part of
   Quantities_for_Gradients the transport sub-steps can recompute on their own */
struct Quantities_for_Transport_Gradients
{
#ifdef COSMIC_RAY_FLUID
    MyDouble CosmicRayPressure[N_CR_PARTICLE_BINS];
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
    MyFloat Rad_E_gamma[N_RT_FREQ_BINS];
#ifdef RT_COMPGRAD_ET_IN_NGB_LOOP
    SymmetricTensor2<MyFloat> Rad_E_gamma_ET[N_RT_FREQ_BINS];
#endif
#if defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX)
    MyFloat Rad_Flux[N_RT_FREQ_BINS][3];
#endif
#endif
};

/* define a common 'gradients' structure to hold everything we take derivatives of */
#ifndef QUANTITIES_FOR_GRADIENTS_DEFINED
#define QUANTITIES_FOR_GRADIENTS_DEFINED
struct Quantities_for_Gradients : Quantities_for_Transport_Gradients
{
    MyDouble Density;
    MyDouble Pressure;
    Vec3<MyDouble> Velocity;        /*!< GR: the spatial four-velocity W*v (v = Eulerian velocity) */
#ifdef GENERAL_RELATIVITY
    MyDouble RestMassDensity;
#endif
#ifdef MAGNETIC
    Vec3<MyDouble> B;
#ifdef DIVBCLEANING_DEDNER
    MyDouble Phi;
#endif
#endif
#if defined(TURB_DIFF_METALS) && !defined(TURB_DIFF_METALS_LOWORDER)
    MyDouble Metallicity[NUM_METAL_SPECIES];
#endif
#ifdef DOGRAD_INTERNAL_ENERGY
    MyDouble InternalEnergy;
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & 1)
    MyDouble ElectronNumberDensity;  /* n_e for Biermann battery: provides grad(n_e) used in dB/dt|_Bier ~ grad(T_e) x grad(n_e). */
    MyDouble ElectronTemperature;    /* T_e for Biermann battery (currently == T_gas). */
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & (2|4|8))
    Vec3<MyDouble> E_battery_T2;     /* Tier-2 battery EMF (sum of radiative + dust). Gradient pass produces grad(E_battery_T2); curl is taken in hydro_toplevel. */
#endif
#ifdef DOGRAD_SOUNDSPEED
    MyDouble SoundSpeed;
#endif
#ifdef TURB_DIFF_DYNAMIC
    Vec3<MyDouble> Velocity_bar;
#endif
};
#endif /* QUANTITIES_FOR_GRADIENTS_DEFINED */


/* working struct for kernel quantities computed per neighbor pair */
struct kernel_GasGrad
{
    Vec3<double> dp; double r, wk_i, wk_j, dwk_i, dwk_j, h_i;
};


/* input struct: data from the 'searching' element */
struct GasGraddata_in_
{
    Vec3<MyDouble> Pos;
    MyFloat Mass;
    MyFloat KernelRadius;
#ifdef SOLID_OWN_VELOCITY_GRADIENT
    int CompositionType; /* gas or solid: the constrained-gradient face construction and a solid's own velocity gradient need it */
#endif
#ifdef MHD_CONSTRAINED_GRADIENT
    MyDouble ConditionNumber;
    SymmetricTensor2<MyDouble> NV_T;
#ifdef MHD_MODIFIED_GRADIENT
    MyFloat MG_cgcoeff;
    long long MG_piece_token;
    MyDouble MG_envelope;
#endif
#endif
#ifdef SPHAV_CD10_VISCOSITY_SWITCH
    MyFloat NV_DivVel;
#endif
    struct Quantities_for_Gradients GQuant;
#if defined(CBE_INTEGRATOR_ON_GAS_MESH) && defined(CBE_INTEGRATOR_WITHGRADIENTS)
    MyDouble CBE_basis_moments_pred[CBE_INTEGRATOR_NBASIS][CBE_INTEGRATOR_NMOMENTS];
    MyDouble Gradients_CBE_prev_rho[CBE_INTEGRATOR_NBASIS][3];
#ifdef CBE_INTEGRATOR_RADIATION
    MyFloat CBE_Rad_moments_pred[N_RT_FREQ_BINS][CBE_INTEGRATOR_NBASIS][9];
#ifdef RT_INFRARED
    MyFloat CBE_Rad_IR_S_pred[CBE_INTEGRATOR_NBASIS];
#endif
#endif
#endif
#ifdef TURB_DIFF_DYNAMIC
    MyDouble Norm_hat;
#ifdef GALSF_SUBGRID_WINDS
    MyFloat DelayTime;
#endif
#endif
};


/* output struct: data accumulated across neighbor pairs */
struct GasGraddata_out_
{
#if defined(CBE_INTEGRATOR_ON_GAS_MESH) && defined(CBE_INTEGRATOR_WITHGRADIENTS)
    MyDouble CBE_M[3][3];
    MyDouble CBE_B[CBE_INTEGRATOR_NBASIS][CBE_INTEGRATOR_NMOMENTS][3];
#ifdef CBE_INTEGRATOR_RADIATION
    MyDouble CBE_Rad_B[N_RT_FREQ_BINS][CBE_INTEGRATOR_NBASIS][9][3];
#ifdef RT_INFRARED
    MyDouble CBE_Rad_IR_S_B[CBE_INTEGRATOR_NBASIS][3];
#endif
#endif
#endif
#if defined(KERNEL_CRK_FACES)
    MyDouble m0;
    MyDouble m1[3];
    MyDouble m2[6];
    MyDouble dm0[3];
    MyDouble dm1[3][3];
    MyDouble dm2[6][3];
#endif
#if defined(HYDRO_MESHLESS_FINITE_VOLUME) && (HYDRO_FIX_MESH_MOTION==6)
    Vec3<MyFloat> GlassAcc;
#endif
#ifdef HYDRO_SPH
    MyFloat alpha_limiter;
#ifdef MAGNETIC
#ifdef DIVBCLEANING_DEDNER
    MyFloat divB;
#endif
    Vec3<MyFloat> DtB;
#endif
#endif
#ifdef MHD_CONSTRAINED_GRADIENT
    Vec3<MyFloat> Face_Area;
    MyFloat FaceDotB;
    MyFloat FaceCrossX[3][3];
#endif
    struct Quantities_for_Gradients Gradients[3];
    struct Quantities_for_Gradients Maxima;
    struct Quantities_for_Gradients Minima;
    MyFloat MaxDistance;
#ifdef METALS_EXACT_PAIRWISE_EXCHANGE
    int MetalExchangeNumPairs; /* pairs of this cell visited (the hydro pass visits the same pairs) */
#endif
#ifdef SOLID_OWN_VELOCITY_GRADIENT
    MyDouble SolidVelocityDifferences[3][3]; /* a solid's sums over its solid neighbours: the velocity-gradient numerator, */
    MyDouble SolidSeparationMoments[3][3];   /* the separation moment matrix of the same least-squares fit, */
    MyDouble GasNeighbours;                  /* and the number of its gas neighbours */
#endif
#ifdef TURB_DIFF_DYNAMIC
    Vec3<MyDouble> Velocity_hat;
#endif
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || (ADAPTIVE_GRAVSOFT_FORALL & 1)
    MyFloat AGS_zeta;
#endif
};


#ifdef MHD_CONSTRAINED_GRADIENT
/* Slim output for gradient_iteration>0 (the constrained-gradient CG-MHD passes).
 * The iter>0 writeback (out2particle_GasGrad_iter) reads ONLY FaceDotB (+ the
 * MIDPOINT PhiGrad), so carrying the full GasGraddata_out_ (~1968 B) as the
 * Mode-B reply / Mode-A accumulator on those passes is dead payload. Field
 * types match the full-struct accumulation types (FaceDotB is MyFloat, the
 * PhiGrad correction accumulates into Quantities_for_Gradients::Phi = MyDouble)
 * so the pass-2 output is bitwise-identical to the full path. */
struct GasGraddata_out_iter_
{
    MyFloat FaceDotB;
#ifdef MHD_CONSTRAINED_GRADIENT_MIDPOINT
    MyDouble PhiGrad[3];
#endif
};
#endif


/* GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED is defined canonically in hydro_pair_types.h. */

#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
/* Output of the transported-fields-only gradient pass the transport sub-steps run: the same
   sums as the matching members of GasGraddata_out_, and the extrema the limiter reads. */
struct GasGraddata_out_transport_
{
    struct Quantities_for_Transport_Gradients Gradients[3];
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
    struct Quantities_for_Transport_Gradients Maxima;
    struct Quantities_for_Transport_Gradients Minima;
    MyFloat MaxDistance;
#endif
};
#endif

/* The transported fields of cell i, as the gradient estimator differences them. */
KOKKOS_INLINE_FUNCTION
void gradient_load_transport_quantities(struct Quantities_for_Transport_Gradients &q, int i, struct gas_cell_data *CellP)
{
#ifdef COSMIC_RAY_FLUID
    for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {q.CosmicRayPressure[k] = Get_Gas_CosmicRayPressure(i, k, CellP);}
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
    for(int k = 0; k < N_RT_FREQ_BINS; k++) {
        q.Rad_E_gamma[k] = CellP[i].Rad_E_gamma_Pred[k];
#ifdef RT_COMPGRAD_ET_IN_NGB_LOOP
        q.Rad_E_gamma_ET[k] = CellP[i].ET[k];
#endif
#if defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX)
        for(int k2 = 0; k2 < 3; k2++) {q.Rad_Flux[k][k2] = CellP[i].Rad_Flux_Pred[k][k2];}
#endif
    }
#endif
    (void)q; (void)i; (void)CellP;
}

/* Differences of the transported fields between neighbour j and the searching cell (whose
   values are 'local', volume V_i), with the extrema of those differences in the kernel. */
struct gradient_transport_differences
{
#ifdef COSMIC_RAY_FLUID
    double dpCR[N_CR_PARTICLE_BINS];
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
    double dn[N_RT_FREQ_BINS];
#ifdef RT_COMPGRAD_ET_IN_NGB_LOOP
    SymmetricTensor2<double> dnET[N_RT_FREQ_BINS];
#endif
#if defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX)
    double dflux_rt[N_RT_FREQ_BINS][3];
#endif
#endif
};

template <bool track_extrema>
KOKKOS_INLINE_FUNCTION
void gradient_transport_pair_differences(const struct Quantities_for_Transport_Gradients &local, double V_i, int j,
                                         struct particle_data *P, struct gas_cell_data *CellP,
                                         struct Quantities_for_Transport_Gradients &minima, struct Quantities_for_Transport_Gradients &maxima,
                                         struct gradient_transport_differences &d)
{
#ifdef COSMIC_RAY_FLUID
    const double cr_inv_vol_j = (CellP[j].Mass > 0 && CellP[j].Density > 0) ? (CellP[j].Density / CellP[j].Mass) : 0.0;
    for(int k=0;k<N_CR_PARTICLE_BINS;k++) {
        const double ecr_j = CellP[j].CosmicRayEnergyPred[k];
        const double pcr_j = (ecr_j > 0) ? ((GAMMA_COSMICRAY(k) - 1.) * ecr_j * cr_inv_vol_j) : 0.0;
        d.dpCR[k] = pcr_j - local.CosmicRayPressure[k];
        if constexpr (track_extrema) {MINMAX_CHECK(d.dpCR[k], minima.CosmicRayPressure[k], maxima.CosmicRayPressure[k]);}
    }
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
    double V_i_inv = 1/V_i, V_j_inv = CellP[j].Density/P[j].Mass;
    for(int k=0;k<N_RT_FREQ_BINS;k++) {
#ifdef RT_COMPGRAD_ET_IN_NGB_LOOP
        d.dnET[k] = (CellP[j].Rad_E_gamma_Pred[k]*V_j_inv) * CellP[j].ET[k] - (local.Rad_E_gamma[k]*V_i_inv) * local.Rad_E_gamma_ET[k];
#endif
        d.dn[k] = CellP[j].Rad_E_gamma_Pred[k]*V_j_inv - local.Rad_E_gamma[k]*V_i_inv;
        if constexpr (track_extrema) {MINMAX_CHECK(d.dn[k], minima.Rad_E_gamma[k], maxima.Rad_E_gamma[k]);}
    }
#if defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX)
    for(int k_f=0;k_f<N_RT_FREQ_BINS;k_f++) {
        for(int k_d=0;k_d<3;k_d++) {
            d.dflux_rt[k_f][k_d] = CellP[j].Rad_Flux_Pred[k_f][k_d]*V_j_inv - local.Rad_Flux[k_f][k_d]*V_i_inv;
            if constexpr (track_extrema) {MINMAX_CHECK(d.dflux_rt[k_f][k_d], minima.Rad_Flux[k_f][k_d], maxima.Rad_Flux[k_f][k_d]);}
        }
    }
#endif
#endif
    (void)local; (void)V_i; (void)j; (void)P; (void)CellP; (void)minima; (void)maxima; (void)d;
}

/* Add neighbour j's term to component k of the transported-field gradient sums (wk_xyz_i = -weight * dp[k]). */
KOKKOS_INLINE_FUNCTION
void gradient_transport_pair_accumulate(struct Quantities_for_Transport_Gradients &grad_k, double wk_xyz_i,
                                        const struct gradient_transport_differences &d)
{
#ifdef COSMIC_RAY_FLUID
    for(int k2=0;k2<N_CR_PARTICLE_BINS;k2++) {grad_k.CosmicRayPressure[k2] += wk_xyz_i * d.dpCR[k2];}
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && (N_RT_FREQ_BINS > 0)
    for(int k2=0;k2<N_RT_FREQ_BINS;k2++) {
        grad_k.Rad_E_gamma[k2] += wk_xyz_i * d.dn[k2];
#ifdef RT_COMPGRAD_ET_IN_NGB_LOOP
        grad_k.Rad_E_gamma_ET[k2] += wk_xyz_i * d.dnET[k2];
#endif
#if defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX)
        for(int k_d=0;k_d<3;k_d++) {grad_k.Rad_Flux[k2][k_d] += wk_xyz_i * d.dflux_rt[k2][k_d];}
#endif
    }
#endif
    (void)grad_k; (void)wk_xyz_i; (void)d;
}



/* check if particle j is valid for gradient computation */
KOKKOS_INLINE_FUNCTION
int GasGrad_isactive_gpu(int j, struct particle_data *P, struct gas_cell_data *CellP)
{
    if(P[j].Type != 0) return 0;
    if(P[j].Mass <= 0) return 0;
    if(CellP[j].Density <= 0 || P[j].KernelRadius <= 0) return 0;
#if defined(GALSF_SUBGRID_WINDS) && !defined(TURB_DIFF_DYNAMIC)
    if(CellP[j].DelayTime > 0) return 0;
#endif
    return 1;
}

/* weight of neighbour j in i's least-squares gradient estimator (the gradient is the sum of -weight * dp * (f_j - f_i),
   then multiplied by NV_T); sph-like weights only in the rare ill-conditioned fallback */
KOKKOS_INLINE_FUNCTION
double gradient_pair_weight(const struct kernel_GasGrad *kernel, int sph_gradients_flag_i, double mass_j)
{
    double wk_for_grad = kernel->wk_i;
    if(sph_gradients_flag_i && kernel->r > 0) {wk_for_grad = -kernel->dwk_i/kernel->r * mass_j;}
    return wk_for_grad;
}

/* Pair geometry shared by the gradient passes. First: whether j enters at all, and the
   separation dp = x_i - x_j (box-wrapped), r2 = |dp|^2 and h_j. */
KOKKOS_INLINE_FUNCTION
int gradient_pair_separation(const Vec3<MyDouble> &pos_i, struct kernel_GasGrad *kernel, int j,
                             struct particle_data *P, struct gas_cell_data *CellP, double *r2, double *h_j)
{
    if(GasGrad_isactive_gpu(j, P, CellP) == 0) return 0;
    kernel->dp = pos_i - P[j].Pos;
    nearest_xyz(kernel->dp);
    *r2 = kernel->dp.norm_sq();
    *h_j = P[j].KernelRadius;
#if !defined(HYDRO_SPH) && !defined(KERNEL_CRK_FACES)
    if(*r2 <= 0) return 0;
#endif
#if defined(GENERAL_RELATIVITY) && (GR_METRIC>0)
    if(gr_pair_crosses_excised_hole(pos_i, kernel->h_i, kernel->dp, *h_j)) return 0; /* a black hole lies between i and j */
#endif
    return 1;
}

/* Second: whether the pair lies inside either kernel, and the kernel values there. The j-side
   kernel only builds faces (constrained gradients, CRK), which a pass may not need. */
template <bool j_side_kernel_wanted>
KOKKOS_INLINE_FUNCTION
int gradient_pair_kernels(struct kernel_GasGrad *kernel, double r2, double h_j,
                          double hinv, double hinv3, double hinv4, int kernel_mode_i)
{
    double h2_i = kernel->h_i * kernel->h_i;
    if((r2 >= h2_i) && (r2 >= h_j * h_j)) return 0;

    kernel->r = sqrt(r2);
    double u;
    if(kernel->r < kernel->h_i)
    {
        u = kernel->r * hinv;
        kernel_main(u, hinv3, hinv4, &kernel->wk_i, &kernel->dwk_i, kernel_mode_i);
    }
    else
    {
        kernel->dwk_i = kernel->wk_i = 0;
    }

#if defined(MHD_CONSTRAINED_GRADIENT) || defined(KERNEL_CRK_FACES)
    if(j_side_kernel_wanted && kernel->r < h_j)
    {
        /* the j-side kernel only builds the face, which reads the derivative in its fallback and CRK branches */
        double hinv_j, hinv3_j, hinv4_j;
        kernel_hinv(h_j, &hinv_j, &hinv3_j, &hinv4_j);
        u = kernel->r * hinv_j;
        kernel_main(u, hinv3_j, hinv4_j, &kernel->wk_j, &kernel->dwk_j, 0);
    }
    else
#endif
    {
        kernel->dwk_j = kernel->wk_j = 0;
    }
    (void)u;
    return 1;
}


#if defined(MHD_CONSTRAINED_GRADIENT)
/* Constrained-gradient per-component FaceDotB contribution: j-side face state
 * reconstruction + slope limiting for component k, returning
 * Face_Area_Vec[k]*(GQuant.B[k]+Q_L). Pass-neutral (grad_iter 0 and >0 call it
 * identically). Each cell evaluates only its own side of a face; j's term comes
 * from j's own pass. */
KOKKOS_INLINE_FUNCTION
double constrained_facedotb_delta(int k, struct GasGraddata_in_ *local,
                                  struct gas_cell_data *CPj, struct particle_data *Pj,
                                  struct kernel_GasGrad *kernel, double FA_k)
{
    double Bjk = CPj->Bfield_component(k);
    NGB_SHEARBOX_BOUNDARY_BCORR_(local->Pos, Pj->Pos, Bjk, -1);
    double db_c = 0.5 * dot(CPj->Gradients.B[k], kernel->dp);

    double Q_L;
    if(Bjk == local->GQuant.B[k])
    {
        Q_L = Bjk;
    } else {
        Q_L = Bjk + db_c;
        double Qmax, Qmin, Qmed = 0.5*(local->GQuant.B[k] + Bjk);
        if(local->GQuant.B[k] < Bjk) {Qmax=Bjk; Qmin=local->GQuant.B[k];} else {Qmax=local->GQuant.B[k]; Qmin=Bjk;}
        double fac = MHD_CONSTRAINED_GRADIENT_FAC_MINMAX * (Qmax-Qmin);
        fac += MHD_CONSTRAINED_GRADIENT_FAC_MAX_PM * fabs(Qmed);
        double Qmax_eff = Qmax + fac;
        double Qmin_eff = Qmin - fac;
        fac = MHD_CONSTRAINED_GRADIENT_FAC_MEDDEV * (Qmax-Qmin);
        fac += MHD_CONSTRAINED_GRADIENT_FAC_MED_PM * fabs(Qmed);
        double Qmed_max = Qmed + fac;
        double Qmed_min = Qmed - fac;
        if(Qmed_max>Qmax_eff) Qmed_max=Qmax_eff;
        if(Qmed_min<Qmin_eff) Qmed_min=Qmin_eff;
        if(local->GQuant.B[k] < Bjk)
        {
            if(Q_L>Qmax_eff) Q_L=Qmax_eff;
            if(Q_L<Qmed_min) Q_L=Qmed_min;
        } else {
            if(Q_L<Qmin_eff) Q_L=Qmin_eff;
            if(Q_L>Qmed_max) Q_L=Qmed_max;
        }
    }
    return FA_k * (local->GQuant.B[k] + Q_L);
}

/* Constrained-gradient MIDPOINT Phi-gradient. Accumulates into phigrad_out[3];
 * runs MINMAX_CHECK only when both min/max pointers are non-null. Fits the phi
 * gradient of i to the value of phi extrapolated from j to the face mid-point
 * (minimising phi_L - phi_R at the faces rather than at the neighbour positions).
 * With dp = x_i - x_j and dphi = phi_j - phi_i, a linear field has
 * (1/2) dp.grad(phi)_j = -dphi/2, so the j-side extrapolation is kept between 0
 * and -dphi/2 (no overshoot past the mid-point, no wrong sign), and the target
 * dphi + that extrapolation spans half the separation, so it takes twice the
 * ordinary least-squares weight: linear fields are reproduced exactly. Each cell
 * builds its own gradient here; j's comes from j's own pass. */
KOKKOS_INLINE_FUNCTION
void constrained_phigrad(struct GasGraddata_in_ *local, struct gas_cell_data *CPj,
                         struct particle_data *Pj, struct kernel_GasGrad *kernel,
                         int sph_gradients_flag_i, double phigrad_out[3],
                         MyDouble *minphi_or_null, MyDouble *maxphi_or_null)
{
#ifdef MHD_CONSTRAINED_GRADIENT_MIDPOINT
    double dphi = CPj->PhiPred / Pj->Mass - local->GQuant.Phi;
    if(minphi_or_null && maxphi_or_null) { MINMAX_CHECK(dphi, (*minphi_or_null), (*maxphi_or_null)); }
    double dphi_grad_j = 0.5 * dot(kernel->dp, CPj->Gradients.Phi);
    double dphi_grad_j_linear = -0.5 * dphi;
    dphi_grad_j = DMIN(DMAX(dphi_grad_j, DMIN(0., dphi_grad_j_linear)), DMAX(0., dphi_grad_j_linear));
    double dphi_mid_weighted = -2. * gradient_pair_weight(kernel, sph_gradients_flag_i, Pj->Mass) * (dphi + dphi_grad_j);
    for(int kk=0;kk<3;kk++) {phigrad_out[kk] += dphi_mid_weighted * kernel->dp[kk];}
#else
    (void)local; (void)CPj; (void)Pj; (void)kernel; (void)sph_gradients_flag_i;
    (void)phigrad_out; (void)minphi_or_null; (void)maxphi_or_null;
#endif
}
#endif /* MHD_CONSTRAINED_GRADIENT */


/* Per-neighbor-pair accumulation for gradient_iteration==0 (main gradient pass).
   Processes one neighbor j for the searching particle described by 'local'.
   This is the inner body of the GasGrad_evaluate neighbor loop. */
KOKKOS_INLINE_FUNCTION
void gradient_accumulate_neighbor(struct GasGraddata_in_ *local, struct GasGraddata_out_ *out,
                                  struct kernel_GasGrad *kernel, int j,
                                  int sph_gradients_flag_i,
                                  double V_i, double hinv, double hinv3, double hinv4,
                                  int kernel_mode_i,
                                  struct particle_data *P, struct gas_cell_data *CellP)
{
    double r2, h_j;
#ifdef METALS_EXACT_PAIRWISE_EXCHANGE
    if(P[j].KernelRadius <= 0) {out->MetalExchangeNumPairs += 1;} /* no gradient pair, but the hydro pass moves mass and metals with such a neighbour */
#endif
    if(!gradient_pair_separation(local->Pos, kernel, j, P, CellP, &r2, &h_j)) return;

#ifdef TURB_DIFF_DYNAMIC
#ifdef GALSF_SUBGRID_WINDS
    if((CellP[j].DelayTime == 0 && local->DelayTime == 0) || (CellP[j].DelayTime > 0 && local->DelayTime > 0)) {
#else
    {
#endif
        double hhat_i, hhat_j, hhatinv_i, hhatinv3_i, hhatinv4_i, wkhat_i, dwkhat_i;
        hhat_i = All.TurbDynamicDiffFac * kernel->h_i; hhat_j = All.TurbDynamicDiffFac * h_j;
        if((r2 < (hhat_i * hhat_i)) || (r2 < (hhat_j * hhat_j))) {
            double h_avg = 0.5 * (hhat_i + hhat_j), particle_distance = sqrt(r2);
            kernel_hinv(h_avg, &hhatinv_i, &hhatinv3_i, &hhatinv4_i);
            double u = DMIN(particle_distance * hhatinv_i, 1.0);
            if(u<1) {kernel_main(u, hhatinv3_i, hhatinv4_i, &wkhat_i, &dwkhat_i, 0);} else {wkhat_i=dwkhat_i=0;}
            double mean_weight = wkhat_i * 0.5 * (CellP[j].Norm_hat + local->Norm_hat) / (local->Norm_hat * CellP[j].Norm_hat);
            double weight_i = P[j].Mass * mean_weight;
            if(particle_distance < h_avg) {
                Vec3<MyDouble> Velocity_bar_diff = CellP[j].Velocity_bar - local->GQuant.Velocity_bar;
                out->Velocity_hat += Velocity_bar_diff * weight_i;
            }
        }
    }
#endif

    if(!gradient_pair_kernels<true>(kernel, r2, h_j, hinv, hinv3, hinv4, kernel_mode_i)) return;
#ifdef METALS_EXACT_PAIRWISE_EXCHANGE
    out->MetalExchangeNumPairs += 1; /* GradientsSpec::pair_kernel adds the same pair to the neighbour's count */
#endif

#if (NUMDIMS == 3)
    double Particle_Size_j = cbrt(P[j].Mass / CellP[j].Density); /* same cell-volume definition on both sides */
    double Particle_Size_i = cbrt(local->Mass / local->GQuant.Density);
#elif (NUMDIMS == 2)
    double Particle_Size_j = sqrt(P[j].Mass / CellP[j].Density);
    double Particle_Size_i = sqrt(local->Mass / local->GQuant.Density);
#else
    double Particle_Size_j = P[j].Mass / CellP[j].Density;
    double Particle_Size_i = local->Mass / local->GQuant.Density;
#endif

    /* ---- MHD constrained gradient face computation ---- */
#if defined(MHD_CONSTRAINED_GRADIENT)
    {
        double V_j = P[j].Mass / CellP[j].Density;
        double Face_Area_Norm, cnumcrit2 = ((double)CONDITION_NUMBER_DANGER)*((double)CONDITION_NUMBER_DANGER) - local->ConditionNumber*local->ConditionNumber;
        Vec3<double> Face_Area_Vec;
        int k, k2;
        double rinv = 1.0 / (MIN_REAL_NUMBER + kernel->r);

        double Vi_inv_corr_unused, Vj_inv_corr_unused;
        compute_finitevol_faces(*local, CellP[j], *kernel, rinv, r2, V_i, V_j,
                                Particle_Size_i, Particle_Size_j, cnumcrit2,
                                Face_Area_Vec, Face_Area_Norm,
                                Vi_inv_corr_unused, Vj_inv_corr_unused);

        for(k=0;k<3;k++)
        {
            out->Face_Area[k] += Face_Area_Vec[k];
            for(k2=0;k2<3;k2++)
            {
                double q = -0.5 * Face_Area_Vec[k] * kernel->dp[k2];
                out->FaceCrossX[k][k2] += q;
            }

            /* B_L,R state reconstruction + slope limiting -> FaceDotB delta. */
            out->FaceDotB += constrained_facedotb_delta(k, local, &CellP[j], &P[j], kernel, Face_Area_Vec[k]);
        }

#ifdef MHD_MODIFIED_GRADIENT
        {
            /* the MG shift (c_j-c_i) kappa A of both face states changes (B_R+B_L).A by 2 (c_j-c_i) kappa |A|^2 */
            double mg_kappa = mg_face_shift_factor(r2, local->GQuant.B.norm_sq(), CellP[j].Bfield().norm_sq(), All.MG_RelativeFieldInvMeanB2);
            double mg_delta = 2.0 * mg_kappa * mg_face_coefficient_difference(local->MG_cgcoeff, local->MG_piece_token, local->MG_envelope,
                                                                         CellP[j].MG_cgcoeff, CellP[j].MG_piece_token, CellP[j].MG_envelope,
                                                                         mg_kappa, Face_Area_Vec.norm_sq(), All.Flag_SkipMGSolve) * Face_Area_Vec.norm_sq();
            out->FaceDotB += mg_delta;
        }
#endif

#ifdef MHD_CONSTRAINED_GRADIENT_MIDPOINT
        {
            double phigrad_delta[3] = {0,0,0};
            constrained_phigrad(local, &CellP[j], &P[j], kernel, sph_gradients_flag_i,
                                phigrad_delta, &out->Minima.Phi, &out->Maxima.Phi);
            for(int kk=0;kk<3;kk++) {out->Gradients[kk].Phi += phigrad_delta[kk];}
        }
#endif
    }
#endif /* MHD_CONSTRAINED_GRADIENT */


    /* ---- Difference & slope limiting: track min/max of quantities in kernel ---- */
    if(kernel->r > out->MaxDistance) {out->MaxDistance = kernel->r;}

    double d_rho = CellP[j].Density - local->GQuant.Density;
    MINMAX_CHECK(d_rho, out->Minima.Density, out->Maxima.Density);
#ifdef GENERAL_RELATIVITY
    double d_grrho = gr_get_primitive_density(CellP[j].Density, CellP[j].VelPred, &(CellP[j].gr), CellP[j].gr.limiter) - local->GQuant.RestMassDensity;
    MINMAX_CHECK(d_grrho, out->Minima.RestMassDensity, out->Maxima.RestMassDensity);
#endif

    double dp_pres = CellP[j].Pressure - local->GQuant.Pressure;
    MINMAX_CHECK(dp_pres, out->Minima.Pressure, out->Maxima.Pressure);

#ifdef GENERAL_RELATIVITY
    /* GR: differences of the spatial four-velocity W*v (v = Eulerian velocity) */
    Vec3<MyDouble> dv = Vphys(CellP[j].VelPred, &(CellP[j].gr));
    {double Wlorentz_j = lorentz_factor(CellP[j].gr.gamma, dv, CellP[j].gr.limiter); dv = Wlorentz_j*dv - local->GQuant.Velocity;}
#else
    auto dv = CellP[j].VelPred - local->GQuant.Velocity;
#endif
    NGB_SHEARBOX_BOUNDARY_VELCORR_(local->Pos, P[j].Pos, dv, -1);
    for(int k=0;k<3;k++) {
        MINMAX_CHECK(dv[k], out->Minima.Velocity[k], out->Maxima.Velocity[k]);
    }

#ifdef TURB_DIFF_DYNAMIC
    {
        Vec3<MyDouble> dv_bar = CellP[j].Velocity_bar - local->GQuant.Velocity_bar;
        NGB_SHEARBOX_BOUNDARY_VELCORR_(local->Pos, P[j].Pos, dv_bar, -1);
        for(int k=0;k<3;k++) {MINMAX_CHECK(dv_bar[k], out->Minima.Velocity_bar[k], out->Maxima.Velocity_bar[k]);}
    }
#endif

#if defined(KERNEL_CRK_FACES)
    {
        double V_j_crk = P[j].Mass/CellP[j].Density;
        double wk_ij = 0.5*(kernel->wk_i + kernel->wk_j), dwk_ij = 0.5*(kernel->dwk_i + kernel->dwk_j), rinv = 1./(MIN_REAL_NUMBER + kernel->r);
        double Vj_wki = V_j_crk*wk_ij, Vj_dwki = V_j_crk*dwk_ij*rinv;
        out->m0 += Vj_wki;
        for(int k=0;k<3;k++) {out->dm0[k] += Vj_dwki*kernel->dp[k];}
        for(int k2=0;k2<3;k2++)
        {
            out->m1[k2] += Vj_wki*kernel->dp[k2];
            for(int k=0;k<3;k++) {out->dm1[k2][k] += Vj_dwki*kernel->dp[k2]*kernel->dp[k];}
        }
        for(int k2=0;k2<6;k2++)
        {
            int kk0[6]={0,1,2,0,0,1};
            int kk1[6]={0,1,2,1,2,2};
            out->m2[k2] += Vj_wki*kernel->dp[kk0[k2]]*kernel->dp[kk1[k2]];
            for(int k=0;k<3;k++) {out->dm2[k2][k] += Vj_dwki*kernel->dp[kk0[k2]]*kernel->dp[kk1[k2]]*kernel->dp[k];}
        }
    }
#endif

#if defined(HYDRO_MESHLESS_FINITE_VOLUME) && (HYDRO_FIX_MESH_MOTION==6)
    for(int k=0;k<3;k++) { out->GlassAcc[k] += kernel->dp[k] / (kernel->r*kernel->r*kernel->r); }
#endif

#ifdef DOGRAD_INTERNAL_ENERGY
    double du = CellP[j].InternalEnergyPred - local->GQuant.InternalEnergy;
    MINMAX_CHECK(du, out->Minima.InternalEnergy, out->Maxima.InternalEnergy);
#endif

#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & 1)
    double d_ne = CellP[j].n_e() - local->GQuant.ElectronNumberDensity;
    MINMAX_CHECK(d_ne, out->Minima.ElectronNumberDensity, out->Maxima.ElectronNumberDensity);
    double d_Te = CellP[j].T_e() - local->GQuant.ElectronTemperature;
    MINMAX_CHECK(d_Te, out->Minima.ElectronTemperature, out->Maxima.ElectronTemperature);
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & (2|4|8))
    Vec3<MyDouble> dE_T2 = CellP[j].E_battery_T2_cell - local->GQuant.E_battery_T2;
    for(int kk=0; kk<3; kk++) {
        MINMAX_CHECK(dE_T2[kk], out->Minima.E_battery_T2[kk], out->Maxima.E_battery_T2[kk]);
    }
#endif

    struct gradient_transport_differences d_transport;
    gradient_transport_pair_differences<true>(local->GQuant, V_i, j, P, CellP, out->Minima, out->Maxima, d_transport);

#ifdef DOGRAD_SOUNDSPEED
    double dc = CellP[j].effective_soundspeed() - local->GQuant.SoundSpeed;
    MINMAX_CHECK(dc, out->Minima.SoundSpeed, out->Maxima.SoundSpeed);
#endif

#ifdef MAGNETIC
    Vec3<double> Bj = CellP[j].BPred * (CellP[j].Density / P[j].Mass);
    NGB_SHEARBOX_BOUNDARY_BCORR_(local->Pos, P[j].Pos, Bj, -1);
    Vec3<double> dB = Bj - local->GQuant.B;
    for(int k=0;k<3;k++) { MINMAX_CHECK(dB[k], out->Minima.B[k], out->Maxima.B[k]); }
#endif

#if defined(DIVBCLEANING_DEDNER) && !defined(MHD_CONSTRAINED_GRADIENT_MIDPOINT)
    {
        double dphi = CellP[j].PhiPred / P[j].Mass - local->GQuant.Phi;
        MINMAX_CHECK(dphi, out->Minima.Phi, out->Maxima.Phi);
    }
#endif

#if defined(TURB_DIFF_METALS) && !defined(TURB_DIFF_METALS_LOWORDER)
    double dmetal[NUM_METAL_SPECIES];
    for(int k=0;k<NUM_METAL_SPECIES;k++) {
        dmetal[k] = P[j].Metallicity[k] - local->GQuant.Metallicity[k];
        MINMAX_CHECK(dmetal[k], out->Minima.Metallicity[k], out->Maxima.Metallicity[k]);
    }
#endif



    /* ---- Additional operators fitted into the gradients loop ---- */

#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || (ADAPTIVE_GRAVSOFT_FORALL & 1)
    if(kernel->r > 0 && local->Mass > 0 && P[j].Mass > 0 && kernel->h_i > 0 && h_j > 0)
    {
        out->AGS_zeta += ags_zeta_pair_term(kernel->r, hinv, 1./h_j, P[j].Mass);
    }
#endif

#ifdef HYDRO_SPH
#ifdef SPHAV_CD10_VISCOSITY_SWITCH
    out->alpha_limiter += NV_MYSIGN(CellP[j].NV_DivVel) * P[j].Mass * kernel->wk_i;
#endif
#ifdef MAGNETIC
    {
        double mji_dwk_r = P[j].Mass * kernel->dwk_i / kernel->r;
        double B_dot_dp_i = dot(local->GQuant.B, kernel->dp) * mji_dwk_r;
        out->DtB += B_dot_dp_i * dv;
#ifdef DIVBCLEANING_DEDNER
        out->divB += dot(dB, kernel->dp) * mji_dwk_r;
#endif
    }
#endif
#endif


    /* ---- GRADIENT ACCUMULATION ---- */
    if(kernel->r < kernel->h_i)
    {
        double wk_for_grad = gradient_pair_weight(kernel, sph_gradients_flag_i, P[j].Mass);
#ifdef SOLID_OWN_VELOCITY_GRADIENT
        /* a solid's velocity gradient from its own material, for its stress rate (gradients_loop.cc) */
        volatile int solid_target = solid_material_is_elastic(local->CompositionType); /* volatile: runtime gates in device code */
        volatile int solid_neighbour = solid_material_is_elastic(CellP[j].CompositionType);
        if(solid_target && !solid_neighbour) {out->GasNeighbours += 1;}
#endif
        for(int k=0;k<3;k++)
        {
            double wk_xyz_i = -wk_for_grad * kernel->dp[k];
            out->Gradients[k].Density += wk_xyz_i * d_rho;
#ifdef GENERAL_RELATIVITY
            out->Gradients[k].RestMassDensity += wk_xyz_i * d_grrho;
#endif
            out->Gradients[k].Pressure += wk_xyz_i * dp_pres;
            out->Gradients[k].Velocity += wk_xyz_i * dv;
#ifdef SOLID_OWN_VELOCITY_GRADIENT
            if(solid_target && solid_neighbour) {
                for(int k2=0;k2<3;k2++) {out->SolidVelocityDifferences[k2][k] += wk_xyz_i * dv[k2]; out->SolidSeparationMoments[k][k2] += wk_for_grad * kernel->dp[k] * kernel->dp[k2];}
            }
#endif
#ifdef TURB_DIFF_DYNAMIC
            {Vec3<MyDouble> dv_bar2 = CellP[j].Velocity_bar - local->GQuant.Velocity_bar;
             NGB_SHEARBOX_BOUNDARY_VELCORR_(local->Pos, P[j].Pos, dv_bar2, -1);
             for(int k2=0;k2<3;k2++) {out->Gradients[k].Velocity_bar[k2] += wk_xyz_i * dv_bar2[k2];}}
#endif
#ifdef DOGRAD_INTERNAL_ENERGY
            out->Gradients[k].InternalEnergy += wk_xyz_i * du;
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & 1)
            out->Gradients[k].ElectronNumberDensity += wk_xyz_i * d_ne;
            out->Gradients[k].ElectronTemperature   += wk_xyz_i * d_Te;
#endif
            gradient_transport_pair_accumulate(out->Gradients[k], wk_xyz_i, d_transport);
#ifdef DOGRAD_SOUNDSPEED
            out->Gradients[k].SoundSpeed += wk_xyz_i * dc;
#endif
#ifdef MAGNETIC
            out->Gradients[k].B += wk_xyz_i * dB;
#if defined(DIVBCLEANING_DEDNER) && !defined(MHD_CONSTRAINED_GRADIENT_MIDPOINT)
            {double dphi_loc = CellP[j].PhiPred / P[j].Mass - local->GQuant.Phi;
             out->Gradients[k].Phi += wk_xyz_i * dphi_loc;}
#endif
#if defined(MHD_BATTERY_MECHANISMS) && (MHD_BATTERY_MECHANISMS & (2|4|8))
            out->Gradients[k].E_battery_T2 += wk_xyz_i * dE_T2;
#endif
#endif
#if defined(TURB_DIFF_METALS) && !defined(TURB_DIFF_METALS_LOWORDER)
            for(int k2=0;k2<NUM_METAL_SPECIES;k2++) {out->Gradients[k].Metallicity[k2] += wk_xyz_i * dmetal[k2];}
#endif
        }
    }
}


#ifdef MHD_CONSTRAINED_GRADIENT
/* Per-neighbor-pair accumulation for gradient_iteration>0 (constrained-gradient
 * iteration; legacy GasGrad_evaluate with gradient_iteration>0). Computes ONLY
 * FaceDotB (+ the MIDPOINT PhiGrad) — the fields the iter>0 writeback consumes.
 * The full path's Face_Area / FaceCrossX / Maxima / Minima / Gradients[] and the
 * TURB_DIFF_DYNAMIC Velocity_hat accumulation are dead on this pass (never read
 * by out2particle_GasGrad_iter), so they are not computed. The kernel-geometry
 * setup is byte-identical to gradient_accumulate_neighbor and the face terms go
 * through the same shared constrained_* helpers, so the pass-2 result is
 * bitwise-identical to running the full accumulate. */
KOKKOS_INLINE_FUNCTION
void gradient_accumulate_neighbor_iter(struct GasGraddata_in_ *local, struct GasGraddata_out_iter_ *out,
                                       struct kernel_GasGrad *kernel, int j,
                                       int sph_gradients_flag_i,
                                       double V_i, double hinv, double hinv3, double hinv4,
                                       int kernel_mode_i,
                                       struct particle_data *P, struct gas_cell_data *CellP)
{
    double r2, h_j;
    if(!gradient_pair_separation(local->Pos, kernel, j, P, CellP, &r2, &h_j)) return;
    /* (main-pass TURB_DIFF_DYNAMIC Velocity_hat accumulation intentionally
     * omitted — Velocity_hat is not an iter>0 output.) */
    if(!gradient_pair_kernels<true>(kernel, r2, h_j, hinv, hinv3, hinv4, kernel_mode_i)) return;

#if (NUMDIMS == 3)
    double Particle_Size_j = cbrt(P[j].Mass / CellP[j].Density); /* same cell-volume definition on both sides */
    double Particle_Size_i = cbrt(local->Mass / local->GQuant.Density);
#elif (NUMDIMS == 2)
    double Particle_Size_j = sqrt(P[j].Mass / CellP[j].Density);
    double Particle_Size_i = sqrt(local->Mass / local->GQuant.Density);
#else
    double Particle_Size_j = P[j].Mass / CellP[j].Density;
    double Particle_Size_i = local->Mass / local->GQuant.Density;
#endif

    {
        double V_j = P[j].Mass / CellP[j].Density;
        double Face_Area_Norm, cnumcrit2 = ((double)CONDITION_NUMBER_DANGER)*((double)CONDITION_NUMBER_DANGER) - local->ConditionNumber*local->ConditionNumber;
        Vec3<double> Face_Area_Vec;
        int k;
        double rinv = 1.0 / (MIN_REAL_NUMBER + kernel->r);

        double Vi_inv_corr_unused, Vj_inv_corr_unused;
        compute_finitevol_faces(*local, CellP[j], *kernel, rinv, r2, V_i, V_j,
                                Particle_Size_i, Particle_Size_j, cnumcrit2,
                                Face_Area_Vec, Face_Area_Norm,
                                Vi_inv_corr_unused, Vj_inv_corr_unused);

        for(k=0;k<3;k++)
        {
            out->FaceDotB += constrained_facedotb_delta(k, local, &CellP[j], &P[j], kernel, Face_Area_Vec[k]);
        }

#ifdef MHD_MODIFIED_GRADIENT
        {
            /* the MG shift (c_j-c_i) kappa A of both face states changes (B_R+B_L).A by 2 (c_j-c_i) kappa |A|^2 */
            double mg_kappa = mg_face_shift_factor(r2, local->GQuant.B.norm_sq(), CellP[j].Bfield().norm_sq(), All.MG_RelativeFieldInvMeanB2);
            double mg_delta = 2.0 * mg_kappa * mg_face_coefficient_difference(local->MG_cgcoeff, local->MG_piece_token, local->MG_envelope,
                                                                         CellP[j].MG_cgcoeff, CellP[j].MG_piece_token, CellP[j].MG_envelope,
                                                                         mg_kappa, Face_Area_Vec.norm_sq(), All.Flag_SkipMGSolve) * Face_Area_Vec.norm_sq();
            out->FaceDotB += mg_delta;
        }
#endif

#ifdef MHD_CONSTRAINED_GRADIENT_MIDPOINT
        {
            /* mid-point phi-gradient fit, as in the main pass. No MINMAX (min/max unused on iter>0). */
            double phigrad_delta[3] = {0,0,0};
            constrained_phigrad(local, &CellP[j], &P[j], kernel, sph_gradients_flag_i,
                                phigrad_delta, nullptr, nullptr);
            for(int kk=0;kk<3;kk++) {out->PhiGrad[kk] += phigrad_delta[kk];}
        }
#endif
    }
}
#endif /* MHD_CONSTRAINED_GRADIENT */


#ifdef TRANSPORT_SUBCYCLE_REFRESHES_GRADIENTS
/* Per-neighbor-pair accumulation for the transported-fields-only gradient pass of the transport
   sub-steps: the same pair geometry, weights and transported-field differences as
   gradient_accumulate_neighbor, so its sums equal that function's on the same state. 'local' holds
   the searching cell's transported fields, pos_i its position. */
KOKKOS_INLINE_FUNCTION
void gradient_accumulate_neighbor_transport(const struct Quantities_for_Transport_Gradients &local, const Vec3<MyDouble> &pos_i,
                                            struct GasGraddata_out_transport_ *out, struct kernel_GasGrad *kernel, int j,
                                            int sph_gradients_flag_i, double V_i, double hinv, double hinv3, double hinv4,
                                            int kernel_mode_i, struct particle_data *P, struct gas_cell_data *CellP)
{
    double r2, h_j;
    if(!gradient_pair_separation(pos_i, kernel, j, P, CellP, &r2, &h_j)) return;
#ifndef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
    /* Without slope-limiter extrema, only i's own kernel (r < h_i) contributes:
     * short-circuit before sqrt(r2) and kernel_main. */
    if(r2 >= kernel->h_i * kernel->h_i) return;
#endif
    if(!gradient_pair_kernels<false>(kernel, r2, h_j, hinv, hinv3, hinv4, kernel_mode_i)) return;
    struct gradient_transport_differences d;
#ifdef GRADIENT_TRANSPORT_FIELDS_SLOPE_LIMITED
    /* the limiter reads the extrema over both kernels, as in the main pass */
    if(kernel->r > out->MaxDistance) {out->MaxDistance = kernel->r;}
    gradient_transport_pair_differences<true>(local, V_i, j, P, CellP, out->Minima, out->Maxima, d);
    if(kernel->r >= kernel->h_i) return;
#else
    struct Quantities_for_Transport_Gradients no_extrema;
    gradient_transport_pair_differences<false>(local, V_i, j, P, CellP, no_extrema, no_extrema, d);
#endif
    double wk_for_grad = gradient_pair_weight(kernel, sph_gradients_flag_i, P[j].Mass);
    for(int k=0;k<3;k++) {gradient_transport_pair_accumulate(out->Gradients[k], -wk_for_grad * kernel->dp[k], d);}
}
#endif

/* ============================================================================
 * Device-callable gradient construction and slope-limiting helpers (SSOT
 * shared by host gradients_loop.cc wrappers and GPU gradient-finalize kernels).
 * ========================================================================== */
struct gradient_slope_limiter_settings {
    double a_limiter, h_lim, stol, stol_diffusion, d_max;
};

static KOKKOS_INLINE_FUNCTION struct gradient_slope_limiter_settings
gradient_slope_limiter_settings_for_vals(double kernel_radius, double condition_number, double max_distance)
{
    struct gradient_slope_limiter_settings s;
    s.stol = 0.0;
    s.stol_diffusion = 0.1;
    s.d_max = DMAX(kernel_radius, max_distance);
    s.h_lim = s.d_max;
    s.a_limiter = 0.25;
    if(condition_number > 100) {
        s.a_limiter = DMIN(0.5, 0.25 + 0.25 * (condition_number - 100) / 100);
    }
#if defined(SELFGRAVITY_OFF) && (!defined(MAGNETIC) && !defined(GALSF))
    s.h_lim = kernel_radius; s.stol = 0.1;
#endif
#if (SLOPE_LIMITER_TOLERANCE == 2)
    s.h_lim = kernel_radius; s.a_limiter *= 0.5; s.stol = 0.125;
#endif
#if (SLOPE_LIMITER_TOLERANCE == 0)
    s.a_limiter *= 2.0; s.stol = 0.0;
#endif
    return s;
}

template <typename T>
static KOKKOS_INLINE_FUNCTION void
local_slopelimiter_3_impl(T grad[3], double valmax, double valmin, double alim, double h,
                          double shoot_tol, int pos_preserve, double d_max, double val_cen)
{
    double d_abs = (double)grad[0] * (double)grad[0]
                 + (double)grad[1] * (double)grad[1]
                 + (double)grad[2] * (double)grad[2];
    if(d_abs > 0) {
        d_abs = sqrt(d_abs);
        double cfac = 1.0 / (alim * h * d_abs);
        double fabs_max = fabs(valmax), fabs_min = fabs(valmin);
        double abs_max = fabs_max, abs_min = fabs_min;
        if(abs_max < abs_min) { abs_max = fabs_min; abs_min = fabs_max; }
        double f_corr_overshoot = DMIN(abs_min + shoot_tol * abs_max, abs_max);
        cfac *= f_corr_overshoot;
        if(pos_preserve == 1) {
#ifdef GENERAL_RELATIVITY
            d_max *= SLOPE_LIMITER_POSITIVITY_RANGE_FAC;
#endif
            double fmin = DMIN(val_cen, DMAX(0.0, DMAX(MIN_REAL_NUMBER * val_cen,
                                                       DMIN(0.5 * (val_cen + valmin),
                                                            val_cen - f_corr_overshoot))));
            cfac = DMIN(((val_cen - fmin) / d_max) / d_abs, cfac);
        }
        if(cfac < 1.0) {
            grad[0] = (T)((double)grad[0] * cfac);
            grad[1] = (T)((double)grad[1] * cfac);
            grad[2] = (T)((double)grad[2] * cfac);
        }
    }
}

template <typename T>
static KOKKOS_INLINE_FUNCTION void
local_slopelimiter_impl(Vec3<T>& g, double valmax, double valmin, double alim, double h,
                        double shoot_tol, int pos_preserve, double d_max, double val_cen)
{
    local_slopelimiter_3_impl(&g[0], valmax, valmin, alim, h, shoot_tol, pos_preserve, d_max, val_cen);
}

template <typename T>
static KOKKOS_INLINE_FUNCTION void
construct_gradient_impl(Vec3<T>& grad, double condition_number, double density,
                        double drkern_ngb_factor, const SymmetricTensor2<MyDouble>& nv_t)
{
    if(SHOULD_I_USE_SPH_GRADIENTS(condition_number)) {
        if(density > 0) { grad *= (T)(drkern_ngb_factor / density); }
    } else {
        Vec3<MyDouble> v{(MyDouble)grad[0], (MyDouble)grad[1], (MyDouble)grad[2]};
        v = nv_t.matvec(v);
        grad[0] = (T)v[0];
        grad[1] = (T)v[1];
        grad[2] = (T)v[2];
    }
}

static KOKKOS_INLINE_FUNCTION void
construct_gradient_3_impl(MyFloat grad[3], double condition_number, double density,
                          double drkern_ngb_factor, const SymmetricTensor2<MyDouble>& nv_t)
{
    Vec3<MyDouble> v{(MyDouble)grad[0], (MyDouble)grad[1], (MyDouble)grad[2]};
    construct_gradient_impl(v, condition_number, density, drkern_ngb_factor, nv_t);
    grad[0] = (MyFloat)v[0];
    grad[1] = (MyFloat)v[1];
    grad[2] = (MyFloat)v[2];
}

#ifdef MHD_CONSTRAINED_GRADIENT
/* Single-source-of-truth per-cell MHD constrained-gradient correction and midpoint Phi
 * gradient step, shared by the host and GPU paths in gradients_loop.cc. */
template <class Passer>
static KOKKOS_INLINE_FUNCTION void
gradient_mhd_cg_apply_cell_impl(double mass_i, double h_i, double drk_i, double psize,
                                double rho_i, double P_i, double cnum_i,
                                const SymmetricTensor2<MyDouble>& nv_t_i,
                                const Vec3<MyDouble>& BPred_i, double divB_i,
                                const Vec3<MyFloat>& Face_Area_i,
                                const Passer& pass,
                                Mat3<MyDouble>& gB_out,
                                Vec3<MyDouble>& gPhi_out,
                                int& flag_cg_out)
{
    int flag_cg = 1;
    Mat3<MyDouble> gB;
    for(int k = 0; k < 3; k++) {
        for(int k1 = 0; k1 < 3; k1++) { gB[k][k1] = pass.BGrad[k][k1]; }
    }
    for(int k = 0; k < 3; k++) { construct_gradient_impl(gB[k], cnum_i, rho_i, drk_i, nv_t_i); }

    const double v_tmp = mass_i / rho_i;
    const double tmp_d = sqrt(1.0e-37 + (2. * All.cf_atime * P_i * v_tmp * v_tmp) + BPred_i.norm_sq());
    const double tmp   = 3.0e3 * fabs(divB_i) * h_i / tmp_d;
    const double alim  = 1. + DMIN(1., tmp * tmp);
    const Vec3<double> Bfield_i = (mass_i > 0) ? (BPred_i * (rho_i / mass_i)) : Vec3<double>{};
#if (MHD_CONSTRAINED_GRADIENT <= 1)
    {
        double dbmax = 0, dbgrad = 0;
        const double dh = 0.25 * h_i;
        for(int k = 0; k < 3; k++) {
            const double b0 = Bfield_i[k];
            const double dd = 2. * fabs(b0) * DMIN(fabs(pass.Minima.B[k]), fabs(pass.Maxima.B[k]));
            dbmax = DMIN(fabs(dbmax + dd), fabs(dbmax - dd));
            for(int k1 = 0; k1 < 3; k1++) {
                dbgrad += 2. * dh * fabs(b0 * gB[k][k1]);
            }
        }
        dbmax = (dbgrad > 0) ? dbmax / dbgrad : MAX_REAL_NUMBER; /* no field-gradient term (e.g. B=0): only the ordinary slope limit below applies */
        for(int k1 = 0; k1 < 3; k1++) {
            const double d_abs = gB[k1].norm_sq();
            if(d_abs > 0) {
                double cfac = 1.0 / (0.25 * h_i * sqrt(d_abs));
                cfac *= DMIN(fabs(pass.Maxima.B[k1]), fabs(pass.Minima.B[k1]));
                const double c_eff = DMIN(cfac, DMAX(cfac / alim, dbmax));
                if(c_eff < 1.0) { gB[k1] *= c_eff; }
            } else {
                gB[k1] = {};
            }
        }
    }
#endif
    /* Particle area closure check */
    double area = fabs(Face_Area_i[0]) + fabs(Face_Area_i[1]) + fabs(Face_Area_i[2]);
    area /= Get_Particle_Expected_Area(h_i);
    if(area > 0.5)                          { flag_cg = 0; }
    if(cnum_i > 1000.)                      { flag_cg = 0; }
    if(SHOULD_I_USE_SPH_GRADIENTS(cnum_i))  { flag_cg = 0; }

    if(flag_cg == 1) {
        int do_cg_correction = 1;
#ifdef MHD_MODIFIED_GRADIENT
        do_cg_correction = All.Flag_SkipMGSolve;
#endif
        if(do_cg_correction) {
            double GB0[3][3];
            double fsum = 0.0, dmag = 0.0;
            for(int k = 0; k < 3; k++) {
                const double glm = Bfield_i[k] / psize;
                dmag += glm * glm;
                for(int k1 = 0; k1 < 3; k1++) {
                    GB0[k][k1] = gB[k][k1];
                    dmag += GB0[k][k1] * GB0[k][k1];
                    fsum += pass.FaceCrossX[k][k1] * pass.FaceCrossX[k][k1];
                }
            }
            if((fsum <= 0) || (dmag <= 0)) {
                flag_cg = 0;
            } else {
                dmag = 2.0 * sqrt(dmag);
                fsum = -1.0 / fsum;
                for(int j_gloop = 0; j_gloop < 5; j_gloop++) {
                    double asum = pass.FaceDotB;
                    for(int k = 0; k < 3; k++) {
                        for(int k1 = 0; k1 < 3; k1++) {
                            asum += gB[k][k1] * pass.FaceCrossX[k][k1];
                        }
                    }
                    const double prefac = 1.0 * asum * fsum;
                    double ecorr[3][3];
                    double cmag = 0.0;
                    for(int k = 0; k < 3; k++) {
                        for(int k1 = 0; k1 < 3; k1++) {
                            ecorr[k][k1] = prefac * pass.FaceCrossX[k][k1];
                            const double glm = (gB[k][k1] + ecorr[k][k1]) - GB0[k][k1];
                            cmag += glm * glm;
                        }
                    }
                    cmag = sqrt(cmag);
                    double nnorm = 1.0;
                    if(cmag > dmag) { nnorm *= dmag / cmag; }
                    for(int k = 0; k < 3; k++) {
                        for(int k1 = 0; k1 < 3; k1++) {
                            gB[k][k1] = GB0[k][k1] + nnorm * (gB[k][k1] + ecorr[k][k1] - GB0[k][k1]);
                        }
#if (MHD_CONSTRAINED_GRADIENT <= 1)
                        local_slopelimiter_impl(gB[k], pass.Maxima.B[k], pass.Minima.B[k],
                                                0.25, h_i, 0.25, 0, 0, 0);
#endif
                    }
                }
            }
        }
    }

    flag_cg_out = flag_cg;
    gB_out = gB;
#ifdef MHD_CONSTRAINED_GRADIENT_MIDPOINT
    {
        Vec3<MyDouble> gPhi = pass.PhiGrad;
        double a_limiter = 0.25;
        if(cnum_i > 100) { a_limiter = DMIN(0.5, 0.25 + 0.25 * (cnum_i - 100) / 100); }
        construct_gradient_impl(gPhi, cnum_i, rho_i, drk_i, nv_t_i);
        local_slopelimiter_impl(gPhi, pass.Maxima.Phi, pass.Minima.Phi, a_limiter, h_i, 0.0, 0, 0, 0);
        gPhi_out = gPhi;
    }
#else
    (void)gPhi_out;
#endif
    (void)alim;
}
#endif /* MHD_CONSTRAINED_GRADIENT */

/* Single-source-of-truth construction of core hydro/MHD/metal gradients from raw accumulators. */
template <class GradStruct>
static KOKKOS_INLINE_FUNCTION void
gradient_construct_core_grads_impl(GradStruct& G, double cnum_i, double rho_i,
                                   double drk_i, const SymmetricTensor2<MyDouble>& nv_t_i)
{
    construct_gradient_impl(G.Density, cnum_i, rho_i, drk_i, nv_t_i);
    construct_gradient_impl(G.Pressure, cnum_i, rho_i, drk_i, nv_t_i);
    for(int k = 0; k < 3; k++) { construct_gradient_impl(G.Velocity[k], cnum_i, rho_i, drk_i, nv_t_i); }
#ifdef DOGRAD_INTERNAL_ENERGY
    construct_gradient_impl(G.InternalEnergy, cnum_i, rho_i, drk_i, nv_t_i);
#endif
#ifdef DOGRAD_SOUNDSPEED
    construct_gradient_impl(G.SoundSpeed, cnum_i, rho_i, drk_i, nv_t_i);
#endif
#ifdef MAGNETIC
#ifndef MHD_CONSTRAINED_GRADIENT
    for(int k = 0; k < 3; k++) { construct_gradient_impl(G.B[k], cnum_i, rho_i, drk_i, nv_t_i); }
#endif
#if defined(DIVBCLEANING_DEDNER) && !defined(MHD_CONSTRAINED_GRADIENT_MIDPOINT)
    construct_gradient_impl(G.Phi, cnum_i, rho_i, drk_i, nv_t_i);
#endif
#endif
#if defined(TURB_DIFF_METALS) && !defined(TURB_DIFF_METALS_LOWORDER)
    for(int k = 0; k < NUM_METAL_SPECIES; k++) { construct_gradient_impl(G.Metallicity[k], cnum_i, rho_i, drk_i, nv_t_i); }
#endif
}

#if defined(ADAPTIVE_GRAVSOFT_FORGAS) || (ADAPTIVE_GRAVSOFT_FORALL & 1)
static KOKKOS_INLINE_FUNCTION void
gradient_finalize_ags_zeta_impl(MyFloat& ags_z, double numngb_i, double h_i, double mass_i, double drk_i)
{
    const double ngb_eff = pow(numngb_i, NUMDIMS);
    int softening_is_free = (h_i > All.ForceSoftening[0]);
#if defined(ADAPTIVE_GRAVSOFT_FORGAS) && defined(ADAPTIVE_GRAVSOFT_MAX_SOFT_HARD_LIMIT)
    if(h_i >= ADAPTIVE_GRAVSOFT_MAX_SOFT_HARD_LIMIT / All.cf_atime) { softening_is_free = 0; }
#endif
    if((fabs(ngb_eff - All.DesNumNgb) / All.DesNumNgb < 0.05)
       && (h_i > 1.001 * All.MinKernelRadius)
       && (h_i < 0.999 * All.MaxKernelRadius) && softening_is_free) {
        const double ndenNGB = ngb_eff / (VOLUME_NORM_COEFF_FOR_NDIMS * pow(h_i, NUMDIMS));
        ags_z *= mass_i * h_i / (NUMDIMS * ndenNGB) * drk_i;
    } else {
        ags_z = 0;
    }
}
#endif

/* Single-source-of-truth core hydro/MHD/metal slope limiters shared by host and GPU finalize. */
template <class GradStruct, class Passer, class MetalArr>
static KOKKOS_INLINE_FUNCTION void
gradient_apply_core_slopelimiters_impl(GradStruct& G, const Passer& pass,
                                       const struct gradient_slope_limiter_settings& limiter,
                                       double mass_i, double rho_i, double P_i,
                                       double u_pred_i, double cs_eff_i, double h_i,
                                       double divB_i, const Vec3<MyDouble>& BPred_i,
                                       const MetalArr& metals_i)
{
    const double stol = limiter.stol, stol_diffusion = limiter.stol_diffusion;
    const double h_lim = limiter.h_lim, d_max = limiter.d_max, a_limiter = limiter.a_limiter;
    double stol_tmp = stol;
    (void)stol_diffusion; (void)stol_tmp; (void)mass_i; (void)u_pred_i; (void)cs_eff_i; (void)h_i;
    (void)divB_i; (void)BPred_i; (void)metals_i;

    local_slopelimiter_impl(G.Density, pass.Maxima.Density, pass.Minima.Density,
                            a_limiter, h_lim, 0.0, 1, d_max, rho_i);
    int pressure_is_positive_definite = 1;
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)
    pressure_is_positive_definite = 0;
#endif
    local_slopelimiter_impl(G.Pressure, pass.Maxima.Pressure, pass.Minima.Pressure,
                            a_limiter, h_lim, stol, pressure_is_positive_definite, d_max, P_i);
    stol_tmp = stol;
#if defined(VISCOSITY)
    stol_tmp = DMAX(stol, stol_diffusion);
#endif
    for(int k1 = 0; k1 < 3; k1++) {
        local_slopelimiter_impl(G.Velocity[k1], pass.Maxima.Velocity[k1], pass.Minima.Velocity[k1],
                                a_limiter, h_lim, stol_tmp, 0, 0, 0);
    }
#ifdef DOGRAD_INTERNAL_ENERGY
    stol_tmp = stol;
#if defined(CONDUCTION)
    stol_tmp = DMAX(stol, stol_diffusion);
#endif
    local_slopelimiter_impl(G.InternalEnergy, pass.Maxima.InternalEnergy, pass.Minima.InternalEnergy,
                            a_limiter, h_lim, stol_tmp, 1, d_max, u_pred_i);
#endif
#ifdef DOGRAD_SOUNDSPEED
    local_slopelimiter_impl(G.SoundSpeed, pass.Maxima.SoundSpeed, pass.Minima.SoundSpeed,
                            a_limiter, h_lim, stol, 1, d_max, cs_eff_i);
#endif
#if defined(TURB_DIFF_METALS) && !defined(TURB_DIFF_METALS_LOWORDER)
    for(int k1 = 0; k1 < NUM_METAL_SPECIES; k1++) {
        local_slopelimiter_impl(G.Metallicity[k1], pass.Maxima.Metallicity[k1], pass.Minima.Metallicity[k1],
                                a_limiter, h_lim, DMAX(stol, stol_diffusion), 1, d_max, (double)metals_i[k1]);
    }
#endif
#ifdef MAGNETIC
#ifndef MHD_CONSTRAINED_GRADIENT
    {
        const double v_tmp = mass_i / rho_i;
        const double tmp_d = sqrt(1.0e-37 + (2. * All.cf_atime * P_i * v_tmp * v_tmp) + BPred_i.norm_sq());
        const double q = fabs(divB_i) * h_i / tmp_d;
        double alim2 = a_limiter * (1. + q * q);
        if(alim2 > 0.5) { alim2 = 0.5; }
        stol_tmp = stol;
#ifdef MHD_NON_IDEAL
        stol_tmp = DMAX(stol, stol_diffusion);
#endif
        for(int k1 = 0; k1 < 3; k1++) {
            local_slopelimiter_impl(G.B[k1], pass.Maxima.B[k1], pass.Minima.B[k1],
                                    alim2, h_lim, stol_tmp, 0, 0, 0);
        }
    }
#endif
#if defined(DIVBCLEANING_DEDNER) && !defined(MHD_CONSTRAINED_GRADIENT_MIDPOINT)
    local_slopelimiter_impl(G.Phi, pass.Maxima.Phi, pass.Minima.Phi,
                            a_limiter, h_lim, stol, 0, 0, 0);
#endif
#endif
}

/* Single-source-of-truth transport gradient construction (CR + RT). */
template <class GradStruct, class Passer>
static KOKKOS_INLINE_FUNCTION void
gradient_transport_construct_grads_impl(GradStruct& G, Passer& pass,
                                        double cnum_i, double rho_i, double drk_i,
                                        const SymmetricTensor2<MyDouble>& nv_t_i)
{
#ifdef COSMIC_RAY_FLUID
    for(int k = 0; k < N_CR_PARTICLE_BINS; k++) { construct_gradient_impl(G.CosmicRayPressure[k], cnum_i, rho_i, drk_i, nv_t_i); }
#endif
#ifdef RT_COMPGRAD_EDDINGTON_TENSOR
    for(int k = 0; k < N_RT_FREQ_BINS; k++) { construct_gradient_impl(pass.Gradients_Rad_E_gamma[k], cnum_i, rho_i, drk_i, nv_t_i); }
#if defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX)
    for(int k_f = 0; k_f < N_RT_FREQ_BINS; k_f++) {
        for(int k_d = 0; k_d < 3; k_d++) { construct_gradient_3_impl(G.Rad_Flux_Grad[k_f][k_d], cnum_i, rho_i, drk_i, nv_t_i); }
    }
#endif
#endif
    (void)G; (void)pass; (void)cnum_i; (void)rho_i; (void)drk_i; (void)nv_t_i;
}

/* Single-source-of-truth RT flux-limiter, Eddington-tensor gradient, and radiation slope-limiter
 * finalization (called after Rad_Kappa has been updated). Shared by host and GPU finalize. */
template <class GradStruct, class Passer, class RadEArr, class RadFluxArr, class ETArr, class KappaArr, class FluxLimArr>
static KOKKOS_INLINE_FUNCTION void
gradient_transport_finalize_rt_impl(GradStruct& G, Passer& pass,
                                    const struct gradient_slope_limiter_settings& limiter,
                                    double mass_i, double rho_i, double psize,
                                    const RadEArr& rad_e_pred,
                                    const RadFluxArr& rad_flux_pred,
                                    const ETArr& et_arr,
                                    const KappaArr& rad_kappa,
                                    FluxLimArr& rad_flux_lim)
{
#ifdef RADTRANSFER
    for(int k_freq = 0; k_freq < N_RT_FREQ_BINS; k_freq++) {
#if defined(RT_FLUXLIMITER) && defined(RT_COMPGRAD_EDDINGTON_TENSOR)
        double lambda = 1.0;
        const double e_pred = (double)rad_e_pred[k_freq];
        if(e_pred > 0) {
            double R_ET = G.Rad_E_gamma_ET[k_freq].norm()
                          / (MIN_REAL_NUMBER + e_pred * rho_i / (MIN_REAL_NUMBER + mass_i));
            R_ET = 3. * DMAX(R_ET, 1.e-6 / psize)
                    / (1.e-55 + All.cf_atime * (double)rad_kappa[k_freq] * (rho_i * All.cf_a3inv));
            lambda = DMIN(1., DMAX(3. * (2. + R_ET) / (6. + 3. * R_ET + R_ET * R_ET), MIN_REAL_NUMBER));
#ifdef RT_OTVET
            double chi = DMAX(1. / 3., DMIN(1., (3. + 4. * lambda * lambda)
                          / (5. + 2. * sqrt(4. - 3. * lambda * lambda))));
            double chifac_iso = 3. * (1. - chi) / 2., chifac_ot = (3. * chi - 1.) / 2.;
            G.Rad_E_gamma_ET[k_freq] =
                chifac_ot * G.Rad_E_gamma_ET[k_freq]
              + (chifac_iso / 3.) * pass.Gradients_Rad_E_gamma[k_freq];
#endif
        }
        rad_flux_lim[k_freq] = lambda;
#endif
#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && !defined(RT_OTVET)
        {
            Vec3<MyDouble> g{pass.Gradients_Rad_E_gamma[k_freq][0],
                             pass.Gradients_Rad_E_gamma[k_freq][1],
                             pass.Gradients_Rad_E_gamma[k_freq][2]};
            G.Rad_E_gamma_ET[k_freq] = et_arr[k_freq].matvec(g);
        }
#endif
    }
#endif /* RADTRANSFER */

#if defined(RT_COMPGRAD_EDDINGTON_TENSOR) && !defined(RT_EVOLVE_FLUX)
    for(int k1 = 0; k1 < N_RT_FREQ_BINS; k1++) {
        const double val_cen_rt = (double)rad_e_pred[k1] * rho_i / mass_i;
        local_slopelimiter_impl(G.Rad_E_gamma_ET[k1], pass.Maxima.Rad_E_gamma[k1], pass.Minima.Rad_E_gamma[k1],
                                limiter.a_limiter, limiter.h_lim, limiter.stol, 1, limiter.d_max, val_cen_rt);
        local_slopelimiter_impl(pass.Gradients_Rad_E_gamma[k1], pass.Maxima.Rad_E_gamma[k1], pass.Minima.Rad_E_gamma[k1],
                                limiter.a_limiter, limiter.h_lim, DMAX(limiter.stol, limiter.stol_diffusion), 1, limiter.d_max, val_cen_rt);
    }
#endif
#if defined(RT_M1_SECONDORDER) && defined(RT_EVOLVE_FLUX)
    {
        const double V_i_inv_rt = rho_i / mass_i;
        for(int k1 = 0; k1 < N_RT_FREQ_BINS; k1++) {
            const double val_cen_e = (double)rad_e_pred[k1] * V_i_inv_rt;
            local_slopelimiter_impl(pass.Gradients_Rad_E_gamma[k1], pass.Maxima.Rad_E_gamma[k1], pass.Minima.Rad_E_gamma[k1],
                                    limiter.a_limiter, limiter.h_lim, limiter.stol, 1, limiter.d_max, val_cen_e);
            for(int k = 0; k < 3; k++) { G.Rad_E_gamma_Grad[k1][k] = pass.Gradients_Rad_E_gamma[k1][k]; }
            for(int k_d = 0; k_d < 3; k_d++) {
                const double val_cen_f = (double)rad_flux_pred[k1][k_d] * V_i_inv_rt;
                local_slopelimiter_3_impl(G.Rad_Flux_Grad[k1][k_d], pass.Maxima.Rad_Flux[k1][k_d], pass.Minima.Rad_Flux[k1][k_d],
                                          limiter.a_limiter, limiter.h_lim, limiter.stol, 0, limiter.d_max, val_cen_f);
            }
        }
    }
#endif
    (void)G; (void)pass; (void)limiter; (void)mass_i; (void)rho_i; (void)psize;
    (void)rad_e_pred; (void)rad_flux_pred; (void)et_arr; (void)rad_kappa; (void)rad_flux_lim;
}


#endif /* GRADIENT_FUNCTIONS_H */
