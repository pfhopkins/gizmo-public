/* --------------------------------------------------------------------------------- */
/* this is the sub-routine where we actually extrapolate quantities to the faces 
    and set up, then solve the pair-wise Riemann problem for the method */
/*
 * This file was written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */
/* --------------------------------------------------------------------------------- */
{
    double s_star_ij,s_i,s_j,dummy_pressure,distance_from_i[3],distance_from_j[3],leak_vs_tol=0; Vec3<double> v_frame;
#if !(defined(HYDRO_KERNEL_SURFACE_VOLCORR) || defined(EOS_ELASTIC))
    leak_vs_tol = 0.5 * (local.FaceClosureError+CellP[j].FaceClosureError);
#endif
    dummy_pressure=face_area_dot_vel=face_vel_i=face_vel_j=Face_Area_Norm=0;
    double Pressure_i = local.Pressure, Pressure_j = CellP[j].Pressure;
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)
    if((Pressure_i<0)||(Pressure_j<0)) /* negative pressures are allowed, but dealt with below by a constant shift and re-shift, which should be invariant for HLLC with the MFM method */
    {
        dummy_pressure = -DMIN(Pressure_i,Pressure_j);
        Pressure_i += dummy_pressure; Pressure_j += dummy_pressure;
        dummy_pressure *= 1. - tensile_correction_factor; /* we still need to include an effective stress for large negative pressures when elements are too close, to prevent tensile instability */
    }
#endif
#ifdef COSMIC_RAY_FLUID
    for(k=0;k<N_CR_PARTICLE_BINS;k++)
    {
        Fluxes.CosmicRayPressure[k] = 0;
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
        Fluxes.CosmicRayAlfvenEnergy[k][0] = Fluxes.CosmicRayAlfvenEnergy[k][1] = 0;
#endif
    }
#endif
    
    /* --------------------------------------------------------------------------------- */
    /* define volume elements and interface position */
    /* --------------------------------------------------------------------------------- */
    V_j = P[j].Mass / CellP[j].Density;
    s_star_ij = 0;
    //
#if !defined(MHD_CONSTRAINED_GRADIENT)
     //s_star_ij = 0.5 * kernel.r * (P[j].KernelRadius - local.KernelRadius) / (local.KernelRadius + P[j].KernelRadius); // old test, doesn't account for KernelRadius changing for condition number reasons
     //s_star_ij = 0.5 * kernel.r * (local.Density - CellP[j].Density) / (local.Density + CellP[j].Density); // frame with zero mass flux in a first-order reconstruction //
#endif
    //
    /* ------------------------------------------------------------------------------------------------------------------- */
    /* now we're ready to compute the volume integral of the fluxes (or equivalently an 'effective area'/face orientation) */
    /* ------------------------------------------------------------------------------------------------------------------- */
#include "compute_finitevol_faces.h" /* insert code block for computing Face_Area_Vec, Face_Area_Norm, etc. */

    if(Face_Area_Norm == 0)
    {
        memset(&Fluxes, 0, sizeof(struct Conserved_var_Riemann));
#ifdef DIVBCLEANING_DEDNER
        Riemann_out.phi_normal_mean=Riemann_out.phi_normal_db=0;
#endif
    } else {
        if((Face_Area_Norm<=0)||(isnan(Face_Area_Norm))) {PRINT_WARNING("PANIC! Face_Area_Norm=%g Mij=%g/%g wk_ij=%g/%g Vij=%g/%g dx/dy/dz=%g/%g/%g NVT=%g/%g/%g NVT_j=%g/%g/%g \n",Face_Area_Norm,local.Mass,P[j].Mass,kernel.wk_i,kernel.wk_j,V_i,V_j,kernel.dp[0],kernel.dp[1],kernel.dp[2],local.NV_T[0][0],local.NV_T[0][1],local.NV_T[0][2],CellP[j].NV_T[0][0],CellP[j].NV_T[0][1],CellP[j].NV_T[0][2]); fflush(stdout);}
        Vec3<double> n_unit = Face_Area_Vec / Face_Area_Norm; /* define useful unit vector for below */

        /* --------------------------------------------------------------------------------- */
        /* extrapolate the conserved quantities to the interaction face between the particles */
        /* first we define some useful variables for the extrapolation */
        /* --------------------------------------------------------------------------------- */
        s_i =  0.5 * kernel.r;
        s_j = -0.5 * kernel.r;
        s_i = s_star_ij - s_i; /* projection element for gradients */
        s_j = s_star_ij - s_j;
        distance_from_i[0]=kernel.dp[0]*rinv; distance_from_i[1]=kernel.dp[1]*rinv; distance_from_i[2]=kernel.dp[2]*rinv;
        for(k=0;k<3;k++) {distance_from_j[k] = distance_from_i[k] * s_j; distance_from_i[k] *= s_i;}
        v_frame = rinv * (-s_i*VelPred_j + s_j*local.Vel); // allows for face to be off-center (to second-order)
#if defined(HYDRO_MESHLESS_FINITE_VOLUME)
        v_frame = rinv * (-s_i*ParticleVel_j + s_j*local.ParticleVel);
#endif
        /* (note that in the above, the s_i/s_j terms are crossed with the opposing velocity terms: this is because the face is closer to the
         particle with the smaller smoothing length; so it's values are slightly up-weighted */
        
        /* we need the face velocities, dotted into the face vector, for correction back to the lab frame */
        face_vel_i += dot(local.Vel, n_unit); face_vel_j += dot(VelPred_j, n_unit);
        face_vel_i /= All.cf_atime; face_vel_j /= All.cf_atime;
        face_area_dot_vel = rinv*(-s_i*face_vel_j + s_j*face_vel_i);
        
        /* also will need approach velocities to determine maximum upwind pressure */
        double v2_approach = 0;
        double vdotr2_phys = kernel.vdotr2;
        if(All.ComovingIntegrationOn) {vdotr2_phys -= All.cf_hubble_a2 * r2;}
        vdotr2_phys *= 1/(kernel.r * All.cf_atime);
        if(vdotr2_phys < 0) {v2_approach = vdotr2_phys*vdotr2_phys;}
        double vdotf2_phys = face_vel_i - face_vel_j; // need to be careful of sign here //
        if(vdotf2_phys < 0) {v2_approach = DMAX( v2_approach , vdotf2_phys*vdotf2_phys );}
        
        
        /* now we do the reconstruction (second-order reconstruction at the face) */
        int recon_mode = 1; // default to 'normal' reconstruction: some special physics will set this to zero for low-order reconstructions
#if defined(GALSF) || defined(COOLING)
        if(fabs(vdotr2_phys)*UNIT_VEL_IN_KMS > 1000.) {recon_mode = 0;} // particle approach/recession velocity > 1000 km/s: be extra careful here!
#endif
        if(leak_vs_tol > 1) {recon_mode = 0;}
        
        double rho_i=local.Density, rho_j=CellP[j].Density, P_i=Pressure_i, P_j=Pressure_j; // initialize for below
#if defined(HYDRO_FACE_VOLUME_RECONSTRUCTION_CORRECTION)
        if(Vi_inv_corr*Vj_inv_corr < 0.999) {recon_mode = 0;} // if this correction is needed, reconstruction is unsafe, must revert to lower-order
        rho_i*=Vi_inv_corr; P_i*=Vi_inv_corr; rho_j*=Vj_inv_corr; P_j*=Vj_inv_corr; // do scalar correction
#endif

        reconstruct_face_states(rho_i, local.Gradients.Density, rho_j, CellP[j].Gradients.Density,
                                distance_from_i, distance_from_j, &Riemann_vec.L.rho, &Riemann_vec.R.rho, recon_mode);
        reconstruct_face_states(P_i, local.Gradients.Pressure, P_j, CellP[j].Gradients.Pressure,
                                distance_from_i, distance_from_j, &Riemann_vec.L.p, &Riemann_vec.R.p, recon_mode);
#ifdef EOS_GENERAL
        reconstruct_face_states(local.InternalEnergyPred, local.Gradients.InternalEnergy, CellP[j].InternalEnergyPred, CellP[j].Gradients.InternalEnergy,
                                distance_from_i, distance_from_j, &Riemann_vec.L.u, &Riemann_vec.R.u, recon_mode);
        reconstruct_face_states(kernel.sound_i, local.Gradients.SoundSpeed, kernel.sound_j, CellP[j].Gradients.SoundSpeed,
                                distance_from_i, distance_from_j, &Riemann_vec.L.cs, &Riemann_vec.R.cs, recon_mode);
#endif
        for(k=0;k<3;k++) /* reconstruct the velocity relative to the face: the limiter keeps a value's sign, and a velocity's sign depends on the frame */
        {
            reconstruct_face_states(local.Vel[k] - v_frame[k], local.Gradients.Velocity[k], VelPred_j[k] - v_frame[k], CellP[j].Gradients.Velocity[k],
                                    distance_from_i, distance_from_j, &Riemann_vec.L.v[k], &Riemann_vec.R.v[k], recon_mode);
        }
#ifdef EOS_ELASTIC
        face_velocity_jump = Riemann_vec.R.v - Riemann_vec.L.v; /* the reconstructed jump (i minus j), before any fallback below resets the states */
#endif
#ifdef MAGNETIC
        int slim_mode = 1;
#ifdef MHD_CONSTRAINED_GRADIENT
        if((local.ConditionNumber < 0) || (CellP[j].FlagForConstrainedGradients == 0)) {slim_mode = 1;} else {slim_mode = -1;}
#endif
        for(k=0;k<3;k++)
        {
            reconstruct_face_states(local.BPred[k], local.Gradients.B[k], BPred_j[k], CellP[j].Gradients.B[k],
                                    distance_from_i, distance_from_j, &Riemann_vec.L.B[k], &Riemann_vec.R.B[k], slim_mode);
        }
#ifdef MHD_MODIFIED_GRADIENT
        /* MG correction (Tu et al. 2026): add c_i * correction to face-reconstructed B.
           The correction only modifies the face-normal component and ensures div(B)=0.
           delta_B'_i[k] = -c_i * 0.25 * dp[k] * (A · dp)  [for the i-side, Riemann_vec.R]
           delta_B'_j[k] = +c_j * 0.25 * dp[k] * (A · dp)  [for the j-side, Riemann_vec.L]
           where dp = kernel.dp = x_i - x_j, A = Face_Area_Vec */
        {
            double A_dot_dp = dot(Face_Area_Vec, kernel.dp);
            double mg_ci = local.MG_cgcoeff;
            double mg_cj = CellP[j].MG_cgcoeff;
            for(k=0;k<3;k++) {
                Riemann_vec.R.B[k] += -mg_ci * 0.25 * kernel.dp[k] * A_dot_dp; /* i-side correction */
                Riemann_vec.L.B[k] +=  mg_cj * 0.25 * kernel.dp[k] * A_dot_dp; /* j-side correction */
            }
        }
#endif
#ifdef DIVBCLEANING_DEDNER
        reconstruct_face_states(local.PhiPred, local.Gradients.Phi, PhiPred_j, CellP[j].Gradients.Phi,
                                distance_from_i, distance_from_j, &Riemann_vec.L.phi, &Riemann_vec.R.phi, 2);
#endif
#endif
        /* estimate maximum upwind pressure */
        double press_i_tot = Pressure_i + local.Density * v2_approach;
        double press_j_tot = Pressure_j + CellP[j].Density * v2_approach;
#ifdef MAGNETIC
        press_i_tot += 0.5 * kernel.b2_i * fac_magnetic_pressure;
        press_j_tot += 0.5 * kernel.b2_j * fac_magnetic_pressure;
#endif
        double press_tot_limiter;
#ifdef MAGNETIC
        press_tot_limiter = 2.0 * 1.1 * All.cf_a3inv * (press_i_tot + press_j_tot);
#else 
        press_tot_limiter = 1.1 * All.cf_a3inv * DMAX( press_i_tot , press_j_tot );
#endif
#if defined(EOS_GENERAL) || defined(HYDRO_MESHLESS_FINITE_VOLUME)
        press_tot_limiter *= 2.0;
#endif
#if (SLOPE_LIMITER_TOLERANCE==2)
        press_tot_limiter *= 100.0; // large number
#endif
        if(recon_mode==0) {press_tot_limiter = DMAX(press_tot_limiter , DMAX(DMAX(Pressure_i,Pressure_j),2.*DMAX(local.Density,CellP[j].Density)*v2_approach));}
#if defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)
        press_tot_limiter = 1.e10*(press_tot_limiter+1.); // it is unclear how this particular limiter behaves for solid-body EOS's, so for now, disable it in these cases
#endif

        
        /* --------------------------------------------------------------------------------- */
        /* Alright! Now we're actually ready to solve the Riemann problem at the particle interface */
        /* --------------------------------------------------------------------------------- */
        Riemann_solver(Riemann_vec, &Riemann_out, n_unit, press_tot_limiter);
        /* before going on, check to make sure we have a valid Riemann solution */
        if((Riemann_out.P_M<0)||(isnan(Riemann_out.P_M))||(Riemann_out.P_M>1.4*press_tot_limiter))
        {
            /* go to a linear reconstruction of P, rho, and v, and re-try */
            Riemann_vec.R.p = Pressure_i; Riemann_vec.L.p = Pressure_j;
            Riemann_vec.R.rho = local.Density; Riemann_vec.L.rho = CellP[j].Density;
            Riemann_vec.R.v = local.Vel - v_frame; Riemann_vec.L.v = VelPred_j - v_frame;
#ifdef MAGNETIC
            Riemann_vec.R.B = local.BPred; Riemann_vec.L.B = BPred_j;
#ifdef DIVBCLEANING_DEDNER
            Riemann_vec.R.phi = local.PhiPred; Riemann_vec.L.phi = PhiPred_j;
#endif
#endif
#ifdef EOS_GENERAL
            Riemann_vec.R.u = local.InternalEnergyPred; Riemann_vec.L.u = CellP[j].InternalEnergyPred;
            Riemann_vec.R.cs = kernel.sound_i; Riemann_vec.L.cs = kernel.sound_j;
#endif
            Riemann_solver(Riemann_vec, &Riemann_out, n_unit, 1.4*press_tot_limiter);
            if((Riemann_out.P_M<0)||(isnan(Riemann_out.P_M)))
            {
                /* ignore any velocity difference between the particles: this should gaurantee we have a positive pressure! */
                Riemann_vec.R.p = Pressure_i; Riemann_vec.L.p = Pressure_j;
                Riemann_vec.R.rho = local.Density; Riemann_vec.L.rho = CellP[j].Density;
                Riemann_vec.R.v = {}; Riemann_vec.L.v = {};
#ifdef MAGNETIC
                Riemann_vec.R.B = local.BPred; Riemann_vec.L.B = BPred_j;
#ifdef DIVBCLEANING_DEDNER
                Riemann_vec.R.phi = local.PhiPred; Riemann_vec.L.phi = PhiPred_j;
#endif
#endif
#ifdef EOS_GENERAL
                Riemann_vec.R.u = local.InternalEnergyPred; Riemann_vec.L.u = CellP[j].InternalEnergyPred;
                Riemann_vec.R.cs = kernel.sound_i; Riemann_vec.L.cs = kernel.sound_j;
#endif
                Riemann_solver(Riemann_vec, &Riemann_out, n_unit, 2.0*press_tot_limiter);
                if((Riemann_out.P_M<0)||(isnan(Riemann_out.P_M)))
                {
#if defined(MAGNETIC) && defined(DIVBCLEANING_DEDNER)
                    printf("Riemann Solver Failed to Find Positive Pressure!: Pmax=%g PL/M/R=%g/%g/%g Mi/j=%g/%g rhoL/R=%g/%g H_ij=%g/%g vL=%g/%g/%g vR=%g/%g/%g n_unit=%g/%g/%g BL=%g/%g/%g BR=%g/%g/%g phiL/R=%g/%g \n",
                           press_tot_limiter,Riemann_vec.L.p,Riemann_out.P_M,Riemann_vec.R.p,local.Mass,P[j].Mass,Riemann_vec.L.rho,Riemann_vec.R.rho,local.KernelRadius,P[j].KernelRadius,
                           local.Vel[0]-v_frame[0],local.Vel[1]-v_frame[1],local.Vel[2]-v_frame[2],
                           VelPred_j[0]-v_frame[0],VelPred_j[1]-v_frame[1],VelPred_j[2]-v_frame[2],
                           n_unit[0],n_unit[1],n_unit[2],
                           Riemann_vec.L.B[0],Riemann_vec.L.B[1],Riemann_vec.L.B[2],
                           Riemann_vec.R.B[0],Riemann_vec.R.B[1],Riemann_vec.R.B[2],
                           Riemann_vec.L.phi,Riemann_vec.R.phi);
#else
                    printf("Riemann Solver Failed to Find Positive Pressure!: Pmax=%g PL/M/R=%g/%g/%g Mi/j=%g/%g rhoL/R=%g/%g vL=%g/%g/%g vR=%g/%g/%g n_unit=%g/%g/%g \n",
                           press_tot_limiter,Riemann_vec.L.p,Riemann_out.P_M,Riemann_vec.R.p,local.Mass,P[j].Mass,Riemann_vec.L.rho,Riemann_vec.R.rho,
                           Riemann_vec.L.v[0],Riemann_vec.L.v[1],Riemann_vec.L.v[2],
                           Riemann_vec.R.v[0],Riemann_vec.R.v[1],Riemann_vec.R.v[2],n_unit[0],n_unit[1],n_unit[2]);
#endif
                    endrun(1234);
                }
            }
        } // closes loop of alternative reconstructions if invalid pressures are found //
#ifdef MAGNETIC
        /* A vacuum-trapped face touching a spawned (jet/wind/ejecta) cell books B_n = 0. Spawned cells are launched
           supersonically into their surroundings, so their faces are often trapped (no fluxes), and a kept B_n is then the
           only coupling across them: at jet launch it amplifies the field around the sink by orders of magnitude, even in a
           run started with B = 0. */
        if(Riemann_out.vacuum_trapped && (Riemann_out.P_M > 0) && (local.IsSpawnedCell || is_spawned_cell(j))) {Riemann_out.B_normal_corrected = 0;}
#endif
        
        /* --------------------------------------------------------------------------------- */
        /* Calculate the fluxes (EQUATION OF MOTION) -- all in physical units -- */
        /* --------------------------------------------------------------------------------- */
        if((Riemann_out.P_M>0)&&(!isnan(Riemann_out.P_M)))
        {
            if(All.ComovingIntegrationOn) {v_frame /= All.cf_atime;} // correct units
#ifdef TURB_DIFF_METALS
            mdot_estimated = Riemann_out.Mdot_estimated * Face_Area_Norm; // needed below
#endif
            if(dummy_pressure != 0) // if we had to shift the pressure zero-point, use this point to correct back to the (allowed) negative pressures //
            {
                Riemann_out.Fluxes.v -= dummy_pressure * n_unit; /* total momentum flux */
                Riemann_out.Fluxes.p -= dummy_pressure * Riemann_out.S_M; // default: total energy flux = v_frame.dot.mom_flux. note this is in the frame here, will correct for frame motion below. //
            }

#if defined(HYDRO_MESHLESS_FINITE_MASS) && defined(GALSF) // for now this is experimental so restricting it to our experiments, but should be merged into all mfm-level code //
            kernel.vsig = 2.*Riemann_out.S_M + DMAX(0,face_vel_j-face_vel_i); /* replace more conservative signal velocity calculation previously with the contact wave speed update here */
            vsig_j = -2.*Riemann_out.S_M + DMAX(0,face_vel_j-face_vel_i); /* the same seen from j: the contact speed flips sign with the face normal, the face-velocity jump does not */
#endif
            
            /* the fluxes have been calculated in the rest frame of the interface: we need to de-boost to the 'simulation frame' which we do following Pakmor et al. 2011 */
            Riemann_out.Fluxes.p += dot(v_frame, Riemann_out.Fluxes.v);
#if defined(HYDRO_MESHLESS_FINITE_VOLUME)
            /* Riemann_out->Fluxes.rho is un-modified */
            Riemann_out.Fluxes.p += 0.5 * v_frame.norm_sq() * Riemann_out.Fluxes.rho;
            Riemann_out.Fluxes.v += v_frame * Riemann_out.Fluxes.rho; /* just boost by frame vel (as we would in non-moving frame) */
#endif
#ifdef MAGNETIC
            Riemann_out.Fluxes.B += -v_frame * Riemann_out.B_normal_corrected; /* v dotted into B along the normal to the face (careful of sign here) */
#endif
            
            /* ok now we can actually apply this to the EOM */
#if defined(HYDRO_MESHLESS_FINITE_VOLUME)
            Fluxes.rho = Face_Area_Norm * Riemann_out.Fluxes.rho;
#endif
            Fluxes.p = Face_Area_Norm * Riemann_out.Fluxes.p; // this is really Dt of --total-- energy, need to subtract KE component for e */
            Fluxes.v = Face_Area_Norm * Riemann_out.Fluxes.v; // momentum flux (need to divide by mass) //
#if defined(COSMIC_RAY_FLUID) && defined(HYDRO_MESHLESS_FINITE_VOLUME)
            /* here we simply assume that if there is mass flux, the cosmic ray fluid is advected -with the mass flux-, taking an
             implicit constant (zeroth-order) reconstruction of the CR energy density at the face (we could reconstruct the CR
             properties at the face, and calculate a more accurate advection term; however at that stage we should actually be
             including them self-consistently in the Riemann problem */
            for(k=0;k<N_CR_PARTICLE_BINS;k++)
            {
                if(Fluxes.rho < 0)
                {
                    Fluxes.CosmicRayPressure[k] = Fluxes.rho * (local.CosmicRayPressure[k]*V_i/((GAMMA_COSMICRAY(k)-1.)*local.Mass)); /* note: CosmicRayPressure and V_i have comoving units, their product has physical units */
                } else {
                    Fluxes.CosmicRayPressure[k] = Fluxes.rho * (CosmicRayPressure_j[k]*V_j/((GAMMA_COSMICRAY(k)-1.)*P[j].Mass));
                }
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
                int kAlf=0; for(kAlf=0;kAlf<2;kAlf++) {if(Fluxes.rho<0) {Fluxes.CosmicRayAlfvenEnergy[k][kAlf]+=local.CosmicRayAlfvenEnergy[k][kAlf]*Fluxes.rho/local.Mass;} else {Fluxes.CosmicRayAlfvenEnergy[k][kAlf]+=CellP[j].CosmicRayAlfvenEnergy[k][kAlf]*Fluxes.rho/local.Mass;}}
#endif
            }
#endif
#ifdef MAGNETIC
            Fluxes.B = Face_Area_Norm * Riemann_out.Fluxes.B; // magnetic flux (B*V) //
            Fluxes.B_normal_corrected = -Riemann_out.B_normal_corrected * Face_Area_Norm;
#if defined(DIVBCLEANING_DEDNER) && defined(HYDRO_MESHLESS_FINITE_VOLUME)
            //Fluxes.phi = Riemann_out.Fluxes.phi * Face_Area_Norm; // after testing, we now prefer the mass-based fluxes, now //
            if(Fluxes.rho < 0)
            {
                Fluxes.phi = Fluxes.rho * Riemann_vec.R.phi;
            } else {
                Fluxes.phi = Fluxes.rho * Riemann_vec.L.phi; // phi_ij, phi_L/R, or midpoint phi?
            }
#endif
#endif // MAGNETIC

#if defined(HYDRO_MESHLESS_FINITE_MASS) && (SLOPE_LIMITER_TOLERANCE < 2) && (!(defined(EOS_TILLOTSON) || defined(EOS_ELASTIC) || defined(EOS_ANEOS)) || (defined(EOS_ANEOS) && !defined(EOS_TILLOTSON)))
            /* for MFM, do the face correction for adiabatic flows here: on slow faces, the PdV form of the energy flux replaces the Riemann one,
               unless that would move energy against the thermal ordering of the two sides. It edits only the isotropic (P_M) energy flux, so with
               EOS_ELASTIC the deviatoric-stress force and its work (added afterwards) are untouched. Tillotson builds keep the Riemann flux. */
            double SM_over_ceff = fabs(Riemann_out.S_M) / DMIN(kernel.sound_i,kernel.sound_j); // for now use sound speed here (more conservative) vs magnetosonic speed //
            /* if SM is sufficiently large, we do nothing to the equations */
            if((SM_over_ceff < epsilon_entropic_eos_big && All.ComovingIntegrationOn >= 0) || (leak_vs_tol>1))
            {
                /* ok SM is small, we should use adiabatic equations instead */
#ifdef MAGNETIC
                // convert the face pressure P_M to a gas pressure alone (subtract the magnetic term) //
                Riemann_out.P_M -= Riemann_out.Face_MagneticPressure;
#endif
                int use_entropic_energy_equation = 1;
                double facenorm_pm = Riemann_out.P_M * Face_Area_Norm;
                double PdV_fac = Riemann_out.P_M * vdotr2_phys / All.cf_a2inv;
                double PdV_i = kernel.dwk_i * V_i*V_i * local.DrkernNgbFactor * PdV_fac;
                double PdV_j = kernel.dwk_j * V_j*V_j * P[j].DrkernNgbFactor * PdV_fac;
                double du_old = facenorm_pm * (Riemann_out.S_M + face_area_dot_vel);
                double du_new = 0.5 * (PdV_i - PdV_j + facenorm_pm * (face_vel_i+face_vel_j));
                // more detailed check for intermediate cases //
                double cnum2 = CellP[j].ConditionNumber*CellP[j].ConditionNumber;
                double epsilon_threshold_entropic_eos_ratio = 1.001; /* thermal orderings within this band of 1 count as equal, so roundoff cannot flip the ordering below */
#ifdef EOS_ANEOS
                /* a tabulated condensed-matter EOS: P/rho does not order the thermal state (a cold compressed cell can have the larger P/rho), so order
                   by temperature; without a valid temperature on both sides, keep the Riemann flux */
                double thermal_order_i = local.Temperature, thermal_order_j = CellP[j].Temperature;
                if(!(thermal_order_i > 0 && thermal_order_j > 0 && isfinite(thermal_order_i) && isfinite(thermal_order_j))) {use_entropic_energy_equation=0;}
#else
                double thermal_order_i = Pressure_i/local.Density, thermal_order_j = Pressure_j/CellP[j].Density;
#endif
                if(use_entropic_energy_equation && SM_over_ceff > epsilon_entropic_eos_small && cnum2 < cnumcrit2)
                {
                    if(thermal_order_i > epsilon_threshold_entropic_eos_ratio * thermal_order_j)
                    {
                        double dtoj = -du_old + facenorm_pm * face_vel_j;
                        if(dtoj > 0) {use_entropic_energy_equation=0;} else
                            {if(dtoj < 0) {if(dtoj > -du_new+facenorm_pm*face_vel_j) {use_entropic_energy_equation=0;}}}
                    } else if(epsilon_threshold_entropic_eos_ratio * thermal_order_i < thermal_order_j) {
                        double dtoi = +du_old - facenorm_pm * face_vel_i;
                        if(dtoi > 0) {use_entropic_energy_equation=0;} else
                            {if(dtoi < 0) {if(dtoi > +du_new-facenorm_pm*face_vel_i) {use_entropic_energy_equation=0;}}}
                    } else { /* no clear ordering: check both directions */
                        double dtoj = -du_old + facenorm_pm * face_vel_j;
                        double dtoi = +du_old - facenorm_pm * face_vel_i;
                        if(dtoj < 0) {if(dtoj > -du_new+facenorm_pm*face_vel_j) {use_entropic_energy_equation=0;}}
                        if(dtoi < 0) {if(dtoi > +du_new-facenorm_pm*face_vel_i) {use_entropic_energy_equation=0;}}
                    }
                }
                if(cnum2 >= cnumcrit2) {use_entropic_energy_equation=1;}
                // alright, if we've come this far, we need to subtract -off- the thermal energy part of the flux, and replace it //
                if(use_entropic_energy_equation) {Fluxes.p += du_new - du_old;}
            }
#endif // closes adiabatic flow face correction check //

#if defined(OUTPUT_SHOCK_MACH_NUMBER)
        /* -----------------------------------------------------------------------
         * Shock detection via pairwise Riemann states (MFM/MFV methods only).
         * Uses the Rankine-Hugoniot relation: M^2 = [(gamma+1)*pjump + (gamma-1)] / (2*gamma)
         * where pjump = P_M / P_upstream. Upstream = lower-pressure (pre-shock) side.
         * Riemann_vec.R comes from particle i (local); Riemann_vec.L from particle j.
         * Note: Riemann_vec.L/R.p are in comoving code units while Riemann_out.P_M is
         * physical, so face pressures are converted to physical units before computing pjump.
         * Only active for converging flow (dv_face < 0) with a valid supersonic pressure jump.
         * ----------------------------------------------------------------------- */
        {
            double dv_face_phys = face_vel_i - face_vel_j; /* negative = converging flow along face normal */
            if(dv_face_phys < 0 && Riemann_out.P_M > 0) {
                double cf_a3inv_fac = (All.ComovingIntegrationOn) ? All.cf_a3inv : 1.0;
                double P_L_phys = Riemann_vec.L.p * cf_a3inv_fac; /* face-reconstructed pressure from j */
                double P_R_phys = Riemann_vec.R.p * cf_a3inv_fac; /* face-reconstructed pressure from i */
                if(P_L_phys > 0 && P_R_phys > 0) {
                    /* upstream = lower-pressure side (pre-shock gas) */
                    int upstream_is_L = (P_L_phys <= P_R_phys);
                    double P_up = upstream_is_L ? P_L_phys : P_R_phys;
                    double cs_up = upstream_is_L ? kernel.sound_j : kernel.sound_i;
                    double rho_up = upstream_is_L ? Riemann_vec.L.rho : Riemann_vec.R.rho;
                    if(cs_up > 0 && rho_up > 0) {
                        double pjump = Riemann_out.P_M / P_up;
                        if(pjump > 1.05) { /* require >5% pressure jump to filter noise from marginal compressions */
                            /* compute per-particle effective gamma from upstream state: gamma = cs^2 * rho / P */
                            double gamma_eos = cs_up * cs_up * rho_up * cf_a3inv_fac / P_up;
                            gamma_eos = DMAX(1.001, DMIN(gamma_eos, 5./3. + 0.01)); /* sanity-bound gamma to physical range */
                            /* Rankine-Hugoniot normal Mach number */
                            double mach2_RH = ((gamma_eos + 1.0) * pjump + (gamma_eos - 1.0)) / (2.0 * gamma_eos);
                            double mach_RH = (mach2_RH > 1.0) ? sqrt(mach2_RH) : 1.0;
                            if(mach_RH > 1.0) {
                                if(mach_RH > out.MaxShockMachNumber) {out.MaxShockMachNumber = (MyFloat)mach_RH;}
                                if(j_is_active_for_fluxes && mach_RH > CellP[j].ShockMachNumber) {CellP[j].ShockMachNumber = (MyFloat)mach_RH;}
                            }
                        }
                    }
                }
            }
        }
#endif /* OUTPUT_SHOCK_MACH_NUMBER */

        } else {
            /* nothing but bad riemann solutions found! */
            memset(&Fluxes, 0, sizeof(struct Conserved_var_Riemann));
#ifdef DIVBCLEANING_DEDNER
            Riemann_out.phi_normal_mean=Riemann_out.phi_normal_db=0;
#endif
        }
    } // Face_Area_Norm != 0
}
