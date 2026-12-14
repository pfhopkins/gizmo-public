/*! \file analytic_gravity.h
 *  \brief externally-specified (analytic) gravity goes here
 *
 *  This file contains supplemental code if you want to add an 
 *   -analytic- potential or gravitational force in the code, 
 *   rather than solely relying on the calculated self-gravity. 
 *   Note that the terms here are added at the end of the self-gravity
 *   loop, so if you want to keep self-gravity, but add these, you need
 *   to make sure that your routine -adds to- the GravAccel values, rather 
 *   than re-setting them entirely.
 */
/*
 * This file was written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

void add_analytic_gravitational_forces(void);
void GravAccel_set_zeros_if_needed(void);
void GravAccel_StaticPlummerSphere(void);
void GravAccel_StaticHernquist(void);
void GravAccel_StaticIsothermalSphere(void);
void GravAccel_KeplerianOrbit(void);
void GravAccel_KeplerianTestProblem(void);
void GravAccel_GrowingDiskPotential(void);
void GravAccel_StaticNFW(void);
void GravAccel_RayleighTaylorTest(void);
void GravAccel_ShearingSheet(void);
void GravAccel_PaczynskiWiita(void);
void GravAccel_RDITestProblem(void);
void GravAccel_SpecialCustomNuclearZoomBoundaryConditions(void);
void GravAccel_GMCTurbInit(void);
void GravAccel_FilamentTurbInit(void);
void GravAccel_Harmonic1D(void);

/* The analytic terms go onto an acceleration this gravity call has just rebuilt. One it kept (a walk skipped under
   ADAPTIVE_TREEFORCE_UPDATE, or a non-Hermite element in the Hermite re-evaluation) still carries them from its last
   evaluation, so every routine below asks this before adding its force. With GRAVACCEL_RETAINED_ON_SKIPPED_WALK a skipped
   walk's acceleration is its tree part alone, so the analytic terms go on afresh, at the current position, every step. */
static inline int analytic_gravity_adds_to(int i, int ii)
{
#if defined(SELFGRAVITY_OFF) || defined(RT_SELFGRAVITY_OFF)
    (void) i; (void) ii; return 1; /* GravAccel_set_zeros_if_needed() has just cleared every active element */
#elif defined(GRAVACCEL_RETAINED_ON_SKIPPED_WALK)
#ifdef HERMITE_INTEGRATION
    if(HermiteOnlyFlag) {return gravity_treewalk_candidate_prewalk(i, ii);} /* a Hermite pass adds only to what it re-evaluated */
#endif
    (void) ii; return (P[i].Mass > 0);
#else
    return gravity_treewalk_candidate_prewalk(i, ii);
#endif
}

/* The tidal tensor has no retained part: only a walk resets it, and a skipped walk keeps its last walk's tensor, analytic term
   included. So the analytic tensor term goes only onto a tensor this gravity call rebuilt, also where analytic_gravity_adds_to
   above lets the analytic forces onto skipped walks. */
static inline int analytic_tidal_tensor_adds_to(int i, int ii)
{
#ifdef GRAVACCEL_RETAINED_ON_SKIPPED_WALK
    return gravity_treewalk_candidate_prewalk(i, ii);
#else
    (void) i; (void) ii; return 1; /* analytic_gravity_adds_to already admits only rebuilt tensors (or, without self-gravity, zeroed ones) */
#endif
}

/* parent routine which decides which (if any) analytic gravitational forces are applied */
void add_analytic_gravitational_forces()
{
    GravAccel_set_zeros_if_needed();    // initial book-keeping: make sure relevant terms are initialized/reset if needed

    /* now add the appropriate [if any] analytic gravitational forces */
#ifdef GRAVITY_ANALYTIC
#ifdef GRAVITY_TESTPROBLEM_RT
    GravAccel_RayleighTaylorTest();       // uniform vertical force for Rayleigh-Taylor-type tests
#endif
    //GravAccel_StaticPlummerSphere();    // plummer sphere
    //GravAccel_StaticHernquist();        // hernquist-profile sphere
    //GravAccel_StaticIsothermalSphere(); // singular (but finite) isothermal sphere
    //GravAccel_KeplerianOrbit();         // keplerian disk (2D or 3D)
#ifdef GRAVITY_TESTPROBLEM_KEPLERIAN
    GravAccel_KeplerianTestProblem();     // keplerian disk with special boundaries for test problem
#endif
    //GravAccel_GrowingDiskPotential();   // time-dependent (adiabatically growing) disk
    //GravAccel_StaticNFW();              // NFW profile sphere
    //GravAccel_PaczynskiWiita();         // Paczynski-Wiita pseudo-Newtonian potential
#endif
#ifdef STARFORGE_GMC_TURBINIT
    GravAccel_GMCTurbInit();              // uniform sphere harmonic potential + r^-3 halo outside to confine stirred turbulent gas
#endif
#ifdef STARFORGE_FILAMENT_TURBINIT
    GravAccel_FilamentTurbInit();         // potential of an finitite cylinder with a Plummer density profile, truncated at the ends of the cylinder
#endif
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES
    GravAccel_SpecialCustomNuclearZoomBoundaryConditions(); // special potential boundary conditions and clipping/excision application outside zone of re-zoom-in-simulation. must be set by-hand for problem.
#endif
#ifdef BOX_SHEARING
    GravAccel_ShearingSheet();            // adds the tidal term for the shearing-sheet approximation (the Coriolis force is added after all other forces)
#endif
#ifdef GRAIN_RDI_TESTPROBLEM
    GravAccel_RDITestProblem();           // vertical gravity+external acceleration for grain-RDI-wind tests
#endif
#ifdef GRAVITY_ANALYTIC_HARMONIC
    GravAccel_Harmonic1D();               // 1D harmonic-oscillator confining potential (analytic CBE hot-equilibrium test)
#endif
}



/* first if the 'self gravity off' options are enabled, we need to ensure the appropriate terms are disabled here */
void GravAccel_set_zeros_if_needed()
{
#if defined(SELFGRAVITY_OFF) || defined(RT_SELFGRAVITY_OFF) /* zero gravaccel [difference is that RT_SELFGRAVITY_OFF... option still computes everything above ]*/
    const int n_act = (int) ActiveParticleList.size();
    if(n_act <= 0) {return;}
    if(gpu_gravaccel_set_zeros(ActiveParticleList.data(), n_act)) {return;}
    const int *act = ActiveParticleList.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
    for(int k = 0; k < n_act; k++) {
        const int i = act[k];
        P[i].GravAccel = {};
#if defined(COMPUTE_TIDAL_TENSOR_IN_GRAVTREE)
        for(int t = 0; t < 6; t++) {P[i].tidal_tensorps.data[t] = 0;}
#endif
#if defined(SELFGRAVITY_OFF)
        /* the tree walk that zeroes then accumulates these never runs, so they would keep whatever the slot held
           before the particle claimed it; the Hermite kick copies GravJerk into its retained state every step */
#ifdef COMPUTE_JERK_IN_GRAVTREE
        P[i].GravJerk = {};
#endif
#if defined(EVALPOTENTIAL) || defined(COMPUTE_POTENTIAL_ENERGY) || defined(OUTPUT_POTENTIAL)
        P[i].Potential = 0;
#endif
#endif
    }
#endif
}



/* 1D harmonic-oscillator confining potential: a = -Omega^2 (x - x_c), centered
 * at the box midpoint x_c = BoxSize/2, with Omega = 1 in code units. This is a
 * clean analytic external potential for validating collisionless moment-flux
 * transport: the distribution f ~ exp[-(v^2 + Omega^2 (x-x_c)^2)/(2 sigma^2)]
 * is an exact stationary solution (Gaussian density of width sigma/Omega,
 * uniform velocity dispersion sigma). 1D test problem only. */
void GravAccel_Harmonic1D()
{
#ifdef GRAVITY_ANALYTIC_HARMONIC
    double Omega2 = 1.0;                 /* Omega = 1 (code units) */
    double xc = 0.5 * All.BoxSize;       /* equilibrium center = box midpoint */
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        P[i].GravAccel[0] += -Omega2 * (P[i].Pos[0] - xc);
    }
#endif
}



/* external forces for dusty-box problem */
void GravAccel_RDITestProblem()
{
#ifdef GRAIN_RDI_TESTPROBLEM
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {   /* add the relevant vertical field for non-anchored particles */
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        if(P[i].ID > 0 && (P[i].Type==0 || ((1 << P[i].Type) & (GRAIN_PTYPES))))
        {
#if defined(BOX_SHEARING) && (BOX_SHEARING != 4)
            double mu_g = All.Vertical_Gravity_Strength/(1.+All.Dust_to_Gas_Mass_Ratio); // unstratified box, work in compensated/free-falling frame here, with respect to vertical gravity //
            if(P[i].Type==0) {P[i].GravAccel[GRAV_DIRECTION_RDI]+=All.Dust_to_Gas_Mass_Ratio*mu_g;} else {P[i].GravAccel[GRAV_DIRECTION_RDI]-=mu_g;}
#else
            P[i].GravAccel[GRAV_DIRECTION_RDI] -= All.Vertical_Gravity_Strength; /* everything feels same vertical gravity */
#if defined(GRAIN_RDI_TESTPROBLEM_LIVE_RADIATION_INJECTION) /* this is a hack for this problem to prevent the bottom boundary layer of gas from detachinng in a spurious way that prevents numerical flux from propagating in the z-direction */
            if(P[i].Type==0) {
                static constexpr uint64_t RDI_BOUNDARY_RNG_SALT = gizmo_loop_rng_salt("rdi_bottom_boundary_layer");
                const double h_rand = particle_random_number(i, RDI_BOUNDARY_RNG_SALT, (uint64_t)All.Ti_Current, 0); /* one offset for both layer heights below */
                double h_exp = 0.05*(0.5+h_rand) + 0.5 * (0.8*All.Vertical_Grain_Accel*All.Dust_to_Gas_Mass_Ratio) * All.Time*All.Time;
                if(P[i].Pos[GRAV_DIRECTION_RDI] < h_exp) {P[i].GravAccel[GRAV_DIRECTION_RDI] = All.Vertical_Gravity_Strength * pow(1. - P[i].Pos[GRAV_DIRECTION_RDI]/h_exp, 8) + 1.;}
                h_exp = 0.05*(0.5+h_rand) + 0.5 * (1.0*All.Vertical_Grain_Accel*All.Dust_to_Gas_Mass_Ratio) * All.Time*All.Time;
                if(P[i].Pos[GRAV_DIRECTION_RDI] < h_exp) {P[i].GravAccel[GRAV_DIRECTION_RDI] = All.Vertical_Gravity_Strength * (1.+2.*particle_random_number(i, RDI_BOUNDARY_RNG_SALT, (uint64_t)All.Ti_Current, 1) -  P[i].Pos[2]/(0.5*h_exp));}
            }
#endif
#endif
#ifdef BOX_SHEARING
            if(P[i].Type==0) {P[i].GravAccel[0] += All.Pressure_Gradient_Accel;} /* gas feels pressure gradient force in radial direction as well */
#endif
            double acc = All.Vertical_Grain_Accel;
#ifdef RT_OPACITY_FROM_EXPLICIT_GRAINS
            acc = 0; /* this is calculated separately, if this flag is on, from the explicitly-evolved radiation field */
#endif
#ifdef GRAIN_RDI_TESTPROBLEM_ACCEL_DEPENDS_ON_SIZE
            acc *= All.Grain_Size_Max / P[i].Grain_Size;
#endif
            int grain_subtype = 1;
#if defined(PIC_MHD)
            grain_subtype = P[i].MHD_PIC_SubType; /* check if the 'grains' are really PIC elements */
#endif
            if(((1 << P[i].Type) & (GRAIN_PTYPES)) && (grain_subtype <= 2))
            {
                P[i].GravAccel[GRAV_DIRECTION_RDI] += acc * cos(All.Vertical_Grain_Accel_Angle * M_PI/180.);
                P[i].GravAccel[0] += acc * sin(All.Vertical_Grain_Accel_Angle * M_PI/180.);
            }
        }
    }
#endif
}



/* adds the tidal (centrifugal) term for the shearing-sheet approximation */
void GravAccel_ShearingSheet()
{
#ifdef BOX_SHEARING
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        /* centrifugal force term (depends on distance from box center) */
        P[i].GravAccel[0] += 2.*(P[i].Pos[0]-boxHalf_X) * BOX_SHEARING_Q*BOX_SHEARING_OMEGA_BOX_CENTER*BOX_SHEARING_OMEGA_BOX_CENTER;
        /* the Coriolis force is velocity-dependent: it is added after all other forces (shearing_sheet_coriolis_boris, core/accel.cc) */
#if (BOX_SHEARING==4) /* add vertical gravity to the force law */
        P[i].GravAccel[2] -= BOX_SHEARING_OMEGA_BOX_CENTER * BOX_SHEARING_OMEGA_BOX_CENTER * (P[i].Pos[2]-boxHalf_Z);
#endif
#ifdef HERMITE_INTEGRATION
        /* the Hermite passes re-evaluate Hermite-integrated particles without the forces added after gravity: their Coriolis force goes in
           here, on the current (start-of-step, predicted or corrected) velocity, with the jerk of the shearing-sheet terms, from the total
           acceleration, for the corrector */
        if(HermiteOnlyFlag && eligible_for_hermite(i, P))
        {
            const int ph = BOX_SHEARING_PHI_COORDINATE; const double omega = BOX_SHEARING_OMEGA_BOX_CENTER;
            P[i].GravAccel[0] += 2.*omega * P[i].Vel[ph];
            P[i].GravAccel[ph] -= 2.*omega * P[i].Vel[0];
            P[i].GravJerk[0] += 2.*BOX_SHEARING_Q*omega*omega * P[i].Vel[0] + 2.*omega * P[i].GravAccel[ph];
            P[i].GravJerk[ph] -= 2.*omega * P[i].GravAccel[0];
#if (BOX_SHEARING==4)
            P[i].GravJerk[2] -= omega*omega * P[i].Vel[2];
#endif
        }
#endif
    }
#endif
}



/* constant vertical acceleration for Rayleigh-Taylor test problem */
void GravAccel_RayleighTaylorTest()
{
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
        {int i = ActiveParticleList[ii]; if(analytic_gravity_adds_to(i, ii) && P[i].ID != 0) {P[i].GravAccel[1]=-0.5;}} /* now add the constant vertical field */
}



/* static unit Plummer Sphere (assumes G=M=a=1) */
void GravAccel_StaticPlummerSphere()
{
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        Vec3<double> dp = P[i].Pos;
#ifdef GRAVITY_ANALYTIC_ANCHOR_TO_PARTICLE
        dp = -P[i].Min_xyz_to_Sink;
#endif
        double r2 = dp.norm_sq(), r = sqrt(r2);
        P[i].GravAccel += dp * (-1.0 / pow(r2 + 1, 1.5));
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
        int k; double f=pow(1+r2, 1.5), f2=pow(1+r2, 2.5);
        if(analytic_tidal_tensor_adds_to(i, ii)) {for(k=0;k<3;k++) {P[i].tidal_tensorps[k][k]-=1/f; int j; for(j=k;j<3;j++) {P[i].tidal_tensorps[k][j]+=3*dp[k]*dp[j]/f2;}}}
#endif
    }
}



/* static Hernquist Profile (parameters specified in the routine below) */
void GravAccel_StaticHernquist()
{
    double HQ_Mtot=100, HQ_a=20; /* total mass and scale-length "a" [both in code units] */
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        Vec3<double> dp = P[i].Pos;
#ifdef GRAVITY_ANALYTIC_ANCHOR_TO_PARTICLE
        dp = -P[i].Min_xyz_to_Sink;
#endif
        double r2 = dp.norm_sq(), r = sqrt(r2), f = r+HQ_a, m = HQ_Mtot*(r/f)*(r/f);
        P[i].GravAccel += dp * (-All.G * m / (r2*r));
#ifdef COMPUTE_TIDAL_TENSOR_IN_GRAVTREE
        int k; double f0=All.G*HQ_Mtot, fa=f0*(2/f+1/r)/(r2*f*f), fxx=-f0/(r*f*f);
        if(analytic_tidal_tensor_adds_to(i, ii)) {for(k=0;k<3;k++) {P[i].tidal_tensorps[k][k]+=fxx; int j; for(j=k;j<3;j++) {P[i].tidal_tensorps[k][j]+=fa*dp[k]*dp[j];}}}
#endif
    }
}



/* static singular Isothermal Sphere Profile (parameters specified in the routine below) */
void GravAccel_StaticIsothermalSphere()
{
    double ISO_Mmax=100, ISO_Rmax=200; /* total mass inside rmax, the maximum radius with mass (outside of which density=0, just set Rmax very large if you want an infinite SIS) */
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        Vec3<double> dp = P[i].Pos;
#ifdef GRAVITY_ANALYTIC_ANCHOR_TO_PARTICLE
        dp = -P[i].Min_xyz_to_Sink;
#endif
        double r2 = dp.norm_sq(), r = sqrt(r2);
        double m = ISO_Mmax; if(r < ISO_Rmax) {m *= r/ISO_Rmax;} /* mass enclosed ~r, until Rmax, where it cuts off and remains constant */
        P[i].GravAccel += dp * (-All.G * m / (r2*r));
    }
}



/* custom boundary conditions (must be edited manually) for the specific setup of some idealized re-tests of our nuclear zoom restarts */
void GravAccel_SpecialCustomNuclearZoomBoundaryConditions()
{
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES
    double mspecial_tot=0;
    for(int k=0;k<SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM;k++) {mspecial_tot += All.Mass_of_SpecialParticle[k];}
    if(mspecial_tot <= 0) {return;}
    const int n_act = (int)ActiveParticleList.size();
    if(n_act <= 0) {return;}
    if(gpu_gravaccel_special_nuclear_zoom(ActiveParticleList.data(), n_act)) {return;}
    const int *act = ActiveParticleList.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
    for(int ii = 0; ii < n_act; ii++)
    {
        int i = act[ii];
        for(int j=0;j<SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM;j++)
        {
            double r2, r, r_cut;
            Vec3<double> dp = (P[i].Pos - All.SpecialParticle_Position_ForRefinement[j]) * All.cf_atime;
            r2=dp.norm_sq(); r=sqrt(r2);
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES <= 1)
            r_cut = 0.2 * All.HubbleParam;
            if(r > r_cut)
            {
                double x = r/r_cut, tau = pow(All.cf_atime / 0.18437477681344028, -3.);
                double m0 = 0.19*(pow(x,1.15)-1.)/(1.+pow(x/300.,0.8)) + (1.4e-8*tau)*(pow(x,3.)-1.);
                if(analytic_gravity_adds_to(i, ii)) {P[i].GravAccel += dp * (-All.G * m0 / (r2*r * All.cf_a2inv));}
                if(r > 2.*r_cut) {P[i].Mass = 0; host_walk_shadow_update_particle(i);} // clip it
            }
#else
            r_cut = 0.1 / UNIT_LENGTH_IN_PC;
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 3)
            r_cut = 2.e16 / UNIT_LENGTH_IN_PC;
#endif
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_SPECIALBOUNDARIES >= 4)
            r_cut = 20. / UNIT_LENGTH_IN_PC;
#endif
            if(r > r_cut) {P[i].Mass = 0; host_walk_shadow_update_particle(i);} // clip it
            if(is_particle_a_special_zoom_target(i) == 0 && P[i].Mass > 0 && r > 0) // add additional Paczynski-Wiita potential corrections, if desired //
            {
                double rG = 2.*All.G*All.Mass_of_SpecialParticle[j]/(C_LIGHT_CODE*C_LIGHT_CODE); // define gravitational radius
                double fac_0 = -All.G*All.Mass_of_SpecialParticle[j] / (r2*r * All.cf_a2inv); // define pre-factor (in appropriate code units) for gravitational acceleration
                double x = r/rG - 1., fac = fac_0 * (1.+2.*x)/(x*x); // this is defined as the difference between the P.W. accel and the Keplerian accel, since the latter is already included
                if(x > 0 && analytic_gravity_adds_to(i, ii)) {P[i].GravAccel += dp * fac;}
            }
#endif
        }
    }
#endif
}


/* potential of a uniform sphere of mass M and radius R, plus a r^-3 density profile outside for a gentle infinite confining potential - used for initializing turbulence in isolated spheres */
void GravAccel_GMCTurbInit()
{
#ifdef STARFORGE_GMC_TURBINIT
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        Vec3<double> dp = P[i].Pos - Vec3<double>{0.5*All.BoxSize, 0.5*All.BoxSize, 0.5*All.BoxSize};
        double r2 = dp.norm_sq(), r = sqrt(r2);
        double M = 0.808 * All.TotN_gas * All.MeanGasParticleMass, R=All.BoxSize/10; // these are for the default settings of MakeCloud's uniform sphere IC, adjust for your problem!
        double menc = DMIN(M,M*pow(r/R,3)) + DMAX(0,3*M*log(r/R)); // uniform sphere plus a r^-3 surrounding halo with density matched at the sphere radius
        P[i].GravAccel += dp * (-All.G * STARFORGE_GMC_TURBINIT * menc / (r2*r));
    }
#endif
}


void GravAccel_FilamentTurbInit()
{
#ifdef STARFORGE_FILAMENT_TURBINIT
    int k; for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        Vec3<double> dp = P[i].Pos - Vec3<double>{0.5*All.BoxSize, 0.5*All.BoxSize, 0.5*All.BoxSize};
        double r = sqrt(dp[1]*dp[1]+dp[2]*dp[2]) + P[i].KernelRadius, lambda = r/STARFORGE_FILAMENT_RADIUS; //define cylindrical radius and lambda rescaled radius
        double R2 = STARFORGE_FILAMENT_RADIUS*STARFORGE_FILAMENT_RADIUS; //shorthand
        double num_scaling_factor = 2.0 ; //additional scaling found numerically to make the stirring run reproduce the right alpha and filament length (similarly determined numerical factor added to MakeCloud)
        /* Potential for an infinite cylinder along the x axis with rho = rho0/(1+(r/R)^2)^(3/2) (i.e., p=3 Plummer profile) */
        double rho_uniform = STARFORGE_FILAMENT_MASS / (R2*STARFORGE_FILAMENT_LENGTH*M_PI); //density that a uniform cylinder would have
        double menc = STARFORGE_FILAMENT_MASS * ( 1.0 - pow(1+lambda*lambda,-0.5) ); //enclosed mass at radius r
        double cyl_grav_accel_rad = 2.0*All.G/STARFORGE_FILAMENT_LENGTH * STARFORGE_FILAMENT_TURBINIT * num_scaling_factor * menc /r; //gravitational acceleration for an *infinite* cylinder with
        /* Get the truncation in the x direction for having a finite cylinder. We use an approximate formula, for simplicity calculated along the axis of a uniform cylinder */
        double dx = abs(dp[0]) + P[i].KernelRadius;
        double dx1 = dx - STARFORGE_FILAMENT_LENGTH/2.0, dx2 = dx + STARFORGE_FILAMENT_LENGTH/2.0;
        double x_trunc_factor=1.0, x_expr=0.0; //init
        if (dx1>0){ //expression for the x component of the accceleration outside the cylinder (approximate)
            x_expr = STARFORGE_FILAMENT_LENGTH + sqrt(dx1*dx1 + R2) - sqrt(dx2*dx2 + R2);
            x_trunc_factor = x_expr / ( STARFORGE_FILAMENT_LENGTH + r - sqrt(STARFORGE_FILAMENT_LENGTH*STARFORGE_FILAMENT_LENGTH + R2) );
        }
        else{ //expression for the x component of the accceleration inside the cylinder (approximate)
            x_expr = STARFORGE_FILAMENT_LENGTH + 2*dx1 + sqrt( dx1*dx1 + R2 ) - sqrt( pow(STARFORGE_FILAMENT_LENGTH+dx1,2.0) + R2);
        }
        P[i].GravAccel[0] += (-2.0)*M_PI*All.G*rho_uniform * STARFORGE_FILAMENT_TURBINIT * num_scaling_factor * x_expr * dp[0]/dx; //add z component
        /* Apply truncated radial acceleration */
        for(k=1;k<3;k++) {P[i].GravAccel[k] += -cyl_grav_accel_rad * x_trunc_factor * dp[k]/r;} //add radial component
    }
#endif
}


/* time-dependent potential of an adiabatically-growing disk */
void GravAccel_GrowingDiskPotential()
{
    int n_table = 14; // number of table entries below (must match!)
    // scale factor for cosmological runs (must be in monotonic increasing order!)
    double t_disk_table[14] = {0.2, 0.250, 0.266, 0.285, 0.308, 0.333, 0.363, 0.400, 0.444, 0.500, 0.572, 0.667, 0.800, 1.000};
    // m12i parameters: from Shea's fits:
    double m_disk_table[14] = {0.0, 0.061, 0.088, 0.117, 0.153, 0.223, 0.348, 0.429, 0.581, 1.118, 2.004, 3.008, 4.403, 6.001}; // disk mass in code units
    double r_disk_table[14] = {1.0, 5.071, 7.513, 6.787, 6.162, 3.277, 4.772, 3.964, 3.418, 2.511, 2.463, 1.503, 1.005, 1.150}; // disk scale length in code units
    double z_disk_table[14] = {1.0, 4.185, 8.971, 5.089, 3.532, 3.057, 4.557, 2.117, 1.828, 0.809, 0.217, 0.148, 0.335, 0.404}; // disk scale height in code units
    /* before the particle loop, interpolate the relevant quantities to the simulation time */
    double t=All.Time, dt=0, r2, Zterm, Rterm, Rterm2, myfacR; int i, i0=0, i1=0, k;
    if(t<=t_disk_table[0])
    {
        i0=i1=0;
    } else if(t>=t_disk_table[n_table-1]) {
        i0=i1=n_table-1;
    } else {
        for(k=1;k<n_table;k++) {if(t_disk_table[k] > t) {i1=k; break;}}
        i0=i1-1; dt=(t - t_disk_table[i0])/(t_disk_table[i1]-t_disk_table[i0]);
    }
    double m_disk = m_disk_table[i0] + dt * (m_disk_table[i1]-m_disk_table[i0]);
    double r_disk = r_disk_table[i0] + dt * (r_disk_table[i1]-r_disk_table[i0]);
    double z_disk = z_disk_table[i0] + dt * (z_disk_table[i1]-z_disk_table[i0]);
    /* ok now we can assign actual accelerations */
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        Vec3<double> dp = P[i].Pos;
#ifdef GRAVITY_ANALYTIC_ANCHOR_TO_PARTICLE
        dp = -P[i].Min_xyz_to_Sink;
#endif
        r2 = dp[0]*dp[0] + dp[1]*dp[1];
        Zterm = sqrt(z_disk*z_disk + dp[2]*dp[2]); /* sqrt((Zdisk^2 + dZ^2); appears several times  */
        Rterm = r_disk + Zterm; Rterm2 = sqrt(r2 + Rterm*Rterm); Rterm2 = Rterm2*Rterm2*Rterm2;
        myfacR = -All.G * m_disk / Rterm2; /* has units s^-2, so  multiply by length to get accel.  no sign; handle that in Min_xyz_to_Sink */
        /* remember, Min_xyz_to_Sink = x_SINK - myx => positive if x_SINK > myx => acceleration is in positive x if x_SINK > myx, which is correct (attractive) */
        P[i].GravAccel[0] += myfacR * dp[0]; P[i].GravAccel[1] += myfacR * dp[1];
        P[i].GravAccel[2] += myfacR * dp[2] * Rterm/Zterm; // this has units of:  M*L^3*M^-1*T^-2*L^2*L^-1*L^-3 = L/T^2
    }
}



/* Keplerian forces (G=M=1): useful for orbit, MRI, planetary disk problems */
void GravAccel_KeplerianOrbit()
{
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        Vec3<double> dp = P[i].Pos;
#if defined(GRAVITY_ANALYTIC_ANCHOR_TO_PARTICLE)
        dp = -P[i].Min_xyz_to_Sink;
#elif defined(BOX_PERIODIC)
        dp[0] -= boxHalf_X; if(NUMDIMS > 1) {dp[1] -= boxHalf_Y;} if(NUMDIMS > 2) {dp[2] -= boxHalf_Z;} /* the unused coordinates are zero */
#endif
        double r2 = dp.norm_sq(), r = sqrt(r2);
        P[i].GravAccel -= dp * (1.0 / (r2*r));
    }
}



/* Keplerian forces (G=M=1): this is a specific (bounded and softened) version
 used just for the Keplerian disk test problem */
void GravAccel_KeplerianTestProblem()
{
    double x00=4.0, y00=4.0; /* 2D center of orbit: the is hard-coded for the relevant test problem */
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        double r = pow(pow(P[i].Pos[1]-y00,2.)+pow(P[i].Pos[0]-x00,2.),0.5);
        if((r > 0.35)&(r < 2.1))
        {
            P[i].GravAccel[0] = -(P[i].Pos[0]-x00) / pow(pow(P[i].Pos[1]-y00,2.)+pow(P[i].Pos[0]-x00,2.),1.5) ;
            P[i].GravAccel[1] = -(P[i].Pos[1]-y00) / pow(pow(P[i].Pos[1]-y00,2.)+pow(P[i].Pos[0]-x00,2.),1.5) ;
            P[i].GravAccel[2] = 0;
        }
        if(r <= 0.35)
        {
            P[i].GravAccel[0] = -(P[i].Pos[0]-x00)*pow(r/0.35,2) / pow(pow(P[i].Pos[1]-y00,2.)+pow(P[i].Pos[0]-x00,2.),1.5) ;
            P[i].GravAccel[0] += +(P[i].Pos[0]-x00)*(0.35-r)/0.35 / pow(pow(P[i].Pos[1]-y00,2.)+pow(P[i].Pos[0]-x00,2.),1.5) ;
            P[i].GravAccel[1] = -(P[i].Pos[1]-y00)*pow(r/0.35,2) / pow(pow(P[i].Pos[1]-y00,2.)+pow(P[i].Pos[0]-x00,2.),1.5) ;
            P[i].GravAccel[1] += +(P[i].Pos[1]-y00)*(0.35-r)/0.35 / pow(pow(P[i].Pos[1]-y00,2.)+pow(P[i].Pos[0]-x00,2.),1.5) ;
            P[i].GravAccel[2] = 0;
        }
        if(r >= 2.1)
        {
            P[i].GravAccel[0] = -(P[i].Pos[0]-x00)*(1+(r-2.1)/0.1) / pow(pow(P[i].Pos[1]-y00,2.)+pow(P[i].Pos[0]-x00,2.),1.5) ;
            P[i].GravAccel[1] = -(P[i].Pos[1]-y00)*(1+(r-2.1)/0.1) / pow(pow(P[i].Pos[1]-y00,2.)+pow(P[i].Pos[0]-x00,2.),1.5) ;
            P[i].GravAccel[2] = 0;
        }
    }
}



/* static NFW potential (parameters set below) */
void GravAccel_StaticNFW()
{
    double NFW_M200=100, NFW_C=10; /* NFW mass inside R200 (in code units), and concentration =R200/Rs */
    double R200 = pow(NFW_M200*All.G/(100.*All.Hubble_H0_CodeUnits*All.Hubble_H0_CodeUnits), 1./3.), Rs=R200/NFW_C; /* using R200 = R where mean density = 200x critical density, and Rs=R200/c200 */
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        Vec3<double> dp = P[i].Pos;
#ifdef GRAVITY_ANALYTIC_ANCHOR_TO_PARTICLE
        dp = -P[i].Min_xyz_to_Sink;
#elif defined(BOX_PERIODIC)
        dp[0] -= boxHalf_X; if(NUMDIMS > 1) {dp[1] -= boxHalf_Y;} if(NUMDIMS > 2) {dp[2] -= boxHalf_Z;} /* the unused coordinates are zero */
#endif
        double r2=dp.norm_sq(), r=sqrt(r2), x=r/Rs, cfac=log(1+NFW_C)-NFW_C/(1+NFW_C);
        if(r>0) {
            double mfac = (log(1+x)-x/(1+x)) / (x*x); if(x<=0.04) {mfac=0.5-2.*x/3.+0.75*x*x;} /* expression works well for larger x, small-x leads to potential numerical errors */
            P[i].GravAccel += dp * (-All.G * mfac * NFW_M200 / (cfac*Rs*Rs*r));}
    } // for (int i : ActiveParticleList) //
}



/* Paczynski-Wiita pseudo-Newtonian potential, G = M_sol = c = 1 */
void GravAccel_PaczynskiWiita()
{
    double PACZYNSKI_WIITA_MASS = 1.0; // Mass to use for the Paczynski-Wiita analytic gravity pseudo-Newtonian potential (in solar masses)
    for(int ii = 0; ii < (int)ActiveParticleList.size(); ii++)
    {
        int i = ActiveParticleList[ii]; if(!analytic_gravity_adds_to(i, ii)) {continue;}
        Vec3<double> dp = P[i].Pos;
#ifdef GRAVITY_ANALYTIC_ANCHOR_TO_PARTICLE
        dp = -P[i].Min_xyz_to_Sink;
#endif
        double r2 = dp.norm_sq(), r = sqrt(r2), r_g = 2*PACZYNSKI_WIITA_MASS;
        if(r > r_g)
        {
            double q = PACZYNSKI_WIITA_MASS/((r - r_g)*(r - r_g));
            P[i].GravAccel -= P[i].Pos * (q/r);
        }
    }
}



#ifdef PARTICLE_EXCISION
void apply_excision(void)
{
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
    /* we will excise -any- cells or particles which fall inside the force softening kernel of the central special particle */
    int j, excised_gas = 0; double excision_radius = All.ForceSoftening[3]; // ??? type_j?
    double excision_radius2 = excision_radius*excision_radius;
    for (int i : ActiveParticleList)
    {
        if(is_particle_a_special_zoom_target(i)) {continue;} /* don't excise the special itself! */
        for(j=0;j<SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM;j++)
        {
            if(All.SpecialParticle_Position_ForRefinement[j][0] <= -1.e10) {continue;} /* no valid position to use */
            double r2=(P[i].Pos-All.SpecialParticle_Position_ForRefinement[j]).norm_sq();
            if(r2 < excision_radius2)
            {
                if(P[i].Type == 0 && P[i].Mass > 0) {excised_gas = 1;}
                All.Mass_Accreted_By_SpecialParticle[j] += P[i].Mass;
                P[i].Mass = 0;
                host_walk_shadow_update_particle(i);
            }
        }
    }
    if(excised_gas) {ghost_exchange_gas_eligibility_changed("apply_excision");}
#elif defined(GENERAL_RELATIVITY)
    /* GR: remove the cells inside GR_EXCISION_RADIUS horizon radii of the black hole(s) (check_boundary, gr/gr_utils.cc) */
    for (int i : ActiveParticleList)
    {
        if(P[i].Type != 0) {continue;}
        check_boundary(i);
    }
#else
    double EXCISION_MASS = 0; // mass of the excised object. Used to move the excision boundary so as to capture bound objects. If zero the excision boundary will not move
    double EXCISION_INIT_RADIUS = 0; // initial excision radius
    double EXCISION_ETA = 1; // remove particles with radius < EXCISION_ETA R_excision
    double excision_radius = EXCISION_ETA * pow(EXCISION_INIT_RADIUS*EXCISION_INIT_RADIUS*EXCISION_INIT_RADIUS +
                                                3.*sqrt(2. * All.G * EXCISION_MASS) * pow(EXCISION_INIT_RADIUS, 3./2.) * All.Time +
                                                9./2. * All.G * EXCISION_MASS * All.Time*All.Time, 1./3.);
    int excised_gas = 0;
    for (int i : ActiveParticleList)
    {
        if(P[i].Type == 0)
        {
            Vec3<double> dp = P[i].Pos;
#ifdef GRAVITY_ANALYTIC_ANCHOR_TO_PARTICLE
            dp = -P[i].Min_xyz_to_Sink;
#endif
            double r2 = dp.norm_sq(), r = sqrt(r2);
            if(r < excision_radius) {if(P[i].Mass > 0) {excised_gas = 1;} P[i].Mass = 0; host_walk_shadow_update_particle(i);}
        }
    }
    if(excised_gas) {ghost_exchange_gas_eligibility_changed("apply_excision");}
#endif
}
#endif


