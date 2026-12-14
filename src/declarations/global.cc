#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <new>

#include "allvars.h"
#include "../core/proto.h"


/*! This routine computes various global properties of the particle
 * distribution, if desired for some options. It also holds some subroutines
 * (unlike the GADGET file of this name originally written by Volker Springel)
 * for different meta-options, like dynamic refinement centers, and
 * time-dilation schemes, etc., all of which are unique to GIZMO.
 * This file was written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */

void compute_global_quantities_of_system(void)
{
  int i, j;
  struct state_of_system sys_sum = {};
  double a1, a2, a3;

  if(All.ComovingIntegrationOn)
    {
      a1 = All.Time;
      a2 = All.Time * All.Time;
      a3 = All.Time * All.Time * All.Time;
    }
  else
    {
      a1 = a2 = a3 = 1;
    }


  const auto add_block = [&sys_sum](const struct state_of_system &sys) {
    for(int n = 0; n < 6; n++) {
      sys_sum.MassComp[n] += sys.MassComp[n];
      sys_sum.EnergyKinComp[n] += sys.EnergyKinComp[n];
      sys_sum.EnergyPotComp[n] += sys.EnergyPotComp[n];
      sys_sum.EnergyIntComp[n] += sys.EnergyIntComp[n];
      for(int j = 0; j < 4; j++) {
        sys_sum.CenterOfMassComp[n][j] += sys.CenterOfMassComp[n][j];
        sys_sum.MomentumComp[n][j] += sys.MomentumComp[n][j];
        sys_sum.AngMomentumComp[n][j] += sys.AngMomentumComp[n][j];
      }
    }
  };

  const int block_size = 4096;
  const int nblocks = ((long long)NumPart + block_size - 1) / block_size;
  struct state_of_system *block_sys = nullptr;
#ifdef _OPENMP
  const bool use_bookkeeping_threads = nblocks > 1 && gizmo_host_threads_take(HOST_THREAD_BOOKKEEPING, NumPart);
  if(use_bookkeeping_threads) {block_sys = new (std::nothrow) struct state_of_system[nblocks];}
  const bool run_parallel = (block_sys != nullptr);
#pragma omp parallel for schedule(static) if(run_parallel)
#endif
  for(int b = 0; b < nblocks; b++) {
    struct state_of_system sys = {};
    const int begin = b * block_size;
    const int end = begin + DMIN(block_size, NumPart - begin);
    for(int i = begin; i < end; i++)
    {
        sys.MassComp[P[i].Type] += P[i].Mass;
#if defined(EVALPOTENTIAL) || defined(COMPUTE_POTENTIAL_ENERGY)
        sys.EnergyPotComp[P[i].Type] += 0.5 * P[i].Mass * P[i].Potential / a1;
#endif
        integertime dt_integerstep = P[i].integertime_step();
        double dt_entr = (All.Ti_Current - (P[i].Ti_begstep + dt_integerstep / 2)) * unit_integertime_in_physical(i, P);
        double dt_hydrokick = dt_entr;
        double dt_gravkick = get_gravkick_factor((P[i].Ti_begstep + dt_integerstep / 2), All.Ti_Current, i, 0);

        Vec3<double> vel = P[i].Vel + P[i].GravAccel * dt_gravkick;
        double entr = 0;
        if(P[i].Type == 0) {vel += CellP[i].HydroAccel * (dt_hydrokick * All.cf_atime);} /* convert from physical to code vel */
        if(P[i].Type == 0) {entr = DMAX(0.1*CellP[i].InternalEnergy, CellP[i].InternalEnergy + CellP[i].DtInternalEnergy * dt_entr);}

#ifdef PMGRID
        double dt_gravkick_pm = get_gravkick_factor((All.PM_Ti_begstep + All.PM_Ti_endstep) / 2, All.Ti_Current, -1, 0);
        vel += P[i].GravPM * dt_gravkick_pm;
#endif
        
#ifdef GENERAL_RELATIVITY
        if(P[i].Type == 0)
        {
            /* GR: the kinetic energy m h (W - 1), with m the conserved rest mass and W the Lorentz factor seen by the Eulerian observer:
               the relativistic kinetic energy of the flow including the enthalpy it carries, which tends to (1/2) m v^2 for slow flows and is
               m (W - 1) for a test particle */
            const struct gr_metric *gr = &(CellP[i].gr);
            double h = 1 + CellP[i].InternalEnergy + CellP[i].Pressure/gr_get_primitive_density(CellP[i].Density, P[i].Vel, gr, gr->limiter);
            Vec3<double> vphys = Vphys(P[i].Vel, gr);
            double W = lorentz_factor(gr->gamma, vphys, gr->limiter), v2 = gr->gamma.quad(vphys);
            sys.EnergyKinComp[P[i].Type] += P[i].Mass * h * (W*W*v2/(W + 1.)); /* W - 1 = W^2 v^2/(W + 1), without the cancellation for slow flows */
        }
        else
#endif
        sys.EnergyKinComp[P[i].Type] += 0.5 * P[i].Mass * vel.norm_sq() / a2;
        if(P[i].Type == 0) {double egyspec = entr; sys.EnergyIntComp[0] += P[i].Mass * egyspec;}
        
        /* Both of the quantities below are measured from the origin, so they are reported in the
           frame the initial conditions were written in, as the snapshots are: otherwise the centre
           of mass would move with the frame and the angular momentum would be taken about a
           different point after every shift. */
        Vec3<double> pos_reported = gizmo_reported_position(P[i].Pos);

        for(int k = 0; k < 3; k++)
        {
            sys.MomentumComp[P[i].Type][k] += P[i].Mass * vel[k];
            sys.CenterOfMassComp[P[i].Type][k] += P[i].Mass * pos_reported[k];
        }

        sys.AngMomentumComp[P[i].Type][0] += P[i].Mass * (pos_reported[1] * vel[2] - pos_reported[2] * vel[1]);
        sys.AngMomentumComp[P[i].Type][1] += P[i].Mass * (pos_reported[2] * vel[0] - pos_reported[0] * vel[2]);
        sys.AngMomentumComp[P[i].Type][2] += P[i].Mass * (pos_reported[0] * vel[1] - pos_reported[1] * vel[0]);
    }
    if(block_sys) {block_sys[b] = sys;}
    else {add_block(sys);}
  }

  if(block_sys) {
    for(int b = 0; b < nblocks; b++) {add_block(block_sys[b]);}
    delete[] block_sys;
  }
  
  /* some the stuff over all processors */
  MPI_Reduce(&sys_sum.MassComp[0], &SysState.MassComp[0], 6, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Reduce(&sys_sum.EnergyPotComp[0], &SysState.EnergyPotComp[0], 6, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Reduce(&sys_sum.EnergyIntComp[0], &SysState.EnergyIntComp[0], 6, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Reduce(&sys_sum.EnergyKinComp[0], &SysState.EnergyKinComp[0], 6, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Reduce(&sys_sum.MomentumComp[0][0], &SysState.MomentumComp[0][0], 6 * 4, MPI_DOUBLE, MPI_SUM, 0,MPI_COMM_WORLD);
  MPI_Reduce(&sys_sum.AngMomentumComp[0][0], &SysState.AngMomentumComp[0][0], 6 * 4, MPI_DOUBLE, MPI_SUM, 0,MPI_COMM_WORLD);
  MPI_Reduce(&sys_sum.CenterOfMassComp[0][0], &SysState.CenterOfMassComp[0][0], 6 * 4, MPI_DOUBLE, MPI_SUM, 0,MPI_COMM_WORLD);


  if(ThisTask == 0)
    {
      for(i = 0; i < 6; i++) {SysState.EnergyTotComp[i] = SysState.EnergyKinComp[i] + SysState.EnergyPotComp[i] + SysState.EnergyIntComp[i];}
      SysState.Mass = SysState.EnergyKin = SysState.EnergyPot = SysState.EnergyInt = SysState.EnergyTot = 0;
      for(j = 0; j < 3; j++) {SysState.Momentum[j] = SysState.AngMomentum[j] = SysState.CenterOfMass[j] = 0;}

      for(i = 0; i < 6; i++)
	{
	  SysState.Mass += SysState.MassComp[i];
	  SysState.EnergyKin += SysState.EnergyKinComp[i];
	  SysState.EnergyPot += SysState.EnergyPotComp[i];
	  SysState.EnergyInt += SysState.EnergyIntComp[i];
	  SysState.EnergyTot += SysState.EnergyTotComp[i];

	  for(j = 0; j < 3; j++)
	    {
	      SysState.Momentum[j] += SysState.MomentumComp[i][j];
	      SysState.AngMomentum[j] += SysState.AngMomentumComp[i][j];
	      SysState.CenterOfMass[j] += SysState.CenterOfMassComp[i][j];
	    }
	}

      for(i = 0; i < 6; i++) {for(j = 0; j < 3; j++) {if(SysState.MassComp[i] > 0) {SysState.CenterOfMassComp[i][j] /= SysState.MassComp[i];}}}

      for(j = 0; j < 3; j++) {if(SysState.Mass > 0) {SysState.CenterOfMass[j] /= SysState.Mass;}}
	  

      for(i = 0; i < 6; i++)
	{
	  SysState.CenterOfMassComp[i][3] = SysState.MomentumComp[i][3] = SysState.AngMomentumComp[i][3] = 0;
	  for(j = 0; j < 3; j++)
	    {
	      SysState.CenterOfMassComp[i][3] += SysState.CenterOfMassComp[i][j] * SysState.CenterOfMassComp[i][j];
	      SysState.MomentumComp[i][3] += SysState.MomentumComp[i][j] * SysState.MomentumComp[i][j];
	      SysState.AngMomentumComp[i][3] += SysState.AngMomentumComp[i][j] * SysState.AngMomentumComp[i][j];
	    }
	  SysState.CenterOfMassComp[i][3] = sqrt(SysState.CenterOfMassComp[i][3]);
	  SysState.MomentumComp[i][3] = sqrt(SysState.MomentumComp[i][3]);
	  SysState.AngMomentumComp[i][3] = sqrt(SysState.AngMomentumComp[i][3]);
	}

      SysState.CenterOfMass[3] = SysState.Momentum[3] = SysState.AngMomentum[3] = 0;

      for(j = 0; j < 3; j++)
	{
	  SysState.CenterOfMass[3] += SysState.CenterOfMass[j] * SysState.CenterOfMass[j];
	  SysState.Momentum[3] += SysState.Momentum[j] * SysState.Momentum[j];
	  SysState.AngMomentum[3] += SysState.AngMomentum[j] * SysState.AngMomentum[j];
	}

      SysState.CenterOfMass[3] = sqrt(SysState.CenterOfMass[3]);
      SysState.Momentum[3] = sqrt(SysState.Momentum[3]);
      SysState.AngMomentum[3] = sqrt(SysState.AngMomentum[3]);
    }
  
  /* give everyone the result, maybe the want to do something with it */
  MPI_Bcast(&SysState, sizeof(struct state_of_system), MPI_BYTE, 0, MPI_COMM_WORLD);
}


/* sigmoid_sqrt is now defined inline in proto.h for GPU compatibility */

/* Returns the Frobenius norm of the velocity gradient in physical units */

#if defined(FIRE_SUPERLAGRANGIAN_JEANS_REFINEMENT) || defined(SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM)
int is_particle_a_special_zoom_target(int i)
{
#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM
    if(P[i].Type == 3) {return 1;}
#endif
    return 0;
}
#endif


#ifdef SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR
/* Producer for the tag-derived nuclear-zoom anchor: computes the refinement-region center from the
   set of IC-tagged particles (P[i].Refinement_Flag==1) and writes it into slot 0 of the SSOT array
   All.SpecialParticle_Position_ForRefinement, which every downstream consumer (merge/split mass
   targeting, gravity boundaries, RT source placement, sink machinery) already reads. This REPLACES
   the Type-3 special-particle producer for slot 0; all consumers are unchanged. Called once per
   timestep from find_timesteps(). Mode 1 (default) = mass-weighted COM of all tagged particles;
   mode 2 = position of the single densest tagged gas cell. All ranks call it (global reduction);
   every rank ends with an identical slot-0 value. */
void update_tag_anchor_refinement_center(void)
{
    int i, k;
#if (SINGLE_STAR_AND_SSP_NUCLEAR_ZOOM_TAG_ANCHOR == 2)
    /* lock onto the single densest tagged gas cell (Type 0) */
    struct {double dens; int rank;} local_max, global_max;
    local_max.dens = -MAX_REAL_NUMBER; local_max.rank = ThisTask;
    double best_pos_local[3]={0,0,0};
    for(i=0; i<NumPart; i++) {if(P[i].Refinement_Flag==1 && P[i].Type==0 && P[i].Mass>0) {if(CellP[i].Density > local_max.dens) {local_max.dens = CellP[i].Density; best_pos_local[0]=P[i].Pos[0]; best_pos_local[1]=P[i].Pos[1]; best_pos_local[2]=P[i].Pos[2];}}}
    MPI_Allreduce(&local_max, &global_max, 1, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM_WORLD); /* find rank holding the global densest tagged cell */
    double best_pos_global[3]={0,0,0};
    if(ThisTask == global_max.rank) {for(k=0;k<3;k++) {best_pos_global[k]=best_pos_local[k];}}
    MPI_Bcast(best_pos_global, 3, MPI_DOUBLE, global_max.rank, MPI_COMM_WORLD); /* broadcast its position to all ranks */
    if(global_max.dens > -MAX_REAL_NUMBER/2.) {All.SpecialParticle_Position_ForRefinement[0] = {best_pos_global[0], best_pos_global[1], best_pos_global[2]};} /* only update if at least one tagged cell exists */
#else
    /* mass-weighted center of mass of all tagged particles */
    double sum_m_local=0, sum_mx_local[3]={0,0,0}, sum_m_global=0, sum_mx_global[3]={0,0,0};
    for(i=0; i<NumPart; i++) {if(P[i].Refinement_Flag==1 && P[i].Mass>0) {sum_m_local += P[i].Mass; for(k=0;k<3;k++) {sum_mx_local[k] += P[i].Mass * P[i].Pos[k];}}}
    MPI_Allreduce(&sum_m_local, &sum_m_global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(sum_mx_local, sum_mx_global, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    if(sum_m_global > 0) {All.SpecialParticle_Position_ForRefinement[0] = {sum_mx_global[0] / sum_m_global, sum_mx_global[1] / sum_m_global, sum_mx_global[2] / sum_m_global};} /* only update if any tagged particles exist */
#endif
}
#endif




