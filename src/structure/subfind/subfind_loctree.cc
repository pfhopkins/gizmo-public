#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "../../declarations/allvars.h"
#include "../../core/proto.h"
#include "../../declarations/gpu_rng.h"
#include "../../mesh/kernel.h"
/*!
* This file was originally part of the GADGET3 code developed by Volker Springel.
* It has been updated significantly by PFH for basic compatibility with GIZMO,
* as well as code cleanups, and accommodating new GIZMO functionality for various
* other operations. See notes in subfind.c and GIZMO User Guide for details.
*/


#ifdef SUBFIND

#include "subfind.h"

static int last;		/* auxialiary variable used to set-up non-recursive walk */
static int loc_npart;

static double RootLen, RootCenter[3];

void subfind_loctree_findExtent(int npart, struct unbind_data *mp)
{
  int i, j, k;
  double len, xmin[3], xmax[3];

  /* determine extension */
  for(i = 0; i < 3; i++)
    {
      xmin[i] = MAX_REAL_NUMBER;
      xmax[i] = -MAX_REAL_NUMBER;
    }

  for(k = 0; k < npart; k++)
    {
      if(mp)
	i = mp[k].index;
      else
	{endrun(1121); return;}	/* null member list: stop (avoids using an uninitialized index); drains downstream */

      for(j = 0; j < 3; j++)
	{
	  if(xmin[j] > P[i].Pos[j])
	    xmin[j] = P[i].Pos[j];

	  if(xmax[j] < P[i].Pos[j])
	    xmax[j] = P[i].Pos[j];
	}
    }

  len = 0;
  for(j = 0; j < 3; j++)
    if(xmax[j] - xmin[j] > len)
      len = xmax[j] - xmin[j];

  len *= 1.001;

  for(j = 0; j < 3; j++)
    RootCenter[j] = 0.5 * (xmin[j] + xmax[j]);

  RootLen = len;
}

void subfind_loctree_copyExtent(void)
{
  int j;

  for(j = 0; j < 3; j++)
    RootCenter[j] = DomainCenter[j];

  RootLen = DomainLen;
}

int subfind_loctree_treebuild(int npart, struct unbind_data *mp)
{
  int i, k, subnode = 0, parent = -1, numnodes;
  int nfree, th, nn;
  double lenhalf;
  struct NODE *nfreep;

  loc_npart = npart;

  /* select first node */
  nfree = All.TreeNodeIndexBase;
  nfreep = &Nodes[nfree];

  /* create an empty  root node  */
  nfreep->len = RootLen;
  for(i = 0; i < 3; i++) {nfreep->center[i] = RootCenter[i];}
  for(i = 0; i < 8; i++) {nfreep->u.suns[i] = -1;}

  numnodes = 1;
  nfreep++;
  nfree++;

  /* insert all particles */
  for(k = 0; k < npart; k++)
    {
      if(mp) {i = mp[k].index;} else {endrun(211); break;}	/* null member list: stop inserting (avoids uninitialized index); drains downstream */
      th = All.TreeNodeIndexBase;

      while(1)
	{
	  if(th >= All.TreeNodeIndexBase)	/* we are dealing with an internal node */
      {
          subnode = 0;
          if(P[i].Pos[0] > Nodes[th].center[0]) {subnode += 1;}
          if(P[i].Pos[1] > Nodes[th].center[1]) {subnode += 2;}
          if(P[i].Pos[2] > Nodes[th].center[2]) {subnode += 4;}
          
          nn = Nodes[th].u.suns[subnode];

          if(nn >= 0)    /* ok, something is in the daughter slot already, need to continue */
          {
              parent = th;    /* note: subnode can still be used in the next step of the walk */
              th = nn;
          }
          else
          {
              /* here we have found an empty slot where we can attach the new particle as a leaf */
              Nodes[th].u.suns[subnode] = i;
              break;    /* done for that particle */
          }
      }
	  else
      {
          /* we try to insert into a leaf with a single particle need to generate a new internal node at that point */
          Nodes[parent].u.suns[subnode] = nfree;
          
          nfreep->len = 0.5 * Nodes[parent].len;
          lenhalf = 0.25 * Nodes[parent].len;

	      if(subnode & 1) {nfreep->center[0] = Nodes[parent].center[0] + lenhalf;}
	      else {nfreep->center[0] = Nodes[parent].center[0] - lenhalf;}

	      if(subnode & 2) {nfreep->center[1] = Nodes[parent].center[1] + lenhalf;}
	      else {nfreep->center[1] = Nodes[parent].center[1] - lenhalf;}

	      if(subnode & 4) {nfreep->center[2] = Nodes[parent].center[2] + lenhalf;}
	      else {nfreep->center[2] = Nodes[parent].center[2] - lenhalf;}

	      nfreep->u.suns[0] = -1;
	      nfreep->u.suns[1] = -1;
	      nfreep->u.suns[2] = -1;
	      nfreep->u.suns[3] = -1;
	      nfreep->u.suns[4] = -1;
	      nfreep->u.suns[5] = -1;
	      nfreep->u.suns[6] = -1;
	      nfreep->u.suns[7] = -1;

	      subnode = 0;
	      if(P[th].Pos[0] > nfreep->center[0]) {subnode += 1;}
	      if(P[th].Pos[1] > nfreep->center[1]) {subnode += 2;}
	      if(P[th].Pos[2] > nfreep->center[2]) {subnode += 4;}

          if(nfreep->len < 3.e-4 * ForceSoftening_KernelRadius(th))
          {
              /* seems like we're dealing with particles at identical locations. randomize subnode index (well below gravitational softening scale) */
              static constexpr uint64_t COINCIDENT_SUBNODE_RNG_SALT = gizmo_loop_rng_salt("subfind_coincident_subnode");
              subnode = (int) (8.0 * gizmo_gpu_rand_double(gizmo_rng_combine(particle_event_rng_key(th), (uint64_t) th), gizmo_rng_event_counter(COINCIDENT_SUBNODE_RNG_SALT, 0, (uint64_t) nfree))); /* the local index separates exact duplicates (same identity, same point) */
              if(subnode >= 8) {subnode = 7;}
          }

	      nfreep->u.suns[subnode] = th;
	      th = nfree;	/* resume trying to insert the new particle at the newly created internal node */
	      numnodes++;
	      nfree++;
	      nfreep++;

          if((numnodes) >= MaxNodes)
          {
              printf("maximum number %d of tree-nodes reached.\n", MaxNodes);
              printf("for particle %d  %g %g %g\n", i, P[i].Pos[0], P[i].Pos[1], P[i].Pos[2]);
              endrun(1);
              k = npart; break;	/* node table full: stop inserting (avoids out-of-bounds node writes); finish moments on the partial tree, drains downstream */
          }
      }
	}
    }

  /* now compute the multipole moments recursively */
  last = -1;
  subfind_loctree_update_node_recursive(All.TreeNodeIndexBase, -1, -1);

  if(last >= All.TreeNodeIndexBase) {Nodes[last].u.d.nextnode = -1;} else {Nextnode[last] = -1;}

  return numnodes;
}

/* that routine computes the multipole moments for a given internal node and
 * all its subnodes using a recursive computation.  Note that the moments of
 * the daughter nodes are already stored in single precision. For very large
 * particle numbers, loss of precision may results for certain particle
 * distributions
 */
void subfind_loctree_update_node_recursive(int no, int sib, int father)
{
    int j, jj, p, pp = 0, nextsib, suns[8];
    double mass, maxsoft, s[3];
    
    if(no >= All.TreeNodeIndexBase)
    {
        for(j = 0; j < 8; j++) {suns[j] = Nodes[no].u.suns[j];}    /* that "backup" is necessary because the nextnode entry will overwrite one element (union!) */
        if(last >= 0)
        {
            if(last >= All.TreeNodeIndexBase) {Nodes[last].u.d.nextnode = no;} else {Nextnode[last] = no;}
        }
        
        last = no;
        mass = 0;
        maxsoft = 0;
        s[0] = 0;
        s[1] = 0;
        s[2] = 0;
        
        for(j = 0; j < 8; j++)
        {
            if((p = suns[j]) >= 0)
            {
                /* check if we have a sibling on the same level */
                for(jj = j + 1; jj < 8; jj++) if((pp = suns[jj]) >= 0) {break;}
                
                if(jj < 8) {nextsib = pp;}    /* yes, we do */
                else {nextsib = sib;}
                
                subfind_loctree_update_node_recursive(p, nextsib, no);
                
                if(p >= All.TreeNodeIndexBase)    /* an internal node or pseudo particle */
                {
                    mass += Nodes[p].u.d.mass;    /* we assume a fixed particle mass */
                    if(Nodes[p].maxsoft > maxsoft) {maxsoft = Nodes[p].maxsoft;}
                    s[0] += Nodes[p].u.d.mass * Nodes[p].u.d.s[0];
                    s[1] += Nodes[p].u.d.mass * Nodes[p].u.d.s[1];
                    s[2] += Nodes[p].u.d.mass * Nodes[p].u.d.s[2];
                }
                else        /* a particle */
                {
                    mass += P[p].Mass;
                    double soft = ForceSoftening_KernelRadius(p);
                    if(soft > maxsoft) {maxsoft = soft;}
                    s[0] += P[p].Mass * P[p].Pos[0];
                    s[1] += P[p].Mass * P[p].Pos[1];
                    s[2] += P[p].Mass * P[p].Pos[2];
                }
            }
        }
        
        if(mass > 0)
        {
            s[0] /= mass;
            s[1] /= mass;
            s[2] /= mass;
        }
        else
        {
            s[0] = Nodes[no].center[0];
            s[1] = Nodes[no].center[1];
            s[2] = Nodes[no].center[2];
        }
        
        Nodes[no].u.d.s[0] = s[0];
        Nodes[no].u.d.s[1] = s[1];
        Nodes[no].u.d.s[2] = s[2];
        Nodes[no].u.d.mass = mass;
        Nodes[no].maxsoft = maxsoft;
        
        Nodes[no].u.d.sibling = sib;
        Nodes[no].u.d.father = father;
    }
    else                /* single particle or pseudo particle */
    {
        if(last >= 0)
        {
            if(last >= All.TreeNodeIndexBase) {Nodes[last].u.d.nextnode = no;}
            else {Nextnode[last] = no;}
        }
        
        last = no;
        if(no < All.TreeNodeIndexBase) {Father[no] = father;}    /* only set it for single particles */
        
    }
}





double subfind_loctree_treeevaluate_potential(int target)
{
    struct NODE *nop = 0;
    int no;
    double r2, dx, dy, dz, mass, r, u, h, h_inv, wp;
    double pot, pos_x, pos_y, pos_z;
    double h_p, h_p_inv, u_p, wp_p, h_max; h_p=0; h_p_inv=0; u_p=0; wp_p=0; h_max=0;
    int particle; particle=0;

    pos_x = P[target].Pos[0];
    pos_y = P[target].Pos[1];
    pos_z = P[target].Pos[2];
    h = ForceSoftening_KernelRadius(target);

    h_inv = 1.0 / h;
    pot = 0;
    no = All.TreeNodeIndexBase;

    while(no >= 0)
    {
      if(no < All.TreeNodeIndexBase)	/* single particle */
	{
	  dx = P[no].Pos[0] - pos_x;
	  dy = P[no].Pos[1] - pos_y;
	  dz = P[no].Pos[2] - pos_z;
	  mass = P[no].Mass;
	}
      else
	{
	  nop = &Nodes[no];
	  dx = nop->u.d.s[0] - pos_x;
	  dy = nop->u.d.s[1] - pos_y;
	  dz = nop->u.d.s[2] - pos_z;
	  mass = nop->u.d.mass;
	}

        NEAREST_XYZ(dx,dy,dz,-1);

        r2 = dx * dx + dy * dy + dz * dz;

      if(no < All.TreeNodeIndexBase)
      {
        particle = no;
        h_p = ForceSoftening_KernelRadius(no);
        no = Nextnode[no];
      }
      else			/* we have an internal node. Need to check opening criterion */
	{
        double ErrTolThetaSubfind = All.ErrTolTheta;
	  if(nop->len * nop->len > r2 * ErrTolThetaSubfind * ErrTolThetaSubfind)
	    {
	      /* open cell */
	      if(mass)
		{
		  no = nop->u.d.nextnode;
		  continue;
		}
	    }
	  h_p = nop->maxsoft;	/* softening of the node */
	  h_max = h >= h_p ? h : h_p;
	  if(r2 < h_max * h_max)
	    {
	      no = nop->u.d.nextnode;
	      continue;		/* discard cases where the particle-node separation is less than the bigger
				   between the target softening and the node softening */
	    }
	  particle = no;
	  no = nop->u.d.sibling;	/* node can be used */
	}

      r = sqrt(r2);

      if(r >= h && r >= h_p) {pot -= mass / r;}
      else
	{
        u = r * h_inv; wp = kernel_gravity(u, h_inv, 1, -1);
        h_p_inv = 1. / h_p; u_p = r * h_p_inv; wp_p = kernel_gravity(u_p, h_p_inv, 1, -1);
        pot += ((mass * wp + mass * wp_p) / 2.);
	}
    }

  return pot;
}






int subfind_locngb_compare_key(const void *a, const void *b)
{
  if(((struct r2data *) a)->r2 < (((struct r2data *) b)->r2)) {return -1;}
  if(((struct r2data *) a)->r2 > (((struct r2data *) b)->r2)) {return +1;}
  return 0;
}


/*!   -- this subroutine is not openmp parallelized at present, so there's not any issue about conflicts over shared memory. if you make it openmp, make sure you protect the writes to shared memory here! -- */
double subfind_locngb_treefind(Vec3<double>& xyz, int desngb, double hguess)
{
  int numngb;
  double part_dens;
  double h2max;

  if(loc_npart > 0 && desngb > loc_npart) desngb = loc_npart;

  if(hguess == 0)
    {
      part_dens = All.OmegaMatter * 3 * All.Hubble_H0_CodeUnits * All.Hubble_H0_CodeUnits / (8 * M_PI * All.G) / P[0].Mass;
      hguess = pow(3 * desngb / (4 * M_PI) / part_dens, 1.0 / 3);
    }

  do
    {
      numngb = subfind_locngb_treefind_variable(xyz, hguess);

      if(hguess > 2.0 * DomainLen && loc_npart > 0 && numngb >= loc_npart)
        {
          qsort(R2list, numngb, sizeof(struct r2data), subfind_locngb_compare_key);
          h2max = R2list[desngb - 1].r2;
          break;
        }

      if(numngb < desngb)
	{
	  hguess *= 1.26;
	  continue;
	}

      if(numngb >= desngb)
	{
	  qsort(R2list, numngb, sizeof(struct r2data), subfind_locngb_compare_key);
	  h2max = R2list[desngb - 1].r2;
	  break;
	}

      hguess *= 1.26;
    }
  while(1);

  return sqrt(h2max);
}


/*!   -- this subroutine is not openmp parallelized at present, so there's not any issue about conflicts over shared memory. if you make it openmp, make sure you protect the writes to shared memory here! -- */
int subfind_locngb_treefind_variable(Vec3<double>& searchcenter, double hguess)
{
  int numngb, no, p;
  double dx, dy, dz, r2, h2;
  struct NODE *that;

  h2 = hguess * hguess;

  numngb = 0;
  no = All.TreeNodeIndexBase;

  while(no >= 0)
    {
      if(no < All.TreeNodeIndexBase)	/* single particle */
	{
	  p = no;
	  no = Nextnode[no];

	  dx = P[p].Pos[0] - searchcenter[0];
	  dy = P[p].Pos[1] - searchcenter[1];
	  dz = P[p].Pos[2] - searchcenter[2];
        NEAREST_XYZ(dx,dy,dz,-1);

        if(dx < -hguess)
	    continue;
	  if(dx > hguess)
	    continue;

	  if(dy < -hguess)
	    continue;
	  if(dy > hguess)
	    continue;

	  if(dz < -hguess)
	    continue;
	  if(dz > hguess)
	    continue;

	  r2 = dx * dx + dy * dy + dz * dz;

	  if(r2 < h2)
	    {
	      R2list[numngb].r2 = r2;
	      R2list[numngb].index = p;
	      numngb++;
	    }
	}
      else
	{
	  that = &Nodes[no];

	  no = Nodes[no].u.d.sibling;	/* in case the node can be discarded */

        dx = that->center[0] - searchcenter[0];
        dy = that->center[1] - searchcenter[1];
        dz = that->center[2] - searchcenter[2];
          NEAREST_XYZ(dx,dy,dz,-1);


	  if((dx + 0.5 * that->len) < -hguess)
	    continue;
	  if((dx - 0.5 * that->len) > hguess)
	    continue;
	  if((dy + 0.5 * that->len) < -hguess)
	    continue;
	  if((dy - 0.5 * that->len) > hguess)
	    continue;
	  if((dz + 0.5 * that->len) < -hguess)
	    continue;
	  if((dz - 0.5 * that->len) > hguess)
	    continue;

	  no = that->u.d.nextnode;	/* ok, we need to open the node */
	}
    }

  return numngb;
}








static int loctree_allocated_flag = 0;

/*! Whether the local halo-finder tree is currently standing. Its Nextnode and Father arrays
 *  share the gravity tree's pointers and are sized for the current particle capacity. */
int subfind_loctree_is_allocated(void) {return loctree_allocated_flag;}

/* that function allocates memory used for storage of the tree
 * and auxiliary arrays for tree-walk and link-lists.
 */
size_t subfind_loctree_treeallocate(int maxnodes, int maxpart)	/* usually maxnodes=0.7*maxpart is sufficient */
{
  size_t bytes, allbytes = 0;

  MaxNodes = maxnodes;

  Nodes_base = (struct NODE *)mymalloc("Nodes_base", bytes = (MaxNodes + 1) * sizeof(struct NODE));
  allbytes += bytes;

  Nextnode = (int *)mymalloc("Nextnode", bytes = maxpart * sizeof(int));
  allbytes += bytes;

  Father = (int *)mymalloc("Father", bytes = maxpart * sizeof(int));
  allbytes += bytes;

  R2list = (struct r2data *)mymalloc("R2list", bytes = maxpart * sizeof(struct r2data));
  allbytes += bytes;

  Nodes = Nodes_base - All.TreeNodeIndexBase;
  loctree_allocated_flag = 1;

  return allbytes;
}


/* free the allocated memory
 */
void subfind_loctree_treefree(void)
{
  myfree(R2list);
  myfree(Father);
  myfree(Nextnode);
  myfree(Nodes_base);
  loctree_allocated_flag = 0;
}


#endif
