/* domain_cost_functions.h
 *
 * The one definition of each per-particle quantity the domain decomposition reads from P[]/CellP[]
 * to cost a particle, shared by the host (domain.cc) and the device data plane (gpu_domain.cc).
 *
 * The device gathers these into a compact per-particle record (struct domain_particle_record) once
 * per decomposition, from HBM, so the host loops that cost and histogram the particles read 32
 * host-local bytes per particle instead of walking the particle records across the CPU-GPU fabric.
 * The record holds only values whose device evaluation is bit-identical to the host's: copies of
 * stored fields, and products/quotients/comparisons (no sums a fused multiply-add could contract
 * differently -- the one sum, 1 + 0.5*(n-1), is exact either way, since 0.5*(n-1) is).  Everything
 * whose result depends on summation order, and the star-age weight (a cosmological integral whose
 * transcendentals differ between host and device libraries), stays with the host.
 *
 * Header-only and Kokkos-free: include after declarations/allvars.h and core/proto.h; a device
 * translation unit also includes core/timestep_functions.h first for the device definition of
 * get_particle_timestep_in_physical.
 */

#ifndef GIZMO_DOMAIN_COST_FUNCTIONS_H
#define GIZMO_DOMAIN_COST_FUNCTIONS_H

#ifndef GIZMO_GPU_FUNCTION
#error "domain_cost_functions.h needs GIZMO_GPU_FUNCTION: include declarations/allvars.h first"
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
#include "../core/transport_subcycle.h"
#endif
#define DOMAIN_COST_FUNCTION GIZMO_GPU_FUNCTION inline

/* Per-particle inputs of the domain costing, gathered once per decomposition (32 bytes). */
struct domain_particle_record
{
    double gas_weight;          /*!< domain_gas_work_weight_core (gas only, else 0) */
    float grav_work;            /*!< P[].GravWork */
    float extra_work;           /*!< P[].ExtraWorkEstimate (GALSF without CHIMES, else 0) */
    float hydro_work;           /*!< CellP[].HydroWorkEstimate (gas only, else 0) */
    int subcycle_need;          /*!< domain_transport_subcycle_need_core (gas with TRANSPORT_SUBCYCLE_CELL_LEVELS, else 1) */
    short type;                 /*!< P[].Type, flag bits included */
    short timebin;              /*!< P[].TimeBin */
    signed char min_grav_bin;   /*!< P[].MinGravWorkBin */
    signed char min_extra_bin;  /*!< P[].MinExtraWorkBin (GALSF without CHIMES, else -1) */
    signed char min_hydro_bin;  /*!< CellP[].MinHydroWorkBin (gas only, else -1) */
    signed char skip;           /*!< 1 if a SUBFIND group decomposition leaves this particle out */
};

#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
/* Transport sub-steps gas cell i needs this step (1 if none beyond the hydro step). */
DOMAIN_COST_FUNCTION int domain_transport_subcycle_need_core(int i, struct particle_data *pp, struct gas_cell_data *cp)
{
    const double dt_i = get_particle_timestep_in_physical(i, pp);
    return transport_subcycle_need(dt_i, cp[i].Transport_Dt_Subcycle, TRANSPORT_SUBCYCLE);
}
#endif

/* Per-step hydro work weight of gas cell i: its neighbour count relative to the target, with the
 * chemistry / spectral-CR / transport-subcycling multipliers. */
DOMAIN_COST_FUNCTION double domain_gas_work_weight_core(int i, struct particle_data *pp, struct gas_cell_data *cp)
{
    double nngb_reduced = pp[i].NumNgb; /* stored as the cube root (density.cc), so cube it back */
#if (NUMDIMS==3)
    double weight = nngb_reduced*nngb_reduced*nngb_reduced / All.DesNumNgb;
#elif (NUMDIMS==2)
    double weight = nngb_reduced*nngb_reduced / All.DesNumNgb;
#else
    double weight = nngb_reduced / All.DesNumNgb;
#endif
    if(weight < 0.5) {weight = 0.5;} // floor //
#ifdef CHIMES
    /* With CHIMES, cost is dominated by the chemistry, particularly in dense gas. We therefore boost the cost factor of gas particles with nH >~ 1 cm^-3. */
    {double nH_cgs = cp[i].Density * All.cf_a3inv * UNIT_DENSITY_IN_NHCGS; if(nH_cgs > 1) {weight = 10.0;}}
#endif
#ifdef CRFLUID_EVOLVE_SPECTRUM // again, cost totally dominated by dense gas here, this helps significantly
    {double nH_cgs = cp[i].Density * All.cf_a3inv * UNIT_DENSITY_IN_NHCGS; if(nH_cgs > 1) {weight *= 100.;} else {weight *= 10.;}}
#endif
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    {
        const int n_need = domain_transport_subcycle_need_core(i, pp, cp);
        if(n_need > 1) {weight *= (1.0 + 0.5 * (double)(n_need - 1));}
    }
#endif
    (void) cp;
    return weight;
}

/* Fill the record of particle i; grnr is the SUBFIND group being decomposed (-1: all particles). */
DOMAIN_COST_FUNCTION void domain_particle_record_fill(struct domain_particle_record *r, int i,
                                                      struct particle_data *pp, struct gas_cell_data *cp, int grnr)
{
    const int is_gas = (pp[i].Type == 0);
    r->type = pp[i].Type;
    r->timebin = pp[i].TimeBin;
    r->grav_work = pp[i].GravWork;
    r->min_grav_bin = pp[i].MinGravWorkBin;
#if defined(GALSF) && !defined(CHIMES)
    r->extra_work = pp[i].ExtraWorkEstimate;
    r->min_extra_bin = pp[i].MinExtraWorkBin;
#else
    r->extra_work = 0; r->min_extra_bin = -1;
#endif
    r->hydro_work    = is_gas ? cp[i].HydroWorkEstimate : 0.0f;
    r->min_hydro_bin = is_gas ? cp[i].MinHydroWorkBin : (signed char) -1;
    r->gas_weight    = is_gas ? domain_gas_work_weight_core(i, pp, cp) : 0.0;
#ifdef TRANSPORT_SUBCYCLE_CELL_LEVELS
    r->subcycle_need = is_gas ? domain_transport_subcycle_need_core(i, pp, cp) : 1;
#else
    r->subcycle_need = 1;
#endif
#ifdef SUBFIND
    r->skip = (grnr >= 0 && pp[i].GrNr != grnr) ? 1 : 0;
#else
    (void) grnr; r->skip = 0;
#endif
}

#undef DOMAIN_COST_FUNCTION

#endif /* GIZMO_DOMAIN_COST_FUNCTIONS_H */
