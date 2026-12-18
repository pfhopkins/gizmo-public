#ifndef CR_SHOCK_FINDER_H
#define CR_SHOCK_FINDER_H

/* Reconstruct CR shock surfaces from authoritative owner rows after hydro forces.
 * This is a no-op unless model 2 is selected. */
void cr_shock_surface_reconstruction(void);

#if defined(CRFLUID_INJECTION_AT_SHOCKS) && (CRFLUID_INJECTION_AT_SHOCKS == 2)
#include <vector>
#include "../declarations/multifluid_helpers.h"
#ifdef EOS_TYPES_DEFAULTGAS_AND_SOLIDS
#include "../eos/composition_registry.h"
#endif

/* GPU-accelerated conservative shock-candidate prefilter and post-success expiry clear
 * (implemented in hydro/density_gpu.cc). Returns 1 on success (cand_rows_out populated
 * in strict ascending active-row order), 0 to fall back to host scan/clear. */
int cr_shock_prefilter_candidates_gpu(const int *active, int n_active,
                                      double compression_floor,
                                      std::vector<int> &cand_rows_out);
int cr_shock_clear_expired_gpu(const int *active, int n_active);

GIZMO_GPU_FUNCTION inline bool cr_shock_gas_state(const particle_data &p, const gas_cell_data &cell)
{
    if(p.Type != 0 || !(p.Mass > 0.) || !(cell.Density > 0.)) {return false;}
#ifdef HYDRO_MULTIFLUID_DM
    if(p.FluidType == FLUID_DM) {return false;}
#endif
#ifdef GALSF_SUBGRID_WINDS
    if(cell.DelayTime > 0.) {return false;}
#endif
#ifdef EOS_TYPES_DEFAULTGAS_AND_SOLIDS
    if(eos_branch_of(cell.CompositionType) != EOS_BRANCH_NONE) {return false;}
#endif
    return true;
}

GIZMO_GPU_FUNCTION inline bool cr_shock_thermal_donor(const particle_data &p, const gas_cell_data &cell)
{
#if defined(FREEZE_HYDRO) || defined(HYDRO_GENERATE_TARGET_MESH) || defined(EOS_ENFORCE_ADIABAT) || defined(EOS_MHD_CORE_BAROTROPIC) || defined(EOS_GMC_BAROTROPIC)
    return false;
#else
#ifdef BOX_BND_PARTICLES
    if(p.ID == 0) {return false;}
#endif
#ifdef GALSF_EFFECTIVE_EQS
    if(cell.Density * All.cf_a3inv > All.PhysDensThresh &&
       (!All.ComovingIntegrationOn || cell.Density >= All.OverDensThresh)) {return false;}
#endif
    return cr_shock_gas_state(p, cell);
#endif
}
#endif

#endif
