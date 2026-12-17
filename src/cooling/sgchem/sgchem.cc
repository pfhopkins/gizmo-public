/* SGChem chemistry: compiles the headers of this directory inside the code and checks that they agree with the code's own sizes.
   Origin and terms: NOTICE in this directory. */
#include "../../GIZMO_config.h"
#include "../../declarations/precompiler_logic.h"
#include "sgchem_network.h"
#include "chem_thermal.h"
#include "chem_photo.h"
#include "chem_cooling.h"

#ifdef SGCHEM
#warning "SGCHEM: only library layers of the chemistry exist so far; nothing calls them and gas still cools with the default network"
static_assert(SGCHEM_NUM_TRACKED_SPECIES == TRAC_NUM, "SGCHEM_NUM_TRACKED_SPECIES (precompiler_logic.h) must equal TRAC_NUM (sgchem_consts.h)");
static_assert(NUM_LIVE_SPECIES_FOR_COOLTABLES == 10, "SGCHEM takes its carbon, oxygen and silicon from the 10 element slots");
#endif
