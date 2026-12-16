/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* KETJU: the interface to the MSTAR library, the C++/Kokkos version of the regularised integrator of Rantala et al. 2020
   (MNRAS 492, 4131) with the options of KETJU (Mannerkoski et al. 2023, MNRAS 524, 4062).
   Calls the GPLv3 library ketju-integrator (Copyright (C) 2026 Ulrich Steinwandel), which derives from the KETJU integrator library
   (Copyright (C) 2019-2022 Antti Rantala, Matias Mannerkoski, and contributors, GPLv3). */
#include <mpi.h>
#include <cstdio>
#include "../../declarations/allvars.h"
#include "../../core/proto.h"
#include "ketju_mstar_kokkos.h"

#ifdef KETJU_REGULARIZATION
#include <mstar/mstar.hpp>

void kj_mstar_startup(void)
{
    if(ThisTask == 0) {printf("KETJU: MSTAR commit %s on Kokkos %s (host %s)\n", KETJU_MSTAR_COMMIT, mstar::execution_space_name(), mstar::host_execution_space_name()); fflush(stdout);}
    if(!mstar::mpi_enabled()) /* the tasks holding a large chain integrate it together */
    {
        if(ThisTask == 0) {printf("KETJU: the MSTAR install was built without MPI (MSTAR_ENABLE_MPI=OFF): install it with scripts/get_ketju.sh\n");}
        endrun(7813);
    }
}

#endif
