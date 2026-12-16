/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* KETJU: parameters and the start values of the per-particle fields.
   KetjuRegionRadius, KetjuUseStarStarSoftening and KetjuIntegrationTolerance follow the Ketju module of GADGET-4 (Copyright (C) 2022
   Matias Mannerkoski and contributors, GPLv3). Changed: the names of the first and the last, defaults, range checks. */
#include <stdio.h>
#include <string.h>
#include "../../declarations/allvars.h"
#include "../../core/proto.h"

#ifdef KETJU_REGULARIZATION

/* adds the KETJU parameters to the table of read_parameter_file; returns the new number of entries */
int ketju_register_params(char (*tag)[50], void **addr, int *id, int nt, int maxtags, int type_real, int type_int)
{
    struct {const char *name; void *ptr; int type;} list[] = {
        {"KetjuRegionRadius", &All.KetjuRegionRadius, type_real},
        {"KetjuMinStarMass", &All.KetjuMinStarMass, type_real},
        {"KetjuUseStarStarSoftening", &All.KetjuUseStarStarSoftening, type_int},
        {"KetjuIntegrationTolerance", &All.KetjuIntegrationTolerance, type_real},
        {"KetjuMaxStepCount", &All.KetjuMaxStepCount, type_int}};
    for(const auto &p : list)
    {
        if(nt >= maxtags) {printf("Parameter registry overflow: no room for '%s' (raise MAXTAGS in begrun.cc)\n", p.name); endrun(1); return nt;}
        strcpy(tag[nt], p.name); addr[nt] = p.ptr; id[nt++] = p.type;
    }
    return nt;
}

/* default of a KETJU parameter the file does not set; returns 0 if it is not a KETJU parameter or has no default */
int ketju_param_default(const char *tag)
{
    if(strcmp("KetjuMinStarMass", tag) == 0) {All.KetjuMinStarMass = 0; printf("Tag %s not set in parameter file: defaulting to %g (no star is a region centre) \n", tag, All.KetjuMinStarMass); return 1;}
    if(strcmp("KetjuUseStarStarSoftening", tag) == 0) {All.KetjuUseStarStarSoftening = 0; printf("Tag %s not set in parameter file: defaulting to %d (no softening between stars of a region) \n", tag, All.KetjuUseStarStarSoftening); return 1;}
    if(strcmp("KetjuIntegrationTolerance", tag) == 0) {All.KetjuIntegrationTolerance = 1e-9; printf("Tag %s not set in parameter file: defaulting to %g \n", tag, All.KetjuIntegrationTolerance); return 1;}
    if(strcmp("KetjuMaxStepCount", tag) == 0) {All.KetjuMaxStepCount = 100000; printf("Tag %s not set in parameter file: defaulting to %d \n", tag, All.KetjuMaxStepCount); return 1;}
    return 0;
}

/* on every task, after the parameters are read and broadcast */
void ketju_check_params(void)
{
    if(All.KetjuRegionRadius > 0 && All.KetjuMinStarMass >= 0 && All.KetjuIntegrationTolerance > 0 && All.KetjuIntegrationTolerance < 1 && All.KetjuMaxStepCount >= 0
       && (All.KetjuUseStarStarSoftening == 0 || All.KetjuUseStarStarSoftening == 1)) {return;}
    if(ThisTask == 0) {printf("KETJU requires KetjuRegionRadius > 0, KetjuMinStarMass >= 0, 0 < KetjuIntegrationTolerance < 1, KetjuMaxStepCount >= 0 and KetjuUseStarStarSoftening 0 or 1\n");}
    endrun(1);
}

void ketju_init_particle(int i)
{
    P[i].KetjuTreeMass = 0;
    P[i].KetjuChainID = 0;
    P[i].KetjuOpenRadius = 0;
    P[i].KetjuIntegrated = 0;
}

#endif
