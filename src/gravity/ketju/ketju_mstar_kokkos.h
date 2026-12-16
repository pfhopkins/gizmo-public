/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* KETJU: the interface to the MSTAR library (mstar::mstar of ketju-integrator, installed at KETJU_PATH) */
#ifndef KETJU_MSTAR_KOKKOS_H
#define KETJU_MSTAR_KOKKOS_H
#ifdef KETJU_REGULARIZATION
void kj_mstar_startup(void); /* at start-up on every task: the MSTAR commit in the run log; stops for an install without MPI */
#endif
#endif
