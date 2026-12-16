/* Copyright (c) 2026 Ulrich Steinwandel
   Author: Ulrich Steinwandel (uli@mpa-garching.mpg.de) */
/* KETJU: the interface to the MSTAR library (mstar::mstar of ketju-integrator, installed at KETJU_PATH).
   Its functions follow the C interface ketju_integrator.h (Copyright (C) 2020-2022 Antti Rantala, Matias Mannerkoski, and contributors,
   GPLv3 or later). Changed: they run the C++/Kokkos library, and a failed integration returns a code. */
#ifndef KETJU_MSTAR_KOKKOS_H
#define KETJU_MSTAR_KOKKOS_H
#ifdef KETJU_REGULARIZATION
#include <mpi.h>
#include <ketju_integrator/ketju_integrator.h> /* struct ketju_system: the data of one group of bodies (installed with MSTAR) */

/* One group of bodies. All tasks of comm create it with the same numbers of bodies and call the others together; task 0 of comm
   holds the input state and integrates, and the final state is then the same on all of them. Everything is in the units of MSTAR
   when it runs: the state (ketju_state_change_units), G and c (ketju_set_constants), and the options with a dimension, which the
   caller sets: star_star_softening (length) and external_tidal_tensor (1 / time^2). Positions and velocities are best given
   relative to the centre of mass: the caller knows it, in comoving and periodic coordinates too, and moves it.
   comm is not copied: it has to exist until the last run of the group. collision_radius, mergers and an mst_algorithm other than
   KETJU_MST_PRIM are not supported: such a group is not integrated. */
void kj_mstar_create_system(struct ketju_system *R, int num_pn_particles, int num_other_particles, MPI_Comm comm);
/* advances the state by time_interval; MSTAR ends within options->output_time_relative_tolerance x time_interval of it, and
   physical_state->time is the time reached. Returns 0, or on all tasks of comm a code > 0 if the integration failed: the state is then
   the input state, a stop of the run has been requested, and the caller must not use the state before the next gizmo_poll_controlled_stop(). */
int kj_mstar_run_integrator(struct ketju_system *R, double time_interval);
void kj_mstar_free_system(struct ketju_system *R);
/* ketju_coupling.cc */
void ketju_state_change_units(struct ketju_system *R, int to_mstar);
void ketju_set_constants(struct ketju_system *R);
#endif
#endif
