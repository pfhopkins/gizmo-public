/* KETJU function declarations; included at the end of core/proto.h */
#ifndef KETJU_PROTO_H
#define KETJU_PROTO_H
int ketju_register_params(char (*tag)[50], void **addr, int *id, int nt, int maxtags, int type_real, int type_int);
int ketju_param_default(const char *tag);
void ketju_check_params(void);
void ketju_init_particle(int i);
void kj_mstar_startup(void); /* at start-up on every task: the MSTAR commit in the run log; stops for an install without MPI */
void kj_mstar_release_device_state(void); /* before Kokkos ends */
void ketju_find_regions(void); /* the stars to be integrated together in the steps that start now */
#ifdef TEST_KETJU_MSTAR_PAIR
void ketju_test_mstar_pair(void);
#endif
#endif
