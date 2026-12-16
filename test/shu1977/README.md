# Shu 1977 test

This is the Shu 1977 singular isothermal sphere setup with initial density 2x the critical density. The physically-correct behavior is for the central region to undergo runaway collapse into exactly one sink (by symmetry). The test only runs for a short time, just checking that exactly 1 sink does form.

`test_shu1977_capture_thread_invariance` runs the start of the collapse on one MPI rank with 1 and with N OpenMP threads and requires the same captures and a bit-identical state at t = 1.12e-3, shortly after the sink forms (t = 7.5e-4).

Compile-time flags used for this setup:
```
SINGLE_STAR_STARFORGE_DEFAULTS
EOS_ENFORCE_ADIABAT=0.04
EOS_GAMMA=1.001
```
